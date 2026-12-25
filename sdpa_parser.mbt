///|
/// Pure-MoonBit zero-dependency SDPA sparse (`.dat-s`) parser for industry-standard
/// Semidefinite Programming (SDP / SDPLIB) benchmarks.
///
/// Standard SDPA formulation (matching SDPA 7.3 & SDPLIB):
///   (P) minimize   c^T x
///       subject to X = sum_{k=1}^{m} F_k x_k - F_0 >= 0  (block-diagonal PSD / LP)
///   (D) maximize   <F_0, Y>
///       subject to <F_k, Y> = c_k  (k = 1..m),  Y >= 0
///
/// Mapped directly to Clarabel standard conic form:
///   min 0.5 x^T (0) x + c^T x   s.t.  A x + s = b,  s in K
///   where A[:, k-1] = -svec(F_k), b = -svec(F_0), and K is the product of
///   `PSDTriangleConeT(d)` (for block size `d > 0`) and
///   `NonnegativeConeT(|d|)` (for diagonal linear block size `d < 0`).

///|
/// Parsed sparse SDPA `.dat-s` semidefinite program in Clarabel standard conic form produced by `parse_sdpa`.
#derive(Debug)
pub(all) struct SdpaProblem {
  m_dim : Int32
  n_blocks : Int32
  block_struct : Array[Int32]
  c : Array[Double]
  p : CscMatrix
  q : Array[Double]
  a : CscMatrix
  b : Array[Double]
  cones : Array[SupportedConeT]
}

///|
/// Construct a `DefaultSolver` directly from a parsed SDPA `.dat-s` problem.
pub fn SdpaProblem::to_solver(
  self : SdpaProblem,
  settings~ : DefaultSettings = DefaultSettings::default(),
) -> DefaultSolver raise SolverError {
  DefaultSolver::new(
    self.p,
    self.q[:],
    self.a,
    self.b[:],
    self.cones[:],
    settings,
  )
}

///|
/// Validate the parsed SDPA matrices and cones before solving.
pub fn SdpaProblem::validate(
  self : SdpaProblem,
) -> ProblemValidationReport raise SolverError {
  validate_problem(self.p, self.q[:], self.a, self.b[:], self.cones[:])
}

///|
fn extract_sdpa_blocks_from_vec(
  block_struct : Array[Int32],
  vec : ArrayView[Double],
) -> Array[Array[Array[Double]]] raise SolverError {
  let blocks : Array[Array[Array[Double]]] = []
  let mut offset = 0
  for bsize in block_struct {
    if bsize > 0 {
      let d = bsize
      let tri_len = triangular_number(d)
      if offset + tri_len > vec.length() {
        raise SolverError::BadInputData("Vector shorter than SDPA cone layout")
      }
      let mat = Array::makei(d, fn(_) { Array::make(d, 0.0) })
      for col in 0..<d {
        for row in 0..<=col {
          let idx = col * (col + 1) / 2 + row
          let raw = vec[offset + idx]
          let v = if row == col { raw } else { raw * FRAC_1_SQRT_2 }
          mat[row][col] = v
          mat[col][row] = v
        }
      }
      blocks.push(mat)
      offset += tri_len
    } else {
      let d = -bsize
      if offset + d > vec.length() {
        raise SolverError::BadInputData("Vector shorter than SDPA cone layout")
      }
      let mat = Array::makei(d, fn(i) {
        Array::makei(d, fn(j) { if i == j { vec[offset + i] } else { 0.0 } })
      })
      blocks.push(mat)
      offset += d
    }
  }
  blocks
}

///|
/// Extract the symmetric block matrices `X = sum_k F_k x_k - F_0` from `sol.s`.
pub fn SdpaProblem::extract_slack_blocks(
  self : SdpaProblem,
  sol : DefaultSolution,
) -> Array[Array[Array[Double]]] raise SolverError {
  extract_sdpa_blocks_from_vec(self.block_struct, sol.s[:])
}

///|
/// Extract the symmetric dual block matrices `Y` from `sol.z`.
pub fn SdpaProblem::extract_dual_blocks(
  self : SdpaProblem,
  sol : DefaultSolution,
) -> Array[Array[Array[Double]]] raise SolverError {
  extract_sdpa_blocks_from_vec(self.block_struct, sol.z[:])
}

///|
fn strip_sdpa_comment(line : String) -> String {
  let sb = StringBuilder()
  for ch in line {
    if ch == '"' || ch == '*' || ch == '=' {
      break
    }
    sb.write_char(ch)
  }
  sb.to_string()
}

///|
fn split_sdpa_tokens(line : String) -> Array[String] {
  let cleaned = strip_sdpa_comment(line)
  let tokens : Array[String] = []
  let sb = StringBuilder()
  let mut in_tok = false
  for ch in cleaned {
    if ch == ' ' ||
      ch == '\t' ||
      ch == '\r' ||
      ch == ',' ||
      ch == '{' ||
      ch == '}' ||
      ch == '(' ||
      ch == ')' {
      if in_tok {
        tokens.push(sb.to_string())
        sb.reset()
        in_tok = false
      }
    } else {
      sb.write_char(ch)
      in_tok = true
    }
  }
  if in_tok {
    tokens.push(sb.to_string())
  }
  tokens
}

///|
fn parse_sdpa_int(tok : String) -> Int32 raise SolverError {
  let s = if tok.length() > 0 && tok[0] == '+' {
    tok[1:tok.length()].to_owned()
  } else {
    tok
  }
  @string.parse_int(s) catch {
    _ => raise SolverError::BadInputData("Invalid SDPA integer: " + tok)
  }
}

///|
/// Parse an SDPA sparse `.dat-s` problem into an `SdpaProblem` ready for Clarabel.
pub fn parse_sdpa(input : String) -> SdpaProblem raise SolverError {
  let lines = split_lines(input)
  let mut line_idx = 0
  let n_lines = lines.length()

  fn next_nonempty_tokens() -> Array[String]? {
    while line_idx < n_lines {
      let toks = split_sdpa_tokens(lines[line_idx])
      line_idx += 1
      if toks.length() > 0 {
        return Some(toks)
      }
    }
    None
  }

  // 1. mDIM
  let m_dim = match next_nonempty_tokens() {
    Some(toks) => parse_sdpa_int(toks[0])
    None => raise SolverError::BadInputData("SDPA input is empty")
  }
  if m_dim <= 0 {
    raise SolverError::BadInputData(
      "SDPA mDIM must be positive, got " + m_dim.to_string(),
    )
  }

  // 2. nBLOCK
  let n_blocks = match next_nonempty_tokens() {
    Some(toks) => parse_sdpa_int(toks[0])
    None => raise SolverError::BadInputData("SDPA input missing nBLOCK")
  }
  if n_blocks <= 0 {
    raise SolverError::BadInputData(
      "SDPA nBLOCK must be positive, got " + n_blocks.to_string(),
    )
  }

  // 3. bLOCKsTRUCT (may span multiple lines)
  let block_struct : Array[Int32] = []
  while block_struct.length() < n_blocks {
    match next_nonempty_tokens() {
      Some(toks) =>
        for tok in toks {
          let bsz = parse_sdpa_int(tok)
          if bsz == 0 {
            raise SolverError::BadInputData("SDPA block size cannot be zero")
          }
          block_struct.push(bsz)
        }
      None =>
        raise SolverError::BadInputData(
          "SDPA bLOCKsTRUCT ended before reading all " +
          n_blocks.to_string() +
          " blocks",
        )
    }
  }
  if block_struct.length() != n_blocks {
    raise SolverError::BadInputData(
      "SDPA bLOCKsTRUCT has too many entries: expected " +
      n_blocks.to_string() +
      ", got " +
      block_struct.length().to_string(),
    )
  }

  // 4. c vector (m_dim doubles, may span multiple lines)
  let c : Array[Double] = []
  while c.length() < m_dim {
    match next_nonempty_tokens() {
      Some(toks) =>
        for tok in toks {
          c.push(parse_numeric_double(tok))
        }
      None =>
        raise SolverError::BadInputData(
          "SDPA objective vector c ended before reading all " +
          m_dim.to_string() +
          " entries",
        )
    }
  }
  if c.length() != m_dim {
    raise SolverError::BadInputData(
      "SDPA objective vector c has too many entries: expected " +
      m_dim.to_string() +
      ", got " +
      c.length().to_string(),
    )
  }

  // Compute block offsets and Clarabel cone list
  let block_offsets : Array[Int32] = Array::make(n_blocks, 0)
  let cones : Array[SupportedConeT] = []
  let mut total_cone_rows = 0
  for k in 0..<n_blocks {
    block_offsets[k] = total_cone_rows
    let bsz = block_struct[k]
    if bsz > 0 {
      cones.push(PSDTriangleConeT(bsz))
      total_cone_rows += triangular_number(bsz)
    } else {
      let d = -bsz
      cones.push(NonnegativeConeT(d))
      total_cone_rows += d
    }
  }

  // 5. Triplets: <mat_no> <blk_no> <i> <j> <val>
  let b : Array[Double] = Array::make(total_cone_rows, 0.0)
  let a_builder = CscBuilder::new(total_cone_rows, m_dim)
  let flat_tokens : Array[String] = []
  while line_idx < n_lines {
    let toks = split_sdpa_tokens(lines[line_idx])
    line_idx += 1
    for tok in toks {
      flat_tokens.push(tok)
    }
  }
  if flat_tokens.length() % 5 != 0 {
    raise SolverError::BadInputData(
      "SDPA data entries must be 5-tuples (matno blkno i j val), got " +
      flat_tokens.length().to_string() +
      " tokens",
    )
  }

  let mut t = 0
  while t < flat_tokens.length() {
    let mat_no = parse_sdpa_int(flat_tokens[t])
    let blk_no = parse_sdpa_int(flat_tokens[t + 1])
    let i_1 = parse_sdpa_int(flat_tokens[t + 2])
    let j_1 = parse_sdpa_int(flat_tokens[t + 3])
    let val = parse_numeric_double(flat_tokens[t + 4])
    t += 5

    if mat_no < 0 || mat_no > m_dim {
      raise SolverError::BadInputData(
        "SDPA mat_no out of range [0, " +
        m_dim.to_string() +
        "]: " +
        mat_no.to_string(),
      )
    }
    if blk_no < 1 || blk_no > n_blocks {
      raise SolverError::BadInputData(
        "SDPA blk_no out of range [1, " +
        n_blocks.to_string() +
        "]: " +
        blk_no.to_string(),
      )
    }
    let bidx = blk_no - 1
    let bsz = block_struct[bidx]
    let (local_idx, scaled_val) = if bsz > 0 {
      if i_1 < 1 || i_1 > bsz || j_1 < 1 || j_1 > bsz {
        raise SolverError::BadInputData(
          "SDPA PSD block indices out of range: (" +
          i_1.to_string() +
          ", " +
          j_1.to_string() +
          ") for block size " +
          bsz.to_string(),
        )
      }
      let r0 = i_1 - 1
      let c0 = j_1 - 1
      let (r, col) = if r0 <= c0 { (r0, c0) } else { (c0, r0) }
      let idx = col * (col + 1) / 2 + r
      let sv = if r == col { val } else { SQRT_2 * val }
      (idx, sv)
    } else {
      let d = -bsz
      if i_1 < 1 || i_1 > d || j_1 < 1 || j_1 > d || i_1 != j_1 {
        raise SolverError::BadInputData(
          "SDPA diagonal block requires 1 <= i == j <= " +
          d.to_string() +
          ", got (" +
          i_1.to_string() +
          ", " +
          j_1.to_string() +
          ")",
        )
      }
      (i_1 - 1, val)
    }
    let row_idx = block_offsets[bidx] + local_idx
    if mat_no == 0 {
      b[row_idx] -= scaled_val
    } else if scaled_val != 0.0 {
      a_builder.push(row_idx, mat_no - 1, -scaled_val)
    }
  }

  let p = CscMatrix::zeros(m_dim, m_dim)
  let a = a_builder.build(drop_zeros=true)
  let q = c.copy()
  { m_dim, n_blocks, block_struct, c, p, q, a, b, cones, }
}
