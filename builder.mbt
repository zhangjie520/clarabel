///|
/// Ergonomic triplet-to-CSC sparse matrix builder, problem formulation builder,
/// and comprehensive pre-solve problem validator.

///|
pub struct CscBuilder {
  priv m : Int32
  priv n : Int32
  priv rows : Array[Int32]
  priv cols : Array[Int32]
  priv vals : Array[Double]
}

///|
pub fn CscBuilder::new(
  nrows : Int32,
  ncols : Int32,
) -> CscBuilder raise SolverError {
  if nrows < 0 || ncols < 0 {
    raise SolverError::BadInputData(
      "CscBuilder dimensions must be nonnegative: (" +
      nrows.to_string() +
      ", " +
      ncols.to_string() +
      ")",
    )
  }
  { m: nrows, n: ncols, rows: [], cols: [], vals: [], }
}

///|
pub fn CscBuilder::square(n : Int32) -> CscBuilder raise SolverError {
  CscBuilder::new(n, n)
}

///|
pub fn CscBuilder::nrows(self : CscBuilder) -> Int32 {
  self.m
}

///|
pub fn CscBuilder::ncols(self : CscBuilder) -> Int32 {
  self.n
}

///|
pub fn CscBuilder::nnz_pending(self : CscBuilder) -> Int32 {
  self.vals.length()
}

///|
pub fn CscBuilder::push(
  self : CscBuilder,
  row : Int32,
  col : Int32,
  val : Double,
) -> Unit raise SolverError {
  if row < 0 || row >= self.m || col < 0 || col >= self.n {
    raise SolverError::BadInputData(
      "CscBuilder entry (" +
      row.to_string() +
      ", " +
      col.to_string() +
      ") out of bounds for " +
      self.m.to_string() +
      "x" +
      self.n.to_string() +
      " matrix",
    )
  }
  if !val.is_finite() {
    raise SolverError::BadInputData(
      "CscBuilder entry (" +
      row.to_string() +
      ", " +
      col.to_string() +
      ") has non-finite value",
    )
  }
  self.rows.push(row)
  self.cols.push(col)
  self.vals.push(val)
}

///|
/// Push an entry that must lie in the upper triangle (`row <= col`) of a square matrix.
pub fn CscBuilder::push_triu(
  self : CscBuilder,
  row : Int32,
  col : Int32,
  val : Double,
) -> Unit raise SolverError {
  if self.m != self.n {
    raise SolverError::BadInputData(
      "CscBuilder::push_triu requires a square matrix",
    )
  }
  if row > col {
    raise SolverError::BadInputData(
      "CscBuilder::push_triu rejected lower-triangular entry (" +
      row.to_string() +
      ", " +
      col.to_string() +
      ")",
    )
  }
  self.push(row, col, val)
}

///|
/// Push a symmetric matrix entry, automatically folding `(row, col)` into the upper triangle.
pub fn CscBuilder::push_sym(
  self : CscBuilder,
  row : Int32,
  col : Int32,
  val : Double,
) -> Unit raise SolverError {
  if self.m != self.n {
    raise SolverError::BadInputData(
      "CscBuilder::push_sym requires a square matrix",
    )
  }
  if row <= col {
    self.push(row, col, val)
  } else {
    self.push(col, row, val)
  }
}

///|
pub fn CscBuilder::push_triplets(
  self : CscBuilder,
  entries : ArrayView[(Int32, Int32, Double)],
) -> Unit raise SolverError {
  for entry in entries {
    let (r, c, v) = entry
    self.push(r, c, v)
  }
}

///|
pub fn CscBuilder::push_diag(
  self : CscBuilder,
  start_row : Int32,
  start_col : Int32,
  vals : ArrayView[Double],
) -> Unit raise SolverError {
  for k in 0..<vals.length() {
    self.push(start_row + k, start_col + k, vals[k])
  }
}

///|
pub fn CscBuilder::push_identity_block(
  self : CscBuilder,
  start_row : Int32,
  start_col : Int32,
  dim : Int32,
  scale~ : Double = 1.0,
) -> Unit raise SolverError {
  if dim < 0 {
    raise SolverError::BadInputData(
      "Identity block dimension must be nonnegative",
    )
  }
  if !scale.is_finite() {
    raise SolverError::BadInputData("Identity block scale must be finite")
  }
  for k in 0..<dim {
    self.push(start_row + k, start_col + k, scale)
  }
}

///|
pub fn CscBuilder::push_dense_block(
  self : CscBuilder,
  start_row : Int32,
  start_col : Int32,
  block : ArrayView[Array[Double]],
) -> Unit raise SolverError {
  for i in 0..<block.length() {
    let row = block[i]
    for j in 0..<row.length() {
      let v = row[j]
      if !v.is_finite() {
        raise SolverError::BadInputData(
          "Dense block contains non-finite value at (" +
          (start_row + i).to_string() +
          ", " +
          (start_col + j).to_string() +
          ")",
        )
      }
      if v != 0.0 {
        self.push(start_row + i, start_col + j, v)
      }
    }
  }
}

///|
fn assemble_csc_from_triplets(
  m : Int32,
  n : Int32,
  rows : ArrayView[Int32],
  cols : ArrayView[Int32],
  vals : ArrayView[Double],
  triu_filter : Bool,
  strict_triu : Bool,
  drop_zeros : Bool,
) -> CscMatrix raise SolverError {
  let count = vals.length()
  if rows.length() != count || cols.length() != count {
    raise SolverError::BadInputData(
      "Triplet arrays rows/cols/vals must have equal length",
    )
  }
  if m < 0 || n < 0 {
    raise SolverError::BadInputData("Matrix dimensions must be nonnegative")
  }
  if (triu_filter || strict_triu) && m != n {
    raise SolverError::BadInputData(
      "Upper-triangular assembly requires a square matrix",
    )
  }
  let keep_idx : Array[Int32] = []
  for k in 0..<count {
    let r = rows[k]
    let c = cols[k]
    let v = vals[k]
    if r < 0 || r >= m || c < 0 || c >= n {
      raise SolverError::BadInputData(
        "Triplet index (" +
        r.to_string() +
        ", " +
        c.to_string() +
        ") out of bounds for " +
        m.to_string() +
        "x" +
        n.to_string() +
        " matrix",
      )
    }
    if !v.is_finite() {
      raise SolverError::BadInputData(
        "Triplet value at (" +
        r.to_string() +
        ", " +
        c.to_string() +
        ") is not finite",
      )
    }
    if r > c {
      if strict_triu {
        raise SolverError::BadInputData(
          "Lower-triangular entry (" +
          r.to_string() +
          ", " +
          c.to_string() +
          ") rejected in strict upper-triangular mode",
        )
      }
      if triu_filter {
        continue
      }
    }
    keep_idx.push(k)
  }
  keep_idx.sort_by(fn(a, b) {
    if cols[a] != cols[b] {
      cols[a].compare(cols[b])
    } else {
      rows[a].compare(rows[b])
    }
  })
  let colptr = Array::make(n + 1, 0)
  let rowval : Array[Int32] = []
  let nzval : Array[Double] = []
  let mut cur_col = 0
  let mut idx = 0
  while idx < keep_idx.length() {
    let k0 = keep_idx[idx]
    let r = rows[k0]
    let c = cols[k0]
    while cur_col < c {
      colptr[cur_col + 1] = rowval.length()
      cur_col += 1
    }
    let mut sum = vals[k0]
    idx += 1
    while idx < keep_idx.length() {
      let kn = keep_idx[idx]
      if cols[kn] == c && rows[kn] == r {
        sum += vals[kn]
        idx += 1
      } else {
        break
      }
    }
    if !sum.is_finite() {
      raise SolverError::BadInputData(
        "Merged triplet entry (" +
        r.to_string() +
        ", " +
        c.to_string() +
        ") overflowed to non-finite value",
      )
    }
    if !drop_zeros || sum != 0.0 {
      rowval.push(r)
      nzval.push(sum)
    }
  }
  while cur_col < n {
    colptr[cur_col + 1] = rowval.length()
    cur_col += 1
  }
  let mat : CscMatrix = { m, n, colptr, rowval, nzval, }
  mat.check_format() catch {
    _ =>
      raise SolverError::BadInputData("Assembled CSC matrix failed validation")
  }
  mat
}

///|
/// Build a canonical CSC matrix, merging duplicate `(row, col)` entries by summation.
pub fn CscBuilder::build(
  self : CscBuilder,
  drop_zeros~ : Bool = false,
) -> CscMatrix raise SolverError {
  assemble_csc_from_triplets(
    self.m,
    self.n,
    self.rows[:],
    self.cols[:],
    self.vals[:],
    false,
    false,
    drop_zeros,
  )
}

///|
/// Build an upper-triangular CSC matrix for symmetric quadratic objectives (`P`).
/// When `strict = true`, any lower-triangular entry (`row > col`) raises `BadInputData`;
/// when `strict = false`, lower-triangular entries are discarded before merging duplicates.
pub fn CscBuilder::build_triu(
  self : CscBuilder,
  strict~ : Bool = false,
  drop_zeros~ : Bool = false,
) -> CscMatrix raise SolverError {
  assemble_csc_from_triplets(
    self.m,
    self.n,
    self.rows[:],
    self.cols[:],
    self.vals[:],
    true,
    strict,
    drop_zeros,
  )
}

///|
/// Safe non-aborting triplet constructor returning a validated `CscMatrix`.
pub fn CscMatrix::try_from_triplets(
  m : Int32,
  n : Int32,
  rows : ArrayView[Int32],
  cols : ArrayView[Int32],
  vals : ArrayView[Double],
  drop_zeros~ : Bool = false,
) -> CscMatrix raise SolverError {
  assemble_csc_from_triplets(m, n, rows, cols, vals, false, false, drop_zeros)
}

///|
#derive(Eq, Debug)
pub(all) struct ProblemValidationReport {
  n_vars : Int32
  n_constraints : Int32
  p_nnz : Int32
  a_nnz : Int32
  p_is_triu : Bool
  has_zero_dim_cone : Bool
  cone_count : Int32
  warnings : Array[String]
}

///|
fn validate_cone_spec(cone : SupportedConeT) -> Unit raise SolverError {
  match cone {
    ZeroConeT(d)
    | NonnegativeConeT(d)
    | SecondOrderConeT(d)
    | PSDTriangleConeT(d) =>
      if d < 0 {
        raise SolverError::BadInputData(
          "Cone dimension cannot be negative: " + cone.to_string(),
        )
      }
    PowerConeT(alpha) =>
      if !alpha.is_finite() || alpha <= 0.0 || alpha >= 1.0 {
        raise SolverError::BadInputData(
          "PowerConeT alpha must be finite and in (0, 1)",
        )
      }
    GenPowerConeT(alpha, dim2) => {
      if alpha.length() == 0 || dim2 <= 0 {
        raise SolverError::BadInputData(
          "GenPowerConeT dimensions must be positive",
        )
      }
      let mut asum = 0.0
      for ai in alpha {
        if !ai.is_finite() || ai <= 0.0 {
          raise SolverError::BadInputData(
            "GenPowerConeT alpha entries must be finite and positive",
          )
        }
        asum += ai
      }
      if (asum - 1.0).abs() > 1.0e-8 {
        raise SolverError::BadInputData(
          "GenPowerConeT alpha entries must sum to 1",
        )
      }
    }
    ExponentialConeT => ()
  }
}

///|
/// Thoroughly validate `(P, q, A, b, cones)` prior to constructing a solver,
/// reporting structural diagnostics and non-fatal modeling warnings.
pub fn validate_problem(
  p : CscMatrix,
  q : ArrayView[Double],
  a : CscMatrix,
  b : ArrayView[Double],
  cones : ArrayView[SupportedConeT],
) -> ProblemValidationReport raise SolverError {
  p.check_format() catch {
    _ => raise SolverError::BadInputData("P has invalid CSC format")
  }
  a.check_format() catch {
    _ => raise SolverError::BadInputData("A has invalid CSC format")
  }
  if !p.is_square() {
    raise SolverError::BadInputData("P must be square")
  }
  let n = q.length()
  let m = b.length()
  if p.ncols() != n {
    raise SolverError::BadInputData(
      "P dimension (" +
      p.ncols().to_string() +
      ") does not match q length (" +
      n.to_string() +
      ")",
    )
  }
  if a.ncols() != n {
    raise SolverError::BadInputData(
      "A column count (" +
      a.ncols().to_string() +
      ") does not match q length (" +
      n.to_string() +
      ")",
    )
  }
  if a.nrows() != m {
    raise SolverError::BadInputData(
      "A row count (" +
      a.nrows().to_string() +
      ") does not match b length (" +
      m.to_string() +
      ")",
    )
  }
  let warnings : Array[String] = []
  let mut p_explicit_zeros = 0
  for i in 0..<p.nzval.length() {
    let v = p.nzval[i]
    if !v.is_finite() {
      raise SolverError::BadInputData(
        "P contains non-finite value at nzval index " + i.to_string(),
      )
    }
    if v == 0.0 {
      p_explicit_zeros += 1
    }
  }
  for i in 0..<a.nzval.length() {
    if !a.nzval[i].is_finite() {
      raise SolverError::BadInputData(
        "A contains non-finite value at nzval index " + i.to_string(),
      )
    }
  }
  for i in 0..<n {
    if !q[i].is_finite() {
      raise SolverError::BadInputData(
        "q contains non-finite value at index " + i.to_string(),
      )
    }
  }
  let mut cone_vars = 0
  let mut has_zero_dim_cone = false
  let mut has_unbounded_nonneg = false
  let infbound = get_infinity()
  for c in cones {
    validate_cone_spec(c)
    let nv = c.nvars()
    if nv == 0 {
      has_zero_dim_cone = true
    }
    if cone_vars + nv > m {
      raise SolverError::BadInputData(
        "Total cone dimension exceeds constraint count b.length()",
      )
    }
    match c {
      NonnegativeConeT(_) =>
        for k in 0..<nv {
          let bi = b[cone_vars + k]
          if bi.is_nan() || bi == @double.neg_infinity {
            raise SolverError::BadInputData(
              "b contains invalid value at NonnegativeConeT row " +
              (cone_vars + k).to_string(),
            )
          }
          if bi >= infbound || bi == @double.infinity {
            has_unbounded_nonneg = true
          }
        }
      _ =>
        for k in 0..<nv {
          if !b[cone_vars + k].is_finite() {
            raise SolverError::BadInputData(
              "b contains non-finite value at row " +
              (cone_vars + k).to_string(),
            )
          }
        }
    }
    cone_vars += nv
  }
  if cone_vars != m {
    raise SolverError::BadInputData(
      "Total cone dimension (" +
      cone_vars.to_string() +
      ") does not match b length (" +
      m.to_string() +
      ")",
    )
  }
  let p_is_triu = p.is_triu()
  if !p_is_triu {
    warnings.push(
      "P contains lower-triangular entries; solver will extract its upper triangle",
    )
  }
  if has_zero_dim_cone {
    warnings.push(
      "Problem contains a zero-dimensional cone that will be collapsed",
    )
  }
  if p_explicit_zeros > 0 {
    warnings.push(
      "P contains " +
      p_explicit_zeros.to_string() +
      " explicit structural zero(s)",
    )
  }
  if has_unbounded_nonneg {
    warnings.push(
      "NonnegativeConeT contains unbounded RHS entries; presolve will eliminate them when enabled",
    )
  }
  {
    n_vars: n,
    n_constraints: m,
    p_nnz: p.nnz(),
    a_nnz: a.nnz(),
    p_is_triu,
    has_zero_dim_cone,
    cone_count: cones.length(),
    warnings,
  }
}

///|
/// High-level incremental conic problem builder that keeps `P`, `q`, `A`, `b`, and `cones`
/// synchronized by construction.
pub struct ProblemBuilder {
  priv n : Int32
  priv p_builder : CscBuilder
  priv q : Array[Double]
  priv a_rows : Array[Int32]
  priv a_cols : Array[Int32]
  priv a_vals : Array[Double]
  priv b : Array[Double]
  priv cones : Array[SupportedConeT]
}

///|
pub fn ProblemBuilder::new(n_vars : Int32) -> ProblemBuilder raise SolverError {
  if n_vars < 0 {
    raise SolverError::BadInputData("n_vars must be nonnegative")
  }
  {
    n: n_vars,
    p_builder: CscBuilder::square(n_vars),
    q: Array::make(n_vars, 0.0),
    a_rows: [],
    a_cols: [],
    a_vals: [],
    b: [],
    cones: [],
  }
}

///|
pub fn ProblemBuilder::nvars(self : ProblemBuilder) -> Int32 {
  self.n
}

///|
pub fn ProblemBuilder::nconstraints(self : ProblemBuilder) -> Int32 {
  self.b.length()
}

///|
/// Add a symmetric entry to quadratic cost matrix `P` (objective `0.5 * x^T P x + q^T x`).
/// Lower-triangular indices `(i > j)` are folded into the upper triangle `(j, i)`.
pub fn ProblemBuilder::add_quad_term(
  self : ProblemBuilder,
  i : Int32,
  j : Int32,
  coeff : Double,
) -> Unit raise SolverError {
  self.p_builder.push_sym(i, j, coeff)
}

///|
pub fn ProblemBuilder::set_linear_term(
  self : ProblemBuilder,
  i : Int32,
  coeff : Double,
) -> Unit raise SolverError {
  if i < 0 || i >= self.n {
    raise SolverError::BadInputData(
      "Linear term index " + i.to_string() + " out of bounds",
    )
  }
  if !coeff.is_finite() {
    raise SolverError::BadInputData("Linear term coefficient must be finite")
  }
  self.q[i] = coeff
}

///|
pub fn ProblemBuilder::add_linear_term(
  self : ProblemBuilder,
  i : Int32,
  coeff : Double,
) -> Unit raise SolverError {
  if i < 0 || i >= self.n {
    raise SolverError::BadInputData(
      "Linear term index " + i.to_string() + " out of bounds",
    )
  }
  if !coeff.is_finite() {
    raise SolverError::BadInputData("Linear term coefficient must be finite")
  }
  self.q[i] += coeff
}

///|
pub fn ProblemBuilder::set_q(
  self : ProblemBuilder,
  q : ArrayView[Double],
) -> Unit raise SolverError {
  if q.length() != self.n {
    raise SolverError::BadInputData(
      "q length (" +
      q.length().to_string() +
      ") does not match n_vars (" +
      self.n.to_string() +
      ")",
    )
  }
  for i in 0..<self.n {
    if !q[i].is_finite() {
      raise SolverError::BadInputData(
        "q contains non-finite value at index " + i.to_string(),
      )
    }
    self.q[i] = q[i]
  }
}

///|
fn ProblemBuilder::push_row(
  self : ProblemBuilder,
  terms : ArrayView[(Int32, Double)],
  rhs : Double,
  scale : Double,
) -> Unit raise SolverError {
  if rhs.is_nan() {
    raise SolverError::BadInputData("Constraint RHS cannot be NaN")
  }
  let row_idx = self.b.length()
  for term in terms {
    let (col, val) = term
    if col < 0 || col >= self.n {
      raise SolverError::BadInputData(
        "Constraint column index " + col.to_string() + " out of bounds",
      )
    }
    if !val.is_finite() {
      raise SolverError::BadInputData(
        "Constraint coefficient at col " + col.to_string() + " must be finite",
      )
    }
    self.a_rows.push(row_idx)
    self.a_cols.push(col)
    self.a_vals.push(val * scale)
  }
  self.b.push(rhs * scale)
}

///|
fn ProblemBuilder::append_zero_cone_row(self : ProblemBuilder) -> Unit {
  let len = self.cones.length()
  if len > 0 {
    match self.cones[len - 1] {
      ZeroConeT(d) => {
        self.cones[len - 1] = ZeroConeT(d + 1)
        return
      }
      _ => ()
    }
  }
  self.cones.push(ZeroConeT(1))
}

///|
fn ProblemBuilder::append_nonneg_cone_row(self : ProblemBuilder) -> Unit {
  let len = self.cones.length()
  if len > 0 {
    match self.cones[len - 1] {
      NonnegativeConeT(d) => {
        self.cones[len - 1] = NonnegativeConeT(d + 1)
        return
      }
      _ => ()
    }
  }
  self.cones.push(NonnegativeConeT(1))
}

///|
/// Add linear equality constraint `sum(a_i * x_i) == rhs`.
pub fn ProblemBuilder::add_eq_constraint(
  self : ProblemBuilder,
  terms : ArrayView[(Int32, Double)],
  rhs : Double,
) -> Unit raise SolverError {
  if !rhs.is_finite() {
    raise SolverError::BadInputData("Equality constraint RHS must be finite")
  }
  self.push_row(terms, rhs, 1.0)
  self.append_zero_cone_row()
}

///|
/// Add linear inequality constraint `sum(a_i * x_i) <= rhs`.
pub fn ProblemBuilder::add_le_constraint(
  self : ProblemBuilder,
  terms : ArrayView[(Int32, Double)],
  rhs : Double,
) -> Unit raise SolverError {
  if rhs.is_nan() || rhs == @double.neg_infinity {
    raise SolverError::BadInputData(
      "Inequality upper bound RHS cannot be NaN or -infinity",
    )
  }
  self.push_row(terms, rhs, 1.0)
  self.append_nonneg_cone_row()
}

///|
/// Add linear inequality constraint `sum(a_i * x_i) >= rhs`.
pub fn ProblemBuilder::add_ge_constraint(
  self : ProblemBuilder,
  terms : ArrayView[(Int32, Double)],
  rhs : Double,
) -> Unit raise SolverError {
  if rhs.is_nan() || rhs == @double.infinity {
    raise SolverError::BadInputData(
      "Inequality lower bound RHS cannot be NaN or +infinity",
    )
  }
  self.push_row(terms, rhs, -1.0)
  self.append_nonneg_cone_row()
}

///|
/// Add variable box bounds `lower <= x[var_idx] <= upper`.
pub fn ProblemBuilder::add_box_bounds(
  self : ProblemBuilder,
  var_idx : Int32,
  lower : Double?,
  upper : Double?,
) -> Unit raise SolverError {
  if var_idx < 0 || var_idx >= self.n {
    raise SolverError::BadInputData(
      "Box bound variable index " + var_idx.to_string() + " out of bounds",
    )
  }
  match lower {
    Some(lo) => self.add_ge_constraint([(var_idx, 1.0)][:], lo)
    None => ()
  }
  match upper {
    Some(hi) => self.add_le_constraint([(var_idx, 1.0)][:], hi)
    None => ()
  }
}

///|
/// Append a conic constraint block `A_block * x + s = rhs, s in cone`.
pub fn ProblemBuilder::add_cone_block(
  self : ProblemBuilder,
  rows : ArrayView[Array[(Int32, Double)]],
  rhs : ArrayView[Double],
  cone : SupportedConeT,
) -> Unit raise SolverError {
  validate_cone_spec(cone)
  let nv = cone.nvars()
  if rows.length() != nv || rhs.length() != nv {
    raise SolverError::BadInputData(
      "Cone block rows/rhs length must equal cone dimension (" +
      nv.to_string() +
      ")",
    )
  }
  for k in 0..<nv {
    match cone {
      NonnegativeConeT(_) =>
        if rhs[k].is_nan() || rhs[k] == @double.neg_infinity {
          raise SolverError::BadInputData(
            "Invalid NonnegativeConeT RHS at local row " + k.to_string(),
          )
        }
      _ =>
        if !rhs[k].is_finite() {
          raise SolverError::BadInputData(
            "Non-finite cone RHS at local row " + k.to_string(),
          )
        }
    }
    self.push_row(rows[k][:], rhs[k], 1.0)
  }
  self.cones.push(cone)
}

///|
/// Assemble `(P, q, A, b, cones)` and run full pre-solve validation.
pub fn ProblemBuilder::build(
  self : ProblemBuilder,
  drop_zeros~ : Bool = false,
) -> (CscMatrix, Array[Double], CscMatrix, Array[Double], Array[SupportedConeT]) raise SolverError {
  let p = self.p_builder.build_triu(strict=true, drop_zeros~)
  let m = self.b.length()
  let a = assemble_csc_from_triplets(
    m,
    self.n,
    self.a_rows[:],
    self.a_cols[:],
    self.a_vals[:],
    false,
    false,
    drop_zeros,
  )
  let q_out = self.q.copy()
  let b_out = self.b.copy()
  let cones_out = self.cones.copy()
  ignore(validate_problem(p, q_out[:], a, b_out[:], cones_out[:]))
  (p, q_out, a, b_out, cones_out)
}

///|
/// Build matrices and instantiate a `DefaultSolver` in one step.
pub fn ProblemBuilder::build_solver(
  self : ProblemBuilder,
  settings~ : DefaultSettings = DefaultSettings::default(),
  drop_zeros~ : Bool = false,
) -> DefaultSolver raise SolverError {
  let (p, q, a, b, cones) = self.build(drop_zeros~)
  DefaultSolver::new(p, q[:], a, b[:], cones[:], settings)
}
