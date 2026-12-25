///|
/// Pure-MoonBit zero-dependency MPS / QPS parser supporting LP and QP problems
/// (`NAME`, `OBJSENSE`, `OBJNAME`, `ROWS`, `COLUMNS`, `RHS`, `RANGES`, `BOUNDS`,
/// `QUADOBJ`, `QMATRIX`, `ENDATA`), converting directly into Clarabel standard
/// conic form (`ZeroConeT` + `NonnegativeConeT`).

///|
/// Parsed LP / QP problem in Clarabel standard conic form produced by `parse_mps`.
#derive(Debug)
pub(all) struct MpsProblem {
  name : String
  sense : String
  var_names : Array[String]
  row_names : Array[String]
  obj_offset : Double
  p : CscMatrix
  q : Array[Double]
  a : CscMatrix
  b : Array[Double]
  cones : Array[SupportedConeT]
}

///|
/// Construct a `DefaultSolver` directly from a parsed MPS/QPS problem.
pub fn MpsProblem::to_solver(
  self : MpsProblem,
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
/// Validate the parsed MPS/QPS matrices and cones before solving.
pub fn MpsProblem::validate(
  self : MpsProblem,
) -> ProblemValidationReport raise SolverError {
  validate_problem(self.p, self.q[:], self.a, self.b[:], self.cones[:])
}

///|
/// Convert Clarabel's minimized objective value back to the MPS/QPS problem's
/// original objective sense (`MIN` or `MAX`) and constant offset.
pub fn MpsProblem::true_objective(
  self : MpsProblem,
  solver_obj : Double,
) -> Double {
  if self.sense == "MAX" {
    -solver_obj + self.obj_offset
  } else {
    solver_obj + self.obj_offset
  }
}

///|
fn ascii_upper(s : String) -> String {
  let sb = StringBuilder()
  for ch in s {
    let cp = ch.to_int()
    if cp >= 97 && cp <= 122 {
      sb.write_char(Int32::unsafe_to_char(cp - 32))
    } else {
      sb.write_char(ch)
    }
  }
  sb.to_string()
}

///|
fn strip_cr(line : String) -> String {
  let n = line.length()
  if n > 0 && line[n - 1] == '\r' {
    line[0:n - 1].to_owned()
  } else {
    line
  }
}

///|
fn split_lines(input : String) -> Array[String] {
  let lines : Array[String] = []
  let sb = StringBuilder()
  for ch in input {
    if ch == '\n' {
      lines.push(strip_cr(sb.to_string()))
      sb.reset()
    } else {
      sb.write_char(ch)
    }
  }
  let tail = strip_cr(sb.to_string())
  if tail.length() > 0 || lines.length() == 0 {
    lines.push(tail)
  }
  lines
}

///|
fn trim_ascii(s : String) -> String {
  let n = s.length()
  let mut a = 0
  while a < n && (s[a] == ' ' || s[a] == '\t' || s[a] == '\r') {
    a += 1
  }
  let mut b = n
  while b > a && (s[b - 1] == ' ' || s[b - 1] == '\t' || s[b - 1] == '\r') {
    b -= 1
  }
  if a == 0 && b == n {
    s
  } else {
    s[a:b].to_owned()
  }
}

///|
fn fixed_field(line : String, start : Int32, stop : Int32) -> String {
  let n = line.length()
  if start >= n {
    return ""
  }
  let end_i = if stop < n { stop } else { n }
  if end_i <= start {
    return ""
  }
  trim_ascii(line[start:end_i].to_owned())
}

///|
fn has_internal_space(s : String) -> Bool {
  for ch in s {
    if ch == ' ' || ch == '\t' {
      return true
    }
  }
  false
}

///|
fn detect_fixed_column_mps(lines : Array[String]) -> Bool {
  let mut in_rows = false
  for raw_line in lines {
    if raw_line.length() == 0 || raw_line[0] == '*' {
      continue
    }
    let c0 = raw_line[0]
    if c0 != ' ' && c0 != '\t' {
      let toks = split_ws(raw_line)
      if toks.length() > 0 {
        let hdr = ascii_upper(toks[0])
        if hdr == "ROWS" {
          in_rows = true
        } else if in_rows {
          break
        }
      }
      continue
    }
    if in_rows {
      // Classic IBM fixed-column MPS: row type in cols 1..3, 8-char name in cols 4..12.
      // Embedded spaces in row names (e.g. Netlib `forplan.mps`: ` E  DEDO3 1R`, ` L  BR   1 1`)
      // require fixed-column slicing instead of whitespace tokenization.
      let f2 = fixed_field(raw_line, 4, 12)
      if has_internal_space(f2) {
        return true
      }
    }
  }
  false
}

///|
fn split_ws(line : String) -> Array[String] {
  let tokens : Array[String] = []
  let sb = StringBuilder()
  let mut in_tok = false
  for ch in line {
    if ch == ' ' || ch == '\t' || ch == '\r' {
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
fn parse_numeric_double(tok : String) -> Double raise SolverError {
  // Normalize Fortran 'D'/'d' exponent notation and optional leading '+'
  let sb = StringBuilder()
  let mut idx = 0
  for ch in tok {
    if idx == 0 && ch == '+' {
      idx += 1
      continue
    }
    if ch == 'D' || ch == 'd' {
      sb.write_char('e')
    } else {
      sb.write_char(ch)
    }
    idx += 1
  }
  let normalized = sb.to_string()
  let val = @string.parse_double(normalized) catch {
    _ =>
      raise SolverError::BadInputData("Invalid floating-point number: " + tok)
  }
  if !val.is_finite() {
    raise SolverError::BadInputData("Non-finite floating-point number: " + tok)
  }
  val
}

///|
priv enum MpsSection {
  NoneSec
  ObjSenseSec
  ObjNameSec
  RowsSec
  ColumnsSec
  RhsSec
  RangesSec
  BoundsSec
  QuadObjSec
  QMatrixSec
}

///|
priv enum MpsRowType {
  RowN
  RowE
  RowL
  RowG
}

///|
priv struct MpsVarBound {
  mut lb : Double
  mut ub : Double
  mut has_lo : Bool
  mut has_up : Bool
}

///|
/// Parse an LP or QP problem from MPS/QPS text format into a `MpsProblem`
/// ready for Clarabel (`to_solver()`).
///
/// Supported sections:
/// - `NAME`, `OBJSENSE` (`MIN`/`MAX`), `OBJNAME`
/// - `ROWS` (`N`, `E`, `L`, `G`)
/// - `COLUMNS` (including skipping `'MARKER'` lines and summing duplicates)
/// - `RHS`, `RANGES`
/// - `BOUNDS` (`LO`, `UP`, `FX`, `FR`, `MI`, `PL`, `BV`, `LI`, `UI`)
/// - `QUADOBJ` (single triangle of `P` in `0.5 x^T P x`)
/// - `QMATRIX` (full symmetric `P` in `0.5 x^T P x`)
/// - `ENDATA`
pub fn parse_mps(input : String) -> MpsProblem raise SolverError {
  let lines = split_lines(input)
  let fixed_col = detect_fixed_column_mps(lines)
  let mut name = "unnamed"
  let mut sense = "MIN"
  let mut obj_row_name : String? = None
  let mut section : MpsSection = NoneSec
  let mut saw_rows = false

  // Rows storage
  let row_names : Array[String] = []
  let row_types : Array[MpsRowType] = []
  let row_map : Map[String, Int32] = Map([])
  let row_terms : Array[Array[(Int32, Double)]] = []
  let row_rhs : Array[Double] = []
  let row_has_range : Array[Bool] = []
  let row_range : Array[Double] = []

  // Variables storage
  let var_names : Array[String] = []
  let var_map : Map[String, Int32] = Map([])
  let var_bounds : Array[MpsVarBound] = []
  let q_raw : Array[Double] = []

  // Quadratic objective triplets (canonicalized to upper triangle r <= c)
  let p_triplets : Array[(Int32, Int32, Double)] = []

  // First vector name tracking for RHS / RANGES / BOUNDS
  let mut active_rhs_name : String? = None
  let mut active_range_name : String? = None
  let mut active_bound_name : String? = None

  fn get_or_add_var(vname : String) -> Int32 {
    match var_map.get(vname) {
      Some(idx) => idx
      None => {
        let idx = var_names.length()
        var_names.push(vname)
        var_map[vname] = idx
        var_bounds.push({
          lb: 0.0,
          ub: @double.infinity,
          has_lo: false,
          has_up: false,
        })
        q_raw.push(0.0)
        idx
      }
    }
  }

  for raw_line in lines {
    if raw_line.length() == 0 {
      continue
    }
    let c0 = raw_line[0]
    if c0 == '*' {
      continue
    }
    let tokens = split_ws(raw_line)
    if tokens.length() == 0 {
      continue
    }
    // Section header starts at column 0 (non-whitespace)
    if c0 != ' ' && c0 != '\t' {
      let hdr = ascii_upper(tokens[0])
      if hdr == "NAME" {
        if tokens.length() >= 2 {
          name = tokens[1]
        }
        section = NoneSec
      } else if hdr == "OBJSENSE" {
        if tokens.length() >= 2 {
          let s_tok = ascii_upper(tokens[1])
          if s_tok == "MAX" || s_tok == "MAXIMIZE" {
            sense = "MAX"
          } else if s_tok == "MIN" || s_tok == "MINIMIZE" {
            sense = "MIN"
          } else {
            raise SolverError::BadInputData("Unknown OBJSENSE: " + tokens[1])
          }
          section = NoneSec
        } else {
          section = ObjSenseSec
        }
      } else if hdr == "OBJNAME" {
        if tokens.length() >= 2 {
          obj_row_name = Some(tokens[1])
          section = NoneSec
        } else {
          section = ObjNameSec
        }
      } else if hdr == "ROWS" {
        saw_rows = true
        section = RowsSec
      } else if hdr == "COLUMNS" {
        section = ColumnsSec
      } else if hdr == "RHS" {
        section = RhsSec
      } else if hdr == "RANGES" {
        section = RangesSec
      } else if hdr == "BOUNDS" {
        section = BoundsSec
      } else if hdr == "QUADOBJ" || hdr == "QSECTION" {
        section = QuadObjSec
      } else if hdr == "QMATRIX" {
        section = QMatrixSec
      } else if hdr == "ENDATA" {
        break
      } else {
        raise SolverError::BadInputData("Unsupported MPS section: " + tokens[0])
      }
      continue
    }

    // Body line inside current section
    match section {
      NoneSec => continue
      ObjSenseSec => {
        let s_tok = ascii_upper(tokens[0])
        if s_tok == "MAX" || s_tok == "MAXIMIZE" {
          sense = "MAX"
        } else if s_tok == "MIN" || s_tok == "MINIMIZE" {
          sense = "MIN"
        } else {
          raise SolverError::BadInputData("Unknown OBJSENSE: " + tokens[0])
        }
        section = NoneSec
      }
      ObjNameSec => {
        obj_row_name = Some(tokens[0])
        section = NoneSec
      }
      RowsSec => {
        let (rtype_s, rname) = if fixed_col {
          let rt = fixed_field(raw_line, 1, 4)
          let rn = fixed_field(raw_line, 4, 12)
          if rt.length() == 0 || rn.length() == 0 {
            raise SolverError::BadInputData(
              "Malformed fixed-column MPS ROWS line: " + raw_line,
            )
          }
          (ascii_upper(rt), rn)
        } else {
          if tokens.length() < 2 {
            raise SolverError::BadInputData(
              "Malformed MPS ROWS line: " + raw_line,
            )
          }
          (ascii_upper(tokens[0]), tokens[1])
        }
        if row_map.contains(rname) {
          raise SolverError::BadInputData("Duplicate MPS row name: " + rname)
        }
        let rtype : MpsRowType = if rtype_s == "N" {
          match obj_row_name {
            None => obj_row_name = Some(rname)
            Some(_) => ()
          }
          RowN
        } else if rtype_s == "E" {
          RowE
        } else if rtype_s == "L" {
          RowL
        } else if rtype_s == "G" {
          RowG
        } else {
          raise SolverError::BadInputData("Invalid MPS row type: " + rtype_s)
        }
        let ridx = row_names.length()
        row_names.push(rname)
        row_types.push(rtype)
        row_map[rname] = ridx
        row_terms.push([])
        row_rhs.push(0.0)
        row_has_range.push(false)
        row_range.push(0.0)
      }
      ColumnsSec => {
        if raw_line.contains("'MARKER'") {
          continue
        }
        let pairs : Array[(String, Double)] = []
        let cname = if fixed_col {
          let cn = fixed_field(raw_line, 4, 12)
          let f3 = fixed_field(raw_line, 14, 22)
          let f4 = fixed_field(raw_line, 24, 36)
          let f5 = fixed_field(raw_line, 39, 47)
          let f6 = fixed_field(raw_line, 49, 61)
          if cn.length() == 0 || f3.length() == 0 || f4.length() == 0 {
            raise SolverError::BadInputData(
              "Malformed fixed-column MPS COLUMNS line: " + raw_line,
            )
          }
          pairs.push((f3, parse_numeric_double(f4)))
          if f5.length() > 0 && f6.length() > 0 {
            pairs.push((f5, parse_numeric_double(f6)))
          }
          cn
        } else {
          if tokens.length() < 3 || tokens.length() % 2 == 0 {
            raise SolverError::BadInputData(
              "Malformed MPS COLUMNS line: " + raw_line,
            )
          }
          let mut t = 1
          while t + 1 < tokens.length() {
            pairs.push((tokens[t], parse_numeric_double(tokens[t + 1])))
            t += 2
          }
          tokens[0]
        }
        let col_idx = get_or_add_var(cname)
        for pair in pairs {
          let (rname, val) = pair
          match row_map.get(rname) {
            Some(ridx) =>
              match row_types[ridx] {
                RowN =>
                  match obj_row_name {
                    Some(oname) => if oname == rname { q_raw[col_idx] += val }
                    None => ()
                  }
                _ => row_terms[ridx].push((col_idx, val))
              }
            None =>
              raise SolverError::BadInputData(
                "Unknown row in COLUMNS: " + rname,
              )
          }
        }
      }
      RhsSec => {
        let pairs : Array[(String, Double)] = []
        let rvec_name = if fixed_col {
          let rv = fixed_field(raw_line, 4, 12)
          let f3 = fixed_field(raw_line, 14, 22)
          let f4 = fixed_field(raw_line, 24, 36)
          let f5 = fixed_field(raw_line, 39, 47)
          let f6 = fixed_field(raw_line, 49, 61)
          if f3.length() == 0 || f4.length() == 0 {
            raise SolverError::BadInputData(
              "Malformed fixed-column MPS RHS line: " + raw_line,
            )
          }
          pairs.push((f3, parse_numeric_double(f4)))
          if f5.length() > 0 && f6.length() > 0 {
            pairs.push((f5, parse_numeric_double(f6)))
          }
          rv
        } else {
          // Support named RHS (3 or 5 tokens) and anonymous RHS (2 or 4 tokens)
          let (rv, start_t) = if tokens.length() % 2 == 1 {
            (tokens[0], 1)
          } else {
            ("", 0)
          }
          if tokens.length() - start_t < 2 {
            raise SolverError::BadInputData(
              "Malformed MPS RHS line: " + raw_line,
            )
          }
          let mut t = start_t
          while t + 1 < tokens.length() {
            pairs.push((tokens[t], parse_numeric_double(tokens[t + 1])))
            t += 2
          }
          rv
        }
        match active_rhs_name {
          None => active_rhs_name = Some(rvec_name)
          Some(existing) => if existing != rvec_name { continue }
        }
        for pair in pairs {
          let (rname, val) = pair
          match row_map.get(rname) {
            Some(ridx) => row_rhs[ridx] = val
            None =>
              raise SolverError::BadInputData("Unknown row in RHS: " + rname)
          }
        }
      }
      RangesSec => {
        let pairs : Array[(String, Double)] = []
        let rvec_name = if fixed_col {
          let rv = fixed_field(raw_line, 4, 12)
          let f3 = fixed_field(raw_line, 14, 22)
          let f4 = fixed_field(raw_line, 24, 36)
          let f5 = fixed_field(raw_line, 39, 47)
          let f6 = fixed_field(raw_line, 49, 61)
          if f3.length() == 0 || f4.length() == 0 {
            raise SolverError::BadInputData(
              "Malformed fixed-column MPS RANGES line: " + raw_line,
            )
          }
          pairs.push((f3, parse_numeric_double(f4)))
          if f5.length() > 0 && f6.length() > 0 {
            pairs.push((f5, parse_numeric_double(f6)))
          }
          rv
        } else {
          let (rv, start_t) = if tokens.length() % 2 == 1 {
            (tokens[0], 1)
          } else {
            ("", 0)
          }
          if tokens.length() - start_t < 2 {
            raise SolverError::BadInputData(
              "Malformed MPS RANGES line: " + raw_line,
            )
          }
          let mut t = start_t
          while t + 1 < tokens.length() {
            pairs.push((tokens[t], parse_numeric_double(tokens[t + 1])))
            t += 2
          }
          rv
        }
        match active_range_name {
          None => active_range_name = Some(rvec_name)
          Some(existing) => if existing != rvec_name { continue }
        }
        for pair in pairs {
          let (rname, val) = pair
          match row_map.get(rname) {
            Some(ridx) => {
              row_has_range[ridx] = true
              row_range[ridx] = val
            }
            None =>
              raise SolverError::BadInputData("Unknown row in RANGES: " + rname)
          }
        }
      }
      BoundsSec => {
        let (btype, bname, vname, val_opt) = if fixed_col {
          let bt = ascii_upper(fixed_field(raw_line, 1, 4))
          let bn = fixed_field(raw_line, 4, 12)
          let vn = fixed_field(raw_line, 14, 22)
          let vs = fixed_field(raw_line, 24, 36)
          let needs_val = bt == "LO" ||
            bt == "UP" ||
            bt == "FX" ||
            bt == "LI" ||
            bt == "UI"
          if needs_val {
            if vn.length() == 0 || vs.length() == 0 {
              raise SolverError::BadInputData(
                "Fixed-column MPS bound " + bt + " requires value: " + raw_line,
              )
            }
            (bt, bn, vn, Some(parse_numeric_double(vs)))
          } else if bt == "FR" || bt == "MI" || bt == "PL" || bt == "BV" {
            if vn.length() == 0 {
              raise SolverError::BadInputData(
                "Malformed fixed-column MPS BOUNDS line: " + raw_line,
              )
            }
            (bt, bn, vn, None)
          } else {
            raise SolverError::BadInputData("Unknown MPS bound type: " + bt)
          }
        } else {
          if tokens.length() < 2 {
            raise SolverError::BadInputData(
              "Malformed MPS BOUNDS line: " + raw_line,
            )
          }
          let bt = ascii_upper(tokens[0])
          let needs_val = bt == "LO" ||
            bt == "UP" ||
            bt == "FX" ||
            bt == "LI" ||
            bt == "UI"
          if needs_val {
            if tokens.length() == 3 {
              (bt, "", tokens[1], Some(parse_numeric_double(tokens[2])))
            } else if tokens.length() >= 4 {
              (bt, tokens[1], tokens[2], Some(parse_numeric_double(tokens[3])))
            } else {
              raise SolverError::BadInputData(
                "MPS bound " + bt + " requires value: " + raw_line,
              )
            }
          } else if bt == "FR" || bt == "MI" || bt == "PL" || bt == "BV" {
            if tokens.length() == 2 {
              (bt, "", tokens[1], None)
            } else {
              (bt, tokens[1], tokens[2], None)
            }
          } else {
            raise SolverError::BadInputData(
              "Unknown MPS bound type: " + tokens[0],
            )
          }
        }
        match active_bound_name {
          None => active_bound_name = Some(bname)
          Some(existing) => if existing != bname { continue }
        }
        let vidx = match var_map.get(vname) {
          Some(i) => i
          None =>
            raise SolverError::BadInputData(
              "Unknown variable in BOUNDS: " + vname,
            )
        }
        let vb = var_bounds[vidx]
        if btype == "LO" || btype == "LI" {
          vb.lb = val_opt.unwrap()
          vb.has_lo = true
        } else if btype == "UP" || btype == "UI" {
          let u = val_opt.unwrap()
          vb.ub = u
          vb.has_up = true
          if !vb.has_lo && u < 0.0 {
            vb.lb = @double.neg_infinity
          }
        } else if btype == "FX" {
          let v = val_opt.unwrap()
          vb.lb = v
          vb.ub = v
          vb.has_lo = true
          vb.has_up = true
        } else if btype == "FR" {
          vb.lb = @double.neg_infinity
          vb.ub = @double.infinity
          vb.has_lo = true
          vb.has_up = true
        } else if btype == "MI" {
          vb.lb = @double.neg_infinity
          vb.has_lo = true
          if !vb.has_up {
            vb.ub = 0.0
          }
        } else if btype == "PL" {
          vb.ub = @double.infinity
          vb.has_up = true
        } else if btype == "BV" {
          vb.lb = 0.0
          vb.ub = 1.0
          vb.has_lo = true
          vb.has_up = true
        }
      }
      QuadObjSec => {
        let (v1, v2, val) = if fixed_col {
          let f2 = fixed_field(raw_line, 4, 12)
          let f3 = fixed_field(raw_line, 14, 22)
          let f4 = fixed_field(raw_line, 24, 36)
          if f2.length() == 0 || f3.length() == 0 || f4.length() == 0 {
            raise SolverError::BadInputData(
              "Malformed fixed-column MPS QUADOBJ line: " + raw_line,
            )
          }
          (f2, f3, parse_numeric_double(f4))
        } else {
          if tokens.length() < 3 {
            raise SolverError::BadInputData(
              "Malformed MPS QUADOBJ line: " + raw_line,
            )
          }
          (tokens[0], tokens[1], parse_numeric_double(tokens[2]))
        }
        let c1 = match var_map.get(v1) {
          Some(i) => i
          None =>
            raise SolverError::BadInputData(
              "Unknown variable in QUADOBJ: " + v1,
            )
        }
        let c2 = match var_map.get(v2) {
          Some(i) => i
          None =>
            raise SolverError::BadInputData(
              "Unknown variable in QUADOBJ: " + v2,
            )
        }
        let (r, c) = if c1 <= c2 { (c1, c2) } else { (c2, c1) }
        p_triplets.push((r, c, val))
      }
      QMatrixSec => {
        let (v1, v2, val) = if fixed_col {
          let f2 = fixed_field(raw_line, 4, 12)
          let f3 = fixed_field(raw_line, 14, 22)
          let f4 = fixed_field(raw_line, 24, 36)
          if f2.length() == 0 || f3.length() == 0 || f4.length() == 0 {
            raise SolverError::BadInputData(
              "Malformed fixed-column MPS QMATRIX line: " + raw_line,
            )
          }
          (f2, f3, parse_numeric_double(f4))
        } else {
          if tokens.length() < 3 {
            raise SolverError::BadInputData(
              "Malformed MPS QMATRIX line: " + raw_line,
            )
          }
          (tokens[0], tokens[1], parse_numeric_double(tokens[2]))
        }
        let c1 = match var_map.get(v1) {
          Some(i) => i
          None =>
            raise SolverError::BadInputData(
              "Unknown variable in QMATRIX: " + v1,
            )
        }
        let c2 = match var_map.get(v2) {
          Some(i) => i
          None =>
            raise SolverError::BadInputData(
              "Unknown variable in QMATRIX: " + v2,
            )
        }
        if c1 == c2 {
          p_triplets.push((c1, c1, val))
        } else {
          let (r, c) = if c1 < c2 { (c1, c2) } else { (c2, c1) }
          // Full symmetric QMATRIX lists both (i, j) and (j, i)
          p_triplets.push((r, c, 0.5 * val))
        }
      }
    }
  }

  if !saw_rows {
    raise SolverError::BadInputData("MPS input missing ROWS section")
  }
  let n_vars = var_names.length()
  if n_vars == 0 {
    raise SolverError::BadInputData("MPS input defines zero variables")
  }

  // Extract objective offset from RHS on the objective row (MPS: c'x = z + rhs_obj => z = c'x - rhs_obj)
  let mut obj_offset = 0.0
  match obj_row_name {
    Some(oname) =>
      match row_map.get(oname) {
        Some(oidx) => obj_offset = -row_rhs[oidx]
        None =>
          raise SolverError::BadInputData(
            "Specified OBJNAME not found in ROWS: " + oname,
          )
      }
    None => ()
  }

  // Build objective (P, q); negate for MAX so Clarabel minimizes -obj
  let sign = if sense == "MAX" { -1.0 } else { 1.0 }
  let q = Array::makei(n_vars, fn(i) { sign * q_raw[i] })
  let p_builder = CscBuilder::square(n_vars)
  for trip in p_triplets {
    let (r, c, v) = trip
    let scaled = sign * v
    if scaled != 0.0 {
      p_builder.push_triu(r, c, scaled)
    }
  }
  let p = p_builder.build_triu(drop_zeros=true)

  // Partition constraints into equalities (ZeroConeT) and inequalities (NonnegativeConeT)
  let eq_rows : Array[(Array[(Int32, Double)], Double)] = []
  let ineq_rows : Array[(Array[(Int32, Double)], Double)] = []

  for ridx in 0..<row_names.length() {
    let terms = row_terms[ridx]
    let rhs = row_rhs[ridx]
    let has_rng = row_has_range[ridx]
    let rng = row_range[ridx]
    match row_types[ridx] {
      RowN => continue
      RowE =>
        if !has_rng || rng == 0.0 {
          eq_rows.push((terms, rhs))
        } else if rng > 0.0 {
          // rhs <= a^T x <= rhs + rng
          ineq_rows.push((terms, rhs + rng))
          let neg_terms = Array::makei(terms.length(), fn(k) {
            (terms[k].0, -terms[k].1)
          })
          ineq_rows.push((neg_terms, -rhs))
        } else {
          // rhs + rng <= a^T x <= rhs
          ineq_rows.push((terms, rhs))
          let neg_terms = Array::makei(terms.length(), fn(k) {
            (terms[k].0, -terms[k].1)
          })
          ineq_rows.push((neg_terms, -(rhs + rng)))
        }
      RowL => {
        // a^T x <= rhs
        ineq_rows.push((terms, rhs))
        if has_rng {
          // a^T x >= rhs - |rng| => -a^T x <= -(rhs - |rng|)
          let lb_val = rhs - rng.abs()
          let neg_terms = Array::makei(terms.length(), fn(k) {
            (terms[k].0, -terms[k].1)
          })
          ineq_rows.push((neg_terms, -lb_val))
        }
      }
      RowG => {
        // a^T x >= rhs => -a^T x <= -rhs
        let neg_terms = Array::makei(terms.length(), fn(k) {
          (terms[k].0, -terms[k].1)
        })
        ineq_rows.push((neg_terms, -rhs))
        if has_rng {
          // a^T x <= rhs + |rng|
          ineq_rows.push((terms, rhs + rng.abs()))
        }
      }
    }
  }

  // Variable bounds
  for j in 0..<n_vars {
    let vb = var_bounds[j]
    if vb.lb.is_finite() && vb.ub.is_finite() && vb.lb == vb.ub {
      eq_rows.push(([(j, 1.0)], vb.lb))
    } else {
      if vb.lb.is_finite() {
        // x_j >= lb => -x_j <= -lb
        ineq_rows.push(([(j, -1.0)], -vb.lb))
      }
      if vb.ub.is_finite() {
        // x_j <= ub
        ineq_rows.push(([(j, 1.0)], vb.ub))
      }
    }
  }

  let m_eq = eq_rows.length()
  let m_ineq = ineq_rows.length()
  let m_total = m_eq + m_ineq
  let a_builder = CscBuilder::new(m_total, n_vars)
  let b : Array[Double] = Array::make(m_total, 0.0)
  let mut cur_row = 0
  for item in eq_rows {
    let (terms, rhs) = item
    for tv in terms {
      a_builder.push(cur_row, tv.0, tv.1)
    }
    b[cur_row] = rhs
    cur_row += 1
  }
  for item in ineq_rows {
    let (terms, rhs) = item
    for tv in terms {
      a_builder.push(cur_row, tv.0, tv.1)
    }
    b[cur_row] = rhs
    cur_row += 1
  }
  let a = a_builder.build(drop_zeros=true)
  let cones : Array[SupportedConeT] = []
  if m_eq > 0 {
    cones.push(ZeroConeT(m_eq))
  }
  if m_ineq > 0 {
    cones.push(NonnegativeConeT(m_ineq))
  }
  { name, sense, var_names, row_names, obj_offset, p, q, a, b, cones, }
}
