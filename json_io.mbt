///|
/// JSON problem import and export compatible with Clarabel.rs `SolverJSONReadWrite`.

///|
fn json_to_object(j : Json) -> Map[String, Json] raise SolverError {
  match j {
    Object(m) => m
    _ => raise SolverError::JsonError("Expected JSON object")
  }
}

///|
fn json_to_array(j : Json) -> Array[Json] raise SolverError {
  match j {
    Array(arr) => arr
    _ => raise SolverError::JsonError("Expected JSON array")
  }
}

///|
fn json_to_int(j : Json) -> Int32 raise SolverError {
  match j {
    Number(v, ..) => v.to_int()
    _ => raise SolverError::JsonError("Expected JSON integer")
  }
}

///|
fn json_to_double(j : Json) -> Double raise SolverError {
  match j {
    Number(v, ..) => v
    _ => raise SolverError::JsonError("Expected JSON number")
  }
}

///|
fn json_to_bool(j : Json) -> Bool raise SolverError {
  match j {
    True => true
    False => false
    _ => raise SolverError::JsonError("Expected JSON boolean")
  }
}

///|
fn json_to_string(j : Json) -> String raise SolverError {
  match j {
    String(s) => s
    _ => raise SolverError::JsonError("Expected JSON string")
  }
}

///|
fn json_get_required(
  m : Map[String, Json],
  key : String,
) -> Json raise SolverError {
  match m.get(key) {
    Some(v) => v
    None => raise SolverError::JsonError("Missing JSON key: " + key)
  }
}

///|
fn json_to_int_array(j : Json) -> Array[Int32] raise SolverError {
  let arr = json_to_array(j)
  let out : Array[Int32] = Array::make(arr.length(), 0)
  for i in 0..<arr.length() {
    out[i] = json_to_int(arr[i])
  }
  out
}

///|
fn json_to_double_array(j : Json) -> Array[Double] raise SolverError {
  let arr = json_to_array(j)
  let out : Array[Double] = Array::make(arr.length(), 0.0)
  for i in 0..<arr.length() {
    out[i] = json_to_double(arr[i])
  }
  out
}

///|
fn parse_csc_json(j : Json) -> CscMatrix raise SolverError {
  let m = json_to_object(j)
  let nrows = json_to_int(json_get_required(m, "m"))
  let ncols = json_to_int(json_get_required(m, "n"))
  let colptr = json_to_int_array(json_get_required(m, "colptr"))
  let rowval = json_to_int_array(json_get_required(m, "rowval"))
  let nzval = json_to_double_array(json_get_required(m, "nzval"))
  if nrows < 0 || ncols < 0 {
    raise SolverError::JsonError("CSC dimensions must be non-negative")
  }
  if colptr.length() != ncols + 1 {
    raise SolverError::JsonError("CSC colptr length must equal n + 1")
  }
  if rowval.length() != nzval.length() {
    raise SolverError::JsonError("CSC rowval and nzval lengths must match")
  }
  if colptr[0] != 0 || colptr[ncols] != rowval.length() {
    raise SolverError::JsonError("CSC colptr endpoints do not match nnz")
  }
  for c in 0..<ncols {
    if colptr[c] > colptr[c + 1] {
      raise SolverError::JsonError("CSC colptr must be non-decreasing")
    }
  }
  for k in 0..<rowval.length() {
    if rowval[k] < 0 || rowval[k] >= nrows {
      raise SolverError::JsonError("CSC row index out of bounds")
    }
    if !nzval[k].is_finite() {
      raise SolverError::JsonError("CSC nzval contains non-finite value")
    }
  }
  CscMatrix::new(nrows, ncols, colptr, rowval, nzval)
}

///|
fn parse_cone_json(j : Json) -> SupportedConeT raise SolverError {
  match j {
    String(s) =>
      if s == "ExponentialConeT" {
        ExponentialConeT
      } else {
        raise SolverError::JsonError("Unknown cone string: " + s)
      }
    Object(m) => {
      if m.contains("ZeroConeT") {
        return ZeroConeT(json_to_int(json_get_required(m, "ZeroConeT")))
      }
      if m.contains("NonnegativeConeT") {
        return NonnegativeConeT(
          json_to_int(json_get_required(m, "NonnegativeConeT")),
        )
      }
      if m.contains("SecondOrderConeT") {
        return SecondOrderConeT(
          json_to_int(json_get_required(m, "SecondOrderConeT")),
        )
      }
      if m.contains("ExponentialConeT") {
        return ExponentialConeT
      }
      if m.contains("PowerConeT") {
        return PowerConeT(json_to_double(json_get_required(m, "PowerConeT")))
      }
      if m.contains("GenPowerConeT") {
        let pair = json_to_array(json_get_required(m, "GenPowerConeT"))
        if pair.length() != 2 {
          raise SolverError::JsonError("GenPowerConeT expects 2-element array")
        }
        return GenPowerConeT(
          json_to_double_array(pair[0]),
          json_to_int(pair[1]),
        )
      }
      if m.contains("PSDTriangleConeT") {
        return PSDTriangleConeT(
          json_to_int(json_get_required(m, "PSDTriangleConeT")),
        )
      }
      raise SolverError::JsonError("Unknown cone object in JSON")
    }
    _ => raise SolverError::JsonError("Invalid cone entry in JSON")
  }
}

///|
fn parse_settings_json(j : Json) -> DefaultSettings raise SolverError {
  let m = json_to_object(j)
  let s = DefaultSettings::default()
  match m.get("max_iter") {
    Some(v) => s.max_iter = json_to_int(v)
    None => ()
  }
  match m.get("time_limit") {
    Some(v) => s.time_limit = json_to_double(v)
    None => ()
  }
  match m.get("verbose") {
    Some(v) => s.verbose = json_to_bool(v)
    None => ()
  }
  match m.get("max_step_fraction") {
    Some(v) => s.max_step_fraction = json_to_double(v)
    None => ()
  }
  match m.get("tol_gap_abs") {
    Some(v) => s.tol_gap_abs = json_to_double(v)
    None => ()
  }
  match m.get("tol_gap_rel") {
    Some(v) => s.tol_gap_rel = json_to_double(v)
    None => ()
  }
  match m.get("tol_feas") {
    Some(v) => s.tol_feas = json_to_double(v)
    None => ()
  }
  match m.get("tol_infeas_abs") {
    Some(v) => s.tol_infeas_abs = json_to_double(v)
    None => ()
  }
  match m.get("tol_infeas_rel") {
    Some(v) => s.tol_infeas_rel = json_to_double(v)
    None => ()
  }
  match m.get("tol_ktratio") {
    Some(v) => s.tol_ktratio = json_to_double(v)
    None => ()
  }
  match m.get("reduced_tol_gap_abs") {
    Some(v) => s.reduced_tol_gap_abs = json_to_double(v)
    None => ()
  }
  match m.get("reduced_tol_gap_rel") {
    Some(v) => s.reduced_tol_gap_rel = json_to_double(v)
    None => ()
  }
  match m.get("reduced_tol_feas") {
    Some(v) => s.reduced_tol_feas = json_to_double(v)
    None => ()
  }
  match m.get("reduced_tol_infeas_abs") {
    Some(v) => s.reduced_tol_infeas_abs = json_to_double(v)
    None => ()
  }
  match m.get("reduced_tol_infeas_rel") {
    Some(v) => s.reduced_tol_infeas_rel = json_to_double(v)
    None => ()
  }
  match m.get("reduced_tol_ktratio") {
    Some(v) => s.reduced_tol_ktratio = json_to_double(v)
    None => ()
  }
  match m.get("equilibrate_enable") {
    Some(v) => s.equilibrate_enable = json_to_bool(v)
    None => ()
  }
  match m.get("equilibrate_max_iter") {
    Some(v) => s.equilibrate_max_iter = json_to_int(v)
    None => ()
  }
  match m.get("equilibrate_min_scaling") {
    Some(v) => s.equilibrate_min_scaling = json_to_double(v)
    None => ()
  }
  match m.get("equilibrate_max_scaling") {
    Some(v) => s.equilibrate_max_scaling = json_to_double(v)
    None => ()
  }
  match m.get("linesearch_backtrack_step") {
    Some(v) => s.linesearch_backtrack_step = json_to_double(v)
    None => ()
  }
  match m.get("min_switch_step_length") {
    Some(v) => s.min_switch_step_length = json_to_double(v)
    None => ()
  }
  match m.get("min_terminate_step_length") {
    Some(v) => s.min_terminate_step_length = json_to_double(v)
    None => ()
  }
  match m.get("direct_kkt_solver") {
    Some(v) => s.direct_kkt_solver = json_to_bool(v)
    None => ()
  }
  match m.get("direct_solve_method") {
    Some(v) => s.direct_solve_method = json_to_string(v)
    None => ()
  }
  match m.get("static_regularization_enable") {
    Some(v) => s.static_regularization_enable = json_to_bool(v)
    None => ()
  }
  match m.get("static_regularization_constant") {
    Some(v) => s.static_regularization_constant = json_to_double(v)
    None => ()
  }
  match m.get("static_regularization_proportional") {
    Some(v) => s.static_regularization_proportional = json_to_double(v)
    None => ()
  }
  match m.get("dynamic_regularization_enable") {
    Some(v) => s.dynamic_regularization_enable = json_to_bool(v)
    None => ()
  }
  match m.get("dynamic_regularization_eps") {
    Some(v) => s.dynamic_regularization_eps = json_to_double(v)
    None => ()
  }
  match m.get("dynamic_regularization_delta") {
    Some(v) => s.dynamic_regularization_delta = json_to_double(v)
    None => ()
  }
  match m.get("iterative_refinement_enable") {
    Some(v) => s.iterative_refinement_enable = json_to_bool(v)
    None => ()
  }
  match m.get("iterative_refinement_reltol") {
    Some(v) => s.iterative_refinement_reltol = json_to_double(v)
    None => ()
  }
  match m.get("iterative_refinement_abstol") {
    Some(v) => s.iterative_refinement_abstol = json_to_double(v)
    None => ()
  }
  match m.get("iterative_refinement_max_iter") {
    Some(v) => s.iterative_refinement_max_iter = json_to_int(v)
    None => ()
  }
  match m.get("iterative_refinement_stop_ratio") {
    Some(v) => s.iterative_refinement_stop_ratio = json_to_double(v)
    None => ()
  }
  match m.get("presolve_enable") {
    Some(v) => s.presolve_enable = json_to_bool(v)
    None => ()
  }
  match m.get("input_sparse_dropzeros") {
    Some(v) => s.input_sparse_dropzeros = json_to_bool(v)
    None => ()
  }
  match m.get("chordal_decomposition_enable") {
    Some(v) => s.chordal_decomposition_enable = json_to_bool(v)
    None => ()
  }
  match m.get("chordal_decomposition_merge_method") {
    Some(v) => s.chordal_decomposition_merge_method = json_to_string(v)
    None => ()
  }
  match m.get("chordal_decomposition_compact") {
    Some(v) => s.chordal_decomposition_compact = json_to_bool(v)
    None => ()
  }
  match m.get("chordal_decomposition_complete_dual") {
    Some(v) => s.chordal_decomposition_complete_dual = json_to_bool(v)
    None => ()
  }
  match m.get("genpow_normalized_barrier") {
    Some(v) => s.genpow_normalized_barrier = json_to_bool(v)
    None => ()
  }
  match m.get("genpow_primal_dual_scaling") {
    Some(v) => s.genpow_primal_dual_scaling = json_to_bool(v)
    None => ()
  }
  match m.get("genpow_third_order_correction") {
    Some(v) => s.genpow_third_order_correction = json_to_bool(v)
    None => ()
  }
  if s.time_limit >= @double.max_value * 0.999999 {
    s.time_limit = @double.infinity
  }
  s
}

///|
/// Parse a Clarabel.rs-compatible JSON problem string into `(P, q, A, b, cones, settings)`.
pub fn parse_json_problem(
  json_str : String,
) -> (
  CscMatrix,
  Array[Double],
  CscMatrix,
  Array[Double],
  Array[SupportedConeT],
  DefaultSettings,
) raise SolverError {
  let root = @json.parse(json_str) catch {
    e => raise SolverError::JsonError("JSON parse error: " + e.to_string())
  }
  let m = json_to_object(root)
  let p = parse_csc_json(json_get_required(m, "P"))
  let q = json_to_double_array(json_get_required(m, "q"))
  let a = parse_csc_json(json_get_required(m, "A"))
  let b = json_to_double_array(json_get_required(m, "b"))
  let raw_cones = json_to_array(json_get_required(m, "cones"))
  let cones : Array[SupportedConeT] = []
  for jc in raw_cones {
    cones.push(parse_cone_json(jc))
  }
  let settings = match m.get("settings") {
    Some(js) => parse_settings_json(js)
    None => DefaultSettings::default()
  }
  (p, q, a, b, cones, settings)
}

///|
/// Deserialize a Clarabel.rs-compatible JSON problem string into a ready-to-solve `DefaultSolver`.
pub fn DefaultSolver::from_json_str(
  json_str : String,
  settings? : DefaultSettings,
) -> DefaultSolver raise SolverError {
  let (p, q, a, b, cones, parsed_settings) = parse_json_problem(json_str)
  let final_settings = match settings {
    Some(s) => s
    None => parsed_settings
  }
  DefaultSolver::new(p, q[:], a, b[:], cones[:], final_settings)
}

///|
fn int_array_to_json(arr : Array[Int32]) -> Json {
  let out : Array[Json] = Array::make(arr.length(), @json.null)
  for i in 0..<arr.length() {
    out[i] = Json::number(arr[i].to_double())
  }
  Json::array(out)
}

///|
fn double_array_to_json(arr : Array[Double]) -> Json {
  let out : Array[Json] = Array::make(arr.length(), @json.null)
  for i in 0..<arr.length() {
    out[i] = Json::number(arr[i])
  }
  Json::array(out)
}

///|
fn csc_to_json(csc : CscMatrix) -> Json {
  let m : Map[String, Json] = Map([])
  m.set("m", Json::number(csc.m.to_double()))
  m.set("n", Json::number(csc.n.to_double()))
  m.set("colptr", int_array_to_json(csc.colptr))
  m.set("rowval", int_array_to_json(csc.rowval))
  m.set("nzval", double_array_to_json(csc.nzval))
  Json::object(m)
}

///|
fn cone_to_json(c : SupportedConeT) -> Json {
  let m : Map[String, Json] = Map([])
  match c {
    ZeroConeT(d) => {
      m.set("ZeroConeT", Json::number(d.to_double()))
      Json::object(m)
    }
    NonnegativeConeT(d) => {
      m.set("NonnegativeConeT", Json::number(d.to_double()))
      Json::object(m)
    }
    SecondOrderConeT(d) => {
      m.set("SecondOrderConeT", Json::number(d.to_double()))
      Json::object(m)
    }
    ExponentialConeT => Json::string("ExponentialConeT")
    PowerConeT(alpha) => {
      m.set("PowerConeT", Json::number(alpha))
      Json::object(m)
    }
    GenPowerConeT(alpha, dim2) => {
      m.set(
        "GenPowerConeT",
        Json::array([
          double_array_to_json(alpha),
          Json::number(dim2.to_double()),
        ]),
      )
      Json::object(m)
    }
    PSDTriangleConeT(d) => {
      m.set("PSDTriangleConeT", Json::number(d.to_double()))
      Json::object(m)
    }
  }
}

///|
fn settings_to_json(settings : DefaultSettings) -> Json {
  let s = settings.copy()
  if !s.time_limit.is_finite() {
    s.time_limit = @double.max_value
  }
  let m : Map[String, Json] = Map([])
  m.set("max_iter", Json::number(s.max_iter.to_double()))
  m.set("time_limit", Json::number(s.time_limit))
  m.set("verbose", Json::boolean(s.verbose))
  m.set("max_step_fraction", Json::number(s.max_step_fraction))
  m.set("tol_gap_abs", Json::number(s.tol_gap_abs))
  m.set("tol_gap_rel", Json::number(s.tol_gap_rel))
  m.set("tol_feas", Json::number(s.tol_feas))
  m.set("tol_infeas_abs", Json::number(s.tol_infeas_abs))
  m.set("tol_infeas_rel", Json::number(s.tol_infeas_rel))
  m.set("tol_ktratio", Json::number(s.tol_ktratio))
  m.set("reduced_tol_gap_abs", Json::number(s.reduced_tol_gap_abs))
  m.set("reduced_tol_gap_rel", Json::number(s.reduced_tol_gap_rel))
  m.set("reduced_tol_feas", Json::number(s.reduced_tol_feas))
  m.set("reduced_tol_infeas_abs", Json::number(s.reduced_tol_infeas_abs))
  m.set("reduced_tol_infeas_rel", Json::number(s.reduced_tol_infeas_rel))
  m.set("reduced_tol_ktratio", Json::number(s.reduced_tol_ktratio))
  m.set("equilibrate_enable", Json::boolean(s.equilibrate_enable))
  m.set(
    "equilibrate_max_iter",
    Json::number(s.equilibrate_max_iter.to_double()),
  )
  m.set("equilibrate_min_scaling", Json::number(s.equilibrate_min_scaling))
  m.set("equilibrate_max_scaling", Json::number(s.equilibrate_max_scaling))
  m.set("linesearch_backtrack_step", Json::number(s.linesearch_backtrack_step))
  m.set("min_switch_step_length", Json::number(s.min_switch_step_length))
  m.set("min_terminate_step_length", Json::number(s.min_terminate_step_length))
  m.set("direct_kkt_solver", Json::boolean(s.direct_kkt_solver))
  m.set("direct_solve_method", Json::string(s.direct_solve_method))
  m.set(
    "static_regularization_enable",
    Json::boolean(s.static_regularization_enable),
  )
  m.set(
    "static_regularization_constant",
    Json::number(s.static_regularization_constant),
  )
  m.set(
    "static_regularization_proportional",
    Json::number(s.static_regularization_proportional),
  )
  m.set(
    "dynamic_regularization_enable",
    Json::boolean(s.dynamic_regularization_enable),
  )
  m.set(
    "dynamic_regularization_eps",
    Json::number(s.dynamic_regularization_eps),
  )
  m.set(
    "dynamic_regularization_delta",
    Json::number(s.dynamic_regularization_delta),
  )
  m.set(
    "iterative_refinement_enable",
    Json::boolean(s.iterative_refinement_enable),
  )
  m.set(
    "iterative_refinement_reltol",
    Json::number(s.iterative_refinement_reltol),
  )
  m.set(
    "iterative_refinement_abstol",
    Json::number(s.iterative_refinement_abstol),
  )
  m.set(
    "iterative_refinement_max_iter",
    Json::number(s.iterative_refinement_max_iter.to_double()),
  )
  m.set(
    "iterative_refinement_stop_ratio",
    Json::number(s.iterative_refinement_stop_ratio),
  )
  m.set("presolve_enable", Json::boolean(s.presolve_enable))
  m.set("input_sparse_dropzeros", Json::boolean(s.input_sparse_dropzeros))
  m.set(
    "chordal_decomposition_enable",
    Json::boolean(s.chordal_decomposition_enable),
  )
  m.set(
    "chordal_decomposition_merge_method",
    Json::string(s.chordal_decomposition_merge_method),
  )
  m.set(
    "chordal_decomposition_compact",
    Json::boolean(s.chordal_decomposition_compact),
  )
  m.set(
    "chordal_decomposition_complete_dual",
    Json::boolean(s.chordal_decomposition_complete_dual),
  )
  Json::object(m)
}

///|
/// Serialize the unscaled problem `(P, q, A, b, cones, settings)` into Clarabel.rs-compatible JSON.
pub fn DefaultSolver::to_json_str(self : DefaultSolver) -> String {
  let p = self.data.p.copy()
  let q = self.data.q.copy()
  let a = self.data.a.copy()
  let b = self.data.b.copy()
  let dinv = self.data.equilibration.dinv
  let einv = self.data.equilibration.einv
  let cinv = 1.0 / self.data.equilibration.c
  p.lrscale(dinv[:], dinv[:])
  p.scale(cinv)
  slice_hadamard(MutSlice::from_array(q), MutSlice::from_array(dinv))
  slice_scale(MutSlice::from_array(q), cinv)
  a.lrscale(einv[:], dinv[:])
  slice_hadamard(MutSlice::from_array(b), MutSlice::from_array(einv))
  let cones_json : Array[Json] = []
  for c in self.data.cones {
    cones_json.push(cone_to_json(c))
  }
  let root : Map[String, Json] = Map([])
  root.set("P", csc_to_json(p))
  root.set("q", double_array_to_json(q))
  root.set("A", csc_to_json(a))
  root.set("b", double_array_to_json(b))
  root.set("cones", Json::array(cones_json))
  root.set("settings", settings_to_json(self.settings))
  Json::object(root).stringify()
}
