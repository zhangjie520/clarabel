///|
/// Pure-MoonBit WebAssembly bridge for the zero-dependency interactive browser demo (`docs/demo`).
/// Uses a minimal Int32 byte-buffer ABI that works identically across all standard WebAssembly
/// runtimes (Chrome, Safari, Firefox, Edge, Node.js) with zero external JS/WASI dependencies.

///|
let req_bytes : Array[Byte] = []

///|
let resp_bytes : Array[Byte] = []

///|
#export_name("wasm_version")
pub fn wasm_version() -> Int32 {
  5
}

///|
#export_name("input_reset")
pub fn input_reset() -> Unit {
  req_bytes.clear()
}

///|
#export_name("input_push_byte")
pub fn input_push_byte(b : Int32) -> Unit {
  req_bytes.push((b & 0xFF).to_byte())
}

///|
#export_name("output_byte_at")
pub fn output_byte_at(idx : Int32) -> Int32 {
  if idx < 0 || idx >= resp_bytes.length() {
    0
  } else {
    resp_bytes[idx].to_int()
  }
}

///|
fn write_utf8_response(s : String) -> Int32 {
  resp_bytes.clear()
  for ch in s {
    let cp = ch.to_int()
    if cp < 0x80 {
      resp_bytes.push(cp.to_byte())
    } else if cp < 0x800 {
      resp_bytes.push((0xC0 | (cp >> 6)).to_byte())
      resp_bytes.push((0x80 | (cp & 0x3F)).to_byte())
    } else if cp < 0x10000 {
      resp_bytes.push((0xE0 | (cp >> 12)).to_byte())
      resp_bytes.push((0x80 | ((cp >> 6) & 0x3F)).to_byte())
      resp_bytes.push((0x80 | (cp & 0x3F)).to_byte())
    } else {
      resp_bytes.push((0xF0 | (cp >> 18)).to_byte())
      resp_bytes.push((0x80 | ((cp >> 12) & 0x3F)).to_byte())
      resp_bytes.push((0x80 | ((cp >> 6) & 0x3F)).to_byte())
      resp_bytes.push((0x80 | (cp & 0x3F)).to_byte())
    }
  }
  resp_bytes.length()
}

///|
fn read_ascii_utf8_request() -> String {
  let sb = StringBuilder()
  let n = req_bytes.length()
  let mut i = 0
  while i < n {
    let b0 = req_bytes[i].to_int() & 0xFF
    if b0 < 0x80 {
      sb.write_char(Int32::unsafe_to_char(b0))
      i += 1
    } else if (b0 & 0xE0) == 0xC0 && i + 1 < n {
      let b1 = req_bytes[i + 1].to_int() & 0x3F
      sb.write_char(Int32::unsafe_to_char(((b0 & 0x1F) << 6) | b1))
      i += 2
    } else if (b0 & 0xF0) == 0xE0 && i + 2 < n {
      let b1 = req_bytes[i + 1].to_int() & 0x3F
      let b2 = req_bytes[i + 2].to_int() & 0x3F
      sb.write_char(Int32::unsafe_to_char(((b0 & 0x0F) << 12) | (b1 << 6) | b2))
      i += 3
    } else if (b0 & 0xF8) == 0xF0 && i + 3 < n {
      let b1 = req_bytes[i + 1].to_int() & 0x3F
      let b2 = req_bytes[i + 2].to_int() & 0x3F
      let b3 = req_bytes[i + 3].to_int() & 0x3F
      sb.write_char(
        Int32::unsafe_to_char(((b0 & 0x07) << 18) | (b1 << 12) | (b2 << 6) | b3),
      )
      i += 4
    } else {
      i += 1
    }
  }
  sb.to_string()
}

///|
fn jnum(v : Double) -> Json {
  if v.is_finite() {
    Json::number(v)
  } else {
    Json::null()
  }
}

///|
fn jint(v : Int32) -> Json {
  Json::number(v.to_double())
}

///|
fn jarr_double(arr : ArrayView[Double]) -> Json {
  let out : Array[Json] = []
  for v in arr {
    out.push(jnum(v))
  }
  Json::array(out)
}

///|
fn telemetry_to_json(trace : Array[@clarabel.IterationTelemetry]) -> Json {
  let out : Array[Json] = []
  for t in trace {
    let m : Map[String, Json] = Map([])
    m["iter"] = jint(t.iteration)
    m["mu"] = jnum(t.mu)
    m["sigma"] = jnum(t.sigma)
    m["alpha"] = jnum(t.step_length)
    m["cost_primal"] = jnum(t.cost_primal)
    m["cost_dual"] = jnum(t.cost_dual)
    m["res_primal"] = jnum(t.res_primal)
    m["res_dual"] = jnum(t.res_dual)
    m["gap_abs"] = jnum(t.gap_abs)
    m["gap_rel"] = jnum(t.gap_rel)
    out.push(Json::object(m))
  }
  Json::array(out)
}

///|
fn cert_to_json(cert : @clarabel.CertificateReport) -> Json {
  let m : Map[String, Json] = Map([])
  m["is_certified"] = Json::boolean(cert.is_certified)
  m["is_strict_certified"] = Json::boolean(cert.is_strict_certified)
  m["status"] = Json::string(cert.status.to_string())
  m["primal_obj"] = jnum(cert.primal_obj)
  m["dual_obj"] = jnum(cert.dual_obj)
  m["primal_residual_inf"] = jnum(cert.primal_residual_inf)
  m["dual_residual_inf"] = jnum(cert.dual_residual_inf)
  m["primal_residual_rel"] = jnum(cert.primal_residual_rel)
  m["dual_residual_rel"] = jnum(cert.dual_residual_rel)
  m["componentwise_primal_err"] = jnum(cert.componentwise_primal_err)
  m["componentwise_dual_err"] = jnum(cert.componentwise_dual_err)
  m["worst_primal_row"] = jint(cert.worst_primal_row)
  m["worst_dual_col"] = jint(cert.worst_dual_col)
  m["complementarity_abs"] = jnum(cert.complementarity_abs)
  m["duality_gap_abs"] = jnum(cert.duality_gap_abs)
  m["max_primal_cone_violation"] = jnum(cert.max_primal_cone_violation)
  m["max_dual_cone_violation"] = jnum(cert.max_dual_cone_violation)
  m["summary"] = Json::string(cert.summary())
  Json::object(m)
}

///|
fn get_double(
  obj : Map[String, Json],
  key : String,
  fallback : Double,
) -> Double {
  match obj.get(key) {
    Some(Number(v, ..)) => v
    _ => fallback
  }
}

///|
fn get_int(obj : Map[String, Json], key : String, fallback : Int32) -> Int32 {
  match obj.get(key) {
    Some(Number(v, ..)) => v.to_int()
    _ => fallback
  }
}

///|
fn get_string(
  obj : Map[String, Json],
  key : String,
  fallback : String,
) -> String {
  match obj.get(key) {
    Some(String(s)) => s
    _ => fallback
  }
}

///|
fn get_bool(obj : Map[String, Json], key : String, fallback : Bool) -> Bool {
  match obj.get(key) {
    Some(True) => true
    Some(False) => false
    _ => fallback
  }
}

///|
fn get_double_array(
  obj : Map[String, Json],
  key : String,
  fallback : Array[Double],
) -> Array[Double] {
  match obj.get(key) {
    Some(Array(items)) => {
      let out : Array[Double] = []
      for item in items {
        match item {
          Number(v, ..) => out.push(v)
          _ => return fallback
        }
      }
      if out.length() > 0 {
        out
      } else {
        fallback
      }
    }
    _ => fallback
  }
}

///|
fn error_json(msg : String) -> String {
  let m : Map[String, Json] = Map([])
  m["ok"] = Json::boolean(false)
  m["error"] = Json::string(msg)
  Json::object(m).stringify()
}

///|
fn handle_portfolio(obj : Map[String, Json]) -> String raise {
  let returns = get_double_array(obj, "returns", [
    0.11, 0.13, 0.06, 0.035, 0.075,
  ])
  let risk_aversion = get_double(obj, "risk_aversion", 0.25)
  let max_vol = get_double(obj, "max_volatility", 0.12)
  let max_weight = get_double(obj, "max_weight", 0.45)
  let risk_factor = [
    [0.14, 0.17, 0.05, -0.02, 0.02],
    [0.10, 0.0, 0.0, 0.0, 0.0],
    [0.0, 0.14, 0.0, 0.0, 0.0],
    [0.0, 0.0, 0.05, 0.0, 0.0],
    [0.0, 0.0, 0.0, 0.03, 0.0],
    [0.0, 0.0, 0.0, 0.0, 0.12],
  ]
  let n = 5
  let k = 6
  let ret5 = Array::makei(n, fn(i) {
    if i < returns.length() {
      returns[i]
    } else {
      0.06
    }
  })

  // Solve primary SOCP with full iteration telemetry
  let pb = @clarabel.ProblemBuilder::new(n + 1)
  for i in 0..<n {
    pb.set_linear_term(i, -ret5[i])
  }
  pb.set_linear_term(n, risk_aversion)
  pb.add_eq_constraint(Array::makei(n, fn(i) { (i, 1.0) })[:], 1.0)
  for i in 0..<n {
    pb.add_box_bounds(i, Some(0.0), Some(max_weight))
  }
  if max_vol > 0.0 {
    pb.add_le_constraint([(n, 1.0)][:], max_vol)
  }
  let soc_rows : Array[Array[(Int32, Double)]] = []
  soc_rows.push([(n, -1.0)])
  for r in 0..<k {
    let row : Array[(Int32, Double)] = []
    for j in 0..<n {
      if risk_factor[r][j] != 0.0 {
        row.push((j, -risk_factor[r][j]))
      }
    }
    soc_rows.push(row)
  }
  pb.add_cone_block(
    soc_rows[:],
    Array::make(k + 1, 0.0)[:],
    @clarabel.SecondOrderConeT(k + 1),
  )
  let (p, q, a, b, cones) = pb.build()
  let solver = @clarabel.DefaultSolver::new(
    p,
    q[:],
    a,
    b[:],
    cones[:],
    @clarabel.DefaultSettings::default(),
  )
  let trace = solver.solve_with_telemetry()
  let cert = @clarabel.verify_solution(
    p,
    q[:],
    a,
    b[:],
    cones[:],
    solver.solution,
  )

  let weights = Array::makei(n, fn(i) { solver.solution.x[i] })
  let mut exp_ret = 0.0
  for i in 0..<n {
    exp_ret += ret5[i] * weights[i]
  }
  let mut var_sum = 0.0
  for r in 0..<k {
    let mut gw = 0.0
    for j in 0..<n {
      gw += risk_factor[r][j] * weights[j]
    }
    var_sum += gw * gw
  }
  let vol = var_sum.sqrt()
  let sharpe = if vol > 1.0e-12 { exp_ret / vol } else { 0.0 }

  // Also sweep a 12-point Markowitz Efficient Frontier via ParametricSolver
  let gammas = [0.05, 0.12, 0.22, 0.35, 0.55, 0.8, 1.1, 1.5, 2.0, 2.8, 4.0, 6.0]
  let frontier = @clarabel.sweep_markowitz_frontier(
    ret5[:],
    risk_factor[:],
    gammas[:],
    max_weight~,
  )
  let frontier_json : Array[Json] = []
  for fp in frontier {
    let fm : Map[String, Json] = Map([])
    fm["gamma"] = jnum(fp.risk_aversion)
    fm["ret"] = jnum(fp.expected_return)
    fm["vol"] = jnum(fp.volatility)
    fm["sharpe"] = jnum(fp.sharpe_ratio)
    frontier_json.push(Json::object(fm))
  }

  let out : Map[String, Json] = Map([])
  out["ok"] = Json::boolean(true)
  out["scenario"] = Json::string("portfolio")
  out["status"] = Json::string(solver.solution.status.to_string())
  out["iterations"] = jint(solver.solution.iterations)
  out["solve_time_ms"] = jnum(solver.solution.solve_time * 1000.0)
  out["obj_val"] = jnum(solver.solution.obj_val)
  out["weights"] = jarr_double(weights[:])
  out["expected_return"] = jnum(exp_ret)
  out["volatility"] = jnum(vol)
  out["sharpe_ratio"] = jnum(sharpe)
  out["frontier"] = Json::array(frontier_json)
  out["telemetry"] = telemetry_to_json(trace)
  out["certificate"] = cert_to_json(cert)
  Json::object(out).stringify()
}

///|
fn handle_maxent(obj : Map[String, Json]) -> String raise {
  let n_states = get_int(obj, "n_states", 5)
  let target_mean = get_double(obj, "target_mean", 4.0)
  if n_states < 2 || n_states > 16 {
    return error_json("n_states must be between 2 and 16")
  }
  if target_mean <= 1.001 || target_mean >= n_states.to_double() - 0.001 {
    return error_json("target_mean must lie strictly between 1 and n_states")
  }
  let pb = @clarabel.ProblemBuilder::new(2 * n_states)
  for i in 0..<n_states {
    pb.set_linear_term(n_states + i, -1.0)
  }
  pb.add_eq_constraint(Array::makei(n_states, fn(i) { (i, 1.0) })[:], 1.0)
  pb.add_eq_constraint(
    Array::makei(n_states, fn(i) { (i, (i + 1).to_double()) })[:],
    target_mean,
  )
  for i in 0..<n_states {
    pb.add_cone_block(
      [[(n_states + i, -1.0)], [(i, -1.0)], []][:],
      [0.0, 0.0, 1.0][:],
      @clarabel.ExponentialConeT,
    )
  }
  let (p, q, a, b, cones) = pb.build()
  let solver = @clarabel.DefaultSolver::new(
    p,
    q[:],
    a,
    b[:],
    cones[:],
    @clarabel.DefaultSettings::default(),
  )
  let trace = solver.solve_with_telemetry()
  let cert = @clarabel.verify_solution(
    p,
    q[:],
    a,
    b[:],
    cones[:],
    solver.solution,
  )

  let probs = Array::makei(n_states, fn(i) { solver.solution.x[i] })
  let mut entropy = 0.0
  let mut realized_mean = 0.0
  for i in 0..<n_states {
    let pi = probs[i]
    realized_mean += (i + 1).to_double() * pi
    if pi > 1.0e-15 {
      entropy -= pi * @math.ln(pi)
    }
  }
  let max_uniform_entropy = @math.ln(n_states.to_double())

  let out : Map[String, Json] = Map([])
  out["ok"] = Json::boolean(true)
  out["scenario"] = Json::string("maxent")
  out["status"] = Json::string(solver.solution.status.to_string())
  out["iterations"] = jint(solver.solution.iterations)
  out["solve_time_ms"] = jnum(solver.solution.solve_time * 1000.0)
  out["obj_val"] = jnum(solver.solution.obj_val)
  out["n_states"] = jint(n_states)
  out["target_mean"] = jnum(target_mean)
  out["realized_mean"] = jnum(realized_mean)
  out["entropy"] = jnum(entropy)
  out["max_uniform_entropy"] = jnum(max_uniform_entropy)
  out["probabilities"] = jarr_double(probs[:])
  out["telemetry"] = telemetry_to_json(trace)
  out["certificate"] = cert_to_json(cert)
  Json::object(out).stringify()
}

///|
fn preset_maxcut_graph(name : String) -> (Int32, Array[(Int32, Int32, Double)]) {
  match name {
    "k4" =>
      (
        4,
        [
          (0, 1, 1.0),
          (0, 2, 1.0),
          (0, 3, 1.0),
          (1, 2, 1.0),
          (1, 3, 1.0),
          (2, 3, 1.0),
        ],
      )
    "prism6" =>
      (
        6,
        [
          (0, 1, 2.0),
          (1, 2, 2.0),
          (2, 0, 2.0),
          (3, 4, 3.0),
          (4, 5, 3.0),
          (5, 3, 3.0),
          (0, 3, 1.5),
          (1, 4, 1.5),
          (2, 5, 1.5),
        ],
      )
    "mobius8" =>
      (
        8,
        [
          (0, 1, 1.0),
          (1, 2, 1.5),
          (2, 3, 1.0),
          (3, 4, 2.0),
          (4, 5, 1.0),
          (5, 6, 1.5),
          (6, 7, 1.0),
          (7, 0, 2.0),
          (0, 4, 1.2),
          (1, 5, 1.2),
          (2, 6, 1.2),
          (3, 7, 1.2),
        ],
      )
    _ =>
      // Default: Odd 5-cycle C5
      (5, [(0, 1, 1.0), (1, 2, 1.0), (2, 3, 1.0), (3, 4, 1.0), (4, 0, 1.0)])
  }
}

///|
fn svec_idx(r : Int32, c : Int32) -> Int32 {
  let (row, col) = if r <= c { (r, c) } else { (c, r) }
  col * (col + 1) / 2 + row
}

///|
fn eval_cut(
  edges : ArrayView[(Int32, Int32, Double)],
  part : ArrayView[Bool],
) -> Double {
  let mut tot = 0.0
  for e in edges {
    let (u, v, w) = e
    if part[u] != part[v] {
      tot += w
    }
  }
  tot
}

///|
fn handle_maxcut(obj : Map[String, Json]) -> String raise {
  let graph_name = get_string(obj, "graph", "c5")
  let weight_scale = get_double(obj, "chord_weight", 1.0)
  let (n, base_edges) = preset_maxcut_graph(graph_name)
  let edges : Array[(Int32, Int32, Double)] = []
  for i in 0..<base_edges.length() {
    let (u, v, w) = base_edges[i]
    // Allow interactive weight scaling on cross/chord edges (last 3-4 edges) or odd edges
    let w_eff = if i % 2 == 1 { w * weight_scale } else { w }
    edges.push((u, v, w_eff))
  }

  let svec_dim = @clarabel.triangular_number(n)
  let pb = @clarabel.ProblemBuilder::new(svec_dim)
  let mut half_w = 0.0
  for e in edges {
    let (u, v, w) = e
    half_w += 0.5 * w
    pb.add_linear_term(svec_idx(u, v), 0.5 * w * @clarabel.FRAC_1_SQRT_2)
  }
  for i in 0..<n {
    pb.add_eq_constraint([(svec_idx(i, i), 1.0)][:], 1.0)
  }
  let psd_rows = Array::makei(svec_dim, fn(k) { [(k, -1.0)] })
  pb.add_cone_block(
    psd_rows[:],
    Array::make(svec_dim, 0.0)[:],
    @clarabel.PSDTriangleConeT(n),
  )
  let (p, q, a, b, cones) = pb.build()
  let solver = @clarabel.DefaultSolver::new(
    p,
    q[:],
    a,
    b[:],
    cones[:],
    @clarabel.DefaultSettings::default(),
  )
  let trace = solver.solve_with_telemetry()
  let cert = @clarabel.verify_solution(
    p,
    q[:],
    a,
    b[:],
    cones[:],
    solver.solution,
  )

  let gram : Array[Array[Double]] = Array::makei(n, fn(_) {
    Array::make(n, 0.0)
  })
  for col in 0..<n {
    for row in 0..<=col {
      let idx = svec_idx(row, col)
      let val = if row == col {
        solver.solution.x[idx]
      } else {
        solver.solution.x[idx] * @clarabel.FRAC_1_SQRT_2
      }
      gram[row][col] = val
      gram[col][row] = val
    }
  }
  // Deterministic hyperplane rounding
  let mut best_part = Array::make(n, false)
  let mut best_cut = -1.0e300
  let cand = Array::make(n, false)
  for k in 0..<n {
    for i in 0..<n {
      cand[i] = gram[i][k] >= 0.0
    }
    let v = eval_cut(edges[:], cand[:])
    if v > best_cut {
      best_cut = v
      best_part = cand.copy()
    }
  }
  for a_i in 0..<n {
    for b_i in (a_i + 1)..<n {
      for i in 0..<n {
        cand[i] = gram[i][a_i] - gram[i][b_i] >= 0.0
      }
      let v = eval_cut(edges[:], cand[:])
      if v > best_cut {
        best_cut = v
        best_part = cand.copy()
      }
    }
  }
  if n > 0 && best_part[0] {
    for i in 0..<n {
      best_part[i] = !best_part[i]
    }
  }
  let sdp_bound = half_w - solver.solution.obj_val
  let approx_ratio = if sdp_bound > 1.0e-12 {
    best_cut / sdp_bound
  } else {
    1.0
  }

  let edges_json : Array[Json] = []
  for e in edges {
    let (u, v, w) = e
    let em : Map[String, Json] = Map([])
    em["u"] = jint(u)
    em["v"] = jint(v)
    em["w"] = jnum(w)
    em["cut"] = Json::boolean(best_part[u] != best_part[v])
    edges_json.push(Json::object(em))
  }
  let part_json : Array[Json] = []
  for p_i in best_part {
    part_json.push(Json::boolean(p_i))
  }

  let out : Map[String, Json] = Map([])
  out["ok"] = Json::boolean(true)
  out["scenario"] = Json::string("maxcut")
  out["graph"] = Json::string(graph_name)
  out["n_vertices"] = jint(n)
  out["status"] = Json::string(solver.solution.status.to_string())
  out["iterations"] = jint(solver.solution.iterations)
  out["solve_time_ms"] = jnum(solver.solution.solve_time * 1000.0)
  out["obj_val"] = jnum(solver.solution.obj_val)
  out["sdp_upper_bound"] = jnum(sdp_bound)
  out["rounded_cut_value"] = jnum(best_cut)
  out["approx_ratio"] = jnum(approx_ratio)
  out["partition"] = Json::array(part_json)
  out["edges"] = Json::array(edges_json)
  out["telemetry"] = telemetry_to_json(trace)
  out["certificate"] = cert_to_json(cert)
  Json::object(out).stringify()
}

///|
fn handle_custom_json(obj : Map[String, Json]) -> String raise {
  let raw = get_string(obj, "problem_json", "")
  if raw.length() == 0 {
    return error_json("Missing problem_json field")
  }
  let (p, q, a, b, cones, st) = @clarabel.parse_json_problem(raw)
  st.genpow_normalized_barrier = get_bool(
    obj,
    "genpow_normalized_barrier",
    st.genpow_normalized_barrier,
  )
  st.genpow_primal_dual_scaling = get_bool(
    obj,
    "genpow_primal_dual_scaling",
    st.genpow_primal_dual_scaling,
  )
  st.genpow_third_order_correction = get_bool(
    obj,
    "genpow_third_order_correction",
    st.genpow_third_order_correction,
  )
  let solver = @clarabel.DefaultSolver::new(p, q[:], a, b[:], cones[:], st)
  let trace = solver.solve_with_telemetry()
  let cert = @clarabel.verify_solution(
    p,
    q[:],
    a,
    b[:],
    cones[:],
    solver.solution,
  )
  let out : Map[String, Json] = Map([])
  out["ok"] = Json::boolean(true)
  out["scenario"] = Json::string("custom_json")
  out["n"] = jint(q.length())
  out["m"] = jint(b.length())
  out["status"] = Json::string(solver.solution.status.to_string())
  out["iterations"] = jint(solver.solution.iterations)
  out["solve_time_ms"] = jnum(solver.solution.solve_time * 1000.0)
  out["obj_val"] = jnum(solver.solution.obj_val)
  out["obj_val_dual"] = jnum(solver.solution.obj_val_dual)
  out["r_prim"] = jnum(solver.solution.r_prim)
  out["r_dual"] = jnum(solver.solution.r_dual)
  out["x"] = jarr_double(solver.solution.x[:])
  out["s"] = jarr_double(solver.solution.s[:])
  out["z"] = jarr_double(solver.solution.z[:])
  out["telemetry"] = telemetry_to_json(trace)
  out["certificate"] = cert_to_json(cert)
  Json::object(out).stringify()
}

///|
fn handle_custom_mps(obj : Map[String, Json]) -> String raise {
  let raw = get_string(obj, "problem_mps", "")
  if raw.length() == 0 {
    return error_json("Missing problem_mps field")
  }
  let mp = @clarabel.parse_mps(raw)
  let solver = mp.to_solver()
  let trace = solver.solve_with_telemetry()
  let cert = @clarabel.verify_solution(
    mp.p,
    mp.q[:],
    mp.a,
    mp.b[:],
    mp.cones[:],
    solver.solution,
  )
  let vnames : Array[Json] = []
  for vn in mp.var_names {
    vnames.push(Json::string(vn))
  }
  let out : Map[String, Json] = Map([])
  out["ok"] = Json::boolean(true)
  out["scenario"] = Json::string("custom_mps")
  out["name"] = Json::string(mp.name)
  out["sense"] = Json::string(mp.sense)
  out["n_vars"] = jint(mp.var_names.length())
  out["n_constraints"] = jint(mp.b.length())
  out["var_names"] = Json::array(vnames)
  out["status"] = Json::string(solver.solution.status.to_string())
  out["iterations"] = jint(solver.solution.iterations)
  out["solve_time_ms"] = jnum(solver.solution.solve_time * 1000.0)
  out["obj_val"] = jnum(solver.solution.obj_val)
  out["true_obj"] = jnum(mp.true_objective(solver.solution.obj_val))
  out["obj_offset"] = jnum(mp.obj_offset)
  out["r_prim"] = jnum(solver.solution.r_prim)
  out["r_dual"] = jnum(solver.solution.r_dual)
  out["x"] = jarr_double(solver.solution.x[:])
  out["s"] = jarr_double(solver.solution.s[:])
  out["z"] = jarr_double(solver.solution.z[:])
  out["telemetry"] = telemetry_to_json(trace)
  out["certificate"] = cert_to_json(cert)
  Json::object(out).stringify()
}

///|
fn handle_custom_sdpa(obj : Map[String, Json]) -> String raise {
  let raw = get_string(obj, "problem_sdpa", "")
  if raw.length() == 0 {
    return error_json("Missing problem_sdpa field")
  }
  let sp = @clarabel.parse_sdpa(raw)
  let solver = sp.to_solver()
  let trace = solver.solve_with_telemetry()
  let cert = @clarabel.verify_solution(
    sp.p,
    sp.q[:],
    sp.a,
    sp.b[:],
    sp.cones[:],
    solver.solution,
  )
  let blocks = sp.extract_slack_blocks(solver.solution)
  let bstruct_json : Array[Json] = []
  for bs in sp.block_struct {
    bstruct_json.push(jint(bs))
  }
  let blocks_json : Array[Json] = []
  for mat in blocks {
    let rows_j : Array[Json] = []
    for row in mat {
      rows_j.push(jarr_double(row[:]))
    }
    blocks_json.push(Json::array(rows_j))
  }
  let out : Map[String, Json] = Map([])
  out["ok"] = Json::boolean(true)
  out["scenario"] = Json::string("custom_sdpa")
  out["m_dim"] = jint(sp.m_dim)
  out["n_blocks"] = jint(sp.n_blocks)
  out["block_struct"] = Json::array(bstruct_json)
  out["status"] = Json::string(solver.solution.status.to_string())
  out["iterations"] = jint(solver.solution.iterations)
  out["solve_time_ms"] = jnum(solver.solution.solve_time * 1000.0)
  out["obj_val"] = jnum(solver.solution.obj_val)
  out["obj_val_dual"] = jnum(solver.solution.obj_val_dual)
  out["r_prim"] = jnum(solver.solution.r_prim)
  out["r_dual"] = jnum(solver.solution.r_dual)
  out["x"] = jarr_double(solver.solution.x[:])
  out["s"] = jarr_double(solver.solution.s[:])
  out["z"] = jarr_double(solver.solution.z[:])
  out["slack_blocks"] = Json::array(blocks_json)
  out["telemetry"] = telemetry_to_json(trace)
  out["certificate"] = cert_to_json(cert)
  Json::object(out).stringify()
}

///|
fn run_single_bench(
  case_id : String,
  label : String,
  cone_class : String,
  size_str : String,
  p : @clarabel.CscMatrix,
  q : Array[Double],
  a : @clarabel.CscMatrix,
  b : Array[Double],
  cones : Array[@clarabel.SupportedConeT],
  rust_ref_obj : Double,
  rust_ref_us : Double,
  repeats : Int32,
) -> String raise {
  let solver = @clarabel.DefaultSolver::new(
    p,
    q[:],
    a,
    b[:],
    cones[:],
    @clarabel.DefaultSettings::default(),
  )
  // Warmup
  solver.solve()
  let mut sum_sec = 0.0
  for _ in 0..<repeats {
    solver.solve()
    sum_sec += solver.solution.solve_time
  }
  let trace = solver.solve_with_telemetry()
  let cert = @clarabel.verify_solution(
    p,
    q[:],
    a,
    b[:],
    cones[:],
    solver.solution,
  )
  let out : Map[String, Json] = Map([])
  out["ok"] = Json::boolean(true)
  out["scenario"] = Json::string("bench_case")
  out["case_id"] = Json::string(case_id)
  out["label"] = Json::string(label)
  out["cone_class"] = Json::string(cone_class)
  out["size"] = Json::string(size_str)
  out["status"] = Json::string(solver.solution.status.to_string())
  out["iterations"] = jint(solver.solution.iterations)
  out["obj_val"] = jnum(solver.solution.obj_val)
  out["rust_ref_obj"] = jnum(rust_ref_obj)
  out["rust_ref_us"] = jnum(rust_ref_us)
  out["repeats"] = jint(repeats)
  out["mean_solve_us"] = jnum(sum_sec * 1.0e6 / repeats.to_double())
  out["is_certified"] = Json::boolean(cert.is_certified)
  out["telemetry"] = telemetry_to_json(trace)
  out["certificate"] = cert_to_json(cert)
  Json::object(out).stringify()
}

///|
fn handle_bench_case(obj : Map[String, Json]) -> String raise {
  let case_id = get_string(obj, "case_id", "qp_3x3")
  let repeats_raw = get_int(obj, "repeats", 5)
  let repeats = if repeats_raw < 1 {
    1
  } else if repeats_raw > 50 {
    50
  } else {
    repeats_raw
  }
  match case_id {
    "qp_3x3" => {
      let p = @clarabel.CscMatrix::new(2, 2, [0, 2, 4], [0, 1, 0, 1], [
        4.0, 1.0, 1.0, 2.0,
      ])
      let a = @clarabel.CscMatrix::new(
        6,
        2,
        [0, 6, 12],
        [0, 1, 2, 3, 4, 5, 0, 1, 2, 3, 4, 5],
        [-1.0, -1.0, 0.0, 1.0, 1.0, 0.0, -1.0, 0.0, -1.0, 1.0, 0.0, 1.0],
      )
      run_single_bench(
        case_id,
        "Canonical Dense QP (3×3)",
        "NonnegativeCone",
        "(2, 6)",
        p,
        [1.0, 1.0],
        a,
        [-1.0, 0.0, 0.0, 1.0, 0.7, 0.7],
        [@clarabel.NonnegativeConeT(6)],
        1.880000000626,
        25.68,
        repeats,
      )
    }
    "sparse_lp_n200" => {
      let n = 200
      let pb = @clarabel.ProblemBuilder::new(n)
      for i in 0..<n {
        let ci = @math.sin(0.17 * i.to_double()) -
          0.35 * @math.cos(0.05 * i.to_double())
        pb.set_linear_term(i, ci)
        pb.add_box_bounds(i, Some(0.0), Some(2.0))
      }
      for i in 0..<(n - 2) {
        pb.add_le_constraint([(i, 1.0), (i + 1, 0.5), (i + 2, 0.25)][:], 1.8)
      }
      for g in 0..<5 {
        let terms = Array::makei(40, fn(k) { (g * 40 + k, 1.0) })
        pb.add_eq_constraint(terms[:], 15.0)
      }
      let (p, q, a, bv, cones) = pb.build()
      run_single_bench(
        case_id, "Sparse Coupled-Chain LP", "Zero + Nonneg", "(200, 603)", p, q,
        a, bv, cones, -55.366988470908, 1050.18, repeats,
      )
    }
    "socp_portfolio_10d" => {
      let k = 10
      let p = @clarabel.CscMatrix::identity(k)
      p.scale(0.05)
      let q = Array::makei(k, fn(i) { -0.02 - 0.01 * i.to_double() })
      let rows : Array[Int32] = []
      let cols : Array[Int32] = []
      let vals : Array[Double] = []
      for j in 0..<k {
        rows.push(0)
        cols.push(j)
        vals.push(1.0)
        rows.push(1 + j)
        cols.push(j)
        vals.push(-1.0)
        rows.push(1 + k + 1 + j)
        cols.push(j)
        vals.push(-0.2)
      }
      let a = @clarabel.CscMatrix::new_from_triplets(
        2 + 2 * k,
        k,
        rows,
        cols,
        vals,
      )
      let bv = Array::make(2 + 2 * k, 0.0)
      bv[0] = 1.0
      bv[1 + k] = 0.25
      let cones = [
        @clarabel.ZeroConeT(1),
        @clarabel.NonnegativeConeT(k),
        @clarabel.SecondOrderConeT(k + 1),
      ]
      run_single_bench(
        case_id, "Portfolio SOCP (10 assets)", "SecondOrderCone", "(10, 22)", p,
        q, a, bv, cones, -0.093666665292, 39.47, repeats,
      )
    }
    "expcone_maxent_5" => {
      let m = 5
      let nv = 2 * m
      let p = @clarabel.CscMatrix::zeros(nv, nv)
      let q = Array::makei(nv, fn(i) { if i < m { 0.0 } else { -1.0 } })
      let rows : Array[Int32] = []
      let cols : Array[Int32] = []
      let vals : Array[Double] = []
      for i in 0..<m {
        rows.push(3 * i)
        cols.push(m + i)
        vals.push(-1.0)
        rows.push(3 * i + 1)
        cols.push(i)
        vals.push(-1.0)
      }
      for j in 0..<m {
        rows.push(3 * m)
        cols.push(j)
        vals.push(1.0)
        rows.push(3 * m + 1)
        cols.push(j)
        vals.push(j.to_double())
      }
      let a = @clarabel.CscMatrix::new_from_triplets(
        3 * m + 2,
        nv,
        rows,
        cols,
        vals,
      )
      let bv = Array::make(3 * m + 2, 0.0)
      for i in 0..<m {
        bv[3 * i + 2] = 1.0
      }
      bv[3 * m] = 1.0
      bv[3 * m + 1] = 2.0
      let cones : Array[@clarabel.SupportedConeT] = []
      for _ in 0..<m {
        cones.push(@clarabel.ExponentialConeT)
      }
      cones.push(@clarabel.ZeroConeT(2))
      run_single_bench(
        case_id, "Max-Entropy (5×ExpCone)", "ExponentialCone", "(10, 17)", p, q,
        a, bv, cones, -1.609437913004, 46.39, repeats,
      )
    }
    "powercone_pnorm_10" => {
      let k = 10
      let pb = @clarabel.ProblemBuilder::new(2 * k)
      let eq_terms : Array[(Int32, Double)] = []
      for i in 0..<k {
        pb.set_linear_term(k + i, 1.0)
        eq_terms.push((i, (i + 1).to_double()))
        pb.add_cone_block(
          [[(k + i, -1.0)], [], [(i, -1.0)]][:],
          [0.0, 1.0, 0.0][:],
          @clarabel.PowerConeT(0.6),
        )
      }
      pb.add_eq_constraint(eq_terms[:], 25.0)
      let (p, q, a, bv, cones) = pb.build()
      run_single_bench(
        case_id, "p-Norm Minimization (10×Pow)", "PowerCone", "(20, 31)", p, q,
        a, bv, cones, 2.045472005812, 144.0, repeats,
      )
    }
    "genpower_pnorm_8" => {
      let k = 8
      let pb = @clarabel.ProblemBuilder::new(4 * k)
      let eq_terms : Array[(Int32, Double)] = []
      for i in 0..<k {
        pb.set_linear_term(4 * i, 1.0 + 0.1 * i.to_double())
        pb.set_linear_term(4 * i + 1, 1.2)
        pb.set_linear_term(4 * i + 2, 0.9)
        pb.add_cone_block(
          [
            [(4 * i, -1.0)],
            [(4 * i + 1, -1.0)],
            [(4 * i + 2, -1.0)],
            [(4 * i + 3, -1.0)],
          ][:],
          [0.0, 0.0, 0.0, 0.0][:],
          @clarabel.GenPowerConeT([0.4, 0.35, 0.25], 1),
        )
        eq_terms.push((4 * i + 3, (i + 1).to_double()))
      }
      pb.add_eq_constraint(eq_terms[:], 20.0)
      let (p, q, a, bv, cones) = pb.build()
      run_single_bench(
        case_id, "Generalized Power (8×4D)", "GenPowerCone", "(32, 33)", p, q, a,
        bv, cones, 9.454984582649, 138.61, repeats,
      )
    }
    "sdp_maxcut_6x6" => {
      let n = 6
      let svec_dim = @clarabel.triangular_number(n)
      let edges = [
        (0, 1, 2.0),
        (1, 2, 2.0),
        (2, 0, 2.0),
        (3, 4, 3.0),
        (4, 5, 3.0),
        (5, 3, 3.0),
        (0, 3, 1.5),
        (1, 4, 1.5),
        (2, 5, 1.5),
      ]
      let pb = @clarabel.ProblemBuilder::new(svec_dim)
      for e in edges {
        pb.add_linear_term(
          svec_idx(e.0, e.1),
          0.5 * e.2 * @clarabel.FRAC_1_SQRT_2,
        )
      }
      for i in 0..<n {
        pb.add_eq_constraint([(svec_idx(i, i), 1.0)][:], 1.0)
      }
      let psd_rows = Array::makei(svec_dim, fn(k) { [(k, -1.0)] })
      pb.add_cone_block(
        psd_rows[:],
        Array::make(svec_dim, 0.0)[:],
        @clarabel.PSDTriangleConeT(n),
      )
      let (p, q, a, bv, cones) = pb.build()
      run_single_bench(
        case_id, "Prism Max-Cut SDP (6×6)", "PSDTriangleCone", "(21, 27)", p, q,
        a, bv, cones, -5.999999998824, 142.0, repeats,
      )
    }
    "sdp_mobius_8x8" => {
      let n = 8
      let svec_dim = @clarabel.triangular_number(n)
      let edges : Array[(Int32, Int32, Double)] = []
      for i in 0..<8 {
        edges.push((i, (i + 1) % 8, 1.0))
      }
      for i in 0..<4 {
        edges.push((i, i + 4, 1.4))
      }
      let pb = @clarabel.ProblemBuilder::new(svec_dim)
      for e in edges {
        pb.add_linear_term(
          svec_idx(e.0, e.1),
          0.5 * e.2 * @clarabel.FRAC_1_SQRT_2,
        )
      }
      for i in 0..<n {
        pb.add_eq_constraint([(svec_idx(i, i), 1.0)][:], 1.0)
      }
      let psd_rows = Array::makei(svec_dim, fn(k) { [(k, -1.0)] })
      pb.add_cone_block(
        psd_rows[:],
        Array::make(svec_dim, 0.0)[:],
        @clarabel.PSDTriangleConeT(n),
      )
      let (p, q, a, bv, cones) = pb.build()
      run_single_bench(
        case_id, "Möbius Max-Cut SDP (8×8)", "PSDTriangleCone", "(36, 44)", p,
        q, a, bv, cones, -5.628427121738, 268.91, repeats,
      )
    }
    "parametric_frontier_10pt" => {
      let returns = [0.11, 0.13, 0.06, 0.035, 0.075]
      let risk_factor = [
        [0.14, 0.17, 0.05, -0.02, 0.02],
        [0.10, 0.0, 0.0, 0.0, 0.0],
        [0.0, 0.14, 0.0, 0.0, 0.0],
        [0.0, 0.0, 0.05, 0.0, 0.0],
        [0.0, 0.0, 0.0, 0.03, 0.0],
        [0.0, 0.0, 0.0, 0.0, 0.12],
      ]
      let n = returns.length()
      let k = risk_factor.length()
      let pb = @clarabel.ProblemBuilder::new(n + 1)
      for i in 0..<n {
        pb.set_linear_term(i, -returns[i])
      }
      pb.set_linear_term(n, 0.1)
      pb.add_eq_constraint(Array::makei(n, fn(i) { (i, 1.0) })[:], 1.0)
      for i in 0..<n {
        pb.add_box_bounds(i, Some(0.0), Some(0.5))
      }
      let soc_rows : Array[Array[(Int32, Double)]] = []
      soc_rows.push([(n, -1.0)])
      for r in 0..<k {
        let row : Array[(Int32, Double)] = []
        for j in 0..<n {
          if risk_factor[r][j] != 0.0 {
            row.push((j, -risk_factor[r][j]))
          }
        }
        soc_rows.push(row)
      }
      pb.add_cone_block(
        soc_rows[:],
        Array::make(k + 1, 0.0)[:],
        @clarabel.SecondOrderConeT(k + 1),
      )
      let (p, q, a, bv, cones) = pb.build()
      let ps = @clarabel.ParametricSolver::new(p, q[:], a, bv[:], cones[:])
      let gammas = [0.05, 0.1, 0.2, 0.35, 0.5, 0.75, 1.0, 1.5, 2.5, 4.0]
      let updates = gammas.map(fn(g) {
        @clarabel.ParametricUpdate::for_q_partial(g, [n], [g])
      })
      let _ = ps.solve_batch(updates[:])
      let mut sum_sec = 0.0
      let mut last_rep = ps.solve_batch(updates[:])
      sum_sec += last_rep.total_solve_time
      for _ in 1..<repeats {
        last_rep = ps.solve_batch(updates[:])
        sum_sec += last_rep.total_solve_time
      }
      let out : Map[String, Json] = Map([])
      out["ok"] = Json::boolean(true)
      out["scenario"] = Json::string("bench_case")
      out["case_id"] = Json::string(case_id)
      out["label"] = Json::string("Markowitz Frontier (10× sweep)")
      out["cone_class"] = Json::string("Parametric SOCP")
      out["size"] = Json::string("10×(6, 18)")
      out["status"] = Json::string(
        if last_rep.solved_count == 10 {
          "Solved"
        } else {
          "Partial"
        },
      )
      out["iterations"] = jint(last_rep.total_iterations)
      out["obj_val"] = jnum(last_rep.results[9].obj_val)
      out["rust_ref_obj"] = jnum(0.071573028320)
      out["rust_ref_us"] = jnum(354.32)
      out["repeats"] = jint(repeats)
      out["mean_solve_us"] = jnum(sum_sec * 1.0e6 / repeats.to_double())
      out["is_certified"] = Json::boolean(last_rep.solved_count == 10)
      Json::object(out).stringify()
    }
    "mpc_12step" => {
      let h = 12
      let n = 2 * (h + 1) + h
      let pb = @clarabel.ProblemBuilder::new(n)
      for t in 0..<h {
        pb.add_quad_term(2 * t, 2 * t, 10.0)
        pb.add_quad_term(2 * t + 1, 2 * t + 1, 2.0)
        pb.add_quad_term(2 * (h + 1) + t, 2 * (h + 1) + t, 0.5)
      }
      pb.add_quad_term(2 * h, 2 * h, 20.0)
      pb.add_quad_term(2 * h + 1, 2 * h + 1, 4.0)
      pb.add_eq_constraint([(0, 1.0)][:], 1.0)
      pb.add_eq_constraint([(1, 1.0)][:], -0.5)
      for t in 0..<h {
        let u_idx = 2 * (h + 1) + t
        pb.add_eq_constraint(
          [(2 * (t + 1), 1.0), (2 * t, -1.0), (2 * t + 1, -0.2), (u_idx, -0.02)][:],
          0.0,
        )
        pb.add_eq_constraint(
          [(2 * (t + 1) + 1, 1.0), (2 * t + 1, -0.95), (u_idx, -0.2)][:],
          0.0,
        )
      }
      for t in 1..<=h {
        pb.add_le_constraint([(2 * t + 1, 1.0)][:], 2.0)
        pb.add_le_constraint([(2 * t + 1, -1.0)][:], 2.0)
      }
      for t in 0..<h {
        let u_idx = 2 * (h + 1) + t
        pb.add_le_constraint([(u_idx, 1.0)][:], 1.5)
        pb.add_le_constraint([(u_idx, -1.0)][:], 1.5)
      }
      let (p, q, a, bv, cones) = pb.build()
      let ps = @clarabel.ParametricSolver::new(p, q[:], a, bv[:], cones[:])
      let init_states = [
        (1.0, -0.5),
        (0.9, -0.3),
        (0.8, -0.1),
        (0.6, 0.1),
        (0.4, 0.2),
        (-0.5, 0.4),
        (-0.8, 0.2),
        (-1.0, -0.2),
        (1.2, -0.6),
        (0.2, -0.8),
      ]
      let updates = init_states.map(fn(st) {
        @clarabel.ParametricUpdate::for_b_partial(st.0, [0, 1], [st.0, st.1])
      })
      let _ = ps.solve_batch(updates[:])
      let mut sum_sec = 0.0
      let mut last_rep = ps.solve_batch(updates[:])
      sum_sec += last_rep.total_solve_time
      for _ in 1..<repeats {
        last_rep = ps.solve_batch(updates[:])
        sum_sec += last_rep.total_solve_time
      }
      let out : Map[String, Json] = Map([])
      out["ok"] = Json::boolean(true)
      out["scenario"] = Json::string("bench_case")
      out["case_id"] = Json::string(case_id)
      out["label"] = Json::string("12-Step LQR-MPC QP (10× updates)")
      out["cone_class"] = Json::string("Parametric QP")
      out["size"] = Json::string("10×(38, 74)")
      out["status"] = Json::string(
        if last_rep.solved_count == 10 {
          "Solved"
        } else {
          "Partial"
        },
      )
      out["iterations"] = jint(last_rep.total_iterations)
      out["obj_val"] = jnum(last_rep.results[9].obj_val)
      out["rust_ref_obj"] = jnum(2.162222068613)
      out["rust_ref_us"] = jnum(837.77)
      out["repeats"] = jint(repeats)
      out["mean_solve_us"] = jnum(sum_sec * 1.0e6 / repeats.to_double())
      out["is_certified"] = Json::boolean(last_rep.solved_count == 10)
      Json::object(out).stringify()
    }
    "sdp_chordal_chain_30" => {
      let n = 30
      let edges = sparse_graph_edges("chain", n)
      let (p, q, a, bv, cones) = build_sparse_maxcut_dual(n, edges)
      run_single_bench(
        case_id, "Sparse Chain SDP (30×30 Chordal)", "Chordal PSD", "(30, 465→84)",
        p, q, a, bv, cones, 45.896765082618, 1087.71, repeats,
      )
    }
    "sdp_chordal_ladder_60" => {
      let n = 60
      let edges = sparse_graph_edges("ladder", n)
      let (p, q, a, bv, cones) = build_sparse_maxcut_dual(n, edges)
      run_single_bench(
        case_id, "Power-Grid Ladder SDP (60×60)", "Chordal PSD", "(60, 1830→274)",
        p, q, a, bv, cones, 106.627968053264, 1742.54, repeats,
      )
    }
    other => error_json("Unknown benchmark case_id: " + other)
  }
}

///|
priv struct MpcDroneCache {
  horizon : Int32
  wp : Double
  wp_term : Double
  ps : @clarabel.ParametricSolver
  q_idx : Array[Int32]
  q_vals : Array[Double]
  b_idx : Array[Int32]
  b_vals : Array[Double]
  a_idx : Array[Int32]
  a_vals : Array[Double]
}

///|
let mpc_drone_cache : Ref[MpcDroneCache?] = { val: None, }

///|
fn find_csc_entry_idx(
  a : @clarabel.CscMatrix,
  row : Int32,
  col : Int32,
) -> Int32 {
  let start = a.colptr[col]
  let stop = a.colptr[col + 1]
  for k in start..<stop {
    if a.rowval[k] == row {
      return k
    }
  }
  -1
}

///|
fn get_or_init_mpc_drone() -> MpcDroneCache raise {
  match mpc_drone_cache.val {
    Some(cache) => cache
    None => {
      let h = 14
      let dt = 0.12
      let half_dt2 = 0.5 * dt * dt
      let drag = 0.35
      let v_decay = 1.0 - drag * dt
      let n_states = 4 * (h + 1)
      let n_vars = n_states + 2 * h + 1
      let eps_idx = n_vars - 1
      let wp = 14.0
      let wv = 1.2
      let wu = 0.35
      let wp_term = 36.0
      let wv_term = 4.0

      let pb = @clarabel.ProblemBuilder::new(n_vars)
      for t in 0..<h {
        pb.add_quad_term(4 * t, 4 * t, 2.0 * wp)
        pb.add_quad_term(4 * t + 1, 4 * t + 1, 2.0 * wp)
        pb.add_quad_term(4 * t + 2, 4 * t + 2, 2.0 * wv)
        pb.add_quad_term(4 * t + 3, 4 * t + 3, 2.0 * wv)
        let u_base = n_states + 2 * t
        pb.add_quad_term(u_base, u_base, 2.0 * wu)
        pb.add_quad_term(u_base + 1, u_base + 1, 2.0 * wu)
      }
      pb.add_quad_term(4 * h, 4 * h, 2.0 * wp_term)
      pb.add_quad_term(4 * h + 1, 4 * h + 1, 2.0 * wp_term)
      pb.add_quad_term(4 * h + 2, 4 * h + 2, 2.0 * wv_term)
      pb.add_quad_term(4 * h + 3, 4 * h + 3, 2.0 * wv_term)
      pb.add_quad_term(eps_idx, eps_idx, 2400.0)
      pb.set_linear_term(eps_idx, 180.0)

      // Rows 0..3: initial state equality constraints
      pb.add_eq_constraint([(0, 1.0)][:], 0.0)
      pb.add_eq_constraint([(1, 1.0)][:], 0.0)
      pb.add_eq_constraint([(2, 1.0)][:], 0.0)
      pb.add_eq_constraint([(3, 1.0)][:], 0.0)

      // Rows 4..(4 + 4*H - 1): discrete 2D double-integrator dynamics with drag
      for t in 0..<h {
        let u_base = n_states + 2 * t
        pb.add_eq_constraint(
          [
            (4 * (t + 1), 1.0),
            (4 * t, -1.0),
            (4 * t + 2, -dt),
            (u_base, -half_dt2),
          ][:],
          0.0,
        )
        pb.add_eq_constraint(
          [
            (4 * (t + 1) + 1, 1.0),
            (4 * t + 1, -1.0),
            (4 * t + 3, -dt),
            (u_base + 1, -half_dt2),
          ][:],
          0.0,
        )
        pb.add_eq_constraint(
          [(4 * (t + 1) + 2, 1.0), (4 * t + 2, -v_decay), (u_base, -dt)][:],
          0.0,
        )
        pb.add_eq_constraint(
          [(4 * (t + 1) + 3, 1.0), (4 * t + 3, -v_decay), (u_base + 1, -dt)][:],
          0.0,
        )
      }

      // Arena box bounds: |px|, |py| <= 4.8 (rows 60..115)
      for t in 1..<=h {
        pb.add_le_constraint([(4 * t, 1.0)][:], 4.8)
        pb.add_le_constraint([(4 * t, -1.0)][:], 4.8)
        pb.add_le_constraint([(4 * t + 1, 1.0)][:], 4.8)
        pb.add_le_constraint([(4 * t + 1, -1.0)][:], 4.8)
      }

      // Velocity bounds: |vx|, |vy| <= v_max (rows 116..171)
      let row_vel_start = pb.nconstraints()
      for t in 1..<=h {
        pb.add_le_constraint([(4 * t + 2, 1.0)][:], 3.2)
        pb.add_le_constraint([(4 * t + 2, -1.0)][:], 3.2)
        pb.add_le_constraint([(4 * t + 3, 1.0)][:], 3.2)
        pb.add_le_constraint([(4 * t + 3, -1.0)][:], 3.2)
      }

      // Thrust bounds: |ax|, |ay| <= u_max (rows 172..227)
      let row_u_start = pb.nconstraints()
      for t in 0..<h {
        let u_base = n_states + 2 * t
        pb.add_le_constraint([(u_base, 1.0)][:], 4.5)
        pb.add_le_constraint([(u_base, -1.0)][:], 4.5)
        pb.add_le_constraint([(u_base + 1, 1.0)][:], 4.5)
        pb.add_le_constraint([(u_base + 1, -1.0)][:], 4.5)
      }

      // Obstacle slack nonnegativity: -eps <= 0 (row 228)
      pb.add_le_constraint([(eps_idx, -1.0)][:], 0.0)

      // Obstacle separating hyperplane for t=1..H (rows 229..242):
      // -nx * px_t - ny * py_t - eps <= -(nx * ox + ny * oy + r_safe)
      let row_obs_start = pb.nconstraints()
      for t in 1..<=h {
        pb.add_le_constraint(
          [(4 * t, -1.0), (4 * t + 1, -1.0), (eps_idx, -1.0)][:],
          100.0,
        )
      }

      let (p, q, a, bv, cones) = pb.build(drop_zeros=false)
      let settings = @clarabel.DefaultSettings::default()
      settings.input_sparse_dropzeros = false
      settings.presolve_enable = false
      settings.chordal_decomposition_enable = false
      // Real-time 60fps MPC precision: 1e-6 gives sub-millimeter tracking at maximum speed
      settings.tol_gap_abs = 1.0e-6
      settings.tol_gap_rel = 1.0e-6
      settings.tol_feas = 1.0e-6
      let ps = @clarabel.ParametricSolver::new(
        p,
        q[:],
        a,
        bv[:],
        cones[:],
        settings~,
      )

      // Precompute reusable index arrays for zero-allocation updates
      let q_idx : Array[Int32] = []
      for t in 0..<=h {
        q_idx.push(4 * t)
        q_idx.push(4 * t + 1)
      }
      let q_vals = Array::make(q_idx.length(), 0.0)

      let b_idx : Array[Int32] = [0, 1, 2, 3]
      for k in 0..<(4 * h) {
        b_idx.push(row_vel_start + k)
      }
      for k in 0..<(4 * h) {
        b_idx.push(row_u_start + k)
      }
      for k in 0..<h {
        b_idx.push(row_obs_start + k)
      }
      let b_vals = Array::make(b_idx.length(), 0.0)

      let a_idx : Array[Int32] = []
      for t in 1..<=h {
        let row = row_obs_start + (t - 1)
        let ix = find_csc_entry_idx(a, row, 4 * t)
        let iy = find_csc_entry_idx(a, row, 4 * t + 1)
        a_idx.push(ix)
        a_idx.push(iy)
      }
      let a_vals = Array::make(a_idx.length(), 0.0)

      let cache : MpcDroneCache = {
        horizon: h,
        wp,
        wp_term,
        ps,
        q_idx,
        q_vals,
        b_idx,
        b_vals,
        a_idx,
        a_vals,
      }
      mpc_drone_cache.val = Some(cache)
      cache
    }
  }
}

///|
fn handle_mpc_2d_drone(obj : Map[String, Json]) -> String raise {
  let cache = get_or_init_mpc_drone()
  let h = cache.horizon
  let n_states = 4 * (h + 1)

  let px0 = @clarabel.clip(get_double(obj, "px", -3.2), -4.75, 4.75)
  let py0 = @clarabel.clip(get_double(obj, "py", -1.6), -4.75, 4.75)
  let vx0 = @clarabel.clip(get_double(obj, "vx", 0.0), -6.0, 6.0)
  let vy0 = @clarabel.clip(get_double(obj, "vy", 0.0), -6.0, 6.0)
  let tx = @clarabel.clip(get_double(obj, "target_x", 3.0), -4.6, 4.6)
  let ty = @clarabel.clip(get_double(obj, "target_y", 1.8), -4.6, 4.6)
  let u_max = @clarabel.clip(get_double(obj, "u_max", 4.5), 1.0, 12.0)
  let v_max = @clarabel.clip(get_double(obj, "v_max", 3.2), 0.8, 8.0)
  let sim_dt = @clarabel.clip(get_double(obj, "sim_dt", 0.04), 0.005, 0.15)
  let wind_x = @clarabel.clip(get_double(obj, "wind_x", 0.0), -8.0, 8.0)
  let wind_y = @clarabel.clip(get_double(obj, "wind_y", 0.0), -8.0, 8.0)
  let obs_enabled = get_bool(obj, "obstacle_enabled", true)
  let obs_x = @clarabel.clip(get_double(obj, "obs_x", 0.0), -4.0, 4.0)
  let obs_y = @clarabel.clip(get_double(obj, "obs_y", 0.2), -4.0, 4.0)
  let obs_r = @clarabel.clip(get_double(obj, "obs_r", 0.95), 0.3, 2.2)
  let include_telemetry = get_bool(obj, "include_telemetry", false)
  let inject_infeasible = get_bool(obj, "inject_infeasible", false)

  // Explicit fault-injection path: solve a genuinely conflicting hard-corridor QP
  // (px_1 <= -2.0 AND px_1 >= +2.0 with zero slack) so Wasm returns a certified
  // `PrimalInfeasible` Farkas certificate and halts closed-loop motion cleanly.
  if inject_infeasible {
    let pb_f = @clarabel.ProblemBuilder::new(2)
    pb_f.add_quad_term(0, 0, 2.0)
    pb_f.add_quad_term(1, 1, 2.0)
    pb_f.set_linear_term(0, -2.0 * tx)
    pb_f.set_linear_term(1, -2.0 * ty)
    pb_f.add_le_constraint([(0, 1.0)][:], -2.0) // px_1 <= -2.0
    pb_f.add_le_constraint([(0, -1.0)][:], -2.0) // -px_1 <= -2.0  (px_1 >= +2.0)
    let (pf, qf, af, bf, cf) = pb_f.build()
    let sf = @clarabel.DefaultSolver::new(
      pf,
      qf[:],
      af,
      bf[:],
      cf[:],
      @clarabel.DefaultSettings::default(),
    )
    let ftrace = sf.solve_with_telemetry()
    let fcert = @clarabel.verify_solution(
      pf,
      qf[:],
      af,
      bf[:],
      cf[:],
      sf.solution,
    )
    let out_f : Map[String, Json] = Map([])
    out_f["ok"] = Json::boolean(true)
    out_f["scenario"] = Json::string("mpc_2d_drone")
    out_f["status"] = Json::string(sf.solution.status.to_string())
    out_f["infeasible_fault"] = Json::boolean(true)
    out_f["fault_reason"] = Json::string(
      "Conflicting hard safety corridor (px_1 <= -2.0 AND px_1 >= +2.0, zero slack) — closed-loop motion halted",
    )
    out_f["target_blocked"] = Json::boolean(false)
    out_f["iterations"] = jint(sf.solution.iterations)
    out_f["solve_us"] = jnum(sf.solution.solve_time * 1.0e6)
    out_f["solve_time_ms"] = jnum(sf.solution.solve_time * 1000.0)
    out_f["obj_val"] = jnum(sf.solution.obj_val)
    out_f["r_prim"] = jnum(sf.solution.r_prim)
    out_f["r_dual"] = jnum(sf.solution.r_dual)
    out_f["n_vars"] = jint(2)
    out_f["n_constraints"] = jint(2)
    out_f["horizon"] = jint(h)
    out_f["traj_x"] = Json::array([])
    out_f["traj_y"] = Json::array([])
    out_f["u0"] = jarr_double([0.0, 0.0][:])
    out_f["next_state"] = jarr_double([px0, py0, 0.0, 0.0][:])
    out_f["slack_eps"] = jnum(0.0)
    out_f["obstacle_active"] = Json::boolean(obs_enabled)
    out_f["plane_nx"] = jnum(0.0)
    out_f["plane_ny"] = jnum(0.0)
    out_f["plane_rhs"] = jnum(100.0)
    out_f["telemetry"] = telemetry_to_json(ftrace)
    out_f["certificate"] = cert_to_json(fcert)
    return Json::object(out_f).stringify()
  }

  let target_blocked = obs_enabled &&
    ((tx - obs_x) * (tx - obs_x) + (ty - obs_y) * (ty - obs_y)).sqrt() <
    obs_r + 0.12

  // Compute convex separating hyperplane for circular obstacle
  let r_safe = obs_r + 0.24
  let mut plane_nx = 0.0
  let mut plane_ny = 0.0
  let mut plane_rhs = 100.0
  if obs_enabled {
    let seg_x = tx - px0
    let seg_y = ty - py0
    let seg_len2 = seg_x * seg_x + seg_y * seg_y
    let u_proj = if seg_len2 > 1.0e-9 {
      @clarabel.clip(
        ((obs_x - px0) * seg_x + (obs_y - py0) * seg_y) / seg_len2,
        0.0,
        1.0,
      )
    } else {
      0.0
    }
    let cx = px0 + u_proj * seg_x
    let cy = py0 + u_proj * seg_y
    let cdx = cx - obs_x
    let cdy = cy - obs_y
    let cdist = (cdx * cdx + cdy * cdy).sqrt()
    let dx0 = px0 - obs_x
    let dy0 = py0 - obs_y
    let dist0 = (dx0 * dx0 + dy0 * dy0).sqrt()

    if cdist > r_safe + 0.02 && dist0 > r_safe {
      // Straight segment clears obstacle: tangent hyperplane separates both p0 and target
      plane_nx = cdx / cdist
      plane_ny = cdy / cdist
    } else {
      let (rx, ry) = if dist0 > 1.0e-6 {
        (dx0 / dist0, dy0 / dist0)
      } else {
        (-1.0, 0.0)
      }
      let t_vec_x = -ry
      let t_vec_y = rx
      let tdx = tx - obs_x
      let tdy = ty - obs_y
      let dot_r = tdx * rx + tdy * ry
      if dot_r < 0.35 * r_safe {
        // Obstacle blocks target: gently tilt tangent normal toward the open shoulder
        let lat = tdx * t_vec_x +
          tdy * t_vec_y +
          0.45 * (vx0 * t_vec_x + vy0 * t_vec_y)
        let sgn = if lat >= 0.0 { 1.0 } else { -1.0 }
        let cos_t = 0.9689124217106447 // cos(0.25)
        let sin_t = 0.24740395925452294 // sin(0.25)
        plane_nx = cos_t * rx + sgn * sin_t * t_vec_x
        plane_ny = cos_t * ry + sgn * sin_t * t_vec_y
      } else {
        plane_nx = rx
        plane_ny = ry
      }
    }
    plane_rhs = -(plane_nx * obs_x + plane_ny * obs_y + r_safe)
  }

  // Fill reusable update buffers in place
  for t in 0..<h {
    cache.q_vals[2 * t] = -2.0 * cache.wp * tx
    cache.q_vals[2 * t + 1] = -2.0 * cache.wp * ty
  }
  cache.q_vals[2 * h] = -2.0 * cache.wp_term * tx
  cache.q_vals[2 * h + 1] = -2.0 * cache.wp_term * ty

  cache.b_vals[0] = px0
  cache.b_vals[1] = py0
  cache.b_vals[2] = vx0
  cache.b_vals[3] = vy0
  let mut bi = 4
  for _ in 0..<(4 * h) {
    cache.b_vals[bi] = v_max
    bi += 1
  }
  for _ in 0..<(4 * h) {
    cache.b_vals[bi] = u_max
    bi += 1
  }
  for _ in 0..<h {
    cache.b_vals[bi] = plane_rhs
    bi += 1
  }

  for t in 0..<h {
    cache.a_vals[2 * t] = -plane_nx
    cache.a_vals[2 * t + 1] = -plane_ny
  }

  let solver = cache.ps.solver()
  solver.update_data(
    @clarabel.MatrixUpdate::NoOp,
    @clarabel.VectorUpdate::Partial(cache.q_idx, cache.q_vals),
    @clarabel.MatrixUpdate::Partial(cache.a_idx, cache.a_vals),
    @clarabel.VectorUpdate::Partial(cache.b_idx, cache.b_vals),
  )

  let trace = if include_telemetry {
    solver.solve_with_telemetry()
  } else {
    solver.solve()
    []
  }

  let sol = solver.solution
  let traj_x = Array::makei(h + 1, fn(t) { sol.x[4 * t] })
  let traj_y = Array::makei(h + 1, fn(t) { sol.x[4 * t + 1] })
  let ax0 = @clarabel.clip(sol.x[n_states], -u_max, u_max)
  let ay0 = @clarabel.clip(sol.x[n_states + 1], -u_max, u_max)

  // Advance drone physics by sim_dt (with optional external wind disturbance)
  let eff_ax = ax0 + wind_x
  let eff_ay = ay0 + wind_y
  let next_px = @clarabel.clip(
    px0 + sim_dt * vx0 + 0.5 * sim_dt * sim_dt * eff_ax,
    -4.8,
    4.8,
  )
  let next_py = @clarabel.clip(
    py0 + sim_dt * vy0 + 0.5 * sim_dt * sim_dt * eff_ay,
    -4.8,
    4.8,
  )
  let sim_decay = 1.0 - 0.35 * sim_dt
  let next_vx = @clarabel.clip(sim_decay * vx0 + sim_dt * eff_ax, -v_max, v_max)
  let next_vy = @clarabel.clip(sim_decay * vy0 + sim_dt * eff_ay, -v_max, v_max)

  let out : Map[String, Json] = Map([])
  out["ok"] = Json::boolean(true)
  out["scenario"] = Json::string("mpc_2d_drone")
  out["status"] = Json::string(sol.status.to_string())
  out["infeasible_fault"] = Json::boolean(false)
  out["target_blocked"] = Json::boolean(target_blocked)
  out["iterations"] = jint(sol.iterations)
  out["solve_us"] = jnum(sol.solve_time * 1.0e6)
  out["solve_time_ms"] = jnum(sol.solve_time * 1000.0)
  out["obj_val"] = jnum(sol.obj_val)
  out["r_prim"] = jnum(sol.r_prim)
  out["r_dual"] = jnum(sol.r_dual)
  out["n_vars"] = jint(n_states + 2 * h + 1)
  out["n_constraints"] = jint(solver.data.m)
  out["horizon"] = jint(h)
  out["traj_x"] = jarr_double(traj_x[:])
  out["traj_y"] = jarr_double(traj_y[:])
  out["u0"] = jarr_double([ax0, ay0][:])
  out["next_state"] = jarr_double([next_px, next_py, next_vx, next_vy][:])
  out["slack_eps"] = jnum(sol.x[n_states + 2 * h])
  out["obstacle_active"] = Json::boolean(obs_enabled)
  out["plane_nx"] = jnum(plane_nx)
  out["plane_ny"] = jnum(plane_ny)
  out["plane_rhs"] = jnum(plane_rhs)
  if include_telemetry {
    out["telemetry"] = telemetry_to_json(trace)
  }
  Json::object(out).stringify()
}

///|
fn sparse_graph_edges(
  graph : String,
  n : Int32,
) -> Array[(Int32, Int32, Double)] {
  let edges : Array[(Int32, Int32, Double)] = []
  match graph {
    "ladder" => {
      let half = n / 2
      for i in 0..<(half - 1) {
        edges.push((i, i + 1, 1.0 + 0.2 * @math.cos(0.4 * i.to_double())))
        edges.push(
          (half + i, half + i + 1, 1.1 + 0.2 * @math.sin(0.3 * i.to_double())),
        )
      }
      for i in 0..<half {
        edges.push((i, half + i, 1.5))
      }
      if half * 2 < n {
        edges.push((half - 1, n - 1, 1.0))
      }
    }
    "ring" =>
      for i in 0..<n {
        let j1 = (i + 1) % n
        let (u1, v1) = if i < j1 { (i, j1) } else { (j1, i) }
        edges.push((u1, v1, 1.0 + 0.25 * @math.sin(0.6 * i.to_double())))
        if i % 2 == 0 {
          let j2 = (i + 2) % n
          let (u2, v2) = if i < j2 { (i, j2) } else { (j2, i) }
          edges.push((u2, v2, 0.85))
        }
      }
    "arrow" => {
      for i in 1..<n {
        edges.push((0, i, 1.2 + 0.15 * @math.cos(0.5 * i.to_double())))
      }
      for i in 1..<(n - 1) {
        edges.push((i, i + 1, 1.0))
      }
    }
    _ =>
      // Default: banded sparse chain (bandwidth 2 -> 3x3 cliques)
      for i in 0..<n {
        for k in 1..<=2 {
          if i + k < n {
            edges.push(
              (
                i,
                i + k,
                1.0 + 0.3 * @math.sin(0.5 * i.to_double() + 0.7 * k.to_double()),
              ),
            )
          }
        }
      }
  }
  edges
}

///|
fn build_sparse_maxcut_dual(
  n : Int32,
  edges : Array[(Int32, Int32, Double)],
) -> (
  @clarabel.CscMatrix,
  Array[Double],
  @clarabel.CscMatrix,
  Array[Double],
  Array[@clarabel.SupportedConeT],
) raise {
  let svec = n * (n + 1) / 2
  let p = @clarabel.CscMatrix::zeros(n, n)
  let q = Array::make(n, 1.0)
  let deg = Array::make(n, 0.0)
  let bv = Array::make(svec, 0.0)
  for e in edges {
    let (u, v, w) = e
    deg[u] += w
    deg[v] += w
    let (r, c) = if u <= v { (u, v) } else { (v, u) }
    bv[c * (c + 1) / 2 + r] += 0.25 * w * @clarabel.SQRT_2
  }
  for i in 0..<n {
    bv[i * (i + 1) / 2 + i] = -0.25 * deg[i]
  }
  let cb = @clarabel.CscBuilder::new(svec, n)
  for i in 0..<n {
    cb.push(i * (i + 1) / 2 + i, i, -1.0)
  }
  let a = cb.build()
  (p, q, a, bv, [@clarabel.PSDTriangleConeT(n)])
}

///|
fn handle_chordal_sdp(obj : Map[String, Json]) -> String raise {
  let graph = get_string(obj, "graph", "chain")
  let size_raw = get_int(obj, "size", 30)
  let size = if size_raw < 6 {
    6
  } else if size_raw > 100 {
    100
  } else {
    size_raw
  }
  let merge_method = get_string(obj, "merge_method", "clique_graph")
  let compact = get_bool(obj, "compact", true)
  let compare_dense = get_bool(obj, "compare_dense", false) && size <= 30

  let edges = sparse_graph_edges(graph, size)
  let (p, q, a, bv, cones) = build_sparse_maxcut_dual(size, edges)

  let st = @clarabel.DefaultSettings::default()
  st.chordal_decomposition_enable = true
  st.chordal_decomposition_merge_method = merge_method
  st.chordal_decomposition_compact = compact
  st.chordal_decomposition_complete_dual = true

  let solver = @clarabel.DefaultSolver::new(p, q[:], a, bv[:], cones[:], st)
  let summary = solver.chordal_summary()
  let trace = solver.solve_with_telemetry()

  let clique_dims_json : Array[Json] = []
  let mut max_clique = 0
  for d in summary.clique_dims {
    clique_dims_json.push(jint(d))
    if d > max_clique {
      max_clique = d
    }
  }

  let edges_json : Array[Json] = []
  for e in edges {
    edges_json.push(Json::array([jint(e.0), jint(e.1)]))
  }

  let out : Map[String, Json] = Map([])
  out["ok"] = Json::boolean(true)
  out["scenario"] = Json::string("chordal_sdp")
  out["graph"] = Json::string(graph)
  out["size"] = jint(size)
  out["n_edges"] = jint(edges.length())
  out["merge_method"] = Json::string(merge_method)
  out["compact"] = Json::boolean(compact)
  out["status"] = Json::string(solver.solution.status.to_string())
  out["iterations"] = jint(solver.solution.iterations)
  out["solve_time_ms"] = jnum(solver.solution.solve_time * 1000.0)
  out["obj_val"] = jnum(solver.solution.obj_val)
  out["obj_val_dual"] = jnum(solver.solution.obj_val_dual)
  out["r_prim"] = jnum(solver.solution.r_prim)
  out["r_dual"] = jnum(solver.solution.r_dual)
  out["is_decomposed"] = Json::boolean(summary.is_decomposed)
  out["init_psd_cones"] = jint(summary.init_psd_cones)
  out["premerge_psd_cones"] = jint(summary.premerge_psd_cones)
  out["final_psd_cones"] = jint(summary.final_psd_cones)
  out["original_m"] = jint(summary.original_m)
  out["decomposed_m"] = jint(summary.decomposed_m)
  out["max_clique_dim"] = jint(max_clique)
  out["compression_ratio"] = jnum(
    summary.original_m.to_double() /
    (if summary.decomposed_m > 1 { summary.decomposed_m } else { 1 }).to_double(),
  )
  out["clique_dims"] = Json::array(clique_dims_json)
  out["edges"] = Json::array(edges_json)
  out["telemetry"] = telemetry_to_json(trace)

  if size <= 30 {
    let cert = @clarabel.verify_solution(
      p,
      q[:],
      a,
      bv[:],
      cones[:],
      solver.solution,
    )
    out["certificate"] = cert_to_json(cert)
  }

  if compare_dense {
    let st_dense = @clarabel.DefaultSettings::default()
    st_dense.chordal_decomposition_enable = false
    let d_solver = @clarabel.DefaultSolver::new(
      p,
      q[:],
      a,
      bv[:],
      cones[:],
      st_dense,
    )
    d_solver.solve()
    let d_ms = d_solver.solution.solve_time * 1000.0
    let c_ms = solver.solution.solve_time * 1000.0
    out["dense_status"] = Json::string(d_solver.solution.status.to_string())
    out["dense_iterations"] = jint(d_solver.solution.iterations)
    out["dense_solve_time_ms"] = jnum(d_ms)
    out["dense_obj_val"] = jnum(d_solver.solution.obj_val)
    out["dense_obj_diff"] = jnum(
      (solver.solution.obj_val - d_solver.solution.obj_val).abs(),
    )
    out["dense_speedup"] = jnum(if c_ms > 1.0e-6 { d_ms / c_ms } else { 1.0 })
  }
  Json::object(out).stringify()
}

///|
fn jmat_double(mat : Array[Array[Double]]) -> Json {
  let rows : Array[Json] = []
  for row in mat {
    rows.push(jarr_double(row[:]))
  }
  Json::array(rows)
}

///|
fn handle_lyapunov_lmi(obj : Map[String, Json]) -> String raise {
  let preset = get_string(obj, "preset", "oscillator_2d")
  let damping = get_double(obj, "damping", 3.0)
  let stiffness = get_double(obj, "stiffness", 2.0)
  let min_eig = get_double(obj, "min_eig", 1.0e-3)
  let (a_sys, q_opt) : (Array[Array[Double]], Array[Array[Double]]?) = match
    preset {
    "attitude_3d" =>
      (
        [[-1.0, 0.5, 0.0], [-0.5, -2.0, 0.8], [0.2, -0.4, -1.5]],
        Some([[2.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 3.0]]),
      )
    "unstable_2d" => ([[0.0, 1.0], [-2.0, 0.4]], None)
    _ => ([[0.0, 1.0], [-stiffness, -damping]], None)
  }
  let q_view : ArrayView[Array[Double]]? = match q_opt {
    Some(qm) => Some(qm[:])
    None => None
  }
  let (p, q, a, b, cones) = @clarabel.build_lyapunov_lmi_problem(
    a_sys[:],
    q_weight=q_view,
    min_eig~,
  )
  let st = @clarabel.DefaultSettings::default()
  let solver = @clarabel.DefaultSolver::new(p, q[:], a, b[:], cones[:], st)
  let trace = solver.solve_with_telemetry()
  let res = @clarabel.solve_lyapunov_lmi(
    a_sys[:],
    q_weight=q_view,
    min_eig~,
    settings=st,
  )
  let out : Map[String, Json] = Map([])
  out["ok"] = Json::boolean(true)
  out["scenario"] = Json::string("lyapunov_lmi")
  out["preset"] = Json::string(preset)
  out["n_states"] = jint(a_sys.length())
  out["a_sys"] = jmat_double(a_sys)
  out["p_matrix"] = jmat_double(res.p_matrix)
  out["min_p_eig"] = jnum(res.min_p_eig)
  out["max_lyap_deriv_eig"] = jnum(res.max_lyap_deriv_eig)
  out["decay_rate_bound"] = jnum(res.decay_rate_bound)
  out["is_stable"] = Json::boolean(res.is_stable)
  out["status"] = Json::string(res.status.to_string())
  out["iterations"] = jint(res.iterations)
  out["solve_time_ms"] = jnum(solver.solution.solve_time * 1000.0)
  out["obj_val"] = jnum(solver.solution.obj_val)
  out["x"] = jarr_double(solver.solution.x[:])
  out["s"] = jarr_double(solver.solution.s[:])
  out["z"] = jarr_double(solver.solution.z[:])
  out["problem_json"] = Json::string(solver.to_json_str())
  out["telemetry"] = telemetry_to_json(trace)
  out["certificate"] = cert_to_json(res.certificate)
  Json::object(out).stringify()
}

///|
/// Execute the buffered JSON request inside WebAssembly and write the JSON response
/// into the output byte buffer. Returns the response byte length.
#export_name("solve_request")
pub fn solve_request() -> Int32 {
  let req_str = read_ascii_utf8_request()
  let resp = try {
    let parsed = @json.parse(req_str)
    match parsed {
      Object(obj) =>
        match get_string(obj, "scenario", "") {
          "mpc_2d_drone" => handle_mpc_2d_drone(obj)
          "lyapunov_lmi" => handle_lyapunov_lmi(obj)
          "chordal_sdp" => handle_chordal_sdp(obj)
          "portfolio" => handle_portfolio(obj)
          "maxent" => handle_maxent(obj)
          "maxcut" => handle_maxcut(obj)
          "custom_json" => handle_custom_json(obj)
          "custom_mps" => handle_custom_mps(obj)
          "custom_sdpa" => handle_custom_sdpa(obj)
          "bench_case" => handle_bench_case(obj)
          other => error_json("Unknown scenario: " + other)
        }
      _ => error_json("Request must be a JSON object")
    }
  } catch {
    e => error_json("Solver error: " + e.to_string())
  }
  write_utf8_response(resp)
}
