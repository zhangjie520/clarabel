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
  1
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
  m["status"] = Json::string(cert.status.to_string())
  m["primal_obj"] = jnum(cert.primal_obj)
  m["dual_obj"] = jnum(cert.dual_obj)
  m["primal_residual_inf"] = jnum(cert.primal_residual_inf)
  m["dual_residual_inf"] = jnum(cert.dual_residual_inf)
  m["primal_residual_rel"] = jnum(cert.primal_residual_rel)
  m["dual_residual_rel"] = jnum(cert.dual_residual_rel)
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
  let solver = @clarabel.DefaultSolver::from_json_str(raw)
  let trace = solver.solve_with_telemetry()
  let out : Map[String, Json] = Map([])
  out["ok"] = Json::boolean(true)
  out["scenario"] = Json::string("custom_json")
  out["status"] = Json::string(solver.solution.status.to_string())
  out["iterations"] = jint(solver.solution.iterations)
  out["solve_time_ms"] = jnum(solver.solution.solve_time * 1000.0)
  out["obj_val"] = jnum(solver.solution.obj_val)
  out["obj_val_dual"] = jnum(solver.solution.obj_val_dual)
  out["r_prim"] = jnum(solver.solution.r_prim)
  out["r_dual"] = jnum(solver.solution.r_dual)
  out["x"] = jarr_double(solver.solution.x[:])
  out["telemetry"] = telemetry_to_json(trace)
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
          "portfolio" => handle_portfolio(obj)
          "maxent" => handle_maxent(obj)
          "maxcut" => handle_maxcut(obj)
          "custom_json" => handle_custom_json(obj)
          other => error_json("Unknown scenario: " + other)
        }
      _ => error_json("Request must be a JSON object")
    }
  } catch {
    e => error_json("Solver error: " + e.to_string())
  }
  write_utf8_response(resp)
}
