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
  2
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
    other => error_json("Unknown benchmark case_id: " + other)
  }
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
