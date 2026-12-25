///|
/// Parametric hot-updating batch solver and structured per-iteration telemetry hooks
/// for MPC receding-horizon control, quantitative portfolio frontier sweeps, and live monitoring.

// =========================================================================
// Structured Iteration Telemetry Hooks
// =========================================================================

///|
#derive(Debug)
pub(all) struct IterationTelemetry {
  iteration : Int32
  mu : Double
  sigma : Double
  step_length : Double
  cost_primal : Double
  cost_dual : Double
  res_primal : Double
  res_dual : Double
  gap_abs : Double
  gap_rel : Double
  ktratio : Double
  elapsed_sec : Double
}

///|
pub fn IterationTelemetry::from_info(info : DefaultInfo) -> IterationTelemetry {
  {
    iteration: info.iterations,
    mu: info.mu,
    sigma: info.sigma,
    step_length: info.step_length,
    cost_primal: info.cost_primal,
    cost_dual: info.cost_dual,
    res_primal: info.res_primal,
    res_dual: info.res_dual,
    gap_abs: info.gap_abs,
    gap_rel: info.gap_rel,
    ktratio: info.ktratio,
    elapsed_sec: info.solve_time,
  }
}

///|
/// Structured iteration telemetry collector attachable via `DefaultSolver` callback hooks,
/// with optional composable early-termination predicate.
struct TelemetryCollector {
  records : Array[IterationTelemetry]
  stop_predicate : ((DefaultInfo) -> Bool)?
}

///|
pub fn TelemetryCollector::new(
  stop_predicate~ : ((DefaultInfo) -> Bool)? = None,
) -> TelemetryCollector {
  { records: [], stop_predicate, }
}

///|
pub fn TelemetryCollector::attach(
  self : TelemetryCollector,
  solver : DefaultSolver,
) -> Unit {
  solver.set_termination_callback(fn(info) {
    self.records.push(IterationTelemetry::from_info(info))
    match self.stop_predicate {
      Some(pred) => pred(info)
      None => false
    }
  })
}

///|
pub fn TelemetryCollector::records(
  self : TelemetryCollector,
) -> Array[IterationTelemetry] {
  self.records.copy()
}

///|
pub fn TelemetryCollector::clear(self : TelemetryCollector) -> Unit {
  self.records.clear()
}

///|
pub fn TelemetryCollector::count(self : TelemetryCollector) -> Int32 {
  self.records.length()
}

///|
pub fn TelemetryCollector::last(
  self : TelemetryCollector,
) -> IterationTelemetry? {
  let n = self.records.length()
  if n == 0 {
    None
  } else {
    Some(self.records[n - 1])
  }
}

///|
/// Ratio `mu_final / mu_initial` measuring barrier parameter contraction across the solve.
pub fn TelemetryCollector::mu_reduction_ratio(
  self : TelemetryCollector,
) -> Double {
  let n = self.records.length()
  if n == 0 {
    return 1.0
  }
  let first_mu = self.records[0].mu
  let last_mu = self.records[n - 1].mu
  if first_mu <= 0.0 || !first_mu.is_finite() {
    last_mu
  } else {
    last_mu / first_mu
  }
}

///|
/// Export collected iteration telemetry as CSV for downstream profiling or plotting.
pub fn TelemetryCollector::to_csv(self : TelemetryCollector) -> String {
  let buf = StringBuilder()
  buf.write_string(
    "iteration,mu,sigma,step_length,cost_primal,cost_dual,res_primal,res_dual,gap_abs,gap_rel,ktratio,elapsed_sec\n",
  )
  for r in self.records {
    buf.write_string(r.iteration.to_string())
    buf.write_char(',')
    buf.write_string(r.mu.to_string())
    buf.write_char(',')
    buf.write_string(r.sigma.to_string())
    buf.write_char(',')
    buf.write_string(r.step_length.to_string())
    buf.write_char(',')
    buf.write_string(r.cost_primal.to_string())
    buf.write_char(',')
    buf.write_string(r.cost_dual.to_string())
    buf.write_char(',')
    buf.write_string(r.res_primal.to_string())
    buf.write_char(',')
    buf.write_string(r.res_dual.to_string())
    buf.write_char(',')
    buf.write_string(r.gap_abs.to_string())
    buf.write_char(',')
    buf.write_string(r.gap_rel.to_string())
    buf.write_char(',')
    buf.write_string(r.ktratio.to_string())
    buf.write_char(',')
    buf.write_string(r.elapsed_sec.to_string())
    buf.write_char('\n')
  }
  buf.to_string()
}

///|
/// Run `self.solve()` while recording structured per-iteration telemetry, then detach the hook.
pub fn DefaultSolver::solve_with_telemetry(
  self : DefaultSolver,
  stop_predicate~ : ((DefaultInfo) -> Bool)? = None,
) -> Array[IterationTelemetry] {
  let collector = TelemetryCollector::new(stop_predicate~)
  collector.attach(self)
  self.solve()
  self.unset_termination_callback()
  collector.records()
}

// =========================================================================
// Parametric Hot-Updating Batch Solver
// =========================================================================

///|
/// Parameter update bundle applied to a `ParametricSolver` via `solve_one`, `solve_one_inplace`, or `solve_batch`.
pub(all) struct ParametricUpdate {
  label : String
  param_value : Double
  p : MatrixUpdate
  q : VectorUpdate
  a : MatrixUpdate
  b : VectorUpdate
}

///|
pub fn ParametricUpdate::for_q(
  param_value : Double,
  q : Array[Double],
  label~ : String = "",
) -> ParametricUpdate {
  { label, param_value, p: NoOp, q: Full(q), a: NoOp, b: NoOp, }
}

///|
pub fn ParametricUpdate::for_b(
  param_value : Double,
  b : Array[Double],
  label~ : String = "",
) -> ParametricUpdate {
  { label, param_value, p: NoOp, q: NoOp, a: NoOp, b: Full(b), }
}

///|
pub fn ParametricUpdate::for_q_partial(
  param_value : Double,
  indices : Array[Int32],
  values : Array[Double],
  label~ : String = "",
) -> ParametricUpdate {
  {
    label,
    param_value,
    p: NoOp,
    q: Partial(indices, values),
    a: NoOp,
    b: NoOp,
  }
}

///|
pub fn ParametricUpdate::for_b_partial(
  param_value : Double,
  indices : Array[Int32],
  values : Array[Double],
  label~ : String = "",
) -> ParametricUpdate {
  {
    label,
    param_value,
    p: NoOp,
    q: NoOp,
    a: NoOp,
    b: Partial(indices, values),
  }
}

///|
pub fn ParametricUpdate::for_p_vec(
  param_value : Double,
  p_nzval : Array[Double],
  label~ : String = "",
) -> ParametricUpdate {
  { label, param_value, p: Vec(p_nzval), q: NoOp, a: NoOp, b: NoOp, }
}

///|
pub fn ParametricUpdate::for_p_partial(
  param_value : Double,
  indices : Array[Int32],
  values : Array[Double],
  label~ : String = "",
) -> ParametricUpdate {
  {
    label,
    param_value,
    p: Partial(indices, values),
    q: NoOp,
    a: NoOp,
    b: NoOp,
  }
}

///|
pub fn ParametricUpdate::for_a_vec(
  param_value : Double,
  a_nzval : Array[Double],
  label~ : String = "",
) -> ParametricUpdate {
  { label, param_value, p: NoOp, q: NoOp, a: Vec(a_nzval), b: NoOp, }
}

///|
pub fn ParametricUpdate::for_a_partial(
  param_value : Double,
  indices : Array[Int32],
  values : Array[Double],
  label~ : String = "",
) -> ParametricUpdate {
  {
    label,
    param_value,
    p: NoOp,
    q: NoOp,
    a: Partial(indices, values),
    b: NoOp,
  }
}

///|
pub fn ParametricUpdate::for_qb(
  param_value : Double,
  q : Array[Double],
  b : Array[Double],
  label~ : String = "",
) -> ParametricUpdate {
  { label, param_value, p: NoOp, q: Full(q), a: NoOp, b: Full(b), }
}

///|
pub fn ParametricUpdate::for_qb_partial(
  param_value : Double,
  q_indices : Array[Int32],
  q_values : Array[Double],
  b_indices : Array[Int32],
  b_values : Array[Double],
  label~ : String = "",
) -> ParametricUpdate {
  {
    label,
    param_value,
    p: NoOp,
    q: Partial(q_indices, q_values),
    a: NoOp,
    b: Partial(b_indices, b_values),
  }
}

///|
#derive(Debug)
pub(all) struct ParametricPointResult {
  label : String
  param_value : Double
  status : SolverStatus
  obj_val : Double
  obj_val_dual : Double
  iterations : Int32
  solve_time : Double
  r_prim : Double
  r_dual : Double
  x : Array[Double]
  telemetry : Array[IterationTelemetry]
}

///|
#derive(Debug)
pub(all) struct ParametricBatchReport {
  results : Array[ParametricPointResult]
  total_solve_time : Double
  total_iterations : Int32
  solved_count : Int32
  failed_count : Int32
}

///|
/// High-frequency parametric solver that initializes the symbolic AMD ordering,
/// QDLDL elimination tree, and KKT sparsity pattern once, then re-solves across
/// arbitrary `(P, q, A, b)` updates via zero-reallocation in-place `update_data`.
struct ParametricSolver {
  inner : DefaultSolver
}

///|
/// Construct a `ParametricSolver` with hot data updates guaranteed enabled
/// (`presolve_enable = false`, `input_sparse_dropzeros = false`,
/// `chordal_decomposition_enable = false`).
pub fn ParametricSolver::new(
  p : CscMatrix,
  q : ArrayView[Double],
  a : CscMatrix,
  b : ArrayView[Double],
  cones : ArrayView[SupportedConeT],
  settings~ : DefaultSettings = DefaultSettings::default(),
) -> ParametricSolver raise SolverError {
  let s = settings.copy()
  s.presolve_enable = false
  s.input_sparse_dropzeros = false
  s.chordal_decomposition_enable = false
  let inner = DefaultSolver::new(p, q, a, b, cones, s)
  { inner, }
}

///|
/// Borrow the underlying `DefaultSolver` (for inspecting `solution`, `info`, or direct `update_data`).
pub fn ParametricSolver::solver(self : ParametricSolver) -> DefaultSolver {
  self.inner
}

///|
/// Zero-copy streaming solve: applies `update` in place and solves without cloning `solution.x`.
/// Inspect the latest primal/dual solution directly via `self.solver().solution`.
pub fn ParametricSolver::solve_one_inplace(
  self : ParametricSolver,
  update : ParametricUpdate,
) -> SolverStatus raise DataUpdateError {
  self.inner.update_data(update.p, update.q, update.a, update.b)
  self.inner.solve()
  self.inner.solution.status
}

///|
/// Apply a single `ParametricUpdate`, solve in place, and return a cloned `ParametricPointResult`.
pub fn ParametricSolver::solve_one(
  self : ParametricSolver,
  update : ParametricUpdate,
  collect_telemetry~ : Bool = false,
) -> ParametricPointResult raise DataUpdateError {
  self.inner.update_data(update.p, update.q, update.a, update.b)
  let telemetry = if collect_telemetry {
    self.inner.solve_with_telemetry()
  } else {
    self.inner.solve()
    []
  }
  let sol = self.inner.solution
  {
    label: update.label,
    param_value: update.param_value,
    status: sol.status,
    obj_val: sol.obj_val,
    obj_val_dual: sol.obj_val_dual,
    iterations: sol.iterations,
    solve_time: sol.solve_time,
    r_prim: sol.r_prim,
    r_dual: sol.r_dual,
    x: sol.x.copy(),
    telemetry,
  }
}

///|
/// Sequentially solve an array of `ParametricUpdate` instances reusing the cached KKT factorization structure.
pub fn ParametricSolver::solve_batch(
  self : ParametricSolver,
  updates : ArrayView[ParametricUpdate],
  collect_telemetry~ : Bool = false,
) -> ParametricBatchReport raise DataUpdateError {
  let results : Array[ParametricPointResult] = []
  let mut total_time = 0.0
  let mut total_iters = 0
  let mut solved_count = 0
  let mut failed_count = 0
  for upd in updates {
    let pt = self.solve_one(upd, collect_telemetry~)
    total_time += pt.solve_time
    total_iters += pt.iterations
    if pt.status == Solved || pt.status == AlmostSolved {
      solved_count += 1
    } else {
      failed_count += 1
    }
    results.push(pt)
  }
  {
    results,
    total_solve_time: total_time,
    total_iterations: total_iters,
    solved_count,
    failed_count,
  }
}

// =========================================================================
// Domain Application: Markowitz Efficient Frontier Sweep via Hot Updates
// =========================================================================

///|
#derive(Debug)
pub(all) struct FrontierPoint {
  risk_aversion : Double
  expected_return : Double
  volatility : Double
  sharpe_ratio : Double
  weights : Array[Double]
  status : SolverStatus
  iterations : Int32
  solve_time : Double
  telemetry : Array[IterationTelemetry]
}

///|
/// Sweep a full Markowitz efficient frontier over `risk_aversions` (`gamma` values)
/// by assembling the SOCP KKT structure once and hot-updating only the risk-aversion
/// linear objective coordinate `q[n] = gamma` at each frontier point.
pub fn sweep_markowitz_frontier(
  expected_returns : ArrayView[Double],
  risk_factor : ArrayView[Array[Double]],
  risk_aversions : ArrayView[Double],
  max_weight~ : Double = 1.0,
  collect_telemetry~ : Bool = false,
  settings~ : DefaultSettings = DefaultSettings::default(),
) -> Array[FrontierPoint] raise SolverError {
  let n = expected_returns.length()
  let k = risk_factor.length()
  if n <= 0 || k <= 0 || risk_aversions.length() == 0 {
    raise SolverError::BadInputData(
      "Frontier sweep requires non-empty assets, risk_factor, and risk_aversions",
    )
  }
  if !max_weight.is_finite() ||
    max_weight <= 0.0 ||
    max_weight * n.to_double() < 1.0 - 1.0e-12 {
    raise SolverError::BadInputData("Invalid or infeasible max_weight")
  }
  for r in 0..<k {
    if risk_factor[r].length() != n {
      raise SolverError::BadInputData("risk_factor row length mismatch")
    }
  }
  for g in risk_aversions {
    if !g.is_finite() || g < 0.0 {
      raise SolverError::BadInputData(
        "Every risk_aversion parameter must be finite and >= 0",
      )
    }
  }

  let pb = ProblemBuilder::new(n + 1)
  for i in 0..<n {
    pb.set_linear_term(i, -expected_returns[i])
  }
  pb.set_linear_term(n, risk_aversions[0])

  let budget_terms = Array::makei(n, fn(i) { (i, 1.0) })
  pb.add_eq_constraint(budget_terms[:], 1.0)
  for i in 0..<n {
    pb.add_box_bounds(i, Some(0.0), Some(max_weight))
  }
  let soc_rows : Array[Array[(Int32, Double)]] = []
  soc_rows.push([(n, -1.0)])
  for r in 0..<k {
    let row_terms : Array[(Int32, Double)] = []
    for j in 0..<n {
      let g = risk_factor[r][j]
      if g != 0.0 {
        row_terms.push((j, -g))
      }
    }
    soc_rows.push(row_terms)
  }
  let soc_rhs = Array::make(k + 1, 0.0)
  pb.add_cone_block(soc_rows[:], soc_rhs[:], SecondOrderConeT(k + 1))

  let (p, q, a, b, cones) = pb.build()
  let param_solver = ParametricSolver::new(
    p,
    q[:],
    a,
    b[:],
    cones[:],
    settings~,
  )
  let updates : Array[ParametricUpdate] = []
  for gamma in risk_aversions {
    updates.push(
      ParametricUpdate::for_q_partial(
        gamma,
        [n],
        [gamma],
        label="gamma=" + gamma.to_string(),
      ),
    )
  }
  let batch = param_solver.solve_batch(updates[:], collect_telemetry~) catch {
    _ =>
      raise SolverError::BadInputData(
        "Parametric update failed during frontier sweep",
      )
  }

  let frontier : Array[FrontierPoint] = []
  for pt in batch.results {
    let weights = Array::makei(n, fn(i) { pt.x[i] })
    let mut exp_ret = 0.0
    for i in 0..<n {
      exp_ret += expected_returns[i] * weights[i]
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
    frontier.push({
      risk_aversion: pt.param_value,
      expected_return: exp_ret,
      volatility: vol,
      sharpe_ratio: sharpe,
      weights,
      status: pt.status,
      iterations: pt.iterations,
      solve_time: pt.solve_time,
      telemetry: pt.telemetry,
    })
  }
  frontier
}
