///|
/// Unit and integration tests for TelemetryCollector, DefaultSolver::solve_with_telemetry,
/// ParametricSolver, and sweep_markowitz_frontier.

///|
test "telemetry_collector_records_history_csv_and_early_stop" {
  let pb = @clarabel.ProblemBuilder::new(2)
  pb.add_quad_term(0, 0, 4.0)
  pb.add_quad_term(0, 1, 1.0)
  pb.add_quad_term(1, 1, 2.0)
  pb.set_q([1.0, 1.0][:])
  pb.add_eq_constraint([(0, 1.0), (1, 1.0)][:], 1.0)
  pb.add_box_bounds(0, Some(0.0), Some(0.7))
  pb.add_box_bounds(1, Some(0.0), Some(0.7))

  let solver = pb.build_solver()
  let collector = @clarabel.TelemetryCollector::new()
  collector.attach(solver)
  solver.solve()
  solver.unset_termination_callback()

  assert_eq(solver.solution.status, @clarabel.SolverStatus::Solved)
  assert_true(collector.count() >= 2)
  let recs = collector.records()
  assert_eq(recs[0].iteration, 0)
  match collector.last() {
    Some(last) => {
      assert_eq(last.iteration, solver.solution.iterations)
      assert_true(last.res_primal <= 1.0e-7)
      assert_true(last.res_dual <= 1.0e-7)
    }
    None => fail("Expected non-empty telemetry records")
  }
  for i in 1..<recs.length() {
    assert_eq(recs[i].iteration, recs[i - 1].iteration + 1)
  }
  assert_true(collector.mu_reduction_ratio() < 1.0e-6)
  let csv = collector.to_csv()
  assert_true(csv.contains("iteration,mu,sigma,step_length"))
  collector.clear()
  assert_eq(collector.count(), 0)

  // Early-stop predicate halts solve at iteration 2 via solve_with_telemetry
  let solver2 = pb.build_solver()
  let trace = solver2.solve_with_telemetry(
    stop_predicate=Some(fn(info) { info.iterations >= 2 }),
  )
  assert_eq(solver2.solution.status, @clarabel.SolverStatus::CallbackTerminated)
  assert_eq(solver2.solution.iterations, 2)
  assert_eq(trace.length(), 3) // iterations 0, 1, 2
}

///|
test "parametric_markowitz_efficient_frontier_sweep" {
  let returns = [0.11, 0.13, 0.06, 0.035, 0.075]
  let risk_factor = [
    [0.14, 0.17, 0.05, -0.02, 0.02],
    [0.10, 0.0, 0.0, 0.0, 0.0],
    [0.0, 0.14, 0.0, 0.0, 0.0],
    [0.0, 0.0, 0.05, 0.0, 0.0],
    [0.0, 0.0, 0.0, 0.03, 0.0],
    [0.0, 0.0, 0.0, 0.0, 0.12],
  ]
  let gammas = [0.05, 0.15, 0.3, 0.5, 0.8, 1.2, 2.0, 4.0]
  let frontier = @clarabel.sweep_markowitz_frontier(
    returns[:],
    risk_factor[:],
    gammas[:],
    max_weight=0.5,
    collect_telemetry=true,
  )
  assert_eq(frontier.length(), gammas.length())

  for i in 0..<frontier.length() {
    let pt = frontier[i]
    assert_eq(pt.status, @clarabel.SolverStatus::Solved)
    assert_true((@clarabel.vec_sum(pt.weights[:]) - 1.0).abs() <= 1.0e-7)
    assert_true(pt.telemetry.length() >= 2)
    // Frontier monotonicity: higher risk aversion => non-increasing volatility and return
    if i > 0 {
      assert_true(pt.volatility <= frontier[i - 1].volatility + 1.0e-6)
      assert_true(
        pt.expected_return <= frontier[i - 1].expected_return + 1.0e-6,
      )
    }
  }
  assert_true(
    frontier[frontier.length() - 1].volatility < frontier[0].volatility,
  )

  // Cross-check midpoint (gamma = 0.8) against independent cold-start solve
  let cold = @clarabel.solve_markowitz_portfolio(
    returns[:],
    risk_factor[:],
    risk_aversion=0.8,
    max_weight=0.5,
  )
  assert_true(
    (frontier[4].expected_return - cold.expected_return).abs() <= 1.0e-6,
  )
  assert_true((frontier[4].volatility - cold.volatility).abs() <= 1.0e-6)
  assert_true(
    @clarabel.vec_dist(frontier[4].weights[:], cold.weights[:]) <= 1.0e-5,
  )
}

///|
test "parametric_mpc_receding_horizon_and_p_regularization_sweep" {
  // 1. Receding-horizon scalar MPC over horizon H = 5:
  //    Variables: [x_0..x_5, u_0..u_4] (11 vars)
  //    Dynamics: x_{k+1} - 0.9 x_k - 0.5 u_k = 0  (k=0..4), x_0 = x_init
  //    Bounds:   -1.0 <= u_k <= 1.0
  //    Cost:     sum_{k=0}^5 (x_k - r)^2 + 0.2 * sum_{k=0}^4 u_k^2
  let h = 5
  let nvars = h + 1 + h
  let pb = @clarabel.ProblemBuilder::new(nvars)
  for k in 0..<=h {
    pb.add_quad_term(k, k, 2.0)
  }
  for k in 0..<h {
    pb.add_quad_term(h + 1 + k, h + 1 + k, 0.4)
  }
  // Row 0: x_0 == x_init (placeholder 0.0, updated each MPC step)
  pb.add_eq_constraint([(0, 1.0)][:], 0.0)
  // Rows 1..5: dynamics x_{k+1} - 0.9 x_k - 0.5 u_k == 0
  for k in 0..<h {
    pb.add_eq_constraint([(k + 1, 1.0), (k, -0.9), (h + 1 + k, -0.5)][:], 0.0)
  }
  // Control box bounds |u_k| <= 1.0
  for k in 0..<h {
    pb.add_box_bounds(h + 1 + k, Some(-1.0), Some(1.0))
  }

  let (p, q, a, b, cones) = pb.build()
  let mpc = @clarabel.ParametricSolver::new(p, q[:], a, b[:], cones[:])
  assert_true(mpc.solver().is_data_update_allowed())

  let updates : Array[@clarabel.ParametricUpdate] = []
  let init_states : Array[Double] = []
  let ref_targets : Array[Double] = []
  for step in 0..<10 {
    let x0 = -2.0 + 0.45 * step.to_double()
    let target = 0.5 * @math.sin(0.6 * step.to_double())
    init_states.push(x0)
    ref_targets.push(target)
    let q_step = Array::make(nvars, 0.0)
    for k in 0..<=h {
      q_step[k] = -2.0 * target
    }
    updates.push({
      label: "step=" + step.to_string(),
      param_value: step.to_double(),
      p: NoOp,
      q: Full(q_step),
      a: NoOp,
      b: Partial([0], [x0]),
    })
  }
  let report = mpc.solve_batch(updates[:])
  assert_eq(report.solved_count, 10)
  assert_eq(report.failed_count, 0)
  assert_eq(report.results.length(), 10)
  assert_true(report.total_iterations > 0)

  // Verify last MPC step matches a fresh cold-start solver
  let last_idx = 9
  let q_ref = Array::make(nvars, 0.0)
  for k in 0..<=h {
    q_ref[k] = -2.0 * ref_targets[last_idx]
  }
  let b_ref = b.copy()
  b_ref[0] = init_states[last_idx]
  let cold = @clarabel.DefaultSolver::new(
    p,
    q_ref[:],
    a,
    b_ref[:],
    cones[:],
    @clarabel.DefaultSettings::default(),
  )
  cold.solve()
  assert_true(
    @clarabel.vec_dist(report.results[last_idx].x[:], cold.solution.x[:]) <=
    1.0e-7,
  )

  // 2. Parametric P matrix sweep: min 0.5 * lambda * x^2 - 2 * x s.t. 0 <= x <= 1
  //    Analytical solution: x*(lambda) = min(1.0, 2.0 / lambda)
  let pb2 = @clarabel.ProblemBuilder::new(1)
  pb2.add_quad_term(0, 0, 1.0)
  pb2.set_linear_term(0, -2.0)
  pb2.add_box_bounds(0, Some(0.0), Some(1.0))
  let (p2, q2, a2, b2, c2) = pb2.build()
  let ps = @clarabel.ParametricSolver::new(p2, q2[:], a2, b2[:], c2[:])
  let lambdas = [0.5, 2.0, 4.0, 10.0, 40.0]
  let p_updates = lambdas.map(fn(lam) {
    @clarabel.ParametricUpdate::for_p_vec(lam, [lam])
  })
  let p_rep = ps.solve_batch(p_updates[:])
  assert_eq(p_rep.solved_count, 5)
  for i in 0..<lambdas.length() {
    let lam = lambdas[i]
    let expected = @cmp.minimum(1.0, 2.0 / lam)
    let expected_obj = 0.5 * lam * expected * expected - 2.0 * expected
    assert_true((p_rep.results[i].obj_val - expected_obj).abs() <= 1.0e-7)
    assert_true((p_rep.results[i].x[0] - expected).abs() <= 1.0e-4)
  }
}

///|
test "parametric_qb_a_p_partial_inplace_streaming_and_sdp_guard" {
  // 1. Exercise for_qb, for_qb_partial, for_p_partial, for_a_vec, for_a_partial,
  //    solve_one_inplace, and update_settings cache invalidation on a 2D box QP.
  let pb = @clarabel.ProblemBuilder::new(2)
  pb.add_quad_term(0, 0, 2.0)
  pb.add_quad_term(1, 1, 2.0)
  pb.set_q([-2.0, -4.0][:])
  pb.add_le_constraint([(0, 1.0), (1, 1.0)][:], 3.0)
  pb.add_box_bounds(0, Some(0.0), Some(2.0))
  pb.add_box_bounds(1, Some(0.0), Some(2.0))
  let (p, q, a, b, cones) = pb.build()
  let ps = @clarabel.ParametricSolver::new(p, q[:], a, b[:], cones[:])

  // Streaming solve_one_inplace with for_qb
  let st1 = ps.solve_one_inplace(
    @clarabel.ParametricUpdate::for_qb(1.0, [-1.0, -1.0], b.copy(), label="qb"),
  )
  assert_eq(st1, @clarabel.SolverStatus::Solved)
  assert_true((ps.solver().solution.x[0] - 0.5).abs() < 1.0e-5)
  assert_true((ps.solver().solution.x[1] - 0.5).abs() < 1.0e-5)

  // for_qb_partial: move optimum to (1.5, 1.5) via q = [-3.0, -3.0] and cap = 2.0 -> (1.0, 1.0)
  let st2 = ps.solve_one_inplace(
    @clarabel.ParametricUpdate::for_qb_partial(
      2.0,
      [0, 1],
      [-3.0, -3.0],
      [0],
      [2.0],
      label="qbp",
    ),
  )
  assert_eq(st2, @clarabel.SolverStatus::Solved)
  assert_true(
    (ps.solver().solution.x[0] + ps.solver().solution.x[1] - 2.0).abs() < 1.0e-5,
  )

  // for_p_partial: double P[0,0] = 4.0 (invalidates identity KKT cache cleanly)
  let st3 = ps.solve_one_inplace(
    @clarabel.ParametricUpdate::for_p_partial(3.0, [0], [4.0], label="pp"),
  )
  assert_eq(st3, @clarabel.SolverStatus::Solved)

  // for_a_partial & for_a_vec: tighten A constraint coefficient cleanly
  let a_vals = a.nzval.copy()
  let st4 = ps.solve_one_inplace(
    @clarabel.ParametricUpdate::for_a_partial(4.0, [0], [2.0], label="ap"),
  )
  assert_eq(st4, @clarabel.SolverStatus::Solved)
  let st5 = ps.solve_one_inplace(
    @clarabel.ParametricUpdate::for_a_vec(5.0, a_vals, label="av"),
  )
  assert_eq(st5, @clarabel.SolverStatus::Solved)

  // Updating settings must invalidate cached identity KKT factor cleanly
  let new_st = ps.solver().settings().copy()
  new_st.static_regularization_constant = 1.0e-7
  ps.solver().update_settings(new_st)
  let st6 = ps.solve_one_inplace(
    @clarabel.ParametricUpdate::for_q(6.0, [-1.0, -1.0]),
  )
  assert_eq(st6, @clarabel.SolverStatus::Solved)

  // 2. ParametricSolver on a sparse SDP safely disables chordal decomposition so hot updates work
  let svec = 15
  let p_sdp = @clarabel.CscMatrix::zeros(5, 5)
  let q_sdp = Array::make(5, 1.0)
  let b_sdp = Array::make(svec, 0.0)
  for i in 0..<5 {
    b_sdp[i * (i + 1) / 2 + i] = -0.5
  }
  let cb = @clarabel.CscBuilder::new(svec, 5)
  for i in 0..<5 {
    cb.push(i * (i + 1) / 2 + i, i, -1.0)
  }
  let a_sdp = cb.build()
  let ps_sdp = @clarabel.ParametricSolver::new(
    p_sdp,
    q_sdp[:],
    a_sdp,
    b_sdp[:],
    [@clarabel.PSDTriangleConeT(5)][:],
  )
  assert_true(ps_sdp.solver().is_data_update_allowed())
  assert_false(ps_sdp.solver().chordal_summary().is_decomposed)
  let st_sdp = ps_sdp.solve_one_inplace(
    @clarabel.ParametricUpdate::for_q(1.0, [1.0, 2.0, 1.0, 2.0, 1.0]),
  )
  assert_eq(st_sdp, @clarabel.SolverStatus::Solved)
  assert_true((ps_sdp.solver().solution.obj_val - 3.5).abs() < 1.0e-5)
}

///|
test "parametric_1000_step_changing_qb_stability_vs_fresh_solve" {
  // 1,000 consecutive changing-(q, b) solves on a 4-variable constrained QP with
  // equality + box + SOC coupling, cross-checked every 50 steps against fresh cold solves
  // to prove zero state contamination and strict componentwise certification across long horizons.
  let pb = @clarabel.ProblemBuilder::new(5)
  pb.add_quad_term(0, 0, 2.0)
  pb.add_quad_term(1, 1, 3.0)
  pb.add_quad_term(2, 2, 1.5)
  pb.add_quad_term(3, 3, 2.5)
  pb.add_quad_term(1, 0, 0.4)
  pb.add_quad_term(3, 2, -0.3)
  pb.set_q([-1.0, -0.5, 0.2, -0.8, 0.5][:])
  pb.add_eq_constraint([(0, 1.0), (1, 1.0), (2, 1.0), (3, 1.0)][:], 1.0)
  for i in 0..<4 {
    pb.add_box_bounds(i, Some(-1.0), Some(1.5))
  }
  pb.add_cone_block(
    [[(4, -1.0)], [(0, -1.0)], [(1, -1.0)]][:],
    [0.0, 0.0, 0.0][:],
    @clarabel.SecondOrderConeT(3),
  )
  let (p, q0, a, b0, cones) = pb.build()
  let ps = @clarabel.ParametricSolver::new(p, q0[:], a, b0[:], cones[:])
  let mut max_obj_drift = 0.0
  for step in 0..<1000 {
    let t = step.to_double() * 0.037
    let q_cur = [
      -1.0 + 0.8 * @math.sin(t),
      -0.5 + 0.7 * @math.cos(1.3 * t),
      0.2 + 0.6 * @math.sin(0.7 * t),
      -0.8 + 0.5 * @math.cos(0.9 * t),
      0.35 + 0.25 * @math.sin(0.5 * t),
    ]
    let b_cur = b0.copy()
    b_cur[0] = 0.8 + 0.6 * @math.sin(0.41 * t) // changing equality RHS
    let st = ps.solve_one_inplace(
      @clarabel.ParametricUpdate::for_qb(t, q_cur, b_cur),
    )
    assert_eq(st, @clarabel.SolverStatus::Solved)
    if step % 50 == 0 || step == 999 {
      let sol_p = ps.solver().solution
      let cert_p = @clarabel.verify_solution(
        p,
        q_cur[:],
        a,
        b_cur[:],
        cones[:],
        sol_p,
      )
      assert_true(cert_p.is_strict_certified)
      // Cross-check against fresh cold DefaultSolver::new
      let fresh = @clarabel.DefaultSolver::new(
        p,
        q_cur[:],
        a,
        b_cur[:],
        cones[:],
        @clarabel.DefaultSettings::default(),
      )
      fresh.solve()
      assert_eq(fresh.solution.status, @clarabel.SolverStatus::Solved)
      let drift = (sol_p.obj_val - fresh.solution.obj_val).abs()
      if drift > max_obj_drift {
        max_obj_drift = drift
      }
      assert_true(drift <= 1.0e-6)
    }
  }
  assert_true(max_obj_drift <= 1.0e-6)
}
