///|
/// Lightweight white-box smoke test exercising every problem generator in
/// `cmd/industrial_bench` across all 4 targets (wasm, wasm-gc, js, native)
/// so the 64-problem industrial suite builders stay verified and regression-free.

///|
test "industrial_bench_builders_smoke_all_6_families" {
  let k4_edges : Array[(Int32, Int32, Double)] = [
    (0, 1, 1.0),
    (0, 2, 1.0),
    (0, 3, 1.0),
    (1, 2, 1.0),
    (1, 3, 1.0),
    (2, 3, 1.0),
  ]
  let small_cases : Array[(String, BenchProblem)] = [
    ("lp_chain", make_lp_chain(20, 1)),
    ("lp_transport", make_lp_transport(3, 3)),
    ("lp_inv", make_lp_multi_period_inv(4)),
    ("lp_blend", make_lp_blending(60)),
    ("lp_mps", make_mps_prodmix()),
    ("qp_canon", make_qp_canonical()),
    ("qp_box", make_qp_box(6)),
    ("qp_tridiag", make_qp_tridiag(20, 2)),
    ("qp_lap2d", make_qp_laplacian2d(4)),
    ("qp_lasso", make_qp_lasso(12, 6)),
    ("qp_huber", make_qp_huber(3, 11)),
    ("qp_svm", make_qp_svm(3, 6)),
    ("qp_qps", make_qps_quadobj()),
    ("socp_10d", make_socp_10d()),
    ("socp_grp", make_socp_multi_group(1)),
    ("socp_rob", make_socp_robust_lp(2)),
    ("socp_meb", make_socp_meb(4, 3)),
    ("socp_bp", make_socp_basis_pursuit(14, 6)),
    ("mpc_lqr", make_mpc_lqr(3)),
    ("exp_maxent", make_exp_maxent(3)),
    ("exp_logreg", make_exp_logreg(4)),
    ("pow_pnorm", make_pow_pnorm(3)),
    ("genpow_4d", make_genpow_4d(2)),
    ("genpow_6d", make_genpow_6d_dim2_3(2)),
    ("sdp_k4", make_sdp_maxcut(4, k4_edges)),
    ("sdp_c5", make_sdpa_c5()),
    ("illcond", make_illcond_qp(6, 4.0)),
    ("rankdef7", make_stress_rank_def_7cone()),
  ]
  for pair in small_cases {
    let (name, prob) = pair
    let s = @clarabel.DefaultSolver::new(
      prob.p,
      prob.q[:],
      prob.a,
      prob.b[:],
      prob.cones[:],
      @clarabel.DefaultSettings::default(),
    ) catch {
      e => abort("solver init failed on " + name + ": " + e.to_string())
    }
    s.solve()
    if s.solution.status != @clarabel.SolverStatus::Solved {
      abort(
        "unexpected status on " + name + ": " + s.solution.status.to_string(),
      )
    }
  }

  // Exercise run_one helper on both Solved and PrimalInfeasible (Farkas) cases
  let (ok1, cert1) = run_one(1, "smoke_qp", "B:QP", make_qp_canonical())
  assert_true(ok1)
  assert_true(cert1)
  let (ok2, cert2) = run_one(
    2,
    "smoke_infeas_lp",
    "F:Stress",
    make_stress_near_infeas(),
  )
  assert_true(ok2)
  assert_true(cert2)
  let (ok3, cert3) = run_one(
    3,
    "smoke_infeas_genpow",
    "F:Stress",
    make_stress_infeas_genpow(),
  )
  assert_true(ok3)
  assert_true(cert3)
  let (ok4, cert4) = run_one(
    4,
    "smoke_dual_infeas_lp",
    "F:Stress",
    make_stress_dual_infeas_lp(),
  )
  assert_true(ok4)
  assert_true(cert4)
  let (ok5, cert5) = run_one(
    5,
    "smoke_dual_infeas_qp",
    "F:Stress",
    make_stress_dual_infeas_qp(),
  )
  assert_true(ok5)
  assert_true(cert5)
  assert_eq(pad_right("abcdef", 3), "abcdef")
  assert_eq(pad_left("abcdef", 3), "abcdef")
}
