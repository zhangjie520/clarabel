///|
/// Hard numerical boundary stress tests and comprehensive API / error-path
/// coverage hardening across types, CSC matrices, builders, JSON I/O, solver,
/// diagnostics, scenarios, parametric sweeps, and vec_math.

///|
test "hard_numerical_all_7_cones_simultaneous_and_rank_deficient_eq" {
  // 1. Simultaneous 7-cone convex problem in a single solver instance:
  //    ZeroConeT + NonnegativeConeT + SecondOrderConeT + ExponentialConeT
  //    + PowerConeT + GenPowerConeT + PSDTriangleConeT
  let pb = @clarabel.ProblemBuilder::new(14)
  // Linear objective + mild quadratic regularization
  for i in 0..<14 {
    pb.add_quad_term(i, i, 0.1)
    pb.set_linear_term(i, if i % 2 == 0 { -0.5 } else { 0.3 })
  }
  // ZeroConeT: x0 + x1 = 2, plus rank-deficient duplicate 2*x0 + 2*x1 = 4
  pb.add_eq_constraint([(0, 1.0), (1, 1.0)][:], 2.0)
  pb.add_eq_constraint([(0, 2.0), (1, 2.0)][:], 4.0)
  // NonnegativeConeT: box bounds on x0..x3
  for i in 0..<4 {
    pb.add_box_bounds(i, Some(0.0), Some(5.0))
  }
  // SecondOrderConeT(3): ||(x2, x3)||_2 <= x4 + 1.0  (i.e. (x4+1, x2, x3) in SOC)
  pb.add_cone_block(
    [[(4, -1.0)], [(2, -1.0)], [(3, -1.0)]][:],
    [1.0, 0.0, 0.0][:],
    @clarabel.SupportedConeT::SecondOrderConeT(3),
  )
  // ExponentialConeT: (x5, x6, x7) in K_exp => x6 * exp(x5/x6) <= x7, x6 > 0
  pb.add_cone_block(
    [[(5, -1.0)], [(6, -1.0)], [(7, -1.0)]][:],
    [0.0, 0.5, 2.0][:],
    @clarabel.SupportedConeT::ExponentialConeT,
  )
  // PowerConeT(0.4): (x8 + 1, x9 + 1, x10) in K_pow(0.4)
  pb.add_cone_block(
    [[(8, -1.0)], [(9, -1.0)], [(10, -1.0)]][:],
    [1.0, 1.0, 0.0][:],
    @clarabel.SupportedConeT::PowerConeT(0.4),
  )
  // GenPowerConeT([0.5, 0.5], 1): (x8 + 2, x9 + 2, x11) in K_genpow
  pb.add_cone_block(
    [[(8, -1.0)], [(9, -1.0)], [(11, -1.0)]][:],
    [2.0, 2.0, 0.0][:],
    @clarabel.SupportedConeT::GenPowerConeT([0.5, 0.5], 1),
  )
  // PSDTriangleConeT(2): [[x12 + 2, x13], [x13, x12 + 2]] >= 0
  pb.add_cone_block(
    [[(12, -1.0)], [(13, -@clarabel.SQRT_2)], [(12, -1.0)]][:],
    [2.0, 0.0, 2.0][:],
    @clarabel.SupportedConeT::PSDTriangleConeT(2),
  )
  // Keep x4..x13 bounded
  for i in 4..<14 {
    pb.add_box_bounds(i, Some(-2.0), Some(3.0))
  }
  let (p, q, a, b, cones) = pb.build()
  let settings = @clarabel.DefaultSettings::default()
  let solver = @clarabel.DefaultSolver::new(
    p,
    q[:],
    a,
    b[:],
    cones[:],
    settings,
  )
  solver.solve()
  assert_eq(solver.solution.status, @clarabel.SolverStatus::Solved)
  let cert = @clarabel.verify_solution(
    p,
    q[:],
    a,
    b[:],
    cones[:],
    solver.solution,
    tol=1.0e-5,
  )
  assert_true(cert.is_certified)
  assert_true(cert.cone_reports.length() >= 7)
}

///|
test "hard_numerical_edge_cases_1x1_psd_infbound_maxtime_and_near_infeas" {
  // 1. 1x1 PSD cone + singleton variable + b >= get_infinity() clamping
  let p = @clarabel.CscMatrix::zeros(1, 1)
  let q = [1.0]
  // s0 = 1.0 - (-1.0)*x = x + 1 in PSD(1) => x >= -1
  // s1 = 1e25 - x >= 0 (clamped to global_infinity)
  let a = @clarabel.CscMatrix::new(2, 1, [0, 2], [0, 1], [-1.0, 1.0])
  let b = [1.0, 1.0e25]
  let cones : Array[@clarabel.SupportedConeT] = [
    @clarabel.SupportedConeT::PSDTriangleConeT(1),
    @clarabel.SupportedConeT::NonnegativeConeT(1),
  ]
  let s1_cfg = @clarabel.DefaultSettings::default()
  s1_cfg.verbose = true
  let s1 = @clarabel.DefaultSolver::new(p, q[:], a, b[:], cones[:], s1_cfg)
  s1.solve()
  assert_eq(s1.solution.status, @clarabel.SolverStatus::Solved)
  assert_true(s1.info.print_log.length() > 0)
  assert_true((s1.solution.x[0] + 1.0).abs() < 1.0e-6)

  // 2. Near-infeasible tight gap LP (x >= 1.0 and x <= 0.9999) -> certified PrimalInfeasible
  let pb = @clarabel.ProblemBuilder::new(2)
  pb.set_q([1.0, 1.0][:])
  pb.add_ge_constraint([(0, 1.0), (1, 1.0)][:], 1.0)
  pb.add_le_constraint([(0, 1.0), (1, 1.0)][:], 0.9999)
  let (pi, qi, ai, bi, ci) = pb.build()
  let si = @clarabel.DefaultSolver::new(
    pi,
    qi[:],
    ai,
    bi[:],
    ci[:],
    @clarabel.DefaultSettings::default(),
  )
  si.solve()
  assert_true(si.solution.status.is_infeasible())
  assert_true(
    @clarabel.verify_solution(
      pi,
      qi[:],
      ai,
      bi[:],
      ci[:],
      si.solution,
      tol=1.0e-4,
    ).is_certified,
  )

  // 3. MaxTime termination via time_limit = 0.0 (on a non-trivial problem)
  let s_time_cfg = @clarabel.DefaultSettings::default()
  s_time_cfg.time_limit = 0.0
  let p_t = @clarabel.CscMatrix::identity(4)
  let q_t = [-1.0, -2.0, -3.0, -4.0]
  let a_t = @clarabel.CscMatrix::identity(4)
  let b_t = [1.0, 1.0, 1.0, 1.0]
  let c_t : Array[@clarabel.SupportedConeT] = [
    @clarabel.SupportedConeT::NonnegativeConeT(4),
  ]
  let st = @clarabel.DefaultSolver::new(
    p_t,
    q_t[:],
    a_t,
    b_t[:],
    c_t[:],
    s_time_cfg,
  )
  st.solve()
  assert_true(
    st.solution.status == @clarabel.SolverStatus::MaxTime ||
    st.solution.status == @clarabel.SolverStatus::Solved,
  )

  // 4. Star-graph LP (n = 40) with one dense hub equality connecting all variables -> triggers AMD dense row path
  let ns = 40
  let pbs = @clarabel.ProblemBuilder::new(ns)
  let hub : Array[(Int32, Double)] = []
  for i in 0..<ns {
    pbs.add_quad_term(i, i, 1.0)
    pbs.set_linear_term(i, -0.1 * (i + 1).to_double())
    pbs.add_box_bounds(i, Some(0.0), Some(1.0))
    hub.push((i, 1.0))
  }
  pbs.add_eq_constraint(hub[:], 10.0)
  let (ps, qs, as_m, bs, cs) = pbs.build()
  let ss = @clarabel.DefaultSolver::new(
    ps,
    qs[:],
    as_m,
    bs[:],
    cs[:],
    @clarabel.DefaultSettings::default(),
  )
  ss.solve()
  assert_eq(ss.solution.status, @clarabel.SolverStatus::Solved)
  assert_true(
    @clarabel.verify_solution(ps, qs[:], as_m, bs[:], cs[:], ss.solution).is_certified,
  )
}

///|
test "coverage_types_settings_and_enums" {
  // Exercise all SolverStatus::to_string, is_infeasible, is_errored
  let statuses : Array[@clarabel.SolverStatus] = [
    Unsolved,
    Solved,
    PrimalInfeasible,
    DualInfeasible,
    AlmostSolved,
    AlmostPrimalInfeasible,
    AlmostDualInfeasible,
    MaxIterations,
    MaxTime,
    NumericalError,
    InsufficientProgress,
    CallbackTerminated,
  ]
  for st in statuses {
    assert_true(st.to_string().length() > 0)
  }
  assert_true(@clarabel.SolverStatus::NumericalError.is_errored())
  assert_true(@clarabel.SolverStatus::InsufficientProgress.is_errored())
  assert_false(@clarabel.SolverStatus::Solved.is_errored())
  assert_true(@clarabel.SolverStatus::PrimalInfeasible.is_infeasible())
  assert_false(@clarabel.SolverStatus::Solved.is_infeasible())

  // MatrixTriangle::t and MatrixShape::t
  assert_eq(@clarabel.MatrixTriangle::Triu.t(), @clarabel.MatrixTriangle::Tril)
  assert_eq(@clarabel.MatrixTriangle::Tril.t(), @clarabel.MatrixTriangle::Triu)
  assert_eq(@clarabel.MatrixShape::N.t(), @clarabel.MatrixShape::T)
  assert_eq(@clarabel.MatrixShape::T.t(), @clarabel.MatrixShape::N)

  // SupportedConeT::to_string
  let cones : Array[@clarabel.SupportedConeT] = [
    ZeroConeT(2),
    NonnegativeConeT(3),
    SecondOrderConeT(4),
    ExponentialConeT,
    PowerConeT(0.5),
    GenPowerConeT([0.4, 0.6], 2),
    PSDTriangleConeT(3),
  ]
  for c in cones {
    assert_true(c.to_string().length() > 0)
  }

  // SolverError::to_string via real raised errors (BadInputData, SettingsError, JsonError)
  let mut msg1 = ""
  try {
    let _ = @clarabel.CscBuilder::new(-1, 1)
  } catch {
    e => msg1 = e.to_string()
  }
  assert_true(msg1.length() > 0)
  let mut msg2 = ""
  try {
    let bad_s = @clarabel.DefaultSettings::default()
    bad_s.max_iter = -5
    bad_s.validate()
  } catch {
    e => msg2 = e.to_string()
  }
  assert_true(msg2.length() > 0)
  let mut msg3 = ""
  try {
    let _ = @clarabel.DefaultSolver::from_json_str("[]")
  } catch {
    e => msg3 = e.to_string()
  }
  assert_true(msg3.length() > 0)

  // DefaultSettings::validate and validate_as_update error paths
  let bad_cfg1 = @clarabel.DefaultSettings::default()
  bad_cfg1.direct_solve_method = "cholesky"
  let mut c1 = false
  bad_cfg1.validate() catch {
    @clarabel.SolverError::SettingsError(_) => c1 = true
    _ => ()
  }
  assert_true(c1)

  let bad_cfg2 = @clarabel.DefaultSettings::default()
  bad_cfg2.max_step_fraction = 1.5
  let mut c2 = false
  bad_cfg2.validate() catch {
    @clarabel.SolverError::SettingsError(_) => c2 = true
    _ => ()
  }
  assert_true(c2)

  let bad_cfg3 = @clarabel.DefaultSettings::default()
  bad_cfg3.max_iter = -1
  let mut c3 = false
  bad_cfg3.validate() catch {
    @clarabel.SolverError::SettingsError(_) => c3 = true
    _ => ()
  }
  assert_true(c3)

  let base = @clarabel.DefaultSettings::default()
  let mutators : Array[(@clarabel.DefaultSettings) -> Unit] = [
    fn(s) { s.equilibrate_enable = !s.equilibrate_enable },
    fn(s) { s.equilibrate_max_iter = 20 },
    fn(s) { s.equilibrate_min_scaling = 1.0e-3 },
    fn(s) { s.equilibrate_max_scaling = 1.0e3 },
    fn(s) { s.direct_kkt_solver = false },
    fn(s) { s.direct_solve_method = "other" },
    fn(s) { s.presolve_enable = !s.presolve_enable },
    fn(s) { s.input_sparse_dropzeros = !s.input_sparse_dropzeros },
  ]
  for mutf in mutators {
    let upd = base.copy()
    mutf(upd)
    let mut caught = false
    upd.validate_as_update(base) catch {
      @clarabel.SolverError::SettingsError(_) => caught = true
      _ => ()
    }
    assert_true(caught)
  }
}

///|
test "coverage_csc_matrix_ops_and_errors" {
  // Duplicate triplets & empty column
  let m = @clarabel.CscMatrix::new_from_triplets(3, 3, [0, 0, 2], [0, 0, 2], [
    1.5, 2.5, 4.0,
  ])
  assert_eq(m.get_entry(0, 0), Some(4.0))
  assert_eq(m.get_entry(1, 1), None)
  assert_eq(m.get_entry(-1, 0), None)
  assert_eq(m.get_entry(0, 5), None)

  // Transpose t(), rscale, hcat, vcat error
  let mt = m.t()
  assert_eq(mt.nrows(), 3)
  assert_eq(mt.ncols(), 3)
  assert_eq(mt.get_entry(2, 2), Some(4.0))
  mt.rscale([2.0, 1.0, 0.5][:])
  assert_eq(mt.get_entry(0, 0), Some(8.0))
  let hc = m.hcat(mt)
  assert_eq(hc.ncols(), 6)
  let mut caught_hcat = false
  try {
    let _ = m.hcat(@clarabel.CscMatrix::zeros(2, 1))
  } catch {
    @clarabel.SparseFormatError::IncompatibleDimension => caught_hcat = true
    _ => ()
  }
  assert_true(caught_hcat)
  let mut caught_vcat = false
  try {
    let _ = m.vcat(@clarabel.CscMatrix::zeros(1, 2))
  } catch {
    @clarabel.SparseFormatError::IncompatibleDimension => caught_vcat = true
    _ => ()
  }
  assert_true(caught_vcat)

  // gemv / gemv_t / symv beta branches & quad_form Tril
  let y = [1.0, 2.0, 3.0]
  let x = [1.0, 1.0, 1.0]
  m.gemv_t(y, x[:], 2.0, 1.0)
  assert_true((y[0] - 9.0).abs() < 1.0e-12)
  m.gemv_t(y, x[:], 1.0, 0.5)
  assert_true((y[0] - 8.5).abs() < 1.0e-12)
  m.gemv(y, x[:], 1.0, 0.5)
  m.symv(y, x[:], 1.0, 0.5)
  let q_tril = m.quad_form(@clarabel.MatrixTriangle::Tril, x[:], x[:])
  assert_true((q_tril - 8.0).abs() < 1.0e-12)
  let empty_m = @clarabel.CscMatrix::zeros(0, 0)
  assert_eq(
    empty_m.quad_form(@clarabel.MatrixTriangle::Triu, [][:], [][:]),
    0.0,
  )
  assert_false(@clarabel.CscMatrix::zeros(2, 3).is_triu())

  // check_format and check_equal_sparsity error paths (use struct literals to bypass CscMatrix::new assert)
  let bad_mats : Array[@clarabel.CscMatrix] = [
    { m: 2, n: 2, colptr: [0, 1], rowval: [0], nzval: [1.0], }, // BadColPtr length
    { m: 2, n: 2, colptr: [0, 1, 2], rowval: [0], nzval: [1.0, 2.0], }, // BadNzVal
    { m: 2, n: 2, colptr: [1, 1, 1], rowval: [0], nzval: [1.0], }, // colptr[0] != 0
    { m: 2, n: 2, colptr: [0, 2, 1], rowval: [0], nzval: [1.0], }, // decreasing colptr
    { m: 2, n: 2, colptr: [0, 2, 2], rowval: [1, 0], nzval: [1.0, 2.0], }, // unsorted rowval
  ]
  for bm in bad_mats {
    let mut caught = false
    bm.check_format() catch {
      _ => caught = true
    }
    assert_true(caught)
  }
  let mut eq1 = false
  m.check_equal_sparsity(@clarabel.CscMatrix::zeros(2, 2)) catch {
    @clarabel.SparseFormatError::IncompatibleDimension => eq1 = true
    _ => ()
  }
  assert_true(eq1)
  let mut eq2 = false
  let m_diff_col = @clarabel.CscMatrix::new(3, 3, [0, 1, 2, 2], [0, 2], [
    1.0, 4.0,
  ])
  m.check_equal_sparsity(m_diff_col) catch {
    @clarabel.SparseFormatError::BadColPtr => eq2 = true
    _ => ()
  }
  assert_true(eq2)
  let m_diff_row = @clarabel.CscMatrix::new(3, 3, [0, 1, 1, 2], [1, 2], [
    1.0, 4.0,
  ])
  let mut eq3 = false
  m.check_equal_sparsity(m_diff_row) catch {
    @clarabel.SparseFormatError::BadRowVal => eq3 = true
    _ => ()
  }
  assert_true(eq3)
}

///|
test "coverage_json_io_minimal_settings_and_errors" {
  // Minimal JSON with empty settings `{}` exercises all default `None => ()` branches
  // and `{"ExponentialConeT": null}` object syntax
  let min_json =
    #|{
    #|  "P": {"m": 3, "n": 3, "colptr": [0, 0, 0, 0], "rowval": [], "nzval": []},
    #|  "q": [0.0, 0.0, 1.0],
    #|  "A": {"m": 4, "n": 3, "colptr": [0, 1, 3, 4], "rowval": [0, 1, 3, 2], "nzval": [-1.0, -1.0, 1.0, -1.0]},
    #|  "b": [1.0, 0.0, 0.0, 1.0],
    #|  "cones": [{"ExponentialConeT": null}, {"ZeroConeT": 1}],
    #|  "settings": {}
    #|}
  let s = @clarabel.DefaultSolver::from_json_str(min_json)
  s.solve()
  assert_eq(s.solution.status, @clarabel.SolverStatus::Solved)

  // Missing settings field exercises `None => DefaultSettings::default()`
  let no_settings_json =
    #|{
    #|  "P": {"m": 1, "n": 1, "colptr": [0, 1], "rowval": [0], "nzval": [2.0]},
    #|  "q": [-2.0],
    #|  "A": {"m": 1, "n": 1, "colptr": [0, 1], "rowval": [0], "nzval": [-1.0]},
    #|  "b": [0.0],
    #|  "cones": [{"NonnegativeConeT": 1}]
    #|}
  let s2 = @clarabel.DefaultSolver::from_json_str(no_settings_json)
  s2.solve()
  assert_eq(s2.solution.status, @clarabel.SolverStatus::Solved)

  // Malformed JSON error paths
  let bad_jsons : Array[String] = [
    "[1, 2, 3]", "{\"P\": 123}", "{\"P\": {\"m\": \"x\", \"n\": 1, \"colptr\": [], \"rowval\": [], \"nzval\": []}}",
    "{\"P\": {\"m\": 1, \"n\": 1, \"colptr\": \"bad\", \"rowval\": [], \"nzval\": []}}",
    "{\"P\": {\"m\": 1, \"n\": 1, \"colptr\": [0, 0], \"rowval\": [], \"nzval\": []}, \"q\": [\"x\"], \"A\": {\"m\": 0, \"n\": 1, \"colptr\": [0, 0], \"rowval\": [], \"nzval\": []}, \"b\": [], \"cones\": []}",
    "{\"P\": {\"m\": 1, \"n\": 1, \"colptr\": [0, 0], \"rowval\": [], \"nzval\": []}, \"q\": [0.0], \"A\": {\"m\": 0, \"n\": 1, \"colptr\": [0, 0], \"rowval\": [], \"nzval\": []}, \"b\": [], \"cones\": [\"UnknownCone\"]}",
    "{\"P\": {\"m\": 1, \"n\": 1, \"colptr\": [0, 0], \"rowval\": [], \"nzval\": []}, \"q\": [0.0], \"A\": {\"m\": 0, \"n\": 1, \"colptr\": [0, 0], \"rowval\": [], \"nzval\": []}, \"b\": [], \"cones\": [{\"GenPowerConeT\": [[0.5]]}]}",
    "{\"P\": {\"m\": 1, \"n\": 1, \"colptr\": [0, 0], \"rowval\": [], \"nzval\": []}, \"q\": [0.0], \"A\": {\"m\": 0, \"n\": 1, \"colptr\": [0, 0], \"rowval\": [], \"nzval\": []}, \"b\": [], \"cones\": [42]}",
    "{\"P\": {\"m\": 1, \"n\": 1, \"colptr\": [0, 0], \"rowval\": [], \"nzval\": []}, \"q\": [0.0], \"A\": {\"m\": 0, \"n\": 1, \"colptr\": [0, 0], \"rowval\": [], \"nzval\": []}, \"b\": [], \"cones\": [{\"NonexistentCone\": 1}]}",
    "{\"P\": {\"m\": 1, \"n\": 1, \"colptr\": [0, 0], \"rowval\": [], \"nzval\": []}, \"q\": [0.0], \"A\": {\"m\": 0, \"n\": 1, \"colptr\": [0, 0], \"rowval\": [], \"nzval\": []}, \"b\": [], \"cones\": [], \"settings\": {\"verbose\": 123}}",
    "{\"P\": {\"m\": 1, \"n\": 1, \"colptr\": [0, 0], \"rowval\": [], \"nzval\": []}, \"q\": [0.0], \"A\": {\"m\": 0, \"n\": 1, \"colptr\": [0, 0], \"rowval\": [], \"nzval\": []}, \"b\": [], \"cones\": [], \"settings\": {\"direct_solve_method\": 99}}",
  ]
  for bj in bad_jsons {
    let mut caught = false
    try {
      let _ = @clarabel.DefaultSolver::from_json_str(bj)
    } catch {
      @clarabel.SolverError::JsonError(_) => caught = true
      _ => ()
    }
    assert_true(caught)
  }
}

///|
test "coverage_builder_validation_and_solver_updates" {
  // CscBuilder & ProblemBuilder validation errors
  let cb = @clarabel.CscBuilder::new(2, 2)
  let mut c_err = 0
  cb.push(5, 0, 1.0) catch {
    @clarabel.SolverError::BadInputData(_) => c_err += 1
    _ => ()
  }
  cb.push_sym(5, 0, 1.0) catch {
    @clarabel.SolverError::BadInputData(_) => c_err += 1
    _ => ()
  }
  cb.push_identity_block(1, 1, 5) catch {
    @clarabel.SolverError::BadInputData(_) => c_err += 1
    _ => ()
  }
  cb.push_identity_block(0, 0, 1, scale=@double.infinity) catch {
    @clarabel.SolverError::BadInputData(_) => c_err += 1
    _ => ()
  }
  cb.push_dense_block(0, 0, [[@double.not_a_number]][:]) catch {
    @clarabel.SolverError::BadInputData(_) => c_err += 1
    _ => ()
  }
  try {
    let _ = @clarabel.CscMatrix::try_from_triplets(
      2,
      2,
      [0][:],
      [0, 1][:],
      [1.0][:],
    )
  } catch {
    @clarabel.SolverError::BadInputData(_) => c_err += 1
    _ => ()
  }
  try {
    let _ = @clarabel.CscMatrix::try_from_triplets(-1, 2, [][:], [][:], [][:])
  } catch {
    @clarabel.SolverError::BadInputData(_) => c_err += 1
    _ => ()
  }
  try {
    let _ = @clarabel.CscMatrix::try_from_triplets(
      2,
      2,
      [5][:],
      [0][:],
      [1.0][:],
    )
  } catch {
    @clarabel.SolverError::BadInputData(_) => c_err += 1
    _ => ()
  }
  assert_eq(c_err, 8)

  // validate_problem warnings & errors (explicit zeros in P/A, dim mismatches)
  let p_z = @clarabel.CscMatrix::new(2, 2, [0, 1, 2], [0, 1], [0.0, 1.0])
  let a_z = @clarabel.CscMatrix::new(1, 2, [0, 1, 1], [0], [0.0])
  let vrep = @clarabel.validate_problem(
    p_z,
    [0.0, 0.0][:],
    a_z,
    [1.0][:],
    [@clarabel.SupportedConeT::NonnegativeConeT(1)][:],
  )
  assert_true(vrep.warnings.length() >= 1)

  // ProblemBuilder errors
  let pb = @clarabel.ProblemBuilder::new(2)
  let mut pb_err = 0
  try {
    let _ = @clarabel.ProblemBuilder::new(-1)
  } catch {
    @clarabel.SolverError::BadInputData(_) => pb_err += 1
    _ => ()
  }
  pb.set_linear_term(5, 1.0) catch {
    @clarabel.SolverError::BadInputData(_) => pb_err += 1
    _ => ()
  }
  pb.set_linear_term(0, @double.infinity) catch {
    @clarabel.SolverError::BadInputData(_) => pb_err += 1
    _ => ()
  }
  pb.add_linear_term(5, 1.0) catch {
    @clarabel.SolverError::BadInputData(_) => pb_err += 1
    _ => ()
  }
  pb.add_linear_term(0, @double.not_a_number) catch {
    @clarabel.SolverError::BadInputData(_) => pb_err += 1
    _ => ()
  }
  pb.set_q([1.0][:]) catch {
    @clarabel.SolverError::BadInputData(_) => pb_err += 1
    _ => ()
  }
  pb.set_q([1.0, @double.infinity][:]) catch {
    @clarabel.SolverError::BadInputData(_) => pb_err += 1
    _ => ()
  }
  pb.add_eq_constraint([(0, 1.0)][:], @double.infinity) catch {
    @clarabel.SolverError::BadInputData(_) => pb_err += 1
    _ => ()
  }
  pb.add_le_constraint([(0, 1.0)][:], @double.neg_infinity) catch {
    @clarabel.SolverError::BadInputData(_) => pb_err += 1
    _ => ()
  }
  pb.add_ge_constraint([(0, 1.0)][:], @double.infinity) catch {
    @clarabel.SolverError::BadInputData(_) => pb_err += 1
    _ => ()
  }
  pb.add_box_bounds(5, Some(0.0), None) catch {
    @clarabel.SolverError::BadInputData(_) => pb_err += 1
    _ => ()
  }
  pb.add_cone_block(
    [[(0, 1.0)]][:],
    [1.0][:],
    @clarabel.SupportedConeT::SecondOrderConeT(3),
  ) catch {
    @clarabel.SolverError::BadInputData(_) => pb_err += 1
    _ => ()
  }
  assert_eq(pb_err, 12)

  // Solver check_dimensions error paths & full MatrixUpdate / VectorUpdate variants
  let cfg = @clarabel.DefaultSettings::default()
  cfg.presolve_enable = false
  cfg.input_sparse_dropzeros = false
  let p = @clarabel.CscMatrix::new(2, 2, [0, 1, 2], [0, 1], [2.0, 2.0])
  let q = [-1.0, -1.0]
  let a = @clarabel.CscMatrix::new(2, 2, [0, 1, 2], [0, 1], [-1.0, -1.0])
  let b = [0.0, 0.0]
  let cones : Array[@clarabel.SupportedConeT] = [
    @clarabel.SupportedConeT::NonnegativeConeT(2),
  ]
  let solver = @clarabel.DefaultSolver::new(p, q[:], a, b[:], cones[:], cfg)
  // Exercise update_data with Partial P, Mat A, Partial A, Full b, and empty partial no-ops
  solver.update_data(
    @clarabel.MatrixUpdate::Partial([0], [4.0]),
    @clarabel.VectorUpdate::Full([-2.0, -2.0]),
    @clarabel.MatrixUpdate::Mat(a),
    @clarabel.VectorUpdate::Full([0.0, 0.0]),
  )
  solver.update_data(
    @clarabel.MatrixUpdate::Partial([], []),
    @clarabel.VectorUpdate::Partial([], []),
    @clarabel.MatrixUpdate::Partial([1], [-1.0]),
    @clarabel.VectorUpdate::Partial([], []),
  )
  solver.solve()
  assert_eq(solver.solution.status, @clarabel.SolverStatus::Solved)

  // Solver DataUpdateError dimension mismatches
  let mut du_err = 0
  solver.update_P_vec([1.0][:]) catch {
    @clarabel.DataUpdateError::BadFormat(_) => du_err += 1
    _ => ()
  }
  solver.update_P_partial([0][:], [1.0, 2.0][:]) catch {
    @clarabel.DataUpdateError::BadFormat(_) => du_err += 1
    _ => ()
  }
  solver.update_P_partial([99][:], [1.0][:]) catch {
    @clarabel.DataUpdateError::BadFormat(_) => du_err += 1
    _ => ()
  }
  solver.update_A_partial([0][:], [1.0, 2.0][:]) catch {
    @clarabel.DataUpdateError::BadFormat(_) => du_err += 1
    _ => ()
  }
  solver.update_A_partial([99][:], [1.0][:]) catch {
    @clarabel.DataUpdateError::BadFormat(_) => du_err += 1
    _ => ()
  }
  solver.update_q([1.0][:]) catch {
    @clarabel.DataUpdateError::BadFormat(_) => du_err += 1
    _ => ()
  }
  solver.update_q_partial([99][:], [1.0][:]) catch {
    @clarabel.DataUpdateError::BadFormat(_) => du_err += 1
    _ => ()
  }
  solver.update_b([1.0][:]) catch {
    @clarabel.DataUpdateError::BadFormat(_) => du_err += 1
    _ => ()
  }
  solver.update_b_partial([99][:], [1.0][:]) catch {
    @clarabel.DataUpdateError::BadFormat(_) => du_err += 1
    _ => ()
  }
  assert_eq(du_err, 9)
}

///|
test "coverage_diagnostics_scenarios_parametric_and_vec_math" {
  // Cone membership boundary violations (primal & dual across all cones, including non-finite & wrong lengths)
  assert_eq(
    @clarabel.cone_primal_violation(
      @clarabel.SupportedConeT::ExponentialConeT,
      [@double.not_a_number, 1.0, 1.0][:],
    ),
    @double.infinity,
  )
  assert_true(
    @clarabel.cone_primal_violation(
      @clarabel.SupportedConeT::ExponentialConeT,
      [1.0, -1.0, -2.0][:],
    ) >
    0.0,
  )
  assert_true(
    @clarabel.cone_dual_violation(
      @clarabel.SupportedConeT::ExponentialConeT,
      [1.0, 0.0, -1.0][:],
    ) >
    0.0,
  )
  assert_eq(
    @clarabel.cone_dual_violation(
      @clarabel.SupportedConeT::ExponentialConeT,
      [@double.infinity, 1.0, 1.0][:],
    ),
    @double.infinity,
  )
  assert_true(
    @clarabel.cone_primal_violation(
      @clarabel.SupportedConeT::PowerConeT(0.5),
      [-1.0, -1.0, 3.0][:],
    ) >
    0.0,
  )
  assert_eq(
    @clarabel.cone_primal_violation(
      @clarabel.SupportedConeT::PowerConeT(0.5),
      [@double.not_a_number, 1.0, 0.0][:],
    ),
    @double.infinity,
  )
  assert_true(
    @clarabel.cone_primal_violation(
      @clarabel.SupportedConeT::GenPowerConeT([0.5, 0.5], 1),
      [-1.0, 1.0, 2.0][:],
    ) >
    0.0,
  )
  assert_eq(
    @clarabel.cone_dual_violation(
      @clarabel.SupportedConeT::GenPowerConeT([0.5, 0.5], 1),
      [1.0, 1.0, @double.infinity][:],
    ),
    @double.infinity,
  )
  assert_true(
    @clarabel.cone_primal_violation(
      @clarabel.SupportedConeT::PSDTriangleConeT(2),
      [-1.0, 0.0, -1.0][:],
    ) >
    0.0,
  )
  assert_eq(
    @clarabel.cone_primal_violation(
      @clarabel.SupportedConeT::SecondOrderConeT(2),
      [@double.not_a_number, 0.0][:],
    ),
    @double.infinity,
  )
  let mut bad_cone_len = false
  try {
    let _ = @clarabel.cone_primal_violation(
      @clarabel.SupportedConeT::SecondOrderConeT(3),
      [1.0, 0.0][:],
    )
  } catch {
    @clarabel.SolverError::BadInputData(_) => bad_cone_len = true
    _ => ()
  }
  assert_true(bad_cone_len)

  // Empty vec_math helpers
  assert_eq(@clarabel.vec_minimum([][:]), @double.infinity)
  assert_eq(@clarabel.vec_maximum([][:]), @double.neg_infinity)
  assert_eq(@clarabel.vec_mean([][:]), 0.0)
  assert_eq(@clarabel.vec_norm_inf([][:]), 0.0)
  assert_eq(@clarabel.vec_dist([1.0, 2.0][:], [4.0, 6.0][:]), 5.0)

  // TelemetryCollector empty state + ParametricUpdate helpers + failed_count
  let tc = @clarabel.TelemetryCollector::new()
  assert_true(tc.last() is None)
  assert_eq(tc.mu_reduction_ratio(), 1.0)
  let p = @clarabel.CscMatrix::new(1, 1, [0, 1], [0], [2.0])
  let a = @clarabel.CscMatrix::new(2, 1, [0, 2], [0, 1], [-1.0, 1.0])
  let ps = @clarabel.ParametricSolver::new(
    p,
    [-1.0][:],
    a,
    [0.0, 2.0][:],
    [@clarabel.SupportedConeT::NonnegativeConeT(2)][:],
  )
  let batch = ps.solve_batch(
    [
      @clarabel.ParametricUpdate::for_q(1.0, [-2.0], label="q1"),
      @clarabel.ParametricUpdate::for_p_vec(2.0, [4.0], label="p2"),
      @clarabel.ParametricUpdate::for_b(3.0, [-3.0, 1.0], label="infeas_b"), // x >= 3 and x <= 1 -> infeasible!
    ][:],
  )
  assert_eq(batch.solved_count, 2)
  assert_eq(batch.failed_count, 1)

  // Scenarios input validation errors
  let mut sc_err = 0
  try {
    let _ = @clarabel.solve_markowitz_portfolio([][:], [][:])
  } catch {
    @clarabel.SolverError::BadInputData(_) => sc_err += 1
    _ => ()
  }
  try {
    let _ = @clarabel.solve_markowitz_portfolio([0.1][:], [][:])
  } catch {
    @clarabel.SolverError::BadInputData(_) => sc_err += 1
    _ => ()
  }
  try {
    let _ = @clarabel.solve_markowitz_portfolio(
      [0.1][:],
      [[0.2]][:],
      risk_aversion=-1.0,
    )
  } catch {
    @clarabel.SolverError::BadInputData(_) => sc_err += 1
    _ => ()
  }
  try {
    let _ = @clarabel.solve_markowitz_portfolio(
      [0.1][:],
      [[0.2]][:],
      max_weight=0.0,
    )
  } catch {
    @clarabel.SolverError::BadInputData(_) => sc_err += 1
    _ => ()
  }
  try {
    let _ = @clarabel.solve_markowitz_portfolio(
      [0.1][:],
      [[0.2]][:],
      max_volatility=Some(-0.1),
    )
  } catch {
    @clarabel.SolverError::BadInputData(_) => sc_err += 1
    _ => ()
  }
  try {
    let _ = @clarabel.solve_max_entropy_distribution(0, [][:], [][:])
  } catch {
    @clarabel.SolverError::BadInputData(_) => sc_err += 1
    _ => ()
  }
  try {
    let _ = @clarabel.solve_logistic_regression([][:], [][:])
  } catch {
    @clarabel.SolverError::BadInputData(_) => sc_err += 1
    _ => ()
  }
  try {
    let _ = @clarabel.solve_logistic_regression([[1.0]][:], [0.5][:])
  } catch {
    @clarabel.SolverError::BadInputData(_) => sc_err += 1
    _ => ()
  }
  try {
    let _ = @clarabel.solve_max_cut_sdp(1, [][:])
  } catch {
    @clarabel.SolverError::BadInputData(_) => sc_err += 1
    _ => ()
  }
  try {
    let _ = @clarabel.solve_max_cut_sdp(3, [(0, 0, 1.0)][:])
  } catch {
    @clarabel.SolverError::BadInputData(_) => sc_err += 1
    _ => ()
  }
  assert_eq(sc_err, 10)
}
