///|
/// Comprehensive high-dimensional Generalized Power Cone (`GenPowerConeT`) oracle
/// parity suite cross-verified against upstream Rust `Clarabel.rs v0.11.1` across
/// `dim2 = 1, 2, 3, 4`, quadratic objectives, asymmetric exponents, multi-block
/// coupled cones, mixed 7-cone coupling, and primal/dual Farkas infeasibility.

///|
test "genpow_oracle_cobb_douglas_and_high_dim2_1_to_4" {
  // 1. Cobb-Douglas 3-factor scenario helper (Rust 0.11.1: iters=13, obj=-1.171078110009)
  let cd = @clarabel.solve_cobb_douglas_allocation(
    [0.4, 0.35, 0.25][:],
    [2.0, 3.0, 5.0][:],
    10.0,
  )
  assert_eq(cd.status, @clarabel.SolverStatus::Solved)
  assert_true(cd.iterations <= 15)
  assert_true((cd.output_value - 1.171078110009).abs() <= 1.0e-6)
  assert_true((cd.allocations[0] - 2.0).abs() <= 1.0e-5)
  assert_true((cd.allocations[1] - 1.166666667).abs() <= 1.0e-5)
  assert_true((cd.allocations[2] - 0.5).abs() <= 1.0e-5)
  assert_true(cd.certificate.is_certified)

  // 2. 6D GenPowerCone([0.3, 0.3, 0.4], dim2=3) — vector norm ||w||_2 <= prod x_i^{a_i}
  // Rust 0.11.1: iters=13, obj=+8.481488657017
  {
    let pb = @clarabel.ProblemBuilder::new(6)
    pb.set_q([1.5, 2.0, 1.2, -0.5, -0.8, 0.3][:])
    let gp_rows = Array::makei(6, fn(i) { [(i, -1.0)] })
    pb.add_cone_block(
      gp_rows[:],
      Array::make(6, 0.0)[:],
      @clarabel.GenPowerConeT([0.3, 0.3, 0.4], 3),
    )
    pb.add_eq_constraint([(3, 1.0), (4, 2.0), (5, -1.0)][:], 4.0)
    pb.add_eq_constraint([(3, 1.0), (4, -1.0), (5, 2.0)][:], 1.5)
    let (p, q, a, bv, cones) = pb.build()
    let s = @clarabel.DefaultSolver::new(
      p,
      q[:],
      a,
      bv[:],
      cones[:],
      @clarabel.DefaultSettings::default(),
    )
    s.solve()
    assert_eq(s.solution.status, @clarabel.SolverStatus::Solved)
    assert_true(s.solution.iterations <= 15)
    assert_true((s.solution.obj_val - 8.481488657017).abs() <= 1.0e-6)
    assert_true(
      @clarabel.verify_solution(p, q[:], a, bv[:], cones[:], s.solution).is_certified,
    )
  }

  // 3. 9D GenPowerCone([0.2; 5], dim2=4) with positive-definite quadratic objective P
  // Rust 0.11.1: iters=14, obj=+18.968634516874
  {
    let pb = @clarabel.ProblemBuilder::new(9)
    let diag_p = [0.4, 0.3, 0.5, 0.2, 0.6, 0.1, 0.1, 0.1, 0.1]
    for i in 0..<9 {
      pb.add_quad_term(i, i, diag_p[i])
    }
    pb.set_q([1.0, 1.1, 0.9, 1.3, 0.8, -0.2, 0.3, -0.4, 0.1][:])
    let gp_rows = Array::makei(9, fn(i) { [(i, -1.0)] })
    pb.add_cone_block(
      gp_rows[:],
      Array::make(9, 0.0)[:],
      @clarabel.GenPowerConeT([0.2, 0.2, 0.2, 0.2, 0.2], 4),
    )
    pb.add_eq_constraint([(5, 1.0), (6, 1.0), (7, 1.0), (8, 1.0)][:], 5.0)
    pb.add_eq_constraint([(5, 1.0), (6, -1.0), (7, 2.0), (8, -0.5)][:], 2.0)
    let (p, q, a, bv, cones) = pb.build()
    let s = @clarabel.DefaultSolver::new(
      p,
      q[:],
      a,
      bv[:],
      cones[:],
      @clarabel.DefaultSettings::default(),
    )
    s.solve()
    assert_eq(s.solution.status, @clarabel.SolverStatus::Solved)
    assert_true(s.solution.iterations <= 15)
    assert_true((s.solution.obj_val - 18.968634516874).abs() <= 1.0e-6)
    assert_true(
      @clarabel.verify_solution(p, q[:], a, bv[:], cones[:], s.solution).is_certified,
    )
  }

  // 4. Asymmetric extreme exponents GenPowerCone([0.05, 0.15, 0.30, 0.50], dim2=2)
  // Rust 0.11.1: iters=13, obj=+4.799657136069
  let pb = @clarabel.ProblemBuilder::new(6)
  pb.set_q([2.0, 1.5, 1.0, 0.7, 0.0, 0.0][:])
  let gp_rows = Array::makei(6, fn(i) { [(i, -1.0)] })
  pb.add_cone_block(
    gp_rows[:],
    Array::make(6, 0.0)[:],
    @clarabel.GenPowerConeT([0.05, 0.15, 0.30, 0.50], 2),
  )
  pb.add_eq_constraint([(4, 3.0), (5, -2.0)][:], 6.0)
  let (p, q, a, bv, cones) = pb.build()
  let s = @clarabel.DefaultSolver::new(
    p,
    q[:],
    a,
    bv[:],
    cones[:],
    @clarabel.DefaultSettings::default(),
  )
  s.solve()
  assert_eq(s.solution.status, @clarabel.SolverStatus::Solved)
  assert_true(s.solution.iterations <= 16)
  assert_true((s.solution.obj_val - 4.799657136069).abs() <= 1.0e-6)
  assert_true(
    @clarabel.verify_solution(p, q[:], a, bv[:], cones[:], s.solution).is_certified,
  )
}

///|
test "genpow_oracle_multiblock_mixed_and_farkas_infeasibility" {
  // 5. 6x coupled 5D GenPowerCone([0.5, 0.3, 0.2], dim2=2), 30 vars
  // Rust 0.11.1: iters=15, obj=+38.201535049562
  {
    let k = 6
    let pb = @clarabel.ProblemBuilder::new(5 * k)
    let eq1 : Array[(Int32, Double)] = []
    let eq2 : Array[(Int32, Double)] = []
    for i in 0..<k {
      pb.set_linear_term(5 * i, 1.0 + 0.15 * i.to_double())
      pb.set_linear_term(5 * i + 1, 1.2 - 0.05 * i.to_double())
      pb.set_linear_term(5 * i + 2, 0.8 + 0.1 * i.to_double())
      let rows = Array::makei(5, fn(j) { [(5 * i + j, -1.0)] })
      pb.add_cone_block(
        rows[:],
        Array::make(5, 0.0)[:],
        @clarabel.GenPowerConeT([0.5, 0.3, 0.2], 2),
      )
      eq1.push((5 * i + 3, 1.0))
      eq1.push((5 * i + 4, 0.5))
      eq2.push((5 * i + 3, -0.3))
      eq2.push((5 * i + 4, 1.0))
    }
    pb.add_eq_constraint(eq1[:], 15.0)
    pb.add_eq_constraint(eq2[:], 4.0)
    let (p, q, a, bv, cones) = pb.build()
    let s = @clarabel.DefaultSolver::new(
      p,
      q[:],
      a,
      bv[:],
      cones[:],
      @clarabel.DefaultSettings::default(),
    )
    s.solve()
    assert_eq(s.solution.status, @clarabel.SolverStatus::Solved)
    assert_true(s.solution.iterations <= 16)
    assert_true((s.solution.obj_val - 38.201535049562).abs() <= 1.0e-5)
    assert_true(
      @clarabel.verify_solution(p, q[:], a, bv[:], cones[:], s.solution).is_certified,
    )
  }

  // 6. Primal Infeasible GenPowerCone Farkas certificate (Rust 0.11.1: PrimalInfeasible, iters=10)
  {
    let pb = @clarabel.ProblemBuilder::new(4)
    pb.set_q([1.0, 1.0, 0.0, 0.0][:])
    let gp_rows = Array::makei(4, fn(i) { [(i, -1.0)] })
    pb.add_cone_block(
      gp_rows[:],
      [0.0, 0.0, 0.0, 0.0][:],
      @clarabel.GenPowerConeT([0.5, 0.5], 2),
    )
    pb.add_le_constraint([(0, 1.0), (1, 1.0)][:], 2.0)
    pb.add_eq_constraint([(2, 1.0)][:], 3.0)
    let (p, q, a, bv, cones) = pb.build()
    let s = @clarabel.DefaultSolver::new(
      p,
      q[:],
      a,
      bv[:],
      cones[:],
      @clarabel.DefaultSettings::default(),
    )
    s.solve()
    assert_eq(s.solution.status, @clarabel.SolverStatus::PrimalInfeasible)
    assert_true(
      @clarabel.verify_solution(
        p,
        q[:],
        a,
        bv[:],
        cones[:],
        s.solution,
        tol=1.0e-5,
      ).is_certified,
    )
  }

  // 7. Dual Infeasible (Unbounded) GenPowerCone Farkas certificate (Rust 0.11.1: DualInfeasible, iters=6)
  {
    let pb = @clarabel.ProblemBuilder::new(4)
    pb.set_q([-1.0, -1.0, 0.0, 0.0][:])
    let gp_rows = Array::makei(4, fn(i) { [(i, -1.0)] })
    pb.add_cone_block(
      gp_rows[:],
      [0.0, 0.0, 0.0, 0.0][:],
      @clarabel.GenPowerConeT([0.4, 0.6], 2),
    )
    let (p, q, a, bv, cones) = pb.build()
    let s = @clarabel.DefaultSolver::new(
      p,
      q[:],
      a,
      bv[:],
      cones[:],
      @clarabel.DefaultSettings::default(),
    )
    s.solve()
    assert_eq(s.solution.status, @clarabel.SolverStatus::DualInfeasible)
    assert_true(
      @clarabel.verify_solution(
        p,
        q[:],
        a,
        bv[:],
        cones[:],
        s.solution,
        tol=1.0e-5,
      ).is_certified,
    )
  }

  // 8. Mixed GenPowerCone([0.5,0.3,0.2], 2) + SOC(3) + ExpCone + PSD(3x3) coupled QP
  // Rust 0.11.1: iters=15, obj=+8.114332979047
  {
    let n = 15
    let pb = @clarabel.ProblemBuilder::new(n)
    for i in 0..<n {
      pb.add_quad_term(i, i, 0.1)
    }
    pb.set_q(
      [
        1.0, 1.0, 1.0, -0.5, -0.5, 0.8, 0.0, 0.0, 1.0, 0.5, 0.0, 0.5, 0.0, 0.0, 0.5,
      ][:],
    )
    let gp_rows = Array::makei(5, fn(j) { [(j, -1.0)] })
    pb.add_cone_block(
      gp_rows[:],
      Array::make(5, 0.0)[:],
      @clarabel.GenPowerConeT([0.5, 0.3, 0.2], 2),
    )
    pb.add_cone_block(
      [[(5, -1.0)], [(3, -1.0)], [(4, -1.0)]][:],
      [0.0, 0.0, 0.0][:],
      @clarabel.SecondOrderConeT(3),
    )
    pb.add_cone_block(
      [[(6, -1.0)], [(7, -1.0)], [(8, -1.0)]][:],
      [0.0, 0.0, 0.0][:],
      @clarabel.ExponentialConeT,
    )
    let psd_rows = Array::makei(6, fn(j) { [(9 + j, -1.0)] })
    pb.add_cone_block(
      psd_rows[:],
      Array::make(6, 0.0)[:],
      @clarabel.PSDTriangleConeT(3),
    )
    pb.add_eq_constraint([(3, 1.0), (4, 1.0)][:], 2.0)
    pb.add_eq_constraint([(7, 1.0)][:], 1.0)
    pb.add_eq_constraint([(0, 1.0), (6, -1.0)][:], 1.0)
    pb.add_eq_constraint([(9, 1.0)][:], 1.0)
    pb.add_eq_constraint([(11, 1.0)][:], 1.0)
    pb.add_eq_constraint([(14, 1.0)][:], 1.0)
    pb.add_eq_constraint([(10, 1.0), (3, -0.2)][:], 0.0)
    let (p, q, a, bv, cones) = pb.build()
    let s = @clarabel.DefaultSolver::new(
      p,
      q[:],
      a,
      bv[:],
      cones[:],
      @clarabel.DefaultSettings::default(),
    )
    s.solve()
    assert_eq(s.solution.status, @clarabel.SolverStatus::Solved)
    assert_true(s.solution.iterations <= 18)
    assert_true((s.solution.obj_val - 8.114332979047).abs() <= 1.0e-5)
    assert_true(
      @clarabel.verify_solution(
        p,
        q[:],
        a,
        bv[:],
        cones[:],
        s.solution,
        tol=1.0e-5,
      ).is_certified,
    )
  }

  // Input validation checks on solve_cobb_douglas_allocation
  let mut errs = 0
  try {
    let _ = @clarabel.solve_cobb_douglas_allocation([1.0][:], [1.0][:], 10.0)
  } catch {
    @clarabel.SolverError::BadInputData(_) => errs += 1
    _ => ()
  }
  try {
    let _ = @clarabel.solve_cobb_douglas_allocation(
      [0.5, 0.5][:],
      [1.0][:],
      10.0,
    )
  } catch {
    @clarabel.SolverError::BadInputData(_) => errs += 1
    _ => ()
  }
  try {
    let _ = @clarabel.solve_cobb_douglas_allocation(
      [0.5, 0.5][:],
      [1.0, 2.0][:],
      -1.0,
    )
  } catch {
    @clarabel.SolverError::BadInputData(_) => errs += 1
    _ => ()
  }
  try {
    let _ = @clarabel.solve_cobb_douglas_allocation(
      [0.5, -0.1][:],
      [1.0, 2.0][:],
      10.0,
    )
  } catch {
    @clarabel.SolverError::BadInputData(_) => errs += 1
    _ => ()
  }
  try {
    let _ = @clarabel.solve_cobb_douglas_allocation(
      [0.5, 0.5][:],
      [1.0, 0.0][:],
      10.0,
    )
  } catch {
    @clarabel.SolverError::BadInputData(_) => errs += 1
    _ => ()
  }
  assert_eq(errs, 5)
}

///|
test "genpow_v09_ablation_toggles_and_json_roundtrip" {
  // Moderate 6D GenPowerCone([0.3, 0.3, 0.4], dim2=3) where all 5 ablation modes
  // converge to the exact same optimum (8.481488657017), exercising every public
  // ablation toggle and JSON round-trip path across all 4 compilation targets.
  let pb = @clarabel.ProblemBuilder::new(6)
  pb.set_q([1.5, 2.0, 1.2, -0.5, -0.8, 0.3][:])
  let gp_rows = Array::makei(6, fn(i) { [(i, -1.0)] })
  pb.add_cone_block(
    gp_rows[:],
    Array::make(6, 0.0)[:],
    @clarabel.GenPowerConeT([0.3, 0.3, 0.4], 3),
  )
  pb.add_eq_constraint([(3, 1.0), (4, 2.0), (5, -1.0)][:], 4.0)
  pb.add_eq_constraint([(3, 1.0), (4, -1.0), (5, 2.0)][:], 1.5)
  let (p, q, a, bv, cones) = pb.build()
  let modes : Array[(Bool, Bool, Bool)] = [
    (false, false, false), // A: Original dual-only
    (true, false, false), // B: M_z normalization only
    (true, true, false), // C: Norm + Primal-Dual (no 3rd order)
    (true, false, true), // D: Norm + 3rd order without PD
    (true, true, true), // E: Full v0.9.0 default
  ]
  for mode in modes {
    let settings = @clarabel.DefaultSettings::default()
    settings.genpow_normalized_barrier = mode.0
    settings.genpow_primal_dual_scaling = mode.1
    settings.genpow_third_order_correction = mode.2
    let s = @clarabel.DefaultSolver::new(p, q[:], a, bv[:], cones[:], settings)
    s.solve()
    assert_true(
      s.solution.status == @clarabel.SolverStatus::Solved ||
      s.solution.status == @clarabel.SolverStatus::AlmostSolved,
    )
    assert_true((s.solution.obj_val - 8.481488657017).abs() <= 1.0e-5)
  }
  // Exercise public JSON export/parse round-trip with GenPowerCone
  let solver_full = @clarabel.DefaultSolver::new(
    p,
    q[:],
    a,
    bv[:],
    cones[:],
    @clarabel.DefaultSettings::default(),
  )
  let json_txt = solver_full.to_json_str()
  let (_, jq, _, _, jcones, _) = @clarabel.parse_json_problem(json_txt)
  assert_eq(jq.length(), 6)
  assert_eq(jcones.length(), 2)
}
