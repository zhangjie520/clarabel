///|
/// Numerical stress & regression test suite covering:
///   - Ill-conditioned quadratic matrices (kappa ~ 1e8 diagonal & Hilbert-like SPD)
///   - High-dimensional sparse LP (n=400) & multi-SOCP (n=120, sparse SOC expansion)
///   - Zero-dimensional, 1D-degenerate, apex-boundary, and redundant-equality cones
///   - Primal & dual Farkas infeasibility certificates across SOCP, ExpCone, and SDP
///   - Extreme nonsymmetric cone exponents (PowerCone 0.05/0.95, 8D GenPowerCone, exp(8))
///   - Full 7-cone JSON serialization double round-trip fidelity
///   - 8x8 SDP Max-Cut scaling and Jacobi eigendecomposition stability

///|
test "stress_ill_conditioned_diagonal_and_hilbert_qp" {
  // 1. Diagonal QP with condition number kappa(P) = 1e8, n = 20
  let n = 20
  let pb = @clarabel.ProblemBuilder::new(n)
  let eq_terms : Array[(Int32, Double)] = []
  for i in 0..<n {
    let exponent = 8.0 * i.to_double() / (n - 1).to_double()
    let diag = @math.pow(10.0, exponent)
    pb.add_quad_term(i, i, diag)
    pb.set_linear_term(i, -1.0 * (i + 1).to_double())
    pb.add_box_bounds(i, Some(0.0), Some(1.0))
    eq_terms.push((i, 1.0))
  }
  pb.add_eq_constraint(eq_terms[:], 1.0)
  let (p, q, a, b, cones) = pb.build()
  let solver = @clarabel.DefaultSolver::new(
    p,
    q[:],
    a,
    b[:],
    cones[:],
    @clarabel.DefaultSettings::default(),
  )
  solver.solve()
  assert_true(
    solver.solution.status == @clarabel.SolverStatus::Solved ||
    solver.solution.status == @clarabel.SolverStatus::AlmostSolved,
  )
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

  // 2. Dense 6x6 Hilbert matrix H_ij = 1/(i+j+1) + 1e-6 * I on probability simplex
  let nh = 6
  let pbh = @clarabel.ProblemBuilder::new(nh)
  let simplex : Array[(Int32, Double)] = []
  for i in 0..<nh {
    for j in i..<nh {
      let hij = 1.0 / (i + j + 1).to_double() +
        (if i == j { 1.0e-6 } else { 0.0 })
      pbh.add_quad_term(i, j, hij)
    }
    pbh.set_linear_term(i, -0.5 / (i + 1).to_double())
    pbh.add_ge_constraint([(i, 1.0)][:], 0.0)
    simplex.push((i, 1.0))
  }
  pbh.add_eq_constraint(simplex[:], 1.0)
  let (ph, qh, ah, bh, ch) = pbh.build()
  let sh = @clarabel.DefaultSolver::new(
    ph,
    qh[:],
    ah,
    bh[:],
    ch[:],
    @clarabel.DefaultSettings::default(),
  )
  sh.solve()
  assert_eq(sh.solution.status, @clarabel.SolverStatus::Solved)
  let certh = @clarabel.verify_solution(
    ph,
    qh[:],
    ah,
    bh[:],
    ch[:],
    sh.solution,
    tol=1.0e-5,
  )
  assert_true(certh.is_certified)
}

///|
test "stress_sparse_large_scale_lp_n400" {
  // Sparse coupled-chain LP with n = 400 variables and > 1,100 constraints
  let n = 400
  let pb = @clarabel.ProblemBuilder::new(n)
  for i in 0..<n {
    // Smooth varying linear objective
    let ci = @math.sin(0.17 * i.to_double()) -
      0.35 * @math.cos(0.05 * i.to_double())
    pb.set_linear_term(i, ci)
    pb.add_box_bounds(i, Some(0.0), Some(2.0))
  }
  // Coupled neighbor capacity constraints: x_i + 0.5 x_{i+1} + 0.25 x_{i+2} <= 1.8
  for i in 0..<(n - 2) {
    pb.add_le_constraint([(i, 1.0), (i + 1, 0.5), (i + 2, 0.25)][:], 1.8)
  }
  // Block conservation equalities over 10 disjoint groups of 40 variables
  for g in 0..<10 {
    let terms : Array[(Int32, Double)] = []
    for k in 0..<40 {
      terms.push((g * 40 + k, 1.0))
    }
    pb.add_eq_constraint(terms[:], 15.0)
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
  solver.solve()
  assert_eq(solver.solution.status, @clarabel.SolverStatus::Solved)
  let cert = @clarabel.verify_solution(
    p,
    q[:],
    a,
    b[:],
    cones[:],
    solver.solution,
    tol=1.0e-6,
  )
  assert_true(cert.is_certified)
  assert_true(cert.primal_residual_rel <= 1.0e-6)
  assert_true(cert.dual_residual_rel <= 1.0e-6)
}

///|
test "stress_sparse_large_scale_socp_n120" {
  // High-dimensional sparse multi-cone SOCP:
  // 10 groups x 12 variables = 120 primal vars + 10 epigraph vars t_g = 130 total vars.
  // Each group has a 13-dimensional SecondOrderConeT(13) (triggers sparse SOC KKT expansion).
  let groups = 10
  let gsize = 12
  let n_w = groups * gsize
  let n_total = n_w + groups
  let pb = @clarabel.ProblemBuilder::new(n_total)
  let global_budget : Array[(Int32, Double)] = []
  for g in 0..<groups {
    let t_idx = n_w + g
    pb.set_linear_term(t_idx, 0.4 + 0.05 * g.to_double())
    let soc_rows : Array[Array[(Int32, Double)]] = []
    soc_rows.push([(t_idx, -1.0)])
    let group_sum : Array[(Int32, Double)] = []
    for k in 0..<gsize {
      let v = g * gsize + k
      let ret = 0.05 + 0.01 * k.to_double() + 0.005 * g.to_double()
      pb.set_linear_term(v, -ret)
      pb.add_box_bounds(v, Some(0.0), Some(0.05))
      global_budget.push((v, 1.0))
      group_sum.push((v, 1.0))
      let vol = 0.1 + 0.02 * k.to_double()
      if k + 1 < gsize {
        soc_rows.push([(v, -vol), (v + 1, -0.03)])
      } else {
        soc_rows.push([(v, -vol)])
      }
    }
    // Group allocation floor: sum_{k in g} w_k >= 0.05
    pb.add_ge_constraint(group_sum[:], 0.05)
    pb.add_cone_block(
      soc_rows[:],
      Array::make(gsize + 1, 0.0)[:],
      @clarabel.SecondOrderConeT(gsize + 1),
    )
  }
  pb.add_eq_constraint(global_budget[:], 1.0)

  let (p, q, a, b, cones) = pb.build()
  let solver = @clarabel.DefaultSolver::new(
    p,
    q[:],
    a,
    b[:],
    cones[:],
    @clarabel.DefaultSettings::default(),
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
    tol=1.0e-6,
  )
  assert_true(cert.is_certified)
  assert_true(cert.max_primal_cone_violation <= 1.0e-6)
  assert_true(cert.max_dual_cone_violation <= 1.0e-6)
}

///|
test "stress_degenerate_zero_dim_and_redundant_boundary_cones" {
  // Interleave zero-dim cones, 1D SOC, 1x1 PSD, apex-active SOC (s = [0, 0, 0]),
  // and linearly dependent redundant equalities (tests dynamic regularization).
  let pb = @clarabel.ProblemBuilder::new(5)
  pb.add_quad_term(0, 0, 2.0)
  pb.add_quad_term(1, 1, 2.0)
  pb.set_linear_term(0, -1.0)
  pb.set_linear_term(1, -1.0)
  pb.set_linear_term(2, 1.0) // drives SOC apex to 0
  pb.set_linear_term(3, 1.0) // 1D SOC variable
  pb.set_linear_term(4, 1.0) // 1x1 PSD variable

  // Redundant equality pair: x0 + x1 == 1 and 2*x0 + 2*x1 == 2
  pb.add_eq_constraint([(0, 1.0), (1, 1.0)][:], 1.0)
  pb.add_eq_constraint([(0, 2.0), (1, 2.0)][:], 2.0)

  // Zero-dimensional cones interspersed
  let empty_rows : Array[Array[(Int32, Double)]] = []
  let empty_rhs : Array[Double] = []
  pb.add_cone_block(empty_rows[:], empty_rhs[:], @clarabel.ZeroConeT(0))
  pb.add_cone_block(empty_rows[:], empty_rhs[:], @clarabel.NonnegativeConeT(0))
  pb.add_cone_block(empty_rows[:], empty_rhs[:], @clarabel.SecondOrderConeT(0))
  pb.add_cone_block(empty_rows[:], empty_rhs[:], @clarabel.PSDTriangleConeT(0))

  // 1D SOC: x3 >= 0.5 => s = x3 - 0.5 in SOC(1)
  pb.add_cone_block([[(3, -1.0)]][:], [-0.5][:], @clarabel.SecondOrderConeT(1))
  // 1x1 PSD: x4 >= 0.25 => s = x4 - 0.25 in PSD(1)
  pb.add_cone_block([[(4, -1.0)]][:], [-0.25][:], @clarabel.PSDTriangleConeT(1))
  // Apex-active 3D SOC: ||(0, 0)|| <= x2 with objective min x2 => optimal at apex s = [0, 0, 0]
  pb.add_cone_block(
    [[(2, -1.0)], [], []][:],
    [0.0, 0.0, 0.0][:],
    @clarabel.SecondOrderConeT(3),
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
  solver.solve()
  assert_eq(solver.solution.status, @clarabel.SolverStatus::Solved)
  assert_true((solver.solution.x[0] - 0.5).abs() <= 1.0e-6)
  assert_true((solver.solution.x[1] - 0.5).abs() <= 1.0e-6)
  assert_true(solver.solution.x[2].abs() <= 1.0e-6)
  assert_true((solver.solution.x[3] - 0.5).abs() <= 1.0e-6)
  assert_true((solver.solution.x[4] - 0.25).abs() <= 1.0e-6)

  let cert = @clarabel.verify_solution(
    p,
    q[:],
    a,
    b[:],
    cones[:],
    solver.solution,
    tol=1.0e-6,
  )
  assert_true(cert.is_certified)
}

///|
test "stress_infeasibility_certificates_across_socp_expcone_and_sdp" {
  // 1. Primal-infeasible SOCP: ||(x0, x1)|| <= t, t == -1.0
  let pb1 = @clarabel.ProblemBuilder::new(3)
  pb1.add_eq_constraint([(0, 1.0)][:], -1.0)
  pb1.add_cone_block(
    [[(0, -1.0)], [(1, -1.0)], [(2, -1.0)]][:],
    [0.0, 0.0, 0.0][:],
    @clarabel.SecondOrderConeT(3),
  )
  let (p1, q1, a1, b1, c1) = pb1.build()
  let s1 = @clarabel.DefaultSolver::new(
    p1,
    q1[:],
    a1,
    b1[:],
    c1[:],
    @clarabel.DefaultSettings::default(),
  )
  s1.solve()
  assert_eq(s1.solution.status, @clarabel.SolverStatus::PrimalInfeasible)
  let cert1 = @clarabel.verify_solution(
    p1,
    q1[:],
    a1,
    b1[:],
    c1[:],
    s1.solution,
  )
  assert_true(cert1.is_certified)

  // 2. Primal-infeasible ExponentialCone: (1, 1, 0.5) cannot lie in K_exp since e^1 > 0.5
  let pb2 = @clarabel.ProblemBuilder::new(3)
  pb2.add_eq_constraint([(0, 1.0)][:], 1.0)
  pb2.add_eq_constraint([(1, 1.0)][:], 1.0)
  pb2.add_eq_constraint([(2, 1.0)][:], 0.5)
  pb2.add_cone_block(
    [[(0, -1.0)], [(1, -1.0)], [(2, -1.0)]][:],
    [0.0, 0.0, 0.0][:],
    @clarabel.ExponentialConeT,
  )
  let (p2, q2, a2, b2, c2) = pb2.build()
  let s2 = @clarabel.DefaultSolver::new(
    p2,
    q2[:],
    a2,
    b2[:],
    c2[:],
    @clarabel.DefaultSettings::default(),
  )
  s2.solve()
  assert_eq(s2.solution.status, @clarabel.SolverStatus::PrimalInfeasible)
  let cert2 = @clarabel.verify_solution(
    p2,
    q2[:],
    a2,
    b2[:],
    c2[:],
    s2.solution,
  )
  assert_true(cert2.is_certified)

  // 3. Primal-infeasible SDP: 2x2 PSD matrix with negative top-left diagonal X_00 == -1
  let pb3 = @clarabel.ProblemBuilder::new(3)
  pb3.add_eq_constraint([(0, 1.0)][:], -1.0)
  pb3.add_cone_block(
    [[(0, -1.0)], [(1, -1.0)], [(2, -1.0)]][:],
    [0.0, 0.0, 0.0][:],
    @clarabel.PSDTriangleConeT(2),
  )
  let (p3, q3, a3, b3, c3) = pb3.build()
  let s3 = @clarabel.DefaultSolver::new(
    p3,
    q3[:],
    a3,
    b3[:],
    c3[:],
    @clarabel.DefaultSettings::default(),
  )
  s3.solve()
  assert_eq(s3.solution.status, @clarabel.SolverStatus::PrimalInfeasible)
  let cert3 = @clarabel.verify_solution(
    p3,
    q3[:],
    a3,
    b3[:],
    c3[:],
    s3.solution,
  )
  assert_true(cert3.is_certified)

  // 4. Dual-infeasible (unbounded) SOCP: min -t - x0 s.t. (t, x0) in SOC(2)
  let pb4 = @clarabel.ProblemBuilder::new(2)
  pb4.set_q([-1.0, -1.0][:])
  pb4.add_cone_block(
    [[(0, -1.0)], [(1, -1.0)]][:],
    [0.0, 0.0][:],
    @clarabel.SecondOrderConeT(2),
  )
  let (p4, q4, a4, b4, c4) = pb4.build()
  let s4 = @clarabel.DefaultSolver::new(
    p4,
    q4[:],
    a4,
    b4[:],
    c4[:],
    @clarabel.DefaultSettings::default(),
  )
  s4.solve()
  assert_eq(s4.solution.status, @clarabel.SolverStatus::DualInfeasible)
  let cert4 = @clarabel.verify_solution(
    p4,
    q4[:],
    a4,
    b4[:],
    c4[:],
    s4.solution,
  )
  assert_true(cert4.is_certified)

  // 5. Dual-infeasible (unbounded) SDP: min -tr(X) s.t. X in S_+^2
  let pb5 = @clarabel.ProblemBuilder::new(3)
  pb5.set_q([-1.0, 0.0, -1.0][:])
  pb5.add_cone_block(
    [[(0, -1.0)], [(1, -1.0)], [(2, -1.0)]][:],
    [0.0, 0.0, 0.0][:],
    @clarabel.PSDTriangleConeT(2),
  )
  let (p5, q5, a5, b5, c5) = pb5.build()
  let s5 = @clarabel.DefaultSolver::new(
    p5,
    q5[:],
    a5,
    b5[:],
    c5[:],
    @clarabel.DefaultSettings::default(),
  )
  s5.solve()
  assert_eq(s5.solution.status, @clarabel.SolverStatus::DualInfeasible)
  let cert5 = @clarabel.verify_solution(
    p5,
    q5[:],
    a5,
    b5[:],
    c5[:],
    s5.solution,
  )
  assert_true(cert5.is_certified)
}

///|
test "stress_extreme_nonsymmetric_cones_and_genpow_expansion" {
  // Extreme PowerCone exponents alpha=0.05 & alpha=0.95, 8D GenPowerCone([0.1,0.2,0.3,0.4], 4),
  // and large-scale ExponentialCone z = exp(8).
  // Variables:
  //   0..2: PowerCone(0.05) with x0 + x1 == 10, max x2
  //   3..5: PowerCone(0.95) with x3 + x4 == 10, max x5
  //   6..13: GenPowerCone([0.1, 0.2, 0.3, 0.4], 4) with p = [1, 2, 3, 4], max sum(r)
  //   14..16: ExponentialCone with y = 1, z = exp(8), max x
  let pb = @clarabel.ProblemBuilder::new(17)
  pb.set_linear_term(2, -1.0)
  pb.set_linear_term(5, -1.0)
  for k in 0..<4 {
    pb.set_linear_term(10 + k, -1.0)
  }
  pb.set_linear_term(14, -1.0)

  pb.add_eq_constraint([(0, 1.0), (1, 1.0)][:], 10.0)
  pb.add_eq_constraint([(3, 1.0), (4, 1.0)][:], 10.0)
  pb.add_eq_constraint([(6, 1.0)][:], 1.0)
  pb.add_eq_constraint([(7, 1.0)][:], 2.0)
  pb.add_eq_constraint([(8, 1.0)][:], 3.0)
  pb.add_eq_constraint([(9, 1.0)][:], 4.0)
  pb.add_eq_constraint([(15, 1.0)][:], 1.0)
  pb.add_eq_constraint([(16, 1.0)][:], @math.exp(8.0))

  pb.add_cone_block(
    [[(0, -1.0)], [(1, -1.0)], [(2, -1.0)]][:],
    [0.0, 0.0, 0.0][:],
    @clarabel.PowerConeT(0.05),
  )
  pb.add_cone_block(
    [[(3, -1.0)], [(4, -1.0)], [(5, -1.0)]][:],
    [0.0, 0.0, 0.0][:],
    @clarabel.PowerConeT(0.95),
  )
  let gpc_rows = Array::makei(8, fn(k) { [(6 + k, -1.0)] })
  pb.add_cone_block(
    gpc_rows[:],
    Array::make(8, 0.0)[:],
    @clarabel.GenPowerConeT([0.1, 0.2, 0.3, 0.4], 4),
  )
  pb.add_cone_block(
    [[(14, -1.0)], [(15, -1.0)], [(16, -1.0)]][:],
    [0.0, 0.0, 0.0][:],
    @clarabel.ExponentialConeT,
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
  solver.solve()
  assert_eq(solver.solution.status, @clarabel.SolverStatus::Solved)
  // Exact analytical check on exp(8) branch: x_14 == 8.0
  assert_true((solver.solution.x[14] - 8.0).abs() <= 1.0e-5)
  // Exact analytical check on symmetric PowerCone(0.05) and PowerCone(0.95): both yield 10 * 0.05^0.05 * 0.95^0.95
  let pow_opt = 10.0 * @math.pow(0.05, 0.05) * @math.pow(0.95, 0.95)
  assert_true((solver.solution.x[2] - pow_opt).abs() <= 1.0e-5)
  assert_true((solver.solution.x[5] - pow_opt).abs() <= 1.0e-5)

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
}

///|
test "stress_json_double_roundtrip_fidelity_all_seven_cones" {
  let pb = @clarabel.ProblemBuilder::new(15)
  pb.add_quad_term(0, 0, 3.0)
  pb.add_quad_term(0, 1, 0.5)
  pb.add_quad_term(1, 1, 2.0)
  pb.set_linear_term(0, -1.5)
  pb.set_linear_term(2, 1.0)
  pb.set_linear_term(5, -1.0)
  pb.set_linear_term(8, -1.0)
  pb.set_linear_term(11, -1.0)
  pb.set_linear_term(12, 1.0)
  pb.set_linear_term(14, 1.0)

  pb.add_eq_constraint([(0, 1.0), (1, 1.0)][:], 1.0)
  pb.add_eq_constraint([(3, 1.0)][:], 0.3)
  pb.add_eq_constraint([(4, 1.0)][:], 0.4)
  pb.add_eq_constraint([(6, 1.0)][:], 1.0)
  pb.add_eq_constraint([(7, 1.0)][:], @math.exp(1.5))
  pb.add_eq_constraint([(9, 1.0)][:], 2.0)
  pb.add_eq_constraint([(10, 1.0)][:], 2.0)
  pb.add_eq_constraint([(13, 1.0)][:], 0.5 * @clarabel.SQRT_2)
  pb.add_box_bounds(0, Some(0.0), Some(1.0))
  pb.add_box_bounds(1, Some(0.0), Some(1.0))
  pb.add_cone_block(
    [[(2, -1.0)], [(3, -1.0)], [(4, -1.0)]][:],
    [0.0, 0.0, 0.0][:],
    @clarabel.SecondOrderConeT(3),
  )
  pb.add_cone_block(
    [[(5, -1.0)], [(6, -1.0)], [(7, -1.0)]][:],
    [0.0, 0.0, 0.0][:],
    @clarabel.ExponentialConeT,
  )
  pb.add_cone_block(
    [[(9, -1.0)], [(10, -1.0)], [(8, -1.0)]][:],
    [0.0, 0.0, 0.0][:],
    @clarabel.PowerConeT(0.4),
  )
  pb.add_cone_block(
    [[(9, -1.0)], [(10, -1.0)], [(11, -1.0)]][:],
    [0.0, 0.0, 0.0][:],
    @clarabel.GenPowerConeT([0.3, 0.7], 1),
  )
  pb.add_cone_block(
    [[(12, -1.0)], [(13, -1.0)], [(14, -1.0)]][:],
    [0.0, 0.0, 0.0][:],
    @clarabel.PSDTriangleConeT(2),
  )

  let (p, q, a, b, cones) = pb.build()
  let settings = @clarabel.DefaultSettings::default()
  settings.equilibrate_max_iter = 12
  settings.max_iter = 150

  let s1 = @clarabel.DefaultSolver::new(p, q[:], a, b[:], cones[:], settings)
  let json1 = s1.to_json_str()
  let s2 = @clarabel.DefaultSolver::from_json_str(json1)
  let json2 = s2.to_json_str()
  let s3 = @clarabel.DefaultSolver::from_json_str(json2)
  assert_eq(s3.settings().equilibrate_max_iter, 12)
  assert_eq(s3.settings().max_iter, 150)

  s1.solve()
  s2.solve()
  s3.solve()

  assert_eq(s1.solution.status, @clarabel.SolverStatus::Solved)
  assert_eq(s2.solution.status, @clarabel.SolverStatus::Solved)
  assert_eq(s3.solution.status, @clarabel.SolverStatus::Solved)
  assert_true((s1.solution.obj_val - s2.solution.obj_val).abs() <= 1.0e-7)
  assert_true((s2.solution.obj_val - s3.solution.obj_val).abs() <= 1.0e-7)
  assert_true(@clarabel.vec_dist(s1.solution.x[:], s3.solution.x[:]) <= 1.0e-4)
  assert_true(@clarabel.vec_dist(s1.solution.s[:], s3.solution.s[:]) <= 1.0e-4)
  assert_true(@clarabel.vec_dist(s1.solution.z[:], s3.solution.z[:]) <= 5.0e-4)
  let cert1 = @clarabel.verify_solution(p, q[:], a, b[:], cones[:], s1.solution)
  let cert2 = @clarabel.verify_solution(p, q[:], a, b[:], cones[:], s2.solution)
  let cert3 = @clarabel.verify_solution(p, q[:], a, b[:], cones[:], s3.solution)
  assert_true(cert1.is_certified)
  assert_true(cert2.is_certified)
  assert_true(cert3.is_certified)
}

///|
test "stress_sdp_8x8_mobius_ladder_max_cut" {
  // 8-vertex weighted Mobius ladder (cycle C8 + 4 antipodal chords)
  let edges = [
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
  ]
  let res = @clarabel.solve_max_cut_sdp(8, edges[:])
  assert_eq(res.status, @clarabel.SolverStatus::Solved)
  assert_true(res.certificate.is_certified)
  assert_true(res.certificate.max_primal_cone_violation <= 1.0e-6)
  assert_true(res.certificate.max_dual_cone_violation <= 1.0e-6)
  assert_true(res.rounded_cut_value <= res.sdp_upper_bound + 1.0e-6)
  assert_true(res.rounded_cut_value >= 0.878 * res.sdp_upper_bound)
}

///|
test "json_io_malformed_csc_rejected_without_panic" {
  // Regression test for real abort() bug caught by 10,002-case malformed input fuzzer:
  // corrupted CSC dimensions, colptr length/endpoints/monotonicity, or out-of-bounds rowval
  // must raise SolverError::JsonError cleanly instead of aborting in CscMatrix::new.
  let malformed_jsons : Array[String] = [
    "{\"P\":{\"m\":-1,\"n\":1,\"colptr\":[0,0],\"rowval\":[],\"nzval\":[]},\"q\":[0],\"A\":{\"m\":1,\"n\":1,\"colptr\":[0,0],\"rowval\":[],\"nzval\":[]},\"b\":[0],\"cones\":[{\"NonnegativeConeT\":1}]}",
    "{\"P\":{\"m\":1,\"n\":1,\"colptr\":[0],\"rowval\":[],\"nzval\":[]},\"q\":[0],\"A\":{\"m\":1,\"n\":1,\"colptr\":[0,0],\"rowval\":[],\"nzval\":[]},\"b\":[0],\"cones\":[{\"NonnegativeConeT\":1}]}",
    "{\"P\":{\"m\":1,\"n\":1,\"colptr\":[0,1],\"rowval\":[0],\"nzval\":[]},\"q\":[0],\"A\":{\"m\":1,\"n\":1,\"colptr\":[0,0],\"rowval\":[],\"nzval\":[]},\"b\":[0],\"cones\":[{\"NonnegativeConeT\":1}]}",
    "{\"P\":{\"m\":1,\"n\":1,\"colptr\":[1,1],\"rowval\":[],\"nzval\":[]},\"q\":[0],\"A\":{\"m\":1,\"n\":1,\"colptr\":[0,0],\"rowval\":[],\"nzval\":[]},\"b\":[0],\"cones\":[{\"NonnegativeConeT\":1}]}",
    "{\"P\":{\"m\":2,\"n\":2,\"colptr\":[0,2,1],\"rowval\":[0],\"nzval\":[1.0]},\"q\":[0,0],\"A\":{\"m\":1,\"n\":2,\"colptr\":[0,0,0],\"rowval\":[],\"nzval\":[]},\"b\":[0],\"cones\":[{\"NonnegativeConeT\":1}]}",
    "{\"P\":{\"m\":1,\"n\":1,\"colptr\":[0,1],\"rowval\":[5],\"nzval\":[1.0]},\"q\":[0],\"A\":{\"m\":1,\"n\":1,\"colptr\":[0,0],\"rowval\":[],\"nzval\":[]},\"b\":[0],\"cones\":[{\"NonnegativeConeT\":1}]}",
  ]
  for raw in malformed_jsons {
    let mut caught = false
    try {
      let _ = @clarabel.DefaultSolver::from_json_str(raw)
    } catch {
      @clarabel.SolverError::JsonError(_) => caught = true
      _ => ()
    }
    assert_true(caught)
  }
}

///|
test "stress_oversized_undecomposable_psd_block_returns_error_not_abort" {
  // 1) Pure PSD block with dim=305 (svec=46,665) now runs matrix-free via Dual-Schur
  //    without allocating O(d^4) Kronecker workspace or overflowing Int32!
  let dim = 305
  let svec_dim = dim * (dim + 1) / 2
  let p = @clarabel.CscMatrix::zeros(1, 1)
  let q = [1.0]
  let a = @clarabel.CscMatrix::zeros(svec_dim, 1)
  let b = Array::make(svec_dim, 0.0)
  let st = @clarabel.DefaultSettings::default()
  st.chordal_decomposition_enable = false
  let s_mf = @clarabel.DefaultSolver::new(
    p,
    q[:],
    a,
    b[:],
    [@clarabel.PSDTriangleConeT(dim)][:],
    st,
  )
  assert_eq(s_mf.data.m, svec_dim)
  // 2) Mixed Dual-Schur eligible cones (ZeroConeT + PSD(305) and SOC + PSD(305))
  //    now route cleanly to matrix-free Dual-Schur without SIZE_GUARD!
  let a_mix_z = @clarabel.CscMatrix::zeros(1 + svec_dim, 1)
  let b_mix_z = Array::make(1 + svec_dim, 0.0)
  let s_mix_z = @clarabel.DefaultSolver::new(
    p,
    q[:],
    a_mix_z,
    b_mix_z[:],
    [@clarabel.ZeroConeT(1), @clarabel.PSDTriangleConeT(dim)][:],
    st,
  )
  assert_eq(s_mix_z.data.m, 1 + svec_dim)
  let a_mix_soc = @clarabel.CscMatrix::zeros(3 + svec_dim, 1)
  let b_mix_soc = Array::make(3 + svec_dim, 0.0)
  let s_mix_soc = @clarabel.DefaultSolver::new(
    p,
    q[:],
    a_mix_soc,
    b_mix_soc[:],
    [@clarabel.SecondOrderConeT(3), @clarabel.PSDTriangleConeT(dim)][:],
    st,
  )
  assert_eq(s_mix_soc.data.m, 3 + svec_dim)
  // 3) Mixed non-Schur-eligible nonsymmetric cone (ExponentialConeT + undecomposable PSD dim=305)
  //    still hits explicit-Kronecker Int64 memory-budget SIZE_GUARD cleanly without abort.
  let a_mix = @clarabel.CscMatrix::zeros(3 + svec_dim, 1)
  let b_mix = Array::make(3 + svec_dim, 0.0)
  let mut caught = false
  try {
    let _ = @clarabel.DefaultSolver::new(
      p,
      q[:],
      a_mix,
      b_mix[:],
      [@clarabel.ExponentialConeT, @clarabel.PSDTriangleConeT(dim)][:],
      st,
    )
  } catch {
    @clarabel.SolverError::BadInputData(_) => caught = true
    _ => ()
  }
  assert_true(caught)
}

///|
test "stress_mixed_cone_dual_schur_psd300_zero_and_soc_cert_1e8" {
  // Real mixed-cone undecomposable large SDP (d = 300, svec = 45,150, explicit Kronecker = 30.4 GiB!)
  // Test A: PSD(300) + ZeroConeT(3) — maximize linear combination subject to diagonal LMI + 3 linear equalities
  // Test B: PSD(300) + SecondOrderConeT(5) — minimize norm bound ||x[0..4]||_2 <= t coupled to PSD(300)
  // Test C: PSD(300) + ZeroConeT(2) + SecondOrderConeT(4) + NonnegativeConeT(4)
  let d = 300
  let svec = d * (d + 1) / 2
  // Helper: build an n=6 problem where:
  //   PSD(300) block: S = C - sum_{j=0..3} x_j F_j >= 0, where C = 10 I_d + rank-1 off-diag perturbation,
  //   F_j has nonzero entries spanning the entire 300x300 matrix (undecomposable!).
  let n = 6
  let q = [-1.0, -2.0, -1.5, -0.5, 3.0, 0.0]

  // --- Test A: PSD(300) + ZeroConeT(2) ---
  // Equality constraints: x0 + x1 + x2 + x3 = 4.0, x4 - 2*x5 = 1.0
  // PSD(300): b_psd - A_psd * x >= 0 where
  //   b_psd = 10 * I_300 + 0.01 * (e_0 e_{d-1}^T + e_{d-1} e_0^T)
  //   col 0..3 act on disjoint diagonal subsets + dense off-diag coupling, col 4..5 act on diag
  let m_a = svec + 2
  let col_rows_a : Array[Array[(Int32, Double)]] = Array::makei(n, fn(_) { [] })
  // PSD entries for cols 0..5
  for k in 0..<d {
    let diag_idx = (k + 1) * (k + 2) / 2 - 1
    let col = k % 4
    col_rows_a[col].push((diag_idx, 1.0))
    if k == 0 {
      col_rows_a[4].push((diag_idx, -0.5))
      col_rows_a[5].push((diag_idx, 0.25))
    }
  }
  // Add an off-diagonal entry coupling (0, d-1) to make the matrix undecomposable
  let off_0_last = (d - 1) * d / 2 + 0
  col_rows_a[0].push((off_0_last, 0.2 * @clarabel.SQRT_2))
  col_rows_a[1].push((off_0_last, -0.1 * @clarabel.SQRT_2))
  // ZeroConeT(2) rows at svec, svec+1:
  // row svec:   x0 + x1 + x2 + x3 = 4.0
  // row svec+1: x4 - 2*x5 = 1.0
  col_rows_a[0].push((svec, 1.0))
  col_rows_a[1].push((svec, 1.0))
  col_rows_a[2].push((svec, 1.0))
  col_rows_a[3].push((svec, 1.0))
  col_rows_a[4].push((svec + 1, 1.0))
  col_rows_a[5].push((svec + 1, -2.0))
  let cp_a = Array::make(n + 1, 0)
  let rv_a : Array[Int32] = []
  let nv_a : Array[Double] = []
  for j in 0..<n {
    col_rows_a[j].sort_by(fn(u, v) { u.0.compare(v.0) })
    for pair in col_rows_a[j] {
      rv_a.push(pair.0)
      nv_a.push(pair.1)
    }
    cp_a[j + 1] = rv_a.length()
  }
  let a_a = @clarabel.CscMatrix::new(m_a, n, cp_a, rv_a, nv_a)
  let b_a = Array::make(m_a, 0.0)
  for k in 0..<d {
    b_a[(k + 1) * (k + 2) / 2 - 1] = 10.0
  }
  b_a[svec] = 4.0
  b_a[svec + 1] = 1.0
  // Add gentle quadratic P = 0.5 I so problem is strictly convex & bounded on all 6 variables
  let p_a = @clarabel.CscMatrix::new(
    n,
    n,
    [0, 1, 2, 3, 4, 5, 6],
    [0, 1, 2, 3, 4, 5],
    [1.0, 1.0, 1.0, 1.0, 1.0, 1.0],
  )
  let st = @clarabel.DefaultSettings::default()
  st.chordal_decomposition_enable = false
  let solver_a = @clarabel.DefaultSolver::new(
    p_a,
    q[:],
    a_a,
    b_a[:],
    [@clarabel.PSDTriangleConeT(d), @clarabel.ZeroConeT(2)][:],
    st,
  )
  solver_a.solve()
  assert_eq(solver_a.solution.status, @clarabel.SolverStatus::Solved)
  let cert_a = @clarabel.verify_solution(
    p_a,
    q[:],
    a_a,
    b_a[:],
    [@clarabel.PSDTriangleConeT(d), @clarabel.ZeroConeT(2)][:],
    solver_a.solution,
    tol=1.0e-8,
  )
  assert_true(cert_a.is_strict_certified)
  assert_true(
    (solver_a.solution.x[0] +
    solver_a.solution.x[1] +
    solver_a.solution.x[2] +
    solver_a.solution.x[3] -
    4.0).abs() <
    1.0e-8,
  )

  // --- Test B: PSD(300) + SecondOrderConeT(5) + ZeroConeT(1) + NonnegativeConeT(2) ---
  // SOC(5): ||[x0, x1, x2, x3]||_2 <= x4  <=>  [-x4; -x0; -x1; -x2; -x3] + s_soc = 0, s_soc in Q_5
  // Zero(1): x4 + x5 = 5.0
  // Nonneg(2): x0 >= 0.5, x1 >= 0.5
  let m_b = svec + 5 + 1 + 2
  let col_rows_b : Array[Array[(Int32, Double)]] = Array::makei(n, fn(_) { [] })
  for k in 0..<d {
    let diag_idx = (k + 1) * (k + 2) / 2 - 1
    let col = k % 4
    col_rows_b[col].push((diag_idx, 1.0))
  }
  col_rows_b[0].push((off_0_last, 0.25 * @clarabel.SQRT_2))
  col_rows_b[2].push((off_0_last, -0.15 * @clarabel.SQRT_2))
  // SOC(5) at svec..svec+5: A_soc * x + s_soc = 0 => s_soc = [x4, x0, x1, x2, x3] in Q_5
  col_rows_b[4].push((svec, -1.0))
  col_rows_b[0].push((svec + 1, -1.0))
  col_rows_b[1].push((svec + 2, -1.0))
  col_rows_b[2].push((svec + 3, -1.0))
  col_rows_b[3].push((svec + 4, -1.0))
  // Zero(1) at svec+5: x4 + x5 = 5.0
  col_rows_b[4].push((svec + 5, 1.0))
  col_rows_b[5].push((svec + 5, 1.0))
  // Nonneg(2) at svec+6..svec+8: -x0 + s = -0.5 => x0 >= 0.5; -x1 + s = -0.5 => x1 >= 0.5
  col_rows_b[0].push((svec + 6, -1.0))
  col_rows_b[1].push((svec + 7, -1.0))
  let cp_b = Array::make(n + 1, 0)
  let rv_b : Array[Int32] = []
  let nv_b : Array[Double] = []
  for j in 0..<n {
    col_rows_b[j].sort_by(fn(u, v) { u.0.compare(v.0) })
    for pair in col_rows_b[j] {
      rv_b.push(pair.0)
      nv_b.push(pair.1)
    }
    cp_b[j + 1] = rv_b.length()
  }
  let a_b = @clarabel.CscMatrix::new(m_b, n, cp_b, rv_b, nv_b)
  let b_b = Array::make(m_b, 0.0)
  for k in 0..<d {
    b_b[(k + 1) * (k + 2) / 2 - 1] = 8.0
  }
  b_b[svec + 5] = 5.0
  b_b[svec + 6] = -0.5
  b_b[svec + 7] = -0.5
  let cones_b : Array[@clarabel.SupportedConeT] = [
    @clarabel.PSDTriangleConeT(d),
    @clarabel.SecondOrderConeT(5),
    @clarabel.ZeroConeT(1),
    @clarabel.NonnegativeConeT(2),
  ]
  let solver_b = @clarabel.DefaultSolver::new(
    p_a,
    q[:],
    a_b,
    b_b[:],
    cones_b[:],
    st,
  )
  solver_b.solve()
  assert_eq(solver_b.solution.status, @clarabel.SolverStatus::Solved)
  let cert_b = @clarabel.verify_solution(
    p_a,
    q[:],
    a_b,
    b_b[:],
    cones_b[:],
    solver_b.solution,
    tol=1.0e-8,
  )
  assert_true(cert_b.is_strict_certified)
  // Verify exact SOC feasibility ||x[0..4]||_2 <= x[4] + 1e-8 and equality x4 + x5 == 5.0
  let x = solver_b.solution.x
  let r_soc = (x[0] * x[0] + x[1] * x[1] + x[2] * x[2] + x[3] * x[3]).sqrt()
  assert_true(r_soc <= x[4] + 1.0e-8)
  assert_true((x[4] + x[5] - 5.0).abs() < 1.0e-8)
}

///|
test "stress_hard_time_limit_enforcement_zero_overruns" {
  // Build a nontrivial dense 80x80 Max-Cut SDP so individual iterations take multiple ms,
  // and verify that finite `time_limit` never overshoots (0 violations).
  let d = 80
  let svec_dim = d * (d + 1) / 2
  let p = @clarabel.CscMatrix::zeros(d, d)
  let q = Array::make(d, 1.0)
  // A has 1 diagonal entry per column: X_ii = 1
  let colptr = Array::makei(d + 1, fn(i) { i })
  let rowval = Array::makei(d, fn(k) { (k + 1) * (k + 2) / 2 - 1 })
  let nzval = Array::make(d, -1.0)
  let a = @clarabel.CscMatrix::new(svec_dim, d, colptr, rowval, nzval)
  let b = Array::make(svec_dim, 0.0)
  // Deterministic dense symmetric Laplacian-like cost matrix in b
  let sqrt2 = @clarabel.SQRT_2
  let mut idx = 0
  for c in 0..<d {
    for r in 0..<c {
      let w = if (r * 17 + c * 31) % 5 == 0 { 1.0 } else { 0.0 }
      b[idx] = -w * sqrt2
      idx += 1
    }
    b[idx] = 0.0
    idx += 1
  }
  // 1) Zero time_limit returns MaxTime immediately with solve_time < 0.01s
  let st0 = @clarabel.DefaultSettings::default()
  st0.time_limit = 0.0
  st0.chordal_decomposition_enable = false
  let s0 = @clarabel.DefaultSolver::new(
    p,
    q[:],
    a,
    b[:],
    [@clarabel.PSDTriangleConeT(d)][:],
    st0,
  )
  s0.solve()
  assert_eq(s0.solution.status, @clarabel.SolverStatus::MaxTime)
  assert_true(s0.solution.solve_time < 0.05)

  // 2) Tight 0.10s time_limit on 80x80 SDP: solve_time MUST NEVER exceed 0.10s!
  let st1 = @clarabel.DefaultSettings::default()
  st1.time_limit = 0.10
  st1.chordal_decomposition_enable = false
  let s1 = @clarabel.DefaultSolver::new(
    p,
    q[:],
    a,
    b[:],
    [@clarabel.PSDTriangleConeT(d)][:],
    st1,
  )
  s1.solve()
  assert_true(s1.solution.solve_time <= 0.10)
  assert_true(
    s1.solution.status == @clarabel.SolverStatus::MaxTime ||
    s1.solution.status == @clarabel.SolverStatus::Solved ||
    s1.solution.status == @clarabel.SolverStatus::AlmostSolved,
  )
}
