///|
/// Unit and integration tests for independent primal-dual certificate verification
/// and all-7-cone primal/dual membership auditing.

///|
test "diagnostics_cone_membership_all_seven_cones" {
  // 1. ZeroConeT
  assert_eq(
    @clarabel.cone_primal_violation(@clarabel.ZeroConeT(2), [0.0, 0.0][:]),
    0.0,
  )
  assert_true(
    @clarabel.cone_primal_violation(@clarabel.ZeroConeT(2), [0.0, -0.25][:]) ==
    0.25,
  )
  assert_eq(
    @clarabel.cone_dual_violation(@clarabel.ZeroConeT(2), [-10.0, 42.0][:]),
    0.0,
  )

  // 2. NonnegativeConeT
  assert_eq(
    @clarabel.cone_primal_violation(
      @clarabel.NonnegativeConeT(3),
      [0.0, 1.0, 5.0][:],
    ),
    0.0,
  )
  assert_true(
    (@clarabel.cone_primal_violation(
      @clarabel.NonnegativeConeT(3),
      [1.0, -0.4, -0.1][:],
    ) -
    0.4).abs() <=
    1.0e-15,
  )
  assert_true(
    (@clarabel.cone_dual_violation(
      @clarabel.NonnegativeConeT(2),
      [-0.7, 2.0][:],
    ) -
    0.7).abs() <=
    1.0e-15,
  )

  // 3. SecondOrderConeT
  assert_eq(
    @clarabel.cone_primal_violation(
      @clarabel.SecondOrderConeT(3),
      [5.0, 3.0, 4.0][:],
    ),
    0.0,
  )
  assert_true(
    (@clarabel.cone_primal_violation(
      @clarabel.SecondOrderConeT(3),
      [4.0, 3.0, 4.0][:],
    ) -
    1.0).abs() <=
    1.0e-12,
  )
  assert_eq(
    @clarabel.cone_dual_violation(@clarabel.SecondOrderConeT(1), [0.0][:]),
    0.0,
  )
  assert_true(
    (@clarabel.cone_dual_violation(@clarabel.SecondOrderConeT(1), [-0.5][:]) -
    0.5).abs() <=
    1.0e-12,
  )

  // 4. ExponentialConeT (interior, closure boundary, and violated points)
  assert_eq(
    @clarabel.cone_primal_violation(
      @clarabel.ExponentialConeT,
      [1.0, 1.0, @math.exp(1.0) + 0.1][:],
    ),
    0.0,
  )
  assert_eq(
    @clarabel.cone_primal_violation(
      @clarabel.ExponentialConeT,
      [-2.0, 0.0, 0.0][:],
    ),
    0.0,
  )
  assert_true(
    @clarabel.cone_primal_violation(
      @clarabel.ExponentialConeT,
      [2.0, 1.0, 1.0][:],
    ) >
    1.0,
  )
  assert_true(
    @clarabel.cone_primal_violation(
      @clarabel.ExponentialConeT,
      [0.0, -0.5, 1.0][:],
    ) >=
    0.5,
  )
  assert_eq(
    @clarabel.cone_dual_violation(
      @clarabel.ExponentialConeT,
      [-1.0, 0.0, @math.exp(-1.0) + 1.0e-6][:],
    ),
    0.0,
  )
  assert_eq(
    @clarabel.cone_dual_violation(
      @clarabel.ExponentialConeT,
      [0.0, 1.0, 2.0][:],
    ),
    0.0,
  )
  assert_true(
    @clarabel.cone_dual_violation(
      @clarabel.ExponentialConeT,
      [0.5, 1.0, 2.0][:],
    ) >=
    0.5,
  )

  // 5. PowerConeT(0.5)
  assert_eq(
    @clarabel.cone_primal_violation(
      @clarabel.PowerConeT(0.5),
      [4.0, 9.0, 6.0][:],
    ),
    0.0,
  )
  assert_true(
    (@clarabel.cone_primal_violation(
      @clarabel.PowerConeT(0.5),
      [4.0, 9.0, 7.5][:],
    ) -
    1.5).abs() <=
    1.0e-12,
  )
  // Dual K*(0.5): (u/0.5)^0.5 * (v/0.5)^0.5 = 2 * sqrt(u*v) >= |w|
  assert_eq(
    @clarabel.cone_dual_violation(@clarabel.PowerConeT(0.5), [1.0, 4.0, 4.0][:]),
    0.0,
  )
  assert_true(
    (@clarabel.cone_dual_violation(
      @clarabel.PowerConeT(0.5),
      [1.0, 4.0, 5.0][:],
    ) -
    1.0).abs() <=
    1.0e-12,
  )

  // 6. GenPowerConeT([0.5, 0.5], 2)
  let gpc = @clarabel.GenPowerConeT([0.5, 0.5], 2)
  assert_eq(@clarabel.cone_primal_violation(gpc, [4.0, 9.0, 3.0, 4.0][:]), 0.0)
  assert_true(
    (@clarabel.cone_primal_violation(gpc, [4.0, 9.0, 6.0, 8.0][:]) - 4.0).abs() <=
    1.0e-12,
  )
  assert_eq(@clarabel.cone_dual_violation(gpc, [1.0, 4.0, 3.0, 0.0][:]), 0.0)
  assert_true(
    (@clarabel.cone_dual_violation(gpc, [1.0, 4.0, 5.0, 0.0][:]) - 1.0).abs() <=
    1.0e-12,
  )

  // 7. PSDTriangleConeT(2): svec = [a00, sqrt(2)*a01, a11]
  // [[2, 1], [1, 2]] has eigenvalues 1, 3 -> PSD
  assert_eq(
    @clarabel.cone_primal_violation(
      @clarabel.PSDTriangleConeT(2),
      [2.0, @clarabel.SQRT_2, 2.0][:],
    ),
    0.0,
  )
  // [[1, 2], [2, 1]] has eigenvalues -1, 3 -> violation == 1.0
  assert_true(
    (@clarabel.cone_primal_violation(
      @clarabel.PSDTriangleConeT(2),
      [1.0, 2.0 * @clarabel.SQRT_2, 1.0][:],
    ) -
    1.0).abs() <=
    1.0e-10,
  )
}

///|
test "diagnostics_verify_unified_all_seven_cones_and_detect_corruption" {
  // Build a single conic optimization problem using all 7 cone types simultaneously via ProblemBuilder:
  // Variables x[0..14]:
  //   x0, x1: QP + ZeroCone + NonnegativeCone
  //   x2, x3, x4: SOCP (x2 >= ||(x3, x4)||_2)
  //   x5, x6, x7: ExponentialCone (x6 * exp(x5 / x6) <= x7)
  //   x8, x9, x10: PowerCone(0.6) (x8^0.6 * x9^0.4 >= |x10|)
  //   x11, x12, x13, x14: GenPowerCone([0.5, 0.5], 2)
  //   x15, x16, x17: PSDTriangleCone(2) ([[x15, x16/sqrt2], [x16/sqrt2, x17]] >= 0)
  let pb = @clarabel.ProblemBuilder::new(18)
  pb.add_quad_term(0, 0, 2.0)
  pb.add_quad_term(1, 1, 2.0)
  pb.set_linear_term(0, -2.0)
  pb.set_linear_term(1, -1.0)
  pb.set_linear_term(2, 1.0) // min t in SOC
  pb.set_linear_term(5, -1.0) // max x in ExpCone
  pb.set_linear_term(10, -1.0) // max z in PowerCone
  pb.set_linear_term(13, -1.0) // max r0 in GenPowerCone
  pb.set_linear_term(14, -0.5) // max r1 in GenPowerCone
  pb.set_linear_term(15, 1.0) // min trace(X) in PSD
  pb.set_linear_term(17, 1.0)

  // 1. ZeroConeT: x0 + x1 == 1, x3 == 0.6, x4 == 0.8, x6 == 1, x7 == e^2,
  //               x8 + x9 == 2, x11 == 2, x12 == 2, x16 == sqrt(2)
  pb.add_eq_constraint([(0, 1.0), (1, 1.0)][:], 1.0)
  pb.add_eq_constraint([(3, 1.0)][:], 0.6)
  pb.add_eq_constraint([(4, 1.0)][:], 0.8)
  pb.add_eq_constraint([(6, 1.0)][:], 1.0)
  pb.add_eq_constraint([(7, 1.0)][:], @math.exp(2.0))
  pb.add_eq_constraint([(8, 1.0), (9, 1.0)][:], 2.0)
  pb.add_eq_constraint([(11, 1.0)][:], 2.0)
  pb.add_eq_constraint([(12, 1.0)][:], 2.0)
  pb.add_eq_constraint([(16, 1.0)][:], @clarabel.SQRT_2)

  // 2. NonnegativeConeT: x0 >= 0, x1 >= 0
  pb.add_ge_constraint([(0, 1.0)][:], 0.0)
  pb.add_ge_constraint([(1, 1.0)][:], 0.0)

  // 3. SecondOrderConeT(3): s = [x2, x3, x4] in SOC
  pb.add_cone_block(
    [[(2, -1.0)], [(3, -1.0)], [(4, -1.0)]][:],
    [0.0, 0.0, 0.0][:],
    @clarabel.SecondOrderConeT(3),
  )
  // 4. ExponentialConeT: s = [x5, x6, x7] in K_exp
  pb.add_cone_block(
    [[(5, -1.0)], [(6, -1.0)], [(7, -1.0)]][:],
    [0.0, 0.0, 0.0][:],
    @clarabel.ExponentialConeT,
  )
  // 5. PowerConeT(0.6): s = [x8, x9, x10] in K_pow(0.6)
  pb.add_cone_block(
    [[(8, -1.0)], [(9, -1.0)], [(10, -1.0)]][:],
    [0.0, 0.0, 0.0][:],
    @clarabel.PowerConeT(0.6),
  )
  // 6. GenPowerConeT([0.5, 0.5], 2): s = [x11, x12, x13, x14] in K_gpow
  pb.add_cone_block(
    [[(11, -1.0)], [(12, -1.0)], [(13, -1.0)], [(14, -1.0)]][:],
    [0.0, 0.0, 0.0, 0.0][:],
    @clarabel.GenPowerConeT([0.5, 0.5], 2),
  )
  // 7. PSDTriangleConeT(2): s = [x15, x16, x17] in S_+^2
  pb.add_cone_block(
    [[(15, -1.0)], [(16, -1.0)], [(17, -1.0)]][:],
    [0.0, 0.0, 0.0][:],
    @clarabel.PSDTriangleConeT(2),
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

  let cert = @clarabel.verify_solution(
    p,
    q[:],
    a,
    b[:],
    cones[:],
    solver.solution,
  )
  assert_true(cert.is_certified)
  assert_eq(cert.cone_reports.length(), 7)
  assert_true(cert.primal_residual_rel <= 1.0e-7)
  assert_true(cert.dual_residual_rel <= 1.0e-7)
  assert_true(cert.duality_gap_rel <= 1.0e-7)
  assert_true(cert.max_primal_cone_violation <= 1.0e-7)
  assert_true(cert.max_dual_cone_violation <= 1.0e-7)
  for cr in cert.cone_reports {
    assert_true(cr.primal_feasible)
    assert_true(cr.dual_feasible)
  }
  assert_true(cert.summary().contains("CERTIFIED"))

  // Corrupt solution slack to violate PSD cone and confirm verifier rejects it
  let bad_sol : @clarabel.DefaultSolution = {
    x: solver.solution.x.copy(),
    z: solver.solution.z.copy(),
    s: solver.solution.s.copy(),
    status: solver.solution.status,
    obj_val: solver.solution.obj_val,
    obj_val_dual: solver.solution.obj_val_dual,
    solve_time: solver.solution.solve_time,
    iterations: solver.solution.iterations,
    r_prim: solver.solution.r_prim,
    r_dual: solver.solution.r_dual,
  }
  let m_last = bad_sol.s.length() - 1
  bad_sol.s[m_last] = -2.0 // breaks PSD cone and primal feasibility
  let bad_cert = @clarabel.verify_solution(p, q[:], a, b[:], cones[:], bad_sol)
  assert_false(bad_cert.is_certified)
  assert_true(bad_cert.max_primal_cone_violation > 1.0)
  assert_true(bad_cert.summary().contains("UNVERIFIED"))
}

///|
test "diagnostics_verify_farkas_infeasibility_and_presolved_bounds" {
  // 1. Primal infeasible LP: x0 >= 1 and x0 <= 0
  let pb_pi = @clarabel.ProblemBuilder::new(1)
  pb_pi.set_linear_term(0, 1.0)
  pb_pi.add_ge_constraint([(0, 1.0)][:], 1.0)
  pb_pi.add_le_constraint([(0, 1.0)][:], 0.0)
  let (p1, q1, a1, b1, c1) = pb_pi.build()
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
  let cert_pi = @clarabel.verify_solution(
    p1,
    q1[:],
    a1,
    b1[:],
    c1[:],
    s1.solution,
  )
  assert_true(cert_pi.is_certified)
  assert_true(cert_pi.infeasibility_residual <= 1.0e-7)
  assert_true(cert_pi.max_dual_cone_violation <= 1.0e-7)

  // 2. Dual infeasible (unbounded) LP: min -x0 s.t. x0 >= 0
  let pb_di = @clarabel.ProblemBuilder::new(1)
  pb_di.set_linear_term(0, -1.0)
  pb_di.add_ge_constraint([(0, 1.0)][:], 0.0)
  let (p2, q2, a2, b2, c2) = pb_di.build()
  let s2 = @clarabel.DefaultSolver::new(
    p2,
    q2[:],
    a2,
    b2[:],
    c2[:],
    @clarabel.DefaultSettings::default(),
  )
  s2.solve()
  assert_eq(s2.solution.status, @clarabel.SolverStatus::DualInfeasible)
  let cert_di = @clarabel.verify_solution(
    p2,
    q2[:],
    a2,
    b2[:],
    c2[:],
    s2.solution,
  )
  assert_true(cert_di.is_certified)
  assert_true(cert_di.infeasibility_residual <= 1.0e-7)
  assert_true(cert_di.max_primal_cone_violation <= 1.0e-7)

  // 3. Presolved problem with unbounded nonnegative RHS (1.0e25)
  let pb_pre = @clarabel.ProblemBuilder::new(2)
  pb_pre.add_quad_term(0, 0, 2.0)
  pb_pre.add_quad_term(1, 1, 2.0)
  pb_pre.set_q([-2.0, -4.0][:])
  pb_pre.add_le_constraint([(0, 1.0)][:], 1.0e25) // presolved away
  pb_pre.add_le_constraint([(0, 1.0), (1, 1.0)][:], 2.0)
  let (p3, q3, a3, b3, c3) = pb_pre.build()
  let s3 = @clarabel.DefaultSolver::new(
    p3,
    q3[:],
    a3,
    b3[:],
    c3[:],
    @clarabel.DefaultSettings::default(),
  )
  s3.solve()
  assert_eq(s3.solution.status, @clarabel.SolverStatus::Solved)
  let cert_pre = @clarabel.verify_solution(
    p3,
    q3[:],
    a3,
    b3[:],
    c3[:],
    s3.solution,
  )
  assert_true(cert_pre.is_certified)
}

///|
test "diagnostics_adversarial_farkas_scale_attack_rejected" {
  // Exact 1D feasible LP counterexample: A = [0], b = [1], K = R+, P = 0, q = 0.
  // Feasible with s = 1, yet a tiny wrong-sign candidate z = -1e-8 satisfies
  // b^T z = -1e-8 < 0 and A^T z = 0; without unified normalization z_hat = z / (-b^T z),
  // an unscaled cone check d_inf(z, R+) = 1e-8 <= 1e-6 would falsely certify PrimalInfeasible!
  let p = @clarabel.CscMatrix::zeros(1, 1)
  let q = [0.0]
  let a = @clarabel.CscMatrix::zeros(1, 1)
  let b = [1.0]
  let cones = [@clarabel.NonnegativeConeT(1)]
  let fake_scales = [-1.0e-8, -1.0e-12, -1.0e-6, -1.0e-3, -1.0]
  for zv in fake_scales {
    let fake_sol = @clarabel.DefaultSolution::new(1, 1)
    fake_sol.status = @clarabel.SolverStatus::PrimalInfeasible
    fake_sol.z[0] = zv
    let cert = @clarabel.verify_solution(p, q[:], a, b[:], cones[:], fake_sol)
    assert_false(cert.is_certified)
  }

  // Mirror DualInfeasible attack on bounded LP: min x s.t. x >= 0 (A = [-1], b = [0])
  let a_ge = @clarabel.CscMatrix::new(1, 1, [0, 1], [0], [-1.0])
  let fake_di = @clarabel.DefaultSolution::new(1, 1)
  fake_di.status = @clarabel.SolverStatus::DualInfeasible
  fake_di.x[0] = -1.0e-8
  fake_di.s[0] = -1.0e-8
  let cert_di = @clarabel.verify_solution(
    p,
    [1.0][:],
    a_ge,
    [0.0][:],
    cones[:],
    fake_di,
  )
  assert_false(cert_di.is_certified)

  // Valid Farkas certificate on truly infeasible 0*x + s = -1, s >= 0 must remain
  // scale-invariant across 1e-40 .. 1e+40
  let valid_scales = [1.0e-40, 1.0e-12, 1.0, 1.0e12, 1.0e40]
  for zv in valid_scales {
    let ok_sol = @clarabel.DefaultSolution::new(1, 1)
    ok_sol.status = @clarabel.SolverStatus::PrimalInfeasible
    ok_sol.z[0] = zv
    let cert_ok = @clarabel.verify_solution(
      p,
      q[:],
      a,
      [-1.0][:],
      cones[:],
      ok_sol,
    )
    assert_true(cert_ok.is_certified)
  }

  // Data-scale Farkas attacks (v0.9.1 hardening):
  // 1) Feasible 1D LP: 0*x + s = 1e8, s >= 0; fake ray z = -1e-8 gives delta = -b^T z = 1.0,
  //    so z_hat == -1e-8 slips past unit-margin check alone, but ray-relative d(z, R+)/||z||_inf = 1.0 rejects it!
  let fake_bigb = @clarabel.DefaultSolution::new(1, 1)
  fake_bigb.status = @clarabel.SolverStatus::PrimalInfeasible
  fake_bigb.z[0] = -1.0e-8
  let cert_bigb = @clarabel.verify_solution(
    p,
    q[:],
    a,
    [1.0e8][:],
    cones[:],
    fake_bigb,
  )
  assert_false(cert_bigb.is_certified)

  // 2) Feasible 1D equality LP: 1*x + s = 1e8, s in {0}; fake ray z = -1e-8 gives delta = 1.0,
  //    dual cone is R (0 violation), ||A^T z_hat|| = 1e-8 <= 1e-6, but ||A^T z|| / (||A||_max ||z||) = 1.0 rejects it!
  let a_one = @clarabel.CscMatrix::new(1, 1, [0, 1], [0], [1.0])
  let fake_eq_bigb = @clarabel.DefaultSolution::new(1, 1)
  fake_eq_bigb.status = @clarabel.SolverStatus::PrimalInfeasible
  fake_eq_bigb.z[0] = -1.0e-8
  let cert_eq_bigb = @clarabel.verify_solution(
    p,
    q[:],
    a_one,
    [1.0e8][:],
    [@clarabel.ZeroConeT(1)][:],
    fake_eq_bigb,
  )
  assert_false(cert_eq_bigb.is_certified)

  // 3) Data-scale DualInfeasible attack on bounded LP: min 1e8 x s.t. x >= 0; fake ray x=-1e-8, s=-1e-8
  let fake_di_bigq = @clarabel.DefaultSolution::new(1, 1)
  fake_di_bigq.status = @clarabel.SolverStatus::DualInfeasible
  fake_di_bigq.x[0] = -1.0e-8
  fake_di_bigq.s[0] = -1.0e-8
  let cert_di_bigq = @clarabel.verify_solution(
    p,
    [1.0e8][:],
    a_ge,
    [0.0][:],
    cones[:],
    fake_di_bigq,
  )
  assert_false(cert_di_bigq.is_certified)

  // 4) Data-scale DualInfeasible attack on strongly convex QP: min 0.5 x^2 + 1e8 x; fake ray x=-1e-8
  let p_one = @clarabel.CscMatrix::new(1, 1, [0, 1], [0], [1.0])
  let a_empty = @clarabel.CscMatrix::zeros(0, 1)
  let fake_di_qp = @clarabel.DefaultSolution::new(1, 0)
  fake_di_qp.status = @clarabel.SolverStatus::DualInfeasible
  fake_di_qp.x[0] = -1.0e-8
  let cert_di_qp = @clarabel.verify_solution(
    p_one,
    [1.0e8][:],
    a_empty,
    [][:],
    [][:],
    fake_di_qp,
  )
  assert_false(cert_di_qp.is_certified)

  // 5) Genuine large-b PrimalInfeasible LP: 0*x + s = -1e8, s >= 0 with valid ray z = 1e-8 MUST PASS
  let ok_bigb = @clarabel.DefaultSolution::new(1, 1)
  ok_bigb.status = @clarabel.SolverStatus::PrimalInfeasible
  ok_bigb.z[0] = 1.0e-8
  let cert_ok_bigb = @clarabel.verify_solution(
    p,
    q[:],
    a,
    [-1.0e8][:],
    cones[:],
    ok_bigb,
  )
  assert_true(cert_ok_bigb.is_certified)

  // 6) Multi-coordinate redundant-row Farkas attack (v0.11.0 hardening):
  //    Feasible LP: A = [[1], [0]], b = [1e8, 0], K = {0}^2 (x = 1e8, s = 0 is feasible!).
  //    Fake ray z = [-1e-8, 1]: delta = 1, ||A^T z||/(||A||_max ||z||_inf) = 1e-8 <= 1e-6,
  //    BUT column-wise cancellation rho_0 = |(A^T z)_0| / (|A|^T |z|)_0 = 1.0 rejects it!
  let a_red = @clarabel.CscMatrix::new(2, 1, [0, 1], [0], [1.0])
  let fake_red = @clarabel.DefaultSolution::new(1, 2)
  fake_red.status = @clarabel.SolverStatus::PrimalInfeasible
  fake_red.z[0] = -1.0e-8
  fake_red.z[1] = 1.0
  let cert_red = @clarabel.verify_solution(
    p,
    q[:],
    a_red,
    [1.0e8, 0.0][:],
    [@clarabel.ZeroConeT(2)][:],
    fake_red,
  )
  assert_false(cert_red.is_certified)
  assert_false(cert_red.is_strict_certified)

  // 7) Cross-coordinate scale masking on Solved solution (v0.11.0 componentwise backward error):
  //    A = I_2, b = [1e8, 1], K = {0}^2; candidate x = [1e8, 0] violates row 1 by 100%,
  //    so global r_prim_rel = 1e-8 <= 1e-6, BUT eta_p = 1.0 at row 1 -> is_strict_certified = false!
  let p2 = @clarabel.CscMatrix::zeros(2, 2)
  let a_i2 = @clarabel.CscMatrix::new(2, 2, [0, 1, 2], [0, 1], [1.0, 1.0])
  let bad_comp = @clarabel.DefaultSolution::new(2, 2)
  bad_comp.status = @clarabel.SolverStatus::Solved
  bad_comp.x[0] = 1.0e8
  bad_comp.x[1] = 0.0
  let cert_comp = @clarabel.verify_solution(
    p2,
    [0.0, 0.0][:],
    a_i2,
    [1.0e8, 1.0][:],
    [@clarabel.ZeroConeT(2)][:],
    bad_comp,
  )
  assert_true(cert_comp.componentwise_primal_err >= 0.99)
  assert_eq(cert_comp.worst_primal_row, 1)
  assert_false(cert_comp.is_strict_certified)

  // 8) Counterexample C — Intra-Nonneg-block projected-margin destruction (v0.12.0 hardening):
  //    Feasible LP: A = [0, 1, -1]^T, b = [1e9, 0, 0]^T, K = R+^3 (x=0, s=[1e9,0,0] is feasible!).
  //    Fake ray z = (-1e-9, 1, 1)^T has -b^T z = 1, A^T z = 0, d_inf(z, R+^3)/||z||_inf = 1e-9,
  //    YET projecting z -> z_+ = (0, 1, 1)^T destroys 100% of the Farkas margin (-b^T z_+ = 0)!
  //    Must be rejected identically for NonnegativeConeT(3) AND 3 x NonnegativeConeT(1)!
  let a_c = @clarabel.CscMatrix::new(3, 1, [0, 2], [1, 2], [1.0, -1.0])
  let fake_c = @clarabel.DefaultSolution::new(1, 3)
  fake_c.status = @clarabel.SolverStatus::PrimalInfeasible
  fake_c.z[0] = -1.0e-9
  fake_c.z[1] = 1.0
  fake_c.z[2] = 1.0
  let cert_c_grp = @clarabel.verify_solution(
    p,
    q[:],
    a_c,
    [1.0e9, 0.0, 0.0][:],
    [@clarabel.NonnegativeConeT(3)][:],
    fake_c,
  )
  let cert_c_spl = @clarabel.verify_solution(
    p,
    q[:],
    a_c,
    [1.0e9, 0.0, 0.0][:],
    [
      @clarabel.NonnegativeConeT(1),
      @clarabel.NonnegativeConeT(1),
      @clarabel.NonnegativeConeT(1),
    ][:],
    fake_c,
  )
  assert_false(cert_c_grp.is_certified)
  assert_false(cert_c_spl.is_certified)

  // 9) Counterexample D — A-weighted negative-Nonneg cancellation:
  //    Feasible LP: A = [1e9, 1]^T, b = [0, -1]^T, K = R+^2 (x=-1, s=[1e9, 0] is feasible!).
  //    Fake ray z = (-1e-9, 1)^T satisfies A^T z = 0, -b^T z = 1, YET A^T z_+ = 1 != 0!
  let a_d = @clarabel.CscMatrix::new(2, 1, [0, 2], [0, 1], [1.0e9, 1.0])
  let fake_d = @clarabel.DefaultSolution::new(1, 2)
  fake_d.status = @clarabel.SolverStatus::PrimalInfeasible
  fake_d.z[0] = -1.0e-9
  fake_d.z[1] = 1.0
  assert_false(
    @clarabel.verify_solution(
      p,
      q[:],
      a_d,
      [0.0, -1.0][:],
      [@clarabel.NonnegativeConeT(2)][:],
      fake_d,
    ).is_certified,
  )
  assert_false(
    @clarabel.verify_solution(
      p,
      q[:],
      a_d,
      [0.0, -1.0][:],
      [@clarabel.NonnegativeConeT(1), @clarabel.NonnegativeConeT(1)][:],
      fake_d,
    ).is_certified,
  )

  // 10) Symmetric DualInfeasible intra-Nonneg-block attack + split-cone invariance:
  //     Bounded LP: min -1e9 x s.t. x + s0 = 0, s0 >= 0, s1 >= 0; fake x = 1e-9, s = (-1e-9, 1)
  let a_di_nn = @clarabel.CscMatrix::new(2, 1, [0, 1], [0], [1.0])
  let fake_di_nn = @clarabel.DefaultSolution::new(1, 2)
  fake_di_nn.status = @clarabel.SolverStatus::DualInfeasible
  fake_di_nn.x[0] = 1.0e-9
  fake_di_nn.s[0] = -1.0e-9
  fake_di_nn.s[1] = 1.0
  assert_false(
    @clarabel.verify_solution(
      p,
      [-1.0e9][:],
      a_di_nn,
      [0.0, 0.0][:],
      [@clarabel.NonnegativeConeT(2)][:],
      fake_di_nn,
    ).is_certified,
  )
  assert_false(
    @clarabel.verify_solution(
      p,
      [-1.0e9][:],
      a_di_nn,
      [0.0, 0.0][:],
      [@clarabel.NonnegativeConeT(1), @clarabel.NonnegativeConeT(1)][:],
      fake_di_nn,
    ).is_certified,
  )

  // 11) Valid PrimalInfeasible ray with 1e-14 negative dust MUST PASS identically grouped & split!
  let ok_dust = @clarabel.DefaultSolution::new(1, 2)
  ok_dust.status = @clarabel.SolverStatus::PrimalInfeasible
  ok_dust.z[0] = 1.0
  ok_dust.z[1] = -1.0e-14
  let a_z2 = @clarabel.CscMatrix::zeros(2, 1)
  assert_true(
    @clarabel.verify_solution(
      p,
      q[:],
      a_z2,
      [-1.0, 0.0][:],
      [@clarabel.NonnegativeConeT(2)][:],
      ok_dust,
    ).is_strict_certified,
  )
  assert_true(
    @clarabel.verify_solution(
      p,
      q[:],
      a_z2,
      [-1.0, 0.0][:],
      [@clarabel.NonnegativeConeT(1), @clarabel.NonnegativeConeT(1)][:],
      ok_dust,
    ).is_strict_certified,
  )

  // 12) All-7-Cone Projected-Stationarity Farkas Counterexamples (M = 2^24):
  //     Exact feasible SOC(2) / SOC(3) counterexample: A = [M+1, -M]^T, b = [-1, 0]^T,
  //     fake ray z = [1, 1 + 2^-24]^T satisfies -b^T z = 1, A^T z = 0, d(z, Q_2) = 2^-24,
  //     YET A^T Pi_{Q_2}(z) = 1 + 2^-25 ~ 1.0 -> MUST BE REJECTED!
  let big_m = 16777216.0 // 2^24 exact in IEEE-754 f64
  let eps_m = 1.0 / big_m
  let a_soc2 = @clarabel.CscMatrix::new(2, 1, [0, 2], [0, 1], [
    big_m + 1.0,
    -big_m,
  ])
  let fake_soc2 = @clarabel.DefaultSolution::new(1, 2)
  fake_soc2.status = @clarabel.SolverStatus::PrimalInfeasible
  fake_soc2.z[0] = 1.0
  fake_soc2.z[1] = 1.0 + eps_m
  assert_false(
    @clarabel.verify_solution(
      p,
      q[:],
      a_soc2,
      [-1.0, 0.0][:],
      [@clarabel.SecondOrderConeT(2)][:],
      fake_soc2,
    ).is_certified,
  )
  let a_soc3 = @clarabel.CscMatrix::new(3, 1, [0, 2], [0, 1], [
    big_m + 1.0,
    -big_m,
  ])
  let fake_soc3 = @clarabel.DefaultSolution::new(1, 3)
  fake_soc3.status = @clarabel.SolverStatus::PrimalInfeasible
  fake_soc3.z[0] = 1.0
  fake_soc3.z[1] = 1.0 + eps_m
  fake_soc3.z[2] = 0.0
  assert_false(
    @clarabel.verify_solution(
      p,
      q[:],
      a_soc3,
      [-1.0, 0.0, 0.0][:],
      [@clarabel.SecondOrderConeT(3)][:],
      fake_soc3,
    ).is_certified,
  )
  //     PSD(2) scaled-matrix counterexample: z = [1, 0, -2^-24], A = [1, 0, 2^24]^T, b = [-1, 0, 0]^T
  let a_psd2 = @clarabel.CscMatrix::new(3, 1, [0, 2], [0, 2], [1.0, big_m])
  let fake_psd2 = @clarabel.DefaultSolution::new(1, 3)
  fake_psd2.status = @clarabel.SolverStatus::PrimalInfeasible
  fake_psd2.z[0] = 1.0
  fake_psd2.z[1] = 0.0
  fake_psd2.z[2] = -eps_m
  assert_false(
    @clarabel.verify_solution(
      p,
      q[:],
      a_psd2,
      [-1.0, 0.0, 0.0][:],
      [@clarabel.PSDTriangleConeT(2)][:],
      fake_psd2,
    ).is_certified,
  )
  //     PowerCone(0.5) & GenPowerCone([0.5, 0.5], 1) scaled-matrix counterexamples
  let a_pw = @clarabel.CscMatrix::new(3, 1, [0, 2], [0, 2], [
    2.0 * (big_m + 1.0),
    -big_m,
  ])
  let fake_pw = @clarabel.DefaultSolution::new(1, 3)
  fake_pw.status = @clarabel.SolverStatus::PrimalInfeasible
  fake_pw.z[0] = 0.5
  fake_pw.z[1] = 0.5
  fake_pw.z[2] = 1.0 + eps_m
  assert_false(
    @clarabel.verify_solution(
      p,
      q[:],
      a_pw,
      [-2.0, 0.0, 0.0][:],
      [@clarabel.PowerConeT(0.5)][:],
      fake_pw,
    ).is_certified,
  )
  assert_false(
    @clarabel.verify_solution(
      p,
      q[:],
      a_pw,
      [-2.0, 0.0, 0.0][:],
      [@clarabel.GenPowerConeT([0.5, 0.5], 1)][:],
      fake_pw,
    ).is_certified,
  )
  //     ExpCone scaled-matrix counterexample: z = [0, 1, -2^-24], A = [0, 1, 2^24]^T, b = [0, -1, 0]^T
  let a_ex = @clarabel.CscMatrix::new(3, 1, [0, 2], [1, 2], [1.0, big_m])
  let fake_ex = @clarabel.DefaultSolution::new(1, 3)
  fake_ex.status = @clarabel.SolverStatus::PrimalInfeasible
  fake_ex.z[0] = 0.0
  fake_ex.z[1] = 1.0
  fake_ex.z[2] = -eps_m
  assert_false(
    @clarabel.verify_solution(
      p,
      q[:],
      a_ex,
      [0.0, -1.0, 0.0][:],
      [@clarabel.ExponentialConeT][:],
      fake_ex,
    ).is_certified,
  )
}
