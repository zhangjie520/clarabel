///|
/// Full Clarabel.rs upstream Golden Test Suite (LP, QP, SOCP, Exponential Cone,
/// Power Cone, Generalized Power Cone, PSD/SDP Cone, Equilibration, Presolve,
/// Data Updating, JSON I/O including hs35.json, API checks, Callbacks).

///|
fn vdist(a : Array[Double], b : Array[Double]) -> Double {
  @clarabel.vec_dist(a[:], b[:])
}

///|
fn vneg(v : Array[Double]) -> Array[Double] {
  v.map(fn(x) { -x })
}

// =====================================================================
// 1. Basic LP Tests (upstream tests/basic_lp.rs)
// =====================================================================

///|
fn basic_lp_data() -> (
  @clarabel.CscMatrix,
  Array[Double],
  @clarabel.CscMatrix,
  Array[Double],
  Array[@clarabel.SupportedConeT],
) raise {
  let p = @clarabel.CscMatrix::zeros(3, 3)
  let i1 = @clarabel.CscMatrix::identity(3)
  let i2 = @clarabel.CscMatrix::identity(3)
  i2.negate()
  let a = i1.vcat(i2)
  a.scale(2.0)
  let c = [3.0, -2.0, 1.0]
  let b = Array::make(6, 1.0)
  let cones = [@clarabel.NonnegativeConeT(3), @clarabel.NonnegativeConeT(3)]
  (p, c, a, b, cones)
}

///|
test "test_lp_feasible" {
  let (p, c, a, b, cones) = basic_lp_data()
  let settings = @clarabel.DefaultSettings::default()
  let solver = @clarabel.DefaultSolver::new(
    p,
    c[:],
    a,
    b[:],
    cones[:],
    settings,
  )
  solver.solve()
  assert_eq(solver.solution.status, @clarabel.SolverStatus::Solved)
  assert_true(vdist(solver.solution.x, [-0.5, 0.5, -0.5]) <= 1.0e-8)
  assert_true((solver.solution.obj_val - -3.0).abs() <= 1.0e-8)
  assert_true((solver.solution.obj_val_dual - -3.0).abs() <= 1.0e-8)
}

///|
test "test_lp_primal_infeasible" {
  let (p, c, a, b, cones) = basic_lp_data()
  b[0] = -1.0
  b[3] = -1.0
  let settings = @clarabel.DefaultSettings::default()
  let solver = @clarabel.DefaultSolver::new(
    p,
    c[:],
    a,
    b[:],
    cones[:],
    settings,
  )
  solver.solve()
  assert_eq(solver.solution.status, @clarabel.SolverStatus::PrimalInfeasible)
  assert_true(solver.solution.obj_val.is_nan())
  assert_true(solver.solution.obj_val_dual.is_nan())
}

///|
test "test_lp_dual_infeasible" {
  let (p, _, a, b, cones) = basic_lp_data()
  a.nzval[1] = 1.0
  let c = [1.0, 0.0, 0.0]
  let settings = @clarabel.DefaultSettings::default()
  let solver = @clarabel.DefaultSolver::new(
    p,
    c[:],
    a,
    b[:],
    cones[:],
    settings,
  )
  solver.solve()
  assert_eq(solver.solution.status, @clarabel.SolverStatus::DualInfeasible)
  assert_true(solver.solution.obj_val.is_nan())
  assert_true(solver.solution.obj_val_dual.is_nan())
}

///|
test "test_lp_dual_infeasible_ill_cond" {
  let (p, _, a, b, cones) = basic_lp_data()
  a.nzval[0] = @clarabel.EPSILON
  a.nzval[1] = 0.0
  let c = [1.0, 0.0, 0.0]
  let settings = @clarabel.DefaultSettings::default()
  let solver = @clarabel.DefaultSolver::new(
    p,
    c[:],
    a,
    b[:],
    cones[:],
    settings,
  )
  solver.solve()
  assert_eq(solver.solution.status, @clarabel.SolverStatus::DualInfeasible)
  assert_true(solver.solution.obj_val.is_nan())
}

// =====================================================================
// 2. Basic QP Tests (upstream tests/basic_qp.rs)
// =====================================================================

///|
fn basic_qp_data() -> (
  @clarabel.CscMatrix,
  Array[Double],
  @clarabel.CscMatrix,
  Array[Double],
  Array[@clarabel.SupportedConeT],
) raise {
  let p = @clarabel.CscMatrix::new(2, 2, [0, 2, 4], [0, 1, 0, 1], [
    4.0, 1.0, 1.0, 2.0,
  ])
  let a_half = @clarabel.CscMatrix::new(3, 2, [0, 2, 4], [0, 1, 0, 2], [
    1.0, 1.0, 1.0, 1.0,
  ])
  let a1 = a_half.copy()
  a1.negate()
  let a = a1.vcat(a_half)
  let c = [1.0, 1.0]
  let b = [-1.0, 0.0, 0.0, 1.0, 0.7, 0.7]
  let cones = [@clarabel.NonnegativeConeT(3), @clarabel.NonnegativeConeT(3)]
  (p, c, a, b, cones)
}

///|
fn basic_qp_data_dual_inf() -> (
  @clarabel.CscMatrix,
  Array[Double],
  @clarabel.CscMatrix,
  Array[Double],
  Array[@clarabel.SupportedConeT],
) {
  let p = @clarabel.CscMatrix::new(2, 2, [0, 2, 4], [0, 1, 0, 1], [
    1.0, 1.0, 1.0, 1.0,
  ])
  let a = @clarabel.CscMatrix::new(2, 2, [0, 2, 3], [0, 1, 0], [1.0, 1.0, 1.0])
  let c = [1.0, -1.0]
  let b = [1.0, 1.0]
  let cones = [@clarabel.NonnegativeConeT(2)]
  (p, c, a, b, cones)
}

///|
test "test_qp_univariate" {
  let p = @clarabel.CscMatrix::identity(1)
  let c = [0.0]
  let a = @clarabel.CscMatrix::identity(1)
  let b = [1.0]
  let cones = [@clarabel.NonnegativeConeT(1)]
  let settings = @clarabel.DefaultSettings::default()
  let solver = @clarabel.DefaultSolver::new(
    p,
    c[:],
    a,
    b[:],
    cones[:],
    settings,
  )
  solver.solve()
  assert_eq(solver.solution.status, @clarabel.SolverStatus::Solved)
  assert_true(solver.solution.x[0].abs() <= 1.0e-6)
  assert_true(solver.solution.obj_val.abs() <= 1.0e-6)
  assert_true(solver.solution.obj_val_dual.abs() <= 1.0e-6)
}

///|
test "test_qp_feasible" {
  let (p, c, a, b, cones) = basic_qp_data()
  let settings = @clarabel.DefaultSettings::default()
  let solver = @clarabel.DefaultSolver::new(
    p,
    c[:],
    a,
    b[:],
    cones[:],
    settings,
  )
  solver.solve()
  assert_eq(solver.solution.status, @clarabel.SolverStatus::Solved)
  assert_true(vdist(solver.solution.x, [0.3, 0.7]) <= 1.0e-6)
  let refobj = 1.8800000298331538
  assert_true((solver.solution.obj_val - refobj).abs() <= 1.0e-6)
  assert_true((solver.solution.obj_val_dual - refobj).abs() <= 1.0e-6)
}

///|
test "test_qp_singleton_constraints" {
  let (p, c, a, b, cones) = basic_qp_data()
  let settings = @clarabel.DefaultSettings::default()
  let solver1 = @clarabel.DefaultSolver::new(
    p,
    c[:],
    a,
    b[:],
    cones[:],
    settings,
  )
  solver1.solve()
  let cones2 = Array::make(6, @clarabel.NonnegativeConeT(1))
  let solver2 = @clarabel.DefaultSolver::new(
    p,
    c[:],
    a,
    b[:],
    cones2[:],
    settings,
  )
  solver2.solve()
  let cones3 = Array::make(6, @clarabel.SecondOrderConeT(1))
  let solver3 = @clarabel.DefaultSolver::new(
    p,
    c[:],
    a,
    b[:],
    cones3[:],
    settings,
  )
  solver3.solve()
  assert_eq(solver1.solution.status, solver2.solution.status)
  assert_eq(solver1.solution.status, solver3.solution.status)
  assert_eq(solver1.solution.obj_val, solver2.solution.obj_val)
  assert_eq(solver1.solution.obj_val, solver3.solution.obj_val)
  assert_eq(solver1.solution.x, solver2.solution.x)
  assert_eq(solver1.solution.x, solver3.solution.x)
}

///|
test "test_qp_primal_infeasible" {
  let (p, c, a, b, cones) = basic_qp_data()
  b[0] = -1.0
  b[3] = -1.0
  let settings = @clarabel.DefaultSettings::default()
  let solver = @clarabel.DefaultSolver::new(
    p,
    c[:],
    a,
    b[:],
    cones[:],
    settings,
  )
  solver.solve()
  assert_eq(solver.solution.status, @clarabel.SolverStatus::PrimalInfeasible)
  assert_true(solver.solution.obj_val.is_nan())
  assert_true(solver.solution.obj_val_dual.is_nan())
}

///|
test "test_qp_dual_infeasible" {
  let (p, c, a, b, cones) = basic_qp_data_dual_inf()
  let settings = @clarabel.DefaultSettings::default()
  let solver = @clarabel.DefaultSolver::new(
    p,
    c[:],
    a,
    b[:],
    cones[:],
    settings,
  )
  solver.solve()
  assert_eq(solver.solution.status, @clarabel.SolverStatus::DualInfeasible)
  assert_true(solver.solution.obj_val.is_nan())
  assert_true(solver.solution.obj_val_dual.is_nan())
}

///|
test "test_qp_dual_infeasible_ill_cond" {
  let (p, c, _, _, _) = basic_qp_data_dual_inf()
  let a = @clarabel.CscMatrix::new(1, 2, [0, 1, 2], [0, 0], [1.0, 1.0])
  let cones = [@clarabel.NonnegativeConeT(1)]
  let b = [1.0]
  let settings = @clarabel.DefaultSettings::default()
  let solver = @clarabel.DefaultSolver::new(
    p,
    c[:],
    a,
    b[:],
    cones[:],
    settings,
  )
  solver.solve()
  assert_eq(solver.solution.status, @clarabel.SolverStatus::DualInfeasible)
  assert_true(solver.solution.obj_val.is_nan())
  assert_true(solver.solution.obj_val_dual.is_nan())
}

// =====================================================================
// 3. Basic SOCP Tests (upstream tests/basic_socp.rs)
// =====================================================================

///|
fn basic_socp_data() -> (
  @clarabel.CscMatrix,
  Array[Double],
  @clarabel.CscMatrix,
  Array[Double],
  Array[@clarabel.SupportedConeT],
) raise {
  let nzval = [
    1.4652521089139698, 0.6137176286085666, -1.1527861771130112, 0.6137176286085666,
    2.219109946678485, -1.4400420548730628, -1.1527861771130112, -1.4400420548730628,
    1.6014483534926371,
  ]
  let p = @clarabel.CscMatrix::new(
    3,
    3,
    [0, 3, 6, 9],
    [0, 1, 2, 0, 1, 2, 0, 1, 2],
    nzval,
  )
  let i1 = @clarabel.CscMatrix::identity(3)
  let i2 = @clarabel.CscMatrix::identity(3)
  i2.negate()
  let a_top = i1.vcat(i2)
  a_top.scale(2.0)
  let a = a_top.vcat(i1)
  let c = [0.1, -2.0, 1.0]
  let b = [1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 0.0, 0.0, 0.0]
  let cones = [
    @clarabel.NonnegativeConeT(3),
    @clarabel.NonnegativeConeT(3),
    @clarabel.SecondOrderConeT(3),
  ]
  (p, c, a, b, cones)
}

///|
test "test_socp_feasible" {
  let (p, c, a, b, cones) = basic_socp_data()
  let settings = @clarabel.DefaultSettings::default()
  let solver = @clarabel.DefaultSolver::new(
    p,
    c[:],
    a,
    b[:],
    cones[:],
    settings,
  )
  solver.solve()
  assert_eq(solver.solution.status, @clarabel.SolverStatus::Solved)
  assert_true(vdist(solver.solution.x, [-0.5, 0.435603, -0.245459]) <= 1.0e-4)
  assert_true((solver.solution.obj_val - -0.84590).abs() <= 1.0e-4)
  assert_true((solver.solution.obj_val_dual - -0.84590).abs() <= 1.0e-4)
}

///|
test "test_socp_feasible_sparse" {
  let (p, c, a, b, _) = basic_socp_data()
  let cones = [@clarabel.NonnegativeConeT(3), @clarabel.SecondOrderConeT(6)]
  let settings = @clarabel.DefaultSettings::default()
  let solver = @clarabel.DefaultSolver::new(
    p,
    c[:],
    a,
    b[:],
    cones[:],
    settings,
  )
  solver.solve()
  assert_eq(solver.solution.status, @clarabel.SolverStatus::Solved)
}

///|
test "test_socp_infeasible" {
  let (p, c, a, b, cones) = basic_socp_data()
  b[6] = -10.0
  let settings = @clarabel.DefaultSettings::default()
  let solver = @clarabel.DefaultSolver::new(
    p,
    c[:],
    a,
    b[:],
    cones[:],
    settings,
  )
  solver.solve()
  assert_eq(solver.solution.status, @clarabel.SolverStatus::PrimalInfeasible)
  assert_true(solver.solution.obj_val.is_nan())
  assert_true(solver.solution.obj_val_dual.is_nan())
}

// =====================================================================
// 4. Exponential Cone Tests (upstream tests/basic_expcone.rs)
// =====================================================================

///|
fn basic_expcone_data() -> (
  @clarabel.CscMatrix,
  Array[Double],
  @clarabel.CscMatrix,
  Array[Double],
  Array[@clarabel.SupportedConeT],
) raise {
  let p = @clarabel.CscMatrix::zeros(3, 3)
  let c = [-1.0, 0.0, 0.0]
  let a1 = @clarabel.CscMatrix::identity(3)
  a1.negate()
  let a2 = @clarabel.CscMatrix::new(2, 3, [0, 0, 1, 2], [0, 1], [1.0, 1.0])
  let a = a1.vcat(a2)
  let b = [0.0, 0.0, 0.0, 1.0, @math.exp(5.0)]
  let cones = [@clarabel.ExponentialConeT, @clarabel.ZeroConeT(2)]
  (p, c, a, b, cones)
}

///|
test "test_expcone_feasible" {
  let (p, c, a, b, cones) = basic_expcone_data()
  let settings = @clarabel.DefaultSettings::default()
  let solver = @clarabel.DefaultSolver::new(
    p,
    c[:],
    a,
    b[:],
    cones[:],
    settings,
  )
  solver.solve()
  assert_eq(solver.solution.status, @clarabel.SolverStatus::Solved)
  assert_true(vdist(solver.solution.x, [5.0, 1.0, @math.exp(5.0)]) <= 1.0e-6)
  assert_true((solver.info.cost_primal - -5.0).abs() <= 1.0e-6)
}

///|
test "test_expcone_primal_infeasible" {
  let (p, c, a, b, cones) = basic_expcone_data()
  b[4] = -1.0
  let settings = @clarabel.DefaultSettings::default()
  let solver = @clarabel.DefaultSolver::new(
    p,
    c[:],
    a,
    b[:],
    cones[:],
    settings,
  )
  solver.solve()
  assert_eq(solver.solution.status, @clarabel.SolverStatus::PrimalInfeasible)
}

///|
test "test_expcone_dual_infeasible" {
  let p = @clarabel.CscMatrix::zeros(3, 3)
  let c = [-1.0, 0.0, 0.0]
  let a = @clarabel.CscMatrix::identity(3)
  a.negate()
  let b = [0.0, 0.0, 0.0]
  let cones = [@clarabel.ExponentialConeT]
  let settings = @clarabel.DefaultSettings::default()
  let solver = @clarabel.DefaultSolver::new(
    p,
    c[:],
    a,
    b[:],
    cones[:],
    settings,
  )
  solver.solve()
  assert_eq(solver.solution.status, @clarabel.SolverStatus::DualInfeasible)
}

// =====================================================================
// 5. PowerCone & GenPowerCone Tests (upstream basic_powcone & basic_genpowcone)
// =====================================================================

///|
test "test_powcone" {
  let n = 6
  let p = @clarabel.CscMatrix::zeros(n, n)
  let c = [0.0, 0.0, -1.0, 0.0, 0.0, -1.0]
  let a1 = @clarabel.CscMatrix::identity(n)
  a1.negate()
  let a2 = @clarabel.CscMatrix::from_dense([
    [1.0, 2.0, 0.0, 3.0, 0.0, 0.0],
    [0.0, 0.0, 0.0, 0.0, 1.0, 0.0],
  ])
  let a = a1.vcat(a2)
  let b = [0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 3.0, 1.0]
  let cones = [
    @clarabel.PowerConeT(0.6),
    @clarabel.PowerConeT(0.1),
    @clarabel.ZeroConeT(2),
  ]
  let settings = @clarabel.DefaultSettings::default()
  let solver = @clarabel.DefaultSolver::new(
    p,
    c[:],
    a,
    b[:],
    cones[:],
    settings,
  )
  solver.solve()
  assert_eq(solver.solution.status, @clarabel.SolverStatus::Solved)
  assert_true((solver.info.cost_primal - -1.8458).abs() <= 1.0e-3)
}

///|
test "test_genpowcone" {
  let n = 6
  let p = @clarabel.CscMatrix::zeros(n, n)
  let c = [0.0, 0.0, -1.0, 0.0, 0.0, -1.0]
  let a1 = @clarabel.CscMatrix::identity(n)
  a1.negate()
  let a2 = @clarabel.CscMatrix::from_dense([
    [1.0, 2.0, 0.0, 3.0, 0.0, 0.0],
    [0.0, 0.0, 0.0, 0.0, 1.0, 0.0],
  ])
  let a = a1.vcat(a2)
  let b = [0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 3.0, 1.0]
  let cones = [
    @clarabel.GenPowerConeT([0.6, 0.4], 1),
    @clarabel.GenPowerConeT([0.1, 0.9], 1),
    @clarabel.ZeroConeT(2),
  ]
  let settings = @clarabel.DefaultSettings::default()
  let solver = @clarabel.DefaultSolver::new(
    p,
    c[:],
    a,
    b[:],
    cones[:],
    settings,
  )
  solver.solve()
  assert_eq(solver.solution.status, @clarabel.SolverStatus::Solved)
  assert_true((solver.info.cost_primal - -1.8458).abs() <= 1.0e-3)
}

// =====================================================================
// 6. SDP Tests (upstream tests/basic_sdp.rs)
// =====================================================================

///|
fn basic_sdp_data() -> (
  @clarabel.CscMatrix,
  Array[Double],
  @clarabel.CscMatrix,
  Array[Double],
  Array[@clarabel.SupportedConeT],
) {
  let p = @clarabel.CscMatrix::identity(6)
  let a = @clarabel.CscMatrix::identity(6)
  let c = Array::make(6, 0.0)
  let b = [-3.0, 1.0, 4.0, 1.0, 2.0, 5.0]
  let cones = [@clarabel.PSDTriangleConeT(3)]
  (p, c, a, b, cones)
}

///|
fn basic_sdp_solution() -> (Array[Double], Double) {
  let refsol = [
    -3.0729833267361095, 0.3696004167288786, -0.022226685581313674, 0.31441213129613066,
    -0.026739700851545107, -0.016084530571308823,
  ]
  let refobj = 4.840076866013861
  (refsol, refobj)
}

///|
test "test_sdp_feasible" {
  let (p, c, a, b, cones) = basic_sdp_data()
  let (refsol, refobj) = basic_sdp_solution()
  let settings = @clarabel.DefaultSettings::default()
  let solver = @clarabel.DefaultSolver::new(
    p,
    c[:],
    a,
    b[:],
    cones[:],
    settings,
  )
  solver.solve()
  assert_eq(solver.solution.status, @clarabel.SolverStatus::Solved)
  assert_true(vdist(solver.solution.x, refsol) <= 1.0e-6)
  assert_true((solver.info.cost_primal - refobj).abs() <= 1.0e-6)
}

///|
test "test_sdp_empty_cone" {
  let (p, c, a, b, cones) = basic_sdp_data()
  cones.push(@clarabel.PSDTriangleConeT(0))
  let (refsol, refobj) = basic_sdp_solution()
  let settings = @clarabel.DefaultSettings::default()
  let solver = @clarabel.DefaultSolver::new(
    p,
    c[:],
    a,
    b[:],
    cones[:],
    settings,
  )
  solver.solve()
  assert_eq(solver.solution.status, @clarabel.SolverStatus::Solved)
  assert_true(vdist(solver.solution.x, refsol) <= 1.0e-6)
  assert_true((solver.info.cost_primal - refobj).abs() <= 1.0e-6)
}

///|
test "test_sdp_primal_infeasible" {
  let (p, c, a, b, cones) = basic_sdp_data()
  let a2 = a.copy()
  a2.negate()
  let a_full = a.vcat(a2)
  let b_full = b.copy()
  for _ in 0..<b.length() {
    b_full.push(0.0)
  }
  cones.push(cones[0])
  let settings = @clarabel.DefaultSettings::default()
  let solver = @clarabel.DefaultSolver::new(
    p,
    c[:],
    a_full,
    b_full[:],
    cones[:],
    settings,
  )
  solver.solve()
  assert_eq(solver.solution.status, @clarabel.SolverStatus::PrimalInfeasible)
}

// =====================================================================
// 7. Eq Constrained & Unconstrained Tests
// =====================================================================

///|
fn eq_constrained_a1() -> @clarabel.CscMatrix {
  @clarabel.CscMatrix::new(2, 3, [0, 0, 2, 4], [0, 1, 0, 1], [
    1.0, 1.0, 1.0, -1.0,
  ])
}

///|
fn eq_constrained_a2() -> @clarabel.CscMatrix {
  @clarabel.CscMatrix::new(
    4,
    3,
    [0, 2, 6, 10],
    [2, 3, 0, 1, 2, 3, 0, 1, 2, 3],
    [1.0, 2.0, 1.0, 1.0, 2.0, -1.0, 1.0, -1.0, -1.0, 3.0],
  )
}

///|
test "test_eq_constrained_feasible" {
  let p = @clarabel.CscMatrix::identity(3)
  let c = [0.0, 0.0, 0.0]
  let a = eq_constrained_a1()
  let b = [2.0, 0.0]
  let cones = [@clarabel.ZeroConeT(2)]
  let settings = @clarabel.DefaultSettings::default()
  let solver = @clarabel.DefaultSolver::new(
    p,
    c[:],
    a,
    b[:],
    cones[:],
    settings,
  )
  solver.solve()
  assert_eq(solver.solution.status, @clarabel.SolverStatus::Solved)
  assert_true(vdist(solver.solution.x, [0.0, 1.0, 1.0]) <= 1.0e-6)
}

///|
test "test_eq_constrained_primal_infeasible" {
  let p = @clarabel.CscMatrix::identity(3)
  let c = [0.0, 0.0, 0.0]
  let a = eq_constrained_a2()
  let b = [1.0, 1.0, 1.0, 1.0]
  let cones = [@clarabel.ZeroConeT(4)]
  let settings = @clarabel.DefaultSettings::default()
  let solver = @clarabel.DefaultSolver::new(
    p,
    c[:],
    a,
    b[:],
    cones[:],
    settings,
  )
  solver.solve()
  assert_eq(solver.solution.status, @clarabel.SolverStatus::PrimalInfeasible)
}

///|
test "test_eq_constrained_dual_infeasible" {
  let p = @clarabel.CscMatrix::identity(3)
  p.nzval[0] = 0.0
  let c = [1.0, 1.0, 1.0]
  let a = eq_constrained_a1()
  let b = [2.0, 0.0]
  let cones = [@clarabel.ZeroConeT(2)]
  let settings = @clarabel.DefaultSettings::default()
  let solver = @clarabel.DefaultSolver::new(
    p,
    c[:],
    a,
    b[:],
    cones[:],
    settings,
  )
  solver.solve()
  assert_eq(solver.solution.status, @clarabel.SolverStatus::DualInfeasible)
}

///|
test "test_unconstrained_feasible" {
  let p = @clarabel.CscMatrix::identity(3)
  let c = [1.0, 2.0, -3.0]
  let a = @clarabel.CscMatrix::zeros(0, 3)
  let b : Array[Double] = []
  let cones : Array[@clarabel.SupportedConeT] = []
  let settings = @clarabel.DefaultSettings::default()
  let solver = @clarabel.DefaultSolver::new(
    p,
    c[:],
    a,
    b[:],
    cones[:],
    settings,
  )
  solver.solve()
  assert_eq(solver.solution.status, @clarabel.SolverStatus::Solved)
  assert_true(vdist(solver.solution.x, vneg(c)) <= 1.0e-6)
}

///|
test "test_unconstrained_dual_infeasible" {
  let p = @clarabel.CscMatrix::zeros(3, 3)
  let c = [1.0, 0.0, 0.0]
  let a = @clarabel.CscMatrix::zeros(0, 3)
  let b : Array[Double] = []
  let cones : Array[@clarabel.SupportedConeT] = []
  let settings = @clarabel.DefaultSettings::default()
  let solver = @clarabel.DefaultSolver::new(
    p,
    c[:],
    a,
    b[:],
    cones[:],
    settings,
  )
  solver.solve()
  assert_eq(solver.solution.status, @clarabel.SolverStatus::DualInfeasible)
}

// =====================================================================
// 8. Mixed Conic Tests (upstream tests/mixed_conic.rs)
// =====================================================================

///|
test "test_mixed_conic_feasible" {
  let n = 3
  let p = @clarabel.CscMatrix::identity(n)
  let c = [1.0, 1.0, 1.0]
  let id3 = @clarabel.CscMatrix::identity(n)
  let cones = [
    @clarabel.ZeroConeT(3),
    @clarabel.NonnegativeConeT(3),
    @clarabel.SecondOrderConeT(3),
    @clarabel.PowerConeT(0.5),
    @clarabel.ExponentialConeT,
  ]
  let a2 = id3.vcat(id3)
  let a4 = a2.vcat(a2)
  let a = a4.vcat(id3)
  let b = Array::make(5 * n, 0.0)
  let settings = @clarabel.DefaultSettings::default()
  let solver = @clarabel.DefaultSolver::new(
    p,
    c[:],
    a,
    b[:],
    cones[:],
    settings,
  )
  solver.solve()
  assert_eq(solver.solution.status, @clarabel.SolverStatus::Solved)
  assert_true(solver.info.cost_primal.abs() <= 1.0e-8)

  let new_settings = @clarabel.DefaultSettings::default()
  new_settings.min_switch_step_length = 0.999
  solver.update_settings(new_settings)
  solver.solve()
  assert_eq(solver.solution.status, @clarabel.SolverStatus::Solved)
  assert_true(solver.info.cost_primal.abs() <= 1.0e-8)
}

// =====================================================================
// 9. Equilibration Bounds Tests (upstream tests/equilibration_bounds.rs)
// =====================================================================

///|
test "test_equilibrate_lower_bound" {
  let (p, c, a, b, cones) = basic_qp_data()
  let settings = @clarabel.DefaultSettings::default()
  p.nzval[0] = 1.0e-15
  let solver = @clarabel.DefaultSolver::new(
    p,
    c[:],
    a,
    b[:],
    cones[:],
    settings,
  )
  solver.solve()
  let d = solver.data.equilibration.d
  let e = solver.data.equilibration.e
  assert_true(@clarabel.vec_minimum(d[:]) >= settings.equilibrate_min_scaling)
  assert_true(@clarabel.vec_minimum(e[:]) >= settings.equilibrate_min_scaling)
  assert_true(@clarabel.vec_maximum(d[:]) <= settings.equilibrate_max_scaling)
  assert_true(@clarabel.vec_maximum(e[:]) <= settings.equilibrate_max_scaling)
}

///|
test "test_equilibrate_upper_bound" {
  let (p, c, a, b, cones) = basic_qp_data()
  a.nzval[0] = 1.0e15
  let settings = @clarabel.DefaultSettings::default()
  settings.max_iter = 10
  let solver = @clarabel.DefaultSolver::new(
    p,
    c[:],
    a,
    b[:],
    cones[:],
    settings,
  )
  let d = solver.data.equilibration.d
  let e = solver.data.equilibration.e
  assert_true(@clarabel.vec_minimum(d[:]) >= settings.equilibrate_min_scaling)
  assert_true(@clarabel.vec_minimum(e[:]) >= settings.equilibrate_min_scaling)
  assert_true(@clarabel.vec_maximum(d[:]) <= settings.equilibrate_max_scaling)
  assert_true(@clarabel.vec_maximum(e[:]) <= settings.equilibrate_max_scaling)
  solver.solve()
  assert_eq(solver.solution.status, @clarabel.SolverStatus::MaxIterations)
}

///|
test "test_equilibrate_zero_rows" {
  let (p, c, a, b, cones) = basic_qp_data()
  let settings = @clarabel.DefaultSettings::default()
  for i in 0..<a.nzval.length() {
    a.nzval[i] = 0.0
  }
  let solver = @clarabel.DefaultSolver::new(
    p,
    c[:],
    a,
    b[:],
    cones[:],
    settings,
  )
  solver.solve()
  for v in solver.data.equilibration.e {
    assert_eq(v, 1.0)
  }
}

// =====================================================================
// 10. Presolve Tests (upstream tests/presolve.rs)
// =====================================================================

///|
fn presolve_test_data() -> (
  @clarabel.CscMatrix,
  Array[Double],
  @clarabel.CscMatrix,
  Array[Double],
  Array[@clarabel.SupportedConeT],
) raise {
  let n = 3
  let p = @clarabel.CscMatrix::identity(n)
  let a2 = @clarabel.CscMatrix::identity(n)
  a2.negate()
  let a = p.vcat(a2)
  a.scale(2.0)
  let c = [3.0, -2.0, 1.0]
  let b = Array::make(2 * n, 1.0)
  let cones = [@clarabel.NonnegativeConeT(3), @clarabel.NonnegativeConeT(3)]
  (p, c, a, b, cones)
}

///|
test "test_presolve_single_unbounded" {
  let (p, c, a, b, cones) = presolve_test_data()
  b[3] = 1.0e30
  let settings = @clarabel.DefaultSettings::default()
  let solver = @clarabel.DefaultSolver::new(
    p,
    c[:],
    a,
    b[:],
    cones[:],
    settings,
  )
  solver.solve()
  assert_eq(solver.solution.status, @clarabel.SolverStatus::Solved)
  assert_eq(solver.variables.z.length(), 5)
  assert_eq(solver.solution.z[3], 0.0)
  assert_eq(solver.solution.s[3], @clarabel.get_infinity())
}

///|
test "test_presolve_single_unbounded_2" {
  let (p, c, a, b, _) = presolve_test_data()
  b[4] = 1.0e30
  let cones = [@clarabel.ZeroConeT(2), @clarabel.NonnegativeConeT(4)]
  let settings = @clarabel.DefaultSettings::default()
  let solver = @clarabel.DefaultSolver::new(
    p,
    c[:],
    a,
    b[:],
    cones[:],
    settings,
  )
  solver.solve()
  assert_eq(solver.solution.status, @clarabel.SolverStatus::Solved)
  assert_eq(solver.variables.z.length(), 5)
}

///|
test "test_presolve_completely_redundant_cone" {
  let (p, c, a, b, cones) = presolve_test_data()
  b[0] = 1.0e30
  b[1] = 1.0e30
  b[2] = 1.0e30
  let settings = @clarabel.DefaultSettings::default()
  let solver = @clarabel.DefaultSolver::new(
    p,
    c[:],
    a,
    b[:],
    cones[:],
    settings,
  )
  solver.solve()
  assert_eq(solver.solution.status, @clarabel.SolverStatus::Solved)
  assert_eq(solver.variables.z.length(), 3)
  let inf = @clarabel.get_infinity()
  for i in 0..<3 {
    assert_eq(solver.solution.z[i], 0.0)
    assert_eq(solver.solution.s[i], inf)
  }
  assert_true(vdist(solver.solution.x, [-0.5, 2.0, -0.5]) <= 1.0e-6)
}

///|
test "test_presolve_every_constraint_redundant" {
  let (p, c, a, b, cones) = presolve_test_data()
  for i in 0..<b.length() {
    b[i] = 1.0e30
  }
  let settings = @clarabel.DefaultSettings::default()
  let solver = @clarabel.DefaultSolver::new(
    p,
    c[:],
    a,
    b[:],
    cones[:],
    settings,
  )
  solver.solve()
  assert_eq(solver.solution.status, @clarabel.SolverStatus::Solved)
  assert_eq(solver.variables.z.length(), 0)
  assert_true(vdist(solver.solution.x, vneg(c)) <= 1.0e-6)
}

///|
test "test_presolve_settable_bound" {
  @clarabel.default_infinity()
  let default_bound = @clarabel.get_infinity()
  @clarabel.set_infinity(1.0e21)
  assert_eq(@clarabel.get_infinity(), 1.0e21)
  @clarabel.default_infinity()
  assert_eq(@clarabel.get_infinity(), default_bound)
}

// =====================================================================
// 11. Data Updating Tests (upstream tests/data_updating.rs)
// =====================================================================

///|
fn updating_test_data() -> (
  @clarabel.CscMatrix,
  Array[Double],
  @clarabel.CscMatrix,
  Array[Double],
  Array[@clarabel.SupportedConeT],
  @clarabel.DefaultSettings,
) raise {
  let p = @clarabel.CscMatrix::from_dense([[40000.0, 1.0], [1.0, 20000.0]])
  let q = [10000.0, 10000.0]
  let id2 = @clarabel.CscMatrix::identity(2)
  let a1 = id2.copy()
  a1.negate()
  let a = a1.vcat(id2)
  let b = Array::make(4, 1.0)
  let cones = [@clarabel.NonnegativeConeT(2), @clarabel.NonnegativeConeT(2)]
  let settings = @clarabel.DefaultSettings::default()
  settings.presolve_enable = false
  settings.input_sparse_dropzeros = false
  settings.equilibrate_enable = true
  (p, q, a, b, cones, settings)
}

///|
test "test_update_P_forms" {
  let (p, q, a, b, cones, settings) = updating_test_data()
  let solver1 = @clarabel.DefaultSolver::new(
    p,
    q[:],
    a,
    b[:],
    cones[:],
    settings,
  )
  solver1.solve()
  let p2 = p.to_triu()
  p2.nzval[0] = 100.0
  solver1.update_P(p2)
  solver1.solve()
  let solver2 = @clarabel.DefaultSolver::new(
    p2,
    q[:],
    a,
    b[:],
    cones[:],
    settings,
  )
  solver2.solve()
  assert_true(vdist(solver1.solution.x, solver2.solution.x) <= 1.0e-7)

  // vector form
  let p3 = p.to_triu()
  p3.nzval[0] = 250.0
  solver1.update_P_vec(p3.nzval[:])
  solver1.solve()
  let solver3 = @clarabel.DefaultSolver::new(
    p3,
    q[:],
    a,
    b[:],
    cones[:],
    settings,
  )
  solver3.solve()
  assert_true(vdist(solver1.solution.x, solver3.solution.x) <= 1.0e-7)

  // partial form (indices [1, 2], values [3., 5.])
  solver1.update_P_partial([1, 2][:], [3.0, 5.0][:])
  solver1.solve()
  let p4 = @clarabel.CscMatrix::from_dense([[p3.nzval[0], 3.0], [0.0, 5.0]])
  let solver4 = @clarabel.DefaultSolver::new(
    p4,
    q[:],
    a,
    b[:],
    cones[:],
    settings,
  )
  solver4.solve()
  assert_true(vdist(solver1.solution.x, solver4.solution.x) <= 1.0e-7)
}

///|
test "test_update_A_q_b_and_noops" {
  let (p, q, a, b, cones, settings) = updating_test_data()
  let solver1 = @clarabel.DefaultSolver::new(
    p,
    q[:],
    a,
    b[:],
    cones[:],
    settings,
  )
  let a2 = a.copy()
  a2.nzval[2] = -1000.0
  assert_eq(a2.get_entry(1, 1), Some(-1000.0))
  solver1.update_A(a2)
  solver1.solve()
  let solver2 = @clarabel.DefaultSolver::new(
    p,
    q[:],
    a2,
    b[:],
    cones[:],
    settings,
  )
  solver2.solve()
  assert_true(vdist(solver1.solution.x, solver2.solution.x) <= 1.0e-7)

  // update_A_partial
  solver1.update_A_partial([1, 2][:], [0.5, -0.5][:])
  solver1.solve()
  let a3 = a.copy()
  a3.nzval[1] = 0.5
  a3.nzval[2] = -0.5
  let solver3 = @clarabel.DefaultSolver::new(
    p,
    q[:],
    a3,
    b[:],
    cones[:],
    settings,
  )
  solver3.solve()
  assert_true(vdist(solver1.solution.x, solver3.solution.x) <= 1.0e-7)

  // update_q & update_b
  let q2 = q.copy()
  q2[1] = 10.0
  solver1.update_q(q2[:])
  let b2 = b.copy()
  b2[0] = 0.0
  solver1.update_b(b2[:])
  solver1.solve()
  let solver4 = @clarabel.DefaultSolver::new(
    p,
    q2[:],
    a3,
    b2[:],
    cones[:],
    settings,
  )
  solver4.solve()
  assert_true(vdist(solver1.solution.x, solver4.solution.x) <= 1.0e-7)

  // noops and mixed update_data
  solver1.update_P_vec([][:])
  solver1.update_A_vec([][:])
  solver1.update_q([][:])
  solver1.update_b([][:])
  solver1.update_data(
    @clarabel.MatrixUpdate::NoOp,
    @clarabel.VectorUpdate::NoOp,
    @clarabel.MatrixUpdate::NoOp,
    @clarabel.VectorUpdate::NoOp,
  )
  let p_tri = p.to_triu()
  solver1.update_data(
    @clarabel.MatrixUpdate::Mat(p_tri),
    @clarabel.VectorUpdate::Partial([1], [10.0]),
    @clarabel.MatrixUpdate::Vec(a.nzval),
    @clarabel.VectorUpdate::Partial([1, 3], [0.0, 0.0]),
  )
}

///|
test "test_fail_on_presolve_enable" {
  let (p, q, a, b, cones, settings) = updating_test_data()
  settings.presolve_enable = true
  let solver0 = @clarabel.DefaultSolver::new(
    p,
    q[:],
    a,
    b[:],
    cones[:],
    settings,
  )
  assert_true(solver0.is_data_update_allowed())
  b[0] = 1.0e40
  let solver1 = @clarabel.DefaultSolver::new(
    p,
    q[:],
    a,
    b[:],
    cones[:],
    settings,
  )
  assert_true(!solver1.is_data_update_allowed())
  let mut got_err = false
  solver1.update_P_vec([][:]) catch {
    @clarabel.DataUpdateError::PresolveIsActive => got_err = true
    _ => ()
  }
  assert_true(got_err)
}

// =====================================================================
// 12. API Dimension Checks & Callbacks & JSON I/O (incl. hs35.json)
// =====================================================================

///|
test "test_api_dimension_checks" {
  let p = @clarabel.CscMatrix::zeros(4, 4)
  let q = Array::make(4, 0.0)
  let a = @clarabel.CscMatrix::zeros(6, 4)
  let b = Array::make(6, 0.0)
  let cones = [
    @clarabel.ZeroConeT(1),
    @clarabel.NonnegativeConeT(2),
    @clarabel.NonnegativeConeT(3),
  ]
  let settings = @clarabel.DefaultSettings::default()
  ignore(@clarabel.DefaultSolver::new(p, q[:], a, b[:], cones[:], settings))

  // Check all invalid dimension variants raise SolverError::BadInputData
  let check_fails = fn(
    pm : @clarabel.CscMatrix,
    am : @clarabel.CscMatrix,
    cm : Array[@clarabel.SupportedConeT],
  ) -> Bool {
    try {
      ignore(@clarabel.DefaultSolver::new(pm, q[:], am, b[:], cm[:], settings))
      false
    } catch {
      @clarabel.SolverError::BadInputData(_) => true
      _ => false
    }
  }
  assert_true(check_fails(@clarabel.CscMatrix::zeros(3, 3), a, cones))
  assert_true(check_fails(p, @clarabel.CscMatrix::zeros(5, 4), cones))
  assert_true(check_fails(p, @clarabel.CscMatrix::zeros(6, 3), cones))
  assert_true(check_fails(@clarabel.CscMatrix::zeros(4, 3), a, cones))
  assert_true(
    check_fails(p, a, [
      @clarabel.ZeroConeT(1),
      @clarabel.NonnegativeConeT(2),
      @clarabel.NonnegativeConeT(4),
    ]),
  )
}

///|
test "test_callbacks" {
  let p = @clarabel.CscMatrix::identity(1)
  let c = [0.0]
  let a = @clarabel.CscMatrix::identity(1)
  let b = [1.0]
  let cones = [@clarabel.NonnegativeConeT(1)]
  let settings = @clarabel.DefaultSettings::default()
  let solver = @clarabel.DefaultSolver::new(
    p,
    c[:],
    a,
    b[:],
    cones[:],
    settings,
  )
  solver.set_termination_callback(fn(info) { info.iterations >= 3 })
  solver.solve()
  assert_eq(solver.solution.status, @clarabel.SolverStatus::CallbackTerminated)
  assert_eq(solver.solution.iterations, 3)
  solver.unset_termination_callback()
  solver.solve()
  assert_eq(solver.solution.status, @clarabel.SolverStatus::Solved)

  // Stateful closure counter
  let count : Ref[Int32] = { val: -1, }
  solver.set_termination_callback(fn(_) {
    count.val += 1
    count.val >= 2
  })
  solver.solve()
  assert_eq(solver.solution.status, @clarabel.SolverStatus::CallbackTerminated)
  assert_eq(solver.solution.iterations, 2)
}

///|
test "test_json_io_and_hs35" {
  let p = @clarabel.CscMatrix::new(1, 1, [0, 1], [0], [2.0])
  let q = [1.0]
  let a = @clarabel.CscMatrix::new(1, 1, [0, 1], [0], [-1.0])
  let b = [-2.0]
  let cones = [@clarabel.NonnegativeConeT(1)]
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
  let saved = solver.to_json_str()
  let solver2 = @clarabel.DefaultSolver::from_json_str(saved)
  solver2.solve()
  assert_eq(solver2.solution.status, @clarabel.SolverStatus::Solved)
  assert_true(vdist(solver.solution.x, solver2.solution.x) <= 1.0e-12)

  let s_custom = @clarabel.DefaultSettings::default()
  s_custom.max_iter = 1
  let solver3 = @clarabel.DefaultSolver::from_json_str(saved, settings=s_custom)
  solver3.solve()
  assert_eq(solver3.solution.status, @clarabel.SolverStatus::MaxIterations)

  // Official Clarabel.rs examples/data/hs35.json problem
  let hs35 = "{\"P\":{\"m\":3,\"n\":3,\"colptr\":[0,1,3,5],\"rowval\":[0,0,1,0,2],\"nzval\":[4.000000000000001,2.0000000000000004,4.000000000000001,2.0,2.0]},\"q\":[-8.0,-6.0,-4.0],\"A\":{\"m\":4,\"n\":3,\"colptr\":[0,2,4,6],\"rowval\":[0,1,0,2,0,3],\"nzval\":[1.0,-1.0,1.0,-1.0,2.0,-1.0]},\"b\":[3.0,0.0,0.0,0.0],\"cones\":[{\"NonnegativeConeT\":4}],\"settings\":{\"max_iter\":200,\"time_limit\":1.7976931348623157e308,\"verbose\":false,\"max_step_fraction\":0.99,\"tol_gap_abs\":1e-8,\"tol_gap_rel\":1e-8,\"tol_feas\":1e-8,\"tol_infeas_abs\":1e-8,\"tol_infeas_rel\":1e-8,\"tol_ktratio\":1e-6,\"reduced_tol_gap_abs\":0.00005,\"reduced_tol_gap_rel\":0.00005,\"reduced_tol_feas\":0.0001,\"reduced_tol_infeas_abs\":0.00005,\"reduced_tol_infeas_rel\":0.00005,\"reduced_tol_ktratio\":0.0001,\"equilibrate_enable\":true,\"equilibrate_max_iter\":10,\"equilibrate_min_scaling\":0.0001,\"equilibrate_max_scaling\":10000.0,\"linesearch_backtrack_step\":0.8,\"min_switch_step_length\":0.1,\"min_terminate_step_length\":0.0001,\"max_threads\":0,\"direct_kkt_solver\":true,\"direct_solve_method\":\"qdldl\",\"static_regularization_enable\":true,\"static_regularization_constant\":1e-8,\"static_regularization_proportional\":4.930380657631324e-32,\"dynamic_regularization_enable\":true,\"dynamic_regularization_eps\":1e-13,\"dynamic_regularization_delta\":2e-7,\"iterative_refinement_enable\":true,\"iterative_refinement_reltol\":1e-13,\"iterative_refinement_abstol\":1e-12,\"iterative_refinement_max_iter\":10,\"iterative_refinement_stop_ratio\":5.0,\"presolve_enable\":true,\"chordal_decomposition_enable\":true,\"chordal_decomposition_merge_method\":\"clique_graph\",\"chordal_decomposition_compact\":true,\"chordal_decomposition_complete_dual\":true}}"
  let s_hs35 = @clarabel.DefaultSolver::from_json_str(hs35)
  s_hs35.solve()
  assert_eq(s_hs35.solution.status, @clarabel.SolverStatus::Solved)
  assert_true(
    vdist(s_hs35.solution.x, [4.0 / 3.0, 7.0 / 9.0, 4.0 / 9.0]) <= 1.0e-7,
  )
  assert_true((s_hs35.solution.obj_val - -80.0 / 9.0).abs() <= 1.0e-7)
}

///|
test "test_json_roundtrip_all_7_cones" {
  let s2 = @clarabel.SQRT_2
  let nv = 8
  let p = @clarabel.CscMatrix::identity(nv)
  p.scale(0.5)
  let q = [1.0, -0.5, 0.3, -0.8, 0.2, -0.4, 0.5, -0.2]
  let a = @clarabel.CscMatrix::from_dense([
    [1.0, 1.0, 1.0, 1.0, 0.0, 0.0, 0.0, 0.0],
    [-1.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0],
    [0.0, -1.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0],
    [0.0, 0.0, -1.0, 0.0, 0.0, 0.0, 0.0, 0.0],
    [0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 1.0],
    [-1.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0],
    [0.0, -1.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0],
    [0.0, 0.0, -1.0, 0.0, 0.0, 0.0, 0.0, 0.0],
    [0.0, 0.0, 0.0, -1.0, 0.0, 0.0, 0.0, 0.0],
    [0.0, 0.0, 0.0, 0.0, -1.0, 0.0, 0.0, 0.0],
    [0.0, 0.0, 0.0, 0.0, 0.0, -1.0, 0.0, 0.0],
    [0.0, 0.0, 0.0, 0.0, -1.0, 0.0, 0.0, 0.0],
    [-1.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0],
    [0.0, 0.0, 0.0, 0.0, 0.0, -1.0, 0.0, 0.0],
    [0.0, -1.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0],
    [0.0, 0.0, -1.0, 0.0, 0.0, 0.0, 0.0, 0.0],
    [0.0, 0.0, 0.0, 0.0, 0.0, 0.0, -1.0, 0.0],
    [-1.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0],
    [0.0, 0.0, 0.0, -1.0, 0.0, 0.0, 0.0, 0.0],
    [0.0, 0.0, 0.0, 0.0, 0.0, 0.0, -1.0, 0.0],
    [0.0, 0.0, 0.0, 0.0, -1.0, 0.0, 0.0, 0.0],
    [0.0, 0.0, 0.0, 0.0, 0.0, -s2, 0.0, 0.0],
    [0.0, 0.0, 0.0, 0.0, 0.0, 0.0, -1.0, 0.0],
    [0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0],
    [0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, -s2],
    [0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0],
  ])
  let bv = [
    2.0, 0.0, 0.0, 0.0, 3.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 1.0, 2.0, 1.0, 1.0,
    0.0, 1.0, 2.0, 0.0, 3.0, 0.0, 3.0, 0.0, 0.0, 3.0,
  ]
  let cones : Array[@clarabel.SupportedConeT] = [
    @clarabel.ZeroConeT(1),
    @clarabel.NonnegativeConeT(3),
    @clarabel.SecondOrderConeT(7),
    @clarabel.ExponentialConeT,
    @clarabel.PowerConeT(0.4),
    @clarabel.GenPowerConeT([0.3, 0.7], 1),
    @clarabel.PSDTriangleConeT(3),
  ]
  let settings = @clarabel.DefaultSettings::default()
  let s1 = @clarabel.DefaultSolver::new(p, q[:], a, bv[:], cones[:], settings)
  s1.solve()
  let dumped = s1.to_json_str()
  let s_rt = @clarabel.DefaultSolver::from_json_str(dumped)
  s_rt.solve()
  assert_eq(s_rt.solution.status, @clarabel.SolverStatus::Solved)
  assert_true((s1.solution.obj_val - s_rt.solution.obj_val).abs() <= 1.0e-7)
  assert_true(vdist(s1.solution.x, s_rt.solution.x) <= 1.0e-7)
}

///|
test "test_error_guards_and_settings_validation" {
  // Structural zero dropping blocks hot data updating
  let p = @clarabel.CscMatrix::new(2, 2, [0, 1, 2], [0, 1], [1.0, 2.0])
  let a = @clarabel.CscMatrix::new(2, 2, [0, 2, 3], [0, 1, 1], [1.0, 0.0, 1.0])
  let settings = @clarabel.DefaultSettings::default()
  settings.input_sparse_dropzeros = true
  let solver = @clarabel.DefaultSolver::new(
    p,
    [1.0, 1.0][:],
    a,
    [1.0, 1.0][:],
    [@clarabel.NonnegativeConeT(2)][:],
    settings,
  )
  assert_true(!solver.is_data_update_allowed())
  let mut got_dz = false
  solver.update_q([2.0, 2.0][:]) catch {
    @clarabel.DataUpdateError::DroppedStructuralZeros => got_dz = true
    _ => ()
  }
  assert_true(got_dz)

  // Settings immutable update rejection
  let bad_upd = solver.settings().copy()
  bad_upd.equilibrate_enable = false
  let mut got_settings_err = false
  solver.update_settings(bad_upd) catch {
    @clarabel.SolverError::SettingsError(_) => got_settings_err = true
    _ => ()
  }
  assert_true(got_settings_err)

  // Invalid settings check on new()
  let bad_new = @clarabel.DefaultSettings::default()
  bad_new.max_step_fraction = 1.5
  let mut got_invalid = false
  ignore(
    @clarabel.DefaultSolver::new(
      p,
      [1.0, 1.0][:],
      a,
      [1.0, 1.0][:],
      [@clarabel.NonnegativeConeT(2)][:],
      bad_new,
    ) catch {
      @clarabel.SolverError::SettingsError(_) => {
        got_invalid = true
        solver
      }
      _ => solver
    },
  )
  assert_true(got_invalid)

  // Invalid JSON rejection
  let mut got_json_err = false
  ignore(
    @clarabel.DefaultSolver::from_json_str("{not valid json}") catch {
      @clarabel.SolverError::JsonError(_) => {
        got_json_err = true
        solver
      }
      _ => solver
    },
  )
  assert_true(got_json_err)
}
