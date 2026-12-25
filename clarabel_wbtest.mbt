///|
/// White-box unit tests verifying internal linear algebra, AMD ordering,
/// QDLDL sparse LDL^T factorization, Wright-Omega, and KKT assembly.

///|
test "wb_dense_cholesky_eig_svd_svec" {
  // DenseCholesky on 3x3 SPD
  let a = DenseMat::zeros(3, 3)
  a.set(0, 0, 4.0)
  a.set(0, 1, 1.0)
  a.set(1, 0, 1.0)
  a.set(1, 1, 3.0)
  a.set(1, 2, 1.0)
  a.set(2, 1, 1.0)
  a.set(2, 2, 2.0)
  let chol = DenseCholesky::new(3)
  assert_true(chol.factor(a))
  // Reconstruct L * L^T == A
  let prod = DenseMat::zeros(3, 3)
  prod.mul(false, chol.l, true, chol.l, 1.0, 0.0)
  for c in 0..<3 {
    for r in 0..<3 {
      assert_true((prod.get(r, c) - a.get(r, c)).abs() < 1.0e-12)
    }
  }
  // Determinant = 4*(6-1) - 1*(2-0) = 18 => logdet = ln(18)
  assert_true((chol.logdet() - @math.ln(18.0)).abs() < 1.0e-12)

  // DenseEig eigenvalues sum to trace = 4 + 3 + 2 = 9, product = 18
  let eig = DenseEig::new(3)
  eig.eigvals(a)
  let sum_eig = eig.lambda[0] + eig.lambda[1] + eig.lambda[2]
  let prod_eig = eig.lambda[0] * eig.lambda[1] * eig.lambda[2]
  assert_true((sum_eig - 9.0).abs() < 1.0e-12)
  assert_true((prod_eig - 18.0).abs() < 1.0e-11)
  assert_true(eig.lambda[0] <= eig.lambda[1] && eig.lambda[1] <= eig.lambda[2])

  // DenseSVD on nonsymmetric 3x3
  let b = DenseMat::zeros(3, 3)
  b.set(0, 0, 1.0)
  b.set(0, 1, 2.0)
  b.set(0, 2, -1.0)
  b.set(1, 0, 0.0)
  b.set(1, 1, 3.0)
  b.set(1, 2, 4.0)
  b.set(2, 0, -2.0)
  b.set(2, 1, 1.0)
  b.set(2, 2, 5.0)
  let svd = DenseSVD::new(3)
  svd.factor(b)
  let sdiag = DenseMat::zeros(3, 3)
  for i in 0..<3 {
    sdiag.set(i, i, svd.s[i])
  }
  let us = DenseMat::zeros(3, 3)
  us.mul(false, svd.u, false, sdiag, 1.0, 0.0)
  let recon = DenseMat::zeros(3, 3)
  recon.mul(false, us, false, svd.vt, 1.0, 0.0)
  for c in 0..<3 {
    for r in 0..<3 {
      assert_true((recon.get(r, c) - b.get(r, c)).abs() < 1.0e-11)
    }
  }

  // svec_to_mat <-> mat_to_svec round-trip
  let v_in = [1.0, 2.0, 3.0, 4.0, 5.0, 6.0]
  let v_out = Array::make(6, 0.0)
  let sm = DenseMat::zeros(3, 3)
  svec_to_mat(sm, MutSlice::from_array(v_in))
  mat_to_svec(MutSlice::from_array(v_out), sm, true)
  for i in 0..<6 {
    assert_true((v_out[i] - v_in[i]).abs() < 1.0e-12)
  }
}

///|
test "wb_amd_and_qdldl_kkt" {
  // 4x4 quasidefinite matrix (upper triangle):
  // [ 2  0  1  0 ]
  // [ 0  3  1 -1 ]
  // [ 1  1 -1  0 ]
  // [ 0 -1  0 -2 ]
  let kkt = CscMatrix::new(4, 4, [0, 1, 2, 5, 7], [0, 1, 0, 1, 2, 1, 3], [
    2.0, 3.0, 1.0, 1.0, -1.0, -1.0, -2.0,
  ])
  let (perm, iperm) = amd_order(kkt, 1.5)
  assert_eq(perm.length(), 4)
  for i in 0..<4 {
    assert_eq(iperm[perm[i]], i)
  }
  let qopts : QDLDLSettings = {
    amd_dense_scale: 1.5,
    perm: None,
    logical: false,
    dsigns: Some([1, 1, -1, -1]),
    regularize_enable: true,
    regularize_eps: 1.0e-13,
    regularize_delta: 2.0e-7,
  }
  let ldl = QDLDLFactorisation::new(kkt, qopts)
  let rhs = [3.0, 3.0, 1.0, -3.0] // sym(kkt) * [1, 1, 1, 1]
  let x = rhs.copy()
  ldl.solve_into(x, x)
  for i in 0..<4 {
    assert_true((x[i] - 1.0).abs() < 1.0e-11)
  }

  // Update entry in-place and refactor
  ldl.update_values([4][:], [-4.0][:])
  ldl.refactor()
  let rhs2 = [3.0, 3.0, -2.0, -3.0] // [1,1,1,1] with kkt[2,2] = -4
  let x2 = rhs2.copy()
  ldl.solve_into(x2, x2)
  for i in 0..<4 {
    assert_true((x2[i] - 1.0).abs() < 1.0e-11)
  }
}

///|
test "wb_wright_omega" {
  let zs = [0.001, 0.25, 1.0, 3.5, 12.0, 50.0]
  for z in zs {
    let w = wright_omega(z)
    let err = (w + @math.ln(w) - z).abs()
    assert_true(err < 1.0e-12)
  }
}

///|
test "wb_dense_sym3" {
  let m = DenseSym3::zeros()
  m.data[0] = 4.0
  m.data[1] = 1.0
  m.data[2] = 3.0
  m.data[3] = 0.5
  m.data[4] = -0.5
  m.data[5] = 2.5
  let x = [1.0, -2.0, 3.0]
  let y = [0.0, 0.0, 0.0]
  m.mul(MutSlice::from_array(y), MutSlice::from_array(x))
  // [4*1 + 1*(-2) + 0.5*3, 1*1 + 3*(-2) + (-0.5)*3, 0.5*1 + (-0.5)*(-2) + 2.5*3] = [3.5, -6.5, 9.0]
  assert_true((y[0] - 3.5).abs() < 1.0e-12)
  assert_true((y[1] + 6.5).abs() < 1.0e-12)
  assert_true((y[2] - 9.0).abs() < 1.0e-12)
}

///|
test "wb_amd_qdldl_dense_edge_cases" {
  // invperm valid & invalid
  let ip = invperm([2, 0, 1][:])
  assert_eq(ip, [1, 2, 0])
  let mut bad_perm = false
  try {
    let _ = invperm([0, 0, 1][:])
  } catch {
    QDLDLError::InvalidPermutation => bad_perm = true
    _ => ()
  }
  assert_true(bad_perm)

  // amd_order empty matrix
  let (ep, eip) = amd_order(CscMatrix::zeros(0, 0), 1.5)
  assert_eq(ep.length(), 0)
  assert_eq(eip.length(), 0)

  // QDLDL error cases: IncompatibleDimension, NotUpperTriangular, EmptyColumn, ZeroPivot, explicit perm & dsigns=None
  let qopts_noreg : QDLDLSettings = {
    amd_dense_scale: 1.5,
    perm: Some([1, 0]),
    logical: false,
    dsigns: None,
    regularize_enable: false,
    regularize_eps: 1.0e-13,
    regularize_delta: 2.0e-7,
  }
  let mut q_err = 0
  try {
    let _ = QDLDLFactorisation::new(CscMatrix::zeros(2, 3), qopts_noreg)
  } catch {
    QDLDLError::IncompatibleDimension => q_err += 1
    _ => ()
  }
  try {
    let lower = CscMatrix::new(2, 2, [0, 2, 3], [0, 1, 1], [1.0, 0.5, 1.0])
    let _ = QDLDLFactorisation::new(lower, qopts_noreg)
  } catch {
    QDLDLError::NotUpperTriangular => q_err += 1
    _ => ()
  }
  try {
    let empty_col = CscMatrix::new(2, 2, [0, 0, 1], [1], [1.0])
    let _ = QDLDLFactorisation::new(empty_col, qopts_noreg)
  } catch {
    QDLDLError::EmptyColumn => q_err += 1
    _ => ()
  }
  try {
    let zero_piv = CscMatrix::new(2, 2, [0, 1, 2], [0, 1], [0.0, 1.0])
    let _ = QDLDLFactorisation::new(zero_piv, qopts_noreg)
  } catch {
    QDLDLError::ZeroPivot => q_err += 1
    _ => ()
  }
  assert_eq(q_err, 4)

  // QDLDL dynamic regularization on near-zero pivot + explicit perm
  let qopts_reg : QDLDLSettings = {
    amd_dense_scale: 1.5,
    perm: Some([0, 1]),
    logical: false,
    dsigns: Some([1, -1]),
    regularize_enable: true,
    regularize_eps: 1.0e-6,
    regularize_delta: 1.0e-4,
  }
  let near_sing = CscMatrix::new(2, 2, [0, 1, 2], [0, 1], [0.0, 0.0])
  let ldl_reg = QDLDLFactorisation::new(near_sing, qopts_reg)
  let sol_reg = [1.0, 1.0]
  ldl_reg.solve_into(sol_reg, sol_reg)
  assert_true(vec_is_finite(sol_reg[:]))

  // DenseSVD: 1x1 (negative entry) and rank-1 3x3 (triggers Gram-Schmidt completion!)
  let d1 = DenseMat::zeros(1, 1)
  d1.set(0, 0, -3.5)
  let svd1 = DenseSVD::new(1)
  svd1.factor(d1)
  assert_true((svd1.s[0] - 3.5).abs() < 1.0e-12)

  let rank1 = DenseMat::zeros(3, 3)
  for r in 0..<3 {
    for c in 0..<3 {
      rank1.set(r, c, (r + 1).to_double() * (c + 1).to_double())
    }
  }
  let svd3 = DenseSVD::new(3)
  svd3.factor(rank1)
  assert_true((svd3.s[0] - 14.0).abs() < 1.0e-10)
  assert_true(svd3.s[1].abs() < 1.0e-10)
  assert_true(svd3.s[2].abs() < 1.0e-10)

  // Non-SPD Cholesky returns false + DenseMat::mul beta != 0 and transpose combos
  let neg = DenseMat::zeros(2, 2)
  neg.set(0, 0, -1.0)
  neg.set(1, 1, 2.0)
  assert_false(DenseCholesky::new(2).factor(neg))

  let m2 = DenseMat::zeros(2, 2)
  m2.set(0, 0, 1.0)
  m2.set(0, 1, 2.0)
  m2.set(1, 0, 3.0)
  m2.set(1, 1, 4.0)
  let out = DenseMat::zeros(2, 2)
  out.set(0, 0, 1.0)
  out.mul(true, m2, false, m2, 1.0, 2.0)
  assert_true((out.get(0, 0) - 12.0).abs() < 1.0e-12)
  out.mul(true, m2, true, m2, 1.0, 0.5)
  assert_true(out.get(0, 0).is_finite())
  out.mul(false, m2, false, m2, 1.0, 0.5)
  assert_true(out.get(0, 0).is_finite())
}
