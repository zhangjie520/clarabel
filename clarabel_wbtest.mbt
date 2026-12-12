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
  ldl.solve(x)
  for i in 0..<4 {
    assert_true((x[i] - 1.0).abs() < 1.0e-11)
  }

  // Update entry in-place and refactor
  ldl.update_values([4][:], [-4.0][:])
  ldl.refactor()
  let rhs2 = [3.0, 3.0, -2.0, -3.0] // [1,1,1,1] with kkt[2,2] = -4
  let x2 = rhs2.copy()
  ldl.solve(x2)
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
  m.set(0, 0, 4.0)
  m.set(0, 1, 1.0)
  m.set(1, 1, 3.0)
  m.set(0, 2, 0.5)
  m.set(1, 2, -0.5)
  m.set(2, 2, 2.5)
  let x = [1.0, -2.0, 3.0]
  let y = [0.0, 0.0, 0.0]
  m.mul(MutSlice::from_array(y), MutSlice::from_array(x))
  let q = m.quad_form(x[:], x[:])
  let dot_xy = vec_dot(x[:], y[:])
  assert_true((q - dot_xy).abs() < 1.0e-12)
}
