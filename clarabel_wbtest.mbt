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

///|
test "wb_genpow_primal_dual_rank33_and_3rd_order_exact" {
  // 1. Verify Dahl-Andersen primal-dual secant identities on high-dim GenPowerCone:
  //    H_PD * z == s  AND  H_PD * g(s) == g*(z)  to ~1e-13!
  let alpha = [0.05, 0.15, 0.25, 0.55]
  let d1 = 4
  let d2 = 5
  let dim = d1 + d2
  let gc = GenPowerCone::new(alpha, d2)
  let s = [1.4, 0.9, 2.1, 1.2, 0.3, -0.25, 0.15, -0.4, 0.2]
  let z = [0.8, 1.7, 0.6, 2.3, -0.35, 0.2, -0.1, 0.25, -0.3]
  let ci = ConeImpl::GenPow(gc)
  assert_true(
    ci.update_scaling(
      MutSlice::from_array(s),
      MutSlice::from_array(z),
      1.0,
      PrimalDual,
    ),
  )
  let hz = Array::make(dim, 0.0)
  let work = Array::make(dim, 0.0)
  ci.mul_hs(
    MutSlice::from_array(hz),
    MutSlice::from_array(z),
    MutSlice::from_array(work),
  )
  let mut err_z = 0.0
  for i in 0..<dim {
    err_z = @cmp.maximum(err_z, (hz[i] - s[i]).abs())
  }
  assert_true(err_z < 1.0e-12)

  let hzt = Array::make(dim, 0.0)
  ci.mul_hs(
    MutSlice::from_array(hzt),
    MutSlice::from_array(gc.work_zt),
    MutSlice::from_array(work),
  )
  let mut err_g = 0.0
  for i in 0..<dim {
    err_g = @cmp.maximum(err_g, (hzt[i] - gc.grad[i]).abs())
  }
  assert_true(err_g < 1.0e-11)

  // 2. Verify exact O(d) 3rd-order correction parity vs 3D PowerCone on d1=2, d2=1
  let pc = PowerCone::new(0.3)
  let gc3 = GenPowerCone::new([0.3, 0.7], 1)
  let s3 = [1.2, 0.9, 0.4]
  let z3 = [1.5, 1.1, -0.3]
  let ds3 = [0.12, -0.08, 0.05]
  let dz3 = [-0.07, 0.11, -0.04]
  assert_true(
    ConeImpl::Pow(pc).update_scaling(
      MutSlice::from_array(s3),
      MutSlice::from_array(z3),
      0.5,
      PrimalDual,
    ),
  )
  assert_true(
    ConeImpl::GenPow(gc3).update_scaling(
      MutSlice::from_array(s3),
      MutSlice::from_array(z3),
      0.5,
      PrimalDual,
    ),
  )
  let sh_pow = Array::make(3, 0.0)
  let sh_gen = Array::make(3, 0.0)
  pc.higher_correction_into_shift(
    MutSlice::from_array(sh_pow),
    MutSlice::from_array(ds3),
    MutSlice::from_array(dz3),
    0.25,
  )
  gc3.higher_correction_into_shift(
    MutSlice::from_array(sh_gen),
    MutSlice::from_array(ds3),
    MutSlice::from_array(dz3),
    0.25,
  )
  for i in 0..<3 {
    assert_true((sh_pow[i] - sh_gen[i]).abs() < 1.0e-12)
  }

  // 3. Verify scale-normalization immunity at ||z|| = 1e120 and 1e-120
  //    (where naive powf() overflows/underflows to NaN/Inf or panics with zeta <= 0)
  let z_big = [
    1.0e120, 2.0e120, 1.5e120, 0.8e120, 0.1e120, -0.1e120, 0.0, 0.0, 0.0,
  ]
  assert_true(gc.update_dual_grad_h(MutSlice::from_array(z_big)))
  for i in 0..<dim {
    assert_true(gc.grad[i].is_finite())
  }
  let z_tiny = [
    1.0e-120, 2.0e-120, 1.5e-120, 0.8e-120, 0.1e-120, -0.1e-120, 0.0, 0.0, 0.0,
  ]
  assert_true(gc.update_dual_grad_h(MutSlice::from_array(z_tiny)))
  for i in 0..<dim {
    assert_true(gc.grad[i].is_finite())
  }

  // 4. Independent 4th-order central finite-difference proof of the O(d) 3rd-order
  //    directional derivative eta = 0.5 * D^3 f*(z)[u, v] on high-dim (d1=6, d2=9):
  //    By symmetry of D^3 f*(z), D^3 f*(z)[u, v] = d/dt|_{t=0} (H*(z + t*v) * u)
  //    and with sigma_mu = 0, higher_correction_into_shift computes
  //      shift = -eta = -0.5 * D^3 f*(z)[H*(z)^{-1} ds, dz]  (with delta_s = ds, delta_z = dz).
  let a6 = [0.02, 0.08, 0.15, 0.20, 0.25, 0.30]
  let d1_fd = 6
  let d2_fd = 9
  let dim_fd = d1_fd + d2_fd
  let gfd = GenPowerCone::new(a6, d2_fd)
  let s_fd = [
    1.3, 0.9, 1.7, 1.1, 1.5, 0.8, 0.08, -0.05, 0.06, -0.04, 0.07, -0.03, 0.05, -0.06,
    0.04,
  ]
  let z_fd = [
    1.1, 1.4, 0.95, 1.6, 1.2, 1.8, -0.11, 0.09, -0.08, 0.07, -0.05, 0.06, -0.09,
    0.04, -0.07,
  ]
  let ds_fd = [
    0.09, -0.07, 0.05, -0.08, 0.06, -0.04, 0.03, -0.02, 0.04, -0.05, 0.02, -0.03,
    0.05, -0.01, 0.03,
  ]
  let dz_fd = [
    -0.06, 0.08, -0.05, 0.04, -0.07, 0.09, -0.04, 0.05, -0.02, 0.03, -0.06, 0.02,
    -0.03, 0.05, -0.04,
  ]
  assert_true(
    ConeImpl::GenPow(gfd).update_scaling(
      MutSlice::from_array(s_fd),
      MutSlice::from_array(z_fd),
      1.0,
      PrimalDual,
    ),
  )
  // Compute analytical eta = -shift (with sigma_mu = 0)
  let sh_fd = Array::make(dim_fd, 0.0)
  gfd.higher_correction_into_shift(
    MutSlice::from_array(sh_fd),
    MutSlice::from_array(ds_fd),
    MutSlice::from_array(dz_fd),
    0.0,
  )
  // Note: higher_correction_into_shift sets shift = -eta_bar where eta_bar = 0.5*D^3 f*(z)[u, dz]
  // with u = H*(z)^{-1} ds (stored in gfd.work_u)!
  // Verify directly against 4th-order central FD of H*(z + t*u) * dz:
  //   D^3 f*(z)[u, dz] = (-g(z+2h u) + 8 g(z+h u) - 8 g(z-h u) + g(z-2h u))?
  //   Actually H*(z + t*dz)*u has derivative D^3 f*(z)[u, dz] = d/dt|_{0} (d/dr|_{0} grad(z + t*dz + r*u))!
  //   Even cleaner: d^2/dt^2|_{0} grad(z + t*w) = D^3 f*(z)[w, w], so by polarization:
  //   D^3 f*(z)[u, v] = 0.25 * (D^3[u+v, u+v] - D^3[u-v, u-v]) using 4th-order FD of grad(z)!
  // Verify directly via 4th-order central FD of t -> H*(z + t*dz) * u_true:
  //   d/dt|_{t=0} (H*(z + t*dz) * u_true) == D^3 f*(z)[u_true, dz] == 2 * eta!
  // Using 1st-derivative FD of H* avoids h^2 cancellation and hits ~1e-11 accuracy.
  let m2 = gfd.scale_m * gfd.scale_m
  let u_vec = Array::makei(dim_fd, fn(i) { m2 * gfd.work_u[i] })
  let eval_hu = fn(zp : Array[Double]) -> Array[Double] raise {
    let tmp_c = GenPowerCone::new(a6, d2_fd)
    let ok = tmp_c.update_dual_grad_h(MutSlice::from_array(zp))
    assert_true(ok)
    tmp_c.mu = 1.0
    tmp_c.fill_dual_scaling_vecs()
    let out = Array::make(dim_fd, 0.0)
    let work_tmp = Array::make(dim_fd, 0.0)
    ConeImpl::GenPow(tmp_c).mul_hs(
      MutSlice::from_array(out),
      MutSlice::from_array(u_vec),
      MutSlice::from_array(work_tmp),
    )
    out
  }
  let h = 1.0e-4
  let zp1 = Array::makei(dim_fd, fn(i) { z_fd[i] + h * dz_fd[i] })
  let zm1 = Array::makei(dim_fd, fn(i) { z_fd[i] - h * dz_fd[i] })
  let zp2 = Array::makei(dim_fd, fn(i) { z_fd[i] + 2.0 * h * dz_fd[i] })
  let zm2 = Array::makei(dim_fd, fn(i) { z_fd[i] - 2.0 * h * dz_fd[i] })
  let hp1 = eval_hu(zp1)
  let hm1 = eval_hu(zm1)
  let hp2 = eval_hu(zp2)
  let hm2 = eval_hu(zm2)
  let inv_12h = 1.0 / (12.0 * h)
  let mut max_fd_err = 0.0
  let mut max_eta_mag = 0.0
  for i in 0..<dim_fd {
    let eta_fd = 0.5 *
      (-hp2[i] + 8.0 * hp1[i] - 8.0 * hm1[i] + hm2[i]) *
      inv_12h
    let eta_analytic = -sh_fd[i]
    max_eta_mag = @cmp.maximum(max_eta_mag, eta_fd.abs())
    max_fd_err = @cmp.maximum(max_fd_err, (eta_analytic - eta_fd).abs())
  }
  assert_true(max_eta_mag > 1.0e-3)
  assert_true(max_fd_err / max_eta_mag < 1.0e-10)
}
