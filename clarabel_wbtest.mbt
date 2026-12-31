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
  assert_true(ldl.refactor())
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

///|
test "wb_dense_eig_householder_ql_and_lanczos_step" {
  // 1. Construct Q * diag(d) * Q^T using a product of Householder reflectors (n = 20)
  //    with negative, repeated, and tiny eigenvalues; verify exact spectrum recovery.
  let n = 20
  let target_eigs = Array::makei(n, fn(i) {
    if i == 0 {
      -7.25
    } else if i == 1 || i == 2 {
      -1.5
    } else if i == 3 {
      1.0e-9
    } else {
      (i - 3).to_double() * 0.75
    }
  })
  let a = DenseMat::zeros(n, n)
  for i in 0..<n {
    a.set(i, i, target_eigs[i])
  }
  // Apply 4 orthogonal Householder similarity transforms A <- H * A * H
  for step in 0..<4 {
    let v = Array::makei(n, fn(i) {
      let x = ((i + 1) * (step + 3) % 11 - 5).to_double()
      x + 0.13 * (i + step).to_double()
    })
    let mut vn2 = 0.0
    for vi in v {
      vn2 += vi * vi
    }
    let beta = 2.0 / vn2
    // Compute w = beta * A * v, then A <- A - v w^T - w v^T + (beta * v^T w) v v^T
    let w = Array::make(n, 0.0)
    for c in 0..<n {
      let vc = v[c]
      for r in 0..<n {
        w[r] += beta * a.get(r, c) * vc
      }
    }
    let mut vw = 0.0
    for i in 0..<n {
      vw += v[i] * w[i]
    }
    let alpha = 0.5 * beta * vw
    for i in 0..<n {
      w[i] -= alpha * v[i]
    }
    for c in 0..<n {
      for r in 0..<n {
        a.set(r, c, a.get(r, c) - v[r] * w[c] - w[r] * v[c])
      }
    }
  }
  let eig = DenseEig::new(n)
  eig.eigvals(a)
  let got = eig.lambda.copy()
  got.sort()
  let expected = target_eigs.copy()
  expected.sort()
  let mut max_err = 0.0
  for i in 0..<n {
    max_err = @cmp.maximum(max_err, (got[i] - expected[i]).abs())
  }
  assert_true(max_err < 1.0e-11)

  // 2. Verify certified Lanczos+Cholesky `min_eigval_step_length` on n = 205
  //    (triggers the large-n fast path!) against exact known minimum eigenvalue -3.25
  let n_big = 205
  let big = DenseMat::zeros(n_big, n_big)
  for i in 0..<n_big {
    big.set(i, i, 2.0 + 0.05 * i.to_double())
  }
  // Place a 2x2 block with exact eigenvalues (-3.25, +7.25)
  big.set(0, 0, 2.0)
  big.set(1, 1, 2.0)
  big.set(0, 1, 5.25)
  big.set(1, 0, 5.25)
  // Add small off-diagonal coupling so Lanczos explores nontrivial Krylov subspace
  for i in 2..<(n_big - 1) {
    big.set(i, i + 1, 0.1)
    big.set(i + 1, i, 0.1)
  }
  let eig_big = DenseEig::new(n_big)
  let chol_big = DenseCholesky::new(n_big)
  let step_big = eig_big.min_eigval_step_length(big, chol_big, 1.0)
  // True min eigenvalue is -3.25 -> certified Lanczos+Cholesky step is strictly feasible
  // and within 0.15% of exact 1 / 3.25!
  let exact_step = 1.0 / 3.25
  assert_true(step_big <= exact_step + 1.0e-12)
  assert_true(step_big >= 0.998 * exact_step)
}

///|
test "wb_dense_svd_golub_kahan_ill_conditioned" {
  // Verify Golub-Kahan Householder SVD reconstruction, orthogonality, and tiny singular values
  // at kappa = 1e10 (where naive absolute deflation zeros out the smallest singular value!).
  let n = 12
  let s_true = [
    1.0e5, 3.0e4, 5.0e3, 1.0e3, 1.0e2, 10.0, 1.0, 1.0e-1, 1.0e-2, 1.0e-3, 1.0e-4,
    1.0e-5,
  ]
  let a = DenseMat::zeros(n, n)
  for i in 0..<n {
    a.set(i, i, s_true[i])
  }
  // Multiply on left and right by distinct Householder reflectors: A <- H_L * A * H_R
  for step in 0..<3 {
    let vl = Array::makei(n, fn(i) {
      ((i * 7 + step * 5) % 13 - 6).to_double() + 0.25
    })
    let vr = Array::makei(n, fn(i) {
      ((i * 11 + step * 3) % 13 - 6).to_double() - 0.17
    })
    let mut nl = 0.0
    let mut nr = 0.0
    for i in 0..<n {
      nl += vl[i] * vl[i]
      nr += vr[i] * vr[i]
    }
    let bl = 2.0 / nl
    let br = 2.0 / nr
    // A <- (I - bl vl vl^T) A
    for c in 0..<n {
      let mut dot = 0.0
      for r in 0..<n {
        dot += vl[r] * a.get(r, c)
      }
      for r in 0..<n {
        a.set(r, c, a.get(r, c) - bl * dot * vl[r])
      }
    }
    // A <- A (I - br vr vr^T)
    for r in 0..<n {
      let mut dot = 0.0
      for c in 0..<n {
        dot += a.get(r, c) * vr[c]
      }
      for c in 0..<n {
        a.set(r, c, a.get(r, c) - br * dot * vr[c])
      }
    }
  }
  let svd = DenseSVD::new(n)
  svd.factor(a)
  // Check singular values (including 1e-5 at kappa = 1e10!)
  let got_s = svd.s.copy()
  got_s.sort()
  let exp_s = s_true.copy()
  exp_s.sort()
  for i in 0..<n {
    let denom = @cmp.maximum(1.0e-12, exp_s[i])
    assert_true((got_s[i] - exp_s[i]).abs() / denom < 1.0e-5)
  }
  // Check orthogonality U^T U = I and V^T V = I
  let utu = DenseMat::zeros(n, n)
  utu.mul(true, svd.u, false, svd.u, 1.0, 0.0)
  let vvt = DenseMat::zeros(n, n)
  vvt.mul(false, svd.vt, true, svd.vt, 1.0, 0.0)
  let mut orth_err = 0.0
  for r in 0..<n {
    for c in 0..<n {
      let id = if r == c { 1.0 } else { 0.0 }
      orth_err = @cmp.maximum(orth_err, (utu.get(r, c) - id).abs())
      orth_err = @cmp.maximum(orth_err, (vvt.get(r, c) - id).abs())
    }
  }
  assert_true(orth_err < 1.0e-11)
  // Check reconstruction ||U * diag(s) * Vt - A||_max / ||A||_max < 1e-12
  let us = DenseMat::zeros(n, n)
  for r in 0..<n {
    for c in 0..<n {
      us.set(r, c, svd.u.get(r, c) * svd.s[c])
    }
  }
  let rec = DenseMat::zeros(n, n)
  rec.mul(false, us, false, svd.vt, 1.0, 0.0)
  let mut rec_err = 0.0
  let mut a_max = 0.0
  for r in 0..<n {
    for c in 0..<n {
      a_max = @cmp.maximum(a_max, a.get(r, c).abs())
      rec_err = @cmp.maximum(rec_err, (rec.get(r, c) - a.get(r, c)).abs())
    }
  }
  assert_true(rec_err / a_max < 1.0e-12)
}

///|
test "wb_schur_psd_4tier_fkn_exact_kkt_and_parametric" {
  // Exercise ALL 4 FKN Schur tiers (Tier 1a diag, Tier 1b off-diag, Tier 2 sparse,
  // Tier 3 dense) + Nonneg cone simultaneously, with nontrivial NT scaling (W != I)
  // and high condition number (max_w_cond > 1e4 factored congruence path!).
  let d = 10
  let n_psd = triangular_number(d) // 55
  let n_nn = 3
  let m = n_psd + n_nn // 58
  let n = 5 // col 0: Tier 1a, col 1: Tier 1b, col 2: Tier 2 (2 entries, 3 active rows <= 10/3), col 3: Tier 3 (dense), col 4: Tier 1a + Nonneg
  let rows : Array[Int32] = []
  let cols : Array[Int32] = []
  let vals : Array[Double] = []
  // Col 0: Tier 1a single diag (0,0) + Nonneg row 0
  rows.push(0)
  cols.push(0)
  vals.push(2.0)
  rows.push(n_psd)
  cols.push(0)
  vals.push(-1.0)
  // Col 1: Tier 1b single off-diag (1,3) -> svec index = 3*4/2 + 1 = 7
  rows.push(7)
  cols.push(1)
  vals.push(1.5)
  rows.push(n_psd + 1)
  cols.push(1)
  vals.push(0.5)
  // Col 2: Tier 2 sparse (entries (0,2)=idx 3 and (2,4)=idx 12 -> 3 active rows <= d/3)
  rows.push(3)
  cols.push(2)
  vals.push(-1.2)
  rows.push(12)
  cols.push(2)
  vals.push(0.8)
  // Col 3: Tier 3 dense (fill all 55 svec entries)
  for idx in 0..<n_psd {
    rows.push(idx)
    cols.push(3)
    vals.push(0.2 + 0.05 * (idx % 5).to_double())
  }
  // Col 4: Tier 1a single diag (9,9)=idx 54 + Nonneg row 2
  rows.push(n_psd - 1)
  cols.push(4)
  vals.push(-1.7)
  rows.push(n_psd + 2)
  cols.push(4)
  vals.push(-1.0)

  let amat = CscMatrix::new_from_triplets(m, n, rows, cols, vals)
  let pmat = CscMatrix::new_from_triplets(
    n,
    n,
    [0, 1, 2, 3, 4],
    [0, 1, 2, 3, 4],
    [0.5, 0.25, 0.75, 1.0, 0.4],
  )
  let cone_specs = [PSDTriangleConeT(d), NonnegativeConeT(n_nn)]
  let settings = DefaultSettings::default()
  let cones = CompositeCone::new_with_settings(
    cone_specs[:],
    settings,
    matrix_free_psd=true,
  )
  let schur = SchurPSDKKTSolver::new(pmat, amat, cones)
  // Verify exact FKN tier classification across all 4 tiers!
  let blk = schur.psd_blocks[0]
  assert_eq(blk.tier1a_cols.length(), 2)
  assert_eq(blk.tier1b_cols.length(), 1)
  assert_eq(blk.tier2_cols.length(), 1)
  assert_eq(blk.tier3_cols.length(), 1)

  // Construct ill-conditioned SPD s and z (kappa(W) > 1e6 -> exercises factored congruence!)
  let s_vec = Array::make(m, 0.0)
  let z_vec = Array::make(m, 0.0)
  let s_mat = DenseMat::zeros(d, d)
  let z_mat = DenseMat::zeros(d, d)
  let s_eigs = [1.0e3, 1.0e2, 20.0, 5.0, 2.0, 1.0, 0.3, 0.05, 1.0e-3, 1.0e-4]
  let z_eigs = [1.0e-4, 1.0e-3, 5.0e-3, 0.2, 0.5, 1.0, 4.0, 20.0, 1.0e2, 1.0e3]
  for i in 0..<d {
    s_mat.set(i, i, s_eigs[i])
    z_mat.set(i, i, z_eigs[i])
  }
  s_mat.set(0, 1, 1.5)
  s_mat.set(1, 0, 1.5)
  s_mat.set(2, 3, -0.2)
  s_mat.set(3, 2, -0.2)
  z_mat.set(1, 2, 0.001)
  z_mat.set(2, 1, 0.001)
  z_mat.set(8, 9, -2.0)
  z_mat.set(9, 8, -2.0)
  mat_to_svec(MutSlice::from_array(s_vec).sub(0, n_psd), s_mat, true)
  mat_to_svec(MutSlice::from_array(z_vec).sub(0, n_psd), z_mat, true)
  s_vec[n_psd] = 1.0e-4
  z_vec[n_psd] = 10.0
  s_vec[n_psd + 1] = 2.0
  z_vec[n_psd + 1] = 0.5
  s_vec[n_psd + 2] = 5.0
  z_vec[n_psd + 2] = 1.0e-3

  assert_true(cones.update_scaling(s_vec, z_vec, 1.0, PrimalDual))
  assert_true(schur.update(cones, settings))
  assert_true(schur.max_w_cond > 1.0e4)

  let bx = [1.2, -0.7, 0.4, -2.1, 0.9]
  let bz = Array::makei(m, fn(i) { 0.1 * (i % 7 - 3).to_double() })
  schur.setrhs(bx, bz)
  let sol_x = Array::make(n, 0.0)
  let sol_z = Array::make(m, 0.0)
  assert_true(schur.solve(Some(sol_x), Some(sol_z), cones, settings))

  // Check exact dual equation: P x + A^T z == bx
  let rx = bx.copy()
  pmat.symv(rx, sol_x[:], -1.0, 1.0)
  amat.gemv_t(rx, sol_z[:], -1.0, 1.0)
  assert_true(vec_norm_inf(rx[:]) < 1.0e-10)

  // Check exact primal equation: A x - H z == bz
  let hz = Array::make(m, 0.0)
  let wk = Array::make(m, 0.0)
  cones.mul_hs(hz, sol_z, wk)
  let rz = bz.copy()
  for i in 0..<m {
    rz[i] += hz[i]
  }
  amat.gemv(rz, sol_x[:], -1.0, 1.0)
  let z_norm = @cmp.maximum(1.0, vec_norm_inf(sol_z[:]))
  assert_true(vec_norm_inf(rz[:]) / z_norm < 1.0e-8)

  // Verify Int64 memory-budget guard rejects explicit-Kronecker dim=300
  let mut guarded = false
  check_direct_psd_memory_budget([PSDTriangleConeT(300)][:]) catch {
    SolverError::BadInputData(msg) => guarded = msg.contains("SIZE_GUARD")
    _ => ()
  }
  assert_true(guarded)
}
