///|
/// All 7 Clarabel cone implementations and CompositeCone dispatch:
/// ZeroCone, NonnegativeCone, SecondOrderCone (dense + sparse-expanded),
/// ExponentialCone, PowerCone, GenPowerCone, and PSDTriangleCone (pure-MoonBit).

///|
priv struct ZeroCone {
  dim : Int32
}

///|
fn ZeroCone::new(dim : Int32) -> ZeroCone {
  { dim, }
}

///|
priv struct NonnegativeCone {
  dim : Int32
  w : Array[Double]
  lambda : Array[Double]
}

///|
fn NonnegativeCone::new(dim : Int32) -> NonnegativeCone {
  { dim, w: Array::make(dim, 0.0), lambda: Array::make(dim, 0.0), }
}

///|
priv struct SOCSparseData {
  u : Array[Double]
  v : Array[Double]
  mut d : Double
}

///|
fn SOCSparseData::new(dim : Int32) -> SOCSparseData {
  { u: Array::make(dim, 0.0), v: Array::make(dim, 0.0), d: 1.0, }
}

///|
priv struct SecondOrderCone {
  dim : Int32
  w : Array[Double]
  lambda : Array[Double]
  mut eta : Double
  sparse_data : SOCSparseData?
}

///|
const SOC_NO_EXPANSION_MAX_SIZE : Int32 = 4

///|
fn SecondOrderCone::new(dim : Int32) -> SecondOrderCone {
  if dim < 2 {
    abort("SecondOrderCone dimension must be >= 2")
  }
  let sparse_data = if dim > SOC_NO_EXPANSION_MAX_SIZE {
    Some(SOCSparseData::new(dim))
  } else {
    None
  }
  {
    dim,
    w: Array::make(dim, 0.0),
    lambda: Array::make(dim, 0.0),
    eta: 0.0,
    sparse_data,
  }
}

///|
priv struct ExponentialCone {
  h_dual : DenseSym3
  hs : DenseSym3
  grad : Array[Double] // len 3
  z : Array[Double] // len 3
}

///|
fn ExponentialCone::new() -> ExponentialCone {
  {
    h_dual: DenseSym3::zeros(),
    hs: DenseSym3::zeros(),
    grad: Array::make(3, 0.0),
    z: Array::make(3, 0.0),
  }
}

///|
priv struct PowerCone {
  alpha : Double
  h_dual : DenseSym3
  hs : DenseSym3
  grad : Array[Double] // len 3
  z : Array[Double] // len 3
}

///|
fn PowerCone::new(alpha : Double) -> PowerCone {
  {
    alpha,
    h_dual: DenseSym3::zeros(),
    hs: DenseSym3::zeros(),
    grad: Array::make(3, 0.0),
    z: Array::make(3, 0.0),
  }
}

///|
priv struct GenPowerCone {
  alpha : Array[Double]
  dim2 : Int32
  grad : Array[Double]
  z : Array[Double]
  mut mu : Double
  p : Array[Double]
  q : Array[Double]
  r : Array[Double]
  d1 : Array[Double]
  mut d2 : Double
  psi : Double
  work : Array[Double]
  work_pb : Array[Double]
}

///|
fn GenPowerCone::new(alpha : Array[Double], dim2 : Int32) -> GenPowerCone {
  let dim1 = alpha.length()
  let dim = dim1 + dim2
  let mut sumsq_a = 0.0
  for a in alpha {
    sumsq_a += a * a
  }
  {
    alpha: alpha.copy(),
    dim2,
    grad: Array::make(dim, 0.0),
    z: Array::make(dim, 0.0),
    mu: 1.0,
    p: Array::make(dim, 0.0),
    q: Array::make(dim1, 0.0),
    r: Array::make(dim2, 0.0),
    d1: Array::make(dim1, 0.0),
    d2: 0.0,
    psi: 1.0 / sumsq_a,
    work: Array::make(dim, 0.0),
    work_pb: Array::make(dim, 0.0),
  }
}

///|
priv struct PSDTriangleCone {
  n : Int32
  numel : Int32
  chol1 : DenseCholesky
  chol2 : DenseCholesky
  svd : DenseSVD
  eig : DenseEig
  lambda : Array[Double]
  lambda_isqrt : Array[Double]
  r_mat : DenseMat
  rinv_mat : DenseMat
  hs_mat : DenseMat
  workmat1 : DenseMat
  workmat2 : DenseMat
  workmat3 : DenseMat
  workvec : Array[Double]
}

///|
fn PSDTriangleCone::new(n : Int32) -> PSDTriangleCone {
  let bm = triangular_number(n)
  {
    n,
    numel: bm,
    chol1: DenseCholesky::new(n),
    chol2: DenseCholesky::new(n),
    svd: DenseSVD::new(n),
    eig: DenseEig::new(n),
    lambda: Array::make(n, 0.0),
    lambda_isqrt: Array::make(n, 0.0),
    r_mat: DenseMat::zeros(n, n),
    rinv_mat: DenseMat::zeros(n, n),
    hs_mat: DenseMat::zeros(bm, bm),
    workmat1: DenseMat::zeros(n, n),
    workmat2: DenseMat::zeros(n, n),
    workmat3: DenseMat::zeros(n, n),
    workvec: Array::make(bm, 0.0),
  }
}

///|
priv enum ConeImpl {
  Zero(ZeroCone)
  Nonneg(NonnegativeCone)
  SOC(SecondOrderCone)
  Exp(ExponentialCone)
  Pow(PowerCone)
  GenPow(GenPowerCone)
  PSD(PSDTriangleCone)
}

///|
fn make_cone_impl(t : SupportedConeT) -> ConeImpl {
  match t {
    ZeroConeT(dim) => Zero(ZeroCone::new(dim))
    NonnegativeConeT(dim) => Nonneg(NonnegativeCone::new(dim))
    SecondOrderConeT(dim) => SOC(SecondOrderCone::new(dim))
    ExponentialConeT => Exp(ExponentialCone::new())
    PowerConeT(a) => Pow(PowerCone::new(a))
    GenPowerConeT(a, d2) => GenPow(GenPowerCone::new(a, d2))
    PSDTriangleConeT(dim) => PSD(PSDTriangleCone::new(dim))
  }
}

///|
/// Collapse consecutive nonnegative / singleton cones and drop empty cones.
pub fn collapse_cones(
  cones : ArrayView[SupportedConeT],
) -> Array[SupportedConeT] {
  let out : Array[SupportedConeT] = []
  let mut i = 0
  let len = cones.length()
  while i < len {
    let c = cones[i]
    if c.nvars() == 0 {
      i += 1
      continue
    }
    let is_collapsible = match c {
      NonnegativeConeT(_) => true
      SecondOrderConeT(d) => d == 1
      PSDTriangleConeT(d) => d == 1
      _ => false
    }
    if is_collapsible {
      let mut total = c.nvars()
      i += 1
      while i < len {
        let nxt = cones[i]
        if nxt.nvars() == 0 {
          i += 1
          continue
        }
        match nxt {
          NonnegativeConeT(d) => {
            total += d
            i += 1
          }
          SecondOrderConeT(1) => {
            total += 1
            i += 1
          }
          PSDTriangleConeT(1) => {
            total += 1
            i += 1
          }
          _ => break
        }
      }
      out.push(NonnegativeConeT(total))
    } else {
      out.push(c)
      i += 1
    }
  }
  out
}

///|
/// Internal composite cone holding all active cones in a problem.
priv struct CompositeCone {
  cones : Array[ConeImpl]
  numel : Int32
  degree : Int32
  rng_starts : Array[Int32]
  rng_lens : Array[Int32]
  blk_starts : Array[Int32]
  blk_lens : Array[Int32]
  symmetric : Bool
  allows_pd : Bool
}

///|
fn ConeImpl::degree(self : ConeImpl) -> Int32 {
  match self {
    Zero(_) => 0
    Nonneg(c) => c.dim
    SOC(_) => 1
    Exp(_) => 3
    Pow(_) => 3
    GenPow(c) => c.alpha.length() + 1
    PSD(c) => c.n
  }
}

///|
fn ConeImpl::numel(self : ConeImpl) -> Int32 {
  match self {
    Zero(c) => c.dim
    Nonneg(c) => c.dim
    SOC(c) => c.dim
    Exp(_) => 3
    Pow(_) => 3
    GenPow(c) => c.alpha.length() + c.dim2
    PSD(c) => c.numel
  }
}

///|
fn ConeImpl::is_symmetric(self : ConeImpl) -> Bool {
  match self {
    Zero(_) | Nonneg(_) | SOC(_) | PSD(_) => true
    Exp(_) | Pow(_) | GenPow(_) => false
  }
}

///|
fn ConeImpl::is_sparse_expandable(self : ConeImpl) -> Bool {
  match self {
    SOC(c) => c.sparse_data is Some(_)
    GenPow(_) => true
    _ => false
  }
}

///|
fn ConeImpl::allows_primal_dual_scaling(self : ConeImpl) -> Bool {
  match self {
    GenPow(_) => false
    _ => true
  }
}

///|
fn ConeImpl::hs_is_diagonal(self : ConeImpl) -> Bool {
  match self {
    Zero(_) | Nonneg(_) | GenPow(_) => true
    SOC(c) => c.sparse_data is Some(_)
    Exp(_) | Pow(_) | PSD(_) => false
  }
}

///|
fn CompositeCone::new(types : ArrayView[SupportedConeT]) -> CompositeCone {
  let cones : Array[ConeImpl] = []
  let mut numel = 0
  let mut degree = 0
  let mut symmetric = true
  let mut allows_pd = true
  let rng_starts : Array[Int32] = []
  let rng_lens : Array[Int32] = []
  let blk_starts : Array[Int32] = []
  let blk_lens : Array[Int32] = []
  let mut r_pos = 0
  let mut b_pos = 0
  for i in 0..<types.length() {
    let c = make_cone_impl(types[i])
    symmetric = symmetric && c.is_symmetric()
    allows_pd = allows_pd && c.allows_primal_dual_scaling()
    let nv = c.numel()
    let dg = c.degree()
    let bsz = if c.hs_is_diagonal() { nv } else { triangular_number(nv) }
    rng_starts.push(r_pos)
    rng_lens.push(nv)
    blk_starts.push(b_pos)
    blk_lens.push(bsz)
    r_pos += nv
    b_pos += bsz
    numel += nv
    degree += dg
    cones.push(c)
  }
  {
    cones,
    numel,
    degree,
    rng_starts,
    rng_lens,
    blk_starts,
    blk_lens,
    symmetric,
    allows_pd,
  }
}

// =========================================================================
// Nonsymmetric cone mathematical utilities (Wright-Omega, Newton-Raphson, etc.)
// =========================================================================

///|
fn wright_omega(z : Double) -> Double {
  if z < 0.0 {
    abort("wright_omega argument < 0")
  }
  let mut w = 0.0
  if z < 1.0 + @math.PI {
    let zm1 = z - 1.0
    let mut p = zm1
    w = 1.0 + p * 0.5
    p *= zm1
    w += p * (1.0 / 16.0)
    p *= zm1
    w -= p * (1.0 / 192.0)
    p *= zm1
    w -= p * (1.0 / 3072.0)
    p *= zm1
    w += p * (13.0 / 61440.0)
  } else {
    let logz = logsafe(z)
    let zinv = 1.0 / z
    w = z - logz
    let mut q = logz * zinv
    w += q
    q *= zinv
    w += q * (logz * 0.5 - 1.0)
    q *= zinv
    w += q * (logz * logz / 3.0 - logz * 1.5 + 1.0)
  }
  let mut r = z - w - logsafe(w)
  for _ in 0..<2 {
    let wp1 = w + 1.0
    let t = wp1 * (wp1 + r * 2.0 / 3.0)
    w *= 1.0 + r / wp1 * (t - r * 0.5) / (t - r)
    let r4 = r * r * r * r
    let wp1_2 = wp1 * wp1
    let wp1_6 = wp1_2 * wp1_2 * wp1_2
    r = (w * w * 2.0 - w * 8.0 - 1.0) / (wp1_6 * 72.0) * r4
  }
  w
}

///|
fn newton_raphson_onesided(
  x0 : Double,
  f0 : (Double) -> Double,
  f1 : (Double) -> Double,
) -> Double {
  let mut x = x0
  let sqrt_eps = EPSILON.sqrt()
  for _ in 0..<100 {
    let dfdx = f1(x)
    let dx = -f0(x) / dfdx
    if dx < EPSILON || (dx / x).abs() < sqrt_eps || dfdx.abs() < EPSILON {
      break
    }
    x += dx
  }
  x
}

///|
fn backtrack_search(
  dq : MutSlice[Double],
  q : MutSlice[Double],
  alpha_init : Double,
  alpha_min : Double,
  step : Double,
  is_in_cone : (MutSlice[Double]) -> Bool,
  work : MutSlice[Double],
) -> Double {
  let mut alpha = alpha_init
  while true {
    slice_waxpby(work, 1.0, q, alpha, dq)
    if is_in_cone(work) {
      break
    }
    alpha *= step
    if alpha < alpha_min {
      alpha = 0.0
      break
    }
  }
  alpha
}

///|
fn update_3d_hs_primal_dual(
  h_dual : DenseSym3,
  hs : DenseSym3,
  grad : Array[Double],
  zt : Array[Double],
  s : MutSlice[Double],
  z : MutSlice[Double],
) -> Unit {
  let dot_sz = slice_dot(s, z)
  let mu = dot_sz / 3.0
  let mut mut_val = 0.0
  for i in 0..<3 {
    mut_val += grad[i] * zt[i]
  }
  let mut_scaled = mut_val / 3.0
  let ds0 = s[0] + mu * grad[0]
  let ds1 = s[1] + mu * grad[1]
  let ds2 = s[2] + mu * grad[2]
  let dz0 = z[0] + mu * zt[0]
  let dz1 = z[1] + mu * zt[1]
  let dz2 = z[2] + mu * zt[2]
  let dot_dsz = ds0 * dz0 + ds1 * dz1 + ds2 * dz2
  let de1 = mu * mut_scaled - 1.0
  let de2 = h_dual.quad_form(zt[:], zt[:]) - 3.0 * mut_scaled * mut_scaled
  if de1.abs() > EPSILON.sqrt() &&
    de2.abs() > EPSILON &&
    dot_sz > 0.0 &&
    dot_dsz > 0.0 {
    let tmp_arr = [0.0, 0.0, 0.0]
    let tmp = MutSlice::from_array(tmp_arr)
    let zt_s = MutSlice::from_array(zt)
    h_dual.mul(tmp, zt_s)
    for i in 0..<3 {
      tmp[i] = mut_scaled * grad[i] - tmp[i]
    }
    hs.copy_from(h_dual)
    for i in 0..<3 {
      for j in i..<3 {
        let cur = hs.get(i, j)
        hs.set(i, j, cur - (grad[i] * grad[j] / 3.0 + tmp[i] * tmp[j] / de2))
      }
    }
    let t = mu * hs.norm_fro()
    let ax0 = z[1] * zt[2] - z[2] * zt[1]
    let ax1 = z[2] * zt[0] - z[0] * zt[2]
    let ax2 = z[0] * zt[1] - z[1] * zt[0]
    let ax_n = (ax0 * ax0 + ax1 * ax1 + ax2 * ax2).sqrt()
    let nx0 = if ax_n > 0.0 { ax0 / ax_n } else { 0.0 }
    let nx1 = if ax_n > 0.0 { ax1 / ax_n } else { 0.0 }
    let nx2 = if ax_n > 0.0 { ax2 / ax_n } else { 0.0 }
    let ds = [ds0, ds1, ds2]
    let ax = [nx0, nx1, nx2]
    for i in 0..<3 {
      for j in i..<3 {
        hs.set(
          i,
          j,
          s[i] * s[j] / dot_sz + ds[i] * ds[j] / dot_dsz + t * ax[i] * ax[j],
        )
      }
    }
  } else {
    hs.scaled_from(mu, h_dual)
  }
}

// =========================================================================
// ExponentialCone internals
// =========================================================================

///|
fn exp_is_primal_feasible(s : MutSlice[Double]) -> Bool {
  if s[2] > 0.0 && s[1] > 0.0 {
    let res = s[1] * logsafe(s[2] / s[1]) - s[0]
    if res > 0.0 {
      return true
    }
  }
  false
}

///|
fn exp_is_dual_feasible(z : MutSlice[Double]) -> Bool {
  if z[2] > 0.0 && z[0] < 0.0 {
    let res = z[1] - z[0] - z[0] * logsafe(-z[2] / z[0])
    if res > 0.0 {
      return true
    }
  }
  false
}

///|
fn exp_gradient_primal(s : MutSlice[Double]) -> Array[Double] {
  let w = wright_omega(1.0 - s[0] / s[1] - logsafe(s[1] / s[2]))
  let g0 = 1.0 / ((w - 1.0) * s[1])
  let g1 = g0 + g0 * logsafe(w * s[1] / s[2]) - 1.0 / s[1]
  let g2 = w / ((1.0 - w) * s[2])
  [g0, g1, g2]
}

///|
fn exp_barrier_primal(s : MutSlice[Double]) -> Double {
  let w = wright_omega(1.0 - s[0] / s[1] - logsafe(s[1] / s[2]))
  let ww = (w - 1.0) * (w - 1.0) / w
  -logsafe(ww) - logsafe(s[1]) * 2.0 - logsafe(s[2]) - 3.0
}

///|
fn exp_barrier_dual(z : MutSlice[Double]) -> Double {
  let l = logsafe(-z[2] / z[0])
  -logsafe(-z[2] * z[0]) - logsafe(z[1] - z[0] - z[0] * l)
}

///|
fn ExponentialCone::update_dual_grad_h(
  self : ExponentialCone,
  z : MutSlice[Double],
) -> Unit {
  let l = logsafe(-z[2] / z[0])
  let r = -z[0] * l - z[0] + z[1]
  let c2 = 1.0 / r
  self.grad[0] = c2 * l - 1.0 / z[0]
  self.grad[1] = -c2
  self.grad[2] = (c2 * z[0] - 1.0) / z[2]
  self.h_dual.set(
    0,
    0,
    (r * r - z[0] * r + l * l * z[0] * z[0]) / (r * z[0] * z[0] * r),
  )
  self.h_dual.set(0, 1, -l / (r * r))
  self.h_dual.set(1, 1, 1.0 / (r * r))
  self.h_dual.set(0, 2, (z[1] - z[0]) / (r * r * z[2]))
  self.h_dual.set(1, 2, -z[0] / (r * r * z[2]))
  self.h_dual.set(
    2,
    2,
    (r * r - z[0] * r + z[0] * z[0]) / (r * r * z[2] * z[2]),
  )
}

///|
fn ExponentialCone::higher_correction(
  self : ExponentialCone,
  eta : MutSlice[Double],
  ds : MutSlice[Double],
  v : MutSlice[Double],
) -> Unit {
  let u = [0.0, 0.0, 0.0]
  let chol = DenseSym3::zeros()
  if !chol.cholesky_factor(self.h_dual) {
    slice_fill(eta, 0.0)
    return
  }
  chol.cholesky_solve(u, [ds[0], ds[1], ds[2]])
  let z = self.z
  eta[1] = 1.0
  eta[2] = -z[0] / z[2]
  eta[0] = logsafe(eta[2])
  let psi = z[0] * eta[0] - z[0] + z[1]
  let dot_psi_u = u[0] * eta[0] + u[1] * eta[1] + u[2] * eta[2]
  let dot_psi_v = v[0] * eta[0] + v[1] * eta[1] + v[2] * eta[2]
  let coef = (
      (
        u[0] * (v[0] / z[0] - v[2] / z[2]) +
        u[2] * (z[0] * v[2] / z[2] - v[0]) / z[2]
      ) *
      psi -
      2.0 * dot_psi_u * dot_psi_v
    ) /
    (psi * psi * psi)
  slice_scale(eta, coef)
  let inv_psi2 = 1.0 / (psi * psi)
  eta[0] += (1.0 / psi - 2.0 / z[0]) * u[0] * v[0] / (z[0] * z[0]) -
    u[2] * v[2] / (z[2] * z[2]) / psi +
    dot_psi_u * inv_psi2 * (v[0] / z[0] - v[2] / z[2]) +
    dot_psi_v * inv_psi2 * (u[0] / z[0] - u[2] / z[2])
  eta[2] += 2.0 * (z[0] / psi - 1.0) * u[2] * v[2] / (z[2] * z[2] * z[2]) -
    (u[2] * v[0] + u[0] * v[2]) / (z[2] * z[2]) / psi +
    dot_psi_u * inv_psi2 * (z[0] * v[2] / (z[2] * z[2]) - v[0] / z[2]) +
    dot_psi_v * inv_psi2 * (z[0] * u[2] / (z[2] * z[2]) - u[0] / z[2])
  slice_scale(eta, 0.5)
}

// =========================================================================
// PowerCone internals
// =========================================================================

///|
fn pow_is_primal_feasible(alpha : Double, s : MutSlice[Double]) -> Bool {
  if s[0] > 0.0 && s[1] > 0.0 {
    let res = @math.exp(
        2.0 * alpha * logsafe(s[0]) + 2.0 * (1.0 - alpha) * logsafe(s[1]),
      ) -
      s[2] * s[2]
    if res > 0.0 {
      return true
    }
  }
  false
}

///|
fn pow_is_dual_feasible(alpha : Double, z : MutSlice[Double]) -> Bool {
  if z[0] > 0.0 && z[1] > 0.0 {
    let res = @math.exp(
        2.0 * alpha * logsafe(z[0] / alpha) +
        2.0 * (1.0 - alpha) * logsafe(z[1] / (1.0 - alpha)),
      ) -
      z[2] * z[2]
    if res > 0.0 {
      return true
    }
  }
  false
}

///|
fn newton_raphson_powcone(s3 : Double, phi : Double, alpha : Double) -> Double {
  let x0 = -1.0 / s3 +
    (2.0 * s3 + (phi * phi / (s3 * s3) + 3.0 * phi).sqrt()) / (phi - s3 * s3)
  let t0 = -2.0 * alpha * logsafe(alpha) -
    2.0 * (1.0 - alpha) * logsafe(1.0 - alpha)
  let f0 = fn(x : Double) -> Double {
    let t1 = x * x
    let t2 = 2.0 * x / s3
    2.0 * alpha * logsafe(2.0 * alpha * t1 + (1.0 + alpha) * t2) +
    2.0 * (1.0 - alpha) * logsafe(2.0 * (1.0 - alpha) * t1 + (2.0 - alpha) * t2) -
    logsafe(phi) -
    logsafe(t1 + t2) -
    2.0 * logsafe(t2) +
    t0
  }
  let f1 = fn(x : Double) -> Double {
    let t1 = x * x
    let t2 = 2.0 * x / s3
    2.0 * alpha * alpha / (alpha * x + (1.0 + alpha) / s3) +
    2.0 *
    (1.0 - alpha) *
    (1.0 - alpha) /
    ((1.0 - alpha) * x + (2.0 - alpha) / s3) -
    2.0 * (x + 1.0 / s3) / (t1 + t2)
  }
  newton_raphson_onesided(x0, f0, f1)
}

///|
fn pow_gradient_primal(alpha : Double, s : MutSlice[Double]) -> Array[Double] {
  let phi = @math.pow(s[0], 2.0 * alpha) * @math.pow(s[1], 2.0 - 2.0 * alpha)
  let abs_s = s[2].abs()
  if abs_s > EPSILON {
    let mut g2 = newton_raphson_powcone(abs_s, phi, alpha)
    if s[2] < 0.0 {
      g2 = -g2
    }
    let g0 = -(alpha * g2 * s[2] + 1.0 + alpha) / s[0]
    let g1 = -((1.0 - alpha) * g2 * s[2] + 2.0 - alpha) / s[1]
    [g0, g1, g2]
  } else {
    [-(1.0 + alpha) / s[0], -(2.0 - alpha) / s[1], 0.0]
  }
}

///|
fn pow_barrier_primal(alpha : Double, s : MutSlice[Double]) -> Double {
  let g = pow_gradient_primal(alpha, s)
  let term = @math.pow(-g[0] / alpha, 2.0 * alpha) *
    @math.pow(-g[1] / (1.0 - alpha), 2.0 - 2.0 * alpha) -
    g[2] * g[2]
  logsafe(term) + (1.0 - alpha) * logsafe(-g[0]) + alpha * logsafe(-g[1]) - 3.0
}

///|
fn pow_barrier_dual(alpha : Double, z : MutSlice[Double]) -> Double {
  let arg1 = @math.pow(z[0] / alpha, 2.0 * alpha) *
    @math.pow(z[1] / (1.0 - alpha), 2.0 - 2.0 * alpha) -
    z[2] * z[2]
  -logsafe(arg1) - (1.0 - alpha) * logsafe(z[0]) - alpha * logsafe(z[1])
}

///|
fn PowerCone::update_dual_grad_h(
  self : PowerCone,
  z : MutSlice[Double],
) -> Unit {
  let alpha = self.alpha
  let phi = @math.pow(z[0] / alpha, 2.0 * alpha) *
    @math.pow(z[1] / (1.0 - alpha), 2.0 - 2.0 * alpha)
  let psi = phi - z[2] * z[2]
  let gp0 = 2.0 * alpha * phi / (z[0] * psi)
  let gp1 = 2.0 * (1.0 - alpha) * phi / (z[1] * psi)
  let gp2 = -2.0 * z[2] / psi
  self.h_dual.set(
    0,
    0,
    gp0 * gp0 -
    2.0 * alpha * (2.0 * alpha - 1.0) * phi / (z[0] * z[0] * psi) +
    (1.0 - alpha) / (z[0] * z[0]),
  )
  self.h_dual.set(
    0,
    1,
    gp0 * gp1 - 4.0 * alpha * (1.0 - alpha) * phi / (z[0] * z[1] * psi),
  )
  self.h_dual.set(
    1,
    1,
    gp1 * gp1 -
    2.0 * (1.0 - alpha) * (1.0 - 2.0 * alpha) * phi / (z[1] * z[1] * psi) +
    alpha / (z[1] * z[1]),
  )
  self.h_dual.set(0, 2, gp0 * gp2)
  self.h_dual.set(1, 2, gp1 * gp2)
  self.h_dual.set(2, 2, gp2 * gp2 + 2.0 / psi)
  self.grad[0] = -gp0 - (1.0 - alpha) / z[0]
  self.grad[1] = -gp1 - alpha / z[1]
  self.grad[2] = -gp2
}

///|
fn PowerCone::higher_correction(
  self : PowerCone,
  eta : MutSlice[Double],
  ds : MutSlice[Double],
  v : MutSlice[Double],
) -> Unit {
  let u = [0.0, 0.0, 0.0]
  let hpsi = DenseSym3::zeros()
  if !hpsi.cholesky_factor(self.h_dual) {
    slice_fill(eta, 0.0)
    return
  }
  hpsi.cholesky_solve(u, [ds[0], ds[1], ds[2]])
  let z = self.z
  let alpha = self.alpha
  let phi = @math.pow(z[0] / alpha, 2.0 * alpha) *
    @math.pow(z[1] / (1.0 - alpha), 2.0 - 2.0 * alpha)
  let psi = phi - z[2] * z[2]
  eta[0] = 2.0 * alpha * phi / z[0]
  eta[1] = 2.0 * (1.0 - alpha) * phi / z[1]
  eta[2] = -2.0 * z[2]
  hpsi.set(0, 1, 4.0 * alpha * (1.0 - alpha) * phi / (z[0] * z[1]))
  hpsi.set(0, 0, 2.0 * alpha * (2.0 * alpha - 1.0) * phi / (z[0] * z[0]))
  hpsi.set(0, 2, 0.0)
  hpsi.set(
    1,
    1,
    2.0 * (1.0 - alpha) * (1.0 - 2.0 * alpha) * phi / (z[1] * z[1]),
  )
  hpsi.set(1, 2, 0.0)
  hpsi.set(2, 2, -2.0)
  let dot_psi_u = u[0] * eta[0] + u[1] * eta[1] + u[2] * eta[2]
  let dot_psi_v = v[0] * eta[0] + v[1] * eta[1] + v[2] * eta[2]
  let hpsi_v_arr = [0.0, 0.0, 0.0]
  let hpsi_v = MutSlice::from_array(hpsi_v_arr)
  let v3 = MutSlice::from_array([v[0], v[1], v[2]])
  hpsi.mul(hpsi_v, v3)
  let u_dot_hpsiv = u[0] * hpsi_v[0] + u[1] * hpsi_v[1] + u[2] * hpsi_v[2]
  let coef = (u_dot_hpsiv * psi - 2.0 * dot_psi_u * dot_psi_v) /
    (psi * psi * psi)
  let coef2 = 4.0 *
    alpha *
    (2.0 * alpha - 1.0) *
    (1.0 - alpha) *
    phi *
    (u[0] / z[0] - u[1] / z[1]) *
    (v[0] / z[0] - v[1] / z[1]) /
    psi
  let inv_psi2 = 1.0 / (psi * psi)
  eta[0] = coef * eta[0] -
    2.0 * (1.0 - alpha) * u[0] * v[0] / (z[0] * z[0] * z[0]) +
    coef2 / z[0] +
    hpsi_v[0] * dot_psi_u * inv_psi2
  eta[1] = coef * eta[1] -
    2.0 * alpha * u[1] * v[1] / (z[1] * z[1] * z[1]) -
    coef2 / z[1] +
    hpsi_v[1] * dot_psi_u * inv_psi2
  eta[2] = coef * eta[2] + hpsi_v[2] * dot_psi_u * inv_psi2
  let hpsi_u_arr = [0.0, 0.0, 0.0]
  let hpsi_u = MutSlice::from_array(hpsi_u_arr)
  hpsi.mul(hpsi_u, MutSlice::from_array(u))
  slice_axpby(eta, dot_psi_v * inv_psi2, hpsi_u, 1.0)
  slice_scale(eta, 0.5)
}

// =========================================================================
// GenPowerCone internals
// =========================================================================

///|
fn GenPowerCone::is_primal_feasible(
  self : GenPowerCone,
  s : MutSlice[Double],
) -> Bool {
  let dim1 = self.alpha.length()
  for i in 0..<dim1 {
    if s[i] <= 0.0 {
      return false
    }
  }
  let mut log_prod = 0.0
  for i in 0..<dim1 {
    log_prod += 2.0 * self.alpha[i] * logsafe(s[i])
  }
  let tail_sq = slice_sumsq(s.sub(dim1, dim1 + self.dim2))
  @math.exp(log_prod) - tail_sq > 0.0
}

///|
fn GenPowerCone::is_dual_feasible(
  self : GenPowerCone,
  z : MutSlice[Double],
) -> Bool {
  let dim1 = self.alpha.length()
  for i in 0..<dim1 {
    if z[i] <= 0.0 {
      return false
    }
  }
  let mut log_prod = 0.0
  for i in 0..<dim1 {
    log_prod += 2.0 * self.alpha[i] * logsafe(z[i] / self.alpha[i])
  }
  let tail_sq = slice_sumsq(z.sub(dim1, dim1 + self.dim2))
  @math.exp(log_prod) - tail_sq > 0.0
}

///|
fn GenPowerCone::barrier_dual(
  self : GenPowerCone,
  z : MutSlice[Double],
) -> Double {
  let dim1 = self.alpha.length()
  let mut res = 0.0
  for i in 0..<dim1 {
    res += 2.0 * self.alpha[i] * logsafe(z[i] / self.alpha[i])
  }
  let r_exp = @math.exp(res) - slice_sumsq(z.sub(dim1, dim1 + self.dim2))
  let mut barrier = -logsafe(r_exp)
  for i in 0..<dim1 {
    barrier -= logsafe(z[i]) * (1.0 - self.alpha[i])
  }
  barrier
}

///|
fn newton_raphson_genpowcone(
  norm_r : Double,
  p : MutSlice[Double],
  phi : Double,
  alpha : Array[Double],
  psi : Double,
) -> Double {
  let x0 = -1.0 / norm_r +
    (psi * norm_r + ((phi / (norm_r * norm_r) + psi * psi - 1.0) * phi).sqrt()) /
    (phi - norm_r * norm_r)
  let f0 = fn(x : Double) -> Double {
    let mut f = -logsafe(2.0 * x / norm_r + x * x)
    for i in 0..<alpha.length() {
      let ai = alpha[i]
      f += 2.0 * ai * (logsafe(x * norm_r + (1.0 + ai) / ai) - logsafe(p[i]))
    }
    f
  }
  let f1 = fn(x : Double) -> Double {
    let mut f = -(2.0 * x + 2.0 / norm_r) / (x * x + 2.0 * x / norm_r)
    for i in 0..<alpha.length() {
      let ai = alpha[i]
      f += 2.0 * ai * norm_r / (norm_r * x + (1.0 + ai) / ai)
    }
    f
  }
  newton_raphson_onesided(x0, f0, f1)
}

///|
fn GenPowerCone::gradient_primal(
  self : GenPowerCone,
  g : MutSlice[Double],
  s : MutSlice[Double],
) -> Unit {
  let dim1 = self.alpha.length()
  let mut phi = 1.0
  for i in 0..<dim1 {
    phi *= @math.pow(s[i], 2.0 * self.alpha[i])
  }
  let p = s.sub(0, dim1)
  let r = s.sub(dim1, dim1 + self.dim2)
  let gp = g.sub(0, dim1)
  let gr = g.sub(dim1, dim1 + self.dim2)
  let norm_r = slice_norm(r)
  if norm_r > EPSILON {
    let g1 = newton_raphson_genpowcone(norm_r, p, phi, self.alpha, self.psi)
    for i in 0..<self.dim2 {
      gr[i] = g1 / norm_r * r[i]
    }
    for i in 0..<dim1 {
      let ai = self.alpha[i]
      gp[i] = -(1.0 + ai + ai * g1 * norm_r) / p[i]
    }
  } else {
    slice_fill(gr, 0.0)
    for i in 0..<dim1 {
      gp[i] = -(1.0 + self.alpha[i]) / p[i]
    }
  }
}

///|
fn GenPowerCone::barrier_primal(
  self : GenPowerCone,
  s : MutSlice[Double],
) -> Double {
  let g = MutSlice::from_array(self.work_pb)
  self.gradient_primal(g, s)
  slice_negate(g)
  -self.barrier_dual(g) - (self.alpha.length() + 1).to_double()
}

///|
fn GenPowerCone::update_dual_grad_h(
  self : GenPowerCone,
  z : MutSlice[Double],
) -> Unit {
  let dim1 = self.alpha.length()
  let mut phi = 1.0
  for i in 0..<dim1 {
    phi *= @math.pow(z[i] / self.alpha[i], 2.0 * self.alpha[i])
  }
  let norm2w = slice_sumsq(z.sub(dim1, dim1 + self.dim2))
  let zeta = phi - norm2w
  // Compute grad and tau (stored in self.q)
  for i in 0..<dim1 {
    let ai = self.alpha[i]
    let tau_i = 2.0 * ai / z[i]
    self.q[i] = tau_i
    self.grad[i] = -tau_i * phi / zeta - (1.0 - ai) / z[i]
  }
  for i in 0..<self.dim2 {
    self.grad[dim1 + i] = 2.0 / zeta * z[dim1 + i]
  }
  let p0 = (phi * (phi + norm2w) * 0.5).sqrt()
  let p1 = -2.0 * phi / p0
  let q0 = (zeta * phi * 0.5).sqrt()
  let r1 = 2.0 * (zeta / (phi + norm2w)).sqrt()
  for i in 0..<dim1 {
    let ai = self.alpha[i]
    self.d1[i] = self.q[i] * phi / (zeta * z[i]) + (1.0 - ai) / (z[i] * z[i])
  }
  self.d2 = 2.0 / zeta
  for i in 0..<dim1 {
    self.p[i] = p0 / zeta * self.q[i]
    self.q[i] = self.q[i] * (q0 / zeta)
  }
  for i in 0..<self.dim2 {
    self.p[dim1 + i] = p1 / zeta * z[dim1 + i]
    self.r[i] = r1 / zeta * z[dim1 + i]
  }
}

// =========================================================================
// SecondOrderCone internals
// =========================================================================

///|
fn soc_residual(z : MutSlice[Double]) -> Double {
  let z1norm = slice_norm(z.sub(1, z.length()))
  (z[0] - z1norm) * (z[0] + z1norm)
}

///|
fn sqrt_soc_residual(z : MutSlice[Double]) -> Double {
  let res = soc_residual(z)
  if res > 0.0 {
    res.sqrt()
  } else {
    0.0
  }
}

///|
fn soc_residual_shifted(
  z : MutSlice[Double],
  dz : MutSlice[Double],
  alpha : Double,
) -> Double {
  let x0 = z[0] + alpha * dz[0]
  let x1norm = slice_norm_shifted(
    z.sub(1, z.length()),
    dz.sub(1, dz.length()),
    alpha,
  )
  (x0 - x1norm) * (x0 + x1norm)
}

///|
fn soc_step_length(
  x : MutSlice[Double],
  y : MutSlice[Double],
  alpha_max_in : Double,
) -> Double {
  let mut alpha_max = alpha_max_in
  if x[0] >= 0.0 && y[0] < 0.0 {
    alpha_max = @cmp.minimum(alpha_max, -x[0] / y[0])
  }
  let a = soc_residual(y)
  let x1 = x.sub(1, x.length())
  let y1 = y.sub(1, y.length())
  let b = 2.0 * (x[0] * y[0] - slice_dot(x1, y1))
  let c = @cmp.maximum(0.0, soc_residual(x))
  let d = b * b - 4.0 * a * c
  if (a > 0.0 && b > 0.0) || d < 0.0 {
    return alpha_max
  } else if a == 0.0 {
    return alpha_max
  } else if c == 0.0 {
    return if a >= 0.0 { alpha_max } else { 0.0 }
  }
  let t = if b >= 0.0 { -b - d.sqrt() } else { -b + d.sqrt() }
  let r1 = 2.0 * c / t
  let r2 = t / (2.0 * a)
  let r1c = if r1 < 0.0 { @double.infinity } else { r1 }
  let r2c = if r2 < 0.0 { @double.infinity } else { r2 }
  @cmp.minimum(alpha_max, @cmp.minimum(r1c, r2c))
}

///|
fn soc_circ_op(
  x : MutSlice[Double],
  y : MutSlice[Double],
  z : MutSlice[Double],
) -> Unit {
  x[0] = slice_dot(y, z)
  let y0 = y[0]
  let z0 = z[0]
  slice_waxpby(
    x.sub(1, x.length()),
    y0,
    z.sub(1, z.length()),
    z0,
    y.sub(1, y.length()),
  )
}

///|
fn soc_inv_circ_op(
  x : MutSlice[Double],
  y : MutSlice[Double],
  z : MutSlice[Double],
) -> Unit {
  let p = soc_residual(y)
  let pinv = 1.0 / p
  let y1 = y.sub(1, y.length())
  let z1 = z.sub(1, z.length())
  let v = slice_dot(y1, z1)
  x[0] = (y[0] * z[0] - v) * pinv
  let c1 = pinv * (v / y[0] - z[0])
  let c2 = 1.0 / y[0]
  slice_waxpby(x.sub(1, x.length()), c1, y1, c2, z1)
}

///|
fn soc_mul_w(
  y : MutSlice[Double],
  x : MutSlice[Double],
  alpha : Double,
  beta : Double,
  w : Array[Double],
  eta : Double,
) -> Unit {
  let ws = MutSlice::from_array(w)
  let w1 = ws.sub(1, w.length())
  let x1 = x.sub(1, x.length())
  let y1 = y.sub(1, y.length())
  let zeta = slice_dot(w1, x1)
  let c = x[0] + zeta / (1.0 + w[0])
  y[0] = alpha * eta * (w[0] * x[0] + zeta) + beta * y[0]
  slice_axpby(y1, alpha * eta * c, w1, beta)
  slice_axpby(y1, alpha * eta, x1, 1.0)
}

///|
fn soc_mul_winv(
  y : MutSlice[Double],
  x : MutSlice[Double],
  alpha : Double,
  beta : Double,
  w : Array[Double],
  eta : Double,
) -> Unit {
  let ws = MutSlice::from_array(w)
  let w1 = ws.sub(1, w.length())
  let x1 = x.sub(1, x.length())
  let y1 = y.sub(1, y.length())
  let zeta = slice_dot(w1, x1)
  let c = -x[0] + zeta / (1.0 + w[0])
  y[0] = alpha / eta * (w[0] * x[0] - zeta) + beta * y[0]
  slice_axpby(y1, alpha / eta * c, w1, beta)
  slice_axpby(y1, alpha / eta, x1, 1.0)
}

// =========================================================================
// PSDTriangleCone internals
// =========================================================================

///|
fn psd_mul_wx(
  is_transpose : MatrixShape,
  y : MutSlice[Double],
  x : MutSlice[Double],
  alpha : Double,
  beta : Double,
  rx : DenseMat,
  workmat1 : DenseMat,
  workmat2 : DenseMat,
  workmat3 : DenseMat,
) -> Unit {
  svec_to_mat(workmat1, x)
  svec_to_mat(workmat2, y)
  match is_transpose {
    T => {
      workmat3.mul(false, workmat1, true, rx, 1.0, 0.0)
      workmat2.mul(false, rx, false, workmat3, alpha, beta)
    }
    N => {
      workmat3.mul(true, rx, false, workmat1, 1.0, 0.0)
      workmat2.mul(false, workmat3, false, rx, alpha, beta)
    }
  }
  mat_to_svec(y, workmat2, false)
}

///|
fn psd_step_length_component(
  work_delta : DenseMat,
  eig : DenseEig,
  d : MutSlice[Double],
  lambda_isqrt : Array[Double],
  alpha_max : Double,
) -> Double {
  if d.length() == 0 {
    return alpha_max
  }
  svec_to_mat(work_delta, d)
  work_delta.lrscale(lambda_isqrt[:], lambda_isqrt[:])
  eig.eigvals(work_delta)
  let gamma = vec_minimum(eig.lambda[:])
  if gamma < 0.0 {
    @cmp.minimum(-1.0 / gamma, alpha_max)
  } else {
    alpha_max
  }
}

// =========================================================================
// ConeImpl unified dispatch methods
// =========================================================================

///|
fn ConeImpl::rectify_equilibration(
  self : ConeImpl,
  delta : MutSlice[Double],
  e : MutSlice[Double],
) -> Bool {
  match self {
    Zero(_) | Nonneg(_) => {
      slice_fill(delta, 1.0)
      false
    }
    SOC(_) | Exp(_) | Pow(_) | GenPow(_) | PSD(_) => {
      slice_copy_from(delta, e)
      slice_recip(delta)
      slice_scale(delta, slice_mean(e))
      true
    }
  }
}

///|
fn ConeImpl::margins(self : ConeImpl, z : MutSlice[Double]) -> (Double, Double) {
  match self {
    Zero(_) => (@double.max_value, 0.0)
    Nonneg(_) => {
      let alpha = slice_minimum(z)
      let mut beta = 0.0
      for i in 0..<z.length() {
        if z[i] > 0.0 {
          beta += z[i]
        }
      }
      (alpha, beta)
    }
    SOC(_) => {
      let alpha = z[0] - slice_norm(z.sub(1, z.length()))
      let beta = if alpha > 0.0 { alpha } else { 0.0 }
      (alpha, beta)
    }
    PSD(c) =>
      if z.length() == 0 {
        (@double.max_value, 0.0)
      } else {
        svec_to_mat(c.workmat1, z)
        c.eig.eigvals(c.workmat1)
        let alpha = vec_minimum(c.eig.lambda[:])
        let mut beta = 0.0
        for ev in c.eig.lambda {
          if ev > 0.0 {
            beta += ev
          }
        }
        (alpha, beta)
      }
    Exp(_) | Pow(_) | GenPow(_) =>
      abort("margins should not be called on nonsymmetric cones")
  }
}

///|
fn ConeImpl::scaled_unit_shift(
  self : ConeImpl,
  z : MutSlice[Double],
  alpha : Double,
  pd : PrimalOrDualCone,
) -> Unit {
  match self {
    Zero(_) => if pd == PrimalCone { slice_fill(z, 0.0) }
    Nonneg(_) => slice_translate(z, alpha)
    SOC(_) => z[0] += alpha
    PSD(c) =>
      for k in 0..<c.n {
        z[triangular_index(k)] += alpha
      }
    Exp(_) | Pow(_) | GenPow(_) =>
      abort("scaled_unit_shift should not be called on nonsymmetric cones")
  }
}

///|
fn ConeImpl::unit_initialization(
  self : ConeImpl,
  z : MutSlice[Double],
  s : MutSlice[Double],
) -> Unit {
  match self {
    Zero(_) => {
      slice_fill(s, 0.0)
      slice_fill(z, 0.0)
    }
    Nonneg(_) => {
      slice_fill(s, 1.0)
      slice_fill(z, 1.0)
    }
    SOC(_) => {
      slice_fill(s, 0.0)
      slice_fill(z, 0.0)
      s[0] = 1.0
      z[0] = 1.0
    }
    PSD(c) => {
      slice_fill(s, 0.0)
      slice_fill(z, 0.0)
      for k in 0..<c.n {
        let idx = triangular_index(k)
        s[idx] = 1.0
        z[idx] = 1.0
      }
    }
    Exp(_) => {
      s[0] = -1.051383945322714
      s[1] = 0.556409619469370
      s[2] = 1.258967884768947
      z[0] = s[0]
      z[1] = s[1]
      z[2] = s[2]
    }
    Pow(c) => {
      s[0] = (1.0 + c.alpha).sqrt()
      s[1] = (1.0 + (1.0 - c.alpha)).sqrt()
      s[2] = 0.0
      z[0] = s[0]
      z[1] = s[1]
      z[2] = s[2]
    }
    GenPow(c) => {
      let dim1 = c.alpha.length()
      for i in 0..<dim1 {
        s[i] = (1.0 + c.alpha[i]).sqrt()
      }
      for i in dim1..<s.length() {
        s[i] = 0.0
      }
      slice_copy_from(z, s)
    }
  }
}

///|
fn ConeImpl::set_identity_scaling(self : ConeImpl) -> Unit {
  match self {
    Zero(_) => ()
    Nonneg(c) => slice_fill(MutSlice::from_array(c.w), 1.0)
    SOC(c) => {
      slice_fill(MutSlice::from_array(c.w), 0.0)
      c.w[0] = 1.0
      c.eta = 1.0
      match c.sparse_data {
        Some(sd) => {
          sd.d = 0.5
          slice_fill(MutSlice::from_array(sd.u), 0.0)
          sd.u[0] = FRAC_1_SQRT_2
          slice_fill(MutSlice::from_array(sd.v), 0.0)
        }
        None => ()
      }
    }
    PSD(c) => {
      c.r_mat.set_identity()
      c.rinv_mat.set_identity()
      c.hs_mat.set_identity()
    }
    Exp(_) | Pow(_) | GenPow(_) =>
      abort("set_identity_scaling not valid on nonsymmetric cones")
  }
}

///|
fn ConeImpl::update_scaling(
  self : ConeImpl,
  s : MutSlice[Double],
  z : MutSlice[Double],
  mu : Double,
  scaling_strategy : ScalingStrategy,
) -> Bool {
  match self {
    Zero(_) => true
    Nonneg(c) => {
      for i in 0..<c.dim {
        c.lambda[i] = (s[i] * z[i]).sqrt()
        c.w[i] = (s[i] / z[i]).sqrt()
      }
      true
    }
    SOC(c) => {
      let zscale = sqrt_soc_residual(z)
      let sscale = sqrt_soc_residual(s)
      if zscale == 0.0 || sscale == 0.0 {
        return false
      }
      c.eta = (sscale / zscale).sqrt()
      let ws = MutSlice::from_array(c.w)
      slice_copy_from(ws, s)
      slice_scale(ws, 1.0 / sscale)
      ws[0] += z[0] / zscale
      slice_axpby(ws.sub(1, c.dim), -1.0 / zscale, z.sub(1, c.dim), 1.0)
      let wscale = sqrt_soc_residual(ws)
      if wscale == 0.0 {
        return false
      }
      slice_scale(ws, 1.0 / wscale)
      let w1sq = slice_sumsq(ws.sub(1, c.dim))
      ws[0] = (1.0 + w1sq).sqrt()
      let gamma = 0.5 * wscale
      let ls = MutSlice::from_array(c.lambda)
      ls[0] = gamma
      let l1 = ls.sub(1, c.dim)
      slice_waxpby(
        l1,
        (gamma + z[0] / zscale) / sscale,
        s.sub(1, c.dim),
        (gamma + s[0] / sscale) / zscale,
        z.sub(1, c.dim),
      )
      slice_scale(l1, 1.0 / (s[0] / sscale + z[0] / zscale + 2.0 * gamma))
      slice_scale(ls, (sscale * zscale).sqrt())
      match c.sparse_data {
        Some(sd) => {
          let alpha = 2.0 * ws[0]
          let wsq = ws[0] * ws[0] + w1sq
          let wsqinv = 1.0 / wsq
          sd.d = 0.5 * wsqinv
          let u0 = (wsq - sd.d).sqrt()
          let u1 = alpha / u0
          let v1 = (2.0 * (2.0 + wsqinv) / (2.0 * wsq - wsqinv)).sqrt()
          let us = MutSlice::from_array(sd.u)
          let vs = MutSlice::from_array(sd.v)
          us[0] = u0
          slice_axpby(us.sub(1, c.dim), u1, ws.sub(1, c.dim), 0.0)
          vs[0] = 0.0
          slice_axpby(vs.sub(1, c.dim), v1, ws.sub(1, c.dim), 0.0)
        }
        None => ()
      }
      true
    }
    Exp(c) => {
      c.update_dual_grad_h(z)
      match scaling_strategy {
        Dual => c.hs.scaled_from(mu, c.h_dual)
        PrimalDual => {
          let zt = exp_gradient_primal(s)
          update_3d_hs_primal_dual(c.h_dual, c.hs, c.grad, zt, s, z)
        }
      }
      for i in 0..<3 {
        c.z[i] = z[i]
      }
      true
    }
    Pow(c) => {
      c.update_dual_grad_h(z)
      match scaling_strategy {
        Dual => c.hs.scaled_from(mu, c.h_dual)
        PrimalDual => {
          let zt = pow_gradient_primal(c.alpha, s)
          update_3d_hs_primal_dual(c.h_dual, c.hs, c.grad, zt, s, z)
        }
      }
      for i in 0..<3 {
        c.z[i] = z[i]
      }
      true
    }
    GenPow(c) => {
      c.update_dual_grad_h(z)
      c.mu = mu
      for i in 0..<z.length() {
        c.z[i] = z[i]
      }
      true
    }
    PSD(c) => {
      if s.length() == 0 {
        return true
      }
      svec_to_mat(c.workmat1, s)
      svec_to_mat(c.workmat2, z)
      if !c.chol1.factor(c.workmat1) || !c.chol2.factor(c.workmat2) {
        return false
      }
      let l1 = c.chol1.l
      let l2 = c.chol2.l
      c.workmat1.mul(true, l2, false, l1, 1.0, 0.0)
      c.svd.factor(c.workmat1)
      for i in 0..<c.n {
        c.lambda[i] = c.svd.s[i]
        c.lambda_isqrt[i] = 1.0 / c.svd.s[i].sqrt()
      }
      c.r_mat.mul(false, l1, true, c.svd.vt, 1.0, 0.0)
      c.r_mat.rscale(c.lambda_isqrt[:])
      c.rinv_mat.mul(true, c.svd.u, true, l2, 1.0, 0.0)
      c.rinv_mat.lscale(c.lambda_isqrt[:])
      c.workmat1.fill(0.0)
      c.workmat1.syrk_triu(c.r_mat, 1.0, 0.0)
      skron_triu(c.hs_mat, c.workmat1)
      true
    }
  }
}

///|
fn ConeImpl::get_hs(self : ConeImpl, hsblock : MutSlice[Double]) -> Unit {
  match self {
    Zero(_) => slice_fill(hsblock, 0.0)
    Nonneg(c) =>
      for i in 0..<c.dim {
        hsblock[i] = c.w[i] * c.w[i]
      }
    SOC(c) =>
      match c.sparse_data {
        Some(sd) => {
          let eta2 = c.eta * c.eta
          slice_fill(hsblock, eta2)
          hsblock[0] *= sd.d
        }
        None => {
          let eta2 = c.eta * c.eta
          hsblock[0] = (SQRT_2 * c.w[0] - 1.0) * (SQRT_2 * c.w[0] + 1.0)
          let mut hidx = 1
          for col in 1..<c.dim {
            let wcol = c.w[col]
            for row in 0..<=col {
              hsblock[hidx] = 2.0 * c.w[row] * wcol
              hidx += 1
            }
            hsblock[hidx - 1] += 1.0
          }
          slice_scale(hsblock, eta2)
        }
      }
    Exp(c) =>
      for i in 0..<6 {
        hsblock[i] = c.hs.data[i]
      }
    Pow(c) =>
      for i in 0..<6 {
        hsblock[i] = c.hs.data[i]
      }
    GenPow(c) => {
      let dim1 = c.alpha.length()
      for i in 0..<dim1 {
        hsblock[i] = c.mu * c.d1[i]
      }
      for i in dim1..<hsblock.length() {
        hsblock[i] = c.mu * c.d2
      }
    }
    PSD(c) => c.hs_mat.pack_triu(hsblock)
  }
}

///|
fn ConeImpl::mul_hs(
  self : ConeImpl,
  y : MutSlice[Double],
  x : MutSlice[Double],
  work : MutSlice[Double],
) -> Unit {
  match self {
    Zero(_) => slice_fill(y, 0.0)
    Nonneg(c) =>
      for i in 0..<c.dim {
        y[i] = c.w[i] * (c.w[i] * x[i])
      }
    SOC(c) => {
      let ws = MutSlice::from_array(c.w)
      let coef = 2.0 * slice_dot(ws, x)
      slice_copy_from(y, x)
      y[0] = -x[0]
      slice_axpby(y, coef, ws, 1.0)
      slice_scale(y, c.eta * c.eta)
    }
    Exp(c) => c.hs.mul(y, x)
    Pow(c) => c.hs.mul(y, x)
    GenPow(c) => {
      let dim1 = c.alpha.length()
      let ps = MutSlice::from_array(c.p)
      let qs = MutSlice::from_array(c.q)
      let rs = MutSlice::from_array(c.r)
      let coef_p = slice_dot(ps, x)
      let coef_q = slice_dot(qs, x.sub(0, dim1))
      let coef_r = slice_dot(rs, x.sub(dim1, dim1 + c.dim2))
      for i in 0..<dim1 {
        y[i] = c.d1[i] * x[i] - coef_q * c.q[i]
      }
      for i in 0..<c.dim2 {
        y[dim1 + i] = c.d2 * x[dim1 + i] - coef_r * c.r[i]
      }
      slice_axpby(y, coef_p, ps, 1.0)
      slice_scale(y, c.mu)
    }
    PSD(c) => {
      psd_mul_wx(
        N,
        work,
        x,
        1.0,
        0.0,
        c.r_mat,
        c.workmat1,
        c.workmat2,
        c.workmat3,
      )
      psd_mul_wx(
        T,
        y,
        work,
        1.0,
        0.0,
        c.r_mat,
        c.workmat1,
        c.workmat2,
        c.workmat3,
      )
    }
  }
}

///|
fn ConeImpl::affine_ds(
  self : ConeImpl,
  ds : MutSlice[Double],
  s : MutSlice[Double],
) -> Unit {
  match self {
    Zero(_) => slice_fill(ds, 0.0)
    Nonneg(c) =>
      for i in 0..<c.dim {
        ds[i] = c.lambda[i] * c.lambda[i]
      }
    SOC(c) => {
      let ls = MutSlice::from_array(c.lambda)
      soc_circ_op(ds, ls, ls)
    }
    PSD(c) => {
      slice_fill(ds, 0.0)
      for k in 0..<c.n {
        ds[triangular_index(k)] = c.lambda[k] * c.lambda[k]
      }
    }
    Exp(_) | Pow(_) | GenPow(_) => slice_copy_from(ds, s)
  }
}

///|
fn ConeImpl::mul_w(
  self : ConeImpl,
  shape : MatrixShape,
  y : MutSlice[Double],
  x : MutSlice[Double],
  alpha : Double,
  beta : Double,
) -> Unit {
  match self {
    Nonneg(c) =>
      for i in 0..<c.dim {
        y[i] = alpha * (x[i] * c.w[i]) + beta * y[i]
      }
    SOC(c) => soc_mul_w(y, x, alpha, beta, c.w, c.eta)
    PSD(c) =>
      psd_mul_wx(
        shape,
        y,
        x,
        alpha,
        beta,
        c.r_mat,
        c.workmat1,
        c.workmat2,
        c.workmat3,
      )
    _ => ()
  }
}

///|
fn ConeImpl::mul_winv(
  self : ConeImpl,
  shape : MatrixShape,
  y : MutSlice[Double],
  x : MutSlice[Double],
  alpha : Double,
  beta : Double,
) -> Unit {
  match self {
    Nonneg(c) =>
      for i in 0..<c.dim {
        y[i] = alpha * (x[i] / c.w[i]) + beta * y[i]
      }
    SOC(c) => soc_mul_winv(y, x, alpha, beta, c.w, c.eta)
    PSD(c) =>
      psd_mul_wx(
        shape,
        y,
        x,
        alpha,
        beta,
        c.rinv_mat,
        c.workmat1,
        c.workmat2,
        c.workmat3,
      )
    _ => ()
  }
}

///|
fn ConeImpl::circ_op(
  self : ConeImpl,
  x : MutSlice[Double],
  y : MutSlice[Double],
  z : MutSlice[Double],
) -> Unit {
  match self {
    Nonneg(c) =>
      for i in 0..<c.dim {
        x[i] = y[i] * z[i]
      }
    SOC(_) => soc_circ_op(x, y, z)
    PSD(c) => {
      svec_to_mat(c.workmat1, y)
      svec_to_mat(c.workmat2, z)
      c.workmat3.fill(0.0)
      c.workmat3.syr2k_triu(c.workmat1, c.workmat2, 0.5, 0.0)
      mat_to_svec(x, c.workmat3, true)
    }
    _ => ()
  }
}

///|
fn ConeImpl::lambda_inv_circ_op(
  self : ConeImpl,
  x : MutSlice[Double],
  z : MutSlice[Double],
) -> Unit {
  match self {
    Nonneg(c) =>
      for i in 0..<c.dim {
        x[i] = z[i] / c.lambda[i]
      }
    SOC(c) => soc_inv_circ_op(x, MutSlice::from_array(c.lambda), z)
    PSD(c) => {
      svec_to_mat(c.workmat1, x)
      svec_to_mat(c.workmat2, z)
      for i in 0..<c.n {
        for j in 0..<c.n {
          c.workmat1.set(
            i,
            j,
            2.0 * c.workmat2.get(i, j) / (c.lambda[i] + c.lambda[j]),
          )
        }
      }
      mat_to_svec(x, c.workmat1, false)
    }
    _ => ()
  }
}

///|
fn ConeImpl::combined_ds_shift(
  self : ConeImpl,
  shift : MutSlice[Double],
  step_z : MutSlice[Double],
  step_s : MutSlice[Double],
  sigma_mu : Double,
) -> Unit {
  match self {
    Zero(_) => slice_fill(shift, 0.0)
    Nonneg(_) | SOC(_) | PSD(_) => {
      slice_copy_from(shift, step_z)
      self.mul_w(N, step_z, shift, 1.0, 0.0)
      slice_copy_from(shift, step_s)
      self.mul_winv(T, step_s, shift, 1.0, 0.0)
      self.circ_op(shift, step_s, step_z)
      self.scaled_unit_shift(shift, -sigma_mu, PrimalCone)
    }
    Exp(c) => {
      let eta_arr = [0.0, 0.0, 0.0]
      let eta = MutSlice::from_array(eta_arr)
      c.higher_correction(eta, step_s, step_z)
      for i in 0..<3 {
        shift[i] = c.grad[i] * sigma_mu - eta[i]
      }
    }
    Pow(c) => {
      let eta_arr = [0.0, 0.0, 0.0]
      let eta = MutSlice::from_array(eta_arr)
      c.higher_correction(eta, step_s, step_z)
      for i in 0..<3 {
        shift[i] = c.grad[i] * sigma_mu - eta[i]
      }
    }
    GenPow(c) =>
      for i in 0..<shift.length() {
        shift[i] = c.grad[i] * sigma_mu
      }
  }
}

///|
fn ConeImpl::delta_s_from_delta_z_offset(
  self : ConeImpl,
  out : MutSlice[Double],
  ds : MutSlice[Double],
  work : MutSlice[Double],
  z : MutSlice[Double],
) -> Unit {
  match self {
    Zero(_) => slice_fill(out, 0.0)
    Nonneg(c) =>
      for i in 0..<c.dim {
        out[i] = ds[i] / z[i]
      }
    SOC(c) => {
      let resz = soc_residual(z)
      let z1 = z.sub(1, c.dim)
      let ds1 = ds.sub(1, c.dim)
      let l1 = MutSlice::from_array(c.lambda).sub(1, c.dim)
      let w1 = MutSlice::from_array(c.w).sub(1, c.dim)
      let lambda1_ds1 = slice_dot(l1, ds1)
      let w1_ds1 = slice_dot(w1, ds1)
      for i in 0..<c.dim {
        out[i] = -z[i]
      }
      out[0] = z[0]
      let coef = (c.lambda[0] * ds[0] - lambda1_ds1) / resz
      slice_scale(out, coef)
      out[0] += c.eta * w1_ds1
      let denom = 1.0 + c.w[0]
      for i in 0..<(c.dim - 1) {
        out[1 + i] += c.eta * (ds1[i] + w1_ds1 / denom * w1[i])
      }
      slice_scale(out, 1.0 / c.lambda[0])
      ignore(z1)
    }
    PSD(_) => {
      self.lambda_inv_circ_op(work, ds)
      self.mul_w(T, out, work, 1.0, 0.0)
    }
    Exp(_) | Pow(_) | GenPow(_) => slice_copy_from(out, ds)
  }
}

///|
fn ConeImpl::step_length(
  self : ConeImpl,
  dz : MutSlice[Double],
  ds : MutSlice[Double],
  z : MutSlice[Double],
  s : MutSlice[Double],
  settings : DefaultSettings,
  alpha_max : Double,
) -> (Double, Double) {
  match self {
    Zero(_) => (alpha_max, alpha_max)
    Nonneg(c) => {
      let mut az = alpha_max
      let mut a_s = alpha_max
      for i in 0..<c.dim {
        if dz[i] < 0.0 {
          let r = -z[i] / dz[i]
          if r < az {
            az = r
          }
        }
        if ds[i] < 0.0 {
          let r = -s[i] / ds[i]
          if r < a_s {
            a_s = r
          }
        }
      }
      (az, a_s)
    }
    SOC(_) =>
      (soc_step_length(z, dz, alpha_max), soc_step_length(s, ds, alpha_max))
    Exp(_) => {
      let work = MutSlice::from_array([0.0, 0.0, 0.0])
      let az = backtrack_search(
        dz,
        z,
        alpha_max,
        settings.min_terminate_step_length,
        settings.linesearch_backtrack_step,
        exp_is_dual_feasible,
        work,
      )
      let a_s = backtrack_search(
        ds,
        s,
        alpha_max,
        settings.min_terminate_step_length,
        settings.linesearch_backtrack_step,
        exp_is_primal_feasible,
        work,
      )
      (az, a_s)
    }
    Pow(c) => {
      let work = MutSlice::from_array([0.0, 0.0, 0.0])
      let a = c.alpha
      let az = backtrack_search(
        dz,
        z,
        alpha_max,
        settings.min_terminate_step_length,
        settings.linesearch_backtrack_step,
        fn(w) { pow_is_dual_feasible(a, w) },
        work,
      )
      let a_s = backtrack_search(
        ds,
        s,
        alpha_max,
        settings.min_terminate_step_length,
        settings.linesearch_backtrack_step,
        fn(w) { pow_is_primal_feasible(a, w) },
        work,
      )
      (az, a_s)
    }
    GenPow(c) => {
      let work = MutSlice::from_array(c.work)
      let az = backtrack_search(
        dz,
        z,
        alpha_max,
        settings.min_terminate_step_length,
        settings.linesearch_backtrack_step,
        fn(w) { c.is_dual_feasible(w) },
        work,
      )
      let a_s = backtrack_search(
        ds,
        s,
        alpha_max,
        settings.min_terminate_step_length,
        settings.linesearch_backtrack_step,
        fn(w) { c.is_primal_feasible(w) },
        work,
      )
      (az, a_s)
    }
    PSD(c) => {
      let d = MutSlice::from_array(c.workvec)
      psd_mul_wx(
        N,
        d,
        dz,
        1.0,
        0.0,
        c.r_mat,
        c.workmat1,
        c.workmat2,
        c.workmat3,
      )
      let az = psd_step_length_component(
        c.workmat1,
        c.eig,
        d,
        c.lambda_isqrt,
        alpha_max,
      )
      psd_mul_wx(
        T,
        d,
        ds,
        1.0,
        0.0,
        c.rinv_mat,
        c.workmat1,
        c.workmat2,
        c.workmat3,
      )
      let a_s = psd_step_length_component(
        c.workmat1,
        c.eig,
        d,
        c.lambda_isqrt,
        alpha_max,
      )
      (az, a_s)
    }
  }
}

///|
fn ConeImpl::compute_barrier(
  self : ConeImpl,
  z : MutSlice[Double],
  s : MutSlice[Double],
  dz : MutSlice[Double],
  ds : MutSlice[Double],
  alpha : Double,
) -> Double {
  match self {
    Zero(_) => 0.0
    Nonneg(c) => {
      let mut barrier = 0.0
      for i in 0..<c.dim {
        let si = s[i] + alpha * ds[i]
        let zi = z[i] + alpha * dz[i]
        barrier -= logsafe(si * zi)
      }
      barrier
    }
    SOC(_) => {
      let res_s = soc_residual_shifted(s, ds, alpha)
      let res_z = soc_residual_shifted(z, dz, alpha)
      if res_s > 0.0 && res_z > 0.0 {
        -logsafe(res_s * res_z) * 0.5
      } else {
        @double.infinity
      }
    }
    Exp(_) => {
      let cur_z = MutSlice::from_array([
        z[0] + alpha * dz[0],
        z[1] + alpha * dz[1],
        z[2] + alpha * dz[2],
      ])
      let cur_s = MutSlice::from_array([
        s[0] + alpha * ds[0],
        s[1] + alpha * ds[1],
        s[2] + alpha * ds[2],
      ])
      exp_barrier_dual(cur_z) + exp_barrier_primal(cur_s)
    }
    Pow(c) => {
      let cur_z = MutSlice::from_array([
        z[0] + alpha * dz[0],
        z[1] + alpha * dz[1],
        z[2] + alpha * dz[2],
      ])
      let cur_s = MutSlice::from_array([
        s[0] + alpha * ds[0],
        s[1] + alpha * ds[1],
        s[2] + alpha * ds[2],
      ])
      pow_barrier_dual(c.alpha, cur_z) + pow_barrier_primal(c.alpha, cur_s)
    }
    GenPow(c) => {
      let work = MutSlice::from_array(c.work)
      slice_waxpby(work, 1.0, s, alpha, ds)
      let bp = c.barrier_primal(work)
      slice_waxpby(work, 1.0, z, alpha, dz)
      let bd = c.barrier_dual(work)
      bp + bd
    }
    PSD(c) => {
      let q = MutSlice::from_array(c.workvec)
      let mut barrier = 0.0
      slice_waxpby(q, 1.0, z, alpha, dz)
      svec_to_mat(c.workmat1, q)
      if c.chol1.factor(c.workmat1) {
        barrier -= c.chol1.logdet()
      } else {
        return @double.infinity
      }
      slice_waxpby(q, 1.0, s, alpha, ds)
      svec_to_mat(c.workmat1, q)
      if c.chol1.factor(c.workmat1) {
        barrier -= c.chol1.logdet()
      } else {
        return @double.infinity
      }
      barrier
    }
  }
}

// =========================================================================
// CompositeCone operations
// =========================================================================

///|
fn CompositeCone::rectify_equilibration(
  self : CompositeCone,
  delta : Array[Double],
  e : Array[Double],
) -> Bool {
  let ds = MutSlice::from_array(delta)
  let es = MutSlice::from_array(e)
  slice_fill(ds, 1.0)
  let mut any_changed = false
  for i in 0..<self.cones.length() {
    let st = self.rng_starts[i]
    let en = st + self.rng_lens[i]
    if self.cones[i].rectify_equilibration(ds.sub(st, en), es.sub(st, en)) {
      any_changed = true
    }
  }
  any_changed
}

///|
fn CompositeCone::margins(
  self : CompositeCone,
  z : Array[Double],
) -> (Double, Double) {
  let zs = MutSlice::from_array(z)
  let mut alpha = @double.max_value
  let mut beta = 0.0
  for i in 0..<self.cones.length() {
    let st = self.rng_starts[i]
    let en = st + self.rng_lens[i]
    let (ai, bi) = self.cones[i].margins(zs.sub(st, en))
    if ai < alpha {
      alpha = ai
    }
    beta += bi
  }
  (alpha, beta)
}

///|
fn CompositeCone::scaled_unit_shift(
  self : CompositeCone,
  z : Array[Double],
  alpha : Double,
  pd : PrimalOrDualCone,
) -> Unit {
  let zs = MutSlice::from_array(z)
  for i in 0..<self.cones.length() {
    let st = self.rng_starts[i]
    let en = st + self.rng_lens[i]
    self.cones[i].scaled_unit_shift(zs.sub(st, en), alpha, pd)
  }
}

///|
fn CompositeCone::unit_initialization(
  self : CompositeCone,
  z : Array[Double],
  s : Array[Double],
) -> Unit {
  let zs = MutSlice::from_array(z)
  let ss = MutSlice::from_array(s)
  for i in 0..<self.cones.length() {
    let st = self.rng_starts[i]
    let en = st + self.rng_lens[i]
    self.cones[i].unit_initialization(zs.sub(st, en), ss.sub(st, en))
  }
}

///|
fn CompositeCone::set_identity_scaling(self : CompositeCone) -> Unit {
  for c in self.cones {
    c.set_identity_scaling()
  }
}

///|
fn CompositeCone::update_scaling(
  self : CompositeCone,
  s : Array[Double],
  z : Array[Double],
  mu : Double,
  scaling_strategy : ScalingStrategy,
) -> Bool {
  let ss = MutSlice::from_array(s)
  let zs = MutSlice::from_array(z)
  for i in 0..<self.cones.length() {
    let st = self.rng_starts[i]
    let en = st + self.rng_lens[i]
    if !self.cones[i].update_scaling(
        ss.sub(st, en),
        zs.sub(st, en),
        mu,
        scaling_strategy,
      ) {
      return false
    }
  }
  true
}

///|
fn CompositeCone::get_hs(self : CompositeCone, hsblock : Array[Double]) -> Unit {
  let hs = MutSlice::from_array(hsblock)
  for i in 0..<self.cones.length() {
    let st = self.blk_starts[i]
    let en = st + self.blk_lens[i]
    self.cones[i].get_hs(hs.sub(st, en))
  }
}

///|
fn CompositeCone::mul_hs(
  self : CompositeCone,
  y : Array[Double],
  x : Array[Double],
  work : Array[Double],
) -> Unit {
  let ys = MutSlice::from_array(y)
  let xs = MutSlice::from_array(x)
  let ws = MutSlice::from_array(work)
  for i in 0..<self.cones.length() {
    let st = self.rng_starts[i]
    let en = st + self.rng_lens[i]
    self.cones[i].mul_hs(ys.sub(st, en), xs.sub(st, en), ws.sub(st, en))
  }
}

///|
fn CompositeCone::affine_ds(
  self : CompositeCone,
  ds : Array[Double],
  s : Array[Double],
) -> Unit {
  let dss = MutSlice::from_array(ds)
  let ss = MutSlice::from_array(s)
  for i in 0..<self.cones.length() {
    let st = self.rng_starts[i]
    let en = st + self.rng_lens[i]
    self.cones[i].affine_ds(dss.sub(st, en), ss.sub(st, en))
  }
}

///|
fn CompositeCone::combined_ds_shift(
  self : CompositeCone,
  shift : Array[Double],
  step_z : Array[Double],
  step_s : Array[Double],
  sigma_mu : Double,
) -> Unit {
  let sh = MutSlice::from_array(shift)
  let sz = MutSlice::from_array(step_z)
  let ss = MutSlice::from_array(step_s)
  for i in 0..<self.cones.length() {
    let st = self.rng_starts[i]
    let en = st + self.rng_lens[i]
    self.cones[i].combined_ds_shift(
      sh.sub(st, en),
      sz.sub(st, en),
      ss.sub(st, en),
      sigma_mu,
    )
  }
}

///|
fn CompositeCone::delta_s_from_delta_z_offset(
  self : CompositeCone,
  out : Array[Double],
  ds : Array[Double],
  work : Array[Double],
  z : Array[Double],
) -> Unit {
  let os = MutSlice::from_array(out)
  let dss = MutSlice::from_array(ds)
  let ws = MutSlice::from_array(work)
  let zs = MutSlice::from_array(z)
  for i in 0..<self.cones.length() {
    let st = self.rng_starts[i]
    let en = st + self.rng_lens[i]
    self.cones[i].delta_s_from_delta_z_offset(
      os.sub(st, en),
      dss.sub(st, en),
      ws.sub(st, en),
      zs.sub(st, en),
    )
  }
}

///|
fn CompositeCone::step_length(
  self : CompositeCone,
  dz : Array[Double],
  ds : Array[Double],
  z : Array[Double],
  s : Array[Double],
  settings : DefaultSettings,
  alpha_max : Double,
) -> (Double, Double) {
  let dzs = MutSlice::from_array(dz)
  let dss = MutSlice::from_array(ds)
  let zs = MutSlice::from_array(z)
  let ss = MutSlice::from_array(s)
  let mut alpha = alpha_max
  for i in 0..<self.cones.length() {
    if self.cones[i].is_symmetric() {
      let st = self.rng_starts[i]
      let en = st + self.rng_lens[i]
      let (az, a_s) = self.cones[i].step_length(
        dzs.sub(st, en),
        dss.sub(st, en),
        zs.sub(st, en),
        ss.sub(st, en),
        settings,
        alpha,
      )
      alpha = @cmp.minimum(alpha, @cmp.minimum(az, a_s))
    }
  }
  if !self.symmetric {
    let ceil = 1.0 - EPSILON.sqrt()
    if ceil < alpha {
      alpha = ceil
    }
  }
  for i in 0..<self.cones.length() {
    if !self.cones[i].is_symmetric() {
      let st = self.rng_starts[i]
      let en = st + self.rng_lens[i]
      let (az, a_s) = self.cones[i].step_length(
        dzs.sub(st, en),
        dss.sub(st, en),
        zs.sub(st, en),
        ss.sub(st, en),
        settings,
        alpha,
      )
      alpha = @cmp.minimum(alpha, @cmp.minimum(az, a_s))
    }
  }
  (alpha, alpha)
}

///|
fn CompositeCone::compute_barrier(
  self : CompositeCone,
  z : Array[Double],
  s : Array[Double],
  dz : Array[Double],
  ds : Array[Double],
  alpha : Double,
) -> Double {
  let zs = MutSlice::from_array(z)
  let ss = MutSlice::from_array(s)
  let dzs = MutSlice::from_array(dz)
  let dss = MutSlice::from_array(ds)
  let mut barrier = 0.0
  for i in 0..<self.cones.length() {
    let st = self.rng_starts[i]
    let en = st + self.rng_lens[i]
    barrier += self.cones[i].compute_barrier(
      zs.sub(st, en),
      ss.sub(st, en),
      dzs.sub(st, en),
      dss.sub(st, en),
      alpha,
    )
  }
  barrier
}
