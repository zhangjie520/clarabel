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
  two_alpha : Array[Double]
  one_plus_a_over_a : Array[Double]
  log_alpha_term : Double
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
  let two_alpha = Array::make(dim1, 0.0)
  let one_plus_a_over_a = Array::make(dim1, 0.0)
  let mut sumsq_a = 0.0
  let mut log_alpha_term = 0.0
  for i in 0..<dim1 {
    let a = alpha[i]
    let a2 = 2.0 * a
    two_alpha[i] = a2
    one_plus_a_over_a[i] = (1.0 + a) / a
    sumsq_a += a * a
    log_alpha_term -= a2 * logsafe(a)
  }
  {
    alpha: alpha.copy(),
    two_alpha,
    one_plus_a_over_a,
    log_alpha_term,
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
fn update_3d_hs_primal_dual(
  h_dual : DenseSym3,
  hs : DenseSym3,
  grad : Array[Double],
  zt0 : Double,
  zt1 : Double,
  zt2 : Double,
  s : MutSlice[Double],
  z : MutSlice[Double],
) -> Unit {
  let sd = s.data
  let so = s.off
  let zd = z.data
  let zo = z.off
  let s0 = sd[so]
  let s1 = sd[so + 1]
  let s2 = sd[so + 2]
  let z0 = zd[zo]
  let z1 = zd[zo + 1]
  let z2 = zd[zo + 2]
  let g0 = grad[0]
  let g1 = grad[1]
  let g2 = grad[2]
  let dot_sz = s0 * z0 + s1 * z1 + s2 * z2
  let mu = dot_sz / 3.0
  let mut_scaled = (g0 * zt0 + g1 * zt1 + g2 * zt2) / 3.0
  let ds0 = s0 + mu * g0
  let ds1 = s1 + mu * g1
  let ds2 = s2 + mu * g2
  let dz0 = z0 + mu * zt0
  let dz1 = z1 + mu * zt1
  let dz2 = z2 + mu * zt2
  let dot_dsz = ds0 * dz0 + ds1 * dz1 + ds2 * dz2
  let de1 = mu * mut_scaled - 1.0
  let hd = h_dual.data
  let h00 = hd[0]
  let h01 = hd[1]
  let h11 = hd[2]
  let h02 = hd[3]
  let h12 = hd[4]
  let h22 = hd[5]
  let hz0 = h00 * zt0 + h01 * zt1 + h02 * zt2
  let hz1 = h01 * zt0 + h11 * zt1 + h12 * zt2
  let hz2 = h02 * zt0 + h12 * zt1 + h22 * zt2
  let de2 = zt0 * hz0 + zt1 * hz1 + zt2 * hz2 - 3.0 * mut_scaled * mut_scaled
  let out = hs.data
  if de1.abs() > EPSILON.sqrt() &&
    de2.abs() > EPSILON &&
    dot_sz > 0.0 &&
    dot_dsz > 0.0 {
    let t0 = mut_scaled * g0 - hz0
    let t1 = mut_scaled * g1 - hz1
    let t2 = mut_scaled * g2 - hz2
    let inv3 = 1.0 / 3.0
    let inv_de2 = 1.0 / de2
    let m00 = h00 - (g0 * g0 * inv3 + t0 * t0 * inv_de2)
    let m01 = h01 - (g0 * g1 * inv3 + t0 * t1 * inv_de2)
    let m11 = h11 - (g1 * g1 * inv3 + t1 * t1 * inv_de2)
    let m02 = h02 - (g0 * g2 * inv3 + t0 * t2 * inv_de2)
    let m12 = h12 - (g1 * g2 * inv3 + t1 * t2 * inv_de2)
    let m22 = h22 - (g2 * g2 * inv3 + t2 * t2 * inv_de2)
    let t = mu *
      (m00 * m00 +
      m11 * m11 +
      m22 * m22 +
      2.0 * (m01 * m01 + m02 * m02 + m12 * m12)).sqrt()
    let ax0 = z1 * zt2 - z2 * zt1
    let ax1 = z2 * zt0 - z0 * zt2
    let ax2 = z0 * zt1 - z1 * zt0
    let ax_n = (ax0 * ax0 + ax1 * ax1 + ax2 * ax2).sqrt()
    let inv_ax = if ax_n > 0.0 { 1.0 / ax_n } else { 0.0 }
    let nx0 = ax0 * inv_ax
    let nx1 = ax1 * inv_ax
    let nx2 = ax2 * inv_ax
    let inv_sz = 1.0 / dot_sz
    let inv_dsz = 1.0 / dot_dsz
    out[0] = s0 * s0 * inv_sz + ds0 * ds0 * inv_dsz + t * nx0 * nx0
    out[1] = s0 * s1 * inv_sz + ds0 * ds1 * inv_dsz + t * nx0 * nx1
    out[2] = s1 * s1 * inv_sz + ds1 * ds1 * inv_dsz + t * nx1 * nx1
    out[3] = s0 * s2 * inv_sz + ds0 * ds2 * inv_dsz + t * nx0 * nx2
    out[4] = s1 * s2 * inv_sz + ds1 * ds2 * inv_dsz + t * nx1 * nx2
    out[5] = s2 * s2 * inv_sz + ds2 * ds2 * inv_dsz + t * nx2 * nx2
  } else {
    out[0] = mu * h00
    out[1] = mu * h01
    out[2] = mu * h11
    out[3] = mu * h02
    out[4] = mu * h12
    out[5] = mu * h22
  }
}

// =========================================================================
// ExponentialCone internals
// =========================================================================

///|
fn exp_is_primal_feasible_scalars(
  s0 : Double,
  s1 : Double,
  s2 : Double,
) -> Bool {
  if s2 > 0.0 && s1 > 0.0 {
    if s1 * logsafe(s2 / s1) - s0 > 0.0 {
      return true
    }
  }
  false
}

///|
fn exp_is_dual_feasible_scalars(z0 : Double, z1 : Double, z2 : Double) -> Bool {
  if z2 > 0.0 && z0 < 0.0 {
    if z1 - z0 - z0 * logsafe(-z2 / z0) > 0.0 {
      return true
    }
  }
  false
}

///|
fn exp_gradient_primal(
  s0 : Double,
  s1 : Double,
  s2 : Double,
) -> (Double, Double, Double) {
  let w = wright_omega(1.0 - s0 / s1 - logsafe(s1 / s2))
  let g0 = 1.0 / ((w - 1.0) * s1)
  let g1 = g0 + g0 * logsafe(w * s1 / s2) - 1.0 / s1
  let g2 = w / ((1.0 - w) * s2)
  (g0, g1, g2)
}

///|
fn exp_barrier_primal(s0 : Double, s1 : Double, s2 : Double) -> Double {
  let w = wright_omega(1.0 - s0 / s1 - logsafe(s1 / s2))
  let ww = (w - 1.0) * (w - 1.0) / w
  -logsafe(ww) - logsafe(s1) * 2.0 - logsafe(s2) - 3.0
}

///|
fn exp_barrier_dual(z0 : Double, z1 : Double, z2 : Double) -> Double {
  let l = logsafe(-z2 / z0)
  -logsafe(-z2 * z0) - logsafe(z1 - z0 - z0 * l)
}

///|
fn ExponentialCone::update_dual_grad_h(
  self : ExponentialCone,
  z : MutSlice[Double],
) -> Unit {
  let zd = z.data
  let zo = z.off
  let z0 = zd[zo]
  let z1 = zd[zo + 1]
  let z2 = zd[zo + 2]
  let l = logsafe(-z2 / z0)
  let r = -z0 * l - z0 + z1
  let c2 = 1.0 / r
  let inv_r2 = c2 * c2
  let inv_z0 = 1.0 / z0
  let inv_z2 = 1.0 / z2
  self.grad[0] = c2 * l - inv_z0
  self.grad[1] = -c2
  self.grad[2] = (c2 * z0 - 1.0) * inv_z2
  let hd = self.h_dual.data
  hd[0] = (r * r - z0 * r + l * l * z0 * z0) * inv_r2 * inv_z0 * inv_z0
  hd[1] = -l * inv_r2
  hd[2] = inv_r2
  hd[3] = (z1 - z0) * inv_r2 * inv_z2
  hd[4] = -z0 * inv_r2 * inv_z2
  hd[5] = (r * r - z0 * r + z0 * z0) * inv_r2 * inv_z2 * inv_z2
}

///|
fn ExponentialCone::higher_correction_into_shift(
  self : ExponentialCone,
  shift : MutSlice[Double],
  ds : MutSlice[Double],
  v : MutSlice[Double],
  sigma_mu : Double,
) -> Unit {
  let hd = self.h_dual.data
  let h00 = hd[0]
  if h00 <= 0.0 || !h00.is_finite() {
    shift[0] = self.grad[0] * sigma_mu
    shift[1] = self.grad[1] * sigma_mu
    shift[2] = self.grad[2] * sigma_mu
    return
  }
  let l00 = h00.sqrt()
  let l10 = hd[1] / l00
  let d11 = hd[2] - l10 * l10
  if d11 <= 0.0 || !d11.is_finite() {
    shift[0] = self.grad[0] * sigma_mu
    shift[1] = self.grad[1] * sigma_mu
    shift[2] = self.grad[2] * sigma_mu
    return
  }
  let l11 = d11.sqrt()
  let l20 = hd[3] / l00
  let l21 = (hd[4] - l10 * l20) / l11
  let d22 = hd[5] - l20 * l20 - l21 * l21
  if d22 <= 0.0 || !d22.is_finite() {
    shift[0] = self.grad[0] * sigma_mu
    shift[1] = self.grad[1] * sigma_mu
    shift[2] = self.grad[2] * sigma_mu
    return
  }
  let l22 = d22.sqrt()
  let y0 = ds[0] / l00
  let y1 = (ds[1] - l10 * y0) / l11
  let y2 = (ds[2] - l20 * y0 - l21 * y1) / l22
  let u2 = y2 / l22
  let u1 = (y1 - l21 * u2) / l11
  let u0 = (y0 - l10 * u1 - l20 * u2) / l00
  let v0 = v[0]
  let v1 = v[1]
  let v2 = v[2]
  let z = self.z
  let z0 = z[0]
  let z1 = z[1]
  let z2 = z[2]
  let e1 = 1.0
  let e2 = -z0 / z2
  let e0 = logsafe(e2)
  let psi = z0 * e0 - z0 + z1
  let dot_psi_u = u0 * e0 + u1 * e1 + u2 * e2
  let dot_psi_v = v0 * e0 + v1 * e1 + v2 * e2
  let coef = (
      (u0 * (v0 / z0 - v2 / z2) + u2 * (z0 * v2 / z2 - v0) / z2) * psi -
      2.0 * dot_psi_u * dot_psi_v
    ) /
    (psi * psi * psi)
  let inv_psi2 = 1.0 / (psi * psi)
  let eta0 = 0.5 *
    (
      coef * e0 +
      (1.0 / psi - 2.0 / z0) * u0 * v0 / (z0 * z0) -
      u2 * v2 / (z2 * z2) / psi +
      dot_psi_u * inv_psi2 * (v0 / z0 - v2 / z2) +
      dot_psi_v * inv_psi2 * (u0 / z0 - u2 / z2)
    )
  let eta1 = 0.5 * coef * e1
  let eta2 = 0.5 *
    (
      coef * e2 +
      2.0 * (z0 / psi - 1.0) * u2 * v2 / (z2 * z2 * z2) -
      (u2 * v0 + u0 * v2) / (z2 * z2) / psi +
      dot_psi_u * inv_psi2 * (z0 * v2 / (z2 * z2) - v0 / z2) +
      dot_psi_v * inv_psi2 * (z0 * u2 / (z2 * z2) - u0 / z2)
    )
  shift[0] = self.grad[0] * sigma_mu - eta0
  shift[1] = self.grad[1] * sigma_mu - eta1
  shift[2] = self.grad[2] * sigma_mu - eta2
}

// =========================================================================
// PowerCone internals
// =========================================================================

///|
fn pow_is_primal_feasible_scalars(
  alpha : Double,
  s0 : Double,
  s1 : Double,
  s2 : Double,
) -> Bool {
  if s0 > 0.0 && s1 > 0.0 {
    let res = @math.exp(
        2.0 * alpha * logsafe(s0) + 2.0 * (1.0 - alpha) * logsafe(s1),
      ) -
      s2 * s2
    if res > 0.0 {
      return true
    }
  }
  false
}

///|
fn pow_is_dual_feasible_scalars(
  alpha : Double,
  z0 : Double,
  z1 : Double,
  z2 : Double,
) -> Bool {
  if z0 > 0.0 && z1 > 0.0 {
    let res = @math.exp(
        2.0 * alpha * logsafe(z0 / alpha) +
        2.0 * (1.0 - alpha) * logsafe(z1 / (1.0 - alpha)),
      ) -
      z2 * z2
    if res > 0.0 {
      return true
    }
  }
  false
}

///|
fn newton_raphson_powcone(s3 : Double, phi : Double, alpha : Double) -> Double {
  let inv_s3 = 1.0 / s3
  let mut x = -inv_s3 +
    (2.0 * s3 + (phi * phi / (s3 * s3) + 3.0 * phi).sqrt()) / (phi - s3 * s3)
  let oma = 1.0 - alpha
  let a2 = 2.0 * alpha
  let b2 = 2.0 * oma
  let a1_s3 = (1.0 + alpha) * inv_s3
  let b1_s3 = (2.0 - alpha) * inv_s3
  let a2_sq = a2 * alpha
  let b2_sq = b2 * oma
  let t0_minus_logphi = -a2 * logsafe(alpha) - b2 * logsafe(oma) - logsafe(phi)
  let sqrt_eps = EPSILON.sqrt()
  for _ in 0..<100 {
    let t1 = x * x
    let t2 = 2.0 * x * inv_s3
    let f0 = a2 * logsafe(a2 * t1 + (1.0 + alpha) * t2) +
      b2 * logsafe(b2 * t1 + (2.0 - alpha) * t2) +
      t0_minus_logphi -
      logsafe(t1 + t2) -
      2.0 * logsafe(t2)
    let dfdx = a2_sq / (alpha * x + a1_s3) +
      b2_sq / (oma * x + b1_s3) -
      2.0 * (x + inv_s3) / (t1 + t2)
    let dx = -f0 / dfdx
    if dx < EPSILON || (dx / x).abs() < sqrt_eps || dfdx.abs() < EPSILON {
      break
    }
    x += dx
  }
  x
}

///|
fn pow_gradient_primal(
  alpha : Double,
  s0 : Double,
  s1 : Double,
  s2 : Double,
) -> (Double, Double, Double) {
  let phi = @math.pow(s0, 2.0 * alpha) * @math.pow(s1, 2.0 - 2.0 * alpha)
  let abs_s = s2.abs()
  if abs_s > EPSILON {
    let mut g2 = newton_raphson_powcone(abs_s, phi, alpha)
    if s2 < 0.0 {
      g2 = -g2
    }
    let g0 = -(alpha * g2 * s2 + 1.0 + alpha) / s0
    let g1 = -((1.0 - alpha) * g2 * s2 + 2.0 - alpha) / s1
    (g0, g1, g2)
  } else {
    (-(1.0 + alpha) / s0, -(2.0 - alpha) / s1, 0.0)
  }
}

///|
fn pow_barrier_primal(
  alpha : Double,
  s0 : Double,
  s1 : Double,
  s2 : Double,
) -> Double {
  let (g0, g1, g2) = pow_gradient_primal(alpha, s0, s1, s2)
  let term = @math.pow(-g0 / alpha, 2.0 * alpha) *
    @math.pow(-g1 / (1.0 - alpha), 2.0 - 2.0 * alpha) -
    g2 * g2
  logsafe(term) + (1.0 - alpha) * logsafe(-g0) + alpha * logsafe(-g1) - 3.0
}

///|
fn pow_barrier_dual(
  alpha : Double,
  z0 : Double,
  z1 : Double,
  z2 : Double,
) -> Double {
  let arg1 = @math.pow(z0 / alpha, 2.0 * alpha) *
    @math.pow(z1 / (1.0 - alpha), 2.0 - 2.0 * alpha) -
    z2 * z2
  -logsafe(arg1) - (1.0 - alpha) * logsafe(z0) - alpha * logsafe(z1)
}

///|
fn PowerCone::update_dual_grad_h(
  self : PowerCone,
  z : MutSlice[Double],
) -> Unit {
  let zd = z.data
  let zo = z.off
  let z0 = zd[zo]
  let z1 = zd[zo + 1]
  let z2 = zd[zo + 2]
  let alpha = self.alpha
  let oma = 1.0 - alpha
  let phi = @math.pow(z0 / alpha, 2.0 * alpha) * @math.pow(z1 / oma, 2.0 * oma)
  let psi = phi - z2 * z2
  let inv_psi = 1.0 / psi
  let inv_z0 = 1.0 / z0
  let inv_z1 = 1.0 / z1
  let gp0 = 2.0 * alpha * phi * inv_z0 * inv_psi
  let gp1 = 2.0 * oma * phi * inv_z1 * inv_psi
  let gp2 = -2.0 * z2 * inv_psi
  let hd = self.h_dual.data
  hd[0] = gp0 * gp0 -
    2.0 * alpha * (2.0 * alpha - 1.0) * phi * inv_z0 * inv_z0 * inv_psi +
    oma * inv_z0 * inv_z0
  hd[1] = gp0 * gp1 - 4.0 * alpha * oma * phi * inv_z0 * inv_z1 * inv_psi
  hd[2] = gp1 * gp1 -
    2.0 * oma * (1.0 - 2.0 * alpha) * phi * inv_z1 * inv_z1 * inv_psi +
    alpha * inv_z1 * inv_z1
  hd[3] = gp0 * gp2
  hd[4] = gp1 * gp2
  hd[5] = gp2 * gp2 + 2.0 * inv_psi
  self.grad[0] = -gp0 - oma * inv_z0
  self.grad[1] = -gp1 - alpha * inv_z1
  self.grad[2] = -gp2
}

///|
fn PowerCone::higher_correction_into_shift(
  self : PowerCone,
  shift : MutSlice[Double],
  ds : MutSlice[Double],
  v : MutSlice[Double],
  sigma_mu : Double,
) -> Unit {
  let hd = self.h_dual.data
  let h00 = hd[0]
  if h00 <= 0.0 || !h00.is_finite() {
    shift[0] = self.grad[0] * sigma_mu
    shift[1] = self.grad[1] * sigma_mu
    shift[2] = self.grad[2] * sigma_mu
    return
  }
  let l00 = h00.sqrt()
  let l10 = hd[1] / l00
  let d11 = hd[2] - l10 * l10
  if d11 <= 0.0 || !d11.is_finite() {
    shift[0] = self.grad[0] * sigma_mu
    shift[1] = self.grad[1] * sigma_mu
    shift[2] = self.grad[2] * sigma_mu
    return
  }
  let l11 = d11.sqrt()
  let l20 = hd[3] / l00
  let l21 = (hd[4] - l10 * l20) / l11
  let d22 = hd[5] - l20 * l20 - l21 * l21
  if d22 <= 0.0 || !d22.is_finite() {
    shift[0] = self.grad[0] * sigma_mu
    shift[1] = self.grad[1] * sigma_mu
    shift[2] = self.grad[2] * sigma_mu
    return
  }
  let l22 = d22.sqrt()
  let y0 = ds[0] / l00
  let y1 = (ds[1] - l10 * y0) / l11
  let y2 = (ds[2] - l20 * y0 - l21 * y1) / l22
  let u2 = y2 / l22
  let u1 = (y1 - l21 * u2) / l11
  let u0 = (y0 - l10 * u1 - l20 * u2) / l00
  let v0 = v[0]
  let v1 = v[1]
  let v2 = v[2]
  let z = self.z
  let z0 = z[0]
  let z1 = z[1]
  let z2 = z[2]
  let alpha = self.alpha
  let oma = 1.0 - alpha
  let phi = @math.pow(z0 / alpha, 2.0 * alpha) * @math.pow(z1 / oma, 2.0 * oma)
  let psi = phi - z2 * z2
  let inv_z0 = 1.0 / z0
  let inv_z1 = 1.0 / z1
  let e0 = 2.0 * alpha * phi * inv_z0
  let e1 = 2.0 * oma * phi * inv_z1
  let e2 = -2.0 * z2
  let p00 = 2.0 * alpha * (2.0 * alpha - 1.0) * phi * inv_z0 * inv_z0
  let p01 = 4.0 * alpha * oma * phi * inv_z0 * inv_z1
  let p11 = 2.0 * oma * (1.0 - 2.0 * alpha) * phi * inv_z1 * inv_z1
  let dot_psi_u = u0 * e0 + u1 * e1 + u2 * e2
  let dot_psi_v = v0 * e0 + v1 * e1 + v2 * e2
  let hv0 = p00 * v0 + p01 * v1
  let hv1 = p01 * v0 + p11 * v1
  let hv2 = -2.0 * v2
  let hu0 = p00 * u0 + p01 * u1
  let hu1 = p01 * u0 + p11 * u1
  let hu2 = -2.0 * u2
  let u_dot_hpsiv = u0 * hv0 + u1 * hv1 + u2 * hv2
  let coef = (u_dot_hpsiv * psi - 2.0 * dot_psi_u * dot_psi_v) /
    (psi * psi * psi)
  let coef2 = 4.0 *
    alpha *
    (2.0 * alpha - 1.0) *
    oma *
    phi *
    (u0 * inv_z0 - u1 * inv_z1) *
    (v0 * inv_z0 - v1 * inv_z1) /
    psi
  let inv_psi2 = 1.0 / (psi * psi)
  let dpu_ip2 = dot_psi_u * inv_psi2
  let dpv_ip2 = dot_psi_v * inv_psi2
  let eta0 = 0.5 *
    (
      coef * e0 -
      2.0 * oma * u0 * v0 * inv_z0 * inv_z0 * inv_z0 +
      coef2 * inv_z0 +
      hv0 * dpu_ip2 +
      hu0 * dpv_ip2
    )
  let eta1 = 0.5 *
    (
      coef * e1 -
      2.0 * alpha * u1 * v1 * inv_z1 * inv_z1 * inv_z1 -
      coef2 * inv_z1 +
      hv1 * dpu_ip2 +
      hu1 * dpv_ip2
    )
  let eta2 = 0.5 * (coef * e2 + hv2 * dpu_ip2 + hu2 * dpv_ip2)
  shift[0] = self.grad[0] * sigma_mu - eta0
  shift[1] = self.grad[1] * sigma_mu - eta1
  shift[2] = self.grad[2] * sigma_mu - eta2
}

// =========================================================================
// GenPowerCone internals
// =========================================================================

///|
fn GenPowerCone::is_primal_feasible_shifted(
  self : GenPowerCone,
  s : MutSlice[Double],
  ds : MutSlice[Double],
  step : Double,
) -> Bool {
  let dim1 = self.alpha.length()
  let dim2 = self.dim2
  let sd = s.data
  let so = s.off
  let dsd = ds.data
  let dso = ds.off
  let two_a = self.two_alpha
  let mut log_prod = 0.0
  for i in 0..<dim1 {
    let si = sd[so + i] + step * dsd[dso + i]
    if si <= 0.0 {
      return false
    }
    log_prod += two_a[i] * logsafe(si)
  }
  let mut tail_sq = 0.0
  for i in 0..<dim2 {
    let wi = sd[so + dim1 + i] + step * dsd[dso + dim1 + i]
    tail_sq += wi * wi
  }
  @math.exp(log_prod) - tail_sq > 0.0
}

///|
fn GenPowerCone::is_dual_feasible_shifted(
  self : GenPowerCone,
  z : MutSlice[Double],
  dz : MutSlice[Double],
  step : Double,
) -> Bool {
  let dim1 = self.alpha.length()
  let dim2 = self.dim2
  let zd = z.data
  let zo = z.off
  let dzd = dz.data
  let dzo = dz.off
  let two_a = self.two_alpha
  let mut log_prod = self.log_alpha_term
  for i in 0..<dim1 {
    let zi = zd[zo + i] + step * dzd[dzo + i]
    if zi <= 0.0 {
      return false
    }
    log_prod += two_a[i] * logsafe(zi)
  }
  let mut tail_sq = 0.0
  for i in 0..<dim2 {
    let wi = zd[zo + dim1 + i] + step * dzd[dzo + dim1 + i]
    tail_sq += wi * wi
  }
  @math.exp(log_prod) - tail_sq > 0.0
}

///|
fn GenPowerCone::barrier_dual_arr(
  self : GenPowerCone,
  z : Array[Double],
) -> Double {
  let dim1 = self.alpha.length()
  let dim2 = self.dim2
  let alpha = self.alpha
  let two_a = self.two_alpha
  let mut res = self.log_alpha_term
  let mut barrier = 0.0
  for i in 0..<dim1 {
    let lzi = logsafe(z[i])
    res += two_a[i] * lzi
    barrier -= lzi * (1.0 - alpha[i])
  }
  let mut tail_sq = 0.0
  for i in 0..<dim2 {
    let wi = z[dim1 + i]
    tail_sq += wi * wi
  }
  barrier - logsafe(@math.exp(res) - tail_sq)
}

///|
fn newton_raphson_genpowcone(
  norm_r : Double,
  log_phi : Double,
  phi : Double,
  two_alpha : Array[Double],
  one_plus_a_over_a : Array[Double],
  psi : Double,
) -> Double {
  let inv_nr = 1.0 / norm_r
  let nr2 = norm_r * norm_r
  let mut x = -inv_nr +
    (psi * norm_r + ((phi / nr2 + psi * psi - 1.0) * phi).sqrt()) / (phi - nr2)
  let two_inv_nr = 2.0 * inv_nr
  let dim1 = two_alpha.length()
  let sqrt_eps = EPSILON.sqrt()
  for _ in 0..<100 {
    let x2_term = x * x + two_inv_nr * x
    let x_nr = x * norm_r
    let mut f0 = -logsafe(x2_term) - log_phi
    let mut f1 = -(2.0 * x + two_inv_nr) / x2_term
    for i in 0..<dim1 {
      let a2 = two_alpha[i]
      let denom = x_nr + one_plus_a_over_a[i]
      f0 += a2 * logsafe(denom)
      f1 += a2 * norm_r / denom
    }
    let dx = -f0 / f1
    if dx < EPSILON || (dx / x).abs() < sqrt_eps || f1.abs() < EPSILON {
      break
    }
    x += dx
  }
  x
}

///|
fn GenPowerCone::gradient_primal_arr(
  self : GenPowerCone,
  g : Array[Double],
  s : Array[Double],
) -> Unit {
  let dim1 = self.alpha.length()
  let dim2 = self.dim2
  let alpha = self.alpha
  let two_a = self.two_alpha
  let mut log_phi = 0.0
  for i in 0..<dim1 {
    log_phi += two_a[i] * logsafe(s[i])
  }
  let phi = @math.exp(log_phi)
  let mut tail_sq = 0.0
  for i in 0..<dim2 {
    let ri = s[dim1 + i]
    tail_sq += ri * ri
  }
  let norm_r = tail_sq.sqrt()
  if norm_r > EPSILON {
    let g1 = newton_raphson_genpowcone(
      norm_r,
      log_phi,
      phi,
      two_a,
      self.one_plus_a_over_a,
      self.psi,
    )
    let g1_over_nr = g1 / norm_r
    for i in 0..<dim2 {
      g[dim1 + i] = g1_over_nr * s[dim1 + i]
    }
    let g1_nr = g1 * norm_r
    for i in 0..<dim1 {
      let ai = alpha[i]
      g[i] = -(1.0 + ai + ai * g1_nr) / s[i]
    }
  } else {
    for i in 0..<dim2 {
      g[dim1 + i] = 0.0
    }
    for i in 0..<dim1 {
      g[i] = -(1.0 + alpha[i]) / s[i]
    }
  }
}

///|
fn GenPowerCone::barrier_primal_arr(
  self : GenPowerCone,
  s : Array[Double],
) -> Double {
  let g = self.work_pb
  self.gradient_primal_arr(g, s)
  for i in 0..<g.length() {
    g[i] = -g[i]
  }
  -self.barrier_dual_arr(g) - (self.alpha.length() + 1).to_double()
}

///|
fn GenPowerCone::update_dual_grad_h(
  self : GenPowerCone,
  z : MutSlice[Double],
) -> Unit {
  let dim1 = self.alpha.length()
  let dim2 = self.dim2
  let zd = z.data
  let zo = z.off
  let alpha = self.alpha
  let two_a = self.two_alpha
  let mut log_phi = self.log_alpha_term
  for i in 0..<dim1 {
    log_phi += two_a[i] * logsafe(zd[zo + i])
  }
  let phi = @math.exp(log_phi)
  let mut norm2w = 0.0
  for i in 0..<dim2 {
    let wi = zd[zo + dim1 + i]
    norm2w += wi * wi
  }
  let zeta = phi - norm2w
  let inv_zeta = 1.0 / zeta
  let phi_inv_zeta = phi * inv_zeta
  let p0 = (phi * (phi + norm2w) * 0.5).sqrt()
  let p1 = -2.0 * phi / p0
  let q0 = (zeta * phi * 0.5).sqrt()
  let r1 = 2.0 * (zeta / (phi + norm2w)).sqrt()
  let p0_z = p0 * inv_zeta
  let p1_z = p1 * inv_zeta
  let q0_z = q0 * inv_zeta
  let r1_z = r1 * inv_zeta
  let two_z = 2.0 * inv_zeta
  let grad = self.grad
  let p = self.p
  let q = self.q
  let r = self.r
  let d1 = self.d1
  for i in 0..<dim1 {
    let ai = alpha[i]
    let zi = zd[zo + i]
    let inv_zi = 1.0 / zi
    let tau_i = two_a[i] * inv_zi
    grad[i] = -tau_i * phi_inv_zeta - (1.0 - ai) * inv_zi
    d1[i] = (tau_i * phi_inv_zeta + (1.0 - ai) * inv_zi) * inv_zi
    p[i] = p0_z * tau_i
    q[i] = q0_z * tau_i
  }
  self.d2 = two_z
  for i in 0..<dim2 {
    let wi = zd[zo + dim1 + i]
    grad[dim1 + i] = two_z * wi
    p[dim1 + i] = p1_z * wi
    r[i] = r1_z * wi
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
      let sd = s.data
      let so = s.off
      let zd = z.data
      let zo = z.off
      let lam = c.lambda
      let w = c.w
      for i in 0..<c.dim {
        let si = sd[so + i]
        let zi = zd[zo + i]
        lam[i] = (si * zi).sqrt()
        w[i] = (si / zi).sqrt()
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
          let (zt0, zt1, zt2) = exp_gradient_primal(s[0], s[1], s[2])
          update_3d_hs_primal_dual(c.h_dual, c.hs, c.grad, zt0, zt1, zt2, s, z)
        }
      }
      c.z[0] = z[0]
      c.z[1] = z[1]
      c.z[2] = z[2]
      true
    }
    Pow(c) => {
      c.update_dual_grad_h(z)
      match scaling_strategy {
        Dual => c.hs.scaled_from(mu, c.h_dual)
        PrimalDual => {
          let (zt0, zt1, zt2) = pow_gradient_primal(c.alpha, s[0], s[1], s[2])
          update_3d_hs_primal_dual(c.h_dual, c.hs, c.grad, zt0, zt1, zt2, s, z)
        }
      }
      c.z[0] = z[0]
      c.z[1] = z[1]
      c.z[2] = z[2]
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
    Nonneg(c) => {
      let yd = y.data
      let yo = y.off
      let xd = x.data
      let xo = x.off
      let w = c.w
      for i in 0..<c.dim {
        let wi = w[i]
        yd[yo + i] = wi * (wi * xd[xo + i])
      }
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
      let dim2 = c.dim2
      let dim = dim1 + dim2
      let xd = x.data
      let xo = x.off
      let yd = y.data
      let yo = y.off
      let p = c.p
      let q = c.q
      let r = c.r
      let d1 = c.d1
      let d2 = c.d2
      let mu = c.mu
      let mut coef_p = 0.0
      let mut coef_q = 0.0
      for i in 0..<dim1 {
        let xi = xd[xo + i]
        coef_p += p[i] * xi
        coef_q += q[i] * xi
      }
      let mut coef_r = 0.0
      for i in 0..<dim2 {
        let xi = xd[xo + dim1 + i]
        coef_p += p[dim1 + i] * xi
        coef_r += r[i] * xi
      }
      for i in 0..<dim1 {
        yd[yo + i] = mu * (d1[i] * xd[xo + i] - coef_q * q[i] + coef_p * p[i])
      }
      for i in 0..<dim2 {
        yd[yo + dim1 + i] = mu *
          (d2 * xd[xo + dim1 + i] - coef_r * r[i] + coef_p * p[dim1 + i])
      }
      ignore(dim)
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
    Nonneg(c) => {
      let dsd = ds.data
      let dso = ds.off
      let lam = c.lambda
      for i in 0..<c.dim {
        let li = lam[i]
        dsd[dso + i] = li * li
      }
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
    Nonneg(c) => {
      let shd = shift.data
      let sho = shift.off
      let szd = step_z.data
      let szo = step_z.off
      let ssd = step_s.data
      let sso = step_s.off
      let w = c.w
      for i in 0..<c.dim {
        let wi = w[i]
        let dzi = szd[szo + i] * wi
        let dsi = ssd[sso + i] / wi
        szd[szo + i] = dzi
        ssd[sso + i] = dsi
        shd[sho + i] = dsi * dzi - sigma_mu
      }
    }
    SOC(_) | PSD(_) => {
      slice_copy_from(shift, step_z)
      self.mul_w(N, step_z, shift, 1.0, 0.0)
      slice_copy_from(shift, step_s)
      self.mul_winv(T, step_s, shift, 1.0, 0.0)
      self.circ_op(shift, step_s, step_z)
      self.scaled_unit_shift(shift, -sigma_mu, PrimalCone)
    }
    Exp(c) => c.higher_correction_into_shift(shift, step_s, step_z, sigma_mu)
    Pow(c) => c.higher_correction_into_shift(shift, step_s, step_z, sigma_mu)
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
    Nonneg(c) => {
      let od = out.data
      let oo = out.off
      let dsd = ds.data
      let dso = ds.off
      let zd = z.data
      let zo = z.off
      for i in 0..<c.dim {
        od[oo + i] = dsd[dso + i] / zd[zo + i]
      }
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
      let dzd = dz.data
      let dzo = dz.off
      let dsd = ds.data
      let dso = ds.off
      let zd = z.data
      let zo = z.off
      let sd = s.data
      let so = s.off
      let mut az = alpha_max
      let mut a_s = alpha_max
      for i in 0..<c.dim {
        let dzi = dzd[dzo + i]
        if dzi < 0.0 {
          let r = -zd[zo + i] / dzi
          if r < az {
            az = r
          }
        }
        let dsi = dsd[dso + i]
        if dsi < 0.0 {
          let r = -sd[so + i] / dsi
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
      let step = settings.linesearch_backtrack_step
      let amin = settings.min_terminate_step_length
      let z0 = z[0]
      let z1 = z[1]
      let z2 = z[2]
      let dz0 = dz[0]
      let dz1 = dz[1]
      let dz2 = dz[2]
      let mut az = alpha_max
      while true {
        if exp_is_dual_feasible_scalars(
            z0 + az * dz0,
            z1 + az * dz1,
            z2 + az * dz2,
          ) {
          break
        }
        az *= step
        if az < amin {
          az = 0.0
          break
        }
      }
      let s0 = s[0]
      let s1 = s[1]
      let s2 = s[2]
      let ds0 = ds[0]
      let ds1 = ds[1]
      let ds2 = ds[2]
      let mut a_s = alpha_max
      while true {
        if exp_is_primal_feasible_scalars(
            s0 + a_s * ds0,
            s1 + a_s * ds1,
            s2 + a_s * ds2,
          ) {
          break
        }
        a_s *= step
        if a_s < amin {
          a_s = 0.0
          break
        }
      }
      (az, a_s)
    }
    Pow(c) => {
      let a = c.alpha
      let step = settings.linesearch_backtrack_step
      let amin = settings.min_terminate_step_length
      let z0 = z[0]
      let z1 = z[1]
      let z2 = z[2]
      let dz0 = dz[0]
      let dz1 = dz[1]
      let dz2 = dz[2]
      let mut az = alpha_max
      while true {
        if pow_is_dual_feasible_scalars(
            a,
            z0 + az * dz0,
            z1 + az * dz1,
            z2 + az * dz2,
          ) {
          break
        }
        az *= step
        if az < amin {
          az = 0.0
          break
        }
      }
      let s0 = s[0]
      let s1 = s[1]
      let s2 = s[2]
      let ds0 = ds[0]
      let ds1 = ds[1]
      let ds2 = ds[2]
      let mut a_s = alpha_max
      while true {
        if pow_is_primal_feasible_scalars(
            a,
            s0 + a_s * ds0,
            s1 + a_s * ds1,
            s2 + a_s * ds2,
          ) {
          break
        }
        a_s *= step
        if a_s < amin {
          a_s = 0.0
          break
        }
      }
      (az, a_s)
    }
    GenPow(c) => {
      let step = settings.linesearch_backtrack_step
      let amin = settings.min_terminate_step_length
      let mut az = alpha_max
      while true {
        if c.is_dual_feasible_shifted(z, dz, az) {
          break
        }
        az *= step
        if az < amin {
          az = 0.0
          break
        }
      }
      let mut a_s = alpha_max
      while true {
        if c.is_primal_feasible_shifted(s, ds, a_s) {
          break
        }
        a_s *= step
        if a_s < amin {
          a_s = 0.0
          break
        }
      }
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
    Exp(_) =>
      exp_barrier_dual(
        z[0] + alpha * dz[0],
        z[1] + alpha * dz[1],
        z[2] + alpha * dz[2],
      ) +
      exp_barrier_primal(
        s[0] + alpha * ds[0],
        s[1] + alpha * ds[1],
        s[2] + alpha * ds[2],
      )
    Pow(c) =>
      pow_barrier_dual(
        c.alpha,
        z[0] + alpha * dz[0],
        z[1] + alpha * dz[1],
        z[2] + alpha * dz[2],
      ) +
      pow_barrier_primal(
        c.alpha,
        s[0] + alpha * ds[0],
        s[1] + alpha * ds[1],
        s[2] + alpha * ds[2],
      )
    GenPow(c) => {
      let work = c.work
      let dim = work.length()
      let sd = s.data
      let so = s.off
      let dsd = ds.data
      let dso = ds.off
      for i in 0..<dim {
        work[i] = sd[so + i] + alpha * dsd[dso + i]
      }
      let bp = c.barrier_primal_arr(work)
      let zd = z.data
      let zo = z.off
      let dzd = dz.data
      let dzo = dz.off
      for i in 0..<dim {
        work[i] = zd[zo + i] + alpha * dzd[dzo + i]
      }
      let bd = c.barrier_dual_arr(work)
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
