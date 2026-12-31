///|
/// Independent primal-dual optimality & Farkas infeasibility certificate verifier,
/// plus strict membership auditing for all 7 supported convex cones (primal K and dual K*).

///|
#derive(Debug)
pub(all) struct ConeMembershipReport {
  cone_index : Int32
  cone : SupportedConeT
  primal_violation : Double
  dual_violation : Double
  complementarity : Double
  primal_feasible : Bool
  dual_feasible : Bool
}

///|
/// Independent KKT optimality, duality-gap, cone-membership, and Farkas infeasibility audit report
/// returned by `verify_solution`.
#derive(Debug)
pub(all) struct CertificateReport {
  status : SolverStatus
  primal_obj : Double
  dual_obj : Double
  primal_residual_inf : Double
  dual_residual_inf : Double
  primal_residual_rel : Double
  dual_residual_rel : Double
  componentwise_primal_err : Double
  componentwise_dual_err : Double
  worst_primal_row : Int32
  worst_dual_col : Int32
  complementarity_abs : Double
  duality_gap_abs : Double
  duality_gap_rel : Double
  max_primal_cone_violation : Double
  max_dual_cone_violation : Double
  infeasibility_residual : Double
  cone_reports : Array[ConeMembershipReport]
  is_certified : Bool
  is_strict_certified : Bool
}

///|
/// Format a compact single-line summary of the KKT / cone certification audit.
pub fn CertificateReport::summary(self : CertificateReport) -> String {
  let cert_tag = if self.is_certified { "CERTIFIED" } else { "UNVERIFIED" }
  "[" +
  cert_tag +
  "] status=" +
  self.status.to_string() +
  " prim_obj=" +
  self.primal_obj.to_string() +
  " dual_obj=" +
  self.dual_obj.to_string() +
  " r_prim=" +
  self.primal_residual_inf.to_string() +
  " r_dual=" +
  self.dual_residual_inf.to_string() +
  " |s'z|=" +
  self.complementarity_abs.to_string() +
  " cone_viol=(K:" +
  self.max_primal_cone_violation.to_string() +
  ", K*:" +
  self.max_dual_cone_violation.to_string() +
  ")"
}

///|
fn vec_all_finite(v : ArrayView[Double]) -> Bool {
  for x in v {
    if !x.is_finite() {
      return false
    }
  }
  true
}

///|
fn exp_primal_violation(s : ArrayView[Double]) -> Double {
  let x = s[0]
  let y = s[1]
  let z = s[2]
  if !x.is_finite() || !y.is_finite() || !z.is_finite() {
    return @double.infinity
  }
  // Closure boundary branch: y == 0, x <= 0, z >= 0
  let v_bnd = @cmp.maximum(
    y.abs(),
    @cmp.maximum(@cmp.maximum(0.0, x), @cmp.maximum(0.0, -z)),
  )
  // Interior branch: y > 0, y * exp(x / y) <= z
  let v_int = if y > 0.0 {
    let ratio = x / y
    let v_z = if ratio <= 700.0 {
      @cmp.maximum(0.0, y * @math.exp(ratio) - z)
    } else {
      @double.infinity
    }
    if z > 0.0 {
      let v_x = @cmp.maximum(0.0, x - y * @math.ln(z / y))
      @cmp.minimum(v_x, v_z)
    } else {
      v_z
    }
  } else {
    @double.infinity
  }
  @cmp.minimum(v_bnd, v_int)
}

///|
fn exp_dual_violation(z : ArrayView[Double]) -> Double {
  let u = z[0]
  let v = z[1]
  let w = z[2]
  if !u.is_finite() || !v.is_finite() || !w.is_finite() {
    return @double.infinity
  }
  // Closure boundary branch: u == 0, v >= 0, w >= 0
  let v_bnd = @cmp.maximum(
    u.abs(),
    @cmp.maximum(@cmp.maximum(0.0, -v), @cmp.maximum(0.0, -w)),
  )
  // Interior branch: u < 0, -u * exp(v / u - 1) <= w
  let v_int = if u < 0.0 {
    let ratio = v / u - 1.0
    let v_w = if ratio <= 700.0 {
      @cmp.maximum(0.0, -u * @math.exp(ratio) - w)
    } else {
      @double.infinity
    }
    if w > 0.0 {
      // Equivalent to v >= u + u * ln(-w / u)
      let v_v = @cmp.maximum(0.0, u + u * @math.ln(-w / u) - v)
      @cmp.minimum(v_v, v_w)
    } else {
      v_w
    }
  } else {
    @double.infinity
  }
  @cmp.minimum(v_bnd, v_int)
}

///|
fn power_cone_violation(
  v : ArrayView[Double],
  alpha : Double,
  is_dual : Bool,
) -> Double {
  let x = v[0]
  let y = v[1]
  let z = v[2]
  if !x.is_finite() || !y.is_finite() || !z.is_finite() {
    return @double.infinity
  }
  let v_pos = @cmp.maximum(@cmp.maximum(0.0, -x), @cmp.maximum(0.0, -y))
  let xp = @cmp.maximum(0.0, x)
  let yp = @cmp.maximum(0.0, y)
  let lhs = if xp == 0.0 || yp == 0.0 {
    0.0
  } else if is_dual {
    @math.pow(xp / alpha, alpha) * @math.pow(yp / (1.0 - alpha), 1.0 - alpha)
  } else {
    @math.pow(xp, alpha) * @math.pow(yp, 1.0 - alpha)
  }
  let v_pow = @cmp.maximum(0.0, z.abs() - lhs)
  @cmp.maximum(v_pos, v_pow)
}

///|
fn gen_power_cone_violation(
  v : ArrayView[Double],
  alpha : Array[Double],
  dim2 : Int32,
  is_dual : Bool,
) -> Double {
  if !vec_all_finite(v) {
    return @double.infinity
  }
  let dim1 = alpha.length()
  let mut v_pos = 0.0
  let mut any_nonpos = false
  let mut log_prod = 0.0
  for i in 0..<dim1 {
    let pi = v[i]
    if pi < 0.0 {
      let neg = -pi
      if neg > v_pos {
        v_pos = neg
      }
    }
    if pi <= 0.0 {
      any_nonpos = true
    } else {
      let base = if is_dual { pi / alpha[i] } else { pi }
      log_prod += alpha[i] * @math.ln(base)
    }
  }
  let lhs = if any_nonpos { 0.0 } else { @math.exp(log_prod) }
  let norm_r = vec_norm(v[dim1:dim1 + dim2])
  let v_pow = @cmp.maximum(0.0, norm_r - lhs)
  @cmp.maximum(v_pos, v_pow)
}

///|
fn psd_cone_violation(v : ArrayView[Double], n : Int32) -> Double {
  if n == 0 {
    return 0.0
  }
  if !vec_all_finite(v) {
    return @double.infinity
  }
  let mat = DenseMat::zeros(n, n)
  let tmp = Array::makei(v.length(), fn(i) { v[i] })
  svec_to_mat(mat, MutSlice::from_array(tmp))
  let eig = DenseEig::new(n)
  eig.eigvals(mat)
  let min_eig = eig.lambda[0]
  if !min_eig.is_finite() {
    @double.infinity
  } else {
    @cmp.maximum(0.0, -min_eig)
  }
}

///|
/// Project a cone slice onto the exact feasible cone `K` (is_dual=false) or `K*` (is_dual=true).
/// Used for all-7-cone projected Farkas stationarity & margin-preservation auditing
/// (eliminating tiny-violation × large-matrix cancellation attacks across SOC, PSD, Exp, Pow, GenPow).
fn project_cone_block_into(
  cone : SupportedConeT,
  src : ArrayView[Double],
  dst : Array[Double],
  offset : Int32,
  is_dual : Bool,
) -> Unit {
  let nv = src.length()
  for k in 0..<nv {
    dst[offset + k] = src[k]
  }
  match cone {
    ZeroConeT(_) =>
      if !is_dual {
        for k in 0..<nv {
          dst[offset + k] = 0.0
        }
      }
    NonnegativeConeT(_) =>
      for k in 0..<nv {
        if src[k] < 0.0 {
          dst[offset + k] = 0.0
        }
      }
    SecondOrderConeT(d) =>
      if d == 1 {
        if src[0] < 0.0 {
          dst[offset] = 0.0
        }
      } else if d > 1 {
        let t = src[0]
        let r = vec_norm(src[1:d])
        if r <= t {
          ()
        } else if r <= -t {
          for k in 0..<d {
            dst[offset + k] = 0.0
          }
        } else {
          let half = 0.5 * (t + r)
          let scale = half / r
          dst[offset] = half
          for k in 1..<d {
            dst[offset + k] = src[k] * scale
          }
        }
      }
    PSDTriangleConeT(d) =>
      if d > 0 {
        let mat = DenseMat::zeros(d, d)
        let tmp = Array::makei(nv, fn(i) { src[i] })
        svec_to_mat(mat, MutSlice::from_array(tmp))
        let eig = DenseEig::new(d)
        let vecs = DenseMat::zeros(d, d)
        eig.eigh(mat, vecs)
        // Reconstruct M_+ = Q * diag(max(lambda, 0)) * Q^T
        let proj = DenseMat::zeros(d, d)
        let pdata = proj.data
        let qdata = vecs.data
        for k in 0..<d {
          let lam = eig.lambda[k]
          if lam > 0.0 {
            let kcol = k * d
            for c in 0..<d {
              let qc = lam * qdata[kcol + c]
              let ccol = c * d
              for r in 0..<=c {
                pdata[ccol + r] += qdata[kcol + r] * qc
              }
            }
          }
        }
        let out_slice = MutSlice::from_array(dst).sub(offset, offset + nv)
        mat_to_svec(out_slice, proj, true)
      }
    ExponentialConeT => {
      let a0 = src[0]
      let a1 = src[1]
      let a2 = src[2]
      if !is_dual {
        // Primal K_exp: (y > 0, y*exp(x/y) <= z) U (y == 0, x <= 0, z >= 0)
        let bx = @cmp.minimum(0.0, a0)
        let by = 0.0
        let bz = @cmp.maximum(0.0, a2)
        let mut best_x = bx
        let mut best_y = by
        let mut best_z = bz
        let mut best_d2 = (bx - a0) * (bx - a0) +
          (by - a1) * (by - a1) +
          (bz - a2) * (bz - a2)
        if a1 > 0.0 {
          let ratio = a0 / a1
          if ratio <= 700.0 {
            let cz = @cmp.maximum(a2, a1 * @math.exp(ratio))
            let d2 = (cz - a2) * (cz - a2)
            if d2 < best_d2 {
              best_d2 = d2
              best_x = a0
              best_y = a1
              best_z = cz
            }
          }
          if a2 > 0.0 {
            let cx = @cmp.minimum(a0, a1 * @math.ln(a2 / a1))
            let d2 = (cx - a0) * (cx - a0)
            if d2 < best_d2 {
              best_x = cx
              best_y = a1
              best_z = a2
            }
          }
        }
        dst[offset] = best_x
        dst[offset + 1] = best_y
        dst[offset + 2] = best_z
      } else {
        // Dual K_exp*: (u < 0, -u*exp(v/u - 1) <= w) U (u == 0, v >= 0, w >= 0)
        let bu = 0.0
        let bv = @cmp.maximum(0.0, a1)
        let bw = @cmp.maximum(0.0, a2)
        let mut best_u = bu
        let mut best_v = bv
        let mut best_w = bw
        let mut best_d2 = (bu - a0) * (bu - a0) +
          (bv - a1) * (bv - a1) +
          (bw - a2) * (bw - a2)
        if a0 < 0.0 {
          let ratio = a1 / a0 - 1.0
          if ratio <= 700.0 {
            let cw = @cmp.maximum(a2, -a0 * @math.exp(ratio))
            let d2 = (cw - a2) * (cw - a2)
            if d2 < best_d2 {
              best_d2 = d2
              best_u = a0
              best_v = a1
              best_w = cw
            }
          }
          if a2 > 0.0 {
            let cv = @cmp.maximum(a1, a0 + a0 * @math.ln(-a2 / a0))
            let d2 = (cv - a1) * (cv - a1)
            if d2 < best_d2 {
              best_u = a0
              best_v = cv
              best_w = a2
            }
          }
        }
        dst[offset] = best_u
        dst[offset + 1] = best_v
        dst[offset + 2] = best_w
      }
    }
    PowerConeT(alpha) => {
      let xp = @cmp.maximum(0.0, src[0])
      let yp = @cmp.maximum(0.0, src[1])
      dst[offset] = xp
      dst[offset + 1] = yp
      let lhs = if xp == 0.0 || yp == 0.0 {
        0.0
      } else if is_dual {
        @math.pow(xp / alpha, alpha) *
        @math.pow(yp / (1.0 - alpha), 1.0 - alpha)
      } else {
        @math.pow(xp, alpha) * @math.pow(yp, 1.0 - alpha)
      }
      let az = src[2].abs()
      if az > lhs && az > 0.0 {
        dst[offset + 2] = src[2] * (lhs / az)
      }
    }
    GenPowerConeT(alpha, dim2) => {
      let dim1 = alpha.length()
      let mut any_nonpos = false
      let mut log_prod = 0.0
      for i in 0..<dim1 {
        let pi = @cmp.maximum(0.0, src[i])
        dst[offset + i] = pi
        if pi <= 0.0 {
          any_nonpos = true
        } else {
          let base = if is_dual { pi / alpha[i] } else { pi }
          log_prod += alpha[i] * @math.ln(base)
        }
      }
      let lhs = if any_nonpos { 0.0 } else { @math.exp(log_prod) }
      let rn = vec_norm(src[dim1:dim1 + dim2])
      if rn > lhs && rn > 0.0 {
        let sc = lhs / rn
        for j in 0..<dim2 {
          dst[offset + dim1 + j] = src[dim1 + j] * sc
        }
      }
    }
  }
}

///|
fn cone_violation_impl(
  cone : SupportedConeT,
  v : ArrayView[Double],
  is_dual : Bool,
) -> Double raise SolverError {
  validate_cone_spec(cone)
  let nv = cone.nvars()
  if v.length() != nv {
    raise SolverError::BadInputData(
      "Vector length (" +
      v.length().to_string() +
      ") does not match cone " +
      cone.to_string() +
      " dimension (" +
      nv.to_string() +
      ")",
    )
  }
  match cone {
    ZeroConeT(d) =>
      if is_dual {
        if vec_all_finite(v) {
          0.0
        } else {
          @double.infinity
        }
      } else if d == 0 {
        0.0
      } else if !vec_all_finite(v) {
        @double.infinity
      } else {
        vec_norm_inf(v)
      }
    NonnegativeConeT(d) => {
      if d == 0 {
        return 0.0
      }
      if !vec_all_finite(v) {
        return @double.infinity
      }
      let mut viol = 0.0
      for x in v {
        if -x > viol {
          viol = -x
        }
      }
      viol
    }
    SecondOrderConeT(d) => {
      if d == 0 {
        return 0.0
      }
      if !vec_all_finite(v) {
        return @double.infinity
      }
      if d == 1 {
        @cmp.maximum(0.0, -v[0])
      } else {
        let tail_norm = vec_norm(v[1:d])
        @cmp.maximum(0.0, tail_norm - v[0])
      }
    }
    ExponentialConeT =>
      if is_dual {
        exp_dual_violation(v)
      } else {
        exp_primal_violation(v)
      }
    PowerConeT(alpha) => power_cone_violation(v, alpha, is_dual)
    GenPowerConeT(alpha, dim2) =>
      gen_power_cone_violation(v, alpha, dim2, is_dual)
    PSDTriangleConeT(dim) => psd_cone_violation(v, dim)
  }
}

///|
/// Compute the primal cone membership violation of `s` with respect to `cone` (0.0 means strictly in K).
pub fn cone_primal_violation(
  cone : SupportedConeT,
  s : ArrayView[Double],
) -> Double raise SolverError {
  cone_violation_impl(cone, s, false)
}

///|
/// Compute the dual cone membership violation of `z` with respect to `cone` (0.0 means strictly in K*).
pub fn cone_dual_violation(
  cone : SupportedConeT,
  z : ArrayView[Double],
) -> Double raise SolverError {
  cone_violation_impl(cone, z, true)
}

///|
/// Independently verify a `DefaultSolution` against original unscaled problem data `(P, q, A, b, cones)`.
/// Audits primal/dual residuals, objective values, complementarity, all 7 cone memberships (`s in K`, `z in K*`),
/// and Farkas certificates for `PrimalInfeasible` / `DualInfeasible` statuses.
pub fn verify_solution(
  p : CscMatrix,
  q : ArrayView[Double],
  a : CscMatrix,
  b : ArrayView[Double],
  cones : ArrayView[SupportedConeT],
  sol : DefaultSolution,
  tol~ : Double = 1.0e-6,
) -> CertificateReport raise SolverError {
  if !tol.is_finite() || tol <= 0.0 {
    raise SolverError::SettingsError("Verification tolerance must be positive")
  }
  ignore(validate_problem(p, q, a, b, cones))
  let n = q.length()
  let m = b.length()
  if sol.x.length() != n || sol.s.length() != m || sol.z.length() != m {
    raise SolverError::BadInputData(
      "Solution vector dimensions do not match problem dimensions",
    )
  }
  let p_triu = if p.is_triu() { p } else { p.to_triu() }
  let inf_thresh = (1.0 - EPSILON * 10.0) * get_infinity()
  let eliminated = Array::make(m, false)
  let mut offset = 0
  for cone in cones {
    let nv = cone.nvars()
    match cone {
      NonnegativeConeT(_) =>
        for k in 0..<nv {
          let row = offset + k
          if b[row] >= inf_thresh {
            eliminated[row] = true
          }
        }
      _ => ()
    }
    offset += nv
  }

  // Audit every cone block independently
  let cone_reports : Array[ConeMembershipReport] = []
  let mut max_p_viol = 0.0
  let mut max_d_viol = 0.0
  let mut total_sz = 0.0
  let mut row_ptr = 0
  for idx in 0..<cones.length() {
    let cone = cones[idx]
    let nv = cone.nvars()
    let s_slice = sol.s[row_ptr:row_ptr + nv]
    let z_slice = sol.z[row_ptr:row_ptr + nv]
    let pv = cone_primal_violation(cone, s_slice)
    let dv = cone_dual_violation(cone, z_slice)
    let mut blk_sz = 0.0
    for k in 0..<nv {
      let row = row_ptr + k
      if !(eliminated[row] && sol.z[row] == 0.0) {
        blk_sz += sol.s[row] * sol.z[row]
      }
    }
    total_sz += blk_sz
    if pv > max_p_viol {
      max_p_viol = pv
    }
    if dv > max_d_viol {
      max_d_viol = dv
    }
    cone_reports.push({
      cone_index: idx,
      cone,
      primal_violation: pv,
      dual_violation: dv,
      complementarity: blk_sz.abs(),
      primal_feasible: pv <= tol,
      dual_feasible: dv <= tol,
    })
    row_ptr += nv
  }

  // Handle infeasibility statuses via dual-check Farkas numerical verification:
  // (1) Unit-negative-margin normalization z_hat = z / (-b^T z) (or (x_hat, s_hat) / (-q^T x))
  //     blocks tiny-ray attacks when ||b|| = O(1).
  // (2) Ray-relative scale checks (d(z, K*) / ||z||_inf <= tol and
  //     ||A^T z||_inf / (||A||_max * ||z||_inf) <= tol) block data-scale attacks such as
  //     A=[0], b=[1e8], K=R+, z=-1e-8 and A=[1], b=[1e8], K={0}, z=-1e-8.
  // Note: finite-precision numerical verification (NUMERICALLY_VERIFIED), not an
  // unconditional exact-arithmetic formal proof.
  let mut a_max_abs = 0.0
  for v in a.nzval {
    let av = v.abs()
    if av > a_max_abs {
      a_max_abs = av
    }
  }
  let mut p_max_abs = 0.0
  for v in p_triu.nzval {
    let pv = v.abs()
    if pv > p_max_abs {
      p_max_abs = pv
    }
  }
  match sol.status {
    PrimalInfeasible | AlmostPrimalInfeasible => {
      // Certificate: z_hat = z / (-b^T z) satisfies b^T z_hat == -1, A^T z_hat == 0, z_hat in K*,
      // AND ray-relative residuals d(z, K*)/||z||_inf <= tol, ||A^T z||_inf/(||A||_max ||z||_inf) <= tol.
      let mut bz = 0.0
      for i in 0..<m {
        if !(eliminated[i] && sol.z[i] == 0.0) {
          bz += b[i] * sol.z[i]
        }
      }
      let delta = -bz
      let z_inf_raw = vec_norm_inf(sol.z[:])
      let can_norm = delta.is_finite() &&
        delta >= 1.0e-300 &&
        z_inf_raw.is_finite() &&
        z_inf_raw >= 1.0e-300 &&
        vec_all_finite(sol.z[:])
      if !can_norm {
        return {
          status: sol.status,
          primal_obj: @double.not_a_number,
          dual_obj: @double.not_a_number,
          primal_residual_inf: @double.not_a_number,
          dual_residual_inf: @double.infinity,
          primal_residual_rel: @double.not_a_number,
          dual_residual_rel: @double.infinity,
          componentwise_primal_err: @double.not_a_number,
          componentwise_dual_err: @double.infinity,
          worst_primal_row: -1,
          worst_dual_col: -1,
          complementarity_abs: 0.0,
          duality_gap_abs: @double.not_a_number,
          duality_gap_rel: @double.not_a_number,
          max_primal_cone_violation: 0.0,
          max_dual_cone_violation: @double.infinity,
          infeasibility_residual: @double.infinity,
          cone_reports,
          is_certified: false,
          is_strict_certified: false,
        }
      }
      let inv_delta = 1.0 / delta
      let z_hat = Array::makei(m, fn(i) { sol.z[i] * inv_delta })
      if !vec_all_finite(z_hat[:]) {
        return {
          status: sol.status,
          primal_obj: @double.not_a_number,
          dual_obj: @double.not_a_number,
          primal_residual_inf: @double.not_a_number,
          dual_residual_inf: @double.infinity,
          primal_residual_rel: @double.not_a_number,
          dual_residual_rel: @double.infinity,
          componentwise_primal_err: @double.not_a_number,
          componentwise_dual_err: @double.infinity,
          worst_primal_row: -1,
          worst_dual_col: -1,
          complementarity_abs: 0.0,
          duality_gap_abs: @double.not_a_number,
          duality_gap_rel: @double.not_a_number,
          max_primal_cone_violation: 0.0,
          max_dual_cone_violation: @double.infinity,
          infeasibility_residual: @double.infinity,
          cone_reports,
          is_certified: false,
          is_strict_certified: false,
        }
      }
      let atz_hat = Array::make(n, 0.0)
      a.gemv_t(atz_hat, z_hat[:], 1.0, 0.0)
      let infeas_res_hat = vec_norm_inf(atz_hat[:])
      let atz_raw = Array::make(n, 0.0)
      a.gemv_t(atz_raw, sol.z[:], 1.0, 0.0)
      let atz_raw_inf = vec_norm_inf(atz_raw[:])
      // Support-restricted active-row ray scale & column-wise relative cancellation
      // (defeats redundant-row multi-coordinate attacks like A=[[1],[0]], b=[1e8,0], z=[-1e-8,1])
      let row_has_a = Array::make(m, false)
      let col_abs_scale = Array::make(n, 0.0)
      let col_margin = Array::make(n, 0.0)
      let row_margin = Array::makei(m, fn(i) {
        if eliminated[i] && sol.z[i] == 0.0 {
          0.0
        } else {
          (b[i] * sol.z[i]).abs()
        }
      })
      for j in 0..<n {
        let mut cs = 0.0
        let mut cm = 0.0
        for p in a.colptr[j]..<a.colptr[j + 1] {
          let r = a.rowval[p]
          let av = a.nzval[p].abs()
          if av > 0.0 {
            row_has_a[r] = true
            cs += av * sol.z[r].abs()
            cm += row_margin[r]
          }
        }
        col_abs_scale[j] = cs
        col_margin[j] = cm
      }
      let mut z_active_inf = 0.0
      for i in 0..<m {
        if row_has_a[i] || b[i].abs() > 0.0 {
          let zi = sol.z[i].abs()
          if zi > z_active_inf {
            z_active_inf = zi
          }
        }
      }
      if z_active_inf == 0.0 {
        z_active_inf = z_inf_raw
      }
      let atz_ray_rel = if a_max_abs > 0.0 {
        atz_raw_inf / @cmp.maximum(1.0e-300, a_max_abs * z_active_inf)
      } else {
        0.0
      }
      let mut atz_colwise_rel = 0.0
      let mut worst_col = -1
      for j in 0..<n {
        let cj = col_abs_scale[j]
        if cj > 0.0 && col_margin[j] > tol * delta {
          let rj = atz_raw[j].abs() / cj
          if rj > atz_colwise_rel {
            atz_colwise_rel = rj
            worst_col = j
          }
        }
      }
      let mut max_d_viol_hat = 0.0
      let mut max_d_blk_rel = 0.0
      let mut any_cone_viol = false
      let mut margin_loss = 0.0
      let z_proj = Array::makei(m, fn(i) { sol.z[i] })
      let mut rptr = 0
      for cone in cones {
        let nv = cone.nvars()
        let dv_hat = cone_dual_violation(cone, z_hat[rptr:rptr + nv])
        if dv_hat > max_d_viol_hat {
          max_d_viol_hat = dv_hat
        }
        match cone {
          NonnegativeConeT(_) =>
            for i in rptr..<(rptr + nv) {
              if !eliminated[i] && sol.z[i] < 0.0 {
                any_cone_viol = true
                z_proj[i] = 0.0
                margin_loss += b[i].abs() * -sol.z[i]
              }
            }
          ZeroConeT(_) => ()
          _ => {
            let blk_inf = vec_norm_inf(sol.z[rptr:rptr + nv])
            let mut blk_margin = 0.0
            let mut b_sq = 0.0
            for i in rptr..<(rptr + nv) {
              blk_margin += row_margin[i]
              if !eliminated[i] {
                b_sq += b[i] * b[i]
              }
            }
            let dv_blk = cone_dual_violation(cone, sol.z[rptr:rptr + nv])
            if dv_blk > 0.0 {
              any_cone_viol = true
              project_cone_block_into(
                cone,
                sol.z[rptr:rptr + nv],
                z_proj,
                rptr,
                true,
              )
              if b_sq > 0.0 {
                let scale_f = match cone {
                  PSDTriangleConeT(d) => d.to_double().sqrt()
                  _ => 1.0
                }
                margin_loss += b_sq.sqrt() * scale_f * dv_blk
              }
            }
            if blk_inf > 0.0 &&
              (blk_margin > tol * delta || blk_inf > 1.0e-10 * z_inf_raw) {
              let br = dv_blk / blk_inf
              if br > max_d_blk_rel {
                max_d_blk_rel = br
              }
            }
          }
        }
        rptr += nv
      }
      let mut margin_loss_rel = margin_loss / delta
      // All-7-cone projected stationarity & margin-preservation check:
      // Projecting z -> z_proj in K* MUST preserve BOTH (-b^T z_proj) AND (A^T z_proj == 0)!
      let mut atz_proj_hat_inf = 0.0
      let mut atz_proj_colwise_rel = 0.0
      if any_cone_viol {
        let mut bz_proj = 0.0
        for i in 0..<m {
          if !(eliminated[i] && z_proj[i] == 0.0) {
            bz_proj += b[i] * z_proj[i]
          }
        }
        let delta_proj = -bz_proj
        let exact_mloss = if delta_proj < delta {
          (delta - delta_proj) / delta
        } else {
          0.0
        }
        if exact_mloss > margin_loss_rel {
          margin_loss_rel = exact_mloss
        }
        let atz_proj = Array::make(n, 0.0)
        a.gemv_t(atz_proj, z_proj[:], 1.0, 0.0)
        atz_proj_hat_inf = vec_norm_inf(atz_proj[:]) / delta
        for j in 0..<n {
          let mut cs = 0.0
          let mut cm = 0.0
          for p in a.colptr[j]..<a.colptr[j + 1] {
            let r = a.rowval[p]
            let av = a.nzval[p].abs()
            if av > 0.0 {
              cs += av * z_proj[r].abs()
              if !eliminated[r] {
                cm += (b[r] * z_proj[r]).abs()
              }
            }
          }
          if cs > 0.0 && (col_margin[j] > tol * delta || cm > tol * delta) {
            let rj = atz_proj[j].abs() / cs
            if rj > atz_proj_colwise_rel {
              atz_proj_colwise_rel = rj
              worst_col = j
            }
          }
        }
      }
      let cone_d_ray_rel = max_d_viol / @cmp.maximum(1.0e-300, z_inf_raw)
      let infeas_res = @cmp.maximum(
        @cmp.maximum(@cmp.maximum(infeas_res_hat, atz_ray_rel), atz_colwise_rel),
        @cmp.maximum(atz_proj_hat_inf, atz_proj_colwise_rel),
      )
      let worst_cone_d = @cmp.maximum(
        @cmp.maximum(max_d_viol_hat, cone_d_ray_rel),
        @cmp.maximum(max_d_blk_rel, margin_loss_rel),
      )
      let certified = infeas_res.is_finite() &&
        worst_cone_d.is_finite() &&
        infeas_res <= tol &&
        worst_cone_d <= tol
      return {
        status: sol.status,
        primal_obj: @double.not_a_number,
        dual_obj: @double.not_a_number,
        primal_residual_inf: @double.not_a_number,
        dual_residual_inf: infeas_res,
        primal_residual_rel: @double.not_a_number,
        dual_residual_rel: infeas_res,
        componentwise_primal_err: @double.not_a_number,
        componentwise_dual_err: atz_colwise_rel,
        worst_primal_row: -1,
        worst_dual_col: worst_col,
        complementarity_abs: 0.0,
        duality_gap_abs: @double.not_a_number,
        duality_gap_rel: @double.not_a_number,
        max_primal_cone_violation: 0.0,
        max_dual_cone_violation: worst_cone_d,
        infeasibility_residual: @cmp.maximum(infeas_res, worst_cone_d),
        cone_reports,
        is_certified: certified,
        is_strict_certified: certified,
      }
    }
    DualInfeasible | AlmostDualInfeasible => {
      // Certificate: (x_hat, s_hat) = (x, s) / (-q^T x) satisfies
      // q^T x_hat == -1, P x_hat == 0, A x_hat + s_hat == 0, s_hat in K,
      // AND ray-relative & row-wise cancellation checks.
      let qx = vec_dot(q, sol.x[:])
      let delta = -qx
      let x_inf_raw = vec_norm_inf(sol.x[:])
      let s_inf_raw = vec_norm_inf(sol.s[:])
      let can_norm = delta.is_finite() &&
        delta >= 1.0e-300 &&
        x_inf_raw.is_finite() &&
        x_inf_raw >= 1.0e-300 &&
        vec_all_finite(sol.x[:]) &&
        vec_all_finite(sol.s[:])
      if !can_norm {
        return {
          status: sol.status,
          primal_obj: @double.not_a_number,
          dual_obj: @double.not_a_number,
          primal_residual_inf: @double.infinity,
          dual_residual_inf: @double.infinity,
          primal_residual_rel: @double.infinity,
          dual_residual_rel: @double.infinity,
          componentwise_primal_err: @double.infinity,
          componentwise_dual_err: @double.infinity,
          worst_primal_row: -1,
          worst_dual_col: -1,
          complementarity_abs: 0.0,
          duality_gap_abs: @double.not_a_number,
          duality_gap_rel: @double.not_a_number,
          max_primal_cone_violation: @double.infinity,
          max_dual_cone_violation: 0.0,
          infeasibility_residual: @double.infinity,
          cone_reports,
          is_certified: false,
          is_strict_certified: false,
        }
      }
      let inv_delta = 1.0 / delta
      let x_hat = Array::makei(n, fn(i) { sol.x[i] * inv_delta })
      let s_hat = Array::makei(m, fn(i) { sol.s[i] * inv_delta })
      if !vec_all_finite(x_hat[:]) || !vec_all_finite(s_hat[:]) {
        return {
          status: sol.status,
          primal_obj: @double.not_a_number,
          dual_obj: @double.not_a_number,
          primal_residual_inf: @double.infinity,
          dual_residual_inf: @double.infinity,
          primal_residual_rel: @double.infinity,
          dual_residual_rel: @double.infinity,
          componentwise_primal_err: @double.infinity,
          componentwise_dual_err: @double.infinity,
          worst_primal_row: -1,
          worst_dual_col: -1,
          complementarity_abs: 0.0,
          duality_gap_abs: @double.not_a_number,
          duality_gap_rel: @double.not_a_number,
          max_primal_cone_violation: @double.infinity,
          max_dual_cone_violation: 0.0,
          infeasibility_residual: @double.infinity,
          cone_reports,
          is_certified: false,
          is_strict_certified: false,
        }
      }
      let px_hat = Array::make(n, 0.0)
      p_triu.symv(px_hat, x_hat[:], 1.0, 0.0)
      let ax_hat = Array::make(m, 0.0)
      a.gemv(ax_hat, x_hat[:], 1.0, 0.0)
      let mut ax_s_inf = 0.0
      for i in 0..<m {
        if !eliminated[i] {
          let r = (ax_hat[i] + s_hat[i]).abs()
          if r > ax_s_inf {
            ax_s_inf = r
          }
        }
      }
      let px_inf = vec_norm_inf(px_hat[:])
      // Ray-relative & row-wise cancellation checks on unnormalized (x, s)
      let px_raw = Array::make(n, 0.0)
      p_triu.symv(px_raw, sol.x[:], 1.0, 0.0)
      let px_ray_rel = if p_max_abs > 0.0 {
        vec_norm_inf(px_raw[:]) / @cmp.maximum(1.0e-300, p_max_abs * x_inf_raw)
      } else {
        0.0
      }
      let ax_raw = Array::make(m, 0.0)
      a.gemv(ax_raw, sol.x[:], 1.0, 0.0)
      let mut axs_raw_inf = 0.0
      for i in 0..<m {
        if !eliminated[i] {
          let r = (ax_raw[i] + sol.s[i]).abs()
          if r > axs_raw_inf {
            axs_raw_inf = r
          }
        }
      }
      let ax_scale = @cmp.maximum(a_max_abs * x_inf_raw, s_inf_raw)
      let axs_ray_rel = if ax_scale > 0.0 {
        axs_raw_inf / @cmp.maximum(1.0e-300, ax_scale)
      } else {
        0.0
      }
      let var_margin = Array::makei(n, fn(i) { (q[i] * sol.x[i]).abs() })
      let px_abs_scale = Array::make(n, 0.0)
      for col in 0..<n {
        let xc = sol.x[col].abs()
        for k in p_triu.colptr[col]..<p_triu.colptr[col + 1] {
          let r = p_triu.rowval[k]
          let pv = p_triu.nzval[k].abs()
          px_abs_scale[r] += pv * xc
          if r != col {
            px_abs_scale[col] += pv * sol.x[r].abs()
          }
        }
      }
      let mut px_rowwise_rel = 0.0
      for i in 0..<n {
        let ci = px_abs_scale[i]
        if ci > 0.0 && var_margin[i] > tol * delta {
          let ri = px_raw[i].abs() / ci
          if ri > px_rowwise_rel {
            px_rowwise_rel = ri
          }
        }
      }
      let axs_abs_scale = Array::makei(m, fn(i) { sol.s[i].abs() })
      let row_var_margin = Array::make(m, 0.0)
      for j in 0..<n {
        let xj = sol.x[j].abs()
        let vm = var_margin[j]
        for k in a.colptr[j]..<a.colptr[j + 1] {
          let r = a.rowval[k]
          let av = a.nzval[k].abs()
          if av > 0.0 {
            axs_abs_scale[r] += av * xj
            row_var_margin[r] += vm
          }
        }
      }
      let mut axs_rowwise_rel = 0.0
      let mut worst_row = -1
      for i in 0..<m {
        if !eliminated[i] {
          let ci = axs_abs_scale[i]
          if ci > 0.0 && row_var_margin[i] > tol * delta {
            let ri = (ax_raw[i] + sol.s[i]).abs() / ci
            if ri > axs_rowwise_rel {
              axs_rowwise_rel = ri
              worst_row = i
            }
          }
        }
      }
      let cone_p_ray_rel = if s_inf_raw > 0.0 {
        max_p_viol / @cmp.maximum(1.0e-300, s_inf_raw)
      } else {
        max_p_viol
      }
      let infeas_res = @cmp.maximum(
        @cmp.maximum(
          @cmp.maximum(px_inf, ax_s_inf),
          @cmp.maximum(px_ray_rel, axs_ray_rel),
        ),
        @cmp.maximum(px_rowwise_rel, axs_rowwise_rel),
      )
      let mut max_p_viol_hat = 0.0
      let mut max_p_blk_rel = 0.0
      let mut any_cone_viol_p = false
      let s_proj = Array::makei(m, fn(i) { sol.s[i] })
      let mut rptr = 0
      for cone in cones {
        let nv = cone.nvars()
        let pv_hat = cone_primal_violation(cone, s_hat[rptr:rptr + nv])
        if pv_hat > max_p_viol_hat {
          max_p_viol_hat = pv_hat
        }
        match cone {
          NonnegativeConeT(_) =>
            for i in rptr..<(rptr + nv) {
              if !eliminated[i] && sol.s[i] < 0.0 {
                any_cone_viol_p = true
                s_proj[i] = 0.0
              }
            }
          _ => {
            let blk_inf = vec_norm_inf(sol.s[rptr:rptr + nv])
            let mut blk_margin = 0.0
            for i in rptr..<(rptr + nv) {
              blk_margin += row_var_margin[i]
            }
            let pv_blk = cone_primal_violation(cone, sol.s[rptr:rptr + nv])
            if pv_blk > 0.0 {
              any_cone_viol_p = true
              project_cone_block_into(
                cone,
                sol.s[rptr:rptr + nv],
                s_proj,
                rptr,
                false,
              )
            }
            if blk_inf > 0.0 &&
              (
                blk_margin > tol * delta ||
                blk_inf > 1.0e-10 * @cmp.maximum(1.0e-300, s_inf_raw)
              ) {
              let br = pv_blk / blk_inf
              if br > max_p_blk_rel {
                max_p_blk_rel = br
              }
            }
          }
        }
        rptr += nv
      }
      // All-7-cone projected primal-ray feasibility check: A x + s_proj == 0 (split-cone invariant)
      let mut axs_proj_hat_inf = 0.0
      let mut axs_proj_rowwise_rel = 0.0
      if any_cone_viol_p {
        for i in 0..<m {
          if !eliminated[i] {
            let sp = s_proj[i]
            let rp = (ax_raw[i] + sp).abs()
            let rph = rp / delta
            if rph > axs_proj_hat_inf {
              axs_proj_hat_inf = rph
            }
            let ci = axs_abs_scale[i] - sol.s[i].abs() + sp.abs()
            if ci > 0.0 && row_var_margin[i] > tol * delta {
              let ri = rp / ci
              if ri > axs_proj_rowwise_rel {
                axs_proj_rowwise_rel = ri
                worst_row = i
              }
            }
          }
        }
      }
      let infeas_res = @cmp.maximum(
        infeas_res,
        @cmp.maximum(axs_proj_hat_inf, axs_proj_rowwise_rel),
      )
      let worst_cone_p = @cmp.maximum(
        @cmp.maximum(max_p_viol_hat, cone_p_ray_rel),
        max_p_blk_rel,
      )
      let certified = infeas_res.is_finite() &&
        worst_cone_p.is_finite() &&
        infeas_res <= tol &&
        worst_cone_p <= tol
      return {
        status: sol.status,
        primal_obj: @double.not_a_number,
        dual_obj: @double.not_a_number,
        primal_residual_inf: @cmp.maximum(
          @cmp.maximum(ax_s_inf, axs_ray_rel),
          axs_rowwise_rel,
        ),
        dual_residual_inf: @cmp.maximum(
          @cmp.maximum(px_inf, px_ray_rel),
          px_rowwise_rel,
        ),
        primal_residual_rel: infeas_res,
        dual_residual_rel: infeas_res,
        componentwise_primal_err: axs_rowwise_rel,
        componentwise_dual_err: px_rowwise_rel,
        worst_primal_row: worst_row,
        worst_dual_col: -1,
        complementarity_abs: 0.0,
        duality_gap_abs: @double.not_a_number,
        duality_gap_rel: @double.not_a_number,
        max_primal_cone_violation: worst_cone_p,
        max_dual_cone_violation: 0.0,
        infeasibility_residual: @cmp.maximum(infeas_res, worst_cone_p),
        cone_reports,
        is_certified: certified,
        is_strict_certified: certified,
      }
    }
    _ => ()
  }

  // Standard primal-dual KKT optimality verification
  let ax = Array::make(m, 0.0)
  a.gemv(ax, sol.x[:], 1.0, 0.0)
  let mut r_prim_inf = 0.0
  let mut norm_b = 0.0
  let mut norm_ax = 0.0
  let mut norm_s = 0.0
  let mut bz = 0.0
  for i in 0..<m {
    if eliminated[i] && sol.z[i] == 0.0 && sol.s[i] >= 0.0 {
      continue
    }
    let ri = (ax[i] + sol.s[i] - b[i]).abs()
    if ri > r_prim_inf {
      r_prim_inf = ri
    }
    let bi = b[i].abs()
    if bi > norm_b {
      norm_b = bi
    }
    let axi = ax[i].abs()
    if axi > norm_ax {
      norm_ax = axi
    }
    let si = sol.s[i].abs()
    if si > norm_s {
      norm_s = si
    }
    bz += b[i] * sol.z[i]
  }
  let prim_scale = @cmp.maximum(
    1.0,
    @cmp.maximum(norm_b, @cmp.maximum(norm_ax, norm_s)),
  )
  let r_prim_rel = r_prim_inf / prim_scale

  let px = Array::make(n, 0.0)
  p_triu.symv(px, sol.x[:], 1.0, 0.0)
  let atz = Array::make(n, 0.0)
  a.gemv_t(atz, sol.z[:], 1.0, 0.0)
  let mut r_dual_inf = 0.0
  let mut norm_q = 0.0
  let mut norm_px = 0.0
  let mut norm_atz = 0.0
  for i in 0..<n {
    let ri = (px[i] + q[i] + atz[i]).abs()
    if ri > r_dual_inf {
      r_dual_inf = ri
    }
    let qi = q[i].abs()
    if qi > norm_q {
      norm_q = qi
    }
    let pxi = px[i].abs()
    if pxi > norm_px {
      norm_px = pxi
    }
    let atzi = atz[i].abs()
    if atzi > norm_atz {
      norm_atz = atzi
    }
  }
  let dual_scale = @cmp.maximum(
    1.0,
    @cmp.maximum(norm_q, @cmp.maximum(norm_px, norm_atz)),
  )
  let r_dual_rel = r_dual_inf / dual_scale

  let quad = 0.5 * p_triu.quad_form(Triu, sol.x[:], sol.x[:])
  let qx = vec_dot(q, sol.x[:])
  let primal_obj = quad + qx
  let dual_obj = -quad - bz
  let gap_abs = (primal_obj - dual_obj).abs()
  let gap_scale = @cmp.maximum(
    1.0,
    @cmp.maximum(primal_obj.abs(), dual_obj.abs()),
  )
  let gap_rel = gap_abs / gap_scale
  let comp_abs = total_sz.abs()
  let comp_scale = @cmp.maximum(
    gap_scale,
    @cmp.maximum(norm_s, vec_norm_inf(sol.z[:])),
  )
  // Componentwise backward error (catches cross-coordinate scale masking)
  let abs_ax = Array::make(m, 0.0)
  for j in 0..<n {
    let xj = sol.x[j].abs()
    for k in a.colptr[j]..<a.colptr[j + 1] {
      abs_ax[a.rowval[k]] += a.nzval[k].abs() * xj
    }
  }
  let mut eta_p = 0.0
  let mut worst_p_row = -1
  for i in 0..<m {
    if eliminated[i] && sol.z[i] == 0.0 && sol.s[i] >= 0.0 {
      continue
    }
    let ri = (ax[i] + sol.s[i] - b[i]).abs()
    let di = @cmp.maximum(1.0, abs_ax[i] + sol.s[i].abs() + b[i].abs())
    let ei = ri / di
    if ei > eta_p || worst_p_row < 0 {
      eta_p = ei
      worst_p_row = i
    }
  }
  let abs_px = Array::make(n, 0.0)
  for col in 0..<n {
    let xc = sol.x[col].abs()
    for k in p_triu.colptr[col]..<p_triu.colptr[col + 1] {
      let r = p_triu.rowval[k]
      let pv = p_triu.nzval[k].abs()
      abs_px[r] += pv * xc
      if r != col {
        abs_px[col] += pv * sol.x[r].abs()
      }
    }
  }
  let abs_atz = Array::make(n, 0.0)
  for j in 0..<n {
    let mut sabs = 0.0
    for k in a.colptr[j]..<a.colptr[j + 1] {
      sabs += a.nzval[k].abs() * sol.z[a.rowval[k]].abs()
    }
    abs_atz[j] = sabs
  }
  let mut eta_d = 0.0
  let mut worst_d_col = -1
  for j in 0..<n {
    let rj = (px[j] + q[j] + atz[j]).abs()
    let dj = @cmp.maximum(1.0, abs_px[j] + q[j].abs() + abs_atz[j])
    let ej = rj / dj
    if ej > eta_d || worst_d_col < 0 {
      eta_d = ej
      worst_d_col = j
    }
  }

  let status_ok = sol.status == Solved || sol.status == AlmostSolved
  let is_certified = status_ok &&
    vec_all_finite(sol.x[:]) &&
    primal_obj.is_finite() &&
    dual_obj.is_finite() &&
    r_prim_rel <= tol &&
    r_dual_rel <= tol &&
    gap_rel <= tol &&
    comp_abs / comp_scale <= tol &&
    max_p_viol <= tol &&
    max_d_viol <= tol
  let is_strict_certified = is_certified &&
    sol.status == Solved &&
    eta_p.is_finite() &&
    eta_d.is_finite() &&
    eta_p <= tol &&
    eta_d <= tol

  {
    status: sol.status,
    primal_obj,
    dual_obj,
    primal_residual_inf: r_prim_inf,
    dual_residual_inf: r_dual_inf,
    primal_residual_rel: r_prim_rel,
    dual_residual_rel: r_dual_rel,
    componentwise_primal_err: eta_p,
    componentwise_dual_err: eta_d,
    worst_primal_row: worst_p_row,
    worst_dual_col: worst_d_col,
    complementarity_abs: comp_abs,
    duality_gap_abs: gap_abs,
    duality_gap_rel: gap_rel,
    max_primal_cone_violation: max_p_viol,
    max_dual_cone_violation: max_d_viol,
    infeasibility_residual: 0.0,
    cone_reports,
    is_certified,
    is_strict_certified,
  }
}
