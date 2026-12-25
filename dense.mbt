///|
/// Pure-MoonBit dense linear algebra for 3D nonsymmetric cones and general n x n
/// PSD (semidefinite) cones: Cholesky, Cyclic Jacobi Symmetric Eigensolver,
/// One-Sided Jacobi SVD, matrix products, svec/mat packing, and symmetric Kronecker product.

///|
priv struct DenseSym3 {
  data : Array[Double] // length 6: [a00, a01, a11, a02, a12, a22]
}

///|
fn DenseSym3::zeros() -> DenseSym3 {
  { data: Array::make(6, 0.0), }
}

///|
fn DenseSym3::scaled_from(
  self : DenseSym3,
  s : Double,
  src : DenseSym3,
) -> Unit {
  for i in 0..<6 {
    self.data[i] = s * src.data[i]
  }
}

///|
fn DenseSym3::mul(
  self : DenseSym3,
  y : MutSlice[Double],
  x : MutSlice[Double],
) -> Unit {
  let d = self.data
  let a00 = d[0]
  let a01 = d[1]
  let a11 = d[2]
  let a02 = d[3]
  let a12 = d[4]
  let a22 = d[5]
  let xd = x.data
  let xo = x.off
  let yd = y.data
  let yo = y.off
  let x0 = xd[xo]
  let x1 = xd[xo + 1]
  let x2 = xd[xo + 2]
  yd[yo] = a00 * x0 + a01 * x1 + a02 * x2
  yd[yo + 1] = a01 * x0 + a11 * x1 + a12 * x2
  yd[yo + 2] = a02 * x0 + a12 * x1 + a22 * x2
}

///|
/// Column-major dense matrix.
priv struct DenseMat {
  nrows : Int32
  ncols : Int32
  data : Array[Double]
}

///|
fn DenseMat::zeros(nrows : Int32, ncols : Int32) -> DenseMat {
  { nrows, ncols, data: Array::make(nrows * ncols, 0.0), }
}

///|
fn DenseMat::get(self : DenseMat, r : Int32, c : Int32) -> Double {
  self.data[c * self.nrows + r]
}

///|
fn DenseMat::set(self : DenseMat, r : Int32, c : Int32, v : Double) -> Unit {
  self.data[c * self.nrows + r] = v
}

///|
fn DenseMat::fill(self : DenseMat, v : Double) -> Unit {
  for i in 0..<self.data.length() {
    self.data[i] = v
  }
}

///|
fn DenseMat::set_identity(self : DenseMat) -> Unit {
  self.fill(0.0)
  let n = if self.nrows < self.ncols { self.nrows } else { self.ncols }
  for i in 0..<n {
    self.set(i, i, 1.0)
  }
}

///|
/// Y = alpha * op(A) * op(B) + beta * Y
fn DenseMat::mul(
  self : DenseMat,
  ta : Bool,
  a : DenseMat,
  tb : Bool,
  b : DenseMat,
  alpha : Double,
  beta : Double,
) -> Unit {
  let m = self.nrows
  let n = self.ncols
  let k = if ta { a.nrows } else { a.ncols }
  let ydata = self.data
  let adata = a.data
  let bdata = b.data
  let anrows = a.nrows
  let bnrows = b.nrows
  if beta == 0.0 {
    for i in 0..<ydata.length() {
      ydata[i] = 0.0
    }
  } else if beta != 1.0 {
    for i in 0..<ydata.length() {
      ydata[i] *= beta
    }
  }
  if !ta && !tb {
    for c in 0..<n {
      let ycol = c * m
      let bcol = c * bnrows
      for p in 0..<k {
        let ab = alpha * bdata[bcol + p]
        if ab != 0.0 {
          let acol = p * anrows
          for r in 0..<m {
            ydata[ycol + r] += adata[acol + r] * ab
          }
        }
      }
    }
  } else if !ta && tb {
    for c in 0..<n {
      let ycol = c * m
      for p in 0..<k {
        let ab = alpha * bdata[p * bnrows + c]
        if ab != 0.0 {
          let acol = p * anrows
          for r in 0..<m {
            ydata[ycol + r] += adata[acol + r] * ab
          }
        }
      }
    }
  } else if ta && !tb {
    for c in 0..<n {
      let ycol = c * m
      let bcol = c * bnrows
      for r in 0..<m {
        let acol = r * anrows
        let mut sum = 0.0
        for p in 0..<k {
          sum += adata[acol + p] * bdata[bcol + p]
        }
        ydata[ycol + r] += alpha * sum
      }
    }
  } else {
    for c in 0..<n {
      let ycol = c * m
      for r in 0..<m {
        let acol = r * anrows
        let mut sum = 0.0
        for p in 0..<k {
          sum += adata[acol + p] * bdata[p * bnrows + c]
        }
        ydata[ycol + r] += alpha * sum
      }
    }
  }
}

///|
fn DenseMat::rscale(self : DenseMat, d : ArrayView[Double]) -> Unit {
  for c in 0..<self.ncols {
    let dc = d[c]
    for r in 0..<self.nrows {
      let idx = c * self.nrows + r
      self.data[idx] *= dc
    }
  }
}

///|
fn DenseMat::lscale(self : DenseMat, d : ArrayView[Double]) -> Unit {
  for c in 0..<self.ncols {
    for r in 0..<self.nrows {
      let idx = c * self.nrows + r
      self.data[idx] *= d[r]
    }
  }
}

///|
fn DenseMat::lrscale(
  self : DenseMat,
  l : ArrayView[Double],
  r : ArrayView[Double],
) -> Unit {
  for c in 0..<self.ncols {
    let rc = r[c]
    for row in 0..<self.nrows {
      let idx = c * self.nrows + row
      self.data[idx] *= l[row] * rc
    }
  }
}

///|
/// Upper triangle of self = alpha * A * A^T + beta * self
fn DenseMat::syrk_triu(
  self : DenseMat,
  a : DenseMat,
  alpha : Double,
  beta : Double,
) -> Unit {
  let n = self.nrows
  let k = a.ncols
  let adata = a.data
  let anrows = a.nrows
  let ydata = self.data
  if beta == 0.0 {
    for c in 0..<n {
      let ycol = c * n
      for r in 0..<=c {
        ydata[ycol + r] = 0.0
      }
    }
  } else if beta != 1.0 {
    for c in 0..<n {
      let ycol = c * n
      for r in 0..<=c {
        ydata[ycol + r] *= beta
      }
    }
  }
  for p in 0..<k {
    let pcol = p * anrows
    for c in 0..<n {
      let ac = alpha * adata[pcol + c]
      if ac != 0.0 {
        let ycol = c * n
        for r in 0..<=c {
          ydata[ycol + r] += adata[pcol + r] * ac
        }
      }
    }
  }
}

///|
/// Upper triangle of self = alpha * (A*B^T + B*A^T) + beta * self
fn DenseMat::syr2k_triu(
  self : DenseMat,
  a : DenseMat,
  b : DenseMat,
  alpha : Double,
  beta : Double,
) -> Unit {
  let n = self.nrows
  let k = a.ncols
  let adata = a.data
  let bdata = b.data
  let anrows = a.nrows
  let bnrows = b.nrows
  let ydata = self.data
  if beta == 0.0 {
    for c in 0..<n {
      let ycol = c * n
      for r in 0..<=c {
        ydata[ycol + r] = 0.0
      }
    }
  } else if beta != 1.0 {
    for c in 0..<n {
      let ycol = c * n
      for r in 0..<=c {
        ydata[ycol + r] *= beta
      }
    }
  }
  for p in 0..<k {
    let apcol = p * anrows
    let bpcol = p * bnrows
    for c in 0..<n {
      let bc = alpha * bdata[bpcol + c]
      let ac = alpha * adata[apcol + c]
      let ycol = c * n
      for r in 0..<=c {
        ydata[ycol + r] += adata[apcol + r] * bc + bdata[bpcol + r] * ac
      }
    }
  }
}

///|
fn DenseMat::pack_triu(self : DenseMat, out : MutSlice[Double]) -> Unit {
  let n = self.nrows
  let mdata = self.data
  let odata = out.data
  let mut idx = out.off
  for c in 0..<n {
    let col = c * n
    for r in 0..<=c {
      odata[idx] = mdata[col + r]
      idx += 1
    }
  }
}

///|
fn svec_to_mat(m : DenseMat, x : MutSlice[Double]) -> Unit {
  let n = m.ncols
  let mdata = m.data
  let xdata = x.data
  let mut idx = x.off
  for col in 0..<n {
    let ccol = col * n
    for row in 0..<col {
      let v = xdata[idx] * FRAC_1_SQRT_2
      mdata[ccol + row] = v
      mdata[row * n + col] = v
      idx += 1
    }
    mdata[ccol + col] = xdata[idx]
    idx += 1
  }
}

///|
fn mat_to_svec(x : MutSlice[Double], m : DenseMat, triu_only : Bool) -> Unit {
  let n = m.ncols
  let mdata = m.data
  let xdata = x.data
  let mut idx = x.off
  if triu_only {
    for col in 0..<n {
      let ccol = col * n
      for row in 0..<col {
        xdata[idx] = mdata[ccol + row] * SQRT_2
        idx += 1
      }
      xdata[idx] = mdata[ccol + col]
      idx += 1
    }
  } else {
    for col in 0..<n {
      let ccol = col * n
      for row in 0..<col {
        xdata[idx] = (mdata[ccol + row] + mdata[row * n + col]) * FRAC_1_SQRT_2
        idx += 1
      }
      xdata[idx] = mdata[ccol + col]
      idx += 1
    }
  }
}

///|
/// Lower-triangular Cholesky factorization of symmetric matrix A = L * L^T.
priv struct DenseCholesky {
  n : Int32
  l : DenseMat
}

///|
fn DenseCholesky::new(n : Int32) -> DenseCholesky {
  { n, l: DenseMat::zeros(n, n), }
}

///|
fn DenseCholesky::factor(self : DenseCholesky, a : DenseMat) -> Bool {
  let n = self.n
  let ldata = self.l.data
  let adata = a.data
  for j in 0..<n {
    let jcol = j * n
    for i in 0..<j {
      ldata[jcol + i] = 0.0
    }
    let mut sum = 0.0
    for k in 0..<j {
      let ljk = ldata[k * n + j]
      sum += ljk * ljk
    }
    let diag = adata[jcol + j] - sum
    if diag <= 0.0 || !diag.is_finite() {
      return false
    }
    let ljj = diag.sqrt()
    ldata[jcol + j] = ljj
    for i in (j + 1)..<n {
      ldata[jcol + i] = adata[jcol + i]
    }
    for k in 0..<j {
      let kcol = k * n
      let ljk = ldata[kcol + j]
      if ljk != 0.0 {
        for i in (j + 1)..<n {
          ldata[jcol + i] -= ldata[kcol + i] * ljk
        }
      }
    }
    let inv_ljj = 1.0 / ljj
    for i in (j + 1)..<n {
      ldata[jcol + i] *= inv_ljj
    }
  }
  true
}

///|
fn DenseCholesky::logdet(self : DenseCholesky) -> Double {
  let ldata = self.l.data
  let n = self.n
  let mut ld = 0.0
  for i in 0..<n {
    ld += @math.ln(ldata[i * n + i])
  }
  ld + ld
}

///|
/// Solve (L * L^T) * X = B in-place on column-major B (n x nrhs).
fn DenseCholesky::solve_mat(self : DenseCholesky, b : DenseMat) -> Unit {
  let n = self.n
  let nrhs = b.ncols
  let ldata = self.l.data
  let bdata = b.data
  for col in 0..<nrhs {
    let bcol = col * n
    // Forward substitution: L * y = b
    for i in 0..<n {
      let mut sum = bdata[bcol + i]
      for k in 0..<i {
        sum -= ldata[k * n + i] * bdata[bcol + k]
      }
      bdata[bcol + i] = sum / ldata[i * n + i]
    }
    // Backward substitution: L^T * x = y
    let mut i = n - 1
    while i >= 0 {
      let mut sum = bdata[bcol + i]
      let icol = i * n
      for k in (i + 1)..<n {
        sum -= ldata[icol + k] * bdata[bcol + k]
      }
      bdata[bcol + i] = sum / ldata[icol + i]
      i -= 1
    }
  }
}

///|
/// Cyclic Jacobi eigenvalue solver for real symmetric n x n matrices.
/// Writes sorted ascending eigenvalues into `lambda`.
priv struct DenseEig {
  n : Int32
  lambda : Array[Double]
  work : DenseMat
}

///|
fn DenseEig::new(n : Int32) -> DenseEig {
  { n, lambda: Array::make(n, 0.0), work: DenseMat::zeros(n, n), }
}

///|
fn DenseEig::eigvals(self : DenseEig, a : DenseMat) -> Unit {
  let n = self.n
  if n == 0 {
    return
  }
  let adata = a.data
  if n == 1 {
    self.lambda[0] = adata[0]
    return
  }
  let w = self.work.data
  // Copy symmetric matrix upper triangle into work (only upper triangle i <= j is read/written)
  for j in 0..<n {
    let jcol = j * n
    w[jcol + j] = adata[jcol + j]
    for i in 0..<j {
      w[jcol + i] = 0.5 * (adata[jcol + i] + adata[i * n + j])
    }
  }
  let inv_n2 = 0.2 / (n * n).to_double()
  let max_sweeps = 60
  for sweep in 0..<max_sweeps {
    let mut off = 0.0
    let mut diag_sq = 0.0
    for q in 0..<n {
      let qcol = q * n
      let dq = w[qcol + q]
      diag_sq += dq * dq
      for p in 0..<q {
        let apq = w[qcol + p]
        off += apq * apq
      }
    }
    let frob = (diag_sq + 2.0 * off).sqrt()
    if off.sqrt() <= 1.0e-15 * (1.0 + frob) {
      break
    }
    let thresh = if sweep < 4 { off * inv_n2 } else { 0.0 }
    for p in 0..<(n - 1) {
      let pcol = p * n
      for q in (p + 1)..<n {
        let qcol = q * n
        let apq = w[qcol + p]
        let abs_apq = apq.abs()
        let g = 100.0 * abs_apq
        let app = w[pcol + p]
        let aqq = w[qcol + q]
        if sweep > 4 && app.abs() + g == app.abs() && aqq.abs() + g == aqq.abs() {
          w[qcol + p] = 0.0
        } else if abs_apq > thresh {
          let h = aqq - app
          let t = if h.abs() + g == h.abs() {
            apq / h
          } else {
            let theta = 0.5 * h / apq
            let t0 = 1.0 / (theta.abs() + (1.0 + theta * theta).sqrt())
            if theta < 0.0 {
              -t0
            } else {
              t0
            }
          }
          let c = 1.0 / (1.0 + t * t).sqrt()
          let s = t * c
          let tau = s / (1.0 + c)
          let h_delta = t * apq
          w[pcol + p] = app - h_delta
          w[qcol + q] = aqq + h_delta
          w[qcol + p] = 0.0
          // Upper-triangle only updates (cuts Jacobi memory writes in half!)
          for r in 0..<p {
            let grp = w[pcol + r]
            let grq = w[qcol + r]
            w[pcol + r] = grp - s * (grq + grp * tau)
            w[qcol + r] = grq + s * (grp - grq * tau)
          }
          for r in (p + 1)..<q {
            let rcol = r * n
            let gpr = w[rcol + p]
            let grq = w[qcol + r]
            w[rcol + p] = gpr - s * (grq + gpr * tau)
            w[qcol + r] = grq + s * (gpr - grq * tau)
          }
          for r in (q + 1)..<n {
            let rcol = r * n
            let gpr = w[rcol + p]
            let gqr = w[rcol + q]
            w[rcol + p] = gpr - s * (gqr + gpr * tau)
            w[rcol + q] = gqr + s * (gpr - gqr * tau)
          }
        }
      }
    }
  }
  for i in 0..<n {
    self.lambda[i] = w[i * n + i]
  }
  self.lambda.sort()
}

///|
/// One-sided Jacobi SVD for n x n matrix A = U * diag(s) * Vt.
priv struct DenseSVD {
  n : Int32
  s : Array[Double]
  u : DenseMat
  vt : DenseMat
  v : DenseMat
  col_norms : Array[Double]
  order : Array[Int32]
  u_work : DenseMat
  v_work : DenseMat
  gs_cand : Array[Double]
}

///|
fn DenseSVD::new(n : Int32) -> DenseSVD {
  {
    n,
    s: Array::make(n, 0.0),
    u: DenseMat::zeros(n, n),
    vt: DenseMat::zeros(n, n),
    v: DenseMat::zeros(n, n),
    col_norms: Array::make(n, 0.0),
    order: Array::makei(n, fn(i) { i }),
    u_work: DenseMat::zeros(n, n),
    v_work: DenseMat::zeros(n, n),
    gs_cand: Array::make(n, 0.0),
  }
}

///|
fn DenseSVD::factor(self : DenseSVD, a : DenseMat) -> Unit {
  let n = self.n
  if n == 0 {
    return
  }
  let udata = self.u.data
  let vdata = self.v.data
  let adata = a.data
  let n2 = n * n
  for i in 0..<n2 {
    udata[i] = adata[i]
  }
  self.v.set_identity()
  if n == 1 {
    let v0 = udata[0]
    if v0 < 0.0 {
      self.s[0] = -v0
      udata[0] = -1.0
    } else {
      self.s[0] = v0
      udata[0] = 1.0
    }
    self.vt.data[0] = 1.0
    return
  }
  let col_norms = self.col_norms
  // Precompute exact column squared norms (reused across all pairs; refreshed on rotation)
  for j in 0..<n {
    let jcol = j * n
    let mut sq = 0.0
    for r in 0..<n {
      let val = udata[jcol + r]
      sq += val * val
    }
    col_norms[j] = sq
  }
  let max_sweeps = 60
  for _ in 0..<max_sweeps {
    let mut converged = true
    for p in 0..<(n - 1) {
      let pcol = p * n
      let mut app = col_norms[p]
      if app == 0.0 {
        continue
      }
      for q in (p + 1)..<n {
        let aqq = col_norms[q]
        if aqq == 0.0 {
          continue
        }
        let qcol = q * n
        let mut apq = 0.0
        for r in 0..<n {
          apq += udata[pcol + r] * udata[qcol + r]
        }
        let scale = (app * aqq).sqrt()
        if scale > 0.0 && apq.abs() > 1.0e-15 * scale {
          converged = false
          let tau = (aqq - app) / (2.0 * apq)
          let t = if tau >= 0.0 {
            1.0 / (tau + (1.0 + tau * tau).sqrt())
          } else {
            -1.0 / (-tau + (1.0 + tau * tau).sqrt())
          }
          let c = 1.0 / (1.0 + t * t).sqrt()
          let s = t * c
          let mut new_app = 0.0
          let mut new_aqq = 0.0
          for r in 0..<n {
            let pi = pcol + r
            let qi = qcol + r
            let up = udata[pi]
            let uq = udata[qi]
            let nup = c * up - s * uq
            let nuq = s * up + c * uq
            udata[pi] = nup
            udata[qi] = nuq
            new_app += nup * nup
            new_aqq += nuq * nuq
          }
          app = new_app
          col_norms[p] = new_app
          col_norms[q] = new_aqq
          for r in 0..<n {
            let pi = pcol + r
            let qi = qcol + r
            let vp = vdata[pi]
            let vq = vdata[qi]
            vdata[pi] = c * vp - s * vq
            vdata[qi] = s * vp + c * vq
          }
        }
      }
    }
    if converged {
      break
    }
  }
  let order = self.order
  for j in 0..<n {
    col_norms[j] = col_norms[j].sqrt()
    order[j] = j
  }
  // Sort singular values descending (insertion sort avoids closure overhead for small n)
  for i in 1..<n {
    let key = order[i]
    let key_norm = col_norms[key]
    let mut j = i - 1
    while j >= 0 && col_norms[order[j]] < key_norm {
      order[j + 1] = order[j]
      j -= 1
    }
    order[j + 1] = key
  }
  let uw = self.u_work.data
  let vw = self.v_work.data
  let vtdata = self.vt.data
  for new_j in 0..<n {
    let old_j = order[new_j]
    let sj = col_norms[old_j]
    self.s[new_j] = sj
    let old_col = old_j * n
    let new_col = new_j * n
    for r in 0..<n {
      vw[new_col + r] = vdata[old_col + r]
    }
    if sj > 1.0e-15 {
      let inv_sj = 1.0 / sj
      for r in 0..<n {
        uw[new_col + r] = udata[old_col + r] * inv_sj
      }
    } else {
      for r in 0..<n {
        uw[new_col + r] = 0.0
      }
    }
  }
  // Complete orthonormal basis for any near-zero singular columns
  let cand = self.gs_cand
  for j in 0..<n {
    if self.s[j] <= 1.0e-15 {
      let mut best_k = 0
      let mut best_norm = -1.0
      for k in 0..<n {
        for r in 0..<n {
          cand[r] = if r == k { 1.0 } else { 0.0 }
        }
        for prev in 0..<j {
          let prev_col = prev * n
          let mut dot = 0.0
          for r in 0..<n {
            dot += cand[r] * uw[prev_col + r]
          }
          for r in 0..<n {
            cand[r] -= dot * uw[prev_col + r]
          }
        }
        let nm = vec_norm(cand[:])
        if nm > best_norm {
          best_norm = nm
          best_k = k
        }
      }
      for r in 0..<n {
        cand[r] = if r == best_k { 1.0 } else { 0.0 }
      }
      for prev in 0..<j {
        let prev_col = prev * n
        let mut dot = 0.0
        for r in 0..<n {
          dot += cand[r] * uw[prev_col + r]
        }
        for r in 0..<n {
          cand[r] -= dot * uw[prev_col + r]
        }
      }
      let nm = vec_norm(cand[:])
      let inv = if nm > 0.0 { 1.0 / nm } else { 1.0 }
      let jcol = j * n
      for r in 0..<n {
        uw[jcol + r] = cand[r] * inv
      }
    }
  }
  for i in 0..<n2 {
    udata[i] = uw[i]
  }
  // Vt = V^T
  for c in 0..<n {
    let ccol = c * n
    for r in 0..<n {
      vtdata[r * n + c] = vw[ccol + r]
    }
  }
}

///|
/// Minimum-norm pseudoinverse solve A^+ * B in-place on column-major B (n x nrhs)
/// using a previously computed SVD A = U * diag(s) * V^T.
fn DenseSVD::solve_pinv_mat(self : DenseSVD, b : DenseMat) -> Unit {
  let n = self.n
  let nrhs = b.ncols
  if n == 0 || nrhs == 0 {
    return
  }
  let s = self.s
  let udata = self.u.data
  let vtdata = self.vt.data
  let bdata = b.data
  let mut smax = 0.0
  for i in 0..<n {
    if s[i] > smax {
      smax = s[i]
    }
  }
  let tol = n.to_double() * EPSILON * smax
  let tmp = Array::make(n, 0.0)
  for col in 0..<nrhs {
    let bcol = col * n
    for j in 0..<n {
      if s[j] > tol {
        let ucol = j * n
        let mut dot = 0.0
        for r in 0..<n {
          dot += udata[ucol + r] * bdata[bcol + r]
        }
        tmp[j] = dot / s[j]
      } else {
        tmp[j] = 0.0
      }
    }
    for r in 0..<n {
      let mut sum = 0.0
      let rcol = r * n
      for j in 0..<n {
        // V[r, j] = Vt[j, r] = vtdata[r * n + j]
        sum += vtdata[rcol + j] * tmp[j]
      }
      bdata[bcol + r] = sum
    }
  }
}

///|
/// Compute upper triangle of symmetric Kronecker product triu(A ⊗_s A)
/// where A is symmetric (using its upper triangle).
fn skron_triu(out : DenseMat, a : DenseMat) -> Unit {
  let n = a.nrows
  let adata = a.data
  // Mirror upper triangle into lower triangle once in O(n^2) so the O(n^4) inner loop is branchless
  for col in 1..<n {
    let ccol = col * n
    for row in 0..<col {
      adata[row * n + col] = adata[ccol + row]
    }
  }
  let outdata = out.data
  let out_nrows = out.nrows
  let mut col = 0
  for l in 0..<n {
    let lcol = l * n
    for k in 0..<=l {
      let kcol = k * n
      let out_col = col * out_nrows
      let mut row = 0
      if k == l {
        // j < l: every (i <= j) has row < col (zero branches!)
        for j in 0..<l {
          let ajl = adata[lcol + j]
          let s2_ajl = SQRT_2 * ajl
          for i in 0..<j {
            outdata[out_col + row] = s2_ajl * adata[lcol + i]
            row += 1
          }
          outdata[out_col + row] = ajl * ajl
          row += 1
        }
        // j == l: i runs 0..<=l
        let all = adata[lcol + l]
        let s2_all = SQRT_2 * all
        for i in 0..<l {
          outdata[out_col + row] = s2_all * adata[lcol + i]
          row += 1
        }
        outdata[out_col + row] = all * all
      } else {
        // j < l: every (i <= j) has row < col (zero branches!)
        for j in 0..<l {
          let ajl = adata[lcol + j]
          let ajk = adata[kcol + j]
          for i in 0..<j {
            outdata[out_col + row] = adata[kcol + i] * ajl +
              adata[lcol + i] * ajk
            row += 1
          }
          outdata[out_col + row] = SQRT_2 * ajl * ajk
          row += 1
        }
        // j == l: i runs 0..<=k (since k < l, i < j always holds!)
        let all = adata[lcol + l]
        let alk = adata[kcol + l]
        for i in 0..<=k {
          outdata[out_col + row] = adata[kcol + i] * all + adata[lcol + i] * alk
          row += 1
        }
      }
      col += 1
    }
  }
}
