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
fn sym3_idx(r : Int32, c : Int32) -> Int32 {
  if r <= c {
    triangular_index(c - 1) + r + 1
  } else {
    triangular_index(r - 1) + c + 1
  }
}

///|
fn DenseSym3::get(self : DenseSym3, r : Int32, c : Int32) -> Double {
  if r == 0 && c == 0 {
    self.data[0]
  } else {
    self.data[sym3_idx(r, c)]
  }
}

///|
fn DenseSym3::set(self : DenseSym3, r : Int32, c : Int32, v : Double) -> Unit {
  if r == 0 && c == 0 {
    self.data[0] = v
  } else {
    self.data[sym3_idx(r, c)] = v
  }
}

///|
fn DenseSym3::copy_from(self : DenseSym3, src : DenseSym3) -> Unit {
  for i in 0..<6 {
    self.data[i] = src.data[i]
  }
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
  let a00 = self.data[0]
  let a01 = self.data[1]
  let a11 = self.data[2]
  let a02 = self.data[3]
  let a12 = self.data[4]
  let a22 = self.data[5]
  let x0 = x[0]
  let x1 = x[1]
  let x2 = x[2]
  y[0] = a00 * x0 + a01 * x1 + a02 * x2
  y[1] = a01 * x0 + a11 * x1 + a12 * x2
  y[2] = a02 * x0 + a12 * x1 + a22 * x2
}

///|
fn DenseSym3::quad_form(
  self : DenseSym3,
  x : ArrayView[Double],
  y : ArrayView[Double],
) -> Double {
  let a00 = self.data[0]
  let a01 = self.data[1]
  let a11 = self.data[2]
  let a02 = self.data[3]
  let a12 = self.data[4]
  let a22 = self.data[5]
  let hy0 = a00 * y[0] + a01 * y[1] + a02 * y[2]
  let hy1 = a01 * y[0] + a11 * y[1] + a12 * y[2]
  let hy2 = a02 * y[0] + a12 * y[1] + a22 * y[2]
  x[0] * hy0 + x[1] * hy1 + x[2] * hy2
}

///|
fn DenseSym3::norm_fro(self : DenseSym3) -> Double {
  let a00 = self.data[0]
  let a01 = self.data[1]
  let a11 = self.data[2]
  let a02 = self.data[3]
  let a12 = self.data[4]
  let a22 = self.data[5]
  (a00 * a00 + a11 * a11 + a22 * a22 + 2.0 * (a01 * a01 + a02 * a02 + a12 * a12)).sqrt()
}

///|
/// Factor 3x3 symmetric SPD matrix into lower-triangular L stored in packed form.
/// Returns false if not positive definite.
fn DenseSym3::cholesky_factor(self : DenseSym3, src : DenseSym3) -> Bool {
  let h00 = src.data[0]
  if h00 <= 0.0 || !h00.is_finite() {
    return false
  }
  let l00 = h00.sqrt()
  let l10 = src.data[1] / l00
  let d11 = src.data[2] - l10 * l10
  if d11 <= 0.0 || !d11.is_finite() {
    return false
  }
  let l11 = d11.sqrt()
  let l20 = src.data[3] / l00
  let l21 = (src.data[4] - l10 * l20) / l11
  let d22 = src.data[5] - l20 * l20 - l21 * l21
  if d22 <= 0.0 || !d22.is_finite() {
    return false
  }
  let l22 = d22.sqrt()
  self.data[0] = l00
  self.data[1] = l10
  self.data[2] = l11
  self.data[3] = l20
  self.data[4] = l21
  self.data[5] = l22
  true
}

///|
/// Solve (L * L^T) u = b given packed lower factor L in self.data.
fn DenseSym3::cholesky_solve(
  self : DenseSym3,
  u : Array[Double],
  b : ArrayView[Double],
) -> Unit {
  let l00 = self.data[0]
  let l10 = self.data[1]
  let l11 = self.data[2]
  let l20 = self.data[3]
  let l21 = self.data[4]
  let l22 = self.data[5]
  let y0 = b[0] / l00
  let y1 = (b[1] - l10 * y0) / l11
  let y2 = (b[2] - l20 * y0 - l21 * y1) / l22
  let u2 = y2 / l22
  let u1 = (y1 - l21 * u2) / l11
  let u0 = (y0 - l10 * u1 - l20 * u2) / l00
  u[0] = u0
  u[1] = u1
  u[2] = u2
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
  for c in 0..<n {
    for r in 0..<=c {
      let mut sum = 0.0
      for p in 0..<k {
        sum += a.get(r, p) * a.get(c, p)
      }
      let prev = if beta == 0.0 { 0.0 } else { beta * self.get(r, c) }
      self.set(r, c, alpha * sum + prev)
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
  for c in 0..<n {
    for r in 0..<=c {
      let mut sum = 0.0
      for p in 0..<k {
        sum += a.get(r, p) * b.get(c, p) + b.get(r, p) * a.get(c, p)
      }
      let prev = if beta == 0.0 { 0.0 } else { beta * self.get(r, c) }
      self.set(r, c, alpha * sum + prev)
    }
  }
}

///|
fn DenseMat::pack_triu(self : DenseMat, out : MutSlice[Double]) -> Unit {
  let n = self.nrows
  let mut idx = 0
  for c in 0..<n {
    for r in 0..<=c {
      out[idx] = self.get(r, c)
      idx += 1
    }
  }
}

///|
fn svec_to_mat(m : DenseMat, x : MutSlice[Double]) -> Unit {
  let n = m.ncols
  let mut idx = 0
  for col in 0..<n {
    for row in 0..<=col {
      if row == col {
        m.set(row, col, x[idx])
      } else {
        let v = x[idx] * FRAC_1_SQRT_2
        m.set(row, col, v)
        m.set(col, row, v)
      }
      idx += 1
    }
  }
}

///|
fn mat_to_svec(x : MutSlice[Double], m : DenseMat, triu_only : Bool) -> Unit {
  let n = m.ncols
  let mut idx = 0
  for col in 0..<n {
    for row in 0..<=col {
      if row == col {
        x[idx] = m.get(row, col)
      } else if triu_only {
        x[idx] = m.get(row, col) * SQRT_2
      } else {
        x[idx] = (m.get(row, col) + m.get(col, row)) * FRAC_1_SQRT_2
      }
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
  self.l.fill(0.0)
  for j in 0..<n {
    let mut sum = 0.0
    for k in 0..<j {
      let ljk = self.l.get(j, k)
      sum += ljk * ljk
    }
    let diag = a.get(j, j) - sum
    if diag <= 0.0 || !diag.is_finite() {
      return false
    }
    let ljj = diag.sqrt()
    self.l.set(j, j, ljj)
    for i in (j + 1)..<n {
      let mut s = 0.0
      for k in 0..<j {
        s += self.l.get(i, k) * self.l.get(j, k)
      }
      self.l.set(i, j, (a.get(i, j) - s) / ljj)
    }
  }
  true
}

///|
fn DenseCholesky::logdet(self : DenseCholesky) -> Double {
  let mut ld = 0.0
  for i in 0..<self.n {
    ld += @math.ln(self.l.get(i, i))
  }
  ld + ld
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
  if n == 1 {
    self.lambda[0] = a.get(0, 0)
    return
  }
  // Copy symmetric matrix (using upper triangle) into work
  for j in 0..<n {
    self.work.set(j, j, a.get(j, j))
    for i in 0..<j {
      let v = 0.5 * (a.get(i, j) + a.get(j, i))
      self.work.set(i, j, v)
      self.work.set(j, i, v)
    }
  }
  let max_sweeps = 60
  for sweep in 0..<max_sweeps {
    let mut off = 0.0
    for q in 1..<n {
      for p in 0..<q {
        let apq = self.work.get(p, q)
        off += apq * apq
      }
    }
    if off.sqrt() <= 1.0e-15 * (1.0 + vec_norm(self.work.data[:])) {
      break
    }
    let thresh = if sweep < 4 { 0.2 * off / (n * n).to_double() } else { 0.0 }
    for p in 0..<(n - 1) {
      for q in (p + 1)..<n {
        let apq = self.work.get(p, q)
        let g = 100.0 * apq.abs()
        let app = self.work.get(p, p)
        let aqq = self.work.get(q, q)
        if sweep > 4 && app.abs() + g == app.abs() && aqq.abs() + g == aqq.abs() {
          self.work.set(p, q, 0.0)
          self.work.set(q, p, 0.0)
        } else if apq.abs() > thresh {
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
          self.work.set(p, p, app - h_delta)
          self.work.set(q, q, aqq + h_delta)
          self.work.set(p, q, 0.0)
          self.work.set(q, p, 0.0)
          for r in 0..<p {
            let grp = self.work.get(r, p)
            let grq = self.work.get(r, q)
            let np = grp - s * (grq + grp * tau)
            let nq = grq + s * (grp - grq * tau)
            self.work.set(r, p, np)
            self.work.set(p, r, np)
            self.work.set(r, q, nq)
            self.work.set(q, r, nq)
          }
          for r in (p + 1)..<q {
            let gpr = self.work.get(p, r)
            let grq = self.work.get(r, q)
            let np = gpr - s * (grq + gpr * tau)
            let nq = grq + s * (gpr - grq * tau)
            self.work.set(p, r, np)
            self.work.set(r, p, np)
            self.work.set(r, q, nq)
            self.work.set(q, r, nq)
          }
          for r in (q + 1)..<n {
            let gpr = self.work.get(p, r)
            let gqr = self.work.get(q, r)
            let np = gpr - s * (gqr + gpr * tau)
            let nq = gqr + s * (gpr - gqr * tau)
            self.work.set(p, r, np)
            self.work.set(r, p, np)
            self.work.set(q, r, nq)
            self.work.set(r, q, nq)
          }
        }
      }
    }
  }
  for i in 0..<n {
    self.lambda[i] = self.work.get(i, i)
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
}

///|
fn DenseSVD::new(n : Int32) -> DenseSVD {
  {
    n,
    s: Array::make(n, 0.0),
    u: DenseMat::zeros(n, n),
    vt: DenseMat::zeros(n, n),
    v: DenseMat::zeros(n, n),
  }
}

///|
fn DenseSVD::factor(self : DenseSVD, a : DenseMat) -> Unit {
  let n = self.n
  if n == 0 {
    return
  }
  for i in 0..<a.data.length() {
    self.u.data[i] = a.data[i]
  }
  self.v.set_identity()
  if n == 1 {
    let v0 = self.u.get(0, 0)
    if v0 < 0.0 {
      self.s[0] = -v0
      self.u.set(0, 0, -1.0)
    } else {
      self.s[0] = v0
      self.u.set(0, 0, 1.0)
    }
    self.vt.set(0, 0, 1.0)
    return
  }
  let max_sweeps = 60
  for _ in 0..<max_sweeps {
    let mut converged = true
    for p in 0..<(n - 1) {
      for q in (p + 1)..<n {
        let mut app = 0.0
        let mut aqq = 0.0
        let mut apq = 0.0
        for r in 0..<n {
          let up = self.u.get(r, p)
          let uq = self.u.get(r, q)
          app += up * up
          aqq += uq * uq
          apq += up * uq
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
          for r in 0..<n {
            let up = self.u.get(r, p)
            let uq = self.u.get(r, q)
            self.u.set(r, p, c * up - s * uq)
            self.u.set(r, q, s * up + c * uq)
            let vp = self.v.get(r, p)
            let vq = self.v.get(r, q)
            self.v.set(r, p, c * vp - s * vq)
            self.v.set(r, q, s * vp + c * vq)
          }
        }
      }
    }
    if converged {
      break
    }
  }
  let col_norms = Array::make(n, 0.0)
  for j in 0..<n {
    let mut sq = 0.0
    for r in 0..<n {
      let val = self.u.get(r, j)
      sq += val * val
    }
    col_norms[j] = sq.sqrt()
  }
  // Sort singular values descending
  let order = Array::makei(n, fn(i) { i })
  order.sort_by(fn(a, b) { col_norms[b].compare(col_norms[a]) })
  let u_sorted = DenseMat::zeros(n, n)
  let v_sorted = DenseMat::zeros(n, n)
  for new_j in 0..<n {
    let old_j = order[new_j]
    let sj = col_norms[old_j]
    self.s[new_j] = sj
    for r in 0..<n {
      v_sorted.set(r, new_j, self.v.get(r, old_j))
    }
    if sj > 1.0e-15 {
      for r in 0..<n {
        u_sorted.set(r, new_j, self.u.get(r, old_j) / sj)
      }
    }
  }
  // Complete orthonormal basis for any near-zero singular columns
  for j in 0..<n {
    if self.s[j] <= 1.0e-15 {
      // Pick standard basis vector with smallest projection onto prior columns
      let mut best_k = 0
      let mut best_norm = -1.0
      let cand = Array::make(n, 0.0)
      for k in 0..<n {
        for r in 0..<n {
          cand[r] = if r == k { 1.0 } else { 0.0 }
        }
        for prev in 0..<j {
          let mut dot = 0.0
          for r in 0..<n {
            dot += cand[r] * u_sorted.get(r, prev)
          }
          for r in 0..<n {
            cand[r] -= dot * u_sorted.get(r, prev)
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
        let mut dot = 0.0
        for r in 0..<n {
          dot += cand[r] * u_sorted.get(r, prev)
        }
        for r in 0..<n {
          cand[r] -= dot * u_sorted.get(r, prev)
        }
      }
      let nm = vec_norm(cand[:])
      let inv = if nm > 0.0 { 1.0 / nm } else { 1.0 }
      for r in 0..<n {
        u_sorted.set(r, j, cand[r] * inv)
      }
    }
  }
  for i in 0..<u_sorted.data.length() {
    self.u.data[i] = u_sorted.data[i]
  }
  // Vt = V^T
  for r in 0..<n {
    for c in 0..<n {
      self.vt.set(c, r, v_sorted.get(r, c))
    }
  }
}

///|
/// Compute upper triangle of symmetric Kronecker product triu(A ⊗_s A)
/// where A is symmetric (using its upper triangle).
fn skron_triu(out : DenseMat, a : DenseMat) -> Unit {
  let n = a.nrows
  let mut col = 0
  for l in 0..<n {
    for k in 0..<=l {
      let mut row = 0
      let kl_eq = k == l
      for j in 0..<n {
        let ajl = if j <= l { a.get(j, l) } else { a.get(l, j) }
        let ajk = if j <= k { a.get(j, k) } else { a.get(k, j) }
        for i in 0..<=j {
          if row > col {
            break
          }
          let ij_eq = i == j
          let v = if !ij_eq && !kl_eq {
            let aik = if i <= k { a.get(i, k) } else { a.get(k, i) }
            let ail = if i <= l { a.get(i, l) } else { a.get(l, i) }
            aik * ajl + ail * ajk
          } else if ij_eq && !kl_eq {
            SQRT_2 * ajl * ajk
          } else if !ij_eq && kl_eq {
            let ail = if i <= l { a.get(i, l) } else { a.get(l, i) }
            SQRT_2 * ail * ajk
          } else {
            ajl * ajl
          }
          out.set(row, col, v)
          row += 1
        }
      }
      col += 1
    }
  }
}
