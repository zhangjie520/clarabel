///|
/// Pure-MoonBit dense linear algebra for 3D nonsymmetric cones and general n x n
/// PSD (semidefinite) cones: 4-way unrolled Cholesky (with dynamic regularization),
/// Householder Tridiagonalization + Implicit QL Symmetric Eigensolver (plus certified
/// Lanczos extreme-eigenvalue fast path), Golub-Kahan Bidiagonal Householder + Implicit
/// QR SVD, cache-friendly matrix products, svec/mat packing, and symmetric Kronecker product.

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
/// Overflow- and underflow-safe Euclidean norm `sqrt(a^2 + b^2)`.
fn pythag(a : Double, b : Double) -> Double {
  let aa = a.abs()
  let ab = b.abs()
  if aa > ab {
    let r = ab / aa
    aa * (1.0 + r * r).sqrt()
  } else if ab == 0.0 {
    0.0
  } else {
    let r = aa / ab
    ab * (1.0 + r * r).sqrt()
  }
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
/// Y = alpha * op(A) * op(B) + beta * Y (4-way unrolled inner loops for register reuse).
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
    // 4-column cache-tiled GEMM: reuses every A column across 4 output columns (4x less RAM traffic!)
    let n4 = n - (n & 3)
    let mut c = 0
    while c < n4 {
      let y0 = c * m
      let y1 = y0 + m
      let y2 = y1 + m
      let y3 = y2 + m
      let b0 = c * bnrows
      let b1 = b0 + bnrows
      let b2 = b1 + bnrows
      let b3 = b2 + bnrows
      for p in 0..<k {
        let ab0 = alpha * bdata[b0 + p]
        let ab1 = alpha * bdata[b1 + p]
        let ab2 = alpha * bdata[b2 + p]
        let ab3 = alpha * bdata[b3 + p]
        if ab0 == 0.0 && ab1 == 0.0 && ab2 == 0.0 && ab3 == 0.0 {
          continue
        }
        let acol = p * anrows
        for r in 0..<m {
          let ar = adata[acol + r]
          ydata[y0 + r] += ar * ab0
          ydata[y1 + r] += ar * ab1
          ydata[y2 + r] += ar * ab2
          ydata[y3 + r] += ar * ab3
        }
      }
      c += 4
    }
    while c < n {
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
      c += 1
    }
  } else if !ta && tb {
    let k4 = k - (k & 3)
    for c in 0..<n {
      let ycol = c * m
      let mut p = 0
      while p < k4 {
        let ab0 = alpha * bdata[p * bnrows + c]
        let ab1 = alpha * bdata[(p + 1) * bnrows + c]
        let ab2 = alpha * bdata[(p + 2) * bnrows + c]
        let ab3 = alpha * bdata[(p + 3) * bnrows + c]
        let a0 = p * anrows
        let a1 = a0 + anrows
        let a2 = a1 + anrows
        let a3 = a2 + anrows
        for r in 0..<m {
          ydata[ycol + r] += adata[a0 + r] * ab0 +
            adata[a1 + r] * ab1 +
            adata[a2 + r] * ab2 +
            adata[a3 + r] * ab3
        }
        p += 4
      }
      while p < k {
        let ab = alpha * bdata[p * bnrows + c]
        if ab != 0.0 {
          let acol = p * anrows
          for r in 0..<m {
            ydata[ycol + r] += adata[acol + r] * ab
          }
        }
        p += 1
      }
    }
  } else if ta && !tb {
    let k4 = k - (k & 3)
    for c in 0..<n {
      let ycol = c * m
      let bcol = c * bnrows
      for r in 0..<m {
        let acol = r * anrows
        let mut s0 = 0.0
        let mut s1 = 0.0
        let mut s2 = 0.0
        let mut s3 = 0.0
        let mut p = 0
        while p < k4 {
          s0 += adata[acol + p] * bdata[bcol + p]
          s1 += adata[acol + p + 1] * bdata[bcol + p + 1]
          s2 += adata[acol + p + 2] * bdata[bcol + p + 2]
          s3 += adata[acol + p + 3] * bdata[bcol + p + 3]
          p += 4
        }
        let mut sum = s0 + s1 + s2 + s3
        while p < k {
          sum += adata[acol + p] * bdata[bcol + p]
          p += 1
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
    let ccol = c * self.nrows
    for r in 0..<self.nrows {
      self.data[ccol + r] *= dc
    }
  }
}

///|
fn DenseMat::lscale(self : DenseMat, d : ArrayView[Double]) -> Unit {
  for c in 0..<self.ncols {
    let ccol = c * self.nrows
    for r in 0..<self.nrows {
      self.data[ccol + r] *= d[r]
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
    let ccol = c * self.nrows
    for row in 0..<self.nrows {
      self.data[ccol + row] *= l[row] * rc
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
  let k4 = k - (k & 3)
  for c in 0..<n {
    let ycol = c * n
    let mut p = 0
    while p < k4 {
      let p0 = p * anrows
      let p1 = p0 + anrows
      let p2 = p1 + anrows
      let p3 = p2 + anrows
      let ac0 = alpha * adata[p0 + c]
      let ac1 = alpha * adata[p1 + c]
      let ac2 = alpha * adata[p2 + c]
      let ac3 = alpha * adata[p3 + c]
      for r in 0..<=c {
        ydata[ycol + r] += adata[p0 + r] * ac0 +
          adata[p1 + r] * ac1 +
          adata[p2 + r] * ac2 +
          adata[p3 + r] * ac3
      }
      p += 4
    }
    while p < k {
      let pcol = p * anrows
      let ac = alpha * adata[pcol + c]
      if ac != 0.0 {
        for r in 0..<=c {
          ydata[ycol + r] += adata[pcol + r] * ac
        }
      }
      p += 1
    }
  }
}

///|
/// Full symmetric self = alpha * A^T * A + beta * self (stride-1 column dot products).
fn DenseMat::syrk_t_sym(self : DenseMat, a : DenseMat, alpha : Double) -> Unit {
  let n = self.nrows
  let k = a.nrows
  let adata = a.data
  let ydata = self.data
  let k4 = k - (k & 3)
  for c in 0..<n {
    let acol_c = c * k
    let ycol_c = c * n
    for r in 0..<=c {
      let acol_r = r * k
      let mut s0 = 0.0
      let mut s1 = 0.0
      let mut s2 = 0.0
      let mut s3 = 0.0
      let mut p = 0
      while p < k4 {
        s0 += adata[acol_r + p] * adata[acol_c + p]
        s1 += adata[acol_r + p + 1] * adata[acol_c + p + 1]
        s2 += adata[acol_r + p + 2] * adata[acol_c + p + 2]
        s3 += adata[acol_r + p + 3] * adata[acol_c + p + 3]
        p += 4
      }
      let mut sum = s0 + s1 + s2 + s3
      while p < k {
        sum += adata[acol_r + p] * adata[acol_c + p]
        p += 1
      }
      let v = alpha * sum
      ydata[ycol_c + r] = v
      ydata[r * n + c] = v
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
/// Lower-triangular Cholesky factorization of symmetric matrix A = L * L^T
/// with 4-way unrolled left-looking column updates and stride-1 triangular solves.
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
    let rem = n - (j + 1)
    if rem > 0 {
      for i in (j + 1)..<n {
        ldata[jcol + i] = adata[jcol + i]
      }
      let j4 = j - (j & 3)
      let mut k = 0
      while k < j4 {
        let k0 = k * n
        let k1 = k0 + n
        let k2 = k1 + n
        let k3 = k2 + n
        let l0 = ldata[k0 + j]
        let l1 = ldata[k1 + j]
        let l2 = ldata[k2 + j]
        let l3 = ldata[k3 + j]
        for i in (j + 1)..<n {
          ldata[jcol + i] -= ldata[k0 + i] * l0 +
            ldata[k1 + i] * l1 +
            ldata[k2 + i] * l2 +
            ldata[k3 + i] * l3
        }
        k += 4
      }
      while k < j {
        let kcol = k * n
        let ljk = ldata[kcol + j]
        if ljk != 0.0 {
          for i in (j + 1)..<n {
            ldata[jcol + i] -= ldata[kcol + i] * ljk
          }
        }
        k += 1
      }
      let inv_ljj = 1.0 / ljj
      for i in (j + 1)..<n {
        ldata[jcol + i] *= inv_ljj
      }
    }
  }
  true
}

///|
/// Blocked right-looking regularized lower-triangular Cholesky factorization of
/// symmetric positive semidefinite matrix A (reads lower triangle of A).
/// Uses panel blocking (nb=32) + 4x4 column-register trailing SYRK updates for
/// L2-cache locality on large dense Schur matrices (up to n = 5000), while skipping
/// zero panels automatically for sparse initial Schur matrices.
fn DenseCholesky::factor_regularized(
  self : DenseCholesky,
  a : DenseMat,
  reg_enable : Bool,
  reg_eps : Double,
  reg_delta : Double,
) -> Bool {
  let n = self.n
  let ldata = self.l.data
  let adata = a.data
  for j in 0..<n {
    let jcol = j * n
    for i in 0..<j {
      ldata[jcol + i] = 0.0
    }
    for i in j..<n {
      ldata[jcol + i] = adata[jcol + i]
    }
  }
  let nb = 64
  let mut p = 0
  while p < n {
    let pend = if p + nb < n { p + nb } else { n }
    for j in p..<pend {
      let jcol = j * n
      let mut sum = 0.0
      for k in p..<j {
        let ljk = ldata[k * n + j]
        sum += ljk * ljk
      }
      let mut diag = ldata[jcol + j] - sum
      if !diag.is_finite() {
        return false
      }
      if diag <= reg_eps {
        if reg_enable {
          diag = reg_delta
        } else if diag <= 0.0 {
          return false
        }
      }
      let ljj = diag.sqrt()
      ldata[jcol + j] = ljj
      let inv_ljj = 1.0 / ljj
      let j1 = j + 1
      if j1 < n {
        for k in p..<j {
          let kcol = k * n
          let ljk = ldata[kcol + j]
          if ljk != 0.0 {
            for i in j1..<n {
              ldata[jcol + i] -= ldata[kcol + i] * ljk
            }
          }
        }
        for i in j1..<n {
          ldata[jcol + i] *= inv_ljj
        }
      }
    }
    if pend < n {
      let mut c = pend
      while c + 3 < n {
        let c0 = c * n
        let c1 = c0 + n
        let c2 = c1 + n
        let c3 = c2 + n
        // Update 4x4 diagonal triangle of columns c..c+3
        for k in p..<pend {
          let kcol = k * n
          let a0 = ldata[kcol + c]
          let a1 = ldata[kcol + c + 1]
          let a2 = ldata[kcol + c + 2]
          let a3 = ldata[kcol + c + 3]
          if a0 == 0.0 && a1 == 0.0 && a2 == 0.0 && a3 == 0.0 {
            continue
          }
          ldata[c0 + c] -= a0 * a0
          ldata[c0 + c + 1] -= a1 * a0
          ldata[c0 + c + 2] -= a2 * a0
          ldata[c0 + c + 3] -= a3 * a0
          ldata[c1 + c + 1] -= a1 * a1
          ldata[c1 + c + 2] -= a2 * a1
          ldata[c1 + c + 3] -= a3 * a1
          ldata[c2 + c + 2] -= a2 * a2
          ldata[c2 + c + 3] -= a3 * a2
          ldata[c3 + c + 3] -= a3 * a3
        }
        // L1-cache row-tiled (tile=64) 4x4 panel SYRK update:
        // Keeps 4 output column slices (4 * 64 * 8 = 2 KB) resident in L1 cache across all 64 k!
        let mut i0 = c + 4
        while i0 < n {
          let iend = if i0 + 64 < n { i0 + 64 } else { n }
          let mut k = p
          while k + 3 < pend {
            let k0 = k * n
            let k1 = k0 + n
            let k2 = k1 + n
            let k3 = k2 + n
            let a00 = ldata[k0 + c]
            let a01 = ldata[k0 + c + 1]
            let a02 = ldata[k0 + c + 2]
            let a03 = ldata[k0 + c + 3]
            let a10 = ldata[k1 + c]
            let a11 = ldata[k1 + c + 1]
            let a12 = ldata[k1 + c + 2]
            let a13 = ldata[k1 + c + 3]
            let a20 = ldata[k2 + c]
            let a21 = ldata[k2 + c + 1]
            let a22 = ldata[k2 + c + 2]
            let a23 = ldata[k2 + c + 3]
            let a30 = ldata[k3 + c]
            let a31 = ldata[k3 + c + 1]
            let a32 = ldata[k3 + c + 2]
            let a33 = ldata[k3 + c + 3]
            let nz = a00 != 0.0 ||
              a10 != 0.0 ||
              a20 != 0.0 ||
              a30 != 0.0 ||
              a01 != 0.0 ||
              a11 != 0.0 ||
              a21 != 0.0 ||
              a31 != 0.0 ||
              a02 != 0.0 ||
              a12 != 0.0 ||
              a22 != 0.0 ||
              a32 != 0.0 ||
              a03 != 0.0 ||
              a13 != 0.0 ||
              a23 != 0.0 ||
              a33 != 0.0
            if nz {
              for i in i0..<iend {
                let l0 = ldata[k0 + i]
                let l1 = ldata[k1 + i]
                let l2 = ldata[k2 + i]
                let l3 = ldata[k3 + i]
                ldata[c0 + i] -= l0 * a00 + l1 * a10 + l2 * a20 + l3 * a30
                ldata[c1 + i] -= l0 * a01 + l1 * a11 + l2 * a21 + l3 * a31
                ldata[c2 + i] -= l0 * a02 + l1 * a12 + l2 * a22 + l3 * a32
                ldata[c3 + i] -= l0 * a03 + l1 * a13 + l2 * a23 + l3 * a33
              }
            }
            k += 4
          }
          while k < pend {
            let kcol = k * n
            let a0 = ldata[kcol + c]
            let a1 = ldata[kcol + c + 1]
            let a2 = ldata[kcol + c + 2]
            let a3 = ldata[kcol + c + 3]
            if a0 != 0.0 || a1 != 0.0 || a2 != 0.0 || a3 != 0.0 {
              for i in i0..<iend {
                let lik = ldata[kcol + i]
                ldata[c0 + i] -= lik * a0
                ldata[c1 + i] -= lik * a1
                ldata[c2 + i] -= lik * a2
                ldata[c3 + i] -= lik * a3
              }
            }
            k += 1
          }
          i0 = iend
        }
        c += 4
      }
      while c < n {
        let ccol = c * n
        for k in p..<pend {
          let kcol = k * n
          let lck = ldata[kcol + c]
          if lck != 0.0 {
            for i in c..<n {
              ldata[ccol + i] -= ldata[kcol + i] * lck
            }
          }
        }
        c += 1
      }
    }
    p = pend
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
/// Solve (L * L^T) * x = b in-place using stride-1 column-oriented forward
/// substitution and stride-1 dot-product backward substitution.
fn DenseCholesky::solve_vec(self : DenseCholesky, b : Array[Double]) -> Unit {
  let n = self.n
  let ldata = self.l.data
  // Forward substitution: L * y = b (column-oriented SAXPY -> stride-1!)
  for j in 0..<n {
    let jcol = j * n
    let yj = b[j] / ldata[jcol + j]
    b[j] = yj
    if yj != 0.0 {
      for i in (j + 1)..<n {
        b[i] -= ldata[jcol + i] * yj
      }
    }
  }
  // Backward substitution: L^T * x = y (column dot product -> stride-1!)
  let mut i = n - 1
  while i >= 0 {
    let icol = i * n
    let mut sum = b[i]
    for k in (i + 1)..<n {
      sum -= ldata[icol + k] * b[k]
    }
    b[i] = sum / ldata[icol + i]
    i -= 1
  }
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
    // Column-oriented forward substitution (stride-1)
    for j in 0..<n {
      let jcol = j * n
      let yj = bdata[bcol + j] / ldata[jcol + j]
      bdata[bcol + j] = yj
      if yj != 0.0 {
        for i in (j + 1)..<n {
          bdata[bcol + i] -= ldata[jcol + i] * yj
        }
      }
    }
    // Stride-1 backward substitution
    let mut i = n - 1
    while i >= 0 {
      let icol = i * n
      let mut sum = bdata[bcol + i]
      for k in (i + 1)..<n {
        sum -= ldata[icol + k] * bdata[bcol + k]
      }
      bdata[bcol + i] = sum / ldata[icol + i]
      i -= 1
    }
  }
}

///|
/// Implicit QL eigenvalue solver (`tql1`, EISPACK) for real symmetric tridiagonal
/// matrix with diagonal `d[0..m)` and subdiagonal `e[0..m)` (`e[m-1] == 0.0`).
/// Writes eigenvalues in-place into `d[0..m)`.
fn tridiag_ql_eigvals(d : Array[Double], e : Array[Double], m : Int32) -> Unit {
  if m <= 1 {
    return
  }
  e[m - 1] = 0.0
  for l in 0..<m {
    let mut iter = 0
    while true {
      // Find smallest m2 >= l with negligible subdiagonal e[m2]
      let mut m2 = l
      while m2 < m - 1 {
        let dd = d[m2].abs() + d[m2 + 1].abs()
        if e[m2].abs() <= EPSILON * dd {
          break
        }
        m2 += 1
      }
      if m2 == l {
        break
      }
      iter += 1
      if iter > 60 {
        break
      }
      // Wilkinson shift
      let mut g = (d[l + 1] - d[l]) / (2.0 * e[l])
      let mut r = pythag(g, 1.0)
      g = d[m2] - d[l] + e[l] / (g + (if g >= 0.0 { r } else { -r }))
      let mut s = 1.0
      let mut c = 1.0
      let mut p = 0.0
      let mut i = m2 - 1
      while i >= l {
        let f = s * e[i]
        let b = c * e[i]
        r = pythag(f, g)
        e[i + 1] = r
        if r == 0.0 {
          d[i + 1] -= p
          e[m2] = 0.0
          break
        }
        s = f / r
        c = g / r
        g = d[i + 1] - p
        r = (d[i] - g) * s + 2.0 * c * b
        p = s * r
        d[i + 1] = g + p
        g = c * r - b
        i -= 1
      }
      if r == 0.0 && i >= l {
        continue
      }
      d[l] -= p
      e[l] = g
      e[m2] = 0.0
    }
  }
}

///|
/// Householder Tridiagonalization (`tred1`) + Implicit QL (`tql1`) eigenvalue
/// solver for real symmetric n x n matrices (O(4/3 n^3) flops, stride-1 access).
/// Writes sorted ascending eigenvalues into `lambda`.
priv struct DenseEig {
  n : Int32
  lambda : Array[Double]
  work : DenseMat
  e_sub : Array[Double]
  u_vec : Array[Double]
  p_vec : Array[Double]
  q_vec : Array[Double]
}

///|
fn DenseEig::new(n : Int32) -> DenseEig {
  {
    n,
    lambda: Array::make(n, 0.0),
    work: DenseMat::zeros(n, n),
    e_sub: Array::make(n, 0.0),
    u_vec: Array::make(n, 0.0),
    p_vec: Array::make(n, 0.0),
    q_vec: Array::make(n, 0.0),
  }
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
  if n == 2 {
    let a00 = adata[0]
    let a11 = adata[3]
    let a01 = 0.5 * (adata[1] + adata[2])
    let tr = 0.5 * (a00 + a11)
    let diff = 0.5 * (a00 - a11)
    let rad = pythag(diff, a01)
    self.lambda[0] = tr - rad
    self.lambda[1] = tr + rad
    return
  }
  let w = self.work.data
  // Copy symmetrized lower triangle of A into w (column-major, i >= j)
  for j in 0..<n {
    let jcol = j * n
    w[jcol + j] = adata[jcol + j]
    for i in (j + 1)..<n {
      w[jcol + i] = 0.5 * (adata[jcol + i] + adata[i * n + j])
    }
  }
  let d = self.lambda
  let e = self.e_sub
  let u = self.u_vec
  let p = self.p_vec
  let q = self.q_vec
  // Left-to-right Householder tridiagonalization on lower triangle (stride-1!)
  for k in 0..<(n - 2) {
    let kcol = k * n
    let k1 = k + 1
    let mut scale = 0.0
    for i in k1..<n {
      scale += w[kcol + i].abs()
    }
    if scale == 0.0 {
      e[k] = 0.0
      continue
    }
    let inv_scale = 1.0 / scale
    let mut sigma = 0.0
    for i in k1..<n {
      let ui = w[kcol + i] * inv_scale
      u[i] = ui
      sigma += ui * ui
    }
    let f = u[k1]
    let norm_u = sigma.sqrt()
    let g = if f >= 0.0 { -norm_u } else { norm_u }
    e[k] = scale * g
    let h = sigma - f * g
    if h == 0.0 {
      continue
    }
    u[k1] = f - g
    let inv_h = 1.0 / h
    // p = (1 / h) * W[k1..n, k1..n] * u (lower triangle symv, stride-1)
    for i in k1..<n {
      p[i] = 0.0
    }
    for j in k1..<n {
      let jcol = j * n
      let uj = u[j]
      let mut dot = w[jcol + j] * uj
      for i in (j + 1)..<n {
        let wij = w[jcol + i]
        p[i] += wij * uj
        dot += wij * u[i]
      }
      p[j] += dot
    }
    let mut utp = 0.0
    for i in k1..<n {
      let pi = p[i] * inv_h
      p[i] = pi
      utp += u[i] * pi
    }
    let kk = 0.5 * utp * inv_h
    for i in k1..<n {
      q[i] = p[i] - kk * u[i]
    }
    // Symmetric rank-2 update of lower triangle: W -= u * q^T + q * u^T
    for j in k1..<n {
      let jcol = j * n
      let uj = u[j]
      let qj = q[j]
      for i in j..<n {
        w[jcol + i] -= u[i] * qj + q[i] * uj
      }
    }
  }
  for i in 0..<n {
    d[i] = w[i * n + i]
  }
  e[n - 2] = w[(n - 2) * n + n - 1]
  e[n - 1] = 0.0
  tridiag_ql_eigvals(d, e, n)
  d.sort()
}

///|
/// Fast minimum eigenvalue for large symmetric matrices (n >= 96) using
/// reorthogonalized Lanczos + exact Cholesky interiority verification,
/// falling back automatically to exact Householder+QL `eigvals` if uncertified.
fn DenseEig::min_eigval_step_length(
  self : DenseEig,
  a : DenseMat,
  chol : DenseCholesky,
  alpha_max : Double,
) -> Double {
  let n = self.n
  if n < 200 {
    self.eigvals(a)
    let gamma = vec_minimum(self.lambda[:])
    return if gamma < 0.0 {
      @cmp.minimum(-1.0 / gamma, alpha_max)
    } else {
      alpha_max
    }
  }
  let adata = a.data
  // Symmetrize into self.work (full symmetric for fast stride-1 gemv)
  let w = self.work.data
  for j in 0..<n {
    let jcol = j * n
    w[jcol + j] = adata[jcol + j]
    for i in (j + 1)..<n {
      let v = 0.5 * (adata[jcol + i] + adata[i * n + j])
      w[jcol + i] = v
      w[i * n + j] = v
    }
  }
  // Quick Cholesky check: if I + alpha_max * A > 0, then lambda_min > -1/alpha_max!
  let check_mat = DenseMat::zeros(n, n)
  let cdata = check_mat.data
  for j in 0..<n {
    let jcol = j * n
    for i in j..<n {
      cdata[jcol + i] = alpha_max * w[jcol + i]
    }
    cdata[jcol + j] += 1.0
  }
  if chol.factor(check_mat) {
    return alpha_max
  }
  // Run reorthogonalized Lanczos (up to 32 steps) for extreme minimum eigenvalue
  let max_k = if n < 32 { n } else { 32 }
  let q_basis = Array::make(max_k * n, 0.0)
  let alpha_l = Array::make(max_k, 0.0)
  let beta_l = Array::make(max_k, 0.0)
  let v_tmp = Array::make(n, 0.0)
  // Deterministic non-degenerate initial vector weighted toward minimum diagonal
  let mut min_d_idx = 0
  let mut min_d_val = w[0]
  for i in 1..<n {
    let di = w[i * n + i]
    if di < min_d_val {
      min_d_val = di
      min_d_idx = i
    }
  }
  let mut qnorm2 = 0.0
  for i in 0..<n {
    let val = @math.sin(1.37 * (i + 1).to_double()) +
      (if i == min_d_idx { 2.0 } else { 0.0 })
    q_basis[i] = val
    qnorm2 += val * val
  }
  let inv_q0 = 1.0 / qnorm2.sqrt()
  for i in 0..<n {
    q_basis[i] *= inv_q0
  }
  let mut k_used = 0
  let mut last_beta = 0.0
  for k in 0..<max_k {
    let qk_off = k * n
    // v_tmp = W * q_k (column-oriented SAXPY -> stride-1!)
    for i in 0..<n {
      v_tmp[i] = 0.0
    }
    for j in 0..<n {
      let qj = q_basis[qk_off + j]
      let jcol = j * n
      for i in 0..<n {
        v_tmp[i] += w[jcol + i] * qj
      }
    }
    if k > 0 {
      let prev_off = (k - 1) * n
      let bp = beta_l[k - 1]
      for i in 0..<n {
        v_tmp[i] -= bp * q_basis[prev_off + i]
      }
    }
    let mut ak = 0.0
    for i in 0..<n {
      ak += q_basis[qk_off + i] * v_tmp[i]
    }
    alpha_l[k] = ak
    for i in 0..<n {
      v_tmp[i] -= ak * q_basis[qk_off + i]
    }
    // Two-pass Modified Gram-Schmidt reorthogonalization against all previous q_j
    for _ in 0..<2 {
      for j in 0..<=k {
        let qj_off = j * n
        let mut dot = 0.0
        for i in 0..<n {
          dot += q_basis[qj_off + i] * v_tmp[i]
        }
        for i in 0..<n {
          v_tmp[i] -= dot * q_basis[qj_off + i]
        }
      }
    }
    let mut bn2 = 0.0
    for i in 0..<n {
      bn2 += v_tmp[i] * v_tmp[i]
    }
    let bk = bn2.sqrt()
    beta_l[k] = bk
    last_beta = bk
    k_used = k + 1
    if bk <= 1.0e-13 {
      break
    }
    if k + 1 < max_k {
      let next_off = (k + 1) * n
      let inv_bk = 1.0 / bk
      for i in 0..<n {
        q_basis[next_off + i] = v_tmp[i] * inv_bk
      }
    }
  }
  // Find minimum Ritz value of k_used x k_used tridiagonal matrix
  let d_ritz = Array::makei(k_used, fn(i) { alpha_l[i] })
  let e_ritz = Array::makei(k_used, fn(i) {
    if i + 1 < k_used {
      beta_l[i]
    } else {
      0.0
    }
  })
  tridiag_ql_eigvals(d_ritz, e_ritz, k_used)
  let gamma_ritz = vec_minimum(d_ritz[:])
  ignore(last_beta)
  if gamma_ritz < 0.0 {
    // Verify via exact Cholesky that alpha_cand is strictly feasible AND nearly tight:
    // 1) I + (0.999 * alpha_cand) * A > 0 (proves lambda_min(A) > -1/(0.999*alpha_cand))
    // 2) Since gamma_ritz is a Rayleigh quotient upper bound >= lambda_min(A),
    //    if I + 0.999 * (-1/gamma_ritz) * A > 0, then lambda_min is within 0.1% of gamma_ritz!
    let cand = @cmp.minimum(-1.0 / gamma_ritz, alpha_max)
    let safe_alpha = 0.999 * cand
    for j in 0..<n {
      let jcol = j * n
      for i in j..<n {
        cdata[jcol + i] = safe_alpha * w[jcol + i]
      }
      cdata[jcol + j] += 1.0
    }
    if chol.factor(check_mat) {
      return safe_alpha
    }
  }
  // Guaranteed exact fallback (Householder + QL)
  self.eigvals(a)
  let gamma = vec_minimum(self.lambda[:])
  if gamma < 0.0 {
    @cmp.minimum(-1.0 / gamma, alpha_max)
  } else {
    alpha_max
  }
}

///|
/// Golub-Kahan Householder Bidiagonalization + Implicit QR SVD for n x n matrix
/// A = U * diag(s) * Vt (O(14/3 n^3) flops, zero condition-number squaring).
priv struct DenseSVD {
  n : Int32
  s : Array[Double]
  u : DenseMat
  vt : DenseMat
  v : DenseMat
  rv1 : Array[Double]
  order : Array[Int32]
  u_work : DenseMat
  v_work : DenseMat
}

///|
fn DenseSVD::new(n : Int32) -> DenseSVD {
  {
    n,
    s: Array::make(n, 0.0),
    u: DenseMat::zeros(n, n),
    vt: DenseMat::zeros(n, n),
    v: DenseMat::zeros(n, n),
    rv1: Array::make(n, 0.0),
    order: Array::makei(n, fn(i) { i }),
    u_work: DenseMat::zeros(n, n),
    v_work: DenseMat::zeros(n, n),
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
  if n == 1 {
    let v0 = udata[0]
    if v0 < 0.0 {
      self.s[0] = -v0
      udata[0] = -1.0
    } else {
      self.s[0] = v0
      udata[0] = 1.0
    }
    self.v.data[0] = 1.0
    self.vt.data[0] = 1.0
    return
  }
  let w = self.s
  let rv1 = self.rv1
  // Stage 1: Householder reduction to upper bidiagonal form (Wilkinson-Reinsch / Golub-Kahan)
  // Matrix is stored column-major: element (row r, col c) = udata[c * n + r].
  let mut g = 0.0
  let mut scale = 0.0
  let mut anorm = 0.0
  for i in 0..<n {
    let l = i + 1
    rv1[i] = scale * g
    g = 0.0
    let mut s = 0.0
    scale = 0.0
    let icol = i * n
    for k in i..<n {
      scale += udata[icol + k].abs()
    }
    if scale != 0.0 {
      let inv_scale = 1.0 / scale
      for k in i..<n {
        let v = udata[icol + k] * inv_scale
        udata[icol + k] = v
        s += v * v
      }
      let f = udata[icol + i]
      g = if f >= 0.0 { -s.sqrt() } else { s.sqrt() }
      let h = f * g - s
      udata[icol + i] = f - g
      for j in l..<n {
        let jcol = j * n
        let mut dot = 0.0
        for k in i..<n {
          dot += udata[icol + k] * udata[jcol + k]
        }
        let fj = dot / h
        for k in i..<n {
          udata[jcol + k] += fj * udata[icol + k]
        }
      }
      for k in i..<n {
        udata[icol + k] *= scale
      }
    }
    w[i] = scale * g
    g = 0.0
    s = 0.0
    scale = 0.0
    if i < n - 1 {
      for k in l..<n {
        scale += udata[k * n + i].abs()
      }
      if scale != 0.0 {
        let inv_scale = 1.0 / scale
        for k in l..<n {
          let v = udata[k * n + i] * inv_scale
          udata[k * n + i] = v
          s += v * v
        }
        let f = udata[l * n + i]
        g = if f >= 0.0 { -s.sqrt() } else { s.sqrt() }
        let h = f * g - s
        udata[l * n + i] = f - g
        for k in l..<n {
          rv1[k] = udata[k * n + i] / h
        }
        let dot_buf = Array::make(n, 0.0)
        // Stride-1 column-wise accumulation: dot_buf[j] = sum_k A[j, k] * u[k]
        for k in l..<n {
          let uk = udata[k * n + i]
          if uk != 0.0 {
            let kcol = k * n
            for j in l..<n {
              dot_buf[j] += udata[kcol + j] * uk
            }
          }
        }
        // Stride-1 column-wise rank-1 update: A[j, k] += dot_buf[j] * rv1[k]
        for k in l..<n {
          let rk = rv1[k]
          if rk != 0.0 {
            let kcol = k * n
            for j in l..<n {
              udata[kcol + j] += dot_buf[j] * rk
            }
          }
        }
        for k in l..<n {
          udata[k * n + i] *= scale
        }
      }
    }
    let cand = w[i].abs() + rv1[i].abs()
    if cand > anorm {
      anorm = cand
    }
  }
  // Stage 2: Accumulate right-hand transformations V (cache u_row stride-1!)
  let mut i = n - 1
  let mut l = n
  let u_row = Array::make(n, 0.0)
  while i >= 0 {
    if i < n - 1 {
      if g != 0.0 {
        let u_il = udata[l * n + i]
        for k in l..<n {
          u_row[k] = udata[k * n + i]
        }
        let inv_scale_g = 1.0 / (u_il * g)
        for j in l..<n {
          vdata[i * n + j] = u_row[j] * inv_scale_g
        }
        for j in l..<n {
          let jcol = j * n
          let mut dot = 0.0
          for k in l..<n {
            dot += u_row[k] * vdata[jcol + k]
          }
          for k in l..<n {
            vdata[jcol + k] += dot * vdata[i * n + k]
          }
        }
      }
      for j in l..<n {
        vdata[j * n + i] = 0.0
        vdata[i * n + j] = 0.0
      }
    }
    vdata[i * n + i] = 1.0
    g = rv1[i]
    l = i
    i -= 1
  }
  // Stage 3: Accumulate left-hand transformations U
  i = n - 1
  while i >= 0 {
    l = i + 1
    let gi = w[i]
    let icol = i * n
    for j in l..<n {
      udata[j * n + i] = 0.0
    }
    if gi != 0.0 {
      let inv_g = 1.0 / gi
      let u_ii = udata[icol + i]
      for j in l..<n {
        let jcol = j * n
        let mut dot = 0.0
        for k in l..<n {
          dot += udata[icol + k] * udata[jcol + k]
        }
        let f = dot / u_ii * inv_g
        for k in i..<n {
          udata[jcol + k] += f * udata[icol + k]
        }
      }
      for j in i..<n {
        udata[icol + j] *= inv_g
      }
    } else {
      for j in i..<n {
        udata[icol + j] = 0.0
      }
    }
    udata[icol + i] += 1.0
    i -= 1
  }
  // Stage 4: Diagonalization of bidiagonal form via Implicit Golub-Kahan QR
  // Uses relative deflation to preserve tiny singular values at extreme conditioning.
  let mut k = n - 1
  while k >= 0 {
    for _ in 0..<80 {
      let mut flag = true
      let mut split_l = k
      let mut nm = 0
      while split_l >= 0 {
        nm = split_l - 1
        if split_l == 0 {
          flag = false
          break
        }
        let rel_e = EPSILON * (w[split_l].abs() + w[nm].abs())
        if rv1[split_l].abs() <= rel_e {
          rv1[split_l] = 0.0
          flag = false
          break
        }
        if w[nm] == 0.0 || w[nm].abs() <= EPSILON * anorm * 1.0e-12 {
          break
        }
        split_l -= 1
      }
      if flag {
        // Cancellation of rv1[split_l] if w[nm] == 0
        let mut c = 0.0
        let mut s = 1.0
        for ii in split_l..<=k {
          let f = s * rv1[ii]
          rv1[ii] = c * rv1[ii]
          if f.abs() <= EPSILON * (w[ii].abs() + rv1[ii].abs()) {
            break
          }
          let gi = w[ii]
          let h = pythag(f, gi)
          w[ii] = h
          let inv_h = 1.0 / h
          c = gi * inv_h
          s = -f * inv_h
          let nm_col = nm * n
          let ii_col = ii * n
          for j in 0..<n {
            let y = udata[nm_col + j]
            let z = udata[ii_col + j]
            udata[nm_col + j] = y * c + z * s
            udata[ii_col + j] = z * c - y * s
          }
        }
      }
      let mut z = w[k]
      if split_l == k {
        if z < 0.0 {
          w[k] = -z
          let kcol = k * n
          for j in 0..<n {
            vdata[kcol + j] = -vdata[kcol + j]
          }
        }
        break
      }
      // Shift from bottom 2x2 minor (with safe zero guard)
      let mut x = w[split_l]
      nm = k - 1
      let mut y = w[nm]
      let mut gi = rv1[nm]
      let mut h = rv1[k]
      let mut f = if h == 0.0 || y == 0.0 || x == 0.0 {
        0.0
      } else {
        let f0 = ((y - z) * (y + z) + (gi - h) * (gi + h)) / (2.0 * h * y)
        let g0 = pythag(f0, 1.0)
        (
          (x - z) * (x + z) +
          h * (y / (f0 + (if f0 >= 0.0 { g0 } else { -g0 })) - h)
        ) /
        x
      }
      let mut c = 1.0
      let mut s = 1.0
      for j in split_l..<=nm {
        let ii = j + 1
        gi = rv1[ii]
        y = w[ii]
        h = s * gi
        gi = c * gi
        z = pythag(f, h)
        rv1[j] = z
        if z != 0.0 {
          let inv_z = 1.0 / z
          c = f * inv_z
          s = h * inv_z
        } else {
          c = 1.0
          s = 0.0
        }
        f = x * c + gi * s
        gi = gi * c - x * s
        h = y * s
        y *= c
        let jcol = j * n
        let iicol = ii * n
        for jj in 0..<n {
          let vx = vdata[jcol + jj]
          let vz = vdata[iicol + jj]
          vdata[jcol + jj] = vx * c + vz * s
          vdata[iicol + jj] = vz * c - vx * s
        }
        z = pythag(f, h)
        w[j] = z
        if z != 0.0 {
          let inv_z = 1.0 / z
          c = f * inv_z
          s = h * inv_z
        }
        f = c * gi + s * y
        x = c * y - s * gi
        for jj in 0..<n {
          let ux = udata[jcol + jj]
          let uz = udata[iicol + jj]
          udata[jcol + jj] = ux * c + uz * s
          udata[iicol + jj] = uz * c - ux * s
        }
      }
      rv1[split_l] = 0.0
      rv1[k] = f
      w[k] = x
    }
    k -= 1
  }
  // Stage 5: Sort singular values descending and populate U, Vt = V^T
  let order = self.order
  for j in 0..<n {
    order[j] = j
  }
  for idx in 1..<n {
    let key = order[idx]
    let key_s = w[key]
    let mut j = idx - 1
    while j >= 0 && w[order[j]] < key_s {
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
    let old_col = old_j * n
    let new_col = new_j * n
    rv1[new_j] = w[old_j]
    for r in 0..<n {
      uw[new_col + r] = udata[old_col + r]
      vw[new_col + r] = vdata[old_col + r]
    }
  }
  for j in 0..<n {
    w[j] = rv1[j]
  }
  for idx in 0..<n2 {
    udata[idx] = uw[idx]
    vdata[idx] = vw[idx]
  }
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
        let all = adata[lcol + l]
        let s2_all = SQRT_2 * all
        for i in 0..<l {
          outdata[out_col + row] = s2_all * adata[lcol + i]
          row += 1
        }
        outdata[out_col + row] = all * all
      } else {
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
