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
  budget~ : TimeBudget = TimeBudget::unlimited(),
) -> Unit {
  if budget.is_expired() {
    return
  }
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
    // L1-cache row-tiled (tile=64) 4x4 stride-1 vectorizable GEMM (4 cols x 4 k-steps!)
    let mut c = 0
    while c + 3 < n {
      if (c & 15) == 0 && budget.is_expired() {
        return
      }
      let y0 = c * m
      let y1 = y0 + m
      let y2 = y1 + m
      let y3 = y2 + m
      let b0 = c * bnrows
      let b1 = b0 + bnrows
      let b2 = b1 + bnrows
      let b3 = b2 + bnrows
      let mut r0 = 0
      while r0 < m {
        let rend = if r0 + 64 < m { r0 + 64 } else { m }
        let mut p = 0
        while p + 3 < k {
          let a0 = p * anrows
          let a1 = a0 + anrows
          let a2 = a1 + anrows
          let a3 = a2 + anrows
          let x00 = alpha * bdata[b0 + p]
          let x10 = alpha * bdata[b0 + p + 1]
          let x20 = alpha * bdata[b0 + p + 2]
          let x30 = alpha * bdata[b0 + p + 3]
          let x01 = alpha * bdata[b1 + p]
          let x11 = alpha * bdata[b1 + p + 1]
          let x21 = alpha * bdata[b1 + p + 2]
          let x31 = alpha * bdata[b1 + p + 3]
          let x02 = alpha * bdata[b2 + p]
          let x12 = alpha * bdata[b2 + p + 1]
          let x22 = alpha * bdata[b2 + p + 2]
          let x32 = alpha * bdata[b2 + p + 3]
          let x03 = alpha * bdata[b3 + p]
          let x13 = alpha * bdata[b3 + p + 1]
          let x23 = alpha * bdata[b3 + p + 2]
          let x33 = alpha * bdata[b3 + p + 3]
          for r in r0..<rend {
            let ar0 = adata[a0 + r]
            let ar1 = adata[a1 + r]
            let ar2 = adata[a2 + r]
            let ar3 = adata[a3 + r]
            ydata[y0 + r] += ar0 * x00 + ar1 * x10 + ar2 * x20 + ar3 * x30
            ydata[y1 + r] += ar0 * x01 + ar1 * x11 + ar2 * x21 + ar3 * x31
            ydata[y2 + r] += ar0 * x02 + ar1 * x12 + ar2 * x22 + ar3 * x32
            ydata[y3 + r] += ar0 * x03 + ar1 * x13 + ar2 * x23 + ar3 * x33
          }
          p += 4
        }
        while p < k {
          let ab0 = alpha * bdata[b0 + p]
          let ab1 = alpha * bdata[b1 + p]
          let ab2 = alpha * bdata[b2 + p]
          let ab3 = alpha * bdata[b3 + p]
          if ab0 != 0.0 || ab1 != 0.0 || ab2 != 0.0 || ab3 != 0.0 {
            let acol = p * anrows
            for r in r0..<rend {
              let ar = adata[acol + r]
              ydata[y0 + r] += ar * ab0
              ydata[y1 + r] += ar * ab1
              ydata[y2 + r] += ar * ab2
              ydata[y3 + r] += ar * ab3
            }
          }
          p += 1
        }
        r0 = rend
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
    let mut c = 0
    while c + 3 < n {
      if (c & 15) == 0 && budget.is_expired() {
        return
      }
      let y0 = c * m
      let y1 = y0 + m
      let y2 = y1 + m
      let y3 = y2 + m
      let mut r0 = 0
      while r0 < m {
        let rend = if r0 + 64 < m { r0 + 64 } else { m }
        let mut p = 0
        while p + 3 < k {
          let a0 = p * anrows
          let a1 = a0 + anrows
          let a2 = a1 + anrows
          let a3 = a2 + anrows
          let bp0 = p * bnrows + c
          let bp1 = (p + 1) * bnrows + c
          let bp2 = (p + 2) * bnrows + c
          let bp3 = (p + 3) * bnrows + c
          let x00 = alpha * bdata[bp0]
          let x01 = alpha * bdata[bp0 + 1]
          let x02 = alpha * bdata[bp0 + 2]
          let x03 = alpha * bdata[bp0 + 3]
          let x10 = alpha * bdata[bp1]
          let x11 = alpha * bdata[bp1 + 1]
          let x12 = alpha * bdata[bp1 + 2]
          let x13 = alpha * bdata[bp1 + 3]
          let x20 = alpha * bdata[bp2]
          let x21 = alpha * bdata[bp2 + 1]
          let x22 = alpha * bdata[bp2 + 2]
          let x23 = alpha * bdata[bp2 + 3]
          let x30 = alpha * bdata[bp3]
          let x31 = alpha * bdata[bp3 + 1]
          let x32 = alpha * bdata[bp3 + 2]
          let x33 = alpha * bdata[bp3 + 3]
          for r in r0..<rend {
            let ar0 = adata[a0 + r]
            let ar1 = adata[a1 + r]
            let ar2 = adata[a2 + r]
            let ar3 = adata[a3 + r]
            ydata[y0 + r] += ar0 * x00 + ar1 * x10 + ar2 * x20 + ar3 * x30
            ydata[y1 + r] += ar0 * x01 + ar1 * x11 + ar2 * x21 + ar3 * x31
            ydata[y2 + r] += ar0 * x02 + ar1 * x12 + ar2 * x22 + ar3 * x32
            ydata[y3 + r] += ar0 * x03 + ar1 * x13 + ar2 * x23 + ar3 * x33
          }
          p += 4
        }
        while p < k {
          let bp = p * bnrows + c
          let ab0 = alpha * bdata[bp]
          let ab1 = alpha * bdata[bp + 1]
          let ab2 = alpha * bdata[bp + 2]
          let ab3 = alpha * bdata[bp + 3]
          let acol = p * anrows
          for r in r0..<rend {
            let ar = adata[acol + r]
            ydata[y0 + r] += ar * ab0
            ydata[y1 + r] += ar * ab1
            ydata[y2 + r] += ar * ab2
            ydata[y3 + r] += ar * ab3
          }
          p += 1
        }
        r0 = rend
      }
      c += 4
    }
    while c < n {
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
      c += 1
    }
  } else if ta && !tb {
    let mut c = 0
    while c + 3 < n {
      if (c & 15) == 0 && budget.is_expired() {
        return
      }
      let y0 = c * m
      let y1 = y0 + m
      let y2 = y1 + m
      let y3 = y2 + m
      let b0 = c * bnrows
      let b1 = b0 + bnrows
      let b2 = b1 + bnrows
      let b3 = b2 + bnrows
      let mut r = 0
      while r + 3 < m {
        let a0 = r * anrows
        let a1 = a0 + anrows
        let a2 = a1 + anrows
        let a3 = a2 + anrows
        let mut s00 = 0.0
        let mut s10 = 0.0
        let mut s20 = 0.0
        let mut s30 = 0.0
        let mut s01 = 0.0
        let mut s11 = 0.0
        let mut s21 = 0.0
        let mut s31 = 0.0
        let mut s02 = 0.0
        let mut s12 = 0.0
        let mut s22 = 0.0
        let mut s32 = 0.0
        let mut s03 = 0.0
        let mut s13 = 0.0
        let mut s23 = 0.0
        let mut s33 = 0.0
        for p in 0..<k {
          let u0 = adata[a0 + p]
          let u1 = adata[a1 + p]
          let u2 = adata[a2 + p]
          let u3 = adata[a3 + p]
          let v0 = bdata[b0 + p]
          let v1 = bdata[b1 + p]
          let v2 = bdata[b2 + p]
          let v3 = bdata[b3 + p]
          s00 += u0 * v0
          s10 += u1 * v0
          s20 += u2 * v0
          s30 += u3 * v0
          s01 += u0 * v1
          s11 += u1 * v1
          s21 += u2 * v1
          s31 += u3 * v1
          s02 += u0 * v2
          s12 += u1 * v2
          s22 += u2 * v2
          s32 += u3 * v2
          s03 += u0 * v3
          s13 += u1 * v3
          s23 += u2 * v3
          s33 += u3 * v3
        }
        ydata[y0 + r] += alpha * s00
        ydata[y0 + r + 1] += alpha * s10
        ydata[y0 + r + 2] += alpha * s20
        ydata[y0 + r + 3] += alpha * s30
        ydata[y1 + r] += alpha * s01
        ydata[y1 + r + 1] += alpha * s11
        ydata[y1 + r + 2] += alpha * s21
        ydata[y1 + r + 3] += alpha * s31
        ydata[y2 + r] += alpha * s02
        ydata[y2 + r + 1] += alpha * s12
        ydata[y2 + r + 2] += alpha * s22
        ydata[y2 + r + 3] += alpha * s32
        ydata[y3 + r] += alpha * s03
        ydata[y3 + r + 1] += alpha * s13
        ydata[y3 + r + 2] += alpha * s23
        ydata[y3 + r + 3] += alpha * s33
        r += 4
      }
      while r < m {
        let acol = r * anrows
        let mut s0 = 0.0
        let mut s1 = 0.0
        let mut s2 = 0.0
        let mut s3 = 0.0
        for p in 0..<k {
          let ap = adata[acol + p]
          s0 += ap * bdata[b0 + p]
          s1 += ap * bdata[b1 + p]
          s2 += ap * bdata[b2 + p]
          s3 += ap * bdata[b3 + p]
        }
        ydata[y0 + r] += alpha * s0
        ydata[y1 + r] += alpha * s1
        ydata[y2 + r] += alpha * s2
        ydata[y3 + r] += alpha * s3
        r += 1
      }
      c += 4
    }
    while c < n {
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
      c += 1
    }
  } else {
    for c in 0..<n {
      if (c & 15) == 0 && budget.is_expired() {
        return
      }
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
/// Upper-triangle symmetric product `triu(self) = alpha * triu(op(A) * B) + beta * triu(self)`
/// where the mathematical product `op(A) * B` is known symmetric (n x n).
/// Computes only `r <= c` (2x fewer flops) with 4x4 16-register accumulators!
fn DenseMat::mul_sym_triu(
  self : DenseMat,
  ta : Bool,
  a : DenseMat,
  b : DenseMat,
  alpha : Double,
  beta : Double,
  budget~ : TimeBudget = TimeBudget::unlimited(),
) -> Unit {
  if budget.is_expired() {
    return
  }
  let n = self.nrows
  let k = if ta { a.nrows } else { a.ncols }
  let ydata = self.data
  let adata = a.data
  let bdata = b.data
  let anrows = a.nrows
  let bnrows = b.nrows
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
  if !ta {
    let mut c = 0
    while c + 3 < n {
      if (c & 15) == 0 && budget.is_expired() {
        return
      }
      let y0 = c * n
      let y1 = y0 + n
      let y2 = y1 + n
      let y3 = y2 + n
      let b0 = c * bnrows
      let b1 = b0 + bnrows
      let b2 = b1 + bnrows
      let b3 = b2 + bnrows
      let c1 = c + 1
      let mut r0 = 0
      while r0 < c1 {
        let rend = if r0 + 64 < c1 { r0 + 64 } else { c1 }
        let mut p = 0
        while p + 3 < k {
          let a0 = p * anrows
          let a1 = a0 + anrows
          let a2 = a1 + anrows
          let a3 = a2 + anrows
          let x00 = alpha * bdata[b0 + p]
          let x10 = alpha * bdata[b0 + p + 1]
          let x20 = alpha * bdata[b0 + p + 2]
          let x30 = alpha * bdata[b0 + p + 3]
          let x01 = alpha * bdata[b1 + p]
          let x11 = alpha * bdata[b1 + p + 1]
          let x21 = alpha * bdata[b1 + p + 2]
          let x31 = alpha * bdata[b1 + p + 3]
          let x02 = alpha * bdata[b2 + p]
          let x12 = alpha * bdata[b2 + p + 1]
          let x22 = alpha * bdata[b2 + p + 2]
          let x32 = alpha * bdata[b2 + p + 3]
          let x03 = alpha * bdata[b3 + p]
          let x13 = alpha * bdata[b3 + p + 1]
          let x23 = alpha * bdata[b3 + p + 2]
          let x33 = alpha * bdata[b3 + p + 3]
          for r in r0..<rend {
            let ar0 = adata[a0 + r]
            let ar1 = adata[a1 + r]
            let ar2 = adata[a2 + r]
            let ar3 = adata[a3 + r]
            ydata[y0 + r] += ar0 * x00 + ar1 * x10 + ar2 * x20 + ar3 * x30
            ydata[y1 + r] += ar0 * x01 + ar1 * x11 + ar2 * x21 + ar3 * x31
            ydata[y2 + r] += ar0 * x02 + ar1 * x12 + ar2 * x22 + ar3 * x32
            ydata[y3 + r] += ar0 * x03 + ar1 * x13 + ar2 * x23 + ar3 * x33
          }
          p += 4
        }
        while p < k {
          let ab0 = alpha * bdata[b0 + p]
          let ab1 = alpha * bdata[b1 + p]
          let ab2 = alpha * bdata[b2 + p]
          let ab3 = alpha * bdata[b3 + p]
          let acol = p * anrows
          for r in r0..<rend {
            let ar = adata[acol + r]
            ydata[y0 + r] += ar * ab0
            ydata[y1 + r] += ar * ab1
            ydata[y2 + r] += ar * ab2
            ydata[y3 + r] += ar * ab3
          }
          p += 1
        }
        r0 = rend
      }
      // Small 3x3 upper triangle inside (c+1..c+3, c+1..c+3)
      let mut s11 = ydata[y1 + c + 1]
      let mut s12 = ydata[y2 + c + 1]
      let mut s22 = ydata[y2 + c + 2]
      let mut s13 = ydata[y3 + c + 1]
      let mut s23 = ydata[y3 + c + 2]
      let mut s33 = ydata[y3 + c + 3]
      for p in 0..<k {
        let aptr = p * anrows + c + 1
        let l1 = adata[aptr]
        let l2 = adata[aptr + 1]
        let l3 = adata[aptr + 2]
        let x1 = alpha * bdata[b1 + p]
        let x2 = alpha * bdata[b2 + p]
        let x3 = alpha * bdata[b3 + p]
        s11 += l1 * x1
        s12 += l1 * x2
        s22 += l2 * x2
        s13 += l1 * x3
        s23 += l2 * x3
        s33 += l3 * x3
      }
      ydata[y1 + c + 1] = s11
      ydata[y2 + c + 1] = s12
      ydata[y2 + c + 2] = s22
      ydata[y3 + c + 1] = s13
      ydata[y3 + c + 2] = s23
      ydata[y3 + c + 3] = s33
      c += 4
    }
    while c < n {
      let ycol = c * n
      let bcol = c * bnrows
      for p in 0..<k {
        let ab = alpha * bdata[bcol + p]
        if ab != 0.0 {
          let acol = p * anrows
          for r in 0..<=c {
            ydata[ycol + r] += adata[acol + r] * ab
          }
        }
      }
      c += 1
    }
  } else {
    // ta == true: triu(A^T * B) — both columns of A and B are stride-1!
    let mut c = 0
    while c + 3 < n {
      if (c & 15) == 0 && budget.is_expired() {
        return
      }
      let y0 = c * n
      let y1 = y0 + n
      let y2 = y1 + n
      let y3 = y2 + n
      let b0 = c * bnrows
      let b1 = b0 + bnrows
      let b2 = b1 + bnrows
      let b3 = b2 + bnrows
      let mut r = 0
      while r + 3 <= c {
        let a0 = r * anrows
        let a1 = a0 + anrows
        let a2 = a1 + anrows
        let a3 = a2 + anrows
        let mut s00 = 0.0
        let mut s10 = 0.0
        let mut s20 = 0.0
        let mut s30 = 0.0
        let mut s01 = 0.0
        let mut s11 = 0.0
        let mut s21 = 0.0
        let mut s31 = 0.0
        let mut s02 = 0.0
        let mut s12 = 0.0
        let mut s22 = 0.0
        let mut s32 = 0.0
        let mut s03 = 0.0
        let mut s13 = 0.0
        let mut s23 = 0.0
        let mut s33 = 0.0
        for p in 0..<k {
          let u0 = adata[a0 + p]
          let u1 = adata[a1 + p]
          let u2 = adata[a2 + p]
          let u3 = adata[a3 + p]
          let v0 = bdata[b0 + p]
          let v1 = bdata[b1 + p]
          let v2 = bdata[b2 + p]
          let v3 = bdata[b3 + p]
          s00 += u0 * v0
          s10 += u1 * v0
          s20 += u2 * v0
          s30 += u3 * v0
          s01 += u0 * v1
          s11 += u1 * v1
          s21 += u2 * v1
          s31 += u3 * v1
          s02 += u0 * v2
          s12 += u1 * v2
          s22 += u2 * v2
          s32 += u3 * v2
          s03 += u0 * v3
          s13 += u1 * v3
          s23 += u2 * v3
          s33 += u3 * v3
        }
        ydata[y0 + r] += alpha * s00
        ydata[y0 + r + 1] += alpha * s10
        ydata[y0 + r + 2] += alpha * s20
        ydata[y0 + r + 3] += alpha * s30
        ydata[y1 + r] += alpha * s01
        ydata[y1 + r + 1] += alpha * s11
        ydata[y1 + r + 2] += alpha * s21
        ydata[y1 + r + 3] += alpha * s31
        ydata[y2 + r] += alpha * s02
        ydata[y2 + r + 1] += alpha * s12
        ydata[y2 + r + 2] += alpha * s22
        ydata[y2 + r + 3] += alpha * s32
        ydata[y3 + r] += alpha * s03
        ydata[y3 + r + 1] += alpha * s13
        ydata[y3 + r + 2] += alpha * s23
        ydata[y3 + r + 3] += alpha * s33
        r += 4
      }
      while r <= c {
        let acol = r * anrows
        let mut s0 = 0.0
        let mut s1 = 0.0
        let mut s2 = 0.0
        let mut s3 = 0.0
        for p in 0..<k {
          let ap = adata[acol + p]
          s0 += ap * bdata[b0 + p]
          s1 += ap * bdata[b1 + p]
          s2 += ap * bdata[b2 + p]
          s3 += ap * bdata[b3 + p]
        }
        ydata[y0 + r] += alpha * s0
        ydata[y1 + r] += alpha * s1
        ydata[y2 + r] += alpha * s2
        ydata[y3 + r] += alpha * s3
        r += 1
      }
      for cc in (c + 1)..<(c + 4) {
        let ycc = cc * n
        let bcc = cc * bnrows
        for rr in (c + 1)..<=cc {
          let arr = rr * anrows
          let mut sum = 0.0
          for p in 0..<k {
            sum += adata[arr + p] * bdata[bcc + p]
          }
          ydata[ycc + rr] += alpha * sum
        }
      }
      c += 4
    }
    while c < n {
      let ycol = c * n
      let bcol = c * bnrows
      for r in 0..<=c {
        let acol = r * anrows
        let mut sum = 0.0
        for p in 0..<k {
          sum += adata[acol + p] * bdata[bcol + p]
        }
        ydata[ycol + r] += alpha * sum
      }
      c += 1
    }
  }
}

///|

///|
/// Specialized lower-triangular product `self = L2^T * L1` where both `l2` and `l1`
/// are n x n lower-triangular matrices (skips all upper-triangle zeros, 3x fewer flops,
/// 4x4 register-blocked dot products!).
fn DenseMat::mul_lt_l(
  self : DenseMat,
  l2 : DenseMat,
  l1 : DenseMat,
  budget~ : TimeBudget = TimeBudget::unlimited(),
) -> Unit {
  if budget.is_expired() {
    return
  }
  let n = self.nrows
  let ydata = self.data
  let a = l2.data
  let b = l1.data
  let mut c = 0
  while c + 3 < n {
    if (c & 15) == 0 && budget.is_expired() {
      return
    }
    let y0 = c * n
    let y1 = y0 + n
    let y2 = y1 + n
    let y3 = y2 + n
    let b0 = c * n
    let b1 = b0 + n
    let b2 = b1 + n
    let b3 = b2 + n
    for r in 0..<n {
      let ar = r * n
      let p_start = if r > c + 3 { r } else { c + 3 }
      // Handle small prefix where columns c..c+3 start before p_start
      let mut s0 = 0.0
      let mut s1 = 0.0
      let mut s2 = 0.0
      let mut s3 = 0.0
      if r <= c {
        s0 += a[ar + c] * b[b0 + c]
      }
      if r <= c + 1 {
        s0 += a[ar + c + 1] * b[b0 + c + 1]
        s1 += a[ar + c + 1] * b[b1 + c + 1]
      }
      if r <= c + 2 {
        s0 += a[ar + c + 2] * b[b0 + c + 2]
        s1 += a[ar + c + 2] * b[b1 + c + 2]
        s2 += a[ar + c + 2] * b[b2 + c + 2]
      }
      let mut p = p_start
      let p4 = n - ((n - p_start) & 3)
      while p < p4 {
        let a0 = a[ar + p]
        let a1 = a[ar + p + 1]
        let a2 = a[ar + p + 2]
        let a3 = a[ar + p + 3]
        s0 += a0 * b[b0 + p] +
          a1 * b[b0 + p + 1] +
          a2 * b[b0 + p + 2] +
          a3 * b[b0 + p + 3]
        s1 += a0 * b[b1 + p] +
          a1 * b[b1 + p + 1] +
          a2 * b[b1 + p + 2] +
          a3 * b[b1 + p + 3]
        s2 += a0 * b[b2 + p] +
          a1 * b[b2 + p + 1] +
          a2 * b[b2 + p + 2] +
          a3 * b[b2 + p + 3]
        s3 += a0 * b[b3 + p] +
          a1 * b[b3 + p + 1] +
          a2 * b[b3 + p + 2] +
          a3 * b[b3 + p + 3]
        p += 4
      }
      while p < n {
        let ap = a[ar + p]
        s0 += ap * b[b0 + p]
        s1 += ap * b[b1 + p]
        s2 += ap * b[b2 + p]
        s3 += ap * b[b3 + p]
        p += 1
      }
      ydata[y0 + r] = s0
      ydata[y1 + r] = s1
      ydata[y2 + r] = s2
      ydata[y3 + r] = s3
    }
    c += 4
  }
  while c < n {
    let yc = c * n
    let bc = c * n
    for r in 0..<n {
      let ar = r * n
      let p_start = if r > c { r } else { c }
      let mut sum = 0.0
      for p in p_start..<n {
        sum += a[ar + p] * b[bc + p]
      }
      ydata[yc + r] = sum
    }
    c += 1
  }
}

///|
/// Specialized lower-triangular left product `self = L * B` where `L` is n x n
/// lower-triangular (2x fewer flops, 4x4 L1-tiled register blocking!).
fn DenseMat::mul_l_mat(
  self : DenseMat,
  l : DenseMat,
  b : DenseMat,
  budget~ : TimeBudget = TimeBudget::unlimited(),
) -> Unit {
  if budget.is_expired() {
    return
  }
  let n = self.nrows
  let ydata = self.data
  let ldata = l.data
  let bdata = b.data
  for i in 0..<ydata.length() {
    ydata[i] = 0.0
  }
  let mut c = 0
  while c + 3 < n {
    if (c & 15) == 0 && budget.is_expired() {
      return
    }
    let y0 = c * n
    let y1 = y0 + n
    let y2 = y1 + n
    let y3 = y2 + n
    let b0 = c * n
    let b1 = b0 + n
    let b2 = b1 + n
    let b3 = b2 + n
    let mut r0 = 0
    while r0 < n {
      let rend = if r0 + 64 < n { r0 + 64 } else { n }
      // All p < r0 update full strip r0..rend (4-k unrolled!)
      let mut p = 0
      while p + 3 < r0 {
        let l0 = p * n
        let l1 = l0 + n
        let l2 = l1 + n
        let l3 = l2 + n
        let x00 = bdata[b0 + p]
        let x10 = bdata[b0 + p + 1]
        let x20 = bdata[b0 + p + 2]
        let x30 = bdata[b0 + p + 3]
        let x01 = bdata[b1 + p]
        let x11 = bdata[b1 + p + 1]
        let x21 = bdata[b1 + p + 2]
        let x31 = bdata[b1 + p + 3]
        let x02 = bdata[b2 + p]
        let x12 = bdata[b2 + p + 1]
        let x22 = bdata[b2 + p + 2]
        let x32 = bdata[b2 + p + 3]
        let x03 = bdata[b3 + p]
        let x13 = bdata[b3 + p + 1]
        let x23 = bdata[b3 + p + 2]
        let x33 = bdata[b3 + p + 3]
        for r in r0..<rend {
          let lr0 = ldata[l0 + r]
          let lr1 = ldata[l1 + r]
          let lr2 = ldata[l2 + r]
          let lr3 = ldata[l3 + r]
          ydata[y0 + r] += lr0 * x00 + lr1 * x10 + lr2 * x20 + lr3 * x30
          ydata[y1 + r] += lr0 * x01 + lr1 * x11 + lr2 * x21 + lr3 * x31
          ydata[y2 + r] += lr0 * x02 + lr1 * x12 + lr2 * x22 + lr3 * x32
          ydata[y3 + r] += lr0 * x03 + lr1 * x13 + lr2 * x23 + lr3 * x33
        }
        p += 4
      }
      while p < r0 {
        let lp = p * n
        let x0 = bdata[b0 + p]
        let x1 = bdata[b1 + p]
        let x2 = bdata[b2 + p]
        let x3 = bdata[b3 + p]
        for r in r0..<rend {
          let lr = ldata[lp + r]
          ydata[y0 + r] += lr * x0
          ydata[y1 + r] += lr * x1
          ydata[y2 + r] += lr * x2
          ydata[y3 + r] += lr * x3
        }
        p += 1
      }
      // Diagonal triangle p in r0..<rend: only rows r >= p
      for p2 in r0..<rend {
        let lp = p2 * n
        let x0 = bdata[b0 + p2]
        let x1 = bdata[b1 + p2]
        let x2 = bdata[b2 + p2]
        let x3 = bdata[b3 + p2]
        for r in p2..<rend {
          let lr = ldata[lp + r]
          ydata[y0 + r] += lr * x0
          ydata[y1 + r] += lr * x1
          ydata[y2 + r] += lr * x2
          ydata[y3 + r] += lr * x3
        }
      }
      r0 = rend
    }
    c += 4
  }
  while c < n {
    let yc = c * n
    let bc = c * n
    for p in 0..<n {
      let bp = bdata[bc + p]
      if bp != 0.0 {
        let lp = p * n
        for r in p..<n {
          ydata[yc + r] += ldata[lp + r] * bp
        }
      }
    }
    c += 1
  }
}

///|
/// Cache-blocked 16x16 matrix transpose `self = src^T`.
fn DenseMat::transpose_from(self : DenseMat, src : DenseMat) -> Unit {
  let n = self.nrows
  let dst = self.data
  let s = src.data
  let mut c0 = 0
  while c0 < n {
    let cend = if c0 + 16 < n { c0 + 16 } else { n }
    let mut r0 = 0
    while r0 < n {
      let rend = if r0 + 16 < n { r0 + 16 } else { n }
      for c in c0..<cend {
        let scol = c * n
        for r in r0..<rend {
          dst[r * n + c] = s[scol + r]
        }
      }
      r0 = rend
    }
    c0 = cend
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
  budget~ : TimeBudget = TimeBudget::unlimited(),
) -> Unit {
  if budget.is_expired() {
    return
  }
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
    if (c & 15) == 0 && budget.is_expired() {
      return
    }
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
/// Full symmetric self = alpha * A^T * A (4-column register-blocked stride-1 dot products).
fn DenseMat::syrk_t_sym(
  self : DenseMat,
  a : DenseMat,
  alpha : Double,
  budget~ : TimeBudget = TimeBudget::unlimited(),
) -> Unit {
  if budget.is_expired() {
    return
  }
  let n = self.nrows
  let k = a.nrows
  let adata = a.data
  let ydata = self.data
  let k4 = k - (k & 3)
  let mut c = 0
  while c + 3 < n {
    if (c & 15) == 0 && budget.is_expired() {
      return
    }
    let ac0 = c * k
    let ac1 = ac0 + k
    let ac2 = ac1 + k
    let ac3 = ac2 + k
    let yc0 = c * n
    let yc1 = yc0 + n
    let yc2 = yc1 + n
    let yc3 = yc2 + n
    // Rows 0..<c: compute 4 output entries (r, c..c+3) per row r with 1 read of A[:, r]!
    for r in 0..<c {
      let ar = r * k
      let mut s0 = 0.0
      let mut s1 = 0.0
      let mut s2 = 0.0
      let mut s3 = 0.0
      let mut p = 0
      while p < k4 {
        let x0 = adata[ar + p]
        let x1 = adata[ar + p + 1]
        let x2 = adata[ar + p + 2]
        let x3 = adata[ar + p + 3]
        s0 += x0 * adata[ac0 + p] +
          x1 * adata[ac0 + p + 1] +
          x2 * adata[ac0 + p + 2] +
          x3 * adata[ac0 + p + 3]
        s1 += x0 * adata[ac1 + p] +
          x1 * adata[ac1 + p + 1] +
          x2 * adata[ac1 + p + 2] +
          x3 * adata[ac1 + p + 3]
        s2 += x0 * adata[ac2 + p] +
          x1 * adata[ac2 + p + 1] +
          x2 * adata[ac2 + p + 2] +
          x3 * adata[ac2 + p + 3]
        s3 += x0 * adata[ac3 + p] +
          x1 * adata[ac3 + p + 1] +
          x2 * adata[ac3 + p + 2] +
          x3 * adata[ac3 + p + 3]
        p += 4
      }
      while p < k {
        let xp = adata[ar + p]
        s0 += xp * adata[ac0 + p]
        s1 += xp * adata[ac1 + p]
        s2 += xp * adata[ac2 + p]
        s3 += xp * adata[ac3 + p]
        p += 1
      }
      let v0 = alpha * s0
      let v1 = alpha * s1
      let v2 = alpha * s2
      let v3 = alpha * s3
      let rn = r * n
      ydata[yc0 + r] = v0
      ydata[rn + c] = v0
      ydata[yc1 + r] = v1
      ydata[rn + c + 1] = v1
      ydata[yc2 + r] = v2
      ydata[rn + c + 2] = v2
      ydata[yc3 + r] = v3
      ydata[rn + c + 3] = v3
    }
    // Small 4x4 diagonal block (c..c+3, c..c+3)
    for cc in c..<(c + 4) {
      let acc = cc * k
      let ycc = cc * n
      for rr in c..<=cc {
        let arr = rr * k
        let mut s0 = 0.0
        let mut s1 = 0.0
        let mut s2 = 0.0
        let mut s3 = 0.0
        let mut p = 0
        while p < k4 {
          s0 += adata[arr + p] * adata[acc + p]
          s1 += adata[arr + p + 1] * adata[acc + p + 1]
          s2 += adata[arr + p + 2] * adata[acc + p + 2]
          s3 += adata[arr + p + 3] * adata[acc + p + 3]
          p += 4
        }
        let mut sum = s0 + s1 + s2 + s3
        while p < k {
          sum += adata[arr + p] * adata[acc + p]
          p += 1
        }
        let v = alpha * sum
        ydata[ycc + rr] = v
        ydata[rr * n + cc] = v
      }
    }
    c += 4
  }
  while c < n {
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
    c += 1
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
fn DenseCholesky::factor(
  self : DenseCholesky,
  a : DenseMat,
  budget~ : TimeBudget = TimeBudget::unlimited(),
) -> Bool {
  let n = self.n
  let ldata = self.l.data
  let adata = a.data
  for j in 0..<n {
    if (j & 7) == 0 && budget.is_expired() {
      return false
    }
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
  budget~ : TimeBudget = TimeBudget::unlimited(),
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
    if budget.is_expired() {
      return false
    }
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
        if (c & 31) == 0 && budget.is_expired() {
          return false
        }
        let c0 = c * n
        let c1 = c0 + n
        let c2 = c1 + n
        let c3 = c2 + n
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
        // L1-cache row-tiled (tile=64) 4x4 stride-1 vectorizable SYRK panel update!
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
            if a00 != 0.0 ||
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
              a33 != 0.0 {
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
/// Forward triangular solve `L * y = b` in-place on column `col` of column-major matrix `b` (n x nrhs).
fn DenseCholesky::solve_lower_col(
  self : DenseCholesky,
  b : DenseMat,
  col : Int32,
) -> Unit {
  let n = self.n
  let ldata = self.l.data
  let bdata = b.data
  let bcol = col * n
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
  check_mat : DenseMat // reusable n x n Cholesky interiority check workspace (zero per-call alloc!)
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
    check_mat: if n >= 200 {
      DenseMat::zeros(n, n)
    } else {
      DenseMat::zeros(0, 0)
    },
    e_sub: Array::make(n, 0.0),
    u_vec: Array::make(n, 0.0),
    p_vec: Array::make(n, 0.0),
    q_vec: Array::make(n, 0.0),
  }
}

///|
fn DenseEig::eigvals(
  self : DenseEig,
  a : DenseMat,
  budget~ : TimeBudget = TimeBudget::unlimited(),
) -> Unit {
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
    if (k & 3) == 0 && budget.is_expired() {
      return
    }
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
/// Symmetric eigendecomposition `A = Q * diag(lambda) * Q^T` (`tred2` + `tql2`, EISPACK).
/// Writes eigenvalues into `self.lambda` and orthonormal eigenvector columns into `vecs` (n x n).
fn DenseEig::eigh(self : DenseEig, a : DenseMat, vecs : DenseMat) -> Unit {
  let n = self.n
  if n == 0 {
    return
  }
  let adata = a.data
  let z = vecs.data
  let d = self.lambda
  let e = self.e_sub
  if n == 1 {
    d[0] = adata[0]
    z[0] = 1.0
    return
  }
  // Copy symmetrized matrix into z (column-major)
  for j in 0..<n {
    let jcol = j * n
    z[jcol + j] = adata[jcol + j]
    for i in (j + 1)..<n {
      let v = 0.5 * (adata[jcol + i] + adata[i * n + j])
      z[jcol + i] = v
      z[i * n + j] = v
    }
  }
  // Householder reduction to tridiagonal form (`tred2`, right-to-left)
  let mut i = n - 1
  while i >= 1 {
    let l = i - 1
    let mut h = 0.0
    let mut scale = 0.0
    if l > 0 {
      for k in 0..<=l {
        scale += z[k * n + i].abs()
      }
      if scale == 0.0 {
        e[i] = z[l * n + i]
      } else {
        for k in 0..<=l {
          let v = z[k * n + i] / scale
          z[k * n + i] = v
          h += v * v
        }
        let mut f = z[l * n + i]
        let g = if f >= 0.0 { -h.sqrt() } else { h.sqrt() }
        e[i] = scale * g
        h -= f * g
        z[l * n + i] = f - g
        f = 0.0
        for j in 0..<=l {
          z[i * n + j] = z[j * n + i] / h
          let mut g2 = 0.0
          for k in 0..<=j {
            g2 += z[k * n + j] * z[k * n + i]
          }
          for k in (j + 1)..<=l {
            g2 += z[j * n + k] * z[k * n + i]
          }
          e[j] = g2 / h
          f += e[j] * z[j * n + i]
        }
        let hh = f / (h + h)
        for j in 0..<=l {
          let fj = z[j * n + i]
          let gj = e[j] - hh * fj
          e[j] = gj
          for k in 0..<=j {
            z[k * n + j] -= fj * e[k] + gj * z[k * n + i]
          }
        }
      }
    } else {
      e[i] = z[l * n + i]
    }
    d[i] = h
    i -= 1
  }
  d[0] = 0.0
  e[0] = 0.0
  // Accumulate transformation matrix Q in z (column-major)
  for ii in 0..<n {
    let l = ii - 1
    if d[ii] != 0.0 {
      for j in 0..<=l {
        let mut g = 0.0
        for k in 0..<=l {
          g += z[k * n + ii] * z[j * n + k]
        }
        for k in 0..<=l {
          z[j * n + k] -= g * z[ii * n + k]
        }
      }
    }
    d[ii] = z[ii * n + ii]
    z[ii * n + ii] = 1.0
    for j in 0..<=l {
      z[ii * n + j] = 0.0
      z[j * n + ii] = 0.0
    }
  }
  // Shift subdiagonal e[1..n-1] -> e[0..n-2], e[n-1] = 0
  for k in 1..<n {
    e[k - 1] = e[k]
  }
  e[n - 1] = 0.0
  // Implicit QL with eigenvector accumulation (`tql2`)
  for l in 0..<n {
    let mut iter = 0
    while true {
      let mut m2 = l
      while m2 < n - 1 {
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
      let mut g = (d[l + 1] - d[l]) / (2.0 * e[l])
      let mut r = pythag(g, 1.0)
      g = d[m2] - d[l] + e[l] / (g + (if g >= 0.0 { r } else { -r }))
      let mut s = 1.0
      let mut c = 1.0
      let mut p = 0.0
      let mut ii = m2 - 1
      while ii >= l {
        let f = s * e[ii]
        let b = c * e[ii]
        r = pythag(f, g)
        e[ii + 1] = r
        if r == 0.0 {
          d[ii + 1] -= p
          e[m2] = 0.0
          break
        }
        s = f / r
        c = g / r
        g = d[ii + 1] - p
        r = (d[ii] - g) * s + 2.0 * c * b
        p = s * r
        d[ii + 1] = g + p
        g = c * r - b
        let c1 = (ii + 1) * n
        let c0 = ii * n
        for k in 0..<n {
          let fk = z[c1 + k]
          z[c1 + k] = s * z[c0 + k] + c * fk
          z[c0 + k] = c * z[c0 + k] - s * fk
        }
        ii -= 1
      }
      if r == 0.0 && ii >= l {
        continue
      }
      d[l] -= p
      e[l] = g
      e[m2] = 0.0
    }
  }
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
  budget~ : TimeBudget = TimeBudget::unlimited(),
) -> Double {
  let n = self.n
  if budget.is_expired() {
    return 0.0
  }
  if n < 200 {
    self.eigvals(a, budget~)
    if budget.is_expired() {
      return 0.0
    }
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
  // Quick blocked Cholesky check: if I + alpha_max * A > 0, then lambda_min > -1/alpha_max!
  let check_mat = self.check_mat
  let cdata = check_mat.data
  for j in 0..<n {
    let jcol = j * n
    for i in j..<n {
      cdata[jcol + i] = alpha_max * w[jcol + i]
    }
    cdata[jcol + j] += 1.0
  }
  if chol.factor_regularized(check_mat, false, 0.0, 0.0, budget~) {
    return alpha_max
  }
  if budget.is_expired() {
    return 0.0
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
    if budget.is_expired() {
      return 0.0
    }
    let qk_off = k * n
    // v_tmp = W * q_k (4-column unrolled SAXPY -> stride-1!)
    for i in 0..<n {
      v_tmp[i] = 0.0
    }
    let mut j = 0
    while j + 3 < n {
      let q0 = q_basis[qk_off + j]
      let q1 = q_basis[qk_off + j + 1]
      let q2 = q_basis[qk_off + j + 2]
      let q3 = q_basis[qk_off + j + 3]
      let c0 = j * n
      let c1 = c0 + n
      let c2 = c1 + n
      let c3 = c2 + n
      for i in 0..<n {
        v_tmp[i] += w[c0 + i] * q0 +
          w[c1 + i] * q1 +
          w[c2 + i] * q2 +
          w[c3 + i] * q3
      }
      j += 4
    }
    while j < n {
      let qj = q_basis[qk_off + j]
      let jcol = j * n
      for i in 0..<n {
        v_tmp[i] += w[jcol + i] * qj
      }
      j += 1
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
    if chol.factor_regularized(check_mat, false, 0.0, 0.0, budget~) {
      return safe_alpha
    }
    if budget.is_expired() {
      return 0.0
    }
  }
  // Guaranteed exact fallback (Householder + QL)
  self.eigvals(a, budget~)
  if budget.is_expired() {
    return 0.0
  }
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
  dot_buf : Array[Double]
  u_row : Array[Double]
  gc_v : Array[Double]
  gs_v : Array[Double]
  gc_u : Array[Double]
  gs_u : Array[Double]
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
    dot_buf: Array::make(n, 0.0),
    u_row: Array::make(n, 0.0),
    gc_v: Array::make(n, 0.0),
    gs_v: Array::make(n, 0.0),
    gc_u: Array::make(n, 0.0),
    gs_u: Array::make(n, 0.0),
  }
}

///|
fn DenseSVD::factor(
  self : DenseSVD,
  a : DenseMat,
  budget~ : TimeBudget = TimeBudget::unlimited(),
) -> Unit {
  let n = self.n
  if n == 0 || budget.is_expired() {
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
    if (i & 3) == 0 && budget.is_expired() {
      return
    }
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
      let inv_h = 1.0 / h
      let mut j = l
      while j + 3 < n {
        let j0 = j * n
        let j1 = j0 + n
        let j2 = j1 + n
        let j3 = j2 + n
        let mut d0 = 0.0
        let mut d1 = 0.0
        let mut d2 = 0.0
        let mut d3 = 0.0
        for k in i..<n {
          let uk = udata[icol + k]
          d0 += uk * udata[j0 + k]
          d1 += uk * udata[j1 + k]
          d2 += uk * udata[j2 + k]
          d3 += uk * udata[j3 + k]
        }
        let f0 = d0 * inv_h
        let f1 = d1 * inv_h
        let f2 = d2 * inv_h
        let f3 = d3 * inv_h
        for k in i..<n {
          let uk = udata[icol + k]
          udata[j0 + k] += f0 * uk
          udata[j1 + k] += f1 * uk
          udata[j2 + k] += f2 * uk
          udata[j3 + k] += f3 * uk
        }
        j += 4
      }
      while j < n {
        let jcol = j * n
        let mut dot = 0.0
        for k in i..<n {
          dot += udata[icol + k] * udata[jcol + k]
        }
        let fj = dot * inv_h
        for k in i..<n {
          udata[jcol + k] += fj * udata[icol + k]
        }
        j += 1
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
        let dot_buf = self.dot_buf
        for j in l..<n {
          dot_buf[j] = 0.0
        }
        // 4-column unrolled stride-1 accumulation: dot_buf[j] = sum_k A[j, k] * u[k]
        let mut k = l
        while k + 3 < n {
          let u0 = udata[k * n + i]
          let u1 = udata[(k + 1) * n + i]
          let u2 = udata[(k + 2) * n + i]
          let u3 = udata[(k + 3) * n + i]
          let c0 = k * n
          let c1 = c0 + n
          let c2 = c1 + n
          let c3 = c2 + n
          for j in l..<n {
            dot_buf[j] += udata[c0 + j] * u0 +
              udata[c1 + j] * u1 +
              udata[c2 + j] * u2 +
              udata[c3 + j] * u3
          }
          k += 4
        }
        while k < n {
          let uk = udata[k * n + i]
          if uk != 0.0 {
            let kcol = k * n
            for j in l..<n {
              dot_buf[j] += udata[kcol + j] * uk
            }
          }
          k += 1
        }
        // 4-column unrolled stride-1 rank-1 update: A[j, k] += dot_buf[j] * rv1[k]
        k = l
        while k + 3 < n {
          let r0 = rv1[k]
          let r1 = rv1[k + 1]
          let r2 = rv1[k + 2]
          let r3 = rv1[k + 3]
          let c0 = k * n
          let c1 = c0 + n
          let c2 = c1 + n
          let c3 = c2 + n
          for j in l..<n {
            let dj = dot_buf[j]
            udata[c0 + j] += dj * r0
            udata[c1 + j] += dj * r1
            udata[c2 + j] += dj * r2
            udata[c3 + j] += dj * r3
          }
          k += 4
        }
        while k < n {
          let rk = rv1[k]
          if rk != 0.0 {
            let kcol = k * n
            for j in l..<n {
              udata[kcol + j] += dot_buf[j] * rk
            }
          }
          k += 1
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
  // Stage 2: Accumulate right-hand transformations V (4-col unrolled stride-1!)
  let mut i = n - 1
  let mut l = n
  let u_row = self.u_row
  while i >= 0 {
    if (i & 3) == 0 && budget.is_expired() {
      return
    }
    if i < n - 1 {
      if g != 0.0 {
        let u_il = udata[l * n + i]
        for k in l..<n {
          u_row[k] = udata[k * n + i]
        }
        let inv_scale_g = 1.0 / (u_il * g)
        let vi_col = i * n
        for j in l..<n {
          vdata[vi_col + j] = u_row[j] * inv_scale_g
        }
        let mut j = l
        while j + 3 < n {
          let j0 = j * n
          let j1 = j0 + n
          let j2 = j1 + n
          let j3 = j2 + n
          let mut d0 = 0.0
          let mut d1 = 0.0
          let mut d2 = 0.0
          let mut d3 = 0.0
          for k in l..<n {
            let uk = u_row[k]
            d0 += uk * vdata[j0 + k]
            d1 += uk * vdata[j1 + k]
            d2 += uk * vdata[j2 + k]
            d3 += uk * vdata[j3 + k]
          }
          for k in l..<n {
            let vk = vdata[vi_col + k]
            vdata[j0 + k] += d0 * vk
            vdata[j1 + k] += d1 * vk
            vdata[j2 + k] += d2 * vk
            vdata[j3 + k] += d3 * vk
          }
          j += 4
        }
        while j < n {
          let jcol = j * n
          let mut dot = 0.0
          for k in l..<n {
            dot += u_row[k] * vdata[jcol + k]
          }
          for k in l..<n {
            vdata[jcol + k] += dot * vdata[vi_col + k]
          }
          j += 1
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
  // Stage 3: Accumulate left-hand transformations U (4-col unrolled stride-1!)
  i = n - 1
  while i >= 0 {
    if (i & 3) == 0 && budget.is_expired() {
      return
    }
    l = i + 1
    let gi = w[i]
    let icol = i * n
    for j in l..<n {
      udata[j * n + i] = 0.0
    }
    if gi != 0.0 {
      let inv_g = 1.0 / gi
      let inv_ug = inv_g / udata[icol + i]
      let mut j = l
      while j + 3 < n {
        let j0 = j * n
        let j1 = j0 + n
        let j2 = j1 + n
        let j3 = j2 + n
        let mut d0 = 0.0
        let mut d1 = 0.0
        let mut d2 = 0.0
        let mut d3 = 0.0
        for k in l..<n {
          let uk = udata[icol + k]
          d0 += uk * udata[j0 + k]
          d1 += uk * udata[j1 + k]
          d2 += uk * udata[j2 + k]
          d3 += uk * udata[j3 + k]
        }
        let f0 = d0 * inv_ug
        let f1 = d1 * inv_ug
        let f2 = d2 * inv_ug
        let f3 = d3 * inv_ug
        for k in i..<n {
          let uk = udata[icol + k]
          udata[j0 + k] += f0 * uk
          udata[j1 + k] += f1 * uk
          udata[j2 + k] += f2 * uk
          udata[j3 + k] += f3 * uk
        }
        j += 4
      }
      while j < n {
        let jcol = j * n
        let mut dot = 0.0
        for k in l..<n {
          dot += udata[icol + k] * udata[jcol + k]
        }
        let f = dot * inv_ug
        for k in i..<n {
          udata[jcol + k] += f * udata[icol + k]
        }
        j += 1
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
      if budget.is_expired() {
        return
      }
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
      let gc_v = self.gc_v
      let gs_v = self.gs_v
      let gc_u = self.gc_u
      let gs_u = self.gs_u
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
        gc_v[j] = c
        gs_v[j] = s
        f = x * c + gi * s
        gi = gi * c - x * s
        h = y * s
        y *= c
        z = pythag(f, h)
        w[j] = z
        if z != 0.0 {
          let inv_z = 1.0 / z
          c = f * inv_z
          s = h * inv_z
        }
        gc_u[j] = c
        gs_u[j] = s
        f = c * gi + s * y
        x = c * y - s * gi
      }
      // L1-cache-blocked (64-row strips) Givens rotation sweeps on V and U!
      // Keeps active column strips resident in L1 cache across the entire bulge chase
      // (bit-for-bit identical floating-point operations, 4-6x faster at d=300..1000!).
      let mut r0 = 0
      while r0 < n {
        let rend = if r0 + 64 < n { r0 + 64 } else { n }
        let r4 = r0 + ((rend - r0) & -4)
        for j in split_l..<=nm {
          let cv = gc_v[j]
          let sv = gs_v[j]
          let jcol = j * n
          let iicol = jcol + n
          let mut jj = r0
          while jj < r4 {
            let x0 = vdata[jcol + jj]
            let z0 = vdata[iicol + jj]
            vdata[jcol + jj] = x0 * cv + z0 * sv
            vdata[iicol + jj] = z0 * cv - x0 * sv
            let x1 = vdata[jcol + jj + 1]
            let z1 = vdata[iicol + jj + 1]
            vdata[jcol + jj + 1] = x1 * cv + z1 * sv
            vdata[iicol + jj + 1] = z1 * cv - x1 * sv
            let x2 = vdata[jcol + jj + 2]
            let z2 = vdata[iicol + jj + 2]
            vdata[jcol + jj + 2] = x2 * cv + z2 * sv
            vdata[iicol + jj + 2] = z2 * cv - x2 * sv
            let x3 = vdata[jcol + jj + 3]
            let z3 = vdata[iicol + jj + 3]
            vdata[jcol + jj + 3] = x3 * cv + z3 * sv
            vdata[iicol + jj + 3] = z3 * cv - x3 * sv
            jj += 4
          }
          while jj < rend {
            let vx = vdata[jcol + jj]
            let vz = vdata[iicol + jj]
            vdata[jcol + jj] = vx * cv + vz * sv
            vdata[iicol + jj] = vz * cv - vx * sv
            jj += 1
          }
        }
        for j in split_l..<=nm {
          let cu = gc_u[j]
          let su = gs_u[j]
          let jcol = j * n
          let iicol = jcol + n
          let mut jj = r0
          while jj < r4 {
            let x0 = udata[jcol + jj]
            let z0 = udata[iicol + jj]
            udata[jcol + jj] = x0 * cu + z0 * su
            udata[iicol + jj] = z0 * cu - x0 * su
            let x1 = udata[jcol + jj + 1]
            let z1 = udata[iicol + jj + 1]
            udata[jcol + jj + 1] = x1 * cu + z1 * su
            udata[iicol + jj + 1] = z1 * cu - x1 * su
            let x2 = udata[jcol + jj + 2]
            let z2 = udata[iicol + jj + 2]
            udata[jcol + jj + 2] = x2 * cu + z2 * su
            udata[iicol + jj + 2] = z2 * cu - x2 * su
            let x3 = udata[jcol + jj + 3]
            let z3 = udata[iicol + jj + 3]
            udata[jcol + jj + 3] = x3 * cu + z3 * su
            udata[iicol + jj + 3] = z3 * cu - x3 * su
            jj += 4
          }
          while jj < rend {
            let ux = udata[jcol + jj]
            let uz = udata[iicol + jj]
            udata[jcol + jj] = ux * cu + uz * su
            udata[iicol + jj] = uz * cu - ux * su
            jj += 1
          }
        }
        r0 = rend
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
