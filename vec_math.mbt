///|
/// Mutable zero-copy array slice and scalar/vector math utilities for Clarabel.

///|
struct MutSlice[T] {
  data : Array[T]
  off : Int32
  len : Int32
}

///|
fn[T] MutSlice::from_array(arr : Array[T]) -> MutSlice[T] {
  { data: arr, off: 0, len: arr.length(), }
}

///|
fn[T] MutSlice::sub(
  self : MutSlice[T],
  start : Int32,
  end : Int32,
) -> MutSlice[T] {
  { data: self.data, off: self.off + start, len: end - start, }
}

///|
#alias("_[_]")
fn[T] MutSlice::at(self : MutSlice[T], i : Int32) -> T {
  self.data[self.off + i]
}

///|
#alias("_[_]=_")
fn[T] MutSlice::set(self : MutSlice[T], i : Int32, v : T) -> Unit {
  self.data[self.off + i] = v
}

///|
fn[T] MutSlice::length(self : MutSlice[T]) -> Int32 {
  self.len
}

///|
pub fn clip(x : Double, min_v : Double, max_v : Double) -> Double {
  if x < min_v {
    min_v
  } else if x > max_v {
    max_v
  } else {
    x
  }
}

///|
pub fn logsafe(x : Double) -> Double {
  if x <= 0.0 {
    @double.neg_infinity
  } else {
    @math.ln(x)
  }
}

///|
pub fn triangular_number(k : Int32) -> Int32 {
  (k * (k + 1)) >> 1
}

///|
pub fn triangular_index(k : Int32) -> Int32 {
  (k * (k + 3)) >> 1
}

///|
fn slice_dot(a : MutSlice[Double], b : MutSlice[Double]) -> Double {
  let ad = a.data
  let bd = b.data
  let aoff = a.off
  let boff = b.off
  let mut sum = 0.0
  for i in 0..<a.len {
    sum += ad[aoff + i] * bd[boff + i]
  }
  sum
}

///|
pub fn vec_dot(a : ArrayView[Double], b : ArrayView[Double]) -> Double {
  let mut sum = 0.0
  for i in 0..<a.length() {
    sum += a[i] * b[i]
  }
  sum
}

///|
pub fn vec_dot_shifted(
  z : ArrayView[Double],
  s : ArrayView[Double],
  dz : ArrayView[Double],
  ds : ArrayView[Double],
  alpha : Double,
) -> Double {
  let mut sum = 0.0
  for i in 0..<z.length() {
    sum += (z[i] + alpha * dz[i]) * (s[i] + alpha * ds[i])
  }
  sum
}

///|
pub fn vec_sum(a : ArrayView[Double]) -> Double {
  let mut sum = 0.0
  for i in 0..<a.length() {
    sum += a[i]
  }
  sum
}

///|
fn slice_sum(a : MutSlice[Double]) -> Double {
  let ad = a.data
  let aoff = a.off
  let mut sum = 0.0
  for i in 0..<a.len {
    sum += ad[aoff + i]
  }
  sum
}

///|
pub fn vec_sumsq(a : ArrayView[Double]) -> Double {
  let mut sum = 0.0
  for i in 0..<a.length() {
    let v = a[i]
    sum += v * v
  }
  sum
}

///|
fn slice_sumsq(a : MutSlice[Double]) -> Double {
  let ad = a.data
  let aoff = a.off
  let mut sum = 0.0
  for i in 0..<a.len {
    let v = ad[aoff + i]
    sum += v * v
  }
  sum
}

///|
pub fn vec_norm(a : ArrayView[Double]) -> Double {
  vec_sumsq(a).sqrt()
}

///|
fn slice_norm(a : MutSlice[Double]) -> Double {
  slice_sumsq(a).sqrt()
}

///|
fn slice_norm_shifted(
  a : MutSlice[Double],
  da : MutSlice[Double],
  alpha : Double,
) -> Double {
  let ad = a.data
  let dad = da.data
  let aoff = a.off
  let daoff = da.off
  let mut sum = 0.0
  for i in 0..<a.len {
    let v = ad[aoff + i] + alpha * dad[daoff + i]
    sum += v * v
  }
  sum.sqrt()
}

///|
pub fn vec_norm_inf(a : ArrayView[Double]) -> Double {
  let mut m = 0.0
  for i in 0..<a.length() {
    let v = a[i].abs()
    if v > m {
      m = v
    }
  }
  m
}

///|
pub fn vec_norm_scaled(a : ArrayView[Double], s : ArrayView[Double]) -> Double {
  let mut sum = 0.0
  for i in 0..<a.length() {
    let v = a[i] * s[i]
    sum += v * v
  }
  sum.sqrt()
}

///|
pub fn vec_norm_inf_scaled(
  a : ArrayView[Double],
  s : ArrayView[Double],
) -> Double {
  let mut m = 0.0
  for i in 0..<a.length() {
    let v = (a[i] * s[i]).abs()
    if v > m {
      m = v
    }
  }
  m
}

///|
pub fn vec_minimum(a : ArrayView[Double]) -> Double {
  if a.length() == 0 {
    return @double.infinity
  }
  let mut m = a[0]
  for i in 1..<a.length() {
    if a[i] < m {
      m = a[i]
    }
  }
  m
}

///|
fn slice_minimum(a : MutSlice[Double]) -> Double {
  if a.len == 0 {
    return @double.infinity
  }
  let mut m = a[0]
  for i in 1..<a.len {
    if a[i] < m {
      m = a[i]
    }
  }
  m
}

///|
pub fn vec_maximum(a : ArrayView[Double]) -> Double {
  if a.length() == 0 {
    return @double.neg_infinity
  }
  let mut m = a[0]
  for i in 1..<a.length() {
    if a[i] > m {
      m = a[i]
    }
  }
  m
}

///|
pub fn vec_mean(a : ArrayView[Double]) -> Double {
  if a.length() == 0 {
    0.0
  } else {
    vec_sum(a) / a.length().to_double()
  }
}

///|
fn slice_mean(a : MutSlice[Double]) -> Double {
  if a.len == 0 {
    0.0
  } else {
    slice_sum(a) / a.len.to_double()
  }
}

///|
pub fn vec_dist(a : ArrayView[Double], b : ArrayView[Double]) -> Double {
  let mut sum = 0.0
  for i in 0..<a.length() {
    let d = a[i] - b[i]
    sum += d * d
  }
  sum.sqrt()
}

///|
fn slice_fill(a : MutSlice[Double], v : Double) -> Unit {
  let ad = a.data
  let aoff = a.off
  for i in 0..<a.len {
    ad[aoff + i] = v
  }
}

///|
fn slice_copy_from(dst : MutSlice[Double], src : MutSlice[Double]) -> Unit {
  let dd = dst.data
  let sd = src.data
  let doff = dst.off
  let soff = src.off
  for i in 0..<dst.len {
    dd[doff + i] = sd[soff + i]
  }
}

///|
fn slice_scale(a : MutSlice[Double], c : Double) -> Unit {
  let ad = a.data
  let aoff = a.off
  for i in 0..<a.len {
    ad[aoff + i] *= c
  }
}

///|
fn slice_negate(a : MutSlice[Double]) -> Unit {
  let ad = a.data
  let aoff = a.off
  for i in 0..<a.len {
    ad[aoff + i] = -ad[aoff + i]
  }
}

///|
fn slice_translate(a : MutSlice[Double], c : Double) -> Unit {
  let ad = a.data
  let aoff = a.off
  for i in 0..<a.len {
    ad[aoff + i] += c
  }
}

///|
fn slice_recip(a : MutSlice[Double]) -> Unit {
  let ad = a.data
  let aoff = a.off
  for i in 0..<a.len {
    ad[aoff + i] = 1.0 / ad[aoff + i]
  }
}

///|
fn slice_hadamard(y : MutSlice[Double], x : MutSlice[Double]) -> Unit {
  let yd = y.data
  let xd = x.data
  let yoff = y.off
  let xoff = x.off
  for i in 0..<y.len {
    yd[yoff + i] *= xd[xoff + i]
  }
}

///|
fn slice_axpby(
  y : MutSlice[Double],
  a : Double,
  x : MutSlice[Double],
  b : Double,
) -> Unit {
  let yd = y.data
  let xd = x.data
  let yoff = y.off
  let xoff = x.off
  for i in 0..<y.len {
    yd[yoff + i] = a * xd[xoff + i] + b * yd[yoff + i]
  }
}

///|
fn slice_waxpby(
  w : MutSlice[Double],
  a : Double,
  x : MutSlice[Double],
  b : Double,
  y : MutSlice[Double],
) -> Unit {
  let wd = w.data
  let xd = x.data
  let yd = y.data
  let woff = w.off
  let xoff = x.off
  let yoff = y.off
  for i in 0..<w.len {
    wd[woff + i] = a * xd[xoff + i] + b * yd[yoff + i]
  }
}

///|
pub fn vec_is_finite(a : ArrayView[Double]) -> Bool {
  for i in 0..<a.length() {
    if !a[i].is_finite() {
      return false
    }
  }
  true
}
