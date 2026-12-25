///|
/// Compressed Sparse Column (CSC) matrix type and sparse linear algebra operations.

///|
#derive(Eq, Debug)
pub(all) struct CscMatrix {
  m : Int32
  n : Int32
  colptr : Array[Int32]
  rowval : Array[Int32]
  nzval : Array[Double]
}

///|
pub fn CscMatrix::new(
  m : Int32,
  n : Int32,
  colptr : Array[Int32],
  rowval : Array[Int32],
  nzval : Array[Double],
) -> CscMatrix {
  if colptr.length() != n + 1 ||
    rowval.length() != nzval.length() ||
    colptr[n] != rowval.length() {
    abort("CscMatrix::new dimension mismatch")
  }
  { m, n, colptr, rowval, nzval, }
}

///|
pub fn CscMatrix::spalloc(m : Int32, n : Int32, nnz : Int32) -> CscMatrix {
  let colptr = Array::make(n + 1, 0)
  colptr[n] = nnz
  let rowval = Array::make(nnz, 0)
  let nzval = Array::make(nnz, 0.0)
  { m, n, colptr, rowval, nzval, }
}

///|
pub fn CscMatrix::zeros(m : Int32, n : Int32) -> CscMatrix {
  CscMatrix::spalloc(m, n, 0)
}

///|
pub fn CscMatrix::identity(n : Int32) -> CscMatrix {
  let colptr = Array::makei(n + 1, fn(i) { i })
  let rowval = Array::makei(n, fn(i) { i })
  let nzval = Array::make(n, 1.0)
  { m: n, n, colptr, rowval, nzval, }
}

///|
pub fn CscMatrix::from_dense(rows : Array[Array[Double]]) -> CscMatrix {
  let m = rows.length()
  let n = if m == 0 { 0 } else { rows[0].length() }
  let colptr = Array::make(n + 1, 0)
  let rowval : Array[Int32] = []
  let nzval : Array[Double] = []
  for c in 0..<n {
    for r in 0..<m {
      let v = rows[r][c]
      if v != 0.0 {
        rowval.push(r)
        nzval.push(v)
      }
    }
    colptr[c + 1] = nzval.length()
  }
  { m, n, colptr, rowval, nzval, }
}

///|
pub fn CscMatrix::new_from_triplets(
  m : Int32,
  n : Int32,
  rows : Array[Int32],
  cols : Array[Int32],
  vals : Array[Double],
) -> CscMatrix {
  let nnz = vals.length()
  if rows.length() != nnz || cols.length() != nnz {
    abort("CscMatrix::new_from_triplets dimension mismatch")
  }
  let idx = Array::makei(nnz, fn(i) { i })
  idx.sort_by(fn(a, b) {
    if cols[a] != cols[b] {
      cols[a].compare(cols[b])
    } else {
      rows[a].compare(rows[b])
    }
  })
  let colptr = Array::make(n + 1, 0)
  let rowval : Array[Int32] = []
  let nzval : Array[Double] = []
  for k in 0..<nnz {
    let i = idx[k]
    let r = rows[i]
    let c = cols[i]
    let v = vals[i]
    if r < 0 || r >= m || c < 0 || c >= n {
      abort("CscMatrix::new_from_triplets index out of bounds")
    }
    if rowval.length() > colptr[c] && rowval[rowval.length() - 1] == r {
      nzval[nzval.length() - 1] += v
    } else {
      rowval.push(r)
      nzval.push(v)
    }
    colptr[c + 1] = rowval.length()
  }
  for c in 0..<n {
    if colptr[c + 1] < colptr[c] {
      colptr[c + 1] = colptr[c]
    }
  }
  { m, n, colptr, rowval, nzval, }
}

///|
pub fn CscMatrix::copy(self : CscMatrix) -> CscMatrix {
  {
    m: self.m,
    n: self.n,
    colptr: self.colptr.copy(),
    rowval: self.rowval.copy(),
    nzval: self.nzval.copy(),
  }
}

///|
pub fn CscMatrix::nrows(self : CscMatrix) -> Int32 {
  self.m
}

///|
pub fn CscMatrix::ncols(self : CscMatrix) -> Int32 {
  self.n
}

///|
pub fn CscMatrix::nnz(self : CscMatrix) -> Int32 {
  self.colptr[self.n]
}

///|
pub fn CscMatrix::is_square(self : CscMatrix) -> Bool {
  self.m == self.n
}

///|
pub fn CscMatrix::check_format(
  self : CscMatrix,
) -> Unit raise SparseFormatError {
  if self.colptr.length() != self.n + 1 {
    raise SparseFormatError::BadColPtr
  }
  if self.rowval.length() != self.nzval.length() ||
    self.colptr[self.n] != self.rowval.length() {
    raise SparseFormatError::BadNzVal
  }
  if self.colptr[0] != 0 {
    raise SparseFormatError::BadColPtr
  }
  for c in 0..<self.n {
    let start = self.colptr[c]
    let stop = self.colptr[c + 1]
    if stop < start || stop > self.rowval.length() {
      raise SparseFormatError::BadColPtr
    }
    let mut prev = -1
    for j in start..<stop {
      let r = self.rowval[j]
      if r < 0 || r >= self.m || r <= prev {
        raise SparseFormatError::BadRowVal
      }
      prev = r
    }
  }
}

///|
pub fn CscMatrix::check_equal_sparsity(
  self : CscMatrix,
  other : CscMatrix,
) -> Unit raise SparseFormatError {
  if self.m != other.m ||
    self.n != other.n ||
    self.colptr.length() != other.colptr.length() ||
    self.rowval.length() != other.rowval.length() {
    raise SparseFormatError::IncompatibleDimension
  }
  for i in 0..<self.colptr.length() {
    if self.colptr[i] != other.colptr[i] {
      raise SparseFormatError::BadColPtr
    }
  }
  for i in 0..<self.rowval.length() {
    if self.rowval[i] != other.rowval[i] {
      raise SparseFormatError::BadRowVal
    }
  }
}

///|
pub fn CscMatrix::is_triu(self : CscMatrix) -> Bool {
  if !self.is_square() {
    return false
  }
  for col in 0..<self.n {
    for j in self.colptr[col]..<self.colptr[col + 1] {
      if self.rowval[j] > col {
        return false
      }
    }
  }
  true
}

///|
pub fn CscMatrix::to_triu(self : CscMatrix) -> CscMatrix {
  if !self.is_square() {
    abort("CscMatrix::to_triu requires square matrix")
  }
  let colptr = Array::make(self.n + 1, 0)
  let rowval : Array[Int32] = []
  let nzval : Array[Double] = []
  for col in 0..<self.n {
    for j in self.colptr[col]..<self.colptr[col + 1] {
      if self.rowval[j] <= col {
        rowval.push(self.rowval[j])
        nzval.push(self.nzval[j])
      }
    }
    colptr[col + 1] = rowval.length()
  }
  { m: self.m, n: self.n, colptr, rowval, nzval, }
}

///|
pub fn CscMatrix::dropzeros(self : CscMatrix) -> Int32 {
  let mut write_idx = 0
  let mut first = 0
  let total = self.nzval.length()
  for col in 0..<self.n {
    let last = self.colptr[col + 1]
    for read_idx in first..<last {
      let val = self.nzval[read_idx]
      let row = self.rowval[read_idx]
      if val != 0.0 {
        if write_idx != read_idx {
          self.nzval[write_idx] = val
          self.rowval[write_idx] = row
        }
        write_idx += 1
      }
    }
    first = last
    self.colptr[col + 1] = write_idx
  }
  let dropped = total - write_idx
  while self.rowval.length() > write_idx {
    ignore(self.rowval.pop())
    ignore(self.nzval.pop())
  }
  dropped
}

///|
pub fn CscMatrix::scale(self : CscMatrix, c : Double) -> Unit {
  slice_scale(MutSlice::from_array(self.nzval), c)
}

///|
pub fn CscMatrix::negate(self : CscMatrix) -> Unit {
  slice_negate(MutSlice::from_array(self.nzval))
}

///|
pub fn CscMatrix::lscale(self : CscMatrix, l : ArrayView[Double]) -> Unit {
  for j in 0..<self.nzval.length() {
    self.nzval[j] *= l[self.rowval[j]]
  }
}

///|
pub fn CscMatrix::rscale(self : CscMatrix, r : ArrayView[Double]) -> Unit {
  for col in 0..<self.n {
    let rc = r[col]
    for j in self.colptr[col]..<self.colptr[col + 1] {
      self.nzval[j] *= rc
    }
  }
}

///|
pub fn CscMatrix::lrscale(
  self : CscMatrix,
  l : ArrayView[Double],
  r : ArrayView[Double],
) -> Unit {
  for col in 0..<self.n {
    let rc = r[col]
    for j in self.colptr[col]..<self.colptr[col + 1] {
      self.nzval[j] *= l[self.rowval[j]] * rc
    }
  }
}

///|
pub fn CscMatrix::t(self : CscMatrix) -> CscMatrix {
  let nnz = self.nnz()
  let out = CscMatrix::spalloc(self.n, self.m, nnz)
  let counts = Array::make(self.m, 0)
  for j in 0..<nnz {
    counts[self.rowval[j]] += 1
  }
  out.colptr[0] = 0
  for i in 0..<self.m {
    out.colptr[i + 1] = out.colptr[i] + counts[i]
  }
  let cursors = out.colptr[0:self.m].to_owned()
  for col in 0..<self.n {
    for j in self.colptr[col]..<self.colptr[col + 1] {
      let row = self.rowval[j]
      let dest = cursors[row]
      out.rowval[dest] = col
      out.nzval[dest] = self.nzval[j]
      cursors[row] = dest + 1
    }
  }
  out
}

///|
pub fn CscMatrix::vcat(
  a : CscMatrix,
  b : CscMatrix,
) -> CscMatrix raise SparseFormatError {
  if a.n != b.n {
    raise SparseFormatError::IncompatibleDimension
  }
  let m = a.m + b.m
  let n = a.n
  let nnz = a.nnz() + b.nnz()
  let colptr = Array::make(n + 1, 0)
  let rowval = Array::make(nnz, 0)
  let nzval = Array::make(nnz, 0.0)
  let mut idx = 0
  for col in 0..<n {
    for j in a.colptr[col]..<a.colptr[col + 1] {
      rowval[idx] = a.rowval[j]
      nzval[idx] = a.nzval[j]
      idx += 1
    }
    for j in b.colptr[col]..<b.colptr[col + 1] {
      rowval[idx] = b.rowval[j] + a.m
      nzval[idx] = b.nzval[j]
      idx += 1
    }
    colptr[col + 1] = idx
  }
  { m, n, colptr, rowval, nzval, }
}

///|
pub fn CscMatrix::hcat(
  a : CscMatrix,
  b : CscMatrix,
) -> CscMatrix raise SparseFormatError {
  if a.m != b.m {
    raise SparseFormatError::IncompatibleDimension
  }
  let m = a.m
  let n = a.n + b.n
  let colptr = Array::make(n + 1, 0)
  for col in 0..<=a.n {
    colptr[col] = a.colptr[col]
  }
  let off = a.nnz()
  for col in 1..<=b.n {
    colptr[a.n + col] = off + b.colptr[col]
  }
  let rowval : Array[Int32] = []
  rowval.append(a.rowval[:])
  rowval.append(b.rowval[:])
  let nzval : Array[Double] = []
  nzval.append(a.nzval[:])
  nzval.append(b.nzval[:])
  { m, n, colptr, rowval, nzval, }
}

///|
pub fn CscMatrix::select_rows(
  self : CscMatrix,
  keep : ArrayView[Bool],
) -> CscMatrix {
  let rowmap = Array::make(self.m, -1)
  let mut mnew = 0
  for i in 0..<self.m {
    if keep[i] {
      rowmap[i] = mnew
      mnew += 1
    }
  }
  let colptr = Array::make(self.n + 1, 0)
  let rowval : Array[Int32] = []
  let nzval : Array[Double] = []
  for col in 0..<self.n {
    for j in self.colptr[col]..<self.colptr[col + 1] {
      let r = self.rowval[j]
      if keep[r] {
        rowval.push(rowmap[r])
        nzval.push(self.nzval[j])
      }
    }
    colptr[col + 1] = rowval.length()
  }
  { m: mnew, n: self.n, colptr, rowval, nzval, }
}

///|
/// y = a * A * x + b * y
pub fn CscMatrix::gemv(
  self : CscMatrix,
  y : Array[Double],
  x : ArrayView[Double],
  a : Double,
  b : Double,
) -> Unit {
  let m = y.length()
  if b == 0.0 {
    for i in 0..<m {
      y[i] = 0.0
    }
  } else if b != 1.0 {
    for i in 0..<m {
      y[i] *= b
    }
  }
  let colptr = self.colptr
  let rowval = self.rowval
  let nzval = self.nzval
  for col in 0..<self.n {
    let xj = x[col]
    if xj != 0.0 {
      let axj = a * xj
      let start = colptr[col]
      let stop = colptr[col + 1]
      for j in start..<stop {
        y[rowval[j]] += nzval[j] * axj
      }
    }
  }
}

///|
/// y = a * A^T * x + b * y
pub fn CscMatrix::gemv_t(
  self : CscMatrix,
  y : Array[Double],
  x : ArrayView[Double],
  a : Double,
  b : Double,
) -> Unit {
  let n = self.n
  let colptr = self.colptr
  let rowval = self.rowval
  let nzval = self.nzval
  if b == 0.0 {
    for col in 0..<n {
      let mut acc = 0.0
      let start = colptr[col]
      let stop = colptr[col + 1]
      for j in start..<stop {
        acc += nzval[j] * x[rowval[j]]
      }
      y[col] = a * acc
    }
  } else if b == 1.0 {
    for col in 0..<n {
      let mut acc = 0.0
      let start = colptr[col]
      let stop = colptr[col + 1]
      for j in start..<stop {
        acc += nzval[j] * x[rowval[j]]
      }
      y[col] += a * acc
    }
  } else {
    for col in 0..<n {
      let mut acc = 0.0
      let start = colptr[col]
      let stop = colptr[col + 1]
      for j in start..<stop {
        acc += nzval[j] * x[rowval[j]]
      }
      y[col] = b * y[col] + a * acc
    }
  }
}

///|
/// y = a * sym(M) * x + b * y, where M stores only one triangle (upper or lower).
pub fn CscMatrix::symv(
  self : CscMatrix,
  y : Array[Double],
  x : ArrayView[Double],
  a : Double,
  b : Double,
) -> Unit {
  let m = y.length()
  if b == 0.0 {
    for i in 0..<m {
      y[i] = 0.0
    }
  } else if b != 1.0 {
    for i in 0..<m {
      y[i] *= b
    }
  }
  let colptr = self.colptr
  let rowval = self.rowval
  let nzval = self.nzval
  for col in 0..<self.n {
    let axcol = a * x[col]
    let mut ycol_acc = 0.0
    let start = colptr[col]
    let stop = colptr[col + 1]
    for j in start..<stop {
      let row = rowval[j]
      let aij = nzval[j]
      y[row] += aij * axcol
      if row != col {
        ycol_acc += aij * x[row]
      }
    }
    if ycol_acc != 0.0 {
      y[col] += a * ycol_acc
    }
  }
}

///|
/// Fused KKT refinement residual: computes `e = b - sym(self) * x` for upper-triangular
/// symmetric CSC `self` and returns `||e||_inf` without redundant scaling branches.
fn CscMatrix::symv_residual_inf(
  self : CscMatrix,
  e : Array[Double],
  b : Array[Double],
  x : Array[Double],
) -> Double {
  let n = self.n
  for i in 0..<n {
    e[i] = b[i]
  }
  let colptr = self.colptr
  let rowval = self.rowval
  let nzval = self.nzval
  for col in 0..<n {
    let xcol = x[col]
    let mut ycol_acc = 0.0
    let start = colptr[col]
    let stop = colptr[col + 1]
    for j in start..<stop {
      let row = rowval[j]
      let aij = nzval[j]
      e[row] -= aij * xcol
      if row != col {
        ycol_acc += aij * x[row]
      }
    }
    if ycol_acc != 0.0 {
      e[col] -= ycol_acc
    }
  }
  let mut mx = 0.0
  for i in 0..<n {
    let av = e[i].abs()
    if av > mx {
      mx = av
    } else if av.is_nan() {
      return av
    }
  }
  mx
}

///|
/// Returns y^T * sym(M) * x for symmetric M stored in triangle `uplo`.
pub fn CscMatrix::quad_form(
  self : CscMatrix,
  uplo : MatrixTriangle,
  y : ArrayView[Double],
  x : ArrayView[Double],
) -> Double {
  if self.n == 0 {
    return 0.0
  }
  let colptr = self.colptr
  let rowval = self.rowval
  let nzval = self.nzval
  let is_triu = match uplo {
    Triu => true
    Tril => false
  }
  let mut out = 0.0
  for col in 0..<self.n {
    let mut tmp1 = 0.0
    let mut tmp2 = 0.0
    let start = colptr[col]
    let stop = colptr[col + 1]
    for j in start..<stop {
      let row = rowval[j]
      let mv = nzval[j]
      let in_off_tri = if is_triu { row < col } else { row > col }
      if in_off_tri {
        tmp1 += mv * x[row]
        tmp2 += mv * y[row]
      } else if row == col {
        out += mv * x[col] * y[col]
      }
    }
    out += y[col] * tmp1 + x[col] * tmp2
  }
  out
}

///|
pub fn CscMatrix::col_norms(self : CscMatrix, norms : Array[Double]) -> Unit {
  slice_fill(MutSlice::from_array(norms), 0.0)
  self.col_norms_no_reset(norms)
}

///|
pub fn CscMatrix::col_norms_no_reset(
  self : CscMatrix,
  norms : Array[Double],
) -> Unit {
  for col in 0..<self.n {
    let mut m = norms[col]
    for j in self.colptr[col]..<self.colptr[col + 1] {
      let v = self.nzval[j].abs()
      if v > m {
        m = v
      }
    }
    norms[col] = m
  }
}

///|
pub fn CscMatrix::col_norms_sym(
  self : CscMatrix,
  norms : Array[Double],
) -> Unit {
  slice_fill(MutSlice::from_array(norms), 0.0)
  self.col_norms_sym_no_reset(norms)
}

///|
pub fn CscMatrix::col_norms_sym_no_reset(
  self : CscMatrix,
  norms : Array[Double],
) -> Unit {
  for col in 0..<self.n {
    for j in self.colptr[col]..<self.colptr[col + 1] {
      let v = self.nzval[j].abs()
      let row = self.rowval[j]
      if v > norms[col] {
        norms[col] = v
      }
      if v > norms[row] {
        norms[row] = v
      }
    }
  }
}

///|
pub fn CscMatrix::row_norms(self : CscMatrix, norms : Array[Double]) -> Unit {
  slice_fill(MutSlice::from_array(norms), 0.0)
  self.row_norms_no_reset(norms)
}

///|
pub fn CscMatrix::row_norms_no_reset(
  self : CscMatrix,
  norms : Array[Double],
) -> Unit {
  for j in 0..<self.nzval.length() {
    let row = self.rowval[j]
    let v = self.nzval[j].abs()
    if v > norms[row] {
      norms[row] = v
    }
  }
}

///|
pub fn CscMatrix::count_diagonal_entries(
  self : CscMatrix,
  shape : MatrixTriangle,
) -> Int32 {
  let mut count = 0
  for i in 0..<self.n {
    let start = self.colptr[i]
    let stop = self.colptr[i + 1]
    if stop > start {
      match shape {
        Triu => if self.rowval[stop - 1] == i { count += 1 }
        Tril => if self.rowval[start] == i { count += 1 }
      }
    }
  }
  count
}

///|
pub fn CscMatrix::colcount_to_colptr(self : CscMatrix) -> Unit {
  let mut acc = 0
  for i in 0..<self.colptr.length() {
    let cnt = self.colptr[i]
    self.colptr[i] = acc
    acc += cnt
  }
}

///|
pub fn CscMatrix::backshift_colptrs(self : CscMatrix) -> Unit {
  let mut i = self.colptr.length() - 1
  while i > 0 {
    self.colptr[i] = self.colptr[i - 1]
    i -= 1
  }
  self.colptr[0] = 0
}

///|
pub fn CscMatrix::colcount_dense_triangle(
  self : CscMatrix,
  initcol : Int32,
  blockcols : Int32,
  shape : MatrixTriangle,
) -> Unit {
  for k in 0..<blockcols {
    let c = match shape {
      Triu => k + 1
      Tril => blockcols - k
    }
    self.colptr[initcol + k] += c
  }
}

///|
pub fn CscMatrix::colcount_diag(
  self : CscMatrix,
  initcol : Int32,
  blockcols : Int32,
) -> Unit {
  for k in 0..<blockcols {
    self.colptr[initcol + k] += 1
  }
}

///|
pub fn CscMatrix::colcount_missing_diag(
  self : CscMatrix,
  m : CscMatrix,
  initcol : Int32,
) -> Unit {
  for i in 0..<m.n {
    if m.colptr[i] == m.colptr[i + 1] || m.rowval[m.colptr[i + 1] - 1] != i {
      self.colptr[i + initcol] += 1
    }
  }
}

///|
pub fn CscMatrix::colcount_colvec(
  self : CscMatrix,
  n : Int32,
  firstcol : Int32,
) -> Unit {
  self.colptr[firstcol] += n
}

///|
pub fn CscMatrix::colcount_rowvec(
  self : CscMatrix,
  n : Int32,
  firstcol : Int32,
) -> Unit {
  for k in 0..<n {
    self.colptr[firstcol + k] += 1
  }
}

///|
pub fn CscMatrix::colcount_block(
  self : CscMatrix,
  m : CscMatrix,
  initcol : Int32,
  shape : MatrixShape,
) -> Unit {
  match shape {
    T =>
      for j in 0..<m.rowval.length() {
        self.colptr[initcol + m.rowval[j]] += 1
      }
    N =>
      for i in 0..<m.n {
        self.colptr[initcol + i] += m.colptr[i + 1] - m.colptr[i]
      }
  }
}

///|
pub fn CscMatrix::fill_colvec(
  self : CscMatrix,
  vto_kkt : Array[Int32],
  initrow : Int32,
  initcol : Int32,
) -> Unit {
  for i in 0..<vto_kkt.length() {
    let dest = self.colptr[initcol]
    self.rowval[dest] = initrow + i
    self.nzval[dest] = 0.0
    vto_kkt[i] = dest
    self.colptr[initcol] = dest + 1
  }
}

///|
pub fn CscMatrix::fill_rowvec(
  self : CscMatrix,
  vto_kkt : Array[Int32],
  initrow : Int32,
  initcol : Int32,
) -> Unit {
  for i in 0..<vto_kkt.length() {
    let col = initcol + i
    let dest = self.colptr[col]
    self.rowval[dest] = initrow
    self.nzval[dest] = 0.0
    vto_kkt[i] = dest
    self.colptr[col] = dest + 1
  }
}

///|
pub fn CscMatrix::fill_block(
  self : CscMatrix,
  m : CscMatrix,
  mto_kkt : Array[Int32],
  initrow : Int32,
  initcol : Int32,
  shape : MatrixShape,
) -> Unit {
  for i in 0..<m.n {
    for j in m.colptr[i]..<m.colptr[i + 1] {
      let (col, row) = match shape {
        T => (m.rowval[j] + initcol, i + initrow)
        N => (i + initcol, m.rowval[j] + initrow)
      }
      let dest = self.colptr[col]
      self.rowval[dest] = row
      self.nzval[dest] = m.nzval[j]
      mto_kkt[j] = dest
      self.colptr[col] = dest + 1
    }
  }
}

///|
pub fn CscMatrix::fill_dense_triangle(
  self : CscMatrix,
  blockto_kkt : MutSlice[Int32],
  offset : Int32,
  blockdim : Int32,
  shape : MatrixTriangle,
) -> Unit {
  let mut kidx = 0
  match shape {
    Triu =>
      for col in offset..<(offset + blockdim) {
        for row in offset..<=col {
          let dest = self.colptr[col]
          self.rowval[dest] = row
          self.nzval[dest] = 0.0
          self.colptr[col] = dest + 1
          blockto_kkt[kidx] = dest
          kidx += 1
        }
      }
    Tril =>
      for row in offset..<(offset + blockdim) {
        for col in offset..<=row {
          let dest = self.colptr[col]
          self.rowval[dest] = row
          self.nzval[dest] = 0.0
          self.colptr[col] = dest + 1
          blockto_kkt[kidx] = dest
          kidx += 1
        }
      }
  }
}

///|
pub fn CscMatrix::fill_diag(
  self : CscMatrix,
  diagto_kkt : MutSlice[Int32],
  offset : Int32,
  blockdim : Int32,
) -> Unit {
  for i in 0..<blockdim {
    let col = offset + i
    let dest = self.colptr[col]
    self.rowval[dest] = col
    self.nzval[dest] = 0.0
    self.colptr[col] = dest + 1
    diagto_kkt[i] = dest
  }
}

///|
pub fn CscMatrix::fill_missing_diag(
  self : CscMatrix,
  m : CscMatrix,
  initcol : Int32,
) -> Unit {
  for i in 0..<m.n {
    if m.colptr[i] == m.colptr[i + 1] || m.rowval[m.colptr[i + 1] - 1] != i {
      let col = i + initcol
      let dest = self.colptr[col]
      self.rowval[dest] = col
      self.nzval[dest] = 0.0
      self.colptr[col] = dest + 1
    }
  }
}

///|
/// Maps a flat nonzero index in `nzval` to its `(row, col)` matrix coordinates.
pub fn CscMatrix::index_to_coord(
  self : CscMatrix,
  nzidx : Int32,
) -> (Int32, Int32) {
  let row = self.rowval[nzidx]
  let mut lo = 0
  let mut hi = self.n
  while lo + 1 < hi {
    let mid = (lo + hi) / 2
    if self.colptr[mid] <= nzidx {
      lo = mid
    } else {
      hi = mid
    }
  }
  (row, lo)
}

///|
/// Returns the stored entry at `(row, col)` if structurally present in the CSC pattern.
pub fn CscMatrix::get_entry(
  self : CscMatrix,
  row : Int32,
  col : Int32,
) -> Double? {
  if row < 0 || row >= self.m || col < 0 || col >= self.n {
    return None
  }
  for j in self.colptr[col]..<self.colptr[col + 1] {
    if self.rowval[j] == row {
      return Some(self.nzval[j])
    }
  }
  None
}
