///|
/// Pure-MoonBit QDLDL sparse LDL^T factorization for symmetric quasidefinite matrices.
/// Ported from Clarabel.rs `src/qdldl/qdldl.rs` (Apache-2.0).

///|
const QDLDL_UNKNOWN : Int32 = -1

///|
priv struct QDLDLSettings {
  amd_dense_scale : Double
  perm : Array[Int32]?
  logical : Bool
  dsigns : Array[Int32]?
  regularize_enable : Bool
  regularize_eps : Double
  regularize_delta : Double
}

///|
priv struct QDLDLWorkspace {
  l_row_ptr : Array[Int32]
  l_row_col : Array[Int32]
  l_tail_start : Array[Int32]
  next_col : Array[Int32]
  fwork : Array[Double] // size n: y_vals / temp rhs
  triua : CscMatrix
  ato_papt : Array[Int32]
  dsigns_f : Array[Double]
  regularize_enable : Bool
  regularize_eps : Double
  regularize_delta : Double
}

///|
priv struct QDLDLFactorisation {
  perm : Array[Int32]
  l : CscMatrix
  d : Array[Double]
  dinv : Array[Double]
  workspace : QDLDLWorkspace
  mut is_symbolic : Bool
}

///|
fn qdldl_check_structure(a : CscMatrix) -> Unit raise QDLDLError {
  if !a.is_square() {
    raise QDLDLError::IncompatibleDimension
  }
  if !a.is_triu() {
    raise QDLDLError::NotUpperTriangular
  }
  for c in 0..<a.n {
    if a.colptr[c] >= a.colptr[c + 1] {
      raise QDLDLError::EmptyColumn
    }
  }
}

///|
fn qdldl_etree(
  n : Int32,
  ap : Array[Int32],
  ai : Array[Int32],
  work : Array[Int32],
  lnz : Array[Int32],
  etree : Array[Int32],
) -> Unit {
  for i in 0..<n {
    work[i] = 0
    lnz[i] = 0
    etree[i] = QDLDL_UNKNOWN
  }
  for j in 0..<n {
    work[j] = j
    let start = ap[j]
    let stop = ap[j + 1]
    for p in start..<stop {
      let mut i = ai[p]
      while work[i] != j {
        if etree[i] == QDLDL_UNKNOWN {
          etree[i] = j
        }
        lnz[i] += 1
        work[i] = j
        i = etree[i]
      }
    }
  }
}

///|
fn qdldl_factor_symbolic(
  n : Int32,
  ap : Array[Int32],
  ai : Array[Int32],
  lp : Array[Int32],
  li : Array[Int32],
  lnz : Array[Int32],
  etree : Array[Int32],
  bwork : Array[Bool],
  y_idx : Array[Int32],
  elim_buf : Array[Int32],
  next_col : Array[Int32],
) -> Unit {
  if n == 0 {
    lp[0] = 0
    return
  }
  lp[0] = 0
  let mut acc = 0
  for k in 0..<n {
    acc += lnz[k]
    lp[k + 1] = acc
    bwork[k] = false
    next_col[k] = lp[k]
  }
  for k in 1..<n {
    let mut nnz_y = 0
    let start = ap[k]
    let stop = ap[k + 1]
    for i in start..<stop {
      let bidx = ai[i]
      if bidx == k {
        continue
      }
      if !bwork[bidx] {
        bwork[bidx] = true
        elim_buf[0] = bidx
        let mut nnz_e = 1
        let mut next_idx = etree[bidx]
        while next_idx != QDLDL_UNKNOWN && next_idx < k {
          if bwork[next_idx] {
            break
          }
          bwork[next_idx] = true
          elim_buf[nnz_e] = next_idx
          next_idx = etree[next_idx]
          nnz_e += 1
        }
        while nnz_e != 0 {
          nnz_e -= 1
          y_idx[nnz_y] = elim_buf[nnz_e]
          nnz_y += 1
        }
      }
    }
    let mut idx = nnz_y - 1
    while idx >= 0 {
      let cidx = y_idx[idx]
      let tmp_idx = next_col[cidx]
      li[tmp_idx] = k
      next_col[cidx] = tmp_idx + 1
      bwork[cidx] = false
      idx -= 1
    }
  }
}

///|
/// Build exact CSR row pattern of L (strictly ascending column indices per row k).
/// Since etree[c] > c for all c, ascending column order in row k is guaranteed to
/// be a valid topological order of the elimination tree reachability set for column k.
fn qdldl_build_l_row_pattern(
  n : Int32,
  lp : Array[Int32],
  li : Array[Int32],
) -> (Array[Int32], Array[Int32]) {
  let row_counts = Array::make(n, 0)
  let nnz = li.length()
  for p in 0..<nnz {
    row_counts[li[p]] += 1
  }
  let row_ptr = Array::make(n + 1, 0)
  let mut acc = 0
  for r in 0..<n {
    row_ptr[r] = acc
    acc += row_counts[r]
  }
  row_ptr[n] = acc
  let cursors = Array::makei(n, fn(r) { row_ptr[r] })
  let row_col = Array::make(nnz, 0)
  // Looping col 0..<n strictly ascending automatically populates each row in ascending order
  for col in 0..<n {
    let start = lp[col]
    let stop = lp[col + 1]
    for p in start..<stop {
      let row = li[p]
      let dst = cursors[row]
      row_col[dst] = col
      cursors[row] = dst + 1
    }
  }
  (row_ptr, row_col)
}

///|
/// Precompute for each column c the starting index `t` in `li[lp[c]..<lp[c+1]]`
/// from which row indices are strictly contiguous (`li[p] == li[t] + (p - t)`).
/// Unlocks branchless unrolled stride-1 SAXPY/dot kernels on dense supernode tails
/// inside both `qdldl_factor_numeric` and `qdldl_solve_permuted`.
fn qdldl_build_l_tail_start(
  n : Int32,
  lp : Array[Int32],
  li : Array[Int32],
) -> Array[Int32] {
  let tail = Array::make(n, 0)
  for c in 0..<n {
    let start = lp[c]
    let stop = lp[c + 1]
    if stop <= start {
      tail[c] = stop
    } else {
      let mut t = stop - 1
      while t > start && li[t] == li[t - 1] + 1 {
        t -= 1
      }
      tail[c] = t
    }
  }
  tail
}

///|
fn qdldl_factor_numeric(
  n : Int32,
  ap : Array[Int32],
  ai : Array[Int32],
  ax : Array[Double],
  lp : Array[Int32],
  li : Array[Int32],
  lx : Array[Double],
  l_row_ptr : Array[Int32],
  l_row_col : Array[Int32],
  l_tail_start : Array[Int32],
  d : Array[Double],
  dinv : Array[Double],
  next_col : Array[Int32],
  fwork : Array[Double],
  dsigns_f : Array[Double],
  regularize_enable : Bool,
  regularize_eps : Double,
  regularize_delta : Double,
) -> Unit raise QDLDLError {
  if n == 0 {
    return
  }
  for k in 0..<n {
    fwork[k] = 0.0
    d[k] = 0.0
    next_col[k] = lp[k]
  }
  let mut d0 = ax[0]
  if regularize_enable {
    let sign = dsigns_f[0]
    if d0 * sign < regularize_eps {
      d0 = regularize_delta * sign
    }
  }
  if d0 == 0.0 {
    raise QDLDLError::ZeroPivot
  }
  d[0] = d0
  dinv[0] = 1.0 / d0

  for k in 1..<n {
    let mut dk = 0.0
    let start = ap[k]
    let stop = ap[k + 1]
    for i in start..<stop {
      let bidx = ai[i]
      if bidx == k {
        dk = ax[i]
      } else {
        fwork[bidx] = ax[i]
      }
    }
    let rstart = l_row_ptr[k]
    let rstop = l_row_ptr[k + 1]
    for r in rstart..<rstop {
      let cidx = l_row_col[r]
      let tmp_idx = next_col[cidx]
      let y_vals_cidx = fwork[cidx]
      if y_vals_cidx != 0.0 {
        let f = lp[cidx]
        let t = l_tail_start[cidx]
        let split = if tmp_idx < t { tmp_idx } else { t }
        for p in f..<split {
          fwork[li[p]] -= lx[p] * y_vals_cidx
        }
        if split < tmp_idx {
          let mut p = split
          let mut q = li[split]
          let stop_4 = split + ((tmp_idx - split) & -4)
          while p < stop_4 {
            fwork[q] -= lx[p] * y_vals_cidx
            fwork[q + 1] -= lx[p + 1] * y_vals_cidx
            fwork[q + 2] -= lx[p + 2] * y_vals_cidx
            fwork[q + 3] -= lx[p + 3] * y_vals_cidx
            p += 4
            q += 4
          }
          while p < tmp_idx {
            fwork[q] -= lx[p] * y_vals_cidx
            p += 1
            q += 1
          }
        }
        let lx_tmp = y_vals_cidx * dinv[cidx]
        lx[tmp_idx] = lx_tmp
        dk -= y_vals_cidx * lx_tmp
        fwork[cidx] = 0.0
      } else {
        lx[tmp_idx] = 0.0
      }
      next_col[cidx] = tmp_idx + 1
    }
    if regularize_enable {
      let sign = dsigns_f[k]
      if dk * sign < regularize_eps {
        dk = regularize_delta * sign
      }
    }
    if dk == 0.0 {
      raise QDLDLError::ZeroPivot
    }
    d[k] = dk
    dinv[k] = 1.0 / dk
  }
}

///|
fn QDLDLFactorisation::new(
  ain : CscMatrix,
  opts : QDLDLSettings,
) -> QDLDLFactorisation raise QDLDLError {
  qdldl_check_structure(ain)
  let n = ain.nrows()
  let (perm, iperm) = match opts.perm {
    Some(p) => (p, invperm(p[:]))
    None => amd_order(ain, opts.amd_dense_scale)
  }
  let (a, ato_papt) = permute_symmetric(ain, iperm)
  let dsigns_f = match opts.dsigns {
    Some(ds) => {
      let pds = Array::make(n, 1.0)
      for i in 0..<n {
        pds[i] = ds[perm[i]].to_double()
      }
      pds
    }
    None => Array::make(n, 1.0)
  }
  let etree = Array::make(n, 0)
  let lnz = Array::make(n, 0)
  let y_idx = Array::make(n, 0)
  let elim_buf = Array::make(n, 0)
  let next_col = Array::make(n, 0)
  let bwork = Array::make(n, false)
  let fwork = Array::make(n, 0.0)
  qdldl_etree(n, a.colptr, a.rowval, y_idx, lnz, etree)
  let mut sum_lnz = 0
  for c in lnz {
    sum_lnz += c
  }
  let l = CscMatrix::spalloc(n, n, sum_lnz)
  let d = Array::make(n, 1.0)
  let dinv = Array::make(n, 1.0)
  // Always populate symbolic pattern (lp and li) once
  qdldl_factor_symbolic(
    n,
    a.colptr,
    a.rowval,
    l.colptr,
    l.rowval,
    lnz,
    etree,
    bwork,
    y_idx,
    elim_buf,
    next_col,
  )
  let (l_row_ptr, l_row_col) = qdldl_build_l_row_pattern(n, l.colptr, l.rowval)
  let l_tail_start = qdldl_build_l_tail_start(n, l.colptr, l.rowval)
  let workspace : QDLDLWorkspace = {
    l_row_ptr,
    l_row_col,
    l_tail_start,
    next_col,
    fwork,
    triua: a,
    ato_papt,
    dsigns_f,
    regularize_enable: opts.regularize_enable,
    regularize_eps: opts.regularize_eps,
    regularize_delta: opts.regularize_delta,
  }
  if opts.logical {
    for i in 0..<l.nzval.length() {
      l.nzval[i] = 1.0
    }
  } else {
    qdldl_factor_numeric(
      n,
      a.colptr,
      a.rowval,
      a.nzval,
      l.colptr,
      l.rowval,
      l.nzval,
      l_row_ptr,
      l_row_col,
      l_tail_start,
      d,
      dinv,
      next_col,
      fwork,
      dsigns_f,
      opts.regularize_enable,
      opts.regularize_eps,
      opts.regularize_delta,
    )
  }
  { perm, l, d, dinv, workspace, is_symbolic: opts.logical, }
}

///|
fn qdldl_solve_permuted(
  n : Int32,
  lp : Array[Int32],
  li : Array[Int32],
  lx : Array[Double],
  l_tail_start : Array[Int32],
  dinv : Array[Double],
  b : Array[Double],
) -> Unit {
  // Forward solve (L + I) y = b
  for i in 0..<n {
    let xi = b[i]
    if xi != 0.0 {
      let start = lp[i]
      let stop = lp[i + 1]
      let t = l_tail_start[i]
      for p in start..<t {
        b[li[p]] -= lx[p] * xi
      }
      if t < stop {
        let mut p = t
        let mut q = li[t]
        let stop_4 = t + ((stop - t) & -4)
        while p < stop_4 {
          b[q] -= lx[p] * xi
          b[q + 1] -= lx[p + 1] * xi
          b[q + 2] -= lx[p + 2] * xi
          b[q + 3] -= lx[p + 3] * xi
          p += 4
          q += 4
        }
        while p < stop {
          b[q] -= lx[p] * xi
          p += 1
          q += 1
        }
      }
    }
  }
  // Combined D^-1 and (L + I)^T solve
  let mut i = n - 1
  while i >= 0 {
    let mut s = b[i] * dinv[i]
    let start = lp[i]
    let stop = lp[i + 1]
    let t = l_tail_start[i]
    for p in start..<t {
      s -= lx[p] * b[li[p]]
    }
    if t < stop {
      let mut p = t
      let mut q = li[t]
      let stop_4 = t + ((stop - t) & -4)
      while p < stop_4 {
        s -= lx[p] * b[q]
        s -= lx[p + 1] * b[q + 1]
        s -= lx[p + 2] * b[q + 2]
        s -= lx[p + 3] * b[q + 3]
        p += 4
        q += 4
      }
      while p < stop {
        s -= lx[p] * b[q]
        p += 1
        q += 1
      }
    }
    b[i] = s
    i -= 1
  }
}

///|
fn QDLDLFactorisation::solve_into(
  self : QDLDLFactorisation,
  dst : Array[Double],
  src : Array[Double],
) -> Unit {
  if self.is_symbolic {
    abort("Cannot solve with symbolic-only QDLDL factorisation")
  }
  let n = src.length()
  let tmp = self.workspace.fwork
  let perm = self.perm
  for i in 0..<n {
    tmp[i] = src[perm[i]]
  }
  qdldl_solve_permuted(
    n,
    self.l.colptr,
    self.l.rowval,
    self.l.nzval,
    self.workspace.l_tail_start,
    self.dinv,
    tmp,
  )
  for i in 0..<n {
    dst[perm[i]] = tmp[i]
  }
}

///|
fn QDLDLFactorisation::solve_add_into(
  self : QDLDLFactorisation,
  dst : Array[Double],
  base : Array[Double],
  rhs : Array[Double],
) -> Unit {
  if self.is_symbolic {
    abort("Cannot solve with symbolic-only QDLDL factorisation")
  }
  let n = rhs.length()
  let tmp = self.workspace.fwork
  let perm = self.perm
  for i in 0..<n {
    tmp[i] = rhs[perm[i]]
  }
  qdldl_solve_permuted(
    n,
    self.l.colptr,
    self.l.rowval,
    self.l.nzval,
    self.workspace.l_tail_start,
    self.dinv,
    tmp,
  )
  for i in 0..<n {
    let pi = perm[i]
    dst[pi] = base[pi] + tmp[i]
  }
}

///|
fn QDLDLFactorisation::update_values(
  self : QDLDLFactorisation,
  indices : ArrayView[Int32],
  values : ArrayView[Double],
) -> Unit {
  let nzval = self.workspace.triua.nzval
  let map = self.workspace.ato_papt
  for i in 0..<indices.length() {
    nzval[map[indices[i]]] = values[i]
  }
}

///|
fn QDLDLFactorisation::refactor(
  self : QDLDLFactorisation,
) -> Unit raise QDLDLError {
  self.is_symbolic = false
  let ws = self.workspace
  let a = ws.triua
  qdldl_factor_numeric(
    a.n,
    a.colptr,
    a.rowval,
    a.nzval,
    self.l.colptr,
    self.l.rowval,
    self.l.nzval,
    ws.l_row_ptr,
    ws.l_row_col,
    ws.l_tail_start,
    self.d,
    self.dinv,
    ws.next_col,
    ws.fwork,
    ws.dsigns_f,
    ws.regularize_enable,
    ws.regularize_eps,
    ws.regularize_delta,
  )
}

///|
fn QDLDLFactorisation::nnga(self : QDLDLFactorisation) -> Int32 {
  self.workspace.triua.nnz()
}

///|
fn QDLDLFactorisation::nnzl(self : QDLDLFactorisation) -> Int32 {
  self.l.nnz()
}
