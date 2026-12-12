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
  etree : Array[Int32]
  lnz : Array[Int32]
  iwork : Array[Int32] // size 3 * n: [y_idx | elim_buffer | next_colspace]
  bwork : Array[Bool] // size n: y_markers
  fwork : Array[Double] // size n: y_vals / temp rhs
  triua : CscMatrix
  ato_papt : Array[Int32]
  dsigns : Array[Int32]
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
    for p in ap[j]..<ap[j + 1] {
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
fn qdldl_factor_inner(
  n : Int32,
  ap : Array[Int32],
  ai : Array[Int32],
  ax : Array[Double],
  lp : Array[Int32],
  li : Array[Int32],
  lx : Array[Double],
  d : Array[Double],
  dinv : Array[Double],
  lnz : Array[Int32],
  etree : Array[Int32],
  bwork : Array[Bool],
  iwork : Array[Int32],
  fwork : Array[Double],
  logical_factor : Bool,
  dsigns : Array[Int32],
  regularize_enable : Bool,
  regularize_eps : Double,
  regularize_delta : Double,
) -> (Int32, Int32) raise QDLDLError {
  if n == 0 {
    lp[0] = 0
    return (0, 0)
  }
  let mut regularize_count = 0
  let mut positive_values_in_d = 0
  // Offsets in iwork:
  // y_idx: [0, n)
  // elim_buffer: [n, 2n)
  // next_colspace: [2n, 3n)
  lp[0] = 0
  let mut acc = 0
  for k in 0..<n {
    acc += lnz[k]
    lp[k + 1] = acc
  }
  for k in 0..<n {
    bwork[k] = false
    fwork[k] = 0.0
    d[k] = 0.0
    iwork[2 * n + k] = lp[k]
  }
  if !logical_factor {
    d[0] = ax[0]
    if regularize_enable {
      let sign = dsigns[0].to_double()
      if d[0] * sign < regularize_eps {
        d[0] = regularize_delta * sign
        regularize_count += 1
      }
    }
    if d[0] == 0.0 {
      raise QDLDLError::ZeroPivot
    }
    if d[0] > 0.0 {
      positive_values_in_d += 1
    }
    dinv[0] = 1.0 / d[0]
  }
  for k in 1..<n {
    let mut nnz_y = 0
    for i in ap[k]..<ap[k + 1] {
      let bidx = ai[i]
      if bidx == k {
        d[k] = ax[i]
        continue
      }
      fwork[bidx] = ax[i]
      if !bwork[bidx] {
        bwork[bidx] = true
        iwork[n] = bidx
        let mut nnz_e = 1
        let mut next_idx = etree[bidx]
        while next_idx != QDLDL_UNKNOWN && next_idx < k {
          if bwork[next_idx] {
            break
          }
          bwork[next_idx] = true
          iwork[n + nnz_e] = next_idx
          next_idx = etree[next_idx]
          nnz_e += 1
        }
        while nnz_e != 0 {
          nnz_e -= 1
          iwork[nnz_y] = iwork[n + nnz_e]
          nnz_y += 1
        }
      }
    }
    let mut idx = nnz_y - 1
    while idx >= 0 {
      let cidx = iwork[idx]
      let tmp_idx = iwork[2 * n + cidx]
      if !logical_factor {
        let y_vals_cidx = fwork[cidx]
        let f = lp[cidx]
        let l = tmp_idx
        for p in f..<l {
          fwork[li[p]] -= lx[p] * y_vals_cidx
        }
        let lx_tmp = y_vals_cidx * dinv[cidx]
        lx[tmp_idx] = lx_tmp
        d[k] -= y_vals_cidx * lx_tmp
      }
      li[tmp_idx] = k
      iwork[2 * n + cidx] = tmp_idx + 1
      fwork[cidx] = 0.0
      bwork[cidx] = false
      idx -= 1
    }
    if !logical_factor {
      if regularize_enable {
        let sign = dsigns[k].to_double()
        if d[k] * sign < regularize_eps {
          d[k] = regularize_delta * sign
          regularize_count += 1
        }
      }
      if d[k] == 0.0 {
        raise QDLDLError::ZeroPivot
      }
      if d[k] > 0.0 {
        positive_values_in_d += 1
      }
      dinv[k] = 1.0 / d[k]
    }
  }
  (positive_values_in_d, regularize_count)
}

///|
fn qdldl_factor(
  l : CscMatrix,
  d : Array[Double],
  dinv : Array[Double],
  workspace : QDLDLWorkspace,
  logical : Bool,
) -> Unit raise QDLDLError {
  if logical {
    slice_fill(MutSlice::from_array(l.nzval), 1.0)
    slice_fill(MutSlice::from_array(d), 1.0)
    slice_fill(MutSlice::from_array(dinv), 1.0)
  }
  let a = workspace.triua
  let (pos_d, reg_cnt) = qdldl_factor_inner(
    a.n,
    a.colptr,
    a.rowval,
    a.nzval,
    l.colptr,
    l.rowval,
    l.nzval,
    d,
    dinv,
    workspace.lnz,
    workspace.etree,
    workspace.bwork,
    workspace.iwork,
    workspace.fwork,
    logical,
    workspace.dsigns,
    workspace.regularize_enable,
    workspace.regularize_eps,
    workspace.regularize_delta,
  )
  ignore(pos_d)
  ignore(reg_cnt)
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
  let dsigns = match opts.dsigns {
    Some(ds) => {
      let pds = Array::make(n, 1)
      for i in 0..<n {
        pds[i] = ds[perm[i]]
      }
      pds
    }
    None => Array::make(n, 1)
  }
  let etree = Array::make(n, 0)
  let lnz = Array::make(n, 0)
  let iwork = Array::make(3 * n, 0)
  let bwork = Array::make(n, false)
  let fwork = Array::make(n, 0.0)
  qdldl_etree(n, a.colptr, a.rowval, iwork, lnz, etree)
  let workspace : QDLDLWorkspace = {
    etree,
    lnz,
    iwork,
    bwork,
    fwork,
    triua: a,
    ato_papt,
    dsigns,
    regularize_enable: opts.regularize_enable,
    regularize_eps: opts.regularize_eps,
    regularize_delta: opts.regularize_delta,
  }
  let mut sum_lnz = 0
  for c in lnz {
    sum_lnz += c
  }
  let l = CscMatrix::spalloc(n, n, sum_lnz)
  let d = Array::make(n, 0.0)
  let dinv = Array::make(n, 0.0)
  qdldl_factor(l, d, dinv, workspace, opts.logical)
  { perm, l, d, dinv, workspace, is_symbolic: opts.logical, }
}

///|
fn qdldl_solve_permuted(
  lp : Array[Int32],
  li : Array[Int32],
  lx : Array[Double],
  dinv : Array[Double],
  b : MutSlice[Double],
) -> Unit {
  let n = b.length()
  // Forward solve (L + I) y = b
  for i in 0..<n {
    let xi = b[i]
    for p in lp[i]..<lp[i + 1] {
      b[li[p]] -= lx[p] * xi
    }
  }
  // Combined D^-1 and (L + I)^T solve
  let mut i = n - 1
  while i >= 0 {
    let mut s = 0.0
    for p in lp[i]..<lp[i + 1] {
      s += lx[p] * b[li[p]]
    }
    b[i] = b[i] * dinv[i] - s
    i -= 1
  }
}

///|
fn QDLDLFactorisation::solve(
  self : QDLDLFactorisation,
  b : Array[Double],
) -> Unit {
  if self.is_symbolic {
    abort("Cannot solve with symbolic-only QDLDL factorisation")
  }
  let tmp = MutSlice::from_array(self.workspace.fwork)
  let bslice = MutSlice::from_array(b)
  permute_vec(tmp, bslice, self.perm)
  qdldl_solve_permuted(
    self.l.colptr,
    self.l.rowval,
    self.l.nzval,
    self.dinv,
    tmp,
  )
  ipermute_vec(bslice, tmp, self.perm)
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
fn QDLDLFactorisation::scale_values(
  self : QDLDLFactorisation,
  indices : ArrayView[Int32],
  scale : Double,
) -> Unit {
  let nzval = self.workspace.triua.nzval
  let map = self.workspace.ato_papt
  for i in 0..<indices.length() {
    nzval[map[indices[i]]] *= scale
  }
}

///|
fn QDLDLFactorisation::refactor(
  self : QDLDLFactorisation,
) -> Unit raise QDLDLError {
  self.is_symbolic = false
  qdldl_factor(self.l, self.d, self.dinv, self.workspace, false)
}

///|
fn QDLDLFactorisation::nnga(self : QDLDLFactorisation) -> Int32 {
  self.workspace.triua.nnz()
}

///|
fn QDLDLFactorisation::nnzl(self : QDLDLFactorisation) -> Int32 {
  self.l.nnz()
}
