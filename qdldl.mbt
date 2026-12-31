///|
/// Pure-MoonBit QDLDL & Left-Looking Supernodal BLAS-3 LDL^T factorization
/// for symmetric quasidefinite KKT matrices.
///
/// Automatically selects:
/// - CSR-precomputed Simplicial QDLDL with contiguous supernode-tail SAXPY
///   for tiny / ultra-sparse matrices (zero setup overhead)
/// - Left-Looking Supernodal BLAS-3 Panel LDL^T (fundamental supernodes up to
///   width 64 + 4x4 register-tiled GEMM updates + blocked dense supernodal TRSV/GEMV)
///   for fill-heavy sparse LPs, QPs, and chordal SDPs (e.g. pilot87, agg2, truss5).

///|
const QDLDL_UNKNOWN : Int32 = -1

///|
const MAX_SN_WIDTH : Int32 = 64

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
/// Precomputed fundamental supernode structure and zero-allocation numeric workspaces.
priv struct SupernodalData {
  ns : Int32
  sn_start : Array[Int32] // length ns + 1: column range [sn_start[s], sn_start[s+1])
  sn_row_ptr : Array[Int32] // length ns + 1: slice into sn_rows
  sn_rows : Array[Int32] // sorted row indices for each supernode (diag block + off-diag)
  sn_val_ptr : Array[Int32] // length ns + 1: slice into sn_val (m_s * w_s per supernode)
  sn_val : Array[Double] // dense column-major panels for all supernodes
  a_to_sn_val : Array[Int32] // maps triua.nzval[p] directly -> sn_val index
  dep_ptr : Array[Int32] // length ns + 1: slice into dep_* for each target supernode J
  dep_src : Array[Int32] // source supernode K < J
  dep_p0 : Array[Int32] // start local row index in R_K hitting J
  dep_p1 : Array[Int32] // end local row index in R_K hitting J
  // Reusable scratch buffers (zero per-iteration heap allocation)
  row_map : Array[Int32] // length n
  w_buf : Array[Double] // max_w * max_w
  u_buf : Array[Double] // max_m * max_w
  y_buf : Array[Double] // max_m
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
  supernodal : SupernodalData?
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
/// Precompute contiguous supernode tail starts for simplicial QDLDL fast paths.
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
/// Build fundamental supernodes and dependency DAG when supernodal BLAS-3 wins
/// over simplicial QDLDL (zero extra fill-in, exact QDLDL regularization parity).
fn SupernodalData::try_build(
  n : Int32,
  a : CscMatrix,
  lp : Array[Int32],
  li : Array[Int32],
  etree : Array[Int32],
  lnz : Array[Int32],
  sum_lnz : Int32,
) -> SupernodalData? {
  if n < 64 || sum_lnz < 2000 {
    return None
  }
  let sn_start : Array[Int32] = [0]
  let col_to_sn = Array::make(n, 0)
  let mut j = 0
  let mut max_w = 1
  let mut sn_cols_ge4 = 0
  while j < n {
    let s = sn_start.length() - 1
    let j0 = j
    col_to_sn[j] = s
    j += 1
    while j < n &&
          j - j0 < MAX_SN_WIDTH &&
          etree[j - 1] == j &&
          lnz[j - 1] == lnz[j] + 1 {
      col_to_sn[j] = s
      j += 1
    }
    let w = j - j0
    if w > max_w {
      max_w = w
    }
    if w >= 4 {
      sn_cols_ge4 += w
    }
    sn_start.push(j)
  }
  // Only enable supernodal storage when genuine width>=4 supernodes exist
  if max_w < 4 || sn_cols_ge4 < 16 {
    return None
  }
  let ns = sn_start.length() - 1
  let sn_row_ptr = Array::make(ns + 1, 0)
  let sn_val_ptr = Array::make(ns + 1, 0)
  let sn_rows : Array[Int32] = []
  let mut total_val : Int64 = 0L
  let mut max_m = 1
  for s in 0..<ns {
    let j0 = sn_start[s]
    let j1 = sn_start[s + 1]
    let w = j1 - j0
    let last_col = j1 - 1
    let h = lp[last_col + 1] - lp[last_col]
    let m_s = w + h
    if m_s > max_m {
      max_m = m_s
    }
    sn_row_ptr[s] = sn_rows.length()
    for c in j0..<j1 {
      sn_rows.push(c)
    }
    for p in lp[last_col]..<lp[last_col + 1] {
      sn_rows.push(li[p])
    }
    sn_val_ptr[s] = total_val.to_int()
    total_val += m_s.to_int64() * w.to_int64()
    if total_val > 200000000L {
      return None
    }
  }
  sn_row_ptr[ns] = sn_rows.length()
  sn_val_ptr[ns] = total_val.to_int()

  // Map every nonzero p of upper-triangular `a` (row <= col) directly into
  // lower-triangular panel position (r_lo = col, c_lo = row) of supernode J = col_to_sn[row].
  let row_map = Array::make(n, -1)
  // Build lower-triangle buckets per supernode J in O(nnz(A))
  let nnz_a = a.nnz()
  let a_to_sn_val = Array::make(nnz_a, 0)
  let sn_a_cnt = Array::make(ns, 0)
  for col in 0..<n {
    for p in a.colptr[col]..<a.colptr[col + 1] {
      let row = a.rowval[p]
      sn_a_cnt[col_to_sn[row]] += 1
    }
  }
  let sn_a_ptr = Array::make(ns + 1, 0)
  let mut acc_a = 0
  for s in 0..<ns {
    sn_a_ptr[s] = acc_a
    acc_a += sn_a_cnt[s]
  }
  sn_a_ptr[ns] = acc_a
  let sn_a_cur = Array::makei(ns, fn(s) { sn_a_ptr[s] })
  let sn_a_idx = Array::make(nnz_a, 0)
  let sn_a_rlo = Array::make(nnz_a, 0)
  let sn_a_clo = Array::make(nnz_a, 0)
  for col in 0..<n {
    for p in a.colptr[col]..<a.colptr[col + 1] {
      let row = a.rowval[p]
      let s = col_to_sn[row]
      let dst = sn_a_cur[s]
      sn_a_idx[dst] = p
      sn_a_rlo[dst] = col
      sn_a_clo[dst] = row
      sn_a_cur[s] = dst + 1
    }
  }
  for s in 0..<ns {
    let j0 = sn_start[s]
    let r0 = sn_row_ptr[s]
    let r1 = sn_row_ptr[s + 1]
    let m_s = r1 - r0
    let v0 = sn_val_ptr[s]
    for i in 0..<m_s {
      row_map[sn_rows[r0 + i]] = i
    }
    for k in sn_a_ptr[s]..<sn_a_ptr[s + 1] {
      let p = sn_a_idx[k]
      let local_col = sn_a_clo[k] - j0
      let local_row = row_map[sn_a_rlo[k]]
      a_to_sn_val[p] = v0 + local_col * m_s + local_row
    }
  }

  // Build supernode dependency DAG: for every source supernode K, scan off-diag rows
  // and group contiguous slices falling into each target supernode J > K.
  let dep_cnt = Array::make(ns, 0)
  for k in 0..<ns {
    let w_k = sn_start[k + 1] - sn_start[k]
    let r0 = sn_row_ptr[k]
    let m_k = sn_row_ptr[k + 1] - r0
    let mut p = w_k
    while p < m_k {
      let target_j = col_to_sn[sn_rows[r0 + p]]
      dep_cnt[target_j] += 1
      p += 1
      while p < m_k && col_to_sn[sn_rows[r0 + p]] == target_j {
        p += 1
      }
    }
  }
  let dep_ptr = Array::make(ns + 1, 0)
  let mut total_deps = 0
  for s in 0..<ns {
    dep_ptr[s] = total_deps
    total_deps += dep_cnt[s]
  }
  dep_ptr[ns] = total_deps
  let dep_cur = Array::makei(ns, fn(s) { dep_ptr[s] })
  let dep_src = Array::make(total_deps, 0)
  let dep_p0 = Array::make(total_deps, 0)
  let dep_p1 = Array::make(total_deps, 0)
  for k in 0..<ns {
    let w_k = sn_start[k + 1] - sn_start[k]
    let r0 = sn_row_ptr[k]
    let m_k = sn_row_ptr[k + 1] - r0
    let mut p = w_k
    while p < m_k {
      let p_start = p
      let target_j = col_to_sn[sn_rows[r0 + p]]
      p += 1
      while p < m_k && col_to_sn[sn_rows[r0 + p]] == target_j {
        p += 1
      }
      let dst = dep_cur[target_j]
      dep_src[dst] = k
      dep_p0[dst] = p_start
      dep_p1[dst] = p
      dep_cur[target_j] = dst + 1
    }
  }

  Some({
    ns,
    sn_start,
    sn_row_ptr,
    sn_rows,
    sn_val_ptr,
    sn_val: Array::make(total_val.to_int(), 0.0),
    a_to_sn_val,
    dep_ptr,
    dep_src,
    dep_p0,
    dep_p1,
    row_map,
    w_buf: Array::make(max_w * max_w, 0.0),
    u_buf: Array::make(max_m * max_w, 0.0),
    y_buf: Array::make(max_m, 0.0),
  })
}

///|
/// Left-Looking Supernodal BLAS-3 numeric LDL^T factorization with exact QDLDL
/// dynamic regularization (`d_k * sign < eps => d_k = delta * sign`).
fn qdldl_factor_supernodal(
  sn : SupernodalData,
  ax : Array[Double],
  d : Array[Double],
  dinv : Array[Double],
  dsigns_f : Array[Double],
  regularize_enable : Bool,
  regularize_eps : Double,
  regularize_delta : Double,
  budget~ : TimeBudget = TimeBudget::unlimited(),
) -> Bool raise QDLDLError {
  let sn_val = sn.sn_val
  let total_v = sn_val.length()
  for i in 0..<total_v {
    sn_val[i] = 0.0
  }
  let a_map = sn.a_to_sn_val
  for p in 0..<ax.length() {
    sn_val[a_map[p]] = ax[p]
  }
  let ns = sn.ns
  let sn_start = sn.sn_start
  let sn_row_ptr = sn.sn_row_ptr
  let sn_rows = sn.sn_rows
  let sn_val_ptr = sn.sn_val_ptr
  let dep_ptr = sn.dep_ptr
  let dep_src = sn.dep_src
  let dep_p0 = sn.dep_p0
  let dep_p1 = sn.dep_p1
  let row_map = sn.row_map
  let w_buf = sn.w_buf
  let u_buf = sn.u_buf
  let y_buf = sn.y_buf

  for j_sn in 0..<ns {
    if (j_sn & 63) == 0 && budget.is_expired() {
      return false
    }
    let j0 = sn_start[j_sn]
    let j1 = sn_start[j_sn + 1]
    let w_j = j1 - j0
    let rj0 = sn_row_ptr[j_sn]
    let m_j = sn_row_ptr[j_sn + 1] - rj0
    let vj0 = sn_val_ptr[j_sn]

    let ds = dep_ptr[j_sn]
    let de = dep_ptr[j_sn + 1]
    if ds < de {
      // Populate row_map for target supernode J
      for i in 0..<m_j {
        row_map[sn_rows[rj0 + i]] = i
      }
      for e in ds..<de {
        let k_sn = dep_src[e]
        let k0 = sn_start[k_sn]
        let w_k = sn_start[k_sn + 1] - k0
        let rk0 = sn_row_ptr[k_sn]
        let m_k = sn_row_ptr[k_sn + 1] - rk0
        let vk0 = sn_val_ptr[k_sn]
        let p0 = dep_p0[e]
        let p1 = dep_p1[e]
        let c_k = p1 - p0
        let r_k = m_k - p0

        // Fast contiguous check: all r_k rows of K map to a contiguous slice in R_J
        let dst_r0 = row_map[sn_rows[rk0 + p0]]
        let is_contig_rows = row_map[sn_rows[rk0 + m_k - 1]] - dst_r0 == r_k - 1

        if c_k == 1 {
          // Single-column update into J: col_j = sn_rows[rk0 + p0] - j0
          let col_j = sn_rows[rk0 + p0] - j0
          let pj_col = vj0 + col_j * m_j
          if w_k == 1 {
            let coef = d[k0] * sn_val[vk0 + p0]
            if coef != 0.0 {
              if is_contig_rows {
                let mut b = 0
                let rk4 = r_k - (r_k & 3)
                let src_base = vk0 + p0
                let dst_base = pj_col + dst_r0
                while b < rk4 {
                  sn_val[dst_base + b] -= sn_val[src_base + b] * coef
                  sn_val[dst_base + b + 1] -= sn_val[src_base + b + 1] * coef
                  sn_val[dst_base + b + 2] -= sn_val[src_base + b + 2] * coef
                  sn_val[dst_base + b + 3] -= sn_val[src_base + b + 3] * coef
                  b += 4
                }
                while b < r_k {
                  sn_val[dst_base + b] -= sn_val[src_base + b] * coef
                  b += 1
                }
              } else {
                for b in 0..<r_k {
                  sn_val[pj_col + row_map[sn_rows[rk0 + p0 + b]]] -= sn_val[vk0 +
                    p0 +
                    b] *
                    coef
                }
              }
            }
          } else {
            // Multiple columns of K updating 1 column of J: 4-way unrolled SAXPY
            for t in 0..<w_k {
              w_buf[t] = d[k0 + t] * sn_val[vk0 + t * m_k + p0]
            }
            if is_contig_rows {
              let dst_base = pj_col + dst_r0
              let mut t = 0
              let wk4 = w_k - (w_k & 3)
              while t < wk4 {
                let c0 = w_buf[t]
                let c1 = w_buf[t + 1]
                let c2 = w_buf[t + 2]
                let c3 = w_buf[t + 3]
                if c0 != 0.0 || c1 != 0.0 || c2 != 0.0 || c3 != 0.0 {
                  let s0 = vk0 + t * m_k + p0
                  let s1 = s0 + m_k
                  let s2 = s1 + m_k
                  let s3 = s2 + m_k
                  for b in 0..<r_k {
                    sn_val[dst_base + b] -= sn_val[s0 + b] * c0 +
                      sn_val[s1 + b] * c1 +
                      sn_val[s2 + b] * c2 +
                      sn_val[s3 + b] * c3
                  }
                }
                t += 4
              }
              while t < w_k {
                let ct = w_buf[t]
                if ct != 0.0 {
                  let st = vk0 + t * m_k + p0
                  for b in 0..<r_k {
                    sn_val[dst_base + b] -= sn_val[st + b] * ct
                  }
                }
                t += 1
              }
            } else {
              for b in 0..<r_k {
                u_buf[b] = 0.0
              }
              let mut t = 0
              let wk4 = w_k - (w_k & 3)
              while t < wk4 {
                let c0 = w_buf[t]
                let c1 = w_buf[t + 1]
                let c2 = w_buf[t + 2]
                let c3 = w_buf[t + 3]
                if c0 != 0.0 || c1 != 0.0 || c2 != 0.0 || c3 != 0.0 {
                  let s0 = vk0 + t * m_k + p0
                  let s1 = s0 + m_k
                  let s2 = s1 + m_k
                  let s3 = s2 + m_k
                  for b in 0..<r_k {
                    u_buf[b] += sn_val[s0 + b] * c0 +
                      sn_val[s1 + b] * c1 +
                      sn_val[s2 + b] * c2 +
                      sn_val[s3 + b] * c3
                  }
                }
                t += 4
              }
              while t < w_k {
                let ct = w_buf[t]
                if ct != 0.0 {
                  let st = vk0 + t * m_k + p0
                  for b in 0..<r_k {
                    u_buf[b] += sn_val[st + b] * ct
                  }
                }
                t += 1
              }
              for b in 0..<r_k {
                sn_val[pj_col + row_map[sn_rows[rk0 + p0 + b]]] -= u_buf[b]
              }
            }
          }
        } else {
          // Multi-column BLAS-3 GEMM update: W[t, a] = D_K[t] * L_K[p0 + a, t]
          for a in 0..<c_k {
            let a_off = a * w_k
            for t in 0..<w_k {
              w_buf[a_off + t] = d[k0 + t] * sn_val[vk0 + t * m_k + p0 + a]
            }
          }
          let is_contig_cols = sn_rows[rk0 + p1 - 1] - sn_rows[rk0 + p0] ==
            c_k - 1
          if is_contig_rows && is_contig_cols {
            // Direct in-place 4x4 register-tiled GEMM into P_J (zero scatter!)
            let col0 = sn_rows[rk0 + p0] - j0
            let mut a = 0
            while a + 3 < c_k {
              let p0_j = vj0 + (col0 + a) * m_j + dst_r0
              let p1_j = p0_j + m_j
              let p2_j = p1_j + m_j
              let p3_j = p2_j + m_j
              let wa0 = a * w_k
              let wa1 = wa0 + w_k
              let wa2 = wa1 + w_k
              let wa3 = wa2 + w_k
              // Small 4x4 diagonal triangle of rows a..a+3
              for t in 0..<w_k {
                let s_t = vk0 + t * m_k + p0
                let w0 = w_buf[wa0 + t]
                let w1 = w_buf[wa1 + t]
                let w2 = w_buf[wa2 + t]
                let w3 = w_buf[wa3 + t]
                let l0 = sn_val[s_t + a]
                let l1 = sn_val[s_t + a + 1]
                let l2 = sn_val[s_t + a + 2]
                let l3 = sn_val[s_t + a + 3]
                sn_val[p0_j + a] -= l0 * w0
                sn_val[p0_j + a + 1] -= l1 * w0
                sn_val[p0_j + a + 2] -= l2 * w0
                sn_val[p0_j + a + 3] -= l3 * w0
                sn_val[p1_j + a + 1] -= l1 * w1
                sn_val[p1_j + a + 2] -= l2 * w1
                sn_val[p1_j + a + 3] -= l3 * w1
                sn_val[p2_j + a + 2] -= l2 * w2
                sn_val[p2_j + a + 3] -= l3 * w2
                sn_val[p3_j + a + 3] -= l3 * w3
              }
              // L1-cache row-tiled (tile=64) 4x4 microkernel for rows a+4 .. r_k
              let mut b0 = a + 4
              while b0 < r_k {
                let bend = if b0 + 64 < r_k { b0 + 64 } else { r_k }
                let mut t = 0
                while t + 3 < w_k {
                  let s0 = vk0 + t * m_k + p0
                  let s1 = s0 + m_k
                  let s2 = s1 + m_k
                  let s3 = s2 + m_k
                  let w00 = w_buf[wa0 + t]
                  let w10 = w_buf[wa0 + t + 1]
                  let w20 = w_buf[wa0 + t + 2]
                  let w30 = w_buf[wa0 + t + 3]
                  let w01 = w_buf[wa1 + t]
                  let w11 = w_buf[wa1 + t + 1]
                  let w21 = w_buf[wa1 + t + 2]
                  let w31 = w_buf[wa1 + t + 3]
                  let w02 = w_buf[wa2 + t]
                  let w12 = w_buf[wa2 + t + 1]
                  let w22 = w_buf[wa2 + t + 2]
                  let w32 = w_buf[wa2 + t + 3]
                  let w03 = w_buf[wa3 + t]
                  let w13 = w_buf[wa3 + t + 1]
                  let w23 = w_buf[wa3 + t + 2]
                  let w33 = w_buf[wa3 + t + 3]
                  for b in b0..<bend {
                    let l0 = sn_val[s0 + b]
                    let l1 = sn_val[s1 + b]
                    let l2 = sn_val[s2 + b]
                    let l3 = sn_val[s3 + b]
                    sn_val[p0_j + b] -= l0 * w00 +
                      l1 * w10 +
                      l2 * w20 +
                      l3 * w30
                    sn_val[p1_j + b] -= l0 * w01 +
                      l1 * w11 +
                      l2 * w21 +
                      l3 * w31
                    sn_val[p2_j + b] -= l0 * w02 +
                      l1 * w12 +
                      l2 * w22 +
                      l3 * w32
                    sn_val[p3_j + b] -= l0 * w03 +
                      l1 * w13 +
                      l2 * w23 +
                      l3 * w33
                  }
                  t += 4
                }
                while t < w_k {
                  let st = vk0 + t * m_k + p0
                  let w0 = w_buf[wa0 + t]
                  let w1 = w_buf[wa1 + t]
                  let w2 = w_buf[wa2 + t]
                  let w3 = w_buf[wa3 + t]
                  for b in b0..<bend {
                    let lb = sn_val[st + b]
                    sn_val[p0_j + b] -= lb * w0
                    sn_val[p1_j + b] -= lb * w1
                    sn_val[p2_j + b] -= lb * w2
                    sn_val[p3_j + b] -= lb * w3
                  }
                  t += 1
                }
                b0 = bend
              }
              a += 4
            }
            while a < c_k {
              let pa_j = vj0 + (col0 + a) * m_j + dst_r0
              let wa = a * w_k
              let mut t = 0
              let wk4 = w_k - (w_k & 3)
              while t < wk4 {
                let s0 = vk0 + t * m_k + p0
                let s1 = s0 + m_k
                let s2 = s1 + m_k
                let s3 = s2 + m_k
                let c0 = w_buf[wa + t]
                let c1 = w_buf[wa + t + 1]
                let c2 = w_buf[wa + t + 2]
                let c3 = w_buf[wa + t + 3]
                for b in a..<r_k {
                  sn_val[pa_j + b] -= sn_val[s0 + b] * c0 +
                    sn_val[s1 + b] * c1 +
                    sn_val[s2 + b] * c2 +
                    sn_val[s3 + b] * c3
                }
                t += 4
              }
              while t < w_k {
                let st = vk0 + t * m_k + p0
                let ct = w_buf[wa + t]
                if ct != 0.0 {
                  for b in a..<r_k {
                    sn_val[pa_j + b] -= sn_val[st + b] * ct
                  }
                }
                t += 1
              }
              a += 1
            }
          } else {
            // General non-contiguous scatter: 4-col GEMM into dense scratch u_buf, then scatter once!
            let mut a = 0
            while a + 3 < c_k {
              let u0 = a * r_k
              let u1 = u0 + r_k
              let u2 = u1 + r_k
              let u3 = u2 + r_k
              for b in a..<r_k {
                u_buf[u0 + b] = 0.0
                u_buf[u1 + b] = 0.0
                u_buf[u2 + b] = 0.0
                u_buf[u3 + b] = 0.0
              }
              let wa0 = a * w_k
              let wa1 = wa0 + w_k
              let wa2 = wa1 + w_k
              let wa3 = wa2 + w_k
              let mut b0 = a
              while b0 < r_k {
                let bend = if b0 + 64 < r_k { b0 + 64 } else { r_k }
                let mut t = 0
                while t + 3 < w_k {
                  let s0 = vk0 + t * m_k + p0
                  let s1 = s0 + m_k
                  let s2 = s1 + m_k
                  let s3 = s2 + m_k
                  let w00 = w_buf[wa0 + t]
                  let w10 = w_buf[wa0 + t + 1]
                  let w20 = w_buf[wa0 + t + 2]
                  let w30 = w_buf[wa0 + t + 3]
                  let w01 = w_buf[wa1 + t]
                  let w11 = w_buf[wa1 + t + 1]
                  let w21 = w_buf[wa1 + t + 2]
                  let w31 = w_buf[wa1 + t + 3]
                  let w02 = w_buf[wa2 + t]
                  let w12 = w_buf[wa2 + t + 1]
                  let w22 = w_buf[wa2 + t + 2]
                  let w32 = w_buf[wa2 + t + 3]
                  let w03 = w_buf[wa3 + t]
                  let w13 = w_buf[wa3 + t + 1]
                  let w23 = w_buf[wa3 + t + 2]
                  let w33 = w_buf[wa3 + t + 3]
                  for b in b0..<bend {
                    let l0 = sn_val[s0 + b]
                    let l1 = sn_val[s1 + b]
                    let l2 = sn_val[s2 + b]
                    let l3 = sn_val[s3 + b]
                    u_buf[u0 + b] += l0 * w00 + l1 * w10 + l2 * w20 + l3 * w30
                    u_buf[u1 + b] += l0 * w01 + l1 * w11 + l2 * w21 + l3 * w31
                    u_buf[u2 + b] += l0 * w02 + l1 * w12 + l2 * w22 + l3 * w32
                    u_buf[u3 + b] += l0 * w03 + l1 * w13 + l2 * w23 + l3 * w33
                  }
                  t += 4
                }
                while t < w_k {
                  let st = vk0 + t * m_k + p0
                  let w0 = w_buf[wa0 + t]
                  let w1 = w_buf[wa1 + t]
                  let w2 = w_buf[wa2 + t]
                  let w3 = w_buf[wa3 + t]
                  for b in b0..<bend {
                    let lb = sn_val[st + b]
                    u_buf[u0 + b] += lb * w0
                    u_buf[u1 + b] += lb * w1
                    u_buf[u2 + b] += lb * w2
                    u_buf[u3 + b] += lb * w3
                  }
                  t += 1
                }
                b0 = bend
              }
              let pj0 = vj0 + (sn_rows[rk0 + p0 + a] - j0) * m_j
              let pj1 = vj0 + (sn_rows[rk0 + p0 + a + 1] - j0) * m_j
              let pj2 = vj0 + (sn_rows[rk0 + p0 + a + 2] - j0) * m_j
              let pj3 = vj0 + (sn_rows[rk0 + p0 + a + 3] - j0) * m_j
              sn_val[pj0 + row_map[sn_rows[rk0 + p0 + a]]] -= u_buf[u0 + a]
              sn_val[pj0 + row_map[sn_rows[rk0 + p0 + a + 1]]] -= u_buf[u0 +
                a +
                1]
              sn_val[pj0 + row_map[sn_rows[rk0 + p0 + a + 2]]] -= u_buf[u0 +
                a +
                2]
              sn_val[pj0 + row_map[sn_rows[rk0 + p0 + a + 3]]] -= u_buf[u0 +
                a +
                3]
              sn_val[pj1 + row_map[sn_rows[rk0 + p0 + a + 1]]] -= u_buf[u1 +
                a +
                1]
              sn_val[pj1 + row_map[sn_rows[rk0 + p0 + a + 2]]] -= u_buf[u1 +
                a +
                2]
              sn_val[pj1 + row_map[sn_rows[rk0 + p0 + a + 3]]] -= u_buf[u1 +
                a +
                3]
              sn_val[pj2 + row_map[sn_rows[rk0 + p0 + a + 2]]] -= u_buf[u2 +
                a +
                2]
              sn_val[pj2 + row_map[sn_rows[rk0 + p0 + a + 3]]] -= u_buf[u2 +
                a +
                3]
              sn_val[pj3 + row_map[sn_rows[rk0 + p0 + a + 3]]] -= u_buf[u3 +
                a +
                3]
              for b in (a + 4)..<r_k {
                let rj = row_map[sn_rows[rk0 + p0 + b]]
                sn_val[pj0 + rj] -= u_buf[u0 + b]
                sn_val[pj1 + rj] -= u_buf[u1 + b]
                sn_val[pj2 + rj] -= u_buf[u2 + b]
                sn_val[pj3 + rj] -= u_buf[u3 + b]
              }
              a += 4
            }
            while a < c_k {
              let ua = a * r_k
              for b in a..<r_k {
                u_buf[ua + b] = 0.0
              }
              let wa = a * w_k
              let mut t = 0
              let wk4 = w_k - (w_k & 3)
              while t < wk4 {
                let s0 = vk0 + t * m_k + p0
                let s1 = s0 + m_k
                let s2 = s1 + m_k
                let s3 = s2 + m_k
                let c0 = w_buf[wa + t]
                let c1 = w_buf[wa + t + 1]
                let c2 = w_buf[wa + t + 2]
                let c3 = w_buf[wa + t + 3]
                for b in a..<r_k {
                  u_buf[ua + b] += sn_val[s0 + b] * c0 +
                    sn_val[s1 + b] * c1 +
                    sn_val[s2 + b] * c2 +
                    sn_val[s3 + b] * c3
                }
                t += 4
              }
              while t < w_k {
                let st = vk0 + t * m_k + p0
                let ct = w_buf[wa + t]
                if ct != 0.0 {
                  for b in a..<r_k {
                    u_buf[ua + b] += sn_val[st + b] * ct
                  }
                }
                t += 1
              }
              let pja = vj0 + (sn_rows[rk0 + p0 + a] - j0) * m_j
              for b in a..<r_k {
                sn_val[pja + row_map[sn_rows[rk0 + p0 + b]]] -= u_buf[ua + b]
              }
              a += 1
            }
          }
        }
      }
    }

    // Factor diagonal panel P_J (m_j x w_j) in-place with exact QDLDL dynamic regularization
    for t in 0..<w_j {
      let col_t = vj0 + t * m_j
      let mut dt = sn_val[col_t + t]
      if regularize_enable {
        let sign = dsigns_f[j0 + t]
        if dt * sign < regularize_eps {
          dt = regularize_delta * sign
        }
      }
      if dt == 0.0 {
        raise QDLDLError::ZeroPivot
      }
      d[j0 + t] = dt
      let inv_dt = 1.0 / dt
      dinv[j0 + t] = inv_dt
      sn_val[col_t + t] = 1.0
      let t1 = t + 1
      if t1 < m_j {
        for i in t1..<m_j {
          let yi = sn_val[col_t + i]
          y_buf[i] = yi
          sn_val[col_t + i] = yi * inv_dt
        }
        // Rank-1 update of remaining columns c in t1..<w_j (4-col unrolled!)
        let mut c = t1
        while c + 3 < w_j {
          let yc0 = y_buf[c]
          let yc1 = y_buf[c + 1]
          let yc2 = y_buf[c + 2]
          let yc3 = y_buf[c + 3]
          let p0_c = vj0 + c * m_j
          let p1_c = p0_c + m_j
          let p2_c = p1_c + m_j
          let p3_c = p2_c + m_j
          sn_val[p0_c + c] -= sn_val[col_t + c] * yc0
          sn_val[p0_c + c + 1] -= sn_val[col_t + c + 1] * yc0
          sn_val[p0_c + c + 2] -= sn_val[col_t + c + 2] * yc0
          sn_val[p0_c + c + 3] -= sn_val[col_t + c + 3] * yc0
          sn_val[p1_c + c + 1] -= sn_val[col_t + c + 1] * yc1
          sn_val[p1_c + c + 2] -= sn_val[col_t + c + 2] * yc1
          sn_val[p1_c + c + 3] -= sn_val[col_t + c + 3] * yc1
          sn_val[p2_c + c + 2] -= sn_val[col_t + c + 2] * yc2
          sn_val[p2_c + c + 3] -= sn_val[col_t + c + 3] * yc2
          sn_val[p3_c + c + 3] -= sn_val[col_t + c + 3] * yc3
          for i in (c + 4)..<m_j {
            let lt = sn_val[col_t + i]
            sn_val[p0_c + i] -= lt * yc0
            sn_val[p1_c + i] -= lt * yc1
            sn_val[p2_c + i] -= lt * yc2
            sn_val[p3_c + i] -= lt * yc3
          }
          c += 4
        }
        while c < w_j {
          let yc = y_buf[c]
          if yc != 0.0 {
            let pc = vj0 + c * m_j
            for i in c..<m_j {
              sn_val[pc + i] -= sn_val[col_t + i] * yc
            }
          }
          c += 1
        }
      }
    }
  }
  true
}

///|
/// Supernodal forward/backward triangular solve `(L + I) D (L + I)^T x = b` in-place.
fn qdldl_solve_supernodal(
  sn : SupernodalData,
  dinv : Array[Double],
  b : Array[Double],
) -> Unit {
  let ns = sn.ns
  let sn_start = sn.sn_start
  let sn_row_ptr = sn.sn_row_ptr
  let sn_rows = sn.sn_rows
  let sn_val_ptr = sn.sn_val_ptr
  let sn_val = sn.sn_val
  let y_buf = sn.y_buf

  // Forward solve: (L + I) y = b
  for s in 0..<ns {
    let j0 = sn_start[s]
    let j1 = sn_start[s + 1]
    let w = j1 - j0
    let r0 = sn_row_ptr[s]
    let m = sn_row_ptr[s + 1] - r0
    let h = m - w
    let v0 = sn_val_ptr[s]
    // Unit lower-triangular solve on diagonal block w x w
    for t in 0..<w {
      let bt = b[j0 + t]
      if bt != 0.0 {
        let ct = v0 + t * m
        for i in (t + 1)..<w {
          b[j0 + i] -= sn_val[ct + i] * bt
        }
      }
    }
    // Dense off-diagonal GEMV (4-col unrolled stride-1!) + single scatter
    if h > 0 {
      if w == 1 {
        let bt = b[j0]
        if bt != 0.0 {
          let ct = v0 + 1
          let rr = r0 + 1
          for i in 0..<h {
            b[sn_rows[rr + i]] -= sn_val[ct + i] * bt
          }
        }
      } else {
        for i in 0..<h {
          y_buf[i] = 0.0
        }
        let mut t = 0
        let w4 = w - (w & 3)
        while t < w4 {
          let b0 = b[j0 + t]
          let b1 = b[j0 + t + 1]
          let b2 = b[j0 + t + 2]
          let b3 = b[j0 + t + 3]
          if b0 != 0.0 || b1 != 0.0 || b2 != 0.0 || b3 != 0.0 {
            let c0 = v0 + t * m + w
            let c1 = c0 + m
            let c2 = c1 + m
            let c3 = c2 + m
            for i in 0..<h {
              y_buf[i] += sn_val[c0 + i] * b0 +
                sn_val[c1 + i] * b1 +
                sn_val[c2 + i] * b2 +
                sn_val[c3 + i] * b3
            }
          }
          t += 4
        }
        while t < w {
          let bt = b[j0 + t]
          if bt != 0.0 {
            let ct = v0 + t * m + w
            for i in 0..<h {
              y_buf[i] += sn_val[ct + i] * bt
            }
          }
          t += 1
        }
        let rr = r0 + w
        for i in 0..<h {
          b[sn_rows[rr + i]] -= y_buf[i]
        }
      }
    }
  }

  // Combined D^{-1} and backward solve: (L + I)^T x = D^{-1} y
  let mut s = ns - 1
  while s >= 0 {
    let j0 = sn_start[s]
    let j1 = sn_start[s + 1]
    let w = j1 - j0
    let r0 = sn_row_ptr[s]
    let m = sn_row_ptr[s + 1] - r0
    let h = m - w
    let v0 = sn_val_ptr[s]
    for t in 0..<w {
      b[j0 + t] *= dinv[j0 + t]
    }
    if h > 0 {
      if w == 1 {
        let ct = v0 + 1
        let rr = r0 + 1
        let mut acc = b[j0]
        for i in 0..<h {
          acc -= sn_val[ct + i] * b[sn_rows[rr + i]]
        }
        b[j0] = acc
      } else {
        let rr = r0 + w
        for i in 0..<h {
          y_buf[i] = b[sn_rows[rr + i]]
        }
        let h4 = h - (h & 3)
        for t in 0..<w {
          let ct = v0 + t * m + w
          let mut s0 = 0.0
          let mut s1 = 0.0
          let mut s2 = 0.0
          let mut s3 = 0.0
          let mut i = 0
          while i < h4 {
            s0 += sn_val[ct + i] * y_buf[i]
            s1 += sn_val[ct + i + 1] * y_buf[i + 1]
            s2 += sn_val[ct + i + 2] * y_buf[i + 2]
            s3 += sn_val[ct + i + 3] * y_buf[i + 3]
            i += 4
          }
          let mut acc = s0 + s1 + s2 + s3
          while i < h {
            acc += sn_val[ct + i] * y_buf[i]
            i += 1
          }
          b[j0 + t] -= acc
        }
      }
    }
    // Unit upper-triangular solve on diagonal block w x w
    let mut t = w - 1
    while t >= 0 {
      let ct = v0 + t * m
      let mut acc = b[j0 + t]
      for i in (t + 1)..<w {
        acc -= sn_val[ct + i] * b[j0 + i]
      }
      b[j0 + t] = acc
      t -= 1
    }
    s -= 1
  }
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
  budget~ : TimeBudget = TimeBudget::unlimited(),
) -> Bool raise QDLDLError {
  if n == 0 {
    return true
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
    if (k & 255) == 0 && budget.is_expired() {
      return false
    }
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
  true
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
  let supernodal = SupernodalData::try_build(
    n,
    a,
    l.colptr,
    l.rowval,
    etree,
    lnz,
    sum_lnz,
  )
  let (l_row_ptr, l_row_col, l_tail_start) = match supernodal {
    Some(_) => ([], [], [])
    None => {
      let (rp, rc) = qdldl_build_l_row_pattern(n, l.colptr, l.rowval)
      let ts = qdldl_build_l_tail_start(n, l.colptr, l.rowval)
      (rp, rc, ts)
    }
  }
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
    supernodal,
  }
  if opts.logical {
    for i in 0..<l.nzval.length() {
      l.nzval[i] = 1.0
    }
  } else {
    match supernodal {
      Some(sn) =>
        ignore(
          qdldl_factor_supernodal(
            sn,
            a.nzval,
            d,
            dinv,
            dsigns_f,
            opts.regularize_enable,
            opts.regularize_eps,
            opts.regularize_delta,
          ),
        )
      None =>
        ignore(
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
          ),
        )
    }
  }
  { perm, l, d, dinv, workspace, is_symbolic: opts.logical, }
}

///|
fn QDLDLFactorisation::factor_values_slice(
  self : QDLDLFactorisation,
) -> Array[Double] {
  match self.workspace.supernodal {
    Some(sn) => sn.sn_val
    None => self.l.nzval
  }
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
  match self.workspace.supernodal {
    Some(sn) => qdldl_solve_supernodal(sn, self.dinv, tmp)
    None =>
      qdldl_solve_permuted(
        n,
        self.l.colptr,
        self.l.rowval,
        self.l.nzval,
        self.workspace.l_tail_start,
        self.dinv,
        tmp,
      )
  }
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
  match self.workspace.supernodal {
    Some(sn) => qdldl_solve_supernodal(sn, self.dinv, tmp)
    None =>
      qdldl_solve_permuted(
        n,
        self.l.colptr,
        self.l.rowval,
        self.l.nzval,
        self.workspace.l_tail_start,
        self.dinv,
        tmp,
      )
  }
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
  budget~ : TimeBudget = TimeBudget::unlimited(),
) -> Bool raise QDLDLError {
  self.is_symbolic = false
  let ws = self.workspace
  let a = ws.triua
  match ws.supernodal {
    Some(sn) =>
      qdldl_factor_supernodal(
        sn,
        a.nzval,
        self.d,
        self.dinv,
        ws.dsigns_f,
        ws.regularize_enable,
        ws.regularize_eps,
        ws.regularize_delta,
        budget~,
      )
    None =>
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
        budget~,
      )
  }
}

///|
fn QDLDLFactorisation::nnga(self : QDLDLFactorisation) -> Int32 {
  self.workspace.triua.nnz()
}

///|
fn QDLDLFactorisation::nnzl(self : QDLDLFactorisation) -> Int32 {
  self.l.nnz()
}
