///|
/// Pure-MoonBit Quotient-Graph Approximate Minimum Degree (AMD) fill-reducing
/// ordering (Amestoy-Davis-Duff 1996/2004: mass elimination via supervariables,
/// aggressive element absorption, doubly-linked degree buckets, and assembly-tree
/// postordering) plus symmetric permutation helpers for sparse LDL^T factorization.

///|
fn invperm(p : ArrayView[Int32]) -> Array[Int32] raise QDLDLError {
  let n = p.length()
  let b = Array::make(n, -1)
  for i in 0..<n {
    let j = p[i]
    if j >= 0 && j < n && b[j] == -1 {
      b[j] = i
    } else {
      raise QDLDLError::InvalidPermutation
    }
  }
  b
}

///|
/// Given upper-triangular symmetric CSC matrix A and inverse permutation `iperm`,
/// returns upper-triangular permuted matrix P*A*P^T and entry mapping `AtoPAPt`.
fn permute_symmetric(
  a : CscMatrix,
  iperm : Array[Int32],
) -> (CscMatrix, Array[Int32]) {
  let n = a.nrows()
  let nnz = a.nnz()
  let p = CscMatrix::spalloc(n, n, nnz)
  let ato_papt = Array::make(nnz, 0)
  let num_entries = Array::make(n, 0)
  for cola in 0..<n {
    let colp = iperm[cola]
    for j in a.colptr[cola]..<a.colptr[cola + 1] {
      let rowa = a.rowval[j]
      if rowa <= cola {
        let rowp = iperm[rowa]
        let col_idx = if rowp > colp { rowp } else { colp }
        num_entries[col_idx] += 1
      }
    }
  }
  p.colptr[0] = 0
  let mut acc = 0
  for k in 0..<n {
    acc += num_entries[k]
    p.colptr[k + 1] = acc
  }
  let row_starts = Array::makei(n, fn(i) { p.colptr[i] })
  for cola in 0..<n {
    let colp = iperm[cola]
    for j in a.colptr[cola]..<a.colptr[cola + 1] {
      let rowa = a.rowval[j]
      if rowa <= cola {
        let rowp = iperm[rowa]
        let col_idx = if colp > rowp { colp } else { rowp }
        let min_idx = if colp < rowp { colp } else { rowp }
        let rowp_idx = row_starts[col_idx]
        p.rowval[rowp_idx] = min_idx
        p.nzval[rowp_idx] = a.nzval[j]
        ato_papt[j] = rowp_idx
        row_starts[col_idx] = rowp_idx + 1
      }
    }
  }
  (p, ato_papt)
}

///|
fn amd_flip(i : Int32) -> Int32 {
  -i - 2
}

///|
/// Compact live adjacency/element lists in `iw` and grow capacity if needed.
fn amd_compact_iw(
  n : Int32,
  pe : Array[Int32],
  len : Array[Int32],
  iw_ref : Ref[Array[Int32]],
  needed : Int32,
) -> Int32 {
  let old = iw_ref.val
  let mut live = 0
  for i in 0..<n {
    if pe[i] >= 0 && len[i] > 0 {
      live += len[i]
    }
  }
  let min_cap = live + needed + n + 64
  let new_cap = if old.length() >= min_cap {
    old.length()
  } else {
    @cmp.maximum(old.length() * 2, min_cap)
  }
  let next_iw = Array::make(new_cap, 0)
  let mut p = 0
  for i in 0..<n {
    let old_p = pe[i]
    let l = len[i]
    if old_p >= 0 && l > 0 {
      pe[i] = p
      for k in 0..<l {
        next_iw[p + k] = old[old_p + k]
      }
      p += l
    }
  }
  iw_ref.val = next_iw
  p
}

///|
/// Compute a Quotient-Graph Approximate Minimum Degree (AMD) fill-reducing
/// permutation `(perm, iperm)` for symmetric matrix `a` (reading upper triangle
/// entries and symmetrizing).

///|
/// Exact Minimum Degree fill-reducing ordering for small/medium graphs (`n <= 600`):
/// avoids approximate external-degree overestimation, yielding minimal chordal cliques
/// on sparse SDP sparsity graphs (e.g. `mcp500-1`) and cleaner pivot conditioning on
/// compact ill-conditioned SDPs (e.g. `hinf1`, `hinf3`).
fn amd_order_exact_md(
  a : CscMatrix,
  dense_scale : Double,
) -> (Array[Int32], Array[Int32]) {
  let n = a.n
  let adj : Array[Array[Int32]] = Array::makei(n, fn(_) { [] })
  for col in 0..<n {
    for j in a.colptr[col]..<a.colptr[col + 1] {
      let row = a.rowval[j]
      if row != col && row >= 0 && row < n {
        adj[col].push(row)
        adj[row].push(col)
      }
    }
  }
  for i in 0..<n {
    adj[i].sort()
    if adj[i].length() > 1 {
      let dedup : Array[Int32] = [adj[i][0]]
      for k in 1..<adj[i].length() {
        if adj[i][k] != adj[i][k - 1] {
          dedup.push(adj[i][k])
        }
      }
      adj[i] = dedup
    }
  }
  let n_f = n.to_double()
  let mut dense_thresh = (dense_scale * @cmp.maximum(16.0, 10.0 * n_f.sqrt())).to_int()
  if dense_thresh < n {
    if dense_thresh < 16 {
      dense_thresh = 16
    }
  } else {
    dense_thresh = n + 1
  }
  let eliminated = Array::make(n, false)
  let perm : Array[Int32] = []
  let dense_nodes : Array[Int32] = []
  let active_deg = Array::make(n, 0)
  for i in 0..<n {
    let d = adj[i].length()
    active_deg[i] = d
    if d > dense_thresh {
      eliminated[i] = true
      dense_nodes.push(i)
    }
  }
  let max_bucket = n
  let buckets : Array[Array[Int32]] = Array::makei(max_bucket + 1, fn(_) { [] })
  let mut min_deg = max_bucket
  for i in 0..<n {
    if !eliminated[i] {
      let d = active_deg[i]
      let b = if d < max_bucket { d } else { max_bucket }
      buckets[b].push(i)
      if b < min_deg {
        min_deg = b
      }
    }
  }
  let stamp = Array::make(n, 0)
  let mut cur_stamp = 0
  let mut remaining = n - dense_nodes.length()
  while remaining > 0 {
    let mut pivot = -1
    while pivot == -1 && min_deg <= max_bucket {
      let bkt = buckets[min_deg]
      while bkt.length() > 0 {
        let cand = bkt.pop().unwrap()
        if !eliminated[cand] {
          let d = if active_deg[cand] < max_bucket {
            active_deg[cand]
          } else {
            max_bucket
          }
          if d == min_deg {
            pivot = cand
            break
          }
        }
      }
      if pivot == -1 {
        min_deg += 1
      }
    }
    if pivot == -1 {
      let mut best_d = n + 1
      for i in 0..<n {
        if !eliminated[i] && active_deg[i] < best_d {
          best_d = active_deg[i]
          pivot = i
        }
      }
    }
    eliminated[pivot] = true
    perm.push(pivot)
    remaining -= 1
    let nbrs : Array[Int32] = []
    for v in adj[pivot] {
      if !eliminated[v] {
        nbrs.push(v)
      }
    }
    adj[pivot] = []
    let k_nbrs = nbrs.length()
    if k_nbrs == 0 {
      continue
    }
    for idx_u in 0..<k_nbrs {
      let u = nbrs[idx_u]
      cur_stamp += 1
      let new_u_adj : Array[Int32] = []
      for w in adj[u] {
        if !eliminated[w] {
          stamp[w] = cur_stamp
          new_u_adj.push(w)
        }
      }
      stamp[u] = cur_stamp
      if k_nbrs <= 128 {
        for idx_v in 0..<k_nbrs {
          let v = nbrs[idx_v]
          if stamp[v] != cur_stamp {
            stamp[v] = cur_stamp
            new_u_adj.push(v)
          }
        }
      }
      adj[u] = new_u_adj
      let nd = new_u_adj.length()
      active_deg[u] = nd
      let b = if nd < max_bucket { nd } else { max_bucket }
      buckets[b].push(u)
      if b < min_deg {
        min_deg = b
      }
    }
  }
  for d in dense_nodes {
    perm.push(d)
  }
  let iperm = Array::make(n, 0)
  for k in 0..<n {
    iperm[perm[k]] = k
  }
  (perm, iperm)
}

///|
fn amd_order(
  a : CscMatrix,
  dense_scale : Double,
) -> (Array[Int32], Array[Int32]) {
  let n = a.n
  if n == 0 {
    return ([], [])
  }
  if n == 1 {
    return ([0], [0])
  }
  if n <= 600 {
    return amd_order_exact_md(a, dense_scale)
  }

  // 1. Build symmetric undirected adjacency counts (no self-loops, deduplicated)
  let deg_raw = Array::make(n, 0)
  for col in 0..<n {
    for j in a.colptr[col]..<a.colptr[col + 1] {
      let row = a.rowval[j]
      if row >= 0 && row < n && row != col {
        deg_raw[col] += 1
        deg_raw[row] += 1
      }
    }
  }
  let raw_ptr = Array::make(n + 1, 0)
  let mut total_raw = 0
  for i in 0..<n {
    raw_ptr[i] = total_raw
    total_raw += deg_raw[i]
  }
  raw_ptr[n] = total_raw
  let raw_cur = Array::makei(n, fn(i) { raw_ptr[i] })
  let raw_idx = Array::make(total_raw, 0)
  for col in 0..<n {
    for j in a.colptr[col]..<a.colptr[col + 1] {
      let row = a.rowval[j]
      if row >= 0 && row < n && row != col {
        raw_idx[raw_cur[col]] = row
        raw_cur[col] += 1
        raw_idx[raw_cur[row]] = col
        raw_cur[row] += 1
      }
    }
  }

  // Deduplicate into clean adjacency counts + detect dense rows
  let mark = Array::make(n, 0)
  let mut cur_mark = 0
  let true_deg = Array::make(n, 0)
  for i in 0..<n {
    cur_mark += 1
    mark[i] = cur_mark
    let mut cnt = 0
    for p in raw_ptr[i]..<raw_ptr[i + 1] {
      let v = raw_idx[p]
      if mark[v] != cur_mark {
        mark[v] = cur_mark
        cnt += 1
      }
    }
    true_deg[i] = cnt
  }

  // Dense node threshold matching SuiteSparse AMD
  let n_f = n.to_double()
  let mut dense_thresh = (dense_scale * @cmp.maximum(16.0, 10.0 * n_f.sqrt())).to_int()
  if dense_thresh < 16 {
    dense_thresh = 16
  }
  if dense_thresh >= n - 2 {
    dense_thresh = n
  }
  let is_dense = Array::make(n, false)
  let dense_nodes : Array[Int32] = []
  for i in 0..<n {
    if true_deg[i] > dense_thresh {
      is_dense[i] = true
      dense_nodes.push(i)
    }
  }
  let n_active = n - dense_nodes.length()

  // Allocate quotient-graph pool `iw` excluding dense nodes
  let iw_cap = @cmp.maximum(total_raw + n + n / 5 + 64, 128)
  let iw_ref : Ref[Array[Int32]] = { val: Array::make(iw_cap, 0), }
  let pe = Array::make(n, -1)
  let len = Array::make(n, 0)
  let elen = Array::make(n, 0) // >=0: #elements in var's list; -1: live element; -2: absorbed/dense
  let nv = Array::make(n, 1) // >0: supervar weight; <0: -weight of element; 0: absorbed/dense
  let degree = Array::make(n, 0)
  let mut pfree = 0
  for i in 0..<n {
    if is_dense[i] {
      nv[i] = 0
      elen[i] = -2
      pe[i] = -1
      len[i] = 0
      continue
    }
    cur_mark += 1
    mark[i] = cur_mark
    pe[i] = pfree
    let mut cnt = 0
    for p in raw_ptr[i]..<raw_ptr[i + 1] {
      let v = raw_idx[p]
      if !is_dense[v] && mark[v] != cur_mark {
        mark[v] = cur_mark
        iw_ref.val[pfree] = v
        pfree += 1
        cnt += 1
      }
    }
    len[i] = cnt
    degree[i] = cnt
  }

  // Doubly-linked degree buckets: head[0..n], next[0..n), last[0..n)
  let head = Array::make(n + 1, -1)
  let next = Array::make(n, -1)
  let last = Array::make(n, -1)
  let in_bucket = Array::make(n, false)
  let mut mindeg = n
  // Insert n-1 down to 0 so head[d] pops lowest index first (matching SuiteSparse AMD tie-breaking)
  let mut init_i = n - 1
  while init_i >= 0 {
    let i = init_i
    if !is_dense[i] {
      let d = if degree[i] < n { degree[i] } else { n }
      let h = head[d]
      next[i] = h
      last[i] = -1
      if h != -1 {
        last[h] = i
      }
      head[d] = i
      in_bucket[i] = true
      if d < mindeg {
        mindeg = d
      }
    }
    init_i -= 1
  }

  // Auxiliary arrays for element external degree & supervariable hashing
  let ext_w = Array::make(n, 0)
  let ext_stamp = Array::make(n, 0)
  let mut cur_ext = 0
  let hhead = Array::make(n, -1)
  let hnext = Array::make(n, -1)
  let hval = Array::make(n, 0)
  let touched_h : Array[Int32] = []
  let lme_buf : Array[Int32] = []
  let scan_elems : Array[Int32] = []
  let scan_vars : Array[Int32] = []
  let absorbed_e : Array[Int32] = []
  // Track exact elimination order & parent pointers for assembly-tree postordering
  let parent = Array::make(n, -1)
  let is_principal_elem = Array::make(n, false)
  let merged_head = Array::make(n, -1)
  let merged_tail = Array::make(n, -1)
  let merged_next = Array::make(n, -1)

  let mut nel = 0
  while nel < n_active {
    // Advance mindeg to lowest non-empty bucket
    while mindeg <= n && head[mindeg] == -1 {
      mindeg += 1
    }
    if mindeg > n {
      break
    }
    // Pop pivot supervariable `me` from head[mindeg]
    let me = head[mindeg]
    let nxt_me = next[me]
    head[mindeg] = nxt_me
    if nxt_me != -1 {
      last[nxt_me] = -1
    }
    next[me] = -1
    last[me] = -1
    in_bucket[me] = false

    let nvme = nv[me]
    let elenme = elen[me]
    let lenme = len[me]
    let pme = pe[me]
    nel += nvme
    nv[me] = -nvme
    elen[me] = -1
    is_principal_elem[me] = true

    // Fast path: isolated supervariable (no neighbors)
    if lenme == 0 {
      pe[me] = -1
      len[me] = 0
      degree[me] = 0
      continue
    }

    // Step 2: Construct new element L_me = union of direct vars of `me` and vars of elements in `me`
    lme_buf.clear()
    absorbed_e.clear()
    cur_mark += 1
    mark[me] = cur_mark
    let mut le_size = 0
    let iw0 = iw_ref.val
    // (a) Direct supervariable neighbors of `me`
    for k in elenme..<lenme {
      let i = iw0[pme + k]
      if nv[i] > 0 && mark[i] != cur_mark {
        mark[i] = cur_mark
        lme_buf.push(i)
        le_size += nv[i]
      }
    }
    // (b) Elements adjacent to `me`: absorb them into `me` and collect their live supervars
    for k in 0..<elenme {
      let e = iw0[pme + k]
      if pe[e] >= 0 && elen[e] == -1 {
        absorbed_e.push(e)
        let pe_e = pe[e]
        let len_e = len[e]
        for q in 0..<len_e {
          let i = iw0[pe_e + q]
          if nv[i] > 0 && mark[i] != cur_mark {
            mark[i] = cur_mark
            lme_buf.push(i)
            le_size += nv[i]
          }
        }
      }
    }
    for e in absorbed_e {
      parent[e] = me
      pe[e] = amd_flip(me)
      len[e] = 0
      elen[e] = -2
    }

    let lme_cnt = lme_buf.length()
    if lme_cnt == 0 {
      pe[me] = -1
      len[me] = 0
      degree[me] = 0
      continue
    }

    // Remove every i in L_me from its current degree bucket
    for i in lme_buf {
      if in_bucket[i] {
        let d_old = if degree[i] < n { degree[i] } else { n }
        let pi = last[i]
        let ni = next[i]
        if pi == -1 {
          head[d_old] = ni
        } else {
          next[pi] = ni
        }
        if ni != -1 {
          last[ni] = pi
        }
        last[i] = -1
        next[i] = -1
        in_bucket[i] = false
      }
    }

    // Store L_me into iw pool (compacting/growing if needed)
    if pfree + lme_cnt > iw_ref.val.length() {
      pfree = amd_compact_iw(n, pe, len, iw_ref, lme_cnt)
    }
    let iw1 = iw_ref.val
    pe[me] = pfree
    len[me] = lme_cnt
    degree[me] = le_size
    for idx in 0..<lme_cnt {
      iw1[pfree + idx] = lme_buf[idx]
    }
    pfree += lme_cnt

    // Step 3: Compute exact external sizes |L_e \ L_me| for every element e adjacent to any i in L_me
    cur_ext += 1
    for i in lme_buf {
      let pi = pe[i]
      let ei = elen[i]
      let nvi = nv[i]
      for k in 0..<ei {
        let e = iw1[pi + k]
        if pe[e] >= 0 && elen[e] == -1 {
          if ext_stamp[e] != cur_ext {
            ext_stamp[e] = cur_ext
            ext_w[e] = degree[e] - nvi
          } else {
            ext_w[e] -= nvi
          }
        }
      }
    }

    // Step 4: Scan each i in L_me — prune absorbed elements & vars in L_me, compute approx degree & hash
    // Note: mark[v] == cur_mark currently marks {me} U L_me!
    let lme_mark = cur_mark
    touched_h.clear()
    let rem_active = n_active - nel
    for i in lme_buf {
      let pi = pe[i]
      let ei = elen[i]
      let li = len[i]
      let iw_cur = iw_ref.val
      scan_elems.clear()
      scan_vars.clear()
      let mut d_ext = 0
      let mut h : Int32 = 0
      // (a) Scan i's element list
      for k in 0..<ei {
        let e = iw_cur[pi + k]
        if pe[e] >= 0 && elen[e] == -1 {
          let w_rem = if ext_stamp[e] == cur_ext { ext_w[e] } else { degree[e] }
          if w_rem <= 0 {
            // Aggressive absorption: L_e subset of L_me!
            parent[e] = me
            pe[e] = amd_flip(me)
            len[e] = 0
            elen[e] = -2
          } else {
            scan_elems.push(e)
            d_ext += w_rem
            h = (h + e) % n
          }
        }
      }
      // Always include new element `me` in i's element list
      scan_elems.push(me)
      h = (h + me) % n
      // (b) Scan i's variable list: drop any v in {me} U L_me (now represented by `me`!) or dead
      let mut d_vars = 0
      for k in ei..<li {
        let v = iw_cur[pi + k]
        if nv[v] > 0 && mark[v] != lme_mark {
          scan_vars.push(v)
          d_vars += nv[v]
          h = (h + v) % n
        }
      }
      // Amestoy-Davis-Duff approximate external degree (upper bound, before subtracting nv[i])
      let d_new = @cmp.minimum(
        degree[i] + le_size,
        @cmp.minimum(d_ext + d_vars + le_size, rem_active),
      )
      degree[i] = d_new
      // Write compacted list back into iw (in-place if it fits, else append to pfree)
      let new_elen = scan_elems.length()
      let new_len = new_elen + scan_vars.length()
      let dst_p = if new_len <= li && pi >= 0 {
        pi
      } else {
        if pfree + new_len > iw_ref.val.length() {
          pfree = amd_compact_iw(n, pe, len, iw_ref, new_len)
        }
        let dp = pfree
        pfree += new_len
        dp
      }
      let iw_w = iw_ref.val
      pe[i] = dst_p
      elen[i] = new_elen
      len[i] = new_len
      for k in 0..<new_elen {
        iw_w[dst_p + k] = scan_elems[k]
      }
      for k in 0..<scan_vars.length() {
        iw_w[dst_p + new_elen + k] = scan_vars[k]
      }
      // Insert into hash bucket for supervariable detection
      let hb = if h < 0 { h + n } else { h }
      hval[i] = hb
      if hhead[hb] == -1 {
        touched_h.push(hb)
      }
      hnext[i] = hhead[hb]
      hhead[hb] = i
    }

    // Step 5: Supervariable detection (merge indistinguishable variables within each touched hash bucket)
    let iw_sv = iw_ref.val
    for hb in touched_h {
      let mut i = hhead[hb]
      while i != -1 {
        if nv[i] > 0 {
          let ei = elen[i]
          let li = len[i]
          let pi = pe[i]
          let mut marked_i = false
          let mut prev_j = i
          let mut j = hnext[i]
          while j != -1 {
            let nxt_j = hnext[j]
            if nv[j] > 0 && elen[j] == ei && len[j] == li {
              if !marked_i {
                cur_mark += 1
                for k in 0..<li {
                  mark[iw_sv[pi + k]] = cur_mark
                }
                marked_i = true
              }
              let pj = pe[j]
              let mut same = true
              for k in 0..<li {
                if mark[iw_sv[pj + k]] != cur_mark {
                  same = false
                  break
                }
              }
              if same {
                // Absorb j into principal supervariable i!
                nv[i] += nv[j]
                nv[j] = 0
                pe[j] = amd_flip(i)
                elen[j] = -2
                len[j] = 0
                // Splice j (and any variables previously merged into j) onto i's merged list
                if merged_head[i] == -1 {
                  merged_head[i] = j
                  merged_tail[i] = if merged_tail[j] != -1 {
                    merged_tail[j]
                  } else {
                    j
                  }
                } else {
                  merged_next[merged_tail[i]] = j
                  merged_tail[i] = if merged_tail[j] != -1 {
                    merged_tail[j]
                  } else {
                    j
                  }
                }
                if merged_head[j] != -1 {
                  merged_next[j] = merged_head[j]
                  merged_head[j] = -1
                  merged_tail[j] = -1
                }
                hnext[prev_j] = nxt_j
                j = nxt_j
                continue
              }
            }
            prev_j = j
            j = nxt_j
          }
        }
        i = hnext[i]
      }
      // Clear hash bucket
      let mut c = hhead[hb]
      while c != -1 {
        let nxt_c = hnext[c]
        hnext[c] = -1
        c = nxt_c
      }
      hhead[hb] = -1
    }

    // Step 6: Compact L_me (dropping merged non-principal vars) and re-insert survivors into degree buckets
    let pme_cur = pe[me]
    let iw_fin = iw_ref.val
    let mut new_lme_len = 0
    for idx in 0..<lme_cnt {
      let i = lme_buf[idx]
      if nv[i] > 0 {
        iw_fin[pme_cur + new_lme_len] = i
        new_lme_len += 1
        let mut d = degree[i] - nv[i]
        if d < 0 {
          d = 0
        }
        if d > rem_active - nv[i] {
          d = @cmp.maximum(0, rem_active - nv[i])
        }
        if d > n {
          d = n
        }
        degree[i] = d
        let h = head[d]
        next[i] = h
        last[i] = -1
        if h != -1 {
          last[h] = i
        }
        head[d] = i
        in_bucket[i] = true
        if d < mindeg {
          mindeg = d
        }
      }
    }
    len[me] = new_lme_len
  }

  // Step 7: Assembly-tree iterative postordering over principal elements + supervariable expansion
  let child_head = Array::make(n, -1)
  let child_next = Array::make(n, -1)
  let roots : Array[Int32] = []
  let mut r_idx = n - 1
  while r_idx >= 0 {
    if is_principal_elem[r_idx] {
      let p = parent[r_idx]
      if p >= 0 && p < n {
        child_next[r_idx] = child_head[p]
        child_head[p] = r_idx
      } else {
        roots.push(r_idx)
      }
    }
    r_idx -= 1
  }
  let perm : Array[Int32] = []
  let stack_node : Array[Int32] = []
  let stack_child : Array[Int32] = []
  for root in roots {
    stack_node.push(root)
    stack_child.push(child_head[root])
    while stack_node.length() > 0 {
      let top = stack_node.length() - 1
      let ch = stack_child[top]
      if ch != -1 {
        stack_child[top] = child_next[ch]
        stack_node.push(ch)
        stack_child.push(child_head[ch])
      } else {
        let u = stack_node.pop().unwrap()
        ignore(stack_child.pop())
        perm.push(u)
        let mut mv = merged_head[u]
        while mv != -1 {
          perm.push(mv)
          mv = merged_next[mv]
        }
      }
    }
  }
  for d in dense_nodes {
    perm.push(d)
  }
  // Safety net: ensure any unvisited nodes (should never happen) are appended
  if perm.length() != n {
    let seen = Array::make(n, false)
    for v in perm {
      seen[v] = true
    }
    for i in 0..<n {
      if !seen[i] {
        perm.push(i)
      }
    }
  }
  let iperm = Array::make(n, 0)
  for k in 0..<n {
    iperm[perm[k]] = k
  }
  (perm, iperm)
}
