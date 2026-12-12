///|
/// Pure-MoonBit Approximate Minimum Degree (AMD) fill-reducing ordering
/// and symmetric permutation helpers for sparse LDL^T factorization.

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
fn permute_vec(
  x : MutSlice[Double],
  b : MutSlice[Double],
  p : Array[Int32],
) -> Unit {
  for i in 0..<p.length() {
    x[i] = b[p[i]]
  }
}

///|
fn ipermute_vec(
  x : MutSlice[Double],
  b : MutSlice[Double],
  p : Array[Int32],
) -> Unit {
  for i in 0..<p.length() {
    x[p[i]] = b[i]
  }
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
/// Compute an Approximate Minimum Degree fill-reducing permutation `(perm, iperm)`
/// for symmetric matrix `a` (reading upper triangle entries and symmetrizing).
fn amd_order(
  a : CscMatrix,
  dense_scale : Double,
) -> (Array[Int32], Array[Int32]) {
  let n = a.n
  if n == 0 {
    return ([], [])
  }
  // Build undirected adjacency lists without self-loops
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
    // Deduplicate sorted neighbors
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
  // Dense row threshold matching SuiteSparse AMD heuristic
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
  let is_dense = Array::make(n, false)
  let perm : Array[Int32] = []
  let dense_nodes : Array[Int32] = []
  let active_deg = Array::make(n, 0)
  for i in 0..<n {
    let d = adj[i].length()
    active_deg[i] = d
    if d > dense_thresh {
      is_dense[i] = true
      eliminated[i] = true
      dense_nodes.push(i)
    }
  }
  // Degree buckets for O(1) minimum-degree pivot lookup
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
  let total_active = n - dense_nodes.length()
  let mut remaining = total_active
  while remaining > 0 {
    // Advance min_deg to next non-empty bucket with an active node of matching degree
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
      // Fallback scan if bucket drift occurred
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
    // Collect active neighbors of pivot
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
    // Remove pivot from neighbors and form fill-in clique (bounded for very large cliques)
    for idx_u in 0..<k_nbrs {
      let u = nbrs[idx_u]
      cur_stamp += 1
      // Mark pivot as removed and existing active neighbors of u
      let new_u_adj : Array[Int32] = []
      for w in adj[u] {
        if !eliminated[w] {
          stamp[w] = cur_stamp
          new_u_adj.push(w)
        }
      }
      stamp[u] = cur_stamp
      // Add clique edges from nbrs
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
