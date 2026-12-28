///|
/// Pure-MoonBit Sparse SDP Chordal Decomposition Engine.
///
/// Ported from `oxfordcontrol/Clarabel.rs` (`src/solver/chordal/`, Apache-2.0):
/// - Aggregate sparsity detection across `[A; b]` for every `PSDTriangleConeT(d)`
/// - Fill-reducing AMD + symbolic QDLDL chordal completion & supernode tree (`SuperNodeTree`)
/// - Clique merging strategies: `"none"`, `"parent_child"`, and `"clique_graph"` (default, Habib-Stacho + Kruskal MST)
/// - Problem augmentation & solution reversal in both `"compact"` (default, minimal overlap vars) and `"standard"` (`H`-matrix) forms
/// - Vandenberghe-Andersen positive semidefinite dual completion (`psd_complete`) so recovered full-size duals `Z >= 0` pass strict unscaled KKT verification.

///|
const CHORDAL_NO_PARENT : Int32 = -1

///|
const CHORDAL_INACTIVE_NODE : Int32 = -2

///|
/// Sorted unique integer set for deterministic clique/separator/supernode operations.
priv struct IntSet {
  items : Array[Int32]
}

///|
fn IntSet::new() -> IntSet {
  { items: [], }
}

///|
fn IntSet::len(self : IntSet) -> Int32 {
  self.items.length()
}

///|
fn IntSet::is_empty(self : IntSet) -> Bool {
  self.items.is_empty()
}

///|
fn IntSet::clear(self : IntSet) -> Unit {
  self.items.clear()
}

///|
fn IntSet::clone(self : IntSet) -> IntSet {
  { items: self.items.copy(), }
}

///|
fn IntSet::lower_bound(self : IntSet, v : Int32) -> Int32 {
  let a = self.items
  let mut lo = 0
  let mut hi = a.length()
  while lo < hi {
    let mid = lo + ((hi - lo) >> 1)
    if a[mid] < v {
      lo = mid + 1
    } else {
      hi = mid
    }
  }
  lo
}

///|
fn IntSet::contains(self : IntSet, v : Int32) -> Bool {
  let idx = self.lower_bound(v)
  idx < self.items.length() && self.items[idx] == v
}

///|
fn IntSet::insert(self : IntSet, v : Int32) -> Unit {
  let idx = self.lower_bound(v)
  let n = self.items.length()
  if idx < n && self.items[idx] == v {
    return
  }
  self.items.push(v)
  let mut i = n
  while i > idx {
    self.items[i] = self.items[i - 1]
    i -= 1
  }
  self.items[idx] = v
}

///|
fn IntSet::remove(self : IntSet, v : Int32) -> Unit {
  let idx = self.lower_bound(v)
  let n = self.items.length()
  if idx >= n || self.items[idx] != v {
    return
  }
  for i in idx..<(n - 1) {
    self.items[i] = self.items[i + 1]
  }
  ignore(self.items.pop())
}

///|
fn IntSet::union_into(self : IntSet, other : IntSet) -> Unit {
  for v in other.items {
    self.insert(v)
  }
}

///|
fn IntSet::is_subset_of(self : IntSet, other : IntSet) -> Bool {
  if self.items.length() > other.items.length() {
    return false
  }
  let a = self.items
  let b = other.items
  let mut i = 0
  let mut j = 0
  let na = a.length()
  let nb = b.length()
  while i < na && j < nb {
    if a[i] == b[j] {
      i += 1
      j += 1
    } else if a[i] > b[j] {
      j += 1
    } else {
      return false
    }
  }
  i == na
}

///|
fn IntSet::intersect_dim(self : IntSet, other : IntSet) -> Int32 {
  let a = self.items
  let b = other.items
  let mut i = 0
  let mut j = 0
  let na = a.length()
  let nb = b.length()
  let mut cnt = 0
  while i < na && j < nb {
    if a[i] == b[j] {
      cnt += 1
      i += 1
      j += 1
    } else if a[i] < b[j] {
      i += 1
    } else {
      j += 1
    }
  }
  cnt
}

///|
fn IntSet::intersection(self : IntSet, other : IntSet) -> IntSet {
  let out = IntSet::new()
  let a = self.items
  let b = other.items
  let mut i = 0
  let mut j = 0
  let na = a.length()
  let nb = b.length()
  while i < na && j < nb {
    if a[i] == b[j] {
      out.items.push(a[i])
      i += 1
      j += 1
    } else if a[i] < b[j] {
      i += 1
    } else {
      j += 1
    }
  }
  out
}

///|
fn IntSet::equals(self : IntSet, other : IntSet) -> Bool {
  let na = self.items.length()
  if na != other.items.length() {
    return false
  }
  for i in 0..<na {
    if self.items[i] != other.items[i] {
      return false
    }
  }
  true
}

///|
fn new_int_sets(n : Int32) -> Array[IntSet] {
  Array::makei(n, fn(_) { IntSet::new() })
}

// ---------------------------------------------------------------------------
// Upper-triangular indexing & Disjoint Set Union helpers
// ---------------------------------------------------------------------------

///|
fn coord_to_triu_idx(i : Int32, j : Int32) -> Int32 {
  triangular_number(j) + i
}

///|
fn triu_idx_to_coord(k : Int32) -> (Int32, Int32) {
  let mut col = ((0.25 + 2.0 * k.to_double()).sqrt() - 0.5).floor().to_int()
  while triangular_number(col + 1) <= k {
    col += 1
  }
  while triangular_number(col) > k {
    col -= 1
  }
  (k - triangular_number(col), col)
}

///|
priv struct DisjointSetUnion {
  parents : Array[Int32]
  ranks : Array[Int32]
}

///|
fn DisjointSetUnion::new(n : Int32) -> DisjointSetUnion {
  { parents: Array::makei(n, fn(i) { i }), ranks: Array::make(n, 0), }
}

///|
fn DisjointSetUnion::find(self : DisjointSetUnion, x : Int32) -> Int32 {
  let mut r = x
  while self.parents[r] != r {
    r = self.parents[r]
  }
  let mut cur = x
  while self.parents[cur] != r {
    let nxt = self.parents[cur]
    self.parents[cur] = r
    cur = nxt
  }
  r
}

///|
fn DisjointSetUnion::union(
  self : DisjointSetUnion,
  x : Int32,
  y : Int32,
) -> Bool {
  let rx = self.find(x)
  let ry = self.find(y)
  if rx == ry {
    return false
  }
  if self.ranks[rx] < self.ranks[ry] {
    self.parents[rx] = ry
  } else if self.ranks[rx] > self.ranks[ry] {
    self.parents[ry] = rx
  } else {
    self.parents[ry] = rx
    self.ranks[rx] += 1
  }
  true
}

// ---------------------------------------------------------------------------
// SuperNodeTree (elimination tree, Pothen-Sun supernodes & separators)
// ---------------------------------------------------------------------------

///|
priv struct SuperNodeTree {
  snode : Array[IntSet]
  mut snode_post : Array[Int32]
  mut snode_parent : Array[Int32]
  snode_children : Array[IntSet]
  post : Array[Int32]
  separators : Array[IntSet]
  mut nblk : Array[Int32]
  mut n_cliques : Int32
}

///|
fn chordal_post_order(
  parent : Array[Int32],
  children : Array[IntSet],
  nc : Int32,
) -> Array[Int32] {
  let n = parent.length()
  let order = Array::make(n, nc + 1)
  let mut root = -1
  for i in 0..<n {
    if parent[i] == CHORDAL_NO_PARENT {
      root = i
      break
    }
  }
  let post = Array::makei(n, fn(i) { i })
  if root < 0 {
    return []
  }
  let stack : Array[Int32] = [root]
  let mut idx = nc
  while !stack.is_empty() {
    let v = stack.pop().unwrap()
    order[v] = idx
    idx -= 1
    // children[v].items is already strictly ascending
    for ch in children[v].items {
      stack.push(ch)
    }
  }
  post.sort_by(fn(a, b) { order[a].compare(order[b]) })
  let out : Array[Int32] = Array::make(nc, 0)
  for i in 0..<nc {
    out[i] = post[i]
  }
  out
}

///|
fn pothen_sun(
  parent : Array[Int32],
  post : Array[Int32],
  degree : Array[Int32],
) -> (Array[Int32], Array[Int32]) {
  let n = parent.length()
  let snode_index = Array::make(n, -1)
  let snode_parent_raw = Array::make(n, CHORDAL_NO_PARENT)
  let children = new_int_sets(n)
  let mut root_index = 0
  for i in 0..<n {
    if parent[i] == CHORDAL_NO_PARENT {
      root_index = i
      break
    }
  }
  for v in post {
    let pv = parent[v]
    if pv == CHORDAL_NO_PARENT {
      children[root_index].insert(v)
    } else {
      children[pv].insert(v)
      if degree[v] - 1 == degree[pv] && snode_index[pv] == -1 {
        if snode_index[v] < 0 {
          snode_index[pv] = v
          snode_index[v] -= 1
        } else {
          snode_index[pv] = snode_index[v]
          let rep = snode_index[v]
          snode_index[rep] -= 1
        }
      } else if snode_index[v] < 0 {
        snode_parent_raw[v] = v
      } else {
        let rep = snode_index[v]
        snode_parent_raw[rep] = rep
      }
    }
    let k = if snode_index[v] < 0 { v } else { snode_index[v] }
    for w in children[v].items {
      let l = if snode_index[w] < 0 { w } else { snode_index[w] }
      if l != k {
        snode_parent_raw[l] = k
      }
    }
  }
  let repr_vertex : Array[Int32] = []
  let rep_to_pos = Array::make(n, -1)
  for i in 0..<n {
    if snode_index[i] < 0 {
      rep_to_pos[i] = repr_vertex.length()
      repr_vertex.push(i)
    }
  }
  let m = repr_vertex.length()
  let snode_parent = Array::make(m, CHORDAL_NO_PARENT)
  for i in 0..<m {
    let rp = snode_parent_raw[repr_vertex[i]]
    if rp >= 0 && rp < n && rep_to_pos[rp] >= 0 {
      snode_parent[i] = rep_to_pos[rp]
    } else {
      snode_parent[i] = CHORDAL_NO_PARENT
    }
  }
  (snode_parent, snode_index)
}

///|
fn SuperNodeTree::new(l : CscMatrix) -> SuperNodeTree {
  let n = l.ncols()
  let parent = Array::make(n, CHORDAL_NO_PARENT)
  let degree = Array::make(n, 0)
  for v in 0..<(n - 1) {
    let start = l.colptr[v]
    let stop = l.colptr[v + 1]
    parent[v] = l.rowval[start]
    degree[v] = stop - start
  }
  let children = new_int_sets(n)
  for i in 0..<n {
    if parent[i] != CHORDAL_NO_PARENT {
      children[parent[i]].insert(i)
    }
  }
  let post = chordal_post_order(parent, children, n)
  let (snode_parent, snode_index) = pothen_sun(parent, post, degree)
  let raw_snodes = new_int_sets(n)
  for i in 0..<n {
    let f = snode_index[i]
    if f < 0 {
      raw_snodes[i].insert(i)
    } else {
      raw_snodes[f].insert(i)
    }
  }
  let snode : Array[IntSet] = []
  for sn in raw_snodes {
    if !sn.is_empty() {
      snode.push(sn)
    }
  }
  let nc = snode.length()
  let snode_children = new_int_sets(nc)
  for i in 0..<nc {
    if snode_parent[i] != CHORDAL_NO_PARENT {
      snode_children[snode_parent[i]].insert(i)
    }
  }
  let snode_post = chordal_post_order(snode_parent, snode_children, nc)
  let separators = new_int_sets(nc)
  for i in 0..<nc {
    let sn = snode[i]
    let vrep = sn.items[0] // sn.items is sorted ascending => minimum vertex
    let start = l.colptr[vrep]
    let stop = l.colptr[vrep + 1]
    for p in start..<stop {
      let nb = l.rowval[p]
      if !sn.contains(nb) {
        separators[i].insert(nb)
      }
    }
  }
  {
    snode,
    snode_post,
    snode_parent,
    snode_children,
    post,
    separators,
    nblk: [],
    n_cliques: nc,
  }
}

///|
fn SuperNodeTree::get_snode(self : SuperNodeTree, i : Int32) -> IntSet {
  self.snode[self.snode_post[i]]
}

///|
fn SuperNodeTree::get_separators(self : SuperNodeTree, i : Int32) -> IntSet {
  self.separators[self.snode_post[i]]
}

///|
fn SuperNodeTree::get_clique_parent(
  self : SuperNodeTree,
  clique_index : Int32,
) -> Int32 {
  self.snode_parent[self.snode_post[clique_index]]
}

///|
fn SuperNodeTree::get_nblk(self : SuperNodeTree, i : Int32) -> Int32 {
  self.nblk[i]
}

///|
fn SuperNodeTree::get_overlap(self : SuperNodeTree, i : Int32) -> Int32 {
  self.separators[self.snode_post[i]].len()
}

///|
fn SuperNodeTree::get_clique(self : SuperNodeTree, i : Int32) -> IntSet {
  let c = self.snode_post[i]
  let out = self.snode[c].clone()
  out.union_into(self.separators[c])
  out
}

///|
fn SuperNodeTree::get_clique_by_raw_index(
  self : SuperNodeTree,
  c : Int32,
) -> IntSet {
  let out = self.snode[c].clone()
  out.union_into(self.separators[c])
  out
}

///|
fn SuperNodeTree::get_decomposed_dim_and_overlaps(
  self : SuperNodeTree,
) -> (Int32, Int32) {
  let mut dim = 0
  let mut overlaps = 0
  for i in 0..<self.n_cliques {
    dim += triangular_number(self.get_nblk(i))
    overlaps += triangular_number(self.get_overlap(i))
  }
  (dim, overlaps)
}

///|
fn chordal_invperm(p : Array[Int32]) -> Array[Int32] {
  let n = p.length()
  let ip = Array::make(n, 0)
  for i in 0..<n {
    ip[p[i]] = i
  }
  ip
}

///|
fn SuperNodeTree::reorder_snode_consecutively(
  self : SuperNodeTree,
  ordering : Array[Int32],
) -> Unit {
  let n = self.post.length()
  let p = Array::make(n, 0)
  let mut k = 0
  for idx in self.snode_post {
    let sn = self.snode[idx]
    let m = sn.len()
    for j in 0..<m {
      p[k + j] = sn.items[j]
    }
    // sn.items is already sorted ascending
    sn.clear()
    for j in 0..<m {
      sn.items.push(k + j)
    }
    k += m
  }
  let p_inv = chordal_invperm(p)
  for sp in self.separators {
    if !sp.is_empty() {
      let mapped = Array::makei(sp.len(), fn(j) { p_inv[sp.items[j]] })
      mapped.sort()
      sp.clear()
      for v in mapped {
        sp.items.push(v)
      }
    }
  }
  let old_ord = ordering.copy()
  for i in 0..<n {
    ordering[p_inv[i]] = old_ord[i]
  }
}

///|
fn SuperNodeTree::calculate_block_dimensions(self : SuperNodeTree) -> Unit {
  let nc = self.n_cliques
  let nblk = Array::make(nc, 0)
  for i in 0..<nc {
    let c = self.snode_post[i]
    nblk[i] = self.separators[c].len() + self.snode[c].len()
  }
  self.nblk = nblk
}

// ---------------------------------------------------------------------------
// Clique Merging Strategies: "none", "parent_child", "clique_graph"
// ---------------------------------------------------------------------------

///|
fn merge_parent_child(t : SuperNodeTree) -> Unit {
  let t_fill = 8
  let t_size = 8
  if t.n_cliques <= 1 {
    return
  }
  let mut idx = t.snode_post.length() - 2
  while idx >= 0 {
    let ch = t.snode_post[idx]
    let par = t.snode_parent[ch]
    if par >= 0 {
      let dim_par_sn = t.snode[par].len()
      let dim_par_sep = t.separators[par].len()
      let dim_ch_sn = t.snode[ch].len()
      let dim_ch_sep = t.separators[ch].len()
      let dim_par = dim_par_sn + dim_par_sep
      let dim_ch = dim_ch_sn + dim_ch_sep
      let fill = (dim_par - dim_ch_sep) * (dim_ch - dim_ch_sep)
      let max_sn = if dim_ch_sn > dim_par_sn { dim_ch_sn } else { dim_par_sn }
      if fill <= t_fill || max_sn <= t_size {
        t.snode[par].union_into(t.snode[ch])
        t.snode[ch].clear()
        t.separators[ch].clear()
        for gch in t.snode_children[ch].items {
          t.snode_parent[gch] = par
        }
        t.snode_parent[ch] = CHORDAL_INACTIVE_NODE
        t.snode_children[par].remove(ch)
        t.snode_children[par].union_into(t.snode_children[ch])
        t.snode_children[ch].clear()
        t.n_cliques -= 1
      }
    }
    idx -= 1
  }
  t.snode_post = chordal_post_order(
    t.snode_parent,
    t.snode_children,
    t.n_cliques,
  )
}

///|
fn cg_edge_metric(c1 : IntSet, c2 : IntSet) -> Int64 {
  let n1 = c1.len().to_int64()
  let n2 = c2.len().to_int64()
  let nm = (c1.len() + c2.len() - c1.intersect_dim(c2)).to_int64()
  n1 * n1 * n1 + n2 * n2 * n2 - nm * nm * nm
}

///|
fn cg_edge_key(a : Int32, b : Int32, n : Int32) -> Int64 {
  let (r, c) = if a > b { (a, b) } else { (b, a) }
  r.to_int64() * n.to_int64() + c.to_int64()
}

///|
fn cg_inter_equal(s1 : IntSet, s2 : IntSet, s3 : IntSet) -> Bool {
  let l3 = s3.len()
  if s1.intersect_dim(s2) != l3 {
    return false
  }
  let inter = s1.intersection(s2)
  inter.equals(s3)
}

///|
fn cg_ispermissible(
  c1 : Int32,
  c2 : Int32,
  adj : Array[IntSet],
  snode : Array[IntSet],
) -> Bool {
  let common = adj[c1].intersection(adj[c2])
  for nb in common.items {
    let i1 = snode[c1].intersection(snode[nb])
    let i2 = snode[c2].intersection(snode[nb])
    if !i1.equals(i2) {
      return false
    }
  }
  true
}

///|
fn merge_clique_graph(t : SuperNodeTree) -> Unit {
  let num_init = t.snode.length()
  if t.n_cliques <= 1 {
    return
  }
  // 1. Absorb separators into snode so each snode[i] holds the full clique C_i
  for i in 0..<num_init {
    t.snode[i].union_into(t.separators[i])
    t.snode_parent[i] = CHORDAL_INACTIVE_NODE
    t.snode_children[i].clear()
  }

  // 2. Habib-Stacho reduced clique graph construction
  let sep_order = Array::makei(num_init, fn(i) { i })
  sep_order.sort_by(fn(a, b) {
    t.separators[b].len().compare(t.separators[a].len())
  })
  let adj = new_int_sets(num_init)
  let edge_weights : Map[Int64, Int64] = Map([])
  for si in sep_order {
    let sep = t.separators[si]
    let c_idx : Array[Int32] = []
    for k in 0..<num_init {
      if sep.is_subset_of(t.snode[k]) {
        c_idx.push(k)
      }
    }
    let m = c_idx.length()
    if m < 2 {
      continue
    }
    // Build connected components of separator graph H
    let dsu = DisjointSetUnion::new(m)
    for i in 0..<m {
      for j in (i + 1)..<m {
        if !cg_inter_equal(t.snode[c_idx[i]], t.snode[c_idx[j]], sep) {
          ignore(dsu.union(i, j))
        }
      }
    }
    for i in 0..<m {
      let ri = dsu.find(i)
      for j in (i + 1)..<m {
        if ri != dsu.find(j) {
          let u = c_idx[i]
          let v = c_idx[j]
          let key = cg_edge_key(u, v, num_init)
          if !edge_weights.contains(key) {
            edge_weights.set(key, cg_edge_metric(t.snode[u], t.snode[v]))
            adj[u].insert(v)
            adj[v].insert(u)
          }
        }
      }
    }
  }

  // 3. Greedy merge of highest-weight permissible edges with weight >= 0
  let active = Array::make(num_init, true)
  while t.n_cliques > 1 {
    // Collect active edges sorted by descending weight (deterministic tie-break on key)
    let cand_edges : Array[(Int64, Int32, Int32)] = []
    for u in 0..<num_init {
      if !active[u] {
        continue
      }
      for v in adj[u].items {
        if v < u && active[v] {
          let key = cg_edge_key(u, v, num_init)
          match edge_weights.get(key) {
            Some(w) => cand_edges.push((w, u, v))
            None => ()
          }
        }
      }
    }
    if cand_edges.is_empty() {
      break
    }
    cand_edges.sort_by(fn(a, b) {
      let cmp_w = b.0.compare(a.0)
      if cmp_w != 0 {
        cmp_w
      } else {
        let cmp_u = a.1.compare(b.1)
        if cmp_u != 0 {
          cmp_u
        } else {
          a.2.compare(b.2)
        }
      }
    })
    let mut picked : (Int64, Int32, Int32)? = None
    for e in cand_edges {
      if cg_ispermissible(e.1, e.2, adj, t.snode) {
        picked = Some(e)
        break
      }
    }
    match picked {
      None => break
      Some((w, c1, c2)) => {
        if w < 0L {
          break
        }
        // Merge c2 into c1
        t.snode[c1].union_into(t.snode[c2])
        t.snode[c2].clear()
        active[c2] = false
        t.n_cliques -= 1

        // Neighbors exclusive to c2 (and not c1)
        let new_nbs : Array[Int32] = []
        for nb in adj[c2].items {
          if nb != c1 && !adj[c1].contains(nb) {
            new_nbs.push(nb)
          }
        }
        // Update weights for existing neighbors of c1 (excluding c2)
        for nb in adj[c1].items {
          if nb != c2 {
            edge_weights.set(
              cg_edge_key(c1, nb, num_init),
              cg_edge_metric(t.snode[c1], t.snode[nb]),
            )
          }
        }
        // Re-link exclusive neighbors of c2 to c1
        for nb in new_nbs {
          adj[c1].insert(nb)
          adj[nb].insert(c1)
          edge_weights.set(
            cg_edge_key(c1, nb, num_init),
            cg_edge_metric(t.snode[c1], t.snode[nb]),
          )
        }
        // Remove all edges incident to c2
        let c2_nbs = adj[c2].items.copy()
        for nb in c2_nbs {
          edge_weights.remove(cg_edge_key(c2, nb, num_init))
          adj[nb].remove(c2)
        }
        adj[c2].clear()
      }
    }
  }

  // 4. Rebuild clique tree via Kruskal's Maximum-Weight Spanning Tree (weight = |C_i ∩ C_j|)
  let remaining : Array[Int32] = []
  for i in 0..<num_init {
    if !t.snode[i].is_empty() {
      remaining.push(i)
    }
  }
  t.snode_post = remaining
  t.snode_parent = Array::make(num_init, CHORDAL_INACTIVE_NODE)
  for i in 0..<num_init {
    t.snode_children[i].clear()
    t.separators[i].clear()
  }
  if t.n_cliques <= 1 {
    if remaining.length() == 1 {
      t.snode_parent[remaining[0]] = CHORDAL_NO_PARENT
    }
    return
  }

  let mst_edges : Array[(Int32, Int32, Int32)] = []
  for u in remaining {
    for v in adj[u].items {
      if v < u && !t.snode[v].is_empty() {
        mst_edges.push((t.snode[u].intersect_dim(t.snode[v]), u, v))
      }
    }
  }
  // Ensure connectivity even if some component had no reduced-graph edge
  mst_edges.sort_by(fn(a, b) {
    let cw = b.0.compare(a.0)
    if cw != 0 {
      cw
    } else {
      let cu = a.1.compare(b.1)
      if cu != 0 {
        cu
      } else {
        a.2.compare(b.2)
      }
    }
  })
  let dsu = DisjointSetUnion::new(num_init)
  let tree_adj = new_int_sets(num_init)
  let mut found = 0
  for e in mst_edges {
    if dsu.union(e.1, e.2) {
      tree_adj[e.1].insert(e.2)
      tree_adj[e.2].insert(e.1)
      found += 1
      if found >= t.n_cliques - 1 {
        break
      }
    }
  }
  // Connect any disconnected clique components with zero-overlap tree edge
  if found < t.n_cliques - 1 {
    let anchor = remaining[0]
    for u in remaining {
      if dsu.union(anchor, u) {
        tree_adj[anchor].insert(u)
        tree_adj[u].insert(anchor)
        found += 1
      }
    }
  }

  // Root at clique containing highest-order vertex post[last]
  let highest_v = t.post[t.post.length() - 1]
  let mut root = remaining[0]
  for k in remaining {
    if t.snode[k].contains(highest_v) {
      root = k
      break
    }
  }
  t.snode_parent[root] = CHORDAL_NO_PARENT
  let stack : Array[Int32] = [root]
  while !stack.is_empty() {
    let cur = stack.pop().unwrap()
    for nb in tree_adj[cur].items {
      if nb != t.snode_parent[cur] {
        t.snode_parent[nb] = cur
        t.snode_children[cur].insert(nb)
        stack.push(nb)
      }
    }
  }
  t.snode_post = chordal_post_order(
    t.snode_parent,
    t.snode_children,
    t.n_cliques,
  )

  // Split cliques back into disjoint supernodes & parent-overlap separators
  for j in 0..<(t.n_cliques - 1) {
    let c_ind = t.snode_post[j]
    let p_ind = t.snode_parent[c_ind]
    let sep = t.snode[c_ind].intersection(t.snode[p_ind])
    t.separators[c_ind] = sep
    let sn_new = IntSet::new()
    for v in t.snode[c_ind].items {
      if !sep.contains(v) {
        sn_new.items.push(v)
      }
    }
    t.snode[c_ind] = sn_new
  }
}

// ---------------------------------------------------------------------------
// SparsityPattern & ChordalInfo
// ---------------------------------------------------------------------------

///|
priv struct SparsityPattern {
  sntree : SuperNodeTree
  ordering : Array[Int32]
  orig_index : Int32
  premerge_cliques : Int32
}

///|
priv struct ConeMapEntry {
  orig_index : Int32
  tree_and_clique : (Int32, Int32)?
}

///|
priv struct ChordalInfo {
  init_n : Int32
  init_m : Int32
  init_cones : Array[SupportedConeT]
  spatterns : Array[SparsityPattern]
  mut h_mat : CscMatrix?
  mut cone_maps : Array[ConeMapEntry]?
}

///|
fn find_aggregate_sparsity_mask(
  a : CscMatrix,
  b : ArrayView[Double],
) -> Array[Bool] {
  let active = Array::make(b.length(), false)
  for r in a.rowval {
    active[r] = true
  }
  for i in 0..<b.length() {
    if b[i] != 0.0 {
      active[i] = true
    }
  }
  active
}

///|
fn connect_graph_l(l : CscMatrix) -> CscMatrix {
  let n = l.ncols()
  let mut missing = 0
  for j in 0..<(n - 1) {
    if l.colptr[j] == l.colptr[j + 1] {
      missing += 1
    }
  }
  if missing == 0 {
    return l
  }
  let total = l.nnz() + missing
  let rows : Array[Int32] = Array::make(total, 0)
  let cols : Array[Int32] = Array::make(total, 0)
  let vals : Array[Double] = Array::make(total, 1.0)
  let mut k = 0
  for j in 0..<n {
    let start = l.colptr[j]
    let stop = l.colptr[j + 1]
    if j < n - 1 && start == stop {
      rows[k] = j + 1
      cols[k] = j
      k += 1
    } else {
      for p in start..<stop {
        rows[k] = l.rowval[p]
        cols[k] = j
        k += 1
      }
    }
  }
  CscMatrix::new_from_triplets(n, n, rows, cols, vals)
}

///|
fn find_chordal_graph(
  nz_mask : Array[Bool],
  offset : Int32,
  conedim : Int32,
) -> (CscMatrix, Array[Int32])? {
  let svec_len = triangular_number(conedim)
  // Force diagonal entries active
  for i in 0..<conedim {
    nz_mask[offset + triangular_index(i)] = true
  }
  let mut all_nz = true
  let mut nz_count = 0
  for k in 0..<svec_len {
    if nz_mask[offset + k] {
      nz_count += 1
    } else {
      all_nz = false
    }
  }
  if all_nz {
    return None
  }
  let rows : Array[Int32] = Array::make(nz_count, 0)
  let cols : Array[Int32] = Array::make(nz_count, 0)
  let vals : Array[Double] = Array::make(nz_count, 1.0)
  let mut idx = 0
  for k in 0..<svec_len {
    if nz_mask[offset + k] {
      let (r, c) = triu_idx_to_coord(k)
      rows[idx] = r
      cols[idx] = c
      idx += 1
    }
  }
  let pattern = CscMatrix::new_from_triplets(conedim, conedim, rows, cols, vals)
  let opts : QDLDLSettings = {
    amd_dense_scale: 1.5,
    perm: None,
    logical: true,
    dsigns: None,
    regularize_enable: false,
    regularize_eps: 0.0,
    regularize_delta: 0.0,
  }
  let factors = QDLDLFactorisation::new(pattern, opts) catch {
    _ => return None
  }
  let l = connect_graph_l(factors.l)
  Some((l, factors.perm))
}

///|
fn ChordalInfo::try_new(
  a : CscMatrix,
  b : ArrayView[Double],
  cones : ArrayView[SupportedConeT],
  settings : DefaultSettings,
) -> ChordalInfo? {
  if !settings.chordal_decomposition_enable {
    return None
  }
  let mut has_psd = false
  for c in cones {
    match c {
      PSDTriangleConeT(d) =>
        if d > 2 {
          has_psd = true
          break
        }
      _ => ()
    }
  }
  if !has_psd {
    return None
  }
  let nz_mask = find_aggregate_sparsity_mask(a, b)
  let spatterns : Array[SparsityPattern] = []
  let mut offset = 0
  for coneidx in 0..<cones.length() {
    let cone = cones[coneidx]
    match cone {
      PSDTriangleConeT(dim) =>
        if dim > 2 {
          match find_chordal_graph(nz_mask, offset, dim) {
            Some((l, ordering)) => {
              let sntree = SuperNodeTree::new(l)
              let premerge = sntree.n_cliques
              if sntree.n_cliques > 1 {
                match settings.chordal_decomposition_merge_method {
                  "none" => ()
                  "parent_child" => merge_parent_child(sntree)
                  "clique_graph" => merge_clique_graph(sntree)
                  _ => ()
                }
              }
              if sntree.n_cliques > 1 {
                sntree.reorder_snode_consecutively(ordering)
                sntree.calculate_block_dimensions()
                // Principled cost & conditioning guard for default `clique_graph` merging:
                // 1) For tiny PSD cones (dim <= 6, svec <= 21), splitting introduces overlap
                //    equality variables that degrade dual conditioning (e.g. SDPLIB truss2/hinf3)
                //    for negligible or negative flop savings.
                // 2) On near-dense hub-star cones (e.g. control1/2/3), splitting can expand
                //    total svec dimension or fail to reduce dense Hessian nnz.
                let mut accept = true
                if settings.chordal_decomposition_merge_method == "clique_graph" {
                  if dim <= 6 {
                    accept = false
                  } else {
                    let orig_svec = triangular_number(dim)
                    let (decomp_svec, n_overlaps) = sntree.get_decomposed_dim_and_overlaps()
                    if decomp_svec >= orig_svec {
                      accept = false
                    } else {
                      let orig_hess = orig_svec.to_int64() *
                        (orig_svec.to_int64() + 1L) /
                        2L
                      let mut decomp_hess = 2L * n_overlaps.to_int64()
                      for ci_k in 0..<sntree.n_cliques {
                        let c_svec = triangular_number(sntree.get_nblk(ci_k)).to_int64()
                        decomp_hess += c_svec * (c_svec + 1L) / 2L
                      }
                      if decomp_hess >= orig_hess {
                        accept = false
                      }
                    }
                  }
                }
                if accept {
                  spatterns.push({
                    sntree,
                    ordering,
                    orig_index: coneidx,
                    premerge_cliques: premerge,
                  })
                }
              }
            }
            None => ()
          }
        }
      _ => ()
    }
    offset += cone.nvars()
  }
  if spatterns.is_empty() {
    return None
  }
  let init_cones : Array[SupportedConeT] = Array::makei(cones.length(), fn(i) {
    cones[i]
  })
  Some({
    init_n: a.ncols(),
    init_m: a.nrows(),
    init_cones,
    spatterns,
    h_mat: None,
    cone_maps: None,
  })
}

///|
fn ChordalInfo::get_decomposed_dim_and_overlaps(
  self : ChordalInfo,
) -> (Int32, Int32) {
  let mut sum_cols = 0
  let mut sum_overlaps = 0
  let mut p_idx = 0
  for coneidx in 0..<self.init_cones.length() {
    if p_idx < self.spatterns.length() &&
      self.spatterns[p_idx].orig_index == coneidx {
      let (cols, ov) = self.spatterns[p_idx].sntree.get_decomposed_dim_and_overlaps()
      sum_cols += cols
      sum_overlaps += ov
      p_idx += 1
    } else {
      sum_cols += self.init_cones[coneidx].nvars()
    }
  }
  (sum_cols, sum_overlaps)
}

///|
fn pad_p_zeros(p : CscMatrix, nadd : Int32) -> CscMatrix {
  if nadd == 0 {
    return p.copy()
  }
  let n_new = p.n + nadd
  let colptr = Array::make(n_new + 1, p.nnz())
  for i in 0..<=p.n {
    colptr[i] = p.colptr[i]
  }
  CscMatrix::new(n_new, n_new, colptr, p.rowval.copy(), p.nzval.copy())
}

// ---------------------------------------------------------------------------
// Standard Decomposition Augmentation & Reversal
// ---------------------------------------------------------------------------

///|
fn ChordalInfo::decomp_augment_standard(
  self : ChordalInfo,
  p : CscMatrix,
  q : Array[Double],
  a : CscMatrix,
  b : Array[Double],
) -> (CscMatrix, Array[Double], CscMatrix, Array[Double], Array[SupportedConeT]) {
  let (len_h, _) = self.get_decomposed_dim_and_overlaps()
  let h_rows : Array[Int32] = []
  let cones_new : Array[SupportedConeT] = [ZeroConeT(self.init_m)]
  let mut p_idx = 0
  let mut row = 0
  for coneidx in 0..<self.init_cones.length() {
    let cone = self.init_cones[coneidx]
    if p_idx < self.spatterns.length() &&
      self.spatterns[p_idx].orig_index == coneidx {
      let sp = self.spatterns[p_idx]
      let sntree = sp.sntree
      for ci in 0..<sntree.n_cliques {
        let clique = sntree.get_clique(ci)
        let mapped = Array::makei(clique.len(), fn(k) {
          sp.ordering[clique.items[k]]
        })
        mapped.sort()
        let cl = mapped.length()
        for j in 0..<cl {
          for i in 0..<=j {
            h_rows.push(row + coord_to_triu_idx(mapped[i], mapped[j]))
          }
        }
        cones_new.push(PSDTriangleConeT(sntree.get_nblk(ci)))
      }
      p_idx += 1
    } else {
      let nv = cone.nvars()
      for k in 0..<nv {
        h_rows.push(row + k)
      }
      cones_new.push(cone)
    }
    row += cone.nvars()
  }
  let h_cols = Array::makei(len_h, fn(i) { i })
  let h_vals = Array::make(len_h, 1.0)
  let h = CscMatrix::new_from_triplets(
    self.init_m,
    len_h,
    h_rows,
    h_cols,
    h_vals,
  )

  let p_new = pad_p_zeros(p, len_h)
  let q_new = Array::make(q.length() + len_h, 0.0)
  for i in 0..<q.length() {
    q_new[i] = q[i]
  }
  let b_new = Array::make(b.length() + len_h, 0.0)
  for i in 0..<b.length() {
    b_new[i] = b[i]
  }
  // A_new = [[A, H], [0, -I]] of shape (m + len_h, n + len_h)
  let a_m = self.init_m + len_h
  let a_n = a.ncols() + len_h
  let a_colptr = Array::make(a_n + 1, 0)
  let a_nnz = a.nnz() + 2 * len_h
  let a_rowval = Array::make(a_nnz, 0)
  let a_nzval = Array::make(a_nnz, 0.0)
  for j in 0..<a.ncols() {
    a_colptr[j] = a.colptr[j]
  }
  for k in 0..<a.nnz() {
    a_rowval[k] = a.rowval[k]
    a_nzval[k] = a.nzval[k]
  }
  let mut ptr = a.nnz()
  for j in 0..<len_h {
    a_colptr[a.ncols() + j] = ptr
    // H has exactly 1 entry per column at row h_rows[j] < init_m
    a_rowval[ptr] = h_rows[j]
    a_nzval[ptr] = 1.0
    ptr += 1
    // -I entry at row init_m + j
    a_rowval[ptr] = self.init_m + j
    a_nzval[ptr] = -1.0
    ptr += 1
  }
  a_colptr[a_n] = ptr
  let a_new = CscMatrix::new(a_m, a_n, a_colptr, a_rowval, a_nzval)
  self.h_mat = Some(h)
  (p_new, q_new, a_new, b_new, cones_new)
}

///|
fn ChordalInfo::decomp_reverse_standard(
  self : ChordalInfo,
  new_vars : DefaultVariables,
  old_vars : DefaultVariables,
) -> Unit {
  let h = self.h_mat.unwrap()
  let m = self.init_m
  let old_s_tail = Array::makei(old_vars.s.length() - m, fn(i) {
    old_vars.s[m + i]
  })
  let old_z_tail = Array::makei(old_vars.z.length() - m, fn(i) {
    old_vars.z[m + i]
  })
  h.gemv(new_vars.s, old_s_tail[:], 1.0, 0.0)
  h.gemv(new_vars.z, old_z_tail[:], 1.0, 0.0)
  // Average overlapping entries in z by number of cliques covering each row of H
  let counts = Array::make(m, 0)
  for r in h.rowval {
    counts[r] += 1
  }
  for i in 0..<m {
    if counts[i] > 1 {
      new_vars.z[i] /= counts[i].to_double()
    }
  }
}

// ---------------------------------------------------------------------------
// Compact Decomposition Augmentation & Reversal
// ---------------------------------------------------------------------------

///|
fn lower_bound_slice(
  arr : Array[Int32],
  lo_init : Int32,
  hi_init : Int32,
  target : Int32,
) -> Int32 {
  let mut lo = lo_init
  let mut hi = hi_init
  while lo < hi {
    let mid = lo + ((hi - lo) >> 1)
    if arr[mid] < target {
      lo = mid + 1
    } else {
      hi = mid
    }
  }
  lo
}

///|
fn get_block_indices(
  snode : Array[Int32],
  separator : Array[Int32],
  nv : Int32,
) -> Array[(Int32, Int32, Bool)] {
  let out : Array[(Int32, Int32, Bool)] = []
  let nsep = separator.length()
  let nsn = snode.length()
  for j in 0..<nsep {
    let vj = separator[j]
    for i in 0..<=j {
      out.push((separator[i], vj, true))
    }
  }
  for j in 0..<nsn {
    let vj = snode[j]
    for i in 0..<=j {
      out.push((snode[i], vj, false))
    }
  }
  for vi in snode {
    for vj in separator {
      if vi < vj {
        out.push((vi, vj, false))
      } else {
        out.push((vj, vi, false))
      }
    }
  }
  let nv64 = nv.to_int64()
  out.sort_by(fn(a, b) {
    let ka = a.1.to_int64() * nv64 + a.0.to_int64()
    let kb = b.1.to_int64() * nv64 + b.0.to_int64()
    ka.compare(kb)
  })
  out
}

///|
fn parent_block_index(
  parent_clique : Array[Int32],
  i : Int32,
  j : Int32,
) -> Int32 {
  let ir = lower_bound_slice(parent_clique, 0, parent_clique.length(), i)
  let jr = lower_bound_slice(parent_clique, 0, parent_clique.length(), j)
  coord_to_triu_idx(ir, jr)
}

///|
fn ChordalInfo::decomp_augment_compact(
  self : ChordalInfo,
  p : CscMatrix,
  q : Array[Double],
  a : CscMatrix,
  b : Array[Double],
) -> (CscMatrix, Array[Double], CscMatrix, Array[Double], Array[SupportedConeT]) {
  let (aa_m, n_overlaps) = self.get_decomposed_dim_and_overlaps()
  let aa_n = a.ncols() + n_overlaps
  let a_nnz = a.nnz()
  let aa_nnz = a_nnz + 2 * n_overlaps

  let aa_i = Array::make(aa_nnz, -1)
  let aa_j = Array::make(aa_nnz, 0)
  let aa_v = Array::make(aa_nnz, 1.0)
  // Fill first a_nnz entries of aa_j and aa_v from A
  let mut cnt = 0
  for col in 0..<a.ncols() {
    for k in a.colptr[col]..<a.colptr[col + 1] {
      aa_j[cnt] = col
      aa_v[cnt] = a.nzval[k]
      cnt += 1
    }
  }
  // Fill overlap columns (+1, -1 alternating)
  let mut ov_col = a.ncols()
  let mut k_ov = a_nnz
  while k_ov + 1 < aa_nnz {
    aa_j[k_ov] = ov_col
    aa_v[k_ov] = 1.0
    aa_j[k_ov + 1] = ov_col
    aa_v[k_ov + 1] = -1.0
    ov_col += 1
    k_ov += 2
  }

  // Sparse representation of b
  let b_nzind : Array[Int32] = []
  let b_nzval : Array[Double] = []
  for i in 0..<b.length() {
    if b[i] != 0.0 {
      b_nzind.push(i)
      b_nzval.push(b[i])
    }
  }
  let ba_i = Array::make(b_nzind.length(), -1)

  let cones_new : Array[SupportedConeT] = []
  let cone_maps : Array[ConeMapEntry] = []
  let mut p_idx = 0
  let mut orig_row_start = 0
  let mut row_ptr = 0
  let mut overlap_ptr = a_nnz

  for coneidx in 0..<self.init_cones.length() {
    let cone = self.init_cones[coneidx]
    let nv = cone.nvars()
    let orig_row_end = orig_row_start + nv
    if p_idx < self.spatterns.length() &&
      self.spatterns[p_idx].orig_index == coneidx {
      let sp = self.spatterns[p_idx]
      let sntree = sp.sntree
      let n_cliques = sntree.n_cliques
      // Map raw supernode index -> start row in decomposed matrix
      let clique_row_start : Map[Int32, Int32] = Map([])
      let mut tmp_rp = row_ptr
      let mut ci = n_cliques - 1
      while ci >= 0 {
        let raw_idx = sntree.snode_post[ci]
        clique_row_start.set(raw_idx, tmp_rp)
        tmp_rp += triangular_number(sntree.get_nblk(ci))
        ci -= 1
      }
      // Locate b slice in [orig_row_start, orig_row_end)
      let b_lo = lower_bound_slice(b_nzind, 0, b_nzind.length(), orig_row_start)
      let b_hi = lower_bound_slice(
        b_nzind,
        b_lo,
        b_nzind.length(),
        orig_row_end,
      )

      // Precompute column slices of A inside [orig_row_start, orig_row_end)
      let col_lo = Array::make(a.ncols(), 0)
      let col_hi = Array::make(a.ncols(), 0)
      for col in 0..<a.ncols() {
        let cs = a.colptr[col]
        let ce = a.colptr[col + 1]
        let lo = lower_bound_slice(a.rowval, cs, ce, orig_row_start)
        let hi = lower_bound_slice(a.rowval, lo, ce, orig_row_end)
        col_lo[col] = lo
        col_hi[col] = hi
      }

      ci = n_cliques - 1
      while ci >= 0 {
        let sep_raw = sntree.get_separators(ci)
        let sn_raw = sntree.get_snode(ci)
        let separator = Array::makei(sep_raw.len(), fn(k) {
          sp.ordering[sep_raw.items[k]]
        })
        let snode = Array::makei(sn_raw.len(), fn(k) {
          sp.ordering[sn_raw.items[k]]
        })
        separator.sort()
        snode.sort()
        let block_indices = get_block_indices(
          snode,
          separator,
          sp.ordering.length(),
        )
        let mut parent_start = 0
        let mut parent_clique : Array[Int32] = []
        if ci != n_cliques - 1 {
          let par_raw_idx = sntree.get_clique_parent(ci)
          parent_start = clique_row_start.get(par_raw_idx).unwrap()
          let pc_set = sntree.get_clique_by_raw_index(par_raw_idx)
          parent_clique = Array::makei(pc_set.len(), fn(k) {
            sp.ordering[pc_set.items[k]]
          })
          parent_clique.sort()
        }

        // Process block entries for overlaps, b, and all columns of A
        for counter in 0..<block_indices.length() {
          let (bi, bj, is_overlap) = block_indices[counter]
          let new_row = row_ptr + counter
          if is_overlap {
            aa_i[overlap_ptr] = new_row
            aa_i[overlap_ptr + 1] = parent_start +
              parent_block_index(parent_clique, bi, bj)
            overlap_ptr += 2
          } else {
            let target_row = orig_row_start + coord_to_triu_idx(bi, bj)
            // Update b_I if present
            if b_lo < b_hi {
              let pos_b = lower_bound_slice(b_nzind, b_lo, b_hi, target_row)
              if pos_b < b_hi && b_nzind[pos_b] == target_row {
                ba_i[pos_b] = new_row
              }
            }
            // Update A_I for every column that touches this cone
            for col in 0..<a.ncols() {
              let lo = col_lo[col]
              let hi = col_hi[col]
              if lo < hi {
                let pos_a = lower_bound_slice(a.rowval, lo, hi, target_row)
                if pos_a < hi && a.rowval[pos_a] == target_row {
                  aa_i[pos_a] = new_row
                }
              }
            }
          }
        }
        let cone_dim = sntree.get_nblk(ci)
        cones_new.push(PSDTriangleConeT(cone_dim))
        cone_maps.push({
          orig_index: sp.orig_index,
          tree_and_clique: Some((p_idx, ci)),
        })
        row_ptr += triangular_number(cone_dim)
        ci -= 1
      }
      p_idx += 1
    } else {
      let shift = row_ptr - orig_row_start
      let b_lo = lower_bound_slice(b_nzind, 0, b_nzind.length(), orig_row_start)
      let b_hi = lower_bound_slice(
        b_nzind,
        b_lo,
        b_nzind.length(),
        orig_row_end,
      )
      for k in b_lo..<b_hi {
        ba_i[k] = b_nzind[k] + shift
      }
      for col in 0..<a.ncols() {
        let cs = a.colptr[col]
        let ce = a.colptr[col + 1]
        let lo = lower_bound_slice(a.rowval, cs, ce, orig_row_start)
        let hi = lower_bound_slice(a.rowval, lo, ce, orig_row_end)
        for k in lo..<hi {
          aa_i[k] = a.rowval[k] + shift
        }
      }
      cones_new.push(cone)
      cone_maps.push({ orig_index: coneidx, tree_and_clique: None, })
      row_ptr += nv
    }
    orig_row_start = orig_row_end
  }

  self.cone_maps = Some(cone_maps)
  let a_new = CscMatrix::new_from_triplets(aa_m, aa_n, aa_i, aa_j, aa_v)
  let b_new = Array::make(aa_m, 0.0)
  for k in 0..<ba_i.length() {
    if ba_i[k] >= 0 {
      b_new[ba_i[k]] = b_nzval[k]
    }
  }
  let p_new = pad_p_zeros(p, n_overlaps)
  let q_new = Array::make(q.length() + n_overlaps, 0.0)
  for i in 0..<q.length() {
    q_new[i] = q[i]
  }
  (p_new, q_new, a_new, b_new, cones_new)
}

///|
fn ChordalInfo::decomp_reverse_compact(
  self : ChordalInfo,
  new_vars : DefaultVariables,
  old_vars : DefaultVariables,
  old_cones : Array[SupportedConeT],
) -> Unit {
  let cone_maps = self.cone_maps.unwrap()
  let orig_starts = Array::make(self.init_cones.length(), 0)
  let mut off = 0
  for i in 0..<self.init_cones.length() {
    orig_starts[i] = off
    off += self.init_cones[i].nvars()
  }
  let mut row_ptr = 0
  for k in 0..<old_cones.length() {
    let cone = old_cones[k]
    let cmap = cone_maps[k]
    let orig_start = orig_starts[cmap.orig_index]
    match cmap.tree_and_clique {
      None => {
        let nv = cone.nvars()
        for i in 0..<nv {
          new_vars.s[orig_start + i] = old_vars.s[row_ptr + i]
          new_vars.z[orig_start + i] = old_vars.z[row_ptr + i]
        }
        row_ptr += nv
      }
      Some((tree_idx, clique_idx)) => {
        let sp = self.spatterns[tree_idx]
        let clique = sp.sntree.get_clique(clique_idx)
        let mapped = Array::makei(clique.len(), fn(i) {
          sp.ordering[clique.items[i]]
        })
        mapped.sort()
        let cl = mapped.length()
        let mut counter = 0
        for j in 0..<cl {
          let vj = mapped[j]
          for i in 0..<=j {
            let vi = mapped[i]
            let dest = orig_start + coord_to_triu_idx(vi, vj)
            new_vars.s[dest] += old_vars.s[row_ptr + counter]
            new_vars.z[dest] = old_vars.z[row_ptr + counter]
            counter += 1
          }
        }
        row_ptr += triangular_number(cl)
      }
    }
  }
}

// ---------------------------------------------------------------------------
// Vandenberghe-Andersen Positive Semidefinite Matrix Completion for Dual Z
// ---------------------------------------------------------------------------

///|
fn psd_complete_matrix(a_mat : DenseMat, pattern : SparsityPattern) -> Unit {
  let sntree = pattern.sntree
  let p = pattern.ordering
  let ip = chordal_invperm(p)
  let n = a_mat.ncols
  // W = A[p, p]
  let w = DenseMat::zeros(n, n)
  for c in 0..<n {
    let pc = p[c]
    for r in 0..<n {
      w.set(r, c, a_mat.get(p[r], pc))
    }
  }
  let mut j = sntree.n_cliques - 2
  while j >= 0 {
    let nu = sntree.get_snode(j).items
    let alpha = sntree.get_separators(j).items
    let n_nu = nu.length()
    let n_alpha = alpha.length()
    if n_nu == 0 || n_alpha == 0 {
      j -= 1
      continue
    }
    let i0 = nu[0]
    let nu_set = sntree.get_snode(j)
    let alpha_set = sntree.get_separators(j)
    let eta : Array[Int32] = []
    for x in (i0 + 1)..<n {
      if !alpha_set.contains(x) && !nu_set.contains(x) {
        eta.push(x)
      }
    }
    let n_eta = eta.length()
    if n_eta == 0 {
      j -= 1
      continue
    }
    let w_aa = DenseMat::zeros(n_alpha, n_alpha)
    for c in 0..<n_alpha {
      let ac = alpha[c]
      for r in 0..<n_alpha {
        w_aa.set(r, c, w.get(alpha[r], ac))
      }
    }
    let w_av = DenseMat::zeros(n_alpha, n_nu)
    for c in 0..<n_nu {
      let vc = nu[c]
      for r in 0..<n_alpha {
        w_av.set(r, c, w.get(alpha[r], vc))
      }
    }
    let w_ea = DenseMat::zeros(n_eta, n_alpha)
    for c in 0..<n_alpha {
      let ac = alpha[c]
      for r in 0..<n_eta {
        w_ea.set(r, c, w.get(eta[r], ac))
      }
    }
    let chol = DenseCholesky::new(n_alpha)
    if chol.factor(w_aa) {
      chol.solve_mat(w_av)
    } else {
      let svd = DenseSVD::new(n_alpha)
      svd.factor(w_aa)
      svd.solve_pinv_mat(w_av)
    }
    let w_ev = DenseMat::zeros(n_eta, n_nu)
    w_ev.mul(false, w_ea, false, w_av, 1.0, 0.0)
    for c in 0..<n_nu {
      let vc = nu[c]
      for r in 0..<n_eta {
        let er = eta[r]
        let val = w_ev.get(r, c)
        w.set(er, vc, val)
        w.set(vc, er, val)
      }
    }
    j -= 1
  }
  // A = W[ip, ip]
  for c in 0..<n {
    let ipc = ip[c]
    for r in 0..<n {
      a_mat.set(r, c, w.get(ip[r], ipc))
    }
  }
}

///|
fn ChordalInfo::psd_completion(
  self : ChordalInfo,
  variables : DefaultVariables,
) -> Unit {
  let orig_starts = Array::make(self.init_cones.length(), 0)
  let mut off = 0
  for i in 0..<self.init_cones.length() {
    orig_starts[i] = off
    off += self.init_cones[i].nvars()
  }
  for sp in self.spatterns {
    let start = orig_starts[sp.orig_index]
    let dim = sp.ordering.length()
    let nv = triangular_number(dim)
    let z_mat = DenseMat::zeros(dim, dim)
    let z_slice = MutSlice::from_array(variables.z).sub(start, start + nv)
    svec_to_mat(z_mat, z_slice)
    psd_complete_matrix(z_mat, sp)
    mat_to_svec(z_slice, z_mat, true)
  }
}

// ---------------------------------------------------------------------------
// Top-Level ChordalInfo Dispatch & Summary
// ---------------------------------------------------------------------------

///|
fn ChordalInfo::decomp_augment(
  self : ChordalInfo,
  p : CscMatrix,
  q : Array[Double],
  a : CscMatrix,
  b : Array[Double],
  settings : DefaultSettings,
) -> (CscMatrix, Array[Double], CscMatrix, Array[Double], Array[SupportedConeT]) {
  if settings.chordal_decomposition_compact {
    self.decomp_augment_compact(p, q, a, b)
  } else {
    self.decomp_augment_standard(p, q, a, b)
  }
}

///|
fn ChordalInfo::decomp_reverse(
  self : ChordalInfo,
  old_vars : DefaultVariables,
  old_cones : Array[SupportedConeT],
  settings : DefaultSettings,
) -> DefaultVariables {
  let new_vars = DefaultVariables::new(self.init_n, self.init_m)
  for i in 0..<self.init_n {
    new_vars.x[i] = old_vars.x[i]
  }
  new_vars.tau = old_vars.tau
  new_vars.kappa = old_vars.kappa
  if settings.chordal_decomposition_compact {
    self.decomp_reverse_compact(new_vars, old_vars, old_cones)
  } else {
    self.decomp_reverse_standard(new_vars, old_vars)
  }
  if settings.chordal_decomposition_complete_dual {
    self.psd_completion(new_vars)
  }
  new_vars
}

///|
fn ChordalInfo::summary(
  self : ChordalInfo,
  decomposed_n : Int32,
  decomposed_m : Int32,
) -> ChordalSummary {
  let mut init_psd = 0
  for c in self.init_cones {
    match c {
      PSDTriangleConeT(_) => init_psd += 1
      _ => ()
    }
  }
  let decomposable = self.spatterns.length()
  let mut premerge_added = 0
  let mut final_added = 0
  let clique_dims : Array[Int32] = []
  for sp in self.spatterns {
    premerge_added += sp.premerge_cliques - 1
    final_added += sp.sntree.n_cliques - 1
    for i in 0..<sp.sntree.n_cliques {
      clique_dims.push(sp.sntree.get_nblk(i))
    }
  }
  {
    is_decomposed: true,
    init_psd_cones: init_psd,
    decomposable_psd_cones: decomposable,
    premerge_psd_cones: init_psd + premerge_added,
    final_psd_cones: init_psd + final_added,
    original_n: self.init_n,
    original_m: self.init_m,
    decomposed_n,
    decomposed_m,
    clique_dims,
  }
}
