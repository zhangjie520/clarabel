///|
/// Sparse KKT matrix assembly, cone expansion maps, static regularization,
/// iterative refinement, and DefaultKKTSystem solve.

///|
priv enum SparseExpansionMap {
  SOCMap(Array[Int32], Array[Int32], Array[Int32]) // u_idx, v_idx, d_idx(len 2)
  GenPowMap(Array[Int32], Array[Int32], Array[Int32]) // neg_idx(3*dim), pos_idx(3*dim), d_idx(len 6)
}

///|
fn SparseExpansionMap::pdim(self : SparseExpansionMap) -> Int32 {
  match self {
    SOCMap(_, _, _) => 2
    GenPowMap(_, _, _) => 6
  }
}

///|
fn SparseExpansionMap::nnz_vec(self : SparseExpansionMap) -> Int32 {
  match self {
    SOCMap(_, v, _) => 2 * v.length()
    GenPowMap(neg, pos, _) => neg.length() + pos.length()
  }
}

///|
fn SparseExpansionMap::dsigns(self : SparseExpansionMap) -> Array[Int32] {
  match self {
    SOCMap(_, _, _) => [-1, 1]
    GenPowMap(_, _, _) => [-1, -1, -1, 1, 1, 1]
  }
}

///|
priv struct LDLDataMap {
  p_map : Array[Int32]
  a_map : Array[Int32]
  hs_blocks : Array[Int32]
  sparse_maps : Array[SparseExpansionMap]
  sparse_cone_indices : Array[Int32]
  diag_p : Array[Int32]
  diag_full : Array[Int32]
  p_dim : Int32
}

///|
fn allocate_kkt_hs_len(cones : CompositeCone) -> Int32 {
  let k = cones.cones.length()
  if k == 0 {
    0
  } else {
    cones.blk_starts[k - 1] + cones.blk_lens[k - 1]
  }
}

///|
fn LDLDataMap::new(
  pmat : CscMatrix,
  amat : CscMatrix,
  cones : CompositeCone,
) -> LDLDataMap {
  let m = amat.nrows()
  let n = pmat.nrows()
  let hs_len = allocate_kkt_hs_len(cones)
  let sparse_maps : Array[SparseExpansionMap] = []
  let sparse_cone_indices : Array[Int32] = []
  let mut p_dim = 0
  for i in 0..<cones.cones.length() {
    let c = cones.cones[i]
    if c.is_sparse_expandable() {
      match c {
        SOC(sc) => {
          let map = SOCMap(Array::make(sc.dim, 0), Array::make(sc.dim, 0), [
            0, 0,
          ])
          p_dim += map.pdim()
          sparse_maps.push(map)
          sparse_cone_indices.push(i)
        }
        GenPow(gp) => {
          let dim = gp.alpha.length() + gp.dim2
          let map = GenPowMap(
            Array::make(3 * dim, 0),
            Array::make(3 * dim, 0),
            [0, 0, 0, 0, 0, 0],
          )
          p_dim += map.pdim()
          sparse_maps.push(map)
          sparse_cone_indices.push(i)
        }
        _ => ()
      }
    }
  }
  {
    p_map: Array::make(pmat.nnz(), 0),
    a_map: Array::make(amat.nnz(), 0),
    hs_blocks: Array::make(hs_len, 0),
    sparse_maps,
    sparse_cone_indices,
    diag_p: Array::make(n, 0),
    diag_full: Array::make(m + n + p_dim, 0),
    p_dim,
  }
}

///|
fn assemble_kkt_matrix(
  pmat : CscMatrix,
  amat : CscMatrix,
  cones : CompositeCone,
) -> (CscMatrix, LDLDataMap) {
  let map = LDLDataMap::new(pmat, amat, cones)
  let m = amat.nrows()
  let n = amat.ncols()
  let p = map.p_dim
  let nnz_diag_p = pmat.count_diagonal_entries(Triu)
  let mut sparse_nnz = 0
  for sm in map.sparse_maps {
    sparse_nnz += sm.nnz_vec()
  }
  let nnz_kkt = pmat.nnz() +
    n -
    nnz_diag_p +
    amat.nnz() +
    map.hs_blocks.length() +
    sparse_nnz +
    p
  let kkt = CscMatrix::spalloc(m + n + p, m + n + p, nnz_kkt)
  // 1. Column counts (Triu form)
  for i in 0..<kkt.colptr.length() {
    kkt.colptr[i] = 0
  }
  kkt.colcount_block(pmat, 0, N)
  kkt.colcount_missing_diag(pmat, 0)
  kkt.colcount_block(amat, n, T)
  let mut pcol = m + n
  let mut sm_idx = 0
  for i in 0..<cones.cones.length() {
    let row = cones.rng_starts[i] + n
    let c = cones.cones[i]
    let blockdim = c.numel()
    if c.hs_is_diagonal() {
      kkt.colcount_diag(row, blockdim)
    } else {
      kkt.colcount_dense_triangle(row, blockdim, Triu)
    }
    if c.is_sparse_expandable() {
      let sm = map.sparse_maps[sm_idx]
      match c {
        SOC(sc) => {
          kkt.colcount_colvec(sc.dim, pcol)
          kkt.colcount_colvec(sc.dim, pcol + 1)
          kkt.colcount_diag(pcol, 2)
        }
        GenPow(gp) => {
          let dim = gp.alpha.length() + gp.dim2
          for k in 0..<6 {
            kkt.colcount_colvec(dim, pcol + k)
          }
          kkt.colcount_diag(pcol, 6)
        }
        _ => ()
      }
      pcol += sm.pdim()
      sm_idx += 1
    }
  }
  // 2. Fill entries
  kkt.colcount_to_colptr()
  kkt.fill_block(pmat, map.p_map, 0, 0, N)
  kkt.fill_missing_diag(pmat, 0)
  kkt.fill_block(amat, map.a_map, 0, n, T)
  pcol = m + n
  sm_idx = 0
  let hs_slice = MutSlice::from_array(map.hs_blocks)
  for i in 0..<cones.cones.length() {
    let row = cones.rng_starts[i] + n
    let c = cones.cones[i]
    let blockdim = c.numel()
    let b_st = cones.blk_starts[i]
    let b_en = b_st + cones.blk_lens[i]
    let block = hs_slice.sub(b_st, b_en)
    if c.hs_is_diagonal() {
      kkt.fill_diag(block, row, blockdim)
    } else {
      kkt.fill_dense_triangle(block, row, blockdim, Triu)
    }
    if c.is_sparse_expandable() {
      let sm = map.sparse_maps[sm_idx]
      match sm {
        SOCMap(u_idx, v_idx, d_idx) => {
          kkt.fill_colvec(v_idx, row, pcol)
          kkt.fill_colvec(u_idx, row, pcol + 1)
          kkt.fill_diag(MutSlice::from_array(d_idx), pcol, 2)
        }
        GenPowMap(neg_idx, pos_idx, d_idx) => {
          let dim = neg_idx.length() / 3
          let tmp_col = Array::make(dim, 0)
          for k in 0..<3 {
            kkt.fill_colvec(tmp_col, row, pcol + k)
            let off = k * dim
            for j in 0..<dim {
              neg_idx[off + j] = tmp_col[j]
            }
          }
          for k in 0..<3 {
            kkt.fill_colvec(tmp_col, row, pcol + 3 + k)
            let off = k * dim
            for j in 0..<dim {
              pos_idx[off + j] = tmp_col[j]
            }
          }
          kkt.fill_diag(MutSlice::from_array(d_idx), pcol, 6)
        }
      }
      pcol += sm.pdim()
      sm_idx += 1
    }
  }
  kkt.backshift_colptrs()
  for k in 0..<map.diag_full.length() {
    map.diag_full[k] = kkt.colptr[k + 1] - 1
  }
  for k in 0..<n {
    map.diag_p[k] = kkt.colptr[k + 1] - 1
  }
  (kkt, map)
}

///|
priv struct DirectLDLKKTSolver {
  m : Int32
  n : Int32
  p : Int32
  x : Array[Double]
  b : Array[Double]
  work1 : Array[Double]
  work2 : Array[Double]
  map : LDLDataMap
  dsigns_f : Array[Double]
  diag_ldl_idx : Array[Int32]
  hs_blocks : Array[Double]
  kkt : CscMatrix
  ldl : QDLDLFactorisation
  mut init_cache_valid : Bool
  mut init_lx : Array[Double]
  mut init_d : Array[Double]
  mut init_dinv : Array[Double]
}

///|
fn DirectLDLKKTSolver::new(
  pmat : CscMatrix,
  amat : CscMatrix,
  cones : CompositeCone,
  m : Int32,
  n : Int32,
  settings : DefaultSettings,
) -> DirectLDLKKTSolver {
  let (kkt, map) = assemble_kkt_matrix(pmat, amat, cones)
  let p = map.p_dim
  let dim = n + m + p
  let dsigns = Array::make(dim, 1)
  for i in n..<(n + m) {
    dsigns[i] = -1
  }
  let mut p_off = n + m
  for sm in map.sparse_maps {
    let ds = sm.dsigns()
    for k in 0..<ds.length() {
      dsigns[p_off + k] = ds[k]
    }
    p_off += ds.length()
  }
  let qopts : QDLDLSettings = {
    amd_dense_scale: 1.5,
    perm: None,
    logical: true,
    dsigns: Some(dsigns),
    regularize_enable: settings.dynamic_regularization_enable,
    regularize_eps: settings.dynamic_regularization_eps,
    regularize_delta: settings.dynamic_regularization_delta,
  }
  let ldl = QDLDLFactorisation::new(kkt, qopts) catch {
    _ => abort("QDLDL initialization failed")
  }
  let dsigns_f = Array::makei(dim, fn(i) { dsigns[i].to_double() })
  let ato_papt = ldl.workspace.ato_papt
  let diag_ldl_idx = Array::makei(map.diag_full.length(), fn(k) {
    ato_papt[map.diag_full[k]]
  })
  {
    m,
    n,
    p,
    x: Array::make(dim, 0.0),
    b: Array::make(dim, 0.0),
    work1: Array::make(dim, 0.0),
    work2: Array::make(dim, 0.0),
    map,
    dsigns_f,
    diag_ldl_idx,
    hs_blocks: Array::make(allocate_kkt_hs_len(cones), 0.0),
    kkt,
    ldl,
    init_cache_valid: false,
    init_lx: [],
    init_d: [],
    init_dinv: [],
  }
}

///|
fn DirectLDLKKTSolver::update_values(
  self : DirectLDLKKTSolver,
  indices : ArrayView[Int32],
  values : ArrayView[Double],
) -> Unit {
  let kkt_nz = self.kkt.nzval
  for i in 0..<indices.length() {
    kkt_nz[indices[i]] = values[i]
  }
  self.ldl.update_values(indices, values)
}

///|
fn DirectLDLKKTSolver::update_values_scaled(
  self : DirectLDLKKTSolver,
  indices : ArrayView[Int32],
  values : ArrayView[Double],
  scale : Double,
) -> Unit {
  let kkt_nz = self.kkt.nzval
  let ldl_nz = self.ldl.workspace.triua.nzval
  let map = self.ldl.workspace.ato_papt
  for i in 0..<indices.length() {
    let idx = indices[i]
    let v = values[i] * scale
    kkt_nz[idx] = v
    ldl_nz[map[idx]] = v
  }
}

///|
fn DirectLDLKKTSolver::update_value_at(
  self : DirectLDLKKTSolver,
  idx : Int32,
  val : Double,
) -> Unit {
  self.kkt.nzval[idx] = val
  self.ldl.workspace.triua.nzval[self.ldl.workspace.ato_papt[idx]] = val
}

///|
fn DirectLDLKKTSolver::update_P(
  self : DirectLDLKKTSolver,
  pmat : CscMatrix,
) -> Unit {
  self.init_cache_valid = false
  self.update_values(self.map.p_map[:], pmat.nzval[:])
}

///|
fn DirectLDLKKTSolver::update_A(
  self : DirectLDLKKTSolver,
  amat : CscMatrix,
) -> Unit {
  self.init_cache_valid = false
  self.update_values(self.map.a_map[:], amat.nzval[:])
}

///|
fn DirectLDLKKTSolver::apply_cone_scaling_to_kkt(
  self : DirectLDLKKTSolver,
  cones : CompositeCone,
  write_ldl : Bool,
) -> Unit {
  cones.get_hs(self.hs_blocks)
  if write_ldl {
    self.update_values_scaled(self.map.hs_blocks[:], self.hs_blocks[:], -1.0)
  } else {
    let kkt_nz = self.kkt.nzval
    let idx_arr = self.map.hs_blocks
    let vals = self.hs_blocks
    for i in 0..<idx_arr.length() {
      kkt_nz[idx_arr[i]] = -vals[i]
    }
  }
  for idx_sm in 0..<self.map.sparse_maps.length() {
    let cone_idx = self.map.sparse_cone_indices[idx_sm]
    let sm = self.map.sparse_maps[idx_sm]
    match (cones.cones[cone_idx], sm) {
      (SOC(sc), SOCMap(u_idx, v_idx, d_idx)) =>
        match sc.sparse_data {
          Some(sd) => {
            let eta2 = sc.eta * sc.eta
            if write_ldl {
              self.update_values_scaled(u_idx[:], sd.u[:], -eta2)
              self.update_values_scaled(v_idx[:], sd.v[:], -eta2)
              self.update_value_at(d_idx[0], -eta2)
              self.update_value_at(d_idx[1], eta2)
            } else {
              let kkt_nz = self.kkt.nzval
              for i in 0..<u_idx.length() {
                kkt_nz[u_idx[i]] = -eta2 * sd.u[i]
              }
              for i in 0..<v_idx.length() {
                kkt_nz[v_idx[i]] = -eta2 * sd.v[i]
              }
              kkt_nz[d_idx[0]] = -eta2
              kkt_nz[d_idx[1]] = eta2
            }
          }
          None => ()
        }
      (GenPow(gp), GenPowMap(neg_idx, pos_idx, d_idx)) =>
        if write_ldl {
          self.update_values_scaled(neg_idx[:], gp.neg_vecs[:], 1.0)
          self.update_values_scaled(pos_idx[:], gp.pos_vecs[:], 1.0)
          self.update_value_at(d_idx[0], -1.0)
          self.update_value_at(d_idx[1], -1.0)
          self.update_value_at(d_idx[2], -1.0)
          self.update_value_at(d_idx[3], 1.0)
          self.update_value_at(d_idx[4], 1.0)
          self.update_value_at(d_idx[5], 1.0)
        } else {
          let kkt_nz = self.kkt.nzval
          for i in 0..<neg_idx.length() {
            kkt_nz[neg_idx[i]] = gp.neg_vecs[i]
          }
          for i in 0..<pos_idx.length() {
            kkt_nz[pos_idx[i]] = gp.pos_vecs[i]
          }
          kkt_nz[d_idx[0]] = -1.0
          kkt_nz[d_idx[1]] = -1.0
          kkt_nz[d_idx[2]] = -1.0
          kkt_nz[d_idx[3]] = 1.0
          kkt_nz[d_idx[4]] = 1.0
          kkt_nz[d_idx[5]] = 1.0
        }
      _ => ()
    }
  }
}

///|
/// Fast path for `default_start()`: caches the identity-scaled LDL factor across
/// parametric `(q, b)` re-solves when `(P, A)` are unchanged, skipping a full
/// QDLDL numeric factorization on every repeated solve.
fn DirectLDLKKTSolver::update_for_initial_point(
  self : DirectLDLKKTSolver,
  cones : CompositeCone,
  settings : DefaultSettings,
  budget~ : TimeBudget = TimeBudget::unlimited(),
) -> Bool {
  if self.init_cache_valid {
    self.apply_cone_scaling_to_kkt(cones, false)
    let lx = self.ldl.factor_values_slice()
    let src_lx = self.init_lx
    for i in 0..<lx.length() {
      lx[i] = src_lx[i]
    }
    let d = self.ldl.d
    let dinv = self.ldl.dinv
    let src_d = self.init_d
    let src_dinv = self.init_dinv
    for i in 0..<d.length() {
      d[i] = src_d[i]
      dinv[i] = src_dinv[i]
    }
    self.ldl.is_symbolic = false
    return true
  }
  let ok = self.update(cones, settings, budget~)
  if ok {
    let lx = self.ldl.factor_values_slice()
    let d = self.ldl.d
    let dinv = self.ldl.dinv
    if self.init_d.length() != d.length() ||
      self.init_lx.length() != lx.length() {
      self.init_lx = lx.copy()
      self.init_d = d.copy()
      self.init_dinv = dinv.copy()
    } else {
      for i in 0..<lx.length() {
        self.init_lx[i] = lx[i]
      }
      for i in 0..<d.length() {
        self.init_d[i] = d[i]
        self.init_dinv[i] = dinv[i]
      }
    }
    self.init_cache_valid = true
  }
  ok
}

///|
fn DirectLDLKKTSolver::update(
  self : DirectLDLKKTSolver,
  cones : CompositeCone,
  settings : DefaultSettings,
  budget~ : TimeBudget = TimeBudget::unlimited(),
) -> Bool {
  if budget.is_expired() {
    return false
  }
  self.apply_cone_scaling_to_kkt(cones, true)
  // Apply static regularization directly to LDL's triua diagonal without mutating self.kkt
  let diag_full = self.map.diag_full
  let diag_ldl = self.diag_ldl_idx
  let kkt_nz = self.kkt.nzval
  let ldl_nz = self.ldl.workspace.triua.nzval
  let nd = diag_full.length()
  if settings.static_regularization_enable {
    let mut maxdiag = 0.0
    for k in 0..<nd {
      let av = kkt_nz[diag_full[k]].abs()
      if av > maxdiag {
        maxdiag = av
      }
    }
    let eps = settings.static_regularization_constant +
      settings.static_regularization_proportional * maxdiag
    let dsigns_f = self.dsigns_f
    for k in 0..<nd {
      ldl_nz[diag_ldl[k]] = kkt_nz[diag_full[k]] + eps * dsigns_f[k]
    }
  } else {
    for k in 0..<nd {
      ldl_nz[diag_ldl[k]] = kkt_nz[diag_full[k]]
    }
  }
  self.ldl.refactor(budget~) catch {
    _ => false
  }
}

///|
fn DirectLDLKKTSolver::setrhs(
  self : DirectLDLKKTSolver,
  rhsx : Array[Double],
  rhsz : Array[Double],
) -> Unit {
  for i in 0..<self.n {
    self.b[i] = rhsx[i]
  }
  for i in 0..<self.m {
    self.b[self.n + i] = rhsz[i]
  }
  for i in (self.n + self.m)..<(self.n + self.m + self.p) {
    self.b[i] = 0.0
  }
}

///|
fn DirectLDLKKTSolver::get_refine_error(
  self : DirectLDLKKTSolver,
  e : Array[Double],
  xi : Array[Double],
) -> Double {
  self.kkt.symv_residual_inf(e, self.b, xi)
}

///|
fn DirectLDLKKTSolver::iterative_refinement(
  self : DirectLDLKKTSolver,
  settings : DefaultSettings,
) -> Bool {
  let e = self.work1
  let dx = self.work2
  let x = self.x
  let n_all = x.length()
  let normb = vec_norm_inf(self.b[:])
  let mut norme = self.get_refine_error(e, x)
  if !norme.is_finite() {
    return false
  }
  let tol = settings.iterative_refinement_abstol +
    settings.iterative_refinement_reltol * normb
  for _ in 0..<settings.iterative_refinement_max_iter {
    if norme <= tol {
      break
    }
    let last_norme = norme
    self.ldl.solve_add_into(dx, x, e)
    norme = self.get_refine_error(e, dx)
    if !norme.is_finite() {
      return false
    }
    let improved_ratio = last_norme / norme
    if improved_ratio < settings.iterative_refinement_stop_ratio {
      if improved_ratio > 1.0 {
        for i in 0..<n_all {
          x[i] = dx[i]
        }
      }
      break
    }
    for i in 0..<n_all {
      x[i] = dx[i]
    }
  }
  true
}

///|
fn DirectLDLKKTSolver::solve(
  self : DirectLDLKKTSolver,
  lhsx : Array[Double]?,
  lhsz : Array[Double]?,
  settings : DefaultSettings,
) -> Bool {
  self.ldl.solve_into(self.x, self.b)
  let ok = if settings.iterative_refinement_enable {
    self.iterative_refinement(settings)
  } else {
    vec_is_finite(self.x[:])
  }
  if ok {
    let x = self.x
    let n = self.n
    match lhsx {
      Some(vx) =>
        for i in 0..<n {
          vx[i] = x[i]
        }
      None => ()
    }
    match lhsz {
      Some(vz) =>
        for i in 0..<self.m {
          vz[i] = x[n + i]
        }
      None => ()
    }
  }
  ok
}

///|
priv enum KKTSolverBackend {
  DirectLDL(DirectLDLKKTSolver)
  SchurPSD(SchurPSDKKTSolver)
}

///|
priv struct DefaultKKTSystem {
  backend : KKTSolverBackend
  x1 : Array[Double]
  z1 : Array[Double]
  x2 : Array[Double]
  z2 : Array[Double]
  workx : Array[Double]
  workz : Array[Double]
  work_conic : Array[Double]
  mut qb_dot_2 : Double
  mut p_quad_x2 : Double
}

///|
fn DefaultKKTSystem::new(
  pmat : CscMatrix,
  amat : CscMatrix,
  cones : CompositeCone,
  settings : DefaultSettings,
  use_schur_psd : Bool,
) -> DefaultKKTSystem {
  let m = amat.nrows()
  let n = amat.ncols()
  let backend = if use_schur_psd {
    SchurPSD(SchurPSDKKTSolver::new(pmat, amat, cones))
  } else {
    DirectLDL(DirectLDLKKTSolver::new(pmat, amat, cones, m, n, settings))
  }
  {
    backend,
    x1: Array::make(n, 0.0),
    z1: Array::make(m, 0.0),
    x2: Array::make(n, 0.0),
    z2: Array::make(m, 0.0),
    workx: Array::make(n, 0.0),
    workz: Array::make(m, 0.0),
    work_conic: Array::make(m, 0.0),
    qb_dot_2: 0.0,
    p_quad_x2: 0.0,
  }
}

///|
fn DefaultKKTSystem::nnza(self : DefaultKKTSystem) -> Int32 {
  match self.backend {
    DirectLDL(s) => s.ldl.nnga()
    SchurPSD(s) => s.amat.nnz() + s.pmat.nnz()
  }
}

///|
fn DefaultKKTSystem::nnzl(self : DefaultKKTSystem) -> Int32 {
  match self.backend {
    DirectLDL(s) => s.ldl.nnzl()
    SchurPSD(s) => triangular_number(s.n)
  }
}

///|
fn DefaultKKTSystem::invalidate_init_cache(self : DefaultKKTSystem) -> Unit {
  match self.backend {
    DirectLDL(s) => s.init_cache_valid = false
    SchurPSD(s) => s.init_cache_valid = false
  }
}

///|
fn DefaultKKTSystem::update_for_initial_point(
  self : DefaultKKTSystem,
  cones : CompositeCone,
  settings : DefaultSettings,
  budget~ : TimeBudget = TimeBudget::unlimited(),
) -> Bool {
  match self.backend {
    DirectLDL(s) => s.update_for_initial_point(cones, settings, budget~)
    SchurPSD(s) => s.update_for_initial_point(cones, settings, budget~)
  }
}

///|
fn DefaultKKTSystem::setrhs(
  self : DefaultKKTSystem,
  rhsx : Array[Double],
  rhsz : Array[Double],
) -> Unit {
  match self.backend {
    DirectLDL(s) => s.setrhs(rhsx, rhsz)
    SchurPSD(s) => s.setrhs(rhsx, rhsz)
  }
}

///|
fn DefaultKKTSystem::solve_raw(
  self : DefaultKKTSystem,
  lhsx : Array[Double]?,
  lhsz : Array[Double]?,
  cones : CompositeCone,
  settings : DefaultSettings,
  budget~ : TimeBudget = TimeBudget::unlimited(),
) -> Bool {
  if budget.is_expired() {
    return false
  }
  match self.backend {
    DirectLDL(s) => s.solve(lhsx, lhsz, settings)
    SchurPSD(s) => s.solve(lhsx, lhsz, cones, settings, budget~)
  }
}

///|
fn DefaultKKTSystem::update(
  self : DefaultKKTSystem,
  pmat : CscMatrix,
  q : Array[Double],
  b : Array[Double],
  cones : CompositeCone,
  settings : DefaultSettings,
  budget~ : TimeBudget = TimeBudget::unlimited(),
) -> Bool {
  let factor_ok = match self.backend {
    DirectLDL(s) => s.update(cones, settings, budget~)
    SchurPSD(s) => s.update(cones, settings, budget~)
  }
  if !factor_ok || budget.is_expired() {
    return false
  }
  for i in 0..<q.length() {
    self.workx[i] = -q[i]
  }
  self.setrhs(self.workx, b)
  let ok = self.solve_raw(
    Some(self.x2),
    Some(self.z2),
    cones,
    settings,
    budget~,
  )
  if ok {
    self.qb_dot_2 = vec_dot(q[:], self.x2[:]) + vec_dot(b[:], self.z2[:])
    self.p_quad_x2 = if pmat.nnz() > 0 {
      pmat.quad_form(Triu, self.x2[:], self.x2[:])
    } else {
      0.0
    }
  }
  ok
}

///|
fn DefaultKKTSystem::update_P(
  self : DefaultKKTSystem,
  pmat : CscMatrix,
) -> Unit {
  match self.backend {
    DirectLDL(s) => s.update_P(pmat)
    SchurPSD(s) => s.init_cache_valid = false
  }
}

///|
fn DefaultKKTSystem::update_A(
  self : DefaultKKTSystem,
  amat : CscMatrix,
  cones : CompositeCone,
) -> Unit {
  match self.backend {
    DirectLDL(s) => s.update_A(amat)
    SchurPSD(s) => s.refresh_a(cones)
  }
}

///|
fn DefaultKKTSystem::solve_initial_point(
  self : DefaultKKTSystem,
  pmat : CscMatrix,
  q : Array[Double],
  b : Array[Double],
  var_x : Array[Double],
  var_s : Array[Double],
  var_z : Array[Double],
  cones : CompositeCone,
  settings : DefaultSettings,
  budget~ : TimeBudget = TimeBudget::unlimited(),
) -> Bool {
  if budget.is_expired() {
    return false
  }
  if pmat.nnz() == 0 {
    slice_fill(MutSlice::from_array(self.workx), 0.0)
    slice_copy_from(MutSlice::from_array(self.workz), MutSlice::from_array(b))
    self.setrhs(self.workx, self.workz)
    if !self.solve_raw(Some(var_x), Some(var_s), cones, settings, budget~) {
      return false
    }
    slice_negate(MutSlice::from_array(var_s))
    for i in 0..<q.length() {
      self.workx[i] = -q[i]
    }
    slice_fill(MutSlice::from_array(self.workz), 0.0)
    self.setrhs(self.workx, self.workz)
    self.solve_raw(None, Some(var_z), cones, settings, budget~)
  } else {
    for i in 0..<q.length() {
      self.workx[i] = -q[i]
    }
    slice_copy_from(MutSlice::from_array(self.workz), MutSlice::from_array(b))
    self.setrhs(self.workx, self.workz)
    let ok = self.solve_raw(Some(var_x), Some(var_z), cones, settings, budget~)
    for i in 0..<var_z.length() {
      var_s[i] = -var_z[i]
    }
    ok
  }
}

///|
fn DefaultKKTSystem::solve_step(
  self : DefaultKKTSystem,
  lhs_x : Array[Double],
  lhs_s : Array[Double],
  lhs_z : Array[Double],
  lhs_tau : Ref[Double],
  lhs_kappa : Ref[Double],
  rhs_x : Array[Double],
  rhs_s : Array[Double],
  rhs_z : Array[Double],
  rhs_tau : Double,
  rhs_kappa : Double,
  pmat : CscMatrix,
  q : Array[Double],
  b : Array[Double],
  var_x : Array[Double],
  var_s : Array[Double],
  var_z : Array[Double],
  var_tau : Double,
  var_kappa : Double,
  cones : CompositeCone,
  step_direction : StepDirection,
  settings : DefaultSettings,
  budget~ : TimeBudget = TimeBudget::unlimited(),
) -> Bool {
  if budget.is_expired() {
    return false
  }
  let n = rhs_x.length()
  let m = rhs_z.length()
  let workx = self.workx
  let workz = self.workz
  let work_conic = self.work_conic
  for i in 0..<n {
    workx[i] = rhs_x[i]
  }
  match step_direction {
    Affine =>
      for i in 0..<m {
        work_conic[i] = var_s[i]
      }
    Combined =>
      cones.delta_s_from_delta_z_offset(work_conic, rhs_s, lhs_z, var_z)
  }
  for i in 0..<m {
    workz[i] = work_conic[i] - rhs_z[i]
  }
  self.setrhs(workx, workz)
  if !self.solve_raw(Some(self.x1), Some(self.z1), cones, settings, budget~) {
    return false
  }
  let has_p = pmat.nnz() > 0
  let mut tau_num = rhs_tau -
    rhs_kappa / var_tau +
    vec_dot(q[:], self.x1[:]) +
    vec_dot(b[:], self.z1[:])
  let mut tau_den = var_kappa / var_tau - self.qb_dot_2
  if has_p {
    let inv_tau = 1.0 / var_tau
    for i in 0..<n {
      workx[i] = inv_tau * var_x[i]
    }
    tau_num += 2.0 * pmat.quad_form(Triu, workx[:], self.x1[:])
    let x2 = self.x2
    for i in 0..<n {
      workx[i] -= x2[i]
    }
    tau_den += pmat.quad_form(Triu, workx[:], workx[:]) - self.p_quad_x2
  }
  let dtau = tau_num / tau_den
  lhs_tau.val = dtau
  let x1 = self.x1
  let x2 = self.x2
  for i in 0..<n {
    lhs_x[i] = x1[i] + dtau * x2[i]
  }
  let z1 = self.z1
  let z2 = self.z2
  for i in 0..<m {
    lhs_z[i] = z1[i] + dtau * z2[i]
  }
  // Recover exact primal step lhs_s:
  // For SchurPSD, compute lhs_s = dtau * b - rhs_z - A * lhs_x directly from the
  // linear primal equation (eliminating H * H^{-1} cancellation when kappa(W) > 1e6
  // AND saving 2 d x d GEMMs per step!). For DirectLDL, keep cones.mul_hs.
  match self.backend {
    SchurPSD(s) => {
      for i in 0..<m {
        lhs_s[i] = dtau * b[i] - rhs_z[i]
      }
      s.amat.gemv(lhs_s, lhs_x[:], -1.0, 1.0)
      for r in s.zero_rows {
        lhs_s[r] = 0.0
      }
    }
    DirectLDL(_) => {
      cones.mul_hs(lhs_s, lhs_z, workz)
      for i in 0..<m {
        lhs_s[i] = -lhs_s[i] - work_conic[i]
      }
    }
  }
  lhs_kappa.val = -(rhs_kappa + var_kappa * dtau) / var_tau
  true
}
