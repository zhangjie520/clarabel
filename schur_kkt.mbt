///|
/// Implicit Matrix-Free Symmetric-Kronecker Dual-Schur KKT Solver for Large /
/// Dense / High-Treewidth Semidefinite Programs (`PSDTriangleConeT` + `NonnegativeConeT`).
///
/// Instead of materializing the O(d^4) dense symmetric Kronecker Hessian
/// H = W ⊗_s W inside the sparse KKT matrix (which costs O(d^4) RAM and O(d^6)
/// factorization flops and overflows Int32 at d > 256), this backend eliminates
/// dz = H^{-1} (A dx - r_z) analytically using only O(d^2) matrices W^{-1} = R^{-T} R^{-1}:
///
///   (P + A^T H^{-1} A) dx = r_x + A^T H^{-1} r_z
///   dz                    = H^{-1} (A dx - r_z)
///
/// Features:
/// - Fujisawa-Kojima-Nakata (FKN) 3-tier adaptive Schur complement assembly:
///     * Tier 1a (single diagonal entry):   O(1) per pair (v_i v_j V[p,q]^2)
///     * Tier 1b (single off-diag entry):   O(1) per pair (2 v_i v_j (V[r,p]V[s,q] + V[r,q]V[s,p]))
///     * Tier 2  (sparse low-active-rows):  active-row sparse T = F_j V, M_j = V T
///     * Tier 3  (dense matrix column):     4-way unrolled GEMM M_j = V (F_j V)
/// - Diagonal Jacobi equilibration of S before regularized Cholesky factorization
/// - Exact matrix-free iterative refinement against the unregularized KKT equations
/// - Exact Int64 pre-allocation memory budget checks (zero Int32 overflow)

///|
const SCHUR_MAX_MEMORY_BYTES : Int64 = 1610612736L // 1.5 GiB safe memory budget

///|
const DIRECT_PSD_MAX_MEMORY_BYTES : Int64 = 1610612736L // 1.5 GiB safe budget for explicit Kronecker

///|
/// Sparse per-column symmetric-matrix entries for one PSD cone block.
priv struct SchurPsdBlock {
  cone_idx : Int32
  dim : Int32
  row_start : Int32
  // CSR over columns 0..<n of upper-triangular matrix entries (p <= q)
  col_ptr : Array[Int32]
  entry_p : Array[Int32]
  entry_q : Array[Int32]
  entry_mv : Array[Double] // actual symmetric matrix entry (off-diag divided by sqrt(2))
  // Column tier partition (disjoint, covering all non-empty columns in this block)
  tier1a_cols : Array[Int32] // nnz == 1 && p == q
  tier1a_p : Array[Int32]
  tier1a_mv : Array[Double]
  tier1b_cols : Array[Int32] // nnz == 1 && p < q
  tier1b_p : Array[Int32]
  tier1b_q : Array[Int32]
  tier1b_mv : Array[Double]
  tier2_cols : Array[Int32] // moderate sparse (low active row count)
  tier2_row_ptr : Array[Int32] // slices into tier2_act_rows
  tier2_act_rows : Array[Int32]
  tier3_cols : Array[Int32] // dense columns
  // Per-block reusable d x d workspaces (zero allocation per IPM iteration)
  winv : DenseMat // V = W^{-1} = R^{-T} R^{-1}, full symmetric d x d
  w_tmp1 : DenseMat
  w_tmp2 : DenseMat
  w_tmp3 : DenseMat
  t_sparse : Array[Double] // max_act_rows * dim scratch for Tier 2
}

///|
/// Sparse per-column entries for one Nonnegative cone block.
priv struct SchurNonnegBlock {
  cone_idx : Int32
  row_start : Int32
  dim : Int32
  col_ptr : Array[Int32]
  entry_local_row : Array[Int32]
  entry_val : Array[Double]
  nonempty_cols : Array[Int32]
}

///|
/// Matrix-free Dual-Schur KKT solver for pure PSD / PSD+Nonneg conic problems.
priv struct SchurPSDKKTSolver {
  m : Int32
  n : Int32
  pmat : CscMatrix
  amat : CscMatrix
  psd_blocks : Array[SchurPsdBlock]
  nonneg_blocks : Array[SchurNonnegBlock]
  // Dense n x n Schur matrix & regularized Cholesky factor
  schur : DenseMat
  chol : DenseCholesky
  s_scale : Array[Double]
  pcg_r : Array[Double]
  pcg_z : Array[Double]
  pcg_p : Array[Double]
  pcg_ap : Array[Double]
  pcg_y : Array[Double]
  pcg_rhs : Array[Double]
  // RHS / solution / refinement workspaces
  bx : Array[Double]
  bz : Array[Double]
  sol_x : Array[Double]
  sol_z : Array[Double]
  dx : Array[Double]
  dz : Array[Double]
  ex : Array[Double]
  work_m : Array[Double]
  work_m2 : Array[Double]
  mut is_identity_scaling : Bool
  mut max_w_cond : Double
  mut nonneg_reg : Double
  mut init_cache_valid : Bool
  mut init_l : Array[Double]
  mut init_scale : Array[Double]
}

///|
/// Check whether a problem is eligible for the matrix-free Dual-Schur PSD backend
/// and compute whether Dual-Schur beats explicit-Kronecker DirectLDL (either on
/// memory/SIZE_GUARD or on estimated per-iteration factorization flops).
fn should_use_schur_psd(
  n : Int32,
  amat : CscMatrix,
  orig_cones : ArrayView[SupportedConeT],
  chordal_info : ChordalInfo?,
  settings : DefaultSettings,
) -> Bool {
  if n <= 0 || n > 5000 {
    return false
  }
  let mut max_orig_d = 0
  let mut sum_d2 : Int64 = 0L
  let mut sum_d3 : Double = 0.0
  let mut has_psd = false
  for c in orig_cones {
    match c {
      PSDTriangleConeT(d) => {
        has_psd = true
        if d > max_orig_d {
          max_orig_d = d
        }
        let d64 = d.to_int64()
        sum_d2 += d64 * d64
        let df = d.to_double()
        sum_d3 += df * df * df
      }
      NonnegativeConeT(_) => ()
      _ => return false
    }
  }
  if !has_psd || max_orig_d < 16 {
    return false
  }
  // Int64 memory budget check for Schur backend:
  // schur (n*n) + chol.l (n*n) + ~12 * sum(d^2) doubles
  let n64 = n.to_int64()
  let schur_bytes = 8L * (2L * n64 * n64 + 12L * sum_d2)
  if schur_bytes > SCHUR_MAX_MEMORY_BYTES {
    return false
  }
  // Evaluate post-chordal DirectLDL cost & max block dimension
  let mut direct_max_d = 0
  let mut direct_flops = 0.0
  let mut orig_total_svec = 0
  let mut decomp_total_svec = 0
  for c in orig_cones {
    match c {
      PSDTriangleConeT(d) => orig_total_svec += triangular_number(d)
      _ => ()
    }
  }
  match chordal_info {
    Some(ci) =>
      if settings.chordal_decomposition_enable {
        let mut p_idx = 0
        for coneidx in 0..<orig_cones.length() {
          if p_idx < ci.spatterns.length() &&
            ci.spatterns[p_idx].orig_index == coneidx {
            let sntree = ci.spatterns[p_idx].sntree
            for ci_idx in 0..<sntree.n_cliques {
              let cd = sntree.get_nblk(ci_idx)
              if cd > direct_max_d {
                direct_max_d = cd
              }
              let sv_i = triangular_number(cd)
              decomp_total_svec += sv_i
              let svec = sv_i.to_double()
              direct_flops += svec * svec * svec / 3.0
            }
            p_idx += 1
          } else {
            match orig_cones[coneidx] {
              PSDTriangleConeT(d) => {
                if d > direct_max_d {
                  direct_max_d = d
                }
                let sv_i = triangular_number(d)
                decomp_total_svec += sv_i
                let svec = sv_i.to_double()
                direct_flops += svec * svec * svec / 3.0
              }
              _ => ()
            }
          }
        }
      } else {
        decomp_total_svec = orig_total_svec
        for c in orig_cones {
          match c {
            PSDTriangleConeT(d) => {
              if d > direct_max_d {
                direct_max_d = d
              }
              let svec = triangular_number(d).to_double()
              direct_flops += svec * svec * svec / 3.0
            }
            _ => ()
          }
        }
      }
    None => {
      decomp_total_svec = orig_total_svec
      for c in orig_cones {
        match c {
          PSDTriangleConeT(d) => {
            if d > direct_max_d {
              direct_max_d = d
            }
            let svec = triangular_number(d).to_double()
            direct_flops += svec * svec * svec / 3.0
          }
          _ => ()
        }
      }
    }
  }
  // If chordal decomposition genuinely compresses a low-treewidth sparse SDP into
  // small cliques (max clique <= 24 and total svec cut by >= 30%), preserve Chordal DirectLDL!
  if chordal_info is Some(_) &&
    settings.chordal_decomposition_enable &&
    direct_max_d <= 24 &&
    decomp_total_svec * 10 <= orig_total_svec * 7 {
    return false
  }
  // If explicit Kronecker would exceed safe memory / dim > 128, always use Dual-Schur
  if direct_max_d > 128 {
    return true
  }
  // For non-decomposed pure PSD / PSD+Nonneg problems with n <= 40 and d >= 4
  // (e.g. control1, hinf1/2/3/10), Dual-Schur runs in ~1-4 ms and eliminates
  // DirectLDL's H * H^{-1} primal feasibility drift on large-||x|| H-infinity LMIs!
  if n <= 40 && max_orig_d >= 4 {
    return true
  }
  // Compare estimated per-iteration flops:
  // Schur: n^3 / 3 (Cholesky) + 12 * sum(d^3) (SVD/eig/mul) + nnzA * max_orig_d
  let nf = n.to_double()
  let schur_flops = nf * nf * nf / 3.0 +
    12.0 * sum_d3 +
    amat.nnz().to_double() * max_orig_d.to_double()
  schur_flops < 0.7 * direct_flops
}

///|
/// Pre-allocation Int64 memory safety check for explicit-Kronecker DirectLDL PSD blocks.
fn check_direct_psd_memory_budget(
  cones : ArrayView[SupportedConeT],
) -> Unit raise SolverError {
  let mut total_bytes : Int64 = 0L
  for c in cones {
    match c {
      PSDTriangleConeT(dim) => {
        let d64 = dim.to_int64()
        let svec = d64 * (d64 + 1L) / 2L
        // Dense hs_mat (svec*svec*8) + triu KKT/LDL entries (~svec*(svec+1)/2 * 16)
        let block_bytes = svec * svec * 16L
        if dim > 256 || block_bytes > DIRECT_PSD_MAX_MEMORY_BYTES {
          raise SolverError::BadInputData(
            "SIZE_GUARD: Post-chordal explicit-Kronecker PSD block dimension \{dim} (svec=\{svec}, est=\{block_bytes / 1048576L} MiB) exceeds direct KKT capability limit",
          )
        }
        total_bytes += block_bytes
        if total_bytes > DIRECT_PSD_MAX_MEMORY_BYTES {
          raise SolverError::BadInputData(
            "SIZE_GUARD: Cumulative explicit-Kronecker PSD workspace (\{total_bytes / 1048576L} MiB) exceeds safe memory budget",
          )
        }
      }
      _ => ()
    }
  }
}

///|
fn build_schur_psd_block(
  cone_idx : Int32,
  dim : Int32,
  row_start : Int32,
  amat : CscMatrix,
) -> SchurPsdBlock {
  let n = amat.ncols()
  let row_end = row_start + triangular_number(dim)
  let col_ptr = Array::make(n + 1, 0)
  let entry_p : Array[Int32] = []
  let entry_q : Array[Int32] = []
  let entry_mv : Array[Double] = []
  let tier1a_cols : Array[Int32] = []
  let tier1a_p : Array[Int32] = []
  let tier1a_mv : Array[Double] = []
  let tier1b_cols : Array[Int32] = []
  let tier1b_p : Array[Int32] = []
  let tier1b_q : Array[Int32] = []
  let tier1b_mv : Array[Double] = []
  let tier2_cols : Array[Int32] = []
  let tier2_row_ptr : Array[Int32] = [0]
  let tier2_act_rows : Array[Int32] = []
  let tier3_cols : Array[Int32] = []
  let row_seen = Array::make(dim, -1)
  let act_tmp : Array[Int32] = []
  let mut max_act = 1
  for col in 0..<n {
    let cs = amat.colptr[col]
    let ce = amat.colptr[col + 1]
    let st = entry_p.length()
    for k in cs..<ce {
      let r = amat.rowval[k]
      if r >= row_start && r < row_end {
        let local_idx = r - row_start
        let (p, q) = triu_idx_to_coord(local_idx)
        let raw_v = amat.nzval[k]
        let mv = if p == q { raw_v } else { raw_v * FRAC_1_SQRT_2 }
        entry_p.push(p)
        entry_q.push(q)
        entry_mv.push(mv)
      }
    }
    let en = entry_p.length()
    col_ptr[col + 1] = en
    let cnt = en - st
    if cnt == 0 {
      continue
    } else if cnt == 1 {
      let p = entry_p[st]
      let q = entry_q[st]
      let mv = entry_mv[st]
      if p == q {
        tier1a_cols.push(col)
        tier1a_p.push(p)
        tier1a_mv.push(mv)
      } else {
        tier1b_cols.push(col)
        tier1b_p.push(p)
        tier1b_q.push(q)
        tier1b_mv.push(mv)
      }
    } else {
      act_tmp.clear()
      for idx in st..<en {
        let p = entry_p[idx]
        let q = entry_q[idx]
        if row_seen[p] != col {
          row_seen[p] = col
          act_tmp.push(p)
        }
        if row_seen[q] != col {
          row_seen[q] = col
          act_tmp.push(q)
        }
      }
      let r_cnt = act_tmp.length()
      // Use Tier 2 sparse active-row assembly when active rows <= dim/3 (or <= 32 when dim >= 64)
      if r_cnt * 3 <= dim && cnt <= 2 * dim {
        act_tmp.sort()
        tier2_cols.push(col)
        for ar in act_tmp {
          tier2_act_rows.push(ar)
        }
        tier2_row_ptr.push(tier2_act_rows.length())
        if r_cnt > max_act {
          max_act = r_cnt
        }
      } else {
        tier3_cols.push(col)
      }
    }
  }
  {
    cone_idx,
    dim,
    row_start,
    col_ptr,
    entry_p,
    entry_q,
    entry_mv,
    tier1a_cols,
    tier1a_p,
    tier1a_mv,
    tier1b_cols,
    tier1b_p,
    tier1b_q,
    tier1b_mv,
    tier2_cols,
    tier2_row_ptr,
    tier2_act_rows,
    tier3_cols,
    winv: DenseMat::zeros(dim, dim),
    w_tmp1: DenseMat::zeros(dim, dim),
    w_tmp2: DenseMat::zeros(dim, dim),
    w_tmp3: DenseMat::zeros(dim, dim),
    t_sparse: Array::make(max_act * dim, 0.0),
  }
}

///|
fn build_schur_nonneg_block(
  cone_idx : Int32,
  dim : Int32,
  row_start : Int32,
  amat : CscMatrix,
) -> SchurNonnegBlock {
  let n = amat.ncols()
  let row_end = row_start + dim
  let col_ptr = Array::make(n + 1, 0)
  let entry_local_row : Array[Int32] = []
  let entry_val : Array[Double] = []
  let nonempty_cols : Array[Int32] = []
  for col in 0..<n {
    let cs = amat.colptr[col]
    let ce = amat.colptr[col + 1]
    let st = entry_local_row.length()
    for k in cs..<ce {
      let r = amat.rowval[k]
      if r >= row_start && r < row_end {
        entry_local_row.push(r - row_start)
        entry_val.push(amat.nzval[k])
      }
    }
    let en = entry_local_row.length()
    col_ptr[col + 1] = en
    if en > st {
      nonempty_cols.push(col)
    }
  }
  {
    cone_idx,
    row_start,
    dim,
    col_ptr,
    entry_local_row,
    entry_val,
    nonempty_cols,
  }
}

///|
fn SchurPSDKKTSolver::new(
  pmat : CscMatrix,
  amat : CscMatrix,
  cones : CompositeCone,
) -> SchurPSDKKTSolver {
  let m = amat.nrows()
  let n = amat.ncols()
  let psd_blocks : Array[SchurPsdBlock] = []
  let nonneg_blocks : Array[SchurNonnegBlock] = []
  for i in 0..<cones.cones.length() {
    let r0 = cones.rng_starts[i]
    match cones.cones[i] {
      PSD(c) => psd_blocks.push(build_schur_psd_block(i, c.n, r0, amat))
      Nonneg(c) =>
        nonneg_blocks.push(build_schur_nonneg_block(i, c.dim, r0, amat))
      _ => abort("SchurPSDKKTSolver supports PSD and Nonnegative cones only")
    }
  }
  {
    m,
    n,
    pmat,
    amat,
    psd_blocks,
    nonneg_blocks,
    schur: DenseMat::zeros(n, n),
    chol: DenseCholesky::new(n),
    s_scale: Array::make(n, 1.0),
    pcg_r: Array::make(n, 0.0),
    pcg_z: Array::make(n, 0.0),
    pcg_p: Array::make(n, 0.0),
    pcg_ap: Array::make(n, 0.0),
    pcg_y: Array::make(n, 0.0),
    pcg_rhs: Array::make(n, 0.0),
    bx: Array::make(n, 0.0),
    bz: Array::make(m, 0.0),
    sol_x: Array::make(n, 0.0),
    sol_z: Array::make(m, 0.0),
    dx: Array::make(n, 0.0),
    dz: Array::make(m, 0.0),
    ex: Array::make(n, 0.0),
    work_m: Array::make(m, 0.0),
    work_m2: Array::make(m, 0.0),
    is_identity_scaling: true,
    max_w_cond: 1.0,
    nonneg_reg: 1.0e-30,
    init_cache_valid: false,
    init_l: [],
    init_scale: [],
  }
}

///|
fn SchurPSDKKTSolver::refresh_a(
  self : SchurPSDKKTSolver,
  cones : CompositeCone,
) -> Unit {
  self.init_cache_valid = false
  for bi in 0..<self.psd_blocks.length() {
    let old = self.psd_blocks[bi]
    self.psd_blocks[bi] = build_schur_psd_block(
      old.cone_idx,
      old.dim,
      old.row_start,
      self.amat,
    )
  }
  for bi in 0..<self.nonneg_blocks.length() {
    let old = self.nonneg_blocks[bi]
    self.nonneg_blocks[bi] = build_schur_nonneg_block(
      old.cone_idx,
      old.dim,
      old.row_start,
      self.amat,
    )
  }
  ignore(cones)
}

///|
/// Accumulate `val` into lower triangle of `schur` (row = max(i,j), col = min(i,j)).
fn add_schur_lower(
  sdata : Array[Double],
  n : Int32,
  i : Int32,
  j : Int32,
  val : Double,
) -> Unit {
  if i >= j {
    sdata[j * n + i] += val
  } else {
    sdata[i * n + j] += val
  }
}

///|
/// Compute trace(F_i * M) where F_i is the sparse symmetric matrix of column `col`
/// and M is a symmetric d x d matrix (upper triangle valid: M[p, q] for p <= q).
fn dot_col_sym_mat(
  blk : SchurPsdBlock,
  col : Int32,
  mdata : Array[Double],
) -> Double {
  let d = blk.dim
  let st = blk.col_ptr[col]
  let en = blk.col_ptr[col + 1]
  let ep = blk.entry_p
  let eq = blk.entry_q
  let emv = blk.entry_mv
  let mut sum = 0.0
  for k in st..<en {
    let p = ep[k]
    let q = eq[k]
    let mv = emv[k]
    let m_pq = mdata[q * d + p]
    if p == q {
      sum += mv * m_pq
    } else {
      sum += 2.0 * mv * m_pq
    }
  }
  sum
}

///|
/// Assemble A_b^T (W_b^{-1} ⊗_s W_b^{-1}) A_b into lower triangle of `schur`
/// using the 3-tier adaptive FKN strategy.
fn assemble_psd_block_schur(
  blk : SchurPsdBlock,
  sdata : Array[Double],
  n : Int32,
  is_identity : Bool,
) -> Unit {
  let d = blk.dim
  let vdata = blk.winv.data
  let t3 = blk.tier3_cols
  let t2 = blk.tier2_cols
  let t1a = blk.tier1a_cols
  let t1a_p = blk.tier1a_p
  let t1a_mv = blk.tier1a_mv
  let t1b = blk.tier1b_cols
  let t1b_p = blk.tier1b_p
  let t1b_q = blk.tier1b_q
  let t1b_mv = blk.tier1b_mv
  // Fast path at identity scaling (V = I): S_ij += a_i^T a_j directly in O(nnz)!
  if is_identity {
    let ep = blk.entry_p
    let eq = blk.entry_q
    let emv = blk.entry_mv
    // Use w_tmp1 as dense accumulator for each column with nnz > 1, or direct O(1) for Tier 1
    // Actually even simpler: for identity V = I, dot(F_i, F_j) = tr(F_i F_j).
    // Tier 1a x Tier 1a: only when p_i == p_j
    let n1a = t1a.length()
    for a in 0..<n1a {
      let ci = t1a[a]
      let pi = t1a_p[a]
      let mi = t1a_mv[a]
      add_schur_lower(sdata, n, ci, ci, mi * mi)
      for b in (a + 1)..<n1a {
        if t1a_p[b] == pi {
          add_schur_lower(sdata, n, ci, t1a[b], mi * t1a_mv[b])
        }
      }
    }
    // Tier 1b x Tier 1b: only when (p_i, q_i) == (p_j, q_j)
    let n1b = t1b.length()
    for a in 0..<n1b {
      let ci = t1b[a]
      let pi = t1b_p[a]
      let qi = t1b_q[a]
      let mi = t1b_mv[a]
      add_schur_lower(sdata, n, ci, ci, 2.0 * mi * mi)
      for b in (a + 1)..<n1b {
        if t1b_p[b] == pi && t1b_q[b] == qi {
          add_schur_lower(sdata, n, ci, t1b[b], 2.0 * mi * t1b_mv[b])
        }
      }
    }
    // Tier 2 & Tier 3 columns: unpack F_j into w_tmp1, dot against remaining columns
    let multi_cols : Array[Int32] = []
    for c in t3 {
      multi_cols.push(c)
    }
    for c in t2 {
      multi_cols.push(c)
    }
    let m1 = blk.w_tmp1.data
    let n_multi = multi_cols.length()
    for idx_j in 0..<n_multi {
      let col_j = multi_cols[idx_j]
      blk.w_tmp1.fill(0.0)
      let st = blk.col_ptr[col_j]
      let en = blk.col_ptr[col_j + 1]
      for k in st..<en {
        let p = ep[k]
        let q = eq[k]
        let mv = emv[k]
        m1[q * d + p] = mv
        m1[p * d + q] = mv
      }
      for idx_i in idx_j..<n_multi {
        let col_i = multi_cols[idx_i]
        let v = dot_col_sym_mat(blk, col_i, m1)
        if v != 0.0 {
          add_schur_lower(sdata, n, col_i, col_j, v)
        }
      }
      for a in 0..<n1a {
        let col_i = t1a[a]
        let p = t1a_p[a]
        let v = t1a_mv[a] * m1[p * d + p]
        if v != 0.0 {
          add_schur_lower(sdata, n, col_i, col_j, v)
        }
      }
      for a in 0..<n1b {
        let col_i = t1b[a]
        let p = t1b_p[a]
        let q = t1b_q[a]
        let v = 2.0 * t1b_mv[a] * m1[q * d + p]
        if v != 0.0 {
          add_schur_lower(sdata, n, col_i, col_j, v)
        }
      }
    }
    return
  }

  // General V = W^{-1} (full symmetric d x d in blk.winv)
  let ep = blk.entry_p
  let eq = blk.entry_q
  let emv = blk.entry_mv

  // 1. Tier 3 (dense columns): M_j = V * F_j * V via 4-way unrolled GEMM
  let n3 = t3.length()
  let n2 = t2.length()
  let n1a = t1a.length()
  let n1b = t1b.length()
  let m_data = blk.w_tmp3.data
  for idx_j in 0..<n3 {
    let col_j = t3[idx_j]
    blk.w_tmp1.fill(0.0)
    let fdata = blk.w_tmp1.data
    let st = blk.col_ptr[col_j]
    let en = blk.col_ptr[col_j + 1]
    for k in st..<en {
      let p = ep[k]
      let q = eq[k]
      let mv = emv[k]
      fdata[q * d + p] = mv
      fdata[p * d + q] = mv
    }
    blk.w_tmp2.mul(false, blk.w_tmp1, false, blk.winv, 1.0, 0.0)
    blk.w_tmp3.mul(false, blk.winv, false, blk.w_tmp2, 1.0, 0.0)
    for idx_i in idx_j..<n3 {
      let col_i = t3[idx_i]
      add_schur_lower(
        sdata,
        n,
        col_i,
        col_j,
        dot_col_sym_mat(blk, col_i, m_data),
      )
    }
    for idx_i in 0..<n2 {
      let col_i = t2[idx_i]
      add_schur_lower(
        sdata,
        n,
        col_i,
        col_j,
        dot_col_sym_mat(blk, col_i, m_data),
      )
    }
    for a in 0..<n1a {
      let p = t1a_p[a]
      add_schur_lower(sdata, n, t1a[a], col_j, t1a_mv[a] * m_data[p * d + p])
    }
    for a in 0..<n1b {
      let p = t1b_p[a]
      let q = t1b_q[a]
      add_schur_lower(
        sdata,
        n,
        t1b[a],
        col_j,
        2.0 * t1b_mv[a] * m_data[q * d + p],
      )
    }
  }

  // 2. Tier 2 (sparse low-active-rows, e.g. arch0/arch2):
  //    Compute T[a_idx, c] = (F_j * V)[act_row[a_idx], c] only on active rows,
  //    then upper triangle of M_j = V * T using contiguous stride-1 columns of V!
  let row_to_pos = Array::make(d, -1)
  let t_buf = blk.t_sparse
  for idx_j in 0..<n2 {
    let col_j = t2[idx_j]
    let rs = blk.tier2_row_ptr[idx_j]
    let re = blk.tier2_row_ptr[idx_j + 1]
    let r_cnt = re - rs
    for a in 0..<r_cnt {
      let row_a = blk.tier2_act_rows[rs + a]
      row_to_pos[row_a] = a
      let off = a * d
      for c in 0..<d {
        t_buf[off + c] = 0.0
      }
    }
    // T[pos(p), c] += mv * V[q, c]  (stride-1 over c via column q of symmetric V!)
    let st = blk.col_ptr[col_j]
    let en = blk.col_ptr[col_j + 1]
    for k in st..<en {
      let p = ep[k]
      let q = eq[k]
      let mv = emv[k]
      let pos_p = row_to_pos[p]
      let tp_off = pos_p * d
      let vq_col = q * d
      for c in 0..<d {
        t_buf[tp_off + c] += mv * vdata[vq_col + c]
      }
      if p != q {
        let pos_q = row_to_pos[q]
        let tq_off = pos_q * d
        let vp_col = p * d
        for c in 0..<d {
          t_buf[tq_off + c] += mv * vdata[vp_col + c]
        }
      }
    }
    // Clear upper triangle of M_j (w_tmp3) and accumulate M_j[r, c] += V[row_a, r] * T[a, c]
    for c in 0..<d {
      let mcol = c * d
      for r in 0..<=c {
        m_data[mcol + r] = 0.0
      }
    }
    for a in 0..<r_cnt {
      let row_a = blk.tier2_act_rows[rs + a]
      let v_row_col = row_a * d // symmetric V: V[row_a, r] == V[r, row_a] == vdata[row_a * d + r]
      let t_off = a * d
      for c in 0..<d {
        let tac = t_buf[t_off + c]
        if tac != 0.0 {
          let mcol = c * d
          for r in 0..<=c {
            m_data[mcol + r] += vdata[v_row_col + r] * tac
          }
        }
      }
    }
    for idx_i in idx_j..<n2 {
      let col_i = t2[idx_i]
      add_schur_lower(
        sdata,
        n,
        col_i,
        col_j,
        dot_col_sym_mat(blk, col_i, m_data),
      )
    }
    for a in 0..<n1a {
      let p = t1a_p[a]
      add_schur_lower(sdata, n, t1a[a], col_j, t1a_mv[a] * m_data[p * d + p])
    }
    for a in 0..<n1b {
      let p = t1b_p[a]
      let q = t1b_q[a]
      add_schur_lower(
        sdata,
        n,
        t1b[a],
        col_j,
        2.0 * t1b_mv[a] * m_data[q * d + p],
      )
    }
  }

  // 3. Tier 1a x Tier 1a: S[i,j] += mv_i * mv_j * V[p_i, p_j]^2
  for a in 0..<n1a {
    let ci = t1a[a]
    let pi = t1a_p[a]
    let mi = t1a_mv[a]
    let vpi = pi * d
    for b in a..<n1a {
      let cj = t1a[b]
      let pj = t1a_p[b]
      let v_ij = vdata[vpi + pj]
      add_schur_lower(sdata, n, ci, cj, mi * t1a_mv[b] * (v_ij * v_ij))
    }
  }

  // 4. Tier 1a x Tier 1b: S[i,j] += 2 * mv_i * mv_j * V[p_i, p_j] * V[p_i, q_j]
  for a in 0..<n1a {
    let ci = t1a[a]
    let pi = t1a_p[a]
    let mi2 = 2.0 * t1a_mv[a]
    let vpi = pi * d
    for b in 0..<n1b {
      let cj = t1b[b]
      let pj = t1b_p[b]
      let qj = t1b_q[b]
      add_schur_lower(
        sdata,
        n,
        ci,
        cj,
        mi2 * t1b_mv[b] * vdata[vpi + pj] * vdata[vpi + qj],
      )
    }
  }

  // 5. Tier 1b x Tier 1b: S[i,j] += 2 * mv_i * mv_j * (V[p_i,p_j]*V[q_i,q_j] + V[p_i,q_j]*V[q_i,p_j])
  for a in 0..<n1b {
    let ci = t1b[a]
    let pi = t1b_p[a]
    let qi = t1b_q[a]
    let mi2 = 2.0 * t1b_mv[a]
    let vpi = pi * d
    let vqi = qi * d
    for b in a..<n1b {
      let cj = t1b[b]
      let pj = t1b_p[b]
      let qj = t1b_q[b]
      let term = vdata[vpi + pj] * vdata[vqi + qj] +
        vdata[vpi + qj] * vdata[vqi + pj]
      add_schur_lower(sdata, n, ci, cj, mi2 * t1b_mv[b] * term)
    }
  }
}

///|
fn SchurPSDKKTSolver::apply_h_inv(
  self : SchurPSDKKTSolver,
  out : Array[Double],
  v : Array[Double],
  cones : CompositeCone,
) -> Unit {
  if self.is_identity_scaling {
    for i in 0..<self.m {
      out[i] = v[i]
    }
    return
  }
  let vs = MutSlice::from_array(v)
  let os = MutSlice::from_array(out)
  for blk in self.psd_blocks {
    let nv = triangular_number(blk.dim)
    let r0 = blk.row_start
    let r1 = r0 + nv
    svec_to_mat(blk.w_tmp1, vs.sub(r0, r1))
    if self.max_w_cond > 1.0e4 {
      // Factored congruence H^{-1}(X) = R^{-T} (R^{-1} X R^{-T}) R^{-1} avoids
      // squaring kappa(R^{-1}) -> kappa(W^{-1}) = kappa(R^{-1})^2 at deep mu <= 1e-10!
      match cones.cones[blk.cone_idx] {
        PSD(c) => {
          blk.w_tmp2.mul(false, blk.w_tmp1, true, c.rinv_mat, 1.0, 0.0)
          blk.w_tmp3.mul(false, c.rinv_mat, false, blk.w_tmp2, 1.0, 0.0)
          blk.w_tmp2.mul(false, blk.w_tmp3, false, c.rinv_mat, 1.0, 0.0)
          blk.w_tmp3.mul(true, c.rinv_mat, false, blk.w_tmp2, 1.0, 0.0)
        }
        _ => ()
      }
    } else {
      blk.w_tmp2.mul(false, blk.w_tmp1, false, blk.winv, 1.0, 0.0)
      blk.w_tmp3.mul(false, blk.winv, false, blk.w_tmp2, 1.0, 0.0)
    }
    mat_to_svec(os.sub(r0, r1), blk.w_tmp3, false)
  }
  for blk in self.nonneg_blocks {
    match cones.cones[blk.cone_idx] {
      Nonneg(c) => {
        let r0 = blk.row_start
        let w = c.w
        let reg = self.nonneg_reg
        for k in 0..<blk.dim {
          let wk = w[k]
          out[r0 + k] = v[r0 + k] / (wk * wk + reg)
        }
      }
      _ => ()
    }
  }
}

///|
fn SchurPSDKKTSolver::update_impl(
  self : SchurPSDKKTSolver,
  cones : CompositeCone,
  settings : DefaultSettings,
  is_identity : Bool,
) -> Bool {
  self.is_identity_scaling = is_identity
  let n = self.n
  let sdata = self.schur.data
  // Zero lower triangle of S
  for j in 0..<n {
    let jcol = j * n
    for i in j..<n {
      sdata[jcol + i] = 0.0
    }
  }
  // 1. Add symmetric P (stored upper-triangular in pmat) into lower triangle of S
  if self.pmat.nnz() > 0 {
    let p_colptr = self.pmat.colptr
    let p_rowval = self.pmat.rowval
    let p_nzval = self.pmat.nzval
    for col in 0..<n {
      for k in p_colptr[col]..<p_colptr[col + 1] {
        let row = p_rowval[k]
        add_schur_lower(sdata, n, row, col, p_nzval[k])
      }
    }
  }
  // 2. Compute W_b^{-1} = R_b^{-T} R_b^{-1} for each PSD block and accumulate Schur
  let mut max_cond = 1.0
  for blk in self.psd_blocks {
    if !is_identity {
      match cones.cones[blk.cone_idx] {
        PSD(c) => {
          blk.winv.syrk_t_sym(c.rinv_mat, 1.0)
          let mut wmax = 0.0
          let mut vinmax = 0.0
          let wd = c.w_mat.data
          let vd = blk.winv.data
          let d = blk.dim
          for k in 0..<d {
            let dk = wd[k * d + k]
            let vk = vd[k * d + k]
            if dk > wmax {
              wmax = dk
            }
            if vk > vinmax {
              vinmax = vk
            }
          }
          let cond = wmax * vinmax
          if cond > max_cond {
            max_cond = cond
          }
        }
        _ => ()
      }
    }
    assemble_psd_block_schur(blk, sdata, n, is_identity)
  }
  self.max_w_cond = max_cond
  // 3. Accumulate Nonnegative cone blocks: S += A_b^T diag(1 / max(w^2, 1e-30)) A_b
  //    Keep floor at 1e-30 (never 1e-14!) so active Nonneg variables (w^2 ~ 1e-13 on arch0)
  //    retain full dual-step precision down to mu = 1e-14!
  let nonneg_reg = 1.0e-30
  self.nonneg_reg = nonneg_reg
  for blk in self.nonneg_blocks {
    let d_inv = Array::make(blk.dim, 1.0)
    if !is_identity {
      match cones.cones[blk.cone_idx] {
        Nonneg(c) =>
          for k in 0..<blk.dim {
            let wk = c.w[k]
            let hk = wk * wk
            d_inv[k] = 1.0 / (hk + nonneg_reg)
          }
        _ => ()
      }
    }
    let ne = blk.nonempty_cols
    let n_ne = ne.length()
    let cptr = blk.col_ptr
    let lrow = blk.entry_local_row
    let vals = blk.entry_val
    // Scatter-gather via dense row scratch
    let scratch = Array::make(blk.dim, 0.0)
    for a in 0..<n_ne {
      let cj = ne[a]
      let st_j = cptr[cj]
      let en_j = cptr[cj + 1]
      for k in st_j..<en_j {
        let r = lrow[k]
        scratch[r] = vals[k] * d_inv[r]
      }
      for b in a..<n_ne {
        let ci = ne[b]
        let st_i = cptr[ci]
        let en_i = cptr[ci + 1]
        let mut sum = 0.0
        for k in st_i..<en_i {
          sum += vals[k] * scratch[lrow[k]]
        }
        if sum != 0.0 {
          add_schur_lower(sdata, n, ci, cj, sum)
        }
      }
      for k in st_j..<en_j {
        scratch[lrow[k]] = 0.0
      }
    }
  }
  // 4. Diagonal Jacobi equilibration of S so every diagonal entry is 1.0 before Cholesky!
  let s_scale = self.s_scale
  for i in 0..<n {
    let dii = sdata[i * n + i]
    if !dii.is_finite() {
      return false
    }
    s_scale[i] = if dii > 1.0e-30 { 1.0 / dii.sqrt() } else { 1.0 }
  }
  for j in 0..<n {
    let jcol = j * n
    let sj = s_scale[j]
    for i in j..<n {
      sdata[jcol + i] *= s_scale[i] * sj
    }
  }
  // 5. Static regularization on normalized diagonal (applied gently so PCG
  //    refines against the unregularized equilibrated Schur matrix in self.schur!):
  //    Save diagonal shift into pcg_y temporarily, factor regularized copy, then restore!
  if settings.static_regularization_enable {
    let c_reg = settings.static_regularization_constant
    let p_reg = settings.static_regularization_proportional
    for i in 0..<n {
      let si = s_scale[i]
      let shift = c_reg * si * si + p_reg
      self.pcg_y[i] = shift
      sdata[i * n + i] += shift
    }
  } else {
    for i in 0..<n {
      self.pcg_y[i] = 0.0
    }
  }
  // 6. Regularized Cholesky factorization of equilibrated Schur matrix (unit diagonal).
  //    On unit-diagonal S_eq, clamping pivots at 1e-13 -> 2e-7 creates 10^6x spikes
  //    on deep IPM iterates (mu ~ 1e-11); use tight equilibrated thresholds (1e-15 -> 1e-13)
  //    paired with PCG + exact Schur iterative refinement.
  let eq_eps = if settings.dynamic_regularization_eps < 1.0e-15 {
    settings.dynamic_regularization_eps
  } else {
    1.0e-15
  }
  let eq_delta = if settings.dynamic_regularization_delta < 1.0e-13 {
    settings.dynamic_regularization_delta
  } else {
    1.0e-13
  }
  let ok = self.chol.factor_regularized(
    self.schur,
    settings.dynamic_regularization_enable,
    eq_eps,
    eq_delta,
  )
  // Restore exact unregularized equilibrated diagonal in self.schur for PCG matvecs
  for i in 0..<n {
    sdata[i * n + i] -= self.pcg_y[i]
  }
  ok
}

///|
fn SchurPSDKKTSolver::update_for_initial_point(
  self : SchurPSDKKTSolver,
  cones : CompositeCone,
  settings : DefaultSettings,
) -> Bool {
  if self.init_cache_valid {
    self.is_identity_scaling = true
    let dst_l = self.chol.l.data
    for i in 0..<dst_l.length() {
      dst_l[i] = self.init_l[i]
    }
    for i in 0..<self.s_scale.length() {
      self.s_scale[i] = self.init_scale[i]
    }
    return true
  }
  let ok = self.update_impl(cones, settings, true)
  if ok {
    self.init_l = self.chol.l.data.copy()
    self.init_scale = self.s_scale.copy()
    self.init_cache_valid = true
  }
  ok
}

///|
fn SchurPSDKKTSolver::update(
  self : SchurPSDKKTSolver,
  cones : CompositeCone,
  settings : DefaultSettings,
) -> Bool {
  self.update_impl(cones, settings, false)
}

///|
fn SchurPSDKKTSolver::setrhs(
  self : SchurPSDKKTSolver,
  rhsx : Array[Double],
  rhsz : Array[Double],
) -> Unit {
  for i in 0..<self.n {
    self.bx[i] = rhsx[i]
  }
  for i in 0..<self.m {
    self.bz[i] = rhsz[i]
  }
}

///|
/// Apply H^{-1} specifically to `A * x` exploiting diagonal-only PSD blocks
/// (e.g. Max-Cut / mcp / maxG where A*x is purely diagonal -> 0.5*d^3 vs 2*d^3).
fn SchurPSDKKTSolver::apply_h_inv_ax(
  self : SchurPSDKKTSolver,
  out : Array[Double],
  ax : Array[Double],
  cones : CompositeCone,
) -> Unit {
  if self.is_identity_scaling {
    for i in 0..<self.m {
      out[i] = ax[i]
    }
    return
  }
  let axs = MutSlice::from_array(ax)
  let os = MutSlice::from_array(out)
  for blk in self.psd_blocks {
    let d = blk.dim
    let nv = triangular_number(d)
    let r0 = blk.row_start
    let r1 = r0 + nv
    // Fast diagonal congruence when block has only Tier 1a (diagonal) A entries:
    // (V * diag(v) * V)[r, c] = sum_k V[k, r] * v[k] * V[k, c]  (upper triangle only = 0.5*d^3!)
    if blk.tier1b_cols.is_empty() &&
      blk.tier2_cols.is_empty() &&
      blk.tier3_cols.is_empty() {
      let vdata = blk.winv.data
      let mdata = blk.w_tmp3.data
      let diag_v = Array::make(d, 0.0)
      for k in 0..<d {
        diag_v[k] = ax[r0 + triangular_index(k)]
      }
      for c in 0..<d {
        let mcol = c * d
        for r in 0..<=c {
          mdata[mcol + r] = 0.0
        }
      }
      for k in 0..<d {
        let vk = diag_v[k]
        if vk != 0.0 {
          let kcol = k * d
          for c in 0..<d {
            let coef = vk * vdata[kcol + c]
            let mcol = c * d
            for r in 0..<=c {
              mdata[mcol + r] += vdata[kcol + r] * coef
            }
          }
        }
      }
      mat_to_svec(os.sub(r0, r1), blk.w_tmp3, true)
    } else if self.max_w_cond > 1.0e4 {
      svec_to_mat(blk.w_tmp1, axs.sub(r0, r1))
      match cones.cones[blk.cone_idx] {
        PSD(c) => {
          blk.w_tmp2.mul(false, blk.w_tmp1, true, c.rinv_mat, 1.0, 0.0)
          blk.w_tmp3.mul(false, c.rinv_mat, false, blk.w_tmp2, 1.0, 0.0)
          blk.w_tmp2.mul(false, blk.w_tmp3, false, c.rinv_mat, 1.0, 0.0)
          blk.w_tmp3.mul(true, c.rinv_mat, false, blk.w_tmp2, 1.0, 0.0)
        }
        _ => ()
      }
      mat_to_svec(os.sub(r0, r1), blk.w_tmp3, false)
    } else {
      svec_to_mat(blk.w_tmp1, axs.sub(r0, r1))
      blk.w_tmp2.mul(false, blk.w_tmp1, false, blk.winv, 1.0, 0.0)
      blk.w_tmp3.mul(false, blk.winv, false, blk.w_tmp2, 1.0, 0.0)
      mat_to_svec(os.sub(r0, r1), blk.w_tmp3, false)
    }
  }
  for blk in self.nonneg_blocks {
    match cones.cones[blk.cone_idx] {
      Nonneg(c) => {
        let r0 = blk.row_start
        let w = c.w
        let reg = self.nonneg_reg
        for k in 0..<blk.dim {
          let wk = w[k]
          out[r0 + k] = ax[r0 + k] / (wk * wk + reg)
        }
      }
      _ => ()
    }
  }
}

///|
/// Symmetric matvec `out = S_eq * v` reading lower triangle of `self.schur`.
fn SchurPSDKKTSolver::schur_symv(
  self : SchurPSDKKTSolver,
  out : Array[Double],
  v : Array[Double],
) -> Unit {
  let n = self.n
  let sdata = self.schur.data
  for i in 0..<n {
    out[i] = 0.0
  }
  for j in 0..<n {
    let jcol = j * n
    let vj = v[j]
    let mut dot = sdata[jcol + j] * vj
    for i in (j + 1)..<n {
      let sij = sdata[jcol + i]
      out[i] += sij * vj
      dot += sij * v[i]
    }
    out[j] += dot
  }
}

///|
/// Solve equilibrated Schur system `S_eq * y = rhs` in-place on `out_x` using
/// Cholesky preconditioner `L * L^T` + automatic Preconditioned Conjugate Gradient
/// (PCG) whenever static/dynamic pivot regularization leaves residual > 1e-12.
fn SchurPSDKKTSolver::solve_schur_with_pcg(
  self : SchurPSDKKTSolver,
  out_x : Array[Double],
) -> Unit {
  let n = self.n
  let sc = self.s_scale
  let rhs = self.pcg_rhs
  let y = self.pcg_y
  for i in 0..<n {
    let ri = out_x[i] * sc[i]
    rhs[i] = ri
    y[i] = ri
  }
  self.chol.solve_vec(y)
  // On well-conditioned or huge n where Cholesky is already exact, check residual first
  if n <= 1200 {
    let rhs_norm = vec_norm_inf(rhs[:])
    if rhs_norm > 0.0 {
      let r = self.pcg_r
      let ap = self.pcg_ap
      self.schur_symv(ap, y)
      let mut r_inf = 0.0
      for i in 0..<n {
        let ri = rhs[i] - ap[i]
        r[i] = ri
        let ari = ri.abs()
        if ari > r_inf {
          r_inf = ari
        }
      }
      let target = 1.0e-14 * rhs_norm
      if r_inf > 1.0e-13 * rhs_norm {
        let z = self.pcg_z
        let p = self.pcg_p
        let mut best_r = r_inf
        let best_y = y.copy()
        for i in 0..<n {
          z[i] = r[i]
        }
        self.chol.solve_vec(z)
        let mut rz = 0.0
        for i in 0..<n {
          p[i] = z[i]
          rz += r[i] * z[i]
        }
        let max_pcg = if n <= 400 { 60 } else { 25 }
        for _ in 0..<max_pcg {
          if rz <= 0.0 || !rz.is_finite() {
            break
          }
          self.schur_symv(ap, p)
          let mut pap = 0.0
          for i in 0..<n {
            pap += p[i] * ap[i]
          }
          if pap <= 0.0 || !pap.is_finite() {
            break
          }
          let alpha = rz / pap
          let mut cur_inf = 0.0
          for i in 0..<n {
            y[i] += alpha * p[i]
            let ri = r[i] - alpha * ap[i]
            r[i] = ri
            let ari = ri.abs()
            if ari > cur_inf {
              cur_inf = ari
            }
          }
          if cur_inf < best_r {
            best_r = cur_inf
            for i in 0..<n {
              best_y[i] = y[i]
            }
          }
          if cur_inf <= target {
            break
          }
          for i in 0..<n {
            z[i] = r[i]
          }
          self.chol.solve_vec(z)
          let mut rz_new = 0.0
          for i in 0..<n {
            rz_new += r[i] * z[i]
          }
          let beta = rz_new / rz
          for i in 0..<n {
            p[i] = z[i] + beta * p[i]
          }
          rz = rz_new
        }
        for i in 0..<n {
          y[i] = best_y[i]
        }
      }
    }
  }
  for i in 0..<n {
    out_x[i] = y[i] * sc[i]
  }
}

///|
/// Single direct Schur back-solve for (rx, rz) -> (out_x, out_z).
fn SchurPSDKKTSolver::direct_solve_pair(
  self : SchurPSDKKTSolver,
  out_x : Array[Double],
  out_z : Array[Double],
  rx : Array[Double],
  rz : Array[Double],
  cones : CompositeCone,
) -> Unit {
  let n = self.n
  let m = self.m
  // Check if rz is identically zero (common in initial point solve)
  let mut rz_zero = true
  for i in 0..<m {
    if rz[i] != 0.0 {
      rz_zero = false
      break
    }
  }
  // out_x = rx + A^T (H^{-1} rz), keeping u = H^{-1} rz in work_m
  for i in 0..<n {
    out_x[i] = rx[i]
  }
  if !rz_zero {
    self.apply_h_inv(self.work_m, rz, cones)
    self.amat.gemv_t(out_x, self.work_m[:], 1.0, 1.0)
  }
  // Solve equilibrated Schur system with automatic PCG refinement when regularized
  self.solve_schur_with_pcg(out_x)
  // Recover out_z = H^{-1} (A x - rz):
  // When rz == 0 or diagonal-only A on well-conditioned iterates, exploit sparse A*x;
  // when W is ill-conditioned (max_w_cond > 1e4), subtract A*x - rz FIRST to avoid
  // catastrophic H^{-1}(Ax) - H^{-1}(rz) cancellation!
  if rz_zero {
    for i in 0..<m {
      self.work_m2[i] = 0.0
    }
    self.amat.gemv(self.work_m2, out_x[:], 1.0, 0.0)
    self.apply_h_inv_ax(out_z, self.work_m2, cones)
  } else if self.max_w_cond <= 1.0e4 && !self.is_identity_scaling {
    let mut all_diag = true
    for blk in self.psd_blocks {
      if !blk.tier1b_cols.is_empty() ||
        !blk.tier2_cols.is_empty() ||
        !blk.tier3_cols.is_empty() {
        all_diag = false
        break
      }
    }
    if all_diag {
      for i in 0..<m {
        self.work_m2[i] = 0.0
      }
      self.amat.gemv(self.work_m2, out_x[:], 1.0, 0.0)
      self.apply_h_inv_ax(out_z, self.work_m2, cones)
      for i in 0..<m {
        out_z[i] -= self.work_m[i]
      }
    } else {
      for i in 0..<m {
        self.work_m2[i] = -rz[i]
      }
      self.amat.gemv(self.work_m2, out_x[:], 1.0, 1.0)
      self.apply_h_inv(out_z, self.work_m2, cones)
    }
  } else {
    for i in 0..<m {
      self.work_m2[i] = -rz[i]
    }
    self.amat.gemv(self.work_m2, out_x[:], 1.0, 1.0)
    self.apply_h_inv(out_z, self.work_m2, cones)
  }
}

///|
/// Fast dual-row KKT residual `ex = bx - P x - A^T z` in O(nnz(A) + nnz(P))
/// (zero d x d GEMMs!). Since Schur recovery sets z = H^{-1}(A x - bz),
/// the primal block A x - H z = bz holds analytically.
fn SchurPSDKKTSolver::kkt_ex_inf(
  self : SchurPSDKKTSolver,
  x : Array[Double],
  z : Array[Double],
) -> Double {
  let n = self.n
  for i in 0..<n {
    self.ex[i] = self.bx[i]
  }
  if self.pmat.nnz() > 0 {
    self.pmat.symv(self.ex, x[:], -1.0, 1.0)
  }
  self.amat.gemv_t(self.ex, z[:], -1.0, 1.0)
  vec_norm_inf(self.ex[:])
}

///|
/// Solve the KKT system with exact Schur-complement iterative refinement:
/// since z = H^{-1}(A x - b_z) satisfies the primal block A x - H z = b_z
/// analytically without H * H^{-1} roundoff amplification, refining the dual
/// residual ex = b_x - P x - A^T z via S dx = ex, dz = H^{-1}(A dx) drives
/// ||ex||_inf down to machine tolerance even when kappa(W) > 1e10 (e.g. arch0),
/// using 3x fewer GEMMs than full augmented-system refinement.
fn SchurPSDKKTSolver::solve(
  self : SchurPSDKKTSolver,
  lhsx : Array[Double]?,
  lhsz : Array[Double]?,
  cones : CompositeCone,
  settings : DefaultSettings,
) -> Bool {
  let n = self.n
  let m = self.m
  self.direct_solve_pair(self.sol_x, self.sol_z, self.bx, self.bz, cones)
  let ok = if settings.iterative_refinement_enable {
    let normb_x = vec_norm_inf(self.bx[:])
    let normb_z = vec_norm_inf(self.bz[:])
    let normb = if normb_x > normb_z { normb_x } else { normb_z }
    let tol = settings.iterative_refinement_abstol +
      settings.iterative_refinement_reltol * normb
    let mut norme = self.kkt_ex_inf(self.sol_x, self.sol_z)
    if !norme.is_finite() {
      false
    } else {
      let mut ref_ok = true
      let max_ir = settings.iterative_refinement_max_iter
      for _ in 0..<max_ir {
        if norme <= tol {
          break
        }
        let last_norme = norme
        // Solve S * dx = ex (with PCG refinement when S was regularized),
        // then recover dz = H^{-1}(A * dx) so A*dx - H*dz = 0 identically.
        for i in 0..<n {
          self.dx[i] = self.ex[i]
        }
        self.solve_schur_with_pcg(self.dx)
        for i in 0..<m {
          self.work_m2[i] = 0.0
        }
        self.amat.gemv(self.work_m2, self.dx[:], 1.0, 0.0)
        self.apply_h_inv_ax(self.dz, self.work_m2, cones)
        for i in 0..<n {
          self.dx[i] += self.sol_x[i]
        }
        for i in 0..<m {
          self.dz[i] += self.sol_z[i]
        }
        norme = self.kkt_ex_inf(self.dx, self.dz)
        if !norme.is_finite() {
          ref_ok = false
          break
        }
        let ratio = if norme == 0.0 {
          @double.infinity
        } else {
          last_norme / norme
        }
        if ratio < settings.iterative_refinement_stop_ratio {
          if ratio > 1.0 {
            for i in 0..<n {
              self.sol_x[i] = self.dx[i]
            }
            for i in 0..<m {
              self.sol_z[i] = self.dz[i]
            }
          }
          break
        }
        for i in 0..<n {
          self.sol_x[i] = self.dx[i]
        }
        for i in 0..<m {
          self.sol_z[i] = self.dz[i]
        }
      }
      ref_ok && vec_is_finite(self.sol_x[:]) && vec_is_finite(self.sol_z[:])
    }
  } else {
    vec_is_finite(self.sol_x[:]) && vec_is_finite(self.sol_z[:])
  }
  if ok {
    match lhsx {
      Some(vx) =>
        for i in 0..<n {
          vx[i] = self.sol_x[i]
        }
      None => ()
    }
    match lhsz {
      Some(vz) =>
        for i in 0..<m {
          vz[i] = self.sol_z[i]
        }
      None => ()
    }
  }
  ok
}
