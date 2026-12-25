///|
/// Comprehensive test & Rust `Clarabel.rs v0.11.1` oracle parity suite for
/// pure-MoonBit Sparse SDP Chordal Decomposition (`chordal.mbt`):
/// - All 3 merge strategies (`"none"`, `"parent_child"`, `"clique_graph"`)
/// - Compact and Standard (`H`-matrix) formulations
/// - Vandenberghe-Andersen positive semidefinite dual completion (`complete_dual`)
/// - Disconnected multi-component SDPs, mixed-cone SDPs, and large sparse SDPs up to 100x100 PSD
/// - Settings validation, immutability, JSON round-trip, `DataUpdateError::ChordalDecompositionIsActive`, and `chordal_summary()`.

///|
fn make_sparse_maxcut_dual_sdp(
  n : Int32,
  edges : Array[(Int32, Int32, Double)],
) -> (
  @clarabel.CscMatrix,
  Array[Double],
  @clarabel.CscMatrix,
  Array[Double],
  Array[@clarabel.SupportedConeT],
) raise {
  let svec = n * (n + 1) / 2
  let p = @clarabel.CscMatrix::zeros(n, n)
  let q = Array::make(n, 1.0)
  let deg = Array::make(n, 0.0)
  let b = Array::make(svec, 0.0)
  for e in edges {
    let (u, v, w) = e
    deg[u] += w
    deg[v] += w
    let (r, c) = if u <= v { (u, v) } else { (v, u) }
    b[c * (c + 1) / 2 + r] += 0.25 * w * @clarabel.SQRT_2
  }
  for i in 0..<n {
    b[i * (i + 1) / 2 + i] = -0.25 * deg[i]
  }
  let cb = @clarabel.CscBuilder::new(svec, n)
  for i in 0..<n {
    cb.push(i * (i + 1) / 2 + i, i, -1.0)
  }
  let a = cb.build()
  (p, q, a, b, [@clarabel.PSDTriangleConeT(n)])
}

///|
fn make_banded_chain_edges(
  n : Int32,
  bw : Int32,
) -> Array[(Int32, Int32, Double)] {
  let edges : Array[(Int32, Int32, Double)] = []
  for i in 0..<n {
    for k in 1..<=bw {
      if i + k < n {
        let w = 1.0 + 0.3 * @math.sin(0.5 * i.to_double() + 0.7 * k.to_double())
        edges.push((i, i + k, w))
      }
    }
  }
  edges
}

///|
fn make_ladder_edges(length : Int32) -> Array[(Int32, Int32, Double)] {
  let edges : Array[(Int32, Int32, Double)] = []
  for i in 0..<(length - 1) {
    edges.push((i, i + 1, 1.0 + 0.2 * @math.cos(0.4 * i.to_double())))
    edges.push(
      (length + i, length + i + 1, 1.1 + 0.2 * @math.sin(0.3 * i.to_double())),
    )
  }
  for i in 0..<length {
    edges.push((i, length + i, 1.5))
  }
  edges
}

///|
fn make_arrow_edges(n : Int32) -> Array[(Int32, Int32, Double)] {
  let edges : Array[(Int32, Int32, Double)] = []
  for i in 1..<n {
    edges.push((0, i, 1.0 + 0.1 * (i % 5).to_double()))
  }
  for i in 1..<(n - 1) {
    edges.push((i, i + 1, 0.8))
  }
  edges
}

///|
fn make_ring_edges(n : Int32) -> Array[(Int32, Int32, Double)] {
  Array::makei(n, fn(i) {
    (i, (i + 1) % n, 1.0 + 0.25 * @math.sin(0.3 * i.to_double()))
  })
}

///|
test "chordal_all_merge_methods_and_compact_vs_standard_exact_parity" {
  // 20x20 bandwidth-2 chain Max-Cut dual SDP
  // Rust Clarabel.rs v0.11.1:
  //   chordal=True  (clique_graph, compact): iters=9, obj=30.2310428290
  //   chordal=False (dense):                 iters=9, obj=30.2310428464
  let (p, q, a, b, cones) = make_sparse_maxcut_dual_sdp(
    20,
    make_banded_chain_edges(20, 2),
  )

  // Baseline dense solve (chordal disabled)
  let st_dense = @clarabel.DefaultSettings::default()
  st_dense.chordal_decomposition_enable = false
  let s_dense = @clarabel.DefaultSolver::new(
    p,
    q[:],
    a,
    b[:],
    cones[:],
    st_dense,
  )
  let sum_dense = s_dense.chordal_summary()
  assert_false(sum_dense.is_decomposed)
  assert_eq(sum_dense.init_psd_cones, 1)
  assert_eq(sum_dense.final_psd_cones, 1)
  s_dense.solve()
  assert_eq(s_dense.solution.status, @clarabel.SolverStatus::Solved)
  assert_true((s_dense.solution.obj_val - 30.2310428464).abs() < 1.0e-5)

  // Test all 6 combinations: {none, parent_child, clique_graph} x {compact=true, compact=false}
  let methods = ["none", "parent_child", "clique_graph"]
  let compacts = [true, false]
  for meth in methods {
    for compact in compacts {
      let st = @clarabel.DefaultSettings::default()
      st.chordal_decomposition_enable = true
      st.chordal_decomposition_merge_method = meth
      st.chordal_decomposition_compact = compact
      st.chordal_decomposition_complete_dual = true
      let s = @clarabel.DefaultSolver::new(p, q[:], a, b[:], cones[:], st)
      let summary = s.chordal_summary()
      assert_true(summary.is_decomposed)
      assert_eq(summary.init_psd_cones, 1)
      assert_eq(summary.decomposable_psd_cones, 1)
      assert_true(summary.final_psd_cones > 1)
      assert_true(summary.clique_dims.length() == summary.final_psd_cones)
      // Every clique should be far smaller than the original 20x20 matrix
      for cd in summary.clique_dims {
        assert_true(cd < 20)
      }
      s.solve()
      assert_eq(s.solution.status, @clarabel.SolverStatus::Solved)
      assert_true(
        (s.solution.obj_val - s_dense.solution.obj_val).abs() < 1.0e-5,
      )
      // Verify full-size un-decomposed primal/dual KKT certificate (proving psd_completion works!)
      let cert = @clarabel.verify_solution(
        p,
        q[:],
        a,
        b[:],
        cones[:],
        s.solution,
      )
      assert_true(cert.is_certified)
      assert_true(cert.max_primal_cone_violation < 1.0e-6)
      assert_true(cert.max_dual_cone_violation < 1.0e-6)
    }
  }

  // Also test complete_dual = false (primal objective & x still exact)
  let st_nocomp = @clarabel.DefaultSettings::default()
  st_nocomp.chordal_decomposition_complete_dual = false
  let s_nocomp = @clarabel.DefaultSolver::new(
    p,
    q[:],
    a,
    b[:],
    cones[:],
    st_nocomp,
  )
  s_nocomp.solve()
  assert_eq(s_nocomp.solution.status, @clarabel.SolverStatus::Solved)
  assert_true((s_nocomp.solution.obj_val - 30.2310428290).abs() < 1.0e-5)
}

///|
test "chordal_oracle_parity_chain30_ladder30_ring30_arrow40_and_chain100" {
  // 1. 30x30 Banded Chain SDP (Rust Clarabel.rs v0.11.1: iters=9, obj=45.8967650826)
  {
    let (p, q, a, b, cones) = make_sparse_maxcut_dual_sdp(
      30,
      make_banded_chain_edges(30, 2),
    )
    let s = @clarabel.DefaultSolver::new(
      p,
      q[:],
      a,
      b[:],
      cones[:],
      @clarabel.DefaultSettings::default(),
    )
    assert_true(s.chordal_summary().is_decomposed)
    s.solve()
    assert_eq(s.solution.status, @clarabel.SolverStatus::Solved)
    assert_true((s.solution.iterations - 9).abs() <= 1)
    assert_true((s.solution.obj_val - 45.8967650826).abs() < 1.0e-4)
    assert_true(
      @clarabel.verify_solution(p, q[:], a, b[:], cones[:], s.solution).is_certified,
    )
  }

  // 2. 30x30 2x15 Grid Ladder SDP (Rust Clarabel.rs v0.11.1: iters=7, obj=52.6842320775)
  {
    let (p, q, a, b, cones) = make_sparse_maxcut_dual_sdp(
      30,
      make_ladder_edges(15),
    )
    let s = @clarabel.DefaultSolver::new(
      p,
      q[:],
      a,
      b[:],
      cones[:],
      @clarabel.DefaultSettings::default(),
    )
    assert_true(s.chordal_summary().is_decomposed)
    s.solve()
    assert_eq(s.solution.status, @clarabel.SolverStatus::Solved)
    assert_true((s.solution.iterations - 7).abs() <= 2)
    assert_true((s.solution.obj_val - 52.6842320775).abs() < 1.0e-4)
    assert_true(
      @clarabel.verify_solution(p, q[:], a, b[:], cones[:], s.solution).is_certified,
    )
  }

  // 3. 30x30 Ring Max-Cut SDP (Rust Clarabel.rs v0.11.1: iters=8, obj=31.5291310989)
  {
    let (p, q, a, b, cones) = make_sparse_maxcut_dual_sdp(
      30,
      make_ring_edges(30),
    )
    let s = @clarabel.DefaultSolver::new(
      p,
      q[:],
      a,
      b[:],
      cones[:],
      @clarabel.DefaultSettings::default(),
    )
    assert_true(s.chordal_summary().is_decomposed)
    s.solve()
    assert_eq(s.solution.status, @clarabel.SolverStatus::Solved)
    assert_true((s.solution.iterations - 8).abs() <= 2)
    assert_true((s.solution.obj_val - 31.5291310989).abs() < 1.0e-4)
    assert_true(
      @clarabel.verify_solution(p, q[:], a, b[:], cones[:], s.solution).is_certified,
    )
  }

  // 4. 40x40 Arrow-Head Hub+Chain SDP (Rust Clarabel.rs v0.11.1: iters=8, obj=58.7350395025)
  {
    let (p, q, a, b, cones) = make_sparse_maxcut_dual_sdp(
      40,
      make_arrow_edges(40),
    )
    let s = @clarabel.DefaultSolver::new(
      p,
      q[:],
      a,
      b[:],
      cones[:],
      @clarabel.DefaultSettings::default(),
    )
    let sum = s.chordal_summary()
    assert_true(sum.is_decomposed)
    assert_true(sum.final_psd_cones >= 10)
    s.solve()
    assert_eq(s.solution.status, @clarabel.SolverStatus::Solved)
    assert_true((s.solution.iterations - 8).abs() <= 2)
    assert_true((s.solution.obj_val - 58.7350395025).abs() < 1.0e-4)
    assert_true(
      @clarabel.verify_solution(p, q[:], a, b[:], cones[:], s.solution).is_certified,
    )
  }

  // 5. 100x100 Sparse Banded Chain SDP (svec = 5,050 rows!)
  //    Rust Clarabel.rs v0.11.1: iters=9, obj=153.6105541763
  let (p, q, a, b, cones) = make_sparse_maxcut_dual_sdp(
    100,
    make_banded_chain_edges(100, 2),
  )
  let s = @clarabel.DefaultSolver::new(
    p,
    q[:],
    a,
    b[:],
    cones[:],
    @clarabel.DefaultSettings::default(),
  )
  let sum = s.chordal_summary()
  assert_true(sum.is_decomposed)
  assert_eq(sum.original_m, 5050)
  // Decomposed svec rows collapse from 5,050 down to < 800!
  assert_true(sum.decomposed_m < 1000)
  s.solve()
  assert_eq(s.solution.status, @clarabel.SolverStatus::Solved)
  assert_true((s.solution.iterations - 9).abs() <= 2)
  assert_true((s.solution.obj_val - 153.6105541763).abs() < 1.0e-3)
}

///|
test "chordal_disconnected_components_and_mixed_cones" {
  // 1. Disconnected 12x12 SDP consisting of two independent C6 cycles (0..5 and 6..11)
  //    Exercises `connect_graph_l` and empty-separator dual PSD completion!
  let edges : Array[(Int32, Int32, Double)] = []
  for i in 0..<6 {
    edges.push((i, (i + 1) % 6, 1.0))
    edges.push((6 + i, 6 + (i + 1) % 6, 1.5))
  }
  let (p, q, a, b, cones) = make_sparse_maxcut_dual_sdp(12, edges)
  let s_ch = @clarabel.DefaultSolver::new(
    p,
    q[:],
    a,
    b[:],
    cones[:],
    @clarabel.DefaultSettings::default(),
  )
  assert_true(s_ch.chordal_summary().is_decomposed)
  s_ch.solve()
  assert_eq(s_ch.solution.status, @clarabel.SolverStatus::Solved)
  // C6 is bipartite with 6 edges => exact Max-Cut = 6.0 * 1.0 + 6.0 * 1.5 = 15.0
  assert_true((s_ch.solution.obj_val - 15.0).abs() < 1.0e-5)
  assert_true(
    @clarabel.verify_solution(p, q[:], a, b[:], cones[:], s_ch.solution).is_certified,
  )

  // 2. Mixed-cone problem: ZeroCone(1) + Nonneg(3) + Sparse PSD(10) + Dense PSD(3) + SOC(3)
  //    Exercises interleaving decomposed & non-decomposed cones in both compact and standard forms.
  let n_psd = 10
  let svec10 = n_psd * (n_psd + 1) / 2
  let svec3 = 6
  let n = n_psd + 2 // x[0..9] for sparse PSD diag, x[10], x[11] for extra cones
  let cb_p = @clarabel.CscBuilder::square(n)
  cb_p.push(10, 10, 2.0)
  cb_p.push(11, 11, 2.0)
  let pm = cb_p.build_triu()
  let qm = Array::make(n, 1.0)
  qm[10] = -1.0
  qm[11] = -0.5

  let cb_a = @clarabel.CscBuilder::new(1 + 2 + svec10 + svec3 + 3, n)
  let bm = Array::make(1 + 2 + svec10 + svec3 + 3, 0.0)
  // ZeroCone(1): x[10] + x[11] = 1.0
  cb_a.push(0, 10, 1.0)
  cb_a.push(0, 11, 1.0)
  bm[0] = 1.0
  // Nonneg(2): x[10] >= 0, x[11] >= 0
  cb_a.push(1, 10, -1.0)
  cb_a.push(2, 11, -1.0)
  // Sparse PSD(10): path graph 0-1-2-...-9
  let off10 = 3
  for i in 0..<n_psd {
    cb_a.push(off10 + i * (i + 1) / 2 + i, i, -1.0)
    let d = if i == 0 || i == n_psd - 1 { 1.0 } else { 2.0 }
    bm[off10 + i * (i + 1) / 2 + i] = -0.25 * d
  }
  for i in 0..<(n_psd - 1) {
    let c = i + 1
    bm[off10 + c * (c + 1) / 2 + i] = 0.25 * @clarabel.SQRT_2
  }
  // Dense PSD(3): (x[10] + 1)*I + 0.2*(ones - I) >= 0 (all entries active => NOT decomposed)
  let off3 = off10 + svec10
  for i in 0..<3 {
    cb_a.push(off3 + i * (i + 1) / 2 + i, 10, -1.0)
    bm[off3 + i * (i + 1) / 2 + i] = 1.0
  }
  bm[off3 + 1] = 0.2 * @clarabel.SQRT_2
  bm[off3 + 3] = 0.2 * @clarabel.SQRT_2
  bm[off3 + 4] = 0.2 * @clarabel.SQRT_2
  // SOC(3): (2.0, x[10], x[11]) in SOC
  let off_soc = off3 + svec3
  bm[off_soc] = 2.0
  cb_a.push(off_soc + 1, 10, -1.0)
  cb_a.push(off_soc + 2, 11, -1.0)
  let am = cb_a.build()
  let cm : Array[@clarabel.SupportedConeT] = [
    @clarabel.ZeroConeT(1),
    @clarabel.NonnegativeConeT(2),
    @clarabel.PSDTriangleConeT(n_psd),
    @clarabel.PSDTriangleConeT(3),
    @clarabel.SecondOrderConeT(3),
  ]

  let st_ref = @clarabel.DefaultSettings::default()
  st_ref.chordal_decomposition_enable = false
  let s_ref = @clarabel.DefaultSolver::new(pm, qm[:], am, bm[:], cm[:], st_ref)
  s_ref.solve()
  assert_eq(s_ref.solution.status, @clarabel.SolverStatus::Solved)

  for compact in [true, false] {
    let st = @clarabel.DefaultSettings::default()
    st.chordal_decomposition_enable = true
    st.chordal_decomposition_compact = compact
    let s = @clarabel.DefaultSolver::new(pm, qm[:], am, bm[:], cm[:], st)
    let sum = s.chordal_summary()
    assert_true(sum.is_decomposed)
    assert_eq(sum.init_psd_cones, 2)
    assert_eq(sum.decomposable_psd_cones, 1)
    s.solve()
    assert_eq(s.solution.status, @clarabel.SolverStatus::Solved)
    assert_true((s.solution.obj_val - s_ref.solution.obj_val).abs() < 1.0e-5)
    assert_true(
      @clarabel.verify_solution(pm, qm[:], am, bm[:], cm[:], s.solution).is_certified,
    )
  }
}

///|
test "chordal_settings_validation_immutability_json_and_data_update_guard" {
  // 1. Invalid merge method rejected by settings validation
  let bad = @clarabel.DefaultSettings::default()
  bad.chordal_decomposition_merge_method = "bogus_strategy"
  let mut caught_bad = false
  bad.validate() catch {
    @clarabel.SolverError::SettingsError(_) => caught_bad = true
    _ => ()
  }
  assert_true(caught_bad)

  // 2. Chordal settings are immutable via update_settings
  let (p, q, a, b, cones) = make_sparse_maxcut_dual_sdp(10, make_ring_edges(10))
  let s = @clarabel.DefaultSolver::new(
    p,
    q[:],
    a,
    b[:],
    cones[:],
    @clarabel.DefaultSettings::default(),
  )
  assert_true(s.chordal_summary().is_decomposed)
  assert_false(s.is_data_update_allowed())

  // Data updates raise ChordalDecompositionIsActive
  let mut caught_upd = false
  s.update_q(q[:]) catch {
    @clarabel.DataUpdateError::ChordalDecompositionIsActive => caught_upd = true
    _ => ()
  }
  assert_true(caught_upd)

  // Immutable setting update checks
  let mut_cases : Array[(@clarabel.DefaultSettings) -> Unit] = [
    fn(st) { st.chordal_decomposition_enable = false },
    fn(st) { st.chordal_decomposition_merge_method = "none" },
    fn(st) { st.chordal_decomposition_compact = false },
    fn(st) { st.chordal_decomposition_complete_dual = false },
  ]
  for mutate in mut_cases {
    let st2 = s.settings().copy()
    mutate(st2)
    let mut caught_imm = false
    s.update_settings(st2) catch {
      @clarabel.SolverError::SettingsError(_) => caught_imm = true
      _ => ()
    }
    assert_true(caught_imm)
  }

  // 3. JSON round-trip preserves chordal settings
  let st_json = @clarabel.DefaultSettings::default()
  st_json.chordal_decomposition_enable = false
  st_json.chordal_decomposition_merge_method = "parent_child"
  st_json.chordal_decomposition_compact = false
  st_json.chordal_decomposition_complete_dual = false
  let s_j1 = @clarabel.DefaultSolver::new(p, q[:], a, b[:], cones[:], st_json)
  let raw = s_j1.to_json_str()
  let s_j2 = @clarabel.DefaultSolver::from_json_str(raw)
  assert_eq(s_j2.settings().chordal_decomposition_enable, false)
  assert_eq(s_j2.settings().chordal_decomposition_merge_method, "parent_child")
  assert_eq(s_j2.settings().chordal_decomposition_compact, false)
  assert_eq(s_j2.settings().chordal_decomposition_complete_dual, false)
}

///|
test "chordal_non_expansive_hub_star_guard" {
  // Regression test matching SDPLIB `control1` hub-star near-dense sparsity (10x10 PSD, 82% dense):
  // A dense 8x8 core (0..7) plus two leaf nodes (8, 9) each coupled to 0..7 has 45/55 triu entries.
  // Naive clique decomposition expands svec 55 -> 72 (two 9x9 cliques -> 90, or three cliques >= 55).
  // Under default `clique_graph`, the non-expansive guard must skip counter-productive expansion
  // while `"none"` still decomposes explicitly, and both must converge to the exact same certified optimum.
  let edges : Array[(Int32, Int32, Double)] = []
  for i in 0..<8 {
    for j in (i + 1)..<8 {
      edges.push((i, j, 0.5 + 0.1 * ((i + j) % 3).to_double()))
    }
  }
  for j in 0..<8 {
    edges.push((j, 8, 0.6))
    edges.push((j, 9, 0.7))
  }
  let (p, q, a, b, cones) = make_sparse_maxcut_dual_sdp(10, edges)

  // Default `clique_graph` skips counter-productive expansion
  let s_default = @clarabel.DefaultSolver::new(
    p,
    q[:],
    a,
    b[:],
    cones[:],
    @clarabel.DefaultSettings::default(),
  )
  assert_false(s_default.chordal_summary().is_decomposed)
  s_default.solve()
  assert_eq(s_default.solution.status, @clarabel.SolverStatus::Solved)
  assert_true(
    @clarabel.verify_solution(p, q[:], a, b[:], cones[:], s_default.solution).is_certified,
  )

  // Explicit `merge_method = "none"` still runs unmerged clique decomposition
  let st_none = @clarabel.DefaultSettings::default()
  st_none.chordal_decomposition_merge_method = "none"
  let s_none = @clarabel.DefaultSolver::new(p, q[:], a, b[:], cones[:], st_none)
  assert_true(s_none.chordal_summary().is_decomposed)
  s_none.solve()
  assert_eq(s_none.solution.status, @clarabel.SolverStatus::Solved)
  assert_true(
    (s_default.solution.obj_val - s_none.solution.obj_val).abs() < 1.0e-5,
  )
  assert_true(
    @clarabel.verify_solution(p, q[:], a, b[:], cones[:], s_none.solution).is_certified,
  )
}
