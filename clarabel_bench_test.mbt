///|
/// Industrial-grade sparse conic optimization benchmarks covering all 6 core problem classes
/// (LP, QP, SOCP, ExponentialCone, PowerCone, SDP) plus parametric hot-update sweeps.

///|
test "bench_sparse_lp_n200" (b : @bench.T) {
  let n = 200
  let pb = @clarabel.ProblemBuilder::new(n) catch { _ => abort("pb") }
  for i in 0..<n {
    let ci = @math.sin(0.17 * i.to_double()) -
      0.35 * @math.cos(0.05 * i.to_double())
    pb.set_linear_term(i, ci) catch {
      _ => abort("q")
    }
    pb.add_box_bounds(i, Some(0.0), Some(2.0)) catch {
      _ => abort("box")
    }
  }
  for i in 0..<(n - 2) {
    pb.add_le_constraint([(i, 1.0), (i + 1, 0.5), (i + 2, 0.25)][:], 1.8) catch {
      _ => abort("le")
    }
  }
  for g in 0..<5 {
    let terms = Array::makei(40, fn(k) { (g * 40 + k, 1.0) })
    pb.add_eq_constraint(terms[:], 15.0) catch {
      _ => abort("eq")
    }
  }
  let (p, q, a, bv, cones) = pb.build() catch { _ => abort("build") }
  let settings = @clarabel.DefaultSettings::default()
  let solver = @clarabel.DefaultSolver::new(
    p,
    q[:],
    a,
    bv[:],
    cones[:],
    settings,
  ) catch {
    _ => abort("setup")
  }
  b.bench(fn() {
    solver.solve()
    b.keep(solver.solution.obj_val)
  })
}

///|
test "bench_qp_3x3_full_solve" (b : @bench.T) {
  let p = @clarabel.CscMatrix::new(2, 2, [0, 2, 4], [0, 1, 0, 1], [
    4.0, 1.0, 1.0, 2.0,
  ])
  let a = @clarabel.CscMatrix::new(
    6,
    2,
    [0, 6, 12],
    [0, 1, 2, 3, 4, 5, 0, 1, 2, 3, 4, 5],
    [-1.0, -1.0, 0.0, 1.0, 1.0, 0.0, -1.0, 0.0, -1.0, 1.0, 0.0, 1.0],
  )
  let q = [1.0, 1.0]
  let bv = [-1.0, 0.0, 0.0, 1.0, 0.7, 0.7]
  let cones = [@clarabel.NonnegativeConeT(6)]
  let settings = @clarabel.DefaultSettings::default()
  b.bench(fn() {
    let solver = @clarabel.DefaultSolver::new(
      p,
      q[:],
      a,
      bv[:],
      cones[:],
      settings,
    ) catch {
      _ => abort("bench setup error")
    }
    solver.solve()
    b.keep(solver.solution.obj_val)
  })
}

///|
test "bench_box_qp_n200" (b : @bench.T) {
  let n = 200
  let p = @clarabel.CscMatrix::identity(n)
  let id1 = @clarabel.CscMatrix::identity(n)
  let id2 = @clarabel.CscMatrix::identity(n)
  id2.negate()
  let a = id1.vcat(id2) catch { _ => abort("vcat") }
  let q = Array::make(n, 1.0)
  let bv = Array::make(2 * n, 1.0)
  let cones = [@clarabel.NonnegativeConeT(2 * n)]
  let settings = @clarabel.DefaultSettings::default()
  settings.max_iter = 50
  let solver = @clarabel.DefaultSolver::new(
    p,
    q[:],
    a,
    bv[:],
    cones[:],
    settings,
  ) catch {
    _ => abort("setup")
  }
  b.bench(fn() {
    solver.solve()
    b.keep(solver.solution.obj_val)
  })
}

///|
test "bench_sparse_socp_portfolio_10d" (b : @bench.T) {
  let k = 10
  let p = @clarabel.CscMatrix::identity(k)
  p.scale(0.05)
  let q = Array::makei(k, fn(i) { -0.02 - 0.01 * i.to_double() })
  let rows : Array[Int32] = []
  let cols : Array[Int32] = []
  let vals : Array[Double] = []
  for j in 0..<k {
    rows.push(0)
    cols.push(j)
    vals.push(1.0)
    rows.push(1 + j)
    cols.push(j)
    vals.push(-1.0)
    rows.push(1 + k + 1 + j)
    cols.push(j)
    vals.push(-0.2)
  }
  let a = @clarabel.CscMatrix::new_from_triplets(2 + 2 * k, k, rows, cols, vals)
  let bv = Array::make(2 + 2 * k, 0.0)
  bv[0] = 1.0
  bv[1 + k] = 0.25
  let cones = [
    @clarabel.ZeroConeT(1),
    @clarabel.NonnegativeConeT(k),
    @clarabel.SecondOrderConeT(k + 1),
  ]
  let settings = @clarabel.DefaultSettings::default()
  let solver = @clarabel.DefaultSolver::new(
    p,
    q[:],
    a,
    bv[:],
    cones[:],
    settings,
  ) catch {
    _ => abort("setup")
  }
  b.bench(fn() {
    solver.solve()
    b.keep(solver.solution.obj_val)
  })
}

///|
test "bench_sparse_multi_socp_n65" (b : @bench.T) {
  // 5 groups x 12 assets + 5 epigraph vars = 65 vars, 5 sparse SOC cones of dim 13
  let groups = 5
  let gsize = 12
  let nw = groups * gsize
  let pb = @clarabel.ProblemBuilder::new(nw + groups) catch { _ => abort("pb") }
  let budget : Array[(Int32, Double)] = []
  for g in 0..<groups {
    let t_idx = nw + g
    pb.set_linear_term(t_idx, 0.4 + 0.05 * g.to_double()) catch {
      _ => abort("t")
    }
    let soc_rows : Array[Array[(Int32, Double)]] = []
    soc_rows.push([(t_idx, -1.0)])
    let gsum : Array[(Int32, Double)] = []
    for k in 0..<gsize {
      let v = g * gsize + k
      pb.set_linear_term(v, -(0.05 + 0.01 * k.to_double())) catch {
        _ => abort("v")
      }
      pb.add_box_bounds(v, Some(0.0), Some(0.1)) catch {
        _ => abort("box")
      }
      budget.push((v, 1.0))
      gsum.push((v, 1.0))
      let vol = 0.1 + 0.02 * k.to_double()
      if k + 1 < gsize {
        soc_rows.push([(v, -vol), (v + 1, -0.03)])
      } else {
        soc_rows.push([(v, -vol)])
      }
    }
    pb.add_ge_constraint(gsum[:], 0.1) catch {
      _ => abort("ge")
    }
    pb.add_cone_block(
      soc_rows[:],
      Array::make(gsize + 1, 0.0)[:],
      @clarabel.SecondOrderConeT(gsize + 1),
    ) catch {
      _ => abort("soc")
    }
  }
  pb.add_eq_constraint(budget[:], 1.0) catch {
    _ => abort("eq")
  }
  let (p, q, a, bv, cones) = pb.build() catch { _ => abort("build") }
  let solver = @clarabel.DefaultSolver::new(
    p,
    q[:],
    a,
    bv[:],
    cones[:],
    @clarabel.DefaultSettings::default(),
  ) catch {
    _ => abort("setup")
  }
  b.bench(fn() {
    solver.solve()
    b.keep(solver.solution.obj_val)
  })
}

///|
test "bench_expcone_max_entropy_5" (b : @bench.T) {
  let m = 5
  let nv = 2 * m
  let p = @clarabel.CscMatrix::zeros(nv, nv)
  let q = Array::makei(nv, fn(i) { if i < m { 0.0 } else { -1.0 } })
  let rows : Array[Int32] = []
  let cols : Array[Int32] = []
  let vals : Array[Double] = []
  for i in 0..<m {
    rows.push(3 * i)
    cols.push(m + i)
    vals.push(-1.0)
    rows.push(3 * i + 1)
    cols.push(i)
    vals.push(-1.0)
  }
  for j in 0..<m {
    rows.push(3 * m)
    cols.push(j)
    vals.push(1.0)
    rows.push(3 * m + 1)
    cols.push(j)
    vals.push(j.to_double())
  }
  let a = @clarabel.CscMatrix::new_from_triplets(
    3 * m + 2,
    nv,
    rows,
    cols,
    vals,
  )
  let bv = Array::make(3 * m + 2, 0.0)
  for i in 0..<m {
    bv[3 * i + 2] = 1.0
  }
  bv[3 * m] = 1.0
  bv[3 * m + 1] = 2.0
  let cones : Array[@clarabel.SupportedConeT] = []
  for _ in 0..<m {
    cones.push(@clarabel.ExponentialConeT)
  }
  cones.push(@clarabel.ZeroConeT(2))
  let settings = @clarabel.DefaultSettings::default()
  let solver = @clarabel.DefaultSolver::new(
    p,
    q[:],
    a,
    bv[:],
    cones[:],
    settings,
  ) catch {
    _ => abort("setup")
  }
  b.bench(fn() {
    solver.solve()
    b.keep(solver.solution.obj_val)
  })
}

///|
test "bench_powercone_pnorm_10" (b : @bench.T) {
  // Minimize sum_i t_i s.t. |x_i|^(5/3) <= t_i via 10 PowerConeT(0.6) cones
  // with coupling equality sum_i (i+1) * x_i == 25.0
  let k = 10
  let pb = @clarabel.ProblemBuilder::new(2 * k) catch { _ => abort("pb") }
  let eq_terms : Array[(Int32, Double)] = []
  for i in 0..<k {
    pb.set_linear_term(k + i, 1.0) catch {
      _ => abort("q")
    }
    eq_terms.push((i, (i + 1).to_double()))
    // (t_i, 1.0, x_i) in PowerCone(0.6) <=> t_i^0.6 >= |x_i|
    pb.add_cone_block(
      [[(k + i, -1.0)], [], [(i, -1.0)]][:],
      [0.0, 1.0, 0.0][:],
      @clarabel.PowerConeT(0.6),
    ) catch {
      _ => abort("pow")
    }
  }
  pb.add_eq_constraint(eq_terms[:], 25.0) catch {
    _ => abort("eq")
  }
  let (p, q, a, bv, cones) = pb.build() catch { _ => abort("build") }
  let solver = @clarabel.DefaultSolver::new(
    p,
    q[:],
    a,
    bv[:],
    cones[:],
    @clarabel.DefaultSettings::default(),
  ) catch {
    _ => abort("setup")
  }
  b.bench(fn() {
    solver.solve()
    b.keep(solver.solution.obj_val)
  })
}

///|
test "bench_sdp_maxcut_4x4" (b : @bench.T) {
  let s2 = @clarabel.SQRT_2
  let p = @clarabel.CscMatrix::zeros(10, 10)
  let q = [
    -0.875,
    0.5 * s2,
    -1.5,
    0.25 * s2,
    0.75 * s2,
    -2.0,
    0.125 * s2,
    0.25 * s2,
    1.0 * s2,
    -1.375,
  ]
  let rows : Array[Int32] = []
  let cols : Array[Int32] = []
  let vals : Array[Double] = []
  for i in 0..<10 {
    rows.push(i)
    cols.push(i)
    vals.push(-1.0)
  }
  let diag_cols = [0, 2, 5, 9]
  for k in 0..<4 {
    rows.push(10 + k)
    cols.push(diag_cols[k])
    vals.push(1.0)
  }
  let a = @clarabel.CscMatrix::new_from_triplets(14, 10, rows, cols, vals)
  let bv = Array::make(14, 0.0)
  for k in 0..<4 {
    bv[10 + k] = 1.0
  }
  let cones = [@clarabel.PSDTriangleConeT(4), @clarabel.ZeroConeT(4)]
  let settings = @clarabel.DefaultSettings::default()
  let solver = @clarabel.DefaultSolver::new(
    p,
    q[:],
    a,
    bv[:],
    cones[:],
    settings,
  ) catch {
    _ => abort("setup")
  }
  b.bench(fn() {
    solver.solve()
    b.keep(solver.solution.obj_val)
  })
}

///|
test "bench_sdp_maxcut_6x6" (b : @bench.T) {
  let n = 6
  let svec_dim = @clarabel.triangular_number(n)
  let edges = [
    (0, 1, 2.0),
    (1, 2, 2.0),
    (2, 0, 2.0),
    (3, 4, 3.0),
    (4, 5, 3.0),
    (5, 3, 3.0),
    (0, 3, 1.5),
    (1, 4, 1.5),
    (2, 5, 1.5),
  ]
  let pb = @clarabel.ProblemBuilder::new(svec_dim) catch { _ => abort("pb") }
  for e in edges {
    let (u, v, w) = e
    let (r, c) = if u <= v { (u, v) } else { (v, u) }
    let idx = c * (c + 1) / 2 + r
    pb.add_linear_term(idx, 0.5 * w * @clarabel.FRAC_1_SQRT_2) catch {
      _ => abort("q")
    }
  }
  for i in 0..<n {
    let idx = i * (i + 1) / 2 + i
    pb.add_eq_constraint([(idx, 1.0)][:], 1.0) catch {
      _ => abort("eq")
    }
  }
  let psd_rows = Array::makei(svec_dim, fn(k) { [(k, -1.0)] })
  pb.add_cone_block(
    psd_rows[:],
    Array::make(svec_dim, 0.0)[:],
    @clarabel.PSDTriangleConeT(n),
  ) catch {
    _ => abort("psd")
  }
  let (p, q, a, bv, cones) = pb.build() catch { _ => abort("build") }
  let solver = @clarabel.DefaultSolver::new(
    p,
    q[:],
    a,
    bv[:],
    cones[:],
    @clarabel.DefaultSettings::default(),
  ) catch {
    _ => abort("setup")
  }
  b.bench(fn() {
    solver.solve()
    b.keep(solver.solution.obj_val)
  })
}

///|
test "bench_parametric_frontier_10pt" (b : @bench.T) {
  let returns = [0.11, 0.13, 0.06, 0.035, 0.075]
  let risk_factor = [
    [0.14, 0.17, 0.05, -0.02, 0.02],
    [0.10, 0.0, 0.0, 0.0, 0.0],
    [0.0, 0.14, 0.0, 0.0, 0.0],
    [0.0, 0.0, 0.05, 0.0, 0.0],
    [0.0, 0.0, 0.0, 0.03, 0.0],
    [0.0, 0.0, 0.0, 0.0, 0.12],
  ]
  let n = returns.length()
  let k = risk_factor.length()
  let pb = @clarabel.ProblemBuilder::new(n + 1) catch { _ => abort("pb") }
  for i in 0..<n {
    pb.set_linear_term(i, -returns[i]) catch {
      _ => abort("q")
    }
  }
  pb.set_linear_term(n, 0.1) catch {
    _ => abort("qn")
  }
  let budget = Array::makei(n, fn(i) { (i, 1.0) })
  pb.add_eq_constraint(budget[:], 1.0) catch {
    _ => abort("eq")
  }
  for i in 0..<n {
    pb.add_box_bounds(i, Some(0.0), Some(0.5)) catch {
      _ => abort("box")
    }
  }
  let soc_rows : Array[Array[(Int32, Double)]] = []
  soc_rows.push([(n, -1.0)])
  for r in 0..<k {
    let row : Array[(Int32, Double)] = []
    for j in 0..<n {
      if risk_factor[r][j] != 0.0 {
        row.push((j, -risk_factor[r][j]))
      }
    }
    soc_rows.push(row)
  }
  pb.add_cone_block(
    soc_rows[:],
    Array::make(k + 1, 0.0)[:],
    @clarabel.SecondOrderConeT(k + 1),
  ) catch {
    _ => abort("soc")
  }
  let (p, q, a, bv, cones) = pb.build() catch { _ => abort("build") }
  let ps = @clarabel.ParametricSolver::new(p, q[:], a, bv[:], cones[:]) catch {
    _ => abort("ps")
  }
  let gammas = [0.05, 0.1, 0.2, 0.35, 0.5, 0.75, 1.0, 1.5, 2.5, 4.0]
  let updates = gammas.map(fn(g) {
    @clarabel.ParametricUpdate::for_q_partial(g, [n], [g])
  })
  b.bench(fn() {
    let rep = ps.solve_batch(updates[:]) catch { _ => abort("batch") }
    b.keep(rep.total_iterations)
  })
}

///|
test "bench_sparse_lp_n600" (b : @bench.T) {
  let n = 600
  let pb = @clarabel.ProblemBuilder::new(n) catch { _ => abort("pb") }
  for i in 0..<n {
    let ci = @math.sin(0.17 * i.to_double()) -
      0.35 * @math.cos(0.05 * i.to_double())
    pb.set_linear_term(i, ci) catch {
      _ => abort("q")
    }
    pb.add_box_bounds(i, Some(0.0), Some(2.0)) catch {
      _ => abort("box")
    }
  }
  for i in 0..<(n - 2) {
    pb.add_le_constraint([(i, 1.0), (i + 1, 0.5), (i + 2, 0.25)][:], 1.8) catch {
      _ => abort("le")
    }
  }
  for g in 0..<15 {
    let terms = Array::makei(40, fn(k) { (g * 40 + k, 1.0) })
    pb.add_eq_constraint(terms[:], 15.0) catch {
      _ => abort("eq")
    }
  }
  let (p, q, a, bv, cones) = pb.build() catch { _ => abort("build") }
  let solver = @clarabel.DefaultSolver::new(
    p,
    q[:],
    a,
    bv[:],
    cones[:],
    @clarabel.DefaultSettings::default(),
  ) catch {
    _ => abort("setup")
  }
  b.bench(fn() {
    solver.solve()
    b.keep(solver.solution.obj_val)
  })
}

///|
test "bench_tridiag_qp_n300" (b : @bench.T) {
  let n = 300
  let pb = @clarabel.ProblemBuilder::new(n) catch { _ => abort("pb") }
  for i in 0..<n {
    pb.add_quad_term(i, i, 4.0 + 0.01 * (i % 7).to_double()) catch {
      _ => abort("p")
    }
    if i + 1 < n {
      pb.add_quad_term(i, i + 1, -1.0) catch {
        _ => abort("poff")
      }
    }
    let qi = -2.0 * @math.sin(0.11 * i.to_double()) +
      0.5 * @math.cos(0.07 * i.to_double())
    pb.set_linear_term(i, qi) catch {
      _ => abort("q")
    }
    pb.add_box_bounds(i, Some(-1.0), Some(1.0)) catch {
      _ => abort("box")
    }
  }
  for g in 0..<5 {
    let terms = Array::makei(60, fn(k) { (g * 60 + k, 1.0) })
    pb.add_eq_constraint(terms[:], 5.0) catch {
      _ => abort("eq")
    }
  }
  let (p, q, a, bv, cones) = pb.build() catch { _ => abort("build") }
  let solver = @clarabel.DefaultSolver::new(
    p,
    q[:],
    a,
    bv[:],
    cones[:],
    @clarabel.DefaultSettings::default(),
  ) catch {
    _ => abort("setup")
  }
  b.bench(fn() {
    solver.solve()
    b.keep(solver.solution.obj_val)
  })
}

///|
test "bench_lasso_qp_n150" (b : @bench.T) {
  let d = 60
  let m_obs = 30
  let n = 2 * d + m_obs
  let pb = @clarabel.ProblemBuilder::new(n) catch { _ => abort("pb") }
  for i in 0..<m_obs {
    pb.add_quad_term(2 * d + i, 2 * d + i, 1.0) catch {
      _ => abort("p")
    }
  }
  for j in 0..<d {
    pb.set_linear_term(d + j, 0.25) catch {
      _ => abort("q")
    }
    pb.add_le_constraint([(j, 1.0), (d + j, -1.0)][:], 0.0) catch {
      _ => abort("le1")
    }
    pb.add_le_constraint([(j, -1.0), (d + j, -1.0)][:], 0.0) catch {
      _ => abort("le2")
    }
  }
  for i in 0..<m_obs {
    let terms : Array[(Int32, Double)] = []
    for s in 0..<6 {
      let j = (i * 7 + s * 11) % d
      let fij = @math.sin(
        0.31 * (i + 1).to_double() + 0.73 * (j + 1).to_double(),
      )
      terms.push((j, fij))
    }
    terms.push((2 * d + i, -1.0))
    let yi = 1.5 * @math.cos(0.41 * i.to_double()) -
      0.8 * @math.sin(0.23 * i.to_double())
    pb.add_eq_constraint(terms[:], yi) catch {
      _ => abort("eq")
    }
  }
  let (p, q, a, bv, cones) = pb.build() catch { _ => abort("build") }
  let solver = @clarabel.DefaultSolver::new(
    p,
    q[:],
    a,
    bv[:],
    cones[:],
    @clarabel.DefaultSettings::default(),
  ) catch {
    _ => abort("setup")
  }
  b.bench(fn() {
    solver.solve()
    b.keep(solver.solution.obj_val)
  })
}

///|
test "bench_huber_qp_n106" (b : @bench.T) {
  let d = 6
  let m_obs = 50
  let n = d + 2 * m_obs
  let pb = @clarabel.ProblemBuilder::new(n) catch { _ => abort("pb") }
  for j in 0..<d {
    pb.add_quad_term(j, j, 0.01) catch {
      _ => abort("pw")
    }
  }
  for i in 0..<m_obs {
    pb.add_quad_term(d + i, d + i, 1.0) catch {
      _ => abort("pu")
    }
    pb.set_linear_term(d + m_obs + i, 1.0) catch {
      _ => abort("qv")
    }
    let yi = 2.0 * @math.sin(0.29 * i.to_double()) +
      (if i % 10 == 0 { 4.0 } else { 0.0 })
    let t1 : Array[(Int32, Double)] = []
    let t2 : Array[(Int32, Double)] = []
    for j in 0..<d {
      let fij = @math.cos(0.19 * ((i + 1) * (j + 1)).to_double())
      t1.push((j, fij))
      t2.push((j, -fij))
    }
    t1.push((d + i, -1.0))
    t1.push((d + m_obs + i, -1.0))
    t2.push((d + i, -1.0))
    t2.push((d + m_obs + i, -1.0))
    pb.add_le_constraint(t1[:], yi) catch {
      _ => abort("le1")
    }
    pb.add_le_constraint(t2[:], -yi) catch {
      _ => abort("le2")
    }
    pb.add_ge_constraint([(d + m_obs + i, 1.0)][:], 0.0) catch {
      _ => abort("ge")
    }
  }
  let (p, q, a, bv, cones) = pb.build() catch { _ => abort("build") }
  let solver = @clarabel.DefaultSolver::new(
    p,
    q[:],
    a,
    bv[:],
    cones[:],
    @clarabel.DefaultSettings::default(),
  ) catch {
    _ => abort("setup")
  }
  b.bench(fn() {
    solver.solve()
    b.keep(solver.solution.obj_val)
  })
}

///|
test "bench_logreg_expcone_25" (b : @bench.T) {
  let m_obs = 25
  let d = 3
  let n = d + 1 + 3 * m_obs
  let pb = @clarabel.ProblemBuilder::new(n) catch { _ => abort("pb") }
  for j in 0..<d {
    pb.add_quad_term(j, j, 0.2) catch {
      _ => abort("p")
    }
  }
  for i in 0..<m_obs {
    let t_idx = d + 1 + i
    let u_idx = d + 1 + m_obs + i
    let v_idx = d + 1 + 2 * m_obs + i
    pb.set_linear_term(t_idx, 1.0 / m_obs.to_double()) catch {
      _ => abort("q")
    }
    let yi = if i % 2 == 0 { 1.0 } else { -1.0 }
    let x0 = yi * (0.8 + 0.3 * @math.sin(0.5 * i.to_double()))
    let x1 = yi * (0.5 + 0.4 * @math.cos(0.7 * i.to_double()))
    let x2 = 0.3 * @math.sin(1.1 * i.to_double())
    pb.add_cone_block(
      [[(t_idx, 1.0)], [], [(u_idx, -1.0)]][:],
      [0.0, 1.0, 0.0][:],
      @clarabel.ExponentialConeT,
    ) catch {
      _ => abort("exp1")
    }
    pb.add_cone_block(
      [
        [(0, yi * x0), (1, yi * x1), (2, yi * x2), (d, yi), (t_idx, 1.0)],
        [],
        [(v_idx, -1.0)],
      ][:],
      [0.0, 1.0, 0.0][:],
      @clarabel.ExponentialConeT,
    ) catch {
      _ => abort("exp2")
    }
    pb.add_le_constraint([(u_idx, 1.0), (v_idx, 1.0)][:], 1.0) catch {
      _ => abort("le")
    }
  }
  let (p, q, a, bv, cones) = pb.build() catch { _ => abort("build") }
  let solver = @clarabel.DefaultSolver::new(
    p,
    q[:],
    a,
    bv[:],
    cones[:],
    @clarabel.DefaultSettings::default(),
  ) catch {
    _ => abort("setup")
  }
  b.bench(fn() {
    solver.solve()
    b.keep(solver.solution.obj_val)
  })
}

///|
test "bench_genpowercone_pnorm_8" (b : @bench.T) {
  let k = 8
  let n = 4 * k
  let pb = @clarabel.ProblemBuilder::new(n) catch { _ => abort("pb") }
  let eq_terms : Array[(Int32, Double)] = []
  for i in 0..<k {
    pb.set_linear_term(4 * i, 1.0 + 0.1 * i.to_double()) catch {
      _ => abort("q0")
    }
    pb.set_linear_term(4 * i + 1, 1.2) catch {
      _ => abort("q1")
    }
    pb.set_linear_term(4 * i + 2, 0.9) catch {
      _ => abort("q2")
    }
    pb.add_cone_block(
      [
        [(4 * i, -1.0)],
        [(4 * i + 1, -1.0)],
        [(4 * i + 2, -1.0)],
        [(4 * i + 3, -1.0)],
      ][:],
      [0.0, 0.0, 0.0, 0.0][:],
      @clarabel.GenPowerConeT([0.4, 0.35, 0.25], 1),
    ) catch {
      _ => abort("gp")
    }
    eq_terms.push((4 * i + 3, (i + 1).to_double()))
  }
  pb.add_eq_constraint(eq_terms[:], 20.0) catch {
    _ => abort("eq")
  }
  let (p, q, a, bv, cones) = pb.build() catch { _ => abort("build") }
  let solver = @clarabel.DefaultSolver::new(
    p,
    q[:],
    a,
    bv[:],
    cones[:],
    @clarabel.DefaultSettings::default(),
  ) catch {
    _ => abort("setup")
  }
  b.bench(fn() {
    solver.solve()
    b.keep(solver.solution.obj_val)
  })
}

///|
test "bench_sdp_mobius_8x8" (b : @bench.T) {
  let n = 8
  let svec_dim = @clarabel.triangular_number(n)
  let edges : Array[(Int32, Int32, Double)] = []
  for i in 0..<8 {
    edges.push((i, (i + 1) % 8, 1.0))
  }
  for i in 0..<4 {
    edges.push((i, i + 4, 1.4))
  }
  let pb = @clarabel.ProblemBuilder::new(svec_dim) catch { _ => abort("pb") }
  for e in edges {
    let (u, v, w) = e
    let (r, c) = if u <= v { (u, v) } else { (v, u) }
    let idx = c * (c + 1) / 2 + r
    pb.add_linear_term(idx, 0.5 * w * @clarabel.FRAC_1_SQRT_2) catch {
      _ => abort("q")
    }
  }
  for i in 0..<n {
    let idx = i * (i + 1) / 2 + i
    pb.add_eq_constraint([(idx, 1.0)][:], 1.0) catch {
      _ => abort("eq")
    }
  }
  let psd_rows = Array::makei(svec_dim, fn(k) { [(k, -1.0)] })
  pb.add_cone_block(
    psd_rows[:],
    Array::make(svec_dim, 0.0)[:],
    @clarabel.PSDTriangleConeT(n),
  ) catch {
    _ => abort("psd")
  }
  let (p, q, a, bv, cones) = pb.build() catch { _ => abort("build") }
  let solver = @clarabel.DefaultSolver::new(
    p,
    q[:],
    a,
    bv[:],
    cones[:],
    @clarabel.DefaultSettings::default(),
  ) catch {
    _ => abort("setup")
  }
  b.bench(fn() {
    solver.solve()
    b.keep(solver.solution.obj_val)
  })
}

///|
test "bench_mpc_parametric_12step" (b : @bench.T) {
  let h = 12
  let n = 2 * (h + 1) + h
  let pb = @clarabel.ProblemBuilder::new(n) catch { _ => abort("pb") }
  for t in 0..<h {
    pb.add_quad_term(2 * t, 2 * t, 10.0) catch {
      _ => abort("p")
    }
    pb.add_quad_term(2 * t + 1, 2 * t + 1, 2.0) catch {
      _ => abort("p")
    }
    pb.add_quad_term(2 * (h + 1) + t, 2 * (h + 1) + t, 0.5) catch {
      _ => abort("p")
    }
  }
  pb.add_quad_term(2 * h, 2 * h, 20.0) catch {
    _ => abort("p")
  }
  pb.add_quad_term(2 * h + 1, 2 * h + 1, 4.0) catch {
    _ => abort("p")
  }
  // Initial state equalities at rows 0 and 1
  pb.add_eq_constraint([(0, 1.0)][:], 1.0) catch {
    _ => abort("e0")
  }
  pb.add_eq_constraint([(1, 1.0)][:], -0.5) catch {
    _ => abort("e1")
  }
  for t in 0..<h {
    let u_idx = 2 * (h + 1) + t
    pb.add_eq_constraint(
      [(2 * (t + 1), 1.0), (2 * t, -1.0), (2 * t + 1, -0.2), (u_idx, -0.02)][:],
      0.0,
    ) catch {
      _ => abort("dyn0")
    }
    pb.add_eq_constraint(
      [(2 * (t + 1) + 1, 1.0), (2 * t + 1, -0.95), (u_idx, -0.2)][:],
      0.0,
    ) catch {
      _ => abort("dyn1")
    }
  }
  for t in 1..<=h {
    pb.add_le_constraint([(2 * t + 1, 1.0)][:], 2.0) catch {
      _ => abort("xb1")
    }
    pb.add_le_constraint([(2 * t + 1, -1.0)][:], 2.0) catch {
      _ => abort("xb2")
    }
  }
  for t in 0..<h {
    let u_idx = 2 * (h + 1) + t
    pb.add_le_constraint([(u_idx, 1.0)][:], 1.5) catch {
      _ => abort("ub1")
    }
    pb.add_le_constraint([(u_idx, -1.0)][:], 1.5) catch {
      _ => abort("ub2")
    }
  }
  let (p, q, a, bv, cones) = pb.build() catch { _ => abort("build") }
  let ps = @clarabel.ParametricSolver::new(p, q[:], a, bv[:], cones[:]) catch {
    _ => abort("ps")
  }
  let init_states = [
    (1.0, -0.5),
    (0.9, -0.3),
    (0.8, -0.1),
    (0.6, 0.1),
    (0.4, 0.2),
    (-0.5, 0.4),
    (-0.8, 0.2),
    (-1.0, -0.2),
    (1.2, -0.6),
    (0.2, -0.8),
  ]
  let updates = init_states.map(fn(st) {
    @clarabel.ParametricUpdate::for_b_partial(st.0, [0, 1], [st.0, st.1])
  })
  b.bench(fn() {
    let rep = ps.solve_batch(updates[:]) catch { _ => abort("batch") }
    b.keep(rep.total_iterations)
  })
}

///|
fn bench_sparse_maxcut_dual(
  n : Int32,
  edges : Array[(Int32, Int32, Double)],
) -> (
  @clarabel.CscMatrix,
  Array[Double],
  @clarabel.CscMatrix,
  Array[Double],
  Array[@clarabel.SupportedConeT],
) {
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
  let cb = @clarabel.CscBuilder::new(svec, n) catch { _ => abort("cb") }
  for i in 0..<n {
    cb.push(i * (i + 1) / 2 + i, i, -1.0) catch {
      _ => abort("push")
    }
  }
  let a = cb.build() catch { _ => abort("build") }
  (p, q, a, b, [@clarabel.PSDTriangleConeT(n)])
}

///|
fn bench_chain_edges(n : Int32, bw : Int32) -> Array[(Int32, Int32, Double)] {
  let edges : Array[(Int32, Int32, Double)] = []
  for i in 0..<n {
    for k in 1..<=bw {
      if i + k < n {
        edges.push(
          (
            i,
            i + k,
            1.0 + 0.3 * @math.sin(0.5 * i.to_double() + 0.7 * k.to_double()),
          ),
        )
      }
    }
  }
  edges
}

///|
test "bench_sdp_dense_chain_n30" (b : @bench.T) {
  let (p, q, a, bv, cones) = bench_sparse_maxcut_dual(
    30,
    bench_chain_edges(30, 2),
  )
  let st = @clarabel.DefaultSettings::default()
  st.chordal_decomposition_enable = false
  let solver = @clarabel.DefaultSolver::new(p, q[:], a, bv[:], cones[:], st) catch {
    _ => abort("setup")
  }
  b.bench(fn() {
    solver.solve()
    b.keep(solver.solution.obj_val)
  })
}

///|
test "bench_sdp_chordal_chain_n30" (b : @bench.T) {
  let (p, q, a, bv, cones) = bench_sparse_maxcut_dual(
    30,
    bench_chain_edges(30, 2),
  )
  let st = @clarabel.DefaultSettings::default()
  st.chordal_decomposition_enable = true
  let solver = @clarabel.DefaultSolver::new(p, q[:], a, bv[:], cones[:], st) catch {
    _ => abort("setup")
  }
  b.bench(fn() {
    solver.solve()
    b.keep(solver.solution.obj_val)
  })
}

///|
test "bench_sdp_chordal_ladder_n60" (b : @bench.T) {
  let length = 30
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
  let (p, q, a, bv, cones) = bench_sparse_maxcut_dual(2 * length, edges)
  let solver = @clarabel.DefaultSolver::new(
    p,
    q[:],
    a,
    bv[:],
    cones[:],
    @clarabel.DefaultSettings::default(),
  ) catch {
    _ => abort("setup")
  }
  b.bench(fn() {
    solver.solve()
    b.keep(solver.solution.obj_val)
  })
}

///|
test "bench_sdp_chordal_chain_n100" (b : @bench.T) {
  let (p, q, a, bv, cones) = bench_sparse_maxcut_dual(
    100,
    bench_chain_edges(100, 2),
  )
  let solver = @clarabel.DefaultSolver::new(
    p,
    q[:],
    a,
    bv[:],
    cones[:],
    @clarabel.DefaultSettings::default(),
  ) catch {
    _ => abort("setup")
  }
  b.bench(fn() {
    solver.solve()
    b.keep(solver.solution.obj_val)
  })
}
