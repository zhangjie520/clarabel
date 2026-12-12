///|
/// Performance benchmarks for Clarabel across LP/QP, Box QP (n=200),
/// Sparse SOCP Portfolio, Exponential Cone, Power Cone, and SDP Max-Cut.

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
