///|
/// 66-Problem Synthetic Stress & Scale Conic Optimization Benchmark Suite
/// (`clarabel.mbt` vs upstream Rust `Clarabel.rs v0.11.1`, up to n=2,000 / m=6,048).
/// For unmodified third-party Netlib / Maros-Meszaros / SDPLIB benchmarks, see
/// `THIRD_PARTY_BENCHMARKS.md` (`python3 scripts/run_third_party_suite.py`).
///
/// Run with:
///   `moon run --target native --release cmd/industrial_bench`

///|
struct BenchProblem {
  p : @clarabel.CscMatrix
  q : Array[Double]
  a : @clarabel.CscMatrix
  b : Array[Double]
  cones : Array[@clarabel.SupportedConeT]
}

///|
fn build_csc(
  m : Int32,
  n : Int32,
  rows : Array[Int32],
  cols : Array[Int32],
  vals : Array[Double],
  triu~ : Bool = false,
) -> @clarabel.CscMatrix {
  let cb = @clarabel.CscBuilder::new(m, n) catch {
    e => abort("CscBuilder::new failed: " + e.to_string())
  }
  for k in 0..<rows.length() {
    cb.push(rows[k], cols[k], vals[k]) catch {
      e => abort("CscBuilder::push failed: " + e.to_string())
    }
  }
  if triu {
    cb.build_triu(drop_zeros=true) catch {
      e => abort("CscBuilder::build_triu failed: " + e.to_string())
    }
  } else {
    cb.build(drop_zeros=true) catch {
      e => abort("CscBuilder::build failed: " + e.to_string())
    }
  }
}

///|
fn zero_p(n : Int32) -> @clarabel.CscMatrix {
  @clarabel.CscMatrix::zeros(n, n)
}

///|
fn diag_p(n : Int32, diag : Array[Double]) -> @clarabel.CscMatrix {
  let rows : Array[Int32] = []
  let cols : Array[Int32] = []
  let vals : Array[Double] = []
  for i in 0..<diag.length() {
    if diag[i] != 0.0 {
      rows.push(i)
      cols.push(i)
      vals.push(diag[i])
    }
  }
  build_csc(n, n, rows, cols, vals, triu=true)
}

// ---------------------------------------------------------------------------
// Family A: Netlib-Style Industrial Sparse LPs (14 problems, up to n=2,000)
// ---------------------------------------------------------------------------

///|
fn make_lp_chain(n : Int32, groups : Int32) -> BenchProblem {
  let gsize = n / groups
  let q = Array::makei(n, fn(i) {
    let di = i.to_double()
    @math.sin(0.17 * di) - 0.35 * @math.cos(0.05 * di)
  })
  let rows : Array[Int32] = []
  let cols : Array[Int32] = []
  let vals : Array[Double] = []
  let b : Array[Double] = []
  let mut r = 0
  for i in 0..<n {
    rows.push(r)
    cols.push(i)
    vals.push(-1.0)
    b.push(0.0)
    r += 1
    rows.push(r)
    cols.push(i)
    vals.push(1.0)
    b.push(2.0)
    r += 1
  }
  for i in 0..<(n - 2) {
    rows.push(r)
    cols.push(i)
    vals.push(1.0)
    rows.push(r)
    cols.push(i + 1)
    vals.push(0.5)
    rows.push(r)
    cols.push(i + 2)
    vals.push(0.25)
    b.push(1.8)
    r += 1
  }
  let r_nn = r
  for g in 0..<groups {
    for k in 0..<gsize {
      rows.push(r)
      cols.push(g * gsize + k)
      vals.push(1.0)
    }
    b.push(15.0)
    r += 1
  }
  let cones : Array[@clarabel.SupportedConeT] = [
    @clarabel.NonnegativeConeT(r_nn),
    @clarabel.ZeroConeT(r - r_nn),
  ]
  { p: zero_p(n), q, a: build_csc(r, n, rows, cols, vals), b, cones, }
}

///|
fn make_lp_transport(nsrc : Int32, ndst : Int32) -> BenchProblem {
  let n = nsrc * ndst
  let q = Array::make(n, 0.0)
  for i in 0..<nsrc {
    for j in 0..<ndst {
      let diff = (i - j).abs().to_double()
      q[i * ndst + j] = 1.0 +
        0.5 * @math.sin(0.37 * i.to_double() + 0.61 * j.to_double()) +
        0.05 * diff
    }
  }
  let rows : Array[Int32] = []
  let cols : Array[Int32] = []
  let vals : Array[Double] = []
  let b : Array[Double] = []
  let mut r = 0
  for idx in 0..<n {
    rows.push(r)
    cols.push(idx)
    vals.push(-1.0)
    b.push(0.0)
    r += 1
  }
  for i in 0..<nsrc {
    for j in 0..<ndst {
      rows.push(r)
      cols.push(i * ndst + j)
      vals.push(1.0)
    }
    b.push(12.0 + (i % 5).to_double())
    r += 1
  }
  let r_nn = r
  for j in 0..<ndst {
    for i in 0..<nsrc {
      rows.push(r)
      cols.push(i * ndst + j)
      vals.push(1.0)
    }
    b.push(10.0)
    r += 1
  }
  let cones : Array[@clarabel.SupportedConeT] = [
    @clarabel.NonnegativeConeT(r_nn),
    @clarabel.ZeroConeT(r - r_nn),
  ]
  { p: zero_p(n), q, a: build_csc(r, n, rows, cols, vals), b, cones, }
}

///|
fn make_lp_multi_period_inv(horizon : Int32) -> BenchProblem {
  let n = 2 * horizon
  let q = Array::make(n, 0.0)
  for t in 0..<horizon {
    q[t] = 2.0 + 0.4 * @math.sin(0.13 * t.to_double())
    q[horizon + t] = 0.25
  }
  let rows : Array[Int32] = []
  let cols : Array[Int32] = []
  let vals : Array[Double] = []
  let b : Array[Double] = []
  let mut r = 0
  for t in 0..<horizon {
    rows.push(r)
    cols.push(t)
    vals.push(-1.0)
    b.push(0.0)
    r += 1
    rows.push(r)
    cols.push(t)
    vals.push(1.0)
    b.push(15.0)
    r += 1
    rows.push(r)
    cols.push(horizon + t)
    vals.push(-1.0)
    b.push(0.0)
    r += 1
    rows.push(r)
    cols.push(horizon + t)
    vals.push(1.0)
    b.push(25.0)
    r += 1
  }
  let r_nn = r
  for t in 0..<horizon {
    let demand = 8.0 + 3.0 * @math.sin(0.21 * t.to_double())
    rows.push(r)
    cols.push(horizon + t)
    vals.push(1.0)
    rows.push(r)
    cols.push(t)
    vals.push(-1.0)
    if t == 0 {
      b.push(5.0 - demand)
    } else {
      rows.push(r)
      cols.push(horizon + t - 1)
      vals.push(-1.0)
      b.push(-demand)
    }
    r += 1
  }
  let cones : Array[@clarabel.SupportedConeT] = [
    @clarabel.NonnegativeConeT(r_nn),
    @clarabel.ZeroConeT(r - r_nn),
  ]
  { p: zero_p(n), q, a: build_csc(r, n, rows, cols, vals), b, cones, }
}

///|
fn make_lp_blending(n : Int32) -> BenchProblem {
  let q = Array::makei(n, fn(i) {
    1.0 + 0.8 * @math.cos(0.19 * i.to_double()) + 0.01 * (i % 13).to_double()
  })
  let rows : Array[Int32] = []
  let cols : Array[Int32] = []
  let vals : Array[Double] = []
  let b : Array[Double] = []
  let mut r = 0
  for i in 0..<n {
    rows.push(r)
    cols.push(i)
    vals.push(-1.0)
    b.push(0.0)
    r += 1
    rows.push(r)
    cols.push(i)
    vals.push(1.0)
    b.push(0.1)
    r += 1
  }
  for k in 0..<15 {
    for i in 0..<n {
      let a_ki = 0.5 +
        0.4 * @math.sin(0.23 * (k + 1).to_double() + 0.11 * i.to_double())
      rows.push(r)
      cols.push(i)
      vals.push(-a_ki)
    }
    b.push(-0.45)
    r += 1
  }
  for k in 0..<14 {
    for i in 0..<n {
      let a_ki = 0.5 +
        0.4 * @math.cos(0.17 * (k + 1).to_double() + 0.09 * i.to_double())
      rows.push(r)
      cols.push(i)
      vals.push(a_ki)
    }
    b.push(0.65)
    r += 1
  }
  let r_nn = r
  for i in 0..<n {
    rows.push(r)
    cols.push(i)
    vals.push(1.0)
  }
  b.push(1.0)
  r += 1
  let cones : Array[@clarabel.SupportedConeT] = [
    @clarabel.NonnegativeConeT(r_nn),
    @clarabel.ZeroConeT(r - r_nn),
  ]
  { p: zero_p(n), q, a: build_csc(r, n, rows, cols, vals), b, cones, }
}

///|
fn make_mps_prodmix() -> BenchProblem {
  let mps =
    #|NAME          PRODMIX
    #|OBJSENSE      MAX
    #|ROWS
    #| N  PROFIT
    #| L  M1
    #| L  M2
    #| G  DEMAND
    #|COLUMNS
    #|    A  PROFIT  40.0  M1  2.0
    #|    A  M2       3.0  DEMAND  1.0
    #|    B  PROFIT  30.0  M1  1.0
    #|    B  M2       2.0  DEMAND  1.0
    #|    C  PROFIT  55.0  M1  3.0
    #|    C  M2       4.0
    #|RHS
    #|    R  M1     100.0  M2  140.0
    #|    R  DEMAND  25.0
    #|BOUNDS
    #| LO BND  A   5.0
    #| UP BND  C  20.0
    #|ENDATA
  let prob = @clarabel.parse_mps(mps) catch {
    e => abort("parse_mps prodmix failed: " + e.to_string())
  }
  { p: prob.p, q: prob.q, a: prob.a, b: prob.b, cones: prob.cones, }
}

// ---------------------------------------------------------------------------
// Family B: Maros-Meszaros-Style Industrial Sparse QPs (15 problems, up to n=1,600)
// ---------------------------------------------------------------------------

///|
fn make_qp_canonical() -> BenchProblem {
  let p = @clarabel.CscMatrix::new(2, 2, [0, 1, 3], [0, 0, 1], [4.0, 1.0, 2.0])
  let q = [1.0, 1.0]
  let a = @clarabel.CscMatrix::new(6, 2, [0, 4, 8], [0, 1, 3, 4, 0, 2, 3, 5], [
    -1.0, -1.0, 1.0, 1.0, -1.0, -1.0, 1.0, 1.0,
  ])
  let b = [-1.0, 0.0, 0.0, 1.0, 0.7, 0.7]
  { p, q, a, b, cones: [@clarabel.NonnegativeConeT(6)], }
}

///|
fn make_qp_box(n : Int32) -> BenchProblem {
  let p = @clarabel.CscMatrix::identity(n)
  let q = Array::make(n, 1.0)
  let rows : Array[Int32] = []
  let cols : Array[Int32] = []
  let vals : Array[Double] = []
  for i in 0..<n {
    rows.push(i)
    cols.push(i)
    vals.push(1.0)
    rows.push(n + i)
    cols.push(i)
    vals.push(-1.0)
  }
  let b = Array::make(2 * n, 1.0)
  {
    p,
    q,
    a: build_csc(2 * n, n, rows, cols, vals),
    b,
    cones: [@clarabel.NonnegativeConeT(2 * n)],
  }
}

///|
fn make_qp_tridiag(n : Int32, groups : Int32) -> BenchProblem {
  let gsize = n / groups
  let pr : Array[Int32] = []
  let pc : Array[Int32] = []
  let pv : Array[Double] = []
  for i in 0..<n {
    pr.push(i)
    pc.push(i)
    pv.push(4.0 + 0.01 * (i % 7).to_double())
    if i + 1 < n {
      pr.push(i)
      pc.push(i + 1)
      pv.push(-1.0)
    }
  }
  let p = build_csc(n, n, pr, pc, pv, triu=true)
  let q = Array::makei(n, fn(i) {
    let di = i.to_double()
    -2.0 * @math.sin(0.11 * di) + 0.5 * @math.cos(0.07 * di)
  })
  let rows : Array[Int32] = []
  let cols : Array[Int32] = []
  let vals : Array[Double] = []
  let b : Array[Double] = []
  let mut r = 0
  for i in 0..<n {
    rows.push(r)
    cols.push(i)
    vals.push(-1.0)
    b.push(1.0)
    r += 1
    rows.push(r)
    cols.push(i)
    vals.push(1.0)
    b.push(1.0)
    r += 1
  }
  let r_nn = r
  for g in 0..<groups {
    for k in 0..<gsize {
      rows.push(r)
      cols.push(g * gsize + k)
      vals.push(1.0)
    }
    b.push(5.0)
    r += 1
  }
  let cones : Array[@clarabel.SupportedConeT] = [
    @clarabel.NonnegativeConeT(r_nn),
    @clarabel.ZeroConeT(r - r_nn),
  ]
  { p, q, a: build_csc(r, n, rows, cols, vals), b, cones, }
}

///|
fn make_qp_laplacian2d(gx : Int32) -> BenchProblem {
  let n = gx * gx
  let pr : Array[Int32] = []
  let pc : Array[Int32] = []
  let pv : Array[Double] = []
  let q = Array::make(n, 0.0)
  let rows : Array[Int32] = []
  let cols : Array[Int32] = []
  let vals : Array[Double] = []
  let b : Array[Double] = []
  let mut r = 0
  let denom = (gx + 1).to_double()
  for iy in 0..<gx {
    for ix in 0..<gx {
      let u = iy * gx + ix
      pr.push(u)
      pc.push(u)
      pv.push(4.1)
      if ix + 1 < gx {
        pr.push(u)
        pc.push(u + 1)
        pv.push(-1.0)
      }
      if iy + 1 < gx {
        pr.push(u)
        pc.push(u + gx)
        pv.push(-1.0)
      }
      q[u] = -1.5 *
        @math.sin(@math.PI * (ix + 1).to_double() / denom) *
        @math.sin(@math.PI * (iy + 1).to_double() / denom)
      let lb = -0.2 +
        0.3 * @math.cos(0.2 * ix.to_double() + 0.3 * iy.to_double())
      rows.push(r)
      cols.push(u)
      vals.push(-1.0)
      b.push(-lb)
      r += 1
      rows.push(r)
      cols.push(u)
      vals.push(1.0)
      b.push(1.0)
      r += 1
    }
  }
  let p = build_csc(n, n, pr, pc, pv, triu=true)
  {
    p,
    q,
    a: build_csc(r, n, rows, cols, vals),
    b,
    cones: [@clarabel.NonnegativeConeT(r)],
  }
}

///|
fn make_qp_lasso(d : Int32, m_obs : Int32) -> BenchProblem {
  let n = 2 * d + m_obs
  let pdiag = Array::make(n, 0.0)
  for i in (2 * d)..<n {
    pdiag[i] = 1.0
  }
  let p = diag_p(n, pdiag)
  let q = Array::make(n, 0.0)
  for j in d..<(2 * d) {
    q[j] = 0.25
  }
  let rows : Array[Int32] = []
  let cols : Array[Int32] = []
  let vals : Array[Double] = []
  let b : Array[Double] = []
  let mut row = 0
  for j in 0..<d {
    rows.push(row)
    cols.push(j)
    vals.push(1.0)
    rows.push(row)
    cols.push(d + j)
    vals.push(-1.0)
    b.push(0.0)
    row += 1
    rows.push(row)
    cols.push(j)
    vals.push(-1.0)
    rows.push(row)
    cols.push(d + j)
    vals.push(-1.0)
    b.push(0.0)
    row += 1
  }
  let r_nn = row
  for i in 0..<m_obs {
    for s in 0..<6 {
      let j = (i * 7 + s * 11) % d
      let fij = @math.sin(
        0.31 * (i + 1).to_double() + 0.73 * (j + 1).to_double(),
      )
      rows.push(row)
      cols.push(j)
      vals.push(fij)
    }
    rows.push(row)
    cols.push(2 * d + i)
    vals.push(-1.0)
    b.push(
      1.5 * @math.cos(0.41 * i.to_double()) -
      0.8 * @math.sin(0.23 * i.to_double()),
    )
    row += 1
  }
  let cones : Array[@clarabel.SupportedConeT] = [
    @clarabel.NonnegativeConeT(r_nn),
    @clarabel.ZeroConeT(row - r_nn),
  ]
  { p, q, a: build_csc(row, n, rows, cols, vals), b, cones, }
}

///|
fn make_qp_huber(d : Int32, m_obs : Int32) -> BenchProblem {
  let n = d + 2 * m_obs
  let pdiag = Array::make(n, 0.0)
  for j in 0..<d {
    pdiag[j] = 0.01
  }
  for i in 0..<m_obs {
    pdiag[d + i] = 1.0
  }
  let p = diag_p(n, pdiag)
  let q = Array::make(n, 0.0)
  for i in 0..<m_obs {
    q[d + m_obs + i] = 1.0
  }
  let rows : Array[Int32] = []
  let cols : Array[Int32] = []
  let vals : Array[Double] = []
  let b : Array[Double] = []
  let mut row = 0
  for i in 0..<m_obs {
    let outlier = if i % 10 == 0 { 4.0 } else { 0.0 }
    let yi = 2.0 * @math.sin(0.29 * i.to_double()) + outlier
    for j in 0..<d {
      let fij = @math.cos(0.19 * (i + 1).to_double() * (j + 1).to_double())
      rows.push(row)
      cols.push(j)
      vals.push(fij)
    }
    rows.push(row)
    cols.push(d + i)
    vals.push(-1.0)
    rows.push(row)
    cols.push(d + m_obs + i)
    vals.push(-1.0)
    b.push(yi)
    row += 1
    for j in 0..<d {
      let fij = @math.cos(0.19 * (i + 1).to_double() * (j + 1).to_double())
      rows.push(row)
      cols.push(j)
      vals.push(-fij)
    }
    rows.push(row)
    cols.push(d + i)
    vals.push(-1.0)
    rows.push(row)
    cols.push(d + m_obs + i)
    vals.push(-1.0)
    b.push(-yi)
    row += 1
    rows.push(row)
    cols.push(d + m_obs + i)
    vals.push(-1.0)
    b.push(0.0)
    row += 1
  }
  {
    p,
    q,
    a: build_csc(row, n, rows, cols, vals),
    b,
    cones: [@clarabel.NonnegativeConeT(row)],
  }
}

///|
fn make_qp_svm(d : Int32, m_obs : Int32) -> BenchProblem {
  let n = d + 1 + m_obs
  let pdiag = Array::make(n, 0.0)
  for j in 0..<d {
    pdiag[j] = 1.0
  }
  let p = diag_p(n, pdiag)
  let q = Array::make(n, 0.0)
  for i in (d + 1)..<n {
    q[i] = 2.0
  }
  let rows : Array[Int32] = []
  let cols : Array[Int32] = []
  let vals : Array[Double] = []
  let b : Array[Double] = []
  let mut row = 0
  for i in 0..<m_obs {
    let yi = if i % 2 == 0 { 1.0 } else { -1.0 }
    for j in 0..<d {
      let base = if j < 2 { 0.6 } else { 0.0 }
      let xij = yi * base +
        0.5 * @math.sin(0.37 * (i + 1).to_double() + 0.53 * (j + 1).to_double())
      rows.push(row)
      cols.push(j)
      vals.push(-yi * xij)
    }
    rows.push(row)
    cols.push(d)
    vals.push(-yi)
    rows.push(row)
    cols.push(d + 1 + i)
    vals.push(-1.0)
    b.push(-1.0)
    row += 1
    rows.push(row)
    cols.push(d + 1 + i)
    vals.push(-1.0)
    b.push(0.0)
    row += 1
  }
  {
    p,
    q,
    a: build_csc(row, n, rows, cols, vals),
    b,
    cones: [@clarabel.NonnegativeConeT(row)],
  }
}

///|
fn make_qps_quadobj() -> BenchProblem {
  let qps =
    #|NAME CLARABEL_QP_QUADOBJ
    #|ROWS
    #| N  OBJ
    #| E  SUM1
    #|COLUMNS
    #|    X1  OBJ   1.0   SUM1  1.0
    #|    X2  OBJ   1.0   SUM1  1.0
    #|RHS
    #|    B   SUM1  1.0
    #|BOUNDS
    #| UP BND X1    0.7
    #| UP BND X2    0.7
    #|QUADOBJ
    #|    X1  X1    4.0
    #|    X2  X1    1.0
    #|    X2  X2    2.0
    #|ENDATA
  let prob = @clarabel.parse_mps(qps) catch {
    e => abort("parse_mps qps failed: " + e.to_string())
  }
  { p: prob.p, q: prob.q, a: prob.a, b: prob.b, cones: prob.cones, }
}

// ---------------------------------------------------------------------------
// Family C: Industrial SOCPs & Receding-Horizon Control (11 problems)
// ---------------------------------------------------------------------------

///|
fn make_socp_10d() -> BenchProblem {
  let k = 10
  let p = diag_p(k, Array::make(k, 0.05))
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
  let m = 2 + 2 * k
  let b = Array::make(m, 0.0)
  b[0] = 1.0
  b[1 + k] = 0.25
  let cones : Array[@clarabel.SupportedConeT] = [
    @clarabel.ZeroConeT(1),
    @clarabel.NonnegativeConeT(k),
    @clarabel.SecondOrderConeT(k + 1),
  ]
  { p, q, a: build_csc(m, k, rows, cols, vals), b, cones, }
}

///|
fn make_socp_multi_group(groups : Int32) -> BenchProblem {
  let gsize = 12
  let nw = groups * gsize
  let n = nw + groups
  let q = Array::make(n, 0.0)
  let rows : Array[Int32] = []
  let cols : Array[Int32] = []
  let vals : Array[Double] = []
  let b : Array[Double] = []
  let cones : Array[@clarabel.SupportedConeT] = []
  let mut r = 0
  for g in 0..<groups {
    let t_idx = nw + g
    q[t_idx] = 0.4 + 0.05 * (g % 5).to_double()
    let r_nn = r
    for k in 0..<gsize {
      let v = g * gsize + k
      q[v] = -(0.05 + 0.01 * k.to_double())
      rows.push(r)
      cols.push(v)
      vals.push(-1.0)
      b.push(0.0)
      r += 1
      rows.push(r)
      cols.push(v)
      vals.push(1.0)
      b.push(0.1)
      r += 1
    }
    for k in 0..<gsize {
      rows.push(r)
      cols.push(g * gsize + k)
      vals.push(-1.0)
    }
    b.push(-0.5 / groups.to_double())
    r += 1
    cones.push(@clarabel.NonnegativeConeT(r - r_nn))
    rows.push(r)
    cols.push(t_idx)
    vals.push(-1.0)
    b.push(0.0)
    r += 1
    for k in 0..<gsize {
      let v = g * gsize + k
      let vol = 0.1 + 0.02 * k.to_double()
      rows.push(r)
      cols.push(v)
      vals.push(-vol)
      if k + 1 < gsize {
        rows.push(r)
        cols.push(v + 1)
        vals.push(-0.03)
      }
      b.push(0.0)
      r += 1
    }
    cones.push(@clarabel.SecondOrderConeT(gsize + 1))
  }
  for i in 0..<nw {
    rows.push(r)
    cols.push(i)
    vals.push(1.0)
  }
  b.push(1.0)
  r += 1
  cones.push(@clarabel.ZeroConeT(1))
  { p: zero_p(n), q, a: build_csc(r, n, rows, cols, vals), b, cones, }
}

///|
fn make_socp_robust_lp(n_blocks : Int32) -> BenchProblem {
  let bsize = 6
  let nx = n_blocks * bsize
  let n = nx + n_blocks
  let q = Array::make(n, 0.0)
  for i in 0..<nx {
    q[i] = -1.0 - 0.3 * @math.sin(0.23 * i.to_double())
  }
  let rows : Array[Int32] = []
  let cols : Array[Int32] = []
  let vals : Array[Double] = []
  let b : Array[Double] = []
  let cones : Array[@clarabel.SupportedConeT] = []
  let mut r = 0
  for k in 0..<n_blocks {
    let t_idx = nx + k
    let r_nn = r
    for j in 0..<bsize {
      let v = k * bsize + j
      rows.push(r)
      cols.push(v)
      vals.push(-1.0)
      b.push(0.0)
      r += 1
      rows.push(r)
      cols.push(v)
      vals.push(1.0)
      b.push(2.0)
      r += 1
    }
    for j in 0..<bsize {
      let v = k * bsize + j
      rows.push(r)
      cols.push(v)
      vals.push(0.8 + 0.1 * j.to_double())
    }
    rows.push(r)
    cols.push(t_idx)
    vals.push(0.15)
    b.push(3.5)
    r += 1
    cones.push(@clarabel.NonnegativeConeT(r - r_nn))
    rows.push(r)
    cols.push(t_idx)
    vals.push(-1.0)
    b.push(0.0)
    r += 1
    for j in 0..<bsize {
      let v = k * bsize + j
      rows.push(r)
      cols.push(v)
      vals.push(-(0.5 + 0.1 * j.to_double()))
      b.push(0.0)
      r += 1
    }
    cones.push(@clarabel.SecondOrderConeT(bsize + 1))
  }
  { p: zero_p(n), q, a: build_csc(r, n, rows, cols, vals), b, cones, }
}

///|
fn make_socp_meb(n_pts : Int32, dim : Int32) -> BenchProblem {
  let n = 1 + dim
  let q = Array::make(n, 0.0)
  q[0] = 1.0
  let rows : Array[Int32] = []
  let cols : Array[Int32] = []
  let vals : Array[Double] = []
  let b : Array[Double] = []
  let cones : Array[@clarabel.SupportedConeT] = []
  let mut r = 0
  for i in 0..<n_pts {
    rows.push(r)
    cols.push(0)
    vals.push(-1.0)
    b.push(0.0)
    r += 1
    for j in 0..<dim {
      let pij = 2.0 *
        @math.sin(0.41 * (i + 1).to_double() + 0.67 * (j + 1).to_double())
      rows.push(r)
      cols.push(1 + j)
      vals.push(-1.0)
      b.push(-pij)
      r += 1
    }
    cones.push(@clarabel.SecondOrderConeT(1 + dim))
  }
  { p: zero_p(n), q, a: build_csc(r, n, rows, cols, vals), b, cones, }
}

///|
fn make_socp_basis_pursuit(d : Int32, m_obs : Int32) -> BenchProblem {
  let n = 2 * d + m_obs
  let q = Array::make(n, 0.0)
  for j in d..<(2 * d) {
    q[j] = 1.0
  }
  let rows : Array[Int32] = []
  let cols : Array[Int32] = []
  let vals : Array[Double] = []
  let b : Array[Double] = []
  let cones : Array[@clarabel.SupportedConeT] = []
  let mut row = 0
  for j in 0..<d {
    rows.push(row)
    cols.push(j)
    vals.push(1.0)
    rows.push(row)
    cols.push(d + j)
    vals.push(-1.0)
    b.push(0.0)
    row += 1
    rows.push(row)
    cols.push(j)
    vals.push(-1.0)
    rows.push(row)
    cols.push(d + j)
    vals.push(-1.0)
    b.push(0.0)
    row += 1
  }
  cones.push(@clarabel.NonnegativeConeT(row))
  let r0 = row
  for i in 0..<m_obs {
    for s in 0..<6 {
      let j = (i * 7 + s * 13) % d
      rows.push(row)
      cols.push(j)
      vals.push(
        @math.sin(0.29 * (i + 1).to_double() + 0.59 * (j + 1).to_double()),
      )
    }
    rows.push(row)
    cols.push(2 * d + i)
    vals.push(-1.0)
    b.push(1.2 * @math.cos(0.33 * i.to_double()))
    row += 1
  }
  cones.push(@clarabel.ZeroConeT(row - r0))
  b.push(0.5)
  row += 1
  for i in 0..<m_obs {
    rows.push(row)
    cols.push(2 * d + i)
    vals.push(-1.0)
    b.push(0.0)
    row += 1
  }
  cones.push(@clarabel.SecondOrderConeT(m_obs + 1))
  { p: zero_p(n), q, a: build_csc(row, n, rows, cols, vals), b, cones, }
}

///|
fn make_mpc_lqr(horizon : Int32) -> BenchProblem {
  let n = 2 * (horizon + 1) + horizon
  let pdiag = Array::make(n, 0.0)
  for t in 0..<horizon {
    pdiag[2 * t] = 10.0
    pdiag[2 * t + 1] = 2.0
  }
  pdiag[2 * horizon] = 20.0
  pdiag[2 * horizon + 1] = 4.0
  for t in 0..<horizon {
    pdiag[2 * (horizon + 1) + t] = 0.5
  }
  let p = diag_p(n, pdiag)
  let q = Array::make(n, 0.0)
  let rows : Array[Int32] = []
  let cols : Array[Int32] = []
  let vals : Array[Double] = []
  let b : Array[Double] = []
  let mut row = 0
  rows.push(row)
  cols.push(0)
  vals.push(1.0)
  b.push(1.0)
  row += 1
  rows.push(row)
  cols.push(1)
  vals.push(1.0)
  b.push(-0.5)
  row += 1
  for t in 0..<horizon {
    let u_idx = 2 * (horizon + 1) + t
    rows.push(row)
    cols.push(2 * (t + 1))
    vals.push(1.0)
    rows.push(row)
    cols.push(2 * t)
    vals.push(-1.0)
    rows.push(row)
    cols.push(2 * t + 1)
    vals.push(-0.2)
    rows.push(row)
    cols.push(u_idx)
    vals.push(-0.02)
    b.push(0.0)
    row += 1
    rows.push(row)
    cols.push(2 * (t + 1) + 1)
    vals.push(1.0)
    rows.push(row)
    cols.push(2 * t + 1)
    vals.push(-0.95)
    rows.push(row)
    cols.push(u_idx)
    vals.push(-0.2)
    b.push(0.0)
    row += 1
  }
  let n_eq = row
  for t in 1..<=horizon {
    rows.push(row)
    cols.push(2 * t + 1)
    vals.push(1.0)
    b.push(2.0)
    row += 1
    rows.push(row)
    cols.push(2 * t + 1)
    vals.push(-1.0)
    b.push(2.0)
    row += 1
  }
  for t in 0..<horizon {
    let u_idx = 2 * (horizon + 1) + t
    rows.push(row)
    cols.push(u_idx)
    vals.push(1.0)
    b.push(1.5)
    row += 1
    rows.push(row)
    cols.push(u_idx)
    vals.push(-1.0)
    b.push(1.5)
    row += 1
  }
  let cones : Array[@clarabel.SupportedConeT] = [
    @clarabel.ZeroConeT(n_eq),
    @clarabel.NonnegativeConeT(row - n_eq),
  ]
  { p, q, a: build_csc(row, n, rows, cols, vals), b, cones, }
}

// ---------------------------------------------------------------------------
// Family D: Nonsymmetric Cones — Exp, Power & GenPower (10 problems)
// ---------------------------------------------------------------------------

///|
fn make_exp_maxent(m : Int32) -> BenchProblem {
  let nv = 2 * m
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
  let b = Array::make(3 * m + 2, 0.0)
  for i in 0..<m {
    b[3 * i + 2] = 1.0
  }
  b[3 * m] = 1.0
  b[3 * m + 1] = 0.65 * (m - 1).to_double()
  let cones : Array[@clarabel.SupportedConeT] = []
  for _ in 0..<m {
    cones.push(@clarabel.ExponentialConeT)
  }
  cones.push(@clarabel.ZeroConeT(2))
  { p: zero_p(nv), q, a: build_csc(3 * m + 2, nv, rows, cols, vals), b, cones, }
}

///|
fn make_exp_logreg(m_obs : Int32) -> BenchProblem {
  let d = 3
  let n = d + 1 + 3 * m_obs
  let pdiag = Array::make(n, 0.0)
  for j in 0..<d {
    pdiag[j] = 0.2
  }
  let p = diag_p(n, pdiag)
  let q = Array::make(n, 0.0)
  let inv_m = 1.0 / m_obs.to_double()
  for i in 0..<m_obs {
    q[d + 1 + i] = inv_m
  }
  let rows : Array[Int32] = []
  let cols : Array[Int32] = []
  let vals : Array[Double] = []
  let b : Array[Double] = []
  let cones : Array[@clarabel.SupportedConeT] = []
  let mut row = 0
  for i in 0..<m_obs {
    let t_idx = d + 1 + i
    let u_idx = d + 1 + m_obs + i
    let v_idx = d + 1 + 2 * m_obs + i
    let di = i.to_double()
    let yi = if i % 2 == 0 { 1.0 } else { -1.0 }
    let x0 = yi * (0.8 + 0.3 * @math.sin(0.5 * di))
    let x1 = yi * (0.5 + 0.4 * @math.cos(0.7 * di))
    let x2 = 0.3 * @math.sin(1.1 * di)
    rows.push(row)
    cols.push(t_idx)
    vals.push(1.0)
    b.push(0.0)
    row += 1
    b.push(1.0)
    row += 1
    rows.push(row)
    cols.push(u_idx)
    vals.push(-1.0)
    b.push(0.0)
    row += 1
    cones.push(@clarabel.ExponentialConeT)
    rows.push(row)
    cols.push(0)
    vals.push(yi * x0)
    rows.push(row)
    cols.push(1)
    vals.push(yi * x1)
    rows.push(row)
    cols.push(2)
    vals.push(yi * x2)
    rows.push(row)
    cols.push(d)
    vals.push(yi)
    rows.push(row)
    cols.push(t_idx)
    vals.push(1.0)
    b.push(0.0)
    row += 1
    b.push(1.0)
    row += 1
    rows.push(row)
    cols.push(v_idx)
    vals.push(-1.0)
    b.push(0.0)
    row += 1
    cones.push(@clarabel.ExponentialConeT)
    rows.push(row)
    cols.push(u_idx)
    vals.push(1.0)
    rows.push(row)
    cols.push(v_idx)
    vals.push(1.0)
    b.push(1.0)
    row += 1
    cones.push(@clarabel.NonnegativeConeT(1))
  }
  { p, q, a: build_csc(row, n, rows, cols, vals), b, cones, }
}

///|
fn make_pow_pnorm(k : Int32) -> BenchProblem {
  let n = 2 * k
  let q = Array::makei(n, fn(i) { if i < k { 0.0 } else { 1.0 } })
  let rows : Array[Int32] = []
  let cols : Array[Int32] = []
  let vals : Array[Double] = []
  let b : Array[Double] = []
  let cones : Array[@clarabel.SupportedConeT] = []
  let mut r = 0
  for i in 0..<k {
    rows.push(r)
    cols.push(k + i)
    vals.push(-1.0)
    b.push(0.0)
    r += 1
    b.push(1.0)
    r += 1
    rows.push(r)
    cols.push(i)
    vals.push(-1.0)
    b.push(0.0)
    r += 1
    cones.push(@clarabel.PowerConeT(0.6))
  }
  for i in 0..<k {
    rows.push(r)
    cols.push(i)
    vals.push((i + 1).to_double())
  }
  b.push(2.5 * k.to_double())
  r += 1
  cones.push(@clarabel.ZeroConeT(1))
  { p: zero_p(n), q, a: build_csc(r, n, rows, cols, vals), b, cones, }
}

///|
fn make_genpow_4d(k : Int32) -> BenchProblem {
  let n = 4 * k
  let q = Array::make(n, 0.0)
  for i in 0..<k {
    q[4 * i] = 1.0 + 0.1 * i.to_double()
    q[4 * i + 1] = 1.2
    q[4 * i + 2] = 0.9
  }
  let rows : Array[Int32] = []
  let cols : Array[Int32] = []
  let vals : Array[Double] = []
  let b : Array[Double] = []
  let cones : Array[@clarabel.SupportedConeT] = []
  let mut row = 0
  for i in 0..<k {
    for j in 0..<4 {
      rows.push(row)
      cols.push(4 * i + j)
      vals.push(-1.0)
      b.push(0.0)
      row += 1
    }
    cones.push(@clarabel.GenPowerConeT([0.4, 0.35, 0.25], 1))
  }
  for i in 0..<k {
    rows.push(row)
    cols.push(4 * i + 3)
    vals.push((i + 1).to_double())
  }
  b.push(20.0)
  row += 1
  cones.push(@clarabel.ZeroConeT(1))
  { p: zero_p(n), q, a: build_csc(row, n, rows, cols, vals), b, cones, }
}

///|
fn make_genpow_6d_dim2_3(k : Int32) -> BenchProblem {
  let n = 6 * k
  let q = Array::make(n, 0.0)
  let rows : Array[Int32] = []
  let cols : Array[Int32] = []
  let vals : Array[Double] = []
  let b : Array[Double] = []
  let cones : Array[@clarabel.SupportedConeT] = []
  let mut row = 0
  for i in 0..<k {
    q[6 * i] = 1.2 + 0.1 * i.to_double()
    q[6 * i + 1] = 1.5
    q[6 * i + 2] = 1.0
    for j in 0..<6 {
      rows.push(row)
      cols.push(6 * i + j)
      vals.push(-1.0)
      b.push(0.0)
      row += 1
    }
    cones.push(@clarabel.GenPowerConeT([0.3, 0.3, 0.4], 3))
  }
  for i in 0..<k {
    rows.push(row)
    cols.push(6 * i + 3)
    vals.push(1.0)
    rows.push(row)
    cols.push(6 * i + 4)
    vals.push(1.0)
    rows.push(row)
    cols.push(6 * i + 5)
    vals.push(0.5)
  }
  b.push(12.0)
  row += 1
  for i in 0..<k {
    rows.push(row)
    cols.push(6 * i + 3)
    vals.push(0.5)
    rows.push(row)
    cols.push(6 * i + 5)
    vals.push(-1.0)
  }
  b.push(3.0)
  row += 1
  cones.push(@clarabel.ZeroConeT(2))
  { p: zero_p(n), q, a: build_csc(row, n, rows, cols, vals), b, cones, }
}

// ---------------------------------------------------------------------------
// Family E: SDPLIB-Style Semidefinite Programs (8 problems, up to 20x20 PSD)
// ---------------------------------------------------------------------------

///|
fn make_sdp_maxcut(
  n : Int32,
  edges : Array[(Int32, Int32, Double)],
) -> BenchProblem {
  let svec = n * (n + 1) / 2
  let q = Array::make(svec, 0.0)
  let inv_s2 = @clarabel.FRAC_1_SQRT_2
  for e in edges {
    let (u, v, w) = e
    let (rr, cc) = if u <= v { (u, v) } else { (v, u) }
    q[cc * (cc + 1) / 2 + rr] += 0.5 * w * inv_s2
  }
  let rows : Array[Int32] = []
  let cols : Array[Int32] = []
  let vals : Array[Double] = []
  let b : Array[Double] = []
  for i in 0..<n {
    rows.push(i)
    cols.push(i * (i + 1) / 2 + i)
    vals.push(1.0)
    b.push(1.0)
  }
  for k in 0..<svec {
    rows.push(n + k)
    cols.push(k)
    vals.push(-1.0)
    b.push(0.0)
  }
  let cones : Array[@clarabel.SupportedConeT] = [
    @clarabel.ZeroConeT(n),
    @clarabel.PSDTriangleConeT(n),
  ]
  {
    p: zero_p(svec),
    q,
    a: build_csc(n + svec, svec, rows, cols, vals),
    b,
    cones,
  }
}

///|
fn make_sdpa_c5() -> BenchProblem {
  let sdpa_c5 =
    #|" C5 Max-Cut SDP (Goemans-Williamson upper bound = 4.522542486)
    #|5 = mDIM
    #|1 = nBLOCK
    #|5 = bLOCKsTRUCT
    #|1.0 1.0 1.0 1.0 1.0
    #|0 1 1 1 0.5
    #|0 1 2 2 0.5
    #|0 1 3 3 0.5
    #|0 1 4 4 0.5
    #|0 1 5 5 0.5
    #|0 1 1 2 -0.25
    #|0 1 2 3 -0.25
    #|0 1 3 4 -0.25
    #|0 1 4 5 -0.25
    #|0 1 1 5 -0.25
    #|1 1 1 1 1.0
    #|2 1 2 2 1.0
    #|3 1 3 3 1.0
    #|4 1 4 4 1.0
    #|5 1 5 5 1.0
  let prob = @clarabel.parse_sdpa(sdpa_c5) catch {
    e => abort("parse_sdpa c5 failed: " + e.to_string())
  }
  { p: prob.p, q: prob.q, a: prob.a, b: prob.b, cones: prob.cones, }
}

// ---------------------------------------------------------------------------
// Family F: Pathological, Ill-Conditioned & Farkas Boundaries (6 problems)
// ---------------------------------------------------------------------------

///|
fn make_illcond_qp(n : Int32, log10_kappa : Double) -> BenchProblem {
  let pdiag = Array::makei(n, fn(i) {
    @math.pow(10.0, log10_kappa * i.to_double() / (n - 1).to_double())
  })
  let p = diag_p(n, pdiag)
  let q = Array::makei(n, fn(i) { -(i + 1).to_double() })
  let rows : Array[Int32] = []
  let cols : Array[Int32] = []
  let vals : Array[Double] = []
  let b : Array[Double] = []
  let mut r = 0
  for i in 0..<n {
    rows.push(r)
    cols.push(i)
    vals.push(-1.0)
    b.push(0.0)
    r += 1
    rows.push(r)
    cols.push(i)
    vals.push(1.0)
    b.push(1.0)
    r += 1
  }
  let r_nn = r
  for i in 0..<n {
    rows.push(r)
    cols.push(i)
    vals.push(1.0)
  }
  b.push(1.0)
  r += 1
  let cones : Array[@clarabel.SupportedConeT] = [
    @clarabel.NonnegativeConeT(r_nn),
    @clarabel.ZeroConeT(1),
  ]
  { p, q, a: build_csc(r, n, rows, cols, vals), b, cones, }
}

///|
fn make_stress_rank_def_7cone() -> BenchProblem {
  let n = 14
  let p = diag_p(n, Array::make(n, 0.1))
  let q = Array::makei(n, fn(i) { if i % 2 == 0 { -0.5 } else { 0.3 } })
  let rows : Array[Int32] = []
  let cols : Array[Int32] = []
  let vals : Array[Double] = []
  let b : Array[Double] = []
  let cones : Array[@clarabel.SupportedConeT] = []
  let mut r = 0
  rows.push(r)
  cols.push(0)
  vals.push(1.0)
  rows.push(r)
  cols.push(1)
  vals.push(1.0)
  b.push(2.0)
  r += 1
  rows.push(r)
  cols.push(0)
  vals.push(2.0)
  rows.push(r)
  cols.push(1)
  vals.push(2.0)
  b.push(4.0)
  r += 1
  cones.push(@clarabel.ZeroConeT(2))
  let r0 = r
  for i in 0..<4 {
    rows.push(r)
    cols.push(i)
    vals.push(-1.0)
    b.push(0.0)
    r += 1
    rows.push(r)
    cols.push(i)
    vals.push(1.0)
    b.push(5.0)
    r += 1
  }
  cones.push(@clarabel.NonnegativeConeT(r - r0))
  // SOC(3)
  rows.push(r)
  cols.push(4)
  vals.push(-1.0)
  b.push(1.0)
  r += 1
  rows.push(r)
  cols.push(2)
  vals.push(-1.0)
  b.push(0.0)
  r += 1
  rows.push(r)
  cols.push(3)
  vals.push(-1.0)
  b.push(0.0)
  r += 1
  cones.push(@clarabel.SecondOrderConeT(3))
  // ExpCone
  rows.push(r)
  cols.push(5)
  vals.push(-1.0)
  b.push(0.0)
  r += 1
  rows.push(r)
  cols.push(6)
  vals.push(-1.0)
  b.push(0.5)
  r += 1
  rows.push(r)
  cols.push(7)
  vals.push(-1.0)
  b.push(2.0)
  r += 1
  cones.push(@clarabel.ExponentialConeT)
  // PowerCone(0.4)
  rows.push(r)
  cols.push(8)
  vals.push(-1.0)
  b.push(1.0)
  r += 1
  rows.push(r)
  cols.push(9)
  vals.push(-1.0)
  b.push(1.0)
  r += 1
  rows.push(r)
  cols.push(10)
  vals.push(-1.0)
  b.push(0.0)
  r += 1
  cones.push(@clarabel.PowerConeT(0.4))
  // GenPowerCone([0.5, 0.5], 1)
  rows.push(r)
  cols.push(8)
  vals.push(-1.0)
  b.push(2.0)
  r += 1
  rows.push(r)
  cols.push(9)
  vals.push(-1.0)
  b.push(2.0)
  r += 1
  rows.push(r)
  cols.push(11)
  vals.push(-1.0)
  b.push(0.0)
  r += 1
  cones.push(@clarabel.GenPowerConeT([0.5, 0.5], 1))
  // PSD(2)
  rows.push(r)
  cols.push(12)
  vals.push(-1.0)
  b.push(2.0)
  r += 1
  rows.push(r)
  cols.push(13)
  vals.push(-@clarabel.SQRT_2)
  b.push(0.0)
  r += 1
  rows.push(r)
  cols.push(12)
  vals.push(-1.0)
  b.push(2.0)
  r += 1
  cones.push(@clarabel.PSDTriangleConeT(2))
  let r1 = r
  for i in 4..<14 {
    rows.push(r)
    cols.push(i)
    vals.push(-1.0)
    b.push(2.0)
    r += 1
    rows.push(r)
    cols.push(i)
    vals.push(1.0)
    b.push(3.0)
    r += 1
  }
  cones.push(@clarabel.NonnegativeConeT(r - r1))
  { p, q, a: build_csc(r, n, rows, cols, vals), b, cones, }
}

///|
fn make_stress_near_infeas() -> BenchProblem {
  let a = build_csc(2, 2, [0, 0, 1, 1], [0, 1, 0, 1], [-1.0, -1.0, 1.0, 1.0])
  {
    p: zero_p(2),
    q: [1.0, 1.0],
    a,
    b: [-1.0, 1.0 - 1.0e-5],
    cones: [@clarabel.NonnegativeConeT(2)],
  }
}

///|
fn make_stress_infeas_genpow() -> BenchProblem {
  let a = build_csc(6, 4, [0, 1, 2, 3, 4, 4, 5], [0, 1, 2, 3, 0, 1, 2], [
    -1.0, -1.0, -1.0, -1.0, 1.0, 1.0, 1.0,
  ])
  {
    p: zero_p(4),
    q: [1.0, 1.0, 0.0, 0.0],
    a,
    b: [0.0, 0.0, 0.0, 0.0, 2.0, 3.0],
    cones: [
      @clarabel.GenPowerConeT([0.5, 0.5], 2),
      @clarabel.NonnegativeConeT(1),
      @clarabel.ZeroConeT(1),
    ],
  }
}

///|
fn make_stress_dual_infeas_lp() -> BenchProblem {
  // Unbounded LP: min -x1 - x2 s.t. x1 - x2 <= 1, x1 >= 0, x2 >= 0 -> DualInfeasible
  let a = build_csc(3, 2, [0, 0, 1, 2], [0, 1, 0, 1], [1.0, -1.0, -1.0, -1.0])
  {
    p: zero_p(2),
    q: [-1.0, -1.0],
    a,
    b: [1.0, 0.0, 0.0],
    cones: [@clarabel.NonnegativeConeT(3)],
  }
}

///|
fn make_stress_dual_infeas_qp() -> BenchProblem {
  // Unbounded convex QP along nullspace of P:
  // min 0.5 * x1^2 - x2 s.t. x1 + x2 >= 0, x2 >= 0 -> DualInfeasible
  let p = diag_p(2, [1.0, 0.0])
  let a = build_csc(2, 2, [0, 0, 1], [0, 1, 1], [-1.0, -1.0, -1.0])
  {
    p,
    q: [0.0, -1.0],
    a,
    b: [0.0, 0.0],
    cones: [@clarabel.NonnegativeConeT(2)],
  }
}

// ---------------------------------------------------------------------------
// Runner & Output Formatting
// ---------------------------------------------------------------------------

///|
fn pad_right(s : String, width : Int32) -> String {
  let len = s.length()
  if len >= width {
    s
  } else {
    let buf = StringBuilder()
    buf.write_string(s)
    for _ in 0..<(width - len) {
      buf.write_char(' ')
    }
    buf.to_string()
  }
}

///|
fn pad_left(s : String, width : Int32) -> String {
  let len = s.length()
  if len >= width {
    s
  } else {
    let buf = StringBuilder()
    for _ in 0..<(width - len) {
      buf.write_char(' ')
    }
    buf.write_string(s)
    buf.to_string()
  }
}

///|
fn run_one(
  idx : Int32,
  cid : String,
  family : String,
  prob : BenchProblem,
) -> (Bool, Bool) {
  let settings = @clarabel.DefaultSettings::default()
  let t0 = @bench.monotonic_clock_start()
  let solver = @clarabel.DefaultSolver::new(
    prob.p,
    prob.q[:],
    prob.a,
    prob.b[:],
    prob.cones[:],
    settings,
  ) catch {
    e => abort("DefaultSolver::new failed on " + cid + ": " + e.to_string())
  }
  solver.solve()
  let full_ms = @bench.monotonic_clock_end(t0) * 1.0e-3

  let sol = solver.solution
  let cert = @clarabel.verify_solution(
    prob.p,
    prob.q[:],
    prob.a,
    prob.b[:],
    prob.cones[:],
    sol,
  ) catch {
    e => abort("verify_solution failed on " + cid + ": " + e.to_string())
  }
  let cert_tag = if cert.is_certified {
    "PASS"
  } else {
    let cert_rel = @clarabel.verify_solution(
      prob.p,
      prob.q[:],
      prob.a,
      prob.b[:],
      prob.cones[:],
      sol,
      tol=1.0e-3,
    ) catch {
      _ => cert
    }
    if cert_rel.is_certified {
      "REDUCED"
    } else {
      "FAIL"
    }
  }

  let n_rep = if full_ms < 2.0 { 15 } else if full_ms < 20.0 { 5 } else { 3 }
  let times : Array[Double] = Array::make(n_rep, 0.0)
  for k in 0..<n_rep {
    let t1 = @bench.monotonic_clock_start()
    solver.solve()
    times[k] = @bench.monotonic_clock_end(t1) * 1.0e-3
  }
  times.sort()
  let med_ms = times[n_rep / 2]

  let obj_s = if sol.obj_val.is_nan() || sol.obj_val.is_inf() {
    "NaN"
  } else {
    sol.obj_val.to_string()
  }
  let max_cone_viol = if cert.max_primal_cone_violation >
    cert.max_dual_cone_violation {
    cert.max_primal_cone_violation
  } else {
    cert.max_dual_cone_violation
  }
  println(
    "ROW|" +
    pad_left(idx.to_string(), 2) +
    "|" +
    pad_right(cid, 28) +
    "|" +
    pad_right(family, 8) +
    "|" +
    pad_left(prob.q.length().to_string(), 4) +
    "|" +
    pad_left(prob.b.length().to_string(), 4) +
    "|" +
    pad_right(sol.status.to_string(), 17) +
    "|" +
    pad_left(sol.iterations.to_string(), 2) +
    "|" +
    obj_s +
    "|" +
    cert_tag +
    "|" +
    cert.primal_residual_rel.to_string() +
    "|" +
    cert.dual_residual_rel.to_string() +
    "|" +
    cert.duality_gap_rel.to_string() +
    "|" +
    max_cone_viol.to_string() +
    "|" +
    med_ms.to_string(),
  )
  let solved_ok = match sol.status {
    @clarabel.SolverStatus::Solved
    | @clarabel.SolverStatus::AlmostSolved
    | @clarabel.SolverStatus::PrimalInfeasible
    | @clarabel.SolverStatus::DualInfeasible => true
    _ => false
  }
  (solved_ok, cert.is_certified)
}

///|
fn main {
  let k4_edges : Array[(Int32, Int32, Double)] = [
    (0, 1, 1.0),
    (0, 2, 1.0),
    (0, 3, 1.0),
    (1, 2, 1.0),
    (1, 3, 1.0),
    (2, 3, 1.0),
  ]
  let prism6_edges : Array[(Int32, Int32, Double)] = [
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
  let mobius8_edges : Array[(Int32, Int32, Double)] = []
  for i in 0..<8 {
    mobius8_edges.push((i, (i + 1) % 8, 1.0))
  }
  for i in 0..<4 {
    mobius8_edges.push((i, i + 4, 1.4))
  }
  let petersen10_edges : Array[(Int32, Int32, Double)] = []
  for i in 0..<5 {
    petersen10_edges.push((i, (i + 1) % 5, 1.0))
  }
  for i in 0..<5 {
    petersen10_edges.push((5 + i, 5 + (i + 2) % 5, 1.0))
  }
  for i in 0..<5 {
    petersen10_edges.push((i, 5 + i, 1.2))
  }
  let torus12_edges : Array[(Int32, Int32, Double)] = []
  for r in 0..<3 {
    for c in 0..<4 {
      let u = r * 4 + c
      torus12_edges.push((u, r * 4 + (c + 1) % 4, 1.0))
      torus12_edges.push((u, (r + 1) % 3 * 4 + c, 1.3))
    }
  }
  let ladder16_edges : Array[(Int32, Int32, Double)] = []
  for i in 0..<8 {
    ladder16_edges.push((i, (i + 1) % 8, 1.0))
  }
  for i in 0..<8 {
    ladder16_edges.push((8 + i, 8 + (i + 1) % 8, 1.0))
  }
  for i in 0..<8 {
    ladder16_edges.push((i, 8 + i, 1.5))
  }
  let ring20_edges : Array[(Int32, Int32, Double)] = []
  for i in 0..<20 {
    ring20_edges.push((i, (i + 1) % 20, 1.0))
  }
  let mut idx_step = 0
  while idx_step < 20 {
    ring20_edges.push((idx_step, (idx_step + 3) % 20, 0.8))
    idx_step += 2
  }
  for i in 0..<10 {
    ring20_edges.push((i, (i + 10) % 20, 1.2))
  }

  let cases : Array[(String, String, () -> BenchProblem)] = [
    // Family A (14)
    ("lp_chain_n100", "A:LP", fn() { make_lp_chain(100, 5) }),
    ("lp_chain_n200", "A:LP", fn() { make_lp_chain(200, 5) }),
    ("lp_chain_n400", "A:LP", fn() { make_lp_chain(400, 10) }),
    ("lp_chain_n600", "A:LP", fn() { make_lp_chain(600, 15) }),
    ("lp_chain_n1000", "A:LP", fn() { make_lp_chain(1000, 25) }),
    ("lp_chain_n1500", "A:LP", fn() { make_lp_chain(1500, 30) }),
    ("lp_chain_n2000", "A:LP", fn() { make_lp_chain(2000, 50) }),
    ("lp_transport_12x12", "A:LP", fn() { make_lp_transport(12, 12) }),
    ("lp_transport_20x20", "A:LP", fn() { make_lp_transport(20, 20) }),
    ("lp_transport_30x30", "A:LP", fn() { make_lp_transport(30, 30) }),
    ("lp_multi_period_inv_200", "A:LP", fn() { make_lp_multi_period_inv(200) }),
    ("lp_multi_period_inv_500", "A:LP", fn() { make_lp_multi_period_inv(500) }),
    ("lp_refinery_blending_150", "A:LP", fn() { make_lp_blending(150) }),
    ("lp_mps_prodmix", "A:LP", fn() { make_mps_prodmix() }),
    // Family B (15)
    ("qp_canonical_2x6", "B:QP", fn() { make_qp_canonical() }),
    ("qp_box_n200", "B:QP", fn() { make_qp_box(200) }),
    ("qp_box_n500", "B:QP", fn() { make_qp_box(500) }),
    ("qp_box_n1000", "B:QP", fn() { make_qp_box(1000) }),
    ("qp_tridiag_n300", "B:QP", fn() { make_qp_tridiag(300, 5) }),
    ("qp_tridiag_n800", "B:QP", fn() { make_qp_tridiag(800, 10) }),
    ("qp_tridiag_n1500", "B:QP", fn() { make_qp_tridiag(1500, 15) }),
    ("qp_laplacian2d_15x15", "B:QP", fn() { make_qp_laplacian2d(15) }),
    ("qp_laplacian2d_25x25", "B:QP", fn() { make_qp_laplacian2d(25) }),
    ("qp_laplacian2d_40x40", "B:QP", fn() { make_qp_laplacian2d(40) }),
    ("qp_lasso_d60", "B:QP", fn() { make_qp_lasso(60, 30) }),
    ("qp_lasso_d200", "B:QP", fn() { make_qp_lasso(200, 100) }),
    ("qp_huber_m50", "B:QP", fn() { make_qp_huber(6, 50) }),
    ("qp_linear_svm_m100", "B:QP", fn() { make_qp_svm(10, 100) }),
    ("qp_qps_quadobj", "B:QP", fn() { make_qps_quadobj() }),
    // Family C (11)
    ("socp_portfolio_10d", "C:SOCP", fn() { make_socp_10d() }),
    ("socp_multi_group_n65", "C:SOCP", fn() { make_socp_multi_group(5) }),
    ("socp_multi_group_n130", "C:SOCP", fn() { make_socp_multi_group(10) }),
    ("socp_multi_group_n260", "C:SOCP", fn() { make_socp_multi_group(20) }),
    ("socp_robust_lp_n60", "C:SOCP", fn() { make_socp_robust_lp(10) }),
    ("socp_robust_lp_n180", "C:SOCP", fn() { make_socp_robust_lp(30) }),
    ("socp_min_enclosing_ball_50", "C:SOCP", fn() { make_socp_meb(50, 8) }),
    (
      "socp_basis_pursuit_n80",
      "C:SOCP",
      fn() { make_socp_basis_pursuit(80, 40) },
    ),
    ("mpc_lqr_h12", "C:MPC", fn() { make_mpc_lqr(12) }),
    ("mpc_lqr_h25", "C:MPC", fn() { make_mpc_lqr(25) }),
    ("mpc_lqr_h50", "C:MPC", fn() { make_mpc_lqr(50) }),
    // Family D (10)
    ("exp_max_entropy_5", "D:Nonsym", fn() { make_exp_maxent(5) }),
    ("exp_max_entropy_20", "D:Nonsym", fn() { make_exp_maxent(20) }),
    ("exp_max_entropy_50", "D:Nonsym", fn() { make_exp_maxent(50) }),
    ("exp_logreg_m25", "D:Nonsym", fn() { make_exp_logreg(25) }),
    ("exp_logreg_m60", "D:Nonsym", fn() { make_exp_logreg(60) }),
    ("exp_logreg_m120", "D:Nonsym", fn() { make_exp_logreg(120) }),
    ("pow_pnorm_10", "D:Nonsym", fn() { make_pow_pnorm(10) }),
    ("pow_pnorm_40", "D:Nonsym", fn() { make_pow_pnorm(40) }),
    ("genpow_4d_8blk", "D:Nonsym", fn() { make_genpow_4d(8) }),
    ("genpow_6d_dim2_3_6blk", "D:Nonsym", fn() { make_genpow_6d_dim2_3(6) }),
    // Family E (8)
    ("sdp_maxcut_k4", "E:SDP", fn() { make_sdp_maxcut(4, k4_edges) }),
    ("sdp_maxcut_c5_sdpa", "E:SDP", fn() { make_sdpa_c5() }),
    ("sdp_maxcut_prism6", "E:SDP", fn() { make_sdp_maxcut(6, prism6_edges) }),
    ("sdp_maxcut_mobius8", "E:SDP", fn() { make_sdp_maxcut(8, mobius8_edges) }),
    (
      "sdp_maxcut_petersen10",
      "E:SDP",
      fn() { make_sdp_maxcut(10, petersen10_edges) },
    ),
    ("sdp_maxcut_torus12", "E:SDP", fn() { make_sdp_maxcut(12, torus12_edges) }),
    (
      "sdp_maxcut_ladder16",
      "E:SDP",
      fn() { make_sdp_maxcut(16, ladder16_edges) },
    ),
    ("sdp_maxcut_ring20", "E:SDP", fn() { make_sdp_maxcut(20, ring20_edges) }),
    // Family F (8: ill-conditioned, rank-deficient, PrimalInfeasible, and DualInfeasible)
    ("stress_illcond_qp_1e6", "F:Stress", fn() { make_illcond_qp(30, 6.0) }),
    ("stress_illcond_qp_1e8", "F:Stress", fn() { make_illcond_qp(20, 8.0) }),
    ("stress_illcond_qp_1e10", "F:Stress", fn() { make_illcond_qp(20, 10.0) }),
    (
      "stress_rank_def_eq_7cone",
      "F:Stress",
      fn() { make_stress_rank_def_7cone() },
    ),
    ("stress_near_infeas_1e5", "F:Stress", fn() { make_stress_near_infeas() }),
    ("stress_infeas_genpow", "F:Stress", fn() { make_stress_infeas_genpow() }),
    ("stress_dual_infeas_lp", "F:Stress", fn() { make_stress_dual_infeas_lp() }),
    ("stress_dual_infeas_qp", "F:Stress", fn() { make_stress_dual_infeas_qp() }),
  ]

  println(
    "====================================================================================================",
  )
  println(
    "  clarabel.mbt — 66-Problem Synthetic Stress & Scale Conic Suite (n up to 2,000, m up to 6,048)",
  )
  println(
    "====================================================================================================",
  )
  println(
    "TAG| #|ID                          |Family  |   n|   m|Status           |It|Objective|Cert|RelPrim|RelDual|RelGap|MaxConeViol|MedianMs",
  )

  let mut solved_cnt = 0
  let mut cert_cnt = 0
  for i in 0..<cases.length() {
    let (cid, fam, builder) = cases[i]
    let (ok, certified) = run_one(i + 1, cid, fam, builder())
    if ok {
      solved_cnt += 1
    }
    if certified {
      cert_cnt += 1
    }
  }
  println(
    "SUMMARY|total=" +
    cases.length().to_string() +
    "|solved=" +
    solved_cnt.to_string() +
    "|certified_strict=" +
    cert_cnt.to_string(),
  )
}
