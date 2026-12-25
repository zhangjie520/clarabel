///|
/// Regression parity suite covering representative large-scale problems from the
/// 64-problem industrial benchmark suite (`cmd/industrial_bench` vs Rust `Clarabel.rs v0.11.1`),
/// spanning all 6 families: Netlib-style LP, Maros-Meszaros-style QP, SOCP/MPC,
/// Nonsymmetric Exp/Pow/GenPow, SDPLIB-style PSD (up to 10x10), and extreme
/// conditioning / rank-deficient / near-infeasible Farkas boundaries.

///|
fn ind_csc(
  m : Int32,
  n : Int32,
  rows : Array[Int32],
  cols : Array[Int32],
  vals : Array[Double],
  triu~ : Bool = false,
) -> @clarabel.CscMatrix raise {
  let cb = @clarabel.CscBuilder::new(m, n)
  for k in 0..<rows.length() {
    cb.push(rows[k], cols[k], vals[k])
  }
  if triu {
    cb.build_triu(drop_zeros=true)
  } else {
    cb.build(drop_zeros=true)
  }
}

///|
test "industrial_oracle_lp_transport_20x20_and_inventory_200" {
  // 1. Bipartite transport LP (20x20 => n=400, m=440)
  //    Rust Clarabel.rs v0.11.1: status=Solved, iters=10, obj=145.96653151886358
  let nsrc = 20
  let ndst = 20
  let n = nsrc * ndst
  let q = Array::make(n, 0.0)
  for i in 0..<nsrc {
    for j in 0..<ndst {
      q[i * ndst + j] = 1.0 +
        0.5 * @math.sin(0.37 * i.to_double() + 0.61 * j.to_double()) +
        0.05 * (i - j).abs().to_double()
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
  let p = @clarabel.CscMatrix::zeros(n, n)
  let a = ind_csc(r, n, rows, cols, vals)
  let cones : Array[@clarabel.SupportedConeT] = [
    @clarabel.NonnegativeConeT(r_nn),
    @clarabel.ZeroConeT(r - r_nn),
  ]
  let s = @clarabel.DefaultSolver::new(
    p,
    q[:],
    a,
    b[:],
    cones[:],
    @clarabel.DefaultSettings::default(),
  )
  s.solve()
  assert_eq(s.solution.status, @clarabel.SolverStatus::Solved)
  assert_true((s.solution.iterations - 10).abs() <= 1)
  assert_true((s.solution.obj_val - 145.96653151886358).abs() < 1.0e-5)
  assert_true(
    @clarabel.verify_solution(p, q[:], a, b[:], cones[:], s.solution).is_certified,
  )

  // 2. 200-period inventory scheduling LP (n=400, m=1000)
  //    Rust Clarabel.rs v0.11.1: status=Solved, iters=7, obj=3239.891423379195
  let h = 200
  let n2 = 2 * h
  let q2 = Array::make(n2, 0.0)
  for t in 0..<h {
    q2[t] = 2.0 + 0.4 * @math.sin(0.13 * t.to_double())
    q2[h + t] = 0.25
  }
  let r2 : Array[Int32] = []
  let c2 : Array[Int32] = []
  let v2 : Array[Double] = []
  let b2 : Array[Double] = []
  let mut row = 0
  for t in 0..<h {
    r2.push(row)
    c2.push(t)
    v2.push(-1.0)
    b2.push(0.0)
    row += 1
    r2.push(row)
    c2.push(t)
    v2.push(1.0)
    b2.push(15.0)
    row += 1
    r2.push(row)
    c2.push(h + t)
    v2.push(-1.0)
    b2.push(0.0)
    row += 1
    r2.push(row)
    c2.push(h + t)
    v2.push(1.0)
    b2.push(25.0)
    row += 1
  }
  let nn2 = row
  for t in 0..<h {
    let demand = 8.0 + 3.0 * @math.sin(0.21 * t.to_double())
    r2.push(row)
    c2.push(h + t)
    v2.push(1.0)
    r2.push(row)
    c2.push(t)
    v2.push(-1.0)
    if t == 0 {
      b2.push(5.0 - demand)
    } else {
      r2.push(row)
      c2.push(h + t - 1)
      v2.push(-1.0)
      b2.push(-demand)
    }
    row += 1
  }
  let p2 = @clarabel.CscMatrix::zeros(n2, n2)
  let a2 = ind_csc(row, n2, r2, c2, v2)
  let cones2 : Array[@clarabel.SupportedConeT] = [
    @clarabel.NonnegativeConeT(nn2),
    @clarabel.ZeroConeT(row - nn2),
  ]
  let s2 = @clarabel.DefaultSolver::new(
    p2,
    q2[:],
    a2,
    b2[:],
    cones2[:],
    @clarabel.DefaultSettings::default(),
  )
  s2.solve()
  assert_eq(s2.solution.status, @clarabel.SolverStatus::Solved)
  assert_true((s2.solution.iterations - 7).abs() <= 1)
  assert_true((s2.solution.obj_val - 3239.891423379195).abs() < 1.0e-4)
  assert_true(
    @clarabel.verify_solution(p2, q2[:], a2, b2[:], cones2[:], s2.solution).is_certified,
  )
}

///|
test "industrial_oracle_qp_laplacian2d_box500_and_svm" {
  // 1. 2D PDE Laplacian Obstacle QP (15x15 => n=225, m=450)
  //    Rust Clarabel.rs v0.11.1: status=Solved, iters=9, obj=-127.58042915554859
  let gx = 15
  let n = gx * gx
  let pr : Array[Int32] = []
  let pc : Array[Int32] = []
  let pv : Array[Double] = []
  let q = Array::make(n, 0.0)
  let ar : Array[Int32] = []
  let ac : Array[Int32] = []
  let av : Array[Double] = []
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
      ar.push(r)
      ac.push(u)
      av.push(-1.0)
      b.push(-lb)
      r += 1
      ar.push(r)
      ac.push(u)
      av.push(1.0)
      b.push(1.0)
      r += 1
    }
  }
  let p = ind_csc(n, n, pr, pc, pv, triu=true)
  let a = ind_csc(r, n, ar, ac, av)
  let cones : Array[@clarabel.SupportedConeT] = [@clarabel.NonnegativeConeT(r)]
  let s = @clarabel.DefaultSolver::new(
    p,
    q[:],
    a,
    b[:],
    cones[:],
    @clarabel.DefaultSettings::default(),
  )
  s.solve()
  assert_eq(s.solution.status, @clarabel.SolverStatus::Solved)
  assert_true((s.solution.iterations - 9).abs() <= 1)
  assert_true((s.solution.obj_val + 127.58042915554859).abs() < 1.0e-5)
  assert_true(
    @clarabel.verify_solution(p, q[:], a, b[:], cones[:], s.solution).is_certified,
  )

  // 2. Large Box QP (n=500, m=1000) verifying scale-invariant KKT complementarity certification
  //    Rust Clarabel.rs v0.11.1: status=Solved, iters=13, obj=-249.9999992387099
  let nb = 500
  let pb = @clarabel.CscMatrix::identity(nb)
  let qb = Array::make(nb, 1.0)
  let br : Array[Int32] = []
  let bc : Array[Int32] = []
  let bv : Array[Double] = []
  for i in 0..<nb {
    br.push(i)
    bc.push(i)
    bv.push(1.0)
    br.push(nb + i)
    bc.push(i)
    bv.push(-1.0)
  }
  let ab = ind_csc(2 * nb, nb, br, bc, bv)
  let bb = Array::make(2 * nb, 1.0)
  let cb : Array[@clarabel.SupportedConeT] = [
    @clarabel.NonnegativeConeT(2 * nb),
  ]
  let sb = @clarabel.DefaultSolver::new(
    pb,
    qb[:],
    ab,
    bb[:],
    cb[:],
    @clarabel.DefaultSettings::default(),
  )
  sb.solve()
  assert_eq(sb.solution.status, @clarabel.SolverStatus::Solved)
  assert_eq(sb.solution.iterations, 13)
  assert_true((sb.solution.obj_val + 250.0).abs() < 1.0e-5)
  assert_true(
    @clarabel.verify_solution(pb, qb[:], ab, bb[:], cb[:], sb.solution).is_certified,
  )

  // 3. Soft-Margin Linear SVM QP (d=10, m=100 => n=111, m=200)
  //    Rust Clarabel.rs v0.11.1: status=Solved, iters=8, obj=1.0754150073790643
  let d = 10
  let m_obs = 100
  let ns = d + 1 + m_obs
  let psr : Array[Int32] = []
  let psc : Array[Int32] = []
  let psv : Array[Double] = []
  for j in 0..<d {
    psr.push(j)
    psc.push(j)
    psv.push(1.0)
  }
  let ps = ind_csc(ns, ns, psr, psc, psv, triu=true)
  let qs = Array::make(ns, 0.0)
  for i in (d + 1)..<ns {
    qs[i] = 2.0
  }
  let asr : Array[Int32] = []
  let asc : Array[Int32] = []
  let asv : Array[Double] = []
  let bs : Array[Double] = []
  let mut rsvm = 0
  for i in 0..<m_obs {
    let yi = if i % 2 == 0 { 1.0 } else { -1.0 }
    for j in 0..<d {
      let base = if j < 2 { 0.6 } else { 0.0 }
      let xij = yi * base +
        0.5 * @math.sin(0.37 * (i + 1).to_double() + 0.53 * (j + 1).to_double())
      asr.push(rsvm)
      asc.push(j)
      asv.push(-yi * xij)
    }
    asr.push(rsvm)
    asc.push(d)
    asv.push(-yi)
    asr.push(rsvm)
    asc.push(d + 1 + i)
    asv.push(-1.0)
    bs.push(-1.0)
    rsvm += 1
    asr.push(rsvm)
    asc.push(d + 1 + i)
    asv.push(-1.0)
    bs.push(0.0)
    rsvm += 1
  }
  let as_mat = ind_csc(rsvm, ns, asr, asc, asv)
  let cs : Array[@clarabel.SupportedConeT] = [@clarabel.NonnegativeConeT(rsvm)]
  let ssvm = @clarabel.DefaultSolver::new(
    ps,
    qs[:],
    as_mat,
    bs[:],
    cs[:],
    @clarabel.DefaultSettings::default(),
  )
  ssvm.solve()
  assert_eq(ssvm.solution.status, @clarabel.SolverStatus::Solved)
  assert_true((ssvm.solution.iterations - 8).abs() <= 1)
  assert_true((ssvm.solution.obj_val - 1.0754150073790643).abs() < 1.0e-5)
  assert_true(
    @clarabel.verify_solution(ps, qs[:], as_mat, bs[:], cs[:], ssvm.solution).is_certified,
  )
}

///|
test "industrial_oracle_socp_meb_robust_bp_and_mpc25" {
  // 1. Minimum Enclosing Ball SOCP in R^8 (50 points => 50x9D SOC)
  //    Rust Clarabel.rs v0.11.1: status=Solved, iters=9, obj=4.308989248262717
  let dim = 8
  let n_pts = 50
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
  let p = @clarabel.CscMatrix::zeros(n, n)
  let a = ind_csc(r, n, rows, cols, vals)
  let s = @clarabel.DefaultSolver::new(
    p,
    q[:],
    a,
    b[:],
    cones[:],
    @clarabel.DefaultSettings::default(),
  )
  s.solve()
  assert_eq(s.solution.status, @clarabel.SolverStatus::Solved)
  assert_true((s.solution.iterations - 9).abs() <= 1)
  assert_true((s.solution.obj_val - 4.308989248262717).abs() < 1.0e-5)
  assert_true(
    @clarabel.verify_solution(p, q[:], a, b[:], cones[:], s.solution).is_certified,
  )

  // 2. Basis Pursuit Denoising SOCP (d=80, m_obs=40 => n=200, m=241)
  //    Rust Clarabel.rs v0.11.1: status=Solved, iters=12, obj=16.560371434143885
  let d = 80
  let m_obs = 40
  let nb = 2 * d + m_obs
  let qb = Array::make(nb, 0.0)
  for j in d..<(2 * d) {
    qb[j] = 1.0
  }
  let br : Array[Int32] = []
  let bc : Array[Int32] = []
  let bv : Array[Double] = []
  let bb : Array[Double] = []
  let cb : Array[@clarabel.SupportedConeT] = []
  let mut row = 0
  for j in 0..<d {
    br.push(row)
    bc.push(j)
    bv.push(1.0)
    br.push(row)
    bc.push(d + j)
    bv.push(-1.0)
    bb.push(0.0)
    row += 1
    br.push(row)
    bc.push(j)
    bv.push(-1.0)
    br.push(row)
    bc.push(d + j)
    bv.push(-1.0)
    bb.push(0.0)
    row += 1
  }
  cb.push(@clarabel.NonnegativeConeT(row))
  let r0 = row
  for i in 0..<m_obs {
    for k in 0..<6 {
      let j = (i * 7 + k * 13) % d
      br.push(row)
      bc.push(j)
      bv.push(
        @math.sin(0.29 * (i + 1).to_double() + 0.59 * (j + 1).to_double()),
      )
    }
    br.push(row)
    bc.push(2 * d + i)
    bv.push(-1.0)
    bb.push(1.2 * @math.cos(0.33 * i.to_double()))
    row += 1
  }
  cb.push(@clarabel.ZeroConeT(row - r0))
  bb.push(0.5)
  row += 1
  for i in 0..<m_obs {
    br.push(row)
    bc.push(2 * d + i)
    bv.push(-1.0)
    bb.push(0.0)
    row += 1
  }
  cb.push(@clarabel.SecondOrderConeT(m_obs + 1))
  let pb = @clarabel.CscMatrix::zeros(nb, nb)
  let ab = ind_csc(row, nb, br, bc, bv)
  let sb = @clarabel.DefaultSolver::new(
    pb,
    qb[:],
    ab,
    bb[:],
    cb[:],
    @clarabel.DefaultSettings::default(),
  )
  sb.solve()
  assert_eq(sb.solution.status, @clarabel.SolverStatus::Solved)
  assert_true((sb.solution.iterations - 12).abs() <= 1)
  assert_true((sb.solution.obj_val - 16.560371434143885).abs() < 1.0e-5)
  assert_true(
    @clarabel.verify_solution(pb, qb[:], ab, bb[:], cb[:], sb.solution).is_certified,
  )

  // 3. LQR-MPC QP Horizon H=25 (n=77, m=152)
  //    Rust Clarabel.rs v0.11.1: status=Solved, iters=6, obj=18.159680592147204
  let h = 25
  let nm = 2 * (h + 1) + h
  let pmr : Array[Int32] = []
  let pmc : Array[Int32] = []
  let pmv : Array[Double] = []
  for t in 0..<h {
    pmr.push(2 * t)
    pmc.push(2 * t)
    pmv.push(10.0)
    pmr.push(2 * t + 1)
    pmc.push(2 * t + 1)
    pmv.push(2.0)
  }
  pmr.push(2 * h)
  pmc.push(2 * h)
  pmv.push(20.0)
  pmr.push(2 * h + 1)
  pmc.push(2 * h + 1)
  pmv.push(4.0)
  for t in 0..<h {
    let u = 2 * (h + 1) + t
    pmr.push(u)
    pmc.push(u)
    pmv.push(0.5)
  }
  let pm = ind_csc(nm, nm, pmr, pmc, pmv, triu=true)
  let qm = Array::make(nm, 0.0)
  let amr : Array[Int32] = []
  let amc : Array[Int32] = []
  let amv : Array[Double] = []
  let bm : Array[Double] = []
  let mut rm = 0
  amr.push(rm)
  amc.push(0)
  amv.push(1.0)
  bm.push(1.0)
  rm += 1
  amr.push(rm)
  amc.push(1)
  amv.push(1.0)
  bm.push(-0.5)
  rm += 1
  for t in 0..<h {
    let u = 2 * (h + 1) + t
    amr.push(rm)
    amc.push(2 * (t + 1))
    amv.push(1.0)
    amr.push(rm)
    amc.push(2 * t)
    amv.push(-1.0)
    amr.push(rm)
    amc.push(2 * t + 1)
    amv.push(-0.2)
    amr.push(rm)
    amc.push(u)
    amv.push(-0.02)
    bm.push(0.0)
    rm += 1
    amr.push(rm)
    amc.push(2 * (t + 1) + 1)
    amv.push(1.0)
    amr.push(rm)
    amc.push(2 * t + 1)
    amv.push(-0.95)
    amr.push(rm)
    amc.push(u)
    amv.push(-0.2)
    bm.push(0.0)
    rm += 1
  }
  let neq = rm
  for t in 1..<=h {
    amr.push(rm)
    amc.push(2 * t + 1)
    amv.push(1.0)
    bm.push(2.0)
    rm += 1
    amr.push(rm)
    amc.push(2 * t + 1)
    amv.push(-1.0)
    bm.push(2.0)
    rm += 1
  }
  for t in 0..<h {
    let u = 2 * (h + 1) + t
    amr.push(rm)
    amc.push(u)
    amv.push(1.0)
    bm.push(1.5)
    rm += 1
    amr.push(rm)
    amc.push(u)
    amv.push(-1.0)
    bm.push(1.5)
    rm += 1
  }
  let am = ind_csc(rm, nm, amr, amc, amv)
  let cm : Array[@clarabel.SupportedConeT] = [
    @clarabel.ZeroConeT(neq),
    @clarabel.NonnegativeConeT(rm - neq),
  ]
  let sm = @clarabel.DefaultSolver::new(
    pm,
    qm[:],
    am,
    bm[:],
    cm[:],
    @clarabel.DefaultSettings::default(),
  )
  sm.solve()
  assert_eq(sm.solution.status, @clarabel.SolverStatus::Solved)
  assert_eq(sm.solution.iterations, 6)
  assert_true((sm.solution.obj_val - 18.159680592147204).abs() < 1.0e-5)
  assert_true(
    @clarabel.verify_solution(pm, qm[:], am, bm[:], cm[:], sm.solution).is_certified,
  )
}

///|
test "industrial_oracle_sdp_petersen10_and_stress_boundaries" {
  // 1. Petersen Graph 10x10 Max-Cut SDP (n=55, m=65)
  //    Rust Clarabel.rs v0.11.1: status=Solved, iters=5, obj=-5.3503048035464715
  let n_v = 10
  let svec = n_v * (n_v + 1) / 2
  let edges : Array[(Int32, Int32, Double)] = []
  for i in 0..<5 {
    edges.push((i, (i + 1) % 5, 1.0))
    edges.push((5 + i, 5 + (i + 2) % 5, 1.0))
    edges.push((i, 5 + i, 1.2))
  }
  let q = Array::make(svec, 0.0)
  for e in edges {
    let (u, v, w) = e
    let (rr, cc) = if u <= v { (u, v) } else { (v, u) }
    q[cc * (cc + 1) / 2 + rr] += 0.5 * w * @clarabel.FRAC_1_SQRT_2
  }
  let ar : Array[Int32] = []
  let ac : Array[Int32] = []
  let av : Array[Double] = []
  let b : Array[Double] = []
  for i in 0..<n_v {
    ar.push(i)
    ac.push(i * (i + 1) / 2 + i)
    av.push(1.0)
    b.push(1.0)
  }
  for k in 0..<svec {
    ar.push(n_v + k)
    ac.push(k)
    av.push(-1.0)
    b.push(0.0)
  }
  let p = @clarabel.CscMatrix::zeros(svec, svec)
  let a = ind_csc(n_v + svec, svec, ar, ac, av)
  let cones : Array[@clarabel.SupportedConeT] = [
    @clarabel.ZeroConeT(n_v),
    @clarabel.PSDTriangleConeT(n_v),
  ]
  let s = @clarabel.DefaultSolver::new(
    p,
    q[:],
    a,
    b[:],
    cones[:],
    @clarabel.DefaultSettings::default(),
  )
  s.solve()
  assert_eq(s.solution.status, @clarabel.SolverStatus::Solved)
  assert_eq(s.solution.iterations, 5)
  assert_true((s.solution.obj_val + 5.3503048035464715).abs() < 1.0e-5)
  assert_true(
    @clarabel.verify_solution(p, q[:], a, b[:], cones[:], s.solution).is_certified,
  )

  // 2. Extreme Ill-Conditioned QP kappa = 1e10 (n=20, m=41)
  //    Rust Clarabel.rs v0.11.1: status=Solved, iters=25, obj=-1.5020817035543288
  let ni = 20
  let pir : Array[Int32] = []
  let pic : Array[Int32] = []
  let piv : Array[Double] = []
  for i in 0..<ni {
    pir.push(i)
    pic.push(i)
    piv.push(@math.pow(10.0, 10.0 * i.to_double() / (ni - 1).to_double()))
  }
  let pi = ind_csc(ni, ni, pir, pic, piv, triu=true)
  let qi = Array::makei(ni, fn(i) { -(i + 1).to_double() })
  let air : Array[Int32] = []
  let aic : Array[Int32] = []
  let aiv : Array[Double] = []
  let bi : Array[Double] = []
  let mut ri = 0
  for i in 0..<ni {
    air.push(ri)
    aic.push(i)
    aiv.push(-1.0)
    bi.push(0.0)
    ri += 1
    air.push(ri)
    aic.push(i)
    aiv.push(1.0)
    bi.push(1.0)
    ri += 1
  }
  let nn_i = ri
  for i in 0..<ni {
    air.push(ri)
    aic.push(i)
    aiv.push(1.0)
  }
  bi.push(1.0)
  ri += 1
  let ai = ind_csc(ri, ni, air, aic, aiv)
  let ci : Array[@clarabel.SupportedConeT] = [
    @clarabel.NonnegativeConeT(nn_i),
    @clarabel.ZeroConeT(1),
  ]
  let si = @clarabel.DefaultSolver::new(
    pi,
    qi[:],
    ai,
    bi[:],
    ci[:],
    @clarabel.DefaultSettings::default(),
  )
  si.solve()
  assert_eq(si.solution.status, @clarabel.SolverStatus::Solved)
  assert_true((si.solution.iterations - 25).abs() <= 1)
  assert_true((si.solution.obj_val + 1.5020817035543288).abs() < 1.0e-5)
  assert_true(
    @clarabel.verify_solution(pi, qi[:], ai, bi[:], ci[:], si.solution).is_certified,
  )

  // 3. Rank-Deficient Equalities + Simultaneous All-7-Cone Problem
  //    Rust Clarabel.rs v0.11.1: status=Solved, iters=18, obj=-8.139052426862495
  let n7 = 14
  let p7r = Array::makei(n7, fn(i) { i })
  let p7v = Array::make(n7, 0.1)
  let p7 = ind_csc(n7, n7, p7r, p7r, p7v, triu=true)
  let q7 = Array::makei(n7, fn(i) { if i % 2 == 0 { -0.5 } else { 0.3 } })
  let a7r : Array[Int32] = []
  let a7c : Array[Int32] = []
  let a7v : Array[Double] = []
  let b7 : Array[Double] = []
  let c7 : Array[@clarabel.SupportedConeT] = []
  let mut r7 = 0
  a7r.push(r7)
  a7c.push(0)
  a7v.push(1.0)
  a7r.push(r7)
  a7c.push(1)
  a7v.push(1.0)
  b7.push(2.0)
  r7 += 1
  a7r.push(r7)
  a7c.push(0)
  a7v.push(2.0)
  a7r.push(r7)
  a7c.push(1)
  a7v.push(2.0)
  b7.push(4.0)
  r7 += 1
  c7.push(@clarabel.ZeroConeT(2))
  let r7_0 = r7
  for i in 0..<4 {
    a7r.push(r7)
    a7c.push(i)
    a7v.push(-1.0)
    b7.push(0.0)
    r7 += 1
    a7r.push(r7)
    a7c.push(i)
    a7v.push(1.0)
    b7.push(5.0)
    r7 += 1
  }
  c7.push(@clarabel.NonnegativeConeT(r7 - r7_0))
  a7r.push(r7)
  a7c.push(4)
  a7v.push(-1.0)
  b7.push(1.0)
  r7 += 1
  a7r.push(r7)
  a7c.push(2)
  a7v.push(-1.0)
  b7.push(0.0)
  r7 += 1
  a7r.push(r7)
  a7c.push(3)
  a7v.push(-1.0)
  b7.push(0.0)
  r7 += 1
  c7.push(@clarabel.SecondOrderConeT(3))
  a7r.push(r7)
  a7c.push(5)
  a7v.push(-1.0)
  b7.push(0.0)
  r7 += 1
  a7r.push(r7)
  a7c.push(6)
  a7v.push(-1.0)
  b7.push(0.5)
  r7 += 1
  a7r.push(r7)
  a7c.push(7)
  a7v.push(-1.0)
  b7.push(2.0)
  r7 += 1
  c7.push(@clarabel.ExponentialConeT)
  a7r.push(r7)
  a7c.push(8)
  a7v.push(-1.0)
  b7.push(1.0)
  r7 += 1
  a7r.push(r7)
  a7c.push(9)
  a7v.push(-1.0)
  b7.push(1.0)
  r7 += 1
  a7r.push(r7)
  a7c.push(10)
  a7v.push(-1.0)
  b7.push(0.0)
  r7 += 1
  c7.push(@clarabel.PowerConeT(0.4))
  a7r.push(r7)
  a7c.push(8)
  a7v.push(-1.0)
  b7.push(2.0)
  r7 += 1
  a7r.push(r7)
  a7c.push(9)
  a7v.push(-1.0)
  b7.push(2.0)
  r7 += 1
  a7r.push(r7)
  a7c.push(11)
  a7v.push(-1.0)
  b7.push(0.0)
  r7 += 1
  c7.push(@clarabel.GenPowerConeT([0.5, 0.5], 1))
  a7r.push(r7)
  a7c.push(12)
  a7v.push(-1.0)
  b7.push(2.0)
  r7 += 1
  a7r.push(r7)
  a7c.push(13)
  a7v.push(-@clarabel.SQRT_2)
  b7.push(0.0)
  r7 += 1
  a7r.push(r7)
  a7c.push(12)
  a7v.push(-1.0)
  b7.push(2.0)
  r7 += 1
  c7.push(@clarabel.PSDTriangleConeT(2))
  let r7_1 = r7
  for i in 4..<14 {
    a7r.push(r7)
    a7c.push(i)
    a7v.push(-1.0)
    b7.push(2.0)
    r7 += 1
    a7r.push(r7)
    a7c.push(i)
    a7v.push(1.0)
    b7.push(3.0)
    r7 += 1
  }
  c7.push(@clarabel.NonnegativeConeT(r7 - r7_1))
  let a7 = ind_csc(r7, n7, a7r, a7c, a7v)
  let s7 = @clarabel.DefaultSolver::new(
    p7,
    q7[:],
    a7,
    b7[:],
    c7[:],
    @clarabel.DefaultSettings::default(),
  )
  s7.solve()
  assert_eq(s7.solution.status, @clarabel.SolverStatus::Solved)
  // Primal-Dual rank-(3,3) + 3rd-order GenPowerCone improves convergence vs Rust v0.11.1 (18 iters)
  assert_true(s7.solution.iterations <= 20)
  assert_true((s7.solution.obj_val + 8.139052426862495).abs() < 1.0e-5)
  assert_true(
    @clarabel.verify_solution(p7, q7[:], a7, b7[:], c7[:], s7.solution).is_certified,
  )

  // 4. Near-Infeasible LP (1e-5 gap) Farkas Certificate
  let pf = @clarabel.CscMatrix::zeros(2, 2)
  let af = ind_csc(2, 2, [0, 0, 1, 1], [0, 1, 0, 1], [-1.0, -1.0, 1.0, 1.0])
  let qf = [1.0, 1.0]
  let bf = [-1.0, 1.0 - 1.0e-5]
  let cf : Array[@clarabel.SupportedConeT] = [@clarabel.NonnegativeConeT(2)]
  let sf = @clarabel.DefaultSolver::new(
    pf,
    qf[:],
    af,
    bf[:],
    cf[:],
    @clarabel.DefaultSettings::default(),
  )
  sf.solve()
  assert_eq(sf.solution.status, @clarabel.SolverStatus::PrimalInfeasible)
  assert_true(
    @clarabel.verify_solution(pf, qf[:], af, bf[:], cf[:], sf.solution).is_certified,
  )
}
