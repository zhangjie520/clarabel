///|
/// Interactive / showcase executable for Pure-MoonBit Clarabel.
/// Run with: `moon run cmd/main`

///|
fn main {
  println("==============================================================")
  println("  clarabel.mbt v0.1.0 - Pure-MoonBit Conic IPM Solver Demo    ")
  println("==============================================================")

  // 1. Quadratic Program (QP)
  let p_qp = @clarabel.CscMatrix::from_dense([[4.0, 1.0], [1.0, 2.0]])
  let q_qp = [1.0, 1.0]
  let a_qp = @clarabel.CscMatrix::from_dense([
    [-1.0, -1.0],
    [-1.0, 0.0],
    [0.0, -1.0],
    [1.0, 1.0],
    [1.0, 0.0],
    [0.0, 1.0],
  ])
  let b_qp = [-1.0, 0.0, 0.0, 1.0, 0.7, 0.7]
  let s_qp = @clarabel.DefaultSolver::new(
    p_qp,
    q_qp[:],
    a_qp,
    b_qp[:],
    [@clarabel.NonnegativeConeT(6)][:],
    @clarabel.DefaultSettings::default(),
  ) catch {
    e => abort("QP setup failed: " + e.to_string())
  }
  s_qp.solve()
  println(
    "[1] QP              status=" +
    s_qp.solution.status.to_string() +
    " iters=" +
    s_qp.solution.iterations.to_string() +
    " obj=" +
    s_qp.solution.obj_val.to_string(),
  )

  // 2. Markowitz Portfolio SOCP (with sparse SOC expansion)
  let p_soc = @clarabel.CscMatrix::from_dense([[0.0, 0.0], [0.0, 2.0]])
  let a_soc = @clarabel.CscMatrix::from_dense([
    [0.0, 0.0],
    [-2.0, 0.0],
    [0.0, -1.0],
  ])
  let s_soc = @clarabel.DefaultSolver::new(
    p_soc,
    [0.0, 0.0][:],
    a_soc,
    [1.0, -2.0, -2.0][:],
    [@clarabel.SecondOrderConeT(3)][:],
    @clarabel.DefaultSettings::default(),
  ) catch {
    _ => abort("SOCP setup failed")
  }
  s_soc.solve()
  println(
    "[2] SOCP            status=" +
    s_soc.solution.status.to_string() +
    " iters=" +
    s_soc.solution.iterations.to_string() +
    " obj=" +
    s_soc.solution.obj_val.to_string(),
  )

  // 3. Exponential Cone Optimization: max x s.t. y*exp(x/y)<=z, y=1, z=e^5
  let p_exp = @clarabel.CscMatrix::zeros(3, 3)
  let a_exp = @clarabel.CscMatrix::from_dense([
    [-1.0, 0.0, 0.0],
    [0.0, -1.0, 0.0],
    [0.0, 0.0, -1.0],
    [0.0, 1.0, 0.0],
    [0.0, 0.0, 1.0],
  ])
  let s_exp = @clarabel.DefaultSolver::new(
    p_exp,
    [-1.0, 0.0, 0.0][:],
    a_exp,
    [0.0, 0.0, 0.0, 1.0, @math.exp(5.0)][:],
    [@clarabel.ExponentialConeT, @clarabel.ZeroConeT(2)][:],
    @clarabel.DefaultSettings::default(),
  ) catch {
    _ => abort("ExpCone setup failed")
  }
  s_exp.solve()
  println(
    "[3] ExponentialCone status=" +
    s_exp.solution.status.to_string() +
    " iters=" +
    s_exp.solution.iterations.to_string() +
    " obj=" +
    s_exp.solution.obj_val.to_string(),
  )

  // 4. Power Cone Optimization
  let p_pow = @clarabel.CscMatrix::zeros(6, 6)
  let a_pow = @clarabel.CscMatrix::from_dense([
    [-1.0, 0.0, 0.0, 0.0, 0.0, 0.0],
    [0.0, -1.0, 0.0, 0.0, 0.0, 0.0],
    [0.0, 0.0, -1.0, 0.0, 0.0, 0.0],
    [0.0, 0.0, 0.0, -1.0, 0.0, 0.0],
    [0.0, 0.0, 0.0, 0.0, -1.0, 0.0],
    [0.0, 0.0, 0.0, 0.0, 0.0, -1.0],
    [1.0, 2.0, 0.0, 3.0, 0.0, 0.0],
    [0.0, 0.0, 0.0, 0.0, 1.0, 0.0],
  ])
  let s_pow = @clarabel.DefaultSolver::new(
    p_pow,
    [0.0, 0.0, -1.0, 0.0, 0.0, -1.0][:],
    a_pow,
    [0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 3.0, 1.0][:],
    [
      @clarabel.PowerConeT(0.6),
      @clarabel.PowerConeT(0.1),
      @clarabel.ZeroConeT(2),
    ][:],
    @clarabel.DefaultSettings::default(),
  ) catch {
    _ => abort("PowerCone setup failed")
  }
  s_pow.solve()
  println(
    "[4] PowerCone       status=" +
    s_pow.solution.status.to_string() +
    " iters=" +
    s_pow.solution.iterations.to_string() +
    " obj=" +
    s_pow.solution.obj_val.to_string(),
  )

  // 5. Semidefinite Program (PSD 3x3)
  let sq2 = @clarabel.SQRT_2
  let p_sdp = @clarabel.CscMatrix::zeros(6, 6)
  let a_sdp = @clarabel.CscMatrix::from_dense([
    [-1.0, 0.0, 0.0, 0.0, 0.0, 0.0],
    [0.0, -sq2, 0.0, 0.0, 0.0, 0.0],
    [0.0, 0.0, -1.0, 0.0, 0.0, 0.0],
    [0.0, 0.0, 0.0, -sq2, 0.0, 0.0],
    [0.0, 0.0, 0.0, 0.0, -sq2, 0.0],
    [0.0, 0.0, 0.0, 0.0, 0.0, -1.0],
    [1.0, 4.0, 3.0, 8.0, 10.0, 6.0],
  ])
  let s_sdp = @clarabel.DefaultSolver::new(
    p_sdp,
    [1.0, 0.0, 1.0, 0.0, 0.0, 1.0][:],
    a_sdp,
    [0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 1.0][:],
    [@clarabel.PSDTriangleConeT(3), @clarabel.ZeroConeT(1)][:],
    @clarabel.DefaultSettings::default(),
  ) catch {
    _ => abort("SDP setup failed")
  }
  s_sdp.solve()
  println(
    "[5] SDP (PSD 3x3)   status=" +
    s_sdp.solution.status.to_string() +
    " iters=" +
    s_sdp.solution.iterations.to_string() +
    " obj=" +
    s_sdp.solution.obj_val.to_string(),
  )
}
