///|
/// Interactive CLI showcase for Pure-MoonBit Clarabel (`zhangjie520/clarabel`).
/// Demonstrates 4 complete real-world conic optimization scenarios across
/// SOCP, ExponentialCone, PSDTriangleCone, and GenPowerCone plus independent
/// primal-dual certificate auditing.
/// Run with: `moon run cmd/main`

///|
fn main {
  println("===================================================================")
  println("  clarabel.mbt - Pure-MoonBit Conic IPM Solver Real-World Showcase ")
  println("===================================================================")

  // -----------------------------------------------------------------------
  // Scenario 1: Quantitative Finance — Markowitz Portfolio Optimization (SOCP)
  // -----------------------------------------------------------------------
  let returns = [0.11, 0.13, 0.06, 0.035, 0.075]
  let risk_factor = [
    [0.14, 0.17, 0.05, -0.02, 0.02],
    [0.10, 0.0, 0.0, 0.0, 0.0],
    [0.0, 0.14, 0.0, 0.0, 0.0],
    [0.0, 0.0, 0.05, 0.0, 0.0],
    [0.0, 0.0, 0.0, 0.03, 0.0],
    [0.0, 0.0, 0.0, 0.0, 0.12],
  ]
  let port = @clarabel.solve_markowitz_portfolio(
    returns[:],
    risk_factor[:],
    risk_aversion=0.25,
    max_volatility=Some(0.12),
    max_weight=0.45,
  ) catch {
    e => abort("Scenario 1 failed: " + e.to_string())
  }
  println(
    "\n[Scenario 1] Markowitz Portfolio Optimization (SOCP, 5 assets, vol<=12%)",
  )
  println(
    "  status=" +
    port.status.to_string() +
    " iters=" +
    port.iterations.to_string() +
    " ret=" +
    port.expected_return.to_string() +
    " vol=" +
    port.volatility.to_string() +
    " sharpe=" +
    port.sharpe_ratio.to_string(),
  )
  println("  audit:  " + port.certificate.summary())
  let frontier = @clarabel.sweep_markowitz_frontier(
    returns[:],
    risk_factor[:],
    [0.15, 0.4, 1.0, 2.5][:],
    max_weight=0.45,
  ) catch {
    e => abort("Scenario 1 frontier failed: " + e.to_string())
  }
  println(
    "  frontier sweep (4 gamma points): vol=" +
    frontier[0].volatility.to_string() +
    " -> " +
    frontier[3].volatility.to_string() +
    ", ret=" +
    frontier[0].expected_return.to_string() +
    " -> " +
    frontier[3].expected_return.to_string(),
  )

  // -----------------------------------------------------------------------
  // Scenario 2A: Information Theory — Maximum-Entropy Distribution (ExpCone)
  // -----------------------------------------------------------------------
  let maxent = @clarabel.solve_max_entropy_distribution(
    5,
    [[1.0, 2.0, 3.0, 4.0, 5.0]][:],
    [4.0][:],
  ) catch {
    e => abort("Scenario 2A failed: " + e.to_string())
  }
  println(
    "\n[Scenario 2A] Maximum-Entropy Distribution (ExponentialCone, E[X]=4.0)",
  )
  println(
    "  status=" +
    maxent.status.to_string() +
    " iters=" +
    maxent.iterations.to_string() +
    " entropy=" +
    maxent.entropy.to_string(),
  )
  println("  audit:  " + maxent.certificate.summary())

  // -----------------------------------------------------------------------
  // Scenario 2B: Machine Learning — L2-Regularized Logistic Regression (ExpCone)
  // -----------------------------------------------------------------------
  let features = [
    [2.0, 1.5],
    [1.8, 2.2],
    [2.5, 0.8],
    [1.2, 1.9],
    [3.0, 2.0],
    [-1.5, -1.0],
    [-2.0, -1.8],
    [-1.2, -2.4],
    [-2.5, -0.5],
    [-0.9, -1.7],
  ]
  let labels = [1.0, 1.0, 1.0, 1.0, 1.0, -1.0, -1.0, -1.0, -1.0, -1.0]
  let logreg = @clarabel.solve_logistic_regression(
    features[:],
    labels[:],
    l2_reg=0.05,
  ) catch {
    e => abort("Scenario 2B failed: " + e.to_string())
  }
  println(
    "\n[Scenario 2B] L2-Regularized Logistic Regression (ExponentialCone, 10 samples)",
  )
  println(
    "  status=" +
    logreg.status.to_string() +
    " iters=" +
    logreg.iterations.to_string() +
    " loss=" +
    logreg.loss.to_string() +
    " train_acc=" +
    logreg.train_accuracy.to_string(),
  )
  println("  audit:  " + logreg.certificate.summary())

  // -----------------------------------------------------------------------
  // Scenario 3: Graph Theory — Goemans-Williamson Max-Cut SDP (PSDTriangleCone)
  // -----------------------------------------------------------------------
  let c5_edges = [
    (0, 1, 1.0),
    (1, 2, 1.0),
    (2, 3, 1.0),
    (3, 4, 1.0),
    (4, 0, 1.0),
  ]
  let maxcut = @clarabel.solve_max_cut_sdp(5, c5_edges[:]) catch {
    e => abort("Scenario 3 failed: " + e.to_string())
  }
  println(
    "\n[Scenario 3] Graph Max-Cut Semidefinite Relaxation (PSDTriangleCone, C5)",
  )
  println(
    "  status=" +
    maxcut.status.to_string() +
    " iters=" +
    maxcut.iterations.to_string() +
    " sdp_bound=" +
    maxcut.sdp_upper_bound.to_string() +
    " rounded_cut=" +
    maxcut.rounded_cut_value.to_string(),
  )
  println("  audit:  " + maxcut.certificate.summary())

  // -----------------------------------------------------------------------
  // Scenario 4: Economics — Cobb-Douglas Resource Allocation (GenPowerCone)
  // -----------------------------------------------------------------------
  let alloc = @clarabel.solve_cobb_douglas_allocation(
    [0.4, 0.35, 0.25][:],
    [2.0, 1.5, 1.0][:],
    10.0,
  ) catch {
    e => abort("Scenario 4 failed: " + e.to_string())
  }
  println(
    "\n[Scenario 4] Cobb-Douglas Resource Allocation (GenPowerCone, 3 factors)",
  )
  println(
    "  status=" +
    alloc.status.to_string() +
    " iters=" +
    alloc.iterations.to_string() +
    " output=" +
    alloc.output_value.to_string(),
  )
  println("  audit:  " + alloc.certificate.summary())

  // -----------------------------------------------------------------------
  // Scenario 5: Control Theory — Lyapunov Stability LMI (PSDTriangleCone)
  // -----------------------------------------------------------------------
  let a_stable = [[0.0, 1.0], [-2.0, -3.0]]
  let lyap_ok = @clarabel.solve_lyapunov_lmi(a_stable[:]) catch {
    e => abort("Scenario 5A failed: " + e.to_string())
  }
  println(
    "\n[Scenario 5A] Control System Lyapunov Stability LMI (SDP, stable damped system)",
  )
  println(
    "  status=" +
    lyap_ok.status.to_string() +
    " stable=" +
    lyap_ok.is_stable.to_string() +
    " iters=" +
    lyap_ok.iterations.to_string() +
    " min_eig(P)=" +
    lyap_ok.min_p_eig.to_string() +
    " decay_rate>=" +
    lyap_ok.decay_rate_bound.to_string(),
  )
  println("  audit:  " + lyap_ok.certificate.summary())

  let a_unstable = [[0.0, 1.0], [-2.0, 0.4]]
  let lyap_bad = @clarabel.solve_lyapunov_lmi(a_unstable[:]) catch {
    e => abort("Scenario 5B failed: " + e.to_string())
  }
  println(
    "\n[Scenario 5B] Control System Lyapunov Instability Proof (SDP, negative damping)",
  )
  println(
    "  status=" +
    lyap_bad.status.to_string() +
    " stable=" +
    lyap_bad.is_stable.to_string() +
    " iters=" +
    lyap_bad.iterations.to_string() +
    " farkas_certified=" +
    lyap_bad.certificate.is_certified.to_string(),
  )
  println("  audit:  " + lyap_bad.certificate.summary())
}
