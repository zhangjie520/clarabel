///|
/// End-to-end verification tests for the 3 real-world conic optimization scenarios:
///   1. Markowitz Mean-Variance Portfolio Optimization (SOCP)
///   2. Maximum-Entropy Distribution & L2-Regularized Logistic Regression (ExponentialCone)
///   3. Goemans-Williamson Graph Max-Cut SDP Relaxation & Rounding (PSDTriangleCone)

///|
test "scenario1_markowitz_portfolio_socp" {
  // 5-asset portfolio: [US Equity, Intl Equity, Corp Bond, Treasury, Gold]
  let returns = [0.11, 0.13, 0.06, 0.035, 0.075]
  // 6 x 5 risk factor matrix (1 shared market factor + 5 idiosyncratic volatilities)
  let risk_factor = [
    [0.14, 0.17, 0.05, -0.02, 0.02],
    [0.10, 0.0, 0.0, 0.0, 0.0],
    [0.0, 0.14, 0.0, 0.0, 0.0],
    [0.0, 0.0, 0.05, 0.0, 0.0],
    [0.0, 0.0, 0.0, 0.03, 0.0],
    [0.0, 0.0, 0.0, 0.0, 0.12],
  ]

  // Solve with volatility cap 0.12 and per-asset max weight 0.45
  let res = @clarabel.solve_markowitz_portfolio(
    returns[:],
    risk_factor[:],
    risk_aversion=0.25,
    max_volatility=Some(0.12),
    max_weight=0.45,
  )
  assert_eq(res.status, @clarabel.SolverStatus::Solved)
  assert_true(res.certificate.is_certified)
  assert_true((@clarabel.vec_sum(res.weights[:]) - 1.0).abs() <= 1.0e-7)
  for w in res.weights {
    assert_true(w >= -1.0e-7 && w <= 0.45 + 1.0e-7)
  }
  assert_true(res.volatility <= 0.12 + 1.0e-7)
  assert_true(res.expected_return > 0.08)
  assert_true(res.sharpe_ratio > 0.7)

  // Higher risk aversion produces strictly lower volatility and return
  let res_low_ra = @clarabel.solve_markowitz_portfolio(
    returns[:],
    risk_factor[:],
    risk_aversion=0.2,
    max_weight=0.5,
  )
  let res_high_ra = @clarabel.solve_markowitz_portfolio(
    returns[:],
    risk_factor[:],
    risk_aversion=2.5,
    max_weight=0.5,
  )
  assert_true(res_low_ra.certificate.is_certified)
  assert_true(res_high_ra.certificate.is_certified)
  assert_true(res_high_ra.volatility < res_low_ra.volatility)
  assert_true(res_high_ra.expected_return < res_low_ra.expected_return)
}

///|
test "scenario2a_max_entropy_distribution_expcone" {
  // Unconstrained 4-state max entropy must recover uniform [0.25, 0.25, 0.25, 0.25]
  let empty_moments : Array[Array[Double]] = []
  let empty_rhs : Array[Double] = []
  let unif = @clarabel.solve_max_entropy_distribution(
    4,
    empty_moments[:],
    empty_rhs[:],
  )
  assert_eq(unif.status, @clarabel.SolverStatus::Solved)
  assert_true(unif.certificate.is_certified)
  assert_true((unif.entropy - @math.ln(4.0)).abs() <= 1.0e-7)
  for p in unif.probabilities {
    assert_true((p - 0.25).abs() <= 1.0e-4)
  }

  // Biased 5-sided die with expected value E[X] = 4.0
  // Analytical solution is Boltzmann distribution p_k = c * exp(lambda * k)
  // so consecutive ratios p_{k+1} / p_k are identical!
  let moments = [[1.0, 2.0, 3.0, 4.0, 5.0]]
  let rhs = [4.0]
  let res = @clarabel.solve_max_entropy_distribution(5, moments[:], rhs[:])
  assert_eq(res.status, @clarabel.SolverStatus::Solved)
  assert_true(res.certificate.is_certified)
  assert_true((@clarabel.vec_sum(res.probabilities[:]) - 1.0).abs() <= 1.0e-7)
  let mut mean = 0.0
  for i in 0..<5 {
    mean += (i + 1).to_double() * res.probabilities[i]
  }
  assert_true((mean - 4.0).abs() <= 1.0e-7)
  assert_true((res.entropy - 1.3440226826599).abs() <= 1.0e-6)
  let r0 = res.probabilities[1] / res.probabilities[0]
  assert_true(r0 > 1.0)
  for i in 1..<4 {
    let ri = res.probabilities[i + 1] / res.probabilities[i]
    assert_true((ri - r0).abs() <= 1.0e-3)
  }
}

///|
test "scenario2b_logistic_regression_expcone" {
  // Linearly separable 2D binary classification dataset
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
  let l2 = 0.05
  let res = @clarabel.solve_logistic_regression(
    features[:],
    labels[:],
    l2_reg=l2,
  )
  assert_eq(res.status, @clarabel.SolverStatus::Solved)
  assert_true(res.certificate.is_certified)
  assert_eq(res.train_accuracy, 1.0)
  assert_true(res.weights[0] > 0.0 && res.weights[1] > 0.0)

  // Independent first-order stationarity check: grad_w = 0, grad_b = 0
  let m = features.length()
  let mut gw0 = l2 * res.weights[0]
  let mut gw1 = l2 * res.weights[1]
  let mut gb = 0.0
  for i in 0..<m {
    let margin = labels[i] *
      (
        features[i][0] * res.weights[0] +
        features[i][1] * res.weights[1] +
        res.bias
      )
    let sig = 1.0 / (1.0 + @math.exp(margin))
    let coef = -labels[i] * sig / m.to_double()
    gw0 += coef * features[i][0]
    gw1 += coef * features[i][1]
    gb += coef
  }
  assert_true(gw0.abs() <= 1.0e-5)
  assert_true(gw1.abs() <= 1.0e-5)
  assert_true(gb.abs() <= 1.0e-5)
}

///|
test "scenario3_max_cut_sdp_relaxation_and_rounding" {
  // 1. Complete graph K4: exact SDP upper bound = 4.0, exact Max-Cut = 4.0
  let k4_edges = [
    (0, 1, 1.0),
    (0, 2, 1.0),
    (0, 3, 1.0),
    (1, 2, 1.0),
    (1, 3, 1.0),
    (2, 3, 1.0),
  ]
  let k4 = @clarabel.solve_max_cut_sdp(4, k4_edges[:])
  assert_eq(k4.status, @clarabel.SolverStatus::Solved)
  assert_true(k4.certificate.is_certified)
  assert_true((k4.sdp_upper_bound - 4.0).abs() <= 1.0e-6)
  assert_true((k4.rounded_cut_value - 4.0).abs() <= 1.0e-12)
  for i in 0..<4 {
    assert_true((k4.gram_matrix[i][i] - 1.0).abs() <= 1.0e-6)
  }

  // 2. Odd 5-cycle C5: exact GW SDP upper bound = 5*(5+sqrt(5))/8 = 4.5225424859373685,
  //    exact integer Max-Cut = 4.0
  let c5_edges = [
    (0, 1, 1.0),
    (1, 2, 1.0),
    (2, 3, 1.0),
    (3, 4, 1.0),
    (4, 0, 1.0),
  ]
  let c5 = @clarabel.solve_max_cut_sdp(5, c5_edges[:])
  let expected_c5_sdp = 5.0 * (5.0 + 5.0.sqrt()) / 8.0
  assert_eq(c5.status, @clarabel.SolverStatus::Solved)
  assert_true(c5.certificate.is_certified)
  assert_true((c5.sdp_upper_bound - expected_c5_sdp).abs() <= 1.0e-6)
  assert_true((c5.rounded_cut_value - 4.0).abs() <= 1.0e-12)

  // 3. Weighted 6-vertex prism graph
  let prism_edges = [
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
  let prism = @clarabel.solve_max_cut_sdp(6, prism_edges[:])
  assert_eq(prism.status, @clarabel.SolverStatus::Solved)
  assert_true(prism.certificate.is_certified)
  assert_true(prism.rounded_cut_value <= prism.sdp_upper_bound + 1.0e-6)
  assert_true(prism.rounded_cut_value >= 0.878 * prism.sdp_upper_bound)
}
