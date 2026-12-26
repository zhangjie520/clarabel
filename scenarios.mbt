///|
/// Complete real-world conic optimization scenarios built on top of `ProblemBuilder`
/// and independently audited by `verify_solution`:
///   1. Quantitative Finance: Markowitz Mean-Variance Portfolio Optimization (SOCP)
///   2. Information Theory & ML: Maximum-Entropy Distribution & Logistic Regression (ExponentialCone)
///   3. Graph Theory: Goemans-Williamson Max-Cut Semidefinite Relaxation & Rounding (PSDTriangleCone)
///   4. Economics: Cobb-Douglas Multi-Factor Resource Allocation (GenPowerCone)
///   5. Control Theory: Continuous-Time Lyapunov Stability LMI Verification (PSDTriangleCone)

// =========================================================================
// Scenario 1: Markowitz Mean-Variance Portfolio Optimization (SOCP)
// =========================================================================

///|
#derive(Debug)
pub(all) struct PortfolioResult {
  weights : Array[Double]
  expected_return : Double
  volatility : Double
  sharpe_ratio : Double
  status : SolverStatus
  iterations : Int32
  certificate : CertificateReport
}

///|
/// Solve the Markowitz mean-volatility portfolio optimization problem via SOCP:
///
///   maximize    mu^T w - risk_aversion * t
///   subject to  sum(w) = 1,  0 <= w_i <= max_weight
///               || risk_factor * w ||_2 <= t
///               t <= max_volatility  (if provided)
///
/// where `risk_factor` is a `k x n` factor matrix `G` such that portfolio variance is `||G w||_2^2`.
pub fn solve_markowitz_portfolio(
  expected_returns : ArrayView[Double],
  risk_factor : ArrayView[Array[Double]],
  risk_aversion~ : Double = 1.0,
  max_volatility~ : Double? = None,
  max_weight~ : Double = 1.0,
  settings~ : DefaultSettings = DefaultSettings::default(),
) -> PortfolioResult raise SolverError {
  let n = expected_returns.length()
  let k = risk_factor.length()
  if n <= 0 {
    raise SolverError::BadInputData("Portfolio requires at least one asset")
  }
  if k <= 0 {
    raise SolverError::BadInputData("risk_factor must have at least one row")
  }
  if !risk_aversion.is_finite() || risk_aversion < 0.0 {
    raise SolverError::BadInputData("risk_aversion must be finite and >= 0")
  }
  if !max_weight.is_finite() || max_weight <= 0.0 {
    raise SolverError::BadInputData("max_weight must be finite and > 0")
  }
  if max_weight * n.to_double() < 1.0 - 1.0e-12 {
    raise SolverError::BadInputData(
      "Infeasible max_weight: n * max_weight must be >= 1",
    )
  }
  for r in 0..<k {
    if risk_factor[r].length() != n {
      raise SolverError::BadInputData(
        "risk_factor row " +
        r.to_string() +
        " length must equal number of assets",
      )
    }
  }
  // Variables: x = [w_0, ..., w_{n-1}, t] where t >= ||G w||_2
  let pb = ProblemBuilder::new(n + 1)
  for i in 0..<n {
    pb.set_linear_term(i, -expected_returns[i])
  }
  pb.set_linear_term(n, risk_aversion)

  // Budget equality: sum_i w_i == 1
  let budget_terms = Array::makei(n, fn(i) { (i, 1.0) })
  pb.add_eq_constraint(budget_terms[:], 1.0)

  // Long-only & concentration bounds: 0 <= w_i <= max_weight
  for i in 0..<n {
    pb.add_box_bounds(i, Some(0.0), Some(max_weight))
  }
  match max_volatility {
    Some(cap) => {
      if !cap.is_finite() || cap <= 0.0 {
        raise SolverError::BadInputData("max_volatility must be finite and > 0")
      }
      pb.add_le_constraint([(n, 1.0)][:], cap)
    }
    None => ()
  }

  // SOC constraint: (t, G w) in SecondOrderConeT(k + 1)
  // Expressed as A_soc * x + s = 0 => s = [t, (G w)_0, ..., (G w)_{k-1}]
  let soc_rows : Array[Array[(Int32, Double)]] = []
  soc_rows.push([(n, -1.0)])
  for r in 0..<k {
    let row_terms : Array[(Int32, Double)] = []
    for j in 0..<n {
      let g = risk_factor[r][j]
      if g != 0.0 {
        row_terms.push((j, -g))
      }
    }
    soc_rows.push(row_terms)
  }
  let soc_rhs = Array::make(k + 1, 0.0)
  pb.add_cone_block(soc_rows[:], soc_rhs[:], SecondOrderConeT(k + 1))

  let (p, q, a, b, cones) = pb.build()
  let solver = DefaultSolver::new(p, q[:], a, b[:], cones[:], settings)
  solver.solve()
  let cert = verify_solution(p, q[:], a, b[:], cones[:], solver.solution)

  let weights = Array::makei(n, fn(i) { solver.solution.x[i] })
  let mut exp_ret = 0.0
  for i in 0..<n {
    exp_ret += expected_returns[i] * weights[i]
  }
  let mut var_sum = 0.0
  for r in 0..<k {
    let mut gw_r = 0.0
    for j in 0..<n {
      gw_r += risk_factor[r][j] * weights[j]
    }
    var_sum += gw_r * gw_r
  }
  let vol = var_sum.sqrt()
  let sharpe = if vol > 1.0e-12 { exp_ret / vol } else { 0.0 }
  {
    weights,
    expected_return: exp_ret,
    volatility: vol,
    sharpe_ratio: sharpe,
    status: solver.solution.status,
    iterations: solver.solution.iterations,
    certificate: cert,
  }
}

// =========================================================================
// Scenario 2A: Maximum-Entropy Distribution (ExponentialCone)
// =========================================================================

///|
#derive(Debug)
pub(all) struct MaxEntropyResult {
  probabilities : Array[Double]
  entropy : Double
  status : SolverStatus
  iterations : Int32
  certificate : CertificateReport
}

///|
/// Solve the maximum-entropy probability distribution problem via Exponential Cones:
///
///   maximize    -sum_i p_i * ln(p_i)
///   subject to  sum_i p_i = 1,  p >= 0,  moment_matrix * p = moment_rhs
///
/// Formulated using `n` exponential cones `(t_i, p_i, 1) in K_exp` <=> `t_i <= -p_i ln(p_i)`.
pub fn solve_max_entropy_distribution(
  n_states : Int32,
  moment_matrix : ArrayView[Array[Double]],
  moment_rhs : ArrayView[Double],
  settings~ : DefaultSettings = DefaultSettings::default(),
) -> MaxEntropyResult raise SolverError {
  if n_states <= 0 {
    raise SolverError::BadInputData("n_states must be positive")
  }
  if moment_matrix.length() != moment_rhs.length() {
    raise SolverError::BadInputData(
      "moment_matrix row count must match moment_rhs length",
    )
  }
  for r in 0..<moment_matrix.length() {
    if moment_matrix[r].length() != n_states {
      raise SolverError::BadInputData(
        "moment_matrix row " + r.to_string() + " length must equal n_states",
      )
    }
  }
  // Variables: x = [p_0..p_{n-1}, t_0..t_{n-1}]
  let pb = ProblemBuilder::new(2 * n_states)
  for i in 0..<n_states {
    pb.set_linear_term(n_states + i, -1.0)
  }
  // Probability simplex: sum_i p_i == 1
  let simplex_terms = Array::makei(n_states, fn(i) { (i, 1.0) })
  pb.add_eq_constraint(simplex_terms[:], 1.0)

  // Moment equalities: C p == d
  for r in 0..<moment_matrix.length() {
    let row_terms : Array[(Int32, Double)] = []
    for j in 0..<n_states {
      let v = moment_matrix[r][j]
      if v != 0.0 {
        row_terms.push((j, v))
      }
    }
    pb.add_eq_constraint(row_terms[:], moment_rhs[r])
  }

  // Exponential cones: s = [t_i, p_i, 1] in K_exp
  for i in 0..<n_states {
    pb.add_cone_block(
      [[(n_states + i, -1.0)], [(i, -1.0)], []][:],
      [0.0, 0.0, 1.0][:],
      ExponentialConeT,
    )
  }

  let (p, q, a, b, cones) = pb.build()
  let solver = DefaultSolver::new(p, q[:], a, b[:], cones[:], settings)
  solver.solve()
  let cert = verify_solution(p, q[:], a, b[:], cones[:], solver.solution)

  let probs = Array::makei(n_states, fn(i) { solver.solution.x[i] })
  let mut entropy = 0.0
  for pi in probs {
    if pi > 1.0e-15 {
      entropy -= pi * @math.ln(pi)
    }
  }
  {
    probabilities: probs,
    entropy,
    status: solver.solution.status,
    iterations: solver.solution.iterations,
    certificate: cert,
  }
}

// =========================================================================
// Scenario 2B: L2-Regularized Binary Logistic Regression (ExponentialCone)
// =========================================================================

///|
#derive(Debug)
pub(all) struct LogisticRegressionResult {
  weights : Array[Double]
  bias : Double
  loss : Double
  train_accuracy : Double
  status : SolverStatus
  iterations : Int32
  certificate : CertificateReport
}

///|
/// Fit an L2-regularized binary logistic regression model using Exponential Cones:
///
///   minimize  (1/m) * sum_{i=1}^m ln(1 + exp(-y_i * (x_i^T w + b))) + (l2_reg / 2) * ||w||_2^2
///
/// where each label `y_i` is `+1.0` or `-1.0`.
pub fn solve_logistic_regression(
  features : ArrayView[Array[Double]],
  labels : ArrayView[Double],
  l2_reg~ : Double = 0.1,
  settings~ : DefaultSettings = DefaultSettings::default(),
) -> LogisticRegressionResult raise SolverError {
  let m = features.length()
  if m <= 0 || labels.length() != m {
    raise SolverError::BadInputData(
      "features and labels must be non-empty and have equal length",
    )
  }
  let d = features[0].length()
  if d <= 0 {
    raise SolverError::BadInputData("Feature dimension must be positive")
  }
  if !l2_reg.is_finite() || l2_reg < 0.0 {
    raise SolverError::BadInputData("l2_reg must be finite and >= 0")
  }
  for i in 0..<m {
    if features[i].length() != d {
      raise SolverError::BadInputData(
        "Feature row " + i.to_string() + " length mismatch",
      )
    }
    if labels[i] != 1.0 && labels[i] != -1.0 {
      raise SolverError::BadInputData(
        "Logistic regression labels must be +1.0 or -1.0",
      )
    }
  }
  // Variables:
  //   0..d-1: w
  //   d: bias b0
  //   d+1 .. d+m: t_i (softplus upper bound)
  //   d+1+m .. d+2m: u_i
  //   d+1+2m .. d+3m: v_i
  let bias_idx = d
  let t_off = d + 1
  let u_off = t_off + m
  let v_off = u_off + m
  let nvars = v_off + m
  let pb = ProblemBuilder::new(nvars)
  if l2_reg > 0.0 {
    for j in 0..<d {
      pb.add_quad_term(j, j, l2_reg)
    }
  }
  let inv_m = 1.0 / m.to_double()
  for i in 0..<m {
    pb.set_linear_term(t_off + i, inv_m)
    // u_i + v_i <= 1
    pb.add_le_constraint([(u_off + i, 1.0), (v_off + i, 1.0)][:], 1.0)
    // Cone 1: (-t_i, 1, u_i) in K_exp
    pb.add_cone_block(
      [[(t_off + i, 1.0)], [], [(u_off + i, -1.0)]][:],
      [0.0, 1.0, 0.0][:],
      ExponentialConeT,
    )
    // Cone 2: (-y_i * (x_i^T w + b0) - t_i, 1, v_i) in K_exp
    let margin_row : Array[(Int32, Double)] = []
    let yi = labels[i]
    for j in 0..<d {
      let xij = features[i][j]
      if xij != 0.0 {
        margin_row.push((j, yi * xij))
      }
    }
    margin_row.push((bias_idx, yi))
    margin_row.push((t_off + i, 1.0))
    pb.add_cone_block(
      [margin_row, [], [(v_off + i, -1.0)]][:],
      [0.0, 1.0, 0.0][:],
      ExponentialConeT,
    )
  }

  let (p, q, a, b, cones) = pb.build()
  let solver = DefaultSolver::new(p, q[:], a, b[:], cones[:], settings)
  solver.solve()
  let cert = verify_solution(p, q[:], a, b[:], cones[:], solver.solution)

  let weights = Array::makei(d, fn(j) { solver.solution.x[j] })
  let bias = solver.solution.x[bias_idx]
  let mut correct = 0
  let mut log_loss = 0.0
  for i in 0..<m {
    let mut score = bias
    for j in 0..<d {
      score += features[i][j] * weights[j]
    }
    let margin = labels[i] * score
    if margin >= 0.0 {
      correct += 1
    }
    // Numerically stable softplus(-margin)
    if margin >= 0.0 {
      log_loss += @math.ln(1.0 + @math.exp(-margin))
    } else {
      log_loss += -margin + @math.ln(1.0 + @math.exp(margin))
    }
  }
  let mut wnorm2 = 0.0
  for wj in weights {
    wnorm2 += wj * wj
  }
  let loss = log_loss * inv_m + 0.5 * l2_reg * wnorm2
  let train_accuracy = correct.to_double() * inv_m
  {
    weights,
    bias,
    loss,
    train_accuracy,
    status: solver.solution.status,
    iterations: solver.solution.iterations,
    certificate: cert,
  }
}

// =========================================================================
// Scenario 3: Goemans-Williamson Max-Cut SDP Relaxation (PSDTriangleCone)
// =========================================================================

///|
#derive(Debug)
pub(all) struct MaxCutResult {
  sdp_upper_bound : Double
  rounded_cut_value : Double
  cut_partition : Array[Bool]
  gram_matrix : Array[Array[Double]]
  status : SolverStatus
  iterations : Int32
  certificate : CertificateReport
}

///|
fn svec_upper_index(r : Int32, c : Int32) -> Int32 {
  let (row, col) = if r <= c { (r, c) } else { (c, r) }
  col * (col + 1) / 2 + row
}

///|
fn evaluate_cut(
  edges : ArrayView[(Int32, Int32, Double)],
  part : ArrayView[Bool],
) -> Double {
  let mut total = 0.0
  for edge in edges {
    let (u, v, w) = edge
    if part[u] != part[v] {
      total += w
    }
  }
  total
}

///|
/// Deterministic hyperplane rounding on the PSD Gram matrix `X`:
/// evaluates cuts induced by every column of `X`, pairwise column differences,
/// and fixed orthogonal directions, returning the highest-weight cut found.
fn round_max_cut_gram(
  n : Int32,
  gram : Array[Array[Double]],
  edges : ArrayView[(Int32, Int32, Double)],
) -> (Double, Array[Bool]) {
  let mut best_part = Array::make(n, false)
  let mut best_val = -1.0e300
  let cand = Array::make(n, false)

  // Candidate family 1: sign of each column of X (equivalent to hyperplanes aligned with v_k)
  for k in 0..<n {
    for i in 0..<n {
      cand[i] = gram[i][k] >= 0.0
    }
    let v = evaluate_cut(edges, cand[:])
    if v > best_val {
      best_val = v
      best_part = cand.copy()
    }
  }
  // Candidate family 2: sign of pairwise differences (v_a - v_b)
  for a in 0..<n {
    for b in (a + 1)..<n {
      for i in 0..<n {
        cand[i] = gram[i][a] - gram[i][b] >= 0.0
      }
      let v = evaluate_cut(edges, cand[:])
      if v > best_val {
        best_val = v
        best_part = cand.copy()
      }
    }
  }
  // Canonicalize partition orientation so vertex 0 is false
  if n > 0 && best_part[0] {
    for i in 0..<n {
      best_part[i] = !best_part[i]
    }
  }
  (best_val, best_part)
}

///|
/// Solve the Goemans-Williamson semidefinite relaxation of Max-Cut for an undirected weighted graph:
///
///   maximize    0.5 * sum_{(u,v,w)} w * (1 - X_{uv})
///   subject to  diag(X) = 1,  X in S_+^n
///
/// Also performs deterministic hyperplane rounding on the optimal PSD Gram matrix `X`
/// to extract an integer vertex bipartition.
pub fn solve_max_cut_sdp(
  n_vertices : Int32,
  edges : ArrayView[(Int32, Int32, Double)],
  settings~ : DefaultSettings = DefaultSettings::default(),
) -> MaxCutResult raise SolverError {
  if n_vertices <= 1 {
    raise SolverError::BadInputData("Max-Cut requires at least 2 vertices")
  }
  let svec_dim = triangular_number(n_vertices)
  let pb = ProblemBuilder::new(svec_dim)
  let mut half_weight_sum = 0.0
  for edge in edges {
    let (u, v, w) = edge
    if u < 0 || u >= n_vertices || v < 0 || v >= n_vertices {
      raise SolverError::BadInputData(
        "Edge (" +
        u.to_string() +
        ", " +
        v.to_string() +
        ") vertex out of bounds",
      )
    }
    if u == v {
      raise SolverError::BadInputData(
        "Self-loop edges are not allowed in Max-Cut",
      )
    }
    if !w.is_finite() {
      raise SolverError::BadInputData("Edge weight must be finite")
    }
    half_weight_sum += 0.5 * w
    // In svec(X), entry idx(u, v) equals sqrt(2) * X_{uv},
    // so 0.5 * w * X_{uv} = (0.5 * w / sqrt(2)) * x[idx(u, v)]
    let idx = svec_upper_index(u, v)
    pb.add_linear_term(idx, 0.5 * w * FRAC_1_SQRT_2)
  }

  // Diagonal constraints: X_{ii} == 1
  for i in 0..<n_vertices {
    pb.add_eq_constraint([(svec_upper_index(i, i), 1.0)][:], 1.0)
  }

  // PSD cone: s = x in PSDTriangleConeT(n_vertices)
  let psd_rows : Array[Array[(Int32, Double)]] = Array::makei(svec_dim, fn(k) {
    [(k, -1.0)]
  })
  let psd_rhs = Array::make(svec_dim, 0.0)
  pb.add_cone_block(psd_rows[:], psd_rhs[:], PSDTriangleConeT(n_vertices))

  let (p, q, a, b, cones) = pb.build()
  let solver = DefaultSolver::new(p, q[:], a, b[:], cones[:], settings)
  solver.solve()
  let cert = verify_solution(p, q[:], a, b[:], cones[:], solver.solution)

  let gram : Array[Array[Double]] = Array::makei(n_vertices, fn(_) {
    Array::make(n_vertices, 0.0)
  })
  for col in 0..<n_vertices {
    for row in 0..<=col {
      let idx = svec_upper_index(row, col)
      let val = if row == col {
        solver.solution.x[idx]
      } else {
        solver.solution.x[idx] * FRAC_1_SQRT_2
      }
      gram[row][col] = val
      gram[col][row] = val
    }
  }
  let sdp_bound = half_weight_sum - solver.solution.obj_val
  let (rounded_val, partition) = round_max_cut_gram(n_vertices, gram, edges)
  {
    sdp_upper_bound: sdp_bound,
    rounded_cut_value: rounded_val,
    cut_partition: partition,
    gram_matrix: gram,
    status: solver.solution.status,
    iterations: solver.solution.iterations,
    certificate: cert,
  }
}

// =========================================================================
// Scenario 4: Cobb-Douglas / Geometric-Mean Resource Allocation (GenPowerCone)
// =========================================================================

///|
#derive(Debug)
pub(all) struct CobbDouglasResult {
  allocations : Array[Double]
  output_value : Double
  status : SolverStatus
  iterations : Int32
  certificate : CertificateReport
}

///|
/// Maximize Cobb-Douglas geometric-mean production `prod_i x_i^{alpha_i}`
/// subject to linear budget `sum_i unit_costs[i] * x_i <= budget` and `x_i >= 0`,
/// formulated directly with `GenPowerConeT(alpha, 1)`.
pub fn solve_cobb_douglas_allocation(
  exponents : ArrayView[Double],
  unit_costs : ArrayView[Double],
  budget : Double,
  settings~ : DefaultSettings = DefaultSettings::default(),
) -> CobbDouglasResult raise SolverError {
  let k = exponents.length()
  if k < 2 {
    raise SolverError::BadInputData(
      "Cobb-Douglas allocation requires at least 2 factors",
    )
  }
  if unit_costs.length() != k {
    raise SolverError::BadInputData(
      "unit_costs length must match exponents length",
    )
  }
  if !budget.is_finite() || budget <= 0.0 {
    raise SolverError::BadInputData("budget must be finite and positive")
  }
  let mut sum_a = 0.0
  let alpha : Array[Double] = []
  for i in 0..<k {
    let ai = exponents[i]
    let ci = unit_costs[i]
    if !ai.is_finite() || ai <= 0.0 {
      raise SolverError::BadInputData("exponents must be finite and positive")
    }
    if !ci.is_finite() || ci <= 0.0 {
      raise SolverError::BadInputData("unit_costs must be finite and positive")
    }
    sum_a += ai
    alpha.push(ai)
  }
  for i in 0..<k {
    alpha[i] /= sum_a
  }
  // Variables: x_0..x_{k-1}, t (epigraph output); minimize -t
  // s.t. (x_0, ..., x_{k-1}, t) in GenPowerConeT(alpha, 1) and cost^T x == budget
  let pb = ProblemBuilder::new(k + 1)
  pb.set_linear_term(k, -1.0)
  let gp_rows : Array[Array[(Int32, Double)]] = Array::makei(k + 1, fn(i) {
    [(i, -1.0)]
  })
  pb.add_cone_block(
    gp_rows[:],
    Array::make(k + 1, 0.0)[:],
    GenPowerConeT(alpha, 1),
  )
  let cost_terms = Array::makei(k, fn(i) { (i, unit_costs[i]) })
  pb.add_eq_constraint(cost_terms[:], budget)
  let (p, q, a, b, cones) = pb.build()
  let solver = DefaultSolver::new(p, q[:], a, b[:], cones[:], settings)
  solver.solve()
  let cert = verify_solution(p, q[:], a, b[:], cones[:], solver.solution)
  let allocs = Array::makei(k, fn(i) { solver.solution.x[i] })
  {
    allocations: allocs,
    output_value: solver.solution.x[k],
    status: solver.solution.status,
    iterations: solver.solution.iterations,
    certificate: cert,
  }
}

// =========================================================================
// Scenario 5: Control Theory — Continuous-Time Lyapunov Stability LMI (SDP)
// =========================================================================

///|
#derive(Debug)
pub(all) struct LyapunovLmiResult {
  /// Symmetric positive-definite Lyapunov energy matrix `P` (empty/zeros if unstable).
  p_matrix : Array[Array[Double]]
  /// Minimum eigenvalue of `P` (strictly positive when certified stable).
  min_p_eig : Double
  /// Maximum eigenvalue of `A^T P + P A` (strictly negative when certified stable).
  max_lyap_deriv_eig : Double
  /// Certified exponential decay-rate lower bound `-lambda_max(A^T P + P A) / (2 * lambda_max(P))`.
  decay_rate_bound : Double
  /// True iff the LMI is certified `Solved` with `P > 0` and `A^T P + P A < 0`.
  is_stable : Bool
  status : SolverStatus
  iterations : Int32
  certificate : CertificateReport
}

///|
/// Build the standard Clarabel conic representation `(P, q, A, b, cones)` for the
/// continuous-time Lyapunov stability LMI `A^T P + P A <= -Q`, `P >= min_eig * I`.
pub fn build_lyapunov_lmi_problem(
  a_sys : ArrayView[Array[Double]],
  q_weight~ : ArrayView[Array[Double]]? = None,
  min_eig~ : Double = 1.0e-3,
) -> (CscMatrix, Array[Double], CscMatrix, Array[Double], Array[SupportedConeT]) raise SolverError {
  let n = a_sys.length()
  if n <= 0 {
    raise SolverError::BadInputData(
      "Lyapunov LMI requires a non-empty square system matrix A",
    )
  }
  if !min_eig.is_finite() || min_eig <= 0.0 {
    raise SolverError::BadInputData("min_eig must be finite and positive")
  }
  for r in 0..<n {
    if a_sys[r].length() != n {
      raise SolverError::BadInputData(
        "System matrix A must be square (" +
        n.to_string() +
        "x" +
        n.to_string() +
        ")",
      )
    }
    for c in 0..<n {
      if !a_sys[r][c].is_finite() {
        raise SolverError::BadInputData(
          "System matrix A contains non-finite value",
        )
      }
    }
  }

  // Construct symmetric weighting matrix Q (default Q = I_n)
  let q_mat : Array[Array[Double]] = match q_weight {
    Some(qv) => {
      if qv.length() != n {
        raise SolverError::BadInputData(
          "q_weight dimension must match system matrix A",
        )
      }
      for r in 0..<n {
        if qv[r].length() != n {
          raise SolverError::BadInputData("q_weight must be a square matrix")
        }
        for c in 0..<n {
          if !qv[r][c].is_finite() {
            raise SolverError::BadInputData(
              "q_weight contains non-finite value",
            )
          }
          if (qv[r][c] - qv[c][r]).abs() > 1.0e-9 {
            raise SolverError::BadInputData("q_weight must be symmetric")
          }
        }
      }
      Array::makei(n, fn(r) {
        Array::makei(n, fn(c) { 0.5 * (qv[r][c] + qv[c][r]) })
      })
    }
    None =>
      Array::makei(n, fn(r) {
        Array::makei(n, fn(c) { if r == c { 1.0 } else { 0.0 } })
      })
  }

  let svec_dim = triangular_number(n)
  let pb = ProblemBuilder::new(svec_dim)

  // Objective: minimize trace(P) = sum_i P_{ii}
  for i in 0..<n {
    pb.set_linear_term(svec_upper_index(i, i), 1.0)
  }

  // Cone 1: S1 = P - min_eig * I in S_+^n  <=>  -x + s1 = -svec(min_eig * I)
  let cone1_rows : Array[Array[(Int32, Double)]] = Array::makei(svec_dim, fn(
    k,
  ) {
    [(k, -1.0)]
  })
  let cone1_rhs = Array::make(svec_dim, 0.0)
  for i in 0..<n {
    cone1_rhs[svec_upper_index(i, i)] = -min_eig
  }
  pb.add_cone_block(cone1_rows[:], cone1_rhs[:], PSDTriangleConeT(n))

  // Cone 2: S2 = -(A^T P + P A) - Q in S_+^n  <=>  svec(A^T P + P A) + s2 = -svec(Q)
  let cone2_rows : Array[Array[(Int32, Double)]] = Array::make(svec_dim, [])
  let cone2_rhs = Array::make(svec_dim, 0.0)
  for c in 0..<n {
    for r in 0..<=c {
      let row_idx = svec_upper_index(r, c)
      let out_scale = if r == c { 1.0 } else { SQRT_2 }
      cone2_rhs[row_idx] = -out_scale * q_mat[r][c]
      let coefs = Array::make(svec_dim, 0.0)
      for k in 0..<n {
        // Term 1: (A^T P)_{r, c} = sum_k A_{k, r} * P_{k, c}
        let a_kr = a_sys[k][r]
        if a_kr != 0.0 {
          let p_idx = svec_upper_index(k, c)
          let in_scale = if k == c { 1.0 } else { FRAC_1_SQRT_2 }
          coefs[p_idx] += out_scale * a_kr * in_scale
        }
        // Term 2: (P A)_{r, c} = sum_k P_{r, k} * A_{k, c}
        let a_kc = a_sys[k][c]
        if a_kc != 0.0 {
          let p_idx = svec_upper_index(r, k)
          let in_scale = if r == k { 1.0 } else { FRAC_1_SQRT_2 }
          coefs[p_idx] += out_scale * a_kc * in_scale
        }
      }
      let row_terms : Array[(Int32, Double)] = []
      for j in 0..<svec_dim {
        if coefs[j].abs() > 0.0 {
          row_terms.push((j, coefs[j]))
        }
      }
      cone2_rows[row_idx] = row_terms
    }
  }
  pb.add_cone_block(cone2_rows[:], cone2_rhs[:], PSDTriangleConeT(n))

  pb.build()
}

///|
/// Verify asymptotic (Hurwitz) stability of a continuous-time LTI dynamical system
/// `dx/dt = A x` via the Semidefinite Programming (SDP) Lyapunov Linear Matrix Inequality:
///
///   minimize    trace(P)
///   subject to  P - min_eig * I >= 0                  (PSDTriangleConeT(n))
///               -(A^T P + P A) - Q >= 0               (PSDTriangleConeT(n))
///
/// When `A` is Hurwitz stable (all eigenvalues have strictly negative real part),
/// Clarabel returns a certified positive-definite quadratic energy matrix `P = P^T > 0`
/// (matching the unique solution of `A^T P + P A = -Q` whenever `lambda_min(P) >= min_eig`)
/// proving exponential stability `||x(t)|| <= sqrt(cond(P)) exp(-decay_rate * t) ||x(0)||`.
/// When `A` is unstable or marginally stable, Clarabel returns `PrimalInfeasible` together
/// with an independently verified dual-check Farkas instability certificate.
pub fn solve_lyapunov_lmi(
  a_sys : ArrayView[Array[Double]],
  q_weight~ : ArrayView[Array[Double]]? = None,
  min_eig~ : Double = 1.0e-3,
  settings~ : DefaultSettings = DefaultSettings::default(),
) -> LyapunovLmiResult raise SolverError {
  let n = a_sys.length()
  let (p, q, a, b, cones) = build_lyapunov_lmi_problem(
    a_sys,
    q_weight~,
    min_eig~,
  )
  let solver = DefaultSolver::new(p, q[:], a, b[:], cones[:], settings)
  solver.solve()
  let cert = verify_solution(p, q[:], a, b[:], cones[:], solver.solution)

  let p_matrix : Array[Array[Double]] = Array::makei(n, fn(_) {
    Array::make(n, 0.0)
  })
  if solver.solution.status == Solved || solver.solution.status == AlmostSolved {
    for c in 0..<n {
      for r in 0..<=c {
        let idx = svec_upper_index(r, c)
        let v = if r == c {
          solver.solution.x[idx]
        } else {
          solver.solution.x[idx] * FRAC_1_SQRT_2
        }
        p_matrix[r][c] = v
        p_matrix[c][r] = v
      }
    }
    // Compute eigenvalues of P and A^T P + P A via pure-MoonBit Jacobi eigensolver
    let p_dense = DenseMat::zeros(n, n)
    let deriv_dense = DenseMat::zeros(n, n)
    for r in 0..<n {
      for c in 0..<n {
        p_dense.set(r, c, p_matrix[r][c])
        let mut d_rc = 0.0
        for k in 0..<n {
          d_rc += a_sys[k][r] * p_matrix[k][c] + p_matrix[r][k] * a_sys[k][c]
        }
        deriv_dense.set(r, c, d_rc)
      }
    }
    // Symmetrize deriv_dense cleanly before eigendecomposition
    for r in 0..<n {
      for c in (r + 1)..<n {
        let sym = 0.5 * (deriv_dense.get(r, c) + deriv_dense.get(c, r))
        deriv_dense.set(r, c, sym)
        deriv_dense.set(c, r, sym)
      }
    }
    let eig_p = DenseEig::new(n)
    eig_p.eigvals(p_dense)
    let min_p_eig = eig_p.lambda[0]
    let max_p_eig = eig_p.lambda[n - 1]
    let eig_d = DenseEig::new(n)
    eig_d.eigvals(deriv_dense)
    let max_lyap_deriv_eig = eig_d.lambda[n - 1]
    let decay_rate = if max_p_eig > 1.0e-12 && max_lyap_deriv_eig < 0.0 {
      -max_lyap_deriv_eig / (2.0 * max_p_eig)
    } else {
      0.0
    }
    let is_stable = solver.solution.status == Solved &&
      cert.is_certified &&
      min_p_eig > 0.0 &&
      max_lyap_deriv_eig < 0.0
    {
      p_matrix,
      min_p_eig,
      max_lyap_deriv_eig,
      decay_rate_bound: decay_rate,
      is_stable,
      status: solver.solution.status,
      iterations: solver.solution.iterations,
      certificate: cert,
    }
  } else {
    {
      p_matrix,
      min_p_eig: @double.not_a_number,
      max_lyap_deriv_eig: @double.not_a_number,
      decay_rate_bound: 0.0,
      is_stable: false,
      status: solver.solution.status,
      iterations: solver.solution.iterations,
      certificate: cert,
    }
  }
}
