///|
/// Top-level Clarabel DefaultSolver, homogeneous self-dual interior-point loop,
/// convergence checkpointing, callbacks, and hot data updating.

///|
/// Specification for hot-updating sparse matrix `P` or `A` without symbolic refactorization.
pub(all) enum MatrixUpdate {
  Mat(CscMatrix)
  Vec(Array[Double])
  Partial(Array[Int32], Array[Double])
  NoOp
}

///|
/// Specification for hot-updating dense vector `q` or `b` in place.
pub(all) enum VectorUpdate {
  Full(Array[Double])
  Partial(Array[Int32], Array[Double])
  NoOp
}

///|
/// Main homogeneous self-dual primal-dual interior-point solver for convex conic
/// quadratic programs: `min 0.5 x^T P x + q^T x  s.t.  A x + s = b, s in K`.
pub struct DefaultSolver {
  data : DefaultProblemData
  variables : DefaultVariables
  info : DefaultInfo
  solution : DefaultSolution
  priv residuals : DefaultResiduals
  priv kktsystem : DefaultKKTSystem
  priv cones : CompositeCone
  priv step_lhs : DefaultVariables
  priv step_rhs : DefaultVariables
  priv prev_vars : DefaultVariables
  priv mut settings : DefaultSettings
  priv mut callback : ((DefaultInfo) -> Bool)?
}

///|
fn check_dimensions(
  p : CscMatrix,
  q : ArrayView[Double],
  a : CscMatrix,
  b : ArrayView[Double],
  cone_types : ArrayView[SupportedConeT],
) -> Unit raise SolverError {
  p.check_format() catch {
    _ => raise SolverError::BadInputData("P has invalid CSC format")
  }
  a.check_format() catch {
    _ => raise SolverError::BadInputData("A has invalid CSC format")
  }
  let m = b.length()
  let n = q.length()
  let mut p_cone_vars = 0
  for c in cone_types {
    match c {
      ZeroConeT(d)
      | NonnegativeConeT(d)
      | SecondOrderConeT(d)
      | PSDTriangleConeT(d) =>
        if d < 0 {
          raise SolverError::BadInputData("Cone dimension cannot be negative")
        }
      PowerConeT(alpha) =>
        if alpha <= 0.0 || alpha >= 1.0 {
          raise SolverError::BadInputData("PowerCone alpha must be in (0, 1)")
        }
      GenPowerConeT(alpha, dim2) => {
        if alpha.length() == 0 || dim2 <= 0 {
          raise SolverError::BadInputData(
            "GenPowerCone dimensions must be positive",
          )
        }
        let mut asum = 0.0
        for ai in alpha {
          if ai <= 0.0 {
            raise SolverError::BadInputData(
              "GenPowerCone alpha entries must be positive",
            )
          }
          asum += ai
        }
        if (asum - 1.0).abs() > 1.0e-8 {
          raise SolverError::BadInputData(
            "GenPowerCone alpha entries must sum to 1",
          )
        }
      }
      ExponentialConeT => ()
    }
    p_cone_vars += c.nvars()
  }
  if m != a.nrows() {
    raise SolverError::BadInputData("A and b incompatible dimensions")
  }
  if p_cone_vars != m {
    raise SolverError::BadInputData(
      "Constraint dimensions inconsistent with size of cones",
    )
  }
  if n != a.ncols() {
    raise SolverError::BadInputData("A and q incompatible dimensions")
  }
  if n != p.ncols() {
    raise SolverError::BadInputData("P and q incompatible dimensions")
  }
  if !p.is_square() {
    raise SolverError::BadInputData("P not square")
  }
}

///|
/// Construct a `DefaultSolver` for `min 0.5 x^T P x + q^T x  s.t.  A x + s = b, s in K`.
/// Runs dimension validation, optional presolve and chordal SDP decomposition, Ruiz
/// equilibration, and one-time AMD + symbolic QDLDL KKT factorization.
pub fn DefaultSolver::new(
  p : CscMatrix,
  q : ArrayView[Double],
  a : CscMatrix,
  b : ArrayView[Double],
  cones : ArrayView[SupportedConeT],
  settings : DefaultSettings,
) -> DefaultSolver raise SolverError {
  check_dimensions(p, q, a, b, cones)
  settings.validate()
  let settings_copy = settings.copy()
  let info = DefaultInfo::new()
  let solution = DefaultSolution::new(a.ncols(), a.nrows())
  let data = DefaultProblemData::new(p, q, a, b, cones, settings_copy)
  // Int64 memory-budget guard for explicit-Kronecker DirectLDL PSD blocks
  // (SchurPSD backend is matrix-free and already verified against SCHUR_MAX_MEMORY_BYTES).
  if !data.use_schur_psd {
    check_direct_psd_memory_budget(data.cones[:])
  }
  let composite_cones = CompositeCone::new_with_settings(
    data.cones[:],
    settings_copy,
    matrix_free_psd=data.use_schur_psd,
  )
  if composite_cones.numel != data.m {
    raise SolverError::BadInputData(
      "Internal cone dimension mismatch after presolve",
    )
  }
  let variables = DefaultVariables::new(data.n, data.m)
  let residuals = DefaultResiduals::new(data.n, data.m)
  data.equilibrate(composite_cones, settings_copy)
  let kktsystem = DefaultKKTSystem::new(
    data.p,
    data.a,
    composite_cones,
    settings_copy,
    data.use_schur_psd,
  )
  info.linsolver_threads = 1
  info.linsolver_nnzA = kktsystem.nnza()
  info.linsolver_nnzL = kktsystem.nnzl()
  let step_lhs = DefaultVariables::new(data.n, data.m)
  let step_rhs = DefaultVariables::new(data.n, data.m)
  let prev_vars = DefaultVariables::new(data.n, data.m)
  {
    data,
    variables,
    info,
    solution,
    residuals,
    kktsystem,
    cones: composite_cones,
    step_lhs,
    step_rhs,
    prev_vars,
    settings: settings_copy,
    callback: None,
  }
}

///|
pub fn DefaultSolver::settings(self : DefaultSolver) -> DefaultSettings {
  self.settings
}

///|
pub fn DefaultSolver::update_settings(
  self : DefaultSolver,
  settings : DefaultSettings,
) -> Unit raise SolverError {
  settings.validate_as_update(self.settings)
  self.settings = settings.copy()
  self.kktsystem.invalidate_init_cache()
}

///|
pub fn DefaultSolver::set_termination_callback(
  self : DefaultSolver,
  callback : (DefaultInfo) -> Bool,
) -> Unit {
  self.callback = Some(callback)
}

///|
pub fn DefaultSolver::unset_termination_callback(self : DefaultSolver) -> Unit {
  self.callback = None
}

///|
fn DefaultSolver::default_start(
  self : DefaultSolver,
  budget~ : TimeBudget = TimeBudget::unlimited(),
) -> Bool {
  if budget.is_expired() {
    return false
  }
  if self.cones.symmetric {
    self.cones.set_identity_scaling()
    if !self.kktsystem.update_for_initial_point(
        self.cones,
        self.settings,
        budget~,
      ) ||
      budget.is_expired() {
      return false
    }
    if !self.kktsystem.solve_initial_point(
        self.data.p,
        self.data.q,
        self.data.b,
        self.variables.x,
        self.variables.s,
        self.variables.z,
        self.cones,
        self.settings,
        budget~,
      ) ||
      budget.is_expired() {
      return false
    }
    self.variables.symmetric_initialization(self.cones, budget~)
    !budget.is_expired()
  } else {
    self.variables.unit_initialization(self.cones)
    !budget.is_expired()
  }
}

///|
fn DefaultSolver::backtrack_step_to_barrier(
  self : DefaultSolver,
  alpha_init : Double,
) -> Double {
  let step = self.settings.linesearch_backtrack_step
  let mut alpha = alpha_init
  for _ in 0..<50 {
    let bval = self.variables.barrier(self.step_lhs, alpha, self.cones)
    if bval < 1.0 {
      return alpha
    } else {
      alpha *= step
    }
  }
  alpha
}

///|
fn DefaultSolver::get_step_length(
  self : DefaultSolver,
  step_direction : StepDirection,
  scaling : ScalingStrategy,
  budget~ : TimeBudget = TimeBudget::unlimited(),
) -> Double {
  let mut alpha = self.variables.calc_step_length(
    self.step_lhs,
    self.cones,
    self.settings,
    step_direction,
    budget~,
  )
  if budget.is_expired() {
    return 0.0
  }
  if !self.cones.symmetric && step_direction == Combined && scaling == Dual {
    alpha = self.backtrack_step_to_barrier(alpha)
  }
  alpha
}

///|
fn DefaultSolver::strategy_checkpoint_insufficient_progress(
  self : DefaultSolver,
  scaling : ScalingStrategy,
) -> StrategyCheckpoint {
  if self.info.status != InsufficientProgress {
    NoUpdate
  } else {
    self.info.reset_to_prev_iterate(self.variables, self.prev_vars)
    if !self.cones.symmetric && scaling == PrimalDual {
      self.info.status = Unsolved
      Update(Dual)
    } else {
      Fail
    }
  }
}

///|
fn DefaultSolver::strategy_checkpoint_numerical_error(
  self : DefaultSolver,
  is_kkt_solve_success : Bool,
  scaling : ScalingStrategy,
) -> StrategyCheckpoint {
  if is_kkt_solve_success {
    NoUpdate
  } else if !self.cones.symmetric && scaling == PrimalDual {
    Update(Dual)
  } else {
    self.info.status = NumericalError
    Fail
  }
}

///|
fn DefaultSolver::strategy_checkpoint_small_step(
  self : DefaultSolver,
  alpha : Double,
  scaling : ScalingStrategy,
) -> StrategyCheckpoint {
  if !self.cones.symmetric &&
    scaling == PrimalDual &&
    alpha < self.settings.min_switch_step_length {
    Update(Dual)
  } else if alpha <= @cmp.maximum(0.0, self.settings.min_terminate_step_length) {
    self.info.status = InsufficientProgress
    Fail
  } else {
    NoUpdate
  }
}

///|
fn DefaultSolver::strategy_checkpoint_is_scaling_success(
  self : DefaultSolver,
  is_scaling_success : Bool,
) -> StrategyCheckpoint {
  if is_scaling_success {
    NoUpdate
  } else {
    self.info.status = NumericalError
    Fail
  }
}

///|
/// Compute unscaled operator-normalized & DIMACS-2-norm worst residual directly
/// from already-computed HSDE residual vectors (O(m + n), zero extra SpMVs).
fn DefaultSolver::strict_sdp_polish_metric(self : DefaultSolver) -> Double {
  let tauinv = 1.0 / self.variables.tau
  let cinv = 1.0 / self.data.equilibration.c
  let dinv = self.data.equilibration.dinv
  let einv = self.data.equilibration.einv
  let n = self.data.n
  let m = self.data.m
  // Primal unscaled: rz_u = (rz * einv) * tauinv, b_u = b * einv, s_u = s * einv * tauinv
  let mut rp_inf = 0.0
  let mut rp_sq = 0.0
  let mut b_inf = 0.0
  let mut b_sq = 0.0
  let mut s_inf = 0.0
  let mut ax_inf = 0.0
  let rz = self.residuals.rz
  let rz_inf = self.residuals.rz_inf
  let b = self.data.b
  let s = self.variables.s
  for i in 0..<m {
    let ei = einv[i]
    let rzi = (rz[i] * ei * tauinv).abs()
    if rzi > rp_inf {
      rp_inf = rzi
    }
    rp_sq += rzi * rzi
    let bi = (b[i] * ei).abs()
    if bi > b_inf {
      b_inf = bi
    }
    b_sq += bi * bi
    let si = (s[i] * ei * tauinv).abs()
    if si > s_inf {
      s_inf = si
    }
    let axi = ((rz_inf[i] - s[i]) * ei * tauinv).abs()
    if axi > ax_inf {
      ax_inf = axi
    }
  }
  let p_denom = @cmp.maximum(
    1.0,
    @cmp.maximum(b_inf, @cmp.maximum(s_inf, ax_inf)),
  )
  let true_rp = rp_inf / p_denom
  let dimacs_p = rp_sq.sqrt() / (1.0 + b_sq.sqrt())

  // Dual unscaled: rx_u = (rx * dinv) * tauinv * cinv, q_u = q * dinv * cinv, atz_u = -rx_inf * dinv * tauinv * cinv
  let mut rd_inf = 0.0
  let mut rd_sq = 0.0
  let mut q_inf = 0.0
  let mut q_sq = 0.0
  let mut px_inf = 0.0
  let mut atz_inf = 0.0
  let rx = self.residuals.rx
  let rx_inf = self.residuals.rx_inf
  let px = self.residuals.px
  let q = self.data.q
  for j in 0..<n {
    let dj = dinv[j] * cinv
    let rxj = (rx[j] * dj * tauinv).abs()
    if rxj > rd_inf {
      rd_inf = rxj
    }
    rd_sq += rxj * rxj
    let qj = (q[j] * dj).abs()
    if qj > q_inf {
      q_inf = qj
    }
    q_sq += qj * qj
    let pxj = (px[j] * dj * tauinv).abs()
    if pxj > px_inf {
      px_inf = pxj
    }
    let atzj = (rx_inf[j] * dj * tauinv).abs()
    if atzj > atz_inf {
      atz_inf = atzj
    }
  }
  let d_denom = @cmp.maximum(
    1.0,
    @cmp.maximum(q_inf, @cmp.maximum(px_inf, atz_inf)),
  )
  let true_rd = rd_inf / d_denom
  let dimacs_d = rd_sq.sqrt() / (1.0 + q_sq.sqrt())
  @cmp.maximum(@cmp.maximum(true_rp, true_rd), @cmp.maximum(dimacs_p, dimacs_d))
}

///|
/// Execute the homogeneous self-dual interior-point algorithm and populate `self.solution`.
pub fn DefaultSolver::solve(self : DefaultSolver) -> Unit {
  let mut iter = 0
  let mut sigma = 1.0
  let mut alpha = 0.0
  let mut mu = 0.0
  let solve_start = @bench.monotonic_clock_start()
  let budget = TimeBudget::from_seconds(solve_start, self.settings.time_limit)
  self.info.reset()
  if self.settings.time_limit <= 0.0 || budget.is_expired() {
    self.info.status = MaxTime
    self.info.solve_time = @bench.monotonic_clock_end(solve_start) * 1.0e-6
    self.solution.post_process(
      self.data,
      self.variables,
      self.info,
      self.settings,
    )
    self.solution.solve_time = self.info.solve_time
    return
  }
  let started_ok = self.default_start(budget~)
  if !started_ok && budget.is_expired() {
    self.residuals.update(self.variables, self.data)
    self.info.update(self.data, self.variables, self.residuals, solve_start)
    self.info.status = MaxTime
    self.info.post_process(self.residuals, self.settings)
    self.solution.post_process(
      self.data,
      self.variables,
      self.info,
      self.settings,
    )
    self.info.solve_time = @bench.monotonic_clock_end(solve_start) * 1.0e-6
    self.solution.solve_time = self.info.solve_time
    return
  }
  let mut scaling = if self.cones.allows_pd { PrimalDual } else { Dual }
  let tau_ref : Ref[Double] = { val: 0.0, }
  let kappa_ref : Ref[Double] = { val: 0.0, }
  // Zero-risk post-convergence polish state for PSD problems whose unscaled
  // operator/DIMACS residual lags behind Clarabel's heuristic stopping denominator.
  let mut polishing = false
  let mut polish_steps = 0
  let mut best_polish_metric = @double.infinity
  let best_polish_vars = DefaultVariables::new(self.data.n, self.data.m)
  let mut best_polish_cost_p = 0.0
  let mut best_polish_cost_d = 0.0
  let mut best_polish_rp = 0.0
  let mut best_polish_rd = 0.0
  let mut best_polish_ga = 0.0
  let mut best_polish_gr = 0.0
  let mut best_polish_iter = 0
  let mut best_polish_mu = 0.0
  while true {
    self.residuals.update(self.variables, self.data)
    mu = self.variables.calc_mu(self.residuals, self.cones)
    self.info.save_scalars(mu, alpha, sigma, iter)
    self.info.update(self.data, self.variables, self.residuals, solve_start)
    self.info.record_status(self.settings)
    match self.callback {
      Some(cb) =>
        if cb(self.info) {
          self.info.status = CallbackTerminated
          break
        }
      None => ()
    }
    if polishing {
      let cur_m = self.strict_sdp_polish_metric()
      let still_ok = self.info.is_solved(
        self.settings.tol_gap_abs * 10.0,
        self.settings.tol_gap_rel * 10.0,
        self.settings.tol_feas * 10.0,
      )
      if cur_m.is_finite() && still_ok && cur_m < best_polish_metric {
        best_polish_metric = cur_m
        best_polish_vars.copy_from(self.variables)
        best_polish_cost_p = self.info.cost_primal
        best_polish_cost_d = self.info.cost_dual
        best_polish_rp = self.info.res_primal
        best_polish_rd = self.info.res_dual
        best_polish_ga = self.info.gap_abs
        best_polish_gr = self.info.gap_rel
        best_polish_iter = iter
        best_polish_mu = mu
      }
      if best_polish_metric <= self.settings.tol_feas ||
        polish_steps >= 8 ||
        iter >= self.settings.max_iter ||
        self.info.solve_time >= self.settings.time_limit ||
        budget.is_expired() ||
        !cur_m.is_finite() ||
        cur_m > best_polish_metric * 4.0 {
        self.variables.copy_from(best_polish_vars)
        self.info.cost_primal = best_polish_cost_p
        self.info.cost_dual = best_polish_cost_d
        self.info.res_primal = best_polish_rp
        self.info.res_dual = best_polish_rd
        self.info.gap_abs = best_polish_ga
        self.info.gap_rel = best_polish_gr
        self.info.iterations = best_polish_iter
        self.info.mu = best_polish_mu
        self.info.status = Solved
        break
      }
      polish_steps += 1
    } else {
      let is_done = self.info.check_termination(
        self.residuals,
        self.settings,
        iter,
      )
      if !is_done && budget.is_expired() {
        self.info.status = MaxTime
        break
      }
      if is_done {
        if self.cones.has_psd &&
          self.info.status == Solved &&
          iter < self.settings.max_iter &&
          self.info.solve_time < self.settings.time_limit * 0.85 {
          let cur_m = self.strict_sdp_polish_metric()
          // Trigger zero-risk polish when unscaled operator/DIMACS residual lags > 10x behind tol_feas
          if cur_m.is_finite() && cur_m > self.settings.tol_feas * 10.0 {
            polishing = true
            polish_steps = 1
            best_polish_metric = cur_m
            best_polish_vars.copy_from(self.variables)
            best_polish_cost_p = self.info.cost_primal
            best_polish_cost_d = self.info.cost_dual
            best_polish_rp = self.info.res_primal
            best_polish_rd = self.info.res_dual
            best_polish_ga = self.info.gap_abs
            best_polish_gr = self.info.gap_rel
            best_polish_iter = iter
            best_polish_mu = mu
            self.info.status = Unsolved
          } else {
            break
          }
        } else {
          match self.strategy_checkpoint_insufficient_progress(scaling) {
            NoUpdate | Fail => break
            Update(s) => {
              scaling = s
              continue
            }
          }
        }
      }
    }
    let is_scaling_success = self.variables.scale_cones(
      self.cones,
      mu,
      scaling,
      budget~,
    )
    if budget.is_expired() {
      alpha = 0.0
      if polishing {
        self.variables.copy_from(best_polish_vars)
        self.info.cost_primal = best_polish_cost_p
        self.info.cost_dual = best_polish_cost_d
        self.info.res_primal = best_polish_rp
        self.info.res_dual = best_polish_rd
        self.info.gap_abs = best_polish_ga
        self.info.gap_rel = best_polish_gr
        self.info.iterations = best_polish_iter
        self.info.mu = best_polish_mu
        self.info.status = Solved
      } else {
        self.info.status = MaxTime
      }
      break
    }
    match self.strategy_checkpoint_is_scaling_success(is_scaling_success) {
      Fail => {
        if polishing {
          self.variables.copy_from(best_polish_vars)
          self.info.cost_primal = best_polish_cost_p
          self.info.cost_dual = best_polish_cost_d
          self.info.res_primal = best_polish_rp
          self.info.res_dual = best_polish_rd
          self.info.gap_abs = best_polish_ga
          self.info.gap_rel = best_polish_gr
          self.info.iterations = best_polish_iter
          self.info.mu = best_polish_mu
          self.info.status = Solved
        }
        break
      }
      NoUpdate => ()
      Update(_) => abort("unreachable")
    }
    iter += 1
    let mut is_kkt_solve_success = self.kktsystem.update(
      self.data.p,
      self.data.q,
      self.data.b,
      self.cones,
      self.settings,
      budget~,
    )
    if budget.is_expired() {
      iter -= 1
      alpha = 0.0
      if polishing {
        self.variables.copy_from(best_polish_vars)
        self.info.cost_primal = best_polish_cost_p
        self.info.cost_dual = best_polish_cost_d
        self.info.res_primal = best_polish_rp
        self.info.res_dual = best_polish_rd
        self.info.gap_abs = best_polish_ga
        self.info.gap_rel = best_polish_gr
        self.info.iterations = best_polish_iter
        self.info.mu = best_polish_mu
        self.info.status = Solved
      } else {
        self.info.status = MaxTime
      }
      break
    }
    self.step_rhs.affine_step_rhs(self.residuals, self.variables, self.cones)
    tau_ref.val = self.step_lhs.tau
    kappa_ref.val = self.step_lhs.kappa
    is_kkt_solve_success = is_kkt_solve_success &&
      self.kktsystem.solve_step(
        self.step_lhs.x,
        self.step_lhs.s,
        self.step_lhs.z,
        tau_ref,
        kappa_ref,
        self.step_rhs.x,
        self.step_rhs.s,
        self.step_rhs.z,
        self.step_rhs.tau,
        self.step_rhs.kappa,
        self.data.p,
        self.data.q,
        self.data.b,
        self.variables.x,
        self.variables.s,
        self.variables.z,
        self.variables.tau,
        self.variables.kappa,
        self.cones,
        Affine,
        self.settings,
        budget~,
      )
    self.step_lhs.tau = tau_ref.val
    self.step_lhs.kappa = kappa_ref.val
    if budget.is_expired() {
      iter -= 1
      alpha = 0.0
      if polishing {
        self.variables.copy_from(best_polish_vars)
        self.info.cost_primal = best_polish_cost_p
        self.info.cost_dual = best_polish_cost_d
        self.info.res_primal = best_polish_rp
        self.info.res_dual = best_polish_rd
        self.info.gap_abs = best_polish_ga
        self.info.gap_rel = best_polish_gr
        self.info.iterations = best_polish_iter
        self.info.mu = best_polish_mu
        self.info.status = Solved
      } else {
        self.info.status = MaxTime
      }
      break
    }
    if is_kkt_solve_success {
      alpha = self.get_step_length(Affine, scaling, budget~)
      if budget.is_expired() {
        iter -= 1
        alpha = 0.0
        if polishing {
          self.variables.copy_from(best_polish_vars)
          self.info.cost_primal = best_polish_cost_p
          self.info.cost_dual = best_polish_cost_d
          self.info.res_primal = best_polish_rp
          self.info.res_dual = best_polish_rd
          self.info.gap_abs = best_polish_ga
          self.info.gap_rel = best_polish_gr
          self.info.iterations = best_polish_iter
          self.info.mu = best_polish_mu
          self.info.status = Solved
        } else {
          self.info.status = MaxTime
        }
        break
      }
      let one_m_alpha = 1.0 - alpha
      sigma = one_m_alpha * one_m_alpha * one_m_alpha
      let m = if iter > 1 { 1.0 } else { alpha }
      self.step_rhs.combined_step_rhs(
        self.residuals,
        self.variables,
        self.cones,
        self.step_lhs,
        sigma,
        mu,
        m,
      )
      tau_ref.val = self.step_lhs.tau
      kappa_ref.val = self.step_lhs.kappa
      is_kkt_solve_success = self.kktsystem.solve_step(
        self.step_lhs.x,
        self.step_lhs.s,
        self.step_lhs.z,
        tau_ref,
        kappa_ref,
        self.step_rhs.x,
        self.step_rhs.s,
        self.step_rhs.z,
        self.step_rhs.tau,
        self.step_rhs.kappa,
        self.data.p,
        self.data.q,
        self.data.b,
        self.variables.x,
        self.variables.s,
        self.variables.z,
        self.variables.tau,
        self.variables.kappa,
        self.cones,
        Combined,
        self.settings,
        budget~,
      )
      self.step_lhs.tau = tau_ref.val
      self.step_lhs.kappa = kappa_ref.val
      if budget.is_expired() {
        iter -= 1
        alpha = 0.0
        if polishing {
          self.variables.copy_from(best_polish_vars)
          self.info.cost_primal = best_polish_cost_p
          self.info.cost_dual = best_polish_cost_d
          self.info.res_primal = best_polish_rp
          self.info.res_dual = best_polish_rd
          self.info.gap_abs = best_polish_ga
          self.info.gap_rel = best_polish_gr
          self.info.iterations = best_polish_iter
          self.info.mu = best_polish_mu
          self.info.status = Solved
        } else {
          self.info.status = MaxTime
        }
        break
      }
    }
    match
      self.strategy_checkpoint_numerical_error(is_kkt_solve_success, scaling) {
      NoUpdate => ()
      Update(s) => {
        alpha = 0.0
        scaling = s
        continue
      }
      Fail => {
        alpha = 0.0
        if polishing {
          self.variables.copy_from(best_polish_vars)
          self.info.cost_primal = best_polish_cost_p
          self.info.cost_dual = best_polish_cost_d
          self.info.res_primal = best_polish_rp
          self.info.res_dual = best_polish_rd
          self.info.gap_abs = best_polish_ga
          self.info.gap_rel = best_polish_gr
          self.info.iterations = best_polish_iter
          self.info.mu = best_polish_mu
          self.info.status = Solved
        }
        break
      }
    }
    alpha = self.get_step_length(Combined, scaling, budget~)
    if budget.is_expired() {
      iter -= 1
      alpha = 0.0
      if polishing {
        self.variables.copy_from(best_polish_vars)
        self.info.cost_primal = best_polish_cost_p
        self.info.cost_dual = best_polish_cost_d
        self.info.res_primal = best_polish_rp
        self.info.res_dual = best_polish_rd
        self.info.gap_abs = best_polish_ga
        self.info.gap_rel = best_polish_gr
        self.info.iterations = best_polish_iter
        self.info.mu = best_polish_mu
        self.info.status = Solved
      } else {
        self.info.status = MaxTime
      }
      break
    }
    match self.strategy_checkpoint_small_step(alpha, scaling) {
      NoUpdate => ()
      Update(s) => {
        alpha = 0.0
        scaling = s
        continue
      }
      Fail => {
        alpha = 0.0
        if polishing {
          self.variables.copy_from(best_polish_vars)
          self.info.cost_primal = best_polish_cost_p
          self.info.cost_dual = best_polish_cost_d
          self.info.res_primal = best_polish_rp
          self.info.res_dual = best_polish_rd
          self.info.gap_abs = best_polish_ga
          self.info.gap_rel = best_polish_gr
          self.info.iterations = best_polish_iter
          self.info.mu = best_polish_mu
          self.info.status = Solved
        }
        break
      }
    }
    self.info.save_prev_iterate(self.variables, self.prev_vars)
    self.variables.add_step(self.step_lhs, alpha)
  }
  if alpha == 0.0 && !polishing {
    self.info.save_scalars(mu, alpha, sigma, iter)
    self.info.record_status(self.settings)
  }
  self.info.post_process(self.residuals, self.settings)
  self.solution.post_process(
    self.data,
    self.variables,
    self.info,
    self.settings,
  )
  self.info.solve_time = @bench.monotonic_clock_end(solve_start) * 1.0e-6
  self.solution.solve_time = self.info.solve_time
}

///|
/// Return read-only summary statistics about sparse SDP chordal decomposition
/// applied when constructing this solver.
pub fn DefaultSolver::chordal_summary(self : DefaultSolver) -> ChordalSummary {
  match self.data.chordal_info {
    Some(ci) => ci.summary(self.data.n, self.data.m)
    None => {
      let mut psd_cnt = 0
      for c in self.data.cones {
        match c {
          PSDTriangleConeT(_) => psd_cnt += 1
          _ => ()
        }
      }
      {
        is_decomposed: false,
        init_psd_cones: psd_cnt,
        decomposable_psd_cones: 0,
        premerge_psd_cones: psd_cnt,
        final_psd_cones: psd_cnt,
        original_n: self.data.n,
        original_m: self.data.m,
        decomposed_n: self.data.n,
        decomposed_m: self.data.m,
        clique_dims: [],
      }
    }
  }
}

///|
fn DefaultSolver::check_data_update_allowed(
  self : DefaultSolver,
) -> Unit raise DataUpdateError {
  if self.data.is_presolved() {
    raise DataUpdateError::PresolveIsActive
  }
  if self.data.is_chordal_decomposed() {
    raise DataUpdateError::ChordalDecompositionIsActive
  }
  if self.data.is_dropped_zeros() {
    raise DataUpdateError::DroppedStructuralZeros
  }
}

///|
/// Return `true` if in-place parametric data updates (`update_P`, `update_A`, `update_q`, `update_b`)
/// are supported on this solver instance (requires presolve, structural zero-dropping, and chordal
/// decomposition to be inactive).
pub fn DefaultSolver::is_data_update_allowed(self : DefaultSolver) -> Bool {
  !self.data.is_presolved() &&
  !self.data.is_chordal_decomposed() &&
  !self.data.is_dropped_zeros()
}

///|
fn update_matrix_from_slice(
  values : ArrayView[Double],
  m : CscMatrix,
  lscale : ArrayView[Double],
  rscale : ArrayView[Double],
  cscale : Double?,
) -> Unit raise DataUpdateError {
  if values.length() == 0 {
    return
  }
  if values.length() != m.nzval.length() {
    raise DataUpdateError::BadFormat(SparseFormatError::IncompatibleDimension)
  }
  for i in 0..<values.length() {
    m.nzval[i] = values[i]
  }
  m.lrscale(lscale, rscale)
  match cscale {
    Some(c) => m.scale(c)
    None => ()
  }
}

///|
fn update_matrix_partial_impl(
  indices : ArrayView[Int32],
  values : ArrayView[Double],
  m : CscMatrix,
  lscale : ArrayView[Double],
  rscale : ArrayView[Double],
  cscale : Double?,
) -> Unit raise DataUpdateError {
  if indices.length() != values.length() {
    raise DataUpdateError::BadFormat(SparseFormatError::IncompatibleDimension)
  }
  for k in 0..<indices.length() {
    let idx = indices[k]
    if idx < 0 || idx >= m.nzval.length() {
      raise DataUpdateError::BadFormat(SparseFormatError::IncompatibleDimension)
    }
    let (row, col) = m.index_to_coord(idx)
    let scaled = lscale[row] * rscale[col] * values[k]
    m.nzval[idx] = match cscale {
      Some(c) => scaled * c
      None => scaled
    }
  }
}

///|
pub fn DefaultSolver::update_P(
  self : DefaultSolver,
  p : CscMatrix,
) -> Unit raise DataUpdateError {
  self.check_data_update_allowed()
  p.check_equal_sparsity(self.data.p) catch {
    e => raise DataUpdateError::BadFormat(e)
  }
  let d = self.data.equilibration.d
  let c = self.data.equilibration.c
  update_matrix_from_slice(p.nzval[:], self.data.p, d[:], d[:], Some(c))
  self.kktsystem.update_P(self.data.p)
}

///|
pub fn DefaultSolver::update_P_vec(
  self : DefaultSolver,
  values : ArrayView[Double],
) -> Unit raise DataUpdateError {
  self.check_data_update_allowed()
  if values.length() == 0 {
    return
  }
  let d = self.data.equilibration.d
  let c = self.data.equilibration.c
  update_matrix_from_slice(values, self.data.p, d[:], d[:], Some(c))
  self.kktsystem.update_P(self.data.p)
}

///|
pub fn DefaultSolver::update_P_partial(
  self : DefaultSolver,
  indices : ArrayView[Int32],
  values : ArrayView[Double],
) -> Unit raise DataUpdateError {
  self.check_data_update_allowed()
  if indices.length() == 0 && values.length() == 0 {
    return
  }
  let d = self.data.equilibration.d
  let c = self.data.equilibration.c
  update_matrix_partial_impl(indices, values, self.data.p, d[:], d[:], Some(c))
  self.kktsystem.update_P(self.data.p)
}

///|
pub fn DefaultSolver::update_A(
  self : DefaultSolver,
  a : CscMatrix,
) -> Unit raise DataUpdateError {
  self.check_data_update_allowed()
  a.check_equal_sparsity(self.data.a) catch {
    e => raise DataUpdateError::BadFormat(e)
  }
  let d = self.data.equilibration.d
  let e = self.data.equilibration.e
  update_matrix_from_slice(a.nzval[:], self.data.a, e[:], d[:], None)
  self.kktsystem.update_A(self.data.a, self.cones)
}

///|
pub fn DefaultSolver::update_A_vec(
  self : DefaultSolver,
  values : ArrayView[Double],
) -> Unit raise DataUpdateError {
  self.check_data_update_allowed()
  if values.length() == 0 {
    return
  }
  let d = self.data.equilibration.d
  let e = self.data.equilibration.e
  update_matrix_from_slice(values, self.data.a, e[:], d[:], None)
  self.kktsystem.update_A(self.data.a, self.cones)
}

///|
pub fn DefaultSolver::update_A_partial(
  self : DefaultSolver,
  indices : ArrayView[Int32],
  values : ArrayView[Double],
) -> Unit raise DataUpdateError {
  self.check_data_update_allowed()
  if indices.length() == 0 && values.length() == 0 {
    return
  }
  let d = self.data.equilibration.d
  let e = self.data.equilibration.e
  update_matrix_partial_impl(indices, values, self.data.a, e[:], d[:], None)
  self.kktsystem.update_A(self.data.a, self.cones)
}

///|
pub fn DefaultSolver::update_q(
  self : DefaultSolver,
  values : ArrayView[Double],
) -> Unit raise DataUpdateError {
  self.check_data_update_allowed()
  if values.length() == 0 {
    return
  }
  if values.length() != self.data.q.length() {
    raise DataUpdateError::BadFormat(SparseFormatError::IncompatibleDimension)
  }
  let d = self.data.equilibration.d
  let c = self.data.equilibration.c
  for i in 0..<values.length() {
    self.data.q[i] = values[i] * d[i] * c
  }
  self.data.clear_normq()
}

///|
pub fn DefaultSolver::update_q_partial(
  self : DefaultSolver,
  indices : ArrayView[Int32],
  values : ArrayView[Double],
) -> Unit raise DataUpdateError {
  self.check_data_update_allowed()
  if indices.length() != values.length() {
    raise DataUpdateError::BadFormat(SparseFormatError::IncompatibleDimension)
  }
  if indices.length() == 0 {
    return
  }
  let d = self.data.equilibration.d
  let c = self.data.equilibration.c
  for k in 0..<indices.length() {
    let idx = indices[k]
    if idx < 0 || idx >= self.data.q.length() {
      raise DataUpdateError::BadFormat(SparseFormatError::IncompatibleDimension)
    }
    self.data.q[idx] = values[k] * d[idx] * c
  }
  self.data.clear_normq()
}

///|
pub fn DefaultSolver::update_b(
  self : DefaultSolver,
  values : ArrayView[Double],
) -> Unit raise DataUpdateError {
  self.check_data_update_allowed()
  if values.length() == 0 {
    return
  }
  if values.length() != self.data.b.length() {
    raise DataUpdateError::BadFormat(SparseFormatError::IncompatibleDimension)
  }
  let e = self.data.equilibration.e
  for i in 0..<values.length() {
    self.data.b[i] = values[i] * e[i]
  }
  self.data.clear_normb()
}

///|
pub fn DefaultSolver::update_b_partial(
  self : DefaultSolver,
  indices : ArrayView[Int32],
  values : ArrayView[Double],
) -> Unit raise DataUpdateError {
  self.check_data_update_allowed()
  if indices.length() != values.length() {
    raise DataUpdateError::BadFormat(SparseFormatError::IncompatibleDimension)
  }
  if indices.length() == 0 {
    return
  }
  let e = self.data.equilibration.e
  for k in 0..<indices.length() {
    let idx = indices[k]
    if idx < 0 || idx >= self.data.b.length() {
      raise DataUpdateError::BadFormat(SparseFormatError::IncompatibleDimension)
    }
    self.data.b[idx] = values[k] * e[idx]
  }
  self.data.clear_normb()
}

///|
/// Apply simultaneous in-place updates to `(P, q, A, b)` without rebuilding the KKT sparsity structure.
pub fn DefaultSolver::update_data(
  self : DefaultSolver,
  p : MatrixUpdate,
  q : VectorUpdate,
  a : MatrixUpdate,
  b : VectorUpdate,
) -> Unit raise DataUpdateError {
  match p {
    Mat(mat) => self.update_P(mat)
    Vec(vals) => self.update_P_vec(vals[:])
    Partial(idxs, vals) => self.update_P_partial(idxs[:], vals[:])
    NoOp => ()
  }
  match q {
    Full(vals) => self.update_q(vals[:])
    Partial(idxs, vals) => self.update_q_partial(idxs[:], vals[:])
    NoOp => ()
  }
  match a {
    Mat(mat) => self.update_A(mat)
    Vec(vals) => self.update_A_vec(vals[:])
    Partial(idxs, vals) => self.update_A_partial(idxs[:], vals[:])
    NoOp => ()
  }
  match b {
    Full(vals) => self.update_b(vals[:])
    Partial(idxs, vals) => self.update_b_partial(idxs[:], vals[:])
    NoOp => ()
  }
}
