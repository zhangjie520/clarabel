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
  // Guard against 32-bit Int overflow in bm*bm (occurs at dim >= 305) and multi-GB
  // dense PSD Hessian allocation for undecomposable high-treewidth PSD blocks.
  for cone in data.cones {
    match cone {
      PSDTriangleConeT(dim) =>
        if dim > 256 {
          let svec_dim = dim.to_int64() * (dim.to_int64() + 1L) / 2L
          raise SolverError::BadInputData(
            "SIZE_GUARD: Post-chordal PSD block dimension \{dim} (svec=\{svec_dim}) exceeds dense single-block capability limit (dim <= 256)",
          )
        }
      _ => ()
    }
  }
  let composite_cones = CompositeCone::new_with_settings(
    data.cones[:],
    settings_copy,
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
  )
  info.linsolver_threads = 1
  info.linsolver_nnzA = kktsystem.kktsolver.ldl.nnga()
  info.linsolver_nnzL = kktsystem.kktsolver.ldl.nnzl()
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
fn DefaultSolver::default_start(self : DefaultSolver) -> Unit {
  if self.cones.symmetric {
    self.cones.set_identity_scaling()
    ignore(self.kktsystem.update_for_initial_point(self.cones, self.settings))
    ignore(
      self.kktsystem.solve_initial_point(
        self.data.p,
        self.data.q,
        self.data.b,
        self.variables.x,
        self.variables.s,
        self.variables.z,
        self.settings,
      ),
    )
    self.variables.symmetric_initialization(self.cones)
  } else {
    self.variables.unit_initialization(self.cones)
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
) -> Double {
  let mut alpha = self.variables.calc_step_length(
    self.step_lhs,
    self.cones,
    self.settings,
    step_direction,
  )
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
/// Execute the homogeneous self-dual interior-point algorithm and populate `self.solution`.
pub fn DefaultSolver::solve(self : DefaultSolver) -> Unit {
  let mut iter = 0
  let mut sigma = 1.0
  let mut alpha = 0.0
  let mut mu = 0.0
  let solve_start = @bench.monotonic_clock_start()
  self.info.reset()
  self.default_start()
  let mut scaling = if self.cones.allows_pd { PrimalDual } else { Dual }
  let tau_ref : Ref[Double] = { val: 0.0, }
  let kappa_ref : Ref[Double] = { val: 0.0, }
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
    let is_done = self.info.check_termination(
      self.residuals,
      self.settings,
      iter,
    )
    if is_done {
      match self.strategy_checkpoint_insufficient_progress(scaling) {
        NoUpdate | Fail => break
        Update(s) => {
          scaling = s
          continue
        }
      }
    }
    let is_scaling_success = self.variables.scale_cones(self.cones, mu, scaling)
    match self.strategy_checkpoint_is_scaling_success(is_scaling_success) {
      Fail => break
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
    )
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
      )
    self.step_lhs.tau = tau_ref.val
    self.step_lhs.kappa = kappa_ref.val
    if is_kkt_solve_success {
      alpha = self.get_step_length(Affine, scaling)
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
      )
      self.step_lhs.tau = tau_ref.val
      self.step_lhs.kappa = kappa_ref.val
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
        break
      }
    }
    alpha = self.get_step_length(Combined, scaling)
    match self.strategy_checkpoint_small_step(alpha, scaling) {
      NoUpdate => ()
      Update(s) => {
        alpha = 0.0
        scaling = s
        continue
      }
      Fail => {
        alpha = 0.0
        break
      }
    }
    self.info.save_prev_iterate(self.variables, self.prev_vars)
    self.variables.add_step(self.step_lhs, alpha)
  }
  if alpha == 0.0 {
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
  self.kktsystem.update_A(self.data.a)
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
  self.kktsystem.update_A(self.data.a)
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
  self.kktsystem.update_A(self.data.a)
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
