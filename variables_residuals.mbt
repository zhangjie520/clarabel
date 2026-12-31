///|
/// Problem data, interior-point iterates, residuals, convergence info,
/// and user-facing solution post-processing for Clarabel.

///|
pub struct DefaultProblemData {
  p : CscMatrix
  q : Array[Double]
  a : CscMatrix
  b : Array[Double]
  cones : Array[SupportedConeT]
  n : Int32
  m : Int32
  equilibration : DefaultEquilibrationData
  priv mut normq : Double?
  priv mut normb : Double?
  priv presolver : Presolver?
  priv chordal_info : ChordalInfo?
  priv dropped_zeros : Int32
  priv use_schur_psd : Bool
}

///|
pub fn DefaultProblemData::new(
  p : CscMatrix,
  q : ArrayView[Double],
  a : CscMatrix,
  b : ArrayView[Double],
  cones : ArrayView[SupportedConeT],
  settings : DefaultSettings,
) -> DefaultProblemData {
  let cones_collapsed = collapse_cones(cones)
  let mut p_new = if !p.is_triu() { p.to_triu() } else { p.copy() }
  let mut q_new = q.to_owned()
  let mut a_new = a.copy()
  let mut b_new = b.to_owned()
  let mut cones_new = cones_collapsed
  let presolver = Presolver::try_new(b_new, cones_collapsed, settings)
  match presolver {
    Some(ps) => {
      let (pa, pb, pc) = ps.presolve(a_new, b_new, cones_collapsed)
      a_new = pa
      b_new = pb
      cones_new = pc
    }
    None => ()
  }
  let mut dropped_zeros = 0
  if settings.input_sparse_dropzeros {
    dropped_zeros += p_new.dropzeros() + a_new.dropzeros()
  }
  let raw_chordal_info = ChordalInfo::try_new(
    a_new,
    b_new[:],
    cones_new[:],
    settings,
  )
  let use_schur_psd = should_use_schur_psd(
    a_new.ncols(),
    a_new,
    cones_new[:],
    raw_chordal_info,
    settings,
  )
  let chordal_info = if use_schur_psd { None } else { raw_chordal_info }
  match chordal_info {
    Some(ci) => {
      let (cp, cq, ca, cb, cc) = ci.decomp_augment(
        p_new, q_new, a_new, b_new, settings,
      )
      p_new = cp
      q_new = cq
      a_new = ca
      b_new = cb
      cones_new = cc
    }
    None => ()
  }
  let infbound = get_infinity()
  for i in 0..<b_new.length() {
    if b_new[i] > infbound {
      b_new[i] = infbound
    }
  }
  let m = a_new.nrows()
  let n = a_new.ncols()
  let equilibration = DefaultEquilibrationData::new(n, m)
  let normq = Some(vec_norm_inf(q_new[:]))
  let normb = Some(vec_norm_inf(b_new[:]))
  {
    p: p_new,
    q: q_new,
    a: a_new,
    b: b_new,
    cones: cones_new,
    n,
    m,
    equilibration,
    normq,
    normb,
    presolver,
    chordal_info,
    dropped_zeros,
    use_schur_psd,
  }
}

///|
fn DefaultProblemData::get_normq(self : DefaultProblemData) -> Double {
  match self.normq {
    Some(norm) => norm
    None => {
      let norm = vec_norm_inf_scaled(self.q[:], self.equilibration.dinv[:]) /
        self.equilibration.c
      self.normq = Some(norm)
      norm
    }
  }
}

///|
fn DefaultProblemData::get_normb(self : DefaultProblemData) -> Double {
  match self.normb {
    Some(norm) => norm
    None => {
      let norm = vec_norm_inf_scaled(self.b[:], self.equilibration.einv[:])
      self.normb = Some(norm)
      norm
    }
  }
}

///|
fn DefaultProblemData::clear_normq(self : DefaultProblemData) -> Unit {
  self.normq = None
}

///|
fn DefaultProblemData::clear_normb(self : DefaultProblemData) -> Unit {
  self.normb = None
}

///|
fn DefaultProblemData::is_presolved(self : DefaultProblemData) -> Bool {
  self.presolver is Some(_)
}

///|
fn DefaultProblemData::is_chordal_decomposed(self : DefaultProblemData) -> Bool {
  self.chordal_info is Some(_)
}

///|
fn DefaultProblemData::is_dropped_zeros(self : DefaultProblemData) -> Bool {
  self.dropped_zeros != 0
}

///|
fn DefaultProblemData::equilibrate(
  self : DefaultProblemData,
  cones : CompositeCone,
  settings : DefaultSettings,
) -> Unit {
  equilibrate_problem(
    self.p,
    self.q,
    self.a,
    self.b,
    self.equilibration,
    cones,
    settings,
  )
}

///|
pub struct DefaultVariables {
  x : Array[Double]
  s : Array[Double]
  z : Array[Double]
  mut tau : Double
  mut kappa : Double
}

///|
pub fn DefaultVariables::new(n : Int32, m : Int32) -> DefaultVariables {
  {
    x: Array::make(n, 0.0),
    s: Array::make(m, 0.0),
    z: Array::make(m, 0.0),
    tau: 1.0,
    kappa: 1.0,
  }
}

///|
fn DefaultVariables::calc_mu(
  self : DefaultVariables,
  residuals : DefaultResiduals,
  cones : CompositeCone,
) -> Double {
  let denom = (cones.degree + 1).to_double()
  (residuals.dot_sz + self.tau * self.kappa) / denom
}

///|
fn DefaultVariables::affine_step_rhs(
  self : DefaultVariables,
  residuals : DefaultResiduals,
  variables : DefaultVariables,
  cones : CompositeCone,
) -> Unit {
  slice_copy_from(
    MutSlice::from_array(self.x),
    MutSlice::from_array(residuals.rx),
  )
  slice_copy_from(
    MutSlice::from_array(self.z),
    MutSlice::from_array(residuals.rz),
  )
  cones.affine_ds(self.s, variables.s)
  self.tau = residuals.r_tau
  self.kappa = variables.tau * variables.kappa
}

///|
fn DefaultVariables::combined_step_rhs(
  self : DefaultVariables,
  residuals : DefaultResiduals,
  variables : DefaultVariables,
  cones : CompositeCone,
  step : DefaultVariables,
  sigma : Double,
  mu : Double,
  m : Double,
) -> Unit {
  let dot_sig_mu = sigma * mu
  slice_axpby(
    MutSlice::from_array(self.x),
    1.0 - sigma,
    MutSlice::from_array(residuals.rx),
    0.0,
  )
  self.tau = (1.0 - sigma) * residuals.r_tau
  self.kappa = -dot_sig_mu +
    m * step.tau * step.kappa +
    variables.tau * variables.kappa
  if m != 1.0 {
    slice_scale(MutSlice::from_array(step.z), m)
  }
  cones.combined_ds_shift(self.z, step.z, step.s, dot_sig_mu, z_scale=m)
  slice_axpby(
    MutSlice::from_array(self.s),
    1.0,
    MutSlice::from_array(self.z),
    1.0,
  )
  slice_axpby(
    MutSlice::from_array(self.z),
    1.0 - sigma,
    MutSlice::from_array(residuals.rz),
    0.0,
  )
}

///|
fn DefaultVariables::calc_step_length(
  self : DefaultVariables,
  step : DefaultVariables,
  cones : CompositeCone,
  settings : DefaultSettings,
  step_direction : StepDirection,
  budget~ : TimeBudget = TimeBudget::unlimited(),
) -> Double {
  let alpha_tau = if step.tau < 0.0 {
    -self.tau / step.tau
  } else {
    @double.max_value
  }
  let alpha_kappa = if step.kappa < 0.0 {
    -self.kappa / step.kappa
  } else {
    @double.max_value
  }
  let alpha0 = @cmp.minimum(1.0, @cmp.minimum(alpha_tau, alpha_kappa))
  let cache_affine = match step_direction {
    Affine => true
    Combined => false
  }
  let (alpha_z, alpha_s) = cones.step_length(
    step.z,
    step.s,
    self.z,
    self.s,
    settings,
    alpha0,
    budget~,
    cache_affine~,
  )
  let mut alpha = @cmp.minimum(alpha_z, alpha_s)
  match step_direction {
    Combined => alpha *= settings.max_step_fraction
    Affine => ()
  }
  alpha
}

///|
fn DefaultVariables::add_step(
  self : DefaultVariables,
  step : DefaultVariables,
  alpha : Double,
) -> Unit {
  slice_axpby(
    MutSlice::from_array(self.x),
    alpha,
    MutSlice::from_array(step.x),
    1.0,
  )
  slice_axpby(
    MutSlice::from_array(self.s),
    alpha,
    MutSlice::from_array(step.s),
    1.0,
  )
  slice_axpby(
    MutSlice::from_array(self.z),
    alpha,
    MutSlice::from_array(step.z),
    1.0,
  )
  self.tau += alpha * step.tau
  self.kappa += alpha * step.kappa
}

///|
fn shift_to_cone_interior(
  z : Array[Double],
  cones : CompositeCone,
  pd : PrimalOrDualCone,
  budget~ : TimeBudget = TimeBudget::unlimited(),
) -> Unit {
  let (min_margin, pos_margin) = cones.margins(z, budget~)
  if budget.is_expired() {
    return
  }
  let target = @cmp.maximum(1.0, pos_margin * 0.1 / cones.degree.to_double())
  if min_margin <= 0.0 {
    cones.scaled_unit_shift(z, -min_margin, pd)
    cones.scaled_unit_shift(z, target, pd)
  } else if min_margin < target {
    cones.scaled_unit_shift(z, target - min_margin, pd)
  } else {
    cones.scaled_unit_shift(z, 0.0, pd)
  }
}

///|
fn DefaultVariables::symmetric_initialization(
  self : DefaultVariables,
  cones : CompositeCone,
  budget~ : TimeBudget = TimeBudget::unlimited(),
) -> Unit {
  shift_to_cone_interior(self.s, cones, PrimalCone, budget~)
  if budget.is_expired() {
    return
  }
  shift_to_cone_interior(self.z, cones, DualCone, budget~)
  self.tau = 1.0
  self.kappa = 1.0
}

///|
fn DefaultVariables::unit_initialization(
  self : DefaultVariables,
  cones : CompositeCone,
) -> Unit {
  cones.unit_initialization(self.z, self.s)
  slice_fill(MutSlice::from_array(self.x), 0.0)
  self.tau = 1.0
  self.kappa = 1.0
}

///|
fn DefaultVariables::copy_from(
  self : DefaultVariables,
  src : DefaultVariables,
) -> Unit {
  slice_copy_from(MutSlice::from_array(self.x), MutSlice::from_array(src.x))
  slice_copy_from(MutSlice::from_array(self.s), MutSlice::from_array(src.s))
  slice_copy_from(MutSlice::from_array(self.z), MutSlice::from_array(src.z))
  self.tau = src.tau
  self.kappa = src.kappa
}

///|
fn DefaultVariables::scale_cones(
  self : DefaultVariables,
  cones : CompositeCone,
  mu : Double,
  scaling_strategy : ScalingStrategy,
  budget~ : TimeBudget = TimeBudget::unlimited(),
) -> Bool {
  cones.update_scaling(self.s, self.z, mu, scaling_strategy, budget~)
}

///|
fn DefaultVariables::barrier(
  self : DefaultVariables,
  step : DefaultVariables,
  alpha : Double,
  cones : CompositeCone,
) -> Double {
  let central_coef = (cones.degree + 1).to_double()
  let cur_tau = self.tau + alpha * step.tau
  let cur_kappa = self.kappa + alpha * step.kappa
  let sz = vec_dot_shifted(self.z[:], self.s[:], step.z[:], step.s[:], alpha)
  let mu = (sz + cur_tau * cur_kappa) / central_coef
  let mut barrier = central_coef * logsafe(mu) -
    logsafe(cur_tau) -
    logsafe(cur_kappa)
  barrier += cones.compute_barrier(self.z, self.s, step.z, step.s, alpha)
  barrier
}

///|
fn DefaultVariables::unscale(
  self : DefaultVariables,
  data : DefaultProblemData,
  is_infeasible : Bool,
) -> Unit {
  let scaleinv = if is_infeasible { 1.0 / self.kappa } else { 1.0 / self.tau }
  let d = data.equilibration.d
  let e = data.equilibration.e
  let einv = data.equilibration.einv
  let cinv = 1.0 / data.equilibration.c
  slice_hadamard(MutSlice::from_array(self.x), MutSlice::from_array(d))
  slice_scale(MutSlice::from_array(self.x), scaleinv)
  slice_hadamard(MutSlice::from_array(self.z), MutSlice::from_array(e))
  slice_scale(MutSlice::from_array(self.z), scaleinv * cinv)
  slice_hadamard(MutSlice::from_array(self.s), MutSlice::from_array(einv))
  slice_scale(MutSlice::from_array(self.s), scaleinv)
  self.tau *= scaleinv
  self.kappa *= scaleinv
}

///|
priv struct DefaultResiduals {
  rx : Array[Double]
  rz : Array[Double]
  mut r_tau : Double
  rx_inf : Array[Double]
  rz_inf : Array[Double]
  mut dot_qx : Double
  mut dot_bz : Double
  mut dot_sz : Double
  mut dot_xpx : Double
  px : Array[Double]
}

///|
fn DefaultResiduals::new(n : Int32, m : Int32) -> DefaultResiduals {
  {
    rx: Array::make(n, 0.0),
    rz: Array::make(m, 0.0),
    r_tau: 1.0,
    rx_inf: Array::make(n, 0.0),
    rz_inf: Array::make(m, 0.0),
    dot_qx: 0.0,
    dot_bz: 0.0,
    dot_sz: 0.0,
    dot_xpx: 0.0,
    px: Array::make(n, 0.0),
  }
}

///|
fn DefaultResiduals::update(
  self : DefaultResiduals,
  variables : DefaultVariables,
  data : DefaultProblemData,
) -> Unit {
  let qx = vec_dot(data.q[:], variables.x[:])
  let bz = vec_dot(data.b[:], variables.z[:])
  let sz = vec_dot(variables.s[:], variables.z[:])
  data.p.symv(self.px, variables.x[:], 1.0, 0.0)
  let xpx = vec_dot(variables.x[:], self.px[:])
  data.a.gemv_t(self.rx_inf, variables.z[:], -1.0, 0.0)
  slice_copy_from(
    MutSlice::from_array(self.rz_inf),
    MutSlice::from_array(variables.s),
  )
  data.a.gemv(self.rz_inf, variables.x[:], 1.0, 1.0)
  slice_waxpby(
    MutSlice::from_array(self.rx),
    -1.0,
    MutSlice::from_array(self.px),
    -variables.tau,
    MutSlice::from_array(data.q),
  )
  slice_axpby(
    MutSlice::from_array(self.rx),
    1.0,
    MutSlice::from_array(self.rx_inf),
    1.0,
  )
  slice_waxpby(
    MutSlice::from_array(self.rz),
    1.0,
    MutSlice::from_array(self.rz_inf),
    -variables.tau,
    MutSlice::from_array(data.b),
  )
  self.r_tau = qx + bz + variables.kappa + xpx / variables.tau
  self.dot_qx = qx
  self.dot_bz = bz
  self.dot_sz = sz
  self.dot_xpx = xpx
}

///|
fn DefaultInfo::reset(self : DefaultInfo) -> Unit {
  self.status = Unsolved
  self.iterations = 0
  self.solve_time = 0.0
  self.print_log.clear()
}

///|
fn DefaultInfo::update(
  self : DefaultInfo,
  data : DefaultProblemData,
  variables : DefaultVariables,
  residuals : DefaultResiduals,
  solve_start : @bench.Timestamp,
) -> Unit {
  let tauinv = 1.0 / variables.tau
  let normb = data.get_normb()
  let normq = data.get_normq()
  let d = data.equilibration.d
  let e = data.equilibration.e
  let dinv = data.equilibration.dinv
  let einv = data.equilibration.einv
  let cinv = 1.0 / data.equilibration.c
  let xpx_term = residuals.dot_xpx * tauinv * tauinv * 0.5
  self.cost_primal = (residuals.dot_qx * tauinv + xpx_term) * cinv
  self.cost_dual = (-residuals.dot_bz * tauinv - xpx_term) * cinv
  let mut normx = vec_norm_scaled(variables.x[:], d[:])
  let mut normz = vec_norm_scaled(variables.z[:], e[:]) * cinv
  let mut norms = vec_norm_scaled(variables.s[:], einv[:])
  self.res_primal_inf = vec_norm_scaled(residuals.rx_inf[:], dinv[:]) *
    cinv /
    @cmp.maximum(1.0, normz)
  self.res_dual_inf = @cmp.maximum(
    vec_norm_scaled(residuals.px[:], dinv[:]) / @cmp.maximum(1.0, normx),
    vec_norm_scaled(residuals.rz_inf[:], einv[:]) /
    @cmp.maximum(1.0, normx + norms),
  )
  normx *= tauinv
  normz *= tauinv
  norms *= tauinv
  self.res_primal = vec_norm_scaled(residuals.rz[:], einv[:]) *
    tauinv /
    @cmp.maximum(1.0, normb + normx + norms)
  self.res_dual = vec_norm_scaled(residuals.rx[:], dinv[:]) *
    tauinv *
    cinv /
    @cmp.maximum(1.0, normq + normx + normz)
  self.gap_abs = (self.cost_primal - self.cost_dual).abs()
  self.gap_rel = self.gap_abs /
    @cmp.maximum(
      1.0,
      @cmp.minimum(self.cost_primal.abs(), self.cost_dual.abs()),
    )
  self.ktratio = variables.kappa * tauinv
  self.solve_time = @bench.monotonic_clock_end(solve_start) * 1.0e-6
}

///|
fn DefaultInfo::is_solved(
  self : DefaultInfo,
  tol_gap_abs : Double,
  tol_gap_rel : Double,
  tol_feas : Double,
) -> Bool {
  (self.gap_abs < tol_gap_abs || self.gap_rel < tol_gap_rel) &&
  self.res_primal < tol_feas &&
  self.res_dual < tol_feas
}

///|
fn DefaultInfo::is_primal_infeasible(
  self : DefaultInfo,
  residuals : DefaultResiduals,
  tol_infeas_abs : Double,
  tol_infeas_rel : Double,
) -> Bool {
  residuals.dot_bz < -tol_infeas_abs &&
  self.res_primal_inf < -tol_infeas_rel * residuals.dot_bz
}

///|
fn DefaultInfo::is_dual_infeasible(
  self : DefaultInfo,
  residuals : DefaultResiduals,
  tol_infeas_abs : Double,
  tol_infeas_rel : Double,
) -> Bool {
  residuals.dot_qx < -tol_infeas_abs &&
  self.res_dual_inf < -tol_infeas_rel * residuals.dot_qx
}

///|
fn DefaultInfo::check_convergence(
  self : DefaultInfo,
  residuals : DefaultResiduals,
  tol_gap_abs : Double,
  tol_gap_rel : Double,
  tol_feas : Double,
  tol_infeas_abs : Double,
  tol_infeas_rel : Double,
  tol_ktratio : Double,
  solved_status : SolverStatus,
  pinf_status : SolverStatus,
  dinf_status : SolverStatus,
) -> Unit {
  if self.ktratio <= 1.0 && self.is_solved(tol_gap_abs, tol_gap_rel, tol_feas) {
    self.status = solved_status
  } else if self.ktratio > 1000.0 / tol_ktratio {
    if self.is_primal_infeasible(residuals, tol_infeas_abs, tol_infeas_rel) {
      self.status = pinf_status
    } else if self.is_dual_infeasible(residuals, tol_infeas_abs, tol_infeas_rel) {
      self.status = dinf_status
    }
  }
}

///|
fn DefaultInfo::check_convergence_full(
  self : DefaultInfo,
  residuals : DefaultResiduals,
  settings : DefaultSettings,
) -> Unit {
  self.check_convergence(
    residuals,
    settings.tol_gap_abs,
    settings.tol_gap_rel,
    settings.tol_feas,
    settings.tol_infeas_abs,
    settings.tol_infeas_rel,
    settings.tol_ktratio,
    Solved,
    PrimalInfeasible,
    DualInfeasible,
  )
}

///|
fn DefaultInfo::check_convergence_almost(
  self : DefaultInfo,
  residuals : DefaultResiduals,
  settings : DefaultSettings,
) -> Unit {
  self.check_convergence(
    residuals,
    settings.reduced_tol_gap_abs,
    settings.reduced_tol_gap_rel,
    settings.reduced_tol_feas,
    settings.reduced_tol_infeas_abs,
    settings.reduced_tol_infeas_rel,
    settings.reduced_tol_ktratio,
    AlmostSolved,
    AlmostPrimalInfeasible,
    AlmostDualInfeasible,
  )
}

///|
fn DefaultInfo::check_termination(
  self : DefaultInfo,
  residuals : DefaultResiduals,
  settings : DefaultSettings,
  iter : Int32,
) -> Bool {
  self.check_convergence_full(residuals, settings)
  if self.status == Unsolved &&
    iter > 1 &&
    (
      self.res_dual > self.prev_res_dual ||
      self.res_primal > self.prev_res_primal
    ) {
    if self.ktratio < EPSILON * 100.0 &&
      (
        self.prev_gap_abs < settings.tol_gap_abs ||
        self.prev_gap_rel < settings.tol_gap_rel
      ) {
      self.status = InsufficientProgress
    }
    if self.ktratio < 1.0 {
      if (
          self.res_dual > settings.tol_feas * 100.0 &&
          self.res_dual > self.prev_res_dual * 100.0
        ) ||
        (
          self.res_primal > settings.tol_feas * 100.0 &&
          self.res_primal > self.prev_res_primal * 100.0
        ) {
        self.status = InsufficientProgress
      }
    }
  }
  if self.status == Unsolved {
    if self.iterations >= settings.max_iter {
      self.status = MaxIterations
    } else if self.solve_time >= settings.time_limit {
      self.status = MaxTime
    }
  }
  self.status != Unsolved
}

///|
fn DefaultInfo::post_process(
  self : DefaultInfo,
  residuals : DefaultResiduals,
  settings : DefaultSettings,
) -> Unit {
  if self.status.is_errored() ||
    self.status == MaxIterations ||
    self.status == MaxTime {
    self.check_convergence_almost(residuals, settings)
  }
}

///|
fn DefaultInfo::save_prev_iterate(
  self : DefaultInfo,
  variables : DefaultVariables,
  prev_variables : DefaultVariables,
) -> Unit {
  self.prev_cost_primal = self.cost_primal
  self.prev_cost_dual = self.cost_dual
  self.prev_res_primal = self.res_primal
  self.prev_res_dual = self.res_dual
  self.prev_gap_abs = self.gap_abs
  self.prev_gap_rel = self.gap_rel
  prev_variables.copy_from(variables)
}

///|
fn DefaultInfo::reset_to_prev_iterate(
  self : DefaultInfo,
  variables : DefaultVariables,
  prev_variables : DefaultVariables,
) -> Unit {
  self.cost_primal = self.prev_cost_primal
  self.cost_dual = self.prev_cost_dual
  self.res_primal = self.prev_res_primal
  self.res_dual = self.prev_res_dual
  self.gap_abs = self.prev_gap_abs
  self.gap_rel = self.prev_gap_rel
  variables.copy_from(prev_variables)
}

///|
fn DefaultInfo::save_scalars(
  self : DefaultInfo,
  mu : Double,
  alpha : Double,
  sigma : Double,
  iter : Int32,
) -> Unit {
  self.mu = mu
  self.step_length = alpha
  self.sigma = sigma
  self.iterations = iter
}

///|
fn DefaultInfo::record_status(
  self : DefaultInfo,
  settings : DefaultSettings,
) -> Unit {
  if !settings.verbose {
    return
  }
  let line = self.iterations.to_string() +
    " | pcost=" +
    self.cost_primal.to_string() +
    " dcost=" +
    self.cost_dual.to_string() +
    " pres=" +
    self.res_primal.to_string() +
    " dres=" +
    self.res_dual.to_string() +
    " mu=" +
    self.mu.to_string() +
    " alpha=" +
    self.step_length.to_string()
  self.print_log.push(line)
  println(line)
}

///|
fn DefaultSolution::post_process(
  self : DefaultSolution,
  data : DefaultProblemData,
  variables : DefaultVariables,
  info : DefaultInfo,
  settings : DefaultSettings,
) -> Unit {
  self.status = info.status
  let is_infeasible = info.status.is_infeasible()
  if is_infeasible {
    self.obj_val = @double.not_a_number
    self.obj_val_dual = @double.not_a_number
  } else {
    self.obj_val = info.cost_primal
    self.obj_val_dual = info.cost_dual
  }
  self.iterations = info.iterations
  self.r_prim = info.res_primal
  self.r_dual = info.res_dual
  variables.unscale(data, is_infeasible)
  let eff_vars = match data.chordal_info {
    Some(ci) => ci.decomp_reverse(variables, data.cones, settings)
    None => variables
  }
  match data.presolver {
    Some(ps) => ps.reverse_presolve(self, eff_vars.x, eff_vars.s, eff_vars.z)
    None => {
      slice_copy_from(
        MutSlice::from_array(self.x),
        MutSlice::from_array(eff_vars.x),
      )
      slice_copy_from(
        MutSlice::from_array(self.z),
        MutSlice::from_array(eff_vars.z),
      )
      slice_copy_from(
        MutSlice::from_array(self.s),
        MutSlice::from_array(eff_vars.s),
      )
    }
  }
  self.solve_time = info.solve_time
}
