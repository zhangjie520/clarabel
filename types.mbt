///|
/// Core enums, configuration, errors, solution types, and global infinity bounds
/// for the pure-MoonBit Clarabel conic interior-point solver.

///|
pub const EPSILON : Double = 2.220446049250313e-16

///|
pub const SQRT_2 : Double = 1.4142135623730951

///|
pub const FRAC_1_SQRT_2 : Double = 0.7071067811865476

///|
pub const INFINITY_DEFAULT : Double = 1.0e20

///|
let global_infinity : Ref[Double] = { val: INFINITY_DEFAULT, }

///|
pub fn default_infinity() -> Unit {
  global_infinity.val = INFINITY_DEFAULT
}

///|
pub fn set_infinity(v : Double) -> Unit {
  global_infinity.val = v
}

///|
pub fn get_infinity() -> Double {
  global_infinity.val
}

///|
/// Terminal or intermediate solve status returned in `DefaultSolution::status`.
#derive(Eq, Debug)
pub(all) enum SolverStatus {
  Unsolved
  Solved
  PrimalInfeasible
  DualInfeasible
  AlmostSolved
  AlmostPrimalInfeasible
  AlmostDualInfeasible
  MaxIterations
  MaxTime
  NumericalError
  InsufficientProgress
  CallbackTerminated
}

///|
pub impl Show for SolverStatus with fn output(self, logger) {
  let s = match self {
    Unsolved => "Unsolved"
    Solved => "Solved"
    PrimalInfeasible => "PrimalInfeasible"
    DualInfeasible => "DualInfeasible"
    AlmostSolved => "AlmostSolved"
    AlmostPrimalInfeasible => "AlmostPrimalInfeasible"
    AlmostDualInfeasible => "AlmostDualInfeasible"
    MaxIterations => "MaxIterations"
    MaxTime => "MaxTime"
    NumericalError => "NumericalError"
    InsufficientProgress => "InsufficientProgress"
    CallbackTerminated => "CallbackTerminated"
  }
  logger.write_string(s)
}

///|
pub fn SolverStatus::to_string(self : SolverStatus) -> String {
  Show::to_string(self)
}

///|
pub fn SolverStatus::is_infeasible(self : SolverStatus) -> Bool {
  match self {
    PrimalInfeasible
    | DualInfeasible
    | AlmostPrimalInfeasible
    | AlmostDualInfeasible => true
    _ => false
  }
}

///|
pub fn SolverStatus::is_errored(self : SolverStatus) -> Bool {
  match self {
    NumericalError | InsufficientProgress => true
    _ => false
  }
}

///|
#derive(Eq, Debug)
pub(all) enum StepDirection {
  Affine
  Combined
}

///|
#derive(Eq, Debug)
pub(all) enum ScalingStrategy {
  PrimalDual
  Dual
}

///|
priv enum StrategyCheckpoint {
  Update(ScalingStrategy)
  NoUpdate
  Fail
}

///|
#derive(Eq, Debug)
pub(all) enum PrimalOrDualCone {
  PrimalCone
  DualCone
}

///|
#derive(Eq, Debug)
pub(all) enum MatrixTriangle {
  Triu
  Tril
}

///|
pub fn MatrixTriangle::t(self : MatrixTriangle) -> MatrixTriangle {
  match self {
    Triu => Tril
    Tril => Triu
  }
}

///|
#derive(Eq, Debug)
pub(all) enum MatrixShape {
  N
  T
}

///|
pub fn MatrixShape::t(self : MatrixShape) -> MatrixShape {
  match self {
    N => T
    T => N
  }
}

///|
/// Convex cone specification for each block of the slack vector `s` in `A x + s = b, s in K`.
/// Supports all 7 Clarabel conic families: `ZeroConeT`, `NonnegativeConeT`,
/// `SecondOrderConeT`, `ExponentialConeT`, `PowerConeT`, `GenPowerConeT`, and `PSDTriangleConeT`.
#derive(Eq, Debug)
pub(all) enum SupportedConeT {
  ZeroConeT(Int32)
  NonnegativeConeT(Int32)
  SecondOrderConeT(Int32)
  ExponentialConeT
  PowerConeT(Double)
  GenPowerConeT(Array[Double], Int32)
  PSDTriangleConeT(Int32)
}

///|
pub impl Show for SupportedConeT with fn output(self, logger) {
  let s = match self {
    ZeroConeT(d) => "ZeroConeT(" + d.to_string() + ")"
    NonnegativeConeT(d) => "NonnegativeConeT(" + d.to_string() + ")"
    SecondOrderConeT(d) => "SecondOrderConeT(" + d.to_string() + ")"
    ExponentialConeT => "ExponentialConeT"
    PowerConeT(a) => "PowerConeT(" + a.to_string() + ")"
    GenPowerConeT(a, d2) =>
      "GenPowerConeT(" + a.length().to_string() + ", " + d2.to_string() + ")"
    PSDTriangleConeT(d) => "PSDTriangleConeT(" + d.to_string() + ")"
  }
  logger.write_string(s)
}

///|
pub fn SupportedConeT::to_string(self : SupportedConeT) -> String {
  Show::to_string(self)
}

///|
/// Return the flat vector dimension consumed by this cone in `A` and `b`.
/// For `PSDTriangleConeT(d)`, returns the scaled upper-triangular dimension `d * (d + 1) / 2`.
pub fn SupportedConeT::nvars(self : SupportedConeT) -> Int32 {
  match self {
    ZeroConeT(dim) => dim
    NonnegativeConeT(dim) => dim
    SecondOrderConeT(dim) => dim
    ExponentialConeT => 3
    PowerConeT(_) => 3
    GenPowerConeT(alpha, dim2) => alpha.length() + dim2
    PSDTriangleConeT(dim) => triangular_number(dim)
  }
}

///|
/// Errors raised during problem construction, input validation, settings validation, or JSON I/O.
#derive(Eq, Debug)
pub suberror SolverError {
  BadInputData(String)
  SettingsError(String)
  JsonError(String)
}

///|
pub impl Show for SolverError with fn output(self, logger) {
  let msg = match self {
    BadInputData(s) => "BadInputData: " + s
    SettingsError(s) => "SettingsError: " + s
    JsonError(s) => "JsonError: " + s
  }
  logger.write_string(msg)
}

///|
pub fn SolverError::to_string(self : SolverError) -> String {
  Show::to_string(self)
}

///|
#derive(Eq, Debug)
pub suberror SparseFormatError {
  IncompatibleDimension
  BadRowVal
  BadColPtr
  BadNzVal
}

///|
/// Errors raised when an in-place parametric update (`update_P`, `update_A`, `update_q`, `update_b`)
/// cannot preserve the compiled KKT sparsity pattern (e.g. when presolve or chordal decomposition is active).
#derive(Eq, Debug)
pub suberror DataUpdateError {
  PresolveIsActive
  DroppedStructuralZeros
  ChordalDecompositionIsActive
  BadFormat(SparseFormatError)
}

///|
#derive(Eq, Debug)
pub suberror QDLDLError {
  IncompatibleDimension
  EmptyColumn
  NotUpperTriangular
  ZeroPivot
  InvalidPermutation
}

///|
/// Solver tolerances, equilibration, regularization, presolve, and chordal SDP decomposition settings.
/// Mirrors upstream `Clarabel.rs v0.11.1` `DefaultSettings`.
#derive(Eq, Debug)
pub(all) struct DefaultSettings {
  mut max_iter : Int32
  mut time_limit : Double
  mut verbose : Bool
  mut max_step_fraction : Double
  mut tol_gap_abs : Double
  mut tol_gap_rel : Double
  mut tol_feas : Double
  mut tol_infeas_abs : Double
  mut tol_infeas_rel : Double
  mut tol_ktratio : Double
  mut reduced_tol_gap_abs : Double
  mut reduced_tol_gap_rel : Double
  mut reduced_tol_feas : Double
  mut reduced_tol_infeas_abs : Double
  mut reduced_tol_infeas_rel : Double
  mut reduced_tol_ktratio : Double
  mut equilibrate_enable : Bool
  mut equilibrate_max_iter : Int32
  mut equilibrate_min_scaling : Double
  mut equilibrate_max_scaling : Double
  mut linesearch_backtrack_step : Double
  mut min_switch_step_length : Double
  mut min_terminate_step_length : Double
  mut direct_kkt_solver : Bool
  mut direct_solve_method : String
  mut static_regularization_enable : Bool
  mut static_regularization_constant : Double
  mut static_regularization_proportional : Double
  mut dynamic_regularization_enable : Bool
  mut dynamic_regularization_eps : Double
  mut dynamic_regularization_delta : Double
  mut iterative_refinement_enable : Bool
  mut iterative_refinement_reltol : Double
  mut iterative_refinement_abstol : Double
  mut iterative_refinement_max_iter : Int32
  mut iterative_refinement_stop_ratio : Double
  mut presolve_enable : Bool
  mut input_sparse_dropzeros : Bool
  mut chordal_decomposition_enable : Bool
  mut chordal_decomposition_merge_method : String
  mut chordal_decomposition_compact : Bool
  mut chordal_decomposition_complete_dual : Bool
  mut genpow_normalized_barrier : Bool
  mut genpow_primal_dual_scaling : Bool
  mut genpow_third_order_correction : Bool
}

///|
/// Construct the default solver settings matching upstream `Clarabel.rs v0.11.1`.
pub fn DefaultSettings::default() -> DefaultSettings {
  {
    max_iter: 200,
    time_limit: @double.infinity,
    verbose: false,
    max_step_fraction: 0.99,
    tol_gap_abs: 1.0e-8,
    tol_gap_rel: 1.0e-8,
    tol_feas: 1.0e-8,
    tol_infeas_abs: 1.0e-8,
    tol_infeas_rel: 1.0e-8,
    tol_ktratio: 1.0e-6,
    reduced_tol_gap_abs: 5.0e-5,
    reduced_tol_gap_rel: 5.0e-5,
    reduced_tol_feas: 1.0e-4,
    reduced_tol_infeas_abs: 5.0e-12,
    reduced_tol_infeas_rel: 5.0e-5,
    reduced_tol_ktratio: 1.0e-4,
    equilibrate_enable: true,
    equilibrate_max_iter: 10,
    equilibrate_min_scaling: 1.0e-4,
    equilibrate_max_scaling: 1.0e4,
    linesearch_backtrack_step: 0.8,
    min_switch_step_length: 1.0e-1,
    min_terminate_step_length: 1.0e-4,
    direct_kkt_solver: true,
    direct_solve_method: "qdldl",
    static_regularization_enable: true,
    static_regularization_constant: 1.0e-8,
    static_regularization_proportional: EPSILON * EPSILON,
    dynamic_regularization_enable: true,
    dynamic_regularization_eps: 1.0e-13,
    dynamic_regularization_delta: 2.0e-7,
    iterative_refinement_enable: true,
    iterative_refinement_reltol: 1.0e-13,
    iterative_refinement_abstol: 1.0e-12,
    iterative_refinement_max_iter: 10,
    iterative_refinement_stop_ratio: 5.0,
    presolve_enable: true,
    input_sparse_dropzeros: false,
    chordal_decomposition_enable: true,
    chordal_decomposition_merge_method: "clique_graph",
    chordal_decomposition_compact: true,
    chordal_decomposition_complete_dual: true,
    genpow_normalized_barrier: true,
    genpow_primal_dual_scaling: true,
    genpow_third_order_correction: true,
  }
}

///|
pub fn DefaultSettings::copy(self : DefaultSettings) -> DefaultSettings {
  {
    max_iter: self.max_iter,
    time_limit: self.time_limit,
    verbose: self.verbose,
    max_step_fraction: self.max_step_fraction,
    tol_gap_abs: self.tol_gap_abs,
    tol_gap_rel: self.tol_gap_rel,
    tol_feas: self.tol_feas,
    tol_infeas_abs: self.tol_infeas_abs,
    tol_infeas_rel: self.tol_infeas_rel,
    tol_ktratio: self.tol_ktratio,
    reduced_tol_gap_abs: self.reduced_tol_gap_abs,
    reduced_tol_gap_rel: self.reduced_tol_gap_rel,
    reduced_tol_feas: self.reduced_tol_feas,
    reduced_tol_infeas_abs: self.reduced_tol_infeas_abs,
    reduced_tol_infeas_rel: self.reduced_tol_infeas_rel,
    reduced_tol_ktratio: self.reduced_tol_ktratio,
    equilibrate_enable: self.equilibrate_enable,
    equilibrate_max_iter: self.equilibrate_max_iter,
    equilibrate_min_scaling: self.equilibrate_min_scaling,
    equilibrate_max_scaling: self.equilibrate_max_scaling,
    linesearch_backtrack_step: self.linesearch_backtrack_step,
    min_switch_step_length: self.min_switch_step_length,
    min_terminate_step_length: self.min_terminate_step_length,
    direct_kkt_solver: self.direct_kkt_solver,
    direct_solve_method: self.direct_solve_method,
    static_regularization_enable: self.static_regularization_enable,
    static_regularization_constant: self.static_regularization_constant,
    static_regularization_proportional: self.static_regularization_proportional,
    dynamic_regularization_enable: self.dynamic_regularization_enable,
    dynamic_regularization_eps: self.dynamic_regularization_eps,
    dynamic_regularization_delta: self.dynamic_regularization_delta,
    iterative_refinement_enable: self.iterative_refinement_enable,
    iterative_refinement_reltol: self.iterative_refinement_reltol,
    iterative_refinement_abstol: self.iterative_refinement_abstol,
    iterative_refinement_max_iter: self.iterative_refinement_max_iter,
    iterative_refinement_stop_ratio: self.iterative_refinement_stop_ratio,
    presolve_enable: self.presolve_enable,
    input_sparse_dropzeros: self.input_sparse_dropzeros,
    chordal_decomposition_enable: self.chordal_decomposition_enable,
    chordal_decomposition_merge_method: self.chordal_decomposition_merge_method,
    chordal_decomposition_compact: self.chordal_decomposition_compact,
    chordal_decomposition_complete_dual: self.chordal_decomposition_complete_dual,
    genpow_normalized_barrier: self.genpow_normalized_barrier,
    genpow_primal_dual_scaling: self.genpow_primal_dual_scaling,
    genpow_third_order_correction: self.genpow_third_order_correction,
  }
}

///|
pub fn DefaultSettings::validate(
  self : DefaultSettings,
) -> Unit raise SolverError {
  if !self.direct_kkt_solver {
    raise SolverError::SettingsError(
      "Bad field value: direct_kkt_solver must be true",
    )
  }
  match self.direct_solve_method {
    "auto" | "qdldl" => ()
    _ =>
      raise SolverError::SettingsError(
        "Bad field value: direct_solve_method=" + self.direct_solve_method,
      )
  }
  if self.max_iter < 0 {
    raise SolverError::SettingsError("max_iter must be nonnegative")
  }
  if self.max_step_fraction <= 0.0 || self.max_step_fraction >= 1.0 {
    raise SolverError::SettingsError("max_step_fraction must be in (0, 1)")
  }
  match self.chordal_decomposition_merge_method {
    "none" | "parent_child" | "clique_graph" => ()
    _ =>
      raise SolverError::SettingsError(
        "Bad field value: chordal_decomposition_merge_method=" +
        self.chordal_decomposition_merge_method,
      )
  }
}

///|
pub fn DefaultSettings::validate_as_update(
  self : DefaultSettings,
  prev : DefaultSettings,
) -> Unit raise SolverError {
  self.validate()
  if self.equilibrate_enable != prev.equilibrate_enable {
    raise SolverError::SettingsError("Immutable setting: equilibrate_enable")
  }
  if self.equilibrate_max_iter != prev.equilibrate_max_iter {
    raise SolverError::SettingsError("Immutable setting: equilibrate_max_iter")
  }
  if self.equilibrate_min_scaling != prev.equilibrate_min_scaling {
    raise SolverError::SettingsError(
      "Immutable setting: equilibrate_min_scaling",
    )
  }
  if self.equilibrate_max_scaling != prev.equilibrate_max_scaling {
    raise SolverError::SettingsError(
      "Immutable setting: equilibrate_max_scaling",
    )
  }
  if self.direct_kkt_solver != prev.direct_kkt_solver {
    raise SolverError::SettingsError("Immutable setting: direct_kkt_solver")
  }
  if self.direct_solve_method != prev.direct_solve_method {
    raise SolverError::SettingsError("Immutable setting: direct_solve_method")
  }
  if self.presolve_enable != prev.presolve_enable {
    raise SolverError::SettingsError("Immutable setting: presolve_enable")
  }
  if self.input_sparse_dropzeros != prev.input_sparse_dropzeros {
    raise SolverError::SettingsError(
      "Immutable setting: input_sparse_dropzeros",
    )
  }
  if self.chordal_decomposition_enable != prev.chordal_decomposition_enable {
    raise SolverError::SettingsError(
      "Immutable setting: chordal_decomposition_enable",
    )
  }
  if self.chordal_decomposition_merge_method !=
    prev.chordal_decomposition_merge_method {
    raise SolverError::SettingsError(
      "Immutable setting: chordal_decomposition_merge_method",
    )
  }
  if self.chordal_decomposition_compact != prev.chordal_decomposition_compact {
    raise SolverError::SettingsError(
      "Immutable setting: chordal_decomposition_compact",
    )
  }
  if self.chordal_decomposition_complete_dual !=
    prev.chordal_decomposition_complete_dual {
    raise SolverError::SettingsError(
      "Immutable setting: chordal_decomposition_complete_dual",
    )
  }
}

///|
/// Read-only summary of sparse SDP chordal decomposition applied by `DefaultSolver`.
#derive(Debug)
pub(all) struct ChordalSummary {
  is_decomposed : Bool
  init_psd_cones : Int32
  decomposable_psd_cones : Int32
  premerge_psd_cones : Int32
  final_psd_cones : Int32
  original_n : Int32
  original_m : Int32
  decomposed_n : Int32
  decomposed_m : Int32
  clique_dims : Array[Int32]
}

///|
/// Per-iteration solver telemetry snapshot exposed to termination callbacks and `TelemetryCollector`.
#derive(Debug)
pub(all) struct DefaultInfo {
  mut mu : Double
  mut sigma : Double
  mut step_length : Double
  mut iterations : Int32
  mut cost_primal : Double
  mut cost_dual : Double
  mut res_primal : Double
  mut res_dual : Double
  mut res_primal_inf : Double
  mut res_dual_inf : Double
  mut gap_abs : Double
  mut gap_rel : Double
  mut ktratio : Double
  mut prev_cost_primal : Double
  mut prev_cost_dual : Double
  mut prev_res_primal : Double
  mut prev_res_dual : Double
  mut prev_gap_abs : Double
  mut prev_gap_rel : Double
  mut solve_time : Double
  mut status : SolverStatus
  mut linsolver_threads : Int32
  mut linsolver_nnzA : Int32
  mut linsolver_nnzL : Int32
  print_log : Array[String]
}

///|
pub fn DefaultInfo::new() -> DefaultInfo {
  {
    mu: 0.0,
    sigma: 0.0,
    step_length: 0.0,
    iterations: 0,
    cost_primal: 0.0,
    cost_dual: 0.0,
    res_primal: 0.0,
    res_dual: 0.0,
    res_primal_inf: 0.0,
    res_dual_inf: 0.0,
    gap_abs: 0.0,
    gap_rel: 0.0,
    ktratio: 0.0,
    prev_cost_primal: 0.0,
    prev_cost_dual: 0.0,
    prev_res_primal: 0.0,
    prev_res_dual: 0.0,
    prev_gap_abs: 0.0,
    prev_gap_rel: 0.0,
    solve_time: 0.0,
    status: SolverStatus::Unsolved,
    linsolver_threads: 1,
    linsolver_nnzA: 0,
    linsolver_nnzL: 0,
    print_log: [],
  }
}

///|
/// Unscaled primal (`x`), dual (`z`), and slack (`s`) solution produced by `DefaultSolver::solve`.
#derive(Debug)
pub(all) struct DefaultSolution {
  x : Array[Double]
  z : Array[Double]
  s : Array[Double]
  mut status : SolverStatus
  mut obj_val : Double
  mut obj_val_dual : Double
  mut solve_time : Double
  mut iterations : Int32
  mut r_prim : Double
  mut r_dual : Double
}

///|
pub fn DefaultSolution::new(n : Int32, m : Int32) -> DefaultSolution {
  {
    x: Array::make(n, 0.0),
    z: Array::make(m, 0.0),
    s: Array::make(m, 0.0),
    status: SolverStatus::Unsolved,
    obj_val: @double.not_a_number,
    obj_val_dual: @double.not_a_number,
    solve_time: 0.0,
    iterations: 0,
    r_prim: @double.not_a_number,
    r_dual: @double.not_a_number,
  }
}

///|
/// Lightweight monotonic deadline guard for hard `time_limit` enforcement.
/// When `start` is `None` (`time_limit == inf`), `is_expired()` has zero clock overhead.
priv struct TimeBudget {
  start : @bench.Timestamp?
  limit_us : Double
}

///|
fn TimeBudget::unlimited() -> TimeBudget {
  { start: None, limit_us: @double.infinity, }
}

///|
fn TimeBudget::from_seconds(
  start : @bench.Timestamp,
  time_limit_s : Double,
) -> TimeBudget {
  if !time_limit_s.is_finite() {
    { start: None, limit_us: @double.infinity, }
  } else {
    // Reserve a small post-processing pad (min(180ms, 5% of time_limit)) so
    // unscale + post_process + large-d inner checks complete strictly within `time_limit` (0 overruns).
    let pad_s = @cmp.minimum(0.18, @cmp.maximum(0.0, time_limit_s * 0.05))
    let eff_s = @cmp.maximum(0.0, time_limit_s - pad_s)
    { start: Some(start), limit_us: eff_s * 1.0e6, }
  }
}

///|
fn TimeBudget::is_expired(self : TimeBudget) -> Bool {
  match self.start {
    None => false
    Some(st) => @bench.monotonic_clock_end(st) >= self.limit_us
  }
}
