// TypeScript declarations for the zero-dependency pure-MoonBit WebAssembly bridge
// (`docs/demo/wasm_bridge.js` + `docs/demo/clarabel_demo.wasm`).

export interface IterationTelemetryEntry {
  iter: number;
  mu: number;
  sigma: number;
  alpha: number;
  cost_primal: number;
  cost_dual: number;
  res_primal: number;
  res_dual: number;
  gap_abs: number;
  gap_rel: number;
}

export interface CertificateReportJson {
  is_certified: boolean;
  is_strict_certified: boolean;
  status: string;
  primal_obj: number;
  dual_obj: number;
  primal_residual_inf: number;
  dual_residual_inf: number;
  primal_residual_rel: number;
  dual_residual_rel: number;
  componentwise_primal_err: number;
  componentwise_dual_err: number;
  worst_primal_row: number;
  worst_dual_col: number;
  complementarity_abs: number;
  duality_gap_abs: number;
  max_primal_cone_violation: number;
  max_dual_cone_violation: number;
  summary: string;
}

export interface ClarabelErrorResponse {
  ok: false;
  error: string;
  wall_ms: number;
}

export interface Mpc2dDroneRequest {
  scenario: "mpc_2d_drone";
  px?: number;
  py?: number;
  vx?: number;
  vy?: number;
  target_x?: number;
  target_y?: number;
  obs_x?: number;
  obs_y?: number;
  obs_r?: number;
  obstacle_enabled?: boolean;
  u_max?: number;
  v_max?: number;
  sim_dt?: number;
  wind_x?: number;
  wind_y?: number;
  include_telemetry?: boolean;
  inject_infeasible?: boolean;
}

export interface Mpc2dDroneResponse {
  ok: true;
  scenario: "mpc_2d_drone";
  status: string;
  infeasible_fault: boolean;
  fault_reason?: string;
  target_blocked: boolean;
  iterations: number;
  solve_us: number;
  solve_time_ms: number;
  obj_val: number;
  r_prim: number;
  r_dual: number;
  n_vars: number;
  n_constraints: number;
  horizon: number;
  traj_x: number[];
  traj_y: number[];
  u0: [number, number];
  next_state: [number, number, number, number];
  slack_eps: number;
  obstacle_active: boolean;
  plane_nx: number;
  plane_ny: number;
  plane_rhs: number;
  telemetry?: IterationTelemetryEntry[];
  certificate?: CertificateReportJson;
  wall_ms: number;
}

export interface ChordalSdpRequest {
  scenario: "chordal_sdp";
  graph?: "chain" | "ladder" | "ring" | "arrow";
  size?: number;
  merge_method?: "clique_graph" | "parent_child" | "none";
  compact?: boolean;
  compare_dense?: boolean;
}

export interface ChordalSdpResponse {
  ok: true;
  scenario: "chordal_sdp";
  graph: string;
  size: number;
  n_edges: number;
  merge_method: string;
  compact: boolean;
  status: string;
  iterations: number;
  solve_time_ms: number;
  obj_val: number;
  obj_val_dual: number;
  r_prim: number;
  r_dual: number;
  is_decomposed: boolean;
  init_psd_cones: number;
  premerge_psd_cones: number;
  final_psd_cones: number;
  original_m: number;
  decomposed_m: number;
  max_clique_dim: number;
  compression_ratio: number;
  clique_dims: number[];
  edges: [number, number][];
  telemetry: IterationTelemetryEntry[];
  certificate?: CertificateReportJson;
  dense_status?: string;
  dense_iterations?: number;
  dense_solve_time_ms?: number;
  dense_obj_val?: number;
  dense_obj_diff?: number;
  dense_speedup?: number;
  wall_ms: number;
}

export interface CustomJsonRequest {
  scenario: "custom_json";
  problem_json: string;
  genpow_normalized_barrier?: boolean;
  genpow_primal_dual_scaling?: boolean;
  genpow_third_order_correction?: boolean;
}

export interface LyapunovLmiRequest {
  scenario: "lyapunov_lmi";
  preset?: "oscillator_2d" | "attitude_3d" | "unstable_2d";
  damping?: number;
  stiffness?: number;
  min_eig?: number;
}

export interface LyapunovLmiResponse {
  ok: true;
  scenario: "lyapunov_lmi";
  preset: string;
  n_states: number;
  a_sys: number[][];
  p_matrix: number[][];
  min_p_eig: number | null;
  max_lyap_deriv_eig: number | null;
  decay_rate_bound: number;
  is_stable: boolean;
  status: string;
  iterations: number;
  solve_time_ms: number;
  obj_val: number;
  x: number[];
  s: number[];
  z: number[];
  problem_json: string;
  telemetry: IterationTelemetryEntry[];
  certificate: CertificateReportJson;
  wall_ms: number;
}

export interface CustomMpsRequest {
  scenario: "custom_mps";
  problem_mps: string;
}

export interface CustomSdpaRequest {
  scenario: "custom_sdpa";
  problem_sdpa: string;
}

export interface PortfolioRequest {
  scenario: "portfolio";
  risk_aversion?: number;
  max_volatility?: number;
  max_weight?: number;
  returns?: number[];
}

export interface MaxCutRequest {
  scenario: "maxcut";
  graph?: "c5" | "k4" | "prism6" | "mobius8";
  chord_weight?: number;
}

export interface MaxEntRequest {
  scenario: "maxent";
  n_states?: number;
  target_mean?: number;
}

export interface BenchCaseRequest {
  scenario: "bench_case";
  case_id:
    | "qp_3x3"
    | "sparse_lp_n200"
    | "socp_portfolio_10d"
    | "expcone_maxent_5"
    | "powercone_pnorm_10"
    | "genpower_pnorm_8"
    | "sdp_maxcut_6x6"
    | "sdp_mobius_8x8"
    | "parametric_frontier_10pt"
    | "mpc_12step"
    | "sdp_chordal_chain_30"
    | "sdp_chordal_ladder_60";
  repeats?: number;
}

export type ClarabelWasmRequest =
  | Mpc2dDroneRequest
  | LyapunovLmiRequest
  | ChordalSdpRequest
  | PortfolioRequest
  | MaxCutRequest
  | MaxEntRequest
  | CustomJsonRequest
  | CustomMpsRequest
  | CustomSdpaRequest
  | BenchCaseRequest;

export interface ClarabelWasmInstance {
  readonly wasmVersion: number;
  readonly binaryBytes: number;
  readonly loadMs: number;
  solve(requestObj: Mpc2dDroneRequest): Mpc2dDroneResponse | ClarabelErrorResponse;
  solve(requestObj: LyapunovLmiRequest): LyapunovLmiResponse | ClarabelErrorResponse;
  solve(requestObj: ChordalSdpRequest): ChordalSdpResponse | ClarabelErrorResponse;
  solve(requestObj: ClarabelWasmRequest): Record<string, unknown> & { ok: boolean; wall_ms: number };
}

/**
 * Instantiate the compiled pure-MoonBit WebAssembly module from raw bytes
 * (works in Node.js, Deno, Bun, Cloudflare Workers, and browsers).
 */
export function instantiateClarabelWasm(
  wasmBytes: ArrayBuffer | Uint8Array
): Promise<ClarabelWasmInstance>;

/**
 * Fetch and instantiate `clarabel_demo.wasm` in browser environments.
 */
export function loadClarabelWasm(wasmUrl?: string): Promise<ClarabelWasmInstance>;
