// Automated Node.js end-to-end verification of `docs/demo/clarabel_demo.wasm`
// through `docs/demo/wasm_bridge.js`.
import { readFileSync } from "node:fs";
import { dirname, join } from "node:path";
import { fileURLToPath } from "node:url";
import { instantiateClarabelWasm } from "./wasm_bridge.js";
import { REAL_STANDARD_FILES } from "./real_standard_files.js";
import { GENPOW_CHALLENGE_CASES } from "./genpow_reversals.js";

const __dirname = dirname(fileURLToPath(import.meta.url));
const wasmBytes = readFileSync(join(__dirname, "clarabel_demo.wasm"));

function assert(cond, msg) {
  if (!cond) {
    throw new Error(`ASSERTION FAILED: ${msg}`);
  }
}

const solver = await instantiateClarabelWasm(wasmBytes);
assert(solver.wasmVersion === 5, `unexpected wasmVersion ${solver.wasmVersion}`);

// 0. Fault-injection check: conflicting hard corridor must return certified PrimalInfeasible & halt motion
const faultRes = solver.solve({
  scenario: "mpc_2d_drone",
  px: -1.5,
  py: 0.4,
  vx: 1.2,
  vy: -0.4,
  target_x: 2.0,
  target_y: 1.0,
  inject_infeasible: true,
});
assert(
  faultRes.ok === true &&
    faultRes.status === "PrimalInfeasible" &&
    faultRes.infeasible_fault === true &&
    faultRes.certificate.is_certified === true &&
    faultRes.traj_x.length === 0 &&
    faultRes.next_state[2] === 0 &&
    faultRes.next_state[3] === 0,
  `fault injection failed: ${JSON.stringify(faultRes)}`
);

// 0a. 60fps 2D Drone MPC closed-loop obstacle avoidance (25 frames)
let drone = [-3.2, -1.4, 0.0, 0.0];
let mpcTotalWallMs = 0;
let mpcFirst = null;
for (let step = 0; step < 25; step++) {
  const mpcRes = solver.solve({
    scenario: "mpc_2d_drone",
    px: drone[0],
    py: drone[1],
    vx: drone[2],
    vy: drone[3],
    target_x: 2.8,
    target_y: 1.5,
    obs_x: 0.0,
    obs_y: 0.1,
    obs_r: 0.9,
    obstacle_enabled: true,
    u_max: 4.5,
    v_max: 3.2,
    sim_dt: 0.06,
    include_telemetry: step === 0,
  });
  assert(mpcRes.ok === true && mpcRes.status === "Solved", `mpc step ${step} solved: ${mpcRes.error || mpcRes.status}`);
  assert(mpcRes.traj_x.length === 15 && mpcRes.traj_y.length === 15, "mpc 15-point horizon");
  if (step === 0) {
    assert(mpcRes.telemetry.length >= 2, "mpc telemetry present");
    mpcFirst = mpcRes;
  } else {
    mpcTotalWallMs += mpcRes.wall_ms;
  }
  drone = mpcRes.next_state;
  const obsDist = Math.hypot(drone[0] - 0.0, drone[1] - 0.1);
  assert(obsDist >= 0.85, `mpc collision avoidance violated at step ${step}: dist=${obsDist}`);
}
const mpcMeanMs = mpcTotalWallMs / 24;
const startDist = Math.hypot(-3.2 - 2.8, -1.4 - 1.5);
const endDist = Math.hypot(drone[0] - 2.8, drone[1] - 1.5);
assert(endDist < startDist * 0.75, `mpc should converge toward target: start=${startDist} end=${endDist}`);

// 0b. Live Sparse SDP Chordal Decomposition Lab (30x30 dense compare + 100x100 chain)
const ch30 = solver.solve({
  scenario: "chordal_sdp",
  graph: "chain",
  size: 30,
  merge_method: "clique_graph",
  compact: true,
  compare_dense: true,
});
assert(ch30.ok === true && ch30.status === "Solved", `chordal 30 solved: ${ch30.error || ch30.status}`);
assert(ch30.is_decomposed === true, "chordal 30 decomposed");
assert(ch30.certificate.is_certified === true, "chordal 30 certified");
assert(ch30.dense_obj_diff <= 1e-6, `chordal vs dense diff ${ch30.dense_obj_diff}`);
assert(ch30.compression_ratio > 2.5, `chordal 30 compression ${ch30.compression_ratio}`);

const ch100 = solver.solve({
  scenario: "chordal_sdp",
  graph: "chain",
  size: 100,
  merge_method: "clique_graph",
  compact: true,
});
assert(ch100.ok === true && ch100.status === "Solved", `chordal 100 solved: ${ch100.error || ch100.status}`);
assert(ch100.is_decomposed === true && ch100.original_m === 5050, "chordal 100 decomposed from 5050 svec");
assert(ch100.compression_ratio > 8.0, `chordal 100 compression ${ch100.compression_ratio}`);

// 1. Portfolio SOCP + 12-point frontier
const pRes = solver.solve({
  scenario: "portfolio",
  risk_aversion: 0.25,
  max_volatility: 0.12,
  max_weight: 0.45,
});
assert(pRes.ok === true, "portfolio ok");
assert(pRes.status === "Solved", `portfolio status ${pRes.status}`);
assert(pRes.certificate.is_certified === true, "portfolio certified");
assert(pRes.frontier.length === 12, "portfolio 12 frontier points");
assert(pRes.telemetry.length >= 2, "portfolio telemetry non-empty");
assert(Math.abs(pRes.volatility - 0.12) <= 1e-4, `portfolio vol ${pRes.volatility}`);

// 2. Max-Cut SDP (C5 and Mobius-8)
const mC5 = solver.solve({ scenario: "maxcut", graph: "c5", chord_weight: 1.0 });
assert(mC5.ok === true && mC5.status === "Solved", "maxcut c5 solved");
assert(mC5.certificate.is_certified === true, "maxcut c5 certified");
assert(Math.abs(mC5.sdp_upper_bound - 4.522542486) <= 1e-5, `c5 sdp bound ${mC5.sdp_upper_bound}`);
assert(mC5.rounded_cut_value === 4, `c5 rounded cut ${mC5.rounded_cut_value}`);

const m8 = solver.solve({ scenario: "maxcut", graph: "mobius8", chord_weight: 1.4 });
assert(m8.ok === true && m8.status === "Solved", "maxcut mobius8 solved");
assert(m8.certificate.is_certified === true, "maxcut mobius8 certified");
assert(m8.approx_ratio >= 0.878, `mobius8 approx ratio ${m8.approx_ratio}`);

// 3. Max-Entropy ExponentialCone
const eRes = solver.solve({ scenario: "maxent", n_states: 6, target_mean: 4.5 });
assert(eRes.ok === true && eRes.status === "Solved", "maxent solved");
assert(eRes.certificate.is_certified === true, "maxent certified");
assert(eRes.probabilities.length === 6, "maxent 6 probs");
assert(Math.abs(eRes.realized_mean - 4.5) <= 1e-5, `maxent mean ${eRes.realized_mean}`);

// 4. Custom Clarabel JSON
const customProb = JSON.stringify({
  P: { m: 2, n: 2, colptr: [0, 1, 3], rowval: [0, 0, 1], nzval: [4.0, 1.0, 2.0] },
  q: [1.0, 1.0],
  A: {
    m: 6,
    n: 2,
    colptr: [0, 4, 8],
    rowval: [0, 1, 3, 4, 0, 2, 3, 5],
    nzval: [-1.0, -1.0, 1.0, 1.0, -1.0, -1.0, 1.0, 1.0],
  },
  b: [-1.0, 0.0, 0.0, 1.0, 0.7, 0.7],
  cones: [{ NonnegativeConeT: 6 }],
});
const cRes = solver.solve({ scenario: "custom_json", problem_json: customProb });
assert(cRes.ok === true && cRes.status === "Solved", `custom json solved: ${cRes.error || cRes.status}`);
assert(Math.abs(cRes.obj_val - 1.88) <= 1e-6, `custom obj ${cRes.obj_val}`);
assert(cRes.telemetry.length >= 2, "custom telemetry");

// 5. Custom MPS / QPS parser & solver
const sampleQps = [
  "NAME CLARABEL_QP",
  "ROWS",
  " N OBJ",
  " E SUM1",
  "COLUMNS",
  " X1 OBJ 1.0 SUM1 1.0",
  " X2 OBJ 1.0 SUM1 1.0",
  "RHS",
  " B SUM1 1.0",
  "BOUNDS",
  " UP BND X1 0.7",
  " UP BND X2 0.7",
  "QUADOBJ",
  " X1 X1 4.0",
  " X2 X1 1.0",
  " X2 X2 2.0",
  "ENDATA",
].join("\n");
const mpsRes = solver.solve({ scenario: "custom_mps", problem_mps: sampleQps });
assert(mpsRes.ok === true && mpsRes.status === "Solved", `custom mps solved: ${mpsRes.error || mpsRes.status}`);
assert(mpsRes.certificate.is_certified === true, "custom mps certified");
assert(Math.abs(mpsRes.true_obj - 1.88) <= 1e-6, `custom mps obj ${mpsRes.true_obj}`);
assert(Array.isArray(mpsRes.s) && Array.isArray(mpsRes.z) && mpsRes.s.length > 0, "custom mps exports s and z");

// 6. Custom SDPA .dat-s parser & solver (C5 Max-Cut SDP)
const sampleSdpa = [
  '" C5 Max-Cut SDP',
  "5 = mDIM",
  "1 = nBLOCK",
  "5 = bLOCKsTRUCT",
  "1.0 1.0 1.0 1.0 1.0",
  "0 1 1 1 0.5",
  "0 1 2 2 0.5",
  "0 1 3 3 0.5",
  "0 1 4 4 0.5",
  "0 1 5 5 0.5",
  "0 1 1 2 -0.25",
  "0 1 2 3 -0.25",
  "0 1 3 4 -0.25",
  "0 1 4 5 -0.25",
  "0 1 1 5 -0.25",
  "1 1 1 1 1.0",
  "2 1 2 2 1.0",
  "3 1 3 3 1.0",
  "4 1 4 4 1.0",
  "5 1 5 5 1.0",
].join("\n");
const sdpaRes = solver.solve({ scenario: "custom_sdpa", problem_sdpa: sampleSdpa });
assert(sdpaRes.ok === true && sdpaRes.status === "Solved", `custom sdpa solved: ${sdpaRes.error || sdpaRes.status}`);
assert(sdpaRes.certificate.is_certified === true, "custom sdpa certified");
assert(Math.abs(sdpaRes.obj_val - 4.522542486) <= 1e-5, `custom sdpa obj ${sdpaRes.obj_val}`);
assert(sdpaRes.slack_blocks.length === 1 && sdpaRes.slack_blocks[0].length === 5, "custom sdpa 5x5 block");
assert(Array.isArray(sdpaRes.s) && Array.isArray(sdpaRes.z) && sdpaRes.s.length > 0, "custom sdpa exports s and z");

// 6a. Control-system Lyapunov Stability LMI (stable 2D, stable 3D, unstable Farkas certificate)
const lyap2d = solver.solve({ scenario: "lyapunov_lmi", preset: "oscillator_2d", stiffness: 2.0, damping: 3.0 });
assert(
  lyap2d.ok === true && lyap2d.status === "Solved" && lyap2d.is_stable === true && lyap2d.certificate.is_certified === true,
  `lyapunov 2D stable failed: ${JSON.stringify(lyap2d)}`
);
assert(Math.abs(lyap2d.obj_val - 1.5) <= 1e-5, `lyapunov 2D trace(P) expected 1.5, got ${lyap2d.obj_val}`);
const lyap3d = solver.solve({ scenario: "lyapunov_lmi", preset: "attitude_3d" });
assert(lyap3d.ok === true && lyap3d.status === "Solved" && lyap3d.is_stable === true && lyap3d.certificate.is_certified === true, "lyapunov 3D stable");
const lyapUnstab = solver.solve({ scenario: "lyapunov_lmi", preset: "unstable_2d" });
assert(
  lyapUnstab.ok === true && lyapUnstab.status === "PrimalInfeasible" && lyapUnstab.is_stable === false && lyapUnstab.certificate.is_certified === true,
  `lyapunov 2D unstable Farkas proof failed: ${JSON.stringify(lyapUnstab)}`
);

// 6b. All 5 Unmodified Third-Party Standard Files (Netlib, Maros-Meszaros, SDPLIB) in Wasm
let realStdTotalMs = 0;
for (const rf of REAL_STANDARD_FILES) {
  const req =
    rf.format === "sdpa"
      ? { scenario: "custom_sdpa", problem_sdpa: rf.content }
      : { scenario: "custom_mps", problem_mps: rf.content };
  const rRes = solver.solve(req);
  assert(
    rRes.ok === true && rRes.status === "Solved",
    `real standard file ${rf.id} solved: ${rRes.error || rRes.status}`
  );
  assert(
    rRes.certificate && rRes.certificate.is_certified === true,
    `real standard file ${rf.id} certified`
  );
  const compObj = rf.format === "sdpa" ? rRes.obj_val : rRes.true_obj;
  const relErr = Math.abs(compObj - rf.ref_obj) / Math.max(1.0, Math.abs(rf.ref_obj));
  assert(
    relErr <= 1e-4,
    `real standard file ${rf.id} ref parity: got=${compObj} ref=${rf.ref_obj} relErr=${relErr}`
  );
  realStdTotalMs += rRes.wall_ms;
}

// 7. All 12 Live Wasm Benchmark Suite cases (incl. Chordal 30x30 & 60x60 SDP)
const benchIds = [
  "qp_3x3",
  "sparse_lp_n200",
  "socp_portfolio_10d",
  "expcone_maxent_5",
  "powercone_pnorm_10",
  "genpower_pnorm_8",
  "sdp_maxcut_6x6",
  "sdp_mobius_8x8",
  "parametric_frontier_10pt",
  "mpc_12step",
  "sdp_chordal_chain_30",
  "sdp_chordal_ladder_60",
];
let benchTotalMs = 0;
for (const cid of benchIds) {
  const bRes = solver.solve({ scenario: "bench_case", case_id: cid, repeats: 2 });
  assert(bRes.ok === true && bRes.status === "Solved", `bench ${cid} solved: ${bRes.error || bRes.status}`);
  assert(bRes.is_certified === true, `bench ${cid} certified`);
  assert(Math.abs(bRes.obj_val - bRes.rust_ref_obj) <= 1e-4, `bench ${cid} obj parity: ${bRes.obj_val} vs ${bRes.rust_ref_obj}`);
  benchTotalMs += bRes.wall_ms;
}

// 8. GenPowerCone Reversal Lab E2E: gp500_112 & app_cd50_bea_sectors (Full ON vs Norm-Only OFF)
const gp112 = GENPOW_CHALLENGE_CASES.find((c) => c.id === "gp500_112");
const gp112Full = solver.solve({
  scenario: "custom_json",
  problem_json: gp112.json,
  genpow_normalized_barrier: true,
  genpow_primal_dual_scaling: true,
  genpow_third_order_correction: true,
});
assert(
  gp112Full.ok === true && gp112Full.status === "Solved" && gp112Full.certificate.is_certified === true,
  `gp500_112 Full ON should solve & certify: ${JSON.stringify(gp112Full)}`
);
const gp112NoPd = solver.solve({
  scenario: "custom_json",
  problem_json: gp112.json,
  genpow_normalized_barrier: true,
  genpow_primal_dual_scaling: false,
  genpow_third_order_correction: false,
});
assert(
  gp112NoPd.ok === true && gp112NoPd.status !== "Solved",
  `gp500_112 Norm-Only (PD=OFF, 3rd=OFF) should demonstrate stall: got ${gp112NoPd.status}`
);
const cd50 = GENPOW_CHALLENGE_CASES.find((c) => c.id === "app_cd50_bea_sectors");
const cd50Full = solver.solve({
  scenario: "custom_json",
  problem_json: cd50.json,
  genpow_normalized_barrier: true,
  genpow_primal_dual_scaling: true,
  genpow_third_order_correction: true,
});
assert(
  cd50Full.ok === true && cd50Full.status === "Solved" && cd50Full.certificate.is_certified === true,
  `app_cd50_bea_sectors Full ON should solve & certify: ${cd50Full.status}`
);

console.log(
  `[WASM DEMO v5 E2E PASS] size=${(solver.binaryBytes / 1024).toFixed(1)}KB ` +
    `gp112_full=${gp112Full.status}(${gp112Full.iterations}it,${gp112Full.wall_ms.toFixed(1)}ms) ` +
    `gp112_nopd=${gp112NoPd.status}(${gp112NoPd.iterations}it) ` +
    `cd50=${cd50Full.status}(${cd50Full.iterations}it) ` +
    `lyap2d=${lyap2d.status}(trP=${lyap2d.obj_val.toFixed(4)}) lyap_unstab=${lyapUnstab.status}(cert=${lyapUnstab.certificate.is_certified}) ` +
    `fault_cert=${faultRes.status}(${faultRes.certificate.is_certified}) ` +
    `real_std5=${realStdTotalMs.toFixed(2)}ms ` +
    `mpc_2d_solve=${mpcMeanMs.toFixed(2)}ms ` +
    `chordal30=${ch30.wall_ms.toFixed(2)}ms (${ch30.dense_speedup.toFixed(1)}x vs own dense) ` +
    `chordal100=${ch100.wall_ms.toFixed(2)}ms (${ch100.original_m}->${ch100.decomposed_m} svec) ` +
    `portfolio=${pRes.wall_ms.toFixed(2)}ms bench12_2x=${benchTotalMs.toFixed(2)}ms`
);
