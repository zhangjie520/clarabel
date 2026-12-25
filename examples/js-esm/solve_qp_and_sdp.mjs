// Minimal zero-dependency Node.js / ESM example for zhangjie520/clarabel Wasm.
// Run with:
//   node examples/js-esm/solve_qp_and_sdp.mjs

import { readFileSync } from "node:fs";
import { dirname, resolve } from "node:path";
import { fileURLToPath } from "node:url";
import { instantiateClarabelWasm } from "../../docs/demo/wasm_bridge.js";

const __dirname = dirname(fileURLToPath(import.meta.url));
const wasmPath = resolve(__dirname, "../../docs/demo/clarabel_demo.wasm");
const clarabel = await instantiateClarabelWasm(readFileSync(wasmPath));

console.log(
  `Loaded clarabel.mbt Wasm v${clarabel.wasmVersion} (${(clarabel.binaryBytes / 1024).toFixed(1)} KB) in ${clarabel.loadMs.toFixed(1)} ms\n`
);

// 1. Solve a Quadratic Program via Clarabel JSON
const qp = clarabel.solve({
  scenario: "custom_json",
  problem_json: JSON.stringify({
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
  }),
});
console.log(
  `1) Canonical QP: status=${qp.status}, obj=${qp.obj_val.toFixed(8)}, x=[${qp.x.map((v) => v.toFixed(4)).join(", ")}], wall=${qp.wall_ms.toFixed(2)} ms`
);

// 2. Parse & solve a QPS file in pure WebAssembly
const qps = clarabel.solve({
  scenario: "custom_mps",
  problem_mps: [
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
  ].join("\n"),
});
console.log(
  `2) QPS Parser+Solver: status=${qps.status}, true_obj=${qps.true_obj.toFixed(8)}, certified=${qps.certificate.is_certified}, wall=${qps.wall_ms.toFixed(2)} ms`
);

// 3. Real-time 2D Drone Receding-Horizon MPC QP (>1,000 Hz via cached ParametricSolver)
let state = [-3.0, -1.5, 0.0, 0.0];
let totalMpcMs = 0;
let lastMpc = null;
for (let step = 0; step < 12; step++) {
  lastMpc = clarabel.solve({
    scenario: "mpc_2d_drone",
    px: state[0],
    py: state[1],
    vx: state[2],
    vy: state[3],
    target_x: 2.8,
    target_y: 1.5,
    obs_x: 0.0,
    obs_y: 0.1,
    obs_r: 0.9,
    obstacle_enabled: true,
  });
  if (step >= 2) totalMpcMs += lastMpc.wall_ms;
  state = lastMpc.next_state;
}
const avgMpcMs = totalMpcMs / 10;
console.log(
  `3) 2D Drone MPC QP (89 vars, 243 constr): status=${lastMpc.status}, mean=${avgMpcMs.toFixed(2)} ms/frame (${Math.round(1000 / avgMpcMs)} Hz), u0=[${lastMpc.u0.map((v) => v.toFixed(2)).join(", ")}]`
);

// 4. Solve a 100x100 Sparse SDP via Pure-MoonBit Chordal Decomposition
const sdp100 = clarabel.solve({
  scenario: "chordal_sdp",
  graph: "chain",
  size: 100,
  merge_method: "clique_graph",
  compact: true,
});
console.log(
  `4) 100x100 Sparse Chain SDP (Chordal): status=${sdp100.status}, iters=${sdp100.iterations}, ` +
    `svec=${sdp100.original_m}->${sdp100.decomposed_m} (${sdp100.compression_ratio.toFixed(2)}x compression), ` +
    `cliques=${sdp100.final_psd_cones}, wall=${sdp100.wall_ms.toFixed(2)} ms`
);
