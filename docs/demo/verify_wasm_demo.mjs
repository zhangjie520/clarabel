// Automated Node.js end-to-end verification of `docs/demo/clarabel_demo.wasm`
// through `docs/demo/wasm_bridge.js`.
import { readFileSync } from "node:fs";
import { dirname, join } from "node:path";
import { fileURLToPath } from "node:url";
import { instantiateClarabelWasm } from "./wasm_bridge.js";

const __dirname = dirname(fileURLToPath(import.meta.url));
const wasmBytes = readFileSync(join(__dirname, "clarabel_demo.wasm"));

function assert(cond, msg) {
  if (!cond) {
    throw new Error(`ASSERTION FAILED: ${msg}`);
  }
}

const solver = await instantiateClarabelWasm(wasmBytes);
assert(solver.wasmVersion === 1, `unexpected wasmVersion ${solver.wasmVersion}`);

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

console.log(
  `[WASM DEMO E2E PASS] size=${(solver.binaryBytes / 1024).toFixed(1)}KB ` +
    `portfolio=${pRes.wall_ms.toFixed(2)}ms maxcut_c5=${mC5.wall_ms.toFixed(2)}ms ` +
    `maxcut_8=${m8.wall_ms.toFixed(2)}ms maxent=${eRes.wall_ms.toFixed(2)}ms custom=${cRes.wall_ms.toFixed(2)}ms`
);
