# Mooncakes.io Release & Hackathon Verification Checklist (`zhangjie520/clarabel` v0.6.0)

Final release verification ledger for publishing `zhangjie520/clarabel@0.6.0` to [mooncakes.io](https://mooncakes.io/docs/zhangjie520/clarabel) and confirming the live pure-Wasm browser workbench on GitHub Pages.

## 1. Automated Engineering & Registry Gates (Verified)

- [x] **MoonBit primary language & toolchain**: 100% pure MoonBit, zero FFI, `moonc >= 1.0.0-rc1` (verified across Linux, macOS, Windows).
- [x] **`moon.mod` metadata complete**:
  - `name = "zhangjie520/clarabel"`
  - `version = "0.6.0"`
  - `license = "Apache-2.0"`
  - `repository = "https://github.com/zhangjie520/clarabel"`
  - `readme = "README.mbt.md"`
  - `preferred_target = "wasm"`
  - `description` & 10 discoverable `keywords` populated
- [x] **OSI License & Upstream Attribution**: `LICENSE` (`Apache-2.0`) and `NOTICE` (explicit attribution to `oxfordcontrol/Clarabel.rs v0.11.1`) at repository root.
- [x] **Complete Feature Coverage (7/7 Cones + Chordal SDP + Real Standard File Parsers)**:
  - All 7 upstream cones (`Zero`, `Nonnegative`, `SecondOrder`, `Exponential`, `Power`, `GenPower`, `PSDTriangle`)
  - Sparse SDP Chordal Decomposition (`chordal.mbt`: `"none"` / `"parent_child"` / `"clique_graph"`, compact & standard, Vandenberghe-Andersen dual PSD completion, plus `v0.6.0` **Non-Expansive Chordal Gate** fixing near-dense hub-star over-expansion on real SDPLIB `control1`/`control2`)
  - Zero-traversal CSR QDLDL + identity KKT cache + streaming `ParametricSolver`
  - Pure-MoonBit MPS/QPS (`parse_mps`, free-format + IBM fixed-column embedded spaces) & SDPA `.dat-s` (`parse_sdpa`) parsers + Clarabel.rs JSON I/O
  - Independent unscaled KKT & Farkas (`PrimalInfeasible` + `DualInfeasible`) certificate verifier (`verify_solution`)
- [x] **Pre-Registered Real-World Third-Party Suite (`THIRD_PARTY_BENCHMARKS.md`)**: **36 unmodified public files** (12 Netlib LP + 12 Maros-Mészáros QP + 12 SDPLIB 1.2) with pinned SHA256 hashes, independent SciPy HiGHS 1.13.1 checks, raw unscaled residuals, `0` false `Solved` statuses, and full failure/degradation postmortem.
- [x] **Strict Multi-Target CI + Automated Doc Consistency Gate**:
  - `moon fmt --check`, `moon info`, `moon check --deny-warn --target all` (0 warnings, 0 errors)
  - `moon test --target all --release` (**129 / 129 passed, 0 failed**) across **3 OS × 4 Targets = 12 / 12 GREEN**
  - `python3 scripts/check_docs_consistency.py` enforcing single-source-of-truth version/metric parity and zero private path leaks
- [x] **Coverage & Synthetic Stress Parity**: **92.2% overall line coverage (`93.5%` core)**, **66 / 66** synthetic stress & scale problems solved & certified (including `PrimalInfeasible` + `DualInfeasible`, up to `n = 2,000, m = 6,048`), transparent scaling limits in [`LIMITATIONS.md`](./LIMITATIONS.md).
- [x] **Runnable Examples & Pure-Wasm Browser Workbench v4**:
  - `moon run cmd/main` (4 real-world scenarios, all `[CERTIFIED]`)
  - `node examples/js-esm/solve_qp_and_sdp.mjs` (zero-dependency Node.js ESM + TypeScript definitions `docs/demo/clarabel.d.ts`)
  - `bash scripts/build_wasm_demo.sh` (`478.9 KB` `docs/demo/clarabel_demo.wasm`, Wasm v4: client-side `.mps`/`.qps`/`.dat-s`/`.json` drag-and-drop, 5 bundled unmodified Netlib/MM/SDPLIB files with published refs, separate Wasm `solve_ms` vs browser `frame_ms` p50/p95 HUD, and live `PrimalInfeasible` fault-injection stopping motion with Farkas certificate — verified by `node docs/demo/verify_wasm_demo.mjs`)
- [x] **Isolated External Consumer Verification**: Verified in a fresh standalone directory installing `zhangjie520/clarabel` strictly from `mooncakes.io` (`moon add zhangjie520/clarabel`, zero local path references) — template in [`examples/mooncakes-consumer/`](./examples/mooncakes-consumer/).
- [x] **Registry & GitHub Pages Publication**: `moon package --list`, `moon publish --dry-run`, live `moon publish` (`https://mooncakes.io/docs/zhangjie520/clarabel`), and live GitHub Pages (`https://zhangjie520.github.io/clarabel/demo/`).

## 2. Publish Command

```bash
moon login && moon publish
```
