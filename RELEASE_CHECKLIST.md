# Mooncakes.io Release & Hackathon Verification Checklist (`zhangjie520/clarabel` v0.5.0)

Final release verification ledger for publishing `zhangjie520/clarabel@0.5.0` to [mooncakes.io](https://mooncakes.io/docs/zhangjie520/clarabel) and confirming the live 60fps WebAssembly workbench on GitHub Pages.

## 1. Automated Engineering & Registry Gates (Verified)

- [x] **MoonBit primary language & toolchain**: 100% pure MoonBit, zero FFI, `moonc >= 1.0.0-rc1` (verified on `v1.0.0-rc2` & `v1.0.0-rc3`).
- [x] **`moon.mod` metadata complete**:
  - `name = "zhangjie520/clarabel"`
  - `version = "0.5.0"`
  - `license = "Apache-2.0"`
  - `repository = "https://github.com/zhangjie520/clarabel"`
  - `readme = "README.mbt.md"`
  - `preferred_target = "wasm"`
  - `description` & 10 discoverable `keywords` populated
- [x] **OSI License & Upstream Attribution**: `LICENSE` (`Apache-2.0`) and `NOTICE` (explicit attribution to `oxfordcontrol/Clarabel.rs v0.11.1`) at repository root.
- [x] **Complete Feature Coverage (7/7 Cones + Chordal SDP + Parsers)**:
  - All 7 upstream cones (`Zero`, `Nonnegative`, `SecondOrder`, `Exponential`, `Power`, `GenPower`, `PSDTriangle`)
  - Sparse SDP Chordal Decomposition (`chordal.mbt`: `"none"` / `"parent_child"` / `"clique_graph"`, compact & standard, Vandenberghe-Andersen dual PSD completion)
  - Zero-traversal CSR QDLDL + identity KKT cache + streaming `ParametricSolver`
  - Pure-MoonBit MPS/QPS (`parse_mps`) & SDPA `.dat-s` (`parse_sdpa`) parsers + Clarabel.rs JSON I/O
  - Independent KKT & Farkas certificate verifier (`verify_solution`)
- [x] **Formatting & Interface Snapshots**: `moon fmt --check` clean; `moon info` refreshed across root and all `cmd/*` packages; Mooncakes doc comments populated on core user APIs.
- [x] **Strict Multi-Target CI**: `moon check --deny-warn --target all` (0 warnings, 0 errors) + `moon test --target all --release` (**125 / 125 passed, 0 failed**) across **3 OS (`ubuntu-latest`, `macos-latest`, `windows-latest`) × 4 Targets (`wasm`, `wasm-gc`, `js`, `native`) = 12 / 12 GREEN**.
- [x] **Coverage & Industrial Parity**: **92.0%+ overall line coverage** (**93.7% core**), **64 / 64** industrial sparse problems solved & strictly certified (`1.37×` Native/Rust geomean, `61/64` exact iteration match, `max |Δobj| = 2.99e-09`, up to `n = 2,000, m = 6,048`), **`176.7×`** Chordal SDP speedup on `30×30`, **`1.005×`** Rust parity on `100×100` PSD; transparent limits documented in [`LIMITATIONS.md`](./LIMITATIONS.md).
- [x] **Runnable Examples & Flagship 60fps Pure-Wasm Workbench v3**:
  - `moon run cmd/main` (4 real-world scenarios, all `[CERTIFIED]`)
  - `node examples/js-esm/solve_qp_and_sdp.mjs` (zero-dependency Node.js ESM + TypeScript definitions `docs/demo/clarabel.d.ts`)
  - `bash scripts/build_wasm_demo.sh` (`466.3 KB` `docs/demo/clarabel_demo.wasm`: **>1,200 Hz** 2D Drone MPC, `100×100` Chordal SDP in `~12 ms`, 12-case live browser benchmark suite, passing `docs/demo/verify_wasm_demo.mjs`)
- [x] **Registry Publication**: `moon package --list`, `moon publish --dry-run` (`202 Accepted`), and live `moon publish` (`200 OK` on `https://mooncakes.io/docs/zhangjie520/clarabel`).
- [x] **GitHub Pages Live**: `https://zhangjie520.github.io/clarabel/demo/` (`HTTP/2 200`).
- [x] **Security / Leak Scan**: Zero private local paths or secrets in tracked files.

## 2. Publish Command

```bash
moon login && moon publish
```
