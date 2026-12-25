# Mooncakes.io Release & Hackathon Verification Checklist (`zhangjie520/clarabel` v0.7.0)

Final release verification ledger for publishing `zhangjie520/clarabel@0.7.0` to [mooncakes.io](https://mooncakes.io/docs/zhangjie520/clarabel) and confirming the live pure-Wasm browser workbench on GitHub Pages.

## 1. Automated Engineering & Registry Gates (Verified)

- [x] **MoonBit primary language & toolchain**: 100% pure MoonBit, zero FFI, `moonc >= 1.0.0-rc1` (verified across Linux, macOS, Windows).
- [x] **`moon.mod` metadata complete**:
  - `name = "zhangjie520/clarabel"`
  - `version = "0.7.0"`
  - `license = "Apache-2.0"`
  - `repository = "https://github.com/zhangjie520/clarabel"`
  - `readme = "README.mbt.md"`
  - `preferred_target = "wasm"`
  - `description` & 10 discoverable `keywords` populated
- [x] **OSI License & Upstream Attribution**: `LICENSE` (`Apache-2.0`) and `NOTICE` (explicit attribution to `oxfordcontrol/Clarabel.rs v0.11.1`) at repository root.
- [x] **Complete Feature Coverage (7/7 Cones + Chordal SDP + Supernode SAXPY + Real Standard File Parsers)**:
  - All 7 upstream cones (`Zero`, `Nonnegative`, `SecondOrder`, `Exponential`, `Power`, `GenPower`, `PSDTriangle`)
  - Sparse SDP Chordal Decomposition (`chordal.mbt`: `"none"` / `"parent_child"` / `"clique_graph"`, compact & standard, Vandenberghe-Andersen dual PSD completion, plus non-expansive chordal gate fixing hub-star over-expansion on real SDPLIB `control1`/`control2`/`control3`)
  - Zero-traversal CSR QDLDL with `v0.7.0` precomputed contiguous supernode tail SAXPY (`l_tail_start`, 21%–29% dense SDP speedup) + identity KKT cache + streaming `ParametricSolver`
  - Pure-MoonBit MPS/QPS (`parse_mps`, free-format + IBM fixed-column embedded spaces) & SDPA `.dat-s` (`parse_sdpa`) parsers + hardened Clarabel.rs JSON I/O (`parse_csc_json` full structural validation)
  - Independent unscaled KKT & Farkas (`PrimalInfeasible` + `DualInfeasible`) certificate verifier (`verify_solution`)
- [x] **Externally Audited Real-World Third-Party Suite (`THIRD_PARTY_BENCHMARKS.md` + `CERT_DEFINITION.md`)**: **48 unmodified public files** (16 Netlib LP + 16 Maros-Mészáros QP + 16 SDPLIB 1.2) with pinned SHA256 hashes, 100% standalone Python/NumPy/SciPy external verifier (`scripts/external_kkt_verifier.py`), independent SciPy HiGHS 1.13.1 checks, `n = 5` Cold E2E (`1.32×`) & Warm (`1.30×`) median/p95 timings, **`42/48` external `PASS`** vs Rust default `40/48`, `0` `FAIL`, and transparent non-`PASS` attribution (`hinf12` = `UNATT_INF`).
- [x] **Large-Scale Differential & Malformed Input Fuzzing (`FUZZ_VERIFICATION.md`)**: **3,000 random all-7-cone differential cases** (`seed = 20261226`, 64-bit matrix checksums) achieving **`2,991/3,000` (`99.70%`) exact status parity** (`|Δobj|` p50 = `1.69e-15`, p99 = `5.89e-09`, all 9 deltas attributed) + **10,002 malformed `.mps`/`.qps`/`.dat-s`/JSON parser mutations** (`0` panics, `0` silent false `Solved`, catching & fixing a real `json_io.mbt` CSC abort panic).
- [x] **Strict Multi-Target CI + Automated Monotonic Doc Consistency Gate**:
  - `moon fmt --check`, `moon info`, `moon check --deny-warn --target all` (0 warnings, 0 errors)
  - `moon test --target all --release` (**130 / 130 passed, 0 failed**) across **3 OS × 4 Targets = 12 / 12 GREEN**
  - `python3 scripts/check_docs_consistency.py` enforcing single-source-of-truth version/metric parity, 48-row external certificate monotonicity, zero hype tags, and zero private path leaks
- [x] **Coverage & Synthetic Stress Parity**: **92.2% overall line coverage (`93.5%` core)**, **66 / 66** synthetic stress & scale problems solved & certified (including `PrimalInfeasible` + `DualInfeasible`, up to `n = 2,000, m = 6,048`), transparent scaling limits in [`LIMITATIONS.md`](./LIMITATIONS.md).
- [x] **Runnable Examples & Pure-Wasm Browser Workbench v4**:
  - `moon run cmd/main` (4 real-world scenarios, all `[CERTIFIED]`)
  - `node examples/js-esm/solve_qp_and_sdp.mjs` (zero-dependency Node.js ESM + TypeScript definitions `docs/demo/clarabel.d.ts`)
  - `bash scripts/build_wasm_demo.sh` (`484.6 KB` raw / `215.4 KB` gzip / `167.9 KB` Brotli `docs/demo/clarabel_demo.wasm`, Wasm v4: client-side `.mps`/`.qps`/`.dat-s`/`.json` drag-and-drop, 5 bundled unmodified Netlib/MM/SDPLIB files with published refs, separate Wasm `solve_ms` vs browser `frame_ms` p50/p95 HUD, and live `PrimalInfeasible` fault-injection stopping motion with Farkas certificate — verified by `node docs/demo/verify_wasm_demo.mjs`)
- [x] **Isolated External Consumer Verification**: Verified in a fresh standalone directory installing `zhangjie520/clarabel` strictly from `mooncakes.io` (`moon add zhangjie520/clarabel`, zero local path references) — template in [`examples/mooncakes-consumer/`](./examples/mooncakes-consumer/).
- [x] **Registry & GitHub Pages Publication**: `moon package --list`, `moon publish --dry-run`, live `moon publish` (`https://mooncakes.io/docs/zhangjie520/clarabel`), and live GitHub Pages (`https://zhangjie520.github.io/clarabel/demo/`).

## 2. Publish Command

```bash
moon login && moon publish
```
