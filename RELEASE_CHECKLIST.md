# Mooncakes.io Release & Hackathon Verification Checklist (`zhangjie520/clarabel` v0.8.0)

Final release verification ledger for publishing `zhangjie520/clarabel@0.8.0` to [mooncakes.io](https://mooncakes.io/docs/zhangjie520/clarabel) and confirming the live pure-Wasm browser workbench on GitHub Pages.

## 1. Automated Engineering & Registry Gates (Verified)

- [x] **MoonBit primary language & toolchain**: 100% pure MoonBit, zero FFI, `moonc >= 1.0.0-rc1` (verified across Linux, macOS, Windows).
- [x] **`moon.mod` metadata complete**: `name = "zhangjie520/clarabel"`, `version = "0.8.0"`, `license = "Apache-2.0"`, `repository`, `readme = "README.mbt.md"`, `preferred_target = "wasm"`, `description`, 10 `keywords`.
- [x] **OSI License & Upstream Attribution**: `LICENSE` (`Apache-2.0`) and `NOTICE` (explicit attribution to `oxfordcontrol/Clarabel.rs v0.11.1`) at repository root.
- [x] **Original `GenPowerCone` Algorithmic Breakthrough (`cones.mbt`, `kkt.mbt`)**:
  - Scale-normalized $M_z$ barrier arithmetic (`0` overflow/underflow panics across $\|z\| \in [10^{-290}, 10^{+290}]$) + `1e-13` Legendre duality Newton tolerance
  - Sparse Rank-(3,3) Vanderbei-quasi-definite Dahl-Andersen Primal-Dual scaling ($H_{\text{PD}} z = s$, $H_{\text{PD}} g(s) = g^*(z)$) + exact $O(d)$ 3rd-order Mehrotra correction (both unimplemented in upstream Rust `Clarabel.rs v0.11.1`)
  - **500-case Hard High-Dim Benchmark (`FUZZ_VERIFICATION.md`)**: **`491/500` (`98.2%`) `PASS`**, **`0` panics**, **`-24.5%` iterations** vs Rust Default `425/500` (`19` panics) & Rust Best-of-4 Tuned `456/500` (`5` panics), with 6 standalone JSON reversal showcases in [`examples/genpow_reversals/`](./examples/genpow_reversals/)
- [x] **60 Unmodified Real-World Third-Party Standard Files (`THIRD_PARTY_BENCHMARKS.md` + `CERT_DEFINITION.md`)**:
  - **48 Core** (16 Netlib LP + 16 Maros-Mészáros QP + 16 SDPLIB 1.2): **`42/48` `PASS`** vs Rust Default `40/48` / **Rust Best-of-Config `44/48`**, `1.31×` Cold E2E / `1.28×` Warm geomean (`n = 5`), Raw + Standard Clarabel + Standard **DIMACS 2-norm** residuals
  - **12 Hard / Large Stress** (OS-enforced 30 s cap, zero excluded excuses): **`9/12` `PASS`** (`pilot87` `18.85 s`, `AUG2D` `n=20,200` `64.7 ms`, `theta1` `2.96 s`, `mcp250-1` `424.6 ms`, `maxG11` `800×800` `8.93 s`), `1` `TIMEOUT` (`arch0`), `2` `MEM_LIMIT` (`theta6`, `maxG51` — caught & guarded 32-bit `Int` overflow cleanly, `0` crashes across all 60 files)
- [x] **3,000-Case Differential & 10,002-Case Malformed Fuzzing (`FUZZ_VERIFICATION.md`)**: **`2,996/3,000` (`99.87%`) exact / `3,000/3,000` (`100.0%`) equivalent parity**, **`350/350` `Solved` & Certified** on `genpow_high_dim2`, `|Δobj|` p50 = `5.08e-15`, p99 = `6.59e-09`, plus **10,002 malformed mutations (`0` panics, `0` silent false `Solved`)**.
- [x] **Strict Multi-Target CI + Automated Monotonic Doc Consistency Gate**:
  - `moon fmt --check`, `moon info`, `moon check --deny-warn --target all` (`0` warnings, `0` errors)
  - `moon test --target all --release` (**132 / 132 passed, 0 failed**) across **3 OS × 4 Targets = 12 / 12 GREEN**
  - `python3 scripts/check_docs_consistency.py` enforcing single-source-of-truth metrics, 60-row external certificate monotonicity, zero hype tags, and zero private path leaks
- [x] **Coverage & Synthetic Stress Parity**: **91.6% overall line coverage (`92.7%` core)**, **66 / 66** synthetic stress & scale problems solved & certified (up to `n = 2,000, m = 6,048`), transparent limits in [`LIMITATIONS.md`](./LIMITATIONS.md).
- [x] **Runnable Examples & Headless-Chromium-Verified Pure-Wasm Workbench v4**:
  - `moon run cmd/main`, `node examples/js-esm/solve_qp_and_sdp.mjs`, `node docs/demo/verify_wasm_demo.mjs`
  - `docs/demo/clarabel_demo.wasm`: **`503.4 KB` raw / `223.1 KB` gzip / `173.8 KB` Brotli**; real Playwright Chromium audit at desktop `1440×900` AND mobile `390×844` verified `0` console/page errors, `0 px` KPI card overflow (`PrimalInfeasible` wraps cleanly), live animated preview [`docs/demo/demo_preview.gif`](./docs/demo/demo_preview.gif)
- [x] **Isolated External Consumer Verification & Live Registry/Pages**: Verified from `mooncakes.io` (`examples/mooncakes-consumer/`), `moon publish`, and live GitHub Pages (`https://zhangjie520.github.io/clarabel/demo/`).

## 2. Publish Command

```bash
moon login && moon publish
```
