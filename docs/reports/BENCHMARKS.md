# clarabel.mbt — Multi-Backend & WebAssembly Portability Benchmarks (`v0.13.0`)

This report documents **accuracy**, **WebAssembly portability**, **real Chromium end-to-end latency**, and **native/Wasm/JS kernel runtime** for **`clarabel.mbt` `v0.13.0`** (100% pure MoonBit, zero FFI, compiled to `native`, `js`, `wasm`, and `wasm-gc` with `--release`) against upstream Rust [**`oxfordcontrol/Clarabel.rs` `v0.11.1`**](https://github.com/oxfordcontrol/Clarabel.rs).

> **Looking for the 78 unmodified real-world third-party standard files (`48` Core + `12` Hard + `18` Timestamped Pre-Registered Unseen Holdout)?** See [**`THIRD_PARTY_BENCHMARKS.md`**](./THIRD_PARTY_BENCHMARKS.md) and [**`PREREGISTRATION_UNSEEN_18.md`**](./PREREGISTRATION_UNSEEN_18.md) (**`46/48` Core `KKT_PASS`**, **`1.07×` Cold / `1.13×` Warm `n=20`**, **`10/12` Hard**, **`16/18` Unseen `BOTH_1E6`** — beating Rust Default and Best-of-Config across all 78 files!).
> **Looking for the timestamped pre-registered Blind 100 (`seed=20270601`, `88/90 = 97.8%` vs Rust BestFixed `59/90 = 65.6%`, $p = 2.98\times 10^{-8}$)?** See [**`PREREGISTRATION_BLIND_100.md`**](./PREREGISTRATION_BLIND_100.md) and [**`FUZZ_VERIFICATION.md`**](./FUZZ_VERIFICATION.md).
> **Looking for large-scale synthetic stress tests (up to `n = 2,000 / m = 6,048`) or honest scaling limits?** See [**`INDUSTRIAL_BENCHMARKS.md`**](./INDUSTRIAL_BENCHMARKS.md) and [**`LIMITATIONS.md`**](./LIMITATIONS.md).

---

## 1. Environment, Thread Pinning & Measurement Regimes

- **Platform**: Apple Silicon macOS; strictly single-threaded CPU pinning (`OPENBLAS_NUM_THREADS=1`, `OMP_NUM_THREADS=1`, `MKL_NUM_THREADS=1`, `VECLIB_MAXIMUM_THREADS=1`, `RAYON_NUM_THREADS=1`), default Clarabel tolerances (`tol_gap_abs = tol_gap_rel = tol_feas = 1e-8`).
- **MoonBit Toolchain**: `moon 0.1.20261218` (`moonc v1.0.0-rc3+59b6157b9`; CI verified across Linux, macOS, and Windows on all 4 targets: `wasm`, `wasm-gc`, `js`, `native`, debug + `--release`).
- **Upstream Baseline**: `Clarabel.rs v0.11.1` (`clarabel==0.11.1` release wheel, single-threaded QDLDL).
- **Explicitly Separated Timing Regimes**:
  1. **Browser End-to-End (`n = 20`, p50 / p95)**: Real headless Chromium loading `clarabel_demo.wasm` (`610.7 KB` raw / `238.4 KB` gzip / `186.7 KB` Brotli compiled with `moonc v1.0.0-rc3`; **cold TTI `578.9 ms`**, **Wasm instantiate `1.70 ms`**), measuring full `parse + solve + KKT certify` round-trip.
  2. **Cold Setup + Solve**: Full problem setup + AMD/QDLDL symbolic factorization + IPM solve (`THIRD_PARTY_BENCHMARKS.md`, `n = 5`).
  3. **Warm Re-Solve**: Repeated solve after symbolic setup (`n = 20` on real third-party files; `moon bench --release` 10 batches on micro-kernels).

---

## 2. Four-Column WebAssembly Portability & Browser End-to-End Table (`n = 20`, Single-Threaded)

> **Equal-Footing Portability Scope**: The two Wasm builds below do **not** contain identical feature sets: `clarabel.mbt`'s `610.7 KB` raw (`238.4 KB` gz / `186.7 KB` Br, built with `moonc v1.0.0-rc3`) binary ships **all 7 cones + Matrix-Free FKN Dual-Schur & Chordal SDP + MPS/QPS/SDPA/JSON parsers + browser workbench**, whereas Rust's `713.1 KB` raw (`189.4 KB` gz) build is a **minimal 1-QP stub without SDP or parsers**. The concrete portability advantage is delivering **all 7 cones including pure-MoonBit SDP offline in the browser with zero external C/Fortran BLAS/LAPACK cross-compilation toolchain**.

| Representative Problem (Cone) | `clarabel.mbt` Wasm / `wasm-gc` Portability | Rust `Clarabel.rs v0.11.1 → wasm32-unknown-unknown` *(CI Run [`51848260752`](https://github.com/zhangjie520/clarabel/actions/runs/51848260752))* | Rust Native 1-Thread (`n = 20`, p50 / p95) | Real Chromium Browser E2E (`n = 20`, p50 / p95, Parse+Solve+Certify) |
| :--- | :--- | :--- | :--- | :--- |
| **Netlib `afiro`** *(LP, `32×59`)* | Single **`610.7 KB`** raw (`238.4 KB` gz / `186.7 KB` Br) all-7-cone Wasm; `wasm-gc` verified | Compiles without `sdp` (`opt-level="s", lto=true`): `713.1 KB` raw / `189.4 KB` gz *(minimal 1-QP stub, no parsers/SDP)* | `Solved (8 it)` · `0.13 / 0.15 ms` | **`Solved (8 it)` · CERTIFIED · `0.70 / 1.00 ms`** |
| **Maros-Mészáros `QAFIRO`** *(QP, `32×59`)* | Same `610.7 KB` Wasm (`0` FFI); `wasm-gc` verified | Compiles without `sdp` (`713.1 KB` raw / `189.4 KB` gz; no MPS/QPS parser) | `Solved (14 it)` · `0.18 / 0.18 ms` | **`Solved (14 it)` · CERTIFIED · `0.80 / 0.90 ms`** |
| **Markowitz Portfolio** *(SOCP, `5` assets)* | Same `610.7 KB` Wasm (`0` FFI); `wasm-gc` verified | Compiles without `sdp` (`713.1 KB` raw / `189.4 KB` gz) | *(Native QP/SOCP micro-bench: `0.04 ms`)* | **`Solved (11 it)` · CERTIFIED · `1.80 / 1.90 ms`** |
| **SDPLIB `control1`** *(SDP, `10×10 + 5×5`)* | Same `610.7 KB` Wasm (pure-MoonBit Dual-Schur/Householder/SVD/Chordal); `wasm-gc` verified | **Fails (`exit 101`) with `features = ["sdp"]` in this build config**: `lapack-sys v0.14.0` `error[E0432]: unresolved imports libc::c_char, libc::c_int, libc::size_t` *(requires external C/Fortran cross-toolchain)* | `Solved* (26 it, chordal=false)` · `3.38 / 3.50 ms` | **`Solved (26 it)` · CERTIFIED · `7.40 / 7.80 ms`** |
| **Hard `gp500_112`** *(GenPow, `d1=10, d2=14`)* | Same `610.7 KB` Wasm (`Norm+PD+3rd` live-toggleable); `wasm-gc` verified | Compiles without `sdp`, but upstream `v0.11.1` lacks `GenPowerCone` PD scaling & 3rd-order correction | `InsufficientProgress (128 it)` · **`FAIL`** · `2.97 / 3.06 ms` | **`Solved (16 it)` · CERTIFIED · `2.10 / 2.20 ms`** |

> **Reproducible Browser & Rust Wasm32 Evidence**:
> - Browser & V8 Wasm receipts: linear `clarabel_demo.wasm = 625,339` bytes (`610.7 KB` raw / `238.4 KB` gzip / `186.7 KB` Brotli, cold load `0.78 ms` Mac / `1.83 ms` Linux, V8 heap `5.7 / 5.9 MB`) and `wasm-gc = 604,742` bytes (`590.6 KB` raw / `208.8 KB` gzip / `162.9 KB` Brotli, cold load `1.16 ms` Mac / `3.48 ms` Linux, V8 heap `9.2 / 12.9 MB`) compiled with `moonc v1.0.0-rc3`, verified in headless Chrome (`1440×900`, `390×844`, `320×568`, `0` console/page errors; raw JSONs in `benchmarks/v100_linux_wasm/{mac_arm64,linux_x86_64}_wasm_gc.json`). Note that Chromium E2E and Rust Native execute in different runtimes and are shown for deployment context rather than same-runtime speed comparison.
> - Upstream Rust `wasm32-unknown-unknown` measurements were executed on GitHub Actions `ubuntu-latest` via [`.github/workflows/rust_wasm32_probe.yml`](../../.github/workflows/rust_wasm32_probe.yml) (run [`51848260752`](https://github.com/zhangjie520/clarabel/actions/runs/51848260752)).

---

## 3. Accuracy & Iteration Parity vs Upstream `Clarabel.rs v0.11.1` (20 / 20 Cases)

Every problem below is regression-tested across **3 OS (Linux, macOS, Windows) × 4 backends (`wasm`, `wasm-gc`, `js`, `native`)** inside `oracle_golden_test.mbt` and audited by `verify_solution`.

| # | Benchmark Problem | Conic Class | Size `(n, m)` | `Clarabel.rs` Iters | `clarabel.mbt` Iters | `Clarabel.rs v0.11.1` Objective | Objective Parity `\|Δobj\|` | KKT Audit |
| :-: | :--- | :--- | :---: | :---: | :---: | ---: | :---: | :---: |
| 1 | `bench_sparse_lp_n200` | Sparse LP | `(200, 603)` | `10` | **`10`** | `-55.366988470908` | `≤ 1e-7` | `CERTIFIED` |
| 2 | `bench_qp_3x3_full_solve` | Dense QP | `(2, 6)` | `8` | **`8`** | `+1.880000000626` | `≤ 1e-9` | `CERTIFIED` |
| 3 | `bench_box_qp_n200` | Sparse Box QP | `(200, 400)` | `13` | **`13`** | `-99.999999697406` | `≤ 1e-7` | `CERTIFIED` |
| 4 | `bench_sparse_socp_portfolio_10d` | Sparse SOCP | `(10, 22)` | `7` | **`7`** | `-0.093666665292` | `≤ 1e-8` | `CERTIFIED` |
| 5 | `bench_sparse_multi_socp_n65` | Multi-SOCP (5×13D) | `(65, 191)` | `11` | **`11`** | `-0.081968625592` | `≤ 1e-7` | `CERTIFIED` |
| 6 | `bench_expcone_max_entropy_5` | ExponentialCone | `(10, 17)` | `9` | **`9`** | `-1.609437913004` | `≤ 1e-8` | `CERTIFIED` |
| 7 | `bench_powercone_pnorm_10` | PowerCone (10×3D) | `(20, 31)` | `15` | **`15`** *(±1 Linux JS)* | `+2.045472005812` | `≤ 1e-7` | `CERTIFIED` |
| 8 | `bench_sdp_maxcut_4x4` | SDP (`PSD 4×4`) | `(10, 14)` | `6` | **`6`** | `-9.499999939235` | `≤ 1e-7` | `CERTIFIED` |
| 9 | `bench_sdp_maxcut_6x6` | SDP (`PSD 6×6`) | `(21, 27)` | `6` | **`6`** | `-5.999999998824` | `≤ 1e-7` | `CERTIFIED` |
| 10 | `bench_parametric_frontier_10pt` | 10-pt SOCP Sweep | `10×(6, 18)` | `86` | **`86`** | `+0.071573028320` *(last)* | `≤ 1e-7` | `CERTIFIED` |
| 11 | `bench_sparse_lp_n600` | Large Sparse LP | `(600, 1813)` | `11` | **`11`** | `-174.845692608386` | `≤ 1e-6` | `CERTIFIED` |
| 12 | `bench_tridiag_qp_n300` | Tridiagonal Coupled QP | `(300, 605)` | `9` | **`9`** | `-147.751817673103` | `≤ 1e-6` | `CERTIFIED` |
| 13 | `bench_lasso_qp_n150` | Sparse LASSO ($\ell_1$ QP) | `(150, 150)` | `10` | **`10`** | `+4.471242798206` | `≤ 1e-6` | `CERTIFIED` |
| 14 | `bench_huber_qp_n106` | Robust Huber Regression | `(106, 150)` | `9` | **`9`** | `+48.457357329317` | `≤ 1e-6` | `CERTIFIED` |
| 15 | `bench_logreg_expcone_25` | L2 Logistic Reg. (50×Exp) | `(79, 175)` | `8` | **`8`** | `+0.431440878332` | `≤ 1e-6` | `CERTIFIED` |
| 16 | `bench_genpowercone_pnorm_8` | GenPowerCone (8×4D) | `(32, 33)` | `12` | **`12`** | `+9.454984582649` | `≤ 1e-6` | `CERTIFIED` |
| 17 | `bench_sdp_mobius_8x8` | SDP (`PSD 8×8` Möbius) | `(36, 44)` | `6` | **`6`** | `-5.628427121738` | `≤ 1e-6` | `CERTIFIED` |
| 18 | `bench_mpc_parametric_12step` | 12-Step LQR-MPC (10×) | `10×(38, 74)` | `66` | **`66`** | `+2.162222068613` *(last)* | `≤ 1e-6` | `CERTIFIED` |
| 19 | `parse_mps` (`QUADOBJ` QPS) | Parsed QPS File | `(2, 5)` | — | **`Solved`** | `+1.880000000000` | `≤ 1e-7` | `CERTIFIED` |
| 20 | `parse_sdpa` (`C5 .dat-s`) | Parsed SDPA File | `(5, 15)` | — | **`Solved`** | `+4.522542485937` | `≤ 1e-6` | `CERTIFIED` |

---

## 4. Micro-Kernel Performance (`clarabel.mbt` Native / Wasm / JS vs `Clarabel.rs v0.11.1`)

| Benchmark Problem | `Clarabel.rs v0.11.1` (Rust) | `clarabel.mbt` **Native** (`--release`) | Native / Rust | `clarabel.mbt` **Wasm** (`--release`) | `clarabel.mbt` **JS** (`--release`) |
| :--- | ---: | ---: | :---: | ---: | ---: |
| `bench_sparse_lp_n200` | `1.05 ms ± 35.6 µs` | **`1.08 ms ± 7.09 µs`** | **1.03×** | `2.58 ms ± 9.51 µs` | `3.10 ms ± 41.6 µs` |
| `bench_qp_3x3_full_solve` *(full setup+solve)* | `25.68 µs ± 4.02 µs` | **`24.09 µs ± 1.16 µs`** | **0.94×** | `71.05 µs ± 0.92 µs` | `39.77 µs ± 0.89 µs` |
| `bench_box_qp_n200` | `561.36 µs ± 17.9 µs` | **`754.55 µs ± 16.9 µs`** | **1.34×** | `2.17 ms ± 133 µs` | `2.70 ms ± 95.8 µs` |
| `bench_sparse_socp_portfolio_10d` | `39.47 µs ± 2.00 µs` | **`45.74 µs ± 0.83 µs`** | **1.07×** | `129.65 µs ± 0.61 µs` | `110.46 µs ± 3.66 µs` |
| `bench_sparse_multi_socp_n65` | `426.22 µs ± 10.4 µs` | **`521.15 µs ± 7.81 µs`** | **1.22×** | `1.33 ms ± 47.4 µs` | `1.46 ms ± 90.7 µs` |
| `bench_expcone_max_entropy_5` | `46.39 µs ± 1.97 µs` | **`71.61 µs ± 3.01 µs`** | **1.54×** | `160.53 µs ± 4.08 µs` | `111.40 µs ± 7.16 µs` |
| `bench_powercone_pnorm_10` | `144.00 µs ± 3.45 µs` | **`248.15 µs ± 14.3 µs`** | **1.72×** | `601.89 µs ± 37.6 µs` | `340.73 µs ± 4.80 µs` |
| `bench_sdp_maxcut_4x4` | `74.25 µs ± 4.75 µs` | **`66.78 µs ± 1.18 µs`** | **0.90×** | `142.18 µs ± 0.93 µs` | `125.14 µs ± 1.84 µs` |
| `bench_sdp_maxcut_6x6` | `142.00 µs ± 8.45 µs` | **`150.00 µs ± 2.20 µs`** | **1.06×** | `337.32 µs ± 2.76 µs` | `332.79 µs ± 2.63 µs` |
| `bench_parametric_frontier_10pt` *(10 solves)* | `354.32 µs ± 10.8 µs` | **`470.92 µs ± 14.5 µs`** | **1.33×** | `1.43 ms ± 20.0 µs` | `1.09 ms ± 64.3 µs` |
| `bench_sparse_lp_n600` *(1,813 constraints)* | `3.11 ms ± 58.3 µs` | **`3.64 ms ± 83.0 µs`** | **1.13×** | `8.72 ms ± 236 µs` | `10.00 ms ± 26.8 µs` |
| `bench_tridiag_qp_n300` *(605 constraints)* | `927.73 µs ± 18.1 µs` | **`1.05 ms ± 16.9 µs`** | **1.13×** | `2.51 ms ± 6.41 µs` | `3.10 ms ± 8.69 µs` |
| `bench_lasso_qp_n150` | `297.13 µs ± 6.86 µs` | **`453.72 µs ± 9.45 µs`** | **1.53×** | `1.01 ms ± 9.11 µs` | `1.36 ms ± 48.2 µs` |
| `bench_huber_qp_n106` | `342.00 µs ± 13.7 µs` | **`463.35 µs ± 27.1 µs`** | **1.35×** | `1.20 ms ± 55.0 µs` | `1.33 ms ± 7.25 µs` |
| `bench_logreg_expcone_25` *(50 ExpCones)* | `303.15 µs ± 8.17 µs` | **`649.32 µs ± 15.9 µs`** | **2.14×** | `1.40 ms ± 1.97 µs` | `1.09 ms ± 7.59 µs` |
| `bench_genpowercone_pnorm_8` *(8×4D)* | `138.61 µs ± 6.50 µs` | **`266.92 µs ± 2.86 µs`** | **1.93×** | `681.77 µs ± 13.7 µs` | `412.42 µs ± 4.02 µs` |
| `bench_sdp_mobius_8x8` *(PSD 8×8)* | `268.91 µs ± 9.63 µs` | **`325.96 µs ± 3.38 µs`** | **1.21×** | `799.88 µs ± 2.50 µs` | `913.78 µs ± 56.7 µs` |
| `bench_mpc_parametric_12step` *(10 solves)* | `837.77 µs ± 21.6 µs` | **`1.08 ms ± 62.0 µs`** | **1.29×** | `2.46 ms ± 13.6 µs` | `2.80 ms ± 22.9 µs` |
| `bench_sdp_dense_chain_n30` *(30×30 dense, chordal=off)* | `43.45 ms ± 1.90 ms` | `211.99 ms ± 6.78 ms` | `4.88×` | — | — |
| `bench_sdp_chordal_chain_n30` *(30×30, **176.7× vs own dense path**)* | `1.17 ms ± 83 µs` | **`1.20 ms ± 7.85 µs`** | **1.02×** | **`2.50 ms ± 20.7 µs`** | `2.40 ms ± 75.7 µs` |
| `bench_sdp_chordal_ladder_n60` *(60×60 sparse ladder SDP)* | `1.87 ms ± 62 µs` | **`1.98 ms ± 39.9 µs`** | **1.06×** | **`4.21 ms ± 82.3 µs`** | `3.88 ms ± 49.1 µs` |
| `bench_sdp_chordal_chain_n100` *(100×100 sparse chain, 5,050 svec)* | `4.12 ms ± 58 µs` | **`4.14 ms ± 18.7 µs`** | **1.005×** | **`8.67 ms ± 200 µs`** | `8.35 ms ± 78.6 µs` |

---

## 5. Five-Pass Hot-Kernel Optimization Summary (`v0.1.0` → `v0.9.1`)

- **Pass 1 (`v0.1.0`)**: Split symbolic/numeric QDLDL (`qdldl_factor_numeric`), register-accumulated `CscMatrix::symv`, direct KKT regularization on `triua.nzval`, specialized 4-way `DenseMat::mul`.
- **Pass 2 (`v0.2.0`)**: Zero-allocation 3D Exp/Power cones (`DenseSym3` in-place + unboxed tuple gradients), pre-allocated `DenseSVD` & stride-1 `DenseCholesky`, fused 1-pass `NonnegativeCone::combined_ds_shift`, `QDLDLFactorisation::solve_into`.
- **Pass 3 (`v0.3.0`)**: Precomputed `GenPowerCone` constants & closure-free Newton (`+16.5%` Native, `+19.1%` Wasm on `bench_genpowercone_pnorm_8`).
- **Pass 4 (`v0.4.0`–`v0.6.0`)**: Zero-traversal CSR QDLDL (`qdldl_build_l_row_pattern`), identity-factor cache for parametric solves, non-expansive chordal gate (`chordal.mbt`).
- **Pass 5 (`v0.7.0`–`v0.9.1`)**: Contiguous supernode tail SAXPY in `qdldl.mbt` (`-21%` to `-29%` on dense/high-treewidth SDPs), zero-allocation sparse Rank-(3,3) Dahl-Andersen Primal-Dual + $O(d)$ 3rd-order `GenPowerCone` (exact 500-case wall-clock reductions: **`A → E = -41.6%`**, **`B → E = -32.3%`**, **`C → E = -29.7%`**).

| Benchmark Problem | Native (`v0.1.0`) | Native (`v0.9.1`) | Total Native Speedup | Wasm (`v0.1.0`) | Wasm (`v0.9.1`) | Total Wasm Speedup |
| :--- | ---: | ---: | :---: | ---: | ---: | :---: |
| `bench_sparse_lp_n200` | `1.50 ms` | **`1.08 ms`** | **1.39× (+38.9%)** | `4.16 ms` | **`2.58 ms`** | **1.61× (+61.2%)** |
| `bench_qp_3x3_full_solve` | `29.32 µs` | **`24.09 µs`** | **1.22× (+21.7%)** | `97.91 µs` | **`71.05 µs`** | **1.38× (+37.8%)** |
| `bench_box_qp_n200` | `994.03 µs` | **`754.55 µs`** | **1.32× (+31.7%)** | `3.05 ms` | **`2.17 ms`** | **1.41× (+40.6%)** |
| `bench_sparse_socp_portfolio_10d` | `56.19 µs` | **`45.74 µs`** | **1.23× (+22.8%)** | `188.37 µs` | **`129.65 µs`** | **1.45× (+45.3%)** |
| `bench_sparse_multi_socp_n65` | `647.43 µs` | **`521.15 µs`** | **1.24× (+24.2%)** | `2.09 ms` | **`1.33 ms`** | **1.57× (+57.1%)** |
| `bench_expcone_max_entropy_5` | `88.97 µs` | **`71.61 µs`** | **1.24× (+24.2%)** | `261.02 µs` | **`160.53 µs`** | **1.63× (+62.6%)** |
| `bench_powercone_pnorm_10` | `338.69 µs` | **`248.15 µs`** | **1.36× (+36.5%)** | `958.47 µs` | **`601.89 µs`** | **1.59× (+59.2%)** |
| `bench_sdp_maxcut_4x4` | `85.97 µs` | **`66.78 µs`** | **1.29× (+28.7%)** | `230.38 µs` | **`142.18 µs`** | **1.62× (+62.0%)** |
| `bench_sdp_maxcut_6x6` | `187.30 µs` | **`150.00 µs`** | **1.25× (+24.9%)** | `549.71 µs` | **`337.32 µs`** | **1.63× (+63.0%)** |
| `bench_parametric_frontier_10pt` | `592.90 µs` | **`470.92 µs`** | **1.26× (+25.9%)** | `2.11 ms` | **`1.43 ms`** | **1.48× (+47.6%)** |
