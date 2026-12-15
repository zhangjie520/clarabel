# clarabel.mbt — Accuracy & Performance Benchmarks vs Upstream Clarabel.rs v0.11.1

This report documents an apples-to-apples **accuracy**, **iteration-count parity**, and **runtime latency** comparison between **`clarabel.mbt`** (100% pure MoonBit, zero FFI, compiled to `native`, `js`, and `wasm` with `--release`) and the upstream Rust reference solver [**`oxfordcontrol/Clarabel.rs`** `v0.11.1`](https://github.com/oxfordcontrol/Clarabel.rs) (via the official compiled Rust `clarabel==0.11.1` package).

---

## 1. Environment & Reproducibility

- **Platform**: Apple Silicon macOS (single-threaded execution, default Clarabel tolerances `tol_gap_abs = tol_gap_rel = tol_feas = 1e-8`)
- **MoonBit Toolchain**: `moon 0.1.20261207`
- **Upstream Baseline**: `Clarabel.rs v0.11.1` (Rust release build, single-threaded QDLDL)
- **Benchmarks Covered**: 10 industrial sparse problems spanning all 6 core conic problem classes (**LP**, **QP**, **SOCP**, **ExponentialCone**, **PowerCone**, **SDP**) plus **Parametric Hot-Update Sweeps** (`clarabel_bench_test.mbt` & `oracle_golden_test.mbt`).

Reproduce locally:

```bash
# Run all 96 tests (including exact 10-case Clarabel.rs 0.11.1 accuracy & iteration parity)
moon test --target all --release

# Run release performance benchmarks on Native, Wasm, and JS
moon bench --target native --release
moon bench --target wasm --release
moon bench --target js --release
```

---

## 2. Accuracy & Iteration Parity vs Upstream `Clarabel.rs v0.11.1`

Every benchmark problem below is regression-tested across **all 4 backends** (`wasm`, `wasm-gc`, `js`, `native`) inside `oracle_golden_test.mbt` (`oracle_benchmark_suite_10_accuracy_parity`) and independently audited by `verify_solution` (primal/dual KKT residuals, duality gap, complementarity, and strict membership across all cones).

| # | Benchmark Problem | Conic Class | Size `(n, m)` | `Clarabel.rs` Iters | `clarabel.mbt` Iters | `Clarabel.rs v0.11.1` Objective | Objective Parity `\|Δobj\|` | KKT Audit |
| :-: | :--- | :--- | :---: | :---: | :---: | ---: | :---: | :---: |
| 1 | `bench_sparse_lp_n200` | Sparse LP | `(200, 603)` | `10` | **`10`** | `-55.366988470908` | `≤ 1e-7` | `CERTIFIED` |
| 2 | `bench_qp_3x3_full_solve` | Dense QP | `(2, 6)` | `8` | **`8`** | `+1.880000000626` | `≤ 1e-9` | `CERTIFIED` |
| 3 | `bench_box_qp_n200` | Sparse Box QP | `(200, 400)` | `13` | **`13`** | `-99.999999697406` | `≤ 1e-7` | `CERTIFIED` |
| 4 | `bench_sparse_socp_portfolio_10d` | Sparse SOCP | `(10, 22)` | `7` | **`7`** | `-0.093666665292` | `≤ 1e-8` | `CERTIFIED` |
| 5 | `bench_sparse_multi_socp_n65` | Multi-SOCP (5×13D) | `(65, 191)` | `11` | **`11`** | `-0.081968625592` | `≤ 1e-7` | `CERTIFIED` |
| 6 | `bench_expcone_max_entropy_5` | ExponentialCone | `(10, 17)` | `9` | **`9`** | `-1.609437913004` | `≤ 1e-8` | `CERTIFIED` |
| 7 | `bench_powercone_pnorm_10` | PowerCone (10×3D) | `(20, 31)` | `15` | **`15`** | `+2.045472005812` | `≤ 1e-7` | `CERTIFIED` |
| 8 | `bench_sdp_maxcut_4x4` | SDP (`PSD 4×4`) | `(10, 14)` | `6` | **`6`** | `-9.499999939235` | `≤ 1e-7` | `CERTIFIED` |
| 9 | `bench_sdp_maxcut_6x6` | SDP (`PSD 6×6`) | `(21, 27)` | `6` | **`6`** | `-5.999999998824` | `≤ 1e-7` | `CERTIFIED` |
| 10 | `bench_parametric_frontier_10pt` | 10-pt SOCP Sweep | `10×(6, 18)` | `86` | **`86`** | `+0.071573028320` *(last)* | `≤ 1e-7` | `CERTIFIED` |

> **Result**: **10 / 10 exact integer iteration-count parity** and **`≤ 1e-7` objective agreement** against upstream Rust `Clarabel.rs v0.11.1` across every single conic class and all 4 MoonBit compilation targets.

---

## 3. Performance Comparison (`clarabel.mbt` Native / JS / Wasm vs `Clarabel.rs v0.11.1`)

All timings report mean ± σ from `moon bench --release` (10 batches) and Python `perf_counter` around Rust `clarabel==0.11.1` (80–300 runs after warmup). `bench_qp_3x3_full_solve` measures **full solver setup + AMD + QDLDL + solve**; all other cases measure **warm re-solve** (and `bench_parametric_frontier_10pt` measures **10 consecutive in-place hot updates + solves**).

| Benchmark Problem | `Clarabel.rs v0.11.1` (Rust) | `clarabel.mbt` **Native** (`--release`) | Native / Rust | `clarabel.mbt` **JS** (`--release`) | `clarabel.mbt` **Wasm** (`--release`) |
| :--- | ---: | ---: | :---: | ---: | ---: |
| `bench_sparse_lp_n200` | `1.01 ms ± 55.2 µs` | **`1.34 ms ± 15.2 µs`** | **1.33×** | `3.79 ms ± 29.1 µs` | `3.21 ms ± 26.8 µs` |
| `bench_qp_3x3_full_solve` *(full setup+solve)* | `25.21 µs ± 6.41 µs` | **`26.92 µs ± 0.15 µs`** | **1.07×** | `47.84 µs ± 0.90 µs` | `93.08 µs ± 1.32 µs` |
| `bench_box_qp_n200` | `513.41 µs ± 42.9 µs` | **`904.58 µs ± 9.09 µs`** | **1.76×** | `2.84 ms ± 15.8 µs` | `2.39 ms ± 14.0 µs` |
| `bench_sparse_socp_portfolio_10d` | `37.84 µs ± 12.4 µs` | **`52.74 µs ± 0.78 µs`** | **1.39×** | `128.91 µs ± 4.11 µs` | `157.26 µs ± 1.45 µs` |
| `bench_sparse_multi_socp_n65` | `393.80 µs ± 40.9 µs` | **`599.47 µs ± 16.6 µs`** | **1.52×** | `1.57 ms ± 26.0 µs` | `1.61 ms ± 14.7 µs` |
| `bench_expcone_max_entropy_5` | `43.44 µs ± 11.1 µs` | **`84.43 µs ± 1.00 µs`** | **1.94×** | `135.98 µs ± 0.73 µs` | `241.54 µs ± 3.73 µs` |
| `bench_powercone_pnorm_10` | `133.49 µs ± 15.8 µs` | **`323.97 µs ± 4.19 µs`** | **2.43×** | `441.70 µs ± 7.16 µs` | `856.12 µs ± 6.38 µs` |
| `bench_sdp_maxcut_4x4` | `76.30 µs ± 19.9 µs` | **`79.16 µs ± 5.28 µs`** | **1.04×** | `163.01 µs ± 3.01 µs` | `201.72 µs ± 1.23 µs` |
| `bench_sdp_maxcut_6x6` | `144.22 µs ± 23.4 µs` | **`166.09 µs ± 2.32 µs`** | **1.15×** | `411.17 µs ± 18.2 µs` | `466.43 µs ± 4.61 µs` |
| `bench_parametric_frontier_10pt` *(10 solves)* | `381.88 µs ± 57.6 µs` | **`564.89 µs ± 9.17 µs`** | **1.48×** | `1.21 ms ± 13.6 µs` | `1.82 ms ± 77.7 µs` |

### Highlights

- **Near-Rust Native Speed (Zero FFI / Zero LAPACK)**: On symmetric sparse & SDP problems (`qp_3x3`, `sdp_maxcut_4x4`, `sdp_maxcut_6x6`, `sparse_lp_n200`, `socp_portfolio_10d`, `parametric_frontier_10pt`), pure-MoonBit Native runs within **`1.04× – 1.52×`** of Rust native `Clarabel.rs v0.11.1` — including **`1.04×`** on 4×4 Max-Cut SDP and **`1.15×`** on 6×6 Max-Cut SDP using pure-MoonBit Cyclic Jacobi eigensolvers.
- **Sub-Millisecond Browser WebAssembly**: Every small-to-medium problem (Portfolio SOCP, Max-Entropy, PowerCone, 4×4 & 6×6 Max-Cut SDP) solves in **`93 µs – 856 µs`** inside pure WebAssembly, and even a 10-point Markowitz Efficient Frontier sweep completes in **`1.82 ms`** (`182 µs` per portfolio solve) — enabling instant 60 FPS interactive browser optimization with zero server round-trips.

---

## 4. Hot-Path Optimization Impact (Before vs After Commit `0b668be`)

A targeted profiling and optimization pass was applied across the 5 hottest numeric kernels while preserving bit-exact iteration trajectories:

1. **QDLDL Factorization & Triangular Solve (`qdldl.mbt`)**:
   - Separated `qdldl_factor_numeric` from `qdldl_factor_symbolic` so numeric refactors skip symbolic `lp`/`li` rebuilds and eliminate per-entry `if !logical_factor` branches.
   - Split packed `iwork` into dedicated `y_idx`, `elim_buf`, and `next_col` arrays, and precomputed floating-point `dsigns_f : Array[Double]`.
   - Rewrote `qdldl_solve_permuted` to operate directly on raw `Array[Double]` with inlined permutation/inverse-permutation and zero-skipping forward substitution (eliminating per-solve `MutSlice` allocations inside iterative refinement).
2. **Sparse Matrix-Vector Kernels (`csc.mbt`)**:
   - Register-accumulated column dot products in `CscMatrix::symv` (halving `y[col]` memory writes and hoisting `a * x[col]`), hoisted `colptr`/`rowval`/`nzval` locally across `symv`, `gemv`, `gemv_t`, and `quad_form`, and skipped zero columns in `gemv`.
3. **KKT Static Regularization & Fused Sparse Updates (`kkt.mbt`)**:
   - Applied static diagonal regularization directly to `ldl.workspace.triua.nzval` via precomputed `diag_ldl_idx` without mutating and restoring `self.kkt.nzval`.
   - Added fused `update_values_scaled` and `update_value_at` to eliminate double-pass scaling and temporary array allocations in SOC/GenPow updates.
4. **Dense SDP Matrix Multiply (`dense.mbt`) & Slice Loops (`vec_math.mbt`)**:
   - Specialized all 4 `(ta, tb)` transpose branches of `DenseMat::mul` outside the triple loop with stride-1 contiguous inner loops, and hoisted `data`/`off` fields across all `slice_*` primitives.

| Benchmark Problem | Native Before | Native After | Native Speedup | Wasm Before | Wasm After | Wasm Speedup |
| :--- | ---: | ---: | :---: | ---: | ---: | :---: |
| `bench_sparse_lp_n200` | `1.50 ms` | **`1.34 ms`** | **1.12× (+11.9%)** | `4.16 ms` | **`3.21 ms`** | **1.30× (+29.6%)** |
| `bench_qp_3x3_full_solve` | `29.32 µs` | **`26.92 µs`** | **1.09× (+8.9%)** | `97.91 µs` | **`93.08 µs`** | **1.05× (+5.2%)** |
| `bench_box_qp_n200` | `994.03 µs` | **`904.58 µs`** | **1.10× (+9.9%)** | `3.05 ms` | **`2.39 ms`** | **1.28× (+27.6%)** |
| `bench_sparse_socp_portfolio_10d` | `56.19 µs` | **`52.74 µs`** | **1.07× (+6.5%)** | `188.37 µs` | **`157.26 µs`** | **1.20× (+19.8%)** |
| `bench_sparse_multi_socp_n65` | `647.43 µs` | **`599.47 µs`** | **1.08× (+8.0%)** | `2.09 ms` | **`1.61 ms`** | **1.30× (+29.8%)** |
| `bench_expcone_max_entropy_5` | `88.97 µs` | **`84.43 µs`** | **1.05× (+5.4%)** | `261.02 µs` | **`241.54 µs`** | **1.08× (+8.1%)** |
| `bench_powercone_pnorm_10` | `338.69 µs` | **`323.97 µs`** | **1.05× (+4.5%)** | `958.47 µs` | **`856.12 µs`** | **1.12× (+12.0%)** |
| `bench_sdp_maxcut_4x4` | `85.97 µs` | **`79.16 µs`** | **1.09× (+8.6%)** | `230.38 µs` | **`201.72 µs`** | **1.14× (+14.2%)** |
| `bench_sdp_maxcut_6x6` | `187.30 µs` | **`166.09 µs`** | **1.13× (+12.8%)** | `549.71 µs` | **`466.43 µs`** | **1.18× (+17.9%)** |
| `bench_parametric_frontier_10pt` | `592.90 µs` | **`564.89 µs`** | **1.05× (+5.0%)** | `2.11 ms` | **`1.82 ms`** | **1.16× (+15.9%)** |
