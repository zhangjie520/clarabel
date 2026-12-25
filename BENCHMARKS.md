# clarabel.mbt — Multi-Backend Performance Benchmarks vs Upstream Clarabel.rs v0.11.1 (`v0.8.0`)

This report documents **accuracy**, **iteration parity**, and **runtime latency** between **`clarabel.mbt` `v0.8.0`** (100% pure MoonBit, zero FFI, compiled to `native`, `js`, and `wasm` with `--release`) and upstream Rust [**`oxfordcontrol/Clarabel.rs` `v0.11.1`**](https://github.com/oxfordcontrol/Clarabel.rs).

> **Looking for 60 unmodified real-world third-party standard files (48 Core + 12 Hard / Large Stress files with Raw KKT + Standard Clarabel + DIMACS 2-norm)?** See [**`THIRD_PARTY_BENCHMARKS.md`**](./THIRD_PARTY_BENCHMARKS.md) (**`42/48` Core `PASS`** vs Rust Best-of-Config `44/48` + **`9/12` Hard Stress `PASS`** including `pilot87`, `AUG2D`, `maxG11`; **`1.31×` Cold E2E / `1.28×` Warm geomean**).
> **Looking for the `GenPowerCone` algorithmic breakthrough (500 hard high-dim cases vs Rust Best-of-4 Tuned) + 3,000-case differential & 10,002-case malformed fuzzing?** See [**`FUZZ_VERIFICATION.md`**](./FUZZ_VERIFICATION.md) (**`491/500` vs Rust Best-of-4 `456/500`**, **`99.87%` exact / `100.0%` equiv parity**, `0` panics).
> **Looking for large-scale synthetic stress tests (up to `n = 2,000 / m = 6,048` + `DualInfeasible`)?** See [**`INDUSTRIAL_BENCHMARKS.md`**](./INDUSTRIAL_BENCHMARKS.md) and transparent scaling limits in [**`LIMITATIONS.md`**](./LIMITATIONS.md).

---

## 1. Environment, Measurement Regimes & Reproducibility

- **Platform**: Apple Silicon macOS (single-threaded execution, default Clarabel tolerances `tol_gap_abs = tol_gap_rel = tol_feas = 1e-8`)
- **MoonBit Toolchain**: `moon 0.1.20261207` (`moonc v1.0.0-rc2` locally; CI verified across Linux, macOS, and Windows)
- **Upstream Baseline**: `Clarabel.rs v0.11.1` (Rust release build via official `clarabel==0.11.1`, single-threaded QDLDL; note that upstream `Clarabel.rs/Cargo.toml` defines `sdp = ["blas", "lapack", "indexmap"]`, so WebAssembly SDP requires cross-compiling an external C/Fortran BLAS/LAPACK toolchain, whereas `clarabel.mbt` compiles all 7 cones + Chordal SDP directly to `503.4 KB` raw / `173.8 KB` Brotli WebAssembly with zero external toolchain)
- **Three Explicitly Separated Timing Regimes**:
  1. **Cold Setup + Solve**: `bench_qp_3x3_full_solve` (and Cold E2E `n = 5` median/p95 column in [`THIRD_PARTY_BENCHMARKS.md`](./THIRD_PARTY_BENCHMARKS.md))
  2. **Warm Re-Solve**: single-problem benchmarks after one-time symbolic AMD/QDLDL setup (`moon bench --release`, 10 batches)
  3. **Parametric Hot Update Batch**: `bench_parametric_frontier_10pt` and `bench_mpc_parametric_12step` (10 consecutive in-place updates + solves)

Reproduce locally:

```bash
# Run full verification suite across all 4 targets (wasm, wasm-gc, js, native --release)
bash scripts/verify.sh

# Run all 22 release performance benchmarks on Native, Wasm, and JS
moon bench --target native --release
moon bench --target wasm --release
moon bench --target js --release
```

---

## 2. Accuracy & Iteration Parity vs Upstream `Clarabel.rs v0.11.1` (20 / 20 Cases)

Every problem below is regression-tested across **3 OS (Linux, macOS, Windows) × 4 backends (`wasm`, `wasm-gc`, `js`, `native`)** inside `oracle_golden_test.mbt` and independently audited by `verify_solution` (unscaled primal/dual KKT residuals, duality gap, complementarity, and strict primal/dual membership across every cone).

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

> **Result**: **20 / 20 certified parity** against upstream Rust `Clarabel.rs v0.11.1` across every conic class (including `GenPowerConeT`, `8×8 PSD`, `n=600` sparse LP, 50-cone Logistic Regression, 12-step receding-horizon LQR-MPC, and parsed QPS / SDPA `.dat-s` files).

---

## 3. Performance Comparison (`clarabel.mbt v0.8.0` Native / Wasm / JS vs `Clarabel.rs v0.11.1`)

All timings report mean ± σ from `moon bench --release` (10 batches) and Python `perf_counter` around Rust `clarabel==0.11.1` (30–300 runs after warmup). Each row explicitly marks its measurement regime: **Cold Setup+Solve**, **Warm Re-Solve**, or **10× Parametric Hot-Update**.

| Benchmark Problem | `Clarabel.rs v0.11.1` (Rust) | `clarabel.mbt` **Native** (`--release`) | Native / Rust | `clarabel.mbt` **Wasm** (`--release`) | `clarabel.mbt` **JS** (`--release`) |
| :--- | ---: | ---: | :---: | ---: | ---: |
| `bench_sparse_lp_n200` | `1.05 ms ± 35.6 µs` | **`1.08 ms ± 7.09 µs`** | **1.03×** | `2.58 ms ± 9.51 µs` | `3.10 ms ± 41.6 µs` |
| `bench_qp_3x3_full_solve` *(full setup+solve)* | `25.68 µs ± 4.02 µs` | **`24.09 µs ± 1.16 µs`** | **0.94×** | `71.05 µs ± 0.92 µs` | `39.77 µs ± 0.89 µs` |
| `bench_box_qp_n200` | `561.36 µs ± 17.9 µs` | **`754.55 µs ± 16.9 µs`** | **1.34×** | `2.17 ms ± 133 µs` | `2.70 ms ± 95.8 µs` |
| `bench_sparse_socp_portfolio_10d` | `39.47 µs ± 2.00 µs` | **`45.74 µs ± 0.83 µs`** | **1.16×** | `129.65 µs ± 0.61 µs` | `110.46 µs ± 3.66 µs` |
| `bench_sparse_multi_socp_n65` | `426.22 µs ± 10.4 µs` | **`521.15 µs ± 7.81 µs`** | **1.22×** | `1.33 ms ± 47.4 µs` | `1.46 ms ± 90.7 µs` |
| `bench_expcone_max_entropy_5` | `46.39 µs ± 1.97 µs` | **`71.61 µs ± 3.01 µs`** | **1.54×** | `160.53 µs ± 4.08 µs` | `111.40 µs ± 7.16 µs` |
| `bench_powercone_pnorm_10` | `144.00 µs ± 3.45 µs` | **`248.15 µs ± 14.3 µs`** | **1.72×** | `601.89 µs ± 37.6 µs` | `340.73 µs ± 4.80 µs` |
| `bench_sdp_maxcut_4x4` | `74.25 µs ± 4.75 µs` | **`66.78 µs ± 1.18 µs`** | **0.90×** | `142.18 µs ± 0.93 µs` | `125.14 µs ± 1.84 µs` |
| `bench_sdp_maxcut_6x6` | `142.00 µs ± 8.45 µs` | **`150.00 µs ± 2.20 µs`** | **1.06×** | `337.32 µs ± 2.76 µs` | `332.79 µs ± 2.63 µs` |
| `bench_parametric_frontier_10pt` *(10 solves)* | `354.32 µs ± 10.8 µs` | **`470.92 µs ± 14.5 µs`** | **1.33×** | `1.43 ms ± 20.0 µs` | `1.09 ms ± 64.3 µs` |
| `bench_sparse_lp_n600` *(1,813 constraints)* | `3.11 ms ± 58.3 µs` | **`3.64 ms ± 83.0 µs`** | **1.17×** | `8.72 ms ± 236 µs` | `10.00 ms ± 26.8 µs` |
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

### Highlights (All Values Directly Verified Against Table Above)

- **Sparse Low-Treewidth SDP Chordal Decomposition**: Pure-MoonBit Chordal Decomposition (`chordal.mbt`) reduces `clarabel.mbt`'s own `30×30` banded chain SDP solve time from `211.99 ms` (chordal disabled) down to **`1.20 ms`** (`1.02×` of Rust `1.17 ms`), and solves a `100×100` banded chain SDP (`3×3`–`5×5` cliques, `5,050` svec rows) in **`4.14 ms` Native (`1.005×` of Rust `4.12 ms`)** and **`8.67 ms` in pure WebAssembly**. High-treewidth random/dense SDPs (`control2`, `qap5`, `mcp100`, `control3`) remain `2.27×–5.03×` slower than Rust BLAS/LAPACK (improved 21%–29% in `v0.7.0` via contiguous supernode tail SAXPY in `qdldl.mbt`).
- **Native Parity on Symmetric Cones**: Across real-world third-party Netlib LP and Maros-Mészáros QP (`THIRD_PARTY_BENCHMARKS.md`), `clarabel.mbt` sits at `1.14×–1.36×` Cold E2E and `1.19×–1.31×` Warm vs Rust `Clarabel.rs v0.11.1`. Nonsymmetric cones (`1.54×–2.14×`) and large dense SDPs (`2.27×–5.03×`) remain slower than Rust (see [`LIMITATIONS.md`](./LIMITATIONS.md)).
- **Sub-Millisecond Pure-WebAssembly Solver Latency**: Small-to-medium problems — including **8×8 Möbius Max-Cut SDP (`799.9 µs`)**, **10×3D PowerCone (`601.9 µs`)**, and **8×4D GenPowerCone (`681.8 µs`)** — solve in under 1 ms in pure Wasm. Ten consecutive 12-step LQR-MPC parametric updates take **`2.46 ms` total (`246 µs` solver-only latency per update)** in pure Wasm, and a 10-point Markowitz Efficient Frontier sweep completes in **`1.43 ms`**.

---

## 4. Five-Pass Hot-Kernel Optimization Impact (`v0.1.0` Baseline → `v0.7.0`)

### Pass 1 (Commit `0b668be` — QDLDL, CSC, KKT Regularization, Dense Mul)
- Split symbolic vs numeric QDLDL refactorization (`qdldl_factor_numeric`), split packed `iwork`, and inlined permutation/zero-skipping solves.
- Register-accumulated `CscMatrix::symv`, hoisted CSC arrays, applied static KKT regularization directly onto `triua.nzval`, and specialized all 4 transpose paths in `DenseMat::mul`.

### Pass 2 (`v0.2.0` — Zero-Allocation 3D Cones, Dense SDP Kernels, Fused Nonneg & KKT Fast Paths)
1. **Zero-Allocation 3D Nonsymmetric Cones (`cones.mbt`)**:
   - Eliminated **10 heap allocations per PowerCone per iteration** and **6 per ExpCone per iteration** by inlining 3×3 Cholesky solves, unrolling `update_3d_hs_primal_dual` directly onto `DenseSym3.data[0..6]`, switching `exp_gradient_primal`/`pow_gradient_primal` to unboxed `(Double, Double, Double)` tuples, inlining `newton_raphson_powcone` with hoisted constants (zero closures), and adding register-only 3D scalar backtracking & barrier evaluation.
2. **Dense SDP Linear Algebra (`dense.mbt`)**:
   - Pre-allocated all SVD workspace buffers inside `DenseSVD` (zero per-iteration allocations), hoisted column offsets for stride-1 inner Jacobi loops, replaced `DenseEig` per-sweep `vec_norm` with a fused upper-triangle Frobenius scan, rewrote `DenseCholesky::factor` in stride-1 left-looking SAXPY order, and made the $O(n^4)$ `skron_triu` inner loop branchless via an $O(n^2)$ pre-mirror.
3. **Fused NonnegativeCone & Zero-Copy KKT Solve (`cones.mbt`, `kkt.mbt`, `qdldl.mbt`)**:
   - Fused `NonnegativeCone::combined_ds_shift` from 6 passes down to 1 single stride-1 pass and hoisted raw array refs across `Nonneg` hot loops.
   - Added `QDLDLFactorisation::solve_into` / `solve_add_into` to eliminate full `(n+m+p)` copies during KKT solves & iterative refinement, and skipped 3 `pmat.quad_form` scans per step whenever `P.nnz() == 0`.

### Pass 3 (`v0.3.0` — Zero-Allocation `GenPowerCone` & High-Dimensional `dim2 > 1` Parity)
- Precomputed `two_alpha`, `one_plus_a_over_a`, and `log_alpha_term` inside `GenPowerCone::new`, inlined `newton_raphson_genpowcone` (eliminating closures and `dim1` redundant `logsafe` calls per Newton iteration), made shifted feasibility checks zero-allocation, collapsed `update_dual_grad_h` to a single `exp`, and hoisted `mul_hs` / `compute_barrier`.
- Impact on `bench_genpowercone_pnorm_8`: Native `311.06 µs → 266.92 µs` (**+16.5%**), Wasm `812.29 µs → 681.77 µs` (**+19.1%**), JS `445.81 µs → 412.42 µs` (**+8.1%**).

### Pass 4 (`v0.4.0` → `v0.6.0` — Zero-Traversal CSR QDLDL, Identity-Factor Cache & Non-Expansive Chordal Gate)
- Precomputed exact ascending-order CSR row pattern of `L` (`qdldl_build_l_row_pattern`) once during symbolic factorization, eliminating all per-iteration elimination-tree walks (`etree`/`bwork`/`elim_buf`/`y_idx`) from `qdldl_factor_numeric`.
- Removed the wasted `(x2, z2)` KKT solve in `default_start()`, cached the identity-scaled `(L, D, Dinv)` factor across parametric `(q, b)` re-solves (invalidated automatically on `update_P`/`update_A`/`update_settings`), cached `(x2, z2)` dot/quadratic forms across Affine+Combined steps, and fused `CscMatrix::symv_residual_inf` for iterative refinement.
- Added the non-expansive chordal gate in `v0.6.0` (`chordal.mbt`), fixing near-dense hub-star over-expansion on real SDPLIB `control1`/`control2`.
- Impact: `bench_sparse_lp_n200` `1.20 ms → 1.08 ms` (`1.03×` of Rust, **1.39× total speedup** vs `v0.1.0`), `bench_sdp_chordal_chain_n100` `4.42 ms → 4.14 ms` (`1.005×` of Rust), `bench_mpc_parametric_12step` Wasm `2.78 ms → 2.46 ms`, and `bench_parametric_frontier_10pt` `535.16 µs → 470.92 µs` Native (`1.53 ms → 1.43 ms` Wasm).

### Pass 5 (`v0.7.0` — Contiguous Supernode Tail SAXPY & Dense SDP Kernel Tightening)
- Precomputed exact contiguous tail start indices (`l_tail_start[c]`) during symbolic QDLDL (`qdldl.mbt`), turning dense PSD supernode scatter/gather updates inside `qdldl_factor_numeric` and `qdldl_solve_permuted` into 4× unrolled stride-1 SAXPY/dot loops with zero-pivot skipping (`y_vals_cidx == 0.0`).
- Eliminated lower-triangle mirror writes in `DenseEig::eigvals`, cached exact column squared norms in `DenseSVD::factor`, and split `skron_triu` into branchless half-range `j < l` + `j == l` loops (`dense.mbt`).
- Measured impact on real & synthetic dense/high-treewidth SDPs: `SDPLIB qap5` `89.32 ms → 64.12 ms` (**-28.2%**, `4.09× → 2.92×`), `SDPLIB control2` `93.08 ms → 73.57 ms` (**-21.0%**, `3.05× → 2.27×`), `SDPLIB mcp100` `1121.96 ms → 793.04 ms` (**-29.3%**, `5.86× → 4.29×`), `sdp_maxcut_ring20` `13.88 ms → 10.69 ms` (**-23.0%**, `2.96× → 2.28×`), and Wasm dense `30×30` comparison `297 ms → 202 ms` (**-32.1%**).

| Benchmark Problem | Native (`v0.1.0` pre-Pass 1) | Native (`v0.1.0` post-Pass 1) | Native (`v0.7.0` post-Pass 5) | Total Native Speedup | Wasm (`v0.1.0` pre-Pass 1) | Wasm (`v0.7.0` post-Pass 5) | Total Wasm Speedup |
| :--- | ---: | ---: | ---: | :---: | ---: | ---: | :---: |
| `bench_sparse_lp_n200` | `1.50 ms` | `1.34 ms` | **`1.08 ms`** | **1.39× (+38.9%)** | `4.16 ms` | **`2.58 ms`** | **1.61× (+61.2%)** |
| `bench_qp_3x3_full_solve` | `29.32 µs` | `26.92 µs` | **`24.09 µs`** | **1.22× (+21.7%)** | `97.91 µs` | **`71.05 µs`** | **1.38× (+37.8%)** |
| `bench_box_qp_n200` | `994.03 µs` | `904.58 µs` | **`754.55 µs`** | **1.32× (+31.7%)** | `3.05 ms` | **`2.17 ms`** | **1.41× (+40.6%)** |
| `bench_sparse_socp_portfolio_10d` | `56.19 µs` | `52.74 µs` | **`45.74 µs`** | **1.23× (+22.8%)** | `188.37 µs` | **`129.65 µs`** | **1.45× (+45.3%)** |
| `bench_sparse_multi_socp_n65` | `647.43 µs` | `599.47 µs` | **`521.15 µs`** | **1.24× (+24.2%)** | `2.09 ms` | **`1.33 ms`** | **1.57× (+57.1%)** |
| `bench_expcone_max_entropy_5` | `88.97 µs` | `84.43 µs` | **`71.61 µs`** | **1.24× (+24.2%)** | `261.02 µs` | **`160.53 µs`** | **1.63× (+62.6%)** |
| `bench_powercone_pnorm_10` | `338.69 µs` | `323.97 µs` | **`248.15 µs`** | **1.36× (+36.5%)** | `958.47 µs` | **`601.89 µs`** | **1.59× (+59.2%)** |
| `bench_sdp_maxcut_4x4` | `85.97 µs` | `79.16 µs` | **`66.78 µs`** | **1.29× (+28.7%)** | `230.38 µs` | **`142.18 µs`** | **1.62× (+62.0%)** |
| `bench_sdp_maxcut_6x6` | `187.30 µs` | `166.09 µs` | **`150.00 µs`** | **1.25× (+24.9%)** | `549.71 µs` | **`337.32 µs`** | **1.63× (+63.0%)** |
| `bench_parametric_frontier_10pt` | `592.90 µs` | `564.89 µs` | **`470.92 µs`** | **1.26× (+25.9%)** | `2.11 ms` | **`1.43 ms`** | **1.48× (+47.6%)** |
