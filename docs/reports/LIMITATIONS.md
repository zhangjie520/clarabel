# Known Numerical Boundaries, Scaling Limits & Engineering Trade-offs (`v0.13.0`)

`clarabel.mbt` is engineered for **zero-FFI portability** (`wasm`, `wasm-gc`, `js`, `native`) — compiling all 7 cones, **Matrix-Free FKN Dual-Schur & Chordal SDP**, and MPS/QPS/SDPA parsers with zero external C/Fortran toolchain into a single **`610.7 KB` raw (`238.4 KB` gzip / `186.7 KB` Brotli, `moonc v1.0.0-rc3`)** WebAssembly binary (whereas upstream `Clarabel.rs`'s `sdp` feature depends on external `blas` and `lapack` crates in `Cargo.toml`, failing `wasm32-unknown-unknown` in `lapack-sys v0.14.0` without an external C/Fortran cross-compilation toolchain).

Every number below traces directly to our `v0.13.0` single-threaded (`OPENBLAS_NUM_THREADS=1`, `RAYON_NUM_THREADS=1`) benchmark reports and raw JSON receipts (`benchmarks/v100_linux_wasm/`, verified on both Apple Silicon macOS and Linux x86_64 `AMD EPYC 9V74`, GitHub Actions Run `52980772781`):
- [**`THIRD_PARTY_BENCHMARKS.md`**](./THIRD_PARTY_BENCHMARKS.md): **60 unmodified third-party standard files** (**48 Core** `n=5` Cold / `n=20` Warm + **12 Hard / Large Stress** under 30 s cap)
- [**`PREREGISTRATION_UNSEEN_18.md`**](./PREREGISTRATION_UNSEEN_18.md): **18 timestamped pre-registered unseen third-party files** locked at commit `f51554f` before any `v0.12.0+` solver edits
- [**`PREREGISTRATION_BLIND_100.md`**](./PREREGISTRATION_BLIND_100.md) & [**`FUZZ_VERIFICATION.md`**](./FUZZ_VERIFICATION.md): **Blind 100 (`seed=20270601`)**, **500-case causal ablation**, **300-case holdout**, **4 real-data apps**, **3,000 differential**, **10,002 malformed mutations**, and **`0/235` adversarial false `PASS` + `37/37` metamorphic/split-cone checks**

---

## 1. Large / Dense SDP Scaling Boundaries (`v0.13.0` Dual-Schur vs Explicit-Kronecker)

- **Matrix-Free FKN Dual-Schur Eliminates `dim > 256` `SIZE_GUARD` on Pure PSD and Mixed PSD+Zero/Nonneg/SOC SDPs ([`SCHUR_SDP_ALGORITHM.md`](./SCHUR_SDP_ALGORITHM.md))**:
  - `schur_kkt.mbt` eliminates $O(d^4)$ explicit-Kronecker Hessian assembly in favor of $O(d^2)$ $W^{-1} = R^{-T} R^{-1}$ under an exact `Int64` `1.5 GiB` memory budget. Across all **78 unmodified real-world files** (48 Core + 12 Hard + 18 Unseen), `SIZE_GUARD` rejections dropped from `2/12` (`v0.11.1`) to **`0 / 78`**.
  - Verified large SDPLIB solves in single-threaded pure MoonBit (`v0.13.0`): `arch0` (`161×161`, `1.87 s` Mac / `2.57 s` Linux, `DIMACS = 2.55e-9`), `arch2` (`161×161`, `1.76 s` Mac / `2.27 s` Linux, `1.73e-10`), `mcp250-1` (`250×250`, `259.2 ms`, `2.17e-9`), **`mcp500-1` (`500×500`, `m = 125,250`, `3.10 s` Mac / `4.10 s` Linux, `2.94e-9`)**, `maxG11` (`800×800`, `5.27 s`, `2.80e-8`), and under a `60 s` budget **`theta6` (`300×300`, `n = 4,375`, `m = 45,150`, `43.0 s`, `2.92e-9` — where Rust `Clarabel.rs` hits OS timeout `> 62 s` / Linux OOM `16.3 GB`)**.
- **Remaining Hard SDP Wall-Clock & Mixed-Cone Boundaries (Honest Disclosure)**:
  - **30 s single-threaded cap on `1000×1000` / dense `500×500` SDPs**: On `maxG51` (`1000×1000`, `m = 500,500`) and dense `gpp500-1` (`500×500`, `nnzA = 125,750`), matrix-free Dual-Schur completes setup in `< 100 ms` with zero OOM, but 1-thread pure-MoonBit $O(d^3)$ SVD/Cholesky exceeds 30 s (`gpp500-1` halts cleanly under the hard `30.0 s` guard at `29.84 s` Mac / `29.86 s` Linux, `0` overruns; `maxG51` halts cleanly at `29.90 s` Mac; Rust hits 30 s `TIMEOUT` / OOM `32.3 GB` on Linux).
  - **Explicit-Kronecker Mixed-Cone Guard**: In `v0.13.0`, matrix-free Dual-Schur natively supports mixed-cone `PSD(dim > 256) + Zero + Nonneg + SOC` (verified `6/6` `CERT_1E8` on Mac arm64 and `5/6` on Linux x86_64 vs Rust `6/6` `OOM_OR_ABORT` under 5 GiB, see `benchmarks/v100_linux_wasm/mac_mixed_cone_psd512.json`). Mixing an undecomposable `PSD(dim > 256)` with nonsymmetric `Exp` / `Power` / `GenPower` cones, `DefaultSolver::new` still enforces `check_direct_psd_memory_budget` (`dim <= 256` / `1.5 GiB` `Int64` cap, returning structured `SolverError::BadInputData`, never OOM or `Int32` wrap).
  - **Browser Wasm32 Heap Limit**: Practical dense Schur / PSD problem sizes inside 2 GB Wasm32 browser tabs remain smaller than native 64-bit builds (`n <= ~1,500`, `d <= ~160` recommended interactively).
- **Measured Single-Threaded SDPLIB 1.2 Speed (`clarabel.mbt v0.13.0` vs Rust `Clarabel.rs v0.11.1`, `n = 5` Cold / `n = 20` Warm)**:
  - Core 16 SDPLIB 1.2 geomean dropped from `2.46×` Cold / `3.85×` Warm (`v0.11.1`) to **`0.82×` Cold / `0.87×` Warm (`v0.13.0` Mac; `0.93×` Cold / `0.98×` Warm Linux x86_64)** — faster than Rust on `truss1` (`0.85×`), `control1` (`0.44×`), `control2` (`0.49×`), `control3` (`0.68×`), `qap5` (`0.60×`), `mcp100` (`0.55×`), `theta1` (`33.2 ms`, `15.5×` Mac / `17.3×` Linux), `theta2` (`290.3 ms`, `50.8×` Mac / `49.8×` Linux), `arch0` (`1.87 s`, `2.69×` Mac / `2.86×` Linux), and `control4` (`419.4 ms`, `1.60×` Mac / `1.72×` Linux), while slower on `truss5` (`1.29 s` vs `0.44 s`), `mcp250-1` (`259.2 ms` vs `199.0 ms`), `mcp500-1` (`3.10 s` vs `1.01 s`), and `maxG11` (`5.27 s` vs `2.40 s`) where Rust's supernodal `faer` / LAPACK dominates.

---

## 2. Single-Threaded Pure-MoonBit QDLDL vs Multi-Threaded Supernodal Solvers

- `clarabel.mbt` uses a single-threaded, scalar pure-MoonBit **AMD + supernodal-tail CSR-precomputed QDLDL** simplicial $LDL^T$ solver (`amd.mbt`, `qdldl.mbt`) for LP, QP, SOCP, Exp, Power, GenPower, and low-treewidth chordal SDPs.
- **Measured real-world 48 Core geomean (strictly single-threaded BLAS/Rayon)**: **`1.07×` Cold End-to-End (`n = 5`)** (`1.37×` Netlib LP, **`1.09×` Maros-Mészáros QP**, **`0.82×` SDPLIB 1.2**) and **`1.13×` Warm Re-Solve (`n = 20`)** on Mac (`1.18×` Cold / `1.22×` Warm on Linux x86_64, SDPLIB `0.93×` Cold) vs Rust `Clarabel.rs v0.11.1`.
- **Large sparse LP/QP performance (Suite D)**: Solves real Netlib `ship08l` (`n = 4,283`) in `50.1 ms` (vs Rust `32.1 ms`), Maros-Mészáros `AUG2D` (`n = 20,200, m = 10,000`) in `20.8 ms` (`PASS`, `DIMACS = 3.34e-14`, matching Rust `21.0 ms`), and classic hard Netlib `pilot87` (`n = 4,883, m = 8,491, nnz = 79,613`) in `4.41 s` Mac / `6.09 s` Linux (`4.5×` faster than `v0.12.0` `19.77 s`, vs Rust `faer` `1.88 s` Mac / `4.13 s` Linux).
- `direct_solve_method` implements `"qdldl"` only (no FFI to external MKL/Pardiso/Panua).

---

## 3. Observed Numerical & Conditioning Boundaries on Real-World & Fuzz Suites

- **Real SDPLIB `hinf10` & `hinf4`**: Classically ill-conditioned $H_\infty$ synthesis SDPs — `hinf10` stops at `AlmostSolved` (`REDUCED`) in both solvers; unseen `hinf4` stops at `AlmostSolved` (`REDUCED`, `max_rel = 3.29e-8`, `dimacs = 6.19e-5`) in `clarabel.mbt` and Rust Default (Rust `chordal=false` reaches `KKT PASS`, `dimacs = 1.04e-5`).
- **Real SDPLIB `hinf12` (`Ext Cert = LARGE_SCALE_UNVERIFIED` in both MoonBit & Rust)**: Iterates reach `‖x‖∞ ~ 8.2e+11` (MoonBit) / `1.1e+12` (Rust), exceeding finite-precision raw-residual verification scale (known unattained infimum). Explicitly classified as `LARGE_SCALE_UNVERIFIED` ([`CERT_DEFINITION.md`](./CERT_DEFINITION.md)).
- **Real SDPLIB `gpp124-1` (Unseen 18 — upgraded to `Solved / STRICT_1E6` in `v0.13.0`)**: Previously `AlmostSolved (REDUCED)` in `v0.12.0`, `clarabel.mbt v0.13.0` now reaches full **`Solved` (`30` iters, `STRICT_1E6`, `max_rel = 2.26e-7`, `dimacs = 3.28e-7`) in `775.7 ms` Mac / `1.05 s` Linux**, while Rust still hits `30.0 s` `TIMEOUT` at `iter = 0`.
- **3,000-Case Differential Fuzz (`FUZZ_VERIFICATION.md`)**: `2,996/3,000` (`99.87%`) exact status parity, `3,000/3,000` (`100.0%`) equivalent parity, `2,998/3,000` certified (the 2 uncertified cases are `lp_scaled_rankdef_425` and `pow_cone_extreme_324`, where both MoonBit and Rust identically hit `InsufficientProgress` on iter 10).

---

## 4. `GenPowerCone` Primal-Dual + 3rd-Order Scaling Boundaries

- **Timestamped Pre-Registered Blind 100 (`seed = 20270601`, `PREREGISTRATION_BLIND_100.md`)**:
  - **Linux x86_64 (`benchmarks/v100_linux_wasm/linux_x86_64_blind100.json`)**: **`88/90 (97.8%)`** bounded `BOTH_1E6` (`83/90` at `1e-8`, `1` `REDUCED`, `1` non-panic `FAIL`, `0` panics, `191.4 ms`) vs `B_norm_only 50/90` ($p = 7.28\times 10^{-12}$), `C_norm_pd 68/90`, `Rust_Default 55/90` (`1` panic, $p = 2.33\times 10^{-10}$), `Rust_BestFixed 59/90` (`1` panic, `30:1`, $p = 2.98\times 10^{-8}$), and `Rust_Oracle4 68/90` (`21:1`, $p = 1.10\times 10^{-5}$). Remaining bounded non-`PASS`: `b2_skew_d2_22_01` (`InsufficientProgress`, Rust also fails) and `b3_multi_4c_05` (`AlmostSolved` `REDUCED`, Rust passes).
  - **Apple Silicon macOS (`benchmarks/v100_linux_wasm/mac_arm64_blind100.json`)**: **`87/90 (96.7%)`** bounded `BOTH_1E6` (`81/90` at `1e-8`, `3` `REDUCED`, `0` non-panic `FAIL`, `0` panics, `134.8 ms`) vs `B_norm_only 55/90`, `C_norm_pd 66/90`, `Rust_Default 57/90` (`1` panic, $p = 1.86\times 10^{-9}$), `Rust_BestFixed 61/90` (`27:1`, $p = 2.16\times 10^{-7}$), and `Rust_Oracle4 69/90` (`19:1`, $p = 4.01\times 10^{-5}$).
  - On the 10 analytical infeasible tasks, `8/10` return `PRIMAL_RAY_PASS` and `2/10` (`b5_analyt_infeas_01/02`, simultaneously primal-and-dual infeasible) return verified `DUAL_RAY_PASS` in both MoonBit and Rust BestFixed.
- **Expanded 300-Case Holdout (`seed = 20270101`)**: `286/300` (`95.3%`) `TASK_PASS` (`14` non-`PASS`: `9` `REDUCED`, `5` `FAIL`, all magnitudes in `FUZZ_VERIFICATION.md §3.3`).
- **500-Case Hard Suite (`seed = 20261226`)**: `491/500` (`98.2%`) `BOTH_PASS` (`9` non-`PASS`: `3` `REDUCED`, `6` `FAIL`, incl. reverse-failure fixture `gp500_172`).

---

## 5. Cross-Platform Floating-Point, Verifier & Parser Scope

- Elementary transcendentals (`exp`, `ln`, `pow`) differ by up to 1 ULP across Linux/macOS/Windows `libm` and V8 JS engines, causing occasional ±1 iteration shifts on nonsymmetric cones while converging to identical optima.
- **Continuous convex only** (no MILP/MIQP branch-and-bound); unsupported sections (`SOS`, `INDICATORS`, `QSECTION`, dense SDPA `.dat`) raise explicit `SolverError::BadInputData`.
- **10,002 malformed input mutations**: `8,909` rejected + `899` solved & certified + `194` valid non-optimal terminations + `0` silent false `Solved` = `10,002` (`0` panics).
- **235 adversarial certificate attacks + 37 metamorphic & split-cone invariance checks**: **`0 / 235` false `PASS`** and **`37 / 37` metamorphic PASS** in [`scripts/test_verifier_adversarial.py`](../../scripts/test_verifier_adversarial.py) (finite-precision `NUMERICALLY_VERIFIED` predicate, not an exact-arithmetic theorem prover).
