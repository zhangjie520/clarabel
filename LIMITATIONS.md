# Known Numerical Boundaries, Scaling Limits & Engineering Trade-offs (`v0.11.1`)

`clarabel.mbt` is engineered for **zero-FFI portability** (`wasm`, `wasm-gc`, `js`, `native`) — compiling all 7 cones, sparse SDP chordal decomposition, and MPS/QPS/SDPA parsers with zero external C/Fortran toolchain into a single **`441.3 KB` raw (`179.2 KB` gzip / `144.4 KB` Brotli, `moonc v1.0.0-rc3`)** WebAssembly binary (whereas upstream `Clarabel.rs`'s `sdp` feature depends on external `blas` and `lapack` crates in `Cargo.toml`, failing `wasm32-unknown-unknown` in `lapack-sys v0.14.0` without an external C/Fortran cross-compilation toolchain).

**We choose to compete on (1) `GenPowerCone` algorithmic robustness, (2) zero-FFI portability, and (3) client-side WebAssembly — NOT on native BLAS/LAPACK speed for dense SDPs.** Every number below traces directly to our `v0.11.1` single-threaded (`OPENBLAS_NUM_THREADS=1`, `RAYON_NUM_THREADS=1`) reports (solver core frozen at `6b54c32`):
- [**`PREREGISTRATION_BLIND_100.md`**](./PREREGISTRATION_BLIND_100.md): **Timestamped pre-registered 100-case blind test (`seed=20270601`)** with strictly disjoint `d2` (`d2 ∩ [8, 20] = ∅`), exact McNemar $p$-values, and automated Linux CI Rust artifact
- [**`FUZZ_VERIFICATION.md`**](./FUZZ_VERIFICATION.md): **5-way same-solver causal ablation (500 hard cases)** + **expanded 300-case holdout (`seed=20270101`)** + **4 real-data apps** + **3,000 differential** + **10,002 malformed mutations (`8,909 + 899 + 194 = 10,002`)** + **196 adversarial verifier attacks (`0/196` false `PASS`) & 33 metamorphic checks**
- [**`THIRD_PARTY_BENCHMARKS.md`**](./THIRD_PARTY_BENCHMARKS.md): **60 unmodified third-party standard files** (**48 Core** `n=5` Cold / `n=20` Warm + **12 Hard / Large Stress** under 30 s cap), verified with Raw KKT + Clarabel-style normalized + Standard **DIMACS 2-norm** ([`CERT_DEFINITION.md`](./CERT_DEFINITION.md))

---

## 1. Sparse Chordal SDPs vs. Dense / High-Treewidth SDPs & Hard-File Ceilings

- **Sparse Low-Treewidth SDPs (`30×30` up to `800×800` real SDPLIB `maxG11`)**:
  - When a PSD constraint has low-treewidth sparsity, AMD + symbolic QDLDL chordal completion, clique-graph merging, and Vandenberghe-Andersen dual PSD completion dramatically shrink dense blocks: real SDPLIB `mcp250-1` (`250×250`, `m = 31,375`) solves to `PASS` (`DIMACS = 2.2e-09`) in **`424.6 ms`**, and **`maxG11` (`800×800`, `m = 320,400`)** solves to `PASS` (`DIMACS = 1.5e-08`) in **`8.93 s`** in single-threaded pure MoonBit.
  - **Non-Expansive Chordal Gate**: Near-dense hub-star SDPs (`control1`, `control2`, `control3`) cause naive chordal decomposition to *expand* total `svec` dimension. Skipping expansion when `dim >= 8` and `decomposed_svec >= original_svec` recovers certified `17.784627`, `8.300000`, and `13.633267` (matching Rust `Clarabel.rs` when `chordal_decomposition_enable=false`).
- **Dense & High-Treewidth SDPs — Single-Block `dim <= 256` Capability Boundary (`SIZE_GUARD`) & 30 s `TIMEOUT`**:
  - Each surviving post-chordal PSD block allocates a dense `svec × svec` Hessian workspace (`bm = dim(dim+1)/2`). At `dim = 256`, `bm = 32,896`, so a dense `bm × bm` float64 matrix is ~8 GiB (and `dim >= 305` overflows 32-bit `Int` in `bm * bm`). Thus practical single-block dense PSD size in browsers is smaller (`dim <= ~60` in 2 GB Wasm32 memory), and `DefaultSolver::new` enforces **`dim <= 256`** after chordal decomposition as an explicit **`SIZE_GUARD`** capability boundary (returning structured `SolverError::BadInputData`, NOT an OS OOM, with `0` panics / `0` crashes):
    - **SDPLIB `theta6` (`300×300` dense, `4,375` constraints)**: `SIZE_GUARD` in `554.6 ms` (`Rust` hits 30 s `TIMEOUT`; Rust may solve under a longer time limit).
    - **SDPLIB `maxG51` (`1000×1000` random graph, `361×361` maximal fill-in clique)**: `SIZE_GUARD` in `738.5 ms` (`Rust` hits 30 s `TIMEOUT`; Rust may solve under a longer time limit).
    - **SDPLIB `arch0` (`161×161` truss topology)**: Hits 30 s `TIMEOUT` in single-threaded pure MoonBit simplicial `qdldl` (`5,669 ms / 2 iters`). Notably, single-threaded upstream Rust `Clarabel.rs` configured with `direct_solve_method = "qdldl"` *also* exceeds 30 s (`3,158 ms / 2 iters`, `~35 s` for 22 iters); Rust solves `arch0` in `9.75 s` by using its supernodal BLAS-3 **`faer`** linear solver (`817 ms / 2 iters`).
  - **Measured Warm Timing Gap on Dense/High-Treewidth SDPs (`clarabel.mbt` vs Rust native BLAS/LAPACK, 1-thread `n = 20`)**:

| SDP Benchmark | Clique / Block Character | `Clarabel.rs v0.11.1` Warm (ms) | `clarabel.mbt` Warm (ms) | Warm Ratio (`mbt/Rust`) |
| :--- | :--- | ---: | ---: | :---: |
| `sdp_maxcut_k4` (`4×4` dense) | Dense `10` svec | `0.047` | `0.040` | `0.85×` |
| `sdp_maxcut_petersen10` (`10×10` dense) | Dense `55` svec | `0.437` | `0.557` | `1.28×` |
| `sdp_maxcut_ring20` (`20×20` dense) | Dense `210` svec | `4.692` | `10.69` | `2.28×` |
| `SDPLIB control2` (`20×20` + `10×10` real) | Near-dense hub-star (`265` svec) | `32.97` | `75.10` | `2.28×` |
| `SDPLIB qap5` (`26×26` real) | Dense `351` svec | `28.13` | `65.19` | `2.32×` |
| `SDPLIB mcp100` (`100×100` random real) | High-fill random cliques | `214.08` | `793.74` | `3.71×` |
| `SDPLIB control3` (`30×30` + `15×15` real) | Near-dense hub-star (`585` svec) | `184.11` | `708.67` | `3.85×` |
| `SDPLIB theta1` (`50×50` real, Cold) | Dense `1,275` svec | `1,462.3` | `2,960.8` | `2.02×` |
| `SDPLIB maxG11` (`800×800` sparse, Cold) | Sparse low-treewidth (`m = 320,400`) | `2,573.8` | `8,932.4` | `3.47×` |

---

## 2. Single-Threaded Pure-MoonBit QDLDL vs Multi-Threaded Supernodal Solvers

- `clarabel.mbt` uses a single-threaded, scalar pure-MoonBit **AMD + CSR-precomputed QDLDL** simplicial $LDL^T$ solver (`amd.mbt`, `qdldl.mbt`).
- **Measured real-world performance (48 Core files, strictly single-threaded BLAS/Rayon)**: **`1.36×` Cold End-to-End (`n = 5`)** (`1.52×` Netlib LP, `1.14×` Maros-Mészáros QP, `1.45×` SDPLIB 1.2) and **`1.30×` Warm Re-Solve (`n = 20`)** vs Rust `Clarabel.rs v0.11.1`.
- **Large sparse LP/QP performance (Suite D)**: Solves real Netlib `ship08l` (`n = 4,283`) in `37.9 ms` (`1.05×` of Rust), Maros-Mészáros `AUG2D` (`n = 20,200, m = 10,000`) in `64.7 ms` (`PASS`, `DIMACS = 3.3e-14`), and classic hard Netlib `pilot87` (`n = 4,883, m = 8,491, nnz = 79,613`) in `18.85 s` (`5.33×` slower than Rust's `3.54 s`).
- `direct_solve_method` implements `"qdldl"` only (no FFI to external MKL/Pardiso/Panua).

---

## 3. Observed Numerical & Conditioning Boundaries on Real-World & Fuzz Suites

- **Real SDPLIB `truss2`, `truss6`, `truss7`**: Clarabel-style normalized dual scaling gives `max_rel = 1.1e-6..2.8e-6` (`REDUCED`, matching Rust default; Rust `chordal=false` pulls `truss2` to `6.7e-7` `PASS`). Only `5/16` Core SDPLIB files simultaneously satisfy both `KKT_PASS` and `DIMACS≤1e-6` (`BOTH_PASS`), reflecting raw $\ell_2$ vs scaled $\ell_\infty$ residuals on ill-conditioned `control`/`hinf` problems.
- **Real SDPLIB `hinf3` / `hinf10`**: Ill-conditioned $H_\infty$ synthesis SDPs — `hinf3` stops at `AlmostSolved(18)` (`REDUCED`, `max_rel = 7.9e-7`) vs Rust `chordal=false` `PASS`; `hinf10` stops at `AlmostSolved` (`REDUCED`) in both solvers.
- **Real SDPLIB `hinf12` (`Ext Cert = LARGE_SCALE_UNVERIFIED` in both MoonBit & Rust)**: Iterates reach `‖x‖∞ ~ 7.2e+11` (MoonBit) / `1.1e+12` (Rust), exceeding finite-precision raw-residual verification scale (known in the SDPLIB literature as an unattained infimum). Explicitly classified as `LARGE_SCALE_UNVERIFIED` ([`CERT_DEFINITION.md`](./CERT_DEFINITION.md)).
- **3,000-Case Differential Fuzz (`FUZZ_VERIFICATION.md`)**: `2,996/3,000` (`99.87%`) exact status parity, `3,000/3,000` (`100.0%`) equivalent parity, `2,998/3,000` certified (the 2 uncertified cases are `lp_scaled_rankdef_425` and `pow_cone_extreme_324`, where both MoonBit and Rust identically hit `InsufficientProgress` on iter 10).

---

## 4. `GenPowerCone` Primal-Dual + 3rd-Order Scaling Boundaries (`v0.9.1`)

- **Timestamped Pre-Registered Blind 100 (`seed = 20270601`, `PREREGISTRATION_BLIND_100.md`)**: **`88/90 (97.8%)` bounded `BOTH_PASS`** (`0` panics, `124.3 ms`) vs `B_norm_only 51/90` ($p = 1.46\times 10^{-11}$) and `Rust_BestFixed 59/90` ($0$ panics, $p = 2.98\times 10^{-8}$); remaining bounded non-`PASS`: `b2_skew_d2_22_01` (`InsufficientProgress`, Rust also fails) and `b3_multi_4c_05` (`AlmostSolved` `REDUCED`, Rust passes). On the 10 analytical infeasible tasks, `8/10` return `PRIMAL_RAY_PASS` and `2/10` (`b5_analyt_infeas_01/02`, simultaneously primal-and-dual infeasible) return verified `DUAL_RAY_PASS` in both MoonBit and Rust BestFixed.
- **Expanded 300-Case Holdout (`seed = 20270101`)**: `286/300` (`95.3%`) `TASK_PASS` (`14` non-`PASS`: `9` `REDUCED`, `5` `FAIL`, all magnitudes in `FUZZ_VERIFICATION.md §3.3`).
- **500-Case Hard Suite (`seed = 20261226`)**: `491/500` (`98.2%`) `BOTH_PASS` (`9` non-`PASS`: `3` `REDUCED`, `6` `FAIL`, incl. reverse-failure fixture `gp500_172`).

---

## 5. Cross-Platform Floating-Point, Verifier & Parser Scope

- Elementary transcendentals (`exp`, `ln`, `pow`) differ by up to 1 ULP across Linux/macOS/Windows `libm` and V8 JS engines, causing occasional ±1 iteration shifts on nonsymmetric cones while converging to identical optima.
- **Continuous convex only** (no MILP/MIQP branch-and-bound); unsupported sections (`SOS`, `INDICATORS`, `QSECTION`, dense SDPA `.dat`) raise explicit `SolverError::BadInputData`.
- **10,002 malformed input mutations**: `8,909` rejected + `899` solved & certified + `194` valid non-optimal terminations + `0` silent false `Solved` = `10,002` (`0` panics).
- **196 adversarial certificate attacks + 33 metamorphic checks**: **`0 / 196` false `PASS`** and **`33 / 33` metamorphic PASS** in [`scripts/test_verifier_adversarial.py`](./scripts/test_verifier_adversarial.py) (finite-precision `NUMERICALLY_VERIFIED` predicate, not an exact-arithmetic theorem prover).
