# Known Numerical Boundaries, Scaling Limits & Engineering Trade-offs (`v0.8.0`)

`clarabel.mbt` is engineered for **zero-FFI portability** (`wasm`, `wasm-gc`, `js`, `native`) — compiling all 7 cones, sparse SDP chordal decomposition, and MPS/QPS/SDPA parsers with zero external C/Fortran toolchain into a single **`503.4 KB` raw (`223.1 KB` gzip / `173.8 KB` Brotli)** WebAssembly binary (whereas upstream `Clarabel.rs`'s `sdp` feature depends on external `blas` and `lapack` crates in `Cargo.toml`, requiring an external C/Fortran cross-compilation toolchain such as Emscripten/OpenBLAS for WebAssembly SDP).

**We choose to win on (1) `GenPowerCone` algorithmic robustness, (2) zero-FFI portability, and (3) client-side WebAssembly — NOT on native multi-threaded BLAS/LAPACK speed for dense SDPs.** Every number below traces directly to our `v0.8.0` reports:
- [**`THIRD_PARTY_BENCHMARKS.md`**](./THIRD_PARTY_BENCHMARKS.md): **60 unmodified third-party standard files** (**48 Core** + **12 Hard / Large Stress** including `pilot87`, `AUG2D`, `theta1`, `theta6`, `arch0`, `mcp250-1`, `maxG11`, `maxG51` under a 30 s cap), verified with Raw KKT + Standard Clarabel + Standard **DIMACS 2-norm** ([`CERT_DEFINITION.md`](./CERT_DEFINITION.md))
- [**`FUZZ_VERIFICATION.md`**](./FUZZ_VERIFICATION.md): **500 hard high-dim `GenPowerCone` cases** vs Rust Default & Best-of-4 Tuned + **3,000 all-7-cone differential cases** + **10,002 malformed parser mutations**
- [**`INDUSTRIAL_BENCHMARKS.md`**](./INDUSTRIAL_BENCHMARKS.md) & [**`BENCHMARKS.md`**](./BENCHMARKS.md): **66 synthetic stress/scale problems** + **22 multi-backend benchmarks**

---

## 1. Sparse Chordal SDPs vs. Dense / High-Treewidth SDPs & Hard-File Ceilings

- **Sparse Low-Treewidth SDPs (`30×30` up to `800×800` real SDPLIB `maxG11`)**:
  - When a PSD constraint has low-treewidth sparsity, AMD + symbolic QDLDL chordal completion, clique-graph merging, and Vandenberghe-Andersen dual PSD completion dramatically shrink dense blocks: real SDPLIB `mcp250-1` (`250×250`, `m = 31,375`) solves to `PASS` (`DIMACS = 2.2e-09`) in **`424.6 ms`**, and **`maxG11` (`800×800`, `m = 320,400`)** solves to `PASS` (`DIMACS = 1.5e-08`) in **`8.93 s`** in single-threaded pure MoonBit!
  - **Non-Expansive Chordal Gate**: Near-dense hub-star SDPs (`control1`, `control2`, `control3`) cause naive chordal decomposition to *expand* total `svec` dimension. Skipping expansion when `dim >= 8` and `decomposed_svec >= original_svec` recovers certified `17.784627`, `8.300000`, and `13.633267` (matching Rust `Clarabel.rs` when `chordal_decomposition_enable=false`).
- **Dense & High-Treewidth SDPs — Single-Block `dim <= 256` Guard (`MEM_LIMIT`) & 30 s Timeout (`TIMEOUT`)**:
  - Because each surviving post-chordal PSD block allocates a dense `svec × svec` Hessian workspace (`bm = dim(dim+1)/2`), blocks with `dim >= 305` overflow 32-bit `Int` in `bm * bm` and require multi-GB RAM. In `v0.8.0`, `DefaultSolver::new` enforces **`dim <= 256`** after chordal decomposition and raises structured `SolverError::BadInputData` (`MEM_LIMIT`, `0` panics / `0` crashes):
    - **SDPLIB `theta6` (`300×300` dense, `4,375` constraints)**: `MEM_LIMIT` in `554.6 ms` (`Rust` also hits 30 s `TIMEOUT`).
    - **SDPLIB `maxG51` (`1000×1000` random graph, `361×361` maximal fill-in clique)**: `MEM_LIMIT` in `738.5 ms` (`Rust` also hits 30 s `TIMEOUT`).
    - **SDPLIB `arch0` (`161×161` truss topology)**: Hits 30 s `TIMEOUT` in single-threaded pure MoonBit (`Rust` solves in `9.75 s` using native Accelerate BLAS/LAPACK + `faer`).
  - **Measured Warm Timing Gap on Dense/High-Treewidth SDPs (`clarabel.mbt` vs Rust native BLAS/LAPACK)**:

| SDP Benchmark | Clique / Block Character | `Clarabel.rs v0.11.1` Warm (ms) | `clarabel.mbt` Warm (ms) | Warm Ratio (`mbt/Rust`) |
| :--- | :--- | ---: | ---: | :---: |
| `sdp_maxcut_k4` (`4×4` dense) | Dense `10` svec | `0.047` | `0.040` | `0.85×` |
| `sdp_maxcut_petersen10` (`10×10` dense) | Dense `55` svec | `0.437` | `0.557` | `1.28×` |
| `sdp_maxcut_ring20` (`20×20` dense) | Dense `210` svec | `4.692` | `10.69` | `2.28×` |
| `SDPLIB control2` (`20×20` + `10×10` real) | Near-dense hub-star (`265` svec) | `32.35` | `73.57` | `2.27×` |
| `SDPLIB qap5` (`26×26` real) | Dense `351` svec | `21.95` | `64.12` | `2.92×` |
| `SDPLIB mcp100` (`100×100` random real) | High-fill random cliques | `185.01` | `793.04` | `4.29×` |
| `SDPLIB control3` (`30×30` + `15×15` real) | Near-dense hub-star (`585` svec) | `143.78` | `723.70` | `5.03×` |
| `SDPLIB theta1` (`50×50` real, Cold) | Dense `1,275` svec | `1,462.3` | `2,960.8` | `2.02×` |
| `SDPLIB maxG11` (`800×800` sparse, Cold) | Sparse low-treewidth (`m = 320,400`) | `2,573.8` | `8,932.4` | `3.47×` |

---

## 2. Single-Threaded Pure-MoonBit QDLDL vs Multi-Threaded Supernodal Solvers

- `clarabel.mbt` uses a single-threaded, scalar pure-MoonBit **AMD + CSR-precomputed QDLDL** simplicial $LDL^T$ solver (`amd.mbt`, `qdldl.mbt`).
- **Measured real-world performance (`n = 5` median on 48 Core files)**: **`1.31×` Cold End-to-End** (`1.38×` Netlib LP, `1.14×` Maros-Mészáros QP, `1.42×` SDPLIB 1.2) and **`1.28×` Warm Re-Solve** vs Rust `Clarabel.rs v0.11.1`.
- **Large sparse LP/QP performance (Suite D)**: Solves real Netlib `ship08l` (`n = 4,283`) in `37.9 ms` (`1.05×` of Rust), Maros-Mészáros `AUG2D` (`n = 20,200, m = 10,000`) in `64.7 ms` (`PASS`, `DIMACS = 3.3e-14`), and classic hard Netlib `pilot87` (`n = 4,883, m = 8,491, nnz = 79,613`) in `18.85 s` (`5.33×` slower than Rust's `3.54 s` due to simplicial fill-in vs supernodal BLAS-3).
- `direct_solve_method` implements `"qdldl"` only (no FFI to external MKL/Pardiso/Panua).

---

## 3. Observed Numerical & Conditioning Boundaries on Real-World & Fuzz Suites

- **Real SDPLIB `truss2`, `truss6`, `truss7`**: Standard Clarabel/MOSEK relative dual scaling (`d_scale = max(1, ||q||∞, ||Px||∞, ||A^T z||∞)`) gives `max_rel = 1.1e-6..2.8e-6` (`REDUCED`, matching Rust default; Rust `chordal=false` pulls `truss2` to `6.7e-7` `PASS`). DIMACS 2-norm is `5.6e-7..1.5e-6` with zero cone violations.
- **Real SDPLIB `hinf3` / `hinf10`**: Ill-conditioned $H_\infty$ synthesis SDPs — `hinf3` stops at `AlmostSolved(18)` (`REDUCED`, `max_rel = 7.9e-7`) vs Rust `chordal=false` `PASS`; `hinf10` stops at `AlmostSolved` (`REDUCED`) in both solvers.
- **Real SDPLIB `hinf12` (`Ext Cert = UNATT_INF` in both MoonBit & Rust)**: Unattained infimum driving `‖x‖∞ → 7.2e+11` (MoonBit) / `1.1e+12` (Rust), raw `r_p = 21.1` / `14.5`. Explicitly rejected as `UNATT_INF` (`CERT_DEFINITION.md`).
- **3,000-Case Random All-7-Cone Differential Fuzz (`FUZZ_VERIFICATION.md`)**: **`2,996/3,000` (`99.87%`) exact status parity**, **`3,000/3,000` (`100.0%`) equivalent parity** (`|Δobj|` p50 = `5.08e-15`, p99 = `6.59e-09`, max = `5.25e-05`).

---

## 4. `GenPowerCone` Primal-Dual + 3rd-Order Scaling Boundaries (`v0.8.0`)

- In `v0.8.0`, `GenPowerConeT(alpha, dim2)` upgrades from dual-only scaling to **scale-normalized Dahl-Andersen Sparse Rank-(3,3) Primal-Dual scaling + exact $O(d)$ 3rd-order Mehrotra correction**, jumping from `346/350` (`v0.7.0`) to **`350/350` `Solved` & Certified (`0` stalls)** on the 350-case differential bucket and achieving **`491/500` (`98.2%`) `PASS` (`0` panics)** vs Rust Default `425/500` (`19` panics) and Rust Best-of-4 Tuned `456/500` (`5` panics) on the 500-case hard high-dim suite (`FUZZ_VERIFICATION.md`).
- **Remaining honest boundaries (`9 / 500` non-`PASS` cases on extreme `α_min = 0.0015`, `d1+d2 ≥ 20`, ill-conditioned scales)**: `3` `AlmostSolved` (`REDUCED`: `gp500_315`, `gp500_462`, `gp500_466`), `4` `InsufficientProgress` (`gp500_172`, `gp500_182`, `gp500_257`, `gp500_330`), and `2` `NumericalError` (`gp500_132`, `gp500_379`). On 7 of these 9 cases, tuned Rust passes; on 42 other cases, default `clarabel.mbt` passes where tuned Rust fails or degrades (net `+35` `PASS`).

---

## 5. Cross-Platform Floating-Point & Parser Scope

- Elementary transcendentals (`exp`, `ln`, `pow`) differ by up to 1 ULP across Linux/macOS/Windows `libm` and V8 JS engines, causing occasional ±1 iteration shifts on nonsymmetric cones while converging to identical optima (`|Δobj|` p99 ≤ `9.85e-09`).
- **Continuous convex only** (no MILP/MIQP branch-and-bound); MPS integer markers (`INTORG`/`LI`/`UI`/`BV`) relax to continuous bounds; unsupported sections (`SOS`, `INDICATORS`, `QSECTION`, dense SDPA `.dat`) raise explicit `SolverError::BadInputData`.
- **10,002 malformed input mutations** (`.mps`/`.qps`/`.dat-s`/JSON): **`0` panics/aborts, `0` silent false `Solved`**.
