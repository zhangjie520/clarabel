# Known Numerical Boundaries, Scaling Limits & Engineering Trade-offs (`v0.7.0`)

`clarabel.mbt` is engineered for **zero-FFI portability** (`wasm`, `wasm-gc`, `js`, `native`) — compiling all 7 cones, sparse SDP chordal decomposition, and MPS/QPS/SDPA parsers with zero external C/Fortran toolchain into a single **`484.6 KB` raw (`215.4 KB` gzip / `167.9 KB` Brotli)** WebAssembly binary (whereas upstream `Clarabel.rs`'s `sdp` feature depends on external `blas` and `lapack` crates in `Cargo.toml`, requiring an external C/Fortran cross-compilation toolchain such as Emscripten/OpenBLAS for WebAssembly SDP).

**We choose to win on zero-FFI portability and client-side WebAssembly, not on native multi-threaded BLAS/LAPACK speed for dense SDPs.** Every figure below traces directly to our `v0.7.0` reports:
- [**`THIRD_PARTY_BENCHMARKS.md`**](./THIRD_PARTY_BENCHMARKS.md): **48 unmodified third-party standard files** (16 Netlib LP + 16 Maros-Mészáros QP + 16 SDPLIB 1.2), externally verified via [`scripts/external_kkt_verifier.py`](./scripts/external_kkt_verifier.py) (`CERT_DEFINITION.md`)
- [**`FUZZ_VERIFICATION.md`**](./FUZZ_VERIFICATION.md): **3,000 random all-7-cone differential cases** vs `Clarabel.rs v0.11.1` + **10,002 malformed parser mutations**
- [**`INDUSTRIAL_BENCHMARKS.md`**](./INDUSTRIAL_BENCHMARKS.md) & [**`BENCHMARKS.md`**](./BENCHMARKS.md): **66 synthetic stress/scale problems** + **22 multi-backend benchmarks**

---

## 1. Sparse Chordal SDPs vs. Dense / High-Treewidth SDPs

- **Sparse Low-Treewidth SDPs (`30×30` to `100×100` small-clique chains/ladders)**:
  - When a PSD constraint has sparse aggregate graph structure (e.g., banded chains, power-grid ladders, rings, arrow-head hierarchies, SDPA sparse duals), `clarabel.mbt` runs AMD + symbolic QDLDL chordal completion, clique-graph merging (`"clique_graph"`, `"parent_child"`, `"none"`), compact/standard reformulation, and Vandenberghe-Andersen dual PSD completion.
  - **Non-Expansive Chordal Gate**: Real-world SDPLIB testing (`control1`, `control2`, `control3`) showed that near-dense hub-star blocks (`78–82%` dense) cause naive chordal decomposition to *expand* total `svec` dimension (`55 → 66`, `210 → 241`), degrading dual residuals even in upstream Rust `Clarabel.rs v0.11.1` default (`chordal=true`: `control1` gets `18.065888`, `Ext Cert = FAIL`; disabling chordal in Rust recovers exact `17.784627`). Under default `clique_graph` merging, `clarabel.mbt` skips counter-productive expansion when `dim >= 8` and `decomposed_svec >= original_svec`, recovering certified `17.784627`, `8.300000`, and `13.633267`.
  - **Scope caveat on `100×100` sparse chains**: Matrix order alone does not measure SDP hardness — our `bench_sdp_chordal_chain_n100` (`4.14 ms` Native / `8.67 ms` Wasm) decomposes into `3×3`–`5×5` cliques. Random/dense `100×100` SDPs like real SDPLIB `mcp100` have large fill-in cliques and take **`793.04 ms` warm (`1046.99 ms` cold)** in single-threaded pure MoonBit vs `185.01 ms` (`207.75 ms` cold) in Rust.
- **Dense & High-Treewidth SDPs (Real SDPLIB & Synthetic Dense Table — Post-`v0.7.0` Supernode SAXPY)**:

| SDP Benchmark | Clique / Block Character | `Clarabel.rs v0.11.1` Warm (ms) | `clarabel.mbt v0.7.0` Warm (ms) | Warm Ratio (`mbt/Rust`) |
| :--- | :--- | ---: | ---: | :---: |
| `sdp_maxcut_k4` (`4×4` dense) | Dense `10` svec | `0.047` | `0.040` | `0.85×` |
| `sdp_maxcut_prism6` (`6×6` dense) | Dense `21` svec | `0.138` | `0.133` | `0.97×` |
| `sdp_maxcut_petersen10` (`10×10` dense) | Dense `55` svec | `0.437` | `0.557` | `1.28×` |
| `sdp_maxcut_torus12` (`12×12` dense) | Dense `78` svec | `0.981` | `1.339` | `1.37×` |
| `sdp_maxcut_ladder16` (`16×16` dense) | Dense `136` svec | `2.458` | `3.77` | `1.53×` |
| `sdp_maxcut_ring20` (`20×20` dense) | Dense `210` svec | `4.692` | `10.69` | `2.28×` |
| `SDPLIB control2` (`20×20` + `10×10` real) | Near-dense hub-star (`265` svec) | `32.35` | `73.57` | `2.27×` *(down from `3.05×`)* |
| `SDPLIB qap5` (`26×26` real) | Dense `351` svec | `21.95` | `64.12` | `2.92×` *(down from `4.09×`)* |
| `SDPLIB mcp100` (`100×100` random real) | High-fill random cliques | `185.01` | `793.04` | `4.29×` *(down from `5.86×`)* |
| `SDPLIB control3` (`30×30` + `15×15` real) | Near-dense hub-star (`585` svec) | `143.78` | `723.70` | `5.03×` |

- **Why dense & high-treewidth SDPs remain slower than Rust**:
  1. `v0.7.0` added contiguous supernode tail SAXPY/dot unrolling (`l_tail_start` in `qdldl.mbt`), upper-triangle Jacobi (`DenseEig`), cached-norm `DenseSVD`, and branchless half-loop `skron_triu`, cutting `qap5`/`control2`/`mcp100`/`ring20` runtimes by **21%–29%**.
  2. Even with those optimizations, upstream `Clarabel.rs` links native multi-threaded `faer` supernodal factorization and Apple Accelerate / OpenBLAS LAPACK (`dsyev`/`dgesdd`/`dgemm`), whereas `clarabel.mbt` runs single-threaded scalar pure MoonBit so identical code runs in WebAssembly and JS.

---

## 2. Single-Threaded Pure-MoonBit QDLDL vs Multi-Threaded Supernodal Solvers

- `clarabel.mbt` uses a single-threaded, scalar pure-MoonBit **AMD + CSR-precomputed QDLDL** simplicial $LDL^T$ solver (`amd.mbt`, `qdldl.mbt`).
- **Measured real-world performance (`n = 5` median)**: Across 48 unmodified third-party files, overall Cold End-to-End geomean is **`1.32×`** (`1.36×` Netlib LP, `1.14×` Maros-Mészáros QP, `1.49×` SDPLIB 1.2) and Warm Re-Solve geomean is **`1.30×`** vs Rust `Clarabel.rs v0.11.1`. On synthetic sparse LP/QP up to `n = 2,000 / m = 6,048` (`lp_chain_n2000` in `13.02 ms`, `1.12×`), pure-MoonBit Native tracks Rust closely.
- **Excluded huge instances & known ceiling**:
  - Very large repository instances requiring `>10 s` single-threaded simplicial factorization or heavy fill-in (e.g., Netlib `pilot87`, Maros-Mészáros `AUG2D`, SDPLIB `maxG51` / `theta6`, or `n > 10,000` 3D PDE grids) are excluded from the quick-reproduction benchmark suite and will run substantially slower than multi-threaded BLAS-3 supernodal direct solvers (`Pardiso`, `MKL`, `Faer`, `CHOLMOD`).
  - `direct_solve_method` implements `"qdldl"` only (no FFI to external MKL/Pardiso/Panua).

---

## 3. Observed Numerical & Conditioning Boundaries on Real-World & Fuzz Suites

Achievable KKT accuracy in IEEE-754 `f64` depends on each instance's scaling, primal/dual solution norms (`||x||`, `||z||`), and interior-point complementarity rather than a single universal condition-number threshold. Observed behaviors across our suites:

- **Real SDPLIB `truss2`, `truss6`, `truss7` (`Ext Cert = REDUCED` in both MoonBit & Rust)**: Identical objectives (`|Δobj| ≤ 2.6e-11`), zero cone violations, and identical `comp_rel = 1.13e-6..2.81e-6` in both solvers (just above the strict `1e-6` `PASS` cutoff in `CERT_DEFINITION.md`).
- **Real SDPLIB `hinf1` / `hinf2` / `hinf3` / `hinf10` (ill-conditioned $H_\infty$ synthesis SDPs)**: 1-ULP sensitivity near reduced stopping tolerances causes `hinf1` to finish `AlmostSolved` (`REDUCED`, `max_rel = 6.24e-7`) in MoonBit vs `Solved` (`PASS`) in Rust, while `hinf2` and `hinf3` finish `Solved` (`PASS`) in MoonBit vs `AlmostSolved` (`REDUCED`) in Rust; `hinf10` finishes `AlmostSolved` (`REDUCED`) in both solvers (`raw_rp = 2.6e-3` in MoonBit vs `9.0e-3` in Rust).
- **Real SDPLIB `hinf12` (`Ext Cert = UNATT_INF` in both MoonBit & Rust)**: Unattained infimum where `‖x‖∞ → 10^{11..12}` and raw primal residual reaches `8.2` (MoonBit) / `14.5` (Rust). Explicitly rejected as `UNATT_INF` by `scripts/external_kkt_verifier.py` (`CERT_DEFINITION.md`).
- **3,000-Case Random Differential Fuzz (`FUZZ_VERIFICATION.md`)**: **2,991 / 3,000 (`99.70%`) exact status parity** (`99.87%` equivalent parity; `|Δobj|` p50 = `1.69e-15`, p99 = `5.89e-09`). The 4 non-equivalent stalls occur solely in the `genpow_high_dim2` bucket (`4 / 350`) due to `GenPowerCone` dual-only scaling without 3rd-order Mehrotra correction.

---

## 4. `GenPowerCone` Dual-Only Scaling (Upstream Parity)

- Matching upstream `Clarabel.rs v0.11.1` (`src/solver/core/cones/genpowcone.rs`), `GenPowerConeT(alpha, dim2)` uses **dual-only barrier scaling** (`Hs = μ H*(z)`) and **omits 3rd-order Mehrotra higher-order corrections**.
- **Impact**: `GenPowerConeT` achieves strong parity (`346/350` equiv parity in fuzzing, `|Δobj|` p99 = `1.11e-8`), but exhibits more iteration variance and occasional `InsufficientProgress` stalls (`4/350`) than the specialized 3D `PowerConeT(alpha)` (`400/400` exact parity!). For 3D power cones (`alpha.length() == 2 && dim2 == 1`), always prefer `PowerConeT(alpha)`.

---

## 5. Cross-Platform Floating-Point & Transcendental 1-ULP Sensitivity

- `clarabel.mbt` compiles to 4 distinct execution engines (`native`, `wasm`, `wasm-gc`, `js` across Linux, macOS, and Windows).
- Elementary transcendentals (`exp`, `ln`, `pow`, `sin`, `cos`) can differ by **1 ULP ($\approx 2.2 \times 10^{-16}$)** between platform `libm` and V8 JS implementations.
- **Empirical distribution from 3,000-case fuzzing (`FUZZ_VERIFICATION.md`)**:
  - Symmetric cones (`Zero`, `Nonneg`, `SOC`, `PSD`, `Infeasible`): **99.5%–100.0% exact iteration match** (`|Δiter|` p95 = `0`).
  - Nonsymmetric cones (`ExpCone`, `PowerCone`, `GenPowerCone`): **80.0%–87.2% exact iteration match** (`|Δiter|` p95 = `1..2`), with occasional ±1 to ±6 iteration shifts on coupled nonsymmetric problems (`pow_pnorm_40`: 24 vs 18; `bench_powercone_pnorm_10`: 14–16 on Linux/Windows JS) while converging to identical optima (`|Δobj|` p99 `≤ 1.11e-8`).

---

## 6. Continuous Convex Scope & Parser Boundaries

- **Continuous convex problems only**: Like `Clarabel.rs`, `clarabel.mbt` solves continuous convex conic programs and does **not** implement branch-and-bound for MILP/MIQP.
- **MPS / QPS parser (`mps_parser.mbt`)**: Supports free-format and IBM fixed-column (including embedded spaces such as Netlib `forplan.mps`) LP & QP files (`NAME`, `OBJSENSE`, `OBJNAME`, `ROWS`, `COLUMNS`, `RHS`, `RANGES`, `BOUNDS`, `QUADOBJ`, `QMATRIX`, `ENDATA`). Integer markers (`INTORG`/`INTEND`) and `LI`/`UI`/`BV` are relaxed to continuous bounds; unsupported sections (`SOS`, `INDICATORS`, `QSECTION` quadratic constraints, Mosek `CONES`) explicitly raise `SolverError::BadInputData`.
- **SDPA parser (`sdpa_parser.mbt`)**: Supports **SDPA sparse format (`.dat-s`)**; dense `.dat` format explicitly raises `BadInputData`.
- **JSON parser (`json_io.mbt`)**: Validates all CSC dimensions, `colptr` endpoints/monotonicity, `rowval` bounds, and finiteness — verified across **10,002 malformed input fuzz mutations (`0` panics, `0` silent false `Solved`)**.
- **Presolver (`presolver.mbt`)**: Eliminates unbounded (`b_i ≥ inf_bound`) nonnegative constraints (matching upstream `Clarabel.rs`), without simplex-style singleton elimination.
