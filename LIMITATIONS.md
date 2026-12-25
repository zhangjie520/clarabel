# Known Numerical Boundaries, Scaling Limits & Engineering Trade-offs (`v0.6.0`)

`clarabel.mbt` is engineered for **zero-FFI portability** (`wasm`, `wasm-gc`, `js`, `native`) — notably compiling full 7-cone + Chordal SDP + MPS/QPS/SDPA parsers into a single `478.9 KB` WebAssembly binary (whereas upstream `Clarabel.rs`'s `sdp` feature hard-depends on native C/Fortran `blas` and `lapack` in `Cargo.toml`). Being transparent about where a single-threaded pure-MoonBit interior-point solver excels — and where asymptotic, architectural, or floating-point ceilings begin — is essential for production users and benchmark reviewers.

Every figure below is traced directly to the same `v0.6.0` benchmark reports:
- [**`THIRD_PARTY_BENCHMARKS.md`**](./THIRD_PARTY_BENCHMARKS.md): **36 unmodified third-party standard files** (12 Netlib LP + 12 Maros-Mészáros QP + 12 SDPLIB 1.2)
- [**`INDUSTRIAL_BENCHMARKS.md`**](./INDUSTRIAL_BENCHMARKS.md): **66 synthetic stress & scale problems** (`cmd/industrial_bench`, up to `n = 2,000, m = 6,048`)
- [**`BENCHMARKS.md`**](./BENCHMARKS.md): **22 multi-backend benchmarks** (`moon bench --release`)

---

## 1. Sparse Chordal SDPs vs. Dense / Large-Clique SDPs

- **Sparse Low-Treewidth SDPs (`30×30` to `100×100`) — Accelerated via Pure-MoonBit Chordal Decomposition (`chordal.mbt`)**:
  - When a PSD constraint has sparse aggregate graph structure (e.g., banded chains, power-grid ladders, rings, arrow-head hierarchies, SDPA sparse duals), `clarabel.mbt` runs AMD + symbolic QDLDL chordal completion, clique-graph merging (`"clique_graph"`, `"parent_child"`, `"none"`), compact/standard reformulation, and Vandenberghe-Andersen dual PSD completion (`chordal_decomposition_enable = true` by default).
  - **Non-Expansive Chordal Gate (`v0.6.0`)**: Real-world SDPLIB testing (`control1`, `control2`) showed that near-dense hub-star blocks (`78–82%` dense) cause naive chordal decomposition to *expand* total `svec` dimension (`55 → 66`, `210 → 241`), degrading dual residuals even in upstream Rust `Clarabel.rs v0.11.1` default (`control1`: Rust default gets `18.065888`, `r_d_inf = 4.24e-2`). Under default `clique_graph` merging, `clarabel.mbt` skips counter-productive expansion when `dim >= 8` and `decomposed_svec >= original_svec`, solving `control1` to certified **`17.7846270`** (`r_d_inf = 1.79e-8`, `0.79×` faster than Rust default).
  - **Measured sparse SDP speed (warm re-solve)**: On a `30×30` bandwidth-2 chain SDP, chordal decomposition drops `clarabel.mbt`'s own runtime from `211.99 ms` (chordal disabled) to **`1.20 ms`** (**`176.7×` speedup vs own dense path**; `1.02×` vs Rust `Clarabel.rs` `1.17 ms`). A `60×60` ladder SDP solves in **`1.98 ms` Native (`1.06×` vs Rust) / `4.21 ms` Wasm**, and a `100×100` banded chain SDP (`5,050` svec rows) solves in **`4.14 ms` Native (`1.005×` vs Rust `4.12 ms`) / `8.67 ms` Wasm**. Note that matrix order alone does not measure difficulty — these 100×100 examples have small cliques (`3×3`–`5×5`); dense or high-treewidth `100×100` SDPs are vastly harder.
- **Dense & High-Treewidth SDPs (Real-World SDPLIB & Synthetic Dense Table)**:

| SDP Benchmark | Formulation / Clique Character | `Clarabel.rs v0.11.1` (ms) | `clarabel.mbt` Native (ms) | Ratio |
| :--- | :--- | ---: | ---: | :---: |
| `sdp_maxcut_k4` (`4×4` dense) | Dense `10` svec | `0.047` | **`0.040`** | **0.85×** |
| `sdp_maxcut_prism6` (`6×6` dense) | Dense `21` svec | `0.138` | **`0.133`** | **0.97×** |
| `sdp_maxcut_petersen10` (`10×10` dense) | Dense `55` svec | `0.437` | **`0.557`** | **1.28×** |
| `sdp_maxcut_torus12` (`12×12` dense) | Dense `78` svec | `0.981` | **`1.339`** | **1.37×** |
| `sdp_maxcut_ladder16` (`16×16` dense) | Dense `136` svec | `2.458` | **`4.687`** | **1.91×** |
| `sdp_maxcut_ring20` (`20×20` dense) | Dense `210` svec | `4.692` | **`13.88`** | **2.96×** |
| `SDPLIB control2` (`20×20` + `10×10` real) | Near-dense hub-star (`265` svec) | `30.56` | `93.08` | `3.05×` |
| `SDPLIB qap5` (`26×26` real) | Dense `351` svec | `21.86` | `89.32` | `4.09×` |
| `SDPLIB mcp100` (`100×100` sparse random real) | High-fill random graph cliques | `191.56` | `1121.96` | `5.86×` |
| `bench_sdp_dense_chain_n30` (`30×30`, chordal off) | Dense `465` svec | `43.45` | `211.99` | `4.88×` |

- **Why dense & high-treewidth SDPs run slower than Rust**:
  1. Each dense Nesterov-Todd SDP iteration forms the $s \times s$ symmetric Kronecker scaling block ($s = d(d+1)/2$, $O(d^4)$ entries in `skron_triu`) and runs pure-MoonBit $O(d^3)$ **Cyclic Jacobi Eigendecomposition** and **One-Sided Jacobi SVD** in `dense.mbt`.
  2. Upstream `Clarabel.rs` links native multi-threaded `faer` supernodal factorization and Apple Accelerate / OpenBLAS LAPACK `dsyev`/`dgesdd` and SIMD `dgemm` — which cannot compile to zero-FFI `wasm32-unknown-unknown`, whereas `clarabel.mbt` uses single-threaded scalar pure MoonBit so the identical code runs natively and inside WebAssembly.

---

## 2. Single-Threaded Pure-MoonBit QDLDL vs Multi-Threaded Supernodal Solvers

- `clarabel.mbt` uses a single-threaded, scalar pure-MoonBit **AMD + CSR-precomputed QDLDL** simplicial $LDL^T$ solver (`amd.mbt`, `qdldl.mbt`).
- **Measured performance**: On real Netlib LP (12 files) and Maros-Mészáros QP (12 files), warm solve geomean is **`1.60×`** and **`1.34×`** vs Rust `Clarabel.rs v0.11.1`; on large sparse synthetic LP/QP up to `n = 2,000 / m = 6,048` (`lp_chain_n2000` in **`13.02 ms`**, `1.12×`; `qp_tridiag_n1500` in **`5.45 ms`**, `1.17×`; `qp_laplacian2d_40x40` in **`9.25 ms`**, `1.31×`), pure-MoonBit Native tracks Rust closely.
- **Known ceiling**:
  - Very large 3D PDE grids, dense constraint blocks (`n > 10,000` with heavy fill-in), or high-treewidth SDPs (`mcp100`, `qap5`) experience simplicial fill-in and scalar cache misses compared to multi-threaded BLAS-3 supernodal direct solvers (`Pardiso`, `MKL`, `Faer`, `CHOLMOD`).
  - `direct_solve_method` implements `"qdldl"` only (no FFI to external MKL/Pardiso/Panua).

---

## 3. Observed Numerical & Conditioning Boundaries on Real-World & Stress Problems

Achievable unscaled KKT accuracy in IEEE-754 `f64` depends on the problem's specific scaling, primal/dual solution norms (`||x||`, `||z||`), constraint structure, and interior-point complementarity behavior rather than any single universal condition-number threshold. Observed behaviors across our test suites:

- **Ill-conditioned diagonal synthetic QPs (`stress_illcond_qp_1e6`, `1e8`, `1e10`)**: With Ruíz $L_\infty$ equilibration + static/dynamic QDLDL regularization + iterative refinement, these synthetic instances achieve exact iteration parity (`16/16`, `21/21`, `25/25`) with `|Δobj| ≤ 4.4e-15` and strict `PASS` KKT certification (`tol = 1e-6`). More severely scaled or poorly structured problems in `f64` can terminate with `AlmostSolved` (reduced tolerances) or `InsufficientProgress`.
- **Real SDPLIB `truss2`, `truss6`, `truss7` (raw vs scaled dual residual)**: Both `clarabel.mbt` and upstream Rust `Clarabel.rs v0.11.1` converge in identical iterations (`14/14`, `25/25`, `22/22`) to identical objectives (`|Δobj| ≤ 2.6e-11`) with raw unscaled dual residuals `1.07e-6`–`2.81e-6` (barely above our strict `1e-6` certificate cutoff because Clarabel's internal stopping criterion normalizes by `||z||∞ ≈ 2,450`, while `verify_solution` intentionally keeps `dual_scale = max(1, ||q||∞, ||Px||∞, ||Aᵀz||∞)` with `||q||∞ = 2`).
- **Real SDPLIB `hinf10` (`AlmostSolved`) & `hinf12` (unattained infimum)**: Classically ill-conditioned $H_\infty$ synthesis SDPs where `hinf10` stalls at reduced tolerances (`AlmostSolved` in both MoonBit `23` iters and Rust `24` iters) and `hinf12` drives `obj → 0` as `||x||∞ → 10^{12}` in both solvers, hitting `f64` cancellation limits. See [`THIRD_PARTY_BENCHMARKS.md` §5](./THIRD_PARTY_BENCHMARKS.md) for full details.
- **Rank-deficient equalities**: Handled via static/dynamic pivot regularization (`stress_rank_def_eq_7cone` certifies cleanly with duplicate linear equalities across all 7 cones), though severely redundant dense equality blocks increase KKT fill-in.

---

## 4. `GenPowerCone` Dual-Only Scaling (Upstream Parity)

- Matching upstream `Clarabel.rs v0.11.1` (`src/solver/core/cones/genpowcone.rs`), `GenPowerConeT(alpha, dim2)` uses **dual-only barrier scaling** (`Hs = μ H*(z)`) and **omits 3rd-order Mehrotra higher-order corrections** (`combined_ds_shift` uses `g * σμ`).
- **Impact**: `GenPowerConeT` achieves exact numerical parity with `Clarabel.rs v0.11.1` across both `dim2 = 1` and `dim2 > 1` cones (`genpowcone_oracle_test.mbt`), but typically requires slightly more iterations than the specialized 3D `PowerConeT(alpha)`. For 3D power cones (`alpha.length() == 2 && dim2 == 1`), prefer `PowerConeT(alpha)`.

---

## 5. Cross-Platform Floating-Point & Transcendental 1-ULP Sensitivity

- `clarabel.mbt` compiles to 4 distinct execution engines (`native`, `wasm`, `wasm-gc`, `js` across Linux, macOS, and Windows).
- Elementary transcendentals (`exp`, `ln`, `pow`, `sin`, `cos`) can differ by **1 ULP ($\approx 2.2 \times 10^{-16}$)** between platform `libm` and V8 JS implementations.
- **Observed effect**:
  - Symmetric cones (`Zero`, `Nonneg`, `SOC`, `PSD`) match tightly across all 3 OS × 4 targets.
  - Nonsymmetric cones (`ExponentialCone`, `PowerCone`, `GenPowerCone`) rely on a discontinuous `0.8×` backtracking line-search threshold; a 1-ULP rounding shift near the centrality boundary can alter total IPM iterations by **±1 to ±6** (e.g., `pow_pnorm_40`: 24 vs 18 iters; `bench_powercone_pnorm_10`: 14–16 on Linux/Windows V8 JS) while converging to identical optima (`|Δobj| < 4e-9`) with strict KKT certification.

---

## 6. Continuous Convex Scope & Parser Boundaries

- **Continuous convex problems only**: Like `Clarabel.rs`, `clarabel.mbt` solves continuous convex conic programs and does **not** implement branch-and-bound for MILP/MIQP.
- **MPS / QPS parser (`mps_parser.mbt`)**:
  - Supports both free-format and classic IBM fixed-column (including embedded-space names such as Netlib `forplan.mps`) Netlib / Maros-Mészáros LP & QP files (`NAME`, `OBJSENSE`, `OBJNAME`, `ROWS`, `COLUMNS`, `RHS`, `RANGES`, `BOUNDS`, `QUADOBJ`, `QMATRIX`, `ENDATA`).
  - Integer markers (`'MARKER' 'INTORG'/'INTEND'`) and `LI`/`UI`/`BV` bounds are parsed into their continuous LP/QP relaxations (`[0, 1]` for `BV`, `[val, ∞)`/`(-∞, val]` for `LI`/`UI`).
  - Unsupported non-standard extensions (`SOS`, `INDICATORS`, `QSECTION` quadratic constraints, Mosek `CONES` sections) return an explicit `SolverError::BadInputData` rather than silently altering problem semantics.
- **SDPA parser (`sdpa_parser.mbt`)**:
  - Supports **SDPA sparse format (`.dat-s`)** used by SDPLIB (both positive PSD blocks and negative diagonal LP blocks). Dense SDPA format (`.dat`) is not parsed and returns `BadInputData`.
- **Presolver (`presolver.mbt`)**:
  - Eliminates unbounded (`b_i ≥ inf_bound`) nonnegative constraints (matching upstream `Clarabel.rs`), but does not perform simplex-style singleton-row/column substitution or redundant equality elimination.
