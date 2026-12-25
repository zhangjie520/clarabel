# Known Numerical Boundaries, Scaling Limits & Engineering Trade-offs (`v0.4.0`)

`clarabel.mbt` is engineered for **zero-FFI portability** (`wasm`, `wasm-gc`, `js`, `native`) and **certified primal-dual interior-point accuracy** matching upstream [`Clarabel.rs v0.11.1`](https://github.com/oxfordcontrol/Clarabel.rs). Being transparent about where a pure-MoonBit interior-point solver excels — and where asymptotic, architectural, or floating-point ceilings begin — is essential for production users and benchmark reviewers.

Every claim below is backed by direct measurement from the [64-problem industrial suite](./INDUSTRIAL_BENCHMARKS.md) (`cmd/industrial_bench`) and the [22-problem multi-backend benchmark suite](./BENCHMARKS.md).

---

## 1. Dense vs. Sparse SDP Scaling (`Chordal Decomposition` vs. Monolithic $O(n^4)$ Wall)

- **Sparse SDPs (`30×30` to `150×150`+) — Solved via Pure-MoonBit Chordal Decomposition (`chordal.mbt`, #3)**:
  - When a large PSD constraint has sparse aggregate graph structure (e.g., banded chains, power-grid/OPF ladders, rings, arrow-head hierarchies, SDPA sparse duals), `clarabel.mbt` automatically runs AMD + symbolic QDLDL chordal completion, clique-graph merging (`"clique_graph"`, `"parent_child"`, `"none"`), compact/standard reformulation, and Vandenberghe-Andersen dual PSD completion (`chordal_decomposition_enable = true` by default).
  - **Measured speedup**: On a `30×30` bandwidth-2 chain SDP, runtime drops from `211.99 ms` (dense) to **`1.20 ms`** (**`176.7×` speedup**, **`1.02×`** of Rust `Clarabel.rs v0.11.1`); a `60×60` 2×30 power-grid ladder SDP solves in **`1.98 ms` Native (`1.06×` of Rust) / `4.21 ms` Wasm**, and a **`100×100` SDP (`5,050` svec rows) solves in `4.42 ms` Native (`1.07×` of Rust) / `9.22 ms` Wasm**.
- **Truly Dense Monolithic SDPs (No Exploitable Sparsity)**:

| Dense PSD Matrix Size $d \times d$ | svec Dim $d(d+1)/2$ | `Clarabel.rs v0.11.1` (ms) | `clarabel.mbt` Native (ms) | Ratio |
| :---: | :---: | ---: | ---: | :---: |
| `4 × 4` (`K4`) | `10` | `0.047` | **`0.043`** | **0.90×** |
| `6 × 6` (`Prism-6`) | `21` | `0.138` | **`0.143`** | **1.04×** |
| `10 × 10` (`Petersen`) | `55` | `0.437` | **`0.632`** | **1.45×** |
| `12 × 12` (`3×4 Torus`) | `78` | `0.981` | **`1.515`** | **1.55×** |
| `16 × 16` (`Ladder-16`) | `136` | `2.458` | **`5.628`** | **2.29×** |
| `20 × 20` (`Ring-20`) | `210` | `4.692` | **`15.70`** | **3.35×** |
| `30 × 30` (`Chain-30`, chordal disabled) | `465` | `43.45` | `211.99` | `4.88×` |

- **Why truly dense SDPs remain bounded**:
  1. Each monolithic Nesterov-Todd SDP iteration forms the dense $s \times s$ symmetric Kronecker scaling block ($s = d(d+1)/2$, $O(d^4)$ entries in `skron_triu`) and runs pure-MoonBit $O(d^3)$ **Cyclic Jacobi Eigendecomposition** and **One-Sided Jacobi SVD** in `dense.mbt`.
  2. Unlike upstream `Clarabel.rs` (which links Apple Accelerate / OpenBLAS / MKL LAPACK `dsyev`/`dgesdd` and SIMD-vectorized BLAS `dgemm`), `clarabel.mbt` uses 100% pure MoonBit scalar loops so it compiles identically to WebAssembly and JavaScript.
  3. If a PSD cone has **no exploitable sparsity** (e.g. a dense primal Max-Cut matrix variable $X$ with `-I_svec` coupling rather than its sparse dual formulation), chordal decomposition cleanly detects `all_nz == true` and falls back to the monolithic dense cone. Reformulating graph SDPs in sparse dual form unlocks the full 100×+ chordal speedup.

---

## 2. Single-Threaded Pure-MoonBit QDLDL vs Multi-Threaded Supernodal Solvers

- `clarabel.mbt` uses a single-threaded, scalar pure-MoonBit **AMD + QDLDL** simplicial $LDL^T$ solver (`amd.mbt`, `qdldl.mbt`).
- **Measured strength**: On banded, network-flow, 1D/2D PDE, and MPC structures up to `n = 2,000 / m = 6,048` (`lp_chain_n2000`, `qp_laplacian2d_40x40`, `qp_tridiag_n1500`), pure-MoonBit Native runs within **`1.12× – 1.41×`** of Rust `Clarabel.rs` (solving 2,000-variable LPs in **13.6 ms**).
- **Known ceiling**:
  - Very large 3D PDE grids or dense constraint blocks (`n > 10,000` with heavy Cholesky fill-in) will experience simplicial fill-in and cache misses compared to multi-threaded BLAS-3 supernodal direct solvers (`Pardiso`, `MKL`, `Faer`, `CHOLMOD`).
  - `direct_solve_method` currently implements `"qdldl"` only (no FFI to external MKL/Pardiso/Panua).
- **Planned improvement**: [**Issue #4 (`v0.4.0`)**](https://github.com/zhangjie520/clarabel/issues/4) targets large-scale parametric warm-start reuse and sparse KKT throughput.

---

## 3. IEEE-754 `f64` Conditioning & Convergence Ceilings

Interior-point methods form the augmented KKT normal equations whose effective condition number squares near complementarity ($\mu \to 0$):

- **Verified through $\kappa(P) = 10^{10}$**: In the 64-problem suite (`stress_illcond_qp_1e6`, `1e8`, `1e10`), Ruíz $L_\infty$ equilibration + static/dynamic QDLDL regularization + iterative refinement achieve exact iteration parity (`16/16`, `21/21`, `25/25`) with `|Δobj| ≤ 4.4e-15` and strict `PASS` KKT certification (`tol = 1e-6`).
- **Expected ceiling ($\kappa > 10^{12}$)**: When problem data spans $> 12$ orders of magnitude, IEEE-754 `f64` machine epsilon ($\approx 2.22 \times 10^{-16}$) limits achievable unscaled residuals to $\sim 10^{-4}$–$10^{-6}$, causing `Clarabel` (both Rust and MoonBit) to return `AlmostSolved` (reduced tolerances) or `InsufficientProgress`.
- **Rank-deficient equalities**: Handled safely via static/dynamic pivot regularization (`stress_rank_def_eq_7cone` certifies cleanly with duplicate linear equalities across all 7 cones simultaneously), though severely redundant dense equality blocks still increase KKT fill-in.

---

## 4. `GenPowerCone` Dual-Only Scaling (Upstream Parity)

- Matching upstream `Clarabel.rs v0.11.1` (`src/solver/core/cones/genpowcone.rs`), `GenPowerConeT(alpha, dim2)` uses **dual-only barrier scaling** (`Hs = μ H*(z)`) and **omits 3rd-order Mehrotra higher-order corrections** (`combined_ds_shift` uses `g * σμ`).
- **Impact**: `GenPowerConeT` achieves exact numerical parity with `Clarabel.rs v0.11.1` across both `dim2 = 1` and high-dimensional `dim2 > 1` cones (`genpowcone_oracle_test.mbt`), but typically converges in slightly more iterations than the specialized 3D `PowerConeT(alpha)` (which implements primal-dual scaling + 3rd-order correction). For 3D power cones (`alpha.length() == 2 && dim2 == 1`), prefer `PowerConeT(alpha)` over `GenPowerConeT([alpha, 1-alpha], 1)`.

---

## 5. Cross-Platform Floating-Point & Transcendental 1-ULP Sensitivity

- `clarabel.mbt` compiles to 4 distinct execution engines (`native`, `wasm`, `wasm-gc`, `js` across Linux, macOS, and Windows).
- Elementary transcendentals (`exp`, `ln`, `pow`, `sin`, `cos`) can differ by **1 ULP ($\approx 2.2 \times 10^{-16}$)** between platform `libm` and V8 JS implementations.
- **Observed effect**:
  - Symmetric cones (`Zero`, `Nonneg`, `SOC`, `PSD`) are virtually bit-identical across all 3 OS × 4 targets.
  - Nonsymmetric cones (`ExponentialCone`, `PowerCone`, `GenPowerCone`) rely on a discontinuous `0.8×` backtracking line-search threshold; a 1-ULP difference near the centrality boundary can shift total IPM iterations by **±1 to ±3** (e.g., `exp_logreg_m120`: 17 vs 20 iters; `exp_max_entropy_50`: 12 vs 10 iters; `bench_powercone_pnorm_10`: 15 vs 14 on Linux V8 JS) while converging to identical optima (`|Δobj| < 4e-9`) with strict KKT certification.
- Similarly, minor degree tie-breaking differences between pure-MoonBit `amd.mbt` and upstream Rust `amd` can cause ±1–3 iteration shifts on heavily coupled nonsymmetric problems without affecting optimal values.

---

## 6. Continuous Convex Scope & Parser Boundaries

- **Continuous convex problems only**: Like `Clarabel.rs`, `clarabel.mbt` solves continuous convex conic programs. It does **not** implement branch-and-bound for Mixed-Integer Linear/Quadratic/Conic programs (MILP/MIQP).
- **MPS / QPS parser (`mps_parser.mbt`)**:
  - Supports standard free-format & fixed-format Netlib / Maros-Mészáros LP & QP files (`NAME`, `OBJSENSE`, `OBJNAME`, `ROWS`, `COLUMNS`, `RHS`, `RANGES`, `BOUNDS`, `QUADOBJ`, `QMATRIX`, `ENDATA`).
  - Integer markers (`'MARKER' 'INTORG'/'INTEND'`) and `LI`/`UI`/`BV` bounds are parsed into their continuous LP/QP relaxations (`[0, 1]` for `BV`, `[val, ∞)`/`(-∞, val]` for `LI`/`UI`).
  - Non-standard solver-specific extensions (`SOS`, `INDICATORS`, `QSECTION` quadratic constraints, `CONES` Mosek MPS extensions) are not currently supported.
- **SDPA parser (`sdpa_parser.mbt`)**:
  - Supports **SDPA sparse format (`.dat-s`)** used by SDPLIB (both positive PSD blocks and negative diagonal LP blocks).
  - Dense SDPA format (`.dat`) is not parsed.
- **Presolver (`presolver.mbt`)**:
  - Eliminates unbounded (`b_i ≥ inf_bound`) nonnegative constraints (matching upstream `Clarabel.rs`), but does not perform simplex-style singleton-row/column substitution or redundant equality elimination.
