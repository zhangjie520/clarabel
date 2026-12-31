# Architecture & Engineering Design (`clarabel.mbt v0.13.0`)

`clarabel.mbt` is a **100% pure-MoonBit, zero-FFI** interior-point solver for convex conic quadratic programs across all 7 Clarabel cones (`Zero`, `Nonnegative`, `SecondOrder`, `Exponential`, `Power`, `GenPower`, and `PSDTriangle` with automatic **Chordal DirectLDL** or **Matrix-Free FKN Dual-Schur** routing). One single MoonBit codebase compiles without conditional native glue to **`wasm`**, **`wasm-gc`**, **`js`**, and **`native`** across Linux, macOS, and Windows.

---

## 1. End-to-End Solver Pipeline

```mermaid
flowchart TD
    IN["Problem Inputs<br/>ProblemBuilder · parse_mps · parse_sdpa · parse_json_problem · scenarios.mbt"]
    VAL["Input Validation<br/>validate_problem (builder.mbt)"]
    PRE["Presolver<br/>presolver.mbt (redundant/empty rows)"]
    ROUTE{"SDP Backend Cost Router<br/>should_use_schur_psd (schur_kkt.mbt)"}
    CH["Chordal DirectLDL Path (Low-Treewidth Sparse SDP & General 7-Cone)<br/>amd.mbt -> qdldl.mbt -> chordal.mbt clique tree & merge"]
    SCHUR["Matrix-Free FKN Dual-Schur Path (Dense / High-Treewidth / Large PSD)<br/>schur_kkt.mbt: 4-tier FKN Schur + Jacobi PCG + factored R^-T(R^-1 X R^-T)R^-1"]
    EQ["Ruiz Equilibration<br/>equilibration.mbt (c, d, e scaling)"]
    LOOP["Homogeneous Self-Dual Embedding (HSDE) IPM Loop<br/>solver.mbt + checkpoint-backed PSD polish with rollback"]
    CONES["Cone Scaling, Barriers & 3rd-Order Corrections<br/>cones.mbt + dense.mbt (Householder+QL / Lanczos+Cholesky / Golub-Kahan SVD)"]
    RES["Residuals, Step Lengths & Stopping<br/>variables_residuals.mbt"]
    POST["Dual PSD Completion & Unscaling<br/>chordal.mbt (Vandenberghe-Andersen) + equilibration.mbt"]
    CERT["Independent KKT, Componentwise & Dual-Check Farkas Audit<br/>diagnostics.mbt (verify_solution)"]
    OUT["Verified Solution + Telemetry<br/>Native · JS · Wasm · Wasm-GC"]

    IN --> VAL --> PRE --> ROUTE
    ROUTE -->|"LP/QP/SOCP/Exp/Pow/GenPow or low-treewidth SDP"| CH --> EQ
    ROUTE -->|"Dense / high-treewidth / large PSD (Int64 1.5 GiB budget)"| SCHUR --> EQ
    EQ --> LOOP
    LOOP --> CONES --> RES
    RES -->|"not converged"| LOOP
    RES -->|"Solved / Infeasible / Limit"| POST --> CERT --> OUT
```

---

## 2. Package & Module Responsibility Map

Total pure-MoonBit codebase: **~25.1k LOC** across core solver, parsers, and executables listed below + **~10.9k LOC** test suites (**~36.0k LOC total**, `0` C/Rust/JS FFI imports across the entire repository).

### 2.1 Core Solver Kernel (`v0.13.0`)

| Module | Lines | Responsibility |
| :--- | ---: | :--- |
| `types.mbt` | 613 | Core types: `SupportedConeT`, `DefaultSettings`, `DefaultSolution`, `SolverStatus`, `SolverError`, `IterationTelemetry`, `ChordalSummary`. |
| `csc.mbt` | 979 | Compressed Sparse Column (`CscMatrix`) algebra: SpMV, symmetric SpMV, left/right diagonal scaling, transpose, upper-triangle extraction, structural validation. |
| `vec_math.mbt` | 396 | Zero-allocation `MutSlice` vector primitives (`dot`, `norm2`, `norm_inf`, `axpby`, `hadamard`, `scale`) used throughout inner IPM loops. |
| `dense.mbt` | 1,722 | Pure-MoonBit LAPACK-grade dense linear algebra: Householder tridiagonalization + implicit QL (`tred1`/`tql1`), certified Lanczos+Cholesky step-length fast path ($d \ge 200$), Golub-Kahan Householder bidiagonalization + implicit QR SVD (with relative deflation), 4-column tiled GEMM, `syrk_t_sym`, and L1-row-tiled 4×4 regularized Cholesky. |
| `amd.mbt` | 235 | Approximate Minimum Degree (AMD) fill-reducing permutation for both KKT factorization and sparse SDP chordal completion. |
| `qdldl.mbt` | 609 | Sparse quasi-definite $L D L^T$ symbolic elimination tree, numeric factorization, triangular solve with IEEE-754 deterministic subtraction ordering, and dynamic regularization. |
| `schur_kkt.mbt` | 1,565 | **Implicit matrix-free Dual-Schur KKT engine** ([`SCHUR_SDP_ALGORITHM.md`](./SCHUR_SDP_ALGORITHM.md)): 4-tier FKN adaptive Schur assembly, diagonal Jacobi equilibration, factored $R^{-T}(R^{-1} X R^{-T})R^{-1}$ congruence at $\kappa(W) > 10^4$, exact dual-row Schur iterative refinement with PCG preconditioning, and `Int64` 1.5 GiB memory budget guards. |
| `cones.mbt` | 3,592 | All 7 convex cones (`Zero`, `Nonneg`, `SOC`, `Exp`, `Power`, `GenPower`, `PSDTriangle`): Nesterov-Todd scaling (`matrix_free_psd` mode omits $O(d^4)$ `hs_mat` and caches symmetric $W = R R^T$); nonsymmetric barriers, **$M_z$-normalized Rank-(3,3) Dahl-Andersen Primal-Dual scaling & $O(d)$ 3rd-order contraction for `GenPowerCone`** ([`GENPOW_ALGORITHM.md`](./GENPOW_ALGORITHM.md)). |
| `chordal.mbt` | 1,850 | Sparse SDP chordal decomposition: aggregate sparsity graph, chordal extension, maximal clique tree extraction, cost-gated clique merging (`none` / `parent_child` / `clique_graph` Habib-Stacho + Kruskal MST), and Vandenberghe-Andersen exact dual PSD matrix completion. |
| `kkt.mbt` | 945 | Unified KKT backend dispatcher (`DirectLDL` + `SchurPSD`), sparse Rank-(3,3) block embedding for nonsymmetric cones, direct primal step recovery ($\Delta s = \Delta\tau\, b - r_z - A\Delta x$) in `SchurPSD`, and iterative refinement. |
| `equilibration.mbt` | 117 | Modified Ruiz equilibration ($c, d, e$ scaling vectors) preserving cone invariance across mixed symmetric/nonsymmetric cone blocks. |
| `presolver.mbt` | 104 | Structural presolve removing empty/redundant constraint rows and recovering exact full-space dual/slack vectors on postsolve. |
| `variables_residuals.mbt` | 830 | HSDE primal-dual variables $(x, s, z, \tau, \kappa)$, primal/dual/gap residual evaluators, affine/combined RHS assembly, and fraction-to-the-boundary step-size rules. |
| `solver.mbt` | 1,024 | `DefaultSolver` lifecycle, Mehrotra predictor-corrector loop, automatic DirectLDL vs Dual-Schur routing, checkpoint-backed post-convergence PSD polish with rollback, and convergence/infeasibility termination checks. |

### 2.2 High-Level APIs, Parsers, Verification & Executables

| Module / Package | Lines | Responsibility |
| :--- | ---: | :--- |
| `builder.mbt` | 905 | Ergonomic `CscBuilder`, `ProblemBuilder`, and `validate_problem` structural checker. |
| `diagnostics.mbt` | 1,137 | Independent unscaled KKT, componentwise backward error (`eta_p`, `eta_d`), and multi-coordinate / split-cone-invariant Farkas verifier (`verify_solution`). |
| `parametric.mbt` | 589 | `ParametricSolver` reusing CSC sparsity & symbolic factorization across batched `q`/`b` updates (`solve_batch`). |
| `scenarios.mbt` | 889 | 5 turnkey application builders: Markowitz SOCP + `sweep_markowitz_frontier`, Max-Entropy & Logistic `ExpCone`, Max-Cut SDP, Cobb-Douglas `GenPowerCone`, and Control Lyapunov LMI SDP. |
| `mps_parser.mbt` | 935 | Zero-dependency Netlib `.mps` and Maros-Mészáros `.qps` / `.SIF` (QPS subset) parser (free + IBM fixed-column auto-detection). |
| `sdpa_parser.mbt` | 371 | Zero-dependency SDPLIB sparse `.dat-s` parser supporting mixed PSD and diagonal LP blocks. |
| `json_io.mbt` | 601 | `Clarabel.rs`-compatible JSON problem import (`parse_json_problem`) and unscaled export. |
| `cmd/judge_bench/` | 874 | Standalone pure-`moonbitlang/core` native self-verification CLI (`--input`, `--tol 1e-8`, `--time-limit`, `--json`, `--emit-vectors`). |
| `cmd/main/main.mbt` | 224 | Multi-target runnable showcase exercising all 5 turnkey scenarios + Markowitz frontier sweep. |
| `cmd/wasm_demo/` | 2,051 | Zero-dependency Int32 byte-buffer WebAssembly ABI (`clarabel_demo.wasm`: `610.7 KB` raw / `238.4 KB` gz / `186.7 KB` Br linear; `590.6 KB` raw / `208.8 KB` gz / `162.9 KB` Br `wasm-gc` via `moonc v1.0.0-rc3`) powering the offline browser workbench and Node/TS ESM bridge. |
| `verified/invariants.mbt` | 210 | Formal verification package (`15/15` Z3-discharged `moon prove` proofs covering CSC structure, Ruiz scaling positivity, step-length bounds, and `Int64` memory-guard non-overflow). |
| `cmd/industrial_bench/` | 1,935 | Native benchmark driver for the 66-case synthetic scaling suite and `GenPowerCone` ablation/holdout/blind runners. |

---

## 3. Key Architectural Decisions & Trade-Offs

### 3.1 Why 100% Pure MoonBit with Zero FFI?
- **Portable Single-Binary Distribution**: Every target (`wasm`, `wasm-gc`, `js`, `native`) executes the exact same linear algebra, AMD, QDLDL, Dual-Schur SDP engine, chordal decomposition, and Householder/Golub-Kahan spectral kernels with zero external C/Fortran toolchains.
- **Concrete Portability Edge vs Upstream Rust**: Upstream `Clarabel.rs v0.11.1` requires external BLAS/LAPACK (`openblas-src` / `accelerate-src` / `intel-mkl-src`) for `--features sdp` (verified failing in `.github/workflows/rust_wasm32_probe.yml` run `51848260752`), whereas `clarabel.mbt` ships all 7 cones + Dual-Schur SDP + MPS/SDPA parsers + hardened verifier in **`610.7 KB` raw (`238.4 KB` gzip / `186.7 KB` Brotli)** linear WebAssembly and **`590.6 KB` raw (`208.8 KB` gzip / `162.9 KB` Brotli)** `wasm-gc`.
- **Closing the Dense SDP Gap Without FFI**: Replacing explicit $O(d^4)$ Kronecker assembly + Cyclic Jacobi with `schur_kkt.mbt` + Householder/Golub-Kahan `dense.mbt` cut single-threaded SDPLIB 1.2 geomean from `2.46×` Cold / `3.85×` Warm (`v0.11.1`) down to **`0.82×` Cold / `0.87×` Warm (`v0.13.0` Mac; `0.93×` Cold Linux x86_64)**, beat Rust on `theta1` (`15.5×` Mac / `17.3×` Linux), `theta2` (`50.8×` Mac / `49.8×` Linux), `arch0` (`2.69×` Mac / `2.86×` Linux, `40×` tighter), and `control1/2/3/4`, and enabled `300×300–512×512` pure and mixed `PSD+Zero/Nonneg/SOC` SDPs (`theta6`, `mcp500-1`, `psd512_soc5`) without `Int32` overflow. Supernodal-tail QDLDL also cut `pilot87` `4.5×` (`19.77 s` → `4.41 s` Mac / `6.09 s` Linux); remaining speed gaps are confined to huge sparse supernodal LP factorizations (`pilot87` vs `faer`) and `1000×1000` dense SVDs (`maxG51`) on 1 CPU thread.

### 3.2 Hot-Path Determinism & Memory Safety
1. **`MutSlice` Views (`vec_math.mbt`) & Pre-Allocated Workspaces**: Cone blocks borrow flat array slices with zero per-iteration heap churn in inner loops.
2. **Exact `Int64` Memory-Budget Guards (`schur_kkt.mbt`)**: Both Dual-Schur (`SCHUR_MAX_MEMORY_BYTES = 1.5 GiB`) and explicit-Kronecker DirectLDL (`DIRECT_PSD_MAX_MEMORY_BYTES = 1.5 GiB`) compute exact 64-bit allocation bounds prior to allocating any workspace, preventing `Int32` index overflow cleanly.
3. **Cross-Target Floating-Point Hygiene**: Explicit IEEE-754 subtraction ordering in `qdldl.mbt` (`d3c19b8`) avoids V8/Native FMA divergence across Linux, macOS, and Windows.
4. **Independent Unscaled Verification (`diagnostics.mbt`)**: `verify_solution` always audits raw unscaled `(P, q, A, b, cones)` with componentwise backward error (`eta_p`, `eta_d`, `is_strict_certified`) and multi-coordinate data-scale-hardened Farkas checks (`CERT_DEFINITION.md`).
