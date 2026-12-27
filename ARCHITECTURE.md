# Architecture & Engineering Design (`clarabel.mbt v0.11.1`)

`clarabel.mbt` is a **100% pure-MoonBit, zero-FFI** interior-point solver for convex conic quadratic programs across all 7 Clarabel cones (`Zero`, `Nonnegative`, `SecondOrder`, `Exponential`, `Power`, `GenPower`, and `PSDTriangle` with sparse chordal decomposition). One single MoonBit codebase compiles without conditional native glue to **`wasm`**, **`wasm-gc`**, **`js`**, and **`native`** across Linux, macOS, and Windows.

---

## 1. End-to-End Solver Pipeline

```mermaid
flowchart TD
    IN["Problem Inputs<br/>ProblemBuilder · parse_mps · parse_sdpa · parse_json_problem · scenarios.mbt"]
    VAL["Input Validation<br/>validate_problem (builder.mbt)"]
    PRE["Presolver<br/>presolver.mbt (redundant/empty rows)"]
    CH["Chordal Decomposition (Optional / Auto for Sparse SDP)<br/>amd.mbt -> qdldl.mbt logical elim -> chordal.mbt clique tree & merge"]
    EQ["Ruiz Equilibration<br/>equilibration.mbt (c, d, e scaling)"]
    INIT["HSDE Initialization<br/>solver.mbt + cones.mbt"]
    LOOP["Homogeneous Self-Dual Embedding (HSDE) IPM Loop<br/>solver.mbt"]
    KKT["Sparse Quasi-Definite KKT Assembly & Factorization<br/>kkt.mbt + qdldl.mbt + iterative refinement"]
    CONES["Cone Scaling, Barriers & 3rd-Order Corrections<br/>cones.mbt + dense.mbt (Jacobi eig / Cholesky / SVD)"]
    RES["Residuals, Step Lengths & Stopping<br/>variables_residuals.mbt"]
    POST["Dual PSD Completion & Unscaling<br/>chordal.mbt (Vandenberghe-Andersen) + equilibration.mbt"]
    CERT["Independent KKT & Dual-Check Farkas Audit<br/>diagnostics.mbt (verify_solution)"]
    OUT["Verified Solution + Telemetry<br/>Native · JS · Wasm · Wasm-GC"]

    IN --> VAL --> PRE --> CH --> EQ --> INIT --> LOOP
    LOOP --> KKT --> CONES --> RES
    RES -->|"not converged"| LOOP
    RES -->|"Solved / Infeasible / Limit"| POST --> CERT --> OUT
```

---

## 2. Package & Module Responsibility Map

Total library + executable + test footprint: **~32.1k lines of pure MoonBit** (`0` C/Rust/JS FFI imports in the core solver library).

### 2.1 Core Solver Kernel (Frozen at `6b54c32` since `v0.9.0`)

| Module | Lines | Responsibility |
| :--- | ---: | :--- |
| `types.mbt` | 613 | Core types: `SupportedConeT`, `DefaultSettings`, `DefaultSolution`, `SolverStatus`, `SolverError`, `IterationTelemetry`, `ChordalSummary`. |
| `csc.mbt` | 979 | Compressed Sparse Column (`CscMatrix`) algebra: SpMV, symmetric SpMV, left/right diagonal scaling, transpose, upper-triangle extraction, structural validation. |
| `vec_math.mbt` | 396 | Zero-allocation `MutSlice` vector primitives (`dot`, `norm2`, `norm_inf`, `axpby`, `hadamard`, `scale`) used throughout inner IPM loops. |
| `dense.mbt` | 911 | Pure-MoonBit dense linear algebra for PSD & nonsymmetric cones: symmetric Cholesky ($L L^T$), Cyclic Jacobi eigendecomposition, SVD, triangular solves, `svec`/`smat` isometric packing. |
| `amd.mbt` | 235 | Approximate Minimum Degree (AMD) fill-reducing permutation for both KKT factorization and sparse SDP chordal completion. |
| `qdldl.mbt` | 609 | Sparse quasi-definite $L D L^T$ symbolic elimination tree, numeric factorization, triangular solve with IEEE-754 deterministic subtraction ordering, and dynamic regularization. |
| `cones.mbt` | 3,573 | All 7 convex cones (`Zero`, `Nonneg`, `SOC`, `Exp`, `Power`, `GenPower`, `PSDTriangle`): Nesterov-Todd scaling for symmetric cones; nonsymmetric barriers, **$M_z$-normalized Rank-(3,3) Dahl-Andersen Primal-Dual scaling & $O(d)$ 3rd-order contraction for `GenPowerCone`**, and exact 3rd-order corrections for `Exp`/`Power`. |
| `chordal.mbt` | 1,834 | Sparse SDP chordal decomposition: aggregate sparsity graph, chordal extension, maximal clique tree extraction, clique merging (`none` / `parent_child` / `clique_graph` Habib-Stacho + Kruskal MST), compact/standard equality augmentation, and Vandenberghe-Andersen exact dual PSD matrix completion. |
| `kkt.mbt` | 859 | Sparse quasi-definite KKT matrix construction, static/dynamic regularization, sparse Rank-(3,3) block embedding for nonsymmetric cones, and two-pass iterative refinement (`solve_kkt`). |
| `equilibration.mbt` | 117 | Modified Ruiz equilibration ($c, d, e$ scaling vectors) preserving cone invariance across mixed symmetric/nonsymmetric cone blocks. |
| `presolver.mbt` | 104 | Structural presolve removing empty/redundant constraint rows and recovering exact full-space dual/slack vectors on postsolve. |
| `variables_residuals.mbt` | 820 | HSDE primal-dual variables $(x, s, z, \tau, \kappa)$, primal/dual/gap residual evaluators, affine/combined RHS assembly, and fraction-to-the-boundary step-size rules. |
| `solver.mbt` | 823 | `DefaultSolver` lifecycle (`new`, `solve`, `solve_with_telemetry`, `chordal_summary`), Mehrotra predictor-corrector loop, post-chordal `SIZE_GUARD` (`dim <= 256` dense PSD guard), and convergence/infeasibility termination checks. |

### 2.2 High-Level APIs, Parsers, Verification & Executables

| Module / Package | Lines | Responsibility |
| :--- | ---: | :--- |
| `builder.mbt` | 905 | Ergonomic `CscBuilder`, `ProblemBuilder` (quadratic/linear terms, box bounds, cone blocks), and `validate_problem` structural checker. |
| `diagnostics.mbt` | 775 | Independent unscaled KKT & dual-check numerical Farkas certificate verifier (`verify_solution` -> `CertificateReport`) enforcing both unit-margin and ray-relative scale checks. |
| `parametric.mbt` | 589 | `ParametricSolver` reusing CSC sparsity & symbolic factorization across batched `q`/`b` updates (`solve_batch`) for MPC and efficient frontiers. |
| `scenarios.mbt` | 889 | 5 turnkey application builders: Markowitz SOCP + `sweep_markowitz_frontier`, Max-Entropy `ExpCone`, $L_2$-Logistic Regression `ExpCone`, Goemans-Williamson Max-Cut SDP, Cobb-Douglas `GenPowerCone`, and Control-System Continuous-Time Lyapunov LMI SDP (`build_lyapunov_lmi_problem` / `solve_lyapunov_lmi`). |
| `mps_parser.mbt` | 935 | Zero-dependency Netlib MPS & Maros-Mészáros QPS parser (`ROWS`, `COLUMNS`, `RHS`, `RANGES`, `BOUNDS`, `QUADOBJ`, `QMATRIX`, `OBJSENSE`, free/fixed/boxed/split variables). |
| `sdpa_parser.mbt` | 371 | Zero-dependency SDPLIB sparse `.dat-s` parser supporting mixed PSD blocks (`> 0`) and diagonal LP blocks (`< 0`), with dual slack block extraction. |
| `json_io.mbt` | 601 | `Clarabel.rs` `SolverJSONReadWrite`-compatible JSON problem import (`parse_json_problem`) and unscaled export (`DefaultSolver::to_json_str`). |
| `cmd/main/main.mbt` | 224 | Native/JS/Wasm runnable showcase exercising all 5 turnkey scenarios + Markowitz frontier sweep + certified Farkas proofs. |
| `cmd/wasm_demo/` | 2,051 | Zero-dependency Int32 byte-buffer WebAssembly ABI (`clarabel_demo.wasm`, `441.3 KB` raw via `moonc v1.0.0-rc3`) powering the offline browser workbench and Node/TS ESM bridge (`docs/demo/wasm_bridge.js`, `clarabel.d.ts`). |
| `cmd/industrial_bench/` | 1,935 | Native benchmark driver for the 66-case synthetic scaling suite, 60-file third-party runner, and `GenPowerCone` ablation/holdout/blind runners. |

---

## 3. Key Architectural Decisions & Trade-Offs

### 3.1 Why 100% Pure MoonBit with Zero FFI?
- **Portable Single-Binary Distribution**: Every target (`wasm`, `wasm-gc`, `js`, `native`) executes the exact same linear algebra, AMD, QDLDL, chordal decomposition, and Jacobi eigensolver with zero external C/Fortran toolchains.
- **Concrete Portability Edge vs Upstream Rust**: Upstream `Clarabel.rs v0.11.1` requires external BLAS/LAPACK (`openblas-src` / `accelerate-src` / `intel-mkl-src`) for `--features sdp`. As verified in GitHub Actions workflow `.github/workflows/rust_wasm32_probe.yml` (run `51848260752`), `cargo build --target wasm32-unknown-unknown --features sdp` fails to compile without an external C/Fortran cross-toolchain, whereas `clarabel.mbt` ships all 7 cones + MPS/SDPA parsers + hardened componentwise verifier in a single **`441.3 KB` raw (`179.2 KB` gzip / `144.4 KB` Brotli)** Wasm binary compiled with `moonc v1.0.0-rc3`.
- **Honest Cost of Zero-FFI**: On large dense or high-treewidth SDPs (`dim >= 50` after chordal decomposition), our scalar pure-MoonBit Cyclic Jacobi eigensolver and dense Cholesky cannot match hardware-tuned SIMD BLAS/LAPACK (`faer` / OpenBLAS / Accelerate) — running `2.28×–3.85×` slower on dense SDPLIB instances (`control2`, `control3`, `qap5`, `mcp100`) and guarding undecomposable dense PSD blocks at `dim <= 256` (`SIZE_GUARD`, preventing `Int32` index overflow in $O(d^4)$ triangular Kronecker blocks).

### 3.2 Hot-Path Zero-Allocation & Cross-Platform Determinism
1. **`MutSlice` Views (`vec_math.mbt`)**: Cone blocks borrow contiguous slices of the flat `s`, `z`, `ds`, `dz` arrays without copying per iteration.
2. **Pre-Allocated Symbolic & Numeric Workspaces (`qdldl.mbt`, `kkt.mbt`)**: Symbolic AMD ordering, elimination tree `etree`, and `L` column pointers are computed once at setup; each IPM iteration updates only numeric values in-place.
3. **Cross-Target Floating-Point Hygiene**: In `qdldl.mbt`, back-substitution preserves exact IEEE-754 subtraction ordering (`d3c19b8`), avoiding V8/Native fused multiply-add divergence across Linux x86_64, macOS arm64, and Windows x86_64.
4. **Sparse Rank-(3,3) Nonsymmetric KKT Embedding (`kkt.mbt`, `cones.mbt`)**: Rather than inserting a dense $d \times d$ block into the KKT matrix for an arbitrary-dimensional `GenPowerConeT(alpha, dim2)`, we embed its Dahl-Andersen primal-dual scaling $H_{\text{PD}} = \mu D + B_+ B_+^T - B_- B_-^T$ as a sparse diagonal plus 6 auxiliary variables, adding only **$O(d)$ nonzeros** to the KKT matrix and keeping local cone operations $O(d)$ (global sparse QDLDL factorization complexity still depends on $A, P$ sparsity and elimination fill-in).
5. **Independent Unscaled Verification (`diagnostics.mbt`)**: `verify_solution` never trusts scaled internal solver residuals. It recomputes primal/dual/gap/cone residuals directly on the original unscaled `(P, q, A, b, cones)`, adds per-row/per-column componentwise backward error (`eta_p`, `eta_d`, `is_strict_certified`), and applies multi-coordinate data-scale-hardened Farkas checks (`CERT_DEFINITION.md`).
