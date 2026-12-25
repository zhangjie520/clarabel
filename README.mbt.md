# clarabel.mbt — Pure-MoonBit Conic Interior-Point Solver

[![CI](https://github.com/zhangjie520/clarabel/actions/workflows/ci.yml/badge.svg)](https://github.com/zhangjie520/clarabel/actions/workflows/ci.yml)
[![mooncakes.io](https://img.shields.io/badge/mooncakes.io-zhangjie520%2Fclarabel-38bdf8.svg)](https://mooncakes.io/docs/zhangjie520/clarabel)
[![License: Apache-2.0](https://img.shields.io/badge/License-Apache--2.0-blue.svg)](./LICENSE)
[![CI Matrix: 3 OS x 4 Targets](https://img.shields.io/badge/Matrix-Linux%20%7C%20macOS%20%7C%20Windows%20%C3%97%204%20Targets-success.svg)](#verification--benchmarks)
[![Coverage: 92.0% (Core 93.7%)](https://img.shields.io/badge/Coverage-92.0%25%20(Core%2093.7%25)-brightgreen.svg)](#verification--benchmarks)

[中文文档 (Chinese README)](./README_zh.md) · [**Live Pure-Wasm Browser Demo**](https://zhangjie520.github.io/clarabel/demo/) · [**64-Problem Industrial Suite (up to n=2,000)**](./INDUSTRIAL_BENCHMARKS.md) · [**Benchmarks vs Clarabel.rs 0.11.1**](./BENCHMARKS.md) · [**Known Limitations**](./LIMITATIONS.md) · [**Mooncakes Release Checklist**](./RELEASE_CHECKLIST.md)

**`clarabel.mbt`** (`zhangjie520/clarabel`) is a **100% pure-MoonBit, zero-FFI** port of [**Clarabel.rs**](https://github.com/oxfordcontrol/Clarabel.rs) (`v0.11.1`, Oxford Control Group, Apache-2.0) — a fast interior-point solver for convex conic optimization problems in standard form:

$$
\begin{aligned}
\min_{x,\, s} \quad & \frac{1}{2} x^T P x + q^T x \\
\text{s.t.} \quad & A x + s = b, \quad s \in \mathcal{K}
\end{aligned}
$$

where $P \in \mathbb{S}_+^n$ (stored upper-triangular CSC), $A \in \mathbb{R}^{m \times n}$, and $\mathcal{K} = \mathcal{K}_1 \times \cdots \times \mathcal{K}_k$ is a Cartesian product of convex cones.

It compiles cleanly with **zero warnings** to **`wasm`**, **`wasm-gc`**, **`js`**, and **`native`** — without any C, BLAS, LAPACK, or external FFI dependencies.

---

## Supported Cones (All 7 Upstream Cones)

| Cone Type | MoonBit Constructor | Mathematical Definition | Applications |
| :--- | :--- | :--- | :--- |
| **Zero Cone** | `ZeroConeT(dim)` | $\{s \in \mathbb{R}^d : s = 0\}$ | Linear equality constraints |
| **Nonnegative Orthant** | `NonnegativeConeT(dim)` | $\{s \in \mathbb{R}^d : s \ge 0\}$ | LP, QP bounds, $L_1$ penalties |
| **Second-Order Cone** | `SecondOrderConeT(dim)` | $\{(t, x) \in \mathbb{R} \times \mathbb{R}^{d-1} : \|x\|_2 \le t\}$ | Markowitz portfolios, SOCP, robust QCQP |
| **Exponential Cone** | `ExponentialConeT` | $\operatorname{cl}\{(x,y,z) : y e^{x/y} \le z,\, y > 0\}$ | Max-entropy, logistic regression, geometric programming |
| **3D Power Cone** | `PowerConeT(alpha)` | $\{(x,y,z) : x^\alpha y^{1-\alpha} \ge \|z\|,\, x,y \ge 0\}$ | $p$-norm regression, fractional objectives |
| **Generalized Power Cone** | `GenPowerConeT(alpha, dim2)` | $\{(\mathbf{u}, \mathbf{w}) : \prod u_i^{\alpha_i} \ge \|\mathbf{w}\|_2,\, \mathbf{u} \ge 0\}$ | Multi-asset utility, conic geometric programs |
| **Semidefinite (PSD)** | `PSDTriangleConeT(dim)` | $\{s \in \mathbb{R}^{d(d+1)/2} : \operatorname{mat}(s) \succeq 0\}$ | Max-Cut SDP relaxations, eigenvalue bounds, LMIs |

---

## Architecture & Feature Modules

1. **Sparse Linear Algebra (`csc.mbt`, `amd.mbt`, `qdldl.mbt`)**:
   - Compressed Sparse Column (CSC) matrix arithmetic (`to_triu`, `dropzeros`, `symv`, `quad_form`, `gemv`, `gemv_t`, `vcat`, `hcat`, `select_rows`)
   - Pure-MoonBit **AMD** (Approximate Minimum Degree) fill-reducing ordering
   - Pure-MoonBit **Zero-Traversal CSR QDLDL** symbolic elimination tree & numeric $LDL^T$ factorization with cached identity-factor fast path, static/dynamic regularization, and fused iterative refinement
2. **Sparse SDP Chordal Decomposition & Dense Cone Kernels (`chordal.mbt`, `dense.mbt`, `cones.mbt`, `kkt.mbt`)**:
   - Pure-MoonBit **Sparse SDP Chordal Decomposition** (`chordal.mbt`): aggregate sparsity detection, AMD/QDLDL chordal completion, Pothen-Sun supernode trees, all 3 clique merge strategies (`"clique_graph"`, `"parent_child"`, `"none"`), compact & standard reformulations, and Vandenberghe-Andersen positive semidefinite dual completion (**`176.7×` speedup** on `30×30` sparse SDP, solving **`100×100` SDPs in `4.14 ms` Native = `1.005×` of Rust & `8.67 ms` Wasm!**)
   - Pure-MoonBit $n \times n$ **Cholesky**, **Cyclic Jacobi Symmetric Eigensolver**, and **One-Sided Jacobi SVD** (enabling Nesterov-Todd SDP scaling without external LAPACK)
   - Sparse arrow-head KKT expansion maps (`SOC` for dim $> 5$ and `GenPow`)
   - Nonsymmetric cone scaling with Wright-$\omega$, Newton-Raphson centrality search, third-order Mehrotra corrections, and automatic dual-strategy fallback
3. **Ergonomic Modeling & Validation (`builder.mbt`)**:
   - `CscBuilder` triplet-to-CSC assembler with duplicate summation, upper-triangle filtering/strict checking (`push_triu`, `push_sym`, `build_triu`), finite/bounds validation, and `CscMatrix::try_from_triplets`
   - `ProblemBuilder` high-level incremental problem builder keeping `(P, q, A, b, cones)` synchronized by construction
   - `validate_problem` pre-solve structural auditor returning `ProblemValidationReport` with non-fatal modeling warnings
4. **Independent Certificate & Cone Auditing (`diagnostics.mbt`)**:
   - `verify_solution` independently verifies primal residual $\|Ax + s - b\|_\infty$, dual residual $\|Px + q + A^T z\|_\infty$, duality gap, complementarity $|s^T z|$, strict primal/dual membership across all 7 cones ($s \in \mathcal{K}, z \in \mathcal{K}^*$), and Farkas infeasibility certificates (`PrimalInfeasible` / `DualInfeasible`)
   - Standalone `cone_primal_violation` and `cone_dual_violation` helpers for every cone type
5. **Parametric Batch Solving & Iteration Telemetry (`parametric.mbt`)**:
   - `ParametricSolver` reuses symbolic AMD/QDLDL factorization and KKT sparsity across batches of `(P, q, A, b)` updates (`ParametricUpdate::for_q`, `for_b`, `for_q_partial`, `for_b_partial`, `for_p_vec`) for MPC and efficient frontier sweeps
   - `TelemetryCollector` & `DefaultSolver::solve_with_telemetry` record structured per-iteration traces (`mu`, `sigma`, `step_length`, residuals, gaps, elapsed time), support CSV export (`to_csv`), and compose custom early-stop predicates
6. **Industry-Standard Problem Parsers & JSON I/O (`mps_parser.mbt`, `sdpa_parser.mbt`, `json_io.mbt`)**:
   - Zero-dependency pure-MoonBit **MPS / QPS parser** (`parse_mps`) supporting Netlib / Maros-Meszaros LP & QP files (`NAME`, `OBJSENSE`, `OBJNAME`, `ROWS`, `COLUMNS`, `RHS`, `RANGES`, `BOUNDS`, `QUADOBJ`, `QMATRIX`, `ENDATA`)
   - Zero-dependency pure-MoonBit **SDPA sparse `.dat-s` parser** (`parse_sdpa`) supporting SDPLIB multi-block PSD + diagonal LP benchmarks with primal slack & dual matrix block extraction (`extract_slack_blocks`, `extract_dual_blocks`)
   - **Clarabel.rs JSON I/O** (`from_json_str` / `to_json_str`) verified on official `hs35.json` and full 7-cone double round-trips
7. **Preprocessing & HSDE Lifecycle (`equilibration.mbt`, `presolver.mbt`, `solver.mbt`)**:
   - Cone-preserving **Ruíz $L_\infty$ equilibration**, unbounded-constraint **Presolver**, and full Homogeneous Self-Dual Embedding (HSDE) with Farkas infeasibility certificates

---

## Installation (Mooncakes.io)

Add `zhangjie520/clarabel` from [mooncakes.io](https://mooncakes.io/docs/zhangjie520/clarabel) (`moonc >= 1.0.0-rc1`):

```bash
moon add zhangjie520/clarabel
```

Then import it in your package's `moon.pkg`:

```moonbit nocheck
///|
import {
  "zhangjie520/clarabel",
}
```

---

## Quick Start & Builder API

### 1. Run Verification, Real-World Showcase, JS/Wasm Example & 64-Problem Industrial Suite

```bash
# Strict 0-warning check and all 125 tests across wasm, wasm-gc, js, native (--release)
moon check --deny-warn --target all
moon test --target all --release

# Run the real-world conic optimization scenarios with live certificate auditing
moon run cmd/main

# Run the zero-dependency Node.js / ESM WebAssembly example (QP, QPS, >1,200 Hz Drone MPC, 100x100 Chordal SDP)
node examples/js-esm/solve_qp_and_sdp.mjs

# Run the 64-problem industrial sparse benchmark & KKT audit suite (up to n=2,000 / m=6,048)
moon run --target native --release cmd/industrial_bench

# Run all 22 release performance benchmarks
moon bench --target native --release
```

### 2. Ergonomic `ProblemBuilder` + `CscBuilder` + `verify_solution`

```moonbit nocheck
///|
fn solve_with_builder() -> Unit raise {
  // Build QP without manually indexing colptr/rowval:
  // min  0.5 * (4 x0^2 + 2 x0 x1 + 2 x1^2) + x0 + x1
  // s.t. x0 + x1 == 1,  0 <= x0 <= 0.7,  0 <= x1 <= 0.7
  let pb = @clarabel.ProblemBuilder::new(2)
  pb.add_quad_term(0, 0, 4.0)
  pb.add_quad_term(1, 0, 1.0) // automatically folded into upper triangle
  pb.add_quad_term(1, 1, 2.0)
  pb.set_q([1.0, 1.0][:])
  pb.add_eq_constraint([(0, 1.0), (1, 1.0)][:], 1.0)
  pb.add_box_bounds(0, Some(0.0), Some(0.7))
  pb.add_box_bounds(1, Some(0.0), Some(0.7))

  let (p, q, a, b, cones) = pb.build()
  let solver = @clarabel.DefaultSolver::new(
    p,
    q[:],
    a,
    b[:],
    cones[:],
    @clarabel.DefaultSettings::default(),
  )
  solver.solve()

  // Independently audit KKT residuals and cone membership
  let cert = @clarabel.verify_solution(
    p,
    q[:],
    a,
    b[:],
    cones[:],
    solver.solution,
  )
  // cert.is_certified == true, solver.solution.x ~= [0.3, 0.7], obj_val ~= 1.88
  println(cert.summary())
}
```

### 3. Direct Sparse Assembly via `CscBuilder`

```moonbit nocheck
///|
fn build_sparse_triu() -> @clarabel.CscMatrix raise {
  let b = @clarabel.CscBuilder::square(3)
  b.push_sym(2, 0, 1.5) // folds (2, 0) -> (0, 2)
  b.push_triu(0, 0, 4.0)
  b.push_diag(1, 1, [2.0, 3.0][:])
  b.build_triu(strict=true, drop_zeros=true)
}
```

---

## 4 Real-World Conic Optimization Scenarios (`scenarios.mbt`)

All four production scenarios are implemented in [`scenarios.mbt`](./scenarios.mbt), verified end-to-end in [`scenarios_test.mbt`](./scenarios_test.mbt) & [`genpowcone_oracle_test.mbt`](./genpowcone_oracle_test.mbt), and runnable via `moon run cmd/main`:

### Scenario 1: Quantitative Finance — Markowitz Mean-Variance Portfolio Optimization (`SOCP`)

Maximizes expected return penalized by volatility under budget, long-only concentration caps, and an explicit second-order cone risk ceiling $\|G w\|_2 \le t \le \sigma_{\max}$:

```moonbit nocheck
///|
let port = @clarabel.solve_markowitz_portfolio(
  [0.11, 0.13, 0.06, 0.035, 0.075][:],
  risk_factor[:],
  risk_aversion=0.25,
  max_volatility=Some(0.12),
  max_weight=0.45,
)
// port.certificate.is_certified == true, port.volatility <= 0.12, port.sharpe_ratio ~= 0.838

// Sweep an entire efficient frontier via zero-reallocation parametric hot updates:

///|
let frontier = @clarabel.sweep_markowitz_frontier(
  [0.11, 0.13, 0.06, 0.035, 0.075][:],
  risk_factor[:],
  [0.05, 0.15, 0.3, 0.5, 0.8, 1.2, 2.0, 4.0][:],
  max_weight=0.5,
  collect_telemetry=true,
)
```

### Scenario 2: Information Theory & ML — Maximum-Entropy Distribution & Logistic Regression (`ExponentialCone`)

Solves Shannon entropy maximization $-\sum p_i \ln p_i$ under linear moment constraints AND $L_2$-regularized binary logistic regression via exact `ExponentialConeT` epigraphs:

```moonbit nocheck
///|
// 2A. Maximum-Entropy probability distribution with mean constraint E[X] = 4.0
let maxent = @clarabel.solve_max_entropy_distribution(
  5,
  [[1.0, 2.0, 3.0, 4.0, 5.0]][:],
  [4.0][:],
)
// maxent.entropy ~= 1.34402268, maxent.certificate.is_certified == true

// 2B. L2-regularized binary logistic regression

///|
let logreg = @clarabel.solve_logistic_regression(
  features[:],
  labels[:],
  l2_reg=0.05,
)
// logreg.train_accuracy == 1.0, logreg.certificate.is_certified == true
```

### Scenario 3: Graph Theory — Goemans-Williamson Max-Cut SDP Relaxation (`PSDTriangleCone`)

Solves the semidefinite relaxation $\max_{X \succeq 0} \frac{1}{2}\sum w_{uv}(1 - X_{uv})$ s.t. $\operatorname{diag}(X) = \mathbf{1}$ using pure-MoonBit Jacobi eigensolvers and runs deterministic hyperplane rounding to extract an integer vertex bipartition:

```moonbit nocheck
///|
let c5_edges = [(0, 1, 1.0), (1, 2, 1.0), (2, 3, 1.0), (3, 4, 1.0), (4, 0, 1.0)]

///|
let maxcut = @clarabel.solve_max_cut_sdp(5, c5_edges[:])
// maxcut.sdp_upper_bound ~= 4.52254249 (= 5*(5+sqrt(5))/8), maxcut.rounded_cut_value == 4.0
// maxcut.certificate.is_certified == true
```

### Scenario 4: Economics — Cobb-Douglas Resource Allocation (`GenPowerCone`)

Maximizes multi-factor Cobb-Douglas utility $\prod_i x_i^{\alpha_i}$ under a linear budget constraint $\sum_i p_i x_i \le B$ using the high-dimensional `GenPowerConeT(alpha, 1)`:

```moonbit nocheck
///|
let alloc = @clarabel.solve_cobb_douglas_allocation(
  [0.4, 0.35, 0.25][:],
  [2.0, 1.5, 1.0][:],
  10.0,
)
// Exact optimality: x_i* = alpha_i * B / p_i = [2.0, 2.3333, 2.5], certificate.is_certified == true
```

### Parametric Batch Solving & Telemetry Hooks (`parametric.mbt`)

```moonbit nocheck
///|
// High-frequency MPC / parameter sweep reusing symbolic KKT factorization
let param_solver = @clarabel.ParametricSolver::new(p, q[:], a, b[:], cones[:])
let report = param_solver.solve_batch(updates[:], collect_telemetry=true)

// Record per-iteration telemetry on any DefaultSolver & export CSV
let collector = @clarabel.TelemetryCollector::new(
  stop_predicate=Some(fn(info) { info.iterations >= 20 }),
)
collector.attach(solver)
solver.solve()
let csv = collector.to_csv()
```

### Industry-Standard MPS/QPS & SDPA `.dat-s` Parsers (`mps_parser.mbt`, `sdpa_parser.mbt`)

```moonbit nocheck
///|
// Parse & solve any Netlib/Maros-Meszaros MPS or QPS file directly in pure MoonBit
let mp = @clarabel.parse_mps(qps_text)
let solver = mp.to_solver()
solver.solve()
let true_obj = mp.true_objective(solver.solution.obj_val)

// Parse & solve any SDPLIB sparse `.dat-s` SDP (PSD + diagonal LP blocks)

///|
let sp = @clarabel.parse_sdpa(sdpa_text)
let sdp_solver = sp.to_solver()
sdp_solver.solve()
let slack_blocks = sp.extract_slack_blocks(sdp_solver.solution)
```

---

## Verification & Benchmarks

Verified across **3 OS (`ubuntu-latest`, `macos-latest`, `windows-latest`) × 4 backends (`wasm`, `wasm-gc`, `js`, `native`) = 12/12 CI green**:
- [**`INDUSTRIAL_BENCHMARKS.md`**](./INDUSTRIAL_BENCHMARKS.md): **64 / 64** industrial sparse problems up to **`n = 2,000 / m = 6,048`** — **100% status parity** vs Rust `Clarabel.rs v0.11.1`, **64 / 64 strict KKT/Farkas certification (`tol = 1e-6`)**, **`61 / 64` (95.3%) exact iteration match**, **`max |Δobj| = 2.99e-09`**, and **`1.37×` overall Native/Rust geometric mean** (`1.19×` on LP, `1.29×` on QP, `1.22×` on MPC, `0.85×–0.98×` on 4×4–6×6 SDP).
- [**`BENCHMARKS.md`**](./BENCHMARKS.md): **22-problem** multi-backend (`native`, `wasm`, `js`) benchmark suite (including **Sparse SDP Chordal Decomposition** delivering **`176.7×` speedup** on `30×30` and **`1.005×` dead-tie with Rust on `100×100` PSD**) & four-pass hot-kernel speedup ledger.
- [**`LIMITATIONS.md`**](./LIMITATIONS.md): Candid quantitative documentation of known numerical & architectural boundaries (sparse chordal vs monolithic dense $O(n^4)$ SDP wall, single-threaded QDLDL ceiling, $\kappa > 10^{12}$ f64 limits, `GenPowerCone` dual-only scaling, and cross-platform 1-ULP transcendental drift).

- **`moon check --deny-warn --target all`**: **`0` warnings, `0` errors** across `wasm`, `wasm-gc`, `js`, and `native` (verified on `moonc v1.0.0-rc2` & `v1.0.0-rc3`).
- **`moon test --target all --release`**: **`125 / 125` passed (`0` failed)** across all 4 targets, achieving **`92.0%` overall line coverage** (`93.7%` across the core solver package):
  - **5** white-box dense/sparse/QDLDL/AMD/Wright-$\omega$ kernel invariant tests (`clarabel_wbtest.mbt`)
  - **43** full port of official `Clarabel.rs` integration suites (`clarabel_test.mbt`)
  - **27** Rust binary oracle cross-verification Golden tests (`oracle_golden_test.mbt`)
  - **4** Sparse SDP Chordal Decomposition parity & certification suites up to `100×100` PSD (`chordal_test.mbt`: `"none"` / `"parent_child"` / `"clique_graph"`, compact & standard, dual PSD completion, disconnected graphs, mixed cones)
  - **2** `GenPowerCone` high-dimensional (`dim2 = 1..4`) Rust oracle parity, Cobb-Douglas allocation & validation suites (`genpowcone_oracle_test.mbt`)
  - **4** large-scale industrial oracle regression suites spanning all 6 families (`industrial_oracle_test.mbt`)
  - **5** `CscBuilder`, `ProblemBuilder`, and `validate_problem` unit tests (`builder_test.mbt`)
  - **3** independent primal-dual certificate, all-7-cone membership, and Farkas infeasibility verifier tests (`diagnostics_test.mbt`)
  - **4** real-world scenario end-to-end tests (`scenarios_test.mbt`)
  - **4** parametric batch/streaming solver, efficient frontier sweep, MPC tracking, and telemetry callback tests (`parametric_test.mbt`)
  - **6** MPS/QPS & SDPA `.dat-s` parser end-to-end & diagnostic tests (`mps_sdpa_test.mbt`)
  - **16** hard numerical boundary, simultaneous 7-cone, rank-deficient equality, Farkas & coverage hardening tests (`stress_test.mbt` + `coverage_hardening_test.mbt`)
  - **2** executable package verification tests (`cmd/wasm_demo/wasm_demo_test.mbt`, `cmd/industrial_bench/industrial_bench_wbtest.mbt`) + automated Node.js E2E test (`docs/demo/verify_wasm_demo.mjs`)
- **Flagship Pure-Wasm Interactive Browser Workbench v3 ([`docs/demo/`](./docs/demo/) · [Live Demo](https://zhangjie520.github.io/clarabel/demo/))**: Zero-dependency **`466.3 KB`** pure-MoonBit WebAssembly binary (with TypeScript definitions in [`docs/demo/clarabel.d.ts`](./docs/demo/clarabel.d.ts) and runnable Node.js ESM demo in [`examples/js-esm/`](./examples/js-esm/)) featuring:
  1. **60fps Mouse-Draggable 2D Quadrotor MPC Control**: Solves an 89-variable, 243-constraint receding-horizon QP with thrust/velocity box bounds and a dynamic separating obstacle hyperplane on every animation frame (**`0.83 ms / frame = >1,200 Hz`** inside pure Wasm via persistent `ParametricSolver`!);
  2. **Live Sparse SDP Chordal Decomposition Lab**: Interactive `20×20` to **`100×100` PSD** solver (`5,050 → 588` svec compression, **`~12 ms`** live in Wasm, **`56×`** live browser speedup vs dense on `30×30`);
  3. **Real-Time Markowitz Efficient Frontier SOCP**, **Max-Cut SDP**, **Max-Entropy ExpCone**, **Custom Studio (JSON · MPS/QPS · SDPA `.dat-s`)**, and a **1-Click Live 12-Case Wasm Benchmark Suite** with $\log_{10}$ convergence curves and independent KKT audits (`bash scripts/build_wasm_demo.sh`).

### Release Benchmarks (`moon bench --release` vs upstream `Clarabel.rs v0.11.1`)

Selected highlights from [`BENCHMARKS.md`](./BENCHMARKS.md) & [`INDUSTRIAL_BENCHMARKS.md`](./INDUSTRIAL_BENCHMARKS.md):

| Benchmark Case | `Clarabel.rs v0.11.1` (Rust) | `clarabel.mbt v0.5.0` Native | Native / Rust | `clarabel.mbt v0.5.0` Wasm |
| :--- | ---: | ---: | :---: | ---: |
| `bench_qp_3x3_full_solve` *(full setup+solve)* | `25.68 µs` | **`24.09 µs`** | **0.94×** *(faster!)* | `71.05 µs` |
| `bench_sdp_maxcut_4x4` *(PSD 4×4)* | `74.25 µs` | **`66.78 µs`** | **0.90×** *(faster!)* | `142.18 µs` |
| **`bench_sdp_chordal_chain_n30`** *(30×30, **176.7× vs dense!**)* | `1.17 ms` | **`1.20 ms`** | **1.02×** | **`2.50 ms`** |
| **`bench_sdp_chordal_ladder_n60`** *(60×60 power-grid SDP)* | `1.87 ms` | **`1.98 ms`** | **1.06×** | **`4.21 ms`** |
| **`bench_sdp_chordal_chain_n100`** *(100×100 PSD, 5,050 svec)* | `4.12 ms` | **`4.14 ms`** | **1.005×** | **`8.67 ms`** |
| `bench_sparse_lp_n200` *(LP, 603 cons)* | `1.05 ms` | **`1.08 ms`** | **1.03×** | `2.58 ms` |
| `lp_chain_n2000` *(LP, 2,000 vars / 6,048 cons)* | `11.62 ms` | **`13.02 ms`** | **1.12×** | — |
| `bench_tridiag_qp_n300` *(QP, 605 cons)* | `927.73 µs` | **`1.05 ms`** | **1.13×** | `2.51 ms` |
| `qp_tridiag_n1500` *(QP, 1,500 vars / 3,015 cons)* | `4.67 ms` | **`5.45 ms`** | **1.17×** | — |
| `qp_laplacian2d_40x40` *(2D PDE, 1,600 vars)* | `7.08 ms` | **`9.25 ms`** | **1.31×** | — |
| `bench_mpc_parametric_12step` *(10× LQR-MPC)* | `837.77 µs` | **`1.08 ms`** | **1.29×** | **`2.46 ms`** *(>4,060 Hz)* |
| `bench_parametric_frontier_10pt` *(10× SOCP)* | `354.32 µs` | **`470.92 µs`** | **1.33×** | `1.43 ms` |
| `bench_genpowercone_pnorm_8` *(8×4D GenPow)* | `138.61 µs` | **`266.92 µs`** | **1.93×** | `681.77 µs` |

See [`INDUSTRIAL_BENCHMARKS.md`](./INDUSTRIAL_BENCHMARKS.md) for all **64 industrial problems** (`1.37×` overall Native/Rust geomean) and [`BENCHMARKS.md`](./BENCHMARKS.md) for all 22 multi-backend benchmarks (**up to 1.63× Wasm / 1.39× Native speedup** vs `v0.1.0` + **`176.7×` Chordal SDP speedup**).

---

## Upstream Attribution & License

- **License**: [Apache-2.0](./LICENSE)
- **Upstream Source**: Pure-MoonBit port of [`oxfordcontrol/Clarabel.rs`](https://github.com/oxfordcontrol/Clarabel.rs) (`v0.11.1`), originally developed by Paul Goulart and the Oxford Control Group under the Apache-2.0 License. See [`NOTICE`](./NOTICE).
