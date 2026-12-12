# clarabel.mbt — Pure-MoonBit Conic Interior-Point Solver

[![License: Apache-2.0](https://img.shields.io/badge/License-Apache--2.0-blue.svg)](./LICENSE)
[![Targets: wasm | wasm-gc | js | native](https://img.shields.io/badge/Targets-wasm%20%7C%20wasm--gc%20%7C%20js%20%7C%20native-success.svg)](#verification--benchmarks)

[中文文档 (Chinese README)](./README_zh.md)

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
   - Pure-MoonBit **QDLDL** symbolic elimination tree & numeric $LDL^T$ factorization with static/dynamic regularization and iterative refinement
2. **Dense Symmetric & Asymmetric Cone Kernels (`dense.mbt`, `cones.mbt`, `kkt.mbt`)**:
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
6. **Preprocessing, HSDE Lifecycle & JSON I/O (`equilibration.mbt`, `presolver.mbt`, `solver.mbt`, `json_io.mbt`)**:
   - Cone-preserving **Ruíz $L_\infty$ equilibration** and unbounded-constraint **Presolver**
   - **Clarabel.rs JSON I/O** (`from_json_str` / `to_json_str`) verified on official `hs35.json` and full 7-cone double round-trips

---

## Quick Start & Builder API

### 1. Run Verification & Real-World CLI Showcase

```bash
# Strict 0-warning check and all 95 tests across wasm, wasm-gc, js, native (--release)
moon check --deny-warn --target all
moon test --target all --release

# Run the 3 real-world conic optimization scenarios with live certificate auditing
moon run cmd/main

# Run release performance benchmarks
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

## 3 Real-World Conic Optimization Scenarios (`scenarios.mbt`)

All three production scenarios are implemented in [`scenarios.mbt`](./scenarios.mbt), verified end-to-end in [`scenarios_test.mbt`](./scenarios_test.mbt), and runnable via `moon run cmd/main`:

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

---

## Verification & Benchmarks

Verified on Apple Silicon macOS with MoonBit toolchain `moon 0.1.20261207`:

- **`moon check --deny-warn --target all`**: **`0` warnings, `0` errors** across `wasm`, `wasm-gc`, `js`, and `native`.
- **`moon test --target all --release`**: **`95 / 95` passed (`0` failed)** across all 4 targets:
  - **4** white-box dense/sparse/QDLDL/AMD/Wright-$\omega$ kernel invariant tests (`clarabel_wbtest.mbt`)
  - **43** full port of official `Clarabel.rs` integration suites (`clarabel_test.mbt`: all 7 cones, equilibration, presolve, data updating, `hs35.json`, callbacks, API checks)
  - **25** Rust binary oracle cross-verification Golden tests (`oracle_golden_test.mbt`, verified against `clarabel==0.11.1`)
  - **5** `CscBuilder`, `ProblemBuilder`, and `validate_problem` unit tests (`builder_test.mbt`)
  - **3** independent primal-dual certificate, all-7-cone membership, and Farkas infeasibility verifier tests (`diagnostics_test.mbt`)
  - **4** real-world scenario end-to-end tests (`scenarios_test.mbt`: Portfolio SOCP, Max-Entropy, Logistic Regression, Max-Cut SDP)
  - **3** parametric batch solver, efficient frontier sweep, MPC tracking, and telemetry callback tests (`parametric_test.mbt`)
  - **8** numerical stress & regression tests (`stress_test.mbt`: $\kappa = 10^8$ diagonal & Hilbert QP, $n = 400$ sparse LP, $n = 120$ multi-SOCP, zero-dim/degenerate boundary cones, multi-cone Farkas certificates, extreme nonsymmetric exponents, 8×8 SDP, and 7-cone JSON double round-trips)
- **Code Coverage (`moon coverage analyze`)**: **`3899 / 4502` (`86.6%` overall, `87.5%` library)** — including `cones.mbt` (`95.5%`), `kkt.mbt` (`96.1%`), `variables_residuals.mbt` (`94.3%`), `parametric.mbt` (`90.9%`), `json_io.mbt` (`90.1%`), and `diagnostics.mbt` (`87.5%`).

### Release Benchmarks (`moon bench --release` vs upstream `Clarabel.rs v0.11.1`)

| Benchmark Case | Upstream `Clarabel.rs v0.11.1` (Rust) | `clarabel.mbt` Native (`--release`) | `clarabel.mbt` Wasm (`--release`) |
| :--- | ---: | ---: | ---: |
| `qp_3x3` (`bench_qp_3x3_full_solve`) | 14.45 us (warm re-solve) | **45.29 us ± 3.13 us** (full setup+solve) | 132.37 us ± 11.06 us (full setup+solve) |
| `socp_portfolio_10d` | 35.81 us | **93.11 us ± 5.34 us** | 248.62 us ± 21.69 us |
| `expcone_max_entropy_5` | 41.10 us | **120.09 us ± 5.72 us** | 311.21 us ± 5.79 us |
| `sdp_maxcut_4x4` | 70.68 us | **112.66 us ± 7.66 us** | 292.57 us ± 29.53 us |
| `box_qp_n200` (n=200, m=400) | 496.36 us | **1.78 ms ± 113.38 us** | 4.75 ms ± 1.03 ms |

---

## Upstream Attribution & License

- **License**: [Apache-2.0](./LICENSE)
- **Upstream Source**: Pure-MoonBit port of [`oxfordcontrol/Clarabel.rs`](https://github.com/oxfordcontrol/Clarabel.rs) (`v0.11.1`), originally developed by Paul Goulart and the Oxford Control Group under the Apache-2.0 License. See [`NOTICE`](./NOTICE).
