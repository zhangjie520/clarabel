# clarabel.mbt — Pure-MoonBit Conic Interior-Point Solver

[![CI](https://github.com/zhangjie520/clarabel/actions/workflows/ci.yml/badge.svg)](https://github.com/zhangjie520/clarabel/actions/workflows/ci.yml)
[![mooncakes.io](https://img.shields.io/badge/mooncakes.io-zhangjie520%2Fclarabel-38bdf8.svg)](https://mooncakes.io/docs/zhangjie520/clarabel)
[![License: Apache-2.0](https://img.shields.io/badge/License-Apache--2.0-blue.svg)](./LICENSE)
[![CI Matrix: 3 OS x 4 Targets](https://img.shields.io/badge/Matrix-Linux%20%7C%20macOS%20%7C%20Windows%20%C3%97%204%20Targets-success.svg)](#verification--benchmarks)
[![Coverage: 92.2% (Core 93.5%)](https://img.shields.io/badge/Coverage-92.2%25%20(Core%2093.5%25)-brightgreen.svg)](#verification--benchmarks)

[中文文档 (Chinese README)](./README_zh.md) · [**Live Pure-Wasm Browser Workbench**](https://zhangjie520.github.io/clarabel/demo/) · [**48 Real-World Standard Files (External Verifier)**](./THIRD_PARTY_BENCHMARKS.md) · [**3,000-Case Differential & 10k Malformed Fuzz**](./FUZZ_VERIFICATION.md) · [**Certificate Spec**](./CERT_DEFINITION.md) · [**66-Problem Synthetic Scale Suite**](./INDUSTRIAL_BENCHMARKS.md) · [**Multi-Backend Benchmarks**](./BENCHMARKS.md) · [**Known Limitations**](./LIMITATIONS.md) · [**Release Checklist**](./RELEASE_CHECKLIST.md)

**`clarabel.mbt`** (`zhangjie520/clarabel` **`v0.7.0`**) is a **100% pure-MoonBit, zero-FFI** convex conic interior-point solver ported from [**Clarabel.rs**](https://github.com/oxfordcontrol/Clarabel.rs) (`v0.11.1`, Oxford Control Group, Apache-2.0), solving problems in standard form:

$$
\begin{aligned}
\min_{x,\, s} \quad & \frac{1}{2} x^T P x + q^T x \\
\text{s.t.} \quad & A x + s = b, \quad s \in \mathcal{K}
\end{aligned}
$$

where $P \in \mathbb{S}_+^n$ (stored upper-triangular CSC), $A \in \mathbb{R}^{m \times n}$, and $\mathcal{K} = \mathcal{K}_1 \times \cdots \times \mathcal{K}_k$ is a Cartesian product of convex cones.

### Why Pure MoonBit (`clarabel.mbt`)? Three Verifiable Capabilities

1. **Zero-FFI Pure-Wasm 7-Cone + Chordal SDP Engine (`484.6 KB` raw · `215.4 KB` gzip · `167.9 KB` Brotli)**: Upstream `oxfordcontrol/Clarabel.rs/Cargo.toml` defines `sdp = ["blas", "lapack", "indexmap"]`, so compiling Rust SDP to WebAssembly requires cross-compiling an external C/Fortran BLAS/LAPACK toolchain (e.g., Emscripten/OpenBLAS) rather than zero-FFI `wasm32-unknown-unknown`. `clarabel.mbt` compiles all 7 cones, Jacobi eigensolvers/SVD, sparse SDP chordal decomposition, and `.mps`/`.qps`/`.dat-s` parsers into a single `484.6 KB` raw (`215.4 KB` gzip / `167.9 KB` Brotli) WebAssembly binary — plus zero-warning `wasm-gc`, `js`, and `native` builds — with zero external C/Fortran dependencies.
2. **Externally Audited 48-File Third-Party Suite + 3,000-Case Differential & 10,002-Case Malformed Fuzzing**:
   - **48 unmodified real-world files** (16 Netlib LP + 16 Maros-Mészáros QP + 16 SDPLIB 1.2) audited by a 100% standalone Python/NumPy/SciPy verifier ([`scripts/external_kkt_verifier.py`](./scripts/external_kkt_verifier.py), [`CERT_DEFINITION.md`](./CERT_DEFINITION.md)): **`42/48` external `PASS`** vs upstream Rust default **`40/48` `PASS`**, **`0` `FAIL`**, **`1.32×` Cold E2E / `1.30×` Warm geomean** (`n = 5` median/p95), with every non-`PASS` case transparently classified (`REDUCED` / `UNATT_INF`, including `hinf12` rejected in both solvers). On `control1`, our non-expansive chordal gate avoids near-dense hub-star expansion and recovers certified `17.7846270` (`Ext Cert = PASS`, matching upstream Rust when `chordal_decomposition_enable=false`, whereas Rust default `chordal=true` stops at `18.0658882` / `FAIL`).
   - **3,000 random all-7-cone differential fuzz cases** (`seed = 20261226`, 64-bit matrix checksums) vs Rust `Clarabel.rs v0.11.1` ([`FUZZ_VERIFICATION.md`](./FUZZ_VERIFICATION.md)): **`2,991/3,000` (`99.70%`) exact status parity**, **`2,996/3,000` (`99.87%`) equivalent status parity**, `|Δobj|` **p50 = `1.69e-15`**, **p99 = `5.89e-09`**, all 9 status deltas 100% attributed; plus **10,002 malformed `.mps`/`.qps`/`.dat-s`/JSON parser mutations** with **`0` panics** and **`0` silent false `Solved`** (catching and fixing a real `json_io.mbt` CSC abort bug!).
3. **Interactive Client-Side `.mps`/`.qps`/`.dat-s` Browser Solver & Live Fault-Injection MPC**: Drag-and-drop real standard optimization files directly into the [live browser workbench](https://zhangjie520.github.io/clarabel/demo/) (100% offline in Wasm), inspect raw residuals & published optima, or test live 2D drone MPC with honest separated `solve_ms` vs `frame_ms` (p50/p95) telemetry and real `PrimalInfeasible` Farkas fault injection.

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
   - Pure-MoonBit **Zero-Traversal CSR QDLDL** symbolic elimination tree & numeric $LDL^T$ factorization with **precomputed contiguous supernode tail SAXPY** (`l_tail_start`, cutting dense SDP latency by **21%–29%** in `v0.7.0`), cached identity-factor fast path, static/dynamic regularization, and fused iterative refinement
2. **Sparse SDP Chordal Decomposition & Dense Cone Kernels (`chordal.mbt`, `dense.mbt`, `cones.mbt`, `kkt.mbt`)**:
   - Pure-MoonBit **Sparse SDP Chordal Decomposition** (`chordal.mbt`): aggregate sparsity detection, AMD/QDLDL chordal completion, Pothen-Sun supernode trees, all 3 clique merge strategies (`"clique_graph"`, `"parent_child"`, `"none"`), compact & standard reformulations, Vandenberghe-Andersen positive semidefinite dual completion, and our **non-expansive chordal gate** (reduces `clarabel.mbt`'s own `30×30` sparse chain SDP from `211.99 ms` dense down to `1.20 ms` vs Rust `1.17 ms`; `100×100` sparse chain SDP in **`4.14 ms` Native = `1.005×` of Rust** and **`8.67 ms` Wasm**; certified `17.7846270` on real SDPLIB `control1`)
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

### 1. Run Verification, Real-World Third-Party Suite, Differential Fuzz, Standalone Consumer & Benchmarks

```bash
# Strict 0-warning check and all 130 tests across wasm, wasm-gc, js, native (--release)
moon check --deny-warn --target all
moon test --target all --release

# Run the real-world conic optimization scenarios with live certificate auditing
moon run cmd/main

# Run the zero-dependency Node.js / ESM WebAssembly example (QP, QPS, Drone MPC, 100x100 Chordal SDP)
node examples/js-esm/solve_qp_and_sdp.mjs

# Reproduce all 48 unmodified Netlib / Maros-Mészáros / SDPLIB files with external NumPy/SciPy verifier
python3 scripts/run_third_party_suite.py

# Reproduce 3,000 random all-7-cone differential fuzz cases + 10,002 malformed parser mutations (~20s)
python3 scripts/run_differential_fuzz.py

# Run the 66-problem synthetic stress & scale benchmark suite (up to n=2,000 / m=6,048)
moon run --target native --release cmd/industrial_bench

# Run all 22 release performance benchmarks & verify monotonic external-cert doc consistency
moon bench --target native --release
python3 scripts/check_docs_consistency.py
```

For a standalone downstream consumer template installing strictly from `mooncakes.io` (`moon add zhangjie520/clarabel`, zero local path dependencies), see [`examples/mooncakes-consumer/`](./examples/mooncakes-consumer/).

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

Verified across **3 OS (`ubuntu-latest`, `macos-latest`, `windows-latest`) × 4 backends (`wasm`, `wasm-gc`, `js`, `native`) = 12/12 CI green** plus automated cross-doc consistency & external-certificate monotonicity checks (`scripts/check_docs_consistency.py`):
- [**`THIRD_PARTY_BENCHMARKS.md`**](./THIRD_PARTY_BENCHMARKS.md): **48 pre-registered, unmodified third-party files** (16 Netlib LP + 16 Maros-Mészáros QP + 16 SDPLIB 1.2) — pinned SHA256 hashes, **externally verified by [`scripts/external_kkt_verifier.py`](./scripts/external_kkt_verifier.py)** (zero MoonBit / `clarabel` imports; see [`CERT_DEFINITION.md`](./CERT_DEFINITION.md)), cross-checked against published literature optima & independent SciPy HiGHS 1.13.1, **`42/48` external `PASS`** vs upstream Rust default **`40/48` `PASS`**, **`0` `FAIL`**, **`1.32×` Cold E2E / `1.30×` Warm geomean** (`n = 5` median/p95), and full transparent non-`PASS` postmortem (`hinf12` explicitly marked `UNATT_INF` in both solvers).
- [**`FUZZ_VERIFICATION.md`**](./FUZZ_VERIFICATION.md): **3,000 random all-7-cone differential fuzz cases** (`seed = 20261226`, 64-bit matrix checksum parity) vs Rust `Clarabel.rs v0.11.1` (**`2,991/3,000 = 99.70%`** exact status match, **`2,996/3,000 = 99.87%`** equiv match, `|Δobj|` p50 = `1.69e-15` / p99 = `5.89e-09`, all 9 status deltas 100% attributed) + **10,002 malformed `.mps`/`.qps`/`.dat-s`/JSON parser mutations** (`0` panics, `0` silent false `Solved`, catching & fixing a real `json_io.mbt` CSC abort bug).
- [**`INDUSTRIAL_BENCHMARKS.md`**](./INDUSTRIAL_BENCHMARKS.md): **66 synthetic stress & scale problems** up to **`n = 2,000 / m = 6,048`** — **100% status parity** vs Rust `Clarabel.rs v0.11.1` (62 `Solved`, 2 `PrimalInfeasible`, 2 `DualInfeasible`), **66 / 66 strict KKT/Farkas certification (`tol = 1e-6`)**, **`63 / 66` (95.5%) exact iteration match**, **`max |Δobj| = 2.99e-09`**, and **`1.31×` overall Native/Rust warm geomean** (dense `sdp_maxcut_ring20` cut **23.0%** in `v0.7.0` from `13.88 ms` to `10.69 ms`).
- [**`BENCHMARKS.md`**](./BENCHMARKS.md): **22-problem** multi-backend (`native`, `wasm`, `js`) benchmark suite explicitly separating **cold setup+solve**, **warm re-solve**, and **parametric hot updates** (including Sparse SDP Chordal Decomposition reducing `clarabel.mbt`'s own `30×30` banded SDP from `211.99 ms` dense to `1.20 ms`, and solving `100×100` sparse chain PSD in `4.14 ms` Native = `1.005×` of Rust).
- [**`LIMITATIONS.md`**](./LIMITATIONS.md): Candid quantitative documentation of known numerical & architectural boundaries (dense/high-treewidth SDPs `control2`/`qap5`/`mcp100`/`control3` at `2.27×–5.03×` vs Rust BLAS/LAPACK after `v0.7.0` supernode optimizations, `truss2/6/7` / `hinf1` / `hinf10` `REDUCED` and `hinf12` `UNATT_INF` verdicts, single-threaded QDLDL ceiling, `GenPowerCone` dual-only scaling stalls in 4/350 fuzz cases, and cross-platform 1-ULP transcendental drift).

- **`moon check --deny-warn --target all`**: **`0` warnings, `0` errors** across `wasm`, `wasm-gc`, `js`, and `native`.
- **`moon test --target all --release`**: **`130 / 130` passed (`0` failed)** across all 4 targets, achieving **`92.2%` overall line coverage (`7566/8207`)** and **`93.5%` across the core solver package (`5591/5979`)**:
  - **5** white-box dense/sparse/QDLDL/AMD/Wright-$\omega$ kernel invariant tests (`clarabel_wbtest.mbt`)
  - **43** full port of official `Clarabel.rs` integration suites (`clarabel_test.mbt`)
  - **27** Rust binary oracle cross-verification Golden tests (`oracle_golden_test.mbt`)
  - **5** Sparse SDP Chordal Decomposition parity, hub-star non-expansive guard & certification suites up to `100×100` PSD (`chordal_test.mbt`)
  - **2** `GenPowerCone` high-dimensional (`dim2 = 1..4`) Rust oracle parity, Cobb-Douglas allocation & validation suites (`genpowcone_oracle_test.mbt`)
  - **4** large-scale synthetic oracle regression suites spanning all 6 families (`industrial_oracle_test.mbt`)
  - **5** `CscBuilder`, `ProblemBuilder`, and `validate_problem` unit tests (`builder_test.mbt`)
  - **3** independent primal-dual certificate, all-7-cone membership, and Farkas infeasibility verifier tests (`diagnostics_test.mbt`)
  - **4** real-world scenario end-to-end tests (`scenarios_test.mbt`)
  - **4** parametric batch/streaming solver, efficient frontier sweep, MPC tracking, and telemetry callback tests (`parametric_test.mbt`)
  - **9** MPS/QPS & SDPA `.dat-s` parser tests including unmodified Netlib `afiro`, Maros-Mészáros `HS35`, SDPLIB `truss1`, IBM fixed-column embedded-space (`forplan` pattern), model-transformation invariance, and `DualInfeasible` Farkas certification (`mps_sdpa_test.mbt`)
  - **17** hard numerical boundary, simultaneous 7-cone, rank-deficient equality, Farkas, malformed JSON CSC panic-regression & coverage hardening tests (`stress_test.mbt` + `coverage_hardening_test.mbt`)
  - **2** executable package verification tests (`cmd/wasm_demo/wasm_demo_test.mbt`, `cmd/industrial_bench/industrial_bench_wbtest.mbt`) + automated Node.js E2E test (`docs/demo/verify_wasm_demo.mjs` verifying Wasm v4 fault injection & all 5 bundled unmodified Netlib/MM/SDPLIB files!)
- **Pure-Wasm Interactive Browser Workbench v4 ([`docs/demo/`](./docs/demo/) · [Live Demo](https://zhangjie520.github.io/clarabel/demo/))**: Zero-dependency **`484.6 KB` raw (`215.4 KB` gzip / `167.9 KB` Brotli)** pure-MoonBit WebAssembly binary (with TypeScript definitions in [`docs/demo/clarabel.d.ts`](./docs/demo/clarabel.d.ts) and runnable Node.js ESM demo in [`examples/js-esm/`](./examples/js-esm/)) featuring:
  1. **Interactive 2D Quadrotor MPC with Honest Telemetry & Fault Injection**: Updates & solves an 89-variable, 243-constraint receding-horizon QP per animation frame in pure Wasm, displaying **separate Wasm `solve_ms` (p50/p95) and end-to-end browser `frame_ms` (p50/p95)** plus live **`Inject Infeasible Corridor`** (returns certified `PrimalInfeasible` Farkas fault and halts motion) and **`Trap Target in No-Fly`** buttons;
  2. **Client-Side Real Standard File Solver & Drag-and-Drop**: Drop any `.mps`, `.qps`, `.sif`, `.dat-s`, or `.json` file directly into the browser (zero upload) or 1-click solve 5 bundled SHA256-verified Netlib / Maros-Mészáros / SDPLIB files with published reference errors & raw unscaled KKT audits;
  3. **Live Sparse SDP Chordal Decomposition Lab** (`20×20` to `100×100` sparse PSD), **Markowitz Efficient Frontier SOCP**, **Max-Cut SDP**, **Max-Entropy ExpCone**, and a **1-Click Live 12-Case Wasm Benchmark Suite** (`bash scripts/build_wasm_demo.sh`).

### Selected Benchmarks (`v0.7.0` vs upstream `Clarabel.rs v0.11.1`)

All timings come from the same `v0.7.0` measurement run with regime explicitly labeled (`Cold Setup+Solve`, `Warm Re-Solve`, or `10× Parametric Update`; real-world files report `n = 5` median):

| Benchmark Case | Regime | `Clarabel.rs v0.11.1` (Rust) | `clarabel.mbt v0.7.0` Native | Native / Rust | `clarabel.mbt v0.7.0` Wasm |
| :--- | :---: | ---: | ---: | :---: | ---: |
| **48 Real-World Third-Party Files** *(16 Netlib · 16 MM · 16 SDPLIB)* | **Cold E2E / Warm Geomean** | `1.00×` *(40/48 Ext PASS)* | **`1.32×` / `1.30×`** *(**42/48** Ext PASS)* | **`1.32×` / `1.30×`** | — |
| `SDPLIB control1` *(real `.dat-s`, `17.7846` PASS; Rust `chordal=false` matches)* | Cold / Warm | `6.05 ms` / `6.37 ms` | **`4.68 ms` / `4.25 ms`** | `0.77×` / `0.67×` | — |
| `Netlib bandm` *(real `.mps`, 472 vars, Ext PASS)* | Cold / Warm | `4.99 ms` / `4.23 ms` | **`7.11 ms` / `6.43 ms`** | `1.42×` / `1.52×` | — |
| `MM QAFIRO` *(real `.qps`, 32 vars, Ext PASS)* | Cold / Warm | `0.23 ms` / `0.16 ms` | **`0.23 ms` / `0.18 ms`** | `0.96×` / `1.12×` | — |
| `SDPLIB qap5` *(real `.dat-s`, high-treewidth SDP, Ext PASS)* | Cold / Warm | `24.88 ms` / `21.95 ms` | `77.86 ms` / `64.12 ms` | `3.13×` / `2.92×` | — |
| `SDPLIB mcp100` *(real `.dat-s`, 100×100 random graph, Ext PASS)* | Cold / Warm | `207.75 ms` / `185.01 ms` | `1046.99 ms` / `793.04 ms` | `5.04×` / `4.29×` | — |
| `bench_qp_3x3_full_solve` | Cold Setup+Solve | `25.68 µs` | **`24.09 µs`** | `0.94×` | `71.05 µs` |
| `bench_sdp_maxcut_4x4` *(PSD 4×4)* | Warm | `74.25 µs` | **`66.78 µs`** | `0.90×` | `142.18 µs` |
| `bench_sdp_chordal_chain_n30` *(30×30 banded; `211.99 ms` w/o chordal)* | Warm | `1.17 ms` | **`1.20 ms`** | `1.02×` | **`2.50 ms`** |
| `bench_sdp_chordal_ladder_n60` *(60×60 sparse ladder SDP)* | Warm | `1.87 ms` | **`1.98 ms`** | `1.06×` | **`4.21 ms`** |
| `bench_sdp_chordal_chain_n100` *(100×100 sparse chain, 5,050 svec)* | Warm | `4.12 ms` | **`4.14 ms`** | `1.005×` | **`8.67 ms`** |
| `bench_sparse_lp_n200` *(LP, 603 cons)* | Warm | `1.05 ms` | **`1.08 ms`** | `1.03×` | `2.58 ms` |
| `lp_chain_n2000` *(synthetic LP, 2,000 vars / 6,048 cons)* | Warm | `11.62 ms` | **`13.02 ms`** | `1.12×` | — |
| `bench_mpc_parametric_12step` *(10× LQR-MPC updates)* | 10× Parametric | `837.77 µs` | **`1.08 ms`** | `1.29×` | **`2.46 ms`** |
| `bench_parametric_frontier_10pt` *(10× SOCP updates)* | 10× Parametric | `354.32 µs` | **`470.92 µs`** | `1.33×` | `1.43 ms` |
| `bench_genpowercone_pnorm_8` *(8×4D GenPow)* | Warm | `138.61 µs` | **`266.92 µs`** | `1.93×` | `681.77 µs` |

See [`THIRD_PARTY_BENCHMARKS.md`](./THIRD_PARTY_BENCHMARKS.md) for all **48 unmodified real-world files** (with external NumPy/SciPy verification), [`FUZZ_VERIFICATION.md`](./FUZZ_VERIFICATION.md) for **3,000 random differential + 10,002 malformed parser fuzz tests**, [`INDUSTRIAL_BENCHMARKS.md`](./INDUSTRIAL_BENCHMARKS.md) for all **66 synthetic scale & stress problems**, and [`BENCHMARKS.md`](./BENCHMARKS.md) for all **22 multi-backend benchmarks**.

---

## Upstream Attribution & License

- **License**: [Apache-2.0](./LICENSE)
- **Upstream Source**: Pure-MoonBit port of [`oxfordcontrol/Clarabel.rs`](https://github.com/oxfordcontrol/Clarabel.rs) (`v0.11.1`), originally developed by Paul Goulart and the Oxford Control Group under the Apache-2.0 License. See [`NOTICE`](./NOTICE).
