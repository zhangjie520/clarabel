# clarabel.mbt — Pure-MoonBit Conic Interior-Point Solver

[![License: Apache-2.0](https://img.shields.io/badge/License-Apache--2.0-blue.svg)](./LICENSE)
[![Targets: wasm | wasm-gc | js | native](https://img.shields.io/badge/Targets-wasm%20%7C%20wasm--gc%20%7C%20js%20%7C%20native-success.svg)](#verification--cross-target-builds)

[中文文档 (Chinese README)](./README_zh.md)

**`clarabel.mbt`** is a **100% pure-MoonBit, zero-FFI** port of [**Clarabel.rs**](https://github.com/oxfordcontrol/Clarabel.rs) (`v0.11.1`, Oxford Control Group, Apache-2.0) — a fast interior-point solver for convex conic optimization problems in standard form:

$$
\begin{aligned}
\min_{x,\, s} \quad & \frac{1}{2} x^T P x + q^T x \\
\text{s.t.} \quad & A x + s = b, \quad s \in \mathcal{K}
\end{aligned}
$$

where $P \in \mathbb{S}_+^n$ (stored upper-triangular CSC), $A \in \mathbb{R}^{m \times n}$, and $\mathcal{K} = \mathcal{K}_1 \times \cdots \times \mathcal{K}_k$ is a Cartesian product of convex cones.

It compiles natively with **zero warnings** to **`wasm`**, **`wasm-gc`**, **`js`**, and **`native`** — without any C, BLAS, LAPACK, or external FFI dependencies.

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

## Architecture & Pure-MoonBit Kernels

1. **Sparse Linear Algebra (`csc.mbt`, `amd.mbt`, `qdldl.mbt`)**:
   - Compressed Sparse Column (CSC) matrix arithmetic (`to_triu`, `dropzeros`, `symv`, `quad_form`, `gemv`, `gemv_t`, `vcat`, `hcat`, `select_rows`)
   - Pure-MoonBit **AMD** (Approximate Minimum Degree) fill-reducing ordering
   - Pure-MoonBit **QDLDL** symbolic elimination tree & numeric $LDL^T$ factorization with static/dynamic regularization and iterative refinement
2. **Dense Symmetric & Asymmetric Cone Kernels (`dense.mbt`, `cones.mbt`)**:
   - Pure-MoonBit $n \times n$ **Cholesky decomposition**, **Cyclic Jacobi Symmetric Eigensolver**, and **One-Sided Jacobi SVD** (used for Nesterov-Todd SDP scaling without external LAPACK)
   - Sparse arrow-head expansion maps (`SOC` for dim $> 5$ and `GenPow` in `kkt.mbt`)
   - Nonsymmetric cone scaling with Wright-$\omega$, Newton-Raphson centrality search, and third-order Mehrotra corrections
   - Automatic switching from primal-dual to dual-only scaling strategy with barrier backtracking
3. **Preprocessing & Solver Lifecycle (`equilibration.mbt`, `presolver.mbt`, `solver.mbt`, `json_io.mbt`)**:
   - Cone-preserving **Ruíz $L_\infty$ equilibration**
   - Unbounded constraint elimination **Presolver** + inverse dual/slack recovery
   - **Homogeneous Self-Dual Embedding (HSDE)** returning full certificates for `Solved`, `AlmostSolved`, `PrimalInfeasible`, `DualInfeasible`, `MaxIterations`, `MaxTime`, `InsufficientProgress`, `NumericalError`, and `CallbackTerminated`
   - **Hot in-place data updating** (`update_P`, `update_A`, `update_q`, `update_b`, `update_data`) avoiding structural KKT re-allocation
   - **Clarabel.rs JSON I/O** (`from_json_str` / `to_json_str`) verified on official `hs35.json` and multi-cone serialization round-trips

---

## Quick Start

### 1. Run Tests & CLI Demo

```bash
# Run all 72 unit, upstream golden, and oracle cross-verification tests on all 4 backends
moon check --deny-warn --target all
moon test --target all --release

# Run interactive multi-cone demo (QP, SOCP, ExponentialCone, PowerCone, SDP)
moon run cmd/main
```

### 2. Minimal Quadratic Program Example

```moonbit nocheck
///|
fn solve_qp_example() -> Unit raise {
  // min  0.5 * (4 x0^2 + 2 x0 x1 + 2 x1^2) + x0 + x1
  // s.t. x0 + x1 <= 1, x0 + x1 >= 1, 0 <= x0 <= 0.7, 0 <= x1 <= 0.7
  let p = @clarabel.CscMatrix::from_dense([[4.0, 1.0], [1.0, 2.0]])
  let q = [1.0, 1.0]
  let a = @clarabel.CscMatrix::from_dense([
    [-1.0, -1.0],
    [-1.0, 0.0],
    [0.0, -1.0],
    [1.0, 1.0],
    [1.0, 0.0],
    [0.0, 1.0],
  ])
  let b = [-1.0, 0.0, 0.0, 1.0, 0.7, 0.7]
  let cones = [@clarabel.NonnegativeConeT(6)]
  let settings = @clarabel.DefaultSettings::default()

  let solver = @clarabel.DefaultSolver::new(
    p,
    q[:],
    a,
    b[:],
    cones[:],
    settings,
  )
  solver.solve()
  // solver.solution.status == @clarabel.SolverStatus::Solved
  // solver.solution.x ~= [0.3, 0.7], solver.solution.obj_val ~= 1.88
}
```

### 3. SDP / Second-Order / Exponential / Power Cones

Pass any combination of cones to `DefaultSolver::new`:

```moonbit nocheck
///|
let cones : Array[@clarabel.SupportedConeT] = [
  @clarabel.ZeroConeT(1),
  @clarabel.NonnegativeConeT(3),
  @clarabel.SecondOrderConeT(7), // automatically uses sparse expansion
  @clarabel.ExponentialConeT,
  @clarabel.PowerConeT(0.4),
  @clarabel.GenPowerConeT([0.3, 0.7], 1),
  @clarabel.PSDTriangleConeT(3), // upper-triangular svec packing with sqrt(2) off-diagonals
]
```

### 4. Hot Data Updating & Callbacks

```moonbit nocheck
// Keep the sparsity pattern fixed (with presolve disabled if constraints might be pruned)
solver.update_q(new_q[:])
solver.update_b_partial([0, 2][:], [1.5, -0.5][:])
solver.solve()

// Custom iteration callback
solver.set_termination_callback(fn(info) { info.iterations >= 5 })
```

---

## Verification & Benchmarks

Verified on Apple Silicon macOS with MoonBit toolchain `moon 0.1.20261207`:

- **`moon check --deny-warn --target all`**: `0` warnings, `0` errors across `wasm`, `wasm-gc`, `js`, `native`.
- **`moon test --target all --release`**: **`72 / 72` passed (`0` failed)** across all 4 targets:
  - White-box dense/sparse/QDLDL/AMD/Wright-$\omega$ invariant tests
  - Full port of official `Clarabel.rs` integration test suites (`basic_lp`, `basic_qp`, `basic_socp`, `basic_expcone`, `basic_powcone`, `basic_genpowcone`, `basic_sdp`, `basic_eq_constrained`, `basic_unconstrained`, `mixed_conic`, `equilibration_bounds`, `presolve`, `data_updating`, `json_io` + `hs35.json`, `api_dimension_checks`, `callbacks`)
  - **25-problem cross-verification Golden Suite** (`oracle_golden_test.mbt`) checked directly against upstream **`clarabel==0.11.1` (Rust binary oracle)**, including unified all-7-cone optimization, 4x4 weighted Max-Cut SDP, 5x5 LMI eigenvalue bounds, 8-asset sparse Markowitz SOCP, and 5-state maximum entropy problems.

### Release Benchmarks (`moon bench --release` vs upstream `Clarabel.rs v0.11.1`)

| Benchmark Case | Upstream `Clarabel.rs v0.11.1` (Rust) | `clarabel.mbt` Native (`--release`) | `clarabel.mbt` Wasm (`--release`) |
| :--- | ---: | ---: | ---: |
| `qp_3x3` | 14.45 us (warm re-solve) | **30.12 us** (full setup+solve) | 96.78 us (full setup+solve) |
| `socp_portfolio_10d` | 35.81 us | **58.53 us** | 176.15 us |
| `expcone_max_entropy_5` | 41.10 us | **85.45 us** | 243.14 us |
| `sdp_maxcut_4x4` | 70.68 us | **84.69 us** | 217.77 us |
| `box_qp_n200` (n=200, m=400) | 496.36 us | **949.00 us** | 3.13 ms |

---

## Upstream Attribution & License

- **License**: [Apache-2.0](./LICENSE)
- **Upstream Source**: Pure-MoonBit port of [`oxfordcontrol/Clarabel.rs`](https://github.com/oxfordcontrol/Clarabel.rs) (`v0.11.1`), originally developed by Paul Goulart and the Oxford Control Group under the Apache-2.0 License. See [`NOTICE`](./NOTICE).
