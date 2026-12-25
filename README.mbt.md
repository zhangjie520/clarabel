# clarabel.mbt

[![CI](https://github.com/zhangjie520/clarabel/actions/workflows/ci.yml/badge.svg)](https://github.com/zhangjie520/clarabel/actions/workflows/ci.yml)
[![mooncakes.io](https://img.shields.io/badge/mooncakes.io-zhangjie520%2Fclarabel-38bdf8.svg)](https://mooncakes.io/docs/zhangjie520/clarabel)

**`clarabel.mbt`** (`v0.8.0`, Apache-2.0) is a **100% pure-MoonBit, zero-FFI** convex conic interior-point solver (`LP · QP · SOCP · Exp · Power · GenPower · Chordal SDP`) compiling directly to `wasm`, `wasm-gc`, `js`, and `native`, ported from [**Clarabel.rs v0.11.1**](https://github.com/oxfordcontrol/Clarabel.rs).

- **Algorithmic Advance on `GenPowerCone`**: Implements sparse Rank-(3,3) Dahl-Andersen Primal-Dual scaling, exact $O(d)$ 3rd-order Mehrotra correction, and scale-normalized barriers (all absent in upstream `Clarabel.rs v0.11.1`) — achieving **`491/500` (`98.2%`) `PASS`, `0` panics, `-24.5%` iterations** vs Rust Default `425/500` (`19` panics) and **Rust Best-of-4 Tuned `456/500`** (`5` panics), with [6 standalone JSON reversals](./examples/genpow_reversals/) ([`FUZZ_VERIFICATION.md`](./FUZZ_VERIFICATION.md)).
- **60 Unmodified Real-World Standard Files (`Raw` + `Clarabel` + `DIMACS`)**: **`42/48` Core `PASS`** vs Rust Best-of-Config `44/48` (`1.31×` Cold / `1.28×` Warm geomean) + **`9/12` Hard/Large `PASS`** (`pilot87`, `AUG2D` `n=20,200`, `maxG11` `800×800`, 30 s cap, `0` crashes; [`THIRD_PARTY_BENCHMARKS.md`](./THIRD_PARTY_BENCHMARKS.md)).
- **Zero-FFI Pure-Wasm Browser Solver (`503.4 KB` raw · `223.1 KB` gzip · `173.8 KB` Brotli)**: Runs all 7 cones, chordal SDP, live 2D drone MPC + Farkas fault injection, and `.mps`/`.qps`/`.dat-s` drag-and-drop offline in the browser ([**Launch Live Workbench →**](https://zhangjie520.github.io/clarabel/demo/)).

[![clarabel.mbt live WebAssembly demo: 120fps MPC, PrimalInfeasible Farkas halt, and browser SDPLIB control1 solve](./docs/demo/demo_preview.gif)](https://zhangjie520.github.io/clarabel/demo/)

### 3-Line Quick Start (`moonc >= 1.0.0-rc1`)

```bash
moon add zhangjie520/clarabel
```

```moonbit nocheck
///|
let pb = @clarabel.ProblemBuilder::new(2)
pb.add_quad_term(0, 0, 4.0); pb.add_quad_term(1, 0, 1.0); pb.add_quad_term(1, 1, 2.0)
pb.set_q([1.0, 1.0][:]); pb.add_eq_constraint([(0, 1.0), (1, 1.0)][:], 1.0)
pb.add_box_bounds(0, Some(0.0), Some(0.7)); pb.add_box_bounds(1, Some(0.0), Some(0.7))
let (p, q, a, b, cones) = pb.build()
let solver = @clarabel.DefaultSolver::new(p, q[:], a, b[:], cones[:], @clarabel.DefaultSettings::default())
solver.solve() // x ≈ [0.3, 0.7], obj ≈ 1.88, verify_solution(...) == CERTIFIED
```

[中文文档](./README_zh.md) · [**Live Wasm Workbench**](https://zhangjie520.github.io/clarabel/demo/) · [**GenPow 500 + 3k Fuzz**](./FUZZ_VERIFICATION.md) · [**60 Real Standard Files**](./THIRD_PARTY_BENCHMARKS.md) · [**Certificate Spec**](./CERT_DEFINITION.md) · [**66 Synthetic Scale**](./INDUSTRIAL_BENCHMARKS.md) · [**Multi-Backend Benchmarks**](./BENCHMARKS.md) · [**Known Limitations**](./LIMITATIONS.md) · [**Release Checklist**](./RELEASE_CHECKLIST.md)

---

## Problem Form & All 7 Supported Cones

`clarabel.mbt` solves convex conic programs in standard form:

$$
\min_{x,\, s} \; \tfrac{1}{2} x^T P x + q^T x \quad \text{s.t.} \quad A x + s = b, \quad s \in \mathcal{K} = \mathcal{K}_1 \times \cdots \times \mathcal{K}_k
$$

| Cone Type | MoonBit Constructor | Mathematical Definition | Applications |
| :--- | :--- | :--- | :--- |
| **Zero Cone** | `ZeroConeT(dim)` | $\{s \in \mathbb{R}^d : s = 0\}$ | Linear equality constraints |
| **Nonnegative Orthant** | `NonnegativeConeT(dim)` | $\{s \in \mathbb{R}^d : s \ge 0\}$ | LP, QP bounds, $L_1$ penalties |
| **Second-Order Cone** | `SecondOrderConeT(dim)` | $\{(t, x) : \|x\|_2 \le t\}$ | Markowitz portfolios, SOCP, robust QCQP |
| **Exponential Cone** | `ExponentialConeT` | $\operatorname{cl}\{(x,y,z) : y e^{x/y} \le z,\, y > 0\}$ | Max-entropy, logistic regression, GP |
| **3D Power Cone** | `PowerConeT(alpha)` | $\{(x,y,z) : x^\alpha y^{1-\alpha} \ge \|z\|,\, x,y \ge 0\}$ | $p$-norm regression, fractional objectives |
| **Generalized Power Cone** | `GenPowerConeT(alpha, dim2)` | $\{(\mathbf{u}, \mathbf{w}) : \prod u_i^{\alpha_i} \ge \|\mathbf{w}\|_2,\, \mathbf{u} \ge 0\}$ | Multi-asset utility, high-dim power cones |
| **Semidefinite (PSD)** | `PSDTriangleConeT(dim)` | $\{s \in \mathbb{R}^{d(d+1)/2} : \operatorname{mat}(s) \succeq 0\}$ | Max-Cut SDP, Lovász $\vartheta$, LMIs |

---

## Key Capabilities & Why Pure MoonBit?

1. **Original `GenPowerCone` Engine (`cones.mbt`, `kkt.mbt`)**:
   - Upstream Rust `Clarabel.rs v0.11.1` leaves `GenPowerCone` primal-dual scaling (`allows_primal_dual_scaling = false`) and 3rd-order Mehrotra correction (`unimplemented!()`) unimplemented, and panics with `assertion failed: ζ > T::zero()` at `genpowcone.rs:370` on skewed high-dim cones.
   - `clarabel.mbt v0.8.0` introduces $M_z$-normalized barrier arithmetic (immune to `powf` overflow across $\|z\| \in [10^{-290}, 10^{+290}]$), a sparse Rank-(3,3) Vanderbei-quasi-definite Dahl-Andersen Primal-Dual Hessian ($H_{\text{PD}} z = s$, $H_{\text{PD}} g(s) = g^*(z)$), and an exact $O(d_1+d_2)$ 3rd-order correction — hitting **`350/350` `Solved` & Certified** in the 3,000-case fuzz suite and **`491/500` (`98.2%`) `PASS`, `0` panics** vs Rust Best-of-4 Tuned `456/500` (`5` panics) on the 500-case hard suite ([`FUZZ_VERIFICATION.md`](./FUZZ_VERIFICATION.md)).
2. **Zero-FFI WebAssembly + 4-Target Portability**:
   - Upstream `Clarabel.rs`'s `sdp` feature depends on external `blas`/`lapack` crates in `Cargo.toml`, requiring an external C/Fortran cross-compilation toolchain for WebAssembly SDP. `clarabel.mbt` compiles all 7 cones, Jacobi eigensolvers/SVD, sparse SDP chordal decomposition, and `.mps`/`.qps`/`.dat-s` parsers into a **`503.4 KB` raw (`223.1 KB` gzip / `173.8 KB` Brotli)** Wasm binary with zero external toolchain.
3. **Full Ecosystem Ergonomics**:
   - `CscBuilder`, `ProblemBuilder`, `validate_problem` (`builder.mbt`), independent unscaled KKT + Farkas verifier `verify_solution` (`diagnostics.mbt`), `ParametricSolver` + `TelemetryCollector` (`parametric.mbt`), MPS/QPS & SDPA `.dat-s` parsers (`mps_parser.mbt`, `sdpa_parser.mbt`), Clarabel JSON I/O (`json_io.mbt`), TypeScript declarations (`docs/demo/clarabel.d.ts`), runnable Node.js ESM demo (`examples/js-esm/`), and standalone `mooncakes.io` consumer template (`examples/mooncakes-consumer/`).

---

## Reproducible Verification Commands

```bash
# Strict 0-warning check & all 132 tests across wasm, wasm-gc, js, native (--release)
moon check --deny-warn --target all
moon test --target all --release

# Run 4 real-world scenarios + Node.js ESM Wasm example
moon run cmd/main
node examples/js-esm/solve_qp_and_sdp.mjs

# Reproduce the 500-case Hard GenPowerCone breakthrough vs Rust Default & Best-of-4 Tuned (~14s)
python3 scripts/run_genpow_500_benchmark.py --export-showcase

# Reproduce all 60 unmodified third-party files (48 Core + 12 Hard Stress) with Raw + Clarabel + DIMACS verifier
python3 scripts/run_hard_suite_12.py && python3 scripts/run_third_party_suite.py

# Reproduce 3,000 all-7-cone differential fuzz cases + 10,002 malformed parser mutations (~20s)
python3 scripts/run_differential_fuzz.py

# Run 66 synthetic scale benchmarks, 22 moon bench kernels, & CI doc/monotonicity auditor
moon run --target native --release cmd/industrial_bench
moon bench --target native --release
python3 scripts/check_docs_consistency.py
```

---

## Benchmark & Verification Highlights (`v0.8.0`)

Verified across **3 OS (`ubuntu-latest`, `macos-latest`, `windows-latest`) × 4 targets (`wasm`, `wasm-gc`, `js`, `native`) = 12/12 CI green**, **`132 / 132` tests passed**, **`91.6%` overall line coverage (`92.7%` core)**:

| Benchmark Suite | Scope & Auditor | `clarabel.mbt v0.8.0` | Upstream `Clarabel.rs v0.11.1` | Report |
| :--- | :--- | :---: | :---: | :--- |
| **Hard High-Dim `GenPowerCone` (500)** | `d2 ∈ [8,16]`, `α_min ≤ 0.03`, external KKT+DIMACS | **`491/500` `PASS` (`0` panic, `-24.5%` it)** | `425/500` Def (`19` panic) · **`456/500`** Best-of-4 (`5` panic) | [`FUZZ_VERIFICATION.md`](./FUZZ_VERIFICATION.md) |
| **48 Core Real Standard Files** | 16 Netlib + 16 MM QP + 16 SDPLIB (`n=5` med/p95) | **`42/48` `PASS`** (`1.31×` Cold / `1.28×` Warm) | `40/48` Def · **`44/48`** Best-of-Cfg | [`THIRD_PARTY_BENCHMARKS.md`](./THIRD_PARTY_BENCHMARKS.md) |
| **12 Hard / Large Real Files** *(30 s cap)* | `pilot87`, `AUG2D` (`n=20,200`), `theta1`, `maxG11` (`800×800`), `theta6`, `maxG51` | **`9/12` `PASS`** · `1` `TIMEOUT` · `2` `MEM_LIMIT` (`0` crash) | `10/12` `PASS` · `2` `TIMEOUT` (`theta6`, `maxG51`) | [`THIRD_PARTY_BENCHMARKS.md`](./THIRD_PARTY_BENCHMARKS.md) |
| **3,000 All-7-Cone Differential Fuzz** | Random all-7-cone (`seed=20261226`, 64-bit checksums) | **`2,996/3,000` (`99.87%`) exact** · **`3,000/3,000` (`100%`) equiv** | `350/350` `genpow_high_dim2` `Solved` vs Rust `347/350` | [`FUZZ_VERIFICATION.md`](./FUZZ_VERIFICATION.md) |
| **10,002 Malformed Parser Mutations** | `.mps` / `.qps` / `.dat-s` / JSON corruption | **`0` panics · `0` silent false `Solved`** | Caught & fixed `json_io.mbt` CSC abort + `maxG51` `Int32` overflow | [`FUZZ_VERIFICATION.md`](./FUZZ_VERIFICATION.md) |
| **66 Synthetic Scale & Stress** | Up to `n=2,000, m=6,048`, `κ=1e10`, Farkas | **`66/66` `PASS`** (`1.34×` Warm geomean) | `66/66` (`1.00×`) | [`INDUSTRIAL_BENCHMARKS.md`](./INDUSTRIAL_BENCHMARKS.md) |

> **Honest Limitations ([`LIMITATIONS.md`](./LIMITATIONS.md))**: Single-threaded pure MoonBit is slower than Rust's multi-threaded BLAS/LAPACK + `faer` backend on large dense/high-treewidth SDPs (`control2`/`qap5`/`mcp100`/`control3` `2.27×–5.03×`, `arch0` hits 30 s `TIMEOUT`, undecomposable PSD blocks with `dim > 256` such as `theta6` and `maxG51` exit cleanly with `MEM_LIMIT`). On the 500-case hard `GenPowerCone` suite, `clarabel.mbt` still has 9 non-`PASS` extreme cases (`3` `REDUCED`, `4` `InsufficientProgress`, `2` `NumericalError`).

<details>
<summary><strong>Usage Examples: Builder, Scenarios, Parametric Solver, MPS/SDPA Parsers & Test Breakdown</strong></summary>

### Ergonomic Modeling (`ProblemBuilder`, `CscBuilder`, `verify_solution`)

```moonbit nocheck
///|
fn build_sparse_triu() -> @clarabel.CscMatrix raise {
  let b = @clarabel.CscBuilder::square(3)
  b.push_sym(2, 0, 1.5)
  b.push_triu(0, 0, 4.0)
  b.push_diag(1, 1, [2.0, 3.0][:])
  b.build_triu(strict=true, drop_zeros=true)
}
```

### 4 Real-World Scenarios (`scenarios.mbt`, runnable via `moon run cmd/main`)

```moonbit nocheck
///|
// 1. Markowitz Portfolio SOCP + Parametric Efficient Frontier Sweep
let port = @clarabel.solve_markowitz_portfolio(
  [0.11, 0.13, 0.06, 0.035, 0.075][:],
  risk_factor[:],
  risk_aversion=0.25,
  max_volatility=Some(0.12),
  max_weight=0.45,
)
// 2. Maximum-Entropy & L2 Logistic Regression (ExponentialCone)

///|
let maxent = @clarabel.solve_max_entropy_distribution(
  5,
  [[1.0, 2.0, 3.0, 4.0, 5.0]][:],
  [4.0][:],
)

///|
let logreg = @clarabel.solve_logistic_regression(
  features[:],
  labels[:],
  l2_reg=0.05,
)
// 3. Goemans-Williamson Max-Cut SDP (PSDTriangleCone)

///|
let maxcut = @clarabel.solve_max_cut_sdp(
  5,
  [(0, 1, 1.0), (1, 2, 1.0), (2, 3, 1.0), (3, 4, 1.0), (4, 0, 1.0)][:],
)
// 4. Cobb-Douglas Multi-Factor Resource Allocation (GenPowerCone)

///|
let alloc = @clarabel.solve_cobb_douglas_allocation(
  [0.4, 0.35, 0.25][:],
  [2.0, 1.5, 1.0][:],
  10.0,
)
```

### Parametric Batch Solving & MPS/QPS/SDPA Parsers

```moonbit nocheck
///|
let param_solver = @clarabel.ParametricSolver::new(p, q[:], a, b[:], cones[:])
let report = param_solver.solve_batch(updates[:], collect_telemetry=true)

let mp = @clarabel.parse_mps(qps_text)
let s_qp = mp.to_solver()
s_qp.solve()

let sp = @clarabel.parse_sdpa(sdpa_text)
let s_sdp = sp.to_solver()
s_sdp.solve()
```

### 132-Test Suite Breakdown (`91.6%` Overall / `92.7%` Core Coverage)

- **6** white-box kernel invariant tests (`clarabel_wbtest.mbt`, incl. exact `GenPowerCone` Rank-(3,3) secant & 3rd-order derivative verification)
- **43** official `Clarabel.rs` integration suites (`clarabel_test.mbt`) + **27** Rust binary oracle Golden suites (`oracle_golden_test.mbt`)
- **5** Sparse SDP Chordal Decomposition suites (`chordal_test.mbt`) + **2** `GenPowerCone` oracle suites (`genpowcone_oracle_test.mbt`) + **4** large-scale synthetic oracle suites (`industrial_oracle_test.mbt`)
- **5** Builder/Validator (`builder_test.mbt`) + **3** Independent KKT/Farkas verifier (`diagnostics_test.mbt`) + **4** Scenarios (`scenarios_test.mbt`) + **4** Parametric/Telemetry (`parametric_test.mbt`)
- **9** MPS/QPS & SDPA `.dat-s` parser suites (`mps_sdpa_test.mbt`) + **18** numerical stress, malformed JSON CSC, oversized PSD `Int32` guard & coverage hardening tests (`stress_test.mbt`, `coverage_hardening_test.mbt`) + **2** executable package tests (`cmd/wasm_demo`, `cmd/industrial_bench`) + Node.js Wasm E2E (`docs/demo/verify_wasm_demo.mjs`)

</details>

---

## Upstream Attribution & License

- **License**: [Apache-2.0](./LICENSE)
- **Upstream Source**: Pure-MoonBit port of [`oxfordcontrol/Clarabel.rs`](https://github.com/oxfordcontrol/Clarabel.rs) (`v0.11.1`, Paul Goulart & Oxford Control Group, Apache-2.0). See [`NOTICE`](./NOTICE).
