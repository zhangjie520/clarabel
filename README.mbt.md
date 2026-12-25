# clarabel.mbt

[![CI](https://github.com/zhangjie520/clarabel/actions/workflows/ci.yml/badge.svg)](https://github.com/zhangjie520/clarabel/actions/workflows/ci.yml)
[![mooncakes.io](https://img.shields.io/badge/mooncakes.io-zhangjie520%2Fclarabel-38bdf8.svg)](https://mooncakes.io/docs/zhangjie520/clarabel)

**`clarabel.mbt`** (`v0.9.0`, Apache-2.0) is a **100% pure-MoonBit, zero-FFI** convex conic interior-point solver (`LP · QP · SOCP · Exp · Power · GenPower · Chordal SDP`) compiling to `wasm`, `wasm-gc`, `js`, and `native`, ported from [**Clarabel.rs v0.11.1**](https://github.com/oxfordcontrol/Clarabel.rs).

- **Verified `GenPowerCone` Algorithmic Advance**: Adds $M_z$-normalized barriers, Dahl-Andersen Rank-(3,3) Primal-Dual scaling, and exact $O(d)$ 3rd-order Mehrotra correction — achieving **`286/300` (`95.3%`) `BOTH_PASS`** on a frozen OOD Held-Out suite (`d2 ∈ [2, 128]`, zero tuning) vs Rust BestFixed `259/300` & Default `241/300`, **`491/500` (`98.2%`)** vs same-solver Norm-Only `393/500` (`-41.6%` time, `0` panics), and **`4/4`** real-data apps.
- **60 Unmodified Real Standard Files**: **`42/48` Core `KKT_PASS`** (`37/48` `BOTH_PASS`) vs Rust Best-of-Config `44/48` (`1.36×` Cold / `1.30×` Warm `n=20`, 1-thread) + **`9/12` Hard/Large `PASS`** (`pilot87`, `AUG2D`, `maxG11`), audited by our independently runnable verifier (`0/122` false `PASS`).
- **Zero-FFI Pure-Wasm Browser Solver (`511.5 KB` raw · `226.9 KB` gzip · `176.5 KB` Brotli)**: Runs all 7 cones offline in Chromium (`gp500_112` `2.1 ms`, SDPLIB `control1` `7.4 ms` E2E) with live `GenPowerCone` ablation toggles.

[**Replay in Browser →**](https://zhangjie520.github.io/clarabel/demo/) · [**GenPow Ablation & Held-Out**](./FUZZ_VERIFICATION.md) · [**60 Real Benchmarks**](./THIRD_PARTY_BENCHMARKS.md)

[![clarabel.mbt live WebAssembly GenPowerCone Reversal Lab, real .dat-s browser solve, and Drone MPC Farkas halt](./docs/demo/demo_preview.gif)](https://zhangjie520.github.io/clarabel/demo/)

### Quick Start (`moonc >= 1.0.0-rc1` — Checked by `moon test`)

```bash
moon add zhangjie520/clarabel
```

```mbt check
///|
test "readme_quickstart_qp" {
  let pb = @clarabel.ProblemBuilder::new(2)
  pb.add_quad_term(0, 0, 4.0)
  pb.add_quad_term(1, 0, 1.0)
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
  assert_eq(solver.solution.status, @clarabel.SolverStatus::Solved)
  assert_true((solver.solution.obj_val - 1.88).abs() < 1.0e-6)
  assert_true(
    @clarabel.verify_solution(p, q[:], a, b[:], cones[:], solver.solution).is_certified,
  )
}
```

[中文文档](./README_zh.md) · [**Certificate Spec**](./CERT_DEFINITION.md) · [**Wasm Portability & Multi-Backend**](./BENCHMARKS.md) · [**Known Limitations**](./LIMITATIONS.md) · [**66 Synthetic Scale**](./INDUSTRIAL_BENCHMARKS.md) · [**Release Checklist**](./RELEASE_CHECKLIST.md)

---

## Problem Form & All 7 Supported Cones

$$
\min_{x,\, s} \; \tfrac{1}{2} x^T P x + q^T x \quad \text{s.t.} \quad A x + s = b, \quad s \in \mathcal{K} = \mathcal{K}_1 \times \cdots \times \mathcal{K}_k
$$

| Cone Type | MoonBit Constructor | Mathematical Definition | Notes / Capability Bound |
| :--- | :--- | :--- | :--- |
| **Zero Cone** | `ZeroConeT(dim)` | $\{s \in \mathbb{R}^d : s = 0\}$ | Linear equality constraints |
| **Nonnegative Orthant** | `NonnegativeConeT(dim)` | $\{s \in \mathbb{R}^d : s \ge 0\}$ | LP, QP bounds, $L_1$ penalties |
| **Second-Order Cone** | `SecondOrderConeT(dim)` | $\{(t, x) : \|x\|_2 \le t\}$ | Markowitz portfolios, SOCP, robust QCQP |
| **Exponential Cone** | `ExponentialConeT` | $\operatorname{cl}\{(x,y,z) : y e^{x/y} \le z,\, y > 0\}$ | Max-entropy, logistic regression, GP |
| **3D Power Cone** | `PowerConeT(alpha)` | $\{(x,y,z) : x^\alpha y^{1-\alpha} \ge \|z\|,\, x,y \ge 0\}$ | $p$-norm regression, fractional objectives |
| **Generalized Power Cone** | `GenPowerConeT(alpha, dim2)` | $\{(\mathbf{u}, \mathbf{w}) : \prod u_i^{\alpha_i} \ge \|\mathbf{w}\|_2,\, \mathbf{u} \ge 0\}$ | $M_z$-normalized + Rank-(3,3) PD + $O(d)$ 3rd-order |
| **Semidefinite (PSD)** | `PSDTriangleConeT(dim)` | $\{s \in \mathbb{R}^{d(d+1)/2} : \operatorname{mat}(s) \succeq 0\}$ | Sparse chordal decomposition; dense post-chordal block `dim <= 256` (`SIZE_GUARD`) |

---

## Benchmark & Verification Highlights (`v0.9.0`)

Verified across **3 OS (`ubuntu-latest`, `macos-15-intel`, `windows-latest`) × 4 targets (`wasm`, `wasm-gc`, `js`, `native`) = 12/12 CI green**, **`135 / 135` tests passed**, **`91.9%` overall line coverage (`93.0%` core)**, strictly single-threaded (`OPENBLAS_NUM_THREADS=1`, `RAYON_NUM_THREADS=1`):

| Verification Suite | Scope & Auditor | `clarabel.mbt v0.9.0` | Upstream `Clarabel.rs v0.11.1` | Report |
| :--- | :--- | :---: | :---: | :--- |
| **Frozen Held-Out `GenPowerCone` (300)** | Unseen `seed=20270101`, `d2 ∈ [2, 128]`, zero tuning | **`286/300` (`95.3%`)** · `0` panic *(vs `B` Norm-Only `231/300`)* | `241/300` Def (`3` panic) · **`259/300`** BestFixed · `268/300` Oracle-4 | [`FUZZ_VERIFICATION.md`](./FUZZ_VERIFICATION.md) |
| **5-Way Causal Ablation `GenPow` (500)** | Same solver `A→B→C→D→E`, `seed=20261226` | **`491/500` (`98.2%`)** · `-41.6%` ms *(vs `B` `393/500`, `C` `431/500`)* | `425/500` Def (`19` panic) · **`447/500`** BestFixed · `461/500` Oracle-4 | [`FUZZ_VERIFICATION.md`](./FUZZ_VERIFICATION.md) |
| **4 Real-Data `GenPowerCone` Apps** | BEA 50-sector CD, CRRA-60, GP-40 sizing, Group-$\ell_{1.15}$ | **`4 / 4` `PASS`** *(vs `B` Norm-Only `1/4`)* | `1/4` Default · `2/4` Oracle-4 | [`FUZZ_VERIFICATION.md`](./FUZZ_VERIFICATION.md) |
| **48 Core Real Standard Files** | 16 Netlib + 16 MM QP + 16 SDPLIB (`n=5` Cold / `n=20` Warm) | **`42/48` `KKT`** (`37/48` `BOTH`, `1.36×` Cold / `1.30×` Warm) | `40/48` Def · **`44/48`** Best-of-Cfg | [`THIRD_PARTY_BENCHMARKS.md`](./THIRD_PARTY_BENCHMARKS.md) |
| **12 Hard / Large Real Files** *(30 s cap)* | `pilot87`, `AUG2D` (`n=20,200`), `theta1`, `maxG11` (`800×800`), `theta6`, `maxG51` | **`9/12` `PASS`** · `1` `TIMEOUT` · `2` `SIZE_GUARD` (`0` crash) | `10/12` `PASS` · `2` `TIMEOUT` | [`THIRD_PARTY_BENCHMARKS.md`](./THIRD_PARTY_BENCHMARKS.md) |
| **Adversarial Verifier & Fuzzing** | `122` fake certificates + `3,000` all-7-cone + `10,002` malformed | **`0/122` false `PASS`** · **`3,000/3,000` equiv** · **`0` panics** | Unified-scale Farkas + `< 1e-10` 4th-order FD derivative test | [`CERT_DEFINITION.md`](./CERT_DEFINITION.md) |

> **Honest Limitations ([`LIMITATIONS.md`](./LIMITATIONS.md))**: Single-threaded pure MoonBit is slower than native BLAS/LAPACK + `faer` Rust on large dense/high-treewidth SDPs (`control2`/`qap5`/`mcp100`/`control3` `2.28×–3.85×`, `arch0` hits 30 s `TIMEOUT`, undecomposable PSD blocks with `dim > 256` such as `theta6` and `maxG51` trigger our `SIZE_GUARD` capability boundary — not OOM; Rust hits 30 s `TIMEOUT` and may solve under longer time limits). On the 300-case Held-Out `GenPowerCone` suite, `clarabel.mbt` has 14 non-`PASS` cases (`9` `REDUCED`, `5` `FAIL`) and on the 500-case suite 9 non-`PASS` cases (`3` `REDUCED`, `6` `FAIL`) — all disclosed with full residual magnitudes in [`FUZZ_VERIFICATION.md`](./FUZZ_VERIFICATION.md).

---

## Reproducible Verification Commands

```bash
# 0-warning check & all tests across wasm, wasm-gc, js, native (--release)
moon check --deny-warn --target all && moon test --target all --release

# Run 122 adversarial verifier attacks (0 false PASS) & CI doc/monotonicity auditor
python3 scripts/test_verifier_adversarial.py && python3 scripts/check_docs_consistency.py

# Reproduce 5-way GenPowerCone causal ablation + 300 held-out + 4 real apps (~33s)
python3 scripts/run_genpow_v09_evaluation.py

# Reproduce all 60 unmodified third-party files (48 Core n=20 Warm + 12 Hard Stress)
python3 scripts/run_hard_suite_12.py && python3 scripts/run_third_party_suite.py

# Run CLI showcase & Node.js ESM Wasm example
moon run cmd/main && node examples/js-esm/solve_qp_and_sdp.mjs
```

<details>
<summary><strong>More Examples: Builder, Scenarios, Parametric Solver, Parsers & Test Breakdown</strong></summary>

### Ergonomic Modeling, Scenarios, Parametric Solving & Parsers

- **Sparse Builders & Diagnostics**: `CscBuilder`, `ProblemBuilder`, `validate_problem` (`builder.mbt`), unified-scale KKT/Farkas verifier `verify_solution` (`diagnostics.mbt`).
- **4 Real-World Scenarios (`scenarios.mbt`, `moon run cmd/main`)**: `solve_markowitz_portfolio`, `solve_max_entropy_distribution`, `solve_logistic_regression`, `solve_max_cut_sdp`, `solve_cobb_douglas_allocation`.
- **Parametric Solving & File Parsers**: `ParametricSolver::new` / `solve_batch` (`parametric.mbt`), `parse_mps` (`mps_parser.mbt`), `parse_sdpa` (`sdpa_parser.mbt`), `parse_json_problem` / `to_json_str` (`json_io.mbt`).
- **Ecosystem Templates**: TypeScript declarations ([`docs/demo/clarabel.d.ts`](./docs/demo/clarabel.d.ts)), Node.js ESM demo ([`examples/js-esm/`](./examples/js-esm/)), isolated `mooncakes.io` consumer template ([`examples/mooncakes-consumer/`](./examples/mooncakes-consumer/)).

### Test Suite Breakdown (`135 / 135` Tests · `91.9%` Overall / `93.0%` Core Coverage)

- **6** white-box kernel invariant tests (`clarabel_wbtest.mbt`, incl. `< 1e-10` 4th-order central FD verification of our $O(d)$ 3rd-order `GenPowerCone` tensor contraction)
- **43** official `Clarabel.rs` integration suites (`clarabel_test.mbt`) + **27** Rust binary oracle Golden suites (`oracle_golden_test.mbt`)
- **5** Sparse SDP Chordal Decomposition suites (`chordal_test.mbt`) + **3** `GenPowerCone` oracle & 5-mode ablation toggle suites (`genpowcone_oracle_test.mbt`) + **4** large-scale synthetic oracle suites (`industrial_oracle_test.mbt`)
- **5** Builder/Validator (`builder_test.mbt`) + **4** Unified-Scale KKT/Farkas & adversarial scale-attack verifier tests (`diagnostics_test.mbt`) + **4** Scenarios (`scenarios_test.mbt`) + **4** Parametric/Telemetry (`parametric_test.mbt`)
- **9** MPS/QPS & SDPA `.dat-s` parser suites (`mps_sdpa_test.mbt`) + **18** numerical stress & coverage hardening tests (`stress_test.mbt`, `coverage_hardening_test.mbt`) + **2** executable package tests (`cmd/wasm_demo`, `cmd/industrial_bench`) + **1** compiled `README.mbt.md` Quick Start doctest

</details>

---

## Upstream Attribution & License

- **License**: [Apache-2.0](./LICENSE)
- **Upstream Source**: Pure-MoonBit port of [`oxfordcontrol/Clarabel.rs`](https://github.com/oxfordcontrol/Clarabel.rs) (`v0.11.1`, Paul Goulart & Oxford Control Group, Apache-2.0). See [`NOTICE`](./NOTICE).
