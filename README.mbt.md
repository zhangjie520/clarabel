# clarabel.mbt

[![CI](https://github.com/zhangjie520/clarabel/actions/workflows/ci.yml/badge.svg)](https://github.com/zhangjie520/clarabel/actions/workflows/ci.yml)
[![mooncakes.io](https://img.shields.io/badge/mooncakes.io-zhangjie520%2Fclarabel-38bdf8.svg)](https://mooncakes.io/docs/zhangjie520/clarabel)

**English** | [**中文文档 (Chinese)**](./README_zh.md) · [**Live Browser Wasm Studio →**](https://zhangjie520.github.io/clarabel/demo/)

**`clarabel.mbt`** (`v0.10.0`, Apache-2.0) is a **100% pure-MoonBit, zero-FFI** convex conic interior-point solver (`LP · QP · SOCP · Exp · Power · GenPower · Chordal SDP`) compiling from one codebase to **`wasm`**, **`wasm-gc`**, **`js`**, and **`native`**. Ported from [**Clarabel.rs v0.11.1**](https://github.com/oxfordcontrol/Clarabel.rs), it extends the upstream engine with arbitrary-dimensional **`GenPowerCone` primal-dual scaling + exact $O(d)$ 3rd-order correction** and ships all 7 cones offline in WebAssembly.

### 30-Second Overview: Capabilities & Honest Boundaries

- **What it solves**: Sparse linear, quadratic, second-order cone, exponential, power, generalized power, and semidefinite programs (portfolio SOCP, drone MPC QP, control-system Lyapunov stability LMI SDP, graph Max-Cut SDP, Cobb-Douglas `GenPowerCone`), plus built-in `.mps`/`.qps`/`.dat-s`/JSON parsers and independent KKT/Farkas verification.
- **Original Algorithm Beyond Upstream Rust ([`GENPOW_ALGORITHM.md`](./GENPOW_ALGORITHM.md))**: Adds $M_z$-normalized barrier + sparse Rank-(3,3) Dahl-Andersen primal-dual scaling + exact $O(d)$ 3rd-order Mehrotra correction (verified `< 1e-10` vs 4th-order FD). On our **timestamped pre-registered blind 100** (`0b8d623` → `seed=20270601`, `d2 ∩ dev = ∅`, automated Linux CI Rust artifact): **`88/90 (97.8%)` `BOTH_PASS`** (`124.3 ms`) vs same-solver `B_norm_only 51/90` ($p = 1.46\times 10^{-11}$) and 1× Rust `BestFixed 59/90` (`+32.2 pp`, `0` panics, $p = 2.98\times 10^{-8}$).
- **Zero-FFI Offline WebAssembly (`530.8 KB` raw · `235.5 KB` gz · `182.3 KB` Br)**: Runs all 7 cones (including pure-MoonBit SDP & Control Lyapunov LMI) plus custom `.mps`/`.qps`/`.dat-s` paste/drop solving offline in Chromium with `0` C/Fortran BLAS toolchains (`gp500_112` `2.1 ms`, `control1` SDP `7.4 ms` E2E).
- **Real-World Benchmarks & Honest Limits ([`LIMITATIONS.md`](./LIMITATIONS.md))**: **`42/48` Core `KKT_PASS`** (`37/48` `BOTH_PASS`, `1.36×` Cold / `1.30×` Warm `n=20`) vs Rust Best-of-Cfg `44/48` + **`9/12` Hard `PASS`**; **`0/158`** false `PASS` on ray-scale + data-scale verifier attacks. Slower than native BLAS/LAPACK Rust on dense/high-treewidth SDPs (`2.28×–3.85×`, `arch0` 30 s `TIMEOUT`, post-chordal dense block `dim > 256` returns `SIZE_GUARD`).

[**Open Live Wasm Demo →**](https://zhangjie520.github.io/clarabel/demo/) · [**Architecture**](./ARCHITECTURE.md) · [**GenPow Algorithm**](./GENPOW_ALGORITHM.md) · [**Retrospective & AI Disclosure**](./RETROSPECTIVE.md)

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

**Deep-Dive Docs**: [**Pre-Registered Blind 100**](./PREREGISTRATION_BLIND_100.md) · [**60 Real Benchmarks**](./THIRD_PARTY_BENCHMARKS.md) · [**GenPow Ablation & Fuzz**](./FUZZ_VERIFICATION.md) · [**Certificate Spec**](./CERT_DEFINITION.md) · [**Wasm 4-Column Portability**](./BENCHMARKS.md) · [**66 Synthetic Scale**](./INDUSTRIAL_BENCHMARKS.md) · [**Changelog**](./CHANGELOG.md) · [**Release Checklist**](./RELEASE_CHECKLIST.md)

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

## Benchmark & Verification Highlights (`v0.10.0`)

Verified across **3 OS (`ubuntu-latest`, `macos-latest`, `windows-latest`) × 4 targets (`wasm`, `wasm-gc`, `js`, `native`) = 12/12 CI green** + automated Linux CI Rust comparison artifact, **`136 / 136` tests passed**, **`91.7%` overall line coverage (`93.1%` core)**, solver core frozen at `6b54c32`, strictly single-threaded (`OPENBLAS_NUM_THREADS=1`, `RAYON_NUM_THREADS=1`):

| Verification Suite | Scope & Auditor | `clarabel.mbt v0.10.0` | Upstream `Clarabel.rs v0.11.1` | Report |
| :--- | :--- | :---: | :---: | :--- |
| **Pre-Registered Blind `GenPow` (100)** | Commit `0b8d623` → `seed=20270601`, `d2 ∩ dev = ∅`, CI Rust artifact | **`88/90` (`97.8%`) bounded `BOTH`** · `124.3 ms` *(vs `B` `51/90`, $p=1.46\times 10^{-11}$)* | `52/90` Def · **`59/90`** BestFixed (`0` panic, $p=2.98\times 10^{-8}$) · `67/90` Oracle-4 | [`PREREGISTRATION_BLIND_100.md`](./PREREGISTRATION_BLIND_100.md) |
| **5-Way Causal Ablation `GenPow` (500)** | Same solver `A→B→C→D→E`, `+318/500` PD×3rd interaction | **`491/500` (`98.2%`)** (`A→E -41.6%`, `B→E -32.3%`, `C→E -29.7%` ms) | `425/500` Def (`19` panic) · **`447/500`** BestFixed · `461/500` Oracle-4 | [`FUZZ_VERIFICATION.md`](./FUZZ_VERIFICATION.md) |
| **Expanded Holdout `GenPow` (300)** | `seed=20270101`, `d2 ∈ [1, 128]`, 285 bounded + 15 infeas | **`286/300` (`95.3%`) `TASK_PASS`** *(vs `B` `231/300`)* | `241/300` Def · **`259/300`** BestFixed · `268/300` Oracle-4 | [`FUZZ_VERIFICATION.md`](./FUZZ_VERIFICATION.md) |
| **48 Core Real Standard Files** | 16 Netlib + 16 MM QP + 16 SDPLIB (`n=5` Cold / `n=20` Warm) | **`42/48` `KKT`** (`39` `DIMACS`, `37` `BOTH`, `1.36×` Cold / `1.30×` Warm) | `40/48` Def · **`44/48`** Best-of-Cfg | [`THIRD_PARTY_BENCHMARKS.md`](./THIRD_PARTY_BENCHMARKS.md) |
| **12 Hard / Large Real Files** *(30 s cap)* | `pilot87`, `AUG2D` (`n=20,200`), `theta1`, `maxG11` (`800×800`), `theta6`, `maxG51` | **`9/12` `PASS`** · `1` `TIMEOUT` · `2` `SIZE_GUARD` (`0` crash) | `10/12` `PASS` · `2` `TIMEOUT` | [`THIRD_PARTY_BENCHMARKS.md`](./THIRD_PARTY_BENCHMARKS.md) |
| **Adversarial Verifier & Fuzzing** | `158` ray+data-scale fake certs + `3,000` diff + `10,002` malformed | **`0/158` false `PASS`** · `2,998/3,000` cert · `8,909+899+194=10,002` | Dual-check numerical Farkas + `< 1e-10` 4th-order FD derivative test | [`CERT_DEFINITION.md`](./CERT_DEFINITION.md) |

---

## Reproducible Verification Commands

```bash
# 0-warning check, all 136 tests (incl. Quick Start doctest) across all 4 targets, & 5-scenario CLI showcase
moon check --deny-warn --target all && moon test --target all --release && moon run cmd/main

# Run 158 adversarial verifier attacks (0 false PASS) & CI doc/monotonicity/boolean auditor
python3 scripts/test_verifier_adversarial.py && python3 scripts/check_docs_consistency.py

# Reproduce timestamped pre-registered Blind 100 vs Rust Clarabel.rs v0.11.1 (~12s)
python3 scripts/run_prereg_blind_100.py --seed 20270601

# Reproduce 5-way GenPowerCone ablation + 300 holdout + 4 real apps (~33s) & 60 real files
python3 scripts/run_genpow_v09_evaluation.py
python3 scripts/run_hard_suite_12.py && python3 scripts/run_third_party_suite.py
```

<details>
<summary><strong>More Examples: Builder, 5 Turnkey Scenarios, Parametric Solver, Parsers & Test Breakdown</strong></summary>

- **Sparse Builders & Diagnostics**: `CscBuilder`, `ProblemBuilder`, `validate_problem` (`builder.mbt`), dual-check numerical KKT/Farkas verifier `verify_solution` (`diagnostics.mbt`).
- **5 Turnkey Real-World Scenarios (`scenarios.mbt`, `moon run cmd/main`)**:
  1. `solve_markowitz_portfolio` + `sweep_markowitz_frontier` (SOCP + Parametric Frontier)
  2. `solve_max_entropy_distribution` & `solve_logistic_regression` (`ExponentialConeT`)
  3. `solve_max_cut_sdp` (Goemans-Williamson `PSDTriangleConeT`)
  4. `solve_cobb_douglas_allocation` (`GenPowerConeT`)
  5. `solve_lyapunov_lmi` / `build_lyapunov_lmi_problem` (Control-System Continuous-Time Lyapunov Stability LMI `2×PSDTriangleConeT`, returning certified $P \succ 0$ + decay-rate bound or certified Farkas instability proof)
- **Parametric Solving & File Parsers**: `ParametricSolver::new` / `solve_batch` (`parametric.mbt`), `parse_mps` (`mps_parser.mbt`), `parse_sdpa` (`sdpa_parser.mbt`), `parse_json_problem` / `DefaultSolver::to_json_str` (`json_io.mbt`).
- **Ecosystem Templates**: TypeScript declarations ([`docs/demo/clarabel.d.ts`](./docs/demo/clarabel.d.ts)), Node.js ESM demo ([`examples/js-esm/`](./examples/js-esm/)), isolated `mooncakes.io` consumer template ([`examples/mooncakes-consumer/`](./examples/mooncakes-consumer/)).
- **136-Test Suite (`91.7%` Overall / `93.1%` Core Coverage)**: 6 white-box kernel tests (incl. `< 1e-10` 4th-order FD derivative proof) + 43 Clarabel.rs suites + 27 Rust Golden suites + 5 Chordal + 3 GenPow oracle/ablation + 4 industrial oracle + 5 Builder + 4 Diagnostics (incl. ray+data-scale Farkas attacks) + 5 Scenarios (incl. Lyapunov LMI stable & Farkas unstable) + 4 Parametric + 9 MPS/SDPA + 18 stress/hardening + 2 executable package tests + 1 compiled `README.mbt.md` doctest.

</details>

---

## Upstream Attribution & License

- **License**: [Apache-2.0](./LICENSE)
- **Upstream Source**: Pure-MoonBit port of [`oxfordcontrol/Clarabel.rs`](https://github.com/oxfordcontrol/Clarabel.rs) (`v0.11.1`, Paul Goulart & Oxford Control Group, Apache-2.0). See [`NOTICE`](./NOTICE).
