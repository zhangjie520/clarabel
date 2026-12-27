# clarabel.mbt

[![CI](https://github.com/zhangjie520/clarabel/actions/workflows/ci.yml/badge.svg)](https://github.com/zhangjie520/clarabel/actions/workflows/ci.yml)
[![mooncakes.io](https://img.shields.io/badge/mooncakes.io-zhangjie520%2Fclarabel-38bdf8.svg)](https://mooncakes.io/docs/zhangjie520/clarabel)

**English** | [**中文文档 (Chinese)**](./README_zh.md) · [**Live Browser Wasm Studio →**](https://zhangjie520.github.io/clarabel/demo/)

**`clarabel.mbt`** (`v0.11.1`, Apache-2.0) is a **100% pure-MoonBit, zero-FFI** convex conic interior-point solver (`LP · QP · SOCP · Exp · Power · GenPower · Chordal SDP`) with publicly documented numerical boundaries, compiling from one codebase to **`wasm`**, **`wasm-gc`**, **`js`**, and **`native`**. Ported from [**Clarabel.rs v0.11.1**](https://github.com/oxfordcontrol/Clarabel.rs), it extends the upstream engine with arbitrary-dimensional **`GenPowerCone` Rank-(3,3) primal-dual scaling + exact $O(d)$ 3rd-order correction** and ships all 7 cones offline in WebAssembly.

### 30-Second Overview: Capabilities, Algorithmic Contribution & Honest Boundaries

- **Full 7-Cone Pure-MoonBit Solver & 5 Turnkey Scenarios**: Solves sparse LP, QP, SOCP, Exponential, Power, Generalized Power, and Semidefinite programs (Markowitz SOCP + frontier sweep, drone MPC QP, control-system Lyapunov stability LMI SDP, graph Max-Cut SDP, Cobb-Douglas `GenPowerCone`), with zero-dependency `.mps`/`.qps`/`.dat-s`/JSON parsers and a 1,000-step changing-parameter `ParametricSolver` stability check.
- **Arbitrary-Dimensional `GenPowerCone` Engine ([`GENPOW_ALGORITHM.md`](./GENPOW_ALGORITHM.md))**: Adds $M_z$-normalized barrier + sparse Rank-(3,3) Dahl-Andersen primal-dual scaling + exact $O(d)$ Rank-2 Woodbury 3rd-order correction — audited across **100 test points against a 50-digit independent dense oracle** (`100/100` $H_{\text{PD}} \succ 0$, `10^-16..10^-11` interior/skewed/extreme-scale accuracy).
  - **4 Real-Data Applications (`examples/genpow_apps/`)**: **`4/4` `STRICT_PASS` & `4/4` `DIMACS ≤ 1e-8`** vs upstream Rust `v0.11.1` Default **`1/4`** and BestFixed **`2/4`** (`app_cd50_bea_sectors` & `app_struct_gp40_sizing` move from Rust `FAIL` to `2.73e-9` / `6.86e-9` `STRICT_PASS`).
  - **Pre-Registered Blind 100 (`0b8d623` → `seed=20270601`, `d2 ∩ dev = ∅`, automated Linux CI Rust artifact)**: **`88/90 (97.8%)` bounded `BOTH_1E6`** (**`82/90` at strict `DIMACS ≤ 1e-8`**) + `8/10` strict `PRIMAL_RAY_PASS` (`+2` certified `DUAL_RAY_PASS` = `96/100` strict task pass) vs same-solver `B_norm_only 51/90` (`45/90` at `1e-8`, $p=1.46\times 10^{-11}$) and 1× Rust `BestFixed 59/90` (`53/90` at `1e-8`, `+32.2 pp`, `0` panics, $p=2.98\times 10^{-8}$; `79.3%` of net gain concentrates in skewed-weight & multi-cone coupling buckets).
  - **500-Case Causal Ablation**: Raises pass rate **`85.0% → 98.2% (+13.2 pp)` vs original `A`** (`-41.6%` ms) and **`86.2% → 98.2% (+12.0 pp)` vs `B`/`C`** (`-32.3%` / `-29.7%` ms).
- **Zero-FFI Offline WebAssembly (`441.3 KB` raw · `179.2 KB` gz · `144.4 KB` Br, built with `moonc v1.0.0-rc3`)**: Runs all 7 cones (including pure-MoonBit SDP & Control Lyapunov LMI) plus custom `.mps`/`.qps`/`.dat-s`/JSON paste/drop solving offline in Chromium with `0` C/Fortran BLAS toolchains, and exports raw `(x, s, z)` certificates for offline audit via **`scripts/judge_audit.py`**.
- **60 Real Standard Files & Honest Limits ([`THIRD_PARTY_BENCHMARKS.md`](./THIRD_PARTY_BENCHMARKS.md), [`LIMITATIONS.md`](./LIMITATIONS.md))**: **`42/48` Core `KKT_PASS`** (`32/32` LP/QP `BOTH_PASS`, `10/16` SDPLIB `KKT` / **`5/16` SDPLIB `BOTH_PASS`**; `1.36×` Cold / `1.30×` Warm `n=20` single-threaded) vs Rust Best-of-Cfg `44/48` + **`9/12` Hard `PASS`**; hardened verifier achieves **`0/196` false `PASS`** + **`33/33` metamorphic checks** (including multi-coordinate redundant-row Farkas and componentwise backward error). Slower than native BLAS/LAPACK + supernodal `faer` Rust on dense/high-treewidth SDPs (`2.28×–3.85×`; on `arch0`, both MoonBit and Rust `qdldl` exceed 30 s while Rust `faer` passes in `9.75 s`; post-chordal dense block `dim > 256` triggers `SIZE_GUARD`).

[**Open Live Wasm Demo →**](https://zhangjie520.github.io/clarabel/demo/) · [**Architecture**](./ARCHITECTURE.md) · [**GenPow Math & 50-Digit Audit**](./GENPOW_ALGORITHM.md) · [**Retrospective & AI Disclosure**](./RETROSPECTIVE.md)

[![clarabel.mbt live WebAssembly GenPowerCone Reversal Lab, real .dat-s browser solve, and Drone MPC Farkas halt](./docs/demo/demo_preview.gif)](https://zhangjie520.github.io/clarabel/demo/)

### Quick Start (`moonc >= 1.0.0-rc3` — Checked by `moon test`)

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
    @clarabel.verify_solution(p, q[:], a, b[:], cones[:], solver.solution).is_strict_certified,
  )
}
```

### Single-Command Offline Judge Audit (Any Unseen `.mps` / `.qps` / `.dat-s` / `.json`)

```bash
# Solve any unseen file offline in pure-MoonBit Wasm & audit KKT_1E6 / DIMACS_1E8 / COMPONENTWISE / STRICT_PASS
python3 scripts/judge_audit.py --file examples/genpow_reversals/gp500_112_high_dim1_dim2_illcond.json

# Or audit any tampered / external (x, s, z) solution JSON directly
python3 scripts/judge_audit.py --verify-only path/to/problem.mps path/to/solution.json
```

**Deep-Dive Docs**: [**Pre-Registered Blind 100**](./PREREGISTRATION_BLIND_100.md) · [**60 Real Benchmarks**](./THIRD_PARTY_BENCHMARKS.md) · [**GenPow Ablation & Fuzz**](./FUZZ_VERIFICATION.md) · [**Certificate Spec (`v0.11.1`)**](./CERT_DEFINITION.md) · [**Wasm 4-Column Portability**](./BENCHMARKS.md) · [**66 Synthetic Scale**](./INDUSTRIAL_BENCHMARKS.md) · [**Changelog**](./CHANGELOG.md) · [**Release Checklist**](./RELEASE_CHECKLIST.md)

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

## Verification & Benchmark Summary (`v0.11.1`)

Verified across **3 OS (`ubuntu-latest`, `macos-latest`, `windows-latest`) × 4 targets (`wasm`, `wasm-gc`, `js`, `native`, debug + `--release`) = 12/12 CI green** on **`moonc v1.0.0-rc3`** + automated Linux CI Rust comparison artifact, **`137 / 137` tests passed** (incl. 1,000-step changing-parameter `ParametricSolver` stability check), **`91.7%` overall line coverage (`93.1%` core)**, solver core frozen at `6b54c32`, strictly single-threaded (`OPENBLAS_NUM_THREADS=1`, `RAYON_NUM_THREADS=1`):

| Verification Suite | Scope & Auditor | `clarabel.mbt v0.11.1` | Upstream `Clarabel.rs v0.11.1` | Report |
| :--- | :--- | :---: | :---: | :--- |
| **4 Real-Data `GenPow` Apps** | 50-sector BEA, 40-var GP, 60-asset CRRA, Group $L_{1.15}$ | **`4/4` `STRICT_PASS` (`4/4` `1e-8`)** | `1/4` Def · `2/4` BestFixed | [`GENPOW_ALGORITHM.md`](./GENPOW_ALGORITHM.md) |
| **Pre-Registered Blind `GenPow` (100)** | Commit `0b8d623` → `seed=20270601`, `d2 ∩ dev = ∅`, CI artifact | **`88/90` `BOTH_1E6` (`82/90` `1e-8`)** + `8/10` strict `PRIMAL_RAY` (`96/100`) | `52/90` Def · **`59/90`** BestFixed (`53/90` `1e-8`, $p=2.98\times 10^{-8}$) | [`PREREGISTRATION_BLIND_100.md`](./PREREGISTRATION_BLIND_100.md) |
| **5-Way Causal Ablation `GenPow` (500)** | Same solver `A→B→C→D→E` + 50-digit 100-pt operator audit | **`491/500` (`+13.2 pp` vs `A`, `+12.0 pp` vs `B`/`C`, `-41.6%` ms)** | `425/500` Def (`19` panic) · **`447/500`** BestFixed | [`FUZZ_VERIFICATION.md`](./FUZZ_VERIFICATION.md) |
| **48 Core Real Standard Files** | 16 Netlib + 16 MM QP + 16 SDPLIB (`n=5` Cold / `n=20` Warm) | **`42/48` `KKT`** (`32/32` LP/QP `BOTH`, `5/16` SDP `BOTH`, `1.36×` / `1.30×`) | `40/48` Def · **`44/48`** Best-of-Cfg | [`THIRD_PARTY_BENCHMARKS.md`](./THIRD_PARTY_BENCHMARKS.md) |
| **12 Hard / Large Real Files** *(30 s cap)* | `pilot87`, `AUG2D`, `theta1`, `maxG11` (`800×800`), `arch0`, `theta6`, `maxG51` | **`9/12` `PASS`** · `1` `TIMEOUT` (`arch0`*) · `2` `SIZE_GUARD` | `10/12` `PASS` (`faer`) · `2` `TIMEOUT` | [`THIRD_PARTY_BENCHMARKS.md`](./THIRD_PARTY_BENCHMARKS.md) |
| **Hardened Verifier & Fuzzing** | `196` fake certs + `33` metamorphic + `3,000` diff + `10,002` malformed | **`0/196` false `PASS`** · `33/33` metamorphic · `2,998/3,000` · `0` crashes | Multi-coord Farkas + componentwise `eta_p`/`eta_d` + 50-digit audit | [`CERT_DEFINITION.md`](./CERT_DEFINITION.md) |

> *Note on `arch0`: Single-threaded Rust `Clarabel.rs` using simplicial `qdldl` also exceeds the 30 s cap (`3,158 ms / 2 iters` vs MoonBit `5,669 ms / 2 iters`); Rust's `9.75 s` solve uses its supernodal BLAS-3 `faer` backend (`817 ms / 2 iters`).

---

## Reproducible Verification Commands

```bash
# 0-warning check, all 137 tests (incl. Quick Start doctest & 1,000-step parametric stability), & 5-scenario CLI
moon check --deny-warn --target all && moon test --target all --release && moon run cmd/main

# Run 196 adversarial attacks + 33 metamorphic checks, 50-digit GenPow oracle audit, & doc consistency auditor
python3 scripts/test_verifier_adversarial.py
python3 scripts/audit_genpow_high_precision.py
python3 scripts/check_docs_consistency.py

# Reproduce timestamped pre-registered Blind 100 vs Rust Clarabel.rs v0.11.1 (~12s) & 60 real files
python3 scripts/run_prereg_blind_100.py --seed 20270601
python3 scripts/run_hard_suite_12.py && python3 scripts/run_third_party_suite.py
```

<details>
<summary><strong>More Examples: Builder, 5 Turnkey Scenarios, Parametric Solver, Parsers & Test Breakdown</strong></summary>

- **Sparse Builders & Diagnostics**: `CscBuilder`, `ProblemBuilder`, `validate_problem` (`builder.mbt`), componentwise + multi-coordinate Farkas verifier `verify_solution` (`diagnostics.mbt`).
- **5 Turnkey Real-World Scenarios (`scenarios.mbt`, `moon run cmd/main`)**:
  1. `solve_markowitz_portfolio` + `sweep_markowitz_frontier` (SOCP + Parametric Frontier)
  2. `solve_max_entropy_distribution` & `solve_logistic_regression` (`ExponentialConeT`)
  3. `solve_max_cut_sdp` (Goemans-Williamson `PSDTriangleConeT`)
  4. `solve_cobb_douglas_allocation` (`GenPowerConeT`)
  5. `solve_lyapunov_lmi` / `build_lyapunov_lmi_problem` (Control-System Continuous-Time Lyapunov Stability LMI `2×PSDTriangleConeT`, returning certified $P \succ 0$ + decay-rate bound or certified Farkas instability proof)
- **Parametric Solving & File Parsers**: `ParametricSolver::new` / `solve_batch` (`parametric.mbt`), `parse_mps` (`mps_parser.mbt`), `parse_sdpa` (`sdpa_parser.mbt`), `parse_json_problem` / `DefaultSolver::to_json_str` (`json_io.mbt`).
- **Ecosystem Templates**: TypeScript declarations ([`docs/demo/clarabel.d.ts`](./docs/demo/clarabel.d.ts)), Node.js ESM demo ([`examples/js-esm/`](./examples/js-esm/)), isolated `mooncakes.io` consumer template ([`examples/mooncakes-consumer/`](./examples/mooncakes-consumer/)).
- **137-Test Suite (`91.7%` Overall / `93.1%` Core Coverage)**: 6 white-box kernel tests + 43 Clarabel.rs suites + 27 Rust Golden suites + 5 Chordal + 3 GenPow oracle/ablation + 4 industrial oracle + 5 Builder + 4 Diagnostics (incl. multi-coordinate Farkas & componentwise attacks) + 5 Scenarios (incl. Lyapunov LMI stable & Farkas unstable) + 5 Parametric (incl. 1,000-step changing-parameter stability vs fresh cold solves) + 9 MPS/SDPA + 18 stress/hardening + 2 executable package tests + 1 compiled `README.mbt.md` doctest.

</details>

---

## Upstream Attribution & License

- **License**: [Apache-2.0](./LICENSE)
- **Upstream Source**: Pure-MoonBit port of [`oxfordcontrol/Clarabel.rs`](https://github.com/oxfordcontrol/Clarabel.rs) (`v0.11.1`, Paul Goulart & Oxford Control Group, Apache-2.0). See [`NOTICE`](./NOTICE).
