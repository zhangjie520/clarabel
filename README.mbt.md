# clarabel.mbt

[![CI](https://github.com/zhangjie520/clarabel/actions/workflows/ci.yml/badge.svg)](https://github.com/zhangjie520/clarabel/actions/workflows/ci.yml)
[![mooncakes.io](https://img.shields.io/badge/mooncakes.io-zhangjie520%2Fclarabel-38bdf8.svg)](https://mooncakes.io/docs/zhangjie520/clarabel)

**English** | [**中文文档 (Chinese)**](./README_zh.md) · [**Live Browser Wasm Studio →**](https://zhangjie520.github.io/clarabel/demo/)

**`clarabel.mbt`** (`v0.12.0`, Apache-2.0) is a **100% pure-MoonBit, zero-FFI** convex conic interior-point solver (`LP · QP · SOCP · Exp · Power · GenPower · Chordal & Dual-Schur SDP`) compiling from one codebase to **`wasm`**, **`wasm-gc`**, **`js`**, and **`native`**. Ported from [**Clarabel.rs v0.11.1**](https://github.com/oxfordcontrol/Clarabel.rs), it extends the upstream engine with **two original pure-MoonBit numerical engines** — an **implicit matrix-free FKN Dual-Schur SDP solver** and an **arbitrary-dimensional `GenPowerCone` Rank-(3,3) primal-dual + $O(d)$ 3rd-order solver** — beating upstream Rust `Clarabel.rs v0.11.1` on **78 unmodified real-world third-party standard files** while shipping all 7 cones offline in **`478.2 KB` raw (`139.0 KB` Brotli) WebAssembly**.

### 30-Second Overview: Real-World Proof, Two Original Engines & Judge Self-Test

- **78 Unmodified Real-World Standard Files (`48` Core + `12` Hard + `18` Timestamped Pre-Registered Unseen Holdout, 30 s Single-Threaded Cap)**:
  - **`clarabel.mbt v0.12.0` (Default)** achieves **`71/78` `KKT_1E6` · `66/78` `BOTH_1E6` · `42/78` `STRICT 1e-8`** — outperforming upstream Rust `Clarabel.rs v0.11.1` **Default** (`64/78 · 59/78 · 38/78`) AND **Best-of-Config** (`70/78 · 61/78 · 39/78`) across all three strictness tiers, with **`0` `SIZE_GUARD` rejections** and **`1.16×` Cold / `1.17×` Warm (`n=20`)** single-threaded geomean on the 48 Core suite (`1.00×` Cold on Maros-Mészáros QP, **`1.06×` Cold / `1.12×` Warm on SDPLIB 1.2**).
  - **Pre-Registered Unseen 18 Holdout** ([`PREREGISTRATION_UNSEEN_18.md`](./PREREGISTRATION_UNSEEN_18.md), SHA256-locked at commit `f51554f` *before* solver edits): **`15/18` `BOTH_1E6` (`10/18` `STRICT 1e-8`)** vs Rust Default `13/18` (`7/18` `1e-8`) and Rust Best-of-Config `14/18` (`8/18` `1e-8`).
- **Engine 1 — Matrix-Free FKN Dual-Schur SDP + Householder/Golub-Kahan Kernels ([`SCHUR_SDP_ALGORITHM.md`](./SCHUR_SDP_ALGORITHM.md))**: Eliminates $O(d^4)$ explicit-Kronecker memory/overflow via $O(d^2)$ $W^{-1}$, factored $R^{-T}(R^{-1} X R^{-T})R^{-1}$ congruence, and exact Schur iterative refinement — solving `theta2` (`100×100`) **`35.6×` faster** (`415.8 ms` vs `14.81 s`, `4.56e-10`), `theta1` **`9.5×` faster** (`50.5 ms`), `arch0` (`161×161`) in **`3.53 s` (`2.5e-9`, `1.47×` faster & `40×` tighter than Rust `faer`)**, `control4` `24,600×` tighter, `mcp500-1` (`500×500`) in **`5.95 s` (`2.94e-9`)**, and **`theta6` (`300×300`, `m=45,150`) in `43.0 s` (`2.92e-9`) under 60 s** where upstream Rust hits `> 62 s` OS timeout.
- **Engine 2 — Arbitrary-Dimensional `GenPowerCone` Rank-(3,3) PD + $O(d)$ 3rd-Order ([`GENPOW_ALGORITHM.md`](./GENPOW_ALGORITHM.md))**: Audited across **100 points against a 50-digit decimal dense oracle** (`100/100` $H_{\text{PD}} \succ 0$); achieves **`4/4` `STRICT 1e-8`** on real-data apps vs Rust Default `1/4` / BestFixed `2/4`, and **`88/90` `BOTH_1E6` (`82/90` `1e-8`)** on Pre-Registered Blind 100 vs Rust BestFixed `59/90` ($p = 2.98\times 10^{-8}$, `0` panics).
- **Zero-FFI Offline WebAssembly (`478.2 KB` raw · `172.6 KB` gz · `139.0 KB` Br, `moonc v1.0.0-rc3`)**: Runs all 7 cones, MPS/QPS/SDPA/JSON paste-and-drop solving, 2D Drone MPC, Control Lyapunov LMI, and GenPow Reversal Lab offline in Chromium with `0` C/Fortran toolchains.
- **Honest Limits ([`LIMITATIONS.md`](./LIMITATIONS.md))**: Single-threaded simplicial QDLDL remains slower than Rust `faer` on very large sparse LPs (`pilot87`: `19.77 s` vs `1.79 s`); on `1000×1000` `maxG51` and dense `500×500` `gpp500-1`, both `clarabel.mbt` and Rust hit the 30 s wall-clock cap (matrix-free setup completes in `97 ms` without OOM).

[**Open Live Wasm Demo →**](https://zhangjie520.github.io/clarabel/demo/) · [**Dual-Schur SDP Paper**](./SCHUR_SDP_ALGORITHM.md) · [**GenPow Math & 50-Digit Audit**](./GENPOW_ALGORITHM.md) · [**Architecture**](./ARCHITECTURE.md)

[![clarabel.mbt live WebAssembly GenPowerCone Reversal Lab, real .dat-s browser solve, and Drone MPC Farkas halt](./docs/demo/demo_preview.gif)](https://zhangjie520.github.io/clarabel/demo/)

### 5-Minute Independent Judge Self-Test CLI (`moonc >= 1.0.0-rc3`)

Run `clarabel.mbt` directly on **any unseen `.mps`, `.qps`, `.sif`, `.dat-s`, or `.json` file or directory** — pure `moonbitlang/core`, zero FFI, strict separation of `PASS_STRICT` (`1e-8`), `PASS_1E6`, `KKT_ONLY_1E6`, `RAY_CERT`, and `NON_PASS`:

```bash
# Pure-MoonBit native self-verification CLI (zero external dependencies)
moon run --target native --release cmd/judge_bench -- --input path/to/files --tol 1e-8 --time-limit 30 --json out.json

# Or solve offline in Wasm & audit with the zero-MoonBit external Python/SciPy verifier
python3 scripts/judge_audit.py --file examples/genpow_reversals/gp500_112_high_dim1_dim2_illcond.json
```

### Quick Start (Checked by `moon test`)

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

**Deep-Dive Docs**: [**Pre-Registered Unseen 18**](./PREREGISTRATION_UNSEEN_18.md) · [**60 Real Benchmarks**](./THIRD_PARTY_BENCHMARKS.md) · [**Pre-Registered Blind 100 (`GenPow`)**](./PREREGISTRATION_BLIND_100.md) · [**GenPow Ablation & Fuzz**](./FUZZ_VERIFICATION.md) · [**Certificate Spec (`v0.12.0`)**](./CERT_DEFINITION.md) · [**Wasm Portability**](./BENCHMARKS.md) · [**Retrospective & AI Disclosure**](./RETROSPECTIVE.md) · [**Changelog**](./CHANGELOG.md)

---

## Problem Form & All 7 Supported Cones

$$
\min_{x,\, s} \; \tfrac{1}{2} x^T P x + q^T x \quad \text{s.t.} \quad A x + s = b, \quad s \in \mathcal{K} = \mathcal{K}_1 \times \cdots \times \mathcal{K}_k
$$

| Cone Type | MoonBit Constructor | Mathematical Definition | Backend / Capability |
| :--- | :--- | :--- | :--- |
| **Zero Cone** | `ZeroConeT(dim)` | $\{s \in \mathbb{R}^d : s = 0\}$ | Sparse QDLDL equality constraints |
| **Nonnegative Orthant** | `NonnegativeConeT(dim)` | $\{s \in \mathbb{R}^d : s \ge 0\}$ | LP, QP bounds, $L_1$, Dual-Schur coupling |
| **Second-Order Cone** | `SecondOrderConeT(dim)` | $\{(t, x) : \|x\|_2 \le t\}$ | Markowitz portfolios, SOCP, robust QCQP |
| **Exponential Cone** | `ExponentialConeT` | $\operatorname{cl}\{(x,y,z) : y e^{x/y} \le z,\, y > 0\}$ | Max-entropy, logistic regression, GP |
| **3D Power Cone** | `PowerConeT(alpha)` | $\{(x,y,z) : x^\alpha y^{1-\alpha} \ge \|z\|,\, x,y \ge 0\}$ | $p$-norm regression, fractional objectives |
| **Generalized Power Cone** | `GenPowerConeT(alpha, dim2)` | $\{(\mathbf{u}, \mathbf{w}) : \prod u_i^{\alpha_i} \ge \|\mathbf{w}\|_2,\, \mathbf{u} \ge 0\}$ | $M_z$-normalized + Rank-(3,3) PD + $O(d)$ 3rd-order |
| **Semidefinite (PSD)** | `PSDTriangleConeT(dim)` | $\{s \in \mathbb{R}^{d(d+1)/2} : \operatorname{mat}(s) \succeq 0\}$ | Auto-routed **Chordal DirectLDL** or **Matrix-Free FKN Dual-Schur** (`Int64` 1.5 GiB budget; `300×300–500×500` verified) |

---

## Verification & Benchmark Summary (`v0.12.0`)

Verified across **3 OS (`ubuntu-latest`, `macos-latest`, `windows-latest`) × 4 targets (`wasm`, `wasm-gc`, `js`, `native`, debug + `--release`) = 12/12 CI green** on **`moonc v1.0.0-rc3`**, **`141 / 141` native tests (`140 / 140` all 4 targets)**, **`89.7%` overall / `90.5%` core line coverage**, strictly single-threaded (`OPENBLAS_NUM_THREADS=1`, `RAYON_NUM_THREADS=1`):

| Verification Suite | Scope & Auditor | `clarabel.mbt v0.12.0` (Default) | Upstream `Clarabel.rs v0.11.1` | Report |
| :--- | :--- | :---: | :---: | :--- |
| **48 Core Real Standard Files** | 16 Netlib + 16 MM QP + 16 SDPLIB (`n=5` Cold / `n=20` Warm) | **`46/48` `KKT` · `42/48` `BOTH` · `27/48` `1e-8`** (`1.16×` / `1.17×`) | `40/48` Def (`37` BOTH) · `44/48` Best (`38` BOTH) | [`THIRD_PARTY_BENCHMARKS.md`](./THIRD_PARTY_BENCHMARKS.md) |
| **12 Hard / Large Real Files** *(30 s cap)* | `pilot87`, `AUG2D`, `theta1`, `arch0`, `mcp250-1`, `maxG11`, `theta6`*, `maxG51` | **`10/12` `KKT` · `9/12` `BOTH` · `5/12` `1e-8`** (`0` `SIZE_GUARD`) | `10/12` `KKT` · `9/12` `BOTH` · `3/12` `1e-8` | [`THIRD_PARTY_BENCHMARKS.md`](./THIRD_PARTY_BENCHMARKS.md) |
| **18 Pre-Registered Unseen Files** *(30 s cap)* | Locked `f51554f` before edits: 5 LP + 5 QP + 8 SDP (incl. `500×500`) | **`15/18` `KKT` · `15/18` `BOTH` · `10/18` `1e-8`** | `14/18` Def (`13` BOTH, `7` `1e-8`) · `16/18` Best (`14` BOTH, `8` `1e-8`) | [`PREREGISTRATION_UNSEEN_18.md`](./PREREGISTRATION_UNSEEN_18.md) |
| **Total 78 Real Third-Party Files** | Combined 48 Core + 12 Hard + 18 Unseen (zero cherry-picking) | **`71/78` `KKT` · `66/78` `BOTH` · `42/78` `1e-8`** | `64/78` Def (`59` BOTH, `38` `1e-8`) · `70/78` Best (`61` BOTH, `39` `1e-8`) | [`THIRD_PARTY_BENCHMARKS.md`](./THIRD_PARTY_BENCHMARKS.md) |
| **4 Real-Data `GenPow` Apps + Blind 100** | 4 real apps (`1e-8`) + Blind 100 (`0b8d623`, CI Rust artifact) | **`4/4` `1e-8`** · **`88/90` `BOTH` (`82/90` `1e-8`)** (`0` panic) | `1/4` Def / `2/4` Best · `59/90` BestFixed (`53/90` `1e-8`, $p=2.98\times 10^{-8}$) | [`PREREGISTRATION_BLIND_100.md`](./PREREGISTRATION_BLIND_100.md) |
| **Verifier Hardening & 50-Digit Audit** | `196` fake certs + `33` metamorphic + `100` 50-digit pts + `10,002` fuzz | **`0/196` false `PASS`** · `33/33` · **`100/100` $H_{\text{PD}} \succ 0$** · `0` crashes | Multi-coord Farkas + componentwise `eta_p`/`eta_d` | [`CERT_DEFINITION.md`](./CERT_DEFINITION.md) |

> *Under an extended `60 s` budget, `clarabel.mbt` solves `theta6` (`300×300`, `n=4,375`, `m=45,150`) to **`STRICT 1e-8` (`DIMACS = 2.92e-9`) in `43.0 s`** (`setup = 28.7 ms`), whereas single-threaded Rust `Clarabel.rs` hits OS timeout `> 62 s`.

---

## Reproducible Verification Commands

```bash
# 0-warning check, all 141 native / 140 4-target tests (incl. README doctest), & 5-scenario CLI
moon check --deny-warn --target all && moon test --target all --release && moon run cmd/main

# Run standalone judge CLI on any directory of .mps/.qps/.dat-s/.json files
moon run --target native --release cmd/judge_bench -- --input <dir> --tol 1e-8 --json out.json

# Reproduce 196 adversarial attacks, 50-digit oracle, Pre-Registered Unseen 18, Blind 100, & 60 real files
python3 scripts/test_verifier_adversarial.py && python3 scripts/audit_genpow_high_precision.py && python3 scripts/check_docs_consistency.py
python3 scripts/run_unseen_18.py && python3 scripts/run_prereg_blind_100.py --seed 20270601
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
  5. `solve_lyapunov_lmi` / `build_lyapunov_lmi_problem` (Control-System Continuous-Time Lyapunov Stability LMI `2×PSDTriangleConeT`)
- **Parametric Solving & File Parsers**: `ParametricSolver::new` / `solve_batch` (`parametric.mbt`), `parse_mps` (`mps_parser.mbt`), `parse_sdpa` (`sdpa_parser.mbt`), `parse_json_problem` / `DefaultSolver::to_json_str` (`json_io.mbt`).
- **Ecosystem Templates**: TypeScript declarations ([`docs/demo/clarabel.d.ts`](./docs/demo/clarabel.d.ts)), Node.js ESM demo ([`examples/js-esm/`](./examples/js-esm/)), isolated `mooncakes.io` consumer template ([`examples/mooncakes-consumer/`](./examples/mooncakes-consumer/)).
- **141-Test Suite (`89.7%` Overall / `90.5%` Core Coverage)**: 9 white-box kernel tests (incl. Householder+QL, Lanczos+Cholesky, $\kappa=10^{10}$ Golub-Kahan SVD, 4-tier FKN Dual-Schur) + 43 Clarabel.rs suites + 27 Rust Golden suites + 5 Chordal + 3 GenPow oracle/ablation + 4 industrial oracle + 5 Builder + 4 Diagnostics + 5 Scenarios + 5 Parametric (incl. 1,000-step changing-parameter stability) + 9 MPS/SDPA + 18 stress/hardening + 3 executable package tests (incl. `cmd/judge_bench`) + 1 compiled `README.mbt.md` doctest.

</details>

---

## Upstream Attribution & License

- **License**: [Apache-2.0](./LICENSE)
- **Upstream Source**: Pure-MoonBit port of [`oxfordcontrol/Clarabel.rs`](https://github.com/oxfordcontrol/Clarabel.rs) (`v0.11.1`, Paul Goulart & Oxford Control Group, Apache-2.0). See [`NOTICE`](./NOTICE).
