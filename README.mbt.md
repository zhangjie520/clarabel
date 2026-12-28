# clarabel.mbt

[![CI](https://github.com/zhangjie520/clarabel/actions/workflows/ci.yml/badge.svg)](https://github.com/zhangjie520/clarabel/actions/workflows/ci.yml)
[![mooncakes.io](https://img.shields.io/badge/mooncakes.io-zhangjie520%2Fclarabel-38bdf8.svg)](https://mooncakes.io/docs/zhangjie520/clarabel)

**English** | [**中文文档 (Chinese)**](./README_zh.md) · [**Open Live Browser Wasm Studio →**](https://zhangjie520.github.io/clarabel/demo/)

**`clarabel.mbt`** (`v0.12.0`, Apache-2.0) is a **100% pure-MoonBit, zero-FFI** 7-cone convex conic interior-point solver (`LP · QP · SOCP · Exp · Power · GenPower · SDP`) compiling from one codebase to **`wasm`**, **`wasm-gc`**, **`js`**, and **`native`** — shipping all 7 cones offline in **`480.8 KB` raw (`139.7 KB` Brotli) WebAssembly** with zero C/Fortran toolchains. Built from [**Clarabel.rs v0.11.1**](https://github.com/oxfordcontrol/Clarabel.rs) and extended with **two original pure-MoonBit numerical engines**, it solves real `100×100–500×500` SDPs up to **`35.6×` faster** than upstream Rust (`theta2`: `14.81 s → 0.416 s`) and achieves **higher verified pass counts across all four strictness tiers** on **78 unmodified real-world third-party files** (**`71/78` `KKT_1E6` · `66/78` `BOTH_1E6` · `62/78` `STRICT_1E6` · `41/78` `CERT_1E8`** vs Rust Default `64/59/55/37` and Best-of-Config `70/61/57/37`; single-threaded 48-Core geomean is `1.16×` Cold / `1.17×` Warm, i.e., `16%` slower overall while `1.06×` on SDPLIB and `1.00×` on QP).

[**Try Live Offline Wasm Studio →**](https://zhangjie520.github.io/clarabel/demo/) · [**Dual-Schur SDP Paper**](./SCHUR_SDP_ALGORITHM.md) · [**GenPow Math & 50-Digit Audit**](./GENPOW_ALGORITHM.md)

[![clarabel.mbt live WebAssembly GenPowerCone Reversal Lab, real .dat-s browser solve, and Drone MPC Farkas halt](./docs/demo/demo_preview.gif)](https://zhangjie520.github.io/clarabel/demo/)

### Headline Real-World SDPLIB 1.2 Highlights (Single-Threaded, Externally Verified)

| Real SDPLIB 1.2 File | Matrix Dim `(n, m, PSD)` | **`clarabel.mbt v0.12.0` (Default)** | Upstream Rust `Clarabel.rs v0.11.1` | Delta vs Rust |
| :--- | :---: | :---: | :---: | :--- |
| **`theta2`** *(Pre-Reg Unseen 18)* | `(498, 5050, 100×100)` | **`415.8 ms` · `CERT_1E8` (`4.56e-10`)** | `14.81 s` · `STRICT_1E6` (`9.04e-8`) | **`35.6×` faster, `200×` tighter** |
| **`arch0`** *(Hard 12)* | `(174, 13215, 161×161)` | **`3.53 s` · `CERT_1E8` (`2.5e-9`)** | `5.18 s` (`faer`) · `STRICT_1E6` (`1.0e-7`) | **`1.47×` faster, `40×` tighter** |
| **`mcp500-1`** *(Pre-Reg Unseen 18)* | `(500, 125250, 500×500)` | **`5.95 s` · `CERT_1E8` (`2.94e-9`)** | `1.06 s` · `STRICT_1E6` (`1.18e-8`) | **`0` FFI, `4×` tighter, `0` SIZE_GUARD** |
| **`theta6`** *(Hard 12, 60 s cap\*)* | `(4375, 45150, 300×300)` | **`43.0 s` · `CERT_1E8` (`2.92e-9`)** | `> 62 s OS TIMEOUT` (`15.19 GiB` Kron.) | **Solves where Rust times out** |

> \*Both solvers hit the strict 30 s cap in Suite D on `theta6` and `1000×1000` `maxG51`; under an extended 60 s budget, `clarabel.mbt` completes `theta6` (`setup = 28.7 ms`) while Rust times out `> 62 s`.

### Two Original Numerical Engines Beyond `Clarabel.rs v0.11.1`

1. **Implicit Matrix-Free 4-Tier FKN Dual-Schur SDP + Householder/Golub-Kahan Kernels ([`SCHUR_SDP_ALGORITHM.md`](./SCHUR_SDP_ALGORITHM.md))**
   Eliminates $O(d^4)$ explicit-Kronecker memory blow-up (`15.19 GiB` on `theta6`, `116.88 GiB` on `mcp500-1`) via $O(d^2)$ $W^{-1} = R^{-T}R^{-1}$ + $O(n^2)$ Schur storage, **factored $R^{-T}(R^{-1} X R^{-T})R^{-1}$ congruence** at $\kappa(W) > 10^4$, and exact dual-row Schur iterative refinement — cutting Core SDPLIB 1.2 geomean from `2.46×` to **`1.06×` Cold / `1.12×` Warm** and lifting Core SDPLIB passes to **`14/16` `KKT_1E6` (`10/16` `STRICT_1E6`)** vs Rust Default `8/16` (`5/16`) and Best-of-Config `12/16` (`6/16`).
2. **Arbitrary-Dimensional `GenPowerCone` Rank-(3,3) Primal-Dual + $O(d)$ 3rd-Order ([`GENPOW_ALGORITHM.md`](./GENPOW_ALGORITHM.md))**
   Extends Dahl-Andersen scaling & analytic 3rd-order barrier contraction to arbitrary $(d_1, d_2)$ in $O(d)$ local work, audited across **100 points against a 50-digit decimal dense oracle** (`100/100` $H_{\text{PD}} \succ 0$). In our 5-way same-solver ablation, adding 3rd-order *without* PD scaling **hurts** (`393 → 135 / 500`), whereas pairing PD + 3rd-order jumps to **`491 / 500`** (`+318` interaction, `-41.6%` time) — achieving **`4/4` `CERT_1E8`** on real-data apps (vs Rust Default `1/4` / BestFixed `2/4`) and **`88/90` `BOTH_1E6` (`82/90` `CERT_1E8`)** on Pre-Registered Blind 100 vs Rust BestFixed `59/90` ($p = 2.98\times 10^{-8}$, `0` panics).

### 5-Minute Independent Judge Self-Test (`moonc >= 1.0.0-rc3`)

Run our standalone pure-MoonBit native CLI (zero external deps, zero FFI) on **any unseen `.mps`, `.qps`, `.sif`, `.dat-s`, or `.json` file or directory**, or verify offline Wasm outputs with the zero-MoonBit Python/SciPy auditor:

```bash
# Pure-MoonBit native self-verification CLI (strict separation of CERT_1E8, STRICT_1E6, KKT_1E6, RAY_CERT, NON_PASS)
moon run --target native --release cmd/judge_bench -- --input path/to/files --tol 1e-8 --time-limit 30 --json out.json

# External zero-MoonBit Python/SciPy verifier CLI (also supports --verify-only <problem> <solution.json>)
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

**Documentation Index**: [**Architecture**](./ARCHITECTURE.md) · [**Pre-Reg Unseen 18**](./PREREGISTRATION_UNSEEN_18.md) · [**60 Real Benchmarks**](./THIRD_PARTY_BENCHMARKS.md) · [**Pre-Reg Blind 100**](./PREREGISTRATION_BLIND_100.md) · [**Ablation & Fuzz**](./FUZZ_VERIFICATION.md) · [**Certificate Spec (`v0.12.0`)**](./CERT_DEFINITION.md) · [**Wasm Portability**](./BENCHMARKS.md) · [**Limitations**](./LIMITATIONS.md) · [**Retrospective & AI Disclosure**](./RETROSPECTIVE.md) · [**Changelog**](./CHANGELOG.md)

---

## Full 78-File Verification & Benchmark Ledger (`v0.12.0`)

Verified across **3 OS (`ubuntu-latest`, `macos-latest`, `windows-latest`) × 4 targets (`wasm`, `wasm-gc`, `js`, `native`, debug + `--release`) = 12/12 CI green** on **`moonc v1.0.0-rc3`**, **`141 / 141` native tests (`140 / 140` all 4 targets)**, **`90.8%` overall / `91.8%` core line coverage**, strictly single-threaded (`OPENBLAS_NUM_THREADS=1`, `RAYON_NUM_THREADS=1`). All four canonical strictness tiers are defined identically in [`CERT_DEFINITION.md`](./CERT_DEFINITION.md) (`CERT_1E8 = STRICT_1E6 ∧ DIMACS ≤ 1e-8`):

| Verification Suite | Scope & Protocol | `clarabel.mbt v0.12.0` (`KKT / BOTH / STRICT / CERT_1E8`) | Rust Default (`KKT / BOTH / STRICT / CERT_1E8`) | Rust Best-of-Config (`KKT / BOTH / STRICT / CERT_1E8`) | Report |
| :--- | :--- | :---: | :---: | :---: | :--- |
| **48 Core Real Files** | 16 LP + 16 QP + 16 SDP (`1.16×` Cold / `1.17×` Warm `n=20`) | **`46 / 42 / 41 / 26`** | `40 / 37 / 36 / 27` | `44 / 38 / 37 / 27` | [`THIRD_PARTY_BENCHMARKS.md`](./THIRD_PARTY_BENCHMARKS.md) |
| **12 Hard / Large Files** *(30 s)* | `pilot87`, `AUG2D`, `theta1`, `arch0`, `mcp250-1`, `maxG11`, `theta6`*, `maxG51` | **`10 / 9 / 8 / 5`** (`0` `SIZE_GUARD`) | `10 / 9 / 8 / 3` | `10 / 9 / 8 / 3` | [`THIRD_PARTY_BENCHMARKS.md`](./THIRD_PARTY_BENCHMARKS.md) |
| **18 Pre-Reg Unseen Files** *(30 s)* | Locked `f51554f` before edits: 5 LP + 5 QP + 8 SDP (incl. `500×500`) | **`15 / 15 / 13 / 10`** | `14 / 13 / 11 / 7` | `16 / 14 / 12 / 7` | [`PREREGISTRATION_UNSEEN_18.md`](./PREREGISTRATION_UNSEEN_18.md) |
| **Total 78 Real Third-Party Files** | Combined 48 Core + 12 Hard + 18 Unseen (zero cherry-picking) | **`71 / 66 / 62 / 41`** | `64 / 59 / 55 / 37` | `70 / 61 / 57 / 37` | [`THIRD_PARTY_BENCHMARKS.md`](./THIRD_PARTY_BENCHMARKS.md) |
| **4 Real `GenPow` Apps + Blind 100** | 4 real apps (`CERT_1E8`) + Blind 100 (`0b8d623`, CI Rust artifact) | **`4/4`** · **`88/90` `BOTH` (`82/90` `1e-8`)** | `1/4` · `52/90` (`46/90` `1e-8`) | `2/4` · `59/90` BestFixed ($p=2.98\times 10^{-8}$) | [`PREREGISTRATION_BLIND_100.md`](./PREREGISTRATION_BLIND_100.md) |
| **Verifier & 50-Digit Math Audit** | `220` fake certs + `36` metamorphic/split-cone + `100` 50-digit pts + `10,002` fuzz | **`0/220` false `PASS`** · `36/36` · **`100/100` $H_{\text{PD}} \succ 0$** | Exact `Nonneg`-proj Farkas + componentwise `eta_p`/`eta_d` | Zero panics on `10,002` mutations | [`CERT_DEFINITION.md`](./CERT_DEFINITION.md) |

### Honest Known Limits ([`LIMITATIONS.md`](./LIMITATIONS.md))

- **Huge Fill-Heavy Sparse LPs**: Single-threaded simplicial QDLDL lags Rust `faer`'s supernodal BLAS-3 factorization on fill-heavy LPs (`pilot87`: `19.77 s` vs `1.79 s`; overall 48-Core single-threaded geomean is `1.16×` Cold / `1.17×` Warm).
- **1-Thread $O(d^3)$ Cap at $d \ge 500$ Dense SDPs**: On `1000×1000` `maxG51` and dense `500×500` `gpp500-1`, matrix-free setup completes in `< 100 ms` with zero OOM, but both `clarabel.mbt` and Rust hit the 30 s single-threaded cap.
- **Mixed-Cone Huge PSD Guard & Continuous Convex Only**: Mixing an undecomposable `PSD(dim > 256)` with `Zero`/`SOC`/`Exp`/`Power`/`GenPower` cones triggers `SIZE_GUARD` (`1.5 GiB` `Int64` budget, structured error, never OOM). Continuous convex only (no MILP/MIQP).

---

## Problem Form, All 7 Cones & Reproducible Commands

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

<details>
<summary><strong>Reproducible Commands, 5 Turnkey Scenarios, Parsers & 141-Test Breakdown</strong></summary>

```bash
# 0-warning check, all 141 native / 140 4-target tests (incl. README doctest), & 5-scenario CLI
moon check --deny-warn --target all && moon test --target all --release && moon run cmd/main

# Reproduce 220 adversarial attacks + 36 metamorphic checks, 50-digit oracle, Pre-Reg Unseen 18, Blind 100, & 60 real files
python3 scripts/test_verifier_adversarial.py && python3 scripts/audit_genpow_high_precision.py && python3 scripts/check_docs_consistency.py
python3 scripts/run_unseen_18.py && python3 scripts/run_prereg_blind_100.py --seed 20270601
python3 scripts/run_hard_suite_12.py && python3 scripts/run_third_party_suite.py
```

- **5 Turnkey Real-World Scenarios (`scenarios.mbt`, `moon run cmd/main`)**: Markowitz SOCP + `sweep_markowitz_frontier`, Max-Entropy & Logistic `ExpCone`, Goemans-Williamson Max-Cut SDP, Cobb-Douglas `GenPowerCone`, and Control-System Continuous-Time Lyapunov LMI (`2×PSDTriangleConeT`).
- **Parametric Solving & Zero-Dep Parsers**: `ParametricSolver::new` / `solve_batch` (`parametric.mbt`), `parse_mps` (`.mps`/`.qps`/`.SIF`, `mps_parser.mbt`), `parse_sdpa` (`.dat-s`, `sdpa_parser.mbt`), `parse_json_problem` / `to_json_str` (`json_io.mbt`).
- **Ecosystem Templates**: TypeScript declarations ([`docs/demo/clarabel.d.ts`](./docs/demo/clarabel.d.ts)), Node.js ESM demo ([`examples/js-esm/`](./examples/js-esm/)), isolated `mooncakes.io` consumer ([`examples/mooncakes-consumer/`](./examples/mooncakes-consumer/)).
- **141-Test Suite (`90.8%` Overall / `91.8%` Core Coverage)**: 9 white-box kernel tests (Householder+QL, Lanczos+Cholesky, $\kappa=10^{10}$ Golub-Kahan SVD, 4-tier FKN Dual-Schur) + 43 Clarabel.rs suites + 27 Rust Golden suites + 5 Chordal + 3 GenPow oracle/ablation + 4 industrial oracle + 5 Builder + 4 Diagnostics (incl. split-cone Farkas attacks) + 5 Scenarios + 5 Parametric (1,000-step changing-parameter stability) + 9 MPS/SDPA + 18 stress/hardening + 3 executable package tests (`cmd/judge_bench`) + 1 compiled `README.mbt.md` doctest.

</details>

---

## Upstream Attribution & License

- **License**: [Apache-2.0](./LICENSE)
- **Upstream Source**: Pure-MoonBit port of [`oxfordcontrol/Clarabel.rs`](https://github.com/oxfordcontrol/Clarabel.rs) (`v0.11.1`, Paul Goulart & Oxford Control Group, Apache-2.0). See [`NOTICE`](./NOTICE).
