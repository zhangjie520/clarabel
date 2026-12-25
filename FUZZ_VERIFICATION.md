# GenPowerCone Algorithmic Breakthrough, 3,000-Case Differential & 10,002-Case Malformed Fuzz Report (`clarabel.mbt v0.8.0`)

> **Deterministic, 1-command reproducible verification (`seed = 20261226`)** across three independent testbeds:
> 1. **500-Case Hard High-Dim `GenPowerCone` Benchmark** comparing `clarabel.mbt v0.8.0` (**DEFAULT**) against upstream Rust **`Clarabel.rs v0.11.1`** (**DEFAULT** AND **BEST-OF-4 TUNED**) — externally audited via [`scripts/external_kkt_verifier.py`](./scripts/external_kkt_verifier.py) (`Clarabel max_rel` + `DIMACS 2-norm`).
> 2. **3,000-Case All-7-Cone Differential Fuzz** head-to-head against Rust `Clarabel.rs v0.11.1` (with 64-bit matrix checksum parity on every instance).
> 3. **10,002 Malformed `.mps`/`.qps`/`.dat-s`/JSON Parser Mutations** (`0` panics, `0` silent false `Solved`).
>
> Reproduce locally:
> ```bash
> python3 scripts/run_genpow_500_benchmark.py --export-showcase   # ~14s: 500 hard GenPowerCone cases + 6 JSON reversals
> python3 scripts/run_differential_fuzz.py --write-md             # ~20s: 3,000 differential + 10,002 malformed mutations
> ```

---

## 1. Original Algorithmic Breakthrough: `GenPowerCone` Dahl-Andersen Primal-Dual Scaling + Exact $O(d)$ 3rd-Order Mehrotra Correction

Upstream Rust **`Clarabel.rs v0.11.1`** (`src/solver/core/cones/genpowcone.rs:206, 339`) leaves both `GenPowerCone` primal-dual scaling (`allows_primal_dual_scaling() = false`) and 3rd-order Mehrotra correction (`unimplemented!()`) unimplemented — falling back to dual-only scaling (`Hs = μ H*(z)`) — and computes unnormalized $\phi = \prod_i (z_i / \alpha_i)^{2\alpha_i}$, which triggers `assertion failed: ζ > T::zero()` panics at `genpowcone.rs:370` on skewed high-dimensional cones.

In `v0.8.0`, **`clarabel.mbt`** (`cones.mbt`, `kkt.mbt`) implements three original algorithmic improvements for arbitrary-dimensional `GenPowerCone` ($d_1 + d_2$):
1. **Scale-Normalized Barrier Arithmetic ($M_z = \exp(\sum_i \alpha_i \ln(z_i/\alpha_i))$ so $\hat{\phi} \equiv 1$)**: Eliminates `powf` overflow/underflow and upstream `assert!(ζ > 0)` panics across $\|z\| \in [10^{-290}, 10^{+290}]$; tightens `newton_raphson_genpowcone` tolerance to `1e-13` (improving Legendre duality $\|\nabla f^*(-g(s)) + s\|$ from `9.9e-10` to `5.55e-16`).
2. **Sparse Rank-(3,3) Strictly Quasi-Definite Dahl-Andersen Primal-Dual Scaling ($H_{\text{PD}}$)**: Satisfies BOTH exact secant identities $H_{\text{PD}} z = s$ and $H_{\text{PD}} g(s) = g^*(z)$ with $H_{\text{PD}} \succ 0$. Diagonalizes the $\le 6$D rank perturbation in the $(\mu D)^{-1/2}$ metric in $O(d)$ via 2-pass Modified Gram-Schmidt + pre-allocated $6 \times 6$ cyclic Jacobi (`dsigns = [-1, -1, -1, +1, +1, +1]`), guaranteeing Vanderbei quasi-definiteness (`1 + λ_min > 1e-4`) under every AMD ordering with zero dense $d \times d$ matrices and zero per-iteration heap allocations.
3. **Exact $O(d_1 + d_2)$ 3rd-Order Mehrotra Correction ($\eta = \frac{1}{2} D^3 f^*(z)[H^*(z)^{-1}\Delta s_{\text{aff}}, \Delta z_{\text{aff}}]$)**: Exploits the exact Rank-2 Woodbury structure of $H^*(\hat{z})$ and diagonal/rank-1 structure of $H_\psi, D^3\psi$ in $O(d)$ flops; active under `PrimalDual` scaling with automatic dual-scaling fallback if needed.

### 1.1 500-Case Hard High-Dim `GenPowerCone` Benchmark (`seed = 20261226`, `d2 ∈ [8, 16]`, `α_min ∈ [0.0015, 0.03]`, ill-conditioned scales)

Every instance is audited by our zero-MoonBit-import verifier (`scripts/external_kkt_verifier.py`). Upstream Rust `Clarabel.rs v0.11.1` is tested under BOTH **DEFAULT** and **BEST-OF-4 TUNED** (`default`, `max_iter=500`, `static_regularization_constant=1e-7`, `max_step_fraction=0.95 & max_iter=500`):

| Solver & Configuration | External `PASS` (`≤ 1e-6`) | `REDUCED` | `FAIL` (Stall / NumErr) | Process `PANIC` (`ζ > 0`) | Avg Iters *(419 mutual `PASS`)* |
| :--- | :---: | :---: | :---: | :---: | :---: |
| **`clarabel.mbt v0.8.0` (DEFAULT)** | **`491 / 500` (`98.2%`)** | `3` | `6` *(4 InsuffProg, 2 NumErr)* | **`0`** | **`12.93`** **(`-24.5%`)** |
| **Rust `Clarabel.rs v0.11.1` (DEFAULT)** | `425 / 500` (`85.0%`) | `19` | `37` *(34 InsuffProg, 3 Almost)* | `19` | `17.13` |
| **Rust `Clarabel.rs v0.11.1` (BEST-OF-4 TUNED)** | `456 / 500` (`91.2%`) | `32` | `7` *(6 InsuffProg, 1 Almost)* | `5` | — |

- **Head-to-Head Net Gain vs Rust BEST-OF-4 TUNED**: `clarabel.mbt` (DEFAULT) achieves `PASS` on **42 cases** where Rust BEST-OF-4 fails or degrades (`11` `FAIL` = `6` non-panic stalls + `5` `ζ <= 0` panics, plus `31` `REDUCED`), while Rust BEST-OF-4 passes on **7 cases** where `clarabel.mbt` returns `REDUCED` (`3`) or `FAIL` (`4`) — a net **`+35` `PASS`** gain over tuned Rust (**`+66` `PASS`** over default Rust), zero panics, and **`24.5%` fewer interior-point iterations** on mutually solved problems.
- **Honest Failure Disclosure (`clarabel.mbt` 9 non-`PASS` cases)**: 4 `InsufficientProgress` (`gp500_172`, `gp500_182`, `gp500_257`, `gp500_330`), 2 `NumericalError` (`gp500_132`, `gp500_379`), and 3 `AlmostSolved` / `REDUCED` (`gp500_315`, `gp500_462`, `gp500_466`). All 500 rows are exported to CSV by `scripts/run_genpow_500_benchmark.py`.

### 1.2 Six Named Reproducible Showcase Reversals (`examples/genpow_reversals/*.json`)

Standalone Clarabel JSON problem files are committed in [`examples/genpow_reversals/`](./examples/genpow_reversals/) so any reviewer can verify them independently in both MoonBit and Rust:

| Reproducible Fixture (`examples/genpow_reversals/`) | Cone `(d1, d2, α_min)` | `clarabel.mbt v0.8.0` (DEFAULT) | `mbt` DIMACS / Clarabel Rel | Upstream Rust `Clarabel.rs v0.11.1` (BEST-OF-4 TUNED) |
| :--- | :---: | :---: | :---: | :--- |
| [`gp500_112_high_dim1_dim2_illcond.json`](./examples/genpow_reversals/gp500_112_high_dim1_dim2_illcond.json) | `(10, 14, 0.0015)` | **`Solved (16 it)` · `PASS`** | `6.60e-09` / `7.96e-09` | `InsufficientProgress (129 it)` · `FAIL` (`cl_rel = 1.11e-01`) |
| [`gp500_422_high_dim1_dim2_illcond.json`](./examples/genpow_reversals/gp500_422_high_dim1_dim2_illcond.json) | `(7, 10, 0.0015)` | **`Solved (17 it)` · `PASS`** | `7.15e-09` / `9.59e-09` | `InsufficientProgress (82 it)` · `FAIL` (`cl_rel = 1.04e-01`) |
| [`gp500_012_high_dim1_dim2_illcond.json`](./examples/genpow_reversals/gp500_012_high_dim1_dim2_illcond.json) | `(8, 13, 0.0138)` | **`Solved (17 it)` · `PASS`** | `1.16e-08` / `1.07e-08` | `InsufficientProgress (80 it)` · `FAIL` (`cl_rel = 3.92e-03`) |
| [`gp500_077_high_dim1_dim2_illcond.json`](./examples/genpow_reversals/gp500_077_high_dim1_dim2_illcond.json) | `(11, 16, 0.0015)` | **`Solved (18 it)` · `PASS`** | `1.04e-08` / `1.11e-08` | `AlmostSolved (103 it)` · `FAIL` (`cl_rel = 1.19e-04`) |
| [`gp500_122_high_dim1_dim2_illcond.json`](./examples/genpow_reversals/gp500_122_high_dim1_dim2_illcond.json) | `(11, 16, 0.0015)` | **`Solved (16 it)` · `PASS`** | `3.53e-09` / `3.53e-09` | **`PANIC`** (`genpowcone.rs:370: assertion failed: ζ > T::zero()`) |
| [`gp500_192_high_dim1_dim2_illcond.json`](./examples/genpow_reversals/gp500_192_high_dim1_dim2_illcond.json) | `(6, 16, 0.0015)` | **`Solved (15 it)` · `PASS`** | `6.67e-09` / `6.17e-09` | **`PANIC`** (`genpowcone.rs:370: assertion failed: ζ > T::zero()`) |

---

## 2. 3,000-Case All-7-Cone Differential Fuzz Summary (`seed = 20261226`)

| Fuzz Campaign | Cases | Key Result |
| :--- | :-: | :--- |
| **All-7-Cone Differential vs `Clarabel.rs v0.11.1`** | **3,000** | Exact status match: **`2,996 / 3,000` (`99.87%`)** · Equivalent status match: **`3,000 / 3,000` (`100.00%`)** · `verify_solution` certified: **`2,998 / 3,000` (`99.93%`)** |
| **`genpow_high_dim2` Bucket (`v0.7.0` → `v0.8.0`)** | **350** | **`350 / 350` `Solved` & Certified (`0` `InsufficientProgress`, avg `11.63` iters)** vs Rust `347/350` `Solved` (`3` `AlmostSolved`, avg `13.33` iters) — upgraded from `346/350` in `v0.7.0`! |
| **Objective Parity `|Δobj| / max(1, |obj|)`** *(2,800 feasible)* | **2,800** | **p50 = `5.08e-15`** · **p95 = `3.05e-09`** · **p99 = `6.59e-09`** · **max = `5.25e-05`** *(down from `8.47e-03` in `v0.7.0`)* |
| **Residual Distribution (`max(r_p_rel, r_d_rel)`)** | **3,000** | **p50 = `5.86e-10`** · **p95 = `7.82e-09`** · **p99 = `3.41e-07`** |
| **Malformed Input Fuzz (MPS/QPS + SDPA + JSON)** | **10,002** | **`0` panics/aborts** · **`0` silent false `Solved`** · `8,909` explicitly rejected (`BadInputData`/`JsonError`) · `899` valid mutations solved & certified |
| **Wall-Clock Runtime** | **13,002** | MoonBit Native (`--release`): `10.7 s` (3,000 solves + 10,002 fuzz mutations) · Rust `Clarabel.rs`: `1.5 s` (3,000 solves) |

### Per-Bucket Breakdown (3,000 Random All-7-Cone Problems)

| Bucket | Cases | Exact Status Parity | Equiv Parity | Certified (`1e-6`) | `|Δobj|` p50 | `|Δobj|` p99 | Exact Iter Match | Iter `|Δ|` p95 |
| :--- | :-: | :-: | :-: | :-: | :---: | :---: | :-: | :-: |
| `lp_scaled_rankdef` | 500 | **499/500** | **500/500** | 499/500 | `1.11e-15` | `9.89e-09` | 498/500 (99.6%) | `≤ 0` |
| `qp_convex_illcond` | 500 | **500/500** | **500/500** | 500/500 | `1.14e-15` | `8.87e-13` | 500/500 (100.0%) | `≤ 0` |
| `socp_dense_sparse` | 450 | **450/450** | **450/450** | 450/450 | `5.08e-16` | `4.22e-11` | 448/450 (99.6%) | `≤ 0` |
| `exp_cone_boundary` | 400 | **400/400** | **400/400** | 400/400 | `3.57e-11` | `5.89e-09` | 323/400 (80.8%) | `≤ 1` |
| `pow_cone_extreme` | 400 | **400/400** | **400/400** | 399/400 | `2.85e-12` | `6.13e-09` | 346/400 (86.5%) | `≤ 1` |
| **`genpow_high_dim2`** *(v0.8.0 PD+3rd)* | **350** | **347/350** | **350/350** | **350/350** | `1.41e-09` | `9.85e-09` | `15/350` *(fewer iters!)* | `≤ 5` |
| `psd_sdp_blocks` | 200 | **200/200** | **200/200** | 200/200 | `6.31e-14` | `5.92e-10` | 199/200 (99.5%) | `≤ 0` |
| `primal_infeasible` | 100 | **100/100** | **100/100** | 100/100 | — | — | 100/100 (100.0%) | `≤ 0` |
| `dual_infeasible` | 100 | **100/100** | **100/100** | 100/100 | — | — | 100/100 (100.0%) | `≤ 0` |

### Complete Discrepancy Log (100% Attributed — Zero Hidden Cases)

Total status-string differences across 3,000 cases: **4** (in all 4 cases, `clarabel.mbt` reached `Solved` while Rust stopped at `AlmostSolved`):

| Case ID | Bucket | `mbt` Status(It) | `Rust` Status(It) | `rel |Δobj|` | `mbt` Cert | Root Cause |
| :--- | :--- | :---: | :---: | :---: | :---: | :--- |
| `lp_scaled_rankdef_425` | `lp_scaled_rankdef` | `Solved(14)` | `AlmostSolved(8)` | `5.25e-05` | `False` | Full-tol vs reduced-tol stopping boundary on ill-scaled rank-deficient LP |
| `genpow_high_dim2_75` | `genpow_high_dim2` | **`Solved(15)`** | `AlmostSolved(26)` | `3.09e-09` | **`True`** | `v0.8.0` Primal-Dual + 3rd-order converges cleanly in 15 iters vs Rust dual-only 26 iters |
| `genpow_high_dim2_77` | `genpow_high_dim2` | **`Solved(14)`** | `AlmostSolved(31)` | `5.74e-09` | **`True`** | `v0.8.0` Primal-Dual + 3rd-order converges cleanly in 14 iters vs Rust dual-only 31 iters |
| `genpow_high_dim2_316` | `genpow_high_dim2` | **`Solved(12)`** | `AlmostSolved(13)` | `2.64e-09` | **`True`** | `v0.8.0` Primal-Dual + 3rd-order converges cleanly to `Solved` |

---

## 3. Malformed Parser Fuzz Breakdown (10,002 Mutated Real Files)

- **Seeds mutated**: Unmodified Netlib `afiro.mps` & `forplan.mps` (IBM fixed-column spaces), Maros-Mészáros `HS35.qps`, SDPLIB `truss1.dat-s` & `control1.dat-s`, and canonical Clarabel JSON.
- **Mutation operators**: Random prefix/suffix truncation, dropped line/field slices, injected `NaN`/`Inf`/`1e999` tokens, duplicate/corrupt row & column tokens with embedded spaces, and random ASCII byte corruption.
- **Outcome**: **`10,002` mutated inputs → `0` panics/aborts, `0` silent false `Solved` solutions**, `8,909` cleanly rejected via `SolverError::BadInputData`/`JsonError`, `899` surviving valid perturbations solved and verified, `194` perturbed infeasible/unbounded inputs correctly flagged non-optimal.
- **Real Bugs Caught & Fixed**:
  1. **Malformed JSON CSC Panic (`json_io.mbt`)**: Added complete CSC dimension, `colptr` monotonicity/endpoint, `rowval` bounds, and finiteness validation before `CscMatrix::new` (0 panics across 10,002 mutations; regression-tested in `stress_test.mbt`).
  2. **Oversized Post-Chordal PSD Block `Int32` Overflow (`solver.mbt`, caught by Suite D SDPLIB `maxG51`)**: Guarded post-chordal PSD blocks with `dim > 256` against 32-bit `Int` overflow in `bm * bm` (occurring at `dim >= 305`, e.g., `maxG51`'s `361×361` clique), returning clean `SolverError::BadInputData` instead of `SIGABRT` (regression-tested in `stress_test.mbt`).
