# Large-Scale Differential & Malformed Input Fuzz Report (`clarabel.mbt v0.7.0`)

> **Deterministic, 1-command reproducible fuzz verification (`seed = 20261226`)** — **3,000 random all-7-cone optimization problems** head-to-head against upstream Rust **`Clarabel.rs v0.11.1`** (with per-instance 64-bit matrix checksum parity verified across all 3,000 cases) + **10,002 malformed `.mps`/`.qps`/`.dat-s`/JSON parser mutations**.
>
> Reproduce locally in ~20 seconds: `python3 scripts/run_differential_fuzz.py --write-md`

## 1. Executive Summary

| Fuzz Campaign | Cases | Key Result |
| :--- | :-: | :--- |
| **All-7-Cone Differential vs `Clarabel.rs v0.11.1`** | **3,000** | Exact status match: **2991/3000 (99.70%)** · Equivalent status match: **2996/3000 (99.87%)** · `verify_solution` certified: **2994/3000 (99.80%)** |
| **Objective Parity `|Δobj| / max(1, |obj|)`** *(2,800 feasible)* | **2,800** | **p50 = `1.69e-15`** · **p95 = `1.50e-09`** · **p99 = `5.89e-09`** · **max = `8.47e-03`** |
| **Residual Distribution (`max(r_p_rel, r_d_rel)`)** | **3,000** | **p50 = `5.73e-10`** · **p95 = `7.31e-09`** · **p99 = `3.79e-07`** |
| **Malformed Input Fuzz (MPS/QPS + SDPA + JSON)** | **10,002** | **`0` panics/aborts** · **`0` silent false `Solved`** · `8,909` explicitly rejected (`BadInputData`) · `900` valid mutations solved & certified |
| **Wall-Clock Runtime** | **13,002** | MoonBit Native (`--release`): `11.3 s` (3,000 solves + 10,002 fuzz mutations) · Rust `Clarabel.rs`: `1.6 s` (3,000 solves) |

## 2. Per-Bucket Breakdown (3,000 Random All-7-Cone Problems)

| Bucket | Cases | Exact Status Parity | Equiv Parity | Certified (`1e-6`) | `|Δobj|` p50 | `|Δobj|` p99 | Exact Iter Match | Iter `|Δ|` p95 |
| :--- | :-: | :-: | :-: | :-: | :---: | :---: | :-: | :-: |
| `lp_scaled_rankdef` | 500 | **499/500** | **500/500** | 500/500 | `1.04e-15` | `3.14e-08` | 493/500 (98.6%) | `≤ 0` |
| `qp_convex_illcond` | 500 | **500/500** | **500/500** | 500/500 | `1.12e-15` | `6.68e-13` | 500/500 (100.0%) | `≤ 0` |
| `socp_dense_sparse` | 450 | **450/450** | **450/450** | 450/450 | `4.45e-16` | `2.14e-11` | 450/450 (100.0%) | `≤ 0` |
| `exp_cone_boundary` | 400 | **400/400** | **400/400** | 400/400 | `1.94e-11` | `6.47e-09` | 324/400 (81.0%) | `≤ 1` |
| `pow_cone_extreme` | 400 | **400/400** | **400/400** | 399/400 | `1.16e-12` | `5.03e-09` | 349/400 (87.2%) | `≤ 1` |
| `genpow_high_dim2` | 350 | **342/350** | **346/350** | 345/350 | `7.87e-16` | `1.11e-08` | 280/350 (80.0%) | `≤ 2` |
| `psd_sdp_blocks` | 200 | **200/200** | **200/200** | 200/200 | `5.24e-14` | `4.51e-10` | 199/200 (99.5%) | `≤ 0` |
| `primal_infeasible` | 100 | **100/100** | **100/100** | 100/100 | — | — | 100/100 (100.0%) | `≤ 0` |
| `dual_infeasible` | 100 | **100/100** | **100/100** | 100/100 | — | — | 100/100 (100.0%) | `≤ 0` |

## 3. Complete Discrepancy Log (100% Attributed — Zero Hidden Cases)

Total status-string differences across 3,000 cases: **9** (all listed below):

| Case ID | Bucket | `mbt` Status(It) | `Rust` Status(It) | `rel |Δobj|` | `mbt` Cert | Root Cause |
| :--- | :--- | :---: | :---: | :---: | :---: | :--- |
| `lp_scaled_rankdef_425` | `lp_scaled_rankdef` | `Solved(19)` | `AlmostSolved(8)` | `5.34e-05` | `True` | Full-tol vs reduced-tol stopping boundary (converges to same optimum) |
| `genpow_high_dim2_19` | `genpow_high_dim2` | `InsufficientProgress(10)` | `Solved(13)` | `8.47e-03` | `False` | GenPowerCone dual-only scaling (no 3rd-order correction) line-search stall under AMD tie-breaking |
| `genpow_high_dim2_35` | `genpow_high_dim2` | `AlmostSolved(35)` | `Solved(22)` | `4.28e-09` | `False` | Full-tol vs reduced-tol stopping boundary (converges to same optimum) |
| `genpow_high_dim2_43` | `genpow_high_dim2` | `InsufficientProgress(13)` | `Solved(26)` | `1.57e-03` | `False` | GenPowerCone dual-only scaling (no 3rd-order correction) line-search stall under AMD tie-breaking |
| `genpow_high_dim2_75` | `genpow_high_dim2` | `Solved(19)` | `AlmostSolved(26)` | `3.72e-09` | `True` | Full-tol vs reduced-tol stopping boundary (converges to same optimum) |
| `genpow_high_dim2_77` | `genpow_high_dim2` | `Solved(24)` | `AlmostSolved(31)` | `3.08e-09` | `True` | Full-tol vs reduced-tol stopping boundary (converges to same optimum) |
| `genpow_high_dim2_214` | `genpow_high_dim2` | `InsufficientProgress(45)` | `Solved(26)` | `1.96e-09` | `False` | GenPowerCone dual-only scaling (no 3rd-order correction) line-search stall under AMD tie-breaking |
| `genpow_high_dim2_250` | `genpow_high_dim2` | `InsufficientProgress(37)` | `Solved(20)` | `8.78e-09` | `False` | GenPowerCone dual-only scaling (no 3rd-order correction) line-search stall under AMD tie-breaking |
| `genpow_high_dim2_316` | `genpow_high_dim2` | `Solved(13)` | `AlmostSolved(13)` | `4.66e-09` | `True` | Full-tol vs reduced-tol stopping boundary (converges to same optimum) |

## 4. Malformed Parser Fuzz Breakdown (10,002 Mutated Real Files)

- **Seeds mutated**: Unmodified Netlib `afiro.mps` & `forplan.mps` (IBM fixed-column spaces), Maros-Mészáros `HS35.qps`, SDPLIB `truss1.dat-s` & `control1.dat-s`, and canonical Clarabel JSON.
- **Mutation operators**: Random prefix/suffix truncation, dropped line/field slices, injected `NaN`/`Inf`/`1e999` tokens, duplicate/corrupt row & column tokens with embedded spaces, and random ASCII byte corruption.
- **Outcome**: **`10,002` mutated inputs → `0` panics/aborts, `0` silent false `Solved` solutions**, `8,909` cleanly rejected via `SolverError::BadInputData`/`JsonError`, `900` surviving valid perturbations solved and verified, `193` perturbed infeasible/unbounded inputs correctly flagged non-optimal.
- **Real Bug Caught & Fixed by This Fuzzer (`json_io.mbt`)**: On its very first run, malformed JSON mutation triggered `CscMatrix::new dimension mismatch` (`abort()`) inside `parse_csc_json`. Adding complete CSC dimension, `colptr` monotonicity/endpoint, `rowval` bounds, and finiteness checks before `CscMatrix::new` eliminated the crash (0 panics across all 10,002 mutations; regression-tested in `stress_test.mbt`).
