# Timestamped Pre-Registration Protocol & Unaltered Blind Results: 100-Case `GenPowerCone` Evaluation (`seed = 20270601`, `v0.12.0`)

> **Cryptographically Verifiable Pre-Registration Chain**:
> - **Frozen `GenPowerCone` Engine**: Commit `6b54c32` (`v0.9.0`; zero changes to `GenPowerCone` math, re-verified with identical `88/90` bounded & `8/10` + `2` infeasible results on `v0.12.0` core `92a8642`).
> - **Pre-Registration Commit (Pushed to GitHub BEFORE Execution)**: Commit `0b8d623` committed this protocol, fresh generator [`scripts/run_prereg_blind_100.py`](./scripts/run_prereg_blind_100.py), and Linux CI workflow [`.github/workflows/prereg_rust_comparison.yml`](./.github/workflows/prereg_rust_comparison.yml) before executing a single instance of `seed = 20270601`.
> - **Single Unaltered Execution**: Results below and full per-instance raw JSON ([`examples/prereg_blind_100/results_blind_100.json`](./examples/prereg_blind_100/results_blind_100.json)) come from running `seed = 20270601` **once** with zero solver, generator, seed, or threshold edits.
> - **Automated Linux CI Artifact**: [`.github/workflows/prereg_rust_comparison.yml`](./.github/workflows/prereg_rust_comparison.yml) reproduces this exact 100-case comparison on `ubuntu-latest` (`clarabel==0.11.1`) and uploads the raw JSON as a downloadable GitHub Actions Artifact.

---

## 1. Frozen Protocol & Observed Parameter Overlap Check

- **Thread Pinning**: `OPENBLAS_NUM_THREADS=1`, `OMP_NUM_THREADS=1`, `MKL_NUM_THREADS=1`, `VECLIB_MAXIMUM_THREADS=1`, `RAYON_NUM_THREADS=1`.
- **Verifier**: `v0.12.0` multi-coordinate, componentwise & split-cone-invariant [`scripts/external_kkt_verifier.py`](./scripts/external_kkt_verifier.py) (`0 / 220` false `PASS`, `36 / 36` metamorphic/invariance checks; zero false rejections on any valid Farkas ray).
- **Post-Hoc Strict `DIMACS ≤ 1e-8` Audit (Unaltered Same Execution)**: `E_full`: **`82/90` (`91.1%`)** vs `B_norm_only` `45/90`, `C_norm_pd` `60/90`, Rust Default `46/90`, **Rust BestFixed `53/90` (`+29/90 = +32.2 pp` identical margin at `1e-8`)**, Rust Oracle-4 `65/90`. Full 100-case accounting: `88/90` bounded `BOTH_1E6` + `8/10` strict `PRIMAL_RAY_PASS` = `96/100` strict pre-registered task pass (`98/100` valid certificates incl. `2` certified `DUAL_RAY_PASS`). Notice **`79.3%` (`23/29`)** of the net gain over Rust `BestFixed` concentrates in skewed-weight (`+13`) and multi-cone coupling (`+10`) buckets.
- **Observed Parameter Ranges across All 100 Instances**:
  - `d1 ∈ [3, 14]`, observed normalized `α_min ∈ [9.6e-5, 0.1207]`
  - All `d2` values across all 100 instances: `{3, 4, 5, 6, 7, 22, 24, 32, 36, 40, 48, 56, 80, 96}`
  - **Intersection with `dev500` (`d2 ∈ [8, 20]`)**: **`∅` (strictly `0` overlapping `d2` values across all 100 instances!)**

---

## 2. Unaltered Blind Results — 90 Bounded Optimal Instances (`BOTH_PASS = KKT_PASS ∧ DIMACS_1E6_PASS`)

Every row sums strictly to `90`: `BOTH_PASS + REDUCED + FAIL_NONPANIC + PANIC == 90`. Note that **both Rust Default and Rust BestFixed had `0` panics** on this blind suite — isolating pure algorithmic convergence gains independent of upstream panic bugs.

| Solver / Variant (1× Fair Baseline + Oracle) | `KKT_PASS` | `DIMACS≤1e-6` | `BOTH_PASS` | `REDUCED` | `FAIL_NONPANIC` | `PANIC` | Wall Time (ms) |
| :--- | :---: | :---: | :---: | :-: | :-: | :-: | ---: |
| **MoonBit `B_norm_only`** (1×, same solver) | `51 / 90` | `51 / 90` | `51 / 90` (`56.7%`) | `10` | `29` | `0` | `243.3` |
| **MoonBit `C_norm_pd`** (1×, same solver) | `68 / 90` | `68 / 90` | `68 / 90` (`75.6%`) | `7` | `15` | `0` | `228.5` |
| **MoonBit `E_full_v09`** (1× DEFAULT) | **`88 / 90`** | **`88 / 90`** | **`88 / 90` (`97.8%`)** | **`1`** | **`1`** | **`0`** | **`124.3`** *(`-48.9%` vs `B`, `-45.6%` vs `C`)* |
| **Rust `Clarabel.rs v0.11.1` DEFAULT** (1×) | `52 / 90` | `52 / 90` | `52 / 90` (`57.8%`) | `14` | `24` | `0` | `219.1` |
| **Rust Best Single Fixed** (`step095_iter500`, 1×) | `59 / 90` | `59 / 90` | `59 / 90` (`65.6%`) | `7` | `24` | `0` | `203.9` |
| **Rust Oracle Best-of-4** *(4 configs evaluated)* | `67 / 90` | `67 / 90` | `67 / 90` (`74.4%`) | `13` | `10` | `0` | `168.8` selected *(**`826.3` ms** true 4-cfg total)* |

### Paired 2×2 Contingency & Exact Two-Sided Binomial McNemar Test (Bounded 90)

| Paired Comparison (`E_full_v09` vs Baseline) | Both `PASS` | `E`-only `PASS` | Baseline-only `PASS` | Neither `PASS` | Net Gain | Exact Two-Sided McNemar $p$ |
| :--- | :-: | :-: | :-: | :-: | :-: | :---: |
| **`E_full` vs `B_norm_only`** *(same solver)* | `51` | **`37`** | `0` | `2` | **`+37` (`+41.1 pp`)** | **`1.46 × 10⁻¹¹`** |
| **`E_full` vs `C_norm_pd`** *(pure 3rd-order delta)* | `67` | **`21`** | `1` | `1` | **`+20` (`+22.2 pp`)** | **`1.10 × 10⁻⁵`** |
| **`E_full` vs `Rust_Default`** *(1× vs 1×, 0 panics)* | `52` | **`36`** | `0` | `2` | **`+36` (`+40.0 pp`)** | **`2.91 × 10⁻¹¹`** |
| **`E_full` vs `Rust_BestFixed`** *(1× vs 1×, 0 panics)* | `58` | **`30`** | `1` | `1` | **`+29` (`+32.2 pp`)** | **`2.98 × 10⁻⁸`** |
| **`E_full` vs `Rust_Oracle4`** *(1× vs 4-cfg oracle)* | `66` | **`22`** | `1` | `1` | **`+21` (`+23.3 pp`)** | **`5.72 × 10⁻⁶`** |

---

## 3. Per-Bucket Breakdown & Separate Analytical Certificate Verification

| Blind Bucket | Tasks | `B_norm_only` | `C_norm_pd` | **`E_full_v09`** | Rust Default | Rust BestFixed | Rust Oracle-4 |
| :--- | :-: | :-: | :-: | :-: | :-: | :-: | :-: |
| **`b1_disjoint_d2`** (`d2 ∈ {3,5,7,24,40,48,80,96}`) | 20 bounded | `13/20` | `19/20` | **`20/20`** | `15/20` | `16/20` | `16/20` |
| **`b2_skewed_weights`** (`α_min ∈ [1e-4, 5e-3]`) | 20 bounded | `5/20` | `9/20` | **`19/20`** | `5/20` | `6/20` | `8/20` |
| **`b3_multi_genpow`** (`2–5` coupled cones) | 20 bounded | `9/20` | `17/20` | **`19/20`** | `7/20` | `9/20` | `15/20` |
| **`b4_mixed_soc_eq_scaled`** (`10^[-3..+3]`) | 20 bounded | `14/20` | `13/20` | **`20/20`** | `15/20` | `18/20` | `18/20` |
| **`b5_analytical_opt`** (closed-form `known_opt`) | 10 bounded | `10/10` | `10/10` | **`10/10`** *(max rel err `5.43e-8`)* | `10/10` | `10/10` | `10/10` |
| **`b5_analytical_infeas`** (`PRIMAL_RAY_PASS`, separate) | 10 infeas | `9/10` | `8/10` | `8/10` *(+2 `DUAL_RAY_PASS`†)* | `9/10` | `8/10` *(+2 `DUAL_RAY_PASS`†)* | `9/10` |

> † **Infeasibility Classification on `b5_analyt_infeas_01` and `b5_analyt_infeas_02`**: In the pre-registered generator, Bucket 5B enforced `u_0 + u_1 = -scale` (primal infeasible) with random `q ~ N(0, 1)` and no upper bound on `u_2..u_{d1-1}`. On 2 of 10 instances (`b5_analyt_infeas_01`, `b5_analyt_infeas_02`), the problem is simultaneously **primal-infeasible AND dual-infeasible**; both `E_full_v09` and `Rust_BestFixed` legitimately returned a numerically verified `DualInfeasible` Farkas ray (`max_rel = 2.29e-9` and `3.02e-9`, `ray_pass = True`). Per our pre-registered rule, we did **not** modify the generator or relax the `PRIMAL_RAY_PASS` predicate (`8/10` on both `E_full_v09` and `Rust_BestFixed`, `10/10` valid Farkas ray certificates overall).

---

## 4. Complete Disclosure of ALL Non-`task_pass` Instances of `E_full_v09` (4 / 100)

| Case ID | Bucket | `(d1, d2, α_min)` | `E_full_v09` Status(It) | Verdict | `max_rel` | `dimacs_rel` | `Rust_BestFixed` | Notes |
| :--- | :--- | :---: | :---: | :---: | :---: | :---: | :---: | :--- |
| `b2_skew_d2_22_01` | `b2_skewed_weights` | `(12, 22, 0.000181)` | `InsufficientProgress(107)` | **FAIL** | `2.47e-01` | `2.49e-01` | **FAIL** | Extreme geometric skew (`α_min=1.8e-4`); both MoonBit and Rust fail |
| `b3_multi_4c_05` | `b3_multi_genpow` | `(5, 32, 0.001071)` | `AlmostSolved(24)` | **REDUCED** | `1.61e-05` | `8.11e-06` | **PASS** | Only bounded instance where `Rust_BestFixed` passes while `E_full` stops at reduced tolerance |
| `b5_analyt_infeas_01` | `b5_analytical_cert` | `(8, 7, 0.000384)` | `DualInfeasible(17)` | **PASS** (`DUAL_RAY`) | `2.29e-09` | `2.29e-09` | `DualInfeasible(8)` | Both primal- & dual-infeasible; certified valid dual Farkas ray |
| `b5_analyt_infeas_02` | `b5_analytical_cert` | `(7, 24, 0.002382)` | `DualInfeasible(14)` | **PASS** (`DUAL_RAY`) | `3.02e-09` | `3.02e-09` | `DualInfeasible(9)` | Both primal- & dual-infeasible; certified valid dual Farkas ray |
