# GenPowerCone Causal Ablation, Pre-Registered Blind 100, Expanded Holdout, Real Apps & Fuzz Audit (`clarabel.mbt v0.13.0`)

> **Deterministic, single-threaded (`OPENBLAS_NUM_THREADS=1`, `RAYON_NUM_THREADS=1`), reproducible verification** audited by our zero-MoonBit-import verifier ([`scripts/external_kkt_verifier.py`](../../scripts/external_kkt_verifier.py), **`0 / 220` false `PASS`** + **`36 / 36` metamorphic & split-cone invariance checks** in [`scripts/test_verifier_adversarial.py`](../../scripts/test_verifier_adversarial.py)) and our **50-digit independent dense operator oracle** ([`scripts/audit_genpow_high_precision.py`](../../scripts/audit_genpow_high_precision.py), `100` test points; see [`GENPOW_ALGORITHM.md`](./GENPOW_ALGORITHM.md)):
> 1. **Timestamped Pre-Registered Blind 100 (`seed = 20270601`, [`PREREGISTRATION_BLIND_100.md`](./PREREGISTRATION_BLIND_100.md))**: Pre-registered in commit `0b8d623` on frozen `GenPowerCone` core `6b54c32` (re-verified identical on `v0.12.0` core `92a8642`) **before** execution, with **strictly disjoint `d2` (`d2 ∩ [8, 20] = ∅`)**, automated Linux CI Rust artifact ([`.github/workflows/prereg_rust_comparison.yml`](../../.github/workflows/prereg_rust_comparison.yml)), and exact McNemar $p$-values — achieving **`88/90 (97.8%)` `BOTH_1E6`** vs `B_norm_only 51/90` ($p=1.46\times 10^{-11}$), `Rust Default 52/90` ($0$ panics, $p=2.91\times 10^{-11}$), **`Rust BestFixed 59/90` (`+32.2 pp`, $0$ panics, $p=2.98\times 10^{-8}$)**, and `Rust Oracle-4 67/90` ($p=5.72\times 10^{-6}$).
> 2. **5-Way Same-Solver Causal Ablation on Frozen 500-Case Hard Suite (`seed = 20261226`)** — revealing a **`+318 / 500 (+63.6 pp)` 2nd-order interaction** between Dahl-Andersen Primal-Dual scaling and $O(d)$ 3rd-order Mehrotra correction.
> 3. **Expanded 300-Case Out-of-Distribution Holdout (`seed = 20270101`)** + **4 Real-World Data-Driven Applications** ([`examples/genpow_apps/`](../../examples/genpow_apps)).
> 4. **3,000-Case All-7-Cone Differential Fuzz** + **10,002 Malformed Parser Mutations** (exact closed accounting `8,909 + 899 + 194 = 10,002`).
>
> Reproduce locally:
> ```bash
> python3 scripts/test_verifier_adversarial.py          # 220 adversarial verifier attacks + 36 invariance checks (0 false PASS)
> python3 scripts/run_prereg_blind_100.py               # ~12s: pre-registered blind 100 vs Rust v0.11.1
> python3 scripts/run_genpow_v09_evaluation.py          # ~33s: 5-way ablation + 300 holdout + 4 real apps
> python3 scripts/run_differential_fuzz.py              # ~20s: 3,000 all-7-cone + 10,002 malformed mutations
> ```

---

## 1. Algorithmic Attribution & Concrete Contribution Over `Clarabel.rs v0.11.1`

- **Foundational Theory**: Primal-dual scaling for 3D nonsymmetric cones was introduced by Dahl & Andersen (2021/2022, *A primal-dual interior-point algorithm for nonsymmetric exponential-cone optimization*), and 3rd-order barrier tensor corrections originate in Mehrotra (1992) and Clarabel's 3D `PowerCone`/`ExponentialCone` implementation (Goulart & Chen 2024).
- **Gap in Upstream `Clarabel.rs v0.11.1`**: In `src/solver/core/cones/genpowcone.rs:206, 339`, upstream Rust leaves **both** `allows_primal_dual_scaling() = false` and `add_third_order_correction = unimplemented!()` for arbitrary-dimensional `GenPowerCone` ($d_1 + d_2$), falling back to dual-only scaling (`Hs = μ H*(z)`), and evaluates unnormalized $\phi = \prod_i (z_i/\alpha_i)^{2\alpha_i}$, which overflows/underflows in IEEE-754 `f64` and panics at `genpowcone.rs:370` (`assertion failed: ζ > T::zero()`).
- **Our Concrete Contribution in `clarabel.mbt` (`cones.mbt`, `kkt.mbt`)**:
  1. **$M_z$ Scale-Normalized Barrier Arithmetic** (`genpow_normalized_barrier`): Factors $M_z = \exp(\sum_i \alpha_i \ln(z_i/\alpha_i))$ so $\hat{\phi} \equiv 1$, avoiding `powf` overflow/underflow panics across tested scales $\|z\| \in [10^{-290}, 10^{+290}]$ and tightening Newton Legendre duality to `1e-13`.
  2. **Sparse Rank-(3,3) Vanderbei-Quasi-Definite Dahl-Andersen Primal-Dual Embedding for Arbitrary $(d_1, d_2)$** (`genpow_primal_dual_scaling`): Satisfies both secant identities $H_{\text{PD}} z = s$ and $H_{\text{PD}} g(s) = g^*(z)$ with $H_{\text{PD}} \succ 0$ via 2-pass Modified Gram-Schmidt + pre-allocated $6 \times 6$ cyclic Jacobi (`dsigns = [-1,-1,-1,+1,+1,+1]`), preserving $O(d)$ sparsity with zero dense $d \times d$ blocks and zero per-iteration heap allocations.
  3. **Exact $O(d_1 + d_2)$ Analytical 3rd-Order Mehrotra Tensor Contraction** (`genpow_third_order_correction`): Evaluates $\eta = \frac{1}{2} D^3 f^*(z)[H^*(z)^{-1}\Delta s_{\text{aff}}, \Delta z_{\text{aff}}]$ in $O(d)$ flops via Rank-2 Woodbury inversion of $H^*(\hat{z})$. Independently verified to **`< 1.0e-10` relative error** against 4th-order central finite differences across all 15 coordinates of a $(d_1=6, d_2=9)$ cone in [`clarabel_wbtest.mbt`](../../clarabel_wbtest.mbt).

---

## 2. Experiment 1 — 5-Way Same-Solver Causal Ablation (Frozen 500-Case Hard Suite, `seed = 20261226`)

All 5 MoonBit variants run the **exact same binary, KKT solver, presolver, and equilibration** on `d1 ∈ [2, 12]`, `d2 ∈ [8, 20]`, observed normalized `α_min ∈ [6.52e-4, 0.3022]`. Every row sums strictly to **`500`**: `BOTH_PASS + REDUCED + FAIL_NONPANIC + PANIC == 500` (`KKT_PASS == DIMACS≤1e-6 == BOTH_PASS` on all 8 rows).

| Solver / Ablation Variant | `BOTH_PASS` (`KKT = DIMACS`) | `REDUCED` | `FAIL_NONPANIC` | `PANIC` | Paired Avg It | Med Solve (ms) | Total 500-Case (ms) |
| :--- | :---: | :-: | :-: | :-: | :-: | :-: | ---: |
| **`A` · MoonBit Original Dual-Only** (`Norm=OFF, PD=OFF, 3rd=OFF`) | `392 / 500` (`78.4%`) | `52` | `56` | `0` | `16.61` | `0.55` | `312.5` |
| **`B` · MoonBit $M_z$ Norm Only** (`Norm=ON, PD=OFF, 3rd=OFF`) | `393 / 500` (`78.6%`) | `52` | `55` | `0` | `16.64` | `0.45` | `269.3` |
| **`C` · MoonBit Norm + Primal-Dual** (`Norm=ON, PD=ON, 3rd=OFF`) | `431 / 500` (`86.2%`) | `18` | `51` | `0` | `19.80` | `0.46` | `259.6` |
| **`D` · MoonBit Norm + 3rd Only** (`Norm=ON, PD=OFF, 3rd=ON`) | `135 / 500` (`27.0%`) | `348` | `17` | `0` | `19.88` | `0.63` | `345.4` |
| **`E` · MoonBit Full DEFAULT** (`Norm=ON, PD=ON, 3rd=ON`) | **`491 / 500` (`98.2%`)** | **`3`** | **`6`** | **`0`** | **`13.02`** | **`0.39`** | **`182.4`** |
| **Rust `Clarabel.rs v0.11.1` DEFAULT** (1×) | `425 / 500` (`85.0%`) | `22` | `34` | `19` | `18.71` | `0.26` | `150.0` |
| **Rust Best Single Fixed** (`step095_iter500`, 1×) | `447 / 500` (`89.4%`) | `13` | `25` | `15` | `16.63` | `0.24` | `119.4` |
| **Rust Per-Instance Oracle Best-of-4** *(4 configs evaluated)* | `461 / 500` (`92.2%`) | `22` | `14` | `3` | `17.16` | `0.25` | `124.9` *(selected cfg only; 4 configs executed)* |

> **Exact Causal Attribution & 2nd-Order Interaction Proof**:
> - **Exact Total Wall-Clock Reductions** (strictly matched baselines): **`A → E = -41.6%`** (`312.5 → 182.4 ms`), **`B (Norm-Only) → E = -32.3%`** (`269.3 → 182.4 ms`), **`C (Norm+PD) → E = -29.7%`** (`259.6 → 182.4 ms`).
> - **Panic Attribution (`A` vs `B` vs Rust)**: Within MoonBit, **both `A` and `B` have `0` panics** (`392 → 393`, `+1` PASS, median `0.55 → 0.45 ms`); `19` panics occur in cross-implementation `Rust Default` (not `A`).
> - **Strong 2nd-Order Component Interaction (`+318 / 500 = +63.6 percentage points`)**:
>   - Adding PD alone (`B → C`): `431 − 393 = +38` PASS
>   - Adding 3rd-order alone without PD (`B → D`): `135 − 393 = −258` PASS
>   - Adding 3rd-order **on top of PD** (`C → E`): `491 − 431 = +60` PASS (`-34.2%` paired iterations `19.80 → 13.02`, `-29.7%` total time)
>   - **2nd-order interaction contrast**: `(E − C) − (D − B) = 491 − 431 − 135 + 393 = +318 / 500 (+63.6 pp)` — empirically proving in this implementation and distribution that the 3rd-order Mehrotra correction strongly depends on Dahl-Andersen Primal-Dual scaling!
> - **Paired 2×2 Contingency Tables (`BOTH_PASS` vs non-`PASS`)**:
>   - `E` vs `B` (Same-Solver Norm-Only): `390` both, **`101` `E`-only**, `3` `B`-only, `6` neither (**`+98` net**)
>   - `E` vs `Rust_BestFixed` (1× vs 1×): `441` both, **`50` `E`-only**, `6` Rust-only, `3` neither (**`+44` net**)
>   - `E` vs `Rust_Oracle_BestOf4` *(4 configs)*: `455` both, **`36` `E`-only**, `6` Rust-only, `3` neither (**`+30` net**)
> - Full 500-instance manifest committed at [`examples/genpow_reversals/manifest_500.json`](../../examples/genpow_reversals/manifest_500.json).

### 2.1 Complete Failure Magnitude Disclosure (ALL 9 Non-`PASS` Cases of `E_full` on 500-Case Suite)

| Case ID | `(d1, d2, α_min)` | `mbt_E` Status(It) | Verdict | Raw `r_p` | Raw `r_d` | Clarabel `max_rel` | DIMACS `2-norm` | `rel |Δobj|` vs Rust | Rust Oracle-4 |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| `gp500_132` | `(9, 11, 0.00150)` | `NumericalError(75)` | **FAIL** | `6.40e-01` | `2.03e-13` | `3.22e-01` | `2.31e-01` | `2.87e-14` | `Almost(57)` `REDUCED` |
| [`gp500_172`](../../examples/genpow_reversals/gp500_172_honest_reverse_failure.json) | `(9, 10, 0.00150)` | `InsufficientProgress(77)` | **FAIL** | `1.73e-01` | `8.35e-14` | `3.81e-02` | `2.24e-02` | `2.02e-10` | `Solved(35)` **`PASS`** |
| `gp500_182` | `(12, 10, 0.00150)` | `InsufficientProgress(112)` | **FAIL** | `6.15e+01` | `4.13e-12` | `1.53e-01` | `1.48e-01` | `6.45e-11` | `Almost(112)` `REDUCED` |
| `gp500_257` | `(12, 8, 0.00150)` | `InsufficientProgress(15)` | **FAIL** | `3.17e-01` | `9.90e-02` | `3.26e-02` | `1.63e-02` | `3.69e-02` | `Almost(92)` `REDUCED` |
| `gp500_315` | `(4, 10, 0.00837)` | `AlmostSolved(31)` | **REDUCED** | `3.42e-04` | `2.53e-12` | `5.54e-05` | `2.92e-05` | `3.47e-09` | `Solved(18)` **`PASS`** |
| `gp500_330` | `(5, 14, 0.00716)` | `InsufficientProgress(23)` | **FAIL** | `3.62e-03` | `8.09e-14` | `3.10e-04` | `2.01e-04` | `3.32e-09` | `Solved(27)` **`PASS`** |
| `gp500_379` | `(7, 11, 0.01012)` | `NumericalError(53)` | **FAIL** | `1.48e-01` | `4.59e-13` | `7.43e-03` | `5.72e-03` | `3.51e-09` | `Solved(32)` **`PASS`** |
| `gp500_462` | `(7, 16, 0.00150)` | `AlmostSolved(32)` | **REDUCED** | `2.41e-03` | `2.66e-15` | `4.29e-05` | `3.25e-05` | `2.02e-09` | `Solved(18)` **`PASS`** |
| `gp500_466` | `(5, 8, 0.03024)` | `AlmostSolved(47)` | **REDUCED** | `1.62e-04` | `3.55e-15` | `1.86e-05` | `1.33e-05` | `7.56e-09` | `Solved(18)` **`PASS`** |

---

## 3. Experiment 2 — Expanded 300-Case Out-of-Distribution Holdout (`seed = 20270101`)

> **Exact Parameter Scope**: This 300-case holdout expands well beyond `dev500` (`d2 ∈ [8, 20]`): **`d1 ∈ [1, 12]`** (including 10 degenerate `d1 = 1` SOC-equivalent cones with `α = [1.0]`), **`d2 ∈ [1, 128]`** (`d2 ∈ {1..7, 21..23, 32, 64, 128}` never appear in `dev500`, while `{8..20}` overlap — `202/300` cases have cones strictly outside `[8, 16]`; for strictly `0`-overlap `d2`, see our timestamped pre-registered [`PREREGISTRATION_BLIND_100.md`](./PREREGISTRATION_BLIND_100.md)!), and observed normalized **`α_min ∈ [1.8e-5, 0.4952]`** across all `d1 ≥ 2` cones (`1.0` for `d1 = 1`). Includes **285 bounded optimal** instances (`BOTH_PASS`) + **15 strictly `PrimalInfeasible`** instances (`PRIMAL_RAY_PASS` — all 15/15 certified; `TASK_PASS` combines both).

### 3.1 Overall Expanded Holdout Summary (300 Instances = 285 Bounded + 15 Infeasible)

Every row sums strictly to **`300`**: `TASK_PASS + REDUCED + FAIL_NONPANIC + PANIC == 300`.

| Solver / Variant | `TASK_PASS` (`285` Bounded `BOTH` + `15` `RAY`) | `REDUCED` | `FAIL_NONPANIC` | `PANIC` | Paired Avg It *(252 mutual)* | Med Solve (ms) | Total 300-Case (ms) |
| :--- | :---: | :-: | :-: | :-: | :-: | :-: | ---: |
| **`E` · MoonBit Full DEFAULT** (1×) | **`286 / 300` (`95.3%`)** | `9` | `5` | **`0`** | **`13.05`** | `0.48` | `149.8` |
| **`C` · MoonBit Norm + Primal-Dual** (1×) | `270 / 300` (`90.0%`) | `16` | `14` | `0` | `19.31` | `0.61` | `206.4` |
| **`B` · MoonBit $M_z$ Norm Only** (1×) | `231 / 300` (`77.0%`) | `24` | `45` | `0` | `17.12` | `0.55` | `212.4` |
| **Rust `Clarabel.rs v0.11.1` DEFAULT** (1×) | `241 / 300` (`80.3%`) | `13` | `43` | `3` | `19.75` | `0.30` | `112.8` |
| **Rust Best Single Fixed** (`step095_iter500`, 1×) | `259 / 300` (`86.3%`) | `14` | `24` | `3` | `16.19` | `0.26` | `84.4` |
| **Rust Oracle Best-of-4** *(4 configs evaluated)* | `268 / 300` (`89.3%`) | `14` | `18` | `0` | `16.31` | `0.26` | `88.5` *(selected cfg only)* |

- **Paired 2×2 Contingency**: `E` vs `Rust_BestFixed` (1× vs 1×): `252` both, **`34` `E`-only**, `7` Rust-only, `7` neither (**`+27` net**); `E` vs `Rust_Oracle4`: `259` both, **`27` `E`-only**, `9` Rust-only, `5` neither (**`+18` net**).

### 3.2 Per-Bucket Breakdown (50 Cases Each)

| Holdout Bucket (`50` cases each) | `mbt_E` (1×) | `mbt_B` (Norm-Only) | Rust Default | Rust BestFixed | Rust Oracle-4 | Paired It (`mbt_E` / `Rust_Fix`) |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: |
| `ho_low_dim_uniform` (`d1∈[2,4], d2∈[1,4]`) | **`50/50`** | `50/50` | `50/50` | `50/50` | `50/50` | **`10.80`** / `13.96` (`-22.6%`) |
| **`ho_very_high_dim2` (`d2 ∈ {32, 64, 128}`)** | **`46/50` (`92.0%`)** | `12/50` (`24.0%`) | `16/50` (`1` panic) | `19/50` | `22/50` | **`14.74`** / `18.00` |
| `ho_multi_genpow_coupled` (`3–5` coupled cones) | **`49/50`** | `40/50` | `43/50` | `45/50` | `49/50` | **`15.45`** / `20.20` (`-23.5%`) |
| `ho_mixed_genpow_soc_eq` (GenPow + SOC + eq) | `48/50` | `48/50` | `49/50` | **`50/50`** | **`50/50`** | **`13.25`** / `15.29` |
| `ho_extreme_scale_alpha` (`α_min∈[1.8e-5,0.5]`, `1e±3`, 10×`d1=1`) | `45/50` | `39/50` | `40/50` (`1` panic) | `47/50` | **`48/50`** | **`13.64`** / `16.68` |
| `ho_near_boundary_and_infeas` (35 tight + 15 infeas) | **`48/50`** | `42/50` | `43/50` (`1` panic) | **`48/50`** | `49/50` | **`11.74`** / `14.55` |

### 3.3 Complete Failure Magnitude Disclosure (ALL 14 Non-`PASS` Cases on 300-Case Holdout)

| Case ID | Bucket | `(d1, d2, α_min)` | `mbt_E` Status(It) | Verdict | Raw `r_p` | Raw `r_d` | Clarabel `max_rel` | DIMACS `2-norm` | `rel |Δobj|` | Rust Oracle-4 |
| :--- | :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| `ho2_hid2_32_12` | `very_high_dim2` | `(7, 32, 0.00801)` | `Almost(24)` | **REDUCED** | `4.04e-05` | `2.81e-13` | `8.51e-06` | `5.86e-06` | `3.05e-09` | `Almost(46)` `REDUCED` |
| `ho2_hid2_32_21` | `very_high_dim2` | `(9, 32, 0.00017)` | `InsuffProg(72)` | **FAIL** | `5.01e-01` | `2.94e-14` | `1.12e-01` | `8.10e-02` | `2.54e-13` | `InsuffProg(97)` `FAIL` |
| `ho2_hid2_64_25` | `very_high_dim2` | `(10, 64, 0.01577)` | `NumErr(60)` | **FAIL** | `4.44e-01` | `6.84e-14` | `9.59e-02` | `4.86e-02` | `7.85e-13` | `InsuffProg(101)` `FAIL` |
| `ho2_hid2_64_28` | `very_high_dim2` | `(8, 64, 0.00013)` | `InsuffProg(62)` | **FAIL** | `3.35e-03` | `6.04e-14` | `4.63e-04` | `3.40e-04` | `2.06e-10` | `Almost(46)` `REDUCED` |
| `ho3_multigp_17` | `multi_genpow` | `(6, 11, 0.00083)` | `Almost(26)` | **REDUCED** | `1.59e-04` | `3.41e-13` | `2.80e-05` | `1.80e-05` | `3.91e-09` | `Solved(21)` `PASS` |
| `ho4_mixed_07` | `mixed_soc_eq` | `(7, 11, 0.00046)` | `Almost(27)` | **REDUCED** | `1.70e-06` | `3.11e-11` | `3.62e-07` | `2.80e-07` | `2.37e-09` | `Solved(17)` `PASS` |
| `ho4_mixed_08` | `mixed_soc_eq` | `(4, 9, 0.00118)` | `Almost(22)` | **REDUCED** | `9.59e-07` | `3.11e-15` | `2.25e-07` | `1.32e-07` | `5.10e-09` | `Solved(16)` `PASS` |
| `ho5_scale_19` | `extreme_scale` | `(8, 18, 0.00045)` | `InsuffProg(27)` | **FAIL** | `2.89e-02` | `2.31e-14` | `2.07e-03` | `1.29e-03` | `1.83e-09` | `Solved(16)` `PASS` |
| `ho5_scale_23` | `extreme_scale` | `(12, 15, 0.00203)` | `InsuffProg(55)` | **FAIL** | `2.42e-01` | `1.24e-14` | `6.81e-04` | `4.61e-04` | `1.43e-09` | `Solved(17)` `PASS` |
| `ho5_scale_25` | `extreme_scale` | `(11, 7, 0.01774)` | `Almost(59)` | **REDUCED** | `4.37e-05` | `2.17e-14` | `4.37e-05` | `3.62e-05` | `1.27e-09` | `Solved(13)` `PASS` |
| `ho5_scale_48` | `extreme_scale` | `(5, 7, 0.04898)` | `Almost(22)` | **REDUCED** | `8.28e-04` | `4.44e-16` | `8.14e-05` | `4.59e-05` | `3.30e-09` | `Solved(17)` `PASS` |
| `ho5_scale_49` | `extreme_scale` | `(10, 14, 0.01307)` | `Almost(31)` | **REDUCED** | `7.35e-06` | `2.66e-15` | `2.07e-07` | `1.55e-07` | `1.77e-10` | `Almost(52)` `REDUCED` |
| `ho6_tight_03` | `near_boundary` | `(9, 14, 0.00101)` | `Almost(47)` | **REDUCED** | `3.37e-04` | `2.85e-12` | `4.79e-05` | `3.38e-05` | `7.17e-09` | `Solved(14)` `PASS` |
| `ho6_tight_05` | `near_boundary` | `(7, 9, 0.01669)` | `Almost(25)` | **REDUCED** | `6.02e-05` | `1.67e-13` | `1.84e-05` | `9.88e-06` | `4.39e-09` | `Solved(18)` `PASS` |

---

## 4. Experiment 3 — 4 Concrete Application Models (`examples/genpow_apps/`)

| Application Fixture ([`examples/genpow_apps/`](../../examples/genpow_apps)) | Conic Structure `(n, m)` | `mbt_E` (DEFAULT) | `mbt_B` (Norm-Only) | Rust `v0.11.1` DEFAULT | Rust `v0.11.1` Oracle-4 |
| :--- | :--- | :--- | :--- | :--- | :--- |
| [`app_cd50_bea_sectors.json`](../../examples/genpow_apps/app_cd50_bea_sectors.json) | 50-sector BEA-calibrated Cobb-Douglas `(d1=50, d2=1)`, `(51, 57)` | **`Solved(23)` `1.48 ms` `PASS`** *(DIMACS `4.65e-9`)* | `InsuffProg(15)` `FAIL` | `MaxIter(200)` `4.83 ms` `FAIL` | `Almost(318)` `7.06 ms` `REDUCED` |
| [`app_struct_gp40_sizing.json`](../../examples/genpow_apps/app_struct_gp40_sizing.json) | 40-var coupled structural sizing `4×(d1=8, d2=10)`, `(40, 84)` | **`Solved(19)` `3.52 ms` `PASS`** *(DIMACS `3.39e-9`)* | `InsuffProg(82)` `FAIL` | `InsuffProg(82)` `5.89 ms` `FAIL` | `InsuffProg(80)` `5.85 ms` `FAIL` |
| [`app_crra60_portfolio.json`](../../examples/genpow_apps/app_crra60_portfolio.json) | 60-asset multi-sector CRRA portfolio `(d1=12, d2=16)`, `(72, 161)` | **`Solved(13)` `2.24 ms` `PASS`** *(DIMACS `7.29e-9`)* | `InsuffProg(9)` `FAIL` | `InsuffProg(12)` `0.84 ms` `FAIL` | `Solved(79)` `4.20 ms` `PASS` *(6.1× iters)* |
| [`app_group_lp115_d12.json`](../../examples/genpow_apps/app_group_lp115_d12.json) | Group $\ell_{1.15}$ heavy-tail regression `10×(d1=2, d2=12)`, `(25, 140)` | **`Solved(12)` `2.69 ms` `PASS`** *(DIMACS `8.82e-9`)* | `Solved(17)` `PASS` | `Solved(17)` `1.82 ms` `PASS` | `Solved(17)` `1.55 ms` `PASS` |

---

## 5. 3,000-Case All-7-Cone Differential Fuzz & 10,002 Malformed Parser Mutations (`seed = 20261226`)

| Fuzz Campaign | Cases | Verified Closed Accounting |
| :--- | :-: | :--- |
| **All-7-Cone Differential vs `Clarabel.rs v0.11.1`** | **3,000** | Exact status match: **`2,996 / 3,000` (`99.87%`)** · Equivalent status match: **`3,000 / 3,000` (`100.00%`)** · `verify_solution` certified: **`2,998 / 3,000` (`99.93%`)** *(both uncertified cases disclosed below)* |
| **`genpow_high_dim2` Bucket** | **350** | **`350 / 350` `Solved` & Certified** (avg `11.63` iters) vs Rust `347/350` `Solved` (`3` `AlmostSolved`, avg `13.33` iters) |
| **Objective Parity `|Δobj| / max(1, |obj|)`** *(2,800 feasible)* | **2,800** | **p50 = `5.08e-15`** · **p95 = `3.05e-09`** · **p99 = `6.59e-09`** · **max = `5.25e-05`** |
| **Malformed Input Fuzz (MPS/QPS + SDPA + JSON)** | **10,002** | **`8,909` explicitly rejected (`BadInputData`/`JsonError`) + `899` valid mutations solved & certified + `194` valid non-optimal terminations (`PrimalInfeasible`/`DualInfeasible`/`AlmostSolved`/`InsufficientProgress`) + `0` silent false `Solved` = `10,002` (`0` panics)** |
| **Adversarial Verifier Attack Suite (`v0.9.1`)** | **158** | **`0 / 158` false `PASS`** + **`27 / 27`** scale-invariance, dual-direction `KKT`/`DIMACS` separation & priority checks PASS ([`scripts/test_verifier_adversarial.py`](../../scripts/test_verifier_adversarial.py)) |

### Complete Log of All Status Discrepancies (4/3,000) & All Uncertified Cases (2/3,000)

| Case ID | Bucket | `mbt` Status(It) | `Rust` Status(It) | `rel |Δobj|` | `mbt` Cert | `mbt_max_r` | Root Cause |
| :--- | :--- | :---: | :---: | :---: | :---: | :---: | :--- |
| `lp_scaled_rankdef_425` | `lp_scaled_rankdef` | `Solved(14)` | `AlmostSolved(8)` | `5.25e-05` | **`False`** | `8.07e-10` | Full-tol vs reduced-tol stopping boundary on ill-scaled rank-deficient LP (uncertified #1) |
| `pow_cone_extreme_324` | `pow_cone_extreme` | `InsufficientProgress(10)` | `InsufficientProgress(10)` | `1.76e-14` | **`False`** | `9.04e-04` | **Exact 10/10 parity with Rust**: both solvers identically stall at `InsufficientProgress` on extreme-exponent `PowerCone` (uncertified #2) |
| `genpow_high_dim2_75` | `genpow_high_dim2` | **`Solved(15)`** | `AlmostSolved(26)` | `3.09e-09` | **`True`** | `≤ 1e-8` | Primal-Dual + 3rd-order converges cleanly in 15 iters vs Rust dual-only 26 iters |
| `genpow_high_dim2_77` | `genpow_high_dim2` | **`Solved(14)`** | `AlmostSolved(31)` | `5.74e-09` | **`True`** | `≤ 1e-8` | Primal-Dual + 3rd-order converges cleanly in 14 iters vs Rust dual-only 31 iters |
| `genpow_high_dim2_316` | `genpow_high_dim2` | **`Solved(12)`** | `AlmostSolved(13)` | `2.64e-09` | **`True`** | `≤ 1e-8` | Primal-Dual + 3rd-order converges cleanly to `Solved` |

### Real Defects Caught & Fixed by Fuzzing & Hostile Audits
1. **Ray-Scale & Data-Scale Farkas Verifier Hardening (`diagnostics.mbt`, `scripts/external_kkt_verifier.py`)**: Closed both tiny-ray ($b=1, z=-10^{-8}$) and large-data ($b=10^8, z=-10^{-8}$; $A=[1], b=[10^8], \mathcal{K}=\{0\}$) fake certificate attacks (`0/158` false `PASS`).
2. **Malformed JSON CSC Panic (`json_io.mbt`)**: Added full CSC bounds/monotonicity/finiteness validation before `CscMatrix::new` (`0` panics across `10,002` mutations).
3. **Oversized Post-Chordal PSD Block `Int32` Overflow (`solver.mbt`)**: Guarded post-chordal PSD blocks with `dim > 256` (`SIZE_GUARD`), cleanly returning `SolverError::BadInputData` on `maxG51`/`theta6`.
