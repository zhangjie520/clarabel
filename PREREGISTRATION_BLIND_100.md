# Timestamped Pre-Registration Protocol: 100-Case Blind `GenPowerCone` Evaluation (`seed = 20270601`)

> **Immutable Pre-Registration Commitment**: This protocol file and its self-contained generator ([`scripts/run_prereg_blind_100.py`](./scripts/run_prereg_blind_100.py)) are committed and pushed to GitHub **before** executing a single instance of `seed = 20270601`. Results are committed in a strictly subsequent commit without modifying the solver core, generator, seed, or pass predicates.

---

## 1. Frozen Components (Zero Edits Permitted After Pre-Registration Commit)

| Component | Frozen Reference |
| :--- | :--- |
| **Solver Core** | Commit `6b54c32` (`v0.9.0` — `cones.mbt`, `kkt.mbt`, `solver.mbt`, `chordal.mbt`, `qdldl.mbt`, `dense.mbt`, `equilibration.mbt`, `presolver.mbt`, `types.mbt` untouched) |
| **External Verifier** | `v0.9.1` dual-check data-scale-hardened [`scripts/external_kkt_verifier.py`](./scripts/external_kkt_verifier.py) (`0 / 158` false `PASS` on [`scripts/test_verifier_adversarial.py`](./scripts/test_verifier_adversarial.py)) |
| **Random Seed** | `20270601` (never previously generated or evaluated) |
| **Thread Pinning** | `OPENBLAS_NUM_THREADS=1`, `OMP_NUM_THREADS=1`, `MKL_NUM_THREADS=1`, `VECLIB_MAXIMUM_THREADS=1`, `RAYON_NUM_THREADS=1` |
| **Compared Solvers (1× Fair Baseline + Oracle)** | MoonBit `B_norm_only` (1×), MoonBit `C_norm_pd` (1×), MoonBit `E_full` (1× DEFAULT), Rust `Clarabel.rs v0.11.1` Default (1×), Rust `BestFixed[step095_iter500]` (1×), Rust `Oracle-4` (4 configurations — reporting **both** selected-config ms and true 4-config execution sum ms) |
| **Automated CI Reproduction** | [`.github/workflows/prereg_rust_comparison.yml`](./.github/workflows/prereg_rust_comparison.yml) runs this exact script on `ubuntu-latest` with `clarabel==0.11.1` and uploads raw per-instance JSON as a downloadable GitHub Actions Artifact |

---

## 2. Fresh Independent 5-Bucket Design (100 Instances Total)

| Bucket | Count | Exact Parameter Design | Verification Metric |
| :--- | :-: | :--- | :--- |
| **`b1_disjoint_d2`** | 20 | **Strictly disjoint `d2 ∈ {3, 5, 7, 24, 40, 48, 80, 96}`** (`d2 ∩ [8, 20] = ∅` — zero overlap with `dev500`), `d1 ∈ [3, 10]`, `α_min ∈ [5e-4, 0.25]`, sparse random `A` + PSD `P` | Bounded `KKT_PASS`, `DIMACS_1E6_PASS`, `BOTH_PASS` |
| **`b2_skewed_weights`** | 20 | Skewed geometric/Dirichlet weights (`α_min ∈ [1e-4, 5e-3]`), `d1 ∈ [4, 14]`, `d2 ∈ {6, 22, 36, 56}` (disjoint from `[8, 20]`), coupled quadratic objective | Bounded `KKT_PASS`, `DIMACS_1E6_PASS`, `BOTH_PASS` |
| **`b3_multi_genpow`** | 20 | `2–5` coupled `GenPowerCone` blocks per problem with heterogeneous `(d1, d2)` (`d2 ∈ {4, 6, 24, 32}`) and shared linear equalities | Bounded `KKT_PASS`, `DIMACS_1E6_PASS`, `BOTH_PASS` |
| **`b4_mixed_soc_eq_scaled`** | 20 | Mixed `GenPowerCone + SecondOrderCone + ZeroCone + NonnegativeCone` with explicit row/column data scaling `10^[-3..+3]` | Bounded `KKT_PASS`, `DIMACS_1E6_PASS`, `BOTH_PASS` |
| **`b5_analytical_cert`** | 20 | **10** closed-form analytically optimal bounded `GenPowerCone` instances + **10** strictly `PrimalInfeasible` `GenPowerCone` instances | Bounded 10: `BOTH_PASS` + analytical `\|Δobj\|`; Infeasible 10: **`PRIMAL_RAY_PASS`** (reported separately, never conflated with bounded `BOTH_PASS`) |

---

## 3. Pre-Registered Statistical & Disclosure Rules

1. **Zero Post-Hoc Editing**: Execute `seed = 20270601` exactly once; disclose all 100 outcomes verbatim (including every `REDUCED`, `FAIL_NONPANIC`, and `PANIC`) in `examples/prereg_blind_100/results_blind_100.json`.
2. **Paired Inference**: Report 2×2 paired contingency tables (`both`, `E-only`, `other-only`, `neither`) and **exact two-sided binomial McNemar p-values** for `E_full` vs `B_norm_only` (same solver), `E_full` vs `Rust_Default` (1×), `E_full` vs `Rust_BestFixed` (1×), and `E_full` vs `Rust_Oracle4`.
3. **Separate Bounded vs. Infeasible Reporting**: Bounded 90 instances report `KKT_PASS`, `DIMACS_1E6_PASS`, and `BOTH_PASS`; the 10 analytical infeasible instances report `PRIMAL_RAY_PASS` separately under our `v0.9.1` dual-check Farkas verifier.

---

## 4. Results (Appended Strictly After Pre-Registration Push)

*Pending single blind execution after this commit is pushed to GitHub.*
