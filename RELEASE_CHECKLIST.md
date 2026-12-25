# Mooncakes.io Release & Final Seal Verification Checklist (`zhangjie520/clarabel` v0.9.1)

Final release verification ledger for publishing `zhangjie520/clarabel@0.9.1` (solver core **frozen at `6b54c32`**; zero solver-core changes) to [mooncakes.io](https://mooncakes.io/docs/zhangjie520/clarabel) and confirming the live pure-Wasm browser workbench on GitHub Pages.

## 1. Automated Engineering, Verifier & Scientific Gates (Verified)

- [x] **Solver Core Frozen at `6b54c32`**: Zero modifications to `cones.mbt`, `kkt.mbt`, `solver.mbt`, `chordal.mbt`, `qdldl.mbt`, `dense.mbt`, `equilibration.mbt`, `presolver.mbt`, `types.mbt`.
- [x] **Dual-Check Data-Scale Farkas Hardening & 158-Case Adversarial Suite (`CERT_DEFINITION.md`)**:
  - Closed both ray-scale ($b=1, z=-10^{-8}$) and data-scale ($b=10^8, z=-10^{-8}$; $A=[1], b=[10^8], \mathcal{K}=\{0\}$; symmetric `DualInfeasible` large-$q$ LP/QP) fake certificate attacks in both `scripts/external_kkt_verifier.py` and `diagnostics.mbt` (`NUMERICALLY_VERIFIED` predicate)
  - Strictly decoupled independent `DIMACS_1E6_PASS` from `KKT_PASS` with `BOTH_PASS = KKT_PASS ∧ DIMACS_1E6_PASS` (enforced mechanically in `scripts/check_docs_consistency.py`: `BOTH_PASS <= min(KKT_PASS, DIMACS_1E6_PASS)`) and specified explicit per-cone violation metrics (spectral-norm PSD, algebraic GenPow/Pow/Exp)
  - **`0 / 158` false `PASS`** + **`27 / 27`** scale-invariance, dual-direction `KKT`/`DIMACS` separation & priority checks in `scripts/test_verifier_adversarial.py` (wired into CI)
- [x] **Timestamped Pre-Registered Blind 100 (`seed = 20270601`) + Automated Linux CI Rust Artifact (`PREREGISTRATION_BLIND_100.md`)**:
  - Pre-registered in commit `0b8d623` **before** executing a single instance; strictly disjoint `d2` (`d2 ∩ [8, 20] = ∅`); executed once unaltered against frozen solver `6b54c32`
  - **Bounded 90**: **`88/90 (97.8%)` `BOTH_PASS`** (`124.3 ms`, `0` panics) vs `B_norm_only 51/90` ($p=1.46\times 10^{-11}$), `C_norm_pd 68/90` ($p=1.10\times 10^{-5}$), 1× Rust Default `52/90` (`0` panics, $p=2.91\times 10^{-11}$), **1× Rust BestFixed `59/90` (`+32.2 pp`, `0` panics, $p=2.98\times 10^{-8}$)**, and Rust Oracle-4 `67/90` (`826.3 ms` true 4-cfg total, $p=5.72\times 10^{-6}$)
  - Reproduced automatically in GitHub Actions (`.github/workflows/prereg_rust_comparison.yml`) uploading raw per-instance MoonBit + Rust `clarabel==0.11.1` JSON as a downloadable CI Artifact
- [x] **Closed Attribution & Accounting Across All Prior Suites (`FUZZ_VERIFICATION.md`, `THIRD_PARTY_BENCHMARKS.md`)**:
  - 5-way ablation: `A→E -41.6%`, `B→E -32.3%`, `C→E -29.7%`, `+318/500 (+63.6 pp)` PD × 3rd-order interaction, `FAIL_NONPANIC | PANIC` split
  - 10,002 malformed mutations closed exactly: `8,909 + 899 + 194 = 10,002` (`0` panics, `0` silent false `Solved`); both uncertified cases of 3,000 differential fuzz (`lp_scaled_rankdef_425` & `pow_cone_extreme_324`) documented verbatim
  - 48 Core Real Files (`1.36×` Cold / `1.30×` Warm `n=20`): `42/48` `KKT`, `39/48` `DIMACS`, `37/48` `BOTH` vs Rust Best-of-Cfg `44/48` + 12 Hard: `9/12` `PASS`, `1` `TIMEOUT`, `2` `SIZE_GUARD`
- [x] **Strict Multi-Target CI + Mechanical Boolean & Cross-Doc Auditor**:
  - `moon fmt --check`, `moon info`, `moon check --deny-warn --target all` (`0` warnings)
  - `moon test --target all --release` (**`135 / 135` passed, `0` failed**, incl. compiled `README.mbt.md` `mbt check` Quick Start) across **3 OS × 4 Targets = 12 / 12 GREEN**
  - **`91.9%` overall line coverage (`93.1%` core)**
- [x] **Live Browser Wasm Workbench v5 (`v0.9.1` Hardened Verifier Embedded)**:
  - `docs/demo/clarabel_demo.wasm`: **`513.4 KB` raw / `227.8 KB` gzip / `177.2 KB` Brotli** (equal-footing comparison vs Rust `713.1 KB` raw / `189.4 KB` gz no-SDP stub in `BENCHMARKS.md`); live `GenPowerCone Reversal Lab` on GitHub Pages + isolated `mooncakes.io@0.9.1` consumer verified.

## 2. Publish Command

```bash
moon login && moon publish
```
