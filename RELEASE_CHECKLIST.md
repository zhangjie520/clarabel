# Mooncakes.io Release Verification Checklist (`zhangjie520/clarabel` v0.10.0)

Release verification ledger for publishing `zhangjie520/clarabel@0.10.0` (solver core **frozen at `6b54c32`**; zero solver-core changes) to [mooncakes.io](https://mooncakes.io/docs/zhangjie520/clarabel) and confirming the live pure-Wasm browser workbench on GitHub Pages.

## 1. Automated Engineering, Explainability & Scientific Gates (Verified)

- [x] **Solver Core Frozen at `6b54c32`**: Zero modifications to `cones.mbt`, `kkt.mbt`, `solver.mbt`, `chordal.mbt`, `qdldl.mbt`, `dense.mbt`, `equilibration.mbt`, `presolver.mbt`, `types.mbt`.
- [x] **All 5 Turnkey Scenarios Complete (`scenarios.mbt`, `cmd/main/main.mbt`)**:
  - Added Control-System Continuous-Time Lyapunov Stability LMI SDP (`build_lyapunov_lmi_problem`, `solve_lyapunov_lmi`) cross-verified to `7.79e-9` / `3.33e-10` vs `Clarabel.rs v0.11.1` & `scipy.linalg.solve_continuous_lyapunov`, including certified Farkas instability proof for unstable negative-damping systems.
  - Showcased all 5 scenarios including `sweep_markowitz_frontier` in `cmd/main/main.mbt`.
- [x] **Explainability & Architecture Documentation Suite**:
  - Added [`ARCHITECTURE.md`](./ARCHITECTURE.md), [`GENPOW_ALGORITHM.md`](./GENPOW_ALGORITHM.md), [`RETROSPECTIVE.md`](./RETROSPECTIVE.md) (with explicit AI Collaboration Disclosure), and [`CHANGELOG.md`](./CHANGELOG.md); upgraded bilingual 30-second overview in [`README.mbt.md`](./README.mbt.md) & [`README_zh.md`](./README_zh.md).
- [x] **Dual-Check Data-Scale Farkas Hardening & 158-Case Adversarial Suite (`CERT_DEFINITION.md`)**:
  - **`0 / 158` false `PASS`** + **`27 / 27`** scale-invariance, dual-direction `KKT`/`DIMACS` separation & priority checks in `scripts/test_verifier_adversarial.py` (wired into CI).
- [x] **Timestamped Pre-Registered Blind 100 (`seed = 20270601`) + Automated Linux CI Rust Artifact (`PREREGISTRATION_BLIND_100.md`)**:
  - **Bounded 90**: **`88/90 (97.8%)` `BOTH_PASS`** (`124.3 ms`, `0` panics) vs `B_norm_only 51/90` ($p=1.46\times 10^{-11}$), 1× Rust Default `52/90` (`0` panics, $p=2.91\times 10^{-11}$), and **1× Rust BestFixed `59/90` (`+32.2 pp`, `0` panics, $p=2.98\times 10^{-8}$)**; reproduced automatically on `ubuntu-latest` CI.
- [x] **Closed Attribution & Accounting Across All Real & Synthetic Suites (`FUZZ_VERIFICATION.md`, `THIRD_PARTY_BENCHMARKS.md`)**:
  - 48 Core Real Files (`1.36×` Cold / `1.30×` Warm `n=20`): `42/48` `KKT`, `39/48` `DIMACS`, `37/48` `BOTH` vs Rust Best-of-Cfg `44/48` + 12 Hard: `9/12` `PASS`, `1` `TIMEOUT`, `2` `SIZE_GUARD`.
- [x] **Strict Multi-Target CI + Mechanical Boolean & Cross-Doc Auditor**:
  - `moon fmt --check`, `moon info`, `moon check --deny-warn --target all` (`0` warnings)
  - `moon test --target all --release` (**`136 / 136` passed, `0` failed**, incl. compiled `README.mbt.md` `mbt check` Quick Start) across **3 OS × 4 Targets = 12 / 12 GREEN**
  - **`91.7%` overall line coverage (`93.1%` core)**
- [x] **Live Browser Wasm Workbench v5 (`v0.10.0` Control Lyapunov LMI + Custom Export)**:
  - `docs/demo/clarabel_demo.wasm`: **`530.8 KB` raw / `235.5 KB` gzip / `182.3 KB` Brotli** (`< 600 KB` offline budget); Playwright desktop (`1280×800`) + mobile (`390×844`) `0` console errors / `0 px` overflow; isolated `mooncakes.io@0.10.0` consumer verified.

## 2. Publish Command

```bash
moon login && moon publish
```
