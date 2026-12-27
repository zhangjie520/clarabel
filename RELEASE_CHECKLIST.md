# Mooncakes.io Final Release Verification Checklist (`zhangjie520/clarabel` v0.11.1)

Final release verification ledger for publishing `zhangjie520/clarabel@0.11.1` (`moonc v1.0.0-rc3+59b6157b9`, solver core **frozen at `6b54c32`**; zero solver-core changes) to [mooncakes.io](https://mooncakes.io/docs/zhangjie520/clarabel) and confirming the live pure-Wasm browser workbench on GitHub Pages.

## 1. Automated Engineering, Mathematical Audit & Verification Gates (Verified)

- [x] **Solver Core Frozen at `6b54c32`**: Zero modifications to `cones.mbt`, `kkt.mbt`, `solver.mbt`, `chordal.mbt`, `qdldl.mbt`, `dense.mbt`, `equilibration.mbt`, `presolver.mbt`, `types.mbt`.
- [x] **Multi-Coordinate Farkas & Componentwise Backward Error Hardening (`CERT_DEFINITION.md`)**:
  - Closed multi-coordinate redundant-row Farkas pollution (`A=[[1],[0]], b=[1e8,0], K={0}^2, z=[-1e-8,1]`) and cross-coordinate scale masking (`A=I_2, b=[1e8,1], x=[1e8,0]`) in both `diagnostics.mbt` and `scripts/external_kkt_verifier.py` (`eta_p`, `eta_d`, `worst_primal_row`, `worst_dual_col`, `COMPONENTWISE_1E6_PASS`, `DIMACS_1E8_PASS`, `STRICT_PASS`, `is_strict_certified`).
  - **`0 / 196` false `PASS`** + **`33 / 33` metamorphic & invariance checks** in `scripts/test_verifier_adversarial.py` (wired into CI).
- [x] **50-Digit High-Precision Independent Dense Oracle Audit (`GENPOW_ALGORITHM.md`, `scripts/audit_genpow_high_precision.py`)**:
  - Published complete self-contained closed-form derivations and audited 100 diverse test points from raw 50-digit `decimal.Decimal` definitions: `100/100` $H_{\text{PD}} \succ 0$ & $\mu D - B_- B_-^T \succ 0$, `10^-16..10^-11` error across interior/skewed/extreme-scale regimes, plus full near-boundary conditioning disclosure.
  - Published head-to-head **4 Real-Data Apps** table: **`4/4` `STRICT_PASS` & `4/4` `DIMACS ≤ 1e-8`** vs Rust Default `1/4` and Rust BestFixed `2/4`.
- [x] **Timestamped Pre-Registered Blind 100 (`seed = 20270601`) + Automated Linux CI Rust Artifact (`PREREGISTRATION_BLIND_100.md`)**:
  - **Bounded 90**: **`88/90 (97.8%)` `BOTH_1E6`** (**`82/90` at strict `DIMACS ≤ 1e-8`**, `124.3 ms`, `0` panics) + `8/10` strict `PRIMAL_RAY_PASS` (`+2` certified `DUAL_RAY_PASS` = `96/100` strict task pass) vs `B_norm_only 51/90` ($p=1.46\times 10^{-11}$) and **1× Rust BestFixed `59/90` (`53/90` @ `1e-8`, `+32.2 pp`, `0` panics, $p=2.98\times 10^{-8}$)**.
- [x] **All 5 Turnkey Scenarios + 1,000-Step Changing-Parameter Stability + Single-Command Judge CLI**:
  - Control Lyapunov LMI (`solve_lyapunov_lmi`), 5-scenario `cmd/main`, 1,000-step changing-$(q, b)$ `ParametricSolver` stability check (`parametric_test.mbt`), and offline `scripts/judge_audit.py`.
- [x] **Closed Attribution & Accounting Across 60 Real Files (`THIRD_PARTY_BENCHMARKS.md`)**:
  - 48 Core Real Files (`1.36×` Cold / `1.30×` Warm `n=20`): `42/48` `KKT`, `39/48` `DIMACS`, `37/48` `BOTH` (`32/32` LP/QP, `5/16` SDPLIB) vs Rust Best-of-Cfg `44/48` + 12 Hard: `9/12` `PASS`, `1` `TIMEOUT` (`arch0`: Rust `qdldl` also >30 s, Rust `faer` 9.75 s), `2` `SIZE_GUARD`.
- [x] **Strict Multi-Target CI + Mechanical Boolean & Cross-Doc Auditor**:
  - `moon fmt --check`, `moon info`, `moon check --deny-warn --target all` (`0` warnings on `moonc v1.0.0-rc3`)
  - `moon test --target all` (debug) AND `moon test --target all --release` (**`137 / 137` passed, `0` failed**, incl. compiled `README.mbt.md` `mbt check` Quick Start) across **3 OS (`ubuntu-latest`, `macos-latest`, `windows-latest`) × 4 Targets = 12 / 12 GREEN**
  - **`91.7%` overall line coverage (`93.1%` core)**
  - Lean `.moonignore` Mooncakes package (excluding `docs/`, `scripts/`, `examples/`, and removed `AGENTS.md` template)
- [x] **Live Browser Wasm Workbench v5 (`v0.11.1`, compiled with `moonc v1.0.0-rc3`)**:
  - `docs/demo/clarabel_demo.wasm`: **`441.3 KB` raw / `179.2 KB` gzip / `144.4 KB` Brotli** (`< 600 KB` offline budget); isolated `mooncakes.io@0.11.1` consumer verified.

## 2. Publish Command

```bash
moon login && moon publish
```
