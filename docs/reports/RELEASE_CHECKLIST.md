# Mooncakes.io Release Verification Checklist (`zhangjie520/clarabel` v0.13.0)

Final release verification ledger for publishing `zhangjie520/clarabel@0.13.0` (`moonc v1.0.0-rc3+59b6157b9`; raw cross-platform JSON receipts in `benchmarks/v100_linux_wasm/` + Linux x86_64 CI Run `52980772781`) to [mooncakes.io](https://mooncakes.io/docs/zhangjie520/clarabel) and confirming the live pure-Wasm browser workbench on GitHub Pages.

## 1. Automated Engineering, Mathematical Audit & Verification Gates (Verified)

- [x] **78 Unmodified Real-World Standard Files Achieve Higher Verified Pass Counts Across All 4 Canonical Strictness Tiers** ([`THIRD_PARTY_BENCHMARKS.md`](./THIRD_PARTY_BENCHMARKS.md), [`PREREGISTRATION_UNSEEN_18.md`](./PREREGISTRATION_UNSEEN_18.md)):
  - **48 Core Real Files (`1.07×` Cold / `1.13×` Warm `n=20` Mac; `1.18×` / `1.22×` Linux x86_64)**: **`46/48` `KKT_1E6` · `41/48` `BOTH_1E6` · `40/48` `STRICT_1E6` · `27/48` `CERT_1E8`** (`16/16` LP, `16/16` QP, **`14/16` SDPLIB `KKT_1E6` / `10/16` `STRICT_1E6` at `0.82×` Cold / `0.87×` Warm Mac, `0.93×` Cold Linux**) vs Rust Default `41/37/36/27` and Rust Best-of-Config `44/38/37/27` Mac (`43/39/38/27` Linux).
  - **12 Hard / Large Files (30 s cap, `0` overruns)**: **`10/12` `KKT_1E6` · `9/12` `BOTH_1E6` · `8/12` `STRICT_1E6` · `5/12` `CERT_1E8`** (`0` `SIZE_GUARD`; `arch0` `1.87 s` Mac / `2.57 s` Linux `2.55e-9`, `theta1` `33.2 ms` `15.5×` Mac / `17.3×` Linux faster; `pilot87` `4.41 s` Mac / `6.09 s` Linux; `theta6` `300×300` solves in `43.0 s` `2.92e-9` under 60 s where Rust hits `> 62 s` OS timeout / Linux OOM `16.3 GB`).
  - **18 Pre-Registered Unseen Holdout (locked at `f51554f` before `v0.12.0+` solver edits)**: **`16/18` `KKT_1E6` · `16/18` `BOTH_1E6` · `14/18` `STRICT_1E6` · `10/18` `CERT_1E8`** vs Rust Default & Best `16/14/12/7` (`theta2` `290.3 ms` Mac / `376.7 ms` Linux = `50.8×` / `49.8×` faster; `gpp124-1` `775.7 ms` / `1.05 s` `STRICT_1E6` vs Rust `TIMEOUT`; `control4` `419.4 ms` `39,000×` tighter; `500×500` `mcp500-1` `3.10 s` / `4.10 s` `2.94e-9`).
  - **Combined 78 Real Files**: **`72/78` `KKT_1E6` · `66/78` `BOTH_1E6` · `62/78` `STRICT_1E6` · `42/78` `CERT_1E8`** (`43/78` `DIMACS ≤ 1e-8`) vs Rust Default `67/60/56/37` and Rust Best `70/61/57/37` Mac (`69/62/58/37` Linux).
- [x] **Mixed-Cone `PSD(300..512) + Zero/SOC`, `GenPowerCone` Engine & Verifier Hardening**:
  - **Mixed `PSD(300..512) + Zero/SOC` (5 GiB cap)**: `6/6` `CERT_1E8` Mac / `5/6` Linux (`0` overruns) vs Rust `6/6` `OOM_OR_ABORT` (`SIGABRT`).
  - **4 Real-Data `GenPow` Apps**: `4/4` `CERT_1E8` (`max_rel <= 6.88e-9`, `dimacs_rel <= 8.82e-9`) vs Rust Default `1/4` / BestFixed `2/4`.
  - **Pre-Registered Blind 100 (`0b8d623` → `seed=20270601`)**: Linux **`88/90 (97.8%)`** (`83/90` `1e-8`, `0` panics) vs Rust Default `55/90` (`1` panic) & BestFixed `59/90` (`1` panic, $p = 2.98\times 10^{-8}$); Mac **`87/90 (96.7%)`** (`0` non-panic `FAIL`, `0` panics) vs Rust BestFixed `61/90` ($p = 2.16\times 10^{-7}$).
  - **50-Digit Math Audit, Z3 Formal Invariants & Adversarial Verifier**: `100/100` $H_{\text{PD}} \succ 0$ (`audit_genpow_high_precision.py`); **`15 / 15` Z3 `moon prove`** proofs (`verified/invariants.mbt`); **`0 / 235` false `PASS`** + **`37 / 37` metamorphic & split-cone invariance checks** (`test_verifier_adversarial.py`).
- [x] **Standalone Pure-MoonBit Judge CLI (`cmd/judge_bench`) & Multi-Target CI**:
  - `moon run --target native --release cmd/judge_bench -- --input <dir> --tol 1e-8 --json out.json` verified with strict `PASS_STRICT` / `PASS_1E6` / `KKT_ONLY_1E6` / `RAY_CERT` / `NON_PASS` separation.
  - `moon fmt --check`, `moon info`, `moon check --deny-warn --target all` (`0` warnings on `moonc v1.0.0-rc3`).
  - `moon test --target all` (debug) AND `moon test --target all --release`: **`143 / 143` native (`142 / 142` `wasm`, `wasm-gc`, `js`) passed, `0` failed** across **3 OS (`ubuntu-latest`, `macos-latest`, `windows-latest`) × 4 Targets = 12 / 12 GREEN**.
- [x] **Live Offline Browser Wasm Studio (`v0.13.0`, compiled with `moonc v1.0.0-rc3`)**:
  - Linear `docs/demo/clarabel_demo.wasm`: **`625,339` bytes (`610.7 KB` raw / `238.4 KB` gzip / `186.7 KB` Brotli)**; `wasm-gc`: **`604,742` bytes (`590.6 KB` raw / `208.8 KB` gzip / `162.9 KB` Brotli)**; `node docs/demo/verify_wasm_demo.mjs` PASS; Chrome `1440`/`390`/`320` `0` console errors & `0` overflow; isolated `mooncakes.io@0.13.0` consumer verified.

## 2. Publish Command

```bash
moon login && moon publish
```
