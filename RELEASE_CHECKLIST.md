# Mooncakes.io Release Verification Checklist (`zhangjie520/clarabel` v0.12.0)

Final release verification ledger for publishing `zhangjie520/clarabel@0.12.0` (`moonc v1.0.0-rc3+59b6157b9`, core solver frozen at `92a8642` before running Pre-Registered Unseen 18) to [mooncakes.io](https://mooncakes.io/docs/zhangjie520/clarabel) and confirming the live pure-Wasm browser workbench on GitHub Pages.

## 1. Automated Engineering, Mathematical Audit & Verification Gates (Verified)

- [x] **78 Unmodified Real-World Standard Files Achieve Higher Verified Pass Counts Across All 4 Canonical Strictness Tiers** ([`THIRD_PARTY_BENCHMARKS.md`](./THIRD_PARTY_BENCHMARKS.md), [`PREREGISTRATION_UNSEEN_18.md`](./PREREGISTRATION_UNSEEN_18.md)):
  - **48 Core Real Files (`1.16×` Cold / `1.17×` Warm `n=20`)**: **`46/48` `KKT_1E6` · `42/48` `BOTH_1E6` · `41/48` `STRICT_1E6` · `26/48` `CERT_1E8`** (`16/16` LP, `16/16` QP `1.00×` Cold, **`14/16` SDPLIB `KKT_1E6` / `10/16` `STRICT_1E6` at `1.06×` Cold / `1.12×` Warm**) vs Rust Default `40/37/36/27` and Rust Best-of-Config `44/38/37/27`.
  - **12 Hard / Large Files (30 s cap)**: **`10/12` `KKT_1E6` · `9/12` `BOTH_1E6` · `8/12` `STRICT_1E6` · `5/12` `CERT_1E8`** (`0` `SIZE_GUARD`; `arch0` `3.53 s` `2.5e-9`, `theta1` `50.5 ms` `9.5×` faster; `theta6` `300×300` solves in `43.0 s` `2.92e-9` under 60 s where Rust hits `> 62 s` OS timeout).
  - **18 Pre-Registered Unseen Holdout (locked at `f51554f` before solver edits)**: **`15/18` `KKT_1E6` · `15/18` `BOTH_1E6` · `13/18` `STRICT_1E6` · `10/18` `CERT_1E8`** vs Rust Default `14/13/11/7` and Rust Best `16/14/12/7` (`theta2` `35.6×` faster, `control4` `24,600×` tighter, `500×500` `mcp500-1` `5.95 s` `2.94e-9`).
  - **Combined 78 Real Files**: **`71/78` `KKT_1E6` · `66/78` `BOTH_1E6` · `62/78` `STRICT_1E6` · `41/78` `CERT_1E8`** vs Rust Default `64/59/55/37` and Rust Best `70/61/57/37`.
- [x] **Zero-Regression on `GenPowerCone` Engine & Verifier Hardening**:
  - **4 Real-Data `GenPow` Apps**: `4/4` `CERT_1E8` (`max_rel <= 6.88e-9`, `dimacs_rel <= 8.82e-9`) vs Rust Default `1/4` / BestFixed `2/4`.
  - **Pre-Registered Blind 100 (`0b8d623` → `seed=20270601`)**: `88/90 (97.8%)` `BOTH_1E6` (`82/90` `CERT_1E8`, `0` panics) vs Rust BestFixed `59/90` ($p = 2.98\times 10^{-8}$).
  - **50-Digit Math Audit & Split-Cone-Invariant Adversarial Verifier**: `100/100` $H_{\text{PD}} \succ 0$ (`audit_genpow_high_precision.py`); **`0 / 220` false `PASS`** + **`36 / 36` metamorphic & split-cone invariance checks** (`test_verifier_adversarial.py`).
- [x] **Standalone Pure-MoonBit Judge CLI (`cmd/judge_bench`) & Multi-Target CI**:
  - `moon run --target native --release cmd/judge_bench -- --input <dir> --tol 1e-8 --json out.json` verified with strict `PASS_STRICT` / `PASS_1E6` / `KKT_ONLY_1E6` / `RAY_CERT` / `NON_PASS` separation.
  - `moon fmt --check`, `moon info`, `moon check --deny-warn --target all` (`0` warnings on `moonc v1.0.0-rc3`).
  - `moon test --target all` (debug) AND `moon test --target all --release`: **`141 / 141` native (`140 / 140` all 4 targets) passed, `0` failed** across **3 OS (`ubuntu-latest`, `macos-15-intel`, `windows-latest`) × 4 Targets = 12 / 12 GREEN**.
  - **`90.8%` overall line coverage (`91.8%` core library)**.
- [x] **Live Browser Wasm Workbench v5 (`v0.12.0`, compiled with `moonc v1.0.0-rc3`)**:
  - `docs/demo/clarabel_demo.wasm`: **`480.8 KB` raw / `173.5 KB` gzip / `139.7 KB` Brotli**; isolated `mooncakes.io@0.12.0` consumer verified.

## 2. Publish Command

```bash
moon login && moon publish
```
