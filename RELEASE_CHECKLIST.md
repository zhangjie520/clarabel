# Mooncakes.io Release & Verification Checklist (`zhangjie520/clarabel` v0.9.0)

Final release verification ledger for publishing `zhangjie520/clarabel@0.9.0` to [mooncakes.io](https://mooncakes.io/docs/zhangjie520/clarabel) and confirming the live pure-Wasm browser workbench on GitHub Pages.

## 1. Automated Engineering & Scientific Gates (Verified)

- [x] **MoonBit primary language & toolchain**: 100% pure MoonBit, zero FFI, `moonc >= 1.0.0-rc1` (verified across Linux, macOS, Windows).
- [x] **`moon.mod` metadata & OSI attribution**: `name = "zhangjie520/clarabel"`, `version = "0.9.0"`, `license = "Apache-2.0"`, `LICENSE` + `NOTICE` (`oxfordcontrol/Clarabel.rs v0.11.1`).
- [x] **Unified-Scale Verifier Hardening & Adversarial Suite (`CERT_DEFINITION.md`)**:
  - Closed the 1D feasible LP Farkas scale-mismatch attack (`A=[0], b=[1], z=-1e-8`) in both `scripts/external_kkt_verifier.py` and `diagnostics.mbt` via strict unit-$\delta$ normalization
  - Mutually exclusive verdict priority (`FAIL` → `LARGE_SCALE_UNVERIFIED` → `PASS` → `REDUCED` → `FAIL`), renamed `UNATT_INF` → `LARGE_SCALE_UNVERIFIED` and `MEM_LIMIT` → `SIZE_GUARD` (capability bound `dim <= 256`, not OOM), explicit `KKT_PASS` / `DIMACS_1E6_PASS` / `BOTH_PASS` columns
  - **`0 / 122` false `PASS`** + `18/18` scale-invariance & priority assertions in `scripts/test_verifier_adversarial.py` (wired into CI)
- [x] **`GenPowerCone` Causal Ablation, 300-Case Held-Out & 4 Real-Data Apps (`FUZZ_VERIFICATION.md`)**:
  - Independent `< 1e-10` 4th-order central FD derivative proof in `clarabel_wbtest.mbt`
  - **5-way same-solver ablation (500 hard cases, 1-thread)**: `A_orig 392/500` → `B_norm 393/500` → `C_norm_pd 431/500` → `E_full 491/500` (`-41.6%` time, `0` panics; `D_norm_3rd_no_pd 135/500`) vs Rust Default `425/500`, Rust BestFixed `447/500`, Rust Oracle-4 `461/500`
  - **Frozen 300-case OOD Held-Out (`seed=20270101`, zero tuning)**: **`286/300` (`95.3%`) `BOTH_PASS`** (`0` panics; `d2 ∈ {32,64,128}`: `46/50` vs `B` `12/50` & Rust BestFixed `19/50`) vs Rust Default `241/300` / BestFixed `259/300` / Oracle-4 `268/300`
  - **4 real-data apps (`examples/genpow_apps/`)**: **`4 / 4` `PASS`** vs `B` `1/4`, Rust Default `1/4`, Rust Oracle-4 `2/4`; all non-PASS failure magnitudes disclosed + honest reverse-failure `gp500_172` committed
- [x] **60 Unmodified Real-World Standard Files (`THIRD_PARTY_BENCHMARKS.md`, single-threaded `n=5` Cold / `n=20` Warm)**:
  - **48 Core**: **`42/48` `KKT_PASS`** (`39` `DIMACS≤1e-6`, `37` `BOTH_PASS`) vs Rust Best-of-Config `44/48`, **`1.36×` Cold / `1.30×` Warm (`n=20`)**
  - **12 Hard / Large Stress (30 s cap)**: **`9/12` `PASS`**, `1` `TIMEOUT` (`arch0`), `2` `SIZE_GUARD` (`theta6`, `maxG51`), `0` crashes
- [x] **Strict Multi-Target CI + Cross-Doc Single-Source-of-Truth Gate**:
  - `moon fmt --check`, `moon info`, `moon check --deny-warn --target all` (`0` warnings)
  - `moon test --target all --release` (**`135 / 135` passed, `0` failed**, incl. compiled `README.mbt.md` Quick Start doctest) across **3 OS × 4 Targets = 12 / 12 GREEN**
  - **`91.9%` overall line coverage (`93.0%` core)**
  - `python3 scripts/check_docs_consistency.py` enforcing exact `1.36×` Cold / `1.30×` Warm cross-doc match, 60-row monotonicity, zero stale labels (`UNATT_INF`/`MEM_LIMIT`/`120fps`/`immune to`), and zero path leaks
- [x] **Live Browser Wasm Workbench v5 (`GenPowerCone Reversal Lab` + 4-Column Portability Table)**:
  - `docs/demo/clarabel_demo.wasm`: **`511.5 KB` raw / `226.9 KB` gzip / `176.5 KB` Brotli**; Chromium audit at `1280×800` & `390×844` verified `0` console/page errors, `0 px` overflow, cold TTI `578.9 ms`, Wasm init `1.90 ms`, `gp500_112` `2.10 ms` E2E, `control1` SDP `7.40 ms` E2E, live `Norm / PD / 3rd` toggles, and updated `docs/demo/demo_preview.gif`
- [x] **Isolated External Consumer Verification & Live Registry/Pages**: Verified via `mooncakes.io@0.9.0` (`examples/mooncakes-consumer/`) and live GitHub Pages (`https://zhangjie520.github.io/clarabel/demo/`).

## 2. Publish Command

```bash
moon login && moon publish
```
