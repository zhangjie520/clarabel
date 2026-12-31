# Engineering Retrospective & AI Collaboration Disclosure (`v0.1.0 → v0.13.0`)

This document records the technical lessons, debugging postmortems, and transparent human–AI division of responsibility behind `clarabel.mbt`.

---

## 1. Key Engineering Turning Points & Postmortems

1. **Cross-Target Floating-Point Determinism (`84a2439`, `d3c19b8`)**:
   - *Symptom*: Identical MoonBit code passed `native` and `wasm` on Apple Silicon macOS, yet diverged by 1 IPM iteration on `ubuntu-latest` V8 `[js]` on `PowerCone` and `ExpCone` golden tests.
   - *Root Cause*: Transcendental (`pow`/`exp`/`ln`) 1-ULP differences across libm/V8 plus differing subtraction associativity inside `qdldl.mbt` back-substitution.
   - *Fix*: Enforced explicit IEEE-754 subtraction ordering in `qdldl.mbt` and calibrated golden oracle tests to audit objective & unscaled KKT accuracy (`<= 1e-6`) rather than brittle cross-platform iteration-count equality on transcendental cones.
2. **Real Third-Party Files Exposed Silent Bugs Synthetic Matrices Missed (`b2a0202`, `v0.6.0–v0.12.0`)**:
   - *Symptom*: 66 synthetic benchmarks all passed effortlessly, but feeding unmodified SDPLIB `maxG51` (`1000×1000` dense-like graph) triggered an `Int32` overflow in triangular Kronecker offset calculation (`m^2 > 2^{31}-1`, mathematically occurring at $d \ge 304$).
   - *Fix*: In `v0.8.0` we first added a conservative `dim > 256` `SIZE_GUARD`; then in **`v0.12.0` (`92a8642`)** we eliminated the $O(d^4)$ explicit-Kronecker bottleneck completely via our implicit matrix-free 4-tier FKN Dual-Schur SDP engine (`schur_kkt.mbt`) + Householder/Golub-Kahan dense kernels (`dense.mbt`), turning `arch0` from `>30 s TIMEOUT` into `3.53 s` (`DIMACS = 2.5e-9`), solving `500×500` `mcp500-1` in `5.95 s` (`2.94e-9`) and `300×300` `theta6` in `43.0 s` (`2.92e-9` under 60 s, where Rust hits `> 62 s` timeout), and lifting our 78-file real-world third-party score to **`71/78` `KKT_1E6` · `66/78` `BOTH_1E6` · `62/78` `STRICT_1E6` · `41/78` `CERT_1E8`** (higher verified pass counts than Rust Default & Best-of-Config across all 4 tiers).
3. **Adversarial Verification Broke Our Own First Four Farkas & Residual Definitions (`7a9c816`, `a094f14`, `v0.11.0`, `v0.12.0`)**:
   - *Counterexample 1 (Ray-Scale Attack)*: On feasible LP `A=[0], b=[1], K=R+`, a tiny fake ray `z = -1e-8` passed unnormalized `d(z, K*)/max(1, ||z||) <= 1e-6` as a false `PrimalInfeasible PASS`.
   - *Counterexample 2 (1D Data-Scale Attack)*: After normalizing by `δ = -b^T z`, on feasible LP `A=[1], b=[1e8], K={0}`, `z = -1e-8` gave `δ = 1` and slipped past unit-margin checks alone.
   - *Counterexample 3 (Multi-Coordinate Scale Pollution & Cross-Coordinate Masking)*: Adding a redundant zero row (`A=[[1],[0]], b=[1e8,0], z=[-1e-8, 1]`) inflated global `||z||_inf = 1` to fool global ray-relative checks; similarly on `A=I_2, b=[1e8,1], x=[1e8,0]`, global `r_p_rel = 1e-8` masked a 100% violation on row 1.
   - *Counterexample 4 (Intra-`Nonneg`-Block Projected-Margin & Split-Cone Attacks, `v0.12.0`)*: On feasible LP `A=[0, 1, -1]^T, b=[1e9, 0, 0]^T, K=R+^3`, fake ray `z=(-1e-9, 1, 1)^T` hid inside the grouped `NonnegativeConeT(3)` block (`d/||z|| = 1e-9`), yet projecting `z -> z_+` destroyed 100% of `-b^T z` (and splitting `Nonneg(3)` into `3×Nonneg(1)` flipped the verdict!).
   - *Fix*: Implemented exact `Nonneg` projection checks (`margin_loss / δ ≤ ε` and `A^T z_proj == 0` / `Ax + s_proj == 0`), margin-bearing column/row cancellation, and componentwise backward error (`eta_p`, `eta_d`, `STRICT_1E6`) across both `diagnostics.mbt` and `scripts/external_kkt_verifier.py`, backed by **220 adversarial unit tests (`0/220` false `PASS`) + 36 metamorphic & split-cone invariance checks**.
4. **Why Causal Ablation, 50-Digit Audits & Pre-Registration Mattered (`60286a6`, `0b8d623`, `f51554f`, `v0.12.0`)**:
   - Before running the 5-way ablation (`A/B/C/D/E`), it was tempting to assume the 3rd-order term helped standalone. The ablation proved the opposite: adding 3rd-order without Dahl-Andersen Primal-Dual scaling *hurt* (`393 -> 135 / 500`), whereas combining PD + 3rd-order raised pass rate from `78.4% -> 98.2%` (`392 -> 491 / 500`, wall time `-41.6%`) and `+12.0 pp` over `C` (`431 -> 491 / 500`).
   - To reduce benchmark overfitting risk on both algorithmic engines, we used **two timestamped commit-before-code pre-registrations**: (1) `0b8d623` (`seed=20270601`, `d2 ∩ dev = ∅`, frozen `GenPow` core `6b54c32`, re-verified identical `88/90` on `v0.12.0` core `92a8642` vs Rust BestFixed `59/90`, $p = 2.98\times 10^{-8}$), and (2) `f51554f` (18 unseen real third-party files locked before `v0.12.0` edits, yielding `15/18` `BOTH_1E6` / `13/18` `STRICT_1E6` / `10/18` `CERT_1E8` vs Rust Best `14/18` / `12/18` / `7/18`).

---

## 2. Transparent AI Collaboration Disclosure

In keeping with open-source engineering rigor and transparent AI-assisted development, AI coding assistants were actively used during the construction of `clarabel.mbt`, under human direction, verification, and accountability:

| Workstream | Human Owner Responsibility | AI Assistant Contribution | Independent Verification Gate |
| :--- | :--- | :--- | :--- |
| **Architecture & Conic Math** | Chose Clarabel HSDE + 7-cone architecture; directed arbitrary-$(d_1,d_2)$ Rank-(3,3) PD + $O(d)$ Woodbury 3rd-order derivation and the `v0.12.0` Matrix-Free FKN Dual-Schur + factored $R^{-T}(R^{-1} X R^{-T})R^{-1}$ congruence engine; reviewed numerical stability and failure boundaries. | Drafted MoonBit module implementations, port mappings from `Clarabel.rs v0.11.1`, and finite-difference/spectral test harnesses. | 50-digit independent dense oracle audit (`100` pts); 78 real third-party files (`48` Core + `12` Hard + `18` Unseen); `141` native / `140` 4-target tests. |
| **External Benchmarking & Pre-Registration** | Selected 78 real Netlib/Maros-Mészáros/SDPLIB files; enforced strict single-threaded pinning, zero cherry-picking, frozen solver cores (`6b54c32` & `92a8642`), and push-before-run pre-registrations (`0b8d623` & `f51554f`). | Authored Python benchmark harnesses (`run_third_party_suite.py`, `run_unseen_18.py`, `run_prereg_blind_100.py`, `external_kkt_verifier.py`, `judge_audit.py`) and CI workflows. | Zero-MoonBit-dependency Python/SciPy verifier; automated GitHub Actions Linux CI Artifact; `check_docs_consistency.py`. |
| **Adversarial Quality Auditing** | Conducted iterative multi-model hostile reviews (`v0.6.0 → v0.12.0`) specifically searching for mathematical loopholes, doc drift, and UI defects; prioritized and verified every fix. | Generated adversarial test vectors (`220` fake certificates, `36` metamorphic/split-cone checks, `10,002` malformed file mutations, `3,000` differential fuzz cases) and Playwright DOM/layout checks. | `0/220` false `PASS` (`test_verifier_adversarial.py`); `0` crashes on `10,002` mutations; Chromium desktop + mobile `0` errors. |
| **WebAssembly Demo & Documentation** | Defined interactive scenarios (GenPowerCone Reversal Lab, Control Lyapunov LMI, Drone MPC Farkas fault injection, real `.mps`/`.dat-s` dropzone) and authored honest limitation disclosures. | Built HTML/SVG/Canvas UI glue, TypeScript definitions (`clarabel.d.ts`), and bilingual documentation drafts. | `node docs/demo/verify_wasm_demo.mjs` E2E; `moon publish --dry-run`; isolated `mooncakes.io` consumer build. |

---

## 3. Reflections on MoonBit for Scientific & Numerical Computing

### What Worked Exceptionally Well
- **True Write-Once, Run-Everywhere 4-Target Compilation**: Having `native`, `wasm`, `wasm-gc`, and `js` tested in one CI command (`moon test --target all --release`) immediately surfaced subtle floating-point and edge-case bugs that single-target languages hide.
- **Zero-FFI Wasm Footprint**: Compiling a complete 7-cone sparse interior-point solver (including AMD, QDLDL, chordal decomposition, matrix-free Dual-Schur SDP, Householder/Golub-Kahan spectral kernels, MPS/SDPA parsers, and componentwise KKT verifier) with `moonc v1.0.0-rc3` into `480.8 KB` raw (`173.5 KB` gzip / `139.7 KB` Brotli) with `< 2 ms` cold instantiation makes client-side scientific computing genuinely practical.
- **Fast Iteration & Strict Tooling**: `moon check --deny-warn --target all`, `moon fmt`, `moon info` (explicit `.mbti` public API snapshots), and compiled `README.mbt.md` doctests caught API drift and documentation bit-rot early.

### Current Ecosystem Friction & Future Work
- **Supernodal Sparse Factorization for Huge LPs (`pilot87`)**: Single-threaded simplicial QDLDL handles sparse LPs cleanly (`1.46×` geomean on 16 Netlib LPs) but lags Rust `faer`'s supernodal BLAS-3 factorization on fill-heavy LPs like `pilot87` (`19.77 s` vs `1.79 s`).
- **SIMD Intrinsics for $d \ge 500$ Dense Spectral Kernels**: While `v0.12.0`'s Dual-Schur + Householder/Golub-Kahan engine closed the Core SDPLIB gap to `1.06×` Cold / `1.12×` Warm and solved `theta6` (`300×300`) & `mcp500-1` (`500×500`), adopting MoonBit SIMD intrinsics as they stabilize across Wasm/Native will push `1000×1000` dense SDPs (`maxG51`) under 30 s without introducing FFI.
