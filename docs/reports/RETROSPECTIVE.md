# Engineering Retrospective & AI Collaboration Disclosure (`v0.1.0 → v0.13.0`)

This document records the technical lessons, debugging postmortems, and transparent human–AI division of responsibility behind `clarabel.mbt`.

---

## 1. Key Engineering Turning Points & Postmortems

1. **Cross-Target Floating-Point Determinism (`84a2439`, `d3c19b8`)**:
   - *Symptom*: Identical MoonBit code passed `native` and `wasm` on Apple Silicon macOS, yet diverged by 1 IPM iteration on `ubuntu-latest` V8 `[js]` on `PowerCone` and `ExpCone` golden tests.
   - *Root Cause*: Transcendental (`pow`/`exp`/`ln`) 1-ULP differences across libm/V8 plus differing subtraction associativity inside `qdldl.mbt` back-substitution.
   - *Fix*: Enforced explicit IEEE-754 subtraction ordering in `qdldl.mbt` and calibrated golden oracle tests to audit objective & unscaled KKT accuracy (`<= 1e-6`) rather than brittle cross-platform iteration-count equality on transcendental cones.
2. **Real Third-Party Files Exposed Silent Bugs Synthetic Matrices Missed (`b2a0202`, `v0.6.0–v0.13.0`)**:
   - *Symptom*: 66 synthetic benchmarks all passed effortlessly, but feeding unmodified SDPLIB `maxG51` (`1000×1000` dense-like graph) triggered an `Int32` overflow in triangular Kronecker offset calculation (`m^2 > 2^{31}-1`, mathematically occurring at $d \ge 304$).
   - *Fix*: In `v0.8.0` we first added a conservative `dim > 256` `SIZE_GUARD`; in `v0.12.0–v0.13.0` we eliminated the $O(d^4)$ explicit-Kronecker bottleneck completely via our implicit matrix-free 4-tier FKN Dual-Schur SDP engine (`schur_kkt.mbt`, now also covering mixed `PSD(>256) + Zero/Nonneg/SOC`) + Householder/Golub-Kahan dense kernels (`dense.mbt`), turning `arch0` from `>30 s TIMEOUT` into `1.87 s` Mac / `2.57 s` Linux (`DIMACS = 2.55e-9`), solving `500×500` `mcp500-1` in `3.10 s` Mac / `4.10 s` Linux (`2.94e-9`) and `300×300` `theta6` in `43.0 s` (`2.92e-9` under 60 s, where Rust hits `> 62 s` timeout / Linux OOM), and lifting our 78-file real-world third-party score to **`72/78` `KKT_1E6` · `66/78` `BOTH_1E6` · `62/78` `STRICT_1E6` · `42/78` `CERT_1E8`** (`43/78` `DIMACS ≤ 1e-8`, beating Rust Default & Best-of-Config across all 4 tiers on both Mac and Linux x86_64).
3. **Adversarial Verification Broke Our Own First Five Farkas & Residual Definitions (`7a9c816`, `a094f14`, `v0.11.0–v0.13.0`)**:
   - *Counterexample 1 (Ray-Scale Attack)*: On feasible LP `A=[0], b=[1], K=R+`, a tiny fake ray `z = -1e-8` passed unnormalized `d(z, K*)/max(1, ||z||) <= 1e-6` as a false `PrimalInfeasible PASS`.
   - *Counterexample 2 (1D Data-Scale Attack)*: After normalizing by `δ = -b^T z`, on feasible LP `A=[1], b=[1e8], K={0}`, `z = -1e-8` gave `δ = 1` and slipped past unit-margin checks alone.
   - *Counterexample 3 (Multi-Coordinate Scale Pollution & Cross-Coordinate Masking)*: Adding a redundant zero row (`A=[[1],[0]], b=[1e8,0], z=[-1e-8, 1]`) inflated global `||z||_inf = 1` to fool global ray-relative checks; similarly on `A=I_2, b=[1e8,1], x=[1e8,0]`, global `r_p_rel = 1e-8` masked a 100% violation on row 1.
   - *Counterexample 4 & 5 (Intra-`Nonneg` Split-Cone & $M=2^{24}$ SOC/PSD Projected-Stationarity Attacks, `v0.12.0–v0.13.0`)*: On feasible LP `A=[0, 1, -1]^T, b=[1e9, 0, 0]^T, K=R+^3`, fake ray `z=(-1e-9, 1, 1)^T` hid inside the grouped `NonnegativeConeT(3)` block (`d/||z|| = 1e-9`), yet projecting `z -> z_+` destroyed 100% of `-b^T z`; similarly on large-weight SOC/PSD problems ($M = 2^{24}$), tiny negative cone defects canceled stationarity before projection.
   - *Fix*: Implemented exact Euclidean projection checks (`Nonneg`, `SOC`, `PSD`) for projected margin and projected stationarity (`A^T z_proj == 0` / `Ax + s_proj == 0`), margin-bearing column/row cancellation, and componentwise backward error (`eta_p`, `eta_d`, `STRICT_1E6`) across both `diagnostics.mbt` and `scripts/external_kkt_verifier.py`, backed by **235 adversarial unit tests (`0/235` false `PASS`) + 37 metamorphic & split-cone invariance checks**.
4. **Why Causal Ablation, 50-Digit Audits & Pre-Registration Mattered (`60286a6`, `0b8d623`, `f51554f`, `v0.13.0`)**:
   - Before running the 5-way ablation (`A/B/C/D/E`), it was tempting to assume the 3rd-order term helped standalone. The ablation proved the opposite: adding 3rd-order without Dahl-Andersen Primal-Dual scaling *hurt* (`393 -> 135 / 500`), whereas combining PD + 3rd-order raised pass rate from `78.4% -> 98.2%` (`392 -> 491 / 500`, wall time `-41.6%`) and `+12.0 pp` over `C` (`431 -> 491 / 500`).
   - To reduce benchmark overfitting risk on both algorithmic engines, we used **two timestamped commit-before-code pre-registrations**: (1) `0b8d623` (`seed=20270601`, `d2 ∩ dev = ∅`, verified in `v0.13.0` at **`88/90` Linux / `87/90` Mac** vs Rust BestFixed `59/90` Linux / `61/90` Mac, $p = 2.98\times 10^{-8}$ Linux / $2.16\times 10^{-7}$ Mac), and (2) `f51554f` (18 unseen real third-party files locked before `v0.12.0+` edits, yielding **`16/18` `BOTH_1E6` / `14/18` `STRICT_1E6` / `10/18` `CERT_1E8`** vs Rust Best `14/18` / `12/18` / `7/18`).

---

## 2. Transparent AI Collaboration Disclosure

In keeping with open-source engineering rigor and transparent AI-assisted development, AI coding assistants were actively used during the construction of `clarabel.mbt`, under human direction, verification, and accountability:

| Workstream | Human Owner Responsibility | AI Assistant Contribution | Independent Verification Gate |
| :--- | :--- | :--- | :--- |
| **Architecture & Conic Math** | Chose Clarabel HSDE + 7-cone architecture; directed arbitrary-$(d_1,d_2)$ Rank-(3,3) PD + $O(d)$ Woodbury 3rd-order derivation and the Matrix-Free FKN Dual-Schur + factored $R^{-T}(R^{-1} X R^{-T})R^{-1}$ congruence engine; reviewed numerical stability and failure boundaries. | Drafted MoonBit module implementations, port mappings from `Clarabel.rs v0.11.1`, and finite-difference/spectral test harnesses. | 50-digit independent dense oracle audit (`100` pts); 78 real third-party files (`48` Core + `12` Hard + `18` Unseen); `143` native / `142` 4-target tests; `15/15` Z3 `moon prove`. |
| **External Benchmarking & Pre-Registration** | Selected 78 real Netlib/Maros-Mészáros/SDPLIB files; enforced strict single-threaded pinning, zero cherry-picking, frozen solver cores, and push-before-run pre-registrations (`0b8d623` & `f51554f`). | Authored Python benchmark harnesses (`run_third_party_suite.py`, `run_unseen_18.py`, `run_prereg_blind_100.py`, `external_kkt_verifier.py`, `judge_audit.py`) and CI workflows. | Zero-MoonBit-dependency Python/SciPy verifier; automated GitHub Actions Linux x86_64 CI Artifact (`52980772781`); `check_docs_consistency.py`. |
| **Adversarial Quality Auditing** | Conducted iterative multi-model hostile reviews (`v0.6.0 → v0.13.0`) specifically searching for mathematical loopholes, doc drift, and UI defects; prioritized and verified every fix. | Generated adversarial test vectors (`235` fake certificates, `37` metamorphic/split-cone checks, `10,002` malformed file mutations, `3,000` differential fuzz cases) and Playwright DOM/layout checks. | `0/235` false `PASS` (`test_verifier_adversarial.py`); `0` crashes on `10,002` mutations; Chrome desktop + mobile `0` errors. |
| **WebAssembly Demo & Documentation** | Defined interactive scenarios (Control Lyapunov LMI, GenPowerCone Reversal Lab, Drone MPC Farkas fault injection, Portfolio SOCP, real `.mps`/`.dat-s` dropzone) and authored honest limitation disclosures. | Built HTML/SVG/Canvas UI glue, TypeScript definitions (`clarabel.d.ts`), and bilingual documentation drafts. | `node docs/demo/verify_wasm_demo.mjs` E2E; `moon publish --dry-run`; isolated `mooncakes.io` consumer build. |

---

## 3. Reflections on MoonBit for Scientific & Numerical Computing

### What Worked Exceptionally Well
- **True Write-Once, Run-Everywhere 4-Target Compilation**: Having `native`, `wasm`, `wasm-gc`, and `js` tested in one CI command (`moon test --target all --release`) immediately surfaced subtle floating-point and edge-case bugs that single-target languages hide.
- **Zero-FFI Wasm Footprint**: Compiling a complete 7-cone sparse interior-point solver (including AMD, QDLDL, chordal decomposition, matrix-free Dual-Schur SDP, Householder/Golub-Kahan spectral kernels, MPS/SDPA parsers, and componentwise KKT verifier) with `moonc v1.0.0-rc3` into **`610.7 KB` raw (`238.4 KB` gzip / `186.7 KB` Brotli)** linear Wasm and **`590.6 KB` raw (`208.8 KB` gzip / `162.9 KB` Brotli)** `wasm-gc` with `0.78–1.16 ms` cold instantiation on Mac (`1.83–3.48 ms` Linux) makes client-side scientific computing genuinely practical.
- **Fast Iteration & Strict Tooling**: `moon check --deny-warn --target all`, `moon fmt`, `moon info` (explicit `.mbti` public API snapshots), `moon prove` (`15/15` Z3 invariants), and compiled `README.mbt.md` doctests caught API drift and documentation bit-rot early.

### Current Ecosystem Friction & Future Work
- **Supernodal Sparse Factorization for Huge LPs (`pilot87`)**: Supernodal-tail QDLDL in `v0.13.0` accelerated `pilot87` by **`4.5×`** (`19.77 s` → **`4.41 s` Mac / `6.09 s` Linux**) and tightened 16-file Netlib LP geomean to `1.37×` Cold, though Rust `faer`'s full BLAS-3 supernodal sparse factorization remains faster (`1.88 s` Mac / `4.13 s` Linux).
- **SIMD Intrinsics for $d \ge 500$ Dense Spectral Kernels**: While `v0.13.0`'s Dual-Schur + Householder/Golub-Kahan engine beat Rust on Core SDPLIB (`0.82×` Cold / `0.87×` Warm Mac; `0.93×` Cold Linux) and solved `theta6` (`300×300`), `mcp500-1` (`500×500`), and mixed `PSD(512)+Zero/SOC`, adopting MoonBit SIMD intrinsics as they stabilize across Wasm/Native will push `1000×1000` dense SDPs (`maxG51`) under 30 s without introducing FFI.
