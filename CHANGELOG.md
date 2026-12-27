# Changelog

All notable releases of `zhangjie520/clarabel` (`clarabel.mbt`).

---

## `v0.11.1` (2026-12-27) — `moonc v1.0.0-rc3` Upgrade, 3-OS Debug+Release CI & Mooncakes Package Hygiene

> **Frozen Solver Core**: Core numerical kernel (`cones.mbt`, `kkt.mbt`, `solver.mbt`, `chordal.mbt`, `qdldl.mbt`, `dense.mbt`, `equilibration.mbt`, `presolver.mbt`, `types.mbt`) remains 100% identical to `6b54c32` (zero numerical changes across `88/90` Blind 100, `491/500` ablation, `286/300` holdout, `60` real standard files, and `50`-digit oracle audit).

- **`moonc v1.0.0-rc3` Toolchain & Artifact Refresh**:
  - Upgraded toolchain baseline to **`moonc >= 1.0.0-rc3`** (`moonc v1.0.0-rc3+59b6157b9`), regenerating all 4 `pkg.generated.mbti` interface headers (`// Generated file, DON'T EDIT IT`) with zero warnings across all 4 targets.
  - Rebuilt `docs/demo/clarabel_demo.wasm` with `moonc v1.0.0-rc3`, reducing the all-7-cone offline Wasm binary by `-18.4%` (`540.5 KB → 441.3 KB` raw, `240.3 KB → 179.2 KB` gzip, `185.6 KB → 144.4 KB` Brotli) and re-verified all Node E2E & JS/ESM tests.
- **3-OS × 4-Target Debug + Release CI Hardening** (`.github/workflows/ci.yml`, `scripts/verify.sh`):
  - Switched macOS CI runner from `macos-15` to `macos-latest` and added full debug `moon test --target all` alongside `moon test --target all --release` across Linux, macOS, and Windows.
- **Mooncakes Package Hygiene** (`.moonignore`):
  - Removed unused `AGENTS.md` template file and added `.moonignore` excluding `docs/`, `scripts/`, and `examples/` so the published `mooncakes.io` package ships only clean library sources, CLI packages, and documentation.

## `v0.11.0` (2026-12-26) — Final Release: Multi-Coordinate Componentwise Verifier, 50-Digit GenPow Audit & Judge CLI

> **Versioning & Frozen Solver Core**: Published as `v0.11.0` to comply with `mooncakes.io`'s current `0.x.y` registry policy (`Publishing versions with a major version greater than 0 is not enabled`). Core numerical kernel (`cones.mbt`, `kkt.mbt`, `solver.mbt`, `chordal.mbt`, `qdldl.mbt`, `dense.mbt`, `equilibration.mbt`, `presolver.mbt`, `types.mbt`) remains 100% identical to `6b54c32` (zero numerical regression across `88/90` Blind 100, `491/500` ablation, `286/300` holdout, and `60` real standard files).

- **Multi-Coordinate & Componentwise Verifier Hardening** (`diagnostics.mbt`, `scripts/external_kkt_verifier.py`, `CERT_DEFINITION.md`):
  - Closed multi-coordinate redundant-row Farkas scale-pollution attacks (`A=[[1],[0]], b=[1e8,0], K={0}^2, z=[-1e-8,1]`) via margin-bearing column/row cancellation, active-row ray scale, and per-cone-block ray-relative checks.
  - Added per-row/per-column componentwise backward error (`eta_p`, `eta_d`, `worst_primal_row`, `worst_dual_col`, `COMPONENTWISE_1E6_PASS`, `DIMACS_1E8_PASS`, `STRICT_PASS`, `is_strict_certified`) defeating cross-coordinate scale masking (`A=I_2, b=[1e8,1], x=[1e8,0]`).
  - Fixed §3.B status routing specification (`PrimalInfeasible`/`DualInfeasible` dispatched before bounded optimal checks) and expanded adversarial + metamorphic verification to **`0 / 196` false `PASS` + `33 / 33` metamorphic/invariance checks**.
- **Complete Closed-Form `GENPOW_ALGORITHM.md` Derivation & 50-Digit Independent Dense Oracle**:
  - Published self-contained closed-form formulas for $M_z$-normalized barrier/gradient/Hessian (explicit $M_z^{-1}/M_z^{-2}$ homogeneity restoration), primal Newton gradient, arbitrary-$(d_1,d_2)$ Rank-(3,3) Dahl-Andersen $H_{\text{PD}}$, Rank-2 Woodbury solve, and $O(d)$ 3rd-order contraction with exact attribution boundaries.
  - Verified across **100 diverse test points** against 50-digit `decimal.Decimal` raw mathematical definitions (`scripts/audit_genpow_high_precision.py`): `100/100` `H_PD > 0` and `μD - B_- B_-^T > 0`, `10^-16 .. 10^-11` error across interior/skewed/extreme-scale regimes, and full near-boundary conditioning disclosure.
  - Published head-to-head **4 Real-Data `GenPowerCone` Apps** table (`mbt E`: **`4/4` `STRICT_PASS` & `4/4` `DIMACS ≤ 1e-8`** vs Rust Default `1/4` and Rust BestFixed `2/4`).
- **1,000-Step Changing-Parameter Stability Test & Single-Command Judge CLI**:
  - Added 1,000-step changing-$(q, b)$ `ParametricSolver` stability test (`parametric_test.mbt`, `137 / 137` total tests) cross-checked against fresh cold solves (`<= 1e-6` drift, `is_strict_certified == true`).
  - Added [`scripts/judge_audit.py`](./scripts/judge_audit.py) for 1-command offline Wasm solving & independent external verification of any unseen `.mps`/`.qps`/`.dat-s`/`.json` file or tampered `(x, s, z)` certificate.
  - Documented `arch0` `faer` (`817 ms/2it`) vs Rust `qdldl` (`3,158 ms/2it`, also `>30s TIMEOUT`) vs MoonBit `qdldl` (`5,669 ms/2it`) attribution in `THIRD_PARTY_BENCHMARKS.md` & `LIMITATIONS.md`.

## `v0.10.0` (2026-12-26) — Control Lyapunov LMI, Explainability Suite & Offline Wasm Studio

> **Frozen Solver Core**: Core numerical kernel (`cones.mbt`, `kkt.mbt`, `solver.mbt`, `chordal.mbt`, `qdldl.mbt`, `dense.mbt`, `equilibration.mbt`, `presolver.mbt`, `types.mbt`) remains 100% identical to `6b54c32` (zero numerical regression on `88/90` Blind 100, `491/500` ablation, and `60` real standard files).

- **Added Control-System Lyapunov Stability LMI (SDP) Scenario** (`scenarios.mbt`, `scenarios_test.mbt`, `cmd/main/main.mbt`):
  - `build_lyapunov_lmi_problem` and `solve_lyapunov_lmi` solving continuous-time Lyapunov LMIs ($A^T P + P A \preceq -Q,\; P \succeq \varepsilon I$) with certified positive-definite energy matrix $P$, exponential decay-rate lower bound, and dual-check Farkas instability certificates when $A$ is unstable; cross-verified to `7.79e-9` / `3.33e-10` against `Clarabel.rs v0.11.1` & `scipy.linalg.solve_continuous_lyapunov`.
  - Updated `cmd/main/main.mbt` to showcase all 5 domain scenarios including `sweep_markowitz_frontier`.
- **Added Explainability & Architecture Documentation Suite**:
  - [`ARCHITECTURE.md`](./ARCHITECTURE.md) (Mermaid solver dataflow, module map, zero-FFI design trade-offs),
  - [`GENPOW_ALGORITHM.md`](./GENPOW_ALGORITHM.md) (arbitrary-$(d_1,d_2)$ Rank-(3,3) Dahl-Andersen PD + $O(d)$ Woodbury 3rd-order technical note),
  - [`RETROSPECTIVE.md`](./RETROSPECTIVE.md) (engineering postmortems + transparent AI Collaboration Disclosure),
  - [`CHANGELOG.md`](./CHANGELOG.md) (full version history),
  - Upgraded [`README.mbt.md`](./README.mbt.md) & [`README_zh.md`](./README_zh.md) with bilingual quick-navigation and 30-second plain-language value/limits summary.
- **Upgraded Pure-Wasm Browser Workbench (`v5`, `530.8 KB` raw / `235.5 KB` gz / `182.3 KB` Br)**:
  - Added **Tab 4: Control LMI (Lyapunov SDP)** with interactive damping/stiffness sliders, RK4 phase portrait + certified Lyapunov energy level sets ($x^T P x = c$), unstable Farkas proof preset, and 1-click "Edit SDP in JSON Studio".
  - Added full `(x, s, z, status, certificate)` JSON export to **Tab 2: Real Files & Paste Studio** (`.mps` / `.qps` / `.dat-s` / JSON).

## `v0.9.1` (2026-12-26) — Data-Scale Farkas Hardening & Timestamped Pre-Registered Blind 100

- **Hardened Dual-Check Farkas Verifier** (`diagnostics.mbt`, `scripts/external_kkt_verifier.py`, `CERT_DEFINITION.md`): closed data-scale attack (`b=1e8, z=-1e-8`) with simultaneous unit-margin and ray-relative scale checks (`0 / 158` false `PASS`).
- **Decoupled `DIMACS_1E6_PASS` & `BOTH_PASS`**: enforced `BOTH_PASS <= min(KKT_PASS, DIMACS_1E6_PASS)` mechanically in `scripts/check_docs_consistency.py`.
- **Timestamped Pre-Registered Blind 100 (`0b8d623` → `seed=20270601`, `d2 ∩ dev = ∅`)**: achieved `88/90 (97.8%)` `BOTH_PASS` vs same-solver `B_norm_only 51/90` ($p=1.46\times 10^{-11}$) and 1× Rust `BestFixed 59/90` ($p=2.98\times 10^{-8}$, `0` panics), backed by automated Linux CI Rust comparison workflow (`.github/workflows/prereg_rust_comparison.yml`).

## `v0.9.0` (2026-12-26) — 5-Way GenPow Causal Ablation, 300-Case Holdout & Browser Reversal Lab

- Added runtime ablation flags (`genpow_normalized_barrier`, `genpow_primal_dual_scaling`, `genpow_third_order_correction`) and `< 1e-10` 4th-order central finite-difference derivative test.
- Published 5-way same-solver causal ablation (`491/500`, `+318/500` PD×3rd synergy, `-41.6%` vs `A`), 300-case expanded holdout (`286/300`), and 4 real-data `GenPowerCone` applications.
- Launched **Tab 1: GenPowerCone Reversal Lab** in the pure-Wasm browser workbench with live component toggles and downloadable problem/solution JSON.
- Added GitHub Actions `rust_wasm32_probe.yml` verifying upstream Rust `wasm32-unknown-unknown --features sdp` compilation failure without external BLAS/LAPACK.

## `v0.8.0` (2026-12-26) — Arbitrary-Dimensional `GenPowerCone` Primal-Dual Scaling & 3rd-Order Correction

- Implemented $M_z$-normalized barrier, arbitrary-$(d_1, d_2)$ sparse Rank-(3,3) Dahl-Andersen primal-dual scaling, and exact $O(d)$ Rank-2 Woodbury 3rd-order Mehrotra correction in `cones.mbt` / `kkt.mbt`.
- Added 12 hard/large third-party real files (`pilot87`, `AUG2D`, `theta1`, `maxG11`, `theta6`, `maxG51`, `9/12 PASS`), post-chordal `dim > 256` `SIZE_GUARD`, and standard DIMACS 2-norm residual reporting.

## `v0.7.0` (2026-12-25) — Standalone Python/SciPy Verifier, 3,000-Case Differential Fuzz & 10,002 Malformed Mutations

- Built zero-MoonBit-dependency external KKT verifier (`scripts/external_kkt_verifier.py`) + formal [`CERT_DEFINITION.md`](./CERT_DEFINITION.md).
- Executed 3,000-case all-7-cone differential fuzzing vs `Clarabel.rs v0.11.1` (`2,998/3,000` certified) and 10,002 malformed MPS/QPS/SDPA file mutations (`0` panics, `0` silent mis-solves).
- Fixed cross-target x86_64 V8 / native IEEE-754 subtraction ordering in `qdldl.mbt`.

## `v0.6.0` (2026-12-25) — 48 Real Third-Party Netlib / Maros-Mészáros / SDPLIB Benchmarks

- Integrated 48 unmodified SHA256-verified third-party files (`16` Netlib LP, `16` Maros-Mészáros QP, `16` SDPLIB SDP) head-to-head against `Clarabel.rs v0.11.1`.
- Added drag-and-drop client-side `.mps`/`.qps`/`.dat-s` solver and Drone MPC fault injection to the Wasm workbench.

## `v0.5.0` (2026-12-25) — Flagship Interactive Wasm Workbench, Drone MPC & TypeScript/ESM Package

- Launched interactive 2D Quadrotor receding-horizon MPC arena (89-variable, 243-constraint QP), Chordal SDP Lab (up to `100×100` PSD in browser), TypeScript declarations (`clarabel.d.ts`), and Node.js ESM example.

## `v0.4.0` (2026-12-25) — Pure-MoonBit Sparse SDP Chordal Decomposition & Parametric Warm-Batch

- Implemented AMD ordering, logical QDLDL elimination tree, maximal clique extraction, `parent_child` / `clique_graph` merging, compact augmentation, and Vandenberghe-Andersen exact dual PSD completion (`chordal.mbt`), achieving up to `176.7×` speedup over own dense path on `100×100` sparse chain SDP.
- Added `ParametricSolver` (`parametric.mbt`) reusing CSC structure & symbolic factorization across batched `q`/`b` solves.

## `v0.3.0` (2026-12-25) — Full 7-Cone Coverage, Industrial Benchmarks & `mooncakes.io` Publication

- Completed arbitrary-dimensional `GenPowerConeT`, 66-case synthetic industrial scaling suite (`INDUSTRIAL_BENCHMARKS.md`), honest limitations guide (`LIMITATIONS.md`), and first live `mooncakes.io` release (`zhangjie520/clarabel@0.3.0`).

## `v0.2.0` (2026-12-25) — MPS/QPS & SDPA Parsers, 3-OS × 4-Target CI Matrix & Live Convergence Telemetry

- Added pure-MoonBit `mps_parser.mbt`, `sdpa_parser.mbt`, `solve_with_telemetry()`, and expanded CI to `ubuntu-latest`, `macos-latest`, and `windows-latest` across all 4 MoonBit targets (`12/12` matrix).

## `v0.1.0` (2026-12-24) — Initial Pure-MoonBit Clarabel Port

- Initial pure-MoonBit HSDE interior-point solver ported from `Clarabel.rs v0.11.1` with QDLDL, Ruiz equilibration, presolver, `ProblemBuilder`, `verify_solution`, JSON I/O, and GitHub Pages WebAssembly demo.
