# clarabel.mbt

[![CI](https://github.com/zhangjie520/clarabel/actions/workflows/ci.yml/badge.svg)](https://github.com/zhangjie520/clarabel/actions/workflows/ci.yml)
[![mooncakes.io](https://img.shields.io/badge/mooncakes.io-zhangjie520%2Fclarabel%200.13.0-1d4ed8.svg)](https://mooncakes.io/docs/zhangjie520/clarabel)
[![Formal Proofs](https://img.shields.io/badge/moon%20prove-15%2F15%20Z3%20proved-047857.svg)](./verified/invariants.mbt)

**English** | [**中文文档 (Chinese)**](./README_zh.md) · [**▶ Open Offline Browser Studio →**](https://zhangjie520.github.io/clarabel/demo/) · [**3-Min Judging Guide**](./docs/JUDGING.md)

**A complete seven-cone convex optimizer in `162.9 KB` Brotli (`590.6 KB` raw) `wasm-gc` WebAssembly.** Built on [`Clarabel.rs`](https://github.com/oxfordcontrol/Clarabel.rs) in 100% pure MoonBit with zero FFI, `clarabel.mbt` (`v0.13.0`, Apache-2.0) ships all seven convex cones (**`Zero · Nonnegative · Second-Order · Exponential · Power · Generalized Power · Positive Semidefinite (PSD)`** — covering LP, QP, SOCP, Exp, Power, GenPower, and SDP) offline in the browser and compiles from one codebase to `wasm`, `wasm-gc`, `js`, and `native`.

**`88 / 90` vs `59 / 90` (`30 : 1` paired wins) on a pre-registered generalized power cone blind benchmark.** Adding $M_z$-normalized Rank-(3,3) Primal-Dual scaling and $O(d)$ 3rd-order correction raises verified bounded convergence on Linux x86_64 CI from `65.6%` (upstream Rust's best fixed configuration) to **`97.8%`** ($p = 2.98\times 10^{-8}$, zero panics) — backed by a counterintuitive 500-case causal ablation where 3rd-order correction alone drops pass rate from `393` to `135` before surging to **`491 / 500`** when paired with Primal-Dual scaling (`+318` interaction).

**Bypassing `116.88 GiB` explicit Kronecker matrices — `50×` faster on `theta2` and `6 / 6` mixed-cone `PSD(300..512)` where Rust OOM-aborts.** Our pure-MoonBit matrix-free FKN Dual-Schur SDP engine eliminates $O(d^4)$ Kronecker assembly into $O(n^2 + d^2)$ storage, solving **`500×500` `mcp500-1`** in `3.10 s` Mac / `4.10 s` Linux (`DIMACS = 2.94e-9`), cutting SDPLIB **`theta2`** **`50.8×` on Mac** (`290.3 ms` vs Rust `14.74 s` default / `14.80 s` `chordal=false`) and **`49.8×` on Linux x86_64** (`376.7 ms` vs `18.75 s` / `18.84 s`, `198×` tighter DIMACS), and passing **`6 / 6` Mac / `5 / 6` Linux mixed-cone `PSD(300..512) + Zero/SOC`** to `CERT_1E8` where Rust `Clarabel.rs v0.11.1` hits `OOM_OR_ABORT` on `6 / 6`. Across the full 48-file Core benchmark suite, single-threaded native geomean is **`1.07×` Cold / `1.13×` Warm on Apple Silicon** and **`1.18×` Cold / `1.22×` Warm on Linux x86_64** (faster than Rust on SDPLIB 1.2: **`0.82×` Mac / `0.93×` Linux**).

[**▶ Run Offline in Browser**](https://zhangjie520.github.io/clarabel/demo/) · [**3-Min Judging Guide**](./docs/JUDGING.md) · [**Blind 100 Results**](./docs/reports/PREREGISTRATION_BLIND_100.md) · [**78-File Ledger**](./docs/reports/THIRD_PARTY_BENCHMARKS.md) · [**Linux & Wasm-GC JSONs**](./benchmarks/v100_linux_wasm/)

[![clarabel.mbt offline Swiss WebAssembly Studio: Lyapunov LMI SDP phase portrait, GenPowerCone Reversal Lab, Drone MPC Farkas halt, Portfolio SOCP frontier, and real SDPLIB .dat-s solve](./docs/demo/demo_preview.gif)](https://zhangjie520.github.io/clarabel/demo/)

---

### 15-Second Reviewer Quickstart (Zero `pip` / Zero `npm`)

Run one self-contained script (`moonc >= 1.0.0-rc3`, Python 3 stdlib only) to verify native `--release` `cmd/judge_bench`, a `GenPowerCone` Rust-panic reversal (`gp500_122`), mixed-cone `PSD(260) + Zero(2) + SOC(4)` to `CERT_1E8`, all-7-cone $M = 2^{24}$ Farkas projection tests, `15 / 15` Z3 `moon prove` safety contracts, and the compiled browser Wasm binary — emitting [`docs/release-verification.json`](./docs/release-verification.json):

```bash
python3 scripts/quickstart_verify.py
```

---

### 1. Why 3rd-Order Correction Alone Drops `393 → 135`, Then Surges to `491 / 500`

In a 5-way same-solver causal ablation across 500 hard generalized power cone problems ([`FUZZ_VERIFICATION.md`](./docs/reports/FUZZ_VERIFICATION.md), [`GENPOW_ALGORITHM.md`](./docs/reports/GENPOW_ALGORITHM.md)), adding our $O(d)$ analytical 3rd-order barrier contraction *without* Dahl-Andersen Primal-Dual scaling degrades pass rate from `393` to `135`. Pairing **$M_z$ normalization + arbitrary-$(d_1, d_2)$ Rank-(3,3) Primal-Dual scaling + $O(d)$ 3rd-order correction** resolves the curvature mismatch and climbs to **`491 / 500` (`98.2%`)**, a `+318` additive 2nd-order interaction $(E - C) - (D - B)$ with `-41.6%` wall time:

```text
500 Hard GenPowerCone Problems · Same Solver Ablation (BOTH_1E6)
  Normalized Baseline (B)           ████████████████░░░░  393 / 500  (78.6%)
  + 3rd-Order Only, No PD (D)       █████░░░░░░░░░░░░░░░  135 / 500  (27.0%)  <- hurts alone
  + Rank-(3,3) Primal-Dual (C)      █████████████████░░░  431 / 500  (86.2%)
  + Primal-Dual + 3rd-Order (E)     ████████████████████  491 / 500  (98.2%)  <- +318 interaction
```

On the commit-`0b8d623` **Pre-Registered Blind 100** (`seed = 20270601`, $d_2 \cap \text{dev} = \emptyset$, automated on Linux x86_64 CI in [`linux_x86_64_blind100.json`](./benchmarks/v100_linux_wasm/linux_x86_64_blind100.json)):

| 90 Bounded Blind `GenPowerCone` Paired Results (Linux x86_64 CI vs `Rust BestFixed`) | Count |
| :--- | ---: |
| Both `clarabel.mbt` and `Rust BestFixed` pass (`BOTH_1E6`) | 58 |
| **Only `clarabel.mbt` passes** (`0` panics; `88 / 90` total, `83 / 90` at `DIMACS ≤ 1e-8`) | **30** |
| **Only `Rust BestFixed` passes** (`1` panic; `59 / 90` total; `Rust Default`: `55 / 90`; `Oracle-4`: `68 / 90`) | **1** |
| Neither passes | 1 |

On Apple Silicon (`mac_arm64_blind100.json`): **`87 / 90`** (`0` non-panic FAIL, `3` REDUCED, `0` panics) vs `Rust Default` `57 / 90` ($p = 1.86\times 10^{-9}$) and `Rust BestFixed` `61 / 90` (`27 : 1`). On 4 real-data applications (`examples/genpow_apps/`): **`4 / 4` `CERT_1E8`** vs Rust Default `1 / 4` and BestFixed `2 / 4`.

---

### 2. Why We Never Materialize the `116.88 GiB` Kronecker Matrix

Standard explicit symmetric-Kronecker KKT assembly requires $O(d^4)$ memory (`15.19 GiB` on `300×300` `theta6`, `116.88 GiB` on `500×500` `mcp500-1`). Our pure-MoonBit 4-tier FKN Dual-Schur engine ([`schur_kkt.mbt`](./schur_kkt.mbt), [`SCHUR_SDP_ALGORITHM.md`](./docs/reports/SCHUR_SDP_ALGORITHM.md)) eliminates $\Delta z$ analytically into $O(n^2 + d^2)$ storage with factored $R^{-T}(R^{-1} X R^{-T})R^{-1}$ congruence at high $\kappa(W)$ — now supporting **pure PSD AND mixed-cone `PSD(>256) + Zero + Nonneg + SOC`**:

| Large / Mixed-Cone SDP Benchmark (1-Thread Native) | `clarabel.mbt v0.13.0` (Mac / Linux x86_64) | Rust `Clarabel.rs v0.11.1` (Mac / Linux x86_64) | Verified Outcome |
| :--- | :--- | :--- | :--- |
| **`theta2`** (`100×100` Unseen SDPLIB) | **`290.3 ms` / `376.7 ms`** · `CERT_1E8` (`4.56e-10`) | `14.74 s` / `18.75 s` (`chordal=false`: `14.80 s` / `18.84 s`) | **`50.8×` Mac / `49.8×` Linux faster** (`198×` tighter DIMACS) |
| **`arch0`** (`161×161` Hard SDPLIB) | **`1.87 s` / `2.57 s`** · `CERT_1E8` (`2.55e-9`) | `5.03 s` / `7.35 s` (`faer`, `1.02e-7`) | **`2.69×` Mac / `2.86×` Linux faster** (`40×` tighter DIMACS) |
| **`gpp124-1`** (`124×124` Unseen SDPLIB) | **`775.7 ms` / `1.05 s`** · `STRICT_1E6` (`3.28e-7`) | `TIMEOUT` (`30.0 s`) on both Default & `chordal=false` | Solves cleanly where Rust times out |
| **`mcp500-1`** (`500×500` Unseen, `116.88 GiB` Kron.) | **`3.10 s` / `4.10 s`** · `CERT_1E8` (`2.94e-9`) | `1.01 s` / `1.55 s` (`chordal=false`: `ERROR`) | Zero FFI, `4×` tighter DIMACS, bypasses `116.88 GiB` Kron. |
| **Mixed `PSD(300..512) + Zero/SOC`** (6 cases, 5 GiB cap) | **`6 / 6` Mac (`8.88 s` `512+Zero`, `22.47 s` `512+SOC`) · `5 / 6` Linux `CERT_1E8`** | Linux: **`OOM_OR_ABORT` (`SIGABRT`) on `6 / 6`** | Matrix-free Dual-Schur handles mixed-cone `d = 512` cleanly |

---

### 3. Real-World 78-File Ledger, Linux x86_64 CI & Real Wasm-GC Runtime

All 78 unmodified third-party standard files (`48 Core + 12 Hard + 18 Pre-Registered Unseen`, SHA256-pinned) are audited by our zero-MoonBit external Python/NumPy/SciPy verifier ([`scripts/external_kkt_verifier.py`](./scripts/external_kkt_verifier.py)) on **both Apple Silicon and Linux x86_64 (`AMD EPYC 9V74`, GitHub Actions Run `52980772781`)** with **`0 / 174` hard `time_limit` overruns** (`gpp500-1`, `theta6`, `maxG51` halt cleanly at `29.82–29.92 s`):

| 78 Unmodified Real-World Standard Files (`48 + 12 + 18`) | `clarabel.mbt v0.13.0` | Rust Default (`v0.11.1`) | Rust Best-of-Config (Mac / Linux) |
| :--- | ---: | ---: | ---: |
| `KKT_1E6` (Clarabel-normalized KKT ≤ 1e-6) | **72 / 78** | 67 / 78 | 70 / 69 |
| `BOTH_1E6` (`KKT_1E6 ∧ DIMACS ≤ 1e-6`) | **66 / 78** | 60 / 78 | 61 / 62 |
| `STRICT_1E6` (`BOTH_1E6 ∧ componentwise η ≤ 1e-6`) | **62 / 78** | 56 / 78 | 57 / 58 |
| `CERT_1E8` (`STRICT_1E6 ∧ DIMACS ≤ 1e-8`) | **42 / 78** (`43` at `DIMACS ≤ 1e-8`) | 37 / 78 (`38` at `DIMACS ≤ 1e-8`) | 37 / 37 |

- **Single-Threaded Native Speed (48 Core Geomean)**: **`1.07×` Cold / `1.13×` Warm** on Mac (`1.09×` / `1.14×` vs Rust Best; **SDPLIB 1.2 faster than Rust: `0.82×` Cold / `0.87×` Warm**) and **`1.18×` Cold / `1.22×` Warm** on Linux x86_64 (**SDPLIB 1.2 faster than Rust: `0.93×` Cold**). On `pilot87`, supernodal-tail QDLDL cut Mac runtime `4.5×` from `19.77 s` to **`4.41 s`** (Linux `6.09 s`, vs Rust `faer` `1.88 s` Mac / `4.13 s` Linux). Full per-file JSONs: [`benchmarks/v100_linux_wasm/`](./benchmarks/v100_linux_wasm/).
- **Real WebAssembly Runtime (`wasm-gc` & Linear `wasm`)**: Upstream Rust `Clarabel.rs v0.11.1` with `--features sdp` fails `wasm32-unknown-unknown` in `lapack-sys` without an external C/Fortran cross-toolchain (reproduced in [`.github/workflows/rust_wasm32_probe.yml`](./.github/workflows/rust_wasm32_probe.yml)). `clarabel.mbt` compiles all 7 cones zero-FFI:

| Target (`cmd/wasm_demo --release`) | Raw / Gzip / Brotli | Cold Load (Mac / Linux) | Peak V8 Heap | `gp500_122` (Rust Panics) | Drone MPC (`89×243`) | Portfolio 12-pt SOCP | Chordal SDP `100×100` |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| **`wasm-gc`** (`mac`/`linux_x86_64_wasm_gc.json`) | **`590.6 KB` raw (`208.8 KB` gz / `162.9 KB` Br)** | `1.16 / 3.48 ms` | `9.2 / 12.9 MB` | **`1.55 / 2.25 ms`** (`Solved`) | **`0.72 / 0.98 ms`** | **`1.13 / 1.74 ms`** | **`7.06 / 9.54 ms`** |
| **Linear `wasm`** (`docs/demo/clarabel_demo.wasm`) | `610.7 KB` raw (`238.4 KB` gz / `186.7 KB` Br) | `0.78 / 1.83 ms` | `5.7 / 5.9 MB` | `1.84 / 3.06 ms` (`Solved`) | `0.64 / 1.11 ms` | `1.67 / 3.04 ms` | `8.12 / 12.88 ms` |

---

### 4. How We Broke Our Own Verifier Five Times (+ `15 / 15` Z3 Formal Proofs)

Numerical solvers are notorious for claiming `Solved` or `PrimalInfeasible` on invalid solutions. We built an independent zero-MoonBit verifier ([`scripts/external_kkt_verifier.py`](./scripts/external_kkt_verifier.py), mirrored in [`diagnostics.mbt`](./diagnostics.mbt)) and red-teamed it across five counterexample families:

- **Counterexample A (Redundant-Row Scale Pollution)**: Padding a feasible LP with a zero row `z₂ = 1` diluted global ray norms → closed with active-support & margin-bearing column cancellation checks.
- **Counterexample B (Cross-Coordinate Masking)**: Violating `x₂ = 1` by 100% next to `b₁ = 10⁸` passed global `1e-8` residuals → closed with per-row/per-column componentwise backward errors (`η_p`, `η_d`).
- **Counterexample C (Intra-Block Projected Margin Loss)**: Negative `Nonneg` coordinates destroyed 100% of Farkas margin upon projection and differed between grouped vs split cones → closed with exact projected-margin preservation & split-cone invariance.
- **Counterexample D ($A$-Weighted Negative Cancellation)**: Tiny negative `Nonneg` entries multiplied by `10⁹` cancelled `Aᵀz = 0` → closed with exact projected stationarity.
- **Counterexample E ($M = 2^{24}$ SOC & PSD Projected Stationarity)**: Feasible SOC/PSD problems with tiny off-cone violation multiplied by $2^{24}$ passed unprojected stationarity → closed in `v0.13.0` with exact Euclidean cone projection for `Nonneg`, `SOC`, and `PSD` plus conservative `UNVERIFIED` fallback for non-symmetric cones.

Result: **`0 / 235` false `PASS`** across adversarial attacks and **`37 / 37` metamorphic & split-cone invariance checks PASS** (`scripts/test_verifier_adversarial.py`). In addition, [`verified/invariants.mbt`](./verified/invariants.mbt) machine-checks **15 / 15 discrete solver safety contracts via `moon prove verified` (Z3 SMT)** covering triangular `svec` bounds/injectivity, `Int64` Dual-Schur memory budget non-overflow, CSC column slices, and L1 tile progress.

---

### 5. Install, CLI & Quick Start (`moonc >= 1.0.0-rc3`)

```bash
moon add zhangjie520/clarabel   # published as 0.13.0 on mooncakes.io (pre-1.0 GA registry policy)
```

Verify any unseen `.mps`, `.qps`, `.sif`, `.dat-s`, or `.json` file directly with the standalone pure-MoonBit native CLI (`142 / 142` cross-target tests across `wasm`, `wasm-gc`, `js` + `143 / 143` `native`, `0` warnings across 3-OS × 4-target debug+release CI):

```bash
moon run --target native --release cmd/judge_bench -- --input path/to/files --tol 1e-8 --time-limit 30 --json out.json
```

```mbt check
///|
test "readme_quickstart_qp" {
  let pb = @clarabel.ProblemBuilder::new(2)
  pb.add_quad_term(0, 0, 4.0)
  pb.add_quad_term(1, 0, 1.0)
  pb.add_quad_term(1, 1, 2.0)
  pb.set_q([1.0, 1.0][:])
  pb.add_eq_constraint([(0, 1.0), (1, 1.0)][:], 1.0)
  pb.add_box_bounds(0, Some(0.0), Some(0.7))
  pb.add_box_bounds(1, Some(0.0), Some(0.7))
  let (p, q, a, b, cones) = pb.build()
  let solver = @clarabel.DefaultSolver::new(
    p,
    q[:],
    a,
    b[:],
    cones[:],
    @clarabel.DefaultSettings::default(),
  )
  solver.solve()
  assert_eq(solver.solution.status, @clarabel.SolverStatus::Solved)
  assert_true((solver.solution.obj_val - 1.88).abs() < 1.0e-6)
  assert_true(
    @clarabel.verify_solution(p, q[:], a, b[:], cones[:], solver.solution).is_strict_certified,
  )
}
```

---

### Boundaries, Reports & Attribution

- **Honest Scope Boundaries ([`docs/reports/LIMITATIONS.md`](./docs/reports/LIMITATIONS.md))**: Continuous convex optimization only (no MILP/MIQP). Single-threaded pure-MoonBit QDLDL remains slower than Rust `faer` on fill-heavy sparse LPs (`pilot87`: `4.41 s` Mac / `6.09 s` Linux vs `1.88 s` / `4.13 s`) and low-treewidth `faer` SDPs (`truss5`, `mcp500-1`). On dense `1000×1000` `maxG51` and `500×500` `gpp500-1`, single-threaded iterations hit the hard `30 s` cap cleanly (`0` overruns). Mixing undecomposable `PSD(>256)` with nonsymmetric `Exp`/`Power`/`GenPower` cones returns structured `BadInputData` above the `1.5 GiB` `Int64` guard.
- **Reports Index (`docs/reports/`)**: [**3-Min Judging Guide**](./docs/JUDGING.md) · [**Architecture**](./docs/reports/ARCHITECTURE.md) · [**Dual-Schur SDP**](./docs/reports/SCHUR_SDP_ALGORITHM.md) · [**GenPow Math & 50-Digit Audit**](./docs/reports/GENPOW_ALGORITHM.md) · [**78-File Benchmarks**](./docs/reports/THIRD_PARTY_BENCHMARKS.md) · [**Pre-Reg Unseen 18**](./docs/reports/PREREGISTRATION_UNSEEN_18.md) · [**Pre-Reg Blind 100**](./docs/reports/PREREGISTRATION_BLIND_100.md) · [**Ablation & Fuzz**](./docs/reports/FUZZ_VERIFICATION.md) · [**Certificate Spec**](./docs/reports/CERT_DEFINITION.md) · [**Wasm Portability**](./docs/reports/BENCHMARKS.md) · [**Limitations**](./docs/reports/LIMITATIONS.md) · [**Retrospective & AI Disclosure**](./docs/reports/RETROSPECTIVE.md) · [**Community Showcase (ZH)**](./docs/community_showcase_draft.md) · [**Changelog**](./CHANGELOG.md).
- **License & Upstream Attribution**: [Apache-2.0](./LICENSE). Pure-MoonBit port and algorithmic extension of [`oxfordcontrol/Clarabel.rs`](https://github.com/oxfordcontrol/Clarabel.rs) (`v0.11.1`, Paul Goulart & Oxford Control Group, Apache-2.0). See [`NOTICE`](./NOTICE).
