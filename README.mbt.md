# clarabel.mbt

[![CI](https://github.com/zhangjie520/clarabel/actions/workflows/ci.yml/badge.svg)](https://github.com/zhangjie520/clarabel/actions/workflows/ci.yml)
[![mooncakes.io](https://img.shields.io/badge/mooncakes.io-zhangjie520%2Fclarabel%200.13.0-1d4ed8.svg)](https://mooncakes.io/docs/zhangjie520/clarabel)
[![Discrete Safety Contracts](https://img.shields.io/badge/moon%20prove-15%2F15%20Discrete%20Safety%20Contracts%20(Z3)-047857.svg)](./verified/invariants.mbt)

**English** | [**中文文档 (Chinese)**](./README_zh.md) · [**▶ Open Offline Browser Studio →**](https://zhangjie520.github.io/clarabel/demo/) · [**3-Min Judging Guide**](./docs/JUDGING.md)

**A complete 7-cone convex optimizer in `162.9 KB` Brotli `wasm-gc` WebAssembly — 100% pure MoonBit, zero FFI.**

| **`162.9 KB`** `wasm-gc` Brotli | **`88 / 90` vs `59 / 90`** Blind 100 | **`~50×` Faster** on `theta2` |
| :--- | :--- | :--- |
| All 7 cones + SDP + parsers offline (`590.6 KB` raw `wasm-gc`; Browser Studio loads `186.7 KB` Br / `610.7 KB` raw linear `wasm`) | Pre-registered `GenPowerCone` Linux CI (`30 : 1` paired wins vs Rust BestFixed, $p = 2.98\times 10^{-8}$, `0` panics) | Matrix-free Dual-Schur SDP: `290.3 ms` Mac / `376.7 ms` Linux vs Rust `14.74 s` / `18.75 s` (`198×` tighter DIMACS) |

- **Zero-FFI 4-Target Portability**: One pure-MoonBit codebase (`v0.13.0`, Apache-2.0) compiles to `wasm`, `wasm-gc`, `js`, and `native` — solving LP, QP, SOCP, Exp, Power, GenPower, and PSD cones directly in the browser with no C/Fortran toolchain.
- **Generalized Power Cone Breakthrough**: Pairing Rank-(3,3) Primal-Dual scaling with $O(d)$ 3rd-order correction resolves a `-258` standalone degradation into a **`+318` interaction** (`393 → 135 → 491 / 500` causal ablation; `88 / 90` vs `59 / 90` pre-registered Linux blind test).
- **Matrix-Free Large & Mixed-Cone SDP**: Bypassing theoretical $O(d^4)$ explicit Kronecker matrices (`116.88 GiB` at $d=500$) solves `500×500` `mcp500-1` in `3.10 s` Mac / `4.10 s` Linux and passes **`5 / 6` `CERT_1E8` on Linux x86_64** (5 GiB cap, `0` overruns, where upstream Rust hits `OOM_OR_ABORT (SIGABRT)` on `6 / 6`) and **`6 / 6` `CERT_1E8` on Apple Silicon**.

[**▶ Run Offline in Browser**](https://zhangjie520.github.io/clarabel/demo/) · [**3-Min Judging Guide**](./docs/JUDGING.md) · [**Blind 100**](./docs/reports/PREREGISTRATION_BLIND_100.md) · [**78-File Ledger**](./docs/reports/THIRD_PARTY_BENCHMARKS.md) · [**Raw JSONs**](./benchmarks/v100_linux_wasm/)

[![clarabel.mbt offline Swiss WebAssembly Studio: Lyapunov LMI SDP phase portrait, GenPowerCone Reversal Lab, Drone MPC Farkas halt, Portfolio SOCP frontier, and real SDPLIB .dat-s solve](./docs/demo/demo_preview.gif)](https://zhangjie520.github.io/clarabel/demo/)

---

### 15-Second Reviewer Quickstart (`No pip / No npm`)

Requires only Python 3 stdlib + the MoonBit toolchain (`moonc >= 1.0.0-rc3`; optional `z3` / `node` for proof and Wasm E2E steps). Runs 6 self-contained checks — native `--release` `cmd/judge_bench`, `gp500_122` Rust-panic reversal, mixed-cone `PSD(260) + Zero(2) + SOC(4)` to `CERT_1E8`, all-7-cone $M = 2^{24}$ Farkas projection tests, `15 / 15` Z3 `moon prove` safety contracts, and browser Wasm verification — emitting [`docs/release-verification.json`](./docs/release-verification.json):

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

- **Full 100-Case Denominator (`90` bounded + `10` analytical infeasible)**: On the 10 infeasible tasks, `8 / 10` return strict `PRIMAL_RAY_PASS` and `2 / 10` (`b5_analyt_infeas_01/02`, simultaneously primal-and-dual infeasible) return verified `DUAL_RAY_PASS` in both `clarabel.mbt` and `Rust BestFixed`. On Apple Silicon (`mac_arm64_blind100.json`): **`87 / 90`** bounded (`0` non-panic FAIL, `3` REDUCED, `0` panics) vs `Rust Default` `57 / 90` ($p = 1.86\times 10^{-9}$) and `Rust BestFixed` `61 / 90` (`27 : 1`). On 4 real-data apps (`examples/genpow_apps/`): **`4 / 4` `CERT_1E8`** vs Rust Default `1 / 4` and BestFixed `2 / 4`.

---

### 2. Why We Never Materialize the Theoretical `116.88 GiB` Kronecker Matrix

Standard explicit symmetric-Kronecker KKT assembly requires $O(d^4)$ theoretical storage (`15.19 GiB` at $d=300$, `116.88 GiB` at $d=500$). Our pure-MoonBit 4-tier FKN Dual-Schur engine ([`schur_kkt.mbt`](./schur_kkt.mbt), [`SCHUR_SDP_ALGORITHM.md`](./docs/reports/SCHUR_SDP_ALGORITHM.md)) eliminates $\Delta z$ analytically into $O(n^2 + d^2)$ storage with factored $R^{-T}(R^{-1} X R^{-T})R^{-1}$ congruence at high $\kappa(W)$ — supporting **pure PSD AND mixed-cone `PSD(>256) + Zero + Nonneg + SOC`**:

| Large / Mixed-Cone SDP Benchmark (1-Thread Native) | `clarabel.mbt v0.13.0` (Mac / Linux x86_64) | Rust `Clarabel.rs v0.11.1` (Mac / Linux x86_64) | Verified Outcome |
| :--- | :--- | :--- | :--- |
| **`theta2`** (`100×100` Unseen SDPLIB) | **`290.3 ms` / `376.7 ms`** · `CERT_1E8` (`4.56e-10`) | `14.74 s` / `18.75 s` (`chordal=false`: `14.80 s` / `18.84 s`, `9.04e-8`) | **`50.8×` Mac / `49.8×` Linux faster** (`198×` tighter DIMACS: `4.56e-10` vs `9.04e-8`) |
| **`arch0`** (`161×161` Hard SDPLIB) | **`1.87 s` / `2.57 s`** · `CERT_1E8` (`2.55e-9`) | `5.03 s` / `7.35 s` (`faer`, `1.02e-7`) | **`2.69×` Mac / `2.86×` Linux faster** (`40×` tighter DIMACS: `2.55e-9` vs `1.02e-7`) |
| **`gpp124-1`** (`124×124` Unseen SDPLIB) | **`775.7 ms` / `1.05 s`** · `STRICT_1E6` (`3.28e-7`) | `TIMEOUT` (`30.0 s`) on both Default & `chordal=false` | Solves cleanly where Rust times out |
| **`mcp500-1`** (`500×500`, `116.88 GiB` theor. Kron.) | **`3.10 s` / `4.10 s`** · `CERT_1E8` (`2.94e-9`) | `1.01 s` / `1.55 s` (`1.18e-8`; `chordal=false`: `ERROR`) | Zero FFI, `4×` tighter DIMACS (`2.94e-9` vs `1.18e-8`), no explicit $O(d^4)$ matrix |
| **Mixed `PSD(300..512) + Zero/SOC`** (6 cases, Linux 5 GiB cap) | **Linux: `5 / 6` `CERT_1E8`** (`0` overruns) · **Mac: `6 / 6` `CERT_1E8`** (measured Peak RSS `/usr/bin/time -l`: **`40.3–40.5 MiB`** at `d=300`, **`112.2–112.3 MiB`** at `d=512`) | **Linux: `OOM_OR_ABORT (SIGABRT)` on `6 / 6`** *(cf. Linux Hard 12 alloc-fails: `theta6` `16.3 GB`, `maxG51` `32.3 GB`)* | Same-platform Linux: `5 / 6` solved vs Rust `6 / 6` abort; `112 MiB` self Peak RSS at `d = 512` |

---

### 3. Real-World 78-File Ledger, Linux x86_64 CI & Real Wasm-GC Runtime

All 78 unmodified third-party standard files (`48 Core + 12 Hard + 18 Pre-Registered Unseen`, SHA256-pinned) cover all seven convex cones (**`Zero · Nonnegative · SecondOrder · Exponential · Power · GenPower · PSDTriangle`**) and are audited by our zero-MoonBit external Python/NumPy/SciPy verifier ([`scripts/external_kkt_verifier.py`](./scripts/external_kkt_verifier.py)) on **both Apple Silicon and Linux x86_64 (`AMD EPYC 9V74`, GitHub Actions Run `52980772781`)** with **`0 / 174` hard `time_limit` overruns** (`gpp500-1`, `theta6`, `maxG51` halt cleanly at `29.82–29.92 s`):

| 78 Unmodified Real-World Standard Files (`48 + 12 + 18`) | `clarabel.mbt v0.13.0` | Rust Default (`v0.11.1`) | Rust Best-of-Config |
| :--- | ---: | ---: | ---: |
| `KKT_1E6` (Clarabel-normalized KKT ≤ 1e-6) | **72 / 78** | 67 / 78 | Mac `70 / 78` · Linux `69 / 78` |
| `BOTH_1E6` (`KKT_1E6 ∧ DIMACS ≤ 1e-6`) | **66 / 78** | 60 / 78 | Mac `61 / 78` · Linux `62 / 78` |
| `STRICT_1E6` (`BOTH_1E6 ∧ componentwise η ≤ 1e-6`) | **62 / 78** | 56 / 78 | Mac `57 / 78` · Linux `58 / 78` |
| `CERT_1E8` (`STRICT_1E6 ∧ DIMACS ≤ 1e-8`) | **42 / 78** (`43` at `DIMACS ≤ 1e-8`) | 37 / 78 (`38` at `DIMACS ≤ 1e-8`) | Mac `37 / 78` · Linux `37 / 78` |

- **Single-Threaded Native Speed (48 Core Geomean)**: Overall `7%` slower Cold / `13%` slower Warm on Mac (**`1.07×` Cold / `1.13×` Warm** vs Rust Default; `1.08×` / `1.13×` vs Rust Best) and `18%` slower Cold / `22%` slower Warm on Linux x86_64 (**`1.18×` Cold / `1.22×` Warm**), while **faster than Rust on SDPLIB 1.2 (`0.82×` Cold / `0.87×` Warm Mac; `0.93×` Cold Linux)**. On `pilot87`, supernodal-tail QDLDL cut Mac runtime `4.5×` from `19.77 s` to **`4.41 s`** (Linux `6.09 s`, vs Rust `faer` `1.88 s` Mac / `4.13 s` Linux). Full per-file JSONs: [`benchmarks/v100_linux_wasm/`](./benchmarks/v100_linux_wasm/).
- **Real WebAssembly Runtime (`wasm-gc` & Linear `wasm`)**: Upstream Rust `Clarabel.rs v0.11.1` with `--features sdp` fails `wasm32-unknown-unknown` in `lapack-sys` without an external C/Fortran cross-toolchain (reproduced in [`.github/workflows/rust_wasm32_probe.yml`](./.github/workflows/rust_wasm32_probe.yml)). `clarabel.mbt` ships both targets zero-FFI (Browser Studio loads linear `docs/demo/clarabel_demo.wasm`):

| Target (`cmd/wasm_demo --release`) | Raw / Gzip / Brotli | Cold Load (Mac / Linux) | Peak V8 Heap | `gp500_122` (Rust Panics) | Drone MPC (`89×243`) | Portfolio 12-pt SOCP | Chordal SDP `100×100` |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| **`wasm-gc`** (`mac`/`linux_x86_64_wasm_gc.json`) | **`590.6 KB` raw (`208.8 KB` gz / `162.9 KB` Br)** | `1.16 / 3.48 ms` | `9.2 / 12.9 MB` | **`1.55 / 2.25 ms`** (`Solved`) | **`0.72 / 0.98 ms`** | **`1.13 / 1.74 ms`** | **`7.06 / 9.54 ms`** |
| **Linear `wasm`** (`docs/demo/clarabel_demo.wasm`) | `610.7 KB` raw (`238.4 KB` gz / `186.7 KB` Br) | `0.78 / 1.83 ms` | `5.7 / 5.9 MB` | `1.84 / 3.06 ms` (`Solved`) | `0.64 / 1.11 ms` | `1.67 / 3.04 ms` | `8.12 / 12.88 ms` |

---

### 4. Adversarial Certificate Hardening & Z3 Discrete Safety Contracts

Across five rounds of red-team attacks against our independent zero-MoonBit verifier ([`scripts/external_kkt_verifier.py`](./scripts/external_kkt_verifier.py), mirrored in [`diagnostics.mbt`](./diagnostics.mbt)), we closed redundant-row scale pollution (A), cross-coordinate residual masking (B), split-cone projected-margin loss (C), $A$-weighted negative cancellation (D), and $M = 2^{24}$ SOC/PSD projected stationarity (E) using componentwise backward errors ($\eta_p, \eta_d$) and exact Euclidean cone projection for `Nonneg`/`SOC`/`PSD` (conservative `UNVERIFIED` fallback on asymmetric cone defects). The regression suite achieves **`235 / 235` invalid rejected (`0` false `PASS`, `0` `UNVERIFIED`) + `37 / 37` valid metamorphic & split-cone invariance checks accepted** — and **`0` generic `UNVERIFIED` verdicts across all 78 real files** (`72 PASS`, `1 LARGE_SCALE_UNVERIFIED` `hinf12`, [`docs/reports/CERT_DEFINITION.md`](./docs/reports/CERT_DEFINITION.md)) — complemented by **`15 / 15` discrete safety contracts proved via `moon prove verified` (Z3 SMT)** over verified reference index/bounds models in [`verified/invariants.mbt`](./verified/invariants.mbt).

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

- **Honest Scope Boundaries ([`LIMITATIONS.md`](./docs/reports/LIMITATIONS.md))**: Continuous convex optimization only (no MILP/MIQP). Single-threaded pure-MoonBit QDLDL remains slower than Rust `faer` on fill-heavy sparse LPs (`pilot87`: `4.41 s` Mac / `6.09 s` Linux vs `1.88 s` / `4.13 s`) and low-treewidth `faer` SDPs (`truss5`, `mcp500-1`). On dense `1000×1000` `maxG51` and `500×500` `gpp500-1`, single-threaded iterations hit the hard `30 s` cap cleanly (`0` overruns). Mixing undecomposable `PSD(>256)` with nonsymmetric `Exp`/`Power`/`GenPower` cones returns structured `BadInputData` above the `1.5 GiB` `Int64` guard.
- **Documentation & Reports**:
  - **Judging & Walkthrough**: [**3-Min Judging Guide**](./docs/JUDGING.md) · [**Community Showcase (ZH)**](./docs/community_showcase_draft.md) · [**Changelog**](./CHANGELOG.md)
  - **Algorithms & Architecture**: [**Architecture**](./docs/reports/ARCHITECTURE.md) · [**Dual-Schur SDP**](./docs/reports/SCHUR_SDP_ALGORITHM.md) · [**GenPow Math & 50-Digit Audit**](./docs/reports/GENPOW_ALGORITHM.md)
  - **Benchmarks & Pre-Registrations**: [**78-File Benchmarks**](./docs/reports/THIRD_PARTY_BENCHMARKS.md) · [**Pre-Reg Unseen 18**](./docs/reports/PREREGISTRATION_UNSEEN_18.md) · [**Pre-Reg Blind 100**](./docs/reports/PREREGISTRATION_BLIND_100.md) · [**Wasm Portability**](./docs/reports/BENCHMARKS.md)
  - **Verification, Limits & Governance**: [**Certificate Spec**](./docs/reports/CERT_DEFINITION.md) · [**Ablation & Fuzz**](./docs/reports/FUZZ_VERIFICATION.md) · [**Limitations**](./docs/reports/LIMITATIONS.md) · [**Retrospective & AI Disclosure**](./docs/reports/RETROSPECTIVE.md)
- **License & Upstream Attribution**: [Apache-2.0](./LICENSE). Pure-MoonBit port and algorithmic extension built on [`oxfordcontrol/Clarabel.rs`](https://github.com/oxfordcontrol/Clarabel.rs) (`v0.11.1`, Paul Goulart & Oxford Control Group, Apache-2.0). See [`NOTICE`](./NOTICE).
