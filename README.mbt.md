# clarabel.mbt

[![CI](https://github.com/zhangjie520/clarabel/actions/workflows/ci.yml/badge.svg)](https://github.com/zhangjie520/clarabel/actions/workflows/ci.yml)
[![mooncakes.io](https://img.shields.io/badge/mooncakes.io-zhangjie520%2Fclarabel-38bdf8.svg)](https://mooncakes.io/docs/zhangjie520/clarabel)

**English** | [**中文文档 (Chinese)**](./README_zh.md) · [**▶ Run Offline in Browser →**](https://zhangjie520.github.io/clarabel/demo/)

**A complete seven-cone convex optimizer in `480.8 KB` raw (`139.7 KB` Brotli) WebAssembly — 100% pure MoonBit, zero FFI, compiling from one codebase to `wasm`, `wasm-gc`, `js`, and `native`.** Upstream Rust [`Clarabel.rs v0.11.1`](https://github.com/oxfordcontrol/Clarabel.rs)'s `sdp` feature fails `wasm32-unknown-unknown` in `lapack-sys` without an external C/Fortran cross-toolchain; `clarabel.mbt` (`v0.12.0`, Apache-2.0) ships all 7 cones (`LP · QP · SOCP · Exp · Power · GenPower · SDP`) with zero external numerical libraries.

Extending `Clarabel.rs` with **two pure-MoonBit numerical engines** (Matrix-Free FKN Dual-Schur SDP + Arbitrary-Dimensional `GenPowerCone` Rank-(3,3) Primal-Dual & $O(d)$ 3rd-Order), `clarabel.mbt`:
- Cuts single-threaded solve time on real SDPLIB `theta2` (`100×100`) from **`14.81 s` to `0.416 s` (`35.6×` faster)** while reducing the DIMACS residual by `198×` (`4.56e-10`), and solves `500×500` `mcp500-1` in `5.95 s` (`2.94e-9`).
- Passes **`62 / 78` `STRICT_1E6`** and **`41 / 78` `CERT_1E8`** across **78 unmodified third-party standard files** (vs Rust Default `55 / 37` and Best-of-Config `57 / 37`), including `10 / 18` `CERT_1E8` vs Rust Best `7 / 18` on the commit-`f51554f` pre-registered unseen suite.
- Passes **`88 / 90` (`97.8%`)** bounded problems on the commit-`0b8d623` pre-registered `GenPowerCone` blind benchmark vs **`59 / 90` (`65.6%`)** for Rust's best fixed configuration ($p = 2.98\times 10^{-8}$).

> **480.8 KB raw (`139.7 KB` Brotli) · `35.6×` on `theta2` · `88 / 90` vs `59 / 90` Blind GenPow · `41 / 78` vs `37 / 78` `CERT_1E8`**

[**▶ Open Live Offline Browser Studio**](https://zhangjie520.github.io/clarabel/demo/) · [**Dual-Schur SDP Paper**](./SCHUR_SDP_ALGORITHM.md) · [**GenPow Math & 50-Digit Audit**](./GENPOW_ALGORITHM.md) · [**Full 78-File Benchmarks**](./THIRD_PARTY_BENCHMARKS.md)

[![clarabel.mbt live WebAssembly GenPowerCone Reversal Lab, real .dat-s browser solve, and Drone MPC Farkas halt](./docs/demo/demo_preview.gif)](https://zhangjie520.github.io/clarabel/demo/)

---

### Breakthrough 1 — Matrix-Free FKN Dual-Schur SDP ([`SCHUR_SDP_ALGORITHM.md`](./SCHUR_SDP_ALGORITHM.md))

Materializing the explicit $O(d^4)$ symmetric-Kronecker Hessian requires **`15.19 GiB`** on `300×300` `theta6` and **`116.88 GiB`** on `500×500` `mcp500-1`. Our implicit 4-tier FKN Dual-Schur engine (`schur_kkt.mbt`) + Householder/Golub-Kahan dense kernels (`dense.mbt`) eliminates explicit $O(d^4)$ assembly into $O(n^2 + d^2)$ storage with factored $R^{-T}(R^{-1} X R^{-T})R^{-1}$ congruence at high $\kappa(W)$:

| Real SDPLIB 1.2 File | Previous Bottleneck (`v0.11.1` / Rust) | **`clarabel.mbt v0.12.0` (1-Thread Default)** | Comparison vs Rust `Clarabel.rs v0.11.1` |
| :--- | :--- | :---: | :--- |
| **`theta2`** (`100×100`) | Rust `14.81 s` (`9.04e-8`) | **`0.416 s` · `CERT_1E8` (`4.56e-10`)** | **`35.6×` faster**, `198×` tighter DIMACS |
| **`arch0`** (`161×161`) | `v0.11.1` `>30 s TIMEOUT`; Rust `faer` `5.18 s` | **`3.53 s` · `CERT_1E8` (`2.5e-9`)** | **`1.47×` faster**, `40×` tighter DIMACS |
| **`mcp500-1`** (`500×500`) | `v0.11.1` `SIZE_GUARD` (`116.88 GiB` Kron.) | **`5.95 s` · `CERT_1E8` (`2.94e-9`)** | `5.6×` slower than Rust (`1.06 s`), `4×` tighter, `0` FFI |
| **`theta6`** (`300×300`)\* | `v0.11.1` `SIZE_GUARD`; Rust `>62 s TIMEOUT` | **`43.0 s` · `CERT_1E8` (`2.92e-9`)** | Solves under 60 s cap where Rust times out `>62 s` |

> \*In the strict 30 s Suite D protocol, both solvers hit `TIMEOUT` on `theta6` and `maxG51`; under a 60 s cap, `clarabel.mbt` completes `theta6` (`setup = 28.7 ms`) while Rust still times out `>62 s`. Across the 48 Core real files, single-threaded geomean vs Rust is **`1.16×` Cold / `1.17×` Warm (`>1×` = slower, i.e., `16%` slower overall; `1.06×` on SDPLIB 1.2, `1.00×` on Maros-Mészáros QP)**.

---

### Breakthrough 2 — Why 3rd-Order Correction Hurts Alone, Then Surges With Primal-Dual Scaling ([`GENPOW_ALGORITHM.md`](./GENPOW_ALGORITHM.md))

In our 5-way same-solver causal ablation on 500 hard generalized power cone problems (`FUZZ_VERIFICATION.md`), adding our $O(d)$ 3rd-order barrier contraction *without* Dahl-Andersen Primal-Dual scaling **degrades** pass rate (`393 → 135 / 500`), whereas pairing Rank-(3,3) Primal-Dual scaling + 3rd-order surges to **`491 / 500`** (`+318 / 500` 2nd-order interaction, `-41.6%` wall time vs original dual-only):

```text
500-Case Same-Solver GenPowerCone Ablation (BOTH_1E6)
  A  Original Dual-Only              ███████████████░░░░░  392 / 500 (78.4%)
  B  Mz Scale Normalization Only     ███████████████░░░░░  393 / 500 (78.6%)
  C  Norm + Rank-(3,3) Primal-Dual   █████████████████░░░  431 / 500 (86.2%)
  D  Norm + 3rd-Order (No PD)        █████░░░░░░░░░░░░░░░  135 / 500 (27.0%)  <- hurts alone!
  E  Full: Norm + PD + 3rd-Order     ████████████████████  491 / 500 (98.2%)  <- +318 interaction
```

On the **Pre-Registered Blind 100** (`seed = 20270601`, `d2 ∩ dev = ∅`, automated Linux CI Rust artifact in [`PREREGISTRATION_BLIND_100.md`](./PREREGISTRATION_BLIND_100.md)): **`88 / 90` (`97.8%`)** bounded `BOTH_1E6` (`82 / 90` `CERT_1E8`) vs Rust Default `52 / 90` (`57.8%`), Rust BestFixed `59 / 90` (`65.6%`, $p = 2.98\times 10^{-8}$), and Rust 4-Config Oracle `67 / 90` (`74.4%`). On 4 real-data applications (`examples/genpow_apps/`): **`4 / 4` `CERT_1E8`** (`<= 8.82e-9`) vs Rust Default `1 / 4` and BestFixed `2 / 4`. Audited across **100 points against a 50-digit decimal dense oracle** (`100/100` $H_{\text{PD}} \succ 0$).

---

### Full 78-File Real-World Benchmark Ledger (`v0.12.0`, Single-Threaded)

All 78 unmodified files are SHA256-pinned and audited by our standalone Python/NumPy/SciPy verifier (`scripts/external_kkt_verifier.py`, zero MoonBit/solver imports, `0/220` adversarial false `PASS` + `36/36` metamorphic & split-cone invariance checks). Canonical predicate definitions are pinned in [`CERT_DEFINITION.md`](./CERT_DEFINITION.md): `KKT_1E6` (`max_rel ≤ 1e-6`), `BOTH_1E6` (`KKT_1E6 ∧ DIMACS ≤ 1e-6`), `STRICT_1E6` (`BOTH_1E6 ∧ componentwise ≤ 1e-6`), `CERT_1E8` (`STRICT_1E6 ∧ DIMACS ≤ 1e-8`).

| Real-World Benchmark Suite | Files | `clarabel.mbt v0.12.0` (`KKT / BOTH / STRICT / CERT_1E8`) | Rust Default (`KKT / BOTH / STRICT / CERT_1E8`) | Rust Best-of-Config (`KKT / BOTH / STRICT / CERT_1E8`) | Report |
| :--- | :-: | :---: | :---: | :---: | :--- |
| **Core Standard Suite** (16 LP + 16 QP + 16 SDP) | 48 | **`46 / 42 / 41 / 26`**† | `40 / 37 / 36 / 27` | `44 / 38 / 37 / 27` | [`THIRD_PARTY_BENCHMARKS.md`](./THIRD_PARTY_BENCHMARKS.md) |
| **Hard / Large Stress Suite** (30 s cap) | 12 | **`10 / 9 / 8 / 5`** | `10 / 9 / 8 / 3` | `10 / 9 / 8 / 3` | [`THIRD_PARTY_BENCHMARKS.md`](./THIRD_PARTY_BENCHMARKS.md) |
| **Pre-Registered Unseen Suite** (`f51554f`, 30 s cap) | 18 | **`15 / 15 / 13 / 10`** | `14 / 13 / 11 / 7` | `16 / 14 / 12 / 7` | [`PREREGISTRATION_UNSEEN_18.md`](./PREREGISTRATION_UNSEEN_18.md) |
| **Combined Real-World Total** | **78** | **`71 / 66 / 62 / 41`** | `64 / 59 / 55 / 37` | `70 / 61 / 57 / 37` | [`THIRD_PARTY_BENCHMARKS.md`](./THIRD_PARTY_BENCHMARKS.md) |

> †On the 48 Core suite, `clarabel.mbt` trails Rust by 1 file on `CERT_1E8` (`26` vs `27`, border threshold on `qap5`: `1.11e-8` vs `1.51e-9`) while leading on `KKT_1E6` (`+2`), `BOTH_1E6` (`+4`), `STRICT_1E6` (`+4`), and leading all four tiers in combined 78-file totals (`+1 KKT`, `+5 BOTH`, `+5 STRICT`, `+4 CERT_1E8` over Rust Best-of-Config).

---

### Independent CLI Verification & Quick Start (`moonc >= 1.0.0-rc3`)

Verify any unseen `.mps`, `.qps`, `.sif`, `.dat-s`, or `.json` file directly with the standalone pure-MoonBit native CLI (zero external dependencies):

```bash
moon run --target native --release cmd/judge_bench -- --input path/to/files --tol 1e-8 --time-limit 30 --json out.json
```

Install as a MoonBit library (`141/141` native tests — `140` cross-target tests across `wasm`, `wasm-gc`, `js`, `native` + `1` native-only `cmd/judge_bench` test — `90.8%` overall / `91.8%` core line coverage, 3-OS × 4-target debug+release CI):

```bash
moon add zhangjie520/clarabel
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

### Performance & Scope Boundaries ([`LIMITATIONS.md`](./LIMITATIONS.md))

- **Single-Threaded Speed vs Rust**: 48-Core geomean is **`1.16×` Cold / `1.17×` Warm (`>1×` = slower)** vs single-threaded Rust `Clarabel.rs`; fill-heavy large sparse LPs (`pilot87`: `19.77 s` vs `1.79 s`) and low-treewidth `faer` SDPs (`truss5`: `7.01 s` vs `0.39 s`, `mcp500-1`: `5.95 s` vs `1.06 s`) remain slower under scalar simplicial QDLDL.
- **30 s Single-Threaded Cap at Large Dense SDPs**: On `1000×1000` `maxG51` and dense `500×500` `gpp500-1`, matrix-free Dual-Schur setup finishes in `< 100 ms`, but 1-thread $O(d^3)$ iterations exceed 30 s (`TIMEOUT` for both `clarabel.mbt` and Rust).
- **Mixed-Cone Large PSD Guard & Browser Heap**: Pure PSD and PSD + Nonnegative problems route to matrix-free Dual-Schur (`0/78` `SIZE_GUARD`); mixing an undecomposable `PSD(dim > 256)` with `Zero`/`SOC`/`Exp`/`Power`/`GenPower` cones returns a structured `BadInputData` error above the `1.5 GiB` `Int64` budget. Interactive Wasm32 tabs are recommended up to `n ≤ 1,500`, `d ≤ 160`. Continuous convex only (no MILP/MIQP).

---

### Documentation & Reproducibility Index

[**Architecture**](./ARCHITECTURE.md) · [**Dual-Schur SDP**](./SCHUR_SDP_ALGORITHM.md) · [**GenPow Algorithm**](./GENPOW_ALGORITHM.md) · [**60 Real Benchmarks**](./THIRD_PARTY_BENCHMARKS.md) · [**Pre-Reg Unseen 18**](./PREREGISTRATION_UNSEEN_18.md) · [**Pre-Reg Blind 100**](./PREREGISTRATION_BLIND_100.md) · [**Ablation & Fuzz**](./FUZZ_VERIFICATION.md) · [**Certificate Spec**](./CERT_DEFINITION.md) · [**Wasm Portability**](./BENCHMARKS.md) · [**Limitations**](./LIMITATIONS.md) · [**Retrospective & AI Disclosure**](./RETROSPECTIVE.md) · [**Changelog**](./CHANGELOG.md)

<details>
<summary><strong>All 7 Cones, 5 Turnkey Scenarios & Full Reproducibility Commands</strong></summary>

$$
\min_{x,\, s} \; \tfrac{1}{2} x^T P x + q^T x \quad \text{s.t.} \quad A x + s = b, \quad s \in \mathcal{K} = \mathcal{K}_1 \times \cdots \times \mathcal{K}_k
$$

- **7 Cones**: `ZeroConeT(d)`, `NonnegativeConeT(d)`, `SecondOrderConeT(d)`, `ExponentialConeT`, `PowerConeT(α)`, `GenPowerConeT(α, d2)`, `PSDTriangleConeT(d)` (Chordal DirectLDL + Matrix-Free FKN Dual-Schur).
- **5 Turnkey Scenarios (`scenarios.mbt`, `moon run cmd/main`)**: Markowitz SOCP + `sweep_markowitz_frontier`, Max-Entropy & Logistic `ExpCone`, Goemans-Williamson Max-Cut SDP, Cobb-Douglas `GenPowerCone`, and Control-System Continuous-Time Lyapunov LMI (`2×PSDTriangleConeT`).
- **Zero-Dep Parsers & Templates**: `parse_mps` (`.mps`/`.qps`/`.SIF`), `parse_sdpa` (`.dat-s`), `parse_json_problem`, `ParametricSolver`, [`docs/demo/clarabel.d.ts`](./docs/demo/clarabel.d.ts), [`examples/js-esm/`](./examples/js-esm/), [`examples/mooncakes-consumer/`](./examples/mooncakes-consumer/).

```bash
moon check --deny-warn --target all && moon test --target all --release && moon run cmd/main
python3 scripts/judge_audit.py --file examples/genpow_reversals/gp500_112_high_dim1_dim2_illcond.json
python3 scripts/test_verifier_adversarial.py && python3 scripts/audit_genpow_high_precision.py && python3 scripts/check_docs_consistency.py
python3 scripts/run_unseen_18.py && python3 scripts/run_prereg_blind_100.py --seed 20270601
python3 scripts/run_hard_suite_12.py && python3 scripts/run_third_party_suite.py
```

</details>

---

## Upstream Attribution & License

- **License**: [Apache-2.0](./LICENSE)
- **Upstream Source**: Pure-MoonBit port of [`oxfordcontrol/Clarabel.rs`](https://github.com/oxfordcontrol/Clarabel.rs) (`v0.11.1`, Paul Goulart & Oxford Control Group, Apache-2.0). See [`NOTICE`](./NOTICE).
