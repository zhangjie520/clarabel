# Timestamped Pre-Registration Protocol: 18 Unseen Third-Party Standard Files (`v0.13.0`)

> **Commit-Before-Code Anti-Overfitting Lock**: This manifest and protocol are committed to Git **before modifying a single line of solver code** relative to baseline `v0.11.1` (`53cd474`). None of these 18 files appear in the 60 existing benchmark files (`THIRD_PARTY_BENCHMARKS.md`). Zero files may be dropped, swapped, or edited after results are observed.

## 1. Frozen 18-File Unseen Holdout Suite (SHA256 Pinned)

- **Scope**: 5 Netlib LP (`.mps`) + 5 Maros-Mészáros Convex QP (`.SIF`) + 8 SDPLIB 1.2 (`.dat-s`), including two undecomposable `500×500` dense/high-treewidth SDPs (`mcp500-1`, `gpp500-1`) that exceed `v0.11.1`'s `dim <= 256` `SIZE_GUARD` and require `116.88 GiB` (`125.50 GB`) under standard explicit-Kronecker KKT assembly.
- **Execution Rules**: Single-threaded (`OPENBLAS_NUM_THREADS=1`, `OMP_NUM_THREADS=1`, `MKL_NUM_THREADS=1`, `RAYON_NUM_THREADS=1`), internal `time_limit = 30.0 s` (outer OS kill guard at `35.0 s`; any run exceeding `30.0 s` or terminating with `MaxTime` is strictly scored `TIMEOUT`), evaluated identically against upstream Rust `Clarabel.rs v0.11.1` (both Default and Best-of-Config) using [`scripts/external_kkt_verifier.py`](../../scripts/external_kkt_verifier.py).
- **Strict Canonical Reporting ([`CERT_DEFINITION.md`](./CERT_DEFINITION.md))**: Every file reports all four unified tiers — `KKT_1E6`, `BOTH_1E6` (`KKT_1E6 ∧ DIMACS ≤ 1e-6`), `STRICT_1E6` (`BOTH_1E6 ∧ COMPONENTWISE ≤ 1e-6`), and `CERT_1E8` (`STRICT_1E6 ∧ DIMACS ≤ 1e-8`) — plus raw/relative/DIMACS residuals and wall-clock ms. `REDUCED`, `SIZE_GUARD`, `TIMEOUT`, and `LARGE_SCALE_UNVERIFIED` are never counted as `PASS`.

| # | Problem | Family | `(n, m, nnzA)` | Max PSD `d` | SHA256 (12) |
| :-: | :--- | :--- | :---: | :-: | :---: |
| 1 | `beaconfd` | Netlib LP | `(262, 435, 3637)` | — | `7138e7b58b1d` |
| 2 | `capri` | Netlib LP | `(353, 741, 2237)` | — | `4932bc8861fc` |
| 3 | `etamacro` | Netlib LP | `(688, 1223, 3232)` | — | `41701e1add7a` |
| 4 | `lotfi` | Netlib LP | `(308, 461, 1386)` | — | `fcb90a1b5e02` |
| 5 | `agg3` | Netlib LP | `(302, 818, 4602)` | — | `1a6e78a0b7d2` |
| 6 | `HS52` | Maros-Mészáros | `(5, 3, 7)` | — | `1d4ae3457469` |
| 7 | `HS118` | Maros-Mészáros | `(15, 59, 93)` | — | `05de3052941e` |
| 8 | `CVXQP3_S` | Maros-Mészáros | `(100, 275, 422)` | — | `b385f66286bf` |
| 9 | `DUAL4` | Maros-Mészáros | `(75, 151, 225)` | — | `d6447e66004f` |
| 10 | `CONT-050` | Maros-Mészáros | `(2597, 7595, 17199)` | — | `39c3cb1637d0` |
| 11 | `truss5` | SDPLIB 1.2 | `(208, 1816, 2823)` | `10` | `9085b5086fb3` |
| 12 | `control4` | SDPLIB 1.2 | `(231, 1030, 20280)` | `40` | `f1086b1a6abd` |
| 13 | `hinf4` | SDPLIB 1.2 | `(13, 51, 118)` | `6` | `9ada79e69191` |
| 14 | `theta2` | SDPLIB 1.2 | `(498, 5050, 597)` | `100` | `3c837c54400e` |
| 15 | `gpp124-1` | SDPLIB 1.2 | `(125, 7750, 7874)` | `124` | `f2d21c7cf94f` |
| 16 | `arch2` | SDPLIB 1.2 | `(174, 13215, 3420)` | `161` | `3dccaff3d288` |
| 17 | `mcp500-1` | SDPLIB 1.2 | `(500, 125250, 500)` | **`500`** | `df9d8d3e2a79` |
| 18 | `gpp500-1` | SDPLIB 1.2 | `(501, 125250, 125750)` | **`500`** | `43b7575e0faa` |

## 2. Unaltered Post-Freeze Execution Results

- **Pre-registration commit**: `f51554f` (frozen before any `v0.12.0+` solver edits)
- **Evaluated `v0.13.0` solver core**: `454eacc` (raw per-file JSON receipts in `benchmarks/v100_linux_wasm/mac_arm64_unseen18.json` and `benchmarks/v100_linux_wasm/linux_x86_64_unseen18.json`)
- **Comparator**: Upstream Rust `Clarabel.rs v0.11.1` (single-threaded `OPENBLAS_NUM_THREADS=1`, `RAYON_NUM_THREADS=1`, 30.0 s timeout)
- **External Auditor**: `scripts/external_kkt_verifier.py` (zero MoonBit dependency, raw unscaled KKT + 6-error DIMACS + componentwise `eta_p`/`eta_d`)

### Aggregate Scorecard (18 Unseen Real-World Standard Files — All 4 Canonical Tiers)

| Suite | `clarabel.mbt` `KKT_1E6` / `BOTH_1E6` / `STRICT_1E6` / `CERT_1E8` | Rust Default `KKT` / `BOTH` / `STRICT` / `CERT_1E8` | Rust Best-of-Config `KKT` / `BOTH` / `STRICT` / `CERT_1E8` |
|---|---:|---:|---:|
| Netlib LP (5) | **5 / 5 / 3 / 3** | 5 / 5 / 3 / 3 | 5 / 5 / 3 / 3 *(DIMACS≤1e-8: 4)* |
| Maros-Mészáros QP (5) | **5 / 5 / 5 / 4** | 5 / 5 / 5 / 4 | 5 / 5 / 5 / 4 |
| SDPLIB 1.2 SDP (8) | **6 / 6 / 6 / 3** | 6 / 4 / 4 / 0 | 6 / 4 / 4 / 0 |
| **Total Unseen (18)** | **16 / 16 / 14 / 10** | 16 / 14 / 12 / 7 | 16 / 14 / 12 / 7 *(DIMACS≤1e-8: 8)* |

> Note: On `gpp500-1`, `clarabel.mbt`'s internal `time_limit = 30.0 s` enforces hard `time_limit = 30.0 s` with **`0` overruns** (`29.84 s` Mac / `29.86 s` Linux, `AlmostSolved`, strictly non-PASS) (never counted as a pass). On `agg3`, Rust Best-of-Config (`reg1e7`) reaches `DIMACS ≤ 1e-8` with `eta_p = 1.02e-5 > 1e-6`, so `CERT_1E8` (`STRICT_1E6 ∧ DIMACS ≤ 1e-8`) is `7/18` (`DIMACS_1E8 = 8/18`), while `clarabel.mbt` achieves **`10/18` `CERT_1E8`**.

### Per-File Unaltered Results (30.0 s Single-Threaded Cap)

| File | Family | Dim (`n × m`, max PSD) | `clarabel.mbt` Status / Time | `clarabel.mbt` `max_rel` / `DIMACS` | `clarabel.mbt` Verdict | Rust Default Status / Time | Rust Default `DIMACS` / Verdict | Rust Best Verdict |
|---|---|---|---:|---:|---|---:|---:|---|
| `beaconfd` | Netlib LP | 262×435 | Solved (10) / 4.8ms | 7.73e-09 / 1.17e-08 | **BOTH_1E6** | Solved (10) / 3.5ms | 1.17e-08 / BOTH_1E6 | BOTH_1E6 (reg1e7) |
| `capri` | Netlib LP | 353×741 | Solved (22) / 8.5ms | 9.25e-09 / 9.10e-09 | **CERT_1E8** | Solved (22) / 5.5ms | 9.10e-09 / CERT_1E8 | CERT_1E8 |
| `etamacro` | Netlib LP | 688×1223 | Solved (24) / 23.8ms | 4.24e-09 / 2.46e-09 | **CERT_1E8** | Solved (24) / 22.9ms | 2.46e-09 / CERT_1E8 | CERT_1E8 |
| `lotfi` | Netlib LP | 308×461 | Solved (21) / 4.9ms | 5.88e-10 / 3.78e-09 | **CERT_1E8** | Solved (21) / 3.4ms | 3.78e-09 / CERT_1E8 | CERT_1E8 |
| `agg3` | Netlib LP | 302×818 | Solved (29) / 23.7ms | 4.50e-08 / 2.25e-08 | **BOTH_1E6** | Solved (29) / 19.0ms | 2.24e-08 / BOTH_1E6 | BOTH_1E6 (reg1e7) |
| `HS52` | Maros-Meszaros | 5×3 | Solved (0) / 0.0ms | 1.11e-15 / 5.22e-16 | **CERT_1E8** | Solved (0) / 0.1ms | 6.62e-16 / CERT_1E8 | CERT_1E8 |
| `HS118` | Maros-Meszaros | 15×59 | Solved (11) / 0.2ms | 2.07e-08 / 1.19e-08 | **STRICT_1E6** | Solved (11) / 0.2ms | 1.19e-08 / STRICT_1E6 | STRICT_1E6 |
| `CVXQP3_S` | Maros-Meszaros | 100×275 | Solved (11) / 2.0ms | 1.65e-10 / 8.26e-11 | **CERT_1E8** | Solved (11) / 1.5ms | 8.26e-11 / CERT_1E8 | CERT_1E8 |
| `DUAL4` | Maros-Meszaros | 75×151 | Solved (12) / 2.7ms | 7.17e-10 / 2.88e-10 | **CERT_1E8** | Solved (12) / 2.3ms | 2.88e-10 / CERT_1E8 | CERT_1E8 |
| `CONT-050` | Maros-Meszaros | 2597×7595 | Solved (9) / 64.5ms | 1.19e-09 / 5.37e-10 | **CERT_1E8** | Solved (9) / 53.0ms | 5.37e-10 / CERT_1E8 | CERT_1E8 |
| `truss5` | SDPLIB 1.2 | 208×1816, PSD 10×10 | Solved (18) / 1.29s (Linux 1.74s) | 2.52e-07 / 1.42e-07 | **STRICT_1E6** | Solved (18) / 438.3ms (Linux 450.0ms) | 1.21e-07 / STRICT_1E6 | STRICT_1E6 (no_chordal) |
| `control4` | SDPLIB 1.2 | 231×1030, PSD 40×40 | Solved (32) / 419.4ms (Linux 572.8ms) | 6.16e-08 / 1.08e-07 | **STRICT_1E6** | Solved (35) / 672.5ms (Linux 986.1ms) | 4.21e-03 / KKT_1E6 | KKT_1E6 |
| `hinf4` | SDPLIB 1.2 | 13×51, PSD 6×6 | AlmostSolved (23) / 1.5ms | 7.16e-08 / 5.28e-05 | REDUCED | Solved (22) / 34.4ms | 1.32e-05 / KKT_1E6 | KKT_1E6 (reg1e7) |
| `theta2` | SDPLIB 1.2 | 498×5050, PSD 100×100 | Solved (12) / 290.3ms (Linux 376.7ms) | 9.12e-10 / 4.56e-10 | **CERT_1E8** | Solved (10) / 14.74s (Linux 18.75s) | 9.04e-08 / STRICT_1E6 | STRICT_1E6 (chordal=false: 14.80s Mac / 18.84s Linux) |
| `gpp124-1` | SDPLIB 1.2 | 125×7750, PSD 124×124 | Solved (30) / 775.7ms (Linux 1.05s) | 2.26e-07 / 3.28e-07 | **STRICT_1E6** | TIMEOUT (0) / 30.00s | — / TIMEOUT | TIMEOUT |
| `arch2` | SDPLIB 1.2 | 174×13215, PSD 161×161 | Solved (25) / 1.76s (Linux 2.27s) | 3.31e-10 / 1.73e-10 | **CERT_1E8** | Solved (24) / 1.64s (Linux 2.64s) | 3.99e-08 / STRICT_1E6 | STRICT_1E6 |
| `mcp500-1` | SDPLIB 1.2 | 500×125250, PSD 500×500 | Solved (13) / 3.10s (Linux 4.10s) | 3.01e-09 / 2.94e-09 | **CERT_1E8** | Solved (12) / 1.01s (Linux 1.55s) | 1.18e-08 / STRICT_1E6 | STRICT_1E6 |
| `gpp500-1` | SDPLIB 1.2 | 501×125250, PSD 500×500 | AlmostSolved (22) / 29.84s (Linux 29.86s, 0 overrun) | 1.28e-04 / 1.41e-05 | REDUCED (hard 30s cap) | ERROR / TIMEOUT | — / FAIL | FAIL |
