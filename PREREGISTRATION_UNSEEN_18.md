# Timestamped Pre-Registration Protocol: 18 Unseen Third-Party Standard Files (`v0.12.0`)

> **Commit-Before-Code Anti-Overfitting Lock**: This manifest and protocol are committed to Git **before modifying a single line of solver code** relative to baseline `v0.11.1` (`53cd474`). None of these 18 files appear in the 60 existing benchmark files (`THIRD_PARTY_BENCHMARKS.md`). Zero files may be dropped, swapped, or edited after results are observed.

## 1. Frozen 18-File Unseen Holdout Suite (SHA256 Pinned)

- **Scope**: 5 Netlib LP (`.mps`) + 5 Maros-Mészáros Convex QP (`.SIF`) + 8 SDPLIB 1.2 (`.dat-s`), including two undecomposable `500×500` dense/high-treewidth SDPs (`mcp500-1`, `gpp500-1`) that exceed `v0.11.1`'s `dim <= 256` `SIZE_GUARD` and exceed 100 GiB under standard explicit-Kronecker KKT assembly.
- **Execution Rules**: Single-threaded (`OPENBLAS_NUM_THREADS=1`, `OMP_NUM_THREADS=1`, `MKL_NUM_THREADS=1`, `RAYON_NUM_THREADS=1`), 30.0 s OS-enforced wall-clock timeout per file, evaluated identically against upstream Rust `Clarabel.rs v0.11.1` (both Default and Best-of-Config) using [`scripts/external_kkt_verifier.py`](./scripts/external_kkt_verifier.py).
- **Strict Non-Inflation Reporting**: Every file reports exact `STRICT_1E8` (`DIMACS <= 1e-8 ∧ KKT <= 1e-6 ∧ COMPONENTWISE <= 1e-6`), `BOTH_1E6` (`KKT <= 1e-6 ∧ DIMACS <= 1e-6`), `KKT_1E6`, raw/relative/DIMACS residuals, and wall-clock ms. `REDUCED`, `SIZE_GUARD`, `TIMEOUT`, and `LARGE_SCALE_UNVERIFIED` are never counted as `PASS`.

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

- **Pre-registration commit**: `f51554f` (frozen before any `v0.12.0` solver edits)
- **Frozen solver commit audited**: `698ccd9577eb` (`clarabel.mbt v0.12.0`, single-threaded native `--release`)
- **Comparator**: Upstream Rust `Clarabel.rs v0.11.1` (single-threaded `OPENBLAS_NUM_THREADS=1`, `RAYON_NUM_THREADS=1`, 30.0 s timeout)
- **External Auditor**: `scripts/external_kkt_verifier.py` (zero MoonBit dependency, raw unscaled KKT + 6-error DIMACS)

### Aggregate Scorecard (18 Unseen Real-World Standard Files)

| Suite | `clarabel.mbt` KKT | `clarabel.mbt` BOTH (`1e-6`) | `clarabel.mbt` Strict (`1e-8`) | Rust Default KKT / BOTH / `1e-8` | Rust Best-of-Config KKT / BOTH / `1e-8` |
|---|---:|---:|---:|---:|---:|
| Netlib LP (5) | **5/5** | **5/5** | **3/5** | 5/5 / 5/5 / 3/5 | 5/5 / 5/5 / 4/5 |
| Maros-Mészáros QP (5) | **5/5** | **5/5** | **4/5** | 5/5 / 5/5 / 4/5 | 5/5 / 5/5 / 4/5 |
| SDPLIB 1.2 SDP (8) | **5/8** | **5/8** | **3/8** | 4/8 / 3/8 / 0/8 | 6/8 / 4/8 / 0/8 |
| **Total Unseen (18)** | **15/18** | **15/18** | **10/18** | 14/18 / 13/18 / 7/18 | 16/18 / 14/18 / 8/18 |

### Per-File Unaltered Results (30.0 s Single-Threaded Cap)

| File | Family | Dim (`n × m`, max PSD) | `clarabel.mbt` Status / Time | `clarabel.mbt` `max_rel` / `DIMACS` | `clarabel.mbt` Verdict | Rust Default Status / Time | Rust Default `DIMACS` / Verdict | Rust Best Verdict |
|---|---|---|---:|---:|---|---:|---:|---|
| `beaconfd` | Netlib LP | 262×435 | Solved (10) / 4.8ms | 7.73e-09 / 1.17e-08 | **BOTH 1e-6** | Solved (10) / 3.5ms | 1.17e-08 / BOTH 1e-6 | BOTH 1e-6 (reg1e7) |
| `capri` | Netlib LP | 353×741 | Solved (22) / 8.5ms | 9.25e-09 / 9.10e-09 | **STRICT 1e-8** | Solved (22) / 5.5ms | 9.10e-09 / STRICT 1e-8 | STRICT 1e-8 |
| `etamacro` | Netlib LP | 688×1223 | Solved (24) / 33.6ms | 4.23e-09 / 2.46e-09 | **STRICT 1e-8** | Solved (24) / 23.0ms | 2.46e-09 / STRICT 1e-8 | STRICT 1e-8 |
| `lotfi` | Netlib LP | 308×461 | Solved (21) / 4.3ms | 5.88e-10 / 3.78e-09 | **STRICT 1e-8** | Solved (21) / 3.2ms | 3.78e-09 / STRICT 1e-8 | STRICT 1e-8 |
| `agg3` | Netlib LP | 302×818 | Solved (29) / 32.6ms | 4.48e-08 / 2.24e-08 | **BOTH 1e-6** | Solved (29) / 19.7ms | 2.24e-08 / BOTH 1e-6 | STRICT 1e-8 (reg1e7) |
| `HS52` | Maros-Meszaros | 5×3 | Solved (0) / 0.0ms | 1.11e-15 / 5.22e-16 | **STRICT 1e-8** | Solved (0) / 0.1ms | 6.62e-16 / STRICT 1e-8 | STRICT 1e-8 |
| `HS118` | Maros-Meszaros | 15×59 | Solved (11) / 0.2ms | 2.07e-08 / 1.19e-08 | **BOTH 1e-6** | Solved (11) / 0.1ms | 1.19e-08 / BOTH 1e-6 | BOTH 1e-6 |
| `CVXQP3_S` | Maros-Meszaros | 100×275 | Solved (11) / 1.5ms | 1.65e-10 / 8.26e-11 | **STRICT 1e-8** | Solved (11) / 1.2ms | 8.26e-11 / STRICT 1e-8 | STRICT 1e-8 |
| `DUAL4` | Maros-Meszaros | 75×151 | Solved (12) / 2.5ms | 7.17e-10 / 2.88e-10 | **STRICT 1e-8** | Solved (12) / 2.3ms | 2.88e-10 / STRICT 1e-8 | STRICT 1e-8 |
| `CONT-050` | Maros-Meszaros | 2597×7595 | Solved (9) / 137.8ms | 1.19e-09 / 5.37e-10 | **STRICT 1e-8** | Solved (9) / 56.3ms | 5.37e-10 / STRICT 1e-8 | STRICT 1e-8 |
| `truss5` | SDPLIB 1.2 | 208×1816, PSD 10×10 | Solved (18) / 7.01s | 2.56e-07 / 1.45e-07 | **BOTH 1e-6** | AlmostSolved (19) / 385.0ms | 4.25e-06 / REDUCED | BOTH 1e-6 (reg1e7) |
| `control4` | SDPLIB 1.2 | 231×1030, PSD 40×40 | Solved (32) / 645.6ms | 5.19e-08 / 1.17e-07 | **BOTH 1e-6** | Solved (32) / 726.2ms | 2.88e-03 / PASS | PASS (no_chordal) |
| `hinf4` | SDPLIB 1.2 | 13×51, PSD 6×6 | AlmostSolved (25) / 1.7ms | 3.29e-08 / 6.19e-05 | REDUCED | Solved (20) / 1.4ms | 8.65e-06 / REDUCED | PASS (no_chordal) |
| `theta2` | SDPLIB 1.2 | 498×5050, PSD 100×100 | Solved (12) / 415.8ms | 9.12e-10 / 4.56e-10 | **STRICT 1e-8** | Solved (10) / 14.81s | 9.04e-08 / BOTH 1e-6 | BOTH 1e-6 |
| `gpp124-1` | SDPLIB 1.2 | 125×7750, PSD 124×124 | AlmostSolved (28) / 1.57s | 4.08e-07 / 9.74e-07 | REDUCED | TIMEOUT (0) / 30.00s | — / TIMEOUT | TIMEOUT |
| `arch2` | SDPLIB 1.2 | 174×13215, PSD 161×161 | Solved (25) / 3.06s | 3.08e-10 / 1.71e-10 | **STRICT 1e-8** | Solved (24) / 1.74s | 3.56e-08 / BOTH 1e-6 | BOTH 1e-6 |
| `mcp500-1` | SDPLIB 1.2 | 500×125250, PSD 500×500 | Solved (13) / 5.95s | 3.01e-09 / 2.94e-09 | **STRICT 1e-8** | Solved (12) / 1.06s | 1.18e-08 / BOTH 1e-6 | BOTH 1e-6 |
| `gpp500-1` | SDPLIB 1.2 | 501×125250, PSD 500×500 | MaxTime (12) / 32.32s | 2.32e-02 / 1.43e-03 | TIMEOUT | TIMEOUT (0) / 30.00s | — / TIMEOUT | TIMEOUT |
