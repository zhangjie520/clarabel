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

## 2. Results (Pending — To Be Populated After `v0.12.0` Implementation)

*Not yet executed. Results will be recorded in a subsequent commit after solver implementation is complete.*
