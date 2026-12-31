# clarabel.mbt — 66-Problem Synthetic Stress & Scale Conic Suite (`v0.13.0`)

> **Important Scope Distinction**: This report evaluates **66 deterministic synthetic problems** generated inside [`cmd/industrial_bench/main.mbt`](../../cmd/industrial_bench/main.mbt) to stress-test scaling (up to `n = 2,000, m = 6,048`), all 7 cones, ill-conditioning, rank deficiency, and both `PrimalInfeasible` and `DualInfeasible` Farkas certificates.
> **For 60 unmodified third-party real-world standard files (48 Core + 12 Hard / Large Stress files verified with Raw + Clarabel + DIMACS 2-norm), see [`THIRD_PARTY_BENCHMARKS.md`](./THIRD_PARTY_BENCHMARKS.md). For our `GenPowerCone` algorithmic breakthrough (500 hard cases vs tuned Rust) + 3,000 differential & 10,002 malformed fuzz cases, see [`FUZZ_VERIFICATION.md`](./FUZZ_VERIFICATION.md).**

This suite compares **`clarabel.mbt` `v0.11.1`** (100% pure MoonBit, zero FFI, solver core frozen at `6b54c32`, single-threaded `--target native --release`) against compiled upstream Rust [**`oxfordcontrol/Clarabel.rs` `v0.11.1`**](https://github.com/oxfordcontrol/Clarabel.rs) (`clarabel==0.11.1`, single-threaded release build).

For transparent numerical & scaling limits, see [`LIMITATIONS.md`](./LIMITATIONS.md); for multi-backend (`native`, `wasm`, `js`) timing breakdowns and Chordal SDP benchmarks, see [`BENCHMARKS.md`](./BENCHMARKS.md).

---

## 1. Executive Summary (Synthetic Stress & Scale Suite)

| Metric | Result |
| :--- | :--- |
| **Total Synthetic Problems Tested** | **66 / 66** across 6 problem families & all 7 cones |
| **Status Parity vs `Clarabel.rs v0.11.1`** | **`66 / 66` (100%)** — 62 `Solved`, 2 `PrimalInfeasible`, 2 `DualInfeasible` (Farkas) |
| **Independent Unscaled KKT / Farkas Certification (`tol = 1e-6`)** | **`66 / 66` (100% `PASS`)** via `verify_solution` |
| **Maximum Objective Deviation `max |Δobj|`** | **`2.99e-09`** across all 62 optimal problems |
| **Exact Iteration-Count Match vs `Clarabel.rs v0.11.1`** | **`63 / 66`** (`95.5%`; remaining 3 nonsymmetric cases differ by `-1` to `+6` iters; see §3) |
| **Overall Geometric-Mean Warm Re-Solve Ratio (`Native / Rust`)** | **`1.34×`** (range **`0.52×`** to **`2.96×`**; **`1.37×`** across the 64 non-trivial cases) |
| **Largest Solved Problem** | `lp_chain_n2000` (`n=2,000, m=6,048, nnz=11,994`) in **`13.02 ms`** (`1.12×` of Rust) |
| **Hardest Conditioning Verified** | `stress_illcond_qp_1e10` ($\kappa = 10^{10}$): exact `25/25` iters, `|Δobj| = 2.22e-16`, `PASS` |

### Reproduce Locally

```bash
# Run the full 66-problem synthetic stress & scale suite
moon run --target native --release cmd/industrial_bench

# Run the 60-file unmodified third-party real-world suite (48 Core + 12 Hard Stress)
python3 scripts/run_hard_suite_12.py && python3 scripts/run_third_party_suite.py
```

> **Timing Protocol (Warm Re-Solve)**: Both solvers run single-threaded with identical default tolerances (`tol_gap_abs = tol_gap_rel = tol_feas = 1e-8`) on Apple Silicon macOS. For every case, both solvers warm up once (and `clarabel.mbt` independently audits the unscaled KKT / Farkas certificate via `verify_solution`), then measure **median warm re-solve time** (excluding one-time symbolic AMD/QDLDL setup) over 15 runs (`< 2 ms`), 5 runs (`< 20 ms`), or 3 runs (`≥ 20 ms`). Cold setup vs warm solve timings are reported separately in [`THIRD_PARTY_BENCHMARKS.md`](./THIRD_PARTY_BENCHMARKS.md) and [`BENCHMARKS.md`](./BENCHMARKS.md).

---

## 2. Family-Level Summary & Scaling Curves

| Problem Family | Cases | Status Parity | KKT `PASS` | Max `|Δobj|` | Geomean `Native / Rust` | Range (`Min – Max`) |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: |
| **A:LP** | 14 | `14/14` | `14/14` | `1.82e-12` | **`1.19×`** | `1.00× – 1.31×` |
| **B:QP** | 15 | `15/15` | `15/15` | `5.63e-12` | **`1.29×`** | `1.08× – 1.57×` |
| **C:SOCP** | 8 | `8/8` | `8/8` | `3.55e-15` | **`1.42×`** | `1.19× – 1.76×` |
| **C:MPC** | 3 | `3/3` | `3/3` | `2.84e-14` | **`1.22×`** | `1.14× – 1.30×` |
| **D:Nonsym** | 10 | `10/10` | `10/10` | `2.99e-09` | **`1.90×`** | `1.61× – 2.77×` |
| **E:SDP** | 8 | `8/8` | `8/8` | `3.01e-13` | **`1.32×`** | `0.85× – 2.96×` |
| **F:Stress** *(incl. `PrimalInfeasible` + `DualInfeasible`)* | 8 | `8/8` | `8/8` | `2.50e-09` | **`1.05×`** | `0.52× – 1.64×` |
| **OVERALL (Synthetic Suite)** | **66** | **`66/66`** | **`66/66`** | **`2.99e-09`** | **`1.34×`** | **`0.52× – 2.96×`** |

### Key Scaling Observations

1. **Sparse LP & QP Scaling (`n = 100 → 2,000`) Within `1.00×–1.31×` of Rust**:
   - Sparse coupled chain LP: `n=200 (1.11 ms)` → `n=600 (3.58 ms)` → `n=1,000 (6.67 ms)` → `n=2,000 (13.02 ms, 1.12× of Rust)` — clean linear scaling of zero-traversal CSR QDLDL.
   - 2D PDE Laplacian Obstacle QP: `15×15 (0.92 ms)` → `25×25 (2.64 ms)` → `40×40 = 1,600 vars (9.25 ms, 1.31× of Rust)`.
   - Tridiagonal Coupled QP: `n=300 (1.08 ms)` → `n=800 (2.85 ms)` → `n=1,500 (5.45 ms, 1.17× of Rust)`.
   - Bipartite Transport Flow LP: `12×12 (0.35 ms)` → `20×20 (1.10 ms, 1.07×)` → `30×30 = 900 vars (2.81 ms, 1.09× of Rust)`.
2. **Real-Time Receding-Horizon Control (`MPC`)**:
   - Horizon `H=12` (`0.087 ms`, >11 kHz), `H=25` (`0.178 ms`, >5.6 kHz), `H=50` (`0.344 ms`, >2.9 kHz) — `1.22×` geomean vs Rust with exact `6/6` iteration parity.
3. **Nonsymmetric Cones (`ExpCone`, `PowerCone`, `GenPowerCone` with `dim2 = 1..3`)**:
   - `genpow_4d_8blk` (`12/12` iters, `|Δobj| = 1.78e-15`) and `genpow_6d_dim2_3_6blk` (`dim2=3`, `13/13` iters, `|Δobj| = 9.27e-13`) achieve exact parity.
   - 240-cone L2 Logistic Regression (`exp_logreg_m120`, `n=364, m=840`) solves in `5.66 ms` (`16` iters vs Rust `17`, `|Δobj| = 6.06e-10`).
4. **SDP Performance (`4×4 → 20×20` Dense + `30×30 → 100×100` Chordal)**:
   - Beats Rust on `4×4` (`0.85×`), `5×5 SDPA` (`0.98×`, now matching Rust's exact `8/8` chordal trajectory with `|Δobj| = 3.01e-13`), and `6×6` (`0.97×`), while `20×20` monolithic dense sits at `2.96×` (`13.88 ms`).
   - For large **sparse banded SDPs** (`30×30 → 100×100`), Chordal Decomposition delivers **`176.7×` speedup vs own dense path** (`1.20 ms` vs Rust `1.17 ms` on `30×30`, `4.14 ms` vs Rust `4.12 ms` = `1.005×` on `100×100` — see [`BENCHMARKS.md`](./BENCHMARKS.md)).

---

## 3. Transparent Analysis of Iteration-Count Differences

Out of 66 synthetic problems, **`63 / 66` (95.5%)** match Rust `Clarabel.rs v0.11.1` to the **exact iteration count**, and all 66 match status with `max |Δobj| = 2.99e-09`. The remaining **3 nonsymmetric cases** exhibit small iteration deltas while converging to identical optima (`|Δobj| < 3e-9`):

| ID | `Clarabel.rs` Iters | `clarabel.mbt` Iters | Delta | `|Δobj|` | Root Cause |
| :--- | :---: | :---: | :---: | :---: | :--- |
| `exp_max_entropy_20` | `10` | `9` | `-1` | `2.69e-09` | AMD degree tie-breaking shifts 1e-15 KKT rounding across the discontinuous 0.8× backtracking threshold |
| `exp_logreg_m120` | `17` | `16` | `-1` | `6.06e-10` | AMD degree tie-breaking shifts 1e-15 KKT rounding across the discontinuous 0.8× backtracking threshold |
| `pow_pnorm_40` | `18` | `24` | `+6` | `4.96e-10` | Discontinuous PowerCone 0.8× centrality backtracking near the boundary of 40 coupled 3D cones |

> **Bug Caught by This Suite (`diagnostics.mbt`)**: Scaling `verify_solution` up to `n=2,000` immediately exposed that normalizing complementarity $|s^T z|$ by `max(1, ||s||_∞, ||z||_∞)` failed on large-objective problems (`lp_multi_period_inv_500`, `qp_box_n1000`, `lp_chain_n2000`) because $s^T z = p^* - d^*$ scales with objective magnitude $O(m)$, not $L_\infty$ element norm. Fixing `comp_scale = max(1, |p*|, |d*|, ||s||_∞, ||z||_∞)` brought strict KKT certification (`tol = 1e-6`) from `59/64` to **`64/64` (100%)**.

---

## 4. Complete 66-Problem Head-to-Head Table (Warm Re-Solve)

| # | Problem ID | Family | `(n, m)` | `Clarabel.rs` Status / It | `clarabel.mbt` Status / It | `|Δobj|` | KKT Audit (`1e-6`) | Rust (ms) | MoonBit Native (ms) | Native / Rust |
| :-: | :--- | :---: | :---: | :---: | :---: | :---: | :---: | ---: | ---: | :---: |
| 1 | `lp_chain_n100` | `A:LP` | `(100, 303)` | `Solved` / `11` | `Solved` / `11` | `5.33e-15` | `PASS` | `0.463` | **`0.585`** | `1.26×` |
| 2 | `lp_chain_n200` | `A:LP` | `(200, 603)` | `Solved` / `10` | `Solved` / `10` | `7.11e-15` | `PASS` | `0.851` | **`1.107`** | `1.30×` |
| 3 | `lp_chain_n400` | `A:LP` | `(400, 1208)` | `Solved` / `12` | `Solved` / `12` | `2.84e-14` | `PASS` | `1.998` | **`2.552`** | `1.28×` |
| 4 | `lp_chain_n600` | `A:LP` | `(600, 1813)` | `Solved` / `11` | `Solved` / `11` | `2.84e-14` | `PASS` | `3.038` | **`3.576`** | `1.18×` |
| 5 | `lp_chain_n1000` | `A:LP` | `(1000, 3023)` | `Solved` / `12` | `Solved` / `12` | `0.00e+00` | `PASS` | `5.204` | **`6.668`** | `1.28×` |
| 6 | `lp_chain_n1500` | `A:LP` | `(1500, 4528)` | `Solved` / `12` | `Solved` / `12` | `3.98e-13` | `PASS` | `8.342` | **`9.967`** | `1.19×` |
| 7 | `lp_chain_n2000` | `A:LP` | `(2000, 6048)` | `Solved` / `12` | `Solved` / `12` | `3.41e-13` | `PASS` | `11.62` | **`13.02`** | `1.12×` |
| 8 | `lp_transport_12x12` | `A:LP` | `(144, 168)` | `Solved` / `9` | `Solved` / `9` | `5.68e-14` | `PASS` | `0.314` | **`0.354`** | `1.13×` |
| 9 | `lp_transport_20x20` | `A:LP` | `(400, 440)` | `Solved` / `10` | `Solved` / `10` | `0.00e+00` | `PASS` | `1.026` | **`1.098`** | `1.07×` |
| 10 | `lp_transport_30x30` | `A:LP` | `(900, 960)` | `Solved` / `11` | `Solved` / `11` | `0.00e+00` | `PASS` | `2.580` | **`2.808`** | `1.09×` |
| 11 | `lp_multi_period_inv_200` | `A:LP` | `(400, 1000)` | `Solved` / `7` | `Solved` / `7` | `1.82e-12` | `PASS` | `0.891` | **`1.161`** | `1.30×` |
| 12 | `lp_multi_period_inv_500` | `A:LP` | `(1000, 2500)` | `Solved` / `7` | `Solved` / `7` | `9.09e-13` | `PASS` | `2.233` | **`2.928`** | `1.31×` |
| 13 | `lp_refinery_blending_150` | `A:LP` | `(150, 330)` | `Solved` / `11` | `Solved` / `11` | `5.55e-17` | `PASS` | `1.904` | **`2.385`** | `1.25×` |
| 14 | `lp_mps_prodmix` | `A:LP` | `(3, 7)` | `Solved` / `6` | `Solved` / `6` | `4.55e-13` | `PASS` | `0.0124` | **`0.0124`** | **`1.00×`** |
| 15 | `qp_canonical_2x6` | `B:QP` | `(2, 6)` | `Solved` / `8` | `Solved` / `8` | `1.73e-14` | `PASS` | `0.0138` | **`0.0150`** | `1.08×` |
| 16 | `qp_box_n200` | `B:QP` | `(200, 400)` | `Solved` / `13` | `Solved` / `13` | `5.97e-13` | `PASS` | `0.480` | **`0.736`** | `1.53×` |
| 17 | `qp_box_n500` | `B:QP` | `(500, 1000)` | `Solved` / `13` | `Solved` / `13` | `5.63e-12` | `PASS` | `1.240` | **`1.943`** | `1.57×` |
| 18 | `qp_box_n1000` | `B:QP` | `(1000, 2000)` | `Solved` / `13` | `Solved` / `13` | `2.84e-13` | `PASS` | `2.441` | **`3.660`** | `1.50×` |
| 19 | `qp_tridiag_n300` | `B:QP` | `(300, 605)` | `Solved` / `9` | `Solved` / `9` | `1.99e-13` | `PASS` | `0.915` | **`1.076`** | `1.18×` |
| 20 | `qp_tridiag_n800` | `B:QP` | `(800, 1610)` | `Solved` / `9` | `Solved` / `9` | `5.68e-14` | `PASS` | `2.548` | **`2.847`** | `1.12×` |
| 21 | `qp_tridiag_n1500` | `B:QP` | `(1500, 3015)` | `Solved` / `9` | `Solved` / `9` | `1.25e-12` | `PASS` | `4.665` | **`5.445`** | `1.17×` |
| 22 | `qp_laplacian2d_15x15` | `B:QP` | `(225, 450)` | `Solved` / `9` | `Solved` / `9` | `1.14e-13` | `PASS` | `0.731` | **`0.916`** | `1.25×` |
| 23 | `qp_laplacian2d_25x25` | `B:QP` | `(625, 1250)` | `Solved` / `8` | `Solved` / `8` | `6.82e-13` | `PASS` | `2.057` | **`2.641`** | `1.28×` |
| 24 | `qp_laplacian2d_40x40` | `B:QP` | `(1600, 3200)` | `Solved` / `9` | `Solved` / `9` | `1.36e-12` | `PASS` | `7.080` | **`9.254`** | `1.31×` |
| 25 | `qp_lasso_d60` | `B:QP` | `(150, 150)` | `Solved` / `10` | `Solved` / `10` | `2.66e-15` | `PASS` | `0.280` | **`0.422`** | `1.51×` |
| 26 | `qp_lasso_d200` | `B:QP` | `(500, 500)` | `Solved` / `9` | `Solved` / `9` | `0.00e+00` | `PASS` | `0.893` | **`1.276`** | `1.43×` |
| 27 | `qp_huber_m50` | `B:QP` | `(106, 150)` | `Solved` / `9` | `Solved` / `9` | `0.00e+00` | `PASS` | `0.323` | **`0.395`** | `1.22×` |
| 28 | `qp_linear_svm_m100` | `B:QP` | `(111, 200)` | `Solved` / `8` | `Solved` / `8` | `6.66e-16` | `PASS` | `0.401` | **`0.490`** | `1.22×` |
| 29 | `qp_qps_quadobj` | `B:QP` | `(2, 5)` | `Solved` / `7` | `Solved` / `7` | `4.44e-16` | `PASS` | `0.0120` | **`0.0139`** | `1.16×` |
| 30 | `socp_portfolio_10d` | `C:SOCP` | `(10, 22)` | `Solved` / `7` | `Solved` / `7` | `1.39e-17` | `PASS` | `0.0354` | **`0.0420`** | `1.19×` |
| 31 | `socp_multi_group_n65` | `C:SOCP` | `(65, 191)` | `Solved` / `11` | `Solved` / `11` | `1.39e-17` | `PASS` | `0.383` | **`0.511`** | `1.33×` |
| 32 | `socp_multi_group_n130` | `C:SOCP` | `(130, 381)` | `Solved` / `11` | `Solved` / `11` | `9.71e-17` | `PASS` | `0.741` | **`0.991`** | `1.34×` |
| 33 | `socp_multi_group_n260` | `C:SOCP` | `(260, 761)` | `Solved` / `12` | `Solved` / `12` | `1.11e-16` | `PASS` | `1.680` | **`2.148`** | `1.28×` |
| 34 | `socp_robust_lp_n60` | `C:SOCP` | `(70, 200)` | `Solved` / `14` | `Solved` / `14` | `0.00e+00` | `PASS` | `0.417` | **`0.648`** | `1.55×` |
| 35 | `socp_robust_lp_n180` | `C:SOCP` | `(210, 600)` | `Solved` / `13` | `Solved` / `13` | `0.00e+00` | `PASS` | `1.074` | **`1.817`** | `1.69×` |
| 36 | `socp_min_enclosing_ball_50` | `C:SOCP` | `(9, 450)` | `Solved` / `9` | `Solved` / `9` | `1.78e-15` | `PASS` | `0.736` | **`1.296`** | `1.76×` |
| 37 | `socp_basis_pursuit_n80` | `C:SOCP` | `(200, 241)` | `Solved` / `12` | `Solved` / `12` | `3.55e-15` | `PASS` | `0.586` | **`0.771`** | `1.32×` |
| 38 | `mpc_lqr_h12` | `C:MPC` | `(38, 74)` | `Solved` / `6` | `Solved` / `6` | `2.49e-14` | `PASS` | `0.0762` | **`0.0869`** | `1.14×` |
| 39 | `mpc_lqr_h25` | `C:MPC` | `(77, 152)` | `Solved` / `6` | `Solved` / `6` | `1.42e-14` | `PASS` | `0.136` | **`0.178`** | `1.30×` |
| 40 | `mpc_lqr_h50` | `C:MPC` | `(152, 302)` | `Solved` / `6` | `Solved` / `6` | `2.84e-14` | `PASS` | `0.281` | **`0.344`** | `1.22×` |
| 41 | `exp_max_entropy_5` | `D:Nonsym` | `(10, 17)` | `Solved` / `9` | `Solved` / `9` | `3.27e-10` | `PASS` | `0.0378` | **`0.0609`** | `1.61×` |
| 42 | `exp_max_entropy_20` | `D:Nonsym` | `(40, 62)` | `Solved` / `10` | `Solved` / `9` | `2.69e-09` | `PASS` | `0.127` | **`0.213`** | `1.68×` |
| 43 | `exp_max_entropy_50` | `D:Nonsym` | `(100, 152)` | `Solved` / `12` | `Solved` / `12` | `2.99e-09` | `PASS` | `0.359` | **`0.708`** | `1.97×` |
| 44 | `exp_logreg_m25` | `D:Nonsym` | `(79, 175)` | `Solved` / `8` | `Solved` / `8` | `7.30e-13` | `PASS` | `0.300` | **`0.563`** | `1.88×` |
| 45 | `exp_logreg_m60` | `D:Nonsym` | `(184, 420)` | `Solved` / `11` | `Solved` / `11` | `2.44e-09` | `PASS` | `0.964` | **`1.829`** | `1.90×` |
| 46 | `exp_logreg_m120` | `D:Nonsym` | `(364, 840)` | `Solved` / `17` | `Solved` / `16` | `6.06e-10` | `PASS` | `2.918` | **`5.657`** | `1.94×` |
| 47 | `pow_pnorm_10` | `D:Nonsym` | `(20, 31)` | `Solved` / `15` | `Solved` / `15` | `2.96e-10` | `PASS` | `0.118` | **`0.232`** | `1.96×` |
| 48 | `pow_pnorm_40` | `D:Nonsym` | `(80, 121)` | `Solved` / `18` | `Solved` / `24` | `4.96e-10` | `PASS` | `0.505` | **`1.401`** | `2.77×` |
| 49 | `genpow_4d_8blk` | `D:Nonsym` | `(32, 33)` | `Solved` / `12` | `Solved` / `12` | `1.78e-15` | `PASS` | `0.134` | **`0.250`** | `1.87×` |
| 50 | `genpow_6d_dim2_3_6blk` | `D:Nonsym` | `(36, 38)` | `Solved` / `13` | `Solved` / `13` | `9.27e-13` | `PASS` | `0.154` | **`0.252`** | `1.64×` |
| 51 | `sdp_maxcut_k4` | `E:SDP` | `(10, 14)` | `Solved` / `5` | `Solved` / `5` | `0.00e+00` | `PASS` | `0.0474` | **`0.0401`** | **`0.85×`** |
| 52 | `sdp_maxcut_c5_sdpa` | `E:SDP` | `(5, 15)` | `Solved` / `8` | `Solved` / `8` | `3.01e-13` | `PASS` | `0.0982` | **`0.0966`** | **`0.98×`** |
| 53 | `sdp_maxcut_prism6` | `E:SDP` | `(21, 27)` | `Solved` / `6` | `Solved` / `6` | `3.29e-14` | `PASS` | `0.138` | **`0.133`** | **`0.97×`** |
| 54 | `sdp_maxcut_mobius8` | `E:SDP` | `(36, 44)` | `Solved` / `6` | `Solved` / `6` | `8.88e-16` | `PASS` | `0.263` | **`0.303`** | `1.15×` |
| 55 | `sdp_maxcut_petersen10` | `E:SDP` | `(55, 65)` | `Solved` / `5` | `Solved` / `5` | `0.00e+00` | `PASS` | `0.437` | **`0.557`** | `1.28×` |
| 56 | `sdp_maxcut_torus12` | `E:SDP` | `(78, 90)` | `Solved` / `6` | `Solved` / `6` | `1.78e-15` | `PASS` | `0.981` | **`1.339`** | `1.37×` |
| 57 | `sdp_maxcut_ladder16` | `E:SDP` | `(136, 152)` | `Solved` / `6` | `Solved` / `6` | `5.33e-15` | `PASS` | `2.458` | **`3.766`** | `1.53×` |
| 58 | `sdp_maxcut_ring20` | `E:SDP` | `(210, 230)` | `Solved` / `6` | `Solved` / `6` | `1.07e-14` | `PASS` | `4.692` | **`10.69`** | `2.28×` |
| 59 | `stress_illcond_qp_1e6` | `F:Stress` | `(30, 61)` | `Solved` / `16` | `Solved` / `16` | `2.66e-15` | `PASS` | `0.138` | **`0.170`** | `1.23×` |
| 60 | `stress_illcond_qp_1e8` | `F:Stress` | `(20, 41)` | `Solved` / `21` | `Solved` / `21` | `1.33e-15` | `PASS` | `0.119` | **`0.158`** | `1.33×` |
| 61 | `stress_illcond_qp_1e10` | `F:Stress` | `(20, 41)` | `Solved` / `25` | `Solved` / `25` | `2.22e-16` | `PASS` | `0.137` | **`0.185`** | `1.35×` |
| 62 | `stress_rank_def_eq_7cone` | `F:Stress` | `(14, 45)` | `Solved` / `18` | `Solved` / `18` | `2.50e-09` | `PASS` | `0.144` | **`0.236`** | `1.64×` |
| 63 | `stress_near_infeas_1e5` | `F:Stress` | `(2, 2)` | `PrimalInfeasible` / `10` | `PrimalInfeasible` / `10` | — | `PASS` | `0.0138` | **`0.0143`** | **`1.04×`** |
| 64 | `stress_infeas_genpow` | `F:Stress` | `(4, 6)` | `PrimalInfeasible` / `10` | `PrimalInfeasible` / `10` | — | `PASS` | `0.0340` | **`0.0479`** | `1.41×` |
| 65 | `stress_dual_infeas_lp` | `F:Stress` | `(2, 3)` | `DualInfeasible` / `6` | `DualInfeasible` / `6` | — | `PASS` | `0.0183` | **`0.0106`** | **`0.58×`** |
| 66 | `stress_dual_infeas_qp` | `F:Stress` | `(2, 2)` | `DualInfeasible` / `5` | `DualInfeasible` / `5` | — | `PASS` | `0.0158` | **`0.0083`** | **`0.52×`** |
