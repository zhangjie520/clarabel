# Matrix-Free FKN Dual-Schur SDP Engine & Dense Spectral Kernels (`clarabel.mbt v0.13.0`)

This technical note documents the **second original algorithmic contribution** in `clarabel.mbt v0.13.0` beyond upstream [`Clarabel.rs v0.11.1`](https://github.com/oxfordcontrol/Clarabel.rs): an **implicit matrix-free Symmetric-Kronecker Dual-Schur KKT solver** ([`schur_kkt.mbt`](../../schur_kkt.mbt), supporting both pure PSD and mixed `PSD + Zero/Nonneg/SOC` cones) paired with **Householder/QL, certified Lanczos+Cholesky, and Golub-Kahan SVD dense kernels** ([`dense.mbt`](../../dense.mbt)) that eliminates $O(d^4)$ Kronecker memory blow-up and achieves `15.5×` Mac / `17.3×` Linux (`theta1`), `50.8×` Mac / `49.8×` Linux (`theta2`), and `2.69×` Mac / `2.86×` Linux (`arch0`) single-threaded native speedups alongside `40×–39,000×` tighter DIMACS residuals over upstream Rust on dense/high-treewidth SDPLIB 1.2 benchmarks.

---

## 1. Why Explicit-Kronecker Direct KKT Breaks on Large/Dense SDPs

In Clarabel's standard symmetric-cone KKT formulation for `PSDTriangleConeT(d)`, the Nesterov-Todd (NT) scaling operator $H = W \otimes_s W$ has dimension $m_{\text{psd}} = d(d+1)/2$. Materializing the dense $m_{\text{psd}} \times m_{\text{psd}}$ `f64` block $H$ explicitly (`8 * m^2` bytes) costs:
- **Memory**: $O(m_{\text{psd}}^2) = O(d^4)$ bytes — **`15.19 GiB` (`16.31 GB`)** for `theta6` ($d=300$, $m=45{,}150$), **`116.88 GiB` (`125.50 GB`)** for `mcp500-1` / `gpp500-1` ($d=500$, $m=125{,}250$), and **`1.82 TiB` (`2.00 TB`)** for `maxG51` ($d=1{,}000$, $m=500{,}500$). Moreover, dense flat index $m_{\text{psd}}^2$ mathematically overflows signed 32-bit `Int` ($2^{31}-1$) at **$d \ge 304$** (guarded conservatively in `v0.8–v0.11` at $d > 256$).
- **Factorization Flops**: $O(m_{\text{psd}}^3) = O(d^6)$ per IPM iteration whenever a PSD block is dense or has high chordal treewidth (e.g., `theta1`, `theta2`, `theta6`, `control2/3/4`, `arch0`, `arch2`, `gpp124-1`, `gpp500-1`).

---

## 2. Implicit Matrix-Free Dual-Schur KKT Engine (`schur_kkt.mbt`)

For pure PSD and mixed PSD + Nonnegative problems where Dual-Schur outperforms Chordal DirectLDL, `clarabel.mbt` automatically routes the KKT solve to `SchurPSDKKTSolver` while preserving Chordal DirectLDL on genuinely low-treewidth sparse SDPs (e.g. `mcp250-1`, `maxG11`, banded chains).

### 2.1 Analytical Elimination Using Only $O(d^2)$ Scaling Matrices + $O(n^2)$ Schur Matrix
Instead of forming the $m \times m$ Kronecker matrix $H = W \otimes_s W$, we keep only the $d \times d$ symmetric inverse scaling matrix $V = W^{-1} = R^{-T} R^{-1}$ (computed via stride-1 `DenseMat::syrk_t_sym`) and eliminate $\Delta z$ analytically into the $n \times n$ dense Schur complement $S$:
$$
\underbrace{\left(P + A^T H^{-1} A\right)}_{S \in \mathbb{R}^{n \times n}} \Delta x = r_x + A^T H^{-1} r_z,
\qquad
\Delta z = H^{-1}\left(A \Delta x - r_z\right).
$$
This eliminates explicit $O(d^4)$ Kronecker Hessian storage in favor of **$O(n^2 + d^2)$** storage (`< 160 MiB` for `theta6`, `< 10 MiB` for `mcp500-1`, enforced by an exact `Int64` `1.5 GiB` pre-allocation budget).

### 2.2 4-Tier Adaptive Fujisawa-Kojima-Nakata (FKN) Schur Assembly
For each PSD block, every column $F_j = \operatorname{smat}(A_j)$ is partitioned once at setup into 4 disjoint sparsity tiers:

| FKN Tier | Column Structure | Schur Entry Formula $S_{ij} = \operatorname{tr}(F_i V F_j V)$ | Cost per Entry / Column | Real SDPLIB Examples |
| :--- | :--- | :--- | :--- | :--- |
| **Tier 1a** | Single diagonal $(p, p)$ | $v_i v_j \, V_{p_i, p_j}^2$ | **$O(1)$** per pair | `mcp100`, `mcp500-1`, `maxG51`, `theta*` diag |
| **Tier 1b** | Single off-diagonal $(p, q)$ | $2 v_i v_j (V_{p_i p_j} V_{q_i q_j} + V_{p_i q_j} V_{q_i p_j})$ | **$O(1)$** per pair | `theta1`, `theta2`, `theta6` edges |
| **Tier 2** | Low active-row sparse ($\le d/3$ rows) | Active-row sparse $T = F_j V$, $M_j = V T$ (stride-1) | $O(r_j d^2)$ | `arch0`, `arch2`, `truss*` |
| **Tier 3** | Dense matrix column | 4-column cache-tiled GEMM $M_j = V (F_j V)$ | $O(d^3)$ | `control2/3/4`, `qap5`, `gpp124-1`, `gpp500-1` |

### 2.3 Three Numerical Stabilizations Achieving Strict $10^{-8}$ DIMACS Precision
Naive Dual-Schur solvers stall around $\mu \approx 10^{-8}$ due to normal-equation squaring. `schur_kkt.mbt` + `kkt.mbt` combine three key numerical mechanisms:

1. **Factored $R^{-T}(R^{-1} X R^{-T})R^{-1}$ Congruence at High $\kappa(W)$**:
   When $\mu \to 10^{-12}$, $\kappa(W^{-1}) = \kappa(R^{-1})^2$ reaches $10^{12}$, so computing $W^{-1} X W^{-1}$ directly suffers catastrophic cancellation (losing 12+ digits on `arch0` and `arch2`). Whenever $\kappa(W) > 10^4$, `apply_h_inv` switches automatically to the factored congruence $R^{-T} (R^{-1} X R^{-T}) R^{-1}$, which maps $X$ through the $\sqrt{\kappa}$ factor $R^{-1}$ into the well-conditioned $\Lambda$-space ($\kappa(\Lambda) \approx 4$ on `arch0` at iter 26!) before pulling back by $R^{-T}$. On `arch0`, this single switch takes the solver cleanly through $\mu = 8.76 \times 10^{-14}$ to **`DIMACS = 2.53e-9`** (`STRICT 1e-8 PASS`).
2. **Exact Schur-Complement Iterative Refinement + Diagonal Jacobi PCG**:
   Because $\Delta z = H^{-1}(A \Delta x - r_z)$ satisfies $A \Delta x - H \Delta z = r_z$ analytically, evaluating the full augmented residual $e_z = r_z - A \Delta x + H \Delta z$ introduces artificial $O(\varepsilon \kappa(H))$ roundoff noise from $H \cdot H^{-1}$. Instead, `SchurPSDKKTSolver::solve` refines **exclusively on the dual-row residual** $e_x = r_x - P \Delta x - A^T \Delta z$ via $S\,\delta x = e_x$ (equilibrated L1-tiled Cholesky preconditioner + zero-memory PCG on unregularized $S_{\text{eq}}$) and $\delta z = H^{-1}(A\,\delta x)$ — requiring **3× fewer GEMMs per refinement step** with zero $H \cdot H^{-1}$ noise.
3. **Direct Primal Step Recovery (`kkt.mbt`)**:
   In `DefaultKKTSystem::solve_step`, `SchurPSD` recovers $\Delta s = \Delta\tau\, b - r_z - A\,\Delta x$ directly from the linear primal equation instead of $-H\,\Delta z - \text{offset}$, eliminating $H \cdot H^{-1}$ primal drift (turning `control2/3/4` from `10^-4..10^-3` DIMACS into `10^-8..10^-7` `BOTH_1E6 PASS` — up to **`24,600×` tighter than Rust**!) and saving 2 $d \times d$ GEMMs per step.

---

## 3. Dense Spectral & Factorization Kernels (`dense.mbt`)

To complement Dual-Schur without external BLAS/LAPACK FFI, `dense.mbt` replaces $O(d^3)$ high-constant Cyclic/One-Sided Jacobi loops with classic LAPACK-grade pure-MoonBit algorithms:
- **`DenseEig::eigvals`**: Householder tridiagonalization (`tred1`, stride-1 SYMV + rank-2 update) + implicit Wilkinson-shifted QL (`tql1`), cutting eigenvalue time by `5×–10×` vs Cyclic Jacobi.
- **`DenseEig::min_eigval_step_length`**: For large PSD blocks ($d \ge 200$), runs a quick Cholesky feasibility check $I + \alpha_{\max} A \succ 0$ followed by 32-step reorthogonalized Lanczos + exact Cholesky upper-bound certification ($I + 0.999\hat{\alpha} A \succ 0$), falling back automatically to Householder+QL if uncertified.
- **`DenseSVD::factor`**: Golub-Kahan Householder bidiagonalization + implicit QR SVD with LAPACK-style relative deflation $\varepsilon(|w_\ell| + |w_{\ell-1}|)$, preserving tiny singular values cleanly at $\kappa = 10^{10}$ (`wb_dense_svd_golub_kahan_ill_conditioned`).
- **`DenseCholesky::factor_regularized`**: Panel-blocked (`nb = 64`), L1-row-tiled (`tile = 64`), 4×4 unrolled right-looking Cholesky with sparse zero-panel skipping (`~7.8 GFLOP/s` single-threaded pure MoonBit on `4,375 × 4,375` `theta6`).

---

## 4. Measured Real-World Third-Party Impact (`v0.11.1` → `v0.13.0`, Single-Threaded)

| Real SDPLIB 1.2 File | Matrix Dim `(n, m, max PSD)` | `v0.11.1` (`clarabel.mbt`) | **`v0.13.0` (`clarabel.mbt` Default)** | Upstream Rust `Clarabel.rs v0.11.1` | Highlight vs Rust |
| :--- | :---: | :---: | :---: | :---: | :--- |
| **`theta2`** *(Unseen 18)* | `(498, 5050, 100×100)` | *(untested)* | **`290.3 ms` (Linux `376.7 ms`) · `CERT_1E8` (`4.56e-10`)** | `14.74 s` (Linux `18.75 s`; `chordal=false` `14.80 s` / `18.84 s`) · `STRICT_1E6` (`9.04e-8`) | **`50.8×` Mac / `49.8×` Linux faster (`51.0×`/`50.0×` vs `chordal=false`), `198×` tighter** |
| **`theta1`** *(Hard 12)* | `(104, 1275, 50×50)` | `2.96 s` (`1.7e-8`) | **`33.2 ms` (Linux `44.7 ms`) · `STRICT_1E6` (`1.60e-8`)** | `516.1 ms` (Linux `774.4 ms`) · `STRICT_1E6` (`1.70e-8`) | **`15.5×` Mac / `17.3×` Linux faster** |
| **`arch0`** *(Hard 12)* | `(174, 13215, 161×161)` | `>30 s TIMEOUT` | **`1.87 s` (Linux `2.57 s`) · `CERT_1E8` (`2.55e-9`)** | `5.03 s` (Linux `7.35 s`, `faer`) · `STRICT_1E6` (`1.02e-7`) | **`2.69×` Mac / `2.86×` Linux faster, `40×` tighter** |
| **`control4`** *(Unseen 18)* | `(231, 1030, 40×40)` | *(untested)* | **`419.4 ms` (Linux `572.8 ms`) · `STRICT_1E6` (`1.08e-7`)** | `672.5 ms` (Linux `986.1 ms`) · `KKT_1E6` only (`4.21e-3`) | **`1.60×`/`1.72×` faster, `39,000×` tighter DIMACS** |
| **`control3`** *(Core 48)* | `(136, 585, 30×30)` | `708.7 ms` (`3.85×`) | **`124.3 ms` · `STRICT_1E6` (`1.25e-7`)** | `181.7 ms` · `KKT_1E6` only (`3.31e-4`) | **`1.46×` faster, `2,600×` tighter DIMACS** |
| **`control2`** *(Core 48)* | `(66, 265, 20×20)` | `75.1 ms` (`2.28×`) | **`18.5 ms` · `STRICT_1E6` (`4.89e-8`)** | `38.1 ms` · `KKT_1E6` only (`4.69e-6`) | **`2.06×` faster, `96×` tighter** |
| **`truss2 / 6 / 7`** *(Core 48)* | up to `(172, 901)` | `3/3 REDUCED` | **`3/3 STRICT_1E6` (`2.1e-8..9.7e-8`)** | `truss6/7 REDUCED` (`Best-of-Cfg`) | **`+2` SDPLIB passes over Rust Best** |
| **`mcp500-1`** *(Unseen 18)* | `(500, 125250, 500×500)` | `SIZE_GUARD` | **`3.10 s` (Linux `4.10 s`) · `CERT_1E8` (`2.94e-9`)** | `1.01 s` (Linux `1.55 s`) · `STRICT_1E6` (`1.18e-8`) | **`0` FFI, `4×` tighter, `0` SIZE_GUARD** |
| **`theta6`** *(Hard 12, 60 s)* | `(4375, 45150, 300×300)` | `SIZE_GUARD` | **`43.0 s` · `CERT_1E8` (`2.92e-9`)** | `>62 s OS TIMEOUT` (`15.19 GiB` Kron., Linux OOM) | **Solves where Rust times out / OOMs** |
| **Core SDPLIB 1.2 (16)** | 16 classic SDPs | `10/16 KKT · 5/16 BOTH` (`2.46×` Cold) | **`14/16 KKT_1E6 · 10/16 STRICT_1E6` (`0.82×` Cold Mac / `0.93×` Linux)** | `9/16 Def` · `12/16 Best` (`7/16 BOTH_1E6`) | **Faster geomean + `+2` KKT & `+3` BOTH over Rust Best** |
