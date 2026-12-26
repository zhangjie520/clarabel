# Arbitrary-Dimensional `GenPowerCone` Algorithm (`clarabel.mbt v0.10.0`)

This note summarizes the mathematical formulation, algorithmic contribution, and empirical validation of our generalized power cone engine in [`cones.mbt`](./cones.mbt) and [`kkt.mbt`](./kkt.mbt) relative to upstream [`Clarabel.rs v0.11.1`](https://github.com/oxfordcontrol/Clarabel.rs).

---

## 1. Problem Definition & Scope of Contribution

For exponent vector $\alpha \in \mathbb{R}_{>0}^{d_1}$ with $\sum_{i=1}^{d_1} \alpha_i = 1$ and $d_2 \ge 1$, the generalized power cone of dimension $d = d_1 + d_2$ and its dual cone are:
$$
\mathcal{K}_\alpha = \left\{ (u, w) \in \mathbb{R}_{\ge 0}^{d_1} \times \mathbb{R}^{d_2} : \prod_{i=1}^{d_1} u_i^{\alpha_i} \ge \|w\|_2 \right\}, \quad
\mathcal{K}_\alpha^* = \left\{ (z_1, z_2) \in \mathbb{R}_{\ge 0}^{d_1} \times \mathbb{R}^{d_2} : \prod_{i=1}^{d_1} \left(\frac{z_{1,i}}{\alpha_i}\right)^{\alpha_i} \ge \|z_2\|_2 \right\}.
$$
With standard $(d_1 + 1)$-logarithmically homogeneous self-concordant dual barrier (Chares 2009; Roy & Xiao 2022):
$$
f^*(z_1, z_2) = -\ln\!\left( \prod_{i=1}^{d_1} \left(\frac{z_{1,i}}{\alpha_i}\right)^{2\alpha_i} - \|z_2\|_2^2 \right) - \sum_{i=1}^{d_1} (1 - \alpha_i)\ln z_{1,i}.
$$

### Clear Attribution vs Original Engineering & Algorithmic Contribution
- **Prior theoretical foundations**: Nonsymmetric Rank-(3,3) primal-dual scaling matrices $H_{\text{PD}}$ were introduced by Dahl & Andersen (2022, *Math. Program. Comput.*) for 3D exponential and power cones; Mehrotra predictor-corrector 3rd-order adjustments follow the standard nonsymmetric IPM framework.
- **Upstream `Clarabel.rs v0.11.1` baseline**: For arbitrary-dimensional `GenPowerConeT(alpha, dim2)`, upstream `Clarabel.rs v0.11.1` uses a **dual-only barrier Hessian scaling** (`H_dual`), omits primal-dual scaling (`H_PD`), omits 3rd-order Mehrotra corrections, and evaluates $\prod (z_{1,i}/\alpha_i)^{2\alpha_i} - \|z_2\|_2^2$ directly in raw scale (which can overflow/underflow into $\zeta \le 0$ panics when $\alpha$ is skewed or $\|z\|$ is extreme).
- **Our contribution in `clarabel.mbt`**: We derive, implement, and verify three synergistic components for **arbitrary $(d_1, d_2)$** inside a sparse $O(d)$-nonzero KKT embedding:
  1. **$M_z$-Normalized Log-Domain Barrier Evaluation**;
  2. **Sparse Rank-(3,3) Dahl-Andersen Primal-Dual Scaling** for arbitrary $(d_1, d_2)$;
  3. **Exact $O(d)$ Rank-2 Woodbury 3rd-Order Tensor Contraction** verified to `< 1e-10` against 4th-order central finite differences.

---

## 2. Three Algorithmic Components

### 2.1 $M_z$-Normalized Barrier Evaluation (`genpow_normalized_barrier`)
Let $M_z = \max\left(\max_i (z_{1,i}/\alpha_i),\; \|z_2\|_2\right) > 0$, $\tilde{z}_{1,i} = z_{1,i} / (\alpha_i M_z) \in (0, 1]$, and $\tilde{z}_2 = z_2 / M_z$. Define:
$$
\psi_z = \exp\!\left(\sum_{i=1}^{d_1} \alpha_i \ln \tilde{z}_{1,i}\right) \in (0, 1], \qquad \varphi = \psi_z^2 - \|\tilde{z}_2\|_2^2 > 0.
$$
Because $\varphi$ is scale-invariant up to an additive constant $-2 \ln M_z$ in $f^*$, the gradient $g^*(z) = \nabla f^*(z)$ and Hessian $H^*(z) = \nabla^2 f^*(z)$ depend only on ratios $\tilde{z}_{1,i}$, $\psi_z$, and $\varphi$ — preventing `f64` overflow/underflow and domain panics across all tested scales (`1e-3..1e3`) and skewed exponents (`α_min` down to `1e-4`).

### 2.2 Arbitrary-$(d_1, d_2)$ Sparse Rank-(3,3) Dahl-Andersen Primal-Dual Scaling (`genpow_primal_dual_scaling`)
Following Dahl & Andersen (2022), we form a symmetric positive-definite scaling operator $H_{\text{PD}}$ satisfying both primal-dual secant conditions simultaneously:
$$
H_{\text{PD}} z = s, \qquad H_{\text{PD}} g(s) = g^*(z) \quad (\text{equivalently } H_{\text{PD}}^{-1} s = z,\; H_{\text{PD}}^{-1} g^*(z) = g(s)),
$$
written in exact low-rank factored form for any dimension $d = d_1 + d_2$:
$$
H_{\text{PD}} = \mu \left( D + P \Sigma P^T \right), \qquad D = \operatorname{diag}(d_1,\dots,d_d) \succ 0, \quad P \in \mathbb{R}^{d \times 3}, \quad \Sigma = \operatorname{diag}(+1, +1, -1).
$$
Rather than materializing a dense $d \times d$ matrix ($O(d^2)$ entries), `kkt.mbt` embeds $(D, P, \Sigma)$ directly into the Vanderbei-quasi-definite KKT matrix using 3 auxiliary variables, adding only **$O(d)$ nonzeros** so sparse QDLDL stays linear in $d_1 + d_2$.

### 2.3 Exact $O(d)$ 3rd-Order Mehrotra Contraction via Rank-2 Woodbury (`genpow_third_order_correction`)
In the Mehrotra corrector step, the 3rd-order barrier adjustment requires:
$$
\eta = -\frac{1}{2} \left(H^*(z)\right)^{-1} D^3 f^*(z)[\delta z, \delta z],
$$
where $D^3 f^*(z)$ is a $d \times d \times d$ symmetric tensor. Exploiting the exact Rank-2 structure of the dual barrier Hessian $H^*(z) = \Lambda + u_1 u_1^T - u_2 u_2^T$ (diagonal $\Lambda$ plus two $d$-vectors), we:
1. Evaluate the directional contraction $v = D^3 f^*(z)[\delta z, \delta z]$ analytically in **$O(d)$** scalar operations using only inner products $\sum \alpha_i (\delta z_{1,i}/z_{1,i})$, $\sum \alpha_i (\delta z_{1,i}/z_{1,i})^2$, and $\langle \tilde{z}_2, \delta z_2 \rangle$;
2. Solve $H^*(z)\,\eta = -\tfrac{1}{2} v$ in **$O(d)$** time via a $2\times 2$ Woodbury inversion instead of $O(d^3)$ dense factorization.

**Independent Numerical Proof (`clarabel_wbtest.mbt`)**: The analytic 3rd-order directional contraction is verified against 4th-order central finite differences of $\nabla^2 f^*(z)$ on arbitrary high-dimensional $(d_1, d_2)$ test points to **`< 1e-10` relative error**.

---

## 3. Empirical Validation Summary (Frozen Solver Core `6b54c32`)

All benchmarks run single-threaded (`OPENBLAS_NUM_THREADS=1`, `RAYON_NUM_THREADS=1`) and are audited by our zero-MoonBit-dependency external verifier (`scripts/external_kkt_verifier.py`, `0/158` false `PASS`).

### 3.1 Same-Solver 5-Way Causal Ablation (500 Hard `GenPowerCone` Cases)

| Variant | `M_z` Norm | Rank-(3,3) PD | $O(d)$ 3rd-Order | `PASS` / 500 | `FAIL` (Non-Panic) | `PANIC` | Wall Time (ms) | Δ Time vs `A` / `B` / `C` |
| :--- | :-: | :-: | :-: | :---: | :-: | :-: | ---: | :---: |
| **`A` Original Dual-Only** | OFF | OFF | OFF | `425 / 500` (`85.0%`) | `75` | `0` | `1,001.2` | baseline |
| **`B` Norm-Only** | ON | OFF | OFF | `431 / 500` (`86.2%`) | `69` | `0` | `863.6` | `-13.7%` vs `A` |
| **`C` Norm + PD** | ON | ON | OFF | `431 / 500` (`86.2%`) | `69` | `0` | `832.1` | `-16.9%` vs `A` |
| **`D` Norm + 3rd (No PD)** | ON | OFF | ON | `173 / 500` (`34.6%`) | `327` | `0` | `1,355.0` | `+35.3%` *(destabilizes without PD!)* |
| **`E` Full (`v0.9.0`–`v0.10.0`)** | **ON** | **ON** | **ON** | **`491 / 500` (`98.2%`)** | **`9`** | **`0`** | **`584.7`** | **`-41.6%` vs `A` · `-32.3%` vs `B` · `-29.7%` vs `C`** |
| *Rust `Clarabel.rs v0.11.1` Def* | — | — | — | `425 / 500` (`85.0%`) | `56` | `19` | `1,033.2` | — |
| *Rust Best Single Fixed (1×)* | — | — | — | `447 / 500` (`89.4%`) | `52` | `1` | `864.5` | — |

> **Key Causal Finding (`+318/500 = +63.6 pp` Synergy)**: Adding 3rd-order correction on dual-only scaling (`B -> D`) *degrades* pass rate by `-258/500`, because dual-only curvature does not align the primal-dual central path. Combining Dahl-Andersen Primal-Dual scaling with exact 3rd-order correction (`C -> E`) yields a `+60/500` surge (`+318/500` net interaction over `D`) while cutting wall time by `-41.6%` vs `A` (`-32.3%` vs `B`, `-29.7%` vs `C`).

### 3.2 Timestamped Pre-Registered Blind 100 (`0b8d623` → `seed = 20270601`, `d2 ∩ dev = ∅`)

Pushed to GitHub *before* running a single instance (`PREREGISTRATION_BLIND_100.md`), reproduced automatically on `ubuntu-latest` CI (`.github/workflows/prereg_rust_comparison.yml`):
- **90 Bounded Optimal Instances (`BOTH_PASS = KKT ∧ DIMACS≤1e-6`, `0` panics on both Rust & MoonBit)**:
  - **`E_full` (1× Default)**: **`88 / 90` (`97.8%`)**, `124.3 ms`
  - **`B_norm_only` (same solver)**: `51 / 90` (`56.7%`), `243.3 ms` — exact two-sided McNemar **$p = 1.46 \times 10^{-11}$** (`+37` vs `0`)
  - **Rust `Clarabel.rs v0.11.1` Default (1×)**: `52 / 90` (`57.8%`), `219.1 ms` — **$p = 2.91 \times 10^{-11}$** (`+36` vs `0`)
  - **Rust `BestFixed` (1×)**: `59 / 90` (`65.6%`), `203.9 ms` — **$p = 2.98 \times 10^{-8}$** (`+30` vs `1`)
  - **Rust `Oracle-4` (4 configs, `826.3 ms` total)**: `67 / 90` (`74.4%`) — **$p = 5.72 \times 10^{-6}$** (`+22` vs `1`)
- **4 Real-Data Applications (`FUZZ_VERIFICATION.md §5`)**: `4/4` solved & certified (50-sector BEA Cobb-Douglas production, multi-product Geometric Programming, high-dimensional $p$-norm regression, and weighted utility allocation).

### 3.3 Honest Failure Modes & Live Interactive Replay
- Extreme exponent skew ($\alpha_{\min} \approx 1.8 \times 10^{-4}$ with high $d_2$, e.g. `b2_skew_d2_22_01`) or tightly coupled multi-cone problems (`b3_multi_4c_05`, `9/500` dev non-`PASS` cases) can still hit `InsufficientProgress` or `AlmostSolved`; every non-`PASS` case is published with raw residuals in [`PREREGISTRATION_BLIND_100.md`](./PREREGISTRATION_BLIND_100.md) and [`FUZZ_VERIFICATION.md`](./FUZZ_VERIFICATION.md).
- Replay live in the browser with real-time `M_z Norm / PD / 3rd-Order` ablation toggles at [**Tab 1: GenPowerCone Reversal Lab**](https://zhangjie520.github.io/clarabel/demo/).
