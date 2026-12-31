# Arbitrary-Dimensional `GenPowerCone` Algorithm & 50-Digit Mathematical Audit (`clarabel.mbt v0.13.0`)

This technical note provides the **complete closed-form derivation**, **exact attribution boundaries**, **50-digit independent dense mathematical audit**, and **empirical validation** of our arbitrary-dimensional generalized power cone engine in [`cones.mbt`](../../cones.mbt) and [`kkt.mbt`](../../kkt.mbt) relative to upstream [`Clarabel.rs v0.11.1`](https://github.com/oxfordcontrol/Clarabel.rs).

---

## 1. Cone Definition & Exact Attribution Boundaries

For $\alpha \in \mathbb{R}_{>0}^{d_1}$ with $\sum_{i=1}^{d_1} \alpha_i = 1$ and $d_2 \ge 1$ ($d = d_1 + d_2$, barrier parameter $\nu = d_1 + 1$), the generalized power cone and its dual cone are:
$$
\mathcal{K}_\alpha = \left\{ (u, w) \in \mathbb{R}_{\ge 0}^{d_1} \times \mathbb{R}^{d_2} : \prod_{i=1}^{d_1} u_i^{\alpha_i} \ge \|w\|_2 \right\}, \quad
\mathcal{K}_\alpha^* = \left\{ (z_1, z_2) \in \mathbb{R}_{\ge 0}^{d_1} \times \mathbb{R}^{d_2} : \prod_{i=1}^{d_1} \left(\frac{z_{1,i}}{\alpha_i}\right)^{\alpha_i} \ge \|z_2\|_2 \right\}.
$$
Its $\nu$-logarithmically homogeneous self-concordant dual barrier is:
$$
f^*(z_1, z_2) = -\ln\!\left( \prod_{i=1}^{d_1} \left(\frac{z_{1,i}}{\alpha_i}\right)^{2\alpha_i} - \|z_2\|_2^2 \right) - \sum_{i=1}^{d_1} (1 - \alpha_i)\ln z_{1,i}.
$$

### Exact Attribution: Prior Theory vs Upstream vs Our Contribution

| Component | Attribution |
| :--- | :--- |
| Barrier $f^*(z)$ & Rank-2 dual Hessian structure | `[Prior Theory]` Chares (2009); Roy & Xiao (2022) |
| Nonsymmetric primal-dual scaling framework $H_{\text{PD}}$ for 3D cones | `[Prior Theory]` Dahl & Andersen (2022, *Math. Program. Comput.*); Mehrotra (1992) |
| Dual-only `GenPowerCone` Hessian (`allows_primal_dual_scaling() = false`, no 3rd-order, raw unnormalized $\phi$) | `[Clarabel.rs v0.11.1]` (`genpowcone.rs:206, 339, 370`) |
| **$M_z$-normalized log-domain barrier, gradient & Hessian** (with explicit homogeneity scale restoration) | **`[Our Numerical Stabilization]`** (`cones.mbt:1161–1560`) |
| **Arbitrary-$(d_1, d_2)$ Sparse Rank-(3,3) Dahl-Andersen $H_{\text{PD}}$** via 2-pass MGS + $6\times 6$ cyclic Jacobi & Vanderbei-quasi-definite KKT embedding | **`[Our Arbitrary-(d1,d2) Extension]`** (`cones.mbt:1600–1920`, `kkt.mbt`) |
| **Exact $O(d)$ Rank-2 Woodbury solve + analytic 3rd-order barrier tensor contraction $D^3 f^*(z)[u, v]$** | **`[Our Arbitrary-(d1,d2) Extension]`** (`cones.mbt:1929–2065`) |

---

## 2. Complete Closed-Form Derivation (Self-Contained)

### 2.1 $M_z$-Normalized Log-Domain Barrier & Homogeneity Restoration (`genpow_normalized_barrier`)
Define the log-geometric scale $M_z = \exp\!\left(\sum_{i=1}^{d_1} \alpha_i \ln(z_{1,i}/\alpha_i)\right) > 0$ and normalized coordinates $\hat{z} = (\hat{z}_1, \hat{w}) = z / M_z$. By construction, $\hat{\phi} \equiv \prod_{i=1}^{d_1} (\hat{z}_{1,i}/\alpha_i)^{2\alpha_i} = 1$ identically, so $\hat{\zeta} = 1 - \|\hat{w}\|_2^2 \in (0, 1]$ avoids `powf` overflow/underflow panics across extreme scales.

Because $f^*$ is $\nu$-logarithmically homogeneous ($f^*(M_z \hat{z}) = f^*(\hat{z}) - \nu \ln M_z$), the **exact unnormalized gradient and Hessian require explicit $M_z^{-1}$ and $M_z^{-2}$ scaling restoration**:
$$
\nabla f^*(z) = M_z^{-1} \nabla f^*(\hat{z}), \qquad \nabla^2 f^*(z) = M_z^{-2} \nabla^2 f^*(\hat{z}).
$$
Setting $\hat{\tau}_i = 2\alpha_i / \hat{z}_{1,i}$ for $i=1,\dots,d_1$:
$$
[\nabla f^*(\hat{z})]_i = -\frac{\hat{\tau}_i}{\hat{\zeta}} - \frac{1-\alpha_i}{\hat{z}_{1,i}}\;(i\le d_1), \qquad
[\nabla f^*(\hat{z})]_{d_1+j} = \frac{2\hat{w}_j}{\hat{\zeta}}\;(j \le d_2).
$$
The normalized dual Hessian admits an **exact diagonal-plus-Rank-2 decomposition**:
$$
H^*(\hat{z}) = \hat{D} + U M U^T, \qquad
\hat{D} = \operatorname{diag}\!\left(\hat{d}_{1,1},\dots,\hat{d}_{1,d_1},\; \hat{d}_2 I_{d_2}\right),
$$
where $\hat{d}_{1,i} = \bigl(\hat{\tau}_i/\hat{\zeta} + (1-\alpha_i)/\hat{z}_{1,i}\bigr)/\hat{z}_{1,i} > 0$, $\hat{d}_2 = 2/\hat{\zeta} > 0$, and
$$
U = \begin{bmatrix} \hat{\tau} & 0 \\ 0 & \hat{w} \end{bmatrix} \in \mathbb{R}^{d \times 2}, \qquad
M = \frac{1}{\hat{\zeta}^2} \begin{bmatrix} \|\hat{w}\|_2^2 & -2 \\ -2 & 4 \end{bmatrix}.
$$
Restoring scale yields $H^*(z) = M_z^{-2} H^*(\hat{z}) = D + (M_z^{-1} U) M (M_z^{-1} U)^T$.

### 2.2 Scale-Normalized Primal Gradient $g(s) = \nabla f(s)$ (`gradient_primal_arr`)
For primal $s = (s_1, s_2) \in \operatorname{int}(\mathcal{K}_\alpha)$, let $M_s = \exp(\sum_i \alpha_i \ln s_{1,i})$ and $\hat{r} = \|s_2\|_2 / M_s \in [0, 1)$. If $\hat{r} \le \varepsilon$, $g(s_1)_i = -(1+\alpha_i)/s_{1,i}$ and $g(s_2) = 0$. Otherwise, let $\psi = \sum_i (1+\alpha_i)/\alpha_i$ and solve the strictly monotone 1D Legendre-conjugacy equation for $x > 0$ via damped Newton-Raphson (`1e-13` relative tolerance):
$$
-\ln\!\left(x^2 + \frac{2x}{\hat{r}}\right) + \sum_{i=1}^{d_1} 2\alpha_i \ln\!\left(x \hat{r} + \frac{1+\alpha_i}{\alpha_i}\right) = 0,
$$
initialized at the upper-bound analytical root $x_0 = -\hat{r}^{-1} + (\psi \hat{r} + \sqrt{\hat{r}^{-2} + \psi^2 - 1}) / (1 - \hat{r}^2)$. The exact primal gradient is:
$$
g(s)_{1,i} = -\frac{1 + \alpha_i + \alpha_i x \hat{r}}{s_{1,i}}, \qquad g(s)_{2,j} = \frac{x}{\hat{r} M_s^2} s_{2,j}.
$$

### 2.3 Arbitrary-$(d_1, d_2)$ Sparse Rank-(3,3) Dahl-Andersen Primal-Dual Scaling (`update_scaling_pd`)
Let $s_t = g^*(z)$, $z_t = g(s)$, $\mu = \langle s, z\rangle / \nu$, $\tilde{\mu} = \langle s_t, z_t\rangle / \nu$, $\delta_s = s + \mu s_t$, $\delta_z = z + \mu z_t$, $\delta_{e1} = \mu\tilde{\mu} - 1$, and $\delta_{e2} = z_t^T H^*(z) z_t - \nu \tilde{\mu}^2$. The symmetric Dahl-Andersen primal-dual scaling matrix is:
$$
H_{\text{PD}} = \mu H^*(z)
+ \frac{s s^T}{\langle s, z\rangle}
+ \frac{\delta_s \delta_s^T}{\langle \delta_s, \delta_z\rangle}
- \frac{\mu}{\nu} s_t s_t^T
- \frac{\mu}{\delta_{e2}} (\tilde{\mu} s_t - H^*(z) z_t)(\tilde{\mu} s_t - H^*(z) z_t)^T.
$$
**Exact Secant Verification**: Using $\nu$-homogeneity identities ($H^*(z) z = -s_t$, $\langle z, s_t\rangle = -\nu$, $\langle z, \delta_z\rangle = 0$ is replaced by $\langle \delta_s, z\rangle = \langle s, z\rangle - \mu \nu = 0$, $\langle \tilde{\mu} s_t - H^* z_t, z\rangle = -\nu\tilde{\mu} + \langle s_t, z_t\rangle = 0$), direct substitution gives **$H_{\text{PD}} z = s$** and **$H_{\text{PD}} z_t = s_t$** identically for any $(d_1, d_2)$.

**Degeneracy & Positive-Definiteness Guard**: Near the central path ($|\delta_{e1}| \le \sqrt{\varepsilon}$, $\delta_{e2} \le \varepsilon$, $\langle s,z\rangle \le 0$, or $\langle \delta_s, \delta_z\rangle \le 0$), $H_{\text{PD}}$ falls back smoothly to dual scaling $\mu H^*(z)$.

**Sparse Rank-(3,3) Quasi-Definite Factorization (Adding $O(d)$ KKT Nonzeros)**:
Writing $H_{\text{PD}} = \mu D + W C_6 W^T$ with 6-column matrix $W = [M_z^{-1} u_1,\; M_z^{-1} u_2,\; s/\sqrt{\langle s,z\rangle},\; \delta_s/\sqrt{\langle \delta_s,\delta_z\rangle},\; \sqrt{\mu/\nu}\, s_t,\; \sqrt{\mu/\delta_{e2}}(\tilde{\mu}s_t - H^*z_t)] \in \mathbb{R}^{d\times 6}$ and $6\times 6$ symmetric core $C_6 = \operatorname{blkdiag}(\mu M,\; +1, +1, -1, -1)$:
1. Scale $\tilde{W} = (\mu D)^{-1/2} W$ and run 2-pass Modified Gram-Schmidt to obtain orthonormal $Q \in \mathbb{R}^{d\times k}$ and upper-triangular $R \in \mathbb{R}^{k\times 6}$ ($k \le 6$) in $O(d)$ time;
2. Diagonalize the tiny $k\times k$ symmetric matrix $S = R C_6 R^T = V \Lambda V^T$ via $6\times 6$ cyclic Jacobi;
3. Separate positive/negative eigenpairs ($\lambda_\ell > 0 \to B_+$, $\lambda_\ell < 0 \to B_-$), giving $H_{\text{PD}} = \mu D + B_+ B_+^T - B_- B_-^T$ with at most 3 positive and 3 negative columns (`dsigns = [-1,-1,-1,+1,+1,+1]`). Because $H_{\text{PD}} \succ 0$ implies $\min_\ell \lambda_\ell > -1$, the diagonal-minus-negative block $(\mu D - B_- B_-^T) \succ 0$ is **strictly positive-definite** for every AMD ordering!
4. **Exact Complexity Scope**: Embedding $(D, B_+, B_-)$ adds only **$O(d)$ nonzeros** to the sparse KKT matrix and keeps all local cone operations **$O(d)$** (total sparse QDLDL factorization complexity remains governed by global $A, P$ sparsity and elimination fill-in).

### 2.4 Exact $O(d)$ Rank-2 Woodbury Solve & Analytic 3rd-Order Contraction (`higher_correction_into_shift`)
In the Mehrotra corrector step, we need $\eta = \tfrac{1}{2} D^3 f^*(z)[H^*(z)^{-1} \delta s,\; v]$:
1. **Rank-2 Woodbury Solve in $O(d)$**: Solve $H^*(\hat{z}) \hat{u} = \delta s$ (so $H^*(z)^{-1}\delta s = M_z^2 \hat{u}$) via $\hat{y} = \hat{D}^{-1}\delta s$, scalar inner products $g_1 = \sum \hat{\tau}_i^2/\hat{d}_{1,i}$, $g_2 = \|\hat{w}\|_2^2/\hat{d}_2$, $b_1 = \langle \hat{\tau}, \hat{y}_1\rangle$, $b_2 = \langle \hat{w}, \hat{y}_2\rangle$, solving the $2\times 2$ system $(I_2 + M \operatorname{diag}(g_1, g_2)) c = M [b_1, b_2]^T$, and setting $\hat{u} = \hat{y} - \hat{D}^{-1} U c$.
2. **Exact $O(d)$ 3rd-Order Contraction**: Because $D^3 f^*(M_z \hat{z})[M_z^2 \hat{u}, v] = M_z^{-1} D^3 f^*(\hat{z})[\hat{u}, v]$, define the 6 scalar contractions $t_u = \langle \hat{\tau}, \hat{u}_1\rangle$, $t_v = \langle \hat{\tau}, v_1\rangle$, $s_{uv} = \sum \hat{\tau}_i \hat{u}_{1,i} v_{1,i}/\hat{z}_{1,i}$, $d_{\psi u} = t_u - 2\langle \hat{w}, \hat{u}_2\rangle$, $d_{\psi v} = t_v - 2\langle \hat{w}, v_2\rangle$, $u H_\psi v = t_u t_v - s_{uv} - 2\langle \hat{u}_2, v_2\rangle$, and $\gamma = ((u H_\psi v)\hat{\zeta} - 2 d_{\psi u} d_{\psi v}) / \hat{\zeta}^3$. Then for $i \le d_1$ and $j \le d_2$:
$$
\begin{aligned}
\eta_i &= \frac{1}{2 M_z}\!\left(\gamma \hat{\tau}_i + \frac{\hat{\tau}_i((t_v - v_{1,i}/\hat{z}_{1,i})d_{\psi u} + (t_u - \hat{u}_{1,i}/\hat{z}_{1,i})d_{\psi v})}{\hat{\zeta}^2} - \frac{\hat{\tau}_i\bigl((t_u t_v - s_{uv}) - \frac{\hat{u}_{1,i}}{\hat{z}_{1,i}} t_v - \frac{v_{1,i}}{\hat{z}_{1,i}} t_u + \frac{2\hat{u}_{1,i}v_{1,i}}{\hat{z}_{1,i}^2}\bigr)}{\hat{\zeta}} - \frac{2(1-\alpha_i)\hat{u}_{1,i}v_{1,i}}{\hat{z}_{1,i}^3}\right) \\
\eta_{d_1+j} &= \frac{1}{2 M_z}\!\left(-2\gamma \hat{w}_j - \frac{2(\hat{u}_{2,j} d_{\psi v} + v_{2,j} d_{\psi u})}{\hat{\zeta}^2}\right).
\end{aligned}
$$

---

## 3. Independent 50-Digit High-Precision Dense Oracle Audit (100 Diverse Points)

[`scripts/audit_genpow_high_precision.py`](../../scripts/audit_genpow_high_precision.py) evaluates $f^*(z)$ directly from the raw mathematical definition in **50-digit `decimal.Decimal` arithmetic** (zero reuse of low-rank formulas) and compares every operator against dense NumPy linear algebra across **100 test points** (`examples/genpow_math_audit/audit_report.json`):

| Regime ($d_1 \in [2,6], d_2 \in [1,6]$) | Pts | $H_{\text{PD}} \succ 0$ | $\mu D - B_- B_-^T \succ 0$ | Max Grad Err | Max Hess Err | Max Legendre Err | Max Secant $H_{\text{PD}}z=s$ | Max Secant $H_{\text{PD}}g=g^*$ | Max Woodbury Err | $D^3$ p50 / Max Err |
| :--- | :-: | :-: | :-: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| **Interior Well-Conditioned** | 30 | **30/30** | **30/30** | `3.90e-16` | `9.26e-16` | `5.68e-14` | `9.00e-15` | `1.17e-14` | `2.26e-15` | `8.47e-16` / `6.49e-15` |
| **Skewed Exponents** ($\alpha_{\min} \in [10^{-4}, 5\cdot 10^{-3}]$) | 25 | **25/25** | **25/25** | `2.25e-16` | `4.75e-16` | `1.46e-13` | `1.63e-13` | `7.38e-13` | `1.05e-14` | `3.69e-15` / `3.39e-13` |
| **Extreme Scales** ($\|z\| \in [10^{-8}, 10^{+8}]$) | 25 | **25/25** | **25/25** | `1.25e-14` | `1.68e-12` | `1.44e-13` | `1.24e-14` | `3.56e-14` | `4.60e-13` | `1.32e-14` / `1.16e-11` |
| **Near-Boundary** ($\hat{\zeta} \in [10^{-5}, 10^{-2}]$)† | 20 | **20/20** | **20/20** | `8.37e-12` | `1.63e-11` | `1.57e-10` | `5.55e-07` | `1.12e-06` | `3.45e-03` | `1.41e-08` / `3.50e-03` |

> † **Near-Boundary Conditioning**: As $\hat{\zeta} \to 10^{-5}$, $\kappa(H^*) \sim 1/\hat{\zeta}^2 \sim 10^{10}$, so IEEE-754 `f64` linear solves naturally lose ~10 digits of relative precision (`wb_max = 3.45e-3`, matching dense `np.linalg.solve` conditioning). All 100/100 points remain strictly positive-definite (`H_PD > 0`, `μD - B_- B_-^T > 0`).

---

## 4. Empirical Validation Summary (Frozen `GenPowerCone` Engine `6b54c32`, Re-Verified Unchanged on `v0.12.0` Core `92a8642`)

### 4.1 Real-Data Applications Head-to-Head (`examples/genpow_apps/`, Strict `CERT_1E8 = STRICT_1E6 ∧ DIMACS ≤ 1e-8`)

| Real-Data Application | Size `(n, m)` | `mbt A` (Orig) | `mbt B` (Norm) | `mbt C` (PD) | **`mbt E` (Full `v0.12.0`: `max_rel / dimacs_rel`)** | Rust `v0.11.1` Default | Rust `v0.11.1` BestFixed |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| **`app_cd50_bea_sectors`** (50-sector US BEA Cobb-Douglas) | `(51, 57)` | `FAIL` (15 it) | `FAIL` (15 it) | `REDUCED` (200 it) | **`CERT_1E8` (23 it, `2.73e-9 / 4.65e-9`)** | `FAIL` (200 it) | `FAIL` (500 it) |
| **`app_struct_gp40_sizing`** (40-var Structural GP Sizing) | `(40, 84)` | `FAIL` (82 it) | `FAIL` (82 it) | `REDUCED` (66 it) | **`CERT_1E8` (19 it, `6.86e-9 / 3.39e-9`)** | `FAIL` (82 it) | `FAIL` (80 it) |
| **`app_crra60_portfolio`** (60-asset CRRA Utility SOCP/GP) | `(72, 161)` | `FAIL` (9 it) | `FAIL` (9 it) | `STRICT_1E6` (36 it) | **`CERT_1E8` (13 it, `3.37e-9 / 7.29e-9`)** | `FAIL` (12 it) | `CERT_1E8` (79 it) |
| **`app_group_lp115_d12`** (Group $L_{1.15}$ Regression, $d_2=12$) | `(25, 140)` | `STRICT_1E6` (17 it) | `STRICT_1E6` (17 it) | `STRICT_1E6` (18 it) | **`CERT_1E8` (12 it, `6.88e-9 / 8.82e-9`)** | `CERT_1E8` (17 it) | `CERT_1E8` (17 it) |
| **Total `STRICT_1E6` (`CERT_1E8`)** | **4 apps** | `1 / 4` (`1/4`) | `1 / 4` (`1/4`) | `2 / 4` (`1/4`) | **`4 / 4` (`4 / 4`)** | **`1 / 4`** (`1/4`) | **`2 / 4`** (`2/4`) |

> Verified identically via `moon run --target native --release cmd/judge_bench -- --input examples/genpow_apps --tol 1e-8`: all 4 applications satisfy both `max_rel <= 6.88e-9` and `dimacs_rel <= 8.82e-9` (`CERT_1E8 = 4/4`).

### 4.2 5-Way Same-Solver Causal Ablation (500 Cases) & Pre-Registered Blind 100 (`0b8d623` → `seed = 20270601`)
- **500-Case Causal Ablation (`FUZZ_VERIFICATION.md`)**: Headline pass-rate gain is **`78.4% → 98.2% (+19.8 pp)` vs same-solver original `A`** (`392 → 491 / 500`, wall time **`-41.6%`**), **`85.0% → 98.2% (+13.2 pp)` vs Rust Default** (`425 → 491 / 500`), and **`86.2% → 98.2% (+12.0 pp)` vs `C`** (`431 → 491 / 500`, wall time **`-29.7%`**). Adding 3rd-order correction *without* PD scaling (`D`, `135/500`) destabilizes dual-only curvature, whereas pairing PD + 3rd-order produces a `+318/500 (+63.6 pp)` additive interaction $(E-C)-(D-B)$ explaining why both mechanisms must be combined.
- **Timestamped Pre-Registered Blind 100 (`PREREGISTRATION_BLIND_100.md`, `d2 ∩ dev = ∅`, automated Linux CI Rust artifact, re-verified identical on `v0.12.0` core `92a8642`)**:
  - **90 Bounded Optimal**: **`88/90 (97.8%)` `BOTH_1E6`** (`82/90 = 91.1%` at post-hoc `BOTH_1E6 ∧ DIMACS ≤ 1e-8`, `124.3 ms`, `0` panics) vs same-solver `B_norm_only 51/90` (`45/90` at `1e-8`, $p=1.46\times 10^{-11}$) and 1× Rust `BestFixed 59/90` (`53/90` at `1e-8`, `+32.2 pp`, `0` panics, $p=2.98\times 10^{-8}$).
  - **10 Infeasible (Full-100 Breakdown)**: `8/10` strict `PRIMAL_RAY_PASS` + `2` simultaneously primal-and-dual-infeasible instances with certified `DUAL_RAY_PASS` (`96/100` strict pre-registered task pass; `98/100` valid certificates).
  - **Scope of Gain & Bucket Breakdown**: **`79.3%`** (`23/29`) of the net gain over Rust `BestFixed` concentrates in skewed exponents (`+13/20`) and multi-cone coupling (`+10/20`). Extreme skew ($\alpha_{\min} \approx 1.8\times 10^{-4}$, e.g. `b2_skew_d2_22_01`) can still stall.
