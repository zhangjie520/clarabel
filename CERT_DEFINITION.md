# Independent KKT, DIMACS, Componentwise & Numerical Farkas Certificate Specification (`v0.12.0`)

To eliminate self-verification bias and ambiguity between global norms, raw unscaled residuals, and per-coordinate feasibility, all third-party, `GenPowerCone`, and pre-registered blind benchmark certifications in [`THIRD_PARTY_BENCHMARKS.md`](./THIRD_PARTY_BENCHMARKS.md), [`FUZZ_VERIFICATION.md`](./FUZZ_VERIFICATION.md), and [`PREREGISTRATION_BLIND_100.md`](./PREREGISTRATION_BLIND_100.md) are audited by an **independently runnable author-written Python/NumPy/SciPy verifier** ([`scripts/external_kkt_verifier.py`](./scripts/external_kkt_verifier.py)) that imports **zero MoonBit code** and **zero `clarabel` solver code**, mirrored in [`diagnostics.mbt`](./diagnostics.mbt) (`verify_solution`) and accessible via [`scripts/judge_audit.py`](./scripts/judge_audit.py).

> **Scope of Certification**: Every predicate below is a **finite-precision IEEE-754 `f64` numerical verification check (`NUMERICALLY_VERIFIED`)** under explicit tolerances ($\varepsilon = 10^{-6}$ primary, plus $10^{-8}$ strict DIMACS reporting), **not** an unconditional exact-arithmetic formal proof.

---

## 1. Exact Mathematical Formulas & Per-Cone Violation Metrics

Given raw unscaled problem data $(P, q, A, b, \mathcal{K})$ (with $P = P^T \succeq 0$) and a candidate primal-dual solution $(x, s, z)$:

### A. Explicit Per-Cone Membership Violation Metric $v_{\mathcal{K}_j}(v)$

| Cone $\mathcal{K}_j$ | Primal Violation $v_P(s_j)$ | Dual Violation $v_D(z_j)$ | Metric Definition |
| :--- | :--- | :--- | :--- |
| **`ZeroConeT(d)`** | $\|s_j\|_\infty$ | $0$ (if finite) | Coordinate $\ell_\infty$ distance |
| **`NonnegativeConeT(d)`** | $\max(0, -\min_i s_{j,i})$ | $\max(0, -\min_i z_{j,i})$ | Coordinate $\ell_\infty$ distance |
| **`SecondOrderConeT(d)`** | $\max(0, \|s_{j,1:}\|_2 - s_{j,0})$ | $\max(0, \|z_{j,1:}\|_2 - z_{j,0})$ | Defining inequality residual ($\sqrt{2} \times$ Euclidean distance) |
| **`PSDTriangleConeT(d)`** | $\max(0, -\lambda_{\min}(\operatorname{mat}(s_j)))$ | $\max(0, -\lambda_{\min}(\operatorname{mat}(z_j)))$ | **Matrix spectral-norm (operator-norm) distance** to $\mathbb{S}_+^d$ via `numpy.linalg.eigvalsh` |
| **`ExponentialConeT`** | $\min(v_{\text{bnd}}, v_x, v_z)$ against $y e^{x/y} \le z$ | $\min(v_{\text{bnd}}, v_v, v_w)$ against $-u e^{v/u - 1} \le w$ | Algebraic defining-inequality residual (exact closure boundary) |
| **`PowerConeT(α)`** | $\max(0, -x, -y, |z| - x^\alpha y^{1-\alpha})$ | $\max(0, -u, -v, |w| - (u/\alpha)^\alpha (v/(1-\alpha))^{1-\alpha})$ | Algebraic defining-inequality residual |
| **`GenPowerConeT(α, d2)`** | $\max(0, \max_i(-u_i), \|w\|_2 - \prod_i u_i^{\alpha_i})$ | $\max(0, \max_i(-u_i), \|w\|_2 - \prod_i (u_i/\alpha_i)^{\alpha_i})$ | Algebraic defining-inequality residual |

Overall raw cone violations are $v_P^{\text{raw}} = \max_j v_P(s_j)$ and $v_D^{\text{raw}} = \max_j v_D(z_j)$.

### B. Raw (Unscaled) Measures

$$
\begin{aligned}
r_p^{\text{raw}} &= \| A x + s - b \|_\infty, \qquad
r_d^{\text{raw}} = \| P x + q + A^T z \|_\infty \\
p^* &= \tfrac{1}{2} x^T P x + q^T x, \qquad d^* = -\tfrac{1}{2} x^T P x - b^T z \\
g^{\text{raw}} &= |p^* - d^*|, \qquad c^{\text{raw}} = |s^T z|
\end{aligned}
$$

### C. Clarabel-Style Normalized Relative Measures (`max_rel`)

$$
\begin{aligned}
r_p^{\text{rel}} &= \frac{r_p^{\text{raw}}}{\max\!\left(1,\; \|b\|_\infty,\; \|Ax\|_\infty,\; \|s\|_\infty\right)}, \qquad
r_d^{\text{rel}} = \frac{r_d^{\text{raw}}}{\max\!\left(1,\; \|q\|_\infty,\; \|Px\|_\infty,\; \|A^T z\|_\infty\right)} \\
g^{\text{rel}} &= \frac{g^{\text{raw}}}{\max\!\left(1,\; |p^*|,\; |d^*|\right)}, \qquad
c^{\text{rel}} = \frac{c^{\text{raw}}}{\max\!\left(1,\; |p^*|,\; |d^*|,\; \|s\|_\infty,\; \|z\|_\infty\right)} \\
v_P^{\text{rel}} &= \frac{v_P^{\text{raw}}}{\max(1,\; \|s\|_\infty)}, \qquad
v_D^{\text{rel}} = \frac{v_D^{\text{raw}}}{\max(1,\; \|z\|_\infty)} \\
\mathrm{max\_rel} &= \max\!\left(r_p^{\text{rel}},\; r_d^{\text{rel}},\; g^{\text{rel}},\; c^{\text{rel}},\; v_P^{\text{rel}},\; v_D^{\text{rel}}\right)
\end{aligned}
$$

### D. Standard DIMACS / Mittelmann 2-Norm Error Measures (`dimacs_rel`)

$$
\begin{aligned}
\text{err}_1 &= \frac{\|Ax + s - b\|_2}{1 + \|b\|_2}, \qquad
\text{err}_2 = \frac{v_P^{\text{raw}}}{1 + \|b\|_2}, \qquad
\text{err}_3 = \frac{\|Px + q + A^T z\|_2}{1 + \|q\|_2} \\
\text{err}_4 &= \frac{v_D^{\text{raw}}}{1 + \|q\|_2}, \qquad
\text{err}_5 = \frac{|p^* - d^*|}{1 + |p^*| + |d^*|}, \qquad
\text{err}_6 = \frac{|s^T z|}{1 + |p^*| + |d^*|} \\
\mathrm{dimacs\_rel} &= \max(\text{err}_1, \text{err}_2, \text{err}_3, \text{err}_4, \text{err}_5, \text{err}_6)
\end{aligned}
$$

### E. Componentwise Backward Error (`eta_p`, `eta_d`, `v0.11.0`)

Global $\ell_\infty$ and $\ell_2$ denominators allow a single large coordinate to mask a 100% violation on a small coordinate — e.g., **Counterexample B**: $A = I_2, b = (10^8, 1)^T, \mathcal{K}=\{0\}^2$, candidate $x = (10^8, 0)^T$ violates $x_2 = 1$ by 100%, yet yields $r_p^{\text{rel}} = 10^{-8}$ and $\text{err}_1 \approx 10^{-8}$ (`BOTH_PASS = True`).

In `v0.11.0`, both verifiers additionally compute **per-row / per-column componentwise backward errors** and localize the worst constraint/variable:
$$
\eta_p = \max_i \frac{|(Ax + s - b)_i|}{\max\!\bigl(1,\; (|A||x|)_i + |s_i| + |b_i|\bigr)}, \qquad
\eta_d = \max_j \frac{|(Px + q + A^T z)_j|}{\max\!\bigl(1,\; (|P||x|)_j + |q_j| + (|A|^T |z|)_j\bigr)}
$$
along with `worst_primal_row`, `worst_dual_col`, `COMPONENTWISE_1E6_PASS`, and `STRICT_PASS = BOTH_PASS ∧ COMPONENTWISE_1E6_PASS` (immediately rejecting Counterexample B with $\eta_p = 1.0$ at row `1`).

---

## 2. Multi-Coordinate & Data-Scale-Hardened Farkas Verification (`v0.11.0`)

Successive adversarial red-team reviews exposed three distinct families of finite-precision Farkas attacks:
1. **Ray-scale attack**: Feasible LP $0x + s = 1,\, s \ge 0$, fake ray $z = -10^{-8}$ fools unnormalized checks.
2. **1D Data-scale attack**: Feasible LP $1x + s = 10^8,\, s \in \{0\}$, fake ray $z = -10^{-8}$ gives $\delta = -b^T z = 1$ and fools unit-margin checks alone.
3. **Multi-coordinate redundant-row / multi-block scale pollution (Counterexample A)**: Feasible LP $A = \begin{bmatrix}1 \\ 0\end{bmatrix}, b = \begin{bmatrix}10^8 \\ 0\end{bmatrix}, \mathcal{K}=\{0\}^2$ with fake ray $z = \begin{bmatrix}-10^{-8} \\ 1\end{bmatrix}$ gives $\delta = 1$, $v_D(z) = 0$, and global $\|A^T z\|_\infty / (\|A\|_{\max}\|z\|_\infty) = 10^{-8} \le 10^{-6}$ because the unrelated padding coordinate $z_2 = 1$ inflates $\|z\|_\infty$.

In `v0.11.0`, **both** [`scripts/external_kkt_verifier.py`](./scripts/external_kkt_verifier.py) and [`diagnostics.mbt`](./diagnostics.mbt) enforce **all four checks simultaneously**:

- **`PrimalInfeasible` (`PRIMAL_RAY_PASS`, `NUMERICALLY_VERIFIED`)**:
  1. Require $z$ finite, $\|z\|_\infty \ge 10^{-300}$, and $\delta = -b^T z \ge 10^{-300}$; set $\hat{z} = z / \delta$ ($b^T \hat{z} = -1$).
  2. **Unit-margin check**: $\|A^T \hat{z}\|_\infty \le \varepsilon$ **AND** $v_D(\hat{z}) \le \varepsilon$.
  3. **Active-support global ray-relative check**: restricting to rows with $\max(|b_i|, \|A_i\|_\infty) > 0$ (dropping completely zero rows), enforce $\|A^T z\|_\infty / (\|A\|_{\max} \|z_{\text{active}}\|_\infty) \le \varepsilon$ and $v_D(z) / \|z\|_\infty \le \varepsilon$.
  4. **Margin-bearing column-wise relative cancellation & per-cone-block check**:
     - For every column $j$ with $c_j = (|A|^T |z|)_j > 0$ touching rows carrying $> \varepsilon \delta$ of the Farkas margin ($\sum_{i : A_{ij} \ne 0} |b_i z_i| > \varepsilon \delta$), enforce $|(A^T z)_j| / c_j \le \varepsilon$ *(immediately rejects Counterexample A with $\rho_0 = 1.0 > 10^{-6}$, while permitting $10^{-14}$ IPM dust on zero-margin inactive coordinates)*;
     - For every cone block $k$ with $\|z_{(k)}\|_\infty > 0$ that either carries $> \varepsilon \delta$ margin or has $\|z_{(k)}\|_\infty > 10^{-10}\|z\|_\infty$, enforce $v_D(z_{(k)}) / \|z_{(k)}\|_\infty \le \varepsilon$ *(defeats multi-block cone scale masking)*.

- **`DualInfeasible` (`DUAL_RAY_PASS`, `NUMERICALLY_VERIFIED`)**:
  1. Require $(x, s)$ finite, $\|x\|_\infty \ge 10^{-300}$, and $\delta = -q^T x \ge 10^{-300}$; set $(\hat{x}, \hat{s}) = (x, s) / \delta$ ($q^T \hat{x} = -1$).
  2. **Unit-margin check**: $\|P \hat{x}\|_\infty \le \varepsilon$, $\|A \hat{x} + \hat{s}\|_\infty \le \varepsilon$, **AND** $v_P(\hat{s}) \le \varepsilon$.
  3. **Global ray-relative check**: $v_P(s) / \|s\|_\infty \le \varepsilon$, $\|P x\|_\infty / (\|P\|_{\max}\|x\|_\infty) \le \varepsilon$, and $\|Ax + s\|_\infty / \max(\|A\|_{\max}\|x\|_\infty, \|s\|_\infty) \le \varepsilon$.
  4. **Margin-bearing row-wise relative cancellation & per-cone-block check**: symmetrically enforce $|(Px)_i| / (|P||x|)_i \le \varepsilon$ whenever $|q_i x_i| > \varepsilon \delta$, $|(Ax+s)_i| / ((|A||x|)_i + |s_i|) \le \varepsilon$ whenever $\sum_{j: A_{ij}\ne 0} |q_j x_j| > \varepsilon \delta$, and per-cone-block $v_P(s_{(k)}) / \|s_{(k)}\|_\infty \le \varepsilon$.

---

## 3. Independent Boolean Predicates & Non-Contradictory Status Routing (`v0.11.0`)

### A. Bounded-Optimum Boolean Predicates (Strictly Independent)

For bounded-optimum candidates (`valid_bounded`: all entries of $x, s, z, p^*, d^*$ finite, `status == "Solved"`, $\|x\|_\infty < 10^9$, and $\max(v_P^{\text{raw}}, v_D^{\text{raw}}) \le 10^{-6}$):

```text
KKT_PASS               = valid_bounded  AND  (max_rel          <= 1e-6)
DIMACS_1E6_PASS        = valid_bounded  AND  (dimacs_rel       <= 1e-6)   // independent of KKT_PASS
DIMACS_1E8_PASS        = valid_bounded  AND  (dimacs_rel       <= 1e-8)   // strict industry DIMACS level
BOTH_PASS              = KKT_PASS       AND  DIMACS_1E6_PASS
COMPONENTWISE_1E6_PASS = valid_bounded  AND  (max(eta_p,eta_d) <= 1e-6)   // blocks cross-coordinate masking
STRICT_PASS            = BOTH_PASS      AND  COMPONENTWISE_1E6_PASS
```

By construction, $\text{count}(\texttt{STRICT\_PASS}) \le \text{count}(\texttt{BOTH\_PASS}) \le \min(\text{count}(\texttt{KKT\_PASS}), \text{count}(\texttt{DIMACS\_1E6\_PASS}))$.

### B. Exact Status Dispatch & Mutually Exclusive Verdict Priority

Every candidate is routed strictly in order (eliminating all ambiguity between infeasible ray statuses and bounded optimal statuses):

| Step | Condition / Status Branch | Resulting Verdict |
| :-: | :--- | :--- |
| **1** | Any `NaN`/`Inf` in $(x, s, z)$ or solver crash/panic | **`FAIL`** |
| **2** | `status ∈ {"PrimalInfeasible", "AlmostPrimalInfeasible"}` | Route to **§2 Primal Farkas Check**: `PASS` (`PrimalInfeasible` ∧ `max_rel ≤ 1e-6`), `REDUCED` (`≤ 1e-4`), else `FAIL` |
| **3** | `status ∈ {"DualInfeasible", "AlmostDualInfeasible"}` | Route to **§2 Dual Farkas Check**: `PASS` (`DualInfeasible` ∧ `max_rel ≤ 1e-6`), `REDUCED` (`≤ 1e-4`), else `FAIL` |
| **4** | `status ∉ {"Solved", "AlmostSolved"}` | **`FAIL`** (e.g., `MaxIterations`, `InsufficientProgress`, `NumericalError`) |
| **5** | Bounded branch: $\|x\|_\infty \ge 10^9$ | **`LARGE_SCALE_UNVERIFIED`** (exceeds raw-residual audit ceiling, e.g., SDPLIB `hinf12`) |
| **6** | Bounded branch: `KKT_PASS == true` | **`PASS`** (with `DIMACS_1E6`, `DIMACS_1E8`, `BOTH`, `COMPONENTWISE`, `STRICT` reported alongside) |
| **7** | Bounded branch: $\max(v_P^{\text{raw}}, v_D^{\text{raw}}) \le 10^{-4}$ ∧ ((`Solved` ∧ `max_rel ≤ 1e-4`) ∨ (`AlmostSolved` ∧ `max_rel ≤ 1e-3`)) | **`REDUCED`** |
| **8** | All remaining bounded candidates | **`FAIL`** |

Operational non-convergence labels: **`SIZE_GUARD`** (post-chordal dense PSD block `dim > 256` capability boundary — not OOM) and **`TIMEOUT`** (OS-enforced 30.0 s wall-clock cap in Suite D).

---

## 4. Adversarial Attack, Metamorphic Equivalence & CI Enforcement (`v0.11.0`)

1. **196-Case Adversarial + 33-Case Metamorphic Equivalence Suite ([`scripts/test_verifier_adversarial.py`](./scripts/test_verifier_adversarial.py), wired into `scripts/verify.sh` & CI)**:
   - Attacks the verifier with **196 forged / corrupted certificates** across ray-scale ($b=1, z=-10^{-8}$), 1D data-scale ($b=10^4..10^{16}$), **multi-coordinate redundant-row Farkas pollution (`Counterexample A`, decoy rows `1e-20`, multi-block cone scale masking, multi-variable `DualInfeasible` QP/LP pollution)**, **cross-coordinate scale masking (`Counterexample B`)**, tiny negative PSD eigenvalues, perturbed `GenPowerCone` candidates, `NaN`/`Inf`, and `min (x - 10^{10})^2`.
   - Verified result: **`0 / 196` false `PASS`** + **`33 / 33` metamorphic & invariance checks PASS** (redundant zero rows, variable permutations, positive row scaling, independent subproblem direct sum, genuine Farkas ray with `1e-14` inactive dust, and dual-direction `KKT` vs `DIMACS` separation), mirrored in [`diagnostics_test.mbt`](./diagnostics_test.mbt) with `0` false rejections across all 137 MoonBit tests and the unaltered Blind 100.
2. **Single-Command Judge Audit CLI ([`scripts/judge_audit.py`](./scripts/judge_audit.py))**:
   - Run `python3 scripts/judge_audit.py --file <any .mps/.qps/.dat-s/.json>` or `--verify-only <problem> <solution.json>` to audit any unseen file or tampered certificate offline and inspect `STRICT_PASS`, `DIMACS_1E8`, `worst_primal_row`, and `worst_dual_col`.
