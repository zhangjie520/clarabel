# Independent KKT, DIMACS & Numerical Farkas Certificate Specification (`v0.10.0`)

To eliminate self-verification bias and ambiguity between raw (unscaled) and normalized residuals, all third-party, `GenPowerCone`, and pre-registered blind benchmark certifications in [`THIRD_PARTY_BENCHMARKS.md`](./THIRD_PARTY_BENCHMARKS.md), [`FUZZ_VERIFICATION.md`](./FUZZ_VERIFICATION.md), and [`PREREGISTRATION_BLIND_100.md`](./PREREGISTRATION_BLIND_100.md) are audited by an **independently runnable author-written Python/NumPy/SciPy verifier** ([`scripts/external_kkt_verifier.py`](./scripts/external_kkt_verifier.py)) that imports **zero MoonBit code** and **zero `clarabel` solver code**.

> **Scope of Certification**: Every predicate below is a **finite-precision IEEE-754 `f64` numerical verification check (`NUMERICALLY_VERIFIED`)** under explicit tolerance $\varepsilon = 10^{-6}$, **not** an unconditional exact-arithmetic / rational formal proof.

---

## 1. Exact Mathematical Formulas & Per-Cone Violation Metrics

Given raw unscaled problem data $(P, q, A, b, \mathcal{K})$ (with $P = P^T \succeq 0$) and a candidate primal-dual solution $(x, s, z)$:

### A. Explicit Per-Cone Membership Violation Metric $v_{\mathcal{K}_j}(v)$

Because exact Euclidean projection distance differs across nonsymmetric and matrix cones, we state the **exact scalar violation metric** computed for every cone type in both `scripts/external_kkt_verifier.py` and `diagnostics.mbt`:

| Cone $\mathcal{K}_j$ | Primal Violation $v_P(s_j)$ | Dual Violation $v_D(z_j)$ | Metric Definition |
| :--- | :--- | :--- | :--- |
| **`ZeroConeT(d)`** | $\|s_j\|_\infty$ | $0$ (if finite) | Coordinate $\ell_\infty$ distance |
| **`NonnegativeConeT(d)`** | $\max(0, -\min_i s_{j,i})$ | $\max(0, -\min_i z_{j,i})$ | Coordinate $\ell_\infty$ distance |
| **`SecondOrderConeT(d)`** | $\max(0, \|s_{j,1:}\|_2 - s_{j,0})$ | $\max(0, \|z_{j,1:}\|_2 - z_{j,0})$ | Defining inequality residual ($\sqrt{2} \times$ Euclidean distance) |
| **`PSDTriangleConeT(d)`** | $\max(0, -\lambda_{\min}(\operatorname{mat}(s_j)))$ | $\max(0, -\lambda_{\min}(\operatorname{mat}(z_j)))$ | **Matrix spectral-norm (operator-norm) distance** to $\mathbb{S}_+^d$ via `numpy.linalg.eigvalsh` *(not vectorized coordinate $\ell_\infty$)* |
| **`ExponentialConeT`** | $\min(v_{\text{bnd}}, v_x, v_z)$ against $y e^{x/y} \le z$ | $\min(v_{\text{bnd}}, v_v, v_w)$ against $-u e^{v/u - 1} \le w$ | Algebraic defining-inequality residual (exact closure boundary) |
| **`PowerConeT(α)`** | $\max(0, -x, -y, |z| - x^\alpha y^{1-\alpha})$ | $\max(0, -u, -v, |w| - (u/\alpha)^\alpha (v/(1-\alpha))^{1-\alpha})$ | Algebraic defining-inequality residual |
| **`GenPowerConeT(α, d2)`** | $\max(0, \max_i(-u_i), \|w\|_2 - \prod_i u_i^{\alpha_i})$ | $\max(0, \max_i(-u_i), \|w\|_2 - \prod_i (u_i/\alpha_i)^{\alpha_i})$ | Algebraic defining-inequality residual *(not exact Euclidean projection distance)* |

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

---

## 2. Dual-Check Data-Scale-Hardened Farkas Verification (`v0.9.1`)

Unit-negative-margin normalization alone ($\hat{z} = z / (-b^T z)$) blocks tiny-ray attacks when $\|b\| = O(1)$ (e.g., $A=[0], b=[1], z=-10^{-8}$), **but** can still be bypassed by a **data-scale attack** on large-$b$ feasible LPs:
- **Counterexample 1**: Feasible LP $0x + s = 10^8,\, s \ge 0$ with fake ray $z = -10^{-8}$ gives $\delta = -b^T z = 1$ so $\hat{z} = -10^{-8}$ and $v_D(\hat{z}) = 10^{-8} \le 10^{-6}$.
- **Counterexample 2**: Feasible equality LP $1x + s = 10^8,\, s \in \{0\}$ with fake ray $z = -10^{-8}$ gives $\delta = 1$, $v_D(\hat{z}) = 0$, and $\|A^T \hat{z}\|_\infty = 10^{-8} \le 10^{-6}$.

In `v0.9.1`, **both** [`scripts/external_kkt_verifier.py`](./scripts/external_kkt_verifier.py) and [`diagnostics.mbt`](./diagnostics.mbt) require **both** the unit-margin check **and** ray-relative scale checks simultaneously (returning `PRIMAL_RAY_PASS` / `DUAL_RAY_PASS` — distinct from bounded-optimum `KKT_PASS`/`DIMACS_1E6_PASS`):

- **`PrimalInfeasible` (`PRIMAL_RAY_PASS`, `NUMERICALLY_VERIFIED`)**:
  1. Require $z$ finite, $\|z\|_\infty \ge 10^{-300}$, and $\delta = -b^T z \ge 10^{-300}$; set $\hat{z} = z / \delta$ ($b^T \hat{z} = -1$).
  2. **Unit-margin check**: $\|A^T \hat{z}\|_\infty \le \varepsilon$ **AND** $v_D(\hat{z}) \le \varepsilon$.
  3. **Ray-relative scale check**:
     - $v_D(z) / \|z\|_\infty \le \varepsilon$ *(rejects Counterexample 1 with $1.0 > 10^{-6}$)*;
     - if $\|A\|_{\max} > 0$, $\|A^T z\|_\infty / (\|A\|_{\max}\|z\|_\infty) \le \varepsilon$ *(rejects Counterexample 2 with $1.0 > 10^{-6}$)*.

- **`DualInfeasible` (`DUAL_RAY_PASS`, `NUMERICALLY_VERIFIED`)**:
  1. Require $(x, s)$ finite, $\|x\|_\infty \ge 10^{-300}$, and $\delta = -q^T x \ge 10^{-300}$; set $(\hat{x}, \hat{s}) = (x, s) / \delta$ ($q^T \hat{x} = -1$).
  2. **Unit-margin check**: $\|P \hat{x}\|_\infty \le \varepsilon$, $\|A \hat{x} + \hat{s}\|_\infty \le \varepsilon$, **AND** $v_P(\hat{s}) \le \varepsilon$.
  3. **Ray-relative scale check**:
     - if $\|s\|_\infty > 0$, $v_P(s) / \|s\|_\infty \le \varepsilon$;
     - if $\|P\|_{\max} > 0$, $\|P x\|_\infty / (\|P\|_{\max}\|x\|_\infty) \le \varepsilon$;
     - if $s_A = \max(\|A\|_{\max}\|x\|_\infty, \|s\|_\infty) > 0$, $\|Ax + s\|_\infty / s_A \le \varepsilon$.

*(Honest caveat: these dual-check predicates defeat both ray-scale and data-scale fake certificates under IEEE-754 `f64`, while remaining a finite-precision numerical verification rather than an exact-arithmetic theorem prover.)*

---

## 3. Independent Boolean Predicates & Mutually Exclusive Verdicts (`v0.9.1`)

### A. Bounded-Optimum Boolean Predicates (Strictly Independent — Zero Contradiction)

For bounded-optimum candidates (where `valid_bounded` means all entries of $x, s, z, p^*, d^*$ are finite, `status == "Solved"`, $\|x\|_\infty < 10^9$, and $\max(v_P^{\text{raw}}, v_D^{\text{raw}}) \le 10^{-6}$):

```text
KKT_PASS         = valid_bounded  AND  (max_rel    <= 1e-6)
DIMACS_1E6_PASS  = valid_bounded  AND  (dimacs_rel <= 1e-6)   // independent of KKT_PASS!
BOTH_PASS        = KKT_PASS       AND  DIMACS_1E6_PASS
```

Because `KKT_PASS` and `DIMACS_1E6_PASS` use different normalization denominators ($\ell_\infty$ Clarabel/MOSEK vs $\ell_2$ DIMACS), **neither implies the other**, and by construction:
$$\text{count}(\texttt{BOTH\_PASS}) \le \min\!\big(\text{count}(\texttt{KKT\_PASS}),\; \text{count}(\texttt{DIMACS\_1E6\_PASS})\big)$$
(e.g., on SDPLIB 1.2: `10` `KKT_PASS`, `7` `DIMACS_1E6_PASS`, `5` `BOTH_PASS` — `truss2` and `truss7` pass DIMACS $\le 10^{-6}$ while exceeding Clarabel `max_rel` at `1.13e-6`/`1.75e-6`, whereas `control1`/`control2`/`control3`/`hinf1`/`hinf2` pass Clarabel `max_rel` while having larger unscaled DIMACS $\ell_2$ residuals).

For mixed benchmarks containing both feasible and infeasible tasks (such as `ho300` and `blind100`), bounded-optimum counts (`BOTH_PASS`) and infeasibility ray counts (`PRIMAL_RAY_PASS` / `DUAL_RAY_PASS`) are reported separately alongside combined `TASK_PASS`.

### B. Mutually Exclusive Row Verdict Priority (`Ext Cert`)

| Priority | Verdict | Exact Predicate | Meaning |
| :-: | :--- | :--- | :--- |
| **1** | **`FAIL`** | Non-finite $x, s, z, p^*, d^*$, solver crash/panic, or `status ∉ {"Solved", "AlmostSolved"}` | Hard failure / non-finite / stall |
| **2** | **`LARGE_SCALE_UNVERIFIED`** | $\|x\|_\infty \ge 10^9$ | Exceeds finite-precision raw-residual audit ceiling (e.g., SDPLIB `hinf12` with $\|x\|_\infty \sim 10^{12}$, known unattained infimum; also cleanly isolates bounded large-scale optima like $\min (x - 10^{10})^2$) |
| **3** | **`PASS`** | `KKT_PASS == true` (bounded) OR `RAY_PASS == true` (infeasible) | Numerically verified (`tol = 1e-6`) |
| **4** | **`REDUCED`** | $\max(v_P^{\text{raw}}, v_D^{\text{raw}}) \le 10^{-4}$ ∧ ((`Solved` ∧ `1e-6 < max_rel <= 1e-4`) ∨ (`AlmostSolved` ∧ `max_rel <= 1e-3`)) | Bounded reduced-tolerance solution |
| **5** | **`FAIL`** | All remaining cases | Residual or cone violation exceeded |

Operational non-convergence labels: **`SIZE_GUARD`** (post-chordal dense PSD block `dim > 256` capability boundary — not OOM) and **`TIMEOUT`** (OS-enforced 30.0 s wall-clock cap in Suite D).

---

## 4. Adversarial Self-Test Suite & Automated CI Enforcement

1. **158-Case Adversarial Verifier Attack Suite ([`scripts/test_verifier_adversarial.py`](./scripts/test_verifier_adversarial.py), wired into `scripts/verify.sh` & CI)**:
   - Attacks the verifier with **158 forged / corrupted certificates**, including the 1D ray-scale counterexample ($b=1, z=-10^{-8}$), **36 data-scale attacks** ($b = 10^4..10^{16}$ with $z = -1/b$ across `Nonneg`, `Zero` equality, small-$A$, `SOC`, `Exp`, `Power`, `GenPower`, `PSD`, plus `DualInfeasible` large-$q$ LP/QP attacks), tiny negative PSD eigenvalues, perturbed `GenPowerCone` candidates, `NaN`/`Inf`, and `min (x - 10^{10})^2` (`LARGE_SCALE_UNVERIFIED`).
   - Verified result: **`0 / 158` false `PASS`** + **`27 / 27` scale-invariance, dual-direction `KKT` vs `DIMACS` separation, and priority assertions PASS** (plus matching MoonBit unit test in [`diagnostics_test.mbt`](./diagnostics_test.mbt)).
2. **Automated Monotonicity, Boolean Logic & Cross-Doc Sync Gate ([`scripts/check_docs_consistency.py`](./scripts/check_docs_consistency.py))**:
   - Enforces `BOTH_PASS <= min(KKT_PASS, DIMACS_1E6_PASS)` on every summary table row, checks all 60 third-party rows for monotonic `PASS` consistency, synchronizes Cold/Warm geomeans (`1.36×` / `1.30×`) across all documents with `0.00×` drift, and rejects stale terms and path leaks.
