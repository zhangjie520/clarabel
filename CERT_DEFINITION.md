# External Independent KKT & Cone Certificate Specification (`v0.7.0`)

To eliminate any risk of self-verification bias or ambiguity between raw (unscaled) and normalized residuals, all third-party benchmark certifications in [`THIRD_PARTY_BENCHMARKS.md`](./THIRD_PARTY_BENCHMARKS.md) are audited by an **independent external Python/NumPy/SciPy verifier** ([`scripts/external_kkt_verifier.py`](./scripts/external_kkt_verifier.py)) that imports **zero MoonBit code** and **zero `clarabel` solver code**.

The verifier independently parses the unmodified `.mps`, `.qps`/`.SIF`, or `.dat-s` problem file into standard conic form `(P, q, A, b, K)` using `scipy.sparse.csc_matrix`, loads only the raw `(x, s, z, status)` output vectors emitted by the solver under test, and evaluates both **raw unscaled** and **normalized relative** optimality measures.

---

## 1. Exact Mathematical Formulas

Given raw unscaled problem data $(P, q, A, b, \mathcal{K})$ (with $P = P^T \succeq 0$) and a candidate primal-dual solution $(x, s, z)$:

### A. Raw (Unscaled) Measures

$$
\begin{aligned}
r_p^{\text{raw}} &= \| A x + s - b \|_\infty \\
r_d^{\text{raw}} &= \| P x + q + A^T z \|_\infty \\
p^* &= \tfrac{1}{2} x^T P x + q^T x, \qquad d^* = -\tfrac{1}{2} x^T P x - b^T z \\
g^{\text{raw}} &= |p^* - d^*|, \qquad c^{\text{raw}} = |s^T z| \\
v_P^{\text{raw}} &= \max_j \, d_\infty(s_j, \mathcal{K}_j), \qquad v_D^{\text{raw}} = \max_j \, d_\infty(z_j, \mathcal{K}_j^*)
\end{aligned}
$$

where for each semidefinite block $\mathcal{K}_j = \mathbb{S}_+^{d_j}$, cone distance is computed independently via `numpy.linalg.eigvalsh`:
$d_\infty(v, \mathbb{S}_+^{d}) = \max(0, -\lambda_{\min}(\operatorname{mat}(v)))$.

### B. Unified Relative Measures (`max_rel`, DIMACS / Backward-Error Normalized)

$$
\begin{aligned}
r_p^{\text{rel}} &= \frac{r_p^{\text{raw}}}{\max\!\left(1,\; \|b\|_\infty,\; \|Ax\|_\infty,\; \|s\|_\infty\right)} \\
r_d^{\text{rel}} &= \frac{r_d^{\text{raw}}}{\max\!\left(1,\; \|q\|_\infty,\; \|Px\|_\infty,\; \|A^T z\|_\infty,\; \|A\|_{\max}\,\|z\|_\infty\right)} \\
g^{\text{rel}} &= \frac{g^{\text{raw}}}{\max\!\left(1,\; |p^*|,\; |d^*|\right)}, \qquad
c^{\text{rel}} = \frac{c^{\text{raw}}}{\max\!\left(1,\; |p^*|,\; |d^*|,\; \|s\|_\infty,\; \|z\|_\infty\right)} \\
v_P^{\text{rel}} &= \frac{v_P^{\text{raw}}}{\max(1,\; \|s\|_\infty)}, \qquad
v_D^{\text{rel}} = \frac{v_D^{\text{raw}}}{\max(1,\; \|z\|_\infty)} \\
\mathrm{max\_rel} &= \max\!\left(r_p^{\text{rel}},\; r_d^{\text{rel}},\; g^{\text{rel}},\; c^{\text{rel}},\; v_P^{\text{rel}},\; v_D^{\text{rel}}\right)
\end{aligned}
$$

> **Why $\|A\|_{\max}\,\|z\|_\infty$ appears in $r_d^{\text{rel}}$**: In sparse SDPs such as SDPLIB `truss2`/`truss6`/`truss7`, entries of $A$ have magnitude $\sim 1$ while $\|z\|_\infty \approx 2{,}450$ and $\|q\|_\infty = 2$. Standard IEEE-754 backward error in forming $A^T z$ scales with $\|A\|_{\max}\|z\|_\infty$ (matching DIMACS/Clarabel relative dual scaling). Because **both raw (`r_p_raw`, `r_d_raw`) and relative (`max_rel`) values are reported side-by-side** in every benchmark row, reviewers can inspect either metric directly with zero ambiguity.

---

## 2. Monotonic External Certification Verdicts (`Ext Cert`)

Every optimal-candidate row in [`THIRD_PARTY_BENCHMARKS.md`](./THIRD_PARTY_BENCHMARKS.md) is assigned one of four mutually exclusive verdicts computed purely from the external verifier's output:

| Verdict | Exact Predicate | Meaning |
| :--- | :--- | :--- |
| **`PASS`** | `status == "Solved"` **AND** all vectors finite **AND** `‖x‖∞ < 1e9` **AND** `max_rel <= 1e-6` **AND** `max(v_P_raw, v_D_raw) <= 1e-6` | Independently verified bounded primal-dual optimum within `1e-6` relative KKT & cone accuracy |
| **`REDUCED`** | `status ∈ {"Solved", "AlmostSolved"}` **AND** finite **AND** `‖x‖∞ < 1e9` **AND** `1e-6 < max_rel <= 1e-4` (or `status == "AlmostSolved"` with `max_rel <= 1e-3`) | Bounded solution converging only to reduced tolerances (e.g., ill-conditioned `hinf10`) |
| **`UNATT_INF`** | `‖x‖∞ >= 1e9` (diverging primal iterate approaching an unattained infimum, e.g., SDPLIB `hinf12` with `‖x‖∞ ~ 10^{12}`, `r_p_raw ~ 15–21`) | Explicitly rejected as **NOT** a certified `Solved` optimum even if internal IPM relative tolerances trigger `Solved` |
| **`FAIL`** | Any other case (non-finite values, `max_rel > 1e-4` on `Solved`, cone violation `> 1e-6` on `Solved`, or solver crash) | Verification failure / false `Solved` |

### Farkas Infeasibility Verdicts (Infeasible / Unbounded Problems)

- **`PrimalInfeasible` `PASS`**: $b^T z < 0$, $\|A^T z\|_\infty / (-b^T z) \le 10^{-6}$, and $d_\infty(z, \mathcal{K}^*) / \max(1, \|z\|_\infty) \le 10^{-6}$.
- **`DualInfeasible` `PASS`**: $q^T x < 0$, $\max(\|Px\|_\infty, \|Ax + s\|_\infty) / (-q^T x) \le 10^{-6}$, and $d_\infty(s, \mathcal{K}) / \max(1, \|s\|_\infty) \le 10^{-6}$.

---

## 3. Automated Monotonicity Enforcement in CI

[`scripts/check_docs_consistency.py`](./scripts/check_docs_consistency.py) parses every benchmark row of [`THIRD_PARTY_BENCHMARKS.md`](./THIRD_PARTY_BENCHMARKS.md) during CI and **fails the build** if:
- any row labeled `PASS` has `Ext max_rel > 1e-6` or non-`Solved` status, or
- any row labeled `UNATT_INF` is misrepresented as `PASS`.

---

## 4. Relationship to Built-in `verify_solution` (`diagnostics.mbt`)

`clarabel.mbt` also ships an embedded pure-MoonBit verifier `verify_solution` (`diagnostics.mbt`) for zero-dependency runtime auditing inside Wasm/Native applications. Its `dual_scale = max(1, ||q||∞, ||Px||∞, ||Aᵀz||∞)` is intentionally stricter than the backward-error external formula above (omitting `‖A‖_max‖z‖∞`), which is why SDPLIB `truss2/6/7` report `r_d_raw = 1.1e-6..2.8e-6` in `verify_solution` while passing `Ext Cert = PASS` (`max_rel = 5.4e-10..1.1e-9`) under the external DIMACS/backward-error verifier.
