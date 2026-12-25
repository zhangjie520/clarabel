# Independent KKT, DIMACS & Cone Certificate Specification (`v0.8.0`)

To eliminate self-verification bias and ambiguity between raw (unscaled) and normalized residuals, all third-party and `GenPowerCone` benchmark certifications in [`THIRD_PARTY_BENCHMARKS.md`](./THIRD_PARTY_BENCHMARKS.md) and [`FUZZ_VERIFICATION.md`](./FUZZ_VERIFICATION.md) are audited by an **independently runnable author-written Python/NumPy/SciPy verifier** ([`scripts/external_kkt_verifier.py`](./scripts/external_kkt_verifier.py)) that imports **zero MoonBit code** and **zero `clarabel` solver code**.

The verifier independently parses unmodified `.mps`, `.qps`/`.SIF`, `.dat-s`, or `.json` files into standard conic form `(P, q, A, b, K)` using `scipy.sparse.csc_matrix`, loads only the raw `(x, s, z, status)` output vectors emitted by the solver under test, and reports three distinct metrics side by side: **Raw unscaled KKT**, **Standard Clarabel/MOSEK relative (`max_rel`)**, and **Standard DIMACS / Mittelmann 2-norm (`dimacs_rel`)**.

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

### B. Standard Clarabel / MOSEK Relative Measures (`max_rel` — No Custom Denominator Terms)

$$
\begin{aligned}
r_p^{\text{rel}} &= \frac{r_p^{\text{raw}}}{\max\!\left(1,\; \|b\|_\infty,\; \|Ax\|_\infty,\; \|s\|_\infty\right)} \\
r_d^{\text{rel}} &= \frac{r_d^{\text{raw}}}{\max\!\left(1,\; \|q\|_\infty,\; \|Px\|_\infty,\; \|A^T z\|_\infty\right)} \\
g^{\text{rel}} &= \frac{g^{\text{raw}}}{\max\!\left(1,\; |p^*|,\; |d^*|\right)}, \qquad
c^{\text{rel}} = \frac{c^{\text{raw}}}{\max\!\left(1,\; |p^*|,\; |d^*|,\; \|s\|_\infty,\; \|z\|_\infty\right)} \\
v_P^{\text{rel}} &= \frac{v_P^{\text{raw}}}{\max(1,\; \|s\|_\infty)}, \qquad
v_D^{\text{rel}} = \frac{v_D^{\text{raw}}}{\max(1,\; \|z\|_\infty)} \\
\mathrm{max\_rel} &= \max\!\left(r_p^{\text{rel}},\; r_d^{\text{rel}},\; g^{\text{rel}},\; c^{\text{rel}},\; v_P^{\text{rel}},\; v_D^{\text{rel}}\right)
\end{aligned}
$$

### C. Standard DIMACS / Mittelmann 2-Norm Error Measures (`dimacs_rel`)

Alongside `max_rel`, every benchmark row reports the 6 standard DIMACS / Mittelmann 2-norm measures:

$$
\begin{aligned}
\text{err}_1 &= \frac{\|Ax + s - b\|_2}{1 + \|b\|_\infty}, \qquad
\text{err}_2 = \frac{v_P^{\text{raw}}}{1 + \|b\|_\infty}, \qquad
\text{err}_3 = \frac{\|Px + q + A^T z\|_2}{1 + \|q\|_\infty} \\
\text{err}_4 &= \frac{v_D^{\text{raw}}}{1 + \|q\|_\infty}, \qquad
\text{err}_5 = \frac{|p^* - d^*|}{1 + |p^*| + |d^*|}, \qquad
\text{err}_6 = \frac{|s^T z|}{1 + |p^*| + |d^*|} \\
\mathrm{dimacs\_rel} &= \max(\text{err}_1, \text{err}_2, \text{err}_3, \text{err}_4, \text{err}_5, \text{err}_6)
\end{aligned}
$$

> **Transparency note**: In `v0.8.0`, the custom `‖A‖_max‖z‖∞` term from `v0.7.0` was removed from `r_d_rel` so `max_rel` matches the exact textbook Clarabel / MOSEK denominator used in `Clarabel.rs` and our embedded `diagnostics.mbt`. Both `Clarabel max_rel` and `DIMACS 2-norm` are printed side by side in every table of [`THIRD_PARTY_BENCHMARKS.md`](./THIRD_PARTY_BENCHMARKS.md).

---

## 2. Monotonic External Certification Verdicts (`Ext Cert`)

Every optimal-candidate row in [`THIRD_PARTY_BENCHMARKS.md`](./THIRD_PARTY_BENCHMARKS.md) and [`FUZZ_VERIFICATION.md`](./FUZZ_VERIFICATION.md) is assigned one of the mutually exclusive verdicts below purely from the verifier's output:

| Verdict | Exact Predicate | Meaning |
| :--- | :--- | :--- |
| **`PASS`** | `status == "Solved"` **AND** all vectors finite **AND** `‖x‖∞ < 1e9` **AND** `max_rel <= 1e-6` **AND** `max(v_P_raw, v_D_raw) <= 1e-6` | Independently verified bounded primal-dual optimum within `1e-6` standard Clarabel relative KKT & cone accuracy |
| **`REDUCED`** | `status ∈ {"Solved", "AlmostSolved"}` **AND** finite **AND** `‖x‖∞ < 1e9` **AND** `1e-6 < max_rel <= 1e-4` (or `status == "AlmostSolved"` with `max_rel <= 1e-3`) | Bounded solution converging only to reduced tolerances (e.g., ill-conditioned `hinf10` or `truss2`/`6`/`7` with `r_d_raw ~ 1e-6`) |
| **`UNATT_INF`** | `‖x‖∞ >= 1e9` (diverging primal iterate approaching an unattained infimum, e.g., SDPLIB `hinf12` with `‖x‖∞ ~ 10^{12}`) | Explicitly rejected as **NOT** a certified `Solved` optimum even if internal IPM relative tolerances trigger `Solved` |
| **`MEM_LIMIT`** | Solver returns structured `SolverError::BadInputData` because post-chordal PSD block dimension exceeds the safe dense `Hs` cap (`dim > 256`, guarding 32-bit `Int` overflow & multi-GB dense allocation, e.g., `theta6`, `maxG51`) | Clean error exit with zero panic / zero crash |
| **`TIMEOUT`** | Exceeds OS-enforced per-file wall-clock cap (`30.0 s` in Suite D, e.g., `arch0`) | Explicit timeout — never omitted or hidden |
| **`FAIL`** | Any other case (non-finite values, `max_rel > 1e-4` on `Solved`, cone violation `> 1e-6` on `Solved`, `InsufficientProgress`, or solver panic) | Verification failure / stall / crash |

### Farkas Infeasibility Verdicts (Infeasible / Unbounded Problems)

- **`PrimalInfeasible` `PASS`**: $b^T z < 0$, $\|A^T z\|_\infty / (-b^T z) \le 10^{-6}$, and $d_\infty(z, \mathcal{K}^*) / \max(1, \|z\|_\infty) \le 10^{-6}$.
- **`DualInfeasible` `PASS`**: $q^T x < 0$, $\max(\|Px\|_\infty, \|Ax + s\|_\infty) / (-q^T x) \le 10^{-6}$, and $d_\infty(s, \mathcal{K}) / \max(1, \|s\|_\infty) \le 10^{-6}$.

---

## 3. Automated Monotonicity Enforcement in CI

[`scripts/check_docs_consistency.py`](./scripts/check_docs_consistency.py) parses every benchmark row of [`THIRD_PARTY_BENCHMARKS.md`](./THIRD_PARTY_BENCHMARKS.md) during CI and **fails the build** if any row labeled `PASS` has `Clarabel max_rel > 1e-6` or non-`Solved` status, or if `UNATT_INF`/`TIMEOUT`/`MEM_LIMIT` is misrepresented as `PASS`.
