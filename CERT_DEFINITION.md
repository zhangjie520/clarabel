# Independent KKT, DIMACS & Farkas Certificate Specification (`v0.9.0`)

To eliminate self-verification bias and ambiguity between raw (unscaled) and normalized residuals, all third-party and `GenPowerCone` benchmark certifications in [`THIRD_PARTY_BENCHMARKS.md`](./THIRD_PARTY_BENCHMARKS.md) and [`FUZZ_VERIFICATION.md`](./FUZZ_VERIFICATION.md) are audited by an **independently runnable author-written Python/NumPy/SciPy verifier** ([`scripts/external_kkt_verifier.py`](./scripts/external_kkt_verifier.py)) that imports **zero MoonBit code** and **zero `clarabel` solver code**.

The verifier independently parses unmodified `.mps`, `.qps`/`.SIF`, `.dat-s`, or `.json` files into standard conic form $(P, q, A, b, \mathcal{K})$ using `scipy.sparse.csc_matrix`, loads only the raw $(x, s, z, \text{status})$ vectors emitted by the solver under test, and reports three metrics side by side: **Raw unscaled KKT**, **Clarabel-style normalized (`max_rel`)**, and **Standard DIMACS / Mittelmann 2-norm (`dimacs_rel`)** — together with explicit boolean columns **`KKT_PASS`**, **`DIMACS_1E6_PASS`**, and **`BOTH_PASS`**.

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
$d_\infty(v, \mathbb{S}_+^{d}) = \max(0, -\lambda_{\min}(\operatorname{mat}(v)))$. For `GenPowerConeT(alpha, dim2)`, primal and dual cone distances use exact $\ell_\infty$/$\ell_2$ membership evaluation against $\prod u_i^{\alpha_i} \ge \|w\|_2$ and $\prod (u_i/\alpha_i)^{\alpha_i} \ge \|w\|_2$.

### B. Clarabel-Style Normalized Relative Measures (`max_rel`)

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

Alongside `max_rel`, every benchmark reports all 6 standard DIMACS / Mittelmann 2-norm measures:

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

---

## 2. Unified-Scale Farkas Infeasibility Certificates (`v0.9.0` Hardening)

Prior to `v0.9.0`, checking dual cone distance via $d_\infty(z, \mathcal{K}^*) / \max(1, \|z\|_\infty) \le \varepsilon$ while normalizing stationarity by $\delta = -b^T z$ allowed a scale-mismatch attack: for the **feasible** 1D LP $A = [0], b = [1], \mathcal{K} = \mathbb{R}_+$, passing a tiny invalid ray $z = -10^{-8}$ gives $-b^T z = 10^{-8} > 0$, $\|A^T z\|_\infty / \delta = 0$, and $d_\infty(z, \mathbb{R}_+) / \max(1, |z|) = 10^{-8} \le 10^{-6}$, falsely certifying an infeasible ray!

In `v0.9.0`, **both** [`scripts/external_kkt_verifier.py`](./scripts/external_kkt_verifier.py) and our embedded MoonBit verifier [`diagnostics.mbt`](./diagnostics.mbt) enforce **strict unified-scale Farkas normalization** (every residual and cone distance is evaluated on the **same** unit-normalized ray):

- **`PrimalInfeasible` `PASS`**:
  1. Require $z$ finite and $\delta = -b^T z \ge 10^{-300}$ (else reject as `FAIL`).
  2. Normalize $\hat{z} = z / \delta$ so that $b^T \hat{z} = -1$ identically.
  3. Require **both** $\|A^T \hat{z}\|_\infty \le \varepsilon$ **and** $d_\infty(\hat{z}, \mathcal{K}^*) \le \varepsilon$ (default $\varepsilon = 10^{-6}$).
  *(On the 1D counterexample above, $\hat{z} = -1$, so $d_\infty(\hat{z}, \mathbb{R}_+) = 1.0 \gg 10^{-6}$ — rejected immediately!)*

- **`DualInfeasible` `PASS`**:
  1. Require $(x, s)$ finite and $\delta = -q^T x \ge 10^{-300}$ (else reject as `FAIL`).
  2. Normalize $(\hat{x}, \hat{s}) = (x, s) / \delta$ so that $q^T \hat{x} = -1$ identically.
  3. Require $\|P \hat{x}\|_\infty \le \varepsilon$, $\|A \hat{x} + \hat{s}\|_\infty \le \varepsilon$, **and** $d_\infty(\hat{s}, \mathcal{K}) \le \varepsilon$ (default $\varepsilon = 10^{-6}$).

---

## 3. Strictly Mutually Exclusive Priority Verdicts (`Ext Cert`)

For bounded-optimum candidates, verdicts are evaluated **strictly in the priority order below** so no boundary ambiguity can ever arise between `PASS`, `REDUCED`, `LARGE_SCALE_UNVERIFIED`, and `FAIL`:

| Priority | Verdict | Exact Predicate | Meaning |
| :-: | :--- | :--- | :--- |
| **1** | **`FAIL`** | Any entry of $x, s, z, p^*, d^*$ is `NaN`/`Inf`, OR solver panicked / crashed, OR `status ∉ {"Solved", "AlmostSolved"}` | Hard failure / non-finite / stall |
| **2** | **`LARGE_SCALE_UNVERIFIED`** | $\|x\|_\infty \ge 10^9$ *(renamed from `UNATT_INF` in `v0.9.0`)* | Iterate exceeds finite-precision raw-residual verification scale (e.g., SDPLIB `hinf12` with $\|x\|_\infty \sim 10^{12}$, known in the SDPLIB literature as an unattained infimum; also cleanly isolates genuinely large-scale bounded optima like $\min (x - 10^{10})^2$ without falsely asserting mathematical unattainability) |
| **3** | **`PASS`** | `status == "Solved"` **AND** `max_rel <= 1e-6` **AND** $\max(v_P^{\text{raw}}, v_D^{\text{raw}}) \le 10^{-6}$ | Certified bounded primal-dual optimum within `1e-6` Clarabel-style normalized KKT & raw cone membership (`KKT_PASS = true`; tables also separately report `DIMACS_1E6_PASS` = `PASS` ∧ `dimacs_rel <= 1e-6` and `BOTH_PASS`) |
| **4** | **`REDUCED`** | $\max(v_P^{\text{raw}}, v_D^{\text{raw}}) \le 10^{-4}$ **AND** ((`status == "Solved"` ∧ `1e-6 < max_rel <= 1e-4`) **OR** (`status == "AlmostSolved"` ∧ `max_rel <= 1e-3`)) | Bounded solution converging only to reduced tolerances with bounded raw cone distance $\le 10^{-4}$ |
| **5** | **`FAIL`** | Any remaining case (e.g., `max_rel > 1e-4` on `Solved`, `max_rel > 1e-3` on `AlmostSolved`, or raw cone violation $> 10^{-4}$) | Accuracy or cone feasibility failure |

Non-convergence operational verdicts (reported explicitly, never hidden):
- **`SIZE_GUARD`** *(renamed from `MEM_LIMIT` in `v0.9.0`)*: Structured `SolverError::BadInputData` returned when a post-chordal PSD block exceeds our dense single-block capability boundary (`dim > 256`; not an OS OOM — guards 32-bit `Int` overflow in dense `svec × svec` workspaces).
- **`TIMEOUT`**: Exceeds OS-enforced per-file wall-clock cap (`30.0 s` in Suite D).

---

## 4. Adversarial Verifier Self-Test Suite & CI Enforcement

1. **122-Case Adversarial Verifier Attack Suite ([`scripts/test_verifier_adversarial.py`](./scripts/test_verifier_adversarial.py), wired into `scripts/verify.sh` & CI)**:
   - Attacks the verifier with **122 forged / corrupted certificates**, including the exact 1D feasible LP fake Farkas ray ($A=[0], b=[1], z=-10^{-8}$), 25 scale-manipulated fake Farkas rays across all 7 cones, `DualInfeasible` scale attacks with nonzero $Px$, tiny negative PSD eigenvalues ($-2\times 10^{-6}$), perturbed `GenPowerCone` violations, `NaN`/`Inf`, `AlmostSolved` masquerading as `PASS`, and `min (x - 10^{10})^2` (`LARGE_SCALE_UNVERIFIED`).
   - Verified result: **`0 / 122` false `PASS`** + **`18 / 18` scale-invariance & priority-boundary assertions PASS** (plus matching MoonBit unit test `diagnostics_adversarial_farkas_scale_attack_rejected` in [`diagnostics_test.mbt`](./diagnostics_test.mbt)).
2. **Automated Monotonicity & Cross-Doc Drift Gate ([`scripts/check_docs_consistency.py`](./scripts/check_docs_consistency.py))**:
   - Runs on every CI build across Linux, macOS, and Windows; mechanically parses all 60 third-party rows, asserts `PASS` monotonicity, verifies Cold/Warm geomeans match across all documents with `0.00×` drift, and rejects stale terminology (`UNATT_INF`, `MEM_LIMIT`, `120fps`, `immune to`) and private path leaks.
