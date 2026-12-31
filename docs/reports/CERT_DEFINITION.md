# Independent KKT, DIMACS, Componentwise & Numerical Farkas Certificate Specification (`v0.13.0`)

All real-world third-party (`48` Core + `12` Hard + `18` Pre-Registered Unseen), `GenPowerCone`, and Pre-Registered Blind 100 certifications in [`THIRD_PARTY_BENCHMARKS.md`](./THIRD_PARTY_BENCHMARKS.md), [`PREREGISTRATION_UNSEEN_18.md`](./PREREGISTRATION_UNSEEN_18.md), [`FUZZ_VERIFICATION.md`](./FUZZ_VERIFICATION.md), and [`PREREGISTRATION_BLIND_100.md`](./PREREGISTRATION_BLIND_100.md) are audited by an **independently runnable Python/NumPy/SciPy verifier** ([`scripts/external_kkt_verifier.py`](../../scripts/external_kkt_verifier.py)) that imports **zero MoonBit code** and **zero `clarabel` solver code**, mirrored in [`diagnostics.mbt`](../../diagnostics.mbt) (`verify_solution`) and accessible via [`cmd/judge_bench`](../../cmd/judge_bench) and [`scripts/judge_audit.py`](../../scripts/judge_audit.py).

> **Scope of Certification**: Every predicate below is a **finite-precision IEEE-754 `f64` numerical verification check (`NUMERICALLY_VERIFIED`)** under explicit tolerances ($\varepsilon = 10^{-6}$ primary, plus $10^{-8}$ strict `CERT_1E8`), **not** an unconditional exact-arithmetic formal proof.

---

## 1. Exact Mathematical Formulas & Per-Cone Violation Metrics

Given raw unscaled problem data $(P, q, A, b, \mathcal{K})$ (with $P = P^T \succeq 0$) and a candidate primal-dual solution $(x, s, z)$:

### A. Explicit Per-Cone Membership Violation Metric $v_{\mathcal{K}_j}(v)$

| Cone $\mathcal{K}_j$ | Primal Violation $v_P(s_j)$ | Dual Violation $v_D(z_j)$ | Metric Definition |
| :--- | :--- | :--- | :--- |
| **`ZeroConeT(d)`** | $\|s_j\|_\infty$ | $0$ (if finite) | Coordinate $\ell_\infty$ distance |
| **`NonnegativeConeT(d)`** | $\max(0, -\min_i s_{j,i})$ | $\max(0, -\min_i z_{j,i})$ | Coordinate $\ell_\infty$ distance |
| **`SecondOrderConeT(d)`** | $\max(0, \|s_{j,1:}\|_2 - s_{j,0})$ | $\max(0, \|z_{j,1:}\|_2 - z_{j,0})$ | Defining inequality residual (equals $\sqrt{2} \times$ Euclidean distance when $\|u\|_2 > |t|$; equals Euclidean distance when $t < -\|u\|_2$) |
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

### E. Componentwise Backward Error (`eta_p`, `eta_d`, `v0.11.0+`)

Global $\ell_\infty$ and $\ell_2$ denominators allow a single large coordinate to mask a 100% violation on a small coordinate — e.g., **Counterexample B**: $A = I_2, b = (10^8, 1)^T, \mathcal{K}=\{0\}^2$, candidate $x = (10^8, 0)^T$ violates $x_2 = 1$ by 100%, yet yields $r_p^{\text{rel}} = 10^{-8}$ and $\text{err}_1 \approx 10^{-8}$ (`BOTH_1E6 = True`).

Both verifiers additionally compute **per-row / per-column componentwise backward errors** and localize the worst constraint/variable:
$$
\eta_p = \max_i \frac{|(Ax + s - b)_i|}{\max\!\bigl(1,\; (|A||x|)_i + |s_i| + |b_i|\bigr)}, \qquad
\eta_d = \max_j \frac{|(Px + q + A^T z)_j|}{\max\!\bigl(1,\; (|P||x|)_j + |q_j| + (|A|^T |z|)_j\bigr)}
$$
along with `worst_primal_row`, `worst_dual_col`, `COMPONENTWISE_1E6`, and `STRICT_1E6 = BOTH_1E6 ∧ COMPONENTWISE_1E6` (immediately rejecting Counterexample B with $\eta_p = 1.0$ at row `1`).

---

## 2. Multi-Coordinate, Data-Scale & Projected-Cone-Invariant Farkas Verification (`v0.13.0`)

Successive adversarial red-team reviews exposed six distinct families of finite-precision Farkas attacks:
1. **Ray-scale attack**: Feasible LP $0x + s = 1,\, s \ge 0$, fake ray $z = -10^{-8}$ fools unnormalized checks.
2. **1D Data-scale attack**: Feasible LP $1x + s = 10^8,\, s \in \{0\}$, fake ray $z = -10^{-8}$ gives $\delta = -b^T z = 1$ and fools unit-margin checks alone.
3. **Multi-coordinate redundant-row scale pollution (Counterexample A)**: Feasible LP $A = \begin{bmatrix}1 \\ 0\end{bmatrix}, b = \begin{bmatrix}10^8 \\ 0\end{bmatrix}, \mathcal{K}=\{0\}^2$ with fake ray $z = \begin{bmatrix}-10^{-8} \\ 1\end{bmatrix}$ inflates $\|z\|_\infty = 1$ via padding row $z_2 = 1$.
4. **Intra-`Nonneg`-block projected-margin destruction (Counterexample C, `v0.12.0`)**: Feasible LP $A = [0, 1, -1]^T, b = [10^9, 0, 0]^T, \mathcal{K} = \mathbb{R}_+^3$ with fake ray $z = (-10^{-9}, 1, 1)^T$ gives $\delta = 1$, $A^T z = 0$, and $d_\infty(z, \mathbb{R}_+^3) / \|z\|_\infty = 10^{-9} \le 10^{-6}$ inside the grouped `NonnegativeConeT(3)` block, yet projecting $z \mapsto z_+ = (0, 1, 1)^T$ destroys 100% of the Farkas margin ($-b^T z_+ = 0$) — and splitting `NonnegativeConeT(3)` into $3 \times \text{NonnegativeConeT}(1)$ previously changed the verdict!
5. **$A$-weighted negative-`Nonneg` stationarity cancellation (Counterexample D, `v0.12.0`)**: Feasible LP $A = [10^9, 1]^T, b = [0, -1]^T, \mathcal{K} = \mathbb{R}_+^2$ ($x = -1$ is feasible) with fake ray $z = (-10^{-9}, 1)^T$ gives $-b^T z = 1$, $A^T z = 0$, and zero margin loss, yet projecting $z \mapsto z_+ = (0, 1)^T$ breaks stationarity ($A^T z_+ = 1 \ne 0$).
6. **Large-weight SOC & PSD projected stationarity cancellation (Counterexample E, `v0.13.0`)**: On feasible SOC/PSD problems with large column weights $M = 2^{24}$, an infeasible ray carrying a $O(1/M)$ negative cone defect satisfies $\|A^T z\|_\infty = 0$ before projection yet violates stationarity ($A^T \Pi_{\mathcal{K}^*}(z) \ne 0$) after exact Euclidean projection onto $\mathcal{K}^*$.

In `v0.13.0`, **both** [`scripts/external_kkt_verifier.py`](../../scripts/external_kkt_verifier.py) and [`diagnostics.mbt`](../../diagnostics.mbt) enforce **all five checks simultaneously with exact Euclidean projection $\Pi_{\mathcal{K}^*}$ / $\Pi_{\mathcal{K}}$ on `Nonneg`, `SecondOrder`, and `PSDTriangle` cones** (with conservative `UNVERIFIED` / `FAIL` fallback on nonsymmetric `Exp`/`Power`/`GenPower` cone defects), guaranteeing **100% invariance to splitting `NonnegativeConeT(d)` into `d × NonnegativeConeT(1)`**:

- **`PrimalInfeasible` (`PRIMAL_RAY_PASS`, `NUMERICALLY_VERIFIED`)**:
  1. Require $z$ finite, $\|z\|_\infty \ge 10^{-300}$, and $\delta = -b^T z \ge 10^{-300}$; set $\hat{z} = z / \delta$ ($b^T \hat{z} = -1$).
  2. **Unit-margin check**: $\|A^T \hat{z}\|_\infty \le \varepsilon$ **AND** $v_D(\hat{z}) \le \varepsilon$.
  3. **Active-support global ray-relative check**: restricting to rows with $\max(|b_i|, \|A_i\|_\infty) > 0$, enforce $\|A^T z\|_\infty / (\|A\|_{\max} \|z_{\text{active}}\|_\infty) \le \varepsilon$ and $v_D(z) / \|z\|_\infty \le \varepsilon$.
  4. **Margin-bearing column-wise relative cancellation & irreducible-block check**:
     - For every column $j$ with $c_j = (|A|^T |z|)_j > 0$ touching rows carrying $> \varepsilon \delta$ margin, enforce $|(A^T z)_j| / c_j \le \varepsilon$ *(rejects Counterexample A with $\rho_0 = 1.0$)*;
     - For every non-`Nonneg`, non-`Zero` irreducible cone block $k$ with $\|z_{(k)}\|_\infty > 0$ carrying $> \varepsilon\delta$ margin or $\|z_{(k)}\|_\infty > 10^{-10}\|z\|_\infty$, enforce $v_D(z_{(k)}) / \|z_{(k)}\|_\infty \le \varepsilon$.
  5. **Projected-margin preservation & exact Euclidean-projected stationarity (`v0.13.0`, split-cone + SOC/PSD invariant)**:
     - Form $z_{\text{proj}} = \Pi_{\mathcal{K}^*}(z)$ via exact Euclidean projection on `Nonneg` ($z_i \mapsto \max(0, z_i)$), `SecondOrder`, and `PSDTriangle` (spectral clamping of negative eigenvalues; nonsymmetric cones with non-zero defect are conservatively rejected), and require both $\text{margin\_loss} / \delta \le \varepsilon$ *(rejects Counterexample C identically whether grouped or split)* and $\|A^T z_{\text{proj}}\|_\infty / \delta \le \varepsilon$ plus margin-bearing column-wise $|(A^T z_{\text{proj}})_j| / (|A|^T |z_{\text{proj}}|)_j \le \varepsilon$ *(rejects Counterexamples D & E while admitting genuine rays with $10^{-14}$ IPM dust identically whether grouped or split)*.

- **`DualInfeasible` (`DUAL_RAY_PASS`, `NUMERICALLY_VERIFIED`)**:
  1. Require $(x, s)$ finite, $\|x\|_\infty \ge 10^{-300}$, and $\delta = -q^T x \ge 10^{-300}$; set $(\hat{x}, \hat{s}) = (x, s) / \delta$ ($q^T \hat{x} = -1$).
  2. **Unit-margin check**: $\|P \hat{x}\|_\infty \le \varepsilon$, $\|A \hat{x} + \hat{s}\|_\infty \le \varepsilon$, **AND** $v_P(\hat{s}) \le \varepsilon$.
  3. **Global ray-relative check**: $v_P(s) / \|s\|_\infty \le \varepsilon$, $\|P x\|_\infty / (\|P\|_{\max}\|x\|_\infty) \le \varepsilon$, and $\|Ax + s\|_\infty / \max(\|A\|_{\max}\|x\|_\infty, \|s\|_\infty) \le \varepsilon$.
  4. **Margin-bearing row-wise cancellation & irreducible-block check**: symmetrically enforce $|(Px)_i| / (|P||x|)_i \le \varepsilon$, $|(Ax+s)_i| / ((|A||x|)_i + |s_i|) \le \varepsilon$, and irreducible-block $v_P(s_{(k)}) / \|s_{(k)}\|_\infty \le \varepsilon$.
  5. **Exact Euclidean-projected primal-ray feasibility (`v0.13.0`, split-cone + SOC/PSD invariant)**: forming $s_{\text{proj}} = \Pi_{\mathcal{K}}(s)$ via exact Euclidean projection on `Nonneg`, `SecondOrder`, and `PSDTriangle` cones, enforce $\|A x + s_{\text{proj}}\|_\infty / \delta \le \varepsilon$ and margin-bearing row-wise $|(Ax + s_{\text{proj}})_i| / ((|A||x|)_i + |s_{\text{proj},i}|) \le \varepsilon$ *(rejects intra-`Nonneg`, SOC, and PSD dual-ray attacks identically whether grouped or split)*.

---

## 3. Unified Canonical Boolean Predicates & Non-Contradictory Status Routing (`v0.13.0`)

### A. Four Canonical Bounded-Optimum Strictness Tiers (Used Consistently Across All Docs)

For bounded-optimum candidates (`valid_bounded`: all entries of $x, s, z, p^*, d^*$ finite, `status == "Solved"`, $\|x\|_\infty < 10^9$, and $\max(v_P^{\text{raw}}, v_D^{\text{raw}}) \le 10^{-6}$):

```text
KKT_1E6                = valid_bounded  AND  (max_rel          <= 1e-6)   // primary Clarabel-style KKT pass
DIMACS_1E6             = valid_bounded  AND  (dimacs_rel       <= 1e-6)   // independent of KKT_1E6
BOTH_1E6               = KKT_1E6        AND  DIMACS_1E6                   // simultaneous KKT + DIMACS at 1e-6
COMPONENTWISE_1E6      = valid_bounded  AND  (max(eta_p,eta_d) <= 1e-6)   // blocks cross-coordinate masking
STRICT_1E6             = BOTH_1E6       AND  COMPONENTWISE_1E6            // all 3 residual families <= 1e-6
DIMACS_1E8             = valid_bounded  AND  (dimacs_rel       <= 1e-8)   // industry 1e-8 DIMACS level
CERT_1E8               = STRICT_1E6     AND  DIMACS_1E8                   // strictest tier: STRICT_1E6 + 1e-8 DIMACS
```

By construction, $\text{count}(\texttt{CERT\_1E8}) \le \text{count}(\texttt{STRICT\_1E6}) \le \text{count}(\texttt{BOTH\_1E6}) \le \min(\text{count}(\texttt{KKT\_1E6}), \text{count}(\texttt{DIMACS\_1E6}))$.

### B. Exact Status Dispatch & Mutually Exclusive Verdict Priority

Every candidate is routed strictly in order (eliminating all ambiguity between infeasible ray statuses and bounded optimal statuses):

| Step | Condition / Status Branch | Resulting Verdict |
| :-: | :--- | :--- |
| **1** | Any `NaN`/`Inf` in $(x, s, z)$ or solver crash/panic | **`FAIL`** |
| **2** | `status ∈ {"PrimalInfeasible", "AlmostPrimalInfeasible"}` | Route to **§2 Primal Farkas Check**: `PASS` (`PrimalInfeasible` ∧ `max_rel ≤ 1e-6`), `REDUCED` (`≤ 1e-4`), else `FAIL` |
| **3** | `status ∈ {"DualInfeasible", "AlmostDualInfeasible"}` | Route to **§2 Dual Farkas Check**: `PASS` (`DualInfeasible` ∧ `max_rel ≤ 1e-6`), `REDUCED` (`≤ 1e-4`), else `FAIL` |
| **4** | `status ∉ {"Solved", "AlmostSolved"}` | **`FAIL`** (e.g., `MaxIterations`, `InsufficientProgress`, `NumericalError`) |
| **5** | Bounded branch: $\|x\|_\infty \ge 10^9$ | **`LARGE_SCALE_UNVERIFIED`** (exceeds raw-residual audit ceiling, e.g., SDPLIB `hinf12`) |
| **6** | Bounded branch: `status == "Solved" ∧ KKT_1E6 == true` | **`PASS`** (with `BOTH_1E6`, `STRICT_1E6`, `CERT_1E8` reported alongside; `AlmostSolved` routes to Step 7) |
| **7** | Bounded branch: $\max(v_P^{\text{raw}}, v_D^{\text{raw}}) \le 10^{-4}$ ∧ ((`Solved` ∧ `max_rel ≤ 1e-4`) ∨ (`AlmostSolved` ∧ `max_rel ≤ 1e-3`)) | **`REDUCED`** |
| **8** | All remaining bounded candidates | **`FAIL`** |

Operational non-convergence labels:
- **`SIZE_GUARD`**: Pre-allocation `Int64` `1.5 GiB` capability guard. In `v0.13.0`, pure PSD and mixed **`PSD(dim > 256) + Zero + Nonneg + SOC`** SDPs route natively to the matrix-free Dual-Schur backend (`0 / 78` `SIZE_GUARD` across all real-world third-party files, solving `300×300` `theta6`, `500×500` `mcp500-1`, and `6/6` Mac / `5/6` Linux mixed `PSD(300..512)+Zero/SOC` stress cases where Rust OOM-aborts `6/6` under 5 GiB); only mixed-cone problems pairing an undecomposable `PSDTriangleConeT(dim > 256)` with nonsymmetric `Exp`/`Power`/`GenPower` cones still invoke the explicit-Kronecker DirectLDL guard (`dim > 256` / `1.5 GiB`).
- **`TIMEOUT`**: OS-enforced 30.0 s wall-clock cap (Suite D & Unseen 18; internal `time_limit = 30.0 s` with `35.0 s` outer kill guard, `0 / 174` time-limit overruns in `v0.13.0`; any run exceeding `30.0 s` or returning `MaxTime` is scored `TIMEOUT`).

---

## 4. Adversarial Attack, Metamorphic Equivalence & CI Enforcement (`v0.13.0`)

1. **235-Case Adversarial + 37-Case Metamorphic Equivalence Suite ([`scripts/test_verifier_adversarial.py`](../../scripts/test_verifier_adversarial.py), wired into `scripts/verify.sh` & CI)**:
   - Attacks the verifier with **235 forged / corrupted certificates** across ray-scale ($b=1, z=-10^{-8}$), 1D data-scale ($b=10^4..10^{16}$), multi-coordinate redundant-row pollution (`Counterexample A`), cross-coordinate scale masking (`Counterexample B`), **intra-`Nonneg`-block projected-margin destruction (`Counterexample C`, grouped & split)**, **$A$-weighted negative-`Nonneg` stationarity cancellation (`Counterexample D`, grouped & split)**, **$M = 2^{24}$ SOC & PSD projected stationarity cancellation (`Counterexample E`)**, **symmetric `DualInfeasible` intra-`Nonneg`/SOC/PSD attacks (grouped & split)**, tiny negative PSD eigenvalues, perturbed `GenPowerCone` candidates, `NaN`/`Inf`, and `min (x - 10^{10})^2`.
   - Verified positive + negative receipt: **`235 / 235` invalid certificates rejected (`0` false `PASS`, `0` `UNVERIFIED`)** + **`37 / 37` valid metamorphic & invariance checks accepted** (including **`NonnegativeConeT(d)` vs `d × NonnegativeConeT(1)` split-cone invariance** on both valid Farkas rays with `1e-14` dust and adversarial attacks), plus **`0` generic `UNVERIFIED` verdicts across all 78 real-world files** (Mac & Linux: `72 PASS`, `1 LARGE_SCALE_UNVERIFIED` `hinf12`), mirrored in [`diagnostics_test.mbt`](../../diagnostics_test.mbt) with `0` false rejections across all `142/142` 4-target (`143/143` native) MoonBit tests, `15/15` Z3 `moon prove` discrete safety contracts (`verified/invariants.mbt`), and the unaltered Blind 100.
2. **Standalone Pure-MoonBit & External Audit CLIs**:
   - Pure-MoonBit native CLI (zero external deps): `moon run --target native --release cmd/judge_bench -- --input <file-or-dir> --tol 1e-8 --time-limit 30 --json out.json`
   - Zero-MoonBit external Python verifier CLI: `python3 scripts/judge_audit.py --file <any .mps/.qps/.dat-s/.json>` or `--verify-only <problem> <solution.json>`.
