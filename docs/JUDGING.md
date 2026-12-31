# 3-Minute Reviewer & Judge Verification Guide (`clarabel.mbt v0.13.0`)

This guide maps every claim in [`README.mbt.md`](../README.mbt.md) and [`README_zh.md`](../README_zh.md) directly to a fast, self-contained verification step — aligned with all four official MoonBit Hackathon 2026 dimensions (Functional Completeness, Engineering Quality, Explainability & Documentation, and User Experience).

> **Version Note**: Published as **`0.13.0`** on [`mooncakes.io`](https://mooncakes.io/docs/zhangjie520/clarabel) (`moon.mod` = `0.13.0`, honoring `mooncakes.io`'s pre-1.0 GA SemVer policy) with `moonc v1.0.0-rc3+59b6157b9`.

---

## 0. 15-Second Single-Command Verification (Zero `pip`, Zero `npm`, Zero Network)

Run one zero-dependency Python 3 stdlib script to execute 6 end-to-end checks and emit a commit-pinned receipt ([`docs/release-verification.json`](./release-verification.json)):

```bash
python3 scripts/quickstart_verify.py
```

What those 6 checks prove live in **~5 s warm / ~15 s cold**:
1. Builds standalone pure-MoonBit native `--release` CLI (`cmd/judge_bench`).
2. Solves `gp500_122` (`GenPowerCone`, where upstream Rust `Clarabel.rs v0.11.1` panics with `ζ > 0`) to `CERT_1E8` (`~1.5 ms`).
3. Solves an undecomposable mixed-cone **`PSD(260) + Zero(2) + SOC(4)`** problem via matrix-free Dual-Schur to `CERT_1E8` with `time_limit_overrun: false`.
4. Runs all-7-cone projected-stationarity Farkas tests (including Astra's $M = 2^{24}$ SOC/PSD counterexamples).
5. Runs **`moon prove verified`** (Z3 SMT) proving **15 / 15 formal solver safety contracts** in [`verified/invariants.mbt`](../verified/invariants.mbt).
6. Runs Node.js end-to-end verification (`docs/demo/verify_wasm_demo.mjs`) against the compiled browser WebAssembly binary (`610.7 KB` linear / `590.6 KB` `wasm-gc`).

Full 4-target build & test sweep (`142 / 142` across `wasm`, `wasm-gc`, `js` + `143 / 143` `native`, `0` warnings):

```bash
moon fmt --check && moon check --deny-warn --target all && moon test --target all --release
python3 scripts/check_docs_consistency.py
```

---

## Minute 1 — Offline 7-Cone Browser Wasm Studio (No Backend, No Install)

Open [**zhangjie520.github.io/clarabel/demo/**](https://zhangjie520.github.io/clarabel/demo/) (or serve locally via `python3 -m http.server -d docs 8080` → `http://localhost:8080/demo/`):

1. **Lyapunov Stability LMI (`#lyapunov`, SDP — default landing tab)**:
   - Displays a live 2D phase-space vector field ($\dot{x}=Ax$), RK4 spiral trajectories, exact eigenvalues, and certified Lyapunov energy ellipses ($x^T P x = c$) solved in `< 1 ms` offline Wasm.
   - Click **`Unstable (c=−0.4)`** (or drag Damping `c ≤ 0`) to flip into a crimson diverging vector field with an independently certified **`PrimalInfeasible` Farkas instability proof**.
2. **GenPowerCone Reversal Lab (`#genpow`)**:
   - Replays `gp500_112` (Rust stalls 122 iters `FAIL`) and `gp500_122` (Rust panics) live in browser Wasm (`Solved · STRICT PASS`, 16 iters).
   - Click **`3rd-Order Only (No PD)`** to reproduce the negative causal ablation live, then click **`Full (All ON)`** to watch instant recovery.
3. **Drone MPC Safe Corridor + Certified Farkas Halt (`#mpc`)**:
   - Drag the crimson obstacle into the corridor to watch live 89-var / 243-constraint QP replanning (`~0.7–1.1 ms` Wasm).
   - Click **`Trigger Certified Farkas Halt`** to verify certified `PrimalInfeasible` motion halt on conflicting hard corridor bounds.
4. **Portfolio Efficient Frontier (`#portfolio`, SOCP)** & **Drag-and-Drop File Solver (`#custom`)**:
   - Drag Risk Aversion $\gamma$ to sweep a 12-point SOCP efficient frontier in `< 4 ms` Wasm.
   - Switch to `#custom` and click **`control1.dat-s`** (unmodified SDPLIB 1.2) or drop any local `.mps` / `.qps` / `.dat-s` / `.json` file for offline solving + `(x, s, z)` certificate export.

---

## Minute 2 — Cross-Platform Verified JSON Receipts (Mac arm64 + Linux x86_64 CI + Wasm-GC)

Every number in the README traces directly to committed raw JSONs under [`benchmarks/v100_linux_wasm/`](../benchmarks/v100_linux_wasm/) (Linux CI Run `52980772781` on `AMD EPYC 9V74`, single-threaded):

| Claim | Committed Raw JSON / Report | Key Verified Result |
| :--- | :--- | :--- |
| **78 Unmodified Real-World Standard Files** | [`mac_arm64_{48core,hard12,unseen18}.json`](../benchmarks/v100_linux_wasm/) · [`linux_x86_64_{48core,hard12,unseen18}.json`](../benchmarks/v100_linux_wasm/) · [`THIRD_PARTY_BENCHMARKS.md`](./reports/THIRD_PARTY_BENCHMARKS.md) | **`72/78` KKT · `66/78` BOTH · `62/78` STRICT · `42/78` `CERT_1E8`** (`43/78` `DIMACS≤1e-8`) vs Rust Default `67/60/56/37`; `0` overruns; SDPLIB 1.2 **`0.82×` Mac / `0.93×` Linux** (faster than Rust!); `theta2` **`50.8×` Mac / `49.8×` Linux** vs both Rust Default & `chordal=false` |
| **Mixed-Cone Large Dual-Schur `PSD(300..512)`** | [`mac_mixed_cone_psd512.json`](../benchmarks/v100_linux_wasm/mac_mixed_cone_psd512.json) · [`linux_x86_64_mixed_cone_psd512.json`](../benchmarks/v100_linux_wasm/linux_x86_64_mixed_cone_psd512.json) | Mac **`6/6` `CERT_1E8`** · Linux **`5/6` `CERT_1E8`** (`0` overruns) vs upstream Rust **`6/6` `OOM_OR_ABORT`** (5 GiB cap) |
| **Pre-Registered Blind 100 (`seed=20270601`)** | [`linux_x86_64_blind100.json`](../benchmarks/v100_linux_wasm/linux_x86_64_blind100.json) · [`mac_arm64_blind100.json`](../benchmarks/v100_linux_wasm/mac_arm64_blind100.json) · [`PREREGISTRATION_BLIND_100.md`](./reports/PREREGISTRATION_BLIND_100.md) | Linux **`88/90`** vs Rust Default `55/90` ($p=2.33\times 10^{-10}$) & BestFixed `59/90` (`30:1`, $p=2.98\times 10^{-8}$); Mac **`87/90`** vs `57/90` / `61/90` |
| **Real `wasm-gc` & Linear `wasm` Runtime** | [`mac_wasm_gc_benchmark.json`](../benchmarks/v100_linux_wasm/mac_wasm_gc_benchmark.json) · [`linux_x86_64_wasm_gc.json`](../benchmarks/v100_linux_wasm/linux_x86_64_wasm_gc.json) | `wasm-gc` **`590.6 KB` raw / `208.8 KB` gz / `162.9 KB` Br**, `1.16/3.48 ms` cold load, `9.2/12.9 MB` V8 heap; `gp500_122` `1.55/2.25 ms` (Rust panics) |
| **All-7-Cone Adversarial Verifier + Z3 Proofs** | [`CERT_DEFINITION.md`](./reports/CERT_DEFINITION.md) · [`verified/invariants.mbt`](../verified/invariants.mbt) | **`0 / 235` false `PASS`** + **`37 / 37` metamorphic** (`python3 scripts/test_verifier_adversarial.py`) + **`15 / 15` Z3 `moon prove`** |

---

## Minute 3 — Explainability, Engineering Craft & Upstream Attribution (25% Weight)

- **Developer Technical Story (Chinese)**: [`docs/community_showcase_draft.md`](./community_showcase_draft.md) — walks through the 3 core engineering stories (negative 3rd-order ablation `393 → 135 → 491`, eliminating the `116.88 GiB` Kronecker matrix + mixed-cone `PSD(512)`, and 5-round adversarial hardening of our own verifier) plus an objective MoonBit optimization ecosystem comparison.
- **Architecture & Zero-FFI Trade-Offs**: [`docs/reports/ARCHITECTURE.md`](./reports/ARCHITECTURE.md).
- **Honest Limits & Failure Postmortems**: [`docs/reports/LIMITATIONS.md`](./reports/LIMITATIONS.md).
- **Retrospective & Transparent AI Collaboration Disclosure**: [`docs/reports/RETROSPECTIVE.md`](./reports/RETROSPECTIVE.md).
- **License & Upstream Attribution**: [`LICENSE`](../LICENSE) (Apache-2.0) and [`NOTICE`](../NOTICE) (explicit credit to Paul Goulart & Oxford Control Group's `oxfordcontrol/Clarabel.rs v0.11.1`).
