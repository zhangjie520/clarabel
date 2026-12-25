# Mooncakes.io Release & GitHub Pages Checklist (`zhangjie520/clarabel` v0.4.0)

Use this checklist to publish `zhangjie520/clarabel@0.4.0` to [mooncakes.io](https://mooncakes.io/) and confirm the live WebAssembly demo on GitHub Pages.

## 1. Pre-Publish Automated Gates (Verified)

- [x] `moon.mod` metadata complete:
  - `name = "zhangjie520/clarabel"`
  - `version = "0.4.0"`
  - `license = "Apache-2.0"`
  - `repository = "https://github.com/zhangjie520/clarabel"`
  - `readme = "README.mbt.md"`
  - `preferred_target = "wasm"`
  - `description` & 10 discoverable `keywords` populated
- [x] `LICENSE` (`Apache-2.0`) and `NOTICE` (upstream attribution to `oxfordcontrol/Clarabel.rs v0.11.1`) present at repo root.
- [x] `moon fmt --check` → clean (0 formatting diffs; LF enforced via `.gitattributes` across Windows/macOS/Linux).
- [x] `moon info` → `pkg.generated.mbti`, `cmd/main/pkg.generated.mbti`, `cmd/wasm_demo/pkg.generated.mbti`, and `cmd/industrial_bench/pkg.generated.mbti` up to date.
- [x] `moon check --deny-warn --target all` → **0 warnings, 0 errors** across `wasm`, `wasm-gc`, `js`, `native` (verified on both `moonc v1.0.0-rc2` & `v1.0.0-rc3`).
- [x] `moon test --target all --release` → **125 / 125 passed, 0 failed** across all 4 targets (**92.0% overall line coverage**, **93.7% core library coverage**, **`chordal.mbt` 91.8%**, **64 / 64 industrial suite exact status parity & strict KKT certification** vs `Clarabel.rs v0.11.1`).
- [x] `moon run cmd/main` → all 4 real-world scenarios solved and `[CERTIFIED]`.
- [x] `moon run --target native --release cmd/industrial_bench` → **64 / 64 solved & strictly certified**, **`61 / 64` exact iteration match**, **`1.37×`** overall Native/Rust geomean (up to `n=2,000, m=6,048`), plus **`176.7×`** Chordal SDP speedup on `30×30` and **`1.005×`** Rust parity on `100×100` PSD; transparent engineering limits documented in [`LIMITATIONS.md`](./LIMITATIONS.md).
- [x] `bash scripts/build_wasm_demo.sh` → `docs/demo/clarabel_demo.wasm` (`444.7 KB`, zero external dependencies, with Sparse SDP Chordal Decomposition & CSR QDLDL) passes automated Node.js E2E verification.
- [x] `moon package --list` & `moon publish --dry-run` → passes check cleanly (`_build/publish/zhangjie520-clarabel-0.4.0.zip`, `Server status: 202 Accepted`).
- [x] Security / leak scan → 0 private local paths or sensitive strings in tracked files.
- [x] GitHub Actions `.github/workflows/ci.yml` → **3 OS (`ubuntu-latest`, `macos-latest`, `windows-latest`) × 4 Targets = 12 / 12 GREEN**.
- [x] GitHub Pages live at `https://zhangjie520.github.io/clarabel/demo/`.

## 2. Publish to `mooncakes.io` (One-Line Command)

Run inside the repository root:

```bash
moon login && moon publish
```

After `moon publish` succeeds:
- Confirm package page renders cleanly at `https://mooncakes.io/docs/zhangjie520/clarabel`.
- Verify API docs from `pkg.generated.mbti` (including `parse_mps`, `parse_sdpa`, `ProblemBuilder`, `verify_solution`, `ParametricSolver`) render properly.
