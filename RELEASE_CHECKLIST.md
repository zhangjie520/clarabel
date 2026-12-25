# Mooncakes.io Release & GitHub Pages Checklist (`zhangjie520/clarabel` v0.2.0)

Use this checklist to publish `zhangjie520/clarabel@0.2.0` to [mooncakes.io](https://mooncakes.io/) and confirm the live WebAssembly demo on GitHub Pages.

## 1. Pre-Publish Automated Gates (Verified)

- [x] `moon.mod` metadata complete:
  - `name = "zhangjie520/clarabel"`
  - `version = "0.2.0"`
  - `license = "Apache-2.0"`
  - `repository = "https://github.com/zhangjie520/clarabel"`
  - `readme = "README.mbt.md"`
  - `preferred_target = "wasm"`
  - `description` & 10 discoverable `keywords` populated
- [x] `LICENSE` (`Apache-2.0`) and `NOTICE` (upstream attribution to `oxfordcontrol/Clarabel.rs v0.11.1`) present at repo root.
- [x] `moon fmt --check` → clean (0 formatting diffs; LF enforced via `.gitattributes` across Windows/macOS/Linux).
- [x] `moon info` → `pkg.generated.mbti`, `cmd/main/pkg.generated.mbti`, and `cmd/wasm_demo/pkg.generated.mbti` up to date.
- [x] `moon check --deny-warn --target all` → **0 warnings, 0 errors** across `wasm`, `wasm-gc`, `js`, `native` (verified on both `moonc v1.0.0-rc2` & `v1.0.0-rc3`).
- [x] `moon test --target all --release` → **113 / 113 passed, 0 failed** across all 4 targets (**93.2% overall line coverage**, **94.3% core library coverage**, **20 / 20 certified parity** vs `Clarabel.rs v0.11.1`).
- [x] `moon run cmd/main` → all 3 real-world scenarios solved and `[CERTIFIED]`.
- [x] `bash scripts/build_wasm_demo.sh` → `docs/demo/clarabel_demo.wasm` (`389.7 KB`, Wasm v2, zero external dependencies) passes automated Node.js E2E verification across Portfolio SOCP, Max-Cut SDP, Max-Entropy, Custom JSON/MPS/SDPA, and all 10 live Wasm benchmarks.
- [x] `moon package --list` → passes check cleanly (`_build/publish/zhangjie520-clarabel-0.2.0.zip`).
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
