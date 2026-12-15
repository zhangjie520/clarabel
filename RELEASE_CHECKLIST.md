# Mooncakes.io Release & GitHub Pages Checklist (`zhangjie520/clarabel` v0.1.0)

Use this checklist right before publishing to [mooncakes.io](https://mooncakes.io/) and enabling the live WebAssembly demo on GitHub Pages.

## 1. Pre-Publish Automated Gates (Verified)

- [x] `moon.mod` metadata complete:
  - `name = "zhangjie520/clarabel"`
  - `version = "0.1.0"`
  - `license = "Apache-2.0"`
  - `repository = "https://github.com/zhangjie520/clarabel"`
  - `readme = "README.mbt.md"`
  - `preferred_target = "wasm"`
  - `description` & 10 discoverable `keywords` populated
- [x] `LICENSE` (`Apache-2.0`) and `NOTICE` (upstream attribution to `oxfordcontrol/Clarabel.rs v0.11.1`) present at repo root.
- [x] `moon fmt --check` → clean (0 formatting diffs).
- [x] `moon info` → `pkg.generated.mbti`, `cmd/main/pkg.generated.mbti`, and `cmd/wasm_demo/pkg.generated.mbti` up to date.
- [x] `moon check --deny-warn --target all` → **0 warnings, 0 errors** across `wasm`, `wasm-gc`, `js`, `native`.
- [x] `moon test --target all --release` → **97 / 97 passed, 0 failed** across all 4 targets (including 10/10 exact iteration parity against upstream `Clarabel.rs v0.11.1`).
- [x] `moon run cmd/main` → all 3 real-world scenarios solved and `[CERTIFIED]`.
- [x] `bash scripts/build_wasm_demo.sh` → `docs/demo/clarabel_demo.wasm` (`306.5 KB`, zero external dependencies) passes automated Node.js E2E verification.
- [x] `moon package --list` → passes check cleanly (`_build/publish/zhangjie520-clarabel-0.1.0.zip`, ~`295 KB`).
- [x] Security / leak scan → 0 private local paths or sensitive strings in tracked files.
- [x] GitHub Actions `.github/workflows/ci.yml` active on `main` (Ubuntu + macOS, all 4 targets).

## 2. Publish to `mooncakes.io` (One-Time Interactive Login)

Run inside the repository root:

```bash
# 1. Authenticate with GitHub account `zhangjie520` (opens browser OAuth once)
moon login

# 2. Final local verification + package check
bash scripts/verify.sh

# 3. Publish zhangjie520/clarabel@0.1.0 to mooncakes.io
moon publish
```

After `moon publish` succeeds:
- Confirm package page renders cleanly at `https://mooncakes.io/docs/zhangjie520/clarabel`.
- Verify API docs from `pkg.generated.mbti` and README code blocks render properly.

## 3. Enable Live WebAssembly Demo on GitHub Pages

1. Open `https://github.com/zhangjie520/clarabel/settings/pages`.
2. Under **Build and deployment → Source**, choose **Deploy from a branch**.
3. Select branch **`main`** and folder **`/docs`**, then click **Save**.
4. Wait ~1 minute and verify the live zero-dependency pure-Wasm interactive solver at:
   - `https://zhangjie520.github.io/clarabel/demo/`
   - Test dragging sliders on **Portfolio SOCP**, **Max-Cut SDP**, **Max-Entropy ExpCone**, and solving a **Custom Clarabel JSON** problem.
