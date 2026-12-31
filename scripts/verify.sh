#!/usr/bin/env bash
set -euo pipefail

cd "$(dirname "$0")/.."
export PATH="$HOME/.moon/bin:$PATH"

echo "==> [1/7] Checking formatting (moon fmt --check) and refreshing .mbti"
moon fmt --check
moon info

echo "==> [2/7] Running strict check across all targets (wasm, wasm-gc, js, native) + moon prove"
moon check --deny-warn --target all
if command -v z3 >/dev/null 2>&1; then
  moon prove verified
fi

echo "==> [3/7] Running full test suite across all 4 targets (debug + --release)"
moon test --target all
moon test --target all --release

echo "==> [4/7] Running CLI showcase, pure-Wasm browser demo E2E, and JS/ESM example"
moon run cmd/main
moon build --target wasm-gc --release cmd/wasm_demo
if command -v node >/dev/null 2>&1; then
  node docs/demo/verify_wasm_demo.mjs
  node examples/js-esm/solve_qp_and_sdp.mjs
fi

echo "==> [5/7] Checking cross-document consistency, path leaks, and adversarial verifier attacks"
if command -v python3 >/dev/null 2>&1; then
  python3 scripts/check_docs_consistency.py
  if python3 -c "import numpy, scipy" 2>/dev/null; then
    python3 scripts/test_verifier_adversarial.py
  fi
fi

echo "==> [6/7] Running coverage analysis"
moon coverage clean
moon test --enable-coverage >/dev/null
moon coverage analyze -- -f summary

echo "==> [7/7] Checking Mooncakes package build and manifest"
if grep -q '^name = ".*/clarabel"' moon.mod; then
  moon package --list
else
  echo "Skipped moon package --list: set name = \"<github_id>/clarabel\" & repository in moon.mod before moon publish"
fi
