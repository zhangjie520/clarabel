#!/usr/bin/env bash
set -euo pipefail

cd "$(dirname "$0")/.."
export PATH="$HOME/.moon/bin:$PATH"

echo "==> [1/6] Checking formatting (moon fmt --check) and refreshing .mbti"
moon fmt --check
moon info

echo "==> [2/6] Running strict check across all targets (wasm, wasm-gc, js, native)"
moon check --deny-warn --target all

echo "==> [3/6] Running full test suite across all 4 targets (--release)"
moon test --target all --release

echo "==> [4/6] Running CLI showcase, pure-Wasm browser demo E2E, and JS/ESM example"
moon run cmd/main
moon build --target wasm --release cmd/wasm_demo
if command -v node >/dev/null 2>&1; then
  node docs/demo/verify_wasm_demo.mjs
  node examples/js-esm/solve_qp_and_sdp.mjs
fi

echo "==> [5/6] Running coverage analysis"
moon test --enable-coverage >/dev/null
moon coverage analyze -- -f summary

echo "==> [6/6] Checking Mooncakes package build and manifest"
if grep -q '^name = ".*/clarabel"' moon.mod; then
  moon package --list
else
  echo "Skipped moon package --list: set name = \"<github_id>/clarabel\" & repository in moon.mod before moon publish"
fi
