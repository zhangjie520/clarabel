#!/usr/bin/env bash
set -euo pipefail

cd "$(dirname "$0")/.."
export PATH="$HOME/.moon/bin:$PATH"

echo "==> [1/6] Checking formatting and refreshing .mbti"
moon fmt
moon info

echo "==> [2/6] Running strict check across all targets (wasm, wasm-gc, js, native)"
moon check --deny-warn --target all

echo "==> [3/6] Running 95 unit, upstream, oracle, scenario, and stress tests across all targets (--release)"
moon test --target all --release

echo "==> [4/6] Running CLI demo showcase"
moon run cmd/main

echo "==> [5/6] Running coverage analysis"
moon test --enable-coverage >/dev/null
moon coverage analyze -- -f summary

echo "==> [6/6] Checking Mooncakes package readiness"
if grep -q '^name = ".*/clarabel"' moon.mod; then
  moon package --list
else
  echo "Skipped moon package --list: set name = \"<github_id>/clarabel\" & repository in moon.mod before moon publish (see ../SUBMISSION.md)"
fi
