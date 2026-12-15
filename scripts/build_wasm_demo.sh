#!/usr/bin/env bash
set -euo pipefail

cd "$(dirname "$0")/.."
export PATH="$HOME/.moon/bin:$PATH"

echo "==> Building cmd/wasm_demo (--target wasm --release)"
moon build --target wasm --release cmd/wasm_demo

mkdir -p docs/demo
cp _build/wasm/release/build/cmd/wasm_demo/wasm_demo.wasm docs/demo/clarabel_demo.wasm
SIZE=$(wc -c < docs/demo/clarabel_demo.wasm | tr -d ' ')
echo "==> Copied docs/demo/clarabel_demo.wasm (${SIZE} bytes)"

if command -v node >/dev/null 2>&1; then
  echo "==> Running automated Node.js E2E verification against docs/demo/clarabel_demo.wasm"
  node docs/demo/verify_wasm_demo.mjs
fi
