# Zero-Dependency JS / TypeScript ESM Usage (`clarabel.mbt` WebAssembly)

Run the compiled pure-MoonBit WebAssembly solver (`docs/demo/clarabel_demo.wasm`) directly from Node.js, Deno, Bun, or any modern browser without `npm install` or native bindings.

## Run Locally (Node.js >= 18)

```bash
node examples/js-esm/solve_qp_and_sdp.mjs
```

## Browser Usage (ES Modules)

```ts
import { loadClarabelWasm } from "./docs/demo/wasm_bridge.js";
// Full TypeScript declarations are provided in `./docs/demo/clarabel.d.ts`.

const clarabel = await loadClarabelWasm("./clarabel_demo.wasm");
const res = clarabel.solve({
  scenario: "chordal_sdp",
  graph: "chain",
  size: 100,
  merge_method: "clique_graph",
  compact: true,
});
console.log(res.status, res.obj_val, `${res.wall_ms.toFixed(2)} ms`);
```

## Rebuild the Wasm Artifact from MoonBit Source

```bash
bash scripts/build_wasm_demo.sh
```
