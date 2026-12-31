// Zero-dependency WebAssembly bridge for clarabel.mbt (`docs/demo/clarabel_demo.wasm`).
// Compatible with both modern browsers (ES modules) and Node.js.

const textEncoder = new TextEncoder();
const textDecoder = new TextDecoder();

function createImports() {
  const perfNow =
    typeof globalThis.performance !== "undefined" &&
    typeof globalThis.performance.now === "function"
      ? () => globalThis.performance.now()
      : () => Date.now();

  return {
    spectest: {
      print_char: () => {},
    },
    __moonbit_time_unstable: {
      instant_now: () => perfNow(),
      instant_elapsed_as_secs_f64: (start) => (perfNow() - start) / 1000.0,
    },
  };
}

/**
 * Instantiate the compiled pure-MoonBit WebAssembly module from raw bytes.
 * @param {ArrayBuffer | Uint8Array} wasmBytes
 */
export async function instantiateClarabelWasm(wasmBytes) {
  const t0 =
    typeof globalThis.performance !== "undefined" ? performance.now() : Date.now();
  const { instance } = await WebAssembly.instantiate(wasmBytes, createImports());
  const loadMs =
    (typeof globalThis.performance !== "undefined" ? performance.now() : Date.now()) - t0;
  const ex = instance.exports;

  return {
    wasmVersion: ex.wasm_version(),
    binaryBytes: wasmBytes.byteLength,
    loadMs,
    getMemoryBytes() {
      return ex.memory && ex.memory.buffer ? ex.memory.buffer.byteLength : null;
    },
    /**
     * Send a JSON request object into WebAssembly and parse the JSON response.
     * @param {Record<string, unknown>} requestObj
     */
    solve(requestObj) {
      const payload = textEncoder.encode(JSON.stringify(requestObj));
      ex.input_reset();
      for (let i = 0; i < payload.length; i++) {
        ex.input_push_byte(payload[i]);
      }
      const wall0 =
        typeof globalThis.performance !== "undefined" ? performance.now() : Date.now();
      const outLen = ex.solve_request();
      const wallMs =
        (typeof globalThis.performance !== "undefined" ? performance.now() : Date.now()) -
        wall0;
      const outBytes = new Uint8Array(outLen);
      for (let i = 0; i < outLen; i++) {
        outBytes[i] = ex.output_byte_at(i);
      }
      const parsed = JSON.parse(textDecoder.decode(outBytes));
      parsed.wall_ms = wallMs;
      if (ex.memory && ex.memory.buffer) {
        parsed.wasm_memory_mb = ex.memory.buffer.byteLength / (1024 * 1024);
      }
      return parsed;
    },
  };
}

/**
 * Fetch and instantiate `clarabel_demo.wasm` in browser environments.
 * @param {string} wasmUrl
 */
export async function loadClarabelWasm(wasmUrl = "./clarabel_demo.wasm") {
  const resp = await fetch(wasmUrl);
  if (!resp.ok) {
    throw new Error(`Failed to fetch ${wasmUrl}: HTTP ${resp.status}`);
  }
  const buf = await resp.arrayBuffer();
  return instantiateClarabelWasm(buf);
}
