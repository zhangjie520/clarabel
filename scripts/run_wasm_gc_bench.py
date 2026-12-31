#!/usr/bin/env python3
"""
Real WebAssembly (`wasm-gc` & linear `wasm`) vs Native MoonBit vs Rust `Clarabel.rs v0.11.1`
12-Case All-7-Cone Reproducible Benchmark Runner.

Measures:
  - Exact binary size: Raw bytes, Gzip-9 bytes, Brotli bytes (both `wasm-gc` and `wasm`)
  - Cold instantiation latency (`WebAssembly.instantiate` in Node.js V8)
  - Warm solve latency (median & p95 across repeated runs) on 12 representative workloads
    covering all 7 conic families (Zero, Nonneg, SOC, PSD, Exp, Pow, GenPow) + Chordal SDP + Drone MPC
  - Linear memory / V8 heap footprint
  - Head-to-head comparison against Native MoonBit (`--release`) and Rust `Clarabel.rs v0.11.1`
"""
from __future__ import annotations

import argparse
import gzip
import json
import math
import os
import platform
import subprocess
import sys
import tempfile
import time
import zlib
from pathlib import Path

os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["VECLIB_MAXIMUM_THREADS"] = "1"
os.environ["RAYON_NUM_THREADS"] = "1"

REPO_ROOT = Path(__file__).resolve().parent.parent


def brotli_size(data: bytes) -> int | None:
    try:
        import brotli  # type: ignore
        return len(brotli.compress(data, quality=11))
    except Exception:
        pass
    # Fallback to Node.js built-in zlib.brotliCompressSync (available in Node >= 12!)
    try:
        p = subprocess.run(
            [
                "node",
                "-e",
                "const fs=require('fs'),z=require('zlib');const b=fs.readFileSync(0);process.stdout.write(String(z.brotliCompressSync(b).length));",
            ],
            input=data,
            capture_output=True,
            check=True,
        )
        return int(p.stdout.decode().strip())
    except Exception:
        return None


def make_12_workloads() -> list[dict]:
    """Return 12 representative workloads (both cmd/wasm_demo requests & Clarabel JSON problems where applicable)."""
    # 1. Canonical QP
    qp_json = {
        "P": {"m": 2, "n": 2, "colptr": [0, 1, 3], "rowval": [0, 0, 1], "nzval": [4.0, 1.0, 2.0]},
        "q": [1.0, 1.0],
        "A": {
            "m": 6, "n": 2,
            "colptr": [0, 4, 8],
            "rowval": [0, 1, 3, 4, 0, 2, 3, 5],
            "nzval": [-1.0, -1.0, 1.0, 1.0, -1.0, -1.0, 1.0, 1.0],
        },
        "b": [-1.0, 0.0, 0.0, 1.0, 0.7, 0.7],
        "cones": [{"NonnegativeConeT": 6}],
    }
    # 2. Small LP (Zero + Nonneg)
    lp_json = {
        "P": {"m": 4, "n": 4, "colptr": [0, 0, 0, 0, 0], "rowval": [], "nzval": []},
        "q": [-3.0, -2.0, -4.0, -1.0],
        "A": {
            "m": 6, "n": 4,
            "colptr": [0, 3, 6, 9, 12],
            "rowval": [0, 1, 2, 0, 1, 3, 0, 1, 4, 0, 1, 5],
            "nzval": [1.0, 2.0, -1.0, 1.0, 1.0, -1.0, 1.0, 3.0, -1.0, 1.0, 1.0, -1.0],
        },
        "b": [10.0, 18.0, 0.0, 0.0, 0.0, 0.0],
        "cones": [{"ZeroConeT": 1}, {"NonnegativeConeT": 5}],
    }
    # 3. SOCP (20-dim SOC + Nonneg)
    d_soc = 20
    n_s = d_soc + 1
    m_s = d_soc + 1 + 1
    # min t s.t. ||x - c||_2 <= t, sum(x) = 1
    colptr = [0]
    rowval = []
    nzval = []
    # col 0 = t
    rowval.append(1)
    nzval.append(-1.0)
    colptr.append(len(rowval))
    c_vec = [0.1 * (i + 1) for i in range(d_soc)]
    for i in range(d_soc):
        rowval.append(0)
        nzval.append(1.0)
        rowval.append(2 + i)
        nzval.append(-1.0)
        colptr.append(len(rowval))
    socp_json = {
        "P": {"m": n_s, "n": n_s, "colptr": [0] * (n_s + 1), "rowval": [], "nzval": []},
        "q": [1.0] + [0.0] * d_soc,
        "A": {"m": m_s, "n": n_s, "colptr": colptr, "rowval": rowval, "nzval": nzval},
        "b": [1.0, 0.0] + [-v for v in c_vec],
        "cones": [{"ZeroConeT": 1}, {"SecondOrderConeT": d_soc + 1}],
    }
    # 4. Exponential Cone (max entropy over 6 probs)
    k_e = 6
    n_e = 2 * k_e
    # vars: p_0..p_{k-1}, t_0..t_{k-1}; min -sum t_i s.t. sum p_i = 1, (t_i, p_i, 1) in ExpCone
    # A x + s = b => s = (t_i, p_i, 1) => row 3i: -t_i + s = 0; row 3i+1: -p_i + s = 0; row 3i+2: s = 1
    cp_e = [0]
    rv_e = []
    nz_e = []
    for i in range(k_e):
        rv_e.append(0)
        nz_e.append(1.0)
        rv_e.append(1 + 3 * i + 1)
        nz_e.append(-1.0)
        cp_e.append(len(rv_e))
    for i in range(k_e):
        rv_e.append(1 + 3 * i)
        nz_e.append(-1.0)
        cp_e.append(len(rv_e))
    b_e = [1.0]
    for _ in range(k_e):
        b_e.extend([0.0, 0.0, 1.0])
    exp_json = {
        "P": {"m": n_e, "n": n_e, "colptr": [0] * (n_e + 1), "rowval": [], "nzval": []},
        "q": [0.0] * k_e + [-1.0] * k_e,
        "A": {"m": 1 + 3 * k_e, "n": n_e, "colptr": cp_e, "rowval": rv_e, "nzval": nz_e},
        "b": b_e,
        "cones": [{"ZeroConeT": 1}] + ["ExponentialConeT"] * k_e,
    }
    # 5. Power Cone: max x^0.6 y^0.4 s.t. x + 2y = 3
    pow_json = {
        "P": {"m": 3, "n": 3, "colptr": [0, 0, 0, 0], "rowval": [], "nzval": []},
        "q": [0.0, 0.0, -1.0],
        "A": {
            "m": 4, "n": 3,
            "colptr": [0, 2, 4, 5],
            "rowval": [0, 1, 0, 2, 3],
            "nzval": [1.0, -1.0, 2.0, -1.0, -1.0],
        },
        "b": [3.0, 0.0, 0.0, 0.0],
        "cones": [{"ZeroConeT": 1}, {"PowerConeT": 0.6}],
    }
    # 6. GenPowerCone Rust-panic reversal (`gp500_122`: upstream Rust panics at genpowcone.rs:370!)
    genpow_path = REPO_ROOT / "examples" / "genpow_reversals" / "gp500_122_high_dim1_dim2_illcond.json"
    genpow_json = json.loads(genpow_path.read_text(encoding="utf-8"))
    # 7. Dense PSD 10x10 Max-Cut SDP
    d10 = 10
    m10 = d10 * (d10 + 1) // 2
    cp10 = [0]
    rv10 = []
    nz10 = []
    for i in range(d10):
        idx = i * (i + 1) // 2 + i
        rv10.append(idx)
        nz10.append(-1.0)
        cp10.append(len(rv10))
    b10 = [0.0] * m10
    s2 = math.sqrt(2.0)
    for i in range(d10):
        j = (i + 1) % d10
        r, c = (i, j) if i < j else (j, i)
        b10[c * (c + 1) // 2 + r] = -0.25 * s2
        b10[i * (i + 1) // 2 + i] += 0.5
    sdp10_json = {
        "P": {"m": d10, "n": d10, "colptr": [0] * (d10 + 1), "rowval": [], "nzval": []},
        "q": [1.0] * d10,
        "A": {"m": m10, "n": d10, "colptr": cp10, "rowval": rv10, "nzval": nz10},
        "b": b10,
        "cones": [{"PSDTriangleConeT": d10}],
    }
    # 8. All-7-Cones Mixed Problem (Zero + Nonneg + SOC + PSD(3) + Exp + Pow + GenPow)
    # 12 decoupled/gently coupled vars: x0,x1 (Zero+NN), x2..x4 (SOC3), x5..x7 (Exp), x8..x10 (Pow), x11..x14 (GenPow), x15..x17 (PSD3)
    # Keep compact and strictly feasible with positive definite quadratic P = 0.1*I
    n7 = 16
    p_cp = list(range(n7 + 1))
    p_rv = list(range(n7))
    p_nz = [0.2] * n7
    # Rows: Zero(1): x0+x1=2; NN(2): x0>=0,x1>=0; SOC(3): (x2,x3,x4) in SOC;
    #       PSD(3) [6 rows]: diag(x5,x6,x7) >= I; Exp(3): (x8,x9,1) in Exp; Pow(3): (x10,x11,x12) in Pow(0.5);
    #       GenPow(4): (x13,x14,x15,0.5) in GenPow([0.5,0.5],2)
    # Map cleanly via simple -I slack placements
    m7 = 1 + 2 + 3 + 6 + 3 + 3 + 4
    rows7 = [[] for _ in range(n7)]
    def add7(col, row, val):
        rows7[col].append((row, val))
    # Zero(1): row 0
    add7(0, 0, 1.0); add7(1, 0, 1.0)
    # NN(2): rows 1,2
    add7(0, 1, -1.0); add7(1, 2, -1.0)
    # SOC(3): rows 3,4,5: s = (x2, x3, x4) + (2,0,0)
    add7(2, 3, -1.0); add7(3, 4, -1.0); add7(4, 5, -1.0)
    # PSD(3): rows 6..11 (diag at 6, 8, 11): s_diag = (x5, x6, x7) + (1,1,1)
    add7(5, 6, -1.0); add7(6, 8, -1.0); add7(7, 11, -1.0)
    # Exp(3): rows 12,13,14: (x8, x9, 1.0)
    add7(8, 12, -1.0); add7(9, 13, -1.0)
    # Pow(3): rows 15,16,17: (x10, x11, x12)
    add7(10, 15, -1.0); add7(11, 16, -1.0); add7(12, 17, -1.0)
    # GenPow([0.5,0.5], 2): rows 18,19,20,21: (x13, x14, x15, 0.25)
    add7(13, 18, -1.0); add7(14, 19, -1.0); add7(15, 20, -1.0)
    # Cross-link x0 into SOC/PSD so blocks interact
    add7(0, 3, -0.1); add7(1, 6, -0.1)
    cp7 = [0]; rv7 = []; nz7 = []
    for c in range(n7):
        for r, v in sorted(rows7[c]):
            rv7.append(r); nz7.append(v)
        cp7.append(len(rv7))
    b7 = [0.0] * m7
    b7[0] = 2.0
    b7[3] = 2.0
    b7[6] = 1.0; b7[8] = 1.0; b7[11] = 1.0
    b7[14] = 1.0
    b7[15] = 1.0; b7[16] = 1.0
    b7[18] = 1.5; b7[19] = 1.5; b7[21] = 0.25
    q7 = [-0.5, -0.2, 1.0, 0.1, -0.1, 0.5, 0.5, 0.5, -1.0, 0.5, 0.2, 0.2, -1.0, 0.2, 0.2, -0.8]
    mixed7_json = {
        "P": {"m": n7, "n": n7, "colptr": p_cp, "rowval": p_rv, "nzval": p_nz},
        "q": q7,
        "A": {"m": m7, "n": n7, "colptr": cp7, "rowval": rv7, "nzval": nz7},
        "b": b7,
        "cones": [
            {"ZeroConeT": 1},
            {"NonnegativeConeT": 2},
            {"SecondOrderConeT": 3},
            {"PSDTriangleConeT": 3},
            "ExponentialConeT",
            {"PowerConeT": 0.5},
            {"GenPowerConeT": [[0.5, 0.5], 2]},
        ],
    }

    return [
        {"id": "qp_canonical", "family": "QP", "wasm_req": {"scenario": "custom_json", "problem_json": json.dumps(qp_json)}, "problem_json": qp_json, "reps": 30},
        {"id": "lp_standard", "family": "LP", "wasm_req": {"scenario": "custom_json", "problem_json": json.dumps(lp_json)}, "problem_json": lp_json, "reps": 30},
        {"id": "socp_d20", "family": "SOCP", "wasm_req": {"scenario": "custom_json", "problem_json": json.dumps(socp_json)}, "problem_json": socp_json, "reps": 25},
        {"id": "exp_entropy_6", "family": "ExpCone", "wasm_req": {"scenario": "custom_json", "problem_json": json.dumps(exp_json)}, "problem_json": exp_json, "reps": 20},
        {"id": "pow_cone_06", "family": "PowerCone", "wasm_req": {"scenario": "custom_json", "problem_json": json.dumps(pow_json)}, "problem_json": pow_json, "reps": 30},
        {"id": "genpow_rust_panic_gp122", "family": "GenPow (Rust PANIC)", "wasm_req": {"scenario": "custom_json", "problem_json": json.dumps(genpow_json)}, "problem_json": genpow_json, "reps": 15},
        {"id": "sdp_maxcut_10x10", "family": "Dense SDP", "wasm_req": {"scenario": "custom_json", "problem_json": json.dumps(sdp10_json)}, "problem_json": sdp10_json, "reps": 15},
        {"id": "mixed_all_7_cones", "family": "All 7 Cones", "wasm_req": {"scenario": "custom_json", "problem_json": json.dumps(mixed7_json)}, "problem_json": mixed7_json, "reps": 20},
        {"id": "portfolio_socp_frontier", "family": "SOCP+Frontier", "wasm_req": {"scenario": "portfolio", "risk_aversion": 0.25, "max_volatility": 0.12, "max_weight": 0.45}, "problem_json": None, "reps": 15},
        {"id": "drone_mpc_horizon15", "family": "MPC QP (89x243)", "wasm_req": {"scenario": "mpc_2d_drone", "px": -3.0, "py": -1.5, "vx": 0.0, "vy": 0.0, "target_x": 2.8, "target_y": 1.5, "obs_x": 0.0, "obs_y": 0.1, "obs_r": 0.9, "obstacle_enabled": True}, "problem_json": None, "reps": 25},
        {"id": "sdp_chordal_chain_50", "family": "Chordal SDP 50x50", "wasm_req": {"scenario": "chordal_sdp", "graph": "chain", "size": 50, "merge_method": "clique_graph", "compact": True}, "problem_json": None, "reps": 10},
        {"id": "sdp_chordal_chain_100", "family": "Chordal SDP 100x100", "wasm_req": {"scenario": "chordal_sdp", "graph": "chain", "size": 100, "merge_method": "clique_graph", "compact": True}, "problem_json": None, "reps": 7},
    ]


NODE_BENCH_SCRIPT = r"""
import { readFileSync } from "node:fs";
import { performance } from "node:perf_hooks";

const wasmPath = process.argv[2];
const casesPath = process.argv[3];
const wasmBytes = readFileSync(wasmPath);
const cases = JSON.parse(readFileSync(casesPath, "utf-8"));
const textEncoder = new TextEncoder();
const textDecoder = new TextDecoder();

function makeImports() {
  return {
    spectest: { print_char: () => {} },
    __moonbit_time_unstable: {
      instant_now: () => performance.now(),
      instant_elapsed_as_secs_f64: (start) => (performance.now() - start) / 1000.0,
    },
  };
}

async function instantiate(bytes) {
  const { instance } = await WebAssembly.instantiate(bytes, makeImports());
  const ex = instance.exports;
  const memObj = ex.memory || ex["moonbit.memory"] || null;
  return {
    getLinearMb() {
      return memObj && memObj.buffer ? memObj.buffer.byteLength / (1024 * 1024) : 0.0;
    },
    solve(requestObj) {
      const payload = textEncoder.encode(JSON.stringify(requestObj));
      ex.input_reset();
      for (let i = 0; i < payload.length; i++) ex.input_push_byte(payload[i]);
      const t0 = performance.now();
      const outLen = ex.solve_request();
      const wallMs = performance.now() - t0;
      const outBytes = new Uint8Array(outLen);
      for (let i = 0; i < outLen; i++) outBytes[i] = ex.output_byte_at(i);
      const parsed = JSON.parse(textDecoder.decode(outBytes));
      parsed.wall_ms = wallMs;
      return parsed;
    },
  };
}

function pct(arr, q) {
  const s = [...arr].sort((a, b) => a - b);
  const idx = Math.min(s.length - 1, Math.max(0, Math.ceil(q * s.length) - 1));
  return s[idx];
}

const coldLoads = [];
let solver = null;
for (let i = 0; i < 5; i++) {
  const t0 = performance.now();
  solver = await instantiate(wasmBytes);
  coldLoads.push(performance.now() - t0);
}

const results = [];
let peakLinearMb = 0;
let peakHeapMb = 0;
for (const c of cases) {
  let last = null;
  for (let w = 0; w < 2; w++) last = solver.solve(c.wasm_req);
  const times = [];
  for (let r = 0; r < c.reps; r++) {
    last = solver.solve(c.wasm_req);
    times.push(last.wall_ms);
    const lm = solver.getLinearMb();
    if (lm > peakLinearMb) peakLinearMb = lm;
    const hm = process.memoryUsage().heapUsed / (1024 * 1024);
    if (hm > peakHeapMb) peakHeapMb = hm;
  }
  results.push({
    id: c.id,
    family: c.family,
    ok: Boolean(last.ok),
    status: last.status,
    iters: last.iterations ?? last.iters ?? null,
    certified: Boolean(last.certificate ? last.certificate.is_certified : last.ok),
    med_ms: Number(pct(times, 0.5).toFixed(3)),
    p95_ms: Number(pct(times, 0.95).toFixed(3)),
    min_ms: Number(Math.min(...times).toFixed(3)),
  });
}

const mem = process.memoryUsage();
console.log("JSON_OUT:" + JSON.stringify({
  node_version: process.version,
  cold_load_med_ms: Number(pct(coldLoads, 0.5).toFixed(3)),
  cold_load_p95_ms: Number(pct(coldLoads, 0.95).toFixed(3)),
  peak_linear_mem_mb: Number(peakLinearMb.toFixed(2)),
  peak_v8_heap_mb: Number(peakHeapMb.toFixed(2)),
  node_rss_mb: Number((mem.rss / (1024 * 1024)).toFixed(2)),
  results,
}));
"""


def run_node_target(wasm_path: Path, cases: list[dict]) -> dict:
    raw = wasm_path.read_bytes()
    gz = gzip.compress(raw, compresslevel=9)
    br = brotli_size(raw)
    script_src = NODE_BENCH_SCRIPT
    with tempfile.TemporaryDirectory(prefix="cb_wasm_bench_") as td:
        mjs = Path(td) / "bench.mjs"
        cjson = Path(td) / "cases.json"
        mjs.write_text(script_src, encoding="utf-8")
        cjson.write_text(json.dumps(cases), encoding="utf-8")
        p = subprocess.run(["node", str(mjs), str(wasm_path), str(cjson)], capture_output=True, text=True, check=True)
        parsed = None
        for ln in p.stdout.splitlines():
            if ln.startswith("JSON_OUT:"):
                parsed = json.loads(ln[len("JSON_OUT:"):])
        if parsed is None:
            raise RuntimeError(f"Node benchmark produced no JSON_OUT: {p.stdout} {p.stderr}")
    parsed["binary_bytes"] = len(raw)
    parsed["binary_kb"] = round(len(raw) / 1024.0, 2)
    parsed["gzip_bytes"] = len(gz)
    parsed["gzip_kb"] = round(len(gz) / 1024.0, 2)
    parsed["brotli_bytes"] = br
    parsed["brotli_kb"] = round(br / 1024.0, 2) if br is not None else None
    return parsed


def run_native_and_rust(cases: list[dict], judge_exe: Path) -> tuple[dict, dict | None]:
    native_map = {}
    rust_map = {}
    has_rust = True
    try:
        import numpy as np
        import scipy.sparse as sp
        import clarabel
    except ImportError:
        has_rust = False

    with tempfile.TemporaryDirectory(prefix="cb_nat_wasm_") as td:
        for c in cases:
            if c["problem_json"] is None:
                continue
            pjson = Path(td) / f"{c['id']}.json"
            ojson = Path(td) / f"{c['id']}_out.json"
            pjson.write_text(json.dumps(c["problem_json"]), encoding="utf-8")
            times_m = []
            last_rec = None
            for _ in range(5):
                subprocess.run(
                    [str(judge_exe), "--input", str(pjson), "--tol", "1e-8", "--time-limit", "15", "--json", str(ojson)],
                    capture_output=True, text=True, check=True,
                )
                last_rec = json.loads(ojson.read_text(encoding="utf-8"))["results"][0]
                times_m.append(float(last_rec["total_ms"]))
            times_m.sort()
            native_map[c["id"]] = {
                "status": last_rec["status"],
                "iters": int(last_rec["iters"]),
                "med_ms": round(times_m[len(times_m) // 2], 3),
                "verdict": last_rec["verdict"],
            }
            if has_rust:
                pj = c["problem_json"]
                P = sp.csc_matrix((pj["P"]["nzval"], pj["P"]["rowval"], pj["P"]["colptr"]), shape=(pj["P"]["m"], pj["P"]["n"]))
                A = sp.csc_matrix((pj["A"]["nzval"], pj["A"]["rowval"], pj["A"]["colptr"]), shape=(pj["A"]["m"], pj["A"]["n"]))
                q = np.array(pj["q"], dtype=np.float64)
                b = np.array(pj["b"], dtype=np.float64)
                cones = []
                for co in pj["cones"]:
                    if co == "ExponentialConeT":
                        cones.append(clarabel.ExponentialConeT())
                    elif "ZeroConeT" in co:
                        cones.append(clarabel.ZeroConeT(co["ZeroConeT"]))
                    elif "NonnegativeConeT" in co:
                        cones.append(clarabel.NonnegativeConeT(co["NonnegativeConeT"]))
                    elif "SecondOrderConeT" in co:
                        cones.append(clarabel.SecondOrderConeT(co["SecondOrderConeT"]))
                    elif "PSDTriangleConeT" in co:
                        cones.append(clarabel.PSDTriangleConeT(co["PSDTriangleConeT"]))
                    elif "PowerConeT" in co:
                        cones.append(clarabel.PowerConeT(co["PowerConeT"]))
                    elif "GenPowerConeT" in co:
                        cones.append(clarabel.GenPowerConeT(co["GenPowerConeT"][0], co["GenPowerConeT"][1]))
                st = clarabel.DefaultSettings()
                st.verbose = False
                # Run in subprocess so Rust GenPowerCone 1e12 panic doesn't abort our script!
                code = r"""
import json, sys, time, numpy as np, scipy.sparse as sp, clarabel
pj = json.load(open(sys.argv[1]))
P = sp.csc_matrix((pj["P"]["nzval"], pj["P"]["rowval"], pj["P"]["colptr"]), shape=(pj["P"]["m"], pj["P"]["n"]))
A = sp.csc_matrix((pj["A"]["nzval"], pj["A"]["rowval"], pj["A"]["colptr"]), shape=(pj["A"]["m"], pj["A"]["n"]))
q = np.array(pj["q"], dtype=np.float64); b = np.array(pj["b"], dtype=np.float64)
cones = []
for co in pj["cones"]:
    if co == "ExponentialConeT": cones.append(clarabel.ExponentialConeT())
    elif "ZeroConeT" in co: cones.append(clarabel.ZeroConeT(co["ZeroConeT"]))
    elif "NonnegativeConeT" in co: cones.append(clarabel.NonnegativeConeT(co["NonnegativeConeT"]))
    elif "SecondOrderConeT" in co: cones.append(clarabel.SecondOrderConeT(co["SecondOrderConeT"]))
    elif "PSDTriangleConeT" in co: cones.append(clarabel.PSDTriangleConeT(co["PSDTriangleConeT"]))
    elif "PowerConeT" in co: cones.append(clarabel.PowerConeT(co["PowerConeT"]))
    elif "GenPowerConeT" in co: cones.append(clarabel.GenPowerConeT(co["GenPowerConeT"][0], co["GenPowerConeT"][1]))
st = clarabel.DefaultSettings(); st.verbose = False
times = []
sol = None
for _ in range(7):
    t0 = time.perf_counter()
    s = clarabel.DefaultSolver(P, q, A, b, cones, st)
    sol = s.solve()
    times.append((time.perf_counter() - t0) * 1000.0)
times.sort()
print("JSON_OUT:" + json.dumps({"status": str(sol.status), "iters": int(sol.iterations), "med_ms": round(times[len(times)//2], 3)}))
"""
                rp = subprocess.run([sys.executable, "-c", code, str(pjson)], capture_output=True, text=True, timeout=15.0)
                if rp.returncode != 0:
                    err = (rp.stderr or rp.stdout)[-200:]
                    rust_map[c["id"]] = {"status": "PANIC" if "panic" in err.lower() else "ERROR", "med_ms": None, "error": err.strip()}
                else:
                    for ln in rp.stdout.splitlines():
                        if ln.startswith("JSON_OUT:"):
                            rust_map[c["id"]] = json.loads(ln[len("JSON_OUT:"):])
    return native_map, (rust_map if has_rust else None)


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", default=str(REPO_ROOT / "benchmarks/v100_linux_wasm/wasm_gc_benchmark.json"))
    args = ap.parse_args()

    env = os.environ.copy()
    env["PATH"] = os.path.expanduser("~/.moon/bin") + ":" + env.get("PATH", "")
    print("Building cmd/wasm_demo (--target wasm-gc --release & --target wasm --release) + cmd/judge_bench (--target native --release)...")
    subprocess.run(["moon", "build", "--target", "wasm-gc", "--release", "cmd/wasm_demo"], cwd=str(REPO_ROOT), env=env, check=True)
    subprocess.run(["moon", "build", "--target", "wasm", "--release", "cmd/wasm_demo"], cwd=str(REPO_ROOT), env=env, check=True)
    subprocess.run(["moon", "build", "--target", "native", "--release", "cmd/judge_bench"], cwd=str(REPO_ROOT), env=env, check=True)

    wasm_gc_path = REPO_ROOT / "_build/wasm-gc/release/build/cmd/wasm_demo/wasm_demo.wasm"
    wasm_lin_path = REPO_ROOT / "_build/wasm/release/build/cmd/wasm_demo/wasm_demo.wasm"
    judge_exe = REPO_ROOT / "_build/native/release/build/cmd/judge_bench/judge_bench.exe"

    cases = make_12_workloads()
    wgc = run_node_target(wasm_gc_path, cases)
    wlin = run_node_target(wasm_lin_path, cases)
    native_map, rust_map = run_native_and_rust(cases, judge_exe)

    # Merge side-by-side table
    rows = []
    wgc_by_id = {r["id"]: r for r in wgc["results"]}
    wlin_by_id = {r["id"]: r for r in wlin["results"]}
    for c in cases:
        cid = c["id"]
        rows.append({
            "id": cid,
            "family": c["family"],
            "wasm_gc": wgc_by_id[cid],
            "wasm_linear": wlin_by_id[cid],
            "native_mbt": native_map.get(cid),
            "rust_clarabel": rust_map.get(cid) if rust_map else None,
        })

    payload = {
        "suite": "wasm_gc_vs_wasm_linear_vs_native_vs_rust_12",
        "platform": f"{platform.system()} {platform.machine()}",
        "node_version": wgc["node_version"],
        "binaries": {
            "wasm_gc": {
                "raw_bytes": wgc["binary_bytes"], "raw_kb": wgc["binary_kb"],
                "gzip_bytes": wgc["gzip_bytes"], "gzip_kb": wgc["gzip_kb"],
                "brotli_bytes": wgc["brotli_bytes"], "brotli_kb": wgc["brotli_kb"],
                "cold_load_med_ms": wgc["cold_load_med_ms"], "cold_load_p95_ms": wgc["cold_load_p95_ms"],
                "peak_linear_mem_mb": wgc["peak_linear_mem_mb"], "peak_v8_heap_mb": wgc["peak_v8_heap_mb"], "node_rss_mb": wgc["node_rss_mb"],
            },
            "wasm_linear": {
                "raw_bytes": wlin["binary_bytes"], "raw_kb": wlin["binary_kb"],
                "gzip_bytes": wlin["gzip_bytes"], "gzip_kb": wlin["gzip_kb"],
                "brotli_bytes": wlin["brotli_bytes"], "brotli_kb": wlin["brotli_kb"],
                "cold_load_med_ms": wlin["cold_load_med_ms"], "cold_load_p95_ms": wlin["cold_load_p95_ms"],
                "peak_linear_mem_mb": wlin["peak_linear_mem_mb"], "peak_v8_heap_mb": wlin["peak_v8_heap_mb"], "node_rss_mb": wlin["node_rss_mb"],
            },
        },
        "rows": rows,
    }
    out_p = Path(args.out)
    out_p.parent.mkdir(parents=True, exist_ok=True)
    out_p.write_text(json.dumps(payload, indent=2), encoding="utf-8")

    print(f"\n=== WASM-GC & LINEAR WASM BENCHMARK ({payload['platform']}, Node {payload['node_version']}) ===")
    print(
        f"  wasm-gc     : raw={wgc['binary_kb']:.1f} KB, gzip={wgc['gzip_kb']:.1f} KB, brotli={wgc['brotli_kb']} KB, "
        f"cold_load={wgc['cold_load_med_ms']:.2f} ms, linear_mem={wgc['peak_linear_mem_mb']:.2f} MB"
    )
    print(
        f"  wasm-linear : raw={wlin['binary_kb']:.1f} KB, gzip={wlin['gzip_kb']:.1f} KB, brotli={wlin['brotli_kb']} KB, "
        f"cold_load={wlin['cold_load_med_ms']:.2f} ms, linear_mem={wlin['peak_linear_mem_mb']:.2f} MB"
    )
    for r in rows:
        g = r["wasm_gc"]; l = r["wasm_linear"]; n = r["native_mbt"]; ru = r["rust_clarabel"]
        n_s = f"{n['med_ms']:6.3f}ms" if n else "   n/a  "
        r_s = (f"{ru['med_ms']:6.3f}ms" if ru and ru.get("med_ms") is not None else (f"{ru['status']:>8s}" if ru else "   n/a  "))
        print(f"  {r['id']:24s} ({r['family']:18s}) | wasm-gc={g['med_ms']:6.3f}ms ({g['status']}) | wasm={l['med_ms']:6.3f}ms | native={n_s} | rust={r_s}")
    print(f"Saved {out_p}")
    return 0 if all(r["wasm_gc"]["ok"] and r["wasm_linear"]["ok"] for r in rows) else 1


if __name__ == "__main__":
    sys.exit(main())
