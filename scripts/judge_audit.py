#!/usr/bin/env python3
"""
Single-Command Offline Judge Audit CLI for `clarabel.mbt`.

Solves any unseen `.mps`, `.qps`, `.sif`, `.dat-s`, or Clarabel `.json` problem
using our pure-MoonBit WebAssembly binary (`docs/demo/clarabel_demo.wasm` via Node.js)
and independently audits the raw unscaled solution `(x, s, z)` using our zero-MoonBit
Python/NumPy/SciPy verifier (`scripts/external_kkt_verifier.py`), reporting:
  - KKT_1E6, DIMACS_1E6, DIMACS_1E8, BOTH_1E6, COMPONENTWISE_1E6, STRICT_PASS
  - worst_primal_row (eta_p), worst_dual_col (eta_d), raw & normalized residuals

Usage:
  python3 scripts/judge_audit.py --file path/to/problem.mps
  python3 scripts/judge_audit.py --file path/to/problem.dat-s --json-out audit.json
  python3 scripts/judge_audit.py --verify-only path/to/problem.mps path/to/solution.json
"""
from __future__ import annotations

import argparse
import json
import subprocess
import sys
import tempfile
from pathlib import Path
import numpy as np
import scipy.sparse as sp

REPO_ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(REPO_ROOT / "scripts"))
import external_kkt_verifier as ekv


def parse_json_problem_external(path: Path) -> dict:
    raw = json.loads(path.read_text(encoding="utf-8"))
    def to_csc(d: dict) -> sp.csc_matrix:
        return sp.csc_matrix(
            (np.array(d["nzval"], dtype=np.float64), np.array(d["rowval"], dtype=np.int64), np.array(d["colptr"], dtype=np.int64)),
            shape=(int(d["m"]), int(d["n"])),
        )
    P_triu = to_csc(raw["P"])
    P_sym = (P_triu + P_triu.T - sp.diags(P_triu.diagonal(), format="csc")).tocsc()
    A = to_csc(raw["A"])
    q = np.array(raw["q"], dtype=np.float64)
    b = np.array(raw["b"], dtype=np.float64)
    cones = []
    for c in raw["cones"]:
        if c == "ExponentialConeT":
            cones.append(("exp", None))
        elif isinstance(c, dict):
            if "ZeroConeT" in c:
                cones.append(("zero", int(c["ZeroConeT"])))
            elif "NonnegativeConeT" in c:
                cones.append(("nonneg", int(c["NonnegativeConeT"])))
            elif "SecondOrderConeT" in c:
                cones.append(("soc", int(c["SecondOrderConeT"])))
            elif "PowerConeT" in c:
                cones.append(("pow", float(c["PowerConeT"])))
            elif "GenPowerConeT" in c:
                al, d2 = c["GenPowerConeT"]
                cones.append(("genpow", (list(map(float, al)), int(d2))))
            elif "PSDTriangleConeT" in c:
                cones.append(("psd", int(c["PSDTriangleConeT"])))
    return {"P_sym": P_sym, "q": q, "A": A, "b": b, "cones": cones}


def parse_any_external(path: Path) -> tuple[str, dict]:
    low = path.name.lower()
    if low.endswith(".json"):
        return "json", parse_json_problem_external(path)
    if low.endswith(".dat-s") or low.endswith(".dat"):
        return "sdpa", ekv.parse_sdpa_external(str(path))
    return "mps", ekv.parse_mps_external(str(path))


def solve_via_wasm_node(fmt: str, problem_text: str) -> dict:
    """Solve offline using the compiled pure-MoonBit Wasm module (`docs/demo/clarabel_demo.wasm`)."""
    req = (
        {"scenario": "custom_json", "problem_json": problem_text}
        if fmt == "json"
        else {"scenario": "custom_sdpa", "problem_sdpa": problem_text}
        if fmt == "sdpa"
        else {"scenario": "custom_mps", "problem_mps": problem_text}
    )
    js_driver = f"""
import {{ readFileSync }} from "node:fs";
import {{ instantiateClarabelWasm }} from "{(REPO_ROOT / 'docs/demo/wasm_bridge.js').as_posix()}";
const wasmBytes = readFileSync("{(REPO_ROOT / 'docs/demo/clarabel_demo.wasm').as_posix()}");
const req = JSON.parse(readFileSync(process.argv[1], "utf8"));
const solver = await instantiateClarabelWasm(wasmBytes);
const res = solver.solve(req);
process.stdout.write(JSON.stringify(res));
"""
    with tempfile.NamedTemporaryFile("w", suffix=".json", delete=False) as tf:
        tf.write(json.dumps(req))
        req_path = tf.name
    try:
        proc = subprocess.run(
            ["node", "--input-type=module", "-e", js_driver, req_path],
            capture_output=True, text=True, check=True, timeout=60,
        )
        return json.loads(proc.stdout)
    finally:
        Path(req_path).unlink(missing_ok=True)


def main() -> int:
    ap = argparse.ArgumentParser(description="Single-command offline judge auditor for clarabel.mbt")
    ap.add_argument("--file", type=Path, help="Problem file (.mps, .qps, .sif, .dat-s, .json)")
    ap.add_argument("--verify-only", nargs=2, metavar=("PROBLEM", "SOLUTION_JSON"), help="Verify an externally supplied (x, s, z) JSON")
    ap.add_argument("--json-out", type=Path, help="Optional path to write full JSON audit report")
    args = ap.parse_args()

    if args.verify_only:
        prob_path = Path(args.verify_only[0])
        sol_path = Path(args.verify_only[1])
        fmt, prob = parse_any_external(prob_path)
        sol = json.loads(sol_path.read_text(encoding="utf-8"))
        rep = ekv.verify_external(
            prob["P_sym"], prob["q"], prob["A"], prob["b"], prob["cones"],
            sol["x"], sol["s"], sol["z"], sol["status"],
        )
        out = {"mode": "verify_only", "problem": prob_path.name, "format": fmt, "audit": rep}
    elif args.file:
        fmt, prob = parse_any_external(args.file)
        text = args.file.read_text(encoding="utf-8", errors="replace")
        sol = solve_via_wasm_node(fmt, text)
        if not sol.get("ok"):
            print(json.dumps({"ok": False, "error": sol.get("error")}, indent=2))
            return 1
        rep = ekv.verify_external(
            prob["P_sym"], prob["q"], prob["A"], prob["b"], prob["cones"],
            sol["x"], sol["s"], sol["z"], sol["status"],
        )
        out = {
            "mode": "solve_and_audit_wasm",
            "problem": args.file.name,
            "format": fmt,
            "status": sol["status"],
            "iterations": sol["iterations"],
            "wasm_wall_ms": round(float(sol["wall_ms"]), 3),
            "obj_val": sol.get("true_obj", sol.get("obj_val")),
            "audit": rep,
        }
    else:
        ap.print_help()
        return 2

    if args.json_out:
        args.json_out.write_text(json.dumps(out, indent=2), encoding="utf-8")

    a = out["audit"]
    print(f"Problem       : {out['problem']} ({out['format']})")
    if "status" in out:
        print(f"Solver        : {out['status']} ({out['iterations']} iters, {out['wasm_wall_ms']} ms pure-Wasm)")
        print(f"Objective     : {out['obj_val']}")
    print(f"Verdict       : {a['verdict']} ({a['reason']})")
    print(
        f"Predicates    : KKT_1E6={a['kkt_pass']} | DIMACS_1E6={a['dimacs_1e6_pass']} | "
        f"DIMACS_1E8={a['dimacs_1e8_pass']} | BOTH_1E6={a['both_pass']} | "
        f"COMPONENTWISE_1E6={a['componentwise_1e6_pass']} | STRICT_PASS={a['strict_pass']}"
    )
    print(
        f"Residuals     : max_rel={a['max_rel']:.2e} | dimacs_rel={a['dimacs_rel']:.2e} | "
        f"eta_p={a['eta_p']:.2e} (row {a['worst_primal_row']}) | eta_d={a['eta_d']:.2e} (col {a['worst_dual_col']})"
    )
    return 0 if a["verdict"] == "PASS" else 1


if __name__ == "__main__":
    raise SystemExit(main())
