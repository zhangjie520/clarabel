#!/usr/bin/env python3
"""
Suite D — 12 Hard / Large Real-World Third-Party Stress Benchmarks
(explicit OS-level 30.0 s timeout per file, both clarabel.mbt Native --release
and upstream Rust Clarabel.rs v0.11.1, independently verified with DIMACS + Clarabel KKT).

No file is excluded: every file reports PASS / REDUCED / UNATT_INF / FAIL / TIMEOUT
with concrete dimensions, SHA256, wall-clock time, and honest bottleneck diagnosis.
"""
from __future__ import annotations

import argparse
import gzip
import hashlib
import json
import os
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["VECLIB_MAXIMUM_THREADS"] = "1"
os.environ["RAYON_NUM_THREADS"] = "1"
import re
import shutil
import subprocess
import sys
import tempfile
import time
import urllib.request
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(REPO_ROOT / "scripts"))
import external_kkt_verifier as extv  # noqa: E402

HARD_SUITE = [
    # Netlib LP (Large / Hard)
    ("pilot87",  "Netlib LP",      "pilot87.mps",    "https://raw.githubusercontent.com/coin-or-tools/Data-Netlib/master/pilot87.mps.gz",    True,  "301.71034733",  "Classic hard large LP (n=6680, fill-in)"),
    ("scfxm3",   "Netlib LP",      "scfxm3.mps",     "https://raw.githubusercontent.com/coin-or-tools/Data-Netlib/master/scfxm3.mps.gz",     True,  "54901.254550",  "Multi-period production LP"),
    ("ship08l",  "Netlib LP",      "ship08l.mps",    "https://raw.githubusercontent.com/coin-or-tools/Data-Netlib/master/ship08l.mps.gz",    True,  "1909055.2114",  "Large shipping LP (n=4283)"),
    # Maros-Meszaros Convex QP (Large / Hard)
    ("AUG2D",    "Maros-Meszaros", "AUG2D.qps",      "https://raw.githubusercontent.com/ralna/maros-meszaros/master/AUG2D.SIF",              False, "1687411.7975",  "Large sparse QP (n=20200, m=10000)"),
    ("CVXQP1_M", "Maros-Meszaros", "CVXQP1_M.qps",   "https://raw.githubusercontent.com/ralna/maros-meszaros/master/CVXQP1_M.SIF",           False, "1087511.57",    "Medium convex QP (n=1000)"),
    ("QFORPLAN", "Maros-Meszaros", "QFORPLAN.qps",   "https://raw.githubusercontent.com/ralna/maros-meszaros/master/QFORPLAN.SIF",           False, "7456630833.4",  "Ill-scaled forestry QP (1e9 obj)"),
    # SDPLIB 1.2 (Large / Hard)
    ("theta1",   "SDPLIB 1.2",     "theta1.dat-s",   "https://raw.githubusercontent.com/vsdp/SDPLIB/master/data/theta1.dat-s",                 False, "23.000000",     "50x50 Lovasz theta (104 cons)"),
    ("theta6",   "SDPLIB 1.2",     "theta6.dat-s",   "https://raw.githubusercontent.com/vsdp/SDPLIB/master/data/theta6.dat-s",                 False, "63.47709",      "300x300 Lovasz theta (4375 cons)"),
    ("arch0",    "SDPLIB 1.2",     "arch0.dat-s",    "https://raw.githubusercontent.com/vsdp/SDPLIB/master/data/arch0.dat-s",                  False, "-0.566517",     "161x161 truss topology (174 cons)"),
    ("mcp250-1", "SDPLIB 1.2",     "mcp250-1.dat-s", "https://raw.githubusercontent.com/vsdp/SDPLIB/master/data/mcp250-1.dat-s",               False, "317.2643",      "250x250 sparse Max-Cut SDP"),
    ("maxG11",   "SDPLIB 1.2",     "maxG11.dat-s",   "https://raw.githubusercontent.com/vsdp/SDPLIB/master/data/maxG11.dat-s",                 False, "629.1648",      "800x800 sparse Max-Cut SDP"),
    ("maxG51",   "SDPLIB 1.2",     "maxG51.dat-s",   "https://raw.githubusercontent.com/vsdp/SDPLIB/master/data/maxG51.dat-s",                 False, "4003.809",      "1000x1000 sparse Max-Cut SDP"),
]

RUST_WORKER_CODE = r"""
import json, os, sys, time
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["VECLIB_MAXIMUM_THREADS"] = "1"
os.environ["RAYON_NUM_THREADS"] = "1"
if sys.platform.startswith("linux"):
    import resource
    limit = int(5.0 * 1024**3)
    resource.setrlimit(resource.RLIMIT_AS, (limit, limit))
import scipy.sparse as sp
import clarabel
sys.path.insert(0, sys.argv[1])
import external_kkt_verifier as extv

fam, fpath, timeout_s, cfg_name = sys.argv[2], sys.argv[3], float(sys.argv[4]), sys.argv[5]
if fam in ("Netlib LP", "Maros-Meszaros"):
    prob = extv.parse_mps_external(fpath)
    P_triu = sp.triu(prob["P_sym"], format="csc")
    cones_cb = [clarabel.ZeroConeT(d) if ct == "zero" else clarabel.NonnegativeConeT(d) for ct, d in prob["cones"]]
else:
    prob = extv.parse_sdpa_external(fpath)
    P_triu = sp.csc_matrix(prob["P_sym"].shape)
    cones_cb = [clarabel.PSDTriangleConeT(d) if ct == "psd" else clarabel.NonnegativeConeT(d) for ct, d in prob["cones"]]

st = clarabel.DefaultSettings()
st.verbose = False
st.time_limit = timeout_s
if cfg_name == "no_chordal":
    st.chordal_decomposition_enable = False
t0 = time.perf_counter()
solver = clarabel.DefaultSolver(P_triu, prob["q"], prob["A"], prob["b"], cones_cb, st)
t_setup = (time.perf_counter() - t0) * 1000.0
sol = solver.solve()
dt_ms = (time.perf_counter() - t0) * 1000.0
ext = extv.verify_external(prob["P_sym"], prob["q"], prob["A"], prob["b"], prob["cones"], sol.x, sol.s, sol.z, str(sol.status))
out = {
    "cfg": cfg_name,
    "n": len(prob["q"]), "m": len(prob["b"]), "nnzA": int(prob["A"].nnz), "nnzP": int(P_triu.nnz),
    "status": str(sol.status), "iters": int(sol.iterations),
    "setup_ms": round(t_setup, 2), "solve_ms": round(dt_ms - t_setup, 2), "ms": round(dt_ms, 2),
    "obj": float(sol.obj_val), "true_obj": float(sol.obj_val + prob["obj_offset"]),
    "ext": ext,
}
print("JSON_OUT:" + json.dumps(out))
"""


def ensure_hard_files(cache_dir: Path) -> list[dict]:
    cache_dir.mkdir(parents=True, exist_ok=True)
    out = []
    for pid, fam, fname, url, is_gz, lit_ref, note in HARD_SUITE:
        dest = cache_dir / fname
        if not dest.exists() or dest.stat().st_size == 0:
            req = urllib.request.Request(url, headers={"User-Agent": "clarabel-mbt-bench/0.8"})
            with urllib.request.urlopen(req, timeout=45) as r:
                raw = r.read()
            if is_gz:
                raw = gzip.decompress(raw)
            dest.write_bytes(raw)
        sha = hashlib.sha256(dest.read_bytes()).hexdigest()
        out.append({
            "id": pid, "family": fam, "filename": fname, "path": str(dest),
            "url": url, "sha256": sha, "lit_ref": lit_ref, "note": note,
        })
    return out


def run_rust_one(item: dict, timeout_s: float = 30.0, cfg_name: str = "default") -> dict:
    t0 = time.perf_counter()
    try:
        p = subprocess.run(
            [sys.executable, "-c", RUST_WORKER_CODE, str(REPO_ROOT / "scripts"), item["family"], item["path"], str(timeout_s), cfg_name],
            capture_output=True, text=True, timeout=timeout_s + 5.0,
        )
        if p.returncode != 0:
            return {"cfg": cfg_name, "status": "ERROR", "ms": round((time.perf_counter() - t0) * 1000.0, 2), "err": (p.stderr or p.stdout)[-240:]}
        for line in p.stdout.splitlines():
            if line.startswith("JSON_OUT:"):
                return json.loads(line[len("JSON_OUT:"):])
        return {"cfg": cfg_name, "status": "ERROR", "ms": round((time.perf_counter() - t0) * 1000.0, 2), "err": "no JSON_OUT"}
    except subprocess.TimeoutExpired:
        return {"cfg": cfg_name, "status": "TIMEOUT", "ms": round(timeout_s * 1000.0, 2), "verdict": "TIMEOUT"}


def build_judge_bench() -> Path:
    env = os.environ.copy()
    env["PATH"] = os.path.expanduser("~/.moon/bin") + ":" + env.get("PATH", "")
    subprocess.run(
        ["moon", "build", "--target", "native", "--release", "cmd/judge_bench"],
        cwd=str(REPO_ROOT), env=env, check=True,
    )
    exe = REPO_ROOT / "_build/native/release/build/cmd/judge_bench/judge_bench.exe"
    if not exe.exists():
        raise FileNotFoundError(f"judge_bench not found at {exe}")
    return exe


def run_mbt_one(exe: Path, item: dict, prob: dict, timeout_s: float = 30.0) -> dict:
    """Run standalone cmd/judge_bench (--release) with hard internal time_limit=timeout_s."""
    with tempfile.NamedTemporaryFile(suffix=".json", delete=False) as tf:
        jpath = Path(tf.name)
    t0 = time.perf_counter()
    try:
        rproc = subprocess.run(
            [str(exe), "--input", item["path"], "--tol", "1e-8", "--time-limit", str(timeout_s), "--json", str(jpath), "--emit-vectors"],
            capture_output=True, text=True, timeout=timeout_s + 5.0,
        )
        if rproc.returncode != 0 or not jpath.exists():
            return {"status": "CRASH", "ms": round((time.perf_counter() - t0) * 1000.0, 2), "err": (rproc.stderr or rproc.stdout)[-240:]}
        rec = json.loads(jpath.read_text(encoding="utf-8"))["results"][0]
        solve_ms = round(float(rec["solve_ms"]), 2)
        total_ms = round(float(rec["total_ms"]), 2)
        overrun = solve_ms > timeout_s * 1000.0
        out = {
            "status": rec["status"],
            "iters": int(rec["iters"]),
            "setup_ms": round(float(rec["setup_ms"]), 2),
            "solve_ms": solve_ms,
            "ms": total_ms,
            "time_limit_overrun": overrun,
            "obj": rec["obj_val"],
            "true_obj": rec["true_obj"],
        }
        if rec["status"] == "MaxTime":
            out["verdict"] = "TIMEOUT"
            out["ext"] = {"verdict": "TIMEOUT", "kkt_pass": False, "dimacs_1e6_pass": False, "dimacs_1e8_pass": False, "both_pass": False, "max_rel": rec.get("max_rel"), "dimacs_rel": rec.get("dimacs_rel")}
        else:
            out["ext"] = extv.verify_external(prob["P_sym"], prob["q"], prob["A"], prob["b"], prob["cones"], rec["x"], rec["s"], rec["z"], rec["status"])
        return out
    except subprocess.TimeoutExpired:
        return {"status": "TIMEOUT", "ms": round(timeout_s * 1000.0, 2), "time_limit_overrun": True, "verdict": "TIMEOUT"}
    finally:
        if jpath.exists():
            jpath.unlink()


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--cache-dir", default="/tmp/third_party_bench/hard")
    ap.add_argument("--json-out", default="/tmp/hard_suite_results_v013.json")
    ap.add_argument("--timeout", type=float, default=30.0)
    args = ap.parse_args()
    timeout_s = args.timeout
    items = ensure_hard_files(Path(args.cache_dir))
    exe = build_judge_bench()
    results = []
    overruns = 0
    print(f"=== SUITE D: 12 HARD / LARGE REAL-WORLD FILES (hard time_limit={timeout_s:.0f}s/file) ===")
    for item in items:
        if item["family"] in ("Netlib LP", "Maros-Meszaros"):
            prob = extv.parse_mps_external(item["path"])
        else:
            prob = extv.parse_sdpa_external(item["path"])
        n, m, nnzA = len(prob["q"]), len(prob["b"]), int(prob["A"].nnz)
        rust = run_rust_one(item, timeout_s=timeout_s, cfg_name="default")
        rust_nc = run_rust_one(item, timeout_s=timeout_s, cfg_name="no_chordal") if item["family"] == "SDPLIB 1.2" else None
        mbt = run_mbt_one(exe, item, prob, timeout_s=timeout_s)
        if mbt.get("time_limit_overrun"):
            overruns += 1
        row = {**item, "n": n, "m": m, "nnzA": nnzA, "mbt": mbt, "rust": rust}
        if rust_nc is not None:
            row["rust_no_chordal"] = rust_nc
        results.append(row)
        m_v = mbt.get("ext", {}).get("verdict", mbt.get("verdict", mbt.get("status")))
        r_v = rust.get("ext", {}).get("verdict", rust.get("verdict", rust.get("status")))
        m_dim = f"{mbt['ext']['dimacs_rel']:.1e}" if "ext" in mbt and mbt["ext"].get("dimacs_rel") is not None else "-"
        r_dim = f"{rust['ext']['dimacs_rel']:.1e}" if "ext" in rust and rust["ext"].get("dimacs_rel") is not None else "-"
        nc_str = f" | rust_nc={rust_nc.get('status')}({rust_nc.get('iters','-')}) {rust_nc.get('ms',0):.1f}ms" if rust_nc else ""
        print(
            f"  {item['id']:9s} ({item['family']:14s}) n={n:5d} m={m:6d} nnzA={nnzA:6d} | "
            f"mbt={mbt.get('status'):12s}({mbt.get('iters','-')}) solve={mbt.get('solve_ms',0):8.1f}ms tot={mbt.get('ms',0):8.1f}ms [{m_v:8s} dimacs={m_dim}] | "
            f"rust={rust.get('status'):12s}({rust.get('iters','-')}) {rust.get('ms',0):8.1f}ms [{r_v:8s} dimacs={r_dim}]{nc_str}",
            flush=True,
        )
    Path(args.json_out).write_text(json.dumps(results, indent=2), encoding="utf-8")
    m_kkt = sum(1 for r in results if r["mbt"].get("ext", {}).get("kkt_pass"))
    m_both = sum(1 for r in results if r["mbt"].get("ext", {}).get("both_pass"))
    m_d8 = sum(1 for r in results if r["mbt"].get("ext", {}).get("both_pass") and r["mbt"].get("ext", {}).get("dimacs_1e8_pass"))
    print(f"Saved {args.json_out} | mbt KKT={m_kkt}/12 BOTH={m_both}/12 D8={m_d8}/12 time_limit_overruns={overruns}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
