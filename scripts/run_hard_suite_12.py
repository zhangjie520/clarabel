#!/usr/bin/env python3
"""
Suite D — 12 Hard / Large Real-World Third-Party Stress Benchmarks
(explicit OS-level 30.0 s timeout per file, both clarabel.mbt Native --release
and upstream Rust Clarabel.rs v0.11.1, independently verified with DIMACS + Clarabel KKT).

No file is excluded: every file reports PASS / REDUCED / UNATT_INF / FAIL / TIMEOUT
with concrete dimensions, SHA256, wall-clock time, and honest bottleneck diagnosis.
"""
from __future__ import annotations

import gzip
import hashlib
import json
import os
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
import json, sys, time
import scipy.sparse as sp
import clarabel
sys.path.insert(0, sys.argv[1])
import external_kkt_verifier as extv

fam, fpath, timeout_s = sys.argv[2], sys.argv[3], float(sys.argv[4])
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
t0 = time.perf_counter()
solver = clarabel.DefaultSolver(P_triu, prob["q"], prob["A"], prob["b"], cones_cb, st)
sol = solver.solve()
dt_ms = (time.perf_counter() - t0) * 1000.0
ext = extv.verify_external(prob["P_sym"], prob["q"], prob["A"], prob["b"], prob["cones"], sol.x, sol.s, sol.z, str(sol.status))
out = {
    "n": len(prob["q"]), "m": len(prob["b"]), "nnzA": int(prob["A"].nnz), "nnzP": int(P_triu.nnz),
    "status": str(sol.status), "iters": int(sol.iterations), "ms": round(dt_ms, 2),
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


def run_rust_one(item: dict, timeout_s: float = 30.0) -> dict:
    t0 = time.perf_counter()
    try:
        p = subprocess.run(
            [sys.executable, "-c", RUST_WORKER_CODE, str(REPO_ROOT / "scripts"), item["family"], item["path"], str(timeout_s)],
            capture_output=True, text=True, timeout=timeout_s + 2.0,
        )
        if p.returncode != 0:
            return {"status": "ERROR", "ms": round((time.perf_counter() - t0) * 1000.0, 2), "err": (p.stderr or p.stdout)[-240:]}
        for line in p.stdout.splitlines():
            if line.startswith("JSON_OUT:"):
                return json.loads(line[len("JSON_OUT:"):])
        return {"status": "ERROR", "ms": round((time.perf_counter() - t0) * 1000.0, 2), "err": "no JSON_OUT"}
    except subprocess.TimeoutExpired:
        return {"status": "TIMEOUT", "ms": round(timeout_s * 1000.0, 2), "verdict": "TIMEOUT"}


def run_mbt_one(item: dict, prob: dict, timeout_s: float = 30.0) -> dict:
    """Compile once in a tiny temp workspace and run with strict OS timeout=timeout_s."""
    tmp_dir = tempfile.mkdtemp(prefix=f"cb_hard_{item['id']}_")
    try:
        bench_dir = os.path.join(tmp_dir, "bench")
        cmd_dir = os.path.join(bench_dir, "cmd")
        os.makedirs(cmd_dir, exist_ok=True)
        mod_txt = (REPO_ROOT / "moon.mod").read_text(encoding="utf-8")
        m_ver = re.search(r'version\s*=\s*"([^"]+)"', mod_txt)
        pkg_ver = m_ver.group(1) if m_ver else "0.8.0"
        Path(tmp_dir, "moon.work").write_text(f'members = [\n  "bench",\n  "{REPO_ROOT}",\n]\n', encoding="utf-8")
        Path(bench_dir, "moon.mod").write_text(
            f'name = "local/hard_bench"\nversion = "0.1.0"\nimport {{\n  "zhangjie520/clarabel@{pkg_ver}",\n}}\n',
            encoding="utf-8",
        )
        Path(cmd_dir, "moon.pkg").write_text(
            'import {\n  "zhangjie520/clarabel",\n  "moonbitlang/core/bench",\n}\n\npkgtype(kind: "executable")\n',
            encoding="utf-8",
        )

        # Chunk raw file into pieces of <=1500 lines to keep C compiler fast even for 3.6MB AUG2D.qps!
        raw_lines = Path(item["path"]).read_text(encoding="utf-8", errors="replace").splitlines()
        chunk_sz = 1500
        n_chunks = max(1, (len(raw_lines) + chunk_sz - 1) // chunk_sz)
        for ci in range(n_chunks):
            seg = raw_lines[ci * chunk_sz : (ci + 1) * chunk_sz]
            body = "\n".join("  #|" + ln.rstrip("\r") for ln in seg)
            Path(cmd_dir, f"chunk_{ci:02d}.mbt").write_text(
                f"///|\nfn raw_chunk_{ci:02d}() -> String {{\n{body}\n}}\n",
                encoding="utf-8",
            )

        join_expr = "\n".join(f"  sb.write_string(raw_chunk_{ci:02d}()); sb.write_char('\\n')" for ci in range(n_chunks))
        is_sdpa = item["family"] == "SDPLIB 1.2"
        parse_and_solve = (
            f"""
  let sp = @clarabel.parse_sdpa(raw) catch {{
    e => {{ println("ERR|" + e.to_string()); return }}
  }}
  let st = @clarabel.DefaultSettings::default()
  st.time_limit = {timeout_s}
  let t0 = @bench.monotonic_clock_start()
  let solver = sp.to_solver(settings=st) catch {{
    e => {{ println("ERR|" + e.to_string()); return }}
  }}
  solver.solve()
  let dt_ms = @bench.monotonic_clock_end(t0) / 1000.0
  let sol = solver.solution
  let true_obj = sol.obj_val
"""
            if is_sdpa
            else f"""
  let mp = @clarabel.parse_mps(raw) catch {{
    e => {{ println("ERR|" + e.to_string()); return }}
  }}
  let st = @clarabel.DefaultSettings::default()
  st.time_limit = {timeout_s}
  let t0 = @bench.monotonic_clock_start()
  let solver = mp.to_solver(settings=st) catch {{
    e => {{ println("ERR|" + e.to_string()); return }}
  }}
  solver.solve()
  let dt_ms = @bench.monotonic_clock_end(t0) / 1000.0
  let sol = solver.solution
  let true_obj = mp.true_objective(sol.obj_val)
"""
        )
        main_code = f"""///|
fn join_vec(v : ArrayView[Double]) -> String {{
  let sb = StringBuilder()
  for i in 0..<v.length() {{
    if i > 0 {{ sb.write_char(',') }}
    sb.write_string(v[i].to_string())
  }}
  sb.to_string()
}}

///|
fn main {{
  let sb = StringBuilder()
{join_expr}
  let raw = sb.to_string()
{parse_and_solve}
  println("OK|" + sol.status.to_string() + "|" + sol.iterations.to_string() + "|" + dt_ms.to_string() + "|" + sol.obj_val.to_string() + "|" + true_obj.to_string())
  println("VEC|" + join_vec(sol.x[:]) + "|" + join_vec(sol.s[:]) + "|" + join_vec(sol.z[:]))
}}
"""
        Path(cmd_dir, "main.mbt").write_text(main_code, encoding="utf-8")

        env = os.environ.copy()
        env["PATH"] = os.path.expanduser("~/.moon/bin") + ":" + env.get("PATH", "")
        # Step 1: Build binary cleanly (compile time NOT charged to solve budget!)
        bproc = subprocess.run(
            ["moon", "build", "--target", "native", "--release", "bench/cmd"],
            cwd=tmp_dir, env=env, capture_output=True, text=True, timeout=120,
        )
        if bproc.returncode != 0:
            return {"status": "BUILD_ERR", "ms": 0.0, "err": bproc.stderr[-300:]}
        exe = Path(tmp_dir) / "_build/native/release/build/bench/cmd/cmd.exe"
        if not exe.exists():
            cands = list((Path(tmp_dir) / "_build/native/release").rglob("*.exe"))
            exe = cands[0] if cands else exe

        # Step 2: Run compiled binary with strict OS-level timeout = timeout_s!
        t0 = time.perf_counter()
        try:
            rproc = subprocess.run([str(exe)], cwd=tmp_dir, capture_output=True, text=True, timeout=timeout_s + 1.0)
        except subprocess.TimeoutExpired:
            return {"status": "TIMEOUT", "ms": round(timeout_s * 1000.0, 2), "verdict": "TIMEOUT"}

        if rproc.returncode != 0:
            return {"status": "CRASH", "ms": round((time.perf_counter() - t0) * 1000.0, 2), "err": (rproc.stderr or rproc.stdout)[-240:]}

        out = {}
        for ln in rproc.stdout.splitlines():
            if ln.startswith("OK|"):
                p = ln.split("|")
                out.update({
                    "status": p[1], "iters": int(p[2]), "ms": round(float(p[3]), 2),
                    "obj": float(p[4]), "true_obj": float(p[5]),
                })
            elif ln.startswith("VEC|"):
                p = ln.split("|")
                x = [float(v) for v in p[1].split(",") if v]
                s = [float(v) for v in p[2].split(",") if v]
                z = [float(v) for v in p[3].split(",") if v]
                out["ext"] = extv.verify_external(prob["P_sym"], prob["q"], prob["A"], prob["b"], prob["cones"], x, s, z, out["status"])
            elif ln.startswith("ERR|"):
                msg = ln[4:]
                if "SIZE_GUARD" in msg or "exceeds dense single-block" in msg:
                    return {"status": "SIZE_GUARD", "verdict": "SIZE_GUARD", "ms": round((time.perf_counter() - t0) * 1000.0, 2), "err": msg}
                return {"status": "PARSE_ERR", "verdict": "PARSE_ERR", "ms": round((time.perf_counter() - t0) * 1000.0, 2), "err": msg}
        if out.get("status") == "MaxTime":
            out["verdict"] = "TIMEOUT"
        return out
    finally:
        shutil.rmtree(tmp_dir, ignore_errors=True)


def main() -> int:
    timeout_s = 30.0
    items = ensure_hard_files(Path("/tmp/third_party_bench/hard"))
    results = []
    print(f"=== SUITE D: 12 HARD / LARGE REAL-WORLD FILES (strict OS timeout={timeout_s:.0f}s/file) ===")
    for item in items:
        if item["family"] in ("Netlib LP", "Maros-Meszaros"):
            prob = extv.parse_mps_external(item["path"])
        else:
            prob = extv.parse_sdpa_external(item["path"])
        n, m, nnzA = len(prob["q"]), len(prob["b"]), int(prob["A"].nnz)
        rust = run_rust_one(item, timeout_s=timeout_s)
        mbt = run_mbt_one(item, prob, timeout_s=timeout_s)
        row = {**item, "n": n, "m": m, "nnzA": nnzA, "mbt": mbt, "rust": rust}
        results.append(row)
        m_v = mbt.get("ext", {}).get("verdict", mbt.get("verdict", mbt.get("status")))
        r_v = rust.get("ext", {}).get("verdict", rust.get("verdict", rust.get("status")))
        m_dim = f"{mbt['ext']['dimacs_rel']:.1e}" if "ext" in mbt else "-"
        r_dim = f"{rust['ext']['dimacs_rel']:.1e}" if "ext" in rust else "-"
        print(
            f"  {item['id']:9s} ({item['family']:14s}) n={n:5d} m={m:6d} nnzA={nnzA:6d} | "
            f"mbt={mbt.get('status'):12s}({mbt.get('iters','-')}) {mbt.get('ms',0):8.1f}ms [{m_v:8s} dimacs={m_dim}] | "
            f"rust={rust.get('status'):12s}({rust.get('iters','-')}) {rust.get('ms',0):8.1f}ms [{r_v:8s} dimacs={r_dim}]",
            flush=True,
        )
    Path("/tmp/hard_suite_results_v012.json").write_text(json.dumps(results, indent=2), encoding="utf-8")
    print("Saved /tmp/hard_suite_results_v012.json")
    return 0


if __name__ == "__main__":
    sys.exit(main())
