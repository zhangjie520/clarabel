#!/usr/bin/env python3
"""
Pre-Registered Unseen 18-File Third-Party Benchmark Holdout Runner
for zhangjie520/clarabel (`v0.12.0`).

Reads `examples/prereg_unseen_18/manifest.json` (committed at `f51554f` BEFORE any
v0.12.0 solver edits!), SHA256-verifies all 18 unmodified third-party files, and runs
ONCE head-to-head under strict single-threaded execution (30.0 s timeout cap):
  1. `clarabel.mbt` Native (`--release`, via standalone `cmd/judge_bench --emit-vectors`)
  2. Upstream Rust `Clarabel.rs v0.11.1` (Default + Best-of-Config)
  3. Zero-MoonBit-dependency External Python/NumPy/SciPy Verifier (`external_kkt_verifier.py`)

Outputs `examples/prereg_unseen_18/results_unseen_18.json` and writes the complete
unaltered results table into `PREREGISTRATION_UNSEEN_18.md`.
"""
from __future__ import annotations

import argparse
import gzip
import hashlib
import json
import os
import subprocess
import sys
import tempfile
import time
import urllib.request
from pathlib import Path

os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["VECLIB_MAXIMUM_THREADS"] = "1"
os.environ["RAYON_NUM_THREADS"] = "1"

REPO_ROOT = Path(__file__).resolve().parent.parent
MANIFEST_PATH = REPO_ROOT / "examples" / "prereg_unseen_18" / "manifest.json"
RESULTS_JSON = REPO_ROOT / "examples" / "prereg_unseen_18" / "results_unseen_18.json"
DOC_MD = REPO_ROOT / "docs" / "reports" / "PREREGISTRATION_UNSEEN_18.md"
CACHE_DIR = Path("/tmp/clarabel_unseen_18")

sys.path.insert(0, str(REPO_ROOT / "scripts"))
import external_kkt_verifier as extv  # noqa: E402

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
import numpy as np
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
elif cfg_name == "reg1e7":
    st.static_regularization_constant = 1e-7
    st.max_iter = 400

t0 = time.perf_counter()
solver = clarabel.DefaultSolver(P_triu, prob["q"], prob["A"], prob["b"], cones_cb, st)
t_setup = (time.perf_counter() - t0) * 1000.0
sol = solver.solve()
dt_ms = (time.perf_counter() - t0) * 1000.0
ext = extv.verify_external(prob["P_sym"], prob["q"], prob["A"], prob["b"], prob["cones"], sol.x, sol.s, sol.z, str(sol.status))
out = {
    "cfg": cfg_name,
    "status": str(sol.status),
    "iters": int(sol.iterations),
    "setup_ms": round(t_setup, 2),
    "ms": round(dt_ms, 2),
    "obj": float(sol.obj_val),
    "true_obj": float(sol.obj_val + prob["obj_offset"]),
    "ext": ext,
}
print("JSON_OUT:" + json.dumps(out))
"""


def ensure_files(manifest: dict) -> list[dict]:
    CACHE_DIR.mkdir(parents=True, exist_ok=True)
    out = []
    for f in manifest["files"]:
        dest = CACHE_DIR / f["filename"]
        if not dest.exists() or dest.stat().st_size == 0:
            req = urllib.request.Request(f["url"], headers={"User-Agent": "clarabel-mbt-unseen18/0.12"})
            with urllib.request.urlopen(req, timeout=45) as r:
                raw = r.read()
            if f["is_gz"]:
                raw = gzip.decompress(raw)
            dest.write_bytes(raw)
        sha = hashlib.sha256(dest.read_bytes()).hexdigest()
        if sha != f["sha256"]:
            raise RuntimeError(f"SHA256 mismatch for {f['id']}: got {sha}, expected {f['sha256']}")
        item = dict(f)
        item["path"] = str(dest)
        out.append(item)
    return out


def build_judge_bench() -> Path:
    env = os.environ.copy()
    env["PATH"] = os.path.expanduser("~/.moon/bin") + ":" + env.get("PATH", "")
    subprocess.run(
        ["moon", "build", "--target", "native", "--release", "cmd/judge_bench"],
        cwd=str(REPO_ROOT),
        env=env,
        check=True,
    )
    exe = REPO_ROOT / "_build" / "native" / "release" / "build" / "cmd" / "judge_bench" / "judge_bench.exe"
    if not exe.exists():
        raise FileNotFoundError(f"judge_bench binary not found at {exe}")
    return exe


def run_mbt_one(exe: Path, item: dict, prob: dict, timeout_s: float) -> dict:
    with tempfile.NamedTemporaryFile(suffix=".json", delete=False) as tf:
        jpath = Path(tf.name)
    t0 = time.perf_counter()
    try:
        p = subprocess.run(
            [str(exe), "--input", item["path"], "--tol", "1e-8", "--time-limit", str(timeout_s), "--json", str(jpath), "--emit-vectors"],
            capture_output=True,
            text=True,
            timeout=timeout_s + 5.0,
        )
        wall_ms = (time.perf_counter() - t0) * 1000.0
        if p.returncode != 0 or not jpath.exists():
            return {"status": "ERROR", "ms": round(wall_ms, 2), "ext": {"verdict": "ERROR", "kkt_pass": False, "dimacs_1e6_pass": False, "dimacs_1e8_pass": False, "both_pass": False}, "err": (p.stderr or p.stdout)[-240:]}
        data = json.loads(jpath.read_text(encoding="utf-8"))
        rec = data["results"][0]
        if rec["status"] in ("SetupError", "ParseError", "ReadError"):
            return {
                "status": rec["status"],
                "iters": 0,
                "setup_ms": round(float(rec["setup_ms"]), 2),
                "ms": round(float(rec["total_ms"]), 2),
                "ext": {"verdict": rec["verdict"], "kkt_pass": False, "dimacs_1e6_pass": False, "dimacs_1e8_pass": False, "both_pass": False, "max_rel": None, "dimacs_rel": None},
                "note": rec.get("note", ""),
            }
        solve_ms = round(float(rec["solve_ms"]), 2)
        total_ms = round(float(rec["total_ms"]), 2)
        overrun = solve_ms > timeout_s * 1000.0
        if rec["status"] == "MaxTime":
            return {
                "status": "MaxTime",
                "iters": int(rec["iters"]),
                "setup_ms": round(float(rec["setup_ms"]), 2),
                "solve_ms": solve_ms,
                "ms": total_ms,
                "time_limit_overrun": overrun,
                "ext": {"verdict": "TIMEOUT", "kkt_pass": False, "dimacs_1e6_pass": False, "dimacs_1e8_pass": False, "both_pass": False, "max_rel": rec.get("max_rel"), "dimacs_rel": rec.get("dimacs_rel")},
            }
        ext = extv.verify_external(
            prob["P_sym"], prob["q"], prob["A"], prob["b"], prob["cones"],
            rec["x"], rec["s"], rec["z"], rec["status"],
        )
        return {
            "status": rec["status"],
            "iters": int(rec["iters"]),
            "setup_ms": round(float(rec["setup_ms"]), 2),
            "solve_ms": solve_ms,
            "ms": total_ms,
            "time_limit_overrun": overrun,
            "obj": rec["obj_val"],
            "true_obj": rec["true_obj"],
            "ext": ext,
        }
    except subprocess.TimeoutExpired:
        return {
            "status": "TIMEOUT",
            "iters": 0,
            "setup_ms": 0.0,
            "ms": round(timeout_s * 1000.0, 2),
            "ext": {"verdict": "TIMEOUT", "kkt_pass": False, "dimacs_1e6_pass": False, "dimacs_1e8_pass": False, "both_pass": False, "max_rel": None, "dimacs_rel": None},
        }
    finally:
        if jpath.exists():
            jpath.unlink()


def run_rust_cfg(item: dict, timeout_s: float, cfg_name: str) -> dict:
    t0 = time.perf_counter()
    try:
        p = subprocess.run(
            [sys.executable, "-c", RUST_WORKER_CODE, str(REPO_ROOT / "scripts"), item["family"], item["path"], str(timeout_s), cfg_name],
            capture_output=True,
            text=True,
            timeout=timeout_s + 3.0,
        )
        wall_ms = (time.perf_counter() - t0) * 1000.0
        if p.returncode != 0:
            err = (p.stderr or p.stdout)[-240:]
            v = "PANIC" if "panicked" in err.lower() else "ERROR"
            return {"cfg": cfg_name, "status": v, "iters": 0, "ms": round(wall_ms, 2), "ext": {"verdict": v, "kkt_pass": False, "dimacs_1e6_pass": False, "dimacs_1e8_pass": False, "both_pass": False, "max_rel": None, "dimacs_rel": None}, "err": err}
        for ln in p.stdout.splitlines():
            if ln.startswith("JSON_OUT:"):
                return json.loads(ln[len("JSON_OUT:"):])
        return {"cfg": cfg_name, "status": "ERROR", "iters": 0, "ms": round(wall_ms, 2), "ext": {"verdict": "ERROR", "kkt_pass": False, "dimacs_1e6_pass": False, "dimacs_1e8_pass": False, "both_pass": False, "max_rel": None, "dimacs_rel": None}}
    except subprocess.TimeoutExpired:
        return {"cfg": cfg_name, "status": "TIMEOUT", "iters": 0, "ms": round(timeout_s * 1000.0, 2), "ext": {"verdict": "TIMEOUT", "kkt_pass": False, "dimacs_1e6_pass": False, "dimacs_1e8_pass": False, "both_pass": False, "max_rel": None, "dimacs_rel": None}}


def rank_res(res: dict) -> tuple:
    e = res.get("ext", {})
    return (
        1 if e.get("strict_pass") else 0,
        1 if e.get("both_pass") else 0,
        1 if e.get("kkt_pass") else 0,
        -(e.get("dimacs_rel") if e.get("dimacs_rel") is not None else 1e30),
        -(res.get("ms") or 1e30),
    )


def fmt_e(v) -> str:
    if v is None:
        return "—"
    try:
        fv = float(v)
        if fv != fv:
            return "—"
        return f"{fv:.2e}"
    except Exception:
        return "—"


def fmt_ms(v) -> str:
    if v is None:
        return "—"
    fv = float(v)
    return f"{fv/1000.0:.2f}s" if fv >= 1000.0 else f"{fv:.1f}ms"


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--json-out", default=str(RESULTS_JSON))
    ap.add_argument("--write-md", action="store_true")
    args = ap.parse_args()
    manifest = json.loads(MANIFEST_PATH.read_text(encoding="utf-8"))
    timeout_s = float(manifest.get("timeout_seconds", 30.0))
    items = ensure_files(manifest)
    exe = build_judge_bench()
    git_rev = subprocess.check_output(["git", "rev-parse", "HEAD"], cwd=str(REPO_ROOT), text=True).strip()

    rows = []
    overruns = 0
    for item in items:
        print(f"=== [{item['family']}] {item['id']} ({item['n']}x{item['m']}, max_psd={item['max_psd']}) ===", flush=True)
        prob = extv.parse_sdpa_external(item["path"]) if item["family"] == "SDPLIB 1.2" else extv.parse_mps_external(item["path"])
        mbt = run_mbt_one(exe, item, prob, timeout_s)
        if mbt.get("time_limit_overrun"):
            overruns += 1
        r_def = run_rust_cfg(item, timeout_s, "default")
        # Always run `no_chordal` on SDPLIB files (including theta2!) so both default and
        # Best-of-Config Rust wall-clock times are logged explicitly with zero strawman risk!
        r_nc = run_rust_cfg(item, timeout_s, "no_chordal") if item["family"] == "SDPLIB 1.2" else None
        r_best = r_def
        if r_nc is not None and rank_res(r_nc) > rank_res(r_best):
            r_best = r_nc
        if not r_best.get("ext", {}).get("strict_pass") and r_def.get("status") != "TIMEOUT":
            cand = run_rust_cfg(item, timeout_s, "reg1e7")
            if rank_res(cand) > rank_res(r_best):
                r_best = cand
        me = mbt["ext"]; rde = r_def["ext"]; rbe = r_best["ext"]
        print(f"  MBT      : {mbt['status']:13s} it={mbt.get('iters',0):3d} solve={fmt_ms(mbt.get('solve_ms', mbt['ms'])):>8s} tot={fmt_ms(mbt['ms']):>8s} | v={me['verdict']:10s} kkt={me['kkt_pass']} d6={me['dimacs_1e6_pass']} d8={me['dimacs_1e8_pass']} max_rel={fmt_e(me.get('max_rel'))} dim={fmt_e(me.get('dimacs_rel'))}", flush=True)
        print(f"  Rust Def : {r_def['status']:13s} it={r_def.get('iters',0):3d} {fmt_ms(r_def['ms']):>8s} | v={rde['verdict']:10s} kkt={rde['kkt_pass']} d6={rde['dimacs_1e6_pass']} d8={rde['dimacs_1e8_pass']} max_rel={fmt_e(rde.get('max_rel'))} dim={fmt_e(rde.get('dimacs_rel'))}", flush=True)
        if r_nc is not None:
            rnce = r_nc["ext"]
            print(f"  Rust NC  : {r_nc['status']:13s} it={r_nc.get('iters',0):3d} {fmt_ms(r_nc['ms']):>8s} | v={rnce['verdict']:10s} d8={rnce['dimacs_1e8_pass']} dim={fmt_e(rnce.get('dimacs_rel'))}", flush=True)
        row_obj = {"item": item, "mbt": mbt, "rust_def": r_def, "rust_best": r_best}
        if r_nc is not None:
            row_obj["rust_no_chordal"] = r_nc
        rows.append(row_obj)

    def summarize(key: str, fam_filter: str | None = None) -> dict:
        sub = [r[key] for r in rows if fam_filter is None or r["item"]["family"] == fam_filter]
        return {
            "total": len(sub),
            "kkt": sum(1 for x in sub if x["ext"].get("kkt_pass")),
            "d6": sum(1 for x in sub if x["ext"].get("dimacs_1e6_pass")),
            "both": sum(1 for x in sub if x["ext"].get("both_pass")),
            "d8": sum(1 for x in sub if x["ext"].get("dimacs_1e8_pass") and x["ext"].get("both_pass")),
            "timeout": sum(1 for x in sub if x["ext"].get("verdict") == "TIMEOUT" or x["status"] == "TIMEOUT"),
        }

    summary = {
        "all": {"mbt": summarize("mbt"), "rust_def": summarize("rust_def"), "rust_best": summarize("rust_best")},
        "Netlib LP": {"mbt": summarize("mbt", "Netlib LP"), "rust_def": summarize("rust_def", "Netlib LP"), "rust_best": summarize("rust_best", "Netlib LP")},
        "Maros-Meszaros": {"mbt": summarize("mbt", "Maros-Meszaros"), "rust_def": summarize("rust_def", "Maros-Meszaros"), "rust_best": summarize("rust_best", "Maros-Meszaros")},
        "SDPLIB 1.2": {"mbt": summarize("mbt", "SDPLIB 1.2"), "rust_def": summarize("rust_def", "SDPLIB 1.2"), "rust_best": summarize("rust_best", "SDPLIB 1.2")},
    }
    payload = {
        "protocol": manifest["protocol"],
        "prereg_commit": "f51554f",
        "solver_commit": git_rev,
        "timeout_seconds": timeout_s,
        "time_limit_overruns": overruns,
        "summary": summary,
        "rows": rows,
    }
    Path(args.json_out).write_text(json.dumps(payload, indent=2), encoding="utf-8")

    # Print crisp summary
    print(f"\n=== PRE-REGISTERED UNSEEN 18 SUMMARY (time_limit_overruns={overruns}) ===")
    for fam in ("Netlib LP", "Maros-Meszaros", "SDPLIB 1.2", "all"):
        ms = summary[fam]["mbt"]; rds = summary[fam]["rust_def"]; rbs = summary[fam]["rust_best"]
        print(f"{fam:15s} | MBT: KKT={ms['kkt']}/{ms['total']} BOTH={ms['both']}/{ms['total']} D8={ms['d8']}/{ms['total']} TO={ms['timeout']} | RustDef: KKT={rds['kkt']}/{rds['total']} BOTH={rds['both']}/{rds['total']} D8={rds['d8']}/{rds['total']} TO={rds['timeout']} | RustBest: KKT={rbs['kkt']}/{rbs['total']} BOTH={rbs['both']}/{rbs['total']} D8={rbs['d8']}/{rbs['total']} TO={rbs['timeout']}")

    if not args.write_md:
        print(f"Wrote {args.json_out} (pass --write-md to update {DOC_MD})")
        return

    # Append/update results section in PREREGISTRATION_UNSEEN_18.md preserving pre-reg header verbatim!
    orig_md = DOC_MD.read_text(encoding="utf-8")
    pending_marker = "## 2. Results (Pending"
    marker = "## 2. Unaltered Post-Freeze Execution Results"
    if marker in orig_md:
        orig_md = orig_md[: orig_md.index(marker)].rstrip()
    elif pending_marker in orig_md:
        orig_md = orig_md[: orig_md.index(pending_marker)].rstrip()
    md_lines = [
        orig_md,
        "",
        marker,
        "",
        f"- **Pre-registration commit**: `f51554f` (frozen before any `v0.12.0` solver edits)",
        f"- **Frozen solver commit audited**: `{git_rev[:12]}` (`clarabel.mbt v0.12.0`, single-threaded native `--release`)",
        f"- **Comparator**: Upstream Rust `Clarabel.rs v0.11.1` (single-threaded `OPENBLAS_NUM_THREADS=1`, `RAYON_NUM_THREADS=1`, 30.0 s timeout)",
        f"- **External Auditor**: `scripts/external_kkt_verifier.py` (zero MoonBit dependency, raw unscaled KKT + 6-error DIMACS)",
        "",
        "### Aggregate Scorecard (18 Unseen Real-World Standard Files)",
        "",
        "| Suite | `clarabel.mbt` KKT | `clarabel.mbt` BOTH (`1e-6`) | `clarabel.mbt` Strict (`1e-8`) | Rust Default KKT / BOTH / `1e-8` | Rust Best-of-Config KKT / BOTH / `1e-8` |",
        "|---|---:|---:|---:|---:|---:|",
    ]
    for fam, lbl in [("Netlib LP", "Netlib LP (5)"), ("Maros-Meszaros", "Maros-Mészáros QP (5)"), ("SDPLIB 1.2", "SDPLIB 1.2 SDP (8)"), ("all", "**Total Unseen (18)**")]:
        ms = summary[fam]["mbt"]; rds = summary[fam]["rust_def"]; rbs = summary[fam]["rust_best"]
        md_lines.append(
            f"| {lbl} | **{ms['kkt']}/{ms['total']}** | **{ms['both']}/{ms['total']}** | **{ms['d8']}/{ms['total']}** | {rds['kkt']}/{rds['total']} / {rds['both']}/{rds['total']} / {rds['d8']}/{rds['total']} | {rbs['kkt']}/{rbs['total']} / {rbs['both']}/{rbs['total']} / {rbs['d8']}/{rbs['total']} |"
        )
    md_lines += [
        "",
        "### Per-File Unaltered Results (30.0 s Single-Threaded Cap)",
        "",
        "| File | Family | Dim (`n × m`, max PSD) | `clarabel.mbt` Status / Time | `clarabel.mbt` `max_rel` / `DIMACS` | `clarabel.mbt` Verdict | Rust Default Status / Time | Rust Default `DIMACS` / Verdict | Rust Best Verdict |",
        "|---|---|---|---:|---:|---|---:|---:|---|",
    ]
    for r in rows:
        it = r["item"]; m = r["mbt"]; rd = r["rust_def"]; rb = r["rust_best"]
        me = m["ext"]; rde = rd["ext"]; rbe = rb["ext"]
        psd_s = f", PSD {it['max_psd']}×{it['max_psd']}" if it["max_psd"] > 0 else ""
        mv = "**STRICT 1e-8**" if (me.get("dimacs_1e8_pass") and me.get("both_pass")) else ("**BOTH 1e-6**" if me.get("both_pass") else me["verdict"])
        rdv = "STRICT 1e-8" if (rde.get("dimacs_1e8_pass") and rde.get("both_pass")) else ("BOTH 1e-6" if rde.get("both_pass") else rde["verdict"])
        rbv = "STRICT 1e-8" if (rbe.get("dimacs_1e8_pass") and rbe.get("both_pass")) else ("BOTH 1e-6" if rbe.get("both_pass") else rbe["verdict"])
        if rb["cfg"] != "default":
            rbv = f"{rbv} ({rb['cfg']})"
        md_lines.append(
            f"| `{it['id']}` | {it['family']} | {it['n']}×{it['m']}{psd_s} | {m['status']} ({m.get('iters',0)}) / {fmt_ms(m['ms'])} | {fmt_e(me.get('max_rel'))} / {fmt_e(me.get('dimacs_rel'))} | {mv} | {rd['status']} ({rd.get('iters',0)}) / {fmt_ms(rd['ms'])} | {fmt_e(rde.get('dimacs_rel'))} / {rdv} | {rbv} |"
        )
    md_lines.append("")
    DOC_MD.write_text("\n".join(md_lines), encoding="utf-8")
    print(f"Wrote {RESULTS_JSON} and updated {DOC_MD}")


if __name__ == "__main__":
    main()
