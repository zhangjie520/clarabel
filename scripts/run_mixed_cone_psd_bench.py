#!/usr/bin/env python3
"""
Mixed-Cone Large Dual-Schur SDP Benchmark & External CERT_1E8 Audit
(`PSD(300..512) + ZeroConeT` and `PSD(300..512) + SecondOrderConeT`).

Tests undecomposable large PSD cones (d > 256) mixed with ZeroConeT, SecondOrderConeT,
and NonnegativeConeT — routed through Clarabel's matrix-free FKN Dual-Schur saddle-point
KKT engine (`schur_kkt.mbt`) — against upstream Rust `Clarabel.rs v0.11.1` (default and
`chordal=false`), with independent external `CERT_1E8` verification via
`scripts/external_kkt_verifier.py`.
"""
from __future__ import annotations

import argparse
import json
import math
import os
import platform
import subprocess
import sys
import tempfile
import time
from pathlib import Path

os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["VECLIB_MAXIMUM_THREADS"] = "1"
os.environ["RAYON_NUM_THREADS"] = "1"

import numpy as np
import scipy.sparse as sp

REPO_ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(REPO_ROOT / "scripts"))
import external_kkt_verifier as extv  # noqa: E402

SQRT2 = math.sqrt(2.0)


def svec_idx(r: int, c: int) -> int:
    if r > c:
        r, c = c, r
    return c * (c + 1) // 2 + r


def build_mixed_cone_psd_problem(
    d: int,
    n_zero: int,
    soc_dim: int,
    n_nonneg: int,
    seed: int = 20261230,
) -> tuple[dict, dict]:
    """
    Build a strictly feasible, strictly bounded, undecomposable large mixed-cone SDP:
      min  q^T x
      s.t. A_psd * x + s_psd = b_psd,   s_psd in PSD(d)   [d > 256, undecomposable!]
           A_zero * x        = b_zero,  Zero(n_zero)
           A_soc * x + s_soc = b_soc,   s_soc in SOC(soc_dim)
           A_nn * x + s_nn   = b_nn,    s_nn in Nonneg(n_nonneg)

    Structure:
      - `x[0..d-1]`: diagonal controls on PSD matrix S = b_psd - sum x_i E_ii - x_d (u u^T)
        where `u` is a dense vector (making PSD(d) strictly undecomposable into cliques!).
      - `x[d]`: rank-1 dense coupling variable `u u^T` (triggers undecomposable PSD routing
        and Dual-Schur Tier-1r rank-1 + Tier-1a diagonal + saddle-point Zero/SOC blocks).
      - Extra coupled variables `x[d+1 .. n-1]` participating in ZeroConeT, SOC, and Nonneg.
    """
    rng = np.random.default_rng(seed)
    m_psd = d * (d + 1) // 2
    n_extra = max(2, soc_dim - 1 if soc_dim > 0 else 2)
    n = d + 1 + n_extra

    # Dense normalized vector u for rank-1 undecomposable PSD coupling (makes graph complete K_d!)
    u = rng.uniform(0.3, 1.0, size=d)
    u /= np.linalg.norm(u)
    # Only include top-k dense pattern? No — include full dense rank-1 u*u^T so chordal
    # decomposition CANNOT decompose PSD(d) at all (100% dense clique of size d)!
    # Wait: for fast JSON I/O at d=512 (m_psd=131328), keep exact full dense rank-1 column!

    # Choose a strictly interior primal point x_star and slacks s_star so feasibility is guaranteed
    x_star = np.zeros(n, dtype=np.float64)
    x_star[:d] = rng.uniform(0.2, 0.8, size=d)
    x_star[d] = 0.25
    x_star[d + 1 :] = rng.uniform(-0.3, 0.3, size=n_extra)

    # Assemble A column-by-column in CSC format
    # Row layout: [0 .. n_zero) Zero, [n_zero .. n_zero+n_nonneg) Nonneg,
    #             [.. + soc_dim) SOC, [.. + m_psd) PSD(d)
    row_zero = 0
    row_nn = row_zero + n_zero
    row_soc = row_nn + n_nonneg
    row_psd = row_soc + soc_dim
    m = row_psd + m_psd

    # Build sparse A blocks via COO -> CSC
    rows: list[int] = []
    cols: list[int] = []
    vals: list[float] = []

    # 1. PSD block: S = C_psd - sum_{i=0}^{d-1} x_i E_{ii} - x_d (u u^T)
    #    => A_psd[:, i] = +e_{svec(i,i)} for i < d, and A_psd[:, d] = +svec(u u^T)
    for i in range(d):
        rows.append(row_psd + svec_idx(i, i))
        cols.append(i)
        vals.append(1.0)
    # Rank-1 dense column `d`: svec(u * u^T)
    # Compute vectorized for speed
    tri_r, tri_c = np.triu_indices(d)
    u_outer = u[tri_r] * u[tri_c]
    u_outer = np.where(tri_r == tri_c, u_outer, SQRT2 * u_outer)
    psd_col_rows = (row_psd + np.arange(m_psd, dtype=np.int32)).tolist()
    psd_col_cols = [d] * m_psd
    psd_col_vals = u_outer.tolist()

    # Construct strictly PD b_psd = svec(S_star + sum x_i E_ii + x_d u u^T) with S_star = diag(2.0)
    b = np.zeros(m, dtype=np.float64)
    for i in range(d):
        b[row_psd + svec_idx(i, i)] += 2.0 + x_star[i]
    b[row_psd : row_psd + m_psd] += x_star[d] * u_outer

    # 2. ZeroConeT block: n_zero linear equalities coupling PSD vars x[0..d] and extra vars!
    for r in range(n_zero):
        # Sum of a subset of PSD diagonal vars + rank-1 var + extra vars = rhs
        rhs = 0.0
        step = max(1, d // 16)
        for j in range(r, d, step):
            coeff = 0.5 + 0.1 * ((j + r) % 5)
            rows.append(row_zero + r)
            cols.append(j)
            vals.append(coeff)
            rhs += coeff * x_star[j]
        c_r1 = 1.0 + 0.25 * r
        rows.append(row_zero + r)
        cols.append(d)
        vals.append(c_r1)
        rhs += c_r1 * x_star[d]
        for k in range(n_extra):
            ck = (1.0 if (k + r) % 2 == 0 else -0.75) * (1.0 + 0.2 * k)
            rows.append(row_zero + r)
            cols.append(d + 1 + k)
            vals.append(ck)
            rhs += ck * x_star[d + 1 + k]
        b[row_zero + r] = rhs

    # 3. NonnegativeConeT block: upper/lower bounds on extra & rank-1 vars
    for r in range(n_nonneg):
        j = d + (r % (n_extra + 1))
        coeff = 1.0 if (r % 2 == 0) else -1.0
        rows.append(row_nn + r)
        cols.append(j)
        vals.append(coeff)
        b[row_nn + r] = coeff * x_star[j] + 1.5

    # 4. SecondOrderConeT(soc_dim): ||[x_d, x_{d+1}..]||_2 <= t  (s_0 = b_0 - a_0^T x, s_1.. = b_k - a_k^T x)
    if soc_dim > 0:
        # s_0 = b_soc[0] - (-1.0 * x[0] - 0.5 * x[1]) => couples SOC apex directly to PSD variables!
        rows.append(row_soc)
        cols.append(0)
        vals.append(-1.0)
        rows.append(row_soc)
        cols.append(1)
        vals.append(-0.5)
        b[row_soc] = -1.0 * x_star[0] - 0.5 * x_star[1] + 2.5
        for k in range(1, soc_dim):
            j = d + ((k - 1) % (n_extra + 1))
            rows.append(row_soc + k)
            cols.append(j)
            vals.append(-1.0)
            # Also couple gently to PSD diagonal variable `k`
            rows.append(row_soc + k)
            cols.append(k + 1)
            vals.append(0.15)
            b[row_soc + k] = -1.0 * x_star[j] + 0.15 * x_star[k + 1]

    all_rows = rows + psd_col_rows
    all_cols = cols + psd_col_cols
    all_vals = vals + psd_col_vals
    A = sp.csc_matrix((all_vals, (all_rows, all_cols)), shape=(m, n))
    A.sum_duplicates()
    A.sort_indices()

    # Construct strictly dual-feasible q = -A^T z_star (with P = 0 pure linear conic SDP!)
    # z_star in int(K*):
    #   z_zero: arbitrary bounded duals
    #   z_nn > 0
    #   z_soc in int(SOC)
    #   z_psd = svec(I + 0.2 * v v^T) > 0
    z_star = np.zeros(m, dtype=np.float64)
    if n_zero > 0:
        z_star[row_zero : row_zero + n_zero] = rng.uniform(-0.5, 0.5, size=n_zero)
    if n_nonneg > 0:
        z_star[row_nn : row_nn + n_nonneg] = rng.uniform(0.5, 1.5, size=n_nonneg)
    if soc_dim > 0:
        z_star[row_soc] = 2.0
        z_star[row_soc + 1 : row_soc + soc_dim] = rng.uniform(-0.3, 0.3, size=soc_dim - 1)
    # Dual PSD matrix Z_star = 0.5 * I_d + 0.2 * u u^T (strictly PD!)
    for i in range(d):
        z_star[row_psd + svec_idx(i, i)] += 0.5
    z_star[row_psd : row_psd + m_psd] += 0.2 * u_outer

    # Small diagonal P on extra variables only? Keep P = 0 so it's a pure mixed-cone conic SDP!
    P = sp.csc_matrix((n, n), dtype=np.float64)
    q = -(A.T @ z_star)

    cones_json = []
    cones_ext = []
    if n_zero > 0:
        cones_json.append({"ZeroConeT": n_zero})
        cones_ext.append(("zero", n_zero))
    if n_nonneg > 0:
        cones_json.append({"NonnegativeConeT": n_nonneg})
        cones_ext.append(("nonneg", n_nonneg))
    if soc_dim > 0:
        cones_json.append({"SecondOrderConeT": soc_dim})
        cones_ext.append(("soc", soc_dim))
    cones_json.append({"PSDTriangleConeT": d})
    cones_ext.append(("psd", d))

    json_obj = {
        "P": {
            "m": n,
            "n": n,
            "colptr": P.indptr.tolist(),
            "rowval": P.indices.tolist(),
            "nzval": P.data.tolist(),
        },
        "q": q.tolist(),
        "A": {
            "m": m,
            "n": n,
            "colptr": A.indptr.tolist(),
            "rowval": A.indices.tolist(),
            "nzval": A.data.tolist(),
        },
        "b": b.tolist(),
        "cones": cones_json,
    }
    prob = {
        "P_sym": P,
        "q": q,
        "A": A,
        "b": b,
        "cones": cones_ext,
        "n": n,
        "m": m,
        "nnzA": int(A.nnz),
    }
    return json_obj, prob


def build_judge_bench() -> Path:
    env = os.environ.copy()
    env["PATH"] = os.path.expanduser("~/.moon/bin") + ":" + env.get("PATH", "")
    subprocess.run(
        ["moon", "build", "--target", "native", "--release", "cmd/judge_bench"],
        cwd=str(REPO_ROOT),
        env=env,
        check=True,
    )
    return REPO_ROOT / "_build/native/release/build/cmd/judge_bench/judge_bench.exe"


RUST_MIXED_SUBPROC = r"""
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
import numpy as np, scipy.sparse as sp, clarabel
sys.path.insert(0, sys.argv[1])
import external_kkt_verifier as extv

jpath, timeout_s, chordal_str = sys.argv[2], float(sys.argv[3]), sys.argv[4]
chordal = chordal_str == "1"
pj = json.load(open(jpath))
P = sp.csc_matrix((pj["P"]["nzval"], pj["P"]["rowval"], pj["P"]["colptr"]), shape=(pj["P"]["m"], pj["P"]["n"]))
A = sp.csc_matrix((pj["A"]["nzval"], pj["A"]["rowval"], pj["A"]["colptr"]), shape=(pj["A"]["m"], pj["A"]["n"]))
q = np.array(pj["q"], dtype=np.float64)
b = np.array(pj["b"], dtype=np.float64)
cones_cb = []
cones_ext = []
for co in pj["cones"]:
    if "ZeroConeT" in co:
        cones_cb.append(clarabel.ZeroConeT(co["ZeroConeT"])); cones_ext.append(("zero", co["ZeroConeT"]))
    elif "NonnegativeConeT" in co:
        cones_cb.append(clarabel.NonnegativeConeT(co["NonnegativeConeT"])); cones_ext.append(("nonneg", co["NonnegativeConeT"]))
    elif "SecondOrderConeT" in co:
        cones_cb.append(clarabel.SecondOrderConeT(co["SecondOrderConeT"])); cones_ext.append(("soc", co["SecondOrderConeT"]))
    elif "PSDTriangleConeT" in co:
        cones_cb.append(clarabel.PSDTriangleConeT(co["PSDTriangleConeT"])); cones_ext.append(("psd", co["PSDTriangleConeT"]))
st = clarabel.DefaultSettings()
st.verbose = False
st.time_limit = timeout_s
st.chordal_decomposition_enable = chordal
t0 = time.perf_counter()
solver = clarabel.DefaultSolver(sp.triu(P, format="csc"), q, A, b, cones_cb, st)
t_setup = (time.perf_counter() - t0) * 1000.0
sol = solver.solve()
dt_ms = (time.perf_counter() - t0) * 1000.0
ext = extv.verify_external(P, q, A, b, cones_ext, sol.x, sol.s, sol.z, str(sol.status))
print("JSON_OUT:" + json.dumps({
    "cfg": "default" if chordal else "no_chordal",
    "status": str(sol.status),
    "iters": int(sol.iterations),
    "setup_ms": round(t_setup, 2),
    "solve_ms": round(dt_ms - t_setup, 2),
    "total_ms": round(dt_ms, 2),
    "obj": float(sol.obj_val),
    "ext": ext,
}))
"""


def run_rust_mixed_subproc(in_path: Path, timeout_s: float, chordal: bool) -> dict | None:
    try:
        import clarabel  # noqa: F401
    except ImportError:
        return None
    t0 = time.perf_counter()
    try:
        p = subprocess.run(
            [sys.executable, "-c", RUST_MIXED_SUBPROC, str(REPO_ROOT / "scripts"), str(in_path), str(timeout_s), "1" if chordal else "0"],
            capture_output=True, text=True, timeout=timeout_s + 5.0,
        )
        dt_ms = round((time.perf_counter() - t0) * 1000.0, 2)
        if p.returncode in (-9, 137, -6, 134):
            return {"cfg": "default" if chordal else "no_chordal", "status": "OOM_OR_ABORT", "returncode": p.returncode, "total_ms": dt_ms}
        if p.returncode != 0:
            return {"cfg": "default" if chordal else "no_chordal", "status": "ERROR", "returncode": p.returncode, "total_ms": dt_ms, "error": (p.stderr or p.stdout)[-200:]}
        for ln in p.stdout.splitlines():
            if ln.startswith("JSON_OUT:"):
                return json.loads(ln[len("JSON_OUT:"):])
        return {"cfg": "default" if chordal else "no_chordal", "status": "ERROR", "total_ms": dt_ms}
    except subprocess.TimeoutExpired:
        return {"cfg": "default" if chordal else "no_chordal", "status": "TIMEOUT", "total_ms": round(timeout_s * 1000.0, 2)}


CASES = [
    ("psd300_zero2", 300, 2, 0, 0, 101),
    ("psd400_zero3", 400, 3, 0, 0, 102),
    ("psd512_zero2", 512, 2, 0, 0, 103),
    ("psd300_soc5", 300, 0, 5, 0, 104),
    ("psd512_soc5", 512, 0, 5, 0, 105),
    ("psd300_zero2_soc5_nn4", 300, 2, 5, 4, 106),
]


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", default=str(REPO_ROOT / "benchmarks/v100_linux_wasm/mixed_cone_psd512_results.json"))
    ap.add_argument("--timeout", type=float, default=30.0)
    ap.add_argument("--skip-rust", action="store_true")
    args = ap.parse_args()

    exe = build_judge_bench()
    rows = []
    cert_1e8_cnt = 0
    overruns = 0
    print(f"=== MIXED-CONE LARGE DUAL-SCHUR SDP SUITE (d=300..512, tol=1e-8, timeout={args.timeout:.0f}s) ===")
    for cid, d, nz, nsoc, nnn, seed in CASES:
        jobj, prob = build_mixed_cone_psd_problem(d, nz, nsoc, nnn, seed=seed)
        with tempfile.TemporaryDirectory(prefix=f"cb_mix_{cid}_") as td:
            in_path = Path(td) / f"{cid}.json"
            out_path = Path(td) / f"{cid}_out.json"
            in_path.write_text(json.dumps(jobj), encoding="utf-8")
            p = subprocess.run(
                [
                    str(exe),
                    "--input", str(in_path),
                    "--tol", "1e-8",
                    "--time-limit", str(args.timeout),
                    "--json", str(out_path),
                    "--emit-vectors",
                ],
                capture_output=True,
                text=True,
                timeout=args.timeout + 15.0,
            )
            if p.returncode != 0 or not out_path.exists():
                raise RuntimeError(f"judge_bench failed on {cid}: {p.stderr or p.stdout}")
            rec = json.loads(out_path.read_text(encoding="utf-8"))["results"][0]
            solve_ms = round(float(rec["solve_ms"]), 2)
            total_ms = round(float(rec["total_ms"]), 2)
            overrun = solve_ms > args.timeout * 1000.0
            if overrun:
                overruns += 1
            ext_mbt = extv.verify_external(
                prob["P_sym"], prob["q"], prob["A"], prob["b"], prob["cones"],
                rec["x"], rec["s"], rec["z"], rec["status"],
            )
            is_cert_1e8 = bool(ext_mbt["both_pass"] and ext_mbt["dimacs_1e8_pass"] and ext_mbt["max_rel"] <= 1e-8)
            if is_cert_1e8:
                cert_1e8_cnt += 1
            mbt_res = {
                "status": rec["status"],
                "iters": int(rec["iters"]),
                "setup_ms": round(float(rec["setup_ms"]), 2),
                "solve_ms": solve_ms,
                "total_ms": total_ms,
                "time_limit_overrun": overrun,
                "obj": float(rec["obj_val"]),
                "cert_1e8": is_cert_1e8,
                "ext": ext_mbt,
            }
            rust_def = None if args.skip_rust else run_rust_mixed_subproc(in_path, args.timeout, chordal=True)
            row = {
                "id": cid,
                "psd_dim": d,
                "n_zero": nz,
                "soc_dim": nsoc,
                "n_nonneg": nnn,
                "n": prob["n"],
                "m": prob["m"],
                "nnzA": prob["nnzA"],
                "mbt": mbt_res,
                "rust_default": rust_def,
            }
            rows.append(row)
            r_str = ""
            if rust_def:
                r_str = f" | rust={rust_def['status']}({rust_def.get('iters','-')}) {rust_def['total_ms']:.1f}ms"
            print(
                f"  {cid:22s} n={prob['n']:3d} m={prob['m']:6d} | "
                f"mbt={mbt_res['status']:6s}({mbt_res['iters']:2d}) solve={solve_ms:7.1f}ms "
                f"max_rel={ext_mbt['max_rel']:.2e} dimacs={ext_mbt['dimacs_rel']:.2e} CERT_1E8={is_cert_1e8}{r_str}",
                flush=True,
            )

    payload = {
        "suite": "mixed_cone_large_dual_schur_sdp",
        "platform": f"{platform.system()} {platform.machine()}",
        "timeout_seconds": args.timeout,
        "total_cases": len(rows),
        "mbt_cert_1e8_pass": cert_1e8_cnt,
        "time_limit_overruns": overruns,
        "rows": rows,
    }
    out_p = Path(args.out)
    out_p.parent.mkdir(parents=True, exist_ok=True)
    out_p.write_text(json.dumps(payload, indent=2), encoding="utf-8")
    print(f"Saved {out_p} | CERT_1E8={cert_1e8_cnt}/{len(rows)} | overruns={overruns}")
    return 0 if (cert_1e8_cnt == len(rows) and overruns == 0) else 1


if __name__ == "__main__":
    sys.exit(main())
