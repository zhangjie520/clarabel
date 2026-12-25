#!/usr/bin/env python3
"""
Pre-Registered 100-Case Blind GenPowerCone Benchmark (seed = 20270601, v0.9.1).

Self-contained generator & evaluator (ZERO imports from run_genpow_500_benchmark.py)
designed to run identically both locally and on GitHub Actions `ubuntu-latest`
(`.github/workflows/prereg_rust_comparison.yml`) against upstream Rust `clarabel==0.11.1`.

Buckets (5 x 20 = 100 instances):
  1. b1_disjoint_d2         (20): Strictly disjoint d2 in {3,5,7,24,40,48,80,96} (zero overlap with dev500 [8,20])
  2. b2_skewed_weights      (20): Extreme skewed exponents alpha_min in [1e-4, 5e-3], d2 in {6,22,36,56}
  3. b3_multi_genpow        (20): 2-5 coupled GenPowerCones with shared budget equalities
  4. b4_mixed_soc_eq_scaled (20): Mixed GenPow + SOC + Zero + Nonneg with data scaling 10^[-3..+3]
  5. b5_analytical_cert     (20): 10 closed-form analytical bounded optima + 10 strictly PrimalInfeasible cones
"""
from __future__ import annotations

import argparse
import hashlib
import json
import math
import os
import re
import shutil
import subprocess
import sys
import tempfile
import time
from pathlib import Path

for _env in (
    "OPENBLAS_NUM_THREADS",
    "OMP_NUM_THREADS",
    "MKL_NUM_THREADS",
    "VECLIB_MAXIMUM_THREADS",
    "NUMEXPR_NUM_THREADS",
    "RAYON_NUM_THREADS",
):
    os.environ[_env] = "1"

import numpy as np
import scipy.sparse as sp
import clarabel

REPO_ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(REPO_ROOT / "scripts"))
import external_kkt_verifier as extv  # noqa: E402


RUST_CONFIGS = [
    ("default", {}),
    ("iter500", {"max_iter": 500}),
    ("reg1e7_iter500", {"max_iter": 500, "static_regularization_constant": 1e-7}),
    ("step095_iter500", {"max_iter": 500, "max_step_fraction": 0.95}),
]


def _norm_alpha(raw: np.ndarray) -> list[float]:
    arr = np.maximum(np.asarray(raw, dtype=np.float64), 1e-6)
    arr = arr / float(np.sum(arr))
    vals = [float(x) for x in arr]
    vals[-1] = max(1e-6, 1.0 - sum(vals[:-1]))
    s = sum(vals)
    return [x / s for x in vals]


def _interior_point_cone(rng: np.random.Generator, ctype: str, param) -> tuple[np.ndarray, np.ndarray]:
    if ctype == "zero":
        d = int(param)
        return np.zeros(d, dtype=np.float64), rng.normal(0.0, 0.7, size=d)
    if ctype == "nonneg":
        d = int(param)
        return rng.uniform(0.3, 2.0, size=d), rng.uniform(0.3, 2.0, size=d)
    if ctype == "soc":
        d = int(param)
        ws = rng.normal(0.0, 0.5, size=d - 1)
        wz = rng.normal(0.0, 0.5, size=d - 1)
        ts = float(np.linalg.norm(ws)) + float(rng.uniform(0.5, 1.5))
        tz = float(np.linalg.norm(wz)) + float(rng.uniform(0.5, 1.5))
        return np.concatenate([[ts], ws]), np.concatenate([[tz], wz])
    if ctype == "genpow":
        alpha, d2 = param
        d1 = len(alpha)
        us = rng.uniform(0.4, 2.5, size=d1)
        logp_s = sum(a * math.log(u) for a, u in zip(alpha, us))
        rad_s = math.exp(logp_s) * float(rng.uniform(0.25, 0.85))
        ws_dir = rng.normal(0.0, 1.0, size=d2)
        ws = ws_dir / max(1e-12, float(np.linalg.norm(ws_dir))) * rad_s
        uz = rng.uniform(0.4, 2.5, size=d1)
        logp_z = sum(a * math.log(u / a) for a, u in zip(alpha, uz))
        rad_z = math.exp(logp_z) * float(rng.uniform(0.25, 0.85))
        wz_dir = rng.normal(0.0, 1.0, size=d2)
        wz = wz_dir / max(1e-12, float(np.linalg.norm(wz_dir))) * rad_z
        return np.concatenate([us, ws]), np.concatenate([uz, wz])
    raise ValueError(ctype)


def _make_primal_dual_strict_feasible(
    rng: np.random.Generator,
    cid: str,
    bucket: str,
    cones: list[tuple[str, object]],
    n: int,
    scale_mag: float = 1.0,
    qp_rank_ratio: float = 0.4,
    density: float = 0.35,
) -> dict:
    s_parts, z_parts = [], []
    for ct, pr in cones:
        sp_v, zp_v = _interior_point_cone(rng, ct, pr)
        s_parts.append(sp_v)
        z_parts.append(zp_v)
    s0 = np.concatenate(s_parts)
    z0 = np.concatenate(z_parts)
    m = len(s0)
    x0 = rng.normal(0.0, 1.0, size=n)

    # Sparse random A with guaranteed non-empty columns/rows
    rows, cols, vals = [], [], []
    nnz_per_row = max(2, min(n, int(round(n * density))))
    for r in range(m):
        c_idx = rng.choice(n, size=nnz_per_row, replace=False)
        for c in c_idx:
            rows.append(r)
            cols.append(int(c))
            vals.append(float(rng.normal(0.0, 1.0)))
    A = sp.csc_matrix((vals, (rows, cols)), shape=(m, n), dtype=np.float64)
    A.sum_duplicates()
    A.eliminate_zeros()

    # Optional positive-semidefinite quadratic term P = B^T B / r
    r_p = max(1, int(round(n * qp_rank_ratio)))
    B = rng.normal(0.0, 0.4, size=(r_p, n))
    P_dense = (B.T @ B) / max(1.0, float(r_p)) + 0.05 * np.eye(n)
    P_sym = sp.csc_matrix(P_dense)
    P_triu = sp.triu(P_sym, format="csc")

    b = (A @ x0 + s0) * scale_mag
    if scale_mag != 1.0:
        A = A * scale_mag
        P_sym = P_sym * scale_mag
        P_triu = sp.triu(P_sym, format="csc")
        s0 = s0 * scale_mag
        z0 = z0 * scale_mag
    q = -(P_sym @ x0) - (A.T @ z0)

    gp_cones = [pr for ct, pr in cones if ct == "genpow"]
    d1_max = max(len(al) for al, _ in gp_cones)
    d2_max = max(d2 for _, d2 in gp_cones)
    alpha_min = min(min(al) for al, _ in gp_cones)
    return {
        "id": cid,
        "bucket": bucket,
        "task_type": "bounded",
        "d1": d1_max,
        "d2": d2_max,
        "alpha_min": alpha_min,
        "P_sym": P_sym,
        "P_triu": P_triu,
        "q": q,
        "A": A,
        "b": b,
        "cones": cones,
    }


def generate_blind_100(seed: int = 20270601) -> list[dict]:
    rng = np.random.default_rng(seed)
    cases: list[dict] = []

    # Bucket 1 (20): Strictly disjoint d2 in {3, 5, 7, 24, 40, 48, 80, 96} (zero overlap with dev500 [8,20])
    d2_b1 = [3, 5, 7, 24, 40, 48, 80, 96]
    for i in range(20):
        d1 = int(rng.integers(3, 11))
        d2 = d2_b1[i % len(d2_b1)]
        raw_a = rng.uniform(0.05, 1.0, size=d1)
        raw_a[0] = float(10.0 ** rng.uniform(-3.3, -0.6))
        alpha = _norm_alpha(raw_a)
        n = min(55, d1 + max(6, d2 // 3))
        cones = [("genpow", (alpha, d2)), ("nonneg", 4)]
        cases.append(_make_primal_dual_strict_feasible(rng, f"b1_disj_d2_{d2}_{i:02d}", "b1_disjoint_d2", cones, n))

    # Bucket 2 (20): Extreme skewed weights alpha_min in [1e-4, 5e-3], d2 in {6, 22, 36, 56}
    d2_b2 = [6, 22, 36, 56]
    for i in range(20):
        d1 = int(rng.integers(4, 15))
        d2 = d2_b2[i % len(d2_b2)]
        raw_a = np.geomspace(1.0, float(10.0 ** rng.uniform(-3.8, -2.3)), d1)
        rng.shuffle(raw_a)
        alpha = _norm_alpha(raw_a)
        n = min(50, d1 + max(6, d2 // 2))
        cones = [("genpow", (alpha, d2)), ("nonneg", 3)]
        cases.append(_make_primal_dual_strict_feasible(rng, f"b2_skew_d2_{d2}_{i:02d}", "b2_skewed_weights", cones, n))

    # Bucket 3 (20): Multi-GenPow coupled (2 to 5 GenPowerCones with shared equalities)
    d2_b3 = [4, 6, 24, 32]
    for i in range(20):
        k_cones = int(rng.integers(2, 6))
        cones = [("zero", 2)]
        tot_d = 0
        for j in range(k_cones):
            d1 = int(rng.integers(3, 8))
            d2 = d2_b3[(i + j) % len(d2_b3)]
            raw_a = rng.uniform(0.05, 1.0, size=d1)
            raw_a[0] = float(10.0 ** rng.uniform(-3.2, -0.9))
            alpha = _norm_alpha(raw_a)
            cones.append(("genpow", (alpha, d2)))
            tot_d += d1 + d2
        cones.append(("nonneg", 4))
        n = max(14, min(50, tot_d // 2))
        cases.append(_make_primal_dual_strict_feasible(rng, f"b3_multi_{k_cones}c_{i:02d}", "b3_multi_genpow", cones, n, density=0.25))

    # Bucket 4 (20): Mixed GenPow + SOC + Zero + Nonneg with data scaling 10^[-3..+3]
    for i in range(20):
        d1 = int(rng.integers(3, 10))
        d2 = [5, 7, 24, 40][i % 4]
        raw_a = rng.uniform(0.05, 1.0, size=d1)
        raw_a[0] = float(10.0 ** rng.uniform(-3.3, -0.8))
        alpha = _norm_alpha(raw_a)
        n_eq = int(rng.integers(2, 5))
        soc_d = int(rng.integers(4, 12))
        scale_mag = float(10.0 ** rng.uniform(-3.0, 3.0))
        cones = [("zero", n_eq), ("genpow", (alpha, d2)), ("soc", soc_d), ("nonneg", 4)]
        n = min(55, d1 + min(20, d2) + soc_d)
        cases.append(_make_primal_dual_strict_feasible(rng, f"b4_mixed_sc_{i:02d}", "b4_mixed_soc_eq_scaled", cones, n, scale_mag=scale_mag))

    # Bucket 5A (10): Closed-form analytical bounded GenPowerCone optima:
    #   max sum_k c_k w_k   s.t.  sum_i p_i u_i == B,  (u, w) in GenPowerCone(alpha, d2)
    #   Exact analytical solution: u_i* = B * alpha_i / p_i,
    #   ||w*||_2 = prod_i (B * alpha_i / p_i)^{alpha_i},  opt_val = -||c||_2 * ||w*||_2!
    for i in range(10):
        d1 = int(rng.integers(3, 11))
        d2 = [4, 7, 24, 32, 48][i % 5]
        raw_a = rng.uniform(0.08, 1.0, size=d1)
        raw_a[0] = float(10.0 ** rng.uniform(-2.8, -0.7))
        alpha = _norm_alpha(raw_a)
        prices = rng.uniform(0.5, 4.0, size=d1)
        budget = float(rng.uniform(5.0, 50.0))
        c_vec = rng.normal(0.0, 1.0, size=d2)
        c_norm = float(np.linalg.norm(c_vec))
        opt_w_norm = math.exp(sum(a * math.log(budget * a / p) for a, p in zip(alpha, prices)))
        known_opt = -c_norm * opt_w_norm
        n = d1 + d2
        # Row 0: ZeroCone sum_i p_i u_i == budget
        # Rows 1..d1+d2: -I x + s = 0 with s in GenPowerCone(alpha, d2)
        rows = [0] * d1 + list(range(1, n + 1))
        cols = list(range(d1)) + list(range(n))
        vals = [float(p) for p in prices] + [-1.0] * n
        A = sp.csc_matrix((vals, (rows, cols)), shape=(1 + n, n), dtype=np.float64)
        b = np.zeros(1 + n, dtype=np.float64)
        b[0] = budget
        q = np.concatenate([np.zeros(d1, dtype=np.float64), -c_vec])
        P_sym = sp.csc_matrix((n, n), dtype=np.float64)
        cases.append({
            "id": f"b5_analyt_opt_{i:02d}",
            "bucket": "b5_analytical_cert",
            "task_type": "bounded",
            "known_opt": known_opt,
            "d1": d1,
            "d2": d2,
            "alpha_min": min(alpha),
            "P_sym": P_sym,
            "P_triu": P_sym,
            "q": q,
            "A": A,
            "b": b,
            "cones": [("zero", 1), ("genpow", (alpha, d2))],
        })

    # Bucket 5B (10): Strictly PrimalInfeasible analytical GenPowerCone instances:
    #   u_0 + u_1 == -scale  with (u, w) in GenPowerCone(alpha, d2) (impossible since u >= 0!)
    for i in range(10):
        d1 = int(rng.integers(3, 9))
        d2 = [5, 7, 24, 36, 48][i % 5]
        raw_a = rng.uniform(0.08, 1.0, size=d1)
        raw_a[0] = float(10.0 ** rng.uniform(-2.8, -0.8))
        alpha = _norm_alpha(raw_a)
        n = d1 + d2
        infeas_rhs = -float(10.0 ** rng.uniform(-1.0, 2.0))
        rows = [0, 0] + list(range(1, n + 1))
        cols = [0, 1] + list(range(n))
        vals = [1.0, 1.0] + [-1.0] * n
        A = sp.csc_matrix((vals, (rows, cols)), shape=(1 + n, n), dtype=np.float64)
        b = np.zeros(1 + n, dtype=np.float64)
        b[0] = infeas_rhs
        q = rng.normal(0.0, 1.0, size=n)
        P_sym = sp.csc_matrix((n, n), dtype=np.float64)
        cases.append({
            "id": f"b5_analyt_infeas_{i:02d}",
            "bucket": "b5_analytical_cert",
            "task_type": "infeasible",
            "d1": d1,
            "d2": d2,
            "alpha_min": min(alpha),
            "P_sym": P_sym,
            "P_triu": P_sym,
            "q": q,
            "A": A,
            "b": b,
            "cones": [("zero", 1), ("genpow", (alpha, d2))],
        })

    return cases


def _prob_to_json(case: dict) -> str:
    P = case["P_triu"].tocsc()
    A = case["A"].tocsc()
    cones_j = []
    for ct, pr in case["cones"]:
        if ct == "zero":
            cones_j.append({"ZeroConeT": int(pr)})
        elif ct == "nonneg":
            cones_j.append({"NonnegativeConeT": int(pr)})
        elif ct == "soc":
            cones_j.append({"SecondOrderConeT": int(pr)})
        elif ct == "genpow":
            al, d2 = pr
            cones_j.append({"GenPowerConeT": [[float(x) for x in al], int(d2)]})
    obj = {
        "P": {"m": int(P.shape[0]), "n": int(P.shape[1]), "colptr": P.indptr.tolist(), "rowval": P.indices.tolist(), "nzval": P.data.tolist()},
        "q": [float(x) for x in case["q"]],
        "A": {"m": int(A.shape[0]), "n": int(A.shape[1]), "colptr": A.indptr.tolist(), "rowval": A.indices.tolist(), "nzval": A.data.tolist()},
        "b": [float(x) for x in case["b"]],
        "cones": cones_j,
    }
    return json.dumps(obj, separators=(",", ":"))


def run_mbt_variants(cases: list[dict], variants: list[tuple[str, bool, bool, bool]]) -> dict[str, dict[str, dict]]:
    tmp_dir = tempfile.mkdtemp(prefix="cb_blind100_")
    try:
        bench_dir = os.path.join(tmp_dir, "bench")
        cmd_dir = os.path.join(bench_dir, "cmd")
        os.makedirs(cmd_dir, exist_ok=True)
        mod_txt = (REPO_ROOT / "moon.mod").read_text(encoding="utf-8")
        pkg_ver = re.search(r'version\s*=\s*"([^"]+)"', mod_txt).group(1)
        Path(tmp_dir, "moon.work").write_text(f'members = [\n  "bench",\n  "{REPO_ROOT}",\n]\n', encoding="utf-8")
        Path(bench_dir, "moon.mod").write_text(
            f'name = "local/blind100"\nversion = "0.1.0"\nimport {{\n  "zhangjie520/clarabel@{pkg_ver}",\n}}\n',
            encoding="utf-8",
        )
        Path(cmd_dir, "moon.pkg").write_text(
            'import {\n  "zhangjie520/clarabel",\n  "moonbitlang/core/bench",\n}\n\npkgtype(kind: "executable")\n',
            encoding="utf-8",
        )
        chunk_sz = 20
        n_chunks = (len(cases) + chunk_sz - 1) // chunk_sz
        for ci in range(n_chunks):
            seg = cases[ci * chunk_sz : (ci + 1) * chunk_sz]
            body = [f'  out.push(("{c["id"]}", #|{_prob_to_json(c)}\n  ))' for c in seg]
            Path(cmd_dir, f"cases_{ci:02d}.mbt").write_text(
                f"///|\nfn load_chunk_{ci:02d}(out : Array[(String, String)]) -> Unit {{\n" + "\n".join(body) + "\n}\n",
                encoding="utf-8",
            )
        load_calls = "\n".join(f"  load_chunk_{ci:02d}(items)" for ci in range(n_chunks))
        var_calls = "\n".join(
            f'  run_variant("{vn}", {str(bn).lower()}, {str(bp).lower()}, {str(b3).lower()}, items)'
            for vn, bn, bp, b3 in variants
        )
        main_src = f"""///|
fn join_vec(v : ArrayView[Double]) -> String {{
  let sb = StringBuilder()
  for i in 0..<v.length() {{
    if i > 0 {{ sb.write_char(',') }}
    sb.write_string(v[i].to_string())
  }}
  sb.to_string()
}}

///|
fn run_variant(vname : String, bn : Bool, bp : Bool, b3 : Bool, items : Array[(String, String)]) -> Unit {{
  for item in items {{
    let (id, raw) = item
    let st_json = ",\\"settings\\":{{\\"genpow_normalized_barrier\\":" + bn.to_string() +
      ",\\"genpow_primal_dual_scaling\\":" + bp.to_string() +
      ",\\"genpow_third_order_correction\\":" + b3.to_string() + "}}}}"
    let trimmed = raw.trim_end(chars=" \\n\\r\\t").to_string()
    let patched = trimmed.unsafe_substring(start=0, end=trimmed.length() - 1) + st_json
    let t0 = @bench.monotonic_clock_start()
    let s2 = @clarabel.DefaultSolver::from_json_str(patched) catch {{
      e => {{ println("ERR|" + vname + "|" + id + "|" + e.to_string()); continue }}
    }}
    s2.solve()
    let dt_ms = @bench.monotonic_clock_end(t0) / 1000.0
    let sol = s2.solution
    println("OK|" + vname + "|" + id + "|" + sol.status.to_string() + "|" + sol.iterations.to_string() + "|" + dt_ms.to_string() + "|" + sol.obj_val.to_string())
    println("VEC|" + vname + "|" + id + "|" + join_vec(sol.x[:]) + "|" + join_vec(sol.s[:]) + "|" + join_vec(sol.z[:]))
  }}
}}

///|
fn main {{
  let items : Array[(String, String)] = []
{load_calls}
{var_calls}
}}
"""
        Path(cmd_dir, "main.mbt").write_text(main_src, encoding="utf-8")
        env = os.environ.copy()
        env["PATH"] = f"{Path.home() / '.moon' / 'bin'}:{env.get('PATH', '')}"
        proc = subprocess.run(
            ["moon", "run", "--target", "native", "--release", "cmd"],
            cwd=bench_dir,
            env=env,
            capture_output=True,
            text=True,
            check=True,
        )
        out: dict[str, dict[str, dict]] = {vn: {} for vn, _, _, _ in variants}
        for line in proc.stdout.splitlines():
            if line.startswith("OK|"):
                _, vn, cid, st, it, ms, obj = line.split("|", 6)
                out[vn][cid] = {
                    "status": st,
                    "iters": int(it),
                    "ms": float(ms),
                    "obj": float("nan") if obj == "NaN" else float(obj),
                    "panic": False,
                }
            elif line.startswith("VEC|"):
                _, vn, cid, xs, ss, zs = line.split("|", 5)
                out[vn][cid]["x"] = [float(v) for v in xs.split(",")] if xs else []
                out[vn][cid]["s"] = [float(v) for v in ss.split(",")] if ss else []
                out[vn][cid]["z"] = [float(v) for v in zs.split(",")] if zs else []
            elif line.startswith("ERR|"):
                _, vn, cid, msg = line.split("|", 3)
                out[vn][cid] = {"status": "Error", "iters": 0, "ms": 0.0, "obj": float("nan"), "panic": True, "err": msg}
        return out
    finally:
        shutil.rmtree(tmp_dir, ignore_errors=True)


def _to_rust_cones(cones: list[tuple[str, object]]) -> list:
    out = []
    for ct, pr in cones:
        if ct == "zero":
            out.append(clarabel.ZeroConeT(int(pr)))
        elif ct == "nonneg":
            out.append(clarabel.NonnegativeConeT(int(pr)))
        elif ct == "soc":
            out.append(clarabel.SecondOrderConeT(int(pr)))
        elif ct == "genpow":
            al, d2 = pr
            out.append(clarabel.GenPowerConeT([float(x) for x in al], int(d2)))
    return out


def run_rust_configs(cases: list[dict]) -> dict[str, dict[str, dict]]:
    res: dict[str, dict[str, dict]] = {cname: {} for cname, _ in RUST_CONFIGS}
    for c in cases:
        P_r = c["P_triu"].tocsc()
        A_r = c["A"].tocsc()
        q_r = np.asarray(c["q"], dtype=np.float64)
        b_r = np.asarray(c["b"], dtype=np.float64)
        rc = _to_rust_cones(c["cones"])
        for cname, kwargs in RUST_CONFIGS:
            st = clarabel.DefaultSettings()
            st.verbose = False
            for k, v in kwargs.items():
                setattr(st, k, v)
            t0 = time.perf_counter()
            try:
                solver = clarabel.DefaultSolver(P_r, q_r, A_r, b_r, rc, st)
                sol = solver.solve()
                dt_ms = (time.perf_counter() - t0) * 1000.0
                res[cname][c["id"]] = {
                    "status": str(sol.status),
                    "iters": int(sol.iterations),
                    "ms": dt_ms,
                    "obj": float(sol.obj_val),
                    "x": np.asarray(sol.x, dtype=np.float64).tolist(),
                    "s": np.asarray(sol.s, dtype=np.float64).tolist(),
                    "z": np.asarray(sol.z, dtype=np.float64).tolist(),
                    "panic": False,
                }
            except BaseException as exc:
                dt_ms = (time.perf_counter() - t0) * 1000.0
                res[cname][c["id"]] = {
                    "status": "PANIC",
                    "iters": 0,
                    "ms": dt_ms,
                    "obj": float("nan"),
                    "x": [],
                    "s": [],
                    "z": [],
                    "panic": True,
                    "err": str(exc)[:180],
                }
    return res


def _verify_entry(c: dict, rec: dict) -> dict:
    if rec.get("panic") or rec["status"] == "PANIC":
        return {
            "verdict": "FAIL",
            "reason": "process_panic",
            "kkt_pass": False,
            "dimacs_1e6_pass": False,
            "both_pass": False,
            "ray_pass": False,
            "task_pass": False,
            "max_rel": float("inf"),
            "dimacs_rel": float("inf"),
            "r_p_raw": float("inf"),
            "r_d_raw": float("inf"),
        }
    rep = extv.verify_external(
        c["P_sym"], c["q"], c["A"], c["b"], c["cones"], rec["x"], rec["s"], rec["z"], rec["status"]
    )
    if c["task_type"] == "infeasible":
        rep["task_pass"] = bool(rep.get("ray_pass", False) and rec["status"] == "PrimalInfeasible")
    else:
        rep["task_pass"] = bool(rep["both_pass"])
    return rep


def mcnemar_exact_p(a_only: int, b_only: int) -> float:
    n = a_only + b_only
    if n == 0:
        return 1.0
    k = min(a_only, b_only)
    tail = sum(math.comb(n, i) for i in range(k + 1)) / (2.0 ** n)
    return min(1.0, 2.0 * tail)


def _rank_oracle(rep: dict, is_infeas: bool) -> tuple[int, float]:
    ok = rep.get("ray_pass", False) if is_infeas else rep.get("both_pass", False)
    if ok:
        return (3, -float(rep.get("max_rel", 1.0)))
    if rep["verdict"] == "REDUCED":
        return (2, -float(rep.get("max_rel", 1.0)))
    if rep.get("reason") != "process_panic":
        return (1, -float(rep.get("max_rel", 1e9)) if math.isfinite(rep.get("max_rel", 1e9)) else -1e9)
    return (0, -1e9)


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--seed", type=int, default=20270601)
    ap.add_argument("--out", type=str, default=str(REPO_ROOT / "examples/prereg_blind_100/results_blind_100.json"))
    args = ap.parse_args()

    t_start = time.perf_counter()
    cases = generate_blind_100(args.seed)
    mbt_variants = [
        ("B_norm_only", True, False, False),
        ("C_norm_pd", True, True, False),
        ("E_full_v09", True, True, True),
    ]
    mbt_raw = run_mbt_variants(cases, mbt_variants)
    rust_raw = run_rust_configs(cases)

    # Verify every solver on every instance
    per_case = []
    solvers = ["B_norm_only", "C_norm_pd", "E_full_v09", "Rust_Default", "Rust_BestFixed", "Rust_Oracle4"]
    counts_bounded = {s: {"kkt": 0, "dimacs": 0, "both": 0, "reduced": 0, "fail_nonpanic": 0, "panic": 0, "tot_ms": 0.0, "tot_4cfg_ms": 0.0} for s in solvers}
    counts_infeas = {s: {"ray_pass": 0, "fail_nonpanic": 0, "panic": 0} for s in solvers}
    bucket_pass = {}

    for c in cases:
        cid = c["id"]
        bkt = c["bucket"]
        is_inf = c["task_type"] == "infeasible"
        bucket_pass.setdefault(bkt, {s: 0 for s in solvers} | {"n": 0, "task_type": "mixed" if bkt == "b5_analytical_cert" else "bounded"})
        bucket_pass[bkt]["n"] += 1

        prob_sha = hashlib.sha256(_prob_to_json(c).encode("utf-8")).hexdigest()[:16]
        row_out = {
            "id": cid,
            "bucket": bkt,
            "task_type": c["task_type"],
            "sha256_16": prob_sha,
            "d1": c["d1"],
            "d2": c["d2"],
            "alpha_min": round(c["alpha_min"], 6),
        }
        if "known_opt" in c:
            row_out["known_opt"] = c["known_opt"]

        # Evaluate MoonBit variants
        s_reps = {}
        for vn in ("B_norm_only", "C_norm_pd", "E_full_v09"):
            rec = mbt_raw[vn][cid]
            rep = _verify_entry(c, rec)
            s_reps[vn] = (rec, rep)

        # Evaluate Rust Default, BestFixed (step095_iter500), and Oracle4
        r_all = []
        sum_4cfg_ms = 0.0
        for cname, _ in RUST_CONFIGS:
            rec = rust_raw[cname][cid]
            sum_4cfg_ms += rec["ms"]
            rep = _verify_entry(c, rec)
            r_all.append((cname, rec, rep))
        s_reps["Rust_Default"] = (r_all[0][1], r_all[0][2])
        s_reps["Rust_BestFixed"] = (r_all[3][1], r_all[3][2])
        best_cfg, best_rec, best_rep = max(r_all, key=lambda x: _rank_oracle(x[2], is_inf))
        ora_rec = dict(best_rec)
        ora_rec["selected_cfg"] = best_cfg
        ora_rec["sum_4cfg_ms"] = sum_4cfg_ms
        s_reps["Rust_Oracle4"] = (ora_rec, best_rep)

        for s in solvers:
            rec, rep = s_reps[s]
            if not is_inf:
                cb = counts_bounded[s]
                cb["kkt"] += int(rep["kkt_pass"])
                cb["dimacs"] += int(rep["dimacs_1e6_pass"])
                cb["both"] += int(rep["both_pass"])
                cb["tot_ms"] += rec["ms"]
                cb["tot_4cfg_ms"] += rec.get("sum_4cfg_ms", rec["ms"])
                if not rep["both_pass"]:
                    if rec.get("panic"):
                        cb["panic"] += 1
                    elif rep["verdict"] == "REDUCED":
                        cb["reduced"] += 1
                    else:
                        cb["fail_nonpanic"] += 1
                if rep["both_pass"]:
                    bucket_pass[bkt][s] += 1
            else:
                ci = counts_infeas[s]
                if rep.get("task_pass"):
                    ci["ray_pass"] += 1
                    bucket_pass[bkt][s] += 1
                elif rec.get("panic"):
                    ci["panic"] += 1
                else:
                    ci["fail_nonpanic"] += 1

            entry_compact = {
                "status": rec["status"],
                "iters": rec["iters"],
                "ms": round(rec["ms"], 3),
                "verdict": rep["verdict"],
                "kkt_pass": bool(rep["kkt_pass"]),
                "dimacs_1e6_pass": bool(rep["dimacs_1e6_pass"]),
                "both_pass": bool(rep["both_pass"]),
                "ray_pass": bool(rep.get("ray_pass", False)),
                "task_pass": bool(rep.get("task_pass", False)),
                "r_p_raw": rep["r_p_raw"] if math.isfinite(rep["r_p_raw"]) else None,
                "r_d_raw": rep["r_d_raw"] if math.isfinite(rep["r_d_raw"]) else None,
                "max_rel": rep["max_rel"] if math.isfinite(rep["max_rel"]) else None,
                "dimacs_rel": rep["dimacs_rel"] if math.isfinite(rep["dimacs_rel"]) else None,
                "panic": bool(rec.get("panic", False)),
            }
            if "known_opt" in c and math.isfinite(rec["obj"]):
                entry_compact["rel_err_vs_known_opt"] = abs(rec["obj"] - c["known_opt"]) / max(1.0, abs(c["known_opt"]))
            if s == "Rust_Oracle4":
                entry_compact["selected_cfg"] = rec["selected_cfg"]
                entry_compact["sum_4cfg_ms"] = round(rec["sum_4cfg_ms"], 3)
            row_out[s] = entry_compact

        per_case.append(row_out)

    # Paired 2x2 McNemar contingency on bounded 90 cases
    bounded_rows = [r for r in per_case if r["task_type"] == "bounded"]
    infeas_rows = [r for r in per_case if r["task_type"] == "infeasible"]
    paired = {}
    for other in ("B_norm_only", "C_norm_pd", "Rust_Default", "Rust_BestFixed", "Rust_Oracle4"):
        both = sum(1 for r in bounded_rows if r["E_full_v09"]["both_pass"] and r[other]["both_pass"])
        e_only = sum(1 for r in bounded_rows if r["E_full_v09"]["both_pass"] and not r[other]["both_pass"])
        o_only = sum(1 for r in bounded_rows if not r["E_full_v09"]["both_pass"] and r[other]["both_pass"])
        neither = sum(1 for r in bounded_rows if not r["E_full_v09"]["both_pass"] and not r[other]["both_pass"])
        paired[f"E_vs_{other}"] = {
            "both": both,
            "e_only": e_only,
            "other_only": o_only,
            "neither": neither,
            "net_gain": e_only - o_only,
            "mcnemar_exact_p": mcnemar_exact_p(e_only, o_only),
        }

    # Exact observed parameter stats & disjointness check
    dev_d2 = set(range(8, 21))
    b1_d2 = sorted({r["d2"] for r in per_case if r["bucket"] == "b1_disjoint_d2"})
    all_d2 = sorted({r["d2"] for r in per_case})
    all_d1 = [r["d1"] for r in per_case]
    all_amin = [r["alpha_min"] for r in per_case]

    # Non-PASS cases of E_full_v09
    e_non_pass = [
        {
            "id": r["id"],
            "bucket": r["bucket"],
            "task_type": r["task_type"],
            "d1": r["d1"],
            "d2": r["d2"],
            "alpha_min": r["alpha_min"],
            "E_full_v09": r["E_full_v09"],
            "Rust_BestFixed": r["Rust_BestFixed"],
            "Rust_Oracle4": r["Rust_Oracle4"],
        }
        for r in per_case
        if not r["E_full_v09"]["task_pass"]
    ]

    summary = {
        "seed": args.seed,
        "clarabel_rust_version": getattr(clarabel, "__version__", "0.11.1"),
        "elapsed_s": round(time.perf_counter() - t_start, 2),
        "n_total": len(cases),
        "n_bounded": len(bounded_rows),
        "n_infeasible": len(infeas_rows),
        "observed_stats": {
            "d1_range": [min(all_d1), max(all_d1)],
            "d2_unique_all": all_d2,
            "b1_d2_unique": b1_d2,
            "b1_d2_overlap_with_dev500": sorted(set(b1_d2) & dev_d2),
            "alpha_min_range": [min(all_amin), max(all_amin)],
        },
        "bounded_90_summary": counts_bounded,
        "infeasible_10_summary": counts_infeas,
        "buckets": bucket_pass,
        "paired_mcnemar_bounded_90": paired,
        "e_non_pass_all": e_non_pass,
        "cases": per_case,
    }

    out_path = Path(args.out)
    out_path.parent.mkdir(parents=True, exist_ok=True)
    out_path.write_text(json.dumps(summary, indent=2), encoding="utf-8")

    print(f"=== PRE-REGISTERED BLIND 100 (seed={args.seed}, bounded=90, infeas=10, {summary['elapsed_s']}s) ===")
    print(f"b1_disjoint_d2 overlap with dev500 [8..20]: {summary['observed_stats']['b1_d2_overlap_with_dev500']}")
    print("BOUNDED 90:")
    for s in solvers:
        cb = counts_bounded[s]
        extra = f" (4-cfg sum={cb['tot_4cfg_ms']:.1f}ms)" if s == "Rust_Oracle4" else ""
        print(f"  {s:16s} | KKT={cb['kkt']:2d}/90 DIMACS={cb['dimacs']:2d}/90 BOTH={cb['both']:2d}/90 | RED={cb['reduced']:2d} FAIL_NP={cb['fail_nonpanic']:2d} PANIC={cb['panic']:2d} | ms={cb['tot_ms']:.1f}{extra}")
    print("INFEASIBLE 10 (v0.9.1 dual-check PRIMAL_RAY_PASS):")
    for s in solvers:
        ci = counts_infeas[s]
        print(f"  {s:16s} | PRIMAL_RAY_PASS={ci['ray_pass']:2d}/10 | FAIL_NP={ci['fail_nonpanic']:2d} PANIC={ci['panic']:2d}")
    print("PAIRED MCNEMAR (bounded 90):")
    for k, v in paired.items():
        print(f"  {k:24s} | both={v['both']} E_only={v['e_only']} other_only={v['other_only']} neither={v['neither']} net={v['net_gain']:+d} p={v['mcnemar_exact_p']:.4g}")
    print(f"E_full non-PASS count: {len(e_non_pass)}")
    for r in e_non_pass:
        e = r["E_full_v09"]
        print(f"  NON-PASS: {r['id']} ({r['d1']},{r['d2']},a={r['alpha_min']}) -> {e['status']}({e['iters']}) {e['verdict']} cl={e['max_rel']} dim={e['dimacs_rel']} | RustFix={r['Rust_BestFixed']['verdict']}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
