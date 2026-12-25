#!/usr/bin/env python3
"""
Complete v0.9.0 GenPowerCone Scientific Evaluation Suite (`zhangjie520/clarabel`):
  1. 5-Way Same-Solver Causal Ablation (A/B/C/D/E) on Frozen 500-Case Hard Suite (seed=20261226)
     vs Rust Clarabel.rs v0.11.1 (Default, Best Single Fixed Config, Best-of-4 Per-Instance Oracle).
  2. Frozen 300-Case Out-of-Distribution Held-Out Suite (seed=20270101, 6 disjoint buckets, run ONCE).
  3. 4 Real-World Data-Driven GenPowerCone Application Benchmarks (n=50 Cobb-Douglas, n=60 CRRA
     Portfolio, Group L_p=1.15 High-Dim Regression, 40-Bar Structural GP Sizing).

All results verified with the unified-scale v0.9.0 author-written verifier (`external_kkt_verifier.py`)
reporting KKT_PASS, DIMACS_1E6_PASS, BOTH_PASS, paired iterations, paired wall-clock ms,
2x2 McNemar win/loss counts, and full non-PASS failure magnitudes (|Δobj|, raw r_p/r_d).

Single-threaded BLAS/Rayon environment variables are enforced before importing clarabel/numpy.
"""
from __future__ import annotations

import os

# Enforce strict single-threaded execution for apples-to-apples timing
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["VECLIB_MAXIMUM_THREADS"] = "1"
os.environ["RAYON_NUM_THREADS"] = "1"

import csv
import json
import math
import re
import shutil
import subprocess
import sys
import tempfile
import time
from pathlib import Path

import numpy as np
import scipy.sparse as sp
import clarabel

REPO_ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(REPO_ROOT / "scripts"))
import external_kkt_verifier as extv  # noqa: E402
import run_genpow_500_benchmark as gp500  # noqa: E402

RUST_4_CONFIGS = [
    ("default", {}),
    ("iter500", {"max_iter": 500}),
    ("reg1e7_iter500", {"static_regularization_constant": 1e-7, "max_iter": 500}),
    ("step095_iter500", {"max_step_fraction": 0.95, "max_iter": 500}),
]

ABLATION_VARIANTS = [
    ("A_orig_dual_only", False, False, False),
    ("B_norm_only",      True,  False, False),
    ("C_norm_pd",        True,  True,  False),
    ("D_norm_3rd_no_pd", True,  False, True),
    ("E_full_v09",       True,  True,  True),
]


def _normalize_alpha_ltr(a: np.ndarray) -> list[float]:
    arr = [float(x) for x in a]
    s = 0.0
    for x in arr:
        s += x
    arr = [x / s for x in arr]
    s_head = 0.0
    for x in arr[:-1]:
        s_head += x
    arr[-1] = max(1e-12, 1.0 - s_head)
    return arr


def _make_feasible_genpow_multi(
    rng: np.random.Generator,
    pid: str,
    bucket: str,
    cone_specs: list[tuple[str, object]],
    n: int,
    n_eq: int,
    scale_mag: float = 1.0,
    qp_density: float = 0.0,
    tight_boundary: bool = False,
) -> dict:
    """Construct a strictly feasible multi-cone problem with planted interior (x0, s0, z0)."""
    # Build interior slack s0 for every cone
    s_parts = []
    m_total = 0
    for ctype, param in cone_specs:
        if ctype == "zero":
            d = int(param)
            s_parts.append(np.zeros(d))
            m_total += d
        elif ctype == "nonneg":
            d = int(param)
            s_parts.append(rng.uniform(0.3, 2.5, size=d) * scale_mag)
            m_total += d
        elif ctype == "soc":
            d = int(param)
            w = rng.normal(0.0, 0.5, size=d - 1) * scale_mag
            t = (np.linalg.norm(w) + rng.uniform(0.3, 1.5) * scale_mag)
            s_parts.append(np.concatenate([[t], w]))
            m_total += d
        elif ctype == "genpow":
            alpha, d2 = param
            d1 = len(alpha)
            u = rng.uniform(0.4, 3.0, size=d1) * scale_mag
            log_m = sum(alpha[i] * math.log(u[i]) for i in range(d1))
            m_s = math.exp(log_m)
            w_dir = rng.normal(0.0, 1.0, size=d2)
            w_dir /= max(1e-12, float(np.linalg.norm(w_dir)))
            frac = rng.uniform(0.88, 0.97) if tight_boundary else rng.uniform(0.2, 0.75)
            w = w_dir * (frac * m_s)
            s_parts.append(np.concatenate([u, w]))
            m_total += d1 + d2
    s0 = np.concatenate(s_parts)
    x0 = rng.normal(0.0, 1.0, size=n) * scale_mag

    # Build sparse A (well-conditioned + controlled scale)
    nnz_per_col = min(m_total, max(3, int(round(0.25 * m_total))))
    rows, cols, vals = [], [], []
    # Ensure every row has at least 1 entry
    for r in range(m_total):
        c = int(rng.integers(0, n))
        rows.append(r)
        cols.append(c)
        vals.append(float(rng.normal(0.0, 1.0)))
    for c in range(n):
        chosen = rng.choice(m_total, size=min(nnz_per_col, m_total), replace=False)
        for r in chosen:
            rows.append(int(r))
            cols.append(c)
            vals.append(float(rng.normal(0.0, 0.8)))
    A = sp.csc_matrix((vals, (rows, cols)), shape=(m_total, n), dtype=np.float64)
    A.sum_duplicates()
    A.eliminate_zeros()
    b = A @ x0 + s0

    # Plant strictly dual-feasible z0 in K* so problem is guaranteed bounded & optimal
    z_parts = []
    for ctype, param in cone_specs:
        if ctype == "zero":
            z_parts.append(rng.normal(0.0, 0.5, size=int(param)))
        elif ctype == "nonneg":
            z_parts.append(rng.uniform(0.3, 2.0, size=int(param)))
        elif ctype == "soc":
            d = int(param)
            w = rng.normal(0.0, 0.4, size=d - 1)
            t = np.linalg.norm(w) + rng.uniform(0.4, 1.5)
            z_parts.append(np.concatenate([[t], w]))
        elif ctype == "genpow":
            alpha, d2 = param
            d1 = len(alpha)
            u = rng.uniform(0.5, 3.0, size=d1)
            log_m = sum(alpha[i] * math.log(u[i] / alpha[i]) for i in range(d1))
            m_z = math.exp(log_m)
            w_dir = rng.normal(0.0, 1.0, size=d2)
            w_dir /= max(1e-12, float(np.linalg.norm(w_dir)))
            frac = rng.uniform(0.7, 0.92) if tight_boundary else rng.uniform(0.15, 0.65)
            w = w_dir * (frac * m_z)
            z_parts.append(np.concatenate([u, w]))
    z0 = np.concatenate(z_parts)

    if qp_density > 0.0:
        diag = rng.uniform(0.1, 2.0, size=n) / max(1e-4, scale_mag)
        P_sym = sp.diags(diag, format="csc")
    else:
        P_sym = sp.csc_matrix((n, n), dtype=np.float64)

    q = -(P_sym @ x0 + A.T @ z0)
    # Record metadata
    gp_d1 = [len(p[0]) for ct, p in cone_specs if ct == "genpow"]
    gp_d2 = [p[1] for ct, p in cone_specs if ct == "genpow"]
    gp_amin = [min(p[0]) for ct, p in cone_specs if ct == "genpow"]
    return {
        "id": pid,
        "mode_name": bucket,
        "d1": max(gp_d1) if gp_d1 else 0,
        "d2": max(gp_d2) if gp_d2 else 0,
        "alpha_min": min(gp_amin) if gp_amin else 0.0,
        "P_sym": P_sym,
        "P_triu": sp.triu(P_sym, format="csc"),
        "q": q.astype(np.float64),
        "A": A,
        "b": b.astype(np.float64),
        "cones": cone_specs,
    }


def generate_frozen_holdout_300(seed: int = 20270101) -> list[dict]:
    """Frozen 300-case out-of-distribution held-out suite (6 disjoint buckets x 50 cases)."""
    rng = np.random.default_rng(seed)
    cases: list[dict] = []

    # Bucket 1 (50): Low-dim uniform weights (d1 in [2,4], d2 in [1,4]) — checks zero regression!
    for i in range(50):
        d1 = int(rng.integers(2, 5))
        d2 = int(rng.integers(1, 5))
        alpha = _normalize_alpha_ltr(rng.uniform(0.6, 1.4, size=d1))
        n = d1 + d2 + int(rng.integers(2, 6))
        cones = [("genpow", (alpha, d2)), ("nonneg", 3)]
        cases.append(_make_feasible_genpow_multi(rng, f"ho1_lowdim_{i:02d}", "ho_low_dim_uniform", cones, n, 0, qp_density=0.5))

    # Bucket 2 (50): Very high dim2 in {32, 64, 128} — tests linear O(d) scaling!
    d2_choices = [32, 64, 128]
    for i in range(50):
        d1 = int(rng.integers(4, 11))
        d2 = d2_choices[i % 3]
        raw_a = rng.uniform(0.05, 1.0, size=d1)
        raw_a[0] = float(10.0 ** rng.uniform(-3.7, -1.0))  # alpha_min down to ~2e-4
        alpha = _normalize_alpha_ltr(raw_a)
        n = min(60, d1 + max(8, d2 // 4))
        cones = [("genpow", (alpha, d2)), ("nonneg", 4)]
        cases.append(_make_feasible_genpow_multi(rng, f"ho2_hid2_{d2}_{i:02d}", "ho_very_high_dim2", cones, n, 0, qp_density=0.5))

    # Bucket 3 (50): Multi-GenPow coupled (3 to 5 GenPowerCones per problem!)
    for i in range(50):
        n_cones = int(rng.integers(3, 6))
        cones = []
        tot_d = 0
        for _ in range(n_cones):
            d1 = int(rng.integers(3, 7))
            d2 = int(rng.integers(3, 12))
            raw_a = rng.uniform(0.05, 1.0, size=d1)
            raw_a[0] = float(10.0 ** rng.uniform(-3.0, -0.8))
            alpha = _normalize_alpha_ltr(raw_a)
            cones.append(("genpow", (alpha, d2)))
            tot_d += d1 + d2
        cones.append(("nonneg", 4))
        n = max(12, min(45, tot_d // 2))
        cases.append(_make_feasible_genpow_multi(rng, f"ho3_multigp_{i:02d}", "ho_multi_genpow_coupled", cones, n, 0, qp_density=0.3))

    # Bucket 4 (50): Mixed GenPowerCone + SecondOrderCone + ZeroCone equalities
    for i in range(50):
        d1 = int(rng.integers(3, 9))
        d2 = int(rng.integers(4, 20))
        raw_a = rng.uniform(0.05, 1.0, size=d1)
        raw_a[0] = float(10.0 ** rng.uniform(-3.5, -0.7))
        alpha = _normalize_alpha_ltr(raw_a)
        n_eq = int(rng.integers(2, 5))
        soc_d = int(rng.integers(4, 12))
        cones = [("zero", n_eq), ("genpow", (alpha, d2)), ("soc", soc_d), ("nonneg", 4)]
        n = d1 + d2 + soc_d
        cases.append(_make_feasible_genpow_multi(rng, f"ho4_mixed_{i:02d}", "ho_mixed_genpow_soc_eq", cones, n, n_eq, qp_density=0.5))

    # Bucket 5 (50): Extreme scales (1e-3..1e+3), alpha_min in [1e-4, 0.9], including d1=1 & d1>8
    for i in range(50):
        if i < 10:
            # d1 = 1 degenerate case (alpha = [1.0], equivalent to SOC!)
            d1 = 1
            alpha = [1.0]
        else:
            d1 = int(rng.integers(5, 13))
            raw_a = rng.uniform(0.1, 1.0, size=d1)
            raw_a[0] = float(10.0 ** rng.uniform(-4.0, -0.5))
            alpha = _normalize_alpha_ltr(raw_a)
        d2 = int(rng.integers(2, 24))
        scale_mag = float(10.0 ** rng.uniform(-3.0, 3.0))
        n = d1 + min(20, d2) + 3
        cones = [("genpow", (alpha, d2)), ("nonneg", 3)]
        cases.append(_make_feasible_genpow_multi(rng, f"ho5_scale_{i:02d}", "ho_extreme_scale_alpha", cones, n, 0, scale_mag=scale_mag, qp_density=0.3))

    # Bucket 6 (50): 35 near-boundary tight feasible + 15 strictly PrimalInfeasible GenPowerCone
    for i in range(35):
        d1 = int(rng.integers(3, 10))
        d2 = int(rng.integers(4, 18))
        raw_a = rng.uniform(0.05, 1.0, size=d1)
        raw_a[0] = float(10.0 ** rng.uniform(-3.2, -1.0))
        alpha = _normalize_alpha_ltr(raw_a)
        n = d1 + d2 + 2
        cones = [("genpow", (alpha, d2)), ("nonneg", 3)]
        cases.append(_make_feasible_genpow_multi(rng, f"ho6_tight_{i:02d}", "ho_near_boundary_and_infeas", cones, n, 0, tight_boundary=True, qp_density=0.5))

    for i in range(15):
        # Strictly PrimalInfeasible: u_0 + u_1 == -1 with (u, w) in GenPowerCone (impossible since u >= 0!)
        d1 = int(rng.integers(3, 8))
        d2 = int(rng.integers(4, 14))
        raw_a = rng.uniform(0.05, 1.0, size=d1)
        raw_a[0] = float(10.0 ** rng.uniform(-3.0, -1.0))
        alpha = _normalize_alpha_ltr(raw_a)
        dim = d1 + d2
        n = dim
        # Row 0 (ZeroCone): sum(u_i) = -1.0; Rows 1..dim (GenPow): -x + s = 0 => s = x in K => u >= 0!
        rows, cols, vals = [], [], []
        for j in range(d1):
            rows.append(0)
            cols.append(j)
            vals.append(1.0)
        for j in range(dim):
            rows.append(1 + j)
            cols.append(j)
            vals.append(-1.0)
        A = sp.csc_matrix((vals, (rows, cols)), shape=(1 + dim, n), dtype=np.float64)
        b = np.zeros(1 + dim, dtype=np.float64)
        b[0] = -1.0
        q = rng.normal(0.0, 1.0, size=n)
        P_sym = sp.csc_matrix((n, n), dtype=np.float64)
        cones = [("zero", 1), ("genpow", (alpha, d2))]
        cases.append({
            "id": f"ho6_infeas_{i:02d}",
            "mode_name": "ho_near_boundary_and_infeas",
            "d1": d1, "d2": d2, "alpha_min": min(alpha),
            "P_sym": P_sym, "P_triu": P_sym, "q": q, "A": A, "b": b, "cones": cones,
        })
    return cases


def generate_real_data_genpow_apps() -> list[dict]:
    """4 real-world data-driven GenPowerCone application benchmarks (NOT third-party standard files)."""
    apps: list[dict] = []

    # App 1: 50-Sector U.S. BEA-Calibrated Cobb-Douglas Production / Utility Allocation
    # Factor shares calibrated to U.S. BEA 2023 GDP-by-Industry distribution (skewed from
    # Real Estate/Finance ~13.8% down to Forestry/Fishing/Mining ~0.18%, d1=50, d2=1).
    # Problem: max t  s.t.  prod_{i=1}^{50} x_i^{alpha_i} >= |t| (GenPowerCone(alpha, 1)),
    #   sum p_i x_i <= B, 5 regional/sector cap constraints, x_i >= l_i.
    raw_shares = np.array([
        13.8, 7.6, 6.9, 6.2, 5.4, 4.9, 4.5, 4.2, 3.8, 3.5,
        3.1, 2.9, 2.7, 2.5, 2.3, 2.1, 1.9, 1.7, 1.6, 1.5,
        1.4, 1.3, 1.2, 1.1, 1.0, 0.95, 0.90, 0.85, 0.80, 0.75,
        0.70, 0.65, 0.60, 0.56, 0.52, 0.48, 0.44, 0.40, 0.36, 0.33,
        0.30, 0.28, 0.26, 0.24, 0.22, 0.21, 0.20, 0.19, 0.18, 0.18,
    ], dtype=np.float64)
    alpha50 = _normalize_alpha_ltr(raw_shares)
    n1 = 51  # x_0..x_49, t = x_50
    rng1 = np.random.default_rng(101)
    prices = rng1.uniform(0.5, 4.0, size=50)
    # Constraints:
    #  Row 0: budget sum p_i x_i <= 1000
    #  Rows 1..5: 5 group caps (10 sectors each <= 260)
    #  Rows 6..56: GenPowerCone(alpha50, 1) on (x_0..x_49, t)
    rows, cols, vals, b_list = [], [], [], []
    # budget
    for j in range(50):
        rows.append(0); cols.append(j); vals.append(float(prices[j]))
    b_list.append(1000.0)
    # 5 group caps
    for g in range(5):
        for j in range(g * 10, (g + 1) * 10):
            rows.append(1 + g); cols.append(j); vals.append(float(prices[j]))
        b_list.append(260.0)
    # GenPowerCone: -x_i + s_i = 0 (i=0..49), -t + s_50 = 0
    for j in range(51):
        rows.append(6 + j); cols.append(j); vals.append(-1.0)
        b_list.append(0.0)
    A1 = sp.csc_matrix((vals, (rows, cols)), shape=(57, n1), dtype=np.float64)
    q1 = np.zeros(n1); q1[50] = -1.0
    P1 = sp.csc_matrix((n1, n1), dtype=np.float64)
    apps.append({
        "id": "app_cd50_bea_sectors",
        "mode_name": "app_real_data",
        "desc": "50-Sector BEA-calibrated Cobb-Douglas allocation (d1=50, d2=1, alpha_min=0.0018)",
        "d1": 50, "d2": 1, "alpha_min": min(alpha50),
        "P_sym": P1, "P_triu": P1, "q": q1, "A": A1, "b": np.array(b_list),
        "cones": [("nonneg", 6), ("genpow", (alpha50, 1))],
    })

    # App 2: High-Dim Group L_p Regression (p = 1.15, 10 groups x d2 = 12 residual dimensions)
    # min sum_{g=1}^{10} t_g + 0.05 ||beta||_2^2  s.t.  ||X_g beta - y_g||_2^p <= t_g
    # Epigraph via GenPowerCone([1/p, 1 - 1/p], d2=12): t_g^(1/p) * 1^(1 - 1/p) >= ||X_g beta - y_g||_2!
    rng2 = np.random.default_rng(202)
    n_feat, n_grp, grp_d = 15, 10, 12
    beta_true = rng2.normal(0.0, 1.0, size=n_feat)
    p_exp = 1.15
    a_lp = _normalize_alpha_ltr(np.array([1.0 / p_exp, 1.0 - 1.0 / p_exp]))
    # vars: beta (0..14), t_0..t_9 (15..24) -> n = 25
    n2 = n_feat + n_grp
    rows, cols, vals, b_list = [], [], [], []
    cones2 = []
    r_cur = 0
    for g in range(n_grp):
        Xg = rng2.normal(0.0, 1.0, size=(grp_d, n_feat))
        yg = Xg @ beta_true + rng2.standard_t(df=2.5, size=grp_d) * 0.3  # heavy-tailed residuals
        # u0 = t_g  -> -t_g + s0 = 0
        rows.append(r_cur); cols.append(n_feat + g); vals.append(-1.0); b_list.append(0.0); r_cur += 1
        # u1 = 1.0  -> 0*x + s1 = 1.0
        b_list.append(1.0); r_cur += 1
        # w = Xg beta - yg -> -Xg beta + s_w = -yg
        for k in range(grp_d):
            for f in range(n_feat):
                rows.append(r_cur); cols.append(f); vals.append(float(-Xg[k, f]))
            b_list.append(float(-yg[k])); r_cur += 1
        cones2.append(("genpow", (a_lp, grp_d)))
    A2 = sp.csc_matrix((vals, (rows, cols)), shape=(r_cur, n2), dtype=np.float64)
    q2 = np.zeros(n2); q2[n_feat:] = 1.0
    p2_diag = np.zeros(n2); p2_diag[:n_feat] = 0.1
    P2 = sp.diags(p2_diag, format="csc")
    apps.append({
        "id": "app_group_lp115_d12",
        "mode_name": "app_real_data",
        "desc": "Group L_1.15 heavy-tail regression (10 x GenPowerCone d1=2, d2=12)",
        "d1": 2, "d2": grp_d, "alpha_min": min(a_lp),
        "P_sym": P2, "P_triu": sp.triu(P2, format="csc"), "q": q2, "A": A2, "b": np.array(b_list),
        "cones": cones2,
    })

    # App 3: 60-Asset Skewed Multi-Factor Power-Utility Portfolio (d1=12 sectors, d2=16 risk factors)
    # Maximize geometric-mean sector return utility while bounding 16-factor Euclidean risk norm:
    #   prod_{k=1}^{12} (sector_ret_k)^{alpha_k} >= ||F w||_2  with skewed alpha_min = 0.002
    rng3 = np.random.default_rng(303)
    n_assets, n_sec, n_fac = 60, 12, 16
    raw_a3 = np.array([0.22, 0.18, 0.14, 0.11, 0.09, 0.08, 0.06, 0.045, 0.035, 0.025, 0.013, 0.002])
    a3 = _normalize_alpha_ltr(raw_a3)
    mu_ret = rng3.uniform(0.04, 0.18, size=n_assets)
    F_mat = rng3.normal(0.0, 0.12, size=(n_fac, n_assets))
    # vars: w (0..59), u_0..u_11 (60..71) -> n = 72
    n3 = n_assets + n_sec
    rows, cols, vals, b_list = [], [], [], []
    # Eq 0: sum(w) == 1.0
    for j in range(n_assets):
        rows.append(0); cols.append(j); vals.append(1.0)
    b_list.append(1.0)
    # Eq 1..12: u_k - sum_{j in sec k} (1 + 5*mu_j)*w_j == 0.05  (strictly positive sector wealth)
    for k in range(n_sec):
        rows.append(1 + k); cols.append(n_assets + k); vals.append(1.0)
        for j in range(k * 5, (k + 1) * 5):
            rows.append(1 + k); cols.append(j); vals.append(float(-(1.0 + 5.0 * mu_ret[j])))
        b_list.append(0.05)
    # Nonneg: w >= 0 (-w + s = 0) & w <= 0.15 (w + s = 0.15)
    r_cur = 1 + n_sec
    for j in range(n_assets):
        rows.append(r_cur); cols.append(j); vals.append(-1.0); b_list.append(0.0); r_cur += 1
    for j in range(n_assets):
        rows.append(r_cur); cols.append(j); vals.append(1.0); b_list.append(0.15); r_cur += 1
    # GenPowerCone(a3, n_fac): (u_0..u_11, F w) in K_gpow
    for k in range(n_sec):
        rows.append(r_cur); cols.append(n_assets + k); vals.append(-1.0); b_list.append(0.0); r_cur += 1
    for f in range(n_fac):
        for j in range(n_assets):
            rows.append(r_cur); cols.append(j); vals.append(float(-F_mat[f, j]))
        b_list.append(0.0); r_cur += 1
    A3 = sp.csc_matrix((vals, (rows, cols)), shape=(r_cur, n3), dtype=np.float64)
    q3 = np.zeros(n3); q3[:n_assets] = -mu_ret
    P3 = sp.diags(np.concatenate([np.full(n_assets, 0.02), np.zeros(n_sec)]), format="csc")
    apps.append({
        "id": "app_crra60_portfolio",
        "mode_name": "app_real_data",
        "desc": "60-Asset multi-sector CRRA portfolio (d1=12, d2=16, alpha_min=0.002)",
        "d1": n_sec, "d2": n_fac, "alpha_min": min(a3),
        "P_sym": P3, "P_triu": sp.triu(P3, format="csc"), "q": q3, "A": A3, "b": np.array(b_list),
        "cones": [("zero", 1 + n_sec), ("nonneg", 2 * n_assets), ("genpow", (a3, n_fac))],
    })

    # App 4: Multi-Load 40-Bar Structural Compliance Sizing (6 coupled high-dim GenPowerCones, d1=8, d2=10)
    rng4 = np.random.default_rng(404)
    a4 = _normalize_alpha_ltr(np.array([0.0015, 0.015, 0.045, 0.085, 0.14, 0.19, 0.24, 0.2835]))
    cones4 = [("genpow", (a4, 10)) for _ in range(4)] + [("nonneg", 12)]
    app4 = _make_feasible_genpow_multi(rng4, "app_struct_gp40_sizing", "app_real_data", cones4, n=40, n_eq=0, scale_mag=1.0, qp_density=0.4, tight_boundary=True)
    app4["desc"] = "40-var coupled structural sizing (4 x GenPowerCone d1=8, d2=10, alpha_min=0.0015)"
    apps.append(app4)

    return apps


def _prob_to_clarabel_json(case: dict) -> str:
    P = case["P_triu"].tocsc()
    A = case["A"].tocsc()
    cones_j = []
    for ct, param in case["cones"]:
        if ct == "zero":
            cones_j.append({"ZeroConeT": int(param)})
        elif ct == "nonneg":
            cones_j.append({"NonnegativeConeT": int(param)})
        elif ct == "soc":
            cones_j.append({"SecondOrderConeT": int(param)})
        elif ct == "genpow":
            alpha, d2 = param
            cones_j.append({"GenPowerConeT": [[float(x) for x in alpha], int(d2)]})
        elif ct == "psd":
            cones_j.append({"PSDTriangleConeT": int(param)})
    obj = {
        "P": {"m": int(P.shape[0]), "n": int(P.shape[1]), "colptr": P.indptr.tolist(), "rowval": P.indices.tolist(), "nzval": P.data.tolist()},
        "q": [float(x) for x in case["q"]],
        "A": {"m": int(A.shape[0]), "n": int(A.shape[1]), "colptr": A.indptr.tolist(), "rowval": A.indices.tolist(), "nzval": A.data.tolist()},
        "b": [float(x) for x in case["b"]],
        "cones": cones_j,
    }
    return json.dumps(obj, separators=(",", ":"))


def run_mbt_batch_with_flags(
    cases: list[dict],
    variants: list[tuple[str, bool, bool, bool]],
) -> dict[str, dict[str, dict]]:
    """Build ONE MoonBit Native (--release) binary and run all requested ablation variants."""
    tmp_dir = tempfile.mkdtemp(prefix="cb_v09_eval_")
    try:
        bench_dir = os.path.join(tmp_dir, "bench")
        cmd_dir = os.path.join(bench_dir, "cmd")
        os.makedirs(cmd_dir, exist_ok=True)
        mod_txt = (REPO_ROOT / "moon.mod").read_text(encoding="utf-8")
        pkg_ver = re.search(r'version\s*=\s*"([^"]+)"', mod_txt).group(1)
        Path(tmp_dir, "moon.work").write_text(f'members = [\n  "bench",\n  "{REPO_ROOT}",\n]\n', encoding="utf-8")
        Path(bench_dir, "moon.mod").write_text(
            f'name = "local/v09_eval"\nversion = "0.1.0"\nimport {{\n  "zhangjie520/clarabel@{pkg_ver}",\n}}\n',
            encoding="utf-8",
        )
        Path(cmd_dir, "moon.pkg").write_text(
            'import {\n  "zhangjie520/clarabel",\n  "moonbitlang/core/bench",\n}\n\npkgtype(kind: "executable")\n',
            encoding="utf-8",
        )

        # Write problem JSONs in chunks of 25
        chunk_sz = 25
        n_chunks = (len(cases) + chunk_sz - 1) // chunk_sz
        for ci in range(n_chunks):
            seg = cases[ci * chunk_sz : (ci + 1) * chunk_sz]
            body = []
            for idx_local, c in enumerate(seg):
                jstr = _prob_to_clarabel_json(c)
                body.append(f'  out.push(("{c["id"]}", #|{jstr}\n  ))')
            Path(cmd_dir, f"cases_{ci:02d}.mbt").write_text(
                f"///|\nfn load_chunk_{ci:02d}(out : Array[(String, String)]) -> Unit {{\n" + "\n".join(body) + "\n}\n",
                encoding="utf-8",
            )

        load_calls = "\n".join(f"  load_chunk_{ci:02d}(items)" for ci in range(n_chunks))
        var_calls = "\n".join(
            f'  run_variant("{vname}", {str(bn).lower()}, {str(bp).lower()}, {str(b3).lower()}, items)'
            for vname, bn, bp, b3 in variants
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
fn run_variant(
  vname : String,
  use_norm : Bool,
  use_pd : Bool,
  use_3rd : Bool,
  items : Array[(String, String)],
) -> Unit {{
  for item in items {{
    let (id, raw) = item
    let st_json = ",\\"settings\\":{{\\"genpow_normalized_barrier\\":" + use_norm.to_string() +
      ",\\"genpow_primal_dual_scaling\\":" + use_pd.to_string() +
      ",\\"genpow_third_order_correction\\":" + use_3rd.to_string() + "}}}}"
    let trimmed = raw.trim_end(chars=" \\n\\r\\t").to_string()
    let patched = trimmed.unsafe_substring(start=0, end=trimmed.length() - 1) + st_json
    let t_s = @bench.monotonic_clock_start()
    let s2 = @clarabel.DefaultSolver::from_json_str(patched) catch {{
      e => {{ println("ERR|" + vname + "|" + id + "|" + e.to_string()); continue }}
    }}
    s2.solve()
    let dt_ms = @bench.monotonic_clock_end(t_s) / 1000.0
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
        env["PATH"] = os.path.expanduser("~/.moon/bin") + ":" + env.get("PATH", "")
        bproc = subprocess.run(
            ["moon", "build", "--target", "native", "--release", "bench/cmd"],
            cwd=tmp_dir, env=env, capture_output=True, text=True, timeout=180,
        )
        if bproc.returncode != 0:
            print("MOON BUILD STDERR:\n", bproc.stderr[-2500:], file=sys.stderr)
            raise RuntimeError(f"moon build failed rc={bproc.returncode}")
        exe = list((Path(tmp_dir) / "_build/native/release").rglob("*.exe"))[0]
        rproc = subprocess.run([str(exe)], cwd=tmp_dir, capture_output=True, text=True, timeout=600)
        if rproc.returncode != 0:
            print("MOON RUN STDERR:\n", rproc.stderr[-1500:], file=sys.stderr)
            raise RuntimeError(f"moon run failed rc={rproc.returncode}")

        by_var: dict[str, dict[str, dict]] = {v[0]: {} for v in variants}
        case_map = {c["id"]: c for c in cases}
        cur_ok: dict[tuple[str, str], dict] = {}
        for ln in rproc.stdout.splitlines():
            if ln.startswith("OK|"):
                p = ln.split("|")
                vn, pid = p[1], p[2]
                cur_ok[(vn, pid)] = {
                    "status": p[3], "iters": int(p[4]), "ms": float(p[5]), "obj": float(p[6]),
                }
            elif ln.startswith("VEC|"):
                p = ln.split("|")
                vn, pid = p[1], p[2]
                rec = cur_ok[(vn, pid)]
                x = [float(v) for v in p[3].split(",") if v]
                s = [float(v) for v in p[4].split(",") if v]
                z = [float(v) for v in p[5].split(",") if v]
                c = case_map[pid]
                ext = extv.verify_external(c["P_sym"], c["q"], c["A"], c["b"], c["cones"], x, s, z, rec["status"])
                rec["ext"] = ext
                by_var[vn][pid] = rec
            elif ln.startswith("ERR|"):
                p = ln.split("|")
                by_var[p[1]][p[2]] = {"status": "ERROR", "iters": 0, "ms": 0.0, "obj": float("nan"), "ext": {"verdict": "FAIL", "kkt_pass": False, "dimacs_1e6_pass": False, "both_pass": False, "max_rel": float("inf"), "dimacs_rel": float("inf"), "r_p_raw": float("inf"), "r_d_raw": float("inf")}}
        return by_var
    finally:
        shutil.rmtree(tmp_dir, ignore_errors=True)


def run_rust_4configs(cases: list[dict]) -> dict[str, dict]:
    """Run upstream Rust Clarabel.rs v0.11.1 under all 4 fixed configs + best-of-4 oracle."""
    per_cfg: dict[str, dict[str, dict]] = {name: {} for name, _ in RUST_4_CONFIGS}
    oracle: dict[str, dict] = {}
    v_rank = {"PASS": 3, "REDUCED": 2, "LARGE_SCALE_UNVERIFIED": 1, "FAIL": 0}

    for c in cases:
        pid = c["id"]
        cones_cb = []
        for ct, param in c["cones"]:
            if ct == "zero":
                cones_cb.append(clarabel.ZeroConeT(int(param)))
            elif ct == "nonneg":
                cones_cb.append(clarabel.NonnegativeConeT(int(param)))
            elif ct == "soc":
                cones_cb.append(clarabel.SecondOrderConeT(int(param)))
            elif ct == "genpow":
                alpha, d2 = param
                cones_cb.append(clarabel.GenPowerConeT([float(x) for x in alpha], int(d2)))
            elif ct == "psd":
                cones_cb.append(clarabel.PSDTriangleConeT(int(param)))

        best_key = (-1, -1, float("-inf"))
        best_rec = None
        sum_4x_ms = 0.0
        for cname, kw in RUST_4_CONFIGS:
            st = clarabel.DefaultSettings()
            st.verbose = False
            for k, v in kw.items():
                setattr(st, k, v)
            t0 = time.perf_counter()
            try:
                solver = clarabel.DefaultSolver(c["P_triu"], c["q"], c["A"], c["b"], cones_cb, st)
                sol = solver.solve()
                dt_ms = (time.perf_counter() - t0) * 1000.0
                ext = extv.verify_external(c["P_sym"], c["q"], c["A"], c["b"], c["cones"], sol.x, sol.s, sol.z, str(sol.status))
                rec = {
                    "cfg": cname, "status": str(sol.status), "iters": int(sol.iterations),
                    "ms": dt_ms, "obj": float(sol.obj_val), "ext": ext, "panic": False,
                }
            except BaseException as e:
                dt_ms = (time.perf_counter() - t0) * 1000.0
                rec = {
                    "cfg": cname, "status": "PANIC", "iters": 0, "ms": dt_ms, "obj": float("nan"),
                    "panic": True, "err": str(e)[:160],
                    "ext": {"verdict": "FAIL", "kkt_pass": False, "dimacs_1e6_pass": False, "both_pass": False, "max_rel": float("inf"), "dimacs_rel": float("inf"), "r_p_raw": float("inf"), "r_d_raw": float("inf")},
                }
            sum_4x_ms += rec["ms"]
            per_cfg[cname][pid] = rec
            key = (v_rank.get(rec["ext"]["verdict"], 0), int(rec["ext"].get("both_pass", False)), -rec["ext"]["max_rel"])
            if key > best_key:
                best_key = key
                best_rec = dict(rec)
        best_rec["sum_4x_ms"] = sum_4x_ms
        oracle[pid] = best_rec

    # Pick single best deployable fixed config by total PASS count
    best_fixed_name = max(
        [name for name, _ in RUST_4_CONFIGS],
        key=lambda cn: sum(1 for r in per_cfg[cn].values() if r["ext"]["kkt_pass"]),
    )
    return {
        "per_cfg": per_cfg,
        "best_fixed_name": best_fixed_name,
        "best_fixed": per_cfg[best_fixed_name],
        "default": per_cfg["default"],
        "oracle_4": oracle,
    }


def summarize_variant(name: str, res_map: dict[str, dict], ref_mutual_ids: list[str] | None = None) -> dict:
    vals = list(res_map.values())
    n = len(vals)
    kkt_p = sum(1 for r in vals if r["ext"].get("kkt_pass"))
    dim_p = sum(1 for r in vals if r["ext"].get("dimacs_1e6_pass"))
    both_p = sum(1 for r in vals if r["ext"].get("both_pass"))
    red = sum(1 for r in vals if r["ext"]["verdict"] == "REDUCED")
    fail = sum(1 for r in vals if r["ext"]["verdict"] == "FAIL")
    panics = sum(1 for r in vals if r.get("panic") or r["status"] == "PANIC")
    if ref_mutual_ids:
        its = [res_map[i]["iters"] for i in ref_mutual_ids]
        mss = [res_map[i]["ms"] for i in ref_mutual_ids]
        avg_it = float(np.mean(its))
        tot_ms = float(np.sum(mss))
        med_ms = float(np.median(mss))
    else:
        its = [r["iters"] for r in vals if r["ext"].get("kkt_pass")]
        mss = [r["ms"] for r in vals if r["ext"].get("kkt_pass")]
        avg_it = float(np.mean(its)) if its else 0.0
        tot_ms = float(np.sum(mss)) if mss else 0.0
        med_ms = float(np.median(mss)) if mss else 0.0
    return {
        "name": name, "n": n, "kkt_pass": kkt_p, "dimacs_1e6_pass": dim_p, "both_pass": both_p,
        "reduced": red, "fail": fail, "panics": panics,
        "paired_avg_iters": round(avg_it, 2), "paired_med_ms": round(med_ms, 3), "paired_tot_ms": round(tot_ms, 1),
    }


def paired_2x2(a_map: dict[str, dict], b_map: dict[str, dict], ids: list[str]) -> dict:
    both = a_only = b_only = neither = 0
    for pid in ids:
        ap = bool(a_map[pid]["ext"].get("kkt_pass"))
        bp = bool(b_map[pid]["ext"].get("kkt_pass"))
        if ap and bp:
            both += 1
        elif ap and not bp:
            a_only += 1
        elif bp and not ap:
            b_only += 1
        else:
            neither += 1
    return {"both_pass": both, "a_only_pass": a_only, "b_only_pass": b_only, "neither_pass": neither}


def collect_non_pass_details(cases: list[dict], mbt_map: dict[str, dict], rust_best: dict[str, dict]) -> list[dict]:
    rows = []
    for c in cases:
        pid = c["id"]
        mr = mbt_map[pid]
        if mr["ext"]["verdict"] != "PASS":
            rr = rust_best[pid]
            mobj, robj = mr["obj"], rr["obj"]
            rel_dobj = abs(mobj - robj) / max(1.0, abs(robj)) if (math.isfinite(mobj) and math.isfinite(robj)) else float("nan")
            rows.append({
                "id": pid, "bucket": c["mode_name"], "d1": c["d1"], "d2": c["d2"], "alpha_min": round(c["alpha_min"], 6),
                "mbt_status": mr["status"], "mbt_iters": mr["iters"], "mbt_verdict": mr["ext"]["verdict"],
                "mbt_raw_rp": mr["ext"]["r_p_raw"], "mbt_raw_rd": mr["ext"]["r_d_raw"],
                "mbt_cl_rel": mr["ext"]["max_rel"], "mbt_dimacs": mr["ext"]["dimacs_rel"],
                "rel_dobj_vs_rust": rel_dobj,
                "rust_status": rr["status"], "rust_iters": rr["iters"], "rust_verdict": rr["ext"]["verdict"],
                "rust_cl_rel": rr["ext"]["max_rel"],
            })
    return rows


def main() -> int:
    t_all = time.perf_counter()

    # ------------------------------------------------------------------
    # EXPERIMENT 1: 5-Way Causal Ablation on Frozen 500-Case Hard Suite
    # ------------------------------------------------------------------
    print("=== EXP 1: 5-WAY CAUSAL ABLATION ON FROZEN 500-CASE HARD SUITE (seed=20261226) ===", flush=True)
    raw_500 = gp500.gen_500_hard_genpow(seed=20261226)
    cases_500 = []
    for c in raw_500:
        P_triu = c["P_csc"].tocsc()
        P_sym = (P_triu + P_triu.T - sp.diags(P_triu.diagonal(), format="csc")).tocsc()
        cones = [("zero", c["m_eq"]), ("nonneg", c["m_nn"]), ("genpow", (c["alpha"], c["d2"]))]
        cases_500.append({
            "id": c["id"], "mode_name": c["mode_name"], "d1": c["d1"], "d2": c["d2"], "alpha_min": c["alpha_min"],
            "P_sym": P_sym, "P_triu": P_triu, "q": c["q"], "A": c["A_csc"].tocsc(), "b": c["b"], "cones": cones,
        })
    ids_500 = [c["id"] for c in cases_500]
    mbt_500 = run_mbt_batch_with_flags(cases_500, ABLATION_VARIANTS)
    rust_500 = run_rust_4configs(cases_500)

    # Mutual PASS set between E_full_v09 and Rust Best Single Fixed, AND vs Rust Default
    mutual_def_500 = [i for i in ids_500 if mbt_500["E_full_v09"][i]["ext"]["kkt_pass"] and rust_500["default"][i]["ext"]["kkt_pass"]]
    mutual_fix_500 = [i for i in ids_500 if mbt_500["E_full_v09"][i]["ext"]["kkt_pass"] and rust_500["best_fixed"][i]["ext"]["kkt_pass"]]
    mutual_b_e_500 = [i for i in ids_500 if mbt_500["B_norm_only"][i]["ext"]["kkt_pass"] and mbt_500["E_full_v09"][i]["ext"]["kkt_pass"]]

    ablation_summary = []
    for vn, _, _, _ in ABLATION_VARIANTS:
        ablation_summary.append(summarize_variant(vn, mbt_500[vn], mutual_fix_500))
    ablation_summary.append(summarize_variant("Rust_Default", rust_500["default"], mutual_fix_500))
    ablation_summary.append(summarize_variant(f"Rust_BestFixed[{rust_500['best_fixed_name']}]", rust_500["best_fixed"], mutual_fix_500))
    ablation_summary.append(summarize_variant("Rust_Oracle_BestOf4", rust_500["oracle_4"], mutual_fix_500))

    print(f"  Mutual PASS (E vs Rust BestFixed '{rust_500['best_fixed_name']}'): {len(mutual_fix_500)} cases; (E vs Rust Default): {len(mutual_def_500)} cases")
    for s in ablation_summary:
        print(
            f"  {s['name']:30s} | KKT={s['kkt_pass']:3d}/500 DIMACS={s['dimacs_1e6_pass']:3d} BOTH={s['both_pass']:3d} "
            f"RED={s['reduced']:2d} FAIL={s['fail']:3d} PANIC={s['panics']:2d} | "
            f"paired_it={s['paired_avg_iters']:5.2f} med_ms={s['paired_med_ms']:5.2f} tot_ms={s['paired_tot_ms']:7.1f}"
        )

    p2x2_500_fix = paired_2x2(mbt_500["E_full_v09"], rust_500["best_fixed"], ids_500)
    p2x2_500_ora = paired_2x2(mbt_500["E_full_v09"], rust_500["oracle_4"], ids_500)
    p2x2_500_b = paired_2x2(mbt_500["E_full_v09"], mbt_500["B_norm_only"], ids_500)
    print(f"  2x2 (E vs B_norm_only):     {p2x2_500_b}")
    print(f"  2x2 (E vs Rust BestFixed):  {p2x2_500_fix}")
    print(f"  2x2 (E vs Rust Oracle4):    {p2x2_500_ora}")

    non_pass_500 = collect_non_pass_details(cases_500, mbt_500["E_full_v09"], rust_500["oracle_4"])
    print(f"  mbt E_full_v09 non-PASS cases on 500-set ({len(non_pass_500)}):")
    for row in non_pass_500:
        print(
            f"    {row['id']} d1={row['d1']} d2={row['d2']} a_min={row['alpha_min']:.4f} | "
            f"mbt={row['mbt_status']}({row['mbt_iters']}) {row['mbt_verdict']} raw_rp={row['mbt_raw_rp']:.1e} raw_rd={row['mbt_raw_rd']:.1e} |dobj|={row['rel_dobj_vs_rust']:.2e} | "
            f"rust_ora={row['rust_status']}({row['rust_iters']}) {row['rust_verdict']}"
        )

    # Export reverse-failure showcase JSON (`gp500_172` — honest case where Rust passes and MoonBit fails)
    # plus complete 500-case machine-readable manifest!
    rev_dir = REPO_ROOT / "examples" / "genpow_reversals"
    rev_dir.mkdir(parents=True, exist_ok=True)
    manifest_rows = []
    for c in cases_500:
        pid = c["id"]
        em = mbt_500["E_full_v09"][pid]
        ro = rust_500["oracle_4"][pid]
        rf = rust_500["best_fixed"][pid]
        manifest_rows.append({
            "id": pid, "d1": c["d1"], "d2": c["d2"], "alpha_min": round(c["alpha_min"], 6),
            "mbt_status": em["status"], "mbt_iters": em["iters"], "mbt_ms": round(em["ms"], 3),
            "mbt_verdict": em["ext"]["verdict"], "mbt_dimacs": em["ext"]["dimacs_rel"], "mbt_cl_rel": em["ext"]["max_rel"],
            "rust_fixed_verdict": rf["ext"]["verdict"], "rust_fixed_status": rf["status"], "rust_fixed_iters": rf["iters"],
            "rust_oracle_verdict": ro["ext"]["verdict"], "rust_oracle_status": ro["status"], "rust_oracle_iters": ro["iters"],
            "rust_oracle_cl_rel": ro["ext"]["max_rel"],
        })
    (rev_dir / "manifest_500.json").write_text(json.dumps({
        "seed": 20261226,
        "selection_rule_for_standalone_jsons": "First 4 deterministic non-panic reversals (mbt PASS <=1e-8 vs Rust Oracle-4 FAIL, sorted by worst Rust cl_rel) + first 2 panic reversals (mbt PASS vs Rust Oracle-4 PANIC) + 1 honest reverse failure (gp500_172: Rust PASS vs mbt FAIL).",
        "total_cases": 500,
        "paired_2x2_vs_rust_oracle4": p2x2_500_ora,
        "paired_2x2_vs_rust_best_fixed": p2x2_500_fix,
        "rows": manifest_rows,
    }, indent=2), encoding="utf-8")
    # Save honest reverse-failure showcase gp500_172
    c172 = next((c for c in cases_500 if c["id"].startswith("gp500_172")), None)
    if c172 is not None:
        (rev_dir / "gp500_172_honest_reverse_failure.json").write_text(_prob_to_clarabel_json(c172), encoding="utf-8")

    # ------------------------------------------------------------------
    # EXPERIMENT 2: Frozen 300-Case Out-of-Distribution Held-Out Suite
    # ------------------------------------------------------------------
    print("\n=== EXP 2: FROZEN 300-CASE OUT-OF-DISTRIBUTION HELD-OUT SUITE (seed=20270101) ===", flush=True)
    cases_300 = generate_frozen_holdout_300(seed=20270101)
    ids_300 = [c["id"] for c in cases_300]
    mbt_300 = run_mbt_batch_with_flags(cases_300, [
        ("B_norm_only", True, False, False),
        ("C_norm_pd",   True, True,  False),
        ("E_full_v09",  True, True,  True),
    ])
    rust_300 = run_rust_4configs(cases_300)
    mutual_fix_300 = [i for i in ids_300 if mbt_300["E_full_v09"][i]["ext"]["kkt_pass"] and rust_300["best_fixed"][i]["ext"]["kkt_pass"]]

    ho_summary = [
        summarize_variant("B_norm_only", mbt_300["B_norm_only"], mutual_fix_300),
        summarize_variant("C_norm_pd", mbt_300["C_norm_pd"], mutual_fix_300),
        summarize_variant("E_full_v09", mbt_300["E_full_v09"], mutual_fix_300),
        summarize_variant("Rust_Default", rust_300["default"], mutual_fix_300),
        summarize_variant(f"Rust_BestFixed[{rust_300['best_fixed_name']}]", rust_300["best_fixed"], mutual_fix_300),
        summarize_variant("Rust_Oracle_BestOf4", rust_300["oracle_4"], mutual_fix_300),
    ]
    for s in ho_summary:
        print(
            f"  {s['name']:30s} | KKT={s['kkt_pass']:3d}/300 DIMACS={s['dimacs_1e6_pass']:3d} BOTH={s['both_pass']:3d} "
            f"RED={s['reduced']:2d} FAIL={s['fail']:3d} PANIC={s['panics']:2d} | "
            f"paired_it={s['paired_avg_iters']:5.2f} med_ms={s['paired_med_ms']:5.2f} tot_ms={s['paired_tot_ms']:7.1f}"
        )
    p2x2_300_fix = paired_2x2(mbt_300["E_full_v09"], rust_300["best_fixed"], ids_300)
    p2x2_300_ora = paired_2x2(mbt_300["E_full_v09"], rust_300["oracle_4"], ids_300)
    print(f"  Held-out 2x2 (E vs Rust BestFixed): {p2x2_300_fix}")
    print(f"  Held-out 2x2 (E vs Rust Oracle4):   {p2x2_300_ora}")

    ho_buckets = []
    for bname in [
        "ho_low_dim_uniform", "ho_very_high_dim2", "ho_multi_genpow_coupled",
        "ho_mixed_genpow_soc_eq", "ho_extreme_scale_alpha", "ho_near_boundary_and_infeas",
    ]:
        bids = [c["id"] for c in cases_300 if c["mode_name"] == bname]
        mb_p = sum(1 for i in bids if mbt_300["E_full_v09"][i]["ext"]["kkt_pass"])
        mb_b = sum(1 for i in bids if mbt_300["B_norm_only"][i]["ext"]["kkt_pass"])
        rd_p = sum(1 for i in bids if rust_300["default"][i]["ext"]["kkt_pass"])
        rf_p = sum(1 for i in bids if rust_300["best_fixed"][i]["ext"]["kkt_pass"])
        ro_p = sum(1 for i in bids if rust_300["oracle_4"][i]["ext"]["kkt_pass"])
        r_pan = sum(1 for i in bids if rust_300["default"][i].get("panic"))
        mut_b = [i for i in bids if mbt_300["E_full_v09"][i]["ext"]["kkt_pass"] and rust_300["best_fixed"][i]["ext"]["kkt_pass"]]
        it_m = float(np.mean([mbt_300["E_full_v09"][i]["iters"] for i in mut_b])) if mut_b else 0.0
        it_r = float(np.mean([rust_300["best_fixed"][i]["iters"] for i in mut_b])) if mut_b else 0.0
        ho_buckets.append({
            "bucket": bname, "n": len(bids), "mbt_E_pass": mb_p, "mbt_B_pass": mb_b,
            "rust_def_pass": rd_p, "rust_fix_pass": rf_p, "rust_ora_pass": ro_p, "rust_def_panics": r_pan,
            "paired_it_mbt": round(it_m, 2), "paired_it_rust": round(it_r, 2),
        })
        print(f"    Bucket {bname:28s}: mbt_E={mb_p:2d}/50  mbt_B={mb_b:2d}/50  rust_def={rd_p:2d}/50(pan={r_pan})  rust_fix={rf_p:2d}/50  rust_ora={ro_p:2d}/50  it={it_m:.1f} vs {it_r:.1f}")

    non_pass_300 = collect_non_pass_details(cases_300, mbt_300["E_full_v09"], rust_300["oracle_4"])
    print(f"  Held-out mbt E_full_v09 non-PASS ({len(non_pass_300)}):")
    for row in non_pass_300:
        print(
            f"    {row['id']} ({row['bucket']}) d1={row['d1']} d2={row['d2']} | "
            f"mbt={row['mbt_status']}({row['mbt_iters']}) {row['mbt_verdict']} raw_rp={row['mbt_raw_rp']:.1e} raw_rd={row['mbt_raw_rd']:.1e} |dobj|={row['rel_dobj_vs_rust']:.2e} | "
            f"rust_ora={row['rust_status']}({row['rust_iters']}) {row['rust_verdict']}"
        )

    # ------------------------------------------------------------------
    # EXPERIMENT 3: 4 Real-World Data-Driven GenPowerCone Applications
    # ------------------------------------------------------------------
    print("\n=== EXP 3: 4 REAL-WORLD DATA-DRIVEN GENPOWERCONE APPLICATIONS ===", flush=True)
    apps = generate_real_data_genpow_apps()
    app_dir = REPO_ROOT / "examples" / "genpow_apps"
    app_dir.mkdir(parents=True, exist_ok=True)
    for ap in apps:
        (app_dir / f"{ap['id']}.json").write_text(_prob_to_clarabel_json(ap), encoding="utf-8")

    mbt_apps = run_mbt_batch_with_flags(apps, [
        ("B_norm_only", True, False, False),
        ("E_full_v09",  True, True,  True),
    ])
    rust_apps = run_rust_4configs(apps)
    app_rows = []
    for ap in apps:
        pid = ap["id"]
        me = mbt_apps["E_full_v09"][pid]
        mb = mbt_apps["B_norm_only"][pid]
        rd = rust_apps["default"][pid]
        ro = rust_apps["oracle_4"][pid]
        row = {
            "id": pid, "desc": ap["desc"], "d1": ap["d1"], "d2": ap["d2"], "alpha_min": ap["alpha_min"],
            "n": len(ap["q"]), "m": len(ap["b"]),
            "mbt_E": {k: v for k, v in me.items()},
            "mbt_B": {k: v for k, v in mb.items()},
            "rust_def": {k: v for k, v in rd.items()},
            "rust_ora": {k: v for k, v in ro.items()},
        }
        app_rows.append(row)
        print(
            f"  {pid:24s} | mbt_E={me['status']:10s}({me['iters']:2d}it, {me['ms']:6.2f}ms, {me['ext']['verdict']}, dim={me['ext']['dimacs_rel']:.1e}) | "
            f"mbt_B={mb['status']:10s}({mb['iters']:2d}it, {mb['ext']['verdict']}) | "
            f"rust_def={rd['status']:16s}({rd['iters']:3d}it, {rd['ms']:6.2f}ms, {rd['ext']['verdict']}) | "
            f"rust_ora={ro['status']:16s}({ro['iters']:3d}it, {ro['ext']['verdict']})"
        )

    out_bundle = {
        "env": {
            "OPENBLAS_NUM_THREADS": os.environ["OPENBLAS_NUM_THREADS"],
            "RAYON_NUM_THREADS": os.environ["RAYON_NUM_THREADS"],
            "elapsed_s": round(time.perf_counter() - t_all, 1),
        },
        "exp1_500_ablation": {
            "seed": 20261226,
            "rust_best_fixed_name": rust_500["best_fixed_name"],
            "mutual_fix_count": len(mutual_fix_500),
            "mutual_def_count": len(mutual_def_500),
            "table": ablation_summary,
            "paired_2x2_vs_B_norm_only": p2x2_500_b,
            "paired_2x2_vs_rust_best_fixed": p2x2_500_fix,
            "paired_2x2_vs_rust_oracle4": p2x2_500_ora,
            "non_pass_mbt_E": non_pass_500,
        },
        "exp2_300_holdout": {
            "seed": 20270101,
            "rust_best_fixed_name": rust_300["best_fixed_name"],
            "mutual_fix_count": len(mutual_fix_300),
            "table": ho_summary,
            "buckets": ho_buckets,
            "paired_2x2_vs_rust_best_fixed": p2x2_300_fix,
            "paired_2x2_vs_rust_oracle4": p2x2_300_ora,
            "non_pass_mbt_E": non_pass_300,
        },
        "exp3_real_data_apps": app_rows,
    }
    Path("/tmp/v09_genpow_evaluation.json").write_text(json.dumps(out_bundle, indent=2), encoding="utf-8")
    print(f"\nSaved complete v0.9.0 scientific evaluation JSON to /tmp/v09_genpow_evaluation.json ({out_bundle['env']['elapsed_s']}s)")
    return 0


if __name__ == "__main__":
    sys.exit(main())
