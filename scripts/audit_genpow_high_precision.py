#!/usr/bin/env python3
"""
Independent High-Precision Dense Mathematical Audit of the Arbitrary-Dimensional
GenPowerCone Barrier, Rank-2 Hessian, Dahl-Andersen Rank-(3,3) Primal-Dual Scaling,
and O(d) Rank-2 Woodbury 3rd-Order Contraction.

Reference derivatives (barrier, gradient, dense Hessian, and 3rd-order directional
contraction) are computed directly from the raw mathematical barrier definition
    f*(z1, z2) = -ln(prod_i (z1_i / alpha_i)^(2 alpha_i) - ||z2||_2^2)
                 - sum_i (1 - alpha_i) ln(z1_i)
using 50-digit arbitrary-precision `decimal.Decimal` arithmetic (zero reuse of
low-rank MoonBit formulas) and verified against dense NumPy linear algebra across
100 diverse test points (interior, skewed alpha, extreme scales, near-boundary).
"""
from __future__ import annotations

import decimal
import json
import math
from decimal import Decimal, getcontext
from pathlib import Path
import numpy as np

getcontext().prec = 55
REPO_ROOT = Path(__file__).resolve().parent.parent


def dec_barrier_raw(alpha: list[float], d2: int, z_dec: list[Decimal]) -> Decimal:
    """Raw 50-digit barrier f*(z) evaluated directly from definition."""
    d1 = len(alpha)
    half_log_phi = Decimal(0)
    log_z_sum = Decimal(0)
    for i in range(d1):
        ai = Decimal(repr(alpha[i]))
        zi = z_dec[i]
        ratio = zi / ai
        half_log_phi += ai * ratio.ln()
        log_z_sum += (Decimal(1) - ai) * zi.ln()
    phi = (Decimal(2) * half_log_phi).exp()
    norm2w = sum((z_dec[d1 + j] * z_dec[d1 + j] for j in range(d2)), Decimal(0))
    zeta = phi - norm2w
    if zeta <= 0:
        raise ValueError("outside dual cone")
    return -zeta.ln() - log_z_sum


def dec_grad_exact(alpha: list[float], d2: int, z: np.ndarray) -> np.ndarray:
    """50-digit central finite-difference gradient of raw f*(z)."""
    d = len(z)
    z_dec = [Decimal(repr(float(v))) for v in z]
    g = np.zeros(d, dtype=np.float64)
    for k in range(d):
        hk = max(Decimal("1e-18"), abs(z_dec[k]) * Decimal("1e-14"))
        zp = list(z_dec); zp[k] += hk
        zm = list(z_dec); zm[k] -= hk
        fp = dec_barrier_raw(alpha, d2, zp)
        fm = dec_barrier_raw(alpha, d2, zm)
        g[k] = float((fp - fm) / (Decimal(2) * hk))
    return g


def dec_hess_exact(alpha: list[float], d2: int, z: np.ndarray) -> np.ndarray:
    """50-digit dense Hessian H*(z) computed from raw f*(z) finite differences."""
    d = len(z)
    z_dec = [Decimal(repr(float(v))) for v in z]
    f0 = dec_barrier_raw(alpha, d2, z_dec)
    H = np.zeros((d, d), dtype=np.float64)
    h = [max(Decimal("1e-16"), abs(z_dec[k]) * Decimal("1e-11")) for k in range(d)]
    for i in range(d):
        zp = list(z_dec); zp[i] += h[i]
        zm = list(z_dec); zm[i] -= h[i]
        H[i, i] = float((dec_barrier_raw(alpha, d2, zp) - Decimal(2) * f0 + dec_barrier_raw(alpha, d2, zm)) / (h[i] * h[i]))
        for j in range(i + 1, d):
            zpp = list(z_dec); zpp[i] += h[i]; zpp[j] += h[j]
            zpm = list(z_dec); zpm[i] += h[i]; zpm[j] -= h[j]
            zmp = list(z_dec); zmp[i] -= h[i]; zmp[j] += h[j]
            zmm = list(z_dec); zmm[i] -= h[i]; zmm[j] -= h[j]
            val = (
                dec_barrier_raw(alpha, d2, zpp)
                - dec_barrier_raw(alpha, d2, zpm)
                - dec_barrier_raw(alpha, d2, zmp)
                + dec_barrier_raw(alpha, d2, zmm)
            ) / (Decimal(4) * h[i] * h[j])
            H[i, j] = float(val)
            H[j, i] = float(val)
    return H


def dec_d3_contraction_exact(
    alpha: list[float], d2: int, z: np.ndarray, u: np.ndarray, v: np.ndarray
) -> np.ndarray:
    """50-digit independent directional derivative D^3 f*(z)[u, v] = d/dt (H*(z + t v) u)|_{t=0}
    computed via 4th-order central differences of raw 50-digit gradients along u and v."""
    d = len(z)
    z_dec = [Decimal(repr(float(x))) for x in z]
    u_dec = [Decimal(repr(float(x))) for x in u]
    v_dec = [Decimal(repr(float(x))) for x in v]
    scale = max(Decimal("1e-12"), max(abs(x) for x in z_dec))
    unorm = max(Decimal("1e-12"), sum((x * x for x in u_dec), Decimal(0)).sqrt())
    vnorm = max(Decimal("1e-12"), sum((x * x for x in v_dec), Decimal(0)).sqrt())
    hu = Decimal("1e-10") * scale / unorm
    hv = Decimal("1e-10") * scale / vnorm

    def grad_dec_at(pt: list[Decimal]) -> list[Decimal]:
        out = []
        for k in range(d):
            hk = max(Decimal("1e-18"), abs(pt[k]) * Decimal("1e-13"))
            pp = list(pt); pp[k] += hk
            pm = list(pt); pm[k] -= hk
            out.append((dec_barrier_raw(alpha, d2, pp) - dec_barrier_raw(alpha, d2, pm)) / (Decimal(2) * hk))
        return out

    g_pp = grad_dec_at([z_dec[k] + hu * u_dec[k] + hv * v_dec[k] for k in range(d)])
    g_pm = grad_dec_at([z_dec[k] + hu * u_dec[k] - hv * v_dec[k] for k in range(d)])
    g_mp = grad_dec_at([z_dec[k] - hu * u_dec[k] + hv * v_dec[k] for k in range(d)])
    g_mm = grad_dec_at([z_dec[k] - hu * u_dec[k] - hv * v_dec[k] for k in range(d)])
    denom = Decimal(4) * hu * hv
    return np.array([float((g_pp[k] - g_pm[k] - g_mp[k] + g_mm[k]) / denom) for k in range(d)], dtype=np.float64)


# ---------------------------------------------------------------------------
# Closed-Form Low-Rank Normalized Algorithms (Matching GENPOW_ALGORITHM.md & cones.mbt)
# ---------------------------------------------------------------------------

def eval_normalized_dual(alpha: np.ndarray, d2: int, z: np.ndarray) -> dict:
    d1 = len(alpha)
    z1 = z[:d1]
    z2 = z[d1:]
    half_log_phi = float(np.sum(alpha * np.log(z1 / alpha)))
    M = math.exp(half_log_phi)
    inv_M = 1.0 / M
    z_hat = z * inv_M
    w_hat = z_hat[d1:]
    norm2w_hat = float(np.dot(w_hat, w_hat))
    zeta_hat = 1.0 - norm2w_hat
    barrier = -2.0 * half_log_phi - math.log(zeta_hat) - float(np.sum((1.0 - alpha) * np.log(z1)))

    tau_hat = (2.0 * alpha) / z_hat[:d1]
    inv_zh = 1.0 / zeta_hat
    grad_hat = np.empty(d1 + d2)
    grad_hat[:d1] = -tau_hat * inv_zh - (1.0 - alpha) / z_hat[:d1]
    grad_hat[d1:] = (2.0 * inv_zh) * w_hat
    grad = grad_hat * inv_M  # Homogeneity: grad f*(M z_hat) = M^{-1} grad f*(z_hat)

    d1_hat = (tau_hat * inv_zh + (1.0 - alpha) / z_hat[:d1]) / z_hat[:d1]
    d2_hat = 2.0 * inv_zh
    D_hat = np.concatenate([d1_hat, np.full(d2, d2_hat)])
    U = np.zeros((d1 + d2, 2))
    U[:d1, 0] = tau_hat
    U[d1:, 1] = w_hat
    M_mat = (inv_zh * inv_zh) * np.array([[norm2w_hat, -2.0], [-2.0, 4.0]])
    H_hat = np.diag(D_hat) + U @ M_mat @ U.T
    H = H_hat * (inv_M * inv_M)  # Homogeneity: H*(M z_hat) = M^{-2} H*(z_hat)
    return {
        "M": M, "z_hat": z_hat, "tau_hat": tau_hat, "zeta_hat": zeta_hat,
        "norm2w_hat": norm2w_hat, "barrier": barrier, "grad": grad,
        "D_hat": D_hat, "D": D_hat * (inv_M * inv_M), "H_hat": H_hat, "H": H,
    }


def eval_primal_grad(alpha: np.ndarray, d2: int, s: np.ndarray) -> np.ndarray:
    d1 = len(alpha)
    s1, s2 = s[:d1], s[d1:]
    M_s = math.exp(float(np.sum(alpha * np.log(s1))))
    r_hat = s2 / M_s
    nr = float(np.linalg.norm(r_hat))
    g = np.zeros(d1 + d2)
    if nr > 1e-15:
        psi = float(np.sum((1.0 + alpha) / alpha))
        inv_nr = 1.0 / nr
        disc = max(0.0, inv_nr * inv_nr + psi * psi - 1.0)
        x = max(1e-15, -inv_nr + (psi * nr + math.sqrt(disc)) / (1.0 - nr * nr))
        two_a = 2.0 * alpha
        op = (1.0 + alpha) / alpha
        for _ in range(100):
            x2 = x * x + 2.0 * inv_nr * x
            f0 = -math.log(x2) + float(np.sum(two_a * np.log(x * nr + op)))
            f1 = -(2.0 * x + 2.0 * inv_nr) / x2 + float(np.sum(two_a * nr / (x * nr + op)))
            if abs(f1) < 1e-15:
                break
            dx = -f0 / f1
            if abs(dx) < 1e-15 or abs(dx) < 1e-13 * abs(x):
                break
            x = x + dx if x + dx > 0.0 else 0.5 * x
        g[d1:] = (x / (nr * M_s * M_s)) * s2
        g[:d1] = -(1.0 + alpha + alpha * x * nr) / s1
    else:
        g[:d1] = -(1.0 + alpha) / s1
    return g


def eval_pd_scaling_and_3rd(alpha: np.ndarray, d2: int, s: np.ndarray, z: np.ndarray, ds: np.ndarray, v: np.ndarray) -> dict:
    d1 = len(alpha)
    d = d1 + d2
    dual = eval_normalized_dual(alpha, d2, z)
    zt = eval_primal_grad(alpha, d2, s)
    st = dual["grad"]
    nu = float(d1 + 1)
    dot_sz = float(np.dot(s, z))
    mu = dot_sz / nu
    mut = float(np.dot(st, zt)) / nu
    ds_pd = s + mu * st
    dz_pd = z + mu * zt
    dot_dsz = float(np.dot(ds_pd, dz_pd))
    hzt = dual["H"] @ zt
    de1 = mu * mut - 1.0
    de2 = float(np.dot(zt, hzt)) - nu * mut * mut

    if abs(de1) <= math.sqrt(1e-15) or de2 <= 1e-15 or dot_dsz <= 0.0:
        H_pd = mu * dual["H"]
        used_pd = False
        min_eig_d_minus_bneg = float(np.min(np.linalg.eigvalsh(H_pd)))
    else:
        used_pd = True
        v_sub = mut * st - hzt
        H_pd = (
            mu * dual["H"]
            + np.outer(s, s) / dot_sz
            + np.outer(ds_pd, ds_pd) / dot_dsz
            - (mu / nu) * np.outer(st, st)
            - (mu / de2) * np.outer(v_sub, v_sub)
        )
        # Verify exact Rank-(3,3) MGS + 6x6 symmetric eigendecomposition representation
        inv_M = 1.0 / dual["M"]
        W = np.zeros((d, 6))
        W[:d1, 0] = dual["tau_hat"] * inv_M
        W[d1:, 1] = dual["z_hat"][d1:] * inv_M
        W[:, 2] = s / math.sqrt(dot_sz)
        W[:, 3] = ds_pd / math.sqrt(dot_dsz)
        W[:, 4] = math.sqrt(mu / nu) * st
        W[:, 5] = math.sqrt(mu / de2) * v_sub
        sd = np.sqrt(mu * dual["D"])
        W_scaled = W / sd[:, None]
        Q, R = np.linalg.qr(W_scaled, mode="reduced")
        C6 = np.zeros((6, 6))
        inv_z2 = 1.0 / (dual["zeta_hat"] ** 2)
        C6[0, 0] = mu * dual["norm2w_hat"] * inv_z2
        C6[0, 1] = C6[1, 0] = -2.0 * mu * inv_z2
        C6[1, 1] = 4.0 * mu * inv_z2
        C6[2, 2] = 1.0; C6[3, 3] = 1.0; C6[4, 4] = -1.0; C6[5, 5] = -1.0
        S_small = R @ C6 @ R.T
        S_small = 0.5 * (S_small + S_small.T)
        evals, evecs = np.linalg.eigh(S_small)
        B_pos, B_neg = [], []
        for lam, vec in zip(evals, evecs.T):
            if lam > 1e-14:
                B_pos.append(sd * (Q @ vec) * math.sqrt(lam))
            elif lam < -1e-14:
                B_neg.append(sd * (Q @ vec) * math.sqrt(-lam))
        B_neg_mat = np.column_stack(B_neg) if B_neg else np.zeros((d, 0))
        min_eig_d_minus_bneg = float(np.min(np.linalg.eigvalsh(np.diag(mu * dual["D"]) - B_neg_mat @ B_neg_mat.T)))

    # O(d) Rank-2 Woodbury solve: H*(z_hat) u = ds  (so H*(z)^{-1} ds = M^2 u)
    D_hat = dual["D_hat"]
    inv_D = 1.0 / D_hat
    tau = dual["tau_hat"]
    w = dual["z_hat"][d1:]
    zh = dual["zeta_hat"]
    y = ds * inv_D
    g1 = float(np.sum(tau * tau * inv_D[:d1]))
    b1 = float(np.sum(tau * y[:d1]))
    g2 = float(dual["norm2w_hat"] * inv_D[d1])
    b2 = float(np.dot(w, y[d1:]))
    inv_z2 = 1.0 / (zh * zh)
    m00, m01, m11 = dual["norm2w_hat"] * inv_z2, -2.0 * inv_z2, 4.0 * inv_z2
    A2 = np.array([[1.0 + m00 * g1, m01 * g2], [m01 * g1, 1.0 + m11 * g2]])
    c0, c1 = np.linalg.solve(A2, np.array([m00 * b1 + m01 * b2, m01 * b1 + m11 * b2]))
    u_hat = y.copy()
    u_hat[:d1] -= c0 * (tau * inv_D[:d1])
    u_hat[d1:] -= c1 * (w * inv_D[d1:])
    u_woodbury = u_hat * (dual["M"] ** 2)  # H*(z)^{-1} ds

    # Exact O(d) 3rd-order contraction D^3 f*(z)[u_woodbury, v] = (1 / M^3) D^3 f*(z_hat)[u_woodbury, v]
    # Wait: in cones.mbt, u_hat = H*(z_hat)^{-1} ds = u_woodbury / M^2, so (1/M) D^3 f*(z_hat)[u_hat, v] = D^3 f*(z)[H*(z)^{-1} ds, v]!
    z1h = dual["z_hat"][:d1]
    t_u = float(np.dot(tau, u_hat[:d1]))
    t_v = float(np.dot(tau, v[:d1]))
    s_uv = float(np.sum(tau * u_hat[:d1] * v[:d1] / z1h))
    dot_wu = float(np.dot(w, u_hat[d1:]))
    dot_wv = float(np.dot(w, v[d1:]))
    dot_uv_w = float(np.dot(u_hat[d1:], v[d1:]))
    dpu = t_u - 2.0 * dot_wu
    dpv = t_v - 2.0 * dot_wv
    uhv = t_u * t_v - s_uv - 2.0 * dot_uv_w
    coef = (uhv * zh - 2.0 * dpu * dpv) / (zh ** 3)
    d3_vec = np.zeros(d)
    for i in range(d1):
        uiz = u_hat[i] / z1h[i]
        viz = v[i] / z1h[i]
        hpu = tau[i] * (t_u - uiz)
        hpv = tau[i] * (t_v - viz)
        d3p = tau[i] * ((t_u * t_v - s_uv) - uiz * t_v - viz * t_u + 2.0 * uiz * viz)
        d3_vec[i] = (
            coef * tau[i]
            + (hpv * dpu + hpu * dpv) * inv_z2
            - d3p / zh
            - 2.0 * (1.0 - alpha[i]) * uiz * viz / z1h[i]
        ) / dual["M"]
    for j in range(d2):
        idx = d1 + j
        d3_vec[idx] = (
            -2.0 * coef * w[j]
            - 2.0 * (u_hat[idx] * dpv + v[idx] * dpu) * inv_z2
        ) / dual["M"]

    return {
        "dual": dual, "zt": zt, "H_pd": H_pd, "used_pd": used_pd,
        "min_eig_H_pd": float(np.min(np.linalg.eigvalsh(H_pd))),
        "min_eig_d_minus_bneg": min_eig_d_minus_bneg,
        "u_woodbury": u_woodbury, "d3_vec": d3_vec,
    }


def make_interior_point(rng: np.random.Generator, alpha: np.ndarray, d2: int, scale: float, margin_ratio: float) -> np.ndarray:
    d1 = len(alpha)
    raw_u = np.exp(rng.uniform(-0.8, 0.8, size=d1)) * scale
    # For dual cone: prod (z1_i / alpha_i)^alpha_i > ||z2||
    z1 = raw_u * alpha
    psi = math.exp(float(np.sum(alpha * np.log(z1 / alpha))))
    w_dir = rng.normal(size=d2)
    w_dir /= max(1e-12, float(np.linalg.norm(w_dir)))
    r = math.sqrt(max(1e-9, 1.0 - margin_ratio)) * psi
    return np.concatenate([z1, r * w_dir])


def make_primal_point(rng: np.random.Generator, alpha: np.ndarray, d2: int, scale: float, margin_ratio: float) -> np.ndarray:
    d1 = len(alpha)
    s1 = np.exp(rng.uniform(-0.8, 0.8, size=d1)) * scale
    psi = math.exp(float(np.sum(alpha * np.log(s1))))
    w_dir = rng.normal(size=d2)
    w_dir /= max(1e-12, float(np.linalg.norm(w_dir)))
    r = math.sqrt(max(1e-9, 1.0 - margin_ratio)) * psi
    return np.concatenate([s1, r * w_dir])


def main() -> int:
    rng = np.random.default_rng(20261226)
    regimes = [
        ("interior_well_cond", 30),
        ("skewed_alpha", 25),
        ("extreme_scale", 25),
        ("near_boundary", 20),
    ]
    all_records = []
    summary = {}

    for rname, count in regimes:
        errs = {k: [] for k in ("barrier", "grad", "hess", "legendre", "secant_sz", "secant_gg", "woodbury", "d3_contraction")}
        pd_pos_ok = 0
        qd_pos_ok = 0
        pd_active = 0
        for idx in range(count):
            d1 = int(rng.integers(2, 7))
            d2 = int(rng.integers(1, 7))
            if rname == "skewed_alpha":
                a_min = float(10.0 ** rng.uniform(-4.0, -2.3))
                rest = rng.dirichlet(np.ones(d1 - 1)) * (1.0 - a_min)
                alpha = np.concatenate([[a_min], rest])
                scale = float(10.0 ** rng.uniform(-1.0, 1.0))
                margin = float(rng.uniform(0.15, 0.75))
            elif rname == "extreme_scale":
                alpha = rng.dirichlet(np.ones(d1))
                scale = float(10.0 ** rng.choice([-8.0, -5.0, 5.0, 8.0]))
                margin = float(rng.uniform(0.15, 0.75))
            elif rname == "near_boundary":
                alpha = rng.dirichlet(np.ones(d1))
                scale = 1.0
                margin = float(10.0 ** rng.uniform(-5.0, -2.0))
            else:
                alpha = rng.dirichlet(np.ones(d1))
                scale = float(10.0 ** rng.uniform(-1.0, 1.0))
                margin = float(rng.uniform(0.2, 0.8))

            z = make_interior_point(rng, alpha, d2, scale, margin)
            s = make_primal_point(rng, alpha, d2, scale, margin if rname != "near_boundary" else max(margin, 1e-4))
            ds = rng.normal(size=d1 + d2) * scale
            v = rng.normal(size=d1 + d2) * scale

            res = eval_pd_scaling_and_3rd(alpha, d2, s, z, ds, v)
            dual = res["dual"]

            # 50-digit raw mathematical definition references
            z_dec = [Decimal(repr(float(x))) for x in z]
            b_ref = float(dec_barrier_raw(alpha.tolist(), d2, z_dec))
            g_ref = dec_grad_exact(alpha.tolist(), d2, z)
            H_ref = dec_hess_exact(alpha.tolist(), d2, z)
            u_dense = np.linalg.solve(H_ref, ds)
            d3_ref = dec_d3_contraction_exact(alpha.tolist(), d2, z, u_dense, v)

            e_bar = abs(dual["barrier"] - b_ref) / max(1.0, abs(b_ref))
            e_grad = float(np.linalg.norm(dual["grad"] - g_ref) / max(1e-30, np.linalg.norm(g_ref)))
            e_hess = float(np.linalg.norm(dual["H"] - H_ref, ord="fro") / max(1e-30, np.linalg.norm(H_ref, ord="fro")))

            # Legendre conjugacy: g*(-g(s)) == -s
            g_star_of_neg_gs = eval_normalized_dual(alpha, d2, -res["zt"])["grad"]
            e_leg = float(np.linalg.norm(g_star_of_neg_gs + s) / max(1e-30, np.linalg.norm(s)))

            # Secant identities & PD checks
            e_sec_sz = float(np.linalg.norm(res["H_pd"] @ z - s) / max(1e-30, np.linalg.norm(s)))
            e_sec_gg = float(np.linalg.norm(res["H_pd"] @ res["zt"] - dual["grad"]) / max(1e-30, np.linalg.norm(dual["grad"])))
            e_wb = float(np.linalg.norm(res["u_woodbury"] - u_dense) / max(1e-30, np.linalg.norm(u_dense)))
            e_d3 = float(np.linalg.norm(res["d3_vec"] - d3_ref) / max(1e-30, np.linalg.norm(d3_ref)))

            if res["used_pd"]:
                pd_active += 1
                errs["secant_sz"].append(e_sec_sz)
                errs["secant_gg"].append(e_sec_gg)
            if res["min_eig_H_pd"] > 0.0:
                pd_pos_ok += 1
            if res["min_eig_d_minus_bneg"] > 0.0:
                qd_pos_ok += 1

            errs["barrier"].append(e_bar)
            errs["grad"].append(e_grad)
            errs["hess"].append(e_hess)
            errs["legendre"].append(e_leg)
            errs["woodbury"].append(e_wb)
            errs["d3_contraction"].append(e_d3)
            all_records.append({
                "regime": rname, "idx": idx, "d1": d1, "d2": d2,
                "alpha_min": float(np.min(alpha)), "scale": scale, "zeta_hat": dual["zeta_hat"],
                "used_pd": res["used_pd"], "min_eig_H_pd": res["min_eig_H_pd"],
                "e_bar": e_bar, "e_grad": e_grad, "e_hess": e_hess, "e_leg": e_leg,
                "e_sec_sz": e_sec_sz, "e_sec_gg": e_sec_gg, "e_wb": e_wb, "e_d3": e_d3,
            })

        reg_sum = {
            "count": count,
            "pd_active": pd_active,
            "H_pd_spd": pd_pos_ok,
            "quasi_definite_D_minus_Bneg_spd": qd_pos_ok,
        }
        for k, vals in errs.items():
            if vals:
                reg_sum[k] = {
                    "p50": float(np.median(vals)),
                    "p95": float(np.percentile(vals, 95)),
                    "max": float(np.max(vals)),
                }
        summary[rname] = reg_sum

    out_dir = REPO_ROOT / "examples/genpow_math_audit"
    out_dir.mkdir(parents=True, exist_ok=True)
    (out_dir / "audit_report.json").write_text(
        json.dumps({"summary": summary, "total_points": len(all_records), "records": all_records}, indent=2),
        encoding="utf-8",
    )

    print(f"[GENPOW 50-DIGIT HIGH-PRECISION AUDIT] total_points={len(all_records)}")
    for rname, rs in summary.items():
        print(
            f"  {rname:19s} (n={rs['count']:2d}, PD={rs['pd_active']:2d}, H_PD>0:{rs['H_pd_spd']}/{rs['count']}, QD>0:{rs['quasi_definite_D_minus_Bneg_spd']}/{rs['count']}): "
            f"grad_max={rs['grad']['max']:.2e} hess_max={rs['hess']['max']:.2e} leg_max={rs['legendre']['max']:.2e} "
            f"sec_sz_max={rs['secant_sz']['max']:.2e} sec_gg_max={rs['secant_gg']['max']:.2e} "
            f"wb_max={rs['woodbury']['max']:.2e} d3_p50={rs['d3_contraction']['p50']:.2e} d3_max={rs['d3_contraction']['max']:.2e}"
        )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
