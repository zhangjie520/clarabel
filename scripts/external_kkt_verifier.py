#!/usr/bin/env python3
"""
Standalone External KKT & Cone Certificate Verifier for Conic Optimization Solvers.

STRICT INDEPENDENCE GUARANTEE:
  - Imports ZERO MoonBit code and ZERO `clarabel` solver code.
  - Uses ONLY Python standard library + NumPy + SciPy (`scipy.sparse`, `numpy.linalg.eigvalsh`).
  - Parses raw third-party `.mps`, `.qps`/`.SIF`, and `.dat-s` files independently,
    reads ONLY raw `(x, s, z, status)` solution vectors, and computes BOTH:
      (1) Raw unscaled KKT & cone violations
      (2) Unified relative KKT & cone errors (`max_rel`, see CERT_DEFINITION.md)
      (3) Monotonic verdict: PASS | REDUCED | UNATT_INF | FAIL

Can be run standalone on a solver vector JSON file:
  python3 scripts/external_kkt_verifier.py <problem_file> <solution_json>
"""
from __future__ import annotations

import json
import math
import sys
from pathlib import Path
from typing import Any

import numpy as np
import scipy.sparse as sp


# ---------------------------------------------------------------------------
# 1. Independent Problem Parsers (MPS/QPS & SDPA .dat-s)
# ---------------------------------------------------------------------------

def parse_mps_external(path: str) -> dict[str, Any]:
    """Parse unmodified Netlib/Maros-Meszaros MPS/QPS file independently into CSC matrices."""
    lines = Path(path).read_text(encoding="utf-8", errors="replace").splitlines()
    fixed = False
    in_rows = False
    for raw in lines:
        if not raw or raw[0] == "*":
            continue
        if raw[0] not in (" ", "\t"):
            toks = raw.split()
            if toks:
                if toks[0].upper() == "ROWS":
                    in_rows = True
                elif in_rows:
                    break
            continue
        if in_rows and len(raw) > 4 and " " in raw[4:12].strip():
            fixed = True
            break

    sense = "MIN"
    obj_name = None
    sec = None
    row_names: list[str] = []
    row_types: list[str] = []
    row_map: dict[str, int] = {}
    row_terms: list[list[tuple[int, float]]] = []
    row_rhs: list[float] = []
    row_has_rng: list[bool] = []
    row_rng: list[float] = []
    var_names: list[str] = []
    var_map: dict[str, int] = {}
    var_bnds: list[list[Any]] = []
    q_raw: list[float] = []
    p_trips: list[tuple[int, int, float]] = []
    act_rhs = act_rng = act_bnd = None

    def get_var(v: str) -> int:
        if v not in var_map:
            var_map[v] = len(var_names)
            var_names.append(v)
            var_bnds.append([0.0, float("inf"), False, False])
            q_raw.append(0.0)
        return var_map[v]

    def fnum(s: str) -> float:
        return float(s.strip().replace("D", "e").replace("d", "e"))

    def sl(raw: str, a: int, b: int) -> str:
        return raw[a:b].strip() if len(raw) > a else ""

    for raw in lines:
        if not raw or raw[0] == "*":
            continue
        if raw[0] not in (" ", "\t"):
            toks = raw.split()
            if not toks:
                continue
            h = toks[0].upper()
            if h == "NAME":
                sec = None
            elif h == "OBJSENSE":
                if len(toks) >= 2:
                    sense = "MAX" if toks[1].upper().startswith("MAX") else "MIN"
                    sec = None
                else:
                    sec = "OBJSENSE"
            elif h == "OBJNAME":
                if len(toks) >= 2:
                    obj_name = toks[1]
                    sec = None
                else:
                    sec = "OBJNAME"
            elif h in ("ROWS", "COLUMNS", "RHS", "RANGES", "BOUNDS", "QUADOBJ", "QSECTION", "QMATRIX"):
                sec = "QUADOBJ" if h == "QSECTION" else h
            elif h == "ENDATA":
                break
            continue

        if sec == "OBJSENSE":
            sense = "MAX" if raw.split()[0].upper().startswith("MAX") else "MIN"
            sec = None
        elif sec == "OBJNAME":
            obj_name = raw.split()[0]
            sec = None
        elif sec == "ROWS":
            if fixed:
                rt = sl(raw, 1, 4).upper()
                rn = sl(raw, 4, 12)
            else:
                toks = raw.split()
                rt, rn = toks[0].upper(), toks[1]
            if rt == "N" and obj_name is None:
                obj_name = rn
            row_map[rn] = len(row_names)
            row_names.append(rn)
            row_types.append(rt)
            row_terms.append([])
            row_rhs.append(0.0)
            row_has_rng.append(False)
            row_rng.append(0.0)
        elif sec == "COLUMNS":
            if "'MARKER'" in raw:
                continue
            if fixed:
                vn = sl(raw, 4, 12)
                f3, f4, f5, f6 = sl(raw, 14, 22), sl(raw, 24, 36), sl(raw, 39, 47), sl(raw, 49, 61)
                pairs = []
                if f3 and f4:
                    pairs.append((f3, fnum(f4)))
                if f5 and f6:
                    pairs.append((f5, fnum(f6)))
            else:
                toks = raw.split()
                vn = toks[0]
                pairs = [(toks[t], fnum(toks[t + 1])) for t in range(1, len(toks) - 1, 2)]
            c = get_var(vn)
            for rn, v in pairs:
                ridx = row_map[rn]
                if row_types[ridx] == "N":
                    if rn == obj_name:
                        q_raw[c] += v
                else:
                    row_terms[ridx].append((c, v))
        elif sec in ("RHS", "RANGES"):
            if fixed:
                rvec = sl(raw, 4, 12)
                f3, f4, f5, f6 = sl(raw, 14, 22), sl(raw, 24, 36), sl(raw, 39, 47), sl(raw, 49, 61)
                pairs = []
                if f3 and f4:
                    pairs.append((f3, fnum(f4)))
                if f5 and f6:
                    pairs.append((f5, fnum(f6)))
            else:
                toks = raw.split()
                if len(toks) % 2 == 1:
                    rvec, st = toks[0], 1
                else:
                    rvec, st = "", 0
                pairs = [(toks[t], fnum(toks[t + 1])) for t in range(st, len(toks) - 1, 2)]
            if sec == "RHS":
                if act_rhs is None:
                    act_rhs = rvec
                elif act_rhs != rvec:
                    continue
                for rn, v in pairs:
                    row_rhs[row_map[rn]] = v
            else:
                if act_rng is None:
                    act_rng = rvec
                elif act_rng != rvec:
                    continue
                for rn, v in pairs:
                    ridx = row_map[rn]
                    row_has_rng[ridx] = True
                    row_rng[ridx] = v
        elif sec == "BOUNDS":
            if fixed:
                bt = sl(raw, 1, 4).upper()
                bn = sl(raw, 4, 12)
                vn = sl(raw, 14, 22)
                vs = sl(raw, 24, 36)
                val = fnum(vs) if vs else None
            else:
                toks = raw.split()
                bt = toks[0].upper()
                needs = bt in ("LO", "UP", "FX", "LI", "UI")
                if needs:
                    if len(toks) == 3:
                        bn, vn, val = "", toks[1], fnum(toks[2])
                    else:
                        bn, vn, val = toks[1], toks[2], fnum(toks[3])
                else:
                    if len(toks) == 2:
                        bn, vn, val = "", toks[1], None
                    else:
                        bn, vn, val = toks[1], toks[2], None
            if act_bnd is None:
                act_bnd = bn
            elif act_bnd != bn:
                continue
            vb = var_bnds[var_map[vn]]
            if bt in ("LO", "LI"):
                vb[0] = val
                vb[2] = True
            elif bt in ("UP", "UI"):
                vb[1] = val
                vb[3] = True
                if not vb[2] and val < 0.0:
                    vb[0] = float("-inf")
            elif bt == "FX":
                vb[0] = vb[1] = val
                vb[2] = vb[3] = True
            elif bt == "FR":
                vb[0] = float("-inf")
                vb[1] = float("inf")
                vb[2] = vb[3] = True
            elif bt == "MI":
                vb[0] = float("-inf")
                vb[2] = True
                if not vb[3]:
                    vb[1] = 0.0
            elif bt == "PL":
                vb[1] = float("inf")
                vb[3] = True
            elif bt == "BV":
                vb[0] = 0.0
                vb[1] = 1.0
                vb[2] = vb[3] = True
        elif sec in ("QUADOBJ", "QMATRIX"):
            if fixed:
                v1, v2, val = sl(raw, 4, 12), sl(raw, 14, 22), fnum(sl(raw, 24, 36))
            else:
                toks = raw.split()
                v1, v2, val = toks[0], toks[1], fnum(toks[2])
            c1, c2 = var_map[v1], var_map[v2]
            if sec == "QUADOBJ":
                r, c = (c1, c2) if c1 <= c2 else (c2, c1)
                p_trips.append((r, c, val))
            else:
                if c1 == c2:
                    p_trips.append((c1, c1, val))
                else:
                    r, c = (c1, c2) if c1 < c2 else (c2, c1)
                    p_trips.append((r, c, 0.5 * val))

    n = len(var_names)
    obj_offset = -row_rhs[row_map[obj_name]] if obj_name else 0.0
    sgn = -1.0 if sense == "MAX" else 1.0
    q = np.array([sgn * x for x in q_raw], dtype=np.float64)

    # Build full symmetric P for exact P @ x computation
    if p_trips:
        pr, pc, pv = [], [], []
        for r, c, v in p_trips:
            if v != 0.0:
                sv = sgn * v
                pr.append(r)
                pc.append(c)
                pv.append(sv)
                if r != c:
                    pr.append(c)
                    pc.append(r)
                    pv.append(sv)
        P_sym = sp.csc_matrix((pv, (pr, pc)), shape=(n, n), dtype=np.float64)
        P_sym.sum_duplicates()
        P_sym.eliminate_zeros()
    else:
        P_sym = sp.csc_matrix((n, n), dtype=np.float64)

    eq_rows: list[tuple[list[tuple[int, float]], float]] = []
    ineq_rows: list[tuple[list[tuple[int, float]], float]] = []
    for i, rt in enumerate(row_types):
        if rt == "N":
            continue
        terms, rhs, hr, rng = row_terms[i], row_rhs[i], row_has_rng[i], row_rng[i]
        if rt == "E":
            if not hr or rng == 0.0:
                eq_rows.append((terms, rhs))
            elif rng > 0.0:
                ineq_rows.append((terms, rhs + rng))
                ineq_rows.append(([(c, -v) for c, v in terms], -rhs))
            else:
                ineq_rows.append((terms, rhs))
                ineq_rows.append(([(c, -v) for c, v in terms], -(rhs + rng)))
        elif rt == "L":
            ineq_rows.append((terms, rhs))
            if hr:
                ineq_rows.append(([(c, -v) for c, v in terms], -(rhs - abs(rng))))
        elif rt == "G":
            ineq_rows.append(([(c, -v) for c, v in terms], -rhs))
            if hr:
                ineq_rows.append((terms, rhs + abs(rng)))

    for j, (lb, ub, _, _) in enumerate(var_bnds):
        if math.isfinite(lb) and math.isfinite(ub) and lb == ub:
            eq_rows.append(([(j, 1.0)], lb))
        else:
            if math.isfinite(lb):
                ineq_rows.append(([(j, -1.0)], -lb))
            if math.isfinite(ub):
                ineq_rows.append(([(j, 1.0)], ub))

    all_rows = eq_rows + ineq_rows
    m = len(all_rows)
    ar, ac, av = [], [], []
    b = np.zeros(m, dtype=np.float64)
    for r, (terms, rhs) in enumerate(all_rows):
        b[r] = rhs
        for c, v in terms:
            ar.append(r)
            ac.append(c)
            av.append(v)
    A = sp.csc_matrix((av, (ar, ac)), shape=(m, n), dtype=np.float64)
    A.sum_duplicates()
    A.eliminate_zeros()

    cones = []
    if len(eq_rows) > 0:
        cones.append(("zero", len(eq_rows)))
    if len(ineq_rows) > 0:
        cones.append(("nonneg", len(ineq_rows)))
    return {
        "P_sym": P_sym,
        "q": q,
        "A": A,
        "b": b,
        "cones": cones,
        "sense": sense,
        "obj_offset": obj_offset,
    }


def parse_sdpa_external(path: str) -> dict[str, Any]:
    """Parse unmodified SDPLIB `.dat-s` file independently into CSC matrices & cone specs."""
    lines = Path(path).read_text(encoding="utf-8", errors="replace").splitlines()
    data_lines = []
    for raw in lines:
        s = raw.strip()
        if not s or s[0] in ('"', "*"):
            continue
        data_lines.append(s)

    def clean_toks(s: str) -> list[str]:
        for ch in ("{", "}", "(", ")", ",", ";"):
            s = s.replace(ch, " ")
        return s.split()

    m_dim = int(clean_toks(data_lines[0])[0])
    n_blocks = int(clean_toks(data_lines[1])[0])
    bstruct = [int(t) for t in clean_toks(data_lines[2])[:n_blocks]]

    c_vals: list[float] = []
    li = 3
    while len(c_vals) < m_dim and li < len(data_lines):
        for t in clean_toks(data_lines[li]):
            if len(c_vals) < m_dim:
                c_vals.append(float(t.replace("D", "e").replace("d", "e")))
        li += 1
    q = np.array(c_vals, dtype=np.float64)

    offsets = []
    cones = []
    cur = 0
    for bs in bstruct:
        offsets.append(cur)
        if bs > 0:
            cones.append(("psd", bs))
            cur += bs * (bs + 1) // 2
        else:
            cones.append(("nonneg", -bs))
            cur += -bs
    total_m = cur
    b = np.zeros(total_m, dtype=np.float64)
    ar, ac, av = [], [], []
    sqrt2 = math.sqrt(2.0)

    for line in data_lines[li:]:
        toks = clean_toks(line)
        if len(toks) < 5:
            continue
        k = int(toks[0])
        blk = int(toks[1]) - 1
        i = int(toks[2]) - 1
        j = int(toks[3]) - 1
        val = float(toks[4].replace("D", "e").replace("d", "e"))
        if val == 0.0:
            continue
        bs = bstruct[blk]
        if bs > 0:
            r, c = (i, j) if i <= j else (j, i)
            idx = offsets[blk] + c * (c + 1) // 2 + r
            sval = val if r == c else val * sqrt2
        else:
            idx = offsets[blk] + i
            sval = val
        if k == 0:
            b[idx] -= sval
        else:
            ar.append(idx)
            ac.append(k - 1)
            av.append(-sval)

    A = sp.csc_matrix((av, (ar, ac)), shape=(total_m, m_dim), dtype=np.float64)
    A.sum_duplicates()
    A.eliminate_zeros()
    P_sym = sp.csc_matrix((m_dim, m_dim), dtype=np.float64)
    return {
        "P_sym": P_sym,
        "q": q,
        "A": A,
        "b": b,
        "cones": cones,
        "sense": "MIN",
        "obj_offset": 0.0,
    }


# ---------------------------------------------------------------------------
# 2. Independent Cone Violation Evaluators (All 7 Cones via NumPy / eigvalsh)
# ---------------------------------------------------------------------------

def _svec_to_sym_mat(v: np.ndarray, d: int) -> np.ndarray:
    mat = np.zeros((d, d), dtype=np.float64)
    inv_sqrt2 = 1.0 / math.sqrt(2.0)
    idx = 0
    for c in range(d):
        for r in range(c):
            val = v[idx] * inv_sqrt2
            mat[r, c] = val
            mat[c, r] = val
            idx += 1
        mat[c, c] = v[idx]
        idx += 1
    return mat


def cone_violation_external(ctype: str, param: Any, vec: np.ndarray, is_dual: bool) -> float:
    if not np.all(np.isfinite(vec)):
        return float("inf")
    if ctype == "zero":
        return 0.0 if is_dual else float(np.max(np.abs(vec))) if len(vec) else 0.0
    if ctype == "nonneg":
        return float(max(0.0, -float(np.min(vec)))) if len(vec) else 0.0
    if ctype == "soc":
        t = float(vec[0])
        rn = float(np.linalg.norm(vec[1:]))
        return max(0.0, rn - t)
    if ctype == "psd":
        d = int(param)
        if d == 0:
            return 0.0
        mat = _svec_to_sym_mat(vec, d)
        min_eig = float(np.linalg.eigvalsh(mat)[0])
        return max(0.0, -min_eig)
    if ctype == "exp":
        x, y, z = float(vec[0]), float(vec[1]), float(vec[2])
        if not is_dual:
            v_bnd = max(abs(y), max(0.0, x), max(0.0, -z))
            if y > 0.0:
                ratio = x / y
                v_z = max(0.0, y * math.exp(ratio) - z) if ratio <= 700.0 else float("inf")
                if z > 0.0:
                    v_x = max(0.0, x - y * math.log(z / y))
                    return min(v_bnd, min(v_x, v_z))
                return min(v_bnd, v_z)
            return v_bnd
        else:
            u, v, w = x, y, z
            v_bnd = max(abs(u), max(0.0, -v), max(0.0, -w))
            if u < 0.0:
                ratio = v / u - 1.0
                v_w = max(0.0, -u * math.exp(ratio) - w) if ratio <= 700.0 else float("inf")
                if w > 0.0:
                    v_v = max(0.0, u + u * math.log(-w / u) - v)
                    return min(v_bnd, min(v_v, v_w))
                return min(v_bnd, v_w)
            return v_bnd
    if ctype == "pow":
        alpha = float(param)
        x, y, z = float(vec[0]), float(vec[1]), float(vec[2])
        v_pos = max(0.0, -x, -y)
        xp, yp = max(0.0, x), max(0.0, y)
        if xp == 0.0 or yp == 0.0:
            lhs = 0.0
        elif is_dual:
            lhs = ((xp / alpha) ** alpha) * ((yp / (1.0 - alpha)) ** (1.0 - alpha))
        else:
            lhs = (xp ** alpha) * (yp ** (1.0 - alpha))
        return max(v_pos, max(0.0, abs(z) - lhs))
    if ctype == "genpow":
        alpha_list, dim2 = param
        dim1 = len(alpha_list)
        v_pos = max(0.0, *(float(-vec[i]) for i in range(dim1)))
        if any(vec[i] <= 0.0 for i in range(dim1)):
            lhs = 0.0
        else:
            logp = 0.0
            for i, a in enumerate(alpha_list):
                base = float(vec[i]) / a if is_dual else float(vec[i])
                logp += a * math.log(base)
            lhs = math.exp(logp)
        rn = float(np.linalg.norm(vec[dim1 : dim1 + dim2]))
        return max(v_pos, max(0.0, rn - lhs))
    raise ValueError(f"Unsupported cone type: {ctype}")


def _sym_mat_to_svec(mat: np.ndarray) -> np.ndarray:
    d = mat.shape[0]
    out = np.zeros(d * (d + 1) // 2, dtype=np.float64)
    sqrt2 = math.sqrt(2.0)
    idx = 0
    for c in range(d):
        for r in range(c):
            out[idx] = 0.5 * (mat[r, c] + mat[c, r]) * sqrt2
            idx += 1
        out[idx] = mat[c, c]
        idx += 1
    return out


def project_cone_external(ctype: str, param: Any, vec: np.ndarray, is_dual: bool) -> np.ndarray:
    """Exact feasible projection of a cone slice onto K (is_dual=False) or K* (is_dual=True).
    Covers all 7 Clarabel cones (Zero, Nonneg, SOC, PSD, Exp, Power, GenPower)."""
    v = np.array(vec, dtype=np.float64, copy=True)
    if len(v) == 0:
        return v
    if ctype == "zero":
        return v if is_dual else np.zeros_like(v)
    if ctype == "nonneg":
        return np.maximum(0.0, v)
    if ctype == "soc":
        if len(v) == 1:
            v[0] = max(0.0, float(v[0]))
            return v
        t = float(v[0])
        r = float(np.linalg.norm(v[1:]))
        if r <= t:
            return v
        if r <= -t:
            return np.zeros_like(v)
        half = 0.5 * (t + r)
        out = np.empty_like(v)
        out[0] = half
        out[1:] = v[1:] * (half / r)
        return out
    if ctype == "psd":
        d = int(param)
        if d == 0:
            return v
        mat = _svec_to_sym_mat(v, d)
        w, q = np.linalg.eigh(mat)
        w_pos = np.maximum(w, 0.0)
        proj = (q * w_pos) @ q.T
        return _sym_mat_to_svec(proj)
    if ctype == "exp":
        a0, a1, a2 = float(v[0]), float(v[1]), float(v[2])
        if not is_dual:
            cands = [(min(0.0, a0), 0.0, max(0.0, a2))]
            if a1 > 0.0:
                ratio = a0 / a1
                if ratio <= 700.0:
                    cands.append((a0, a1, max(a2, a1 * math.exp(ratio))))
                if a2 > 0.0:
                    cands.append((min(a0, a1 * math.log(a2 / a1)), a1, a2))
            best = min(cands, key=lambda p: (p[0] - a0) ** 2 + (p[1] - a1) ** 2 + (p[2] - a2) ** 2)
            return np.array(best, dtype=np.float64)
        else:
            cands = [(0.0, max(0.0, a1), max(0.0, a2))]
            if a0 < 0.0:
                ratio = a1 / a0 - 1.0
                if ratio <= 700.0:
                    cands.append((a0, a1, max(a2, -a0 * math.exp(ratio))))
                if a2 > 0.0:
                    cands.append((a0, max(a1, a0 + a0 * math.log(-a2 / a0)), a2))
            best = min(cands, key=lambda p: (p[0] - a0) ** 2 + (p[1] - a1) ** 2 + (p[2] - a2) ** 2)
            return np.array(best, dtype=np.float64)
    if ctype == "pow":
        alpha = float(param)
        xp = max(0.0, float(v[0]))
        yp = max(0.0, float(v[1]))
        v[0], v[1] = xp, yp
        if xp == 0.0 or yp == 0.0:
            lhs = 0.0
        elif is_dual:
            lhs = ((xp / alpha) ** alpha) * ((yp / (1.0 - alpha)) ** (1.0 - alpha))
        else:
            lhs = (xp ** alpha) * (yp ** (1.0 - alpha))
        az = abs(float(v[2]))
        if az > lhs and az > 0.0:
            v[2] = float(v[2]) * (lhs / az)
        return v
    if ctype == "genpow":
        alpha_list, dim2 = param
        dim1 = len(alpha_list)
        any_nonpos = False
        logp = 0.0
        for i, a in enumerate(alpha_list):
            pi = max(0.0, float(v[i]))
            v[i] = pi
            if pi <= 0.0:
                any_nonpos = True
            else:
                base = pi / a if is_dual else pi
                logp += a * math.log(base)
        lhs = 0.0 if any_nonpos else math.exp(logp)
        rn = float(np.linalg.norm(v[dim1 : dim1 + dim2]))
        if rn > lhs and rn > 0.0:
            v[dim1 : dim1 + dim2] = v[dim1 : dim1 + dim2] * (lhs / rn)
        return v
    raise ValueError(f"Unsupported cone type: {ctype}")


def _cone_dim(ctype: str, param: Any) -> int:
    if ctype in ("zero", "nonneg", "soc"):
        return int(param)
    if ctype == "psd":
        d = int(param)
        return d * (d + 1) // 2
    if ctype in ("exp", "pow"):
        return 3
    if ctype == "genpow":
        alpha_list, dim2 = param
        return len(alpha_list) + int(dim2)
    raise ValueError(ctype)


# ---------------------------------------------------------------------------
# 3. Core External Certificate Evaluator (See CERT_DEFINITION.md)
# ---------------------------------------------------------------------------

def verify_external(
    P_sym: sp.csc_matrix,
    q: np.ndarray,
    A: sp.csc_matrix,
    b: np.ndarray,
    cones: list[tuple[str, Any]],
    x: np.ndarray,
    s: np.ndarray,
    z: np.ndarray,
    status: str,
    tol_pass: float = 1e-6,
    tol_reduced: float = 1e-4,
    x_bound_limit: float = 1e9,
) -> dict[str, Any]:
    """Compute exact raw & relative KKT / Farkas residuals and monotonic verdict."""
    x = np.asarray(x, dtype=np.float64)
    s = np.asarray(s, dtype=np.float64)
    z = np.asarray(z, dtype=np.float64)

    all_fin = bool(np.all(np.isfinite(x)) and np.all(np.isfinite(s)) and np.all(np.isfinite(z)))
    if not all_fin:
        return {
            "verdict": "FAIL",
            "reason": "Non-finite iterate",
            "kkt_pass": False,
            "dimacs_1e6_pass": False,
            "dimacs_1e8_pass": False,
            "both_pass": False,
            "componentwise_1e6_pass": False,
            "strict_pass": False,
            "x_inf": float("inf"),
            "r_p_raw": float("inf"),
            "r_d_raw": float("inf"),
            "gap_raw": float("inf"),
            "comp_raw": float("inf"),
            "cone_p_raw": float("inf"),
            "cone_d_raw": float("inf"),
            "r_p_rel": float("inf"),
            "r_d_rel": float("inf"),
            "gap_rel": float("inf"),
            "comp_rel": float("inf"),
            "eta_p": float("inf"),
            "eta_d": float("inf"),
            "worst_primal_row": -1,
            "worst_dual_col": -1,
            "max_rel": float("inf"),
            "dimacs_rel": float("inf"),
        }

    # Cone violations
    cone_p_raw = 0.0
    cone_d_raw = 0.0
    off = 0
    for ctype, param in cones:
        cdim = _cone_dim(ctype, param)
        cone_p_raw = max(cone_p_raw, cone_violation_external(ctype, param, s[off : off + cdim], False))
        cone_d_raw = max(cone_d_raw, cone_violation_external(ctype, param, z[off : off + cdim], True))
        off += cdim

    s_inf = float(np.max(np.abs(s))) if len(s) else 0.0
    z_inf = float(np.max(np.abs(z))) if len(z) else 0.0
    x_inf = float(np.max(np.abs(x))) if len(x) else 0.0

    # Farkas PrimalInfeasible — dual-check finite-precision numerical verification (v0.9.1):
    # (1) Unit-negative-margin normalization z_hat = z / (-b^T z)
    # (2) Ray-relative checks: d(z, K*) / ||z||_inf <= tol and
    #     ||A^T z||_inf / (||A||_max * ||z||_inf) <= tol (defeats data-scale attacks b=1e8, z=-1e-8).
    a_max_abs = float(np.max(np.abs(A.data))) if A.nnz > 0 else 0.0
    p_max_abs = float(np.max(np.abs(P_sym.data))) if P_sym.nnz > 0 else 0.0

    if status in ("PrimalInfeasible", "AlmostPrimalInfeasible"):
        bz = float(np.dot(b, z))
        delta = -bz
        if (not math.isfinite(delta)) or delta < 1e-300 or (not math.isfinite(z_inf)) or z_inf < 1e-300:
            return {
                "verdict": "FAIL",
                "reason": "farkas_invalid_denominator",
                "kkt_pass": False,
                "dimacs_1e6_pass": False,
                "both_pass": False,
                "ray_pass": False,
                "task_pass": False,
                "x_inf": x_inf,
                "r_p_raw": float("nan"),
                "r_d_raw": float("inf"),
                "gap_raw": float("nan"),
                "comp_raw": 0.0,
                "cone_p_raw": 0.0,
                "cone_d_raw": float("inf"),
                "r_p_rel": float("nan"),
                "r_d_rel": float("inf"),
                "gap_rel": float("nan"),
                "comp_rel": 0.0,
                "max_rel": float("inf"),
                "dimacs_rel": float("inf"),
            }
        z_hat = z / delta
        if not bool(np.all(np.isfinite(z_hat))):
            return {
                "verdict": "FAIL",
                "reason": "farkas_norm_overflow",
                "kkt_pass": False,
                "dimacs_1e6_pass": False,
                "both_pass": False,
                "ray_pass": False,
                "task_pass": False,
                "x_inf": x_inf,
                "r_p_raw": float("nan"),
                "r_d_raw": float("inf"),
                "gap_raw": float("nan"),
                "comp_raw": 0.0,
                "cone_p_raw": 0.0,
                "cone_d_raw": float("inf"),
                "r_p_rel": float("nan"),
                "r_d_rel": float("inf"),
                "gap_rel": float("nan"),
                "comp_rel": 0.0,
                "max_rel": float("inf"),
                "dimacs_rel": float("inf"),
            }
        atz_hat = A.T @ z_hat
        infeas_hat = float(np.max(np.abs(atz_hat))) if len(atz_hat) else 0.0
        atz_raw = A.T @ z
        atz_raw_inf = float(np.max(np.abs(atz_raw))) if len(atz_raw) else 0.0
        # Support-restricted ray scale (drops completely zero rows 0*x + s_i = 0)
        A_abs = A.copy()
        A_abs.data = np.abs(A_abs.data)
        row_a_inf = np.asarray(A_abs.max(axis=1).toarray()).ravel() if A.shape[0] > 0 else np.zeros(0)
        active_row_mask = (np.abs(b) > 0.0) | (row_a_inf > 0.0)
        z_active_inf = float(np.max(np.abs(z[active_row_mask]))) if np.any(active_row_mask) else z_inf
        atz_ray_rel = (
            (atz_raw_inf / max(1e-300, a_max_abs * max(1e-300, z_active_inf)))
            if a_max_abs > 0.0
            else 0.0
        )
        # Column-wise relative cancellation check: rejects redundant-row scale pollution
        # (e.g., A=[[1],[0]], b=[1e8,0], K={0}^2, z=[-1e-8, 1] -> col 0 has rho_0 = 1.0!)
        abs_z = np.abs(z)
        col_abs_scale = np.asarray(A_abs.T @ abs_z).ravel() if A.shape[1] > 0 else np.zeros(0)
        row_margin = np.abs(b * z)
        A_pattern = A_abs.copy()
        A_pattern.data = np.ones_like(A_pattern.data)
        col_margin = np.asarray(A_pattern.T @ row_margin).ravel() if A.shape[1] > 0 else np.zeros(0)
        atz_colwise_rel = 0.0
        worst_dual_col = -1
        for j in range(len(atz_raw)):
            cj = float(col_abs_scale[j])
            if cj > 0.0 and float(col_margin[j]) > tol_pass * delta:
                rj = abs(float(atz_raw[j])) / cj
                if rj > atz_colwise_rel:
                    atz_colwise_rel = rj
                    worst_dual_col = j

        # Per-cone-block ray-relative violation check + ALL-7-CONE exact projection invariance:
        # 1) Splitting NonnegativeConeT(d) into d x NonnegativeConeT(1) MUST produce identical verdicts.
        # 2) Projecting ANY violating cone block z -> z_proj in K* (Nonneg, SOC, PSD, Exp, Pow, GenPow)
        #    MUST preserve BOTH the Farkas margin (-b^T z_proj >= (1 - tol) * delta) AND
        #    stationarity (A^T z_proj == 0), defeating tiny-violation x huge-matrix attacks on ALL cones!
        cone_d_hat = 0.0
        cone_d_block_rel = 0.0
        z_proj = np.array(z, dtype=np.float64, copy=True)
        any_cone_viol = False
        margin_loss = 0.0
        off_f = 0
        for ctype, param in cones:
            cdim = _cone_dim(ctype, param)
            z_blk = z[off_f : off_f + cdim]
            z_hat_blk = z_hat[off_f : off_f + cdim]
            b_blk = b[off_f : off_f + cdim]
            cone_d_hat = max(cone_d_hat, cone_violation_external(ctype, param, z_hat_blk, True))
            if ctype == "nonneg":
                if cdim > 0 and np.any(z_blk < 0.0):
                    any_cone_viol = True
                    z_proj[off_f : off_f + cdim] = np.maximum(0.0, z_blk)
                    neg_z = np.maximum(0.0, -z_blk)
                    margin_loss += float(np.dot(np.abs(b_blk), neg_z))
            elif ctype != "zero":
                blk_inf = float(np.max(np.abs(z_blk))) if cdim > 0 else 0.0
                blk_margin = float(np.sum(row_margin[off_f : off_f + cdim])) if cdim > 0 else 0.0
                v_blk = cone_violation_external(ctype, param, z_blk, True)
                if v_blk > 0.0 and cdim > 0:
                    any_cone_viol = True
                    z_proj[off_f : off_f + cdim] = project_cone_external(ctype, param, z_blk, True)
                    scale_f = math.sqrt(float(int(param))) if ctype == "psd" else 1.0
                    margin_loss += float(np.linalg.norm(b_blk)) * scale_f * v_blk
                if blk_inf > 0.0 and (blk_margin > tol_pass * delta or blk_inf > 1e-10 * z_inf):
                    cone_d_block_rel = max(cone_d_block_rel, v_blk / blk_inf)
            off_f += cdim
        margin_loss_rel = margin_loss / delta
        # All-7-cone projected stationarity & exact margin check: A^T z_proj == 0 and -b^T z_proj ~ delta
        atz_proj_hat_inf = 0.0
        atz_proj_colwise_rel = 0.0
        if any_cone_viol:
            delta_proj = -float(np.dot(b, z_proj))
            if delta_proj < delta:
                margin_loss_rel = max(margin_loss_rel, (delta - delta_proj) / delta)
            atz_proj = A.T @ z_proj
            atz_proj_hat_inf = float(np.max(np.abs(atz_proj))) / delta if len(atz_proj) else 0.0
            abs_z_proj = np.abs(z_proj)
            col_abs_proj = np.asarray(A_abs.T @ abs_z_proj).ravel() if A.shape[1] > 0 else np.zeros(0)
            row_margin_proj = np.abs(b * z_proj)
            col_margin_proj = np.asarray(A_pattern.T @ row_margin_proj).ravel() if A.shape[1] > 0 else np.zeros(0)
            for j in range(len(atz_proj)):
                cj = float(col_abs_proj[j])
                if cj > 0.0 and (float(col_margin[j]) > tol_pass * delta or float(col_margin_proj[j]) > tol_pass * delta):
                    rj = abs(float(atz_proj[j])) / cj
                    if rj > atz_proj_colwise_rel:
                        atz_proj_colwise_rel = rj
                        worst_dual_col = j
        cone_d_ray_rel = cone_d_raw / max(1e-300, z_inf)
        infeas_rel = max(infeas_hat, atz_ray_rel, atz_colwise_rel, atz_proj_hat_inf, atz_proj_colwise_rel)
        worst_cone_d = max(cone_d_hat, cone_d_ray_rel, cone_d_block_rel, margin_loss_rel)
        max_rel = max(infeas_rel, worst_cone_d)
        if not math.isfinite(max_rel):
            verdict, reason = "FAIL", "farkas_nonfinite"
        elif status == "PrimalInfeasible" and max_rel <= tol_pass:
            verdict, reason = "PASS", "farkas_primal_numerically_verified"
        elif max_rel <= tol_reduced:
            verdict, reason = "REDUCED", "farkas_reduced"
        else:
            verdict, reason = "FAIL", "farkas_rejected"
        is_p = verdict == "PASS"
        return {
            "verdict": verdict,
            "reason": reason,
            "kkt_pass": is_p,
            "dimacs_1e6_pass": is_p,
            "dimacs_1e8_pass": bool(status == "PrimalInfeasible" and math.isfinite(max_rel) and max_rel <= 1e-8),
            "both_pass": is_p,
            "componentwise_1e6_pass": is_p,
            "strict_pass": is_p,
            "ray_pass": is_p,
            "task_pass": is_p,
            "x_inf": x_inf,
            "r_p_raw": float("nan"),
            "r_d_raw": infeas_rel,
            "gap_raw": float("nan"),
            "comp_raw": 0.0,
            "cone_p_raw": 0.0,
            "cone_d_raw": worst_cone_d,
            "r_p_rel": float("nan"),
            "r_d_rel": infeas_rel,
            "gap_rel": float("nan"),
            "comp_rel": 0.0,
            "eta_p": float("nan"),
            "eta_d": atz_colwise_rel,
            "worst_primal_row": -1,
            "worst_dual_col": worst_dual_col,
            "max_rel": max_rel,
            "dimacs_rel": max_rel,
        }

    # Farkas DualInfeasible — dual-check unit-margin + ray-relative verification (v0.9.1)
    if status in ("DualInfeasible", "AlmostDualInfeasible"):
        qx = float(np.dot(q, x))
        delta = -qx
        if (not math.isfinite(delta)) or delta < 1e-300 or (not math.isfinite(x_inf)) or x_inf < 1e-300:
            return {
                "verdict": "FAIL",
                "reason": "farkas_invalid_denominator",
                "kkt_pass": False,
                "dimacs_1e6_pass": False,
                "both_pass": False,
                "ray_pass": False,
                "task_pass": False,
                "x_inf": x_inf,
                "r_p_raw": float("inf"),
                "r_d_raw": float("inf"),
                "gap_raw": float("nan"),
                "comp_raw": 0.0,
                "cone_p_raw": float("inf"),
                "cone_d_raw": 0.0,
                "r_p_rel": float("inf"),
                "r_d_rel": float("inf"),
                "gap_rel": float("nan"),
                "comp_rel": 0.0,
                "max_rel": float("inf"),
                "dimacs_rel": float("inf"),
            }
        x_hat = x / delta
        s_hat = s / delta
        if (not bool(np.all(np.isfinite(x_hat)))) or (not bool(np.all(np.isfinite(s_hat)))):
            return {
                "verdict": "FAIL",
                "reason": "farkas_norm_overflow",
                "kkt_pass": False,
                "dimacs_1e6_pass": False,
                "both_pass": False,
                "ray_pass": False,
                "task_pass": False,
                "x_inf": x_inf,
                "r_p_raw": float("inf"),
                "r_d_raw": float("inf"),
                "gap_raw": float("nan"),
                "comp_raw": 0.0,
                "cone_p_raw": float("inf"),
                "cone_d_raw": 0.0,
                "r_p_rel": float("inf"),
                "r_d_rel": float("inf"),
                "gap_rel": float("nan"),
                "comp_rel": 0.0,
                "max_rel": float("inf"),
                "dimacs_rel": float("inf"),
            }
        px_hat = P_sym @ x_hat
        axs_hat = A @ x_hat + s_hat
        px_inf = float(np.max(np.abs(px_hat))) if len(px_hat) else 0.0
        axs_inf = float(np.max(np.abs(axs_hat))) if len(axs_hat) else 0.0
        px_raw = P_sym @ x
        px_ray_rel = (float(np.max(np.abs(px_raw))) / max(1e-300, p_max_abs * x_inf)) if (len(px_raw) and p_max_abs > 0.0) else 0.0
        axs_raw = A @ x + s
        ax_scale = max(a_max_abs * x_inf, s_inf)
        axs_ray_rel = (float(np.max(np.abs(axs_raw))) / max(1e-300, ax_scale)) if (len(axs_raw) and ax_scale > 0.0) else 0.0
        # Row-wise relative cancellation checks for P x == 0 and A x + s == 0
        abs_x = np.abs(x)
        abs_s = np.abs(s)
        P_abs = P_sym.copy()
        P_abs.data = np.abs(P_abs.data)
        A_abs = A.copy()
        A_abs.data = np.abs(A_abs.data)
        var_margin = np.abs(q * x)
        px_row_scale = np.asarray(P_abs @ abs_x).ravel() if len(px_raw) else np.zeros(0)
        px_rowwise_rel = 0.0
        for i in range(len(px_raw)):
            ci = float(px_row_scale[i])
            if ci > 0.0 and float(var_margin[i]) > tol_pass * delta:
                px_rowwise_rel = max(px_rowwise_rel, abs(float(px_raw[i])) / ci)
        A_pattern = A_abs.copy()
        A_pattern.data = np.ones_like(A_pattern.data)
        row_var_margin = np.asarray(A_pattern @ var_margin).ravel() if len(axs_raw) else np.zeros(0)
        axs_row_scale = (np.asarray(A_abs @ abs_x).ravel() + abs_s) if len(axs_raw) else np.zeros(0)
        axs_rowwise_rel = 0.0
        worst_primal_row = -1
        for i in range(len(axs_raw)):
            ci = float(axs_row_scale[i])
            if ci > 0.0 and float(row_var_margin[i]) > tol_pass * delta:
                ri = abs(float(axs_raw[i])) / ci
                if ri > axs_rowwise_rel:
                    axs_rowwise_rel = ri
                    worst_primal_row = i

        cone_p_ray_rel = (cone_p_raw / max(1e-300, s_inf)) if s_inf > 0.0 else cone_p_raw
        cone_p_hat = 0.0
        cone_p_block_rel = 0.0
        s_proj = np.array(s, dtype=np.float64, copy=True)
        any_cone_viol_p = False
        off_f = 0
        for ctype, param in cones:
            cdim = _cone_dim(ctype, param)
            s_blk = s[off_f : off_f + cdim]
            s_hat_blk = s_hat[off_f : off_f + cdim]
            cone_p_hat = max(cone_p_hat, cone_violation_external(ctype, param, s_hat_blk, False))
            if ctype == "nonneg":
                if cdim > 0 and np.any(s_blk < 0.0):
                    any_cone_viol_p = True
                    s_proj[off_f : off_f + cdim] = np.maximum(0.0, s_blk)
            else:
                blk_inf = float(np.max(np.abs(s_blk))) if cdim > 0 else 0.0
                blk_margin = float(np.sum(row_var_margin[off_f : off_f + cdim])) if cdim > 0 else 0.0
                v_blk = cone_violation_external(ctype, param, s_blk, False)
                if v_blk > 0.0 and cdim > 0:
                    any_cone_viol_p = True
                    s_proj[off_f : off_f + cdim] = project_cone_external(ctype, param, s_blk, False)
                if blk_inf > 0.0 and (blk_margin > tol_pass * delta or blk_inf > 1e-10 * max(1e-300, s_inf)):
                    cone_p_block_rel = max(cone_p_block_rel, v_blk / blk_inf)
            off_f += cdim
        # All-7-cone projected primal-ray feasibility check: A x + s_proj == 0 (split-cone invariant)
        axs_proj_hat_inf = 0.0
        axs_proj_rowwise_rel = 0.0
        if any_cone_viol_p:
            axs_proj = A @ x + s_proj
            axs_proj_hat_inf = float(np.max(np.abs(axs_proj))) / delta if len(axs_proj) else 0.0
            axs_proj_scale = (np.asarray(A_abs @ abs_x).ravel() + np.abs(s_proj)) if len(axs_proj) else np.zeros(0)
            for i in range(len(axs_proj)):
                ci = float(axs_proj_scale[i])
                if ci > 0.0 and float(row_var_margin[i]) > tol_pass * delta:
                    ri = abs(float(axs_proj[i])) / ci
                    if ri > axs_proj_rowwise_rel:
                        axs_proj_rowwise_rel = ri
                        worst_primal_row = i
        infeas_rel = max(
            px_inf, axs_inf, px_ray_rel, axs_ray_rel, px_rowwise_rel, axs_rowwise_rel,
            axs_proj_hat_inf, axs_proj_rowwise_rel,
        )
        worst_cone_p = max(cone_p_hat, cone_p_ray_rel, cone_p_block_rel)
        max_rel = max(infeas_rel, worst_cone_p)
        if not math.isfinite(max_rel):
            verdict, reason = "FAIL", "farkas_nonfinite"
        elif status == "DualInfeasible" and max_rel <= tol_pass:
            verdict, reason = "PASS", "farkas_dual_numerically_verified"
        elif max_rel <= tol_reduced:
            verdict, reason = "REDUCED", "farkas_reduced"
        else:
            verdict, reason = "FAIL", "farkas_rejected"
        is_p = verdict == "PASS"
        return {
            "verdict": verdict,
            "reason": reason,
            "kkt_pass": is_p,
            "dimacs_1e6_pass": is_p,
            "dimacs_1e8_pass": bool(status == "DualInfeasible" and math.isfinite(max_rel) and max_rel <= 1e-8),
            "both_pass": is_p,
            "componentwise_1e6_pass": is_p,
            "strict_pass": is_p,
            "ray_pass": is_p,
            "task_pass": is_p,
            "x_inf": x_inf,
            "r_p_raw": max(axs_inf, axs_ray_rel, axs_rowwise_rel),
            "r_d_raw": max(px_inf, px_ray_rel, px_rowwise_rel),
            "gap_raw": float("nan"),
            "comp_raw": 0.0,
            "cone_p_raw": worst_cone_p,
            "cone_d_raw": 0.0,
            "r_p_rel": infeas_rel,
            "r_d_rel": infeas_rel,
            "gap_rel": float("nan"),
            "comp_rel": 0.0,
            "eta_p": axs_rowwise_rel,
            "eta_d": px_rowwise_rel,
            "worst_primal_row": worst_primal_row,
            "worst_dual_col": -1,
            "max_rel": max_rel,
            "dimacs_rel": max_rel,
        }

    # Standard KKT optimality check
    ax = A @ x
    r_p_vec = ax + s - b
    r_p_raw = float(np.max(np.abs(r_p_vec))) if len(r_p_vec) else 0.0
    b_inf = float(np.max(np.abs(b))) if len(b) else 0.0
    ax_inf = float(np.max(np.abs(ax))) if len(ax) else 0.0
    p_scale = max(1.0, b_inf, ax_inf, s_inf)
    r_p_rel = r_p_raw / p_scale

    px = P_sym @ x
    atz = A.T @ z
    r_d_vec = px + q + atz
    r_d_raw = float(np.max(np.abs(r_d_vec))) if len(r_d_vec) else 0.0
    q_inf = float(np.max(np.abs(q))) if len(q) else 0.0
    px_inf = float(np.max(np.abs(px))) if len(px) else 0.0
    atz_inf = float(np.max(np.abs(atz))) if len(atz) else 0.0
    # Standard Clarabel / MOSEK dual residual scaling (zero custom A_max term)
    d_scale = max(1.0, q_inf, px_inf, atz_inf)
    r_d_rel = r_d_raw / d_scale

    quad = 0.5 * float(np.dot(x, px))
    p_obj = quad + float(np.dot(q, x))
    d_obj = -quad - float(np.dot(b, z))
    gap_raw = abs(p_obj - d_obj)
    gap_scale = max(1.0, abs(p_obj), abs(d_obj))
    gap_rel = gap_raw / gap_scale

    comp_raw = abs(float(np.dot(s, z)))
    comp_scale = max(gap_scale, s_inf, z_inf)
    comp_rel = comp_raw / comp_scale

    cone_p_rel = cone_p_raw / max(1.0, s_inf)
    cone_d_rel = cone_d_raw / max(1.0, z_inf)
    max_rel = max(r_p_rel, r_d_rel, gap_rel, comp_rel, cone_p_rel, cone_d_rel)

    # Standard DIMACS / Mittelmann 2-norm normalized residual (6 standard error measures)
    b_l2 = float(np.linalg.norm(b)) if len(b) else 0.0
    q_l2 = float(np.linalg.norm(q)) if len(q) else 0.0
    dimacs_p = (float(np.linalg.norm(r_p_vec)) if len(r_p_vec) else 0.0) / (1.0 + b_l2)
    dimacs_d = (float(np.linalg.norm(r_d_vec)) if len(r_d_vec) else 0.0) / (1.0 + q_l2)
    dimacs_g = gap_raw / (1.0 + abs(p_obj) + abs(d_obj))
    dimacs_c = comp_raw / (1.0 + abs(p_obj) + abs(d_obj))
    dimacs_cone = max(cone_p_raw / (1.0 + b_l2), cone_d_raw / (1.0 + q_l2))
    dimacs_rel = max(dimacs_p, dimacs_d, dimacs_g, dimacs_c, dimacs_cone)

    # Componentwise backward error (catches cross-coordinate scale masking e.g. A=I_2, b=[1e8,1], x=[1e8,0])
    A_abs = A.copy()
    A_abs.data = np.abs(A_abs.data)
    P_abs = P_sym.copy()
    P_abs.data = np.abs(P_abs.data)
    abs_x = np.abs(x)
    abs_z = np.abs(z)
    if len(r_p_vec) > 0:
        p_comp_denom = np.maximum(1.0, np.asarray(A_abs @ abs_x).ravel() + np.abs(s) + np.abs(b))
        eta_p_vec = np.abs(r_p_vec) / p_comp_denom
        worst_primal_row = int(np.argmax(eta_p_vec))
        eta_p = float(eta_p_vec[worst_primal_row])
    else:
        worst_primal_row = -1
        eta_p = 0.0
    if len(r_d_vec) > 0:
        d_comp_denom = np.maximum(
            1.0,
            np.asarray(P_abs @ abs_x).ravel() + np.abs(q) + np.asarray(A_abs.T @ abs_z).ravel(),
        )
        eta_d_vec = np.abs(r_d_vec) / d_comp_denom
        worst_dual_col = int(np.argmax(eta_d_vec))
        eta_d = float(eta_d_vec[worst_dual_col])
    else:
        worst_dual_col = -1
        eta_d = 0.0

    # Strict mutually exclusive priority verdict (CERT_DEFINITION.md v0.11.0):
    # Priority 1: Non-finite already returned FAIL; PrimalInfeasible/DualInfeasible already routed above.
    # Priority 2: Variable scale exceeds audit ceiling -> LARGE_SCALE_UNVERIFIED.
    # Priority 3: Solved + max_rel <= tol_pass + raw cone viol <= tol_pass -> PASS.
    # Priority 4: Solved/AlmostSolved + reduced residual & raw cone viol <= tol_reduced -> REDUCED.
    # Priority 5: Everything else -> FAIL (with explicit reason).
    cone_raw_max = max(cone_p_raw, cone_d_raw)
    if x_inf >= x_bound_limit:
        verdict, reason = "LARGE_SCALE_UNVERIFIED", "x_inf_exceeds_audit_ceiling"
    elif status == "Solved" and max_rel <= tol_pass and cone_raw_max <= tol_pass:
        verdict, reason = "PASS", "kkt_and_cone_certified"
    elif (
        status in ("Solved", "AlmostSolved")
        and cone_raw_max <= tol_reduced
        and ((status == "Solved" and max_rel <= tol_reduced) or (status == "AlmostSolved" and max_rel <= 1e-3))
    ):
        verdict, reason = "REDUCED", "reduced_tolerance_bounded"
    else:
        if status not in ("Solved", "AlmostSolved"):
            reason = f"solver_status_{status}"
        elif cone_raw_max > tol_reduced:
            reason = "cone_violation_exceeded"
        else:
            reason = "residual_exceeded"
        verdict = "FAIL"

    valid_bounded = bool(status == "Solved" and x_inf < x_bound_limit and cone_raw_max <= tol_pass)
    kkt_pass = verdict == "PASS"
    dimacs_1e6_pass = bool(valid_bounded and math.isfinite(dimacs_rel) and dimacs_rel <= tol_pass)
    dimacs_1e8_pass = bool(valid_bounded and math.isfinite(dimacs_rel) and dimacs_rel <= 1e-8)
    both_pass = bool(kkt_pass and dimacs_1e6_pass)
    componentwise_1e6_pass = bool(
        valid_bounded and math.isfinite(eta_p) and math.isfinite(eta_d) and max(eta_p, eta_d) <= tol_pass
    )
    strict_pass = bool(both_pass and componentwise_1e6_pass)

    return {
        "verdict": verdict,
        "reason": reason,
        "kkt_pass": kkt_pass,
        "dimacs_1e6_pass": dimacs_1e6_pass,
        "dimacs_1e8_pass": dimacs_1e8_pass,
        "both_pass": both_pass,
        "componentwise_1e6_pass": componentwise_1e6_pass,
        "strict_pass": strict_pass,
        "primal_obj": p_obj,
        "dual_obj": d_obj,
        "x_inf": x_inf,
        "z_inf": z_inf,
        "r_p_raw": r_p_raw,
        "r_d_raw": r_d_raw,
        "gap_raw": gap_raw,
        "comp_raw": comp_raw,
        "cone_p_raw": cone_p_raw,
        "cone_d_raw": cone_d_raw,
        "r_p_rel": r_p_rel,
        "r_d_rel": r_d_rel,
        "gap_rel": gap_rel,
        "comp_rel": comp_rel,
        "cone_p_rel": cone_p_rel,
        "cone_d_rel": cone_d_rel,
        "eta_p": eta_p,
        "eta_d": eta_d,
        "worst_primal_row": worst_primal_row,
        "worst_dual_col": worst_dual_col,
        "max_rel": max_rel,
        "dimacs_rel": dimacs_rel,
    }


def main() -> int:
    if len(sys.argv) != 3:
        print("Usage: external_kkt_verifier.py <problem.mps|.qps|.dat-s> <solution.json>", file=sys.stderr)
        return 2
    prob_path, sol_path = sys.argv[1], sys.argv[2]
    if prob_path.endswith(".dat-s"):
        prob = parse_sdpa_external(prob_path)
    else:
        prob = parse_mps_external(prob_path)
    sol = json.loads(Path(sol_path).read_text(encoding="utf-8"))
    rep = verify_external(
        prob["P_sym"],
        prob["q"],
        prob["A"],
        prob["b"],
        prob["cones"],
        sol["x"],
        sol["s"],
        sol["z"],
        sol["status"],
    )
    print(json.dumps(rep, indent=2))
    return 0 if rep["verdict"] == "PASS" else 1


if __name__ == "__main__":
    sys.exit(main())
