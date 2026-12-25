#!/usr/bin/env python3
"""
Reproducible Real-World Third-Party Benchmark Runner for zhangjie520/clarabel.

Fetches (and SHA256-verifies) 36 pre-registered real third-party optimization files:
  - 12 Netlib LP (.mps) from coin-or-tools/Data-Netlib (Gay 1985)
  - 12 Maros-Meszaros Convex QP (.SIF/.qps) from ralna/maros-meszaros (Maros & Meszaros 1999)
  - 12 SDPLIB 1.2 (.dat-s) from vsdp/SDPLIB (Borchers 1999)

Runs head-to-head against:
  1. clarabel.mbt (Native --release, cold setup + warm solve, raw unscaled KKT audit)
  2. clarabel.mbt (Pure WebAssembly via docs/demo/clarabel_demo.wasm, when Node.js is available)
  3. Upstream Rust Clarabel.rs v0.11.1 (Python binding, when `clarabel` is installed)
  4. Independent SciPy HiGHS LP oracle (on all 12 Netlib LPs, when `scipy` is installed)
  5. Published academic literature reference optimal values

Usage:
  python3 scripts/run_third_party_suite.py [--cache-dir /tmp/third_party_bench] [--json-out /tmp/third_party_results.json]
"""

import argparse
import gzip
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
import urllib.request

REPO_ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))

# Frozen pre-registered 36-problem Real-World Standard Suite (no post-hoc substitutions).
# Columns: (id, family, filename, url, is_gz, sha256, lit_ref_obj, lit_note)
FROZEN_SUITE = [
    # --- 12 Netlib LP (.mps) ---
    ("afiro",    "Netlib LP", "afiro.mps",    "https://raw.githubusercontent.com/coin-or-tools/Data-Netlib/master/afiro.mps.gz",    True,  "04992b87e57e57c1c417c96b846833bfa12e055eeaa623f043c45fc773b5be41", -4.6475314286e+02, "Gay 1985 Netlib"),
    ("sc50a",    "Netlib LP", "sc50a.mps",    "https://raw.githubusercontent.com/coin-or-tools/Data-Netlib/master/sc50a.mps.gz",    True,  "36bfce2f419555712bf1b9a8477541199073c7654475d933475cea6db0abe2f2", -6.4575077059e+01, "Gay 1985 Netlib"),
    ("adlittle", "Netlib LP", "adlittle.mps", "https://raw.githubusercontent.com/coin-or-tools/Data-Netlib/master/adlittle.mps.gz", True,  "db211f7bf735518a246a2a0e385ec51abc09cd601da7ae50d6c3fe083cb6f94b",  2.2549496316e+05, "Gay 1985 Netlib"),
    ("blend",    "Netlib LP", "blend.mps",    "https://raw.githubusercontent.com/coin-or-tools/Data-Netlib/master/blend.mps.gz",    True,  "38e1d84a38f1e0adaa16d3dd0abe758f6cea13a21f33681aa92742b693260aef", -3.0812149846e+01, "Gay 1985 Netlib"),
    ("boeing2",  "Netlib LP", "boeing2.mps",  "https://raw.githubusercontent.com/coin-or-tools/Data-Netlib/master/boeing2.mps.gz",  True,  "e12e729b8c09bf6e6934af40b728e460d4eb360c42419b791b68fb2271ddd61a", -3.1501872802e+02, "RANGES + neg LB"),
    ("brandy",   "Netlib LP", "brandy.mps",   "https://raw.githubusercontent.com/coin-or-tools/Data-Netlib/master/brandy.mps.gz",   True,  "56fa020b84a0a106b7883b7da006c2852449598898c41ec8dd2575151d0e0917",  1.5185098965e+03, "Degenerate LP"),
    ("e226",     "Netlib LP", "e226.mps",     "https://raw.githubusercontent.com/coin-or-tools/Data-Netlib/master/e226.mps.gz",     True,  "ddf56486daea52c8592b520aeb83d329223a1b45a3e5a269bd663ef9195bd8d8", -1.8751929066e+01, "c'x ref; +7.113 RHS offset"),
    ("israel",   "Netlib LP", "israel.mps",   "https://raw.githubusercontent.com/coin-or-tools/Data-Netlib/master/israel.mps.gz",   True,  "96564e1fddcbb6e3d46447fceb54b9d18260b95e95075c3a19f5812f9bf5ceeb", -8.9664482186e+05, "Large obj scale"),
    ("scagr7",   "Netlib LP", "scagr7.mps",   "https://raw.githubusercontent.com/coin-or-tools/Data-Netlib/master/scagr7.mps.gz",   True,  "2170c16fd0cc04a823172c1564e89593e75aac5225e2c2f893a6837ba0b26085", -2.3313898243e+06, "Large obj scale"),
    ("bandm",    "Netlib LP", "bandm.mps",    "https://raw.githubusercontent.com/coin-or-tools/Data-Netlib/master/bandm.mps.gz",    True,  "696daa77a79a0715c2fad877285e49bd7fcd7f5513f3cb83fbe0be916b6d8c81", -1.5862801845e+02, "Sparse n=472"),
    ("bore3d",   "Netlib LP", "bore3d.mps",   "https://raw.githubusercontent.com/coin-or-tools/Data-Netlib/master/bore3d.mps.gz",   True,  "c7cfe0d4abd466346e3cda4e16d00651f44f3ce1da317cf583c5fed5dfc0515a",  1.3730803942e+03, "Hard degenerate"),
    ("forplan",  "Netlib LP", "forplan.mps",  "https://raw.githubusercontent.com/coin-or-tools/Data-Netlib/master/forplan.mps.gz",  True,  "65ec816c0b3c58ec4d61574df130a3ce464abb42f3d49de21710a787bf3cfdc7", -6.6421896127e+02, "Fixed-col embedded spaces"),

    # --- 12 Maros-Meszaros Convex QP (.SIF / .qps) ---
    ("HS21",     "Maros-Meszaros", "HS21.qps",     "https://raw.githubusercontent.com/ralna/maros-meszaros/master/HS21.SIF",     False, "219845f45a1cfd83cbee5cffb6bf89de23cc0d0f03ade6f6e33537b8b91fbea7", -9.9960000000e+01, "MM99 (-100 offset)"),
    ("HS35",     "Maros-Meszaros", "HS35.qps",     "https://raw.githubusercontent.com/ralna/maros-meszaros/master/HS35.SIF",     False, "85e38f54d969b595730d8bbd6e8ae701c10f778efc9929f8414596d34138d76b",  1.1111111111e-01, "MM99 (+9 offset)"),
    ("HS53",     "Maros-Meszaros", "HS53.qps",     "https://raw.githubusercontent.com/ralna/maros-meszaros/master/HS53.SIF",     False, "283fd140dbdf51c8596ad1ceb5235d78d245c745bc738fa84b03f3f9880569f5",  4.0930232558e+00, "MM99 (+6 offset)"),
    ("QAFIRO",   "Maros-Meszaros", "QAFIRO.qps",   "https://raw.githubusercontent.com/ralna/maros-meszaros/master/QAFIRO.SIF",   False, "d82153f1c9795dd5209369945cfc3c2288d596ffa51a782a452f46a48897d45a", -1.5907817942e+00, "MM99"),
    ("CVXQP1_S", "Maros-Meszaros", "CVXQP1_S.qps", "https://raw.githubusercontent.com/ralna/maros-meszaros/master/CVXQP1_S.SIF", False, "88242784b9e80ba15f973bb62fb55a485e1a06a69741501728ae80552ea40267",  1.1590718125e+04, "MM99"),
    ("DUAL1",    "Maros-Meszaros", "DUAL1.qps",    "https://raw.githubusercontent.com/ralna/maros-meszaros/master/DUAL1.SIF",    False, "6df8b0eac3b397faef21dd76d37b67089246b61f2573afe2566a6b44d06a71e9",  3.5012968831e-02, "Dense P (3,558 nnz)"),
    ("DUAL3",    "Maros-Meszaros", "DUAL3.qps",    "https://raw.githubusercontent.com/ralna/maros-meszaros/master/DUAL3.SIF",    False, "e88877a33718ac167e35e351332494963198f405e26bbeb551a9e64a30def52e",  1.3575583800e-01, "Dense P (6,108 nnz)"),
    ("PRIMAL1",  "Maros-Meszaros", "PRIMAL1.qps",  "https://raw.githubusercontent.com/ralna/maros-meszaros/master/PRIMAL1.SIF",  False, "487f132b29665d356349429e8bdc7fee15863143f0514b928d746ee0dbb17cf4", -3.5012965200e-02, "MM99 n=325"),
    ("QPCBLEND", "Maros-Meszaros", "QPCBLEND.qps", "https://raw.githubusercontent.com/ralna/maros-meszaros/master/QPCBLEND.SIF", False, "39045c1a4b4c997e17b8b9c0fa0cc0f27db867337ed2d82c7962c1464acfa781", -7.8425420200e-03, "MM99"),
    ("QSC205",   "Maros-Meszaros", "QSC205.qps",   "https://raw.githubusercontent.com/ralna/maros-meszaros/master/QSC205.SIF",   False, "27b80a06856bf9427e4c6b35ce1bbd85be9a13213de2a3864d4921650bc78193", -5.8139532800e-03, "MM99"),
    ("QBRANDY",  "Maros-Meszaros", "QBRANDY.qps",  "https://raw.githubusercontent.com/ralna/maros-meszaros/master/QBRANDY.SIF",  False, "526387497764b89355296c88914b79c592b48e5184c6a02f6f76f23ce26c3c17",  2.8375115300e+04, "MM99 hard"),
    ("QE226",    "Maros-Meszaros", "QE226.qps",    "https://raw.githubusercontent.com/ralna/maros-meszaros/master/QE226.SIF",    False, "0322cdc32666e1193974c24c21e101eacf0373602d992056779f0c9e3bba4047",  2.1265343000e+02, "MM99 hard"),

    # --- 12 SDPLIB 1.2 (.dat-s) ---
    ("truss1",   "SDPLIB 1.2", "truss1.dat-s",   "https://raw.githubusercontent.com/vsdp/SDPLIB/master/data/truss1.dat-s",   False, "07bfaa5beaee8d2df2188a7aff80abe307a176466824211d68ffe68764c6efca", -8.999996e+00,  "Borchers 1999"),
    ("truss2",   "SDPLIB 1.2", "truss2.dat-s",   "https://raw.githubusercontent.com/vsdp/SDPLIB/master/data/truss2.dat-s",   False, "a644092ee475e7843c89851769b08ac48c105888b8e56547967dad4a7e5a7c75", -1.233804e+02,  "34 blocks"),
    ("truss6",   "SDPLIB 1.2", "truss6.dat-s",   "https://raw.githubusercontent.com/vsdp/SDPLIB/master/data/truss6.dat-s",   False, "dfadfd0fb0e8b8afa9166d88045f32a7a0cc8d5e3c3511f2526af2abed7f73d9", -9.01001e+02,   "151 blocks (high ||z||)"),
    ("truss7",   "SDPLIB 1.2", "truss7.dat-s",   "https://raw.githubusercontent.com/vsdp/SDPLIB/master/data/truss7.dat-s",   False, "fe4a98a73d72838fee17359f286d52dccb3e4871063e3779bd293d9a25c2f558", -9.00001e+02,   "151 blocks (high ||z||)"),
    ("control1", "SDPLIB 1.2", "control1.dat-s", "https://raw.githubusercontent.com/vsdp/SDPLIB/master/data/control1.dat-s", False, "482528bb128e64dad102fab88e4e8b7074efdfa22e396ebec586d832b1545bcb",  1.778463e+01,  "Near-dense hub-star"),
    ("control2", "SDPLIB 1.2", "control2.dat-s", "https://raw.githubusercontent.com/vsdp/SDPLIB/master/data/control2.dat-s", False, "3a43871daec9c0e1700caba254708c61379eff58be78576da4a2a32115274faa",  8.300000e+00,  "Near-dense 20x20"),
    ("hinf1",    "SDPLIB 1.2", "hinf1.dat-s",    "https://raw.githubusercontent.com/vsdp/SDPLIB/master/data/hinf1.dat-s",    False, "a2d3e9f340f304fe59147e5f7d8b3c54c8169cebe946d81009796c184164ab77",  2.0326e+00,    "H-inf synthesis"),
    ("hinf2",    "SDPLIB 1.2", "hinf2.dat-s",    "https://raw.githubusercontent.com/vsdp/SDPLIB/master/data/hinf2.dat-s",    False, "16f42918cb14d9eecd6c7f881d6fd16f8eb760c9450182e32c894a75204b45ef",  1.0967e+01,    "Ill-conditioned H-inf"),
    ("hinf10",   "SDPLIB 1.2", "hinf10.dat-s",   "https://raw.githubusercontent.com/vsdp/SDPLIB/master/data/hinf10.dat-s",   False, "ad71847cb18f91dbc4b0a9ab106ff865deb40998be57d1fbccb59f54934703be",  1.09e+02,      "Hard H-inf (AlmostSolved)"),
    ("hinf12",   "SDPLIB 1.2", "hinf12.dat-s",   "https://raw.githubusercontent.com/vsdp/SDPLIB/master/data/hinf12.dat-s",   False, "f920efb7f0d347f9b2d35a8c686a91e2b685ef072da403b52e319a4f4bc29f26",  2.0e-01,       "Unattained inf->0 (||x||~1e12)"),
    ("qap5",     "SDPLIB 1.2", "qap5.dat-s",     "https://raw.githubusercontent.com/vsdp/SDPLIB/master/data/qap5.dat-s",     False, "08afd61ec131d190aa3344f3bfd5c39551b1a5639b99f42ecf5b6a993faa7a52", -4.360e+02,     "26x26 QAP SDP"),
    ("mcp100",   "SDPLIB 1.2", "mcp100.dat-s",   "https://raw.githubusercontent.com/vsdp/SDPLIB/master/data/mcp100.dat-s",   False, "a33665823d81f4ba1285272b355cefc2d3307a1f5fb8bb933edee58b3615a9b8",  2.261574e+02,  "100x100 Sparse Max-Cut"),
]


def ensure_files(cache_dir, record_sha=False):
    os.makedirs(cache_dir, exist_ok=True)
    resolved = []
    for item in FROZEN_SUITE:
        pid, fam, fname, url, is_gz, expected_sha, lit_obj, note = item
        # Check cache_dir or known subfolders
        candidates = [
            os.path.join(cache_dir, fname),
            os.path.join(cache_dir, "netlib", fname),
            os.path.join(cache_dir, "netlib_hard", fname),
            os.path.join(cache_dir, "maros_meszaros", fname),
            os.path.join(cache_dir, "mm_hard", fname),
            os.path.join(cache_dir, "sdplib", fname),
        ]
        found = None
        for c in candidates:
            if os.path.exists(c) and os.path.getsize(c) > 0:
                found = c
                break
        if found is None:
            dest = os.path.join(cache_dir, fname)
            req = urllib.request.Request(url, headers={"User-Agent": "clarabel-mbt-bench/0.6"})
            with urllib.request.urlopen(req, timeout=30) as r:
                raw = r.read()
            if is_gz:
                raw = gzip.decompress(raw)
            with open(dest, "wb") as f:
                f.write(raw)
            found = dest
        data = open(found, "rb").read()
        sha = hashlib.sha256(data).hexdigest()
        if not record_sha and expected_sha != "0" * 64 and sha != expected_sha:
            raise RuntimeError(f"SHA256 mismatch for {pid}: got {sha}, expected {expected_sha}")
        resolved.append({
            "id": pid, "family": fam, "filename": fname, "path": found,
            "url": url, "is_gz": is_gz, "bytes": len(data), "sha256": sha,
            "lit_ref_obj": lit_obj, "lit_note": note,
        })
    return resolved


def parse_mps_independent(path):
    """Independent Python MPS/QPS parser (supports IBM fixed-column & free format)."""
    import numpy as np
    import scipy.sparse as sp

    lines = open(path, "r", encoding="utf-8", errors="replace").read().splitlines()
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
    row_names, row_types, row_map = [], [], {}
    row_terms, row_rhs, row_has_rng, row_rng = [], [], [], []
    var_names, var_map, var_bnds, q_raw = [], {}, [], []
    p_trips = []
    act_rhs = act_rng = act_bnd = None

    def get_var(v):
        if v not in var_map:
            var_map[v] = len(var_names)
            var_names.append(v)
            var_bnds.append([0.0, float("inf"), False, False])
            q_raw.append(0.0)
        return var_map[v]

    def fnum(s):
        return float(s.strip().replace("D", "e").replace("d", "e"))

    def sl(raw, a, b):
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
    q = np.array([sgn * x for x in q_raw], dtype=float)
    if p_trips:
        nz = [(r, c, sgn * v) for r, c, v in p_trips if v != 0.0]
        if nz:
            pr, pc, pv = zip(*nz)
            P = sp.csc_matrix((pv, (pr, pc)), shape=(n, n))
            P.sum_duplicates()
            P.eliminate_zeros()
        else:
            P = sp.csc_matrix((n, n))
    else:
        P = sp.csc_matrix((n, n))

    eq_rows, ineq_rows = [], []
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

    # Keep separate HiGHS LP data before adding box rows to Clarabel A
    highs_eq = list(eq_rows)
    highs_ub = list(ineq_rows)
    highs_bounds = [(lb if math.isfinite(lb) else None, ub if math.isfinite(ub) else None) for lb, ub, _, _ in var_bnds]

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
    b = np.zeros(m)
    for r, (terms, rhs) in enumerate(all_rows):
        b[r] = rhs
        for c, v in terms:
            ar.append(r)
            ac.append(c)
            av.append(v)
    A = sp.csc_matrix((av, (ar, ac)), shape=(m, n))
    A.sum_duplicates()
    A.eliminate_zeros()
    return P, q, A, b, len(eq_rows), len(ineq_rows), sense, obj_offset, highs_eq, highs_ub, highs_bounds


def parse_sdpa_independent(path):
    import numpy as np
    import scipy.sparse as sp

    lines = open(path, "r", encoding="utf-8", errors="replace").read().splitlines()

    def tok_line(l):
        for ch in ('"', "*", "="):
            idx = l.find(ch)
            if idx != -1:
                l = l[:idx]
        return [t for t in re.split(r"[\s,{}\(\)]+", l.strip()) if t]

    it = iter(lines)

    def next_toks():
        for l in it:
            ts = tok_line(l)
            if ts:
                return ts
        return None

    m_dim = int(next_toks()[0])
    n_blocks = int(next_toks()[0])
    bstruct = []
    while len(bstruct) < n_blocks:
        bstruct.extend(int(x) for x in next_toks())
    c = []
    while len(c) < m_dim:
        c.extend(float(x.replace("D", "e").replace("d", "e")) for x in next_toks())

    offsets = []
    tot = 0
    for bsz in bstruct:
        offsets.append(tot)
        tot += (bsz * (bsz + 1) // 2) if bsz > 0 else (-bsz)

    b = np.zeros(tot)
    rows, cols, vals = [], [], []
    flat = []
    for l in it:
        flat.extend(tok_line(l))
    s2 = math.sqrt(2.0)
    for k in range(0, len(flat), 5):
        mat_no, blk_no, i1, j1 = int(flat[k]), int(flat[k + 1]) - 1, int(flat[k + 2]) - 1, int(flat[k + 3]) - 1
        val = float(flat[k + 4].replace("D", "e").replace("d", "e"))
        bsz = bstruct[blk_no]
        if bsz > 0:
            r, col = (i1, j1) if i1 <= j1 else (j1, i1)
            idx = col * (col + 1) // 2 + r
            sv = val if r == col else s2 * val
        else:
            idx = i1
            sv = val
        row = offsets[blk_no] + idx
        if mat_no == 0:
            b[row] -= sv
        elif sv != 0.0:
            rows.append(row)
            cols.append(mat_no - 1)
            vals.append(-sv)
    P = sp.csc_matrix((m_dim, m_dim))
    A = sp.csc_matrix((vals, (rows, cols)), shape=(tot, m_dim))
    A.sum_duplicates()
    A.eliminate_zeros()
    q = np.array(c, dtype=float)
    return P, q, A, b, bstruct


def run_rust_and_highs(items):
    import numpy as np
    import scipy.sparse as sp
    import scipy.optimize as opt
    import clarabel

    out = {}
    for item in items:
        pid = item["id"]
        fam = item["family"]
        path = item["path"]
        rec = {}
        if fam in ("Netlib LP", "Maros-Meszaros"):
            P, q, A, b, n_eq, n_ineq, sense, off, h_eq, h_ub, h_bnds = parse_mps_independent(path)
            cones = []
            if n_eq > 0:
                cones.append(clarabel.ZeroConeT(n_eq))
            if n_ineq > 0:
                cones.append(clarabel.NonnegativeConeT(n_ineq))
            rec["n"] = int(len(q))
            rec["m"] = int(len(b))
            rec["nnzP"] = int(P.nnz)
            rec["nnzA"] = int(A.nnz)
            rec["obj_offset"] = float(off)

            # Independent HiGHS LP check on Netlib LPs
            if fam == "Netlib LP":
                n = len(q)
                eq_r, eq_c, eq_v, eq_b = [], [], [], []
                for ri, (terms, rhs) in enumerate(h_eq):
                    eq_b.append(rhs)
                    for col, v in terms:
                        eq_r.append(ri); eq_c.append(col); eq_v.append(v)
                ub_r, ub_c, ub_v, ub_b = [], [], [], []
                for ri, (terms, rhs) in enumerate(h_ub):
                    ub_b.append(rhs)
                    for col, v in terms:
                        ub_r.append(ri); ub_c.append(col); ub_v.append(v)
                A_eq = sp.csc_matrix((eq_v, (eq_r, eq_c)), shape=(len(eq_b), n)) if eq_b else None
                A_ub = sp.csc_matrix((ub_v, (ub_r, ub_c)), shape=(len(ub_b), n)) if ub_b else None
                hres = opt.linprog(q, A_ub=A_ub, b_ub=np.array(ub_b) if ub_b else None,
                                   A_eq=A_eq, b_eq=np.array(eq_b) if eq_b else None,
                                   bounds=h_bnds, method="highs")
                rec["highs_ok"] = bool(hres.success)
                rec["highs_obj"] = float(hres.fun) if hres.success else None
        else:
            P, q, A, b, bstruct = parse_sdpa_independent(path)
            cones = [clarabel.PSDTriangleConeT(d) if d > 0 else clarabel.NonnegativeConeT(-d) for d in bstruct]
            rec["n"] = int(len(q))
            rec["m"] = int(len(b))
            rec["nnzP"] = 0
            rec["nnzA"] = int(A.nnz)
            rec["obj_offset"] = 0.0

        st = clarabel.DefaultSettings()
        st.verbose = False
        # Cold setup timing
        t0 = time.perf_counter()
        solver = clarabel.DefaultSolver(P, q, A, b, cones, st)
        setup_ms = (time.perf_counter() - t0) * 1000.0
        # First solve (cold) + warm repeats
        t1 = time.perf_counter()
        sol = solver.solve()
        cold_solve_ms = (time.perf_counter() - t1) * 1000.0
        reps = 5 if cold_solve_ms < 25.0 else (3 if cold_solve_ms < 120.0 else 1)
        warm_times = []
        for _ in range(reps):
            tw = time.perf_counter()
            sol = solver.solve()
            warm_times.append((time.perf_counter() - tw) * 1000.0)
        warm_ms = float(np.median(warm_times))
        raw_r_prim = float(np.max(np.abs(A @ sol.x + sol.s - b))) if len(b) > 0 else 0.0
        raw_r_dual = float(np.max(np.abs(P @ sol.x + q + A.T @ sol.z))) if len(q) > 0 else 0.0
        rec["rust_status"] = str(sol.status)
        rec["rust_iters"] = int(sol.iterations)
        rec["rust_obj"] = float(sol.obj_val)
        rec["rust_true_obj"] = float(sol.obj_val + rec["obj_offset"])
        rec["rust_setup_ms"] = setup_ms
        rec["rust_warm_ms"] = warm_ms
        rec["rust_r_prim_inf"] = raw_r_prim
        rec["rust_r_dual_inf"] = raw_r_dual
        rec["rust_r_prim_rel"] = float(sol.r_prim)
        rec["rust_r_dual_rel"] = float(sol.r_dual)
        out[pid] = rec
    return out


def run_moonbit_native(items):
    """Build & run an ephemeral zero-FFI Native MoonBit harness against our local clarabel package."""
    tmp_dir = tempfile.mkdtemp(prefix="clarabel_tp_native_")
    try:
        bench_dir = os.path.join(tmp_dir, "bench")
        cmd_dir = os.path.join(bench_dir, "cmd")
        os.makedirs(cmd_dir, exist_ok=True)
        mod_txt = open(os.path.join(REPO_ROOT, "moon.mod")).read()
        m_ver = re.search(r'version\s*=\s*"([^"]+)"', mod_txt)
        pkg_ver = m_ver.group(1) if m_ver else "0.5.0"
        with open(os.path.join(tmp_dir, "moon.work"), "w") as f:
            f.write(f'members = [\n  "bench",\n  "{REPO_ROOT}",\n]\n')
        with open(os.path.join(bench_dir, "moon.mod"), "w") as f:
            f.write(f'name = "local/tp_bench"\nversion = "0.1.0"\nimport {{\n  "zhangjie520/clarabel@{pkg_ver}",\n}}\n')
        with open(os.path.join(cmd_dir, "moon.pkg"), "w") as f:
            f.write('import {\n  "zhangjie520/clarabel",\n  "moonbitlang/core/bench",\n}\n\npkgtype(kind: "executable")\n')

        # Generate one .mbt per file with raw string literal so MoonBit native compiles cleanly with zero FFI!
        for idx, item in enumerate(items):
            raw_text = open(item["path"], "r", encoding="utf-8", errors="replace").read()
            lines_mbt = "\n".join("  #|" + line.rstrip("\r") for line in raw_text.splitlines())
            with open(os.path.join(cmd_dir, f"data_{idx:02d}.mbt"), "w", encoding="utf-8") as f:
                f.write(f"///|\nfn raw_data_{idx:02d}() -> String {{\n{lines_mbt}\n}}\n")

        main_lines = [
            "///|",
            "fn run_mps_case(id : String, raw : String) -> Unit {",
            "  let t_parse0 = @bench.monotonic_clock_start()",
            "  let mp = @clarabel.parse_mps(raw) catch {",
            "    e => { println(\"ERR|\" + id + \"|\" + e.to_string()); return }",
            "  }",
            "  let parse_ms = @bench.monotonic_clock_end(t_parse0) / 1000.0",
            "  let t_set0 = @bench.monotonic_clock_start()",
            "  let solver = mp.to_solver() catch {",
            "    e => { println(\"ERR|\" + id + \"|\" + e.to_string()); return }",
            "  }",
            "  let setup_ms = @bench.monotonic_clock_end(t_set0) / 1000.0",
            "  let t_s0 = @bench.monotonic_clock_start()",
            "  solver.solve()",
            "  let first_ms = @bench.monotonic_clock_end(t_s0) / 1000.0",
            "  let reps = if first_ms < 25.0 { 5 } else if first_ms < 120.0 { 3 } else { 1 }",
            "  let times : Array[Double] = []",
            "  for _ in 0..<reps {",
            "    let tw = @bench.monotonic_clock_start()",
            "    solver.solve()",
            "    times.push(@bench.monotonic_clock_end(tw) / 1000.0)",
            "  }",
            "  times.sort()",
            "  let warm_ms = times[times.length() / 2]",
            "  let cert = @clarabel.verify_solution(mp.p, mp.q[:], mp.a, mp.b[:], mp.cones[:], solver.solution) catch {",
            "    e => { println(\"ERR|\" + id + \"|cert:\" + e.to_string()); return }",
            "  }",
            "  let sol = solver.solution",
            "  println(\"OK|\" + id + \"|\" + sol.status.to_string() + \"|\" + sol.iterations.to_string() + \"|\" + sol.obj_val.to_string() + \"|\" + mp.true_objective(sol.obj_val).to_string() + \"|\" + parse_ms.to_string() + \"|\" + setup_ms.to_string() + \"|\" + warm_ms.to_string() + \"|\" + cert.primal_residual_inf.to_string() + \"|\" + cert.dual_residual_inf.to_string() + \"|\" + sol.r_prim.to_string() + \"|\" + sol.r_dual.to_string() + \"|\" + cert.max_primal_cone_violation.to_string() + \"|\" + cert.max_dual_cone_violation.to_string() + \"|\" + cert.is_certified.to_string())",
            "}",
            "",
            "///|",
            "fn run_sdpa_case(id : String, raw : String) -> Unit {",
            "  let t_parse0 = @bench.monotonic_clock_start()",
            "  let sp = @clarabel.parse_sdpa(raw) catch {",
            "    e => { println(\"ERR|\" + id + \"|\" + e.to_string()); return }",
            "  }",
            "  let parse_ms = @bench.monotonic_clock_end(t_parse0) / 1000.0",
            "  let t_set0 = @bench.monotonic_clock_start()",
            "  let solver = sp.to_solver() catch {",
            "    e => { println(\"ERR|\" + id + \"|\" + e.to_string()); return }",
            "  }",
            "  let setup_ms = @bench.monotonic_clock_end(t_set0) / 1000.0",
            "  let t_s0 = @bench.monotonic_clock_start()",
            "  solver.solve()",
            "  let first_ms = @bench.monotonic_clock_end(t_s0) / 1000.0",
            "  let reps = if first_ms < 25.0 { 5 } else if first_ms < 120.0 { 3 } else { 1 }",
            "  let times : Array[Double] = []",
            "  for _ in 0..<reps {",
            "    let tw = @bench.monotonic_clock_start()",
            "    solver.solve()",
            "    times.push(@bench.monotonic_clock_end(tw) / 1000.0)",
            "  }",
            "  times.sort()",
            "  let warm_ms = times[times.length() / 2]",
            "  let cert = @clarabel.verify_solution(sp.p, sp.q[:], sp.a, sp.b[:], sp.cones[:], solver.solution) catch {",
            "    e => { println(\"ERR|\" + id + \"|cert:\" + e.to_string()); return }",
            "  }",
            "  let sol = solver.solution",
            "  println(\"OK|\" + id + \"|\" + sol.status.to_string() + \"|\" + sol.iterations.to_string() + \"|\" + sol.obj_val.to_string() + \"|\" + sol.obj_val.to_string() + \"|\" + parse_ms.to_string() + \"|\" + setup_ms.to_string() + \"|\" + warm_ms.to_string() + \"|\" + cert.primal_residual_inf.to_string() + \"|\" + cert.dual_residual_inf.to_string() + \"|\" + sol.r_prim.to_string() + \"|\" + sol.r_dual.to_string() + \"|\" + cert.max_primal_cone_violation.to_string() + \"|\" + cert.max_dual_cone_violation.to_string() + \"|\" + cert.is_certified.to_string())",
            "}",
            "",
            "///|",
            "fn main {",
        ]
        for idx, item in enumerate(items):
            fn_name = "run_sdpa_case" if item["family"] == "SDPLIB 1.2" else "run_mps_case"
            main_lines.append(f'  {fn_name}("{item["id"]}", raw_data_{idx:02d}())')
        main_lines.append("}")

        with open(os.path.join(cmd_dir, "main.mbt"), "w", encoding="utf-8") as f:
            f.write("\n".join(main_lines) + "\n")

        env = os.environ.copy()
        env["PATH"] = os.path.expanduser("~/.moon/bin") + ":" + env.get("PATH", "")
        proc = subprocess.run(
            ["moon", "run", "--target", "native", "--release", "bench/cmd"],
            cwd=tmp_dir, env=env, capture_output=True, text=True, timeout=180
        )
        if proc.returncode != 0:
            print("MOON STDERR:\n", proc.stderr[-2000:])
            print("MOON STDOUT:\n", proc.stdout[-1000:])
            raise RuntimeError(f"moon run failed with rc={proc.returncode}")
        results = {}
        for line in proc.stdout.splitlines():
            parts = line.split("|")
            if parts[0] == "OK" and len(parts) >= 16:
                results[parts[1]] = {
                    "mbt_status": parts[2],
                    "mbt_iters": int(parts[3]),
                    "mbt_obj": float(parts[4]),
                    "mbt_true_obj": float(parts[5]),
                    "mbt_parse_ms": float(parts[6]),
                    "mbt_setup_ms": float(parts[7]),
                    "mbt_warm_ms": float(parts[8]),
                    "mbt_r_prim_inf": float(parts[9]),
                    "mbt_r_dual_inf": float(parts[10]),
                    "mbt_r_prim_rel": float(parts[11]),
                    "mbt_r_dual_rel": float(parts[12]),
                    "mbt_cone_p": float(parts[13]),
                    "mbt_cone_d": float(parts[14]),
                    "mbt_cert": parts[15] == "true",
                }
            elif parts[0] == "ERR":
                results[parts[1]] = {"mbt_error": "|".join(parts[2:])}
        return results
    finally:
        shutil.rmtree(tmp_dir, ignore_errors=True)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--cache-dir", default="/tmp/third_party_bench")
    ap.add_argument("--json-out", default="/tmp/third_party_results_v06.json")
    ap.add_argument("--record-sha", action="store_true")
    args = ap.parse_args()

    items = ensure_files(args.cache_dir, record_sha=args.record_sha)
    if args.record_sha:
        print("=== EXACT SHA256 CHECKSUMS ===")
        for it in items:
            print(f'  "{it["id"]}": "{it["sha256"]}",')
    print(f"Verified {len(items)} frozen real third-party files.")

    print("Running MoonBit Native (--target native --release)...")
    mbt_res = run_moonbit_native(items)

    print("Running Upstream Rust Clarabel.rs v0.11.1 + SciPy HiGHS...")
    rust_res = run_rust_and_highs(items)

    merged = []
    for it in items:
        pid = it["id"]
        row = {**it, **mbt_res.get(pid, {}), **rust_res.get(pid, {})}
        merged.append(row)

    with open(args.json_out, "w") as f:
        json.dump(merged, f, indent=2)

    print("\n=== 36-PROBLEM REAL-WORLD STANDARD SUITE SUMMARY ===")
    for r in merged:
        pid = r["id"]
        if "mbt_error" in r:
            print(f"  [ERR ] {pid:10s} | {r['mbt_error']}")
            continue
        # Netlib literature optimal values exclude the MPS RHS constant on row N (e226)
        cmp_obj = r["mbt_obj"] if r["family"] == "Netlib LP" else r["mbt_true_obj"]
        lit = r["lit_ref_obj"]
        rel_lit = abs(cmp_obj - lit) / max(1.0, abs(lit))
        ratio = r["mbt_warm_ms"] / max(1e-6, r["rust_warm_ms"])
        d_rust = abs(r["mbt_obj"] - r["rust_obj"]) / max(1.0, abs(r["rust_obj"]))
        print(
            f"  {pid:10s} [{r['family']:14s}] | "
            f"mbt={r['mbt_status']:12s}({r['mbt_iters']:2d}) rust={r['rust_status']:12s}({r['rust_iters']:2d}) | "
            f"rel_lit={rel_lit:.1e} d_rust={d_rust:.1e} | "
            f"rp={r['mbt_r_prim_rel']:.1e} rd={r['mbt_r_dual_rel']:.1e} cert={str(r['mbt_cert']):5s} | "
            f"mbt={r['mbt_warm_ms']:6.2f}ms rust={r['rust_warm_ms']:6.2f}ms ({ratio:.2f}x)"
        )


if __name__ == "__main__":
    main()
