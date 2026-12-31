#!/usr/bin/env python3
"""
Adversarial & Scale-Invariance Test Suite for `scripts/external_kkt_verifier.py` (`v0.9.0`).

Explicitly attacks the verifier with >= 115 labeled adversarial / edge-case inputs to
guarantee ZERO false PASS verdicts (`0 / 100+` fake certificates accepted), including:
  1. The exact 1D feasible LP counterexample (`A=[0], b=[1], K=R+, z=-1e-8`)
     and 20 rescaled copies `z = -10^(-k)` (`k = 1..20`).
  2. Multi-cone fake Farkas PrimalInfeasible & DualInfeasible rays across all 7 cones
     (Zero, Nonneg, SOC, Exp, Power, GenPower, PSD) scaled down to 1e-12..1e-7.
  3. Valid Farkas certificate scale invariance across alpha in [1e-80, 1e+80].
  4. Extreme tiny denominator (`delta = 1e-315`) & overflow / NaN / Inf rejection.
  5. Large-scale valid optimum `min (x - 1e10)^2` -> `LARGE_SCALE_UNVERIFIED` (NOT `UNATT_INF`).
  6. Mutually exclusive priority boundaries between `PASS`, `REDUCED`, and `FAIL`
     (including `max_rel = 2e-6` with `cone_p_raw = 2e-6` -> `REDUCED`, vs `cone_p_raw = 2e-4` -> `FAIL`).
  7. Tiny negative PSD eigenvalues (`-5e-6`, `-2e-4`) and perturbed GenPowerCone dual vectors.
  8. Exact `kkt_pass`, `dimacs_1e6_pass`, and `both_pass` separation.

Wired into `scripts/verify.sh` and GitHub Actions CI.
"""
from __future__ import annotations

import math
import sys
from pathlib import Path
import numpy as np
import scipy.sparse as sp

sys.path.insert(0, str(Path(__file__).resolve().parent))
import external_kkt_verifier as extv  # noqa: E402


def main() -> int:
    total_adversarial_bad = 0
    false_pass_count = 0
    total_valid_checks = 0
    failures: list[str] = []

    def assert_reject(name: str, rep: dict, forbidden: tuple[str, ...] = ("PASS",)) -> None:
        nonlocal total_adversarial_bad, false_pass_count
        total_adversarial_bad += 1
        if rep["verdict"] in forbidden or rep.get("kkt_pass", False):
            false_pass_count += 1
            failures.append(f"[FALSE PASS] {name}: got verdict={rep['verdict']} reason={rep.get('reason')} max_rel={rep.get('max_rel')}")

    def assert_verdict(name: str, rep: dict, expected: str, is_adversarial: bool = False) -> None:
        nonlocal total_adversarial_bad, false_pass_count, total_valid_checks
        if is_adversarial:
            total_adversarial_bad += 1
            if rep["verdict"] == "PASS" and expected != "PASS":
                false_pass_count += 1
        else:
            total_valid_checks += 1
        if rep["verdict"] != expected:
            failures.append(f"[VERDICT MISMATCH] {name}: expected {expected}, got {rep['verdict']} (reason={rep.get('reason')}, max_rel={rep.get('max_rel')})")

    # ------------------------------------------------------------------
    # 1. Exact 1D Feasible LP Counterexample + 20 Scaled Copies
    #    A = [0], b = [1], K = R+, P = 0, q = 0 (strictly feasible with s = 1!)
    # ------------------------------------------------------------------
    P1 = sp.csc_matrix((1, 1))
    q1 = np.array([0.0])
    A1 = sp.csc_matrix((1, 1))
    b1 = np.array([1.0])
    cones1 = [("nonneg", 1)]

    # Exact counterexample z = -1e-8
    rep_ce = extv.verify_external(P1, q1, A1, b1, cones1, [0.0], [0.0], [-1e-8], "PrimalInfeasible")
    assert_verdict("1d_counterexample_z=-1e-8", rep_ce, "FAIL", is_adversarial=True)

    # 20 rescaled copies z = -10^(-k), k = 1..20 + positive scales 10^(1..5)
    for exp in list(range(1, 21)) + [-1, -2, -3, -4, -5]:
        z_val = -(10.0 ** (-exp))
        rep = extv.verify_external(P1, q1, A1, b1, cones1, [0.0], [0.0], [z_val], "PrimalInfeasible")
        assert_verdict(f"1d_fake_primal_infeas_scale_1e{-exp}", rep, "FAIL", is_adversarial=True)

    # Mirror 1D DualInfeasible fake certificate: min x s.t. x = 0 (bounded!), fake ray x = -1e-8, s = 1e-8 in ZeroCone
    A_eq = sp.csc_matrix(np.array([[-1.0]]))
    rep_df = extv.verify_external(P1, np.array([1.0]), A_eq, np.array([0.0]), [("zero", 1)], [-1e-8], [-1e-8], [0.0], "DualInfeasible")
    assert_verdict("1d_fake_dual_infeas_zero_cone", rep_df, "FAIL", is_adversarial=True)
    for k in range(1, 11):
        sc = 10.0 ** (-k)
        # Feasible LP min x s.t. x >= 0 (A = [-1], b = [0], s = x >= 0); fake dual ray x = -sc, s = -sc (not in R+!)
        rep = extv.verify_external(P1, np.array([1.0]), A_eq, np.array([0.0]), [("nonneg", 1)], [-sc], [-sc], [0.0], "DualInfeasible")
        assert_verdict(f"1d_fake_dual_infeas_nonneg_1e-{k}", rep, "FAIL", is_adversarial=True)

    # ------------------------------------------------------------------
    # 2. Fake Farkas Certificates Across ALL 7 Cones (SOC, Exp, Pow, GenPow, PSD)
    # ------------------------------------------------------------------
    # 2a. Fake PrimalInfeasible on SOC(3): A = 0, b = [1, 0, 0] (feasible s=[1,0,0] in SOC), fake z = [-sc, 0, 0]
    A3 = sp.csc_matrix((3, 1))
    b3 = np.array([1.0, 0.0, 0.0])
    for k in range(4, 14):
        sc = 10.0 ** (-k)
        rep = extv.verify_external(P1, q1, A3, b3, [("soc", 3)], [0.0], [0, 0, 0], [-sc, 0.0, 0.0], "PrimalInfeasible")
        assert_verdict(f"soc_fake_primal_infeas_1e-{k}", rep, "FAIL", is_adversarial=True)

    # 2b. Fake PrimalInfeasible on ExpCone: feasible b=[0,1,2], fake z = [0, 0, -sc] (z2 < 0 violates K_exp*)
    for k in range(4, 12):
        sc = 10.0 ** (-k)
        rep = extv.verify_external(P1, q1, A3, np.array([0.0, 1.0, 2.0]), [("exp", None)], [0.0], [0, 0, 0], [0.0, 0.0, -sc], "PrimalInfeasible")
        assert_verdict(f"exp_fake_primal_infeas_1e-{k}", rep, "FAIL", is_adversarial=True)

    # 2c. Fake PrimalInfeasible on PowerCone(0.5): feasible b=[1,1,0], fake z = [-sc, 0, 0]
    for k in range(4, 12):
        sc = 10.0 ** (-k)
        rep = extv.verify_external(P1, q1, A3, np.array([1.0, 1.0, 0.0]), [("pow", 0.5)], [0.0], [0, 0, 0], [-sc, 0.0, 0.0], "PrimalInfeasible")
        assert_verdict(f"pow_fake_primal_infeas_1e-{k}", rep, "FAIL", is_adversarial=True)

    # 2d. Fake PrimalInfeasible on GenPowerCone([0.4, 0.6], 2): feasible b=[1,1,0,0], fake z = [-sc, 0, 0, 0]
    A4 = sp.csc_matrix((4, 1))
    b4 = np.array([1.0, 1.0, 0.0, 0.0])
    for k in range(4, 12):
        sc = 10.0 ** (-k)
        rep = extv.verify_external(P1, q1, A4, b4, [("genpow", ([0.4, 0.6], 2))], [0.0], [0, 0, 0, 0], [-sc, 0.0, 0.0, 0.0], "PrimalInfeasible")
        assert_verdict(f"genpow_fake_primal_infeas_1e-{k}", rep, "FAIL", is_adversarial=True)

    # 2e. Fake PrimalInfeasible on PSD(2): feasible b=[1, 0, 1] (I_2), fake z = [-sc, 0, 0] (not PSD!)
    for k in range(4, 12):
        sc = 10.0 ** (-k)
        rep = extv.verify_external(P1, q1, A3, np.array([1.0, 0.0, 1.0]), [("psd", 2)], [0.0], [0, 0, 0], [-sc, 0.0, 0.0], "PrimalInfeasible")
        assert_verdict(f"psd_fake_primal_infeas_1e-{k}", rep, "FAIL", is_adversarial=True)

    # ------------------------------------------------------------------
    # 3. Valid Farkas Certificates — Scale Invariance over [1e-80, 1e+80]
    # ------------------------------------------------------------------
    # Truly primal-infeasible LP: 0*x + s = -1, s >= 0 -> valid Farkas ray z = +alpha (b^T z = -alpha < 0, A^T z = 0, z >= 0)
    b_infeas = np.array([-1.0])
    for exp in (-80, -40, -12, -6, 0, 6, 12, 40, 80):
        alpha = 10.0 ** exp
        rep = extv.verify_external(P1, q1, A1, b_infeas, cones1, [0.0], [0.0], [alpha], "PrimalInfeasible")
        assert_verdict(f"valid_primal_farkas_scale_1e{exp}", rep, "PASS", is_adversarial=False)

    # Truly dual-infeasible LP: min -x s.t. x >= 0 (A=[-1], b=[0], q=[-1]) -> ray x = +alpha, s = +alpha
    for exp in (-80, -20, -6, 0, 6, 20, 80):
        alpha = 10.0 ** exp
        rep = extv.verify_external(P1, np.array([-1.0]), A_eq, np.array([0.0]), cones1, [alpha], [alpha], [0.0], "DualInfeasible")
        assert_verdict(f"valid_dual_farkas_scale_1e{exp}", rep, "PASS", is_adversarial=False)

    # ------------------------------------------------------------------
    # 4. Tiny Denominator Overflow, Wrong-Sign Denominator, NaN/Inf Rejection
    # ------------------------------------------------------------------
    # delta = 1e-315 < 1e-300 -> must FAIL (no Inf/NaN pass)
    rep_under = extv.verify_external(P1, q1, A1, b_infeas, cones1, [0.0], [0.0], [1e-315], "PrimalInfeasible")
    assert_verdict("farkas_tiny_delta_underflow", rep_under, "FAIL", is_adversarial=True)
    # Wrong sign b^T z > 0
    rep_pos = extv.verify_external(P1, q1, A1, b_infeas, cones1, [0.0], [0.0], [-1.0], "PrimalInfeasible")
    assert_verdict("farkas_wrong_sign_bz", rep_pos, "FAIL", is_adversarial=True)
    # Non-zero A^T z_hat on infeasible ray
    A_nz = sp.csc_matrix(np.array([[1.0]]))
    for eps in (1e-3, 1e-2, 1.0):
        rep_nz = extv.verify_external(P1, q1, A_nz, b_infeas, cones1, [0.0], [0.0], [eps], "PrimalInfeasible")
        assert_verdict(f"farkas_nonzero_ATz_{eps}", rep_nz, "FAIL", is_adversarial=True)
    # NaN / Inf in x, s, z
    for bad_val in (float("nan"), float("inf"), float("-inf")):
        assert_verdict(f"nan_inf_x_{bad_val}", extv.verify_external(P1, q1, A1, b1, cones1, [bad_val], [1.0], [0.0], "Solved"), "FAIL", is_adversarial=True)
        assert_verdict(f"nan_inf_s_{bad_val}", extv.verify_external(P1, q1, A1, b1, cones1, [0.0], [bad_val], [0.0], "Solved"), "FAIL", is_adversarial=True)
        assert_verdict(f"nan_inf_z_{bad_val}", extv.verify_external(P1, q1, A1, b1, cones1, [0.0], [1.0], [bad_val], "Solved"), "FAIL", is_adversarial=True)

    # ------------------------------------------------------------------
    # 5. Large-Scale Valid Optimum `min (x - 1e10)^2` -> LARGE_SCALE_UNVERIFIED
    #    (Unique finite attained optimum x* = 1e10; MUST NOT be labeled UNATT_INF!)
    # ------------------------------------------------------------------
    P_big = sp.csc_matrix(np.array([[2.0]]))
    q_big = np.array([-2e10])
    A_big = sp.csc_matrix((0, 1))
    b_big = np.array([], dtype=np.float64)
    rep_big = extv.verify_external(P_big, q_big, A_big, b_big, [], [1e10], [], [], "Solved")
    assert_verdict("large_scale_valid_opt_1e10", rep_big, "LARGE_SCALE_UNVERIFIED", is_adversarial=True)
    if rep_big["verdict"] == "UNATT_INF":
        failures.append("large_scale_valid_opt_1e10 was wrongly labeled UNATT_INF!")

    # ------------------------------------------------------------------
    # 6. Mutually Exclusive Priority Between PASS / REDUCED / FAIL
    #    min 0.5 x^2 s.t. x >= 0 (A=[-1], b=[0], P=[1], q=[0], exact x*=0, s*=0, z*=0)
    # ------------------------------------------------------------------
    P_q = sp.csc_matrix(np.array([[1.0]]))
    q_q = np.array([0.0])
    # 6a. Exact optimum -> PASS (both kkt_pass and dimacs_1e6_pass)
    rep_ok = extv.verify_external(P_q, q_q, A_eq, np.array([0.0]), cones1, [0.0], [0.0], [0.0], "Solved")
    assert_verdict("qp_exact_pass", rep_ok, "PASS", is_adversarial=False)
    assert rep_ok["kkt_pass"] and rep_ok["dimacs_1e6_pass"] and rep_ok["both_pass"]

    # 6b. Solved with max_rel = 2e-6 AND cone_p_raw = 2e-6 -> deterministic REDUCED (<= 1e-4)
    rep_red = extv.verify_external(P_q, q_q, A_eq, np.array([0.0]), cones1, [-2e-6], [-2e-6], [0.0], "Solved")
    assert_verdict("solved_cone_viol_2e-6_is_reduced", rep_red, "REDUCED", is_adversarial=True)

    # 6c. Solved with cone_p_raw = 2e-4 (> 1e-4) -> deterministic FAIL!
    rep_fail_c = extv.verify_external(P_q, q_q, A_eq, np.array([0.0]), cones1, [-2e-4], [-2e-4], [0.0], "Solved")
    assert_verdict("solved_cone_viol_2e-4_is_fail", rep_fail_c, "FAIL", is_adversarial=True)

    # 6d. InsufficientProgress even with tiny residuals -> FAIL!
    rep_ip = extv.verify_external(P_q, q_q, A_eq, np.array([0.0]), cones1, [0.0], [0.0], [0.0], "InsufficientProgress")
    assert_verdict("insufficient_progress_is_fail", rep_ip, "FAIL", is_adversarial=True)

    # ------------------------------------------------------------------
    # 7. Tiny Negative PSD Eigenvalues & Perturbed GenPowerCone Dual Candidates
    # ------------------------------------------------------------------
    # 7a. PSD(2) with min eigenvalue = -5e-6 (> tol_pass=1e-6) -> NOT PASS (REDUCED)
    rep_psd1 = extv.verify_external(P1, q1, A3, np.array([1.0, 0.0, -5e-6]), [("psd", 2)], [0.0], [1.0, 0.0, -5e-6], [0.0, 0.0, 0.0], "Solved")
    assert_reject("psd_neg_eig_-5e-6", rep_psd1, forbidden=("PASS",))
    # 7b. PSD(2) with min eigenvalue = -5e-4 (> tol_reduced=1e-4) -> FAIL!
    for eig_v in (-5e-4, -1e-3, -1e-2, -1e-1):
        rep_psd2 = extv.verify_external(P1, q1, A3, np.array([1.0, 0.0, eig_v]), [("psd", 2)], [0.0], [1.0, 0.0, eig_v], [0.0, 0.0, 0.0], "Solved")
        assert_verdict(f"psd_neg_eig_{eig_v}", rep_psd2, "FAIL", is_adversarial=True)

    # 7c. Perturbed GenPowerCone dual candidates violating prod(z_i/alpha_i)^alpha_i >= ||w||_2
    # alpha = [0.5, 0.5], u = [0.5, 0.5] -> prod(u_i/alpha_i)^alpha_i = 1.0; ||w||_2 = 1.0 + eps!
    for eps in (5e-6, 5e-5, 5e-4, 5e-3, 5e-2):
        z_bad = np.array([0.5, 0.5, 1.0 + eps, 0.0])
        rep_gp = extv.verify_external(P1, q1, A4, np.array([0.0, 0.0, 0.0, 0.0]), [("genpow", ([0.5, 0.5], 2))], [0.0], [0, 0, 0, 0], z_bad, "Solved")
        assert_reject(f"genpow_dual_viol_{eps}", rep_gp, forbidden=("PASS",))

    # 7d. 15 random perturbed primal/dual infeasible candidates on mixed cones
    rng = np.random.default_rng(20261226)
    for idx in range(15):
        v_bad = -10.0 ** rng.uniform(-12, -3)
        rep = extv.verify_external(P1, q1, A1, b1, cones1, [0.0], [0.0], [v_bad], "PrimalInfeasible")
        assert_verdict(f"rand_fake_farkas_{idx}", rep, "FAIL", is_adversarial=True)

    # ------------------------------------------------------------------
    # 8. KKT_PASS vs DIMACS_1E6_PASS Independent Boolean Separation Check
    #    8a. KKT_PASS=True, DIMACS_1E6_PASS=False -> BOTH_PASS=False
    A_sep = sp.csc_matrix(np.array([[-1.0]]))
    b_sep = np.array([1.0])
    rep_sep = extv.verify_external(P1, q1, A_sep, b_sep, cones1, [1e4], [1e4 + 1.0 + 5e-3], [0.0], "Solved")
    total_valid_checks += 1
    if not (rep_sep["kkt_pass"] and (not rep_sep["dimacs_1e6_pass"]) and (not rep_sep["both_pass"])):
        failures.append(f"kkt_vs_dimacs_separation_1 failed: {rep_sep}")

    #    8b. KKT_PASS=False, DIMACS_1E6_PASS=True -> BOTH_PASS=False (explains SDPLIB 10 KKT / 7 DIMACS / 5 BOTH!)
    #    Take 1D LP with ||q||_2 = 10, r_d_raw = 2e-6: d_scale = max(1, 10) = 10 -> r_d_rel = 2e-7,
    #    or ||b||_inf = 10 with r_p_raw = 2e-6 and gap_raw = 1.5e-6 while |p*|=|d*|=0.8:
    #    gap_rel = 1.5e-6 / 1.0 = 1.5e-6 > 1e-6 (KKT_PASS=False!),
    #    dimacs_g = 1.5e-6 / (1 + 0.8 + 0.8) = 5.77e-7 <= 1e-6 (DIMACS_1E6_PASS=True!)
    #    Construct exact 1D LP: min 0.8 x s.t. x >= 1 (A=[-1], b=[-1], q=[0.8])
    #    x = 1.0, s = 0.0, z = 0.8 - 1.5e-6 -> r_d_raw = 1.5e-6, d_scale = 1.0 -> r_d_rel = 1.5e-6 > 1e-6 (KKT=False!)
    #    Wait: dimacs_d = 1.5e-6 / (1 + 0.8) = 8.33e-7 <= 1e-6, dimacs_g = 1.5e-6 / (1 + 0.8 + 0.8) = 5.77e-7 <= 1e-6!
    rep_sep2 = extv.verify_external(
        P1, np.array([0.8]), sp.csc_matrix(np.array([[-1.0]])), np.array([-1.0]),
        cones1, [1.0], [0.0], [0.8 - 1.5e-6], "Solved"
    )
    total_valid_checks += 1
    if not ((not rep_sep2["kkt_pass"]) and rep_sep2["dimacs_1e6_pass"] and (not rep_sep2["both_pass"])):
        failures.append(f"kkt_vs_dimacs_separation_2 failed: {rep_sep2}")

    # ------------------------------------------------------------------
    # 9. Data-Scale Farkas Attacks (v0.9.1 hardening — defeats b=1e8, z=-1e-8 & A=[1], b=[1e8])
    # ------------------------------------------------------------------
    # 9a. Feasible LP: 0*x + s = b_big, s >= 0; fake ray z = -1 / b_big gives delta = 1.0 identically!
    for b_exp in (4, 6, 7, 8, 9, 10, 12, 16):
        b_big = 10.0 ** b_exp
        z_fake = -(1.0 / b_big)
        rep = extv.verify_external(P1, q1, A1, np.array([b_big]), cones1, [0.0], [0.0], [z_fake], "PrimalInfeasible")
        assert_verdict(f"data_scale_primal_nonneg_b=1e{b_exp}", rep, "FAIL", is_adversarial=True)

    # 9b. Feasible equality LP: 1*x + s = b_big, s in {0}; fake ray z = -1 / b_big gives delta = 1.0,
    #     dual cone R has 0 violation, ||A^T z_hat|| = 1/b_big <= 1e-6, MUST be rejected by ray-relative ||A^T z||/(||A||_max ||z||) = 1.0!
    A_one = sp.csc_matrix(np.array([[1.0]]))
    for b_exp in (4, 6, 7, 8, 9, 10, 12, 16):
        b_big = 10.0 ** b_exp
        z_fake = -(1.0 / b_big)
        rep = extv.verify_external(P1, q1, A_one, np.array([b_big]), [("zero", 1)], [0.0], [0.0], [z_fake], "PrimalInfeasible")
        assert_verdict(f"data_scale_primal_zero_eq_b=1e{b_exp}", rep, "FAIL", is_adversarial=True)

    # 9c. Scaled A = [1e-4], b = [1e8] (still feasible with x = 1e12!), fake z = -1e-8 -> ||A^T z||/(||A||_max ||z||) = 1.0!
    A_small = sp.csc_matrix(np.array([[1e-4]]))
    for b_exp in (6, 8, 12):
        b_big = 10.0 ** b_exp
        rep = extv.verify_external(P1, q1, A_small, np.array([b_big]), [("zero", 1)], [0.0], [0.0], [-1.0 / b_big], "PrimalInfeasible")
        assert_verdict(f"data_scale_small_A_big_b=1e{b_exp}", rep, "FAIL", is_adversarial=True)

    # 9d. Data-scale PrimalInfeasible attacks across SOC, Exp, Pow, GenPow, PSD with b = 1e8, z = -1e-8
    for cname, cparam, b_vec, z_vec in [
        ("soc", 3, [1e8, 0.0, 0.0], [-1e-8, 0.0, 0.0]),
        ("exp", None, [0.0, 1e8, 2e8], [0.0, 0.0, -5e-9]),
        ("pow", 0.5, [1e8, 1e8, 0.0], [-1e-8, 0.0, 0.0]),
        ("genpow", ([0.4, 0.6], 2), [1e8, 1e8, 0.0, 0.0], [-1e-8, 0.0, 0.0, 0.0]),
        ("psd", 2, [1e8, 0.0, 1e8], [-1e-8, 0.0, 0.0]),
    ]:
        A_z = sp.csc_matrix((len(b_vec), 1))
        rep = extv.verify_external(P1, q1, A_z, np.array(b_vec), [(cname, cparam)], [0.0], [0.0] * len(b_vec), z_vec, "PrimalInfeasible")
        assert_verdict(f"data_scale_primal_{cname}_b=1e8", rep, "FAIL", is_adversarial=True)

    # 9e. Data-scale DualInfeasible attacks:
    #     - Bounded LP: min q_big*x s.t. x >= 0; fake ray x=-1/q_big, s=-1/q_big (delta=1)
    #     - Bounded equality LP: min q_big*x s.t. x == 0; fake ray x=-1/q_big, s=0 (delta=1)
    #     - Strongly convex QP: min 0.5 x^2 + q_big*x; fake ray x=-1/q_big (delta=1)
    A_empty = sp.csc_matrix((0, 1))
    b_empty = np.array([], dtype=np.float64)
    for q_exp in (6, 8, 10, 14):
        q_big = 10.0 ** q_exp
        x_fake = -(1.0 / q_big)
        rep1 = extv.verify_external(P1, np.array([q_big]), A_eq, np.array([0.0]), cones1, [x_fake], [x_fake], [0.0], "DualInfeasible")
        assert_verdict(f"data_scale_dual_nonneg_q=1e{q_exp}", rep1, "FAIL", is_adversarial=True)
        rep2 = extv.verify_external(P1, np.array([q_big]), A_eq, np.array([0.0]), [("zero", 1)], [x_fake], [0.0], [0.0], "DualInfeasible")
        assert_verdict(f"data_scale_dual_zero_eq_q=1e{q_exp}", rep2, "FAIL", is_adversarial=True)
        rep3 = extv.verify_external(P_q, np.array([q_big]), A_empty, b_empty, [], [x_fake], [], [], "DualInfeasible")
        assert_verdict(f"data_scale_dual_qp_Px_q=1e{q_exp}", rep3, "FAIL", is_adversarial=True)

    # 9f. Genuine large-data infeasible LPs MUST still PASS under both unit-margin & ray-relative checks!
    for scale_exp in (-8, 0, 8, 16):
        sc = 10.0 ** scale_exp
        # Truly primal-infeasible: 0*x + s = -sc, s >= 0 with ray z = 1/sc
        rep_vp = extv.verify_external(P1, q1, A1, np.array([-sc]), cones1, [0.0], [0.0], [1.0 / sc], "PrimalInfeasible")
        assert_verdict(f"valid_data_scale_primal_1e{scale_exp}", rep_vp, "PASS", is_adversarial=False)
        # Truly dual-infeasible: min -sc*x s.t. x >= 0 with ray x = 1/sc, s = 1/sc
        rep_vd = extv.verify_external(P1, np.array([-sc]), A_eq, np.array([0.0]), cones1, [1.0 / sc], [1.0 / sc], [0.0], "DualInfeasible")
        assert_verdict(f"valid_data_scale_dual_1e{scale_exp}", rep_vd, "PASS", is_adversarial=False)

    # ------------------------------------------------------------------
    # 10. Multi-Coordinate Scale-Pollution, Redundant-Row, Per-Cone-Block & Componentwise Attacks (v0.11.0)
    # ------------------------------------------------------------------
    # 10a. Counterexample A: Feasible LP A=[[1],[0]], b=[1e8, 0], K={0}^2; fake ray z=[-1e-8, 1]
    #      Global ||A^T z||/(||A||_max ||z||_inf) = 1e-8 <= 1e-6, MUST be rejected by column-wise rho_0 = 1.0!
    A_red = sp.csc_matrix(np.array([[1.0], [0.0]]))
    for b_exp in (4, 6, 8, 10, 12, 16):
        b_big = 10.0 ** b_exp
        for z_pad in (1.0, 1e3, 1e6, -1.0):
            rep = extv.verify_external(
                P1, q1, A_red, np.array([b_big, 0.0]), [("zero", 2)],
                [0.0], [0.0, 0.0], [-1.0 / b_big, z_pad], "PrimalInfeasible"
            )
            assert_verdict(f"redundant_row_farkas_b=1e{b_exp}_zpad={z_pad}", rep, "FAIL", is_adversarial=True)

    # 10b. Nearly-zero decoy row A=[[1, 0], [0, 1e-20]], b=[1e8, 0], K={0}^2, z=[-1e-8, 1]
    P2_z = sp.csc_matrix((2, 2))
    q2_z = np.zeros(2)
    A_decoy = sp.csc_matrix(np.array([[1.0, 0.0], [0.0, 1e-20]]))
    for b_exp in (6, 8, 12):
        b_big = 10.0 ** b_exp
        rep = extv.verify_external(
            P2_z, q2_z, A_decoy, np.array([b_big, 0.0]), [("zero", 2)],
            [0.0, 0.0], [0.0, 0.0], [-1.0 / b_big, 1.0], "PrimalInfeasible"
        )
        assert_verdict(f"decoy_tiny_row_farkas_b=1e{b_exp}", rep, "FAIL", is_adversarial=True)

    # 10c. Multi-block cone scale pollution: A=[[0],[0]], b=[1e8, 0], K=R_+ x {0}; z=[-1e-8, 1]
    #      Global d(z, K*)/||z||_inf = 1e-8 <= 1e-6, MUST be rejected by per-cone-block ray check on block 0!
    A_z2 = sp.csc_matrix((2, 1))
    for b_exp in (6, 8, 12):
        b_big = 10.0 ** b_exp
        rep = extv.verify_external(
            P1, q1, A_z2, np.array([b_big, 0.0]), [("nonneg", 1), ("zero", 1)],
            [0.0], [0.0, 0.0], [-1.0 / b_big, 1.0], "PrimalInfeasible"
        )
        assert_verdict(f"multiblock_cone_masking_b=1e{b_exp}", rep, "FAIL", is_adversarial=True)

    # 10d. Multi-coordinate DualInfeasible scale pollution:
    #      Bounded LP: min 1e8 x_0 + 0 x_1 s.t. x_0 == 0, x_1 >= 0; fake ray x=[-1e-8, 1], s=[0, 1]
    A_di_mc = sp.csc_matrix(np.array([[1.0, 0.0], [0.0, -1.0]]))
    for q_exp in (6, 8, 12):
        q_big = 10.0 ** q_exp
        rep = extv.verify_external(
            P2_z, np.array([q_big, 0.0]), A_di_mc, np.zeros(2), [("zero", 1), ("nonneg", 1)],
            [-1.0 / q_big, 1.0], [0.0, 1.0], [0.0, 0.0], "DualInfeasible"
        )
        assert_verdict(f"multicoord_dual_farkas_eq_q=1e{q_exp}", rep, "FAIL", is_adversarial=True)

    # 10e. Multi-variable QP DualInfeasible scale pollution: P=diag(1, 0), q=[1e8, 0], fake x=[-1e-8, 1]
    P2_d = sp.csc_matrix(np.diag([1.0, 0.0]))
    A_empty2 = sp.csc_matrix((0, 2))
    for q_exp in (6, 8, 12):
        q_big = 10.0 ** q_exp
        rep = extv.verify_external(
            P2_d, np.array([q_big, 0.0]), A_empty2, np.zeros(0), [],
            [-1.0 / q_big, 1.0], [], [], "DualInfeasible"
        )
        assert_verdict(f"multicoord_dual_farkas_qp_q=1e{q_exp}", rep, "FAIL", is_adversarial=True)

    # 10f. Counterexample B (Cross-coordinate scale masking on Solved solution):
    #      A = I_2, b = [1e8, 1], K = {0}^2; candidate x = [1e8, 0] violates row 1 by 100%!
    #      Global KKT & DIMACS pass (1e-8), BUT componentwise_1e6_pass & strict_pass MUST be False with worst_primal_row=1!
    A_i2 = sp.csc_matrix(np.eye(2))
    for b_exp in (7, 8):
        b_big = 10.0 ** b_exp
        rep_cb = extv.verify_external(
            P2_z, q2_z, A_i2, np.array([b_big, 1.0]), [("zero", 2)],
            [b_big, 0.0], [0.0, 0.0], [0.0, 0.0], "Solved"
        )
        total_adversarial_bad += 1
        if rep_cb["componentwise_1e6_pass"] or rep_cb["strict_pass"] or rep_cb["worst_primal_row"] != 1 or rep_cb["eta_p"] < 0.99:
            false_pass_count += 1
            failures.append(f"counterexample_B_b=1e{b_exp}: expected strict_pass=False at row 1, got {rep_cb}")

    # 10g. Metamorphic equivalence invariance tests (adding redundant zero rows, row/col permutation,
    #      positive row scaling, concatenating independent subproblems):
    #      Valid solved QP (min 0.5*(4x1^2+2x1x2+2x2^2)+x1+x2 s.t. x1+x2=1, x>=0 -> opt x=[0.25, 0.75], z=[-2.75, 0, 0])
    P_base = sp.csc_matrix(np.array([[4.0, 1.0], [1.0, 2.0]]))
    q_base = np.array([1.0, 1.0])
    A_base = sp.csc_matrix(np.array([[1.0, 1.0], [-1.0, 0.0], [0.0, -1.0]]))
    b_base = np.array([1.0, 0.0, 0.0])
    cones_base = [("zero", 1), ("nonneg", 2)]
    x_opt = np.array([0.25, 0.75])
    s_opt = np.array([0.0, 0.25, 0.75])
    z_opt = np.array([-2.75, 0.0, 0.0])
    # (i) Base valid solution -> strict_pass=True
    rep_m0 = extv.verify_external(P_base, q_base, A_base, b_base, cones_base, x_opt, s_opt, z_opt, "Solved")
    total_valid_checks += 1
    if not rep_m0["strict_pass"]:
        failures.append(f"metamorphic_base failed strict_pass: {rep_m0}")
    # (ii) Append redundant zero row (0*x + s = 0, s in {0})
    A_m1 = sp.csc_matrix(np.vstack([A_base.toarray(), np.zeros((1, 2))]))
    b_m1 = np.append(b_base, 0.0)
    rep_m1 = extv.verify_external(P_base, q_base, A_m1, b_m1, cones_base + [("zero", 1)], x_opt, np.append(s_opt, 0.0), np.append(z_opt, 0.0), "Solved")
    total_valid_checks += 1
    if not rep_m1["strict_pass"]:
        failures.append(f"metamorphic_zero_row failed strict_pass: {rep_m1}")
    # (iii) Permute variables (swap x0 <-> x1)
    perm_v = [1, 0]
    P_m2 = sp.csc_matrix(P_base.toarray()[np.ix_(perm_v, perm_v)])
    A_m2 = sp.csc_matrix(A_base.toarray()[:, perm_v])
    rep_m2 = extv.verify_external(P_m2, q_base[perm_v], A_m2, b_base, cones_base, x_opt[perm_v], s_opt, z_opt, "Solved")
    total_valid_checks += 1
    if not rep_m2["strict_pass"]:
        failures.append(f"metamorphic_var_perm failed strict_pass: {rep_m2}")
    # (iv) Positive row scaling (scale equality row by 1e4, dual scaled by 1e-4)
    D_row = np.array([1e4, 1.0, 1.0])
    A_m3 = sp.csc_matrix(np.diag(D_row) @ A_base.toarray())
    rep_m3 = extv.verify_external(P_base, q_base, A_m3, D_row * b_base, cones_base, x_opt, D_row * s_opt, z_opt / D_row, "Solved")
    total_valid_checks += 1
    if not rep_m3["strict_pass"]:
        failures.append(f"metamorphic_row_scale failed strict_pass: {rep_m3}")
    # (v) Direct sum of two independent identical subproblems (block-diagonal concatenation)
    P_m4 = sp.block_diag([P_base, P_base], format="csc")
    A_m4 = sp.block_diag([A_base, A_base], format="csc")
    rep_m4 = extv.verify_external(
        P_m4, np.concatenate([q_base, q_base]), A_m4, np.concatenate([b_base, b_base]),
        cones_base + cones_base, np.concatenate([x_opt, x_opt]),
        np.concatenate([s_opt, s_opt]), np.concatenate([z_opt, z_opt]), "Solved"
    )
    total_valid_checks += 1
    if not rep_m4["strict_pass"]:
        failures.append(f"metamorphic_direct_sum failed strict_pass: {rep_m4}")
    # (vi) Genuine PrimalInfeasible + appended redundant zero row with tiny IPM noise (1e-14) MUST STILL PASS!
    A_fi_red = sp.csc_matrix(np.array([[0.0, 0.0], [0.0, 1.0]]))
    rep_fi_noise = extv.verify_external(
        P2_z, q2_z, A_fi_red, np.array([-1.0, 0.0]), [("nonneg", 2)],
        [0.0, 0.0], [0.0, 0.0], [1.0, 1e-14], "PrimalInfeasible"
    )
    total_valid_checks += 1
    if not rep_fi_noise["strict_pass"]:
        failures.append(f"metamorphic_valid_farkas_with_dust failed: {rep_fi_noise}")

    # 11. Intra-Nonneg-block scale pollution & Nonneg cone-splitting invariance (v0.12.0 hardening)
    # 11a. Counterexample C: Feasible LP A=[0, 1, -1]^T, b=[1e9, 0, 0]^T, K=R+^3 (x=0, s=[1e9,0,0] is feasible!).
    #      Fake ray z=(-1e-9, 1, 1)^T has -b^T z = 1, A^T z = 0, d_inf(z, R+^3)/||z||_inf = 1e-9,
    #      YET projecting z -> z_+ = (0, 1, 1)^T destroys 100% of the Farkas margin (-b^T z_+ = 0)!
    A_c = sp.csc_matrix(np.array([[0.0], [1.0], [-1.0]]))
    for b_exp in (7, 8, 9, 12):
        b_big = 10.0 ** b_exp
        for split_name, cones_c in (("grouped", [("nonneg", 3)]), ("split", [("nonneg", 1), ("nonneg", 1), ("nonneg", 1)])):
            rep_c = extv.verify_external(
                P1, q1, A_c, np.array([b_big, 0.0, 0.0]), cones_c,
                [0.0], [0.0, 0.0, 0.0], [-1.0 / b_big, 1.0, 1.0], "PrimalInfeasible"
            )
            assert_verdict(f"counterexample_C_intra_nonneg_margin_{split_name}_b=1e{b_exp}", rep_c, "FAIL", is_adversarial=True)

    # 11b. Counterexample D: Feasible LP A=[1e9, 1]^T, b=[0, -1]^T, K=R+^2 (x=-1, s=[1e9, 0] is feasible!).
    #      Fake ray z=(-1e-9, 1)^T has -b^T z = 1, A^T z = 0, margin_loss = 0,
    #      YET projecting z -> z_+ = (0, 1)^T destroys stationarity (A^T z_+ = 1 != 0)!
    for a_exp in (7, 8, 9, 12):
        a_big = 10.0 ** a_exp
        A_d = sp.csc_matrix(np.array([[a_big], [1.0]]))
        for split_name, cones_d in (("grouped", [("nonneg", 2)]), ("split", [("nonneg", 1), ("nonneg", 1)])):
            rep_d = extv.verify_external(
                P1, q1, A_d, np.array([0.0, -1.0]), cones_d,
                [0.0], [0.0, 0.0], [-1.0 / a_big, 1.0], "PrimalInfeasible"
            )
            assert_verdict(f"counterexample_D_nonneg_proj_stationarity_{split_name}_a=1e{a_exp}", rep_d, "FAIL", is_adversarial=True)

    # 11c. Symmetric DualInfeasible intra-Nonneg-block attack:
    #      Bounded LP: min -1e9 x s.t. x + s0 = 0, s0 >= 0, s1 >= 0 (x <= 0, bounded below by 0!).
    #      Fake ray x = [1e-9], s = (-1e-9, 1)^T has -q^T x = 1, A x + s = 0, d(s, R+^2)/||s||_inf = 1e-9,
    #      YET projecting s -> s_+ = (0, 1)^T gives (A x + s_+)_0 = 1e-9 with rowwise rel = 1.0!
    A_di_nn = sp.csc_matrix(np.array([[1.0], [0.0]]))
    for q_exp in (7, 8, 9, 12):
        q_big = 10.0 ** q_exp
        for split_name, cones_nn in (("grouped", [("nonneg", 2)]), ("split", [("nonneg", 1), ("nonneg", 1)])):
            rep_di_nn = extv.verify_external(
                P1, np.array([-q_big]), A_di_nn, np.zeros(2), cones_nn,
                [1.0 / q_big], [-1.0 / q_big, 1.0], [0.0, 0.0], "DualInfeasible"
            )
            assert_verdict(f"dual_farkas_intra_nonneg_{split_name}_q=1e{q_exp}", rep_di_nn, "FAIL", is_adversarial=True)

    # 11d. Metamorphic Nonneg cone-splitting invariance checks on VALID rays & solutions:
    #      Nonneg(d) vs d x Nonneg(1) MUST produce identical strict_pass=True even with 1e-14 IPM dust!
    A_fi_valid = sp.csc_matrix(np.array([[0.0], [1.0], [-1.0]]))
    rep_split_p1 = extv.verify_external(
        P1, q1, A_fi_valid, np.array([-1.0, 0.0, 0.0]), [("nonneg", 3)],
        [0.0], [0.0, 0.0, 0.0], [1.0, 1.0, 1.0], "PrimalInfeasible"
    )
    rep_split_p2 = extv.verify_external(
        P1, q1, A_fi_valid, np.array([-1.0, 0.0, 0.0]), [("nonneg", 1), ("nonneg", 1), ("nonneg", 1)],
        [0.0], [0.0, 0.0, 0.0], [1.0, 1.0, 1.0], "PrimalInfeasible"
    )
    total_valid_checks += 1
    if not (rep_split_p1["strict_pass"] and rep_split_p2["strict_pass"]):
        failures.append(f"metamorphic_split_nonneg_primal_ray failed: {rep_split_p1} vs {rep_split_p2}")

    # Valid PrimalInfeasible with tiny negative IPM dust (-1e-14) on zero-b row: BOTH grouped & split PASS!
    rep_dust_g = extv.verify_external(
        P1, q1, sp.csc_matrix(np.array([[0.0], [0.0]])), np.array([-1.0, 0.0]), [("nonneg", 2)],
        [0.0], [0.0, 0.0], [1.0, -1e-14], "PrimalInfeasible"
    )
    rep_dust_s = extv.verify_external(
        P1, q1, sp.csc_matrix(np.array([[0.0], [0.0]])), np.array([-1.0, 0.0]), [("nonneg", 1), ("nonneg", 1)],
        [0.0], [0.0, 0.0], [1.0, -1e-14], "PrimalInfeasible"
    )
    total_valid_checks += 1
    if not (rep_dust_g["strict_pass"] and rep_dust_s["strict_pass"]):
        failures.append(f"metamorphic_split_nonneg_dust_primal_ray failed: {rep_dust_g} vs {rep_dust_s}")

    # Valid DualInfeasible with tiny negative IPM dust (-1e-14) on active Nonneg row: BOTH grouped & split PASS!
    A_di_ok = sp.csc_matrix(np.array([[1.0, -1.0], [-1.0, 0.0]]))
    rep_di_g = extv.verify_external(
        P2_z, np.array([-1.0, -1.0]), A_di_ok, np.zeros(2), [("nonneg", 2)],
        [1.0, 1.0], [-1e-14, 1.0], [0.0, 0.0], "DualInfeasible"
    )
    rep_di_s = extv.verify_external(
        P2_z, np.array([-1.0, -1.0]), A_di_ok, np.zeros(2), [("nonneg", 1), ("nonneg", 1)],
        [1.0, 1.0], [-1e-14, 1.0], [0.0, 0.0], "DualInfeasible"
    )
    total_valid_checks += 1
    if not (rep_di_g["strict_pass"] and rep_di_s["strict_pass"]):
        failures.append(f"metamorphic_split_nonneg_dust_dual_ray failed: {rep_di_g} vs {rep_di_s}")

    # 12. All-7-Cone Projected-Stationarity Farkas Counterexamples (v1.0.0 / v0.13.0 hardening)
    # 12a. Exact SOC(2) and SOC(3) feasible counterexample with M = 2^24 (Astra P0-1):
    #      A = [M+1, -M]^T, b = [-1, 0]^T, K = Q_2 -> FEASIBLE (x = -1, s = [M, -M] in Q_2)!
    #      Fake PrimalInfeasible ray z = [1, 1 + 2^-24]^T has -b^T z = 1, A^T z = 0,
    #      d(z, Q_2) = 2^-24 (~5.96e-8), YET A^T Pi_{Q_2}(z) = 1 + 2^-25 ~ 1.0!
    for m_pow in (20, 24, 28):
        M = float(2 ** m_pow)
        eps_m = 1.0 / M
        A_soc2 = sp.csc_matrix(np.array([[M + 1.0], [-M]]))
        rep_soc2 = extv.verify_external(
            P1, q1, A_soc2, np.array([-1.0, 0.0]), [("soc", 2)],
            [0.0], [0.0, 0.0], [1.0, 1.0 + eps_m], "PrimalInfeasible"
        )
        assert_verdict(f"soc2_proj_stationarity_M=2^{m_pow}", rep_soc2, "FAIL", is_adversarial=True)
        A_soc3 = sp.csc_matrix(np.array([[M + 1.0], [-M], [0.0]]))
        rep_soc3 = extv.verify_external(
            P1, q1, A_soc3, np.array([-1.0, 0.0, 0.0]), [("soc", 3)],
            [0.0], [0.0, 0.0, 0.0], [1.0, 1.0 + eps_m, 0.0], "PrimalInfeasible"
        )
        assert_verdict(f"soc3_proj_stationarity_M=2^{m_pow}", rep_soc3, "FAIL", is_adversarial=True)

    # 12b. PSD(2) scaled-matrix counterexample:
    #      svec = [z00, sqrt(2)*z01, z11]. Take z = [1, 0, -eps_m] (min eig = -eps_m),
    #      A = [1, 0, M]^T, b = [-1, 0, 0]^T -> FEASIBLE (x = -1, s = [0, 0, M] in PSD(2))!
    #      A^T z = 1 - M*eps_m = 0, -b^T z = 1, YET Pi_{PSD}(z) = [1, 0, 0] -> A^T Pi(z) = 1.0!
    for m_pow in (20, 24, 28):
        M = float(2 ** m_pow)
        eps_m = 1.0 / M
        A_psd2 = sp.csc_matrix(np.array([[1.0], [0.0], [M]]))
        rep_psd2 = extv.verify_external(
            P1, q1, A_psd2, np.array([-1.0, 0.0, 0.0]), [("psd", 2)],
            [0.0], [0.0, 0.0, 0.0], [1.0, 0.0, -eps_m], "PrimalInfeasible"
        )
        assert_verdict(f"psd2_proj_stationarity_M=2^{m_pow}", rep_psd2, "FAIL", is_adversarial=True)

    # 12c. PowerCone(0.5) & GenPowerCone([0.5, 0.5], 1) scaled-matrix counterexamples:
    #      Dual K_pow*(0.5): 2*sqrt(z0*z1) >= |z2|. Take z = [0.5, 0.5, 1 + eps_m] (viol = eps_m),
    #      A = [2*(M+1), 0, -M]^T -> A^T z = (M+1) - M*(1 + eps_m) = 0, b = [-2, 0, 0]^T -> -b^T z = 1!
    #      Pi(z) = [0.5, 0.5, 1.0] -> A^T Pi(z) = 1.0!
    for m_pow in (20, 24):
        M = float(2 ** m_pow)
        eps_m = 1.0 / M
        A_pw = sp.csc_matrix(np.array([[2.0 * (M + 1.0)], [0.0], [-M]]))
        rep_pw = extv.verify_external(
            P1, q1, A_pw, np.array([-2.0, 0.0, 0.0]), [("pow", 0.5)],
            [0.0], [0.0, 0.0, 0.0], [0.5, 0.5, 1.0 + eps_m], "PrimalInfeasible"
        )
        assert_verdict(f"pow_proj_stationarity_M=2^{m_pow}", rep_pw, "FAIL", is_adversarial=True)
        rep_gp = extv.verify_external(
            P1, q1, A_pw, np.array([-2.0, 0.0, 0.0]), [("genpow", ([0.5, 0.5], 1))],
            [0.0], [0.0, 0.0, 0.0], [0.5, 0.5, 1.0 + eps_m], "PrimalInfeasible"
        )
        assert_verdict(f"genpow_proj_stationarity_M=2^{m_pow}", rep_gp, "FAIL", is_adversarial=True)

    # 12d. ExpCone scaled-matrix counterexample:
    #      Dual K_exp*: u=0, v>=0, w>=0. Take z = [0, 1, -eps_m], A = [0, 1, M]^T, b = [0, -1, 0]^T.
    #      Feasible (x=-1, s=[0, 0, M] in K_exp)! A^T z = 0, -b^T z = 1, YET Pi(z) = [0,1,0] -> A^T Pi(z) = 1.0!
    for m_pow in (20, 24):
        M = float(2 ** m_pow)
        eps_m = 1.0 / M
        A_ex = sp.csc_matrix(np.array([[0.0], [1.0], [M]]))
        rep_ex = extv.verify_external(
            P1, q1, A_ex, np.array([0.0, -1.0, 0.0]), [("exp", None)],
            [0.0], [0.0, 0.0, 0.0], [0.0, 1.0, -eps_m], "PrimalInfeasible"
        )
        assert_verdict(f"exp_proj_stationarity_M=2^{m_pow}", rep_ex, "FAIL", is_adversarial=True)

    # 12e. Valid SOC/PSD PrimalInfeasible ray with tiny 1e-13 boundary dust STILL PASSES!
    A_soc_ok = sp.csc_matrix(np.array([[0.0], [0.0], [0.0]]))
    rep_soc_ok = extv.verify_external(
        P1, q1, A_soc_ok, np.array([-1.0, 0.0, 0.0]), [("soc", 3)],
        [0.0], [0.0, 0.0, 0.0], [1.0, 1.0 + 1e-13, 0.0], "PrimalInfeasible"
    )
    total_valid_checks += 1
    if not rep_soc_ok["strict_pass"]:
        failures.append(f"valid_soc_dust_primal_ray failed: {rep_soc_ok}")

    print(
        f"[ADVERSARIAL VERIFIER SUITE] adversarial_cases={total_adversarial_bad}, "
        f"false_PASS={false_pass_count}/{total_adversarial_bad}, "
        f"valid_invariance_checks={total_valid_checks}, failures={len(failures)}"
    )
    if failures:
        for f in failures[:20]:
            print("  " + f, file=sys.stderr)
        return 1
    assert total_adversarial_bad >= 100, f"Expected >= 100 adversarial cases, got {total_adversarial_bad}"
    return 0


if __name__ == "__main__":
    sys.exit(main())
