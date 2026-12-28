#!/usr/bin/env python3
"""Theorem 1 for PC-151: Exact MSSM anomaly cancellation (including Witten SU(2)
global anomaly), Yukawa holomorphy, R-parity and B/L-violating superpotential
operators, 1-loop Coleman-Weinberg quadratic-divergence cancellation & soft-breaking
logarithmic Higgs mass shift, and 1-loop gauge coupling unification (SM vs MSSM
vs MSSM + N_5 GMSB messengers) evaluated with 80-dps Arb interval arithmetic.
"""
from __future__ import annotations

import json
import os
import sys

if not __debug__ or sys.flags.optimize != 0:
    raise SystemExit("ERROR: python3 -O / PYTHONOPTIMIZE is refused.")

import sympy as sp
from flint import arb, ctx

ctx.dps = 80

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
OUT = os.path.join(ROOT, "results", "results_t1.json")


def arb_log10(x: arb) -> arb:
    return x.log() / arb(10).log()


def arb_dict(x: arb, digits: int = 16) -> dict:
    return {
        "mid": float(x.mid()),
        "rad": float(x.rad()),
        "str": x.str(digits, radius=False),
    }


def compute_anomalies(n_gen: sp.Expr, include_hd: bool) -> dict:
    """Compute all 5 perturbative anomalies + Witten global SU(2)_L doublet count.
    Each entry: (name, d3, d2, Y, A3, T3, T2, multiplicity)."""
    reps = [
        ("Q", 3, 2, sp.Rational(1, 6), 1, sp.Rational(1, 2), sp.Rational(1, 2), n_gen),
        ("u_c", 3, 1, sp.Rational(-2, 3), -1, sp.Rational(1, 2), 0, n_gen),
        ("d_c", 3, 1, sp.Rational(1, 3), -1, sp.Rational(1, 2), 0, n_gen),
        ("L", 1, 2, sp.Rational(-1, 2), 0, 0, sp.Rational(1, 2), n_gen),
        ("e_c", 1, 1, sp.Rational(1, 1), 0, 0, 0, n_gen),
        ("H_u", 1, 2, sp.Rational(1, 2), 0, 0, sp.Rational(1, 2), sp.Integer(1)),
    ]
    if include_hd:
        reps.append(("H_d", 1, 2, sp.Rational(-1, 2), 0, 0, sp.Rational(1, 2), sp.Integer(1)))

    su3_3 = sp.simplify(sum(m * d2 * A3 for _, d3, d2, Y, A3, T3, T2, m in reps))
    su3_2_y = sp.simplify(sum(m * d2 * T3 * Y for _, d3, d2, Y, A3, T3, T2, m in reps))
    su2_2_y = sp.simplify(sum(m * d3 * T2 * Y for _, d3, d2, Y, A3, T3, T2, m in reps))
    y_3 = sp.simplify(sum(m * d3 * d2 * Y**3 for _, d3, d2, Y, A3, T3, T2, m in reps))
    grav_2_y = sp.simplify(sum(m * d3 * d2 * Y for _, d3, d2, Y, A3, T3, T2, m in reps))
    n_doublets = sp.simplify(sum(m * d3 for _, d3, d2, Y, A3, T3, T2, m in reps if d2 == 2))
    return {
        "SU3_cubed": str(su3_3),
        "SU3_sq_U1Y": str(su3_2_y),
        "SU2_sq_U1Y": str(su2_2_y),
        "U1Y_cubed": str(y_3),
        "grav_sq_U1Y": str(grav_2_y),
        "Witten_SU2_doublets": str(n_doublets),
    }


def main() -> None:
    os.makedirs(os.path.dirname(OUT), exist_ok=True)

    # 1. Exact Anomaly Cancellation (symbolic N_g and N_g = 3)
    Ng = sp.Symbol("N_g", integer=True, positive=True)
    anom_1h_ng3 = compute_anomalies(sp.Integer(3), include_hd=False)
    anom_2h_ng3 = compute_anomalies(sp.Integer(3), include_hd=True)
    anom_2h_sym = compute_anomalies(Ng, include_hd=True)

    assert anom_1h_ng3["SU2_sq_U1Y"] == "1/4"
    assert anom_1h_ng3["U1Y_cubed"] == "1/4"
    assert anom_1h_ng3["grav_sq_U1Y"] == "1"
    assert anom_1h_ng3["Witten_SU2_doublets"] == "13"

    for k in ["SU3_cubed", "SU3_sq_U1Y", "SU2_sq_U1Y", "U1Y_cubed", "grav_sq_U1Y"]:
        assert anom_2h_ng3[k] == "0"
        assert anom_2h_sym[k] == "0"
    assert anom_2h_ng3["Witten_SU2_doublets"] == "14"
    assert anom_2h_sym["Witten_SU2_doublets"] == "4*N_g + 2"
    # Evenness for all integer N_g
    assert sp.simplify(sp.sympify(anom_2h_sym["Witten_SU2_doublets"], locals={"N_g": Ng}) / 2 - (2 * Ng + 1)) == 0

    # 2. Yukawa holomorphy hypercharge checks
    Y = {
        "Q": sp.Rational(1, 6),
        "u_c": sp.Rational(-2, 3),
        "d_c": sp.Rational(1, 3),
        "L": sp.Rational(-1, 2),
        "e_c": sp.Rational(1, 1),
        "H_u": sp.Rational(1, 2),
        "H_d": sp.Rational(-1, 2),
    }
    holomorphy = {
        "Y_QuH_u": str(Y["Q"] + Y["u_c"] + Y["H_u"]),
        "Y_QdH_u_forbidden": str(Y["Q"] + Y["d_c"] + Y["H_u"]),
        "Y_LeH_u_forbidden": str(Y["L"] + Y["e_c"] + Y["H_u"]),
        "Y_QdH_d": str(Y["Q"] + Y["d_c"] + Y["H_d"]),
        "Y_LeH_d": str(Y["L"] + Y["e_c"] + Y["H_d"]),
        "Y_HuHd_mu_term": str(Y["H_u"] + Y["H_d"]),
    }
    assert holomorphy["Y_QuH_u"] == "0"
    assert holomorphy["Y_QdH_u_forbidden"] == "1"
    assert holomorphy["Y_LeH_u_forbidden"] == "1"
    assert holomorphy["Y_QdH_d"] == "0"
    assert holomorphy["Y_LeH_d"] == "0"
    assert holomorphy["Y_HuHd_mu_term"] == "0"

    # 3. R-parity charges & gauge-invariant RPV operator catalog (N_g = 3)
    # Matter parity P_M = (-1)^{3(B-L)}; R_p = P_M * (-1)^{2s}. For superfields, P_M of scalar component:
    fields_BL = {
        "Q": (sp.Rational(1, 3), sp.Integer(0)),
        "u_c": (sp.Rational(-1, 3), sp.Integer(0)),
        "d_c": (sp.Rational(-1, 3), sp.Integer(0)),
        "L": (sp.Integer(0), sp.Integer(1)),
        "e_c": (sp.Integer(0), sp.Integer(-1)),
        "H_u": (sp.Integer(0), sp.Integer(0)),
        "H_d": (sp.Integer(0), sp.Integer(0)),
    }

    def op_check(fs: list[str]) -> dict:
        ytot = sum(Y[f] for f in fs)
        btot = sum(fields_BL[f][0] for f in fs)
        ltot = sum(fields_BL[f][1] for f in fs)
        pm = int((-1) ** int(3 * (btot - ltot)))
        assert ytot == 0
        return {"Y": str(ytot), "delta_B": str(btot), "delta_L": str(ltot), "matter_parity": pm}

    # For fermion (s=1/2) vs scalar (s=0): SM particles all have R_p = +1; superpartners have R_p = -1.
    rp_fields = {}
    for name, (b, l) in fields_BL.items():
        pm = int((-1) ** int(3 * (b - l)))
        if name in {"H_u", "H_d"}:
            # Higgs scalar s=0, higgsino fermion s=1/2
            rp_fields[name] = {"P_M": pm, "R_p_scalar_Higgs": pm, "R_p_fermion_higgsino": -pm}
            assert pm == 1
        else:
            # Matter fermion s=1/2, sfermion scalar s=0
            rp_fields[name] = {"P_M": pm, "R_p_fermion_SM": -pm, "R_p_scalar_sfermion": pm}
            assert -pm == 1

    operators = {
        "Q_u_c_H_u": op_check(["Q", "u_c", "H_u"]),
        "Q_d_c_H_d": op_check(["Q", "d_c", "H_d"]),
        "L_e_c_H_d": op_check(["L", "e_c", "H_d"]),
        "H_u_H_d": op_check(["H_u", "H_d"]),
        "kappa_L_H_u": op_check(["L", "H_u"]),
        "lambda_L_L_e_c": op_check(["L", "L", "e_c"]),
        "lambda_p_L_Q_d_c": op_check(["L", "Q", "d_c"]),
        "lambda_pp_u_c_d_c_d_c": op_check(["u_c", "d_c", "d_c"]),
    }
    for k in ["Q_u_c_H_u", "Q_d_c_H_d", "L_e_c_H_d", "H_u_H_d"]:
        assert operators[k]["matter_parity"] == 1
    for k in ["kappa_L_H_u", "lambda_L_L_e_c", "lambda_p_L_Q_d_c", "lambda_pp_u_c_d_c_d_c"]:
        assert operators[k]["matter_parity"] == -1
    # Check antisymmetry counts for N_g = 3
    n3 = 3
    rpv_param_counts = {
        "kappa_i": n3,
        "lambda_ijk_antisym_ij": n3 * (n3 - 1) // 2 * n3,
        "lambda_p_ijk": n3**3,
        "lambda_pp_ijk_antisym_jk": n3 * n3 * (n3 - 1) // 2,
    }
    rpv_param_counts["total_complex_couplings"] = sum(rpv_param_counts.values())
    assert rpv_param_counts["total_complex_couplings"] == 48

    # Dimension-4 proton decay mediator: u_c d_c d_c + L Q d_c -> delta_B = 1, delta_L = 1
    assert sp.Rational(operators["lambda_p_L_Q_d_c"]["delta_L"]) == 1
    assert sp.Rational(operators["lambda_pp_u_c_d_c_d_c"]["delta_B"]) == -1

    # 4. Coleman-Weinberg 1-loop quadratic-divergence cancellation & soft-breaking log shift
    phi, yt, mQ2, mU2, At, Lam, MS2, Nc = sp.symbols(
        "phi y_t m_Q2 m_U2 A_t Lambda M_S2 N_c", positive=True, real=True
    )
    mt2_phi = yt**2 * phi**2 / 2
    M_stop_sq = sp.Matrix([
        [mQ2 + yt**2 * phi**2 / 2, yt * At * phi / sp.sqrt(2)],
        [yt * At * phi / sp.sqrt(2), mU2 + yt**2 * phi**2 / 2],
    ])
    # Quad term: (Lambda^2 / (32 pi^2)) * [2*Nc*Tr(M_stop^2) - 4*Nc*m_t^2]
    str_m2 = sp.simplify(2 * Nc * M_stop_sq.trace() - 4 * Nc * mt2_phi)
    quad_coeff_phi2 = sp.simplify(sp.diff(str_m2, phi, 2))
    assert quad_coeff_phi2 == 0

    # Log term (coefficient of ln(Lambda^2/M_S^2)):
    # V_log = -(1 / (64 pi^2)) * [2*Nc*Tr(M_stop^4) - 4*Nc*m_t^4] * ln(Lambda^2/M_S^2)
    # Soft shift to m_Hu^2 is d^2 V_log / d phi^2 at phi = 0!
    str_m4 = sp.simplify(2 * Nc * (M_stop_sq**2).trace() - 4 * Nc * mt2_phi**2)
    log_coeff_at_0 = sp.simplify(-(1 / (64 * sp.pi**2)) * sp.diff(str_m4, phi, 2).subs(phi, 0))
    # With Nc = 3:
    log_coeff_nc3 = sp.simplify(log_coeff_at_0.subs(Nc, 3))
    expected_log_coeff = -3 * yt**2 * (mQ2 + mU2 + At**2) / (16 * sp.pi**2)
    assert sp.simplify(log_coeff_nc3 - expected_log_coeff) == 0

    # Check exact cancellation in unbroken SUSY limit (mQ2 = mU2 = At = 0)
    assert log_coeff_nc3.subs({mQ2: 0, mU2: 0, At: 0}) == 0

    # 5. Exact 1-loop beta-function coefficients (GUT normalization g_1^2 = (5/3) g'^2)
    # Convention: d(alpha_a^-1)/dt = -b_a / (2 pi), where t = ln(mu / mu_0)
    # SM: b_a = -(11/3) C_2(G_a) + (2/3) sum_Weyl T(R_a) + (1/3) sum_complex_scalar T(R_a)
    # MSSM: b_a = -3 C_2(G_a) + sum_chiral T(R_a)
    # Per generation Dynkin indices (T_1 = (3/5) d3 d2 Y^2, T_2 = d3 * T(R2), T_3 = d2 * T(R3)):
    gen_fields = [
        (3, 2, sp.Rational(1, 6)),
        (3, 1, sp.Rational(-2, 3)),
        (3, 1, sp.Rational(1, 3)),
        (1, 2, sp.Rational(-1, 2)),
        (1, 1, sp.Rational(1, 1)),
    ]

    def T_gen(a: int) -> sp.Rational:
        tot = sp.Rational(0)
        for d3, d2, y in gen_fields:
            if a == 1:
                tot += sp.Rational(3, 5) * d3 * d2 * y**2
            elif a == 2:
                tot += d3 * (sp.Rational(1, 2) if d2 == 2 else 0)
            else:
                tot += d2 * (sp.Rational(1, 2) if d3 == 3 else 0)
        return sp.simplify(tot)

    T_f_gen = [T_gen(1), T_gen(2), T_gen(3)]
    assert T_f_gen == [sp.Integer(2), sp.Integer(2), sp.Integer(2)]  # Complete SU(5) multiplets!

    C2G = [sp.Integer(0), sp.Integer(2), sp.Integer(3)]
    T_H_doublet = [sp.Rational(3, 5) * 2 * sp.Rational(1, 4), sp.Rational(1, 2), sp.Integer(0)]
    b_SM = [
        sp.simplify(-sp.Rational(11, 3) * C2G[i] + sp.Rational(2, 3) * 3 * T_f_gen[i] + sp.Rational(1, 3) * T_H_doublet[i])
        for i in range(3)
    ]
    b_MSSM = [
        sp.simplify(-3 * C2G[i] + 3 * T_f_gen[i] + 2 * T_H_doublet[i])
        for i in range(3)
    ]
    assert b_SM == [sp.Rational(41, 10), sp.Rational(-19, 6), sp.Integer(-7)]
    assert b_MSSM == [sp.Rational(33, 5), sp.Integer(1), sp.Integer(-3)]

    B_SM = sp.simplify((b_SM[1] - b_SM[2]) / (b_SM[0] - b_SM[1]))
    B_MSSM = sp.simplify((b_MSSM[1] - b_MSSM[2]) / (b_MSSM[0] - b_MSSM[1]))
    assert B_SM == sp.Rational(115, 218)
    assert B_MSSM == sp.Rational(5, 7)

    # GMSB messenger 5 + 5bar invariance: Delta b_a = N_5 for a = 1, 2, 3
    N5 = sp.Symbol("N_5", integer=True, positive=True)
    T_5_plus_5bar = [
        sp.Rational(3, 5) * (3 * sp.Rational(1, 9) + 2 * sp.Rational(1, 4)) * 2,
        sp.Rational(1, 2) * 2,
        sp.Rational(1, 2) * 2,
    ]
    assert T_5_plus_5bar == [sp.Integer(1), sp.Integer(1), sp.Integer(1)]
    b_GMSB = [b_MSSM[i] + N5 * T_5_plus_5bar[i] for i in range(3)]
    B_GMSB = sp.simplify((b_GMSB[1] - b_GMSB[2]) / (b_GMSB[0] - b_GMSB[1]))
    assert B_GMSB == sp.Rational(5, 7)

    # 6. 80-dps Arb 1-loop gauge coupling unification at PDG 2026 MSbar M_Z inputs
    mZ_GeV = arb("91.1879")
    inv_alpha_em_mZ = arb("127.930")
    inv_alpha_em_mZ_iv = arb("127.930", "0.008")
    sin2_tW_iv = arb("0.23122", "0.00006")
    alpha_s_iv = arb("0.1180", "0.0009")

    def unify_1loop(b_vec: list[sp.Rational], inv_aem: arb, s2w: arb, as_mZ: arb) -> dict:
        b = [arb(int(x.p)) / arb(int(x.q)) for x in b_vec]
        a1_inv = arb(3) / arb(5) * (arb(1) - s2w) * inv_aem
        a2_inv = s2w * inv_aem
        a3_inv = arb(1) / as_mZ
        B_exp = (a2_inv - a3_inv) / (a1_inv - a2_inv)
        B_th = (b[1] - b[2]) / (b[0] - b[1])
        # t_GUT = 2 pi (a1_inv - a2_inv) / (b1 - b2)
        t_GUT = 2 * arb.pi() * (a1_inv - a2_inv) / (b[0] - b[1])
        M_GUT = mZ_GeV * t_GUT.exp()
        log10_MGUT = arb_log10(M_GUT)
        a_GUT_inv = a1_inv - b[0] / (2 * arb.pi()) * t_GUT
        # Predicted alpha_s(m_Z) from exact unification with (a1, a2)
        a3_inv_pred = a_GUT_inv + b[2] / (2 * arb.pi()) * t_GUT
        as_pred = arb(1) / a3_inv_pred
        # Predicted sin^2(theta_W) from (a_em, a_s)
        # a1_inv - a3_inv = (b1-b3)/(b2-b3) * (a2_inv - a3_inv) -> linear in s2w
        R13_23 = (b[0] - b[2]) / (b[1] - b[2])
        # (3/5)(1-s2w) aem_inv - a3_inv = R13_23 * (s2w aem_inv - a3_inv)
        s2w_pred = (arb(3) / arb(5) * inv_aem + (R13_23 - arb(1)) * a3_inv) / (
            (R13_23 + arb(3) / arb(5)) * inv_aem
        )
        return {
            "a1_inv_mZ": arb_dict(a1_inv),
            "a2_inv_mZ": arb_dict(a2_inv),
            "a3_inv_mZ": arb_dict(a3_inv),
            "B_exp": arb_dict(B_exp),
            "B_theory": arb_dict(B_th),
            "B_rel_diff": float(abs(B_exp.mid() - B_th.mid()) / B_th.mid()),
            "M_GUT_GeV": arb_dict(M_GUT),
            "log10_M_GUT_GeV": arb_dict(log10_MGUT),
            "alpha_GUT_inv": arb_dict(a_GUT_inv),
            "alpha_s_mZ_pred": arb_dict(as_pred),
            "sin2_thetaW_pred": arb_dict(s2w_pred),
            "a3_inv_miss_at_MGUT": arb_dict(a3_inv - b[2] / (2 * arb.pi()) * t_GUT - a_GUT_inv),
        }

    u_sm_pt = unify_1loop(b_SM, arb("127.930"), arb("0.23122"), arb("0.1180"))
    u_mssm_pt = unify_1loop(b_MSSM, arb("127.930"), arb("0.23122"), arb("0.1180"))
    u_mssm_iv = unify_1loop(b_MSSM, inv_alpha_em_mZ_iv, sin2_tW_iv, alpha_s_iv)
    u_sm_iv = unify_1loop(b_SM, inv_alpha_em_mZ_iv, sin2_tW_iv, alpha_s_iv)

    # Also test exact 1-loop MSSM running from M_SUSY = 1 TeV (with SM below 1 TeV)
    M_SUSY = arb("1000.0")
    t_S = (M_SUSY / mZ_GeV).log()
    a1_mZ = arb(3) / arb(5) * (arb(1) - arb("0.23122")) * inv_alpha_em_mZ
    a2_mZ = arb("0.23122") * inv_alpha_em_mZ
    a3_mZ = arb(1) / arb("0.1180")
    bSM_a = [arb(int(x.p)) / arb(int(x.q)) for x in b_SM]
    bMS_a = [arb(int(x.p)) / arb(int(x.q)) for x in b_MSSM]
    a_MS = [a1_mZ - bSM_a[0] / (2 * arb.pi()) * t_S,
            a2_mZ - bSM_a[1] / (2 * arb.pi()) * t_S,
            a3_mZ - bSM_a[2] / (2 * arb.pi()) * t_S]
    t_GUT_1TeV = 2 * arb.pi() * (a_MS[0] - a_MS[1]) / (bMS_a[0] - bMS_a[1])
    M_GUT_1TeV = M_SUSY * t_GUT_1TeV.exp()
    a_GUT_inv_1TeV = a_MS[0] - bMS_a[0] / (2 * arb.pi()) * t_GUT_1TeV
    as_pred_1TeV = arb(1) / (a_GUT_inv_1TeV + bMS_a[2] / (2 * arb.pi()) * t_GUT_1TeV + bSM_a[2] / (2 * arb.pi()) * t_S)

    # Perturbativity bound on N_5 messenger pairs (at M_mess = 1e5 GeV, no Landau pole below M_GUT)
    # Using a_GUT_inv(M_mess -> M_GUT) = a_GUT_inv_no_mess - N_5/(2 pi)*ln(M_GUT/M_mess) > 0
    M_mess_bench = arb("1e5")
    ln_ratio_mess = (arb(u_mssm_pt["M_GUT_GeV"]["mid"]) / M_mess_bench).log()
    n5_max_bench = float(arb(u_mssm_pt["alpha_GUT_inv"]["mid"]) * 2 * arb.pi() / ln_ratio_mess)

    # Sanity checks
    assert u_sm_pt["B_rel_diff"] > 0.35
    assert u_mssm_pt["B_rel_diff"] < 0.02
    assert 15.8 < u_mssm_pt["log10_M_GUT_GeV"]["mid"] < 16.5
    assert 24.0 < u_mssm_pt["alpha_GUT_inv"]["mid"] < 25.0

    result = {
        "theorem": "T1_anomalies_holomorphy_rparity_unification",
        "inputs_MSbar_mZ": {
            "mZ_GeV": 91.1879,
            "alpha_em_inv_mZ": 127.930,
            "alpha_em_inv_mZ_unc": 0.008,
            "sin2_thetaW_mZ": 0.23122,
            "sin2_thetaW_mZ_unc": 0.00006,
            "alpha_s_mZ": 0.1180,
            "alpha_s_mZ_unc": 0.0009,
        },
        "anomaly_cancellation": {
            "single_higgsino_Hu_only_Ng3": anom_1h_ng3,
            "MSSM_two_higgsino_Ng3": anom_2h_ng3,
            "MSSM_two_higgsino_symbolic_Ng": anom_2h_sym,
            "all_six_pass_with_two_higgsinos": True,
        },
        "yukawa_holomorphy": holomorphy,
        "r_parity_and_rpv": {
            "field_charges": rp_fields,
            "operators": operators,
            "rpv_parameter_counts_Ng3": rpv_param_counts,
        },
        "coleman_weinberg_1loop": {
            "quadratic_divergence_phi2_coeff": str(quad_coeff_phi2),
            "soft_log_Lambda2_coeff_Nc3": str(log_coeff_nc3),
            "soft_log_Lambda_coeff_Nc3": str(sp.simplify(2 * log_coeff_nc3)),
            "vanishes_in_unbroken_SUSY": True,
        },
        "beta_functions_1loop": {
            "T_per_generation_GUT": [str(x) for x in T_f_gen],
            "b_SM": [str(x) for x in b_SM],
            "b_MSSM": [str(x) for x in b_MSSM],
            "b_GMSB_N5": [str(x) for x in b_GMSB],
            "B_SM_exact": str(B_SM),
            "B_MSSM_exact": str(B_MSSM),
            "B_GMSB_N5_exact": str(B_GMSB),
        },
        "gauge_unification_1loop_arb80": {
            "SM_central": u_sm_pt,
            "SM_interval": u_sm_iv,
            "MSSM_from_mZ_central": u_mssm_pt,
            "MSSM_from_mZ_interval": u_mssm_iv,
            "MSSM_MSUSY_1TeV": {
                "M_SUSY_GeV": 1000.0,
                "M_GUT_GeV": arb_dict(M_GUT_1TeV),
                "log10_M_GUT_GeV": arb_dict(arb_log10(M_GUT_1TeV)),
                "alpha_GUT_inv": arb_dict(a_GUT_inv_1TeV),
                "alpha_s_mZ_pred": arb_dict(as_pred_1TeV),
            },
            "GMSB_N5_max_at_1e5GeV_perturbativity": n5_max_bench,
        },
    }

    with open(OUT, "w", encoding="utf-8") as f:
        json.dump(result, f, indent=2)
        f.write("\n")

    print(f"T1 OK -> {OUT}")
    print(f"  B_SM={B_SM} ({float(B_SM):.6f}), B_MSSM={B_MSSM} ({float(B_MSSM):.6f}), B_exp={u_mssm_pt['B_exp']['mid']:.6f}")
    print(f"  MSSM(mZ): log10(M_GUT/GeV)={u_mssm_pt['log10_M_GUT_GeV']['mid']:.4f}, a_GUT^-1={u_mssm_pt['alpha_GUT_inv']['mid']:.4f}, alpha_s_pred={u_mssm_pt['alpha_s_mZ_pred']['mid']:.5f}")
    print(f"  MSSM(1TeV): log10(M_GUT/GeV)={float(arb_log10(M_GUT_1TeV).mid()):.4f}, alpha_s_pred={float(as_pred_1TeV.mid()):.5f}")
    print(f"  GMSB N5_max(1e5 GeV)={n5_max_bench:.3f}")


if __name__ == "__main__":
    main()
