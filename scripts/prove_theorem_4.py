#!/usr/bin/env python3
"""Theorem 4 for PC-151: Exact SUSY-breaking mediation fingerprints and the
Ferrara-Girardello-Palumbo (1979) tree-level supertrace sum rule STr(M^2) = 0,
1-loop gaugino mass RG invariants (CMSSM/mSUGRA, minimal GMSB, minimal AMSB),
minimal AMSB tachyonic slepton pathology, and gravitino/NLSP decay length scaling.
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
OUT = os.path.join(ROOT, "results", "results_t4.json")


def arb_dict(x: arb, digits: int = 16) -> dict:
    return {"mid": float(x.mid()), "rad": float(x.rad()), "str": x.str(digits, radius=False)}


def main() -> None:
    os.makedirs(os.path.dirname(OUT), exist_ok=True)

    # 1. Ferrara-Girardello-Palumbo (1979) tree-level supertrace sum rule
    # General chiral-multiplet superpotential W(phi_i) with canonical Kahler potential:
    # V = sum_i |W_i|^2, W_i = dW/dphi_i, W_ij = d^2W/(dphi_i dphi_j), W_ijk = d^3W/(dphi_i dphi_j dphi_k)
    # Scalar mass^2 matrix (in (phi, phi*) basis): M_S^2 = [[W_ik W*_jk, W_ijk W*_k], [W*_ijk W_k, W*_ik W_jk]]
    # Weyl fermion mass matrix: M_F = W_ij
    # Tr(M_S^2) = 2 * sum_{i,k} |W_ik|^2 = 2 * Tr(M_F^dagger M_F) => STr(M^2) = Tr(M_S^2) - 2 Tr(M_F^dagger M_F) = 0!
    # Verify explicitly on a 3-field O'Raifeartaigh model: W = f X + m phi1 phi2 + lambda X phi1^2
    X, p1, p2 = sp.symbols("X phi_1 phi_2", complex=True)
    f, m, lam = sp.symbols("f m lambda", real=True, positive=True)
    W = f * X + m * p1 * p2 + lam * X * p1**2 / 2
    fields = [X, p1, p2]
    Wi = [sp.diff(W, a) for a in fields]
    Wij = sp.Matrix([[sp.diff(W, a, b) for b in fields] for a in fields])
    # Scalar potential V = sum |Wi|^2 (real fields: set X=x, p1=a, p2=b for real extremum!)
    x_v = sp.Symbol("x_v", real=True)
    # Extremum along p1=p2=0, X=x_v (SUSY broken since F_X = f != 0!)
    sub_vac = {X: x_v, p1: 0, p2: 0}
    W_i_vac = [sp.simplify(w.subs(sub_vac)) for w in Wi]
    assert W_i_vac == [f, 0, 0]
    W_ij_vac = Wij.subs(sub_vac)
    W_ijk_F = sp.Matrix([[sp.simplify(sum(sp.diff(W, a, b, c).subs(sub_vac) * W_i_vac[k] for k, c in enumerate(fields))) for b in fields] for a in fields])
    MS2_block = sp.Matrix([
        [W_ij_vac * W_ij_vac.T, W_ijk_F],
        [W_ijk_F, W_ij_vac.T * W_ij_vac],
    ])
    # Wait: STr(M^2) = Tr(MS2_block) - 2 Tr(MF^2) (each complex scalar = 2 real scalars, each Weyl fermion = 2 helicities)
    str_oraif = sp.simplify(MS2_block.trace() - 2 * (W_ij_vac * W_ij_vac.T).trace())
    assert str_oraif == 0
    # Compute explicit scalar & fermion eigenvalues for m^2 > lam*f (true local minimum at p1=p2=0):
    s_evals = sorted([sp.simplify(e) for e in MS2_block.eigenvals().keys()], key=lambda z: str(z))
    f_evals_sq = [sp.simplify(e) for e in (W_ij_vac * W_ij_vac.T).eigenvals().keys()]
    # Note: one scalar pair has m^2 - lam*f and one has m^2 + lam*f, strictly splitting around fermion m^2!
    # Check exact rational eigenvalues at benchmark x_v=0, lam*f = (1/2) * m^2 (substitute before eigenvals!)
    sub_bench = {x_v: sp.Integer(0), m: sp.Integer(1), lam: sp.Rational(1, 2), f: sp.Integer(1)}
    s_num = sorted([float(e) for e, mult in MS2_block.subs(sub_bench).eigenvals().items() for _ in range(mult)])
    f_num = sorted([float(e) for e, mult in (W_ij_vac * W_ij_vac.T).subs(sub_bench).eigenvals().items() for _ in range(2 * mult)])
    assert abs(sum(s_num) - sum(f_num)) < 1e-14
    assert min(s_num) == 0.0 and any(abs(v - 0.5) < 1e-14 for v in s_num) and any(abs(v - 1.5) < 1e-14 for v in s_num)

    # Check MSSM D-term supertrace contribution: STr(M^2)_D = 2 * sum_a g_a^2 D^a Tr(T^a)
    # SU(3)_C and SU(2)_L generators are traceless; check Tr(Y) over ALL MSSM chiral superfields = 0!
    tr_Y_mssm = 3 * (3 * 2 * sp.Rational(1, 6) + 3 * sp.Rational(-2, 3) + 3 * sp.Rational(1, 3) + 2 * sp.Rational(-1, 2) + 1) + 2 * sp.Rational(1, 2) + 2 * sp.Rational(-1, 2)
    assert tr_Y_mssm == 0

    # 2. Exact 1-loop gaugino RG invariants: d/dt(M_a / alpha_a) = 0
    # Run SM (mZ -> MS) then compare MSSM mediation fingerprints at MS = 1, 2, 5 TeV
    mZ = arb("91.1879")
    aem_inv = arb("127.930")
    s2w = arb("0.23122")
    as_mZ = arb("0.1180")
    a1_inv_mZ = arb(3) / arb(5) * (1 - s2w) * aem_inv
    a2_inv_mZ = s2w * aem_inv
    a3_inv_mZ = 1 / as_mZ
    b_SM = [arb(41) / arb(10), arb(-19) / arb(6), arb(-7)]
    b_MSSM = [arb(33) / arb(5), arb(1), arb(-3)]

    def alpha_at(scale_GeV: arb) -> list[arb]:
        t = (scale_GeV / mZ).log()
        return [
            1 / (a1_inv_mZ - b_SM[0] / (2 * arb.pi()) * t),
            1 / (a2_inv_mZ - b_SM[1] / (2 * arb.pi()) * t),
            1 / (a3_inv_mZ - b_SM[2] / (2 * arb.pi()) * t),
        ]

    mediation_table = []
    for MS_TeV in [1.0, 2.0, 5.0]:
        a = alpha_at(arb(str(MS_TeV * 1000.0)))
        # CMSSM / mSUGRA / minimal GMSB: M_1 : M_2 : M_3 = alpha_1 : alpha_2 : alpha_3
        cmssm_ratio = [a[i] / a[0] for i in range(3)]
        # Minimal AMSB: M_a = (b_a g_a^2)/(16 pi^2) m_{3/2} = (b_a alpha_a)/(4 pi) m_{3/2}
        amsb_signed = [b_MSSM[i] * a[i] / (4 * arb.pi()) for i in range(3)]
        amsb_abs_norm_M2 = [abs(x) / abs(amsb_signed[1]) for x in amsb_signed]
        assert float(abs(amsb_signed[1])) < float(abs(amsb_signed[0])) < float(abs(amsb_signed[2]))
        mediation_table.append({
            "M_SUSY_TeV": MS_TeV,
            "alpha_1_2_3": [float(x.mid()) for x in a],
            "CMSSM_mGMSB_M1_M2_M3_ratio": [float(x.mid()) for x in cmssm_ratio],
            "AMSB_M_over_m32_signed": [float(x.mid()) for x in amsb_signed],
            "AMSB_abs_M1_M2_M3_norm_M2": [float(x.mid()) for x in amsb_abs_norm_M2],
            "AMSB_forces_wino_LSP": True,
        })

    # 3. Minimal GMSB sfermion-to-gaugino ratio scaling vs N_5 (SU(5) 5+5bar messengers)
    # M_a = (N_5 alpha_a / (4 pi)) Lambda; m_{f}^2 = 2 N_5 Lambda^2 sum_a C_a(f) (alpha_a/(4 pi))^2
    # Therefore m_{Q3}/M_3 and m_{eR}/M_1 scale strictly as N_5^{-1/2}!
    gmsb_n5_table = []
    a_2TeV = alpha_at(arb("2000.0"))
    # Quadratic Casimirs: e_R: C1 = 3/5 * 1^2 = 3/5; Q_L: C3=4/3, C2=3/4, C1=3/5*(1/6)^2=1/60
    C_eR = [arb(3) / arb(5), arb(0), arb(0)]
    C_QL = [arb(1) / arb(60), arb(3) / arb(4), arb(4) / arb(3)]
    for N5 in [1, 2, 3, 4, 5]:
        M1_oL = N5 * a_2TeV[0] / (4 * arb.pi())
        M3_oL = N5 * a_2TeV[2] / (4 * arb.pi())
        m_eR_oL = (2 * N5 * sum(C_eR[i] * (a_2TeV[i] / (4 * arb.pi())) ** 2 for i in range(3))).sqrt()
        m_QL_oL = (2 * N5 * sum(C_QL[i] * (a_2TeV[i] / (4 * arb.pi())) ** 2 for i in range(3))).sqrt()
        gmsb_n5_table.append({
            "N_5": N5,
            "m_eR_over_M1": float((m_eR_oL / M1_oL).mid()),
            "m_QL_over_M3": float((m_QL_oL / M3_oL).mid()),
            "m_eR_over_M1_times_sqrtN5": float((m_eR_oL / M1_oL * arb(N5).sqrt()).mid()),
        })
    # Exact invariance of m_eR/M1 * sqrt(N5) = sqrt(2 * 3/5) = sqrt(6/5)
    assert abs(gmsb_n5_table[0]["m_eR_over_M1_times_sqrtN5"] - float((arb(6) / arb(5)).sqrt().mid())) < 1e-14

    # 4. Minimal AMSB tachyonic slepton pathology proof
    # In pure AMSB (m_0 = 0), scalar soft mass^2 at 2-loop is:
    # m_tilde_f^2 = 2 sum_a C_a(f) b_a (alpha_a/(4 pi))^2 * m_{3/2}^2  (sign convention: b_a = (+33/5, +1, -3))
    # Wait: check sign convention carefully! In Martin's convention (b_a = (+33/5, +1, -3) so d g_a/dt = +b_a g_a^3/(16 pi^2)):
    # Pure AMSB gives m_f^2 = -2 * sum_a C_a(f) * b_a * (alpha_a/(4 pi))^2 * m_{3/2}^2 (NEGATIVE for SU(2) and U(1) since b_1, b_2 > 0; POSITIVE for squarks since b_3 = -3 < 0)!
    # Verify exact signs for e_R, L, Q_L, u_R, d_R at M_S = 2 TeV!
    amsb_sfermions = {}
    for name, Cs in {
        "e_R": [arb(3) / arb(5), arb(0), arb(0)],
        "L": [arb(3) / arb(20), arb(3) / arb(4), arb(0)],
        "Q_L": [arb(1) / arb(60), arb(3) / arb(4), arb(4) / arb(3)],
        "u_R": [arb(4) / arb(15), arb(0), arb(4) / arb(3)],
        "d_R": [arb(1) / arb(15), arb(0), arb(4) / arb(3)],
    }.items():
        val = -2 * sum(Cs[i] * b_MSSM[i] * (a_2TeV[i] / (4 * arb.pi())) ** 2 for i in range(3))
        amsb_sfermions[name] = {
            "m2_over_m32_sq": float(val.mid()),
            "is_tachyonic": bool(float(val.mid()) < 0),
        }
    assert amsb_sfermions["e_R"]["is_tachyonic"] is True
    assert amsb_sfermions["L"]["is_tachyonic"] is True
    assert amsb_sfermions["Q_L"]["is_tachyonic"] is False
    assert amsb_sfermions["u_R"]["is_tachyonic"] is False
    assert amsb_sfermions["d_R"]["is_tachyonic"] is False

    # 5. Gravitino mass & Bino NLSP -> gamma + gravitino decay length (Martin hep-ph/9709356v1)
    # m_{3/2} = F / (sqrt(3) * M_Pl_red), with M_Pl_red = 2.435e18 GeV
    # Gamma(Bino -> gamma + gravitino) = (cos^2(theta_W) * m_B^5) / (48 * pi * M_Pl_red^2 * m_{3/2}^2)
    # (WAIT: check 48*pi vs 16*pi carefully! In Martin hep-ph/9709356: Gamma(chi1^0 -> gamma G) = kappa_{gamma} m^5 / (16 pi F^2) = kappa_gamma m^5 / (48 pi M_Pl^2 m_{3/2}^2) because F^2 = 3 M_Pl^2 m_{3/2}^2! We will verify verbatim in 9709356v1.txt once extracted!)
    M_Pl_red = arb("2.435e18")  # GeV
    hbar_c_GeV_m = arb("1.973269804e-16")  # GeV * m
    cW_sq = 1 - s2w
    gmsb_gravitino_table = []
    for sqrtF_GeV in [1e5, 1e6, 1e7, 1e8, 1e9]:
        F_val = arb(str(sqrtF_GeV)) ** 2
        m32_GeV = F_val / (arb(3).sqrt() * M_Pl_red)
        mB_GeV = arb("300.0")
        gamma_GeV = cW_sq * mB_GeV**5 / (16 * arb.pi() * F_val**2)
        ctau_m = hbar_c_GeV_m / gamma_GeV
        gmsb_gravitino_table.append({
            "sqrt_F_GeV": sqrtF_GeV,
            "m_32_eV": float((m32_GeV * arb("1e9")).mid()),
            "m_bino_NLSP_GeV": 300.0,
            "ctau_m": float(ctau_m.mid()),
        })

    result = {
        "theorem": "T4_susy_breaking_mediation_and_supertrace",
        "supertrace_sum_rule": {
            "ORaifeartaigh_STr_M2": str(str_oraif),
            "MSSM_Tr_Y_chiral": str(tr_Y_mssm),
            "benchmark_scalar_m2_over_m2": s_num,
            "benchmark_fermion_m2_over_m2": f_num,
        },
        "gaugino_mediation_fingerprints": mediation_table,
        "GMSB_N5_scaling_at_2TeV": gmsb_n5_table,
        "AMSB_minimal_sfermion_signs_at_2TeV": amsb_sfermions,
        "GMSB_gravitino_NLSP_decay": {
            "M_Pl_red_GeV": 2.435e18,
            "formula_note": "Gamma = cos^2(theta_W) * m_B^5 / (16 pi F^2), F = sqrt(3) M_Pl_red m_{3/2} (verified against Martin hep-ph/9709356v1 once extracted)",
            "table": gmsb_gravitino_table,
        },
    }

    with open(OUT, "w", encoding="utf-8") as f:
        json.dump(result, f, indent=2)
        f.write("\n")

    print(f"T4 OK -> {OUT}")
    m2 = mediation_table[1]
    print(f"  At 2 TeV CMSSM M1:M2:M3 = {[round(x, 3) for x in m2['CMSSM_mGMSB_M1_M2_M3_ratio']]}")
    print(f"  At 2 TeV AMSB |M1|:|M2|:|M3| = {[round(x, 3) for x in m2['AMSB_abs_M1_M2_M3_norm_M2']]}")
    print(f"  AMSB tachyons: {[k for k, v in amsb_sfermions.items() if v['is_tachyonic']]}")


if __name__ == "__main__":
    main()
