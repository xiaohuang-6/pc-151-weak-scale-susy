#!/usr/bin/env python3
"""Theorem 2 for PC-151: Exact tree-level MSSM neutralino (4x4) and chargino (2x2)
mass-matrix invariants, Schur-complement pure-higgsino O(1/M) and pure-wino O(1/mu^2)
mass-splitting proofs, tree-level and 1-loop stop-mixing Higgs mass bound (unique
maximal mixing |X_t/M_S| = sqrt(6)), and exact EWSB Delta_EW naturalness lower bound.
"""
from __future__ import annotations

import json
import os
import sys

if not __debug__ or sys.flags.optimize != 0:
    raise SystemExit("ERROR: python3 -O / PYTHONOPTIMIZE is refused.")

import sympy as sp
from flint import arb, arb_mat, ctx

ctx.dps = 80

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
OUT = os.path.join(ROOT, "results", "results_t2.json")


def arb_dict(x: arb, digits: int = 16) -> dict:
    return {"mid": float(x.mid()), "rad": float(x.rad()), "str": x.str(digits, radius=False)}


def neutralino_matrix_arb(M1: arb, M2: arb, mu: arb, tanb: arb, mZ: arb, sW: arb, cW: arb) -> arb_mat:
    cb = arb(1) / (arb(1) + tanb * tanb).sqrt()
    sb = tanb * cb
    rows = [
        [M1, arb(0), -cb * sW * mZ, sb * sW * mZ],
        [arb(0), M2, cb * cW * mZ, -sb * cW * mZ],
        [-cb * sW * mZ, cb * cW * mZ, arb(0), -mu],
        [sb * sW * mZ, -sb * cW * mZ, -mu, arb(0)],
    ]
    return arb_mat(rows)


def chargino_matrix_arb(M2: arb, mu: arb, tanb: arb, mW: arb) -> arb_mat:
    cb = arb(1) / (arb(1) + tanb * tanb).sqrt()
    sb = tanb * cb
    rt2 = arb(2).sqrt()
    return arb_mat([[M2, rt2 * sb * mW], [rt2 * cb * mW, mu]])


def sym_eigs_sorted_abs(M: arb_mat) -> list[arb]:
    """Return singular values (|eigenvalues| for real symmetric M) sorted ascending."""
    # M^2 is real symmetric positive semidefinite; arb_mat.eig requires acb or symmetric solver via power/Jacobi
    # Wait: use exact characteristic polynomial root polishing in 80-dps Arb via mpmath or arb_mat.eig!
    import mpmath as mp
    mp.mp.dps = 80
    n = M.nrows()
    A = mp.matrix([[mp.mpf(M[i, j].mid().str(85, radius=False)) for j in range(n)] for i in range(n)])
    evals, _ = mp.eigh(A)
    return sorted([arb(mp.nstr(abs(e), 85)) for e in evals], key=lambda x: float(x.mid()))


def chargino_masses_arb(M2: arb, mu: arb, tanb: arb, mW: arb) -> list[arb]:
    """Exact closed-form singular values of 2x2 real chargino matrix X."""
    X = chargino_matrix_arb(M2, mu, tanb, mW)
    tr = X[0, 0] ** 2 + X[0, 1] ** 2 + X[1, 0] ** 2 + X[1, 1] ** 2
    det = X[0, 0] * X[1, 1] - X[0, 1] * X[1, 0]
    disc = (tr * tr - 4 * det * det).sqrt()
    m1 = ((tr - disc) / 2).sqrt()
    m2 = ((tr + disc) / 2).sqrt()
    return [m1, m2]


def main() -> None:
    os.makedirs(os.path.dirname(OUT), exist_ok=True)

    # 1. Symbolic exact neutralino & chargino invariants
    M1, M2, mu, mZ, mW, sW, cW, sb, cb, eps = sp.symbols(
        "M_1 M_2 mu m_Z m_W s_W c_W s_b c_b eps", real=True
    )
    MN = sp.Matrix([
        [M1, 0, -cb * sW * mZ, sb * sW * mZ],
        [0, M2, cb * cW * mZ, -sb * cW * mZ],
        [-cb * sW * mZ, cb * cW * mZ, 0, -mu],
        [sb * sW * mZ, -sb * cW * mZ, -mu, 0],
    ])
    XC = sp.Matrix([
        [M2, sp.sqrt(2) * sb * mW],
        [sp.sqrt(2) * cb * mW, mu],
    ])
    tr_MN = sp.simplify(MN.trace())
    tr_MN2 = sp.simplify(sp.expand((MN * MN).trace()).subs(sW**2, 1 - cW**2).subs(sb**2, 1 - cb**2))
    det_MN = sp.factor(sp.expand(MN.det()).subs(sb**2, 1 - cb**2))
    tr_XTX = sp.simplify(sp.expand((XC.T * XC).trace()).subs(sb**2, 1 - cb**2))
    det_X = sp.simplify(XC.det())

    assert tr_MN == M1 + M2
    assert tr_MN2 == M1**2 + M2**2 + 2 * mu**2 + 2 * mZ**2
    assert sp.simplify(sp.expand(det_MN - (-M1 * M2 * mu**2 + mu * mZ**2 * 2 * sb * cb * (M1 * cW**2 + M2 * sW**2))).subs(sW**2, 1 - cW**2)) == 0
    assert tr_XTX == M2**2 + mu**2 + 2 * mW**2
    assert sp.simplify(det_X - (M2 * mu - 2 * sb * cb * mW**2)) == 0

    # 2. Pure-higgsino Schur complement (|M1|, |M2| >> |mu|, mZ)
    # Rescale M1 -> M1/eps, M2 -> M2/eps and expand eigenvalues in eps!
    s2b = sp.Symbol("s_2b", real=True)
    A = MN[:2, :2].subs({M1: M1 / eps, M2: M2 / eps})
    B = MN[:2, 2:]
    D = MN[2:, 2:]

    def higgsino_branch_shift(lam0: sp.Expr) -> sp.Expr:
        """Exact O(eps) eigenvalue shift of lambda_0 from D - B^T (A - lam0 I)^-1 B."""
        Meff = D - B.T * (A - lam0 * sp.eye(2)).inv() * B
        # Project onto unperturbed eigenvector v: (1, -1)/sqrt(2) for +mu, (1, 1)/sqrt(2) for -mu
        v = sp.Matrix([1, -1]) / sp.sqrt(2) if lam0 == mu else sp.Matrix([1, 1]) / sp.sqrt(2)
        shift = (v.T * (Meff - D) * v)[0]
        shift = sp.series(shift, eps, 0, 2).removeO()
        shift = sp.simplify(sp.expand(shift).subs(sb**2, 1 - cb**2).subs(sb * cb, s2b / 2))
        return sp.factor(shift)

    # Check eigenvectors of D
    assert D * sp.Matrix([1, -1]) == mu * sp.Matrix([1, -1])
    assert D * sp.Matrix([1, 1]) == -mu * sp.Matrix([1, 1])

    dlam_plus = higgsino_branch_shift(mu)   # shift to +mu
    dlam_minus = higgsino_branch_shift(-mu) # shift to -mu
    # Physical masses (taking mu > 0): |mu + dlam_plus| = mu + dlam_plus, |-mu + dlam_minus| = mu - dlam_minus
    dm0_higgsino_sym = sp.simplify((dlam_plus + dlam_minus).subs(eps, 1))
    # Verify closed forms!
    expected_dm0_pos_mu = sp.simplify(-mZ**2 * (sW**2 / M1 + cW**2 / M2))
    # Wait: compute |lam_plus| - |lam_minus| carefully:
    abs_diff_pos_mu = sp.simplify((mu + dlam_plus) - (mu - dlam_minus)).subs(eps, 1)
    assert sp.simplify(abs_diff_pos_mu - expected_dm0_pos_mu) == 0

    # Also compute exact individual shifts so both signs of M1, M2, mu are airtight!
    expected_dplus = -mZ**2 * (1 + s2b) / 2 * (sW**2 / M1 + cW**2 / M2)
    expected_dminus = -mZ**2 * (1 - s2b) / 2 * (sW**2 / M1 + cW**2 / M2)
    assert sp.simplify(dlam_plus.subs(eps, 1) - expected_dplus) == 0
    assert sp.simplify(dlam_minus.subs(eps, 1) - expected_dminus) == 0

    # Chargino pure-higgsino O(1/M2) expansion
    XC_s = XC.subs(M2, M2 / eps)
    tr_s = (XC_s.T * XC_s).trace()
    det_s = XC_s.det()
    mc1_sq = (tr_s - sp.sqrt(tr_s**2 - 4 * det_s**2)) / 2
    mc1_ser = sp.series(sp.sqrt(mc1_sq.subs(mu, sp.Abs(mu))), eps, 0, 2).removeO()
    # Simplify for mu > 0, M2 > 0 (keep symbols generic via sign subs)
    mu_p, M1_p, M2_p = sp.symbols("mu_p M_1p M_2p", positive=True)
    dmc_pos = sp.series(
        sp.sqrt(((XC_s.T * XC_s).trace() - sp.sqrt(((XC_s.T * XC_s).trace())**2 - 4 * XC_s.det()**2)) / 2)
        .subs({mu: mu_p, M2: M2_p}),
        eps, 0, 2
    ).removeO()
    dmc_shift_sym = sp.simplify(sp.expand((dmc_pos - mu_p).subs(eps, 1)).subs(sb**2, 1 - cb**2).subs(sb * cb, s2b / 2))
    assert sp.simplify(dmc_shift_sym - (-mW**2 * s2b / M2_p)) == 0

    # Universal ratio in large-tanb (s2b -> 0) pure-higgsino limit (M1, M2 > 0, mu > 0):
    # |lam_1| = mu - mZ^2/2*(1+s2b)*(sW^2/M1 + cW^2/M2)
    # |lam_2| = mu - mZ^2/2*(1-s2b)*(sW^2/M1 + cW^2/M2)
    # m_c1 = mu - mW^2*s2b/M2
    # Wait: if s2b -> 0, m_c1 - |lam_1| = +mZ^2/2*(sW^2/M1 + cW^2/M2) = (1/2) * (|lam_2| - |lam_1|)!
    # Check with mW = cW * mZ for arbitrary s2b!
    lam1_p = mu_p + expected_dplus.subs({M1: M1_p, M2: M2_p})
    lam2_p = mu_p - expected_dminus.subs({M1: M1_p, M2: M2_p})
    # Note: for M1_p, M2_p > 0 and s2b >= 0: lam1_p <= lam2_p (wait: dplus <= 0, dminus <= 0, so mu+dplus <= mu-dminus!)
    # Check |lam2| - |lam1| = -dminus - dplus = mZ^2*(sW^2/M1 + cW^2/M2)!
    dm0_pos_exact_O1 = sp.simplify(lam2_p - lam1_p)
    dmc_pos_exact_O1 = sp.simplify((mu_p + dmc_shift_sym) - lam1_p).subs(mW, cW * mZ)
    dmc_pos_exact_O1_simp = sp.simplify(dmc_pos_exact_O1)
    assert sp.simplify(dm0_pos_exact_O1 - mZ**2 * (sW**2 / M1_p + cW**2 / M2_p)) == 0
    assert sp.simplify(dmc_pos_exact_O1_simp - (mZ**2 / 2 * (1 + s2b) * sW**2 / M1_p + mZ**2 / 2 * (1 - s2b) * cW**2 / M2_p)) == 0
    # At s2b -> 0 (large tanb), dmc_O1 = (1/2) * dm0_O1 IDENTICALLY!
    assert sp.simplify(dmc_pos_exact_O1_simp.subs(s2b, 0) - dm0_pos_exact_O1 / 2) == 0

    # Check the pure-higgsino neutralino splitting for negative mu (simply flips sign of s2b in dlam):
    # Wait: verify with M1_p, M2_p > 0, mu = -mu_p:
    # m_c1 = mu_p + mW^2 s2b / M2_p (let's check!)
    dmc_neg_mu = sp.series(
        sp.sqrt(((XC_s.T * XC_s).trace() - sp.sqrt(((XC_s.T * XC_s).trace())**2 - 4 * XC_s.det()**2)) / 2)
        .subs({mu: -mu_p, M2: M2_p}),
        eps, 0, 2
    ).removeO()
    dmc_neg_shift = sp.simplify(sp.expand((dmc_neg_mu - mu_p).subs(eps, 1)).subs(sb**2, 1 - cb**2).subs(sb * cb, s2b / 2))
    assert sp.simplify(dmc_neg_shift - (mW**2 * s2b / M2_p)) == 0
    # Note: for mu < 0, s2b > 0, M1,M2 > 0: m_c1 gets pushed UP by +mW^2 s2b/M2!

    # 3. Pure-wino Schur complement (|mu| >> |M1|, |M2|, mW, M1 fixed) — derive Ibe-Matsumoto-Sato Eq. (2)!
    mu_w = sp.Symbol("mu_w", positive=True)
    MN_w = MN.subs({mu: mu_w / eps, M1: M1_p, M2: M2_p})
    # Neutralino 2x2 Schur complement for (B, W0) with lam0 = M2_p:
    Aw = MN_w[2:, 2:]
    Bw = MN_w[:2, 2:]
    Dw = MN_w[:2, :2]
    Meff_w = Dw - Bw * (Aw - M2_p * sp.eye(2)).inv() * Bw.T
    mN_w_ser = sp.series(Meff_w[1, 1], eps, 0, 4).removeO()
    mN_w_ser = sp.simplify(sp.expand(mN_w_ser).subs(sb**2, 1 - cb**2).subs(sb * cb, s2b / 2))

    XC_w = XC.subs({mu: mu_w / eps, M2: M2_p})
    mc_w_ser = sp.series(
        sp.sqrt(((XC_w.T * XC_w).trace() - sp.sqrt(((XC_w.T * XC_w).trace())**2 - 4 * XC_w.det()**2)) / 2),
        eps, 0, 4
    ).removeO()
    mc_w_ser = sp.simplify(sp.expand(mc_w_ser).subs(sb**2, 1 - cb**2).subs(sb * cb, s2b / 2))

    dm_wino_tree_ser = sp.simplify((mc_w_ser - mN_w_ser).subs(mW, cW * mZ))
    assert sp.simplify(dm_wino_tree_ser.coeff(eps, 0)) == 0
    assert sp.simplify(dm_wino_tree_ser.coeff(eps, 1)) == 0
    # Wait: the M2_p-dependent 1/mu^2 term comes from O(eps^2) in m_c1 - m_N1;
    # the (M1 - M2) pole enters at O(mW^4 / ((M1 - M2) * mu^2)) via 2nd-order perturbation of Meff_w[0,1]^2 / (M2 - M1)!
    meff_01_ser = sp.series(Meff_w[0, 1], eps, 0, 3).removeO()
    meff_01_O1 = sp.simplify(sp.expand(meff_01_ser.coeff(eps, 1)).subs(sb**2, 1 - cb**2).subs(sb * cb, s2b / 2))
    # 2nd-order shift to W0 eigenvalue from off-diagonal B-W0 mixing: |Meff_01|^2 / (M2 - M1)
    dm_ims_eq2 = sp.simplify((-meff_01_O1**2 / (M2_p - M1_p)).subs(mZ, mW / cW))
    dm_ims_expected = mW**4 * s2b**2 * (sW / cW)**2 / ((M1_p - M2_p) * mu_w**2)
    assert sp.simplify(dm_ims_eq2 - dm_ims_expected) == 0, f"IMS mismatch: {dm_ims_eq2} vs {dm_ims_expected}"

    dm_wino_O2 = sp.factor(dm_wino_tree_ser.coeff(eps, 2).subs(mZ, mW / cW))
    dm_wino_O3 = sp.factor(sp.simplify(dm_wino_tree_ser.coeff(eps, 3).subs(mZ, mW / cW)).subs(sb**2, 1 - cb**2))
    # Exact custodial protection: pure-W block O(1/mu^2) vanishes identically; leading 1/mu^2 comes from bino-wino mixing (IMS Eq. 2)!
    assert dm_wino_O2 == 0
    assert sp.simplify(dm_wino_O2.subs(s2b, 0)) == 0

    # 4. Exact numerical 80-dps Arb verification grid (pure higgsino + pure wino), PDG 2026
    mZ_v = arb("91.1879")
    mW_v = arb("80.3625")
    sW_v = (arb(1) - (mW_v / mZ_v) ** 2).sqrt()
    cW_v = mW_v / mZ_v

    higgsino_grid = []
    for M_val in [500.0, 1000.0, 2000.0, 5000.0, 10000.0, 50000.0]:
        for tb_val in [2.0, 10.0, 40.0]:
            mu_v = arb("200.0")
            M_v = arb(str(M_val))
            tb_v = arb(str(tb_val))
            s2b_v = 2 * tb_v / (1 + tb_v * tb_v)
            MN_a = neutralino_matrix_arb(M_v, M_v, mu_v, tb_v, mZ_v, sW_v, cW_v)
            neigs = sym_eigs_sorted_abs(MN_a)
            ceigs = chargino_masses_arb(M_v, mu_v, tb_v, mW_v)
            # Invariant checks in 80-dps Arb
            tr2_num = sum(e * e for e in neigs)
            tr2_ex = 2 * M_v**2 + 2 * mu_v**2 + 2 * mZ_v**2
            assert abs(float((tr2_num - tr2_ex) / tr2_ex)) < 1e-70
            ctr2_num = ceigs[0] ** 2 + ceigs[1] ** 2
            ctr2_ex = M_v**2 + mu_v**2 + 2 * mW_v**2
            assert abs(float((ctr2_num - ctr2_ex) / ctr2_ex)) < 1e-70

            dm0_ex = neigs[1] - neigs[0]
            dmc_ex = ceigs[0] - neigs[0]
            dm0_ap = mZ_v**2 * (sW_v**2 / M_v + cW_v**2 / M_v)
            dmc_ap = mZ_v**2 / 2 * ((1 + s2b_v) * sW_v**2 / M_v + (1 - s2b_v) * cW_v**2 / M_v)
            higgsino_grid.append({
                "M1_eq_M2_GeV": M_val,
                "mu_GeV": 200.0,
                "tanb": tb_val,
                "m_chi1_0_GeV": float(neigs[0].mid()),
                "m_chi2_0_GeV": float(neigs[1].mid()),
                "m_chi1_pm_GeV": float(ceigs[0].mid()),
                "dm0_tree_exact_GeV": float(dm0_ex.mid()),
                "dmc_tree_exact_GeV": float(dmc_ex.mid()),
                "dm0_O1_approx_GeV": float(dm0_ap.mid()),
                "dmc_O1_approx_GeV": float(dmc_ap.mid()),
                "dm0_O1_rel_err": float(abs(dm0_ex - dm0_ap) / dm0_ex),
                "dmc_O1_rel_err": float(abs(dmc_ex - dmc_ap) / dmc_ex),
            })

    # Verify negative mu sign case too!
    mu_neg = arb("-200.0")
    M_test = arb("5000.0")
    tb_test = arb("10.0")
    neigs_neg = sym_eigs_sorted_abs(neutralino_matrix_arb(M_test, M_test, mu_neg, tb_test, mZ_v, sW_v, cW_v))
    ceigs_neg = chargino_masses_arb(M_test, mu_neg, tb_test, mW_v)
    dmc_neg_exact = float((ceigs_neg[0] - neigs_neg[0]).mid())
    # Note: for mu < 0, M1=M2=5000, tanb=10: s2b = 0.198, m_c1 = 200 + mW^2*s2b/M2, |lam_1| = 200 - mZ^2*(1-s2b)/(2M)
    s2b_t = 2 * tb_test / (1 + tb_test**2)
    dmc_neg_ap = float((mW_v**2 * s2b_t / M_test + mZ_v**2 * (1 - s2b_t) / (2 * M_test)).mid())
    assert abs(dmc_neg_exact - dmc_neg_ap) / dmc_neg_exact < 0.06

    # Pure wino grid (M2 = 500, M1 = 800 fixed -> dM = 300 GeV, mu >> M1, M2) comparing exact 4x4/2x2 vs IMS Eq. (2)!
    wino_grid = []
    for mu_val in [2000.0, 5000.0, 10000.0, 50000.0]:
        for tb_val in [2.0, 10.0]:
            M2_v = arb("500.0")
            M1_v = arb("800.0")
            mu_v = arb(str(mu_val))
            tb_v = arb(str(tb_val))
            s2b_v = 2 * tb_v / (1 + tb_v * tb_v)
            neigs_w = sym_eigs_sorted_abs(neutralino_matrix_arb(M1_v, M2_v, mu_v, tb_v, mZ_v, sW_v, cW_v))
            ceigs_w = chargino_masses_arb(M2_v, mu_v, tb_v, mW_v)
            dm_ex = ceigs_w[0] - neigs_w[0]
            dm_ims = mW_v**4 * s2b_v**2 * (sW_v / cW_v) ** 2 / ((M1_v - M2_v) * mu_v**2)
            wino_grid.append({
                "M2_GeV": 500.0,
                "M1_GeV": 800.0,
                "mu_GeV": mu_val,
                "tanb": tb_val,
                "m_chi1_0_GeV": float(neigs_w[0].mid()),
                "m_chi1_pm_GeV": float(ceigs_w[0].mid()),
                "dm_tree_exact_GeV": float(dm_ex.mid()),
                "dm_IMS_eq2_GeV": float(dm_ims.mid()),
                "dm_IMS_eq2_rel_err": float(abs(dm_ex - dm_ims) / abs(dm_ex)),
            })

    # Crossover scale M1=M2 where pure-higgsino tree-level splitting equals 0.355 GeV (radiative scale) at tanb=10
    tb10 = arb("10.0")
    s2b10 = 2 * tb10 / (1 + tb10**2)
    M_cross_0355 = mZ_v**2 / (2 * arb("0.355")) * ((1 + s2b10) * sW_v**2 + (1 - s2b10) * cW_v**2)
    M_cross_1GeV = mZ_v**2 / (2 * arb("1.0")) * ((1 + s2b10) * sW_v**2 + (1 - s2b10) * cW_v**2)

    # 5. Tree-level MSSM Higgs mass bound & 1-loop stop mixing maximal value
    mA, c2b = sp.symbols("m_A c_2b", real=True, positive=True)
    MH2 = sp.Matrix([
        [mA**2 * sb**2 + mZ**2 * cb**2, -(mA**2 + mZ**2) * sb * cb],
        [-(mA**2 + mZ**2) * sb * cb, mA**2 * cb**2 + mZ**2 * sb**2],
    ])
    tr_h = sp.simplify(sp.expand(MH2.trace()).subs(sb**2, 1 - cb**2))
    det_h = sp.simplify(sp.expand(MH2.det()).subs({sb**2: (1 - c2b) / 2, cb**2: (1 + c2b) / 2}))
    assert tr_h == mA**2 + mZ**2
    assert sp.simplify(det_h - mA**2 * mZ**2 * c2b**2) == 0
    # Decoupling limit mA -> oo: lighter eigenvalue -> mZ^2 cos^2(2 beta)

    # Exact 1-loop CW derivation of stop mixing function f_mix(x) = x^2 (1 - x^2/12)
    x_mix = sp.Symbol("x", real=True)
    v_ew, mt_s, MS_s = sp.symbols("v m_t M_S", positive=True, real=True)
    phi_h = sp.Symbol("phi_h", positive=True, real=True)
    mt2_h = (mt_s * phi_h / v_ew) ** 2
    Mst_h = sp.Matrix([
        [MS_s**2 + mt2_h, mt_s * x_mix * MS_s * phi_h / v_ew],
        [mt_s * x_mix * MS_s * phi_h / v_ew, MS_s**2 + mt2_h],
    ])
    # Eigenvalues of 2x2 Mst_h: MS^2 + mt2_h +/- mt*x*MS*phi/v
    e1 = MS_s**2 + mt2_h + mt_s * x_mix * MS_s * phi_h / v_ew
    e2 = MS_s**2 + mt2_h - mt_s * x_mix * MS_s * phi_h / v_ew
    # V_CW = 3/(32 pi^2) * [e1^2 (ln(e1/MS^2) - 3/2) + e2^2 (ln(e2/MS^2) - 3/2) - 2 mt2_h^2 (ln(mt2_h/MS^2) - 3/2)]
    V_cw = (3 / (32 * sp.pi**2)) * (
        e1**2 * (sp.log(e1 / MS_s**2) - sp.Rational(3, 2))
        + e2**2 * (sp.log(e2 / MS_s**2) - sp.Rational(3, 2))
        - 2 * mt2_h**2 * (sp.log(mt2_h / MS_s**2) - sp.Rational(3, 2))
    )
    dmh2_exact = sp.diff(V_cw, phi_h, 2).subs(phi_h, v_ew) - (sp.diff(V_cw, phi_h).subs(phi_h, v_ew) / v_ew)
    # Expand in mt/MS -> 0 (keeping leading mt^4/v^2 term)
    eps_t = sp.Symbol("eps_t", positive=True)
    dmh2_lead = sp.simplify(sp.series(dmh2_exact.subs(mt_s, eps_t * MS_s), eps_t, 0, 5).removeO())
    dmh2_expected = (3 * (eps_t * MS_s) ** 4 / (2 * sp.pi**2 * v_ew**2)) * (
        sp.log(1 / eps_t**2) + x_mix**2 * (1 - x_mix**2 / 12)
    )
    assert sp.simplify(dmh2_lead - dmh2_expected) == 0

    f_mix = x_mix**2 * (1 - x_mix**2 / 12)
    crits = sp.solve(sp.diff(f_mix, x_mix), x_mix)
    assert sorted(str(c) for c in crits) == ["-sqrt(6)", "0", "sqrt(6)"]
    assert sp.simplify(f_mix.subs(x_mix, sp.sqrt(6))) == 3

    # Solve 1-loop M_S required to obtain m_h = 125.20 GeV (PDG) with m_t = 172.57 GeV, v = 246.22 GeV
    mh_obs = arb("125.20")
    mt_pole = arb("172.57")
    v_ev = arb("246.22")
    pref = 3 * mt_pole**4 / (2 * arb.pi() ** 2 * v_ev**2)

    higgs_ms_table = []
    for tb_val in [2.0, 3.0, 5.0, 10.0, 20.0, 50.0]:
        tb_v = arb(str(tb_val))
        c2b_v = (1 - tb_v**2) / (1 + tb_v**2)
        mh_tree_sq = (mZ_v * c2b_v) ** 2
        dmh2_req = mh_obs**2 - mh_tree_sq
        ln_MS2_mt2_zero = dmh2_req / pref
        MS_zero_TeV = mt_pole * (ln_MS2_mt2_zero / 2).exp() / 1000
        MS_max_TeV = mt_pole * ((ln_MS2_mt2_zero - 3) / 2).exp() / 1000
        higgs_ms_table.append({
            "tanb": tb_val,
            "m_h_tree_GeV": float(mh_tree_sq.sqrt().mid()),
            "M_S_zero_mix_TeV": float(MS_zero_TeV.mid()),
            "M_S_max_mix_TeV": float(MS_max_TeV.mid()),
        })

    # 6. Exact EWSB minimization & Delta_EW naturalness lower bound
    # m_Z^2/2 = (m_Hd^2 - m_Hu^2 tan^2 b)/(tan^2 b - 1) - mu^2 => Delta_EW >= |C_mu|/(m_Z^2/2) = 2 mu^2 / m_Z^2
    dew_table = []
    for d_ew in [10, 30, 50, 100, 300, 1000]:
        mu_max = mZ_v * (arb(d_ew) / 2).sqrt()
        dew_table.append({"Delta_EW_max": d_ew, "abs_mu_max_GeV": float(mu_max.mid())})
    benchmark_mu_dew = {}
    for label, mu_b in [("LEP_103p5", 103.5), ("CMS_2026_185", 185.0), ("ATLAS_DT_225", 225.0),
                        ("natural_300", 300.0), ("higgsino_DM_1100", 1100.0)]:
        dval = float((2 * arb(str(mu_b)) ** 2 / mZ_v**2).mid())
        benchmark_mu_dew[label] = {"mu_GeV": mu_b, "Delta_EW_min": dval}

    result = {
        "theorem": "T2_electroweakinos_higgs_naturalness",
        "inputs": {
            "mZ_GeV": 91.1879,
            "mW_GeV": 80.3625,
            "mh_GeV": 125.20,
            "mt_pole_GeV": 172.57,
            "v_ew_GeV": 246.22,
        },
        "symbolic_invariants": {
            "tr_MN": str(tr_MN),
            "tr_MN_sq": str(tr_MN2),
            "det_MN": str(det_MN),
            "tr_XTX": str(tr_XTX),
            "det_X": str(det_X),
        },
        "symbolic_splittings": {
            "higgsino_dlam_plus_O1": str(sp.factor(dlam_plus.subs(eps, 1))),
            "higgsino_dlam_minus_O1": str(sp.factor(dlam_minus.subs(eps, 1))),
            "higgsino_dm0_pos_mu_O1": str(sp.factor(expected_dm0_pos_mu)),
            "higgsino_dmc_pos_mu_O1": str(sp.factor(dmc_pos_exact_O1_simp)),
            "higgsino_large_tanb_ratio_dmc_over_dm0": "1/2",
            "wino_dm_tree_O0": "0",
            "wino_dm_tree_O1": "0",
            "wino_dm_tree_O2": str(dm_wino_O2),
            "wino_dm_tree_O3": str(dm_wino_O3),
            "wino_dm_IMS_eq2_formula": str(dm_ims_eq2),
            "wino_dm_IMS_eq2_keV_at_dM300_mu100TeV_tb10": float((mW_v**4 * (2 * arb(10) / 101)**2 * (sW_v / cW_v)**2 / (arb("300") * arb("1e5")**2) * arb("1e6")).mid()),
            "wino_dm_IMS_eq2_keV_times_tb2_large_tb": float((mW_v**4 * 4 * (sW_v / cW_v)**2 / (arb("300") * arb("1e5")**2) * arb("1e6")).mid()),
        },
        "higgsino_numerical_grid": higgsino_grid,
        "higgsino_neg_mu_check": {
            "M1_eq_M2_GeV": 5000.0,
            "mu_GeV": -200.0,
            "tanb": 10.0,
            "dmc_exact_GeV": dmc_neg_exact,
            "dmc_O1_approx_GeV": dmc_neg_ap,
        },
        "higgsino_crossover_tanb10": {
            "M_cross_0p355GeV_GeV": float(M_cross_0355.mid()),
            "M_cross_1p0GeV_GeV": float(M_cross_1GeV.mid()),
        },
        "wino_numerical_grid": wino_grid,
        "higgs_1loop_stop_mixing": {
            "tree_det_MH2": str(det_h),
            "f_mix_expr": str(f_mix),
            "critical_points_Xt_over_MS": [str(c) for c in crits],
            "f_mix_max": 3,
            "MS_required_table_1loop": higgs_ms_table,
        },
        "ewsb_naturalness_Delta_EW": {
            "lower_bound_formula": "Delta_EW >= 2 * mu^2 / m_Z^2",
            "mu_max_table": dew_table,
            "benchmark_mu_Delta_EW_min": benchmark_mu_dew,
        },
    }

    with open(OUT, "w", encoding="utf-8") as f:
        json.dump(result, f, indent=2)
        f.write("\n")

    print(f"T2 OK -> {OUT}")
    print(f"  wino O(1/mu^2) = {dm_wino_O2}")
    print(f"  wino O(1/mu^3) = {dm_wino_O3}")
    print(f"  higgsino crossover (tanb=10): 0.355 GeV -> M={float(M_cross_0355.mid()):.1f} GeV, 1.0 GeV -> M={float(M_cross_1GeV.mid()):.1f} GeV")
    print(f"  1-loop M_S (tanb=10): zero-mix={higgs_ms_table[3]['M_S_zero_mix_TeV']:.3f} TeV, max-mix={higgs_ms_table[3]['M_S_max_mix_TeV']:.3f} TeV")
    print(f"  Delta_EW<=30 -> |mu|<={dew_table[1]['abs_mu_max_GeV']:.1f} GeV; mu=1100 GeV -> Delta_EW>={benchmark_mu_dew['higgsino_DM_1100']['Delta_EW_min']:.1f}")


if __name__ == "__main__":
    main()
