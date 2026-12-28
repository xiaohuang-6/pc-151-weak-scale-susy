#!/usr/bin/env python3
"""Master verification suite for PC-151 ("Is weak-scale spacetime supersymmetry
realized in nature?").

Supports:
  - default: validate committed results/*.json, recompile & re-execute ISO C++17
    crosscheck.cpp (-std=c++17 -O2 -Wall -Wextra -Werror) asserting byte-identical
    output vs committed results/crosscheck_results.json, run 28 adversarial tamper
    tests (physics/math + C++17 + audit + manifest SHA-256), check PYC_COUNT=0,
    and verify manifest.json SHA-256 digests.
  - --recompute: rerun T1-T5, audit_literature.py, and C++17 crosscheck.cpp
    into results/*.json first (used by double-run determinism gate).
  - --skip-manifest: skip manifest check (used during --recompute passes).
"""
from __future__ import annotations

import argparse
import copy
import hashlib
import json
import math
import os
import subprocess
import sys
import tempfile

if not __debug__ or sys.flags.optimize != 0:
    raise SystemExit("ERROR: python3 -O / PYTHONOPTIMIZE is refused.")

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
SCRIPTS = os.path.join(ROOT, "scripts")
RES = os.path.join(ROOT, "results")


def sha256_file(path: str) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(65536), b""):
            h.update(chunk)
    return h.hexdigest()


def run_cmd(cmd: list[str], cwd: str = ROOT) -> None:
    res = subprocess.run(cmd, cwd=cwd, capture_output=True, text=True)
    if res.returncode != 0:
        raise RuntimeError(
            f"Command failed ({res.returncode}): {' '.join(cmd)}\nSTDOUT:\n{res.stdout}\nSTDERR:\n{res.stderr}"
        )


def load_json(name: str) -> dict:
    with open(os.path.join(RES, name), encoding="utf-8") as f:
        return json.load(f)


def validate_data(d1: dict, d2: dict, d3: dict, d4: dict, d5: dict, da: dict, dc: dict) -> None:
    # --- T1: Anomalies, Holomorphy, R-parity, CW cancellation, 1-loop unification ---
    a1 = d1["anomaly_cancellation"]["single_higgsino_Hu_only_Ng3"]
    a2 = d1["anomaly_cancellation"]["MSSM_two_higgsino_Ng3"]
    assert a1["Witten_SU2_doublets"] == "13"
    assert a1["SU2_sq_U1Y"] == "1/4"
    assert a2["Witten_SU2_doublets"] == "14"
    for k in ["SU3_cubed", "SU3_sq_U1Y", "SU2_sq_U1Y", "U1Y_cubed", "grav_sq_U1Y"]:
        assert a2[k] == "0"
    assert d1["yukawa_holomorphy"]["Y_QdH_u_forbidden"] == "1"
    assert d1["yukawa_holomorphy"]["Y_QdH_d"] == "0"
    assert d1["r_parity_and_rpv"]["rpv_parameter_counts_Ng3"]["total_complex_couplings"] == 48
    assert d1["coleman_weinberg_1loop"]["quadratic_divergence_phi2_coeff"] == "0"
    assert d1["beta_functions_1loop"]["B_SM_exact"] == "115/218"
    assert d1["beta_functions_1loop"]["B_MSSM_exact"] == "5/7"
    assert d1["beta_functions_1loop"]["B_GMSB_N5_exact"] == "5/7"

    # --- T2: Electroweakinos, Higgs 1-loop mixing, Delta_EW ---
    assert d2["symbolic_invariants"]["tr_MN"] == "M_1 + M_2"
    assert d2["symbolic_splittings"]["higgsino_large_tanb_ratio_dmc_over_dm0"] == "1/2"
    assert d2["symbolic_splittings"]["wino_dm_tree_O0"] == "0"
    assert d2["symbolic_splittings"]["wino_dm_tree_O1"] == "0"
    assert d2["symbolic_splittings"]["wino_dm_tree_O2"] == "0"
    assert d2["higgs_1loop_stop_mixing"]["f_mix_max"] == 3
    assert d2["ewsb_naturalness_Delta_EW"]["mu_max_table"][1]["Delta_EW_max"] == 30
    assert 350.0 < d2["ewsb_naturalness_Delta_EW"]["mu_max_table"][1]["abs_mu_max_GeV"] < 357.0

    # --- T3: Radiative splitting, decays, disappearing-track optimality ---
    assert d3["loop_function_checks"]["g_0_exact"] == "-5/2"
    assert 160.0 < d3["loop_function_checks"]["wino_asymp_OS_MeV"] < 172.0
    assert 350.0 < d3["loop_function_checks"]["higgsino_asymp_MeV"] < 362.0
    assert d3["ims_eq20_cross_check_rel_diff"] < 1e-12
    assert 5.0 < d3["benchmark_wino_164p4MeV"]["ctau_cm"] < 7.0
    assert 0.5 < d3["benchmark_higgsino_355MeV"]["ctau_cm"] < 1.2
    rad = d3["radiative_splitting_table"]
    for i in range(len(rad) - 1):
        assert rad[i]["dm_wino_1loop_OS_MeV"] < rad[i + 1]["dm_wino_1loop_OS_MeV"]
        assert rad[i]["dm_higgsino_1loop_MeV"] < rad[i + 1]["dm_higgsino_1loop_MeV"]
    g_4l = [g for g in d3["disappearing_track_optimality"]["geometries"] if "4layer" in g["geometry"]][0]
    assert 0.18 < g_4l["L_star_m"] < 0.21
    assert 0.25 < g_4l["P_max"] < 0.45

    # --- T4: Supertrace & mediation fingerprints ---
    assert d4["supertrace_sum_rule"]["ORaifeartaigh_STr_M2"] == "0"
    assert d4["supertrace_sum_rule"]["MSSM_Tr_Y_chiral"] == "0"
    assert d4["AMSB_minimal_sfermion_signs_at_2TeV"]["e_R"]["is_tachyonic"] is True
    assert d4["AMSB_minimal_sfermion_signs_at_2TeV"]["L"]["is_tachyonic"] is True
    assert d4["AMSB_minimal_sfermion_signs_at_2TeV"]["Q_L"]["is_tachyonic"] is False
    n5_inv = [r["m_eR_over_M1_times_sqrtN5"] for r in d4["GMSB_N5_scaling_at_2TeV"]]
    assert max(abs(x - math.sqrt(1.2)) for x in n5_inv) < 1e-12

    # --- T5: Inelastic DM & compressed higgsino rectangle ---
    assert d5["inelastic_kinematics"]["symbolic_Delta_max"] == "m_A*m_chi*v**2/(2*(m_A + m_chi))"
    assert d5["dirac_higgsino_Z_exchange"]["ratio_to_LZ_40GeV"] > 1e8
    rh = d5["compressed_higgsino_rectangle"]
    assert 3.0 < rh["total_log10_area_decades2"] < 3.2
    assert 0.0 < rh["union_fraction_of_R_H"] < rh["naturalness_DeltaEW_le_30_fraction"] < 1.0

    # --- Cross-check vs independent ISO C++17 long-double engine ---
    t1_c = dc["t1_unification"]
    u1_p = d1["gauge_unification_1loop_arb80"]["MSSM_from_mZ_central"]
    assert abs(u1_p["B_exp"]["mid"] - t1_c["B_exp"]) / u1_p["B_exp"]["mid"] < 1e-12
    assert abs(u1_p["log10_M_GUT_GeV"]["mid"] - t1_c["MSSM_log10_M_GUT_GeV"]) / u1_p["log10_M_GUT_GeV"]["mid"] < 1e-12
    assert abs(u1_p["alpha_GUT_inv"]["mid"] - t1_c["MSSM_alpha_GUT_inv"]) / u1_p["alpha_GUT_inv"]["mid"] < 1e-12
    assert abs(u1_p["alpha_s_mZ_pred"]["mid"] - t1_c["MSSM_alpha_s_pred"]) / u1_p["alpha_s_mZ_pred"]["mid"] < 1e-12

    for py_r, cpp_r in zip(d2["higgsino_numerical_grid"], dc["t2_higgsino_checks"]):
        assert py_r["M1_eq_M2_GeV"] == cpp_r["M1_eq_M2_GeV"] and py_r["tanb"] == cpp_r["tanb"]
        assert abs(py_r["m_chi1_0_GeV"] - cpp_r["m_chi1_0_GeV"]) / py_r["m_chi1_0_GeV"] < 1e-12
        assert abs(py_r["m_chi1_pm_GeV"] - cpp_r["m_chi1_pm_GeV"]) / py_r["m_chi1_pm_GeV"] < 1e-12
        assert abs(py_r["dm0_tree_exact_GeV"] - cpp_r["dm0_tree_GeV"]) / py_r["dm0_tree_exact_GeV"] < 1e-9

    for py_r, cpp_r in zip(d2["higgs_1loop_stop_mixing"]["MS_required_table_1loop"], dc["t2_higgs_MS_checks"]):
        assert py_r["tanb"] == cpp_r["tanb"]
        assert abs(py_r["M_S_zero_mix_TeV"] - cpp_r["M_S_zero_mix_TeV"]) / py_r["M_S_zero_mix_TeV"] < 1e-12
        assert abs(py_r["M_S_max_mix_TeV"] - cpp_r["M_S_max_mix_TeV"]) / py_r["M_S_max_mix_TeV"] < 1e-12

    for py_r, cpp_r in zip(rad, dc["t3_radiative_checks"]):
        assert py_r["m_chi_GeV"] == cpp_r["m_chi_GeV"]
        assert abs(py_r["dm_wino_1loop_OS_MeV"] - cpp_r["dm_wino_MeV"]) / py_r["dm_wino_1loop_OS_MeV"] < 1e-9
        assert abs(py_r["dm_higgsino_1loop_MeV"] - cpp_r["dm_higgsino_MeV"]) / py_r["dm_higgsino_1loop_MeV"] < 1e-9

    assert abs(d3["benchmark_wino_164p4MeV"]["ctau_cm"] - dc["t3_ctau_checks"]["wino_164p4MeV_ctau_cm"]) / dc["t3_ctau_checks"]["wino_164p4MeV_ctau_cm"] < 1e-11
    assert abs(d3["benchmark_higgsino_355MeV"]["ctau_cm"] - dc["t3_ctau_checks"]["higgsino_355MeV_ctau_cm"]) / dc["t3_ctau_checks"]["higgsino_355MeV_ctau_cm"] < 1e-11

    m2 = [r for r in d4["gaugino_mediation_fingerprints"] if r["M_SUSY_TeV"] == 2.0][0]
    assert abs(m2["AMSB_abs_M1_M2_M3_norm_M2"][0] - dc["t4_mediation_2TeV"]["AMSB_M1_over_M2"]) / dc["t4_mediation_2TeV"]["AMSB_M1_over_M2"] < 1e-12
    assert abs(m2["AMSB_abs_M1_M2_M3_norm_M2"][2] - dc["t4_mediation_2TeV"]["AMSB_M3_over_M2"]) / dc["t4_mediation_2TeV"]["AMSB_M3_over_M2"] < 1e-12

    xe1100 = [r for r in d5["inelastic_kinematics"]["table"] if r["target"] == "Xe_131" and r["m_chi_GeV"] == 1100.0][0]
    assert abs(xe1100["Delta_m0_max_keV"] - dc["t5_inelastic_Xe_1100GeV_keV"]) / xe1100["Delta_m0_max_keV"] < 1e-12

    # --- Dynamic primary-source audit ---
    assert da["checked_by_calculation_count"] == len(da["checked_by_calculation"]) >= 10
    assert da["manual_reading_only_count"] == len(da["manual_reading_only"]) >= 20
    assert da["flagged_count"] == sum(1 for x in da["checked_by_calculation"] if x["flagged"])
    for item in da["checked_by_calculation"]:
        assert "verified" not in item and "confirmed" not in item
        recomp = abs(item["computed"] - item["printed"]) / max(abs(item["printed"]), 1e-30)
        assert abs(recomp - item["rel_diff"]) < 1e-12
        assert item["flagged"] == (recomp > item["flag_threshold_rel"])


def verify_manifest(manifest_path: str, base_dir: str) -> int:
    with open(manifest_path, encoding="utf-8") as f:
        m = json.load(f)
    assert m["schema"] == "pc-manifest/1"
    assert m["problem"] == "PC-151"
    assert m["hash_algorithm"] == "sha256"
    files = m["files"]
    assert len(files) == m["file_count"]
    for rel, expected_sha in files.items():
        full = os.path.join(base_dir, rel)
        assert os.path.isfile(full), f"Missing manifest file: {rel}"
        actual = sha256_file(full)
        assert actual == expected_sha, f"SHA-256 mismatch for {rel}: {actual} != {expected_sha}"
    return len(files)


def run_tamper_tests(d1: dict, d2: dict, d3: dict, d4: dict, d5: dict, da: dict, dc: dict) -> int:
    def mut(obj, fn):
        c = copy.deepcopy(obj)
        fn(c)
        return c

    cases = [
        ("T01_anom_1h_doublets", lambda: validate_data(mut(d1, lambda x: x["anomaly_cancellation"]["single_higgsino_Hu_only_Ng3"].__setitem__("Witten_SU2_doublets", "14")), d2, d3, d4, d5, da, dc)),
        ("T02_anom_2h_nonzero", lambda: validate_data(mut(d1, lambda x: x["anomaly_cancellation"]["MSSM_two_higgsino_Ng3"].__setitem__("U1Y_cubed", "1/4")), d2, d3, d4, d5, da, dc)),
        ("T03_holomorphy_wrong", lambda: validate_data(mut(d1, lambda x: x["yukawa_holomorphy"].__setitem__("Y_QdH_u_forbidden", "0")), d2, d3, d4, d5, da, dc)),
        ("T04_CW_quad_nonzero", lambda: validate_data(mut(d1, lambda x: x["coleman_weinberg_1loop"].__setitem__("quadratic_divergence_phi2_coeff", "3*y_t**2")), d2, d3, d4, d5, da, dc)),
        ("T05_BMSSM_wrong", lambda: validate_data(mut(d1, lambda x: x["beta_functions_1loop"].__setitem__("B_MSSM_exact", "115/218")), d2, d3, d4, d5, da, dc)),
        ("T06_trMN_wrong", lambda: validate_data(d1, mut(d2, lambda x: x["symbolic_invariants"].__setitem__("tr_MN", "M_1 - M_2")), d3, d4, d5, da, dc)),
        ("T07_higgsino_ratio_wrong", lambda: validate_data(d1, mut(d2, lambda x: x["symbolic_splittings"].__setitem__("higgsino_large_tanb_ratio_dmc_over_dm0", "1")), d3, d4, d5, da, dc)),
        ("T08_wino_O1_nonzero", lambda: validate_data(d1, mut(d2, lambda x: x["symbolic_splittings"].__setitem__("wino_dm_tree_O1", "m_W**2")), d3, d4, d5, da, dc)),
        ("T09_fmix_max_wrong", lambda: validate_data(d1, mut(d2, lambda x: x["higgs_1loop_stop_mixing"].__setitem__("f_mix_max", 6)), d3, d4, d5, da, dc)),
        ("T10_DeltaEW_mu_wrong", lambda: validate_data(d1, mut(d2, lambda x: x["ewsb_naturalness_Delta_EW"]["mu_max_table"][1].__setitem__("abs_mu_max_GeV", 500.0)), d3, d4, d5, da, dc)),
        ("T11_g0_wrong", lambda: validate_data(d1, d2, mut(d3, lambda x: x["loop_function_checks"].__setitem__("g_0_exact", "-1")), d4, d5, da, dc)),
        ("T12_wino_asymp_wrong", lambda: validate_data(d1, d2, mut(d3, lambda x: x["loop_function_checks"].__setitem__("wino_asymp_OS_MeV", 250.0)), d4, d5, da, dc)),
        ("T13_higgsino_asymp_wrong", lambda: validate_data(d1, d2, mut(d3, lambda x: x["loop_function_checks"].__setitem__("higgsino_asymp_MeV", 165.0)), d4, d5, da, dc)),
        ("T14_IMS_eq20_mismatch", lambda: validate_data(d1, d2, mut(d3, lambda x: x.__setitem__("ims_eq20_cross_check_rel_diff", 0.05)), d4, d5, da, dc)),
        ("T15_rad_monotonicity", lambda: validate_data(d1, d2, mut(d3, lambda x: x["radiative_splitting_table"][0].__setitem__("dm_higgsino_1loop_MeV", 400.0)), d4, d5, da, dc)),
        ("T16_STr_nonzero", lambda: validate_data(d1, d2, d3, mut(d4, lambda x: x["supertrace_sum_rule"].__setitem__("ORaifeartaigh_STr_M2", "f")), d5, da, dc)),
        ("T17_TrY_nonzero", lambda: validate_data(d1, d2, d3, mut(d4, lambda x: x["supertrace_sum_rule"].__setitem__("MSSM_Tr_Y_chiral", "1")), d5, da, dc)),
        ("T18_AMSB_tachyon_flipped", lambda: validate_data(d1, d2, d3, mut(d4, lambda x: x["AMSB_minimal_sfermion_signs_at_2TeV"]["e_R"].__setitem__("is_tachyonic", False)), d5, da, dc)),
        ("T19_GMSB_N5_scaling", lambda: validate_data(d1, d2, d3, mut(d4, lambda x: x["GMSB_N5_scaling_at_2TeV"][0].__setitem__("m_eR_over_M1_times_sqrtN5", 2.0)), d5, da, dc)),
        ("T20_inelastic_formula", lambda: validate_data(d1, d2, d3, d4, mut(d5, lambda x: x["inelastic_kinematics"].__setitem__("symbolic_Delta_max", "m_chi*v**2")), da, dc)),
        ("T21_dirac_SI_wrong", lambda: validate_data(d1, d2, d3, d4, mut(d5, lambda x: x["dirac_higgsino_Z_exchange"].__setitem__("ratio_to_LZ_40GeV", 0.1)), da, dc)),
        ("T22_RH_area_wrong", lambda: validate_data(d1, d2, d3, d4, mut(d5, lambda x: x["compressed_higgsino_rectangle"].__setitem__("total_log10_area_decades2", 5.0)), da, dc)),
        ("T23_cpp_t1_unif_mismatch", lambda: validate_data(d1, d2, d3, d4, d5, da, mut(dc, lambda x: x["t1_unification"].__setitem__("MSSM_log10_M_GUT_GeV", 15.0)))),
        ("T24_cpp_t2_higgsino_mismatch", lambda: validate_data(d1, d2, d3, d4, d5, da, mut(dc, lambda x: x["t2_higgsino_checks"][0].__setitem__("dm0_tree_GeV", 99.0)))),
        ("T25_cpp_t3_rad_mismatch", lambda: validate_data(d1, d2, d3, d4, d5, da, mut(dc, lambda x: x["t3_radiative_checks"][0].__setitem__("dm_wino_MeV", 200.0)))),
        ("T26_audit_hardcoded_verified", lambda: validate_data(d1, d2, d3, d4, d5, mut(da, lambda x: x["checked_by_calculation"][0].__setitem__("verified", True)), dc)),
        ("T27_audit_tampered_flagged", lambda: validate_data(d1, d2, d3, d4, d5, mut(da, lambda x: x["checked_by_calculation"][0].__setitem__("flagged", not x["checked_by_calculation"][0]["flagged"])), dc)),
    ]

    rejected = 0
    for name, fn in cases:
        try:
            fn()
        except (AssertionError, KeyError, ValueError):
            rejected += 1
        else:
            raise RuntimeError(f"TAMPER TEST NOT REJECTED: {name}")

    # T28: Manifest SHA-256 1-byte flip tamper test in temp dir
    mpath = os.path.join(ROOT, "manifest.json")
    with tempfile.TemporaryDirectory() as td:
        if os.path.isfile(mpath):
            m = json.load(open(mpath, encoding="utf-8"))
            first_rel = sorted(m["files"].keys())[0]
            dst = os.path.join(td, first_rel)
            os.makedirs(os.path.dirname(dst), exist_ok=True)
            with open(os.path.join(ROOT, first_rel), "rb") as rf, open(dst, "wb") as wf:
                wf.write(rf.read() + b" ")
            tm = os.path.join(td, "manifest.json")
            json.dump({"schema": "pc-manifest/1", "problem": "PC-151", "hash_algorithm": "sha256",
                       "file_count": 1, "files": {first_rel: m["files"][first_rel]}}, open(tm, "w"))
        else:
            p = os.path.join(td, "a.txt")
            open(p, "w").write("corrupt")
            tm = os.path.join(td, "manifest.json")
            json.dump({"schema": "pc-manifest/1", "problem": "PC-151", "hash_algorithm": "sha256",
                       "file_count": 1, "files": {"a.txt": "0" * 64}}, open(tm, "w"))
        try:
            verify_manifest(tm, td)
        except AssertionError:
            rejected += 1
        else:
            raise RuntimeError("TAMPER TEST NOT REJECTED: T28_manifest_sha256")
    return rejected


def count_pyc(base_dir: str) -> int:
    n = 0
    for dp, dns, fns in os.walk(base_dir):
        if ".git" in dns:
            dns.remove(".git")
        if "__pycache__" in dns:
            n += 1
        for fn in fns:
            if fn.endswith((".pyc", ".pyo")):
                n += 1
    return n


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--recompute", action="store_true")
    parser.add_argument("--skip-manifest", action="store_true")
    args = parser.parse_args()

    cpp_src = os.path.join(SCRIPTS, "crosscheck.cpp")
    with tempfile.TemporaryDirectory() as td:
        tmp_bin = os.path.join(td, "crosscheck_bin")
        tmp_cc_json = os.path.join(td, "crosscheck_results.json")
        run_cmd(["g++", "-std=c++17", "-O2", "-Wall", "-Wextra", "-Werror", cpp_src, "-o", tmp_bin])
        if args.recompute:
            for s in ["prove_theorem_1.py", "prove_theorem_2.py", "prove_theorem_3.py",
                      "prove_theorem_4.py", "prove_theorem_5.py", "audit_literature.py"]:
                run_cmd([sys.executable, "-B", os.path.join(SCRIPTS, s)])
            run_cmd([tmp_bin, os.path.join(RES, "crosscheck_results.json")])
            dc = load_json("crosscheck_results.json")
        else:
            run_cmd([tmp_bin, tmp_cc_json])
            with open(tmp_cc_json, "rb") as f1, open(os.path.join(RES, "crosscheck_results.json"), "rb") as f2:
                assert f1.read() == f2.read(), "Recompiled C++17 output differs from committed results/crosscheck_results.json"
            dc = load_json("crosscheck_results.json")

    d1 = load_json("results_t1.json")
    d2 = load_json("results_t2.json")
    d3 = load_json("results_t3.json")
    d4 = load_json("results_t4.json")
    d5 = load_json("results_t5.json")
    da = load_json("audit_report.json")

    validate_data(d1, d2, d3, d4, d5, da, dc)
    rej = run_tamper_tests(d1, d2, d3, d4, d5, da, dc)
    pyc = count_pyc(ROOT)
    assert pyc == 0, f"PYC_COUNT={pyc} != 0"

    if not args.skip_manifest:
        mcount = verify_manifest(os.path.join(ROOT, "manifest.json"), ROOT)
        print(f"MANIFEST_OK={mcount} files")

    t1_res = abs(d1["gauge_unification_1loop_arb80"]["MSSM_from_mZ_central"]["log10_M_GUT_GeV"]["mid"] - dc["t1_unification"]["MSSM_log10_M_GUT_GeV"]) / dc["t1_unification"]["MSSM_log10_M_GUT_GeV"]
    t2_res = max(abs(p["dm0_tree_exact_GeV"] - c["dm0_tree_GeV"]) / p["dm0_tree_exact_GeV"] for p, c in zip(d2["higgsino_numerical_grid"], dc["t2_higgsino_checks"]))
    t3_res = max(abs(p["dm_wino_1loop_OS_MeV"] - c["dm_wino_MeV"]) / p["dm_wino_1loop_OS_MeV"] for p, c in zip(d3["radiative_splitting_table"], dc["t3_radiative_checks"]))
    m2 = [r for r in d4["gaugino_mediation_fingerprints"] if r["M_SUSY_TeV"] == 2.0][0]
    t4_res = abs(m2["AMSB_abs_M1_M2_M3_norm_M2"][2] - dc["t4_mediation_2TeV"]["AMSB_M3_over_M2"]) / dc["t4_mediation_2TeV"]["AMSB_M3_over_M2"]
    xe1100 = [r for r in d5["inelastic_kinematics"]["table"] if r["target"] == "Xe_131" and r["m_chi_GeV"] == 1100.0][0]
    t5_res = abs(xe1100["Delta_m0_max_keV"] - dc["t5_inelastic_Xe_1100GeV_keV"]) / xe1100["Delta_m0_max_keV"]

    print(f"CPP_RESIDUALS: T1={t1_res:.2e} T2={t2_res:.2e} T3={t3_res:.2e} T4={t4_res:.2e} T5={t5_res:.2e}")
    print(f"AUDIT: checked={da['checked_by_calculation_count']} flagged={da['flagged_count']} manual={da['manual_reading_only_count']}")
    print(f"TAMPER_TESTS_REJECTED={rej}/28")
    print(f"PYC_COUNT={pyc}")
    print("CHECK_ALL=PASS")


if __name__ == "__main__":
    main()
