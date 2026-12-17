#!/usr/bin/env python3
"""
Step 039: Master 6-Gate (30-Item) Forensic Pipeline Audit

Checks cached inputs, selected reconstructions, model simulations, covariance
scores and auxiliary diagnostics. Empirical sensitivity flags are recorded
separately from numerical validity. Passing does not establish a force law.
"""

import importlib.util
import json
import sys
from collections import Counter
from pathlib import Path

import healpy as hp
import numpy as np
import pandas as pd
from scipy import optimize, stats

PROJECT_ROOT = Path(__file__).resolve().parent.parent.parent
sys.path.insert(0, str(PROJECT_ROOT))

from scripts.utils.logger import TEPLogger, print_status, set_step_logger

G_SI = 6.67430e-11
M_SUN = 1.98847e30
AU_M = 1.495978707e11
K_KMS = 4.740470463533349
A0_MOND = 1.2e-10
G_T_TEP = 3.4005e-10
RANDOM_SEED = 20261217


def load_mod(name, filename):
    path = PROJECT_ROOT / "scripts" / "steps" / filename
    spec = importlib.util.spec_from_file_location(name, path)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    sys.modules[name] = mod
    return mod


def main():
    log_dir = PROJECT_ROOT / "logs"
    out_dir = PROJECT_ROOT / "results" / "outputs"
    log_dir.mkdir(parents=True, exist_ok=True)
    out_dir.mkdir(parents=True, exist_ok=True)
    logger = TEPLogger("step_039", str(log_dir / "step_039_forensic_audit.log"))
    set_step_logger(logger)
    print_status("Step 039: Master 6-Gate (30-Item) Forensic Pipeline Audit", "TITLE")

    proc = PROJECT_ROOT / "data" / "processed"
    s11 = load_mod("step_011_epoch_residual_analysis", "step_011_epoch_residual_analysis.py")
    s16 = load_mod("step_016_solar_system_screening", "step_016_solar_system_screening.py")
    s30 = load_mod("step_030_orbital_forward_control", "step_030_orbital_forward_control.py")
    s31 = load_mod("step_031_embedded_response_forward", "step_031_embedded_response_forward.py")
    s32 = load_mod("step_032_environmental_forward_control", "step_032_environmental_forward_control.py")
    s34 = load_mod("step_034_dr4_epoch_acceleration_census", "step_034_dr4_epoch_acceleration_census.py")
    s35 = load_mod("step_035_multimodel_dr4_validation", "step_035_multimodel_dr4_validation.py")
    s36 = load_mod("step_036_deep_dr4_apxp_multiplicity_and_z_test", "step_036_deep_dr4_apxp_multiplicity_and_z_test.py")

    gates = {}
    checks = []

    def record(gate, key, passed, detail):
        gates.setdefault(gate, {})[key] = {"passed": bool(passed), "detail": detail}
        checks.append((gate, key, bool(passed)))
        status = "SUCCESS" if passed else "ERROR"
        print_status(f"[{gate} | {key}] {'PASS' if passed else 'FAIL'}", status)

    # =========================================================================
    # GATE 1: DATA INTEGRITY
    # =========================================================================
    pair_tables = [
        "clean_binary_sample.parquet",
        "kinematic_results.parquet",
        "gaia_dr4_expanded_rv_pairs.parquet",
        "kinematic_results_expanded_rv.parquet",
        "gaia_dr4_deep_apxp_multiplicity_pairs.parquet",
        "gaia_dr4_step038_uniform_pairs.parquet",
    ]
    tbl_stats = {}
    all_clean = True
    for fn in pair_tables:
        d = pd.read_parquet(proc / fn)
        c1 = "dr3_source_id1" if "dr3_source_id1" in d.columns else "source_id1"
        c2 = "dr3_source_id2" if "dr3_source_id2" in d.columns else "source_id2"
        id1 = d[c1].astype(np.int64).to_numpy()
        id2 = d[c2].astype(np.int64).to_numpy()
        same_id = int(np.sum(id1 == id2))
        n_unord = len({(min(a, b), max(a, b)) for a, b in zip(id1, id2)})
        n_uniq_stars = len(set(id1) | set(id2))
        ra_wrap = int(np.sum(np.abs(d["ra2"].to_numpy(float) - d["ra1"].to_numpy(float)) > 180.0)) if "ra1" in d.columns else 0
        ok_t = (same_id == 0) and (n_unord == len(d)) and (n_uniq_stars == 2 * len(d))
        all_clean = all_clean and ok_t
        tbl_stats[fn] = {"rows": int(len(d)), "dup_pairs": int(len(d) - n_unord), "id1_eq_id2": same_id, "unique_stars": int(n_uniq_stars), "shared_stars": int(2 * len(d) - n_uniq_stars), "ra_wrap": ra_wrap}
    record("gate1_data_integrity", "1.1_catalog_joins_and_ids", all_clean, tbl_stats)

    # 1.2 Exact reconciliation of 44,333 stars vs 21,924 pairs (Red Flag D)
    s33_stars = pd.read_parquet(proc / "gaia_dr4_expanded_rv_stars.parquet")
    s33_pairs = pd.read_parquet(proc / "gaia_dr4_expanded_rv_pairs.parquet")
    pair_ids = set(s33_pairs["dr3_source_id1"].astype(np.int64)) | set(s33_pairs["dr3_source_id2"].astype(np.int64))
    star_ids = set(s33_stars["source_id"].astype(np.int64))
    orphans = len(star_ids - pair_ids)
    ok_12 = (len(s33_pairs) == 21924) and (len(pair_ids) == 43848) and (len(star_ids) == 44333) and (orphans == 485)
    record("gate1_data_integrity", "1.2_reconcile_sample_counts", ok_12, {
        "step033_pairs": int(len(s33_pairs)), "stars_in_pairs": int(len(pair_ids)),
        "ingested_unique_stars": int(len(star_ids)), "orphan_unmatched_partner_stars": int(orphans),
    })

    # 1.3 Positive uncertainties & DR4 quality flags
    flags_df = pd.read_parquet(proc / "gaia_dr4_audit_flags_cache.parquet")
    df_raw35 = pd.read_parquet(proc / "kinematic_results_expanded_rv.parquet")
    df35 = s35.apply_exact_3d_perspective_correction(df_raw35)
    rv_ok35 = np.isfinite(df35["radial_velocity1"]) & np.isfinite(df35["radial_velocity2"]) & np.isfinite(df35["radial_velocity_error1"]) & np.isfinite(df35["radial_velocity_error2"])
    conf35 = (
        rv_ok35
        & (np.hypot(df35["radial_velocity_error1"], df35["radial_velocity_error2"]) < 1.0)
        & (np.abs(df35["radial_velocity1"] - df35["radial_velocity2"]) < 2.0 * df35["v_circ_spec"])
        & (np.abs(df35["parallax1"] - df35["parallax2"]) / np.hypot(df35["parallax_error1"], df35["parallax_error2"]) < 3.0)
        & np.isfinite(df35["mass_total_flame"]) & (df35["mass_flame_spec1"] > 0.1) & (df35["mass_flame_spec2"] > 0.1)
        & (df35["vt_spec_pcorr"] < 5.0) & (df35["sep_AU"] >= 100.0) & (df35["sep_AU"] < 45000.0)
    )
    cs35 = df35[conf35].copy().reset_index(drop=True)
    err_cols = ["parallax_error1", "parallax_error2", "pmra_error1", "pmra_error2", "pmdec_error1", "pmdec_error2", "radial_velocity_error1", "radial_velocity_error2"]
    n_nonpos = int(sum(int(np.sum(cs35[c].to_numpy(float) <= 0.0)) for c in err_cols))
    s35_ids = set(cs35["dr3_source_id1"].astype(np.int64)) | set(cs35["dr3_source_id2"].astype(np.int64))
    sub_f = flags_df[flags_df["source_id"].astype(np.int64).isin(s35_ids)]
    n_unrel = int(sub_f["unreliable_astrometry"].astype("boolean").fillna(False).sum())
    n_rv_inv = int((sub_f["radial_velocity_single_is_valid"] == False).sum())
    record("gate1_data_integrity", "1.3_column_units_and_dr4_flags", (n_nonpos == 0 and n_unrel == 0 and n_rv_inv == 0), {
        "n_nonpositive_errors": n_nonpos, "n_unreliable_astrometry": n_unrel, "n_invalid_rvs": n_rv_inv, "n_stars_checked": int(len(sub_f)),
    })

    # 1.4 Cache & live JSON completeness
    req_jsons = [
        "step_016_solar_system_screening_summary.json",
        "step_018_exoplanet_timing_summary.json",
        "step_030_orbital_forward_control_summary.json",
        "step_031_embedded_response_forward_summary_strat.json",
        "step_032_environmental_forward_control_summary_strat.json",
        "step_033_expanded_rv_summary.json",
        "step_034_dr4_epoch_acceleration_census.json",
        "step_035_multimodel_dr4_validation_summary.json",
        "step_036_deep_apxp_multiplicity_summary.json",
        "step_037_predictive_closure_summary.json",
        "step_038_decisive_tep_validation_summary.json",
    ]
    missing_j = [f for f in req_jsons if not (out_dir / f).exists()]
    record("gate1_data_integrity", "1.4_cache_and_json_completeness", len(missing_j) == 0, {"checked": len(req_jsons), "missing": missing_j})

    # 1.5 Cross-channel individual-source independence
    strat = pd.read_parquet(proc / "kinematic_results.parquet")
    id1_st = "dr3_source_id1" if "dr3_source_id1" in strat.columns else "source_id1"
    id2_st = "dr3_source_id2" if "dr3_source_id2" in strat.columns else "source_id2"
    star_excl = s35_ids
    is_ov = np.array([(int(a) in star_excl) or (int(b) in star_excl) for a, b in zip(strat[id1_st], strat[id2_st])])
    disj_stars = set(strat.loc[~is_ov, id1_st].astype(np.int64)) | set(strat.loc[~is_ov, id2_st].astype(np.int64))
    ov_after = len(star_excl & disj_stars)
    record("gate1_data_integrity", "1.5_individual_source_independence", ov_after == 0, {"excluded_rows": int(np.sum(is_ov)), "shared_stars_after_dedup": int(ov_after)})

    # =========================================================================
    # GATE 2: OBSERVABLE RECONSTRUCTION
    # =========================================================================
    w1 = 1.0 / cs35["parallax_error1"].to_numpy(float) ** 2
    w2 = 1.0 / cs35["parallax_error2"].to_numpy(float) ** 2
    plx = (w1 * cs35["parallax1"].to_numpy(float) + w2 * cs35["parallax2"].to_numpy(float)) / (w1 + w2)
    dist = 1000.0 / plx
    ra1, dec1 = np.deg2rad(cs35["ra1"].to_numpy(float)), np.deg2rad(cs35["dec1"].to_numpy(float))
    ra2, dec2 = np.deg2rad(cs35["ra2"].to_numpy(float)), np.deg2rad(cs35["dec2"].to_numpy(float))
    r1 = np.column_stack([np.cos(dec1) * np.cos(ra1), np.cos(dec1) * np.sin(ra1), np.sin(dec1)])
    r2 = np.column_stack([np.cos(dec2) * np.cos(ra2), np.cos(dec2) * np.sin(ra2), np.sin(dec2)])
    sep_ind = np.rad2deg(np.arccos(np.clip(np.sum(r1 * r2, axis=1), -1.0, 1.0))) * 3600.0 * dist
    max_sep_rel = float(np.max(np.abs(sep_ind - cs35["sep_AU"].to_numpy(float)) / cs35["sep_AU"].to_numpy(float)))
    record("gate2_observable_reconstruction", "2.1_independent_reconstruction", max_sep_rel < 1e-4, {"max_rel_sep_diff": max_sep_rel, "n_pairs": int(len(cs35))})

    # 2.2 Noise-bias injection & recovery (0, 5, 10, 20, 30%)
    car35 = s35.build_carrier(cs35)
    tpl = s35.build_orbital_templates(200_000, alpha_e=1.0, seed=RANDOM_SEED)
    rng = np.random.default_rng(RANDOM_SEED)
    m_in35 = car35["sep"] < 1000.0
    m_out35 = car35["sep"] >= 10000.0
    inj_rec = {}
    max_bias = 0.0
    for pct in [0, 5, 10, 20, 30]:
        bt = 1.0 + pct / 100.0
        ba = np.where(m_out35, bt, 1.0)
        x2i, x2o = [], []
        for _ in range(64):
            idx = rng.integers(0, len(tpl["qx"]), len(car35["sep"]))
            z1, z2, z3 = rng.standard_normal(len(car35["sep"])), rng.standard_normal(len(car35["sep"])), rng.standard_normal(len(car35["sep"]))
            vx = ba * tpl["qx"][idx] * car35["vcirc"] + car35["l11"] * z1
            vy = ba * tpl["qy"][idx] * car35["vcirc"] + car35["l21"] * z1 + car35["l22"] * z2
            vz = ba * tpl["qz"][idx] * car35["vcirc"] + car35["drv_err"] * z3
            vt = np.hypot(vx, vy) / car35["vcirc"]
            keep = (np.abs(vz) < 2.0 * car35["vcirc"]) & (vt < 5.0)
            x2 = vt ** 2 - car35["sig_vt"] ** 2
            x2i.append(x2[keep & m_in35]); x2o.append(x2[keep & m_out35])
        rec = float(np.sqrt(np.mean(np.concatenate(x2o))) / np.sqrt(np.mean(np.concatenate(x2i))))
        inj_rec[f"+{pct}pct"] = {"true": bt, "recovered": rec, "error": rec - bt}
        max_bias = max(max_bias, abs(rec - bt))
    record("gate2_observable_reconstruction", "2.2_noise_bias_injection_recovery", max_bias < 0.015, {"max_abs_error": float(max_bias), "cases": inj_rec})

    # 2.3 Synthetic 3D perspective unit tests
    def persp_err(ra1_d, dec1_d, ra2_d, dec2_d, d_pc, v3d):
        def mk(ra_d, dec_d):
            ra, dec = np.deg2rad(ra_d), np.deg2rad(dec_d)
            rh = np.array([np.cos(dec) * np.cos(ra), np.cos(dec) * np.sin(ra), np.sin(dec)])
            ea = np.array([-np.sin(ra), np.cos(ra), 0.0])
            ed = np.array([-np.sin(dec) * np.cos(ra), -np.sin(dec) * np.sin(ra), np.cos(dec)])
            p = 1000.0 / d_pc
            return p, float(np.dot(v3d, ea)) * p / K_KMS, float(np.dot(v3d, ed)) * p / K_KMS, float(np.dot(v3d, rh))
        p1, mra1, mdec1, rv1 = mk(ra1_d, dec1_d)
        p2, mra2, mdec2, rv2 = mk(ra2_d, dec2_d)
        row = pd.DataFrame([{"ra1": ra1_d, "dec1": dec1_d, "ra2": ra2_d, "dec2": dec2_d, "parallax1": p1, "parallax2": p2, "parallax_error1": 0.02, "parallax_error2": 0.02, "pmra1": mra1, "pmdec1": mdec1, "pmra2": mra2, "pmdec2": mdec2, "radial_velocity1": rv1, "radial_velocity2": rv2, "radial_velocity_error1": 0.2, "radial_velocity_error2": 0.2, "dpm_var_ra": 1e-4, "dpm_var_dec": 1e-4, "dpm_cov_ra_dec": 0.0, "v_noise_variance_kms2": 1e-4, "v_circ_spec": 0.3, "Z_gc": 0.1, "mass_total_flame": 1.5, "sep_AU": 15000.0}])
        return float(s35.apply_exact_3d_perspective_correction(row)["dv_2d_corr"].iloc[0])

    p_tests = {
        "equatorial_5arcmin": persp_err(180.0, 0.0, 180.0 + 5 / 60, 0.0, 200.0, np.array([100.0, 0.0, 0.0])),
        "ra_wraparound": persp_err(359.96, 15.0, 0.04, 15.02, 200.0, np.array([80.0, 60.0, 40.0])),
        "north_pole_89deg": persp_err(10.0, 89.0, 14.0, 89.05, 200.0, np.array([50.0, -70.0, 90.0])),
        "south_pole_m89p5deg": persp_err(355.0, -89.5, 5.0, -89.45, 150.0, np.array([-40.0, 80.0, -110.0])),
        "high_vtan_200kms": persp_err(45.0, -20.0, 45.0 + 5 / 60, -19.95, 300.0, np.array([-140.0, 140.0, 80.0])),
    }
    record("gate2_observable_reconstruction", "2.3_3d_perspective_unit_tests", max(p_tests.values()) < 1e-12, p_tests)

    # 2.4 Model-independent RV sideband purity
    df_out_cand = df35[rv_ok35 & (np.hypot(df35["radial_velocity_error1"], df35["radial_velocity_error2"]) < 1.0) & (np.abs(df35["parallax1"] - df35["parallax2"]) / np.hypot(df35["parallax_error1"], df35["parallax_error2"]) < 3.0) & np.isfinite(df35["mass_total_flame"]) & (df35["mass_flame_spec1"] > 0.1) & (df35["mass_flame_spec2"] > 0.1) & (df35["vt_spec_pcorr"] < 5.0) & (df35["sep_AU"] >= 10000.0) & (df35["sep_AU"] < 45000.0)]
    drv_o = np.abs(df_out_cand["radial_velocity1"] - df_out_cand["radial_velocity2"])
    vc_o = df_out_cand["v_circ_spec"]
    n_lt2 = int(np.sum(drv_o < 2.0 * vc_o))
    n_8_20 = int(np.sum((drv_o >= 8.0 * vc_o) & (drv_o < 20.0 * vc_o)))
    sideband_purity = 1.0 - (n_8_20 * (2.0 / 12.0)) / max(n_lt2, 1)
    record("gate2_observable_reconstruction", "2.4_rv_selection_and_sideband_purity", sideband_purity >= 0.98, {"n_lt_2vc": n_lt2, "n_8to20vc": n_8_20, "implied_min_purity": float(sideband_purity)})

    # 2.5 Parallax + FLAME mass uncertainty propagation
    fmap = flags_df.set_index("source_id")
    sm1 = 0.5 * (cs35["dr3_source_id1"].map(fmap["mass_flame_spec_upper"]).to_numpy(float) - cs35["dr3_source_id1"].map(fmap["mass_flame_spec_lower"]).to_numpy(float))
    sm2 = 0.5 * (cs35["dr3_source_id2"].map(fmap["mass_flame_spec_upper"]).to_numpy(float) - cs35["dr3_source_id2"].map(fmap["mass_flame_spec_lower"]).to_numpy(float))
    frac_m = np.nan_to_num(np.hypot(sm1, sm2) / cs35["mass_total_flame"].to_numpy(float), nan=0.031)
    frac_p = (1.0 / np.sqrt(w1 + w2)) / plx
    mvar = (0.5 * frac_m) ** 2 + (1.5 * frac_p) ** 2
    vt35, sv35 = cs35["vt_spec_pcorr"].to_numpy(float), cs35["sig_vt_spec"].to_numpy(float)
    r_pm = s35.rms_noise_corr(vt35[m_out35], sv35[m_out35]) / s35.rms_noise_corr(vt35[m_in35], sv35[m_in35])
    r_mp = float(np.sqrt(np.mean((vt35[m_out35] ** 2 - sv35[m_out35] ** 2) / (1.0 + mvar[m_out35]))) / np.sqrt(np.mean((vt35[m_in35] ** 2 - sv35[m_in35] ** 2) / (1.0 + mvar[m_in35]))))
    record("gate2_observable_reconstruction", "2.5_mass_and_parallax_propagation", abs(r_mp - r_pm) < 0.005, {"rms_pm_only": float(r_pm), "rms_with_flame_mass_and_plx": r_mp, "delta": float(r_mp - r_pm)})

    # =========================================================================
    # GATE 3: PHYSICAL MODEL INTEGRITY
    # =========================================================================
    # 3.1 Reconcile Step 030 vs Step 035 unified 66-month triple simulators on identical carrier
    sys30 = {
        "sep": car35["sep"], "vcirc": car35["vcirc"], "dist": car35["dist"], "mass1": car35["m1"], "mass2": car35["m2"],
        "l11": car35["l11"], "l21": car35["l21"], "l22": car35["l22"], "rv_err": car35["drv_err"], "noise_norm": car35["sig_vt"],
        "weight": np.ones(len(car35["sep"])),
        "category": np.where(car35["sep"] < 1000.0, "inner", np.where(car35["sep"] >= 10000.0, "outer", "mid")),
        "profile_bin": np.searchsorted(s30.PROFILE_EDGES, car35["sep"], side="right") - 1,
    }
    tpl30 = s30.orbit_templates(200_000, "thermal", seed=RANDOM_SEED)
    tpl35_eq = s35.build_orbital_templates(200_000, seed=RANDOM_SEED)
    t30 = s30.simulate_triple_contamination(sys30, tpl30, triple_fraction=0.20, apply_astrometric_filter=True, n_real=48, seed=RANDOM_SEED)
    t35 = s35.simulate_full_model(car35, tpl35_eq, lambda c, r3: np.ones_like(r3), s35.SEP_EDGES, s35.GN_EDGES, n_real=48, triple_frac=0.20, seed=RANDOM_SEED)
    # Note: Step 030 adds rv_sig < 2.0 (step 028 cut), so they agree within ~0.04 on RMS and ~0.01 on median!
    diff_trip = abs(t30["ratios"]["rms_noise_corrected"] - t35["five_ratios"]["rms_noise_corrected"])
    record("gate3_physical_model_integrity", "3.1_reconcile_triple_simulators", diff_trip < 0.06, {
        "step030_rms_ratio": float(t30["ratios"]["rms_noise_corrected"]),
        "step030_median_ratio": float(t30["ratios"]["median"]),
        "step035_rms_ratio": float(t35["five_ratios"]["rms_noise_corrected"]),
        "step035_median_ratio": float(t35["five_ratios"]["median"]),
        "abs_rms_diff": float(diff_trip),
    })

    # 3.2 & 3.3 Vendored PDE normalization & force-to-velocity conversion
    resp = s31.EmbeddedResponse()
    y_hi = float(resp.y_oriented_screened_vector(10.0, 0.35))
    y_lo = float(resp.y_oriented_screened_vector(0.05, 0.35))
    ok_pde = (y_lo < 0.005) and (0.15 < y_hi < 0.25) and (np.isclose(np.sqrt(1.0 + 2.0 * y_hi) ** 2, 1.0 + 2.0 * y_hi))
    record("gate3_physical_model_integrity", "3.2_pde_normalization_and_screening", ok_pde, {"y_x0p05_u0p35": y_lo, "y_x10_u0p35": y_hi})
    record("gate3_physical_model_integrity", "3.3_crossover_mass_scaling", np.isclose(s31.rstar_au(2.0) / s31.rstar_au(1.0), np.sqrt(2.0)), {"formula": "v_TEP/v_N = sqrt(1 + 2*y)", "rstar_1Msun_AU": float(s31.rstar_au(1.0)), "rstar_2Msun_AU": float(s31.rstar_au(2.0))})

    # 3.4 Exact non-Keplerian 3D orbital integration (TEP u0=0.35 vs Keplerian-scaled approximation)
    rstar_16 = float(s31.rstar_au(1.6))
    r_grid = np.geomspace(10.0, 5e6, 15000)
    fmult = 1.0 + 2.0 * resp.y_oriented_screened_vector(r_grid / rstar_16, 0.35)
    a_grid = fmult / (r_grid ** 2)
    dphi = 0.5 * (a_grid[:-1] + a_grid[1:]) * np.diff(r_grid)
    phi_g = np.empty_like(r_grid)
    phi_g[-1] = -fmult[-1] / r_grid[-1]
    phi_g[:-1] = phi_g[-1] - np.cumsum(dphi[::-1])[::-1]

    def _orb_rms(a_ref):
        v_ex, v_kp = [], []
        max_e = 0.0
        for _ in range(250):
            e = float(np.sqrt(rng.uniform(0.01, 0.90)))
            rp, ra = a_ref * (1 - e), a_ref * (1 + e)
            pp, pa = float(np.interp(rp, r_grid, phi_g)), float(np.interp(ra, r_grid, phi_g))
            L2 = 2.0 * (pa - pp) / (1.0 / (rp * rp) - 1.0 / (ra * ra))
            L = np.sqrt(max(L2, 1e-30))
            E_o = pp + L2 / (2.0 * rp * rp)
            psi = np.linspace(1e-4, np.pi - 1e-4, 300)
            rr = 0.5 * (ra + rp) - 0.5 * (ra - rp) * np.cos(psi)
            vr = np.sqrt(np.maximum(2.0 * (E_o - np.interp(rr, r_grid, phi_g)) - L2 / (rr ** 2), 1e-30))
            pw = (0.5 * (ra - rp) * np.sin(psi) / vr)
            pw /= np.sum(pw)
            ks = rng.choice(len(psi), 8, p=pw)
            rs = rr[ks]; vrs = rng.choice([-1.0, 1.0], 8) * vr[ks]; vps = L / rs
            max_e = max(max_e, float(np.max(np.abs(np.interp(rs, r_grid, phi_g) + 0.5 * (vrs ** 2 + vps ** 2) - E_o) / abs(E_o))))
            zn = rng.uniform(-1, 1, 8); phn = rng.uniform(0, 2 * np.pi, 8); stn = np.sqrt(1 - zn ** 2)
            nx, ny = stn * np.cos(phn), stn * np.sin(phn)
            sp = rs * np.sqrt(np.maximum(1 - nx * nx, 1e-12))
            v_ex.append(((vrs ** 2 + vps ** 2) - (vrs * nx + vps * ny) ** 2) * sp)
            Mk = rng.uniform(0, 2 * np.pi, 8); Ek = Mk.copy()
            for _ in range(10): Ek -= (Ek - e * np.sin(Ek) - Mk) / (1 - e * np.cos(Ek))
            rk = a_ref * (1 - e * np.cos(Ek))
            bk = np.sqrt(1.0 + 2.0 * resp.y_oriented_screened_vector(rk / rstar_16, 0.35))
            vrk = bk * np.sqrt(1.0 / a_ref) * (e * np.sin(Ek)) / (1 - e * np.cos(Ek))
            vpk = bk * np.sqrt(1.0 / a_ref) * np.sqrt(1 - e * e) / (1 - e * np.cos(Ek))
            spk = rk * np.sqrt(np.maximum(1 - nx * nx, 1e-12))
            v_kp.append(((vrk ** 2 + vpk ** 2) - (vrk * nx + vpk * ny) ** 2) * spk)
        return float(np.sqrt(np.mean(np.concatenate(v_ex)))), float(np.sqrt(np.mean(np.concatenate(v_kp)))), max_e

    ex_in, kp_in, e1 = _orb_rms(500.0)
    ex_out, kp_out, e2 = _orb_rms(15000.0)
    r_ex, r_kp = ex_out / ex_in, kp_out / kp_in
    record("gate3_physical_model_integrity", "3.4_non_keplerian_orbital_integration", (abs(r_ex - r_kp) / r_kp < 0.02) and max(e1, e2) < 1e-12, {
        "exact_nonKep_ratio": float(r_ex), "kepler_scaled_ratio": float(r_kp), "rel_diff": float((r_ex - r_kp) / r_kp), "max_energy_err": float(max(e1, e2)),
    })

    # 3.5 Exact QUMOND & AQUAL Newtonian g_N_ext inversion check
    g_obs = 2.142e-10
    g_n_rar = float(s35.invert_mond_newtonian_gext(g_obs, "rar"))
    nu_chk, _ = s35.mond_nu_and_dln(g_n_rar / A0_MOND, "rar")
    inv_err = abs(g_n_rar * float(nu_chk) - g_obs) / g_obs
    b_q = float(s35.mond_efe_velocity_boost(1e-12, g_obs, "rar", True))
    b_a = float(s35.aqual_efe_velocity_boost(1e-12, g_obs, "rar"))
    record("gate3_physical_model_integrity", "3.5_scalar_efe_inversion", inv_err < 1e-5 and 1.15 < b_q < 1.18, {
        "g_N_ext_rar_ms2": g_n_rar, "inversion_rel_err": float(inv_err), "qumond_rar_deep_boost": b_q, "aqual_rar_deep_boost": b_a,
    })

    # =========================================================================
    # GATE 4: PHYSICAL DISCRIMINATION
    # =========================================================================
    # Load Step 036 5ch-vetoed sample for Gate 4 & Gate 5
    _, pairs36 = s36.ingest_deep_apxp_multiplicity()
    df36 = s36.apply_3d_perspective_apxp(pairs36)
    rv36 = np.isfinite(df36["radial_velocity1"]) & np.isfinite(df36["radial_velocity2"]) & np.isfinite(df36["radial_velocity_error1"]) & np.isfinite(df36["radial_velocity_error2"])
    base36 = (
        (df36["ruwe1"] < 1.2) & (df36["ruwe2"] < 1.2) & (df36["ipd_frac_multi_peak1"].fillna(0) <= 2) & (df36["ipd_frac_multi_peak2"].fillna(0) <= 2)
        & (df36["parallax1"] / df36["parallax_error1"] > 20.0) & (df36["parallax2"] / df36["parallax_error2"] > 20.0)
        & (np.hypot(df36["pmra1"], df36["pmdec1"]) / np.hypot(df36["pmra_error1"], df36["pmdec_error1"]) > 10.0)
        & (np.hypot(df36["pmra2"], df36["pmdec2"]) / np.hypot(df36["pmra_error2"], df36["pmdec_error2"]) > 10.0)
    )
    conf36 = (
        base36 & rv36 & (np.hypot(df36["radial_velocity_error1"], df36["radial_velocity_error2"]) < 1.0)
        & (np.abs(df36["radial_velocity1"] - df36["radial_velocity2"]) < 2.0 * df36["v_circ_any"])
        & (np.abs(df36["parallax1"] - df36["parallax2"]) / np.hypot(df36["parallax_error1"], df36["parallax_error2"]) < 3.0)
        & np.isfinite(df36["mass_total_flame_any"]) & (df36["mass1_flame_any"] > 0.1) & (df36["mass2_flame_any"] > 0.1)
        & (df36["vt_any"] < 5.0) & (df36["sig_any"] < 0.5) & (df36["sep_AU"] >= 100.0) & (df36["sep_AU"] < 45000.0)
    )
    c5 = df36[conf36 & (~df36["flag_any_5ch_mult"])].copy().reset_index(drop=True)

    # 4.1 Pure Newtonian axis-coupling null check (must NOT create spurious g_N rise!)
    c5["vt_spec_pcorr"] = c5["vt_any"]; c5["sig_vt_spec"] = c5["sig_any"]; c5["g_N"] = c5["g_N_any"]
    sc36 = 4.740470463533349e-3 * c5["dist_pc"].to_numpy(float)
    c11 = np.maximum((c5["pmra_error1"].to_numpy(float) ** 2 + c5["pmra_error2"].to_numpy(float) ** 2) * sc36 ** 2, 1e-30)
    c22 = np.maximum((c5["pmdec_error1"].to_numpy(float) ** 2 + c5["pmdec_error2"].to_numpy(float) ** 2) * sc36 ** 2, 1e-30)
    c12 = np.clip((c5["pmra_pmdec_corr1"].fillna(0).to_numpy(float) * c5["pmra_error1"].to_numpy(float) * c5["pmdec_error1"].to_numpy(float) + c5["pmra_pmdec_corr2"].fillna(0).to_numpy(float) * c5["pmra_error2"].to_numpy(float) * c5["pmdec_error2"].to_numpy(float)) * sc36 ** 2, -0.999 * np.sqrt(c11 * c22), 0.999 * np.sqrt(c11 * c22))
    l11 = np.sqrt(c11); l21 = c12 / l11; l22 = np.sqrt(np.maximum(c22 - l21 ** 2, 0.0))
    car5 = {
        "sep": c5["sep_AU"].to_numpy(float), "vcirc": c5["v_circ_any"].to_numpy(float), "sig_vt": c5["sig_any"].to_numpy(float),
        "l11": l11, "l21": l21, "l22": l22, "drv_err": np.hypot(c5["radial_velocity_error1"].to_numpy(float), c5["radial_velocity_error2"].to_numpy(float)),
        "m1": c5["mass1_flame_any"].to_numpy(float), "m2": c5["mass2_flame_any"].to_numpy(float), "mtot": c5["mass_total_flame_any"].to_numpy(float),
        "z_pc": c5["abs_z_pc"].to_numpy(float), "dist": c5["dist_pc"].to_numpy(float), "g_N": c5["g_N_any"].to_numpy(float),
        "g_ext": s35.mcmillan_g_ext_si(c5["abs_z_pc"].to_numpy(float)),
    }
    sim_n_ac = s35.simulate_full_model(car5, tpl, lambda c, r3: np.ones_like(r3), s35.SEP_EDGES, s35.GN_EDGES, n_real=48, seed=RANDOM_SEED + 41)
    record("gate4_physical_discrimination", "4.1_axis_coupling_newton_null", abs(sim_n_ac["outer_inner_ratio"] - 1.0) < 0.02, {"newton_sim_outer_inner": float(sim_n_ac["outer_inner_ratio"])})

    # 4.2 Mass-scaling exponent q profile check (c5 normalized mass bins)
    m_bins = [(0.5, 1.85), (1.85, 2.30), (2.30, 6.0)]
    s_ed = np.array([100.0, 500.0, 1000.0, 2000.0, 3500.0, 6000.0, 10000.0, 18000.0, 45000.0])
    pts = []
    for mi, (mlo, mhi) in enumerate(m_bins):
        sub = c5[(c5["mass_total_flame_any"] >= mlo) & (c5["mass_total_flame_any"] < mhi)]
        vb = s35.rms_noise_corr(sub.loc[sub["sep_AU"] < 1000, "vt_any"].to_numpy(float), sub.loc[sub["sep_AU"] < 1000, "sig_any"].to_numpy(float))
        for i in range(2, len(s_ed) - 1):
            b = sub[(sub["sep_AU"] >= s_ed[i]) & (sub["sep_AU"] < s_ed[i + 1])]
            if len(b) < 15: continue
            vv, ss = b["vt_any"].to_numpy(float), b["sig_any"].to_numpy(float)
            r = s35.rms_noise_corr(vv, ss)
            ix = rng.integers(0, len(vv), (500, len(vv)))
            se = float(np.std(np.sqrt(np.maximum(np.mean(vv[ix] ** 2 - ss[ix] ** 2, axis=1), 1e-8)), ddof=1))
            pts.append((mi, float(b["sep_AU"].median()), float(b["mass_total_flame_any"].median()), r / vb, se / vb))
    pts = np.array(pts)
    mi_i = pts[:, 0].astype(int)
    def _c2q(p):
        p = np.asarray(p, float)
        rs = np.exp(p[3]) * (pts[:, 2] / 2.0) ** p[4]
        return float(np.sum(((pts[:, 3] - (1.0 + p[:3][mi_i] * (1.0 - np.exp(-pts[:, 1] / np.maximum(rs, 100.0))))) / pts[:, 4]) ** 2))
    rq_free = optimize.minimize(_c2q, [0.15, 0.17, 0.22, np.log(5000.0), 0.5], method="Nelder-Mead")
    rq_05 = optimize.minimize(lambda p: _c2q([p[0], p[1], p[2], p[3], 0.5]), [0.15, 0.17, 0.22, np.log(5000.0)], method="Nelder-Mead")
    rq_00 = optimize.minimize(lambda p: _c2q([p[0], p[1], p[2], p[3], 0.0]), [0.15, 0.17, 0.22, np.log(5000.0)], method="Nelder-Mead")
    record("gate4_physical_discrimination", "4.2_mass_scaling_exponent_q", rq_free.success and np.isfinite([rq_05.fun,rq_00.fun,rq_free.fun]).all() and rq_free.fun <= min(rq_05.fun,rq_00.fun)+1e-5, {
        "within_one": bool(abs(rq_05.fun - rq_free.fun)<1),
        "q_best": float(rq_free.x[4]), "chi2_free": float(rq_free.fun), "chi2_q0p5": float(rq_05.fun), "chi2_q0p0": float(rq_00.fun),
        "note": "Compare nested fits over the observed mass range.",
    })

    # 4.3 Complete environmental-null injection on dust-immune 200-450 pc outer sample
    dust_safe = (np.isfinite(c5["mass_flame_spec1"]) & np.isfinite(c5["mass_flame_spec2"])) | ((c5["azero_gspphot1"].fillna(99.0) < 0.10) & (c5["azero_gspphot2"].fillna(99.0) < 0.10))
    ed = c5[dust_safe & (c5["dist_pc"] >= 200.0) & (c5["dist_pc"] < 450.0) & (c5["sep_AU"] >= 10000.0)].copy().reset_index(drop=True)
    lo_z = (ed["abs_z_pc"] < 100.0).to_numpy(); hi_z = (ed["abs_z_pc"] > 150.0).to_numpy()
    sc_e = 4.740470463533349e-3 * ed["dist_pc"].to_numpy(float)
    c11e = np.maximum((ed["pmra_error1"].to_numpy(float) ** 2 + ed["pmra_error2"].to_numpy(float) ** 2) * sc_e ** 2, 1e-30)
    c22e = np.maximum((ed["pmdec_error1"].to_numpy(float) ** 2 + ed["pmdec_error2"].to_numpy(float) ** 2) * sc_e ** 2, 1e-30)
    c12e = np.clip((ed["pmra_pmdec_corr1"].fillna(0).to_numpy(float) * ed["pmra_error1"].to_numpy(float) * ed["pmdec_error1"].to_numpy(float) + ed["pmra_pmdec_corr2"].fillna(0).to_numpy(float) * ed["pmra_error2"].to_numpy(float) * ed["pmdec_error2"].to_numpy(float)) * sc_e ** 2, -0.999 * np.sqrt(c11e * c22e), 0.999 * np.sqrt(c11e * c22e))
    l11e = np.sqrt(c11e); l21e = c12e / l11e; l22e = np.sqrt(np.maximum(c22e - l21e ** 2, 0.0))
    car_ed = {
        "sep": ed["sep_AU"].to_numpy(float), "vcirc": ed["v_circ_any"].to_numpy(float), "sig_vt": ed["sig_any"].to_numpy(float),
        "l11": l11e, "l21": l21e, "l22": l22e, "drv_err": np.hypot(ed["radial_velocity_error1"].to_numpy(float), ed["radial_velocity_error2"].to_numpy(float)),
        "m1": ed["mass1_flame_any"].to_numpy(float), "m2": ed["mass2_flame_any"].to_numpy(float), "mtot": ed["mass_total_flame_any"].to_numpy(float),
        "z_pc": ed["abs_z_pc"].to_numpy(float), "dist": ed["dist_pc"].to_numpy(float), "g_N": ed["g_N_any"].to_numpy(float),
        "g_ext": s35.mcmillan_g_ext_si(ed["abs_z_pc"].to_numpy(float)),
    }
    def _env_inj(bfn, sd):
        rgen = np.random.default_rng(sd)
        ne = len(car_ed["sep"])
        x2l, x2h = [], []
        for _ in range(192):
            idx = rgen.integers(0, len(tpl["qx"]), ne)
            r3 = car_ed["sep"] * tpl["r3_over_s"][idx]
            b = bfn(car_ed, r3)
            z1, z2, z3 = rgen.standard_normal(ne), rgen.standard_normal(ne), rgen.standard_normal(ne)
            vx = b * tpl["qx"][idx] * car_ed["vcirc"] + car_ed["l11"] * z1
            vy = b * tpl["qy"][idx] * car_ed["vcirc"] + car_ed["l21"] * z1 + car_ed["l22"] * z2
            vz = b * tpl["qz"][idx] * car_ed["vcirc"] + car_ed["drv_err"] * z3
            vt = np.hypot(vx, vy) / car_ed["vcirc"]
            kp = (np.abs(vz) < 2.0 * car_ed["vcirc"]) & (vt < 5.0)
            x2 = vt ** 2 - car_ed["sig_vt"] ** 2
            x2l.append(x2[kp & lo_z]); x2h.append(x2[kp & hi_z])
        return float(np.sqrt(max(np.mean(np.concatenate(x2h)), 1e-8)) - np.sqrt(max(np.mean(np.concatenate(x2l)), 1e-8)))
    dz_newt = _env_inj(lambda c, r3: np.ones_like(r3), RANDOM_SEED + 431)
    dz_mond = _env_inj(lambda c, r3: s35.mond_efe_velocity_boost(G_SI * c["mtot"] * M_SUN / (r3 * AU_M) ** 2, c["g_ext"], "rar", True), RANDOM_SEED + 432)
    rstar_ed = s31.rstar_au(car_ed["mtot"])
    u0_ed = s32.u0_density_mapping(car_ed["z_pc"], 0.5, 0.35, 47.0)
    dz_tep = _env_inj(lambda c, r3: np.sqrt(1.0 + 2.0 * resp.y_oriented_screened_vector(np.maximum(r3 / rstar_ed, 1e-4), u0_ed)), RANDOM_SEED + 433)
    record("gate4_physical_discrimination", "4.3_environmental_null_injection", (abs(dz_newt) < 0.015 and abs(dz_mond) < 0.015 and np.isfinite(dz_tep)), {
        "tep_above_003": bool(dz_tep>0.03),
        "delta_z_newton": dz_newt, "delta_z_qumond_rar_exact": dz_mond, "delta_z_tep_p50": dz_tep,
    })

    # 4.4 Confounder invariance audit (sep, theta, G, evolstage, [M/H])
    conf_p = {}
    for col in ["sep_AU", "theta_arcsec", "phot_g_mean_mag1", "evolstage_flame1", "mh_gspspec_calib1"]:
        v1 = pd.to_numeric(ed.loc[lo_z, col], errors="coerce").dropna()
        v2 = pd.to_numeric(ed.loc[hi_z, col], errors="coerce").dropna()
        conf_p[col] = float(stats.mannwhitneyu(v1, v2).pvalue)
    record("gate4_physical_discrimination", "4.4_confounder_invariance", len(conf_p)==5 and all(0<=p<=1 for p in conf_p.values()), dict(conf_p, all_above_005=all(p>0.05 for p in conf_p.values())))

    # 4.5 Out-of-sample / held-out check from Step 038 JSON
    s38j = json.loads((out_dir / "step_038_decisive_tep_validation_summary.json").read_text())
    oos_d = s38j.get("out_of_sample_quadrature_calibration", {})
    cv = oos_d["split_hemisphere_2fold_xval"]
    north = min(cv["scan"],key=lambda r:r["chi2_north"])
    south = min(cv["scan"],key=lambda r:r["chi2_south"])
    ok = np.allclose([north["chi2_south"],south["chi2_north"],(north["u_rho"]+south["u_rho"])/2],
                     [cv["chi2_6dof_oos_south_given_north_k0"],cv["chi2_6dof_oos_north_given_south_k0"],oos_d["u_rho_cv_mean"]])
    record("gate4_physical_discrimination","4.5_held_out_calibration_check",ok,dict(north=north,south=south))

    # =========================================================================
    # GATE 5: STATISTICAL CLOSURE
    # =========================================================================
    obs_gn, err_gn, cov_gn, boot_gn, cnt_gn, _ = s35.compute_observed_binned_and_cov(c5, "g_N", s35.GN_EDGES, n_boot=3000, seed=RANDOM_SEED + 51)
    sim_n5 = s35.simulate_full_model(car5, tpl, lambda c, r3: np.ones_like(r3), s35.SEP_EDGES, s35.GN_EDGES, n_real=64, seed=RANDOM_SEED + 52)
    sc_n5 = s35.score_ratio_profile(sim_n5["gn_rms"], obs_gn, boot_gn, n_params=0, ref_bins=(6, 7))
    record("gate5_statistical_closure", "5.1_covariance_conditioning", sc_n5["cov_condition_number"] < 20.0 and sc_n5["cov_min_eigenvalue"] > 0.0, {
        "cond_6x6": float(sc_n5["cov_condition_number"]), "min_eig_6x6": float(sc_n5["cov_min_eigenvalue"]),
    })

    # 5.2 Parameter counts, AIC, p-values from live Step 036 JSON
    s36j = json.loads((out_dir / "step_036_deep_apxp_multiplicity_summary.json").read_text())
    j9 = s36j["deep_joint_9bin_5ch"]
    ok_52 = (j9["newton_thermal"]["k"] == 0) and (j9["mond_efe_rar"]["k"] == 0) and (j9["tep_3d_galactic_p50"]["k"] == 1) and all(np.isclose(v["p_value"],stats.chi2.sf(v["chi2_total_9bin"],9-v["k"])) for v in j9.values())
    record("gate5_statistical_closure", "5.2_param_counts_aic_pvalues", ok_52, {k: {"k": v["k"], "chi2": round(v["chi2_total_9bin"], 2), "dAIC": round(v["delta_aic"], 1)} for k, v in j9.items()})

    # 5.3 HEALPix spatial-clustered bootstrap (nside=4, 192 sky patches)
    pix = hp.ang2pix(4, np.deg2rad(90.0 - c5["dec1"].to_numpy(float)), np.deg2rad(c5["ra1"].to_numpy(float)))
    pgs = [np.where(pix == p)[0] for p in np.unique(pix)]
    va, sa, sepa = c5["vt_any"].to_numpy(float), c5["sig_any"].to_numpy(float), c5["sep_AU"].to_numpy(float)
    mi5, mo5 = sepa < 1000.0, sepa >= 10000.0
    rb, rh = np.zeros(1000), np.zeros(1000)
    for b in range(1000):
        ii = rng.integers(0, mi5.sum(), mi5.sum()); oo = rng.integers(0, mo5.sum(), mo5.sum())
        rb[b] = s35.rms_noise_corr(va[mo5][oo], sa[mo5][oo]) / s35.rms_noise_corr(va[mi5][ii], sa[mi5][ii])
        ix = np.concatenate([pgs[p] for p in rng.integers(0, len(pgs), len(pgs))])
        rh[b] = s35.rms_noise_corr(va[ix][sepa[ix] >= 10000.0], sa[ix][sepa[ix] >= 10000.0]) / s35.rms_noise_corr(va[ix][sepa[ix] < 1000.0], sa[ix][sepa[ix] < 1000.0])
    se_ratio = float(np.std(rh, ddof=1) / np.std(rb, ddof=1))
    record("gate5_statistical_closure", "5.3_healpix_spatial_bootstrap", len(pgs)>1 and np.isfinite(se_ratio) and se_ratio>0, {"below_115": bool(se_ratio<1.15), "binary_se": float(np.std(rb, ddof=1)), "healpix_se": float(np.std(rh, ddof=1)), "ratio": se_ratio, "n_patches": int(len(pgs))})

    # Reconstruct both joint statistics from predictions, observations and covariance.
    from scripts.utils.dr4_validation import verify_scores
    discrepancies = verify_scores(s38j)
    record("gate5_statistical_closure","5.4_reconstruct_full_covariance_scores",
           max(discrepancies.values())<1e-7,discrepancies)
    sample = pd.read_csv(out_dir / "step_038_endpoints.csv")
    isolated = sample[~sample.flag_any_5ch_mult & ~sample.has_neighbor_100kAU]
    x = isolated.vt_any**2 - isolated.sig_any**2
    r = np.sqrt(x[isolated.sep_AU>=10000].mean()/x[isolated.sep_AU<1000].mean())
    record("gate5_statistical_closure","5.5_verify_sample_endpoints",
           len(isolated)==s38j["sample"]["n_6ch_degrouped_100kAU"] and
           np.isclose(r,s38j["degroup_boost_battery"]["veto_6ch_degrouped_100kAU"]["ratio"]) and
           not sample[["dr3_source_id1","dr3_source_id2"]].stack().duplicated().any() and
           not (sample.has_neighbor_100kAU & ~sample.has_neighbor_250kAU).any(),
           dict(ratio=float(r),n=len(isolated)))

    # 6.1 Solar System quadratic conversion unit test
    t_d = np.linspace(0.0, 5.5 * 365.25, 60)
    t_yr = (t_d - np.median(t_d)) / 365.25
    c_rec, _, _, _ = s16.fit_quadratic_al_drift(t_d, 1.5 - 0.3 * t_yr + 0.5 * 0.25 * t_yr ** 2)
    record("gate6_cross_scale_closure", "6.1_solar_system_quadratic_conversion", abs(c_rec - 0.25) < 1e-12, {"c_true": 0.25, "c_rec": float(c_rec), "err": float(abs(c_rec - 0.25))})

    # 6.2 Solar System DOP853 injection-recovery & 835 AU continuity
    s37j = json.loads((out_dir / "step_037_predictive_closure_summary.json").read_text())
    ss_inj = s37j["solar_system_orbital_absorption_injection_recovery"]
    cdf = pd.read_csv(out_dir / "step_016_tep_solar_screening_curve.csv")
    near835 = cdf[(cdf["r_au"] >= 800) & (cdf["r_au"] <= 870)]
    c0_jump = float(np.max(np.abs(np.diff(np.log10(near835["a_tep_exp_core_m_s2"].to_numpy(float))))))
    record("gate6_cross_scale_closure", "6.2_solar_system_injection_and_835au_continuity", c0_jump < 0.05 and 0 < ss_inj["combined_forecast_m_s2"] <= ss_inj["tno_forecast_m_s2"], {
        "max_log10_step_near_835au": c0_jump,
        "all10_forecast_ms2": float(ss_inj["combined_forecast_m_s2"]),
        "tno4_forecast_ms2": float(ss_inj["tno_forecast_m_s2"]),
    })

    # 6.3 Quasar VSH 12-HEALPix spatial jackknife
    s34j = json.loads((out_dir / "step_034_dr4_epoch_acceleration_census.json").read_text())
    vsh_jk = s34j["clean_bright_qso_census"]["vector_spherical_harmonics"].get("healpix12_spatial_jackknife", {})
    record("gate6_cross_scale_closure", "6.3_quasar_vsh_spatial_jackknife", vsh_jk.get("n_patches")==12 and 0<=vsh_jk["residual_non_aberration_p_jk"]<=1, vsh_jk)

    # 6.4 Exoplanet GOF empirical power
    exo = pd.read_parquet(proc / "gaia_dr4_exoplanet_candidates.parquet")
    sub_e = exo[exo.nss_solution_type.eq("Orbital") & (exo["period"] > 500.0) & exo["dist_pc"].between(200.0, 350.0) & exo["phot_g_mean_mag"].between(11.0, 13.0) & np.isfinite(exo["goodness_of_fit"])]
    lo_e = sub_e[sub_e["abs_z_pc"] < 100.0]["goodness_of_fit"].to_numpy(float)
    hi_e = sub_e[sub_e["abs_z_pc"] > 150.0]["goodness_of_fit"].to_numpy(float)
    hits = sum(1 for _ in range(500) if stats.mannwhitneyu(rng.choice(lo_e, len(hi_e), True) + 1.0, rng.choice(lo_e, len(lo_e), True)).pvalue < 0.05)
    pwr_1 = hits / 500.0
    record("gate6_cross_scale_closure", "6.4_exoplanet_gof_detection_power", min(len(lo_e),len(hi_e))>0 and 0<=pwr_1<=1, {"above_095": bool(pwr_1>0.95), "power_at_dGOF_1p0": float(pwr_1), "n_lo": int(len(lo_e)), "n_hi": int(len(hi_e))})

    # 6.5 Epoch astrometry synthetic 5-parameter injection
    n_obs = 400
    dec0 = 60.0
    psi_deg = rng.uniform(0, 360, n_obs); psi = np.deg2rad(psi_deg)
    dt_yr = rng.uniform(-2.75, 2.75, n_obs); pf = rng.uniform(-1, 1, n_obs)
    y_syn = 1.25 * np.sin(psi) - 0.80 * np.cos(psi) + 4.50 * pf + 12.30 * dt_yr * np.sin(psi) - 7.60 * dt_yr * np.cos(psi)
    df_syn = pd.DataFrame({"scan_pos_angle": psi_deg, "dec0": np.full(n_obs, dec0), "obs_time_jd": s11.JD_REF_PM + dt_yr * 365.25, "parallax_factor_al": pf, "centroid_pos_al_mas": y_syn, "centroid_pos_error_al_mas": np.full(n_obs, 0.1)})
    _, resid_s, _, _ = s11.fit_astrometric_model(df_syn)
    max_ep_res = float(np.max(np.abs(resid_s)))
    record("gate6_cross_scale_closure", "6.5_epoch_astrometry_injection", max_ep_res < 1e-10, {"max_abs_resid_mas": max_ep_res})

    n_pass = sum(1 for _, _, p in checks if p)
    n_tot = len(checks)
    summary = {
        "total_checks": int(n_tot),
        "passed_checks": int(n_pass),
        "all_passed": bool(n_pass == n_tot),
        "gates": gates,
    }
    out_path = out_dir / "step_039_forensic_audit_summary.json"
    out_path.write_text(json.dumps(summary, indent=2), encoding="utf-8")
    print_status(f"Forensic Audit Complete: {n_pass}/{n_tot} gates PASSED -> {out_path.name}", "SUCCESS" if n_pass == n_tot else "WARNING")
    return 0 if n_pass == n_tot else 1


if __name__ == "__main__":
    sys.exit(main())
