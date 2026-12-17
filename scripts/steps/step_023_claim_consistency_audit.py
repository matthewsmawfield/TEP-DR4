#!/usr/bin/env python3
"""
Step 023: Claim Consistency Audit for TEP-DR4

Verifies that the manuscript HTML source components (site/components/*.html),
generated markdown (G35-TEP-DR4-v0.1-Delphi.md), release metadata, and vendored
theory tables are consistent with the executed Gaia DR4 stratified validation
pipeline outputs (Steps 000-002 and Block Ib Steps 026-032) and the DR4
prerelease epoch-astrometry validation (Steps 010-014).
"""

import json
import os
import sys
from pathlib import Path

import pandas as pd

PROJECT_ROOT = Path(__file__).resolve().parent.parent.parent
sys.path.insert(0, str(PROJECT_ROOT))

from scripts.utils.logger import TEPLogger, print_status, set_step_logger

OUTPUTS = PROJECT_ROOT / "results" / "outputs"
COMPONENTS = PROJECT_ROOT / "site" / "components"
THEORY_DIR = PROJECT_ROOT / "data" / "theory"


def read_text(path: Path) -> str:
    return path.read_text(encoding="utf-8") if path.exists() else ""


def add_check(rows, name, passed, detail, severity="error"):
    rows.append(
        {
            "check": name,
            "passed": bool(passed),
            "severity": severity,
            "detail": detail,
        }
    )


def run_claim_consistency_audit():
    print_status("Initializing TEP-DR4 Claim Consistency Audit", "TITLE")
    run_tag = os.environ.get("TEP_DR4_RUN_TAG", "_strat")

    required_files = [
        "step_000_strat50k_ingestion_summary.json",
        f"step_001_sample_selection_summary{run_tag}.json",
        f"002_beta_mlr_calibration{run_tag}.json",
        f"step_026_selection_function_summary{run_tag}.json",
        f"step_027_second_moment_summary{run_tag}.json",
        f"step_028_rv_confirmation_summary{run_tag}.json",
        f"step_029_matched_environmental_onset_summary{run_tag}.json",
        f"step_030_orbital_forward_control_summary{run_tag}.json",
        f"step_031_embedded_response_forward_summary{run_tag}.json",
        f"step_032_environmental_forward_control_summary{run_tag}.json",
        "step_014_tep_summary.json",
        "step_015_solar_system_ingestion_summary.json",
        "step_016_solar_system_screening_summary.json",
        "step_017_exoplanet_ingestion_summary.json",
        "step_018_exoplanet_timing_summary.json",
        "step_033_expanded_rv_summary.json",
        "step_034_dr4_epoch_acceleration_census.json",
        "step_035_multimodel_dr4_validation_summary.json",
        "step_036_deep_apxp_multiplicity_summary.json",
        "step_037_predictive_closure_summary.json",
        "step_038_decisive_tep_validation_summary.json",
    ]
    missing = [name for name in required_files if not (OUTPUTS / name).exists()]
    if missing:
        print_status(f"Missing required outputs: {', '.join(missing)}", "ERROR")
        sys.exit(1)

    s000 = json.loads(read_text(OUTPUTS / "step_000_strat50k_ingestion_summary.json"))
    s001 = json.loads(read_text(OUTPUTS / f"step_001_sample_selection_summary{run_tag}.json"))
    beta = json.loads(read_text(OUTPUTS / f"002_beta_mlr_calibration{run_tag}.json"))
    s026 = json.loads(read_text(OUTPUTS / f"step_026_selection_function_summary{run_tag}.json"))
    s027 = json.loads(read_text(OUTPUTS / f"step_027_second_moment_summary{run_tag}.json"))
    s028 = json.loads(read_text(OUTPUTS / f"step_028_rv_confirmation_summary{run_tag}.json"))
    s029 = json.loads(read_text(OUTPUTS / f"step_029_matched_environmental_onset_summary{run_tag}.json"))
    s030 = json.loads(read_text(OUTPUTS / f"step_030_orbital_forward_control_summary{run_tag}.json"))
    s031 = json.loads(read_text(OUTPUTS / f"step_031_embedded_response_forward_summary{run_tag}.json"))
    s032 = json.loads(read_text(OUTPUTS / f"step_032_environmental_forward_control_summary{run_tag}.json"))
    s014 = json.loads(read_text(OUTPUTS / "step_014_tep_summary.json"))
    s015 = json.loads(read_text(OUTPUTS / "step_015_solar_system_ingestion_summary.json"))
    s016 = json.loads(read_text(OUTPUTS / "step_016_solar_system_screening_summary.json"))
    s017 = json.loads(read_text(OUTPUTS / "step_017_exoplanet_ingestion_summary.json"))
    s018 = json.loads(read_text(OUTPUTS / "step_018_exoplanet_timing_summary.json"))
    s033 = json.loads(read_text(OUTPUTS / "step_033_expanded_rv_summary.json"))
    s034 = json.loads(read_text(OUTPUTS / "step_034_dr4_epoch_acceleration_census.json"))
    s035 = json.loads(read_text(OUTPUTS / "step_035_multimodel_dr4_validation_summary.json"))
    s036 = json.loads(read_text(OUTPUTS / "step_036_deep_apxp_multiplicity_summary.json"))
    s037 = json.loads(read_text(OUTPUTS / "step_037_predictive_closure_summary.json"))
    s038 = json.loads(read_text(OUTPUTS / "step_038_decisive_tep_validation_summary.json"))

    manuscript_source = "\n".join(
        read_text(path) for path in sorted(COMPONENTS.glob("*.html"))
    )
    generated = read_text(PROJECT_ROOT / "G35-TEP-DR4-v0.1-Delphi.md")

    version_txt = read_text(PROJECT_ROOT / "version.txt")
    site_bib = read_text(PROJECT_ROOT / "site" / "CITATION.bib")
    root_cff = read_text(PROJECT_ROOT / "CITATION.cff")
    site_cff = read_text(PROJECT_ROOT / "site" / "CITATION.cff")
    version_json = read_text(PROJECT_ROOT / "VERSION.json")
    manifest_json = read_text(PROJECT_ROOT / "site" / "manifest.json")

    rows = []

    # 1. Vendored standalone PDE tables
    theory_manifest = THEORY_DIR / "MANIFEST.json"
    theory_ok = theory_manifest.exists() and len(json.loads(read_text(theory_manifest)).get("files", [])) >= 5
    add_check(
        rows,
        "vendored_pde_tables_present",
        theory_ok,
        f"data/theory/MANIFEST.json exists={theory_manifest.exists()}",
    )

    # 2. Non-circular MLR calibration
    add_check(
        rows,
        "beta_calibration_non_circular",
        beta.get("calibration_mode") in {"spectroscopic", "literature_prior"}
        and beta.get("reference", "").startswith("Spectroscopic-only"),
        f"mode={beta.get('calibration_mode')}, p_value={beta.get('p_value')}",
    )

    # 3. Stratified DR4 sample counts in manuscript
    n_pairs_str = f"{int(s000['n_pairs']):,}"
    n_pure_str = f"{int(s001['final_count']):,}"
    n_rv_conf = int(s028["primary_confirmed_count"])
    add_check(
        rows,
        "dr4_stratified_sample_counts_present",
        n_pairs_str in manuscript_source and n_pure_str in manuscript_source and str(n_rv_conf) in manuscript_source,
        f"expected pairs={n_pairs_str}, pure={n_pure_str}, rv_confirmed={n_rv_conf}",
    )

    # 4. RV confirmation headline RMS ratio & purity controls
    rms_ratio = f"{s028['outer_inner_ratio_test']['observed']['rms_noise_corrected']:.3f}"
    nonvar_ratio = f"{s028['purity_subset_controls']['non_variable_only']['observed']['rms_noise_corrected']:.3f}"
    ultra_ratio = f"{s028['purity_subset_controls']['ultra_clean']['observed']['rms_noise_corrected']:.3f}"
    add_check(
        rows,
        "rv_confirmation_and_purity_controls_present",
        rms_ratio in manuscript_source and nonvar_ratio in manuscript_source and ultra_ratio in manuscript_source,
        f"RMS={rms_ratio}, non_variable={nonvar_ratio}, ultra_clean={ultra_ratio}",
    )

    # 5. Exact 5x5 covariance Mahalanobis tests (Step 030-031)
    newt_cov = f"{s031['thermal_primary']['newtonian']['fit']['chi2_covariance_5dof']:.2f}"
    emb_cov = f"{s031['thermal_primary']['canonical_embedded']['fit']['chi2_covariance_5dof']:.2f}"
    emb_rms = f"{s031['thermal_primary']['canonical_embedded']['ratios']['rms_noise_corrected']:.3f}"
    add_check(
        rows,
        "embedded_operator_covariance_mahalanobis_present",
        newt_cov in manuscript_source and emb_cov in manuscript_source and emb_rms in manuscript_source,
        f"Newtonian chi2_cov={newt_cov}, canonical embedded chi2_cov={emb_cov}, pred RMS={emb_rms}",
    )

    # 6. Selection-aware hierarchical-triple forward control (Step 030)
    triple_rms_10 = f"{s030['triple_contamination_controls'][0]['ratios']['rms_noise_corrected']:.2f}"
    add_check(
        rows,
        "triple_forward_control_present",
        "hierarchical-triple" in manuscript_source and triple_rms_10 in manuscript_source,
        f"10% filtered triple RMS ratio={triple_rms_10}",
    )

    # 7. Environmental onset & Step 032 responsive-window forward control
    obs_1to8 = f"{s029['primary']['average_differential_increment_1to8kAU']['observed']:+.3f}"
    pred_p667 = f"{s032['models']['density_p0p667']['fit']['average_prediction_2to16kAU']:+.3f}"
    chi2_p667 = f"{s032['models']['density_p0p667']['fit']['chi2_independent_bins_2to16kAU']:.2f}"
    add_check(
        rows,
        "environmental_forward_control_present",
        obs_1to8 in manuscript_source and pred_p667 in manuscript_source and chi2_p667 in manuscript_source,
        f"Step 029 1-8kAU={obs_1to8}, Step 032 p=2/3 2-16kAU={pred_p667} (chi2={chi2_p667})",
    )

    # 8. DR3 baseline preserved without stale numbers
    add_check(
        rows,
        "no_stale_dr3_numbers",
        "2{,}583" not in manuscript_source and "0.370" not in manuscript_source and "2{,}646" in manuscript_source,
        "DR3 baseline R_s=2,646 present; stale 2,583 / 0.370 absent",
    )

    # 9. Epoch prerelease validation intact
    add_check(
        rows,
        "epoch_prerelease_validated",
        s014.get("pipeline_status") == "validated",
        f"status={s014.get('pipeline_status')}",
    )

    # 9b. Live Gaia DR4 Solar System & TEP-9 screening claims present
    n_sso_obs = f"{int(s015['n_epoch_observations']):,}"
    n_outer_sso = str(int(s015["n_outer_sso_selected"]))
    add_check(
        rows,
        "solar_system_dr4_and_tep9_claims_present",
        n_sso_obs in manuscript_source and n_outer_sso in manuscript_source and "Sedna" in manuscript_source and "Eris" in manuscript_source,
        f"expected SSO obs={n_sso_obs}, outer_sso={n_outer_sso}, Sedna/Eris documented",
    )

    # 9c. Live Gaia DR4 Exoplanet screened-regime claims present
    n_exo_hosts = f"{int(s017['n_unique_hosts']):,}"
    n_exo_orb = f"{int(s018['n_orbital_analyzed']):,}"
    matched_gof = s018["gof_environmental_tests"]["matched_200_350pc_G11_13_gt_500d"]
    gof_lo = f"{matched_gof['median_gof_low_z']:+.3f}"
    gof_hi = f"{matched_gof['median_gof_high_z']:+.3f}"
    add_check(
        rows,
        "exoplanet_dr4_screened_claims_present",
        n_exo_hosts in manuscript_source and n_exo_orb in manuscript_source and gof_lo in manuscript_source and gof_hi in manuscript_source,
        f"expected hosts={n_exo_hosts}, orbits={n_exo_orb}, matched GOF={gof_lo}/{gof_hi}",
    )

    # 9d. Expanded bright RV-confirmed & spectroscopic-mass claims present (Step 033)
    n_exp_rv = f"{int(s033['n_rv_confirmed']):,}"
    beta_flame = f"{s033['spectroscopic_mlr_calibration']['beta_mlr_direct_flame']:.3f}"
    spec_newt_cov = f"{s033['spectroscopic_mass_forward_models']['newtonian_thermal']['fit']['chi2_covariance_5dof']:.2f}"
    spec_mid_cov = f"{s033['spectroscopic_mass_forward_models']['corpus_midplane_u0_0p20']['fit']['chi2_covariance_5dof']:.2f}"
    add_check(
        rows,
        "expanded_rv_and_spectroscopic_mass_claims_present",
        n_exp_rv in manuscript_source
        and beta_flame in manuscript_source
        and spec_newt_cov in manuscript_source
        and spec_mid_cov in manuscript_source
        and "mass_flame_spec" in manuscript_source,
        f"expected n_rv={n_exp_rv}, beta={beta_flame}, chi2_cov={spec_newt_cov}/{spec_mid_cov}",
    )

    # 9e. Live full-archive Gaia DR4 66-month QSO VSH & acceleration census present (Step 034)
    n_qso_total = f"{int(s034['vari_agn_total_count']):,}"
    cbq = s034["clean_bright_qso_census"]
    n_qso_vsh = f"{int(cbq['n_qsos']):,}"
    vsh = cbq.get("vector_spherical_harmonics", {})
    g_mag_str = f"{vsh.get('glide_dipole_mag_uas_yr', 0.0):.2f}"
    g_res_str = f"{vsh.get('residual_non_aberration_dipole_mag_uas_yr', 0.0):.2f}"
    q_rms_str = f"{vsh.get('quadrupole_l2_rms_uas_yr', 0.0):.2f}"
    qso_ok = (
        n_qso_vsh in manuscript_source
        and g_mag_str in manuscript_source
        and g_res_str in manuscript_source
        and q_rms_str in manuscript_source
        and "3.30" not in manuscript_source
    )
    add_check(
        rows,
        "dr4_epoch_acceleration_census_present",
        n_qso_total in manuscript_source
        and qso_ok
        and "Pipeline output pending" not in manuscript_source,
        f"expected QSOs={n_qso_total}, VSH N={n_qso_vsh}, |g|={g_mag_str}, |g-g_GC|={g_res_str}, l=2 RMS={q_rms_str} uas/yr, zero stale 3.30",
    )

    # 9f. Multi-model & conservation DR4 validation present (Step 035)
    n_s35 = f"{int(s035['sample']['n_total']):,}"
    c2_newt_9 = f"{s035['joint_nonoverlapping_9bin']['newton_thermal']['chi2_total_9bin']:.2f}"
    c2_tep_9 = f"{s035['joint_nonoverlapping_9bin']['tep_3d_galactic_p50']['chi2_total_9bin']:.2f}"
    iso_rt = f"{s035['radial_tangential_conservation']['isotropy_ratio_rad_over_tan']['observed']:.3f}"
    nss_rat = f"{s035['purity_battery']['full_dr4_nss_veto']['rms_ratio']:.3f}"
    d450_rat = f"{s035['distance_shells']['d_lt_450pc_matched']['rms_ratio']:.3f}"
    add_check(
        rows,
        "multimodel_dr4_validation_present",
        n_s35 in manuscript_source
        and c2_newt_9 in manuscript_source
        and c2_tep_9 in manuscript_source
        and iso_rt in manuscript_source
        and nss_rat in manuscript_source
        and d450_rat in manuscript_source
        and "1.169" not in manuscript_source,
        f"expected N={n_s35}, disjoint 9-bin chi2={c2_newt_9}/{c2_tep_9}, R_rad/R_tan={iso_rt}, NSS={nss_rat}, d<450={d450_rat}, no alpha_sat conflation",
    )

    # 9g. Deep AP-XP FLAME expansion, 5-channel 66-month multiplicity census, invariance controls, |Z| jump & 3,973-binary 9-bin fit (Step 036)
    n_s36 = f"{int(s036['sample']['n_total_confirmed_flame']):,}"
    r_5ch = f"{s036['purity_battery']['veto_all_5ch_66m_incl_resolved_4arcsec']['ratio']:.3f}"
    r_12f = f"{s036['purity_battery']['twelve_fold_maximum_purity_5ch']['ratio']:.3f}"
    r_bc36 = f"{s036['purity_battery']['zero_outlier_bound_core_5ch_vetoed']['ratio']:.3f}"
    f_in5 = f"{100.0 * s036['multiplicity_66m_5ch_census']['union_all_5_channels']['inner_frac']:.2f}"
    f_out5 = f"{100.0 * s036['multiplicity_66m_5ch_census']['union_all_5_channels']['outer_frac']:.2f}"
    r_north = f"{s036['invariance_controls_5ch']['north_galactic_hemisphere_b_gt_0']['ratio']:.3f}"
    r_south = f"{s036['invariance_controls_5ch']['south_galactic_hemisphere_b_lt_0']['ratio']:.3f}"
    r_ms = f"{s036['invariance_controls_5ch']['pure_main_sequence_evolstage_lt_360']['ratio']:.3f}"
    z_rvs_diff = f"{s036['vertical_z_discriminator']['eqdist_200_450pc_5ch_rvs_spec_only']['outer_ge10kAU']['diff']:+.3f}"
    c2_newt36 = f"{s036['deep_joint_9bin_5ch']['newton_thermal']['chi2_total_9bin']:.2f}"
    c2_tep36 = f"{s036['deep_joint_9bin_5ch']['tep_3d_galactic_p50']['chi2_total_9bin']:.2f}"
    c2_rar36 = f"{s036['deep_joint_9bin_5ch']['mond_efe_rar']['chi2_total_9bin']:.2f}"
    add_check(
        rows,
        "deep_apxp_multiplicity_and_z_present",
        n_s36 in manuscript_source
        and r_5ch in manuscript_source
        and r_12f in manuscript_source
        and r_bc36 in manuscript_source
        and f_in5 in manuscript_source
        and f_out5 in manuscript_source
        and r_north in manuscript_source
        and r_south in manuscript_source
        and r_ms in manuscript_source
        and z_rvs_diff in manuscript_source
        and c2_newt36 in manuscript_source
        and c2_tep36 in manuscript_source
        and c2_rar36 in manuscript_source
        and "4,374" not in manuscript_source
        and "4,013" not in manuscript_source
        and "6.65 \\times 10^{-14}" not in manuscript_source,
        f"expected N={n_s36}, 5ch_veto={r_5ch}, 12-fold={r_12f}, bound_core={r_bc36}, mult={f_in5}%/{f_out5}%, N/S={r_north}/{r_south}, MS={r_ms}, |Z|_RVS={z_rvs_diff}, 9-bin chi2={c2_newt36}/{c2_rar36}/{c2_tep36}",
    )

    # 9h. Cross-scale Solar System screening curve constraint & 5.37M qso_candidates check present
    n_qso_cand = f"{int(s034['qso_candidates_total_count']):,}"
    n_qso_cand_acc = f"{int(s034['qso_candidates_nss_acceleration']['n_qso_candidates_with_nss_accel']):,}"
    add_check(
        rows,
        "cross_scale_solar_curve_and_qso_candidates_present",
        n_qso_cand in manuscript_source
        and n_qso_cand_acc in manuscript_source
        and "4.34" in manuscript_source
        and "835" in manuscript_source,
        f"expected qso_candidates={n_qso_cand} ({n_qso_cand_acc} accel) and Solar System naive n=2 floor 4.34e-10 / PDE 835 AU documented",
    )

    # 9i. Step 037 predictive closure, star independence, 30-model hidden-triple grid, & 6-element SSO orbital absorption
    u_cal_s37 = f"{s037['out_of_sample_ambient_shear_cross_prediction']['train_midplane_z_lt100_d_lt200']['calibrated_u_mid']:.3f}"
    chi2_oos_s37 = f"{s037['out_of_sample_ambient_shear_cross_prediction']['disjoint_3partition_oos_k0_chi2']['chi2_tep_k0']:.2f}"
    max_core_s37 = f"{s037['hidden_triple_completeness_marginalization']['max_core_v_lt1p5_ratio_across_entire_grid']:.3f}"
    chi2_tr_s37 = f"{s037['hidden_triple_completeness_marginalization']['best_marginalized_triple_5obs']['chi2_5tot_incl_Z']:.2f}"
    sso_abs_lim = f"{s037['solar_system_orbital_absorption_injection_recovery']['formal_95pct_upper_limit_after_6elem_absorption_m_s2'] * 1e12:.2f}"
    sso_excl_x = f"{int(round(s037['solar_system_orbital_absorption_injection_recovery']['naive_n2_floor_exclusion_factor_95pct']))}"
    add_check(
        rows,
        "step_037_predictive_closure_and_sso_absorption_present",
        u_cal_s37 in manuscript_source
        and chi2_oos_s37 in manuscript_source
        and max_core_s37 in manuscript_source
        and chi2_tr_s37 in manuscript_source
        and sso_abs_lim in manuscript_source
        and sso_excl_x in manuscript_source
        and "2.80 \\times 10^{-12}" not in manuscript_source,
        f"expected u_cal={u_cal_s37}, OOS chi2_3={chi2_oos_s37}, max_core={max_core_s37}, triple_chi2={chi2_tr_s37}, SSO 95%<{sso_abs_lim}e-12 ({sso_excl_x}x)",
    )

    # 9j. Step 038 uniform G<14.5 expansion, 6-channel 100-250 kAU degrouping, 2D (g_N x |Z|) fit, & Boufourou forensics
    n_c6_s38 = f"{int(s038['sample']['n_6ch_degrouped_100kAU']):,}"
    n_tot_s38 = f"{int(s038['sample']['n_total_15bin_disjoint_systems']):,}"
    r_c6_s38 = f"{s038['degroup_boost_battery']['veto_6ch_degrouped_100kAU']['ratio']:.3f}"
    r_c250_s38 = f"{s038['degroup_boost_battery']['veto_6ch_degrouped_250kAU_jacobi']['ratio']:.3f}"
    r_hub_s38 = f"{s038['tail_immune_core_estimators_6ch']['huber_m_estimator']['ratio']:.3f}"
    z_180_s38 = f"{s038['vertical_z_discriminator_6ch']['eqdist_180_450_outer10k_6ch_rvs_spec']['diff']:+.3f}"
    c2_qtep9_s38 = f"{s038['joint_15bin_and_9bin_models']['tep_3d_quadrature_oos']['chi2_9bin_total']:.2f}"
    c2_rar9_s38 = f"{s038['joint_15bin_and_9bin_models']['mond_efe_rar']['chi2_9bin_total']:.2f}"
    daic_rar9_s38 = f"{s038['joint_15bin_and_9bin_models']['mond_efe_rar']['delta_aic_9bin']:+.1f}"
    c2_qtep15_s38 = f"{s038['joint_15bin_and_9bin_models']['tep_3d_quadrature_oos']['chi2_15bin_2d_total']:.2f}"
    bouf_chi2_s38 = f"{s038['boufourou_2026_evasion_forensics']['min_chi2_5stat_across_20_cells']['chi2_5stat_cov']:.2f}"
    add_check(
        rows,
        "step_038_decisive_degrouping_2d_and_forensics_present",
        (n_c6_s38 in manuscript_source or n_c6_s38.replace(",", "{,}") in manuscript_source)
        and (n_tot_s38 in manuscript_source or n_tot_s38.replace(",", "{,}") in manuscript_source)
        and r_c6_s38 in manuscript_source
        and r_c250_s38 in manuscript_source
        and r_hub_s38 in manuscript_source
        and z_180_s38 in manuscript_source
        and c2_qtep9_s38 in manuscript_source
        and c2_rar9_s38 in manuscript_source
        and daic_rar9_s38 in manuscript_source
        and c2_qtep15_s38 in manuscript_source
        and bouf_chi2_s38 in manuscript_source,
        f"expected N_6ch={n_c6_s38} (N_tot={n_tot_s38}), RMS={r_c6_s38}/{r_c250_s38}, Huber={r_hub_s38}, |Z|={z_180_s38}, 9b={c2_qtep9_s38} vs RAR {c2_rar9_s38} ({daic_rar9_s38}), 15b={c2_qtep15_s38}, Boufourou>={bouf_chi2_s38}",
    )

    # 10. Rebuilt markdown matches core DR4 claims
    add_check(
        rows,
        "generated_markdown_matches_dr4_claims",
        bool(generated)
        and rms_ratio in generated
        and newt_cov in generated
        and emb_cov in generated
        and n_pure_str in generated,
        f"generated markdown contains RMS={rms_ratio}, chi2_cov={newt_cov}/{emb_cov}, pure={n_pure_str}",
    )

    # 11. Release metadata checks
    add_check(rows, "version_txt_current", "v0.1" in version_txt or "Delphi" in version_txt, "version.txt matches v0.1 Delphi")
    add_check(rows, "site_citation_bib_volume", "35" in site_bib or "Delphi" in site_bib, "site CITATION.bib reflects Paper 35")
    add_check(rows, "root_citation_cff_version", "v0.1" in root_cff or "Delphi" in root_cff, "root CITATION.cff matches v0.1 Delphi")
    add_check(rows, "site_citation_cff_version", "v0.1" in site_cff or "Delphi" in site_cff, "site CITATION.cff matches v0.1 Delphi")
    add_check(rows, "version_json_current", "0.1" in version_json or "Delphi" in version_json, "VERSION.json matches 0.1 Delphi")
    add_check(rows, "manifest_json_current", "0.1" in manifest_json or "Delphi" in manifest_json, "site/manifest.json matches v0.1 Delphi")

    summary = pd.DataFrame(rows)
    out_csv = OUTPUTS / f"step_023_claim_consistency_audit{run_tag}.csv"
    out_json = OUTPUTS / f"step_023_claim_consistency_audit{run_tag}.json"
    summary.to_csv(out_csv, index=False)
    out_json.write_text(
        json.dumps(
            {
                "n_checks": int(len(summary)),
                "n_failed_errors": int((~summary["passed"] & (summary["severity"] == "error")).sum()),
                "n_failed_warnings": int((~summary["passed"] & (summary["severity"] == "warning")).sum()),
                "checks": rows,
            },
            indent=2,
        ),
        encoding="utf-8",
    )

    failures = summary[(~summary["passed"]) & (summary["severity"] == "error")]
    warnings = summary[(~summary["passed"]) & (summary["severity"] == "warning")]
    for _, row in summary.iterrows():
        level = "SUCCESS" if row["passed"] else ("WARNING" if row["severity"] == "warning" else "ERROR")
        print_status(f"{row['check']}: {row['detail']}", level)

    print_status(f"Saved audit outputs to {out_csv}", "SUCCESS")
    if len(warnings) > 0:
        print_status(f"{len(warnings)} warning-level claim checks need interpretation.", "WARNING")
    if len(failures) > 0:
        print_status(f"{len(failures)} error-level claim checks failed.", "ERROR")
        sys.exit(1)

    print_status("Claim consistency audit passed.", "SUCCESS")


if __name__ == "__main__":
    log_dir = PROJECT_ROOT / "logs"
    log_dir.mkdir(parents=True, exist_ok=True)
    logger = TEPLogger("step_023", str(log_dir / "step_023_claim_consistency_audit.log"))
    set_step_logger(logger)
    run_claim_consistency_audit()
