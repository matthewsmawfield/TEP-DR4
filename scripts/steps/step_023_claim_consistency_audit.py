#!/usr/bin/env python3
"""
Step 023: Claim Consistency Audit for TEP-DR4

Verifies that the manuscript HTML source components (site/components/*.html),
generated markdown (G35-TEP-DR4-v0.4-Delphi.md), release metadata, and vendored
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
        "step_041_closure_and_orbital_audit.json",
        "step_042_adversary_closure.json",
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
    s041 = json.loads(read_text(OUTPUTS / "step_041_closure_and_orbital_audit.json"))
    s042 = json.loads(read_text(OUTPUTS / "step_042_adversary_closure.json"))

    manuscript_source = "\n".join(
        read_text(path) for path in sorted(COMPONENTS.glob("*.html"))
    )
    generated = read_text(PROJECT_ROOT / "G35-TEP-DR4-v0.4-Delphi.md")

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

    # Compare computed values with both manuscript formats, preserving sample identity.
    from bs4 import BeautifulSoup
    from scripts.utils.dr4_validation import verify_scores, BASE_MODELS
    from scripts.utils.release_claims import export_errors
    soup = BeautifulSoup(manuscript_source, "html.parser")
    def both(name, tokens):
        missing = [(source, value) for source, doc in (("HTML", manuscript_source), ("Markdown", generated))
                   for value in tokens if value not in doc]
        add_check(rows, name, not missing, f"missing={missing}")
    tests = s018["gof_environmental_tests"]
    both("orbital_gof", [f"{s018['n_orbital_analyzed']:,}"]+[
        f"{tests['matched_200_350pc_G11_13_'+suffix]['mwu_p_two_sided']:.3f}"
        for suffix in ("gt_500d","NobsIQR_gt_500d")])
    q = s034["clean_bright_qso_census"]
    vsh = q["vector_spherical_harmonics"]
    both("full_quasar_sample", [f"{q['n_qsos']:,}", f"{vsh['quadrupole_l2_chi2_10dof']:.2f}",
                               f"{vsh['quadrupole_sky_rms_uas_yr']:.3f}"]+
         [f"{vsh[f'quadrupole_jk_level_{i}']['nominal_p']:.3f}" for i in (1,2)])
    solar = s037["solar_system_orbital_absorption_injection_recovery"]
    both("solar_forecast", [f"{s016['n_objects_analyzed']:,}", "forecast",
                            f"{solar['combined_forecast_m_s2']*1e12:.2f}",f"{solar['tno_forecast_m_s2']*1e10:.2f}"])
    oos = s037["out_of_sample_ambient_shear_cross_prediction"]
    trans = oos["independent_strat50k_transfer"]
    both("training_star_excluded_transfer", [f"{trans[key]:.3f}" for key in
         ("catalog_forward_sim_tep_rms_ratio_k0","observed_star_disjoint_strat50k_rms_ratio",
          "observed_star_disjoint_strat50k_rms_se")])
    primary = s038["degroup_boost_battery"]["veto_6ch_degrouped_100kAU"]
    both("uniform_sample", [f"{primary['n_total']:,}", f"{primary['ratio']:.3f}",
         f"{s038['field_pixels']:,}", f"{s038['field_stars']:,}", f"{s038['environment']['common_contrast']['estimate']:.3f}"])
    diff = verify_scores(s038)
    add_check(rows,"joint_score_reconstruction",max(diff.values())<1e-7,str(diff))
    names = {'newton_thermal':'Newton, thermal','newton_superthermal':'Newton, superthermal','newton_triples_20pct':'Newton + 20% triples','mond_efe_rar':'EFE, McGaugh RAR','mond_efe_standard':'EFE, Standard','mond_efe_simple':'EFE, Simple','tep_constant_u0_0p35':'TEP, constant 0.35','tep_solar_u0_0p1629':'TEP, Solar benchmark','tep_3d_galactic_p50':'TEP, density exponent 1/2','tep_3d_galactic_p67':'TEP, density exponent 2/3','tep_3d_quadrature_oos':'TEP, quadrature'}
    for tag, models, columns in (
        ("4-6",s035["joint_nonoverlapping_9bin"],("chi2_gn_6bin","chi2_disjoint_env_3bin","chi2_total_9bin")),
        ("4-8",s036["deep_joint_9bin_5ch"],("chi2_gn_6bin","chi2_env_3bin_disjoint","chi2_total_9bin")),
        ("4-10",s038["joint_15bin_and_9bin_models"],("chi2_ch1_1d_6bin","chi2_ch1_2d_12bin","chi2_ch2_env_3bin","chi2_9bin_total","chi2_15bin_2d_total"))):
        actual = [[cell.get_text(strip=True) for cell in row.select("td")] for row in soup.select("#table-"+tag+" tbody tr")]
        expected = []
        for model, values in models.items():
            if tag=="4-10" and model not in BASE_MODELS:
                continue
            cells = [names[model]]
            if tag=="4-10":
                cells.append(str(int(values.get("k_joint", 0))))
                cells.append(f"{values['pred_outer_inner_ratio']:.3f}")
            cells += [f"{values[key]:.2f}" for key in columns]
            if tag!="4-10":
                cells += [str(values["dof"]),f"{values['p_value']:.3g}"]
            expected.append(cells)
            if tag=="4-10" and model=="mond_efe_simple":
                sy = s042["finite_compton_range_audit"]["solar_yukawa_transverse"]
                expected.append([
                    "TEP, Solar + finite Compton (Paper 0)", "0", f"{sy['rms_ratio']:.3f}",
                    f"{sy['chi2_6bin_gn']:.2f}", f"{sy['chi2_12bin_surface']:.2f}", f"{sy['chi2_3bin_env']:.2f}",
                    f"{sy['chi2_9bin_total']:.2f}", f"{sy['chi2_15bin_total']:.2f}",
                ])
                s67v = s042["paper0_step67_zero_param_audit"]["models"]["step67_projE_vec3d_rstar67_k0"]
                expected.append([
                    "TEP, Step 67 halo propagator (Paper 0)", "0", f"{s67v['rms_ratio']:.3f}",
                    f"{s67v['chi2_6bin_gn']:.2f}", f"{s67v['chi2_12bin_surface']:.2f}", f"{s67v['chi2_3bin_env']:.2f}",
                    f"{s67v['chi2_9bin_total']:.2f}", f"{s67v['chi2_15bin_total']:.2f}",
                ])
        if tag=="4-10":
            q5 = models["quadrature_mix5"]
            expected.append([
                "TEP, quadrature + 5% triples", str(int(q5.get("k_joint", 2))), f"{q5['pred_outer_inner_ratio']:.3f}",
                *[f"{q5[k]:.2f}" for k in columns],
            ])
            for lbl_v, src_d, key_v in (
                ("TEP, 3D vector", s042["full_15bin_vector_models"], "tep_3d_vector_0pct"),
                ("TEP, 3D vector + 5% triples", s042["full_15bin_vector_models"], "tep_3d_vector_5pct"),
                ("TEP, finite-range 3D vector", s042["finite_compton_range_audit"], "vec3d_yukawa_isotropic"),
                ("TEP, finite-range 3D vector + 5% triples", s042["finite_compton_range_audit"], "vec3d_yukawa_isotropic_mix5"),
            ):
                vv = src_d[key_v]
                expected.append([
                    lbl_v, str(int(vv["k_free_params"])), f"{vv['rms_ratio']:.3f}",
                    f"{vv['chi2_6bin_gn']:.2f}", f"{vv['chi2_12bin_surface']:.2f}", f"{vv['chi2_3bin_env']:.2f}",
                    f"{vv['chi2_9bin_total']:.2f}", f"{vv['chi2_15bin_total']:.2f}",
                ])
        md_rows = ["| " + " | ".join(row) + " |" for row in expected]
        md_ok = all(line in generated.splitlines() for line in md_rows)
        add_check(rows,"model_table_"+tag,actual==expected and len(actual)>0 and md_ok,
                  f"{len(actual)} rows, expected {len(expected)}, markdown={md_ok}")
    both("generated_headlines", [n_pairs_str,n_pure_str,rms_ratio,newt_cov,emb_cov,obs_1to8,
          f"{s038['joint_15bin_and_9bin_models']['tep_3d_quadrature_oos']['chi2_15bin_2d_total']:.2f}"])

    predictions = s036["vertical_z_discriminator"]["eqdist_200_450pc_5ch_rvs_spec_only"]["predictions"]
    both("common_window_predictions", [f"{label} ${predictions[key]['diff']:+.3f}$" for label,key in
         [("TEP (2/3)","tep_3d_galactic_p67"),("TEP (1/2)","tep_3d_galactic_p50"),("RAR","mond_efe_rar")]])
    both("historical_pair_response_once", [r"\sqrt{1+2S_{\rm env}y}",r"(k/\sqrt{2})Qy^2+Q^2y^3=1"])
    controls = "step_040_framework_controls.json"
    add_check(rows,"framework_controls_current",
              json.loads(read_text(OUTPUTS/controls))==json.loads(read_text(PROJECT_ROOT/"validation"/controls)),
              "Step 040 live and frozen controls must agree")
    closure41 = "step_041_closure_and_orbital_audit.json"
    add_check(rows, "closure_audit_current",
              s041 == json.loads(read_text(PROJECT_ROOT / "validation" / closure41)),
              "Step 041 live and frozen closure audit must agree")
    vec3d = s041["nonlinear_environmental_averaging"]["vector_superposition_3d"]
    vec3d_m5 = s041["nonlinear_environmental_averaging"]["vector_superposition_3d_mix5"]
    ens05 = s041["nonlinear_environmental_averaging"]["ensemble_lognormal_sig0p5"]
    both("step041_table_and_bridge", [
        f"{vec3d['rms_ratio']:.3f}", f"{vec3d['chi2_6bin_gn']:.2f}",
        f"{vec3d_m5['rms_ratio']:.3f}", f"{vec3d_m5['chi2_6bin_gn']:.2f}", f"{vec3d_m5['distance5']:.2f}",
        f"{ens05['rms_ratio']:.3f}", f"{ens05['distance5']:.2f}",
        f"{s041['dr3_dr4_paired_bridge']['paired_overlap_n']:,}".replace(",", "{,}"),
    ])
    adv42 = "step_042_adversary_closure.json"
    add_check(rows, "adversary_closure_current",
              s042 == json.loads(read_text(PROJECT_ROOT / "validation" / adv42)),
              "Step 042 live and frozen adversary closure must agree")
    v3d_15 = s042["full_15bin_vector_models"]["tep_3d_vector_0pct"]
    mf = s042["mass_free_matched_kepler"]
    both("step042_adversary_claims", [
        f"{v3d_15['chi2_15bin_total']:.2f}", f"{v3d_15['chi2_9bin_total']:.2f}", f"{v3d_15['chi2_6bin_gn']:.2f}",
        f"{mf['rms_ratio']:.3f}", f"{s042['rvs_66mo_variability_census']['veto_rv_gof_lt1p5']['ratio']:.3f}",
        f"{s042['chemical_and_tidal_controls']['chem_locked_dmh_lt_0p05']['rms']['ratio']:.3f}",
        f"{s042['chemical_and_tidal_controls']['sub_tidal_3_10kAU_vs_lt1kAU']['rms']['ratio']:.3f}",
        "dr4_benchmark_6228.csv",
    ])
    errors = export_errors(PROJECT_ROOT,s038,s037,soup,generated)
    add_check(rows,"release_exports",not errors,f"mismatches={errors}")
    # 11. Release metadata checks
    add_check(rows, "version_txt_current", "v0.4" in version_txt, "version.txt matches v0.4 Delphi")
    add_check(rows, "site_citation_bib_volume", "35" in site_bib or "Delphi" in site_bib, "site CITATION.bib reflects Paper 35")
    add_check(rows, "root_citation_cff_version", "v0.4" in root_cff, "root CITATION.cff matches v0.4 Delphi")
    add_check(rows, "site_citation_cff_version", "v0.4" in site_cff, "site CITATION.cff matches v0.4 Delphi")
    add_check(rows, "version_json_current", "\"0.4\"" in version_json, "VERSION.json matches v0.4 Delphi")
    add_check(rows, "manifest_json_current", "0.4" in manifest_json, "site/manifest.json matches v0.4 Delphi")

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
