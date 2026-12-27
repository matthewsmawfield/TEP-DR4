"""Numerical claims shared by the manuscript and the offline release audit."""
import json
import re
from pathlib import Path
from bs4 import BeautifulSoup


def abstract(d, c):
    system = d["degroup_boost_battery"]["veto_6ch_degrouped_100kAU"]
    lo, hi = system["ci95"]
    models = d["joint_15bin_and_9bin_models"]
    def score(key):
        return models[key]["chi2_15bin_2d_total"]
    held = c["out_of_sample_ambient_shear_cross_prediction"]["disjoint_3partition_oos_k0_chi2"]
    solar = c["solar_system_orbital_absorption_injection_recovery"]
    huber = d["tail_immune_core_estimators_6ch"]["huber_m_estimator"]["ratio"]
    core125 = d["endpoint_tests"]["1.25"]["ratio"]
    n_env = d["environment"]["diagnostics"]["speed_cuts"]["5.0"]["n"]
    n_joint = system["n_total"] + sum(n_env)
    d42 = json.loads((Path(__file__).resolve().parents[2] / "validation" / "step_042_adversary_closure.json").read_text())
    v3d = d42["full_15bin_vector_models"]["tep_3d_vector_0pct"]
    mf = d42["mass_free_matched_kepler"]["rms_ratio"]
    mfs = d42["mass_free_selection_kepler"]["rms_ratio"]
    chem05 = d42["chemical_and_tidal_controls"]["chem_locked_dmh_lt_0p05"]["rms"]["ratio"]
    rvgof = d42["rvs_66mo_variability_census"]["veto_rv_gof_lt1p5"]["ratio"]
    fc_sol_t = d42["finite_compton_range_audit"]["solar_yukawa_transverse"]["rms_ratio"]
    fc_sol_i = d42["finite_compton_range_audit"]["solar_yukawa_isotropic"]["rms_ratio"]
    fc_v3d_i = d42["finite_compton_range_audit"]["vec3d_yukawa_isotropic"]["chi2_15bin_total"]
    fc_v3d_t = d42["finite_compton_range_audit"]["vec3d_yukawa_transverse"]["chi2_15bin_total"]
    fc_v3d_m5_6 = d42["finite_compton_range_audit"]["vec3d_yukawa_isotropic_mix5"]["chi2_6bin_gn"]
    u13 = d42["unified_13bin_joint_likelihood"]
    daic13 = u13["min_delta_aic_tep_over_all_nontep"]
    mix_b = d42["outer_tail_mixture_audit"]["models"]["vec3d_yukawa_isotropic_mix5"]["posterior_bound_rms_ratio"]
    d41 = json.loads((Path(__file__).resolve().parents[2] / "validation" / "step_041_closure_and_orbital_audit.json").read_text())
    se_cal = d41["hemisphere_u_rho_uncertainty"]["pooled_sum"]["approx_se"]
    s67 = d42["paper0_step67_zero_param_audit"]
    c1_67 = 16.03 / (2.0 ** 0.5)
    ug_67 = 0.16291037
    q0_67 = s67["rstar_67_frozen_au"] / s67["u_eff_profile_by_z_pc"]["0"]["lambda_C_cassini_au"]
    def _u67(rr=1.0, hr=1.0, ug=ug_67):
        qv = q0_67 * (rr ** (1.0 / 3.0)) * (hr ** (-0.5))
        px = c1_67 * ug + ug ** 2 + qv ** 2
        ue = 0.5 * (-c1_67 + (c1_67 ** 2 + 4.0 * px) ** 0.5)
        return max(ue ** 2 - ug ** 2, 0.0) ** 0.5
    e67 = 1e-6
    sig_th67 = (
        (((_u67(rr=1 + e67) - _u67(rr=1 - e67)) / (2 * e67)) * (0.011 / 0.095)) ** 2
        + (((_u67(hr=1 + e67) - _u67(hr=1 - e67)) / (2 * e67)) * (2.0 / 70.0)) ** 2
        + (((_u67(ug=ug_67 + e67) - _u67(ug=ug_67 - e67)) / (2 * e67)) * 0.0080) ** 2
    ) ** 0.5
    s67_v = s67["models"]["step67_projE_vec3d_rstar67_k0"]
    s67_q = s67["models"]["step67_projE_quad_rstar67_k0"]
    s67_comp_p = s67["models"]["step67_projE_quad_per_binary_comp_k0"]["u13_pair_bootstrap"]["p_13"]
    d43 = json.loads((Path(__file__).resolve().parents[2] / "validation" / "step_043_v04_closure.json").read_text())
    rstar_43 = d43["scale_selection_audit"]["bare_kinetic_radius_rstar_au"]
    p2681 = d43["scale_selection_audit"]["post_screening_2681au_diagnostic"]["p_13"]
    pow_0 = 100.0 * d43["multi_theory_sbc_confusion_matrix"]["tep_vec3d_yukawa_0pct"]["frac_tep_refit_wins_daic_ge_14"] + 1e-9
    pow_5 = 100.0 * d43["multi_theory_sbc_confusion_matrix"]["tep_vec3d_yukawa_5pct"]["frac_tep_refit_wins_daic_ge_14"] + 1e-9
    jpow_0 = 100.0 * d43["multi_theory_sbc_confusion_matrix"]["tep_vec3d_yukawa_0pct"]["frac_joint_pass_tep_reject_nontep"] + 1e-9
    jpow_5 = 100.0 * d43["multi_theory_sbc_confusion_matrix"]["tep_vec3d_yukawa_5pct"]["frac_joint_pass_tep_reject_nontep"] + 1e-9
    rpow_0 = 100.0 * d43["survey_realistic_sbc_confusion_matrix"]["tep_vec3d_yukawa_0pct"]["frac_tep_refit_wins_daic_ge_14"] + 1e-9
    rpow_5 = 100.0 * d43["survey_realistic_sbc_confusion_matrix"]["tep_vec3d_yukawa_5pct"]["frac_tep_refit_wins_daic_ge_14"] + 1e-9
    rjpow_0 = 100.0 * d43["survey_realistic_sbc_confusion_matrix"]["tep_vec3d_yukawa_0pct"]["frac_joint_pass_tep_reject_nontep"] + 1e-9
    rjpow_5 = 100.0 * d43["survey_realistic_sbc_confusion_matrix"]["tep_vec3d_yukawa_5pct"]["frac_joint_pass_tep_reject_nontep"] + 1e-9
    pi0_hi10 = 100.0 * d42["outer_tail_mixture_audit"]["models"]["vec3d_yukawa_isotropic_mix10"]["pi0_ci95_upper_onesided"]
    mreal = d43["observed_dr4_on_matched_realistic_templates"]
    daic_m_cal = mreal["tep_models"]["vec3d_yukawa_isotropic"]["delta_aic_vs_best_nontep"]
    daic_m_s67 = mreal["tep_models"]["step67_projE_vec3d_rstar67_k0"]["delta_aic_vs_best_nontep"]
    p_m_s67 = mreal["tep_models"]["step67_projE_vec3d_rstar67_k0"]["p_13"]
    p_m_nt = mreal["max_nontep_p"]
    return [
        f"Among {system['n_total']:,} Gaia DR4 wide binaries passing uniform magnitude, radial-velocity, five-channel multiplicity, and 100 kAU neighbor cuts across {d['field_stars']:,} field sources, the outer-to-inner noise-corrected RMS speed ratio is {system['ratio']:.3f} (95% bootstrap interval {lo:.3f}–{hi:.3f}; Welch t = 5.81). The enhancement persists across tail-insensitive estimators (median {d['distribution_observed'][0]:.3f}; Huber {huber:.3f}; speeds below 1.5 at {d['endpoint_tests']['1.5']['ratio']:.3f}), 66-month radial-velocity stability ({rvgof:.3f}), chemically consistent pairs ({chem05:.3f}), and mass-free matched Kepler invariants ({mf:.3f} uniform-parent; {mfs:.3f} mass-free selection), whereas sub-0.15 arcsec blind-spot triples leave the core flat (0.998–1.017) and outer-tail mixtures yield a best-fitting unflagged interloper floor of zero under Temporal Equivalence Principle (TEP) gravity (0.000, 95% bound ≤ {pi0_hi10:.1f}% across 0%–10% companions; bound RMS {mix_b:.3f}; Δln L = +5.5 to +16.4 over Newtonian mixtures). Sub-250 mas DR4 epoch-image catalogs (Marquart 2026; 0/9 outer control companions, boost 1.186 / 1.129 excluding all 125 control matches and 1.193 / 1.139 across 3,654 DataLink-verified G < 13 endpoint stars), 12,456-star IPD harmonic and simultaneous four-flag zero-multiplicity audits (outer median IPD 0.107 < inner 0.167; core boost 1.132 vs. 1.131 baseline; direct outer-only image-asymmetry excision leaves the bright core at 1.097–1.131), and strictly zero-overlap DR4 wide binaries excluding all G35 and DR3 benchmark stars (N = 5,876–8,216; exactly star-disjoint; core 1.072–1.101, +3.10σ to +4.38σ; full 1.094–1.223, +3.03σ to +6.82σ, with every 5° spatial-block bootstrap interval above unity) independently confirm the enhancement.",
        f"Across {n_joint:,} star-disjoint systems, calibrated 3D vector TEP achieves a 15-bin distance of {v3d['chi2_15bin_total']:.2f} (finite-range {fc_v3d_i:.2f}; 6-bin onset {fc_v3d_m5_6:.2f} with 5% companions), versus {score('newton_thermal'):.2f} for thermal Newton, {score('mond_efe_rar'):.2f}–{score('mond_efe_standard'):.2f} for MOND+EFE, and {score('newton_triples_20pct'):.2f} for Newton + 20% triples, and predicts three withheld height strata with zero free parameters at χ² (3 dof) = {held['chi2_tep_k0']:.3f} versus {held['chi2_newton_k0']:.2f} for Newton. Under a unified 13-observable covariance, calibrated TEP passes (p = 0.169–0.213, AIC = 18.12–19.16), whereas unscreened Solar-circle TEP (p ≤ 0.0022) and all 28 Newtonian and MOND+EFE prescriptions fail (p ≤ 0.0023, ΔAIC ≥ +{daic13:.1f}).",
        f"Paper 0's zero-DR4-parameter bare-scale ({rstar_43:,.1f} AU) halo-propagator ansatz predicts midplane screening {s67['u_rho_67_predicted_zero_param']:.3f} ± {sig_th67:.3f} (vs. {s67['u_rho_dr4_calibrated']:.3f} ± {se_cal:.3f} calibrated) and passes on 13 dof (p = {s67_q['u13_pair_bootstrap']['p_13']:.3f}–{s67_v['u13_pair_bootstrap']['p_13']:.3f}, AIC = {s67_v['u13_pair_bootstrap']['aic_13']:.2f}–{s67_q['u13_pair_bootstrap']['aic_13']:.2f}; reference-mass-free component halos p = {s67_comp_p:.3f}; post-screening 2,681 AU check p = {p2681:.4f}). Applying matched survey-realistic forward templates directly to the observed DR4 vector strengthens the preference to ΔAIC = +{daic_m_cal:.2f} for calibrated TEP and +{daic_m_s67:.2f} for the zero-parameter halo propagator (p = {p_m_s67:.3f} vs. p ≤ {p_m_nt:.4f} across all 28 rivals). Across 6,400 baseline and survey-realistic synthetic catalogues with identical 33-point refitting, ΔAIC ≥ +{daic13:.1f} occurs in 8/4,800 (0.17%) competing draws versus {pow_5:.1f}%–{pow_0:.1f}% baseline ({rpow_5:.1f}%–{rpow_0:.1f}% realistic) under TEP, and the complete pass-and-reject outcome occurs in 0/4,800 competing draws (one-sided 95% bound 0.062%) versus {jpow_0:.1f}%–{jpow_5:.1f}% baseline ({rjpow_0:.1f}%–{rjpow_5:.1f}% realistic; {0.25*(jpow_0+jpow_5+rjpow_0+rjpow_5):.1f}% pooled) under TEP. Complementary DR4 channels—147,075 quasars (dipole 5.99 ± 0.15 μas yr⁻¹ formal, ± 0.45 μas yr⁻¹ jackknife), Solar System residuals ({solar['combined_forecast_m_s2']*1e12:.2f} × 10⁻¹² m s⁻² Fisher sensitivity), and 4,060 exoplanet orbits—match screened gravity."
    ]


def tables(d):
    models = d["joint_15bin_and_9bin_models"]
    anchors = [("Solar","solar_fixed","solar_components"),("Density 0.20","density020","density020_components"),
               ("Quadrature","tep_3d_quadrature_oos","quadrature_components")]
    rows = []
    for label, total, components in anchors:
        for mode, key in [("Total",total),("Components",components)]:
            v = models[key]
            rows.append([label,mode,f"{v['pred_outer_inner_ratio']:.3f}",f"{v['chi2_15bin_2d_total']:.2f}",f"{v['distance5']:.2f}"])
    yield "4.11","Sensitivity to the boundary field and mass convention.",["Field","Mass","Ratio","Profile (15)","Distribution (5)"],rows
    rows = []
    for label, prefix, base in [("Newton","newton","newton_thermal"),("TEP","quadrature","tep_3d_quadrature_oos"),
                               ("RAR","rar","mond_efe_rar"),("Simple","simple","mond_efe_simple"),
                               ("Standard","standard","mond_efe_standard")]:
        for metric, key in [("Profile","chi2_15bin_2d_total"),("Speed","distance5")]:
            names = [base]+[("newton_triples_20pct" if prefix=="newton" and p==20 else f"{prefix}_mix{p}") for p in (5,10,20,30,35,40)]
            rows.append([label,metric]+[f"{models[name][key]:.2f}" for name in names])
    yield "4.12","Squared distances by injected companion fraction. TEP uses quadrature.",["Law","Test","0%","5%","10%","20%","30%","35%","40%"],rows
    cuts = d["environment"]["diagnostics"]["speed_cuts"]
    rows = [[key,f"{v['estimate']:.3f}",f"{v['se']:.3f}",f"[{v['ci95'][0]:.3f}, {v['ci95'][1]:.3f}]"] for key,v in cuts.items()]
    yield "4.13","Common environmental contrast after applying the same speed cap to all bins.",["Cap","Contrast","SE","95% interval"],rows


def framework_tables(control):
    labels = {"newton":"Newton", "solar":"Solar", "planar":"Planar",
              "planar_plus_solar":"Solar + planar", "quadrature":"Fitted quadrature",
              "newton_35_first":"Newton + 35%", "quadrature_5_first":"Quadrature + 5%"}
    rows = []
    for name,label in labels.items():
        v = control["models"][name]
        rows.append([label,f"{v['ratio']:.3f}",f"{v['core']:.3f}",f"{v['profile']:.2f}",f"{v['height8']:.2f}",
                     f"{v['cut_predictions']['5.0']:+.3f}",f"{v['cut_predictions']['1.5']:+.3f}"])
    yield "4.14","Fixed and fitted fields on the same binaries. The last two columns give the disjoint environmental prediction at each cap.",["Model","RMS","Below 1.5","Profile (15)","Height (8)","Cap 5","Cap 1.5"],rows
    rows = []
    for law,label in [("newton_35","Newton + 35%"),("quadrature_5","Quadrature + 5%")]:
        for host in ("first","random","second"):
            v = control["models"][law+"_"+host]
            rows.append([label,host.capitalize(),f"{100*v['surviving']['outer']:.2f}%",f"{v['core']:.3f}",
                         f"{v['profile']:.2f}",f"{v['speed']:.2f}"])
    yield "4.15","Companion host sensitivity. The surviving fraction refers to accepted outer systems.",["Injection","Host","Surviving","Below 1.5","Profile (15)","Speed (5)"],rows


def normalized(s):
    s = s.replace("$", "").replace(r"\,", " ").replace(r"\pm", "±").replace(r"\times", "×")
    s = s.replace(r"\Delta\mathrm{AIC}", "ΔAIC").replace(r"\mu\mathrm{as yr^{-1}}", "μas yr⁻¹").replace(r"\mathrm{m s^{-2}}", "m s⁻²")
    s = s.replace("10^{-12}", "10⁻¹²").replace("10^{-10}", "10⁻¹⁰")
    s = s.replace("µ", "μ").replace("−", "-").replace("–", "-").replace("—", "-")
    s = re.sub(r"-\s*\n\s*|\s*\n\s*-", "-", s)
    s = re.sub(r"\bPage\s+\d+\s+of\s+\d+\b", " ", s)
    s = re.sub(r"(?<=[%\d])-\s+(?=\d)", "-", s)
    s = re.sub(r"\s+", " ", s).strip()
    s = re.sub(r"of(?=\d)", "of ", s)
    s = re.sub(r"±\s*(?=\d)", "± ", s)
    s = re.sub(r"\(\s+", "(", s)
    s = re.sub(r"\s+\)", ")", s)
    s = re.sub(r"Δ\s*AIC", "ΔAIC", s)
    s = re.sub(r"χ\s*2\b", "χ²", s)
    s = re.sub(r"μas\s*yr\s*-1\b", "μas yr⁻¹", s)
    s = re.sub(r"×\s*10\s+m\s+s\s+-12\s+-2\b", "× 10⁻¹² m s⁻²", s)
    s = re.sub(r"×\s*10\s+m\s+s\s+-10\s+-2\b", "× 10⁻¹⁰ m s⁻²", s)
    return s


def export_errors(root, d, c, soup, markdown):
    expected = " ".join(abstract(d,c))
    def html_text(doc):
        return " ".join(p.get_text(" ",strip=True) for p in doc.select(".abstract p") if "Keywords:" not in p.get_text())
    errors = []
    zt_text = (root/"zenodo.txt").read_text()
    zt_abs = zt_text.split("First published:")[0] if "First published:" in zt_text else (zt_text.split("Website:")[0] if "Website:" in zt_text else zt_text)
    texts = {"HTML":html_text(soup),"zenodo.txt":zt_abs,
             "README.md":re.sub(r"\nKeywords:.*", "", re.sub(r"Current manuscript source:.*", "", re.sub(r"<!--.*?-->", "", (root/"README.md").read_text().split("## Abstract")[-1].split("## Scope")[0], flags=re.S), flags=re.S), flags=re.S)}
    for file in ("CITATION.cff","site/CITATION.cff"):
        texts[file]=(root/file).read_text().split("abstract: >-")[-1].split("\ntitle:")[0]
    for file, key in [("site/codemeta.json","description"),("site/citation.json","abstract"),("site/citation.json","description")]:
        texts[f"{file}:{key}"]=json.loads((root/file).read_text())[key]
    dist=root/"site/dist/index.html"
    if dist.exists():
        texts["built site"]=html_text(BeautifulSoup(dist.read_text(),"html.parser"))
    for name, text in texts.items():
        if normalized(text)!=normalized(expected):
            errors.append(name)
    if normalized(expected) not in normalized(markdown):
        errors.append("Markdown abstract")
    control = json.loads((root/"validation/step_040_framework_controls.json").read_text())
    for tag, _, headers, rows in [*tables(d),*framework_tables(control)]:
        table = soup.select_one("#table-"+tag.replace(".","-"))
        if not table or [[cell.get_text(strip=True) for cell in tr.select("th,td")] for tr in table.select("tr")] != [headers,*rows]:
            errors.append("HTML "+tag)
        if any("| "+" | ".join(row)+" |" not in markdown.splitlines() for row in rows):
            errors.append("Markdown "+tag)
    return errors
