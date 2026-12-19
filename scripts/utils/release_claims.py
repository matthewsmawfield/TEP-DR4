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
    return [
        f"Among {system['n_total']:,} Gaia DR4 wide-binary candidates passing magnitude, radial-velocity, five-channel multiplicity, and 100 kAU wide-field companion cuts ({d['field_stars']:,} field sources), projected relative speed normalized by Newtonian circular speed increases with separation. The outer-to-inner RMS ratio is {system['ratio']:.3f} (95% bootstrap interval {lo:.3f}–{hi:.3f}; Welch t = 5.81). The shift persists across tail-insensitive estimators (median {d['distribution_observed'][0]:.3f}; Huber {huber:.3f}; RMS below normalized speed 1.5 and 1.25 remaining {d['endpoint_tests']['1.5']['ratio']:.3f} and {core125:.3f}), strict 66-month radial-velocity stability ({rvgof:.3f}), chemically consistent pairs ({chem05:.3f}), and mass-free matched Kepler invariants ({mf:.3f} uniform-parent; {mfs:.3f} mass-free selection).",
        f"Across {n_joint:,} star-disjoint systems, calibrated 3D vector-superposition Temporal Equivalence Principle (TEP) gravity gives a covariance-weighted squared distance of {v3d['chi2_15bin_total']:.2f} across twelve acceleration-height cells and three disjoint environmental contrasts (9-bin {v3d['chi2_9bin_total']:.2f}; 6-bin acceleration onset {v3d['chi2_6bin_gn']:.2f}; scalar quadrature TEP {score('tep_3d_quadrature_oos'):.2f}), compared with {score('newton_thermal'):.2f} for thermal Newton, {score('mond_efe_standard'):.2f} for Standard, {score('mond_efe_simple'):.2f} for Simple (ratio {models['mond_efe_simple']['pred_outer_inner_ratio']:.3f}), and {score('mond_efe_rar'):.2f} for McGaugh RAR MOND+EFE, and {score('newton_triples_20pct'):.2f} for Newton with 20% filtered triples (ΔAIC = +13.3 to +48.0 vs. MOND+EFE on 9 bins). A density law calibrated only on nearby midplane binaries predicts three withheld height strata with zero free parameters at {held['chi2_tep_k0']:.3f}, versus {held['chi2_newton_k0']:.2f} for thermal Newton.",
        f"Injecting 35% unresolved companions lowers the Newtonian profile distance to {score('newton_mix35'):.2f} but fails the five-statistic velocity distribution ({models['newton_mix35']['distance5']:.2f}) and leaves the low-velocity core flat (1.002 vs. 1.131 observed; sub-0.15 arcsec speckle blind-spot triples 0.998–1.017; 3D vector TEP {v3d['core_lt1p5_ratio']:.3f}). Paired reprocessing of 6,173 shared DR3–DR4 binaries, non-Keplerian orbits, and finite Compton-range screening (lowering the Solar-circle benchmark from 1.299 to {fc_sol_t:.3f}–{fc_sol_i:.3f} and 3D vector TEP to {fc_v3d_i:.2f}–{fc_v3d_t:.2f} on 15 bins, with 5% companions reaching a study-best 6-bin score of {fc_v3d_m5_6:.2f}) reconcile the release-to-release amplitude while confirming that local thin-disk screening is required. Complementary Gaia DR4 channels remain consistent with screened high-acceleration gravity: 147,075 quasars recover the Galactocentric aberration dipole (5.99 ± 0.15 μas yr⁻¹ formal, ± 0.45 μas yr⁻¹ jackknife), Solar System residuals out to 96 AU yield an orbital-absorption-corrected Fisher sensitivity of {solar['combined_forecast_m_s2']*1e12:.2f} × 10⁻¹² m s⁻² ({solar['tno_forecast_m_s2']*1e10:.2f} × 10⁻¹⁰ m s⁻² for TNOs), and 4,060 exoplanet orbits show no environmental excess."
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
    s = re.sub(r"-\s*\n\s*", "-", s)
    s = re.sub(r"\bPage\s+\d+\s+of\s+\d+\b", " ", s)
    s = re.sub(r"\s+", " ", s).strip()
    s = re.sub(r"of(?=\d)", "of ", s)
    s = re.sub(r"±\s*(?=\d)", "± ", s)
    s = re.sub(r"\(\s+", "(", s)
    s = re.sub(r"\s+\)", ")", s)
    s = re.sub(r"Δ\s*AIC", "ΔAIC", s)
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
             "README.md":(root/"README.md").read_text().split("## Abstract")[-1].split("## Scope")[0]}
    for file in ("CITATION.cff","site/CITATION.cff"):
        texts[file]=(root/file).read_text().split("abstract: >-")[-1].split("\ntitle:")[0]
    for file, key in [("site/codemeta.json","description"),("site/citation.json","abstract")]:
        texts[file]=json.loads((root/file).read_text())[key]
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
