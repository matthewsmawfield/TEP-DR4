"""Offline reproducibility checks for the DR4 release. No archive calls."""
import hashlib
import json
from pathlib import Path
import sys

import numpy as np
import pandas as pd
from scipy import stats

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from scripts.utils.dr4_validation import verify_scores


def require(ok, name):
    if not ok:
        raise ValueError(name)


def verify_summary(results, pairs):
    errors = verify_scores(results)
    require(max(errors.values()) < 1e-7, "profile score mismatch")
    cells = results["surface_2d_12cell_metadata"]
    y = np.array([v["obs_norm_ratio"] for v in cells])
    design = np.eye(4)[[v["gn_bin_idx"] for v in cells]]
    L = np.linalg.cholesky(results["surface_covariance"])
    x, z = np.linalg.solve(L,design), np.linalg.solve(L,y)
    fitted, residuals, rank, _ = np.linalg.lstsq(x,z,rcond=None)
    common = results["height_invariant"]
    require(rank==4 and len(y)-rank==common["df"],"height design")
    np.testing.assert_allclose(fitted,common["profile"])
    np.testing.assert_allclose([residuals.item(),stats.chi2.sf(residuals.item(),8)],
                               [common["chi2"],common["nominal_p"]])
    env = results["environment"]
    w = np.linalg.solve(env["covariance"], np.ones(3))
    common = env["common_contrast"]
    np.testing.assert_allclose([w @ env["obs_did_2_4_8_16kAU"]/w.sum(), 1/np.sqrt(w.sum())],
                               [common["estimate"], common["se"]])
    diagnostics = env["diagnostics"]
    cuts = diagnostics["speed_cuts"]
    np.testing.assert_allclose(cuts["5.0"]["contrasts"],env["obs_did_2_4_8_16kAU"],atol=1e-10)
    counts = np.array([cuts[k]["n"] for k in ("5.0","2.0","1.75","1.5","1.25")])
    require((np.diff(counts,axis=0)<=0).all(),"Non-nested speed cuts")
    for row in [*cuts.values(),*diagnostics["geometry"].values()]:
        require(row["se"]>0 and row["ci95"][0]<=row["estimate"]<=row["ci95"][1],"Invalid contrast summary")
    ids = pairs[["dr3_source_id1","dr3_source_id2"]]
    require(all(t.kind in "iu" for t in ids.dtypes) and ids.stack().is_unique, "invalid or repeated source")
    require((pairs.has_neighbor_100kAU <= pairs.has_neighbor_250kAU).all(), "non-nested neighbour flags")
    require(len(pairs) == results["sample"]["n_rv_confirmed_all"], "incorrect carrier")
    require((pairs.vt_any < 5).all() and (pairs.sig_any < .5).all(), "invalid velocity selection")
    battery = results["degroup_boost_battery"]
    for radius, key in [(100, "veto_6ch_degrouped_100kAU"), (250, "veto_6ch_degrouped_250kAU_jacobi")]:
        sub = pairs[~(pairs.flag_any_5ch_mult | pairs[f"has_neighbor_{radius}kAU"])]
        for cap in ([5., 1.5, 1.25] if radius==100 else [5.]):
            active = sub[sub.vt_any < cap]
            x = active.vt_any**2 - active.sig_any**2
            a, b = x[active.sep_AU < 1000], x[active.sep_AU >= 10000]
            ratio = np.sqrt(b.mean()/a.mean())
            row = battery[key] if cap==5 else results["endpoint_tests"][str(cap)]
            np.testing.assert_allclose(ratio, row["ratio"], rtol=1e-10)
            if cap==5:
                require((len(active),len(a),len(b))==(row["n_total"],row["n_in"],row["n_out"]), "wrong sample size")
            if radius==100 and cap==5:
                v = active.vt_any
                q = [.5,.8,.9,.95]
                ratios = v.loc[b.index].quantile(q)/v.loc[a.index].quantile(q)
                np.testing.assert_allclose([*ratios,ratio], results["distribution_observed"],rtol=1e-10)
            if radius==100:
                t, p = stats.ttest_ind(b, a, equal_var=False)
                endpoint = results["endpoint_tests"][str(cap)]
                np.testing.assert_allclose([t,p],[endpoint["welch_t"],endpoint["p_two_sided"]],rtol=1e-9)
            print(f"{radius} kAU, x < {cap:g}, N = {len(active)}, RMS ratio = {ratio:.6f}")
    print(f"{len(errors)} models, maximum reconstruction error = {max(errors.values()):.3g}")


def verify_framework(d,control):
    u = control["solar"]
    gt = 299792458*70000/3.085677581e22/2
    np.testing.assert_allclose(u*(2+16.03*u/np.sqrt(2)+u*u),233000**2/(8.2*3.085677581e19*gt),rtol=1e-10)
    np.testing.assert_allclose(control["planar_strata"],[.180,.161,.141,.117,.074],atol=.0005)
    selection = control["selection"]
    require(selection["overlap"]==0 and selection["unique_environment_stars"]==2*control["counts"][1],"source overlap")
    expected = {"newton","solar","planar","planar_plus_solar","quadrature"} | {
        law+"_"+host for law in ("newton_35","quadrature_5") for host in ("first","second","random")}
    require(set(control["models"])==expected,"missing control")
    env = d["environment"]
    obs = np.array([v["obs_norm_ratio"] for v in d["surface_2d_12cell_metadata"]])
    # Explicit contrasts cancel a profile common to all heights. This is
    # independent of the whitened least-squares projection in Step 040.
    contrast = np.kron([[1.,-1.,0.],[0.,-1.,1.]],np.eye(4))
    surface = np.asarray(d["surface_covariance"])
    def distance(x,c):
        y = np.linalg.solve(np.linalg.cholesky(c),x)
        return float(y.dot(y))
    for cap,values in control["cuts"].items():
        if cap=="change":
            continue
        w = np.linalg.solve(values["covariance"],np.ones(3))
        np.testing.assert_allclose(values["weights"],w/w.sum())
        np.testing.assert_allclose(values["estimate"],np.dot(w,values["contrasts"])/w.sum())
        if cap!="soft":
            np.testing.assert_allclose(values["contrasts"],env["diagnostics"]["speed_cuts"][cap]["contrasts"])
    change = control["cuts"]["change"]
    np.testing.assert_allclose(change["reference"]+change["remainder"],change["estimate"])
    np.testing.assert_allclose(control["cuts"]["5.0"]["estimate"]-control["cuts"]["1.5"]["estimate"],change["estimate"])
    for name,row in control["models"].items():
        r = obs-row["surface"]
        v = np.subtract(env["obs_did_2_4_8_16kAU"],row["env"]["5.0"])
        np.testing.assert_allclose(row["profile"],distance(r,surface)+distance(v,env["covariance"]))
        np.testing.assert_allclose(row["height8"],distance(np.einsum("ij,j->i",contrast,r),np.einsum("ij,jk,lk->il",contrast,surface,contrast)))
        np.testing.assert_allclose(row["speed"],distance(np.subtract(d["distribution_observed"],row["five"]),d["distribution_covariance"]))
        np.testing.assert_allclose(row["ratio"],row["five"][-1])
        for cap,vector in row["env"].items():
            np.testing.assert_allclose(row["cut_predictions"][cap],np.dot(control["cuts"][cap]["weights"],vector))
        require(all(0<=v<=1 for v in row["surviving"].values()),name)
    print("Solar closure, disk law, companion controls and independent height contrasts verified.")


def verify_adversary_and_closure(d38, d41, d42, pairs, benchmark):
    jensen = d41["jensen_domain_verification"]
    require(
        jensen["all_x_ge_0p5_strictly_decreasing"]
        and jensen["outer_x_ge_1p5_u_ge_0p15_strictly_convex"]
        and jensen["plateau_x_ge_5_all_u_strictly_convex"],
        "Jensen convexity domain failure",
    )
    hemi = d41["hemisphere_u_rho_uncertainty"]
    np.testing.assert_allclose(
        hemi["north"]["u_best"] - hemi["south"]["u_best"],
        hemi["north_minus_south"],
        atol=5e-4,
    )
    require(abs(hemi["north_minus_south_z"]) < 1.5, "hemisphere inconsistency")
    bridge = d41["dr3_dr4_paired_bridge"]
    require(bridge["paired_overlap_n"] == 6173, "unexpected DR3-DR4 overlap count")
    np.testing.assert_allclose(
        bridge["dr4_uniform_full_rms"],
        d38["degroup_boost_battery"]["veto_6ch_degrouped_100kAU"]["ratio"],
        rtol=1e-10,
    )

    sub = pairs[~(pairs.flag_any_5ch_mult | pairs.has_neighbor_100kAU)].reset_index(drop=True)
    require(len(benchmark) == len(sub) == d42["sample_n_uniform"] == 6228, "benchmark row count mismatch")
    require(
        (benchmark.dr3_source_id1.to_numpy() == sub.dr3_source_id1.to_numpy()).all()
        and (benchmark.dr3_source_id2.to_numpy() == sub.dr3_source_id2.to_numpy()).all()
        and benchmark[["dr3_source_id1", "dr3_source_id2"]].stack().is_unique,
        "benchmark source identifier mismatch",
    )
    xb = benchmark.vt_any**2 - benchmark.sig_any**2
    rb_full = np.sqrt(xb[benchmark.sep_AU >= 10000].mean() / xb[benchmark.sep_AU < 1000].mean())
    cb = benchmark[benchmark.vt_any < 1.5]
    xcb = cb.vt_any**2 - cb.sig_any**2
    rb_core = np.sqrt(xcb[cb.sep_AU >= 10000].mean() / xcb[cb.sep_AU < 1000].mean())
    np.testing.assert_allclose(rb_full, d38["degroup_boost_battery"]["veto_6ch_degrouped_100kAU"]["ratio"], rtol=1e-10)
    np.testing.assert_allclose(rb_core, d38["endpoint_tests"]["1.5"]["ratio"], rtol=1e-10)

    # Independent closed-form check of Paper 0 kinetic-sector Compton range (Step 53, lambda_ref)
    m_pl = 2.435e18
    hbar_c = 0.1973269804e-15
    kg_gev = 5.60958885e26
    g_cm3_gev4 = 1000.0 * kg_gev * (hbar_c ** 3)
    lam_ref = 7.526e-71
    lam_cas = lam_ref * 1.0e5
    pc_m = 3.085677581491367e16
    au_m = 1.496e11
    m_sun = 1.989e30
    msun_pc3_gcm3 = m_sun * 1e3 / ((pc_m * 100.0) ** 3)
    def rho_disk(z):
        zk = np.abs(z) / 1000.0
        return 0.040 * np.exp(-zk / 0.300) + 0.005 * np.exp(-zk / 0.900) + 0.050 * np.exp(-zk / 0.150)
    p0 = d42["paper0_thin_disk_audit"]
    for z_key, row in p0["compton_benchmarks_by_z_pc"].items():
        zv = float(z_key)
        rho_gev4 = rho_disk(zv) * msun_pc3_gcm3 * g_cm3_gev4
        lam_c_ref = (hbar_c / (np.sqrt(3.0) * (lam_ref ** (1.0 / 6.0)) * (m_pl ** (-1.0 / 3.0)) * (rho_gev4 ** (1.0 / 3.0)))) / au_m
        lam_c_cas = (hbar_c / (np.sqrt(3.0) * (lam_cas ** (1.0 / 6.0)) * (m_pl ** (-1.0 / 3.0)) * (rho_gev4 ** (1.0 / 3.0)))) / au_m
        np.testing.assert_allclose(row["lambda_C_kinetic_ref_au"], lam_c_ref, rtol=1e-6)
        np.testing.assert_allclose(row["lambda_C_cassini_control_au"], lam_c_cas, rtol=1e-6)
    require(p0["lambda_C_ref_kin_47pc_au"] > 30000.0, "kinetic-sector Compton range check failed")

    for row in [*d42["soar_blindspot_full_0p05_200au"], *d42["soar_blindspot_adversary_20_100au"]]:
        require(abs(row["core_lt1p5_ratio"] - 1.0) < 0.025 and row["distance5"] > 40.0, "SOAR blindspot core check failed")
    mf = d42["mass_free_matched_kepler"]
    require(mf["n_matched_pairs"] >= 350 and mf["rms_ci95"][0] > 1.0 and mf["core_lt1p5"]["rms_ci95"][0] > 1.0, "mass-free Kepler check failed")
    for name, mrow in d42["full_15bin_vector_models"].items():
        np.testing.assert_allclose(mrow["chi2_9bin_total"], mrow["chi2_6bin_gn"] + mrow["chi2_3bin_env"], rtol=1e-10)
        np.testing.assert_allclose(mrow["chi2_15bin_total"], mrow["chi2_12bin_surface"] + mrow["chi2_3bin_env"], rtol=1e-10)
    for name, mrow in d42["finite_compton_range_audit"].items():
        np.testing.assert_allclose(mrow["chi2_9bin_total"], mrow["chi2_6bin_gn"] + mrow["chi2_3bin_env"], rtol=1e-10)
        np.testing.assert_allclose(mrow["chi2_15bin_total"], mrow["chi2_12bin_surface"] + mrow["chi2_3bin_env"], rtol=1e-10)
    mfs = d42["mass_free_selection_kepler"]
    require(mfs["n_matched_pairs"] >= 400 and mfs["rms_ci95"][0] > 1.0, "mass-free selection Kepler check failed")
    # Reconstruct full 54-model enumeration inside the descriptive two-axis region (chi2_15 < 25.0, chi2_5 < 12.83)
    n_models = len(d38["joint_15bin_and_9bin_models"]) + len(d42["full_15bin_vector_models"]) + len(d42["finite_compton_range_audit"])
    require(n_models == 54, f"expected 54 evaluated models, got {n_models}")
    qual = []
    for k, v in d38["joint_15bin_and_9bin_models"].items():
        if v.get("chi2_15bin_2d_total", 1e9) < 25.0 and v.get("distance5", 1e9) < 12.83:
            qual.append(k)
    for k, v in {**d42["full_15bin_vector_models"], **d42["finite_compton_range_audit"]}.items():
        if v["chi2_15bin_total"] < 25.0 and v["distance5"] < 12.83:
            qual.append(k)
    stored_qual = [r["key"] for r in d42["two_axis_qualifying_models"]]
    require(qual == stored_qual and len(qual) == 11, f"54-model qualifying set mismatch: {qual}")
    require(all(any(t in k for t in ("tep", "quadrature", "vec3d", "gh_lognormal")) for k in qual), "non-TEP model in qualifying set")
    print("Systematic controls, 54-model enumeration (11/11 TEP qualifying), 6,228-pair benchmark CSV, and finite-range audit verified.")


def main():
    folder = ROOT / "validation"
    theory = ROOT / "data/theory"
    for entry in json.loads((theory/"MANIFEST.json").read_text())["files"]:
        payload = (theory/entry["filename"]).read_bytes()
        require(len(payload)==entry["bytes"] and hashlib.sha256(payload).hexdigest()==entry["sha256"],entry["filename"])
    hashes = json.loads((folder/"sha256.json").read_text())
    for filename, expected in hashes.items():
        require(hashlib.sha256((folder/filename).read_bytes()).hexdigest()==expected, f"checksum mismatch for {filename}")
    def load(n):
        return json.loads(next(folder.glob(f"step_{n:03}*.json")).read_text())
    verify_framework(load(38), load(40))
    verify_adversary_and_closure(
        load(38), load(41), load(42),
        pd.read_csv(folder/"step_038_endpoints.csv"),
        pd.read_csv(folder/"dr4_benchmark_6228.csv"),
    )
    if "--exports" in sys.argv:
        from bs4 import BeautifulSoup
        from scripts.utils.release_claims import export_errors, abstract, normalized
        import subprocess
        pdf = next(ROOT.glob("G35-TEP-DR4-*.pdf"))
        doc = pdf.with_suffix(".md")
        require((ROOT/"site/dist/index.html").is_file(),"Run the site build first")
        soup = BeautifulSoup(" ".join(p.read_text() for p in (ROOT/"site/components").glob("*.html")),"html.parser")
        errors = export_errors(ROOT, load(38), load(37), soup, doc.read_text())
        require(not errors, f"Stale claims in {errors}")
        for directory in ("site/public/docs","site/dist/public/docs","../manuscripts/pdfs"):
            copy = ROOT/directory/pdf.name
            if not directory.startswith("..") or copy.exists():
                require(copy.read_bytes()==pdf.read_bytes(),f"Stale PDF in {directory}")
        text = subprocess.check_output(["pdftotext","-layout",str(pdf),"-"],text=True)
        body = normalized(text.split("Abstract",1)[1].split("Keywords:",1)[0])
        require(body==normalized(" ".join(abstract(load(38),load(37)))),"Stale PDF abstract")
        require(all("Table "+t+"." in text for t in ("4.10c","4.11","4.12","4.13","4.14","4.15","4.16","4.17")),"Missing PDF tables")
        require("Figure 6." in text, "Missing Figure 6 in PDF")
        print("PDF copies, abstract, metadata and model tables verified.")
    verify_summary(load(38), pd.read_csv(folder/"step_038_endpoints.csv"))
    members = pd.read_csv(folder/"step_037_membership.csv")
    require(members.iloc[:,:2].stack().is_unique and members.partition.nunique()==4,"partition overlap")
    vsh = load(34)["clean_bright_qso_census"]["vector_spherical_harmonics"]
    coef = np.asarray(vsh["quadrupole_coefficients"])
    for level in (1,2):
        jk = vsh[f"quadrupole_jk_level_{level}"]
        dist = coef @ np.linalg.solve(jk["covariance"],coef)
        np.testing.assert_allclose([dist,stats.chi2.sf(dist,10)],[jk["chi2"],jk["nominal_p"]])
    forecast = load(37)["solar_system_orbital_absorption_injection_recovery"]
    objects = forecast["benchmark_tno_injections"]
    for tag, selected in [("combined",objects),("tno",[o for o in objects if o["a_au"]>=30])]:
        info = sum(o["n_visit_clusters"]*(o["post_6elem_refit_al_rms_mas"]/o["obs_al_rms_mas"]/
                    o["injected_naive_n2_m_s2"])**2 for o in selected)
        np.testing.assert_allclose(1.96/np.sqrt(info), forecast[tag+"_forecast_m_s2"],rtol=1e-10,atol=0)
    print("Checksums, partitions, spatial covariance and orbit forecasts verified.")


if __name__=="__main__":
    main()
