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

    # Reconstruct unified 13-observable pair-bootstrap Cholesky distances across all 54 models
    u13 = d42["unified_13bin_joint_likelihood"]
    obs13 = np.asarray(u13["obs_13"], dtype=float)
    chol13 = np.linalg.cholesky(np.asarray(u13["cov13"], dtype=float))
    require(len(u13["models"]) == 54, "unified 13-bin model count mismatch")
    for k, m in d38["joint_15bin_and_9bin_models"].items():
        p13 = np.concatenate([m["profile"]["pred_rel"][:6], m["pred5"][:4], d38["environment"]["models"][k]["pred_did_2_4_8_16kAU"]])
        z13 = np.linalg.solve(chol13, obs13 - p13)
        np.testing.assert_allclose(float(np.dot(z13, z13)), u13["models"][k]["chi2_13"], rtol=1e-10)
    for k, m in {**d42["full_15bin_vector_models"], **d42["finite_compton_range_audit"]}.items():
        p13 = np.concatenate([m["pred_gn6"], m["pred_q4"], m["pred_env3"]])
        z13 = np.linalg.solve(chol13, obs13 - p13)
        np.testing.assert_allclose(float(np.dot(z13, z13)), u13["models"][k]["chi2_13"], rtol=1e-10)
    require(u13["max_nontep_pvalue"] < 0.003 and u13["min_delta_aic_tep_over_all_nontep"] > 13.5, "unified 13-bin discrimination check failed")
    sp192 = u13["spatial_healpix_block_bootstrap"]["healpix_level_2_192tiles"]
    chol_sp192 = np.linalg.cholesky(np.asarray(sp192["cov13"], dtype=float))
    for k_sp, row_sp in sp192["key_models"].items():
        if k_sp in d38["joint_15bin_and_9bin_models"]:
            m_s = d38["joint_15bin_and_9bin_models"][k_sp]
            p_s = np.concatenate([m_s["profile"]["pred_rel"][:6], m_s["pred5"][:4], d38["environment"]["models"][k_sp]["pred_did_2_4_8_16kAU"]])
        else:
            m_s = {**d42["full_15bin_vector_models"], **d42["finite_compton_range_audit"]}[k_sp]
            p_s = np.concatenate([m_s["pred_gn6"], m_s["pred_q4"], m_s["pred_env3"]])
        z_s = np.linalg.solve(chol_sp192, obs13 - p_s)
        np.testing.assert_allclose(float(np.dot(z_s, z_s)), row_sp["chi2_13"], rtol=1e-10)
    require(sp192["max_nontep_pvalue"] < 0.002 and sp192["min_delta_aic_tep_over_all_nontep"] > 14.0, "spatial block-bootstrap check failed")
    mc0 = u13["monte_carlo_null_calibration"]["zero_companion_null"]
    mc5 = u13["monte_carlo_null_calibration"]["mix5_companion_null"]
    require(
        mc0["n_catalogs"] == 1000
        and mc0["p_mc_mond_simple_13dof"] < 0.005
        and mc5["n_catalogs"] == 1000
        and mc5["p_mc_vec3d_yukawa_mix5_11dof"] > 0.10
        and mc5["p_mc_simple_mix5_12dof"] <= 0.015,
        "MC null calibration check failed",
    )

    # Verify formal R_chance-conditioned outer-tail Bayesian mixture
    mix = d42["outer_tail_mixture_audit"]["models"]
    for tkey in ("vec3d_yukawa_isotropic", "vec3d_yukawa_isotropic_mix5", "vec3d_yukawa_isotropic_mix10"):
        require(
            mix[tkey]["pi0_unflagged_floor"] < 1e-6
            and mix[tkey]["pi0_ci95_upper_onesided"] < 0.03
            and 1.11 < mix[tkey]["posterior_bound_rms_ratio"] < 1.14,
            f"mixture check failed on {tkey}",
        )
    require(
        mix["vec3d_yukawa_isotropic_mix5"]["logL_mixture"] - max(mix[nk]["logL_mixture"] for nk in ("newton_0pct", "newton_20pct", "newton_35pct")) > 4.0,
        "mixture log-likelihood gap check failed",
    )

    # Verify zero-parameter Paper 0 Step 67 Projection E halo-propagator audit & 2D axisymmetric Milky Way PDE
    s67 = d42["paper0_step67_zero_param_audit"]
    mw2d = s67["axisymmetric_2d_milky_way_massless_pde"]
    require(
        mw2d["u_Z_at_rsun"][0] < mw2d["u_Z_at_rsun"][-1]
        and mw2d["u_mag_at_rsun"][0] < mw2d["u_mag_at_rsun"][-1],
        "2D axisymmetric Milky Way midplane symmetry check failed",
    )
    require(s67["u_rho_rel_diff_pct"] < 2.5, "Step 67 Projection E u_rho agreement check failed")
    c1_67 = 16.03 / np.sqrt(2.0)
    ugal_67 = 0.16291037
    q0_67 = s67["rstar_67_frozen_au"] / s67["u_eff_profile_by_z_pc"]["0"]["lambda_C_cassini_au"]
    def _u67_fn(rho_r=1.0, h_r=1.0, ug=ugal_67, rs=1.0):
        qv = q0_67 * rs * (rho_r ** (1.0 / 3.0)) * (h_r ** (-0.5))
        px = c1_67 * ug + ug ** 2 + qv ** 2
        ue = 0.5 * (-c1_67 + np.sqrt(c1_67 ** 2 + 4.0 * px))
        return float(np.sqrt(max(ue ** 2 - ug ** 2, 0.0)))
    np.testing.assert_allclose(_u67_fn(), s67["u_rho_67_predicted_zero_param"], rtol=1e-9)
    eps67 = 1e-6
    sig_th67 = float(np.sqrt(
        ((_u67_fn(rho_r=1 + eps67) - _u67_fn(rho_r=1 - eps67)) / (2 * eps67) * (0.011 / 0.095)) ** 2
        + ((_u67_fn(h_r=1 + eps67) - _u67_fn(h_r=1 - eps67)) / (2 * eps67) * (2.0 / 70.0)) ** 2
        + ((_u67_fn(ug=ugal_67 + eps67) - _u67_fn(ug=ugal_67 - eps67)) / (2 * eps67) * 0.0080) ** 2
    ))
    emp_se67 = float(d41["hemisphere_u_rho_uncertainty"]["pooled_sum"]["approx_se"])
    require(0.025 < sig_th67 < 0.035 and abs(_u67_fn() - s67["u_rho_dr4_calibrated"]) / np.hypot(sig_th67, emp_se67) < 0.25, "Step 67 uncertainty consistency check failed")
    pub67 = s67["prediction_uncertainty_budget"]
    np.testing.assert_allclose(pub67["sigma_u_rho_inputs_only"], sig_th67, rtol=1e-6)
    mh67 = abs(_u67_fn(rs=np.sqrt(1.6 / 1.4)) - _u67_fn(rs=np.sqrt(1.2 / 1.4))) / 2.0
    np.testing.assert_allclose(pub67["contributions"]["m_halo_spread_half_width"], mh67, rtol=1e-6)
    np.testing.assert_allclose(pub67["sigma_u_rho_with_halo_spread"], float(np.sqrt(sig_th67**2 + mh67**2)), rtol=1e-6)
    np.testing.assert_allclose(pub67["rstar_over_lc_shift_spans"]["pm5pct"], [_u67_fn(rs=0.95), _u67_fn(rs=1.05)], rtol=1e-6)
    np.testing.assert_allclose(pub67["rstar_over_lc_shift_spans"]["pm10pct"], [_u67_fn(rs=0.90), _u67_fn(rs=1.10)], rtol=1e-6)
    require(
        0.025 < pub67["sigma_u_rho_inputs_only"] < 0.035
        and 0.05 < pub67["sigma_u_rho_with_halo_spread"] < 0.07
        and pub67["rstar_over_lc_shift_spans"]["pm5pct"][0] < 0.475 < pub67["rstar_over_lc_shift_spans"]["pm5pct"][1],
        "Step 67 prediction uncertainty budget range check failed",
    )
    for k67, m67 in s67["models"].items():
        require(m67["k_free_params"] == 0, f"expected k_eff=0 on {k67}")
        np.testing.assert_allclose(m67["chi2_9bin_total"], m67["chi2_6bin_gn"] + m67["chi2_3bin_env"], rtol=1e-10)
        np.testing.assert_allclose(m67["chi2_15bin_total"], m67["chi2_12bin_surface"] + m67["chi2_3bin_env"], rtol=1e-10)
        p67_13 = np.concatenate([m67["pred_gn6"], m67["pred_q4"], m67["pred_env3"]])
        z67 = np.linalg.solve(chol13, obs13 - p67_13)
        np.testing.assert_allclose(float(np.dot(z67, z67)), m67["u13_pair_bootstrap"]["chi2_13"], rtol=1e-10)
        z67_sp = np.linalg.solve(chol_sp192, obs13 - p67_13)
        np.testing.assert_allclose(float(np.dot(z67_sp, z67_sp)), m67["u13_spatial_hp192"]["chi2_13"], rtol=1e-10)
    require(
        s67["models"]["step67_projE_vec3d_rstar67_k0"]["u13_pair_bootstrap"]["p_13"] > 0.15
        and s67["models"]["step67_projE_vec3d_ism_cavity_k0"]["u13_pair_bootstrap"]["p_13"] > 0.15
        and s67["models"]["step67_projE_quad_per_binary_comp_k0"]["u13_pair_bootstrap"]["p_13"] > 0.10,
        "Step 67 zero-parameter u13 pass check failed",
    )
    print("Systematic controls, 54-model enumeration, unified 13-bin joint covariance, outer-tail mixture, and 6,228-pair benchmark verified.")


def verify_step044_zero_overlap(d44):
    """Offline release checks for the Step 044 IPD/star-disjoint replication artifact."""
    provenance = d44["input_provenance"]
    require(len(provenance) >= 8, "Step 044 incomplete input provenance")
    for key, row in provenance.items():
        path = ROOT / row["path"]
        require(path.is_file(), f"Step 044 missing input {key}")
        digest = hashlib.sha256(path.read_bytes()).hexdigest()
        require(digest == row["sha256"], f"Step 044 checksum mismatch for {key}")

    ipd = d44["ipd_threshold_response_bright_core"]["outer_only_cut_inner_unchanged"]
    require(ipd["benchmark_star_independence"]["star_disjoint"], "Step 044 IPD benchmark is not star-disjoint")
    for cut, row in ipd["results"].items():
        require(1.09 < row["core_rms_ratio"] < 1.15, f"Step 044 outer-only IPD ratio outside expected band at {cut}")
        require(row["ci95"][0] > 1.0, f"Step 044 outer-only IPD interval reaches unity at {cut}")
        sp = row["spatial_block_bootstrap_5deg"]
        require(sp["ci95"][0] > 1.0 and sp["p_ratio_le_1"] <= 0.012, f"Step 044 spatial IPD sensitivity failed at {cut}")

    marq_sens = d44["marquart_2026_epoch_image_audit"]["velocity_boost_sensitivity"]
    require(
        "exclude_pair_and_suspect" in marq_sens
        and marq_sens["exclude_pair_and_suspect"]["full_cap_5p0"]["n_pairs"] == 6207
        and marq_sens["exclude_pair_and_suspect"]["core_cap_1p5"]["n_pairs"] == 6179,
        "Step 044 exclude_pair_and_suspect filter check failed",
    )
    z100_c = d44["ipd_and_4flag_multiplicity_audit"]["simultaneous_4flag_zero_multiplicity_audit"]["vertical_z_screening_contrast_core"]["clean_4flag_split_100pc"]
    require(
        z100_c["high_z_ge_100pc_n_inner"] == 62 and z100_c["bootstrap_se"] > 0.05 and len(z100_c["bootstrap_ci95"]) == 2,
        "Step 044 4-flag vertical |Z| bootstrap uncertainty check failed",
    )
    dpac = d44["zero_overlap_dr4_replication"]["dpac_nss_resolved_pair_zero_overlap"]
    require(
        dpac.get("diagnostic_only_not_replication") is True
        and dpac.get("solution_type_filter") == "ResolvedPairLinear"
        and dpac.get("noise_subtraction") == "2d_trace_hypot",
        "Step 044 DPAC bounded diagnostic guard failed",
    )

    tiers = d44["zero_overlap_dr4_replication"]["zero_overlap_dr4_tiers"]
    for tier_name, tier in tiers.items():
        require(tier["star_independence"]["star_disjoint"], f"Step 044 {tier_name} is not exactly star-disjoint")
        core = tier["core_cap_1p5"]
        require(core["rms_ratio"] > 1.07 and core["ci95"][0] > 1.0, f"Step 044 {tier_name} core replication failed")
        require(
            tier["matched_distance_150_350pc_core"]["rms_ratio"] > 1.06
            and tier["native_calibrated_vtilde_core_crosscheck"]["all_distances"]["rms_ratio"] > 1.07,
            f"Step 044 {tier_name} matched-distance or native v_tilde cross-check failed",
        )
        require(
            core["spatial_block_bootstrap_5deg"]["ci95"][0] > 1.0,
            f"Step 044 {tier_name} spatial-block replication failed",
        )
        features = tier["selection_stratification_audit_core"]["features"]
        for feature_name in (
            "distance_pc",
            "mean_apparent_g_mag",
            "log10_angular_separation_arcsec",
            "max_component_ruwe",
        ):
            rows = features[feature_name]["tertiles"]
            require(all(row["rms_ratio"] > 1.0 for row in rows), f"Step 044 {tier_name} {feature_name} stratum at/below unity")
            require(
                all(row["bootstrap_ci95"][1] > 1.0 for row in rows),
                f"Step 044 {tier_name} {feature_name} stratum significant deficit",
            )
        noise_rows = features["dimensionless_noise_sigma_t"]["tertiles"]
        if tier_name.startswith("standard_clean"):
            require(all(row["bootstrap_ci95"][0] > 1.0 for row in noise_rows[:2]), "Step 044 precision-noise stratification failed")
        require(
            all(row["bootstrap_ci95"][0] > 1.0 for row in features["max_component_ruwe"]["tertiles"]),
            f"Step 044 {tier_name} RUWE stratification failed",
        ) if tier_name.startswith("standard_clean") else None
    print("Step 044 input provenance, outer-only IPD excision, star-disjoint replication, spatial covariance, and stratification audit verified.")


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
    d43 = load(43)
    s43_sc = d43["scale_selection_audit"]
    require(
        abs(s43_sc["bare_kinetic_radius_rstar_au"] - 4941.4607) < 0.05
        and s43_sc["post_screening_2681au_diagnostic"]["p_13"] < 0.005
        and abs(s43_sc["spherical_1d_bvp_verification"]["massless_solar_circle"]["r_half_force_au"] - 4850.48) < 1.0
        and abs(s43_sc["spherical_1d_bvp_verification"]["massless_solar_circle"]["r_half_velocity_excess_au"] - 4358.95) < 1.0,
        "Step 043 scale-selection BVP audit check failed",
    )
    sbc43 = d43["multi_theory_sbc_confusion_matrix"]
    for nt_k in ("newton_0pct", "newton_20pct_triples", "newton_35pct_triples", "mond_simple_0pct", "mond_simple_5pct_triples", "mond_rar_0pct"):
        require(
            sbc43[nt_k]["frac_joint_pass_tep_reject_nontep"] == 0.0
            and sbc43[nt_k]["frac_pass_tep_reject_nontep_only"] == 0.0
            and sbc43[nt_k]["p_sbc_own_cov"] == 0.0,
            f"Step 043 non-TEP false-positive check failed on {nt_k}",
        )
    require(
        sbc43["tep_vec3d_yukawa_5pct"]["frac_tep_refit_wins_daic_ge_14"] > 0.40
        and 0.90 < sbc43["tep_vec3d_yukawa_5pct"]["cov13_variance_ratio"] < 1.05
        and sbc43["tep_vec3d_yukawa_5pct"]["p_own_11mode_core"] > 0.50
        and d43["observed_dr4_on_identical_33pt_grid"]["n_grid_points"] == 33
        and d43["observed_dr4_on_identical_33pt_grid"]["delta_aic_vs_best_nontep"] > 14.0
        and d43["survey_realistic_sbc_confusion_matrix"]["tep_vec3d_yukawa_5pct"]["p_own_11mode_core"] > 0.50
        and d43["survey_realistic_sbc_confusion_matrix"]["tep_vec3d_yukawa_5pct"]["frac_tep_refit_wins_daic_ge_14"] > 0.45
        and all(
            d43["survey_realistic_sbc_confusion_matrix"][k]["frac_joint_pass_tep_reject_nontep"] == 0.0
            and d43["survey_realistic_sbc_confusion_matrix"][k]["p_sbc_own_cov"] == 0.0
            for k in ("newton_0pct", "newton_20pct_triples", "newton_35pct_triples", "mond_simple_0pct", "mond_simple_5pct_triples", "mond_rar_0pct")
        )
        and round(400 * (
            sbc43["tep_vec3d_yukawa_0pct"]["frac_joint_pass_tep_reject_nontep"]
            + sbc43["tep_vec3d_yukawa_5pct"]["frac_joint_pass_tep_reject_nontep"]
            + d43["survey_realistic_sbc_confusion_matrix"]["tep_vec3d_yukawa_0pct"]["frac_joint_pass_tep_reject_nontep"]
            + d43["survey_realistic_sbc_confusion_matrix"]["tep_vec3d_yukawa_5pct"]["frac_joint_pass_tep_reject_nontep"]
        )) == 306,
        "Step 043 TEP SBC power/variance/eigenmode/realistic check failed",
    )
    step044_path = ROOT / "results" / "outputs" / "step_044_dr4_ipd_multiplicity_and_zero_overlap.json"
    require(step044_path.is_file(), "Run step_044_dr4_ipd_multiplicity_and_zero_overlap.py before release verification")
    verify_step044_zero_overlap(json.loads(step044_path.read_text()))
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
        require(all("Table "+t+"." in text for t in ("4.10c","4.11","4.12","4.13","4.14","4.15","4.16","4.17","4.18")),"Missing PDF tables")
        require("Figure 6." in text, "Missing Figure 6 in PDF")
        require("enableAssistiveMml: false" in (ROOT/"site/dist/index.html").read_text(), "MathJax assistive-MML guard missing in built HTML")
        require("subadversary" not in text and "0.15''0.15''" not in text and "171/1,600" not in text and "306/1,600" in text, "PDF text-extraction hygiene or pooled SBC count artifact detected")
        print("PDF copies, abstract, text-extraction hygiene, metadata and model tables verified.")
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
