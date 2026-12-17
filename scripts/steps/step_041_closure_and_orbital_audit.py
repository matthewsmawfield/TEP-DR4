#!/usr/bin/env python3
"""Step 041: Theoretical closure, exact non-Keplerian orbital integration,
nonlinear environmental averaging, MOND core comparison, and reference-independent
environmental diagnostics for Gaia DR4 wide binaries."""
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats
from scipy.optimize import minimize

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))

from scripts.steps import step_031_embedded_response_forward as s31
from scripts.steps import step_032_environmental_forward_control as s32
from scripts.steps import step_035_multimodel_dr4_validation as s35
from scripts.steps import step_036_deep_dr4_apxp_multiplicity_and_z_test as s36
from scripts.steps import step_038_uniform_g_degrouping_and_2d_test as s38
from scripts.steps import step_040_framework_controls as s40


def run_exact_nonkeplerian_orbits(resp, u0, n_orb=2000, seed=20261217):
    """Integrate exact bound orbits in the true screened TEP central potential
    dPhi/dr = (1 + 2 y(r/r*; u0)) / r^2 using energy/angular-momentum conservation
    and exact radial residence-time weighting dt propto dr / |v_r|."""
    r_grid = np.geomspace(0.002, 100.0, 2000)
    y_grid = resp.y_oriented_screened_vector(r_grid, np.full_like(r_grid, u0))
    lrg = np.log(r_grid)
    integrand = (1.0 + 2.0 * y_grid) / r_grid
    phi_grid = np.zeros_like(r_grid)
    phi_grid[1:] = np.cumsum(0.5 * (integrand[:-1] + integrand[1:]) * np.diff(lrg))
    phi_grid -= phi_grid[-1]

    def phi_of(r):
        return np.interp(np.log(r), lrg, phi_grid)

    rng = np.random.default_rng(seed)
    a_vals = 10.0 ** rng.uniform(np.log10(0.03), np.log10(6.0), n_orb)
    e_vals = np.sqrt(rng.uniform(0.05**2, 0.90**2, n_orb))

    u_nodes = np.linspace(0.02, np.pi - 0.02, 80)
    cos_u, sin_u = np.cos(u_nodes), np.sin(u_nodes)

    er, ev2, ew = [], [], []
    rv2, rw, nv2 = [], [], []
    for a, e in zip(a_vals, e_vals):
        rp, ra = a * (1.0 - e), a * (1.0 + e)
        r = a * (1.0 - e * cos_u)
        dr_du = a * e * sin_u

        pp, pa = phi_of(rp), phi_of(ra)
        L2 = 2.0 * (pa - pp) / (1.0 / rp**2 - 1.0 / ra**2)
        E = pp + 0.5 * L2 / rp**2
        v2 = np.maximum(2.0 * (E - phi_of(r)), 1e-12)
        vr2 = np.maximum(v2 - L2 / r**2, 1e-12)
        w = (dr_du / np.sqrt(vr2))
        w /= w.sum()

        L2_n = 2.0 * rp * ra / (rp + ra)
        E_n = -1.0 / (rp + ra)
        v2_n = np.maximum(2.0 * (E_n + 1.0 / r), 1e-12)
        vr2_n = np.maximum(v2_n - L2_n / r**2, 1e-12)
        w_n = (dr_du / np.sqrt(vr2_n))
        w_n /= w_n.sum()

        fac2 = 1.0 + 2.0 * resp.y_oriented_screened_vector(r, np.full_like(r, u0))
        er.append(r)
        ev2.append(r * v2)
        ew.append(w)
        rv2.append(r * v2_n * fac2)
        rw.append(w_n)
        nv2.append(r * v2_n)

    er = np.concatenate(er)
    ev2, ew = np.concatenate(ev2), np.concatenate(ew)
    rv2, rw, nv2 = np.concatenate(rv2), np.concatenate(rw), np.concatenate(nv2)

    in_m, out_m = er < 0.20, er >= 2.0
    r_ex = float(np.sqrt(np.average(ev2[out_m], weights=ew[out_m]) / np.average(ev2[in_m], weights=ew[in_m])))
    r_ke = float(np.sqrt(np.average(rv2[out_m], weights=rw[out_m]) / np.average(rv2[in_m], weights=rw[in_m])))
    r_nw = float(np.sqrt(np.average(nv2[out_m], weights=rw[out_m]) / np.average(nv2[in_m], weights=rw[in_m])))

    bins = [0.05, 0.15, 0.35, 0.80, 1.50, 3.00, 6.00]
    profile = []
    for lo, hi in zip(bins[:-1], bins[1:]):
        m = (er >= lo) & (er < hi)
        rn = float(np.sqrt(np.average(nv2[m], weights=rw[m])))
        rk = float(np.sqrt(np.average(rv2[m], weights=rw[m])))
        re = float(np.sqrt(np.average(ev2[m], weights=ew[m])))
        profile.append(dict(r_lo=lo, r_hi=hi, kepler_boost=rk / rn, exact_boost=re / rn, exact_over_kepler=re / rk))

    return dict(
        u0=float(u0),
        n_orbits=int(n_orb),
        outer_to_inner_newton=r_nw,
        outer_to_inner_kepler_rescaled=r_ke,
        outer_to_inner_exact_orbit=r_ex,
        delta_exact_minus_rescaled=r_ex - r_ke,
        rel_shift_exact_over_rescaled=(r_ex / r_ke) - 1.0,
        profile=profile,
    )


def ols_hc3(X, y):
    beta, *_ = np.linalg.lstsq(X, y, rcond=None)
    resid = y - X @ beta
    inv_xtx = np.linalg.inv(X.T @ X)
    h_diag = np.sum((X @ inv_xtx) * X, axis=1)
    meat = X.T @ (((resid / np.maximum(1.0 - h_diag, 1e-6)) ** 2)[:, None] * X)
    se = np.sqrt(np.diag(inv_xtx @ meat @ inv_xtx))
    return beta, se


def main():
    out_dir = ROOT / "results" / "outputs"
    d38 = json.loads((out_dir / "step_038_decisive_tep_validation_summary.json").read_text())
    u_rho_cal = float(d38["out_of_sample_quadrature_calibration"]["u_rho_cv_mean"])

    full, _ = s38.uniform_sample(s36)
    c = full[~full.flag_any_6ch_100kAU].reset_index(drop=True)
    car = s38.uniform_carrier(c, s35)
    resp = s31.EmbeddedResponse()
    tpl = s35.build_orbital_templates(250000, seed=s38.RANDOM_SEED + 302)

    m1, m2, mt = car["m1"], car["m2"], car["mtot"]
    r1, r2, rt = s31.rstar_au(m1), s31.rstar_au(m2), s31.rstar_au(mt)
    z = c["abs_z_pc"].to_numpy()
    se, ge = s35.SEP_EDGES, s35.GN_EDGES
    G_SI, M_SUN, AU_M = s31.G_SI, s31.M_SUN, s31.AU_M

    obs_gn6 = np.asarray(d38["joint_15bin_and_9bin_models"]["newton_thermal"]["profile"]["obs_rel"][:6], dtype=float)
    cov_gn6 = np.asarray(d38["joint_15bin_and_9bin_models"]["newton_thermal"]["profile"]["ratio_covariance"], dtype=float)
    obs_dist5 = np.asarray(d38["distribution_observed"], dtype=float)
    cov_dist5 = np.asarray(d38["distribution_covariance"], dtype=float)

    def maha(obs_v, pred_v, cov_m):
        delta = np.subtract(obs_v, pred_v)
        z_v = np.linalg.solve(np.linalg.cholesky(cov_m), delta)
        return float(np.dot(z_v, z_v))

    def run_sim(boost_fn, n_real=256):
        res = s35.simulate_full_model(car, tpl, boost_fn, se, ge, n_real=n_real, seed=s38.RANDOM_SEED + 10)
        ai_d = res["absolute_inner"]
        ao_d = res["absolute_outer"]
        pred5 = np.array([ao_d[k] / ai_d[k] for k in ("median", "q80", "q90", "q95", "rms_noise_corrected")], dtype=float)
        gn_arr = np.asarray(res["gn_rms"], dtype=float)
        pred_gn6 = gn_arr[:6] / float(np.mean(gn_arr[6:8]))
        return dict(
            rms_ratio=float(res["outer_inner_ratio"]),
            core_lt1p5_ratio=float(res["outer_inner_ratio_v1p5"]),
            median_ratio=float(pred5[0]),
            abs_inner_rms=float(ai_d["rms_noise_corrected"]),
            abs_outer_rms=float(ao_d["rms_noise_corrected"]),
            frac_outer_ge1p5=float(res["pred_frac_out_ge1p5"]),
            chi2_6bin_gn=maha(obs_gn6, pred_gn6, cov_gn6),
            distance5=maha(obs_dist5, pred5, cov_dist5),
            pred5=pred5.tolist(),
        )

    # 0. Direct numerical verification of monotonicity (dF/du < 0) and outer-regime convexity (d^2F/du^2 > 0)
    #    of F(x; u) = sqrt(1 + 2 y(x; u)) on the tabulated u-knots.
    x_mid_out = np.array([0.5, 1.0, 1.5, 2.0, 3.0, 5.0])
    u_knots = np.array([0.02, 0.075, 0.12, 0.15, 0.20, 0.30, 0.40, 0.57, 0.72, 1.0])
    u_outer_knots = np.array([0.15, 0.20, 0.30, 0.40, 0.57, 0.72, 1.0])
    knot_monotone = True
    outer_convex = True
    plateau_all_u_convex = True
    for xv in x_mid_out:
        fk = np.sqrt(1.0 + 2.0 * resp.y_oriented_screened_vector(np.full_like(u_knots, xv), u_knots))
        if np.any(np.diff(fk) / np.diff(u_knots) >= 0):
            knot_monotone = False
        if xv >= 1.5:
            fo = np.sqrt(1.0 + 2.0 * resp.y_oriented_screened_vector(np.full_like(u_outer_knots, xv), u_outer_knots))
            if np.any(np.diff(np.diff(fo) / np.diff(u_outer_knots)) <= 0):
                outer_convex = False
        if xv >= 5.0:
            if np.any(np.diff(np.diff(fk) / np.diff(u_knots)) <= 0):
                plateau_all_u_convex = False
    jensen_verification = dict(
        knot_x_grid=x_mid_out.tolist(),
        knot_u_grid=u_knots.tolist(),
        outer_convex_domain=dict(x_min=1.5, u_min=0.15),
        all_x_ge_0p5_strictly_decreasing=bool(knot_monotone),
        outer_x_ge_1p5_u_ge_0p15_strictly_convex=bool(outer_convex),
        plateau_x_ge_5_all_u_strictly_convex=bool(plateau_all_u_convex),
    )

    # 1. Cross-version PDE transfer regression (Step 033 vs Step 040)
    u_sol = np.full_like(z, s40.SOLAR)
    u_c20 = np.full_like(z, 0.20)
    u_d20 = 0.20 * np.sqrt(s32.galactic_baryonic_density(z) / s32.galactic_baryonic_density(47.0))
    pde_transfer = {
        "newton_thermal": run_sim(lambda cc, r: np.ones_like(r)),
        "solar_legacy_clamped_comp": run_sim(lambda cc, r: np.sqrt(1 + 2 * ((m2 / mt) * resp.y_oriented_vector(r / r2, u_sol) + (m1 / mt) * resp.y_oriented_vector(r / r1, u_sol)))),
        "solar_screened_comp": run_sim(lambda cc, r: np.sqrt(1 + 2 * ((m2 / mt) * resp.y_oriented_screened_vector(r / r2, u_sol) + (m1 / mt) * resp.y_oriented_screened_vector(r / r1, u_sol)))),
        "solar_screened_total": run_sim(lambda cc, r: np.sqrt(1 + 2 * resp.y_oriented_screened_vector(r / rt, u_sol))),
        "const_u20_legacy_clamped_comp": run_sim(lambda cc, r: np.sqrt(1 + 2 * ((m2 / mt) * resp.y_oriented_vector(r / r2, u_c20) + (m1 / mt) * resp.y_oriented_vector(r / r1, u_c20)))),
        "const_u20_screened_comp": run_sim(lambda cc, r: np.sqrt(1 + 2 * ((m2 / mt) * resp.y_oriented_screened_vector(r / r2, u_c20) + (m1 / mt) * resp.y_oriented_screened_vector(r / r1, u_c20)))),
        "const_u20_screened_total": run_sim(lambda cc, r: np.sqrt(1 + 2 * resp.y_oriented_screened_vector(r / rt, u_c20))),
        "density_u20_screened_comp": run_sim(lambda cc, r: np.sqrt(1 + 2 * ((m2 / mt) * resp.y_oriented_screened_vector(r / r2, u_d20) + (m1 / mt) * resp.y_oriented_screened_vector(r / r1, u_d20)))),
        "density_u20_screened_total": run_sim(lambda cc, r: np.sqrt(1 + 2 * resp.y_oriented_screened_vector(r / rt, u_d20))),
    }
    p13_path = ROOT.parent / "TEP-WB" / "results" / "outputs" / "020c_refined_estimator.json"
    if p13_path.exists():
        d13 = json.loads(p13_path.read_text())["runs"]["component_mass_orient_pair"]
        pde_transfer["paper13_dr3_orient_pair"] = dict(
            alpha=float(d13["alpha"]),
            Rs_AU=float(d13["Rs_AU"]),
            outer4_over_inner5=float(np.mean(d13["profile"][-4:]) / np.mean(d13["profile"][:5])),
        )

    # 2. MOND+EFE low-velocity core (<1.5) & full ratio comparison
    mond_core = {}
    for kind in ("standard", "rar", "simple"):
        mond_core[kind] = run_sim(lambda cc, r, k=kind: s35.mond_efe_velocity_boost(G_SI * cc["mtot"] * M_SUN / (r * AU_M) ** 2, cc["g_ext"], kind=k))

    # 3. Nonlinear environmental averaging (Jensen's inequality)
    u_quad = s38.u_eff_quadrature(z, u_rho_cal, s32)
    u_loc = u_rho_cal * np.sqrt(s32.galactic_baryonic_density(z) / s32.galactic_baryonic_density(0.0))
    cth = np.linspace(-1.0 + 1.0 / 16.0, 1.0 - 1.0 / 16.0, 16)

    def boost_vec_super(cc, r):
        x = r / rt
        acc = np.zeros_like(x, dtype=float)
        for ci in cth:
            u_mag = np.sqrt(np.maximum(s40.SOLAR**2 + u_loc**2 + 2.0 * s40.SOLAR * u_loc * ci, 1e-6))
            acc += np.sqrt(1.0 + 2.0 * resp.y_oriented_screened_vector(x, u_mag))
        return acc / len(cth)

    zs_gh = np.array([-2.0, -1.3, -0.75, -0.25, 0.25, 0.75, 1.3, 2.0])
    ws_gh = np.exp(-0.5 * zs_gh**2)
    ws_gh /= ws_gh.sum()

    def make_ens_boost(sig, solar_only=False):
        def fn(cc, r):
            x = r / rt
            acc = np.zeros_like(x, dtype=float)
            for zi, wi in zip(zs_gh, ws_gh):
                if solar_only:
                    um = s40.SOLAR * np.exp(sig * zi - 0.5 * sig * sig)
                else:
                    ul = u_loc * np.exp(sig * zi - sig * sig)
                    um = np.hypot(s40.SOLAR, ul)
                acc += wi * np.sqrt(1.0 + 2.0 * resp.y_oriented_screened_vector(x, um))
            return acc
        return fn

    nonlinear_avg = {
        "scalar_quadrature": run_sim(lambda cc, r: np.sqrt(1.0 + 2.0 * resp.y_oriented_screened_vector(r / rt, u_quad))),
        "vector_superposition_3d": run_sim(boost_vec_super),
        "ensemble_lognormal_sig0p5": run_sim(make_ens_boost(0.5, False)),
        "ensemble_lognormal_sig0p8": run_sim(make_ens_boost(0.8, False)),
        "solar_plus_scatter_sig0p5": run_sim(make_ens_boost(0.5, True)),
        "solar_plus_scatter_sig1p0": run_sim(make_ens_boost(1.0, True)),
    }

    # 4. Exact Hamiltonian non-Keplerian orbit integration
    exact_orbits = {
        "solar_0p1629": run_exact_nonkeplerian_orbits(resp, s40.SOLAR),
        "quadrature_0p45": run_exact_nonkeplerian_orbits(resp, 0.45),
    }

    # 5. Reference-independent environmental controls (strat50k & 6-ch RVS/FLAME)
    ids = set(zip(c.dr3_source_id1, c.dr3_source_id2))
    e, _ = s35.compute_strictly_disjoint_env_channel(ids, s31, s32, tpl, resp, n_boot=50, return_design=True)
    v_e = e.v_tilde_uncorrected.to_numpy()
    x_e = v_e**2 - e.noise_to_vcirc.to_numpy() ** 2
    w_e = e.sampling_weight.to_numpy()
    s_e, z_e = e.sep_AU.to_numpy(), e.abs_z_pc.to_numpy()

    strat_ref_indep = {}
    rng_b = np.random.default_rng(s38.RANDOM_SEED + 410)
    n_boot_strat = 4000
    # Also compute forward-model reference-independent predictions for calibrated quadrature TEP on strat50k
    e_car = s35.compute_strictly_disjoint_env_channel(ids, s31, s32, tpl, resp, n_boot=50, return_design=True)[1]
    u_q_env = s38.u_eff_quadrature(z_e, u_rho_cal, s32)
    rt_env = s31.rstar_au(e_car["m1"] + e_car["m2"])
    env_trace = s40.DrawStats(e_car)
    s35.simulate_full_model(
        e_car, tpl,
        lambda cc, r: np.sqrt(1.0 + 2.0 * resp.y_oriented_screened_vector(r / rt_env, u_q_env)),
        se, ge, n_real=256, seed=s38.RANDOM_SEED + 411, require_rv=False, moments_only=True, trace=env_trace,
    )
    cap_list = [5.0, 2.0, 1.5, 1.25]
    cap_to_s40_idx = {5.0: 0, 2.0: 1, 1.5: 3, 1.25: 4}
    for cap in cap_list:
        rows = {}
        j_cap = cap_to_s40_idx[cap]
        for lo, hi, lbl in [(500, 1000, "0.5-1kAU"), (2000, 4000, "2-4kAU"), (4000, 8000, "4-8kAU"), (8000, 16000, "8-16kAU")]:
            ml = (s_e >= lo) & (s_e < hi) & (z_e < 100) & (v_e < cap)
            mh = (s_e >= lo) & (s_e < hi) & (z_e > 150) & (v_e < cap)
            rl = float(np.sqrt(np.average(x_e[ml], weights=w_e[ml])))
            rh = float(np.sqrt(np.average(x_e[mh], weights=w_e[mh])))
            il = np.flatnonzero(ml)
            ih = np.flatnonzero(mh)
            tl = rng_b.choice(il, (n_boot_strat, len(il)), replace=True)
            th = rng_b.choice(ih, (n_boot_strat, len(ih)), replace=True)
            bl_v2 = np.sum(x_e[tl] * w_e[tl], axis=1) / np.sum(w_e[tl], axis=1)
            bh_v2 = np.sum(x_e[th] * w_e[th], axis=1) / np.sum(w_e[th], axis=1)
            ok = (bl_v2 > 0) & (bh_v2 > 0)
            bdiff = np.sqrt(bh_v2[ok]) - np.sqrt(bl_v2[ok])
            # Forward-model quadrature TEP prediction for this exact bin & cap
            ix_bin = (s_e >= lo) & (s_e < hi)
            pred_lo = float(env_trace.rms(j_cap, ix_bin & (z_e < 100), w_e))
            pred_hi = float(env_trace.rms(j_cap, ix_bin & (z_e > 150), w_e))
            rows[lbl] = dict(
                lo_rms=rl, hi_rms=rh, diff=rh - rl,
                se=float(np.std(bdiff, ddof=1)),
                ci95=[float(np.quantile(bdiff, 0.025)), float(np.quantile(bdiff, 0.975))],
                p_boot_one_sided_le0=float(np.mean(bdiff <= 0.0)),
                tep_quad_pred_diff=pred_hi - pred_lo,
                n_lo=int(ml.sum()), n_hi=int(mh.sum()),
            )
        strat_ref_indep[str(cap)] = rows

    spec_mask = c["mass_flame_spec1"].notna() & c["mass_flame_spec2"].notna()
    c["a0_mean"] = 0.5 * (c["azero_gspphot1"] + c["azero_gspphot2"])

    def env_suite(sub):
        lo_r = sub[sub.abs_z_pc < 100]
        hi_r = sub[sub.abs_z_pc > 150]
        raw_5 = float(np.sqrt((hi_r.vt_any**2 - hi_r.sig_any**2).mean()) - np.sqrt((lo_r.vt_any**2 - lo_r.sig_any**2).mean()))
        lo15, hi15 = lo_r[lo_r.vt_any < 1.5], hi_r[hi_r.vt_any < 1.5]
        raw_15 = float(np.sqrt((hi15.vt_any**2 - hi15.sig_any**2).mean()) - np.sqrt((lo15.vt_any**2 - lo15.sig_any**2).mean()))

        df2 = pd.concat([lo_r.assign(hi_z=0.0), hi_r.assign(hi_z=1.0)], ignore_index=True)
        yx = (df2.vt_any**2 - df2.sig_any**2).to_numpy()
        X = np.column_stack([
            np.ones(len(df2)),
            df2.hi_z.to_numpy(),
            np.log(df2.dist_pc.to_numpy()),
            np.log(df2.mass_total_flame_any.to_numpy()),
            np.log(df2.sep_AU.to_numpy()),
        ])
        beta, se_b = ols_hc3(X, yx)
        rms_m = float(np.sqrt(np.mean(yx)))
        dv, se_dv = float(beta[1] / (2.0 * rms_m)), float(se_b[1] / (2.0 * rms_m))
        t_val = float(beta[1] / se_b[1])
        p_val = float(2.0 * stats.t.sf(abs(t_val), df=len(df2) - X.shape[1]))

        # Continuous ln(rho_b) regression with covariate + dust controls
        ln_rho = np.log(s32.galactic_baryonic_density(sub.abs_z_pc.to_numpy()))
        y_sub = (sub.vt_any**2 - sub.sig_any**2).to_numpy()
        a0_ok = sub.a0_mean.notna().to_numpy()
        Xr_adj = np.column_stack([
            np.ones(len(sub)), ln_rho,
            np.log(sub.dist_pc.to_numpy()),
            np.log(sub.mass_total_flame_any.to_numpy()),
            np.log(sub.sep_AU.to_numpy()),
        ])
        b1, se1 = ols_hc3(Xr_adj, y_sub)
        rms_s = float(np.sqrt(np.mean(y_sub)))
        Xr_dust = np.column_stack([Xr_adj[a0_ok], sub.a0_mean.to_numpy()[a0_ok]])
        b2, se2 = ols_hc3(Xr_dust, y_sub[a0_ok])
        rms_sd = float(np.sqrt(np.mean(y_sub[a0_ok])))

        return dict(
            n_total=int(len(sub)),
            n_lo=int(len(lo_r)),
            n_hi=int(len(hi_r)),
            n_ge1p5_lo=int((lo_r.vt_any >= 1.5).sum()),
            n_ge1p5_hi=int((hi_r.vt_any >= 1.5).sum()),
            raw_diff_cap5=raw_5,
            raw_diff_cap1p5=raw_15,
            cov_adj_ols_dv=dv,
            cov_adj_ols_se=se_dv,
            cov_adj_ols_t=t_val,
            cov_adj_ols_p=p_val,
            cont_lnrho_adj_slope=float(b1[1] / (2.0 * rms_s)),
            cont_lnrho_adj_se=float(se1[1] / (2.0 * rms_s)),
            cont_lnrho_dust_slope=float(b2[1] / (2.0 * rms_sd)),
            cont_lnrho_dust_se=float(se2[1] / (2.0 * rms_sd)),
        )

    env_controls = {
        "strat50k_ref_independent": strat_ref_indep,
        "rvs_spec_180_450_outer": env_suite(c[spec_mask & (c.sep_AU >= 10000) & (c.dist_pc >= 180) & (c.dist_pc <= 450)]),
        "all_flame_180_450_outer": env_suite(c[(c.sep_AU >= 10000) & (c.dist_pc >= 180) & (c.dist_pc <= 450)]),
        "all_flame_all_d_outer": env_suite(c[c.sep_AU >= 10000]),
    }

    # 6. Model comparison AIC & p-value summary from Step 038
    models = d38["joint_15bin_and_9bin_models"]
    table_stats = {}
    base_k = {
        "newton_thermal": 0, "newton_triples_20pct": 0, "mond_efe_standard": 0,
        "mond_efe_rar": 0, "mond_efe_simple": 0, "tep_constant_u0_0p35": 1,
        "tep_3d_galactic_p50": 1, "tep_3d_galactic_p67": 2, "tep_3d_quadrature_oos": 1,
    }
    aic9_min = min(models[m]["chi2_9bin_total"] + 2 * k for m, k in base_k.items())
    aic15_min = min(models[m]["chi2_15bin_2d_total"] + 2 * k for m, k in base_k.items())
    for m, k in base_k.items():
        v = models[m]
        c6, c9, c15 = float(v["chi2_ch1_1d_6bin"]), float(v["chi2_9bin_total"]), float(v["chi2_15bin_2d_total"])
        table_stats[m] = dict(
            k=k,
            chi2_6=c6, p_6=float(stats.chi2.sf(c6, 6 - k)),
            chi2_9=c9, p_9=float(stats.chi2.sf(c9, 9 - k)), dAIC_9=float(c9 + 2 * k - aic9_min),
            chi2_15=c15, p_15=float(stats.chi2.sf(c15, 15 - k)), dAIC_15=float(c15 + 2 * k - aic15_min),
            distance5=float(v["distance5"]),
        )

    payload = dict(
        jensen_domain_verification=jensen_verification,
        pde_transfer_regression=pde_transfer,
        mond_core_comparison=mond_core,
        nonlinear_environmental_averaging=nonlinear_avg,
        exact_nonkeplerian_orbits=exact_orbits,
        environmental_controls=env_controls,
        table_4_10c_model_statistics=table_stats,
    )
    out_file = out_dir / "step_041_closure_and_orbital_audit.json"
    out_file.write_text(json.dumps(payload, indent=2))
    print(f"✓ Saved {out_file}")
    print(json.dumps({
        "jensen_domain_verification": jensen_verification,
        "nonlinear_avg_scores": {k: dict(rms=round(v["rms_ratio"], 3), core=round(v["core_lt1p5_ratio"], 3), med=round(v["median_ratio"], 3), chi2_6=round(v["chi2_6bin_gn"], 2), dist5=round(v["distance5"], 2)) for k, v in nonlinear_avg.items()},
        "strat_4_8_and_8_16": {
            cap: {b: dict(diff=round(v["diff"], 3), se=round(v["se"], 3), pred=round(v["tep_quad_pred_diff"], 3)) for b, v in rows.items() if b in ("4-8kAU", "8-16kAU")}
            for cap, rows in strat_ref_indep.items()
        },
    }, indent=2))


if __name__ == "__main__":
    main()
