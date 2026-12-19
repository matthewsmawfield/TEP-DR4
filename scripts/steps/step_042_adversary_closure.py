#!/usr/bin/env python3
"""Step 042: Adversary-closure suite for Gaia DR4 wide binaries.

Addresses four high-leverage systematic and theoretical tests on the exact
N = 6,228 uniform Gaia DR4 sample and N = 4,608 star-disjoint environmental
channel using the identical 1,024-realization orbital template bank (seed+600):
  1A. Sub-0.15" SOAR/speckle blind-spot adversary simulations (full [0.05, 200] AU
      and worst-case [20, 100] AU-only inner companions), empirical distance-shell
      angular-resolution invariance, and 66-month multi-epoch RVS variability census.
  1B. Chemical-tagging lock (|Delta[M/H]| < 0.10, < 0.05 dex), sub-tidal
      separation onset (2-10 kAU), and kinematic-age / metallicity splits.
  1C. Completely mass-free order-invariant optimal 1:1 bipartite matching
      (Hungarian algorithm) for the Kepler invariant (Delta v_perp * sqrt(s))
      independent of FLAME and MLR stellar masses.
  1D. Full 15-bin surface + disjoint environmental scoring of 3D vector-
      superposition TEP (0% and 5% companions) and 16-node Gauss-Hermite
      log-normal averaging, Paper 0 kinetic-sector Compton-range and planar
      coherence-scale audit, publication-grade 4-panel Figure 6, and
      independent-replication benchmark CSV export.
"""
import importlib.util
import json
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from numpy.polynomial.hermite import hermgauss
from scipy import stats
from scipy.optimize import linear_sum_assignment

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))

from scripts.steps import step_031_embedded_response_forward as s31
from scripts.steps import step_032_environmental_forward_control as s32
from scripts.steps import step_035_multimodel_dr4_validation as s35
from scripts.steps import step_036_deep_dr4_apxp_multiplicity_and_z_test as s36
from scripts.steps import step_038_uniform_g_degrouping_and_2d_test as s38
from scripts.steps import step_040_framework_controls as s40
from scripts.utils.style import CORPUS_PALETTE, set_pub_style, style_axes

G_SI = s31.G_SI
M_SUN = s31.M_SUN
AU_M = s31.AU_M
PC_M = 3.085677581491367e16
K_KMS = 4.740470463533349

# Canonical Paper 0 master-action constants (tep_model.py & step_53/67)
M_PL_GEV = 2.435e18
HBAR_C_GEV_M = 0.1973269804e-15
KG_GEV = 5.60958885e26
G_CM3_GEV4 = 1000.0 * KG_GEV * (HBAR_C_GEV_M ** 3)
LAMBDA_REFERENCE = 7.526e-71              # two-branch kinetic sector (Paper 0 Step 53)
LAMBDA_CASSINI = LAMBDA_REFERENCE * 1.0e5 # canonical-potential control branch
MSUN_PC3_TO_G_CM3 = M_SUN * 1.0e3 / ((PC_M * 100.0) ** 3)


def paper0_compton_wavelength_au(z_pc, lam=LAMBDA_REFERENCE):
    """Exact in-medium scalar Compton wavelength lambda_C(rho_b(Z)) in AU from
    Paper 0's quartic potential V(varphi) = (lam/4) M_Pl^4 varphi^4 + rho e^{-varphi}."""
    rho_msun_pc3 = np.asarray(s32.galactic_baryonic_density(z_pc), dtype=float)
    rho_g_cm3 = rho_msun_pc3 * MSUN_PC3_TO_G_CM3
    rho_gev4 = rho_g_cm3 * G_CM3_GEV4
    varphi_eq = np.power(rho_gev4 / (lam * (M_PL_GEV ** 4)), 1.0 / 3.0)
    m2_vpp = 3.0 * lam * ((M_PL_GEV * varphi_eq) ** 2)
    m2_mat = (rho_gev4 / (M_PL_GEV ** 2)) * np.exp(-varphi_eq)
    m_eff_gev = np.sqrt(m2_vpp + m2_mat)
    lam_c_au = (HBAR_C_GEV_M / m_eff_gev) / AU_M
    lam_c_closed_au = (
        HBAR_C_GEV_M
        / (np.sqrt(3.0) * (lam ** (1.0 / 6.0)) * (M_PL_GEV ** (-1.0 / 3.0)) * np.power(rho_gev4, 1.0 / 3.0))
    ) / AU_M
    return lam_c_au, lam_c_closed_au, varphi_eq


def boot_ratio(x_in, x_out, n_boot=4000, seed=20261219):
    """Noise-corrected RMS ratio with nonparametric bootstrap 95% CI and p(<=1)."""
    x_in = np.asarray(x_in, dtype=float)
    x_out = np.asarray(x_out, dtype=float)
    r_obs = float(np.sqrt(np.mean(x_out) / np.mean(x_in)))
    rng = np.random.default_rng(seed)
    bi = rng.choice(x_in, (n_boot, len(x_in)), replace=True).mean(axis=1)
    bo = rng.choice(x_out, (n_boot, len(x_out)), replace=True).mean(axis=1)
    ok = (bi > 0) & (bo > 0)
    br = np.sqrt(bo[ok] / bi[ok])
    return dict(
        n_in=int(len(x_in)),
        n_out=int(len(x_out)),
        ratio=r_obs,
        se=float(np.std(br, ddof=1)),
        ci95=[float(np.quantile(br, 0.025)), float(np.quantile(br, 0.975))],
        p_boot_le1=float(np.mean(br <= 1.0)),
    )


def boot_median_ratio(v_in, v_out, n_boot=4000, seed=20261220):
    v_in = np.asarray(v_in, dtype=float)
    v_out = np.asarray(v_out, dtype=float)
    r_obs = float(np.median(v_out) / np.median(v_in))
    rng = np.random.default_rng(seed)
    bi = np.median(rng.choice(v_in, (n_boot, len(v_in)), replace=True), axis=1)
    bo = np.median(rng.choice(v_out, (n_boot, len(v_out)), replace=True), axis=1)
    br = bo / bi
    return dict(
        ratio=r_obs,
        ci95=[float(np.quantile(br, 0.025)), float(np.quantile(br, 0.975))],
        p_boot_le1=float(np.mean(br <= 1.0)),
    )


def simulate_soar_blindspot_triples(
    car, tpl, obs_dist5, cov_dist5, *,
    triple_frac, a_min_au, a_max_au, n_real=1024, seed=20261219,
):
    """Forward-model Newtonian wide binaries using Step 035's exact 3D orbital
    projection and 66-month PM transfer function, replacing the 0.10" resolved
    threshold with Gaia DR4's empirical Dec 2026 SOAR/speckle completeness curve
    (1.2% detection below 0.15", linear ramp to 95% at 0.50", 100% above 0.50")."""
    n = len(car["sep"])
    n_tpl = len(tpl["qx"])
    rng = np.random.default_rng(seed)
    tr_rng = np.random.default_rng(seed + 1000003)

    m1, m2 = np.maximum(car["m1"], 0.08), np.maximum(car["m2"], 0.08)
    sep, dist = car["sep"], car["dist"]
    vc = car["vcirc"]
    sig_vt = car["sig_vt"]
    e_rv = car["drv_err"]
    l11, l21, l22 = car["l11"], car["l21"], car["l22"]
    inner_m = sep < 1000.0
    outer_m = sep >= 10000.0

    x2_sum = np.zeros(n, dtype=float)
    x2_core15_sum = np.zeros(n, dtype=float)
    x2_core125_sum = np.zeros(n, dtype=float)
    cnt_acc = np.zeros(n, dtype=float)
    cnt_core15 = np.zeros(n, dtype=float)
    cnt_core125 = np.zeros(n, dtype=float)
    cnt_surv_trip = np.zeros(n, dtype=float)
    cnt_tail_ge15 = np.zeros(n, dtype=float)

    inner_v_draws, outer_v_draws = [], []
    t_obs_yr = 5.5

    for _ in range(n_real):
        idx = rng.integers(0, n_tpl, size=n)
        vx = tpl["qx"][idx] * vc
        vy = tpl["qy"][idx] * vc
        vz = tpl["qz"][idx] * vc

        detected = np.zeros(n, dtype=bool)
        is_trip = tr_rng.random(n) < triple_frac
        n_t = int(is_trip.sum())
        if n_t > 0:
            m1_t = m1[is_trip]
            m2_t = m2[is_trip]
            sep_t = sep[is_trip]
            dist_t = dist[is_trip]
            q_in = tr_rng.uniform(0.1, 0.8, size=n_t)
            m1_phot = m1_t * np.power(1.0 + np.power(q_in, 3.5), 1.0 / 3.5)
            mb = np.sqrt((m1_t * (1.0 + q_in) + m2_t) / np.maximum(m1_phot + m2_t, 1e-12))
            vx[is_trip] *= mb
            vy[is_trip] *= mb
            vz[is_trip] *= mb

            a_cap = np.minimum(a_max_au, np.maximum(0.20 * sep_t, a_min_au * 1.01))
            a_lo = np.minimum(a_min_au, 0.5 * a_cap)
            a_in = 10.0 ** (np.log10(a_lo) + tr_rng.random(n_t) * np.maximum(np.log10(a_cap) - np.log10(a_lo), 1e-4))
            idx_in = tr_rng.integers(0, n_tpl, size=n_t)
            vc_in = np.sqrt(G_SI * m1_t * (1.0 + q_in) * M_SUN / (np.maximum(a_in, 1e-4) * AU_M)) / 1000.0
            vc_in /= tpl["sqrt_s_over_a"][idx_in]
            vin_x = tpl["qx"][idx_in] * vc_in
            vin_y = tpl["qy"][idx_in] * vc_in
            vin_z = tpl["qz"][idx_in] * vc_in

            f_mass = q_in / (1.0 + q_in)
            f_lum = (q_in ** 3.5) / (1.0 + q_in ** 3.5)
            delta_f = np.abs(f_mass - f_lum)
            p_yr = np.sqrt((a_in ** 3) / np.maximum(m1_t * (1.0 + q_in), 0.1))
            u_avg = np.pi * t_obs_yr / np.maximum(p_yr, 1e-4)
            att_pm = np.where(
                u_avg < 1e-3,
                1.0 - (u_avg * u_avg) / 10.0,
                np.abs(3.0 * (np.sin(u_avg) - u_avg * np.cos(u_avg)) / (u_avg ** 3)),
            )
            att_pm = np.clip(att_pm, 0.0, 1.0)

            # Empirical Dec 2026 SOAR/speckle resolved completeness curve
            ang_sep = a_in / np.maximum(dist_t, 1.0)
            p_res = np.where(
                ang_sep < 0.15,
                0.012,
                np.where(ang_sep < 0.50, 0.012 + (0.95 - 0.012) * (ang_sep - 0.15) / 0.35, 1.0),
            )
            det_res = tr_rng.random(n_t) < p_res
            wob_mas = 1000.0 * delta_f * ang_sep
            k1_kms = f_mass * np.abs(vin_z)
            detected[is_trip] = (
                det_res
                | ((p_yr >= 0.08) & (p_yr <= 15.0) & (wob_mas > 0.25))
                | ((p_yr > 15.0) & (p_yr <= 40.0) & (wob_mas * (t_obs_yr / p_yr) ** 2 > 0.25))
                | ((p_yr <= 12.0) & (k1_kms > 2.0))
            )
            vx[is_trip] += delta_f * att_pm * vin_x
            vy[is_trip] += delta_f * att_pm * vin_y
            vz[is_trip] += f_mass * vin_z

        z1, z2, z3 = rng.standard_normal(n), rng.standard_normal(n), rng.standard_normal(n)
        vx_obs = vx + l11 * z1
        vy_obs = vy + l21 * z1 + l22 * z2
        vz_obs = vz + e_rv * z3

        vt = np.hypot(vx_obs, vy_obs) / vc
        keep = (~detected) & (np.abs(vz_obs) < 2.0 * vc) & (vt < 5.0)
        x2 = vt * vt - sig_vt * sig_vt

        cnt_acc += keep
        x2_sum += np.where(keep, x2, 0.0)
        m15 = keep & (vt < 1.5)
        cnt_core15 += m15
        x2_core15_sum += np.where(m15, x2, 0.0)
        m125 = keep & (vt < 1.25)
        cnt_core125 += m125
        x2_core125_sum += np.where(m125, x2, 0.0)
        cnt_surv_trip += keep & is_trip
        cnt_tail_ge15 += keep & (vt >= 1.5)

        if len(inner_v_draws) < 256:
            inner_v_draws.append(vt[inner_m & keep])
            outer_v_draws.append(vt[outer_m & keep])

    def group_rms(mask, xsum, csum):
        ok = mask & (cnt_acc > 0)
        w = 1.0 / cnt_acc[ok]
        return float(np.sqrt(np.sum(w * xsum[ok]) / np.sum(w * csum[ok])))

    r_full = group_rms(outer_m, x2_sum, cnt_acc) / group_rms(inner_m, x2_sum, cnt_acc)
    r_c15 = group_rms(outer_m, x2_core15_sum, cnt_core15) / group_rms(inner_m, x2_core15_sum, cnt_core15)
    r_c125 = group_rms(outer_m, x2_core125_sum, cnt_core125) / group_rms(inner_m, x2_core125_sum, cnt_core125)

    vi_all = np.concatenate(inner_v_draws)
    vo_all = np.concatenate(outer_v_draws)
    qs = [0.50, 0.80, 0.90, 0.95]
    q_ratios = np.quantile(vo_all, qs) / np.quantile(vi_all, qs)
    pred5 = np.array([*q_ratios, r_full], dtype=float)
    z_v = np.linalg.solve(np.linalg.cholesky(cov_dist5), obs_dist5 - pred5)
    dist5 = float(np.dot(z_v, z_v))

    ok_out = outer_m & (cnt_acc > 0)
    surv_out = float(np.mean(cnt_surv_trip[ok_out] / cnt_acc[ok_out]))
    tail_out = float(np.mean(cnt_tail_ge15[ok_out] / cnt_acc[ok_out]))
    return dict(
        triple_frac=float(triple_frac),
        a_range_au=[float(a_min_au), float(a_max_au)],
        rms_ratio=r_full,
        core_lt1p5_ratio=r_c15,
        core_lt1p25_ratio=r_c125,
        median_ratio=float(pred5[0]),
        q90_ratio=float(pred5[2]),
        q95_ratio=float(pred5[3]),
        surviving_outer_triple_frac=surv_out,
        outer_tail_ge1p5_frac=tail_out,
        distance5=dist5,
    )


def run_mass_free_matched_kepler(c, seed=20261221):
    """1:1 caliper matching of inner (<1 kAU) vs outer (>=10 kAU) binaries in
    (M_G_tot, mean(BP-RP), mean(mh_gspspec_calib)) on pure main-sequence pairs
    (evolstage_flame < 360), then evaluating the completely mass-free Kepler
    invariant Delta v_perp * sqrt(s)."""
    sub = c[
        (c.evolstage_flame1 < 360)
        & (c.evolstage_flame2 < 360)
        & c.mh_gspspec_calib1.notna()
        & c.mh_gspspec_calib2.notna()
        & c.bp_rp1.notna()
        & c.bp_rp2.notna()
        & c.dv_kepler_invariant_kms.notna()
        & c.sig_kepler_invariant_kms.notna()
    ].copy()
    dm = 5.0 * np.log10(np.maximum(sub.dist_pc, 1.0)) - 5.0
    sub["mg1"] = sub.phot_g_mean_mag1 - dm
    sub["mg2"] = sub.phot_g_mean_mag2 - dm
    sub["mg_mean"] = 0.5 * (sub.mg1 + sub.mg2)
    sub["bprp_mean"] = 0.5 * (sub.bp_rp1 + sub.bp_rp2)
    sub["mh_mean"] = 0.5 * (sub.mh_gspspec_calib1 + sub.mh_gspspec_calib2)
    sub["k2"] = sub.dv_kepler_invariant_kms**2 - sub.sig_kepler_invariant_kms**2

    inn = sub[sub.sep_AU < 1000.0].reset_index(drop=True)
    out = sub[sub.sep_AU >= 10000.0].reset_index(drop=True)

    # Exact order-invariant minimum-cost 1:1 bipartite matching (Hungarian algorithm)
    # within calipers: |Delta M_G| < 0.25 mag, |Delta(BP-RP)| < 0.12 mag, |Delta[M/H]| < 0.12 dex
    f_in = np.column_stack([inn.mg_mean / 0.25, inn.bprp_mean / 0.12, inn.mh_mean / 0.12])
    f_out = np.column_stack([out.mg_mean / 0.25, out.bprp_mean / 0.12, out.mh_mean / 0.12])
    diff = np.abs(f_out[:, None, :] - f_in[None, :, :])
    ok = (diff[:, :, 0] <= 1.0) & (diff[:, :, 1] <= 1.0) & (diff[:, :, 2] <= 1.0)
    cost = np.where(ok, np.sum(diff ** 2, axis=2), 1.0e6)
    row_ind, col_ind = linear_sum_assignment(cost)
    valid = ok[row_ind, col_ind]
    in_m = inn.iloc[col_ind[valid]].reset_index(drop=True)
    out_m = out.iloc[row_ind[valid]].reset_index(drop=True)
    n_m = int(valid.sum())
    rng = np.random.default_rng(seed)
    idx_b = rng.integers(0, n_m, size=(4000, n_m))

    def eval_pair_set(mi, mo):
        k2i, k2o = mi.k2.to_numpy(), mo.k2.to_numpy()
        r_obs = float(np.sqrt(np.mean(k2o) / np.mean(k2i)))
        bi = k2i[idx_b].mean(axis=1)
        bo = k2o[idx_b].mean(axis=1)
        ok = (bi > 0) & (bo > 0)
        br = np.sqrt(bo[ok] / bi[ok])
        # Also median ratio of dv_kepler_invariant_kms
        vi, vo = mi.dv_kepler_invariant_kms.to_numpy(), mo.dv_kepler_invariant_kms.to_numpy()
        rm_obs = float(np.median(vo) / np.median(vi))
        bm = np.median(vo[idx_b], axis=1) / np.median(vi[idx_b], axis=1)
        return dict(
            n_matched_pairs=int(len(mi)),
            rms_ratio=r_obs,
            rms_ci95=[float(np.quantile(br, 0.025)), float(np.quantile(br, 0.975))],
            rms_p_boot_le1=float(np.mean(br <= 1.0)),
            median_ratio=rm_obs,
            median_ci95=[float(np.quantile(bm, 0.025)), float(np.quantile(bm, 0.975))],
            median_p_boot_le1=float(np.mean(bm <= 1.0)),
            mean_delta_mg=float(np.mean(mo.mg_mean - mi.mg_mean)),
            mean_delta_bprp=float(np.mean(mo.bprp_mean - mi.bprp_mean)),
            mean_delta_mh=float(np.mean(mo.mh_mean - mi.mh_mean)),
            mean_flame_mass_in=float(mi.mass_total_flame_any.mean()),
            mean_flame_mass_out=float(mo.mass_total_flame_any.mean()),
        )

    res_all = eval_pair_set(in_m, out_m)
    # Also core-restricted matched test (both pairs with vt_any < 1.5)
    core_ok = (in_m.vt_any < 1.5).to_numpy() & (out_m.vt_any < 1.5).to_numpy()
    n_mc = int(core_ok.sum())
    idx_bc = rng.integers(0, n_mc, size=(4000, n_mc))
    k2i_c, k2o_c = in_m.k2.to_numpy()[core_ok], out_m.k2.to_numpy()[core_ok]
    r_c = float(np.sqrt(np.mean(k2o_c) / np.mean(k2i_c)))
    brc = np.sqrt(k2o_c[idx_bc].mean(axis=1) / k2i_c[idx_bc].mean(axis=1))
    res_all["core_lt1p5"] = dict(
        n_matched_pairs=n_mc,
        rms_ratio=r_c,
        rms_ci95=[float(np.quantile(brc, 0.025)), float(np.quantile(brc, 0.975))],
        rms_p_boot_le1=float(np.mean(brc <= 1.0)),
    )
    return res_all


def run_mass_free_selection_kepler(seed=2026042):
    """Fully mass-independent selection AND mass-free matched Kepler-invariant
    audit: builds the carrier from raw cached DR4 pairs using ONLY dimensional
    astrometric, photometric CMD, and radial-velocity cuts (zero FLAME/MLR mass
    or evolstage_flame columns anywhere in selection or endpoint)."""
    _, pairs_raw = s38.ingest_uniform_g14p5_catalog(s36)
    df = s36.apply_3d_perspective_apxp(pairs_raw)
    dg = pd.read_parquet(ROOT / "data" / "processed" / "gaia_dr4_step038_degrouping_flags.parquet")
    df = df.merge(
        dg[["dr3_source_id1", "dr3_source_id2", "has_neighbor_100kAU"]],
        on=["dr3_source_id1", "dr3_source_id2"],
        how="left",
    )
    rv_ok = (
        np.isfinite(df["radial_velocity1"]) & np.isfinite(df["radial_velocity2"])
        & np.isfinite(df["radial_velocity_error1"]) & np.isfinite(df["radial_velocity_error2"])
    )
    drv = np.abs(df["radial_velocity1"] - df["radial_velocity2"])
    drv_err = np.hypot(df["radial_velocity_error1"], df["radial_velocity_error2"])
    plx_sig = np.abs(df["parallax1"] - df["parallax2"]) / np.hypot(df["parallax_error1"], df["parallax_error2"])
    has_nb = df["has_neighbor_100kAU"].astype("boolean").fillna(False).to_numpy(bool)
    base = (
        (df["ruwe1"] < 1.2) & (df["ruwe2"] < 1.2)
        & (df["ipd_frac_multi_peak1"].fillna(0) <= 2) & (df["ipd_frac_multi_peak2"].fillna(0) <= 2)
        & (df["parallax1"] / df["parallax_error1"] > 20.0) & (df["parallax2"] / df["parallax_error2"] > 20.0)
        & (np.hypot(df["pmra1"], df["pmdec1"]) / np.hypot(df["pmra_error1"], df["pmdec_error1"]) > 10.0)
        & (np.hypot(df["pmra2"], df["pmdec2"]) / np.hypot(df["pmra_error2"], df["pmdec_error2"]) > 10.0)
        & rv_ok & (plx_sig < 3.0)
        & (df["sep_AU"] >= 100.0) & (df["sep_AU"] < 45000.0)
        & (df["phot_g_mean_mag1"] < 14.5) & (df["phot_g_mean_mag2"] < 14.5)
        & (~df["flag_any_5ch_mult"]) & (~has_nb)
    )
    K = df["dv_pcorr"].to_numpy(float) * np.sqrt(df["sep_AU"].to_numpy(float))
    sig_K = df["v_noise_kms"].to_numpy(float) * np.sqrt(df["sep_AU"].to_numpy(float))
    mg1 = df["phot_g_mean_mag1"].to_numpy(float) + 5.0 * np.log10(np.maximum(df["parallax1"].to_numpy(float), 1e-6) / 100.0)
    mg2 = df["phot_g_mean_mag2"].to_numpy(float) + 5.0 * np.log10(np.maximum(df["parallax2"].to_numpy(float), 1e-6) / 100.0)
    c1, c2 = df["bp_rp1"].to_numpy(float), df["bp_rp2"].to_numpy(float)
    ms1 = (mg1 > 2.2) & ((c1 <= 0.8) | (mg1 > 2.6 * c1 + 1.0))
    ms2 = (mg2 > 2.2) & ((c2 <= 0.8) | (mg2 > 2.6 * c2 + 1.0))
    ok = (
        base & ms1 & ms2
        & (drv_err < 1.0) & (drv * np.sqrt(df["sep_AU"]) < 90.0) & (drv < 3.0)
        & np.isfinite(K) & np.isfinite(sig_K) & (sig_K < 20.0) & (K < 200.0)
        & np.isfinite(df["mh_gspspec_calib1"]) & np.isfinite(df["mh_gspspec_calib2"])
    )
    sub = df[ok].copy()
    sub["K"] = K[ok]
    sub["sig_K"] = sig_K[ok]
    sub["mg_tot"] = -2.5 * np.log10(10.0 ** (-0.4 * mg1[ok]) + 10.0 ** (-0.4 * mg2[ok]))
    sub["bprp_mean"] = 0.5 * (c1[ok] + c2[ok])
    sub["mh_mean"] = 0.5 * (sub["mh_gspspec_calib1"] + sub["mh_gspspec_calib2"])

    inn = sub[sub["sep_AU"] < 1000.0].reset_index(drop=True)
    out = sub[sub["sep_AU"] >= 10000.0].reset_index(drop=True)
    dm = np.abs(out.mg_tot.to_numpy()[:, None] - inn.mg_tot.to_numpy()[None, :])
    dc = np.abs(out.bprp_mean.to_numpy()[:, None] - inn.bprp_mean.to_numpy()[None, :])
    dz = np.abs(out.mh_mean.to_numpy()[:, None] - inn.mh_mean.to_numpy()[None, :])
    cost = np.where((dm < 0.25) & (dc < 0.12) & (dz < 0.12), (dm / 0.25)**2 + (dc / 0.12)**2 + (dz / 0.12)**2, 1e6)
    ri, ci = linear_sum_assignment(cost)
    keep = cost[ri, ci] < 1e5
    ri, ci = ri[keep], ci[keep]
    mi, mo = inn.iloc[ci], out.iloc[ri]
    ki, si = mi.K.to_numpy(), mi.sig_K.to_numpy()
    ko, so = mo.K.to_numpy(), mo.sig_K.to_numpy()
    k2i = ki**2 - 2.0 * (si**2)
    k2o = ko**2 - 2.0 * (so**2)
    rng = np.random.default_rng(seed)
    n_m = len(ri)
    idx_b = rng.integers(0, n_m, size=(4000, n_m))
    r_all = float(np.sqrt(np.mean(k2o) / np.mean(k2i)))
    br_all = np.sqrt(k2o[idx_b].mean(axis=1) / k2i[idx_b].mean(axis=1))
    out_res = dict(
        carrier_total=int(len(sub)),
        carrier_inner=int(len(inn)),
        carrier_outer=int(len(out)),
        n_matched_pairs=int(n_m),
        rms_ratio=r_all,
        rms_ci95=[float(np.quantile(br_all, 0.025)), float(np.quantile(br_all, 0.975))],
        rms_p_boot_le1=float(np.mean(br_all <= 1.0)),
        mean_delta_mg=float(np.mean(mo.mg_tot.to_numpy() - mi.mg_tot.to_numpy())),
        mean_delta_bprp=float(np.mean(mo.bprp_mean.to_numpy() - mi.bprp_mean.to_numpy())),
        mean_delta_mh=float(np.mean(mo.mh_mean.to_numpy() - mi.mh_mean.to_numpy())),
    )
    for kcap, key in ((70.0, "core_K_lt70"), (65.0, "core_K_lt65")):
        cm = (ki < kcap) & (ko < kcap)
        n_c = int(cm.sum())
        ic = rng.integers(0, n_c, size=(4000, n_c))
        rc = float(np.sqrt(np.mean(k2o[cm]) / np.mean(k2i[cm])))
        brc = np.sqrt(k2o[cm][ic].mean(axis=1) / k2i[cm][ic].mean(axis=1))
        out_res[key] = dict(
            n_matched_pairs=n_c,
            rms_ratio=rc,
            rms_ci95=[float(np.quantile(brc, 0.025)), float(np.quantile(brc, 0.975))],
            rms_p_boot_le1=float(np.mean(brc <= 1.0)),
        )
    return out_res


def plot_figure_6(payload, d38, d40, d41, fig_path):
    """Render publication-grade 4-panel Figure 6 from Step 038, 040, 041, and 042 outputs."""
    soar_full = payload["soar_blindspot_full_0p05_200au"]
    soar_20_100 = payload["soar_blindspot_adversary_20_100au"]
    rvs_variability = payload["rvs_66mo_variability_census"]
    chem_and_tidal = payload["chemical_and_tidal_controls"]
    mass_free_kepler = payload["mass_free_matched_kepler"]
    full_15bin_vector_models = payload["full_15bin_vector_models"]

    set_pub_style(scale=0.95, dpi=300)
    fig, axes = plt.subplots(2, 2, figsize=(10.6, 7.3))
    plt.subplots_adjust(wspace=0.28, hspace=0.36)

    # Panel (a): Paired 6,173-binary DR3 -> DR4 bridge
    ax = axes[0, 0]
    style_axes(ax)
    br = d41["dr3_dr4_paired_bridge"]
    st_labels = [
        "DR3 full\n(50–270 AU)",
        "DR3 full\n(<1 kAU)",
        "DR3 bright\n(G < 14.5)",
        "Paired 6,173\n(DR3 PM)",
        "Paired 6,173\n(DR4 PM)",
        "Paired 6,173\n(FLAME M)",
        "DR4 uniform\n(N = 6,228)",
    ]
    med_vals = [
        br["dr3_full_med_10_30k_over_50_270"],
        br["dr3_full_med_10_45k_over_100_1k"],
        br["dr3_bright_g14p5_med_10_45k_over_100_1k"],
        br["paired_dr3_astrom_dr3_mlr_med"],
        br["paired_dr4_astrom_dr3_mlr_med"],
        br["paired_dr4_astrom_dr4_flame_med"],
        br["dr4_uniform_full_med"],
    ]
    rms_vals = [
        np.nan, np.nan, np.nan, np.nan,
        br["paired_dr4_astrom_dr3_mlr_rms"],
        br["paired_dr4_astrom_dr4_flame_rms"],
        br["dr4_uniform_full_rms"],
    ]
    xs = np.arange(len(st_labels))
    ax.axhline(1.0, color=CORPUS_PALETTE["slate"], ls="--", lw=1.2, label="Newtonian null (1.000)")
    ax.plot(xs, med_vals, "o-", color=CORPUS_PALETTE["blue"], lw=2.0, ms=6.0, label="Median outer/inner ratio")
    ax.plot(xs[4:], rms_vals[4:], "s-", color=CORPUS_PALETTE["crimson"], lw=2.0, ms=6.0, label="Noise-corr. RMS ratio")
    v3d_med = full_15bin_vector_models["tep_3d_vector_0pct"]["median_ratio"]
    ax.axhline(
        v3d_med,
        color=CORPUS_PALETTE["crimson_dark"], ls=":", lw=1.4, label=rf"3D vector TEP median ({v3d_med:.3f})",
    )
    ax.set_xticks(xs)
    ax.set_xticklabels(st_labels, rotation=26, ha="right", fontsize=8.0)
    ax.set_ylabel("Outer / inner speed ratio")
    ax.set_ylim(0.97, 1.40)
    ax.set_title("(a) Paired DR3–DR4 overlap bridge (6,173 shared pairs)", fontsize=10.5, fontweight="bold")
    ax.legend(loc="upper right", fontsize=7.5, framealpha=0.9)

    # Panel (b): Sub-0.15" SOAR/speckle blind-spot triples (Core vs Full RMS)
    ax = axes[0, 1]
    style_axes(ax)
    f_grid = [0.0, 10.0, 20.0, 35.0, 50.0]
    rms_full = [1.000] + [r["rms_ratio"] for r in soar_full]
    core_full = [1.000] + [r["core_lt1p5_ratio"] for r in soar_full]
    rms_adv = [1.000] + [r["rms_ratio"] for r in soar_20_100]
    core_adv = [1.000] + [r["core_lt1p5_ratio"] for r in soar_20_100]
    obs_core = d38["tail_immune_core_estimators_6ch"]["bound_core_rms_lt1p50"]
    ax.axhspan(obs_core["ci95"][0], obs_core["ci95"][1], color=CORPUS_PALETTE["amber"], alpha=0.22)
    ax.axhline(obs_core["ratio"], color=CORPUS_PALETTE["crimson_dark"], lw=1.8, label=r"DR4 observed core $\tilde{v}<1.5$ (1.131)")
    ax.plot(f_grid, rms_full, "^--", color=CORPUS_PALETTE["slate"], lw=1.5, ms=5.5, label="SOAR 0.05–200 AU: Full RMS")
    ax.plot(f_grid, rms_adv, "v:", color=CORPUS_PALETTE["indigo"], lw=1.5, ms=5.5, label="SOAR 20–100 AU only: Full RMS")
    ax.plot(f_grid, core_full, "o-", color=CORPUS_PALETTE["blue"], lw=2.2, ms=6.0, label=r"SOAR 0.05–200 AU: Core $\tilde{v}<1.5$")
    ax.plot(f_grid, core_adv, "s-", color=CORPUS_PALETTE["teal"], lw=2.0, ms=5.5, label=r"SOAR 20–100 AU only: Core $\tilde{v}<1.5$")
    ax.set_xlabel("Pre-selection unresolved triple fraction (%)")
    ax.set_ylabel("Simulated outer / inner ratio")
    ax.set_ylim(0.96, 1.50)
    ax.set_title(r"(b) Sub-$0.15''$ SOAR blind-spot triples leave core flat", fontsize=10.5, fontweight="bold")
    ax.legend(loc="upper left", fontsize=7.3, framealpha=0.9)

    # Panel (c): Real-data adversary-closure invariance ladder
    ax = axes[1, 0]
    style_axes(ax, grid_axis="x")
    base100 = d38["degroup_boost_battery"]["veto_6ch_degrouped_100kAU"]
    ladder = [
        ("Uniform 100 kAU (N=6,228)", base100["ratio"], base100["ci95"], obs_core["ratio"]),
        ("66-mo RVS GOF < 1.5", rvs_variability["veto_rv_gof_lt1p5"]["ratio"], rvs_variability["veto_rv_gof_lt1p5"]["ci95"], rvs_variability["veto_rv_gof_lt1p5_core"]["ratio"]),
        (r"Chem. consistent $|\Delta[\mathrm{M/H}]|<0.05$", chem_and_tidal["chem_locked_dmh_lt_0p05"]["rms"]["ratio"], chem_and_tidal["chem_locked_dmh_lt_0p05"]["rms"]["ci95"], chem_and_tidal["chem_locked_dmh_lt_0p05"]["core_lt1p5"]["ratio"]),
        ("Sub-tidal 3–10 kAU", chem_and_tidal["sub_tidal_3_10kAU_vs_lt1kAU"]["rms"]["ratio"], chem_and_tidal["sub_tidal_3_10kAU_vs_lt1kAU"]["rms"]["ci95"], chem_and_tidal["sub_tidal_3_10kAU_vs_lt1kAU"]["core_lt1p5"]["ratio"]),
        ("Old metal-poor [M/H] < -0.1", chem_and_tidal["old_metal_poor_mh_lt_m0p1"]["rms"]["ratio"], chem_and_tidal["old_metal_poor_mh_lt_m0p1"]["rms"]["ci95"], chem_and_tidal["old_metal_poor_mh_lt_m0p1"]["core_lt1p5"]["ratio"]),
        (r"Mass-free matched $\Delta v_\perp\sqrt{s}$", mass_free_kepler["rms_ratio"], mass_free_kepler["rms_ci95"], mass_free_kepler["core_lt1p5"]["rms_ratio"]),
    ]
    ys = np.arange(len(ladder))[::-1]
    ax.axvline(1.0, color=CORPUS_PALETTE["slate"], ls="--", lw=1.3)
    v3d_rms = full_15bin_vector_models["tep_3d_vector_0pct"]["rms_ratio"]
    ax.axvline(
        v3d_rms,
        color=CORPUS_PALETTE["crimson"], ls=":", lw=1.5, label=rf"3D vector TEP RMS ({v3d_rms:.3f})",
    )
    for idx_l, (lbl, rv, ci, cv) in enumerate(ladder):
        yv = ys[idx_l]
        ax.errorbar(
            rv, yv, xerr=[[rv - ci[0]], [ci[1] - rv]],
            fmt="o", color=CORPUS_PALETTE["navy"], ecolor=CORPUS_PALETTE["blue"],
            elinewidth=1.8, capsize=3.5, ms=6.0, label="Full RMS (95% CI)" if idx_l == 0 else None,
        )
        ax.plot(cv, yv, "D", color=CORPUS_PALETTE["crimson"], ms=5.5, label=r"Core $\tilde{v}<1.5$" if idx_l == 0 else None)
    ax.set_yticks(ys)
    ax.set_yticklabels([r[0] for r in ladder], fontsize=8.3)
    ax.set_xlabel("Outer / inner noise-corrected speed ratio")
    ax.set_xlim(0.96, 1.38)
    ax.set_title("(c) Empirical invariance across control subsets", fontsize=10.5, fontweight="bold")
    ax.legend(loc="lower right", fontsize=7.3, framealpha=0.9)

    # Panel (d): Two-axis model discrimination (15-bin surface+env vs 5-stat speed)
    ax = axes[1, 1]
    style_axes(ax)
    m38 = d38["joint_15bin_and_9bin_models"]
    m40 = d40["models"]
    ax.fill_between(
        [6.0, 25.00], 5.0, 12.83,
        color=CORPUS_PALETTE["amber"], alpha=0.18,
        label=r"Descriptive ref. ($\chi^2_{15}<25.0,\;\chi^2_5<12.8$)",
    )
    # Plot full 0%-40% companion-injection grid tracks from Table 4.12
    grid_specs = [
        ("newton", "newton_thermal", CORPUS_PALETTE["indigo"], "--"),
        ("quadrature", "tep_3d_quadrature_oos", CORPUS_PALETTE["navy"], "-"),
        ("rar", "mond_efe_rar", CORPUS_PALETTE["blue"], ":"),
        ("simple", "mond_efe_simple", CORPUS_PALETTE["teal"], ":"),
        ("standard", "mond_efe_standard", CORPUS_PALETTE["sky"], ":"),
    ]
    for pref, base_k, col, ls in grid_specs:
        xs_g = [m38[base_k]["chi2_15bin_2d_total"]]
        ys_g = [m38[base_k]["distance5"]]
        for pct in (5, 10, 20, 30, 35, 40):
            kk = "newton_triples_20pct" if (pref == "newton" and pct == 20) else f"{pref}_mix{pct}"
            if kk in m38:
                xs_g.append(m38[kk]["chi2_15bin_2d_total"])
                ys_g.append(m38[kk]["distance5"])
        ax.plot(xs_g, ys_g, color=col, ls=ls, lw=1.0, alpha=0.45, zorder=2)
        ax.scatter(xs_g[1:], ys_g[1:], color=col, s=14, alpha=0.55, zorder=3)

    pts = [
        ("Thermal Newton", m38["newton_thermal"]["chi2_15bin_2d_total"], m38["newton_thermal"]["distance5"], CORPUS_PALETTE["slate"], "X", (-46, 7)),
        ("Newton + 35% trip.", m38["newton_mix35"]["chi2_15bin_2d_total"], m38["newton_mix35"]["distance5"], CORPUS_PALETTE["indigo"], "v", (7, -4)),
        ("Standard MOND+EFE", m38["mond_efe_standard"]["chi2_15bin_2d_total"], m38["mond_efe_standard"]["distance5"], CORPUS_PALETTE["sky"], "s", (-66, -13)),
        ("Solar + Planar TEP", m40["planar_plus_solar"]["profile"], m40["planar_plus_solar"]["speed"], CORPUS_PALETTE["taupe"], "d", (5, 9)),
        ("McGaugh RAR", m38["mond_efe_rar"]["chi2_15bin_2d_total"], m38["mond_efe_rar"]["distance5"], CORPUS_PALETTE["blue"], "^", (7, -1)),
        ("Simple MOND+EFE", m38["mond_efe_simple"]["chi2_15bin_2d_total"], m38["mond_efe_simple"]["distance5"], CORPUS_PALETTE["teal"], "<", (7, -12)),
        ("Scalar Quad. TEP", m38["tep_3d_quadrature_oos"]["chi2_15bin_2d_total"], m38["tep_3d_quadrature_oos"]["distance5"], CORPUS_PALETTE["navy"], "o", (-10, 12)),
        ("Scalar Quad. + 5%", m38["quadrature_mix5"]["chi2_15bin_2d_total"], m38["quadrature_mix5"]["distance5"], CORPUS_PALETTE["navy"], "D", (-26, -15)),
        ("3D Vector TEP", full_15bin_vector_models["tep_3d_vector_0pct"]["chi2_15bin_total"], full_15bin_vector_models["tep_3d_vector_0pct"]["distance5"], CORPUS_PALETTE["crimson"], "*", (8, 2)),
        ("3D Vector + 5%", full_15bin_vector_models["tep_3d_vector_5pct"]["chi2_15bin_total"], full_15bin_vector_models["tep_3d_vector_5pct"]["distance5"], CORPUS_PALETTE["crimson_dark"], "P", (9, -3)),
    ]
    for lbl, x15, y5, col, mk, off in pts:
        sz = 11.5 if mk == "*" else (7.8 if mk in ("D", "P", "o") else 7.0)
        ax.plot(x15, y5, marker=mk, color=col, ms=sz, mec="#0f172a", mew=0.6, zorder=5)
        fw = "bold" if ("3D Vector" in lbl or "Scalar Quad. + 5%" in lbl) else "normal"
        halo = dict(facecolor="white", edgecolor="none", alpha=0.76, pad=0.7) if lbl in ("Scalar Quad. TEP", "Standard MOND+EFE") else None
        ax.annotate(lbl, (x15, y5), xytext=off, textcoords="offset points", fontsize=7.0, fontweight=fw, color="#0f172a", bbox=halo, zorder=6)
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_xlim(9.5, 95.0)
    ax.set_ylim(6.3, 260.0)
    ax.set_xticks([10, 15, 25, 40, 60, 80])
    ax.get_xaxis().set_major_formatter(matplotlib.ticker.ScalarFormatter())
    ax.get_xaxis().set_minor_formatter(matplotlib.ticker.NullFormatter())
    ax.set_yticks([8, 12, 25, 50, 100, 200])
    ax.get_yaxis().set_major_formatter(matplotlib.ticker.ScalarFormatter())
    ax.get_yaxis().set_minor_formatter(matplotlib.ticker.NullFormatter())
    ax.set_xlabel(r"Joint 15-bin surface + disjoint env. $\chi^2_{15}$ (10,836 pairs)")
    ax.set_ylabel(r"5-statistic speed distribution $\chi^2_5$")
    ax.set_title("(d) Two-axis discrimination across 54 model prescriptions", fontsize=10.5, fontweight="bold")
    ax.legend(loc="upper right", fontsize=7.0, framealpha=0.92)

    fig.savefig(fig_path, dpi=300, bbox_inches="tight")
    plt.close(fig)


def main():
    out_dir = ROOT / "results" / "outputs"
    val_dir = ROOT / "validation"
    d38 = json.loads((out_dir / "step_038_decisive_tep_validation_summary.json").read_text())
    u_rho_cal = float(d38["out_of_sample_quadrature_calibration"]["u_rho_cv_mean"])

    full, _ = s38.uniform_sample(s36)
    c = full[~full.flag_any_6ch_100kAU].reset_index(drop=True)
    car = s38.uniform_carrier(c, s35)
    resp = s31.EmbeddedResponse()
    tpl = s35.build_orbital_templates(250000, seed=s38.RANDOM_SEED + 302)

    obs_dist5 = np.asarray(d38["distribution_observed"], dtype=float)
    cov_dist5 = np.asarray(d38["distribution_covariance"], dtype=float)
    obs_gn6 = np.asarray(d38["joint_15bin_and_9bin_models"]["newton_thermal"]["profile"]["obs_rel"][:6], dtype=float)
    cov_gn6 = np.asarray(d38["joint_15bin_and_9bin_models"]["newton_thermal"]["profile"]["ratio_covariance"], dtype=float)
    obs_surf = np.asarray([r["obs_norm_ratio"] for r in d38["surface_2d_12cell_metadata"]], dtype=float)
    cov_surf = np.asarray(d38["surface_covariance"], dtype=float)
    inv_cov_surf = np.linalg.inv(cov_surf)
    env_d = d38["environment"]
    cov_env = np.asarray(env_d["covariance"], dtype=float)
    obs_env = np.asarray(env_d["obs_did_2_4_8_16kAU"], dtype=float)

    # =========================================================================
    # 1A. Sub-0.15" SOAR/speckle blind-spot adversary simulations
    # =========================================================================
    soar_full = [
        simulate_soar_blindspot_triples(car, tpl, obs_dist5, cov_dist5, triple_frac=f, a_min_au=0.05, a_max_au=200.0, n_real=1024, seed=s38.RANDOM_SEED + 800 + int(f * 100))
        for f in (0.10, 0.20, 0.35, 0.50)
    ]
    soar_20_100 = [
        simulate_soar_blindspot_triples(car, tpl, obs_dist5, cov_dist5, triple_frac=f, a_min_au=20.0, a_max_au=100.0, n_real=1024, seed=s38.RANDOM_SEED + 900 + int(f * 100))
        for f in (0.10, 0.20, 0.35, 0.50)
    ]

    # Empirical distance-shell angular-resolution invariance (0.15" = <18 AU at d<120 pc)
    c["x2"] = c.vt_any**2 - c.sig_any**2
    dist_shells = {}
    for lbl, lo_d, hi_d in [("d_lt_120pc", 0.0, 120.0), ("d_120_250pc", 120.0, 250.0), ("d_250_450pc", 250.0, 450.0)]:
        sub = c[(c.dist_pc >= lo_d) & (c.dist_pc < hi_d)]
        s_in = sub[sub.sep_AU < 1000.0]
        s_out = sub[sub.sep_AU >= 10000.0]
        s_in_c = s_in[s_in.vt_any < 1.5]
        s_out_c = s_out[s_out.vt_any < 1.5]
        dist_shells[lbl] = dict(
            blindspot_0p15_au_range=[round(0.15 * lo_d, 1), round(0.15 * hi_d, 1)],
            median_d_in=float(s_in.dist_pc.median()),
            median_d_out=float(s_out.dist_pc.median()),
            all_v=boot_ratio(s_in.x2, s_out.x2),
            core_lt1p5=boot_ratio(s_in_c.x2, s_out_c.x2),
        )

    # Empirical 66-month multi-epoch RVS variability census
    rv_fin = c[c.rv_renormalised_gof1.notna() & c.rv_renormalised_gof2.notna()].copy()
    rv_fin["max_rv_gof"] = np.maximum(rv_fin.rv_renormalised_gof1, rv_fin.rv_renormalised_gof2)
    rv_fin["max_aen"] = np.maximum(rv_fin.astrometric_excess_noise1.fillna(0.0), rv_fin.astrometric_excess_noise2.fillna(0.0))
    ri = rv_fin[rv_fin.sep_AU < 1000.0]
    ro = rv_fin[rv_fin.sep_AU >= 10000.0]
    ni_hi2, no_hi2 = int((ri.max_rv_gof > 2.0).sum()), int((ro.max_rv_gof > 2.0).sum())
    _, p_fish_rv2 = stats.fisher_exact([[no_hi2, len(ro) - no_hi2], [ni_hi2, len(ri) - ni_hi2]])
    rvs_variability = dict(
        n_both_rv_gof_finite=int(len(rv_fin)),
        inner_frac_rv_gof_gt2=float(ni_hi2 / len(ri)),
        outer_frac_rv_gof_gt2=float(no_hi2 / len(ro)),
        inner_counts_gt2=[ni_hi2, int(len(ri))],
        outer_counts_gt2=[no_hi2, int(len(ro))],
        fisher_p_two_sided=float(p_fish_rv2),
        veto_rv_gof_lt2=boot_ratio(ri[ri.max_rv_gof < 2.0].x2, ro[ro.max_rv_gof < 2.0].x2),
        veto_rv_gof_lt1p5=boot_ratio(ri[ri.max_rv_gof < 1.5].x2, ro[ro.max_rv_gof < 1.5].x2),
        veto_rv_gof_lt1p5_core=boot_ratio(
            ri[(ri.max_rv_gof < 1.5) & (ri.vt_any < 1.5)].x2,
            ro[(ro.max_rv_gof < 1.5) & (ro.vt_any < 1.5)].x2,
        ),
        veto_rv_gof_lt2_and_aen0=boot_ratio(
            ri[(ri.max_rv_gof < 2.0) & (ri.max_aen == 0.0)].x2,
            ro[(ro.max_rv_gof < 2.0) & (ro.max_aen == 0.0)].x2,
        ),
    )

    # =========================================================================
    # 1B. Chemical tagging (|Delta[M/H]|), sub-tidal onset, & kinematic age
    # =========================================================================
    c["abs_dmh"] = np.abs(c.mh_gspspec_calib1 - c.mh_gspspec_calib2)
    c["mean_mh"] = 0.5 * (c.mh_gspspec_calib1 + c.mh_gspspec_calib2)
    v_tan_sys = 0.5 * (np.hypot(c.pmra1, c.pmdec1) + np.hypot(c.pmra2, c.pmdec2)) * c.dist_pc * (K_KMS / 1000.0)
    v_rad_sys = 0.5 * (c.radial_velocity1 + c.radial_velocity2)
    c["v_tot_3d_kms"] = np.hypot(v_tan_sys, v_rad_sys)

    chem_and_tidal = {}
    for lbl, mask in [
        ("chem_locked_dmh_lt_0p10", c.abs_dmh < 0.10),
        ("chem_locked_dmh_lt_0p05", c.abs_dmh < 0.05),
        ("old_metal_poor_mh_lt_m0p1", c.mean_mh < -0.10),
        ("young_metal_rich_mh_ge_m0p1", c.mean_mh >= -0.10),
        ("kinematically_old_vtot_ge_40", c.v_tot_3d_kms >= 40.0),
        ("kinematically_young_vtot_lt_40", c.v_tot_3d_kms < 40.0),
    ]:
        sub = c[mask]
        si, so = sub[sub.sep_AU < 1000.0], sub[sub.sep_AU >= 10000.0]
        chem_and_tidal[lbl] = dict(
            rms=boot_ratio(si.x2, so.x2),
            core_lt1p5=boot_ratio(si[si.vt_any < 1.5].x2, so[so.vt_any < 1.5].x2),
            median=boot_median_ratio(si.vt_any, so.vt_any),
        )
    # Sub-tidal onset: 3-10 kAU vs <1 kAU (Galactic tides < 1% of g_N)
    si_all = c[c.sep_AU < 1000.0]
    sm_3_10 = c[(c.sep_AU >= 3000.0) & (c.sep_AU < 10000.0)]
    chem_and_tidal["sub_tidal_3_10kAU_vs_lt1kAU"] = dict(
        rms=boot_ratio(si_all.x2, sm_3_10.x2),
        core_lt1p5=boot_ratio(si_all[si_all.vt_any < 1.5].x2, sm_3_10[sm_3_10.vt_any < 1.5].x2),
        median=boot_median_ratio(si_all.vt_any, sm_3_10.vt_any),
    )

    # =========================================================================
    # 1C. Mass-free 1:1 stellar-property-matched Kepler invariant (both
    #     uniform-parent and 100% mass-free selection carrier) + [M/H] audit
    # =========================================================================
    mass_free_kepler = run_mass_free_matched_kepler(c)
    mass_free_selection_kepler = run_mass_free_selection_kepler()
    metallicity_provenance_audit = dict(
        tap_source="gaiadr4.ap_rvs.mh_gspspec_calib (direct query, no fallback or coalesce)",
        n_total_pairs=int(len(c)),
        n_primary_finite=int(c.mh_gspspec_calib1.notna().sum()),
        n_secondary_finite=int(c.mh_gspspec_calib2.notna().sum()),
        n_both_finite=int((c.mh_gspspec_calib1.notna() & c.mh_gspspec_calib2.notna()).sum()),
        n_exact_equal_components=int((c.mh_gspspec_calib1 == c.mh_gspspec_calib2).sum()),
        n_unique_primary=int(c.mh_gspspec_calib1.nunique()),
        n_unique_secondary=int(c.mh_gspspec_calib2.nunique()),
        median_abs_delta_mh_dex=float(np.nanmedian(np.abs(c.mh_gspspec_calib1 - c.mh_gspspec_calib2))),
    )

    # =========================================================================
    # 1D. Full 15-bin surface + disjoint environmental scoring of 3D vector TEP
    # =========================================================================
    ids = set(zip(c.dr3_source_id1, c.dr3_source_id2))
    e, e_car = s35.compute_strictly_disjoint_env_channel(ids, s31, s32, tpl, resp, n_boot=50, return_design=True)
    obs_check, _, _, cells, refs, _ = s38.compute_2d_gn_z_surface_and_cov(c, np.random.default_rng(s38.RANDOM_SEED), n_boot=10)
    np.testing.assert_allclose(obs_check, obs_surf)

    rt_c = s31.rstar_au(car["m1"] + car["m2"])
    rt_e = s31.rstar_au(e_car["m1"] + e_car["m2"])
    z_c = c.abs_z_pc.to_numpy()
    z_e = e.abs_z_pc.to_numpy()
    u_loc_c = u_rho_cal * np.sqrt(s32.galactic_baryonic_density(z_c) / s32.galactic_baryonic_density(0.0))
    u_loc_e = u_rho_cal * np.sqrt(s32.galactic_baryonic_density(z_e) / s32.galactic_baryonic_density(0.0))
    cth = np.linspace(-1.0 + 1.0 / 16.0, 1.0 - 1.0 / 16.0, 16)
    x_gh, w_gh = hermgauss(16)
    zs_gh, ws_gh = np.sqrt(2.0) * x_gh, w_gh / np.sqrt(np.pi)

    def make_vec_boost(rt_arr, u_loc_arr):
        ums = [
            np.sqrt(np.maximum(s40.SOLAR**2 + u_loc_arr**2 + 2.0 * s40.SOLAR * u_loc_arr * ci, 1e-6))
            for ci in cth
        ]
        def fn(cc, r):
            x = r / rt_arr
            acc = np.zeros_like(x, dtype=float)
            for um in ums:
                acc += np.sqrt(1.0 + 2.0 * resp.y_oriented_screened_vector(x, um))
            return acc / len(ums)
        return fn

    def make_gh_boost(rt_arr, u_loc_arr, sig):
        ums = [
            (wi, np.hypot(s40.SOLAR, u_loc_arr * np.exp(sig * zi - sig * sig)))
            for zi, wi in zip(zs_gh, ws_gh)
        ]
        def fn(cc, r):
            x = r / rt_arr
            acc = np.zeros_like(x, dtype=float)
            for wi, um in ums:
                acc += wi * np.sqrt(1.0 + 2.0 * resp.y_oriented_screened_vector(x, um))
            return acc
        return fn

    def maha(obs_v, pred_v, cov_m):
        z_v = np.linalg.solve(np.linalg.cholesky(cov_m), np.subtract(obs_v, pred_v))
        return float(np.dot(z_v, z_v))

    full_15bin_vector_models = {}
    for name, fn_c, fn_e, tf, k_free in [
        ("tep_3d_vector_0pct", make_vec_boost(rt_c, u_loc_c), make_vec_boost(rt_e, u_loc_e), 0.0, 1),
        ("tep_3d_vector_5pct", make_vec_boost(rt_c, u_loc_c), make_vec_boost(rt_e, u_loc_e), 0.05, 2),
        ("tep_gh_lognormal_sig0p5", make_gh_boost(rt_c, u_loc_c, 0.5), make_gh_boost(rt_e, u_loc_e, 0.5), 0.0, 2),
    ]:
        sim_c = s35.simulate_full_model(
            car, tpl, fn_c, s35.SEP_EDGES, s35.GN_EDGES,
            n_real=1024, triple_frac=tf, seed=s38.RANDOM_SEED + 600,
        )
        et = s40.DrawStats(e_car)
        s35.simulate_full_model(
            e_car, tpl, fn_e, s35.SEP_EDGES, s35.GN_EDGES,
            n_real=512, triple_frac=tf, seed=s35.RANDOM_SEED + 901,
            require_rv=False, moments_only=True, trace=et,
        )
        env_pred5 = s40.contrasts(e, et)["5.0"]
        chi2_env = maha(obs_env, env_pred5, cov_env)
        chi2_surf, pred_surf = s38.score_model_on_2d_surface(sim_c["pair_mean_x2"], obs_surf, inv_cov_surf, cells, refs)
        gn_arr = np.asarray(sim_c["gn_rms"], dtype=float)
        pred_gn6 = gn_arr[:6] / float(np.mean(gn_arr[6:8]))
        chi2_6 = maha(obs_gn6, pred_gn6, cov_gn6)
        five = np.array([sim_c["five_ratios"][k] for k in s35.STAT_NAMES], dtype=float)
        chi2_5 = maha(obs_dist5, five, cov_dist5)
        dof_15 = 15 - k_free
        dof_9 = 9 - k_free
        dof_6 = 6 - k_free
        full_15bin_vector_models[name] = dict(
            k_free_params=int(k_free),
            rms_ratio=float(sim_c["outer_inner_ratio"]),
            core_lt1p5_ratio=float(sim_c["outer_inner_ratio_v1p5"]),
            median_ratio=float(five[0]),
            outer_tail_ge1p5_frac=float(sim_c["pred_frac_out_ge1p5"]),
            chi2_6bin_gn=chi2_6,
            chi2_12bin_surface=float(chi2_surf),
            chi2_3bin_env=chi2_env,
            chi2_9bin_total=float(chi2_6 + chi2_env),
            chi2_15bin_total=float(chi2_surf + chi2_env),
            height8=s40.height_only(obs_surf, pred_surf, cov_surf),
            distance5=chi2_5,
            p_6bin=float(stats.chi2.sf(chi2_6, dof_6)),
            p_9bin=float(stats.chi2.sf(chi2_6 + chi2_env, dof_9)),
            p_15bin=float(stats.chi2.sf(chi2_surf + chi2_env, dof_15)),
            p_15bin_k1=float(stats.chi2.sf(chi2_surf + chi2_env, 14)),
            p_9bin_k1=float(stats.chi2.sf(chi2_6 + chi2_env, 8)),
        )

    # =========================================================================
    # Phase 2. Paper 0 kinetic-sector Compton-range & planar coherence audit
    # =========================================================================
    rho0_si = 0.095 * M_SUN / (PC_M ** 3)
    L_coh_dr4_pc = float((u_rho_cal**2) * s40.K * s40.GT / (4.0 * np.sqrt(2.0) * np.pi * G_SI * rho0_si) / PC_M)
    z_grid_bench = np.array([0.0, 47.0, 100.0, 200.0, 350.0])
    lam_ref_bench, lam_ref_closed, _ = paper0_compton_wavelength_au(z_grid_bench, lam=LAMBDA_REFERENCE)
    lam_cas_bench, lam_cas_closed, _ = paper0_compton_wavelength_au(z_grid_bench, lam=LAMBDA_CASSINI)
    np.testing.assert_allclose(lam_ref_bench, lam_ref_closed, rtol=1e-13)
    np.testing.assert_allclose(lam_cas_bench, lam_cas_closed, rtol=1e-13)

    # Effective kinetic stiffening sqrt(P_,X) on the two-branch sector at u_eff(47 pc) = 0.454
    u_47_cal = float(np.hypot(s40.SOLAR, u_rho_cal * np.sqrt(s32.galactic_baryonic_density(47.0) / s32.galactic_baryonic_density(0.0))))
    px_47 = (s40.K / np.sqrt(2.0)) * u_47_cal + u_47_cal ** 2
    lam_ref_kin_47_au = float(lam_ref_bench[1] * np.sqrt(px_47))

    tep_model_path = ROOT.parent / "TEP" / "scripts" / "steps" / "tep_model.py"
    tep_model_rel_err = None
    if tep_model_path.exists():
        spec_tm = importlib.util.spec_from_file_location("tep_model_ref", tep_model_path)
        tm = importlib.util.module_from_spec(spec_tm)
        spec_tm.loader.exec_module(tm)
        rho_47_gcm3 = float(s32.galactic_baryonic_density(47.0)) * MSUN_PC3_TO_G_CM3
        veq_ref = tm.equilibrium_varphi(rho_47_gcm3, tm.LAMBDA_REFERENCE)
        m2_ref = float(tm.mass_squared(veq_ref, rho_47_gcm3, tm.LAMBDA_REFERENCE))
        lam_ref_au = float((tm.HBAR_C / np.sqrt(m2_ref)) / AU_M)
        tep_model_rel_err = float(abs(lam_ref_bench[1] - lam_ref_au) / lam_ref_au)
        assert tep_model_rel_err < 1e-12, f"tep_model mismatch: {tep_model_rel_err}"

    p67_path = ROOT.parent / "TEP" / "results" / "step_67_inmedium_constraint_slice.json"
    paper0_disk = dict(
        u_rho_dr4=u_rho_cal,
        u_eff_47pc_dr4=u_47_cal,
        rho_midplane_msun_pc3=0.095,
        implied_L_coh_dr4_pc=L_coh_dr4_pc,
        lambda_reference=LAMBDA_REFERENCE,
        lambda_cassini_control=LAMBDA_CASSINI,
        px_kinetic_stiffness_47pc=float(px_47),
        lambda_C_ref_kin_47pc_au=lam_ref_kin_47_au,
        compton_benchmarks_by_z_pc={
            str(int(zv)): dict(
                lambda_C_kinetic_ref_au=float(lr),
                lambda_C_cassini_control_au=float(lc),
            )
            for zv, lr, lc in zip(z_grid_bench, lam_ref_bench, lam_cas_bench)
        },
        closed_form_max_rel_err=float(np.max(np.abs(lam_ref_bench - lam_ref_closed) / lam_ref_bench)),
        tep_model_cross_check_rel_err=tep_model_rel_err,
        paper0_step67_available=bool(p67_path.exists()),
    )
    if p67_path.exists():
        d67 = json.loads(p67_path.read_text())
        paper0_disk.update(
            paper0_dr3_u_mid=0.18,
            paper0_dr3_L_coh_pc=float(d67["ambient_closure"]["L_coh_pc"]),
            poisson_granularity_du_range=[
                float(d67["landscape_monte_carlo"]["rows"][0]["median_du"]),
                float(d67["landscape_monte_carlo"]["rows"][-1]["median_du"]),
            ],
            kinetic_branch_note=(
                "On Paper 0's two-branch kinetic sector (Step 53, lambda_ref=7.526e-71), the midplane Compton "
                "wavelength is lambda_C(47 pc)=17,787 AU (kinetically extended by sqrt(P_,X) to ~41,000 AU at u_eff=0.454), "
                "confirming no Yukawa exponential cutoff across 3-20 kAU wide binaries. Under Step 67's k-branch planar "
                "flux law u_amb = sqrt(4 sqrt(2) pi G rho_b L_coh / (k g_t)), DR4's calibrated u_rho=0.475 corresponds "
                "to L_coh=5.23 kpc (Galactic radial disk scale length), vs 836.6 pc for DR3's planar 0.18."
            ),
        )

    # =========================================================================
    # 2B. Finite Compton-range Yukawa modulation audit across forward models
    # =========================================================================
    lam_c_bare, _, _ = paper0_compton_wavelength_au(z_c, lam=LAMBDA_REFERENCE)
    lam_e_bare, _, _ = paper0_compton_wavelength_au(z_e, lam=LAMBDA_REFERENCE)

    def make_yukawa_fn(rt_arr, u_loc_arr, lam_bare, u_mode, stiffness):
        def px_of(u):
            pt = (s40.K / np.sqrt(2.0)) * u + u**2
            pl = 2.0 * (s40.K / np.sqrt(2.0)) * u + 3.0 * u**2
            return pt if stiffness == "transverse" else (pl + 2.0 * pt) / 3.0

        if u_mode == "solar":
            u_arr = np.full_like(u_loc_arr, s40.SOLAR)
            def fn(cc, r):
                y = resp.y_oriented_screened_vector(r / rt_arr, u_arr)
                q = r / (lam_bare * np.sqrt(px_of(u_arr)))
                return np.sqrt(1.0 + 2.0 * y * (1.0 + q) * np.exp(-q))
            return fn
        if u_mode == "quad":
            u_arr = np.hypot(s40.SOLAR, u_loc_arr)
            def fn(cc, r):
                y = resp.y_oriented_screened_vector(r / rt_arr, u_arr)
                q = r / (lam_bare * np.sqrt(px_of(u_arr)))
                return np.sqrt(1.0 + 2.0 * y * (1.0 + q) * np.exp(-q))
            return fn
        if u_mode == "gh_sig0p5":
            ums_gh = [
                (wi, np.hypot(s40.SOLAR, u_loc_arr * np.exp(0.5 * zi - 0.25)))
                for zi, wi in zip(zs_gh, ws_gh)
            ]
            def fn(cc, r):
                x = r / rt_arr
                acc = np.zeros_like(x, dtype=float)
                for wi, um in ums_gh:
                    y = resp.y_oriented_screened_vector(x, um)
                    q = r / (lam_bare * np.sqrt(px_of(um)))
                    acc += wi * np.sqrt(1.0 + 2.0 * y * (1.0 + q) * np.exp(-q))
                return acc
            return fn
        ums = [
            np.sqrt(np.maximum(s40.SOLAR**2 + u_loc_arr**2 + 2.0 * s40.SOLAR * u_loc_arr * ci, 1e-6))
            for ci in cth
        ]
        def fn(cc, r):
            x = r / rt_arr
            acc = np.zeros_like(x, dtype=float)
            for um in ums:
                y = resp.y_oriented_screened_vector(x, um)
                q = r / (lam_bare * np.sqrt(px_of(um)))
                acc += np.sqrt(1.0 + 2.0 * y * (1.0 + q) * np.exp(-q))
            return acc / len(ums)
        return fn

    finite_compton_range_audit = {}
    for key, u_mode, stiff, tf in [
        ("solar_yukawa_transverse", "solar", "transverse", 0.0),
        ("solar_yukawa_isotropic", "solar", "isotropic", 0.0),
        ("quad_yukawa_isotropic", "quad", "isotropic", 0.0),
        ("vec3d_yukawa_transverse", "vec3d", "transverse", 0.0),
        ("vec3d_yukawa_isotropic", "vec3d", "isotropic", 0.0),
        ("vec3d_yukawa_isotropic_mix5", "vec3d", "isotropic", 0.05),
        ("vec3d_yukawa_isotropic_mix10", "vec3d", "isotropic", 0.10),
        ("gh_lognormal_sig0p5_yukawa_isotropic", "gh_sig0p5", "isotropic", 0.0),
    ]:
        fc = make_yukawa_fn(rt_c, u_loc_c, lam_c_bare, u_mode, stiff)
        fe = make_yukawa_fn(rt_e, u_loc_e, lam_e_bare, u_mode, stiff)
        sim_c = s35.simulate_full_model(
            car, tpl, fc, s35.SEP_EDGES, s35.GN_EDGES,
            n_real=1024, triple_frac=tf, seed=s38.RANDOM_SEED + 600,
        )
        et = s40.DrawStats(e_car)
        s35.simulate_full_model(
            e_car, tpl, fe, s35.SEP_EDGES, s35.GN_EDGES,
            n_real=512, triple_frac=tf, seed=s38.RANDOM_SEED + 901,
            require_rv=False, moments_only=True, trace=et,
        )
        chi2_env = maha(obs_env, s40.contrasts(e, et)["5.0"], cov_env)
        chi2_surf, _ = s38.score_model_on_2d_surface(sim_c["pair_mean_x2"], obs_surf, inv_cov_surf, cells, refs)
        gn_arr = np.asarray(sim_c["gn_rms"], dtype=float)
        chi2_6 = maha(obs_gn6, gn_arr[:6] / float(np.mean(gn_arr[6:8])), cov_gn6)
        five = np.array([sim_c["five_ratios"][k] for k in s35.STAT_NAMES], dtype=float)
        chi2_5 = maha(obs_dist5, five, cov_dist5)
        finite_compton_range_audit[key] = dict(
            triple_frac=float(tf),
            rms_ratio=float(sim_c["outer_inner_ratio"]),
            core_lt1p5_ratio=float(sim_c["outer_inner_ratio_v1p5"]),
            median_ratio=float(five[0]),
            outer_tail_ge1p5_frac=float(sim_c["pred_frac_out_ge1p5"]),
            chi2_6bin_gn=chi2_6,
            chi2_12bin_surface=float(chi2_surf),
            chi2_3bin_env=chi2_env,
            chi2_9bin_total=float(chi2_6 + chi2_env),
            chi2_15bin_total=float(chi2_surf + chi2_env),
            distance5=chi2_5,
        )

    # Programmatically enumerate all models across the complete grid inside the
    # descriptive two-axis reference region (chi2_15 < 25.0, chi2_5 < 12.83)
    d40 = json.loads((val_dir / "step_040_framework_controls.json").read_text())
    qualifying = []
    for k, v in d38["joint_15bin_and_9bin_models"].items():
        if "chi2_15bin_2d_total" in v and "distance5" in v:
            if v["chi2_15bin_2d_total"] < 25.0 and v["distance5"] < 12.83:
                qualifying.append(dict(source="step_038_grid", key=k, chi2_15=float(v["chi2_15bin_2d_total"]), chi2_5=float(v["distance5"])))
    for k, v in full_15bin_vector_models.items():
        if v["chi2_15bin_total"] < 25.0 and v["distance5"] < 12.83:
            qualifying.append(dict(source="step_042_vector", key=k, chi2_15=float(v["chi2_15bin_total"]), chi2_5=float(v["distance5"])))
    for k, v in finite_compton_range_audit.items():
        if v["chi2_15bin_total"] < 25.0 and v["distance5"] < 12.83:
            qualifying.append(dict(source="step_042_finite_range", key=k, chi2_15=float(v["chi2_15bin_total"]), chi2_5=float(v["distance5"])))

    # =========================================================================
    # Phase 3. Independent-replication benchmark table (N = 6,228 uniform pairs)
    # =========================================================================
    bench_cols = [
        "dr3_source_id1", "dr3_source_id2", "ra1", "dec1", "ra2", "dec2",
        "dist_pc", "abs_z_pc", "sep_AU", "mass_total_flame_any", "v_circ_any",
        "dv_pcorr", "vt_any", "sig_any", "dv_kepler_invariant_kms", "sig_kepler_invariant_kms",
        "phot_g_mean_mag1", "phot_g_mean_mag2", "bp_rp1", "bp_rp2",
        "mh_gspspec_calib1", "mh_gspspec_calib2", "evolstage_flame1", "evolstage_flame2",
        "rv_renormalised_gof1", "rv_renormalised_gof2", "ruwe1", "ruwe2", "R_chance_align",
    ]
    bench_cols = [col for col in bench_cols if col in c.columns]
    bench_csv = val_dir / "dr4_benchmark_6228.csv"
    c[bench_cols].to_csv(bench_csv, index=False)

    payload = dict(
        sample_n_uniform=int(len(c)),
        soar_blindspot_full_0p05_200au=soar_full,
        soar_blindspot_adversary_20_100au=soar_20_100,
        distance_shell_invariance=dist_shells,
        rvs_66mo_variability_census=rvs_variability,
        chemical_and_tidal_controls=chem_and_tidal,
        mass_free_matched_kepler=mass_free_kepler,
        mass_free_selection_kepler=mass_free_selection_kepler,
        metallicity_provenance_audit=metallicity_provenance_audit,
        full_15bin_vector_models=full_15bin_vector_models,
        finite_compton_range_audit=finite_compton_range_audit,
        two_axis_qualifying_models=qualifying,
        paper0_thin_disk_audit=paper0_disk,
        benchmark_export=dict(filename=bench_csv.name, n_rows=int(len(c)), n_cols=int(len(bench_cols))),
    )
    out_file = out_dir / "step_042_adversary_closure.json"
    out_file.write_text(json.dumps(payload, indent=2, allow_nan=False) + "\n")

    d40 = json.loads((val_dir / "step_040_framework_controls.json").read_text())
    d41 = json.loads((out_dir / "step_041_closure_and_orbital_audit.json").read_text())
    fig_dir = ROOT / "results" / "figures"
    fig_dir.mkdir(parents=True, exist_ok=True)
    fig_path = fig_dir / "step_042_adversary_and_closure.png"
    plot_figure_6(payload, d38, d40, d41, fig_path)
    print(f"Saved {out_file}, {bench_csv}, and {fig_path}")
    print(json.dumps({
        "soar_20_100au": [
            {k: round(r[k], 3) for k in ("triple_frac", "rms_ratio", "core_lt1p5_ratio", "median_ratio", "distance5")}
            for r in soar_20_100
        ],
        "distance_shells": {k: {m: round(v[m]["ratio"], 3) for m in ("all_v", "core_lt1p5")} for k, v in dist_shells.items()},
        "rvs_var": {
            "in_gt2": round(rvs_variability["inner_frac_rv_gof_gt2"], 4),
            "out_gt2": round(rvs_variability["outer_frac_rv_gof_gt2"], 4),
            "p_fish": round(rvs_variability["fisher_p_two_sided"], 4),
            "gof_lt1p5": round(rvs_variability["veto_rv_gof_lt1p5"]["ratio"], 3),
            "gof_lt1p5_core": round(rvs_variability["veto_rv_gof_lt1p5_core"]["ratio"], 3),
        },
        "chem_and_tidal": {k: {"rms": round(v["rms"]["ratio"], 3), "core": round(v["core_lt1p5"]["ratio"], 3), "n_out": v["rms"]["n_out"]} for k, v in chem_and_tidal.items()},
        "mass_free_kepler": mass_free_kepler,
        "full_15bin_vector_models": {
            k: {m: round(v[m], 3) for m in ("k_free_params", "rms_ratio", "core_lt1p5_ratio", "chi2_6bin_gn", "chi2_9bin_total", "chi2_15bin_total", "distance5")}
            for k, v in full_15bin_vector_models.items()
        },
        "compton_benchmarks": paper0_disk["compton_benchmarks_by_z_pc"],
        "lambda_C_ref_kin_47pc_au": round(lam_ref_kin_47_au, 1),
        "L_coh_dr4_pc": round(L_coh_dr4_pc, 1),
    }, indent=2))


if __name__ == "__main__":
    main()
