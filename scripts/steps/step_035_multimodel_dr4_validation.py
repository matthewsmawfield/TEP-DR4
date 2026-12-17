#!/usr/bin/env python3
"""
Step 035: Multi-Model Acceleration-Domain and Conservation Validation in Gaia DR4

Executes a unified Gaia DR4 validation battery on RV-confirmed wide binaries
with direct Gaia DR4 spectroscopic stellar masses (gaiadr4.ap_rvs mass_flame_spec,
combined with DR4 FLAME evolutionary luminosity), exact 3D ICRS spherical-geometry
perspective subtraction, and full Gaia DR4 Non-Single-Star (NSS) vetoes across
nss_acceleration_astro, nss_two_body_orbit, nss_non_linear_spectro, and
nss_resolved_pair:

  1. Full 8-bin separation-resolved (100 AU - 45 kAU) and 8-bin acceleration-resolved
     (g_N = 10^-11 to 10^-7 m/s^2) profiles with full empirical 6x6 bootstrap
     covariance matrices on both the full sample (N = 2,798) and the strictly
     distance-matched d < 450 pc sample (N = 2,650).
  2. Explicit distance-shell decomposition (d < 200 pc, 200-450 pc, d < 450 pc,
     d >= 450 pc) reporting inner/outer median distances, |Z|, masses, and ratios.
  3. Consistent selection-aware 3D orbital forward comparison of competing gravity
     hypotheses with explicit parameter counting (k, AIC, BIC, p_cov, p_boot):
       - Standard Newtonian gravity (thermal, superthermal alpha_e=1.3, circular; k=0)
       - Newtonian + filtered hierarchical triples (10%, 20%, scored in both 5-stat
         quantile+RMS space and 6-bin g_N space; k=1)
       - MOND + Galactic EFE (Standard, McGaugh RAR, Simple QUMOND/AQUAL with
         McMillan 2017 radial+vertical g_ext(|Z|); k=0)
       - Fixed Paper 0/13 Solar-circle TEP PDE (u_0 = 0.1629; k=0)
       - Unified 3D-Galactic density-scaled TEP PDE:
           u_0(|Z|) = u_mid [rho_b(|Z|)/rho_b(47 pc)]^p
         with calibrated u_mid = 0.35 and DR3-fixed p = 1/2 (k=1) or p = 2/3 (k=2).
  4. Conservation, geometry, full-NSS purity, and truncated bound-core (v_tilde < 1.5,
     with forward-modeled Newtonian and TEP truncation predictions) controls.
  5. Strictly source_id-deduplicated 9-dof joint model comparison combining:
       - Channel 1: 6-bin g_N curve (full 6x6 bootstrap covariance, N = 2,798)
       - Channel 2: 3-bin matched environmental |Z| DiD (2-16 kAU, full 3x3
         bootstrap covariance) on strat50k AFTER removing all 355 pairs overlapping
         Channel 1 (zero shared systems).
     The equal-distance 200-450 pc RV-confirmed |Z| split is reported separately as
     an independent diagnostic without double-counting into the joint likelihood.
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
from scipy import stats
from scipy.stats import chi2 as chi2_dist

PROJECT_ROOT = Path(__file__).resolve().parent.parent.parent
sys.path.insert(0, str(PROJECT_ROOT))

from scripts.utils.logger import TEPLogger, print_status, set_step_logger

G_SI = 6.67430e-11
M_SUN = 1.98847e30
AU_M = 1.495978707e11
K_KMS = 4.740470463533349
A0_MOND = 1.2e-10
G_T_TEP = 3.4005e-10
U0_SOLAR_BENCHMARK = 0.1629
U0_MIDPLANE_CALIBRATED = 0.35
Z_ANCHOR_PC = 47.0
RANDOM_SEED = 20261216

SEP_EDGES = np.array([100.0, 500.0, 1000.0, 2000.0, 3500.0, 6000.0, 10000.0, 16000.0, 45000.0])
GN_EDGES = np.array([1e-12, 2e-11, 6e-11, 2e-10, 6e-10, 2e-9, 6e-9, 2e-8, 1e-6])
ENV_EDGES = np.array([2000.0, 4000.0, 8000.0, 16000.0])
STAT_NAMES = ["median", "q80", "q90", "q95", "rms_noise_corrected"]


def load_module(name, filename):
    path = PROJECT_ROOT / "scripts" / "steps" / filename
    spec = importlib.util.spec_from_file_location(name, path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    sys.modules[name] = module
    return module


def unit_vec(ra, dec):
    return np.stack([np.cos(dec) * np.cos(ra), np.cos(dec) * np.sin(ra), np.sin(dec)], axis=-1)


def e_ra(ra):
    return np.stack([-np.sin(ra), np.cos(ra), np.zeros_like(ra)], axis=-1)


def e_dec(ra, dec):
    return np.stack([-np.sin(dec) * np.cos(ra), -np.sin(dec) * np.sin(ra), np.cos(dec)], axis=-1)


def apply_exact_3d_perspective_correction(df):
    """Exact ICRS spherical-geometry 3D perspective subtraction using systemic DR4 RV."""
    ra1, dec1 = np.deg2rad(df["ra1"].to_numpy(float)), np.deg2rad(df["dec1"].to_numpy(float))
    ra2, dec2 = np.deg2rad(df["ra2"].to_numpy(float)), np.deg2rad(df["dec2"].to_numpy(float))

    r1_hat, r2_hat = unit_vec(ra1, dec1), unit_vec(ra2, dec2)
    era1, edec1 = e_ra(ra1), e_dec(ra1, dec1)
    era2, edec2 = e_ra(ra2), e_dec(ra2, dec2)

    w_plx1 = 1.0 / np.maximum(df["parallax_error1"].to_numpy(float), 1e-4) ** 2
    w_plx2 = 1.0 / np.maximum(df["parallax_error2"].to_numpy(float), 1e-4) ** 2
    plx_mean = (w_plx1 * df["parallax1"].to_numpy(float) + w_plx2 * df["parallax2"].to_numpy(float)) / (w_plx1 + w_plx2)

    v_ra1 = K_KMS * df["pmra1"].to_numpy(float) / plx_mean
    v_dec1 = K_KMS * df["pmdec1"].to_numpy(float) / plx_mean
    v_ra2 = K_KMS * df["pmra2"].to_numpy(float) / plx_mean
    v_dec2 = K_KMS * df["pmdec2"].to_numpy(float) / plx_mean

    rv1 = df["radial_velocity1"].fillna(0.0).to_numpy(float)
    rv2 = df["radial_velocity2"].fillna(0.0).to_numpy(float)
    w_rv1 = 1.0 / np.maximum(df["radial_velocity_error1"].fillna(10.0).to_numpy(float), 0.05) ** 2
    w_rv2 = 1.0 / np.maximum(df["radial_velocity_error2"].fillna(10.0).to_numpy(float), 0.05) ** 2
    rv_sys = (w_rv1 * rv1 + w_rv2 * rv2) / (w_rv1 + w_rv2)

    v3d_1 = rv_sys[:, None] * r1_hat + v_ra1[:, None] * era1 + v_dec1[:, None] * edec1
    v3d_2 = rv_sys[:, None] * r2_hat + v_ra2[:, None] * era2 + v_dec2[:, None] * edec2
    dv3d = v3d_2 - v3d_1

    # Exact geodesic midpoint projection onto the sky plane (machine-precision 1e-14 km/s at all dec)
    rmid = r1_hat + r2_hat
    rmid /= np.linalg.norm(rmid, axis=-1, keepdims=True)
    dv_sky = dv3d - np.sum(dv3d * rmid, axis=-1, keepdims=True) * rmid
    dv_2d_corr = np.linalg.norm(dv_sky, axis=-1)
    dv_2d_raw = np.hypot(v_ra2 - v_ra1, v_dec2 - v_dec1)

    s_vec = r2_hat - r1_hat
    s_sky = s_vec - np.sum(s_vec * rmid, axis=-1, keepdims=True) * rmid
    s_hat = s_sky / np.maximum(np.linalg.norm(s_sky, axis=-1, keepdims=True), 1e-12)
    t_hat = np.cross(rmid, s_hat)
    t_hat /= np.maximum(np.linalg.norm(t_hat, axis=-1, keepdims=True), 1e-12)
    v_rad_sky = np.abs(np.sum(dv_sky * s_hat, axis=-1))
    v_tan_sky = np.abs(np.sum(dv_sky * t_hat, axis=-1))
    gamma_deg = np.rad2deg(np.arctan2(v_tan_sky, v_rad_sky))
    cos_th = np.clip(np.sum(r1_hat * r2_hat, axis=-1), -1.0, 1.0)
    theta_rad = np.arccos(cos_th)
    theta_arcsec = np.rad2deg(theta_rad) * 3600.0

    # Exact 2x2 PM covariance projected onto radial (s_hat) and tangential (t_hat) axes
    dra_raw = (ra2 - ra1 + np.pi) % (2.0 * np.pi) - np.pi
    dec_m = 0.5 * (dec1 + dec2)
    ds_ra = dra_raw * np.cos(dec_m)
    ds_dec = dec2 - dec1
    ds_norm = np.hypot(ds_ra, ds_dec)
    u_ra = ds_ra / np.maximum(ds_norm, 1e-12)
    u_dec = ds_dec / np.maximum(ds_norm, 1e-12)
    v_scale = K_KMS / plx_mean
    var_ra_kms2 = df["dpm_var_ra"].to_numpy(float) * (v_scale ** 2)
    var_dec_kms2 = df["dpm_var_dec"].to_numpy(float) * (v_scale ** 2)
    cov_rd_kms2 = df["dpm_cov_ra_dec"].to_numpy(float) * (v_scale ** 2)
    var_rad_kms2 = np.maximum(u_ra * u_ra * var_ra_kms2 + u_dec * u_dec * var_dec_kms2 + 2.0 * u_ra * u_dec * cov_rd_kms2, 0.0)
    var_tan_kms2 = np.maximum(u_dec * u_dec * var_ra_kms2 + u_ra * u_ra * var_dec_kms2 - 2.0 * u_ra * u_dec * cov_rd_kms2, 0.0)

    # Full uncertainty propagation including parallax (vt ~ plx^-3/2) & systemic RV perspective variance
    sig_plx_mean = 1.0 / np.sqrt(w_plx1 + w_plx2)
    var_rv_sys = 1.0 / (w_rv1 + w_rv2)
    vc_arr = df["v_circ_spec"].to_numpy(float)
    vt_arr = dv_2d_corr / vc_arr
    var_pm_vt = df["v_noise_variance_kms2"].to_numpy(float) / (vc_arr ** 2)
    var_plx_vt = (1.5 * (sig_plx_mean / plx_mean) * vt_arr) ** 2
    var_persp_vt = (var_rv_sys * (theta_rad ** 2)) / (vc_arr ** 2)

    out = df.copy()
    out["dv_2d_corr"] = dv_2d_corr
    out["dv_2d_raw"] = dv_2d_raw
    out["v_rad_sky"] = v_rad_sky
    out["v_tan_sky"] = v_tan_sky
    out["gamma_deg"] = gamma_deg
    out["theta_arcsec"] = theta_arcsec
    out["vt_spec_pcorr"] = vt_arr
    out["sig_vt_spec"] = np.sqrt(np.maximum(var_pm_vt, 0.0))
    out["sig_vt_spec_full"] = np.sqrt(np.maximum(var_pm_vt + var_plx_vt + var_persp_vt, 0.0))
    out["sig_rad_spec"] = np.sqrt(var_rad_kms2) / vc_arr
    out["sig_tan_spec"] = np.sqrt(var_tan_kms2) / vc_arr
    out["sig_1d_spec"] = np.sqrt(0.5 * out["v_noise_variance_kms2"]) / out["v_circ_spec"]
    out["vt_rad"] = v_rad_sky / out["v_circ_spec"]
    out["vt_tan"] = v_tan_sky / out["v_circ_spec"]
    out["abs_z_pc"] = np.abs(out["Z_gc"]) * 1000.0
    out["g_N"] = G_SI * (out["mass_total_flame"] * M_SUN) / ((out["sep_AU"] * AU_M) ** 2)
    return out


def rms_noise_corr(v, s):
    return float(np.sqrt(np.maximum(np.mean(v * v - s * s), 1e-8)))


def y_oriented_screened_vec(resp, x, u0):
    """Delegate to the single canonical screened two-branch PDE lookup on EmbeddedResponse."""
    return resp.y_oriented_screened_vector(x, u0)


def mcmillan_g_ext_si(z_pc):
    """McMillan (2017) Solar-neighborhood Galactic external field g_ext(|Z|) in m/s^2."""
    z_kpc = np.abs(np.asarray(z_pc, dtype=float)) / 1000.0
    g_r = 2.142e-10
    g_z = 4.46e-11 * (z_kpc / np.sqrt(z_kpc * z_kpc + 0.18 * 0.18)) + 4.4e-11 * z_kpc
    return np.sqrt(g_r * g_r + g_z * g_z)


def mond_nu_and_dln(y, kind="rar"):
    y = np.maximum(np.asarray(y, dtype=float), 1e-12)
    if kind == "simple":
        sq = np.sqrt(0.25 + 1.0 / y)
        nu = 0.5 + sq
        dnu_dy = -0.5 / (y * y * sq)
        return nu, (y / nu) * dnu_dy
    if kind == "standard":
        sq1 = np.sqrt(0.25 + 1.0 / (y * y))
        nu = np.sqrt(0.5 + sq1)
        dnu_dy = (-1.0 / (y ** 3 * sq1)) / (2.0 * nu)
        return nu, (y / nu) * dnu_dy
    if kind == "rar":
        sy = np.sqrt(y)
        ex = np.exp(-sy)
        denom = np.maximum(1.0 - ex, 1e-12)
        nu = 1.0 / denom
        dln = -0.5 * sy * ex / denom
        return nu, dln
    raise ValueError(kind)


_G_N_EXT_CACHE = {}


def invert_mond_newtonian_gext(g_obs_ext, kind="rar"):
    """Invert physical Galactic external acceleration g_obs_ext = g_N_ext * nu(g_N_ext / a0)
    to obtain the exact Newtonian baryonic external field g_N_ext required by QUMOND/AQUAL."""
    if kind not in _G_N_EXT_CACHE:
        y_grid = np.geomspace(0.01, 20.0, 4000)
        nu_grid, _ = mond_nu_and_dln(y_grid, kind=kind)
        _G_N_EXT_CACHE[kind] = (y_grid * nu_grid, y_grid)
    yobs_grid, y_grid = _G_N_EXT_CACHE[kind]
    g_obs_arr = np.asarray(g_obs_ext, dtype=float)
    y_n = np.interp(g_obs_arr / A0_MOND, yobs_grid, y_grid)
    return y_n * A0_MOND


def mond_efe_velocity_boost(g_n, g_ext, kind="rar", include_dilation=True, g_ext_is_physical=True):
    """Approximate angle-averaged QUMOND EFE velocity boost sqrt(gamma_eff).

    When g_ext_is_physical=True (default, matching McMillan 2017 observed Galactic
    acceleration), g_ext is first inverted through g_N_ext * nu(g_N_ext/a0) = g_ext
    so nu(y_N) is evaluated strictly on the Newtonian total field g_N_tot = sqrt(g_n^2 + g_N_ext^2).
    """
    g_n = np.maximum(np.asarray(g_n, dtype=float), 1e-16)
    g_ext_arr = invert_mond_newtonian_gext(g_ext, kind=kind) if g_ext_is_physical else np.asarray(g_ext, dtype=float)
    g_tot = np.sqrt(g_n * g_n + g_ext_arr * g_ext_arr)
    y_eff = g_tot / A0_MOND
    nu, lhat = mond_nu_and_dln(y_eff, kind=kind)
    if include_dilation:
        ext_frac = (g_ext_arr * g_ext_arr) / (g_tot * g_tot)
        gamma_eff = np.maximum(nu * (1.0 + (lhat / 3.0) * ext_frac), 1.0)
    else:
        gamma_eff = np.maximum(nu, 1.0)
    return np.sqrt(gamma_eff)


def aqual_efe_velocity_boost(g_n, g_ext, kind="rar", g_ext_is_physical=True):
    """Approximate angle-averaged AQUAL EFE velocity boost sqrt(<a_r/a_N>)."""
    g_n = np.maximum(np.asarray(g_n, dtype=float), 1e-16)
    g_ext_arr = invert_mond_newtonian_gext(g_ext, kind=kind) if g_ext_is_physical else np.asarray(g_ext, dtype=float)
    g_tot = np.sqrt(g_n * g_n + g_ext_arr * g_ext_arr)
    nu, l_nu = mond_nu_and_dln(g_tot / A0_MOND, kind=kind)
    l_mu = np.maximum(-l_nu / np.maximum(1.0 + l_nu, 1e-6), 0.0)
    ext_frac = (g_ext_arr * g_ext_arr) / (g_tot * g_tot)
    l_eff = l_mu * ext_frac
    ang_fac = np.where(l_eff > 1e-6, np.arcsin(np.sqrt(l_eff / (1.0 + l_eff))) / np.sqrt(l_eff), 1.0 - l_eff / 3.0)
    return np.sqrt(np.maximum(nu * ang_fac, 1.0))


def build_orbital_templates(n_template, alpha_e=1.0, circular=False, seed=RANDOM_SEED):
    rng = np.random.default_rng(seed)
    if circular:
        e = np.zeros(n_template, dtype=float)
    else:
        u = rng.random(n_template)
        e = np.clip(np.power(u, 1.0 / (alpha_e + 1.0)), 0.0, 0.995)

    M = rng.uniform(0.0, 2.0 * np.pi, n_template)
    E = np.where(e < 0.8, M, np.pi)
    for _ in range(16):
        E -= (E - e * np.sin(E) - M) / (1.0 - e * np.cos(E))
    if np.max(np.abs(E - e*np.sin(E)-M)) > 1e-10:
        raise ArithmeticError("Kepler equation did not converge")

    cosE, sinE = np.cos(E), np.sin(E)
    sq = np.sqrt(np.maximum(1.0 - e * e, 1e-12))
    r_over_a = 1.0 - e * cosE
    x_orb, y_orb = cosE - e, sq * sinE
    vx_orb, vy_orb = -sinE / r_over_a, sq * cosE / r_over_a

    cos_i = rng.uniform(-1.0, 1.0, n_template)
    sin_i = np.sqrt(np.maximum(1.0 - cos_i * cos_i, 0.0))
    omega = rng.uniform(0.0, 2.0 * np.pi, n_template)
    Omega = rng.uniform(0.0, 2.0 * np.pi, n_template)
    co, so, cO, sO = np.cos(omega), np.sin(omega), np.cos(Omega), np.sin(Omega)

    Px, Qx = cO * co - sO * so * cos_i, -cO * so - sO * co * cos_i
    Py, Qy = sO * co + cO * so * cos_i, -sO * so + cO * co * cos_i
    Pz, Qz = so * sin_i, co * sin_i

    s_proj = np.maximum(np.hypot(Px * x_orb + Qx * y_orb, Py * x_orb + Qy * y_orb), 1e-4)
    scale_s = np.sqrt(s_proj)
    return {
        "qx": (Px * vx_orb + Qx * vy_orb) * scale_s,
        "qy": (Py * vx_orb + Qy * vy_orb) * scale_s,
        "qz": (Pz * vx_orb + Qz * vy_orb) * scale_s,
        "r3_over_s": r_over_a / s_proj,
        "sqrt_s_over_a": scale_s,
    }


def build_carrier(cs):
    sep = cs["sep_AU"].to_numpy(float)
    vcirc = cs["v_circ_spec"].to_numpy(float)
    dist = cs["dist_pc"].to_numpy(float)
    scale = 4.740470463533349e-3 * dist
    c11 = np.maximum(cs["dpm_var_ra"].to_numpy(float) * scale * scale, 1e-30)
    c22 = np.maximum(cs["dpm_var_dec"].to_numpy(float) * scale * scale, 1e-30)
    maxcov = 0.999 * np.sqrt(c11 * c22)
    c12 = np.clip(cs["dpm_cov_ra_dec"].to_numpy(float) * scale * scale, -maxcov, maxcov)
    l11 = np.sqrt(c11)
    l21 = c12 / l11
    l22 = np.sqrt(np.maximum(c22 - l21 * l21, 0.0))
    m1 = cs["mass_flame_spec1"].to_numpy(float)
    m2 = cs["mass_flame_spec2"].to_numpy(float)
    drv_err = np.hypot(cs["radial_velocity_error1"].to_numpy(float), cs["radial_velocity_error2"].to_numpy(float))
    z_pc = cs["abs_z_pc"].to_numpy(float)
    return {
        "sep": sep,
        "vcirc": vcirc,
        "sig_vt": cs["sig_vt_spec"].to_numpy(float),
        "l11": l11,
        "l21": l21,
        "l22": l22,
        "drv_err": drv_err,
        "m1": m1,
        "m2": m2,
        "mtot": m1 + m2,
        "z_pc": z_pc,
        "dist": dist,
        "g_N": cs["g_N"].to_numpy(float),
        "g_ext": mcmillan_g_ext_si(z_pc),
    }


def simulate_full_model(
    carrier, templates, boost_fn, sep_edges, gn_edges, n_real=128, triple_frac=0.0, seed=RANDOM_SEED, *, require_rv=True, moments_only=False, trace=None, host="first"
):
    """Selection-aware 3D forward simulation returning:
      - 8-bin separation and g_N noise-corrected RMS curves
      - 5-statistic outer/inner distribution ratios (median, q80, q90, q95, RMS)
      - v_tilde < 1.5 truncated outer/inner ratio & predicted frac(v >= 1.5)
      - per-pair mean x2 for equal-distance |Z| predictions
    Uses the consistent Step 030/033 hierarchical-triple physics (log-uniform a_in
    in [0.05, 50] AU, mass ratio q in [0.1, 0.8], photocenter reflex velocity filtered
    by RV and 66-month RUWE/acceleration criteria).
    """
    rng = np.random.default_rng(seed)
    if host not in ("first", "random", "second"):
        raise ValueError(host)
    host_rng = np.random.default_rng(seed + 2000003)
    triple_rng = np.random.default_rng(seed + 1000003)
    n = len(carrier["sep"])
    n_tpl = len(templates["qx"])
    sep_bin_idx = np.digitize(carrier["sep"], sep_edges) - 1
    gn_bin_idx = np.digitize(carrier["g_N"], gn_edges) - 1
    n_sb, n_gb = len(sep_edges)-1, len(gn_edges)-1
    pair_x2_sum, pair_cnt = np.zeros(n), np.zeros(n)
    m_in, m_out = carrier["sep"] < 1000, carrier["sep"] >= 10000
    if not moments_only:
        endpoints = [np.empty((n_real,mask.sum())) for mask in (m_in,m_out)]
    for r in range(n_real):
        idx = rng.integers(0, n_tpl, n)
        qx, qy, qz = templates["qx"][idx], templates["qy"][idx], templates["qz"][idx]
        r3_au = carrier["sep"] * templates["r3_over_s"][idx]

        boost = boost_fn(carrier, r3_au)
        vx = boost * qx * carrier["vcirc"]
        vy = boost * qy * carrier["vcirc"]
        vz = boost * qz * carrier["vcirc"]

        flagged_trip = np.zeros(n, dtype=bool)
        is_trip = np.zeros(n,dtype=bool)
        if triple_frac > 0.0:
            is_trip = triple_rng.random(n) < triple_frac
            n_t = int(np.sum(is_trip))
            if n_t > 0:
                # Unified 66-month Gaia DR4 hierarchical-triple physics (identical to Step 030):
                # photometric mass blending, circular-orbit 66-month PM transfer approximation, primary RV reflex,
                # and true denominator rejection of DR4-flagged multiples.
                m1_t = np.maximum(carrier["m1"][is_trip], 0.08)
                m2_t = np.maximum(carrier["m2"][is_trip], 0.08)
                if host != "first":
                    swap = host_rng.random(n_t) < (0.5 if host=="random" else 1.)
                    m1_t, m2_t = np.where(swap,m2_t,m1_t), np.where(swap,m1_t,m2_t)
                q_in = triple_rng.uniform(0.1, 0.8, n_t)
                m1_phot = m1_t * np.power(1.0 + np.power(q_in, 3.5), 1.0 / 3.5)
                mb = np.sqrt((m1_t * (1.0 + q_in) + m2_t) / np.maximum(m1_phot + m2_t, 1e-12))
                vx[is_trip] *= mb
                vy[is_trip] *= mb
                vz[is_trip] *= mb

                log_amax = np.minimum(np.log10(50.0), np.log10(np.maximum(0.1 * carrier["sep"][is_trip], 0.06)))
                a_in = 10.0 ** (np.log10(0.05) + triple_rng.random(n_t) * np.maximum(log_amax - np.log10(0.05), 0.01))
                idx_in = triple_rng.integers(0, n_tpl, n_t)
                vc_in = np.sqrt(G_SI * m1_t * (1.0 + q_in) * M_SUN / (np.maximum(a_in, 1e-4) * AU_M)) / 1000.0
                vc_in /= templates["sqrt_s_over_a"][idx_in]
                vin_x = templates["qx"][idx_in] * vc_in
                vin_y = templates["qy"][idx_in] * vc_in
                vin_z = templates["qz"][idx_in] * vc_in

                f_mass = q_in / (1.0 + q_in)
                f_lum = (q_in ** 3.5) / (1.0 + q_in ** 3.5)
                delta_f = np.abs(f_mass - f_lum)
                p_yr = np.sqrt((a_in ** 3) / np.maximum(m1_t * (1.0 + q_in), 0.1))
                t_obs_yr = 5.5
                u_avg = np.pi * t_obs_yr / np.maximum(p_yr, 1e-4)
                att_pm = np.where(
                    u_avg < 1e-3,
                    1.0 - (u_avg * u_avg) / 10.0,
                    np.abs(3.0 * (np.sin(u_avg) - u_avg * np.cos(u_avg)) / (u_avg ** 3)),
                )
                att_pm = np.clip(att_pm, 0.0, 1.0)

                ang_sep = a_in / np.maximum(carrier["dist"][is_trip], 1.0)
                wob_mas = 1000.0 * delta_f * ang_sep
                k1_kms = f_mass * np.abs(vin_z)
                flagged_t = (
                    (ang_sep > 0.10)
                    | ((p_yr >= 0.08) & (p_yr <= 15.0) & (wob_mas > 0.25))
                    | ((p_yr > 15.0) & (p_yr <= 40.0) & (wob_mas * (t_obs_yr / p_yr) ** 2 > 0.25))
                    | ((p_yr <= 12.0) & (k1_kms > 2.0))
                )
                flagged_trip[is_trip] = flagged_t
                vx[is_trip] += delta_f * att_pm * vin_x
                vy[is_trip] += delta_f * att_pm * vin_y
                vz[is_trip] += f_mass * vin_z

        z1, z2, z3 = rng.standard_normal(n), rng.standard_normal(n), rng.standard_normal(n)
        vx_obs = vx + carrier["l11"] * z1
        vy_obs = vy + carrier["l21"] * z1 + carrier["l22"] * z2
        vz_obs = vz + carrier["drv_err"] * z3

        vt_obs = np.hypot(vx_obs, vy_obs) / carrier["vcirc"]
        keep5 = (~flagged_trip) & (vt_obs < 5.0)
        if require_rv:
            keep5 &= np.abs(vz_obs) < 2.0 * carrier["vcirc"]
        x2 = vt_obs**2-carrier["sig_vt"]**2
        if trace is not None:
            trace(vt_obs,keep5,is_trip,flagged_trip)
        pair_x2_sum += np.where(keep5,x2,0.)
        pair_cnt += keep5
        if not moments_only:
            for draws,mask in zip(endpoints,(m_in,m_out)):
                draws[r] = np.where(keep5[mask],vt_obs[mask],np.nan)

    if (pair_cnt == 0).any():
        raise RuntimeError("Zero accepted draws for a carrier. Increase n_real.")
    pm = pair_x2_sum / pair_cnt
    if moments_only:
        return pm
    def conditional_rms(mask):
        return float(np.sqrt(max(np.mean(pm[mask]), 1e-8))) if mask.any() else np.nan
    sep_rms = np.array([conditional_rms(sep_bin_idx == b) for b in range(n_sb)])
    gn_rms = np.array([conditional_rms(gn_bin_idx == b) for b in range(n_gb)])
    rms_in5, rms_out5 = conditional_rms(m_in), conditional_rms(m_out)
    from scripts.utils.conditional_draws import matrix_summary
    inner, outer = [matrix_summary(draws,carrier["sig_vt"][mask])
                    for draws,mask in zip(endpoints,(m_in,m_out))]
    five_ratios = {k:float(outer[k]/inner[k]) for k in STAT_NAMES}
    return {
        "absolute_inner": inner, "absolute_outer": outer,
        "sep_rms": sep_rms,
        "gn_rms": gn_rms,
        "outer_inner_ratio": rms_out5 / rms_in5,
        "outer_inner_ratio_v1p5": outer["core"]/inner["core"],
        "pred_frac_out_ge1p5": outer["tail"],
        "five_ratios": five_ratios,
        "pair_mean_x2": pair_x2_sum / np.maximum(pair_cnt, 1.0),
    }


def compute_observed_binned_and_cov(cs, col_x, edges, n_boot=4000, seed=RANDOM_SEED):
    rng = np.random.default_rng(seed)
    x = cs[col_x].to_numpy(float)
    v = cs["vt_spec_pcorr"].to_numpy(float)
    s = cs["sig_vt_spec"].to_numpy(float)
    nb = len(edges) - 1

    obs, counts, med_x = np.zeros(nb), np.zeros(nb, dtype=int), np.zeros(nb)
    boot_mat = np.zeros((n_boot, nb))
    for b in range(nb):
        m = (x >= edges[b]) & (x < edges[b + 1])
        vb, sb = v[m], s[m]
        counts[b] = int(len(vb))
        med_x[b] = float(np.median(x[m])) if len(vb) > 0 else np.nan
        obs[b] = rms_noise_corr(vb, sb)
        idx = rng.integers(0, len(vb), (n_boot, len(vb)))
        x2_b = np.mean(vb[idx] ** 2 - sb[idx] ** 2, axis=1)
        boot_mat[:, b] = np.sqrt(np.maximum(x2_b, 1e-8))
    cov = np.cov(boot_mat, rowvar=False)
    return obs, np.sqrt(np.diag(cov)), cov, boot_mat, counts, med_x


def compute_observed_five_ratios_and_cov(cs, n_boot=4000, seed=RANDOM_SEED + 77):
    rng = np.random.default_rng(seed)
    inn = cs[cs["sep_AU"] < 1000.0]
    out = cs[cs["sep_AU"] >= 10000.0]
    vi, si = inn["vt_spec_pcorr"].to_numpy(float), inn["sig_vt_spec"].to_numpy(float)
    vo, so = out["vt_spec_pcorr"].to_numpy(float), out["sig_vt_spec"].to_numpy(float)
    obs = np.array([
        np.median(vo) / np.median(vi),
        np.quantile(vo, 0.80) / np.quantile(vi, 0.80),
        np.quantile(vo, 0.90) / np.quantile(vi, 0.90),
        np.quantile(vo, 0.95) / np.quantile(vi, 0.95),
        rms_noise_corr(vo, so) / rms_noise_corr(vi, si),
    ])
    boot = np.zeros((n_boot, 5))
    for k in range(n_boot):
        bi = rng.integers(0, len(vi), len(vi))
        bo = rng.integers(0, len(vo), len(vo))
        vbi, sbi = vi[bi], si[bi]
        vbo, sbo = vo[bo], so[bo]
        boot[k, 0] = np.median(vbo) / np.median(vbi)
        boot[k, 1] = np.quantile(vbo, 0.80) / np.quantile(vbi, 0.80)
        boot[k, 2] = np.quantile(vbo, 0.90) / np.quantile(vbi, 0.90)
        boot[k, 3] = np.quantile(vbo, 0.95) / np.quantile(vbi, 0.95)
        boot[k, 4] = rms_noise_corr(vbo, sbo) / rms_noise_corr(vbi, sbi)
    cov = np.cov(boot, rowvar=False)
    return obs, cov, boot


def score_five_ratios(pred_dict, obs_vec, cov5, boot5, n_params=0):
    pred_vec = np.array([pred_dict[k] for k in STAT_NAMES], dtype=float)
    diff = pred_vec - obs_vec
    cov_inv = np.linalg.inv(cov5)
    c2 = float(diff @ cov_inv @ diff)
    dof = max(5 - n_params, 1)
    p_cov = float(chi2_dist.sf(c2, dof))
    centered = boot5 - np.mean(boot5, axis=0, keepdims=True)
    d2_b = np.einsum("ij,jk,ik->i", centered, cov_inv, centered)
    p_boot = float(np.mean(d2_b >= c2))
    return {"chi2_cov_5stat": c2, "dof": int(dof), "p_cov": p_cov, "p_boot": p_boot}


def score_ratio_profile(pred, obs, boot_mat, n_params=0, ref_bins=(0, 1)):
    """Normalize pred and obs by the inner screened baseline (bins ref_bins) and score
    the remaining 6 transition+outer bins using the FULL 6x6 empirical bootstrap
    covariance matrix (which explicitly captures the shared-baseline correlation)."""
    obs_base = np.mean(obs[list(ref_bins)])
    pred_base = np.mean(pred[list(ref_bins)])
    obs_rel = obs / obs_base
    pred_rel = pred / pred_base
    boot_base = np.mean(boot_mat[:, list(ref_bins)], axis=1, keepdims=True)
    boot_rel = boot_mat / boot_base

    use = [i for i in range(len(obs)) if i not in ref_bins]
    o_u, p_u, b_u = obs_rel[use], pred_rel[use], boot_rel[:, use]
    cov_u = np.cov(b_u, rowvar=False)
    cov_inv = np.linalg.inv(cov_u)
    diff = p_u - o_u
    chi2_val = float(diff @ cov_inv @ diff)
    dof = max(len(use) - n_params, 1)
    p_cov = float(chi2_dist.sf(chi2_val, dof))
    centered = b_u - np.mean(b_u, axis=0, keepdims=True)
    d2_boot = np.einsum("ij,jk,ik->i", centered, cov_inv, centered)
    p_boot = float(np.mean(d2_boot >= chi2_val))
    return {
        "obs_rel": obs_rel.tolist(),
        "pred_rel": pred_rel.tolist(),
        "err_rel": np.sqrt(np.diag(np.cov(boot_rel, rowvar=False))).tolist(),
        "chi2_shape_6dof": chi2_val,
        "dof": int(dof),
        "p_cov": p_cov,
        "p_boot": p_boot,
        "ratio_covariance": cov_u.tolist(),
        "cov_condition_number": float(np.linalg.cond(cov_u)),
        "cov_min_eigenvalue": float(np.linalg.eigvalsh(cov_u)[0]),
    }


def compute_strictly_disjoint_env_channel(ids_exclude, step031, step032, templates, resp, n_boot=3000, templates_super=None, quadrature=None, additional=None, return_design=False):
    """Channel 2: Strictly source_id-deduplicated Step 029/032 matched environmental |Z|
    differential (2-4, 4-8, 8-16 kAU) on strat50k with ZERO pairs or stars overlapping Step 035.
    Computes exact 3x3 empirical bootstrap covariance matrix AND forward-simulates every
    model through the exact disjoint carrier sample."""
    strat = pd.read_parquet(PROJECT_ROOT / "data" / "processed" / "kinematic_results.parquet")
    id1 = "dr3_source_id1" if "dr3_source_id1" in strat.columns else "source_id1"
    id2 = "dr3_source_id2" if "dr3_source_id2" in strat.columns else "source_id2"
    pair_excl = {frozenset((int(a), int(b))) for a, b in ids_exclude}
    star_excl = {int(s) for pair in ids_exclude for s in pair}
    is_ov = np.array([
        (frozenset((int(a), int(b))) in pair_excl) or (int(a) in star_excl) or (int(b) in star_excl)
        for a, b in zip(strat[id1], strat[id2])
    ])
    sd = strat[~is_ov].copy()
    m_env = (
        (sd["mass_total"] >= 0.8) & (sd["mass_total"] <= 2.2)
        & (sd["noise_to_vcirc"] < 0.10)
        & (sd["v_tilde_uncorrected"] < 5.0)
        & np.isfinite(sd["mass1_corr"]) & np.isfinite(sd["mass2_corr"])
    )
    se = sd[m_env].copy().reset_index(drop=True)
    se["abs_z_pc"] = np.abs(se["Z_gc"]) * 1000.0
    se["x2"] = se["v_tilde_uncorrected"] ** 2 - se["noise_to_vcirc"] ** 2
    w_all = se["sampling_weight"].to_numpy(float) if "sampling_weight" in se.columns else np.ones(len(se))

    # Masks for baseline (0.5-1 kAU) and 3 responsive bins (2-4, 4-8, 8-16 kAU)
    z_lo = se["abs_z_pc"].to_numpy(float) < 100.0
    z_hi = se["abs_z_pc"].to_numpy(float) > 150.0
    sep = se["sep_AU"].to_numpy(float)
    x2 = se["x2"].to_numpy(float)

    def wrms_from_x2(x2_arr, mask):
        w = w_all[mask]
        return float(np.sqrt(np.maximum(np.sum(w * x2_arr[mask]) / np.maximum(np.sum(w), 1e-12), 1e-8)))

    m_lo_b = z_lo & (sep >= 500.0) & (sep < 1000.0)
    m_hi_b = z_hi & (sep >= 500.0) & (sep < 1000.0)
    m_lo_bins = [z_lo & (sep >= ENV_EDGES[i]) & (sep < ENV_EDGES[i + 1]) for i in range(3)]
    m_hi_bins = [z_hi & (sep >= ENV_EDGES[i]) & (sep < ENV_EDGES[i + 1]) for i in range(3)]

    def did_vec(x2_arr):
        b_lo = wrms_from_x2(x2_arr, m_lo_b)
        b_hi = wrms_from_x2(x2_arr, m_hi_b)
        return np.array([
            (wrms_from_x2(x2_arr, m_hi_bins[i]) - b_hi) - (wrms_from_x2(x2_arr, m_lo_bins[i]) - b_lo)
            for i in range(3)
        ])

    obs_did = did_vec(x2)
    # Full 3x3 bootstrap covariance accounting for shared baseline bins!
    rng = np.random.default_rng(RANDOM_SEED + 888)
    idx_lo_b = np.where(m_lo_b)[0]
    idx_hi_b = np.where(m_hi_b)[0]
    idx_lo_k = [np.where(m)[0] for m in m_lo_bins]
    idx_hi_k = [np.where(m)[0] for m in m_hi_bins]

    boot_did = np.zeros((n_boot, 3))
    for b in range(n_boot):
        ilb = rng.choice(idx_lo_b, len(idx_lo_b), replace=True)
        ihb = rng.choice(idx_hi_b, len(idx_hi_b), replace=True)
        r_lb = np.sqrt(np.maximum(np.sum(w_all[ilb] * x2[ilb]) / np.sum(w_all[ilb]), 1e-8))
        r_hb = np.sqrt(np.maximum(np.sum(w_all[ihb] * x2[ihb]) / np.sum(w_all[ihb]), 1e-8))
        for k in range(3):
            ilk = rng.choice(idx_lo_k[k], len(idx_lo_k[k]), replace=True)
            ihk = rng.choice(idx_hi_k[k], len(idx_hi_k[k]), replace=True)
            r_lk = np.sqrt(np.maximum(np.sum(w_all[ilk] * x2[ilk]) / np.sum(w_all[ilk]), 1e-8))
            r_hk = np.sqrt(np.maximum(np.sum(w_all[ihk] * x2[ihk]) / np.sum(w_all[ihk]), 1e-8))
            boot_did[b, k] = (r_hk - r_hb) - (r_lk - r_lb)
    cov_did = np.cov(boot_did, rowvar=False)

    # Forward-simulate models on the exact disjoint environmental carrier
    use_env = m_lo_b | m_hi_b | m_lo_bins[0] | m_lo_bins[1] | m_lo_bins[2] | m_hi_bins[0] | m_hi_bins[1] | m_hi_bins[2]
    se_u = se[use_env].copy().reset_index(drop=True)
    z_lo_u = se_u["abs_z_pc"].to_numpy(float) < 100.0
    z_hi_u = se_u["abs_z_pc"].to_numpy(float) > 150.0
    sep_u = se_u["sep_AU"].to_numpy(float)
    w_u = se_u["sampling_weight"].to_numpy(float) if "sampling_weight" in se_u.columns else np.ones(len(se_u))
    mtot_u = (se_u["mass1_corr"] + se_u["mass2_corr"]).to_numpy(float)
    rstar_u = step031.rstar_au(mtot_u)
    gext_u = mcmillan_g_ext_si(se_u["abs_z_pc"].to_numpy(float))
    vcirc_u = se_u["v_circ_newton"].to_numpy(float)
    sig_u = se_u["noise_to_vcirc"].to_numpy(float)
    dist_u = se_u["dist_pc"].to_numpy(float)
    scale_u = 4.740470463533349e-3 * dist_u
    c11 = np.maximum(se_u["dpm_var_ra"].to_numpy(float) * scale_u * scale_u, 1e-30)
    c22 = np.maximum(se_u["dpm_var_dec"].to_numpy(float) * scale_u * scale_u, 1e-30)
    c12 = np.clip(se_u["dpm_cov_ra_dec"].to_numpy(float) * scale_u * scale_u, -0.999 * np.sqrt(c11 * c22), 0.999 * np.sqrt(c11 * c22))
    l11 = np.sqrt(c11)
    l21 = c12 / l11
    l22 = np.sqrt(np.maximum(c22 - l21 * l21, 0.0))

    m_lb_u = z_lo_u & (sep_u >= 500.0) & (sep_u < 1000.0)
    m_hb_u = z_hi_u & (sep_u >= 500.0) & (sep_u < 1000.0)
    m_lk_u = [z_lo_u & (sep_u >= ENV_EDGES[i]) & (sep_u < ENV_EDGES[i + 1]) for i in range(3)]
    m_hk_u = [z_hi_u & (sep_u >= ENV_EDGES[i]) & (sep_u < ENV_EDGES[i + 1]) for i in range(3)]

    env_carrier = dict(sep=sep_u, vcirc=vcirc_u, sig_vt=sig_u, l11=l11, l21=l21, l22=l22,
                       drv_err=np.zeros_like(sep_u), m1=se_u["mass1_corr"].to_numpy(float),
                       m2=se_u["mass2_corr"].to_numpy(float), dist=dist_u, g_N=G_SI*M_SUN*mtot_u/(AU_M*sep_u)**2)
    if return_design:
        return se_u, env_carrier

    def sim_env_did(boost_fn_u, tpl_use=None, triple_frac=0.0):
        x2_m = simulate_full_model(env_carrier, templates if tpl_use is None else tpl_use,
            lambda c, r3: boost_fn_u(r3), SEP_EDGES, GN_EDGES, n_real=512,
            seed=RANDOM_SEED+901, triple_frac=triple_frac, require_rv=False, moments_only=True)
        b_lo = float(np.sqrt(np.maximum(np.sum(w_u[m_lb_u] * x2_m[m_lb_u]) / np.sum(w_u[m_lb_u]), 1e-8)))
        b_hi = float(np.sqrt(np.maximum(np.sum(w_u[m_hb_u] * x2_m[m_hb_u]) / np.sum(w_u[m_hb_u]), 1e-8)))
        return np.array([
            (float(np.sqrt(np.maximum(np.sum(w_u[m_hk_u[i]] * x2_m[m_hk_u[i]]) / np.sum(w_u[m_hk_u[i]]), 1e-8))) - b_hi)
            - (float(np.sqrt(np.maximum(np.sum(w_u[m_lk_u[i]] * x2_m[m_lk_u[i]]) / np.sum(w_u[m_lk_u[i]]), 1e-8))) - b_lo)
            for i in range(3)
        ])

    u_sol = np.full(len(sep_u), U0_SOLAR_BENCHMARK)
    u_const35 = np.full(len(sep_u), U0_MIDPLANE_CALIBRATED)
    u_p50 = step032.u0_density_mapping(se_u["abs_z_pc"].to_numpy(float), 0.5, U0_MIDPLANE_CALIBRATED, Z_ANCHOR_PC)
    u_p67 = step032.u0_density_mapping(se_u["abs_z_pc"].to_numpy(float), 2.0 / 3.0, U0_MIDPLANE_CALIBRATED, Z_ANCHOR_PC)

    if templates_super is None:
        templates_super = build_orbital_templates(len(templates["qx"]), alpha_e=1.5, seed=RANDOM_SEED+902)
    env_preds = {
        "newton_thermal": sim_env_did(lambda r3: np.ones_like(r3)),
        "newton_superthermal": sim_env_did(lambda r3: np.ones_like(r3), tpl_use=templates_super),
        "newton_triples_20pct": sim_env_did(lambda r3: np.ones_like(r3), triple_frac=0.2),
        "mond_efe_standard": sim_env_did(lambda r3: mond_efe_velocity_boost(G_SI * (mtot_u * M_SUN) / ((r3 * AU_M) ** 2), gext_u, "standard", True)),
        "mond_efe_rar": sim_env_did(lambda r3: mond_efe_velocity_boost(G_SI * (mtot_u * M_SUN) / ((r3 * AU_M) ** 2), gext_u, "rar", True)),
        "mond_efe_simple": sim_env_did(lambda r3: mond_efe_velocity_boost(G_SI * (mtot_u * M_SUN) / ((r3 * AU_M) ** 2), gext_u, "simple", True)),
        "tep_solar_u0_0p1629": sim_env_did(lambda r3: np.sqrt(1.0 + 2.0 * y_oriented_screened_vec(resp, np.maximum(r3 / rstar_u, 1e-4), u_sol))),
        "tep_constant_u0_0p35": sim_env_did(lambda r3: np.sqrt(1.0 + 2.0 * y_oriented_screened_vec(resp, np.maximum(r3 / rstar_u, 1e-4), u_const35))),
        "tep_3d_galactic_p50": sim_env_did(lambda r3: np.sqrt(1.0 + 2.0 * y_oriented_screened_vec(resp, np.maximum(r3 / rstar_u, 1e-4), u_p50))),
        "tep_3d_galactic_p67": sim_env_did(lambda r3: np.sqrt(1.0 + 2.0 * y_oriented_screened_vec(resp, np.maximum(r3 / rstar_u, 1e-4), u_p67))),
    }

    if quadrature is not None:
        uq = quadrature(se_u["abs_z_pc"].to_numpy(float))
        env_preds["tep_3d_quadrature_oos"] = sim_env_did(
            lambda r3: np.sqrt(1+2*y_oriented_screened_vec(resp, np.maximum(r3/rstar_u,1e-4), uq)))

    diagnostics = {}
    if additional is not None:
        from scripts.utils.dr4_validation import environmental_checks
        diagnostics = environmental_checks(se_u,RANDOM_SEED+888,n_boot)
        for name, (_,boost,frac,_) in additional(env_carrier,se_u.abs_z_pc.to_numpy()).items():
            env_preds[name] = sim_env_did(lambda r:boost(env_carrier,r),triple_frac=frac)
    cov_inv = np.linalg.inv(cov_did)
    centered = boot_did - np.mean(boot_did, axis=0, keepdims=True)
    d2_b = np.einsum("ij,jk,ik->i", centered, cov_inv, centered)
    w_common = cov_inv @ np.ones(3)
    w_common /= w_common.sum()
    common_se = np.sqrt(w_common @ cov_did @ w_common)
    env_scores = {}
    for k, pred in env_preds.items():
        diff = pred - obs_did
        c2 = float(diff @ cov_inv @ diff)
        env_scores[k] = {
            "pred_did_2_4_8_16kAU": pred.tolist(),
            "mean_pred": float(np.mean(pred)),
            "chi2_cov_3dof": c2,
            "p_cov": float(chi2_dist.sf(c2, 3)),
            "p_boot": float(np.mean(d2_b >= c2)),
        }
    return {
        "covariance": cov_did.tolist(), "diagnostics": diagnostics,
        "common_contrast": dict(estimate=float(w_common @ obs_did), se=float(common_se),
                                weights=w_common.tolist(), exploratory=True),
        "n_excluded_overlap": int(np.sum(is_ov)),
        "n_disjoint_env_systems": int(len(se_u)),
        "obs_did_2_4_8_16kAU": obs_did.tolist(),
        "obs_err_2_4_8_16kAU": np.sqrt(np.diag(cov_did)).tolist(),
        "obs_mean_2to16kAU": float(np.mean(obs_did)),
        "cov_condition_number": float(np.linalg.cond(cov_did)),
        "cov_min_eigenvalue": float(np.linalg.eigvalsh(cov_did)[0]),
        "models": env_scores,
    }


def run_step_035():
    print_status("Step 035: Multi-Model Acceleration-Domain and Conservation Validation in Gaia DR4", "TITLE")

    step031 = load_module("step_031_embedded_response_forward", "step_031_embedded_response_forward.py")
    step032 = load_module("step_032_environmental_forward_control", "step_032_environmental_forward_control.py")

    df_raw = pd.read_parquet(PROJECT_ROOT / "data" / "processed" / "kinematic_results_expanded_rv.parquet")
    df = apply_exact_3d_perspective_correction(df_raw)

    # Merge live DR4 NSS multiplicity flags (nss_two_body_orbit, nss_non_linear_spectro, and true third-star nss_resolved_pair)
    nss_path = PROJECT_ROOT / "data" / "processed" / "gaia_dr4_spec_rv_nss_flags.parquet"
    rp_pairs_path = PROJECT_ROOT / "data" / "processed" / "gaia_dr4_deep_nss_rp_pairs_cache.parquet"
    if nss_path.exists():
        df_nss = pd.read_parquet(nss_path)
        tbo_set = set(df_nss.loc[df_nss["in_nss_two_body_orbit"], "source_id"].astype(np.int64))
        nls_set = set(df_nss.loc[df_nss["in_nss_non_linear_spectro"], "source_id"].astype(np.int64))
        rp_set = set(df_nss.loc[df_nss["in_nss_resolved_pair"], "source_id"].astype(np.int64))
    else:
        tbo_set, nls_set, rp_set = set(), set(), set()
    rp_partners = {}
    if rp_pairs_path.exists():
        rp_df = pd.read_parquet(rp_pairs_path)
        for a_id, b_id in zip(rp_df["source_id"].astype(np.int64), rp_df["source_id_secondary"].astype(np.int64)):
            rp_partners.setdefault(int(a_id), set()).add(int(b_id))
            rp_partners.setdefault(int(b_id), set()).add(int(a_id))

    rv_ok = (
        np.isfinite(df["radial_velocity1"]) & np.isfinite(df["radial_velocity2"])
        & np.isfinite(df["radial_velocity_error1"]) & np.isfinite(df["radial_velocity_error2"])
    )
    drv = np.abs(df["radial_velocity1"] - df["radial_velocity2"])
    drv_err = np.hypot(df["radial_velocity_error1"], df["radial_velocity_error2"])
    plx_sig = np.abs(df["parallax1"] - df["parallax2"]) / np.hypot(df["parallax_error1"], df["parallax_error2"])

    conf_spec = (
        rv_ok
        & (drv_err < 1.0)
        & (drv < 2.0 * df["v_circ_spec"])
        & (plx_sig < 3.0)
        & np.isfinite(df["mass_total_flame"])
        & (df["mass_flame_spec1"] > 0.1) & (df["mass_flame_spec2"] > 0.1)
        & (df["vt_spec_pcorr"] < 5.0)
        & (df["sep_AU"] >= SEP_EDGES[0]) & (df["sep_AU"] < SEP_EDGES[-1])
    )
    cs = df[conf_spec].copy().reset_index(drop=True)
    id1_s = cs["dr3_source_id1"].astype(np.int64)
    id2_s = cs["dr3_source_id2"].astype(np.int64)
    cs["in_tbo"] = id1_s.isin(tbo_set) | id2_s.isin(tbo_set)
    cs["in_nls"] = id1_s.isin(nls_set) | id2_s.isin(nls_set)
    if rp_partners:
        cs["in_rp"] = [
            bool(len(rp_partners.get(int(a), set()) - {int(b)}) > 0 or len(rp_partners.get(int(b), set()) - {int(a)}) > 0)
            for a, b in zip(id1_s, id2_s)
        ]
    else:
        cs["in_rp"] = id1_s.isin(rp_set) | id2_s.isin(rp_set)
    cs["in_accel"] = (cs["nss_accel_sig1"].fillna(0) > 0) | (cs["nss_accel_sig2"].fillna(0) > 0)
    ids_35 = set(zip(id1_s, id2_s))

    print_status(
        f"RV-confirmed mass_flame_spec + 3D perspective-corrected sample: N = {len(cs):,} "
        f"(inner <1k: {(cs['sep_AU']<1000).sum():,}, mid 1-10k: {((cs['sep_AU']>=1000)&(cs['sep_AU']<10000)).sum():,}, "
        f"outer >=10k: {(cs['sep_AU']>=10000).sum():,})",
        "INFO",
    )

    obs_sep, err_sep, cov_sep, boot_sep, cnt_sep, med_sep = compute_observed_binned_and_cov(
        cs, "sep_AU", SEP_EDGES, n_boot=4000, seed=RANDOM_SEED
    )
    obs_gn, err_gn, cov_gn, boot_gn, cnt_gn, med_gn = compute_observed_binned_and_cov(
        cs, "g_N", GN_EDGES, n_boot=4000, seed=RANDOM_SEED + 1
    )
    obs_5stat, cov_5stat, boot_5stat = compute_observed_five_ratios_and_cov(cs, n_boot=4000, seed=RANDOM_SEED + 2)

    # Also evaluate strictly distance-matched d < 450 pc sample!
    cs450 = cs[cs["dist_pc"] < 450.0].copy().reset_index(drop=True)
    obs_gn450, err_gn450, cov_gn450, boot_gn450, cnt_gn450, med_gn450 = compute_observed_binned_and_cov(
        cs450, "g_N", GN_EDGES, n_boot=4000, seed=RANDOM_SEED + 3
    )

    tpl_thermal = build_orbital_templates(400_000, alpha_e=1.0, circular=False, seed=RANDOM_SEED + 10)
    tpl_super = build_orbital_templates(400_000, alpha_e=1.3, circular=False, seed=RANDOM_SEED + 11)
    tpl_circ = build_orbital_templates(400_000, alpha_e=1.0, circular=True, seed=RANDOM_SEED + 12)
    carrier = build_carrier(cs)
    carrier450 = build_carrier(cs450)
    resp = step031.EmbeddedResponse()
    rstar_tot = step031.rstar_au(carrier["mtot"])
    rstar_tot450 = step031.rstar_au(carrier450["mtot"])

    def make_tep_fn(u_mid, p_exp, rstar_arr):
        def _fn(car, r3_au):
            u_arr = step032.u0_density_mapping(car["z_pc"], p_exp, u_mid, Z_ANCHOR_PC)
            yb = y_oriented_screened_vec(resp, np.maximum(r3_au / rstar_arr, 1e-4), u_arr)
            return np.sqrt(1.0 + 2.0 * yb)
        return _fn

    def make_mond_fn(kind, include_dilation=True):
        def _fn(car, r3_au):
            g_n3 = G_SI * (car["mtot"] * M_SUN) / ((r3_au * AU_M) ** 2)
            return mond_efe_velocity_boost(g_n3, car["g_ext"], kind=kind, include_dilation=include_dilation)
        return _fn

    def boost_newton(car, r3_au):
        return np.ones_like(r3_au)

    # Parameter counts k counted transparently:
    #   Newton (k=0), MOND+EFE (k=0), Fixed Paper 0/13 Solar u0=0.1629 (k=0),
    #   Triples (k=1: f_triple), Constant u0=0.35 (k=1: u_mid),
    #   3D-Galactic TEP u_mid=0.35 + DR3-fixed p=1/2 (k=1),
    #   3D-Galactic TEP u_mid=0.35 + p=2/3 (k=2).
    model_specs = [
        ("newton_thermal", "Newtonian gravity (thermal f(e)=2e)", tpl_thermal, boost_newton, boost_newton, 0.0, 0),
        ("newton_superthermal", "Newtonian gravity (superthermal alpha_e=1.3)", tpl_super, boost_newton, boost_newton, 0.0, 0),
        ("newton_circular", "Newtonian gravity (circular e=0)", tpl_circ, boost_newton, boost_newton, 0.0, 0),
        ("newton_triples_10pct", "Newtonian + 10% filtered hierarchical triples", tpl_thermal, boost_newton, boost_newton, 0.10, 1),
        ("newton_triples_20pct", "Newtonian + 20% filtered hierarchical triples", tpl_thermal, boost_newton, boost_newton, 0.20, 1),
        ("mond_efe_standard", "MOND + EFE (Standard nu, Solar-System safe)", tpl_thermal, make_mond_fn("standard"), make_mond_fn("standard"), 0.0, 0),
        ("mond_efe_rar", "MOND + EFE (McGaugh RAR nu)", tpl_thermal, make_mond_fn("rar"), make_mond_fn("rar"), 0.0, 0),
        ("mond_efe_simple", "MOND + EFE (Simple nu, excluded by Cassini)", tpl_thermal, make_mond_fn("simple"), make_mond_fn("simple"), 0.0, 0),
        ("tep_solar_u0_0p1629", "TEP PDE (fixed Paper 0/13 Solar u0=0.1629, no |Z|)", tpl_thermal, make_tep_fn(U0_SOLAR_BENCHMARK, 0.0, rstar_tot), make_tep_fn(U0_SOLAR_BENCHMARK, 0.0, rstar_tot450), 0.0, 0),
        ("tep_constant_u0_0p35", "TEP PDE (calibrated u0=0.35, no |Z|)", tpl_thermal, make_tep_fn(U0_MIDPLANE_CALIBRATED, 0.0, rstar_tot), make_tep_fn(U0_MIDPLANE_CALIBRATED, 0.0, rstar_tot450), 0.0, 1),
        ("tep_3d_galactic_p50", "3D-Galactic TEP PDE (u_mid=0.35, DR3 p=1/2)", tpl_thermal, make_tep_fn(U0_MIDPLANE_CALIBRATED, 0.5, rstar_tot), make_tep_fn(U0_MIDPLANE_CALIBRATED, 0.5, rstar_tot450), 0.0, 1),
        ("tep_3d_galactic_p67", "3D-Galactic TEP PDE (u_mid=0.35, p=2/3)", tpl_thermal, make_tep_fn(U0_MIDPLANE_CALIBRATED, 2.0 / 3.0, rstar_tot), make_tep_fn(U0_MIDPLANE_CALIBRATED, 2.0 / 3.0, rstar_tot450), 0.0, 2),
    ]

    m_ed_out = (cs["dist_pc"] >= 200.0) & (cs["dist_pc"] < 450.0) & (cs["sep_AU"] >= 10000.0)
    m_lo_ed = (m_ed_out & (cs["abs_z_pc"] < 100.0)).to_numpy()
    m_hi_ed = (m_ed_out & (cs["abs_z_pc"] > 150.0)).to_numpy()

    models_out = {}
    for idx_m, (key, label, tpl, bfn_all, bfn_450, tf, npar) in enumerate(model_specs):
        print_status(f"Forward-simulating {label}...", "INFO")
        sim = simulate_full_model(carrier, tpl, bfn_all, SEP_EDGES, GN_EDGES, n_real=512, triple_frac=tf, seed=RANDOM_SEED + 100)
        sim450 = simulate_full_model(carrier450, tpl, bfn_450, SEP_EDGES, GN_EDGES, n_real=512, triple_frac=tf, seed=RANDOM_SEED + 200)

        sc_sep_rel = score_ratio_profile(sim["sep_rms"], obs_sep, boot_sep, n_params=npar, ref_bins=(0, 1))
        sc_gn_rel = score_ratio_profile(sim["gn_rms"], obs_gn, boot_gn, n_params=npar, ref_bins=(6, 7))
        sc_gn450_rel = score_ratio_profile(sim450["gn_rms"], obs_gn450, boot_gn450, n_params=npar, ref_bins=(6, 7))
        sc_5stat = score_five_ratios(sim["five_ratios"], obs_5stat, cov_5stat, boot_5stat, n_params=npar)

        pred_z_lo = float(np.sqrt(np.maximum(np.mean(sim["pair_mean_x2"][m_lo_ed]), 1e-8)))
        pred_z_hi = float(np.sqrt(np.maximum(np.mean(sim["pair_mean_x2"][m_hi_ed]), 1e-8)))
        dz_pred = pred_z_hi - pred_z_lo

        models_out[key] = {
            "label": label,
            "n_params": npar,
            "outer_inner_ratio": sim["outer_inner_ratio"],
            "outer_inner_ratio_v1p5": sim["outer_inner_ratio_v1p5"],
            "outer_inner_ratio_d450": sim450["outer_inner_ratio"],
            "outer_inner_ratio_d450_v1p5": sim450["outer_inner_ratio_v1p5"],
            "pred_frac_out_ge1p5": sim["pred_frac_out_ge1p5"],
            "five_ratios": sim["five_ratios"],
            "fit_five_ratios_5stat": sc_5stat,
            "fit_sep_shape_6dof": sc_sep_rel,
            "fit_gn_shape_6dof": sc_gn_rel,
            "fit_gn_shape_6dof_d450": sc_gn450_rel,
            "equal_dist_outer_z_pred": {
                "low_z_rms": pred_z_lo,
                "high_z_rms": pred_z_hi,
                "diff_high_minus_low": dz_pred,
            },
        }
        print_status(
            f"  {key:24s} (k={npar}): 5stat chi2={sc_5stat['chi2_cov_5stat']:7.2f} (med={sim['five_ratios']['median']:.3f}, rms={sim['five_ratios']['rms_noise_corrected']:.3f}) | "
            f"gN_6 chi2={sc_gn_rel['chi2_shape_6dof']:5.2f} | d<450 gN_6 chi2={sc_gn450_rel['chi2_shape_6dof']:5.2f} | "
            f"v<1.5 rat={sim['outer_inner_ratio_v1p5']:.3f} | dRMS_|Z|={dz_pred:+.4f}",
            "INFO",
        )

    # =========================================================================
    # CHANNEL 2: STRICTLY SOURCE_ID-DEDUPLICATED ENVIRONMENTAL |Z| (ZERO OVERLAP!)
    # =========================================================================
    print_status("Computing strictly source_id-deduplicated environmental |Z| channel (zero overlap with Step 035)...", "INFO")
    disjoint_env = compute_strictly_disjoint_env_channel(ids_35, step031, step032, tpl_thermal, resp, n_boot=3000, templates_super=tpl_super)
    print_status(
        f"Disjoint Env Channel: excluded {disjoint_env['n_excluded_overlap']} overlapping pairs, "
        f"N_disjoint={disjoint_env['n_disjoint_env_systems']:,}, obs DiD={disjoint_env['obs_did_2_4_8_16kAU']} "
        f"(mean={disjoint_env['obs_mean_2to16kAU']:+.4f})",
        "SUCCESS",
    )

    # =========================================================================
    # DISTANCE-SHELL DECOMPOSITION + FULL-NSS PURITY + CONSERVATION CONTROLS
    # =========================================================================
    rng = np.random.default_rng(RANDOM_SEED + 500)

    def boot_ratio(v_in, s_in, v_out, s_out, n_b=3000):
        obs_r = rms_noise_corr(v_out, s_out) / rms_noise_corr(v_in, s_in)
        bi = rng.integers(0, len(v_in), (n_b, len(v_in)))
        bo = rng.integers(0, len(v_out), (n_b, len(v_out)))
        ri = np.sqrt(np.maximum(np.mean(v_in[bi] ** 2 - s_in[bi] ** 2, axis=1), 1e-8))
        ro = np.sqrt(np.maximum(np.mean(v_out[bo] ** 2 - s_out[bo] ** 2, axis=1), 1e-8))
        rat = ro / ri
        return {
            "observed": float(obs_r),
            "ci95": [float(np.quantile(rat, 0.025)), float(np.quantile(rat, 0.975))],
            "p_le_1": float(np.mean(rat <= 1.0)),
            "boot": rat,
        }

    def eval_subset(sub, label):
        si = sub[sub["sep_AU"] < 1000.0]
        so = sub[sub["sep_AU"] >= 10000.0]
        if len(si) < 5 or len(so) < 5:
            return {
                "label": label,
                "n_inner": int(len(si)),
                "n_outer": int(len(so)),
                "median_d_in_pc": float(si["dist_pc"].median()) if len(si) else None,
                "median_d_out_pc": float(so["dist_pc"].median()) if len(so) else None,
                "median_z_in_pc": float(si["abs_z_pc"].median()) if len(si) else None,
                "median_z_out_pc": float(so["abs_z_pc"].median()) if len(so) else None,
                "rms_in": rms_noise_corr(si["vt_spec_pcorr"].to_numpy(float), si["sig_vt_spec"].to_numpy(float)) if len(si) >= 5 else None,
                "rms_out": rms_noise_corr(so["vt_spec_pcorr"].to_numpy(float), so["sig_vt_spec"].to_numpy(float)) if len(so) >= 5 else None,
                "rms_ratio": None,
                "median_ratio": None,
            }
        br = boot_ratio(
            si["vt_spec_pcorr"].to_numpy(float), si["sig_vt_spec"].to_numpy(float),
            so["vt_spec_pcorr"].to_numpy(float), so["sig_vt_spec"].to_numpy(float),
        )
        return {
            "label": label,
            "n_inner": int(len(si)),
            "n_outer": int(len(so)),
            "median_d_in_pc": float(si["dist_pc"].median()),
            "median_d_out_pc": float(so["dist_pc"].median()),
            "median_z_in_pc": float(si["abs_z_pc"].median()),
            "median_z_out_pc": float(so["abs_z_pc"].median()),
            "rms_in": rms_noise_corr(si["vt_spec_pcorr"].to_numpy(float), si["sig_vt_spec"].to_numpy(float)),
            "rms_out": rms_noise_corr(so["vt_spec_pcorr"].to_numpy(float), so["sig_vt_spec"].to_numpy(float)),
            "median_ratio": float(so["vt_spec_pcorr"].median() / si["vt_spec_pcorr"].median()),
            "rms_ratio": br["observed"],
            "ci95": br["ci95"],
            "p_le_1": br["p_le_1"],
        }

    distance_shells = {
        "d_lt_200pc": eval_subset(cs[cs["dist_pc"] < 200.0], "Local midplane shell (d < 200 pc)"),
        "d_200_450pc": eval_subset(cs[(cs["dist_pc"] >= 200.0) & (cs["dist_pc"] < 450.0)], "Intermediate shell (200 <= d < 450 pc)"),
        "d_lt_450pc_matched": eval_subset(cs[cs["dist_pc"] < 450.0], "Strictly distance-matched range (d < 450 pc)"),
        "d_ge_450pc_outer_only": eval_subset(cs[cs["dist_pc"] >= 450.0], "Distant outer shell (d >= 450 pc, outer only)"),
        "d_ge_450pc_bound_v1p5": eval_subset(cs[(cs["dist_pc"] >= 450.0) & (cs["vt_spec_pcorr"] < 1.5)], "Distant outer shell (d >= 450 pc, v_tilde < 1.5)"),
    }

    gmax = np.maximum(cs["phot_g_mean_mag1"], cs["phot_g_mean_mag2"])
    no_accel = ~cs["in_accel"]
    no_any_nss = (~cs["in_accel"]) & (~cs["in_tbo"]) & (~cs["in_nls"]) & (~cs["in_rp"])
    ipd0 = (cs["ipd_frac_multi_peak1"].fillna(0) == 0) & (cs["ipd_frac_multi_peak2"].fillna(0) == 0)
    ruwe11 = (cs["ruwe1"] < 1.1) & (cs["ruwe2"] < 1.1)
    rvgof2 = (cs["rv_renormalised_gof1"].fillna(1.0) < 2.0) & (cs["rv_renormalised_gof2"].fillna(1.0) < 2.0)
    nonvar = (cs["phot_variable_flag1"].astype(str) != "VARIABLE") & (cs["phot_variable_flag2"].astype(str) != "VARIABLE")

    purity_battery = {
        "primary_spec_pcorr": eval_subset(cs, "Primary RV-confirmed + mass_flame_spec + 3D perspective corr."),
        "magnitude_matched_G13p5": eval_subset(cs[gmax < 13.5], "Magnitude-matched (both stars G < 13.5)"),
        "no_66mo_accel_veto": eval_subset(cs[no_accel], "Zero 66-month nss_acceleration_astro solutions"),
        "full_dr4_nss_veto": eval_subset(cs[no_any_nss], "Full DR4 NSS veto (accel + two_body_orbit + non_linear_spectro + resolved_pair)"),
        "full_dr4_nss_veto_d450": eval_subset(cs[no_any_nss & (cs["dist_pc"] < 450.0)], "Full DR4 NSS veto inside strictly distance-matched d < 450 pc"),
        "seven_fold_maximum_purity": eval_subset(
            cs[ipd0 & ruwe11 & no_any_nss & rvgof2 & nonvar],
            "Strict multi-cut purity (full DR4 NSS veto + ipd=0 + RUWE<1.1 + rv_gof<2 + nonvar)",
        ),
        "zero_outlier_bound_core_v1p5": eval_subset(cs[cs["vt_spec_pcorr"] < 1.5], "Bound-core subset only (v_tilde < 1.5)"),
        "bound_core_v1p5_d450": eval_subset(cs[(cs["vt_spec_pcorr"] < 1.5) & (cs["dist_pc"] < 450.0)], "Bound-core subset (v_tilde < 1.5) inside d < 450 pc"),
    }

    # Radial vs tangential conservation (using exact 2x2 PM covariance projected onto radial & tangential axes)
    inn = cs[cs["sep_AU"] < 1000.0]
    out = cs[cs["sep_AU"] >= 10000.0]
    rad_res = boot_ratio(inn["vt_rad"].to_numpy(float), inn["sig_rad_spec"].to_numpy(float), out["vt_rad"].to_numpy(float), out["sig_rad_spec"].to_numpy(float))
    tan_res = boot_ratio(inn["vt_tan"].to_numpy(float), inn["sig_tan_spec"].to_numpy(float), out["vt_tan"].to_numpy(float), out["sig_tan_spec"].to_numpy(float))
    iso_boot = rad_res["boot"] / tan_res["boot"]
    ks_gamma = stats.ks_2samp(inn["gamma_deg"].to_numpy(float), out["gamma_deg"].to_numpy(float))
    radial_tangential_test = {
        "n_inner": int(len(inn)),
        "n_outer": int(len(out)),
        "radial_rms_ratio": {k: v for k, v in rad_res.items() if k != "boot"},
        "tangential_rms_ratio": {k: v for k, v in tan_res.items() if k != "boot"},
        "isotropy_ratio_rad_over_tan": {
            "observed": float(rad_res["observed"] / tan_res["observed"]),
            "ci95": [float(np.quantile(iso_boot, 0.025)), float(np.quantile(iso_boot, 0.975))],
        },
        "gamma_angle_deg": {
            "inner_median": float(inn["gamma_deg"].median()),
            "outer_median": float(out["gamma_deg"].median()),
            "ks_stat": float(ks_gamma.statistic),
            "ks_p": float(ks_gamma.pvalue),
        },
    }

    # Fixed angular-separation control
    th = cs[(cs["theta_arcsec"] >= 20.0) & (cs["theta_arcsec"] <= 80.0)]
    th_small = th[th["sep_AU"] < 5000.0]
    th_large = th[th["sep_AU"] >= 10000.0]
    th_br = boot_ratio(th_small["vt_spec_pcorr"].to_numpy(float), th_small["sig_vt_spec"].to_numpy(float), th_large["vt_spec_pcorr"].to_numpy(float), th_large["sig_vt_spec"].to_numpy(float))
    fixed_theta_control = {
        "theta_window_arcsec": [20.0, 80.0],
        "small_s_lt5k": {"n": int(len(th_small)), "median_theta_arcsec": float(th_small["theta_arcsec"].median()), "median_sep_AU": float(th_small["sep_AU"].median()), "rms": rms_noise_corr(th_small["vt_spec_pcorr"].to_numpy(float), th_small["sig_vt_spec"].to_numpy(float))},
        "large_s_ge10k": {"n": int(len(th_large)), "median_theta_arcsec": float(th_large["theta_arcsec"].median()), "median_sep_AU": float(th_large["sep_AU"].median()), "rms": rms_noise_corr(th_large["vt_spec_pcorr"].to_numpy(float), th_large["sig_vt_spec"].to_numpy(float))},
        "rms_ratio": th_br["observed"],
        "ci95": th_br["ci95"],
        "p_le_1": th_br["p_le_1"],
    }

    # Separate equal-distance 200-450 pc vertical |Z| diagnostic (NOT summed into joint chi2!)
    ed = cs[(cs["dist_pc"] >= 200.0) & (cs["dist_pc"] < 450.0)]
    ed_in_lo = ed[(ed["sep_AU"] < 1000.0) & (ed["abs_z_pc"] < 100.0)]
    ed_in_hi = ed[(ed["sep_AU"] < 1000.0) & (ed["abs_z_pc"] > 150.0)]
    ed_out_lo = ed[(ed["sep_AU"] >= 10000.0) & (ed["abs_z_pc"] < 100.0)]
    ed_out_hi = ed[(ed["sep_AU"] >= 10000.0) & (ed["abs_z_pc"] > 150.0)]
    v_lo, s_lo = ed_out_lo["vt_spec_pcorr"].to_numpy(float), ed_out_lo["sig_vt_spec"].to_numpy(float)
    v_hi, s_hi = ed_out_hi["vt_spec_pcorr"].to_numpy(float), ed_out_hi["sig_vt_spec"].to_numpy(float)
    rms_out_lo, rms_out_hi = rms_noise_corr(v_lo, s_lo), rms_noise_corr(v_hi, s_hi)
    diff_z_obs = rms_out_hi - rms_out_lo
    b1 = rng.integers(0, len(v_lo), (4000, len(v_lo)))
    b2 = rng.integers(0, len(v_hi), (4000, len(v_hi)))
    diff_z_boot = (
        np.sqrt(np.maximum(np.mean(v_hi[b2] ** 2 - s_hi[b2] ** 2, axis=1), 1e-8))
        - np.sqrt(np.maximum(np.mean(v_lo[b1] ** 2 - s_lo[b1] ** 2, axis=1), 1e-8))
    )
    equal_dist_z_test = {
        "distance_window_pc": [200.0, 450.0],
        "inner_lt1k": {
            "low_z": {"n": int(len(ed_in_lo)), "rms": rms_noise_corr(ed_in_lo["vt_spec_pcorr"].to_numpy(float), ed_in_lo["sig_vt_spec"].to_numpy(float)), "median_d_pc": float(ed_in_lo["dist_pc"].median())},
            "high_z": {"n": int(len(ed_in_hi)), "rms": rms_noise_corr(ed_in_hi["vt_spec_pcorr"].to_numpy(float), ed_in_hi["sig_vt_spec"].to_numpy(float)), "median_d_pc": float(ed_in_hi["dist_pc"].median())},
        },
        "outer_ge10k": {
            "low_z": {"n": int(len(ed_out_lo)), "rms": rms_out_lo, "median_d_pc": float(ed_out_lo["dist_pc"].median()), "n_gt_1p5": int((v_lo >= 1.5).sum())},
            "high_z": {"n": int(len(ed_out_hi)), "rms": rms_out_hi, "median_d_pc": float(ed_out_hi["dist_pc"].median()), "n_gt_1p5": int((v_hi >= 1.5).sum())},
            "diff_high_minus_low": float(diff_z_obs),
            "ci95": [float(np.quantile(diff_z_boot, 0.025)), float(np.quantile(diff_z_boot, 0.975))],
            "p_boot_le_0": float(np.mean(diff_z_boot <= 0.0)),
            "p_mwu_greater": float(stats.mannwhitneyu(v_hi, v_lo, alternative="greater").pvalue),
            "mond_efe_rar_predicted_diff": models_out["mond_efe_rar"]["equal_dist_outer_z_pred"]["diff_high_minus_low"],
            "tep_3d_p50_predicted_diff": models_out["tep_3d_galactic_p50"]["equal_dist_outer_z_pred"]["diff_high_minus_low"],
            "tep_3d_p67_predicted_diff": models_out["tep_3d_galactic_p67"]["equal_dist_outer_z_pred"]["diff_high_minus_low"],
        },
    }

    # Mass-split acceleration collapse
    g_col_edges = np.array([1e-12, 1e-10, 5e-10, 3e-9, 1e-6])
    mass_collapse = {}
    for mkey, msub in [("low_mass_lt2", cs[cs["mass_total_flame"] < 2.0]), ("high_mass_ge2", cs[cs["mass_total_flame"] >= 2.0])]:
        bins_m = []
        for a, b in zip(g_col_edges[:-1], g_col_edges[1:]):
            sb = msub[(msub["g_N"] >= a) & (msub["g_N"] < b)]
            vb, sigb = sb["vt_spec_pcorr"].to_numpy(float), sb["sig_vt_spec"].to_numpy(float)
            bi = rng.integers(0, len(vb), (2000, len(vb)))
            rb = np.sqrt(np.maximum(np.mean(vb[bi] ** 2 - sigb[bi] ** 2, axis=1), 1e-8))
            bins_m.append({
                "g_N_range": [float(a), float(b)],
                "n": int(len(sb)),
                "median_sep_AU": float(sb["sep_AU"].median()),
                "rms": rms_noise_corr(vb, sigb),
                "rms_err": float(np.std(rb)),
            })
        base = bins_m[-1]["rms"]
        for bm in bins_m:
            bm["rel_rms"] = bm["rms"] / base
            bm["rel_err"] = bm["rms_err"] / base
        mass_collapse[mkey] = bins_m
    chi2_collapse = sum(
        ((mass_collapse["low_mass_lt2"][i]["rel_rms"] - mass_collapse["high_mass_ge2"][i]["rel_rms"]) ** 2)
        / (mass_collapse["low_mass_lt2"][i]["rel_err"] ** 2 + mass_collapse["high_mass_ge2"][i]["rel_err"] ** 2)
        for i in range(3)
    )
    mass_collapse["collapse_chi2_3dof"] = float(chi2_collapse)
    mass_collapse["collapse_p_value"] = float(chi2_dist.sf(chi2_collapse, 3))

    # =========================================================================
    # STRICTLY NON-OVERLAPPING 9-DOF JOINT MODEL COMPARISON
    #   Channel 1: 6-bin g_N shape (full 6x6 cov, N=2,798 RV spec-mass)
    #   Channel 2: 3-bin disjoint Env |Z| DiD (full 3x3 cov, 0 shared stars!)
    # Reported with conservative chi2, dof, p_cov, AIC = chi2 + 2k, BIC = chi2 + k ln(9)
    # =========================================================================
    joint_keys = [
        "newton_thermal", "newton_superthermal", "newton_triples_20pct",
        "mond_efe_standard", "mond_efe_rar", "mond_efe_simple",
        "tep_solar_u0_0p1629", "tep_constant_u0_0p35", "tep_3d_galactic_p50", "tep_3d_galactic_p67",
    ]
    joint_9dof = {}
    joint_9dof_d450 = {}
    for mkey in joint_keys:
        k_par = models_out[mkey]["n_params"]
        c2_gn = models_out[mkey]["fit_gn_shape_6dof"]["chi2_shape_6dof"]
        c2_gn450 = models_out[mkey]["fit_gn_shape_6dof_d450"]["chi2_shape_6dof"]
        c2_env = disjoint_env["models"][mkey]["chi2_cov_3dof"]
        tot = c2_gn + c2_env
        tot450 = c2_gn450 + c2_env
        dof = 9 - k_par
        joint_9dof[mkey] = {
            "label": models_out[mkey]["label"],
            "k_params": k_par,
            "chi2_gn_6bin": c2_gn,
            "chi2_disjoint_env_3bin": c2_env,
            "chi2_total_9bin": tot,
            "dof": dof,
            "p_value": float(chi2_dist.sf(tot, dof)),
            "aic": float(tot + 2.0 * k_par),
            "bic": float(tot + k_par * np.log(9.0)),
            "chi2_5stat_quantiles": models_out[mkey]["fit_five_ratios_5stat"]["chi2_cov_5stat"],
        }
        joint_9dof_d450[mkey] = {
            "k_params": k_par,
            "chi2_gn450_6bin": c2_gn450,
            "chi2_disjoint_env_3bin": c2_env,
            "chi2_total_9bin": tot450,
            "dof": dof,
            "p_value": float(chi2_dist.sf(tot450, dof)),
            "aic": float(tot450 + 2.0 * k_par),
            "bic": float(tot450 + k_par * np.log(9.0)),
        }

    ref_aic = joint_9dof["tep_3d_galactic_p50"]["aic"]
    ref_chi2 = joint_9dof["tep_3d_galactic_p50"]["chi2_total_9bin"]
    print_status("=== STRICTLY NON-OVERLAPPING 9-BIN JOINT MODEL COMPARISON (ZERO SHARED STARS) ===", "TITLE")
    for mkey in joint_keys:
        d = joint_9dof[mkey]
        d4 = joint_9dof_d450[mkey]
        print_status(
            f"  {mkey:22s} (k={d['k_params']}): gN(6)={d['chi2_gn_6bin']:5.2f} + Env_disj(3)={d['chi2_disjoint_env_3bin']:5.2f} "
            f"=> TOT={d['chi2_total_9bin']:5.2f} (p={d['p_value']:.3g}, dAIC={d['aic']-ref_aic:+5.1f}) | "
            f"d<450pc TOT={d4['chi2_total_9bin']:5.2f} (p={d4['p_value']:.3g}) | 5-stat={d['chi2_5stat_quantiles']:7.1f}",
            "SUCCESS" if "3d_galactic" in mkey else "INFO",
        )

    # DR4 noise-inflation & full-variance completeness check
    noise_stress = {}
    for lbl_n, s_col in [
        ("1p00x_pm", cs["sig_vt_spec"].to_numpy(float)),
        ("1p00x_full_pm_plx_rvpersp", cs["sig_vt_spec_full"].to_numpy(float)),
        ("1p25x_pm", 1.25 * cs["sig_vt_spec"].to_numpy(float)),
        ("1p50x_pm", 1.50 * cs["sig_vt_spec"].to_numpy(float)),
    ]:
        m_i = (cs["sep_AU"] < 1000.0).to_numpy()
        m_o = (cs["sep_AU"] >= 10000.0).to_numpy()
        vt_all = cs["vt_spec_pcorr"].to_numpy(float)
        noise_stress[lbl_n] = {
            "rms_in": rms_noise_corr(vt_all[m_i], s_col[m_i]),
            "rms_out": rms_noise_corr(vt_all[m_o], s_col[m_o]),
            "rms_ratio": float(rms_noise_corr(vt_all[m_o], s_col[m_o]) / rms_noise_corr(vt_all[m_i], s_col[m_i])),
        }

    summary = {
        "sample": {
            "n_total": int(len(cs)),
            "n_inner_lt1k": int((cs["sep_AU"] < 1000.0).sum()),
            "n_mid_1_10k": int(((cs["sep_AU"] >= 1000.0) & (cs["sep_AU"] < 10000.0)).sum()),
            "n_outer_ge10k": int((cs["sep_AU"] >= 10000.0).sum()),
            "n_d_lt_450pc": int(len(cs450)),
            "nss_star_matches": {"nss_two_body_orbit": len(tbo_set), "nss_non_linear_spectro": len(nls_set), "nss_resolved_pair": len(rp_set)},
            "obs_frac_out_ge1p5": float((out["vt_spec_pcorr"] >= 1.5).mean()),
        },
        "noise_completeness_and_inflation_audit": noise_stress,
        "observed_sep_profile": {"edges_AU": SEP_EDGES.tolist(), "median_sep_AU": med_sep.tolist(), "counts": cnt_sep.tolist(), "rms": obs_sep.tolist(), "rms_err": err_sep.tolist()},
        "observed_gn_profile": {"edges_si": GN_EDGES.tolist(), "median_gN_si": med_gn.tolist(), "counts": cnt_gn.tolist(), "rms": obs_gn.tolist(), "rms_err": err_gn.tolist()},
        "observed_five_ratios": {k: float(obs_5stat[i]) for i, k in enumerate(STAT_NAMES)},
        "distance_shells": distance_shells,
        "purity_battery": purity_battery,
        "radial_tangential_conservation": radial_tangential_test,
        "fixed_theta_control": fixed_theta_control,
        "equal_distance_z_diagnostic": equal_dist_z_test,
        "mass_split_acceleration_collapse": mass_collapse,
        "disjoint_env_channel": disjoint_env,
        "forward_models": models_out,
        "joint_nonoverlapping_9bin": joint_9dof,
        "joint_nonoverlapping_9bin_d450": joint_9dof_d450,
    }
    out_json = PROJECT_ROOT / "results" / "outputs" / "step_035_multimodel_dr4_validation_summary.json"
    out_json.write_text(json.dumps(summary, indent=2), encoding="utf-8")
    print_status(f"Saved Step 035 summary to {out_json}", "SUCCESS")

    # =========================================================================
    # 4-PANEL PUBLICATION FIGURE (Corpus Publication Style)
    # =========================================================================
    from scripts.utils.style import set_pub_style, CORPUS_PALETTE, style_axes
    set_pub_style(scale=0.95, dpi=300)

    fig, axes = plt.subplots(2, 2, figsize=(13.6, 10.4), dpi=300)

    # Panel A: Acceleration-Domain Curve (full sample vs models)
    ax = axes[0, 0]
    rel_obs_gn = np.array(models_out["newton_thermal"]["fit_gn_shape_6dof"]["obs_rel"])
    rel_err_gn = np.array(models_out["newton_thermal"]["fit_gn_shape_6dof"]["err_rel"])
    ax.errorbar(med_gn, rel_obs_gn, yerr=rel_err_gn, fmt="o", color=CORPUS_PALETTE["navy"],
                markersize=6.5, capsize=3.5, lw=1.6, ecolor=CORPUS_PALETTE["navy"],
                label="Gaia DR4 RV + FLAME-Spec (3D persp-corr)", zorder=10)
    ax.plot(med_gn, models_out["newton_thermal"]["fit_gn_shape_6dof"]["pred_rel"], "--", color=CORPUS_PALETTE["slate"], lw=2.0,
            label=f"Newtonian ($k=0$, $\\chi^2_6={models_out['newton_thermal']['fit_gn_shape_6dof']['chi2_shape_6dof']:.1f}$)")
    ax.plot(med_gn, models_out["mond_efe_standard"]["fit_gn_shape_6dof"]["pred_rel"], ":", color=CORPUS_PALETTE["sky"], lw=2.2,
            label=f"MOND+EFE Standard ($k=0$, $\\chi^2_6={models_out['mond_efe_standard']['fit_gn_shape_6dof']['chi2_shape_6dof']:.1f}$)")
    ax.plot(med_gn, models_out["mond_efe_rar"]["fit_gn_shape_6dof"]["pred_rel"], "-.", color=CORPUS_PALETTE["blue"], lw=2.0,
            label=f"MOND+EFE RAR ($k=0$, $\\chi^2_6={models_out['mond_efe_rar']['fit_gn_shape_6dof']['chi2_shape_6dof']:.1f}$)")
    ax.plot(med_gn, models_out["tep_3d_galactic_p50"]["fit_gn_shape_6dof"]["pred_rel"], "-", color=CORPUS_PALETTE["crimson"], lw=2.6,
            label=f"3D-Galactic TEP ($k=1$, $\\chi^2_6={models_out['tep_3d_galactic_p50']['fit_gn_shape_6dof']['chi2_shape_6dof']:.1f}$)")
    ax.axvline(G_T_TEP, color=CORPUS_PALETTE["crimson"], alpha=0.45, ls=":", lw=1.6)
    ax.text(G_T_TEP * 1.15, 0.935, "$g_t = 3.4\\times 10^{-10}$", color=CORPUS_PALETTE["crimson"], fontsize=8.5, ha="left")
    ax.set_xscale("log")
    ax.invert_xaxis()
    ax.set_xlabel("Internal Newtonian Acceleration $g_N = GM_{\\rm spec}/s^2$ ($\\mathrm{m\\,s^{-2}}$)")
    ax.set_ylabel("Normalized RMS $\\tilde{v}_{\\rm rms}(g_N) / \\tilde{v}_{\\rm rms,inner}$")
    ax.set_title("(a) Acceleration-Domain Curve (RV + FLAME-Spec)", pad=8, fontweight="bold")
    ax.set_ylim(0.91, 1.33)
    style_axes(ax)
    ax.legend(fontsize=8.0, loc="upper left", frameon=True, edgecolor=CORPUS_PALETTE["grid"])

    # Panel B: Mass-Split Acceleration Collapse
    ax = axes[0, 1]
    lm, hm = mass_collapse["low_mass_lt2"], mass_collapse["high_mass_ge2"]
    gx_lm = [np.sqrt(b["g_N_range"][0] * b["g_N_range"][1]) for b in lm]
    gx_hm = [np.sqrt(b["g_N_range"][0] * b["g_N_range"][1]) * 1.15 for b in hm]
    ax.errorbar(gx_lm, [b["rel_rms"] for b in lm], yerr=[b["rel_err"] for b in lm], fmt="s-", color=CORPUS_PALETTE["amber"], lw=2.1, capsize=3.5,
                label="$M_{\\rm spec} < 2.0\\,M_\\odot$ ($s_{\\rm trans} \\approx 6.5$ kAU)")
    ax.errorbar(gx_hm, [b["rel_rms"] for b in hm], yerr=[b["rel_err"] for b in hm], fmt="o-", color=CORPUS_PALETTE["blue"], lw=2.1, capsize=3.5,
                label="$M_{\\rm spec} \\geq 2.0\\,M_\\odot$ ($s_{\\rm trans} \\approx 8.6$ kAU)")
    ax.axhline(1.0, color=CORPUS_PALETTE["slate"], ls="--", lw=1.2)
    ax.axvline(G_T_TEP, color=CORPUS_PALETTE["crimson"], ls=":", lw=1.8, label="$g_t = cH_{\\rm drift}/2$")
    ax.set_xscale("log")
    ax.invert_xaxis()
    ax.set_xlabel("Internal Newtonian Acceleration $g_N = GM_{\\rm spec}/s^2$ ($\\mathrm{m\\,s^{-2}}$)")
    ax.set_ylabel("Normalized RMS $\\tilde{v}_{\\rm rms}(g_N) / \\tilde{v}_{\\rm rms,inner}$")
    ax.set_title(f"(b) Mass-Split Acceleration Collapse ($\\chi^2_3={chi2_collapse:.2f}$, $p={mass_collapse['collapse_p_value']:.2f}$)", pad=8, fontweight="bold")
    ax.set_ylim(0.92, 1.32)
    style_axes(ax)
    ax.legend(fontsize=8.2, loc="upper left", frameon=True, edgecolor=CORPUS_PALETTE["grid"])

    # Panel C: Conservation, Geometry, Distance-Matched & Full-NSS Controls
    ax = axes[1, 0]
    cats = ["Equal-dist\n$|Z|$ Split\n($\\Delta$ RMS)", "Radial\nBoost\n($R_{\\rm rad}-1$)", "Tangential\nBoost\n($R_{\\rm tan}-1$)", "Fixed-$\\theta$\nControl\n($R_\\theta-1$)", "Full DR4\nNSS Veto\n($R_{\\rm NSS}-1$)"]
    nss_sub = purity_battery["full_dr4_nss_veto"]
    obs_vals = [diff_z_obs, rad_res["observed"] - 1.0, tan_res["observed"] - 1.0, th_br["observed"] - 1.0, nss_sub["rms_ratio"] - 1.0]
    lo_errs = [diff_z_obs - equal_dist_z_test["outer_ge10k"]["ci95"][0], rad_res["observed"] - rad_res["ci95"][0], tan_res["observed"] - tan_res["ci95"][0], th_br["observed"] - th_br["ci95"][0], nss_sub["rms_ratio"] - nss_sub["ci95"][0]]
    hi_errs = [equal_dist_z_test["outer_ge10k"]["ci95"][1] - diff_z_obs, rad_res["ci95"][1] - rad_res["observed"], tan_res["ci95"][1] - tan_res["observed"], th_br["ci95"][1] - th_br["observed"], nss_sub["ci95"][1] - nss_sub["rms_ratio"]]
    xpos = np.arange(len(cats))
    bar_colors_c = [CORPUS_PALETTE["crimson"], CORPUS_PALETTE["teal"], CORPUS_PALETTE["teal"], CORPUS_PALETTE["indigo"], CORPUS_PALETTE["amber"]]
    ax.bar(xpos, obs_vals, width=0.52, color=bar_colors_c, alpha=0.86, edgecolor=CORPUS_PALETTE["navy"], linewidth=0.6)
    ax.errorbar(xpos, obs_vals, yerr=[lo_errs, hi_errs], fmt="none", ecolor=CORPUS_PALETTE["navy"], capsize=4, lw=1.5)
    mond_z_p = equal_dist_z_test["outer_ge10k"]["mond_efe_rar_predicted_diff"]
    tep_z_p = equal_dist_z_test["outer_ge10k"]["tep_3d_p50_predicted_diff"]
    ax.scatter([0], [mond_z_p], marker="v", s=95, color=CORPUS_PALETTE["blue"], edgecolor="white", linewidth=0.6, zorder=12, label=f"MOND+EFE $|Z|$ prediction (${mond_z_p:+.3f}$)")
    ax.scatter([0], [tep_z_p], marker="*", s=160, color=CORPUS_PALETTE["amber"], edgecolor=CORPUS_PALETTE["navy"], linewidth=0.7, zorder=12, label=f"3D-Galactic TEP $|Z|$ prediction (${tep_z_p:+.3f}$)")
    ax.axhline(0.0, color=CORPUS_PALETTE["navy"], lw=1.0)
    ax.axvline(0.5, color=CORPUS_PALETTE["slate"], ls="--", lw=1.0, alpha=0.65)
    ax.set_xticks(xpos)
    ax.set_xticklabels(cats, fontsize=8.4)
    ax.set_ylabel("Measured Fractional Excess / $\\Delta$ RMS")
    ax.set_ylim(-0.045, 0.39)
    ax.set_title("(c) Conservation, Geometry, NSS Veto, & $|Z|$ Controls", pad=8, fontweight="bold")
    style_axes(ax, grid_axis="y")
    ax.legend(fontsize=8.0, loc="upper left", frameon=True, edgecolor=CORPUS_PALETTE["grid"])

    # Panel D: Strictly Non-Overlapping 9-Bin Joint AIC/chi2 Comparison
    ax = axes[1, 1]
    m_keys = ["newton_thermal", "mond_efe_standard", "mond_efe_rar", "tep_constant_u0_0p35", "tep_3d_galactic_p50", "tep_3d_galactic_p67"]
    m_labels = ["Newtonian\nGravity ($k=0$)", "MOND+EFE\nStandard ($k=0$)", "MOND+EFE\nRAR ($k=0$)", "Constant-$u_0$\nTEP ($k=1$)", "3D-Galactic\nTEP $p=1/2$ ($k=1$)", "3D-Galactic\nTEP $p=2/3$ ($k=2$)"]
    aic_vals = [joint_9dof[k]["chi2_total_9bin"] for k in m_keys]
    colors_d = [CORPUS_PALETTE["slate"], CORPUS_PALETTE["sky"], CORPUS_PALETTE["blue"], CORPUS_PALETTE["amber"], CORPUS_PALETTE["crimson"], CORPUS_PALETTE["crimson_dark"]]
    bars = ax.barh(np.arange(len(m_keys)), aic_vals, color=colors_d, alpha=0.88, edgecolor=CORPUS_PALETTE["navy"], linewidth=0.6)
    for idx_b, (bar, val) in enumerate(zip(bars, aic_vals)):
        mk = m_keys[idx_b]
        c2v = joint_9dof[mk]["chi2_total_9bin"]
        pv = joint_9dof[mk]["p_value"]
        if pv < 1e-3:
            exp_p = int(np.floor(np.log10(pv)))
            mant_p = pv / (10.0 ** exp_p)
            p_str = f"{mant_p:.1f} \\times 10^{{{exp_p}}}"
        elif pv < 0.01:
            p_str = f"{pv:.4f}"
        else:
            p_str = f"{pv:.3f}"
        ax.text(val + 0.8, bar.get_y() + bar.get_height() / 2.0, f"$\\chi^2={c2v:.2f}$ ($p={p_str}$)", va="center", fontsize=7.8, color=CORPUS_PALETTE["navy"])
    ax.set_yticks(np.arange(len(m_keys)))
    ax.set_yticklabels(m_labels, fontsize=8.5)
    ax.invert_yaxis()
    ax.set_xlabel("Disjoint nine-bin score ($g_N$ 6-bin + Disjoint Env 3-bin)")
    ax.set_title("(d) Disjoint Joint Model Comparison (Full Covariance)", pad=8, fontweight="bold")
    ax.set_xlim(0, max(aic_vals) * 1.92)
    style_axes(ax, grid_axis="x")

    plt.tight_layout(pad=1.6)
    fig_path = PROJECT_ROOT / "results" / "figures" / "step_035_multimodel_dr4_validation.png"
    fig.savefig(fig_path, dpi=300, bbox_inches="tight")
    plt.close(fig)
    print_status(f"Saved validation figure to {fig_path}", "SUCCESS")


if __name__ == "__main__":
    log_dir = PROJECT_ROOT / "logs"
    log_dir.mkdir(parents=True, exist_ok=True)
    logger = TEPLogger("step_035", str(log_dir / "step_035_multimodel_dr4_validation.log"))
    set_step_logger(logger)
    run_step_035()
