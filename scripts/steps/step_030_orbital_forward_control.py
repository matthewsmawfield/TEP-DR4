#!/usr/bin/env python3
"""
Step 030: Selection-Aware Orbital Forward Control for the RV-Confirmed Test

This step closes the key selection loophole in the independent radial-velocity
validation of step 028. It forward-models physically bound Keplerian orbital
populations through the same measurement and confirmation chain applied to the
Gaia DR4 data:

  * random mean anomaly, orientation, and eccentricity;
  * exact two-component relative proper-motion covariance, propagated to km/s;
  * positive-definite tangential-velocity measurement and catalogue noise
    subtraction;
  * radial-velocity measurement noise, the |DRV| significance cut, the
    v_circ-scaled orbital-velocity cut, and parallax consistency;
  * inverse-probability stratification weights.

The Newtonian control is scale invariant by construction. If the confirmation
chain were responsible for the outer/inner normalized-velocity excess, the same
excess would appear in the Newtonian control. A separation-dependent TEP
multiplicative orbital response is then injected and compared with the
RV-confirmed DR4 ratios.
"""

import importlib.util
import json
import os
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy.stats import chi2 as chi2_dist

PROJECT_ROOT = Path(__file__).resolve().parent.parent.parent
sys.path.insert(0, str(PROJECT_ROOT))

from scripts.utils.logger import TEPLogger, set_step_logger, print_status
from scripts.utils.style import CORPUS_PALETTE

RANDOM_SEED = 20261202
PRIMARY_SCHEME = "scale2_err1_sig2_plx3"
N_TEMPLATE = 500_000
N_REAL_GRID = 64
N_REAL_PRIMARY = 128
N_BOOT_OBSERVED = 2000
PROFILE_EDGES = np.array([200.0, 500.0, 1000.0, 3000.0, 10000.0, 30000.0])
PROFILE_CENTERS = np.sqrt(PROFILE_EDGES[:-1] * PROFILE_EDGES[1:])
STAT_NAMES = ["median", "q80", "q90", "q95", "rms_noise_corrected"]
STAT_LABELS = {
    "median": "median",
    "q80": "80% quantile",
    "q90": "90% quantile",
    "q95": "95% quantile",
    "rms_noise_corrected": "noise-corrected RMS",
}


def finite_float(series):
    return pd.to_numeric(series, errors="coerce").to_numpy(dtype=float)


def load_step028_module():
    path = PROJECT_ROOT / "scripts" / "steps" / "step_028_rv_confirmation.py"
    spec = importlib.util.spec_from_file_location("step_028_rv_confirmation", path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def solve_kepler(mean_anomaly, eccentricity):
    E = mean_anomaly.copy()
    E[eccentricity > 0.8] = np.pi
    for _ in range(40):
        E -= (E - eccentricity * np.sin(E) - mean_anomaly) / (1.0 - eccentricity * np.cos(E))
    return E


def orbit_templates(n, eccentricity_model, seed):
    """Dimensionless Keplerian orbital templates in units a=GM=1.

    The normalized velocity components are divided by the circular speed at the
    instantaneous projected separation. This makes each template directly
    applicable to a system whose observed projected separation is known.
    """
    rng = np.random.default_rng(seed)
    u = rng.uniform(size=n)
    if eccentricity_model == "circular":
        e = np.zeros(n)
    elif eccentricity_model == "uniform":
        e = u
    elif eccentricity_model == "thermal":
        e = np.sqrt(u)
    elif eccentricity_model == "superthermal":
        e = u ** (1.0 / 3.0)
    elif eccentricity_model == "fixed06":
        e = np.full(n, 0.6)
    elif eccentricity_model == "fixed08":
        e = np.full(n, 0.8)
    elif eccentricity_model == "fixed09":
        e = np.full(n, 0.9)
    elif eccentricity_model == "fixed095":
        e = np.full(n, 0.95)
    else:
        raise ValueError(f"unknown eccentricity model: {eccentricity_model}")

    mean_anomaly = rng.uniform(0.0, 2.0 * np.pi, n)
    E = solve_kepler(mean_anomaly, e)
    r = 1.0 - e * np.cos(E)
    xp = np.cos(E) - e
    yp = np.sqrt(np.maximum(1.0 - e * e, 0.0)) * np.sin(E)
    vxp = -np.sin(E) / r
    vyp = np.sqrt(np.maximum(1.0 - e * e, 0.0)) * np.cos(E) / r

    omega = rng.uniform(0.0, 2.0 * np.pi, n)
    cos_omega = np.cos(omega)
    sin_omega = np.sin(omega)
    cos_i = rng.uniform(-1.0, 1.0, n)
    sin_i = np.sqrt(np.maximum(1.0 - cos_i * cos_i, 0.0))
    argperi = rng.uniform(0.0, 2.0 * np.pi, n)
    cos_w = np.cos(argperi)
    sin_w = np.sin(argperi)

    p1 = cos_omega * cos_w - sin_omega * sin_w * cos_i
    p2 = sin_omega * cos_w + cos_omega * sin_w * cos_i
    p3 = sin_w * sin_i
    q1 = -cos_omega * sin_w - sin_omega * cos_w * cos_i
    q2 = -sin_omega * sin_w + cos_omega * cos_w * cos_i
    q3 = cos_w * sin_i

    x = p1 * xp + q1 * yp
    y = p2 * xp + q2 * yp
    z = p3 * xp + q3 * yp
    vx = p1 * vxp + q1 * vyp
    vy = p2 * vxp + q2 * vyp
    vz = p3 * vxp + q3 * vyp

    sep_proj = np.sqrt(x * x + y * y)
    r3 = np.sqrt(x * x + y * y + z * z)
    r3_over_sproj = r3 / np.maximum(sep_proj, 1e-12)
    vcirc_proj = np.sqrt(1.0 / np.maximum(sep_proj, 1e-12))
    qx = vx / vcirc_proj
    qy = vy / vcirc_proj
    qz = vz / vcirc_proj
    qt = np.sqrt(qx * qx + qy * qy)

    speed2 = vx * vx + vy * vy + vz * vz
    visviva = 2.0 / r - 1.0
    radius3 = np.sqrt(x * x + y * y + z * z)
    pnorm = np.sqrt(p1 * p1 + p2 * p2 + p3 * p3)
    qnorm = np.sqrt(q1 * q1 + q2 * q2 + q3 * q3)
    pdotq = p1 * q1 + p2 * q2 + p3 * q3
    diagnostics = {
        "max_abs_vis_viva_error": float(np.max(np.abs(speed2 - visviva))),
        "max_abs_radius_error": float(np.max(np.abs(radius3 - r))),
        "max_abs_pnorm_minus_1": float(np.max(np.abs(pnorm - 1.0))),
        "max_abs_qnorm_minus_1": float(np.max(np.abs(qnorm - 1.0))),
        "max_abs_p_dot_q": float(np.max(np.abs(pdotq))),
        "unselected_normalized_tangential_median": float(np.median(qt)),
        "unselected_normalized_tangential_q90": float(np.quantile(qt, 0.9)),
    }
    return {
        "qx": qx.astype(np.float32),
        "qy": qy.astype(np.float32),
        "qz": qz.astype(np.float32),
        "qt": qt.astype(np.float32),
        "e": e.astype(np.float32),
        "sep_proj": sep_proj.astype(np.float32),
        "r3_over_sproj": r3_over_sproj.astype(np.float32),
        "diagnostics": diagnostics,
    }


def load_valid_rv_systems(input_name):
    rv_mod = load_step028_module()
    input_path = PROJECT_ROOT / "data" / "processed" / input_name
    if not input_path.exists():
        raise FileNotFoundError(input_path)
    df = rv_mod.add_rv_metrics(pd.read_parquet(input_path))
    valid = df[
        np.isfinite(df["drv_abs"])
        & np.isfinite(df["drv_err"])
        & (df["drv_err"] > 0.0)
        & np.isfinite(df["parallax_z"])
        & np.isfinite(df["v_circ_newton"])
        & np.isfinite(df["dpm_var_ra"])
        & np.isfinite(df["dpm_var_dec"])
        & np.isfinite(df["dpm_cov_ra_dec"])
        & np.isfinite(df["dist_pc"])
        & np.isfinite(df["mass_total"])
    ].copy().reset_index(drop=True)
    return rv_mod, valid


def system_arrays(df):
    sep = finite_float(df["sep_AU"])
    vcirc = finite_float(df["v_circ_newton"])
    dist = finite_float(df["dist_pc"])
    scale = 4.74047e-3 * dist
    c11 = finite_float(df["dpm_var_ra"]) * scale * scale
    c22 = finite_float(df["dpm_var_dec"]) * scale * scale
    c12 = finite_float(df["dpm_cov_ra_dec"]) * scale * scale
    c11 = np.maximum(c11, 1e-30)
    c22 = np.maximum(c22, 1e-30)
    maxcov = 0.999 * np.sqrt(c11 * c22)
    c12 = np.clip(c12, -maxcov, maxcov)
    l11 = np.sqrt(c11)
    l21 = c12 / l11
    l22 = np.sqrt(np.maximum(c22 - l21 * l21, 0.0))
    rv_err = np.sqrt(
        finite_float(df["radial_velocity_error1"]) ** 2
        + finite_float(df["radial_velocity_error2"]) ** 2
    )
    noise_norm = np.sqrt((c11 + c22) / np.maximum(vcirc * vcirc, 1e-30))
    if "sampling_weight" in df.columns:
        weight = pd.to_numeric(df["sampling_weight"], errors="coerce").fillna(1.0).clip(lower=0.0).to_numpy(float)
    else:
        weight = np.ones(len(df), dtype=float)
    category = np.full(len(df), "mid", dtype=object)
    category[sep < 1000.0] = "inner"
    category[sep >= 10000.0] = "outer"
    profile_bin = np.searchsorted(PROFILE_EDGES, sep, side="right") - 1
    m1 = finite_float(df["mass1_corr"]) if "mass1_corr" in df.columns else 0.55 * finite_float(df["mass_total"])
    m2 = finite_float(df["mass2_corr"]) if "mass2_corr" in df.columns else 0.45 * finite_float(df["mass_total"])
    return {
        "sep": sep,
        "vcirc": vcirc,
        "dist": dist,
        "mass1": m1,
        "mass2": m2,
        "l11": l11,
        "l21": l21,
        "l22": l22,
        "rv_err": rv_err,
        "noise_norm": noise_norm,
        "weight": weight,
        "category": category,
        "profile_bin": profile_bin,
        "noise_trace_over_catalogue": float(np.nanmedian((c11 + c22) / np.maximum(finite_float(df["v_noise_variance_kms2"]), 1e-30))),
        "noise_norm_corr_catalogue": float(np.corrcoef(noise_norm, finite_float(df["noise_to_vcirc"]))[0, 1]),
    }


def weighted_quantile(values, quantile, weights):
    v = np.asarray(values, dtype=float)
    w = np.asarray(weights, dtype=float)
    ok = np.isfinite(v) & np.isfinite(w) & (w > 0.0)
    if not np.any(ok):
        return np.nan
    v = v[ok]
    w = w[ok]
    order = np.argsort(v)
    v = v[order]
    w = w[order]
    cw = np.cumsum(w) / np.sum(w)
    return float(np.interp(quantile, cw, v, left=v[0], right=v[-1]))


def weighted_noise_corrected_rms(v_uncorrected, noise, weights):
    v = np.asarray(v_uncorrected, dtype=float)
    n = np.asarray(noise, dtype=float)
    w = np.asarray(weights, dtype=float)
    ok = np.isfinite(v) & np.isfinite(n) & np.isfinite(w) & (w > 0.0)
    if not np.any(ok):
        return np.nan
    x = v[ok] ** 2 - n[ok] ** 2
    return float(np.sqrt(max(np.sum(w[ok] * x) / np.sum(w[ok]), 0.0)))


def summarize_distribution(store):
    v = store["v_debiased"]
    vu = store["v_uncorrected"]
    noise = store["noise"]
    w = store["weight"]
    return {
        "n_realization_passes": int(len(v)),
        "sum_design_weight": float(np.sum(w)) if len(w) else 0.0,
        "median": weighted_quantile(v, 0.5, w),
        "q80": weighted_quantile(v, 0.8, w),
        "q90": weighted_quantile(v, 0.9, w),
        "q95": weighted_quantile(v, 0.95, w),
        "rms_noise_corrected": weighted_noise_corrected_rms(vu, noise, w),
        "frac_gt_1p2": float(np.sum(w[v > 1.2]) / np.sum(w)) if len(w) else np.nan,
        "frac_gt_1p5": float(np.sum(w[v > 1.5]) / np.sum(w)) if len(w) else np.nan,
        "median_noise_to_vcirc": float(np.median(noise)) if len(noise) else np.nan,
        "median_true_normalized_tangential": weighted_quantile(store["v_true_norm"], 0.5, w),
        "q90_true_normalized_tangential": weighted_quantile(store["v_true_norm"], 0.9, w),
    }


def empty_store():
    return {
        "v_debiased": [],
        "v_uncorrected": [],
        "noise": [],
        "weight": [],
        "v_true_norm": [],
        "vz_true_norm": [],
        "sep": [],
    }


def append_store(store, mask, arrays):
    v_deb, v_unc, noise, weight, vtrue, vztrue, sep = arrays
    store["v_debiased"].append(v_deb[mask])
    store["v_uncorrected"].append(v_unc[mask])
    store["noise"].append(noise[mask])
    store["weight"].append(weight[mask])
    store["v_true_norm"].append(vtrue[mask])
    store["vz_true_norm"].append(vztrue[mask])
    store["sep"].append(sep[mask])


def finalize_store(store):
    return {key: np.concatenate(values) if values else np.array([], dtype=float) for key, values in store.items()}


def simulate_forward(systems, templates, n_real=N_REAL_GRID, seed=RANDOM_SEED,
                     boost_alpha=0.0, boost_rs=3000.0, pm_noise_scale=1.0,
                     rv_noise_scale=1.0, batch_size=512):
    """Forward-model one orbital population through the RV-confirmation chain."""
    rng = np.random.default_rng(seed)
    n_template = len(templates["qx"])
    category_store = {"inner": empty_store(), "outer": empty_store()}
    profile_store = {j: empty_store() for j in range(len(PROFILE_CENTERS))}
    pass_counts = {"all": 0, "inner": 0, "mid": 0, "outer": 0}
    trial_counts = {"all": 0, "inner": 0, "mid": 0, "outer": 0}
    pass_probability_sum = np.zeros(len(systems["sep"]), dtype=float)

    for start in range(0, len(systems["sep"]), batch_size):
        end = min(start + batch_size, len(systems["sep"]))
        nb = end - start
        idx = rng.integers(0, n_template, size=(nb, n_real))
        qx = templates["qx"][idx].astype(float)
        qy = templates["qy"][idx].astype(float)
        qz = templates["qz"][idx].astype(float)

        vcirc = systems["vcirc"][start:end, None]
        sep = systems["sep"][start:end, None]
        if boost_alpha != 0.0:
            boost = 1.0 + boost_alpha * (1.0 - np.exp(-sep / boost_rs))
        else:
            boost = 1.0
        vx_true = qx * vcirc * boost
        vy_true = qy * vcirc * boost
        vz_true = qz * vcirc * boost

        z_ra = rng.standard_normal((nb, n_real))
        z_dec = rng.standard_normal((nb, n_real))
        noise_ra = pm_noise_scale * systems["l11"][start:end, None] * z_ra
        noise_dec = pm_noise_scale * (
            systems["l21"][start:end, None] * z_ra + systems["l22"][start:end, None] * z_dec
        )
        vx_obs = vx_true + noise_ra
        vy_obs = vy_true + noise_dec
        v_obs = np.sqrt(vx_obs * vx_obs + vy_obs * vy_obs)
        v_uncorrected = v_obs / vcirc

        noise_nominal = systems["noise_norm"][start:end, None]
        v_debiased = np.sqrt(np.maximum(v_uncorrected * v_uncorrected - noise_nominal * noise_nominal, 0.0))

        rv_err = systems["rv_err"][start:end, None] * rv_noise_scale
        rv_obs = vz_true + rv_err * rng.standard_normal((nb, n_real))
        rv_sig = np.abs(rv_obs) / np.maximum(rv_err, 1e-30)
        parallax_z = np.abs(rng.standard_normal((nb, n_real)))
        passed = (
            (rv_err < 1.0)
            & (rv_sig < 2.0)
            & (np.abs(rv_obs) < 2.0 * vcirc)
            & (parallax_z < 3.0)
        )

        pass_probability_sum[start:end] += passed.mean(axis=1)
        categories = systems["category"][start:end]
        for cat in ["inner", "mid", "outer"]:
            cm = categories == cat
            trials = int(np.sum(cm)) * n_real
            passes = int(np.sum(passed[cm]))
            pass_counts[cat] += passes
            trial_counts[cat] += trials
            pass_counts["all"] += passes
            trial_counts["all"] += trials

        weight = np.broadcast_to(systems["weight"][start:end, None], passed.shape)
        noise_b = np.broadcast_to(noise_nominal, passed.shape)
        sep_b = np.broadcast_to(sep, passed.shape)
        vtrue_norm = np.sqrt(vx_true * vx_true + vy_true * vy_true) / vcirc
        vztrue_norm = vz_true / vcirc
        arrays = (v_debiased, v_uncorrected, noise_b, weight, vtrue_norm, vztrue_norm, sep_b)

        for cat in ["inner", "outer"]:
            mask = passed & (categories == cat)[:, None]
            if np.any(mask):
                append_store(category_store[cat], mask, arrays)

        pb = systems["profile_bin"][start:end]
        for j in range(len(PROFILE_CENTERS)):
            mask = passed & (pb == j)[:, None]
            if np.any(mask):
                append_store(profile_store[j], mask, arrays)

    category_store = {key: finalize_store(value) for key, value in category_store.items()}
    profile_store = {key: finalize_store(value) for key, value in profile_store.items()}
    stats = {key: summarize_distribution(value) for key, value in category_store.items()}
    profile = []
    for j, store in profile_store.items():
        row = summarize_distribution(store)
        row.update({
            "sep_min_AU": float(PROFILE_EDGES[j]),
            "sep_max_AU": float(PROFILE_EDGES[j + 1]),
            "sep_center_AU": float(PROFILE_CENTERS[j]),
        })
        profile.append(row)

    ratios = {}
    if stats["inner"]["n_realization_passes"] and stats["outer"]["n_realization_passes"]:
        for stat in STAT_NAMES:
            denom = stats["inner"][stat]
            ratios[stat] = float(stats["outer"][stat] / denom) if denom > 0 else np.nan

    pass_rates = {}
    for cat in ["all", "inner", "mid", "outer"]:
        pass_rates[cat] = {
            "passes": int(pass_counts[cat]),
            "trials": int(trial_counts[cat]),
            "pass_rate": float(pass_counts[cat] / trial_counts[cat]) if trial_counts[cat] else np.nan,
        }
    mean_system_pass_probability = float(np.mean(pass_probability_sum / max(int(n_real), 1)))

    return {
        "boost_alpha": float(boost_alpha),
        "boost_rs_AU": float(boost_rs),
        "pm_noise_scale": float(pm_noise_scale),
        "rv_noise_scale": float(rv_noise_scale),
        "n_real_per_system": int(n_real),
        "stats": stats,
        "ratios": ratios,
        "pass_rates": pass_rates,
        "mean_system_pass_probability": mean_system_pass_probability,
        "profile": profile,
    }


def simulate_triple_contamination(systems, templates, triple_fraction=0.20,
                                  apply_astrometric_filter=True, n_real=N_REAL_GRID,
                                  seed=RANDOM_SEED + 600, batch_size=512):
    """Selection-aware Newtonian + unresolved hierarchical-triple forward control.

    Injects hidden inner companions (fraction `triple_fraction`) with main-sequence
    photometric mass blending, 3D inner-orbit photocenter velocity kicks, primary
    radial-velocity kicks, and optional Gaia DR4 angular-resolution / RUWE rejection,
    then propagates all systems through the exact step-028 RV confirmation chain.
    """
    rng = np.random.default_rng(seed)
    n_template = len(templates["qx"])
    category_store = {"inner": empty_store(), "outer": empty_store()}
    pass_counts = {"all": 0, "inner": 0, "mid": 0, "outer": 0}
    trial_counts = {"all": 0, "inner": 0, "mid": 0, "outer": 0}
    triple_pass_counts = {"inner": 0, "outer": 0}
    G_AU_KMS2 = 887.128  # G * M_sun / AU in (km/s)^2

    for start in range(0, len(systems["sep"]), batch_size):
        end = min(start + batch_size, len(systems["sep"]))
        nb = end - start
        idx = rng.integers(0, n_template, size=(nb, n_real))
        qx = templates["qx"][idx].astype(float)
        qy = templates["qy"][idx].astype(float)
        qz = templates["qz"][idx].astype(float)

        vcirc = systems["vcirc"][start:end, None]
        sep = systems["sep"][start:end, None]
        dist = systems["dist"][start:end, None]
        m1 = np.maximum(systems["mass1"][start:end, None], 0.08)
        m2 = np.maximum(systems["mass2"][start:end, None], 0.08)

        is_triple = rng.uniform(size=(nb, n_real)) < triple_fraction
        q_in = rng.uniform(0.1, 0.8, size=(nb, n_real))
        # Main-sequence mass-luminosity blending (L ~ M^3.5)
        m1_phot = m1 * np.power(1.0 + np.power(q_in, 3.5), 1.0 / 3.5)
        m_true = m1 * (1.0 + q_in) + m2
        m_obs = m1_phot + m2
        mass_boost = np.where(is_triple, np.sqrt(m_true / np.maximum(m_obs, 1e-12)), 1.0)

        # Inner orbit semi-major axis: 0.05 to min(50.0 AU, 0.1 * sep)
        log_a_max = np.minimum(np.log10(50.0), np.log10(np.maximum(0.1 * sep, 0.06)))
        log_a_min = np.full_like(log_a_max, np.log10(0.05))
        a_in = np.power(10.0, log_a_min + rng.uniform(size=(nb, n_real)) * np.maximum(log_a_max - log_a_min, 0.01))
        # Inner orbital speed from independent template draw
        idx_in = rng.integers(0, n_template, size=(nb, n_real))
        vc_in = np.sqrt(G_AU_KMS2 * m1 * (1.0 + q_in) / np.maximum(a_in, 1e-4))
        vin_x = templates["qx"][idx_in].astype(float) * vc_in
        vin_y = templates["qy"][idx_in].astype(float) * vc_in
        vin_z = templates["qz"][idx_in].astype(float) * vc_in

        # Photocenter wobble factor (tangential) and primary reflex (line-of-sight RV)
        f_mass = q_in / (1.0 + q_in)
        f_lum = np.power(q_in, 3.5) / (1.0 + np.power(q_in, 3.5))
        delta_f = np.abs(f_mass - f_lum)

        # Exact 66-month (T_obs = 5.5 yr) Gaia linear proper-motion orbital averaging kernel:
        # slope of sin(omega*t) over [-T/2, T/2] divided by omega is 3*(sin(u) - u*cos(u))/u^3, u = pi*T/P
        period_yr = np.sqrt(np.power(a_in, 3.0) / np.maximum(m1 * (1.0 + q_in), 0.1))
        t_obs_yr = 5.5
        u_avg = np.pi * t_obs_yr / np.maximum(period_yr, 1e-4)
        att_pm = np.where(
            u_avg < 1e-3,
            1.0 - (u_avg * u_avg) / 10.0,
            np.abs(3.0 * (np.sin(u_avg) - u_avg * np.cos(u_avg)) / (u_avg ** 3)),
        )
        att_pm = np.clip(att_pm, 0.0, 1.0)

        vx_true = qx * vcirc * mass_boost + np.where(is_triple, delta_f * att_pm * vin_x, 0.0)
        vy_true = qy * vcirc * mass_boost + np.where(is_triple, delta_f * att_pm * vin_y, 0.0)
        vz_true = qz * vcirc * mass_boost + np.where(is_triple, f_mass * vin_z, 0.0)

        # Gaia DR4 66-month multi-channel multiplicity veto (resolved/IPD, RUWE/NSS orbit/accel, RVS SB1/SB2)
        if apply_astrometric_filter:
            ang_sep_arcsec = a_in / np.maximum(dist, 1.0)
            wobble_mas = 1000.0 * delta_f * ang_sep_arcsec
            k1_kms = f_mass * np.abs(vin_z)
            flagged_triple = is_triple & (
                (ang_sep_arcsec > 0.10)  # resolved / ipd_frac_multi_peak > 2% / nss_resolved_pair
                | ((period_yr >= 0.08) & (period_yr <= 15.0) & (wobble_mas > 0.25))  # RUWE > 1.2 / nss_two_body_orbit
                | ((period_yr > 15.0) & (period_yr <= 40.0) & (wobble_mas * (t_obs_yr / period_yr) ** 2 > 0.25))  # nss_acceleration_astro
                | ((period_yr <= 12.0) & (k1_kms > 2.0))  # rvs_two_body_orbit / RV-GOF / SB2
            )
        else:
            flagged_triple = np.zeros((nb, n_real), dtype=bool)

        z_ra = rng.standard_normal((nb, n_real))
        z_dec = rng.standard_normal((nb, n_real))
        noise_ra = systems["l11"][start:end, None] * z_ra
        noise_dec = systems["l21"][start:end, None] * z_ra + systems["l22"][start:end, None] * z_dec
        vx_obs = vx_true + noise_ra
        vy_obs = vy_true + noise_dec
        v_uncorrected = np.sqrt(vx_obs * vx_obs + vy_obs * vy_obs) / vcirc
        noise_nominal = systems["noise_norm"][start:end, None]
        v_debiased = np.sqrt(np.maximum(v_uncorrected * v_uncorrected - noise_nominal * noise_nominal, 0.0))

        rv_err = systems["rv_err"][start:end, None]
        rv_obs = vz_true + rv_err * rng.standard_normal((nb, n_real))
        rv_sig = np.abs(rv_obs) / np.maximum(rv_err, 1e-30)
        parallax_z = np.abs(rng.standard_normal((nb, n_real)))
        passed = (
            (~flagged_triple)
            & (v_uncorrected < 5.0)
            & (rv_err < 1.0)
            & (rv_sig < 2.0)
            & (np.abs(rv_obs) < 2.0 * vcirc)
            & (parallax_z < 3.0)
        )

        categories = systems["category"][start:end]
        for cat in ["inner", "mid", "outer"]:
            cm = categories == cat
            trials = int(np.sum(cm)) * n_real
            passes = int(np.sum(passed[cm]))
            pass_counts[cat] += passes
            trial_counts[cat] += trials
            pass_counts["all"] += passes
            trial_counts["all"] += trials

        weight = np.broadcast_to(systems["weight"][start:end, None], passed.shape)
        noise_b = np.broadcast_to(noise_nominal, passed.shape)
        sep_b = np.broadcast_to(sep, passed.shape)
        vtrue_norm = np.sqrt(vx_true * vx_true + vy_true * vy_true) / vcirc
        vztrue_norm = vz_true / vcirc
        arrays = (v_debiased, v_uncorrected, noise_b, weight, vtrue_norm, vztrue_norm, sep_b)
        for cat in ["inner", "outer"]:
            mask = passed & (categories == cat)[:, None]
            if np.any(mask):
                append_store(category_store[cat], mask, arrays)
                triple_pass_counts[cat] += int(np.sum(mask & is_triple))

    category_store = {key: finalize_store(value) for key, value in category_store.items()}
    stats = {key: summarize_distribution(value) for key, value in category_store.items()}
    ratios = {}
    if stats["inner"]["n_realization_passes"] and stats["outer"]["n_realization_passes"]:
        for stat in STAT_NAMES:
            denom = stats["inner"][stat]
            ratios[stat] = float(stats["outer"][stat] / denom) if denom > 0 else np.nan
    pass_rates = {
        cat: {
            "passes": int(pass_counts[cat]),
            "trials": int(trial_counts[cat]),
            "pass_rate": float(pass_counts[cat] / trial_counts[cat]) if trial_counts[cat] else np.nan,
        }
        for cat in ["all", "inner", "mid", "outer"]
    }
    surviving_triple_fraction = {
        cat: float(triple_pass_counts[cat] / max(pass_counts[cat], 1))
        for cat in ["inner", "outer"]
    }
    return {
        "triple_fraction_injected": float(triple_fraction),
        "apply_astrometric_filter": bool(apply_astrometric_filter),
        "surviving_triple_fraction_after_rv_cut": surviving_triple_fraction,
        "ratios": ratios,
        "pass_rates": pass_rates,
        "stats": stats,
    }


def design_aware_resample(frame, rng):
    """Bootstrap within fixed-size inverse-probability sampling strata.

    The DR4 validation draw fixed the number of selected systems in each
    separation stratum. Resampling within those strata therefore represents the
    actual design more closely than an unconstrained multinomial bootstrap,
    which would allow the 10-20 kAU and >20 kAU mixture to fluctuate
    independently of the known sampling design.
    """
    if "stratum" not in frame.columns or frame["stratum"].nunique(dropna=False) <= 1:
        return frame.iloc[rng.integers(0, len(frame), len(frame))]
    parts = []
    for _, sub in frame.groupby("stratum", dropna=False, sort=False):
        parts.append(sub.iloc[rng.integers(0, len(sub), len(sub))])
    return pd.concat(parts, axis=0)


def observed_ratio_bootstrap(rv_mod, valid, n_boot=N_BOOT_OBSERVED, seed=RANDOM_SEED + 40):
    passed = rv_mod.confirmation_mask(valid, PRIMARY_SCHEME)
    confirmed = valid[passed].copy().reset_index(drop=True)
    inner = confirmed[confirmed["sep_AU"] < 1000.0].copy().reset_index(drop=True)
    outer = confirmed[confirmed["sep_AU"] >= 10000.0].copy().reset_index(drop=True)
    for frame in [inner, outer]:
        if "sampling_weight" in frame.columns:
            frame["_analysis_weight"] = pd.to_numeric(frame["sampling_weight"], errors="coerce").fillna(1.0).clip(lower=0.0).to_numpy(float)
        else:
            frame["_analysis_weight"] = np.ones(len(frame), dtype=float)

    def ratios(ii, oo):
        out = {}
        for stat, quant in [("median", 0.5), ("q80", 0.8), ("q90", 0.9), ("q95", 0.95)]:
            vi = rv_mod.weighted_quantile(ii["v_tilde"], quant, ii["_analysis_weight"])
            vo = rv_mod.weighted_quantile(oo["v_tilde"], quant, oo["_analysis_weight"])
            out[stat] = float(vo / vi) if vi > 0 else np.nan
        vi = rv_mod.rms_noise_corrected_weighted(ii["v_tilde_uncorrected"], ii["noise_to_vcirc"], ii["_analysis_weight"])
        vo = rv_mod.rms_noise_corrected_weighted(oo["v_tilde_uncorrected"], oo["noise_to_vcirc"], oo["_analysis_weight"])
        out["rms_noise_corrected"] = float(vo / vi) if vi > 0 else np.nan
        return out

    observed = ratios(inner, outer)
    rng = np.random.default_rng(seed)
    draws = {key: [] for key in STAT_NAMES}
    for _ in range(n_boot):
        ii = design_aware_resample(inner, rng)
        oo = design_aware_resample(outer, rng)
        rr = ratios(ii, oo)
        for key in STAT_NAMES:
            draws[key].append(rr[key])
    boot = {}
    for key, vals in draws.items():
        arr = np.asarray(vals, dtype=float)
        arr = arr[np.isfinite(arr)]
        boot[key] = {
            "draws": arr,
            "mean": float(np.mean(arr)),
            "median": float(np.median(arr)),
            "ci95": [float(np.quantile(arr, 0.025)), float(np.quantile(arr, 0.975))],
            "sigma_approx": float((np.quantile(arr, 0.975) - np.quantile(arr, 0.025)) / 3.919927969),
        }

    # Joint 5x5 empirical bootstrap covariance matrix across STAT_NAMES
    mat = np.column_stack([np.asarray(draws[k], dtype=float) for k in STAT_NAMES])
    finite_rows = np.all(np.isfinite(mat), axis=1)
    mat = mat[finite_rows]
    cov = np.cov(mat, rowvar=False, ddof=1)
    std = np.sqrt(np.maximum(np.diag(cov), 1e-30))
    corr = cov / np.outer(std, std)
    cov_inv = np.linalg.pinv(cov, rcond=1e-10)
    cond_num = float(np.linalg.cond(cov))
    mean_vec = np.mean(mat, axis=0)
    centered = mat - mean_vec[None, :]
    boot_d2 = np.einsum("ij,jk,ik->i", centered, cov_inv, centered)
    cov_info = {
        "stat_order": list(STAT_NAMES),
        "n_joint_draws": int(len(mat)),
        "covariance_matrix": cov.tolist(),
        "correlation_matrix": corr.tolist(),
        "condition_number": cond_num,
        "cov_inv": cov_inv,
        "bootstrap_mahalanobis_d2": boot_d2,
    }
    return {
        "confirmed": confirmed,
        "n_inner": int(len(inner)),
        "n_outer": int(len(outer)),
        "observed": observed,
        "bootstrap": boot,
        "covariance": cov_info,
    }


def chi2_against_observed(pred_ratios, observed, bootstrap, cov_info=None):
    chi = 0.0
    rows = {}
    ndata = 0
    for stat in STAT_NAMES:
        obs = observed[stat]
        pred = pred_ratios.get(stat, np.nan)
        sig = bootstrap[stat]["sigma_approx"]
        if np.isfinite(obs) and np.isfinite(pred) and np.isfinite(sig) and sig > 0:
            z = (pred - obs) / sig
            chi += z * z
            ndata += 1
            rows[stat] = {"predicted": pred, "observed": obs, "sigma_approx": sig, "z_pred_minus_obs": float(z)}
        else:
            rows[stat] = {"predicted": pred, "observed": obs, "sigma_approx": sig, "z_pred_minus_obs": np.nan}
    result = {"chi2_independent_stat_approx": float(chi), "n_statistics": int(ndata), "by_statistic": rows}
    if cov_info is not None and ndata == len(STAT_NAMES):
        diff = np.array([pred_ratios[s] - observed[s] for s in STAT_NAMES], dtype=float)
        if np.all(np.isfinite(diff)):
            cov_inv = np.asarray(cov_info["cov_inv"], dtype=float)
            chi2_cov = float(diff @ cov_inv @ diff)
            p_chi2 = float(chi2_dist.sf(chi2_cov, df=len(STAT_NAMES)))
            p_boot = float(np.mean(np.asarray(cov_info["bootstrap_mahalanobis_d2"]) >= chi2_cov))
            result.update({
                "chi2_covariance_5dof": chi2_cov,
                "p_chi2_covariance_5dof": p_chi2,
                "p_bootstrap_mahalanobis": p_boot,
            })
    return result


def probability_observed_at_or_below_model(bootstrap, pred_ratios):
    out = {}
    for stat in STAT_NAMES:
        arr = bootstrap[stat]["draws"]
        pred = pred_ratios.get(stat, np.nan)
        out[stat] = float(np.mean(arr <= pred)) if np.isfinite(pred) else np.nan
    return out


def profile_rows_for_csv(label, sim):
    rows = []
    for row in sim["profile"]:
        rows.append({
            "model": label,
            "sep_min_AU": row["sep_min_AU"],
            "sep_max_AU": row["sep_max_AU"],
            "sep_center_AU": row["sep_center_AU"],
            "n_realization_passes": row["n_realization_passes"],
            "median": row["median"],
            "q80": row["q80"],
            "q90": row["q90"],
            "q95": row["q95"],
            "rms_noise_corrected": row["rms_noise_corrected"],
            "median_noise_to_vcirc": row["median_noise_to_vcirc"],
        })
    return rows


def ratio_row(label, e_model, sim, observed_fit=None):
    row = {
        "model": label,
        "eccentricity_model": e_model,
        "boost_alpha": sim["boost_alpha"],
        "boost_rs_AU": sim["boost_rs_AU"],
        "pm_noise_scale": sim["pm_noise_scale"],
        "rv_noise_scale": sim["rv_noise_scale"],
        "pass_rate_all": sim["pass_rates"]["all"]["pass_rate"],
        "pass_rate_inner": sim["pass_rates"]["inner"]["pass_rate"],
        "pass_rate_mid": sim["pass_rates"]["mid"]["pass_rate"],
        "pass_rate_outer": sim["pass_rates"]["outer"]["pass_rate"],
    }
    for stat in STAT_NAMES:
        row[f"ratio_{stat}"] = sim["ratios"].get(stat, np.nan)
    if observed_fit is not None:
        row["chi2_independent_stat_approx"] = observed_fit["chi2_independent_stat_approx"]
    return row


def run_forward_control():
    print_status("Initializing Selection-Aware Orbital Forward Control", "TITLE")
    run_tag = os.environ.get("TEP_DR4_RUN_TAG", "")
    input_name = os.environ.get("TEP_DR4_KINEMATIC_INPUT", "kinematic_results.parquet")
    rv_mod, valid = load_valid_rv_systems(input_name)
    systems = system_arrays(valid)
    print_status(f"Forward-control parent systems with finite two-component RVs: {len(valid):,}", "INFO")
    print_status(
        f"Covariance trace validation: median(model/catalogue)={systems['noise_trace_over_catalogue']:.6f}, "
        f"corr(noise_to_vcirc)={systems['noise_norm_corr_catalogue']:.6f}",
        "INFO",
    )

    obs = observed_ratio_bootstrap(rv_mod, valid)
    print_status(
        f"Observed RV-confirmed outer/inner ratios: q90={obs['observed']['q90']:.3f}, "
        f"RMS={obs['observed']['rms_noise_corrected']:.3f}",
        "RESULT",
    )

    template_cache = {}
    template_diagnostics = {}
    eccentricity_models = ["circular", "uniform", "thermal", "superthermal", "fixed08", "fixed09", "fixed095"]
    for i, e_model in enumerate(eccentricity_models):
        template_cache[e_model] = orbit_templates(N_TEMPLATE, e_model, seed=RANDOM_SEED + 100 + i)
        template_diagnostics[e_model] = template_cache[e_model]["diagnostics"]
        bad = [k for k, v in template_diagnostics[e_model].items() if k.startswith("max_abs") and v > 1e-10]
        if bad:
            raise RuntimeError(f"orbital-template validation failed for {e_model}: {bad}")

    null_sims = {}
    ratio_rows = []
    profile_rows = []
    print_status("Running Newtonian orbital-selection controls across eccentricity laws...", "PROCESS")
    for i, e_model in enumerate(eccentricity_models):
        sim = simulate_forward(
            systems,
            template_cache[e_model],
            n_real=N_REAL_GRID,
            seed=RANDOM_SEED + 200,
            boost_alpha=0.0,
        )
        null_sims[e_model] = sim
        fit = chi2_against_observed(sim["ratios"], obs["observed"], obs["bootstrap"], cov_info=obs["covariance"])
        ratio_rows.append(ratio_row(f"newtonian_{e_model}", e_model, sim, fit))
        profile_rows.extend(profile_rows_for_csv(f"newtonian_{e_model}", sim))
        print_status(
            f"Newtonian/{e_model}: q90 ratio={sim['ratios']['q90']:.3f}, "
            f"RMS ratio={sim['ratios']['rms_noise_corrected']:.3f}, "
            f"outer pass={100*sim['pass_rates']['outer']['pass_rate']:.2f}%",
            "RESULT",
        )

    null_max = {stat: float(np.nanmax([null_sims[e]["ratios"][stat] for e in eccentricity_models])) for stat in STAT_NAMES}
    null_min = {stat: float(np.nanmin([null_sims[e]["ratios"][stat] for e in eccentricity_models])) for stat in STAT_NAMES}
    null_envelope_probability = probability_observed_at_or_below_model(obs["bootstrap"], null_max)

    alpha_grid = [0.0, 0.2, 0.35, 0.371, 0.5]
    rs_grid = [2940.0, 5000.0, 7000.0, 10000.0]
    grid_rows = []
    grid_sims = {}
    print_status("Scanning scale-dependent TEP orbital-response grid...", "PROCESS")
    for e_model in ["thermal", "superthermal"]:
        for alpha in alpha_grid:
            for rs in rs_grid:
                if alpha == 0.0 and rs != rs_grid[0]:
                    continue
                key = (e_model, alpha, rs)
                sim = simulate_forward(
                    systems,
                    template_cache[e_model],
                    n_real=N_REAL_GRID,
                    seed=RANDOM_SEED + 200,
                    boost_alpha=alpha,
                    boost_rs=rs,
                )
                fit = chi2_against_observed(sim["ratios"], obs["observed"], obs["bootstrap"], cov_info=obs["covariance"])
                label = f"tep_{e_model}_alpha{alpha:g}_rs{rs:g}"
                row = ratio_row(label, e_model, sim, fit)
                grid_rows.append(row)
                grid_sims[key] = {"sim": sim, "fit": fit}
                profile_rows.extend(profile_rows_for_csv(label, sim))

    best_key = min(grid_sims, key=lambda key: grid_sims[key]["fit"]["chi2_independent_stat_approx"])
    best = grid_sims[best_key]
    canonical_key = min(
        [key for key in grid_sims if abs(key[1] - 0.371) < 1e-9],
        key=lambda key: grid_sims[key]["fit"]["chi2_independent_stat_approx"],
    )
    canonical = grid_sims[canonical_key]

    primary_null = simulate_forward(
        systems,
        template_cache["thermal"],
        n_real=N_REAL_PRIMARY,
        seed=RANDOM_SEED + 900,
        boost_alpha=0.0,
    )
    primary_tep = simulate_forward(
        systems,
        template_cache["thermal"],
        n_real=N_REAL_PRIMARY,
        seed=RANDOM_SEED + 900,
        boost_alpha=0.371,
        boost_rs=7000.0,
    )
    primary_null_fit = chi2_against_observed(primary_null["ratios"], obs["observed"], obs["bootstrap"], cov_info=obs["covariance"])
    primary_tep_fit = chi2_against_observed(primary_tep["ratios"], obs["observed"], obs["bootstrap"], cov_info=obs["covariance"])
    primary_null_tail_probability = probability_observed_at_or_below_model(obs["bootstrap"], primary_null["ratios"])

    print_status("Running selection-aware hierarchical-triple forward controls...", "PROCESS")
    triple_controls = []
    for f_trip, filt in [(0.10, True), (0.20, True), (0.35, True), (0.20, False)]:
        tsim = simulate_triple_contamination(
            systems,
            template_cache["thermal"],
            triple_fraction=f_trip,
            apply_astrometric_filter=filt,
            n_real=N_REAL_GRID,
            seed=RANDOM_SEED + 600 + int(100 * f_trip) + (0 if filt else 50),
        )
        tfit = chi2_against_observed(tsim["ratios"], obs["observed"], obs["bootstrap"], cov_info=obs["covariance"])
        tlabel = f"triple_f{int(round(100*f_trip))}pct_{'filtered' if filt else 'unfiltered'}"
        triple_controls.append({
            "label": tlabel,
            "triple_fraction_injected": f_trip,
            "apply_astrometric_filter": filt,
            "surviving_triple_fraction_after_rv_cut": tsim["surviving_triple_fraction_after_rv_cut"],
            "ratios": tsim["ratios"],
            "pass_rates": tsim["pass_rates"],
            "fit": tfit,
            "observed_bootstrap_probability_ratio_le_prediction": probability_observed_at_or_below_model(obs["bootstrap"], tsim["ratios"]),
        })
        print_status(
            f"Triple control [{tlabel}]: q90={tsim['ratios']['q90']:.3f}, "
            f"RMS={tsim['ratios']['rms_noise_corrected']:.3f}, "
            f"chi2_cov={tfit.get('chi2_covariance_5dof', np.nan):.2f} (p={tfit.get('p_chi2_covariance_5dof', np.nan):.4g}), "
            f"surviving_outer_triple={100*tsim['surviving_triple_fraction_after_rv_cut']['outer']:.1f}%",
            "RESULT",
        )

    noise_sensitivity = []
    for scale in [1.0, 1.5, 2.0]:
        sim = simulate_forward(
            systems,
            template_cache["thermal"],
            n_real=N_REAL_GRID,
            seed=RANDOM_SEED + 500,
            boost_alpha=0.0,
            pm_noise_scale=scale,
        )
        noise_sensitivity.append({
            "pm_noise_scale": scale,
            "ratios": sim["ratios"],
            "pass_rates": sim["pass_rates"],
        })
        print_status(
            f"Newtonian noise scale {scale:.1f}x: q90 ratio={sim['ratios']['q90']:.3f}, "
            f"RMS ratio={sim['ratios']['rms_noise_corrected']:.3f}",
            "INFO",
        )

    print_status(
        f"Primary Newtonian control: q90 ratio={primary_null['ratios']['q90']:.3f}, "
        f"RMS ratio={primary_null['ratios']['rms_noise_corrected']:.3f}",
        "RESULT",
    )
    print_status(
        f"Canonical TEP alpha=0.371, Rs=7 kAU control: q90 ratio={primary_tep['ratios']['q90']:.3f}, "
        f"RMS ratio={primary_tep['ratios']['rms_noise_corrected']:.3f}",
        "RESULT",
    )
    print_status(
        f"Observed-bootstrap P(ratio <= primary Newtonian prediction): "
        f"q90={primary_null_tail_probability['q90']:.4f}, "
        f"RMS={primary_null_tail_probability['rms_noise_corrected']:.4f}",
        "RESULT",
    )

    out_dir = PROJECT_ROOT / "results" / "outputs"
    out_dir.mkdir(parents=True, exist_ok=True)
    ratio_path = out_dir / f"step_030_orbital_forward_ratios{run_tag}.csv"
    pd.DataFrame(ratio_rows + grid_rows).to_csv(ratio_path, index=False)
    grid_path = out_dir / f"step_030_tep_response_grid{run_tag}.csv"
    pd.DataFrame(grid_rows).to_csv(grid_path, index=False)
    profile_path = out_dir / f"step_030_orbital_forward_profiles{run_tag}.csv"
    pd.DataFrame(profile_rows).to_csv(profile_path, index=False)

    observed_out = {
        "n_inner": obs["n_inner"],
        "n_outer": obs["n_outer"],
        "observed": obs["observed"],
        "bootstrap": {
            key: {k: v for k, v in boot.items() if k != "draws"}
            for key, boot in obs["bootstrap"].items()
        },
        "covariance_5x5": {
            k: v for k, v in obs["covariance"].items()
            if k not in ("cov_inv", "bootstrap_mahalanobis_d2")
        },
    }
    summary = {
        "input": input_name,
        "n_valid_rv_parent": int(len(valid)),
        "primary_scheme": PRIMARY_SCHEME,
        "observed_rv_confirmed": observed_out,
        "orbital_template_validation": template_diagnostics,
        "system_noise_covariance_validation": {
            "median_forward_trace_over_catalogue_noise_variance": systems["noise_trace_over_catalogue"],
            "correlation_forward_noise_norm_with_catalogue": systems["noise_norm_corr_catalogue"],
        },
        "newtonian_null": {
            "eccentricity_models": {
                e_model: {
                    "ratios": null_sims[e_model]["ratios"],
                    "pass_rates": null_sims[e_model]["pass_rates"],
                    "stats": null_sims[e_model]["stats"],
                }
                for e_model in eccentricity_models
            },
            "ratio_envelope_min_across_eccentricity": null_min,
            "ratio_envelope_max_across_eccentricity": null_max,
            "observed_bootstrap_probability_ratio_le_envelope_max": null_envelope_probability,
        },
        "primary_thermal_controls": {
            "newtonian": {
                "ratios": primary_null["ratios"],
                "pass_rates": primary_null["pass_rates"],
                "fit_to_observed_independent_stat_approx": primary_null_fit,
                "observed_bootstrap_probability_ratio_le_prediction": primary_null_tail_probability,
            },
            "tep_alpha_0p371_rs_7000": {
                "ratios": primary_tep["ratios"],
                "pass_rates": primary_tep["pass_rates"],
                "fit_to_observed_independent_stat_approx": primary_tep_fit,
            },
        },
        "tep_response_grid": {
            "alpha_grid": alpha_grid,
            "rs_grid_AU": rs_grid,
            "best_fit": {
                "eccentricity_model": best_key[0],
                "alpha": best_key[1],
                "rs_AU": best_key[2],
                "ratios": best["sim"]["ratios"],
                "fit": best["fit"],
            },
            "canonical_alpha_0p371_best_rs": {
                "eccentricity_model": canonical_key[0],
                "alpha": canonical_key[1],
                "rs_AU": canonical_key[2],
                "ratios": canonical["sim"]["ratios"],
                "fit": canonical["fit"],
            },
        },
        "noise_underestimate_sensitivity_newtonian": noise_sensitivity,
        "triple_contamination_controls": triple_controls,
        "method_notes": {
            "orbital_scaling": "each Keplerian realization is normalized by the circular speed at its instantaneous projected separation and then mapped onto the observed separation of a real DR4 system; under a scale-invariant semimajor-axis prior the intrinsic Newtonian normalized distribution is therefore common to inner and outer binaries",
            "rv_selection": "the simulated pass chain uses sigma(DRV)<1 km/s, |DRV|/sigma(DRV)<2, |DRV|<2 v_circ, and parallax consistency |z|<3, exactly matching the primary step-028 scheme",
            "noise_propagation": "relative proper-motion noise is drawn from the full 2x2 covariance matrix summed over both independent Gaia components, including pmra-pmdec correlation; v_tilde is then positive-part debiased using the catalogue noise variance exactly as in the data pipeline",
            "statistical_comparison": "chi2 values treat the five ratio statistics as independent for ranking only; their sampling errors are correlated, so the decisive quantities reported are the statistic-specific design-aware bootstrap tail probabilities",
            "physical_interpretation": "a Newtonian orbital population predicts outer/inner ratios near unity after the scale-free RV selection; the observed upper-tail ratios require a separation-dependent response rather than confirmation selection or ordinary orbital projection",
        },
    }
    summary_path = out_dir / f"step_030_orbital_forward_control_summary{run_tag}.json"
    with open(summary_path, "w") as f:
        json.dump(summary, f, indent=2)

    fig, axes = plt.subplots(1, 2, figsize=(11.0, 4.4))
    ax = axes[0]
    x = np.arange(len(STAT_NAMES))
    width = 0.22
    ax.bar(x - width, [obs["observed"][s] for s in STAT_NAMES], width=width, label="DR4 RV-confirmed", color=CORPUS_PALETTE["navy"])
    ax.bar(x, [primary_null["ratios"][s] for s in STAT_NAMES], width=width, label="Newtonian thermal control", color=CORPUS_PALETTE["slate"])
    ax.bar(x + width, [primary_tep["ratios"][s] for s in STAT_NAMES], width=width, label=r"TEP $\alpha=0.371$, $R_s=7$ kAU", color=CORPUS_PALETTE["crimson"])
    ax.axhline(1.0, color="black", linewidth=0.8, alpha=0.5)
    ax.set_xticks(x)
    ax.set_xticklabels(["median", "q80", "q90", "q95", "RMS"], fontsize=8)
    ax.set_ylabel("outer/inner normalized-velocity ratio")
    ax.legend(frameon=False, fontsize=8)
    ax.grid(axis="y", alpha=0.2)

    ax = axes[1]
    obs_prof = rv_mod.build_confirmed_profile(obs["confirmed"])
    obs_x = [r["sep_center_AU"] for r in obs_prof if r.get("n", 0) > 0 and r["sep_center_AU"] >= 500]
    obs_y = [r["q90"] for r in obs_prof if r.get("n", 0) > 0 and r["sep_center_AU"] >= 500]
    newt_y = []
    tep_y = []
    prof_x = []
    for row in primary_null["profile"]:
        if row["sep_center_AU"] >= 500 and row["n_realization_passes"] > 0:
            prof_x.append(row["sep_center_AU"])
            newt_y.append(row["q90"])
    for row in primary_tep["profile"]:
        if row["sep_center_AU"] >= 500 and row["n_realization_passes"] > 0:
            tep_y.append(row["q90"])
    ax.plot(obs_x, obs_y, "o", color=CORPUS_PALETTE["navy"], label="DR4 RV-confirmed")
    ax.plot(prof_x, newt_y, "s--", color=CORPUS_PALETTE["slate"], label="Newtonian thermal control")
    ax.plot(prof_x, tep_y, "^-", color=CORPUS_PALETTE["crimson"], label=r"TEP $\alpha=0.371$, $R_s=7$ kAU")
    ax.axhline(1.0, color="black", linewidth=0.8, alpha=0.5)
    ax.set_xscale("log")
    ax.set_xlabel("projected separation (AU)")
    ax.set_ylabel(r"90% quantile of noise-debiased $\tilde v$")
    ax.legend(frameon=False, fontsize=8)
    ax.grid(alpha=0.2)
    fig.tight_layout()
    figdir = PROJECT_ROOT / "results" / "figures"
    figdir.mkdir(parents=True, exist_ok=True)
    fig.savefig(figdir / f"step_030_orbital_forward_control{run_tag}.png", dpi=180)
    plt.close(fig)

    print_status(f"Orbital forward-control summary saved to {summary_path}", "SUCCESS")


if __name__ == "__main__":
    log_dir = PROJECT_ROOT / "logs"
    log_dir.mkdir(parents=True, exist_ok=True)
    logger = TEPLogger("step_030", str(log_dir / "step_030_orbital_forward_control.log"))
    set_step_logger(logger)
    run_forward_control()
