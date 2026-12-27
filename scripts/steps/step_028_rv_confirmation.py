#!/usr/bin/env python3
"""
Step 028: Independent Radial-Velocity Confirmation of Wide-Binary Candidates

R_chance_align is partly a proper-motion consistency statistic. It is therefore
not an independent arbiter of the high-velocity outer tail that TEP predicts.
This step uses the orthogonal line-of-sight velocity dimension to test whether
outer candidates are physically bound without selecting on their tangential
velocity.

The analysis has three parts:

1. Scale-free radial-velocity confirmation. A pair passes when its component
   radial-velocity difference is consistent with measurement errors, smaller
   than a fixed multiple of the Newtonian circular speed, and its parallaxes
   remain consistent. Because the orbital threshold is proportional to v_circ,
   the selection is scale invariant in the normalized velocity coordinate.

2. Local shuffle control. Each primary is paired with the secondary radial
   velocity of a different nearby system on the sky. This preserves the local
   Galactic velocity field and the RV error distribution while destroying
   physical binding. The control pass rate gives an empirical upper bound on
   the false-confirmation fraction among accepted candidates.

3. Kinematic validation. Inner/outer normalized-velocity ratios are measured
   in the RV-confirmed sample using noise-corrected second moments and upper
   quantiles. Systems flagged by R_chance but independently confirmed are
   compared with low-R systems in matched outer-separation strata. This tests
   whether the proper-motion-inconsistent population is merely unbound noise
   or contains a real bound high-velocity component.
"""

import json
import os
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy.spatial import cKDTree
from scipy.stats import beta as beta_dist

PROJECT_ROOT = Path(__file__).resolve().parent.parent.parent
sys.path.insert(0, str(PROJECT_ROOT))
from scripts.utils.strict_json import dump_strict

from scripts.utils.logger import TEPLogger, set_step_logger, print_status
from scripts.utils.stratified_bootstrap import design_aware_resample

PRIMARY_SCHEME = "scale2_err1_sig2_plx3"
CONTROL_NEIGHBOURS = 101
CONTROL_REPEATS = 200
BOOTSTRAP_REPEATS = 2000
RANDOM_SEED = 20261202

SCHEMES = {
    "fixed_err1_abs1_plx3": {
        "err_max": 1.0,
        "sig_max": np.inf,
        "orbit_factor": np.inf,
        "abs_max": 1.0,
        "plx_z_max": 3.0,
        "label": "fixed |DRV|<1 km/s, sigma(DRV)<1 km/s",
    },
    "scale2_err1_sig2_plx3": {
        "err_max": 1.0,
        "sig_max": 2.0,
        "orbit_factor": 2.0,
        "abs_max": np.inf,
        "plx_z_max": 3.0,
        "label": "scale-free |DRV|<2 v_circ, sigma(DRV)<1 km/s",
    },
    "scale3_err2_sig2_plx3": {
        "err_max": 2.0,
        "sig_max": 2.0,
        "orbit_factor": 3.0,
        "abs_max": np.inf,
        "plx_z_max": 3.0,
        "label": "looser scale-free |DRV|<3 v_circ, sigma(DRV)<2 km/s",
    },
}


def finite_float(series):
    return pd.to_numeric(series, errors="coerce").to_numpy(dtype=float)


def add_rv_metrics(df):
    out = df.copy()
    rv1 = pd.to_numeric(out["radial_velocity1"], errors="coerce")
    rv2 = pd.to_numeric(out["radial_velocity2"], errors="coerce")
    e1 = pd.to_numeric(out["radial_velocity_error1"], errors="coerce")
    e2 = pd.to_numeric(out["radial_velocity_error2"], errors="coerce")
    out["drv_abs"] = (rv1 - rv2).abs()
    out["drv_err"] = np.sqrt(e1 * e1 + e2 * e2)
    out["drv_sig"] = out["drv_abs"] / out["drv_err"]
    p1 = pd.to_numeric(out["parallax1"], errors="coerce")
    p2 = pd.to_numeric(out["parallax2"], errors="coerce")
    pe1 = pd.to_numeric(out["parallax_error1"], errors="coerce")
    pe2 = pd.to_numeric(out["parallax_error2"], errors="coerce")
    out["parallax_z"] = (p1 - p2).abs() / np.sqrt(pe1 * pe1 + pe2 * pe2)
    return out


def confirmation_mask_arrays(drv, drv_err, drv_sig, plx_z, v_circ, scheme):
    spec = SCHEMES[scheme]
    return (
        np.isfinite(drv)
        & np.isfinite(drv_err)
        & np.isfinite(drv_sig)
        & np.isfinite(plx_z)
        & np.isfinite(v_circ)
        & (drv_err > 0.0)
        & (v_circ > 0.0)
        & (drv_err < spec["err_max"])
        & (drv_sig < spec["sig_max"])
        & (drv < spec["orbit_factor"] * v_circ)
        & (drv < spec["abs_max"])
        & (plx_z < spec["plx_z_max"])
    )


def confirmation_mask(df, scheme):
    return confirmation_mask_arrays(
        finite_float(df["drv_abs"]),
        finite_float(df["drv_err"]),
        finite_float(df["drv_sig"]),
        finite_float(df["parallax_z"]),
        finite_float(df["v_circ_newton"]),
        scheme,
    )


def category_masks(df):
    sep = finite_float(df["sep_AU"])
    r = finite_float(df["R_chance_align"])
    return {
        "all": np.ones(len(df), dtype=bool),
        "inner_lt1000": sep < 1000.0,
        "sep_3000_10000": (sep >= 3000.0) & (sep < 10000.0),
        "outer_gt10000": sep >= 10000.0,
        "outer_lowR": (sep >= 10000.0) & (r < 0.01),
        "outer_midR": (sep >= 10000.0) & (r >= 0.01) & (r < 0.2),
        "outer_highR": (sep >= 10000.0) & (r >= 0.2),
    }


def summarise_pass_rates(valid, scheme):
    masks = category_masks(valid)
    passed = confirmation_mask(valid, scheme)
    rows = {}
    for name, mask in masks.items():
        n = int(np.sum(mask))
        npass = int(np.sum(passed & mask))
        rows[name] = {
            "n": n,
            "n_pass": npass,
            "pass_rate": float(npass / n) if n else np.nan,
        }
    return rows, passed


def build_local_neighbour_index(valid, k_neighbours=CONTROL_NEIGHBOURS):
    ra = np.deg2rad(finite_float(valid["ra1"]))
    dec = np.deg2rad(finite_float(valid["dec1"]))
    xyz = np.column_stack([
        np.cos(dec) * np.cos(ra),
        np.cos(dec) * np.sin(ra),
        np.sin(dec),
    ])
    tree = cKDTree(xyz)
    k = min(k_neighbours, len(valid))
    _, neighbours = tree.query(xyz, k=k)
    if neighbours.ndim == 1:
        neighbours = neighbours[:, None]
    return xyz, neighbours


def local_shuffle_control(valid, scheme, n_rep=CONTROL_REPEATS, seed=RANDOM_SEED, parallax_mode="parent_conditional"):
    """Empirical false-pass rate from local nonphysical pairings.

    The nearest-neighbour control deliberately pairs each primary with a
    secondary from a different binary system a few degrees away. It therefore
    retains the local line-of-sight Galactic velocity field while removing the
    binary correlation. For scale-free schemes the candidate's own v_circ is
    retained, matching the selection applied to the real candidate.

    In the parent-conditional mode the parallax-consistency part of the pass
    criterion is not reapplied to the shuffled control. This is the appropriate
    conservative comparison for candidates drawn from a parent catalogue that
    has already imposed positional/parallax association: it measures the
    additional false-pass power of the radial-velocity test alone. The
    unconditional mode, which reapplies parallax consistency to random nearby
    stars, is retained as a stronger but less parent-matched diagnostic.
    """
    rng = np.random.default_rng(seed)
    valid = valid.reset_index(drop=True)
    xyz, neighbours = build_local_neighbour_index(valid)
    n = len(valid)
    rv1 = finite_float(valid["radial_velocity1"])
    rv2 = finite_float(valid["radial_velocity2"])
    e1 = finite_float(valid["radial_velocity_error1"])
    e2 = finite_float(valid["radial_velocity_error2"])
    p1 = finite_float(valid["parallax1"])
    p2 = finite_float(valid["parallax2"])
    pe1 = finite_float(valid["parallax_error1"])
    pe2 = finite_float(valid["parallax_error2"])
    vcirc = finite_float(valid["v_circ_newton"])
    masks = category_masks(valid)

    accumulator = {name: [] for name in masks}
    pass_counts = {name: 0 for name in masks}
    trial_counts = {name: 0 for name in masks}
    mean_angular_sep = []
    for _ in range(n_rep):
        if neighbours.shape[1] > 1:
            offsets = rng.integers(1, neighbours.shape[1], size=n)
            js = neighbours[np.arange(n), offsets]
        else:
            js = rng.integers(0, n, size=n)
        drv = np.abs(rv1 - rv2[js])
        err = np.sqrt(e1 * e1 + e2[js] * e2[js])
        sig = drv / err
        plx_z = np.abs(p1 - p2[js]) / np.sqrt(pe1 * pe1 + pe2[js] * pe2[js])
        plx_eval = plx_z if parallax_mode == "unconditional" else np.zeros_like(plx_z)
        passed = confirmation_mask_arrays(drv, err, sig, plx_eval, vcirc, scheme)
        for name, mask in masks.items():
            if np.any(mask):
                accumulator[name].append(float(np.mean(passed[mask])))
                pass_counts[name] += int(np.sum(passed & mask))
                trial_counts[name] += int(np.sum(mask))
            else:
                accumulator[name].append(np.nan)
        dots = np.clip(np.sum(xyz * xyz[js], axis=1), -1.0, 1.0)
        mean_angular_sep.append(float(np.rad2deg(np.arccos(dots)).mean()))

    result = {}
    for name, values in accumulator.items():
        arr = np.asarray(values, dtype=float)
        x = pass_counts[name]
        trials = trial_counts[name]
        if trials > 0:
            upper95 = float(beta_dist.ppf(0.95, x + 1.0, trials - x + 1.0))
        else:
            upper95 = np.nan
        result[name] = {
            "control_pass_rate_mean": float(np.nanmean(arr)),
            "control_pass_rate_std": float(np.nanstd(arr)),
            "control_pass_rate_q95": float(np.nanquantile(arr, 0.95)),
            "control_pass_count_total": int(x),
            "control_trial_count_total": int(trials),
            "control_pass_rate_upper95": float(upper95),
        }
    return {
        "scheme": scheme,
        "n_repeats": int(n_rep),
        "neighbourhood_size": int(neighbours.shape[1]),
        "mean_control_angular_separation_deg": float(np.mean(mean_angular_sep)),
        "parallax_mode": parallax_mode,
        "rates": result,
    }


def merge_observed_control(observed, control):
    rows = {}
    for name, obs in observed.items():
        con = control["rates"].get(name, {})
        cmean = con.get("control_pass_rate_mean", np.nan)
        cupper = con.get("control_pass_rate_upper95", cmean)
        ratio = cupper / obs["pass_rate"] if obs["pass_rate"] > 0 and np.isfinite(cupper) else np.nan
        rows[name] = {
            **obs,
            **con,
            "false_confirmation_upper_bound": float(ratio) if np.isfinite(ratio) else np.nan,
            "minimum_physical_fraction_among_passed": float(max(0.0, 1.0 - ratio)) if np.isfinite(ratio) else np.nan,
        }
    return rows


def rms_noise_corrected(v_unc, noise):
    x = np.asarray(v_unc, dtype=float) ** 2 - np.asarray(noise, dtype=float) ** 2
    x = x[np.isfinite(x)]
    if len(x) == 0:
        return np.nan
    return float(np.sqrt(max(np.mean(x), 0.0)))


def analysis_weights(df, posterior_r=False):
    """Inverse-probability design weights, optionally multiplied by the binary posterior."""
    if "sampling_weight" in df.columns:
        w = pd.to_numeric(df["sampling_weight"], errors="coerce").fillna(1.0).clip(lower=0.0).to_numpy(dtype=float)
    else:
        w = np.ones(len(df), dtype=float)
    if posterior_r and "R_chance_align" in df.columns:
        r = finite_float(df["R_chance_align"])
        w = w * np.clip(1.0 - r, 0.0, 1.0)
    return w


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


def rms_noise_corrected_weighted(v_unc, noise, weights):
    v = np.asarray(v_unc, dtype=float)
    n = np.asarray(noise, dtype=float)
    w = np.asarray(weights, dtype=float)
    ok = np.isfinite(v) & np.isfinite(n) & np.isfinite(w) & (w > 0.0)
    if not np.any(ok):
        return np.nan
    x = v[ok] ** 2 - n[ok] ** 2
    mean_x = float(np.sum(w[ok] * x) / np.sum(w[ok]))
    return float(np.sqrt(max(mean_x, 0.0)))


def velocity_stats(df, use_design_weights=True, posterior_r=False):
    v = finite_float(df["v_tilde"])
    vu = finite_float(df["v_tilde_uncorrected"])
    noise = finite_float(df["noise_to_vcirc"])
    ok = np.isfinite(v)
    if np.sum(ok) == 0:
        return {"n": 0}
    vv = v[ok]
    if use_design_weights:
        w = analysis_weights(df, posterior_r=posterior_r)[ok]
    else:
        w = np.ones(np.sum(ok), dtype=float)
    return {
        "n": int(np.sum(ok)),
        "median": weighted_quantile(vv, 0.5, w),
        "q80": weighted_quantile(vv, 0.8, w),
        "q90": weighted_quantile(vv, 0.9, w),
        "q95": weighted_quantile(vv, 0.95, w),
        "rms_noise_corrected": rms_noise_corrected_weighted(vu[ok], noise[ok], w),
        "frac_gt_1p2": float(np.sum(w[vv > 1.2]) / np.sum(w)),
        "frac_gt_1p5": float(np.sum(w[vv > 1.5]) / np.sum(w)),
        "unweighted_median": float(np.median(vv)),
        "unweighted_q90": float(np.quantile(vv, 0.9)),
        "unweighted_rms_noise_corrected": rms_noise_corrected(vu[ok], noise[ok]),
        "weighting": "design_posterior_r" if posterior_r else ("design" if use_design_weights else "unweighted"),
        "median_noise_to_vcirc": float(np.nanmedian(noise[ok])),
        "median_R_chance_align": float(np.nanmedian(finite_float(df["R_chance_align"])[ok])),
        "median_mass_total": float(np.nanmedian(finite_float(df["mass_total"])[ok])),
        "median_distance_pc": float(np.nanmedian(finite_float(df["dist_pc"])[ok])),
    }


def build_confirmed_profile(confirmed):
    bins = [200.0, 500.0, 1000.0, 3000.0, 10000.0, 30000.0]
    rows = []
    for lo, hi in zip(bins[:-1], bins[1:]):
        sub = confirmed[(confirmed["sep_AU"] >= lo) & (confirmed["sep_AU"] < hi)]
        st = velocity_stats(sub)
        if st.get("n", 0) > 0:
            st.update({"sep_min_AU": lo, "sep_max_AU": hi, "sep_center_AU": float(np.sqrt(lo * hi))})
            rows.append(st)
    return rows


def bootstrap_outer_inner_ratios(confirmed, n_boot=BOOTSTRAP_REPEATS, seed=RANDOM_SEED + 1, posterior_r=False):
    rng = np.random.default_rng(seed)
    inner = confirmed[confirmed["sep_AU"] < 1000.0].copy().reset_index(drop=True)
    outer = confirmed[confirmed["sep_AU"] >= 10000.0].copy().reset_index(drop=True)
    if len(inner) < 10 or len(outer) < 20:
        return {"success": False, "reason": "insufficient RV-confirmed inner or outer systems"}
    inner["_analysis_weight"] = analysis_weights(inner, posterior_r=posterior_r)
    outer["_analysis_weight"] = analysis_weights(outer, posterior_r=posterior_r)

    def ratios(ii, oo):
        out = {}
        for qname, q in [("median", 0.5), ("q80", 0.8), ("q90", 0.9), ("q95", 0.95)]:
            bi = weighted_quantile(ii["v_tilde"], q, ii["_analysis_weight"])
            bo = weighted_quantile(oo["v_tilde"], q, oo["_analysis_weight"])
            out[qname] = float(bo / bi) if bi > 0 else np.nan
        bi = rms_noise_corrected_weighted(ii["v_tilde_uncorrected"], ii["noise_to_vcirc"], ii["_analysis_weight"])
        bo = rms_noise_corrected_weighted(oo["v_tilde_uncorrected"], oo["noise_to_vcirc"], oo["_analysis_weight"])
        out["rms_noise_corrected"] = float(bo / bi) if bi > 0 else np.nan
        return out

    observed = ratios(inner, outer)
    draws = {k: [] for k in observed}
    ni = len(inner)
    no = len(outer)
    for _ in range(n_boot):
        ii = design_aware_resample(inner, rng)
        oo = design_aware_resample(outer, rng)
        rr = ratios(ii, oo)
        for key, value in rr.items():
            draws[key].append(value)

    result = {
        "success": True,
        "n_inner": ni,
        "n_outer": no,
        "weighting": "design_posterior_r" if posterior_r else "design",
        "observed": observed,
        "bootstrap": {},
    }
    for key, vals in draws.items():
        arr = np.asarray(vals, dtype=float)
        arr = arr[np.isfinite(arr)]
        result["bootstrap"][key] = {
            "mean": float(np.mean(arr)),
            "median": float(np.median(arr)),
            "ci95": [float(np.quantile(arr, 0.025)), float(np.quantile(arr, 0.975))],
            "probability_ratio_le_1": float(np.mean(arr <= 1.0)),
        }
    return result


def stratified_difference(low, mid, statistic="median", n_boot=BOOTSTRAP_REPEATS, seed=RANDOM_SEED + 2):
    bins = [(10000.0, 20000.0), (20000.0, 30000.0), (30000.0, 50000.0)]
    rng = np.random.default_rng(seed)

    def stat_values(frame):
        v = finite_float(frame["v_tilde"])
        if len(v) < 4:
            return np.nan
        w = analysis_weights(frame)
        if statistic == "median":
            return weighted_quantile(v, 0.5, w)
        if statistic == "q80":
            return weighted_quantile(v, 0.8, w)
        if statistic == "q90":
            return weighted_quantile(v, 0.9, w)
        if statistic == "rms_noise_corrected":
            return rms_noise_corrected_weighted(frame["v_tilde_uncorrected"], frame["noise_to_vcirc"], w)
        raise ValueError(statistic)

    def one(low_frame, mid_frame):
        diffs = []
        weights = []
        details = []
        for lo, hi in bins:
            a = low_frame[(low_frame["sep_AU"] >= lo) & (low_frame["sep_AU"] < hi)]
            b = mid_frame[(mid_frame["sep_AU"] >= lo) & (mid_frame["sep_AU"] < hi)]
            if len(a) < 5 or len(b) < 5:
                continue
            sa = stat_values(a)
            sb = stat_values(b)
            if np.isfinite(sa) and np.isfinite(sb):
                diffs.append(sb - sa)
                weights.append(1.0 / (1.0 / len(a) + 1.0 / len(b)))
                details.append({"sep_min_AU": lo, "sep_max_AU": hi, "low": sa, "mid": sb, "difference": sb - sa, "n_low": len(a), "n_mid": len(b)})
        if not diffs:
            return np.nan, []
        return float(np.average(diffs, weights=weights)), details

    observed, details = one(low, mid)
    if not np.isfinite(observed):
        return {"success": False, "reason": "insufficient matched low/mid-R systems"}
    boot = []
    for _ in range(n_boot):
        la = design_aware_resample(low, rng)
        mb = design_aware_resample(mid, rng)
        val, _ = one(la, mb)
        if np.isfinite(val):
            boot.append(val)
    arr = np.asarray(boot)
    return {
        "success": True,
        "statistic": statistic,
        "observed_difference_mid_minus_low": observed,
        "bootstrap_mean": float(np.mean(arr)),
        "ci95": [float(np.quantile(arr, 0.025)), float(np.quantile(arr, 0.975))],
        "probability_difference_le_0": float(np.mean(arr <= 0.0)),
        "strata": details,
    }


def quality_comparison(low, mid):
    out = {}
    for label, frame in [("lowR", low), ("midR", mid)]:
        row = {"n": int(len(frame))}
        for col in [
            "sep_AU", "mass_total", "dist_pc", "noise_to_vcirc", "drv_abs", "drv_err",
            "pmra_error1", "pmra_error2", "pmdec_error1", "pmdec_error2",
        ]:
            if col in frame.columns:
                row[f"median_{col}"] = float(np.nanmedian(finite_float(frame[col])))
        row["max_ruwe_median"] = float(np.nanmedian(np.maximum(finite_float(frame["ruwe1"]), finite_float(frame["ruwe2"]))))
        row["max_astrometric_excess_noise_median"] = float(np.nanmedian(np.maximum(
            finite_float(frame["astrometric_excess_noise1"]), finite_float(frame["astrometric_excess_noise2"])
        )))
        row["max_ipd_frac_multi_peak_median"] = float(np.nanmedian(np.maximum(
            finite_float(frame["ipd_frac_multi_peak1"]), finite_float(frame["ipd_frac_multi_peak2"])
        )))
        row["variable_fraction_component1"] = float(np.mean(frame["phot_variable_flag1"].astype(str) != "NON_VARIABLE"))
        row["variable_fraction_component2"] = float(np.mean(frame["phot_variable_flag2"].astype(str) != "NON_VARIABLE"))
        out[label] = row
    return out


def run_rv_confirmation():
    print_status("Initializing Independent Radial-Velocity Confirmation", "TITLE")
    run_tag = os.environ.get("TEP_DR4_RUN_TAG", "")
    input_name = os.environ.get("TEP_DR4_KINEMATIC_INPUT", "kinematic_results.parquet")
    input_path = PROJECT_ROOT / "data" / "processed" / input_name
    if not input_path.exists():
        print_status(f"Kinematic input not found: {input_path}", "ERROR")
        sys.exit(1)

    df = add_rv_metrics(pd.read_parquet(input_path))
    valid = df[
        np.isfinite(df["drv_abs"])
        & np.isfinite(df["drv_err"])
        & (df["drv_err"] > 0)
        & np.isfinite(df["parallax_z"])
        & np.isfinite(df["v_circ_newton"])
    ].copy().reset_index(drop=True)
    print_status(f"Systems with finite two-component RVs and errors: {len(valid):,}", "INFO")

    scheme_results = {}
    primary_passed = None
    primary_control = None
    for scheme in SCHEMES:
        observed, passed = summarise_pass_rates(valid, scheme)
        control = local_shuffle_control(valid, scheme, parallax_mode="parent_conditional")
        control_unconditional = local_shuffle_control(valid, scheme, parallax_mode="unconditional")
        merged = merge_observed_control(observed, control)
        scheme_results[scheme] = {
            "definition": SCHEMES[scheme],
            "observed_pass": observed,
            "local_shuffle_control": control,
            "local_shuffle_control_unconditional": control_unconditional,
            "combined": merged,
        }
        outer = merged["outer_gt10000"]
        print_status(
            f"{scheme}: outer pass={outer['n_pass']}/{outer['n']} ({100*outer['pass_rate']:.2f}%), "
            f"local-control={100*outer['control_pass_rate_mean']:.3f}%, "
            f"false-pass upper bound={100*outer['false_confirmation_upper_bound']:.2f}%",
            "RESULT",
        )
        if scheme == PRIMARY_SCHEME:
            primary_passed = passed
            primary_control = control

    confirmed = valid[primary_passed].copy()
    print_status(f"Primary RV-confirmed sample: {len(confirmed):,} systems", "SUCCESS")

    profile = build_confirmed_profile(confirmed)
    ratio_test = bootstrap_outer_inner_ratios(confirmed)
    ratio_test_posterior = bootstrap_outer_inner_ratios(confirmed, posterior_r=True, seed=RANDOM_SEED + 11)
    confirmed_unweighted = confirmed.copy()
    confirmed_unweighted["sampling_weight"] = 1.0
    ratio_test_unweighted = bootstrap_outer_inner_ratios(confirmed_unweighted, seed=RANDOM_SEED + 12)
    if ratio_test.get("success"):
        q90 = ratio_test["bootstrap"]["q90"]
        rms = ratio_test["bootstrap"]["rms_noise_corrected"]
        print_status(
            f"RV-confirmed outer/inner ratios: q90={ratio_test['observed']['q90']:.3f} "
            f"(95% CI {q90['ci95'][0]:.3f}-{q90['ci95'][1]:.3f}), "
            f"RMS={ratio_test['observed']['rms_noise_corrected']:.3f} "
            f"(95% CI {rms['ci95'][0]:.3f}-{rms['ci95'][1]:.3f})",
            "RESULT",
        )

    outer = confirmed[(confirmed["sep_AU"] >= 10000.0) & (confirmed["sep_AU"] < 50000.0)].copy()
    low = outer[outer["R_chance_align"] < 0.01].copy()
    mid = outer[(outer["R_chance_align"] >= 0.01) & (outer["R_chance_align"] < 0.2)].copy()
    high = outer[outer["R_chance_align"] >= 0.2].copy()
    class_stats = {
        "all": velocity_stats(outer),
        "lowR": velocity_stats(low),
        "midR": velocity_stats(mid),
        "highR": velocity_stats(high),
    }
    baseline = confirmed[confirmed["sep_AU"] < 1000.0]
    baseline_stats = velocity_stats(baseline)
    for key in ["all", "lowR", "midR", "highR"]:
        if class_stats[key].get("n", 0) and baseline_stats.get("n", 0):
            class_stats[key]["ratio_to_common_inner_baseline"] = {
                stat: class_stats[key][stat] / baseline_stats[stat]
                for stat in ["median", "q80", "q90", "q95", "rms_noise_corrected"]
                if baseline_stats.get(stat, 0) > 0
            }

    contrasts = {}
    if len(low) >= 20 and len(mid) >= 10:
        for stat in ["median", "q80", "q90", "rms_noise_corrected"]:
            contrasts[stat] = stratified_difference(low, mid, statistic=stat)
        med = contrasts["median"]
        if med.get("success"):
            print_status(
                f"Mid-R minus low-R RV-confirmed outer median shift: "
                f"{med['observed_difference_mid_minus_low']:+.3f} "
                f"(95% CI {med['ci95'][0]:+.3f} to {med['ci95'][1]:+.3f})",
                "RESULT",
            )
    quality = quality_comparison(low, mid) if len(low) and len(mid) else {}

    # Purity & variability subset controls on the RV-confirmed outer/inner ratio
    purity_controls = {}
    v1 = confirmed["phot_variable_flag1"].astype(str) == "VARIABLE" if "phot_variable_flag1" in confirmed.columns else pd.Series(False, index=confirmed.index)
    v2 = confirmed["phot_variable_flag2"].astype(str) == "VARIABLE" if "phot_variable_flag2" in confirmed.columns else pd.Series(False, index=confirmed.index)
    max_ruwe = np.maximum(finite_float(confirmed["ruwe1"]), finite_float(confirmed["ruwe2"]))
    rvg1 = pd.to_numeric(confirmed["rv_renormalised_gof1"], errors="coerce").fillna(0.0) if "rv_renormalised_gof1" in confirmed.columns else pd.Series(0.0, index=confirmed.index)
    rvg2 = pd.to_numeric(confirmed["rv_renormalised_gof2"], errors="coerce").fillna(0.0) if "rv_renormalised_gof2" in confirmed.columns else pd.Series(0.0, index=confirmed.index)
    max_rv_gof = np.maximum(rvg1.to_numpy(dtype=float), rvg2.to_numpy(dtype=float))
    purity_masks = {
        "non_variable_only": ~(v1 | v2),
        "strict_ruwe_1p1": max_ruwe < 1.1,
        "low_rv_gof_2p0": max_rv_gof < 2.0,
        "ultra_clean": (~(v1 | v2)) & (max_ruwe < 1.1) & (max_rv_gof < 2.0),
        "lowR_only": finite_float(confirmed["R_chance_align"]) < 0.01,
    }
    for idx_pc, (pname, pmask) in enumerate(purity_masks.items()):
        sub_c = confirmed[pmask].copy()
        res_c = bootstrap_outer_inner_ratios(sub_c, n_boot=1000, seed=RANDOM_SEED + 30 + idx_pc)
        purity_controls[pname] = res_c
        if res_c.get("success"):
            rms_c = res_c["observed"]["rms_noise_corrected"]
            p_le1 = res_c["bootstrap"]["rms_noise_corrected"]["probability_ratio_le_1"]
            print_status(
                f"Purity control [{pname}]: n_in={res_c['n_inner']}, n_out={res_c['n_outer']}, "
                f"RMS ratio={rms_c:.3f} (P<=1={p_le1:.4f})",
                "RESULT",
            )

    out_dir = PROJECT_ROOT / "results" / "outputs"
    out_dir.mkdir(parents=True, exist_ok=True)
    profile_path = out_dir / f"step_028_rv_confirmed_profile{run_tag}.csv"
    pd.DataFrame(profile).to_csv(profile_path, index=False)

    confirmed_cols = [
        "pair_index", "dr3_source_id1", "dr3_source_id2", "sep_AU", "dist_pc", "Z_gc",
        "mass_total", "v_circ_newton", "v_tilde", "v_tilde_uncorrected", "noise_to_vcirc",
        "R_chance_align", "sampling_weight", "radial_velocity1", "radial_velocity2",
        "radial_velocity_error1", "radial_velocity_error2", "drv_abs", "drv_err", "drv_sig",
        "parallax_z", "ruwe1", "ruwe2", "astrometric_excess_noise1", "astrometric_excess_noise2",
    ]
    confirmed_cols = [c for c in confirmed_cols if c in confirmed.columns]
    catalog_path = out_dir / f"step_028_rv_confirmed_systems{run_tag}.csv"
    confirmed[confirmed_cols].to_csv(catalog_path, index=False)

    summary = {
        "input": input_name,
        "n_input": int(len(df)),
        "n_valid_rv": int(len(valid)),
        "primary_scheme": PRIMARY_SCHEME,
        "schemes": scheme_results,
        "primary_confirmed_count": int(len(confirmed)),
        "inner_baseline_stats": baseline_stats,
        "separation_profile": profile,
        "outer_inner_ratio_test": ratio_test,
        "outer_inner_ratio_test_posterior_r": ratio_test_posterior,
        "outer_inner_ratio_test_unweighted": ratio_test_unweighted,
        "outer_class_stats": class_stats,
        "mid_minus_low_stratified_contrasts": contrasts,
        "quality_comparison": quality,
        "purity_subset_controls": purity_controls,
        "method_notes": {
            "local_control": "false-pass rates are measured by pairing each primary with a secondary RV from a separate nearby system on the sky; observed/control pass-rate ratios are upper bounds on false confirmations among accepted candidates",
            "scale_free_selection": "the orbital RV threshold is proportional to v_circ, so it does not impose a fixed normalized-velocity selection that varies with separation",
            "conservatism": "an enhanced outer orbital speed increases both sky-plane and line-of-sight motion, so a strict v_circ-scaled RV cut can only remove part of the boosted tail rather than manufacture it",
        },
    }
    summary_path = out_dir / f"step_028_rv_confirmation_summary{run_tag}.json"
    with open(summary_path, "w") as f:
        dump_strict(summary, f, indent=2)

    fig, axes = plt.subplots(1, 2, figsize=(10.5, 4.4))
    ax = axes[0]
    cats = ["inner_lt1000", "sep_3000_10000", "outer_gt10000", "outer_lowR", "outer_midR", "outer_highR"]
    comb = scheme_results[PRIMARY_SCHEME]["combined"]
    x = np.arange(len(cats))
    obs = [100 * comb[c]["pass_rate"] for c in cats]
    ctl = [100 * comb[c]["control_pass_rate_mean"] for c in cats]
    ax.bar(x - 0.18, obs, width=0.36, label="observed", color="#1f77b4")
    ax.bar(x + 0.18, ctl, width=0.36, label="local shuffle control", color="#d62728")
    ax.set_xticks(x)
    ax.set_xticklabels([c.replace("outer_", "").replace("_", "\n") for c in cats], rotation=0, fontsize=8)
    ax.set_ylabel("RV confirmation rate (%)")
    ax.set_yscale("log")
    ax.legend(frameon=False, fontsize=8)
    ax.grid(axis="y", alpha=0.2)

    ax = axes[1]
    if len(low) and len(mid):
        for frame, label, color in [
            (baseline, "confirmed inner <1 kAU", "#7f7f7f"),
            (low, "outer low-R", "#1f77b4"),
            (mid, "outer mid-R", "#d62728"),
        ]:
            vv = np.sort(finite_float(frame["v_tilde"]))
            vv = vv[np.isfinite(vv)]
            if len(vv):
                cdf = np.arange(1, len(vv) + 1) / len(vv)
                ax.plot(vv, cdf, label=label, color=color, linewidth=1.8)
        ax.axvline(1.0, color="black", linewidth=0.8, alpha=0.5)
        ax.set_xlim(0, 2.4)
        ax.set_xlabel(r"Noise-debiased $\tilde v$")
        ax.set_ylabel("Cumulative fraction")
        ax.legend(frameon=False, fontsize=8)
        ax.grid(alpha=0.2)
    fig.tight_layout()
    figdir = PROJECT_ROOT / "results" / "figures"
    figdir.mkdir(parents=True, exist_ok=True)
    fig.savefig(figdir / f"step_028_rv_confirmation{run_tag}.png", dpi=180)
    plt.close(fig)

    print_status(f"RV confirmation summary saved to {summary_path}", "SUCCESS")


if __name__ == "__main__":
    log_dir = PROJECT_ROOT / "logs"
    log_dir.mkdir(parents=True, exist_ok=True)
    logger = TEPLogger("step_028", str(log_dir / "step_028_rv_confirmation.log"))
    set_step_logger(logger)
    run_rv_confirmation()
