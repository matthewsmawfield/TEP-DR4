#!/usr/bin/env python3
"""
Step 027: Noise-Corrected Second-Moment Screening Analysis

The median of per-object positive-part noise-subtracted velocities is not a
statistically sufficient summary of a broad orbital velocity distribution. This
step uses the bin-level second moment, for which Gaussian proper-motion noise can
be subtracted exactly in expectation:

    <v_obs^2> = <v_true^2> + sigma_v^2.

Inverse-probability sampling weights are retained, and chance-alignment posterior
weights are compared against strict and unweighted estimators as sensitivity
brackets rather than treated as a complete selection-function solution.
"""

import json
import os
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy.optimize import curve_fit

PROJECT_ROOT = Path(__file__).resolve().parent.parent.parent
sys.path.insert(0, str(PROJECT_ROOT))

from scripts.utils.logger import TEPLogger, set_step_logger, print_status
from scripts.utils.tep_model import GLOBAL_BINS, tep_screening_model, constant_boost_model, chi2_statistic
from scripts.utils.stratified_bootstrap import design_aware_resample

BIN_CENTERS = 10 ** (0.5 * (np.log10(GLOBAL_BINS[:-1]) + np.log10(GLOBAL_BINS[1:])))


def design_weights(df):
    if "sampling_weight" in df.columns:
        return pd.to_numeric(df["sampling_weight"], errors="coerce").fillna(1.0).clip(lower=0.0).to_numpy(float)
    return np.ones(len(df), dtype=float)


def analysis_weights(df, mode):
    w = design_weights(df)
    if mode == "posterior_weighted":
        r_chance = pd.to_numeric(df["R_chance_align"], errors="coerce").fillna(1.0).to_numpy(float)
        return w * np.clip(1.0 - r_chance, 0.0, 1.0)
    if mode == "all_unweighted":
        return w
    if mode == "strict_unweighted":
        return w * (pd.to_numeric(df["R_chance_align"], errors="coerce").fillna(1.0).to_numpy(float) < 0.01)
    raise ValueError(mode)


def second_moment_stats(values_sq, weights):
    x = np.asarray(values_sq, dtype=float)
    w = np.asarray(weights, dtype=float)
    mask = np.isfinite(x) & np.isfinite(w) & (w > 0)
    x = x[mask]
    w = w[mask]
    if len(x) < 5:
        return {"rms": np.nan, "sem": np.nan, "count": int(len(x)), "effective_count": 0.0, "weight_sum": 0.0}
    sumw = np.sum(w)
    mean_x = np.sum(w * x) / sumw
    var_x = np.sum(w * (x - mean_x) ** 2) / sumw
    neff = sumw * sumw / np.sum(w * w) if np.sum(w * w) > 0 else 1.0
    rms = np.sqrt(max(mean_x, 1e-12))
    sem = np.sqrt(var_x / max(neff, 1.0)) / (2.0 * rms)
    return {
        "rms": float(rms),
        "sem": float(sem),
        "mean_x": float(mean_x),
        "count": int(len(x)),
        "effective_count": float(neff),
        "weight_sum": float(sumw),
    }


def build_rms_profile(df, mode="posterior_weighted", baseline=None):
    work = df[(df["sep_AU"] > GLOBAL_BINS[0]) & (df["sep_AU"] < GLOBAL_BINS[-1])].copy()
    q = pd.to_numeric(work["v_tilde_uncorrected"], errors="coerce").to_numpy(float)
    noise = pd.to_numeric(work["noise_to_vcirc"], errors="coerce").to_numpy(float)
    work["q2_noise_corrected"] = q * q - noise * noise
    work["analysis_weight"] = analysis_weights(work, mode)
    work = work[np.isfinite(work["q2_noise_corrected"]) & (work["analysis_weight"] > 0)].copy()
    inner = work[work["sep_AU"] < 500.0]
    inner_stats = second_moment_stats(inner["q2_noise_corrected"], inner["analysis_weight"])
    if baseline is None:
        baseline = inner_stats["rms"]
    if not np.isfinite(baseline) or baseline <= 0:
        return None, {"error": "invalid baseline"}

    work["bin"] = pd.cut(work["sep_AU"], GLOBAL_BINS)
    rows = []
    for ibin, center in enumerate(BIN_CENTERS):
        sub = work[work["bin"].cat.codes == ibin]
        st = second_moment_stats(sub["q2_noise_corrected"], sub["analysis_weight"])
        if not np.isfinite(st["rms"]):
            continue
        rows.append({
            "sep_AU": center,
            "rms_v_tilde": st["rms"],
            "rms_norm": st["rms"] / baseline,
            "sem_norm": st["sem"] / baseline,
            "count": st["count"],
            "effective_count": st["effective_count"],
            "weight_sum": st["weight_sum"],
            "mean_R_chance_align": float(sub["R_chance_align"].mean()),
        })
    meta = {"baseline_rms": float(baseline), "inner_baseline": inner_stats, "n_input": int(len(work))}
    return pd.DataFrame(rows), meta


def fit_profile(profile, max_sep=None):
    work = profile if max_sep is None else profile[profile["sep_AU"] < max_sep]
    if len(work) < 8:
        return {"success": False}
    x = work["sep_AU"].to_numpy(float)
    y = work["rms_norm"].to_numpy(float)
    e = np.maximum(work["sem_norm"].to_numpy(float), 1e-4)
    try:
        popt, pcov = curve_fit(
            tep_screening_model,
            x,
            y,
            sigma=e,
            p0=[3000.0, 0.3],
            bounds=([100.0, 0.0], [50000.0, 1.2]),
            maxfev=20000,
        )
        perr = np.sqrt(np.diag(pcov))
        model = tep_screening_model(x, *popt)
        chi2 = chi2_statistic(y, model, e)
        w = 1.0 / np.square(e)
        alpha_const = np.clip(np.sum(w * (y - 1.0)) / np.sum(w), 0.0, 1.2)
        chi2_const = chi2_statistic(y, constant_boost_model(x, alpha_const), e)
        chi2_flat = chi2_statistic(y, np.ones_like(y), e)
        return {
            "success": True,
            "r_s_au": float(popt[0]),
            "r_s_err_au": float(perr[0]),
            "alpha": float(popt[1]),
            "alpha_err": float(perr[1]),
            "chi2": float(chi2),
            "delta_chi2_vs_flat": float(chi2_flat - chi2),
            "delta_chi2_vs_const": float(chi2_const - chi2),
            "n_bins": int(len(work)),
        }
    except (RuntimeError, ValueError, FloatingPointError):
        return {"success": False}


def bootstrap_environment(df, baseline, n_boot=200, seed=20261202):
    rng = np.random.default_rng(seed)
    low = df[np.abs(df["Z_gc"]) < 0.1].copy()
    high = df[np.abs(df["Z_gc"]) > 0.15].copy()

    def fit_one(sub):
        profile, _ = build_rms_profile(sub, "posterior_weighted", baseline=baseline)
        if profile is None:
            return None, None
        return fit_profile(profile, max_sep=15000), profile

    low_fit, low_profile = fit_one(low)
    high_fit, high_profile = fit_one(high)
    if not (low_fit and high_fit and low_fit.get("success") and high_fit.get("success")):
        return {"success": False, "reason": "environmental fit failure"}

    n_valid = 0
    n_order = 0
    for _ in range(n_boot):
        fits = []
        for sub in [low, high]:
            draw = design_aware_resample(sub, rng)
            profile, _ = build_rms_profile(draw, "posterior_weighted", baseline=baseline)
            fits.append(fit_profile(profile, max_sep=15000) if profile is not None else {"success": False})
        if all(f.get("success") for f in fits):
            n_valid += 1
            n_order += int(fits[0]["r_s_au"] > fits[1]["r_s_au"])

    windows = {}
    for lo, hi in [(1000.0, 3000.0), (3000.0, 10000.0), (10000.0, 30000.0)]:
        vals = {}
        for label, sub in [("lowZ", low), ("highZ", high)]:
            z = sub[(sub["sep_AU"] >= lo) & (sub["sep_AU"] < hi)]
            q = z["v_tilde_uncorrected"].to_numpy(float)
            noise = z["noise_to_vcirc"].to_numpy(float)
            st = second_moment_stats(q * q - noise * noise, analysis_weights(z, "posterior_weighted"))
            vals[label] = st["rms"]
        windows[f"{int(lo)}_{int(hi)}"] = vals

    return {
        "success": True,
        "lowZ_fit": low_fit,
        "highZ_fit": high_fit,
        "ordering_observed": bool(low_fit["r_s_au"] > high_fit["r_s_au"]),
        "bootstrap_iterations": int(n_boot),
        "bootstrap_valid": int(n_valid),
        "ordering_fraction": float(n_order / n_valid) if n_valid else np.nan,
        "window_rms_unnormalized": windows,
        "lowZ_profile": low_profile.to_dict("records") if low_profile is not None else [],
        "highZ_profile": high_profile.to_dict("records") if high_profile is not None else [],
    }


def run_second_moment_analysis():
    print_status("Initializing Noise-Corrected Second-Moment Screening", "TITLE")
    run_tag = os.environ.get("TEP_DR4_RUN_TAG", "")
    input_name = os.environ.get("TEP_DR4_KINEMATIC_INPUT", "kinematic_results.parquet")
    input_path = PROJECT_ROOT / "data" / "processed" / input_name
    if not input_path.exists():
        print_status(f"Kinematic input not found: {input_path}", "ERROR")
        sys.exit(1)
    df = pd.read_parquet(input_path)
    required = {"sep_AU", "v_tilde_uncorrected", "noise_to_vcirc", "R_chance_align", "Z_gc"}
    missing = required - set(df.columns)
    if missing:
        print_status(f"Missing required columns: {sorted(missing)}", "ERROR")
        sys.exit(1)

    profiles = {}
    metas = {}
    fits = {}
    for mode in ["strict_unweighted", "posterior_weighted", "all_unweighted"]:
        profile, meta = build_rms_profile(df, mode)
        if profile is None or len(profile) < 10:
            print_status(f"Second-moment profile failed for {mode}: {meta}", "WARNING")
            continue
        profiles[mode] = profile
        metas[mode] = meta
        fits[mode] = {f"max_{x}": fit_profile(profile, max_sep=x) for x in [10000, 15000, 30000]}
        primary = fits[mode]["max_15000"]
        if primary.get("success"):
            print_status(
                f"{mode}: R_s = {primary['r_s_au']:.0f} ± {primary['r_s_err_au']:.0f} AU, "
                f"alpha = {primary['alpha']:.3f} ± {primary['alpha_err']:.3f}, "
                f"Delta chi2 vs flat = {primary['delta_chi2_vs_flat']:.1f}",
                "RESULT",
            )

    common_baseline = metas.get("posterior_weighted", {}).get("baseline_rms")
    environmental = bootstrap_environment(df, common_baseline) if common_baseline else {"success": False}

    out_dir = PROJECT_ROOT / "results" / "outputs"
    out_dir.mkdir(parents=True, exist_ok=True)
    merged = None
    for mode, profile in profiles.items():
        renamed = profile.rename(columns={
            "rms_v_tilde": f"{mode}_rms_v_tilde",
            "rms_norm": f"{mode}_rms_norm",
            "sem_norm": f"{mode}_sem_norm",
            "count": f"{mode}_count",
            "effective_count": f"{mode}_effective_count",
            "weight_sum": f"{mode}_weight_sum",
            "mean_R_chance_align": f"{mode}_mean_R",
        })
        merged = renamed if merged is None else merged.merge(renamed, on="sep_AU", how="outer")
    if merged is not None:
        merged.to_csv(out_dir / f"step_027_second_moment_profiles{run_tag}.csv", index=False)

    summary = {
        "input": input_name,
        "n_input": int(len(df)),
        "estimator": "sqrt(<v_tilde,obs^2 - sigma_v^2/v_circ^2>) within separation bins, normalized to the screened inner second moment",
        "modes": fits,
        "metadata": metas,
        "environmental_common_baseline": environmental,
    }
    with open(out_dir / f"step_027_second_moment_summary{run_tag}.json", "w") as f:
        json.dump(summary, f, indent=2)

    if profiles:
        fig, ax = plt.subplots(figsize=(8.0, 5.5))
        styles = {
            "strict_unweighted": ("o", "#1f77b4", "strict R<1%"),
            "posterior_weighted": ("s", "#d62728", "posterior weighted"),
            "all_unweighted": ("^", "#7f7f7f", "all candidates"),
        }
        for mode, profile in profiles.items():
            marker, color, label = styles[mode]
            ax.errorbar(
                profile["sep_AU"], profile["rms_norm"], yerr=profile["sem_norm"],
                marker=marker, color=color, label=label, linewidth=1.3, markersize=3.5, capsize=2,
            )
        ax.set_xscale("log")
        ax.set_xlabel("Projected separation s (AU)")
        ax.set_ylabel(r"Normalized RMS velocity")
        ax.axhline(1.0, color="black", linewidth=0.8, alpha=0.5)
        ax.legend(frameon=False)
        ax.grid(alpha=0.2)
        fig.tight_layout()
        figdir = PROJECT_ROOT / "results" / "figures"
        figdir.mkdir(parents=True, exist_ok=True)
        fig.savefig(figdir / f"step_027_second_moment_profiles{run_tag}.png", dpi=180)
        plt.close(fig)

    print_status("Second-moment screening outputs saved", "SUCCESS")


if __name__ == "__main__":
    log_dir = PROJECT_ROOT / "logs"
    log_dir.mkdir(parents=True, exist_ok=True)
    logger = TEPLogger("step_027", str(log_dir / "step_027_second_moment_screening.log"))
    set_step_logger(logger)
    run_second_moment_analysis()
