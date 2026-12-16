#!/usr/bin/env python3
"""
Step 026: Chance-Alignment Selection-Function Correction for TEP-DR4

Compares the strict high-purity R_chance_align selection with posterior-weighted
and unweighted parent-candidate estimators. The strict cut maximizes purity but
preferentially removes high-relative-velocity systems at wide separation because
the legacy chance-alignment statistic itself uses proper-motion consistency.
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


def weighted_median(values, weights):
    values = np.asarray(values, dtype=float)
    weights = np.asarray(weights, dtype=float)
    mask = np.isfinite(values) & np.isfinite(weights) & (weights > 0)
    values = values[mask]
    weights = weights[mask]
    if len(values) == 0:
        return np.nan
    order = np.argsort(values)
    values = values[order]
    weights = weights[order]
    cumulative = np.cumsum(weights) / np.sum(weights)
    return float(np.interp(0.5, cumulative, values))


def weighted_std(values, weights):
    values = np.asarray(values, dtype=float)
    weights = np.asarray(weights, dtype=float)
    mask = np.isfinite(values) & np.isfinite(weights) & (weights > 0)
    values = values[mask]
    weights = weights[mask]
    if len(values) < 2:
        return np.nan
    mean = np.sum(weights * values) / np.sum(weights)
    return float(np.sqrt(np.sum(weights * (values - mean) ** 2) / np.sum(weights)))


def fit_exponential(x, y, err, p0=(2500.0, 0.3), bounds=((100.0, 0.0), (50000.0, 1.2))):
    try:
        popt, pcov = curve_fit(
            tep_screening_model,
            x,
            y,
            sigma=err,
            p0=p0,
            bounds=bounds,
            maxfev=20000,
        )
        perr = np.sqrt(np.diag(pcov))
        model = tep_screening_model(x, *popt)
        chi2 = chi2_statistic(y, model, err)
        weights = 1.0 / np.square(err)
        alpha_const = np.clip(np.sum(weights * (y - 1.0)) / np.sum(weights), 0.0, 1.2)
        chi2_const = chi2_statistic(y, constant_boost_model(x, alpha_const), err)
        chi2_flat = chi2_statistic(y, np.ones_like(y), err)
        return {
            "success": True,
            "r_s_au": float(popt[0]),
            "r_s_err_au": float(perr[0]),
            "alpha": float(popt[1]),
            "alpha_err": float(perr[1]),
            "chi2": float(chi2),
            "chi2_flat": float(chi2_flat),
            "chi2_const": float(chi2_const),
            "delta_chi2_vs_flat": float(chi2_flat - chi2),
            "delta_chi2_vs_const": float(chi2_const - chi2),
        }
    except (RuntimeError, ValueError, FloatingPointError):
        return {"success": False}


def build_profile(df, mode):
    work = df[(df["sep_AU"] > GLOBAL_BINS[0]) & (df["sep_AU"] < GLOBAL_BINS[-1])].copy()
    work = work[np.isfinite(work["v_tilde"]) & (work["v_tilde"] > 0)]
    if "sampling_weight" in work.columns:
        design_weight = pd.to_numeric(work["sampling_weight"], errors="coerce").fillna(1.0).clip(lower=0.0)
    else:
        design_weight = pd.Series(1.0, index=work.index)
    if mode == "strict_unweighted":
        work = work[work["R_chance_align"] < 0.01].copy()
        work["analysis_weight"] = design_weight.loc[work.index]
    elif mode == "posterior_weighted":
        work["analysis_weight"] = design_weight * np.clip(1.0 - work["R_chance_align"], 0.0, 1.0)
    elif mode == "all_unweighted":
        work["analysis_weight"] = design_weight
    else:
        raise ValueError(mode)

    work = work[work["analysis_weight"] > 0].copy()
    inner = work[work["sep_AU"] < 500.0]
    if len(inner) < 30:
        return None, {"error": "insufficient inner systems"}
    baseline = weighted_median(inner["v_tilde"], inner["analysis_weight"])
    if not np.isfinite(baseline) or baseline <= 0:
        return None, {"error": "invalid baseline"}

    work["bin"] = pd.cut(work["sep_AU"], GLOBAL_BINS)
    rows = []
    for ibin, center in enumerate(BIN_CENTERS):
        sub = work[work["bin"].cat.codes == ibin]
        if len(sub) < 5:
            continue
        w = sub["analysis_weight"].to_numpy()
        med = weighted_median(sub["v_tilde"], w)
        std = weighted_std(sub["v_tilde"], w)
        sumw = np.sum(w)
        neff = sumw * sumw / np.sum(np.square(w)) if np.sum(np.square(w)) > 0 else 0.0
        sem = 1.253 * std / np.sqrt(max(neff, 1.0))
        rows.append({
            "sep_AU": center,
            "median_raw": med,
            "v_tilde_norm": med / baseline,
            "sem_norm": sem / baseline,
            "count": int(len(sub)),
            "weight_sum": float(sumw),
            "effective_count": float(neff),
            "mean_R_chance_align": float(sub["R_chance_align"].mean()),
        })
    profile = pd.DataFrame(rows)
    meta = {"baseline": float(baseline), "baseline_n": int(len(inner)), "n_input": int(len(work))}
    return profile, meta


def bootstrap_environmental_ordering(df, n_boot=200, seed=20261202):
    rng = np.random.default_rng(seed)
    low = df[np.abs(df["Z_gc"]) < 0.1].copy()
    high = df[np.abs(df["Z_gc"]) > 0.15].copy()
    out = []
    for label, sub in [("lowZ", low), ("highZ", high)]:
        profile, meta = build_profile(sub, "posterior_weighted")
        if profile is None or len(profile) < 10:
            continue
        fit = fit_exponential(
            profile["sep_AU"].to_numpy(),
            profile["v_tilde_norm"].to_numpy(),
            profile["sem_norm"].to_numpy(),
        )
        out.append({"stratum": label, "n": len(sub), **fit})
    if len(out) != 2 or not all(x.get("success") for x in out):
        return {"success": False, "reason": "one or both environmental fits failed"}

    n_order = 0
    n_valid = 0
    rs_low = []
    rs_high = []
    for _ in range(n_boot):
        fits = []
        for sub in [low, high]:
            draw = design_aware_resample(sub, rng)
            profile, _meta = build_profile(draw, "posterior_weighted")
            if profile is None or len(profile) < 10:
                fits.append(None)
                continue
            fits.append(fit_exponential(
                profile["sep_AU"].to_numpy(),
                profile["v_tilde_norm"].to_numpy(),
                profile["sem_norm"].to_numpy(),
            ))
        if all(f is not None and f.get("success") for f in fits):
            n_valid += 1
            rs_low.append(fits[0]["r_s_au"])
            rs_high.append(fits[1]["r_s_au"])
            if fits[0]["r_s_au"] > fits[1]["r_s_au"]:
                n_order += 1
    return {
        "success": True,
        "lowZ_fit": out[0],
        "highZ_fit": out[1],
        "ordering_observed": bool(out[0]["r_s_au"] > out[1]["r_s_au"]),
        "bootstrap_iterations": int(n_boot),
        "bootstrap_valid": int(n_valid),
        "ordering_fraction": float(n_order / n_valid) if n_valid else np.nan,
        "r_s_low_median": float(np.median(rs_low)) if rs_low else np.nan,
        "r_s_high_median": float(np.median(rs_high)) if rs_high else np.nan,
    }


def run_selection_correction():
    print_status("Initializing Selection-Function Correction", "TITLE")
    run_tag = os.environ.get("TEP_DR4_RUN_TAG", "")
    input_name = os.environ.get("TEP_DR4_KINEMATIC_INPUT", "kinematic_results.parquet")
    input_path = PROJECT_ROOT / "data" / "processed" / input_name
    if not input_path.exists():
        print_status(f"Kinematic input not found: {input_path}", "ERROR")
        sys.exit(1)

    df = pd.read_parquet(input_path)
    required = {"sep_AU", "v_tilde", "R_chance_align", "Z_gc"}
    missing = required - set(df.columns)
    if missing:
        print_status(f"Missing required columns: {sorted(missing)}", "ERROR")
        sys.exit(1)

    modes = ["strict_unweighted", "posterior_weighted", "all_unweighted"]
    profiles = {}
    fits = {}
    metas = {}
    for mode in modes:
        profile, meta = build_profile(df, mode)
        if profile is None or len(profile) < 10:
            print_status(f"Profile construction failed for {mode}: {meta}", "WARNING")
            continue
        fit = fit_exponential(
            profile["sep_AU"].to_numpy(),
            profile["v_tilde_norm"].to_numpy(),
            profile["sem_norm"].to_numpy(),
        )
        profiles[mode] = profile
        fits[mode] = fit
        metas[mode] = meta
        if fit.get("success"):
            print_status(
                f"{mode}: R_s = {fit['r_s_au']:.0f} ± {fit['r_s_err_au']:.0f} AU, "
                f"alpha = {fit['alpha']:.3f} ± {fit['alpha_err']:.3f}, "
                f"Delta chi2 vs flat = {fit['delta_chi2_vs_flat']:.1f}",
                "RESULT",
            )

    out_dir = PROJECT_ROOT / "results" / "outputs"
    out_dir.mkdir(parents=True, exist_ok=True)
    merged = None
    for mode, profile in profiles.items():
        renamed = profile.rename(columns={
            "median_raw": f"{mode}_median_raw",
            "v_tilde_norm": f"{mode}_v_tilde_norm",
            "sem_norm": f"{mode}_sem_norm",
            "count": f"{mode}_count",
            "weight_sum": f"{mode}_weight_sum",
            "effective_count": f"{mode}_effective_count",
            "mean_R_chance_align": f"{mode}_mean_R",
        })
        merged = renamed if merged is None else merged.merge(renamed, on="sep_AU", how="outer")
    if merged is not None:
        merged.to_csv(out_dir / f"step_026_selection_profile_comparison{run_tag}.csv", index=False)

    environmental = bootstrap_environmental_ordering(df)
    summary = {
        "input": input_name,
        "n_input": int(len(df)),
        "modes": fits,
        "metadata": metas,
        "environmental_posterior_weighted": environmental,
        "method": {
            "strict_unweighted": "R_chance_align < 0.01 hard purity cut, inverse-probability weighted to the parent sample",
            "posterior_weighted": "all parent candidates weighted by inverse-probability sampling weight times clip(1 - R_chance_align, 0, 1)",
            "all_unweighted": "all parent candidates with inverse-probability sampling weights but without chance-alignment weighting; contamination envelope",
        },
    }
    with open(out_dir / f"step_026_selection_function_summary{run_tag}.json", "w") as f:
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
                profile["sep_AU"],
                profile["v_tilde_norm"],
                yerr=profile["sem_norm"],
                marker=marker,
                color=color,
                label=label,
                linewidth=1.3,
                markersize=3.5,
                capsize=2,
            )
        ax.set_xscale("log")
        ax.set_xlabel("Projected separation s (AU)")
        ax.set_ylabel(r"Normalized velocity $\tilde{v}$")
        ax.axhline(1.0, color="black", linewidth=0.8, alpha=0.5)
        ax.legend(frameon=False)
        ax.grid(alpha=0.2)
        fig.tight_layout()
        fig.savefig(PROJECT_ROOT / "results" / "figures" / f"step_026_selection_function_comparison{run_tag}.png", dpi=180)
        plt.close(fig)

    print_status("Selection-function correction outputs saved", "SUCCESS")


if __name__ == "__main__":
    log_dir = PROJECT_ROOT / "logs"
    log_dir.mkdir(parents=True, exist_ok=True)
    logger = TEPLogger("step_026", str(log_dir / "step_026_selection_function_correction.log"))
    set_step_logger(logger)
    run_selection_correction()
