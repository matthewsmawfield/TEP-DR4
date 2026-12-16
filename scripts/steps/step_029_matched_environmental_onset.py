#!/usr/bin/env python3
"""
Step 029: Matched Environmental Onset Diagnostic

This step tests the environmental-ordering prediction of TEP without relying on a
saturating exponential fit over the noisy outer tail. It uses noise-corrected
second moments, inverse-probability stratification weights, overlapping mass and
noise selections, and within-separation-bin covariate standardization.

The primary statistic is the high-|Z| minus low-|Z| difference in the RMS
increment relative to the screened 0.5-1 kAU bin. This difference-in-differences
construction removes constant environment-specific offsets while retaining the
physically relevant onset information: in TEP, lower ambient density unscreens at
smaller separation, so the high-|Z| increment must rise earlier.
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

PROJECT_ROOT = Path(__file__).resolve().parent.parent.parent
sys.path.insert(0, str(PROJECT_ROOT))

from scripts.utils.logger import TEPLogger, set_step_logger, print_status
from scripts.utils.stratified_bootstrap import design_aware_indices

RANDOM_SEED = 20261202
SEP_EDGES = np.array([500.0, 1000.0, 2000.0, 4000.0, 8000.0, 16000.0, 30000.0])
SEP_CENTERS = np.sqrt(SEP_EDGES[:-1] * SEP_EDGES[1:])
N_BOOT_PRIMARY = 5000
N_BOOT_SENSITIVITY = 1000
MULTIPLIER_CAP = 5.0


def finite_float(series):
    return pd.to_numeric(series, errors="coerce").to_numpy(dtype=float)


def design_weights(df):
    if "sampling_weight" in df.columns:
        return pd.to_numeric(df["sampling_weight"], errors="coerce").fillna(1.0).clip(lower=0.0).to_numpy(float)
    return np.ones(len(df), dtype=float)


def r_weights(df, mode):
    w = design_weights(df)
    r = pd.to_numeric(df["R_chance_align"], errors="coerce").fillna(1.0).to_numpy(float)
    if mode == "posterior":
        return w * np.clip(1.0 - r, 0.0, 1.0)
    if mode == "strict":
        return w * (r < 0.01)
    if mode == "all":
        return w
    raise ValueError(mode)


def _unique_edges(edges):
    vals = [float(x) for x in edges if np.isfinite(x)]
    vals = sorted(set(vals))
    if len(vals) < 2:
        return np.array([0.0, np.inf])
    return np.array(vals)


def add_covariate_standardization(sample, matching_mode):
    """Within-separation-bin standardization to a common covariate mixture.

    The target mixture is the pooled low/high-|Z| population inside the same
    separation bin. Because the stratified sampling weight is constant within each
    broad separation stratum, this covariate correction is orthogonal to the
    inverse-probability design weight rather than a replacement for it.
    """
    out = sample.copy()
    out["std_mult"] = 1.0
    if matching_mode == "none":
        return out

    mass_edges = _unique_edges([0.8, 1.2, 1.5, 2.2])
    noise_edges = _unique_edges([0.0, 0.03, 0.06, max(0.1000001, float(out["noise_to_vcirc"].max()))])
    dist_edges = np.array([0.0, 300.0, 500.0, np.inf])
    out["masscell"] = pd.cut(out["mass_total"], mass_edges, include_lowest=True)
    out["noisecell"] = pd.cut(out["noise_to_vcirc"], noise_edges, include_lowest=True)
    out["distcell"] = pd.cut(out["dist_pc"], dist_edges, include_lowest=True)

    if matching_mode == "mass":
        cols = ["masscell"]
    elif matching_mode == "mass_noise_distance":
        cols = ["masscell", "noisecell", "distcell"]
    else:
        raise ValueError(matching_mode)

    out["std_mult"] = 1.0
    for (env, sepbin), group in out.groupby(["env", "sepbin"], observed=True):
        pooled = out[out["sepbin"] == sepbin]
        target = pooled.groupby(cols, observed=True).size() / len(pooled)
        envfrac = group.groupby(cols, observed=True).size() / len(group)
        for key in envfrac.index:
            if key not in target.index or envfrac[key] <= 0:
                continue
            keys = key if isinstance(key, tuple) else (key,)
            mask = (out["env"] == env) & (out["sepbin"] == sepbin)
            for col, val in zip(cols, keys):
                mask &= out[col] == val
            out.loc[mask, "std_mult"] = float(target[key] / envfrac[key])

    out["std_mult"] = out["std_mult"].replace([np.inf, -np.inf], np.nan).fillna(1.0).clip(upper=MULTIPLIER_CAP)
    return out


def prepare_sample(df, mass_min=0.8, mass_max=2.2, noise_max=0.1, matching_mode="mass"):
    required = {
        "sep_AU", "Z_gc", "mass_total", "noise_to_vcirc", "dist_pc",
        "v_tilde_uncorrected", "R_chance_align", "sampling_weight",
    }
    missing = required - set(df.columns)
    if missing:
        raise ValueError(f"Missing required columns: {sorted(missing)}")

    zabs = np.abs(finite_float(df["Z_gc"]))
    env = np.where(zabs < 0.1, "low", np.where(zabs > 0.15, "high", "mid"))
    work = df.copy()
    work["env"] = env
    mask = (
        work["env"].isin(["low", "high"])
        & np.isfinite(finite_float(work["sep_AU"]))
        & np.isfinite(finite_float(work["mass_total"]))
        & np.isfinite(finite_float(work["noise_to_vcirc"]))
        & np.isfinite(finite_float(work["dist_pc"]))
        & np.isfinite(finite_float(work["v_tilde_uncorrected"]))
        & (finite_float(work["sep_AU"]) >= SEP_EDGES[0])
        & (finite_float(work["sep_AU"]) < SEP_EDGES[-1])
        & (finite_float(work["mass_total"]) >= mass_min)
        & (finite_float(work["mass_total"]) < mass_max)
        & (finite_float(work["noise_to_vcirc"]) < noise_max)
    )
    sample = work[mask].copy()
    sample["sepbin"] = pd.cut(sample["sep_AU"], SEP_EDGES, include_lowest=True, right=False)
    sample["sepbin_idx"] = sample["sepbin"].cat.codes.astype(int)
    sample = add_covariate_standardization(sample, matching_mode)
    return sample.reset_index(drop=True)


def mode_arrays(sample, r_mode):
    out = {}
    for env in ["low", "high"]:
        sub = sample[sample["env"] == env].copy()
        w = r_weights(sub, r_mode) * sub["std_mult"].to_numpy(float)
        q = finite_float(sub["v_tilde_uncorrected"])
        noise = finite_float(sub["noise_to_vcirc"])
        x2 = q * q - noise * noise
        ok = np.isfinite(x2) & np.isfinite(w) & (w > 0.0) & (sub["sepbin_idx"].to_numpy(int) >= 0)
        out[env] = {
            "sepbin": sub["sepbin_idx"].to_numpy(int)[ok],
            "x2": x2[ok],
            "w": w[ok],
            "stratum": sub["stratum"].astype(str).to_numpy()[ok] if "stratum" in sub.columns else np.full(int(np.sum(ok)), "all", dtype=object),
            "n": int(np.sum(ok)),
        }
    return out


def rms_profile(arr, idx=None):
    if idx is None:
        idx = np.arange(arr["n"])
    sepbin = arr["sepbin"][idx]
    w = arr["w"][idx]
    x2 = arr["x2"][idx]
    sw = np.bincount(sepbin, weights=w, minlength=len(SEP_CENTERS)).astype(float)
    sx = np.bincount(sepbin, weights=w * x2, minlength=len(SEP_CENTERS)).astype(float)
    mean = np.full(len(SEP_CENTERS), np.nan)
    valid = sw > 0.0
    mean[valid] = sx[valid] / sw[valid]
    return np.sqrt(np.maximum(mean, 0.0))


def crossing_separation(increments, threshold):
    y = np.asarray(increments, dtype=float)
    x = SEP_CENTERS
    ok = np.isfinite(y)
    x = x[ok]
    y = y[ok]
    if len(x) < 3 or np.nanmax(y) < threshold:
        return np.nan
    for i in range(len(x) - 1):
        if y[i] >= threshold:
            return float(x[i])
        if y[i] < threshold and y[i + 1] >= threshold:
            frac = (threshold - y[i]) / (y[i + 1] - y[i])
            return float(10 ** (np.log10(x[i]) + frac * (np.log10(x[i + 1]) - np.log10(x[i]))))
    return np.nan


def bootstrap_matched_onset(sample, r_mode="posterior", n_boot=N_BOOT_PRIMARY, seed=RANDOM_SEED):
    arrays = mode_arrays(sample, r_mode)
    if arrays["low"]["n"] < 100 or arrays["high"]["n"] < 100:
        return {"success": False, "reason": "insufficient matched systems", "counts": {k: v["n"] for k, v in arrays.items()}}

    profiles = {env: rms_profile(arrays[env]) for env in ["low", "high"]}
    increments = {env: profiles[env] - profiles[env][0] for env in ["low", "high"]}
    diff_obs = increments["high"] - increments["low"]

    rng = np.random.default_rng(seed)
    boot_low = np.full((n_boot, len(SEP_CENTERS)), np.nan)
    boot_high = np.full((n_boot, len(SEP_CENTERS)), np.nan)
    for b in range(n_boot):
        for env, outarr in [("low", boot_low), ("high", boot_high)]:
            arr = arrays[env]
            idx = design_aware_indices(arr["stratum"], rng)
            outarr[b] = rms_profile(arr, idx)

    inc_low = boot_low - boot_low[:, [0]]
    inc_high = boot_high - boot_high[:, [0]]
    diff_boot = inc_high - inc_low
    avg_early = np.nanmean(diff_boot[:, 1:4], axis=1)
    avg_early_obs = float(np.nanmean(diff_obs[1:4]))

    bin_rows = []
    for j, center in enumerate(SEP_CENTERS):
        arr = diff_boot[:, j]
        arr = arr[np.isfinite(arr)]
        bin_rows.append({
            "sep_center_AU": float(center),
            "observed_high_minus_low_increment": float(diff_obs[j]),
            "bootstrap_mean": float(np.mean(arr)) if len(arr) else np.nan,
            "ci95": [float(np.quantile(arr, 0.025)), float(np.quantile(arr, 0.975))] if len(arr) else [np.nan, np.nan],
            "probability_difference_le_0": float(np.mean(arr <= 0.0)) if len(arr) else np.nan,
            "low_increment": float(increments["low"][j]),
            "high_increment": float(increments["high"][j]),
            "low_rms": float(profiles["low"][j]),
            "high_rms": float(profiles["high"][j]),
        })

    crossings = {}
    for threshold in [0.03, 0.05, 0.08, 0.10]:
        low_cross = np.array([crossing_separation(row, threshold) for row in inc_low])
        high_cross = np.array([crossing_separation(row, threshold) for row in inc_high])
        finite = np.isfinite(low_cross) & np.isfinite(high_cross)
        diffs = low_cross[finite] - high_cross[finite]
        crossings[f"increment_{threshold:.2f}"] = {
            "observed_low_crossing_AU": crossing_separation(increments["low"], threshold),
            "observed_high_crossing_AU": crossing_separation(increments["high"], threshold),
            "observed_low_minus_high_AU": (
                crossing_separation(increments["low"], threshold) - crossing_separation(increments["high"], threshold)
                if np.isfinite(crossing_separation(increments["low"], threshold)) and np.isfinite(crossing_separation(increments["high"], threshold))
                else np.nan
            ),
            "valid_bootstrap_fraction": float(np.mean(finite)),
            "ordering_fraction_low_later_than_high": float(np.mean(diffs > 0.0)) if len(diffs) else np.nan,
            "probability_low_minus_high_le_0": float(np.mean(diffs <= 0.0)) if len(diffs) else np.nan,
            "median_low_crossing_AU": float(np.nanmedian(low_cross)),
            "median_high_crossing_AU": float(np.nanmedian(high_cross)),
            "median_low_minus_high_AU": float(np.nanmedian(diffs)) if len(diffs) else np.nan,
            "ci95_low_minus_high_AU": [float(np.quantile(diffs, 0.025)), float(np.quantile(diffs, 0.975))] if len(diffs) else [np.nan, np.nan],
        }

    return {
        "success": True,
        "r_mode": r_mode,
        "n_boot": int(n_boot),
        "counts": {k: v["n"] for k, v in arrays.items()},
        "rms_profiles": {env: [float(x) for x in profiles[env]] for env in ["low", "high"]},
        "increment_profiles": {env: [float(x) for x in increments[env]] for env in ["low", "high"]},
        "differential_increment_by_bin": bin_rows,
        "average_differential_increment_1to8kAU": {
            "observed": avg_early_obs,
            "bootstrap_mean": float(np.mean(avg_early)),
            "ci95": [float(np.quantile(avg_early, 0.025)), float(np.quantile(avg_early, 0.975))],
            "probability_difference_le_0": float(np.mean(avg_early <= 0.0)),
        },
        "crossing_tests": crossings,
        "bootstrap_increment_ci": {
            "low": {
                "lo": [float(x) for x in np.nanquantile(inc_low, 0.025, axis=0)],
                "hi": [float(x) for x in np.nanquantile(inc_low, 0.975, axis=0)],
            },
            "high": {
                "lo": [float(x) for x in np.nanquantile(inc_high, 0.025, axis=0)],
                "hi": [float(x) for x in np.nanquantile(inc_high, 0.975, axis=0)],
            },
        },
    }


def run_sensitivity_grid(df):
    rows = []
    grid = []
    for r_mode in ["posterior", "strict", "all"]:
        grid.append({"label": f"{r_mode}_mass_matched", "r_mode": r_mode, "matching": "mass", "noise_max": 0.1, "mass_range": (0.8, 2.2)})
    for noise_max in [0.05, 0.1, 0.15, 0.2]:
        grid.append({"label": f"posterior_noise_lt_{noise_max:.2f}", "r_mode": "posterior", "matching": "mass", "noise_max": noise_max, "mass_range": (0.8, 2.2)})
    for mass_range in [(0.8, 1.5), (1.0, 1.8), (0.8, 2.2), (1.2, 2.2)]:
        grid.append({"label": f"posterior_mass_{mass_range[0]:.1f}_{mass_range[1]:.1f}", "r_mode": "posterior", "matching": "mass", "noise_max": 0.1, "mass_range": mass_range})
    grid.append({"label": "posterior_unmatched", "r_mode": "posterior", "matching": "none", "noise_max": 0.1, "mass_range": (0.8, 2.2)})
    grid.append({"label": "posterior_mass_noise_distance_matched", "r_mode": "posterior", "matching": "mass_noise_distance", "noise_max": 0.1, "mass_range": (0.8, 2.2)})

    seen = set()
    for spec in grid:
        if spec["label"] in seen:
            continue
        seen.add(spec["label"])
        try:
            sample = prepare_sample(
                df,
                mass_min=spec["mass_range"][0],
                mass_max=spec["mass_range"][1],
                noise_max=spec["noise_max"],
                matching_mode=spec["matching"],
            )
            res = bootstrap_matched_onset(sample, r_mode=spec["r_mode"], n_boot=N_BOOT_SENSITIVITY, seed=RANDOM_SEED + 101)
            if not res.get("success"):
                rows.append({"label": spec["label"], "success": False, **spec})
                continue
            avg = res["average_differential_increment_1to8kAU"]
            first = res["differential_increment_by_bin"][1]
            rows.append({
                "label": spec["label"],
                "success": True,
                **spec,
                "n_low": res["counts"]["low"],
                "n_high": res["counts"]["high"],
                "avg_diff_increment": avg["observed"],
                "avg_diff_ci95_lo": avg["ci95"][0],
                "avg_diff_ci95_hi": avg["ci95"][1],
                "avg_diff_p_le_0": avg["probability_difference_le_0"],
                "first_bin_diff_increment": first["observed_high_minus_low_increment"],
                "first_bin_p_le_0": first["probability_difference_le_0"],
            })
        except Exception as exc:
            rows.append({"label": spec["label"], "success": False, "error": str(exc), **spec})
    return rows


def run_matched_environmental_onset():
    print_status("Initializing Matched Environmental Onset Diagnostic", "TITLE")
    run_tag = os.environ.get("TEP_DR4_RUN_TAG", "")
    input_name = os.environ.get("TEP_DR4_KINEMATIC_INPUT", "kinematic_results.parquet")
    input_path = PROJECT_ROOT / "data" / "processed" / input_name
    if not input_path.exists():
        print_status(f"Kinematic input not found: {input_path}", "ERROR")
        sys.exit(1)
    df = pd.read_parquet(input_path)

    primary_sample = prepare_sample(df, mass_min=0.8, mass_max=2.2, noise_max=0.1, matching_mode="mass")
    primary = bootstrap_matched_onset(primary_sample, r_mode="posterior", n_boot=N_BOOT_PRIMARY, seed=RANDOM_SEED)
    if not primary.get("success"):
        print_status(f"Primary matched environmental onset test failed: {primary}", "ERROR")
        sys.exit(1)

    avg = primary["average_differential_increment_1to8kAU"]
    first = primary["differential_increment_by_bin"][1]
    print_status(
        f"High-Z minus low-Z RMS increment at 1-2 kAU: {first['observed_high_minus_low_increment']:+.3f} "
        f"(95% CI {first['ci95'][0]:+.3f} to {first['ci95'][1]:+.3f})",
        "RESULT",
    )
    print_status(
        f"Mean differential onset increment 1-8 kAU: {avg['observed']:+.3f} "
        f"(95% CI {avg['ci95'][0]:+.3f} to {avg['ci95'][1]:+.3f}), P(diff<=0)={avg['probability_difference_le_0']:.4f}",
        "RESULT",
    )
    cross = primary["crossing_tests"]["increment_0.05"]
    print_status(
        f"5% increment crossing: low-Z {cross['observed_low_crossing_AU']:.0f} AU vs high-Z {cross['observed_high_crossing_AU']:.0f} AU; "
        f"low-later ordering fraction={cross['ordering_fraction_low_later_than_high']:.3f}",
        "RESULT",
    )

    sensitivity_rows = run_sensitivity_grid(df)

    # Diagnostic 1: Distance-restricted [200, 450] pc bound-core (v_tilde < 1.5) vs all-v comparison
    dist_slice = df[pd.to_numeric(df["dist_pc"], errors="coerce").between(200.0, 450.0)].copy()
    equal_distance_diagnostics = {}
    for dlabel, sub_df in [
        ("equal_distance_200_450_all", dist_slice),
        ("equal_distance_200_450_bound_vlt1p5", dist_slice[finite_float(dist_slice["v_tilde_uncorrected"]) < 1.5].copy()),
    ]:
        samp_d = prepare_sample(sub_df, mass_min=0.8, mass_max=2.2, noise_max=0.1, matching_mode="mass")
        res_d = bootstrap_matched_onset(samp_d, r_mode="posterior", n_boot=N_BOOT_SENSITIVITY, seed=RANDOM_SEED + 202)
        if res_d.get("success"):
            rows_d = res_d["differential_increment_by_bin"]
            raw_diffs = [float(r["high_rms"] - r["low_rms"]) for r in rows_d]
            equal_distance_diagnostics[dlabel] = {
                "counts": res_d["counts"],
                "raw_high_minus_low_rms_by_bin": raw_diffs,
                "raw_mean_2to16kAU": float(np.nanmean(raw_diffs[2:5])),
                "raw_mean_4to16kAU": float(np.nanmean(raw_diffs[3:5])),
                "average_differential_increment_1to8kAU": res_d["average_differential_increment_1to8kAU"],
                "differential_increment_by_bin": rows_d,
            }

    # Diagnostic 2: Fixed-separation [2, 4] kAU noise-shell decomposition (quantifying distance-linked high-v tail)
    zabs_all = np.abs(finite_float(df["Z_gc"]))
    env_all = np.where(zabs_all < 0.1, "low", np.where(zabs_all > 0.15, "high", "mid"))
    shell_df = df.copy()
    shell_df["env"] = env_all
    shell_sub = shell_df[
        shell_df["env"].isin(["low", "high"])
        & finite_float(shell_df["mass_total"]).astype(float).__ge__(0.8)
        & (finite_float(shell_df["mass_total"]) < 2.2)
        & (finite_float(shell_df["sep_AU"]) >= 2000.0)
        & (finite_float(shell_df["sep_AU"]) < 4000.0)
    ].copy()
    noise_shell_decomp = []
    for nlo, nhi in [(0.0, 0.05), (0.05, 0.10), (0.10, 0.15), (0.15, 0.25)]:
        sh = shell_sub[(finite_float(shell_sub["noise_to_vcirc"]) >= nlo) & (finite_float(shell_sub["noise_to_vcirc"]) < nhi)]
        entry = {"noise_bin": [nlo, nhi]}
        for e in ["low", "high"]:
            g = sh[sh["env"] == e]
            w = r_weights(g, "posterior")
            q = finite_float(g["v_tilde_uncorrected"])
            nrm = finite_float(g["noise_to_vcirc"])
            x2 = q * q - nrm * nrm
            ok = np.isfinite(x2) & np.isfinite(w) & (w > 0)
            rms_val = float(np.sqrt(max(0.0, np.sum(w[ok] * x2[ok]) / np.sum(w[ok])))) if np.any(ok) else np.nan
            entry[e] = {
                "n": int(np.sum(ok)),
                "rms_noise_corrected": rms_val,
                "median_dist_pc": float(np.nanmedian(finite_float(g["dist_pc"]))) if len(g) else np.nan,
                "frac_v_gt_1p5": float(np.mean(q[ok] > 1.5)) if np.any(ok) else np.nan,
            }
        noise_shell_decomp.append(entry)

    out_dir = PROJECT_ROOT / "results" / "outputs"
    out_dir.mkdir(parents=True, exist_ok=True)
    profile_rows = []
    for row in primary["differential_increment_by_bin"]:
        profile_rows.append(row)
    profile_path = out_dir / f"step_029_matched_environmental_profile{run_tag}.csv"
    pd.DataFrame(profile_rows).to_csv(profile_path, index=False)
    sensitivity_path = out_dir / f"step_029_matched_environmental_sensitivity{run_tag}.csv"
    pd.DataFrame(sensitivity_rows).to_csv(sensitivity_path, index=False)

    summary = {
        "input": input_name,
        "primary_configuration": {
            "mass_range_msun": [0.8, 2.2],
            "noise_to_vcirc_max": 0.1,
            "matching": "mass within each separation bin",
            "r_mode": "posterior inverse-probability design weighting",
            "baseline_bin_AU": [500.0, 1000.0],
        },
        "sep_centers_AU": [float(x) for x in SEP_CENTERS],
        "primary": primary,
        "sensitivity": sensitivity_rows,
        "equal_distance_diagnostics": equal_distance_diagnostics,
        "noise_shell_decomposition_2to4kAU": noise_shell_decomp,
        "method_notes": {
            "difference_in_differences": "increments are measured relative to the screened 0.5-1 kAU bin within each environment before taking high-minus-low differences, so constant mass/zero-point offsets cancel",
            "noise_correction": "the RMS is computed from <v_tilde_obs^2 - sigma_v^2/v_circ^2>, avoiding positive-part clipping bias",
            "interpretation": "a positive early differential increment means the lower-density high-|Z| population unscreens at smaller separation, as predicted by TEP environmental screening",
        },
    }
    summary_path = out_dir / f"step_029_matched_environmental_onset_summary{run_tag}.json"
    with open(summary_path, "w") as f:
        json.dump(summary, f, indent=2)

    fig, axes = plt.subplots(1, 2, figsize=(11.0, 4.4))
    ax = axes[0]
    x = SEP_CENTERS
    for env, color in [("low", "#1f77b4"), ("high", "#d62728")]:
        y = np.asarray(primary["increment_profiles"][env], dtype=float)
        lo = np.asarray(primary["bootstrap_increment_ci"][env]["lo"], dtype=float)
        hi = np.asarray(primary["bootstrap_increment_ci"][env]["hi"], dtype=float)
        ax.plot(x, y, marker="o", label=f"{'low' if env == 'low' else 'high'}-|Z| increment", color=color)
        ax.fill_between(x, lo, hi, color=color, alpha=0.15)
    ax.set_xscale("log")
    ax.set_xlabel("projected separation (AU)")
    ax.set_ylabel("noise-corrected RMS increment")
    ax.grid(alpha=0.2)
    ax.legend(frameon=False, fontsize=8)

    ax = axes[1]
    rows = primary["differential_increment_by_bin"]
    y = np.array([r["observed_high_minus_low_increment"] for r in rows])
    ylo = np.array([r["ci95"][0] for r in rows])
    yhi = np.array([r["ci95"][1] for r in rows])
    ax.axhline(0.0, color="black", linewidth=0.8, alpha=0.6)
    ax.errorbar(x, y, yerr=[y - ylo, yhi - y], fmt="o-", color="#4b0082", capsize=3)
    ax.set_xscale("log")
    ax.set_xlabel("projected separation (AU)")
    ax.set_ylabel("high-|Z| minus low-|Z| increment")
    ax.grid(alpha=0.2)
    fig.tight_layout()
    figdir = PROJECT_ROOT / "results" / "figures"
    figdir.mkdir(parents=True, exist_ok=True)
    fig.savefig(figdir / f"step_029_matched_environmental_onset{run_tag}.png", dpi=180)
    plt.close(fig)

    print_status(f"Matched environmental onset summary saved to {summary_path}", "SUCCESS")


if __name__ == "__main__":
    log_dir = PROJECT_ROOT / "logs"
    log_dir.mkdir(parents=True, exist_ok=True)
    logger = TEPLogger("step_029", str(log_dir / "step_029_matched_environmental_onset.log"))
    set_step_logger(logger)
    run_matched_environmental_onset()
