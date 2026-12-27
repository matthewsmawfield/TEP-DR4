#!/usr/bin/env python3
"""
Step 032: Environmental/Mass-Mixture Embedded Forward Control

This step propagates the canonical embedded two-branch response through the
actual mass, separation, distance, covariance, stratification-weight, and
environmental mixture of the DR4 sample, then compares the predicted
noise-corrected RMS onset increments with the model-independent diagnostic of
step 029.

The environmental implementation is explicitly dynamical rather than a free
separation-shift parameter. The ambient scalar shear is mapped from the
three-component Galactic baryonic density profile as

    u0(|Z|) = u_mid [ rho_b(|Z|) / rho_b(47 pc) ]^p,

where u_mid=0.20 and p approximately 2/3 are the corpus-calibrated effective
ambient values inferred from the DR3 midplane/halo joint inversion. The planar
k-branch scaling p=1/2 and local-column scaling p=1 are retained as theory
brackets. Constant-u0 and Newtonian controls isolate whether the observed
high-|Z| onset requires environmental density dependence rather than mass,
noise, distance, or sampling differences.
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

PROJECT_ROOT = Path(__file__).resolve().parent.parent.parent
sys.path.insert(0, str(PROJECT_ROOT))
from scripts.utils.strict_json import dump_strict

from scripts.utils.logger import TEPLogger, set_step_logger, print_status

RANDOM_SEED = 20261202
N_TEMPLATE = 400_000
N_REAL = 192
U0_CANONICAL = 0.1629
U0_MIDPLANE_CORPUS = 0.20
P_CORPUS = 2.0 / 3.0
Z_ANCHOR_PC = 47.0
P_SCAN = [0.5, P_CORPUS, 0.78, 1.0]


def load_module(name, filename):
    path = PROJECT_ROOT / "scripts" / "steps" / filename
    spec = importlib.util.spec_from_file_location(name, path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    sys.modules[name] = module
    return module


def finite_float(series):
    return pd.to_numeric(series, errors="coerce").to_numpy(dtype=float)


def galactic_baryonic_density(z_pc):
    """McKee/Bovy three-component local disc density in M_sun/pc^3."""
    z = np.abs(np.asarray(z_pc, dtype=float)) / 1000.0
    return 0.040 * np.exp(-z / 0.300) + 0.005 * np.exp(-z / 0.900) + 0.050 * np.exp(-z / 0.150)


def load_kinematic_frame(input_name):
    path = PROJECT_ROOT / "data" / "processed" / input_name
    if not path.exists():
        raise FileNotFoundError(path)
    return pd.read_parquet(path)


def forward_population_arrays(sample):
    """Build covariance-resolved orbital carrier arrays for the step-029 sample."""
    sep = finite_float(sample["sep_AU"])
    vcirc = finite_float(sample["v_circ_newton"])
    dist = finite_float(sample["dist_pc"])
    scale = 4.74047e-3 * dist
    c11 = finite_float(sample["dpm_var_ra"]) * scale * scale
    c22 = finite_float(sample["dpm_var_dec"]) * scale * scale
    c12 = finite_float(sample["dpm_cov_ra_dec"]) * scale * scale
    ok = (
        np.isfinite(sep) & np.isfinite(vcirc) & (vcirc > 0.0)
        & np.isfinite(c11) & np.isfinite(c22) & np.isfinite(c12)
        & np.isfinite(finite_float(sample["mass1_corr"]))
        & np.isfinite(finite_float(sample["mass2_corr"]))
    )
    if not np.all(ok):
        bad = int(np.sum(~ok))
        raise ValueError(f"{bad} step-029 systems lack finite covariance or component masses")
    c11 = np.maximum(c11, 1e-30)
    c22 = np.maximum(c22, 1e-30)
    maxcov = 0.999 * np.sqrt(c11 * c22)
    c12 = np.clip(c12, -maxcov, maxcov)
    l11 = np.sqrt(c11)
    l21 = c12 / l11
    l22 = np.sqrt(np.maximum(c22 - l21 * l21, 0.0))
    m1 = finite_float(sample["mass1_corr"])
    m2 = finite_float(sample["mass2_corr"])
    return {
        "sep": sep,
        "vcirc": vcirc,
        "l11": l11,
        "l21": l21,
        "l22": l22,
        "noise_norm": finite_float(sample["noise_to_vcirc"]),
        "mass1": m1,
        "mass2": m2,
        "mass_total_components": m1 + m2,
        "rstar1_au": step031.rstar_au(m1),
        "rstar2_au": step031.rstar_au(m2),
        "z_pc": np.abs(finite_float(sample["Z_gc"])) * 1000.0,
    }


def u0_density_mapping(z_pc, exponent, anchor_u0=U0_CANONICAL, z_anchor_pc=Z_ANCHOR_PC):
    rho = galactic_baryonic_density(z_pc)
    rho0 = galactic_baryonic_density(z_anchor_pc)
    return anchor_u0 * np.power(np.maximum(rho / rho0, 1e-30), exponent)


def simulate_mean_noise_corrected_x2(systems, templates, response, u0, n_real=N_REAL,
                                      seed=RANDOM_SEED, batch_size=384):
    """Mean E[v_obs^2/vcirc^2 - sigma_v^2/vcirc^2] over orbits and noise.

    This is precisely the quantity entering the step-029 RMS construction before
    sample-weighted averaging. The mean over Monte Carlo realizations is the
    forward-model expectation for each carrier system.
    """
    rng = np.random.default_rng(seed)
    n_template = len(templates["qx"])
    n = len(systems["sep"])
    out = np.zeros(n, dtype=float)
    scalar_u0 = np.isscalar(u0) or u0 is None
    u0arr = None if scalar_u0 else np.asarray(u0, dtype=float)

    for start in range(0, n, batch_size):
        end = min(start + batch_size, n)
        nb = end - start
        idx = rng.integers(0, n_template, size=(nb, n_real))
        qx = templates["qx"][idx].astype(float)
        qy = templates["qy"][idx].astype(float)
        vcirc = systems["vcirc"][start:end, None]
        sep = systems["sep"][start:end, None]

        if u0 is None:
            fac = 1.0
        else:
            r3 = sep * templates["r3_over_sproj"][idx].astype(float)
            m1 = systems["mass1"][start:end, None]
            m2 = systems["mass2"][start:end, None]
            mt = systems["mass_total_components"][start:end, None]
            x2scale = r3 / systems["rstar2_au"][start:end, None]
            x1scale = r3 / systems["rstar1_au"][start:end, None]
            if scalar_u0:
                yb = (
                    (m2 / mt) * response.y_oriented(x2scale, float(u0))
                    + (m1 / mt) * response.y_oriented(x1scale, float(u0))
                )
            else:
                ub = np.broadcast_to(u0arr[start:end, None], r3.shape)
                yb = (
                    (m2 / mt) * response.y_oriented_vector(x2scale, ub)
                    + (m1 / mt) * response.y_oriented_vector(x1scale, ub)
                )
            fac = np.sqrt(np.maximum(1.0 + 2.0 * yb, 1e-30))

        vx_true = qx * vcirc * fac
        vy_true = qy * vcirc * fac
        z_ra = rng.standard_normal((nb, n_real))
        z_dec = rng.standard_normal((nb, n_real))
        noise_ra = systems["l11"][start:end, None] * z_ra
        noise_dec = systems["l21"][start:end, None] * z_ra + systems["l22"][start:end, None] * z_dec
        v2_over_vcirc2 = ((vx_true + noise_ra) ** 2 + (vy_true + noise_dec) ** 2) / (vcirc * vcirc)
        noise2 = systems["noise_norm"][start:end, None] ** 2
        out[start:end] = np.mean(v2_over_vcirc2 - noise2, axis=1)
    return out


def weighted_rms_profiles(sample, x2):
    """Reproduce the primary posterior/mass-matched step-029 weighted profile."""
    out = {}
    sepbin = sample["sepbin_idx"].to_numpy(int)
    for env in ["low", "high"]:
        sel = (sample["env"].to_numpy() == env) & (sepbin >= 0)
        sub = sample.loc[sel]
        w = step029.r_weights(sub, "posterior") * sub["std_mult"].to_numpy(float)
        sb = sepbin[sel]
        xx = np.asarray(x2[sel], dtype=float)
        ok = np.isfinite(xx) & np.isfinite(w) & (w > 0.0)
        sw = np.bincount(sb[ok], weights=w[ok], minlength=len(step029.SEP_CENTERS)).astype(float)
        sx = np.bincount(sb[ok], weights=w[ok] * xx[ok], minlength=len(step029.SEP_CENTERS)).astype(float)
        mean = np.full(len(step029.SEP_CENTERS), np.nan)
        valid = sw > 0.0
        mean[valid] = sx[valid] / sw[valid]
        out[env] = np.sqrt(np.maximum(mean, 0.0))
    increments = {env: out[env] - out[env][0] for env in ["low", "high"]}
    diff = increments["high"] - increments["low"]
    return {
        "rms_profiles": {env: [float(x) for x in out[env]] for env in ["low", "high"]},
        "increment_profiles": {env: [float(x) for x in increments[env]] for env in ["low", "high"]},
        "differential_increment": [float(x) for x in diff],
        "average_differential_increment_1to8kAU": float(np.nanmean(diff[1:4])),
        "crossing_0p05": {
            "low_AU": step029.crossing_separation(increments["low"], 0.05),
            "high_AU": step029.crossing_separation(increments["high"], 0.05),
        },
    }


def load_observed_step029(run_tag):
    path = PROJECT_ROOT / "results" / "outputs" / f"step_029_matched_environmental_onset_summary{run_tag}.json"
    if not path.exists():
        raise FileNotFoundError(f"step 029 output required before environmental forward control: {path}")
    data = json.load(open(path))["primary"]
    rows = data["differential_increment_by_bin"]
    obs = np.array([r["observed_high_minus_low_increment"] for r in rows], dtype=float)
    lo = np.array([r["ci95"][0] for r in rows], dtype=float)
    hi = np.array([r["ci95"][1] for r in rows], dtype=float)
    sigma = np.maximum((hi - lo) / (2.0 * 1.959964), 1e-12)
    avg = data["average_differential_increment_1to8kAU"]
    avg_sigma = max((avg["ci95"][1] - avg["ci95"][0]) / (2.0 * 1.959964), 1e-12)
    return data, obs, sigma, avg, avg_sigma


def compare_model(model, obs, sigma, avg_observed, avg_sigma):
    pred = np.asarray(model["differential_increment"], dtype=float)
    use = np.arange(1, 4)  # 1-8 kAU: the primary onset region used in step 029
    z = (pred[use] - obs[use]) / sigma[use]
    chi = float(np.sum(z * z))
    avg_pred = float(np.nanmean(pred[use]))
    avg_z = (avg_pred - avg_observed["observed"]) / avg_sigma
    responsive = np.arange(2, 5)  # 2-16 kAU, where the embedded operator has environmental leverage
    zresp = (pred[responsive] - obs[responsive]) / sigma[responsive]
    chi_resp = float(np.sum(zresp * zresp))
    avg_resp_pred = float(np.nanmean(pred[responsive]))
    avg_resp_obs = float(np.nanmean(obs[responsive]))
    # Independent-bin width; positive baseline covariance makes this conservative enough for ranking.
    avg_resp_sigma = float(np.sqrt(np.sum(sigma[responsive] ** 2)) / len(responsive))
    avg_resp_z = (avg_resp_pred - avg_resp_obs) / max(avg_resp_sigma, 1e-12)
    return {
        "chi2_independent_bins_1to8kAU": chi,
        "n_bins": int(len(use)),
        "z_by_bin": [float(x) for x in z],
        "average_prediction_1to8kAU": avg_pred,
        "average_observed_1to8kAU": float(avg_observed["observed"]),
        "average_z_pred_minus_obs": float(avg_z),
        "average_sigma_approx": float(avg_sigma),
        "responsive_region_definition": "bins 2-16 kAU; at smaller x the embedded response is nearly ambient-independent by construction of the two-branch solution",
        "chi2_independent_bins_2to16kAU": chi_resp,
        "z_by_bin_2to16kAU": [float(x) for x in zresp],
        "average_prediction_2to16kAU": avg_resp_pred,
        "average_observed_2to16kAU": avg_resp_obs,
        "average_z_pred_minus_obs_2to16kAU": float(avg_resp_z),
        "average_sigma_approx_2to16kAU": avg_resp_sigma,
        "low_response_control_bin_1to2kAU": {
            "prediction": float(pred[1]),
            "observed": float(obs[1]),
            "z_pred_minus_obs": float((pred[1] - obs[1]) / sigma[1]),
        },
    }


def make_figure(models, obs, sigma, run_tag):
    x = step029.SEP_CENTERS
    fig, axes = plt.subplots(1, 2, figsize=(11.0, 4.4))
    ax = axes[0]
    for label, color in [("newtonian", "#7f7f7f"), ("constant_u0_0p1629", "#1f77b4"), ("density_p0p667", "#b2182b")]:
        if label not in models:
            continue
        inc = models[label]["increment_profiles"]
        ax.plot(x, inc["low"], marker="o", color=color, alpha=0.55, label=f"{label} low-Z")
        ax.plot(x, inc["high"], marker="s", color=color, alpha=0.95, linestyle="--", label=f"{label} high-Z")
    ax.set_xscale("log")
    ax.set_xlabel("projected separation (AU)")
    ax.set_ylabel("forward noise-corrected RMS increment")
    ax.grid(alpha=0.2)
    ax.legend(frameon=False, fontsize=6, ncol=2)

    ax = axes[1]
    ax.axhline(0.0, color="black", linewidth=0.8, alpha=0.6)
    ax.errorbar(x[1:], obs[1:], yerr=1.959964 * sigma[1:], fmt="ko", capsize=3, label="DR4 observed")
    for label, color in [("newtonian", "#7f7f7f"), ("constant_u0_0p1629", "#1f77b4"), ("density_p0p667", "#b2182b")]:
        if label in models:
            ax.plot(x[1:], np.asarray(models[label]["differential_increment"])[1:], marker="s", label=label, color=color)
    ax.set_xscale("log")
    ax.set_xlabel("projected separation (AU)")
    ax.set_ylabel("high-|Z| minus low-|Z| increment")
    ax.grid(alpha=0.2)
    ax.legend(frameon=False, fontsize=7)
    fig.tight_layout()
    figdir = PROJECT_ROOT / "results" / "figures"
    figdir.mkdir(parents=True, exist_ok=True)
    fig.savefig(figdir / f"step_032_environmental_forward_control{run_tag}.png", dpi=180)
    plt.close(fig)


def run_environmental_forward_control():
    print_status("Initializing Environmental/Mass-Mixture Embedded Forward Control", "TITLE")
    global step029, step030, step031
    step029 = load_module("step_029_matched_environmental_onset", "step_029_matched_environmental_onset.py")
    step030 = load_module("step_030_orbital_forward_control", "step_030_orbital_forward_control.py")
    step031 = load_module("step_031_embedded_response_forward", "step_031_embedded_response_forward.py")

    run_tag = os.environ.get("TEP_DR4_RUN_TAG", "")
    input_name = os.environ.get("TEP_DR4_KINEMATIC_INPUT", "kinematic_results.parquet")
    df = load_kinematic_frame(input_name)
    sample = step029.prepare_sample(df, mass_min=0.8, mass_max=2.2, noise_max=0.1, matching_mode="mass")
    print_status(f"Primary matched environmental carrier sample: {len(sample):,} systems", "INFO")
    systems = forward_population_arrays(sample)
    response = step031.EmbeddedResponse()
    templates = step030.orbit_templates(N_TEMPLATE, "thermal", seed=RANDOM_SEED + 1100)
    observed_primary, obs, sigma, avg_observed, avg_sigma = load_observed_step029(run_tag)

    print_status("Running Newtonian and constant-u0 controls...", "PROCESS")
    models = {}
    specs = [
        ("newtonian", None, {"environmental_model": "none"}),
        ("constant_u0_0p1629", U0_CANONICAL, {"environmental_model": "constant_solar_circle"}),
        ("constant_u0_0p20", U0_MIDPLANE_CORPUS, {"environmental_model": "constant_midplane_corpus"}),
    ]
    for label, u0, meta in specs:
        x2 = simulate_mean_noise_corrected_x2(systems, templates, response, u0, seed=RANDOM_SEED + 1200)
        prof = weighted_rms_profiles(sample, x2)
        fit = compare_model(prof, obs, sigma, avg_observed, avg_sigma)
        models[label] = {**prof, "fit": fit, "mean_x2_by_system": x2, **meta}
        print_status(
            f"{label}: mean 1-8 kAU differential increment={fit['average_prediction_1to8kAU']:+.3f} "
            f"vs observed {fit['average_observed_1to8kAU']:+.3f}; z={fit['average_z_pred_minus_obs']:+.2f}",
            "RESULT",
        )

    print_status("Scanning density-scaling exponent p in u0(Z)...", "PROCESS")
    scan_rows = []
    for p in P_SCAN:
        u0z = u0_density_mapping(systems["z_pc"], p, anchor_u0=U0_MIDPLANE_CORPUS)
        label = "density_p0p667" if abs(p - P_CORPUS) < 1e-9 else ("density_p0p5" if abs(p - 0.5) < 1e-12 else f"density_p{p:.3g}")
        x2 = simulate_mean_noise_corrected_x2(systems, templates, response, u0z, seed=RANDOM_SEED + 1300)
        prof = weighted_rms_profiles(sample, x2)
        fit = compare_model(prof, obs, sigma, avg_observed, avg_sigma)
        models[label] = {
            **prof,
            "fit": fit,
            "mean_x2_by_system": x2,
            "environmental_model": "u0=u_midplane*(rho(Z)/rho(47pc))^p",
            "density_exponent_p": float(p),
            "u0_min_median_max": [float(np.min(u0z)), float(np.median(u0z)), float(np.max(u0z))],
        }
        scan_rows.append({
            "density_exponent_p": float(p),
            "label": label,
            "chi2_independent_bins_1to8kAU": fit["chi2_independent_bins_1to8kAU"],
            "average_prediction_1to8kAU": fit["average_prediction_1to8kAU"],
            "average_z_pred_minus_obs": fit["average_z_pred_minus_obs"],
            "average_prediction_2to16kAU": fit["average_prediction_2to16kAU"],
            "average_observed_2to16kAU": fit["average_observed_2to16kAU"],
            "average_z_pred_minus_obs_2to16kAU": fit["average_z_pred_minus_obs_2to16kAU"],
            "chi2_independent_bins_2to16kAU": fit["chi2_independent_bins_2to16kAU"],
            "u0_min": float(np.min(u0z)),
            "u0_median": float(np.median(u0z)),
            "u0_max": float(np.max(u0z)),
            "low_crossing_0p05_AU": prof["crossing_0p05"]["low_AU"],
            "high_crossing_0p05_AU": prof["crossing_0p05"]["high_AU"],
        })
        print_status(
            f"p={p:.3g}: responsive mean={fit['average_prediction_2to16kAU']:+.3f} "
            f"vs observed {fit['average_observed_2to16kAU']:+.3f}; "
            f"z2-16={fit['average_z_pred_minus_obs_2to16kAU']:+.2f}, u0 range {np.min(u0z):.3f}-{np.max(u0z):.3f}",
            "RESULT",
        )

    best = min(scan_rows, key=lambda r: abs(r.get("average_z_pred_minus_obs_2to16kAU", r["average_z_pred_minus_obs"])))
    out_dir = PROJECT_ROOT / "results" / "outputs"
    out_dir.mkdir(parents=True, exist_ok=True)
    scan_path = out_dir / f"step_032_environmental_density_scan{run_tag}.csv"
    pd.DataFrame(scan_rows).to_csv(scan_path, index=False)
    profile_rows = []
    for label, model in models.items():
        for j, center in enumerate(step029.SEP_CENTERS):
            profile_rows.append({
                "model": label,
                "sep_center_AU": float(center),
                "low_increment": model["increment_profiles"]["low"][j],
                "high_increment": model["increment_profiles"]["high"][j],
                "differential_increment": model["differential_increment"][j],
                "observed_differential_increment": float(obs[j]),
                "observed_sigma_approx": float(sigma[j]),
            })
    profile_path = out_dir / f"step_032_environmental_forward_profiles{run_tag}.csv"
    pd.DataFrame(profile_rows).to_csv(profile_path, index=False)

    # Do not serialize per-system Monte Carlo arrays in the JSON; keep only compact summaries.
    compact_models = {}
    for label, model in models.items():
        compact_models[label] = {k: v for k, v in model.items() if k != "mean_x2_by_system"}
    summary = {
        "input": input_name,
        "n_carrier_systems": int(len(sample)),
        "carrier_configuration": {
            "mass_range_msun": [0.8, 2.2],
            "noise_to_vcirc_max": 0.1,
            "matching": "same mass-within-separation-bin standardization as step 029",
            "orbital_model": "thermal eccentricity, exact 3D orientation and deprojection",
            "n_template": N_TEMPLATE,
            "n_realizations_per_system": N_REAL,
        },
        "canonical_environmental_mapping": {
            "formula": "u0(Z)=u_midplane*(rho_b(Z)/rho_b(47pc))^p",
            "u_midplane_corpus_calibrated": U0_MIDPLANE_CORPUS,
            "u_solar_radial_reference": U0_CANONICAL,
            "z_anchor_pc": Z_ANCHOR_PC,
            "corpus_calibrated_p": P_CORPUS,
            "theory_bracket": "p=1/2 planar k-branch to p=1 fixed-scale local column; DR3 joint inversion required approximately p=0.67",
        },
        "observed_reference": {
            "source": f"step_029_matched_environmental_onset_summary{run_tag}.json",
            "differential_increment": [float(x) for x in obs],
            "sigma_approx": [float(x) for x in sigma],
            "average_1to8kAU": avg_observed,
        },
        "models": compact_models,
        "density_scan": scan_rows,
        "best_density_exponent_by_average_z": best,
        "method_notes": {
            "mass_mixture": "component masses enter the response through per-star r_* rather than a single total-mass scale; the observed mass mixture is therefore propagated explicitly",
            "environmental_mixture": "each system uses its own |Z|-dependent density rather than a single stratum constant",
            "statistical_comparison": "bin chi2 values are approximate because step-029 bootstrap increments are correlated through baseline subtraction; the 2-16 kAU responsive-region average is the primary environmental ranking statistic",
            "control_interpretation": "constant-u0 tests the embedded operator without environmental modulation; density-dependent models test whether the same operator plus the corpus-calibrated density-scaling ambient reproduces the high-|Z| responsive-region excess",
            "low_response_control": "the canonical embedded tables are nearly ambient-independent at x=d/r* below about 0.4. Consequently a literal sub-2 kAU onset crossing in the noisy increment diagnostic is not a canonical embedded-operator prediction; the 1-2 kAU bin is retained as a control for residual noise/selection structure rather than interpreted as a physical screening radius",
        },
    }
    summary_path = out_dir / f"step_032_environmental_forward_control_summary{run_tag}.json"
    with open(summary_path, "w") as f:
        dump_strict(summary, f, indent=2)
    make_figure(models, obs, sigma, run_tag)
    print_status(f"Environmental forward-control summary saved to {summary_path}", "SUCCESS")


step029 = None
step030 = None
step031 = None

if __name__ == "__main__":
    log_dir = PROJECT_ROOT / "logs"
    log_dir.mkdir(parents=True, exist_ok=True)
    logger = TEPLogger("step_032", str(log_dir / "step_032_environmental_forward_control.log"))
    set_step_logger(logger)
    run_environmental_forward_control()
