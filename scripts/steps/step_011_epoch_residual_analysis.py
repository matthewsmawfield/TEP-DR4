#!/usr/bin/env python3
"""
Step 011: Per-Epoch Residual Structure Analysis

For each source, the epoch-level residuals are computed as the difference between the
per-transit along-scan (AL) position and the best-fit 5-parameter astrometric model
(position, parallax, proper motion) projected onto the scan direction. Under standard
gravity, these residuals are expected to be consistent with the quoted per-epoch
uncertainties, showing no coherent temporal structure beyond instrumental systematics.
Under TEP, the Temporal Shear introduces an additional contribution to the apparent
proper motion that varies with the local scalar field environment. The residual structure
is analyzed for coherent temporal signatures that cannot be attributed to known
instrumental effects.

Measurement model:
  The Gaia along-scan (AL) centroid position is a projection of the source's
  displacement onto the scan direction. For each transit, the scan position angle
  differs, so the AL measurement is:

    centroid_pos_al = (dra * sin(psi) * cos(dec0))
                    + (ddec * cos(psi))
                    + parallax * parallax_factor_al
                    + pmra * dt * sin(psi) * cos(dec0)
                    + pmdec * dt * cos(psi)

  where psi = scan_pos_angle, dt = (obs_time - t_ref) in years, and
  dra/ddec are offsets from the reference position (ra0, dec0).

  This is linear in the 5 astrometric parameters (dra, ddec, parallax, pmra, pmdec)
  and is fit with weighted least squares using per-CCD uncertainties.

This step performs exploratory analysis on the DR4 prerelease (12 sources) to validate
the residual analysis code path and characterize the epoch data quality. The 12 sources
are NOT scientifically representative.

Analysis performed:
  1. 5-parameter astrometric model fit using scan geometry (weighted least squares)
  2. AL residual extraction: observed - model
  3. Temporal autocorrelation of residuals (lag-1 Pearson correlation)
  4. Per-transit scatter vs. quoted uncertainty comparison (excess noise)
  5. Group-level comparison (parallax / magnitude / qso / orbit)
  6. Diagnostic plots
"""

import sys
import json
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

PROJECT_ROOT = Path(__file__).resolve().parent.parent.parent
sys.path.insert(0, str(PROJECT_ROOT))

from scripts.utils.logger import TEPLogger, set_step_logger, print_status

# Reference epoch for proper motion (JD)
JD_REF_PM = 2455197.5  # TCB reference epoch (same as Gaia convention)
DEG_TO_RAD = np.pi / 180.0


def build_design_matrix(df):
    """
    Build the design matrix for the 5-parameter astrometric model.

    Parameters: [dra, ddec, parallax, pmra, pmdec]

    Gaia scan_pos_angle is defined as the position angle of the scan direction,
    measured from North towards East. The AL measurement is the projection of
    the source displacement onto the scan direction:

      al_model = dra * sin(psi) * cos(dec0)
               + ddec * cos(psi)
               + parallax * parallax_factor_al
               + pmra * dt * sin(psi) * cos(dec0)
               + pmdec * dt * cos(psi)

    where psi = scan_pos_angle (radians), dt = (obs_time_jd - JD_REF_PM) / 365.25
    """
    psi = df["scan_pos_angle"].values * DEG_TO_RAD
    cos_dec0 = np.cos(df["dec0"].values * DEG_TO_RAD)
    dt_years = (df["obs_time_jd"].values - JD_REF_PM) / 365.25
    pf_al = df["parallax_factor_al"].values

    cos_psi = np.cos(psi)
    sin_psi = np.sin(psi)

    # Design matrix: one row per observation, 5 columns
    A = np.column_stack([
        sin_psi * cos_dec0,           # dra coefficient
        cos_psi,                       # ddec coefficient
        pf_al,                         # parallax coefficient
        sin_psi * cos_dec0 * dt_years, # pmra coefficient
        cos_psi * dt_years,            # pmdec coefficient
    ])

    return A


def fit_astrometric_model(df_valid):
    """
    Fit the 5-parameter astrometric model with weighted least squares.
    Returns (params, residuals, chi2, dof).
    """
    y = df_valid["centroid_pos_al_mas"].values
    errors = df_valid["centroid_pos_error_al_mas"].values
    A = build_design_matrix(df_valid)

    # Weights: 1/sigma^2, with clipping to prevent overflow from tiny uncertainties
    w = 1.0 / errors**2
    w = np.where(np.isfinite(w) & (w > 0), w, 0.0)
    # Clip weights to prevent numerical overflow (max weight corresponds to sigma ~ 0.01 mas)
    w = np.clip(w, 0, 1e8)

    # Weighted normal equations: (A^T W A) x = A^T W y
    # Efficient: (w[:, None] * A).T @ A = A^T @ diag(w) @ A
    AtWA = (w[:, None] * A).T @ A
    AtWy = A.T @ (w * y)

    try:
        params = np.linalg.solve(AtWA, AtWy)
    except np.linalg.LinAlgError:
        # Singular matrix — try least-squares fallback
        params, *_ = np.linalg.lstsq(A, y, rcond=None)

    model = A @ params
    residuals = y - model

    mask = w > 0
    dof = int(np.sum(mask)) - 5
    chi2 = float(np.sum(w[mask] * residuals[mask]**2)) if dof > 0 else np.nan

    return params, residuals, chi2, dof


def analyze_source(df_src, source_id):
    """Analyze a single source's epoch residuals using the 5-parameter model."""
    # Use only AF CCDs (SM is the first CCD, less precise)
    df_af = df_src[df_src["ccd_id"] != "SM"].copy()

    # Use only observations with valid centroid, error, scan angle, and parallax factor
    valid = (
        df_af["centroid_pos_al_mas"].notna()
        & df_af["centroid_pos_error_al_mas"].notna()
        & df_af["scan_pos_angle"].notna()
        & df_af["parallax_factor_al"].notna()
        & (df_af["centroid_pos_error_al_mas"] > 0)
        & (df_af["centroid_pos_error_al_mas"] < 100)
    )
    df_valid = df_af[valid].sort_values("obs_time_jd").reset_index(drop=True)

    if len(df_valid) < 20:
        return None

    # Fit the 5-parameter astrometric model
    params, residuals, chi2, dof = fit_astrometric_model(df_valid)

    # Extract fitted parameters
    dra, ddec, parallax, pmra, pmdec = params

    # Per-transit median residuals (collapse CCDs within a transit)
    df_valid["residual"] = residuals
    transit_resid = df_valid.groupby("transit_id").agg(
        obs_time_jd=("obs_time_jd", "mean"),
        residual=("residual", "median"),
        n_ccds=("ccd_id", "count"),
    ).reset_index()

    t_transit = transit_resid["obs_time_jd"].values
    r_transit = transit_resid["residual"].values

    # Temporal autocorrelation (lag-1) on per-transit residuals
    if len(r_transit) > 2 and np.std(r_transit) > 0:
        rho1 = float(np.corrcoef(r_transit[:-1], r_transit[1:])[0, 1])
    else:
        rho1 = np.nan

    # Durbin-Watson statistic
    if len(r_transit) > 2:
        dw = float(np.sum(np.diff(r_transit)**2) / np.sum(r_transit**2))
    else:
        dw = np.nan

    # RMS scatter of per-CCD residuals
    rms_residual = float(np.sqrt(np.mean(residuals**2)))
    median_error = float(np.median(df_valid["centroid_pos_error_al_mas"].values))

    # Excess noise: how much does the residual scatter exceed the quoted uncertainty?
    if median_error > 0 and rms_residual > 0:
        excess_noise_ratio = rms_residual / median_error
    else:
        excess_noise_ratio = np.nan

    # Time baseline
    time_baseline_years = float((t_transit[-1] - t_transit[0]) / 365.25) if len(t_transit) > 1 else 0

    # Number of unique scan angles
    n_scan_angles = int(df_valid.groupby("transit_id")["scan_pos_angle"].first().nunique())

    return {
        "source_id": source_id,
        "n_transits": len(transit_resid),
        "n_ccd_obs": len(df_valid),
        "n_scan_angles": n_scan_angles,
        "dra_mas": float(dra),
        "ddec_mas": float(ddec),
        "parallax_mas": float(parallax),
        "pmra_mas_yr": float(pmra),
        "pmdec_mas_yr": float(pmdec),
        "rms_residual_mas": rms_residual,
        "median_error_mas": median_error,
        "excess_noise_ratio": float(excess_noise_ratio),
        "lag1_autocorr": rho1,
        "durbin_watson": dw,
        "chi2": float(chi2) if np.isfinite(chi2) else np.nan,
        "dof": int(dof),
        "chi2_reduced": float(chi2 / dof) if dof > 0 and np.isfinite(chi2) else np.nan,
        "time_baseline_years": time_baseline_years,
        "residuals": residuals.tolist(),
        "transit_times_jd": t_transit.tolist(),
        "transit_residuals": r_transit.tolist(),
    }


def main():
    logger = TEPLogger("step_011")
    set_step_logger(logger)

    print_status("Step 011: Per-Epoch Residual Structure Analysis", "TITLE")
    print_status("Method: 5-parameter astrometric model fit using scan geometry (AL deprojection)", "INFO")

    processed_path = PROJECT_ROOT / "data" / "processed" / "dr4_prerelease_epoch_astrometry.parquet"
    outputs_dir = PROJECT_ROOT / "results" / "outputs"
    figures_dir = PROJECT_ROOT / "results" / "figures"

    outputs_dir.mkdir(parents=True, exist_ok=True)
    figures_dir.mkdir(parents=True, exist_ok=True)

    if not processed_path.exists():
        print_status(f"Processed epoch data not found at {processed_path}", "ERROR")
        print_status("Run step_010 first to ingest the prerelease data.", "INFO")
        return 0

    df = pd.read_parquet(processed_path)
    print_status(f"Loaded {len(df)} CCD observations across {df['source_id'].nunique()} sources", "INFO")

    # Analyze each source
    results = []
    source_ids = sorted(df["source_id"].unique())

    print_status("", "INFO")
    print_status("=== Per-Source 5-Parameter Astrometric Fit ===", "TITLE")

    for sid in source_ids:
        df_src = df[df["source_id"] == sid]
        result = analyze_source(df_src, sid)
        if result is None:
            print_status(f"  {sid}: insufficient valid observations, skipped", "INFO")
            continue
        results.append(result)

        # Print summary
        name = df_src["source_name"].iloc[0]
        group = df_src["source_group"].iloc[0]
        name_str = f"({name})" if name else ""
        print_status(
            f"  {sid} {name_str:25s} [{group:10s}]  "
            f"N={result['n_transits']:3d}  "
            f"pmra={result['pmra_mas_yr']:.2f}  "
            f"pmdec={result['pmdec_mas_yr']:.2f}  "
            f"plx={result['parallax_mas']:.2f}  "
            f"sigma_res={result['rms_residual_mas']:.3f} mas  "
            f"sigma_quoted={result['median_error_mas']:.3f} mas  "
            f"excess={result['excess_noise_ratio']:.2f}x  "
            f"rho_1={result['lag1_autocorr']:.3f}  "
            f"DW={result['durbin_watson']:.2f}",
            "INFO",
        )

    # Save results
    results_df = pd.DataFrame([
        {k: v for k, v in r.items() if k not in ("residuals", "transit_times_jd", "transit_residuals")}
        for r in results
    ])
    # Ensure source_id is stored as int64 (not float) to preserve full precision
    results_df["source_id"] = results_df["source_id"].astype("int64")
    results_csv = outputs_dir / "step_011_residual_analysis.csv"
    results_df.to_csv(results_csv, index=False)
    print_status(f"\nResults saved to {results_csv}", "SUCCESS")

    # Group-level summary
    print_status("", "INFO")
    print_status("=== Group-Level Summary ===", "TITLE")

    source_meta = df.groupby("source_id").agg(
        source_group=("source_group", "first"),
        source_name=("source_name", "first"),
    ).reset_index()

    results_df = results_df.merge(source_meta, on="source_id", how="left")

    for group in sorted(results_df["source_group"].unique()):
        grp = results_df[results_df["source_group"] == group]
        print_status(
            f"  {group:10s}: {len(grp)} sources, "
            f"median excess noise = {grp['excess_noise_ratio'].median():.2f}x, "
            f"median rho_1 = {grp['lag1_autocorr'].median():.3f}, "
            f"median chi2_red = {grp['chi2_reduced'].median():.2f}",
            "INFO",
        )

    group_summary = results_df.groupby("source_group").agg(
        n_sources=("source_id", "count"),
        median_excess_noise=("excess_noise_ratio", "median"),
        median_lag1_autocorr=("lag1_autocorr", "median"),
        median_durbin_watson=("durbin_watson", "median"),
        median_rms_residual=("rms_residual_mas", "median"),
        median_chi2_reduced=("chi2_reduced", "median"),
    ).reset_index()
    group_csv = outputs_dir / "step_011_group_summary.csv"
    group_summary.to_csv(group_csv, index=False)
    print_status(f"Group summary saved to {group_csv}", "SUCCESS")

    # Generate diagnostic plots
    print_status("", "INFO")
    print_status("Generating diagnostic plots...", "PROCESS")

    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt

        # Load TEP style
        style_path = PROJECT_ROOT / "scripts" / "utils" / "style.py"
        if style_path.exists():
            sys.path.insert(0, str(PROJECT_ROOT / "scripts" / "utils"))
            try:
                from style import set_tep_style
                set_tep_style()
            except Exception:
                plt.style.use("seaborn-v0_8-whitegrid")

        source_names = {}
        for sid in source_ids:
            df_src = df[df["source_id"] == sid]
            name = df_src["source_name"].iloc[0]
            source_names[sid] = name if name else str(sid)

        # Plot 1: Per-source AL residual time series (per-transit medians)
        fig, axes = plt.subplots(4, 3, figsize=(18, 20), sharex=False)
        axes = axes.flatten()

        for idx, result in enumerate(results):
            if idx >= 12:
                break
            ax = axes[idx]
            t = np.array(result["transit_times_jd"])
            r = np.array(result["transit_residuals"])
            t_years = (t - t[0]) / 365.25

            ax.scatter(t_years, r, s=12, alpha=0.7, c="navy")
            ax.axhline(0, color="red", linewidth=0.8, linestyle="--")

            sid = result["source_id"]
            group = df[df["source_id"] == sid]["source_group"].iloc[0]
            title = (
                f"{source_names[sid]} [{group}]\n"
                f"N={result['n_transits']}, "
                f"sigma_res={result['rms_residual_mas']:.3f} mas, "
                f"excess={result['excess_noise_ratio']:.2f}x, "
                f"rho_1={result['lag1_autocorr']:.2f}"
            )
            ax.set_title(title, fontsize=9)
            ax.set_ylabel("AL residual (mas)", fontsize=8)
            ax.set_xlabel("Time (years from start)", fontsize=8)
            ax.tick_params(labelsize=7)

        fig.suptitle(
            "Gaia DR4 Prerelease: Per-Source AL Residual Time Series\n"
            "(5-parameter astrometric model subtracted; pipeline validation fixture)",
            fontsize=12, y=1.01,
        )
        fig.tight_layout()
        fig_path = figures_dir / "step_011_residual_timeseries.png"
        fig.savefig(str(fig_path), dpi=150, bbox_inches="tight")
        plt.close(fig)
        print_status(f"Saved {fig_path}", "SUCCESS")

        # Plot 2: Excess noise ratio by group
        fig2, ax2 = plt.subplots(figsize=(10, 6))
        groups = sorted(results_df["source_group"].unique())
        for g_idx, group in enumerate(groups):
            grp = results_df[results_df["source_group"] == group]
            x_jitter = np.random.normal(g_idx, 0.05, size=len(grp))
            ax2.scatter(x_jitter, grp["excess_noise_ratio"], s=60, alpha=0.7, label=group, zorder=3)

        ax2.set_xticks(range(len(groups)))
        ax2.set_xticklabels(groups)
        ax2.set_ylabel("Excess noise ratio (sigma_res / sigma_quoted)", fontsize=11)
        ax2.set_xlabel("Source group", fontsize=11)
        ax2.set_title(
            "DR4 Prerelease: Residual Excess Noise by Source Group\n"
            "(5-parameter model; pipeline validation fixture)",
            fontsize=12,
        )
        ax2.axhline(1.0, color="red", linewidth=1, linestyle="--", label="Unity (no excess)")
        ax2.legend(fontsize=9)
        ax2.grid(True, alpha=0.3)
        fig2.tight_layout()
        fig2_path = figures_dir / "step_011_excess_noise_by_group.png"
        fig2.savefig(str(fig2_path), dpi=150, bbox_inches="tight")
        plt.close(fig2)
        print_status(f"Saved {fig2_path}", "SUCCESS")

        # Plot 3: Lag-1 autocorrelation distribution
        fig3, ax3 = plt.subplots(figsize=(10, 6))
        for g_idx, group in enumerate(groups):
            grp = results_df[results_df["source_group"] == group]
            x_jitter = np.random.normal(g_idx, 0.05, size=len(grp))
            ax3.scatter(x_jitter, grp["lag1_autocorr"], s=60, alpha=0.7, label=group, zorder=3)

        ax3.set_xticks(range(len(groups)))
        ax3.set_xticklabels(groups)
        ax3.set_ylabel("Lag-1 autocorrelation (rho_1)", fontsize=11)
        ax3.set_xlabel("Source group", fontsize=11)
        ax3.set_title(
            "DR4 Prerelease: Temporal Autocorrelation of AL Residuals\n"
            "(5-parameter model; pipeline validation fixture)",
            fontsize=12,
        )
        ax3.axhline(0, color="red", linewidth=1, linestyle="--", label="No correlation")
        ax3.legend(fontsize=9)
        ax3.grid(True, alpha=0.3)
        fig3.tight_layout()
        fig3_path = figures_dir / "step_011_autocorr_by_group.png"
        fig3.savefig(str(fig3_path), dpi=150, bbox_inches="tight")
        plt.close(fig3)
        print_status(f"Saved {fig3_path}", "SUCCESS")

    except Exception as e:
        print_status(f"Plot generation failed: {e}", "ERROR")
        import traceback
        traceback.print_exc()

    # Save JSON summary
    json_summary = {
        "data_source": "Gaia DR4 prerelease (12 sources, June 2026)",
        "n_sources_analyzed": len(results),
        "method": "5-parameter astrometric model fit (dra, ddec, parallax, pmra, pmdec) using scan geometry",
        "analysis": "AL residuals = observed - model; temporal autocorrelation; excess noise",
        "note": "Pipeline validation fixture. NOT scientifically representative.",
        "key_findings": {
            "median_excess_noise_ratio": float(results_df["excess_noise_ratio"].median()),
            "median_lag1_autocorr": float(results_df["lag1_autocorr"].median()),
            "median_durbin_watson": float(results_df["durbin_watson"].median()),
            "median_rms_residual_mas": float(results_df["rms_residual_mas"].median()),
            "median_chi2_reduced": float(results_df["chi2_reduced"].median()),
        },
        "group_summary": group_summary.to_dict(orient="records"),
    }
    json_path = outputs_dir / "step_011_residual_analysis_summary.json"
    with open(json_path, "w") as f:
        json.dump(json_summary, f, indent=2, default=str)
    print_status(f"JSON summary saved to {json_path}", "SUCCESS")

    print_status("Residual analysis complete.", "SUCCESS")
    return 0


if __name__ == "__main__":
    sys.exit(main())
