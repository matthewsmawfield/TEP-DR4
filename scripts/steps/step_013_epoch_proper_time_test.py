#!/usr/bin/env python3
"""
Step 013: Temporal-Shear Signature Test (epoch astrometry)

TEP predicts that the conformal scalar field A(phi) modulates matter
proper-time: dtau_tilde / dtau_g = A(phi) ~ 1 + beta_A * phi / M_Pl.
Because photon propagation is conformally invariant, a static A(phi)
leaves no imprint on per-transit astrometry; the operative epoch
observable is the Temporal Shear acting in the time domain.

For Gaia epoch astrometry, this produces two observable signatures:

1. TEMPORAL SHEAR (QUADRATIC DRIFT):
   The Sun's acceleration through the galactic scalar field produces a
   time-varying gradient d(phi)/dt that changes slowly over the observational
   baseline. This generates a quadratic position drift:
     Delta_theta_TEP(t) = (1/2) * Sigma_TEP * t^2
   where Sigma_TEP = d(ln A)/dt = (beta_A/M_Pl) * d(phi)/dt is the temporal
   shear amplitude. This is NOT captured by the 5-parameter linear PM model.

   The test: fit residual(t) = a + b*t + c*t^2 and test whether c is
   significantly non-zero. The quadratic coefficient c is directly related
   to the temporal shear: c ~ Sigma_TEP / 2.

2. SCREENING ENVIRONMENT COMPARISON:
   The scalar field is screened in deep potential wells. Sources in different
   environments experience different A(phi):
   - QSOs (cosmological distance): probe the unscreened cosmological field
   - Nearby stars (parallax ~1-10 mas): probe the solar-system screened regime
   - Under TEP, the unscreened environment should show LARGER temporal shear

   The test: compare the quadratic drift amplitude between source groups.
   A statistically significant difference between QSOs and nearby stars
   would be a TEP screening signal.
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

JD_REF_PM = 2455197.5
DEG_TO_RAD = np.pi / 180.0


def build_design_matrix(df):
    """Build the 5-parameter astrometric design matrix."""
    psi = df["scan_pos_angle"].values * DEG_TO_RAD
    cos_dec0 = np.cos(df["dec0"].values * DEG_TO_RAD)
    dt_years = (df["obs_time_jd"].values - JD_REF_PM) / 365.25
    pf_al = df["parallax_factor_al"].values
    cos_psi = np.cos(psi)
    sin_psi = np.sin(psi)
    return np.column_stack([
        sin_psi * cos_dec0, cos_psi, pf_al,
        sin_psi * cos_dec0 * dt_years, cos_psi * dt_years,
    ])


def compute_per_transit_residuals(df_src):
    """Compute per-transit AL residuals after 5-parameter model subtraction."""
    df_af = df_src[df_src["ccd_id"] != "SM"].copy()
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

    y = df_valid["centroid_pos_al_mas"].values
    errors = df_valid["centroid_pos_error_al_mas"].values
    A = build_design_matrix(df_valid)

    w = 1.0 / errors**2
    w = np.where(np.isfinite(w) & (w > 0), w, 0.0)
    w = np.clip(w, 0, 1e8)

    AtWA = (w[:, None] * A).T @ A
    AtWy = A.T @ (w * y)

    try:
        params = np.linalg.solve(AtWA, AtWy)
    except np.linalg.LinAlgError:
        params, *_ = np.linalg.lstsq(A, y, rcond=None)

    df_valid["residual"] = y - A @ params

    return df_valid.groupby("transit_id").agg(
        obs_time_jd=("obs_time_jd", "mean"),
        residual=("residual", "median"),
        residual_err=("centroid_pos_error_al_mas", "median"),
        n_ccds=("ccd_id", "count"),
    ).reset_index()


def fit_quadratic_drift(transit_resid):
    """
    Fit residual(t) = a + b*t + c*t^2 (weighted).
    Returns (a, b, c, c_err, c_significance, chi2_linear, chi2_quadratic).

    The quadratic coefficient c is the TEP temporal shear proxy:
      c ~ Sigma_TEP / 2, where Sigma_TEP = d(ln A)/dt
    """
    t = transit_resid["obs_time_jd"].values
    r = transit_resid["residual"].values
    e = transit_resid["residual_err"].values / np.sqrt(transit_resid["n_ccds"].values)

    # Convert to years from mean
    t_mean = np.mean(t)
    t_yr = (t - t_mean) / 365.25

    w = 1.0 / e**2
    w = np.where(np.isfinite(w) & (w > 0), w, 0.0)
    w = np.clip(w, 0, 1e8)

    if np.sum(w > 0) < 6:
        return None

    # Linear fit: r = a + b*t
    A_lin = np.column_stack([np.ones_like(t_yr), t_yr])
    AtWA_lin = (w[:, None] * A_lin).T @ A_lin
    AtWy_lin = A_lin.T @ (w * r)
    try:
        p_lin = np.linalg.solve(AtWA_lin, AtWy_lin)
    except np.linalg.LinAlgError:
        return None
    resid_lin = r - A_lin @ p_lin
    chi2_lin = np.sum(w * resid_lin**2)
    dof_lin = np.sum(w > 0) - 2

    # Quadratic fit: r = a + b*t + c*t^2
    A_quad = np.column_stack([np.ones_like(t_yr), t_yr, t_yr**2])
    AtWA_quad = (w[:, None] * A_quad).T @ A_quad
    AtWy_quad = A_quad.T @ (w * r)
    try:
        p_quad = np.linalg.solve(AtWA_quad, AtWy_quad)
    except np.linalg.LinAlgError:
        return None
    resid_quad = r - A_quad @ p_quad
    chi2_quad = np.sum(w * resid_quad**2)
    dof_quad = np.sum(w > 0) - 3

    # Quadratic coefficient and its uncertainty
    c = p_quad[2]
    cov_quad = np.linalg.inv(AtWA_quad)
    c_err = np.sqrt(cov_quad[2, 2]) if np.isfinite(cov_quad[2, 2]) else np.nan

    # Significance of quadratic term
    if c_err > 0 and np.isfinite(c_err):
        c_sigma = abs(c) / c_err
    else:
        c_sigma = np.nan

    # F-test: does the quadratic model significantly improve over linear?
    if dof_quad > 0 and dof_lin > 0 and chi2_lin > chi2_quad:
        delta_chi2 = chi2_lin - chi2_quad
        f_stat = (delta_chi2 / 1) / (chi2_quad / dof_quad)
        from scipy.stats import f as f_dist
        f_pval = 1.0 - f_dist.cdf(f_stat, 1, dof_quad)
    else:
        f_stat = np.nan
        f_pval = np.nan

    return {
        "a_mas": float(p_quad[0]),
        "b_mas_yr": float(p_quad[1]),
        "c_mas_yr2": float(c),
        "c_err_mas_yr2": float(c_err),
        "c_sigma": float(c_sigma),
        "chi2_linear": float(chi2_lin),
        "chi2_quadratic": float(chi2_quad),
        "dof_linear": int(dof_lin),
        "dof_quadratic": int(dof_quad),
        "f_statistic": float(f_stat) if np.isfinite(f_stat) else np.nan,
        "f_pvalue": float(f_pval) if np.isfinite(f_pval) else np.nan,
        "delta_chi2": float(chi2_lin - chi2_quad),
    }


def main():
    logger = TEPLogger("step_013")
    set_step_logger(logger)

    print_status("Step 013: Direct Proper-Time Signature Test", "TITLE")
    print_status("TEP prediction: quadratic drift in residuals from time-varying scalar field (temporal shear)", "INFO")
    print_status("Sigma_TEP = d(ln A)/dt = (beta_A/M_Pl) * d(phi)/dt", "INFO")

    processed_path = PROJECT_ROOT / "data" / "processed" / "dr4_prerelease_epoch_astrometry.parquet"
    outputs_dir = PROJECT_ROOT / "results" / "outputs"
    figures_dir = PROJECT_ROOT / "results" / "figures"

    if not processed_path.exists():
        print_status("Processed epoch data not found. Run step_010 first.", "ERROR")
        return 0

    df = pd.read_parquet(processed_path)
    print_status(f"Loaded {len(df)} CCD observations across {df['source_id'].nunique()} sources", "INFO")

    source_ids = sorted(df["source_id"].unique())

    # Compute per-transit residuals and fit quadratic drift for each source
    results = []
    print_status("", "INFO")
    print_status("=== Per-Source Quadratic Drift Fit (Temporal Shear Test) ===", "TITLE")

    for sid in source_ids:
        df_src = df[df["source_id"] == sid]
        group = df_src["source_group"].iloc[0]
        name = df_src["source_name"].iloc[0]

        tr = compute_per_transit_residuals(df_src)
        if tr is None or len(tr) < 10:
            continue

        qfit = fit_quadratic_drift(tr)
        if qfit is None:
            continue

        qfit["source_id"] = int(sid)
        qfit["source_group"] = group
        qfit["source_name"] = name
        results.append(qfit)

        name_str = f"({name})" if name else ""
        sig_str = f"{qfit['c_sigma']:.2f}sigma" if np.isfinite(qfit["c_sigma"]) else "N/A"
        f_str = f"F={qfit['f_statistic']:.2f} (p={qfit['f_pvalue']:.3f})" if np.isfinite(qfit["f_pvalue"]) else "F=N/A"
        print_status(
            f"  {sid} {name_str:25s} [{group:10s}]  "
            f"c={qfit['c_mas_yr2']:+.4f} +/- {qfit['c_err_mas_yr2']:.4f} mas/yr^2  "
            f"({sig_str})  "
            f"delta_chi2={qfit['delta_chi2']:.1f}  {f_str}",
            "INFO",
        )

    results_df = pd.DataFrame(results)
    results_df["source_id"] = results_df["source_id"].astype("int64")
    results_csv = outputs_dir / "step_013_quadratic_drift.csv"
    results_df.to_csv(results_csv, index=False)
    print_status(f"\nResults saved to {results_csv}", "SUCCESS")

    # === Screening environment comparison ===
    print_status("", "INFO")
    print_status("=== Screening Environment Comparison ===", "TITLE")
    print_status("TEP prediction: unscreened sources (QSOs) should show LARGER temporal shear", "INFO")
    print_status("than screened sources (nearby stars in the solar-system potential well).", "INFO")

    group_stats = results_df.groupby("source_group").agg(
        n_sources=("source_id", "count"),
        median_c=("c_mas_yr2", "median"),
        mean_c=("c_mas_yr2", "mean"),
        std_c=("c_mas_yr2", "std"),
        median_c_sigma=("c_sigma", "median"),
        median_delta_chi2=("delta_chi2", "median"),
        median_f_pvalue=("f_pvalue", "median"),
    ).reset_index()

    print_status("", "INFO")
    for _, row in group_stats.iterrows():
        print_status(
            f"  {row['source_group']:10s}: N={row['n_sources']}, "
            f"median c={row['median_c']:+.4f} mas/yr^2, "
            f"median |c/sigma|={row['median_c_sigma']:.2f}, "
            f"median delta_chi2={row['median_delta_chi2']:.1f}",
            "INFO",
        )

    group_csv = outputs_dir / "step_013_screening_comparison.csv"
    group_stats.to_csv(group_csv, index=False)
    print_status(f"Group comparison saved to {group_csv}", "SUCCESS")

    # === TEP temporal shear amplitude estimate ===
    print_status("", "INFO")
    print_status("=== TEP Temporal Shear Amplitude ===", "TITLE")

    # The quadratic coefficient c is related to the temporal shear:
    #   Delta_theta(t) ~ (1/2) * Sigma_TEP * t^2
    #   c ~ Sigma_TEP / 2
    # So Sigma_TEP ~ 2 * c
    #
    # For QSOs (cleanest test), the median |c| gives an upper bound on Sigma_TEP

    qso_results = results_df[results_df["source_group"] == "qso"]
    if len(qso_results) > 0:
        qso_c_values = qso_results["c_mas_yr2"].values
        sigma_tep_upper = 2.0 * np.median(np.abs(qso_c_values))
        sigma_tep_max = 2.0 * np.max(np.abs(qso_c_values))
        print_status(f"QSO-based temporal shear estimate:", "INFO")
        print_status(f"  Sigma_TEP (median) ~ {sigma_tep_upper:.4f} mas/yr", "INFO")
        print_status(f"  Sigma_TEP (max)    ~ {sigma_tep_max:.4f} mas/yr", "INFO")
        print_status(f"  Interpretation: this is an UPPER BOUND on the temporal shear", "INFO")
        print_status(f"  from a 3-source validation sample. Not a detection.", "INFO")
    else:
        sigma_tep_upper = np.nan
        sigma_tep_max = np.nan

    # === Diagnostic plots ===
    print_status("", "INFO")
    print_status("Generating diagnostic plots...", "PROCESS")

    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt

        # Plot 1: Quadratic drift by group
        fig, ax = plt.subplots(figsize=(10, 6))
        groups = sorted(results_df["source_group"].unique())
        for g_idx, group in enumerate(groups):
            grp = results_df[results_df["source_group"] == group]
            x_jitter = np.random.normal(g_idx, 0.05, size=len(grp))
            ax.scatter(x_jitter, grp["c_mas_yr2"], s=60, alpha=0.7, label=group, zorder=3)
            ax.errorbar(x_jitter, grp["c_mas_yr2"], yerr=grp["c_err_mas_yr2"],
                        fmt="none", alpha=0.5, color="gray")

        ax.set_xticks(range(len(groups)))
        ax.set_xticklabels(groups)
        ax.set_ylabel("Quadratic coefficient c (mas/yr^2)", fontsize=11)
        ax.set_xlabel("Source group", fontsize=11)
        ax.set_title("DR4 Prerelease: Temporal Shear (Quadratic Drift) by Source Group\n"
                     "TEP prediction: unscreened (QSO) > screened (nearby stars)", fontsize=11)
        ax.axhline(0, color="red", linewidth=1, linestyle="--", label="No drift")
        ax.legend(fontsize=9)
        ax.grid(True, alpha=0.3)
        fig.tight_layout()
        fig_path = figures_dir / "step_013_quadratic_drift_by_group.png"
        fig.savefig(str(fig_path), dpi=150, bbox_inches="tight")
        plt.close(fig)
        print_status(f"Saved {fig_path}", "SUCCESS")

        # Plot 2: QSO residual time series with quadratic fit
        qso_ids = [sid for sid in source_ids if df[df["source_id"] == sid]["source_group"].iloc[0] == "qso"]
        if len(qso_ids) >= 2:
            fig2, axes2 = plt.subplots(len(qso_ids), 1, figsize=(12, 3 * len(qso_ids)), sharex=True)
            if len(qso_ids) == 1:
                axes2 = [axes2]

            for idx, sid in enumerate(qso_ids):
                df_src = df[df["source_id"] == sid]
                tr = compute_per_transit_residuals(df_src)
                if tr is None:
                    continue
                t = (tr["obs_time_jd"].values - tr["obs_time_jd"].min()) / 365.25
                r = tr["residual"].values

                qfit = results_df[results_df["source_id"] == sid].iloc[0]
                t_fit = np.linspace(t.min(), t.max(), 100)
                t_fit_jd = t_fit * 365.25 + tr["obs_time_jd"].min()
                t_fit_yr_from_mean = (t_fit_jd - t_fit_jd.mean()) / 365.25
                r_fit = qfit["a_mas"] + qfit["b_mas_yr"] * t_fit_yr_from_mean + qfit["c_mas_yr2"] * t_fit_yr_from_mean**2

                axes2[idx].scatter(t, r, s=10, alpha=0.6, c="navy")
                axes2[idx].plot(t_fit, r_fit, "r-", linewidth=1.5, label=f"quadratic fit (c={qfit['c_mas_yr2']:+.3f} mas/yr^2)")
                axes2[idx].axhline(0, color="gray", linewidth=0.5, linestyle="--")
                axes2[idx].set_ylabel("AL residual (mas)", fontsize=9)
                axes2[idx].set_title(f"QSO {sid}", fontsize=9)
                axes2[idx].legend(fontsize=7)
                axes2[idx].grid(True, alpha=0.3)

            axes2[-1].set_xlabel("Time (years from start)", fontsize=10)
            fig2.suptitle("QSO AL Residuals with Quadratic Drift Fit (TEP Temporal Shear Test)\n"
                          "Pipeline validation fixture — 3 QSOs insufficient for detection", fontsize=11, y=1.02)
            fig2.tight_layout()
            fig2_path = figures_dir / "step_013_qso_quadratic_fit.png"
            fig2.savefig(str(fig2_path), dpi=150, bbox_inches="tight")
            plt.close(fig2)
            print_status(f"Saved {fig2_path}", "SUCCESS")

    except Exception as e:
        print_status(f"Plot generation failed: {e}", "ERROR")
        import traceback
        traceback.print_exc()

    # Save JSON summary
    json_summary = {
        "data_source": "Gaia DR4 prerelease (12 sources, June 2026)",
        "test": "Quadratic drift (temporal shear) in 5-parameter AL residuals",
        "tep_prediction": "Time-varying scalar field gradient produces quadratic position drift: c ~ Sigma_TEP / 2",
        "n_sources_analyzed": len(results),
        "qso_temporal_shear_upper_bound_mas_yr": float(sigma_tep_upper) if np.isfinite(sigma_tep_upper) else None,
        "qso_temporal_shear_max_mas_yr": float(sigma_tep_max) if np.isfinite(sigma_tep_max) else None,
        "screening_comparison": group_stats.to_dict(orient="records"),
        "note": "Pipeline validation fixture. 3 QSOs is insufficient for a detection. Full DR4 will provide ~10^6 QSOs for this test.",
        "key_findings": {
            "median_c_sigma_all": float(results_df["c_sigma"].median()),
            "median_delta_chi2": float(results_df["delta_chi2"].median()),
            "n_sources_c_gt_2sigma": int(np.sum(results_df["c_sigma"] > 2)),
        },
    }
    json_path = outputs_dir / "step_013_proper_time_test_summary.json"
    with open(json_path, "w") as f:
        json.dump(json_summary, f, indent=2, default=str)
    print_status(f"JSON summary saved to {json_path}", "SUCCESS")

    print_status("Proper-time signature test complete.", "SUCCESS")
    return 0


if __name__ == "__main__":
    sys.exit(main())
