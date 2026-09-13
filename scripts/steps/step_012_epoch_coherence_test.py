#!/usr/bin/env python3
"""
Step 012: Cross-Source Coherence Test for Temporal Shear Signatures

Under TEP, the conformal scalar field A(phi) modulates matter proper-time:
  dtau_tilde / dtau_g = A(phi) ~ 1 + beta_A * phi / M_Pl

The Sun's motion through the galactic scalar field produces a time-varying
scalar field gradient at the observer's location. This generates a global
temporal shear signal: a coherent, time-correlated residual structure that
is present in ALL sources simultaneously, regardless of their sky position
or individual proper motion.

The key discriminating prediction: if the residual structure is caused by a
global temporal shear (TEP), then residuals from sources at DIFFERENT sky
positions should be temporally CORRELATED. If the residual structure is
purely instrumental or source-specific, there should be NO cross-source
correlation.

QSOs provide the cleanest test: they are at cosmological distance, have
zero parallax, zero proper motion, and are at different sky positions. Any
coherent temporal structure in QSO residuals is either:
  (a) a global instrumental systematic, or
  (b) a global astrophysical signal — including TEP temporal shear.

This step tests for cross-source coherence by computing pairwise
cross-correlations of per-transit residual time series.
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

    A = np.column_stack([
        sin_psi * cos_dec0,
        cos_psi,
        pf_al,
        sin_psi * cos_dec0 * dt_years,
        cos_psi * dt_years,
    ])
    return A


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

    residuals = y - A @ params
    df_valid["residual"] = residuals

    transit_resid = df_valid.groupby("transit_id").agg(
        obs_time_jd=("obs_time_jd", "mean"),
        residual=("residual", "median"),
        n_ccds=("ccd_id", "count"),
    ).reset_index()

    return transit_resid


def interpolate_to_common_grid(time_series_list, n_points=50):
    """
    Interpolate per-transit residual time series onto a common time grid.
    Returns (common_times, interpolated_residuals).
    """
    all_times = np.concatenate([ts["obs_time_jd"].values for ts in time_series_list])
    t_min = np.percentile(all_times, 5)
    t_max = np.percentile(all_times, 95)
    common_times = np.linspace(t_min, t_max, n_points)

    interpolated = []
    for ts in time_series_list:
        t = ts["obs_time_jd"].values
        r = ts["residual"].values
        if len(t) < 3:
            interpolated.append(np.full(n_points, np.nan))
            continue
        r_interp = np.interp(common_times, t, r, left=np.nan, right=np.nan)
        interpolated.append(r_interp)

    return common_times, np.array(interpolated)


def main():
    logger = TEPLogger("step_012")
    set_step_logger(logger)

    print_status("Step 012: Cross-Source Coherence Test for Temporal Shear", "TITLE")
    print_status("TEP prediction: global temporal shear produces correlated residuals across sources", "INFO")

    processed_path = PROJECT_ROOT / "data" / "processed" / "dr4_prerelease_epoch_astrometry.parquet"
    outputs_dir = PROJECT_ROOT / "results" / "outputs"
    figures_dir = PROJECT_ROOT / "results" / "figures"

    if not processed_path.exists():
        print_status(f"Processed epoch data not found. Run step_010 first.", "ERROR")
        return 0

    df = pd.read_parquet(processed_path)
    print_status(f"Loaded {len(df)} CCD observations across {df['source_id'].nunique()} sources", "INFO")

    # Compute per-transit residuals for all sources
    source_ids = sorted(df["source_id"].unique())
    transit_residuals = {}
    source_groups = {}
    source_names = {}

    for sid in source_ids:
        df_src = df[df["source_id"] == sid]
        tr = compute_per_transit_residuals(df_src)
        if tr is not None and len(tr) >= 10:
            transit_residuals[sid] = tr
            source_groups[sid] = df_src["source_group"].iloc[0]
            source_names[sid] = df_src["source_name"].iloc[0] or str(sid)

    print_status(f"Computed per-transit residuals for {len(transit_residuals)} sources", "INFO")

    # === Test 1: QSO cross-correlation (cleanest TEP test) ===
    print_status("", "INFO")
    print_status("=== Test 1: QSO Cross-Correlation (Global Temporal Shear) ===", "TITLE")

    qso_ids = [sid for sid in source_ids if source_groups.get(sid) == "qso"]
    qso_series = [transit_residuals[sid] for sid in qso_ids if sid in transit_residuals]

    print_status(f"QSO sources: {len(qso_series)}", "INFO")

    if len(qso_series) >= 2:
        # Interpolate onto common grid
        common_times, qso_interp = interpolate_to_common_grid(qso_series, n_points=50)
        t_years = (common_times - common_times[0]) / 365.25

        # Compute pairwise cross-correlations
        print_status("Pairwise QSO residual cross-correlations:", "INFO")
        cross_corrs = []
        for i in range(len(qso_interp)):
            for j in range(i + 1, len(qso_interp)):
                ri = qso_interp[i]
                rj = qso_interp[j]
                mask = np.isfinite(ri) & np.isfinite(rj)
                if np.sum(mask) >= 10:
                    r, p = stats.pearsonr(ri[mask], rj[mask])
                    cross_corrs.append(r)
                    print_status(
                        f"  {qso_ids[i]} vs {qso_ids[j]}: r={r:.3f}, p={p:.3f}, N={np.sum(mask)}",
                        "INFO",
                    )

        if cross_corrs:
            median_cross_corr = np.median(cross_corrs)
            mean_cross_corr = np.mean(cross_corrs)
            print_status(f"Median cross-correlation: {median_cross_corr:.3f}", "INFO")
            print_status(f"Mean cross-correlation: {mean_cross_corr:.3f}", "INFO")

            # TEP interpretation
            if median_cross_corr > 0.3:
                print_status("COHERENT SIGNAL DETECTED: QSO residuals show positive cross-correlation.", "TITLE")
                print_status("This is consistent with a global temporal shear (TEP prediction).", "INFO")
                coherence_result = "coherent_signal"
            elif median_cross_corr < -0.3:
                print_status("ANTI-CORRELATED: unlikely TEP; investigate systematics.", "INFO")
                coherence_result = "anti_correlated"
            else:
                print_status("No significant cross-source coherence in QSO residuals.", "INFO")
                print_status("Consistent with null hypothesis at this sample size.", "INFO")
                print_status("Note: 3 QSOs is insufficient for a definitive coherence test.", "INFO")
                print_status("Full DR4 will provide ~10^6 QSOs for this test.", "INFO")
                coherence_result = "null"
        else:
            median_cross_corr = np.nan
            coherence_result = "insufficient"
    else:
        median_cross_corr = np.nan
        coherence_result = "insufficient"

    # === Test 2: All-source coherence matrix ===
    print_status("", "INFO")
    print_status("=== Test 2: All-Source Coherence Matrix ===", "TITLE")

    all_series = [transit_residuals[sid] for sid in sorted(transit_residuals.keys())]
    all_ids = sorted(transit_residuals.keys())

    if len(all_series) >= 2:
        common_times_all, all_interp = interpolate_to_common_grid(all_series, n_points=50)

        # Compute full correlation matrix
        n_sources = len(all_interp)
        corr_matrix = np.full((n_sources, n_sources), np.nan)
        for i in range(n_sources):
            for j in range(n_sources):
                ri = all_interp[i]
                rj = all_interp[j]
                mask = np.isfinite(ri) & np.isfinite(rj)
                if np.sum(mask) >= 10 and np.std(ri[mask]) > 0 and np.std(rj[mask]) > 0:
                    corr_matrix[i, j] = np.corrcoef(ri[mask], rj[mask])[0, 1]

        # Off-diagonal statistics
        off_diag = corr_matrix[~np.eye(n_sources, dtype=bool)]
        off_diag = off_diag[np.isfinite(off_diag)]
        print_status(f"Off-diagonal correlations: N={len(off_diag)}", "INFO")
        print_status(f"  Median: {np.median(off_diag):.3f}", "INFO")
        print_status(f"  Mean: {np.mean(off_diag):.3f}", "INFO")
        print_status(f"  Fraction |r| > 0.3: {np.mean(np.abs(off_diag) > 0.3):.2f}", "INFO")

        # Generate coherence matrix plot
        try:
            import matplotlib
            matplotlib.use("Agg")
            import matplotlib.pyplot as plt

            fig, ax = plt.subplots(figsize=(10, 8))
            labels = [source_names.get(sid, str(sid))[:15] for sid in all_ids]
            im = ax.imshow(corr_matrix, cmap="RdBu_r", vmin=-1, vmax=1, aspect="auto")
            ax.set_xticks(range(n_sources))
            ax.set_yticks(range(n_sources))
            ax.set_xticklabels(labels, rotation=45, ha="right", fontsize=7)
            ax.set_yticklabels(labels, fontsize=7)
            ax.set_title("DR4 Prerelease: Cross-Source Residual Coherence Matrix\n(5-parameter model residuals; pipeline validation fixture)", fontsize=11)
            plt.colorbar(im, ax=ax, label="Pearson r")
            fig.tight_layout()
            fig_path = figures_dir / "step_012_coherence_matrix.png"
            fig.savefig(str(fig_path), dpi=150, bbox_inches="tight")
            plt.close(fig)
            print_status(f"Saved {fig_path}", "SUCCESS")

            # Plot QSO residual time series overlaid
            if len(qso_series) >= 2:
                fig2, ax2 = plt.subplots(figsize=(12, 6))
                colors = ["navy", "crimson", "darkgreen"]
                for i, sid in enumerate(qso_ids):
                    if sid in transit_residuals:
                        tr = transit_residuals[sid]
                        t = (tr["obs_time_jd"].values - tr["obs_time_jd"].min()) / 365.25
                        r = tr["residual"].values
                        ax2.scatter(t, r, s=10, alpha=0.6, c=colors[i % len(colors)],
                                    label=f"{sid} [{source_groups[sid]}]")
                ax2.axhline(0, color="red", linewidth=0.8, linestyle="--")
                ax2.set_xlabel("Time (years from start)", fontsize=11)
                ax2.set_ylabel("AL residual (mas)", fontsize=11)
                ax2.set_title("QSO AL Residual Time Series (5-parameter model subtracted)\nTEP coherence test: correlated residuals imply global temporal shear", fontsize=11)
                ax2.legend(fontsize=8)
                ax2.grid(True, alpha=0.3)
                fig2.tight_layout()
                fig2_path = figures_dir / "step_012_qso_residuals_overlay.png"
                fig2.savefig(str(fig2_path), dpi=150, bbox_inches="tight")
                plt.close(fig2)
                print_status(f"Saved {fig2_path}", "SUCCESS")

        except Exception as e:
            print_status(f"Plot generation failed: {e}", "ERROR")

    # Save JSON summary
    json_summary = {
        "data_source": "Gaia DR4 prerelease (12 sources, June 2026)",
        "test": "Cross-source coherence of 5-parameter AL residuals",
        "tep_prediction": "Global temporal shear produces correlated residuals across sources at different sky positions",
        "n_qso_sources": len(qso_series),
        "median_qso_cross_correlation": float(median_cross_corr) if np.isfinite(median_cross_corr) else None,
        "coherence_result": coherence_result,
        "note": "Pipeline validation fixture. 3 QSOs is insufficient for a definitive coherence test. Full DR4 will provide ~10^6 QSOs.",
        "off_diagonal_stats": {
            "median": float(np.median(off_diag)) if len(off_diag) > 0 else None,
            "mean": float(np.mean(off_diag)) if len(off_diag) > 0 else None,
            "fraction_abs_gt_0p3": float(np.mean(np.abs(off_diag) > 0.3)) if len(off_diag) > 0 else None,
        } if len(off_diag) > 0 else {},
    }
    json_path = outputs_dir / "step_012_coherence_test_summary.json"
    with open(json_path, "w") as f:
        json.dump(json_summary, f, indent=2, default=str)
    print_status(f"JSON summary saved to {json_path}", "SUCCESS")

    print_status("Coherence test complete.", "SUCCESS")
    return 0


if __name__ == "__main__":
    sys.exit(main())
