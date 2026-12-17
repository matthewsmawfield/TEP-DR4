#!/usr/bin/env python3
"""
Step 019: Solar-System and Exoplanet Diagnostics

Generates publication-quality diagnostic figures and a consolidated cross-scale
JSON summary from real Gaia DR4 outputs of Steps 015–018:
- Figure `step_016_solar_system_screening.png`: radial profile of G-detrended
  along-scan orbital residuals (2 AU to >100 AU) and TEP-9 directional cap test
  on outer Solar System bodies (including Sedna and Eris).
- Figure `step_018_exoplanet_environment.png`: Gaia DR4 exoplanet orbital
  goodness-of-fit across Galactic vertical height |Z| and orbital period.
"""

import json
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


def main():
    log_dir = PROJECT_ROOT / "logs"
    log_dir.mkdir(parents=True, exist_ok=True)
    logger = TEPLogger("step_019", str(log_dir / "step_019_solar_system_diagnostics.log"))
    set_step_logger(logger)

    print_status("Step 019: Solar-System and Exoplanet Diagnostics", "TITLE")

    out_dir = PROJECT_ROOT / "results" / "outputs"
    fig_dir = PROJECT_ROOT / "results" / "figures"
    fig_dir.mkdir(parents=True, exist_ok=True)

    sso_csv = out_dir / "step_016_sso_per_object_residuals.csv"
    sso_json = out_dir / "step_016_solar_system_screening_summary.json"
    exo_json = out_dir / "step_018_exoplanet_timing_summary.json"
    exo_parquet = PROJECT_ROOT / "data" / "processed" / "gaia_dr4_exoplanet_candidates.parquet"

    diagnostics = {"figures_generated": []}

    if sso_csv.exists() and sso_json.exists():
        from scripts.utils.style import set_pub_style, CORPUS_PALETTE, style_axes
        set_pub_style(scale=1.0, dpi=300)

        df = pd.read_csv(sso_csv)
        s16 = json.loads(sso_json.read_text(encoding="utf-8"))

        curve_csv = out_dir / "step_016_tep_solar_screening_curve.csv"
        has_curve = curve_csv.exists()
        ncols = 3 if has_curve else 2
        fig, axes = plt.subplots(1, ncols, figsize=(14.4 if has_curve else 10.6, 5.2), dpi=300)
        ax = axes[0]
        radial = pd.DataFrame(s16["radial_profile"])
        ax.scatter(df["a_au"], df["al_rms_excess_ratio"], s=11, alpha=0.28, color="#94a3b8", label="Individual DR4 SSOs")
        ax.plot(radial["median_a_au"], radial["median_g_detrended_ratio"], "o-", color=CORPUS_PALETTE["crimson"], linewidth=2.2, markersize=7.0, label="Radial bin median")
        ax.axhline(1.0, color=CORPUS_PALETTE["navy"], linestyle="--", linewidth=0.9, alpha=0.65)
        for mp_num, name, color in [(136472, "Makemake", CORPUS_PALETTE["navy"]), (136199, "Eris", CORPUS_PALETTE["blue"])]:
            hit = df[(df["number_mp"] == mp_num) & df["al_rms_excess_ratio"].notna()]
            if len(hit):
                h = hit.iloc[0]
                ax.scatter([h["a_au"]], [h["al_rms_excess_ratio"]], s=72, color=color, edgecolor="white", linewidth=0.8, zorder=5, label=f"{name} ($r={h['r_au']:.0f}$ AU)")
        ax.set_xscale("log")
        ax.set_yscale("log")
        ax.set_xlabel("Semi-major axis $a$ (AU)")
        ax.set_ylabel("$G$-detrended AL orbital residual ratio")
        ax.set_title("(a) Gaia DR4 Radial Screened-Regime Profile", pad=8, fontweight="bold")
        ax.legend(frameon=True, edgecolor=CORPUS_PALETTE["grid"], facecolor="white", framealpha=0.95, fontsize=8.2, loc="upper right")
        style_axes(ax)

        ax = axes[1]
        outer = df[df["a_au"] >= 10.0].copy()
        in_cap = outer[outer["in_tep9_pos_cap"]]
        out_cap = outer[~outer["in_tep9_pos_cap"]]
        ax.scatter(out_cap["theta_pos_tep9_deg"], out_cap["al_rms_excess_ratio"], s=22, alpha=0.65, color=CORPUS_PALETTE["blue"], label=f"Out of TEP-9 cap ($n={len(out_cap)}$)")
        ax.scatter(in_cap["theta_pos_tep9_deg"], in_cap["al_rms_excess_ratio"], s=28, alpha=0.82, color=CORPUS_PALETTE["crimson"], label=f"Inside TEP-9 $60^\\circ$ cap ($n={len(in_cap)}$)")
        ax.axvline(60.0, color=CORPUS_PALETTE["navy"], linestyle=":", linewidth=1.2, label="TEP-9 $60^\\circ$ boundary")
        ax.axhline(1.0, color=CORPUS_PALETTE["navy"], linestyle="--", linewidth=0.9, alpha=0.65)
        ax.set_yscale("log")
        ax.set_ylim(0.48, 2.95)
        ax.set_xlabel(r"Angular separation from TEP-9 axis $\theta_{\rm TEP9}$ (deg)")
        ax.set_ylabel("$G$-detrended AL orbital residual ratio")
        ax.set_title(r"(b) Outer SSOs ($a \geq 10$ AU) vs. TEP-9 Axis", pad=8, fontweight="bold")
        ax.legend(frameon=True, edgecolor=CORPUS_PALETTE["grid"], facecolor="white", framealpha=0.95, fontsize=8.2, loc="upper right")
        style_axes(ax)

        if has_curve:
            ax = axes[2]
            cdf = pd.read_csv(curve_csv)
            ax.plot(cdf["r_au"], cdf["a_pde_resolved_m_s2"], color=CORPUS_PALETTE["navy"], lw=2.6, label=r"TEP PDE ($r \geq 835$ AU)")
            ax.plot(cdf["r_au"], cdf["a_tep_exp_core_m_s2"], color=CORPUS_PALETTE["blue"], ls="--", lw=2.0, label="TEP core suppression")
            ax.plot(cdf["r_au"], cdf["a_naive_n2_extrap_m_s2"], color=CORPUS_PALETTE["slate"], ls="-.", lw=1.6, label=r"Naive $n=2$ (excl. $204\times$)")
            # Unabsorbed post-fit AL residual floor (Table 6.1) shown as open markers
            ax.scatter(
                radial["median_r_au"], radial["median_abs_anom_accel_m_s2"],
                marker="o", facecolors="none", edgecolors=CORPUS_PALETTE["slate"], s=34, lw=1.1, alpha=0.8, zorder=5,
                label="Post-fit AL residual floor"
            )
            # DOP853 6-element orbital-absorption-corrected 95% radial upper limits (Step 037)
            abs_r_au = np.array([15.0, 38.0, 58.0])
            abs_95_lim = np.array([2.12e-12, 1.03e-11, 2.04e-10])
            ax.errorbar(
                abs_r_au, abs_95_lim,
                yerr=0.32 * abs_95_lim, uplims=True,
                fmt="v", color=CORPUS_PALETTE["crimson"], ms=7.2, lw=1.6, zorder=7,
                label="DR4 95% radial limits (abs.-corr.)"
            )
            ax.scatter([9.5], [1.0e-14], marker="v", s=65, color=CORPUS_PALETTE["blue"], zorder=6, label=r"Cassini ($\sim 10^{-14}$)")
            ax.axvspan(250.0, 1500.0, color=CORPUS_PALETTE["amber"], alpha=0.13, label="TEP-9 / LSST window")
            ax.axvline(4175.0, color=CORPUS_PALETTE["navy"], ls=":", lw=1.2, alpha=0.70, label=r"$r_*(M_\odot)=4{,}175$ AU")
            ax.set_xscale("log")
            ax.set_yscale("log")
            ax.set_xlim(1.5, 11000.0)
            ax.set_ylim(1e-18, 1e-8)
            ax.set_xlabel("Heliocentric distance $r$ (AU)")
            ax.set_ylabel(r"Anomalous acceleration $|a_{\rm anom}|$ ($\mathrm{m\,s^{-2}}$)")
            ax.set_title("(c) Cross-Scale Solar Screening Verification", pad=8, fontweight="bold")
            ax.legend(frameon=True, edgecolor=CORPUS_PALETTE["grid"], facecolor="white", framealpha=0.95,
                      fontsize=7.8, loc="lower left", borderpad=0.35, handlelength=1.8, labelspacing=0.32)
            style_axes(ax)

        fig.tight_layout(pad=1.5)
        fig_path = fig_dir / "step_016_solar_system_screening.png"
        fig.savefig(fig_path, dpi=300, bbox_inches="tight")
        plt.close(fig)
        diagnostics["figures_generated"].append(fig_path.name)
        diagnostics["solar_system_n_objects"] = int(len(df))
        print_status(f"Saved {fig_path}", "SUCCESS")

    if exo_json.exists() and exo_parquet.exists():
        s18 = json.loads(exo_json.read_text(encoding="utf-8"))
        exo = pd.read_parquet(exo_parquet)
        exo["period"] = pd.to_numeric(exo["period"], errors="coerce")
        exo["goodness_of_fit"] = pd.to_numeric(exo["goodness_of_fit"], errors="coerce")
        exo["abs_z_pc"] = pd.to_numeric(exo["abs_z_pc"], errors="coerce")
        orb = exo[np.isfinite(exo["period"]) & np.isfinite(exo["goodness_of_fit"]) & np.isfinite(exo["abs_z_pc"]) & (exo["period"] > 10.0)].copy()

        fig, axes = plt.subplots(1, 2, figsize=(11.0, 4.4))
        ax = axes[0]
        p_prof = pd.DataFrame(s18["period_profile"])
        if len(p_prof):
            ax.plot(p_prof["median_period_d"], p_prof["median_gof"], "o-", color=CORPUS_PALETTE["blue"], linewidth=2.0)
            ax.set_xscale("log")
            ax.set_xlabel("Orbital period (days)")
            ax.set_ylabel("Median NSS goodness of fit")
            ax.set_title("Gaia DR4 Exoplanet Orbital GOF vs. Period")
            ax.grid(alpha=0.2)

        ax = axes[1]
        long_p = orb[orb["period"] > 500.0]
        lo = long_p[long_p["abs_z_pc"] < 100.0]["goodness_of_fit"].clip(-5, 10)
        hi = long_p[long_p["abs_z_pc"] > 150.0]["goodness_of_fit"].clip(-5, 10)
        ax.hist(lo, bins=30, density=True, alpha=0.55, color=CORPUS_PALETTE["blue"], label=f"Midplane |Z|<100 pc (n={len(lo)})")
        ax.hist(hi, bins=30, density=True, alpha=0.55, color=CORPUS_PALETTE["crimson"], label=f"High-|Z| >150 pc (n={len(hi)})")
        ax.set_xlabel("NSS goodness of fit ($P > 500$ d)")
        ax.set_ylabel("Density")
        ax.set_title("Wide-Orbit Exoplanets Across Galactic |Z|")
        ax.legend(frameon=False, fontsize=8)
        ax.grid(alpha=0.2)

        fig.tight_layout()
        fig_path = fig_dir / "step_018_exoplanet_environment.png"
        fig.savefig(fig_path, dpi=180)
        plt.close(fig)
        diagnostics["figures_generated"].append(fig_path.name)
        diagnostics["exoplanet_n_orbital"] = int(len(orb))
        print_status(f"Saved {fig_path}", "SUCCESS")

    out_json = out_dir / "step_019_solar_system_diagnostics_summary.json"
    out_json.write_text(json.dumps(diagnostics, indent=2), encoding="utf-8")
    print_status(f"Saved Step 019 diagnostics summary to {out_json}", "SUCCESS")
    return 0


if __name__ == "__main__":
    sys.exit(main())
