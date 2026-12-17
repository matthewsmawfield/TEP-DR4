#!/usr/bin/env python3
"""
Step 001: Sample Selection for TEP-DR4

Filters the ingested Gaia DR4 wide-binary validation catalogue to produce a
high-purity sample suitable for testing the screening transition.

Scientific Rationale:
The dominant false positive in wide-binary gravity tests is contamination from
unresolved hierarchical multiples and noise-rectified relative proper motions.
The selection implemented here is therefore deliberately stricter than a simple
parallax-quality cut: it requires DR4 single-star astrometric solutions, positional
continuity with the DR3 legacy pair identities, low RUWE, controlled image-parameter
multiplicity, photometric reliability, low chance-alignment probability, and a
separation range covering both the screened core and the unscreened tail.

Noise rectification is not handled by a hard distance cut. Because physical
separation, angular separation, and distance are degenerate, a fixed distance cut
would remove the wide-separation leverage of the wide-angle sample. Instead,
relative proper-motion covariance is carried forward and the separation-dependent
noise-to-orbital budget is applied in step_002 after masses and v_circ are known.
"""

import json
import os
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from astropy.table import Table

PROJECT_ROOT = Path(__file__).resolve().parent.parent.parent
sys.path.insert(0, str(PROJECT_ROOT))
from scripts.utils.logger import TEPLogger, set_step_logger, print_status

import warnings
from astropy.utils.exceptions import AstropyWarning


def select_sample():
    print_status("Initializing DR4 Sample Selection Pipeline", "TITLE")

    run_tag = os.environ.get("TEP_DR4_RUN_TAG", "")
    input_override = os.environ.get("TEP_DR4_INPUT_CATALOG", "")
    if input_override:
        raw_dr4_path = Path(input_override)
    else:
        stratified_candidates = [
            PROJECT_ROOT / "data" / "raw" / "gaia_dr4_raw_pairs_strat50k.parquet",
            PROJECT_ROOT / "data" / "processed" / "gaia_dr4_wide_binaries_strat50k.parquet",
        ]
        existing_stratified = [p for p in stratified_candidates if p.exists()]
        raw_dr4_path = (
            existing_stratified[0]
            if existing_stratified
            else PROJECT_ROOT / "data" / "raw" / "gaia_dr4_raw_pairs.parquet"
        )
    raw_fits_path = PROJECT_ROOT / "data" / "raw" / "all_columns_catalog.fits.gz"
    wb_fits_path = Path(os.environ.get("TEP_WB_ROOT", PROJECT_ROOT.parent / "TEP-WB")) / "data" / "raw" / "all_columns_catalog.fits.gz"
    processed_dir = PROJECT_ROOT / "data" / "processed"
    processed_dir.mkdir(parents=True, exist_ok=True)
    output_catalog = os.environ.get("TEP_DR4_CLEAN_OUTPUT", "clean_binary_sample.parquet")
    output_path = processed_dir / output_catalog

    ingestion_mode = "legacy_fallback"
    if raw_dr4_path.exists():
        print_status(f"Loading DR4 ingested catalog from {raw_dr4_path}...", "PROCESS")
        df = pd.read_parquet(raw_dr4_path)
        if "ingestion_channel" in df.columns:
            ingestion_mode = str(df["ingestion_channel"].iloc[0])
    elif raw_fits_path.exists():
        print_status(f"Loading raw catalog from {raw_fits_path}...", "PROCESS")
        with warnings.catch_warnings():
            warnings.simplefilter("ignore", category=AstropyWarning)
            t = Table.read(raw_fits_path)
        df = t.to_pandas()
    elif wb_fits_path.exists():
        print_status(f"Loading fallback baseline catalog from {wb_fits_path}...", "PROCESS")
        with warnings.catch_warnings():
            warnings.simplefilter("ignore", category=AstropyWarning)
            t = Table.read(wb_fits_path)
        df = t.to_pandas()
    else:
        print_status("Raw catalog not found. Run step_000 first.", "ERROR")
        sys.exit(1)

    print_status(f"Loaded {len(df):,} candidate pairs; ingestion mode: {ingestion_mode}", "INFO")
    if not run_tag and ingestion_mode.startswith("dr3_parent_candidates_stratified"):
        run_tag = "_strat"

    # Gaia fill-value cleanup applies to floating measurement columns only. Nullable
    # integer identifiers must not be passed through float conversions because
    # float64 cannot exactly represent all 64-bit Gaia source_id values.
    numeric_cols = [
        c for c in df.select_dtypes(include=[np.number]).columns
        if pd.api.types.is_float_dtype(df[c].dtype)
    ]
    for col in numeric_cols:
        df[col] = np.where(df[col] > 1e19, np.nan, df[col])
        df[col] = np.where(df[col] == 99.99999, np.nan, df[col])

    audit = {"initial_count": int(len(df)), "ingestion_mode": ingestion_mode}
    df_clean = df.copy()

    def record(label, before):
        after = len(df_clean)
        audit[label] = {"before": int(before), "after": int(after), "removed": int(before - after)}
        print_status(f"{label}: {after:,}/{before:,} remaining", "INFO")

    # 1. Complete DR4 component astrometry.
    if "has_finite_astrometry" in df_clean.columns:
        before = len(df_clean)
        df_clean = df_clean[df_clean["has_finite_astrometry"].fillna(False)].copy()
        record("Require finite astrometry for both DR4 components", before)

    # 2. Chance-alignment prior from the wide-angle candidate catalogue.
    if "R_chance_align" in df_clean.columns:
        default_rchance = "1.1" if ingestion_mode.startswith("dr3_parent_candidates_stratified") else "0.01"
        rchance_max = float(os.environ.get("TEP_DR4_RCHANCE_MAX", default_rchance))
        before = len(df_clean)
        df_clean = df_clean[df_clean["R_chance_align"] < rchance_max].copy()
        audit["rchance_max"] = rchance_max
        record(f"Chance-alignment probability < {100*rchance_max:.3g}%", before)

    # 3. Single-star DR4 astrometric origin. Non-single-star acceleration/orbit
    # solutions are physically interesting but are not a pure input to a test that
    # interprets instantaneous proper-motion differences as binary kinematics.
    if "astrometry_origin1" in df_clean.columns and "astrometry_origin2" in df_clean.columns:
        before = len(df_clean)
        origin_ok = (
            df_clean["astrometry_origin1"].eq("all_source_astrometry")
            & df_clean["astrometry_origin2"].eq("all_source_astrometry")
        )
        unreliable1 = df_clean.get("unreliable_astrometry1", pd.Series(False, index=df_clean.index)).fillna(False).astype(bool)
        unreliable2 = df_clean.get("unreliable_astrometry2", pd.Series(False, index=df_clean.index)).fillna(False).astype(bool)
        df_clean = df_clean[origin_ok & ~unreliable1 & ~unreliable2].copy()
        record("Require reliable all_source_astrometry solutions", before)

    # 4. Positional continuity after epoch propagation. This catches gross source-id
    # consolidation errors without imposing a narrow proper-motion agreement cut that
    # would remove genuine orbital motion.
    if "xm_pos_diff1_mas" in df_clean.columns and "xm_pos_diff2_mas" in df_clean.columns:
        before = len(df_clean)
        df_clean = df_clean[
            (df_clean["xm_pos_diff1_mas"] < 20.0)
            & (df_clean["xm_pos_diff2_mas"] < 20.0)
        ].copy()
        record("DR3/DR4 positional consistency < 20 mas", before)

    # 5. Parallax signal-to-noise.
    if "parallax_over_error1" not in df_clean.columns and "parallax1" in df_clean.columns:
        df_clean["parallax_over_error1"] = df_clean["parallax1"] / df_clean["parallax_error1"]
        df_clean["parallax_over_error2"] = df_clean["parallax2"] / df_clean["parallax_error2"]
    before = len(df_clean)
    df_clean = df_clean[
        (df_clean["parallax_over_error1"] > 20)
        & (df_clean["parallax_over_error2"] > 20)
    ].copy()
    record("Parallax S/N > 20 for both components", before)

    # 6. Basic proper-motion measurement quality. This is not the noise-floor cut;
    # it simply rejects pathological component astrometry.
    pm_snr1 = np.sqrt(df_clean["pmra1"] ** 2 + df_clean["pmdec1"] ** 2) / np.sqrt(
        df_clean["pmra_error1"] ** 2 + df_clean["pmdec_error1"] ** 2
    )
    pm_snr2 = np.sqrt(df_clean["pmra2"] ** 2 + df_clean["pmdec2"] ** 2) / np.sqrt(
        df_clean["pmra_error2"] ** 2 + df_clean["pmdec_error2"] ** 2
    )
    before = len(df_clean)
    df_clean = df_clean[(pm_snr1 > 10) & (pm_snr2 > 10)].copy()
    record("Component proper-motion S/N > 10", before)

    # 7. Triple suppression via RUWE/TUWE. In the direct DR4 sample this is the DR4
    # single-star RUWE; in nss validation data it may be TUWE.
    if "ruwe1" in df_clean.columns and "ruwe2" in df_clean.columns:
        before = len(df_clean)
        df_clean = df_clean[(df_clean["ruwe1"] < 1.2) & (df_clean["ruwe2"] < 1.2)].copy()
        record("RUWE < 1.2 for both components", before)

    # 8. Image-parameter determination multiplicity. Values are percentages in the
    # Gaia data model; <=2% is the standard high-purity non-blend cut.
    if "ipd_frac_multi_peak1" in df_clean.columns and "ipd_frac_multi_peak2" in df_clean.columns:
        before = len(df_clean)
        ipd1 = df_clean["ipd_frac_multi_peak1"].fillna(0.0)
        ipd2 = df_clean["ipd_frac_multi_peak2"].fillna(0.0)
        df_clean = df_clean[(ipd1 <= 2.0) & (ipd2 <= 2.0)].copy()
        record("ipd_frac_multi_peak <= 2% for both components", before)

    # 9. Photometric reliability and flux-excess control.
    before = len(df_clean)
    phot_ok = (
        df_clean["phot_g_mean_mag1"].notna()
        & df_clean["phot_g_mean_mag2"].notna()
        & df_clean["bp_rp1"].notna()
        & df_clean["bp_rp2"].notna()
    )
    if "phot_g_mean_flux_over_error1" in df_clean.columns:
        phot_ok &= (df_clean["phot_g_mean_flux_over_error1"] > 20) & (df_clean["phot_g_mean_flux_over_error2"] > 20)
    if "phot_bp_rp_excess_factor1" in df_clean.columns:
        ex1 = df_clean["phot_bp_rp_excess_factor1"]
        ex2 = df_clean["phot_bp_rp_excess_factor2"]
        c1 = df_clean["bp_rp1"].fillna(1.0)
        c2 = df_clean["bp_rp2"].fillna(1.0)
        lim1 = 1.3 + 0.06 * np.square(c1)
        lim2 = 1.3 + 0.06 * np.square(c2)
        phot_ok &= ex1.notna() & ex2.notna() & (ex1 < lim1) & (ex2 < lim2)
    df_clean = df_clean[phot_ok].copy()
    record("Photometric S/N and color/magnitude completeness", before)

    # 10. Separation domain. The analysis bins span 50-30,000 AU; the broader upper
    # retention boundary preserves an outer control tail for diagnostics.
    before = len(df_clean)
    df_clean = df_clean[(df_clean["sep_AU"] > 50) & (df_clean["sep_AU"] < 50000)].copy()
    record("Separation within 50-50,000 AU", before)

    audit["final_count"] = int(len(df_clean))
    audit["final_fraction"] = float(len(df_clean) / len(df)) if len(df) else np.nan
    if len(df_clean):
        audit["median_distance_pc"] = float(df_clean["distance_pc"].median()) if "distance_pc" in df_clean else np.nan
        audit["median_separation_au"] = float(df_clean["sep_AU"].median())
        audit["outer_count_gt_3000au"] = int((df_clean["sep_AU"] > 3000).sum())
        audit["outer_count_gt_10000au"] = int((df_clean["sep_AU"] > 10000).sum())

    try:
        df_clean.to_parquet(output_path, index=False)
        print_status(f"Saved clean sample to {output_path}", "SUCCESS")
    except Exception as e:
        print_status(f"Failed to save output: {e}", "ERROR")
        sys.exit(1)

    summary_path = PROJECT_ROOT / "results" / "outputs" / f"step_001_sample_selection_summary{run_tag}.json"
    summary_path.parent.mkdir(parents=True, exist_ok=True)
    with open(summary_path, "w") as f:
        json.dump(audit, f, indent=2)
    print_status(f"Selection audit saved to {summary_path}", "SUCCESS")


if __name__ == "__main__":
    log_dir = PROJECT_ROOT / "logs"
    log_dir.mkdir(parents=True, exist_ok=True)
    logger = TEPLogger("step_001", str(log_dir / "step_001_sample_selection.log"))
    set_step_logger(logger)

    select_sample()
