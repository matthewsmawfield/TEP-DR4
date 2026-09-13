#!/usr/bin/env python3
"""
Step 010: DR4 Epoch Astrometry Time-Series Ingestion

Gaia DR4 publishes per-source epoch astrometry: position, parallax, and proper-motion
measurements at individual transit epochs spanning the observational baseline. This step
ingests those per-epoch time series, producing per-source position/parallax time series
that form the primary input for the temporal-shear analysis chain (Steps 011–014).

The conformal scalar field central to TEP predicts that matter-frame clock rates are
modulated by the local Temporal Shear, which manifests as a coherent, environment-dependent
residual structure in per-epoch astrometric residuals after the standard five-parameter
solution is subtracted. Epoch-level ingestion is therefore the essential prerequisite for
directly testing the proper-time modulation predicted by TEP.

This step supports two data sources:
  1. The Gaia DR4 prerelease (12 sources, June 2026) — used for pipeline validation
     and exploratory analysis. NOT scientifically representative.
  2. The full Gaia DR4 release (2 December 2026) — via Gaia Archive ADQL queries.

The prerelease data is in VOTable BINARY2 format, downloaded from the ESA FTP server.
The full release will be queried via ADQL against gaiadr4.astrometry_epoch.
"""

import sys
import os
import json
import zipfile
import urllib.request
from pathlib import Path

import numpy as np
import pandas as pd

PROJECT_ROOT = Path(__file__).resolve().parent.parent.parent
sys.path.insert(0, str(PROJECT_ROOT))

from scripts.utils.logger import TEPLogger, set_step_logger, print_status

# --- Constants ---

PRERELEASE_URL = (
    "https://anonftp.cosmos.esa.int/pub/GAIA_PUBLIC_DATA/Gaia_DR4/"
    "dr4-prerelease/gaia-dr4-prerelease-epoch-astrometry_2026-06-26.zip"
)
PRERELEASE_ZIP_NAME = "gaia-dr4-prerelease-epoch-astrometry_2026-06-26.zip"
PRERELEASE_XML_NAME = "GAIA_DR4_PRERELEASE_EPOCH_ASTROMETRY_RAW.xml"

# CCD labels for the 10 samples per transit (SM + AF1-AF9)
CCD_LABELS = ["SM", "AF1", "AF2", "AF3", "AF4", "AF5", "AF6", "AF7", "AF8", "AF9"]

# JD reference epoch for TCB time conversion
JD_REF = 2455197.5

# Source metadata from the official prerelease page
SOURCE_METADATA = {
    4181040337841125632: {"name": "HD 183633", "group": "parallax", "G": 9.0, "parallax_mas": 1.0},
    3926186255616949504: {"name": "", "group": "parallax", "G": 19.0, "parallax_mas": 1.0},
    435469040545191680: {"name": "", "group": "parallax", "G": 14.0, "parallax_mas": 1.0},
    1663617687609809280: {"name": "LSPM J1324+6124", "group": "magnitude", "G": 14.3, "parallax_mas": 10.1},
    2309425390592896: {"name": "", "group": "magnitude", "G": 14.0, "parallax_mas": 0.9},
    20694084440761600: {"name": "", "group": "magnitude", "G": 14.1, "parallax_mas": 4.9},
    2237987199365376: {"name": "", "group": "qso", "G": 19.8, "parallax_mas": 0.0},
    60730287810150016: {"name": "", "group": "qso", "G": 20.1, "parallax_mas": 0.0},
    10973744521070720: {"name": "", "group": "qso", "G": 19.9, "parallax_mas": 0.0},
    3937211745905473024: {"name": "HD 114762", "group": "orbit", "G": 7.2, "parallax_mas": 25.6},
    1457486023639239296: {"name": "Gaia-4", "group": "orbit", "G": 11.9, "parallax_mas": 13.6},
    4318465066420528000: {"name": "Gaia BH3", "group": "orbit", "G": 11.2, "parallax_mas": 2.0},
}


def download_prerelease(raw_dir):
    """Download and extract the DR4 prerelease zip file."""
    zip_path = raw_dir / PRERELEASE_ZIP_NAME
    xml_path = raw_dir / PRERELEASE_XML_NAME

    if xml_path.exists():
        print_status(f"Prerelease XML already exists at {xml_path}", "INFO")
        return xml_path

    if not zip_path.exists():
        print_status(f"Downloading DR4 prerelease from ESA FTP...", "PROCESS")
        try:
            urllib.request.urlretrieve(PRERELEASE_URL, str(zip_path))
            print_status(f"Downloaded {PRERELEASE_ZIP_NAME}", "SUCCESS")
        except Exception as e:
            print_status(f"Download failed: {e}", "ERROR")
            return None

    print_status("Extracting zip file...", "PROCESS")
    try:
        with zipfile.ZipFile(str(zip_path), "r") as zf:
            zf.extractall(str(raw_dir))
        print_status(f"Extracted {PRERELEASE_XML_NAME}", "SUCCESS")
    except Exception as e:
        print_status(f"Extraction failed: {e}", "ERROR")
        return None

    return xml_path


def parse_votable(xml_path):
    """Parse the VOTable BINARY2 format and flatten to per-CCD observations."""
    from astropy.io.votable import parse_single_table

    print_status("Parsing VOTable (BINARY2 format)...", "PROCESS")
    table = parse_single_table(str(xml_path)).to_table()
    print_status(f"Loaded {len(table)} transits across {len(np.unique(table['source_id']))} sources", "SUCCESS")

    rows = []
    for i in range(len(table)):
        base_row = {
            "solution_id": int(table["solution_id"][i]),
            "source_id": int(table["source_id"][i]),
            "transit_id": int(table["transit_id"][i]),
            "ra0": float(table["ra0"][i]),
            "dec0": float(table["dec0"][i]),
            "parallax_factor_al": float(table["parallax_factor_al"][i]),
            "parallax_factor_ac": float(table["parallax_factor_ac"][i]),
            "nu_eff_used_in_astrometry": float(table["nu_eff_used_in_astrometry"][i]),
            "g_mag": float(table["g_mag"][i]) if not np.ma.is_masked(table["g_mag"][i]) else np.nan,
            "agis_source_excess_noise": float(table["agis_source_excess_noise"][i]),
        }

        obs_times = np.array(table["obs_time_tcb"][i])
        scan_angles = np.array(table["scan_pos_angle"][i])
        centroid_al = np.array(table["centroid_pos_al"][i])
        centroid_ac = np.array(table["centroid_pos_ac"][i])
        centroid_err_al = np.array(table["centroid_pos_error_al"][i])
        ipd_err_al = np.array(table["ipd_error_al"][i])
        used_by_agis = np.array(table["used_by_agis_al"][i])

        for j in range(len(obs_times)):
            jd = JD_REF + float(obs_times[j]) / 1e9 / 86400.0

            def safe_float(arr, idx):
                if idx < len(arr) and not np.ma.is_masked(arr[idx]):
                    return float(arr[idx])
                return np.nan

            rows.append({
                **base_row,
                "ccd_id": CCD_LABELS[j] if j < len(CCD_LABELS) else f"CCD{j}",
                "ccd_index": j,
                "obs_time_jd": jd,
                "obs_time_tcb_ns": float(obs_times[j]),
                "scan_pos_angle": safe_float(scan_angles, j),
                "centroid_pos_al_mas": safe_float(centroid_al, j),
                "centroid_pos_ac_mas": safe_float(centroid_ac, j),
                "centroid_pos_error_al_mas": safe_float(centroid_err_al, j),
                "ipd_error_al_mas": safe_float(ipd_err_al, j),
                "used_by_agis": bool(used_by_agis[j]) if j < len(used_by_agis) and not np.ma.is_masked(used_by_agis[j]) else False,
            })

    df = pd.DataFrame(rows)

    # Add source metadata
    df["source_name"] = df["source_id"].map(lambda sid: SOURCE_METADATA.get(sid, {}).get("name", ""))
    df["source_group"] = df["source_id"].map(lambda sid: SOURCE_METADATA.get(sid, {}).get("group", ""))
    df["approx_G"] = df["source_id"].map(lambda sid: SOURCE_METADATA.get(sid, {}).get("G", np.nan))
    df["approx_parallax_mas"] = df["source_id"].map(lambda sid: SOURCE_METADATA.get(sid, {}).get("parallax_mas", np.nan))

    return df


def main():
    logger = TEPLogger("step_010")
    set_step_logger(logger)

    print_status("Step 010: DR4 Epoch Astrometry Time-Series Ingestion", "TITLE")

    raw_dir = PROJECT_ROOT / "data" / "raw" / "dr4_prerelease"
    processed_dir = PROJECT_ROOT / "data" / "processed"
    outputs_dir = PROJECT_ROOT / "results" / "outputs"

    raw_dir.mkdir(parents=True, exist_ok=True)
    processed_dir.mkdir(parents=True, exist_ok=True)
    outputs_dir.mkdir(parents=True, exist_ok=True)

    # Check if processed data already exists
    processed_path = processed_dir / "dr4_prerelease_epoch_astrometry.parquet"
    if processed_path.exists():
        print_status(f"Processed prerelease data already exists at {processed_path}", "INFO")
        df = pd.read_parquet(processed_path)
        print_status(f"Loaded {len(df)} CCD observations across {df['source_id'].nunique()} sources", "INFO")
    else:
        # Try full DR4 first
        dr4_available = False
        try:
            from astroquery.gaia import Gaia
            job = Gaia.launch_job("SELECT COUNT(*) AS n FROM gaiadr4.astrometry_epoch LIMIT 1")
            result = job.get_results()
            dr4_available = True
            print_status("Full Gaia DR4 archive accessible", "SUCCESS")
        except Exception:
            print_status("Full Gaia DR4 archive not yet accessible", "INFO")

        if dr4_available:
            # TODO: Full DR4 ingestion via ADQL (implemented when DR4 is released)
            print_status("Full DR4 ingestion not yet implemented — using prerelease for validation", "INFO")

        # Ingest prerelease data
        print_status("", "INFO")
        print_status("Ingesting DR4 prerelease (12 sources, June 2026)...", "PROCESS")
        print_status("NOTE: This is a pipeline validation fixture, NOT a scientifically representative sample.", "INFO")

        xml_path = download_prerelease(raw_dir)
        if xml_path is None:
            print_status("Prerelease ingestion failed. Exiting gracefully.", "INFO")
            return 0

        df = parse_votable(xml_path)

        # Save processed data
        df.to_parquet(processed_path, index=False)
        print_status(f"Saved {len(df)} CCD observations to {processed_path}", "SUCCESS")

    # Generate summary
    summary = df.groupby("source_id").agg(
        n_transits=("transit_id", "nunique"),
        n_observations=("ccd_id", "count"),
        n_used_by_agis=("used_by_agis", "sum"),
        jd_start=("obs_time_jd", "min"),
        jd_end=("obs_time_jd", "max"),
        ra0=("ra0", "first"),
        dec0=("dec0", "first"),
        median_g_mag=("g_mag", "median"),
        median_centroid_al=("centroid_pos_al_mas", "median"),
        median_error_al=("centroid_pos_error_al_mas", "median"),
    ).reset_index()
    summary["time_baseline_days"] = summary["jd_end"] - summary["jd_start"]
    summary["time_baseline_years"] = summary["time_baseline_days"] / 365.25
    summary["source_name"] = summary["source_id"].map(lambda sid: SOURCE_METADATA.get(sid, {}).get("name", ""))
    summary["source_group"] = summary["source_id"].map(lambda sid: SOURCE_METADATA.get(sid, {}).get("group", ""))

    summary_path = outputs_dir / "step_010_prerelease_summary.csv"
    summary.to_csv(summary_path, index=False)
    print_status(f"Summary saved to {summary_path}", "SUCCESS")

    # Print summary table
    print_status("", "INFO")
    print_status("=== DR4 Prerelease Epoch Astrometry Summary ===", "TITLE")
    for _, row in summary.iterrows():
        name = row["source_name"] if row["source_name"] else "(unnamed)"
        print_status(
            f"  {row['source_id']}  {name:20s}  {row['source_group']:10s}  "
            f"G={row['median_g_mag']:.1f}  {row['n_transits']:3d} transits  "
            f"{row['time_baseline_years']:.1f} yr  "
            f"σ_AL={row['median_error_al']:.3f} mas",
            "INFO",
        )

    # Save JSON summary for manuscript
    json_summary = {
        "data_source": "Gaia DR4 prerelease (June 2026)",
        "n_sources": int(df["source_id"].nunique()),
        "n_transits": int(df["transit_id"].nunique()),
        "n_ccd_observations": int(len(df)),
        "n_used_by_agis": int(df["used_by_agis"].sum()),
        "median_time_baseline_years": float(summary["time_baseline_years"].median()),
        "median_transits_per_source": float(summary["n_transits"].median()),
        "source_groups": {
            g: int(summary[summary["source_group"] == g].shape[0])
            for g in summary["source_group"].unique()
        },
        "provenance": {
            "url": PRERELEASE_URL,
            "release_date": "2026-06-26",
            "format": "VOTable BINARY2",
            "publisher": "ESA/Gaia/DPAC",
        },
        "note": "Pipeline validation fixture. NOT scientifically representative.",
    }
    json_path = outputs_dir / "step_010_epoch_ingestion_summary.json"
    with open(json_path, "w") as f:
        json.dump(json_summary, f, indent=2)
    print_status(f"JSON summary saved to {json_path}", "SUCCESS")

    print_status("Epoch astrometry ingestion complete.", "SUCCESS")
    return 0


if __name__ == "__main__":
    sys.exit(main())
