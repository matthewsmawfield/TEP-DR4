#!/usr/bin/env python3
"""
Step 017: Gaia DR4 Exoplanet Candidates Ingestion

Ingests the complete live Gaia DR4 exoplanet candidate catalog
(`gaiadr4.gaia_exoplanet_candidates`, ~9,595 systems) joined with host-star
astrometry (`gaiadr4.gaia_source`), two-body orbital solutions
(`gaiadr4.nss_two_body_orbit`), and planetary transit parameters
(`gaiadr4.vari_planetary_transit`) via IVOA TAP.
"""

import io
import json
import sys
import time
import urllib.parse
import urllib.request
from pathlib import Path

import numpy as np
import pandas as pd

PROJECT_ROOT = Path(__file__).resolve().parent.parent.parent
sys.path.insert(0, str(PROJECT_ROOT))

from scripts.utils.logger import TEPLogger, set_step_logger, print_status

TAP_BASE = "https://gea.esac.esa.int/tap-server/tap"


def tap_sync_csv(query, retries=4, timeout=180):
    data = urllib.parse.urlencode({
        "REQUEST": "doQuery",
        "LANG": "ADQL",
        "FORMAT": "csv",
        "QUERY": query,
    }).encode("utf-8")
    last_err = None
    for attempt in range(1, retries + 1):
        try:
            req = urllib.request.Request(f"{TAP_BASE}/sync", data=data, headers={"User-Agent": "TEP-DR4/1.0"})
            with urllib.request.urlopen(req, timeout=timeout) as resp:
                raw = resp.read().decode("utf-8")
            return pd.read_csv(io.StringIO(raw))
        except Exception as exc:
            last_err = exc
            wait = 5 * attempt
            print_status(f"TAP sync attempt {attempt}/{retries} failed ({exc}); retrying in {wait}s", "WARNING")
            time.sleep(wait)
    raise RuntimeError(f"Gaia TAP sync query failed: {last_err}")


def main():
    log_dir = PROJECT_ROOT / "logs"
    log_dir.mkdir(parents=True, exist_ok=True)
    logger = TEPLogger("step_017", str(log_dir / "step_017_exoplanet_ingestion.log"))
    set_step_logger(logger)

    print_status("Step 017: Gaia DR4 Exoplanet Candidates Ingestion", "TITLE")

    proc_dir = PROJECT_ROOT / "data" / "processed"
    out_dir = PROJECT_ROOT / "results" / "outputs"
    proc_dir.mkdir(parents=True, exist_ok=True)
    out_dir.mkdir(parents=True, exist_ok=True)

    out_parquet = proc_dir / "gaia_dr4_exoplanet_candidates.parquet"

    if out_parquet.exists():
        df = pd.read_parquet(out_parquet)
        print_status(f"Loaded cached Gaia DR4 exoplanet catalog: {len(df):,} rows", "INFO")
    else:
        print_status("Querying gaiadr4.gaia_exoplanet_candidates + gaia_source + nss_two_body_orbit...", "PROCESS")
        q_exo = """
        SELECT
            e.source_id, e.gaia_confirmed_id, e.gaia_candidate_id,
            e.known_system, e.origin, e.solution_type,
            g.ra, g.dec, g.l, g.b, g.parallax, g.parallax_error,
            g.pmra, g.pmdec, g.phot_g_mean_mag, g.bp_rp, g.ruwe,
            g.astrometric_excess_noise, g.radial_velocity,
            o.solution_type AS nss_solution_type, o.period, o.period_error,
            o.eccentricity, o.eccentricity_error,
            o.gof AS goodness_of_fit, o.significance,
            o.tuwe, o.astrometric_jitter,
            t.transit_period, t.transit_depth, t.transit_duration, t.num_in_transit
        FROM gaiadr4.gaia_exoplanet_candidates AS e
        LEFT JOIN gaiadr4.gaia_source AS g
          ON e.source_id = g.source_id
        LEFT JOIN gaiadr4.nss_two_body_orbit AS o
          ON e.source_id = o.source_id
        LEFT JOIN gaiadr4.vari_planetary_transit AS t
          ON e.source_id = t.source_id
        """
        df = tap_sync_csv(q_exo, timeout=240)
        # Deduplicate keeping highest-significance orbital solution per source_id
        if "significance" in df.columns:
            df = df.sort_values("significance", ascending=False).drop_duplicates(subset=["source_id"], keep="first")
        else:
            df = df.drop_duplicates(subset=["source_id"], keep="first")
        df = df.reset_index(drop=True)

        # Compute heliocentric distance & Galactic vertical height |Z|
        plx = pd.to_numeric(df["parallax"], errors="coerce")
        dist_pc = np.where(plx > 0.0, 1000.0 / plx, np.nan)
        b_rad = np.deg2rad(pd.to_numeric(df["b"], errors="coerce"))
        l_rad = np.deg2rad(pd.to_numeric(df["l"], errors="coerce"))
        z_pc = dist_pc * np.sin(b_rad) + 20.8  # Solar offset Z_sun = 20.8 pc
        r_gc_kpc = np.sqrt((8.178 - (dist_pc / 1000.0) * np.cos(b_rad) * np.cos(l_rad)) ** 2
                           + ((dist_pc / 1000.0) * np.cos(b_rad) * np.sin(l_rad)) ** 2)
        df["dist_pc"] = dist_pc
        df["z_pc"] = z_pc
        df["abs_z_pc"] = np.abs(z_pc)
        df["r_gc_kpc"] = r_gc_kpc
        df.to_parquet(out_parquet, index=False)
        print_status(f"Saved {len(df):,} unique Gaia DR4 exoplanet hosts to {out_parquet}", "SUCCESS")

    # Counts are along-scan observations. They are not independent field transits.
    nobs_path = proc_dir / "gaia_dr4_exoplanet_nobs_cache.parquet"
    if not nobs_path.exists():
        ids = df.source_id.astype("int64").unique()
        pieces = []
        for i in range(0,len(ids),750):
            values = ",".join(map(str,ids[i:i+750]))
            pieces.append(tap_sync_csv("SELECT source_id, astrometric_n_good_obs_al "
                f"FROM gaiadr4.gaia_source WHERE source_id IN ({values})"))
        counts = pd.concat(pieces,ignore_index=True)
        if counts.source_id.duplicated().any() or not set(ids).issubset(counts.source_id):
            raise RuntimeError("Incomplete or duplicate Gaia observation counts")
        counts.to_parquet(nobs_path,index=False)

    sol_counts = df["solution_type"].value_counts().head(12).to_dict()
    summary = {
        "data_release": "Gaia DR4",
        "tables_queried": [
            "gaiadr4.gaia_exoplanet_candidates",
            "gaiadr4.gaia_source",
            "gaiadr4.nss_two_body_orbit",
            "gaiadr4.vari_planetary_transit",
        ],
        "n_unique_hosts": int(len(df)),
        "n_with_orbital_period": int(pd.to_numeric(df["period"], errors="coerce").notna().sum()),
        "n_with_transit_period": int(pd.to_numeric(df["transit_period"], errors="coerce").notna().sum()),
        "n_with_non_keplerian_accel_or_jerk": int(df["solution_type"].astype(str).str.contains("Acceleration|Jerk", case=False, na=False).sum()),
        "median_dist_pc": float(np.nanmedian(df["dist_pc"])),
        "median_abs_z_pc": float(np.nanmedian(df["abs_z_pc"])),
        "top_solution_types": {str(k): int(v) for k, v in sol_counts.items()},
    }
    summary_path = out_dir / "step_017_exoplanet_ingestion_summary.json"
    summary_path.write_text(json.dumps(summary, indent=2), encoding="utf-8")
    print_status(f"Exoplanet ingestion summary saved to {summary_path}", "SUCCESS")
    return 0


if __name__ == "__main__":
    sys.exit(main())
