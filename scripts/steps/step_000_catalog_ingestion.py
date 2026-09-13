#!/usr/bin/env python3
"""
Step 000: Gaia DR4 Catalog Ingestion for TEP-DR4

Queries the Gaia Archive via ADQL to retrieve the DR4 wide-binary catalogue.
This replaces the El-Badry et al. (2021) DR3 catalog download used in TEP-WB (Paper 13)
with a direct DR4 query, leveraging the expanded 66-month observation baseline and
improved astrometry.

Scientific Context:
Gaia DR4 provides astrometry for approximately 2.8 billion sources with epoch-level
time series, a nearly twofold increase in the observation baseline relative to DR3.
The wide-binary catalogue is constructed from DR4 source parameters using probabilistic
binding criteria, with DR4 radial velocities enabling three-dimensional velocity
deprojection that was unavailable in the DR3 integrated parameters.

The conformal scalar field of TEP modulates matter proper time as dτ/dt ≈ A(φ).
In the weak-field regime probed by wide binaries (a ≲ 10⁻¹⁰ m/s²), the DR3 analysis
(TEP-WB, Paper 13) identified a screening transition at R_s = 2,646 ± 182 AU. DR4's
expanded volume and improved astrometry enable a sharper test of this transition and
its environmental ordering.

Note: Gaia DR4 full release is scheduled for 2 December 2026. Until DR4 data is
available, this step exits gracefully with a clear status message. The ADQL query
templates below are prepared against the draft DR4 data model.
"""

import sys
from pathlib import Path

import numpy as np

PROJECT_ROOT = Path(__file__).resolve().parent.parent.parent
sys.path.insert(0, str(PROJECT_ROOT))

from scripts.utils.logger import TEPLogger, set_step_logger, print_status


# --- ADQL Query Templates (prepared against draft DR4 data model) ---

# Wide-binary candidate query: pairs with consistent parallax and proper motion.
# The query will be executed against the Gaia DR4 archive when data is available.
WIDE_BINARY_ADQL = """
SELECT
    s1.source_id AS source_id_1,
    s2.source_id AS source_id_2,
    s1.ra AS ra_1, s1.dec AS dec_1,
    s2.ra AS ra_2, s2.dec AS dec_2,
    s1.parallax AS parallax_1, s1.parallax_error AS parallax_error_1,
    s2.parallax AS parallax_2, s2.parallax_error AS parallax_error_2,
    s1.pmra AS pmra_1, s1.pmdec AS pmdec_1,
    s2.pmra AS pmra_2, s2.pmdec AS pmdec_2,
    s1.pmra_error AS pmra_error_1, s1.pmdec_error AS pmdec_error_1,
    s2.pmra_error AS pmra_error_2, s2.pmdec_error AS pmdec_error_2,
    s1.radial_velocity AS rv_1, s1.radial_velocity_error AS rv_error_1,
    s2.radial_velocity AS rv_2, s2.radial_velocity_error AS rv_error_2,
    s1.phot_g_mean_mag AS g_mag_1, s2.phot_g_mean_mag AS g_mag_2,
    s1.bp_rp AS bp_rp_1, s2.bp_rp AS bp_rp_2,
    s1.ruwe AS ruwe_1, s2.ruwe AS ruwe_2,
    s1.non_single_star AS nss_1, s2.non_single_star AS nss_2
FROM gaiadr4.gaia_source AS s1
JOIN gaiadr4.gaia_source AS s2
  ON s1.source_id < s2.source_id
  AND DISTANCE(
        POINT(s1.ra, s1.dec),
        POINT(s2.ra, s2.dec)
      ) < 1.0  -- degrees, initial angular separation cut
WHERE s1.parallax > 0.1
  AND s2.parallax > 0.1
  AND s1.parallax_over_error > 5.0
  AND s2.parallax_over_error > 5.0
  AND s1.ruwe < 1.4
  AND s2.ruwe < 1.4
  AND ABS(s1.parallax - s2.parallax) < 0.1 * s1.parallax
  AND SQRT(POWER(s1.pmra - s2.pmra, 2) + POWER(s1.pmdec - s2.pmdec, 2)) < 10.0
"""

# Epoch astrometry query template (for step_010)
EPOCH_ASTROMETRY_ADQL = """
SELECT
    source_id, transit_id, observation_time,
    ra, dec, parallax_factor,
    ra_error, dec_error,
    visibility_flag, used_in_primary_solution
FROM gaiadr4.astrometry_epoch
WHERE source_id IN ({source_ids})
ORDER BY source_id, observation_time
"""


def check_dr4_availability():
    """Check whether Gaia DR4 data is accessible from the Gaia Archive."""
    try:
        from astroquery.gaia import Gaia
        # Attempt a trivial query against gaiadr4 schema
        job = Gaia.launch_job("SELECT COUNT(*) AS n FROM gaiadr4.gaia_source LIMIT 1")
        result = job.get_results()
        n_sources = int(result["n"][0])
        print_status(f"Gaia DR4 archive accessible: {n_sources:,} sources", "SUCCESS")
        return True
    except Exception as e:
        print_status(f"Gaia DR4 archive not yet accessible: {e}", "INFO")
        return False


def ingest_catalog():
    print_status("Step 000: Gaia DR4 Catalog Ingestion", "TITLE")

    data_dir = PROJECT_ROOT / "data" / "raw"
    data_dir.mkdir(parents=True, exist_ok=True)

    processed_dir = PROJECT_ROOT / "data" / "processed"
    processed_dir.mkdir(parents=True, exist_ok=True)

    # Check if processed catalog already exists
    catalog_path = processed_dir / "gaia_dr4_wide_binaries.parquet"
    if catalog_path.exists():
        print_status(f"Processed catalog found at {catalog_path}. Skipping ingestion.", "INFO")
        return True

    # Check DR4 availability
    dr4_available = check_dr4_availability()

    if not dr4_available:
        print_status("", "INFO")
        print_status("Gaia DR4 full release is scheduled for 2 December 2026.", "INFO")
        print_status("The ADQL query templates are prepared against the draft DR4 data model.", "INFO")
        print_status("Once DR4 is released, this step will:", "INFO")
        print_status("  1. Query the Gaia Archive for wide-binary candidates", "INFO")
        print_status("  2. Apply probabilistic binding criteria (parallax + PM consistency)", "INFO")
        print_status("  3. Compute 3D velocities using DR4 radial velocities", "INFO")
        print_status("  4. Transform to Galactocentric coordinates", "INFO")
        print_status("  5. Save processed catalog to data/processed/", "INFO")
        print_status("", "INFO")
        print_status("Exiting gracefully — pipeline can continue with available data.", "INFO")
        return False

    # --- DR4 ingestion (executed when data is available) ---
    print_status("Querying Gaia DR4 Archive for wide-binary candidates...", "PROCESS")

    try:
        from astroquery.gaia import Gaia
        import pandas as pd
        from astropy.coordinates import SkyCoord
        import astropy.units as u

        # Execute wide-binary query
        job = Gaia.launch_job(WIDE_BINARY_ADQL)
        table = job.get_results()
        df = table.to_pandas()
        print_status(f"Retrieved {len(df):,} candidate wide binaries from DR4", "SUCCESS")

        # Compute derived quantities
        print_status("Computing derived quantities...", "PROCESS")

        # Angular separation → physical separation
        coords1 = SkyCoord(
            ra=df["ra_1"].values, dec=df["dec_1"].values,
            unit=(u.degree, u.degree), frame="icrs"
        )
        coords2 = SkyCoord(
            ra=df["ra_2"].values, dec=df["dec_2"].values,
            unit=(u.degree, u.degree), frame="icrs"
        )
        sep_arcsec = coords1.separation(coords2).arcsec

        # Average parallax → distance
        parallax_avg = (df["parallax_1"] + df["parallax_2"]) / 2.0  # mas
        distance_pc = 1000.0 / parallax_avg

        # Physical separation in AU
        df["separation_au"] = sep_arcsec * distance_pc
        df["separation_pc"] = df["separation_au"] / 206265.0
        df["distance_pc"] = distance_pc

        # Sky-projected relative velocity from proper motion difference
        dpmra = df["pmra_1"] - df["pmra_2"]  # mas/yr
        dpmdec = df["pmdec_1"] - df["pmdec_2"]  # mas/yr
        dpm_total = np.sqrt(dpmra**2 + dpmdec**2)  # mas/yr
        df["v_relative_observed"] = 4.74047 * 1e-3 * dpm_total * distance_pc  # km/s

        # 3D velocity (where radial velocities are available)
        has_rv = df["rv_1"].notna() & df["rv_2"].notna()
        df["has_3d_velocity"] = has_rv
        if has_rv.any():
            drv = df.loc[has_rv, "rv_1"] - df.loc[has_rv, "rv_2"]
            df.loc[has_rv, "v_3d"] = np.sqrt(
                df.loc[has_rv, "v_relative_observed"]**2 + drv**2
            )
            print_status(
                f"3D velocities computed for {has_rv.sum():,} systems with DR4 RVs",
                "INFO",
            )

        # Placeholder mass (true empirical mass derivation in step_002)
        df["mass_total_solar"] = 1.0

        # Keplerian circular velocity
        G = 4.302e-3  # pc (km/s)^2 / M_sun
        df["v_circ_keplerian"] = np.sqrt(G * df["mass_total_solar"] / df["separation_pc"])

        # Dimensionless velocity ratio
        df["v_tilde"] = df["v_relative_observed"] / df["v_circ_keplerian"]

        # Galactic coordinates
        print_status("Converting to Galactic coordinates...", "PROCESS")
        ra_avg = (df["ra_1"].values + df["ra_2"].values) / 2.0
        dec_avg = (df["dec_1"].values + df["dec_2"].values) / 2.0
        coords = SkyCoord(
            ra=ra_avg, dec=dec_avg, distance=distance_pc.values,
            unit=(u.degree, u.degree, u.pc), frame="icrs"
        )
        gal_coords = coords.galactic
        df["l_gal"] = gal_coords.l.degree
        df["b_gal"] = gal_coords.b.degree

        # Galactocentric coordinates
        R_sun = 8.2  # kpc
        z_sun = 0.025  # kpc
        x_gc = R_sun - gal_coords.cartesian.x.to(u.kpc).value
        y_gc = -gal_coords.cartesian.y.to(u.kpc).value
        z_gc = gal_coords.cartesian.z.to(u.kpc).value + z_sun
        df["R_galactocentric_kpc"] = np.sqrt(x_gc**2 + y_gc**2)
        df["z_galactic_kpc"] = z_gc

        # Save processed catalog
        df.to_parquet(catalog_path, index=False)
        print_status(f"Saved {len(df):,} binaries to {catalog_path}", "SUCCESS")

        # Save summary
        summary = {
            "n_systems": len(df),
            "n_with_3d_velocity": int(has_rv.sum()),
            "median_separation_au": float(df["separation_au"].median()),
            "median_distance_pc": float(df["distance_pc"].median()),
            "data_release": "Gaia DR4",
            "observation_baseline_months": 66,
        }
        import json
        summary_path = PROJECT_ROOT / "results" / "outputs" / "step_000_data_ingestion_summary.json"
        summary_path.parent.mkdir(parents=True, exist_ok=True)
        with open(summary_path, "w") as f:
            json.dump(summary, f, indent=2)
        print_status(f"Summary saved to {summary_path}", "SUCCESS")

    except Exception as e:
        print_status(f"DR4 ingestion failed: {e}", "ERROR")
        import traceback
        traceback.print_exc()
        return False

    print_status("Catalog ingestion complete.", "SUCCESS")
    return True


if __name__ == "__main__":
    log_dir = PROJECT_ROOT / "logs"
    log_dir.mkdir(parents=True, exist_ok=True)
    logger = TEPLogger("step_000", str(log_dir / "step_000_catalog_ingestion.log"))
    set_step_logger(logger)

    success = ingest_catalog()
    sys.exit(0)  # Exit 0 even if DR4 not yet available
