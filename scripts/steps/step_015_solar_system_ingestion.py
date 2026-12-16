#!/usr/bin/env python3
"""
Step 015: DR4 Outer Solar-System Astrometry Ingestion

Ingests real 66-month Gaia DR4 Solar System object orbital solutions
(`gaiadr4.sso_source`) and per-transit orbital-fit astrometric residuals
(`gaiadr4.sso_observation`) directly from the ESA Gaia Archive TAP service.

Architecture:
1. Queries all fitted minor-planet state vectors in `gaiadr4.sso_source`
   (n_observations_fit > 0) and computes exact J2000 ecliptic orbital elements
   (r_AU, a_AU, e, inc_deg, q_AU, Q_AU, varpi_deg, ecliptic lon/lat, and
   angular distance to the TEP-9 axis at ecliptic (49.9 deg, -17.0 deg)).
2. Retains EVERY outer Solar System body (a >= 10 AU or r >= 10 AU: Centaurs,
   classical/resonant/scattered/detached TNOs including Sedna and Eris) plus a
   sky- and magnitude-spanning inner-system control sample (Jupiter Trojans and
   Main-Belt asteroids).
3. Uploads the selected `source_id` list to Gaia TAP to download all per-transit
   `gaiadr4.sso_observation` records containing along-scan (`al_orbit_residual`)
   and across-scan (`ac_orbit_residual`) orbital fit residuals (mas).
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

GM_SUN_AU3_DAY2 = 0.01720209895 ** 2  # Gaussian gravitational constant squared
OBLIQUITY_J2000_RAD = np.deg2rad(23.43929111)
TEP9_AXIS_LON_DEG = 49.9
TEP9_AXIS_LAT_DEG = -17.0
RANDOM_SEED = 20261202


def parse_state_vector_column(series):
    """Parse Gaia TAP array column h_state_vector into an (N, 6) float array."""
    n = len(series)
    out = np.full((n, 6), np.nan, dtype=float)
    for i, val in enumerate(series):
        if val is None or (isinstance(val, float) and np.isnan(val)):
            continue
        if isinstance(val, (list, tuple, np.ndarray)):
            arr = np.asarray(val, dtype=float)
            if arr.size == 6:
                out[i] = arr
        elif isinstance(val, str):
            s = val.strip().strip("[](){}")
            if not s:
                continue
            parts = s.replace(",", " ").split()
            if len(parts) == 6:
                try:
                    out[i] = [float(p) for p in parts]
                except ValueError:
                    pass
    return out


def compute_ecliptic_elements(sv):
    """Compute J2000 heliocentric ecliptic elements from ICRS equatorial [x,y,z,vx,vy,vz]."""
    c_e, s_e = np.cos(OBLIQUITY_J2000_RAD), np.sin(OBLIQUITY_J2000_RAD)
    R = np.array([[1.0, 0.0, 0.0], [0.0, c_e, s_e], [0.0, -s_e, c_e]])

    r_eq = sv[:, :3]
    v_eq = sv[:, 3:]
    r_ecl = r_eq @ R.T
    v_ecl = v_eq @ R.T

    r = np.linalg.norm(r_ecl, axis=1)
    v2 = np.sum(v_ecl * v_ecl, axis=1)
    inv_a = 2.0 / np.maximum(r, 1e-12) - v2 / GM_SUN_AU3_DAY2
    a = np.where(np.abs(inv_a) > 1e-12, 1.0 / inv_a, np.nan)

    h = np.cross(r_ecl, v_ecl)
    h_norm = np.linalg.norm(h, axis=1)
    e_vec = np.cross(v_ecl, h) / GM_SUN_AU3_DAY2 - r_ecl / np.maximum(r[:, None], 1e-12)
    e = np.linalg.norm(e_vec, axis=1)
    q = np.where(a > 0, a * (1.0 - e), np.nan)
    Q = np.where((a > 0) & (e < 1.0), a * (1.0 + e), np.nan)

    inc_deg = np.rad2deg(np.arccos(np.clip(h[:, 2] / np.maximum(h_norm, 1e-12), -1.0, 1.0)))

    # Instantaneous ecliptic longitude/latitude
    ecl_lon_deg = np.mod(np.rad2deg(np.arctan2(r_ecl[:, 1], r_ecl[:, 0])), 360.0)
    ecl_lat_deg = np.rad2deg(np.arcsin(np.clip(r_ecl[:, 2] / np.maximum(r, 1e-12), -1.0, 1.0)))

    # Perihelion unit-vector direction (along e_vec)
    e_norm = np.maximum(e, 1e-12)
    peri_lon_deg = np.mod(np.rad2deg(np.arctan2(e_vec[:, 1], e_vec[:, 0])), 360.0)
    peri_lat_deg = np.rad2deg(np.arcsin(np.clip(e_vec[:, 2] / e_norm, -1.0, 1.0)))

    # Angular separation to TEP-9 declared axis (49.9 deg, -17.0 deg)
    ax_lon = np.deg2rad(TEP9_AXIS_LON_DEG)
    ax_lat = np.deg2rad(TEP9_AXIS_LAT_DEG)
    ax_vec = np.array([np.cos(ax_lat) * np.cos(ax_lon), np.cos(ax_lat) * np.sin(ax_lon), np.sin(ax_lat)])

    r_hat = r_ecl / np.maximum(r[:, None], 1e-12)
    e_hat = e_vec / e_norm[:, None]
    theta_pos_tep9_deg = np.rad2deg(np.arccos(np.clip(r_hat @ ax_vec, -1.0, 1.0)))
    theta_peri_tep9_deg = np.rad2deg(np.arccos(np.clip(e_hat @ ax_vec, -1.0, 1.0)))

    return pd.DataFrame({
        "r_au": r,
        "a_au": a,
        "e": e,
        "q_au": q,
        "Q_au": Q,
        "inc_deg": inc_deg,
        "ecl_lon_deg": ecl_lon_deg,
        "ecl_lat_deg": ecl_lat_deg,
        "peri_lon_deg": peri_lon_deg,
        "peri_lat_deg": peri_lat_deg,
        "theta_pos_tep9_deg": theta_pos_tep9_deg,
        "theta_peri_tep9_deg": theta_peri_tep9_deg,
    })


TAP_BASE = "https://gea.esac.esa.int/tap-server/tap"


def tap_sync_csv(query, retries=4, timeout=120):
    """Run a synchronous IVOA TAP query returning a pandas DataFrame via CSV."""
    data = urllib.parse.urlencode({
        "REQUEST": "doQuery",
        "LANG": "ADQL",
        "FORMAT": "csv",
        "QUERY": query,
    }).encode("utf-8")
    last_err = None
    for attempt in range(1, retries + 1):
        try:
            req = urllib.request.Request(
                f"{TAP_BASE}/sync",
                data=data,
                headers={"User-Agent": "TEP-DR4/1.0"},
            )
            with urllib.request.urlopen(req, timeout=timeout) as resp:
                raw = resp.read().decode("utf-8")
            return pd.read_csv(io.StringIO(raw))
        except Exception as exc:
            last_err = exc
            wait = 5 * attempt
            print_status(f"TAP sync attempt {attempt}/{retries} failed ({exc}); retrying in {wait}s", "WARNING")
            time.sleep(wait)
    raise RuntimeError(f"Gaia TAP sync query failed after {retries} attempts: {last_err}")


def tap_async_csv(query, retries=3, poll_interval=3.0, max_wait=600.0, maxrec=500000):
    """Submit an asynchronous IVOA TAP job and stream the resulting CSV."""
    data = urllib.parse.urlencode({
        "REQUEST": "doQuery",
        "LANG": "ADQL",
        "FORMAT": "csv",
        "PHASE": "RUN",
        "MAXREC": str(int(maxrec)),
        "QUERY": query,
    }).encode("utf-8")
    last_err = None
    for attempt in range(1, retries + 1):
        try:
            req = urllib.request.Request(
                f"{TAP_BASE}/async",
                data=data,
                headers={"User-Agent": "TEP-DR4/1.0"},
            )
            with urllib.request.urlopen(req, timeout=60) as resp:
                job_url = resp.geturl().rstrip("/")
            t0 = time.time()
            while True:
                if time.time() - t0 > max_wait:
                    raise TimeoutError(f"Async TAP job timed out after {max_wait}s: {job_url}")
                with urllib.request.urlopen(
                    urllib.request.Request(f"{job_url}/phase", headers={"User-Agent": "TEP-DR4/1.0"}),
                    timeout=30,
                ) as pr:
                    phase = pr.read().decode("utf-8").strip().upper()
                if phase == "COMPLETED":
                    break
                if phase in {"ERROR", "ABORTED"}:
                    raise RuntimeError(f"Async TAP job failed with phase={phase}: {job_url}")
                time.sleep(poll_interval)
            with urllib.request.urlopen(
                urllib.request.Request(f"{job_url}/results/result", headers={"User-Agent": "TEP-DR4/1.0"}),
                timeout=300,
            ) as res:
                raw = res.read().decode("utf-8")
            return pd.read_csv(io.StringIO(raw))
        except Exception as exc:
            last_err = exc
            wait = 8 * attempt
            print_status(f"TAP async attempt {attempt}/{retries} failed ({exc}); retrying in {wait}s", "WARNING")
            time.sleep(wait)
    raise RuntimeError(f"Gaia TAP async query failed after {retries} attempts: {last_err}")


def main():
    log_dir = PROJECT_ROOT / "logs"
    log_dir.mkdir(parents=True, exist_ok=True)
    logger = TEPLogger("step_015", str(log_dir / "step_015_solar_system_ingestion.log"))
    set_step_logger(logger)

    print_status("Step 015: Gaia DR4 Outer Solar-System Astrometry Ingestion", "TITLE")

    raw_dir = PROJECT_ROOT / "data" / "raw"
    proc_dir = PROJECT_ROOT / "data" / "processed"
    out_dir = PROJECT_ROOT / "results" / "outputs"
    raw_dir.mkdir(parents=True, exist_ok=True)
    proc_dir.mkdir(parents=True, exist_ok=True)
    out_dir.mkdir(parents=True, exist_ok=True)

    raw_sso_path = raw_dir / "gaia_dr4_sso_sources.parquet"
    cat_path = proc_dir / "gaia_dr4_sso_catalog.parquet"
    obs_path = proc_dir / "gaia_dr4_sso_observations.parquet"

    if raw_sso_path.exists():
        sso_raw = pd.read_parquet(raw_sso_path)
        if len(sso_raw) >= 400000:
            print_status(f"Loading cached full DR4 SSO catalog: {len(sso_raw):,} rows", "INFO")
        else:
            print_status(f"Cached SSO catalog has only {len(sso_raw):,} rows (50k cap); re-downloading full catalog with MAXREC=500000...", "INFO")
            sso_raw = None
    else:
        sso_raw = None

    if sso_raw is None:
        print_status("Querying gaiadr4.sso_source (all fitted minor planets, MAXREC=500000) via Gaia TAP...", "PROCESS")
        q_sso = """
        SELECT
            source_id, number_mp, denomination, type,
            n_observations, n_observations_fit, arc_length,
            epoch_state_vector, h_state_vector, extrapolated_mag
        FROM gaiadr4.sso_source
        WHERE n_observations_fit > 0 AND h_state_vector IS NOT NULL
        """
        sso_raw = tap_async_csv(q_sso, maxrec=500000)
        sso_raw.to_parquet(raw_sso_path, index=False)
        print_status(f"Downloaded and cached {len(sso_raw):,} fitted DR4 SSOs", "SUCCESS")

    print_status("Computing exact J2000 ecliptic orbital elements from h_state_vector...", "PROCESS")
    sv = parse_state_vector_column(sso_raw["h_state_vector"])
    elems = compute_ecliptic_elements(sv)
    sso = pd.concat([sso_raw.drop(columns=["h_state_vector"]).reset_index(drop=True), elems], axis=1)
    sso = sso[np.isfinite(sso["r_au"]) & np.isfinite(sso["a_au"]) & (sso["a_au"] > 0)].copy()

    # Classify dynamical populations
    def classify(df):
        a = df["a_au"].to_numpy()
        r = df["r_au"].to_numpy()
        q = df["q_au"].to_numpy()
        cls = np.full(len(df), "other", dtype=object)
        cls[(a >= 2.0) & (a <= 3.5)] = "main_belt"
        cls[(a >= 4.9) & (a <= 5.5)] = "trojan"
        cls[(a >= 5.5) & (a < 30.0) & ((a >= 10.0) | (r >= 10.0))] = "centaur"
        cls[(a >= 30.0) & (a < 50.0)] = "tno_classical_resonant"
        cls[(a >= 50.0) & (q >= 30.0)] = "tno_detached_outer"
        cls[(a >= 50.0) & (q < 30.0)] = "tno_scattering"
        return cls

    sso["pop_class"] = classify(sso)
    pop_counts = sso["pop_class"].value_counts().to_dict()
    print_status(f"Full DR4 fitted SSO population counts: {pop_counts}", "INFO")

    # Select ALL outer SSOs (a >= 10 AU or r >= 10 AU) + stratified inner controls
    outer_mask = (sso["a_au"] >= 10.0) | (sso["r_au"] >= 10.0)
    outer_df = sso[outer_mask].copy()
    outer_df["sample_role"] = "outer_target"

    rng = np.random.default_rng(RANDOM_SEED)
    trojans = sso[(sso["pop_class"] == "trojan") & (sso["n_observations_fit"] >= 40)].copy()
    trojan_ctrl = trojans.sample(n=min(250, len(trojans)), random_state=RANDOM_SEED).copy()
    trojan_ctrl["sample_role"] = "control_trojan"

    mba = sso[(sso["pop_class"] == "main_belt") & (sso["n_observations_fit"] >= 40)].copy()
    mba_ctrl = mba.sample(n=min(400, len(mba)), random_state=RANDOM_SEED + 1).copy()
    mba_ctrl["sample_role"] = "control_main_belt"

    selected = pd.concat([outer_df, trojan_ctrl, mba_ctrl], ignore_index=True)
    selected = selected.drop_duplicates(subset=["source_id"]).reset_index(drop=True)
    selected.to_parquet(cat_path, index=False)
    print_status(
        f"Selected {len(outer_df):,} outer SSOs (a>=10 or r>=10 AU) + "
        f"{len(trojan_ctrl):,} Trojan controls + {len(mba_ctrl):,} MBA controls "
        f"(= {len(selected):,} total)",
        "RESULT",
    )

    # Download per-transit orbital residuals from gaiadr4.sso_observation (incrementally reusing cached transits)
    existing_obs = pd.read_parquet(obs_path) if obs_path.exists() else pd.DataFrame()
    cached_ids = set(existing_obs["source_id"].astype(np.int64).unique()) if len(existing_obs) else set()
    needed_ids = np.array([int(x) for x in selected["source_id"].astype(np.int64).unique() if int(x) not in cached_ids], dtype=np.int64)
    if len(needed_ids) == 0 and len(existing_obs):
        obs_df = existing_obs
        print_status(f"All {len(selected):,} SSOs already cached ({len(obs_df):,} transits)", "INFO")
    else:
        print_status(f"Downloading gaiadr4.sso_observation transits for {len(needed_ids):,} new SSOs (reusing {len(cached_ids):,} cached)...", "PROCESS")
        all_chunks = [existing_obs] if len(existing_obs) else []
        chunk_size = 150
        for start in range(0, len(needed_ids), chunk_size):
            batch = needed_ids[start:start + chunk_size]
            id_list = ",".join(str(int(x)) for x in batch)
            q_obs = f"""
            SELECT
                source_id, epoch, ra, dec, g_mag, phase_angle,
                position_angle_scan,
                al_orbit_residual, ac_orbit_residual,
                ra_orbit_residual, dec_orbit_residual,
                obs_rejected_by_fit
            FROM gaiadr4.sso_observation
            WHERE source_id IN ({id_list})
            """
            chunk_df = tap_sync_csv(q_obs, timeout=180)
            all_chunks.append(chunk_df)
            print_status(
                f"  Batch {start//chunk_size + 1}/{(len(needed_ids)-1)//chunk_size + 1}: "
                f"{len(chunk_df):,} transits retrieved",
                "INFO",
            )
        obs_df = pd.concat(all_chunks, ignore_index=True)
        obs_df = obs_df[obs_df["source_id"].astype(np.int64).isin(set(selected["source_id"].astype(np.int64)))].reset_index(drop=True)
        obs_df.to_parquet(obs_path, index=False)
        print_status(f"Saved {len(obs_df):,} DR4 SSO epoch observations to {obs_path}", "SUCCESS")

    summary = {
        "data_release": "Gaia DR4",
        "tables_queried": ["gaiadr4.sso_source", "gaiadr4.sso_observation"],
        "n_total_fitted_sso_in_dr4": int(len(sso)),
        "full_dr4_population_counts": {str(k): int(v) for k, v in pop_counts.items()},
        "n_outer_sso_selected": int(len(outer_df)),
        "n_outer_a_ge_30_au": int((outer_df["a_au"] >= 30.0).sum()),
        "n_outer_r_ge_30_au": int((outer_df["r_au"] >= 30.0).sum()),
        "n_outer_a_ge_50_au": int((outer_df["a_au"] >= 50.0).sum()),
        "n_outer_a_ge_100_au": int((outer_df["a_au"] >= 100.0).sum()),
        "n_control_trojan": int(len(trojan_ctrl)),
        "n_control_main_belt": int(len(mba_ctrl)),
        "n_total_selected": int(len(selected)),
        "n_epoch_observations": int(len(obs_df)),
        "max_a_au_outer": float(outer_df["a_au"].max()) if len(outer_df) else np.nan,
        "max_r_au_outer": float(outer_df["r_au"].max()) if len(outer_df) else np.nan,
    }
    summary_path = out_dir / "step_015_solar_system_ingestion_summary.json"
    summary_path.write_text(json.dumps(summary, indent=2), encoding="utf-8")
    print_status(f"Summary saved to {summary_path}", "SUCCESS")
    return 0


if __name__ == "__main__":
    sys.exit(main())
