#!/usr/bin/env python3
"""
Step 036: Deep Gaia DR4 AP-XP Spectroscopic Mass Expansion, 4-Channel 66-Month
Multiplicity Veto, and High-Statistics Equal-Distance Vertical |Z| Test

Addresses two open frontiers of Step 035 using live 66-month Gaia DR4 archive tables:
1. Replaces the bright-only ap_rvs (mass_flame_spec) bottleneck with full 1-billion-star
   gaiadr4.ap_xp (mass_flame) spectrophotometric FLAME masses—cross-validated directly
   against ap_rvs.mass_flame_spec—and ingests all additional G < 15.5 wide (s >= 10 kAU)
   parent pairs in 150-500 pc to substantially enlarge the equal-distance vertical |Z|
   discriminator against MOND+EFE.
2. Joins every binary component against ALL FOUR 66-month Gaia DR4 non-single-star and
   spectroscopic multiplicity channels:
     - gaiadr4.nss_acceleration_astro (astrometric accelerations)
     - gaiadr4.nss_two_body_orbit     (astrometric / combined binary orbits)
     - gaiadr4.rvs_two_body_orbit     (spectroscopic binary orbits)
     - gaiadr4.all_source_rvs         (fraction_double_lined SB2 flag)
   Directly measures the empirical 66-month inner-triple incidence in close vs. wide
   binaries, executes an 11-fold maximum-purity test, and quantifies the 66-month
   time-domain astrometric acceleration sensitivity relative to wide-binary orbital
   curvature.
"""

import concurrent.futures
import importlib.util
import io
import json
import sys
import time
import urllib.parse
import urllib.request
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy import stats

PROJECT_ROOT = Path(__file__).resolve().parent.parent.parent
sys.path.insert(0, str(PROJECT_ROOT))

from scripts.utils.logger import TEPLogger, print_status, set_step_logger

TAP_SYNC = "https://gea.esac.esa.int/tap-server/tap/sync"
RANDOM_SEED = 20261217
G_SI = 6.67430e-11
M_SUN = 1.98847e30
AU_M = 1.495978707e11
K_KMS = 4.740470463533349
G_AU_KMS2 = 887.128
PC_M = 3.0856775814913673e16
YR_S = 365.25 * 86400.0
RAD_TO_UAS = (180.0 / np.pi) * 3600.0 * 1e6


def load_module(name, filename):
    path = PROJECT_ROOT / "scripts" / "steps" / filename
    spec = importlib.util.spec_from_file_location(name, path)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    sys.modules[name] = mod
    return mod


def fetch_6table_batch(batch_ids, batch_idx, n_batches, retries=4):
    id_list = ",".join(str(int(x)) for x in batch_ids)
    q = f"""
    SELECT
        g.source_id, g.ra, g.dec, g.l, g.b,
        g.parallax, g.parallax_error,
        g.pmra, g.pmra_error, g.pmdec, g.pmdec_error, g.pmra_pmdec_corr,
        g.phot_g_mean_mag, g.bp_rp,
        g.ruwe, g.astrometric_excess_noise, g.ipd_frac_multi_peak,
        g.radial_velocity, g.radial_velocity_error, g.rv_renormalised_gof,
        g.phot_variable_flag,
        x.mass_flame, x.mass_gspphot, x.evolstage_flame,
        a.mass_flame_spec, a.mh_gspspec_calib,
        r.fraction_double_lined, r.nb_transits_total,
        n.acceleration_ra, n.acceleration_dec,
        n.acceleration_ra_error, n.acceleration_dec_error,
        n.significance AS nss_accel_sig,
        o.period AS nss_orb_period, o.solution_type AS nss_orb_type,
        s.period AS rvs_orb_period, s.semi_amplitude_primary AS rvs_orb_k1
    FROM gaiadr4.gaia_source AS g
    LEFT JOIN gaiadr4.ap_xp AS x ON g.source_id = x.source_id
    LEFT JOIN gaiadr4.ap_rvs AS a ON g.source_id = a.source_id
    LEFT JOIN gaiadr4.all_source_rvs AS r ON g.source_id = r.source_id
    LEFT JOIN gaiadr4.nss_acceleration_astro AS n ON g.source_id = n.source_id
    LEFT JOIN gaiadr4.nss_two_body_orbit AS o ON g.source_id = o.source_id
    LEFT JOIN gaiadr4.rvs_two_body_orbit AS s ON g.source_id = s.source_id
    WHERE g.source_id IN ({id_list})
    """
    data = urllib.parse.urlencode(
        {"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "csv", "QUERY": q}
    ).encode("utf-8")
    last_err = None
    for attempt in range(1, retries + 1):
        try:
            req = urllib.request.Request(TAP_SYNC, data=data, headers={"User-Agent": "TEP-DR4/1.0"})
            with urllib.request.urlopen(req, timeout=90) as resp:
                raw = resp.read().decode("utf-8")
            df = pd.read_csv(io.StringIO(raw))
            # Collapse any multiple NSS rows per source_id, keeping strongest acceleration/orbit flag
            if len(df) > 0:
                df["_has_any_nss"] = (
                    df["nss_accel_sig"].notna().astype(int)
                    + df["nss_orb_period"].notna().astype(int)
                    + df["rvs_orb_period"].notna().astype(int)
                )
                df = (
                    df.sort_values(
                        ["_has_any_nss", "nss_accel_sig"], ascending=[False, False]
                    )
                    .drop_duplicates(subset=["source_id"], keep="first")
                    .drop(columns=["_has_any_nss"])
                )
            return batch_idx, df
        except Exception as exc:
            last_err = exc
            time.sleep(3 * attempt)
    raise RuntimeError(f"Batch {batch_idx + 1}/{n_batches} failed: {last_err}")


def fetch_rp_and_dust_sidecar(unique_ids):
    """Fetch gaiadr4.nss_resolved_pair (exact primary+secondary partner pairs!) and ap_xp.azero_gspphot."""
    proc_dir = PROJECT_ROOT / "data" / "processed"
    az_cache = proc_dir / "gaia_dr4_deep_azero_cache.parquet"
    rp_pairs_cache = proc_dir / "gaia_dr4_deep_nss_rp_pairs_cache.parquet"
    if az_cache.exists() and rp_pairs_cache.exists():
        return pd.read_parquet(az_cache), pd.read_parquet(rp_pairs_cache)

    print_status(f"Fetching live Gaia DR4 nss_resolved_pair partner pairs & azero_gspphot for {len(unique_ids):,} stars...", "INFO")
    batch_size = 600
    batches = [unique_ids[i : i + batch_size] for i in range(0, len(unique_ids), batch_size)]
    n_b = len(batches)

    def _one_batch(b_ids, b_idx):
        id_str = ",".join(str(int(x)) for x in b_ids)
        q_az = f"SELECT source_id, azero_gspphot FROM gaiadr4.ap_xp WHERE source_id IN ({id_str})"
        q_rp1 = f"SELECT source_id, source_id_secondary FROM gaiadr4.nss_resolved_pair WHERE source_id IN ({id_str})"
        q_rp2 = f"SELECT source_id, source_id_secondary FROM gaiadr4.nss_resolved_pair WHERE source_id_secondary IN ({id_str})"
        out_az, rp_list = pd.DataFrame(), []
        for q_sql, mode in [(q_az, "az"), (q_rp1, "rp"), (q_rp2, "rp")]:
            data = urllib.parse.urlencode({"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "csv", "QUERY": q_sql}).encode("utf-8")
            for att in range(4):
                try:
                    req = urllib.request.Request(TAP_SYNC, data=data, headers={"User-Agent": "TEP-DR4/1.0"})
                    with urllib.request.urlopen(req, timeout=90) as resp:
                        df_q = pd.read_csv(io.StringIO(resp.read().decode("utf-8")))
                    if mode == "az":
                        out_az = df_q.drop_duplicates(subset=["source_id"])
                    elif len(df_q) > 0:
                        rp_list.append(df_q[["source_id", "source_id_secondary"]].dropna())
                    break
                except Exception:
                    if att == 3:
                        raise
                    time.sleep(2 * (att + 1))
        base_az = pd.DataFrame({"source_id": np.asarray(b_ids, dtype=np.int64)})
        if len(out_az) > 0:
            base_az = base_az.merge(out_az, on="source_id", how="left")
        else:
            base_az["azero_gspphot"] = np.nan
        rp_df = pd.concat(rp_list, ignore_index=True) if rp_list else pd.DataFrame(columns=["source_id", "source_id_secondary"])
        return b_idx, base_az, rp_df

    az_parts = [None] * n_b
    rp_parts = []
    with concurrent.futures.ThreadPoolExecutor(max_workers=6) as ex:
        futs = [ex.submit(_one_batch, b, i) for i, b in enumerate(batches)]
        for fut in concurrent.futures.as_completed(futs):
            idx_done, az_p, rp_p = fut.result()
            az_parts[idx_done] = az_p
            if len(rp_p) > 0:
                rp_parts.append(rp_p)
    az_all = pd.concat(az_parts, ignore_index=True).drop_duplicates(subset=["source_id"]).reset_index(drop=True)
    rp_all = (
        pd.concat(rp_parts, ignore_index=True).drop_duplicates(subset=["source_id", "source_id_secondary"]).reset_index(drop=True)
        if rp_parts else pd.DataFrame(columns=["source_id", "source_id_secondary"])
    )
    az_all.to_parquet(az_cache, index=False)
    rp_all.to_parquet(rp_pairs_cache, index=False)
    print_status(f"Cached {len(rp_all):,} exact nss_resolved_pair partner links & azero_gspphot.", "SUCCESS")
    return az_all, rp_all


def ingest_deep_apxp_multiplicity():
    proc_dir = PROJECT_ROOT / "data" / "processed"
    stars_cache = proc_dir / "gaia_dr4_deep_apxp_multiplicity_stars.parquet"
    pairs_cache = proc_dir / "gaia_dr4_deep_apxp_multiplicity_pairs.parquet"

    if stars_cache.exists() and pairs_cache.exists():
        print_status(f"Loading cached deep AP-XP & multiplicity pairs from {pairs_cache.name}", "INFO")
        stars = pd.read_parquet(stars_cache)
        pairs = pd.read_parquet(pairs_cache)
        if "has_third_star_rp_triple" not in pairs.columns or "azero_gspphot1" not in pairs.columns:
            az_all, rp_all = fetch_rp_and_dust_sidecar(stars["source_id"].astype(np.int64).unique())
            # Build dictionary mapping star_id -> set of <4'' resolved partners in nss_resolved_pair
            rp_partners = {}
            for a_id, b_id in zip(rp_all["source_id"].astype(np.int64), rp_all["source_id_secondary"].astype(np.int64)):
                rp_partners.setdefault(int(a_id), set()).add(int(b_id))
                rp_partners.setdefault(int(b_id), set()).add(int(a_id))
            for c_drop in ["azero_gspphot1", "azero_gspphot2", "has_third_star_rp_triple", "is_self_rp_pair"]:
                if c_drop in pairs.columns:
                    pairs = pairs.drop(columns=[c_drop])
            s1 = az_all.rename(columns={"source_id": "dr3_source_id1", "azero_gspphot": "azero_gspphot1"})
            s2 = az_all.rename(columns={"source_id": "dr3_source_id2", "azero_gspphot": "azero_gspphot2"})
            pairs = pairs.merge(s1, on="dr3_source_id1", how="left").merge(s2, on="dr3_source_id2", how="left")
            # A pair has a TRUE <4'' hierarchical triple iff component 1 or 2 has a <4'' nss_resolved_pair partner OTHER than its binary companion!
            has_triple, is_self = [], []
            for id1, id2 in zip(pairs["dr3_source_id1"].astype(np.int64), pairs["dr3_source_id2"].astype(np.int64)):
                i1, i2 = int(id1), int(id2)
                p1 = rp_partners.get(i1, set()) - {i2}
                p2 = rp_partners.get(i2, set()) - {i1}
                has_triple.append(bool(len(p1) > 0 or len(p2) > 0))
                is_self.append(i2 in rp_partners.get(i1, set()))
            pairs["has_third_star_rp_triple"] = has_triple
            pairs["is_self_rp_pair"] = is_self
            if "azero_gspphot" in stars.columns:
                stars = stars.drop(columns=["azero_gspphot"])
            stars = stars.merge(az_all, on="source_id", how="left")
            stars.to_parquet(stars_cache, index=False)
            pairs.to_parquet(pairs_cache, index=False)
            print_status(
                f"Classified nss_resolved_pair links: {sum(is_self):,} self-confirmed <4'' binary pairs kept, "
                f"{sum(has_triple):,} genuine third-star <4'' hierarchical triples flagged!",
                "SUCCESS",
            )
        return stars, pairs

    # 1. Start from all two-RV candidate pairs in kinematic_results_expanded_rv.parquet
    df_exp = pd.read_parquet(proc_dir / "kinematic_results_expanded_rv.parquet")
    rv_ok = (
        np.isfinite(df_exp["radial_velocity1"]) & np.isfinite(df_exp["radial_velocity2"])
        & np.isfinite(df_exp["radial_velocity_error1"]) & np.isfinite(df_exp["radial_velocity_error2"])
    )
    drv_err = np.hypot(df_exp["radial_velocity_error1"], df_exp["radial_velocity_error2"])
    plx_sig = np.abs(df_exp["parallax1"] - df_exp["parallax2"]) / np.hypot(
        df_exp["parallax_error1"], df_exp["parallax_error2"]
    )
    cand_exp = df_exp[rv_ok & (drv_err < 1.5) & (plx_sig < 3.5)][
        ["dr3_source_id1", "dr3_source_id2", "R_chance_align", "dr3_sep_AU"]
    ].copy()
    cand_exp["source_origin"] = "step033_rv_candidates"

    # 2. Add ALL unseen G < 15.5, R < 0.1, 150-500 pc, sep >= 10 kAU pairs from the 358,370-pair parent catalog
    par = pd.read_parquet(proc_dir / "dr3_legacy_parent_candidates.parquet")
    seen_all = set(
        zip(
            df_exp["dr3_source_id1"].astype(np.int64),
            df_exp["dr3_source_id2"].astype(np.int64),
        )
    )
    d_par = 1000.0 / (0.5 * (par["parallax1"] + par["parallax2"]))
    unseen_mask = np.array(
        [((int(a), int(b)) not in seen_all) for a, b in zip(par["source_id1"], par["source_id2"])],
        dtype=bool,
    )
    extra_mask = (
        unseen_mask
        & (par["phot_g_mean_mag1"] < 15.5)
        & (par["phot_g_mean_mag2"] < 15.5)
        & (par["R_chance_align"] < 0.1)
        & (d_par >= 150.0)
        & (d_par <= 500.0)
        & (par["sep_AU"] >= 10000.0)
    )
    cand_ext = par.loc[extra_mask, ["source_id1", "source_id2", "R_chance_align", "sep_AU"]].rename(
        columns={"source_id1": "dr3_source_id1", "source_id2": "dr3_source_id2", "sep_AU": "dr3_sep_AU"}
    ).copy()
    cand_ext["source_origin"] = "deep_g15p5_wide_extension"

    pairs_in = pd.concat([cand_exp, cand_ext], ignore_index=True)
    pairs_in = pairs_in.drop_duplicates(subset=["dr3_source_id1", "dr3_source_id2"]).reset_index(drop=True)

    unique_ids = np.unique(
        np.concatenate(
            [
                pairs_in["dr3_source_id1"].to_numpy(np.int64),
                pairs_in["dr3_source_id2"].to_numpy(np.int64),
            ]
        )
    )
    print_status(
        f"Querying live Gaia DR4 6-table TAP join for {len(unique_ids):,} unique stars "
        f"({len(cand_exp):,} Step 033 RV candidates + {len(cand_ext):,} deep G<15.5 wide pairs)...",
        "INFO",
    )

    batch_size = 320
    batches = [unique_ids[i : i + batch_size] for i in range(0, len(unique_ids), batch_size)]
    n_batches = len(batches)
    parts = [None] * n_batches
    t0 = time.time()
    with concurrent.futures.ThreadPoolExecutor(max_workers=6) as ex:
        futs = [ex.submit(fetch_6table_batch, b, i, n_batches) for i, b in enumerate(batches)]
        done = 0
        for fut in concurrent.futures.as_completed(futs):
            bidx, df_b = fut.result()
            parts[bidx] = df_b
            done += 1
            if done % 10 == 0 or done == n_batches:
                print_status(f"  Completed {done}/{n_batches} TAP batches ({time.time() - t0:.1f}s)", "INFO")

    stars = pd.concat([p for p in parts if p is not None and len(p) > 0], ignore_index=True)
    stars = stars.drop_duplicates(subset=["source_id"]).reset_index(drop=True)
    stars.to_parquet(stars_cache, index=False)

    # Merge stars onto pairs
    s1 = stars.add_suffix("1")
    s2 = stars.add_suffix("2")
    merged = pairs_in.merge(s1, left_on="dr3_source_id1", right_on="source_id1", how="inner")
    merged = merged.merge(s2, left_on="dr3_source_id2", right_on="source_id2", how="inner")
    merged.to_parquet(pairs_cache, index=False)
    print_status(f"Cached {len(stars):,} stars and {len(merged):,} merged 6-table DR4 pairs.", "SUCCESS")
    return stars, merged


def rms_noise_corr(v, sig):
    return float(np.sqrt(np.maximum(np.mean(v ** 2 - sig ** 2), 1e-8)))


def boot_ratio(v_in, s_in, v_out, s_out, rng, n_b=3000):
    obs = rms_noise_corr(v_out, s_out) / rms_noise_corr(v_in, s_in)
    bi = rng.integers(0, len(v_in), (n_b, len(v_in)))
    bo = rng.integers(0, len(v_out), (n_b, len(v_out)))
    ri = np.sqrt(np.maximum(np.mean(v_in[bi] ** 2 - s_in[bi] ** 2, axis=1), 1e-8))
    ro = np.sqrt(np.maximum(np.mean(v_out[bo] ** 2 - s_out[bo] ** 2, axis=1), 1e-8))
    rat = ro / ri
    return {
        "n_in": int(len(v_in)),
        "n_out": int(len(v_out)),
        "rms_in": rms_noise_corr(v_in, s_in),
        "rms_out": rms_noise_corr(v_out, s_out),
        "ratio": float(obs),
        "ci95": [float(np.quantile(rat, 0.025)), float(np.quantile(rat, 0.975))],
        "p_le_1": float(np.mean(rat <= 1.0)),
    }


def boot_diff(v_lo, s_lo, v_hi, s_hi, rng, n_b=4000, *, paired=False):
    r_lo = rms_noise_corr(v_lo, s_lo)
    r_hi = rms_noise_corr(v_hi, s_hi)
    diff = r_hi - r_lo
    blo = rng.integers(0, len(v_lo), (n_b, len(v_lo)))
    if paired and len(v_lo) != len(v_hi):
        raise ValueError("Unequal matched sample sizes")
    bhi = blo if paired else rng.integers(0, len(v_hi), (n_b, len(v_hi)))
    d_b = (
        np.sqrt(np.maximum(np.mean(v_hi[bhi] ** 2 - s_hi[bhi] ** 2, axis=1), 1e-8))
        - np.sqrt(np.maximum(np.mean(v_lo[blo] ** 2 - s_lo[blo] ** 2, axis=1), 1e-8))
    )
    return {
        "n_low": int(len(v_lo)),
        "n_high": int(len(v_hi)),
        "rms_low": float(r_lo),
        "rms_high": float(r_hi),
        "diff": float(diff),
        "se": float(np.std(d_b, ddof=1)),
        "ci95": [float(np.quantile(d_b, 0.025)), float(np.quantile(d_b, 0.975))],
        "p_one_sided_gt0": float(np.mean(d_b <= 0.0)),
        "p_two_sided": float(2.0 * min(np.mean(d_b <= 0.0), np.mean(d_b >= 0.0))),
    }


def apply_3d_perspective_apxp(df_in):
    """Exact 3D ICRS spherical-geometry perspective subtraction using Gaia DR4 ap_xp mass_flame."""
    df = df_in.copy()

    # Exact weighted mean parallax and separation
    w_plx1 = 1.0 / np.maximum(df["parallax_error1"].to_numpy(float), 1e-4) ** 2
    w_plx2 = 1.0 / np.maximum(df["parallax_error2"].to_numpy(float), 1e-4) ** 2
    plx_mean = (
        w_plx1 * df["parallax1"].to_numpy(float) + w_plx2 * df["parallax2"].to_numpy(float)
    ) / (w_plx1 + w_plx2)
    dist_pc = 1000.0 / plx_mean
    df["dist_pc"] = dist_pc

    ra1, dec1 = np.deg2rad(df["ra1"].to_numpy(float)), np.deg2rad(df["dec1"].to_numpy(float))
    ra2, dec2 = np.deg2rad(df["ra2"].to_numpy(float)), np.deg2rad(df["dec2"].to_numpy(float))

    r1_hat = np.stack([np.cos(dec1) * np.cos(ra1), np.cos(dec1) * np.sin(ra1), np.sin(dec1)], axis=-1)
    r2_hat = np.stack([np.cos(dec2) * np.cos(ra2), np.cos(dec2) * np.sin(ra2), np.sin(dec2)], axis=-1)
    era1 = np.stack([-np.sin(ra1), np.cos(ra1), np.zeros_like(ra1)], axis=-1)
    edec1 = np.stack([-np.sin(dec1) * np.cos(ra1), -np.sin(dec1) * np.sin(ra1), np.cos(dec1)], axis=-1)
    era2 = np.stack([-np.sin(ra2), np.cos(ra2), np.zeros_like(ra2)], axis=-1)
    edec2 = np.stack([-np.sin(dec2) * np.cos(ra2), -np.sin(dec2) * np.sin(ra2), np.cos(dec2)], axis=-1)

    cos_th = np.clip(np.sum(r1_hat * r2_hat, axis=-1), -1.0, 1.0)
    theta_rad = np.arccos(cos_th)
    theta_arcsec = np.rad2deg(theta_rad) * 3600.0
    sep_au = theta_arcsec * dist_pc
    df["theta_arcsec"] = theta_arcsec
    df["sep_AU"] = sep_au

    # Vertical Galactic height Z_gc (Z_sun = +20.8 pc)
    b_mid = np.deg2rad(0.5 * (df["b1"].to_numpy(float) + df["b2"].to_numpy(float)))
    df["Z_gc"] = 20.8 + dist_pc * np.sin(b_mid)
    df["abs_z_pc"] = np.abs(df["Z_gc"])

    # Exact 3D ICRS velocity vectors with systemic DR4 RV
    v_ra1 = K_KMS * df["pmra1"].to_numpy(float) / plx_mean
    v_dec1 = K_KMS * df["pmdec1"].to_numpy(float) / plx_mean
    v_ra2 = K_KMS * df["pmra2"].to_numpy(float) / plx_mean
    v_dec2 = K_KMS * df["pmdec2"].to_numpy(float) / plx_mean

    rv1 = df["radial_velocity1"].fillna(0.0).to_numpy(float)
    rv2 = df["radial_velocity2"].fillna(0.0).to_numpy(float)
    w_rv1 = 1.0 / np.maximum(df["radial_velocity_error1"].fillna(10.0).to_numpy(float), 0.05) ** 2
    w_rv2 = 1.0 / np.maximum(df["radial_velocity_error2"].fillna(10.0).to_numpy(float), 0.05) ** 2
    rv_sys = (w_rv1 * rv1 + w_rv2 * rv2) / (w_rv1 + w_rv2)

    v3d_1 = rv_sys[:, None] * r1_hat + v_ra1[:, None] * era1 + v_dec1[:, None] * edec1
    v3d_2 = rv_sys[:, None] * r2_hat + v_ra2[:, None] * era2 + v_dec2[:, None] * edec2
    dv3d = v3d_2 - v3d_1

    rmid = r1_hat + r2_hat
    rmid /= np.linalg.norm(rmid, axis=-1, keepdims=True)
    dv_sky = dv3d - np.sum(dv3d * rmid, axis=-1, keepdims=True) * rmid
    dv_pcorr = np.linalg.norm(dv_sky, axis=-1)

    s_vec = r2_hat - r1_hat
    s_sky = s_vec - np.sum(s_vec * rmid, axis=-1, keepdims=True) * rmid
    s_hat = s_sky / np.maximum(np.linalg.norm(s_sky, axis=-1, keepdims=True), 1e-12)
    t_hat = np.cross(rmid, s_hat)
    t_hat /= np.maximum(np.linalg.norm(t_hat, axis=-1, keepdims=True), 1e-12)
    dv_rad = np.abs(np.sum(dv_sky * s_hat, axis=-1))
    dv_tan = np.abs(np.sum(dv_sky * t_hat, axis=-1))

    # Full 2x2 proper-motion covariance noise variance (and exact directional projections onto s_hat and t_hat)
    pmra_v1 = df["pmra_error1"].to_numpy(float) ** 2
    pmdec_v1 = df["pmdec_error1"].to_numpy(float) ** 2
    pmra_v2 = df["pmra_error2"].to_numpy(float) ** 2
    pmdec_v2 = df["pmdec_error2"].to_numpy(float) ** 2
    dpm_cov = (
        df["pmra_pmdec_corr1"].fillna(0.0).to_numpy(float) * df["pmra_error1"].to_numpy(float) * df["pmdec_error1"].to_numpy(float)
        + df["pmra_pmdec_corr2"].fillna(0.0).to_numpy(float) * df["pmra_error2"].to_numpy(float) * df["pmdec_error2"].to_numpy(float)
    )
    v_scale2 = (K_KMS / plx_mean) ** 2
    var_ra_kms2 = v_scale2 * (pmra_v1 + pmra_v2)
    var_dec_kms2 = v_scale2 * (pmdec_v1 + pmdec_v2)
    cov_rd_kms2 = v_scale2 * dpm_cov
    v_noise_var = var_ra_kms2 + var_dec_kms2

    dra_raw = (ra2 - ra1 + np.pi) % (2.0 * np.pi) - np.pi
    dec_m = 0.5 * (dec1 + dec2)
    ds_ra = dra_raw * np.cos(dec_m)
    ds_dec = dec2 - dec1
    ds_norm = np.hypot(ds_ra, ds_dec)
    u_ra = ds_ra / np.maximum(ds_norm, 1e-12)
    u_dec = ds_dec / np.maximum(ds_norm, 1e-12)
    var_rad_kms2 = np.maximum(u_ra * u_ra * var_ra_kms2 + u_dec * u_dec * var_dec_kms2 + 2.0 * u_ra * u_dec * cov_rd_kms2, 0.0)
    var_tan_kms2 = np.maximum(u_dec * u_dec * var_ra_kms2 + u_ra * u_ra * var_dec_kms2 - 2.0 * u_ra * u_dec * cov_rd_kms2, 0.0)

    # Pure Gaia DR4 FLAME mass: prioritize ap_rvs mass_flame_spec when available, else ap_xp mass_flame
    m1_xp = df["mass_flame1"].to_numpy(float)
    m2_xp = df["mass_flame2"].to_numpy(float)
    m1_sp = df["mass_flame_spec1"].to_numpy(float)
    m2_sp = df["mass_flame_spec2"].to_numpy(float)

    df["mass_total_xp"] = m1_xp + m2_xp
    m1_comb = np.where(np.isfinite(m1_sp) & (m1_sp > 0.1), m1_sp, m1_xp)
    m2_comb = np.where(np.isfinite(m2_sp) & (m2_sp > 0.1), m2_sp, m2_xp)
    df["mass1_flame_any"] = m1_comb
    df["mass2_flame_any"] = m2_comb
    df["mass_total_flame_any"] = m1_comb + m2_comb

    v_circ_xp = np.sqrt(G_AU_KMS2 * df["mass_total_xp"].to_numpy(float) / np.maximum(sep_au, 1.0))
    v_circ_any = np.sqrt(G_AU_KMS2 * df["mass_total_flame_any"].to_numpy(float) / np.maximum(sep_au, 1.0))

    df["dv_pcorr"] = dv_pcorr
    df["v_noise_kms"] = np.sqrt(np.maximum(v_noise_var, 0.0))
    df["v_circ_xp"] = v_circ_xp
    df["v_circ_any"] = v_circ_any
    df["vt_xp"] = dv_pcorr / v_circ_xp
    df["sig_xp"] = df["v_noise_kms"] / v_circ_xp
    df["vt_any"] = dv_pcorr / v_circ_any
    df["sig_any"] = df["v_noise_kms"] / v_circ_any
    df["vt_rad_any"] = dv_rad / v_circ_any
    df["vt_tan_any"] = dv_tan / v_circ_any
    df["sig_rad_any"] = np.sqrt(var_rad_kms2) / v_circ_any
    df["sig_tan_any"] = np.sqrt(var_tan_kms2) / v_circ_any
    df["sig_1d_any"] = df["sig_any"] / np.sqrt(2.0)
    df["g_N_any"] = G_SI * (df["mass_total_flame_any"].to_numpy(float) * M_SUN) / ((sep_au * AU_M) ** 2)

    # 5-channel 66-month multiplicity flags (pair flagged if either component has a third companion!)
    df["flag_nss_accel"] = df["nss_accel_sig1"].notna() | df["nss_accel_sig2"].notna()
    df["flag_nss_orbit"] = df["nss_orb_period1"].notna() | df["nss_orb_period2"].notna()
    df["flag_nss_resolved_pair"] = df["has_third_star_rp_triple"].fillna(False).astype(bool)
    df["flag_rvs_orbit"] = df["rvs_orb_period1"].notna() | df["rvs_orb_period2"].notna()
    df["flag_sb2"] = (df["fraction_double_lined1"].fillna(0.0) > 0.0) | (df["fraction_double_lined2"].fillna(0.0) > 0.0)
    df["flag_any_4ch_mult"] = (
        df["flag_nss_accel"] | df["flag_nss_orbit"] | df["flag_rvs_orbit"] | df["flag_sb2"]
    )
    df["flag_any_5ch_mult"] = df["flag_any_4ch_mult"] | df["flag_nss_resolved_pair"]
    # Mass-model-free Kepler-scaled velocity invariant dv_pcorr * sqrt(s / 10,000 AU) [km/s]
    df["dv_kepler_invariant_kms"] = dv_pcorr * np.sqrt(sep_au / 10000.0)
    df["sig_kepler_invariant_kms"] = df["v_noise_kms"] * np.sqrt(sep_au / 10000.0)
    return df


def run_step_036():
    print_status("Step 036: Deep Gaia DR4 AP-XP Mass Expansion, 4-Channel Multiplicity Veto & |Z| Test", "TITLE")

    step031 = load_module("step_031_embedded_response_forward", "step_031_embedded_response_forward.py")
    step032 = load_module("step_032_environmental_forward_control", "step_032_environmental_forward_control.py")
    step035 = load_module("step_035_multimodel_dr4_validation", "step_035_multimodel_dr4_validation.py")

    stars, pairs_raw = ingest_deep_apxp_multiplicity()

    # =========================================================================
    # 1. AP-XP mass_flame vs AP-RVS mass_flame_spec CROSS-VALIDATION
    # =========================================================================
    ov = stars[
        np.isfinite(stars["mass_flame"]) & (stars["mass_flame"] > 0.1)
        & np.isfinite(stars["mass_flame_spec"]) & (stars["mass_flame_spec"] > 0.1)
    ].copy()
    m_ratio = ov["mass_flame"].to_numpy(float) / ov["mass_flame_spec"].to_numpy(float)
    r_pear, _ = stats.pearsonr(ov["mass_flame_spec"].to_numpy(float), ov["mass_flame"].to_numpy(float))
    mass_xval = {
        "n_overlap_stars": int(len(ov)),
        "median_ratio_xp_over_spec": float(np.median(m_ratio)),
        "mean_ratio_xp_over_spec": float(np.mean(m_ratio)),
        "mad_sigma_ratio": float(1.4826 * np.median(np.abs(m_ratio - np.median(m_ratio)))),
        "pearson_r": float(r_pear),
    }
    print_status(
        f"AP-XP vs AP-RVS FLAME mass cross-validation ({len(ov):,} overlapping stars): "
        f"median(mass_flame / mass_flame_spec) = {mass_xval['median_ratio_xp_over_spec']:.4f}, "
        f"MAD = {mass_xval['mad_sigma_ratio']:.4f}, r = {mass_xval['pearson_r']:.4f}",
        "INFO",
    )

    # =========================================================================
    # 2. BUILD EXACT 3D PERSPECTIVE-CORRECTED DEEP FLAME-MASS RV SAMPLE
    # =========================================================================
    df = apply_3d_perspective_apxp(pairs_raw)
    rv_ok = (
        np.isfinite(df["radial_velocity1"]) & np.isfinite(df["radial_velocity2"])
        & np.isfinite(df["radial_velocity_error1"]) & np.isfinite(df["radial_velocity_error2"])
    )
    drv = np.abs(df["radial_velocity1"] - df["radial_velocity2"])
    drv_err = np.hypot(df["radial_velocity_error1"], df["radial_velocity_error2"])
    plx_sig = np.abs(df["parallax1"] - df["parallax2"]) / np.hypot(
        df["parallax_error1"], df["parallax_error2"]
    )

    # Enforce Step 001 baseline single-star astrometric purity + Step 035 RV confirmation
    base_step001 = (
        (df["ruwe1"] < 1.2) & (df["ruwe2"] < 1.2)
        & (df["ipd_frac_multi_peak1"].fillna(0) <= 2) & (df["ipd_frac_multi_peak2"].fillna(0) <= 2)
        & (df["parallax1"] / df["parallax_error1"] > 20.0) & (df["parallax2"] / df["parallax_error2"] > 20.0)
        & (np.hypot(df["pmra1"], df["pmdec1"]) / np.hypot(df["pmra_error1"], df["pmdec_error1"]) > 10.0)
        & (np.hypot(df["pmra2"], df["pmdec2"]) / np.hypot(df["pmra_error2"], df["pmdec_error2"]) > 10.0)
    )
    conf_flame = (
        base_step001
        & rv_ok
        & (drv_err < 1.0)
        & (drv < 2.0 * df["v_circ_any"])
        & (plx_sig < 3.0)
        & np.isfinite(df["mass_total_flame_any"])
        & (df["mass1_flame_any"] > 0.1) & (df["mass2_flame_any"] > 0.1)
        & (df["vt_any"] < 5.0)
        & (df["sig_any"] < 0.5)
        & (df["sep_AU"] >= 100.0) & (df["sep_AU"] < 45000.0)
    )
    cs = df[conf_flame].copy().reset_index(drop=True)
    n_in_all = int((cs["sep_AU"] < 1000.0).sum())
    n_mid_all = int(((cs["sep_AU"] >= 1000.0) & (cs["sep_AU"] < 10000.0)).sum())
    n_out_all = int((cs["sep_AU"] >= 10000.0).sum())
    n_ext_confirmed = int((cs["source_origin"] == "deep_g15p5_wide_extension").sum())
    print_status(
        f"Deep RV-confirmed Gaia DR4 FLAME-mass sample: N = {len(cs):,} "
        f"(inner <1k: {n_in_all:,}, mid 1-10k: {n_mid_all:,}, outer >=10k: {n_out_all:,}; "
        f"incl. {n_ext_confirmed:,} new G<15.5 wide binaries)",
        "SUCCESS",
    )

    # =========================================================================
    # 3. EMPIRICAL 66-MONTH 4-CHANNEL MULTIPLICITY CENSUS (INNER vs OUTER)
    # =========================================================================
    inn = cs[cs["sep_AU"] < 1000.0]
    mid = cs[(cs["sep_AU"] >= 1000.0) & (cs["sep_AU"] < 10000.0)]
    out = cs[cs["sep_AU"] >= 10000.0]

    mult_census = {}
    for flag_col, label in [
        ("flag_nss_accel", "nss_acceleration_astro"),
        ("flag_nss_orbit", "nss_two_body_orbit"),
        ("flag_nss_resolved_pair", "nss_resolved_pair_lt4arcsec"),
        ("flag_rvs_orbit", "rvs_two_body_orbit"),
        ("flag_sb2", "all_source_rvs_SB2"),
        ("flag_any_4ch_mult", "union_all_4_channels"),
        ("flag_any_5ch_mult", "union_all_5_channels"),
    ]:
        f_in = float(inn[flag_col].mean())
        f_mid = float(mid[flag_col].mean())
        f_out = float(out[flag_col].mean())
        # Two-proportion Fisher exact test (outer vs inner)
        a = int(out[flag_col].sum())
        b = int(len(out) - a)
        c = int(inn[flag_col].sum())
        d = int(len(inn) - c)
        _, p_fish = stats.fisher_exact([[a, b], [c, d]])
        mult_census[label] = {
            "inner_count": c, "inner_frac": f_in,
            "mid_count": int(mid[flag_col].sum()), "mid_frac": f_mid,
            "outer_count": a, "outer_frac": f_out,
            "outer_minus_inner_pp": float(100.0 * (f_out - f_in)),
            "fisher_p_outer_vs_inner": float(p_fish),
        }
        print_status(
            f"  66-month {label:24s}: inner={100*f_in:5.2f}% ({c:3d}), "
            f"mid={100*f_mid:5.2f}%, outer={100*f_out:5.2f}% ({a:3d}), "
            f"diff={100*(f_out-f_in):+5.2f} pp (Fisher p={p_fish:.3g})",
            "INFO",
        )

    # 66-month acceleration threshold vs wide-binary orbital curvature
    acc_mags = []
    for k in ("1", "2"):
        m = np.isfinite(cs[f"acceleration_ra{k}"]) & np.isfinite(cs[f"acceleration_dec{k}"])
        if m.any():
            # Gaia nss_acceleration_astro is in mas yr^-2 -> convert to uas yr^-2 (* 1000)
            acc_uas = 1000.0 * np.hypot(
                cs.loc[m, f"acceleration_ra{k}"].to_numpy(float),
                cs.loc[m, f"acceleration_dec{k}"].to_numpy(float),
            )
            acc_mags.append(acc_uas)
    acc_all_uas = np.concatenate(acc_mags) if acc_mags else np.array([np.nan])
    # Expected TEP orbital acceleration on sky at s >= 10 kAU: a_TEP ~ 0.25 * g_N -> uas/yr^2
    a_tep_si = 0.25 * out["g_N_any"].to_numpy(float)
    a_tep_uas_yr2 = (a_tep_si / (out["dist_pc"].to_numpy(float) * PC_M)) * (YR_S ** 2) * RAD_TO_UAS
    accel_sensitivity = {
        "n_flagged_components": int(len(acc_all_uas)),
        "nss_accel_p10_uas_yr2": float(np.nanpercentile(acc_all_uas, 10)),
        "nss_accel_median_uas_yr2": float(np.nanmedian(acc_all_uas)),
        "expected_wide_binary_tep_accel_median_uas_yr2": float(np.median(a_tep_uas_yr2)),
        "expected_wide_binary_tep_accel_p90_uas_yr2": float(np.percentile(a_tep_uas_yr2, 90)),
        "threshold_over_signal_ratio": float(np.nanpercentile(acc_all_uas, 10) / np.median(a_tep_uas_yr2)),
    }
    print_status(
        f"  66-month nss_acceleration_astro floor (p10/med) = "
        f"{accel_sensitivity['nss_accel_p10_uas_yr2']:.1f} / {accel_sensitivity['nss_accel_median_uas_yr2']:.1f} uas/yr^2 "
        f"vs. wide-binary TEP orbital curvature = {accel_sensitivity['expected_wide_binary_tep_accel_median_uas_yr2']:.2e} uas/yr^2 "
        f"(ratio = {accel_sensitivity['threshold_over_signal_ratio']:.1e}x)",
        "INFO",
    )

    # =========================================================================
    # 4. 11-FOLD MAXIMUM-PURITY & PURE AP-XP BOOST BATTERY
    # =========================================================================
    rng = np.random.default_rng(RANDOM_SEED)
    clean_4ch = ~cs["flag_any_4ch_mult"]
    clean_5ch = ~cs["flag_any_5ch_mult"]
    no_ipd = (cs["ipd_frac_multi_peak1"].fillna(0) == 0) & (cs["ipd_frac_multi_peak2"].fillna(0) == 0)
    ruwe_11 = (cs["ruwe1"] < 1.1) & (cs["ruwe2"] < 1.1)
    nonvar = (cs["phot_variable_flag1"] != "VARIABLE") & (cs["phot_variable_flag2"] != "VARIABLE")
    rvgof_2 = (cs["rv_renormalised_gof1"].fillna(0) < 2.0) & (cs["rv_renormalised_gof2"].fillna(0) < 2.0)
    pure_xp_only = np.isfinite(cs["mass_total_xp"]) & (cs["mass_flame1"] > 0.1) & (cs["mass_flame2"] > 0.1)
    twelve_fold = clean_5ch & no_ipd & ruwe_11 & nonvar & rvgof_2
    eleven_fold = clean_4ch & no_ipd & ruwe_11 & nonvar & rvgof_2
    bound_core_5ch = clean_5ch & (cs["vt_any"] < 1.5)
    bound_core_4ch = clean_4ch & (cs["vt_any"] < 1.5)

    purity_tests = {}
    for key, mask, vcol, scol in [
        ("all_deep_flame", np.ones(len(cs), dtype=bool), "vt_any", "sig_any"),
        ("pure_apxp_mass_only", pure_xp_only, "vt_xp", "sig_xp"),
        ("veto_all_4ch_66m_multiplicity", clean_4ch, "vt_any", "sig_any"),
        ("veto_all_5ch_66m_incl_resolved_4arcsec", clean_5ch, "vt_any", "sig_any"),
        ("eleven_fold_maximum_purity", eleven_fold, "vt_any", "sig_any"),
        ("twelve_fold_maximum_purity_5ch", twelve_fold, "vt_any", "sig_any"),
        ("zero_outlier_bound_core_4ch_vetoed", bound_core_4ch, "vt_any", "sig_any"),
        ("zero_outlier_bound_core_5ch_vetoed", bound_core_5ch, "vt_any", "sig_any"),
    ]:
        sub = cs[mask]
        s_in = sub[sub["sep_AU"] < 1000.0]
        s_out = sub[sub["sep_AU"] >= 10000.0]
        res = boot_ratio(
            s_in[vcol].to_numpy(float), s_in[scol].to_numpy(float),
            s_out[vcol].to_numpy(float), s_out[scol].to_numpy(float),
            rng,
        )
        purity_tests[key] = res
        print_status(
            f"  {key:36s}: n={res['n_in']:4d}/{res['n_out']:4d}, "
            f"ratio={res['ratio']:.3f} [{res['ci95'][0]:.3f}, {res['ci95'][1]:.3f}] (p={res['p_le_1']:.4g})",
            "SUCCESS",
        )

    # Radial vs tangential conservation on 5-channel-vetoed deep sample (exact 2x2 projected PM covariance)
    c4 = cs[clean_5ch].copy()
    c4_in = c4[c4["sep_AU"] < 1000.0]
    c4_out = c4[c4["sep_AU"] >= 10000.0]
    rad_res = boot_ratio(
        c4_in["vt_rad_any"].to_numpy(float), c4_in["sig_rad_any"].to_numpy(float),
        c4_out["vt_rad_any"].to_numpy(float), c4_out["sig_rad_any"].to_numpy(float),
        rng,
    )
    tan_res = boot_ratio(
        c4_in["vt_tan_any"].to_numpy(float), c4_in["sig_tan_any"].to_numpy(float),
        c4_out["vt_tan_any"].to_numpy(float), c4_out["sig_tan_any"].to_numpy(float),
        rng,
    )
    isotropy = {
        "radial_ratio": rad_res["ratio"],
        "tangential_ratio": tan_res["ratio"],
        "rad_over_tan": float(rad_res["ratio"] / tan_res["ratio"]),
    }
    print_status(
        f"  4-channel-vetoed radial/tangential isotropy: R_rad={rad_res['ratio']:.3f}, "
        f"R_tan={tan_res['ratio']:.3f}, R_rad/R_tan={isotropy['rad_over_tan']:.3f}",
        "INFO",
    )

    # =========================================================================
    # 5. DEEP EQUAL-DISTANCE VERTICAL GALACTIC |Z| DISCRIMINATOR vs MOND+EFE
    # =========================================================================
    def eval_z_split(sub_df, d_lo, d_hi, z_lo_cut=100.0, z_hi_cut=150.0, label=""):
        ed = sub_df[(sub_df["dist_pc"] >= d_lo) & (sub_df["dist_pc"] < d_hi)].copy()
        ed_out = ed[ed["sep_AU"] >= 10000.0]
        ed_in = ed[ed["sep_AU"] < 1000.0]

        lo_out = ed_out[ed_out["abs_z_pc"] < z_lo_cut]
        hi_out = ed_out[ed_out["abs_z_pc"] > z_hi_cut]
        lo_in = ed_in[ed_in["abs_z_pc"] < z_lo_cut]
        hi_in = ed_in[ed_in["abs_z_pc"] > z_hi_cut]

        out_res = boot_diff(
            lo_out["vt_any"].to_numpy(float), lo_out["sig_any"].to_numpy(float),
            hi_out["vt_any"].to_numpy(float), hi_out["sig_any"].to_numpy(float),
            rng,
        )
        in_res = boot_diff(
            lo_in["vt_any"].to_numpy(float), lo_in["sig_any"].to_numpy(float),
            hi_in["vt_any"].to_numpy(float), hi_in["sig_any"].to_numpy(float),
            rng,
        ) if (len(lo_in) >= 20 and len(hi_in) >= 20) else None

        # Forward model predictions on the exact same distance slice (zero free params)
        resp = step031.EmbeddedResponse()
        tpl = step035.build_orbital_templates(200_000, alpha_e=1.0, circular=False, seed=RANDOM_SEED + 77)
        dist_arr = ed["dist_pc"].to_numpy(float)
        scale_arr = 4.740470463533349e-3 * dist_arr
        dpm_vra = ed["pmra_error1"].to_numpy(float) ** 2 + ed["pmra_error2"].to_numpy(float) ** 2
        dpm_vdec = ed["pmdec_error1"].to_numpy(float) ** 2 + ed["pmdec_error2"].to_numpy(float) ** 2
        dpm_cov = (
            ed["pmra_pmdec_corr1"].fillna(0.0).to_numpy(float)
            * ed["pmra_error1"].to_numpy(float) * ed["pmdec_error1"].to_numpy(float)
            + ed["pmra_pmdec_corr2"].fillna(0.0).to_numpy(float)
            * ed["pmra_error2"].to_numpy(float) * ed["pmdec_error2"].to_numpy(float)
        )
        c11 = np.maximum(dpm_vra * scale_arr * scale_arr, 1e-30)
        c22 = np.maximum(dpm_vdec * scale_arr * scale_arr, 1e-30)
        maxcov = 0.999 * np.sqrt(c11 * c22)
        c12 = np.clip(dpm_cov * scale_arr * scale_arr, -maxcov, maxcov)
        l11 = np.sqrt(c11)
        l21 = c12 / l11
        l22 = np.sqrt(np.maximum(c22 - l21 * l21, 0.0))
        z_arr = ed["abs_z_pc"].to_numpy(float)
        car = {
            "sep": ed["sep_AU"].to_numpy(float),
            "vcirc": ed["v_circ_any"].to_numpy(float),
            "sig_vt": ed["sig_any"].to_numpy(float),
            "l11": l11,
            "l21": l21,
            "l22": l22,
            "drv_err": np.hypot(ed["radial_velocity_error1"].to_numpy(float), ed["radial_velocity_error2"].to_numpy(float)),
            "m1": ed["mass1_flame_any"].to_numpy(float),
            "m2": ed["mass2_flame_any"].to_numpy(float),
            "mtot": ed["mass_total_flame_any"].to_numpy(float),
            "z_pc": z_arr,
            "dist": dist_arr,
            "g_N": ed["g_N_any"].to_numpy(float),
            "g_ext": step035.mcmillan_g_ext_si(z_arr),
        }
        rstar = step031.rstar_au(car["mtot"])
        u0_mid_anchor = getattr(step035, "U0_MIDPLANE_DR3_ANCHORED", 0.35)
        z_anchor_pc = getattr(step035, "Z_ANCHOR_PC", 47.0)
        u0_p67 = step032.u0_density_mapping(car["z_pc"], 2.0 / 3.0, u0_mid_anchor, z_anchor_pc)
        u0_p50 = step032.u0_density_mapping(car["z_pc"], 0.5, u0_mid_anchor, z_anchor_pc)
        m_out_arr = (ed["sep_AU"] >= 10000.0).to_numpy()
        m_lo_arr = m_out_arr & (ed["abs_z_pc"] < z_lo_cut).to_numpy()
        m_hi_arr = m_out_arr & (ed["abs_z_pc"] > z_hi_cut).to_numpy()

        def sim_dz(boost_fn, seed_off):
            s = step035.simulate_full_model(
                car, tpl, boost_fn, step035.SEP_EDGES, step035.GN_EDGES, n_real=96, triple_frac=0.0,
                seed=RANDOM_SEED + seed_off
            )
            r_l = float(np.sqrt(np.maximum(np.mean(s["pair_mean_x2"][m_lo_arr]), 1e-8)))
            r_h = float(np.sqrt(np.maximum(np.mean(s["pair_mean_x2"][m_hi_arr]), 1e-8)))
            return {"low_z_rms": r_l, "high_z_rms": r_h, "diff": r_h - r_l}

        pred_tep_p67 = sim_dz(
            lambda c, r3: np.sqrt(1.0 + 2.0 * step035.y_oriented_screened_vec(resp, np.maximum(r3 / rstar, 1e-4), u0_p67)),
            201,
        )
        pred_tep_p50 = sim_dz(
            lambda c, r3: np.sqrt(1.0 + 2.0 * step035.y_oriented_screened_vec(resp, np.maximum(r3 / rstar, 1e-4), u0_p50)),
            202,
        )
        pred_mond_rar = sim_dz(
            lambda c, r3: step035.mond_efe_velocity_boost(
                G_SI * (c["mtot"] * M_SUN) / ((r3 * AU_M) ** 2), c["g_ext"], kind="rar", include_dilation=True
            ),
            203,
        )

        # Chi2 separation between TEP and MOND+EFE on this single channel
        se = max(out_res["se"], 1e-6)
        chi2_tep = ((out_res["diff"] - pred_tep_p67["diff"]) / se) ** 2
        chi2_mond = ((out_res["diff"] - pred_mond_rar["diff"]) / se) ** 2
        chi2_newt = (out_res["diff"] / se) ** 2

        out_dict = {
            "dist_range_pc": [d_lo, d_hi],
            "median_dist_low_z_pc": float(lo_out["dist_pc"].median()),
            "median_dist_high_z_pc": float(hi_out["dist_pc"].median()),
            "median_sep_low_z_au": float(lo_out["sep_AU"].median()),
            "median_sep_high_z_au": float(hi_out["sep_AU"].median()),
            "median_mass_low_z_msun": float(lo_out["mass_total_flame_any"].median()),
            "median_mass_high_z_msun": float(hi_out["mass_total_flame_any"].median()),
            "n_outliers_gt1p5_low_z": int((lo_out["vt_any"] >= 1.5).sum()),
            "n_outliers_gt1p5_high_z": int((hi_out["vt_any"] >= 1.5).sum()),
            "outer_ge10kAU": out_res,
            "inner_lt1kAU_null_control": in_res,
            "predictions": {
                "tep_3d_galactic_p67": pred_tep_p67,
                "tep_3d_galactic_p50": pred_tep_p50,
                "mond_efe_rar": pred_mond_rar,
            },
            "single_channel_chi2": {
                "tep_p67": float(chi2_tep),
                "mond_rar": float(chi2_mond),
                "newton": float(chi2_newt),
                "delta_chi2_mond_minus_tep": float(chi2_mond - chi2_tep),
            },
        }
        print_status(
            f"  |Z| test [{label}] d=[{d_lo},{d_hi}] pc: "
            f"n_lo={out_res['n_low']} (d={out_dict['median_dist_low_z_pc']:.0f}pc, rms={out_res['rms_low']:.3f}) vs "
            f"n_hi={out_res['n_high']} (d={out_dict['median_dist_high_z_pc']:.0f}pc, rms={out_res['rms_high']:.3f}) | "
            f"Delta={out_res['diff']:+.3f} +/- {out_res['se']:.3f} (p_1s={out_res['p_one_sided_gt0']:.4f}) | "
            f"TEP={pred_tep_p67['diff']:+.3f}, MOND={pred_mond_rar['diff']:+.3f} "
            f"(dChi2 MOND-TEP={chi2_mond - chi2_tep:+.2f})",
            "SUCCESS",
        )
        return out_dict

    # Dust-immune mask: either line-resolved RVS mass_flame_spec present on both stars OR low extinction azero_gspphot < 0.10 mag
    dust_safe_mask = (
        (np.isfinite(c4["mass_flame_spec1"]) & np.isfinite(c4["mass_flame_spec2"]))
        | ((c4["azero_gspphot1"].fillna(99.0) < 0.10) & (c4["azero_gspphot2"].fillna(99.0) < 0.10))
    )
    c4_dust_safe = c4[dust_safe_mask].copy()
    c4_rvs_only = c4[np.isfinite(c4["mass_flame_spec1"]) & np.isfinite(c4["mass_flame_spec2"])].copy()

    z_tests = {
        "eqdist_200_450pc_5ch_dust_immune": eval_z_split(c4_dust_safe, 200.0, 450.0, label="200-450pc 5ch dust-immune"),
        "eqdist_200_450pc_5ch_rvs_spec_only": eval_z_split(c4_rvs_only, 200.0, 450.0, label="200-450pc 5ch RVS-spec only"),
        "eqdist_200_450pc_5ch_all_apxp_unfiltered_dust": eval_z_split(c4, 200.0, 450.0, label="200-450pc 5ch unfiltered low-b dust"),
        "eqdist_150_500pc_5ch_dust_immune": eval_z_split(c4_dust_safe, 150.0, 500.0, label="150-500pc 5ch dust-immune"),
    }

    # 100% Mass-Model-Free Kepler-Scaled Physical Velocity Invariant Test (dv_pcorr * sqrt(s / 10^4 AU) [km/s])
    ed_mf = c4_dust_safe[(c4_dust_safe["dist_pc"] >= 200.0) & (c4_dust_safe["dist_pc"] < 450.0) & (c4_dust_safe["sep_AU"] >= 10000.0)]
    lo_mf = ed_mf[ed_mf["abs_z_pc"] < 100.0]
    hi_mf = ed_mf[ed_mf["abs_z_pc"] > 150.0]
    mass_free_z_test = boot_diff(
        lo_mf["dv_kepler_invariant_kms"].to_numpy(float), lo_mf["sig_kepler_invariant_kms"].to_numpy(float),
        hi_mf["dv_kepler_invariant_kms"].to_numpy(float), hi_mf["sig_kepler_invariant_kms"].to_numpy(float),
        rng,
    )
    mass_free_z_test["median_mass_low_z_msun"] = float(lo_mf["mass_total_flame_any"].median())
    mass_free_z_test["median_mass_high_z_msun"] = float(hi_mf["mass_total_flame_any"].median())
    print_status(
        f"  Mass-FREE Kepler invariant dv*sqrt(s/10kAU) [200-450pc 5ch dust-immune, n={len(lo_mf)}/{len(hi_mf)}]: "
        f"lo={mass_free_z_test['rms_low']:.3f} km/s (M={mass_free_z_test['median_mass_low_z_msun']:.2f}) -> "
        f"hi={mass_free_z_test['rms_high']:.3f} km/s (M={mass_free_z_test['median_mass_high_z_msun']:.2f}) | "
        f"Delta={mass_free_z_test['diff']:+.3f} +/- {mass_free_z_test['se']:.3f} km/s (p_1s={mass_free_z_test['p_one_sided_gt0']:.4f})",
        "SUCCESS",
    )

    # Monotonic 3-bin vertical |Z| gradient in dust-immune 5ch-vetoed 200-450 pc outer binaries
    ed_4ch_out = c4_dust_safe[(c4_dust_safe["dist_pc"] >= 200.0) & (c4_dust_safe["dist_pc"] < 450.0) & (c4_dust_safe["sep_AU"] >= 10000.0)]
    z_bins_3 = []
    for zlo, zhi, lbl in [(0.0, 80.0, "<80 pc"), (80.0, 160.0, "80-160 pc"), (160.0, 1000.0, ">160 pc")]:
        bsub = ed_4ch_out[(ed_4ch_out["abs_z_pc"] >= zlo) & (ed_4ch_out["abs_z_pc"] < zhi)]
        vv = bsub["vt_any"].to_numpy(float)
        ss = bsub["sig_any"].to_numpy(float)
        rb = rng.integers(0, len(vv), (3000, len(vv)))
        r_b = np.sqrt(np.maximum(np.mean(vv[rb] ** 2 - ss[rb] ** 2, axis=1), 1e-8))
        z_bins_3.append({
            "label": lbl,
            "n": int(len(bsub)),
            "median_z_pc": float(bsub["abs_z_pc"].median()),
            "median_dist_pc": float(bsub["dist_pc"].median()),
            "rms": rms_noise_corr(vv, ss),
            "err": float(np.std(r_b, ddof=1)),
        })
    print_status(
        "  3-bin equal-distance (200-450 pc, 5ch dust-immune) vertical gradient: "
        + ", ".join(f"{b['label']}: {b['rms']:.3f}+/-{b['err']:.3f} (n={b['n']})" for b in z_bins_3),
        "INFO",
    )

    # =========================================================================
    # 5b. ORTHOGONAL ASTROPHYSICAL & GEOMETRIC INVARIANCE CONTROLS (4CH-VETOED)
    #     - North vs South Galactic hemisphere (b > 0 vs b < 0)
    #     - Pure main-sequence evolutionary stage (evolstage_flame < 360)
    #     - Spectroscopic metallicity split ([M/H] < -0.1 vs >= -0.1)
    #     - Strict distance shells (d < 200 pc, 200-450 pc, d < 450 pc)
    #     - Full 8-bin g_N acceleration curve & strictly disjoint 9-bin joint fit
    # =========================================================================
    b_mid_c4 = 0.5 * (c4["b1"].to_numpy(float) + c4["b2"].to_numpy(float))
    ms_both = (c4["evolstage_flame1"].fillna(999.0) < 360.0) & (c4["evolstage_flame2"].fillna(999.0) < 360.0)
    mh_pair = 0.5 * (c4["mh_gspspec_calib1"].to_numpy(float) + c4["mh_gspspec_calib2"].to_numpy(float))
    mh_fin = np.isfinite(mh_pair)

    invariance_controls = {}
    for key, mask in [
        ("north_galactic_hemisphere_b_gt_0", b_mid_c4 > 0.0),
        ("south_galactic_hemisphere_b_lt_0", b_mid_c4 < 0.0),
        ("pure_main_sequence_evolstage_lt_360", ms_both.to_numpy(bool)),
        ("metal_poor_mh_lt_minus0p1", mh_fin & (mh_pair < -0.1)),
        ("metal_rich_mh_ge_minus0p1", mh_fin & (mh_pair >= -0.1)),
        ("dist_lt_200pc_4ch", (c4["dist_pc"] < 200.0).to_numpy(bool)),
        ("dist_200_450pc_4ch", ((c4["dist_pc"] >= 200.0) & (c4["dist_pc"] < 450.0)).to_numpy(bool)),
        ("dist_lt_450pc_4ch", (c4["dist_pc"] < 450.0).to_numpy(bool)),
    ]:
        sub = c4[mask]
        s_in = sub[sub["sep_AU"] < 1000.0]
        s_out = sub[sub["sep_AU"] >= 10000.0]
        if len(s_in) >= 20 and len(s_out) >= 20:
            res = boot_ratio(
                s_in["vt_any"].to_numpy(float), s_in["sig_any"].to_numpy(float),
                s_out["vt_any"].to_numpy(float), s_out["sig_any"].to_numpy(float),
                rng,
            )
            invariance_controls[key] = res
            print_status(
                f"  Invariance [{key:35s}]: n={res['n_in']:4d}/{res['n_out']:3d}, "
                f"ratio={res['ratio']:.3f} [{res['ci95'][0]:.3f}, {res['ci95'][1]:.3f}] (p={res['p_le_1']:.4g})",
                "SUCCESS",
            )

    # Mass-split acceleration collapse & strictly source_id-disjoint 9-bin model comparison on 4ch-vetoed N=4,007 sample
    print_status(f"Running full 8-bin g_N curve & strictly disjoint 9-bin joint comparison on 4ch-vetoed N={len(c4):,} sample...", "INFO")
    c4_for_s35 = c4.copy()
    c4_for_s35["vt_spec_pcorr"] = c4_for_s35["vt_any"]
    c4_for_s35["sig_vt_spec"] = c4_for_s35["sig_any"]
    c4_for_s35["g_N"] = c4_for_s35["g_N_any"]
    obs_gn_4ch, err_gn_4ch, cov_gn_4ch, boot_gn_4ch, cnt_gn_4ch, med_gn_4ch = step035.compute_observed_binned_and_cov(
        c4_for_s35, "g_N", step035.GN_EDGES, n_boot=3000, seed=RANDOM_SEED + 301
    )

    # Strictly disjoint environmental channel excluding ALL source_id pairs in c4
    ids_c4 = set(zip(c4["dr3_source_id1"].astype(np.int64), c4["dr3_source_id2"].astype(np.int64)))
    resp_all = step031.EmbeddedResponse()
    tpl_all = step035.build_orbital_templates(250_000, alpha_e=1.0, circular=False, seed=RANDOM_SEED + 302)
    env_disj_4ch = step035.compute_strictly_disjoint_env_channel(ids_c4, step031, step032, tpl_all, resp_all, n_boot=3000)

    # Build carrier for all 4,007 4ch-vetoed binaries
    dist_c4 = c4["dist_pc"].to_numpy(float)
    sc_c4 = 4.740470463533349e-3 * dist_c4
    dpm_vra4 = c4["pmra_error1"].to_numpy(float) ** 2 + c4["pmra_error2"].to_numpy(float) ** 2
    dpm_vdec4 = c4["pmdec_error1"].to_numpy(float) ** 2 + c4["pmdec_error2"].to_numpy(float) ** 2
    dpm_cov4 = (
        c4["pmra_pmdec_corr1"].fillna(0.0).to_numpy(float) * c4["pmra_error1"].to_numpy(float) * c4["pmdec_error1"].to_numpy(float)
        + c4["pmra_pmdec_corr2"].fillna(0.0).to_numpy(float) * c4["pmra_error2"].to_numpy(float) * c4["pmdec_error2"].to_numpy(float)
    )
    c11_4 = np.maximum(dpm_vra4 * sc_c4 * sc_c4, 1e-30)
    c22_4 = np.maximum(dpm_vdec4 * sc_c4 * sc_c4, 1e-30)
    maxc4 = 0.999 * np.sqrt(c11_4 * c22_4)
    c12_4 = np.clip(dpm_cov4 * sc_c4 * sc_c4, -maxc4, maxc4)
    l11_4 = np.sqrt(c11_4)
    l21_4 = c12_4 / l11_4
    l22_4 = np.sqrt(np.maximum(c22_4 - l21_4 * l21_4, 0.0))
    z_c4 = c4["abs_z_pc"].to_numpy(float)
    car_c4 = {
        "sep": c4["sep_AU"].to_numpy(float),
        "vcirc": c4["v_circ_any"].to_numpy(float),
        "sig_vt": c4["sig_any"].to_numpy(float),
        "l11": l11_4, "l21": l21_4, "l22": l22_4,
        "drv_err": np.hypot(c4["radial_velocity_error1"].to_numpy(float), c4["radial_velocity_error2"].to_numpy(float)),
        "m1": c4["mass1_flame_any"].to_numpy(float),
        "m2": c4["mass2_flame_any"].to_numpy(float),
        "mtot": c4["mass_total_flame_any"].to_numpy(float),
        "z_pc": z_c4, "dist": dist_c4,
        "g_N": c4["g_N_any"].to_numpy(float),
        "g_ext": step035.mcmillan_g_ext_si(z_c4),
    }
    rstar_c4 = step031.rstar_au(car_c4["mtot"])
    u0_c4_p50 = step032.u0_density_mapping(z_c4, 0.5, 0.35, 47.0)
    u0_c4_p67 = step032.u0_density_mapping(z_c4, 2.0 / 3.0, 0.35, 47.0)
    u0_c4_const = np.full_like(z_c4, 0.35)

    deep_joint_9bin = {}

    for idx_m, (mkey, mlabel, bfn, tf, npar, env_key) in enumerate([
        ("newton_thermal", "Newtonian gravity (thermal)", lambda c, r3: np.ones_like(r3), 0.0, 0, "newton_thermal"),
        ("newton_triples_20pct", "Newtonian + 20% filtered triples", lambda c, r3: np.ones_like(r3), 0.20, 1, "newton_triples_20pct"),
        ("mond_efe_standard", "MOND + EFE (Standard nu)", lambda c, r3: step035.mond_efe_velocity_boost(G_SI * (c["mtot"] * M_SUN) / ((r3 * AU_M) ** 2), c["g_ext"], kind="standard", include_dilation=True), 0.0, 0, "mond_efe_standard"),
        ("mond_efe_rar", "MOND + EFE (McGaugh RAR nu)", lambda c, r3: step035.mond_efe_velocity_boost(G_SI * (c["mtot"] * M_SUN) / ((r3 * AU_M) ** 2), c["g_ext"], kind="rar", include_dilation=True), 0.0, 0, "mond_efe_rar"),
        ("tep_constant_u0_0p35", "Constant-u0 TEP PDE (u0=0.35)", lambda c, r3: np.sqrt(1.0 + 2.0 * step035.y_oriented_screened_vec(resp_all, np.maximum(r3 / rstar_c4, 1e-4), u0_c4_const)), 0.0, 1, "tep_constant_u0_0p35"),
        ("tep_3d_galactic_p50", "3D-Galactic TEP PDE (u_mid=0.35, p=1/2)", lambda c, r3: np.sqrt(1.0 + 2.0 * step035.y_oriented_screened_vec(resp_all, np.maximum(r3 / rstar_c4, 1e-4), u0_c4_p50)), 0.0, 1, "tep_3d_galactic_p50"),
        ("tep_3d_galactic_p67", "3D-Galactic TEP PDE (u_mid=0.35, p=2/3)", lambda c, r3: np.sqrt(1.0 + 2.0 * step035.y_oriented_screened_vec(resp_all, np.maximum(r3 / rstar_c4, 1e-4), u0_c4_p67)), 0.0, 2, "tep_3d_galactic_p67"),
    ]):
        sim = step035.simulate_full_model(
            car_c4, tpl_all, bfn, step035.SEP_EDGES, step035.GN_EDGES, n_real=512, triple_frac=tf, seed=RANDOM_SEED + 400
        )
        sc_gn = step035.score_ratio_profile(sim["gn_rms"], obs_gn_4ch, boot_gn_4ch, n_params=npar, ref_bins=(6, 7))
        c2_gn = float(sc_gn["chi2_shape_6dof"])
        c2_env = float(env_disj_4ch["models"][env_key]["chi2_cov_3dof"])
        c2_tot = c2_gn + c2_env
        dof_tot = 9 - npar
        p_tot = float(stats.chi2.sf(c2_tot, dof_tot))
        aic = c2_tot + 2.0 * npar
        deep_joint_9bin[mkey] = {
            "label": mlabel,
            "k": npar,
            "pred_outer_inner_ratio": float(sim["outer_inner_ratio"]),
            "chi2_gn_6bin": c2_gn,
            "chi2_env_3bin_disjoint": c2_env,
            "chi2_total_9bin": c2_tot,
            "dof": dof_tot,
            "p_value": p_tot,
            "aic": aic,
        }
    best_aic = min(v["aic"] for v in deep_joint_9bin.values())
    for mkey, v in deep_joint_9bin.items():
        v["delta_aic"] = float(v["aic"] - best_aic)
        print_status(
            f"  Deep 9-bin (N={len(c4):,}+disj {env_disj_4ch['n_disjoint_env_systems']:,}, excl {env_disj_4ch['n_excluded_overlap']}) [{mkey:22s}]: "
            f"k={v['k']} | gN={v['chi2_gn_6bin']:5.2f} + Env={v['chi2_env_3bin_disjoint']:4.2f} => "
            f"TOTAL={v['chi2_total_9bin']:5.2f} (p={v['p_value']:.4g}, dAIC={v['delta_aic']:+5.1f})",
            "SUCCESS" if v["delta_aic"] < 2.5 else "INFO",
        )

    # Mass-split g_N collapse on 4ch-vetoed deep FLAME sample (M < 2.0 vs M >= 2.0 M_sun)
    ms_edges = np.array([1e-12, 1e-10, 1e-9, 1e-8, 1e-6])
    lo_m = c4[c4["mass_total_flame_any"] < 2.0]
    hi_m = c4[c4["mass_total_flame_any"] >= 2.0]
    def _gn_norm_4(df_sub):
        rs, es = [], []
        for i in range(4):
            b = df_sub[(df_sub["g_N_any"] >= ms_edges[i]) & (df_sub["g_N_any"] < ms_edges[i + 1])]
            vv, ss = b["vt_any"].to_numpy(float), b["sig_any"].to_numpy(float)
            rb = rng.integers(0, len(vv), (2000, len(vv)))
            val = rms_noise_corr(vv, ss)
            err = float(np.std(np.sqrt(np.maximum(np.mean(vv[rb] ** 2 - ss[rb] ** 2, axis=1), 1e-8)), ddof=1))
            rs.append(val); es.append(err)
        rs, es = np.array(rs), np.array(es)
        return rs / rs[-1], np.sqrt((es / rs[-1]) ** 2 + (rs * es[-1] / (rs[-1] ** 2)) ** 2)
    r_lm, e_lm = _gn_norm_4(lo_m)
    r_hm, e_hm = _gn_norm_4(hi_m)
    chi2_ms_collapse = float(np.sum(((r_lm[:3] - r_hm[:3]) ** 2) / (e_lm[:3] ** 2 + e_hm[:3] ** 2)))
    p_ms_collapse = float(stats.chi2.sf(chi2_ms_collapse, 3))
    mass_split_4ch = {
        "n_low_mass_lt2": int(len(lo_m)),
        "n_high_mass_ge2": int(len(hi_m)),
        "chi2_3dof": chi2_ms_collapse,
        "p_value": p_ms_collapse,
    }
    print_status(
        f"  4ch-vetoed mass-split g_N collapse (n={len(lo_m):,}/{len(hi_m):,}): chi2_3={chi2_ms_collapse:.2f} (p={p_ms_collapse:.3f})",
        "SUCCESS",
    )

    # =========================================================================
    # 5c. GAIA DR4 CATALOG-TRAP & NOISE-INFLATION AUDIT (GRVS=11, plx bias, sig35, 1.25x/1.50x)
    # =========================================================================
    dr4_trap_audit = {
        "noise_inflation_stress": {},
        "cov_gn_6x6_condition_number": float(sc_gn["cov_condition_number"]),
        "cov_gn_6x6_min_eigenvalue": float(sc_gn["cov_min_eigenvalue"]),
        "cov_env_3x3_condition_number": float(env_disj_4ch["cov_condition_number"]),
        "cov_env_3x3_min_eigenvalue": float(env_disj_4ch["cov_min_eigenvalue"]),
    }
    ed_stress = c4_dust_safe[(c4_dust_safe["dist_pc"] >= 200.0) & (c4_dust_safe["dist_pc"] < 450.0) & (c4_dust_safe["sep_AU"] >= 10000.0)]
    for mult_k, mult_v in [("1p00x", 1.0), ("1p25x", 1.25), ("1p50x", 1.50)]:
        ri_m = rms_noise_corr(c4_in["vt_any"].to_numpy(float), mult_v * c4_in["sig_any"].to_numpy(float))
        ro_m = rms_noise_corr(c4_out["vt_any"].to_numpy(float), mult_v * c4_out["sig_any"].to_numpy(float))
        lo_m = ed_stress[ed_stress["abs_z_pc"] < 100.0]
        hi_m = ed_stress[ed_stress["abs_z_pc"] > 150.0]
        dz_m = rms_noise_corr(hi_m["vt_any"].to_numpy(float), mult_v * hi_m["sig_any"].to_numpy(float)) - rms_noise_corr(lo_m["vt_any"].to_numpy(float), mult_v * lo_m["sig_any"].to_numpy(float))
        dr4_trap_audit["noise_inflation_stress"][mult_k] = {
            "rms_ratio": float(ro_m / ri_m),
            "dust_immune_z_diff": float(dz_m),
        }
    audit_flags_path = PROJECT_ROOT / "data" / "processed" / "gaia_dr4_audit_flags_cache.parquet"
    sig35_path = PROJECT_ROOT / "data" / "processed" / "gaia_dr4_sig35_cache.parquet"
    if audit_flags_path.exists():
        af = pd.read_parquet(audit_flags_path)
        if sig35_path.exists():
            af = af.merge(pd.read_parquet(sig35_path), on="source_id", how="left")
        a1 = af.rename(columns={c: f"af_{c}1" for c in af.columns if c != "source_id"})
        a2 = af.rename(columns={c: f"af_{c}2" for c in af.columns if c != "source_id"})
        c4_af = c4.merge(a1, left_on="dr3_source_id1", right_on="source_id", how="left").drop(columns=["source_id"], errors="ignore")
        c4_af = c4_af.merge(a2, left_on="dr3_source_id2", right_on="source_id", how="left").drop(columns=["source_id"], errors="ignore")
        dr4_trap_audit["n_rv_invalid_nonzero"] = int(((c4_af["af_rv_invalid_reason1"].fillna(0) != 0) | (c4_af["af_rv_invalid_reason2"].fillna(0) != 0)).sum())
        dr4_trap_audit["n_rv_origin_non_allsource"] = int(((c4_af["af_radial_velocity_origin1"] != "all_source_rvs") | (c4_af["af_radial_velocity_origin2"] != "all_source_rvs")).sum())
        dr4_trap_audit["n_astro_origin_non_allsource"] = int(((c4_af["af_astrometry_origin1"] != "all_source_astrometry") | (c4_af["af_astrometry_origin2"] != "all_source_astrometry")).sum())
        for g_lbl, g_m in [
            ("grvs_le_11_epoch_med", (c4_af["af_external_apparent_grvs1"] <= 11.0) & (c4_af["af_external_apparent_grvs2"] <= 11.0)),
            ("grvs_gt_11_combined_ccf", (c4_af["af_external_apparent_grvs1"] > 11.0) & (c4_af["af_external_apparent_grvs2"] > 11.0)),
        ]:
            sub_g = c4_af[g_m]
            si_g, so_g = sub_g[sub_g["sep_AU"] < 1000.0], sub_g[sub_g["sep_AU"] >= 10000.0]
            dr4_trap_audit[g_lbl] = {
                "n_in": int(len(si_g)), "n_out": int(len(so_g)),
                "rms_ratio": float(rms_noise_corr(so_g["vt_any"].to_numpy(float), so_g["sig_any"].to_numpy(float)) / rms_noise_corr(si_g["vt_any"].to_numpy(float), si_g["sig_any"].to_numpy(float))),
            }
        # tentative_parallax_bias correction: plx_corr = plx - bias
        w1p = 1.0 / (c4_af["parallax_error1"].to_numpy(float) ** 2)
        w2p = 1.0 / (c4_af["parallax_error2"].to_numpy(float) ** 2)
        pm_o = (w1p * c4_af["parallax1"].to_numpy(float) + w2p * c4_af["parallax2"].to_numpy(float)) / (w1p + w2p)
        pm_n = (w1p * (c4_af["parallax1"].to_numpy(float) - c4_af["af_tentative_parallax_bias1"].fillna(0.0).to_numpy(float)) + w2p * (c4_af["parallax2"].to_numpy(float) - c4_af["af_tentative_parallax_bias2"].fillna(0.0).to_numpy(float))) / (w1p + w2p)
        sc_pb = (pm_o / pm_n) ** 1.5
        c4_af["vt_pb"] = c4_af["vt_any"] * sc_pb
        c4_af["sig_pb"] = c4_af["sig_any"] * sc_pb
        si_pb, so_pb = c4_af[c4_af["sep_AU"] < 1000.0], c4_af[c4_af["sep_AU"] >= 10000.0]
        ds_pb = (np.isfinite(c4_af["mass_flame_spec1"]) & np.isfinite(c4_af["mass_flame_spec2"])) | ((c4_af["azero_gspphot1"].fillna(99.0) < 0.10) & (c4_af["azero_gspphot2"].fillna(99.0) < 0.10))
        ed_pb = c4_af[ds_pb & (c4_af["dist_pc"] >= 200.0) & (c4_af["dist_pc"] < 450.0) & (c4_af["sep_AU"] >= 10000.0)]
        lo_pb, hi_pb = ed_pb[ed_pb["abs_z_pc"] < 100.0], ed_pb[ed_pb["abs_z_pc"] > 150.0]
        dr4_trap_audit["tentative_parallax_bias_corrected"] = {
            "median_bias_uas": float(1000.0 * np.nanmedian(c4_af["af_tentative_parallax_bias1"])),
            "rms_ratio": float(rms_noise_corr(so_pb["vt_pb"].to_numpy(float), so_pb["sig_pb"].to_numpy(float)) / rms_noise_corr(si_pb["vt_pb"].to_numpy(float), si_pb["sig_pb"].to_numpy(float))),
            "dust_immune_z_diff": float(rms_noise_corr(hi_pb["vt_pb"].to_numpy(float), hi_pb["sig_pb"].to_numpy(float)) - rms_noise_corr(lo_pb["vt_pb"].to_numpy(float), lo_pb["sig_pb"].to_numpy(float))),
        }
        if "af_astro_scanangle_sig351" in c4_af.columns:
            s35_max = np.maximum(c4_af["af_astro_scanangle_sig351"].fillna(0.0), c4_af["af_astro_scanangle_sig352"].fillna(0.0))
            for thr_lbl, thr_v in [("sig35_lt_5", 5.0), ("sig35_lt_3", 3.0)]:
                sub_s = c4_af[s35_max < thr_v]
                si_s, so_s = sub_s[sub_s["sep_AU"] < 1000.0], sub_s[sub_s["sep_AU"] >= 10000.0]
                ds_s = (np.isfinite(sub_s["mass_flame_spec1"]) & np.isfinite(sub_s["mass_flame_spec2"])) | ((sub_s["azero_gspphot1"].fillna(99.0) < 0.10) & (sub_s["azero_gspphot2"].fillna(99.0) < 0.10))
                ed_s = sub_s[ds_s & (sub_s["dist_pc"] >= 200.0) & (sub_s["dist_pc"] < 450.0) & (sub_s["sep_AU"] >= 10000.0)]
                lo_s, hi_s = ed_s[ed_s["abs_z_pc"] < 100.0], ed_s[ed_s["abs_z_pc"] > 150.0]
                dr4_trap_audit[thr_lbl] = {
                    "n_total": int(len(sub_s)), "n_in": int(len(si_s)), "n_out": int(len(so_s)),
                    "rms_ratio": float(rms_noise_corr(so_s["vt_any"].to_numpy(float), so_s["sig_any"].to_numpy(float)) / rms_noise_corr(si_s["vt_any"].to_numpy(float), si_s["sig_any"].to_numpy(float))),
                    "dust_immune_z_diff_rms": float(rms_noise_corr(hi_s["vt_any"].to_numpy(float), hi_s["sig_any"].to_numpy(float)) - rms_noise_corr(lo_s["vt_any"].to_numpy(float), lo_s["sig_any"].to_numpy(float))),
                    "dust_immune_z_diff_median": float(hi_s["vt_any"].median() - lo_s["vt_any"].median()),
                }

    # =========================================================================
    # 6. SAVE SUMMARY & PUBLICATION FIGURE
    # =========================================================================
    summary = {
        "sample": {
            "n_total_confirmed_flame": int(len(cs)),
            "n_inner_lt1k": n_in_all,
            "n_mid_1_10k": n_mid_all,
            "n_outer_ge10k": n_out_all,
            "n_new_g15p5_wide_confirmed": n_ext_confirmed,
            "n_5ch_vetoed_total": int(len(c4)),
        },
        "apxp_vs_aprvs_mass_xval": mass_xval,
        "multiplicity_66m_5ch_census": mult_census,
        "accel_66m_sensitivity": accel_sensitivity,
        "purity_battery": purity_tests,
        "invariance_controls_5ch": invariance_controls,
        "mass_split_gn_collapse_5ch": mass_split_4ch,
        "disjoint_env_channel_n_systems": int(env_disj_4ch["n_disjoint_env_systems"]),
        "disjoint_env_excluded_overlap": int(env_disj_4ch["n_excluded_overlap"]),
        "deep_joint_9bin_5ch": deep_joint_9bin,
        "radial_tangential_isotropy_5ch": isotropy,
        "vertical_z_discriminator": z_tests,
        "mass_free_kepler_invariant_z_test": mass_free_z_test,
        "vertical_z_3bin_gradient_200_450pc": z_bins_3,
        "dr4_data_trap_and_noise_audit": dr4_trap_audit,
    }
    out_json = PROJECT_ROOT / "results" / "outputs" / "step_036_deep_apxp_multiplicity_summary.json"
    out_json.write_text(json.dumps(summary, indent=2), encoding="utf-8")
    print_status(f"Saved Step 036 summary to {out_json}", "SUCCESS")

    # 2x2 diagnostic figure (Corpus Publication Style)
    from scripts.utils.style import set_pub_style, CORPUS_PALETTE, style_axes
    set_pub_style(scale=0.95, dpi=300)

    fig, axes = plt.subplots(2, 2, figsize=(13.4, 9.8), dpi=300)

    # (a) AP-XP vs AP-RVS FLAME mass cross-validation
    ax = axes[0, 0]
    ax.hexbin(ov["mass_flame_spec"], ov["mass_flame"], gridsize=45, cmap="Blues", mincnt=1, extent=(0.4, 2.2, 0.4, 2.2))
    ax.plot([0.4, 2.2], [0.4, 2.2], "--", color=CORPUS_PALETTE["navy"], lw=1.4, label="1:1 identity")
    ax.set_xlabel(r"Gaia DR4 AP-RVS $M_{\rm FLAME,spec}$ ($M_\odot$)")
    ax.set_ylabel(r"Gaia DR4 AP-XP $M_{\rm FLAME}$ ($M_\odot$)")
    ax.set_title(f"(a) FLAME Mass Cross-Validation ($N={len(ov):,}$ stars)", pad=8, fontweight="bold")
    ax.text(
        0.04, 0.94,
        f"Median ratio = {mass_xval['median_ratio_xp_over_spec']:.4f}\n"
        f"MAD scatter = {mass_xval['mad_sigma_ratio']:.4f}\n"
        f"Pearson $r$ = {mass_xval['pearson_r']:.4f}",
        transform=ax.transAxes, va="top", fontsize=8.8, color=CORPUS_PALETTE["navy"],
        bbox=dict(boxstyle="round,pad=0.4", facecolor="white", alpha=0.92, edgecolor=CORPUS_PALETTE["grid"]),
    )
    ax.legend(loc="lower right", frameon=True, edgecolor=CORPUS_PALETTE["grid"], fontsize=8.5)
    style_axes(ax)

    # (b) 66-month 5-channel multiplicity incidence (inner vs outer)
    ax = axes[0, 1]
    ch_keys = ["nss_acceleration_astro", "nss_two_body_orbit", "nss_resolved_pair_lt4arcsec", "rvs_two_body_orbit", "all_source_rvs_SB2", "union_all_5_channels"]
    ch_lbls = ["NSS\nAccel.", "NSS\n2-Body", "NSS\n<4'' Pair", "RVS\n2-Body", "RVS\nSB2", "Union\n(All 5)"]
    x = np.arange(len(ch_keys))
    w = 0.36
    vals_in = [100.0 * mult_census[k]["inner_frac"] for k in ch_keys]
    vals_out = [100.0 * mult_census[k]["outer_frac"] for k in ch_keys]
    ax.bar(x - w / 2, vals_in, w, color=CORPUS_PALETTE["navy"], alpha=0.88, edgecolor=CORPUS_PALETTE["navy"], linewidth=0.5, label=f"Inner $<1$ kAU ($n={n_in_all:,}$)")
    ax.bar(x + w / 2, vals_out, w, color=CORPUS_PALETTE["crimson"], alpha=0.88, edgecolor=CORPUS_PALETTE["crimson_dark"], linewidth=0.5, label=f"Outer $\\geq 10$ kAU ($n={n_out_all:,}$)")
    for i, (vi, vo) in enumerate(zip(vals_in, vals_out)):
        ax.text(i - w / 2, vi + 0.25, f"{vi:.1f}%", ha="center", va="bottom", fontsize=7.6, color=CORPUS_PALETTE["navy"])
        ax.text(i + w / 2, vo + 0.25, f"{vo:.1f}%", ha="center", va="bottom", fontsize=7.6, color="#1f2937")
    p_union = mult_census["union_all_5_channels"]["fisher_p_outer_vs_inner"]
    ax.text(len(ch_keys) - 1, max(vals_in[-1], vals_out[-1]) + 1.15, f"Fisher $p={p_union:.3f}$",
            ha="center", va="bottom", fontsize=8.0, color=CORPUS_PALETTE["navy"], style="italic")
    ax.set_xticks(x)
    ax.set_xticklabels(ch_lbls, fontsize=8.5)
    ax.set_ylabel("Flagged Binary Fraction (%)")
    ax.set_title("(b) Empirical 66-Month 5-Channel Multiplicity Census", pad=8, fontweight="bold")
    ax.set_ylim(0, max(max(vals_in), max(vals_out)) * 1.32)
    ax.legend(frameon=True, edgecolor=CORPUS_PALETTE["grid"], fontsize=8.5, loc="upper left")
    style_axes(ax, grid_axis="y")

    # (c) 12-fold maximum-purity boost battery
    ax = axes[1, 0]
    p_keys = [
        ("all_deep_flame", "All Deep FLAME\n(3D persp. corr.)"),
        ("pure_apxp_mass_only", "Pure AP-XP\nMass Only"),
        ("veto_all_5ch_66m_incl_resolved_4arcsec", "5-Channel 66m\nMult. Vetoed"),
        ("twelve_fold_maximum_purity_5ch", "12-Fold Max.\nPurity Veto"),
        ("zero_outlier_bound_core_5ch_vetoed", "Bound Core\n($\\tilde{v}<1.5$, 5ch)"),
    ]
    y_pos = np.arange(len(p_keys))
    ratios = [purity_tests[k]["ratio"] for k, _ in p_keys]
    err_lo = [purity_tests[k]["ratio"] - purity_tests[k]["ci95"][0] for k, _ in p_keys]
    err_hi = [purity_tests[k]["ci95"][1] - purity_tests[k]["ratio"] for k, _ in p_keys]
    ax.axvline(1.0, color=CORPUS_PALETTE["slate"], ls="--", lw=1.3, label="Newtonian null (1.00)")
    ax.axvline(1.18, color=CORPUS_PALETTE["crimson"], ls=":", lw=1.6, label="3D-Galactic TEP PDE (~1.18)")
    ax.errorbar(ratios, y_pos, xerr=[err_lo, err_hi], fmt="o", color=CORPUS_PALETTE["navy"], ecolor=CORPUS_PALETTE["navy"], capsize=4, lw=1.8, ms=7)
    for i, (k, _) in enumerate(p_keys):
        r = purity_tests[k]
        ax.text(r["ci95"][1] + 0.009, i, f"{r['ratio']:.3f} ($n_{{\\rm out}}={r['n_out']}$)", va="center", fontsize=8.4, color=CORPUS_PALETTE["navy"])
    ax.set_yticks(y_pos)
    ax.set_yticklabels([lbl for _, lbl in p_keys])
    ax.set_xlabel(r"Outer ($\geq 10$ kAU) / Inner ($<1$ kAU) Noise-Corrected RMS Ratio")
    ax.set_title("(c) Deep FLAME & 12-Fold Multiplicity-Vetoed Boost", pad=8, fontweight="bold")
    ax.set_xlim(0.95, 1.42)
    ax.set_ylim(len(p_keys) + 0.15, -0.65)
    ax.legend(loc="lower right", frameon=True, edgecolor=CORPUS_PALETTE["grid"], fontsize=8.0)
    style_axes(ax, grid_axis="x")

    # (d) Equal-distance vertical |Z| gradient (dust-immune 5ch vetoed) & opposite-sign MOND+EFE discriminator
    ax = axes[1, 1]
    z_meds = [b["median_z_pc"] for b in z_bins_3]
    z_rms = [b["rms"] for b in z_bins_3]
    z_err = [b["err"] for b in z_bins_3]
    ax.errorbar(z_meds, z_rms, yerr=z_err, fmt="s-", color=CORPUS_PALETTE["navy"], ecolor=CORPUS_PALETTE["navy"], lw=2.0, ms=7, capsize=4, label="Gaia DR4 (200–450 pc, 5ch dust-immune)")
    for b in z_bins_3:
        ax.annotate(f"n={b['n']}", (b["median_z_pc"], b["rms"] + b["err"] + 0.009), ha="center", fontsize=8.5, color=CORPUS_PALETTE["navy"])

    z4 = z_tests["eqdist_200_450pc_5ch_dust_immune"]
    z_rvs = z_tests["eqdist_200_450pc_5ch_rvs_spec_only"]
    z_x = np.array([z_meds[0], z_meds[-1]])
    y0 = z_rms[0]
    ax.plot(z_x, [y0, y0 + z4["predictions"]["tep_3d_galactic_p50"]["diff"]], "--", color=CORPUS_PALETTE["crimson"], lw=2.2,
            label=f"3D-Galactic TEP (DR3 $p=1/2$): $\\Delta={z4['predictions']['tep_3d_galactic_p50']['diff']:+.3f}$")
    ax.plot(z_x, [y0, y0 + z4["predictions"]["mond_efe_rar"]["diff"]], ":", color=CORPUS_PALETTE["blue"], lw=2.2,
            label=f"MOND+EFE (RAR): $\\Delta={z4['predictions']['mond_efe_rar']['diff']:+.3f}$")
    ax.set_xlabel(r"Galactic Vertical Height $|Z|$ (pc)")
    ax.set_ylabel(r"Outer ($\geq 10$ kAU) Noise-Corrected $\tilde{v}_{\rm rms}$")
    ax.set_title("(d) Dust-Controlled Distance-Shell $|Z|$ Test", pad=8, fontweight="bold")
    ax.set_ylim(0.555, 0.825)
    ax.text(
        0.035, 0.96,
        f"200–450 pc ($|Z|<100$ vs $>150$ pc, 5ch):\n"
        f"Dust-immune: $\\Delta={z4['outer_ge10kAU']['diff']:+.3f}\\pm{z4['outer_ge10kAU']['se']:.3f}$ ($p_{{\\rm 1s}}={z4['outer_ge10kAU']['p_one_sided_gt0']:.3f}$, $n={z4['outer_ge10kAU']['n_low']}/{z4['outer_ge10kAU']['n_high']}$)\n"
        f"RVS-spec only: $\\Delta={z_rvs['outer_ge10kAU']['diff']:+.3f}\\pm{z_rvs['outer_ge10kAU']['se']:.3f}$ ($p_{{\\rm 1s}}={z_rvs['outer_ge10kAU']['p_one_sided_gt0']:.3f}$, $n={z_rvs['outer_ge10kAU']['n_low']}/{z_rvs['outer_ge10kAU']['n_high']}$)\n"
        f"Mass-free $\\Delta v\\sqrt{{s}}$: ${mass_free_z_test['diff']:+.3f}$ km/s ($p_{{\\rm 1s}}={mass_free_z_test['p_one_sided_gt0']:.3f}$)",
        transform=ax.transAxes, va="top", fontsize=7.8, color=CORPUS_PALETTE["navy"],
        bbox=dict(boxstyle="round,pad=0.38", facecolor="white", alpha=0.95, edgecolor=CORPUS_PALETTE["grid"]),
    )
    ax.legend(loc="lower right", frameon=True, edgecolor=CORPUS_PALETTE["grid"], fontsize=8.0)
    style_axes(ax)

    plt.tight_layout(pad=1.6)
    fig_path = PROJECT_ROOT / "results" / "figures" / "step_036_deep_apxp_multiplicity_and_z.png"
    fig.savefig(fig_path, dpi=300, bbox_inches="tight")
    plt.close(fig)
    print_status(f"Saved Step 036 figure to {fig_path}", "SUCCESS")


if __name__ == "__main__":
    log_dir = PROJECT_ROOT / "logs"
    log_dir.mkdir(parents=True, exist_ok=True)
    logger = TEPLogger("step_036", str(log_dir / "step_036_deep_apxp_multiplicity_and_z.log"))
    set_step_logger(logger)
    run_step_036()
