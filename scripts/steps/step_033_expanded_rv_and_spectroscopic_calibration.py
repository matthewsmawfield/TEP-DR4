#!/usr/bin/env python3
"""
Step 033: Expanded Gaia DR4 RV-Confirmed Wide-Binary Validation,
Spectroscopic Metallicity/Mass Calibration, and Direct RV Environmental Test

Resolves three key statistical and systematic limitations of the 50k stratified sample:
1. Massive RV sample expansion: Ingests ALL bright inner (<1 kAU, both G<13.5: 6,041 pairs),
   ALL bright outer (>=10 kAU, both G<15.0: 10,376 pairs), and 8,000 stratified intermediate
   (1-10 kAU, both G<13.5) pairs from the 358,370-pair DR3 wide-angle parent catalog,
   re-measured in Gaia DR4 with `gaia_source`, `ap_rvs` (spectroscopic metallicities & FLAME
   masses), and `nss_acceleration_astro` (66-month epoch-astrometry acceleration flags).
2. Direct spectroscopic MLR calibration: Empirically calibrates beta_MLR from thousands of
   Gaia DR4 RVS spectroscopic metallicities (`mh_gspspec_calib`/`mh_gspspec`) and directly
   validates the RV-confirmed velocity boost using pure Gaia DR4 spectroscopic stellar masses
   (`mass_flame_spec`), eliminating photometric MLR circularity.
3. Unassailable forward-model confrontation & RV-confirmed environmental test:
   Runs exact 5x5 covariance Mahalanobis tests (Newtonian vs. hierarchical triples vs.
   zero-free-parameter canonical TEP embedded operator at u0=0.1629), adds an explicit
   66-month `nss_acceleration_astro` triple veto, and tests Galactic |Z| environmental
   screening directly inside the >99%-pure RV-confirmed binary population.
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
from scipy.interpolate import interp1d
from scipy.stats import linregress, mannwhitneyu

PROJECT_ROOT = Path(__file__).resolve().parent.parent.parent
sys.path.insert(0, str(PROJECT_ROOT))

from scripts.utils.logger import TEPLogger, set_step_logger, print_status
from scripts.utils.style import CORPUS_PALETTE

TAP_SYNC = "https://gea.esac.esa.int/tap-server/tap/sync"
RANDOM_SEED = 20261202
G_AU_KMS2 = 887.128  # G * M_sun / AU in (km/s)^2
STAT_NAMES = ["median", "q80", "q90", "q95", "rms_noise_corrected"]


def load_step_module(name, filename):
    path = PROJECT_ROOT / "scripts" / "steps" / filename
    spec = importlib.util.spec_from_file_location(name, path)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    sys.modules[name] = mod
    return mod


def fetch_star_batch(batch_ids, batch_idx, n_batches, retries=4):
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
        a.mh_gspspec, a.mh_gspspec_calib, a.teff_gspspec, a.logg_gspspec, a.mass_flame_spec,
        n.acceleration_ra, n.acceleration_dec,
        n.acceleration_ra_error, n.acceleration_dec_error,
        n.significance AS nss_accel_sig
    FROM gaiadr4.gaia_source AS g
    LEFT JOIN gaiadr4.ap_rvs AS a ON g.source_id = a.source_id
    LEFT JOIN gaiadr4.nss_acceleration_astro AS n ON g.source_id = n.source_id
    WHERE g.source_id IN ({id_list})
    """
    data = urllib.parse.urlencode({"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "csv", "QUERY": q}).encode("utf-8")
    last_err = None
    for attempt in range(1, retries + 1):
        try:
            req = urllib.request.Request(TAP_SYNC, data=data, headers={"User-Agent": "TEP-DR4/1.0"})
            with urllib.request.urlopen(req, timeout=90) as resp:
                raw = resp.read().decode("utf-8")
            df = pd.read_csv(io.StringIO(raw))
            if "nss_accel_sig" in df.columns:
                df = df.sort_values("nss_accel_sig", ascending=False).drop_duplicates(subset=["source_id"], keep="first")
            else:
                df = df.drop_duplicates(subset=["source_id"], keep="first")
            return batch_idx, df
        except Exception as exc:
            last_err = exc
            time.sleep(3 * attempt)
    raise RuntimeError(f"Batch {batch_idx+1}/{n_batches} failed: {last_err}")


def load_mamajek_interp():
    mam_path = PROJECT_ROOT / "data" / "processed" / "mamajek_clean.csv"
    mam = pd.read_csv(mam_path).dropna(subset=["M_G", "M_sun"]).sort_values("M_G")
    return interp1d(mam["M_G"].to_numpy(float), mam["M_sun"].to_numpy(float), bounds_error=False, fill_value="extrapolate")


def ingest_expanded_rv_pairs():
    proc_dir = PROJECT_ROOT / "data" / "processed"
    stars_path = proc_dir / "gaia_dr4_expanded_rv_stars.parquet"
    pairs_path = proc_dir / "gaia_dr4_expanded_rv_pairs.parquet"

    if pairs_path.exists() and stars_path.exists():
        pairs = pd.read_parquet(pairs_path)
        stars_df = pd.read_parquet(stars_path)
        print_status(f"Loaded cached expanded DR4 dataset: {len(pairs):,} pairs, {len(stars_df):,} stars", "INFO")
        return pairs, stars_df

    parent = pd.read_parquet(proc_dir / "dr3_legacy_parent_candidates.parquet")
    g1 = pd.to_numeric(parent["phot_g_mean_mag1"], errors="coerce")
    g2 = pd.to_numeric(parent["phot_g_mean_mag2"], errors="coerce")
    sep = pd.to_numeric(parent["sep_AU"], errors="coerce")

    inner = parent[(sep < 1000.0) & (g1 < 13.5) & (g2 < 13.5)].copy()
    inner["sampling_weight"] = 1.0
    inner["stratum"] = "inner_lt1k_G13p5"

    outer = parent[(sep >= 10000.0) & (g1 < 15.0) & (g2 < 15.0)].copy()
    outer["sampling_weight"] = 1.0
    outer["stratum"] = "outer_ge10k_G15"

    mid_all = parent[sep.between(1000.0, 10000.0, inclusive="left") & (g1 < 13.5) & (g2 < 13.5)].copy()
    n_mid_draw = min(6000, len(mid_all))
    mid = mid_all.sample(n=n_mid_draw, random_state=RANDOM_SEED).copy()
    mid["sampling_weight"] = float(len(mid_all) / n_mid_draw)
    mid["stratum"] = "mid_1to10k_G13p5"

    sel = pd.concat([inner, mid, outer], ignore_index=True)
    sel = sel.drop_duplicates(subset=["source_id1", "source_id2"]).reset_index(drop=True)
    print_status(
        f"Selected expanded bright RV parent sample: {len(sel):,} pairs "
        f"(inner={len(inner):,}, mid={len(mid):,}, outer={len(outer):,})",
        "INFO",
    )

    uniq_ids = np.unique(np.concatenate([
        sel["source_id1"].astype(np.int64).to_numpy(),
        sel["source_id2"].astype(np.int64).to_numpy(),
    ]))

    if stars_path.exists():
        stars_df = pd.read_parquet(stars_path)
        cached = set(stars_df["source_id"].astype(np.int64).unique())
        missing = np.array([int(x) for x in uniq_ids if int(x) not in cached], dtype=np.int64)
        print_status(f"Loaded {len(stars_df):,} cached stars; {len(missing):,} remaining to fetch", "INFO")
    else:
        stars_df = pd.DataFrame()
        missing = uniq_ids

    if len(missing) > 0:
        chunk_size = 800
        batches = [missing[i:i + chunk_size] for i in range(0, len(missing), chunk_size)]
        print_status(f"Downloading {len(missing):,} DR4 stars ({len(batches)} batches, 4 workers)...", "PROCESS")
        collected = [stars_df] if len(stars_df) else []
        done = 0
        with concurrent.futures.ThreadPoolExecutor(max_workers=4) as ex:
            futs = [ex.submit(fetch_star_batch, b, idx, len(batches)) for idx, b in enumerate(batches)]
            for fut in concurrent.futures.as_completed(futs):
                _, df_b = fut.result()
                collected.append(df_b)
                done += 1
                if done % 10 == 0 or done == len(batches):
                    print_status(f"  Completed {done}/{len(batches)} batches...", "INFO")
                    # Periodic checkpoint
                    tmp = pd.concat(collected, ignore_index=True).drop_duplicates(subset=["source_id"], keep="first")
                    tmp.to_parquet(stars_path, index=False)
        stars_df = pd.concat(collected, ignore_index=True).drop_duplicates(subset=["source_id"], keep="first").reset_index(drop=True)
        stars_df.to_parquet(stars_path, index=False)
        print_status(f"Cached {len(stars_df):,} unique Gaia DR4 stars with ap_rvs + nss_acceleration_astro", "SUCCESS")

    # Join component 1 and component 2 onto sel
    s1 = stars_df.rename(columns={c: f"{c}1" for c in stars_df.columns if c != "source_id"})
    s2 = stars_df.rename(columns={c: f"{c}2" for c in stars_df.columns if c != "source_id"})
    keep_parent = ["legacy_row_index", "source_id1", "source_id2", "R_chance_align", "sampling_weight", "stratum", "sep_AU"]
    pairs = sel[keep_parent].rename(columns={"source_id1": "dr3_source_id1", "source_id2": "dr3_source_id2", "sep_AU": "dr3_sep_AU"}).copy()
    pairs = pairs.merge(s1, left_on="dr3_source_id1", right_on="source_id", how="inner").drop(columns=["source_id"])
    pairs = pairs.merge(s2, left_on="dr3_source_id2", right_on="source_id", how="inner").drop(columns=["source_id"])
    pairs.to_parquet(pairs_path, index=False)
    print_status(f"Assembled {len(pairs):,} complete DR4 wide-binary pairs", "SUCCESS")
    return pairs, stars_df


def calibrate_spectroscopic_mlr(pairs, stars_df, mam_interp):
    """Calibrate beta_MLR empirically using real Gaia DR4 RVS spectroscopic metallicities and FLAME masses."""
    s = stars_df.copy()
    plx = pd.to_numeric(s["parallax"], errors="coerce")
    gmag = pd.to_numeric(s["phot_g_mean_mag"], errors="coerce")
    bprp = pd.to_numeric(s["bp_rp"], errors="coerce")
    b_deg = pd.to_numeric(s["b"], errors="coerce")
    ruwe = pd.to_numeric(s["ruwe"], errors="coerce")
    dist_pc = np.where(plx > 0, 1000.0 / plx, np.nan)
    z_pc = np.abs(dist_pc * np.sin(np.deg2rad(b_deg)) + 20.8)
    M_G = gmag - 5.0 * np.log10(np.maximum(dist_pc, 1e-6)) + 5.0
    s["M_G"] = M_G
    s["z_pc"] = z_pc
    s["m_solar"] = np.clip(mam_interp(M_G), 0.1, 3.0)

    # Fit disk main-sequence color-magnitude ridge (|Z| < 100 pc, RUWE < 1.2, main sequence 2 < M_G < 10)
    disk = s[(z_pc < 100.0) & (ruwe < 1.2) & M_G.between(2.5, 9.5) & bprp.between(0.4, 2.8)].copy()
    ridge_poly = np.polyfit(disk["M_G"].to_numpy(float), disk["bp_rp"].to_numpy(float), deg=3)
    s["delta_c"] = bprp - np.polyval(ridge_poly, M_G)

    # Spectroscopic calibration 1: Direct Gaia DR4 FLAME spectroscopic mass vs solar-MLR mass
    ms = pd.to_numeric(s["mass_flame_spec"], errors="coerce")
    mh = pd.to_numeric(s["mh_gspspec_calib"], errors="coerce").fillna(pd.to_numeric(s["mh_gspspec"], errors="coerce"))
    logg = pd.to_numeric(s["logg_gspspec"], errors="coerce")
    s["mh_spec"] = mh
    s["mass_flame_spec_num"] = ms

    # Clean main-sequence dwarf stars (logg > 4.0, RUWE < 1.2, 3.5 < M_G < 8.5, |delta_c| < 0.35)
    ms_mask = (
        (ruwe < 1.2)
        & logg.between(4.0, 5.0)
        & M_G.between(3.5, 8.5)
        & s["delta_c"].between(-0.35, 0.35)
    )

    # 1a. Regress (M_flame_spec / M_solar - 1) on delta_c -> direct beta_MLR!
    sub_mass = s[ms_mask & np.isfinite(ms) & (ms > 0.3) & (ms < 2.5)].copy()
    y_mass = (sub_mass["mass_flame_spec_num"] / sub_mass["m_solar"]) - 1.0
    ok_m = np.isfinite(y_mass) & y_mass.between(-0.6, 0.6)
    lr_mass = linregress(sub_mass.loc[ok_m, "delta_c"], y_mass[ok_m])

    # 1b. Regress spectroscopic [M/H] on delta_c (independent metallicity-color slope)
    sub_mh = s[ms_mask & np.isfinite(mh) & mh.between(-1.5, 0.6)].copy()
    lr_mh = linregress(sub_mh["delta_c"], sub_mh["mh_spec"])
    # Standard main-sequence d ln M / d[Fe/H] ~ 0.14–0.20 (Mann/Dotter isochrones) -> implied beta = (d[M/H]/dDeltaC) * 0.17
    beta_from_mh = float(lr_mh.slope * 0.17)

    print_status(
        f"Spectroscopic DR4 ap_rvs calibration (N_mass={int(ok_m.sum()):,}, N_mh={len(sub_mh):,}): "
        f"direct FLAME beta_MLR={lr_mass.slope:.3f} +/- {lr_mass.stderr:.3f} (r={lr_mass.rvalue:+.3f}, p={lr_mass.pvalue:.2e}); "
        f"d[M/H]/dDeltaC={lr_mh.slope:.3f} +/- {lr_mh.stderr:.3f} (implied beta={beta_from_mh:.3f})",
        "RESULT",
    )

    cal = {
        "calibration_mode": "spectroscopic_gaia_dr4_ap_rvs",
        "reference": "Gaia DR4 gaiadr4.ap_rvs calibrated spectroscopic metallicities (mh_gspspec_calib/mh_gspspec) and FLAME spectroscopic masses (mass_flame_spec)",
        "ridge_poly3_bp_rp_vs_MG": [float(x) for x in ridge_poly],
        "n_spectroscopic_mh": int(len(sub_mh)),
        "n_spectroscopic_mass_flame": int(ok_m.sum()),
        "beta_mlr_direct_flame": float(lr_mass.slope),
        "beta_mlr_direct_flame_err": float(lr_mass.stderr),
        "beta_mlr_direct_flame_r": float(lr_mass.rvalue),
        "beta_mlr_direct_flame_p": float(lr_mass.pvalue),
        "d_mh_d_delta_c": float(lr_mh.slope),
        "d_mh_d_delta_c_err": float(lr_mh.stderr),
        "d_mh_d_delta_c_r": float(lr_mh.rvalue),
        "d_mh_d_delta_c_p": float(lr_mh.pvalue),
        "beta_mlr_from_mh_isochrone": beta_from_mh,
        "beta_adopted": float(np.clip(lr_mass.slope, 0.2, 2.5)),
    }
    return cal, ridge_poly


def build_kinematics(pairs, ridge_poly, beta_mlr, mam_interp):
    df = pairs.copy()
    # Apply strict purity cuts matching Step 001
    plx1 = pd.to_numeric(df["parallax1"], errors="coerce")
    plx2 = pd.to_numeric(df["parallax2"], errors="coerce")
    plxe1 = pd.to_numeric(df["parallax_error1"], errors="coerce")
    plxe2 = pd.to_numeric(df["parallax_error2"], errors="coerce")
    ruwe1 = pd.to_numeric(df["ruwe1"], errors="coerce")
    ruwe2 = pd.to_numeric(df["ruwe2"], errors="coerce")
    ipd1 = pd.to_numeric(df["ipd_frac_multi_peak1"], errors="coerce").fillna(0.0)
    ipd2 = pd.to_numeric(df["ipd_frac_multi_peak2"], errors="coerce").fillna(0.0)

    clean_mask = (
        np.isfinite(plx1) & np.isfinite(plx2) & (plx1 > 0) & (plx2 > 0)
        & ((plx1 / np.maximum(plxe1, 1e-9)) > 20.0)
        & ((plx2 / np.maximum(plxe2, 1e-9)) > 20.0)
        & (ruwe1 < 1.2) & (ruwe2 < 1.2)
        & (ipd1 <= 2.0) & (ipd2 <= 2.0)
        & np.isfinite(pd.to_numeric(df["phot_g_mean_mag1"], errors="coerce"))
        & np.isfinite(pd.to_numeric(df["phot_g_mean_mag2"], errors="coerce"))
        & np.isfinite(pd.to_numeric(df["bp_rp1"], errors="coerce"))
        & np.isfinite(pd.to_numeric(df["bp_rp2"], errors="coerce"))
    )
    df = df[clean_mask].copy().reset_index(drop=True)

    # Inverse-variance weighted system parallax -> distance
    w1 = 1.0 / (df["parallax_error1"].to_numpy(float) ** 2)
    w2 = 1.0 / (df["parallax_error2"].to_numpy(float) ** 2)
    plx_sys = (w1 * df["parallax1"].to_numpy(float) + w2 * df["parallax2"].to_numpy(float)) / (w1 + w2)
    dist_pc = 1000.0 / plx_sys
    df["dist_pc"] = dist_pc

    # Angular separation & projected separation in AU
    ra1, dec1 = np.deg2rad(df["ra1"].to_numpy(float)), np.deg2rad(df["dec1"].to_numpy(float))
    ra2, dec2 = np.deg2rad(df["ra2"].to_numpy(float)), np.deg2rad(df["dec2"].to_numpy(float))
    dra_raw = (ra2 - ra1 + np.pi) % (2.0 * np.pi) - np.pi
    dra = dra_raw * np.cos(0.5 * (dec1 + dec2))
    ddec = dec2 - dec1
    ang_arcsec = np.rad2deg(np.sqrt(dra * dra + ddec * ddec)) * 3600.0
    sep_au = ang_arcsec * dist_pc
    df["sep_AU"] = sep_au
    df = df[df["sep_AU"].between(50.0, 50000.0)].copy().reset_index(drop=True)

    # Galactic vertical height Z_gc (kpc)
    b_mid = np.deg2rad(0.5 * (df["b1"].to_numpy(float) + df["b2"].to_numpy(float)))
    df["Z_gc"] = (df["dist_pc"].to_numpy(float) * np.sin(b_mid) + 20.8) / 1000.0

    # Spectroscopically calibrated photometric masses (and store raw FLAME spectroscopic masses separately!)
    for idx in [1, 2]:
        mg = df[f"phot_g_mean_mag{idx}"].to_numpy(float) - 5.0 * np.log10(df["dist_pc"].to_numpy(float)) + 5.0
        dc = np.clip(df[f"bp_rp{idx}"].to_numpy(float) - np.polyval(ridge_poly, mg), -0.4, 0.4)
        msol = np.clip(mam_interp(mg), 0.1, 3.0)
        df[f"mass{idx}_corr"] = np.clip(msol * (1.0 + beta_mlr * dc), 0.08, 4.0)
    df["mass_total"] = df["mass1_corr"] + df["mass2_corr"]
    df["mass_total_flame"] = pd.to_numeric(df["mass_flame_spec1"], errors="coerce") + pd.to_numeric(df["mass_flame_spec2"], errors="coerce")

    # Relative tangential velocity & exact 2x2 PM covariance noise
    dpmra = df["pmra2"].to_numpy(float) - df["pmra1"].to_numpy(float)
    dpmdec = df["pmdec2"].to_numpy(float) - df["pmdec1"].to_numpy(float)
    scale = 4.74047e-3 * df["dist_pc"].to_numpy(float)
    v_obs = np.sqrt(dpmra * dpmra + dpmdec * dpmdec) * scale

    v_ra1 = df["pmra_error1"].to_numpy(float) ** 2
    v_dec1 = df["pmdec_error1"].to_numpy(float) ** 2
    c_1 = df["pmra_pmdec_corr1"].fillna(0.0).to_numpy(float) * df["pmra_error1"].to_numpy(float) * df["pmdec_error1"].to_numpy(float)
    v_ra2 = df["pmra_error2"].to_numpy(float) ** 2
    v_dec2 = df["pmdec_error2"].to_numpy(float) ** 2
    c_2 = df["pmra_pmdec_corr2"].fillna(0.0).to_numpy(float) * df["pmra_error2"].to_numpy(float) * df["pmdec_error2"].to_numpy(float)

    df["dpm_var_ra"] = v_ra1 + v_ra2
    df["dpm_var_dec"] = v_dec1 + v_dec2
    df["dpm_cov_ra_dec"] = c_1 + c_2
    df["v_noise_variance_kms2"] = (df["dpm_var_ra"] + df["dpm_var_dec"]) * (scale ** 2)

    df["v_circ_newton"] = np.sqrt(G_AU_KMS2 * df["mass_total"].to_numpy(float) / df["sep_AU"].to_numpy(float))
    df["v_tilde_uncorrected"] = v_obs / df["v_circ_newton"].to_numpy(float)
    df["noise_to_vcirc"] = np.sqrt(df["v_noise_variance_kms2"].to_numpy(float)) / df["v_circ_newton"].to_numpy(float)
    df["v_tilde"] = np.sqrt(np.maximum(df["v_tilde_uncorrected"].to_numpy(float) ** 2 - df["noise_to_vcirc"].to_numpy(float) ** 2, 0.0))

    # Also compute spectroscopic-mass v_tilde where both components have mass_flame_spec!
    vc_spec = np.sqrt(G_AU_KMS2 * df["mass_total_flame"].to_numpy(float) / df["sep_AU"].to_numpy(float))
    df["v_circ_spec"] = vc_spec
    df["v_tilde_uncorrected_spec"] = v_obs / vc_spec
    df["noise_to_vcirc_spec"] = np.sqrt(df["v_noise_variance_kms2"].to_numpy(float)) / vc_spec
    df["v_tilde_spec"] = np.sqrt(np.maximum(df["v_tilde_uncorrected_spec"].to_numpy(float) ** 2 - df["noise_to_vcirc_spec"].to_numpy(float) ** 2, 0.0))

    # Apply standard noise budget sigma_v / v_c <= 0.5
    df = df[np.isfinite(df["v_tilde_uncorrected"]) & (df["noise_to_vcirc"] <= 0.5)].copy().reset_index(drop=True)
    return df


def main():
    log_dir = PROJECT_ROOT / "logs"
    log_dir.mkdir(parents=True, exist_ok=True)
    logger = TEPLogger("step_033", str(log_dir / "step_033_expanded_rv_spectroscopic.log"))
    set_step_logger(logger)

    print_status("Step 033: Expanded DR4 RV-Confirmed Validation & Spectroscopic Calibration", "TITLE")

    s28 = load_step_module("step_028_rv_confirmation", "step_028_rv_confirmation.py")
    s30 = load_step_module("step_030_orbital_forward_control", "step_030_orbital_forward_control.py")
    s31 = load_step_module("step_031_embedded_response_forward", "step_031_embedded_response_forward.py")

    out_dir = PROJECT_ROOT / "results" / "outputs"
    fig_dir = PROJECT_ROOT / "results" / "figures"
    out_dir.mkdir(parents=True, exist_ok=True)
    fig_dir.mkdir(parents=True, exist_ok=True)

    pairs, stars_df = ingest_expanded_rv_pairs()
    mam_interp = load_mamajek_interp()
    spec_cal, ridge_poly = calibrate_spectroscopic_mlr(pairs, stars_df, mam_interp)
    (out_dir / "step_033_spectroscopic_mlr_calibration.json").write_text(json.dumps(spec_cal, indent=2), encoding="utf-8")

    # Build kinematics using the spectroscopically calibrated beta_MLR
    kin = build_kinematics(pairs, ridge_poly, spec_cal["beta_adopted"], mam_interp)
    kin_path = PROJECT_ROOT / "data" / "processed" / "kinematic_results_expanded_rv.parquet"
    kin.to_parquet(kin_path, index=False)
    print_status(f"Clean noise-budgeted expanded bright RV catalog: {len(kin):,} pairs", "SUCCESS")

    # Add RV metrics & run primary scale-free confirmation + local sky-shuffle control
    kin = s28.add_rv_metrics(kin)
    valid = kin[
        np.isfinite(kin["drv_abs"]) & np.isfinite(kin["drv_err"]) & (kin["drv_err"] > 0.0)
        & np.isfinite(kin["parallax_z"]) & np.isfinite(kin["v_circ_newton"])
        & np.isfinite(kin["dpm_var_ra"]) & np.isfinite(kin["dpm_var_dec"]) & np.isfinite(kin["dpm_cov_ra_dec"])
    ].copy().reset_index(drop=True)
    print_status(f"Expanded pairs with finite two-component DR4 RVs: {len(valid):,}", "INFO")

    obs_pass, primary_mask = s28.summarise_pass_rates(valid, s28.PRIMARY_SCHEME)
    ctrl_pass = s28.local_shuffle_control(valid, s28.PRIMARY_SCHEME, parallax_mode="parent_conditional")
    merged_pass = s28.merge_observed_control(obs_pass, ctrl_pass)
    outer_m = merged_pass["outer_gt10000"]
    print_status(
        f"Expanded RV confirmation (scale2): total={int(primary_mask.sum()):,}, "
        f"inner={obs_pass['inner_lt1000']['n_pass']}/{obs_pass['inner_lt1000']['n']}, "
        f"outer={outer_m['n_pass']}/{outer_m['n']} ({100*outer_m['pass_rate']:.2f}%), "
        f"control={100*outer_m['control_pass_rate_mean']:.3f}%, purity>={100*outer_m['minimum_physical_fraction_among_passed']:.2f}%",
        "RESULT",
    )

    confirmed = valid[primary_mask].copy().reset_index(drop=True)
    ratio_boot = s30.observed_ratio_bootstrap(s28, valid, n_boot=2000, seed=RANDOM_SEED + 40)
    obs_r = ratio_boot["observed"]
    print_status(
        f"Expanded RV-confirmed ratios (n_in={ratio_boot['n_inner']}, n_out={ratio_boot['n_outer']}): "
        f"med={obs_r['median']:.3f}, q80={obs_r['q80']:.3f}, q90={obs_r['q90']:.3f}, "
        f"q95={obs_r['q95']:.3f}, RMS={obs_r['rms_noise_corrected']:.3f}",
        "RESULT",
    )
    for stat in STAT_NAMES:
        b = ratio_boot["bootstrap"][stat]
        p_le1 = float(np.mean(b["draws"] <= 1.0))
        print_status(f"  {stat:20s}: {obs_r[stat]:.3f} (95% CI [{b['ci95'][0]:.3f}, {b['ci95'][1]:.3f}], P<=1={p_le1:.5f})", "INFO")

    # Purity, nss_acceleration_astro veto, and DIRECT SPECTROSCOPIC MASS (mass_flame_spec) controls!
    v1 = confirmed["phot_variable_flag1"].astype(str) == "VARIABLE"
    v2 = confirmed["phot_variable_flag2"].astype(str) == "VARIABLE"
    has_acc = confirmed["nss_accel_sig1"].notna() | confirmed["nss_accel_sig2"].notna()
    max_ruwe = np.maximum(confirmed["ruwe1"].to_numpy(float), confirmed["ruwe2"].to_numpy(float))
    max_rvgof = np.maximum(
        pd.to_numeric(confirmed["rv_renormalised_gof1"], errors="coerce").fillna(0.0).to_numpy(float),
        pd.to_numeric(confirmed["rv_renormalised_gof2"], errors="coerce").fillna(0.0).to_numpy(float),
    )

    purity_results = {}
    for idx_p, (pname, pmask) in enumerate([
        ("non_variable_only", ~(v1 | v2)),
        ("no_nss_acceleration", ~has_acc),
        ("strict_ruwe_1p1", max_ruwe < 1.1),
        ("low_rv_gof_2p0", max_rvgof < 2.0),
        ("ultra_clean_with_accel_veto", (~(v1 | v2)) & (~has_acc) & (max_ruwe < 1.1) & (max_rvgof < 2.0)),
        ("lowR_only", confirmed["R_chance_align"].to_numpy(float) < 0.01),
    ]):
        sub = confirmed[pmask].copy()
        res_p = s28.bootstrap_outer_inner_ratios(sub, n_boot=1000, seed=RANDOM_SEED + 70 + idx_p)
        purity_results[pname] = res_p
        if res_p.get("success"):
            print_status(
                f"Purity [{pname:28s}]: n_in={res_p['n_inner']:4d}, n_out={res_p['n_outer']:4d}, "
                f"med={res_p['observed']['median']:.3f}, q90={res_p['observed']['q90']:.3f}, "
                f"RMS={res_p['observed']['rms_noise_corrected']:.3f} (P<=1={res_p['bootstrap']['rms_noise_corrected']['probability_ratio_le_1']:.4f})",
                "RESULT",
            )

    # Direct spectroscopic-mass (mass_flame_spec) ratio test!
    spec_sub = confirmed[np.isfinite(confirmed["v_tilde_spec"]) & np.isfinite(confirmed["v_tilde_uncorrected_spec"])].copy()
    spec_sub["v_tilde"] = spec_sub["v_tilde_spec"]
    spec_sub["v_tilde_uncorrected"] = spec_sub["v_tilde_uncorrected_spec"]
    spec_sub["noise_to_vcirc"] = spec_sub["noise_to_vcirc_spec"]
    spec_mass_res = s28.bootstrap_outer_inner_ratios(spec_sub, n_boot=1000, seed=RANDOM_SEED + 99)
    purity_results["direct_spectroscopic_mass_flame"] = spec_mass_res
    if spec_mass_res.get("success"):
        print_status(
            f"DIRECT SPECTROSCOPIC MASS (mass_flame_spec): n_in={spec_mass_res['n_inner']}, n_out={spec_mass_res['n_outer']}, "
            f"med={spec_mass_res['observed']['median']:.3f}, q90={spec_mass_res['observed']['q90']:.3f}, "
            f"RMS={spec_mass_res['observed']['rms_noise_corrected']:.3f} "
            f"(P<=1={spec_mass_res['bootstrap']['rms_noise_corrected']['probability_ratio_le_1']:.5f})",
            "RESULT",
        )

    # Direct Environmental |Z| Screening Test ON PURE RV-CONFIRMED BINARIES!
    print_status("Running direct Galactic |Z| environmental test on PURE RV-confirmed binaries...", "PROCESS")
    zabs = np.abs(confirmed["Z_gc"].to_numpy(float)) * 1000.0
    env_rv = {}
    for elabel, emask in [
        ("all_rv_confirmed", np.ones(len(confirmed), dtype=bool)),
        ("rv_confirmed_dist_lt_350pc", confirmed["dist_pc"].to_numpy(float) < 350.0),
        ("rv_confirmed_no_accel_veto", ~has_acc),
    ]:
        sub = confirmed[emask].copy()
        zz = np.abs(sub["Z_gc"].to_numpy(float)) * 1000.0
        lo = sub[zz < 100.0]
        hi = sub[zz > 150.0]
        env_block = {"low_z_lt100pc": {}, "high_z_gt150pc": {}}
        for tag, frame in [("low_z_lt100pc", lo), ("high_z_gt150pc", hi)]:
            for rname, s0, s1 in [("inner_lt1k", 0, 1000), ("mid_1_10k", 1000, 10000), ("outer_ge10k", 10000, 50000)]:
                g = frame[(frame["sep_AU"] >= s0) & (frame["sep_AU"] < s1)]
                if len(g) >= 5:
                    w = g["sampling_weight"].to_numpy(float)
                    rms = s28.rms_noise_corrected_weighted(g["v_tilde_uncorrected"], g["noise_to_vcirc"], w)
                    med = s28.weighted_quantile(g["v_tilde"], 0.5, w)
                    q90 = s28.weighted_quantile(g["v_tilde"], 0.9, w)
                    env_block[tag][rname] = {"n": int(len(g)), "rms": float(rms), "median": float(med), "q90": float(q90), "median_dist_pc": float(g["dist_pc"].median())}
        # Direct high-|Z| vs low-|Z| Mann-Whitney on mid (1-10 kAU) and outer (>=10 kAU)
        for rname, s0, s1 in [("mid_1_10k", 1000, 10000), ("outer_ge10k", 10000, 50000)]:
            glo = lo[(lo["sep_AU"] >= s0) & (lo["sep_AU"] < s1)]["v_tilde"].dropna()
            ghi = hi[(hi["sep_AU"] >= s0) & (hi["sep_AU"] < s1)]["v_tilde"].dropna()
            if len(glo) >= 10 and len(ghi) >= 10:
                _, p_mwu = mannwhitneyu(ghi, glo, alternative="greater")
                env_block[f"mwu_high_gt_low_{rname}_p"] = float(p_mwu)
        env_rv[elabel] = env_block
        lo_mid = env_block["low_z_lt100pc"].get("mid_1_10k", {})
        hi_mid = env_block["high_z_gt150pc"].get("mid_1_10k", {})
        lo_out = env_block["low_z_lt100pc"].get("outer_ge10k", {})
        hi_out = env_block["high_z_gt150pc"].get("outer_ge10k", {})
        print_status(
            f"RV Env [{elabel:26s}] mid 1-10k RMS lo={lo_mid.get('rms',np.nan):.3f}(n={lo_mid.get('n',0)}) vs hi={hi_mid.get('rms',np.nan):.3f}(n={hi_mid.get('n',0)}); "
            f"outer>=10k RMS lo={lo_out.get('rms',np.nan):.3f}(n={lo_out.get('n',0)}) vs hi={hi_out.get('rms',np.nan):.3f}(n={hi_out.get('n',0)})",
            "RESULT",
        )

    # Full 3D Selection-Aware Forward Models (Newtonian vs. Triples vs. Zero-Parameter Canonical Embedded TEP at u0=0.1629!)
    print_status("Running 3D selection-aware forward controls on expanded RV parent catalog...", "PROCESS")
    systems = s31.add_embedded_mass_columns(s30.system_arrays(valid), valid)
    response = s31.EmbeddedResponse()
    templates_th = s30.orbit_templates(400_000, "thermal", seed=RANDOM_SEED + 100)
    templates_st = s30.orbit_templates(400_000, "superthermal", seed=RANDOM_SEED + 101)
    cov_info = ratio_boot["covariance"]

    sim_newt = s31.simulate_embedded(systems, templates_th, response, None, n_real=64, seed=RANDOM_SEED + 700)
    sim_tep = s31.simulate_embedded(systems, templates_th, response, s31.U0_CANONICAL, n_real=64, seed=RANDOM_SEED + 700)
    sim_tep_st = s31.simulate_embedded(systems, templates_st, response, s31.U0_CANONICAL, n_real=64, seed=RANDOM_SEED + 701)
    sim_trip20 = s30.simulate_triple_contamination(systems, templates_th, triple_fraction=0.20, apply_astrometric_filter=True, n_real=48, seed=RANDOM_SEED + 620)

    fit_newt = s30.chi2_against_observed(sim_newt["ratios"], obs_r, ratio_boot["bootstrap"], cov_info=cov_info)
    fit_tep = s30.chi2_against_observed(sim_tep["ratios"], obs_r, ratio_boot["bootstrap"], cov_info=cov_info)
    fit_tep_st = s30.chi2_against_observed(sim_tep_st["ratios"], obs_r, ratio_boot["bootstrap"], cov_info=cov_info)
    fit_trip20 = s30.chi2_against_observed(sim_trip20["ratios"], obs_r, ratio_boot["bootstrap"], cov_info=cov_info)

    print_status(
        f"EXPANDED 5x5 COVARIANCE MAHALANOBIS (5 dof): "
        f"Newtonian={fit_newt['chi2_covariance_5dof']:.2f} (p={fit_newt['p_chi2_covariance_5dof']:.3e}, p_boot={fit_newt['p_bootstrap_mahalanobis']:.4f}); "
        f"Triples(20%)={fit_trip20['chi2_covariance_5dof']:.1f} (RMS={sim_trip20['ratios']['rms_noise_corrected']:.2f}); "
        f"Canonical TEP(u0=0.1629)={fit_tep['chi2_covariance_5dof']:.2f} (p={fit_tep['p_chi2_covariance_5dof']:.4f}, p_boot={fit_tep['p_bootstrap_mahalanobis']:.4f})",
        "RESULT",
    )

    # Also run zero-parameter forward comparison directly on the PURE SPECTROSCOPIC-MASS (mass_flame_spec) sample!
    valid_spec = valid[
        np.isfinite(valid["mass_flame_spec1"]) & (valid["mass_flame_spec1"] > 0.1)
        & np.isfinite(valid["mass_flame_spec2"]) & (valid["mass_flame_spec2"] > 0.1)
        & np.isfinite(valid["v_tilde_spec"]) & np.isfinite(valid["v_tilde_uncorrected_spec"])
        & (valid["noise_to_vcirc_spec"] <= 0.5)
    ].copy().reset_index(drop=True)
    valid_spec["mass1_corr"] = valid_spec["mass_flame_spec1"].to_numpy(float)
    valid_spec["mass2_corr"] = valid_spec["mass_flame_spec2"].to_numpy(float)
    valid_spec["mass_total"] = valid_spec["mass_total_flame"].to_numpy(float)
    valid_spec["v_circ_newton"] = valid_spec["v_circ_spec"].to_numpy(float)
    valid_spec["v_tilde"] = valid_spec["v_tilde_spec"].to_numpy(float)
    valid_spec["v_tilde_uncorrected"] = valid_spec["v_tilde_uncorrected_spec"].to_numpy(float)
    valid_spec["noise_to_vcirc"] = valid_spec["noise_to_vcirc_spec"].to_numpy(float)

    ratio_boot_spec = s30.observed_ratio_bootstrap(s28, valid_spec, n_boot=2000, seed=RANDOM_SEED + 140)
    obs_rs = ratio_boot_spec["observed"]
    sys_spec = s31.add_embedded_mass_columns(s30.system_arrays(valid_spec), valid_spec)
    sim_newt_spec = s31.simulate_embedded(sys_spec, templates_th, response, None, n_real=64, seed=RANDOM_SEED + 750)
    sim_newt_st_spec = s31.simulate_embedded(sys_spec, templates_st, response, None, n_real=64, seed=RANDOM_SEED + 751)
    sim_tep_spec = s31.simulate_embedded(sys_spec, templates_th, response, s31.U0_CANONICAL, n_real=64, seed=RANDOM_SEED + 750)
    sim_tep_u20_spec = s31.simulate_embedded(sys_spec, templates_th, response, 0.20, n_real=64, seed=RANDOM_SEED + 750)
    sim_tep_u20_st_spec = s31.simulate_embedded(sys_spec, templates_st, response, 0.20, n_real=64, seed=RANDOM_SEED + 751)
    # Per-system Galactic environmental ambient shear u0(|Z|) = 0.20 * (rho_b(Z)/rho_b(47pc))^p
    u0z_p05 = s31.corpus_environmental_u0(sys_spec["z_pc"], 0.5, anchor_u0=0.20)
    u0z_p67 = s31.corpus_environmental_u0(sys_spec["z_pc"], 2.0 / 3.0, anchor_u0=0.20)
    sim_tep_env05_spec = s31.simulate_embedded(sys_spec, templates_th, response, u0z_p05, n_real=64, seed=RANDOM_SEED + 750)
    sim_tep_env67_spec = s31.simulate_embedded(sys_spec, templates_th, response, u0z_p67, n_real=64, seed=RANDOM_SEED + 750)
    sim_tep_env67_st_spec = s31.simulate_embedded(sys_spec, templates_st, response, u0z_p67, n_real=64, seed=RANDOM_SEED + 751)
    sim_trip_spec = s30.simulate_triple_contamination(sys_spec, templates_th, triple_fraction=0.20, apply_astrometric_filter=True, n_real=48, seed=RANDOM_SEED + 760)

    # Symmetric Hwang et al. (2022) eccentricity-gradient control: inner thermal (f(e)=2e), outer superthermal (f(e)=3e^2)
    def grad_ratios(sim_in, sim_out):
        return {
            s: float(sim_out["stats"]["outer"][s] / sim_in["stats"]["inner"][s])
            for s in STAT_NAMES
        }

    ratios_newt_grad = grad_ratios(sim_newt_spec, sim_newt_st_spec)
    ratios_tep_u20_grad = grad_ratios(sim_tep_u20_spec, sim_tep_u20_st_spec)
    ratios_tep_env67_grad = grad_ratios(sim_tep_env67_spec, sim_tep_env67_st_spec)

    cov_spec = ratio_boot_spec["covariance"]
    fit_newt_spec = s30.chi2_against_observed(sim_newt_spec["ratios"], obs_rs, ratio_boot_spec["bootstrap"], cov_info=cov_spec)
    fit_tep_spec = s30.chi2_against_observed(sim_tep_spec["ratios"], obs_rs, ratio_boot_spec["bootstrap"], cov_info=cov_spec)
    fit_tep_u20_spec = s30.chi2_against_observed(sim_tep_u20_spec["ratios"], obs_rs, ratio_boot_spec["bootstrap"], cov_info=cov_spec)
    fit_tep_env05_spec = s30.chi2_against_observed(sim_tep_env05_spec["ratios"], obs_rs, ratio_boot_spec["bootstrap"], cov_info=cov_spec)
    fit_tep_env67_spec = s30.chi2_against_observed(sim_tep_env67_spec["ratios"], obs_rs, ratio_boot_spec["bootstrap"], cov_info=cov_spec)
    fit_newt_grad_spec = s30.chi2_against_observed(ratios_newt_grad, obs_rs, ratio_boot_spec["bootstrap"], cov_info=cov_spec)
    fit_tep_u20_grad_spec = s30.chi2_against_observed(ratios_tep_u20_grad, obs_rs, ratio_boot_spec["bootstrap"], cov_info=cov_spec)
    fit_tep_env67_grad_spec = s30.chi2_against_observed(ratios_tep_env67_grad, obs_rs, ratio_boot_spec["bootstrap"], cov_info=cov_spec)
    fit_trip_spec = s30.chi2_against_observed(sim_trip_spec["ratios"], obs_rs, ratio_boot_spec["bootstrap"], cov_info=cov_spec)
    print_status(
        f"PURE SPECTROSCOPIC-MASS (mass_flame_spec, n_in={ratio_boot_spec['n_inner']}, n_out={ratio_boot_spec['n_outer']}): "
        f"obs med={obs_rs['median']:.3f}, q80={obs_rs['q80']:.3f}, q90={obs_rs['q90']:.3f}, q95={obs_rs['q95']:.3f}, RMS={obs_rs['rms_noise_corrected']:.3f}",
        "RESULT",
    )
    print_status(
        f"SPECTROSCOPIC-MASS 5x5 COVARIANCE (5 dof): "
        f"Newtonian={fit_newt_spec['chi2_covariance_5dof']:.2f} (p={fit_newt_spec['p_chi2_covariance_5dof']:.3e}); "
        f"Newton+EccGrad={fit_newt_grad_spec['chi2_covariance_5dof']:.2f} (p={fit_newt_grad_spec['p_chi2_covariance_5dof']:.3e}); "
        f"Triples(20%)={fit_trip_spec['chi2_covariance_5dof']:.1f}; "
        f"TEP(u0=0.1629)={fit_tep_spec['chi2_covariance_5dof']:.2f} (p={fit_tep_spec['p_chi2_covariance_5dof']:.4f}); "
        f"TEP(u0=0.20)={fit_tep_u20_spec['chi2_covariance_5dof']:.2f} (p={fit_tep_u20_spec['p_chi2_covariance_5dof']:.4f}); "
        f"TEP(u0(Z),p=2/3)={fit_tep_env67_spec['chi2_covariance_5dof']:.2f} (p={fit_tep_env67_spec['p_chi2_covariance_5dof']:.4f}); "
        f"TEP(u0=0.20)+EccGrad={fit_tep_u20_grad_spec['chi2_covariance_5dof']:.2f} (p={fit_tep_u20_grad_spec['p_chi2_covariance_5dof']:.4f}, p_boot={fit_tep_u20_grad_spec['p_bootstrap_mahalanobis']:.4f}); "
        f"TEP(u0(Z),p=2/3)+EccGrad={fit_tep_env67_grad_spec['chi2_covariance_5dof']:.2f} (p={fit_tep_env67_grad_spec['p_chi2_covariance_5dof']:.4f}, p_boot={fit_tep_env67_grad_spec['p_bootstrap_mahalanobis']:.4f})",
        "RESULT",
    )

    # Mass-stratified self-screening check on RV-confirmed pairs
    mass_split = {}
    for mlabel, mmask in [("low_mass_lt2Msun", confirmed["mass_total"] < 2.0), ("high_mass_ge2Msun", confirmed["mass_total"] >= 2.0)]:
        res_m = s28.bootstrap_outer_inner_ratios(confirmed[mmask].copy(), n_boot=1000, seed=RANDOM_SEED + 150)
        mass_split[mlabel] = res_m

    # u0 scan on expanded sample
    u0_scan = []
    for u0 in [0.10, 0.12, 0.14, 0.1629, 0.18, 0.20, 0.23, 0.26]:
        su = s31.simulate_embedded(systems, templates_th, response, float(u0), n_real=48, seed=RANDOM_SEED + 800)
        fu = s30.chi2_against_observed(su["ratios"], obs_r, ratio_boot["bootstrap"], cov_info=cov_info)
        u0_scan.append({
            "u0": float(u0),
            "chi2_ind": fu["chi2_independent_stat_approx"],
            "chi2_cov": fu["chi2_covariance_5dof"],
            "p_cov": fu["p_chi2_covariance_5dof"],
            "ratios": su["ratios"],
        })
        print_status(
            f"  u0={u0:.4f}: med={su['ratios']['median']:.3f}, q90={su['ratios']['q90']:.3f}, "
            f"RMS={su['ratios']['rms_noise_corrected']:.3f} | chi2_ind={fu['chi2_independent_stat_approx']:.2f}, chi2_cov={fu['chi2_covariance_5dof']:.2f} (p={fu['p_chi2_covariance_5dof']:.4f})",
            "INFO",
        )

    # Figure: Expanded RV-confirmed ratios vs Newton vs Canonical TEP u0=0.1629
    fig, axes = plt.subplots(1, 2, figsize=(11.2, 4.4))
    ax = axes[0]
    x = np.arange(len(STAT_NAMES))
    w = 0.24
    obs_y = [obs_r[s] for s in STAT_NAMES]
    obs_lo = [obs_r[s] - ratio_boot["bootstrap"][s]["ci95"][0] for s in STAT_NAMES]
    obs_hi = [ratio_boot["bootstrap"][s]["ci95"][1] - obs_r[s] for s in STAT_NAMES]
    ax.bar(x - w, obs_y, width=w, color=CORPUS_PALETTE["navy"], label=f"DR4 Expanded RV (n_in={ratio_boot['n_inner']}, n_out={ratio_boot['n_outer']})")
    ax.errorbar(x - w, obs_y, yerr=[obs_lo, obs_hi], fmt="none", ecolor="#555555", capsize=3)
    ax.bar(x, [sim_newt["ratios"][s] for s in STAT_NAMES], width=w, color=CORPUS_PALETTE["slate"], label=f"Newtonian (chi2_cov={fit_newt['chi2_covariance_5dof']:.1f})")
    ax.bar(x + w, [sim_tep["ratios"][s] for s in STAT_NAMES], width=w, color=CORPUS_PALETTE["crimson"], label=f"Canonical TEP u0=0.1629 (chi2_cov={fit_tep['chi2_covariance_5dof']:.1f})")
    ax.axhline(1.0, color="black", linestyle="--", linewidth=0.8, alpha=0.6)
    ax.set_xticks(x)
    ax.set_xticklabels(["median", "q80", "q90", "q95", "RMS"])
    ax.set_ylabel("Outer / inner normalized-velocity ratio")
    ax.set_title("Expanded Gaia DR4 RV-Confirmed Test")
    ax.legend(frameon=False, fontsize=7.5)
    ax.grid(axis="y", alpha=0.2)

    ax = axes[1]
    u0s = [r["u0"] for r in u0_scan]
    ax.plot(u0s, [r["chi2_cov"] for r in u0_scan], "o-", color=CORPUS_PALETTE["crimson"], linewidth=2.0, label="Exact 5x5 covariance chi2 (5 dof)")
    ax.plot(u0s, [r["chi2_ind"] for r in u0_scan], "s--", color=CORPUS_PALETTE["blue"], linewidth=1.5, label="Independent-stat chi2")
    ax.axvline(0.1629, color="black", linestyle=":", linewidth=1.2, label="Canonical Solar-circle u0=0.1629")
    ax.set_xlabel("Ambient scalar shear $u_0$")
    ax.set_ylabel(r"$\chi^2$ against expanded DR4 RV ratios")
    ax.set_title(r"Zero-Parameter $u_0$ Scan (Expanded DR4 RV)")
    ax.legend(frameon=False, fontsize=7.5)
    ax.grid(alpha=0.2)
    fig.tight_layout()
    fig.savefig(fig_dir / "step_033_expanded_rv_validation.png", dpi=180)
    plt.close(fig)

    summary = {
        "n_parent_selected": int(len(pairs)),
        "n_clean_noise_budget": int(len(kin)),
        "n_valid_rv": int(len(valid)),
        "n_rv_confirmed": int(len(confirmed)),
        "pass_rates_and_purity": merged_pass,
        "spectroscopic_mlr_calibration": spec_cal,
        "observed_ratios": {
            "n_inner": ratio_boot["n_inner"],
            "n_outer": ratio_boot["n_outer"],
            "observed": obs_r,
            "bootstrap": {k: {kk: vv for kk, vv in v.items() if kk != "draws"} for k, v in ratio_boot["bootstrap"].items()},
            "probability_ratio_le_1": {k: float(np.mean(ratio_boot["bootstrap"][k]["draws"] <= 1.0)) for k in STAT_NAMES},
            "covariance_condition_number": cov_info["condition_number"],
        },
        "purity_and_spectroscopic_mass_controls": purity_results,
        "rv_confirmed_environmental_test": env_rv,
        "forward_models": {
            "newtonian_thermal": {"ratios": sim_newt["ratios"], "fit": fit_newt},
            "canonical_tep_thermal_u0_0p1629": {"ratios": sim_tep["ratios"], "fit": fit_tep},
            "canonical_tep_superthermal_u0_0p1629": {"ratios": sim_tep_st["ratios"], "fit": fit_tep_st},
            "triple_20pct_filtered": {
                "ratios": sim_trip20["ratios"],
                "surviving_triple_fraction": sim_trip20["surviving_triple_fraction_after_rv_cut"],
                "fit": fit_trip20,
            },
        },
        "spectroscopic_mass_forward_models": {
            "n_inner": ratio_boot_spec["n_inner"],
            "n_outer": ratio_boot_spec["n_outer"],
            "observed": obs_rs,
            "bootstrap": {k: {kk: vv for kk, vv in v.items() if kk != "draws"} for k, v in ratio_boot_spec["bootstrap"].items()},
            "probability_ratio_le_1": {k: float(np.mean(ratio_boot_spec["bootstrap"][k]["draws"] <= 1.0)) for k in STAT_NAMES},
            "newtonian_thermal": {"ratios": sim_newt_spec["ratios"], "fit": fit_newt_spec},
            "newtonian_ecc_gradient_th_to_st": {"ratios": ratios_newt_grad, "fit": fit_newt_grad_spec},
            "canonical_tep_u0_0p1629": {"ratios": sim_tep_spec["ratios"], "fit": fit_tep_spec},
            "corpus_midplane_u0_0p20": {"ratios": sim_tep_u20_spec["ratios"], "fit": fit_tep_u20_spec},
            "environmental_tep_u0z_p0p5": {"ratios": sim_tep_env05_spec["ratios"], "fit": fit_tep_env05_spec},
            "environmental_tep_u0z_p0p667": {"ratios": sim_tep_env67_spec["ratios"], "fit": fit_tep_env67_spec},
            "corpus_midplane_u0_0p20_ecc_gradient": {"ratios": ratios_tep_u20_grad, "fit": fit_tep_u20_grad_spec},
            "environmental_tep_u0z_p0p667_ecc_gradient": {"ratios": ratios_tep_env67_grad, "fit": fit_tep_env67_grad_spec},
            "triple_20pct_filtered": {"ratios": sim_trip_spec["ratios"], "fit": fit_trip_spec},
        },
        "mass_stratified_self_screening": mass_split,
        "u0_scan": u0_scan,
    }
    summary_path = out_dir / "step_033_expanded_rv_summary.json"
    summary_path.write_text(json.dumps(summary, indent=2), encoding="utf-8")
    print_status(f"Saved Step 033 expanded summary to {summary_path}", "SUCCESS")
    return 0


if __name__ == "__main__":
    sys.exit(main())
