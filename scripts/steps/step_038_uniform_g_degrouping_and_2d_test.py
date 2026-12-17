#!/usr/bin/env python3
"""Uniform DR4 magnitude selection, projected neighbour searches and matched height comparisons.
Score the same 43 prescriptions across a six-bin profile or a twelve-cell surface and
three disjoint environmental contrasts. Opposite-hemisphere predictions are held out.
The pooled quadrature amplitude averages both fits. Also evaluate a 20-cell companion grid.
"""

import hashlib
import concurrent.futures
import importlib.util
import io
import json
import sys
import time
import urllib.parse
import urllib.request
from pathlib import Path

import healpy as hp
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy import optimize, spatial, stats

PROJECT_ROOT = Path(__file__).resolve().parent.parent.parent
sys.path.insert(0, str(PROJECT_ROOT))

from scripts.utils.logger import TEPLogger, print_status, set_step_logger
from scripts.utils.dr4_validation import endpoint_tests, rv_shuffle, matched_balance
from scripts.utils.style import CORPUS_PALETTE, set_pub_style, style_axes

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
U_KIN_FLOOR = 0.16291037  # Solar-circle reference used as a hypothesized floor


def load_module(name, filename):
    path = PROJECT_ROOT / "scripts" / "steps" / filename
    spec = importlib.util.spec_from_file_location(name, path)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    sys.modules[name] = mod
    return mod


# =============================================================================
# 1. UNIFORM G_max < 14.5 ALL-SEPARATION 8-TABLE GAIA DR4 INGESTION
# =============================================================================

def _tap_query_csv(sql, timeout=90, retries=4):
    data = urllib.parse.urlencode(
        {"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "csv", "MAXREC": "100000", "QUERY": sql}
    ).encode("utf-8")
    last_err = None
    for attempt in range(1, retries + 1):
        try:
            req = urllib.request.Request(TAP_SYNC, data=data, headers={"User-Agent": "TEP-DR4/1.0"})
            with urllib.request.urlopen(req, timeout=timeout) as resp:
                raw = resp.read().decode("utf-8")
            return pd.read_csv(io.StringIO(raw))
        except Exception as exc:
            last_err = exc
            time.sleep(2.5 * attempt)
    raise RuntimeError(f"TAP query failed after {retries} attempts: {last_err}")


def fetch_7table_plus_azero_batch(batch_ids, batch_idx, n_batches):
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
        x.mass_flame, x.mass_gspphot, x.evolstage_flame, x.azero_gspphot,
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
    df = _tap_query_csv(q, timeout=95, retries=4)
    if len(df) > 0:
        df["_has_any_nss"] = (
            df["nss_accel_sig"].notna().astype(int)
            + df["nss_orb_period"].notna().astype(int)
            + df["rvs_orb_period"].notna().astype(int)
        )
        df = (
            df.sort_values(["_has_any_nss", "nss_accel_sig"], ascending=[False, False])
            .drop_duplicates(subset=["source_id"], keep="first")
            .drop(columns=["_has_any_nss"])
        )
    return batch_idx, df


def fetch_nss_resolved_pair_links(unique_ids, existing_rp_df=None, already_checked_ids=None):
    proc_dir = PROJECT_ROOT / "data" / "processed"
    rp_cache = proc_dir / "gaia_dr4_step038_nss_rp_pairs_cache.parquet"
    if rp_cache.exists():
        return pd.read_parquet(rp_cache)

    checked = set(already_checked_ids) if already_checked_ids is not None else set()
    todo_ids = [int(x) for x in unique_ids if int(x) not in checked]
    rp_parts = [existing_rp_df] if (existing_rp_df is not None and len(existing_rp_df) > 0) else []

    if len(todo_ids) > 0:
        print_status(f"Fetching live gaiadr4.nss_resolved_pair partner links for {len(todo_ids):,} new stars...", "INFO")
        batch_size = 900
        batches = [todo_ids[i : i + batch_size] for i in range(0, len(todo_ids), batch_size)]

        def _rp_batch(b_ids):
            s_in = ",".join(str(x) for x in b_ids)
            d1 = _tap_query_csv(f"SELECT source_id, source_id_secondary FROM gaiadr4.nss_resolved_pair WHERE source_id IN ({s_in})")
            d2 = _tap_query_csv(f"SELECT source_id, source_id_secondary FROM gaiadr4.nss_resolved_pair WHERE source_id_secondary IN ({s_in})")
            out = []
            if len(d1) > 0:
                out.append(d1[["source_id", "source_id_secondary"]].dropna())
            if len(d2) > 0:
                out.append(d2[["source_id", "source_id_secondary"]].dropna())
            return pd.concat(out, ignore_index=True) if out else pd.DataFrame(columns=["source_id", "source_id_secondary"])

        with concurrent.futures.ThreadPoolExecutor(max_workers=8) as ex:
            futs = [ex.submit(_rp_batch, b) for b in batches]
            for fut in concurrent.futures.as_completed(futs):
                r = fut.result()
                if len(r) > 0:
                    rp_parts.append(r)

    rp_all = (
        pd.concat(rp_parts, ignore_index=True).drop_duplicates(subset=["source_id", "source_id_secondary"]).reset_index(drop=True)
        if rp_parts else pd.DataFrame(columns=["source_id", "source_id_secondary"])
    )
    rp_all.to_parquet(rp_cache, index=False)
    print_status(f"Cached {len(rp_all):,} exact nss_resolved_pair partner links -> {rp_cache.name}", "SUCCESS")
    return rp_all


def ingest_uniform_g14p5_catalog(step036):
    proc_dir = PROJECT_ROOT / "data" / "processed"
    stars_out = proc_dir / "gaia_dr4_step038_uniform_stars.parquet"
    pairs_out = proc_dir / "gaia_dr4_step038_uniform_pairs.parquet"
    ckpt_path = proc_dir / "gaia_dr4_step038_stars_ckpt.parquet"

    if stars_out.exists() and pairs_out.exists():
        print_status(f"Loading cached Step 038 uniform DR4 catalog from {pairs_out.name}", "INFO")
        return pd.read_parquet(stars_out), pd.read_parquet(pairs_out)

    parent = pd.read_parquet(proc_dir / "dr3_legacy_parent_candidates.parquet")
    g1 = pd.to_numeric(parent["phot_g_mean_mag1"], errors="coerce")
    g2 = pd.to_numeric(parent["phot_g_mean_mag2"], errors="coerce")
    gmax = np.maximum(g1, g2)
    sep = pd.to_numeric(parent["sep_AU"], errors="coerce")

    # Mild parent pre-filter (strict DR4 Step 001 cuts are applied on live DR4 astrometry below)
    pre_ok = (
        (sep >= 100.0) & (sep < 45000.0)
        & (parent["ruwe1"] < 1.30) & (parent["ruwe2"] < 1.30)
        & (parent["parallax_over_error1"] > 15.0) & (parent["parallax_over_error2"] > 15.0)
        & ((gmax < 14.5) | ((sep >= 10000.0) & (gmax < 15.0)))
    )
    cand = parent[pre_ok][["source_id1", "source_id2", "sep_AU", "R_chance_align"]].copy()
    cand = cand.rename(columns={"source_id1": "dr3_source_id1", "source_id2": "dr3_source_id2", "sep_AU": "dr3_sep_AU"})
    cand["is_uniform_g14p5_parent"] = (gmax[pre_ok].to_numpy(float) < 14.5)
    cand = cand.drop_duplicates(subset=["dr3_source_id1", "dr3_source_id2"]).reset_index(drop=True)

    # Reuse Step 036 stars cache + any Step 038 checkpoint
    s36_stars, _ = step036.ingest_deep_apxp_multiplicity()
    cached_dfs = [s36_stars]
    if ckpt_path.exists():
        cached_dfs.append(pd.read_parquet(ckpt_path))
    have_df = pd.concat(cached_dfs, ignore_index=True).drop_duplicates(subset=["source_id"]).reset_index(drop=True)
    have_ids = set(have_df["source_id"].astype(np.int64))

    all_needed_ids = sorted(
        (set(cand["dr3_source_id1"].astype(np.int64)) | set(cand["dr3_source_id2"].astype(np.int64)))
    )
    missing_ids = [x for x in all_needed_ids if x not in have_ids]
    print_status(
        f"Uniform G<14.5 (+ outer G<15.0) parent selection: {len(cand):,} pairs ({len(all_needed_ids):,} stars; "
        f"{len(have_ids):,} cached, {len(missing_ids):,} new stars to query across 7 DR4 tables)",
        "INFO",
    )

    if len(missing_ids) > 0:
        batch_size = 750
        batches = [missing_ids[i : i + batch_size] for i in range(0, len(missing_ids), batch_size)]
        n_b = len(batches)
        new_parts = []
        t0 = time.time()
        with concurrent.futures.ThreadPoolExecutor(max_workers=8) as ex:
            futs = {ex.submit(fetch_7table_plus_azero_batch, b, i, n_b): i for i, b in enumerate(batches)}
            done_cnt = 0
            for fut in concurrent.futures.as_completed(futs):
                _, df_b = fut.result()
                new_parts.append(df_b)
                done_cnt += 1
                if done_cnt % 20 == 0 or done_cnt == n_b:
                    elapsed = time.time() - t0
                    print_status(f"  7-table DR4 fetch progress: {done_cnt}/{n_b} batches ({elapsed:.1f}s)", "INFO")
                    tmp_all = pd.concat([have_df] + new_parts, ignore_index=True).drop_duplicates(subset=["source_id"])
                    tmp_all.to_parquet(ckpt_path, index=False)

        stars_all = pd.concat([have_df] + new_parts, ignore_index=True).drop_duplicates(subset=["source_id"]).reset_index(drop=True)
    else:
        stars_all = have_df

    # Fetch exact nss_resolved_pair partner links across all stars
    s36_rp_path = proc_dir / "gaia_dr4_deep_nss_rp_pairs_cache.parquet"
    s36_rp = pd.read_parquet(s36_rp_path) if s36_rp_path.exists() else None
    s36_checked = set(s36_stars["source_id"].astype(np.int64))
    rp_all = fetch_nss_resolved_pair_links(all_needed_ids, existing_rp_df=s36_rp, already_checked_ids=s36_checked)

    rp_partners = {}
    for a_id, b_id in zip(rp_all["source_id"].astype(np.int64), rp_all["source_id_secondary"].astype(np.int64)):
        rp_partners.setdefault(int(a_id), set()).add(int(b_id))
        rp_partners.setdefault(int(b_id), set()).add(int(a_id))

    # Join star columns onto candidate pairs
    star_cols = [c for c in stars_all.columns if c != "source_id"]
    s1 = stars_all.rename(columns={"source_id": "dr3_source_id1", **{c: f"{c}1" for c in star_cols}})
    s2 = stars_all.rename(columns={"source_id": "dr3_source_id2", **{c: f"{c}2" for c in star_cols}})
    pairs = cand.merge(s1, on="dr3_source_id1", how="inner").merge(s2, on="dr3_source_id2", how="inner")

    has_triple, is_self = [], []
    for id1, id2 in zip(pairs["dr3_source_id1"].astype(np.int64), pairs["dr3_source_id2"].astype(np.int64)):
        i1, i2 = int(id1), int(id2)
        p1 = rp_partners.get(i1, set()) - {i2}
        p2 = rp_partners.get(i2, set()) - {i1}
        has_triple.append(bool(len(p1) > 0 or len(p2) > 0))
        is_self.append(i2 in rp_partners.get(i1, set()))
    pairs["has_third_star_rp_triple"] = has_triple
    pairs["is_self_rp_pair"] = is_self

    stars_all.to_parquet(stars_out, index=False)
    pairs.to_parquet(pairs_out, index=False)
    if ckpt_path.exists():
        ckpt_path.unlink()
    print_status(
        f"Saved Step 038 uniform DR4 catalog: {len(pairs):,} complete DR4 pairs ({len(stars_all):,} stars; "
        f"{sum(is_self):,} self-resolved <4'' pairs kept, {sum(has_triple):,} third-star <4'' triples flagged)",
        "SUCCESS",
    )
    return stars_all, pairs


# =============================================================================
# 2. LIVE 66-MONTH GAIA DR4 WIDE-RADIUS DEGROUPING (100 kAU & 250 kAU)
# =============================================================================

def _merge_id_intervals(intervals):
    if not intervals:
        return []
    s = sorted(intervals, key=lambda x: x[0])
    merged = [list(s[0])]
    for lo, hi in s[1:]:
        if lo <= merged[-1][1] + 1:
            merged[-1][1] = max(merged[-1][1], hi)
        else:
            merged.append([lo, hi])
    return merged


def run_wide_radius_degrouping(rv_binaries, parent_df):
    """Search inclusive 250 kAU footprints and apply nested projected cuts.
    Field coverage is conditional on measured parallax S/N > 6 and available PM.
    The legacy parent tree supplies an additional 3D veto.
    """
    proc_dir = PROJECT_ROOT / "data" / "processed"
    digest = hashlib.sha256(b"full250-v3")
    for frame in (rv_binaries, parent_df):
        digest.update(pd.util.hash_pandas_object(frame, index=False).values.tobytes())
    deg_cache = proc_dir / f"step038_full250_{digest.hexdigest()[:20]}.parquet"
    batch_dir = proc_dir / "field250"
    batch_dir.mkdir(exist_ok=True)
    if deg_cache.exists():
        cached = pd.read_parquet(deg_cache)
        key_have = set(zip(cached["dr3_source_id1"].astype(np.int64), cached["dr3_source_id2"].astype(np.int64)))
        key_need = set(zip(rv_binaries["dr3_source_id1"].astype(np.int64), rv_binaries["dr3_source_id2"].astype(np.int64)))
        if key_need.issubset(key_have):
            print_status(f"Loading cached live DR4 wide-radius degrouping flags ({len(cached):,} pairs)", "INFO")
            return rv_binaries.merge(
                cached,
                on=["dr3_source_id1", "dr3_source_id2"],
                how="left",
            )

    print_status(f"Running live 66-month Gaia DR4 100-250 kAU wide-field degrouping across {len(rv_binaries):,} RV-confirmed binaries...", "INFO")

    # Use nested HEALPix nside=512 (level 9, 0.114 deg = 412'' pixels, scale9 = 2^41)
    nside = 512
    scale9 = (1 << 35) * (4 ** (12 - 9))  # 2^41

    ra_mid = 0.5 * (rv_binaries["ra1"].to_numpy(float) + rv_binaries["ra2"].to_numpy(float))
    dra_wrap = np.abs(rv_binaries["ra1"].to_numpy(float) - rv_binaries["ra2"].to_numpy(float)) > 180.0
    ra_mid[dra_wrap] = (ra_mid[dra_wrap] + 180.0) % 360.0
    dec_mid = 0.5 * (rv_binaries["dec1"].to_numpy(float) + rv_binaries["dec2"].to_numpy(float))
    dist_pc = rv_binaries["dist_pc"].to_numpy(float)

    w1 = 1.0 / np.maximum(rv_binaries["parallax_error1"].to_numpy(float) ** 2, 1e-6)
    w2 = 1.0 / np.maximum(rv_binaries["parallax_error2"].to_numpy(float) ** 2, 1e-6)
    plx_b = (w1 * rv_binaries["parallax1"].to_numpy(float) + w2 * rv_binaries["parallax2"].to_numpy(float)) / (w1 + w2)
    plx_err_b = 1.0 / np.sqrt(w1 + w2)

    if not np.all(np.isfinite(dist_pc) & (dist_pc > 0)):
        raise ValueError("Invalid field search distances")
    theta_arcsec = 250_000.0 / dist_pc
    theta_rad_arr = (theta_arcsec / 3600.0) * (np.pi / 180.0)
    vecs = hp.ang2vec(ra_mid, dec_mid, lonlat=True)

    binary_pixels = []
    pix_min_plx = {}
    for i in range(len(rv_binaries)):
        pix = hp.query_disc(nside, vecs[i], float(theta_rad_arr[i]), inclusive=True, nest=True)
        p_list = [int(p) for p in pix]
        binary_pixels.append(p_list)
        p_floor = max(0., float(plx_b[i] - 3 * plx_err_b[i]) / 1.5)
        for p in p_list:
            if p not in pix_min_plx or p_floor < pix_min_plx[p]:
                pix_min_plx[p] = p_floor

    # For S/N>6 a passing neighbour has plx_b < 1.5*plx + 3*err_b.
    # Group intervals by conservative lower parallax bounds to avoid huge nearby fields.
    groups = {}
    for pix, floor in pix_min_plx.items():
        groups.setdefault(int(floor * 2) / 2, []).append(pix)
    int_batches = []
    for floor, pixels in sorted(groups.items()):
        intervals = _merge_id_intervals([(p*scale9, (p+1)*scale9-1) for p in sorted(pixels)])
        int_batches.extend((floor, intervals[i:i+85]) for i in range(0,len(intervals),85))
    n_ib = len(int_batches)
    print_status(f"Full 250 kAU footprint: {len(pix_min_plx)} pixels in {n_ib} batches", "INFO")

    def _fetch_nb_batch(batch, b_idx):
        floor, iv_list = batch
        where_or = " OR ".join(f"(source_id BETWEEN {lo} AND {hi})" for lo, hi in iv_list)
        sql = f"""SELECT TOP 50001 source_id, ra, dec, parallax, parallax_error, pmra, pmdec
        FROM gaiadr4.gaia_source WHERE ({where_or})
        AND parallax > {floor:.2f} AND parallax_over_error > 6"""
        path = batch_dir / (hashlib.sha256(sql.encode()).hexdigest() + ".parquet")
        if path.exists():
            return b_idx, pd.read_parquet(path)
        rows = _tap_query_csv(sql, timeout=150)
        if "source_id" not in rows or not set("ra dec pmra pmdec parallax parallax_error".split()) <= set(rows):
            raise RuntimeError("Unexpected field TAP response")
        if len(rows) >= 50001:
            if len(iv_list) == 1:
                lo, hi = iv_list[0]
                mid = (lo+hi)//2
                iv_list = [(lo,mid),(mid+1,hi)]
            mid = len(iv_list)//2
            rows = pd.concat([_fetch_nb_batch((floor,part), b_idx)[1] for part in (iv_list[:mid],iv_list[mid:])])
        tmp = path.with_suffix(".tmp")
        rows.to_parquet(tmp,index=False)
        tmp.replace(path)
        return b_idx, rows

    nb_parts = []
    t0 = time.time()
    with concurrent.futures.ThreadPoolExecutor(max_workers=5) as ex:
        futs = [ex.submit(_fetch_nb_batch, b, i) for i, b in enumerate(int_batches)]
        done = 0
        for fut in concurrent.futures.as_completed(futs):
            _, df_nb = fut.result()
            if len(df_nb) > 0:
                nb_parts.append(df_nb)
            done += 1
            if done % 30 == 0 or done == n_ib:
                print_status(f"  DR4 neighbor scan progress: {done}/{n_ib} batches ({time.time()-t0:.1f}s)", "INFO")

    nb_df = pd.concat(nb_parts, ignore_index=True).drop_duplicates(subset=["source_id"]).reset_index(drop=True)
    print_status(f"  Retrieved {len(nb_df):,} local Gaia DR4 field stars across all binary footprints.", "SUCCESS")

    # Index retrieved DR4 stars by level-9 nested HEALPix pixel for O(1) lookup per binary
    nb_df["hpx9"] = (nb_df["source_id"].to_numpy(np.int64) // scale9).astype(np.int64)
    pix_groups = {int(k): g for k, g in nb_df.groupby("hpx9")}

    # Also build exact 3D KD-tree on all 716,740 stars in parent_df for boundary-free cross-check out to 250 kAU (1.21 pc)
    p_stars = pd.concat([
        parent_df[["source_id1", "ra1", "dec1", "parallax1", "pmra1", "pmdec1"]].rename(
            columns={"source_id1": "sid", "ra1": "ra", "dec1": "dec", "parallax1": "plx", "pmra1": "pmra", "pmdec1": "pmdec"}
        ),
        parent_df[["source_id2", "ra2", "dec2", "parallax2", "pmra2", "pmdec2"]].rename(
            columns={"source_id2": "sid", "ra2": "ra", "dec2": "dec", "parallax2": "plx", "pmra2": "pmra", "pmdec2": "pmdec"}
        ),
    ], ignore_index=True).drop_duplicates(subset=["sid"]).dropna()
    d_p = 1000.0 / np.maximum(p_stars["plx"].to_numpy(float), 0.1)
    ra_p = np.deg2rad(p_stars["ra"].to_numpy(float))
    dec_p = np.deg2rad(p_stars["dec"].to_numpy(float))
    xyz_p = np.column_stack([d_p * np.cos(dec_p) * np.cos(ra_p), d_p * np.cos(dec_p) * np.sin(ra_p), d_p * np.sin(dec_p)])
    kdt_parent = spatial.cKDTree(xyz_p)
    p_sid_arr = p_stars["sid"].to_numpy(np.int64)
    p_pmra_arr = p_stars["pmra"].to_numpy(float)
    p_pmdec_arr = p_stars["pmdec"].to_numpy(float)

    has_100k = np.zeros(len(rv_binaries), dtype=bool)
    has_250k = np.zeros(len(rv_binaries), dtype=bool)
    n_nb_250k = np.zeros(len(rv_binaries), dtype=int)

    sid1_arr = rv_binaries["dr3_source_id1"].to_numpy(np.int64)
    sid2_arr = rv_binaries["dr3_source_id2"].to_numpy(np.int64)
    pmra_b = 0.5 * (rv_binaries["pmra1"].to_numpy(float) + rv_binaries["pmra2"].to_numpy(float))
    pmdec_b = 0.5 * (rv_binaries["pmdec1"].to_numpy(float) + rv_binaries["pmdec2"].to_numpy(float))

    for i in range(len(rv_binaries)):
        i1, i2 = int(sid1_arr[i]), int(sid2_arr[i])
        sub_frames = [pix_groups[p] for p in binary_pixels[i] if p in pix_groups]
        found_ids_250 = set()
        if sub_frames:
            cand_nb = pd.concat(sub_frames, ignore_index=True)
            s_nb = cand_nb["source_id"].to_numpy(np.int64)
            not_self = (s_nb != i1) & (s_nb != i2)
            if np.any(not_self):
                cand_nb = cand_nb[not_self]
                dplx_sig = np.abs(cand_nb["parallax"].to_numpy(float) - plx_b[i]) / np.hypot(
                    cand_nb["parallax_error"].to_numpy(float), plx_err_b[i]
                )
                # Sky-plane angular separation (exact great-circle haversine)
                ra_c = np.deg2rad(cand_nb["ra"].to_numpy(float))
                dec_c = np.deg2rad(cand_nb["dec"].to_numpy(float))
                ra0 = np.deg2rad(ra_mid[i])
                dec0 = np.deg2rad(dec_mid[i])
                sin_ddec = np.sin(0.5 * (dec_c - dec0))
                sin_dra = np.sin(0.5 * (ra_c - ra0))
                ang_rad = 2.0 * np.arcsin(np.sqrt(np.clip(sin_ddec ** 2 + np.cos(dec0) * np.cos(dec_c) * sin_dra ** 2, 0.0, 1.0)))
                r_perp_au = ang_rad * (180.0 / np.pi) * 3600.0 * dist_pc[i]

                dv_perp = K_KMS * (dist_pc[i] / 1000.0) * np.hypot(
                    cand_nb["pmra"].to_numpy(float) - pmra_b[i],
                    cand_nb["pmdec"].to_numpy(float) - pmdec_b[i],
                )
                comov = (dplx_sig < 3.0) & (dv_perp < 5.0)
                m100 = comov & (r_perp_au < 100_000.0)
                m250 = comov & (r_perp_au < 250_000.0)
                if np.any(m100):
                    has_100k[i] = True
                if np.any(m250):
                    has_250k[i] = True
                    found_ids_250.update(int(x) for x in cand_nb["source_id"].to_numpy(np.int64)[m250])

        # Supplement with boundary-free 3D KD-tree check out to 1.5 pc (309 kAU in 3D) for nearby binaries
        ra0_r, dec0_r = np.deg2rad(ra_mid[i]), np.deg2rad(dec_mid[i])
        pt3d = np.array([dist_pc[i] * np.cos(dec0_r) * np.cos(ra0_r), dist_pc[i] * np.cos(dec0_r) * np.sin(ra0_r), dist_pc[i] * np.sin(dec0_r)])
        idxs = kdt_parent.query_ball_point(pt3d, r=1.5)
        for j in idxs:
            sj = int(p_sid_arr[j])
            if sj == i1 or sj == i2:
                continue
            dv_p = K_KMS * (dist_pc[i] / 1000.0) * np.hypot(p_pmra_arr[j] - pmra_b[i], p_pmdec_arr[j] - pmdec_b[i])
            if dv_p < 5.0:
                r3_au = float(np.linalg.norm(xyz_p[j] - pt3d)) * 206264.8
                if r3_au < 100_000.0:
                    has_100k[i] = True
                if r3_au < 250_000.0:
                    has_250k[i] = True
                    found_ids_250.add(sj)

        n_nb_250k[i] = len(found_ids_250)

    out_flags = pd.DataFrame({
        "dr3_source_id1": sid1_arr,
        "dr3_source_id2": sid2_arr,
        "has_neighbor_100kAU": has_100k,
        "has_neighbor_250kAU": has_250k,
        "n_comoving_neighbors_250kAU": n_nb_250k,
    })
    out_flags["field_stars"] = len(nb_df)
    out_flags["field_pixels"] = len(pix_min_plx)
    out_flags.to_parquet(deg_cache, index=False)
    print_status(
        f"  Wide-radius degrouping complete: {int(has_100k.sum())}/{len(rv_binaries)} ({100*has_100k.mean():.2f}%) "
        f"have a co-moving DR4 neighbor <100 kAU; {int(has_250k.sum())} ({100*has_250k.mean():.2f}%) <250 kAU",
        "SUCCESS",
    )
    res_df = rv_binaries.copy()
    res_df["has_neighbor_100kAU"] = has_100k
    res_df["has_neighbor_250kAU"] = has_250k
    res_df["n_comoving_neighbors_250kAU"] = n_nb_250k
    res_df["field_stars"] = len(nb_df)
    res_df["field_pixels"] = len(pix_min_plx)
    return res_df


# =============================================================================
# 3. ROBUST CORE ESTIMATORS & CALIPER PROPENSITY MATCHING
# =============================================================================

def huber_location(v, delta=1.345, max_iter=30):
    v = np.asarray(v, dtype=float)
    med = float(np.median(v))
    mad = float(1.4826 * np.median(np.abs(v - med)))
    if mad < 1e-10:
        return med
    mu = med
    for _ in range(max_iter):
        r = (v - mu) / mad
        w = np.where(np.abs(r) <= delta, 1.0, delta / np.maximum(np.abs(r), 1e-12))
        mu_new = float(np.sum(w * v) / np.sum(w))
        if abs(mu_new - mu) < 1e-7 * mad:
            break
        mu = mu_new
    return mu


def interquartile_mean(v, q_lo=25.0, q_hi=75.0):
    v = np.sort(np.asarray(v, dtype=float))
    n = len(v)
    i0 = int(np.floor(n * (q_lo / 100.0)))
    i1 = max(int(np.ceil(n * (q_hi / 100.0))), i0 + 1)
    return float(np.mean(v[i0:i1]))


def boot_core_estimator_ratio(v_in, v_out, fn, rng, n_boot=4000):
    obs_in = fn(v_in)
    obs_out = fn(v_out)
    obs_rat = obs_out / obs_in
    ii = rng.integers(0, len(v_in), size=(n_boot, len(v_in)))
    io_ = rng.integers(0, len(v_out), size=(n_boot, len(v_out)))
    b_rat = np.array([fn(v_out[io_[b]]) / fn(v_in[ii[b]]) for b in range(n_boot)])
    return {
        "in_val": float(obs_in),
        "out_val": float(obs_out),
        "ratio": float(obs_rat),
        "ci95": [float(np.percentile(b_rat, 2.5)), float(np.percentile(b_rat, 97.5))],
        "p_le_1": float(np.mean(b_rat <= 1.0)),
    }


def caliper_match_1to1_z(df_sub, z_lo_max=100.0, z_hi_min=150.0, cal_lnd=0.10, cal_lnm=0.12, cal_lns=0.20):
    """
    Greedy minimum-distance 1:1 matching without replacement between high-|Z| (>150 pc)
    and low-|Z| (<100 pc) binaries on standardized (ln dist_pc, ln mass_total, ln sep_AU)
    within strict per-axis calipers. Returns low and high samples in matched order.
    """
    lo = df_sub[df_sub["abs_z_pc"] < z_lo_max].copy().reset_index(drop=True)
    hi = df_sub[df_sub["abs_z_pc"] > z_hi_min].copy().reset_index(drop=True)
    if len(lo) == 0 or len(hi) == 0:
        return lo.iloc[:0], hi.iloc[:0]

    lnd_lo, lnm_lo, lns_lo = np.log(lo["dist_pc"].to_numpy(float)), np.log(lo["mass_total_flame_any"].to_numpy(float)), np.log(lo["sep_AU"].to_numpy(float))
    lnd_hi, lnm_hi, lns_hi = np.log(hi["dist_pc"].to_numpy(float)), np.log(hi["mass_total_flame_any"].to_numpy(float)), np.log(hi["sep_AU"].to_numpy(float))

    # Build all valid candidate pairs within calipers and sort globally by normalized distance
    cand_edges = []
    for i_h in range(len(hi)):
        dd = np.abs(lnd_lo - lnd_hi[i_h])
        dm = np.abs(lnm_lo - lnm_hi[i_h])
        ds = np.abs(lns_lo - lns_hi[i_h])
        ok = (dd <= cal_lnd) & (dm <= cal_lnm) & (ds <= cal_lns)
        for i_l in np.where(ok)[0]:
            cost = (dd[i_l] / cal_lnd) ** 2 + (dm[i_l] / cal_lnm) ** 2 + (ds[i_l] / cal_lns) ** 2
            cand_edges.append((float(cost), int(i_l), int(i_h)))

    cand_edges.sort(key=lambda x: x[0])
    used_lo, used_hi = set(), set()
    matched_lo, matched_hi = [], []
    for _, i_l, i_h in cand_edges:
        if i_l not in used_lo and i_h not in used_hi:
            used_lo.add(i_l)
            used_hi.add(i_h)
            matched_lo.append(i_l)
            matched_hi.append(i_h)

    return lo.iloc[matched_lo].copy().reset_index(drop=True), hi.iloc[matched_hi].copy().reset_index(drop=True)


# =============================================================================
# 4. COUPLED MILKY WAY QUADRATURE SCREENING LAW & 2D (g_N x |Z|) COVARIANCE FIT
# =============================================================================

def u_eff_quadrature(z_pc, u_rho, step032, u_kin=U_KIN_FLOOR):
    """
    Coupled two-branch + Temporal Topology Milky Way ambient screening profile:
        u_eff(|Z|) = sqrt( u_kin^2 + u_rho^2 * [rho_b(|Z|) / rho_b(0)] )
    At |Z| -> infinity (halo/vacuum), rho_b -> 0 and u_eff -> u_kin = 0.16291037
    (the exact zero-parameter Paper 0/13 Solar-circle radial kinetic flux solution).
    """
    rho_z = step032.galactic_baryonic_density(z_pc)
    rho_0 = float(step032.galactic_baryonic_density(0.0))
    return np.sqrt(u_kin ** 2 + (u_rho ** 2) * (rho_z / rho_0))


def calibrate_u_rho_split_hemisphere_oos(c6, car_c6, obs_gn6, boot_gn6, step031, step032, step035, tpl, resp):
    """
    2-fold out-of-sample Galactic hemisphere cross-validation for quadrature screening
        u_eff(|Z|) = sqrt( u_kin^2 + u_rho^2 * [rho_b(|Z|) / rho_b(0)] ),  u_kin = 0.16291037.
    Fits u_rho on Northern Hemisphere (b > 0) 6-bin g_N profile -> evaluates at k = 0 on
    Southern Hemisphere (b < 0), and vice versa; adopts the cross-validated interior mean u_rho.
    """
    b_mid = 0.5 * (c6["b1"].to_numpy(float) + c6["b2"].to_numpy(float))
    grid_ur = np.linspace(0.20, 0.65, 19)
    z_all = car_c6["z_pc"]
    rstar_all = step031.rstar_au(car_c6["mtot"])

    c6_s35 = c6.copy()
    c6_s35["vt_spec_pcorr"] = c6_s35["vt_any"]
    c6_s35["sig_vt_spec"] = c6_s35["sig_any"]
    c6_s35["g_N"] = c6_s35["g_N_any"]

    sub_obs = {}
    for hkey, hmask in [("north", b_mid > 0.0), ("south", b_mid <= 0.0)]:
        o_h, _, _, b_h, _, _ = step035.compute_observed_binned_and_cov(
            c6_s35[hmask], "g_N", step035.GN_EDGES, n_boot=2000, seed=RANDOM_SEED + (611 if hkey == "north" else 612)
        )
        sub_obs[hkey] = (hmask, o_h, b_h)

    scan_by_ur = {}
    gn_idx = np.digitize(car_c6["g_N"], step035.GN_EDGES) - 1
    n_gb = len(step035.GN_EDGES) - 1

    for ur in grid_ur:
        u_vec = u_eff_quadrature(z_all, float(ur), step032)
        sim = step035.simulate_full_model(
            car_c6, tpl,
            lambda c, r3, uv=u_vec: np.sqrt(1.0 + 2.0 * step035.y_oriented_screened_vec(resp, np.maximum(r3 / rstar_all, 1e-4), uv)),
            step035.SEP_EDGES, step035.GN_EDGES, n_real=256, triple_frac=0.0, seed=RANDOM_SEED + 730, moments_only=True
        )
        pm = sim
        row_scores = {}
        for hkey, (hmask, o_h, b_h) in sub_obs.items():
            gn_pred_h = np.array([
                float(np.sqrt(np.maximum(np.mean(pm[hmask & (gn_idx == b)]), 1e-8)))
                for b in range(n_gb)
            ])
            sc_h = step035.score_ratio_profile(gn_pred_h, o_h, b_h, n_params=0, ref_bins=(6, 7))
            row_scores[hkey] = float(sc_h["chi2_shape_6dof"])
        scan_by_ur[float(ur)] = row_scores

    ur_fit_north = min(scan_by_ur.keys(), key=lambda u: scan_by_ur[u]["north"])
    ur_fit_south = min(scan_by_ur.keys(), key=lambda u: scan_by_ur[u]["south"])
    chi2_oos_south_given_north = scan_by_ur[ur_fit_north]["south"]
    chi2_oos_north_given_south = scan_by_ur[ur_fit_south]["north"]
    ur_cv_mean = 0.5 * (ur_fit_north + ur_fit_south)

    return {
        "u_rho_fit_north": float(ur_fit_north),
        "u_rho_fit_south": float(ur_fit_south),
        "u_rho_cv_mean": float(ur_cv_mean),
        "chi2_6dof_oos_south_given_north_k0": float(chi2_oos_south_given_north),
        "p_oos_south_given_north_k0": float(stats.chi2.sf(chi2_oos_south_given_north, 6)),
        "chi2_6dof_oos_north_given_south_k0": float(chi2_oos_north_given_south),
        "p_oos_north_given_south_k0": float(stats.chi2.sf(chi2_oos_north_given_south, 6)),
        "scan": [
            {"u_rho": u, "chi2_north": scan_by_ur[u]["north"], "chi2_south": scan_by_ur[u]["south"]}
            for u in sorted(scan_by_ur.keys())
        ],
    }


def compute_2d_gn_z_surface_and_cov(df_clean, rng, n_boot=3000):
    """
    Builds a 12-cell 2D (g_N x |Z|) surface across 3 vertical strata:
        Stratum 0: |Z| < 80 pc
        Stratum 1: 80 <= |Z| < 160 pc
        Stratum 2: |Z| >= 160 pc
    Within each stratum, 4 low-to-intermediate g_N transition/plateau bins:
        g_N in [10^-11.6, 10^-10.4), [10^-10.4, 10^-9.8), [10^-9.8, 10^-9.2), [10^-9.2, 10^-8.5)
    are normalized to that stratum's high-g_N screened inner baseline (g_N >= 10^-8.5 m/s^2).
    Returns observed 12-vector, 1-sigma errors, full 12x12 bootstrap covariance matrix, and bin metadata.
    """
    z_strata = [(0.0, 80.0, "|Z|<80 pc"), (80.0, 160.0, "80-160 pc"), (160.0, 5000.0, "|Z|>=160 pc")]
    gn_bins = [
        (10 ** (-11.6), 10 ** (-10.4)),
        (10 ** (-10.4), 10 ** (-9.8)),
        (10 ** (-9.8), 10 ** (-9.2)),
        (10 ** (-9.2), 10 ** (-8.5)),
    ]
    gn_ref_min = 10 ** (-8.5)

    v2_clean = df_clean["vt_any"].to_numpy(float) ** 2 - df_clean["sig_any"].to_numpy(float) ** 2
    gn_arr = df_clean["g_N_any"].to_numpy(float)
    z_arr = df_clean["abs_z_pc"].to_numpy(float)

    cell_masks = []
    ref_masks = []
    meta = []
    obs_vec = []

    for iz, (zlo, zhi, zlbl) in enumerate(z_strata):
        zm = (z_arr >= zlo) & (z_arr < zhi)
        rm = zm & (gn_arr >= gn_ref_min)
        ref_rms = float(np.sqrt(np.maximum(np.mean(v2_clean[rm]), 1e-8)))
        for ig, (glo, ghi) in enumerate(gn_bins):
            cm = zm & (gn_arr >= glo) & (gn_arr < ghi)
            c_rms = float(np.sqrt(np.maximum(np.mean(v2_clean[cm]), 1e-8)))
            obs_vec.append(c_rms / ref_rms)
            cell_masks.append(np.where(cm)[0])
            ref_masks.append(np.where(rm)[0])
            meta.append({
                "z_stratum": zlbl,
                "gn_bin_idx": ig,
                "gn_median": float(np.median(gn_arr[cm])) if np.any(cm) else float(np.sqrt(glo * ghi)),
                "n_cell": int(np.sum(cm)),
                "n_ref": int(np.sum(rm)),
                "obs_norm_ratio": float(c_rms / ref_rms),
            })

    obs_vec = np.array(obs_vec, dtype=float)
    boot_mat = np.zeros((n_boot, 12), dtype=float)
    n_tot = len(v2_clean)
    # Stratified bootstrap within each cell and reference pool
    ref_boot = {}
    for iz in range(3):
        r_idx = ref_masks[iz * 4]
        rb = rng.integers(0, len(r_idx), size=(n_boot, len(r_idx)))
        ref_boot[iz] = np.sqrt(np.maximum(np.mean(v2_clean[r_idx][rb], axis=1), 1e-8))

    for c_i in range(12):
        iz = c_i // 4
        c_idx = cell_masks[c_i]
        cb = rng.integers(0, len(c_idx), size=(n_boot, len(c_idx)))
        c_rms_b = np.sqrt(np.maximum(np.mean(v2_clean[c_idx][cb], axis=1), 1e-8))
        boot_mat[:, c_i] = c_rms_b / ref_boot[iz]

    cov12 = np.cov(boot_mat, rowvar=False, ddof=1)
    # Tiny ridge stabilization (1e-6 * diag) for numerical precision
    cov12_reg = cov12 + 1e-6 * np.diag(np.diag(cov12))
    err12 = np.sqrt(np.diag(cov12))
    for i in range(12):
        meta[i]["err"] = float(err12[i])
    return obs_vec, err12, cov12_reg, cell_masks, ref_masks, meta


def score_model_on_2d_surface(pair_mean_x2, obs_vec, cov12_inv, cell_masks, ref_masks):
    pred_vec = np.zeros(12, dtype=float)
    for c_i in range(12):
        c_rms = float(np.sqrt(np.maximum(np.mean(pair_mean_x2[cell_masks[c_i]]), 1e-8)))
        r_rms = float(np.sqrt(np.maximum(np.mean(pair_mean_x2[ref_masks[c_i]]), 1e-8)))
        pred_vec[c_i] = c_rms / r_rms
    diff = obs_vec - pred_vec
    chi2_12 = float(diff @ cov12_inv @ diff)
    return chi2_12, pred_vec


# =============================================================================
# 5. BOUFOUROU (2026) LONG-PERIOD TRIPLE x ECCENTRICITY EVASION FORENSICS
# =============================================================================

def simulate_boufourou_evasion_matrix(carrier, obs_5stat, cov5_inv, obs_core_ratios, step035, rng):
    """
    Tests whether unresolved long-period inner hierarchical triples specifically selected
    to evade all 66-month Gaia DR4 channels (P_in in [6, 1000] yr, photocenter acceleration
    < 14.1 uas/yr^2, unresolved separation < 0.4'' or faint Delta_G > 4.0, |Delta_RV| < 2 v_c),
    coupled with separation-dependent outer eccentricity laws e(s) (Boufourou 2026,
    arXiv:2608.24556), can reproduce BOTH the 5-quantile covariance vector AND the tail-immune
    Huber / IQM / v_tilde < 1.25 core estimators.
    """
    n_pairs = len(carrier["sep"])
    sep = carrier["sep"]
    dist = carrier["dist"]
    vcirc = carrier["vcirc"]
    mtot = carrier["mtot"]
    m1 = carrier["m1"]

    # Pre-build outer orbital templates for thermal (alpha=1.0), subthermal (0.7), superthermal (1.5), and circular
    tpl_th = step035.build_orbital_templates(160_000, alpha_e=1.0, circular=False, seed=RANDOM_SEED + 810)
    tpl_sub = step035.build_orbital_templates(160_000, alpha_e=0.7, circular=False, seed=RANDOM_SEED + 811)
    tpl_sup = step035.build_orbital_templates(160_000, alpha_e=1.5, circular=False, seed=RANDOM_SEED + 812)
    tpl_vsup = step035.build_orbital_templates(160_000, alpha_e=1.8, circular=False, seed=RANDOM_SEED + 813)

    # Smooth separation-dependent weight w_wide(s) in [0, 1] for eccentricity gradients
    w_wide = np.clip((np.log10(np.maximum(sep, 100.0)) - 3.0) / 1.0, 0.0, 1.0)

    ecc_modes = [
        ("thermal_uniform", tpl_th, tpl_th),
        ("hwang22_th_to_super", tpl_th, tpl_sup),
        ("sub_to_super_gradient", tpl_sub, tpl_sup),
        ("th_to_hyper_gradient", tpl_th, tpl_vsup),
    ]
    f_triples = [0.0, 0.10, 0.20, 0.35, 0.50]

    n_real = 96
    m_in_mask = sep < 1000.0
    m_out_mask = sep >= 10000.0

    results_grid = []
    for em_name, tpl_inner_e, tpl_outer_e in ecc_modes:
        for ft in f_triples:
            idx_lo = rng.integers(0, len(tpl_inner_e["r3_over_s"]), size=(n_real, n_pairs))
            idx_hi = rng.integers(0, len(tpl_outer_e["r3_over_s"]), size=(n_real, n_pairs))
            use_hi = rng.random((n_real, n_pairs)) < w_wide[None, :]

            ux = np.where(use_hi, tpl_outer_e["qx"][idx_hi], tpl_inner_e["qx"][idx_lo])
            uy = np.where(use_hi, tpl_outer_e["qy"][idx_hi], tpl_inner_e["qy"][idx_lo])
            uz = np.where(use_hi, tpl_outer_e["qz"][idx_hi], tpl_inner_e["qz"][idx_lo])

            # Outer Newtonian orbit with dynamic mass inflation when a surviving hidden inner companion is present
            has_tr = rng.random((n_real, n_pairs)) < ft
            # Long-period inner triples: P_in in [6, 1000] yr (log-uniform), q_in in [0.1, 0.9]
            P_in_yr = 10.0 ** rng.uniform(np.log10(6.0), np.log10(1000.0), size=(n_real, n_pairs))
            q_in = rng.uniform(0.10, 0.90, size=(n_real, n_pairs))
            m_host = m1[None, :]
            a_in_au = ((m_host * (1.0 + q_in)) * (P_in_yr ** 2)) ** (1.0 / 3.0)
            # Approximate hierarchy cut: a_in < 0.25 * sep
            stable = a_in_au < (0.25 * sep[None, :])
            has_tr = has_tr & stable

            # Photocenter shift factor |q/(1+q) - l/(1+l)| with l = q^3.5
            lum_q = q_in ** 3.5
            delta_photo = np.abs(q_in / (1.0 + q_in) - lum_q / (1.0 + lum_q))
            # Instantaneous inner orbital acceleration & velocity of photocenter
            phi_in = rng.uniform(0.0, 2.0 * np.pi, size=(n_real, n_pairs))
            cos_i = rng.uniform(-1.0, 1.0, size=(n_real, n_pairs))
            sin_i = np.sqrt(np.maximum(1.0 - cos_i ** 2, 0.0))

            v_in_orb_kms = np.sqrt(G_AU_KMS2 * m_host * (1.0 + q_in) / np.maximum(a_in_au, 0.05))
            v_photo_x = np.where(has_tr, delta_photo * v_in_orb_kms * (-np.sin(phi_in)), 0.0)
            v_photo_y = np.where(has_tr, delta_photo * v_in_orb_kms * (np.cos(phi_in) * cos_i), 0.0)
            phase_window = np.pi*5.5/P_in_yr
            attenuation = 3*(np.sin(phase_window)-phase_window*np.cos(phase_window))/phase_window**3
            v_photo_x *= attenuation
            v_photo_y *= attenuation
            # Primary RV, rather than the photocentre velocity.
            v_photo_z = np.where(has_tr, q_in/(1+q_in) * v_in_orb_kms * (np.cos(phi_in) * sin_i), 0.0)

            # Check 66-month DR4 6-channel evasion conditions!
            # 1) Photocenter sky acceleration < 14.1 uas/yr^2 (for P_in > 6 yr; for P_in < 11 yr NSS 2-body catches large wobble)
            a_in_si = G_SI * (m_host * (1.0 + q_in) * M_SUN) / ((np.maximum(a_in_au, 0.05) * AU_M) ** 2)
            acc_photo_uas_yr2 = delta_photo * (a_in_si / (dist[None, :] * PC_M)) * (YR_S ** 2) * RAD_TO_UAS
            # Projected instantaneous curvature proxy, without a scan-law efficiency model.
            projected = np.sqrt(np.cos(phi_in)**2 + (np.sin(phi_in)*cos_i)**2)
            evades_nss_accel = acc_photo_uas_yr2 * projected < 14.1
            # 2) Angular separation < 0.4'' OR faint companion Delta_G = -2.5*log10(q^3.5) > 4.0 (evades IPD <= 2% & <4'' resolved pair)
            theta_in_arcsec = a_in_au * projected / dist[None, :]
            delta_g_mag = -2.5 * np.log10(np.maximum(lum_q, 1e-8))
            evades_resolved = (theta_in_arcsec < 0.40) | (delta_g_mag > 4.0)
            evades_dr4 = evades_nss_accel & evades_resolved

            # Only triples that evade DR4 NSS + resolved filters survive into the catalog!
            surv_tr = has_tr & evades_dr4
            m_dyn_fac = np.where(surv_tr, np.sqrt((mtot[None, :] + m_host * q_in) / mtot[None, :]), 1.0)

            vx = vcirc[None, :] * m_dyn_fac * ux + np.where(surv_tr, v_photo_x, 0.0)
            vy = vcirc[None, :] * m_dyn_fac * uy + np.where(surv_tr, v_photo_y, 0.0)
            vz = vcirc[None, :] * m_dyn_fac * uz + np.where(surv_tr, v_photo_z, 0.0)

            # Add exact Gaia DR4 proper-motion covariance & RV noise
            z1 = rng.standard_normal((n_real, n_pairs))
            z2 = rng.standard_normal((n_real, n_pairs))
            vx_obs = vx + carrier["l11"][None, :] * z1
            vy_obs = vy + carrier["l21"][None, :] * z1 + carrier["l22"][None, :] * z2
            vz_obs = vz + carrier["drv_err"][None, :] * rng.standard_normal((n_real, n_pairs))

            pass_rv = np.abs(vz_obs) < (2.0 * vcirc[None, :])
            vt = np.hypot(vx_obs, vy_obs) / vcirc[None, :]
            pass_all = pass_rv & (vt < 5.0) & (~has_tr | evades_dr4)

            from scripts.utils.conditional_draws import matrix_summary, equal_weights
            inner,outer = [matrix_summary(np.where(pass_all[:,mask],vt[:,mask],np.nan),
                           carrier["sig_vt"][mask], robust=True) for mask in (m_in_mask,m_out_mask)]
            pred_5 = np.array([outer[k]/inner[k] for k in step035.STAT_NAMES])
            d5 = obs_5stat - pred_5
            chi2_5 = float(d5 @ cov5_inv @ d5)
            huber_rat = outer["huber"]/inner["huber"]
            iqm_rat = outer["iqm"]/inner["iqm"]
            rms_bc125 = outer["core125"]/inner["core125"]
            io,jo = np.nonzero(pass_all[:,m_out_mask])
            surv_outer_tr_frac = float(np.average(surv_tr[:,m_out_mask][io,jo],
                weights=equal_weights(jo,m_out_mask.sum())))

            results_grid.append({
                "eccentricity_mode": em_name,
                "injected_triple_frac": float(ft),
                "surviving_dr4_outer_triple_frac": surv_outer_tr_frac,
                "pred_median_ratio": float(pred_5[0]),
                "pred_huber_ratio": float(huber_rat),
                "pred_iqm_25_75_ratio": float(iqm_rat),
                "pred_bound_core_lt1p25_rms_ratio": rms_bc125,
                "pred_rms_ratio": float(pred_5[4]),
                "chi2_5stat_cov": chi2_5,
            })
    return results_grid


# =============================================================================
# MAIN EXECUTION
# =============================================================================

def uniform_sample(step036):
    parent_df = pd.read_parquet(PROJECT_ROOT / "data" / "processed" / "dr3_legacy_parent_candidates.parquet")
    _, pairs_raw = ingest_uniform_g14p5_catalog(step036)

    # Apply exact 3D spherical perspective subtraction & Step 001 + RV confirmation cuts
    df = step036.apply_3d_perspective_apxp(pairs_raw)
    rv_ok = (
        np.isfinite(df["radial_velocity1"]) & np.isfinite(df["radial_velocity2"])
        & np.isfinite(df["radial_velocity_error1"]) & np.isfinite(df["radial_velocity_error2"])
    )
    drv = np.abs(df["radial_velocity1"] - df["radial_velocity2"])
    drv_err = np.hypot(df["radial_velocity_error1"], df["radial_velocity_error2"])
    plx_sig = np.abs(df["parallax1"] - df["parallax2"]) / np.hypot(df["parallax_error1"], df["parallax_error2"])

    base_step001 = (
        (df["ruwe1"] < 1.2) & (df["ruwe2"] < 1.2)
        & (df["ipd_frac_multi_peak1"].fillna(0) <= 2) & (df["ipd_frac_multi_peak2"].fillna(0) <= 2)
        & (df["parallax1"] / df["parallax_error1"] > 20.0) & (df["parallax2"] / df["parallax_error2"] > 20.0)
        & (np.hypot(df["pmra1"], df["pmdec1"]) / np.hypot(df["pmra_error1"], df["pmdec_error1"]) > 10.0)
        & (np.hypot(df["pmra2"], df["pmdec2"]) / np.hypot(df["pmra_error2"], df["pmdec_error2"]) > 10.0)
    )
    before_rv = (
        base_step001 & rv_ok
        & (plx_sig < 3.0)
        & np.isfinite(df["mass_total_flame_any"])
        & (df["mass1_flame_any"] > 0.1) & (df["mass2_flame_any"] > 0.1)
        & (df["vt_any"] < 5.0)
        & (df["sig_any"] < 0.5)
        & (df["sep_AU"] >= 100.0) & (df["sep_AU"] < 45000.0)
    )
    before_rv &= df.phot_g_mean_mag1.lt(14.5) & df.phot_g_mean_mag2.lt(14.5)
    conf_flame = before_rv & (drv_err < 1.) & (drv < 2.*df.v_circ_any)
    shuffle = rv_shuffle(df[before_rv], RANDOM_SEED+28)
    cs_all = df[conf_flame].copy().reset_index(drop=True)
    print_status(
        f"Enlarged RV-confirmed FLAME sample: N = {len(cs_all):,} "
        f"(inner <1k: {int((cs_all['sep_AU']<1000).sum()):,}, "
        f"mid 1-10k: {int(((cs_all['sep_AU']>=1000)&(cs_all['sep_AU']<10000)).sum()):,}, "
        f"outer >=10k: {int((cs_all['sep_AU']>=10000).sum()):,})",
        "SUCCESS",
    )

    # Run live 66-month Gaia DR4 100-250 kAU wide-field degrouping
    cs_all = run_wide_radius_degrouping(cs_all, parent_df)
    cs_all["flag_any_6ch_100kAU"] = cs_all["flag_any_5ch_mult"] | cs_all["has_neighbor_100kAU"]
    cs_all["flag_any_6ch_250kAU"] = cs_all["flag_any_5ch_mult"] | cs_all["has_neighbor_250kAU"]
    gmax_dr4 = np.maximum(cs_all["phot_g_mean_mag1"].to_numpy(float), cs_all["phot_g_mean_mag2"].to_numpy(float))
    cs_all["is_strict_uniform_dr4_g14p5"] = gmax_dr4 < 14.5

    return cs_all, shuffle


def uniform_carrier(c6, step035):
    dist_6 = c6["dist_pc"].to_numpy(float)
    sc_6 = K_KMS * 1e-3 * dist_6
    c11_6 = np.maximum((c6["pmra_error1"].to_numpy(float) ** 2 + c6["pmra_error2"].to_numpy(float) ** 2) * sc_6 ** 2, 1e-30)
    c22_6 = np.maximum((c6["pmdec_error1"].to_numpy(float) ** 2 + c6["pmdec_error2"].to_numpy(float) ** 2) * sc_6 ** 2, 1e-30)
    dpm_cov6 = (
        c6["pmra_pmdec_corr1"].fillna(0.0).to_numpy(float) * c6["pmra_error1"].to_numpy(float) * c6["pmdec_error1"].to_numpy(float)
        + c6["pmra_pmdec_corr2"].fillna(0.0).to_numpy(float) * c6["pmra_error2"].to_numpy(float) * c6["pmdec_error2"].to_numpy(float)
    )
    c12_6 = np.clip(dpm_cov6 * sc_6 ** 2, -0.999 * np.sqrt(c11_6 * c22_6), 0.999 * np.sqrt(c11_6 * c22_6))
    l11_6 = np.sqrt(c11_6)
    l21_6 = c12_6 / l11_6
    l22_6 = np.sqrt(np.maximum(c22_6 - l21_6 ** 2, 0.0))
    z_6 = c6["abs_z_pc"].to_numpy(float)
    car_c6 = {
        "sep": c6["sep_AU"].to_numpy(float),
        "vcirc": c6["v_circ_any"].to_numpy(float),
        "sig_vt": c6["sig_any"].to_numpy(float),
        "l11": l11_6, "l21": l21_6, "l22": l22_6,
        "drv_err": np.hypot(c6["radial_velocity_error1"].to_numpy(float), c6["radial_velocity_error2"].to_numpy(float)),
        "m1": c6["mass1_flame_any"].to_numpy(float),
        "m2": c6["mass2_flame_any"].to_numpy(float),
        "mtot": c6["mass_total_flame_any"].to_numpy(float),
        "z_pc": z_6, "dist": dist_6,
        "g_N": c6["g_N_any"].to_numpy(float),
        "g_ext": step035.mcmillan_g_ext_si(z_6),
    }
    return car_c6


def run_step_038():
    from scripts.utils.dr4_validation import common_profile
    print_status("Initializing Step 038: Decisive Gaia DR4 Degrouping, 2D (g_N x |Z|), & Forensics Suite", "TITLE")
    step031 = load_module("step031_s37", "step_031_embedded_response_forward.py")
    step032 = load_module("step032_s37", "step_032_environmental_forward_control.py")
    step035 = load_module("step035_s37", "step_035_multimodel_dr4_validation.py")
    step036 = load_module("step036_s37", "step_036_deep_dr4_apxp_multiplicity_and_z_test.py")

    cs_all, shuffle = uniform_sample(step036)
    rng = np.random.default_rng(RANDOM_SEED)

    # Multiplicity & wide-degrouping incidence inner vs outer
    inn_raw = cs_all[cs_all["sep_AU"] < 1000.0]
    out_raw = cs_all[cs_all["sep_AU"] >= 10000.0]
    degroup_census = {}
    for col, lbl in [
        ("flag_any_5ch_mult", "union_5ch_internal_multiplicity"),
        ("has_neighbor_100kAU", "comoving_third_star_lt100kAU"),
        ("has_neighbor_250kAU", "comoving_third_star_lt250kAU"),
        ("flag_any_6ch_100kAU", "union_6ch_incl_100kAU_degrouping"),
        ("flag_any_6ch_250kAU", "union_6ch_incl_250kAU_degrouping"),
    ]:
        ci, ni = int(inn_raw[col].sum()), len(inn_raw)
        co, no = int(out_raw[col].sum()), len(out_raw)
        _, pf = stats.fisher_exact([[co, no - co], [ci, ni - ci]])
        degroup_census[lbl] = {
            "inner_count": ci, "inner_frac": float(ci / ni),
            "outer_count": co, "outer_frac": float(co / no),
            "outer_minus_inner_pp": float(100.0 * (co / no - ci / ni)),
            "fisher_p": float(pf),
        }
        print_status(
            f"  Census [{lbl:34s}]: inner={100*ci/ni:5.2f}% ({ci}/{ni}) vs outer={100*co/no:5.2f}% ({co}/{no}), Fisher p={pf:.3g}",
            "INFO",
        )

    # Primary clean sample: 6-channel vetoed (all 5 internal 66m channels + 100 kAU wide degrouping!)
    c6 = cs_all[~cs_all["flag_any_6ch_100kAU"]].copy().reset_index(drop=True)
    c6_250 = cs_all[~cs_all["flag_any_6ch_250kAU"]].copy().reset_index(drop=True)
    c6_unif = c6[c6["is_strict_uniform_dr4_g14p5"]].copy().reset_index(drop=True)

    degroup_boost_battery = {}
    for bkey, bsub in [
        ("all_rv_flame_unvetoed", cs_all),
        ("veto_5ch_internal_66m", cs_all[~cs_all["flag_any_5ch_mult"]]),
        ("veto_6ch_degrouped_100kAU", c6),
        ("veto_6ch_degrouped_250kAU_jacobi", c6_250),
        ("strict_uniform_G14p5_all_sep_6ch_100kAU", c6_unif),
        ("bound_core_lt1p5_6ch_100kAU", c6[c6["vt_any"] < 1.5]),
        ("bound_core_lt1p25_6ch_100kAU", c6[c6["vt_any"] < 1.25]),
    ]:
        si = bsub[bsub["sep_AU"] < 1000.0]
        so = bsub[bsub["sep_AU"] >= 10000.0]
        res = step036.boot_ratio(
            si["vt_any"].to_numpy(float), si["sig_any"].to_numpy(float),
            so["vt_any"].to_numpy(float), so["sig_any"].to_numpy(float), rng
        )
        res["n_total"] = int(len(bsub))
        degroup_boost_battery[bkey] = res
        print_status(
            f"  Boost [{bkey:40s}]: N={len(bsub):,}, n={res['n_in']}/{res['n_out']} -> "
            f"RMS ratio = {res['ratio']:.3f} [{res['ci95'][0]:.3f}, {res['ci95'][1]:.3f}] (p={res['p_le_1']:.4g})",
            "SUCCESS",
        )

    # Tail-immune robust core estimators on 6-channel 100-kAU degrouped sample
    v_in_c6 = c6.loc[c6["sep_AU"] < 1000.0, "vt_any"].to_numpy(float)
    v_out_c6 = c6.loc[c6["sep_AU"] >= 10000.0, "vt_any"].to_numpy(float)
    core_estimators = {
        "median": boot_core_estimator_ratio(v_in_c6, v_out_c6, np.median, rng, n_boot=3000),
        "huber_m_estimator": boot_core_estimator_ratio(v_in_c6, v_out_c6, huber_location, rng, n_boot=2000),
        "interquartile_mean_25_75": boot_core_estimator_ratio(v_in_c6, v_out_c6, interquartile_mean, rng, n_boot=3000),
        "bound_core_rms_lt1p25": degroup_boost_battery["bound_core_lt1p25_6ch_100kAU"],
        "bound_core_rms_lt1p50": degroup_boost_battery["bound_core_lt1p5_6ch_100kAU"],
    }
    for ck, cv in core_estimators.items():
        print_status(
            f"  Core Estimator [{ck:26s}]: ratio = {cv['ratio']:.3f} [{cv['ci95'][0]:.3f}, {cv['ci95'][1]:.3f}] (p={cv['p_le_1']:.4g})",
            "SUCCESS",
        )

    # =========================================================================
    # HIGH-POWER VERTICAL |Z| DISCRIMINATOR (EQUAL-DISTANCE & 1:1 CALIPER MATCHED)
    # =========================================================================
    dust_safe_c6 = c6[
        (np.isfinite(c6["mass_flame_spec1"]) & np.isfinite(c6["mass_flame_spec2"]))
        | ((c6["azero_gspphot1"].fillna(99.0) < 0.10) & (c6["azero_gspphot2"].fillna(99.0) < 0.10))
    ].copy()
    rvs_only_c6 = c6[np.isfinite(c6["mass_flame_spec1"]) & np.isfinite(c6["mass_flame_spec2"])].copy()

    z_discriminator = {}

    # A) Equal-distance 180-450 pc & 200-450 pc outer (>=10 kAU) on 6ch-degrouped RVS-spec, dust-safe, and mass-free invariant
    for zkey, zdf, vcol, scol in [
        ("eqdist_180_450_outer10k_6ch_rvs_spec", rvs_only_c6[(rvs_only_c6["dist_pc"] >= 180) & (rvs_only_c6["dist_pc"] < 450) & (rvs_only_c6["sep_AU"] >= 10000)], "vt_any", "sig_any"),
        ("eqdist_200_450_outer10k_6ch_rvs_spec", rvs_only_c6[(rvs_only_c6["dist_pc"] >= 200) & (rvs_only_c6["dist_pc"] < 450) & (rvs_only_c6["sep_AU"] >= 10000)], "vt_any", "sig_any"),
        ("eqdist_200_450_outer10k_6ch_dust_immune", dust_safe_c6[(dust_safe_c6["dist_pc"] >= 200) & (dust_safe_c6["dist_pc"] < 450) & (dust_safe_c6["sep_AU"] >= 10000)], "vt_any", "sig_any"),
        ("eqdist_200_450_outer10k_6ch_mass_free_kms", dust_safe_c6[(dust_safe_c6["dist_pc"] >= 200) & (dust_safe_c6["dist_pc"] < 450) & (dust_safe_c6["sep_AU"] >= 10000)], "dv_kepler_invariant_kms", "sig_kepler_invariant_kms"),
    ]:
        zlo = zdf[zdf["abs_z_pc"] < 100.0]
        zhi = zdf[zdf["abs_z_pc"] > 150.0]
        bd = step036.boot_diff(zlo[vcol].to_numpy(float), zlo[scol].to_numpy(float), zhi[vcol].to_numpy(float), zhi[scol].to_numpy(float), rng)
        bd["median_dist_low_pc"] = float(zlo["dist_pc"].median())
        bd["median_dist_high_pc"] = float(zhi["dist_pc"].median())
        bd["median_mass_low_msun"] = float(zlo["mass_total_flame_any"].median())
        bd["median_mass_high_msun"] = float(zhi["mass_total_flame_any"].median())
        bd["z_sigma_equiv"] = float(bd["diff"] / max(bd["se"], 1e-8))
        z_discriminator[zkey] = bd
        print_status(
            f"  |Z| [{zkey:44s}]: n={bd['n_low']:3d}/{bd['n_high']:3d} (d={bd['median_dist_low_pc']:.0f}/{bd['median_dist_high_pc']:.0f}pc) | "
            f"{bd['rms_low']:.3f} -> {bd['rms_high']:.3f}, Delta={bd['diff']:+.3f}+/-{bd['se']:.3f} ({bd['z_sigma_equiv']:+.2f}sigma, p_1s={bd['p_one_sided_gt0']:.4f})",
            "SUCCESS",
        )

    # B) Exact 1:1 Caliper-Matched (ln d, ln M, ln s) across 150-550 pc on outer (>=10 kAU) 6ch-degrouped binaries
    #    Evaluated with both Boufourou-style tail-immune Huber M-estimator (all v_tilde, zero clipping) and bound-core (v_tilde < 1.5)
    for ckey, cdf, mode_est in [
        ("caliper_1to1_outer10k_allvt_huber_rvs", rvs_only_c6[(rvs_only_c6["dist_pc"] >= 150) & (rvs_only_c6["dist_pc"] < 550) & (rvs_only_c6["sep_AU"] >= 10000)], "huber"),
        ("caliper_1to1_outer10k_boundcore_rvs", rvs_only_c6[(rvs_only_c6["dist_pc"] >= 150) & (rvs_only_c6["dist_pc"] < 550) & (rvs_only_c6["sep_AU"] >= 10000) & (rvs_only_c6["vt_any"] < 1.5)], "rms"),
        ("caliper_1to1_outer10k_boundcore_dust_immune", dust_safe_c6[(dust_safe_c6["dist_pc"] >= 150) & (dust_safe_c6["dist_pc"] < 550) & (dust_safe_c6["sep_AU"] >= 10000) & (dust_safe_c6["vt_any"] < 1.5)], "rms"),
    ]:
        mlo, mhi = caliper_match_1to1_z(cdf, cal_lnd=0.12, cal_lnm=0.15, cal_lns=0.25)
        vlo, vhi = mlo["vt_any"].to_numpy(float), mhi["vt_any"].to_numpy(float)
        if mode_est == "huber":
            h_lo, h_hi = huber_location(vlo), huber_location(vhi)
            b_hd = np.array([
                huber_location(vhi[ix]) - huber_location(vlo[ix])
                for ix in rng.integers(0, len(vlo), (4000,len(vlo)))
            ])
            bd_vt = {
                "n_low": int(len(mlo)), "n_high": int(len(mhi)),
                "rms_low": float(h_lo), "rms_high": float(h_hi),
                "diff": float(h_hi - h_lo), "se": float(np.std(b_hd, ddof=1)),
                "ci95": [float(np.percentile(b_hd, 2.5)), float(np.percentile(b_hd, 97.5))],
                "p_one_sided_gt0": float(np.mean(b_hd <= 0.0)),
                "estimator": "huber_m_all_vt",
            }
        else:
            bd_vt = step036.boot_diff(vlo, mlo["sig_any"].to_numpy(float), vhi, mhi["sig_any"].to_numpy(float), rng, paired=True)
            bd_vt["estimator"] = "bound_core_rms_lt1p5"
        bd_vt["median_dist_low_pc"] = float(mlo["dist_pc"].median())
        bd_vt["median_dist_high_pc"] = float(mhi["dist_pc"].median())
        bd_vt["median_mass_low_msun"] = float(mlo["mass_total_flame_any"].median())
        bd_vt["median_mass_high_msun"] = float(mhi["mass_total_flame_any"].median())
        bd_vt["median_sep_low_au"] = float(mlo["sep_AU"].median())
        bd_vt["median_sep_high_au"] = float(mhi["sep_AU"].median())
        bd_vt["z_sigma_equiv"] = float(bd_vt["diff"] / max(bd_vt["se"], 1e-8))
        bd_vt["standardized_log_differences"] = matched_balance(mlo,mhi)
        z_discriminator[ckey] = bd_vt
        print_status(
            f"  1:1 Caliper [{ckey:44s}]: {bd_vt['n_low']} pairs (d={bd_vt['median_dist_low_pc']:.0f}/{bd_vt['median_dist_high_pc']:.0f}pc, "
            f"M={bd_vt['median_mass_low_msun']:.2f}/{bd_vt['median_mass_high_msun']:.2f}, s={bd_vt['median_sep_low_au']:.0f}/{bd_vt['median_sep_high_au']:.0f}AU) -> "
            f"Delta={bd_vt['diff']:+.3f}+/-{bd_vt['se']:.3f} ({bd_vt['z_sigma_equiv']:+.2f}sigma, p_1s={bd_vt['p_one_sided_gt0']:.4f})",
            "SUCCESS",
        )

    # =========================================================================
    # OUT-OF-SAMPLE QUADRATURE SCREENING & JOINT 15-BIN 2D (g_N x |Z|) FIT
    # =========================================================================
    print_status(f"Running split-hemisphere out-of-sample u_rho cross-validation & 15-bin 2D (g_N x |Z|) surface fit on N={len(c6):,} 6ch-degrouped binaries...", "INFO")
    ids_c6 = set(zip(c6["dr3_source_id1"].astype(np.int64), c6["dr3_source_id2"].astype(np.int64)))
    resp_all = step031.EmbeddedResponse()
    tpl_all = step035.build_orbital_templates(250_000, alpha_e=1.0, circular=False, seed=RANDOM_SEED + 302)

    # Build Channel 1 carrier for all N_c6 6ch-degrouped RV-confirmed FLAME binaries
    car_c6 = uniform_carrier(c6, step035)
    z_6 = car_c6["z_pc"]
    rstar_6 = step031.rstar_au(car_c6["mtot"])

    # Compute BOTH 1D 6-bin g_N covariance AND 12-cell 2D (g_N x |Z|) surface covariance on c6
    c6_s35 = c6.copy()
    c6_s35["vt_spec_pcorr"] = c6_s35["vt_any"]
    c6_s35["sig_vt_spec"] = c6_s35["sig_any"]
    c6_s35["g_N"] = c6_s35["g_N_any"]
    obs_gn6, err_gn6, cov_gn6, boot_gn6, _, _ = step035.compute_observed_binned_and_cov(
        c6_s35, "g_N", step035.GN_EDGES, n_boot=3000, seed=RANDOM_SEED + 501
    )
    obs_2d12, err_2d12, cov_2d12, cell_masks12, ref_masks12, meta_2d12 = compute_2d_gn_z_surface_and_cov(c6, rng, n_boot=3000)
    cov_2d12_inv = np.linalg.inv(cov_2d12)

    cv_hemi = calibrate_u_rho_split_hemisphere_oos(c6, car_c6, obs_gn6, boot_gn6, step031, step032, step035, tpl_all, resp_all)
    u_rho_oos = cv_hemi["u_rho_cv_mean"]
    u_eff_midplane_oos = float(u_eff_quadrature(47.0, u_rho_oos, step032))
    def additional(car,z):
        # The same companion demographics and gravity prescriptions on both channels.
        result = {}
        m1,m2 = car["m1"],car["m2"]
        mt = m1+m2
        def response(u,component=False):
            scales = [step031.rstar_au(m) for m in (m1,m2,mt)]
            def boost(c,r):
                def y(i):
                    return resp_all.y_oriented_screened_vector(r/scales[i],u)
                field = (m1*y(0)+m2*y(1))/mt if component else y(2)
                return np.sqrt(1+2*field)
            return boost
        uq = u_eff_quadrature(z,u_rho_oos,step032)
        ref = step032.u0_density_mapping(z,.5,.20,47.)
        solar = np.full_like(z,U_KIN_FLOOR)
        for key,u,comp,k in [("solar_fixed",solar,False,0),("solar_components",solar,True,0),
                            ("density020",ref,False,0),("density020_components",ref,True,0),
                            ("quadrature_components",uq,True,1)]:
            result[key]=(key,response(u,comp),0.,k)
        def efe(kind):
            gext = step035.mcmillan_g_ext_si(z)
            return lambda c,r:step035.mond_efe_velocity_boost(G_SI*M_SUN*mt/(AU_M*r)**2,gext,kind=kind)
        for name,fn,k in [("newton",lambda c,r:np.ones_like(r),0),("quadrature",response(uq),1),
                          ("rar",efe("rar"),0),("simple",efe("simple"),0),("standard",efe("standard"),0)]:
            for percent in (5,10,20,30,35,40):
                if name=="newton" and percent==20:
                    continue
                key = f"{name}_mix{percent}"
                result[key]=(key,fn,percent/100,k+1)
        return result

    env_disj = step035.compute_strictly_disjoint_env_channel(
        ids_c6, step031, step032, tpl_all, resp_all, n_boot=3000,
        quadrature=lambda z: u_eff_quadrature(z, u_rho_oos, step032), additional=additional)
    chi2_env_urho = env_disj["models"]["tep_3d_quadrature_oos"]["chi2_cov_3dof"]
    print_status(
        f"  Split-hemisphere out-of-sample quadrature xval: u_rho(North)={cv_hemi['u_rho_fit_north']:.3f} "
        f"-> South OOS chi2_6={cv_hemi['chi2_6dof_oos_south_given_north_k0']:.2f} (p={cv_hemi['p_oos_south_given_north_k0']:.3f}); "
        f"u_rho(South)={cv_hemi['u_rho_fit_south']:.3f} -> North OOS chi2_6={cv_hemi['chi2_6dof_oos_north_given_south_k0']:.2f} "
        f"(p={cv_hemi['p_oos_north_given_south_k0']:.3f}); mean u_rho={u_rho_oos:.3f} (u_eff(47pc)={u_eff_midplane_oos:.3f}, halo asymptote={U_KIN_FLOOR:.4f})",
        "SUCCESS",
    )

    u_quad_oos_vec = u_eff_quadrature(z_6, u_rho_oos, step032)
    u_p50_vec = step032.u0_density_mapping(z_6, 0.5, 0.35, 47.0)
    u_p67_vec = step032.u0_density_mapping(z_6, 2.0 / 3.0, 0.35, 47.0)
    u_const_vec = np.full_like(z_6, 0.35)

    models_15bin = {}
    model_specs = [
        ("newton_thermal", "Newtonian gravity (thermal)", lambda c, r3: np.ones_like(r3), 0.0, 0, 0, float(env_disj["models"]["newton_thermal"]["chi2_cov_3dof"])),
        ("newton_triples_20pct", "Newtonian + 20% filtered triples", lambda c, r3: np.ones_like(r3), 0.20, 1, 1, float(env_disj["models"]["newton_triples_20pct"]["chi2_cov_3dof"])),
        ("mond_efe_standard", "MOND + EFE (Standard nu)", lambda c, r3: step035.mond_efe_velocity_boost(G_SI * (c["mtot"] * M_SUN) / ((r3 * AU_M) ** 2), c["g_ext"], kind="standard", include_dilation=True), 0.0, 0, 0, float(env_disj["models"]["mond_efe_standard"]["chi2_cov_3dof"])),
        ("mond_efe_rar", "MOND + EFE (McGaugh RAR nu)", lambda c, r3: step035.mond_efe_velocity_boost(G_SI * (c["mtot"] * M_SUN) / ((r3 * AU_M) ** 2), c["g_ext"], kind="rar", include_dilation=True), 0.0, 0, 0, float(env_disj["models"]["mond_efe_rar"]["chi2_cov_3dof"])),
        ("mond_efe_simple", "MOND + EFE (Simple nu)", lambda c, r3: step035.mond_efe_velocity_boost(G_SI * (c["mtot"] * M_SUN) / ((r3 * AU_M) ** 2), c["g_ext"], kind="simple", include_dilation=True), 0.0, 0, 0, float(env_disj["models"]["mond_efe_simple"]["chi2_cov_3dof"])),
        ("tep_constant_u0_0p35", "Constant-u0 unmodulated TEP (u0=0.35)", lambda c, r3: np.sqrt(1.0 + 2.0 * step035.y_oriented_screened_vec(resp_all, np.maximum(r3 / rstar_6, 1e-4), u_const_vec)), 0.0, 1, 1, float(env_disj["models"]["tep_constant_u0_0p35"]["chi2_cov_3dof"])),
        ("tep_3d_galactic_p50", "3D-Galactic TEP PDE (u_mid=0.35, DR3 p=1/2)", lambda c, r3: np.sqrt(1.0 + 2.0 * step035.y_oriented_screened_vec(resp_all, np.maximum(r3 / rstar_6, 1e-4), u_p50_vec)), 0.0, 1, 1, float(env_disj["models"]["tep_3d_galactic_p50"]["chi2_cov_3dof"])),
        ("tep_3d_galactic_p67", "3D-Galactic TEP PDE (u_mid=0.35, p=2/3)", lambda c, r3: np.sqrt(1.0 + 2.0 * step035.y_oriented_screened_vec(resp_all, np.maximum(r3 / rstar_6, 1e-4), u_p67_vec)), 0.0, 2, 2, float(env_disj["models"]["tep_3d_galactic_p67"]["chi2_cov_3dof"])),
        ("tep_3d_quadrature_oos", f"3D-Galactic Quadrature TEP (u_kin=0.1629, fold-mean u_rho={u_rho_oos:.2f})", lambda c, r3: np.sqrt(1.0 + 2.0 * step035.y_oriented_screened_vec(resp_all, np.maximum(r3 / rstar_6, 1e-4), u_quad_oos_vec)), 0.0, 1, 1, chi2_env_urho),
    ]

    for key,(name,boost,frac,k) in additional(car_c6,z_6).items():
        model_specs.append((key,name,boost,frac,k,k,env_disj["models"][key]["chi2_cov_3dof"]))
    obs_5_c6, cov_5_c6, _ = step035.compute_observed_five_ratios_and_cov(c6_s35,n_boot=3000,seed=RANDOM_SEED+555)
    pred_2d_by_model = {}
    for mkey, mlbl, bfn, tf, k_joint, k_ch1_oos, c2_env3 in model_specs:
        if c2_env3 != env_disj["models"][mkey]["chi2_cov_3dof"]:
            raise ValueError(f"Cross-model environmental score for {mkey}")
        sim = step035.simulate_full_model(
            car_c6, tpl_all, bfn, step035.SEP_EDGES, step035.GN_EDGES, n_real=1024, triple_frac=tf, seed=RANDOM_SEED + 600
        )
        sc_1d = step035.score_ratio_profile(sim["gn_rms"], obs_gn6, boot_gn6, n_params=k_joint, ref_bins=(6, 7))
        c2_gn6 = float(sc_1d["chi2_shape_6dof"])
        c2_2d12, pred_vec12 = score_model_on_2d_surface(sim["pair_mean_x2"], obs_2d12, cov_2d12_inv, cell_masks12, ref_masks12)
        pred_2d_by_model[mkey] = pred_vec12.tolist()

        c2_9tot = c2_gn6 + c2_env3
        c2_15tot = c2_2d12 + c2_env3
        pred5 = np.array([sim["five_ratios"][k] for k in step035.STAT_NAMES])
        delta5 = obs_5_c6-pred5
        models_15bin[mkey] = {
            "fraction":tf,"pred5":pred5.tolist(),"distance5":float(delta5@np.linalg.solve(cov_5_c6,delta5)),
            "core_ratio":sim["outer_inner_ratio_v1p5"],
            "absolute_inner":sim["absolute_inner"], "absolute_outer":sim["absolute_outer"],
            "label": mlbl,
            "k_joint": int(k_joint),
            "k_ch1_out_of_sample": int(k_ch1_oos),
            "pred_outer_inner_ratio": float(sim["outer_inner_ratio"]),
            "profile": sc_1d,
            "chi2_ch1_1d_6bin": c2_gn6,
            "chi2_ch1_2d_12bin": c2_2d12,
            "chi2_ch1_2d_p_nominal": float(stats.chi2.sf(c2_2d12, 12 - k_ch1_oos)),
            "chi2_ch2_env_3bin": c2_env3,
            "chi2_9bin_total": c2_9tot,
            "p_9bin": float(stats.chi2.sf(c2_9tot, 9 - k_joint)),
            "score_9bin": float(c2_9tot),
            "chi2_15bin_2d_total": c2_15tot,
            "dof_15bin": int(15 - k_joint),
            "p_15bin": float(stats.chi2.sf(c2_15tot, 15 - k_joint)),
            "score_15bin": float(c2_15tot),
        }

    best_aic9 = min(v["score_9bin"] for v in models_15bin.values())
    best_aic15 = min(v["score_15bin"] for v in models_15bin.values())
    for mkey, v in models_15bin.items():
        v["delta_chi2_9bin"] = float(v["score_9bin"] - best_aic9)
        v["delta_chi2_15bin"] = float(v["score_15bin"] - best_aic15)
        print_status(
            f"  2D 15-bin [{mkey:22s}] (k={v['k_joint']}): 2D_Ch1(12)={v['chi2_ch1_2d_12bin']:5.2f} + Env(3)={v['chi2_ch2_env_3bin']:4.2f} "
            f"=> TOTAL={v['chi2_15bin_2d_total']:5.2f} (p={v['p_15bin']:.4g}, dChi2_15={v['delta_chi2_15bin']:+5.1f} | 9-bin dChi2={v['delta_chi2_9bin']:+5.1f})",
            "SUCCESS" if v["delta_chi2_15bin"] < 2.5 else "INFO",
        )

    # Split-hemisphere (North b > 0 -> South b < 0) out-of-sample cross-validation of quadrature u_rho
    b_mid6 = 0.5 * (c6["b1"].to_numpy(float) + c6["b2"].to_numpy(float))
    north_idx = np.where(b_mid6 > 0.0)[0]
    south_idx = np.where(b_mid6 < 0.0)[0]
    # Out-of-fold prediction for each carrier uses only the other hemisphere.
    u_fold = np.where(b_mid6 > 0, cv_hemi["u_rho_fit_south"], cv_hemi["u_rho_fit_north"])
    u_fold_vec = u_eff_quadrature(z_6, u_fold, step032)
    sim_quad = step035.simulate_full_model(
        car_c6, tpl_all,
        lambda c, r3: np.sqrt(1.0 + 2.0 * step035.y_oriented_screened_vec(resp_all, np.maximum(r3 / rstar_6, 1e-4), u_fold_vec)),
        step035.SEP_EDGES, step035.GN_EDGES, n_real=512, triple_frac=0.0, seed=RANDOM_SEED + 699
    )
    hemisphere_oos = {}
    for hname, hmask in [("north_b_gt_0", b_mid6 > 0.0), ("south_b_le_0", b_mid6 <= 0.0)]:
        hsub = c6[hmask]
        hi_in = hsub["sep_AU"] < 1000.0
        hi_out = hsub["sep_AU"] >= 10000.0
        obs_h = step036.boot_ratio(
            hsub.loc[hi_in, "vt_any"].to_numpy(float), hsub.loc[hi_in, "sig_any"].to_numpy(float),
            hsub.loc[hi_out, "vt_any"].to_numpy(float), hsub.loc[hi_out, "sig_any"].to_numpy(float), rng
        )
        pm = sim_quad["pair_mean_x2"][hmask]
        pred_h = float(
            np.sqrt(np.maximum(np.mean(pm[hi_out.to_numpy()]), 1e-8))
            / np.sqrt(np.maximum(np.mean(pm[hi_in.to_numpy()]), 1e-8))
        )
        se_h = 0.5 * (obs_h["ci95"][1] - obs_h["ci95"][0]) / 1.96
        hemisphere_oos[hname] = {
            "n_in": obs_h["n_in"],
            "n_out": obs_h["n_out"],
            "observed_ratio": obs_h["ratio"],
            "ci95": obs_h["ci95"],
            "oos_predicted_ratio_k0": pred_h,
            "z_residual": float((obs_h["ratio"] - pred_h) / max(se_h, 1e-6)),
        }
        print_status(
            f"  Out-of-sample k=0 [{hname:13s}]: obs={obs_h['ratio']:.3f} vs pred={pred_h:.3f} (z={hemisphere_oos[hname]['z_residual']:+.2f}sigma)",
            "SUCCESS",
        )

    # =========================================================================
    # BOUFOUROU (2026) 20-MODEL ECCENTRICITY-TRIPLE EVASION MATRIX
    # =========================================================================
    print_status("Running Boufourou (2026) 20-model long-period (6-1000 yr) triple x eccentricity-gradient evasion matrix...", "INFO")
    obs_5_c6, cov_5_c6, _ = step035.compute_observed_five_ratios_and_cov(c6_s35, n_boot=3000, seed=RANDOM_SEED + 555)
    cov_5_c6_inv = np.linalg.inv(cov_5_c6)
    evasion_grid = simulate_boufourou_evasion_matrix(car_c6, obs_5_c6, cov_5_c6_inv, core_estimators, step035, rng)

    min_evasion_cell = min(evasion_grid, key=lambda r: r["chi2_5stat_cov"])
    max_evasion_huber = max(evasion_grid, key=lambda r: r["pred_huber_ratio"])
    print_status(
        f"  Boufourou 20-model Newtonian+Triple+Eccentricity grid bound: "
        f"best 5-stat chi2_cov = {min_evasion_cell['chi2_5stat_cov']:.2f} ({min_evasion_cell['eccentricity_mode']}, f_tr={min_evasion_cell['injected_triple_frac']:.2f}); "
        f"max Huber core ratio across all 20 cells = {max_evasion_huber['pred_huber_ratio']:.3f} vs observed {core_estimators['huber_m_estimator']['ratio']:.3f}!",
        "SUCCESS",
    )

    # =========================================================================
    # SAVE SUMMARY JSON & CORPUS-STYLED 4-PANEL FIGURE
    # =========================================================================
    summary = {
        "sample": {
            "n_rv_confirmed_all": int(len(cs_all)),
            "n_5ch_vetoed": int((~cs_all["flag_any_5ch_mult"]).sum()),
            "n_6ch_degrouped_100kAU": int(len(c6)),
            "n_6ch_degrouped_250kAU": int(len(c6_250)),
            "n_strict_uniform_G14p5_6ch_100kAU": int(len(c6_unif)),
            "n_disjoint_env_channel2": int(env_disj["n_disjoint_env_systems"]),
            "n_excluded_overlap_tuples": int(env_disj["n_excluded_overlap"]),
            "n_total_15bin_disjoint_systems": int(len(c6) + env_disj["n_disjoint_env_systems"]),
        },
        "endpoint_tests": endpoint_tests(c6),
        "rv_shuffle_pre_veto": shuffle,
        "distribution_covariance":cov_5_c6.tolist(),
        "distribution_observed":obs_5_c6.tolist(),
        "height_invariant":common_profile(obs_2d12,cov_2d12),
        "field_stars": int(cs_all.field_stars.iloc[0]),
        "field_pixels": int(cs_all.field_pixels.iloc[0]),
        "environment": env_disj,
        "surface_covariance": cov_2d12.tolist(),
        "wide_degrouping_census": degroup_census,
        "degroup_boost_battery": degroup_boost_battery,
        "tail_immune_core_estimators_6ch": core_estimators,
        "vertical_z_discriminator_6ch": z_discriminator,
        "out_of_sample_quadrature_calibration": {
            "u_kin_fixed_paper0_13": U_KIN_FLOOR,
            "u_rho_cv_mean": u_rho_oos,
            "implied_u_eff_z0": float(np.sqrt(U_KIN_FLOOR ** 2 + u_rho_oos ** 2)),
            "implied_u_eff_47pc": u_eff_midplane_oos,
            "split_hemisphere_2fold_xval": cv_hemi,
            "hemisphere_k0_oos_xval": hemisphere_oos,
        },
        "surface_2d_12cell_metadata": meta_2d12,
        "surface_2d_predictions": pred_2d_by_model,
        "joint_15bin_and_9bin_models": models_15bin,
        "boufourou_2026_evasion_forensics": {
            "observed_5stat_6ch": {
                "median": float(obs_5_c6[0]), "q80": float(obs_5_c6[1]),
                "q90": float(obs_5_c6[2]), "q95": float(obs_5_c6[3]), "rms": float(obs_5_c6[4]),
            },
            "min_chi2_5stat_across_20_cells": min_evasion_cell,
            "max_huber_ratio_across_20_cells": max_evasion_huber,
            "grid_20_cells": evasion_grid,
        },
    }
    if not (cs_all.has_neighbor_100kAU <= cs_all.has_neighbor_250kAU).all():
        raise ValueError("Neighbour radii must be nested")
    cols = ["dr3_source_id1","dr3_source_id2","sep_AU","dist_pc","abs_z_pc","mass_total_flame_any",
            "vt_any","sig_any","g_N_any","flag_any_5ch_mult","has_neighbor_100kAU","has_neighbor_250kAU"]
    cs_all[cols].to_csv(PROJECT_ROOT / "results/outputs/step_038_endpoints.csv", index=False)
    out_json = PROJECT_ROOT / "results" / "outputs" / "step_038_decisive_tep_validation_summary.json"
    out_json.write_text(json.dumps(summary, indent=2, allow_nan=False), encoding="utf-8")
    print_status(f"Saved Step 038 summary -> {out_json}", "SUCCESS")

    # Render publication-grade 2x2 figure matching CORPUS_PALETTE
    set_pub_style(scale=1.0, dpi=300)
    P = CORPUS_PALETTE
    fig, axes = plt.subplots(2, 2, figsize=(13.2, 9.8), dpi=300)

    # (a) 6-channel wide-radius degrouping & tail-immune core estimator battery
    ax = axes[0, 0]
    style_axes(ax, grid_axis="x")
    items_a = [
        ("6-Ch Degrouped (<100 kAU)", degroup_boost_battery["veto_6ch_degrouped_100kAU"]),
        ("6-Ch Neighbour (<250 kAU)", degroup_boost_battery["veto_6ch_degrouped_250kAU_jacobi"]),
        ("Five internal vetoes", degroup_boost_battery["veto_5ch_internal_66m"]),
        ("Huber M-Estimator Core", core_estimators["huber_m_estimator"]),
        ("Interquartile Mean (25-75%)", core_estimators["interquartile_mean_25_75"]),
        ("Low-$\\tilde{v}$ Core ($\\tilde{v} < 1.25$)", degroup_boost_battery["bound_core_lt1p25_6ch_100kAU"]),
    ]
    ya = np.arange(len(items_a))
    ra_v = [it[1]["ratio"] for it in items_a]
    elo_a = [it[1]["ratio"] - it[1]["ci95"][0] for it in items_a]
    ehi_a = [it[1]["ci95"][1] - it[1]["ratio"] for it in items_a]
    ax.axvline(1.0, color=P["slate"], ls="--", lw=1.2, label="Equal RMS (1.00)")
    ax.axvspan(
        min(r["pred_huber_ratio"] for r in evasion_grid),
        max(r["pred_huber_ratio"] for r in evasion_grid),
        color=P["taupe"], alpha=0.22, label="20-model Triple+Ecc Huber envelope"
    )
    ax.errorbar(ra_v, ya, xerr=[elo_a, ehi_a], fmt="o", color=P["navy"], ecolor=P["blue"], capsize=4, lw=1.8, ms=6.5)
    for i, (_, st_d) in enumerate(items_a):
        ax.text(st_d["ci95"][1] + 0.007, i, f"{st_d['ratio']:.3f}", va="center", fontsize=8.5, color=P["navy"])
    ax.set_yticks(ya)
    ax.set_yticklabels([it[0] for it in items_a], fontsize=8.8)
    ax.set_ylim(len(items_a) + 0.65, -0.55)
    ax.set_xlim(.90,max(1.33,max(v["ci95"][1] for _,v in items_a)+.08))
    ax.set_xlabel(r"Outer ($\geq 10$ kAU) / Inner ($<1$ kAU) Ratio")
    ax.set_title("(a) 6-Channel 100–250 kAU Degrouping & Robust Core")
    ax.legend(loc="lower right", frameon=True, fontsize=8)

    # (b) 2D (g_N x |Z|) 12-cell surface: all three |Z| strata (<80 pc, 80-160 pc, >=160 pc)
    ax = axes[0, 1]
    style_axes(ax, grid_axis="both")
    gn_lo_x = [meta_2d12[i]["gn_median"] for i in range(0, 4)]
    gn_md_x = [meta_2d12[i]["gn_median"] for i in range(4, 8)]
    gn_hi_x = [meta_2d12[i]["gn_median"] for i in range(8, 12)]
    obs_lo_y = [meta_2d12[i]["obs_norm_ratio"] for i in range(0, 4)]
    obs_md_y = [meta_2d12[i]["obs_norm_ratio"] for i in range(4, 8)]
    obs_hi_y = [meta_2d12[i]["obs_norm_ratio"] for i in range(8, 12)]
    err_lo_y = [meta_2d12[i]["err"] for i in range(0, 4)]
    err_md_y = [meta_2d12[i]["err"] for i in range(4, 8)]
    err_hi_y = [meta_2d12[i]["err"] for i in range(8, 12)]

    ax.errorbar(gn_lo_x, obs_lo_y, yerr=err_lo_y, fmt="o", color=P["blue"], capsize=3.2, lw=1.5, ms=5.8, label=r"DR4 $|Z|<80$ pc")
    ax.errorbar(gn_md_x, obs_md_y, yerr=err_md_y, fmt="^", color=P["teal"], capsize=3.2, lw=1.5, ms=5.8, label=r"DR4 $80\leq|Z|<160$ pc")
    ax.errorbar(gn_hi_x, obs_hi_y, yerr=err_hi_y, fmt="s", color=P["crimson"], capsize=3.2, lw=1.5, ms=5.8, label=r"DR4 $|Z|\geq 160$ pc")
    p_tep = pred_2d_by_model["tep_3d_quadrature_oos"]
    p_rar = pred_2d_by_model["mond_efe_rar"]
    ax.plot(gn_lo_x, p_tep[0:4], "--", color=P["blue"], lw=1.6, label=r"Quadrature TEP ($|Z|<80$ pc)")
    ax.plot(gn_md_x, p_tep[4:8], "-.", color=P["teal"], lw=1.7, label=r"Quadrature TEP (80–160 pc)")
    ax.plot(gn_hi_x, p_tep[8:12], "-", color=P["crimson"], lw=2.0, label=r"Quadrature TEP ($|Z|\geq 160$ pc)")
    ax.plot(gn_hi_x, p_rar[8:12], ":", color=P["slate"], lw=1.9, label=r"MOND+EFE RAR ($|Z|\geq 160$ pc)")
    ax.axhline(1.0, color=P["slate"], ls="--", lw=1.0, alpha=0.6)
    ax.set_xscale("log")
    ax.invert_xaxis()
    ax.set_ylim(min(.92, np.min(obs_2d12-err_2d12)-.03),max(1.37,np.max(obs_2d12+err_2d12)+.04))
    ax.set_xlabel(r"Internal Newtonian Acceleration $g_N = GM_{\rm FLAME}/s^2$ ($\mathrm{m\,s^{-2}}$)")
    ax.set_ylabel(r"Stratum-Normalized $\tilde{v}_{\rm rms} / \tilde{v}_{\rm rms}(g_N \geq 10^{-8.5})$")
    ax.set_title(r"(b) Joint 12-Cell $(g_N \times |Z|)$ Surface ($N=" + f"{len(c6):,}" + r"$ Degrouped)")
    ax.legend(loc="upper left", frameon=True, fontsize=7.0, ncol=2)

    # (c) Caliper-matched & equal-distance vertical |Z| contrasts (TEP vs MOND+EFE)
    ax = axes[1, 0]
    style_axes(ax, grid_axis="x")
    z_items = [
        ("180–450 pc Outer ($\\geq 10$ kAU)\n6-Ch RVS-Spec", z_discriminator["eqdist_180_450_outer10k_6ch_rvs_spec"]),
        ("200–450 pc Outer ($\\geq 10$ kAU)\n6-Ch RVS-Spec", z_discriminator["eqdist_200_450_outer10k_6ch_rvs_spec"]),
        ("150–550 pc 1:1 Caliper\nAll-$\\tilde{v}$ Huber", z_discriminator["caliper_1to1_outer10k_allvt_huber_rvs"]),
        ("150–550 pc 1:1 Caliper\nLow-$\\tilde{v}$ Core", z_discriminator["caliper_1to1_outer10k_boundcore_dust_immune"]),
    ]
    z_items = [(label+f" ({v['n_low']}/{v['n_high']})",v) for label,v in z_items]
    yz = np.arange(len(z_items))
    dz_v = [it[1]["diff"] for it in z_items]
    dz_e = [it[1]["se"] for it in z_items]
    ax.axvline(0.0, color=P["slate"], ls="--", lw=1.2, label="Zero contrast")

    ax.errorbar(dz_v, yz, xerr=dz_e, fmt="s", color=P["navy"], ecolor=P["teal"], capsize=4, lw=1.8, ms=6.5)
    for i, (_, zd) in enumerate(z_items):
        ax.text(
            zd["diff"] + zd["se"] + 0.006, i,
            f"{zd['diff']:+.3f} ± {zd['se']:.3f}",
            va="center", fontsize=8.3, color=P["navy"]
        )
    ax.set_yticks(yz)
    ax.set_yticklabels([it[0] for it in z_items], fontsize=8.5)
    ax.set_ylim(len(z_items) + 0.55, -0.55)
    ax.set_xlim(min(-.06,min(np.array(dz_v)-dz_e)-.02),max(.28,max(np.array(dz_v)+dz_e)+.14))
    ax.set_xlabel(r"High-$|Z|$ ($>150$ pc) minus Midplane ($<100$ pc) $\Delta\tilde{v}_{\rm rms}$")
    ax.set_title(r"(c) 6-Channel Degrouped & 1:1 Caliper-Matched $|Z|$ Tests")
    ax.legend(loc="lower right", frameon=True, fontsize=8)

    # (d) 9-Bin & 15-Bin Strictly Disjoint Delta-chi2 Model Comparison (k=1 honest counting!)
    ax = axes[1, 1]
    style_axes(ax, grid_axis="x")
    m_order = [
        ("tep_3d_quadrature_oos", "Quadrature TEP ($u_{\\rm kin}+u_\\rho$, $k=1$)"),
        ("tep_3d_galactic_p50", "3D-Galactic TEP (DR3 $p=1/2$, $k=1$)"),
        ("tep_constant_u0_0p35", "Constant-$u_0$ TEP (no $|Z|$, $k=1$)"),
        ("newton_triples_20pct", "Newton + 20% filtered triples"),
        ("mond_efe_simple", "MOND + EFE (Simple)"),
        ("tep_3d_galactic_p67", "Density TEP (p = 2/3)"),
        ("mond_efe_rar", "MOND + EFE (McGaugh RAR, $k=0$)"),
        ("mond_efe_standard", "MOND + EFE (Standard $\\nu$, $k=0$)"),
        ("newton_thermal", "Newtonian Gravity (Thermal, $k=0$)"),
    ]
    ym = np.arange(len(m_order))
    daic_9 = [models_15bin[k]["delta_chi2_9bin"] for k, _ in m_order]
    daic_15 = [models_15bin[k]["delta_chi2_15bin"] for k, _ in m_order]
    h_bar = 0.34
    ax.barh(ym - h_bar / 2, daic_9, color=P["crimson"], height=h_bar, alpha=0.92, label=r"9-Bin Disjoint ($6\,g_N + 3\,\mathrm{Env}$)")
    ax.barh(ym + h_bar / 2, daic_15, color=P["blue"], height=h_bar, alpha=0.88, label=r"15-Bin 2D ($12\,g_N\times|Z| + 3\,\mathrm{Env}$)")
    for i, (mk, _) in enumerate(m_order):
        mv = models_15bin[mk]
        xmax_i = max(mv["delta_chi2_9bin"], mv["delta_chi2_15bin"])
        ax.text(
            xmax_i + 0.9, i,
            f"9b:{mv['delta_chi2_9bin']:+.1f} | 15b:{mv['delta_chi2_15bin']:+.1f}",
            va="center", fontsize=7.9, color=P["navy"]
        )
    ax.set_yticks(ym)
    ax.set_yticklabels([lbl for _, lbl in m_order], fontsize=8.4)
    ax.invert_yaxis()
    ax.set_xlim(0, max(max(daic_9), max(daic_15)) * 1.42)
    ax.set_xlabel(r"$\Delta\chi^2$ from grid minimum")
    ax.set_title(f"(d) Disjoint model comparisons ($N={len(c6)+env_disj['n_disjoint_env_systems']:,}$)")
    ax.legend(loc="upper right", frameon=True, fontsize=7.8)

    plt.tight_layout(pad=1.3, w_pad=2.2, h_pad=1.8)
    fig_out = PROJECT_ROOT / "results" / "figures" / "step_038_decisive_degrouping_2d_and_forensics.png"
    fig.savefig(fig_out, dpi=300, bbox_inches="tight", pad_inches=0.18)
    plt.close(fig)
    print_status(f"Saved Step 038 figure -> {fig_out}", "SUCCESS")


if __name__ == "__main__":
    log_dir = PROJECT_ROOT / "logs"
    log_dir.mkdir(parents=True, exist_ok=True)
    logger = TEPLogger("step_038", str(log_dir / "step_038_decisive_tep_validation.log"))
    set_step_logger(logger)
    run_step_038()
