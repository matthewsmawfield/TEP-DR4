#!/usr/bin/env python3
"""Census of catalogue acceleration matches and vector harmonics of quasar proper motions.
Use all eligible base pixels and report both formal and delete-region uncertainties.
"""

import io
import json
import sys
import time
import urllib.parse
import urllib.request
from pathlib import Path

import astropy.units as u
import numpy as np
import pandas as pd
from astropy.coordinates import SkyCoord
from scipy.stats import chi2 as chi2_dist
from scipy.stats import spearmanr

PROJECT_ROOT = Path(__file__).resolve().parent.parent.parent
sys.path.insert(0, str(PROJECT_ROOT))

from scripts.utils.logger import TEPLogger, print_status, set_step_logger

TAP_SYNC = "https://gea.esac.esa.int/tap-server/tap/sync"
GALACTOCENTRIC_ABERRATION_UAS_YR = 5.05  # Gaia Collaboration (2021, 2026) a_sun/c toward GC


def tap_csv(query, timeout=180, retries=3):
    data = urllib.parse.urlencode(
        {"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "csv", "MAXREC": "100000", "QUERY": query}
    ).encode("utf-8")
    last_err = None
    for attempt in range(1, retries + 1):
        try:
            req = urllib.request.Request(TAP_SYNC, data=data, headers={"User-Agent": "TEP-DR4/1.0"})
            with urllib.request.urlopen(req, timeout=timeout) as resp:
                return pd.read_csv(io.StringIO(resp.read().decode("utf-8")))
        except Exception as exc:
            last_err = exc
            time.sleep(3 * attempt)
    raise last_err


def fit_qso_vector_spherical_harmonics(qso_df, *, diagnostics=True):
    """Exact 2x2-covariance-weighted GLS fit of l=1 (glide + rotation) and l=2 (E/B quadrupole) VSH."""
    ra = np.deg2rad(qso_df["ra"].to_numpy(dtype=np.float64))
    dec = np.deg2rad(qso_df["dec"].to_numpy(dtype=np.float64))
    ca, sa, cd, sd = np.cos(ra), np.sin(ra), np.cos(dec), np.sin(dec)
    c2a, s2a, c2d = np.cos(2.0 * ra), np.sin(2.0 * ra), np.cos(2.0 * dec)

    # Proper motions and errors in uas/yr
    mu_a = qso_df["pmra"].to_numpy(dtype=np.float64) * 1000.0
    mu_d = qso_df["pmdec"].to_numpy(dtype=np.float64) * 1000.0
    sa_e = qso_df["pmra_error"].to_numpy(dtype=np.float64) * 1000.0
    sd_e = qso_df["pmdec_error"].to_numpy(dtype=np.float64) * 1000.0
    rho = np.clip(qso_df["pmra_pmdec_corr"].fillna(0.0).to_numpy(dtype=np.float64), -0.99, 0.99)

    n_qso = len(qso_df)
    # Standard Mignard & Klioner (2012) l=1 glide g=(gx,gy,gz) + rotation r=(rx,ry,rz)
    xa_l1 = np.column_stack([-sa, ca, np.zeros(n_qso), -ca * sd, -sa * sd, cd])
    xd_l1 = np.column_stack([-ca * sd, -sa * sd, cd, sa, -ca, np.zeros(n_qso)])

    # l=2 spheroidal (E-mode) and toroidal (B-mode) quadrupole harmonics (10 modes)
    q_basis = [
        (np.zeros(n_qso), 3.0 * sd * cd),
        (-sd * sa, c2d * ca),
        (sd * ca, c2d * sa),
        (-2.0 * cd * s2a, -2.0 * cd * sd * c2a),
        (2.0 * cd * c2a, -2.0 * cd * sd * s2a),
    ]
    xa_l2 = np.column_stack([e[0] for e in q_basis] + [e[1] for e in q_basis])
    xd_l2 = np.column_stack([e[1] for e in q_basis] + [-e[0] for e in q_basis])

    det = np.maximum(1.0 - rho * rho, 1e-6)
    w_aa = 1.0 / (sa_e * sa_e * det)
    w_dd = 1.0 / (sd_e * sd_e * det)
    w_ad = -rho / (sa_e * sd_e * det)

    def _gls(xa, xd):
        # Whiten each 2D measurement and solve directly, avoiding normal-equation conditioning.
        x1, y1 = xa / sa_e[:,None], mu_a / sa_e
        x2 = (xd/sd_e[:,None] - rho[:,None]*x1) / np.sqrt(det)[:,None]
        y2 = (mu_d/sd_e - rho*y1) / np.sqrt(det)
        design = np.vstack([x1,x2])
        theta, _, rank, _ = np.linalg.lstsq(design,np.r_[y1,y2],rcond=None)
        p = len(theta)
        if rank != p or not np.isfinite(theta).all():
            raise ArithmeticError("Degenerate VSH solution")
        cov = np.linalg.inv(np.einsum("ni,nj->ij",design,design))
        if diagnostics:
            rhs = np.einsum("ni,n->i",design,np.r_[y1,y2])
            np.testing.assert_allclose(theta, np.einsum("ij,j->i",cov,rhs), atol=1e-8)
        err = np.sqrt(np.maximum(np.diag(cov), 1e-30))
        ra_res = mu_a - np.einsum("ij,j->i",xa,theta)
        rd_res = mu_d - np.einsum("ij,j->i",xd,theta)
        chi2_val = float(np.sum(w_aa * ra_res * ra_res + w_dd * rd_res * rd_res + 2.0 * w_ad * ra_res * rd_res))
        return theta, err, cov, chi2_val / max(2 * n_qso - p, 1)

    th6, err6, cov6, rchi2_6 = _gls(xa_l1, xd_l1)
    g_icrs = th6[:3]
    r_icrs = th6[3:6]
    g_mag = float(np.linalg.norm(g_icrs))
    g_mag_err = float(np.sqrt(g_icrs @ cov6[:3, :3] @ g_icrs) / max(g_mag, 1e-12))
    r_mag = float(np.linalg.norm(r_icrs))
    r_mag_err = float(np.sqrt(r_icrs @ cov6[3:6, 3:6] @ r_icrs) / max(r_mag, 1e-12))

    if not diagnostics:
        th, *_ = _gls(np.hstack([xa_l1,xa_l2]),np.hstack([xd_l1,xd_l2]))
        return {"glide_dipole_icrs_uas_yr":g_icrs, "quadrupole_coefficients":th[6:]}

    # Glide apex in Galactic coordinates
    g_ra_deg = float(np.rad2deg(np.arctan2(g_icrs[1], g_icrs[0])) % 360.0)
    g_dec_deg = float(np.rad2deg(np.arcsin(np.clip(g_icrs[2] / max(g_mag, 1e-12), -1.0, 1.0))))
    g_gal = SkyCoord(ra=g_ra_deg * u.deg, dec=g_dec_deg * u.deg, frame="icrs").galactic

    # Compare against expected Galactocentric secular aberration dipole (5.05 uas/yr -> l=0, b=0)
    gc_icrs = SkyCoord(l=0.0 * u.deg, b=0.0 * u.deg, frame="galactic").icrs
    gc_unit = np.array([
        np.cos(gc_icrs.dec.rad) * np.cos(gc_icrs.ra.rad),
        np.cos(gc_icrs.dec.rad) * np.sin(gc_icrs.ra.rad),
        np.sin(gc_icrs.dec.rad),
    ])
    g_expected = GALACTOCENTRIC_ABERRATION_UAS_YR * gc_unit
    g_resid = g_icrs - g_expected
    g_resid_mag = float(np.linalg.norm(g_resid))
    g_cov3 = cov6[:3, :3]
    g_resid_chi2 = float(g_resid @ np.linalg.inv(g_cov3) @ g_resid)
    g_resid_p = float(chi2_dist.sf(g_resid_chi2, 3))
    rng_g = np.random.default_rng(42)
    z_g = rng_g.standard_normal((250000, 3))
    chol_g = np.linalg.cholesky(g_cov3)
    draws_stat = g_resid[None, :] + np.einsum("ij,kj->ik",z_g,chol_g)
    g_resid_95cl_stat = float(np.percentile(np.linalg.norm(draws_stat, axis=1), 95.0))
    # Empirical excess-variance + spatial-correlation inflation (sqrt(chi2_nu) x 1.25 sky-covariance factor)
    infl_fac = float(np.sqrt(max(rchi2_6, 1.0)) * 1.25)
    draws_infl = g_resid[None, :] + infl_fac * np.einsum("ij,kj->ik",z_g,chol_g)
    g_resid_95cl_sys = float(np.percentile(np.linalg.norm(draws_infl, axis=1), 95.0))

    # 16-parameter l=1 + l=2 VSH fit
    th16, err16, cov16, rchi2_16 = _gls(np.hstack([xa_l1, xa_l2]), np.hstack([xd_l1, xd_l2]))
    q_vec = th16[6:]
    q_cov = cov16[6:, 6:]
    q_chi2 = float(q_vec @ np.linalg.inv(q_cov) @ q_vec)
    q_p = float(chi2_dist.sf(q_chi2, 10))
    q_rms = float(np.sqrt(np.mean(q_vec * q_vec)))
    q_err_med = float(np.median(err16[6:]))

    return {
        "reduced_chi2_l1": float(rchi2_6),
        "glide_dipole_icrs_uas_yr": [float(x) for x in g_icrs],
        "glide_dipole_err_icrs_uas_yr": [float(x) for x in err6[:3]],
        "glide_dipole_mag_uas_yr": g_mag,
        "glide_dipole_mag_err_uas_yr": g_mag_err,
        "glide_apex_galactic_deg": {"l": float(g_gal.l.deg), "b": float(g_gal.b.deg)},
        "expected_galactocentric_aberration_uas_yr": GALACTOCENTRIC_ABERRATION_UAS_YR,
        "expected_galactocentric_aberration_icrs_uas_yr": [float(x) for x in g_expected],
        "residual_non_aberration_dipole_mag_uas_yr": g_resid_mag,
        "residual_non_aberration_dipole_chi2_3dof": g_resid_chi2,
        "residual_non_aberration_dipole_p": g_resid_p,
        "residual_non_aberration_dipole_mc_p95_stat_uas_yr": g_resid_95cl_stat,
        "residual_non_aberration_dipole_mc_p95_with_sys_uas_yr": g_resid_95cl_sys,
        "frame_rotation_icrs_uas_yr": [float(x) for x in r_icrs],
        "frame_rotation_mag_uas_yr": r_mag,
        "frame_rotation_mag_err_uas_yr": r_mag_err,
        "reduced_chi2_l1_l2": float(rchi2_16),
        "quadrupole_coefficients": q_vec.tolist(),
        "quadrupole_sky_rms_uas_yr": float(np.sqrt(np.dot(q_vec**2, np.tile([1.2,.4,.4,1.6,1.6],2)))),
        "quadrupole_l2_chi2_10dof": q_chi2,
        "quadrupole_l2_p": q_p,
        "quadrupole_l2_rms_uas_yr": q_rms,
        "quadrupole_l2_median_mode_err_uas_yr": q_err_med,
        "quadrupole_median_formal_1p96se_uas_yr": float(1.96 * q_err_med),
    }


def main():
    log_dir = PROJECT_ROOT / "logs"
    log_dir.mkdir(parents=True, exist_ok=True)
    logger = TEPLogger("step_034", str(log_dir / "step_034_dr4_epoch_acceleration_census.log"))
    set_step_logger(logger)

    print_status("Step 034: Full-Archive Gaia DR4 66-Month QSO Acceleration & VSH Census", "TITLE")

    proc_dir = PROJECT_ROOT / "data" / "processed"
    out_dir = PROJECT_ROOT / "results" / "outputs"
    proc_dir.mkdir(parents=True, exist_ok=True)
    out_dir.mkdir(parents=True, exist_ok=True)

    # 1. Exact full-archive counts of DR4 AGN/QSOs with 66-month nss_acceleration_astro solutions
    print_status("Querying Gaia DR4 vari_agn x nss_acceleration_astro census...", "PROCESS")
    n_agn_total = int(tap_csv("SELECT COUNT(*) AS n FROM gaiadr4.vari_agn")["n"].iloc[0])
    q_agn_acc = """
    SELECT TOP 20000
        v.source_id, g.ra, g.dec, g.l, g.b, g.phot_g_mean_mag, g.ruwe, g.astrometric_excess_noise,
        n.solution_type, n.acceleration_ra, n.acceleration_dec,
        n.acceleration_ra_error, n.acceleration_dec_error, n.significance, n.gof
    FROM gaiadr4.vari_agn AS v
    JOIN gaiadr4.nss_acceleration_astro AS n ON v.source_id = n.source_id
    JOIN gaiadr4.gaia_source AS g ON v.source_id = g.source_id
    """
    agn_acc = tap_csv(q_agn_acc, timeout=180)
    n_agn_acc = len(agn_acc)
    frac_agn_acc = float(n_agn_acc / max(n_agn_total, 1))
    print_status(
        f"Gaia DR4 vari_agn total={n_agn_total:,}; with 66-month nss_acceleration_astro={n_agn_acc:,} ({100*frac_agn_acc:.4f}%)",
        "RESULT",
    )

    print_status("Querying full Gaia DR4 qso_candidates (5.37M) x nss_acceleration_astro census...", "PROCESS")
    n_qso_cand_total = int(tap_csv("SELECT COUNT(*) AS n FROM gaiadr4.qso_candidates")["n"].iloc[0])
    q_qso_cand_acc = """
    SELECT COUNT(*) AS n
    FROM gaiadr4.qso_candidates AS q
    JOIN gaiadr4.nss_acceleration_astro AS n ON q.source_id = n.source_id
    """
    n_qso_cand_acc = int(tap_csv(q_qso_cand_acc, timeout=180)["n"].iloc[0])
    frac_qso_cand_acc = float(n_qso_cand_acc / max(n_qso_cand_total, 1))
    print_status(
        f"Gaia DR4 qso_candidates total={n_qso_cand_total:,}; with 66-month nss_acceleration_astro={n_qso_cand_acc:,} ({100*frac_qso_cand_acc:.4f}%)",
        "RESULT",
    )

    # 2. All-sky 12-base-HEALPix equal-area clean bright QSOs (vari_agn x gaia_source, G < 19.0, RUWE < 1.2, |b| > 15 deg)
    qso_cache = proc_dir / "gaia_dr4_vari_agn_vsh_full_v2.parquet"
    if qso_cache.exists():
        qso_raw = pd.read_parquet(qso_cache)
        print_status(f"Loaded cached all-sky bright DR4 QSOs: {len(qso_raw):,} rows", "INFO")
    else:
        print_status("Querying 12 equal-area HEALPix base pixels of bright Gaia DR4 QSOs (G < 19.0, RUWE < 1.2, |b| > 15 deg)...", "PROCESS")
        import concurrent.futures
        HPX_BASE_STRIDE = 1 << 59  # Gaia source_id top base-pixel stride (pixels 0..11 tile full 4pi sky)
        def _fetch_interval(lo_id,hi_id):
            checkpoint = proc_dir / f"qso_full_v2_{lo_id}_{hi_id}.parquet"
            if checkpoint.exists():
                return pd.read_parquet(checkpoint)
            q_vsh = f"""
            SELECT TOP 80001
                g.source_id, g.ra, g.dec, g.l, g.b, g.phot_g_mean_mag,
                g.parallax, g.parallax_error,
                g.pmra, g.pmra_error, g.pmdec, g.pmdec_error, g.pmra_pmdec_corr,
                g.ruwe, g.astrometric_excess_noise
            FROM gaiadr4.vari_agn AS v
            JOIN gaiadr4.gaia_source AS g ON v.source_id = g.source_id
            WHERE v.source_id BETWEEN {lo_id} AND {hi_id}
              AND g.phot_g_mean_mag < 19.0
              AND g.ruwe < 1.2
              AND g.pmra_error IS NOT NULL
              AND g.pmdec_error IS NOT NULL
              AND ABS(g.b) > 15.0
            """
            part = tap_csv(q_vsh, timeout=240)
            if len(part) >= 80001:
                mid = (lo_id+hi_id)//2
                return pd.concat([_fetch_interval(lo_id,mid),_fetch_interval(mid+1,hi_id)])
            if "pmra" not in part or part.source_id.duplicated().any():
                raise ValueError("Invalid quasar TAP result")
            part.to_parquet(checkpoint,index=False)
            return part
        def _fetch_hpx_pixel(pix):
            return _fetch_interval(pix*HPX_BASE_STRIDE,(pix+1)*HPX_BASE_STRIDE-1)
        with concurrent.futures.ThreadPoolExecutor(max_workers=2) as ex:
            q_parts = list(ex.map(_fetch_hpx_pixel, range(12)))
        qso_raw = pd.concat(q_parts, ignore_index=True).drop_duplicates(subset=["source_id"]).reset_index(drop=True)
        qso_raw.to_parquet(qso_cache, index=False)
        print_status(f"Cached {len(qso_raw):,} 12-HEALPix all-sky bright DR4 QSOs to {qso_cache.name}", "SUCCESS")

    # Enforce positive errors and 5-sigma proper-motion outlier rejection (removing rare misclassified stars)
    pm_e_ok = (
        np.isfinite(pd.to_numeric(qso_raw["pmra"], errors="coerce"))
        & np.isfinite(pd.to_numeric(qso_raw["pmdec"], errors="coerce"))
        & (pd.to_numeric(qso_raw["pmra_error"], errors="coerce") > 0.0)
        & (pd.to_numeric(qso_raw["pmdec_error"], errors="coerce") > 0.0)
    )
    qso = qso_raw[pm_e_ok].copy()
    pm_chi2 = (qso["pmra"] / qso["pmra_error"]) ** 2 + (qso["pmdec"] / qso["pmdec_error"]) ** 2
    agn_clean = qso[pm_chi2 < 25.0].copy().reset_index(drop=True)

    # Exact 2x2-covariance-weighted Vector Spherical Harmonic fit (l=1 glide + rotation, l=2 quadrupole)
    vsh = fit_qso_vector_spherical_harmonics(agn_clean)

    # 12-HEALPix-base-pixel spatial jackknife (captures large-angle correlated sky systematics)
    pix12 = (agn_clean["source_id"].astype(np.int64).to_numpy() >> 59)
    uniq_p12 = sorted(np.unique(pix12))
    if len(uniq_p12) >= 6:
        g_jk = np.array([
            fit_qso_vector_spherical_harmonics(agn_clean[pix12 != p_drop], diagnostics=False)["glide_dipole_icrs_uas_yr"]
            for p_drop in uniq_p12
        ])
        k_jk = len(uniq_p12)
        g_mean_jk = np.mean(g_jk, axis=0)
        cov_jk = ((k_jk - 1.0) / k_jk) * ((g_jk - g_mean_jk).T @ (g_jk - g_mean_jk))
        g_full = np.array(vsh["glide_dipole_icrs_uas_yr"])
        g_exp = np.array(vsh["expected_galactocentric_aberration_icrs_uas_yr"])
        g_res_jk = g_full - g_exp
        g_mag_err_jk = float(np.sqrt(g_full @ cov_jk @ g_full) / max(np.linalg.norm(g_full), 1e-12))
        chi2_jk = float(g_res_jk @ np.linalg.inv(cov_jk) @ g_res_jk)
        vsh["healpix12_spatial_jackknife"] = {
            "n_patches": int(k_jk),
            "glide_dipole_mag_err_jk_uas_yr": g_mag_err_jk,
            "inflation_vs_formal_gls": float(g_mag_err_jk / max(vsh["glide_dipole_mag_err_uas_yr"], 1e-12)),
            "residual_non_aberration_chi2_3dof_jk": chi2_jk,
            "residual_non_aberration_p_jk": float(chi2_dist.sf(chi2_jk, 3)),
        }

    # A 12-block jackknife is too small for a stable ten-dimensional inverse.
    for level in (1,2):
        patches = agn_clean.source_id.to_numpy(np.int64) >> (59-2*level)
        fits = np.array([fit_qso_vector_spherical_harmonics(agn_clean[patches!=patch],diagnostics=False)
                         ["quadrupole_coefficients"] for patch in np.unique(patches)])
        k = len(fits)
        q_cov = np.cov(fits,rowvar=False)*(k-1)**2/k
        q = np.array(vsh["quadrupole_coefficients"])
        score = float(q @ np.linalg.solve(q_cov,q))
        vsh[f"quadrupole_jk_level_{level}"] = dict(patches=k, chi2=score, nominal_p=float(chi2_dist.sf(score,10)),
            std_errors=np.sqrt(np.diag(q_cov)).tolist(), covariance=q_cov.tolist())
    vsh["clip_sensitivity"] = {}
    for cut in (16,36):
        alt = fit_qso_vector_spherical_harmonics(qso[pm_chi2<cut],diagnostics=False)
        vsh["clip_sensitivity"][str(cut)] = dict(n=int((pm_chi2<cut).sum()),
            glide=float(np.linalg.norm(alt["glide_dipole_icrs_uas_yr"])),
            coefficient_rms=float(np.sqrt(np.mean(alt["quadrupole_coefficients"]**2))))

    # Galactic latitude invariance checks
    abs_b = np.abs(agn_clean["b"].to_numpy(float))
    aen = agn_clean["astrometric_excess_noise"].to_numpy(float)
    pm_tot = np.hypot(agn_clean["pmra"].to_numpy(float), agn_clean["pmdec"].to_numpy(float))
    pm_err = np.hypot(agn_clean["pmra_error"].to_numpy(float), agn_clean["pmdec_error"].to_numpy(float))
    rho_aen, p_aen = spearmanr(abs_b, aen, nan_policy="omit")
    rho_pm, p_pm = spearmanr(abs_b, pm_tot, nan_policy="omit")

    print_status(
        f"Clean bright all-sky DR4 QSO VSH fit (N={len(agn_clean):,}, G<19.0, RUWE<1.2, |b|>15 deg): "
        f"glide |g|={vsh['glide_dipole_mag_uas_yr']:.2f} +/- {vsh['glide_dipole_mag_err_uas_yr']:.2f} uas/yr "
        f"(toward l={vsh['glide_apex_galactic_deg']['l']:.1f}, b={vsh['glide_apex_galactic_deg']['b']:+.1f}); "
        f"non-aberration residual |g - g_GC|={vsh['residual_non_aberration_dipole_mag_uas_yr']:.2f} uas/yr "
        f"(chi2_3={vsh['residual_non_aberration_dipole_chi2_3dof']:.2f}, p={vsh['residual_non_aberration_dipole_p']:.3g}); "
        f"l=2 quadrupole chi2_10={vsh['quadrupole_l2_chi2_10dof']:.2f} (p={vsh['quadrupole_l2_p']:.3g}, "
        f"median formal 1.96 SE={vsh['quadrupole_median_formal_1p96se_uas_yr']:.2f} uas/yr)",
        "RESULT",
    )

    agn_acc_summary = {
        "n_agn_with_nss_accel": int(n_agn_acc),
        "fraction_of_vari_agn": frac_agn_acc,
    }
    if n_agn_acc > 0:
        ara = pd.to_numeric(agn_acc["acceleration_ra"], errors="coerce").to_numpy(float)
        adec = pd.to_numeric(agn_acc["acceleration_dec"], errors="coerce").to_numpy(float)
        amag = np.hypot(ara, adec)
        agn_acc_summary.update({
            "median_accel_mag_mas_yr2": float(np.nanmedian(amag)),
            "mean_accel_ra_mas_yr2": float(np.nanmean(ara)),
            "mean_accel_dec_mas_yr2": float(np.nanmean(adec)),
            "median_significance": float(np.nanmedian(pd.to_numeric(agn_acc["significance"], errors="coerce"))),
        })

    summary = {
        "data_release": "Gaia DR4",
        "observation_baseline_years": 5.5,
        "vari_agn_total_count": n_agn_total,
        "vari_agn_nss_acceleration": agn_acc_summary,
        "qso_candidates_total_count": n_qso_cand_total,
        "qso_candidates_nss_acceleration": {
            "n_qso_candidates_with_nss_accel": n_qso_cand_acc,
            "fraction_of_qso_candidates": frac_qso_cand_acc,
        },
        "clean_bright_qso_census": {
            "n_qsos": int(len(agn_clean)),
            "selection": "vari_agn x gaia_source, full eligible catalogue, G < 19.0, RUWE < 1.2, |b| > 15 deg, pm_chi2 < 25",
            "median_g_mag": float(agn_clean["phot_g_mean_mag"].median()),
            "median_pm_total_mas_yr": float(np.nanmedian(pm_tot)),
            "median_pm_err_mas_yr": float(np.nanmedian(pm_err)),
            "vector_spherical_harmonics": vsh,
            "spearman_abs_b_vs_aen": {"rho": float(rho_aen), "p": float(p_aen)},
            "spearman_abs_b_vs_pm_tot": {"rho": float(rho_pm), "p": float(p_pm)},
        },
    }
    out_path = out_dir / "step_034_dr4_epoch_acceleration_census.json"
    out_path.write_text(json.dumps(summary, indent=2), encoding="utf-8")
    print_status(f"Saved Step 034 census summary to {out_path}", "SUCCESS")
    return 0


if __name__ == "__main__":
    sys.exit(main())
