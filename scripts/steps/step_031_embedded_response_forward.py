#!/usr/bin/env python3
"""
Step 031: Embedded Two-Branch Response in the RV Forward Control

This step connects the effective separation-dependent response used in step 030
to the canonical TEP two-branch embedded operator. Rather than imposing an
exponential transition by hand, the per-pair scalar response is evaluated from
the solved embedded propagator and two-centre mutual-force tables:

    y(d/r_*; u0) = (2/3) y_perp(d/r_*; u0) + (1/3) y_parallel(d/r_*; u0),
    r_{*,i} = sqrt(G m_i / g_t),
    y_b = (m2/mtot) y(r3/r_{*,2}) + (m1/mtot) y(r3/r_{*,1}),
    v_TEP = sqrt(1 + 2 y_b) v_Newton.

The response is propagated through the same full orbital, noise-covariance,
RV-confirmation, and inverse-probability-weighted selection chain as step 030.
The solar-circle ambient u0 = 0.1629 is therefore tested as a parameter-free
canonical input, while a small u0 scan measures the empirical ambient response
without altering the operator shape or mass dependence.
"""

import importlib.util
import json
import os
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy.stats import chi2 as chi2_dist

PROJECT_ROOT = Path(__file__).resolve().parent.parent.parent
sys.path.insert(0, str(PROJECT_ROOT))

from scripts.utils.logger import TEPLogger, set_step_logger, print_status
from scripts.utils.style import CORPUS_PALETTE

G_SI = 6.674e-11
M_SUN = 1.989e30
AU_M = 1.496e11
G_T = 3.4005e-10
U0_CANONICAL = 0.1629
RANDOM_SEED = 20261202
N_TEMPLATE = 500_000
N_REAL_PRIMARY = 128
N_REAL_SCAN = 64
U0_SCAN = np.array([0.10, 0.12, 0.14, U0_CANONICAL, 0.18, 0.20, 0.23, 0.26, 0.30])
STAT_NAMES = ["median", "q80", "q90", "q95", "rms_noise_corrected"]


def load_step030_module():
    path = PROJECT_ROOT / "scripts" / "steps" / "step_030_orbital_forward_control.py"
    spec = importlib.util.spec_from_file_location("step_030_orbital_forward_control", path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def finite_float(series):
    return pd.to_numeric(series, errors="coerce").to_numpy(dtype=float)


def rstar_au(mass_msun):
    return np.sqrt(G_SI * np.asarray(mass_msun) * M_SUN / G_T) / AU_M


def mk_interp(x, y):
    x = np.asarray(x, dtype=float)
    y = np.asarray(y, dtype=float)
    order = np.argsort(x)
    lx = np.log(x[order])
    ly = np.log(np.clip(y[order], 1e-30, None))
    return lambda xx: np.exp(np.interp(np.log(np.asarray(xx)), lx, ly, left=ly[0], right=ly[-1]))


def interpolate_u_stack(us, interpolators, x, u0):
    us = np.asarray(us, dtype=float)
    if u0 >= us[-1]:
        return np.clip(interpolators[us[-1]](x), 1e-30, None)
    if u0 <= us[0]:
        return np.clip(interpolators[us[0]](x), 1e-30, None)
    iu = int(np.clip(np.searchsorted(us, u0), 1, len(us) - 1))
    t = (np.log(u0) - np.log(us[iu - 1])) / (np.log(us[iu]) - np.log(us[iu - 1]))
    y0 = np.clip(interpolators[us[iu - 1]](x), 1e-30, None)
    y1 = np.clip(interpolators[us[iu]](x), 1e-30, None)
    return np.exp((1.0 - t) * np.log(y0) + t * np.log(y1))


def load_pair_stack():
    local_dir = PROJECT_ROOT / "data" / "theory"
    outdir = Path(os.environ.get("TEP_WB_ROOT", PROJECT_ROOT.parent / "TEP-WB")) / "results" / "outputs"
    tepres = PROJECT_ROOT.parent / "TEP" / "results"
    stack = {}
    for fname in [
        "020b_pair_profile_derived_u0.json",
        "020e_pair_profile_strata.json",
        "020f_pair_profile_grid.json",
    ]:
        path = local_dir / fname if (local_dir / fname).exists() else outdir / fname
        if not path.exists():
            continue
        data = json.loads(path.read_text())
        rows = data["rows"]
        if isinstance(rows, dict):
            iterable = rows.items()
        else:
            iterable = [(float(data.get("u0", 0.163)), rows)]
        for u0, rr in iterable:
            stack[float(u0)] = (
                np.asarray([r["d_over_rstar"] for r in rr], dtype=float),
                np.asarray([r.get("y_pair_direct", r["y_pair"]) for r in rr], dtype=float),
            )
    p59 = local_dir / "step_59_two_center.json" if (local_dir / "step_59_two_center.json").exists() else tepres / "step_59_two_center.json"
    if p59.exists():
        data = json.loads(p59.read_text()).get("two_branch", {})
        for u0, rr in data.items():
            u0 = float(u0)
            if u0 > 0.23 and u0 not in stack:
                stack[u0] = (
                    np.asarray([r["d_over_rstar"] for r in rr], dtype=float),
                    np.asarray([r.get("y_pair_direct", r["y_pair"]) for r in rr], dtype=float),
                )
    if len(stack) < 2:
        raise FileNotFoundError("insufficient two-centre pair response tables")
    us = np.array(sorted(stack))
    return us, {u: mk_interp(*stack[u]) for u in us}, stack


def load_perp_stack():
    local_dir = PROJECT_ROOT / "data" / "theory"
    tepres = PROJECT_ROOT.parent / "TEP" / "results"
    main_path = local_dir / "step_56_embedded_two_branch.json" if (local_dir / "step_56_embedded_two_branch.json").exists() else tepres / "step_56_embedded_two_branch.json"
    if not main_path.exists():
        raise FileNotFoundError(main_path)
    stack = {}
    main = json.loads(main_path.read_text())["two_branch"]
    low = {}
    for _, entry in list(main.items()) + list(low.items()):
        if "y_emb_perp" in entry and "s_over_rstar" in entry:
            stack[float(entry["u0"])] = (
                np.asarray(entry["s_over_rstar"], dtype=float),
                np.asarray(entry["y_emb_perp"], dtype=float),
            )
    if len(stack) < 2:
        raise FileNotFoundError("insufficient embedded perpendicular response tables")
    us = np.array(sorted(stack))
    return us, {u: mk_interp(*stack[u]) for u in us}, stack


class EmbeddedResponse:
    def __init__(self):
        self.us_pair, self.ip_pair, self.pair_stack = load_pair_stack()
        self.us_perp, self.ip_perp, self.perp_stack = load_perp_stack()

    def y_oriented(self, x, u0):
        yperp = interpolate_u_stack(self.us_perp, self.ip_perp, x, u0)
        ypair = interpolate_u_stack(self.us_pair, self.ip_pair, x, u0)
        return (2.0 / 3.0) * yperp + (1.0 / 3.0) * ypair

    @staticmethod
    def _interpolate_stack_vector(us, interpolators, x, u0):
        """Vectorised log-log interpolation in x and log-linear interpolation in u0."""
        xarr, uarr = np.broadcast_arrays(np.asarray(x, dtype=float), np.asarray(u0, dtype=float))
        us = np.asarray(us, dtype=float)
        out = np.empty_like(xarr, dtype=float)
        uclip = np.clip(uarr, us[0], us[-1])
        lo = np.clip(np.searchsorted(us, uclip) - 1, 0, len(us) - 2)
        hi = lo + 1
        for ilo in np.unique(lo):
            mask = lo == ilo
            ihi = ilo + 1
            uu = uclip[mask]
            denom = np.log(us[ihi]) - np.log(us[ilo])
            t = (np.log(uu) - np.log(us[ilo])) / denom if denom != 0.0 else np.zeros_like(uu)
            y0 = np.clip(interpolators[us[ilo]](xarr[mask]), 1e-30, None)
            y1 = np.clip(interpolators[us[ihi]](xarr[mask]), 1e-30, None)
            out[mask] = np.exp((1.0 - t) * np.log(y0) + t * np.log(y1))
        return out

    def y_oriented_vector(self, x, u0):
        yperp = self._interpolate_stack_vector(self.us_perp, self.ip_perp, x, u0)
        ypair = self._interpolate_stack_vector(self.us_pair, self.ip_pair, x, u0)
        return (2.0 / 3.0) * yperp + (1.0 / 3.0) * ypair

    def _screened_tables(self):
        # Extend each response at its own first resolved radius, before
        # interpolation in ambient shear. Historical unmodified tables remain
        # available to the legacy component calculations.
        radial = self.perp_stack.copy()
        pairs = self.pair_stack.copy()
        for u in (0.02,0.075,0.4):
            grid = json.loads((PROJECT_ROOT / "data/theory" / f"response_{u}.json").read_text())
            if grid["u"] != u or not grid["max_interior_residual"] < 1e-8:
                raise ValueError("Invalid supplemental response table")
            radial[u] = np.asarray(grid["perp"])
            pairs[u] = np.asarray(grid["pair"]).T
        def extend(xs,ys):
            fn = mk_interp(xs,ys)
            first = float(min(xs))
            return lambda x: fn(x)*np.minimum(1.,x/first)**(4./3.)
        up = np.array(sorted(radial))
        ip = {u:extend(*radial[u]) for u in up}
        def pair_fn(u,xs,ys):
            first = float(min(xs))
            fn = mk_interp(xs,ys)
            # Retain the historical perpendicular shape inside each unresolved pair node.
            j = int(np.clip(np.searchsorted(up,u),1,len(up)-1))
            a,b = up[j-1:j+1]
            t = np.log(u/a)/np.log(b/a)
            def perp(x):
                return ip[a](x)**(1-t)*ip[b](x)**t
            norm = fn(first)/perp(first)
            def lookup(x):
                value = fn(x)
                low = x < first
                if low.any():
                    value[low] = norm*perp(x[low])
                return value
            return lookup
        self._screened = up,ip,np.array(sorted(pairs)),{u:pair_fn(u,*pairs[u]) for u in pairs}

    def y_oriented_screened_vector(self, x, u0):
        """Resolved profiles with a continuous small-radius continuation."""
        if not hasattr(self,"_screened"):
            self._screened_tables()
        up,ip,uq,iq = self._screened
        if any(not np.isfinite(v).all() or np.any(np.asarray(v)<=0) for v in (x,u0)):
            raise ValueError("Radius and ambient must be positive")
        return (2*self._interpolate_stack_vector(up,ip,x,u0)
                + self._interpolate_stack_vector(uq,iq,x,u0))/3


def add_embedded_mass_columns(systems, valid):
    out = dict(systems)
    m1 = finite_float(valid["mass1_corr"])
    m2 = finite_float(valid["mass2_corr"])
    mt = m1 + m2
    ok = np.isfinite(m1) & np.isfinite(m2) & (m1 > 0) & (m2 > 0)
    if not np.all(ok):
        raise ValueError("embedded response requires finite positive component masses for every forward-control system")
    out["mass1"] = m1
    out["mass2"] = m2
    out["mass_total_components"] = mt
    out["rstar1_au"] = rstar_au(m1)
    out["rstar2_au"] = rstar_au(m2)
    out["z_pc"] = np.abs(finite_float(valid["Z_gc"])) * 1000.0
    return out


def simulate_embedded(systems, templates, response, u0, n_real=N_REAL_SCAN,
                      seed=RANDOM_SEED, batch_size=512, *, screened_total=False):
    """Propagate the embedded response through the step-030 measurement chain."""
    s30 = sys.modules.get("step_030_orbital_forward_control")
    rng = np.random.default_rng(seed)
    n_template = len(templates["qx"])
    category_store = {"inner": s30.empty_store(), "outer": s30.empty_store()}
    profile_store = {j: s30.empty_store() for j in range(len(s30.PROFILE_CENTERS))}
    pass_counts = {"all": 0, "inner": 0, "mid": 0, "outer": 0}
    trial_counts = {"all": 0, "inner": 0, "mid": 0, "outer": 0}

    for start in range(0, len(systems["sep"]), batch_size):
        end = min(start + batch_size, len(systems["sep"]))
        nb = end - start
        idx = rng.integers(0, n_template, size=(nb, n_real))
        qx = templates["qx"][idx].astype(float)
        qy = templates["qy"][idx].astype(float)
        qz = templates["qz"][idx].astype(float)
        vcirc = systems["vcirc"][start:end, None]
        sep = systems["sep"][start:end, None]

        if u0 is None:
            fac = 1.0
        else:
            r3 = sep * templates["r3_over_sproj"][idx].astype(float)
            m1 = systems["mass1"][start:end, None]
            m2 = systems["mass2"][start:end, None]
            mt = systems["mass_total_components"][start:end, None]
            x2scale = r3 / systems["rstar2_au"][start:end, None]
            x1scale = r3 / systems["rstar1_au"][start:end, None]
            if screened_total:
                ub = u0 if np.isscalar(u0) else np.asarray(u0)[start:end, None]
                yb = response.y_oriented_screened_vector(r3 / rstar_au(mt), ub)
            elif np.isscalar(u0):
                yb = (
                    (m2 / mt) * response.y_oriented(x2scale, u0)
                    + (m1 / mt) * response.y_oriented(x1scale, u0)
                )
            else:
                ub = np.broadcast_to(np.asarray(u0, dtype=float)[start:end, None], r3.shape)
                yb = (
                    (m2 / mt) * response.y_oriented_vector(x2scale, ub)
                    + (m1 / mt) * response.y_oriented_vector(x1scale, ub)
                )
            fac = np.sqrt(np.maximum(1.0 + 2.0 * yb, 1e-30))

        vx_true = qx * vcirc * fac
        vy_true = qy * vcirc * fac
        vz_true = qz * vcirc * fac

        z_ra = rng.standard_normal((nb, n_real))
        z_dec = rng.standard_normal((nb, n_real))
        noise_ra = systems["l11"][start:end, None] * z_ra
        noise_dec = systems["l21"][start:end, None] * z_ra + systems["l22"][start:end, None] * z_dec
        vx_obs = vx_true + noise_ra
        vy_obs = vy_true + noise_dec
        v_uncorrected = np.sqrt(vx_obs * vx_obs + vy_obs * vy_obs) / vcirc
        noise_nominal = systems["noise_norm"][start:end, None]
        v_debiased = np.sqrt(np.maximum(v_uncorrected * v_uncorrected - noise_nominal * noise_nominal, 0.0))

        rv_err = systems["rv_err"][start:end, None]
        rv_obs = vz_true + rv_err * rng.standard_normal((nb, n_real))
        parallax_z = np.abs(rng.standard_normal((nb, n_real)))
        passed = (
            (rv_err < 1.0)
            & (np.abs(rv_obs) / np.maximum(rv_err, 1e-30) < 2.0)
            & (np.abs(rv_obs) < 2.0 * vcirc)
            & (parallax_z < 3.0)
        )

        categories = systems["category"][start:end]
        for cat in ["inner", "mid", "outer"]:
            cm = categories == cat
            trials = int(np.sum(cm)) * n_real
            passes = int(np.sum(passed[cm]))
            pass_counts[cat] += passes
            trial_counts[cat] += trials
            pass_counts["all"] += passes
            trial_counts["all"] += trials

        weight = np.broadcast_to(systems["weight"][start:end, None], passed.shape)
        # This carrier is pre-RV. Retain acceptance probabilities when
        # integrating the selection function over the whole parent.
        noise_b = np.broadcast_to(noise_nominal, passed.shape)
        sep_b = np.broadcast_to(sep, passed.shape)
        vtrue_norm = np.sqrt(vx_true * vx_true + vy_true * vy_true) / vcirc
        vztrue_norm = vz_true / vcirc
        arrays = (v_debiased, v_uncorrected, noise_b, weight, vtrue_norm, vztrue_norm, sep_b)
        for cat in ["inner", "outer"]:
            mask = passed & (categories == cat)[:, None]
            if np.any(mask):
                s30.append_store(category_store[cat], mask, arrays)
        pb = systems["profile_bin"][start:end]
        for j in range(len(s30.PROFILE_CENTERS)):
            mask = passed & (pb == j)[:, None]
            if np.any(mask):
                s30.append_store(profile_store[j], mask, arrays)

    category_store = {key: s30.finalize_store(value) for key, value in category_store.items()}
    profile_store = {key: s30.finalize_store(value) for key, value in profile_store.items()}
    stats = {key: s30.summarize_distribution(value) for key, value in category_store.items()}
    ratios = {}
    for stat in STAT_NAMES:
        denom = stats["inner"][stat]
        ratios[stat] = float(stats["outer"][stat] / denom) if denom > 0 else np.nan
    profile = []
    for j, store in profile_store.items():
        row = s30.summarize_distribution(store)
        row.update({
            "sep_min_AU": float(s30.PROFILE_EDGES[j]),
            "sep_max_AU": float(s30.PROFILE_EDGES[j + 1]),
            "sep_center_AU": float(s30.PROFILE_CENTERS[j]),
        })
        profile.append(row)
    pass_rates = {}
    for cat in ["all", "inner", "mid", "outer"]:
        pass_rates[cat] = {
            "passes": int(pass_counts[cat]),
            "trials": int(trial_counts[cat]),
            "pass_rate": float(pass_counts[cat] / trial_counts[cat]) if trial_counts[cat] else np.nan,
        }
    u0_out = None if u0 is None else (float(u0) if np.isscalar(u0) else "per_system")
    return {"u0": u0_out, "stats": stats, "ratios": ratios, "pass_rates": pass_rates, "profile": profile}



def galactic_baryonic_density(z_pc):
    z = np.abs(np.asarray(z_pc, dtype=float)) / 1000.0
    return 0.040 * np.exp(-z / 0.300) + 0.005 * np.exp(-z / 0.900) + 0.050 * np.exp(-z / 0.150)


def corpus_environmental_u0(z_pc, exponent, anchor_u0=0.20, z_anchor_pc=47.0):
    rho = galactic_baryonic_density(z_pc)
    rho0 = galactic_baryonic_density(z_anchor_pc)
    return anchor_u0 * np.power(np.maximum(rho / rho0, 1e-30), exponent)


def load_observed_reference(run_tag):
    path = PROJECT_ROOT / "results" / "outputs" / f"step_030_orbital_forward_control_summary{run_tag}.json"
    if not path.exists():
        raise FileNotFoundError(f"step 030 summary required before embedded-response comparison: {path}")
    data = json.loads(path.read_text())
    observed = data["observed_rv_confirmed"]["observed"]
    boot = data["observed_rv_confirmed"]["bootstrap"]
    sigmas = {stat: boot[stat]["sigma_approx"] for stat in STAT_NAMES}
    return data, observed, sigmas


def chi2_to_observed(ratios, observed, sigmas, cov_info=None):
    total = 0.0
    rows = {}
    used = 0
    for stat in STAT_NAMES:
        pred = ratios.get(stat, np.nan)
        obs = observed[stat]
        sig = sigmas[stat]
        z = (pred - obs) / sig if np.isfinite(pred) and sig > 0 else np.nan
        rows[stat] = {"predicted": pred, "observed": obs, "sigma_approx": sig, "z_pred_minus_obs": z}
        if np.isfinite(z):
            total += z * z
            used += 1
    out = {"chi2_independent_stat_approx": float(total), "n_statistics": int(used), "by_statistic": rows}
    if cov_info is not None and used == len(STAT_NAMES):
        diff = np.array([ratios[s] - observed[s] for s in STAT_NAMES], dtype=float)
        if np.all(np.isfinite(diff)):
            cov_inv = np.asarray(cov_info["cov_inv"], dtype=float)
            chi2_cov = float(diff @ cov_inv @ diff)
            out.update({
                "chi2_covariance_5dof": chi2_cov,
                "p_chi2_covariance_5dof": float(chi2_dist.sf(chi2_cov, df=len(STAT_NAMES))),
                "p_bootstrap_mahalanobis": float(np.mean(np.asarray(cov_info["bootstrap_mahalanobis_d2"]) >= chi2_cov)),
            })
    return out


def nearest_simple_exponential(embedded_ratios, sigmas, run_tag):
    path = PROJECT_ROOT / "results" / "outputs" / f"step_030_tep_response_grid{run_tag}.csv"
    if not path.exists():
        return {"success": False, "reason": f"missing {path.name}"}
    grid = pd.read_csv(path)
    rows = []
    for _, row in grid.iterrows():
        chi = 0.0
        for stat in STAT_NAMES:
            chi += ((float(row[f"ratio_{stat}"]) - embedded_ratios[stat]) / sigmas[stat]) ** 2
        rows.append({
            "model": row["model"],
            "eccentricity_model": row["eccentricity_model"],
            "alpha": float(row["boost_alpha"]),
            "rs_AU": float(row["boost_rs_AU"]),
            "operator_distance_chi2": float(chi),
        })
    rows = sorted(rows, key=lambda r: r["operator_distance_chi2"])
    return {"success": True, "nearest": rows[0], "top_five": rows[:5]}


def run_embedded_response_forward():
    print_status("Initializing Embedded Two-Branch Response Forward Control", "TITLE")
    run_tag = os.environ.get("TEP_DR4_RUN_TAG", "")
    input_name = os.environ.get("TEP_DR4_KINEMATIC_INPUT", "kinematic_results.parquet")
    s30 = load_step030_module()
    sys.modules["step_030_orbital_forward_control"] = s30
    rv_mod, valid = s30.load_valid_rv_systems(input_name)
    systems = add_embedded_mass_columns(s30.system_arrays(valid), valid)
    response = EmbeddedResponse()
    print_status(
        f"Loaded embedded response tables: pair u0 {response.us_pair.min():.2f}-{response.us_pair.max():.2f}, "
        f"perpendicular u0 {response.us_perp.min():.2f}-{response.us_perp.max():.2f}",
        "INFO",
    )

    step030_summary, observed, sigmas = load_observed_reference(run_tag)
    print_status("Rebuilding design-aware observed-ratio bootstrap draws for direct model tail probabilities...", "PROCESS")
    observed_bootstrap = s30.observed_ratio_bootstrap(
        rv_mod, valid, n_boot=s30.N_BOOT_OBSERVED, seed=RANDOM_SEED + 40,
    )
    templates = {
        e: s30.orbit_templates(N_TEMPLATE, e, seed=RANDOM_SEED + 100 + i)
        for i, e in enumerate(["thermal", "superthermal"])
    }

    print_status("Running canonical embedded-response control at solar-circle u0=0.1629...", "PROCESS")
    canonical = simulate_embedded(
        systems, templates["thermal"], response, U0_CANONICAL,
        n_real=N_REAL_PRIMARY, seed=RANDOM_SEED + 700,
    )
    newtonian = simulate_embedded(
        systems, templates["thermal"], response, None,
        n_real=N_REAL_PRIMARY, seed=RANDOM_SEED + 700,
    )
    cov_info = observed_bootstrap.get("covariance")
    canonical_fit = chi2_to_observed(canonical["ratios"], observed, sigmas, cov_info=cov_info)
    newtonian_fit = chi2_to_observed(newtonian["ratios"], observed, sigmas, cov_info=cov_info)
    canonical_tail = s30.probability_observed_at_or_below_model(observed_bootstrap["bootstrap"], canonical["ratios"])
    newtonian_tail = s30.probability_observed_at_or_below_model(observed_bootstrap["bootstrap"], newtonian["ratios"])
    print_status(
        f"Canonical embedded response: q90 ratio={canonical['ratios']['q90']:.3f}, "
        f"RMS ratio={canonical['ratios']['rms_noise_corrected']:.3f}",
        "RESULT",
    )
    print_status(
        f"Independent-statistic chi2: Newtonian={newtonian_fit['chi2_independent_stat_approx']:.2f}, "
        f"canonical embedded={canonical_fit['chi2_independent_stat_approx']:.2f}",
        "RESULT",
    )
    if "chi2_covariance_5dof" in canonical_fit:
        print_status(
            f"Exact 5x5 covariance Mahalanobis chi2 (5 dof): "
            f"Newtonian={newtonian_fit['chi2_covariance_5dof']:.2f} (p={newtonian_fit['p_chi2_covariance_5dof']:.4g}, p_boot={newtonian_fit['p_bootstrap_mahalanobis']:.4f}); "
            f"canonical embedded={canonical_fit['chi2_covariance_5dof']:.2f} (p={canonical_fit['p_chi2_covariance_5dof']:.4g}, p_boot={canonical_fit['p_bootstrap_mahalanobis']:.4f})",
            "RESULT",
        )
    print_status(
        "Bootstrap P(observed <= model), q90/RMS: Newtonian "
        f"{newtonian_tail['q90']:.4f}/{newtonian_tail['rms_noise_corrected']:.4f}; "
        f"canonical embedded {canonical_tail['q90']:.3f}/{canonical_tail['rms_noise_corrected']:.3f}",
        "RESULT",
    )

    scan_rows = []
    scan_sims = {}
    print_status("Scanning ambient shear u0 with the fixed embedded operator...", "PROCESS")
    for u0 in U0_SCAN:
        sim = simulate_embedded(
            systems, templates["thermal"], response, float(u0),
            n_real=N_REAL_SCAN, seed=RANDOM_SEED + 800,
        )
        fit = chi2_to_observed(sim["ratios"], observed, sigmas, cov_info=cov_info)
        scan_sims[float(u0)] = {"sim": sim, "fit": fit}
        row = {
            "u0": float(u0),
            "chi2_independent_stat_approx": fit["chi2_independent_stat_approx"],
            "chi2_covariance_5dof": fit.get("chi2_covariance_5dof", np.nan),
            "p_chi2_covariance_5dof": fit.get("p_chi2_covariance_5dof", np.nan),
            "pass_rate_inner": sim["pass_rates"]["inner"]["pass_rate"],
            "pass_rate_outer": sim["pass_rates"]["outer"]["pass_rate"],
        }
        for stat in STAT_NAMES:
            row[f"ratio_{stat}"] = sim["ratios"][stat]
        scan_rows.append(row)
    best_u0 = float(min(scan_sims, key=lambda u: scan_sims[u]["fit"]["chi2_independent_stat_approx"]))

    sensitivity = {}
    for e_model in ["superthermal"]:
        nsim = simulate_embedded(systems, templates[e_model], response, None, n_real=N_REAL_SCAN, seed=RANDOM_SEED + 900)
        csim = simulate_embedded(systems, templates[e_model], response, U0_CANONICAL, n_real=N_REAL_SCAN, seed=RANDOM_SEED + 900)
        sensitivity[e_model] = {
            "newtonian_ratios": nsim["ratios"],
            "canonical_embedded_ratios": csim["ratios"],
            "canonical_fit": chi2_to_observed(csim["ratios"], observed, sigmas, cov_info=cov_info),
        }

    environmental_models = {}
    for label, exponent in [("planar_p0p5", 0.5), ("corpus_p0p667", 2.0 / 3.0)]:
        u0z = corpus_environmental_u0(systems["z_pc"], exponent, anchor_u0=0.20)
        sim = simulate_embedded(
            systems, templates["thermal"], response, u0z,
            n_real=N_REAL_SCAN, seed=RANDOM_SEED + 950,
        )
        environmental_models[label] = {
            "density_exponent_p": float(exponent),
            "u0_anchor_midplane": 0.20,
            "u0_min_median_max": [float(np.min(u0z)), float(np.median(u0z)), float(np.max(u0z))],
            "ratios": sim["ratios"],
            "pass_rates": sim["pass_rates"],
            "fit": chi2_to_observed(sim["ratios"], observed, sigmas, cov_info=cov_info),
            "observed_bootstrap_probability_ratio_le_prediction": s30.probability_observed_at_or_below_model(observed_bootstrap["bootstrap"], sim["ratios"]),
        }
        print_status(
            f"Environmental embedded model {label}: q90 ratio={sim['ratios']['q90']:.3f}, "
            f"RMS ratio={sim['ratios']['rms_noise_corrected']:.3f}, "
            f"chi2={environmental_models[label]['fit']['chi2_independent_stat_approx']:.2f}",
            "RESULT",
        )

    mapping = nearest_simple_exponential(canonical["ratios"], sigmas, run_tag)
    if mapping.get("success"):
        near = mapping["nearest"]
        print_status(
            f"Canonical embedded operator maps onto simple exponential response near "
            f"alpha={near['alpha']:.3f}, Rs={near['rs_AU']:.0f} AU in this selection window",
            "RESULT",
        )

    out_dir = PROJECT_ROOT / "results" / "outputs"
    out_dir.mkdir(parents=True, exist_ok=True)
    scan_path = out_dir / f"step_031_embedded_response_u0_scan{run_tag}.csv"
    pd.DataFrame(scan_rows).to_csv(scan_path, index=False)
    profile_rows = []
    for label, sim in [("newtonian", newtonian), ("canonical_u0_0p1629", canonical)]:
        for row in sim["profile"]:
            outrow = {"model": label}
            outrow.update(row)
            profile_rows.append(outrow)
    profile_path = out_dir / f"step_031_embedded_response_profiles{run_tag}.csv"
    pd.DataFrame(profile_rows).to_csv(profile_path, index=False)

    rs1 = systems["rstar1_au"]
    rs2 = systems["rstar2_au"]
    mass_scale_summary = {
        "median_rstar_primary_AU": float(np.median(rs1)),
        "median_rstar_secondary_AU": float(np.median(rs2)),
        "median_rstar_component_mean_AU": float(np.median((rs1 + rs2) / 2.0)),
        "median_rstar_total_mass_AU": float(np.median(rstar_au(systems["mass_total_components"]))),
        "rstar_component_mean_q16_q84_AU": [
            float(np.quantile((rs1 + rs2) / 2.0, 0.16)),
            float(np.quantile((rs1 + rs2) / 2.0, 0.84)),
        ],
    }
    summary = {
        "input": input_name,
        "n_valid_rv_parent": int(len(valid)),
        "canonical_u0": U0_CANONICAL,
        "response_tables": {
            "pair_u0_grid": [float(x) for x in response.us_pair],
            "perpendicular_u0_grid": [float(x) for x in response.us_perp],
            "orientation_average": "2/3 perpendicular + 1/3 parallel two-centre mutual force",
        },
        "mass_scale_summary": mass_scale_summary,
        "observed_reference": {
            "source": f"step_030_orbital_forward_control_summary{run_tag}.json",
            "observed": observed,
            "sigma_approx": sigmas,
        },
        "thermal_primary": {
            "newtonian": {"ratios": newtonian["ratios"], "pass_rates": newtonian["pass_rates"], "fit": newtonian_fit, "observed_bootstrap_probability_ratio_le_prediction": newtonian_tail},
            "canonical_embedded": {"ratios": canonical["ratios"], "pass_rates": canonical["pass_rates"], "fit": canonical_fit, "observed_bootstrap_probability_ratio_le_prediction": canonical_tail},
        },
        "u0_scan": scan_rows,
        "best_u0_in_scan": {
            "u0": best_u0,
            "ratios": scan_sims[best_u0]["sim"]["ratios"],
            "fit": scan_sims[best_u0]["fit"],
        },
        "eccentricity_sensitivity": sensitivity,
        "environmental_mixture_models": environmental_models,
        "simple_exponential_mapping": mapping,
        "method_notes": {
            "canonical_interpretation": "u0=0.1629 is the self-consistent Solar-circle scalar-shear ambient; it is not fitted to the DR4 wide-binary sample in this step",
            "operator_vs_effective_rs": "the embedded operator is mass-dependent and rises over a broad dynamic range. When compressed into a single exponential plus constant saturation amplitude, the effective onset scale is definition-dependent and can be several times larger than the canonical two-centre scale without changing the underlying operator",
            "statistics": "chi2 values use the step-030 design-aware bootstrap widths and treat the five ratio statistics as independent only for ranking; statistic correlations are not used as a decisive claim",
        },
    }
    summary_path = out_dir / f"step_031_embedded_response_forward_summary{run_tag}.json"
    with open(summary_path, "w") as f:
        json.dump(summary, f, indent=2)

    fig, axes = plt.subplots(1, 2, figsize=(11.0, 4.4))
    ax = axes[0]
    xs = np.array([r["u0"] for r in scan_rows])
    chi = np.array([r["chi2_independent_stat_approx"] for r in scan_rows])
    ax.plot(xs, chi, "o-", color=CORPUS_PALETTE["blue"], label="embedded-operator scan")
    ax.axhline(newtonian_fit["chi2_independent_stat_approx"], color=CORPUS_PALETTE["slate"], linestyle="--", label="Newtonian")
    ax.axvline(U0_CANONICAL, color=CORPUS_PALETTE["crimson"], linestyle=":", label="canonical solar-circle u0")
    ax.set_xlabel("ambient scalar shear u0")
    ax.set_ylabel("independent-statistic chi2")
    ax.set_yscale("log")
    ax.grid(alpha=0.2)
    ax.legend(frameon=False, fontsize=8)

    ax = axes[1]
    x = np.arange(len(STAT_NAMES))
    width = 0.22
    ax.bar(x - width, [observed[s] for s in STAT_NAMES], width=width, label="DR4 RV-confirmed", color=CORPUS_PALETTE["navy"])
    ax.bar(x, [newtonian["ratios"][s] for s in STAT_NAMES], width=width, label="Newtonian", color=CORPUS_PALETTE["slate"])
    ax.bar(x + width, [canonical["ratios"][s] for s in STAT_NAMES], width=width, label="canonical embedded TEP", color=CORPUS_PALETTE["crimson"])
    ax.axhline(1.0, color="black", linewidth=0.8, alpha=0.5)
    ax.set_xticks(x)
    ax.set_xticklabels(["median", "q80", "q90", "q95", "RMS"], fontsize=8)
    ax.set_ylabel("outer/inner normalized-velocity ratio")
    ax.legend(frameon=False, fontsize=8)
    ax.grid(axis="y", alpha=0.2)
    fig.tight_layout()
    figdir = PROJECT_ROOT / "results" / "figures"
    figdir.mkdir(parents=True, exist_ok=True)
    fig.savefig(figdir / f"step_031_embedded_response_forward{run_tag}.png", dpi=180)
    plt.close(fig)

    print_status(f"Embedded-response summary saved to {summary_path}", "SUCCESS")


if __name__ == "__main__":
    log_dir = PROJECT_ROOT / "logs"
    log_dir.mkdir(parents=True, exist_ok=True)
    logger = TEPLogger("step_031", str(log_dir / "step_031_embedded_response_forward.log"))
    set_step_logger(logger)
    run_embedded_response_forward()
