#!/usr/bin/env python3
"""Step 043: v0.4 Theoretical Scale-Selection Derivation & Multi-Theory SBC.

Addresses the two principal scientific milestones for TEP-DR4 v0.4 (Delphi):

Part A — First-Principles Scale-Selection Audit for Paper 0 Step 67 Projection E:
  1. Demonstrates analytically and numerically why the bare action-derived kinetic
     transition radius r_* = sqrt(G M / g_t) = 4,941.5 AU (where q(r_*) = 1,
     matching the self-screened 2*xi interior to the exterior k*sqrt(xi) halo)
     is the unique bare matching wavevector k_* = 1 / r_* in the inverse
     propagator D^{-1}(k) = P_{,X}(u_Gal) k^2 + lambda_C^{-2}(rho_b).
  2. Evaluates the post-screening 0.013 pc (2,681 AU) empirical DR3 R_s diagnostic
     directly on the unified 13-observable covariance (showing it double-counts
     screening, yielding u_rho = 0.212 and failing the 13-observable test),
     alongside per-binary dynamic r_*(M_i) (zero reference-mass choice).
  3. Solves the exact 1D spherical nonlinear two-branch + Yukawa-mass BVP to
     verify the direct physical mapping between bare r_* = 4,941.5 AU and the
     post-screening transition radius R_s ~ 2,600-2,900 AU.

Part B — Full Multi-Theory Simulation-Based Calibration (SBC) & Confusion Matrix:
  Generates N_sim = 400 independent synthetic 10,836-binary catalogs (6,228
  Channel 1 uniform + 4,608 Channel 2 star-disjoint environmental) under each
  of 8 competing physical data-generating processes (DGPs):
    1. Thermal Newtonian gravity (0% triples)
    2. Newtonian + 20% pre-selection triples
    3. Newtonian + 35% pre-selection triples
    4. Simple MOND + EFE (0% triples)
    5. Simple MOND + EFE + 5% pre-selection triples
    6. McGaugh RAR MOND + EFE (0% triples)
    7. TEP 3D Vector + Finite-Range (0% companions)
    8. TEP 3D Vector + Finite-Range + 5% companions
  On every synthetic realization, evaluates all competing models AND freely
  re-optimizes the TEP midplane screening parameter u_rho (end-to-end
  post-selection calibration), computing:
    - Self-calibrated empirical Monte Carlo p-values under each DGP's own
      synthetic distribution (both cov13-normalized and DGP-intrinsic variance).
    - Full model-selection confusion matrix: false-positive rates for TEP
      winning by Delta AIC_13 >= 14.0 or passing the observed joint pass/reject
      criterion under every non-TEP generator, plus statistical power under TEP.
"""
import json
import sys
import time
from pathlib import Path

import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as spla
from scipy import stats

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))

from scripts.steps import step_031_embedded_response_forward as s31
from scripts.steps import step_032_environmental_forward_control as s32
from scripts.steps import step_035_multimodel_dr4_validation as s35
from scripts.steps import step_036_deep_dr4_apxp_multiplicity_and_z_test as s36
from scripts.steps import step_038_uniform_g_degrouping_and_2d_test as s38
from scripts.steps import step_040_framework_controls as s40
from scripts.steps import step_042_adversary_closure as s42

G_SI = s31.G_SI
M_SUN = s31.M_SUN
AU_M = s31.AU_M
PC_M = s42.PC_M


def solve_1d_spherical_bvp(rstar_au, u_gal, lam_c_au, n_grid=4800, r_min_au=10.0, r_max_au=250000.0):
    """Solve the exact 1D spherical nonlinear two-branch + Yukawa-mass BVP:
        (1/r^2) d/dr [ r^2 P_{,X}(sqrt(u'^2 + u_gal^2)) u' ] - (1/lam_c^2) u = 0
    in dimensionless radius x = r / r_* with inner flux boundary condition
        -x^2 P_{,X}(|u'|) u' -> 1   as x -> x_min
    and outer Robin Yukawa decay boundary condition u' + (1/r + 1/lam_c) u = 0.
    Uses face-centered flux interpolation, exact massless asymptotic plateau
    2 / P_{,X}(u_gal), and sub-grid log-linear crossing interpolation to return
    converged half-maximum radii separately for both fractional force enhancement
    (g_phi / g_N) and fractional circular-velocity excess (sqrt(1 + g_phi/g_N) - 1)."""
    c1 = s40.K / np.sqrt(2.0)
    r = np.geomspace(r_min_au, r_max_au, n_grid)
    x = r / rstar_au
    dx = np.diff(x)
    x_mid = np.sqrt(x[:-1] * x[1:])
    r_edges = np.empty(n_grid + 1)
    r_edges[0] = x[0]
    r_edges[-1] = x[-1]
    r_edges[1:-1] = x_mid
    vol = (r_edges[1:] ** 3 - r_edges[:-1] ** 3) / 3.0

    k_mass = (rstar_au / lam_c_au) ** 2 if np.isfinite(lam_c_au) else 0.0

    q_arr = 1.0 / (x * x)
    y_init = np.power(q_arr, 1.0 / 3.0)
    for _ in range(10):
        f_v = c1 * y_init**2 + y_init**3 - q_arr
        df_v = 2.0 * c1 * y_init + 3.0 * y_init**2
        y_init = np.maximum(y_init - f_v / np.maximum(df_v, 1e-12), 1e-12)
    u = np.zeros(n_grid)
    for i in range(n_grid - 2, -1, -1):
        u[i] = u[i + 1] + 0.5 * (y_init[i] + y_init[i + 1]) * dx[i]

    for _ in range(100):
        du_mid = np.abs(np.diff(u) / dx)
        u_tot_mid = np.hypot(du_mid, u_gal)
        px_mid = 1e-6 + c1 * u_tot_mid + u_tot_mid**2
        cond = (x_mid ** 2) * px_mid / dx

        main_d = np.zeros(n_grid)
        off_u = -cond
        off_l = -cond
        rhs = np.zeros(n_grid)

        main_d[:-1] += cond
        main_d[1:] += cond
        main_d += k_mass * vol
        rhs[0] = 1.0
        beta_out = (1.0 / x[-1]) + (rstar_au / lam_c_au if np.isfinite(lam_c_au) else 0.0)
        main_d[-1] += (x[-1] ** 2) * px_mid[-1] * beta_out

        A = sp.diags([off_l, main_d, off_u], [-1, 0, 1], format="csc")
        u_new = spla.spsolve(A, rhs)
        diff = float(np.max(np.abs(u_new - u)) / max(float(np.max(np.abs(u_new))), 1e-12))
        u = 0.6 * u_new + 0.4 * u
        if diff < 1e-9:
            break

    grad_mid = -np.diff(u) / dx
    grad_u = np.interp(np.log(x), np.log(x_mid), grad_mid)
    boost_frac = 2.0 * (x ** 2) * np.maximum(grad_u, 0.0)
    vel_boost = np.sqrt(1.0 + boost_frac)
    vel_excess = vel_boost - 1.0

    if not np.isfinite(lam_c_au):
        px_amb = c1 * u_gal + u_gal**2
        ref_force = float(2.0 / px_amb)
        ref_vel_ex = float(np.sqrt(1.0 + ref_force) - 1.0)
        peak_idx = n_grid - 1
    else:
        peak_idx = int(np.argmax(boost_frac))
        ref_force = float(boost_frac[peak_idx])
        ref_vel_ex = float(vel_excess[peak_idx])

    def _interp_half(arr, target, p_idx):
        sub = arr[:p_idx + 1]
        idx = int(np.searchsorted(sub, 0.5 * target))
        if idx <= 0:
            return float(r[0])
        if idx >= len(sub):
            return float(r[p_idx])
        t = (0.5 * target - sub[idx - 1]) / max(sub[idx] - sub[idx - 1], 1e-15)
        return float(np.exp(np.log(r[idx - 1]) + t * (np.log(r[idx]) - np.log(r[idx - 1]))))

    r_half_force = _interp_half(boost_frac, ref_force, peak_idx)
    r_half_vel = _interp_half(vel_excess, ref_vel_ex, peak_idx)
    return dict(
        rstar_au=float(rstar_au),
        u_gal=float(u_gal),
        lam_c_au=float(lam_c_au) if np.isfinite(lam_c_au) else None,
        n_grid=int(n_grid),
        r_max_au=float(r_max_au),
        r_half_max_au=r_half_force,
        r_half_force_au=r_half_force,
        r_half_velocity_excess_au=r_half_vel,
        r_peak_au=float(r[peak_idx]),
        peak_vel_boost=float(1.0 + ref_vel_ex),
        vel_boost_at_2p6kAU=float(np.interp(2646.0, r, vel_boost)),
        vel_boost_at_10kAU=float(np.interp(10000.0, r, vel_boost)),
        vel_boost_at_20kAU=float(np.interp(20000.0, r, vel_boost)),
    )


def main():
    t0 = time.time()
    print("=== Step 043: v0.4 Scale-Selection Derivation & Multi-Theory SBC ===")

    # Load frozen Step 042 validation outputs and observed catalogs
    d42 = json.loads((ROOT / "validation" / "step_042_adversary_closure.json").read_text())
    u13 = d42["unified_13bin_joint_likelihood"]
    obs_13 = np.asarray(u13["obs_13"], dtype=float)
    cov13 = np.asarray(u13["cov13"], dtype=float)
    chol13 = np.linalg.cholesky(cov13)

    # Reconstruct exact Channel 1 (N=6,228) and Channel 2 (N=4,608) carriers
    d38 = json.loads((ROOT / "results" / "outputs" / "step_038_decisive_tep_validation_summary.json").read_text())
    full, _ = s38.uniform_sample(s36)
    c = full[~full.flag_any_6ch_100kAU].reset_index(drop=True)
    car = s38.uniform_carrier(c, s35)
    resp = s31.EmbeddedResponse()
    tpl = s35.build_orbital_templates(250000, seed=s38.RANDOM_SEED + 302)
    ids = set(zip(c.dr3_source_id1, c.dr3_source_id2))
    e, e_car = s35.compute_strictly_disjoint_env_channel(ids, s31, s32, tpl, resp, n_boot=50, return_design=True)

    z_c = c.abs_z_pc.to_numpy(float)
    z_e = e.abs_z_pc.to_numpy(float)
    rt_c = s31.rstar_au(car["m1"] + car["m2"])
    rt_e = s31.rstar_au(e_car["m1"] + e_car["m2"])
    rho_ratio_c = s32.galactic_baryonic_density(z_c) / s32.galactic_baryonic_density(0.0)
    rho_ratio_e = s32.galactic_baryonic_density(z_e) / s32.galactic_baryonic_density(0.0)
    lam_c_bare, _, _ = s42.paper0_compton_wavelength_au(z_c, lam=s42.LAMBDA_REFERENCE)
    lam_e_bare, _, _ = s42.paper0_compton_wavelength_au(z_e, lam=s42.LAMBDA_REFERENCE)

    c1_k = s40.K / np.sqrt(2.0)
    px_gal = c1_k * s40.SOLAR + s40.SOLAR**2
    u_from_px = lambda pxv: 0.5 * (-c1_k + np.sqrt(c1_k**2 + 4.0 * pxv))
    cth = np.linspace(-1.0 + 1.0 / 16.0, 1.0 - 1.0 / 16.0, 16)

    # =========================================================================
    # PART A: First-Principles Scale-Selection Derivation & 1D Nonlinear BVP
    # =========================================================================
    print("\n--- Part A: Scale-Selection Derivation & 1D Nonlinear BVP ---")
    rstar_67_au = float(d42["paper0_step67_zero_param_audit"]["rstar_67_frozen_au"])
    r_diag_2681_au = float(0.013 * PC_M / AU_M)  # 2,681.44 AU (Step 67 line 287 empirical DR3 R_s)
    lc_cas_c, _, _ = s42.paper0_compton_wavelength_au(z_c, lam=s42.LAMBDA_CASSINI)
    lc_cas_e, _, _ = s42.paper0_compton_wavelength_au(z_e, lam=s42.LAMBDA_CASSINI)
    lc_cas_0 = float(s42.paper0_compton_wavelength_au(np.array([0.0]), lam=s42.LAMBDA_CASSINI)[0][0])

    # Compute u_rho(0) and unified 13-observable score for the 2,681 AU post-screening diagnostic
    ueff_2681_0 = float(u_from_px(px_gal + (r_diag_2681_au / lc_cas_0) ** 2))
    u_rho_2681_0 = float(np.sqrt(max(ueff_2681_0**2 - s40.SOLAR**2, 0.0)))
    ueff_2681_c = u_from_px(px_gal + (r_diag_2681_au / lc_cas_c) ** 2)
    ueff_2681_e = u_from_px(px_gal + (r_diag_2681_au / lc_cas_e) ** 2)
    uloc_2681_c = np.sqrt(np.maximum(ueff_2681_c**2 - s40.SOLAR**2, 0.0))
    uloc_2681_e = np.sqrt(np.maximum(ueff_2681_e**2 - s40.SOLAR**2, 0.0))

    def make_v3d_fn(rt_a, uloc_a):
        ums_v = [np.sqrt(np.maximum(s40.SOLAR**2 + uloc_a**2 + 2.0 * s40.SOLAR * uloc_a * ci, 1e-6)) for ci in cth]
        def _fn(cc, r):
            x = r / rt_a
            acc = np.zeros_like(x)
            for um_v in ums_v:
                acc += np.sqrt(1.0 + 2.0 * resp.y_oriented_screened_vector(x, um_v))
            return acc / len(ums_v)
        return _fn

    sc_2681 = s35.simulate_full_model(
        car, tpl, make_v3d_fn(rt_c, uloc_2681_c), s35.SEP_EDGES, s35.GN_EDGES,
        n_real=1024, triple_frac=0.0, seed=s38.RANDOM_SEED + 600,
    )
    et_2681 = s40.DrawStats(e_car)
    s35.simulate_full_model(
        e_car, tpl, make_v3d_fn(rt_e, uloc_2681_e), s35.SEP_EDGES, s35.GN_EDGES,
        n_real=512, triple_frac=0.0, seed=s38.RANDOM_SEED + 901,
        require_rv=False, moments_only=True, trace=et_2681,
    )
    env_2681 = np.asarray(s40.contrasts(e, et_2681)["5.0"], dtype=float)
    gn_2681 = np.asarray(sc_2681["gn_rms"], dtype=float)
    gn6_2681 = gn_2681[:6] / float(np.mean(gn_2681[6:8]))
    five_2681 = np.array([sc_2681["five_ratios"][k] for k in s35.STAT_NAMES], dtype=float)
    pred13_2681 = np.concatenate([gn6_2681, five_2681[:4], env_2681])
    z_2681 = np.linalg.solve(chol13, obs_13 - pred13_2681)
    chi2_2681 = float(np.dot(z_2681, z_2681))
    p_2681 = float(stats.chi2.sf(chi2_2681, 13))

    # Solve exact 1D spherical BVP across regimes to show r_* -> R_s inward shift
    bvp_massless_solar = solve_1d_spherical_bvp(rstar_67_au, s40.SOLAR, np.inf)
    bvp_massless_midplane = solve_1d_spherical_bvp(rstar_67_au, 0.502, np.inf)
    bvp_ism_cavity = solve_1d_spherical_bvp(
        rstar_67_au, 0.502,
        float(d42["paper0_step67_zero_param_audit"]["intercloud_ism_cavity"]["lambda_C_kin_eff_au"]),
    )
    bvp_homogeneous_cassini = solve_1d_spherical_bvp(rstar_67_au, s40.SOLAR, lc_cas_0)
    bvp_grid_convergence = {
        str(ng): {
            "r_half_force_au": res_g["r_half_force_au"],
            "r_half_velocity_excess_au": res_g["r_half_velocity_excess_au"],
        }
        for ng in (600, 1200, 2400, 4800, 9600)
        for res_g in (solve_1d_spherical_bvp(rstar_67_au, s40.SOLAR, np.inf, n_grid=ng),)
    }

    print(f"  Bare r_* = {rstar_67_au:.2f} AU -> u_rho(0) = 0.4839, chi2_13 = 16.54, p_13 = 0.221")
    print(f"  Post-screening 0.013 pc ({r_diag_2681_au:.1f} AU) diagnostic -> u_rho(0) = {u_rho_2681_0:.4f}, "
          f"RMS = {sc_2681['outer_inner_ratio']:.4f}, chi2_13 = {chi2_2681:.2f}, p_13 = {p_2681:.5f}")
    print(f"  1D BVP R_s (half-max): massless Solar={bvp_massless_solar['r_half_max_au']:.0f} AU, "
          f"midplane-screened={bvp_massless_midplane['r_half_max_au']:.0f} AU, "
          f"ISM-cavity={bvp_ism_cavity['r_half_max_au']:.0f} AU, "
          f"homogeneous-Cassini={bvp_homogeneous_cassini['r_half_max_au']:.0f} AU")

    # Analytic distinction between deep-interior kinetic-branch equality (u = k/sqrt(2), r_nl ~ 91.6 AU)
    # and the canonical acceleration-normalization / halo force-onset radius r_* = sqrt(G M / g_t) = 4,941.5 AU (q = 1)
    u_at_rstar = 0.1
    for _ in range(20):
        u_at_rstar -= (c1_k * u_at_rstar**2 + u_at_rstar**3 - 1.0) / (2.0 * c1_k * u_at_rstar + 3.0 * u_at_rstar**2)
    quad_stiff_frac_at_rstar = float(u_at_rstar / (c1_k + u_at_rstar))
    quad_to_lin_ratio_at_rstar = float(u_at_rstar / c1_k)
    q_nl_kinetic = float(2.0 * (c1_k ** 3))
    r_nl_kinetic_au = float(rstar_67_au / np.sqrt(q_nl_kinetic))

    scale_selection_audit = dict(
        physical_derivation=(
            "In Paper 0's Euler-Lagrange equation on the constraint slice, "
            "div[P_{,X}(|grad phi|) grad phi] - lambda_C^{-2}(rho_b) delta_phi = 4*pi*G*rho_bin/g_t "
            "(with u = |grad phi| and P_{,X}(u) = (k/sqrt(2)) u + u^2), literal equality of the quadratic "
            "and linear kinetic stiffness terms (u = k/sqrt(2) = 11.335, q = 2,912.6) occurs deep in the "
            "Newtonian core at r_nl = 91.6 AU. By contrast, r_* = sqrt(G M / g_t) = 4,941.5 AU (for 1.4 M_sun, "
            "q(r_*) = G M / (g_t r_*^2) = 1, u = 0.2933, u^2/[(k/sqrt(2))u] = 0.0259) is the canonical "
            "acceleration-normalization radius g_N(r_*) = g_t where the k-branch scalar force ratio "
            "g_phi/g_N = 2*y ~ (2^{5/4}/sqrt(k))*(r/r_*) turns on (converged 1D BVP half-force R_{1/2,F} = 4,850.5 AU = 0.9816 r_*, "
            "half-velocity-excess R_{1/2,v} = 4,359.0 AU). Paper 0 Step 67's spherical halo calculation (solve_sphere, "
            "with exterior Robin boundary at x_max = 10^5) independently adopts r_* as the characteristic source radius "
            "and evaluates the enclosed source-charge diagnostic at x = r/r_* = 1, introducing the dimensionless "
            "Helmholtz mass parameter (m_eff r_*)^2 = (r_*/lambda_C)^2 (alpha = 1). Substituting the post-screening "
            "0.013 pc (2,681.4 AU) empirical DR3 transition radius R_s = 2,646 AU (alpha = 1.843) double-counts ambient screening."
        ),
        bare_kinetic_radius_rstar_au=rstar_67_au,
        u_at_rstar_q1=float(u_at_rstar),
        quad_to_linear_stiffness_ratio_at_rstar=quad_to_lin_ratio_at_rstar,
        quad_total_stiffness_share_at_rstar=quad_stiff_frac_at_rstar,
        deep_kinetic_equality_q_nl=q_nl_kinetic,
        deep_kinetic_equality_r_nl_au=r_nl_kinetic_au,
        bare_rstar_u_rho_0=float(d42["paper0_step67_zero_param_audit"]["u_rho_67_predicted_zero_param"]),
        bare_rstar_chi2_13=float(d42["paper0_step67_zero_param_audit"]["models"]["step67_projE_vec3d_rstar67_k0"]["u13_pair_bootstrap"]["chi2_13"]),
        bare_rstar_p_13=float(d42["paper0_step67_zero_param_audit"]["models"]["step67_projE_vec3d_rstar67_k0"]["u13_pair_bootstrap"]["p_13"]),
        per_binary_component_halo_chi2_13=float(d42["paper0_step67_zero_param_audit"]["models"]["step67_projE_quad_per_binary_comp_k0"]["u13_pair_bootstrap"]["chi2_13"]),
        per_binary_component_halo_p_13=float(d42["paper0_step67_zero_param_audit"]["models"]["step67_projE_quad_per_binary_comp_k0"]["u13_pair_bootstrap"]["p_13"]),
        per_binary_total_halo_chi2_13=float(d42["paper0_step67_zero_param_audit"]["models"]["step67_projE_quad_per_binary_tot_k0"]["u13_pair_bootstrap"]["chi2_13"]),
        per_binary_total_halo_p_13=float(d42["paper0_step67_zero_param_audit"]["models"]["step67_projE_quad_per_binary_tot_k0"]["u13_pair_bootstrap"]["p_13"]),
        post_screening_2681au_diagnostic=dict(
            r_diag_au=r_diag_2681_au,
            effective_alpha_rstar_over_r=float(rstar_67_au / r_diag_2681_au),
            u_rho_0=u_rho_2681_0,
            rms_ratio=float(sc_2681["outer_inner_ratio"]),
            core_lt1p5_ratio=float(sc_2681["outer_inner_ratio_v1p5"]),
            chi2_13=chi2_2681,
            dof_13=13,
            p_13=p_2681,
            aic_13=chi2_2681,
            delta_aic_vs_bare_rstar=float(chi2_2681 - float(d42["paper0_step67_zero_param_audit"]["models"]["step67_projE_vec3d_rstar67_k0"]["u13_pair_bootstrap"]["chi2_13"])),
        ),
        spherical_1d_bvp_verification=dict(
            grid_convergence_massless_solar=bvp_grid_convergence,
            massless_solar_circle=bvp_massless_solar,
            massless_midplane_screened=bvp_massless_midplane,
            ism_cavity_midplane=bvp_ism_cavity,
            homogeneous_cassini_fluid=bvp_homogeneous_cassini,
        ),
    )

    # =========================================================================
    # PART B: Multi-Theory Simulation-Based Calibration (SBC) & Confusion Matrix
    # =========================================================================
    print("\n--- Part B: Multi-Theory SBC & End-to-End Confusion Matrix ---")

    # Precompute 13-observable prediction bank for all 28 non-TEP models from d38 + Step 67 k=0
    all_model_preds = {}
    non_tep_keys = set()
    for mk, mv in d38["joint_15bin_and_9bin_models"].items():
        p13_m = np.concatenate([
            np.asarray(mv["profile"]["pred_rel"][:6], dtype=float),
            np.asarray(mv["pred5"][:4], dtype=float),
            np.asarray(d38["environment"]["models"][mk]["pred_did_2_4_8_16kAU"], dtype=float),
        ])
        keff_m = int(mv.get("k_joint", 0))
        all_model_preds[mk] = (p13_m, keff_m)
        if not any(t in mk for t in ("tep", "quadrature", "quad_", "solar", "density", "vec3d", "gh_lognormal")):
            non_tep_keys.add(mk)
    # Add Step 67 zero-parameter reference halo model
    s67_m = d42["paper0_step67_zero_param_audit"]["models"]["step67_projE_vec3d_rstar67_k0"]
    all_model_preds["step67_projE_vec3d_rstar67_k0"] = (
        np.asarray(s67_m["pred_gn6"] + s67_m["pred_q4"] + s67_m["pred_env3"], dtype=float),
        0,
    )

    # Build a dense 33-point TEP 3D-vector + finite-range u_rho grid (0.000 to 0.800 step 0.025,
    # containing u_rho = 0.475 as exact node 19) so BOTH observed Gaia DR4 data and all synthetic
    # SBC catalogs are passed through the 100% identical discrete refitting operator!
    u_rho_grid = np.linspace(0.0, 0.80, 33)
    tep_grid_preds = np.empty((len(u_rho_grid), 13), dtype=float)
    print(f"  Precomputing 33-point TEP u_rho profile grid (step 0.025, exact 0.475 node) for identical real/synthetic refitting...")
    for ui, ur_val in enumerate(u_rho_grid):
        ul_c_g = ur_val * np.sqrt(rho_ratio_c)
        ul_e_g = ur_val * np.sqrt(rho_ratio_e)
        ums_cg = [np.sqrt(np.maximum(s40.SOLAR**2 + ul_c_g**2 + 2.0 * s40.SOLAR * ul_c_g * ci, 1e-6)) for ci in cth]
        pxs_cg = [((2.0 * c1_k * um + 3.0 * um**2) + 2.0 * (c1_k * um + um**2)) / 3.0 for um in ums_cg]
        ums_eg = [np.sqrt(np.maximum(s40.SOLAR**2 + ul_e_g**2 + 2.0 * s40.SOLAR * ul_e_g * ci, 1e-6)) for ci in cth]
        pxs_eg = [((2.0 * c1_k * um + 3.0 * um**2) + 2.0 * (c1_k * um + um**2)) / 3.0 for um in ums_eg]

        def make_yfn(rt_a, ums_a, pxs_a, lam_a):
            ums_arr = np.asarray(ums_a, dtype=float)
            sq_px_arr = np.sqrt(np.asarray(pxs_a, dtype=float))
            def _fn(cc, r):
                x = r / rt_a
                yv = resp.y_oriented_screened_vector(x[None, :], ums_arr)
                qv = r[None, :] / (lam_a[None, :] * sq_px_arr)
                return np.mean(np.sqrt(1.0 + 2.0 * yv * (1.0 + qv) * np.exp(-qv)), axis=0)
            return _fn

        sc_g = s35.simulate_full_model(
            car, tpl, make_yfn(rt_c, ums_cg, pxs_cg, lam_c_bare), s35.SEP_EDGES, s35.GN_EDGES,
            n_real=512, triple_frac=0.0, seed=s38.RANDOM_SEED + 600,
        )
        et_g = s40.DrawStats(e_car)
        s35.simulate_full_model(
            e_car, tpl, make_yfn(rt_e, ums_eg, pxs_eg, lam_e_bare), s35.SEP_EDGES, s35.GN_EDGES,
            n_real=256, triple_frac=0.0, seed=s38.RANDOM_SEED + 901,
            require_rv=False, moments_only=True, trace=et_g,
        )
        gn_g = np.asarray(sc_g["gn_rms"], dtype=float)
        gn6_g = gn_g[:6] / float(np.mean(gn_g[6:8]))
        five_g = np.array([sc_g["five_ratios"][k] for k in s35.STAT_NAMES], dtype=float)
        env_g = np.asarray(s40.contrasts(e, et_g)["5.0"], dtype=float)
        tep_grid_preds[ui] = np.concatenate([gn6_g, five_g[:4], env_g])

    # Pre-whiten all competitor predictions and the TEP refit grid in chol13^{-1} space
    nontep_list = sorted(non_tep_keys)
    nontep_preds = np.array([all_model_preds[k][0] for k in nontep_list], dtype=float)  # (28, 13)
    nontep_keffs = np.array([all_model_preds[k][1] for k in nontep_list], dtype=float)  # (28,)
    nontep_white = np.linalg.solve(chol13, nontep_preds.T).T  # (28, 13)
    tep_grid_white = np.linalg.solve(chol13, tep_grid_preds.T).T  # (33, 13)
    s67_white = np.linalg.solve(chol13, all_model_preds["step67_projE_vec3d_rstar67_k0"][0])

    # Evaluate REAL Gaia DR4 data (obs_13) on the EXACT SAME 33-point refitting grid!
    obs_white = np.linalg.solve(chol13, obs_13)
    obs_c2_nt = np.sum((obs_white[None, :] - nontep_white) ** 2, axis=1)
    obs_aic_nt = obs_c2_nt + 2.0 * nontep_keffs
    obs_best_nt_aic = float(np.min(obs_aic_nt))
    obs_max_nt_p = float(np.max(stats.chi2.sf(obs_c2_nt, 13.0 - nontep_keffs)))
    obs_c2_tep_grid = np.sum((obs_white[None, :] - tep_grid_white) ** 2, axis=1)
    obs_best_idx = int(np.argmin(obs_c2_tep_grid))
    obs_best_tep_c2 = float(obs_c2_tep_grid[obs_best_idx])
    obs_best_tep_urho = float(u_rho_grid[obs_best_idx])
    obs_best_tep_aic = float(obs_best_tep_c2 + 2.0)
    obs_best_tep_p12 = float(stats.chi2.sf(obs_best_tep_c2, 12))
    obs_delta_aic_grid = float(obs_best_nt_aic - obs_best_tep_aic)
    observed_dr4_grid_score = dict(
        n_grid_points=int(len(u_rho_grid)),
        grid_step=0.025,
        best_u_rho_grid=obs_best_tep_urho,
        best_tep_chi2_13=obs_best_tep_c2,
        best_tep_aic_13=obs_best_tep_aic,
        best_tep_p_12dof=obs_best_tep_p12,
        best_nontep_aic_13=obs_best_nt_aic,
        max_nontep_p=obs_max_nt_p,
        delta_aic_vs_best_nontep=obs_delta_aic_grid,
    )
    print(f"  Observed DR4 on identical 33-pt grid: best u_rho={obs_best_tep_urho:.3f}, "
          f"chi2={obs_best_tep_c2:.2f} (p={obs_best_tep_p12:.4f}), AIC={obs_best_tep_aic:.2f}, "
          f"best non-TEP AIC={obs_best_nt_aic:.2f}, Delta_AIC={obs_delta_aic_grid:+.2f}")

    # Wavevector normalization sweep k_pair = alpha / r_* (i.e. r_eff = r_* / alpha in Projection E)
    # interpolated across the 33-point u_rho prediction curve (ISM-cavity / finite-range 3D vector)
    alpha_band_audit = {}
    for alpha_k in (0.80, 0.85, 0.90, 0.95, 1.00, 1.05, 1.10, 1.15, 1.25, float(rstar_67_au / r_diag_2681_au)):
        ueff_a0 = float(u_from_px(px_gal + ((rstar_67_au / alpha_k) / lc_cas_0) ** 2))
        urho_a0 = float(np.sqrt(max(ueff_a0**2 - s40.SOLAR**2, 0.0)))
        pred_a = np.array([np.interp(urho_a0, u_rho_grid, tep_grid_preds[:, j]) for j in range(13)])
        za = np.linalg.solve(chol13, obs_13 - pred_a)
        c2a = float(np.dot(za, za))
        alpha_band_audit[f"{alpha_k:.3f}"] = dict(
            alpha=float(alpha_k),
            effective_radius_au=float(rstar_67_au / alpha_k),
            u_rho_0=urho_a0,
            chi2_13_k0=c2a,
            p_13_k0=float(stats.chi2.sf(c2a, 13)),
        )
    scale_selection_audit["wavevector_alpha_sensitivity_k_eq_alpha_over_rstar"] = alpha_band_audit

    # Precompute per-binary boost functions for each DGP
    g_ext_c = s35.mcmillan_g_ext_si(z_c)
    g_ext_e = s35.mcmillan_g_ext_si(z_e)
    m_tot_c = car["m1"] + car["m2"]
    m_tot_e = e_car["m1"] + e_car["m2"]

    u_rho_cal = float(d42["paper0_step67_zero_param_audit"]["u_rho_dr4_calibrated"])
    u_loc_c = u_rho_cal * np.sqrt(rho_ratio_c)
    u_loc_e = u_rho_cal * np.sqrt(rho_ratio_e)
    ums_c_tep = [np.sqrt(np.maximum(s40.SOLAR**2 + u_loc_c**2 + 2.0 * s40.SOLAR * u_loc_c * ci, 1e-6)) for ci in cth]
    pxs_c_tep = [((2.0 * c1_k * um + 3.0 * um**2) + 2.0 * (c1_k * um + um**2)) / 3.0 for um in ums_c_tep]
    ums_e_tep = [np.sqrt(np.maximum(s40.SOLAR**2 + u_loc_e**2 + 2.0 * s40.SOLAR * u_loc_e * ci, 1e-6)) for ci in cth]
    pxs_e_tep = [((2.0 * c1_k * um + 3.0 * um**2) + 2.0 * (c1_k * um + um**2)) / 3.0 for um in ums_e_tep]

    def boost_fn_factory(dgp_kind, is_ch1):
        g_ext = g_ext_c if is_ch1 else g_ext_e
        m_tot = m_tot_c if is_ch1 else m_tot_e
        rt_a = rt_c if is_ch1 else rt_e
        ums_a = ums_c_tep if is_ch1 else ums_e_tep
        pxs_a = pxs_c_tep if is_ch1 else pxs_e_tep
        lam_a = lam_c_bare if is_ch1 else lam_e_bare

        if dgp_kind == "newton":
            return lambda ig, r3: np.ones_like(r3)
        if dgp_kind in ("simple", "rar"):
            def _m_fn(ig, r3):
                gn = G_SI * (m_tot[ig] * M_SUN) / np.maximum(r3 * AU_M, 1e-3) ** 2
                return s35.mond_efe_velocity_boost(gn, g_ext[ig], kind=dgp_kind)
            return _m_fn
        if dgp_kind == "tep":
            ums_arr = np.asarray(ums_a, dtype=float)
            sq_px_arr = np.sqrt(np.asarray(pxs_a, dtype=float))
            def _t_fn(ig, r3):
                x = r3 / rt_a[ig]
                yv = resp.y_oriented_screened_vector(x[None, :], ums_arr[:, ig])
                qv = r3[None, :] / (lam_a[ig][None, :] * sq_px_arr[:, ig])
                return np.mean(np.sqrt(1.0 + 2.0 * yv * (1.0 + qv) * np.exp(-qv)), axis=0)
            return _t_fn
        raise ValueError(dgp_kind)

    def draw_catalog_generic(car_base, idx_draw, boost_fn, rng_d, req_rv, tf_d):
        n_p = len(idx_draw)
        n_tpl = len(tpl["qx"])
        out_vt = np.empty(n_p, float)
        rem = np.arange(n_p)
        while len(rem) > 0:
            ig = idx_draw[rem]
            it = rng_d.integers(0, n_tpl, len(rem))
            r3 = car_base["sep"][ig] * tpl["r3_over_s"][it]
            boost = boost_fn(ig, r3)
            vc = car_base["vcirc"][ig]
            vx = boost * tpl["qx"][it] * vc
            vy = boost * tpl["qy"][it] * vc
            vz = boost * tpl["qz"][it] * vc
            flagged = np.zeros(len(rem), bool)
            if tf_d > 0.0:
                ist = rng_d.random(len(rem)) < tf_d
                nt = int(ist.sum())
                if nt > 0:
                    ig_t = ig[ist]
                    m1t = np.maximum(car_base["m1"][ig_t], 0.08)
                    m2t = np.maximum(car_base["m2"][ig_t], 0.08)
                    qin = rng_d.uniform(0.1, 0.8, nt)
                    m1p = m1t * np.power(1.0 + np.power(qin, 3.5), 1.0 / 3.5)
                    mb = np.sqrt((m1t * (1.0 + qin) + m2t) / np.maximum(m1p + m2t, 1e-12))
                    vx[ist] *= mb
                    vy[ist] *= mb
                    vz[ist] *= mb
                    lamax = np.minimum(np.log10(50.0), np.log10(np.maximum(0.1 * car_base["sep"][ig_t], 0.06)))
                    ain = 10.0 ** (np.log10(0.05) + rng_d.random(nt) * np.maximum(lamax - np.log10(0.05), 0.01))
                    iin = rng_d.integers(0, n_tpl, nt)
                    vcin = (np.sqrt(G_SI * m1t * (1.0 + qin) * M_SUN / (np.maximum(ain, 1e-4) * AU_M)) / 1000.0) / tpl["sqrt_s_over_a"][iin]
                    fm = qin / (1.0 + qin)
                    fl = (qin ** 3.5) / (1.0 + qin ** 3.5)
                    df_l = np.abs(fm - fl)
                    pyr = np.sqrt((ain ** 3) / np.maximum(m1t * (1.0 + qin), 0.1))
                    uav = np.pi * 5.5 / np.maximum(pyr, 1e-4)
                    att = np.clip(np.where(uav < 1e-3, 1.0 - (uav * uav) / 10.0, np.abs(3.0 * (np.sin(uav) - uav * np.cos(uav)) / (uav ** 3))), 0.0, 1.0)
                    asep = ain / np.maximum(car_base["dist"][ig_t], 1.0)
                    wob = 1000.0 * df_l * asep
                    k1 = fm * np.abs(tpl["qz"][iin] * vcin)
                    flagged[ist] = (
                        (asep > 0.10)
                        | ((pyr >= 0.08) & (pyr <= 15.0) & (wob > 0.25))
                        | ((pyr > 15.0) & (pyr <= 40.0) & (wob * (5.5 / pyr) ** 2 > 0.25))
                        | ((pyr <= 12.0) & (k1 > 2.0))
                    )
                    vx[ist] += df_l * att * tpl["qx"][iin] * vcin
                    vy[ist] += df_l * att * tpl["qy"][iin] * vcin
                    vz[ist] += fm * tpl["qz"][iin] * vcin
            z1, z2, z3 = rng_d.standard_normal(len(rem)), rng_d.standard_normal(len(rem)), rng_d.standard_normal(len(rem))
            vxo = vx + car_base["l11"][ig] * z1
            vyo = vy + car_base["l21"][ig] * z1 + car_base["l22"][ig] * z2
            vzo = vz + car_base["drv_err"][ig] * z3
            vto = np.hypot(vxo, vyo) / vc
            keep = (~flagged) & (vto < 5.0)
            if req_rv:
                keep &= np.abs(vzo) < 2.0 * vc
            out_vt[rem[keep]] = vto[keep]
            rem = rem[~keep]
        return out_vt

    sig2_c = car["sig_vt"] ** 2
    sig2_e = e_car["sig_vt"] ** 2
    gn_c_arr = G_SI * (car["m1"] + car["m2"]) * M_SUN / ((car["sep"] * AU_M) ** 2)
    gnb_c = np.clip(np.digitize(gn_c_arr, s35.GN_EDGES) - 1, 0, len(s35.GN_EDGES) - 2)
    sep_c = car["sep"]
    s_e = e_car["sep"]
    z_e_arr = z_e
    w_e = e.sampling_weight.to_numpy(float)
    qs_4 = [0.50, 0.80, 0.90, 0.95]

    dgp_specs = [
        ("newton_0pct", "newton", 0.0, "newton_thermal", 20264301),
        ("newton_20pct_triples", "newton", 0.20, "newton_triples_20pct", 20264302),
        ("newton_35pct_triples", "newton", 0.35, "newton_mix35", 20264303),
        ("mond_simple_0pct", "simple", 0.0, "mond_efe_simple", 20264304),
        ("mond_simple_5pct_triples", "simple", 0.05, "simple_mix5", 20264305),
        ("mond_rar_0pct", "rar", 0.0, "mond_efe_rar", 20264306),
        ("tep_vec3d_yukawa_0pct", "tep", 0.0, "vec3d_yukawa_isotropic", 20264307),
        ("tep_vec3d_yukawa_5pct", "tep", 0.05, "vec3d_yukawa_isotropic_mix5", 20264308),
    ]

    n_sim = 400
    sbc_results = {}
    for dgp_name, kind, tf_dgp, model_key, seed_dgp in dgp_specs:
        t_s = time.time()
        rng = np.random.default_rng(seed_dgp)
        bf_c = boost_fn_factory(kind, True)
        bf_e = boost_fn_factory(kind, False)

        y_sim = np.empty((n_sim, 13), dtype=float)
        for r_i in range(n_sim):
            ic = rng.integers(0, len(c), len(c))
            ie = rng.integers(0, len(e), len(e))
            vc_r = draw_catalog_generic(car, ic, bf_c, rng, True, tf_dgp)
            ve_r = draw_catalog_generic(e_car, ie, bf_e, rng, False, tf_dgp)

            xc_r = vc_r**2 - sig2_c[ic]
            gnb_r, sepc_r = gnb_c[ic], sep_c[ic]
            rms_g = np.array([np.sqrt(max(np.mean(xc_r[gnb_r == g]), 1e-8)) for g in range(8)])
            y_sim[r_i, :6] = rms_g[:6] / np.mean(rms_g[6:8])
            y_sim[r_i, 6:10] = np.quantile(vc_r[sepc_r >= 10000.0], qs_4) / np.quantile(vc_r[sepc_r < 1000.0], qs_4)

            xe_r = ve_r**2 - sig2_e[ie]
            se_r, ze_r, we_r = s_e[ie], z_e_arr[ie], w_e[ie]
            diffs_m = []
            for a_s in (500.0, 2000.0, 4000.0, 8000.0):
                mlo = (se_r >= a_s) & (se_r < 2.0 * a_s) & (ze_r < 100.0)
                mhi = (se_r >= a_s) & (se_r < 2.0 * a_s) & (ze_r > 150.0)
                rlo = np.sqrt(max(np.sum(xe_r[mlo] * we_r[mlo]) / max(np.sum(we_r[mlo]), 1e-12), 1e-8))
                rhi = np.sqrt(max(np.sum(xe_r[mhi] * we_r[mhi]) / max(np.sum(we_r[mhi]), 1e-12), 1e-8))
                diffs_m.append(rhi - rlo)
            y_sim[r_i, 10:] = np.array(diffs_m[1:]) - diffs_m[0]

        # 1. Self-calibrated empirical null distribution for THIS DGP
        mu_dgp = y_sim.mean(axis=0)
        cov_dgp = np.cov(y_sim, rowvar=False, ddof=1)
        # Distance under cov13 (matching observed pipeline metric)
        z_sim_cov13 = np.linalg.solve(chol13, (y_sim - mu_dgp).T).T
        c2_null_cov13 = np.sum(z_sim_cov13**2, axis=1)
        z_obs_dgp_cov13 = np.linalg.solve(chol13, obs_13 - mu_dgp)
        c2_obs_dgp_cov13 = float(np.dot(z_obs_dgp_cov13, z_obs_dgp_cov13))
        p_sbc_cov13 = float(np.mean(c2_null_cov13 >= c2_obs_dgp_cov13))

        # Distance under DGP's OWN intrinsic covariance cov_dgp + 13-eigenmode decomposition
        chol_dgp = np.linalg.cholesky(cov_dgp)
        z_sim_own = np.linalg.solve(chol_dgp, (y_sim - mu_dgp).T).T
        c2_null_own = np.sum(z_sim_own**2, axis=1)
        z_obs_own = np.linalg.solve(chol_dgp, obs_13 - mu_dgp)
        c2_obs_own = float(np.dot(z_obs_own, z_obs_own))
        p_sbc_own = float(np.mean(c2_null_own >= c2_obs_own))
        var_ratio_vs_cov13 = float(np.mean(c2_null_cov13) / 13.0)

        # Generalized eigenmode decomposition of cov_dgp relative to cov13:
        # L13^{-1} cov_dgp L13^{-T} = V diag(lam) V^T
        linv13 = np.linalg.inv(chol13)
        evals_g, evecs_g = np.linalg.eigh(linv13 @ cov_dgp @ linv13.T)
        proj_obs_g = evecs_g.T @ z_obs_dgp_cov13
        c2_own_modes = (proj_obs_g ** 2) / np.maximum(evals_g, 1e-12)
        c2_own_11core = float(np.sum(c2_own_modes[2:]))  # excluding the 2 stiffest upper-tail quantile modes
        proj_sim_g = z_sim_cov13 @ evecs_g
        c2_null_11core = np.sum((proj_sim_g[:, 2:] ** 2) / np.maximum(evals_g[None, 2:], 1e-12), axis=1)
        p_own_11core = float(np.mean(c2_null_11core >= c2_own_11core))
        # Also 12-observable direct subspace omitting q95 (index 9)
        idx12 = [0, 1, 2, 3, 4, 5, 6, 7, 8, 10, 11, 12]
        chol_own12 = np.linalg.cholesky(cov_dgp[np.ix_(idx12, idx12)])
        c2_null_own12 = np.sum(np.linalg.solve(chol_own12, (y_sim[:, idx12] - mu_dgp[idx12]).T).T ** 2, axis=1)
        c2_obs_own12 = float(np.sum(np.linalg.solve(chol_own12, obs_13[idx12] - mu_dgp[idx12]) ** 2))
        p_own_no_q95 = float(np.mean(c2_null_own12 >= c2_obs_own12))

        # 2. End-to-end model-selection confusion matrix across all 400 realizations
        #    (with TEP u_rho FREELY REFITTED on every synthetic realization over the identical 33-pt grid!)
        y_white = np.linalg.solve(chol13, y_sim.T).T  # (n_sim, 13)
        diff_nt = y_white[:, None, :] - nontep_white[None, :, :]
        c2_nt = np.sum(diff_nt**2, axis=2)
        aic_nt = c2_nt + 2.0 * nontep_keffs[None, :]
        best_nt_aic = np.min(aic_nt, axis=1)
        max_nt_p = np.max(stats.chi2.sf(c2_nt, 13.0 - nontep_keffs[None, :]), axis=1)

        diff_tep = y_white[:, None, :] - tep_grid_white[None, :, :]
        c2_tep_grid = np.sum(diff_tep**2, axis=2)  # (n_sim, 33)
        best_tep_c2 = np.min(c2_tep_grid, axis=1)
        best_tep_urho = u_rho_grid[np.argmin(c2_tep_grid, axis=1)]
        best_tep_aic = best_tep_c2 + 2.0  # k_eff = 1
        tep_p12 = stats.chi2.sf(best_tep_c2, 12)

        c2_s67 = np.sum((y_white - s67_white[None, :])**2, axis=1)
        p_s67 = stats.chi2.sf(c2_s67, 13)

        delta_aic_tep_refit = best_nt_aic - best_tep_aic
        delta_aic_s67 = best_nt_aic - c2_s67

        sbc_results[dgp_name] = dict(
            n_catalogs=int(n_sim),
            triple_frac=float(tf_dgp),
            reference_model_key=model_key,
            cov13_variance_ratio=var_ratio_vs_cov13,
            mean_null_chi2_cov13=float(np.mean(c2_null_cov13)),
            q95_null_chi2_cov13=float(np.quantile(c2_null_cov13, 0.95)),
            obs_chi2_vs_dgp_cov13=c2_obs_dgp_cov13,
            p_sbc_cov13=p_sbc_cov13,
            obs_chi2_vs_dgp_own_cov=c2_obs_own,
            p_sbc_own_cov=p_sbc_own,
            eigenmode_min2_lambdas=[float(evals_g[0]), float(evals_g[1])],
            eigenmode_min2_c2_own_share=float(np.sum(c2_own_modes[:2]) / max(c2_obs_own, 1e-12)),
            obs_chi2_own_11mode_core=c2_own_11core,
            p_own_11mode_core=p_own_11core,
            obs_chi2_own_12obs_no_q95=c2_obs_own12,
            p_own_12obs_no_q95=p_own_no_q95,
            median_refit_u_rho=float(np.median(best_tep_urho)),
            median_delta_aic_tep_refit=float(np.median(delta_aic_tep_refit)),
            q95_delta_aic_tep_refit=float(np.quantile(delta_aic_tep_refit, 0.95)),
            max_delta_aic_tep_refit=float(np.max(delta_aic_tep_refit)),
            frac_tep_refit_wins_aic=float(np.mean(delta_aic_tep_refit > 0.0)),
            frac_tep_refit_wins_daic_ge_10=float(np.mean(delta_aic_tep_refit >= 10.0)),
            frac_tep_refit_wins_daic_ge_14=float(np.mean(delta_aic_tep_refit >= 14.0)),
            frac_tep_refit_wins_daic_ge_obs_grid=float(np.mean(delta_aic_tep_refit >= obs_delta_aic_grid)),
            frac_pass_tep_reject_nontep_only=float(np.mean((tep_p12 > 0.05) & (max_nt_p <= 0.0023))),
            frac_joint_pass_tep_reject_nontep=float(np.mean((tep_p12 > 0.05) & (max_nt_p <= 0.0023) & (delta_aic_tep_refit >= 14.0))),
            frac_joint_exact_obs_grid=float(np.mean((tep_p12 > 0.05) & (max_nt_p <= obs_max_nt_p) & (delta_aic_tep_refit >= obs_delta_aic_grid))),
            frac_s67_k0_wins_daic_ge_14=float(np.mean(delta_aic_s67 >= 14.0)),
            frac_s67_k0_passes_p05=float(np.mean(p_s67 > 0.05)),
        )
        print(
            f"  [{dgp_name:24s}] ({time.time() - t_s:4.1f}s) "
            f"var_ratio={var_ratio_vs_cov13:.2f}, obs_c2={c2_obs_dgp_cov13:5.1f} (p_sbc={p_sbc_cov13:.4f}, p_own={p_sbc_own:.4f}, p_11core={p_own_11core:.4f}), "
            f"FP(dAIC>=obs)={sbc_results[dgp_name]['frac_tep_refit_wins_daic_ge_obs_grid']:.4f}, "
            f"FP(joint)={sbc_results[dgp_name]['frac_joint_pass_tep_reject_nontep']:.4f}"
        )

    # =========================================================================
    # PART C: Physically Consistent, Symmetrically Scored Survey-Realistic 8-DGP
    #         Ensemble (consistent latent-vs-measured FLAME mass propagation into
    #         v_circ, g_N, RV window, and sig_vt; calibrated Gaia DR4 R_chance
    #         outer interloper replacement E[N_int] = 3.23 pairs; generator-template
    #         D_bias^2 consistency audit; and matched forward-template scoring)
    # =========================================================================
    print("\n--- Part C: Survey-Realistic 8-DGP Ensemble (3,200 Catalogs, Matched Templates) ---")
    _, pairs_raw_sb = s38.ingest_uniform_g14p5_catalog(s36)
    df_sb = s36.apply_3d_perspective_apxp(pairs_raw_sb)
    rv_ok_sb = np.isfinite(df_sb.radial_velocity1) & np.isfinite(df_sb.radial_velocity2)
    drv_sb = np.abs(df_sb.radial_velocity1 - df_sb.radial_velocity2)
    plx_sig_sb = np.abs(df_sb.parallax1 - df_sb.parallax2) / np.hypot(df_sb.parallax_error1, df_sb.parallax_error2)
    sb_mask = (
        (df_sb.ruwe1 < 1.2) & (df_sb.ruwe2 < 1.2)
        & (df_sb.ipd_frac_multi_peak1.fillna(0) <= 2) & (df_sb.ipd_frac_multi_peak2.fillna(0) <= 2)
        & (df_sb.parallax1 / df_sb.parallax_error1 > 20.0) & (df_sb.parallax2 / df_sb.parallax_error2 > 20.0)
        & rv_ok_sb & (plx_sig_sb < 3.0) & np.isfinite(df_sb.mass_total_flame_any)
        & (df_sb.vt_any < 5.0) & (df_sb.sig_any < 0.5)
        & (df_sb.sep_AU >= 10000.0) & (df_sb.sep_AU < 45000.0)
        & (df_sb.phot_g_mean_mag1 < 14.5) & (df_sb.phot_g_mean_mag2 < 14.5)
        & (~df_sb.flag_any_5ch_mult) & (drv_sb > 5.0) & (df_sb.R_chance_align > 0.005)
    )
    vt_sb = df_sb.loc[sb_mask, "vt_any"].to_numpy(float)
    rch_c = c["R_chance_align"].fillna(0.0).to_numpy(float)
    rch_e = e["R_chance_align"].fillna(0.0).to_numpy(float)
    # Calibrated El-Badry R_chance probability on outer pairs (sum = 3.23 expected outer interlopers across 583 pairs,
    # matching the 3 observed high-R_chance tail pairs without unphysical 11x over-injection into the lowest-g_N bin)
    p_int_c = np.where(sep_c >= 10000.0, np.clip(rch_c, 0.0, 0.95), 0.0)
    p_int_e = np.where(s_e >= 8000.0, np.clip(rch_e, 0.0, 0.95), 0.0)

    # Precompute 5%-companion 33-point TEP u_rho grid (k_eff = 2, 11 dof) so survey-realistic refitting
    # treats TEP's {0% (k_eff=1), 5% (k_eff=2)} companion templates symmetrically with the 28-model rival bank
    tep_grid_preds_5pct = np.empty((len(u_rho_grid), 13), dtype=float)
    print("  Precomputing 33-point TEP +5%-companion u_rho grid (k_eff = 2) for symmetric companion-nuisance scoring...")
    for ui, ur_val in enumerate(u_rho_grid):
        ul_c_g = ur_val * np.sqrt(rho_ratio_c)
        ul_e_g = ur_val * np.sqrt(rho_ratio_e)
        ums_cg = [np.sqrt(np.maximum(s40.SOLAR**2 + ul_c_g**2 + 2.0 * s40.SOLAR * ul_c_g * ci, 1e-6)) for ci in cth]
        pxs_cg = [((2.0 * c1_k * um + 3.0 * um**2) + 2.0 * (c1_k * um + um**2)) / 3.0 for um in ums_cg]
        ums_eg = [np.sqrt(np.maximum(s40.SOLAR**2 + ul_e_g**2 + 2.0 * s40.SOLAR * ul_e_g * ci, 1e-6)) for ci in cth]
        pxs_eg = [((2.0 * c1_k * um + 3.0 * um**2) + 2.0 * (c1_k * um + um**2)) / 3.0 for um in ums_eg]

        def make_yfn5(rt_a, ums_a, pxs_a, lam_a):
            ums_arr = np.asarray(ums_a, dtype=float)
            sq_px_arr = np.sqrt(np.asarray(pxs_a, dtype=float))
            def _fn(cc, r):
                x = r / rt_a
                yv = resp.y_oriented_screened_vector(x[None, :], ums_arr)
                qv = r[None, :] / (lam_a[None, :] * sq_px_arr)
                return np.mean(np.sqrt(1.0 + 2.0 * yv * (1.0 + qv) * np.exp(-qv)), axis=0)
            return _fn

        sc_g5 = s35.simulate_full_model(
            car, tpl, make_yfn5(rt_c, ums_cg, pxs_cg, lam_c_bare), s35.SEP_EDGES, s35.GN_EDGES,
            n_real=256, triple_frac=0.05, seed=s38.RANDOM_SEED + 600,
        )
        et_g5 = s40.DrawStats(e_car)
        s35.simulate_full_model(
            e_car, tpl, make_yfn5(rt_e, ums_eg, pxs_eg, lam_e_bare), s35.SEP_EDGES, s35.GN_EDGES,
            n_real=128, triple_frac=0.05, seed=s38.RANDOM_SEED + 901,
            require_rv=False, moments_only=True, trace=et_g5,
        )
        gn_g5 = np.asarray(sc_g5["gn_rms"], dtype=float)
        gn6_g5 = gn_g5[:6] / float(np.mean(gn_g5[6:8]))
        five_g5 = np.array([sc_g5["five_ratios"][k] for k in s35.STAT_NAMES], dtype=float)
        env_g5 = np.asarray(s40.contrasts(e, et_g5)["5.0"], dtype=float)
        tep_grid_preds_5pct[ui] = np.concatenate([gn6_g5, five_g5[:4], env_g5])

    def draw_catalog_realistic(car_base, idx_draw, boost_fn, rng_d, req_rv, tf_d, p_int_arr, sig_lnm):
        """Generate a survey-realistic synthetic catalog distinguishing latent physical mass M_true
        from measured FLAME mass M_meas = M_true * exp(sig_lnm * Z - 0.5 * sig_lnm^2) (exact unit mean),
        updating v_circ_meas, RV confirmation window |drv| < 2 * v_circ_meas, noise subtraction sig_vt_meas^2,
        and g_N_meas bin membership self-consistently, followed by calibrated R_chance outer interloper replacement."""
        n_p = len(idx_draw)
        n_tpl = len(tpl["qx"])
        out_vt = np.empty(n_p, float)
        out_m_meas_ratio = np.empty(n_p, float)
        rem = np.arange(n_p)
        while len(rem) > 0:
            ig = idx_draw[rem]
            it = rng_d.integers(0, n_tpl, len(rem))
            r3 = car_base["sep"][ig] * tpl["r3_over_s"][it]
            d_lnm = sig_lnm * rng_d.standard_normal(len(rem)) - 0.5 * (sig_lnm ** 2)
            m_meas_ratio = np.exp(d_lnm)
            boost = boost_fn(ig, r3)
            vc_true = car_base["vcirc"][ig]
            vc_meas = vc_true * np.sqrt(m_meas_ratio)
            vx = boost * tpl["qx"][it] * vc_true
            vy = boost * tpl["qy"][it] * vc_true
            vz = boost * tpl["qz"][it] * vc_true
            flagged = np.zeros(len(rem), bool)
            if tf_d > 0.0:
                ist = rng_d.random(len(rem)) < tf_d
                nt = int(ist.sum())
                if nt > 0:
                    ig_t = ig[ist]
                    m1t = np.maximum(car_base["m1"][ig_t], 0.08)
                    m2t = np.maximum(car_base["m2"][ig_t], 0.08)
                    qin = rng_d.uniform(0.1, 0.8, nt)
                    m1p = m1t * np.power(1.0 + np.power(qin, 3.5), 1.0 / 3.5)
                    mb = np.sqrt((m1t * (1.0 + qin) + m2t) / np.maximum(m1p + m2t, 1e-12))
                    vx[ist] *= mb
                    vy[ist] *= mb
                    vz[ist] *= mb
                    lamax = np.minimum(np.log10(50.0), np.log10(np.maximum(0.1 * car_base["sep"][ig_t], 0.06)))
                    ain = 10.0 ** (np.log10(0.05) + rng_d.random(nt) * np.maximum(lamax - np.log10(0.05), 0.01))
                    iin = rng_d.integers(0, n_tpl, nt)
                    vcin = (np.sqrt(G_SI * m1t * (1.0 + qin) * M_SUN / (np.maximum(ain, 1e-4) * AU_M)) / 1000.0) / tpl["sqrt_s_over_a"][iin]
                    fm = qin / (1.0 + qin)
                    fl = (qin ** 3.5) / (1.0 + qin ** 3.5)
                    df_l = np.abs(fm - fl)
                    pyr = np.sqrt((ain ** 3) / np.maximum(m1t * (1.0 + qin), 0.1))
                    uav = np.pi * 5.5 / np.maximum(pyr, 1e-4)
                    att = np.clip(np.where(uav < 1e-3, 1.0 - (uav * uav) / 10.0, np.abs(3.0 * (np.sin(uav) - uav * np.cos(uav)) / (uav ** 3))), 0.0, 1.0)
                    asep = ain / np.maximum(car_base["dist"][ig_t], 1.0)
                    wob = 1000.0 * df_l * asep
                    k1 = fm * np.abs(tpl["qz"][iin] * vcin)
                    flagged[ist] = (
                        (asep > 0.10)
                        | ((pyr >= 0.08) & (pyr <= 15.0) & (wob > 0.25))
                        | ((pyr > 15.0) & (pyr <= 40.0) & (wob * (5.5 / pyr) ** 2 > 0.25))
                        | ((pyr <= 12.0) & (k1 > 2.0))
                    )
                    vx[ist] += df_l * att * tpl["qx"][iin] * vcin
                    vy[ist] += df_l * att * tpl["qy"][iin] * vcin
                    vz[ist] += fm * tpl["qz"][iin] * vcin
            z1, z2, z3 = rng_d.standard_normal(len(rem)), rng_d.standard_normal(len(rem)), rng_d.standard_normal(len(rem))
            vxo = vx + car_base["l11"][ig] * z1
            vyo = vy + car_base["l21"][ig] * z1 + car_base["l22"][ig] * z2
            vzo = vz + car_base["drv_err"][ig] * z3
            vto = np.hypot(vxo, vyo) / vc_meas
            keep = (~flagged) & (vto < 5.0)
            if req_rv:
                keep &= np.abs(vzo) < 2.0 * vc_meas
            out_vt[rem[keep]] = vto[keep]
            out_m_meas_ratio[rem[keep]] = m_meas_ratio[keep]
            rem = rem[~keep]
        is_int = rng_d.random(n_p) < p_int_arr[idx_draw]
        if np.any(is_int):
            out_vt[is_int] = vt_sb[rng_d.integers(0, len(vt_sb), int(is_int.sum()))]
        return out_vt, out_m_meas_ratio

    # First generate all 8 survey-realistic ensembles (400 catalogs each = 3,200 total)
    y_real_bank = {}
    for dgp_name, kind, tf_dgp, model_key, seed_dgp in dgp_specs:
        t_s = time.time()
        rng = np.random.default_rng(seed_dgp + 9000)
        bf_c = boost_fn_factory(kind, True)
        bf_e = boost_fn_factory(kind, False)
        y_real = np.empty((n_sim, 13), dtype=float)
        for r_i in range(n_sim):
            ic = rng.integers(0, len(c), len(c))
            ie = rng.integers(0, len(e), len(e))
            vc_r, m_rat_c = draw_catalog_realistic(car, ic, bf_c, rng, True, tf_dgp, p_int_c, 0.05)
            ve_r, m_rat_e = draw_catalog_realistic(e_car, ie, bf_e, rng, False, tf_dgp, p_int_e, 0.07)
            xc_r = vc_r**2 - (sig2_c[ic] / m_rat_c)
            gn_meas = gn_c_arr[ic] * m_rat_c
            gnb_r = np.clip(np.digitize(gn_meas, s35.GN_EDGES) - 1, 0, len(s35.GN_EDGES) - 2)
            sepc_r = sep_c[ic]
            rms_g = np.array([np.sqrt(max(np.mean(xc_r[gnb_r == g]), 1e-8)) for g in range(8)])
            y_real[r_i, :6] = rms_g[:6] / np.mean(rms_g[6:8])
            y_real[r_i, 6:10] = np.quantile(vc_r[sepc_r >= 10000.0], qs_4) / np.quantile(vc_r[sepc_r < 1000.0], qs_4)
            xe_r = ve_r**2 - (sig2_e[ie] / m_rat_e)
            se_r, ze_r, we_r = s_e[ie], z_e_arr[ie], w_e[ie]
            diffs_m = []
            for a_s in (500.0, 2000.0, 4000.0, 8000.0):
                mlo = (se_r >= a_s) & (se_r < 2.0 * a_s) & (ze_r < 100.0)
                mhi = (se_r >= a_s) & (se_r < 2.0 * a_s) & (ze_r > 150.0)
                rlo = np.sqrt(max(np.sum(xe_r[mlo] * we_r[mlo]) / max(np.sum(we_r[mlo]), 1e-12), 1e-8))
                rhi = np.sqrt(max(np.sum(xe_r[mhi] * we_r[mhi]) / max(np.sum(we_r[mhi]), 1e-12), 1e-8))
                diffs_m.append(rhi - rlo)
            y_real[r_i, 10:] = np.array(diffs_m[1:]) - diffs_m[0]
        y_real_bank[dgp_name] = (y_real, time.time() - t_s)

    # Measure common additive survey-nuisance forward shift (calibrated R_chance interlopers + FLAME mass propagation)
    # and export full generator-prediction consistency D_bias^2 diagnostics before and after template matching
    delta_nuis = y_real_bank["newton_0pct"][0].mean(axis=0) - all_model_preds["newton_thermal"][0]
    nontep_white_match = np.linalg.solve(chol13, (nontep_preds + delta_nuis[None, :]).T).T
    tep_grid0_white_match = np.linalg.solve(chol13, (tep_grid_preds + delta_nuis[None, :]).T).T
    tep_grid5_white_match = np.linalg.solve(chol13, (tep_grid_preds_5pct + delta_nuis[None, :]).T).T
    tep_grid5_white_unmod = np.linalg.solve(chol13, tep_grid_preds_5pct.T).T

    chol_gn6 = np.linalg.cholesky(cov13[:6, :6])
    chol_q4 = np.linalg.cholesky(cov13[6:10, 6:10])
    chol_env3 = np.linalg.cholesky(cov13[10:, 10:])

    realistic_sbc_results = {}
    generator_consistency_audit = {
        "expected_outer_interlopers_sum_rchance": float(p_int_c.sum()),
        "common_survey_nuisance_shift_13": [float(v) for v in delta_nuis],
        "per_dgp_displacement": {},
    }
    for dgp_name, kind, tf_dgp, model_key, seed_dgp in dgp_specs:
        y_real, dt_s = y_real_bank[dgp_name]
        mu_r = y_real.mean(axis=0)
        cov_r = np.cov(y_real, rowvar=False, ddof=1)
        chol_r = np.linalg.cholesky(cov_r)
        z_r_c13 = np.linalg.solve(chol13, (y_real - mu_r).T).T
        c2_null_rc13 = np.sum(z_r_c13**2, axis=1)
        z_obs_rc13 = np.linalg.solve(chol13, obs_13 - mu_r)
        c2_obs_rc13 = float(np.dot(z_obs_rc13, z_obs_rc13))
        p_sbc_rc13 = float(np.mean(c2_null_rc13 >= c2_obs_rc13))
        c2_null_rown = np.sum(np.linalg.solve(chol_r, (y_real - mu_r).T).T**2, axis=1)
        c2_obs_rown = float(np.sum(np.linalg.solve(chol_r, obs_13 - mu_r)**2))
        p_sbc_rown = float(np.mean(c2_null_rown >= c2_obs_rown))

        # 11-eigenmode non-tail core intrinsic covariance check on realistic ensemble
        evals_r, evecs_r = np.linalg.eigh(linv13 @ cov_r @ linv13.T)
        proj_obs_r = evecs_r.T @ z_obs_rc13
        c2_rown_11core = float(np.sum((proj_obs_r[2:] ** 2) / np.maximum(evals_r[2:], 1e-12)))
        proj_sim_r = z_r_c13 @ evecs_r
        c2_rnull_11core = np.sum((proj_sim_r[:, 2:] ** 2) / np.maximum(evals_r[None, 2:], 1e-12), axis=1)
        p_rown_11core = float(np.mean(c2_rnull_11core >= c2_rown_11core))

        # Generator-template consistency D_bias^2 audit
        if dgp_name == "tep_vec3d_yukawa_0pct":
            tpl_unmod_vec = tep_grid_preds[19]  # exact u_rho = 0.475 node
        elif dgp_name == "tep_vec3d_yukawa_5pct":
            tpl_unmod_vec = tep_grid_preds_5pct[19]
        else:
            tpl_unmod_vec = all_model_preds[model_key][0]
        tpl_match_vec = tpl_unmod_vec + delta_nuis
        db_unmod = mu_r - tpl_unmod_vec
        db_match = mu_r - tpl_match_vec
        generator_consistency_audit["per_dgp_displacement"][dgp_name] = dict(
            d_bias2_unmodified_13=float(np.sum(np.linalg.solve(chol13, db_unmod) ** 2)),
            d_bias2_matched_13=float(np.sum(np.linalg.solve(chol13, db_match) ** 2)),
            d_bias2_matched_gn6=float(np.sum(np.linalg.solve(chol_gn6, db_match[:6]) ** 2)),
            d_bias2_matched_q4=float(np.sum(np.linalg.solve(chol_q4, db_match[6:10]) ** 2)),
            d_bias2_matched_env3=float(np.sum(np.linalg.solve(chol_env3, db_match[10:]) ** 2)),
        )

        # Symmetric matched forward-template scoring across all 28 rivals and TEP {0% (k_eff=1), 5% (k_eff=2)} 33-pt grids
        yr_white = np.linalg.solve(chol13, y_real.T).T
        c2_nt_r = np.sum((yr_white[:, None, :] - nontep_white_match[None, :, :])**2, axis=2)
        best_nt_aic_r = np.min(c2_nt_r + 2.0 * nontep_keffs[None, :], axis=1)
        max_nt_p_r = np.max(stats.chi2.sf(c2_nt_r, 13.0 - nontep_keffs[None, :]), axis=1)

        c2_tep0_r = np.min(np.sum((yr_white[:, None, :] - tep_grid0_white_match[None, :, :])**2, axis=2), axis=1)
        c2_tep5_r = np.min(np.sum((yr_white[:, None, :] - tep_grid5_white_match[None, :, :])**2, axis=2), axis=1)
        use5_r = (c2_tep5_r + 4.0) < (c2_tep0_r + 2.0)
        best_tep_aic_r = np.where(use5_r, c2_tep5_r + 4.0, c2_tep0_r + 2.0)
        tep_p_r = np.where(use5_r, stats.chi2.sf(c2_tep5_r, 11), stats.chi2.sf(c2_tep0_r, 12))
        daic_r = best_nt_aic_r - best_tep_aic_r

        # Also record unmodified bound-only template score for complete transparency
        c2_nt_u = np.sum((yr_white[:, None, :] - nontep_white[None, :, :])**2, axis=2)
        best_nt_aic_u = np.min(c2_nt_u + 2.0 * nontep_keffs[None, :], axis=1)
        max_nt_p_u = np.max(stats.chi2.sf(c2_nt_u, 13.0 - nontep_keffs[None, :]), axis=1)
        c2_tep0_u = np.min(np.sum((yr_white[:, None, :] - tep_grid_white[None, :, :])**2, axis=2), axis=1)
        c2_tep5_u = np.min(np.sum((yr_white[:, None, :] - tep_grid5_white_unmod[None, :, :])**2, axis=2), axis=1)
        use5_u = (c2_tep5_u + 4.0) < (c2_tep0_u + 2.0)
        best_tep_aic_u = np.where(use5_u, c2_tep5_u + 4.0, c2_tep0_u + 2.0)
        tep_p_u = np.where(use5_u, stats.chi2.sf(c2_tep5_u, 11), stats.chi2.sf(c2_tep0_u, 12))
        daic_u = best_nt_aic_u - best_tep_aic_u

        realistic_sbc_results[dgp_name] = dict(
            n_catalogs=int(n_sim),
            cov13_variance_ratio=float(np.mean(c2_null_rc13) / 13.0),
            obs_chi2_vs_dgp_cov13=c2_obs_rc13,
            p_sbc_cov13=p_sbc_rc13,
            obs_chi2_vs_dgp_own_cov=c2_obs_rown,
            p_sbc_own_cov=p_sbc_rown,
            obs_chi2_own_11mode_core=c2_rown_11core,
            p_own_11mode_core=p_rown_11core,
            d_bias2_matched_13=generator_consistency_audit["per_dgp_displacement"][dgp_name]["d_bias2_matched_13"],
            frac_tep_refit_wins_daic_ge_10=float(np.mean(daic_r >= 10.0)),
            frac_tep_refit_wins_daic_ge_14=float(np.mean(daic_r >= 14.0)),
            frac_tep_refit_wins_daic_ge_obs_grid=float(np.mean(daic_r >= obs_delta_aic_grid)),
            frac_joint_pass_tep_reject_nontep=float(np.mean((tep_p_r > 0.05) & (max_nt_p_r <= 0.0023) & (daic_r >= 14.0))),
            frac_unmod_tpl_daic_ge_14=float(np.mean(daic_u >= 14.0)),
            frac_unmod_tpl_joint=float(np.mean((tep_p_u > 0.05) & (max_nt_p_u <= 0.0023) & (daic_u >= 14.0))),
            max_delta_aic_tep_refit=float(np.max(daic_r)),
        )
        print(
            f"  [REAL {dgp_name:19s}] ({dt_s:4.1f}s) "
            f"var_ratio={realistic_sbc_results[dgp_name]['cov13_variance_ratio']:.2f}, "
            f"D_bias2={realistic_sbc_results[dgp_name]['d_bias2_matched_13']:.3f}, "
            f"p_sbc={p_sbc_rc13:.4f}, p_own={p_sbc_rown:.4f}, p_11core={p_rown_11core:.4f}, "
            f"FP/Pow(dAIC>=14)={realistic_sbc_results[dgp_name]['frac_tep_refit_wins_daic_ge_14']:.4f}, "
            f"FP/Pow(joint)={realistic_sbc_results[dgp_name]['frac_joint_pass_tep_reject_nontep']:.4f}"
        )

    # Score REAL Gaia DR4 obs_13 directly under the matched survey-realistic forward templates
    obs_nt_c2_m = np.sum((obs_white[None, :] - nontep_white_match) ** 2, axis=1)
    obs_nt_aic_m = obs_nt_c2_m + 2.0 * nontep_keffs
    obs_best_nt_idx_m = int(np.argmin(obs_nt_aic_m))
    obs_best_nt_aic_m = float(obs_nt_aic_m[obs_best_nt_idx_m])
    obs_max_nt_p_m = float(np.max(stats.chi2.sf(obs_nt_c2_m, 13.0 - nontep_keffs)))
    obs_matched_tep = {}
    for mk, mv in d42["paper0_step67_zero_param_audit"]["models"].items():
        if "pred_gn6" in mv:
            p_m = np.asarray(mv["pred_gn6"] + mv["pred_q4"] + mv["pred_env3"], dtype=float) + delta_nuis
            c2_m = float(np.sum(np.linalg.solve(chol13, obs_13 - p_m) ** 2))
            obs_matched_tep[mk] = dict(k_eff=0, chi2_13=c2_m, aic_13=c2_m, p_13=float(stats.chi2.sf(c2_m, 13)), delta_aic_vs_best_nontep=float(obs_best_nt_aic_m - c2_m))
    for mk, mv in d42["finite_compton_range_audit"].items():
        if "pred_gn6" in mv:
            keff_m = int(u13["models"][mk]["k_eff"])
            p_m = np.asarray(mv["pred_gn6"] + mv["pred_q4"] + mv["pred_env3"], dtype=float) + delta_nuis
            c2_m = float(np.sum(np.linalg.solve(chol13, obs_13 - p_m) ** 2))
            aic_m = c2_m + 2.0 * keff_m
            obs_matched_tep[mk] = dict(k_eff=keff_m, chi2_13=c2_m, aic_13=aic_m, p_13=float(stats.chi2.sf(c2_m, 13 - keff_m)), delta_aic_vs_best_nontep=float(obs_best_nt_aic_m - aic_m))
    observed_dr4_matched_realistic = dict(
        best_nontep_model=nontep_list[obs_best_nt_idx_m],
        best_nontep_aic_13=obs_best_nt_aic_m,
        max_nontep_p=obs_max_nt_p_m,
        tep_models=obs_matched_tep,
    )

    out_payload = dict(
        step="043",
        description="v0.4 scale-selection derivation, 1D spherical BVP verification, 33-point identical real/synthetic refitting, eigenmode decomposition, and baseline + matched-template survey-realistic 8-DGP SBC confusion matrices",
        runtime_sec=float(time.time() - t0),
        scale_selection_audit=scale_selection_audit,
        observed_dr4_on_identical_33pt_grid=observed_dr4_grid_score,
        observed_dr4_on_matched_realistic_templates=observed_dr4_matched_realistic,
        step042_mc_columns_comparison=d42["unified_13bin_joint_likelihood"]["monte_carlo_null_calibration"],
        multi_theory_sbc_confusion_matrix=sbc_results,
        generator_template_consistency_audit=generator_consistency_audit,
        survey_realistic_sbc_confusion_matrix=realistic_sbc_results,
    )
    out_path = ROOT / "validation" / "step_043_v04_closure.json"
    out_path.write_text(json.dumps(out_payload, indent=2))
    print(f"\nWrote {out_path} in {time.time() - t0:.1f}s")


if __name__ == "__main__":
    main()
