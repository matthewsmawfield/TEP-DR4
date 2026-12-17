#!/usr/bin/env python3
"""
Step 006: Audit and Systematic Analysis for TEP-WB

This script acts as the final sanity check on the derived astrophysical parameters.

Scientific Rationale:
If the TEP transition radius (R_s) derived from the kinematic data is physically meaningful, 
it should correspond to a physically sensible critical density scale. 
This audit evaluates the implied density of the binary system at the transition point,

rho_c = M_total / Volume_of_sphere(R_s)

Additionally, the methodology double-checks the basic population demographics (Disk vs Halo) to ensure the 
metallicity bias correction used in step 002 was applied to a sample that behaves as expected 
astrophysically (i.e., Halo stars should be systematically bluer/metal-poor for a given absolute magnitude).
"""

import sys
import os
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt

PROJECT_ROOT = Path(__file__).resolve().parent.parent.parent
sys.path.insert(0, str(PROJECT_ROOT))
from scripts.utils.logger import TEPLogger, set_step_logger, print_status

# Set publication-quality matplotlib defaults
plt.rcParams.update({
    'font.size': 8,
    'font.family': 'serif',
    'font.serif': ['Georgia', 'Times New Roman', 'serif'],
    'axes.labelsize': 9,
    'axes.titlesize': 10,
    'xtick.labelsize': 7,
    'ytick.labelsize': 7,
    'legend.fontsize': 7,
    'figure.dpi': 300,
    'savefig.dpi': 600,
    'savefig.bbox': 'tight'
})

def perform_audit():
    print_status("Initializing Audit Analysis", "TITLE")
    
    input_path = PROJECT_ROOT / "data" / "processed" / "kinematic_results.parquet"
    if not input_path.exists():
        print_status("Data missing.", "ERROR")
        sys.exit(1)
        
    df = pd.read_parquet(input_path)
    
    summary_path = PROJECT_ROOT / "results" / "outputs" / "003_screening_fit_summary.csv"
    if not summary_path.exists():
        print_status("Screening fit summary missing. Run step_003 first.", "ERROR")
        sys.exit(1)

    fit_summary = pd.read_csv(summary_path)
    
    # Guard against empty or malformed fit summary
    if len(fit_summary) == 0 or 'r_s_au' not in fit_summary.columns:
        print_status("Screening fit summary is empty or missing required columns. Run step_003 first.", "ERROR")
        sys.exit(1)
    
    # 1. Critical Density Check
    # The derived global transition radius is read directly from step_003 output.
    Rs_au = float(fit_summary.loc[0, 'r_s_au'])
    Rs_cm = Rs_au * 1.495978707e13
    M_sol_g = 1.98847e33
    
    med_mass = df['mass_total'].median()
    print_status(f"Median Total Mass: {med_mass:.2f} M_sun", "INFO")
    
    # Vol = 4/3 * pi * r^3
    vol = (4/3) * np.pi * Rs_cm**3
    mass_g = med_mass * M_sol_g
    rho_c = mass_g / vol
    
    print_status(f"Implied Critical Density (at Rs={Rs_au:.0f} AU): {rho_c:.3e} g/cm^3", "RESULT")
    
    # 2. Population Demographics Check
    print_status("Assessing color-magnitude distributions to verify the expected photometric properties of the halo and disk populations.", "PROCESS")
    figures_dir = PROJECT_ROOT / "results" / "figures"
    figures_dir.mkdir(parents=True, exist_ok=True)
    
    mask_low_z = np.abs(df['Z_gc']) < 0.1 # Inner Disk
    mask_high_z = np.abs(df['Z_gc']) > 0.15 # Halo / Thick Disk
    
    disk = df[mask_low_z]
    halo = df[mask_high_z]
    
    print_status(f"Disk sample: {len(disk)}", "INFO")
    print_status(f"Halo sample: {len(halo)}", "INFO")
    
    # Verify the core assumption of the step 002 metallicity correction:
    # Are the Halo stars genuinely bluer than Disk stars at a given absolute magnitude?
    if 'bp_rp1' in df.columns:
        plt.figure(figsize=(10, 8))
        
        plt.scatter(halo['bp_rp1'], halo['Mg1'], s=1, color='#6A5ACD', alpha=0.5, label='Halo (|Z|>150pc)')  # SlateBlue
        plt.scatter(disk['bp_rp1'], disk['Mg1'], s=1, color='#4682B4', alpha=0.1, label='Disk (|Z|<100pc)')  # SteelBlue
        
        plt.gca().invert_yaxis()
        plt.xlabel('Bp - Rp (Color)')
        plt.ylabel('M_G (Absolute Magnitude)')
        plt.title('CMD: Disk vs Halo Populations')
        plt.legend()
        plt.grid(True, alpha=0.3)
        
        fig_path = figures_dir / "006_cmd_audit.png"
        plt.savefig(fig_path, dpi=300)
        print_status(f"Saved CMD audit to {fig_path}", "SUCCESS")
        
        # Check median color in a standard MS slice (Mg between 5 and 8)
        mask_mag = (disk['Mg1'] > 5) & (disk['Mg1'] < 8)
        med_color_disk = disk[mask_mag]['bp_rp1'].median()
        
        mask_mag_h = (halo['Mg1'] > 5) & (halo['Mg1'] < 8)
        med_color_halo = halo[mask_mag_h]['bp_rp1'].median()
        
        print_status(f"Median Color (5<Mg<8) Disk: {med_color_disk:.3f}", "INFO")
        print_status(f"Median Color (5<Mg<8) Halo: {med_color_halo:.3f}", "INFO")
        
        if med_color_halo < med_color_disk:
            print_status("Halo is Bluer -> Consistent with lower metallicity. Step 002 mass correction is physically justified.", "SUCCESS")
        else:
            print_status(f"Halo color ({med_color_halo}) >= Disk color ({med_color_disk})? Unexpected.", "WARNING")

    # 3. Cross-release paired validation. Because the DR4 validation catalogue is
    # constructed by re-measuring the same wide-angle DR3 systems, the paired deltas
    # isolate the effect of the 66-month baseline without changing the underlying
    # stellar population. The comparison uses the uncorrected DR4 velocity for the
    # measurement-level comparison and the de-biased DR4 velocity to quantify the
    # noise-rectification correction applied in step_002.
    legacy_index_col = 'legacy_row_index' if 'legacy_row_index' in df.columns else None
    wb_kin_path = Path(os.environ.get("TEP_WB_ROOT", PROJECT_ROOT.parent / "TEP-WB")) / "data" / "processed" / "kinematic_results.parquet"
    if legacy_index_col and wb_kin_path.exists():
        print_status("Performing paired DR3-to-DR4 cross-release validation...", "PROCESS")
        old = pd.read_parquet(wb_kin_path)
        paired = df.set_index(legacy_index_col).join(
            old[[
                'sep_AU', 'mass_total', 'v_circ_newton', 'v_tan_rel_kms', 'v_tilde',
                'pmra_error1', 'pmdec_error1', 'pmra_error2', 'pmdec_error2',
            ]],
            how='inner',
            rsuffix='_dr3',
        )
        if len(paired) > 10:
            import json
            out = {
                'n_paired_systems': int(len(paired)),
                'median_separation_ratio_dr4_dr3': float((paired['sep_AU'] / paired['sep_AU_dr3']).median()),
                'median_mass_ratio_dr4_dr3': float((paired['mass_total'] / paired['mass_total_dr3']).median()),
                'median_vcirc_ratio_dr4_dr3': float((paired['v_circ_newton'] / paired['v_circ_newton_dr3']).median()),
                'median_vtan_uncorrected_ratio_dr4_dr3': float((paired['v_tan_rel_uncorrected_kms'] / paired['v_tan_rel_kms_dr3']).median()),
                'median_vtan_debiased_ratio_dr4_dr3': float((paired['v_tan_rel_kms'] / paired['v_tan_rel_kms_dr3']).median()),
                'median_vtilde_uncorrected_ratio_dr4_dr3': float((paired['v_tilde_uncorrected'] / paired['v_tilde_dr3']).median()),
                'median_vtilde_debiased_ratio_dr4_dr3': float((paired['v_tilde'] / paired['v_tilde_dr3']).median()),
                'median_pm_error_ratio_component1': float(
                    (np.sqrt(paired['pmra_error1']**2 + paired['pmdec_error1']**2)
                     / np.sqrt(paired['pmra_error1_dr3']**2 + paired['pmdec_error1_dr3']**2)).median()
                ),
                'median_pm_error_ratio_component2': float(
                    (np.sqrt(paired['pmra_error2']**2 + paired['pmdec_error2']**2)
                     / np.sqrt(paired['pmra_error2_dr3']**2 + paired['pmdec_error2_dr3']**2)).median()
                ),
                'median_noise_to_vcirc_dr4': float(paired['noise_to_vcirc'].median()),
                'negative_debiased_fraction_dr4': float(paired['v_debiased_negative_flag'].mean()),
            }
            out_path = PROJECT_ROOT / "results" / "outputs" / "step_006_dr3_dr4_crossrelease_validation.json"
            out_path.parent.mkdir(parents=True, exist_ok=True)
            with open(out_path, 'w') as f:
                json.dump(out, f, indent=2)
            print_status(
                f"Cross-release validation: median proper-motion error ratio DR4/DR3 = {out['median_pm_error_ratio_component1']:.3f}; saved {out_path}",
                "SUCCESS",
            )
        else:
            print_status("Insufficient paired systems for cross-release validation.", "WARNING")

if __name__ == "__main__":
    log_dir = PROJECT_ROOT / "logs"
    log_dir.mkdir(parents=True, exist_ok=True)
    logger = TEPLogger("step_006", str(log_dir / "step_006_audit_analysis.log"))
    set_step_logger(logger)

    perform_audit()
