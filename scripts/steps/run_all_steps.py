#!/usr/bin/env python3
"""
TEP-DR4: Full Analysis Pipeline

Executes the complete Gaia DR4 epoch astrometry analysis pipeline.

Pipeline Blocks:
  Block 0 (Steps 000-004): Data Ingestion
    - Gaia DR4 catalogue ingestion via ADQL
    - Sample selection and quality cuts
    - Kinematic analysis with 3D velocity deprojection
    - Screening transition fit and model comparison
    - Sample characterization

  Block I (Steps 005-009): Wide-Binary Screening Transition
    - Environmental modulation test (|Z| stratification)
    - Audit, supplemental controls, injection-recovery
    - Advanced diagnostics (triple contamination, fine stratification)

  Block Ib (Steps 026-038): Stratified & Expanded DR4 Validation
    - Chance-alignment selection-function correction
    - Noise-corrected second-moment screening analysis
    - Independent radial-velocity confirmation
    - Matched environmental onset diagnostic
    - Selection-aware orbital forward control
    - Embedded two-branch operator forward validation
    - Environmental forward control, expanded RV & spectroscopic calibration,
      full-archive QSO acceleration census, and unified multi-model validation

  Block II (Steps 010-014): Epoch Astrometry Temporal Shear
    - DR4 epoch astrometry time-series ingestion
    - Per-epoch residual analysis and temporal shear extraction
    - Cross-source coherence and proper-time signature tests

  Block III (Steps 015-019): Solar-System and Exoplanet Channels
    - Minor-planet astrometry: weak-field screening in outer solar system
    - Exoplanet transit timing and astrometric orbit signatures

  Block IV (Steps 020-024): Hardening and Synthesis
    - Referee hardening, triple-contamination forward models
    - MOND/EFE and Newtonian forward model comparisons
    - Claim consistency audit and manuscript figure generation

Note: Gaia DR4 was publicly released on 2 December 2026.
Steps requiring production archive connectivity exit gracefully when running in offline/local mode.
"""

import os
import sys
import subprocess
from pathlib import Path

PROJECT_ROOT = Path(__file__).resolve().parent.parent.parent
STEPS_DIR = PROJECT_ROOT / "scripts" / "steps"

# Pipeline step definitions organized by block
BLOCKS = {
    "ingestion": [
        "step_000_catalog_ingestion.py",
        "step_001_sample_selection.py",
        "step_002_kinematic_analysis.py",
        "step_003_screening_test.py",
        "step_004_sample_characterization.py",
    ],
    "widebinary": [
        "step_005_environment_test.py",
        "step_005b_contour_plot.py",
        "step_006_audit_analysis.py",
        "step_007_supplemental_controls.py",
        "step_008_injection_recovery.py",
        "step_009_advanced_diagnostics.py",
    ],
    "stratified_validation": [
        "step_026_selection_function_correction.py",
        "step_027_second_moment_screening.py",
        "step_028_rv_confirmation.py",
        "step_029_matched_environmental_onset.py",
        "step_030_orbital_forward_control.py",
        "step_031_embedded_response_forward.py",
        "step_032_environmental_forward_control.py",
        "step_033_expanded_rv_and_spectroscopic_calibration.py",
        "step_034_dr4_epoch_acceleration_census.py",
        "step_035_multimodel_dr4_validation.py",
        "step_036_deep_dr4_apxp_multiplicity_and_z_test.py",
        "step_037_predictive_closure_and_completeness.py",
        "step_038_uniform_g_degrouping_and_2d_test.py",
    ],
    "epoch": [
        "step_010_epoch_ingestion.py",
        "step_011_epoch_residual_analysis.py",
        "step_012_epoch_coherence_test.py",
        "step_013_epoch_proper_time_test.py",
        "step_014_epoch_diagnostics.py",
    ],
    "solarsystem": [
        "step_015_solar_system_ingestion.py",
        "step_016_solar_system_screening.py",
        "step_017_exoplanet_ingestion.py",
        "step_018_exoplanet_timing_test.py",
        "step_019_solar_system_diagnostics.py",
    ],
    "hardening": [
        "step_020_referee_hardening.py",
        "step_021_mond_comparison.py",
        "step_022_newtonian_forward_model.py",
        "step_024_manuscript_figures.py",
        "step_039_forensic_audit.py",
        "step_040_framework_controls.py",
        "step_041_closure_and_orbital_audit.py",
        "step_042_adversary_closure.py",
        "step_043_v04_closure.py",
        "step_044_dr4_ipd_multiplicity_and_zero_overlap.py",
        "step_023_claim_consistency_audit.py",
    ],
}

# Full pipeline (all blocks in order)
ALL_STEPS = []
for block in ("ingestion","widebinary","epoch","solarsystem","stratified_validation","hardening"):
    ALL_STEPS.extend(BLOCKS[block])


def print_header(title):
    print("\n" + "=" * 60)
    print(f" {title}")
    print("=" * 60 + "\n")


def run_step(script_name, continue_on_error=False):
    script_path = STEPS_DIR / script_name
    if not script_path.exists():
        raise FileNotFoundError(script_path)

    print_header(f"Running {script_name}")
    result = subprocess.run(
        [sys.executable, str(script_path)], cwd=str(PROJECT_ROOT)
    )
    if result.returncode != 0:
        print(f"\n[WARNING] {script_name} exited with code {result.returncode}.")
        return False
    return True


def main():
    import argparse

    parser = argparse.ArgumentParser(description="TEP-DR4 Analysis Pipeline")
    parser.add_argument(
        "--block",
        type=str,
        choices=list(BLOCKS.keys()) + ["all"],
        default="all",
        help="Run only a specific block of steps",
    )
    parser.add_argument(
        "--step",
        type=str,
        default=None,
        help="Run only a specific step (e.g., 003 or step_003)",
    )
    parser.add_argument(
        "--continue-on-error",
        action="store_true",
        help="Don't stop on step failures",
    )
    args = parser.parse_args()

    # Determine which steps to run
    if args.step:
        # Run a single step
        step_num = args.step.removeprefix("step_").split("_")[0]
        matching = [s for s in ALL_STEPS if s.split("_")[1] == step_num.zfill(3)]
        if not matching:
            print(f"[ERROR] No step found matching '{args.step}'")
            sys.exit(1)
        steps_to_run = matching
    elif args.block == "all":
        steps_to_run = ALL_STEPS
    else:
        steps_to_run = BLOCKS[args.block]

    if not os.environ.get("TEP_DR4_RUN_TAG") and os.getenv("TEP_DR4_INGESTION_MODE", "stratified") in {"stratified","strat","parent_stratified"}:
        os.environ["TEP_DR4_RUN_TAG"] = "_strat"
        print("Using stratified DR4 validation tag: TEP_DR4_RUN_TAG=_strat")

    print_header(f"TEP-DR4 Pipeline — {len(steps_to_run)} step(s)")

    failed = []
    for step in steps_to_run:
        success = run_step(step, continue_on_error=args.continue_on_error)
        if not success:
            failed.append(step)
            if not args.continue_on_error:
                break
    if failed:
        sys.exit("Failed steps: "+", ".join(failed))

    print_header("Pipeline Execution Complete")


if __name__ == "__main__":
    main()
