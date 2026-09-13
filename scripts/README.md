# TEP-DR4 Scripts

## Analysis Pipeline

```bash
cd "/Users/matthewsmawfield/www/Temporal Equivalence Principle/TEP-DR4"
python3 scripts/steps/run_all_steps.py
```

Options:
```bash
python3 scripts/steps/run_all_steps.py --block ingestion    # Run only Block 0 (data ingestion)
python3 scripts/steps/run_all_steps.py --block widebinary   # Run only Block I (wide-binary screening)
python3 scripts/steps/run_all_steps.py --block epoch        # Run only Block II (epoch astrometry)
python3 scripts/steps/run_all_steps.py --block solarsystem  # Run only Block III (solar-system + exoplanet)
python3 scripts/steps/run_all_steps.py --block hardening    # Run only Block IV (hardening + synthesis)
python3 scripts/steps/run_all_steps.py --step 003           # Run only step 003
python3 scripts/steps/run_all_steps.py --continue-on-error  # Don't stop on failures
```

## Data Availability

Gaia DR4 full release is scheduled for **2 December 2026**. Until then:
- Steps requiring DR4 data will exit gracefully with a clear status message.
- The 12-source DR4 epoch astrometry prerelease (June 2026) may be used for pipeline validation.
- All ADQL query templates and ingestion logic are prepared against the draft DR4 data model.
- No data is fabricated or synthesised.

## Pipeline Structure

The pipeline consists of 5 blocks spanning the full TEP-DR4 scope:

### Block 0: Data Ingestion (Steps 000-004)
- `step_000_catalog_ingestion.py` — Gaia DR4 wide-binary catalogue ingestion via ADQL (replaces El-Badry DR3 download)
- `step_001_sample_selection.py` — Astrometric quality cuts and sample selection (RUWE, parallax significance, separation)
- `step_002_kinematic_analysis.py` — Kinematic analysis with 3D velocity deprojection (enabled by DR4 radial velocities)
- `step_003_screening_test.py` — Screening transition fit and model comparison (TEP exponential vs Newtonian vs constant boost)
- `step_004_sample_characterization.py` — Sample characterization plots (separation, mass, distance, sky distributions)

### Block I: Wide-Binary Screening Transition (Steps 005-009)
- `step_005_environment_test.py` — Environmental modulation test (|Z| stratification, density-dependent screening)
- `step_005b_contour_plot.py` — Alpha-Rs contour plot generation
- `step_006_audit_analysis.py` — Audit of fitted parameters for astrophysical validity
- `step_007_supplemental_controls.py` — Supplementary null and subset controls
- `step_008_injection_recovery.py` — Injection-recovery tests for signal robustness
- `step_009_advanced_diagnostics.py` — Advanced diagnostics (fine |Z| stratification, triple contamination, self-screening)

### Block II: Epoch Astrometry Temporal Shear (Steps 010-014)
- `step_010_epoch_ingestion.py` — DR4 epoch astrometry time-series ingestion (per-source position/parallax time series)
- `step_011_epoch_residual_analysis.py` — Per-epoch residual structure analysis and temporal shear extraction
- `step_012_epoch_coherence_test.py` — Cross-source coherence tests for temporal shear signatures
- `step_013_epoch_proper_time_test.py` — Direct proper-time signature test: does Temporal Shear rescale matter-frame clock rates?
- `step_014_epoch_diagnostics.py` — Epoch-level diagnostics and validation plots

### Block III: Solar-System and Exoplanet Channels (Steps 015-019)
- `step_015_solar_system_ingestion.py` — DR4 minor-planet and distant-object astrometry ingestion
- `step_016_solar_system_screening.py` — Weak-field screening test in the outer solar system
- `step_017_exoplanet_ingestion.py` — Exoplanet transit timing and astrometric orbit data ingestion
- `step_018_exoplanet_timing_test.py` — Transit timing variations under TEP proper-time modulation
- `step_019_solar_system_diagnostics.py` — Solar-system and exoplanet diagnostics

### Block IV: Hardening and Synthesis (Steps 020-024)
- `step_020_referee_hardening.py` — Referee hardening: triple-contamination forward models, Pittordis comparison
- `step_021_mond_comparison.py` — MOND/EFE comparison and parameterization
- `step_022_newtonian_forward_model.py` — Newtonian orbital forward model and phase-mixed controls
- `step_023_claim_consistency_audit.py` — Claim consistency audit against manuscript assertions
- `step_024_manuscript_figures.py` — Manuscript figure generation

## Output Structure

- `results/outputs/` — Step-number-prefixed JSON summaries and CSV tables
- `results/figures/` — Step-number-prefixed PNG figures
- `logs/` — Step-number-prefixed log files + `pipeline_master.log`
- `data/raw/` — Downloaded raw data (never modified)
- `data/interim/` — Intermediate processing outputs
- `data/processed/` — Final processed catalogs

## Data Sources

All data is downloaded automatically by the pipeline. See `data/DATA_PROVENANCE.md`
for complete provenance information.

Key data:
- Gaia DR4 catalogue — ESA/Gaia/DPAC, via Gaia Archive ADQL (release: 2 December 2026)
- Gaia DR4 epoch astrometry — per-source astrometric time series (66 months)
- Gaia DR4 radial velocities — enable 3D velocity deprojection
- Spectroscopic metallicities — LAMOST, GALAH, APOGEE cross-matches
- Mamajek stellar properties — for mass-luminosity calibration

## Key Methodological Notes

- **3D deprojection**: DR4 radial velocities enable three-dimensional velocity analysis, testing the proper-time signature of TEP through velocity-anisotropy patterns predicted by the conformal scalar field.
- **Epoch astrometry**: The 66-month time series enables direct tests of the Temporal Shear rescaling of matter-frame clock rates, inaccessible in the integrated DR3 parameters.
- **Environmental ordering**: The expanded DR4 volume enables finer |Z| stratification to distinguish TEP screening from stand-alone chameleon models.
- **Error propagation**: Per-source astrometric uncertainties propagated through all kinematic derived quantities.
- **Model fitting**: All models (TEP, Newtonian, constant boost, MOND/EFE) fit with free parameters via Nelder-Mead. AIC comparison is valid.

## PDF Generation

```bash
python3 scripts/generate_site_pdf.py
python3 scripts/generate_site_pdf.py --quality high --wait-time 10
```

Generates `35-TEP-DR4-v0.1-Delphi.pdf` from the built static site.
Requires the site to be built first (`cd site && npm run build`).

## Utilities

- `utils/logger.py` — TEPLogger: color-coded console + file logging
- `utils/style.py` — Matplotlib style for consistent figures
- `utils/downloader.py` — Smart download with retry and checksum verification
- `utils/gaia_metallicity.py` — Gaia spectroscopic metallicity cross-match
- `utils/lamost_crossmatch.py` — LAMOST survey cross-match utility
- `utils/tep_model.py` — TEP theoretical model functions
- `utils/tep_prediction_and_mond_efe.py` — TEP predictions and MOND/EFE comparison
- `utils/mond_comparison.py` — MOND comparison utilities
- `utils/p_value_utils.py` — P-value computation utilities
- `utils/html_to_pdf.py` — HTML to PDF converter
- `utils/compress_pdf.py` — PDF compression
- `utils/process_pdf.py` — PDF metadata embedding
