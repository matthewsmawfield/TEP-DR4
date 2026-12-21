# TEP-DR4 Scripts

## Verify the published calculations

From the repository root, use Python 3.11 or later in an isolated environment.

```sh
python3 -m pip install -r requirements.txt
python3 scripts/verify_release.py
```

This offline check uses the frozen validation files. It recalculates the two neighbour selections, velocity ratios, channel scores, joint scores and nominal probabilities.

## Rebuild from catalogues

See [the input manifest](data/DATA_MANIFEST.md) before running. Archive queries can take substantial time and disk space. The default parent location is the sibling TEP-WB directory. Set TEP_WB_ROOT to override it. Use a fresh working directory for a new catalogue version.

```sh
python3 -m playwright install chromium
(cd site && npm ci)
python3 scripts/steps/run_all_steps.py --block ingestion
python3 scripts/steps/run_all_steps.py --block widebinary
python3 scripts/steps/run_all_steps.py --block epoch
python3 scripts/steps/run_all_steps.py --block solarsystem
python3 scripts/steps/run_all_steps.py --block stratified_validation
python3 scripts/steps/run_all_steps.py --step 039
python3 scripts/steps/run_all_steps.py --step 040
python3 scripts/steps/run_all_steps.py --step 041
python3 scripts/steps/run_all_steps.py --step 042
python3 scripts/generate_site_pdf.py
python3 scripts/steps/run_all_steps.py --step 023
```

The manuscript contains reviewed text and fixed tables. Changes to upstream data require reconciling them with the outputs and copying regenerated figures before building. The claim audit flags discrepancies.

## Pipeline Structure

The pipeline consists of 6 blocks spanning the full TEP-DR4 scope:

### Block 0: Data Ingestion (Steps 000-004)
- `step_000_catalog_ingestion.py` — exact-int64 DR3 wide-angle pair identities crossmatched/validated into Gaia DR4 and re-measured with 66-month DR4 astrometry; `nss_resolved_pair` retained as a distinct close-pair control channel
- `step_001_sample_selection.py` — DR4 purity selection (single-star astrometric origin, positional continuity, chance alignment, RUWE, IPD multiplicity, photometric quality, separation)
- `step_002_kinematic_analysis.py` — Covariance-aware relative-velocity de-biasing and separation-dependent noise-budget selection, with 3D velocity supplementation where DR4 radial velocities exist
- `step_003_screening_test.py` — Screening transition fit and model comparison (TEP exponential vs Newtonian vs constant boost)
- `step_004_sample_characterization.py` — Sample characterization plots (separation, mass, distance, sky distributions)

### Block I: Wide-Binary Screening Transition (Steps 005-009)
- `step_005_environment_test.py` — Environmental modulation test (|Z| stratification, density-dependent screening)
- `step_005b_contour_plot.py` — Alpha-Rs contour plot generation
- `step_006_audit_analysis.py` — Audit of fitted parameters for astrophysical validity
- `step_007_supplemental_controls.py` — Supplementary null and subset controls
- `step_008_injection_recovery.py` — Injection-recovery tests for signal robustness
- `step_009_advanced_diagnostics.py` — Advanced diagnostics (fine |Z| stratification, triple contamination, self-screening)

### Block Ib: Stratified DR4 Validation (Steps 026-038)
- `step_026_selection_function_correction.py` — strict/posterior/unweighted chance-alignment selection-function comparison
- `step_027_second_moment_screening.py` — noise-corrected second-moment screening estimator with inverse-probability design weights
- `step_028_rv_confirmation.py` — independent radial-velocity confirmation with local sky-shuffle false-pass control and purity/variability subset audits
- `step_029_matched_environmental_onset.py` — model-independent matched environmental onset diagnostic with equal-distance bound-core and noise-shell decompositions
- `step_030_orbital_forward_control.py` — selection-aware Newtonian, hierarchical-triple, and TEP orbital forward controls with exact 5x5 bootstrap covariance Mahalanobis tests
- `step_031_embedded_response_forward.py` — zero-free-parameter canonical two-centre embedded-response forward validation at fixed Solar-circle ambient shear ($u_0 = 0.1629$) using vendored PDE tables
- `step_032_environmental_forward_control.py` — environmental/mass-mixture embedded forward control comparing corpus density-scaled $u_0(|Z|)$ against Step 029 onset profiles
- `step_033_expanded_rv_and_spectroscopic_calibration.py` — expanded 21,924-pair bright RV validation (3,633 RV-confirmed binaries), Gaia DR4 `ap_rvs` spectroscopic metallicity & `mass_flame_spec` validation, 66-month `nss_acceleration_astro` binary veto, and direct RV-confirmed environmental $|Z|$ test
- Step 034 fits the full selected quasar sample and checks spatial covariance.
- Steps 035 and 036 compare spectroscopic and extended FLAME samples.
- Step 037 tests withheld predictions, companion populations and synthetic orbit recovery.
- Step 038 searches the full 250 kAU footprints and computes the joint profiles and velocity distributions for 43 prescriptions. Repeated draws for a selected pair receive a total weight of one. The pre-RV transfer in Step 037 retains the acceptance probability.
- Step 039 tests cache integrity, numerical reconstruction, selection and sensitivity. Its thresholds include diagnostic assumptions. Passing these checks does not establish a theory.
- Step 040 reconstructs the Solar and planar fields, applies per-component radii, replays companion host assignments and tests the height residuals and paired caps. Its frozen results are checked independently by the offline verifier.
- Step 041 executes the cross-version PDE regression, exact Hamiltonian non-Keplerian orbit integration, 16-node Gauss-Hermite nonlinear environmental averaging, MOND core comparison, paired DR3-to-DR4 overlap decomposition, outer-tail interloper audit, Solar-System signed drift check, and reference-independent height controls.
- Step 042 executes the sub-0.15" SOAR/speckle blind-spot adversary simulations, heliocentric distance-invariance and 66-month RVS variability audits, chemical-tagging and sub-tidal controls, 1:1 matched mass-free Kepler-invariant tests, full 15-bin 3D vector-superposition scoring, Paper 0 thin-disk coherence-scale audit, and the 6,228-pair independent-replication benchmark export.
- Step 023 checks reported values, named table rows, abstracts and release metadata after the manuscript build. The offline verifier additionally checks the PDF with the --exports option.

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
- **Error propagation**: Full proper-motion covariance is propagated to the relative-velocity noise floor; the positive-definite noise contribution is subtracted in quadrature and retained as an explicit diagnostic.
- **Model fitting**: All models (TEP, Newtonian, constant boost, MOND/EFE) fit with free parameters via Nelder-Mead. AIC comparison is valid.

## PDF Generation

```bash
python3 scripts/generate_site_pdf.py
python3 scripts/generate_site_pdf.py --quality high --wait-time 10
```

Generates `G35-TEP-DR4-v0.3-Delphi.pdf` from the built static site.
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
