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
python3 scripts/steps/run_all_steps.py --block stratified_validation  # Run only Block Ib (stratified DR4 validation)
python3 scripts/steps/run_all_steps.py --block hardening    # Run only Block IV (hardening + synthesis)
python3 scripts/steps/run_all_steps.py --step 003           # Run only step 003
python3 scripts/steps/run_all_steps.py --continue-on-error  # Don't stop on failures
```

## Data Availability

Gaia DR4 was publicly released on **2 December 2026**.
- The production ingestion steps query the Gaia DR4 archive via ADQL and DataLink.
- In local or offline verification mode, steps requiring live archive access exit gracefully.
- The 12-source DR4 epoch astrometry prerelease (June 2026) serves as the end-to-end pipeline validation fixture.
- Ingestion logic targets the published DR4 data model (`gaia_source`, `dr3_neighbourhood`, `nss_resolved_pair`, `EPOCH_ASTROMETRY`). The primary wide-binary validation catalogue re-measures the wide-angle El-Badry DR3 pair list with DR4 astrometry; the 4-arcsecond-limited `nss_resolved_pair` table is treated as a separate close-pair validation channel, not as a DR3-like wide-binary discovery catalogue.
- No data is fabricated or synthesised.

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
- `step_034_dr4_epoch_acceleration_census.py` — full-archive Gaia DR4 66-month acceleration census across 1,966,371 `vari_agn` QSOs and `nss_acceleration_astro`
- `step_035_multimodel_dr4_validation.py` — exact 3D spherical perspective-corrected spectroscopic-mass RV validation: full 8-bin separation and $g_N$ profiles, radial/tangential conservation, fixed-$\theta$ control, strict seven-cut purity intersection, mass-split $g_N$ collapse, opposite-sign $|Z|$ MOND+EFE comparison, and strictly non-overlapping 9-bin joint model comparison
- `step_036_deep_dr4_apxp_multiplicity_and_z_test.py` — deep Gaia DR4 `ap_xp` FLAME-mass expansion (4,354 RV-confirmed binaries; 3,973 five-channel-vetoed), empirical 66-month partner-matched 5-channel multiplicity census (`nss_acceleration_astro`, `nss_two_body_orbit`, third-star `<4''` `nss_resolved_pair`, `rvs_two_body_orbit`, RVS SB2), 12-fold maximum-purity test, dust-controlled & mass-model-free vertical $|Z|$ discriminator, and enlarged strictly pair-disjoint 9-bin comparison
- `step_037_predictive_closure_and_completeness.py` — star-level `source_id` independence audit ($|S_1 \cap S_2| = 0$), out-of-sample local midplane $\hat{u}_{\rm mid} = 0.315$ predictive transfer ($k = 0$ on held-out $|Z|$ strata and `strat50k`), 30-model hidden-triple completeness marginalization grid, continuous McMillan $\rho_b(R, Z)$ vs. $|g_{\rm ext}(R, Z)|$ partial-correlation control, and Solar System 6-element Keplerian orbital-absorption force-injection recovery
- `step_038_decisive_dr4_degrouping_and_2d_test.py` — uniform $G_{\max} < 14.5$ all-separation live Gaia DR4 expansion (7,083 RV-confirmed FLAME binaries), live 66-month 100 kAU and 250 kAU wide-field degrouping against 1,221,272 Gaia DR4 field stars (6,240 six-channel-degrouped binaries), tail-immune core estimators and Boufourou (2026) 20-model long-period triple $\times$ eccentricity-gradient evasion matrix, 1:1 caliper-matched vertical $|Z|$ contrasts, coupled Milky Way quadrature screening law ($u_{\rm kin} = 0.1629$ + split-hemisphere cross-validated $u_\rho$), and strictly disjoint 10,848-system 9-bin and 15-bin 2D $(g_N \times |Z|)$ comparison

The canonical DR4 validation sample is the inverse-probability-stratified wide-angle parent-candidate sample. When `gaia_dr4_wide_binaries_strat50k.parquet` is present and `TEP_DR4_RUN_TAG` is unset, the master runner automatically uses `_strat` output tags so stratified validation outputs do not overwrite legacy exploratory outputs.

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

Generates `G35-TEP-DR4-v0.1-Delphi.pdf` from the built static site.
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
