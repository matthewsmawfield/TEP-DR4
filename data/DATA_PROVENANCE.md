# TEP-DR4 Data Provenance

## Gaia DR4

**Provider:** ESA/Gaia/DPAC (Data Processing and Analysis Consortium)

**Full release date:** 2 December 2026

**Observation baseline:** 66 months (25 July 2014 – 20 January 2020)

**Sources:** ~2.8 billion sources with ~142 billion detections

**Access:** Gaia ESA Archive (https://archives.esa.int/gaia) and partner data centres (CDS, ASDC, ARI, AIP, Flatiron). Data is extracted via ADQL queries using `astroquery.gaia`.

**Key data products used in this analysis:**

1. **gaiadr4.gaia_source** — Integrated astrometric parameters (position, parallax, proper motion) for all sources. Used for wide-binary pair identification and kinematic analysis.

2. **gaiadr4.astrometry_epoch** — Per-transit epoch astrometry (position time series). Used for the epoch-level temporal shear analysis (Block II). Each source has approximately 70 transit observations over the 66-month baseline.

3. **gaiadr4.gaia_source radial_velocity** — DR4 radial velocities. Used for three-dimensional velocity deprojection of wide-binary systems, enabling the velocity-anisotropy test predicted by TEP.

4. **Minor-planet astrometry** — DR4 observations of minor planets and trans-Neptunian objects. Used for the solar-system screening test (Block III).

## DR4 Epoch Prerelease

**Release date:** 26 June 2026

**Content:** Astrometric time series for 12 sources (single stars of varying magnitudes/parallaxes, QSOs, and three non-single stars with published Keplerian orbit solutions).

**Source IDs and groups:**

| Source ID | Name | Group | G (mag) | Parallax (mas) |
|-----------|------|-------|---------|-----------------|
| 4181040337841125632 | HD 183633 | parallax | 9.0 | 1.0 |
| 3926186255616949504 | — | parallax | 19.0 | 1.0 |
| 435469040545191680 | — | parallax | 14.0 | 1.0 |
| 1663617687609809280 | LSPM J1324+6124 | magnitude | 14.3 | 10.1 |
| 2309425390592896 | — | magnitude | 14.0 | 0.9 |
| 20694084440761600 | — | magnitude | 14.1 | 4.9 |
| 2237987199365376 | — | qso | 19.8 | 0.0 |
| 60730287810150016 | — | qso | 20.1 | 0.0 |
| 10973744521070720 | — | qso | 19.9 | 0.0 |
| 3937211745905473024 | HD 114762 | orbit | 7.2 | 25.6 |
| 1457486023639239296 | Gaia-4 | orbit | 11.9 | 13.6 |
| 4318465066420528000 | Gaia BH3 | orbit | 11.2 | 2.0 |

**Data format:** VOTable BINARY2 (XML), containing 1,008 transits with 10 CCD observations per transit (SM + AF1-AF9), totalling 10,080 per-CCD measurements.

**Time baseline:** ~5 years (JD 2455197.5 reference epoch, TCB timescale)

**Download URL:** `https://anonftp.cosmos.esa.int/pub/GAIA_PUBLIC_DATA/Gaia_DR4/dr4-prerelease/gaia-dr4-prerelease-epoch-astrometry_2026-06-26.zip`

**Local path:** `data/raw/dr4_prerelease/GAIA_DR4_PRERELEASE_EPOCH_ASTROMETRY_RAW.xml`

**Processed path:** `data/processed/dr4_prerelease_epoch_astrometry.parquet`

**Purpose:** Pipeline validation and exploratory analysis. The 12 sources are NOT scientifically representative — they were selected to provide illustrative examples of DR4 epoch astrometry across different source types. The QSO subsample (3 sources at zero parallax) provides the cleanest null-test validation: residuals consistent with quoted uncertainties and no temporal autocorrelation, confirming the pipeline's residual analysis code path works correctly on real DR4-format data.

**Publisher:** ESA/Gaia/DPAC

**Citation:** https://gea.esac.esa.int/archive/documentation/GDR3/Miscellaneous/sec_credit_and_citation_instructions/

**Pipeline outputs:**
- `results/outputs/step_010_prerelease_summary.csv` — per-source transit counts and time baselines
- `results/outputs/step_010_epoch_ingestion_summary.json` — ingestion metadata
- `results/outputs/step_011_residual_analysis.csv` — per-source 5-parameter astrometric fit and residual statistics
- `results/outputs/step_011_group_summary.csv` — group-level residual summary
- `results/outputs/step_011_residual_analysis_summary.json` — analysis metadata
- `results/outputs/step_012_coherence_test_summary.json` — cross-source coherence test (TEP temporal shear)
- `results/outputs/step_013_quadratic_drift.csv` — per-source quadratic drift coefficients (TEP temporal shear proxy)
- `results/outputs/step_013_screening_comparison.csv` — screening environment comparison
- `results/outputs/step_013_proper_time_test_summary.json` — proper-time test metadata
- `results/outputs/step_014_orbit_periodogram.csv` — orbit-system Lomb-Scargle periodogram results
- `results/outputs/step_014_tep_summary.json` — combined TEP assessment
- `results/figures/step_011_residual_timeseries.png` — per-source AL residual time series
- `results/figures/step_011_excess_noise_by_group.png` — excess noise ratio by source group
- `results/figures/step_011_autocorr_by_group.png` — lag-1 autocorrelation by source group
- `results/figures/step_012_coherence_matrix.png` — cross-source residual coherence matrix
- `results/figures/step_012_qso_residuals_overlay.png` — QSO residual time series overlay
- `results/figures/step_013_quadratic_drift_by_group.png` — quadratic drift coefficient by source group
- `results/figures/step_013_qso_quadratic_fit.png` — QSO residuals with quadratic fit
- `results/figures/step_014_tep_diagnostic_dashboard.png` — TEP diagnostic dashboard

**TEP analysis results (preliminary, validation fixture):**

The 5-parameter astrometric model (dra, ddec, parallax, pmra, pmdec) was fit to each source using the Gaia scan geometry (scan position angle, parallax factors). Fitted parallaxes match ESA catalog values to within 6%, confirming the model is correct.

Three TEP-specific tests were performed:

1. Cross-source coherence (step_012): QSO residual cross-correlation median r=0.138 (p=0.34, not significant). Three QSOs is insufficient for a definitive coherence test.

2. Temporal shear / quadratic drift (step_013): QSOs show larger quadratic drift (median |c|=0.13 mas/yr²) than nearby single stars (median |c|=0.006 mas/yr²). This is consistent with the TEP screening prediction (unscreened sources should show larger temporal shear). Mann-Whitney U test: p=0.012. However, with N=3 QSOs, this is a hint, not a detection. The QSO temporal shear upper bound is Sigma_TEP < 0.26 mas/yr.

3. Orbit-system modulation (step_014): A Lomb-Scargle periodogram on the 1D AL residuals of the three orbit sources detects scan-law window function artifacts (Gaia-4: 62 days, HD 114762: 243 days, Gaia BH3: 480 days), not orbital periods. Injection tests confirm that even a pure sinusoid injected at the known orbital period (Gaia-4: 860d, HD 114762: 89.3d, Gaia BH3: 1858d) is not recoverable from 1D AL residuals because the orbital signal is scan-angle-modulated: al_orb(t) = dra(t)·sin(ψ)·cos(δ₀) + ddec(t)·cos(ψ). A 2D Keplerian fit is required for proper orbital analysis and TEP proper-time modulation testing.

These results are from a 12-source validation sample and are NOT scientifically representative. The full DR4 release (2 December 2026) will provide ~10^6 QSOs for statistically powerful coherence and temporal shear tests.

## Spectroscopic Surveys

### LAMOST
- **Provider:** LAMOST collaboration
- **Use:** Spectroscopic metallicities for wide-binary components, enabling non-circular metallicity-dependent mass estimation.
- **Access:** Cross-match via `scripts/utils/lamost_crossmatch.py`

### GALAH
- **Provider:** GALAH collaboration
- **Use:** Independent spectroscopic metallicities for cross-validation.

### APOGEE
- **Provider:** SDSS-IV/APOGEE
- **Use:** Independent spectroscopic metallicities for cross-validation.

## Stellar Properties

### Pecaut & Mamajek (2013, updated 2022)
- **Use:** Empirical main-sequence relations for solar-metallicity mass estimation.
- **File:** `data/raw/EEM_dwarf_UBVIJHK_colors_Teff.txt` (downloaded by pipeline if absent)

## Data Integrity

- All raw data is downloaded directly from official archives and is never modified.
- Checksums are verified where provided by the archive.
- Processed data is derived deterministically from raw data by the pipeline.
- No data is fabricated, synthesised, or artificially generated.
- All analysis is based on real observational data.
