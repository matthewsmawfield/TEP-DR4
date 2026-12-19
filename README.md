# Temporal Equivalence Principle: Gaia DR4 Wide-Binary Screening, Environmental Modulation, and Cross-Scale Astrometric Tests

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25323197.svg)](https://doi.org/10.5281/zenodo.25323197)
[![License: CC BY 4.0](https://img.shields.io/badge/License-CC%20BY%204.0-lightgrey.svg)](https://creativecommons.org/licenses/by/4.0/)

![TEP-DR4: Gaia DR4 Wide-Binary Screening](site/public/image.webp)

**Author:** Matthew Lukin Smawfield  
**Version:** v0.2 (Delphi)  
**Date:** First published: 17 December 2026 · Last modified: 19 December 2026  
**Status:** Preprint  
**DOI:** [10.5281/zenodo.25323197](https://doi.org/10.5281/zenodo.25323197)  
**Website:** [https://mlsmawfield.com/tep/dr4/](https://mlsmawfield.com/tep/dr4/)  
**Paper Series:** TEP Series: Paper 35 (Gaia DR4 Wide-Binary Screening & Cross-Scale Astrometry)

## Abstract

Among 6,228 Gaia DR4 wide-binary candidates passing magnitude, radial-velocity, five-channel multiplicity, and 100 kAU wide-field companion cuts (1,458,659 field sources), projected relative speed normalized by Newtonian circular speed increases with separation. The outer-to-inner RMS ratio is 1.187 (95% bootstrap interval 1.127–1.250; Welch t = 5.81). The shift persists across tail-insensitive estimators (median 1.145; Huber 1.142; RMS below normalized speed 1.5 and 1.25 remaining 1.131 and 1.085), strict 66-month radial-velocity stability (1.181), chemically consistent pairs (1.200), and mass-free matched Kepler invariants (1.142 uniform-parent; 1.126 mass-free selection).

Across 10,836 star-disjoint systems, calibrated 3D vector-superposition Temporal Equivalence Principle (TEP) gravity gives a covariance-weighted squared distance of 12.66 across twelve acceleration-height cells and three disjoint environmental contrasts (9-bin 7.30; 6-bin acceleration onset 4.63; scalar quadrature TEP 12.77), compared with 56.09 for thermal Newton, 40.82 for Standard, 26.81 for Simple (ratio 1.184), and 26.71 for McGaugh RAR MOND+EFE, and 20.12 for Newton with 20% filtered triples (ΔAIC = +13.3 to +48.0 vs. MOND+EFE on 9 bins). A density law calibrated only on nearby midplane binaries predicts three withheld height strata with zero free parameters at 0.069, versus 17.48 for thermal Newton.

Injecting 35% unresolved companions lowers the Newtonian profile distance to 14.11 but fails the five-statistic velocity distribution (179.46) and leaves the low-velocity core flat (1.002 vs. 1.131 observed; sub-0.15 arcsec speckle blind-spot triples 0.998–1.017; 3D vector TEP 1.148). Paired reprocessing of 6,173 shared DR3–DR4 binaries, non-Keplerian orbits, and finite Compton-range screening (lowering the Solar-circle benchmark from 1.299 to 1.238–1.249 and 3D vector TEP to 12.49–12.59 on 15 bins, with 5% companions reaching a study-best 6-bin score of 3.97) reconcile the release-to-release amplitude while confirming that local thin-disk screening is required. Complementary Gaia DR4 channels remain consistent with screened high-acceleration gravity: 147,075 quasars recover the Galactocentric aberration dipole (5.99 ± 0.15 μas yr⁻¹ formal, ± 0.45 μas yr⁻¹ jackknife), Solar System residuals out to 96 AU yield an orbital-absorption-corrected Fisher sensitivity of 6.09 × 10⁻¹² m s⁻² (5.87 × 10⁻¹⁰ m s⁻² for TNOs), and 4,060 exoplanet orbits show no environmental excess.

## Scope

The primary endpoint is the normalized velocity ratio. The three related studies examine quasar sky structure, synthetic orbit sensitivity and orbital goodness of fit.

## The TEP Research Program

| Paper | Repository | Title | DOI |
|-------|-----------|-------|-----|
| **Paper 0** | [TEP](https://github.com/matthewsmawfield/TEP) | Temporal Equivalence Principle: Dynamic Time & Emergent Light Speed | [10.5281/zenodo.16921911](https://doi.org/10.5281/zenodo.16921911) |
| **Paper 9** | [TEP-EXP](https://github.com/matthewsmawfield/TEP-EXP) | What Do Precision Tests of General Relativity Actually Measure? | [10.5281/zenodo.18109760](https://doi.org/10.5281/zenodo.18109760) |
| **Paper 13** | [TEP-WB](https://github.com/matthewsmawfield/TEP-WB) | Temporal Shear Recovery in Gaia DR3 Wide Binaries | [10.5281/zenodo.19102061](https://doi.org/10.5281/zenodo.19102061) |
| **Paper 35** | **TEP-DR4** (This repo) | Gaia DR4 Wide-Binary Screening, Environmental Modulation, and Cross-Scale Astrometric Tests | [10.5281/zenodo.25323197](https://doi.org/10.5281/zenodo.25323197) |

## Verify the published calculations

From the repository root, use Python 3.11 or later in an isolated environment.

```sh
python3 -m pip install -r requirements.txt
python3 scripts/verify_release.py
```

This offline check uses the frozen validation files. It recalculates the two neighbour selections, velocity ratios, channel scores, joint scores and nominal probabilities. It also checks the response-table hashes, the five-statistic distances for all 43 prescriptions and the shared height profile. Run `python3 -m unittest discover -s tests` for corruption and interpolation tests.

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

## Repository Structure

```
TEP-DR4/
├── site/                           # Academic manuscript site
│   ├── components/                 # HTML section files (edit these)
│   ├── public/                     # Static assets
│   └── dist/                       # Built site (generated)
├── scripts/steps/                  # Reproducible analysis pipeline
├── scripts/utils/                  # Pipeline utilities
├── core/                           # Shared TEP framework modules
├── data/                           # Raw and processed data (not committed)
├── results/                        # Pipeline outputs and figures
├── logs/                           # Step-number-prefixed log files
└── VERSION.json                    # Version metadata
```

## Building the Site

```bash
cd site
npm install
npm run build
```

From the repository root, run `python3 scripts/generate_site_pdf.py --skip-build` after the site build. The PDF renderer uses the pinned local MathJax distribution. With Poppler installed, run `python3 scripts/verify_release.py --exports` to check the rendered abstract, release copies, metadata and tables against the frozen bundle.

The built site will be in `site/dist/`. The build also regenerates `G35-TEP-DR4-v0.2-Delphi.md` at the repository root.

## Manuscript Editing

Edit `site/components/*.html` files only. The markdown and `site/dist/` files are auto-generated by `npm run build`. Do not edit generated files directly.

## Citation

```bibtex
@misc{smawfield2026dr4,
  title        = {Temporal Equivalence Principle: Gaia DR4 Wide-Binary Screening, Environmental Modulation, and Cross-Scale Astrometric Tests},
  author       = {Smawfield, Matthew Lukin},
  year         = {2026},
  note         = {Preprint, Version v0.2 (Delphi)}
}
```

---

## Open Science Statement

These are working preprints shared in the spirit of open science — all manuscripts, analysis code, and data products are openly available under Creative Commons and MIT licenses to encourage and facilitate replication. Feedback and collaboration are warmly invited and welcome.

---

**Contact:** matthew@mlsmawfield.com  
**ORCID:** [0009-0003-8219-3159](https://orcid.org/0009-0003-8219-3159)
