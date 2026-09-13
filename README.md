# Temporal Equivalence Principle: Gaia DR4 Epoch Astrometry and the Wide-Field Screening Transition

[![License: CC BY 4.0](https://img.shields.io/badge/License-CC%20BY%204.0-lightgrey.svg)](https://creativecommons.org/licenses/by/4.0/)

![TEP-DR4: Gaia DR4 Epoch Astrometry](site/public/image.webp)

**Author:** Matthew Lukin Smawfield  
**Version:** v0.1 (Delphi)  
**Date:** Preparation stage — September 2026  
**Status:** Pre-release (Pipeline and manuscript preparation)  
**DOI:** TBD (assigned at first publication)  
**Website:** [https://mlsmawfield.com/tep/dr4/](https://mlsmawfield.com/tep/dr4/)  
**Paper Series:** TEP Series: Paper 35 (Gaia DR4 Epoch Astrometry)

## Abstract

Gaia Data Release 4, scheduled for 2 December 2026, will provide epoch astrometry for approximately 2.8 billion sources observed over 66 months — a nearly twofold increase in the observation baseline relative to DR3, together with publicly available astrometric time series for the first time. This paper extends the Temporal Equivalence Principle (TEP) wide-binary screening analysis established in Paper 13 (TEP-WB, Kilifi) to the full DR4 epoch catalogue, and broadens the test programme to encompass all TEP-relevant channels accessible to Gaia DR4: the wide-binary screening transition with three-dimensional deprojection enabled by DR4 radial velocities, epoch-level temporal shear signatures in astrometric time series, solar-system probes, and exoplanet timing channels.

The conformal scalar field of TEP modulates matter proper time as $\mathrm{d}\tau/\mathrm{d}t \approx A(\phi)$ with $A(\phi)=\exp(\beta_A\phi/M_{\rm Pl})$. In the weak-field regime probed by wide binaries ($a \lesssim 10^{-10}\,\mathrm{m\,s^{-2}}$), the DR3 analysis identified a screening transition at $R_s = 2{,}646 \pm 182$ AU with saturation amplitude $\alpha_{\rm sat} = 0.366 \pm 0.012$, together with an environmental ordering in which lower-density populations transition at smaller radius. DR4 epoch astrometry enables direct tests of the proper-time signature predicted by TEP — the same Temporal Shear that produces the kinematic enhancement also rescales matter-frame clock rates — through astrometric time-series structure that was inaccessible in the integrated DR3 parameters.

This repository contains the preparation pipeline, analysis scripts, and manuscript skeleton. All numerical results will be populated upon execution of the pipeline against the released DR4 data. No data is fabricated or synthesised; all analysis is based on real catalogue outputs.

*Keywords:* Temporal Equivalence Principle — Gaia DR4 — epoch astrometry — wide binaries — Temporal Shear recovery — weak-field gravity — environmental screening — astrometric time series — solar-system tests — exoplanet timing

## Scope

This paper tests TEP across four channels enabled by Gaia DR4:

1. Wide-binary screening transition — Reanalysis of the DR3 screening signal with DR4's expanded volume, improved astrometry, and radial velocities enabling three-dimensional deprojection and finer $|Z|$ stratification.
2. Epoch astrometry temporal shear — Direct tests of the proper-time signature in astrometric time series, probing whether the Temporal Shear rescales matter-frame clock rates as predicted.
3. Solar-system probes — Tests of weak-field screening in the outer solar system using DR4 astrometry of minor planets and distant objects.
4. Exoplanet timing channels — Transit timing and astrometric orbit signatures under the TEP proper-time modulation.

## The TEP Research Program

| Paper | Repository | Title | DOI |
|-------|-----------|-------|-----|
| **Paper 0** | [TEP](https://github.com/matthewsmawfield/TEP) | Temporal Equivalence Principle: Dynamic Time & Emergent Light Speed | [10.5281/zenodo.16921911](https://doi.org/10.5281/zenodo.16921911) |
| **Paper 9** | [TEP-EXP](https://github.com/matthewsmawfield/TEP-EXP) | What Do Precision Tests of General Relativity Actually Measure? | [10.5281/zenodo.18109760](https://doi.org/10.5281/zenodo.18109760) |
| **Paper 13** | [TEP-WB](https://github.com/matthewsmawfield/TEP-WB) | Temporal Shear Recovery in Gaia DR3 Wide Binaries | [10.5281/zenodo.19102061](https://doi.org/10.5281/zenodo.19102061) |
| **Paper 35** | **TEP-DR4** (This repo) | Gaia DR4 Epoch Astrometry and the Wide-Field Screening Transition | TBD |

## Pipeline Structure

The pipeline is scaffolded in blocks mirroring the TEP-WB architecture, extended for DR4 epoch astrometry:

```
Block 0 (Steps 000-004): Data Ingestion
  - Gaia DR4 catalogue ingestion via ADQL (wide binaries, epoch astrometry, solar system)
  - Sample selection and quality cuts
  - Cross-matches with spectroscopic surveys (LAMOST, GALAH, APOGEE)

Block I (Steps 005-009): Wide-Binary Screening Transition
  - Kinematic analysis with 3D velocity deprojection
  - Screening transition fit and model comparison
  - Environmental modulation test (|Z| stratification, density dependence)
  - Injection-recovery and advanced diagnostics

Block II (Steps 010-014): Epoch Astrometry Temporal Shear
  - Astrometric time-series analysis for proper-time signatures
  - Per-epoch residual structure and temporal shear extraction
  - Cross-source coherence tests

Block III (Steps 015-019): Solar-System and Exoplanet Channels
  - Minor-planet astrometry: weak-field screening in the outer solar system
  - Exoplanet transit timing and astrometric orbit signatures

Block IV (Steps 020-024): Hardening and Synthesis
  - Referee hardening, triple-contamination forward models
  - Newtonian and MOND/EFE comparison
  - Claim consistency audit and manuscript figure generation
```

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

The built site will be in `site/dist/`. The build also regenerates `35-TEP-DR4-v0.1-Delphi.md` at the repository root.

## Manuscript Editing

Edit `site/components/*.html` files only. The markdown and `site/dist/` files are auto-generated by `npm run build`. Do not edit generated files directly.

## Citation

```bibtex
@misc{smawfield2026dr4,
  title        = {Temporal Equivalence Principle: Gaia DR4 Epoch Astrometry and the Wide-Field Screening Transition},
  author       = {Smawfield, Matthew Lukin},
  year         = {2026},
  note         = {Preprint, Version v0.1 (Delphi)}
}
```

---

## Open Science Statement

These are working preprints shared in the spirit of open science — all manuscripts, analysis code, and data products are openly available under Creative Commons and MIT licenses to encourage and facilitate replication. Feedback and collaboration are warmly invited and welcome.

---

**Contact:** matthew@mlsmawfield.com  
**ORCID:** [0009-0003-8219-3159](https://orcid.org/0009-0003-8219-3159)
