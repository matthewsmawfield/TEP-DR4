# Temporal Equivalence Principle: Gaia DR4 Wide-Binary Screening, Environmental Modulation, and Cross-Scale Astrometric Tests

[![License: CC BY 4.0](https://img.shields.io/badge/License-CC%20BY%204.0-lightgrey.svg)](https://creativecommons.org/licenses/by/4.0/)

![TEP-DR4: Gaia DR4 Wide-Binary Screening](site/public/image.webp)

**Author:** Matthew Lukin Smawfield  
**Version:** v0.1 (Delphi)  
**Date:** First published: 17 December 2026 · Last modified: 17 December 2026  
**Status:** Preprint  
**DOI:** TBD (assigned at first publication)  
**Website:** [https://mlsmawfield.com/tep/dr4/](https://mlsmawfield.com/tep/dr4/)  
**Paper Series:** TEP Series: Paper 35 (Gaia DR4 Wide-Binary Screening & Cross-Scale Astrometry)

## Abstract

<!-- Generated from site/components/1_abstract.html; update the manuscript source, then run tools/sync_current_corpus_readmes.py. -->

Gaia Data Release 4 (66 months of astrometry, expanded radial velocities, spectroscopic stellar masses, and four-table non-single-star catalogs) enables direct tests of weak-field gravity ($a \lesssim 10^{-10}\,\mathrm{m\,s^{-2}}$) free of the main selection and calibration ambiguities of Gaia DR3. We present a four-channel Gaia DR4 observational test of the Temporal Equivalence Principle (TEP), in which a universally coupled conformal scalar field rescales proper time and generates an environmentally screened Temporal Shear.

First, confirming wide binaries solely via scale-free DR4 radial velocities and parallaxes ($\ge 96.5\%$–$99.1\%$ purity from local sky-shuffle controls) removes the proper-motion circularity of $R_{\rm chance\_align}$ thresholds and shows that intermediate-$R$ outer pairs carry genuine high-velocity binaries ($p < 0.0005$). Across 2,798 RV-confirmed binaries with direct DR4 FLAME spectroscopic stellar masses (`mass_flame_spec`) and exact 3D spherical perspective subtraction, outer binaries ($s \ge 10$ kAU) exceed inner binaries ($s < 1$ kAU) by a noise-corrected RMS ratio of $1.176$ ($[1.104, 1.252]$, $p < 0.0003$; $1.113$, $p < 0.0003$ inside the strictly distance-matched $d < 450$ pc range). This excess survives vetoing all four Gaia DR4 non-single-star tables ($1.176$ overall; $1.118$ for $d < 450$ pc), persists within the $\tilde{v} < 1.5$ bound core ($1.119$, $p < 0.0003$), is sky-plane isotropic ($R_{\rm rad}/R_{\rm tan} = 1.003$, $\gamma$ KS $p = 0.478$), persists at fixed angular separation ($\theta \in [20'', 80'']$: $1.165$, $p = 0.0037$), and collapses across stellar mass bins onto a common curve in internal acceleration $g_N = GM_{\rm spec}/s^2$ ($\chi^2_3 = 0.96$, $p = 0.811$).

Second, in a strictly `source_id`-deduplicated 9-bin covariance comparison combining the 6-bin $g_N$ curve with a disjoint 3-bin matched Galactic-$|Z|$ environmental differential ($N_{\rm disjoint} = 4{,}774$), the 3D-Galactic TEP PDE ($u_{\rm mid} = 0.35$, DR3-fixed $p = 1/2$) achieves $\chi^2 = 3.95$ ($8$ dof, $p = 0.862$), favored over Newtonian gravity ($\chi^2 = 35.64$, $\Delta\mathrm{AIC} = +29.7$), Newtonian plus 20% filtered triples ($\chi^2 = 18.76$, $\Delta\mathrm{AIC} = +14.8$; 5-statistic $\chi^2_{\rm cov} = 62.1$), Standard-$\nu$ MOND+EFE ($\chi^2 = 26.85$, $\Delta\mathrm{AIC} = +20.9$), and RAR MOND+EFE ($\chi^2 = 9.78$, $\Delta\mathrm{AIC} = +3.8$), with an equal-distance ($200$–$450$ pc) RV vertical rise ($+0.086$) opposite in sign to MOND+EFE ($-0.004$). Expanding via half-billion-star `gaiadr4.ap_xp` FLAME masses to 4,354 RV-confirmed binaries (3,973 after vetoing all five 66-month multiplicity and RVS SB2 channels including partner-matched $<4''$ third-star triples, where empirical multiplicity is $10.17\%$ inner versus $8.17\%$ outer, $p = 0.143$) yields a vetoed boost of $1.185$ ($1.196$ under twelve purity cuts; $1.132$ bound core), sharpens the equal-distance ($200$–$450$ pc) five-channel RVS-spectroscopic vertical $|Z|$ step to $+0.120 \pm 0.053$ ($p = 0.0147$; $+0.037 \pm 0.023\,\mathrm{km\,s^{-1}}$, $p = 0.0553$ on the mass-free Kepler invariant), confirms invariance across Galactic hemispheres ($1.163$ North, $1.206$ South), pure main-sequence stars ($1.158$), metallicity splits ($1.143$ metal-rich, $1.255$ metal-poor), and distance shells ($1.135$ for $d < 200$ pc, $1.125$ for $200$–$450$ pc, $1.144$ for $d < 450$ pc), and sharpens the strictly pair-disjoint 9-bin preference ($3{,}973 + 4{,}700 = 8{,}673$ systems): TEP $\chi^2 = 10.03$ ($p_{\rm sym} = 0.348$, $p_{\rm cons} = 0.263$) versus Newton $\chi^2 = 54.79$ ($p = 1.34 \times 10^{-8}$, $\Delta\mathrm{AIC}_{\rm sym/cons} = +44.8/+42.8$), Standard-$\nu$ MOND+EFE $\chi^2 = 40.22$ ($\Delta\mathrm{AIC} = +30.2/+28.2$), Newtonian plus 20% triples $\chi^2 = 27.20$ ($\Delta\mathrm{AIC} = +19.2/+17.2$), and McGaugh RAR MOND+EFE $\chi^2 = 17.30$ ($p = 0.044$, $\Delta\mathrm{AIC} = +7.3/+5.3$).

Third, orthogonal DR4 controls confirm high-acceleration screening and reference-frame stability: 1,884 bright quasars bound coherent sky acceleration to $3.30\,\mu\mathrm{as\,yr^{-2}}$; 194,141 per-transit Solar System residuals out to Eris ($96.2$ AU) and Sedna ($a = 488$ AU) remain flat ($0.96$–$1.03$, $|a_{\rm anom}| \le 8.4 \times 10^{-12}\,\mathrm{m\,s^{-2}}$, excluding naive $n = 2$ inward extrapolation by $>50\times$); and 4,177 astrometric exoplanet orbits ($0.2$–$3$ AU) show zero matched-$|Z|$ excess ($p = 0.297$). The transit-level epoch-astrometry pipeline is validated on the 12-source DR4 prerelease fixture (diagnosing 1D scan-law aliasing) and awaits ESA DataLink stability for bulk stellar transit ingestion.

Keywords: Temporal Equivalence Principle – Gaia DR4 – wide binaries – weak-field gravity – environmental screening – radial velocities – spectroscopic masses – solar-system astrometry – exoplanet orbits – MOND

Current manuscript source: [1_abstract.html](site/components/1_abstract.html).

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
| **Paper 35** | **TEP-DR4** (This repo) | Gaia DR4 Wide-Binary Screening, Environmental Modulation, and Cross-Scale Astrometric Tests | TBD |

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

The built site will be in `site/dist/`. The build also regenerates `G35-TEP-DR4-v0.1-Delphi.md` at the repository root.

## Manuscript Editing

Edit `site/components/*.html` files only. The markdown and `site/dist/` files are auto-generated by `npm run build`. Do not edit generated files directly.

## Citation

```bibtex
@misc{smawfield2026dr4,
  title        = {Temporal Equivalence Principle: Gaia DR4 Wide-Binary Screening, Environmental Modulation, and Cross-Scale Astrometric Tests},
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
