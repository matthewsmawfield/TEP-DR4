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

Gaia Data Release 4 (66 months of astrometry, expanded radial velocities, FLAME evolutionary masses, and five-channel multiplicity catalogs) enables direct weak-field gravity tests ($a \lesssim 10^{-10}\,\mathrm{m\,s^{-2}}$) free of the main selection and calibration ambiguities of Gaia DR3. We test the Temporal Equivalence Principle (TEP)—in which a universally coupled conformal scalar field generates an environmentally screened Temporal Shear—across four Gaia DR4 channels.

Confirming wide binaries solely via scale-free DR4 radial velocities and parallaxes ($\ge 96.5\%$–$99.1\%$ purity from sky-shuffle controls) removes proper-motion selection circularity. Across a magnitude-uniform $G_{\max} < 14.5$ all-separation expansion ($N = 7{,}083$ RV-confirmed FLAME binaries; $3{,}973$ in the five-channel census) with 3D spherical perspective subtraction, vetoing all five internal 66-month multiplicity channels plus live $<100$ kAU wide-field degrouping against 1,221,272 Gaia DR4 field stars (combined six-channel incidence $14.64\%$ inner vs. $12.16\%$ outer, $p = 0.119$) leaves $N = 6{,}240$ isolated binaries with an outer-to-inner ($s \ge 10$ vs. $<1$ kAU) RMS velocity ratio of $1.190$ ($p < 0.0003$; $1.174$ under $<250$ kAU Jacobi degrouping; $1.145$ Huber M-estimator; $1.153$ interquartile mean; $1.086$ for $\tilde{v} < 1.25$; and $1.185$ on the $N = 3{,}973$ subset, $1.196$ under twelve purity cuts, $1.132$ for $\tilde{v} < 1.5$). The excess is sky-plane isotropic ($R_{\rm rad}/R_{\rm tan} = 1.003$), persists at fixed angular separation ($1.165$, $p = 0.0037$) and narrow distance shells, collapses across masses onto internal acceleration $g_N = GM/s^2$ ($\chi^2_3 = 0.96$), and is excluded across both a 30-model hidden-triple completeness grid (max core ratio $1.018$; $\chi^2_5 \ge 34.20$, $p \le 2.2 \times 10^{-6}$) and a 20-model long-period ($6$–$1{,}000$ yr) triple $\times$ eccentricity-gradient evasion grid (max Huber ratio $1.059$; $\chi^2_{\rm cov} \ge 38.94$, $p < 2.5 \times 10^{-7}$).

Calibrating ambient shear solely on local midplane binaries ($|Z| < 100$ pc, $d < 200$ pc: $\hat u_{\rm mid} = 0.315$, DR3-fixed $p = 1/2$) predicts three disjoint held-out $|Z|$ strata with zero free parameters ($\chi^2_3 = 0.02$, $p = 0.999$ vs. Newton $\chi^2_3 = 18.15$) and matches the independent `strat50k` RV boost ($1.255$ predicted vs. $1.255$ observed). Across the enlarged strictly pair-disjoint dataset ($6{,}240 + 4{,}608 = 10{,}848$ systems; $|S_1 \cap S_2| = 0$ shared stars verified), 1-parameter coupled Milky Way quadrature TEP ($u_{\rm eff}(|Z|) = [u_{\rm kin}^2 + u_\rho^2\rho_b(|Z|)/\rho_b(0)]^{1/2}$ with fixed $u_{\rm kin} = 0.1629$ and split-hemisphere cross-validated $\hat{u}_\rho = 0.450$) achieves 9-bin $\chi^2 = 6.85$ ($p = 0.553$; $7.18$ for DR3 $p = 1/2$ TEP) and 15-bin 2D $(g_N \times |Z|)$ $\chi^2 = 12.11$ ($p = 0.597$), outperforming Newton ($\Delta\mathrm{AIC}_9 = +65.1$), Standard-$\nu$ MOND+EFE ($+49.4$), triples ($+12.6$ in 9-bin; $+20.2$ in 15-bin), and McGaugh RAR MOND+EFE ($\chi^2_9 = 27.01$, $p = 0.00140$, $\Delta\mathrm{AIC}_9 = +18.2$; $\Delta\mathrm{AIC}_{15} = +8.3$). At matched distance ($180$–$450$ pc) and under 1:1 $(\ln d, \ln M, \ln s)$ caliper matching, six-channel-degrouped outer binaries rise with $|Z|$ by $+0.119 \pm 0.051$ ($p_{\rm 1s} = 0.0083$; caliper Huber $+0.130 \pm 0.065$, $p_{\rm 1s} = 0.0227$; bound-core caliper $+0.114 \pm 0.056$, $p_{\rm 1s} = 0.0187$), matching TEP and opposing MOND+EFE.

Orthogonal DR4 controls confirm high-acceleration screening: an all-sky vector spherical harmonic fit across 23,993 bright quasars directly recovers the Galactocentric secular aberration dipole ($6.00 \pm 0.41\,\mu\mathrm{as\,yr^{-1}}$ toward $l = 358.8^\circ, b = -0.5^\circ$) while bounding residual non-aberration dipole ($0.96\,\mu\mathrm{as\,yr^{-1}}$, $p = 0.119$) and $\ell = 2$ quadrupole shear ($0.75\,\mu\mathrm{as\,yr^{-1}}$ RMS); 194,141 Solar System transit residuals out to Eris ($r = 96.2$ AU) and Sedna ($r = 85.3$ AU) remain flat ($0.96$–$1.03$) with an exact DOP853 absorption-corrected 95% upper limit $|a_{\rm anom}| < 2.12 \times 10^{-12}\,\mathrm{m\,s^{-2}}$ ($204\times$ below naive $n = 2$ extrapolation; $4.2\sigma$ on outer TNOs alone); and 4,177 exoplanet orbits ($0.2$–$3$ AU) show no detected matched-$|Z|$ excess ($p = 0.297$; $p = 0.922$ when also matching on scan-law transit count). The per-transit epoch-astrometry pipeline is validated on the 12-source prerelease fixture awaiting bulk DataLink stability.

Keywords: Temporal Equivalence Principle – Gaia DR4 – wide binaries – weak-field gravity – environmental screening – radial velocities – FLAME masses – solar-system astrometry – exoplanet orbits – MOND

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
