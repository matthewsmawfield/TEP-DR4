# TEP-DR4 input and output manifest

## Reconstructing the preprint

The default TEP-WB checkout is the sibling directory. Set TEP_WB_ROOT to use a different checkout.

| Input | Use |
|---|---|
| TEP-WB/data/raw/gaia_dr3_wide_binaries_elbadry.csv | Step 000 reads the parent with original row order and signed 64-bit source identifiers. The reviewed selection has 358,370 pairs. |
| TEP-WB/data/processed/kinematic_results.parquet | Step 006 uses this file for the optional legacy comparison. |
| TEP-WB/data/processed/clean_binary_sample.parquet | Legacy clean-sample mode only |
| TEP-WB/data/raw/all_columns_catalog.fits.gz | Legacy fallback only. Do not use fallback results to report DR4 measurements. |
| Gaia Archive | DR4 astrometry, velocities, AP, NSS, variability, RVS, Solar System and candidate-host tables. Queries are in the numbered ingestion scripts. |
| ESA prerelease transit fixture | The 12 sources in Steps 010–014. This is a separate validation sample. |
| data/theory/MANIFEST.json | Frozen response table inventory |

The raw and processed cache directories are excluded from version control. Keep source identifiers as integers or decimal strings throughout. Do not round-trip them through spreadsheet numeric cells. For another parent or release use an empty cache. Parts of the legacy pipeline reuse filename-based checkpoints.

## Offline validation

The validation directory contains frozen JSON summaries from Steps 016, 018 and 034–039, the Step 037 partition identifiers, the 7,083 pre-veto Step 038 pairs, and SHA-256 checksums. The two membership files come from different samples. The 250 kAU veto includes the 100 kAU veto. Neither is the same as the five internal flags alone. Null JSON values denote missing measurements. The files permit numerical checks without downloading raw astrometry. A fresh catalogue reconstruction requires the external inputs above.

## Supplemental force profiles

The response files for ambient shear 0.020, 0.075 and 0.400 store transverse and parallel profiles, hashes of the Paper 0 solvers and the maximum interior residual norm. The frozen copies suffice for analysis. To regenerate them with the adjacent TEP source tree, run python3 scripts/extend_response.py. Compare the embedded solver hashes and the table values before updating the inventory. The residual measures discrete solver convergence and does not bound grid discretization error.
