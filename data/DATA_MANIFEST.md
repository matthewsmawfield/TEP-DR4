# TEP-DR4 Data Manifest

## Data Sources

| Source | Provider | Access | Release Date | Status |
|--------|----------|--------|--------------|--------|
| Gaia DR4 (full release) | ESA/Gaia/DPAC | Gaia Archive ADQL | 2 December 2026 | Pending |
| Gaia DR4 epoch astrometry | ESA/Gaia/DPAC | Gaia Archive ADQL | 2 December 2026 | Pending |
| Gaia DR4 radial velocities | ESA/Gaia/DPAC | Gaia Archive ADQL | 2 December 2026 | Pending |
| DR4 epoch prerelease (12 sources) | ESA/Gaia/DPAC | Gaia Archive | June 2026 | Available |
| LAMOST spectroscopic metallicities | LAMOST collaboration | Cross-match | Available | Available |
| GALAH spectroscopic metallicities | GALAH collaboration | Cross-match | Available | Available |
| APOGEE spectroscopic metallicities | SDSS/APOGEE | Cross-match | Available | Available |
| Mamajek stellar properties | Pecaut & Mamajek (2013, updated 2022) | Local file | Available | Available |

## Data Directory Structure

```
data/
├── raw/                # Downloaded raw data (never modified)
│   ├── .gitkeep
│   └── [DR4 data will be downloaded here by step_000]
├── interim/            # Intermediate processing outputs
│   └── .gitkeep
└── processed/          # Final processed catalogs
    └── .gitkeep
```

## Data Flow

1. **Step 000** queries the Gaia Archive via ADQL and saves the wide-binary catalogue to `data/processed/gaia_dr4_wide_binaries.parquet`.
2. **Step 001** applies quality cuts and saves the high-purity sample to `data/processed/clean_binary_sample.parquet`.
3. **Step 010** ingests epoch astrometry time series to `data/processed/epoch_astrometry/`.
4. **Step 015** ingests solar-system object astrometry to `data/processed/solar_system/`.
5. **Step 017** ingests exoplanet data to `data/processed/exoplanets/`.

## Notes

- All data is downloaded automatically by the pipeline. No manual data placement is required.
- Large data files are excluded from git via `.gitignore`. Only `.gitkeep` files and small processed CSVs are committed.
- The 12-source DR4 epoch prerelease (June 2026) may be used for pipeline validation before the full release.
- No data is fabricated or synthesised. All analysis is based on real catalogue outputs.
