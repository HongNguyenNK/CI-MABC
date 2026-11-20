# CI-MABC

**Climate Imprint – Markov-Chain-Aware Bias Correction**

Reference R implementation accompanying:

> Nguyen, N.K.H., Dairaku, K., & Xu, W.R. (2026). *Multivariate bias correction of downscaled CMIP6 moist heatwave projections: the Climate Imprint–Markov-Chain-Aware Bias Correction (CI-MABC).* Manuscript, *Weather and Climate Extremes*.

Code and sample data (ACCESS-CM2, historical + SSP585, 102–110°E, 8–16°N) are archived on Zenodo: [10.5281/zenodo.23408224](https://doi.org/10.5281/zenodo.23408224).

---

## What it does

CI-MABC bias-corrects daily `tasmax` (°C) and `hurs` (%) of one downscaled model against one gridded observational dataset, independently at every grid cell.

Each day is labelled with a thermodynamic state (non-HW / Moist HW / non-moist HW). The correction is estimated and applied separately within each `(season × previous-day state × current-day state)` group. Inside a group, `tasmax` is mapped by quantile mapping and `hurs` is mapped conditionally within `tasmax` bins.

It does **not** change the sequence of states: no transition matrix is fitted and nothing is simulated. The state pair only decides which days are corrected together. The raw GCM is never used in the correction.

The script also contains three benchmarks (**R2D2**, **MBCn**, **MRec**). They use the same CAL/APP split and are applied per season block (MJJASO / NDJFMA), without state-pair grouping.

---

## Files

| File | Purpose |
|---|---|
| `mabc.R` | Full implementation, one script. |
| `README.md` | This file. |

Input NetCDF files are not stored in this repository. Download them from the [Zenodo record](https://doi.org/10.5281/zenodo.23408224).

---

## Requirements

- `terra`, `parallel` (base R)
- Benchmarks only: `MBC`, `FNN` (R2D2, MBCn), `SBCK` (MRec)
- Land mask only (`MASK_LAND = TRUE`): `rnaturalearth`, `rnaturalearthdata`

```r
install.packages(c("terra", "MBC", "FNN", "SBCK", "rnaturalearth", "rnaturalearthdata"))
```

All input series are read into memory, so RAM grows with grid size × number of days. Cells are sent to the workers in chunks of `CHUNK_SIZE`; `N_CORES` defaults to `min(8, detectCores() - 2)`.

---

## Inputs

Daily NetCDF files, set in the `USER SETTINGS` block:

| Setting | Content |
|---|---|
| `OBS_FILE` | Observations with variables `tasmax` and `hurs`. |
| `MOD_TAS_FILE`, `MOD_HURS_FILE` | Model after Climate Imprint (CI) downscaling, same grid as OBS. |
| `GCM_TAS_FILE`, `GCM_HURS_FILE` | Optional, plots only (`cal_val`). Raw GCM on its native grid, cropped to the OBS extent, not resampled. Skipped if the files do not exist. |

Sample files on Zenodo: `obs_hurs_tasmax.nc`, `ci_tasmax_histssp585_ACCESS-CM2.nc`, `ci_hurs_histssp585_ACCESS-CM2.nc`, `gcm_tasmax_histssp585_ACCESS-CM2.nc`, `gcm_hurs_histssp585_ACCESS-CM2.nc`.

The CI downscaling itself is not included; it is available in the [`ClimDown`](https://cran.r-project.org/package=ClimDown) R package (Hunter & Meentemeyer, 2005).

---

## Run modes

| `MODE` | Calibration | Application | Result |
|---|---|---|---|
| `"cal_val"` | 1981–1998 | 1999–2014 (validation) | Kept in memory (`out_t`, `out_h`); evaluation plots (maps, PDFs, Q-Q, cor(tasmax, hurs)) of GCM / OBS / CI / CI-MABC. Nothing is written. |
| `"full"` | 1981–2014 | 2015–2100 | NetCDF written if `WRITE_NC = TRUE`. No plots. |

Set `RUN_SINGLE_CELL_DEMO = TRUE` to run one cell only and print its diagnostics.

---

## Quick start

1. Download the sample files from Zenodo.
2. Edit the paths in `USER SETTINGS` (`OBS_FILE`, `MOD_*_FILE`, optional `GCM_*_FILE`, `OUT_DIR`).
3. Run the whole script with the defaults (`MODE = "cal_val"`, `METHOD = "MABC"`).
4. For projections, set `MODE = "full"` and `WRITE_NC = TRUE`.

---

## Main parameters (defaults = paper)

| Parameter | Default | Meaning |
|---|---|---|
| `METHOD` | `"MABC"` | `"MABC"`, or benchmark `"R2D2"`, `"MBCn"`, `"MRec"`. |
| `USE_MARKOV` | `TRUE` | `FALSE` = current state only (ablation `S3b-noMk`). |
| `Q_HW` | `0.90` | HW threshold: quantile of MJJASO daily `tasmax` in CAL, computed per dataset and kept fixed for APP. |
| `RH_MOIST` | `66` | Moist threshold (% rh). |
| `N_STATES` | `3` | `4` adds a pre-HW state at `Q_PRE = 0.75`. |
| `WARM_MONTHS` | `5:10` | Warm season MJJASO; the rest is the cool season. |
| `MIN_OBS` | `10` | Minimum days per group (`N_min`). |
| `FALLBACK` | `"raw"` | Group below `N_min` in APP: `"raw"` keeps the CI value, `"pooled"` uses the pooled-QDM value. In CAL such groups always keep the CI value. |
| `N_BINS_MAX` | `5` | Max `tasmax` bins for the conditional `hurs` mapping. |
| `FIX_REF` | `TRUE` | QDM reference = uncorrected model CAL, grouped by the states of the corrected CAL. |
| `MASK_LAND` | `TRUE` | Maps show land cells only (Natural Earth 1:50m, land fraction ≥ `LAND_FRAC` = 0.5). The correction and the output cover all cells. |
| `PRINT_DIAG` | `FALSE` | Print grid-wide diagnostics; they are always kept in `diag_all`. |
| `PLOT_WINDOW` | `FALSE` | `FALSE` = plots go to the current device (e.g. RStudio Plots pane); `TRUE` = one new window per figure. |

Code-to-paper map:

| Code | Paper |
|---|---|
| `classify_state()` | states $S_t$ (Eq. 1) |
| `eqm1d()` | empirical quantile mapping, CAL (Eq. 2) |
| `qdm1d()` | quantile delta mapping, APP (additive for `tasmax`, multiplicative for `hurs`) |
| `apply_hurs_bins()` | `hurs` mapped within `tasmax` bins |
| `ci_mabc()` STEP 3 | CAL correction within each group |
| `ci_mabc()` STEP 4 | pooled QDM → provisional APP states |
| `ci_mabc()` STEP 5 | APP correction within each group |

---

## Output

`MODE = "full"`, `WRITE_NC = TRUE`: two files in `OUT_DIR`, `CI-<METHOD>_tasmax_<OUT_TAG>.nc` and `CI-<METHOD>_hurs_<OUT_TAG>.nc`, covering CAL + APP on the model grid and calendar.

- Cells where the correction fails (e.g. a constant series) are set to `NA`.
- Cells with missing values in the inputs are skipped and keep the input values.

For `METHOD = "MABC"`, group and state diagnostics aggregated over the grid are stored in `diag_all`.

---

## Citation

```bibtex
@software{nguyen2026cimabc_code,
  author    = {Nguyen, Ngoc Kim Hong and Dairaku, Koji and Xu, Weixuan Rosa},
  title     = {Code for ``Multivariate bias correction of downscaled CMIP6
               moist heatwave projections: the Climate Imprint--Markov-Chain-Aware
               Bias Correction (CI-MABC)''},
  month     = oct,
  year      = 2026,
  publisher = {Zenodo},
  doi       = {10.5281/zenodo.23408224},
  url       = {https://doi.org/10.5281/zenodo.23408224}
}
```

## Note

This is research code written by the author, not a professionally developed software package.

## License

CC BY 4.0.

## Contact

Nguyen Ngoc Kim Hong ([@HongNguyenNK](https://github.com/HongNguyenNK)), hongnguyen.ngock2@gmail.com
