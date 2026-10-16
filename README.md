# CI-MABC

**Climate Imprint – Markov-Chain-Aware Bias Correction**

Reference R implementation accompanying:

> Nguyen, N.K.H., Dairaku, K., & Xu, W.R. (2026). *Multivariate bias correction of downscaled CMIP6 moist heatwave projections: the Climate Imprint–Markov-Chain-Aware Bias Correction (CI-MABC).* Manuscript.

Sample data (ACCESS-CM2, historical + SSP585, over 102–110°E, 8–16°N) are archived on Figshare: [10.6084/m9.figshare.34594296](https://doi.org/10.6084/m9.figshare.34594296).

---

## What CI-MABC does

CI-MABC bias-corrects a **pair of daily variables** — `tasmax` (daily maximum temperature, °C) and `hurs` (daily mean relative humidity, %) — of one downscaled climate model against one gridded observational reference, independently at every grid cell.

The correction is **conditioned on the transition between thermodynamic states**: each day is labelled by the state of the previous day and the state of the current day, and a bivariate quantile mapping is estimated and applied separately within each `(season × previous state × current state)` group. This preserves the day-to-day persistence of **moist heatwaves** (compound hot-humid extremes), which pooled univariate or marginal multivariate bias-correction methods tend to destroy.

Three multivariate benchmarks used in the paper (**R2D2**, **MBCn**, **MRec**) are included in the same script and run under exactly the same stratification, so the comparison in the paper can be reproduced with a single code path.

### What CI-MABC does *not* do

It does **not** alter the sequence of states. No transition matrix is estimated to change the modelled sequence, and no state is simulated stochastically — the ordered state pair only decides *which days are corrected together*. The raw GCM is **never** fed into the correction and is **never** remapped.

---

## Repository contents

| File | Purpose |
|---|---|
| `mabc.R` | Full reference implementation. One script, A→Z, no external modules. |
| `README.md` | This file. |

Sample NetCDF inputs are **not** stored in this repository (they are ~1.6 GB). Download them from the Figshare record above.

---

## Requirements

- Required packages: `terra`, `parallel` (base)
- Optional (only needed for the benchmark methods): `MBC`, `FNN`, `SBCK`

```r
install.packages(c("terra", "MBC", "FNN", "SBCK"))
```

- **Memory**: the grid is processed in chunks of `CHUNK_SIZE` cells, so peak memory is set by the length of the daily series, not by the size of the grid. The provided sample runs comfortably in < 16 GB RAM.
- **Cores**: parallelised via `parallel::makeCluster`. Default `N_CORES = min(8, detectCores() - 2)`.

---

## Inputs

All inputs are NetCDF files on a **daily time axis**.

| Variable | File (USER SETTINGS) | Notes |
|---|---|---|
| Observations | `OBS_FILE` | Must contain `tasmax` (°C) and `hurs` (%). |
| Model `tasmax` after Climate Imprint downscaling | `MOD_TAS_FILE` | Same grid as OBS. CI prior of the paper. |
| Model `hurs` after Climate Imprint downscaling | `MOD_HURS_FILE` | Same grid as OBS. |
| Raw GCM `tasmax` (plot-only, optional) | `GCM_TAS_FILE` | Native coarse grid, never resampled. |
| Raw GCM `hurs` (plot-only, optional) | `GCM_HURS_FILE` | Native coarse grid, never resampled. |

The Climate Imprint (CI) downscaling itself is **not** part of this repository. It is implemented in the [`ClimDown`](https://cran.r-project.org/package=ClimDown) R package (`ci.netcdf.wrapper`), after Hunter & Meentemeyer (2005).

---

## Two run modes

Set `MODE` at the top of `mabc.R`:

- **`MODE = "cal_val"`** — split-sample validation. CAL = 1981–1998 estimates the correction; APP = 1999–2014 serves as the independent VAL period for which OBS exist. The grid is run in memory, nothing is written to disk, and the evaluation plot block at the end compares **GCM** (raw, native coarse grid, drawn as-is), **OBS**, **CI** (input) and **CI-MABC** (output).
- **`MODE = "full"`** — production run. CAL = 1981–2014 estimates the correction and APP = 2015–2100 is corrected for projections. OBS do not exist in APP; the plot block is skipped. NetCDF files are written if `WRITE_NC = TRUE`.

---

## Quick start

1. Download sample data from [Figshare](https://doi.org/10.6084/m9.figshare.34594296) (`obs_hurs_tasmax.nc`, `ci_tasmax_histssp585_ACCESS-CM2.nc`, `ci_hurs_histssp585_ACCESS-CM2.nc`, and optionally `gcm_tasmax_histssp585_ACCESS-CM2.nc`, `gcm_hurs_histssp585_ACCESS-CM2.nc`).
2. Open `mabc.R` and edit the file paths in the `USER SETTINGS` block (`OBS_FILE`, `MOD_TAS_FILE`, `MOD_HURS_FILE`, optional `GCM_*_FILE`, and `OUT_DIR`).
3. Keep the defaults (`MODE = "cal_val"`, `METHOD = "MABC"`) for the validation workflow, then run the whole script.
4. Switch to `MODE = "full"` and `WRITE_NC = TRUE` to produce the bias-corrected NetCDF files for 2015–2100.

---

## Key parameters

Defined at the top of `mabc.R`. Defaults match the paper.

| Parameter | Default | Meaning |
|---|---|---|
| `METHOD` | `"MABC"` | `"MABC"` = CI-MABC. Benchmarks: `"R2D2"`, `"MBCn"`, `"MRec"`. |
| `USE_MARKOV` | `TRUE` | `TRUE` = condition on (previous state, current state). `FALSE` = ablation (`S3b-noMk` in the paper). |
| `Q_HW` | `0.90` | Heatwave temperature threshold (quantile of daily `tasmax`). |
| `RH_MOIST` | `66.0` | Moisture threshold (% rh). |
| `N_STATES` | `3` | 3 states (non-HW / Moist HW / non-moist HW). Set to `4` to add a pre-HW buffer at `Q_PRE`. |
| `WARM_MONTHS` | `5:10` | Warm season MJJASO; cool is NDJFMA. Correction is per seasonal block. |
| `MIN_OBS` | `10` | `N_min` — minimum days per group before a group-wise correction is attempted. |
| `FALLBACK` | `"raw"` | Below `N_min`: `"raw"` keeps the CI value (used in the paper), `"pooled"` uses the provisional pooled-QDM value. |
| `N_BINS_MAX` | `5` | Max `tasmax` bins for conditional rh mapping. |
| `FIX_REF` | `TRUE` | QDM reference is the uncorrected model CAL, grouped by the states of the corrected series. |

Map from code to the equations of the paper:

| Code | Paper |
|---|---|
| `classify_state()` | the three states $S_t$ (Eq. 1) |
| `eqm1d()` | empirical quantile mapping, historical |
| `qdm1d()` | quantile delta mapping, application |
| `apply_hurs_bins()` | rh mapped conditionally within tasmax bins |
| `ci_mabc()` STEP 3 | historical correction within each group |
| `ci_mabc()` STEP 4 | first pass: pooled QDM → provisional states |
| `ci_mabc()` STEP 5 | application-period correction within each group |

---

## Output

- **`MODE = "full"` and `WRITE_NC = TRUE`**: two NetCDF files (`tasmax`, `hurs`) covering `CAL_YEARS + APP_YEARS`, same grid and calendar as the model input. Cells that cannot be corrected (constant or non-finite series) are written as `NA` rather than left uncorrected. Files are named `CI-<METHOD>_<var>_<OUT_TAG>.nc` under `OUT_DIR`.
- **`MODE = "cal_val"`**: nothing is written. Corrected matrices live in `out_t` / `out_h` and feed the evaluation plots.

Group / state diagnostics are printed per cell (demo) and aggregated over the whole grid.

---

## Study region and models

- **Region**: Lower Mekong lowlands (102–110°E, 8–16°N), covering the Vietnam–Cambodia Mekong Delta and the Tonlé Sap floodplain.
- **Sample model in this repository**: ACCESS-CM2, historical + SSP585.
- **Full study**: 17 CMIP6 models (see paper Table 1). Other models are available via ESGF.

---

## Citation

If you use this code, please cite the manuscript and the Figshare record:

```bibtex
@dataset{nguyen2026cimabc_code,
  author       = {Nguyen, Ngoc Kim Hong and Dairaku, Koji and Xu, Weixuan},
  title        = {Code and sample data for ``Multivariate bias correction of
                  downscaled CMIP6 moist heatwave projections: the Climate
                  Imprint--Markov-Chain-Aware Bias Correction (CI-MABC)''},
  month        = oct,
  year         = 2026,
  publisher    = {Figshare},
  version      = {v1},
  doi          = {10.6084/m9.figshare.34594296},
  url          = {https://doi.org/10.6084/m9.figshare.34594296}
}
```

---

## License

Code and sample data are released under **CC BY 4.0** (see Figshare record).

---

## Contact

- Corresponding author: **Nguyen Ngoc Kim Hong** ([@HongNguyenNK](https://github.com/HongNguyenNK)) hongnguyen.ngock2@gmail.com
