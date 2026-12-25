# CI-MABC

**Climate Imprint – Markov-Chain-Aware Bias Correction**

R code for: Nguyen, N.K.H., Dairaku, K., & Xu, W.R. (2026). Multivariate bias correction of downscaled CMIP6 moist heatwave projections: the Climate Imprint–Markov-Chain-Aware Bias Correction (CI-MABC). *Weather and Climate Extremes*. https://doi.org/10.1016/j.wace.2026.100996

## Contents

`ci_mabc-script.R`:
- CI-MABC, a state-conditional bias correction of daily tasmax (°C) and hurs (%)
- three benchmarks (R2D2, MBCn, MRec)
- evaluation plots
- Moist HW event detection (runs of at least three consecutive days) and the six indicators of the paper (N, TD, D, LD, I, Peak_event)

Sample data (ACCESS-CM2 and MSWX) are on Zenodo: https://doi.org/10.5281/zenodo.23408224

## Usage

1. Download the sample data from Zenodo.
2. Set the file paths in `USER SETTINGS`, choose `MODE` and run the script.
   - `"cal_val"`: calibration 1981–1998, validation 1999–2014
   - `"full"`: calibration 1981–2014, correction 2015–2100

Packages: `terra`, `parallel`; `rnaturalearth` and `rnaturalearthdata` for the land mask; `MBC`, `FNN` and `SBCK` for the benchmarks.

The sample covers one of the 17 GCMs and illustrates the workflow; it does not reproduce the ensemble results of the paper.

## Citation

Please cite the paper and the Zenodo record above.

## Licence

Code: MIT. The sample data on Zenodo are under CC BY-NC 4.0.

Contact: hongnguyen.ngock2@gmail.com
