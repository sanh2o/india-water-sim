# IndiaWaterSim — Hybrid All-India Daily Basin Simulator

> **Sources:** IMD, CAMELS-IND (CWC gauges), Copernicus DEM. **Limits:** flows are modelled, weak on dammed rivers such as the Cauvery, and unchecked in the north, where snow is far too low; not for flood warning or engineering. Follow official CWC / IMD / NDMA advisories.

An interactive, browser-local daily hydrology simulator covering **511 Indian sub-basins** (`3,466,285 km²`, `328.5 km³` lumped reservoir storage, `175` outlets) using an HBV-light water balance, exact linear-reservoir reach routing, and monsoon rule-curve reservoirs running inside a Web Worker.

- **Live Simulator (GitHub Pages):** https://sanh2o.github.io/india-water-sim/
- **Study, Cauvery drought sharing:** [same water, two verdicts](https://sanh2o.github.io/india-water-sim/cauvery/) and [what a January check does](https://sanh2o.github.io/india-water-sim/cauvery/timing.html). Data: National Water Data Portal (Karnataka dams, CWC gauges) and CAMELS-IND v2.2.

## Showcase Edition Scope

To keep downloads lightweight on GitHub Pages, this public edition bundles the **5 showcase preset years** (`2019 Floods`, `2015 Drought`, `2018 Kerala`, `2023 Himalaya`, `1972 Deficit`), their exact prior-year warmup packs (`rain/*.bin`), and observed CWC discharge overlays (`obs/{2015,2018,2019}.bin`). The full 1951–2025 daily forcing archive can be rebuilt locally from open IMD and CAMELS-IND sources using `src_build/`.

## Model & Calibration Summary

- **Topology:** 242 Peninsular CAMELS-IND v2.2 gauges (nested via gauge-in-polygon routing with incremental areas) + 269 Priority-Flood D8 sub-basins delineated from a 4 km Copernicus GLO-90 grid.
- **Forcing:** IMD Pune 0.25° daily gridded rainfall and 1° daily Tmax/Tmin with `-6.5 °C/km` elevation lapse correction for Himalayan snowpack.
- **Calibration (Peninsular gauges, 2000 warmup, 2001–2014 fit, 2015–2020 held-out validation):**
  - 202 calibrated / 39 reverted to attribute priors when validation degraded.
  - Median calibration KGE: `0.058 → 0.484`.
  - Median validation KGE: `-0.290 → 0.054` overall; **`0.358`** on unregulated gauges (`n = 74`), `-0.068` on regulated gauges (`n = 76`, reflecting unmodelled real dam release schedules and canal diversions).
- **Exact Python/JS parity & mass balance:** verified against a Numba mirror (`max_diff = 1.81e-5 m³/s`); 2019 water-balance closure `3.38e-15` land / `7.58e-14` water.

## Key Limitations

- Research and educational tool only — **not** an operational flood-warning or engineering-design system.
- IMD grids cover India only; transboundary headwaters (Tibet, Nepal, Bhutan, Pakistan) are not filled with CHIRPS/ERA5.
- Reservoirs follow a stylized monsoon rule curve rather than actual release schedules or irrigation diversions.
- **Rainfall fault, 2011 and 2012:** the IMD grid (and CAMELS-IND, built from it) is wrong over Karnataka in these years: 33% above 211 Cauvery rain gauges in the 2012 monsoon, when it usually reads below them. Both years are in the calibration window; leaving them out changed typical Karnataka monsoon flows by about 3%, so the calibration was kept. Other states were not checked.
- **Weak in the Cauvery:** median 2015–2020 validation KGE is `-0.48` over 21 sub-basins, worse than always guessing the average flow (about `-0.41`).
- Northern DEM sub-basins are uncalibrated (no CWC gauge series in CAMELS-IND north of 24.4°N).

## Local Checks & Rebuild

```bash
node tests/test_core.js
```

To rebuild the full 1951–2025 packs from raw local datasets, set environment variables `IWS_CAMELS_ZIP`, `IWS_DEM_4KM_JSON`, `IWS_INDIA_SOI_GEOJSON`, and `IWS_HYDRODATA_DIR`, then run the scripts in `src_build/`.

## Data Sources & Attribution

- **CAMELS-IND v2.2:** Mangukiya et al. (CC BY 4.0; IMD rainfall, CWC / India-WRIS discharge)
- **IMD Pune:** 0.25° daily gridded rainfall & 1° daily Tmax/Tmin
- **Copernicus GLO-90:** elevation grid for Priority-Flood D8 delineation
- **License:** MIT (simulator code and build scripts)
