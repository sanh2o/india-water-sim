# IndiaWaterSim: master index and status

Started 2026-11-16; resumed **2026-12-22** using local read-only assets across `GlobalFloodBench`, `IndiaGeoHarness`, and `TeraIndia` (bypassing blocked HydroSHEDS downloads). Live public showcase: https://sanh2o.github.io/india-water-sim/

## Status

| Part | State |
|---|---|
| Engine `src_build/core.js` | Done; **9/9 tests pass** (`node tests/test_core.js`). Includes 7-param calibration multipliers (`FC, BETA, LP, PERC, K1, K2, PETM`), snowpack output, `warmupYear()` |
| Basin network `src_build/build_basins.py` | Done; **511 basins** (`242` CAMELS-IND v2.2 Peninsular gauges + `269` Priority-Flood D8 Copernicus 4 km DEM), strict DAG, `3,466,285 km²`, `328.50 km³` storage, `175` outlets, `572` river segments |
| Forcing `src_build/build_forcing.py` | Done; `rain/1951..2025.bin` (IMD 0.25° daily rain + 1° Tmax/Tmin with −6.5 °C/km lapse correction, ~1.09 MB/yr) |
| Observed CWC flows | Done; `obs/1980..2020.bin` (242 CAMELS-IND gauges, m³/s) |
| Calibration `src_build/calibrate_hbv.py` | Done; exact Numba mirror (`max_diff=1.81e-5 m³/s`); `202` calibrated / `39` reverted; cal KGE `0.058 → 0.484`; val KGE `-0.290 → 0.054`; **unregulated (`n=74`) val KGE `0.358`** |
| Browser pack & UI | Done; `india_water_data.js` (`0.72 MB`), `worker.js`, Mineral Editorial `src_build/{head.html, ui.js, assemble_page.py}` → `index.html` (`73 KB`) |
| Verification `tests/verify_sim.py` | PASS: strict DAG, mass balance `3.38e-15` land / `7.58e-14` water (2019), Krishna 2019 `10,844` vs 2015 `1,960 m³/s`, Himalaya Shyok winter snow `10.4 mm` / summer `0.0 mm` |
| Server `server.py`, `waterctl.sh` | Running on `:8793` (Tailscale bind; moved from `:8098` which belongs to `WorldSim`) |

## What is real, inferred or modelled

| Layer | Status |
|---|---|
| Rainfall | Real: IMD 0.25° daily gridded (gauge-based), averaged per sub-basin (India only) |
| Temperature | Real: IMD 1° daily, lapse-rate corrected (−6.5 °C/km) to basin elevation |
| Peninsular sub-basins (242) | Real gauge topology & attributes: CAMELS-IND v2.2 (CC BY 4.0) with observed CWC discharge (1980–2020) |
| Northern/ungauged sub-basins (269) | Derived topology: Priority-Flood D8 on local Copernicus GLO-90 4 km DEM (`IndiaGeoHarness`); regional geology/soil priors + curated major reservoirs |
| Reservoirs | Lumped per sub-basin (CAMELS-IND `total_storage` incremental + curated North dams); rule curve modelled, not real operating schedules |
| Calibration | Upstream-first regularized KGE (2000 warmup, 2001–2014 fit, 2015–2020 val) on Peninsular gauges; Northern DEM basins uncalibrated |
| Routing | Exact linear reservoir per reach (Muskingum X = 0), mass-conserving at daily step |

Research & educational simulator only — not an operational flood-warning or engineering-design system.
