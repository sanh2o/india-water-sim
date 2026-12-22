#!/usr/bin/env python3
"""Build compact IMD daily forcing packs (1951-2025) and observed CWC streamflow packs (1980-2020).

Reads:
  - ~/hydrodata/work/basins.npz, ~/hydrodata/work/basins_geo.json
  - ~/hydrodata/raw/imd_rain/rain_YYYY.bin  (129x135, <f4, lat=6.5+0.25*i south->north, lon=66.5+0.25*j)
  - ~/hydrodata/raw/imd_temp/{tmax,tmin}_YYYY.bin (31x31, <f4, lat=7.5+1.0*i south->north, lon=67.5+1.0*j)
  - $IWS_DEM_4KM_JSON (for 1-deg cell mean elevation lapse correction)
  - $IWS_CAMELS_ZIP (streamflow_observed.csv, m3/s)

Writes:
  - ~/projects/IndiaWaterSim/main/rain/YYYY.bin (1951..2025)
      Header: 4 x uint16 LE: [magic=0x4957, year, days, n_basins]
      Body:
        rain: uint16[days * n] tenths of mm
        tmax: int16[days * n]  tenths of deg C
        tmin: int16[days * n]  tenths of deg C
  - ~/projects/IndiaWaterSim/main/obs/YYYY.bin (1980..2020)
      Header: 4 x uint16 LE: [magic=0x4F42, year, days, n_gauged]
      Body:
        q_obs: float32[days * n_gauged] in m3/s (NaN where missing)
  - ~/hydrodata/work/forcing_meta.json
"""
from __future__ import annotations

import base64
import calendar
import csv
import io
import json
import os
import pathlib
import struct
import zipfile
from collections import defaultdict

import numpy as np
from shapely.geometry import Point, Polygon
from shapely.prepared import prep

RAW = pathlib.Path.home() / "hydrodata" / "raw"
WORK = pathlib.Path.home() / "hydrodata" / "work"
MAIN = pathlib.Path(__file__).resolve().parents[1]
RAIN_OUT = MAIN / "rain"
OBS_OUT = MAIN / "obs"
DEM_4KM_JSON = pathlib.Path(os.environ.get("IWS_DEM_4KM_JSON", "raw_data/india_dem_4km.json"))
CAMELS_ZIP = pathlib.Path(os.environ.get("IWS_CAMELS_ZIP", "raw_data/camels_ind/india.zip"))

RLAT = 6.5 + 0.25 * np.arange(129, dtype=np.float64)
RLON = 66.5 + 0.25 * np.arange(135, dtype=np.float64)
TLAT = 7.5 + 1.0 * np.arange(31, dtype=np.float64)
TLON = 67.5 + 1.0 * np.arange(31, dtype=np.float64)


def norm_id(s: str) -> str:
    return str(int(str(s).strip())).zfill(5)


def compute_dem_cell_elev_1deg() -> np.ndarray:
    """Mean DEM elevation (m) inside each 1-deg IMD temp grid cell."""
    with open(DEM_4KM_JSON) as f:
        d = json.load(f)
    R, C = int(d["rows"]), int(d["cols"])
    lat_max = float(d["lat_max"])
    lon_min = float(d["lon_min"])
    step = float(d["step_deg"])
    nodata = int(d["nodata"])
    dem = np.frombuffer(base64.b64decode(d["data_b64"]), dtype=np.int16).reshape(R, C)

    lats = lat_max - (np.arange(R) + 0.5) * step
    lons = lon_min + (np.arange(C) + 0.5) * step

    cell_elev = np.full((31, 31), np.nan, dtype=np.float64)
    for i, la in enumerate(TLAT):
        rm = (lats >= la - 0.5) & (lats < la + 0.5)
        if not rm.any():
            continue
        for j, lo in enumerate(TLON):
            cm = (lons >= lo - 0.5) & (lons < lo + 0.5)
            if not cm.any():
                continue
            sub = dem[np.ix_(rm, cm)]
            v = sub[sub != nodata]
            if v.size > 0:
                cell_elev[i, j] = float(np.maximum(0.0, v).mean())
    return cell_elev


def build_rain_mapping(basins_geo: list[dict], valid_mask: np.ndarray):
    """Map each basin to list of valid IMD 0.25-deg flat cell indices (row*135 + col)."""
    n = len(basins_geo)
    v_idx = np.argwhere(valid_mask)  # (K, 2) -> (r, c)
    v_lat = RLAT[v_idx[:, 0]]
    v_lon = RLON[v_idx[:, 1]]
    v_flat = v_idx[:, 0] * 135 + v_idx[:, 1]

    # Pre-build sparse index matrix via list of arrays (uniform weight inside basin)
    rain_cells = []
    for b in basins_geo:
        polys = [Polygon(ring) for ring in b.get("polys", []) if len(ring) >= 4]
        found = []
        if polys:
            minx = min(p.bounds[0] for p in polys)
            maxx = max(p.bounds[2] for p in polys)
            miny = min(p.bounds[1] for p in polys)
            maxy = max(p.bounds[3] for p in polys)
            cand = np.where((v_lon >= minx) & (v_lon <= maxx) & (v_lat >= miny) & (v_lat <= maxy))[0]
            if cand.size > 0:
                prepped = [prep(p) for p in polys]
                for ci in cand:
                    pt = Point(float(v_lon[ci]), float(v_lat[ci]))
                    if any(pp.contains(pt) for pp in prepped):
                        found.append(int(v_flat[ci]))
        if not found:
            # Fallback to 4 nearest valid cells weighted? Store single nearest valid cell
            clat, clon = float(b["clat"]), float(b["clon"])
            d2 = (v_lat - clat) ** 2 + (v_lon - clon) ** 2
            nearest = int(v_flat[int(np.argmin(d2))])
            found = [nearest]
        rain_cells.append(np.array(found, dtype=np.int32))
    return rain_cells


def build_temp_mapping(basins_geo: list[dict], valid_mask: np.ndarray, cell_elev: np.ndarray):
    """Map each basin to 4 nearest valid IMD 1-deg cells (IDW weights) + lapse-rate offset (deg C)."""
    n = len(basins_geo)
    v_idx = np.argwhere(valid_mask)
    v_lat = TLAT[v_idx[:, 0]]
    v_lon = TLON[v_idx[:, 1]]
    v_flat = v_idx[:, 0] * 31 + v_idx[:, 1]
    v_elev = np.array([cell_elev[r, c] if np.isfinite(cell_elev[r, c]) else 300.0 for r, c in v_idx], dtype=np.float64)

    t_cells = np.zeros((n, 4), dtype=np.int32)
    t_weights = np.zeros((n, 4), dtype=np.float64)
    lapse_dt = np.zeros(n, dtype=np.float64)

    for i, b in enumerate(basins_geo):
        clat, clon = float(b["clat"]), float(b["clon"])
        belev = float(b["attrs"]["elev"])
        d = np.hypot(v_lat - clat, v_lon - clon)
        top = np.argsort(d)[:4]
        dd = d[top]
        if dd[0] < 0.05:
            w = np.array([1.0, 0.0, 0.0, 0.0])
        else:
            w = 1.0 / (dd ** 2 + 0.01)
            w /= w.sum()
        t_cells[i] = v_flat[top]
        t_weights[i] = w
        ref_elev = float(np.dot(w, v_elev[top]))
        # Standard environmental lapse rate: -6.5 C / km
        dt = -0.0065 * (belev - ref_elev)
        lapse_dt[i] = float(np.clip(dt, -22.0, 4.0))

    return t_cells, t_weights, lapse_dt


def build_rain_forcing(basins_geo: list[dict]):
    RAIN_OUT.mkdir(parents=True, exist_ok=True)
    n = len(basins_geo)

    # Determine static valid land masks from 2019 (clean complete year)
    r19 = np.fromfile(RAW / "imd_rain" / "rain_2019.bin", dtype="<f4").reshape(-1, 129, 135)
    rain_valid = (r19 > -900.0).any(axis=0)
    tx19 = np.fromfile(RAW / "imd_temp" / "tmax_2019.bin", dtype="<f4").reshape(-1, 31, 31)
    temp_valid = (tx19 < 90.0).any(axis=0)
    print(f"IMD valid cells: rain={int(rain_valid.sum())}/{129*135}, temp={int(temp_valid.sum())}/{31*31}")

    cell_elev = compute_dem_cell_elev_1deg()
    rain_cells = build_rain_mapping(basins_geo, rain_valid)
    t_cells, t_weights, lapse_dt = build_temp_mapping(basins_geo, temp_valid, cell_elev)
    print(f"Lapse dT range: min={lapse_dt.min():.2f} C, max={lapse_dt.max():.2f} C, median={np.median(lapse_dt):.2f} C")
    print(f"Rain cells/basin: min={min(len(c) for c in rain_cells)}, median={np.median([len(c) for c in rain_cells]):.0f}, max={max(len(c) for c in rain_cells)}")

    # Precompute sparse averaging matrix W_rain: (n, 129*135) - just per-basin index arrays (fast in loop!)
    # Also compute nearest valid fallback coords for daily missing temp/rain
    years = list(range(1951, 2026))
    for yr in years:
        rp = RAW / "imd_rain" / f"rain_{yr}.bin"
        txp = RAW / "imd_temp" / f"tmax_{yr}.bin"
        tnp = RAW / "imd_temp" / f"tmin_{yr}.bin"
        if not (rp.exists() and txp.exists() and tnp.exists()):
            print(f"  SKIP {yr} (missing file)")
            continue
        days = 366 if calendar.isleap(yr) else 365
        rain_raw = np.fromfile(rp, dtype="<f4").reshape(days, 129 * 135)
        tmax_raw = np.fromfile(txp, dtype="<f4").reshape(days, 31 * 31)
        tmin_raw = np.fromfile(tnp, dtype="<f4").reshape(days, 31 * 31)

        rain_ok = (rain_raw > -900.0) & np.isfinite(rain_raw)
        tmax_ok = (tmax_raw < 90.0) & (tmax_raw > -50.0) & np.isfinite(tmax_raw)
        tmin_ok = (tmin_raw < 90.0) & (tmin_raw > -50.0) & np.isfinite(tmin_raw)

        # Zero out invalid rain for masked mean
        rain_safe = np.where(rain_ok, np.maximum(0.0, rain_raw), 0.0)
        tmax_safe = np.where(tmax_ok, tmax_raw, 0.0)
        tmin_safe = np.where(tmin_ok, tmin_raw, 0.0)

        out_r = np.zeros((days, n), dtype=np.float32)
        out_tx = np.zeros((days, n), dtype=np.float32)
        out_tn = np.zeros((days, n), dtype=np.float32)

        for i in range(n):
            rc = rain_cells[i]
            cnt = rain_ok[:, rc].sum(axis=1)
            s = rain_safe[:, rc].sum(axis=1)
            out_r[:, i] = np.where(cnt > 0, s / np.maximum(1, cnt), 0.0)

            tc = t_cells[i]
            tw = t_weights[i]
            wx = tmax_ok[:, tc] * tw[None, :]
            wsx = wx.sum(axis=1)
            tx = np.where(wsx > 0, (tmax_safe[:, tc] * wx).sum(axis=1) / np.maximum(1e-9, wsx), 28.0)

            wn = tmin_ok[:, tc] * tw[None, :]
            wsn = wn.sum(axis=1)
            tn = np.where(wsn > 0, (tmin_safe[:, tc] * wn).sum(axis=1) / np.maximum(1e-9, wsn), 18.0)

            tx += lapse_dt[i]
            tn += lapse_dt[i]
            # Guarantee tmax >= tmin + 0.5 for Hargreaves sqrt(dt)
            tx = np.maximum(tx, tn + 0.5)
            out_tx[:, i] = tx
            out_tn[:, i] = tn

        # Quantize to compact binary
        r_u16 = np.round(np.clip(out_r, 0.0, 6500.0) * 10.0).astype("<u2")
        tx_i16 = np.round(np.clip(out_tx, -60.0, 60.0) * 10.0).astype("<i2")
        tn_i16 = np.round(np.clip(out_tn, -60.0, 60.0) * 10.0).astype("<i2")

        hdr = struct.pack("<4H", 0x4957, yr, days, n)
        out_path = RAIN_OUT / f"{yr}.bin"
        with open(out_path, "wb") as f:
            f.write(hdr)
            f.write(r_u16.tobytes())
            f.write(tx_i16.tobytes())
            f.write(tn_i16.tobytes())

        if yr in (1951, 1972, 2000, 2015, 2019, 2023, 2025):
            print(f"  {yr}: mean_rain={out_r.mean():.2f} mm/d, max_rain={out_r.max():.1f}, "
                  f"min_tmin={out_tn.min():.1f} C, max_tmax={out_tx.max():.1f} C, "
                  f"size={out_path.stat().st_size/1024:.0f} KB")

    return lapse_dt


def build_obs_packs(basins_geo: list[dict]):
    OBS_OUT.mkdir(parents=True, exist_ok=True)
    gauged = [(b["idx"], b["gauge_id"]) for b in basins_geo if b["source"] == "camels_ind" and b["gauge_id"]]
    n_g = len(gauged)
    gid_to_col = {gid: col for col, (_, gid) in enumerate(gauged)}
    obs_idx_map = {str(bidx): col for col, (bidx, _) in enumerate(gauged)}
    print(f"== Building observed CWC streamflow packs (1980-2020) for {n_g} gauges ==")

    by_year = {}
    for yr in range(1980, 2021):
        days = 366 if calendar.isleap(yr) else 365
        by_year[yr] = np.full((days, n_g), np.nan, dtype="<f4")

    with zipfile.ZipFile(CAMELS_ZIP) as z:
        raw = z.read("streamflow_timeseries/streamflow_observed.csv").decode("utf-8-sig")
        reader = csv.reader(io.StringIO(raw))
        hdr = next(reader)
        col_map = []  # (csv_col, out_col)
        for ci in range(3, len(hdr)):
            h = hdr[ci].strip()
            if not h:
                continue
            try:
                nid = norm_id(h)
            except ValueError:
                continue
            if nid in gid_to_col:
                col_map.append((ci, gid_to_col[nid]))

        import datetime
        for row in reader:
            if len(row) < 4:
                continue
            yr, mo, dy = int(row[0]), int(row[1]), int(row[2])
            if yr not in by_year:
                continue
            doy = datetime.date(yr, mo, dy).timetuple().tm_yday - 1
            arr = by_year[yr]
            for ci, oc in col_map:
                if ci < len(row) and row[ci] != "":
                    try:
                        v = float(row[ci])
                        if v >= 0.0 and np.isfinite(v):
                            arr[doy, oc] = v
                    except ValueError:
                        pass

    for yr in range(1980, 2021):
        arr = by_year[yr]
        days = arr.shape[0]
        hdr = struct.pack("<4H", 0x4F42, yr, days, n_g)
        with open(OBS_OUT / f"{yr}.bin", "wb") as f:
            f.write(hdr)
            f.write(arr.tobytes())

    sample_19 = by_year[2019]
    print(f"  2019 obs coverage: {int(np.isfinite(sample_19).sum())}/{sample_19.size} valid gauge-days "
          f"(2010: {int(np.isfinite(by_year[2010]).sum())}/{by_year[2010].size})")
    return obs_idx_map, [bidx for bidx, _ in gauged]


def main():
    with open(WORK / "basins_geo.json") as f:
        geo = json.load(f)
    basins = geo["basins"]
    print(f"== Building IMD forcing (1951-2025) for {len(basins)} basins ==")
    lapse_dt = build_rain_forcing(basins)
    obs_idx_map, obs_basin_idxs = build_obs_packs(basins)

    with open(WORK / "forcing_meta.json", "w") as f:
        json.dump({
            "rain_years": [1951, 2025],
            "obs_years": [1980, 2020],
            "n_basins": len(basins),
            "n_gauged": len(obs_basin_idxs),
            "obs_idx_map": obs_idx_map,
            "obs_basin_idxs": obs_basin_idxs,
            "lapse_dt": [round(float(x), 2) for x in lapse_dt],
        }, f)
    print(f"== DONE: wrote rain/1951..2025.bin, obs/1980..2020.bin, forcing_meta.json ==")


if __name__ == "__main__":
    main()
