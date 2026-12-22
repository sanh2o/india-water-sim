#!/usr/bin/env python3
"""Assemble compact browser data pack: main/india_water_data.js

Reads:
  - ~/hydrodata/work/basins.npz
  - ~/hydrodata/work/basins_geo.json
  - ~/hydrodata/work/forcing_meta.json
  - ~/hydrodata/work/calibration.json
  - ~/hydrodata/raw/datameet_maps/Country/india-soi.geojson
  - ~/hydrodata/raw/datameet_maps/States/Admin2.shp (optional fallback: india-soi)
"""
from __future__ import annotations

import json
import os
import pathlib
import sys

import numpy as np
from shapely.geometry import shape

WORK = pathlib.Path.home() / "hydrodata" / "work"
RAW = pathlib.Path.home() / "hydrodata" / "raw"
MAIN = pathlib.Path(__file__).resolve().parents[1]
OUT = MAIN / "india_water_data.js"

PRESETS = [
    {"year": 2019, "label": "2019 Floods", "short": "2019", "desc": "Extreme Krishna, Godavari & West Coast monsoon floods"},
    {"year": 2015, "label": "2015 Drought", "short": "2015", "desc": "Severe Marathwada & Peninsular monsoon deficit"},
    {"year": 2018, "label": "2018 Kerala", "short": "2018", "desc": "Historic Kerala & Western Ghats August deluge"},
    {"year": 2023, "label": "2023 Himalaya", "short": "2023", "desc": "North India & Himachal/Sutlej monsoon surge"},
    {"year": 1972, "label": "1972 Deficit", "short": "1972", "desc": "All-India El Niño drought year (no CWC obs)"},
]


def load_india_outline():
    """Simplified India outer coastline/border polygons as [[[lon,lat],...],...]."""
    p = RAW / "datameet_maps" / "Country" / "india-soi.geojson"
    with open(p) as f:
        gj = json.load(f)
    g = shape(gj["features"][0]["geometry"]).simplify(0.035, preserve_topology=True)
    parts = [g] if g.geom_type == "Polygon" else list(g.geoms)
    parts = [pt for pt in parts if pt.area > 0.05]
    rings = []
    for pt in parts:
        rings.append([[round(float(x), 3), round(float(y), 3)] for x, y in pt.exterior.coords])
    return rings


def load_state_outlines():
    """Optional state boundaries from TeraIndia india_36states_geo.js if present, else empty."""
    p = pathlib.Path(os.environ.get("IWS_STATES_GEO_JS", "raw_data/india_36states_geo.js"))
    if not p.is_file():
        return []
    try:
        txt = p.read_text(encoding="utf-8")
        # Extract JSON array/object safely
        if "=" in txt:
            body = txt.split("=", 1)[1].strip().rstrip(";")
            gj = json.loads(body)
            feats = gj.get("features", []) if isinstance(gj, dict) else []
            out = []
            for ft in feats:
                gm = shape(ft["geometry"]).simplify(0.04, preserve_topology=True)
                ps = [gm] if gm.geom_type == "Polygon" else list(gm.geoms) if hasattr(gm, "geoms") else []
                for pt in ps:
                    if pt.area > 0.08:
                        out.append([[round(float(x), 2), round(float(y), 2)] for x, y in pt.exterior.coords])
            return out
    except Exception:
        pass
    return []


def main():
    with open(WORK / "basins_geo.json") as f:
        geo = json.load(f)
    with open(WORK / "forcing_meta.json") as f:
        fmeta = json.load(f)
    with open(WORK / "calibration.json") as f:
        cal = json.load(f)

    npz = np.load(WORK / "basins.npz")
    basins_in = geo["basins"]
    n = len(basins_in)
    obs_idx_map = {int(k): int(v) for k, v in fmeta["obs_idx_map"].items()}
    cal_basins = cal.get("basins", {})

    # Compact network arrays & per-basin metadata
    down = [int(x) for x in npz["down"]]
    order = [int(x) for x in npz["order"]]
    area = [round(float(x), 1) for x in npz["area"]]
    total_area = [round(float(x), 1) for x in npz["total_area"]]
    lat = [round(float(x), 3) for x in npz["lat"]]
    lon = [round(float(x), 3) for x in npz["lon"]]
    reach_k = [round(float(x), 3) for x in npz["reachK"]]
    res_cap = [round(float(x), 0) for x in npz["resCap"]]
    obs_idx = [obs_idx_map.get(i, -1) for i in range(n)]

    attrs = []
    meta_list = []
    polys = []
    for i, b in enumerate(basins_in):
        cb = cal_basins.get(str(i), {})
        a = dict(b["attrs"])
        mult = cb.get("mult")
        if mult and len(mult) in (6, 7) and any(abs(v - 1.0) > 1e-9 for v in mult):
            a["cal"] = mult
        attrs.append({
            "lith": a["lith"],
            "lithLabel": a.get("lithLabel", ""),
            "karst": a.get("karst", 0),
            "sand": a.get("sand", 40),
            "clay": a.get("clay", 25),
            "urban": a.get("urban", 0.03),
            "crop": a.get("crop", 0.5),
            "forest": a.get("forest", 0.15),
            "slope": a.get("slope", 2.0),
            "elev": a.get("elev", 300.0),
            **({"cal": a["cal"]} if "cal" in a else {}),
        })
        raw_val = cb.get("raw_val") or {}
        cal_val = cb.get("val") or {}
        raw_cal = cb.get("raw_cal") or {}
        cal_cal = cb.get("cal") or {}
        meta_list.append({
            "id": b["id"],
            "name": b["name"],
            "river": b["river"],
            "macro": b["macro_basin"],
            "src": "c" if b["source"] == "camels_ind" else "d",
            "dams": b.get("num_dams", 0),
            "kgeRawVal": raw_val.get("kge"),
            "kgeCalVal": cal_val.get("kge"),
            "nseCalVal": cal_val.get("nse"),
            "biasCalVal": cal_val.get("bias_pct"),
            "kgeRawCal": raw_cal.get("kge"),
            "kgeCalCal": cal_cal.get("kge"),
            "isCal": bool(cb.get("calibrated", False)),
            "lapse": fmeta["lapse_dt"][i],
        })
        polys.append(b.get("polys", []))

    rivers = []
    for r in geo["rivers"]:
        coords = r.get("coords", [])
        if len(coords) >= 2:
            rivers.append({
                "c": coords,
                "u": round(float(r.get("upland_km2", 500)), 0),
                "b": int(r["basin_idx"]),
            })

    india_outline = load_india_outline()
    states = load_state_outlines()

    pack = {
        "meta": {
            "n": n,
            "nCamels": geo["meta"]["n_camels"],
            "nDem": geo["meta"]["n_dem"],
            "nGauged": fmeta["n_gauged"],
            "rainYears": fmeta["rain_years"],
            "obsYears": fmeta["obs_years"],
            "totalAreaKm2": geo["meta"]["total_area_km2"],
            "totalResKm3": geo["meta"]["total_res_km3"],
            "outlets": geo["meta"]["outlets"],
            "calSummary": cal.get("summary", {}),
            "presets": PRESETS,
        },
        "net": {
            "n": n,
            "down": down,
            "order": order,
            "area": area,
            "totalArea": total_area,
            "lat": lat,
            "lon": lon,
            "reachK": reach_k,
            "resCap": res_cap,
            "obsIdx": obs_idx,
            "attrs": attrs,
        },
        "basins": meta_list,
        "polys": polys,
        "rivers": rivers,
        "india": india_outline,
        "states": states,
    }

    js = "window.IWS_DATA=" + json.dumps(pack, separators=(",", ":")) + ";\n"
    OUT.write_text(js, encoding="utf-8")
    print(f"Wrote {OUT} ({OUT.stat().st_size / 1e6:.2f} MB, {n} basins, {len(rivers)} river segs, {len(states)} state rings)")


if __name__ == "__main__":
    main()
