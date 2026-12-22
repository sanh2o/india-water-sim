#!/usr/bin/env python3
"""Build the Hybrid All-India basin network for IndiaWaterSim from local read-only assets.

Sources (read-only):
  - CAMELS-IND v2.2: $IWS_CAMELS_ZIP (242 Peninsular gauges)
    (shapefiles pre-extracted to ~/hydrodata/work/camels_raw_geo.json via IndiaWaterSim/.venv)
  - Pan-India DEM 4 km: $IWS_DEM_4KM_JSON (790x740, row 0 = NORTH)
  - India outline: $IWS_INDIA_SOI_GEOJSON

Outputs:
  - ~/hydrodata/work/basins.npz
  - ~/hydrodata/work/basins_geo.json
"""
from __future__ import annotations

import base64
import csv
import heapq
import io
import json
import math
import os
import pathlib
import zipfile
from collections import Counter, defaultdict, deque

import numpy as np
from rasterio.features import rasterize, shapes as rio_shapes
from rasterio.transform import from_origin
from shapely.geometry import LineString, MultiPolygon, Point, Polygon, mapping, shape
from shapely.ops import unary_union
from shapely.validation import make_valid

WORK = pathlib.Path.home() / "hydrodata" / "work"
RAW = pathlib.Path.home() / "hydrodata" / "raw"
CAMELS_ZIP = pathlib.Path(os.environ.get("IWS_CAMELS_ZIP", "raw_data/camels_ind/india.zip"))
CAMELS_GEO_JSON = WORK / "camels_raw_geo.json"
DEM_4KM_JSON = pathlib.Path(os.environ.get("IWS_DEM_4KM_JSON", "raw_data/india_dem_4km.json"))
INDIA_SOI_GEOJSON = RAW / "datameet_maps" / "Country" / "india-soi.geojson"

EARTH_R_KM = 6371.007181

GEOL_MAP = {
    "Unconsolidated Sediments": 1,
    "Basic Volcanic Rocks": 2,
    "Siliciclastic Sedimentary Rocks": 3,
    "Basic Plutonic Rocks": 4,
    "Mixed Sedimentary Rocks": 5,
    "Carbonate Sedimentary Rocks": 6,
    "Acid Volcanic Rocks": 7,
    "Metamorphic Rocks": 8,
    "Acid Plutonic Rocks": 9,
    "Intermediate Volcanic Rocks": 10,
    "Water Bodies": 11,
    "Pyroclastics": 12,
    "Intermediate Plutonic Rocks": 13,
    "Evaporites": 14,
    "Ice and Glaciers": 16,
}

# Curated major Northern / Himalayan / Western reservoirs (m3, live/gross capacity approx.)
NORTH_RESERVOIRS = [
    ("Bhakra", 31.411, 76.433, 9.34e9),
    ("Tehri", 30.378, 78.481, 3.54e9),
    ("Pong", 31.971, 75.948, 8.57e9),
    ("Ranjit Sagar", 32.444, 75.729, 3.28e9),
    ("Rihand", 24.205, 83.005, 10.60e9),
    ("Ramganga", 29.518, 78.758, 2.45e9),
    ("Gandhi Sagar", 24.706, 75.554, 7.32e9),
    ("Rana Pratap Sagar", 24.918, 75.581, 2.90e9),
    ("Matatila", 25.098, 78.374, 1.13e9),
    ("Maithon & Panchet", 23.788, 86.816, 2.70e9),
    ("Bisalpur", 25.925, 75.456, 1.10e9),
    ("Mahi Bajajsagar", 23.626, 74.544, 2.18e9),
    ("Sardar Sarovar", 21.830, 73.748, 9.50e9),
    ("Salal & Baglihar", 33.133, 74.812, 0.70e9),
    ("Tilaiya & Konar", 24.324, 85.524, 0.72e9),
    ("Sharda Sagar", 28.806, 80.118, 0.57e9),
    ("Subansiri Lower", 27.554, 94.259, 1.37e9),
    ("Doyang", 26.219, 94.264, 0.53e9),
]

# River/region anchor labels for readable DEM sub-basin names
RIVER_ANCHORS = [
    ("Upper Indus — Ladakh", 34.15, 77.58, "Indus"),
    ("Shyok — Nubra", 34.65, 77.55, "Indus"),
    ("Zanskar", 33.50, 76.90, "Indus"),
    ("Jhelum — Kashmir", 34.08, 74.80, "Indus"),
    ("Chenab — Jammu", 33.10, 75.20, "Indus"),
    ("Ravi — Chamba", 32.50, 76.00, "Indus"),
    ("Beas — Kullu/Kangra", 31.95, 76.50, "Indus"),
    ("Sutlej — Kinnaur/Bhakra", 31.42, 77.10, "Indus"),
    ("Sutlej Plains — Punjab", 30.95, 75.30, "Indus"),
    ("Ghaggar — Haryana", 29.85, 75.50, "Indus"),
    ("Upper Ganga — Garhwal", 30.40, 78.70, "Ganga"),
    ("Alaknanda — Chamoli", 30.45, 79.40, "Ganga"),
    ("Ganga — Haridwar/Bijnor", 29.60, 78.15, "Ganga"),
    ("Ganga — Kanpur/Doab", 26.45, 80.35, "Ganga"),
    ("Ganga — Prayagraj", 25.43, 81.85, "Ganga"),
    ("Ganga — Varanasi", 25.32, 83.00, "Ganga"),
    ("Ganga — Patna", 25.60, 85.15, "Ganga"),
    ("Ganga — Bhagalpur/Farakka", 25.15, 87.30, "Ganga"),
    ("Yamuna — Upper Hills", 30.70, 77.90, "Ganga"),
    ("Yamuna — Delhi/NCR", 28.60, 77.25, "Ganga"),
    ("Yamuna — Agra/Etawah", 27.00, 78.40, "Ganga"),
    ("Ramganga", 28.60, 79.10, "Ganga"),
    ("Gomti — Lucknow", 26.85, 80.95, "Ganga"),
    ("Ghaghara — Ayodhya", 26.80, 82.20, "Ganga"),
    ("Sharda — Terai", 28.10, 80.60, "Ganga"),
    ("Gandak — Champaran", 26.80, 84.30, "Ganga"),
    ("Kosi — North Bihar", 26.10, 86.50, "Ganga"),
    ("Mahananda", 25.90, 87.90, "Ganga"),
    ("Chambal — Kota", 25.15, 75.85, "Ganga"),
    ("Chambal — Gwalior", 26.55, 77.90, "Ganga"),
    ("Banas — East Rajasthan", 25.90, 75.00, "Ganga"),
    ("Betwa — Bundelkhand", 25.20, 78.60, "Ganga"),
    ("Ken — Panna/Banda", 24.90, 80.20, "Ganga"),
    ("Son — Rewa/Mirzapur", 24.40, 82.60, "Ganga"),
    ("Damodar — Jharkhand/WB", 23.65, 86.80, "Ganga"),
    ("Hooghly — South Bengal", 22.65, 88.20, "Ganga"),
    ("Luni — Marwar", 26.00, 73.10, "Luni & West Rajasthan"),
    ("Thar — Jaisalmer", 27.10, 71.20, "Luni & West Rajasthan"),
    ("Thar — Bikaner", 28.10, 73.20, "Luni & West Rajasthan"),
    ("Kutch — Rann", 23.40, 70.20, "Kutch & Saurashtra"),
    ("Saurashtra — Bhadar", 21.80, 70.50, "Kutch & Saurashtra"),
    ("Siang — Arunachal", 28.40, 94.80, "Brahmaputra"),
    ("Lohit/Dibang — East Arunachal", 27.95, 95.95, "Brahmaputra"),
    ("Subansiri", 27.60, 93.90, "Brahmaputra"),
    ("Brahmaputra — Upper Assam", 27.15, 94.60, "Brahmaputra"),
    ("Brahmaputra — Guwahati", 26.18, 91.75, "Brahmaputra"),
    ("Brahmaputra — Lower Assam", 26.05, 90.20, "Brahmaputra"),
    ("Teesta — Sikkim", 27.30, 88.55, "Brahmaputra"),
    ("Manas/Sankosh", 26.60, 90.50, "Brahmaputra"),
    ("Kopili/Meghalaya", 25.55, 92.20, "Brahmaputra"),
    ("Barak — Silchar", 24.82, 92.80, "Northeast & Barak"),
    ("Imphal/Manipur", 24.55, 93.95, "Northeast & Barak"),
    ("Tripura/Mizoram Hills", 23.45, 92.40, "Northeast & Barak"),
    ("Nagaland Hills", 26.05, 94.55, "Northeast & Barak"),
]


def norm_id(s) -> str:
    return str(int(str(s).strip())).zfill(5)


def fnum(v, default=0.0) -> float:
    if v is None:
        return default
    s = str(v).strip()
    if s in ("", "NA", "NaN", "nan", "None", "null"):
        return default
    try:
        x = float(s)
        return x if math.isfinite(x) else default
    except ValueError:
        return default


def ring_spherical_area_km2(coords) -> float:
    if len(coords) < 3:
        return 0.0
    arr = np.asarray(coords, dtype=np.float64)
    lam = np.radians(arr[:, 0])
    phi = np.radians(arr[:, 1])
    if lam[0] != lam[-1] or phi[0] != phi[-1]:
        lam = np.append(lam, lam[0])
        phi = np.append(phi, phi[0])
    dlon = (lam[1:] - lam[:-1] + math.pi) % (2.0 * math.pi) - math.pi
    area_sr = abs(0.5 * np.sum(dlon * (2.0 + np.sin(phi[:-1]) + np.sin(phi[1:]))))
    return float(area_sr * (EARTH_R_KM ** 2))


def geom_area_km2(geom) -> float:
    if geom is None or geom.is_empty:
        return 0.0
    if isinstance(geom, Polygon):
        a = ring_spherical_area_km2(list(geom.exterior.coords))
        for h in geom.interiors:
            a -= ring_spherical_area_km2(list(h.coords))
        return max(0.0, a)
    if isinstance(geom, MultiPolygon):
        return sum(geom_area_km2(g) for g in geom.geoms)
    if hasattr(geom, "geoms"):
        return sum(geom_area_km2(g) for g in geom.geoms)
    return 0.0


def clean_poly(geom):
    if geom is None or geom.is_empty:
        return Polygon()
    g = geom if geom.is_valid else make_valid(geom)
    if isinstance(g, (Polygon, MultiPolygon)):
        return g
    if hasattr(g, "geoms"):
        polys = [p for p in g.geoms if isinstance(p, (Polygon, MultiPolygon)) and not p.is_empty]
        if not polys:
            return Polygon()
        return unary_union(polys)
    return Polygon()


def round_coords(obj, ndigits=3):
    if isinstance(obj, (int, float)):
        return round(float(obj), ndigits)
    if isinstance(obj, (list, tuple)):
        return [round_coords(x, ndigits) for x in obj]
    return obj


def geom_to_compact_rings(geom, tol=0.02, ndigits=3):
    """Return list of exterior polygons as [[[lon, lat], ...], ...] (largest parts kept)."""
    g = clean_poly(geom)
    if g.is_empty:
        return []
    if tol > 0:
        gs = g.simplify(tol, preserve_topology=True)
        g = clean_poly(gs) if not gs.is_empty else g
    parts = [g] if isinstance(g, Polygon) else list(g.geoms) if isinstance(g, MultiPolygon) else []
    parts = [p for p in parts if not p.is_empty and p.area > 0]
    parts.sort(key=lambda p: p.area, reverse=True)
    if not parts:
        return []
    # keep significant parts (at least 1.5% of largest or at most 6 parts)
    max_a = parts[0].area
    kept = [p for p in parts[:6] if p.area >= 0.015 * max_a] or [parts[0]]
    out = []
    for p in kept:
        coords = [[round(float(x), ndigits), round(float(y), ndigits)] for x, y in p.exterior.coords]
        if len(coords) >= 4:
            out.append(coords)
    return out


def load_camels_part():
    print("== Part A: CAMELS-IND 242 Peninsular sub-basins ==")
    with open(CAMELS_GEO_JSON) as f:
        geo = json.load(f)

    polys_by_id = {}
    for item in geo["catchments"]:
        gid = norm_id(item["id"])
        polys_by_id[gid] = clean_poly(shape(item["geometry"]))

    pts_by_id = {}
    for item in geo["gauges"]:
        gid = norm_id(item["props"]["gauge_id"])
        pts_by_id[gid] = shape(item["geometry"])

    # Load all attribute CSVs from india.zip
    tables = {}
    with zipfile.ZipFile(CAMELS_ZIP) as z:
        for name in ["name", "topo", "geol", "soil", "land", "anth", "clim", "hydro"]:
            raw = z.read(f"attributes_csv/camels_ind_{name}.csv").decode("utf-8-sig")
            tables[name] = {norm_id(r["gauge_id"]): r for r in csv.DictReader(io.StringIO(raw))}

    gids = sorted(polys_by_id.keys())
    n = len(gids)
    gid_to_idx = {g: i for i, g in enumerate(gids)}

    total_area = np.zeros(n, dtype=np.float64)
    total_storage = np.zeros(n, dtype=np.float64)
    macro_basin = []
    for i, g in enumerate(gids):
        topo = tables["topo"].get(g, {})
        anth = tables["anth"].get(g, {})
        nm = tables["name"].get(g, {})
        a_cwc = fnum(topo.get("cwc_area"), 0.0)
        a_geo = geom_area_km2(polys_by_id[g])
        total_area[i] = a_cwc if a_cwc > 10 else a_geo
        total_storage[i] = max(0.0, fnum(anth.get("total_storage"), 0.0))
        macro_basin.append(nm.get("river_basin", "Peninsular").strip() or "Peninsular")

    # Determine nesting: immediate downstream gauge j containing gauge i's point
    down = np.full(n, -1, dtype=np.int32)
    buffered_polys = [polys_by_id[g].buffer(0.012) for g in gids]
    for i, g in enumerate(gids):
        pt = pts_by_id.get(g) or polys_by_id[g].representative_point()
        cands = []
        for j in range(n):
            if i == j:
                continue
            if total_area[j] <= total_area[i] * 1.03:
                continue
            if buffered_polys[j].contains(pt):
                same = 0 if macro_basin[j] == macro_basin[i] else 1
                cands.append((same, total_area[j], j))
        if not cands:
            # Fallback: overlap ratio > 0.85
            pi = polys_by_id[g]
            ai = pi.area
            if ai > 0:
                for j in range(n):
                    if i == j or total_area[j] <= total_area[i] * 1.03:
                        continue
                    pj = polys_by_id[gids[j]]
                    if not pj.bounds[0] <= pi.centroid.x <= pj.bounds[2]:
                        continue
                    inter = pi.intersection(pj).area
                    if inter / ai > 0.85:
                        same = 0 if macro_basin[j] == macro_basin[i] else 1
                        cands.append((same, total_area[j], j))
        if cands:
            cands.sort()
            down[i] = cands[0][2]

    nested_count = int((down >= 0).sum())
    print(f"  CAMELS-IND: {n} gauges, {nested_count} nested downstream, {n - nested_count} outlets")

    children = defaultdict(list)
    for i in range(n):
        if down[i] >= 0:
            children[int(down[i])].append(i)

    # Incremental areas, geometries, reservoir capacities
    nodes = []
    inc_polys = []
    empty_fallback = 0
    for i, g in enumerate(gids):
        ch = children[i]
        child_area = sum(total_area[c] for c in ch)
        inc_a = max(25.0, total_area[i] - child_area)
        if ch:
            ch_union = unary_union([polys_by_id[gids[c]] for c in ch])
            diff = clean_poly(polys_by_id[g].difference(ch_union))
            if diff.is_empty or diff.area < 0.04 * polys_by_id[g].area:
                empty_fallback += 1
                inc_p = polys_by_id[g]
            else:
                inc_p = diff
        else:
            inc_p = polys_by_id[g]
        inc_polys.append(inc_p)

        child_stor = sum(total_storage[c] for c in ch)
        res_cap = max(0.0, total_storage[i] - child_stor)

        nm = tables["name"].get(g, {})
        tp = tables["topo"].get(g, {})
        gl = tables["geol"].get(g, {})
        sl = tables["soil"].get(g, {})
        ld = tables["land"].get(g, {})
        an = tables["anth"].get(g, {})
        hy = tables["hydro"].get(g, {})

        lat = fnum(tp.get("cwc_lat"), inc_p.representative_point().y)
        lon = fnum(tp.get("cwc_lon"), inc_p.representative_point().x)
        cent = inc_p.representative_point()
        elev = fnum(tp.get("elev_mean"), 300.0)
        slope = max(0.1, fnum(tp.get("slope_mean"), 2.0))
        sand = 0.5 * (fnum(sl.get("sand_frac_top"), 40.0) + fnum(sl.get("sand_frac_sub"), 40.0))
        clay = 0.5 * (fnum(sl.get("clay_frac_top"), 25.0) + fnum(sl.get("clay_frac_sub"), 25.0))
        silt = 0.5 * (fnum(sl.get("silt_frac_top"), 35.0) + fnum(sl.get("silt_frac_sub"), 35.0))
        lith_str = gl.get("geol_class_1st", "").strip()
        lith = GEOL_MAP.get(lith_str, 15)
        karst = max(0.0, min(1.0, fnum(gl.get("carb_rocks_frac"), 0.0)))
        urban = max(0.0, min(1.0, fnum(ld.get("built_area_frac"), 0.02)))
        crop = max(0.0, min(1.0, fnum(ld.get("crops_frac"), 0.50)))
        forest = max(0.0, min(1.0, fnum(ld.get("trees_frac"), 0.15)))
        reach_k = max(0.15, min(5.0, 0.15 + 0.012 * math.sqrt(inc_a) / max(0.3, math.sqrt(slope))))

        # Simple river segment within incremental basin (from centroid/upstream to gauge)
        rivers = []
        if ch:
            for c in ch:
                c_tp = tables["topo"].get(gids[c], {})
                clat = fnum(c_tp.get("cwc_lat"), polys_by_id[gids[c]].representative_point().y)
                clon = fnum(c_tp.get("cwc_lon"), polys_by_id[gids[c]].representative_point().x)
                rivers.append({
                    "coords": [[round(clon, 3), round(clat, 3)], [round(lon, 3), round(lat, 3)]],
                    "upland_km2": round(float(total_area[c]), 1),
                    "basin_idx": i,
                })
        else:
            rivers.append({
                "coords": [[round(cent.x, 3), round(cent.y, 3)], [round(lon, 3), round(lat, 3)]],
                "upland_km2": round(float(total_area[i]), 1),
                "basin_idx": i,
            })

        nodes.append({
            "id": g,
            "source": "camels_ind",
            "gauge_id": g,
            "name": (nm.get("cwc_site_name") or g).strip(),
            "river": (nm.get("cwc_river") or macro_basin[i]).strip(),
            "macro_basin": macro_basin[i],
            "down": int(down[i]),
            "area": round(float(inc_a), 2),
            "total_area": round(float(total_area[i]), 2),
            "lat": round(lat, 4),
            "lon": round(lon, 4),
            "clat": round(cent.y, 4),
            "clon": round(cent.x, 4),
            "reachK": round(reach_k, 3),
            "resCap": round(float(res_cap), 0),
            "num_dams": int(fnum(an.get("n_dams"), fnum(an.get("num_dams"), 0))),
            "attrs": {
                "lith": lith,
                "lithLabel": lith_str or "unknown",
                "karst": round(karst, 3),
                "sand": round(sand, 1),
                "clay": round(clay, 1),
                "silt": round(silt, 1),
                "urban": round(urban, 4),
                "crop": round(crop, 4),
                "forest": round(forest, 4),
                "slope": round(slope, 2),
                "elev": round(elev, 1),
                "flowAvail": round(fnum(nm.get("flow_availability"), 0.0), 1),
                "obsQMean": round(fnum(hy.get("q_mean"), 0.0), 3),
                "obsBfi": round(fnum(hy.get("bfi"), 0.0), 3),
            },
            "poly_full": polys_by_id[g],
            "poly_disp": inc_p,
            "rivers": rivers,
        })

    print(f"  CAMELS-IND incremental empty/tiny fallbacks: {empty_fallback}/{n} ({100*empty_fallback/n:.1f}%)")
    camels_simp = [p.simplify(0.012, preserve_topology=True) for p in (polys_by_id[g] for g in gids) if not p.is_empty]
    camels_union = clean_poly(unary_union(camels_simp))
    return nodes, camels_union


def priority_flood_d8(dem: np.ndarray, mask: np.ndarray):
    """Barnes (2014) Priority-Flood with tiny epsilon gradient + D8 flow direction & accumulation."""
    R, C = dem.shape
    filled = dem.astype(np.float64).copy()
    closed = ~mask  # invalid cells are already "closed"
    pq = []

    DR = (-1, -1, 0, 1, 1, 1, 0, -1)
    DC = (0, 1, 1, 1, 0, -1, -1, -1)
    DIST = (1.0, math.sqrt(2.0), 1.0, math.sqrt(2.0), 1.0, math.sqrt(2.0), 1.0, math.sqrt(2.0))

    # Seed from all valid cells on grid border or adjacent to an invalid cell
    for r in range(R):
        for c in range(C):
            if not mask[r, c]:
                continue
            on_edge = (r == 0 or r == R - 1 or c == 0 or c == C - 1)
            if not on_edge:
                for k in range(8):
                    nr, nc = r + DR[k], c + DC[k]
                    if not mask[nr, nc]:
                        on_edge = True
                        break
            if on_edge:
                closed[r, c] = True
                heapq.heappush(pq, (filled[r, c], r, c))

    # Track exact parent (flow direction) directly from flood wave + downhill refinement
    # Using strict epsilon guarantees strictly decreasing filled elevation -> DAG!
    fdir_r = np.full((R, C), -1, dtype=np.int16)
    fdir_c = np.full((R, C), -1, dtype=np.int16)
    order = []
    eps = 1e-4

    while pq:
        elev, r, c = heapq.heappop(pq)
        order.append((r, c))
        for k in range(8):
            nr, nc = r + DR[k], c + DC[k]
            if 0 <= nr < R and 0 <= nc < C and not closed[nr, nc]:
                closed[nr, nc] = True
                ne = filled[nr, nc]
                if ne <= elev + eps:
                    filled[nr, nc] = elev + eps
                    # Flat/filled depression drains back toward the cell that breached it
                    fdir_r[nr, nc] = r
                    fdir_c[nr, nc] = c
                heapq.heappush(pq, (filled[nr, nc], nr, nc))

    # Refine non-filled cells to steepest downhill neighbor in filled DEM
    for r, c in order:
        if fdir_r[r, c] >= 0:
            continue
        best_s = 0.0
        br, bc = -1, -1
        e0 = filled[r, c]
        for k in range(8):
            nr, nc = r + DR[k], c + DC[k]
            if 0 <= nr < R and 0 <= nc < C and mask[nr, nc]:
                de = e0 - filled[nr, nc]
                if de > 0:
                    s = de / DIST[k]
                    if s > best_s:
                        best_s = s
                        br, bc = nr, nc
        if br >= 0:
            fdir_r[r, c] = br
            fdir_c[r, c] = bc

    # Compute flow accumulation in reverse flood order (guaranteed upstream -> downstream)
    facc = np.ones((R, C), dtype=np.int32)
    facc[~mask] = 0
    # Sort valid cells by descending filled elevation so every upstream cell runs before its receiver
    order_arr = np.array(order, dtype=np.int32)
    elevs = filled[order_arr[:, 0], order_arr[:, 1]]
    desc = np.argsort(-elevs)
    for idx in desc:
        r = int(order_arr[idx, 0])
        c = int(order_arr[idx, 1])
        dr = int(fdir_r[r, c])
        dc = int(fdir_c[r, c])
        if dr >= 0:
            facc[dr, dc] += facc[r, c]

    return filled, fdir_r, fdir_c, facc, order_arr[desc]


def classify_macro_basin(lat: float, lon: float, elev: float) -> str:
    if lon >= 88.0 and lat >= 25.4:
        return "Brahmaputra"
    if lon >= 91.2 and lat < 25.4:
        return "Northeast & Barak"
    if lon <= 76.2 and lat >= 30.0:
        return "Indus"
    if lon <= 77.6 and lat >= 31.8:
        return "Indus"
    if lon <= 74.7 and 24.5 <= lat < 30.2:
        return "Luni & West Rajasthan"
    if lon <= 72.7 and 20.5 <= lat < 24.5:
        return "Kutch & Saurashtra"
    if lat >= 22.8 and lon >= 73.5:
        return "Ganga"
    return "Peninsular Coast"


def regional_priors(macro: str, lat: float, lon: float, elev: float):
    if elev >= 1200 and lat >= 26.0:
        return dict(lith=8, lithLabel="Himalayan metamorphics (regional prior)", karst=0.05,
                    sand=45.0, clay=20.0, silt=35.0, urban=0.01, crop=0.15, forest=0.45)
    if macro == "Ganga" and elev < 500:
        return dict(lith=1, lithLabel="Indo-Gangetic alluvium (regional prior)", karst=0.0,
                    sand=45.0, clay=25.0, silt=30.0, urban=0.06, crop=0.68, forest=0.08)
    if macro == "Luni & West Rajasthan":
        return dict(lith=1, lithLabel="Arid aeolian/alluvial sands (regional prior)", karst=0.0,
                    sand=75.0, clay=10.0, silt=15.0, urban=0.02, crop=0.35, forest=0.02)
    if macro == "Kutch & Saurashtra":
        return dict(lith=2, lithLabel="Deccan basalt/coastal sed. (regional prior)", karst=0.05,
                    sand=38.0, clay=32.0, silt=30.0, urban=0.04, crop=0.52, forest=0.08)
    if macro in ("Brahmaputra", "Northeast & Barak"):
        return dict(lith=3, lithLabel="Siliciclastic/alluvial (regional prior)", karst=0.03,
                    sand=40.0, clay=25.0, silt=35.0, urban=0.03, crop=0.30, forest=0.55)
    if macro == "Indus" and elev < 500:
        return dict(lith=1, lithLabel="Punjab alluvium (regional prior)", karst=0.0,
                    sand=50.0, clay=22.0, silt=28.0, urban=0.06, crop=0.72, forest=0.06)
    lith = 2 if lon < 78.5 else 8
    lbl = "Basic volcanics (regional prior)" if lith == 2 else "Metamorphics (regional prior)"
    return dict(lith=lith, lithLabel=lbl, karst=0.0,
                sand=40.0, clay=28.0, silt=32.0, urban=0.04, crop=0.50, forest=0.20)


def build_dem_part(camels_nodes, camels_union):
    print("== Part B: Northern / Himalayan / Ungauged India DEM sub-basins ==")
    with open(DEM_4KM_JSON) as f:
        d = json.load(f)
    R, C = int(d["rows"]), int(d["cols"])
    lat_min, lat_max = float(d["lat_min"]), float(d["lat_max"])
    lon_min, lon_max = float(d["lon_min"]), float(d["lon_max"])
    step = float(d["step_deg"])
    nodata = int(d["nodata"])
    # row 0 = NORTH (lat_max)
    dem = np.frombuffer(base64.b64decode(d["data_b64"]), dtype=np.int16).reshape(R, C)
    transform = from_origin(lon_min, lat_max, step, step)

    with open(INDIA_SOI_GEOJSON) as f:
        soi = json.load(f)
    india_geom = clean_poly(shape(soi["features"][0]["geometry"]).simplify(0.015, preserve_topology=True))
    # Slight buffer around land border for clean DEM edge drainage
    india_mask = rasterize([(mapping(india_geom.buffer(0.08)), 1)], out_shape=(R, C),
                           transform=transform, fill=0, dtype=np.uint8).astype(bool)
    valid_mask = india_mask & (dem != nodata)

    # Rasterize CAMELS-IND full polygons (use index+1) for seamless handoff
    camels_shapes = [(mapping(nd["poly_disp"]), i + 1) for i, nd in enumerate(camels_nodes) if not nd["poly_disp"].is_empty]
    camels_raster = rasterize(camels_shapes, out_shape=(R, C), transform=transform, fill=0, dtype=np.int32)
    camels_mask = camels_raster > 0
    print(f"  DEM valid India cells: {int(valid_mask.sum())}, CAMELS covered: {int((valid_mask & camels_mask).sum())}")

    # Run Priority-Flood D8 across all valid India DEM cells
    print("  Running Priority-Flood + D8 flow accumulation...")
    filled, fdir_r, fdir_c, facc, desc_order = priority_flood_d8(dem, valid_mask)

    # Stream threshold tuned to yield ~100-145 Northern/ungauged sub-basins
    STREAM_THRESH = 280  # ~4,500 km2 at 4 km grid
    is_stream = valid_mask & (facc >= STREAM_THRESH)
    print(f"  Stream cells (facc >= {STREAM_THRESH}): {int(is_stream.sum())}")

    # Split stream network into reaches (junctions + max length 38 cells)
    in_deg = np.zeros((R, C), dtype=np.int16)
    for r, c in zip(*np.where(is_stream)):
        dr, dc = int(fdir_r[r, c]), int(fdir_c[r, c])
        if dr >= 0 and is_stream[dr, dc]:
            in_deg[dr, dc] += 1

    # Walk downstream from stream heads and junctions to assign reach link IDs
    link_id = np.zeros((R, C), dtype=np.int32)
    next_link = 1
    heads = []
    for r, c in zip(*np.where(is_stream)):
        if in_deg[r, c] == 0 or in_deg[r, c] >= 2:
            heads.append((int(r), int(c)))

    for hr, hc in heads:
        if link_id[hr, hc] != 0:
            continue
        lid = next_link
        next_link += 1
        r, c = hr, hc
        steps = 0
        while r >= 0 and is_stream[r, c]:
            if link_id[r, c] != 0:
                break
            link_id[r, c] = lid
            steps += 1
            dr, dc = int(fdir_r[r, c]), int(fdir_c[r, c])
            if dr < 0 or not is_stream[dr, dc]:
                break
            if in_deg[dr, dc] >= 2 or steps >= 38:
                break
            r, c = dr, dc

    # Assign every valid non-stream cell to the first stream link it drains into (or outlet region)
    # Process in reverse flood order (downstream first? No, downstream cell already has label if we go ASCENDING elev!)
    sub_id = link_id.copy()
    asc_order = desc_order[::-1]
    next_coastal = next_link
    coastal_bins = {}  # (lat_bin, lon_bin) -> lid
    for rc in asc_order:
        r, c = int(rc[0]), int(rc[1])
        if sub_id[r, c] != 0:
            continue
        dr, dc = int(fdir_r[r, c]), int(fdir_c[r, c])
        if dr >= 0 and sub_id[dr, dc] != 0:
            sub_id[r, c] = sub_id[dr, dc]
        else:
            # Direct coastal/border drainage: bucket into ~1.5° blocks to avoid confetti
            lat = lat_max - (r + 0.5) * step
            lon = lon_min + (c + 0.5) * step
            key = (int(round(lat / 1.5)), int(round(lon / 1.5)))
            if key not in coastal_bins:
                coastal_bins[key] = next_coastal
                next_coastal += 1
            sub_id[r, c] = coastal_bins[key]

    # Count non-CAMELS India cells per sub_id and identify each sub_id's downstream receiver
    uncov = valid_mask & (~camels_mask)
    raw_counts = Counter(int(x) for x in sub_id[uncov] if x > 0)

    # Determine outlet cell (highest facc cell) of each raw sub_id
    outlet = {}  # lid -> (facc, r, c)
    for r, c in zip(*np.where(valid_mask)):
        lid = int(sub_id[r, c])
        if lid <= 0:
            continue
        fa = int(facc[r, c])
        if lid not in outlet or fa > outlet[lid][0]:
            outlet[lid] = (fa, int(r), int(c))

    raw_down = {}
    for lid, (_, r, c) in outlet.items():
        dr, dc = int(fdir_r[r, c]), int(fdir_c[r, c])
        if dr >= 0 and valid_mask[dr, dc]:
            dlid = int(sub_id[dr, dc])
            raw_down[lid] = dlid if dlid != lid else -1
        else:
            raw_down[lid] = -1

    # Filter to sub-basins with >= 95 uncovered cells (~1,500 km2)
    # Merge small ones into their downstream neighbor (or nearest kept neighbor)
    MIN_CELLS = 95
    kept = {lid for lid, cnt in raw_counts.items() if cnt >= MIN_CELLS}
    remap = {}
    for lid in raw_counts:
        if lid in kept:
            remap[lid] = lid
            continue
        # Follow downstream chain to first kept
        cur = raw_down.get(lid, -1)
        seen = {lid}
        target = -1
        while cur > 0 and cur not in seen:
            seen.add(cur)
            if cur in kept:
                target = cur
                break
            cur = raw_down.get(cur, -1)
        remap[lid] = target

    # Compute centroids of kept basins for any unmapped tiny border cells
    kept_list = sorted(kept)
    kept_cent = {}
    for lid in kept_list:
        rr, cc = np.where(uncov & (sub_id == lid))
        kept_cent[lid] = (float(rr.mean()), float(cc.mean()))

    sub_merged = np.zeros((R, C), dtype=np.int32)
    for lid, cnt in raw_counts.items():
        tgt = remap.get(lid, -1)
        if tgt < 0 and kept_list:
            rr, cc = np.where(uncov & (sub_id == lid))
            mr, mc = float(rr.mean()), float(cc.mean())
            # Only merge if reasonably close (< 35 cells ~ 140 km)
            best = min(kept_list, key=lambda k: (kept_cent[k][0] - mr) ** 2 + (kept_cent[k][1] - mc) ** 2)
            dist = math.hypot(kept_cent[best][0] - mr, kept_cent[best][1] - mc)
            if dist <= 45:
                tgt = best
        if tgt > 0:
            sub_merged[uncov & (sub_id == lid)] = tgt

    # Compute slope in degrees from DEM
    gy, gx = np.gradient(dem.astype(np.float32))
    dy_m = step * 111320.0
    lats_row = lat_max - (np.arange(R) + 0.5) * step
    dx_m = np.maximum(1000.0, dy_m * np.cos(np.radians(lats_row)))[:, None]
    slope_deg = np.degrees(np.arctan(np.hypot(gy / dy_m, gx / dx_m)))

    # Polygonize merged DEM sub-basins
    print(f"  Polygonizing {len(kept_list)} DEM sub-basins...")
    poly_parts = defaultdict(list)
    for geom_dict, val in rio_shapes(sub_merged, mask=(sub_merged > 0), transform=transform):
        val = int(val)
        if val > 0:
            poly_parts[val].append(shape(geom_dict))

    # Build final kept DEM nodes (offset index by len(camels_nodes))
    base_idx = len(camels_nodes)
    final_lids = [lid for lid in kept_list if lid in poly_parts]
    lid_to_idx = {lid: base_idx + k for k, lid in enumerate(final_lids)}
    camels_union_fast = camels_union
    india_buf = clean_poly(india_geom.buffer(0.02))
    from shapely.prepared import prep
    cu_prep = prep(camels_union_fast)
    ind_prep = prep(india_buf)
    print(f"  Building {len(final_lids)} DEM node objects...", flush=True)

    # Resolve downstream links (prefer DEM kept downstream; if exiting into CAMELS, link to that CAMELS node)
    lid_down = {}
    for lid in final_lids:
        cur = raw_down.get(lid, -1)
        seen = {lid}
        target_idx = -1
        while cur > 0 and cur not in seen:
            seen.add(cur)
            if cur in lid_to_idx:
                target_idx = lid_to_idx[cur]
                break
            # Check if outlet of cur sits inside a CAMELS basin
            if cur in outlet:
                _, orow, ocol = outlet[cur]
                ci = int(camels_raster[orow, ocol])
                if ci > 0:
                    target_idx = ci - 1
                    break
            cur = raw_down.get(cur, -1)
        # Also check immediate outlet neighbor in CAMELS raster
        if target_idx == -1 and lid in outlet:
            _, orow, ocol = outlet[lid]
            dr, dc = int(fdir_r[orow, ocol]), int(fdir_c[orow, ocol])
            if dr >= 0 and camels_raster[dr, dc] > 0:
                target_idx = int(camels_raster[dr, dc]) - 1
        lid_down[lid] = target_idx

    # Compute pixel area (km2) by row
    row_area_km2 = (step * 111.32) * (step * 111.32 * np.cos(np.radians(lats_row)))

    dem_nodes = []
    macro_counts = Counter()
    for k, lid in enumerate(final_lids):
        if k % 50 == 0:
            print(f"    DEM node {k}/{len(final_lids)}", flush=True)
        idx = base_idx + k
        g_raw = clean_poly(unary_union(poly_parts[lid]))
        g = g_raw if ind_prep.contains(g_raw) else clean_poly(g_raw.intersection(india_buf))
        if cu_prep.intersects(g):
            g_disp = clean_poly(g.difference(camels_union_fast))
        else:
            g_disp = g
        if g_disp.is_empty:
            g_disp = g
        area_mask = (sub_merged == lid)
        rr, cc = np.where(area_mask)
        area_km2 = float(row_area_km2[rr].sum())
        if area_km2 < 200:
            area_km2 = max(200.0, geom_area_km2(g_disp))
        elev = float(np.maximum(0.0, dem[rr, cc]).mean())
        slp = float(max(0.15, np.clip(slope_deg[rr, cc], 0.0, 45.0).mean()))
        cent = g_disp.representative_point()
        lat, lon = float(cent.y), float(cent.x)
        macro = classify_macro_basin(lat, lon, elev)
        macro_counts[macro] += 1
        priors = regional_priors(macro, lat, lon, elev)

        # Anchor name
        best_anchor = min(RIVER_ANCHORS, key=lambda a: (a[1] - lat) ** 2 + (a[2] - lon) ** 2)
        if math.hypot(best_anchor[1] - lat, best_anchor[2] - lon) < 2.2:
            bname = best_anchor[0]
        else:
            bname = f"{macro} Basin"
        name = f"{bname} #{macro_counts[macro]}"

        # Extract river polyline from stream cells in this basin
        s_mask = area_mask & is_stream
        rivers = []
        if s_mask.any():
            sr, sc = np.where(s_mask)
            # Pick head with lowest facc among stream cells, trace downhill inside basin
            s_order = np.argsort(facc[sr, sc])
            visited = set()
            for si in s_order:
                r0, c0 = int(sr[si]), int(sc[si])
                if (r0, c0) in visited:
                    continue
                pts = []
                r, c = r0, c0
                while r >= 0 and area_mask[r, c] and (r, c) not in visited:
                    visited.add((r, c))
                    pts.append([round(lon_min + (c + 0.5) * step, 3),
                                round(lat_max - (r + 0.5) * step, 3)])
                    dr, dc = int(fdir_r[r, c]), int(fdir_c[r, c])
                    if dr < 0:
                        break
                    r, c = dr, dc
                # Add junction step into receiver
                if r >= 0 and valid_mask[r, c] and len(pts) >= 1:
                    pts.append([round(lon_min + (c + 0.5) * step, 3),
                                round(lat_max - (r + 0.5) * step, 3)])
                if len(pts) >= 2:
                    if len(pts) > 12:
                        # Subsample preserving endpoints
                        step_i = max(1, len(pts) // 10)
                        pts = pts[::step_i] + ([pts[-1]] if pts[-1] != pts[::step_i][-1] else [])
                    max_up = float(facc[r0, c0]) * 18.0
                    # Use max facc along trace
                    for p_idx in (0, len(pts) - 1):
                        pass
                    tr_facc = float(facc[sr, sc].max()) * 16.0
                    rivers.append({
                        "coords": pts,
                        "upland_km2": round(tr_facc, 1),
                        "basin_idx": idx,
                    })
                    if len(rivers) >= 3:
                        break

        reach_k = max(0.15, min(5.0, 0.15 + 0.012 * math.sqrt(area_km2) / max(0.3, math.sqrt(slp))))
        dem_nodes.append({
            "id": f"D{lid:04d}",
            "source": "dem_copernicus",
            "gauge_id": "",
            "name": name,
            "river": bname.split(" — ")[0],
            "macro_basin": macro,
            "down": int(lid_down[lid]),
            "area": round(area_km2, 2),
            "total_area": round(area_km2, 2),  # updated below from DAG
            "lat": round(lat, 4),
            "lon": round(lon, 4),
            "clat": round(lat, 4),
            "clon": round(lon, 4),
            "reachK": round(reach_k, 3),
            "resCap": 0.0,
            "num_dams": 0,
            "attrs": {
                **priors,
                "slope": round(slp, 2),
                "elev": round(elev, 1),
                "flowAvail": 0.0,
                "obsQMean": 0.0,
                "obsBfi": 0.0,
            },
            "poly_full": g_disp,
            "poly_disp": g_disp,
            "rivers": rivers,
        })

    # Snap curated Northern reservoirs to enclosing DEM sub-basin
    for rname, rlat, rlon, cap_m3 in NORTH_RESERVOIRS:
        pt = Point(rlon, rlat)
        best_nd = None
        for nd in dem_nodes:
            if nd["poly_disp"].contains(pt):
                best_nd = nd
                break
        if best_nd is None:
            best_nd = min(dem_nodes, key=lambda nd: (nd["lat"] - rlat) ** 2 + (nd["lon"] - rlon) ** 2)
            if math.hypot(best_nd["lat"] - rlat, best_nd["lon"] - rlon) > 1.2:
                continue
        best_nd["resCap"] += cap_m3
        best_nd["num_dams"] += 1
        if rname not in best_nd["name"]:
            best_nd["name"] = f"{best_nd['river']} — {rname}"

    print(f"  Built {len(dem_nodes)} DEM sub-basins across {dict(macro_counts)}")
    return dem_nodes


def topological_order(down: np.ndarray) -> np.ndarray:
    """Return upstream-first topological ordering; break any accidental cycle safely."""
    n = len(down)
    indeg = np.zeros(n, dtype=np.int32)
    for i in range(n):
        d = int(down[i])
        if 0 <= d < n and d != i:
            indeg[d] += 1
        elif d == i:
            down[i] = -1

    q = deque([i for i in range(n) if indeg[i] == 0])
    order = []
    while q:
        u = q.popleft()
        order.append(u)
        d = int(down[u])
        if 0 <= d < n:
            indeg[d] -= 1
            if indeg[d] == 0:
                q.append(d)

    if len(order) < n:
        remaining = [i for i in range(n) if i not in set(order)]
        print(f"  WARNING: breaking {len(remaining)} cycle node(s) by clearing their down link")
        for u in remaining:
            down[u] = -1
        return topological_order(down)
    return np.array(order, dtype=np.int32)


def main():
    WORK.mkdir(parents=True, exist_ok=True)
    camels_nodes, camels_union = load_camels_part()
    dem_nodes = build_dem_part(camels_nodes, camels_union)
    all_nodes = camels_nodes + dem_nodes
    n = len(all_nodes)

    down = np.array([nd["down"] for nd in all_nodes], dtype=np.int32)
    order = topological_order(down)
    area = np.array([nd["area"] for nd in all_nodes], dtype=np.float32)

    # Recompute exact total_area upstream -> downstream along the combined DAG
    total_area = area.astype(np.float64).copy()
    for i in order:
        d = int(down[i])
        if d >= 0:
            total_area[d] += total_area[i]

    lat = np.array([nd["lat"] for nd in all_nodes], dtype=np.float32)
    lon = np.array([nd["lon"] for nd in all_nodes], dtype=np.float32)
    reachK = np.array([nd["reachK"] for nd in all_nodes], dtype=np.float32)
    resCap = np.array([nd["resCap"] for nd in all_nodes], dtype=np.float64)
    is_gauged = np.array([1 if nd["source"] == "camels_ind" else 0 for nd in all_nodes], dtype=np.uint8)

    np.savez_compressed(
        WORK / "basins.npz",
        down=down, order=order, area=area, total_area=total_area.astype(np.float32),
        lat=lat, lon=lon, reachK=reachK, resCap=resCap, is_gauged=is_gauged,
    )

    geo_nodes = []
    rivers_all = []
    for i, nd in enumerate(all_nodes):
        rings = geom_to_compact_rings(nd["poly_disp"], tol=0.018, ndigits=3)
        geo_nodes.append({
            "idx": i,
            "id": nd["id"],
            "source": nd["source"],
            "gauge_id": nd["gauge_id"],
            "name": nd["name"],
            "river": nd["river"],
            "macro_basin": nd["macro_basin"],
            "down": int(down[i]),
            "area": round(float(area[i]), 2),
            "total_area": round(float(total_area[i]), 2),
            "lat": nd["lat"],
            "lon": nd["lon"],
            "clat": nd["clat"],
            "clon": nd["clon"],
            "reachK": nd["reachK"],
            "resCap": nd["resCap"],
            "num_dams": nd["num_dams"],
            "attrs": nd["attrs"],
            "polys": rings,
        })
        rivers_all.extend(nd["rivers"])

    # Update river upland_km2 to actual total_area of its basin when higher
    for rseg in rivers_all:
        bi = rseg["basin_idx"]
        rseg["upland_km2"] = round(float(max(rseg["upland_km2"], total_area[bi])), 1)

    with open(WORK / "basins_geo.json", "w") as f:
        json.dump({
            "meta": {
                "n": n,
                "n_camels": len(camels_nodes),
                "n_dem": len(dem_nodes),
                "total_res_km3": round(float(resCap.sum() / 1e9), 2),
                "total_area_km2": round(float(area.sum()), 0),
                "outlets": int((down < 0).sum()),
            },
            "basins": geo_nodes,
            "rivers": rivers_all,
        }, f)

    print(f"== DONE: {n} basins ({len(camels_nodes)} CAMELS-IND + {len(dem_nodes)} DEM) ==")
    print(f"  Total area: {area.sum():,.0f} km2 | Total res cap: {resCap.sum()/1e9:.2f} km3 | Outlets: {(down<0).sum()} | Rivers: {len(rivers_all)}")
    print(f"  Wrote {WORK / 'basins.npz'} and {WORK / 'basins_geo.json'} ({(WORK / 'basins_geo.json').stat().st_size / 1e6:.2f} MB)")


if __name__ == "__main__":
    main()
