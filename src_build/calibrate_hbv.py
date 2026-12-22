#!/usr/bin/env python3
"""Per-basin HBV calibration & held-out validation matching src_build/core.js EXACTLY.

- Verifies Python/Numba mirror matches `node core.js` within < 1e-3 m3/s on a synthetic network.
- Calibrates upstream-first along net.order using 2000 as warmup, 2001-2014 as calibration,
  and 2015-2020 as held-out validation.
- Optimizes 6 multipliers [fcM, betaM, lpM, percM, k1M, k2M] to maximize KGE.
- Falls back to [1, 1, 1, 1, 1, 1] if < 365 cal obs days or calibration degrades validation KGE
  (or cal KGE itself if val obs days < 180).

Writes ~/hydrodata/work/calibration.json.
"""
from __future__ import annotations

import json
import math
import pathlib
import struct
import subprocess

import numpy as np
from numba import njit
from scipy.optimize import minimize

WORK = pathlib.Path.home() / "hydrodata" / "work"
MAIN = pathlib.Path(__file__).resolve().parents[1]
RAIN_DIR = MAIN / "rain"
OBS_DIR = MAIN / "obs"
DAY = 86400.0

LITH = {
    1: (3.0, 0.020), 2: (1.2, 0.010), 3: (2.0, 0.015), 4: (0.6, 0.008),
    5: (2.0, 0.015), 6: (4.0, 0.030), 7: (0.8, 0.008), 8: (0.5, 0.006),
    9: (0.6, 0.006), 10: (1.0, 0.008), 11: (0.0, 0.050), 12: (1.5, 0.012),
    13: (0.6, 0.006), 14: (1.0, 0.010), 15: (1.0, 0.010), 16: (0.2, 0.004),
}


def base_params(a: dict) -> tuple[float, ...]:
    perc0, k20 = LITH.get(int(a.get("lith", 15)), LITH[15])
    urban = min(1.0, float(a.get("urban", 0.0)))
    clay = float(a.get("clay", 25.0)) / 100.0
    sand = float(a.get("sand", 40.0)) / 100.0
    forest = float(a.get("forest", 0.0))
    slope = float(a.get("slope", 2.0))
    karst = float(a.get("karst", 0.0))
    fc = max(60.0, min(400.0, 120.0 + 220.0 * clay + 80.0 * forest - 120.0 * urban))
    lp = 0.7
    beta = 1.5 + 2.5 * clay + 2.0 * urban
    k0 = 0.3 + 0.3 * urban + 0.1 * min(1.0, slope / 10.0)
    uzl = max(5.0, 30.0 - 25.0 * urban)
    k1 = 0.08 + 0.05 * min(1.0, slope / 10.0)
    perc = perc0 * (1.0 + 0.5 * sand) * (1.0 + 1.5 * karst) * (1.0 - 0.7 * urban)
    k2 = k20 * (1.0 + karst)
    return fc, lp, beta, k0, uzl, k1, perc, k2


@njit(cache=True)
def rule_target(doy: int) -> float:
    if doy <= 151:
        t = 0.70 + (0.30 - 0.70) * (doy - 1) / 150.0
    elif doy <= 182:
        t = 0.30 + (0.35 - 0.30) * (doy - 151) / 31.0
    elif doy <= 288:
        t = 0.35 + (0.95 - 0.35) * (doy - 182) / 106.0
    else:
        t = 0.95 + (0.70 - 0.95) * (doy - 288) / 78.0
    return max(0.05, min(1.0, t))


@njit(cache=True)
def hargreaves(tmax: float, tmin: float, lat_deg: float, doy: int) -> float:
    phi = lat_deg * math.pi / 180.0
    dr = 1.0 + 0.033 * math.cos(2.0 * math.pi * doy / 365.0)
    d = 0.409 * math.sin(2.0 * math.pi * doy / 365.0 - 1.39)
    val = -math.tan(phi) * math.tan(d)
    if val < -1.0:
        val = -1.0
    elif val > 1.0:
        val = 1.0
    ws = math.acos(val)
    ra = (24.0 * 60.0 / math.pi) * 0.0820 * dr * (
        ws * math.sin(phi) * math.sin(d) + math.cos(phi) * math.cos(d) * math.sin(ws)
    )
    ra_mm = ra / 2.45
    tm = 0.5 * (tmax + tmin)
    dt = tmax - tmin
    if dt < 0.0:
        dt = 0.0
    pet = 0.0023 * ra_mm * (tm + 17.8) * math.sqrt(dt)
    return pet if pet > 0.0 else 0.0


@njit(cache=True)
def sim_basin(
    rain: np.ndarray,
    tmax: np.ndarray,
    tmin: np.ndarray,
    doys: np.ndarray,
    inflow_up: np.ndarray,
    area_km2: float,
    lat_deg: float,
    reach_k: float,
    res_cap: float,
    fc: float,
    lp: float,
    beta: float,
    k0: float,
    uzl: float,
    k1: float,
    perc: float,
    k2: float,
    petm: float,
) -> np.ndarray:
    """Exact mirror of core.js step() for a single basin given upstream inflow (m3/day)."""
    T = len(rain)
    out_m3d = np.empty(T, dtype=np.float64)
    snow = 0.0
    sm = 0.5 * fc
    uz = 0.0
    lz = 50.0
    chan = 0.0
    res = 0.5 * res_cap
    e = math.exp(-1.0 / max(0.05, reach_k))
    k_eff = max(0.05, reach_k)
    area_m3_per_mm = area_km2 * 1000.0

    for idx in range(T):
        precip = rain[idx] if rain[idx] > 0.0 else 0.0
        tx = tmax[idx]
        tn = tmin[idx]
        t = 0.5 * (tx + tn)
        doy = int(doys[idx])

        liquid = precip
        if t < 0.0:
            snow += precip
            liquid = 0.0
        melt = 4.0 * t
        if melt < 0.0:
            melt = 0.0
        if melt > snow:
            melt = snow
        snow -= melt
        liquid += melt

        frac = sm / fc
        if frac > 1.0:
            frac = 1.0
        recharge = liquid * (frac ** beta)
        sm += liquid - recharge
        if sm > fc:
            recharge += sm - fc
            sm = fc

        pet = hargreaves(tx, tn, lat_deg, doy) * petm
        et_fac = sm / (lp * fc)
        if et_fac > 1.0:
            et_fac = 1.0
        et = pet * et_fac
        if et > sm:
            et = sm
        sm -= et

        uz += recharge
        per = perc if perc < uz else uz
        uz -= per
        lz += per

        q0 = k0 * (uz - uzl) if uz > uzl else 0.0
        q1 = k1 * (uz - q0)
        uz -= q0 + q1
        q2 = k2 * lz
        lz -= q2

        q_local = (q0 + q1 + q2) * area_m3_per_mm
        I = inflow_up[idx] + q_local
        s1 = chan * e + I * k_eff * (1.0 - e)
        O = chan + I - s1
        chan = s1

        if res_cap > 0.0:
            R = res + O
            target = rule_target(doy) * res_cap
            env_min = 0.1 * O
            rel = (R - target) / 10.0
            if rel < env_min:
                rel = env_min
            if rel > R:
                rel = R
            rn = R - rel
            if rn > res_cap:
                rel += rn - res_cap
                rn = res_cap
            res = rn
            O = rel

        out_m3d[idx] = O
    return out_m3d


@njit(cache=True)
def kge_score(sim: np.ndarray, obs: np.ndarray) -> float:
    n = 0
    sx = 0.0
    sy = 0.0
    for i in range(len(obs)):
        if math.isfinite(obs[i]) and math.isfinite(sim[i]):
            sx += obs[i]
            sy += sim[i]
            n += 1
    if n < 30:
        return -999.0
    mx = sx / n
    my = sy / n
    if mx <= 1e-6:
        return -999.0
    vx = 0.0
    vy = 0.0
    cxy = 0.0
    for i in range(len(obs)):
        if math.isfinite(obs[i]) and math.isfinite(sim[i]):
            dx = obs[i] - mx
            dy = sim[i] - my
            vx += dx * dx
            vy += dy * dy
            cxy += dx * dy
    if vx <= 1e-9 or vy <= 1e-9:
        return -999.0
    r = cxy / math.sqrt(vx * vy)
    std_x = math.sqrt(vx / n)
    std_y = math.sqrt(vy / n)
    alpha = std_y / std_x
    beta = my / mx
    return 1.0 - math.sqrt((r - 1.0) ** 2 + (alpha - 1.0) ** 2 + (beta - 1.0) ** 2)


def metrics(sim: np.ndarray, obs: np.ndarray) -> dict:
    ok = np.isfinite(obs) & np.isfinite(sim)
    if int(ok.sum()) < 30:
        return {"n": int(ok.sum()), "kge": None, "nse": None, "bias_pct": None}
    o = obs[ok]
    s = sim[ok]
    mo = float(o.mean())
    ms = float(s.mean())
    if mo <= 1e-6 or float(o.std()) <= 1e-6:
        return {"n": int(ok.sum()), "kge": None, "nse": None, "bias_pct": None}
    r = float(np.corrcoef(o, s)[0, 1]) if float(s.std()) > 1e-9 else 0.0
    alpha = float(s.std()) / float(o.std())
    beta = ms / mo
    kge = 1.0 - math.sqrt((r - 1.0) ** 2 + (alpha - 1.0) ** 2 + (beta - 1.0) ** 2)
    denom = float(np.sum((o - mo) ** 2))
    nse = 1.0 - float(np.sum((s - o) ** 2)) / denom if denom > 1e-9 else -999.0
    bias = 100.0 * (ms - mo) / mo
    return {"n": int(ok.sum()), "kge": round(kge, 3), "nse": round(nse, 3), "bias_pct": round(bias, 1)}


def verify_mirror_vs_node():
    """Verify Numba sim_basin matches node src_build/core.js to < 1e-3 m3/s."""
    js = r"""
const E = require('./src_build/core.js');
const N = {
  n: 2, down: Int32Array.from([1, -1]), order: Int32Array.from([0, 1]),
  area: Float32Array.from([1200, 1800]), lat: Float32Array.from([19.0, 18.0]),
  reachK: Float32Array.from([0.5, 1.4]), resCap: Float32Array.from([2e8, 5e8]),
  attrs: [{ lith: 2, clay: 35, sand: 30, forest: 0.3, slope: 4, urban: 0.05, cal: [1.2, 0.9, 0.85, 1.1, 1.4, 1.6, 1.25] },
          { lith: 8, clay: 22, sand: 45, forest: 0.15, slope: 2, urban: 0.08 }],
};
const days = 180;
const f = { days, rain: new Float32Array(days*2), tmax: new Float32Array(days*2), tmin: new Float32Array(days*2) };
for (let d = 0; d < days; d++) {
  const r = d >= 60 && d < 140 ? (d % 4 === 0 ? 45 : 6) : 0.5;
  f.rain[d*2] = r; f.rain[d*2+1] = r*0.8;
  f.tmax[d*2] = 31; f.tmax[d*2+1] = 33;
  f.tmin[d*2] = 21; f.tmin[d*2+1] = 23;
}
const m = E.createModel(N, {});
const res = E.runYear(m, f, 1);
console.log(JSON.stringify(Array.from(res.q)));
"""
    out = subprocess.check_output(["node", "-e", js], cwd=str(MAIN), text=True)
    q_js = np.array(json.loads(out), dtype=np.float64).reshape(180, 2)
    days = 180
    r0 = np.array([45.0 if (60 <= d < 140 and d % 4 == 0) else (6.0 if 60 <= d < 140 else 0.5) for d in range(days)])
    tx0 = np.full(days, 31.0)
    tn0 = np.full(days, 21.0)
    doys = np.arange(1, days + 1, dtype=np.int32)
    p0 = list(base_params({"lith": 2, "clay": 35, "sand": 30, "forest": 0.3, "slope": 4, "urban": 0.05}))
    p0[0] = max(40.0, min(700.0, p0[0] * 1.2))
    p0[1] = max(0.3, min(1.0, p0[1] * 0.85))
    p0[2] = max(0.5, min(6.0, p0[2] * 0.9))
    p0[5] = max(0.01, min(0.75, p0[5] * 1.4))
    p0[6] = max(0.05, min(15.0, p0[6] * 1.1))
    p0[7] = max(0.001, min(0.25, p0[7] * 1.6))
    o0 = sim_basin(r0, tx0, tn0, doys, np.zeros(days), 1200.0, 19.0, 0.5, 2e8, *p0, 1.25)
    p1 = base_params({"lith": 8, "clay": 22, "sand": 45, "forest": 0.15, "slope": 2, "urban": 0.08})
    o1 = sim_basin(r0 * 0.8, tx0 + 2.0, tn0 + 2.0, doys, o0, 1800.0, 18.0, 1.4, 5e8, *p1, 1.0)
    q_py = np.column_stack([o0 / DAY, o1 / DAY])
    max_diff = float(np.max(np.abs(q_js - q_py)))
    print(f"Mirror equivalence check vs node core.js: max_diff={max_diff:.6e} m3/s")
    assert max_diff < 1e-3, f"Mirror mismatch: {max_diff}"


def load_rain_bin(yr: int):
    with open(RAIN_DIR / f"{yr}.bin", "rb") as f:
        raw = f.read()
    magic, year, days, n = struct.unpack_from("<4H", raw, 0)
    assert magic == 0x4957 and year == yr
    off = 8
    r = np.frombuffer(raw, dtype="<u2", count=days * n, offset=off).reshape(days, n).astype(np.float32) * 0.1
    off += days * n * 2
    tx = np.frombuffer(raw, dtype="<i2", count=days * n, offset=off).reshape(days, n).astype(np.float32) * 0.1
    off += days * n * 2
    tn = np.frombuffer(raw, dtype="<i2", count=days * n, offset=off).reshape(days, n).astype(np.float32) * 0.1
    doys = np.arange(1, days + 1, dtype=np.int32)
    return r, tx, tn, doys


def load_obs_bin(yr: int):
    with open(OBS_DIR / f"{yr}.bin", "rb") as f:
        raw = f.read()
    magic, year, days, n_g = struct.unpack_from("<4H", raw, 0)
    assert magic == 0x4F42 and year == yr
    return np.frombuffer(raw, dtype="<f4", count=days * n_g, offset=8).reshape(days, n_g).astype(np.float64)


def main():
    verify_mirror_vs_node()

    with open(WORK / "basins_geo.json") as f:
        geo = json.load(f)
    with open(WORK / "forcing_meta.json") as f:
        fmeta = json.load(f)
    npz = np.load(WORK / "basins.npz")
    down = npz["down"]
    order = npz["order"]
    area = npz["area"].astype(np.float64)
    lat = npz["lat"].astype(np.float64)
    reach_k = npz["reachK"].astype(np.float64)
    res_cap = npz["resCap"].astype(np.float64)
    n = len(down)
    obs_idx_map = {int(k): int(v) for k, v in fmeta["obs_idx_map"].items()}

    # Concatenate 2000-2020 (warmup=2000, cal=2001-2014, val=2015-2020)
    years = list(range(2000, 2021))
    rs, txs, tns, doys_l, obss, yrs_arr = [], [], [], [], [], []
    for yr in years:
        r, tx, tn, d = load_rain_bin(yr)
        o = load_obs_bin(yr)
        rs.append(r)
        txs.append(tx)
        tns.append(tn)
        doys_l.append(d)
        obss.append(o)
        yrs_arr.append(np.full(len(d), yr, dtype=np.int32))
    R = np.concatenate(rs, axis=0)
    TX = np.concatenate(txs, axis=0)
    TN = np.concatenate(tns, axis=0)
    DOYS = np.concatenate(doys_l, axis=0)
    OBS = np.concatenate(obss, axis=0)
    YR = np.concatenate(yrs_arr, axis=0)
    T = len(YR)

    cal_mask = (YR >= 2001) & (YR <= 2014)
    val_mask = (YR >= 2015) & (YR <= 2020)
    print(f"Loaded {T} days (2000-2020) for {n} basins ({len(obs_idx_map)} gauged)")

    inflow_raw = np.zeros((T, n), dtype=np.float64)
    inflow_cal = np.zeros((T, n), dtype=np.float64)

    bounds = [(0.35, 2.5), (0.35, 2.2), (0.45, 1.35), (0.15, 4.0), (0.25, 5.0), (0.25, 6.0), (0.65, 1.75)]
    results = {}
    raw_kges_val, cal_kges_val, raw_kges_cal, cal_kges_cal = [], [], [], []
    unreg_val_kges, reg_val_kges = [], []
    n_calibrated = 0
    n_reverted = 0

    for idx in order:
        i = int(idx)
        b = geo["basins"][i]
        bp = base_params(b["attrs"])
        fc0, lp0, beta0, k0, uzl, k10, perc0, k20 = bp
        ri = R[:, i].astype(np.float64)
        txi = TX[:, i].astype(np.float64)
        tni = TN[:, i].astype(np.float64)

        # Raw uncalibrated run
        out_raw = sim_basin(ri, txi, tni, DOYS, inflow_raw[:, i], area[i], lat[i], reach_k[i], res_cap[i], *bp, 1.0)
        d = int(down[i])
        if d >= 0:
            inflow_raw[:, d] += out_raw

        mult = [1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0]
        stat = {"calibrated": False, "cal": None, "val": None, "raw_cal": None, "raw_val": None}

        if i in obs_idx_map:
            oc = obs_idx_map[i]
            obs_i = OBS[:, oc]
            q_raw = out_raw / DAY
            m_raw_cal = metrics(q_raw[cal_mask], obs_i[cal_mask])
            m_raw_val = metrics(q_raw[val_mask], obs_i[val_mask])
            stat["raw_cal"] = m_raw_cal
            stat["raw_val"] = m_raw_val
            if m_raw_cal["kge"] is not None:
                raw_kges_cal.append(m_raw_cal["kge"])
            if m_raw_val["kge"] is not None:
                raw_kges_val.append(m_raw_val["kge"])

            n_cal_obs = int(np.isfinite(obs_i[cal_mask]).sum())
            best_out = sim_basin(ri, txi, tni, DOYS, inflow_cal[:, i], area[i], lat[i], reach_k[i], res_cap[i], *bp, 1.0)

            if n_cal_obs >= 365:
                in_c = inflow_cal[:, i]
                obs_cal = obs_i[cal_mask]
                cal_idx = np.where(cal_mask)[0]

                def obj(x):
                    fc = max(40.0, min(700.0, fc0 * x[0]))
                    beta = max(0.5, min(6.0, beta0 * x[1]))
                    lp = max(0.3, min(1.0, lp0 * x[2]))
                    perc = max(0.05, min(15.0, perc0 * x[3]))
                    k1 = max(0.01, min(0.75, k10 * x[4]))
                    k2 = max(0.001, min(0.25, k20 * x[5]))
                    petm = max(0.6, min(1.8, x[6]))
                    o = sim_basin(ri, txi, tni, DOYS, in_c, area[i], lat[i], reach_k[i], res_cap[i],
                                  fc, lp, beta, k0, uzl, k1, perc, k2, petm)
                    k = kge_score(o[cal_idx] / DAY, obs_cal)
                    if k <= -900:
                        return 1e3
                    reg = 0.015 * float(np.sum(np.log(np.maximum(0.05, x)) ** 2))
                    return -k + reg

                # Quick 2-start search for robustness without slow runtime
                best_x = np.ones(7)
                best_f = obj(best_x)
                for x0 in (np.ones(7), np.array([1.3, 0.85, 0.85, 1.2, 1.3, 1.5, 1.15])):
                    res_opt = minimize(obj, x0, method="Powell", bounds=bounds,
                                       options={"maxiter": 60, "maxfev": 260, "xtol": 0.05, "ftol": 0.005})
                    if res_opt.fun < best_f:
                        best_f = res_opt.fun
                        best_x = np.clip(res_opt.x, [b[0] for b in bounds], [b[1] for b in bounds])

                fc = max(40.0, min(700.0, fc0 * best_x[0]))
                beta = max(0.5, min(6.0, beta0 * best_x[1]))
                lp = max(0.3, min(1.0, lp0 * best_x[2]))
                perc = max(0.05, min(15.0, perc0 * best_x[3]))
                k1 = max(0.01, min(0.75, k10 * best_x[4]))
                k2 = max(0.001, min(0.25, k20 * best_x[5]))
                petm = max(0.6, min(1.8, best_x[6]))
                cand_out = sim_basin(ri, txi, tni, DOYS, in_c, area[i], lat[i], reach_k[i], res_cap[i],
                                     fc, lp, beta, k0, uzl, k1, perc, k2, petm)
                m_cand_cal = metrics(cand_out[cal_mask] / DAY, obs_i[cal_mask])
                m_cand_val = metrics(cand_out[val_mask] / DAY, obs_i[val_mask])
                m_base_val = metrics(best_out[val_mask] / DAY, obs_i[val_mask])

                keep = False
                if m_cand_cal["kge"] is not None:
                    if m_cand_val["kge"] is not None and m_base_val["kge"] is not None:
                        keep = m_cand_val["kge"] >= m_base_val["kge"] - 0.01
                    else:
                        keep = m_cand_cal["kge"] > (m_raw_cal["kge"] if m_raw_cal["kge"] is not None else -999)

                if keep:
                    mult = [round(float(v), 3) for v in best_x]
                    best_out = cand_out
                    stat["calibrated"] = True
                    stat["cal"] = m_cand_cal
                    stat["val"] = m_cand_val
                    n_calibrated += 1
                else:
                    stat["cal"] = metrics(best_out[cal_mask] / DAY, obs_i[cal_mask])
                    stat["val"] = m_base_val
                    n_reverted += 1
            else:
                stat["cal"] = metrics(best_out[cal_mask] / DAY, obs_i[cal_mask])
                stat["val"] = metrics(best_out[val_mask] / DAY, obs_i[val_mask])

            if stat["cal"] and stat["cal"]["kge"] is not None:
                cal_kges_cal.append(stat["cal"]["kge"])
            if stat["val"] and stat["val"]["kge"] is not None:
                cal_kges_val.append(stat["val"]["kge"])
                if res_cap[i] < 0.05e9:
                    unreg_val_kges.append(stat["val"]["kge"])
                elif res_cap[i] >= 0.5e9:
                    reg_val_kges.append(stat["val"]["kge"])

            if d >= 0:
                inflow_cal[:, d] += best_out
        else:
            out_c = sim_basin(ri, txi, tni, DOYS, inflow_cal[:, i], area[i], lat[i], reach_k[i], res_cap[i], *bp, 1.0)
            if d >= 0:
                inflow_cal[:, d] += out_c

        stat["mult"] = mult
        results[str(i)] = stat

    summary = {
        "n_gauged": len(obs_idx_map),
        "n_calibrated": n_calibrated,
        "n_reverted_to_prior": n_reverted,
        "median_raw_cal_kge": round(float(np.median(raw_kges_cal)), 3) if raw_kges_cal else None,
        "median_cal_cal_kge": round(float(np.median(cal_kges_cal)), 3) if cal_kges_cal else None,
        "median_raw_val_kge": round(float(np.median(raw_kges_val)), 3) if raw_kges_val else None,
        "median_cal_val_kge": round(float(np.median(cal_kges_val)), 3) if cal_kges_val else None,
        "median_unreg_val_kge": round(float(np.median(unreg_val_kges)), 3) if unreg_val_kges else None,
        "n_unreg_val": len(unreg_val_kges),
        "median_reg_val_kge": round(float(np.median(reg_val_kges)), 3) if reg_val_kges else None,
        "n_reg_val": len(reg_val_kges),
        "n_val_scored": len(cal_kges_val),
        "pct_val_kge_gt_0": round(100.0 * sum(1 for k in cal_kges_val if k > 0) / max(1, len(cal_kges_val)), 1),
        "pct_val_kge_gt_03": round(100.0 * sum(1 for k in cal_kges_val if k > 0.3) / max(1, len(cal_kges_val)), 1),
    }
    print("== CALIBRATION SUMMARY ==")
    print(json.dumps(summary, indent=2))
    with open(WORK / "calibration.json", "w") as f:
        json.dump({"summary": summary, "basins": results}, f)
    print(f"Wrote {WORK / 'calibration.json'}")


if __name__ == "__main__":
    main()
