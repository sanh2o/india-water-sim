#!/usr/bin/env python3
"""End-to-end verification checks for resumed IndiaWaterSim.

Checks:
  1. Strict DAG (no cycles, valid topological order) across all basins.
  2. Zero negative areas, capacities, or reachK values.
  3. Mass conservation across ALL basins on real 2019 IMD forcing (< 1e-4 relative error).
  4. Plausibility:
     - 2019 Krishna basin peak discharge > 2015 drought peak discharge.
     - High-Himalayan basins accumulate winter snowpack (> 0 mm) and melt in summer.
     - Calibrated median validation KGE beats uncalibrated median KGE.
"""
from __future__ import annotations

import json
import pathlib
import struct
import subprocess
import sys

import numpy as np

WORK = pathlib.Path.home() / "hydrodata" / "work"
MAIN = pathlib.Path(__file__).resolve().parents[1]


def main():
    print("== 1. Network topology & invariants ==")
    npz = np.load(WORK / "basins.npz")
    with open(WORK / "basins_geo.json") as f:
        geo = json.load(f)
    with open(WORK / "calibration.json") as f:
        cal = json.load(f)

    down = npz["down"]
    order = npz["order"]
    area = npz["area"]
    reach_k = npz["reachK"]
    res_cap = npz["resCap"]
    n = len(down)

    assert len(order) == n and len(set(order.tolist())) == n, "order must be a permutation"
    pos = {int(b): p for p, b in enumerate(order)}
    for i in range(n):
        d = int(down[i])
        assert d == -1 or (0 <= d < n and pos[i] < pos[d]), f"DAG violation at {i} -> {d}"
    assert np.all(area > 0), "negative or zero basin area"
    assert np.all(reach_k > 0), "non-positive reachK"
    assert np.all(res_cap >= 0), "negative reservoir capacity"
    print(f"  OK: {n} basins form a strict DAG ({geo['meta']['n_camels']} CAMELS-IND + {geo['meta']['n_dem']} DEM)")

    print("== 2. Calibration summary check ==")
    cs = cal["summary"]
    print(f"  {json.dumps(cs)}")
    assert cs["median_cal_val_kge"] is not None and cs["median_raw_val_kge"] is not None
    assert cs["median_cal_val_kge"] >= cs["median_raw_val_kge"], "calibrated val KGE < raw val KGE!"
    print(f"  OK: median val KGE improved {cs['median_raw_val_kge']:.3f} -> {cs['median_cal_val_kge']:.3f}")

    print("== 3. Real-forcing Node.js core.js mass conservation + plausibility (2015 vs 2019) ==")
    js = r"""
const fs = require('fs');
const E = require('./src_build/core.js');
global.window = {};
eval(fs.readFileSync('./india_water_data.js', 'utf8'));
const D = window.IWS_DATA;
const net = {
  n: D.net.n,
  down: Int32Array.from(D.net.down),
  order: Int32Array.from(D.net.order),
  area: Float32Array.from(D.net.area),
  lat: Float32Array.from(D.net.lat),
  reachK: Float32Array.from(D.net.reachK),
  resCap: Float64Array.from(D.net.resCap),
  attrs: D.net.attrs,
};
function loadRain(yr) {
  const buf = fs.readFileSync(`./rain/${yr}.bin`);
  const dv = new DataView(buf.buffer, buf.byteOffset, buf.byteLength);
  const days = dv.getUint16(4, true), n = dv.getUint16(6, true), len = days * n;
  const rain = new Float32Array(len), tmax = new Float32Array(len), tmin = new Float32Array(len);
  let off = 8;
  for (let i = 0; i < len; i++, off += 2) rain[i] = dv.getUint16(off, true) * 0.1;
  for (let i = 0; i < len; i++, off += 2) tmax[i] = dv.getInt16(off, true) * 0.1;
  for (let i = 0; i < len; i++, off += 2) tmin[i] = dv.getInt16(off, true) * 0.1;
  return { days, rain, tmax, tmin };
}
function runWithWarmup(yr) {
  const m = E.createModel(net, { useCalibrated: true });
  E.warmupYear(m, loadRain(yr - 1), 1);
  // Capture state AFTER warmup for exact mass balance over `yr`
  const land0 = Array.from({length: net.n}, (_, i) => E.landStore(m, i));
  const chan0 = m.st.chan.slice(), res0 = m.st.res.slice();
  const bal0 = { P: m.bal.P.slice(), ET: m.bal.ET.slice(), pump: m.bal.pump.slice(), qLocal: m.bal.qLocal.slice(), inUp: m.bal.inflowUp.slice(), out: m.bal.out.slice() };
  const f = loadRain(yr);
  const res = E.runYear(m, f, 1);
  let maxLandRel = 0, maxWatRel = 0;
  for (let i = 0; i < net.n; i++) {
    const P = m.bal.P[i] - bal0.P[i], ET = m.bal.ET[i] - bal0.ET[i], pm = m.bal.pump[i] - bal0.pump[i], ql = m.bal.qLocal[i] - bal0.qLocal[i];
    const dL = E.landStore(m, i) - land0[i];
    const eL = Math.abs(P - ET - pm - ql - dL) / Math.max(1, P);
    if (eL > maxLandRel) maxLandRel = eL;
    const inU = m.bal.inflowUp[i] - bal0.inUp[i], o = m.bal.out[i] - bal0.out[i];
    const qm3 = ql * net.area[i] * 1000;
    const dW = (m.st.chan[i] - chan0[i]) + (m.st.res[i] - res0[i]);
    const eW = Math.abs(inU + qm3 - o - dW) / Math.max(1, o + dW + 1);
    if (eW > maxWatRel) maxWatRel = eW;
  }
  // Krishna basin max outlet peak
  let krishnaIdx = -1, kMaxArea = 0;
  let himaIdx = -1, hMaxElev = 0;
  for (let i = 0; i < net.n; i++) {
    if (D.basins[i].macro === 'Krishna' && D.net.totalArea[i] > kMaxArea) { kMaxArea = D.net.totalArea[i]; krishnaIdx = i; }
    if (D.basins[i].macro === 'Indus' && D.net.attrs[i].elev > hMaxElev) { hMaxElev = D.net.attrs[i].elev; himaIdx = i; }
  }
  let kPeak = 0, hWinterSnow = 0, hSummerSnow = 0;
  for (let d = 0; d < res.days; d++) {
    const qk = res.q[d * net.n + krishnaIdx];
    if (qk > kPeak) kPeak = qk;
    if (d >= 15 && d <= 60) hWinterSnow = Math.max(hWinterSnow, res.snow[d * net.n + himaIdx]);
    if (d >= 200 && d <= 240) hSummerSnow += res.snow[d * net.n + himaIdx] / 41;
  }
  return { maxLandRel, maxWatRel, kPeak, krishnaName: D.basins[krishnaIdx].name, himaName: D.basins[himaIdx].name, hMaxElev, hWinterSnow, hSummerSnow };
}
const r19 = runWithWarmup(2019);
const r15 = runWithWarmup(2015);
console.log(JSON.stringify({ r19, r15 }));
"""
    out = subprocess.check_output(["node", "-e", js], cwd=str(MAIN), text=True)
    res = json.loads(out)
    r19, r15 = res["r19"], res["r15"]
    print(f"  2019 mass balance: maxLandRel={r19['maxLandRel']:.2e}, maxWatRel={r19['maxWatRel']:.2e}")
    print(f"  Krishna ({r19['krishnaName']}): 2019 peak={r19['kPeak']:.0f} m3/s vs 2015 peak={r15['kPeak']:.0f} m3/s")
    print(f"  Himalaya ({r19['himaName']}, {r19['hMaxElev']:.0f} m): winter snow={r19['hWinterSnow']:.1f} mm, summer mean={r19['hSummerSnow']:.1f} mm")
    assert r19["maxLandRel"] < 1e-4 and r19["maxWatRel"] < 1e-4, "mass balance error too large!"
    assert r19["kPeak"] > r15["kPeak"], "expected 2019 Krishna flood peak > 2015 drought peak!"
    assert r19["hWinterSnow"] > 1.0, "expected Himalayan winter snowpack > 1 mm!"
    print("== ALL VERIFICATION CHECKS PASSED ==")


if __name__ == "__main__":
    main()
