/* IndiaWaterSim engine: per-sub-basin daily water balance, routing and reservoirs. No DOM.
 *
 * Land (per sub-basin, mm over the basin), HBV-light structure:
 *   snow (degree-day) -> soil moisture SM (field capacity FC) -> actual ET from PET and SM/(LP*FC)
 *   -> recharge = input * (SM/FC)^BETA -> upper zone UZ (quick flow K0 above UZL, interflow K1)
 *   -> percolation PERC -> lower zone LZ (groundwater, baseflow K2) - pumping
 * PET: Hargreaves from daily Tmax/Tmin and latitude.
 * Routing: one linear reservoir per reach (Muskingum with X = 0), solved exactly over the day, so it is stable
 *   for any reach length and conserves volume exactly. Basins are processed upstream first.
 * Reservoirs: lumped per sub-basin (capacity from BasinATLAS reservoir volume, or GRanD), with a rule curve:
 *   fill through the monsoon, draw down to a target by the end of May, environmental minimum, spill above capacity.
 * All parameters are set from basin attributes (modelled, not calibrated).
 */
(function (root) {
  'use strict';
  const DAY = 86400;

  // ---------------------------------------------------------------- parameters from attributes
  // Lithology (GLiM classes as in BasinATLAS lit_cl_smj): permeability class -> percolation and baseflow recession.
  // 1 su unconsolidated, 2 vb basic volcanic, 3 ss siliciclastic sed., 4 pb basic plutonic, 5 sm mixed sed.,
  // 6 sc carbonate, 7 va acid volcanic, 8 mt metamorphic, 9 pa acid plutonic, 10 vi intermediate volcanic,
  // 11 wb water, 12 py pyroclastic, 13 pi intermediate plutonic, 14 ev evaporites, 15 nd no data, 16 ig ice
  const LITH = {   //   PERC mm/d, K2 1/d (baseflow recession), label
    1: [3.0, 0.020, 'unconsolidated sediments'], 2: [1.2, 0.010, 'basic volcanics (e.g. Deccan basalt)'],
    3: [2.0, 0.015, 'siliciclastic sediments'], 4: [0.6, 0.008, 'basic plutonics'], 5: [2.0, 0.015, 'mixed sediments'],
    6: [4.0, 0.030, 'carbonates'], 7: [0.8, 0.008, 'acid volcanics'], 8: [0.5, 0.006, 'metamorphics'],
    9: [0.6, 0.006, 'acid plutonics (e.g. granite)'], 10: [1.0, 0.008, 'intermediate volcanics'], 11: [0, 0.05, 'water'],
    12: [1.5, 0.012, 'pyroclastics'], 13: [0.6, 0.006, 'intermediate plutonics'], 14: [1.0, 0.010, 'evaporites'],
    15: [1.0, 0.010, 'no data'], 16: [0.2, 0.004, 'ice'],
  };

  function deriveParams(a, sc) {
    // a: attributes of one basin {lith, karst, sand, clay, urban, crop, forest, slope, area, lat, elev, resv, cal?}
    // sc: scenario levers (urbanisation shift, useCalibrated etc.)
    const L = LITH[a.lith] || LITH[15];
    const urban = Math.min(1, (a.urban || 0) + (sc.urban || 0));
    const clay = (a.clay || 25) / 100, sand = (a.sand || 40) / 100;
    let FC = Math.max(60, Math.min(400, 120 + 220 * clay + 80 * (a.forest || 0) - 120 * urban));   // mm
    let LP = 0.7;
    let BETA = 1.5 + 2.5 * clay + 2.0 * urban;                    // steeper: wetter soils shed more
    const K0 = 0.3 + 0.3 * urban + 0.1 * Math.min(1, (a.slope || 2) / 10);
    const UZL = Math.max(5, 30 - 25 * urban);
    let K1 = 0.08 + 0.05 * Math.min(1, (a.slope || 2) / 10);
    let PERC = L[0] * (1 + 0.5 * sand) * (1 + 1.5 * (a.karst || 0)) * (1 - 0.7 * urban);
    let K2 = L[1] * (1 + (a.karst || 0));
    let PETM = 1.0;
    if (sc.useCalibrated !== false && a.cal && a.cal.length >= 6) {
      FC = Math.max(40, Math.min(700, FC * a.cal[0]));
      BETA = Math.max(0.5, Math.min(6.0, BETA * a.cal[1]));
      LP = Math.max(0.3, Math.min(1.0, LP * a.cal[2]));
      PERC = Math.max(0.05, Math.min(15.0, PERC * a.cal[3]));
      K1 = Math.max(0.01, Math.min(0.75, K1 * a.cal[4]));
      K2 = Math.max(0.001, Math.min(0.25, K2 * a.cal[5]));
      if (a.cal.length >= 7) PETM = Math.max(0.6, Math.min(1.8, a.cal[6]));
    }
    return {
      FC,
      LP,
      BETA,
      K0,
      UZL,
      K1,
      PERC,
      K2,
      PETM,
      TT: 0.0, CFMAX: 4.0,                                      // degree-day snow (C, mm/C/day)
    };
  }

  // ---------------------------------------------------------------- PET (Hargreaves)
  function extraterrestrialMM(latDeg, doy) {   // Ra in mm/day of evaporation equivalent (FAO-56 eq. 21, /2.45)
    const phi = latDeg * Math.PI / 180, dr = 1 + 0.033 * Math.cos(2 * Math.PI * doy / 365);
    const d = 0.409 * Math.sin(2 * Math.PI * doy / 365 - 1.39);
    const ws = Math.acos(Math.max(-1, Math.min(1, -Math.tan(phi) * Math.tan(d))));
    const Ra = 24 * 60 / Math.PI * 0.0820 * dr * (ws * Math.sin(phi) * Math.sin(d) + Math.cos(phi) * Math.cos(d) * Math.sin(ws));
    return Ra / 2.45;
  }
  function hargreaves(tmax, tmin, latDeg, doy) {
    const tm = (tmax + tmin) / 2, dt = Math.max(0, tmax - tmin);
    return Math.max(0, 0.0023 * extraterrestrialMM(latDeg, doy) * (tm + 17.8) * Math.sqrt(dt));
  }

  // ---------------------------------------------------------------- reservoir rule
  // Target storage fraction by day of year: low (0.3) at the end of May, rising through the monsoon to 0.95 by
  // mid-October, then drawn down. `sc.damHold` (0..1) shifts the targets up (hold more) or down (release more).
  function ruleTarget(doy, sc) {
    const pts = [[1, 0.70], [151, 0.30], [182, 0.35], [288, 0.95], [366, 0.70]];
    let t = 0.5;
    for (let i = 1; i < pts.length; i++) if (doy <= pts[i][0]) {
      const [x0, y0] = pts[i - 1], [x1, y1] = pts[i];
      t = y0 + (y1 - y0) * (doy - x0) / (x1 - x0); break;
    }
    return Math.max(0.05, Math.min(1, t + (sc.damHold || 0) * 0.3));
  }

  // ---------------------------------------------------------------- model
  /* net: {n, down: Int32Array (index or -1), order: Int32Array (upstream first), area: Float32Array km2,
   *       lat: Float32Array, reachK: Float32Array (days), resCap: Float32Array (m3), attrs: [ {...} ]}
   */
  function createModel(net, scenario) {
    const sc = Object.assign({ rainMult: 1, rainShiftDays: 0, urban: 0, damHold: 0, pumpMM: 0, envMinFrac: 0.1 }, scenario || {});
    const n = net.n;
    const P = net.attrs.map(a => deriveParams(a, sc));
    const st = {
      snow: new Float64Array(n), SM: new Float64Array(n), UZ: new Float64Array(n), LZ: new Float64Array(n),
      chan: new Float64Array(n), res: new Float64Array(n),          // m3 in channel store and reservoir
      outflow: new Float64Array(n),                                 // m3/day leaving each basin (to downstream)
    };
    for (let i = 0; i < n; i++) { st.SM[i] = 0.5 * P[i].FC; st.LZ[i] = 50; st.res[i] = 0.5 * net.resCap[i]; }
    // cumulative balance (mm over each basin for land; m3 for water bodies) for conservation checks
    const bal = { P: new Float64Array(n), ET: new Float64Array(n), pump: new Float64Array(n),
                  qLocal: new Float64Array(n), inflowUp: new Float64Array(n), out: new Float64Array(n) };
    return { net, sc, P, st, bal };
  }

  function landStore(m, i) {   // mm currently held on the land of basin i
    const s = m.st; return s.snow[i] + s.SM[i] + s.UZ[i] + s.LZ[i];
  }

  /* One day. rain: mm per basin (array-like), tmax/tmin: deg C per basin, doy: 1..366.
   * Returns per-basin daily values written into `out` (optional): q m3/s at outlet, runoff mm, SM fraction. */
  function step(m, rain, tmax, tmin, doy, out) {
    const { net, sc, P, st, bal } = m, n = net.n;
    const qLocal = new Float64Array(n);           // m3/day of local runoff entering basin i's channel
    for (let i = 0; i < n; i++) {
      const p = P[i];
      let precip = Math.max(0, rain[i] * sc.rainMult);
      const tx = tmax[i], tn = tmin[i], t = (tx + tn) / 2;
      bal.P[i] += precip;
      // snow
      let liquid = precip;
      if (t < p.TT) { st.snow[i] += precip; liquid = 0; }
      const melt = Math.min(st.snow[i], Math.max(0, p.CFMAX * (t - p.TT)));
      st.snow[i] -= melt; liquid += melt;
      // soil
      const fc = p.FC;
      const frac = Math.min(1, st.SM[i] / fc);
      let recharge = liquid * Math.pow(frac, p.BETA);
      st.SM[i] += liquid - recharge;
      if (st.SM[i] > fc) { recharge += st.SM[i] - fc; st.SM[i] = fc; }
      const pet = hargreaves(tx, tn, net.lat[i], doy) * (p.PETM || 1);
      const et = Math.min(st.SM[i], pet * Math.min(1, st.SM[i] / (p.LP * fc)));
      st.SM[i] -= et; bal.ET[i] += et;
      // upper and lower zones
      st.UZ[i] += recharge;
      const perc = Math.min(p.PERC, st.UZ[i]);
      st.UZ[i] -= perc; st.LZ[i] += perc;
      const q0 = p.K0 * Math.max(0, st.UZ[i] - p.UZL);
      const q1 = p.K1 * (st.UZ[i] - q0);
      st.UZ[i] -= q0 + q1;
      const q2 = p.K2 * st.LZ[i];
      st.LZ[i] -= q2;
      const pump = Math.min(st.LZ[i], sc.pumpMM);                  // groundwater abstraction (mm/day)
      st.LZ[i] -= pump; bal.pump[i] += pump;
      const runoffMM = q0 + q1 + q2;
      bal.qLocal[i] += runoffMM;
      qLocal[i] = runoffMM * net.area[i] * 1000;                   // mm over km2 -> m3
      if (out) { out.runoff[i] = runoffMM; out.smFrac[i] = st.SM[i] / fc; out.gw[i] = st.LZ[i]; if (out.snow) out.snow[i] = st.snow[i]; }
    }
    // routing, upstream first
    const inflow = new Float64Array(n);
    for (let k = 0; k < n; k++) {
      const i = net.order[k];
      const I = inflow[i] + qLocal[i];                             // m3 arriving today
      bal.inflowUp[i] += inflow[i];
      // linear-reservoir reach, exact over one day with constant inflow rate I (m3/day)
      const K = Math.max(0.05, net.reachK[i]), e = Math.exp(-1 / K);
      const S0 = st.chan[i], S1 = S0 * e + I * K * (1 - e);
      let O = S0 + I - S1;                                         // m3 leaving the reach today
      st.chan[i] = S1;
      // reservoir at the basin outlet
      const cap = net.resCap[i];
      if (cap > 0) {
        const R = st.res[i] + O;
        const target = ruleTarget(doy, sc) * cap;
        const envMin = sc.envMinFrac * O;
        let release = Math.max(envMin, (R - target) / 10);          // move a tenth of the gap per day
        release = Math.min(release, R);
        let Rn = R - release;
        if (Rn > cap) { release += Rn - cap; Rn = cap; }           // spill
        st.res[i] = Rn; O = release;
        if (out) out.resFrac[i] = Rn / cap;
      } else if (out) out.resFrac[i] = -1;
      st.outflow[i] = O; bal.out[i] += O;
      const d = net.down[i];
      if (d >= 0) inflow[d] += O;
      if (out) out.q[i] = O / DAY;
    }
  }

  /* Run a whole year. forcing: {days, rain: Float32Array(days*n) mm, tmax, tmin} (row = day).
   * Returns daily series: q (m3/s), runoff (mm), smFrac, gw (mm), resFrac, snow (mm) per basin and day. */
  function runYear(m, forcing, firstDoy) {
    const n = m.net.n, D = forcing.days;
    const shift = Math.round(m.sc.rainShiftDays || 0);
    const res = { days: D, q: new Float32Array(D * n), runoff: new Float32Array(D * n), smFrac: new Float32Array(D * n),
                  gw: new Float32Array(D * n), resFrac: new Float32Array(D * n), snow: new Float32Array(D * n) };
    const out = { q: null, runoff: null, smFrac: null, gw: null, resFrac: null, snow: null };
    const dry = new Float32Array(n);
    for (let d = 0; d < D; d++) {
      // Monsoon onset shift (positive = later): every day's rain moves `shift` days. Days with nothing shifted
      // into them are dry, and rain shifted past the year's end is dropped, so no rain is ever invented.
      const src = d - shift;
      const r = (src < 0 || src >= D) ? dry : forcing.rain.subarray(src * n, src * n + n);
      for (const k of Object.keys(out)) out[k] = res[k].subarray(d * n, d * n + n);
      step(m, r, forcing.tmax.subarray(d * n, d * n + n), forcing.tmin.subarray(d * n, d * n + n), (firstDoy || 1) + d, out);
    }
    return res;
  }

  /* Run a warmup year (updates model state in-place without storing output arrays). */
  function warmupYear(m, forcing, firstDoy) {
    const n = m.net.n, D = forcing.days;
    const shift = Math.round(m.sc.rainShiftDays || 0);
    const dry = new Float32Array(n);
    for (let d = 0; d < D; d++) {
      const src = d - shift;
      const r = (src < 0 || src >= D) ? dry : forcing.rain.subarray(src * n, src * n + n);
      step(m, r, forcing.tmax.subarray(d * n, d * n + n), forcing.tmin.subarray(d * n, d * n + n), (firstDoy || 1) + d, null);
    }
  }

  const api = { deriveParams, hargreaves, extraterrestrialMM, ruleTarget, createModel, step, runYear, warmupYear, landStore, LITH, DAY };
  if (typeof module !== 'undefined' && module.exports) module.exports = api;
  else root.IWS = api;
})(typeof self !== 'undefined' ? self : this);
