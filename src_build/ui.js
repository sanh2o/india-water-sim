/* IndiaWaterSim UI controller: canvas map, Web Worker runner, SVG hydrograph, what-if levers. */
(function () {
  'use strict';

  const DATA = window.IWS_DATA;
  if (!DATA) {
    document.getElementById('networkBadge').textContent = 'Missing india_water_data.js';
    return;
  }

  const N = DATA.net.n;
  const META = DATA.meta;
  const BASINS = DATA.basins;
  const POLYS = DATA.polys;
  const RIVERS = DATA.rivers;
  const INDIA = DATA.india || [];
  const STATES = DATA.states || [];

  const netTyped = {
    n: N,
    down: Int32Array.from(DATA.net.down),
    order: Int32Array.from(DATA.net.order),
    area: Float32Array.from(DATA.net.area),
    totalArea: Float32Array.from(DATA.net.totalArea),
    lat: Float32Array.from(DATA.net.lat),
    lon: Float32Array.from(DATA.net.lon),
    reachK: Float32Array.from(DATA.net.reachK),
    resCap: Float64Array.from(DATA.net.resCap),
    obsIdx: Int32Array.from(DATA.net.obsIdx),
    attrs: DATA.net.attrs,
  };

  // Precompute lon/lat bboxes for fast polygon hit-testing
  const BBOX = POLYS.map(rings => {
    let minx = 180, maxx = -180, miny = 90, maxy = -90;
    for (const r of rings) for (const pt of r) {
      if (pt[0] < minx) minx = pt[0]; if (pt[0] > maxx) maxx = pt[0];
      if (pt[1] < miny) miny = pt[1]; if (pt[1] > maxy) maxy = pt[1];
    }
    return [minx, miny, maxx, maxy];
  });

  // Layers
  const LAYERS = [
    { id: 'q', label: 'Discharge', title: 'Outlet Discharge (m³/s, log)', ticks: ['0', '10', '200', '2k', '20k+'],
      grad: 'linear-gradient(90deg, #ede9df, #b9d7dc, #4c96ab, #1c5f86, #0e2e52)' },
    { id: 'rain', label: 'Rainfall', title: 'Daily Basin Rain (mm/d)', ticks: ['0', '5', '15', '40', '80+'],
      grad: 'linear-gradient(90deg, #f0ece3, #b5d8c8, #3d988c, #1f5c7e, #242f68)' },
    { id: 'sm', label: 'Soil Moisture', title: 'Soil Moisture (% of FC)', ticks: ['0%', '25%', '50%', '75%', '100%'],
      grad: 'linear-gradient(90deg, #c97f50, #dfbe78, #b9c98c, #4f8c66, #1f5a55)' },
    { id: 'gw', label: 'Groundwater', title: 'Lower-Zone Storage (mm)', ticks: ['0', '40', '100', '200', '350+'],
      grad: 'linear-gradient(90deg, #eee5d4, #c5d1c0, #6f9cb1, #2e678c, #163656)' },
    { id: 'res', label: 'Reservoir Fill', title: 'Sub-basin Reservoir Fill (%)', ticks: ['0%', '25%', '50%', '75%', '100%'],
      grad: 'linear-gradient(90deg, #b84d33, #d89b45, #d9d08e, #549691, #194d6f)' },
    { id: 'snow', label: 'Snowpack', title: 'Snow Water Equivalent (mm)', ticks: ['0', '20', '100', '300', '600+'],
      grad: 'linear-gradient(90deg, #ede9df, #cbdbe6, #8cb4d1, #4a7dab, #1d3c66)' },
  ];

  // App state
  const state = {
    year: 2019,
    day: 219, // ~Aug 8 peak 2019 floods
    layer: 'q',
    selected: pickDefaultBasin(),
    hovered: -1,
    playing: false,
    speed: 4,
    scenario: { rainMult: 1, rainShiftDays: 0, urban: 0, damHold: 0, pumpMM: 0, useCalibrated: true },
    forcing: null,       // current year decoded
    warmup: null,        // prior year decoded
    obs: null,           // { days, nG, data: Float32Array } | null
    sim: null,           // current scenario result
    base: null,          // baseline result (unmodified levers, same cal toggle)
    rainCache: new Map(),
    obsCache: new Map(),
    reqSeq: 0,
    view: { lon0: 82.0, lat0: 22.8, zoom: 1.0 },
    dragging: false,
    dragStart: null,
  };

  function pickDefaultBasin() {
    // Prefer a well-calibrated Krishna or Godavari gauge, else largest basin
    let best = 0, bestScore = -1;
    for (let i = 0; i < N; i++) {
      const b = BASINS[i];
      if (b.src === 'c' && b.kgeCalVal != null && b.kgeCalVal > 0.35) {
        const sc = (b.macro === 'Krishna' || b.macro === 'Godavari' ? 10 : 1) * (b.kgeCalVal + 0.5) * Math.log10(netTyped.totalArea[i] + 10);
        if (sc > bestScore) { bestScore = sc; best = i; }
      }
    }
    return best;
  }

  // DOM refs
  const $ = id => document.getElementById(id);
  const canvas = $('mapCanvas');
  const ctx = canvas.getContext('2d');
  const tooltip = $('tooltip');
  const loadingBar = $('loadingBar');

  // Web Worker with main-thread fallback
  let worker = null;
  try {
    worker = new Worker('worker.js');
    worker.onmessage = onWorkerMsg;
    worker.onerror = () => { worker = null; };
  } catch (e) {
    worker = null;
  }

  function isBaselineScenario(sc) {
    return Math.abs(sc.rainMult - 1) < 1e-6 &&
      Math.round(sc.rainShiftDays) === 0 &&
      Math.abs(sc.urban) < 1e-6 &&
      Math.abs(sc.damHold) < 1e-6 &&
      Math.abs(sc.pumpMM) < 1e-6;
  }

  function decodeRainBin(buf) {
    const dv = new DataView(buf);
    const magic = dv.getUint16(0, true);
    const year = dv.getUint16(2, true);
    const days = dv.getUint16(4, true);
    const n = dv.getUint16(6, true);
    if (magic !== 0x4957 || n !== N) throw new Error('Invalid rain pack header');
    const len = days * n;
    let off = 8;
    const rain = new Float32Array(len);
    const tmax = new Float32Array(len);
    const tmin = new Float32Array(len);
    for (let i = 0; i < len; i++, off += 2) rain[i] = dv.getUint16(off, true) * 0.1;
    for (let i = 0; i < len; i++, off += 2) tmax[i] = dv.getInt16(off, true) * 0.1;
    for (let i = 0; i < len; i++, off += 2) tmin[i] = dv.getInt16(off, true) * 0.1;
    return { year, days, n, rain, tmax, tmin };
  }

  function decodeObsBin(buf) {
    const dv = new DataView(buf);
    const magic = dv.getUint16(0, true);
    const year = dv.getUint16(2, true);
    const days = dv.getUint16(4, true);
    const nG = dv.getUint16(6, true);
    if (magic !== 0x4F42) throw new Error('Invalid obs pack header');
    const data = new Float32Array(days * nG);
    for (let i = 0; i < data.length; i++) data[i] = dv.getFloat32(8 + i * 4, true);
    return { year, days, nG, data };
  }

  async function fetchRain(year) {
    if (year < META.rainYears[0] || year > META.rainYears[1]) return null;
    if (state.rainCache.has(year)) return state.rainCache.get(year);
    const resp = await fetch(`rain/${year}.bin`);
    if (!resp.ok) return null;
    const obj = decodeRainBin(await resp.arrayBuffer());
    state.rainCache.set(year, obj);
    return obj;
  }

  async function fetchObs(year) {
    if (year < META.obsYears[0] || year > META.obsYears[1]) return null;
    if (state.obsCache.has(year)) return state.obsCache.get(year);
    const resp = await fetch(`obs/${year}.bin`);
    if (!resp.ok) return null;
    const obj = decodeObsBin(await resp.arrayBuffer());
    state.obsCache.set(year, obj);
    return obj;
  }

  function computeNational(res, forcing) {
    const D = res.days;
    const natOut = new Float32Array(D), natSM = new Float32Array(D),
          natRes = new Float32Array(D), natSnow = new Float32Array(D), natRain = new Float32Array(D);
    let totA = 0, totC = 0;
    for (let i = 0; i < N; i++) { totA += netTyped.area[i]; totC += netTyped.resCap[i]; }
    for (let d = 0; d < D; d++) {
      const off = d * N;
      let q = 0, sm = 0, rv = 0, sn = 0, rr = 0;
      for (let i = 0; i < N; i++) {
        if (netTyped.down[i] < 0) q += res.q[off + i];
        sm += res.smFrac[off + i] * netTyped.area[i];
        if (netTyped.resCap[i] > 0 && res.resFrac[off + i] >= 0) rv += res.resFrac[off + i] * netTyped.resCap[i];
        sn += res.snow[off + i] * netTyped.area[i];
        rr += forcing.rain[off + i] * netTyped.area[i];
      }
      natOut[d] = q; natSM[d] = totA ? sm / totA : 0; natRes[d] = totC ? rv / totC : 0;
      natSnow[d] = totA ? sn / totA : 0; natRain[d] = totA ? rr / totA : 0;
    }
    return Object.assign(res, { natOut, natSM, natRes, natSnow, natRain });
  }

  function runSim(kind, scOverride) {
    if (!state.forcing) return;
    const reqId = ++state.reqSeq;
    const sc = Object.assign({}, scOverride || state.scenario);
    if (worker) {
      // Copy typed arrays so cached forcing isn't neutered
      const fCopy = {
        days: state.forcing.days,
        rain: state.forcing.rain.slice(),
        tmax: state.forcing.tmax.slice(),
        tmin: state.forcing.tmin.slice(),
      };
      const wCopy = state.warmup ? {
        days: state.warmup.days,
        rain: state.warmup.rain.slice(),
        tmax: state.warmup.tmax.slice(),
        tmin: state.warmup.tmin.slice(),
      } : null;
      worker.postMessage({
        type: 'run', reqId, kind, net: {
          n: N, down: DATA.net.down, order: DATA.net.order, area: DATA.net.area,
          lat: DATA.net.lat, reachK: DATA.net.reachK, resCap: DATA.net.resCap, attrs: DATA.net.attrs,
        }, forcing: fCopy, warmup: wCopy, scenario: sc,
      }, [fCopy.rain.buffer, fCopy.tmax.buffer, fCopy.tmin.buffer,
          ...(wCopy ? [wCopy.rain.buffer, wCopy.tmax.buffer, wCopy.tmin.buffer] : [])]);
    } else {
      const t0 = performance.now();
      const model = window.IWS.createModel(netTyped, sc);
      if (state.warmup) window.IWS.warmupYear(model, state.warmup, 1);
      const res = computeNational(window.IWS.runYear(model, state.forcing, 1), state.forcing);
      res.ms = Math.round(performance.now() - t0);
      applySimResult(kind, res);
    }
  }

  function onWorkerMsg(e) {
    const msg = e.data;
    if (!msg) return;
    if (msg.type === 'error') {
      loadingBar.style.display = 'none';
      console.error('Worker error:', msg.message);
      return;
    }
    if (msg.type === 'result') {
      applySimResult(msg.kind, msg);
    }
  }

  function applySimResult(kind, res) {
    if (kind === 'base') {
      state.base = res;
      if (isBaselineScenario(state.scenario)) state.sim = res;
    } else {
      state.sim = res;
      if (isBaselineScenario(state.scenario)) state.base = res;
    }
    loadingBar.style.display = 'none';
    $('runStat').textContent = `HBV ${res.ms} ms · ${res.days}d`;
    const scrub = $('dayScrub');
    scrub.max = String(res.days - 1);
    if (state.day >= res.days) state.day = res.days - 1;
    scrub.value = String(state.day);
    renderAll();
  }

  async function loadYear(year, preferredDay) {
    state.year = year;
    $('yearSel').value = String(year);
    updatePresetButtons();
    loadingBar.style.display = 'block';
    try {
      const [f, w, o] = await Promise.all([
        fetchRain(year),
        fetchRain(year - 1),
        fetchObs(year),
      ]);
      state.forcing = f;
      state.warmup = w;
      state.obs = o;
      if (preferredDay != null) state.day = Math.min(preferredDay, f.days - 1);
      const baseSc = { rainMult: 1, rainShiftDays: 0, urban: 0, damHold: 0, pumpMM: 0, useCalibrated: state.scenario.useCalibrated };
      runSim('base', baseSc);
      if (!isBaselineScenario(state.scenario)) runSim('scenario', state.scenario);
    } catch (err) {
      loadingBar.style.display = 'none';
      $('networkBadge').textContent = 'Error loading year ' + year + ': ' + err.message;
      console.error(err);
    }
  }

  // Color scales (RGB interpolation)
  function lerpColor(stops, t) {
    t = Math.max(0, Math.min(1, t));
    const s = t * (stops.length - 1);
    const i = Math.min(stops.length - 2, Math.floor(s));
    const f = s - i;
    const a = stops[i], b = stops[i + 1];
    return `rgb(${Math.round(a[0] + (b[0] - a[0]) * f)},${Math.round(a[1] + (b[1] - a[1]) * f)},${Math.round(a[2] + (b[2] - a[2]) * f)})`;
  }
  const STOPS = {
    q: [[237,233,223],[185,215,220],[76,150,171],[28,95,134],[14,46,82]],
    rain: [[240,236,227],[181,216,200],[61,152,140],[31,92,126],[36,47,104]],
    sm: [[201,127,80],[223,190,120],[185,201,140],[79,140,102],[31,90,85]],
    gw: [[238,229,212],[197,209,192],[111,156,177],[46,103,140],[22,54,86]],
    res: [[184,77,51],[216,155,69],[217,208,142],[84,150,145],[25,77,111]],
    snow: [[237,233,223],[203,219,230],[140,180,209],[74,125,171],[29,60,102]],
  };

  function valueForBasin(i, d) {
    if (!state.sim || !state.forcing) return null;
    const k = d * N + i;
    switch (state.layer) {
      case 'q': return state.sim.q[k];
      case 'rain': return state.forcing.rain[k] * state.scenario.rainMult;
      case 'sm': return state.sim.smFrac[k];
      case 'gw': return state.sim.gw[k];
      case 'res': return netTyped.resCap[i] > 0 ? state.sim.resFrac[k] : null;
      case 'snow': return state.sim.snow[k];
    }
    return null;
  }

  function colorForBasin(i, d) {
    const v = valueForBasin(i, d);
    if (v == null || !isFinite(v)) return '#e6e1d6';
    switch (state.layer) {
      case 'q': return lerpColor(STOPS.q, Math.log10(1 + Math.max(0, v)) / 4.35);
      case 'rain': return lerpColor(STOPS.rain, Math.pow(Math.min(1, v / 90), 0.72));
      case 'sm': return lerpColor(STOPS.sm, v);
      case 'gw': return lerpColor(STOPS.gw, Math.min(1, v / 350));
      case 'res': return v < 0 ? '#e6e1d6' : lerpColor(STOPS.res, v);
      case 'snow': return v < 0.5 ? '#ede9df' : lerpColor(STOPS.snow, Math.pow(Math.min(1, v / 600), 0.55));
    }
    return '#e6e1d6';
  }

  // Projection (equirectangular centered on India with cos(lat0))
  const COS_LAT = Math.cos(22.5 * Math.PI / 180);
  function getProj() {
    const rect = canvas.getBoundingClientRect();
    const w = rect.width || 800, h = rect.height || 600;
    const baseScale = Math.min(w / 26.5, h / 31.5) * state.view.zoom;
    return {
      w, h, scale: baseScale,
      toXY(lon, lat) {
        return [
          w * 0.5 + (lon - state.view.lon0) * baseScale * COS_LAT,
          h * 0.5 - (lat - state.view.lat0) * baseScale,
        ];
      },
      toLL(x, y) {
        return [
          state.view.lon0 + (x - w * 0.5) / (baseScale * COS_LAT),
          state.view.lat0 - (y - h * 0.5) / baseScale,
        ];
      },
    };
  }

  function resizeCanvas() {
    const rect = canvas.parentElement.getBoundingClientRect();
    const dpr = window.devicePixelRatio || 1;
    canvas.width = Math.max(1, Math.floor(rect.width * dpr));
    canvas.height = Math.max(1, Math.floor(rect.height * dpr));
    canvas.style.width = rect.width + 'px';
    canvas.style.height = rect.height + 'px';
    ctx.setTransform(dpr, 0, 0, dpr, 0, 0);
    drawMap();
  }

  function drawMap() {
    const proj = getProj();
    ctx.clearRect(0, 0, proj.w, proj.h);

    // Subtle ocean paper background + lat/lon graticule
    ctx.fillStyle = '#dfe5e7';
    ctx.fillRect(0, 0, proj.w, proj.h);
    ctx.strokeStyle = 'rgba(27, 36, 44, 0.06)';
    ctx.lineWidth = 1;
    ctx.beginPath();
    for (let lo = 65; lo <= 100; lo += 5) {
      const [x, y0] = proj.toXY(lo, 6), [, y1] = proj.toXY(lo, 38);
      ctx.moveTo(x, y0); ctx.lineTo(x, y1);
    }
    for (let la = 10; la <= 35; la += 5) {
      const [x0, y] = proj.toXY(66, la), [x1] = proj.toXY(99, la);
      ctx.moveTo(x0, y); ctx.lineTo(x1, y);
    }
    ctx.stroke();

    // India land silhouette
    ctx.fillStyle = '#f2eee5';
    ctx.strokeStyle = '#9aa09f';
    ctx.lineWidth = 1.0;
    for (const ring of INDIA) {
      ctx.beginPath();
      for (let k = 0; k < ring.length; k++) {
        const [x, y] = proj.toXY(ring[k][0], ring[k][1]);
        if (k === 0) ctx.moveTo(x, y); else ctx.lineTo(x, y);
      }
      ctx.closePath(); ctx.fill(); ctx.stroke();
    }

    // Sub-basin choropleth
    const d = state.day;
    for (let i = 0; i < N; i++) {
      const rings = POLYS[i];
      if (!rings || !rings.length) continue;
      ctx.fillStyle = colorForBasin(i, d);
      ctx.beginPath();
      for (const ring of rings) {
        for (let k = 0; k < ring.length; k++) {
          const [x, y] = proj.toXY(ring[k][0], ring[k][1]);
          if (k === 0) ctx.moveTo(x, y); else ctx.lineTo(x, y);
        }
        ctx.closePath();
      }
      ctx.fill();
      ctx.strokeStyle = BASINS[i].src === 'c' ? 'rgba(27,36,44,0.22)' : 'rgba(92,82,68,0.18)';
      ctx.lineWidth = BASINS[i].src === 'c' ? 0.55 : 0.45;
      ctx.stroke();
    }

    // Subtle state boundaries
    if (STATES.length) {
      ctx.strokeStyle = 'rgba(27,36,44,0.16)';
      ctx.lineWidth = 0.7;
      ctx.setLineDash([3, 3]);
      ctx.beginPath();
      for (const ring of STATES) {
        for (let k = 0; k < ring.length; k++) {
          const [x, y] = proj.toXY(ring[k][0], ring[k][1]);
          if (k === 0) ctx.moveTo(x, y); else ctx.lineTo(x, y);
        }
      }
      ctx.stroke();
      ctx.setLineDash([]);
    }

    // Rivers scaled by live discharge Q^0.4
    if (state.sim) {
      const qOff = d * N;
      ctx.lineCap = 'round';
      ctx.lineJoin = 'round';
      for (const r of RIVERS) {
        const q = Math.max(0, state.sim.q[qOff + r.b]);
        if (q < 8 && r.u < 20000) continue;
        const w = Math.max(0.55, Math.min(5.2, 0.28 * Math.pow(q, 0.34)));
        ctx.strokeStyle = q > 1500 ? 'rgba(13, 56, 99, 0.88)' : 'rgba(30, 102, 138, 0.68)';
        ctx.lineWidth = w;
        ctx.beginPath();
        const c = r.c;
        for (let k = 0; k < c.length; k++) {
          const [x, y] = proj.toXY(c[k][0], c[k][1]);
          if (k === 0) ctx.moveTo(x, y); else ctx.lineTo(x, y);
        }
        ctx.stroke();
      }
    }

    // Reservoir rings on large dams (> 1 km3)
    for (let i = 0; i < N; i++) {
      if (netTyped.resCap[i] < 1e9) continue;
      const [x, y] = proj.toXY(netTyped.lon[i], netTyped.lat[i]);
      const rad = Math.max(2.6, Math.min(6.2, 1.8 + Math.pow(netTyped.resCap[i] / 1e9, 0.35)));
      const fill = state.sim ? Math.max(0, Math.min(1, state.sim.resFrac[d * N + i])) : 0.5;
      ctx.fillStyle = fill < 0.25 ? '#b84d33' : fill > 0.9 ? '#1a6b6d' : '#f4e8c4';
      ctx.strokeStyle = '#1b242c';
      ctx.lineWidth = 0.8;
      ctx.beginPath(); ctx.arc(x, y, rad, 0, Math.PI * 2); ctx.fill(); ctx.stroke();
    }

    // Hover & Selected highlights
    for (const idx of [state.hovered, state.selected]) {
      if (idx < 0 || idx >= N) continue;
      const rings = POLYS[idx];
      if (!rings || !rings.length) continue;
      ctx.beginPath();
      for (const ring of rings) {
        for (let k = 0; k < ring.length; k++) {
          const [x, y] = proj.toXY(ring[k][0], ring[k][1]);
          if (k === 0) ctx.moveTo(x, y); else ctx.lineTo(x, y);
        }
        ctx.closePath();
      }
      ctx.strokeStyle = idx === state.selected ? '#b84d33' : '#1b242c';
      ctx.lineWidth = idx === state.selected ? 2.2 : 1.5;
      ctx.stroke();
    }
  }

  function pointInRing(x, y, ring) {
    let inside = false;
    for (let i = 0, j = ring.length - 1; i < ring.length; j = i++) {
      const xi = ring[i][0], yi = ring[i][1];
      const xj = ring[j][0], yj = ring[j][1];
      const inter = ((yi > y) !== (yj > y)) && (x < (xj - xi) * (y - yi) / ((yj - yi) || 1e-12) + xi);
      if (inter) inside = !inside;
    }
    return inside;
  }

  function hitTest(lon, lat) {
    // Check smaller basins first so nested catchments pick accurately
    let best = -1, bestArea = 1e12;
    for (let i = 0; i < N; i++) {
      const bb = BBOX[i];
      if (lon < bb[0] || lon > bb[2] || lat < bb[1] || lat > bb[3]) continue;
      for (const ring of POLYS[i]) {
        if (pointInRing(lon, lat, ring)) {
          if (netTyped.area[i] < bestArea) { bestArea = netTyped.area[i]; best = i; }
          break;
        }
      }
    }
    return best;
  }

  function fmtQ(q) {
    if (q == null || !isFinite(q)) return '—';
    if (q >= 10000) return (q / 1000).toFixed(1) + 'k';
    if (q >= 1000) return Math.round(q).toLocaleString();
    if (q >= 10) return q.toFixed(0);
    return q.toFixed(1);
  }

  function dateStr(year, doy0) {
    const dt = new Date(Date.UTC(year, 0, 1 + doy0));
    return dt.toISOString().slice(0, 10);
  }

  function renderKPIs() {
    $('dateReadout').textContent = dateStr(state.year, state.day);
    if (!state.sim) return;
    const d = state.day;
    $('kpiOut').textContent = fmtQ(state.sim.natOut[d]) + ' m³/s';
    $('kpiSM').textContent = (state.sim.natSM[d] * 100).toFixed(1) + '%';
    $('kpiRes').textContent = (state.sim.natRes[d] * 100).toFixed(1) + '%';
    $('kpiSnow').textContent = state.sim.natSnow[d].toFixed(1) + ' mm';
    const cs = META.calSummary || {};
    const kgeEl = $('kpiKGE');
    kgeEl.textContent = state.scenario.useCalibrated
      ? (cs.median_cal_val_kge != null ? cs.median_cal_val_kge.toFixed(2) : '—')
      : (cs.median_raw_val_kge != null ? cs.median_raw_val_kge.toFixed(2) : '—');
    const allVal = cs.median_cal_val_kge != null ? cs.median_cal_val_kge.toFixed(3) : '—';
    const unregVal = cs.median_unreg_val_kge != null ? cs.median_unreg_val_kge.toFixed(3) : '—';
    const regVal = cs.median_reg_val_kge != null ? cs.median_reg_val_kge.toFixed(3) : '—';
    kgeEl.title = `All gauges: ${allVal} · Unregulated: ${unregVal} · Regulated: ${regVal}`;
  }

  function skillClass(kge) {
    if (kge == null) return '';
    if (kge >= 0.5) return 'good';
    if (kge >= 0.15) return 'warn';
    return 'bad';
  }

  function renderBasinPanel() {
    const i = state.selected;
    if (i < 0 || i >= N) return;
    const b = BASINS[i];
    const a = netTyped.attrs[i];
    const d = state.day;
    $('bName').textContent = b.name;
    const tag = $('bTag');
    tag.textContent = b.src === 'c' ? `CAMELS-IND ${b.id}` : 'DEM Prior';
    tag.className = 'src-tag ' + (b.src === 'c' ? 'camels' : 'dem');
    const upStr = netTyped.totalArea[i] > netTyped.area[i] * 1.05
      ? ` · upstream ${Math.round(netTyped.totalArea[i]).toLocaleString()} km²` : '';
    $('bSub').textContent = `${b.macro} · ${b.river} · inc ${Math.round(netTyped.area[i]).toLocaleString()} km²${upStr}`;

    if (state.sim && state.forcing) {
      const k = d * N + i;
      $('mQ').textContent = fmtQ(state.sim.q[k]) + ' m³/s';
      $('mRain').textContent = (state.forcing.rain[k] * state.scenario.rainMult).toFixed(1) + ' mm';
      $('mSM').textContent = (state.sim.smFrac[k] * 100).toFixed(0) + '%';
      $('mGW').textContent = state.sim.gw[k].toFixed(0) + ' mm';
      $('mRes').textContent = netTyped.resCap[i] > 0 ? (state.sim.resFrac[k] * 100).toFixed(0) + '%' : 'n/a';
      $('mSnow').textContent = state.sim.snow[k].toFixed(1) + ' mm';
    }

    const srow = $('skillRow');
    srow.innerHTML = '';
    if (b.src === 'c') {
      const kge = state.scenario.useCalibrated ? b.kgeCalVal : b.kgeRawVal;
      const pills = [];
      if (kge != null) pills.push(`<span class="skill-pill ${skillClass(kge)}">Val KGE ${kge.toFixed(2)}</span>`);
      if (state.scenario.useCalibrated && b.nseCalVal != null) pills.push(`<span class="skill-pill ${skillClass(b.nseCalVal)}">NSE ${b.nseCalVal.toFixed(2)}</span>`);
      if (state.scenario.useCalibrated && b.biasCalVal != null) pills.push(`<span class="skill-pill">Bias ${b.biasCalVal > 0 ? '+' : ''}${b.biasCalVal.toFixed(0)}%</span>`);
      pills.push(`<span class="skill-pill">${b.isCal ? 'Calibrated' : 'Prior'}</span>`);
      srow.innerHTML = pills.join('');
    } else {
      srow.innerHTML = `<span class="skill-pill">Ungauged (Copernicus DEM + regional priors)</span>`;
    }

    const dn = netTyped.down[i];
    $('attrRoute').textContent = dn >= 0 ? `→ ${BASINS[dn].name}` : '→ Basin Outlet';
    const items = [
      ['Elevation', `${Math.round(a.elev)} m`],
      ['Slope', `${Number(a.slope).toFixed(1)}°`],
      ['Lapse dT', `${b.lapse > 0 ? '+' : ''}${Number(b.lapse).toFixed(1)} °C`],
      ['Reach K', `${Number(netTyped.reachK[i]).toFixed(2)} d`],
      ['Reservoir', netTyped.resCap[i] > 0 ? `${(netTyped.resCap[i] / 1e9).toFixed(2)} km³` : 'none'],
      ['Sand / Clay', `${Math.round(a.sand)}% / ${Math.round(a.clay)}%`],
      ['Forest / Crop', `${Math.round(a.forest * 100)}% / ${Math.round(a.crop * 100)}%`],
      ['Urban', `${(a.urban * 100).toFixed(1)}%`],
    ];
    $('attrList').innerHTML = items.map(([k, v]) => `<div><span>${k}</span><span class="av">${v}</span></div>`).join('')
      + `<div style="grid-column:1/-1;"><span>Lithology</span><span class="av" style="text-align:right;max-width:210px;overflow:hidden;text-overflow:ellipsis;white-space:nowrap;">${a.lithLabel || 'unknown'}</span></div>`;

    drawHydrograph();
  }

  function drawHydrograph() {
    const svg = $('hydroSvg');
    const i = state.selected;
    if (!state.sim || !state.forcing || i < 0) { svg.innerHTML = ''; return; }
    const D = state.sim.days;
    const W = 360, H = 185, PL = 40, PR = 8, PT = 8, PB = 18;
    const pw = W - PL - PR, ph = H - PT - PB;

    const obsCol = netTyped.obsIdx[i];
    const hasObs = obsCol >= 0 && state.obs && state.obs.days === D;

    let maxQ = 1, maxR = 1, peakD = 0, peakQ = 0;
    const simArr = new Float32Array(D);
    const baseArr = state.base ? new Float32Array(D) : null;
    const obsArr = hasObs ? new Float32Array(D) : null;
    const rainArr = new Float32Array(D);
    for (let d = 0; d < D; d++) {
      const k = d * N + i;
      const q = state.sim.q[k];
      simArr[d] = q;
      if (q > peakQ) { peakQ = q; peakD = d; }
      if (q > maxQ) maxQ = q;
      if (baseArr) {
        const bq = state.base.q[k];
        baseArr[d] = bq;
        if (bq > maxQ) maxQ = bq;
      }
      if (hasObs) {
        const oq = state.obs.data[d * state.obs.nG + obsCol];
        obsArr[d] = oq;
        if (isFinite(oq) && oq > maxQ) maxQ = oq;
      }
      const r = state.forcing.rain[k] * state.scenario.rainMult;
      rainArr[d] = r;
      if (r > maxR) maxR = r;
    }
    maxQ *= 1.12;
    maxR = Math.max(25, maxR * 1.1);

    const sx = d => PL + (d / (D - 1)) * pw;
    const sy = q => PT + ph - (q / maxQ) * ph;
    const rHMax = 36;

    let out = [];
    // Monsoon shading JJAS
    out.push(`<rect x="${sx(151).toFixed(1)}" y="${PT}" width="${(sx(273) - sx(151)).toFixed(1)}" height="${ph}" fill="rgba(26,107,109,0.06)"/>`);
    // Horizontal grid lines
    for (let t = 0; t <= 3; t++) {
      const qv = (maxQ * t) / 3;
      const yy = sy(qv).toFixed(1);
      out.push(`<line x1="${PL}" y1="${yy}" x2="${W - PR}" y2="${yy}" stroke="#e5e0d5" stroke-width="0.8"/>`);
      out.push(`<text x="${PL - 4}" y="${(+yy + 3).toFixed(1)}" text-anchor="end" font-size="9" fill="#6c7781" font-family="ui-monospace,monospace">${fmtQ(qv)}</text>`);
    }
    // Rain bars (inverted from top)
    let rPath = '';
    for (let d = 0; d < D; d++) {
      if (rainArr[d] < 0.5) continue;
      const bh = Math.min(rHMax, (rainArr[d] / maxR) * rHMax);
      const x = sx(d).toFixed(1);
      rPath += `M${x},${PT}v${bh.toFixed(1)}`;
    }
    if (rPath) out.push(`<path d="${rPath}" stroke="rgba(36,95,143,0.42)" stroke-width="1.1"/>`);

    // Baseline dashed
    if (baseArr && !isBaselineScenario(state.scenario)) {
      let bp = '';
      for (let d = 0; d < D; d++) bp += (d === 0 ? 'M' : 'L') + sx(d).toFixed(1) + ',' + sy(baseArr[d]).toFixed(1);
      out.push(`<path d="${bp}" fill="none" stroke="#8a949d" stroke-width="1.2" stroke-dasharray="3,2"/>`);
    }
    // Observed CWC
    let obsCount = 0;
    if (obsArr) {
      let op = '', pen = false;
      for (let d = 0; d < D; d++) {
        const v = obsArr[d];
        if (!isFinite(v)) { pen = false; continue; }
        obsCount++;
        op += (pen ? 'L' : 'M') + sx(d).toFixed(1) + ',' + sy(v).toFixed(1);
        pen = true;
      }
      if (op) out.push(`<path d="${op}" fill="none" stroke="#b84d33" stroke-width="1.35" opacity="0.9"/>`);
    }
    // Simulated line
    let sp = '';
    for (let d = 0; d < D; d++) sp += (d === 0 ? 'M' : 'L') + sx(d).toFixed(1) + ',' + sy(simArr[d]).toFixed(1);
    out.push(`<path d="${sp}" fill="none" stroke="#1a6b6d" stroke-width="1.8"/>`);

    // Current day crosshair
    const cx = sx(state.day).toFixed(1);
    out.push(`<line x1="${cx}" y1="${PT}" x2="${cx}" y2="${PT + ph}" stroke="#1b242c" stroke-width="1" opacity="0.65"/>`);
    out.push(`<circle cx="${cx}" cy="${sy(simArr[state.day]).toFixed(1)}" r="3.2" fill="#1a6b6d" stroke="#fff" stroke-width="1"/>`);

    // X-axis month labels
    const mos = [[0,'Jan'],[59,'Mar'],[120,'May'],[181,'Jul'],[243,'Sep'],[304,'Nov']];
    for (const [md, ml] of mos) {
      out.push(`<text x="${sx(md).toFixed(1)}" y="${H - 4}" text-anchor="middle" font-size="9" fill="#6c7781">${ml}</text>`);
    }

    svg.innerHTML = out.join('');
    $('chartSubL').textContent = `Peak sim: ${fmtQ(peakQ)} m³/s (${dateStr(state.year, peakD).slice(5)})`;
    $('chartSubR').textContent = obsCount > 0 ? `CWC obs: ${obsCount}d in ${state.year}` : (BASINS[i].src === 'c' ? `No CWC obs in ${state.year}` : 'Ungauged DEM basin');
  }

  function renderAll() {
    drawMap();
    renderKPIs();
    renderBasinPanel();
  }

  function updateLegend() {
    const L = LAYERS.find(l => l.id === state.layer);
    if (!L) return;
    $('legendTitle').textContent = L.title;
    $('legendBar').style.background = L.grad;
    $('legendTicks').innerHTML = L.ticks.map(t => `<span>${t}</span>`).join('');
  }

  function updatePresetButtons() {
    document.querySelectorAll('#presets .pill').forEach(btn => {
      btn.classList.toggle('active', Number(btn.dataset.year) === state.year);
    });
  }

  function buildControls() {
    // Year selector
    const ys = $('yearSel');
    const bundledYears = [2023, 2019, 2018, 2015, 1972];
    for (const y of bundledYears) {
      const opt = document.createElement('option');
      opt.value = String(y); opt.textContent = String(y);
      ys.appendChild(opt);
    }
    ys.value = String(state.year);
    ys.addEventListener('change', () => loadYear(Number(ys.value)));

    // Preset pills
    const pbox = $('presets');
    for (const p of META.presets || []) {
      const btn = document.createElement('button');
      btn.className = 'pill';
      btn.dataset.year = String(p.year);
      btn.textContent = p.label;
      btn.title = p.desc;
      btn.addEventListener('click', () => {
        const pd = p.year === 2019 ? 219 : p.year === 2018 ? 227 : p.year === 2023 ? 190 : 210;
        loadYear(p.year, pd);
      });
      pbox.appendChild(btn);
    }

    // Layer buttons
    const lbox = $('layerBtns');
    for (const L of LAYERS) {
      const btn = document.createElement('button');
      btn.className = 'layer-btn' + (L.id === state.layer ? ' active' : '');
      btn.textContent = L.label;
      btn.addEventListener('click', () => {
        state.layer = L.id;
        lbox.querySelectorAll('.layer-btn').forEach(b => b.classList.remove('active'));
        btn.classList.add('active');
        updateLegend();
        drawMap();
      });
      lbox.appendChild(btn);
    }
    updateLegend();

    // Network badge
    $('networkBadge').innerHTML = `<strong>${N} sub-basins</strong> · ${META.nCamels} CAMELS-IND gauges + ${META.nDem} Copernicus DEM · ${(META.totalResKm3 || 0).toFixed(1)} km³ storage`;

    // Map interactions
    canvas.addEventListener('pointerdown', e => {
      state.dragging = true;
      state.dragStart = { x: e.clientX, y: e.clientY, lon0: state.view.lon0, lat0: state.view.lat0, moved: false };
    });
    window.addEventListener('pointermove', e => {
      if (state.dragging && state.dragStart) {
        const dx = e.clientX - state.dragStart.x, dy = e.clientY - state.dragStart.y;
        if (Math.hypot(dx, dy) > 4) state.dragStart.moved = true;
        const proj = getProj();
        state.view.lon0 = state.dragStart.lon0 - dx / (proj.scale * COS_LAT);
        state.view.lat0 = state.dragStart.lat0 + dy / proj.scale;
        drawMap();
        return;
      }
      if (e.target === canvas) {
        const rect = canvas.getBoundingClientRect();
        const [lon, lat] = getProj().toLL(e.clientX - rect.left, e.clientY - rect.top);
        const h = hitTest(lon, lat);
        if (h !== state.hovered) { state.hovered = h; drawMap(); }
        if (h >= 0) {
          const b = BASINS[h];
          const v = valueForBasin(h, state.day);
          let vStr = v == null ? 'n/a' : state.layer === 'q' ? `${fmtQ(v)} m³/s`
            : state.layer === 'sm' || state.layer === 'res' ? `${(v * 100).toFixed(1)}%` : `${v.toFixed(1)} mm`;
          tooltip.innerHTML = `<div class="tt-name">${b.name}</div><div class="tt-meta">${b.macro} · ${b.src === 'c' ? 'CAMELS-IND' : 'DEM prior'}</div><div class="tt-val">${state.layer.toUpperCase()}: ${vStr}</div>`;
          tooltip.style.display = 'block';
          tooltip.style.left = Math.min(rect.width - 210, e.clientX - rect.left + 14) + 'px';
          tooltip.style.top = Math.max(8, e.clientY - rect.top - 10) + 'px';
        } else {
          tooltip.style.display = 'none';
        }
      }
    });
    window.addEventListener('pointerup', e => {
      if (state.dragging && state.dragStart && !state.dragStart.moved && e.target === canvas) {
        const rect = canvas.getBoundingClientRect();
        const [lon, lat] = getProj().toLL(e.clientX - rect.left, e.clientY - rect.top);
        const h = hitTest(lon, lat);
        if (h >= 0) { state.selected = h; renderAll(); }
      }
      state.dragging = false;
      state.dragStart = null;
    });
    canvas.addEventListener('mouseleave', () => { tooltip.style.display = 'none'; state.hovered = -1; drawMap(); });
    canvas.addEventListener('wheel', e => {
      e.preventDefault();
      const f = e.deltaY < 0 ? 1.18 : 1 / 1.18;
      state.view.zoom = Math.max(0.75, Math.min(9, state.view.zoom * f));
      drawMap();
    }, { passive: false });

    $('zoomInBtn').addEventListener('click', () => { state.view.zoom = Math.min(9, state.view.zoom * 1.3); drawMap(); });
    $('zoomOutBtn').addEventListener('click', () => { state.view.zoom = Math.max(0.75, state.view.zoom / 1.3); drawMap(); });
    $('resetViewBtn').addEventListener('click', () => { state.view = { lon0: 82.0, lat0: 22.8, zoom: 1.0 }; drawMap(); });

    // Hydrograph click scrubs to day
    $('hydroSvg').addEventListener('click', e => {
      if (!state.sim) return;
      const rect = e.currentTarget.getBoundingClientRect();
      const xFrac = ((e.clientX - rect.left) / rect.width) * 360;
      const d = Math.round(((xFrac - 40) / (360 - 48)) * (state.sim.days - 1));
      state.day = Math.max(0, Math.min(state.sim.days - 1, d));
      $('dayScrub').value = String(state.day);
      renderAll();
    });

    // Playback
    let animTimer = null;
    function tick() {
      if (!state.playing || !state.sim) return;
      state.day = (state.day + state.speed) % state.sim.days;
      $('dayScrub').value = String(state.day);
      renderAll();
      animTimer = requestAnimationFrame(() => setTimeout(tick, 70));
    }
    $('playBtn').addEventListener('click', () => {
      state.playing = !state.playing;
      $('playBtn').textContent = state.playing ? '❚❚ Pause' : '▶ Play';
      if (state.playing) tick();
      else if (animTimer) cancelAnimationFrame(animTimer);
    });
    $('speedSel').addEventListener('change', e => { state.speed = Number(e.target.value); });
    $('dayScrub').addEventListener('input', e => { state.day = Number(e.target.value); renderAll(); });

    // What-if sliders (debounced)
    let scTimer = null;
    function scheduleScenario(recomputeBase) {
      $('scBadge').textContent = isBaselineScenario(state.scenario) ? 'Baseline' : 'Modified';
      $('scBadge').style.color = isBaselineScenario(state.scenario) ? 'var(--muted)' : 'var(--terracotta)';
      clearTimeout(scTimer);
      scTimer = setTimeout(() => {
        if (recomputeBase) {
          runSim('base', { rainMult: 1, rainShiftDays: 0, urban: 0, damHold: 0, pumpMM: 0, useCalibrated: state.scenario.useCalibrated });
        }
        runSim('scenario', state.scenario);
      }, 60);
    }
    $('calToggle').addEventListener('change', e => { state.scenario.useCalibrated = e.target.checked; scheduleScenario(true); });
    $('sRain').addEventListener('input', e => { state.scenario.rainMult = Number(e.target.value); $('vRain').textContent = state.scenario.rainMult.toFixed(2) + '×'; scheduleScenario(false); });
    $('sShift').addEventListener('input', e => { state.scenario.rainShiftDays = Number(e.target.value); $('vShift').textContent = (state.scenario.rainShiftDays > 0 ? '+' : '') + state.scenario.rainShiftDays + ' d'; scheduleScenario(false); });
    $('sUrban').addEventListener('input', e => { state.scenario.urban = Number(e.target.value); $('vUrban').textContent = '+' + Math.round(state.scenario.urban * 100) + '%'; scheduleScenario(false); });
    $('sDam').addEventListener('input', e => { state.scenario.damHold = Number(e.target.value); $('vDam').textContent = (state.scenario.damHold > 0 ? '+' : '') + state.scenario.damHold.toFixed(2); scheduleScenario(false); });
    $('sPump').addEventListener('input', e => { state.scenario.pumpMM = Number(e.target.value); $('vPump').textContent = state.scenario.pumpMM.toFixed(1) + ' mm/d'; scheduleScenario(false); });

    $('resetScBtn').addEventListener('click', () => {
      state.scenario.rainMult = 1; state.scenario.rainShiftDays = 0; state.scenario.urban = 0; state.scenario.damHold = 0; state.scenario.pumpMM = 0;
      $('sRain').value = '1'; $('vRain').textContent = '1.00×';
      $('sShift').value = '0'; $('vShift').textContent = '0 d';
      $('sUrban').value = '0'; $('vUrban').textContent = '+0%';
      $('sDam').value = '0'; $('vDam').textContent = '0.00';
      $('sPump').value = '0'; $('vPump').textContent = '0.0 mm/d';
      scheduleScenario(false);
    });
    $('jumpPeakBtn').addEventListener('click', () => {
      if (!state.sim || state.selected < 0) return;
      let pk = 0, pd = 0;
      for (let d = 0; d < state.sim.days; d++) {
        const q = state.sim.q[d * N + state.selected];
        if (q > pk) { pk = q; pd = d; }
      }
      state.day = pd; $('dayScrub').value = String(pd); renderAll();
    });

    // Modal
    $('aboutBtn').addEventListener('click', () => $('aboutModal').classList.add('open'));
    $('closeModalBtn').addEventListener('click', () => $('aboutModal').classList.remove('open'));
    $('aboutModal').addEventListener('click', e => { if (e.target.id === 'aboutModal') $('aboutModal').classList.remove('open'); });

    window.addEventListener('resize', resizeCanvas);
  }

  buildControls();
  resizeCanvas();
  loadYear(2019, 219);
})();
