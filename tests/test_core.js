/* Engine tests on a synthetic network. Run: node tests/test_core.js
 * Network: 0 -> 2, 1 -> 2, 2 -> 3 (outlet). Basin 2 has a reservoir. */
const assert = require('assert');
const E = require('../src_build/core.js');

function net(withRes, cap) {
  return {
    n: 4, down: Int32Array.from([2, 2, 3, -1]), order: Int32Array.from([0, 1, 2, 3]),
    area: Float32Array.from([1200, 800, 1500, 2000]), lat: Float32Array.from([18, 19, 17.5, 16.8]),
    reachK: Float32Array.from([0.3, 0.8, 1.5, 2.0]),
    resCap: Float32Array.from([0, 0, withRes ? (cap || 5e8) : 0, 0]),
    attrs: [{ lith: 2, clay: 35, sand: 30, forest: 0.3, slope: 4 }, { lith: 8, clay: 20, sand: 50, slope: 8 },
            { lith: 1, clay: 15, sand: 60, urban: 0.2, slope: 1 }, { lith: 6, karst: 0.4, clay: 25, slope: 2 }],
  };
}
function forcing(n, days, rainFn) {
  const f = { days, rain: new Float32Array(days * n), tmax: new Float32Array(days * n), tmin: new Float32Array(days * n) };
  for (let d = 0; d < days; d++) for (let i = 0; i < n; i++) {
    f.rain[d * n + i] = rainFn(d, i); f.tmax[d * n + i] = 32; f.tmin[d * n + i] = 22;
  }
  return f;
}
function monsoon(d, i) { return d >= 150 && d < 270 ? (d % 3 === 0 ? 40 + 10 * i : 4) : (d % 20 === 0 ? 2 : 0); }

let passed = 0;
function test(name, fn) { fn(); passed++; console.log('ok -', name); }

test('water balance closes for every basin and the whole network', () => {
  const N = net(true), m = E.createModel(N);
  const land0 = [...Array(N.n).keys()].map(i => E.landStore(m, i));
  const chan0 = m.st.chan.slice(), res0 = m.st.res.slice();
  E.runYear(m, forcing(N.n, 365, monsoon), 1);
  let localTotal = 0;
  for (let i = 0; i < N.n; i++) {
    const b = m.bal, dLand = E.landStore(m, i) - land0[i];
    const err = b.P[i] - b.ET[i] - b.pump[i] - b.qLocal[i] - dLand;     // mm
    assert(Math.abs(err) < 1e-6 * Math.max(1, b.P[i]), `basin ${i} land error ${err} mm`);
    localTotal += b.qLocal[i] * N.area[i] * 1000;
    const wErr = b.inflowUp[i] + b.qLocal[i] * N.area[i] * 1000 - b.out[i] - (m.st.chan[i] - chan0[i]) - (m.st.res[i] - res0[i]);
    assert(Math.abs(wErr) < 1e-6 * Math.max(1, b.out[i]), `basin ${i} channel/reservoir error ${wErr} m3`);
  }
  const outlet = m.bal.out[3];
  const dStore = [0, 1, 2, 3].reduce((s, i) => s + (m.st.chan[i] - chan0[i]) + (m.st.res[i] - res0[i]), 0);
  assert(Math.abs(localTotal - outlet - dStore) < 1e-6 * localTotal, 'network does not conserve volume');
});

test('no rain gives a smooth recession that only falls', () => {
  const N = net(false), m = E.createModel(N);
  E.runYear(m, forcing(N.n, 120, monsoon), 1);                      // wet up first
  const dry = E.runYear(m, forcing(N.n, 90, () => 0), 121);
  for (let d = 5; d < 90; d++) assert(dry.q[d * 4 + 3] <= dry.q[(d - 1) * 4 + 3] + 1e-9, `rose on dry day ${d}`);
  assert(dry.q[89 * 4 + 3] > 0, 'baseflow vanished in 90 days');
});

test('reservoir stays between empty and capacity, and spills only when full', () => {
  const N = net(true), m = E.createModel(N);
  const r = E.runYear(m, forcing(N.n, 365, (d, i) => (d >= 150 && d < 270 ? 120 : 0)), 1);   // extreme wet season
  for (let d = 0; d < 365; d++) { const f = r.resFrac[d * 4 + 2]; assert(f >= -1e-9 && f <= 1 + 1e-9, `fill ${f} on day ${d}`); }
  assert(Math.max(...Array.from({ length: 365 }, (_, d) => r.resFrac[d * 4 + 2])) > 0.99, 'never filled in an extreme monsoon');
});

test('a large reservoir lowers the flood peak downstream (a small one that fills just passes it)', () => {
  const f = forcing(4, 365, monsoon);
  const a = E.runYear(E.createModel(net(false)), f, 1), b = E.runYear(E.createModel(net(true, 5e9)), f, 1);
  const peak = r => Math.max(...Array.from({ length: 365 }, (_, d) => r.q[d * 4 + 3]));
  assert(peak(b) < peak(a), `peak with dam ${peak(b)} not below ${peak(a)}`);
});

test('scenario levers move results the expected way', () => {
  const f = forcing(4, 365, monsoon), q = r => r.q.reduce((s, v, k) => s + (k % 4 === 3 ? v : 0), 0);
  const base = q(E.runYear(E.createModel(net(false)), f, 1));
  assert(q(E.runYear(E.createModel(net(false), { rainMult: 1.2 }), f, 1)) > base, 'more rain did not raise flow');
  assert(q(E.runYear(E.createModel(net(false), { pumpMM: 1.5 }), f, 1)) < base, 'pumping did not lower flow');
  const urb = E.runYear(E.createModel(net(false), { urban: 0.5 }), f, 1), b0 = E.runYear(E.createModel(net(false)), f, 1);
  const pk = r => Math.max(...Array.from({ length: 365 }, (_, d) => r.q[d * 4 + 3]));
  assert(pk(urb) > pk(b0), 'urbanisation did not sharpen the peak');
});

test('onset shift moves rain later without inventing any', () => {
  const N = net(false), f = forcing(N.n, 365, monsoon);
  const m0 = E.createModel(N), m1 = E.createModel(N, { rainShiftDays: 20 });
  E.runYear(m0, f, 1); E.runYear(m1, f, 1);
  assert(m1.bal.P[3] <= m0.bal.P[3] + 1e-9, 'shift added rain');
});

test('Hargreaves PET is plausible for India', () => {
  const may = E.hargreaves(42, 27, 23, 140), dec = E.hargreaves(25, 10, 23, 350);
  assert(may > 5 && may < 9, `May PET ${may}`); assert(dec > 1.5 && dec < 4, `Dec PET ${dec}`);
});

test('calibrated multipliers scale parameters cleanly and toggle off', () => {
  const baseAttr = { lith: 2, clay: 35, sand: 30, forest: 0.3, slope: 4 };
  const calAttr = Object.assign({}, baseAttr, { cal: [1.5, 0.8, 0.9, 1.2, 0.5, 1.4] });
  const pRaw = E.deriveParams(calAttr, { useCalibrated: false });
  const pBase = E.deriveParams(baseAttr, {});
  const pCal = E.deriveParams(calAttr, { useCalibrated: true });
  assert(Math.abs(pRaw.FC - pBase.FC) < 1e-9, 'useCalibrated=false did not ignore cal');
  assert(Math.abs(pCal.FC - pBase.FC * 1.5) < 1e-6, 'FC multiplier mismatch');
  assert(Math.abs(pCal.K2 - pBase.K2 * 1.4) < 1e-6, 'K2 multiplier mismatch');
});

test('Himalayan snow accumulates below 0 C and melts above 0 C conserving mass', () => {
  const N = net(false), m = E.createModel(N);
  const land0 = [0, 1, 2, 3].map(i => E.landStore(m, i));
  const f = { days: 60, rain: new Float32Array(60 * 4), tmax: new Float32Array(60 * 4), tmin: new Float32Array(60 * 4) };
  for (let d = 0; d < 60; d++) for (let i = 0; i < 4; i++) {
    f.rain[d * 4 + i] = d < 30 ? 8 : 0;
    f.tmax[d * 4 + i] = d < 30 ? -2 : 8;
    f.tmin[d * 4 + i] = d < 30 ? -8 : 2;
  }
  const r = E.runYear(m, f, 1);
  assert(r.snow[29 * 4 + 0] > 100, `expected winter snowpack, got ${r.snow[29 * 4 + 0]}`);
  assert(r.snow[59 * 4 + 0] < r.snow[29 * 4 + 0], 'expected snowpack to melt in warm phase');
  const dLand = E.landStore(m, 0) - land0[0];
  const err = m.bal.P[0] - m.bal.ET[0] - m.bal.pump[0] - m.bal.qLocal[0] - dLand;
  assert(Math.abs(err) < 1e-6 * Math.max(1, m.bal.P[0]), `snow water balance error ${err}`);
});

console.log(`${passed} tests passed`);
