/* IndiaWaterSim Web Worker: runs core.js off the main thread with transferable buffers. */
importScripts('src_build/core.js');

self.onmessage = function (e) {
  const msg = e.data;
  if (!msg || msg.type !== 'run') return;
  try {
    const netRaw = msg.net;
    const net = {
      n: netRaw.n,
      down: netRaw.down instanceof Int32Array ? netRaw.down : Int32Array.from(netRaw.down),
      order: netRaw.order instanceof Int32Array ? netRaw.order : Int32Array.from(netRaw.order),
      area: netRaw.area instanceof Float32Array ? netRaw.area : Float32Array.from(netRaw.area),
      lat: netRaw.lat instanceof Float32Array ? netRaw.lat : Float32Array.from(netRaw.lat),
      reachK: netRaw.reachK instanceof Float32Array ? netRaw.reachK : Float32Array.from(netRaw.reachK),
      resCap: netRaw.resCap instanceof Float64Array ? netRaw.resCap : Float64Array.from(netRaw.resCap),
      attrs: netRaw.attrs,
    };

    const t0 = performance.now();
    const model = self.IWS.createModel(net, msg.scenario || {});
    if (msg.warmup) {
      self.IWS.warmupYear(model, msg.warmup, 1);
    }
    const res = self.IWS.runYear(model, msg.forcing, 1);
    const ms = performance.now() - t0;

    // Precompute daily national summaries for instant scrubber KPIs
    const D = res.days, n = net.n;
    const natOut = new Float32Array(D);
    const natSM = new Float32Array(D);
    const natRes = new Float32Array(D);
    const natSnow = new Float32Array(D);
    const natRain = new Float32Array(D);

    let totalArea = 0, totalCap = 0;
    for (let i = 0; i < n; i++) {
      totalArea += net.area[i];
      totalCap += net.resCap[i];
    }
    const rainArr = msg.forcing.rain;
    for (let d = 0; d < D; d++) {
      const off = d * n;
      let qOut = 0, smSum = 0, resSum = 0, snowSum = 0, rSum = 0;
      for (let i = 0; i < n; i++) {
        if (net.down[i] < 0) qOut += res.q[off + i];
        smSum += res.smFrac[off + i] * net.area[i];
        if (net.resCap[i] > 0 && res.resFrac[off + i] >= 0) resSum += res.resFrac[off + i] * net.resCap[i];
        snowSum += res.snow[off + i] * net.area[i];
        rSum += rainArr[off + i] * net.area[i];
      }
      natOut[d] = qOut;
      natSM[d] = totalArea > 0 ? smSum / totalArea : 0;
      natRes[d] = totalCap > 0 ? resSum / totalCap : 0;
      natSnow[d] = totalArea > 0 ? snowSum / totalArea : 0;
      natRain[d] = totalArea > 0 ? rSum / totalArea : 0;
    }

    const payload = {
      type: 'result',
      reqId: msg.reqId,
      kind: msg.kind || 'scenario',
      ms: Math.round(ms),
      days: D,
      q: res.q,
      runoff: res.runoff,
      smFrac: res.smFrac,
      gw: res.gw,
      resFrac: res.resFrac,
      snow: res.snow,
      natOut,
      natSM,
      natRes,
      natSnow,
      natRain,
    };
    const transfers = [
      res.q.buffer, res.runoff.buffer, res.smFrac.buffer,
      res.gw.buffer, res.resFrac.buffer, res.snow.buffer,
      natOut.buffer, natSM.buffer, natRes.buffer, natSnow.buffer, natRain.buffer,
    ];
    self.postMessage(payload, transfers);
  } catch (err) {
    self.postMessage({ type: 'error', reqId: msg.reqId, message: String(err && err.stack || err) });
  }
};
