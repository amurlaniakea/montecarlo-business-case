// SPDX-License-Identifier: AGPL-3.0-or-later
// Author: Pedro Sordo Martínez (amurlaniakea) <amurlaniakea@gmail.com>
export function boxMullerPair(u1 = Math.random(), u2 = Math.random()) {
  const safeU1 = u1 <= 1e-12 ? 1e-12 : u1;
  const r = Math.sqrt(-2.0 * Math.log(safeU1));
  const theta = 2.0 * Math.PI * u2;
  return [r * Math.cos(theta), r * Math.sin(theta)];
}
export function clamp(v, min, max) {
  return v < min ? min : (v > max ? max : v);
}
export function computeScenarioNPV(params, zCapex, zCf1, zGrowth) {
  const minCapex = params.stageGate ? 90000 : 10000;
  const capex = clamp(params.capexMean + params.capexStd * zCapex, minCapex, 5000000);
  const cf1 = clamp(params.cf1Mean + params.cf1Std * zCf1, -150000, 3000000);
  const g = clamp(params.gMean + params.gStd * zGrowth, -0.65, 1.5);
  const d = 1 + params.wacc;
  if (!params.stageGate) {
    const cf2 = cf1 * (1 + g), cf3 = cf2 * (1 + g), cf4 = cf3 * (1 + g);
    return -capex + cf1 / d + cf2 / d ** 2 + cf3 / d ** 3 + cf4 / d ** 4;
  }
  const t1 = Math.min(90000, capex), t2 = Math.max(0, capex - t1);
  if (cf1 < params.cf1Mean - params.cf1Std) return -t1 + cf1 / d;
  const cf2 = cf1 * (1 + g), cf3 = cf2 * (1 + g), cf4 = cf3 * (1 + g);
  return -t1 + (cf1 - t2) / d + cf2 / d ** 2 + cf3 / d ** 3 + cf4 / d ** 4;
}
export function computeIRR(cashFlows, low = -0.9, high = 5.0, iters = 80) {
  const npvAt = (r) => cashFlows.reduce((acc, cf, t) => acc + cf / ((1 + r) ** t), 0);
  let lo = low, hi = high;
  for (let i = 0; i < iters; i++) {
    const mid = (lo + hi) / 2;
    if (npvAt(mid) > 0) lo = mid; else hi = mid;
  }
  return (lo + hi) / 2;
}
export function percentile(sortedValues, p) {
  const idx = (sortedValues.length - 1) * p;
  const lo = Math.floor(idx), hi = Math.ceil(idx);
  return lo === hi ? sortedValues[lo] : sortedValues[lo] + (sortedValues[hi] - sortedValues[lo]) * (idx - lo);
}
export function buildScenariosCSV(rows) {
  const header = "scenario,npv_eur,irr_pct,cf0,cf1,cf2,cf3,cf4";
  const lines = rows.map((r, idx) => [
    idx + 1,
    r.npv.toFixed(2),
    Number.isFinite(r.irr) ? (r.irr * 100).toFixed(4) : "",
    ...r.cashFlows.map((cf) => cf.toFixed(2))
  ].join(","));
  return [header, ...lines].join("\n");
}
