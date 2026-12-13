// SPDX-FileCopyrightText: 2026 Pedro Sordo Martínez <amurlaniakea@gmail.com>
// SPDX-License-Identifier: AGPL-3.0-or-later
//
// Motor único del laboratorio Monte Carlo (VAN / TIR · NPV / IRR).
// Lo usan index.html (en el navegador) y tests/ (en Node): sin dependencias.
//
// Modelo (4 años, flujos anuales, descuento a WACC constante):
//   CAPEX ~ N(capexMean, capexStd)  recortado a [10.000 | 90.000 con Stage-Gate, 5.000.000]
//   CF1   ~ N(cf1Mean, cf1Std)      recortado a [-150.000, 3.000.000]
//   g     ~ N(gMean, gStd)          recortado a [-0,65, 1,50]
//   CF2 = CF1·(1+g), CF3 = CF2·(1+g), CF4 = CF3·(1+g)   (mismo g los tres años)
//   Las tres normales son independientes (sin correlación, sin valor terminal, sin impuestos).

export const N_SCENARIOS = 10000;
export const TRANCHE_1 = 90000;
export const SAMPLE_BOUNDS = Object.freeze({
  capexMin: 10000, capexMax: 5000000,
  cf1Min: -150000, cf1Max: 3000000,
  gMin: -0.65, gMax: 1.5
});
export const DEFAULT_PARAMS = Object.freeze({
  capexMean: 250000, capexStd: 42000,
  cf1Mean: 85000, cf1Std: 26000,
  gMean: 0.12, gStd: 0.08,
  wacc: 0.10, stageGate: false
});

export function clamp(v, min, max) {
  return v < min ? min : (v > max ? max : v);
}

/** Par de normales estándar por Box-Muller a partir de dos uniformes. */
export function boxMullerPair(u1 = Math.random(), u2 = Math.random()) {
  const safeU1 = u1 <= 1e-12 ? 1e-12 : u1;
  const r = Math.sqrt(-2.0 * Math.log(safeU1));
  const theta = 2.0 * Math.PI * u2;
  return [r * Math.cos(theta), r * Math.sin(theta)];
}

/** Reserva los tres vectores de normales estándar (números aleatorios comunes). */
export function createDraws(n = N_SCENARIOS) {
  return { n, zCapex: new Float64Array(n), zCf1: new Float64Array(n), zGrowth: new Float64Array(n) };
}

function fillVector(out, n, rng) {
  for (let i = 0; i < n; i += 2) {
    const [a, b] = boxMullerPair(rng(), rng());
    out[i] = a;
    if (i + 1 < n) out[i + 1] = b;
  }
}

/** Rellena los tres vectores con Box-Muller. `rng` es inyectable (tests deterministas). */
export function fillNormals(draws, rng = Math.random) {
  fillVector(draws.zCapex, draws.n, rng);
  fillVector(draws.zCf1, draws.n, rng);
  fillVector(draws.zGrowth, draws.n, rng);
  return draws;
}

/** PRNG determinista mulberry32, para tests y reproducibilidad. */
export function mulberry32(seed) {
  let a = seed >>> 0;
  return () => {
    a = (a + 0x6D2B79F5) >>> 0;
    let t = a;
    t = Math.imul(t ^ (t >>> 15), t | 1);
    t ^= t + Math.imul(t ^ (t >>> 7), t | 61);
    return ((t ^ (t >>> 14)) >>> 0) / 4294967296;
  };
}

/**
 * Flujos [CF0..CF4] de un escenario, escritos en `out` (Float64Array(5)).
 * Devuelve true si el Stage-Gate abandona el proyecto tras el año 1.
 * Stage-Gate: CF0 = -90.000 (o el CAPEX si es menor); en el año 1, si CF1 < μ − σ se abandona
 * (CF2..CF4 = 0 y no se paga el 2.º tramo); si no, el 2.º tramo (CAPEX − 90.000) se paga en el año 1.
 */
export function scenarioFlows(p, zCapex, zCf1, zGrowth, out) {
  const b = SAMPLE_BOUNDS;
  const gate = !!p.stageGate;
  const capex = clamp(p.capexMean + p.capexStd * zCapex, gate ? TRANCHE_1 : b.capexMin, b.capexMax);
  const cf1 = clamp(p.cf1Mean + p.cf1Std * zCf1, b.cf1Min, b.cf1Max);
  const g = clamp(p.gMean + p.gStd * zGrowth, b.gMin, b.gMax);
  if (!gate) {
    out[0] = -capex; out[1] = cf1;
    out[2] = cf1 * (1 + g); out[3] = out[2] * (1 + g); out[4] = out[3] * (1 + g);
    return false;
  }
  const t1 = Math.min(TRANCHE_1, capex);
  const t2 = Math.max(0, capex - t1);
  out[0] = -t1;
  if (cf1 < p.cf1Mean - p.cf1Std) {
    out[1] = cf1; out[2] = 0; out[3] = 0; out[4] = 0;
    return true;
  }
  out[1] = cf1 - t2;
  out[2] = cf1 * (1 + g); out[3] = out[2] * (1 + g); out[4] = out[3] * (1 + g);
  return false;
}

export function npvFromFlows(f, wacc) {
  const d = 1 + wacc;
  return f[0] + f[1] / d + f[2] / d ** 2 + f[3] / d ** 3 + f[4] / d ** 4;
}

/** VAN de un escenario (conveniencia para tests y ejemplos). */
export function computeScenarioNPV(params, zCapex, zCf1, zGrowth) {
  const f = new Float64Array(5);
  scenarioFlows(params, zCapex, zCf1, zGrowth, f);
  return npvFromFlows(f, params.wacc);
}

/**
 * TIR de cinco flujos: Newton-Raphson con bracketing por bisección como respaldo.
 * Devuelve NaN si CF0 ≥ 0 o si no hay cambio de signo en [-0,98; 5,0];
 * -1 si todos los flujos futuros son ≤ 0 (pérdida total).
 */
export function solveIRR(cf0, cf1, cf2, cf3, cf4) {
  if (cf0 >= 0) return NaN;
  if (cf1 <= 0 && cf2 <= 0 && cf3 <= 0 && cf4 <= 0) return -1.0;
  let r = (cf0 + cf1 + cf2 + cf3 + cf4) > 0 ? 0.15 : -0.15;
  for (let iter = 0; iter < 24; iter++) {
    const d1 = 1 + r;
    if (d1 <= 0.005) break;
    const d2 = d1 * d1, d3 = d2 * d1, d4 = d3 * d1;
    const f = cf0 + cf1 / d1 + cf2 / d2 + cf3 / d3 + cf4 / d4;
    if (Math.abs(f) < 1e-4) return r;
    const df = -cf1 / d2 - (2 * cf2) / d3 - (3 * cf3) / d4 - (4 * cf4) / (d4 * d1);
    if (Math.abs(df) < 1e-9) break;
    const next = r - f / df;
    if (next <= -0.99 || next > 10.0 || Number.isNaN(next)) break;
    r = next;
  }
  const npvAt = (x) => {
    const d1 = 1 + x;
    return cf0 + cf1 / d1 + cf2 / (d1 * d1) + cf3 / (d1 * d1 * d1) + cf4 / (d1 * d1 * d1 * d1);
  };
  let lo = -0.98, hi = 5.0;
  const fLo = npvAt(lo), fHi = npvAt(hi);
  if (fLo * fHi > 0) return NaN;
  let fl = fLo;
  for (let i = 0; i < 60; i++) {
    const mid = 0.5 * (lo + hi);
    const fm = npvAt(mid);
    if (Math.abs(fm) < 1e-3) return mid;
    if (fl * fm <= 0) hi = mid; else { lo = mid; fl = fm; }
  }
  return 0.5 * (lo + hi);
}

/** TIR de un vector de flujos [CF0..CF4]. */
export function computeIRR(cashFlows) {
  return solveIRR(cashFlows[0], cashFlows[1], cashFlows[2], cashFlows[3], cashFlows[4]);
}

/** Percentil con interpolación lineal sobre un vector ya ordenado. */
export function percentile(sortedValues, p) {
  const idx = (sortedValues.length - 1) * p;
  const lo = Math.floor(idx), hi = Math.ceil(idx);
  return lo === hi ? sortedValues[lo] : sortedValues[lo] + (sortedValues[hi] - sortedValues[lo]) * (idx - lo);
}

/** Histograma de 60 clases entre P0,2 y P99,8 (ampliado para incluir la base y ±10.000). */
export function buildHistogram(npv, sorted, baseNpv, numBins = 60) {
  const n = npv.length;
  const lowBound = Math.min(percentile(sorted, 0.002), baseNpv, -10000);
  const highBound = Math.max(percentile(sorted, 0.998), baseNpv, 10000);
  const binWidth = (highBound - lowBound) / numBins || 1;
  const bins = Array.from({ length: numBins }, (_, b) => ({
    x0: lowBound + b * binWidth, x1: lowBound + (b + 1) * binWidth, count: 0
  }));
  for (let s = 0; s < n; s++) {
    let idx = Math.floor((npv[s] - lowBound) / binWidth);
    if (idx < 0) idx = 0;
    if (idx >= numBins) idx = numBins - 1;
    bins[idx].count++;
  }
  return { bins, lowBound, highBound };
}

/**
 * Simulación completa sobre normales ya generadas.
 * `irrStride`: la TIR mediana se calcula cada `irrStride` escenarios (por defecto 10 → 1.000 TIR);
 * el CSV calcula la TIR de los 10.000 escenarios al exportar.
 * Devuelve métricas, histograma y los flujos reales de cada escenario (para el CSV).
 */
export function simulate(params, draws, { irrStride = 10 } = {}) {
  const n = draws.n;
  const f = new Float64Array(5);
  const flows = new Float64Array(n * 5);
  const abandoned = new Uint8Array(n);
  const npv = new Float64Array(n);
  const sums = [0, 0, 0, 0, 0];
  let lossCount = 0, abandonCount = 0;

  for (let s = 0; s < n; s++) {
    const ab = scenarioFlows(params, draws.zCapex[s], draws.zCf1[s], draws.zGrowth[s], f);
    const base = s * 5;
    for (let k = 0; k < 5; k++) { flows[base + k] = f[k]; sums[k] += f[k]; }
    if (ab) { abandoned[s] = 1; abandonCount++; }
    const v = npvFromFlows(f, params.wacc);
    npv[s] = v;
    if (v < 0) lossCount++;
  }

  const sorted = Float64Array.from(npv).sort();   // Float64Array.sort() ordena numéricamente

  const det = new Float64Array(5);                 // caso base: z = 0 (todas las variables en su media)
  scenarioFlows(params, 0, 0, 0, det);
  const baseNpv = npvFromFlows(det, params.wacc);
  const baseIrr = computeIRR(det);

  const subIrrs = [];
  for (let s = 0; s < n; s += irrStride) {
    const o = s * 5;
    const r = solveIRR(flows[o], flows[o + 1], flows[o + 2], flows[o + 3], flows[o + 4]);
    if (!Number.isNaN(r)) subIrrs.push(r);
  }
  subIrrs.sort((a, b) => a - b);
  const medianIrr = subIrrs.length ? subIrrs[Math.floor(subIrrs.length * 0.5)] : NaN;

  const hist = buildHistogram(npv, sorted, baseNpv);
  const metrics = {
    baseNpv, baseIrr, medianIrr,
    p10: percentile(sorted, 0.10), p50: percentile(sorted, 0.50), p90: percentile(sorted, 0.90),
    minNpv: sorted[0], maxNpv: sorted[n - 1],
    meanNpv: npv.reduce((a, v) => a + v, 0) / n,
    lowBound: hist.lowBound, highBound: hist.highBound,
    lossCount, lossProb: (lossCount / n) * 100,
    abandonRate: ((abandonCount / n) * 100).toFixed(1),
    sgThreshold: params.cf1Mean - params.cf1Std,
    detFlows: Array.from(det),
    meanFlows: sums.map((x) => x / n)
  };
  return { metrics, bins: hist.bins, npv, flows, abandoned };
}

/** Filas del CSV a partir de una simulación: TIR real de cada escenario. */
export function scenarioRows(run) {
  const n = run.npv.length;
  const rows = new Array(n);
  for (let s = 0; s < n; s++) {
    const o = s * 5;
    const cashFlows = [run.flows[o], run.flows[o + 1], run.flows[o + 2], run.flows[o + 3], run.flows[o + 4]];
    rows[s] = { npv: run.npv[s], irr: computeIRR(cashFlows), cashFlows, abandoned: run.abandoned[s] };
  }
  return rows;
}

export function buildScenariosCSV(rows) {
  const header = "scenario,npv_eur,irr_pct,cf0,cf1,cf2,cf3,cf4,abandoned";
  const lines = rows.map((r, idx) => [
    idx + 1,
    r.npv.toFixed(2),
    Number.isFinite(r.irr) ? (r.irr * 100).toFixed(4) : "",
    ...r.cashFlows.map((cf) => cf.toFixed(2)),
    r.abandoned ? 1 : 0
  ].join(","));
  return [header, ...lines].join("\n");
}
