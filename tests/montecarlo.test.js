// SPDX-FileCopyrightText: 2026 Pedro Sordo Martínez <amurlaniakea@gmail.com>
// SPDX-License-Identifier: AGPL-3.0-or-later
import test from "node:test";
import assert from "node:assert/strict";
import fs from "node:fs";
import {
  N_SCENARIOS, DEFAULT_PARAMS, boxMullerPair, createDraws, fillNormals, mulberry32,
  scenarioFlows, npvFromFlows, computeScenarioNPV, solveIRR, computeIRR, percentile, gateThreshold,
  choleskyFactor, isValidCorrelation, correlatedShocks, IDENTITY_CHOL, clamp,
  simulate, scenarioRows, buildScenariosCSV
} from "../src/montecarlo.js";

const base = { ...DEFAULT_PARAMS };
const gate = { ...DEFAULT_PARAMS, stageGate: true };
const seeded = (seed = 2026) => fillNormals(createDraws(N_SCENARIOS), mulberry32(seed));
const npvAt = (cfs, r) => cfs.reduce((acc, cf, t) => acc + cf / (1 + r) ** t, 0);

test("repo: SPDX, firma, tres idiomas y motor único (la página importa src/montecarlo.js)", () => {
  const html = fs.readFileSync("index.html", "utf8");
  const readme = fs.readFileSync("README.md", "utf8");
  assert.match(html, /SPDX-License-Identifier: AGPL-3\.0-or-later/);
  assert.match(html, /MagoPredator/);
  assert.match(html, /https:\/\/dev\.to\/magopredator/);
  for (const l of ["es", "fr", "en"]) assert.match(html, new RegExp(`data-lang="${l}"`));
  assert.match(html, /from "\.\/src\/montecarlo\.js"/);
  assert.doesNotMatch(html, /function solveIRR|function generateBoxMullerNormals\(\) \{\s*for/);
  assert.match(readme, /amurlaniakea/);
});

test("Box-Muller: valores exactos y momentos estadísticos (media≈0, desv≈1, corr≈0)", () => {
  const [z0, z1] = boxMullerPair(0.5, 0.25);
  const r = Math.sqrt(-2 * Math.log(0.5));
  assert.ok(Math.abs(z0 - r * Math.cos(Math.PI / 2)) < 1e-12);
  assert.ok(Math.abs(z1 - r) < 1e-9);
  assert.ok(Number.isFinite(boxMullerPair(0, 0)[0]), "u1=0 no debe producir Infinity");
  const d = seeded(7);
  const mean = (v) => v.reduce((a, x) => a + x, 0) / v.length;
  const m = mean(d.zCapex), sd = Math.sqrt(mean(d.zCapex.map((x) => (x - m) ** 2)));
  assert.ok(Math.abs(m) < 0.03 && Math.abs(sd - 1) < 0.03, `media ${m}, desv ${sd}`);
  const corr = mean(d.zCapex.map((x, i) => x * d.zCf1[i]));
  assert.ok(Math.abs(corr) < 0.03, `las tres normales deben ser independientes (corr ${corr})`);
});

test("flujos del caso base sin Stage-Gate y VAN en forma cerrada", () => {
  const f = new Float64Array(5);
  assert.equal(scenarioFlows(base, 0, 0, 0, f), false);
  const exp = [-250000, 85000, 95200, 106624, 119418.88];
  exp.forEach((v, i) => assert.ok(Math.abs(f[i] - v) < 1e-6, `CF${i}`));
  assert.ok(Math.abs(npvFromFlows(f, 0.10) - npvAt(exp, 0.10)) < 1e-6);
  assert.ok(Math.abs(computeScenarioNPV(base, 0, 0, 0) - npvAt(exp, 0.10)) < 1e-6);
});

test("recorte de colas: valores extremos quedan acotados y son finitos", () => {
  const f = new Float64Array(5);
  scenarioFlows(base, 1000, 1000, 1000, f);
  assert.equal(f[0], -5000000);                       // CAPEX máximo
  assert.equal(f[1], 3000000);                        // CF1 máximo
  assert.ok(Math.abs(f[2] - 3000000 * 2.5) < 1e-6);   // g máximo = 1,5
  scenarioFlows(base, -1000, -1000, -1000, f);
  assert.equal(f[0], -10000);                         // CAPEX mínimo sin Stage-Gate
  assert.equal(f[1], -150000);                        // CF1 mínimo
  scenarioFlows(gate, -1000, 0, 0, f);
  assert.equal(f[0], -90000);                         // con Stage-Gate el CAPEX mínimo es el 1.er tramo
  assert.ok(Number.isFinite(computeScenarioNPV(base, -1000, -1000, -1000)));
  assert.ok(computeScenarioNPV(base, -1000, 1000, 1000) > computeScenarioNPV(base, 1000, -1000, -1000));
});

test("Stage-Gate: abandona sii CF1 < μ−σ, y entonces CF2..CF4 = 0", () => {
  const f = new Float64Array(5);
  assert.equal(scenarioFlows(gate, 0, -1.0001, 0, f), true);
  assert.deepEqual([f[0], f[2], f[3], f[4]], [-90000, 0, 0, 0]);
  assert.equal(scenarioFlows(gate, 0, -0.9999, 0, f), false);
  assert.ok(f[2] > 0 && f[1] < 0, "continúa: CF1 neto del 2.º tramo (160.000) es negativo");
});

test("Stage-Gate: el 2.º tramo se paga en el año 1; el VAN base sube exactamente por el diferimiento", () => {
  const diff = computeScenarioNPV(gate, 0, 0, 0) - computeScenarioNPV(base, 0, 0, 0);
  const deferral = 160000 - 160000 / 1.10;       // 160.000 € pagados un año más tarde
  assert.ok(Math.abs(diff - deferral) < 1e-6, `dif ${diff} vs diferimiento ${deferral}`);
});

test("Stage-Gate (caracterización): la regla es discontinua en el umbral y no siempre mejora el VAN", () => {
  const justBelow = { gate: computeScenarioNPV(gate, 0, -1.0001, 0), plain: computeScenarioNPV(base, 0, -1.0001, 0) };
  const justAbove = { gate: computeScenarioNPV(gate, 0, -0.9999, 0), plain: computeScenarioNPV(base, 0, -0.9999, 0) };
  assert.ok(justBelow.gate < justBelow.plain, "justo bajo el umbral abandonar pierde valor frente a continuar");
  assert.ok(justAbove.gate > justBelow.gate, "salto de VAN al cruzar el umbral");
  const deepGate = computeScenarioNPV(gate, 0, -5, 0), deepPlain = computeScenarioNPV(base, 0, -5, 0);
  assert.ok(deepGate > deepPlain, "con CF1 muy malo abandonar sí limita la pérdida");
});

test("TIR: raíz exacta, negativa, pérdida total y casos sin raíz", () => {
  const cfs = [-100, 30, 35, 40, 45];
  assert.ok(Math.abs(npvAt(cfs, computeIRR(cfs))) < 1e-2);
  const mixed = [-250000, -15000, 120000, 150000, 180000];
  assert.ok(Math.abs(npvAt(mixed, computeIRR(mixed))) < 1e-2 && computeIRR(mixed) > 0);
  const distress = [-250000, 10000, 15000, 20000, 25000];
  const r = computeIRR(distress);
  assert.ok(r < 0 && Math.abs(npvAt(distress, r)) < 1e-2);
  assert.equal(solveIRR(-100, -10, -10, -10, -10), -1);
  assert.ok(Number.isNaN(solveIRR(100, 10, 10, 10, 10)), "CF0 ≥ 0 no tiene TIR");
});

test("percentiles con interpolación lineal", () => {
  assert.equal(percentile([0, 10], 0.5), 5);
  assert.equal(percentile([1, 2, 3, 4, 5], 0.5), 3);
  const s = [-50, -20, -5, 10, 25, 40, 60, 80, 100, 120];
  assert.ok(percentile(s, 0.1) < percentile(s, 0.5) && percentile(s, 0.5) < percentile(s, 0.9));
});

test("simulate: reproducible con semilla, P10<P50<P90, histograma completo y P(VAN<0) coherente", () => {
  const a = simulate(base, seeded()), b = simulate(base, seeded());
  assert.deepEqual(a.metrics, b.metrics);
  const m = a.metrics;
  assert.ok(m.p10 < m.p50 && m.p50 < m.p90);
  assert.equal(a.bins.reduce((acc, x) => acc + x.count, 0), N_SCENARIOS);
  assert.equal(m.lossCount, Array.from(a.npv).filter((v) => v < 0).length);
  assert.equal(m.abandonRate, "0.0");
  assert.ok(m.lossProb > 15 && m.lossProb < 40, `P(VAN<0) ${m.lossProb}`);
  assert.ok(Math.abs(m.meanNpv - m.baseNpv) < 25000, "la media converge cerca del VAN determinista");
});

test("simulate con Stage-Gate: tasa de abandono ≈ P(Z < −1) = 15,9 %", () => {
  const m = simulate(gate, seeded()).metrics;
  assert.ok(Math.abs(parseFloat(m.abandonRate) - 15.9) < 1.2, `abandono ${m.abandonRate}`);
});

test("números aleatorios comunes: subir el WACC reduce el VAN de cada escenario", () => {
  const d = seeded();
  const lo = simulate({ ...base, wacc: 0.05 }, d), hi = simulate({ ...base, wacc: 0.20 }, d);
  for (let s = 0; s < N_SCENARIOS; s += 97) assert.ok(lo.npv[s] > hi.npv[s]);
});

test("CSV: 10.000 filas reales, TIR por escenario y columna abandoned", () => {
  const run = simulate(gate, seeded());
  const csv = buildScenariosCSV(scenarioRows(run));
  const lines = csv.split("\n");
  assert.equal(lines.length, N_SCENARIOS + 1);
  assert.equal(lines[0], "scenario,npv_eur,irr_pct,cf0,cf1,cf2,cf3,cf4,abandoned");
  const c = lines[1].split(",");
  assert.equal(Number(c[3]), Number(run.flows[0].toFixed(2)));
  assert.equal(Number(c[8]), run.abandoned[0]);
  const npvFromCsv = (l) => { const x = l.split(","); return npvAt([x[3], x[4], x[5], x[6], x[7]].map(Number), gate.wacc); };
  for (const i of [1, 500, 9999]) assert.ok(Math.abs(npvFromCsv(lines[i]) - Number(lines[i].split(",")[1])) < 0.05);
  assert.equal(lines.filter((l, i) => i && l.endsWith(",1")).length, Array.from(run.abandoned).reduce((a, v) => a + v, 0));
});

test("rendimiento: 10.000 escenarios en un margen holgado (<250 ms, evita falsos fallos en CI)", () => {
  const d = seeded();
  simulate(base, d);                     // calentamiento del JIT
  const t0 = performance.now();
  simulate(gate, d);
  const ms = performance.now() - t0;
  assert.ok(ms < 250, `${ms.toFixed(1)} ms`);
});

test("README: modelo, Stage-Gate, límites, uso, cita y firma presentes en los tres idiomas", () => {
  const readme = fs.readFileSync("README.md", "utf8");
  for (const token of ["Box-Muller", "VAN", "TIR", "NPV", "IRR", "Stage-Gate", "90.000", "CITATION.cff", "https://dev.to/magopredator", "regla óptima", "51.088", "88.982", "10.5281/zenodo.25169698"]) {
    assert.ok(readme.includes(token), `Falta en README.md: ${token}`);
  }
  for (const h of ["## 🇪🇸 Español", "## 🇫🇷 Français", "## 🇬🇧 English"]) assert.ok(readme.includes(h), h);
  assert.ok(fs.existsSync("CITATION.cff") && fs.existsSync("LICENSE") && fs.existsSync(".nojekyll"));
});

test("README: la tabla de ejemplo (semilla 2026, parámetros por defecto) sigue coincidiendo con el motor", () => {
  const none = simulate(base, seeded(2026)).metrics, sg = simulate(gate, seeded(2026)).metrics;
  assert.deepEqual([Math.round(none.meanNpv), Math.round(none.p10), none.lossProb.toFixed(1)], [69387, -70817, "27.2"]);
  assert.deepEqual([Math.round(sg.meanNpv), Math.round(sg.p10), sg.lossProb.toFixed(1), sg.abandonRate], [86419, -45775, "24.7", "15.6"]);
});

test("regla óptima: umbral t2/(d·A) ≈ 51.088 € (con 160.000 €) y el abandono cambia exactamente en él", () => {
  const opt = { ...gate, gateRule: "optimal" };
  const thr = gateThreshold(opt, 160000);
  assert.ok(Math.abs(thr - 51088) < 1, `umbral ${thr}`);
  assert.ok(thr < gateThreshold(gate, 160000), "el umbral óptimo es más bajo que μ−σ = 59.000 €");
  const f = new Float64Array(5);
  const z = (cf1) => (cf1 - base.cf1Mean) / base.cf1Std;
  assert.equal(scenarioFlows(opt, 0, z(thr - 1), 0, f), true);
  assert.equal(scenarioFlows(opt, 0, z(thr + 1), 0, f), false);
  assert.equal(gateThreshold(opt, 0), 0, "sin 2.º tramo solo se abandona si CF1 < 0");
});

test("umbral fijo parametrizable: μ − k·σ", () => {
  assert.equal(gateThreshold({ ...gate, gateK: 2 }, 160000), 85000 - 2 * 26000);
  assert.equal(gateThreshold({ ...gate, gateK: 0 }, 160000), 85000);
  const lo = simulate({ ...gate, gateK: 2 }, seeded()).metrics, hi = simulate({ ...gate, gateK: 0.5 }, seeded()).metrics;
  assert.ok(parseFloat(lo.abandonRate) < parseFloat(hi.abandonRate));
});

test("la regla óptima supera en VAN medio a cualquier umbral fijo k ∈ {0 … 2}", () => {
  const d = seeded(2026);
  const opt = simulate({ ...gate, gateRule: "optimal" }, d).metrics;
  for (const k of [0, 0.5, 1, 1.5, 2]) {
    const fx = simulate({ ...gate, gateK: k }, d).metrics;
    assert.ok(opt.meanNpv > fx.meanNpv, `k=${k}: óptima ${opt.meanNpv} vs fija ${fx.meanNpv}`);
  }
  assert.deepEqual([Math.round(opt.meanNpv), Math.round(opt.p10), opt.lossProb.toFixed(1), opt.abandonRate], [88982, -41594, "22.7", "12.0"]);
});

test("descomposición del Stage-Gate: diferimiento exacto + efecto del abandono, y nula sin Stage-Gate", () => {
  const d = seeded(2026);
  assert.equal(simulate(base, d).metrics.breakdown, null);
  const m = simulate(gate, d).metrics, b = m.breakdown;
  let expected = 0;
  for (let s = 0; s < N_SCENARIOS; s++) {
    const capex = Math.min(5e6, Math.max(90000, 250000 + 42000 * d.zCapex[s]));
    expected += Math.max(0, capex - 90000) * (1 - 1 / 1.10);
  }
  assert.ok(Math.abs((b.meanDefer - b.meanPlain) - expected / N_SCENARIOS) < 1e-6, "el diferimiento vale t2·(1−1/d)");
  assert.ok(Math.abs(b.meanGate - m.meanNpv) < 1e-6);
  assert.ok(Math.abs(b.meanDefer - b.meanPlain - 14578) < 1 && b.lossDefer < b.lossPlain);
  assert.ok(b.lossGate > b.lossDefer, "con la regla μ−σ el abandono sube P(VAN<0) respecto a solo diferir");
});

test("CITATION.cff: versión = package.json, DOI de concepto y abstract (Zenodo lo usa como descripción)", () => {
  const cff = fs.readFileSync("CITATION.cff", "utf8");
  const version = JSON.parse(fs.readFileSync("package.json", "utf8")).version;
  assert.match(cff, new RegExp(`^version: ${version.replace(/\./g, "\\.")}$`, "m"));
  assert.match(cff, /^doi: 10\.5281\/zenodo\.25169698$/m);
  assert.match(cff, /^abstract: >-$/m);
  assert.ok(!fs.existsSync(".zenodo.json"), ".zenodo.json anularía por completo a CITATION.cff en Zenodo");
});

test("README: ninguna fórmula $…$ lleva < ni > ni \\, (rompen el render de GitHub dentro de listas)", () => {
  const readme = fs.readFileSync("README.md", "utf8");
  for (const m of readme.matchAll(/\$[^$\n]+\$/g)) {
    assert.doesNotMatch(m[0], /[<>]|\\,/, `fórmula problemática: ${m[0]}`);
  }
});

test("forma de la distribución (con semilla): asimetría≈0, curtosis≈0, colas y pares de Box-Muller independientes", () => {
  const z = seeded(11).zCapex, n = z.length;
  const mean = z.reduce((a, x) => a + x, 0) / n;
  const m2 = z.reduce((a, x) => a + (x - mean) ** 2, 0) / n;
  const skew = z.reduce((a, x) => a + (x - mean) ** 3, 0) / n / m2 ** 1.5;
  const kurt = z.reduce((a, x) => a + (x - mean) ** 4, 0) / n / m2 ** 2 - 3;
  assert.ok(Math.abs(skew) < 0.08 && Math.abs(kurt) < 0.15, `skew ${skew}, kurt ${kurt}`);
  const tail = z.filter((x) => Math.abs(x) > 2).length / n;
  assert.ok(Math.abs(tail - 0.0455) < 0.006, `P(|z|>2) = ${tail}`);
  let pair = 0;
  for (let i = 0; i < n; i += 2) pair += z[i] * z[i + 1];
  assert.ok(Math.abs(pair / (n / 2)) < 0.04, "z0 y z1 de cada par deben ser independientes");
});

test("Cholesky: L·Lᵀ reproduce la matriz, la identidad es el caso sin correlación y la validación rechaza lo imposible", () => {
  assert.equal(choleskyFactor(0, 0, 0), IDENTITY_CHOL);
  const [r12, r13, r23] = [0.5, -0.3, 0.4];
  const L = choleskyFactor(r12, r13, r23);
  assert.ok(Math.abs(L.l21 - r12) < 1e-12 && Math.abs(L.l31 - r13) < 1e-12);
  assert.ok(Math.abs(L.l21 * L.l31 + L.l22 * L.l32 - r23) < 1e-12, "ρ23 = L21·L31 + L22·L32");
  assert.ok(Math.abs(L.l31 ** 2 + L.l32 ** 2 + L.l33 ** 2 - 1) < 1e-12, "fila 3 de norma 1");
  assert.equal(isValidCorrelation(0.5, 0.3, 0.2), true);
  assert.equal(isValidCorrelation(0.9, 0.9, -0.9), false);
  assert.equal(isValidCorrelation(1, 0, 0), false);
  assert.equal(isValidCorrelation(NaN, 0, 0), false);
  assert.throws(() => simulate({ ...base, rhoCapexCf1: 0.9, rhoCapexG: 0.9, rhoCf1G: -0.9 }, seeded()), RangeError);
});

test("Cholesky: las correlaciones muestrales de los choques coinciden con las pedidas (±0,03)", () => {
  const d = seeded(2026), o = new Float64Array(3);
  for (const [r12, r13, r23] of [[0.5, -0.3, 0.4], [0.7, 0, 0], [0, 0, 0.8], [-0.6, 0.5, -0.2]]) {
    const L = choleskyFactor(r12, r13, r23), c = [0, 0, 0];
    for (let i = 0; i < d.n; i++) {
      correlatedShocks(L, d.zCapex[i], d.zCf1[i], d.zGrowth[i], o);
      c[0] += o[0] * o[1]; c[1] += o[0] * o[2]; c[2] += o[1] * o[2];
    }
    [r12, r13, r23].forEach((r, k) => assert.ok(Math.abs(c[k] / d.n - r) < 0.03, `ρ pedida ${r}, muestral ${c[k] / d.n}`));
  }
});

test("correlación 0 = comportamiento anterior; la correlación positiva CF1–g sube el VAN medio (covarianza)", () => {
  const d = seeded(2026);
  const m0 = simulate(base, d).metrics, mz = simulate({ ...base, rhoCapexCf1: 0, rhoCapexG: 0, rhoCf1G: 0 }, d).metrics;
  assert.deepEqual(m0, mz);
  const mp = simulate({ ...base, rhoCf1G: 0.6 }, d).metrics;
  assert.ok(mp.meanNpv > m0.meanNpv + 5000, `${mp.meanNpv} vs ${m0.meanNpv}`);
});

test("regla óptima: sin correlación decide igual que el umbral t2/(d·A) en los 10.000 escenarios", () => {
  const d = seeded(5), opt = { ...gate, gateRule: "optimal" }, f = new Float64Array(5);
  let mismatches = 0, abandoned = 0;
  for (let s = 0; s < d.n; s++) {
    const ab = scenarioFlows(opt, d.zCapex[s], d.zCf1[s], d.zGrowth[s], f);
    const capex = clamp(opt.capexMean + opt.capexStd * d.zCapex[s], 90000, 5e6);
    const cf1 = clamp(opt.cf1Mean + opt.cf1Std * d.zCf1[s], -150000, 3e6);
    if (ab !== (cf1 < gateThreshold(opt, Math.max(0, capex - 90000)))) mismatches++;
    if (ab) abandoned++;
  }
  assert.equal(mismatches, 0);
  assert.ok(abandoned > 800 && abandoned < 1600);
});

test("regla óptima con correlación: umbral más alto, mayor valor de la opción y supera a cualquier umbral fijo", () => {
  const d = seeded(2026);
  const optInd = { ...gate, gateRule: "optimal" }, optCor = { ...gate, gateRule: "optimal", rhoCf1G: 0.6 };
  assert.ok(Math.abs(gateThreshold(optCor, 160000) - 56384) < 2, `umbral ${gateThreshold(optCor, 160000)}`);
  const vInd = simulate(optInd, d).metrics.breakdown, vCor = simulate(optCor, d).metrics.breakdown;
  const val = (b) => Math.round(b.meanGate - b.meanDefer);
  assert.deepEqual([val(vInd), val(vCor)], [5017, 6994]);
  const best = simulate(optCor, d).metrics.meanNpv;
  for (const k of [0, 0.5, 1, 1.5, 2]) assert.ok(best > simulate({ ...gate, rhoCf1G: 0.6, gateK: k }, d).metrics.meanNpv, `k=${k}`);
});

test("TIR mediana de pantalla = mediana de las TIR del CSV (paridad sobre los 10.000 escenarios)", () => {
  const run = simulate(gate, seeded(2026));
  const irrs = scenarioRows(run).map((r) => r.irr).filter((x) => !Number.isNaN(x)).sort((a, b) => a - b);
  assert.equal(run.metrics.medianIrr, irrs[Math.floor(irrs.length * 0.5)]);
});
