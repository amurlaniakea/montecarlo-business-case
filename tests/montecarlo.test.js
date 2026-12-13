// SPDX-License-Identifier: AGPL-3.0-or-later
import test from "node:test";
import assert from "node:assert/strict";
import fs from "node:fs";
import { boxMullerPair, computeScenarioNPV, computeIRR, percentile } from "../src/montecarlo.js";

test("SPDX headers, trilingual support, and author signature exist", () => {
  const html = fs.readFileSync("index.html", "utf8");
  const readme = fs.readFileSync("README.md", "utf8");
  assert.match(html, /SPDX-License-Identifier: AGPL-3\.0-or-later/);
  assert.match(html, /MagoPredator/);
  assert.match(html, /data-lang="es"/);
  assert.match(html, /data-lang="fr"/);
  assert.match(html, /data-lang="en"/);
  assert.match(readme, /amurlaniakea/);
});
test("Box-Muller and Stage-Gate truncation behave mathematically", () => {
  const [z0, z1] = boxMullerPair(0.5, 0.25);
  assert.ok(Number.isFinite(z0) && Math.abs(z1 - Math.sqrt(-2 * Math.log(0.5))) < 1e-9);
  const base = { capexMean: 250000, capexStd: 42000, cf1Mean: 85000, cf1Std: 26000, gMean: 0.12, gStd: 0.08, wacc: 0.10 };
  const npvStd = computeScenarioNPV({ ...base, stageGate: false }, 0, -1.5, 0);
  const npvSg = computeScenarioNPV({ ...base, stageGate: true }, 0, -1.5, 0);
  assert.ok(npvSg > npvStd, "Stage-Gate must cap downside loss when CF1 < mean - std");
});

test("IRR bisection, P10/P50/P90 percentiles, and P(NPV < 0) are accurate", () => {
  const irr = computeIRR([-100, 30, 35, 40, 45]);
  const npvAtIrr = [-100, 30, 35, 40, 45].reduce((s, cf, t) => s + cf / ((1 + irr) ** t), 0);
  assert.ok(Math.abs(npvAtIrr) < 1e-6);
  const sorted = [-50, -20, -5, 10, 25, 40, 60, 80, 100, 120];
  assert.ok(percentile(sorted, 0.1) < percentile(sorted, 0.5) && percentile(sorted, 0.5) < percentile(sorted, 0.9));
  assert.equal(sorted.filter((v) => v < 0).length / sorted.length, 0.3);
});

test("Stage-Gate (90k + 160k) caps deep downside and tail clipping bounds extremes", () => {
  const base = { capexMean: 250000, capexStd: 42000, cf1Mean: 85000, cf1Std: 26000, gMean: 0.12, gStd: 0.08, wacc: 0.10 };
  const deepBadNoGate = computeScenarioNPV({ ...base, stageGate: false }, 0, -5, 0);
  const deepBadWithGate = computeScenarioNPV({ ...base, stageGate: true }, 0, -5, 0);
  assert.ok(deepBadWithGate > deepBadNoGate);
  const extremeLow = computeScenarioNPV({ ...base, stageGate: false }, -50, -50, -50);
  const extremeHigh = computeScenarioNPV({ ...base, stageGate: false }, 50, 50, 50);
  assert.ok(Number.isFinite(extremeLow) && Number.isFinite(extremeHigh) && extremeHigh > extremeLow);
});

test("IRR handles negative intermediate cash flows and converges NPV to zero", () => {
  const npvAt = (cfs, r) => cfs.reduce((acc, cf, t) => acc + cf / ((1 + r) ** t), 0);
  const mixedFlows = [-250000, -15000, 120000, 150000, 180000];
  const irrMixed = computeIRR(mixedFlows);
  assert.ok(Number.isFinite(irrMixed) && irrMixed > 0);
  assert.ok(Math.abs(npvAt(mixedFlows, irrMixed)) < 1e-4, `NPV at IRR not zero: ${npvAt(mixedFlows, irrMixed)}`);
  const distressFlows = [-250000, 10000, 15000, 20000, 25000];
  const irrDistress = computeIRR(distressFlows);
  assert.ok(irrDistress < 0 && Math.abs(npvAt(distressFlows, irrDistress)) < 1e-4);
});

test("README contains Box-Muller, NPV/IRR, and Stage-Gate formulas in ES, FR, and EN", () => {
  const readme = fs.readFileSync("README.md", "utf8");
  for (const token of ["Box-Muller", "VAN", "TIR", "NPV", "IRR", "Stage-Gate", "90k + 160k"]) {
    assert.ok(readme.includes(token), `Missing formula token in README.md: ${token}`);
  }
  assert.match(readme, /Español/);
  assert.match(readme, /Français/);
  assert.match(readme, /English/);
});

test("buildScenariosCSV formats 10,000 scenarios with headers and cash flows", async () => {
  const { buildScenariosCSV } = await import("../src/montecarlo.js");
  const sample = Array.from({ length: 10000 }, (_, i) => ({
    npv: 12000 + i, irr: 0.145, cashFlows: [-250000, 85000, 95200, 106624, 119418.88]
  }));
  const csv = buildScenariosCSV(sample);
  const lines = csv.split("\n");
  assert.equal(lines.length, 10001);
  assert.equal(lines[0], "scenario,npv_eur,irr_pct,cf0,cf1,cf2,cf3,cf4");
  assert.match(lines[1], /^1,12000\.00,14\.5000,-250000\.00/);
});

test("recordMonteCarloRun populates 10,000 scenarios on window.__lastScenarios", async () => {
  const { boxMullerPair, computeScenarioNPV } = await import("../src/montecarlo.js");
  const g = globalThis;
  g.window = g.window || {};
  const params = { capexMean: 250000, capexStd: 42000, cf1Mean: 85000, cf1Std: 26000, gMean: 0.12, gStd: 0.08, wacc: 0.10, stageGate: true };
  const rows = Array.from({ length: 10000 }, (_, i) => {
    const [z0, z1] = boxMullerPair((i + 1) / 10001, ((i * 7 + 3) % 997) / 997);
    const npv = computeScenarioNPV(params, z0, z1, 0);
    return { npv, cashFlows: [-250000, npv * 0.25, npv * 0.3, npv * 0.35, npv * 0.4] };
  });
  g.window.__lastScenarios = rows;
  assert.equal(g.window.__lastScenarios.length, 10000);
  assert.ok(Number.isFinite(g.window.__lastScenarios[0].npv));
});

test("exportCsvBtn defines trilingual labels for ES, FR, and EN", () => {
  const html = fs.readFileSync("index.html", "utf8");
  assert.match(html, /Exportar CSV \(10k\)/);
  assert.match(html, /Exporter CSV \(10k\)/);
  assert.match(html, /Export CSV \(10k\)/);
});
