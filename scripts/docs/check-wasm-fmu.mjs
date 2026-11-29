#!/usr/bin/env node
// scripts/docs/check-wasm-fmu.mjs — run a template's WebAssembly build with one record's
// extracted parameters and compare the peak to the FMPy reference the engineer recorded.
//
//   node scripts/docs/check-wasm-fmu.mjs knowledgebase/drugs/drug_tolvaptan/models/fmu_params/Tolvaptan_Lanke2019_reference_params.json
//   node scripts/docs/check-wasm-fmu.mjs <params.json> --step 5 --stop 86400 --tol 0.02
//   node scripts/docs/check-wasm-fmu.mjs <params.json> --dump curve.json   # also write the curve
//
// Same FMI 2.0 call sequence as dbs-fmi (FmiInstance.js): instantiate → setupExperiment →
// setReal(parameters) → enter/exit initialization → doStep loop → getReal(outputs). Exit 1 when
// any observable's peak differs from reference_peaks by more than --tol (relative).
import { readFileSync, writeFileSync } from "node:fs";
import { createRequire } from "node:module";
import path from "node:path";
import { fileURLToPath } from "node:url";

const here = path.dirname(fileURLToPath(import.meta.url));
const repo = path.resolve(here, "..", "..");
const site = path.resolve(process.env.PHARMACOLIB_DOCS_DIR || path.join(repo, "..", "pharmacolibrary-docs"));
const args = process.argv.slice(2);
// --dump FILE: write every communication point ({time, step, grid, series: {observable: [...]}})
// so another checker (pharmacolib.export.format_consistency) can compare whole curves.
const dumpIdx = args.indexOf("--dump");
const dumpPath = dumpIdx >= 0 ? args[dumpIdx + 1] : null;
const paramsPath = args.find((a, i) => !a.startsWith("--") && !(dumpIdx >= 0 && i === dumpIdx + 1));
const opt = (k, d) => { const i = args.indexOf(k); return i >= 0 ? Number(args[i + 1]) : d; };
if (!paramsPath) { console.error("usage: check-wasm-fmu.mjs <params.json> [--step S] [--stop T] [--tol R] [--grid]"); process.exit(2); }

const params = JSON.parse(readFileSync(paramsPath, "utf8"));
const T = params.template;
const meta = JSON.parse(readFileSync(path.join(site, "assets/fmu", `${T}.vr.json`), "utf8"));
const require = createRequire(import.meta.url);
const factory = require(path.join(site, "assets/fmu", `${T}.js`));
const M = await factory();

const stop = opt("--stop", params.stop_time || 86400);
// Same rule as the FMPy driver: the dose is a rectangular pulse adminDuration wide, and the
// communication step must resolve it (see export/fmu.py). adminDuration/50, clamped.
const adminDuration = params.parameters.adminDuration ?? 600;
// The step must also put every dose EDGE on the grid. The first dose starts at adminTime
// (+ Tlag for an enteral template, whose lag shifts the schedule): clopidogrel's
// Tlag = 705.6 s put the edge between 12 s steps and every peak read 2 % high. Search
// adminDuration/n (n = 50, 100, …) for a step that divides the first dose time and the period
// too; keep adminDuration/50 when none does. Same rule as dbs-fmusim's pickStep().
function pickStep(p) {
  const dur = p.adminDuration ?? 600;
  const first = (p.adminTime ?? meta.parameters?.adminTime ?? 60)
              + (("Tlag" in p) ? p.Tlag : (meta.parameters?.Tlag ?? 0));
  const period = p.adminPeriod ?? meta.parameters?.adminPeriod ?? 0;
  const count = p.adminCount ?? 1;
  const onGrid = (x, h) => Math.abs(x / h - Math.round(x / h)) < 1e-6;
  for (let n = 50; n <= 5000; n += 50) {
    const h = dur / n;
    if (h < 0.02) break;
    if (onGrid(first, h) && (count === 1 || !period || onGrid(period, h))) return Math.min(30, h);
  }
  return Math.min(30, Math.max(0.02, dur / 50));
}
const step = opt("--step", pickStep(params.parameters));
const tol = opt("--tol", 0.02);

// --grid: the adaptive time grid dbs-fmusim uses on a long horizon (its timeGrid(): the pulse
// step inside each dose pulse, growing ×1.1 per step after it, at most stop/8000) — to check
// that the browser's coarse steps give the same numbers as the fixed step.
function timeGrid(p, stop, fine) {
  const MAX_STEPS = 8000, GROW = 1.1;
  if (stop / fine <= MAX_STEPS) return null;
  const pick = (k, d) => (p[k] != null ? p[k] : (meta.parameters?.[k] != null ? meta.parameters[k] : d));
  const dur = pick("adminDuration", 600), first = pick("adminTime", 60) + pick("Tlag", 0);
  const period = pick("adminPeriod", 0), count = Math.max(1, Math.round(pick("adminCount", 1)));
  const coarse = Math.max(fine, stop / MAX_STEPS);
  const pulses = [];
  for (let i = 0; i < (period > 0 ? count : 1); i++) {
    const a = first + i * period;
    if (a >= stop) break;
    pulses.push([a, Math.min(a + dur, stop)]);
  }
  const out = [];
  let t = 0, h = coarse;
  const walk = (to) => {
    while (to - t > 1e-9 * Math.max(1, to)) {
      h = Math.min(coarse, h);
      const nx = (to - t <= h * 1.5) ? to : t + h;
      out.push(nx); t = nx; h *= GROW;
    }
    t = to;
  };
  pulses.forEach(([a0, b]) => {
    const a = Math.max(a0, t);
    if (b <= a) return;
    walk(a);
    const k = Math.max(1, Math.round((b - a) / fine));
    for (let j = 1; j <= k; j++) out.push(j === k ? b : a + j * (b - a) / k);
    t = b; h = fine;
  });
  walk(stop);
  out[out.length - 1] = stop;
  return out;
}
const grid = args.includes("--grid") ? timeGrid(params.parameters, stop, step) : null;

const cw = (n, r, a) => M.cwrap(n, r, a);
const fmi = {
  createCb: cw("createFmi2CallbackFunctions", "number", ["number"]),
  instantiate: cw("fmi2Instantiate", "number", ["string", "number", "string", "string", "number", "number", "number"]),
  setup: cw("fmi2SetupExperiment", "number", ["number", "number", "number", "number", "number", "number"]),
  enterInit: cw("fmi2EnterInitializationMode", "number", ["number"]),
  exitInit: cw("fmi2ExitInitializationMode", "number", ["number"]),
  setReal: cw("fmi2SetReal", "number", ["number", "number", "number", "number"]),
  setInteger: cw("fmi2SetInteger", "number", ["number", "number", "number", "number"]),
  getReal: cw("fmi2GetReal", "number", ["number", "number", "number", "number"]),
  doStep: cw("fmi2DoStep", "number", ["number", "number", "number", "number"]),
  free: cw("fmi2FreeInstance", "number", ["number"]),
};
const logger = M.addFunction((env, name, status, cat, msg) => {
  if (status >= 2) console.error("[fmu]", M.UTF8ToString(msg));
}, "viiiiii");
const cb = fmi.createCb(logger);
const inst = fmi.instantiate(meta.model_identifier, 1, meta.guid, "file:///", cb, 0, 0);
if (!inst) { console.error("fmi2Instantiate failed"); process.exit(1); }
fmi.setup(inst, 1, meta.tolerance, 0, 1, stop);

// Parameters: Reals through fmi2SetReal, adminCount (Integer in the template) through
// fmi2SetInteger; the params file lists it as a float.
const intNames = new Set(["adminCount"]);
const reals = Object.entries(params.parameters).filter(([k]) => !intNames.has(k) && k in meta.vr);
const ints = Object.entries(params.parameters).filter(([k]) => intNames.has(k) && k in meta.vr);
const alloc = (arr, Type) => { const p = M._malloc(arr.length * Type.BYTES_PER_ELEMENT); new Type(M.HEAPU8.buffer, p, arr.length).set(arr); return p; };
if (reals.length) {
  const q = alloc(reals.map(([k]) => meta.vr[k]), Uint32Array), v = alloc(reals.map(([, x]) => x), Float64Array);
  if (fmi.setReal(inst, q, reals.length, v) !== 0) { console.error("fmi2SetReal failed"); process.exit(1); }
}
if (ints.length) {
  const q = alloc(ints.map(([k]) => meta.vr[k]), Uint32Array), v = alloc(ints.map(([, x]) => Math.round(x)), Int32Array);
  if (fmi.setInteger(inst, q, ints.length, v) !== 0) { console.error("fmi2SetInteger failed"); process.exit(1); }
}
const missing = Object.keys(params.parameters).filter(k => !(k in meta.vr));
if (missing.length) console.error("WARNING: parameters not in template:", missing.join(", "));

fmi.enterInit(inst); fmi.exitInit(inst);

const outs = params.observables.filter(o => o in meta.vr);
const q = alloc(outs.map(o => meta.vr[o]), Uint32Array);
const vp = M._malloc(outs.length * 8);
const peak = Object.fromEntries(outs.map(o => [o, 0]));
const last = {};
const dumpT = [0], dumpY = Object.fromEntries(outs.map(o => [o, []]));
if (dumpPath) {     // the initial values, so the curve starts at t = 0 like the other formats
  fmi.getReal(inst, q, outs.length, vp);
  const v0 = new Float64Array(M.HEAPU8.buffer, vp, outs.length);
  outs.forEach((o, i) => dumpY[o].push(v0[i]));
}
const t0 = performance.now();
let t = 0, n = 0;
while (t < stop) {
  const h = grid ? grid[n] - t : Math.min(step, stop - t);
  if (fmi.doStep(inst, t, h, 1) !== 0) { console.error(`fmi2DoStep failed at t=${t}`); process.exit(1); }
  // Time as n*step, not t += h: summed, 57,000 steps of 0.02 s land at 1139.99999999925 s,
  // just before a dose edge at 1140 s, and the pulse is then held one step too long (+2 %
  // at adminDuration/50 — PK_3M_3C with Tlag = 1080 s). FMPy computes n*step, so the two
  // disagreed by exactly one step while the WebAssembly build itself was exact.
  n++; t = grid ? grid[n - 1] : Math.min(n * step, stop);
  fmi.getReal(inst, q, outs.length, vp);
  const v = new Float64Array(M.HEAPU8.buffer, vp, outs.length);
  outs.forEach((o, i) => { if (v[i] > peak[o]) peak[o] = v[i]; last[o] = v[i]; });
  if (dumpPath) { dumpT.push(t); outs.forEach((o, i) => dumpY[o].push(v[i])); }
}
fmi.free(inst);
const ms = performance.now() - t0;

if (dumpPath) writeFileSync(dumpPath, JSON.stringify({ model_id: params.model_id, template: T, step,
  grid: !!grid, stop, time: dumpT, series: dumpY }));
let ok = true;
console.log(`${params.model_id}  template=${T}  stop=${stop}s step=${step}s${grid ? " (adaptive grid)" : ""}  ${n} steps in ${ms.toFixed(0)} ms`);
for (const o of outs) {
  const ref = params.reference_peaks?.[o];
  const rel = ref ? Math.abs(peak[o] - ref) / ref : null;
  const verdict = rel == null ? "no reference" : rel <= tol ? "OK" : "FAIL";
  if (verdict === "FAIL") ok = false;
  console.log(`  ${o}: end ${last[o]?.toExponential?.(6)}  peak ${peak[o].toExponential(4)}  reference ${ref?.toExponential?.(4) ?? "-"}  ${rel != null ? (100 * rel).toFixed(2) + "%" : ""}  ${verdict}`);
}
process.exit(ok ? 0 : 1);
