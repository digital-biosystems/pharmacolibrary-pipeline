// Answers golden questions with docs/assets/js/pk-ask.js's answer() — the function the Query
// page runs — under Node, for pharmacolib.docs.query_eval.
//
//   node query_eval.js <db> '<opts json>'  < questions.json  > answers.json
//   opts: {engine: "none" | "ollama", url, model, explain, always, fake: {question: plan}}
//
// The ollama engine stands in for WebLLM on a machine without WebGPU: the same messages, the
// same JSON schema (Ollama's `format`), temperature 0, thinking off. The browser path
// (engine "webllm") runs in headless Chromium instead; see query_eval.py.
'use strict';
const path = require('path');
// The page's scripts live in the site repository (PHARMACOLIB_DOCS_DIR, default
// ../pharmacolibrary-docs), as scripts/docs/check-wasm-fmu.mjs reads them.
const SITE = path.resolve(process.env.PHARMACOLIB_DOCS_DIR || path.join(__dirname, '..', '..', 'pharmacolibrary-docs'));
const { DatabaseSync } = require('node:sqlite');
const pkAsk = require(path.join(SITE, 'assets', 'js', 'pk-ask.js'));

// sql.js's db.exec shape: [{columns, values}] for a statement that returns rows
function open(file) {
  const raw = new DatabaseSync(file, { readOnly: true });
  return {
    exec(sql) {
      const st = raw.prepare(sql);
      const cols = st.columns().map((c) => c.name);
      st.setReturnArrays(true);
      const rows = st.all();
      return rows.length ? [{ columns: cols, values: rows }] : [];
    },
  };
}
const db = open(process.argv[2]);
const opts = JSON.parse(process.argv[3] || '{}');
// opts.knowledge: the passage database (export/knowledge_sqlite.py) the model reads from
const knowledge = opts.knowledge ? open(opts.knowledge) : null;

// opts.simulate: run "simulate" answers with docs/assets/js/pk-sim.js on the KB's own
// fmu_params (the page fetches the same file from the site) — true, or {kb: <knowledgebase dir>}
const pkSim = require(path.join(SITE, 'assets', 'js', 'pk-sim.js'));
const fs = require('fs');
const FMU = path.join(SITE, 'assets', 'fmu');
const modules = {};
function simulator(kb) {
  return async (row, reg) => {
    const slug = row.drug_slug;
    const file = ['drugs', 'drugs_non_atc', 'toxins'].map((r) => path.join(kb, r, slug, 'models', 'fmu_params', row.model + '_params.json'))
      .find((f) => fs.existsSync(f));
    if (!file) throw new Error('no parameters for ' + row.model);
    const params = JSON.parse(fs.readFileSync(file, 'utf8'));
    const meta = JSON.parse(fs.readFileSync(path.join(FMU, params.template + '.vr.json'), 'utf8'));
    const M = modules[params.template] || (modules[params.template] = await require(path.join(FMU, params.template + '.js'))({ print() {}, printErr() {} }));
    const run = pkSim.withRegimen(params, meta, reg);
    const res = pkSim.run(M, meta, run);
    const o = run.observables.find((x) => x in res.final);
    return { observable: o, final: res.final[o], peak: res.peak[o], trough: res.trough[o], stop_h: res.stop / 3600,
             t_h: res.t.map((x) => x / 3600), series: res.series, params: run };
  };
}
const simulate = opts.simulate ? simulator(opts.simulate.kb || path.join(__dirname, '..', 'knowledgebase')) : undefined;

function ollama(url, model) {
  const calls = [];
  async function chat(messages, format, maxTokens) {
    const t0 = Date.now();
    const r = await fetch(url.replace(/\/$/, '') + '/api/chat', {
      method: 'POST',
      headers: { 'content-type': 'application/json' },
      body: JSON.stringify({ model, messages, stream: false, think: false, format,
                             options: { temperature: 0, num_predict: maxTokens || 200, num_ctx: 4096 } }),
    });
    if (!r.ok) throw new Error('ollama ' + r.status + ' ' + (await r.text()).slice(0, 200));
    const j = await r.json();
    calls.push({ ms: Date.now() - t0, prompt_tokens: j.prompt_eval_count, tokens: j.eval_count });
    return j.message.content;
  }
  return {
    name: model, calls,
    json: async (messages, schema) => JSON.parse(await chat(messages, schema, 120)),
    text: (messages, maxTokens) => chat(messages, undefined, maxTokens),
  };
}

// canned plans: tests exercise the model path without a model
function fake(table) {
  let textIndex = 0;
  const prompts = [];
  return {
    name: 'fake', calls: [], prompts,
    json: async (messages) => {
      const q = messages[messages.length - 1].content.split('\n')[0].replace(/^Q: /, '');
      if (!(q in table)) throw new Error('no fake plan for ' + q);
      return table[q];
    },
    text: async (messages, maxTokens, onUpdate, onThinking) => {
      const last = messages[messages.length - 1].content;
      prompts.push(messages.map((m) => m.content).join('\n---\n'));
      const result = Array.isArray(table.__texts__)
        ? table.__texts__[Math.min(textIndex++, table.__texts__.length - 1)]
        : table['__text__:' + last.split('\n')[0]] || table.__text__ || '';
      if (typeof onUpdate === 'function') (table.__progress__ || [result]).forEach(onUpdate);
      if (typeof onThinking === 'function') (table.__thinking_progress__ || []).forEach(onThinking);
      return result;
    },
  };
}

(async () => {
  const questions = JSON.parse(require('fs').readFileSync(0, 'utf8'));
  const lex = pkAsk.withGlossary(pkAsk.lexiconFromDB(db),
  JSON.parse(require('fs').readFileSync(path.join(SITE, 'assets', 'chat', 'glossary.json'), 'utf8')));
  const engine = opts.engine === 'ollama' ? ollama(opts.url, opts.model)
               : opts.engine === 'fake' ? fake(opts.fake || {}) : null;
  const out = [];
  for (const q of questions) {
    const t0 = Date.now();
    const n0 = engine ? engine.calls.length : 0;
    const p0 = engine && engine.prompts ? engine.prompts.length : 0;
    let a, error = null, progress = [], thinking = [];
    try {
      a = await pkAsk.answer(q, db, lex, {
        engine, explain: !!opts.explain, always: !!opts.always, knowledge, simulate,
        onText: opts.capture_progress ? (text) => progress.push(text) : undefined,
        onThinking: opts.capture_thinking ? (text) => thinking.push(text) : undefined,
      });
    } catch (e) { error = String(e.stack || e); a = {}; }
    const res = a.res && a.res[0];
    const row = {
      question: q, error, ms: Date.now() - t0,
      intent: a.plan ? a.plan.intent : null, by: a.by || null,
      general: !!a.general, sql_error: a.sqlError || null,
      drugs: a.plan ? a.plan.drugs.map((d) => d.slug) : [],
      params: a.plan && a.plan.params ? a.plan.params.codes : null,
      understood: a.plan ? pkAsk.understood(a.plan) : [],
      model_plan: a.modelPlan || null, model_error: a.modelError || null,
      sql: a.sql || null, rows: res ? res.values.length : 0, summary: a.summary || null,
      explanation: a.explanation || null, dropped: a.dropped || [],
      passages: (a.passages || []).map((h) => ({ kind: h.kind, drug: h.drug, title: h.title, source: h.source })),
      sim: a.sim ? { unit: a.sim.unit, quantity: a.sim.quantity, errors: a.sim.errors, regimen: a.sim.regimen,
                     runs: a.sim.runs.map((r) => ({ model: r.row.model, final: r.final, peak: r.peak, trough: r.trough,
                                                    stop_h: r.stop_h, doses: r.params.parameters.adminCount, points: r.t_h.length })) } : null,
      prompts: engine && engine.prompts ? engine.prompts.slice(p0) : undefined,
      calls: engine ? engine.calls.slice(n0) : [],
    };
    if (opts.capture_progress) row.progress = progress;
    if (opts.capture_thinking) row.thinking = thinking;
    out.push(row);
  }
  process.stdout.write(JSON.stringify(out));
})();
