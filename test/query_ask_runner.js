// Runs docs/assets/js/pk-ask.js against a SQLite file the way the Query page runs it under
// sql.js: node ask_runner.js <db>  < questions.json  > answers.json  (test_query_ask.py)
'use strict';
const path = require('path');
// The page's scripts live in the site repository (PHARMACOLIB_DOCS_DIR, default
// ../pharmacolibrary-docs), as scripts/docs/check-wasm-fmu.mjs reads them.
const SITE = path.resolve(process.env.PHARMACOLIB_DOCS_DIR || path.join(__dirname, '..', '..', 'pharmacolibrary-docs'));
const { DatabaseSync } = require('node:sqlite');
const pkAsk = require(path.join(SITE, 'assets', 'js', 'pk-ask.js'));

const raw = new DatabaseSync(process.argv[2], { readOnly: true });
// sql.js's db.exec shape: [{columns, values}] for a statement that returns rows
const db = {
  exec(sql) {
    const st = raw.prepare(sql);
    const cols = st.columns().map((c) => c.name);
    st.setReturnArrays(true);
    const rows = st.all();
    return rows.length ? [{ columns: cols, values: rows }] : [];
  },
};

const questions = JSON.parse(require('fs').readFileSync(0, 'utf8'));
const lex = pkAsk.withGlossary(pkAsk.lexiconFromDB(db),
  JSON.parse(require('fs').readFileSync(path.join(SITE, 'assets', 'chat', 'glossary.json'), 'utf8')));
const out = questions.map((q) => {
  const plan = pkAsk.parse(q, lex);
  const { sql, title } = pkAsk.toSQL(plan);
  let res = null, error = null;
  if (sql) { try { res = db.exec(sql); } catch (e) { error = String(e.message || e); } }
  return {
    question: q, intent: plan.intent, title, sql, error,
    drugs: plan.drugs.map((d) => d.slug),
    params: plan.params ? plan.params.codes : null,
    genes: plan.genes, corrected: plan.corrected, suggestions: plan.suggestions,
    understood: pkAsk.understood(plan),
    rows: res && res[0] ? res[0].values.length : 0,
    columns: res && res[0] ? res[0].columns : [],
    summary: error ? null : pkAsk.summarize(plan, res),
  };
});
process.stdout.write(JSON.stringify(out));
