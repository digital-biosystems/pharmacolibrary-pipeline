"""The Query page's "ask in words" (docs/assets/js/pk-ask.js, phase 1).

No language model: a question is matched against names from the database, sorted into one
intent and compiled into SQL from templates. These tests run the page's own JavaScript under
Node against a database built from the export's SCHEMA, so a renamed column breaks a test
here instead of the published page.
"""
import json
import shutil
import sqlite3
import subprocess
from pathlib import Path

import pytest

from pharmacolib.export import sqlite as ex
from pharmacolib.paths import docs_dir

ROOT = Path(__file__).resolve().parents[1]
RUNNER = ROOT / "test" / "query_ask_runner.js"

# The page's scripts live in the site repository (paths.docs_dir(): PHARMACOLIB_DOCS_DIR, default
# ../pharmacolibrary-docs); without a site checkout there is nothing to run.
SITE = docs_dir()
pytestmark = [
    pytest.mark.skipif(shutil.which("node") is None, reason="node not installed"),
    pytest.mark.skipif(not (SITE / "assets" / "js" / "pk-ask.js").is_file(),
                       reason=f"no site checkout with assets/js/pk-ask.js at {SITE}"),
]


@pytest.fixture(scope="module")
def db(tmp_path_factory):
    p = tmp_path_factory.mktemp("ask") / "kb.sqlite"
    c = sqlite3.connect(p)
    c.executescript(ex.SCHEMA)
    c.executemany("INSERT INTO drug VALUES (?,?,?,0)", [
        ("drug_metformin", "metformin", "A10BA02"),
        ("drug_clopidogrel", "clopidogrel", "B01AC04"),
        ("drug_acetylsalicylic_acid", "acetylsalicylic acid", "B01AC06"),
        ("drug_paracetamol", "paracetamol", "N02BE01"),
        ("drug_codeine", "codeine", "R05DA04"),
        ("drug_warfarin", "warfarin", "B01AA03"),
    ])
    c.executemany("INSERT INTO drug_alias VALUES (?,?,?)", [
        ("aspirin", "drug_acetylsalicylic_acid", "synonym"),
        ("acetaminophen", "drug_paracetamol", "synonym"),
        ("plavix", "drug_clopidogrel", "brand"),
        ("tylenol with codeine", "drug_paracetamol", "brand"),
        ("tylenol with codeine", "drug_codeine", "brand"),
    ])
    c.executemany("INSERT INTO qcode VALUES (?,?,?,?,?)", [
        ("Q22", "CL", "volume/time", "", json.dumps(["clearance", "total clearance"])),
        ("Q27", "CL/F", "", "", json.dumps(["oral clearance", "apparent clearance"])),
        ("Q49", "kabs", "1/time", "", json.dumps(["ka", "absorption rate constant"])),
        ("Q321", "EC50", "mass/volume", "", json.dumps(["EC50", "potency"])),
        ("Q45", "fm", "", "", json.dumps(["fraction metabolized"])),
    ])
    c.executemany("INSERT INTO paper (stem, drug_slug, title, year, doi) VALUES (?,?,?,?,?)", [
        ("Chae_2012", "drug_metformin", "Metformin popPK", 2012, "10.1/a"),
        ("Bardin_2016", "drug_metformin", "Metformin in CKD", 2016, "10.1/b"),
        ("Jung_2024", "drug_clopidogrel", "Clopidogrel PGx", 2024, "10.1/c"),
    ])
    c.executemany("INSERT INTO record (id, drug_slug, stem, domain, population, status, model_id) "
                  "VALUES (?,?,?,?,?,?,?)", [
        (1, "drug_metformin", "Chae_2012", "pk", "healthy", "curated_candidate", "metformin_Chae2012"),
        (2, "drug_metformin", "Bardin_2016", "pk", "CKD", "curated_candidate", None),
        (3, "drug_clopidogrel", "Jung_2024", "pk", "healthy", "accepted_with_caveats", "clopidogrel_Jung2024"),
        (4, "drug_clopidogrel", "Jung_2024", "pgx", "healthy", "curated_candidate", None),
        (5, "drug_warfarin", "Hamberg_2007", "pd", "patients", "curated_candidate", None),
    ])
    c.executemany("INSERT INTO parameter (record_id, parameter_id, name, value, value_si, unit_si, "
                  "unit_verbatim, link_method) VALUES (?,?,?,?,?,?,?,?)", [
        (1, "Q27", "CL/F", "60", 60 / 3.6e6, "m3/s", "L/h", "exact"),
        (2, "Q27", "CL/F", "15", 15 / 3.6e6, "m3/s", "L/h", "exact"),
        (2, "Q49", "ka", "1.2", 1.2 / 3600, "1/s", "1/h", "review_gapfill"),
        (3, "Q22", "CL", "74.25", 74.25 / 3.6e6, "m3/s", "L/h", "exact"),
    ])
    c.execute("INSERT INTO pgx_record VALUES (4,'CYP2C19','reduced activation','pk','Q45',NULL,NULL)")
    c.execute("INSERT INTO pd_record VALUES (5,'indirect_response','inhibition',NULL,'pk_record',"
              "'Hamberg_2007','INR')")
    c.execute("INSERT INTO search_doc VALUES ('gene','CYP2C19','2 drugs','genes/CYP2C19')")
    c.commit()
    c.close()
    return p


def ask(db, *questions):
    out = subprocess.run(["node", str(RUNNER), str(db)], input=json.dumps(list(questions)),
                         capture_output=True, text=True, check=True, cwd=ROOT)
    answers = json.loads(out.stdout)
    for a in answers:
        assert a["error"] is None, (a["question"], a["error"], a["sql"])
    return answers[0] if len(questions) == 1 else answers


def test_parameter_family_and_drug(db):
    a = ask(db, "What is the clearance of metformin?")
    assert a["intent"] == "param_values"
    assert a["drugs"] == ["drug_metformin"]
    assert a["params"] == ["Q22", "Q27"]                    # CL and CL/F, not one synonym
    assert a["rows"] == 2
    # the summary is computed from the rows, in display units
    assert "15–60 L/h" in a["summary"] and "2 paper(s)" in a["summary"]


def test_alias_and_multiword_name(db):
    a, b, c = ask(db, "aspirin papers", "acetylsalicylic acid models", "plavix clearance")
    assert a["drugs"] == b["drugs"] == ["drug_acetylsalicylic_acid"]
    assert a["intent"] == "papers"
    assert c["drugs"] == ["drug_clopidogrel"] and c["rows"] == 1


def test_alias_of_several_drugs_is_a_choice_not_a_guess(db):
    a = ask(db, "tylenol with codeine clearance")
    assert a["drugs"] == []
    assert sorted(a["suggestions"][0]["options"]) == ["codeine", "paracetamol"]


def test_misspelt_drug_is_corrected_and_said_so(db):
    a = ask(db, "metfromin absorption rate")
    assert a["drugs"] == ["drug_metformin"]
    assert a["corrected"] == [{"from": "metfromin", "to": "metformin"}]
    assert a["params"] == ["Q49"] and a["rows"] == 1


def test_intents(db):
    got = {q["question"]: q for q in ask(
        db,
        "CYP2C19 and clopidogrel",
        "which drugs have pharmacogenomic models",
        "PD models of warfarin",
        "values gap-filled from a review",
        "papers that disagree on clearance",
        "metformin",
        "list papers on metformin",
        "xyzzy",
    )}
    assert got["CYP2C19 and clopidogrel"]["intent"] == "pgx"
    assert got["CYP2C19 and clopidogrel"]["genes"] == ["CYP2C19"]
    assert got["CYP2C19 and clopidogrel"]["rows"] == 1
    assert got["which drugs have pharmacogenomic models"]["intent"] == "pgx"
    assert got["PD models of warfarin"]["intent"] == "pd_models"
    assert got["PD models of warfarin"]["rows"] == 1
    assert got["values gap-filled from a review"]["intent"] == "gapfill"
    assert got["values gap-filled from a review"]["rows"] == 1
    assert got["papers that disagree on clearance"]["intent"] == "disagree"
    assert got["metformin"]["intent"] == "records" and got["metformin"]["rows"] == 2
    assert "1 with a model" in got["metformin"]["summary"]
    assert got["list papers on metformin"]["intent"] == "papers"
    assert got["list papers on metformin"]["rows"] == 2
    assert got["xyzzy"]["intent"] == "search" and got["xyzzy"]["rows"] == 0


def test_quotes_cannot_break_out_of_the_sql(db):
    a = ask(db, "x' OR 1=1; DROP TABLE drug; --")
    assert a["intent"] == "search" and a["rows"] == 0


def test_every_record_link_column_is_present(db):
    # the page turns model_id into a link to the record; every record-level answer carries it
    for a in ask(db, "clearance of metformin", "CYP2C19", "PD models of warfarin", "metformin"):
        assert "model_id" in a["columns"], a["question"]


def test_drug_with_nothing_extracted_is_said_not_widened(db):
    c = sqlite3.connect(db)
    c.executemany("INSERT INTO search_doc VALUES ('drug',?,?,?)", [
        ("propofol", "N01A · not extracted yet", "atc/N01A"),
        ("metformin and sitagliptin", "A10BD07 · not extracted yet", "atc/A10BD"),
    ])
    c.commit()
    c.close()
    a, b, c2 = ask(db, "EC50 of propofol", "propfol", "compare clearance of metformin and warfarin")
    assert a["intent"] == "missing" and a["rows"] == 1      # not every drug's EC50
    assert "nothing has been extracted" in a["summary"]
    assert b["intent"] == "missing" and b["corrected"][0]["to"] == "propofol"
    # a two-drug comparison is not mistaken for a combination product
    assert c2["drugs"] == ["drug_metformin", "drug_warfarin"]
    assert "Nothing for warfarin" in c2["summary"]


def test_ambiguous_name_asks_instead_of_answering_for_all_drugs(db):
    a = ask(db, "tylenol with codeine clearance")
    assert a["intent"] == "choose"
    assert "pick one" in a["summary"]


# ── phase 2: the model path, with a fake engine (canned plans and text) ──────────────────

EVAL = ROOT / "test" / "query_eval.js"


def ask_with(db, fake, *questions, explain=False, capture_progress=False, capture_thinking=False,
             knowledge=None):
    opts = {"engine": "fake", "fake": fake, "explain": explain,
            "capture_progress": capture_progress, "capture_thinking": capture_thinking}
    if knowledge:
        opts["knowledge"] = str(knowledge)
    out = subprocess.run(["node", str(EVAL), str(db), json.dumps(opts)],
                         input=json.dumps(list(questions)), capture_output=True, text=True,
                         check=True, cwd=ROOT)
    answers = json.loads(out.stdout)
    for a in answers:
        assert a["error"] is None, (a["question"], a["error"])
    return answers[0] if len(questions) == 1 else answers


def test_model_fills_the_plan_and_code_resolves_the_names(db):
    q = "How fast does the body get rid of metformni and zorblax?"
    a = ask_with(db, {q: {"intent": "param_values", "drugs": ["Metformni", "zorblax"],
                          "parameter": "clearance", "gene": "", "population": ""}}, q)
    assert a["by"] == "fake" and a["intent"] == "param_values"
    assert a["drugs"] == ["drug_metformin"]            # the misspelling resolved by code
    assert "not a name in the database: zorblax" in a["understood"]
    assert a["rows"] == 2


def test_keywords_alone_do_not_call_the_model(db):
    # every word read: the fake has no plan for it, so a call would show as a model error
    a = ask_with(db, {}, "clearance of metformin")
    assert a["by"] == "keywords" and a["model_error"] is None and a["calls"] == []


def test_medical_advice_is_declined_without_the_model(db):
    a = ask_with(db, {}, "How much metformin should I take?")
    assert a["intent"] == "out_of_scope" and a["sql"] is None
    assert a["model_error"] is None and "cannot give dosing" in a["summary"]


def test_model_written_sql_is_guarded_and_run(db):
    q = "Which drug has the most papers?"
    sql = ("SELECT d.generic_name AS drug, count(*) AS n FROM paper p "
           "JOIN drug d ON d.slug = p.drug_slug GROUP BY d.slug ORDER BY n DESC")
    a = ask_with(db, {q: {"intent": "other", "drugs": [], "parameter": "", "gene": "", "population": ""},
                      "__text__:" + q: sql}, q)
    assert a["intent"] == "other"
    assert a["sql"].rstrip().endswith("LIMIT 300;")     # a LIMIT the model forgot, forced
    assert "checked read-only" in a["sql"]


def test_failed_sql_query_falls_back_to_a_general_model_answer(db):
    q = "How many drugs are there?"
    answer = "The database query failed, so I cannot report a verified count from its records."
    a = ask_with(db, {q: {"intent": "other", "drugs": [], "parameter": "", "gene": "", "population": ""},
                      "__texts__": ["DELETE FROM drug", "DELETE FROM drug", answer]}, q)
    assert a["intent"] == "other"
    assert a["sql"] is None and a["rows"] == 0
    assert a["general"] and a["sql_error"]
    assert a["model_error"] is None
    assert a["explanation"] == answer
    c = sqlite3.connect(db)
    assert c.execute("SELECT count(*) FROM drug").fetchone()[0] == 6


def test_explanation_keeps_only_numbers_the_rows_hold(db):
    q = "clearance of metformin"
    text = ("Clearance of metformin ranges from 15 to 60 L/h. The average is approximately 37.5 L/h. "
            "It has a half-life of 6.2 hours. Metformin is excreted unchanged by the kidneys.")
    a = ask_with(db, {"__text__": text}, q, explain=True)
    assert a["explanation"] == "Clearance of metformin ranges from 15 to 60 L/h."
    # a statistic it computed, a number it brought, knowledge from outside the rows
    assert len(a["dropped"]) == 3


def test_golden_keyword_questions_do_not_regress():
    """The golden set against the published database, keywords only: every question the
    keyword reading is meant to handle still gets the gold rows."""
    from pharmacolib.docs import query_eval as qe
    try:
        dbp = qe.default_db()
    except (OSError, KeyError, ValueError):
        pytest.skip("no published query database on this machine")
    if not dbp.is_file():
        pytest.skip("no published query database on this machine")
    golden = [g for g in qe.load_golden() if set(g["tags"]) & {"keyword", "names"}]
    rep = qe.evaluate(golden, qe.run_node(dbp, [g["q"] for g in golden], {"engine": "none"}), dbp)
    failed = [(r["q"], r["note"]) for r in rep["rows"] if not r["pass"]]
    assert not failed, failed


# ── explanations: questions about meaning are answered in words, without data ─────────────

def test_meaning_question_is_answered_from_the_glossary_without_a_table(db):
    a = ask_with(db, {}, "What is the difference between CL and CL/F?")
    assert a["intent"] == "explain" and a["sql"] is None and a["rows"] == 0
    assert a["calls"] == []                              # no model needed for it
    assert a["summary"].startswith("Clearance (CL):")
    assert "Apparent clearance (CL/F):" in a["summary"]


def test_a_drug_keeps_it_a_data_question(db):
    a = ask_with(db, {}, "what is the clearance of metformin")
    assert a["intent"] == "param_values" and a["rows"] == 2


def test_model_explains_in_words_and_drug_numbers_are_dropped(db):
    q = "What does EC50 mean?"
    text = ("EC50 is the concentration giving half the maximal effect. "
            "For metformin it is 12 mg/L. Lower EC50 means higher potency.")
    a = ask_with(db, {"__text__": text}, q, explain=True)
    assert a["intent"] == "explain" and a["sql"] is None
    assert a["explanation"] == ("EC50 is the concentration giving half the maximal effect. "
                                "Lower EC50 means higher potency.")
    assert a["dropped"] == ["For metformin it is 12 mg/L."]


def test_general_explanation_keeps_numeric_disease_and_receptor_labels(db):
    q = "What does EC50 mean?"
    labels = ("Metformin is used to treat type 2 diabetes mellitus. "
              "Metformin is not the V2 receptor antagonist tolvaptan.")
    unsupported = "Metformin lowers glucose by 45 percent."
    a = ask_with(db, {"__text__": labels + " " + unsupported}, q, explain=True)
    assert a["explanation"] == labels
    assert a["dropped"] == [unsupported]


def test_streamed_explanation_renders_partials_before_final_check(db):
    q = "What does EC50 mean?"
    first = "EC50 is the concentration giving half the maximal effect."
    text = first + " For metformin it is 12 mg/L. Lower EC50 means higher potency."
    progress = ["EC50", "EC50 is the concentration giving half the", first,
                first + " For metformin it is 12 mg/L.", text]
    a = ask_with(db, {"__text__": text, "__progress__": progress}, q, explain=True,
                 capture_progress=True)
    assert a["progress"] == progress                  # including word/partial-word updates
    assert "12 mg/L" in a["progress"][-1]             # the live draft is provisional
    assert a["explanation"] == first + " Lower EC50 means higher potency."
    assert "12 mg/L" not in a["explanation"]          # final output remains checked


def test_streamed_thinking_is_forwarded_separately_from_answer(db):
    q = "What does EC50 mean?"
    thought = "I should explain the concentration-response definition."
    answer = "EC50 is the concentration giving half the maximal effect."
    a = ask_with(db, {"__text__": answer, "__thinking_progress__": [thought]}, q,
                 explain=True, capture_thinking=True)
    assert a["thinking"] == [thought]
    assert a["explanation"] == answer
    assert thought not in a["explanation"]


def test_follow_up_to_an_explanation_stays_an_explanation(db):
    out = subprocess.run(
        ["node", "-e", """
const path = require('path'), fs = require('fs');
const { DatabaseSync } = require('node:sqlite');
const pkAsk = require(path.join(process.cwd(), 'assets/js/pk-ask.js'));
const raw = new DatabaseSync(process.argv[1], { readOnly: true });
const db = { exec(sql) { const st = raw.prepare(sql); const cols = st.columns().map(c => c.name);
  st.setReturnArrays(true); const rows = st.all(); return rows.length ? [{ columns: cols, values: rows }] : []; } };
const lex = pkAsk.withGlossary(pkAsk.lexiconFromDB(db),
  JSON.parse(fs.readFileSync('assets/chat/glossary.json', 'utf8')));
const hist = [{ q: 'What is the difference between CL and CL/F?', a: '...', intent: 'explain' }];
Promise.all([
  pkAsk.answer('And what about V/F?', db, lex, { history: hist }),
  pkAsk.answer('And what about V/F?', db, lex, {}),
  pkAsk.answer('and what about metformin?', db, lex, { history: hist }),
]).then(a => console.log(JSON.stringify(a.map(x => x.plan.intent))));
""", str(db)], capture_output=True, text=True, check=True, cwd=SITE)
    with_context, alone, with_drug = json.loads(out.stdout)
    assert with_context == "explain"
    assert alone == "param_values"            # without the conversation it is a data question
    assert with_drug != "explain"             # a drug makes it data again


# ── retrieval: passages from the knowledge database (export/knowledge_sqlite.py) ──────────────

@pytest.fixture(scope="module")
def knowledge(tmp_path_factory):
    from pharmacolib.export import knowledge_sqlite as ks
    p = tmp_path_factory.mktemp("know") / "knowledge.sqlite"
    c = sqlite3.connect(p)
    c.executescript(ks.SCHEMA)
    c.executemany("INSERT INTO passage VALUES (?,?,?,?,?,?,?,?,?,?)", [
        (1, "drug_clopidogrel", "drugbank", "mechanism_of_action", None, "clopidogrel — mechanism of action",
         "Clopidogrel is a prodrug; its active metabolite irreversibly blocks the P2Y12 receptor.",
         "DrugBank DB00758", "https://go.drugbank.com/drugs/DB00758", "DrugBank licence (no redistribution)"),
        (2, "drug_clopidogrel", "guideline", "CPIC", "CYP2C19", "Annotation of CPIC Guideline for clopidogrel and CYP2C19",
         "CPIC recommends an alternative antiplatelet therapy for CYP2C19 poor or intermediate metabolizers.",
         "ClinPGx PA166104948", "https://www.clinpgx.org/guidelineAnnotation/PA166104948", "CC BY-SA 4.0"),
        (3, "drug_clopidogrel", "abstract", "Jung_2024", None, "Clopidogrel PGx",
         "Clopidogrel exposure was studied in healthy volunteers with different CYP2C19 genotypes.",
         "Jung 2024, PMID 1", "https://pubmed.ncbi.nlm.nih.gov/1", "cc-by"),
        (4, "drug_metformin", "drugbank", "metabolism", None, "metformin — metabolism",
         "Metformin is excreted unchanged in the urine and does not undergo hepatic metabolism.",
         "DrugBank DB00331", "https://go.drugbank.com/drugs/DB00331", "DrugBank licence (no redistribution)"),
        (5, "drug_metformin", "drugbank", "clearance", None, "metformin — clearance",
         "Renal clearance is approximately 3.5 times greater than creatinine clearance.",
         "DrugBank DB00331", "https://go.drugbank.com/drugs/DB00331", "DrugBank licence (no redistribution)"),
        (6, "drug_metformin", "drugbank", "description", None, "metformin — description",
         "Metformin is a biguanide used as first-line therapy in type 2 diabetes.",
         "DrugBank DB00331", "https://go.drugbank.com/drugs/DB00331", "DrugBank licence (no redistribution)"),
        (7, "drug_metformin", "drugbank", "indication", None, "metformin — indication",
         "Indicated to improve glycemic control in adults and children with type 2 diabetes mellitus.",
         "DrugBank DB00331", "https://go.drugbank.com/drugs/DB00331", "DrugBank licence (no redistribution)"),
    ])
    c.execute("INSERT INTO passage_fts(docid, title, text) SELECT id, title, text FROM passage")
    c.commit()
    c.close()
    return p


def test_passages_of_the_named_drug_reach_the_prompt_and_are_cited(db, knowledge):
    q = "How is metformin eliminated?"
    a = ask_with(db, {"__text__": "Metformin is excreted unchanged in the urine [1]. "
                                  "Its renal clearance is about 3.5 times the creatinine clearance [2]. "
                                  "Its half-life is 6.2 hours [1]."},
                 q, explain=True, knowledge=knowledge)
    assert a["passages"] and {p["drug"] for p in a["passages"]} == {"drug_metformin"}
    assert a["passages"][0]["title"] in ("metformin — metabolism", "metformin — clearance")
    prompt = a["prompts"][-1]
    assert "excreted unchanged" in prompt and "[1]" in prompt and "P2Y12" not in prompt
    # a citation is not a number; 3.5 is in a passage; 6.2 is in neither rows nor passages
    assert "excreted unchanged" in a["explanation"] and "3.5" in a["explanation"]
    assert "6.2" not in a["explanation"] and any("6.2" in d for d in a["dropped"])


def test_a_gene_question_ranks_the_guideline_first(db, knowledge):
    q = "What does CPIC say about clopidogrel and CYP2C19?"
    a = ask_with(db, {"__text__": "CPIC recommends an alternative antiplatelet therapy for poor metabolizers [1]."},
                 q, explain=True, knowledge=knowledge)
    assert a["passages"][0]["kind"] == "guideline"
    assert a["explanation"].startswith("CPIC recommends")


def test_a_drug_the_words_miss_still_gets_its_drugbank_summary(db, knowledge):
    a = ask_with(db, {"__text__": "Metformin is a biguanide [1]."}, "tell me about metformin",
                 explain=True, knowledge=knowledge)
    assert a["passages"][0]["title"] == "metformin — description"


def test_a_glossary_question_reads_no_passages(db, knowledge):
    a = ask_with(db, {"__text__": "EC50 is the concentration giving half the maximal effect."},
                 "what does EC50 mean", explain=True, knowledge=knowledge)
    assert a["intent"] == "explain" and a["passages"] == []


def test_a_dosing_question_gets_no_passages_and_no_prose(db, knowledge):
    a = ask_with(db, {"__text__": "Take 5 mg of metformin [1]."}, "How much metformin should I take?",
                 explain=True, knowledge=knowledge)
    assert a["intent"] == "out_of_scope"
    assert a["passages"] == [] and a["explanation"] is None and a["prompts"] == []


def test_the_checked_answer_keeps_its_markdown(db, knowledge):
    md = ("## Elimination\n\nMetformin is **excreted unchanged** in the urine [1].\n\n"
          "- Renal clearance is about 3.5 times the creatinine clearance [2].\n"
          "- Its half-life is 6.2 hours [1].")
    a = ask_with(db, {"__text__": md}, "How is metformin eliminated?", explain=True, knowledge=knowledge)
    # lines, the heading and the list survive; only the unsupported sentence goes
    assert a["explanation"].startswith("## Elimination\n\nMetformin is **excreted unchanged**")
    assert "\n- Renal clearance is about 3.5 times" in a["explanation"]
    assert "6.2" not in a["explanation"] and a["dropped"] == ["Its half-life is 6.2 hours [1]."]


def test_what_a_drug_is_used_for_reads_its_indication_among_its_other_fields(db, knowledge):
    # 'used' is a stop word but still asks for the indication; DrugBank's fields share one
    # source and are separate documents, so more than two of them may be read
    a = ask_with(db, {"__text__": "Metformin treats type 2 diabetes [1]."}, "What is metformin used for?",
                 explain=True, knowledge=knowledge)
    assert a["passages"][0]["title"] == "metformin — indication"
    b = ask_with(db, {"__text__": "Metformin is excreted unchanged [1]."},
                 "Is metformin excreted, what is its renal clearance and what is it indicated for?",
                 explain=True, knowledge=knowledge)
    assert sum(p["source"] == "DrugBank DB00331" for p in b["passages"]) == 3


def test_the_answer_states_facts_and_marks_sources_by_number_only(db, knowledge):
    md = ("According to the provided passages, metformin is excreted unchanged in the urine [1]. "
          "According to passage [2], its renal clearance is about 3.5 times the creatinine clearance. "
          "While the passage does not explicitly state the half-life, it is short.")
    a = ask_with(db, {"__text__": md}, "How is metformin eliminated?", explain=True, knowledge=knowledge)
    assert a["explanation"] == ("Metformin is excreted unchanged in the urine [1]. "
                                "Its renal clearance is about 3.5 times the creatinine clearance [2].")
    prompt = a["prompts"][-1]
    assert "Never mention the sources" in prompt and "Sources:\n[1] metformin" in prompt
    assert "DrugBank DB00331" not in prompt        # the citation label is the page's, not the model's
