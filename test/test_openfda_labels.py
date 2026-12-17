"""The label reader keeps only what a sentence plainly says about the drug it belongs to."""
import json

from pharmacolib.inputs import openfda_labels as L

OTHER = {"ketoconazole", "rifampin", "midazolam", "imatinib", "telmisartan"}


def rows(text, drug, counts=None):
    return L.extract(text, drug, other_names=OTHER - {drug}, counts=counts)


def triples(text, drug, counts=None):
    return sorted((r["gene"], r["role"]) for r in rows(text, drug, counts))


def test_roles_the_label_states_about_its_own_drug():
    assert triples("Midazolam is metabolized by CYP3A4 and CYP3A5.", "midazolam") == [
        ("CYP3A4", "substrate"), ("CYP3A5", "substrate")]
    assert triples("Ketoconazole is a strong inhibitor of CYP3A4.", "ketoconazole") == [
        ("CYP3A4", "inhibitor")]
    assert triples("Rifampin induces CYP3A4.", "rifampin") == [("CYP3A4", "inducer")]
    assert triples("Imatinib is a substrate of BCRP, P-gp and OATP1A2.", "imatinib") == [
        ("ABCB1", "substrate"), ("ABCG2", "substrate"), ("SLCO1A2", "substrate")]


def test_strength_and_setting_come_from_the_sentence():
    r, = rows("Ketoconazole is a strong inhibitor of CYP3A4 in vitro.", "ketoconazole")
    assert (r["strength"], r["setting"]) == ("strong", "in vitro")
    r, = rows("Rifampin induces CYP3A4.", "rifampin")
    assert (r["strength"], r["setting"]) == (None, "clinical")


def test_a_sentence_about_another_drug_is_not_this_drug_s_row():
    # the label of midazolam quoting its perpetrator: the row belongs to ketoconazole
    counts = {}
    text = "Ketoconazole is a strong inhibitor of CYP3A4 and increased midazolam exposure."
    assert triples(text, "midazolam", counts) == []
    assert counts["other_subject"] == 1
    assert triples(text, "ketoconazole") == [("CYP3A4", "inhibitor")]


def test_a_negated_statement_is_counted_and_dropped():
    counts = {}
    assert triples("Telmisartan is not metabolized by CYP3A4.", "telmisartan", counts) == []
    assert triples("Telmisartan does not inhibit CYP2C9.", "telmisartan", counts) == []
    assert counts["negated"] == 2
    # a negation in the second clause leaves the first clause standing
    assert triples("Osimertinib is an inhibitor of BCRP and does not inhibit OAT1.",
                   "osimertinib") == [("ABCG2", "inhibitor")]


def test_a_pronoun_takes_the_subject_of_the_sentence_before_it():
    text = "Midazolam is metabolized by CYP3A4. It is a substrate of P-gp."
    assert ("ABCB1", "substrate") in triples(text, "midazolam")
    # after a sentence that names another drug, the pronoun is not resolved
    counts = {}
    after_other = "Ketoconazole inhibits CYP3A4. It is a substrate of P-gp."
    assert ("ABCB1", "substrate") not in triples(after_other, "midazolam", counts)
    assert counts["pronoun_unresolved"] == 1


def test_a_protein_that_names_no_gene_is_dropped():
    counts = {}
    assert triples("Telmisartan is metabolized by cytochrome P450 enzymes.",
                   "telmisartan", counts) == []
    # 'CYP3A' names a family whose members are known, so it is kept as both
    assert triples("Belumosudil is primarily metabolized by CYP3A.", "belumosudil") == [
        ("CYP3A4", "substrate"), ("CYP3A5", "substrate")]


def test_only_a_single_ingredient_label_can_be_attributed():
    one = {"openfda": {"generic_name": ["ACETAMINOPHEN"]}}
    two = {"openfda": {"generic_name": ["OXYCODONE AND ACETAMINOPHEN"]}}
    assert L.ingredients(one) == ["acetaminophen"]
    assert L.ingredients(two) == ["oxycodone", "acetaminophen"]        # label_for refuses it
    assert L.ingredients({"openfda": {"generic_name": ["IBUPROFEN TABLETS"]}}) == ["ibuprofen"]


def test_evaluate_counts_agreement_against_a_drugbank_database(tmp_path):
    import sqlite3
    db = tmp_path / "adme.sqlite"
    c = sqlite3.connect(db)
    c.execute("CREATE TABLE adme_actor (drug_slug TEXT, gene TEXT, role TEXT, evidence TEXT)")
    c.executemany("INSERT INTO adme_actor VALUES (?,?,?,'drugbank_actor')",
                  [("midazolam", "CYP3A4", "substrate"), ("imatinib", "ABCG2", "substrate")])
    c.commit()
    out = L.evaluate({"rows": [
        {"drug": "midazolam", "gene": "CYP3A4", "role": "substrate"},     # agree
        {"drug": "imatinib", "gene": "ABCG2", "role": "inhibitor"},       # role differs
        {"drug": "imatinib", "gene": "SLCO1A2", "role": "substrate"},     # new
        {"drug": "osimertinib", "gene": "ABCG2", "role": "inhibitor"},    # drug not in db
    ]}, db)
    assert (out["agree"], out["role_differs"], out["not_in_drugbank"], out["drug_absent"]) == (1, 1, 1, 1)
    assert out["precision_vs_drugbank"] == round(1 / 3, 3)


# ── the model's second pass ────────────────────────────────────────────────────────────────

LABEL = {"set_id": "abc-123", "version": 4, "openfda": {"generic_name": ["TALETRECTINIB"]},
         "clinical_pharmacology": [
             "Taletrectinib is a substrate of CYP3A4. "
             "Taletrectinib C max decreased by 42% and AUC by 86% following concomitant "
             "administration of rifampin (strong CYP3A and P-gp inducer) 600 mg daily. "
             "Taletrectinib exposure was unchanged by famotidine."]}


class FakeBackend:
    """Answers with whatever the test puts in `reply`: a string is sent as the model wrote it,
    a dict as JSON. glm-5.3-flash on Ollama's cloud ignores format=<schema> and answers in
    lines, so both shapes have to be read."""

    def __init__(self, reply):
        self.reply = reply
        self.asked = []

    def complete(self, system, user):
        self.asked.append((system, user))
        return self.reply if isinstance(self.reply, str) else json.dumps(self.reply)


def test_a_reply_is_read_as_lines_or_as_json():
    assert L.parse_reply("3 | CYP3A4 | substrate | inferred | strong") == [
        {"sentence": 3, "gene": "CYP3A4", "role": "substrate", "basis": "inferred",
         "strength": "strong"}]
    # the model may echo the sentence before the fields; the last fields still win
    assert L.parse_reply("[0] Taletrectinib AUC fell (CYP3A inducer) | CYP3A5 | substrate") == [
        {"sentence": 0, "gene": "CYP3A5", "role": "substrate", "basis": "", "strength": ""}]
    assert L.parse_reply('{"rows": [{"sentence": 1, "gene": "CYP2C9", "role": "inhibitor"}]}') == [
        {"sentence": 1, "gene": "CYP2C9", "role": "inhibitor"}]
    # prose, a heading and a refusal are not rows
    assert L.parse_reply("NONE") == []
    assert L.parse_reply("2. The label says CYP3A4 is involved in its metabolism.") == []
    assert L.parse_reply("Here are the rows:\n| gene | role |") == []


def test_only_the_sentences_the_patterns_refused_go_to_the_model():
    rows = L.extract(LABEL["clinical_pharmacology"][0], "taletrectinib", other_names={"rifampin"})
    assert [(r["gene"], r["role"]) for r in rows] == [("CYP3A4", "substrate")]   # pattern row
    cands = L.candidates(LABEL, "taletrectinib", rows)
    # the sentence the pattern converted is not offered again; the famotidine one names no actor
    assert len(cands) == 1
    sentence, genes, section = cands[0]
    assert "rifampin" in sentence and genes == ["CYP3A4", "CYP3A5", "ABCB1"]
    assert section == "clinical_pharmacology"


def test_the_model_turns_a_coadministration_clause_into_a_substrate_row():
    cands = L.candidates(LABEL, "taletrectinib", [])
    back = FakeBackend("1 | CYP3A4 | substrate | inferred | -")
    rows = L.llm_rows("taletrectinib", cands, make_backend_fn=lambda: back)
    assert len(rows) == 1
    r = rows[0]
    assert (r["gene"], r["role"], r["basis"], r["pattern"]) == (
        "CYP3A4", "substrate", "inferred", "llm")
    assert (r["kind"], r["strength"], r["setting"]) == ("enzyme", None, "clinical")
    assert "rifampin" in r["quote"]
    # the prompt carries the drug and the genes each sentence names
    assert "taletrectinib" in back.asked[0][0].lower()
    assert "CYP3A4" in back.asked[0][1]


def test_a_gene_the_sentence_does_not_name_is_dropped():
    cands = L.candidates(LABEL, "taletrectinib", [])
    counts = {}
    back = FakeBackend("0 | CYP2D6 | substrate | inferred | -\n"      # gene not in sentence 0
                       "99 | CYP3A4 | substrate | stated | -\n"       # no sentence 99
                       "0 | CYP3A4 | cofactor | stated | -\n"         # not a role
                       "1 | ABCB1 | inhibitor | stated | -")           # kept
    rows = L.llm_rows("taletrectinib", cands, make_backend_fn=lambda: back, counts=counts)
    assert [(r["gene"], r["role"]) for r in rows] == [("ABCB1", "inhibitor")]
    assert counts["llm_gene_not_in_sentence"] == 1
    assert counts["llm_bad_sentence"] == 1
    assert counts["llm_bad_role"] == 1


def test_a_label_the_model_answers_nothing_for_is_counted():
    """A model that refuses breaks no other rule, so without this counter a run whose model
    answered NONE for half its labels looked like a corpus with nothing to say."""
    counts = {}
    rows = L.llm_rows("taletrectinib", L.candidates(LABEL, "taletrectinib", []),
                      make_backend_fn=lambda: FakeBackend("NONE"), counts=counts)
    assert rows == [] and counts["llm_no_rows"] == 1
    counts = {}
    L.llm_rows("taletrectinib", L.candidates(LABEL, "taletrectinib", []),
               make_backend_fn=lambda: FakeBackend("1 | CYP3A4 | substrate | inferred | -"),
               counts=counts)
    assert "llm_no_rows" not in counts


def test_a_failed_call_is_counted_and_gives_no_rows():
    class Broken:
        def complete(self, *a):
            raise RuntimeError("no route to host")

    counts = {}
    rows = L.llm_rows("taletrectinib", L.candidates(LABEL, "taletrectinib", []),
                      make_backend_fn=Broken, counts=counts)
    assert rows == [] and counts["llm_failed"] == 1


def test_the_cache_is_keyed_by_label_version_prompt_and_model(tmp_path):
    key = L.cache_key(LABEL, "taletrectinib", "glm-5.3-flash")
    assert key == f"abc-123|4|v{L.PROMPT_VERSION}|glm-5.3-flash"
    assert L.cache_key({**LABEL, "version": 5}, "taletrectinib", "glm-5.3-flash") != key
    assert L.cache_key(LABEL, "taletrectinib", "qwen3.8-27b") != key
    # a second run reads the cache and asks nothing
    cands = L.candidates(LABEL, "taletrectinib", [])
    back = FakeBackend("0 | CYP3A4 | substrate | stated | -")
    counts = {}
    first = L.llm_pass([("taletrectinib", key, cands)], tmp_path,
                       make_backend_fn=lambda: back, workers=1, counts=counts)
    assert len(first) == 1 and len(back.asked) == 1 and counts["llm_cached"] == 0
    again = L.llm_pass([("taletrectinib", key, cands)], tmp_path,
                       make_backend_fn=lambda: back, workers=1, counts=counts)
    assert again == first and len(back.asked) == 1 and counts["llm_cached"] == 1


def test_a_salt_of_the_name_is_the_same_ingredient():
    assert L._base_name("clopidogrel bisulfate") == "clopidogrel"
    assert L._base_name("metoprolol succinate") == "metoprolol"
    assert L._base_name("esomeprazole magnesium") == "esomeprazole"
    assert L._base_name("ibuprofen") == "ibuprofen"
    # a name that is itself a salt word is not eaten
    assert L._base_name("sodium") == "sodium"


def test_the_fullest_label_of_an_ingredient_is_the_one_read():
    thin = {"openfda": {"generic_name": ["IBUPROFEN"]}, "drug_interactions": ["Ask a doctor."]}
    full = {"openfda": {"generic_name": ["IBUPROFEN"]},
            "clinical_pharmacology": ["Ibuprofen is metabolized by CYP2C9. " * 20]}
    assert L.prose_length(full) > L.prose_length(thin)

    class Session:
        def get(self, *a, **k):
            class R:
                status_code = 200

                @staticmethod
                def json():
                    return {"results": [thin, full]}

                @staticmethod
                def raise_for_status():
                    return None
            return R()

    assert L.label_for(Session(), "ibuprofen", delay=0) is full


def test_metabolite_subject_is_the_drug():
    """A prodrug's label states the substrate fact about what it forms. The enzyme that forms a
    metabolite of this drug acts on this drug, so the row belongs to the drug and is marked."""
    text = ("Subsequent metabolism results in formation of the active metabolite, a thiol "
            "derivative of clopidogrel. The active metabolite is formed mostly by CYP2C19 with "
            "contribution from several other CYP enzymes, including CYP1A2, CYP2B6 and CYP3A.")
    counts = {}
    rows = L.extract(text, "clopidogrel", other_names={"ketoconazole"}, counts=counts)
    assert counts["via_metabolite"] == 1
    assert {r["gene"] for r in rows} == {"CYP2C19", "CYP1A2", "CYP2B6", "CYP3A4", "CYP3A5"}
    assert {r["role"] for r in rows} == {"substrate"}
    assert {r["subject"] for r in rows} == {"metabolite"}


def test_enumeration_tail_stops_at_another_drug():
    """'including CYP3A4' after another drug's name is that drug's clause, not this one's."""
    text = ("Clopidogrel is metabolized by CYP2C19, and ketoconazole inhibits other enzymes, "
            "including CYP3A4.")
    rows = L.extract(text, "clopidogrel", other_names={"ketoconazole"}, counts={})
    assert [(r["gene"], r["role"]) for r in rows] == [("CYP2C19", "substrate")]


def test_a_metabolite_of_another_drug_is_refused():
    """'The active metabolite of ketoconazole' names another KB drug, so the sentence is not
    about this one however the subject reads."""
    text = ("Telmisartan was studied with ketoconazole. The active metabolite of ketoconazole "
            "is formed by CYP3A4.")
    counts = {}
    rows = L.extract(text, "telmisartan", other_names={"ketoconazole"}, counts=counts)
    assert rows == []


def test_a_short_synonym_does_not_make_every_sentence_name_another_drug():
    """The KB carries one- and two-letter synonyms ('f', 'd', 'ac'). Read as substrings they
    sit inside almost every sentence, which used to switch off the pronoun-subject lane and
    cut every enumeration tail at offset 0."""
    other = {"f", "d", "ac", "li", "met", "rifampin", "ethinyl estradiol"}
    assert L.names_in("The active metabolite is formed by CYP2C19.", other) == set()
    assert L.names_in("Given with rifampin, exposure fell.", other) == {"rifampin"}
    assert L.names_in("Ethinyl estradiol was unchanged.", other) == {"ethinyl estradiol"}
    # a whole word that happens to be a short synonym is still below the length floor
    assert L.names_in("Dose was 5 mg ac.", other) == set()


def test_the_metabolite_sentence_of_a_prodrug_label_yields_every_gene_it_names():
    """clopidogrel's label, which produced nothing before the whole-word name test: the
    subject is a metabolite, the verb is 'formed by', and the rest of the genes sit in an
    'including' tail."""
    text = ("Subsequent metabolism of the 2-oxo-clopidogrel intermediate metabolite results "
            "in formation of the active metabolite, a thiol derivative of clopidogrel. "
            "The active metabolite is formed mostly by CYP2C19 with contribution from "
            "several other CYP enzymes, including CYP1A2, CYP2B6 and CYP3A.")
    counts = {}
    rows = L.extract(text, "clopidogrel", other_names={"f", "d", "ac", "met", "mat", "li"},
                     section="clinical_pharmacology", counts=counts)
    assert {r["gene"] for r in rows} == {"CYP2C19", "CYP1A2", "CYP2B6", "CYP3A4", "CYP3A5"}
    assert {r["role"] for r in rows} == {"substrate"}
    assert {r["subject"] for r in rows} == {"metabolite"}
    assert "pronoun_unresolved" not in counts


def test_the_api_key_never_reaches_an_error_message():
    """requests puts the whole request URL, query string and all, in its error message, and
    the key rides in that query string."""
    key = "SECRETKEY123"
    msg = ("400 Client Error: Bad Request for url: https://api.fda.gov/drug/label.json"
           f"?search=x&limit=25&api_key={key}")
    hidden = L._hide_key(msg, key)
    assert key not in hidden and "api_key=***" in hidden
    # also when the caller has no key of its own to match against
    assert "api_key=***" in L._hide_key(msg, "")


def test_a_name_openfda_cannot_parse_ends_that_name_and_not_the_run():
    class Rejecting:
        def get(self, *a, **k):
            class R:
                status_code = 400

                def raise_for_status(self):
                    raise AssertionError("must not be reached")
            return R()

    counts = {}
    assert L.label_for(Rejecting(), "N~3~-cyclopropyl-N~4~'-(cyclopropylmethyl)",
                       delay=0, counts=counts) is None
    assert counts["bad_query"] == 1


def test_a_multi_word_name_is_searched_as_it_reads():
    """requests encodes the query string, so percent-encoding the name here as well sent
    openfda.generic_name:"protamine%2520sulfate", which matches nothing."""
    assert L._phrase("protamine sulfate") == '"protamine sulfate"'
    # only what would break the phrase is taken out
    assert L._phrase('odd "name" here') == '"odd  name  here"'

    seen = {}

    class Recording:
        def get(self, url, params=None, **k):
            seen.update(params or {})

            class R:
                status_code = 200

                def raise_for_status(self):
                    pass

                def json(self):
                    return {"results": []}
            return R()

    L.label_for(Recording(), "protamine sulfate", delay=0)
    assert seen["search"] == 'openfda.generic_name:"protamine sulfate"'
    assert "%" not in seen["search"]


def test_an_unfinished_pass_does_not_replace_a_complete_snapshot(tmp_path, monkeypatch):
    """A 500 from openFDA on one name once ended a pass at 1,510 of 6,790 names, and its 228
    rows were written over a complete 10,287-row snapshot of the same day."""
    import json as _json
    from datetime import date as _date
    good = tmp_path / f"openfda-labels-{_date.today().isoformat()}.json"
    good.write_text(_json.dumps({"rows": [{"drug": "whole", "gene": "CYP3A4"}]}), encoding="utf-8")

    class Failing:
        def get(self, *a, **k):
            class R:
                status_code = 500

                def raise_for_status(self):
                    raise AssertionError("must not be reached")
            return R()

    monkeypatch.setattr(L, "_RETRIES", 1)
    monkeypatch.setattr(L.requests, "Session", lambda: Failing())
    import pharmacolib.open_actors as _oa          # download() imports it inside the call
    monkeypatch.setattr(_oa, "kb_index", lambda: ({}, {}))
    payload = L.download(["aspirin"], tmp_path, timeout=1, delay=0)
    assert payload["counts"]["server_error"] == 1 and payload["counts"]["incomplete"] is True
    # the complete snapshot is untouched, and the partial sits beside it
    assert _json.loads(good.read_text())["rows"][0]["drug"] == "whole"
    assert (tmp_path / f"openfda-labels-{_date.today().isoformat()}.partial.json").is_file()
    # and the partial is never read as the newest
    assert L.latest(tmp_path)["rows"][0]["drug"] == "whole"
