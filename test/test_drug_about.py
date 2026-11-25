"""drug_about: the checks on the LLM's summary, and that a drug page's About and Reference
values and a model's Documentation carry no unattributed DrugBank prose — only numbers with
units from DrugBank's PK fields, and the summary drug_about wrote. (Quoting DrugBank, CC BY-NC
4.0, needs its id, link and licence; these sections do not quote it.)"""
from pathlib import Path

import yaml

from pharmacolib import drug_about as da
from pharmacolib.docs import build

DB_TEXT = ["Phenacetin is an analgesic and antipyretic drug formerly widely used for the relief "
           "of pain and fever in many countries of the world"]
FACTS = {"drugbank_status_groups": ["approved", "withdrawn"],
         "wikidata": {"qid": "Q419175", "conditions_treated": ["type 2 diabetes mellitus"]}}


def _ans(*texts, status="withdrawn"):
    return {"status": status, "sentences": [{"question": q, "text": t, "basis": []}
                                            for q, t in zip("ABB", texts)]}


def test_numbers_only_from_fact_names_and_no_drugbank_wording():
    kept, notes = da.check(_ans("Used for type 2 diabetes mellitus.",
                                "Withdrawn in 1983 for kidney damage.",
                                "It was formerly widely used for the relief of pain and fever in "
                                "many countries."), FACTS, DB_TEXT)
    assert [s["text"] for s in kept] == ["Used for type 2 diabetes mellitus."]
    assert any("1983" in n for n in notes) and any("8 words" in n for n in notes)


def test_a_status_contradicting_drugbank_drops_the_status_sentence():
    kept, notes = da.check(_ans("Used for pain.", "It is widely used worldwide.",
                                status="investigational"),
                           {"drugbank_status_groups": ["approved"]}, [])
    assert [s["question"] for s in kept] == ["A"] and "contradicts" in notes[0]


def _drug(tmp_path, about):
    d = tmp_path / "drug_x"
    (d / "sources").mkdir(parents=True)
    (d / "sources" / da.ABOUT_FILE).write_text(yaml.safe_dump(about))
    return d


def test_label_cites_wikidata_or_flags_unverified(tmp_path):
    e = {"drug": "x", "text": "X treats pain.", "verified": True, "sources": ["Wikidata"],
         "wikidata": {"qid": "Q1", "url": "https://www.wikidata.org/wiki/Q1"},
         "written_by": {"model": "m"}}
    assert "[Wikidata Q1](https://www.wikidata.org/wiki/Q1)" in da.markdown(_drug(tmp_path, e))
    e2 = {**e, "verified": False, "wikidata": None, "sources": ["general knowledge"]}
    assert "Unverified" in da.markdown(_drug(tmp_path / "b", e2))


def test_modelica_block_is_inserted_once_and_refreshed(tmp_path):
    d = _drug(tmp_path, {"drug": "x", "text": 'X treats "pain".', "verified": False,
                         "written_by": {"model": "m"}, "sources": ["general knowledge"]})
    mo = tmp_path / "M.mo"
    mo.write_text('model M\n  annotation (Documentation(info = "<html><body><h3>ModelCard</h3>'
                  '</body></html>"));\nend M;\n')
    assert da.apply_to_mo(mo, d) and not da.apply_to_mo(mo, d)
    t = mo.read_text()
    assert t.count("drug-about -->") == 2 and "&quot;pain&quot;" in t and '"pain"' not in t
    bare = tmp_path / "P.mo"
    bare.write_text("model P\n  extends M;\nend P;\n")
    assert da.apply_to_mo(bare, d) and "annotation (Documentation" in bare.read_text()


def test_reference_values_are_numbers_with_units_only():
    vd = "Volume of distribution is about 0.9L/kg. 10 to 20% of the drug is bound to red cells."
    assert build._rv_numbers(vd, build._RV_FIELDS[0][2], None) == ["0.9 L/kg"]
    pb = "The binding to plasma proteins is low (ranging from 10% to 25%)."
    assert build._rv_numbers(pb, "%", None) == ["10–25 %"]
    ab = "A 75mg dose is 50% absorbed. A meal decreases the AUC by 57%."
    assert build._rv_numbers(ab, "%", r"bioavailab|absorb") == ["50 %"]
