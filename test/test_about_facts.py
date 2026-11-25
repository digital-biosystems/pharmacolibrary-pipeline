"""The About summary's new facts (routes, absorption, Wikipedia lead, blood-level monitoring) and
the checks that keep the summary to them."""
from pathlib import Path

import yaml

from pharmacolib import about_facts as af
from pharmacolib import drug_about as da
from pharmacolib import tdm_list

XML = """<drug><products>
<product><route>Intravenous</route><form>Injection, powder, for solution</form></product>
<product><route>Intravenous</route><form>Injection, solution</form></product>
<product><route>Oral</route><form>Capsule</form></product>
<product><route>Intravenous; Oral</route><form>Powder</form></product>
<product><route>Other</route><form/></product>
<product><route>Not applicable</route><form/></product>
</products><dosages><dosage><form/><route>Oral</route></dosage></dosages></drug>"""

LEAD = ("Vancomycin is a glycopeptide antibiotic used to treat certain bacterial infections. "
        "It is given intravenously for MRSA. Blood levels may be measured to determine the "
        "correct dose. When taken orally, it is poorly absorbed.")


def _drug(tmp_path, *, xml=XML, absorption="Poorly absorbed from the gastrointestinal tract.",
          wiki=True, qid="Q1"):
    d = tmp_path / "drug_vancomycin"
    (d / "sources").mkdir(parents=True)
    if xml is not None:
        (d / "sources" / "drugbank.xml").write_text(xml)
    (d / "sources" / "drugbank.yaml").write_text(yaml.safe_dump({"absorption": absorption}))
    (d / "sources" / "wikidata.yaml").write_text(yaml.safe_dump({"qid": qid}))
    if wiki:
        (d / "sources" / "wikipedia.yaml").write_text(yaml.safe_dump({
            "title": "Vancomycin", "lead": LEAD, "wikidata_id": qid,
            "url": "https://en.wikipedia.org/wiki/Vancomycin?oldid=1", "revision_id": 1}))
    return d


def test_routes_and_forms_are_counted_from_the_structured_fields(tmp_path):
    adm = af.drugbank_routes(_drug(tmp_path))
    assert adm["routes"] == ["intravenous", "oral"]            # 'Other', 'Not applicable' dropped
    assert adm["forms"][0] == "capsule" or "injection, powder, for solution" in adm["forms"]


def test_absorption_is_a_flag_not_text(tmp_path):
    assert af.oral_absorption(_drug(tmp_path)) == "poor"
    assert af.oral_absorption(_drug(tmp_path / "b", absorption="Well absorbed after oral dosing.")) == "good"
    assert af.oral_absorption(_drug(tmp_path / "c", absorption="Varies.")) == ""


def test_route_detection_and_injection_covers_injectable_routes():
    assert af.detect_routes("Given by IV infusion or taken orally.") == {"intravenous", "oral"}
    assert af.detect_routes("The device is positive.") == set()
    assert af.route_allowed("injection", {"intravenous"})
    assert not af.route_allowed("oral", {"intravenous"})


def test_a_wikipedia_lead_of_another_item_is_not_used(tmp_path):
    d = _drug(tmp_path)
    assert af.wikipedia(d)["lead"] == LEAD
    (d / "sources" / "wikidata.yaml").write_text(yaml.safe_dump({"qid": "Q999"}))
    assert af.wikipedia(d) == {}


def test_monitoring_needs_the_curated_list_or_wikipedia_not_papers_alone(tmp_path, monkeypatch):
    monkeypatch.setattr(tdm_list, "TDM_FILE", tmp_path / "none.yaml")    # not the repo's list
    d = _drug(tmp_path)
    assert tdm_list.wiki_statement(LEAD).startswith("Blood levels may be measured")
    # Wikipedia alone is enough
    assert af.sheet(d)["monitoring"]["basis"] == ["wikipedia"]
    # the curated list adds its practice
    listing = {"vancomycin": {"status": "curated", "practice": "routine"}}
    m = tdm_list.monitoring_fact(d, listing=listing)
    assert m["basis"] == ["curated list", "wikipedia"] and m["practice"] == "routine"
    # papers alone make a candidate, which says nothing
    d2 = _drug(tmp_path / "x", wiki=False)
    cand = {"vancomycin": {"status": "candidate", "evidence": {"papers": {"n_title": 9}}}}
    assert tdm_list.monitoring_fact(d2, listing=cand) == {}


def test_scan_counts_title_and_abstract_mentions(tmp_path):
    d = _drug(tmp_path)
    pp = d / "papers"
    pp.mkdir()
    for stem, title, ab in (("A_2020", "Therapeutic drug monitoring of vancomycin", ""),
                            ("B_2021", "A trial", "We used AUC-guided dosing."),
                            ("C_2019", "Another trial", "Nothing relevant.")):
        (pp / f"{stem}_metadata.yaml").write_text(yaml.safe_dump(
            {"title": title, "abstract": ab, "year": stem[-4:], "pmid": "1"}))
    r = tdm_list.scan_papers(d)
    assert (r["n_papers"], r["n_title"], r["n_abstract"]) == (3, 1, 2)
    assert r["examples"][0]["stem"] == "A_2020"               # a title match first
    assert not tdm_list.is_candidate(r)
    assert tdm_list.is_candidate({"n_papers": 10, "n_title": 3, "n_abstract": 3})


# ── the checks ───────────────────────────────────────────────────────────────────────────

FACTS = {"drugbank_status_groups": ["approved"],
         "wikidata": {"qid": "Q424027", "conditions_treated": ["endocarditis"]},
         "administration": {"routes": ["intravenous", "oral"]}, "oral_absorption": "poor",
         "monitoring": {"basis": ["curated list"], "practice": "routine"},
         "wikipedia_lead": LEAD}


def _ans(*pairs, status="in_use"):
    return {"status": status, "sentences": [{"question": q, "text": t, "basis": []} for q, t in pairs]}


def test_the_four_slots_are_kept_and_shown_in_reading_order():
    kept, notes = da.check(_ans(
        ("B", "It is widely used in hospitals."),
        ("D", "Drug concentrations in the blood are checked to pick the dose."),
        ("C", "It is given by vein for severe infections and swallowed for gut infections, "
              "where it is poorly taken up."),
        ("A", "A glycopeptide antibiotic for serious bacterial infections.")), FACTS, [])
    assert [k["question"] for k in kept] == ["A", "C", "D", "B"] and not notes


def test_a_route_outside_the_drugs_routes_is_dropped():
    f = {**FACTS, "administration": {"routes": ["oral"]}, "wikipedia_lead": ""}
    kept, notes = da.check(_ans(("C", "It is given by injection into a vein.")), f, [])
    assert not kept and "intravenous" in notes[0]


def test_monitoring_without_a_fact_and_absorption_without_a_fact_are_dropped():
    f = {k: v for k, v in FACTS.items() if k not in ("monitoring", "oral_absorption", "wikipedia_lead")}
    kept, notes = da.check(_ans(("D", "Blood levels are measured."),
                                ("C", "It is given by mouth and is poorly absorbed.")), f, [])
    assert not kept
    assert any("no monitoring fact" in n for n in notes) and any("absorption" in n for n in notes)


def test_wikipedia_wording_may_not_be_copied():
    kept, notes = da.check(_ans(("D", "Blood levels may be measured to determine the correct dose of it.")),
                           FACTS, [])
    assert not kept and "8 words" in notes[0]


def test_a_drug_without_a_wikidata_item_gets_no_route_or_monitoring_sentence():
    f = {**FACTS, "wikidata": None}
    kept, notes = da.check(_ans(("A", "An antibiotic."), ("C", "It is given by vein.")), f, [])
    assert [k["question"] for k in kept] == ["A"]


def test_over_long_summaries_lose_their_last_sentences():
    long = " ".join(["word"] * 70)
    kept, notes = da.check(_ans(("A", long), ("C", long), ("B", "It is used.")), FACTS, [])
    assert sum(len(k["text"].split()) for k in kept) <= da.MAX_WORDS and any("over" in n for n in notes)


def test_provenance_names_wikipedia_with_its_licence_and_the_other_sources():
    e = {"drug": "x", "text": "t", "verified": True, "written_by": {"model": "m"},
         "wikidata": {"qid": "Q1", "url": "https://www.wikidata.org/wiki/Q1"},
         "wikipedia": {"url": "https://en.wikipedia.org/wiki/X?oldid=2"},
         "sources": ["Wikidata", "Wikipedia", "DrugBank routes and dosage forms",
                     "WHO ATC classification", "TDM list"]}
    md, html = da.label_line(e)
    assert "[Wikidata Q1](https://www.wikidata.org/wiki/Q1), [Wikipedia](https://en.wikipedia.org/wiki/X?oldid=2) (CC BY-SA 4.0)" in md
    assert "DrugBank's routes and dosage forms" in md and "list of drugs whose blood levels are measured" in md
    assert ", the WHO ATC classification and" in md and "not checked by a person" in md


def test_a_route_one_stray_product_carries_is_noise(tmp_path):
    xml = ("<drug>" + "<route>Intravenous</route>" * 4 + "<route>Subcutaneous</route>" * 3
           + "<route>Subcutaneous; Topical</route></drug>")
    assert af.drugbank_routes(_drug(tmp_path, xml=xml))["routes"] == ["intravenous", "subcutaneous"]
    one = "<drug><route>Oral</route></drug>"
    assert af.drugbank_routes(_drug(tmp_path / "b", xml=one))["routes"] == ["oral"]


def test_a_place_not_in_the_facts_is_dropped_but_the_eu_from_ema_is_fine():
    f = {**FACTS, "ema": {"eu_products_by_status": {"Authorised": 2}}}
    kept, notes = da.check(_ans(("B", "It is widely used and sold in the United States.")), f, [])
    assert not kept and "United States" in notes[0]
    kept, _ = da.check(_ans(("B", "It is authorised in the European Union.")), f, [])
    assert len(kept) == 1
