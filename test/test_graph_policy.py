"""export.graph_policy + literature.license.text_class (tier 2): which paper
text a public export carries, on a synthetic collect() result — no KB, no database."""
from __future__ import annotations

from pharmacolib.export import graph_policy as gp
from pharmacolib.literature.license import text_class


def test_text_class():
    assert text_class("cc-by") == "redistribute"
    assert text_class("cc-by-nc-sa") == "redistribute"
    assert text_class("cc0") == "redistribute"
    assert text_class("public-domain") == "redistribute"
    assert text_class("cc-by-nd") == "redistribute-nd"
    assert text_class("cc-by-nc-nd", "gold") == "redistribute-nd"
    assert text_class("publisher-specific-oa") == "cite"
    assert text_class("other-oa", "bronze") == "cite"
    assert text_class("unknown", "gold") == "cite"          # open access, licence not recorded
    assert text_class(None, "green") == "cite"
    assert text_class("unknown", "closed") == "closed"
    assert text_class("unknown") == "closed"
    assert text_class("none", "closed") == "closed"
    assert text_class(None) == "closed"


def _paper(key, lic, oa=None):
    return {"key": key, "stem": key, "props": {"key": key, "license": lic, "oa_status": oa}}


def _chunk(key, paper, kind="fulltext"):
    return {"key": key, "paper": paper, "props": {"key": key, "kind": kind, "text": f"text of {key}"}}


def _g():
    """Three papers: OPEN (cc-by), CITE (publisher OA), SHUT (closed). One record per paper,
    one parameter per record, citing a passage, a table cell and a quote."""
    g = {k: [] for k in (
        "atc", "categories", "papers", "tables", "chunks", "chunk_tables", "compounds",
        "records", "parameters", "qcodes", "evidence", "reported_in", "checks", "genes",
        "for_gene", "modifies", "driven_by", "driven_by_paper", "models", "emitted_as",
        "simulations", "claims", "based_on", "screened", "measures", "of_compound",
        "figures", "chunk_figures", "drug_chunks", "claim_text", "guidelines",
        "guideline_chunks", "annotations", "annotation_chunks", "references")}
    g["slug"] = "drug_x"
    g["papers"] = [_paper("OPEN", "cc-by", "gold"), _paper("CITE", "publisher-specific-oa", "bronze"),
                   _paper("SHUT", "unknown", None)]
    for p in ("OPEN", "CITE", "SHUT"):
        g["chunks"] += [_chunk(f"{p}|abs", p, "abstract"), _chunk(f"{p}|res", p),
                        _chunk(f"{p}|other", p), _chunk(f"{p}|cap", p, "caption"),
                        _chunk(f"{p}|chart", p, "chart")]
        g["chunks"][-1]["props"]["license"] = g["papers"][["OPEN", "CITE", "SHUT"].index(p)]["props"]["license"]
        g["chunk_figures"].append({"a": f"{p}|chart", "b": f"{p}|figure_1", "props": {}})
        g["tables"].append({"key": f"{p}|t1", "paper": p, "props": {
            "key": f"{p}|t1", "label": "Table 1", "caption": "PK estimates", "text": "CL | 5", "note": "n"}})
        g["chunk_tables"].append({"a": f"{p}|cap", "b": f"{p}|t1", "props": {}})
        g["figures"].append({"key": f"{p}|figure_1", "paper": p, "image": "x.png", "props": {
            "key": f"{p}|figure_1", "number": 1, "image": "extracted/x.png", "title": "conc-time",
            "chart_type": "line", "x_axis": "Time (h)", "y_axis": "Concentration (mg/L)", "license": "unknown"}})
        g["records"].append({"key": f"r{p}", "paper": p, "label": "PK", "props": {"key": f"r{p}"}})
        g["parameters"].append({"key": f"r{p}#0", "record": f"r{p}", "props": {
            "key": f"r{p}#0", "value": 5.0, "quote": "CL was 5 L/h"}})
        g["evidence"] += [
            {"a": f"r{p}#0", "target": "Chunk", "b": f"{p}|res", "props": {"kind": "prose"}},
            {"a": f"r{p}#0", "target": "Table", "b": f"{p}|t1",
             "props": {"kind": "table_cell", "cell_text": "5", "column_header": "CL"}},
            {"a": f"r{p}#0", "target": "Chunk", "b": f"{p}|other",
             "props": {"kind": "quote", "quote": "CL was 5 L/h"}},
        ]
        g["checks"].append({"a": f"r{p}", "b": "c1", "props": {}})
        g["emitted_as"].append({"a": f"r{p}", "b": f"m{p}", "props": {}})
        g["models"].append({"props": {"model_id": f"m{p}"}})
        g["simulations"].append({"model": f"m{p}", "props": {}})
        g["screened"].append({"a": p, "b": "drug_x", "props": {}})
        g["references"].append({"a": p, "id": f"ref{p}", "props": {}})
    for p in g["papers"]:
        p["props"].update(title=f"Paper {p['key']}", year=2020, authors="A B; C D; E F; G H",
                          journal="J Pharm", doi=f"10.1/{p['key'].lower()}")
    g["drug_chunks"] = [{"key": "db|1", "source": "drugbank", "props": {
        "text": "DrugBank prose", "url": "https://go.drugbank.com/drugs/DB00001"}}]
    g["claims"] = [{"props": {"key": "drug_x|about|0", "text": "X is a drug."}},
                   {"props": {"key": "drug_x|about|1", "text": "X is approved."}}]
    g["based_on"] = [{"a": "drug_x|about|0", "b": "drugbank", "props": {}},
                     {"a": "drug_x|about|1", "b": "ema", "props": {}}]
    return g


def test_demo_keeps_closed_papers_as_cited_values_without_text():
    out, rep = gp.apply_text_policy(_g(), "demo")
    assert {p["key"] for p in out["papers"]} == {"OPEN", "CITE", "SHUT"}
    assert {r["key"] for r in out["records"]} == {"rOPEN", "rCITE", "rSHUT"}
    assert rep["papers_dropped"] == 0 and rep["records_dropped"] == 0
    shut = next(p for p in out["papers"] if p["key"] == "SHUT")["props"]
    assert shut["citation"] == "A B; C D; E F; et al. (2020) Paper SHUT. J Pharm. https://doi.org/10.1/shut"
    # its only text is the pipeline's: chart reading and snapshot; no passage, table, abstract or quote
    assert {c["key"] for c in out["chunks"] if c["paper"] == "SHUT" and c["props"]["kind"] != "snapshot"} \
        == {"SHUT|chart"}
    assert not [t for t in out["tables"] if t["paper"] == "SHUT"]
    ev = [e for e in out["evidence"] if e["a"] == "rSHUT#0"]
    assert all(e["target"] == "Paper" and e["b"] == "SHUT" and e["props"]["text_withheld"] for e in ev)
    assert all("quote" not in e["props"] for e in ev)
    assert next(e for e in ev if e["props"]["kind"] == "table_cell")["props"]["cell_text"] == "5"
    assert "quote" not in next(p for p in out["parameters"] if p["key"] == "rSHUT#0")["props"]
    assert {m["props"]["model_id"] for m in out["models"]} == {"mOPEN", "mCITE", "mSHUT"}


def test_chart_readings_ship_as_pipeline_text_for_every_paper():
    for policy in ("demo", "open"):
        out, rep = gp.apply_text_policy(_g(), policy, wording=_wording("the plot"))
        charts = {c["paper"]: c["props"] for c in out["chunks"] if c["props"]["kind"] == "chart"}
        assert set(charts) == {"OPEN", "CITE", "SHUT"} and rep["chart_chunks_kept"] == 3
        assert charts["SHUT"]["license"] == gp.PIPELINE_LICENSE
        assert charts["SHUT"]["paper_license"] == "unknown" and charts["SHUT"]["open_text"]
        assert {(e["a"], e["b"]) for e in out["chunk_figures"]} >= {("SHUT|chart", "SHUT|figure_1")}
        fig = next(f for f in out["figures"] if f["paper"] == "SHUT")["props"]
        assert fig["title"] == "the plot" and "image" not in fig
        assert fig["license"] == gp.PIPELINE_LICENSE


def test_drugbank_text_ships_with_attribution():
    out, _ = gp.apply_text_policy(_g(), "demo", drugbank_release="5.1, exported 2026-03-05")
    attr = out["drug_chunks"][0]["props"]["attribution"]
    assert "DrugBank 5.1, exported 2026-03-05" in attr and "does not allow redistribution" in attr
    assert "CC BY-NC" not in attr
    assert attr.endswith("source: https://go.drugbank.com/drugs/DB00001")
    assert out["drug_chunks"][0]["props"]["text"] == "DrugBank prose"
    claims = {c["props"]["key"]: c["props"] for c in out["claims"]}
    assert "DrugBank" in claims["drug_x|about|0"]["attribution"]
    assert "attribution" not in claims["drug_x|about|1"]           # based on EMA only


def test_demo_keeps_only_cited_passages_and_cc_abstracts():
    out, _ = gp.apply_text_policy(_g(), "demo")
    keys = {c["key"] for c in out["chunks"] if c["props"]["kind"] not in ("chart", "snapshot")}
    # cited passages and quote passages, captions of cited tables, the CC paper's abstract
    assert keys == {"OPEN|res", "OPEN|other", "OPEN|cap", "OPEN|abs",
                    "CITE|res", "CITE|other", "CITE|cap"}
    tables = {t["key"]: t["props"] for t in out["tables"]}
    assert set(tables) == {"OPEN|t1", "CITE|t1"}
    assert all("text" not in t and "note" not in t and t["caption"] for t in tables.values())
    assert all("image" not in f["props"] for f in out["figures"])
    # the cell value and the quote ship for open-access papers
    cell = [e for e in out["evidence"] if e["props"]["kind"] == "table_cell"]
    assert all(e["props"]["cell_text"] == "5" for e in cell)
    assert all(p["props"]["quote"] for p in out["parameters"] if p["key"] != "rSHUT#0")


def test_uncited_text_never_ships():
    g = _g()
    g["evidence"] = [e for e in g["evidence"] if e["props"]["kind"] != "quote"]
    out, _ = gp.apply_text_policy(g, "demo")
    assert "OPEN|other" not in {c["key"] for c in out["chunks"]}
    assert "CITE|abs" not in {c["key"] for c in out["chunks"]}      # cite class: no abstract


def test_open_policy_keeps_closed_papers_as_facts_only():
    out, _ = gp.apply_text_policy(_g(), "open")
    assert {p["key"] for p in out["papers"]} == {"OPEN", "CITE", "SHUT"}
    assert {r["key"] for r in out["records"]} == {"rOPEN", "rCITE", "rSHUT"}
    keys = {c["key"] for c in out["chunks"] if c["props"]["kind"] != "chart"}
    assert {"OPEN|res", "OPEN|other", "OPEN|abs", "OPEN|cap"} <= keys
    assert not any(k.startswith(("CITE", "SHUT")) for k in keys)
    shut = [e for e in out["evidence"] if e["a"] == "rSHUT#0"]
    assert all(e["target"] == "Paper" and e["b"] == "SHUT" and e["props"]["text_withheld"] for e in shut)
    assert all("quote" not in e["props"] for e in shut)
    assert next(e for e in shut if e["props"]["kind"] == "table_cell")["props"]["cell_text"] == "5"
    assert "quote" not in next(p for p in out["parameters"] if p["key"] == "rSHUT#0")["props"]


def test_policy_does_not_mutate_its_input():
    g = _g()
    gp.apply_text_policy(g, "demo")
    assert g == _g()


def test_notice_authors_are_cut_to_three():
    from pharmacolib.export.graph_export_filtered import _authors
    assert _authors("A B; C D; E F; G H; et al.") == "A B; C D; E F; et al."
    assert _authors(["A", "B"]) == "A; B"
    assert _authors(None) == "—"


def _closed_record(g):
    r = next(r for r in g["records"] if r["paper"] == "SHUT")
    r["props"].update(domain="pk", parameterization="apparent", population_label="adults",
                      status="extracted", dosing_evidence="Patients were randomized to 75 mg.",
                      model_statement="The model characterized the inhibition.")
    return r


def test_demo_gives_a_closed_record_a_snapshot_with_its_value_and_doi():
    g = _g()
    _closed_record(g)
    next(p for p in g["papers"] if p["key"] == "SHUT")["props"].update(
        doi="10.1/x", year=2020, authors=["Smith J", "Doe A"])
    q = next(p for p in g["parameters"] if p["record"] == "rSHUT")["props"]
    q.update(name="CL", value="12", unit_verbatim="L/h", quote="never this sentence")
    out, rep = gp.apply_text_policy(g, "demo")
    snaps = [c for c in out["chunks"] if c["props"]["kind"] == "snapshot"]
    assert [c["paper"] for c in snaps] == ["SHUT"] and rep["snapshots"] == 1
    p = snaps[0]["props"]
    assert p["text"].startswith("Smith et al. 2020 has a popPK record (apparent) for x. Population: adults. Values: CL = 12 L/h.")
    assert "Status: extracted." in p["text"] and "Table 1" in p["text"]
    assert p["text"].endswith("https://doi.org/10.1/x") and p["url"] == "https://doi.org/10.1/x"
    assert "never this sentence" not in p["text"]
    assert p["license"] == gp.PIPELINE_LICENSE and p["paper_license"] == "unknown"
    assert p["open_text"] is True and p["record"] == "rSHUT"
    assert "PK estimates" not in p["text"]                       # the number, not the caption


def test_a_snapshot_caps_its_parameters_and_the_open_tier_has_none():
    g = _g()
    _closed_record(g)
    base = next(p for p in g["parameters"] if p["record"] == "rSHUT")
    g["parameters"] += [{"key": f"rSHUT#{i}", "record": "rSHUT",
                         "props": {"key": f"rSHUT#{i}", "name": f"P{i}", "value": str(i)}}
                        for i in range(1, gp.SNAPSHOT_MAX_PARAMETERS + 3)]
    assert base
    out, _ = gp.apply_text_policy(g, "demo")
    text = next(c for c in out["chunks"] if c["props"]["kind"] == "snapshot")["props"]["text"]
    assert "and 3 more" in text
    out, rep = gp.apply_text_policy(g, "open")
    assert rep["snapshots"] == 0
    assert not [c for c in out["chunks"] if c["props"]["kind"] == "snapshot"]


def test_sentences_copied_onto_records_and_screenings_follow_the_rule_for_quotes():
    for policy in ("demo", "open"):
        g = _g()
        _closed_record(g)
        for r in g["records"]:
            r["props"]["dosing_evidence"] = "Patients were randomized to 75 mg."
        g["screened"] = [{"a": k, "b": "drug_x", "props": {"domain": "poppk", "relevance": 7,
                                                           "reason": "copied from the paper"}}
                         for k in ("OPEN", "SHUT")]
        out, rep = gp.apply_text_policy(g, policy)
        recs = {r["key"]: r["props"] for r in out["records"]}
        assert "dosing_evidence" not in recs["rSHUT"] and "model_statement" not in recs["rSHUT"]
        # the open tier has no cited excerpts, so a publisher-OA paper loses its sentence as well
        assert recs["rOPEN"]["dosing_evidence"]
        assert rep["record_text_dropped"] == (2 if policy == "demo" else 3)
        sc = {e["a"]: e["props"] for e in out["screened"]}
        assert "reason" not in sc["SHUT"] and sc["SHUT"]["relevance"] == 7
        assert sc["OPEN"]["reason"]


def test_interpretation_flags_of_a_closed_paper_do_not_ship():
    g = _g()
    for r in g["records"]:
        r["props"]["interpretation_flags"] = ['implicit units: the text states: "a sentence"']
    out, _ = gp.apply_text_policy(g, "demo")
    recs = {r["key"]: r["props"] for r in out["records"]}
    assert "interpretation_flags" not in recs["rSHUT"] and recs["rOPEN"]["interpretation_flags"]


def test_a_snapshot_skips_a_value_it_does_not_have_and_names_a_scenario():
    g = _g()
    r = _closed_record(g)
    r["props"]["scenario"] = "between"
    q = next(p for p in g["parameters"] if p["record"] == "rSHUT")["props"]
    q.update(name="Frel", value=None)
    out, _ = gp.apply_text_policy(g, "demo")
    text = next(c for c in out["chunks"] if c["props"]["kind"] == "snapshot")["props"]["text"]
    assert "Frel" not in text and "None" not in text and "scenario between" in text


def test_a_parameter_quote_is_dropped_by_its_papers_class_without_a_quote_edge():
    g = _g()
    next(p for p in g["parameters"] if p["record"] == "rSHUT")["props"]["quote"] = "a sentence"
    g["evidence"] = [e for e in g["evidence"] if e["props"]["kind"] != "quote"]
    out, _ = gp.apply_text_policy(g, "demo")
    assert "quote" not in next(p for p in out["parameters"] if p["record"] == "rSHUT")["props"]


def _with_empty_closed_paper(chart=False):
    g = _g()
    g["papers"].append(_paper("IDLE", "unknown"))
    g["screened"].append({"a": "IDLE", "b": "drug_x", "props": {"domain": "poppk"}})
    g["references"].append({"a": "IDLE", "id": "ref1", "props": {}})
    if chart:
        g["chunks"].append(_chunk("IDLE|chart", "IDLE", "chart"))
        g["figures"].append({"key": "IDLE|figure_1", "paper": "IDLE", "image": "x.png",
                             "props": {"key": "IDLE|figure_1", "number": 1}})
        g["chunk_figures"].append({"a": "IDLE|chart", "b": "IDLE|figure_1", "props": {}})
    return g


def test_demo_leaves_out_a_closed_paper_with_no_value_and_no_chart_reading():
    out, rep = gp.apply_text_policy(_with_empty_closed_paper(), "demo")
    assert "IDLE" not in {p["key"] for p in out["papers"]} and rep["papers_dropped_empty"] == 1
    assert not [e for e in out["screened"] if e["a"] == "IDLE"]
    assert not [r for r in out["references"] if r["a"] == "IDLE"]
    assert "SHUT" in {p["key"] for p in out["papers"]}


def test_demo_keeps_a_closed_paper_for_its_chart_reading_and_open_keeps_every_paper():
    out, _ = gp.apply_text_policy(_with_empty_closed_paper(chart=True), "demo")
    assert "IDLE" in {p["key"] for p in out["papers"]}
    assert "IDLE|chart" in {c["key"] for c in out["chunks"]}
    out, rep = gp.apply_text_policy(_with_empty_closed_paper(), "open")
    assert "IDLE" in {p["key"] for p in out["papers"]} and rep["papers_dropped_empty"] == 0


def test_overlap_guard_finds_a_closed_papers_words_but_not_a_snapshot_or_a_cell():
    g = _g()
    sentence = " ".join(f"word{i}" for i in range(30))
    next(c for c in g["chunks"] if c["key"] == "SHUT|res")["props"]["text"] = "before " + sentence + " after"
    _closed_record(g)
    out, _ = gp.apply_text_policy(g, "demo")
    assert gp.closed_text_overlaps(g, out) == []
    rec = next(r for r in out["records"] if r["key"] == "rSHUT")
    rec["props"]["reviewer_summary"] = "As the paper says, " + " ".join(f"word{i}" for i in range(3, 20))
    found = gp.closed_text_overlaps(g, out)
    assert len(found) == 1 and found[0].startswith("Record.reviewer_summary of SHUT")
    # a run shorter than the limit is a term, not a copy
    rec["props"]["reviewer_summary"] = " ".join(f"word{i}" for i in range(3, 3 + gp.OVERLAP_WORDS - 1))
    assert gp.closed_text_overlaps(g, out) == []


def test_long_labels_of_a_closed_paper_are_cut_or_left_out_and_short_ones_stay():
    long = " ".join(f"word{i}" for i in range(gp.OVERLAP_WORDS + 5))
    for policy in ("demo", "open"):
        g = _g()
        _closed_record(g)
        rec = next(r for r in g["records"] if r["key"] == "rSHUT")
        rec["props"].update(biomarker=long, population="healthy adults", n_subjects=long,
                            scenario="reference")
        par = next(p for p in g["parameters"] if p["key"] == "rSHUT#0")
        par["props"].update(label_verbatim=long, value_expression="9.33 * (BSA/1.73)0.75 * e0.13",
                            name="clearance")
        g["screened"][-1]["props"].update(population=long, final_table_hint="Table 1. PK", is_poppk=True)
        out, rep = gp.apply_text_policy(g, policy)
        rec = next(r for r in out["records"] if r["key"] == "rSHUT")
        assert rec["props"]["biomarker"].endswith("…") and "word10" in rec["props"]["biomarker"]
        assert "word11" not in rec["props"]["biomarker"]
        assert rec["props"]["population"] == "healthy adults"
        assert "n_subjects" not in rec["props"]
        par = next(p for p in out["parameters"] if p["key"] == "rSHUT#0")
        assert "label_verbatim" not in par["props"]
        # a formula is mostly numbers: data, not a sentence
        assert par["props"]["value_expression"].startswith("9.33") and par["props"]["name"] == "clearance"
        scr = next(e for e in out["screened"] if e["a"] == "SHUT")
        assert "final_table_hint" not in scr["props"] and scr["props"]["is_poppk"] is True
        assert scr["props"]["population"].endswith("…")
        assert rep["labels_changed"] >= 4


def test_a_long_entry_of_a_label_list_is_left_out_and_a_long_species_is_cut():
    long = " ".join(f"word{i}" for i in range(gp.OVERLAP_WORDS + 5))
    for policy in ("demo", "open"):
        g = _g()
        _closed_record(g)
        rec = next(r for r in g["records"] if r["key"] == "rSHUT")
        rec["props"].update(residual_error=["proportional error, plasma=0.0911", f"{long}=11.2"], scenario="reference")
        g["screened"][-1]["props"].update(species=long)
        out, rep = gp.apply_text_policy(g, policy)
        rec = next(r for r in out["records"] if r["key"] == "rSHUT")
        assert rec["props"]["residual_error"] == ["proportional error, plasma=0.0911"]
        scr = next(e for e in out["screened"] if e["a"] == "SHUT")
        assert scr["props"]["species"].endswith("…") and "word11" not in scr["props"]["species"]
        assert rep["labels_changed"] >= 2


def test_a_long_parameter_symbol_of_a_closed_paper_is_left_out():
    long = " ".join(f"word{i}" for i in range(gp.OVERLAP_WORDS + 5))
    g = _g()
    _closed_record(g)
    next(p for p in g["parameters"] if p["key"] == "rSHUT#0")["props"].update(symbol=long)
    out, _ = gp.apply_text_policy(g, "open")
    assert "symbol" not in next(p for p in out["parameters"] if p["key"] == "rSHUT#0")["props"]


def test_long_labels_of_a_paper_that_may_be_quoted_are_untouched():
    long = " ".join(f"word{i}" for i in range(gp.OVERLAP_WORDS + 5))
    g = _g()
    next(r for r in g["records"] if r["key"] == "rOPEN")["props"]["biomarker"] = long
    next(p for p in g["parameters"] if p["key"] == "rOPEN#0")["props"]["label_verbatim"] = long
    out, _ = gp.apply_text_policy(g, "demo")
    assert next(r for r in out["records"] if r["key"] == "rOPEN")["props"]["biomarker"] == long
    assert next(p for p in out["parameters"] if p["key"] == "rOPEN#0")["props"]["label_verbatim"] == long


def test_snapshot_leaves_out_a_scenario_slug_made_of_the_papers_words():
    long = "_".join(f"word{i}" for i in range(gp.OVERLAP_WORDS + 5))
    g = _g()
    _closed_record(g)
    next(r for r in g["records"] if r["key"] == "rSHUT")["props"]["scenario"] = long
    out, _ = gp.apply_text_policy(g, "demo")
    snap = next(c for c in out["chunks"] if c["props"].get("kind") == "snapshot" and c["paper"] == "SHUT")
    assert "word3" not in snap["props"]["text"]
    assert "scenario" not in snap["props"]["text"]


def test_overlap_guard_counts_words_so_numbers_and_identifiers_pass():
    sentence = "values " + " ".join(f"{i}.5" for i in range(30))
    slug = "_".join(f"word{i}" for i in range(30))
    g = _g()
    next(c for c in g["chunks"] if c["key"] == "SHUT|res")["props"]["text"] = \
        sentence + " " + " ".join(f"word{i}" for i in range(30))
    _closed_record(g)
    out, _ = gp.apply_text_policy(g, "demo")
    rec = next(r for r in out["records"] if r["key"] == "rSHUT")
    rec["props"].update(reviewer_summary=sentence, scenario=slug, uid=slug)
    assert gp.closed_text_overlaps(g, out) == []


def test_cross_check_disagreements_of_a_closed_paper_do_not_ship_but_their_count_does():
    g = _g()
    _closed_record(g)
    next(r for r in g["records"] if r["key"] == "rSHUT")["props"].update(
        disagreements=["parameters[the paper's own long label]: 1 vs 2"], n_disagreements=1)
    out, _ = gp.apply_text_policy(g, "demo")
    props = next(r for r in out["records"] if r["key"] == "rSHUT")["props"]
    assert "disagreements" not in props and props["n_disagreements"] == 1


def test_a_known_licence_beats_a_missing_one_and_the_stricter_of_two_wins():
    assert gp.merge_licences({("other-oa", "green", "s"), (None, None, None)})[0] == "other-oa"
    assert gp.merge_licences({("cc-by", "gold", "s"), ("unknown", "green", None)})[0] == "cc-by"
    assert gp.merge_licences({(None, "green", None), (None, None, None)})[1] == "green"
    assert gp.merge_licences({("cc-by", "gold", "s"), ("none", "closed", "s")})[0] == "none"
    assert gp.merge_licences({("cc-by", "gold", "s"), ("publisher-specific-oa", "green", "s")})[0] == "publisher-specific-oa"
    assert gp.merge_licences({(None, None, None)}) is None


def test_overlap_guard_passes_a_list_of_one_genes_alleles():
    alleles = " ".join(f"CYP3A4.{i}" for i in range(2, 30))
    g = _g()
    next(c for c in g["chunks"] if c["key"] == "SHUT|res")["props"]["text"] = alleles
    _closed_record(g)
    out, _ = gp.apply_text_policy(g, "demo")
    next(r for r in out["records"] if r["key"] == "rSHUT")["props"]["reviewer_summary"] = alleles
    assert gp.closed_text_overlaps(g, out) == []


def test_snapshot_does_not_join_the_population_to_the_drug_name():
    g = _g()
    _closed_record(g)
    next(r for r in g["records"] if r["key"] == "rSHUT")["props"]["population_label"] = "children after surgery"
    out, _ = gp.apply_text_policy(g, "demo")
    snap = next(c for c in out["chunks"] if c["props"].get("kind") == "snapshot" and c["paper"] == "SHUT")
    assert ". Population: children after surgery" in snap["props"]["text"]


def test_a_merged_column_header_of_a_closed_paper_does_not_ship_but_a_short_one_does():
    slab = " / ".join(f"word{i}" for i in range(gp.OVERLAP_WORDS + 3))
    g = _g()
    _closed_record(g)
    for e in g["evidence"]:
        if e["a"] == "rSHUT#0" and e["props"].get("kind") == "table_cell":
            e["props"]["column_header"] = slab
        if e["a"] == "rOPEN#0" and e["props"].get("kind") == "table_cell":
            e["props"]["column_header"] = slab
    out, _ = gp.apply_text_policy(g, "demo")
    shut = next(e for e in out["evidence"] if e["a"] == "rSHUT#0" and e["props"].get("kind") == "table_cell")
    assert "column_header" not in shut["props"] and "cell_text" in shut["props"]
    opened = next(e for e in out["evidence"] if e["a"] == "rOPEN#0" and e["props"].get("kind") == "table_cell")
    assert opened["props"]["column_header"] == slab


def _wording(title="plot of drug level", notes=None, source_title="conc-time", source_notes=None):
    row = {"model": "m", "prompt": 2}
    row.update({k: v for k, v in (("title", title), ("notes", notes)) if v})
    return {gp.wording_sha(source_title, source_notes): row}


def test_a_figure_without_a_redistribution_licence_ships_its_rewrite_and_a_rebuilt_chunk():
    for policy in ("demo", "open"):
        out, rep = gp.apply_text_policy(_g(), policy, wording=_wording())
        figs = {f["paper"]: f["props"] for f in out["figures"]}
        charts = {c["paper"]: c["props"] for c in out["chunks"] if c["props"]["kind"] == "chart"}
        for paper in ("SHUT", "CITE"):
            assert figs[paper]["title"] == "plot of drug level"
            assert figs[paper]["wording"] == "llm_brief" and figs[paper]["wording_model"] == "m"
            text = charts[paper]["text"]
            assert text == "Chart: line. Title: plot of drug level. X axis: Time (h). Y axis: Concentration (mg/L)."
            assert charts[paper]["wording"] == "llm_brief" and charts[paper]["n_char"] == len(text)
        # an open paper keeps its wording and is not rebuilt
        assert figs["OPEN"]["title"] == "conc-time" and "wording" not in figs["OPEN"]
        assert charts["OPEN"]["text"] == "text of OPEN|chart" and "wording" not in charts["OPEN"]
        assert rep["figures_rewritten"] == 2 and rep["chart_chunks_rebuilt"] == 2


def test_a_figure_field_with_no_rewrite_is_left_out_never_the_original():
    out, rep = gp.apply_text_policy(_g(), "open")
    fig = next(f for f in out["figures"] if f["paper"] == "SHUT")["props"]
    assert "title" not in fig and fig["wording"] == "withheld"
    chart = next(c for c in out["chunks"] if c["key"] == "SHUT|chart")["props"]
    assert "conc-time" not in chart["text"] and chart["wording"] == "withheld"
    assert rep["figure_fields_withheld"] == 2


def test_a_chart_chunk_with_no_figure_or_nothing_to_say_is_left_out_on_a_closed_paper():
    g = _g()
    g["chunk_figures"] = [e for e in g["chunk_figures"] if e["a"] != "SHUT|chart"]
    out, rep = gp.apply_text_policy(g, "open", wording=_wording())
    assert "SHUT|chart" not in {c["key"] for c in out["chunks"]} and rep["chart_chunks_dropped"] == 1
    g = _g()
    next(f for f in g["figures"] if f["paper"] == "SHUT")["props"].update(x_axis=None, y_axis=None)
    out, rep = gp.apply_text_policy(g, "open")
    assert "SHUT|chart" not in {c["key"] for c in out["chunks"]}


def test_a_long_axis_of_a_closed_figure_is_cut_and_its_chunk_rebuilt():
    long = " ".join(f"word{i}" for i in range(gp.OVERLAP_WORDS + 5))
    g = _g()
    fig = next(f for f in g["figures"] if f["paper"] == "SHUT")["props"]
    del fig["title"]
    fig["y_axis"] = long
    out, _ = gp.apply_text_policy(g, "open")
    fig = next(f for f in out["figures"] if f["paper"] == "SHUT")["props"]
    assert fig["y_axis"].endswith("…") and fig["wording"] == "cut"
    assert next(c for c in out["chunks"] if c["key"] == "SHUT|chart")["props"]["wording"] == "cut"


def test_every_row_of_a_paper_carries_its_short_citation_and_doi_else_pmid():
    assert gp.source_props({"stem": "Hines_2020_2", "doi": "10.1/x", "pmid": "9"}) == {"cite": "Hines_2020", "doi": "10.1/x"}
    assert gp.source_props({"stem": "Funck-Brentano_1991", "pmid": "9"}) == {"cite": "Funck-Brentano_1991", "pmid": "9"}
    g = _g()
    for p in g["papers"]:
        p["props"]["doi"] = f"10.1/{p['key']}"
    out, _ = gp.apply_text_policy(g, "open", wording=_wording())
    for rows in (out["chunks"], out["figures"], out["tables"], out["records"]):
        assert rows
        for r in rows:
            assert r["props"]["cite"] == r["paper"] and r["props"]["doi"] == f"10.1/{r['paper']}"


def test_guard_searches_figures_and_chart_chunks_of_a_closed_paper():
    run = " ".join(f"word{i}" for i in range(gp.OVERLAP_WORDS + 2))
    g = _g()
    next(c for c in g["chunks"] if c["key"] == "SHUT|res")["props"]["text"] = run
    out, _ = gp.apply_text_policy(g, "open", wording=_wording(title=run))
    found = gp.closed_text_overlaps(g, out)
    assert any(x.startswith("Figure.title of SHUT") for x in found)
    assert any(x.startswith("Chunk.text of SHUT") for x in found)
