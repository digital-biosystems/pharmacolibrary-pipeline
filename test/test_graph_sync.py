"""export.graph_sync: what the graph says about a value's evidence, read from a drug's files.

The fixture is a one-paper drug whose Table 3 has Lanke_2019's layout (tolvaptan): base and
final estimates, then a bootstrap mean, 5th and 95th percentile under one spanning header —
and a CL/F stored as 13.4, the 95th percentile, citing all five cells. No database: collect()
and statements() are pure; the hooks must stay silent when no graph is configured. A second
fixture adds DrugBank prose, ClinPGx annotations, figures and a reference list."""
import json

import pytest
import yaml

from pharmacolib import paths
from pharmacolib.export import graph_sync as gs
from pharmacolib.pk import table_semantics as ts
from pharmacolib.export import sqlite as sx

PAD = (" The analysis included all adult patients enrolled in the phase 2 and phase 3 studies, "
       "with sampling at steady state.")
TEI = f"""<TEI xmlns="http://www.tei-c.org/ns/1.0"><text><body>
<div><head>| INTRODUC TI ON</head><p>Tolvaptan is a selective vasopressin antagonist.{PAD}</p></div>
<div><head>3. Results</head><p>The absorption rate constant ka was 3.5 1/h in the final
model.{PAD}</p></div>
<div><head>Pharmacodynamics</head><p>The EC50 was 2.7 mg/L for the effect on urine
osmolality.{PAD}</p></div>
<figure type="table" xml:id="tbl-3"><head>Table 3. Summary of Pop PK Model Parameter Estimates
and Bootstrap Results</head><table>
<row><cell></cell><cell></cell><cell></cell><cell cols="3">Bootstrap Value (n = 1000)</cell></row>
<row><cell>Parameter</cell><cell>Base Model Estimates Mean %RSE</cell>
<cell>Final Model Estimates Mean (%RSE)</cell><cell>Mean Estimate</cell>
<cell>5th Percentile</cell><cell>95th Percentile</cell></row>
<row><cell>CL/F (L/h)</cell><cell>11.4</cell><cell>12.6</cell><cell>12.7</cell><cell>11.8</cell>
<cell>13.4</cell></row>
</table></figure>
</body></text></TEI>"""
ROW = [f"tbl-3:row2:col{c}" for c in range(1, 6)]


def _write(path, data):
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(data if isinstance(data, str) else yaml.safe_dump(data, allow_unicode=True),
                    encoding="utf-8")


@pytest.fixture(autouse=True)
def _local_profile(monkeypatch):
    """These tests cover everything the graph can hold: the local build (publish_profile).
    test_public_graph_holds_no_drugbank covers the public one."""
    monkeypatch.setenv("PHARMACOLIB_PROFILE", "local")


@pytest.fixture
def drug_dir(tmp_path):
    d = tmp_path / "drugs" / "drug_testvaptan"
    _write(d / "manifest.yaml", {"generic_name": "testvaptan", "drugbank_id": "DB00000",
                                 "categories": ["Cytochrome P-450 CYP3A4 Substrates"]})
    _write(d / "papers" / "Lanke_2019_metadata.yaml", {
        "title": "Population PK of testvaptan", "year": "2019", "doi": "https://doi.org/10.1/X",
        "pmid": "123", "license": "cc-by", "abstract": "Testvaptan population PK was described "
        "by a one-compartment model with first-order absorption." + PAD})
    param = lambda name, value, source, **kw: {"name": name, "parameter_id": "Q27",
                                               "value": value, "unit_verbatim": "L/h",
                                               "source": source, "link_method": "exact", **kw}
    _write(d / "papers" / "_interpretv2.yaml", {"Lanke_2019": {
        "population": "adults", "status": "extracted", "parameters": [
            param("CL/F", "13.4", ROW),                              # the 95th percentile
            param("CL/F", "12.6", ["tbl-3:row2:col1"]),              # a legacy locator
            param("ka", "3.5", "Lanke_2019:results_prose"),
            param("V/F", "9.99", "Lanke_2019:other_prose")]}})       # printed nowhere
    _write(d / "papers" / "_validatev2.yaml", {"Lanke_2019": {"scholar_validation": {
        "provisional_status": "extracted", "route_to": "engineer_replication",
        "checks": [{"id": "C0_has_structural_params", "status": "pass"}]}}})
    _write(d / "papers" / "_interpretpd.yaml", {"Lanke_2019::OSM": {
        "model_family": "emax", "driver": {"kind": "pk_record", "pk_stem": "Lanke_2019"},
        "response": {"name": "Urine osmolality"}, "parameters": [{
            "parameter_name": "EC50", "parameter_id": "Q321", "value": "2.7",
            "quote": "The EC50 was 2.7 mg/L", "source": "Lanke_2019:pdv3"}]}})
    _write(d / "papers" / "_validatepd.yaml", {"Lanke_2019::OSM": {"pd_validation": {
        "provisional_status": "extracted", "route_to": "engineer_exposure_response"}}})
    _write(d / "papers" / "_pk_relevance.yaml", {"Lanke_2019": {
        "verdict": "relevant", "relevant": True, "relevance": 9, "reason": "a popPK model"}})
    _write(d / "extracted" / "Lanke_2019_extracted.tei.xml", TEI)
    return d


@pytest.fixture
def g(drug_dir):
    return gs.collect(drug_dir)


def _edges(g, suffix):
    return [e for e in g["evidence"] if e["a"].endswith(suffix)]


def test_cell_evidence_names_the_column_the_value_came_from(g):
    edges = _edges(g, "Lanke_2019#0")
    assert [e["props"]["locator"] for e in edges] == [f"row2:col{c}" for c in range(1, 6)]
    hit = [e["props"] for e in edges if e["props"].get("value_match")]
    assert len(hit) == 1 and hit[0]["locator"] == "row2:col5"
    assert hit[0]["column_role"] == "alternative" and hit[0]["method"] == "cited_cell"
    assert "95th Percentile" in hit[0]["column_header"]
    final = next(e["props"] for e in edges if e["props"]["locator"] == "row2:col2")
    assert final["column_role"] == "estimate" and "Final Model" in final["column_header"]
    # the row's other cells are context for the cell that holds 13.4, not contradictions
    rest = [e["props"] for e in edges if e["props"]["locator"] != "row2:col5"]
    assert {p["method"] for p in rest} == {"cited_row_context"}
    assert all("value_match" not in p and "verified" not in p for p in rest)
    s = gs.summarize(g)
    assert s["params_from_non_estimate_column"] == 1
    assert s["non_estimate_examples"] == ["drug_testvaptan|pk|Lanke_2019#0"]


def test_value_not_in_the_cited_cell_is_found_in_the_cited_table(g):
    edges = _edges(g, "Lanke_2019#1")
    cited = next(e["props"] for e in edges if e["props"]["method"] == "cited_cell")
    assert cited["value_match"] is False
    found = next(e["props"] for e in edges if e["props"]["method"] == "value_in_cited_table")
    assert found["locator"] == "row2:col2" and found["verified"] is True
    assert found["column_role"] == "estimate"


def test_prose_value_links_the_passage_or_only_the_paper(g):
    (ka,) = _edges(g, "Lanke_2019#2")
    assert ka["target"] == "Chunk" and ka["props"]["section_type"] == "results"
    assert ka["props"]["verified"] is True
    (vf,) = _edges(g, "Lanke_2019#3")
    assert vf["target"] == "Paper" and vf["props"]["verified"] is False
    assert vf["b"] == "10.1/x"                     # DOI, normalised: the paper's key


def test_pd_quote_found_and_pd_status_read_per_record(g):
    (ec50,) = _edges(g, "Lanke_2019::OSM#0")
    assert ec50["target"] == "Chunk" and ec50["props"]["method"] == "quote_in_chunk"
    assert ec50["props"]["verified"] is True
    pd = next(r for r in g["records"] if r["label"] == "PD")
    assert pd["props"]["status"] == "extracted"
    assert pd["props"]["route_to"] == "engineer_exposure_response"
    assert g["driven_by"] == [{"a": pd["key"], "b": "drug_testvaptan|pk|Lanke_2019",
                               "props": {"kind": "pk_record"}}]


def test_drug_rows_reads_pd_status_by_uid(drug_dir):
    rows = sx.drug_rows(drug_dir)
    status = {r["domain"]: (r["status"], r["route_to"]) for r in rows["records"]}
    assert status == {"pk": ("extracted", "engineer_replication"),
                      "pd": ("extracted", "engineer_exposure_response")}


def test_paper_text_carries_its_licence_and_section_type(g):
    kinds = {c["props"]["kind"] for c in g["chunks"]}
    assert {"fulltext", "abstract"} <= kinds
    assert all(c["props"]["license"] == "cc-by" and c["props"]["open_text"] for c in g["chunks"])
    types = {c["props"]["section"]: c["props"]["section_type"] for c in g["chunks"]
             if c["props"]["kind"] == "fulltext"}
    assert types["| INTRODUC TI ON"] == "introduction" and types["3. Results"] == "results"
    assert types["Pharmacodynamics"] == "results"   # a subsection of Results
    assert g["screened"][0]["props"]["domain"] == "pk"
    assert g["categories"] == ["Cytochrome P-450 CYP3A4 Substrates"]


@pytest.mark.parametrize("heading,expected", [
    ("| INTRODUC TI ON", "introduction"), ("Accepted Article", "other"), (None, "other"),
    ("2.3 Population pharmacokinetic analysis", "methods"), ("RESULTS AND DISCUSSION", "results")])
def test_section_type(heading, expected):
    assert gs.section_type("fulltext", heading) == expected


def test_subsections_take_the_type_of_their_major_heading(tmp_path):
    # Lanke_2019's layout: GROBID writes 'Methods' and 'Results' as empty divs of their own,
    # and the same subsection heading recurs under both
    divs = ["Introduction", "Methods", "Pop PK Modeling", "Covariate Model Building", "Results",
            "Population Pharmacokinetic Modeling", "Base Model", "Covariate Model Building",
            "Discussion", "Conclusions", "Declaration of Conflicting Interests"]
    tei = tmp_path / "x_extracted.tei.xml"
    tei.write_text('<TEI xmlns="http://www.tei-c.org/ns/1.0"><text><body>' + "".join(
        f"<div><head>{h}</head><p>text</p></div>" for h in divs) + "</body></text></TEI>")
    assert [t for _, t in gs._tei_section_types(tei)] == [
        "introduction", "methods", "methods", "methods", "results", "results", "results",
        "results", "discussion", "conclusion", "backmatter"]


@pytest.mark.parametrize("text,hit", [
    ("cl/f was 5.36 l/h", True), ("cl/f was 5,36 l/h", True),
    ("cl/f was 15.36 l/h", False), ("cl/f was 5.361 l/h", False)])
def test_value_pattern_matches_the_printed_number_only(text, hit):
    assert bool(gs._value_re("5.36").search(gs._norm(text))) is hit


@pytest.mark.parametrize("cell,value,hit", [
    ("1,350", "1350", True), ("1,350", "1.35", True), ("51,721 (47)", "51721", True),
    ("1,350", "135", False), ("0.26", "0.26", True), ("0.26", "1.53", False)])
def test_a_comma_number_matches_either_reading(cell, value, hit):
    assert any(gs._same_number(r, value) for r in gs._readings(ts.number(cell) or {})) is hit


def test_input_hash_follows_the_files(drug_dir):
    h = gs.input_hash(drug_dir)
    assert gs.input_hash(drug_dir) == h
    _write(drug_dir / "papers" / "_reviewv2.yaml", {"Lanke_2019::reference": {"review": {}}})
    assert gs.input_hash(drug_dir) != h


def test_every_delete_is_scoped_to_the_drug(g):
    for cypher, params in gs.statements(g, "h"):
        if "DELETE" in cypher:
            assert "$slug" in cypher, cypher
            assert params["slug"] == "drug_testvaptan"


def test_hooks_are_silent_without_a_graph(drug_dir, monkeypatch, tmp_path, capsys):
    monkeypatch.delenv("PK_GRAPH_URI", raising=False)
    monkeypatch.setattr(paths, "LOCAL_CONFIG", tmp_path / "absent.json")
    assert gs.config() is None
    assert gs.sync_drug_safe(drug_dir) is None
    assert capsys.readouterr().out == ""


def test_config_from_the_local_file(monkeypatch, tmp_path):
    monkeypatch.delenv("PK_GRAPH_URI", raising=False)
    monkeypatch.delenv("PK_GRAPH_PASSWORD", raising=False)
    secret = tmp_path / "pw"
    secret.write_text("s3cret\n")
    local = tmp_path / "local.json"
    local.write_text(json.dumps({"graph": {"uri": "bolt://localhost:7688",
                                           "password_file": str(secret)}}))
    monkeypatch.setattr(paths, "LOCAL_CONFIG", local)
    cfg = gs.config()
    assert cfg["uri"] == "bolt://localhost:7688" and cfg["password"] == "s3cret"
    assert cfg["user"] == "neo4j" and cfg["database"] == "neo4j"


# ── what else the graph holds: DrugBank, ClinPGx, figures, references ─────────

BACK = """<back><div type="references"><listBibl>
<biblStruct><analytic><title level="a">Effects of CYP3A4 inhibition on testvaptan exposure</title>
</analytic><monogr><title level="j">Br J Clin Pharmacol</title><imprint><date type="published"
when="2012"/></imprint></monogr><idno type="DOI">10.1111/J.1365-2125.2011.04114.X</idno></biblStruct>
<biblStruct><analytic><title level="a">Grapefruit juice and the pharmacokinetics of testvaptan
</title></analytic><monogr><title level="j">Eur J Clin Pharmacol</title><imprint><date
type="published" when="2011"/></imprint></monogr></biblStruct>
<biblStruct><analytic><title level="a">Population PK of testvaptan</title></analytic><monogr>
<imprint><date when="2019"/></imprint></monogr><idno type="DOI">10.1/X</idno></biblStruct>
</listBibl></div></back>"""
CHART = {"is_chart": True, "chart_type": "scatter", "source_image": "Lanke_2019_figure_1.png",
         "title": "Observed versus predicted testvaptan concentrations",
         "x_axis": {"title": "Predicted", "unit": "ng/mL"}, "y_axis": [{"title": "Observed"}],
         "series": [{"name": "all"}], "number_data_points": 120}
CLINICAL = ("Clinical Annotation ID\tVariant/Haplotypes\tGene\tLevel of Evidence\tScore\t"
            "Phenotype Category\tDrug(s)\tPhenotype(s)\tURL\n"
            "1001\tCYP3A5*1, CYP3A5*3\tCYP3A5\t1A\t120\tMetabolism/PK\ttestvaptan\t\t\n"
            "1002\trs123\tABCB1\t3\t2\tEfficacy\ttestvaptan\t\t\n")
ALLELES = ("Clinical Annotation ID\tGenotype/Allele\tAnnotation Text\n"
           "1001\t*3/*3\tPatients with the *3/*3 genotype may have increased testvaptan exposure.\n")


@pytest.fixture
def clinpgx(tmp_path, monkeypatch):
    root = tmp_path / "clinpgx"
    _write(root / "guidelineAnnotations" / "PA100.json", json.dumps({"guideline": {
        "id": "PA100", "name": "CPIC guideline for testvaptan and CYP3A5", "source": "CPIC",
        "relatedChemicals": [{"name": "Testvaptan"}], "relatedGenes": [{"symbol": "CYP3A5"}],
        "recommendation": True, "summaryMarkdown": {"html": "<p>Reduce the testvaptan starting "
                                                            "dose in CYP3A5 normal metabolizers.</p>"},
        "textMarkdown": {"html": "<table><tr><td>CYP3A5 poor metabolizer</td><td>Standard dose"
                                 "</td></tr></table>"}}}))
    _write(root / "clinicalAnnotations" / "clinical_annotations.tsv", CLINICAL)
    _write(root / "clinicalAnnotations" / "clinical_ann_alleles.tsv", ALLELES)
    monkeypatch.setattr(gs.ksql, "CLINPGX", root)
    gs._clinpgx_index.cache_clear()
    gs._clinpgx_stamp.cache_clear()
    yield root
    gs._clinpgx_index.cache_clear()
    gs._clinpgx_stamp.cache_clear()


@pytest.fixture
def rich(drug_dir, clinpgx):
    _write(drug_dir / "manifest.yaml", {"generic_name": "testvaptan", "drugbank_id": "DB00000"})
    _write(drug_dir / "sources" / "drugbank.yaml", {
        "drugbank_id": "DB00000",
        "mechanism_of_action": "Testvaptan is a selective vasopressin V2-receptor antagonist "
                               "[A1234,L5678].",
        "clearance": "Testvaptan is eliminated almost entirely by non-renal routes."})
    _write(drug_dir / "sources" / "about_llm.yaml", {"verified": True, "sentences": [{
        "question": "A", "text": "Testvaptan blocks the V2 receptor.",
        "basis": ["drugbank.mechanism_of_action", "wikidata.description"]}]})
    _write(drug_dir / "extracted" / "Lanke_2019_extracted.tei.xml",
           TEI.replace("</body></text>", "</body>" + BACK + "</text>"))
    (drug_dir / "extracted" / "Lanke_2019_figure_1.png").write_bytes(b"\x89PNG")
    (drug_dir / "extracted" / "Lanke_2019_figure_2.png").write_bytes(b"\x89PNG")
    _write(drug_dir / "extracted" / "Lanke_2019_figure_1_chart_data.json", json.dumps(CHART))
    return gs.collect(drug_dir)


def test_drugbank_prose_hangs_off_the_drug_and_backs_its_claim(rich):
    by = {c["props"]["section"]: c for c in rich["drug_chunks"]}
    assert set(by) == {"mechanism_of_action", "clearance"}
    moa = by["mechanism_of_action"]["props"]
    assert "[A1234" not in moa["text"] and moa["license"] == gs.DRUGBANK_LICENSE
    assert moa["url"] == "https://go.drugbank.com/drugs/DB00000"
    assert rich["claim_text"] == [{"a": "drug_testvaptan|about|0", "b": by["mechanism_of_action"]["key"],
                                   "props": {"field": "mechanism_of_action"}}]


def test_public_graph_holds_no_drugbank(rich, drug_dir, monkeypatch):
    monkeypatch.setenv("PHARMACOLIB_PROFILE", "public")
    pub = gs.collect(drug_dir)
    assert pub["drug_chunks"] == [] and pub["claim_text"] == []
    assert pub["claims"] == [] and pub["categories"] == []      # the claim rested on DrugBank
    assert pub["drug"].get("groups") is None and pub["drug"]["drugbank_id"] == "DB00000"


def test_clinpgx_guideline_and_strong_clinical_annotations_only(rich):
    assert [r["id"] for r in rich["guidelines"]] == ["PA100"]
    assert [r["id"] for r in rich["annotations"]] == ["1001"]          # level 3 is left out
    assert {"CYP3A5"} <= set(rich["genes"])
    texts = " ".join(c["props"]["text"] for c in rich["guideline_chunks"])
    assert "starting dose" in texts and "CYP3A5 poor metabolizer | Standard dose" in texts
    (ann,) = rich["annotation_chunks"]
    assert "*3/*3" in ann["props"]["text"] and ann["props"]["license"] == gs.CLINPGX_LICENSE
    assert all(c["key"].startswith("clinpgx|PA100|") for c in rich["guideline_chunks"])


def test_a_new_clinpgx_download_makes_the_drug_stale(drug_dir, clinpgx):
    h = gs.input_hash(drug_dir)
    _write(clinpgx / "clinicalAnnotations" / "clinical_annotations.tsv", CLINICAL + "\n")
    gs._clinpgx_stamp.cache_clear()
    assert gs.input_hash(drug_dir) != h


def test_figures_and_their_chart_passage(rich):
    figs = {f["props"]["number"]: f for f in rich["figures"]}
    assert set(figs) == {1, 2}
    one = figs[1]["props"]
    assert one["chart_type"] == "scatter" and one["is_chart"] is True
    assert one["x_axis"] == "Predicted (ng/mL)" and one["n_points"] == 120
    assert "chart_type" not in figs[2]["props"]                       # an image, nothing read
    chart = next(c for c in rich["chunks"] if c["props"]["kind"] == "chart")
    assert rich["chunk_figures"] == [{"a": chart["key"], "b": figs[1]["key"], "props": {}}]


def test_a_table_caption_passage_points_at_its_table(rich):
    caption = next(c for c in rich["chunks"] if c["props"]["kind"] == "caption")
    (edge,) = [e for e in rich["chunk_tables"] if e["a"] == caption["key"]]
    assert edge["b"] == "10.1/x|tbl-3"


def test_references_leave_out_the_paper_itself(rich):
    paper = next(p for p in rich["papers"] if p["stem"] == "Lanke_2019")["props"]
    assert paper["n_references"] == 3
    refs = {r["id"]: r["props"] for r in rich["references"]}
    assert set(refs) == {"10.1111/j.1365-2125.2011.04114.x",
                         "title:grapefruit juice and the pharmacokinetics of testvaptan"}
    doi = refs["10.1111/j.1365-2125.2011.04114.x"]
    assert doi["year"] == 2012 and doi["journal"] == "Br J Clin Pharmacol"


def test_new_content_deletes_stay_scoped_to_the_drug(rich):
    stmts = gs.statements(rich, "h")
    for cypher, params in stmts:
        if "DELETE" in cypher:
            assert "$slug" in cypher, cypher
    cites = [c for c, _ in stmts if "MERGE (a)-[e:CITES]->(b)" in c]
    assert len(cites) == 6                    # doi, pmid, title — citing and cited side each


def test_query_instruction_only_for_qwen3_embedding(monkeypatch):
    monkeypatch.delenv("EINFRACZ_EMBED_MODEL", raising=False)
    assert gs.embed_model("einfracz") == "qwen3-embedding-4b"
    assert gs._query_text("qwen3-embedding-4b", "CL of x?").startswith("Instruct: ")
    assert gs._query_text("qwen3-embedding:0.6b", "CL of x?").endswith("\nQuery: CL of x?")
    assert gs._query_text("text-embedding-3-small", "CL of x?") == "CL of x?"


def _cell(row, col, match, method="cited_cell", b="T1"):
    return {"a": "q", "target": "Table", "b": b, "props": {
        "kind": "table_cell", "method": method, "row": row, "col": col,
        **({} if match is None else {"value_match": match, "verified": match})}}


def test_row_context_only_within_the_matched_row_and_table():
    # an NCA row cited whole: Cmax matches col2; col3..col5 (Tmax, AUC, t1/2) become context.
    # A cell of another row, or of another table, that misses is still a contradiction.
    edges = [_cell(1, 2, True), _cell(1, 3, False), _cell(1, 4, None), _cell(2, 2, False),
             _cell(1, 3, False, b="T2")]
    out = [e["props"] for e in gs._row_context(edges)]
    assert [p["method"] for p in out] == ["cited_cell", "cited_row_context", "cited_row_context",
                                          "cited_cell", "cited_cell"]
    assert out[1].get("value_match") is None and out[3]["value_match"] is False


def test_no_matching_cell_keeps_every_miss():
    out = [e["props"] for e in gs._row_context([_cell(1, 2, False), _cell(1, 3, False)])]
    assert [(p["method"], p["value_match"]) for p in out] == [("cited_cell", False)] * 2


def test_an_empty_cited_cell_neither_matches_nor_contradicts(drug_dir):
    tei = (drug_dir / "extracted" / "Lanke_2019_extracted.tei.xml")
    tei.write_text(tei.read_text().replace("<cell>11.8</cell>", "<cell></cell>"), encoding="utf-8")
    interp = drug_dir / "papers" / "_interpretv2.yaml"
    d = yaml.safe_load(interp.read_text())
    d["Lanke_2019"]["parameters"] = [{"name": "CL/F", "parameter_id": "Q27", "value": "11.8",
                                      "unit_verbatim": "L/h", "source": ["tbl-3:row2:col4"],
                                      "link_method": "exact"}]
    interp.write_text(yaml.safe_dump(d), encoding="utf-8")
    p = next(e["props"] for e in gs.collect(drug_dir)["evidence"]
             if e["props"].get("method") == "cited_cell")
    assert p["empty_cell"] is True and "value_match" not in p


def test_a_drug_outside_the_graphs_kb_is_never_synced(tmp_path, monkeypatch, capsys):
    # a benchmark overlay or regression fixture sets PHARMACOLIB_KB_ROOT; its drug_allopurinol
    # has the real one's key and would replace it in the graph
    main, overlay = tmp_path / "kb", tmp_path / "benchmark" / "kb"
    real = tmp_path / "share" / "drugs"                         # drugs/ a symlink to a share
    (real / "drug_x").mkdir(parents=True)
    main.mkdir()
    (main / "drugs").symlink_to(real)
    (overlay / "drugs" / "drug_x").mkdir(parents=True)
    monkeypatch.setattr(paths, "LOCAL_CONFIG", tmp_path / "local.json")
    (tmp_path / "local.json").write_text(json.dumps({"knowledgebase": str(main),
                                                     "graph": {"uri": "bolt://nowhere:1"}}))
    monkeypatch.setenv("PHARMACOLIB_KB_ROOT", str(overlay))
    monkeypatch.delenv("PK_GRAPH_KB_ROOT", raising=False)
    assert gs.graph_kb_root() == main
    assert gs.in_graph_kb(main / "drugs" / "drug_x") and gs.in_graph_kb(real / "drug_x")
    assert not gs.in_graph_kb(overlay / "drugs" / "drug_x")
    with pytest.raises(gs.OutsideGraphKB):
        gs.sync_drug(overlay / "drugs" / "drug_x", cfg={"uri": "bolt://nowhere:1"})
    monkeypatch.setattr(gs, "_OUTSIDE_REPORTED", [])
    monkeypatch.setattr(gs, "_UNREACHABLE", None)
    monkeypatch.delenv("PK_GRAPH_SYNC", raising=False)
    assert gs.sync_drug_safe(overlay / "drugs" / "drug_x") is None
    assert gs.sync_drug_safe(overlay / "drugs" / "drug_x") is None
    assert capsys.readouterr().out.count("not synced") == 1      # once per run, not per drug
    monkeypatch.setenv("PK_GRAPH_KB_ROOT", str(overlay))         # chosen on purpose
    assert gs.in_graph_kb(overlay / "drugs" / "drug_x")


def test_embed_progress_shows_done_total_rate_and_eta():
    line = gs._embed_progress(1280, 369760, 86.0)
    assert line.startswith("embedded 1280/369760 chunk(s) (0.3 %, 86 s, 14.9/s, ETA ")
    assert line.endswith("6h53m)")
    # finished, or more done than counted (a sync added chunks meanwhile): no ETA
    assert "ETA" not in gs._embed_progress(10, 10, 5.0)
    assert "ETA" not in gs._embed_progress(12, 10, 5.0)
    # nothing left to embed at the start
    assert gs._embed_progress(0, 0, 0.0) == "embedded 0/0 chunk(s) (0 s, 0.0/s)"


def test_embedder_waits_out_a_timed_out_call(monkeypatch):
    # one APITimeoutError (endpoint up) is retried, not raised: a whole embedding run died on it
    import types
    import openai
    from pharmacolib.pk import agent
    monkeypatch.setattr(agent, "openai_provider", lambda b: ("https://e.invalid/v1", "k"))
    monkeypatch.setattr(agent, "_endpoint_up", lambda url: True)
    monkeypatch.setattr(agent, "_wait_seconds", lambda: 0)
    calls = []

    def create(model, input):
        calls.append(model)
        if len(calls) == 1:
            raise openai.APITimeoutError(request=None)
        return types.SimpleNamespace(data=[types.SimpleNamespace(index=i, embedding=[float(i)])
                                           for i in range(len(input))])

    class FakeOpenAI:
        def __init__(self, **kw):
            self.embeddings = types.SimpleNamespace(create=create)
    monkeypatch.setattr(openai, "OpenAI", FakeOpenAI)
    assert gs.embedder("einfracz", "qwen3-embedding-4b")(["a", "b"]) == [[0.0], [1.0]]
    assert len(calls) == 2


def test_shared_paper_keeps_a_known_licence():
    # Ju_2025 is filed under five drugs; a stub copy without a licence synced last and turned
    # the Paper's cc-by-nc into 'unknown', so the open export's verify rejected its full text
    q = gs.PAPER_MERGE
    assert "SET p += r.props" in q
    assert q.index("AS keep") < q.index("SET p += r.props") < q.index("WHEN keep THEN lic")
    assert "coalesce(r.props.license, 'unknown') = 'unknown'" in q
    assert "CREATE (d)-[:STUDIED_IN {stem: r.stem}]->(p)" in q
