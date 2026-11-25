"""evaluation.naive — the deterministic half (input serialisation, keys, record shapes).

No LLM: the model's answer is a literal dict, and the checks are that the records land in the
shapes evaluation.score_pk / eval_truth_pd / eval_truth_pgx read, keyed the way the curated truth is
keyed, with the pipeline's own linker deciding the Q-codes.
"""
from __future__ import annotations

import sys
import xml.etree.ElementTree as ET
from pathlib import Path

import pytest

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO))

from pharmacolib.evaluation import naive as sn  # noqa: E402
from pharmacolib.pk import scholarv2 as v2  # noqa: E402

TEI = """<TEI xmlns="http://www.tei-c.org/ns/1.0"><teiHeader><fileDesc>
<titleStmt><title>A popPK study</title></titleStmt></fileDesc>
<profileDesc><abstract><p>We fitted a model.</p></abstract></profileDesc></teiHeader>
<text><body>
<div><head>Methods</head><p>One-compartment model.</p><formula>CL = θ1·(WT/70)^0.75</formula></div>
<div><head>Results</head><p>CL was 5 L/h.</p></div>
<div><head>References</head><p>Smith 1999.</p></div>
<figure type="table" xml:id="tab_0"><head>Table 1</head><figDesc>Parameter estimates</figDesc>
<table><row><cell>Parameter</cell><cell>Estimate</cell></row>
<row><cell>CL (L/h)</cell><cell>5.0</cell></row></table></figure>
<figure xml:id="fig_0"><head>Figure 1</head><figDesc>Goodness of fit</figDesc></figure>
</body></text></TEI>"""


def test_tei_blocks_keep_tables_and_drop_references():
    root = ET.fromstring(TEI)
    front, paras, tables = sn._tei_blocks(root)
    assert front[0].startswith("TITLE: A popPK study")
    assert any(p.startswith("FORMULA: CL = ") for p in paras)
    assert not any("Smith 1999" in p for p in paras)          # references dropped
    assert tables[0].startswith("TABLE: Table 1 Parameter estimates")
    assert "CL (L/h) | 5.0" in tables[0]
    assert any(t.startswith("FIGURE: Figure 1") for t in tables)


def test_assemble_truncates_prose_before_tables():
    front = ["TITLE: t"]
    paras = ["x" * 5000]
    tables = ["TABLE: T1\n" + "a | b\n" * 200]
    text, meta = sn._assemble(front, paras, tables, max_chars=4000)
    assert meta["truncated"] and meta["chars_dropped"] > 0
    assert "TABLE: T1" in text and "a | b" in text            # tables survived, prose was cut
    assert len(text) <= 4000 + 10


def test_build_input_from_tei_and_extracted_md(tmp_path: Path):
    d = tmp_path / "drug_x"
    (d / "extracted").mkdir(parents=True)
    (d / "papers").mkdir()
    (d / "extracted" / "P_2020_extracted.tei.xml").write_text(TEI, encoding="utf-8")
    (d / "extracted" / "P_2020_table_2.md").write_text(
        "## Table 2 Final estimates\n\n| Parameter | Value |\n| --- | --- |\n| V (L) | 40 |\n",
        encoding="utf-8")
    text, meta = sn.build_input(d, "P_2020", max_chars=100_000)
    assert meta["source"] == "tei"
    assert meta["tables_from_extract"] == 1 and meta["n_tables"] == 2
    assert "TABLE: Table 2 Final estimates" in text and "| V (L) | 40 |" in text
    assert "TABLE: Table 1" in text                          # the TEI table is still there


def test_build_input_falls_back_to_abstract(tmp_path: Path):
    d = tmp_path / "drug_x"
    (d / "papers").mkdir(parents=True)
    (d / "papers" / "Q_2001_metadata.yaml").write_text(
        "title: Old paper\nabstract: V/F=17,200 mL and CL/F=3.91 L/h.\n", encoding="utf-8")
    text, meta = sn.build_input(d, "Q_2001", max_chars=100_000)
    assert meta["source"] == "abstract-only"
    assert text.startswith("TITLE: Old paper") and "17,200 mL" in text


def test_pop_key_bare_single_and_analysis_split():
    assert sn._pop_key("S", [{"population": "adults"}]) == ["S"]
    recs = [{"population": "healthy volunteers", "analysis": "SAEM"},
            {"population": "healthy volunteers", "analysis": "FOCEI"}]
    assert sn._pop_key("S", recs) == ["S::saem", "S::focei"]
    recs = [{"population": "adults", "analysis": "final"}, {"population": "children", "analysis": "final"}]
    assert sn._pop_key("S", recs) == ["S::adults", "S::children"]
    recs = [{"population": "", "analysis": ""}, {"population": "", "analysis": ""}]
    assert sn._pop_key("S", recs) == ["S::model_1", "S::model_2"]
    # the SHORTEST distinguishing labels win, and sample sizes are stripped
    recs = [{"population": "febrile children receiving ibuprofen 5 mg/kg (n=28)", "analysis": "IBU05"},
            {"population": "febrile children receiving ibuprofen 10 mg/kg (n=39)", "analysis": "IBU10"}]
    assert sn._pop_key("S", recs) == ["S::ibu05", "S::ibu10"]
    recs = [{"population": "HDP (n = 17)", "analysis": ""}, {"population": "HV (n = 16)", "analysis": ""}]
    assert sn._pop_key("S", recs) == ["S::hdp", "S::hv"]


def _out():
    return {
        "paper_class": "drug_pk", "species": "human",
        "popPK": [{"population": "healthy volunteers", "analysis": "SAEM", "compound": "metformin",
                   "model": "1C", "parameterization": "clearance",
                   "parameters": [
                       {"name": "CL", "value": "54.9", "unit": "L·h-1", "kind": "structural"},
                       {"name": "V", "value": "260", "unit": "L", "kind": "structural"},
                       {"name": "ka,fasted", "value": "1.34", "unit": "h-1", "kind": "structural"},
                       {"name": "theta_WT on CL", "value": "0.75", "unit": "", "kind": "covariate"},
                       {"name": "CL equation", "value": "", "unit": "", "kind": "equation",
                        "equation": "CL = 54.9*(WT/70)^0.75"},
                   ]},
                  {"population": "healthy volunteers", "analysis": "FOCEI", "compound": "metformin",
                   "model": "1C", "parameters": [
                       {"name": "CL", "value": "54.6", "unit": "L·h-1", "kind": "structural"}]}],
        "PD": [{"response": "Rectal temperature", "response_abbrev": "Temp", "response_unit": "°C",
                "model_family": "sigmoid_emax", "effect_direction": "inhibition",
                "effect_form": "additive", "driver_compound": "ibuprofen",
                "driver_kind": "effect_compartment", "population_model": False,
                "parameters": [{"name": "EC50", "value": "11.33", "unit": "ug/ml", "kind": "structural"},
                               {"name": "gamma", "value": "3.97", "unit": "", "kind": "structural"}]}],
        "PGx": [{"gene": "CYP2C19", "mechanism": "formation", "applies_to": "pk",
                 "target_parameter_name": "fm1", "reference_category": "EM",
                 "phenotype_system": "CPIC", "form": "additive_shift",
                 "effects": [{"category": "IM", "value": "-0.450", "parameter": "fm1"},
                             {"category": "PM", "value": "-0.996", "parameter": "fm1"},
                             {"category": "IM", "value": "-1.428", "parameter": "fm2"},
                             {"category": "PM", "value": "-2.432", "parameter": "fm2"}]},
                {"gene": "HLA-B*57:01", "mechanism": "safety_allele", "effects": [], "safety_allele": True}],
    }


def test_pk_records_shape_and_links():
    onto = v2._load_ontology()
    pk = sn.to_pk_records("Mak_2023", _out(), {"source": "tei"}, llm_links=False, ontology=onto)
    assert set(pk) == {"Mak_2023::saem", "Mak_2023::focei"}
    r = pk["Mak_2023::saem"]
    ids = {p["parameter_id"]: p for p in r["parameters"]}
    assert ids["Q22"]["value"] == "54.9" and ids["Q22"]["unit_verbatim"] == "L·h-1"
    assert ids["Q22"]["equation"].startswith("CL = ")        # the equation rides on the scalar row
    assert all(p["value_kind"] != "equation" for p in r["parameters"])   # never a scored row
    assert ids["Q61"]["value"] == "260"
    assert "Q49" in ids
    q900 = [p for p in r["parameters"] if p["parameter_id"] == v2.EQVAR_ID]
    assert q900 and all(p["symbol"] for p in q900)           # covariate + typical-value rows → Q900 keyed by symbol
    assert r["status"] == "extracted" and r["provenance"]["method"] == "naive_one_call"
    assert ids["Q49"]["value"] == "1.34"


def test_dedupe_keeps_first_scalar_and_demotes_equation():
    rows = [
        {"parameter_id": "Q22", "value": "5", "value_kind": "scalar", "label_verbatim": "CL"},
        {"parameter_id": "Q22", "value": None, "value_kind": "equation", "label_verbatim": "CL eq",
         "symbol": None, "equation": "CL = 5*(WT/70)"},
        {"parameter_id": "Q49", "value": "1.3", "value_kind": "scalar", "label_verbatim": "ka,fasted"},
        {"parameter_id": "Q49", "value": "0.5", "value_kind": "scalar", "label_verbatim": "ka,fed"},
    ]
    out, flags = sn._dedupe_ids(rows)
    # the scalar OWNS Q22 (the truth's usual convention); the equation is attached to it
    assert [(p["parameter_id"], p["value"]) for p in out] == [("Q22", "5"), ("Q49", "1.3")]
    assert out[0]["equation"].startswith("CL = ")
    assert flags and "ka,fed" in flags[0]


def test_parent_metabolite_records_merge_to_one():
    onto = v2._load_ontology()
    out = {"paper_class": "drug_pk", "species": "human", "PD": [], "PGx": [],
           "popPK": [{"population": "", "analysis": "", "compound": "clopidogrel", "model": "2C",
                      "parameters": [{"name": "CLc", "symbol": "CL", "value": "9257.28", "unit": "L/h", "kind": "structural"}]},
                     {"population": "", "analysis": "", "compound": "clopidogrel H4", "model": "1C",
                      "parameters": [{"name": "CLm/F", "symbol": "CLm/F", "value": "74.25", "unit": "L/h", "kind": "structural"}]}]}
    pk = sn.to_pk_records("Jung_2024", out, {"source": "tei"}, llm_links=False, ontology=onto)
    assert list(pk) == ["Jung_2024"]                         # ONE joint model, bare key
    r = pk["Jung_2024"]
    assert r["compound"] == "clopidogrel" and r["compounds"] == ["clopidogrel", "clopidogrel H4"]
    assert {p["compound"] for p in r["parameters"]} == {"clopidogrel", "clopidogrel H4"}
    assert len(r["parameters"]) == 2


def test_pd_records_shape():
    onto = v2._load_ontology()
    pd = sn.to_pd_records("Brown_1998", _out(), {"source": "tei"}, ["Brown_1998"],
                          llm_links=False, ontology=onto)
    assert list(pd) == ["Brown_1998::Temp"]
    r = pd["Brown_1998::Temp"]
    assert r["model_family"] == "sigmoid_emax" and r["template_id"] == "PD_SigmoidEmax"
    assert r["driver"]["kind"] == "pk_record" and r["pd_tier"] == "descriptive"
    assert r["response"]["abbrev"] == "Temp" and r["response"]["biomarker_id"]
    ids = {p["parameter_id"] for p in r["parameters"]}
    assert "Q321" in ids and "Q325" in ids                    # EC50, gamma via the pipeline's linker


def test_pd_driver_without_pk_record():
    onto = v2._load_ontology()
    pd = sn.to_pd_records("B", _out(), {"source": "tei"}, [], llm_links=False, ontology=onto)
    assert pd["B::Temp"]["driver"]["kind"] == "conc_no_pk"


def test_pgx_records_shape():
    onto = v2._load_ontology()
    pgx = sn.to_pgx_records("Jung_2024", _out(), {"source": "tei"}, llm_links=False, ontology=onto)
    keys = sorted(pgx)
    assert len(keys) == 3                                    # fm1, fm2 → two CYP2C19 records + HLA
    assert keys[0].startswith("Jung_2024::CYP2C19::") and keys[2] == "Jung_2024::HLA-B*57:01::safety"
    thetas = {pgx[k]["target_parameter_name"]: pgx[k]["theta"] for k in keys[:2]}
    assert thetas == {"fm1": {"IM": "-0.450", "PM": "-0.996"}, "fm2": {"IM": "-1.428", "PM": "-2.432"}}
    r = pgx[keys[0]]
    assert r["mechanism"] == "formation" and r["applies_to"] == "pk"
    assert r["reference_category"] == "EM" and r["phenotype_system"] == "CPIC"
    s = pgx[keys[2]]
    assert s["safety_flags"] and s["applies_to"] == "none" and s["theta"] == {}


def test_llm_links_are_trusted_only_when_in_catalog():
    onto = v2._load_ontology()
    p = {"name": "clearance of the thing", "value": "1", "unit": "", "parameter_id": "Q22"}
    assert sn._pk_link(p, "structural", llm_links=True, ontology=onto) == ("Q22", "llm")
    p["parameter_id"] = "Q99999"
    pid, how = sn._pk_link(p, "structural", llm_links=True, ontology=onto)
    assert how != "llm"


def test_parse_json_tolerates_fences_and_prose():
    assert sn._parse_json('```json\n{"a": 1}\n```') == {"a": 1}
    assert sn._parse_json('Here you go: {"a": {"b": 2}} thanks') == {"a": {"b": 2}}
    assert sn._parse_json("nothing") == {}


def test_write_caches_replaces_only_the_stems_run(tmp_path: Path):
    opap = tmp_path / "papers"
    opap.mkdir()
    sn._write_caches(opap, {"A": {"x": 1}, "B::p": {"x": 2}}, {}, {}, stems_done={"A", "B"})
    sn._write_caches(opap, {"A": {"x": 3}}, {}, {}, stems_done={"A"})
    d = sn._load_yaml(opap / v2.INTERPRET_FILE)
    assert d == {"B::p": {"x": 2}, "A": {"x": 3}}
    vd = sn._load_yaml(opap / v2.VALIDATE_FILE)
    assert vd["A"]["scholar_validation"]["provisional_status"] == "extracted"
    assert "B::p" in vd


if __name__ == "__main__":
    sys.exit(pytest.main([__file__, "-q"]))
