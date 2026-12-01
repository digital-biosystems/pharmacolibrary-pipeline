"""docs/provenance.py: one parameter followed from its table cell to the Modelica model."""
from pharmacolib.docs import provenance as pv

CELL = "tbl-2:row2:col1"
TRANSCRIBE = {
    "records": [
        {"label_verbatim": "CL (L/h) — SD", "source": "tbl-2:row2:col2", "column_role": "iiv",
         "value": "0.343"},
        {"label_verbatim": "CL (L/h) — Estimate", "source": CELL, "column_role": "estimate",
         "value": "9257.28", "printed": "9257.28 (6.92)", "unit_verbatim": "L/h",
         "uncertainty": {"value": "6.92", "kind": "RSE"}, "table_section": "Parent",
         "header_path": [{"text": "Estimate"}]},
    ],
    "table_evidence": [{"evidence": [{"id": "tbl-2", "caption": "Table 2. Final estimates",
                                      "rows": [["Parameter", "Estimate", "SD"],
                                               ["Parent", "", ""],
                                               ["CL (L/h)", "9257.28 (6.92)", "0.343"],
                                               ["V (L)", "1463.9", ""]]}]}],
}


def _rec(params):
    return {"key": "P_2024::reference", "stem": "P_2024", "model_id": "Drug_P2024_reference",
            "interpret": {"measured_compound": "drug", "parameters": params},
            "validate": {"provisional_status": "extracted", "checks": [
                {"id": "C5_dimension_Q22", "status": "pass", "source": [CELL]},
                {"id": "C9_phys_window_Q22", "status": "pass"},
                {"id": "C5_dimension_Q63", "status": "pass", "source": ["tbl-2:row3:col1"]}]},
            "review": {"public_status": "Simulated", "check_counts": {"passed": 3}},
            "screen": {"is_poppk": "yes"}, "locate": {"final_model_source": {"kind": "table",
                                                                            "id": "tbl-2"}}}


CL = {"label_verbatim": "CL (L/h)", "name": "CL", "parameter_id": "Q22", "value": "9257.28",
      "unit_verbatim": "L/h", "value_si": 0.0025714666666666673, "source": [CELL],
      "iiv": {"statistic": "SD", "value": "0.343", "source": "tbl-2:row2:col2"}}
MO = 'model M\n extends Pharmacolibrary.Pharmacokinetic.Models.PK_1C(\n  Cl = 0.0025714666666666673,\n  Vd = 1.4639);\nend M;\n'


def _doc(licence="cc-by", mo=MO, params=(CL,), **kw):
    return pv.record_provenance(_rec(list(params)), transcribe_doc=TRANSCRIBE, xcheck_doc=None,
                                mo_text=mo, deviation=None, licence=licence, **kw)


def test_open_paper_ships_the_whole_table_and_follows_the_cell():
    d = _doc()
    assert d["schema"] == pv.SCHEMA and d["paper"]["open"] is True
    assert d["tables"]["tbl-2"]["rows"][2][0] == "CL (L/h)"
    p = d["parameters"][0]
    assert p["key"] == "cl_drug" and p["cells"] == [CELL]
    t = p["transcribe"]
    assert t["printed"] == "9257.28 (6.92)" and t["header_path"] == ["Estimate"]
    assert t["section"] == "Parent" and t["uncertainty"] == {"value": "6.92", "kind": "RSE"}
    assert p["interpret"]["ontology"] == "Q22" and p["interpret"]["iiv"]["cell"] == "tbl-2:row2:col2"


def test_closed_paper_ships_only_the_cited_cell():
    d = _doc(licence="none")
    assert d["paper"]["open"] is False
    tbl = d["tables"]["tbl-2"]
    assert "rows" not in tbl
    assert tbl["cells"] == {CELL: {"row_label": "CL (L/h)", "header": "Estimate",
                                   "text": "9257.28 (6.92)"}}


def test_validate_checks_follow_the_cell_or_the_ontology_id():
    ids = [c["id"] for c in _doc()["parameters"][0]["validate"]]
    assert ids == ["C5_dimension_Q22", "C9_phys_window_Q22"]       # not the volume's check


def test_engineer_value_carried_as_read_or_derived():
    e = _doc()["parameters"][0]["engineer"]
    assert e["modelica"] == "Cl" and e["how"] == "as read"
    derived = MO.replace("Cl = 0.0025714666666666673", "Cl = 0.00010285")
    e = _doc(mo=derived)["parameters"][0]["engineer"]
    assert e["how"] == "derived" and e["candidates"] == ["Cl"]
    assert _doc()["engineer"]["template"] == "Pharmacolibrary.Pharmacokinetic.Models.PK_1C"


def test_refused_or_missing_model_is_said_so():
    assert _doc(mo="", refusal="core parameter(s) left to base-class default: Vd")["engineer"] == {
        "status": "refused", "reason": "core parameter(s) left to base-class default: Vd"}
    d = _doc(mo="")
    assert d["engineer"] == {"status": "not_built"} and d["parameters"][0]["engineer"] is None


def test_value_from_the_abstract_names_its_origin():
    p = dict(CL, source=["P_2024:abstract"])
    d = _doc(params=(p,))
    assert d["parameters"][0]["transcribe"] == {"origin": "abstract", "source": "P_2024:abstract"}
    assert d["tables"] == {}


def test_parameter_without_value_or_ontology_is_left_out_and_keys_are_unique():
    other = dict(CL, compound="drug")                               # same name and compound
    d = _doc(params=(CL, other, dict(CL, value=None), dict(CL, parameter_id=None)))
    assert [p["key"] for p in d["parameters"]] == ["cl_drug", "cl_drug_2"]


def test_stage_engines():
    eng = {s["id"]: s["engine"] for s in _doc()["stages"]}
    assert eng["engineer"] == "rules" and eng["reviewer"] == "rules+llm"
    assert eng["screen"] == "llm" and eng["validate"] == "rules"


def test_cell_found_in_the_grid_when_the_row_numbering_differs():
    rows = [["Model", "Estimate"], ["parameter", ""], ["(units)", "(%SEE)"], ["", ""],
            ["D1 (h)", "0.473 (9.98)"]]
    assert pv.locate_in_grid(rows, 3, 1, "0.473 (9.98)") == (4, 1)     # transcribe said row3
    assert pv.locate_in_grid(rows, 4, 1, "0.473 (9.98)") == (4, 1)
    assert pv.locate_in_grid(rows, 3, 1, "9.99") is None


def test_open_paper_parameter_carries_its_grid_position():
    assert _doc()["parameters"][0]["grid"] == {"table": "tbl-2", "row": 2, "col": 1}


def test_page_rows_and_json_name_parameters_by_the_same_key():
    other = dict(CL, compound="drug")
    rec = _rec([CL, dict(CL, value=None), other])
    keyed = pv.keyed_params(rec)
    assert [(p is q, c, k) for (p, c, k), q in zip(keyed, (CL, other))] == [
        (True, "drug", "cl_drug"), (True, "drug", "cl_drug_2")]
    d = pv.record_provenance(rec, transcribe_doc=TRANSCRIBE, xcheck_doc=None, mo_text=MO,
                             deviation=None, licence="cc-by")
    assert [p["key"] for p in d["parameters"]] == [k for _, _, k in keyed]


def test_write_doc_keeps_unchanged_bytes(tmp_path):
    d = _doc()
    name = pv.write_doc(tmp_path, "drug_p", d)
    f = tmp_path / "drugs" / "drug_p" / d["model_id"] / name
    assert name == "Drug_P2024_reference_provenance.json" and f.is_file()
    before = f.stat().st_mtime_ns
    pv.write_doc(tmp_path, "drug_p", d)
    assert f.stat().st_mtime_ns == before
