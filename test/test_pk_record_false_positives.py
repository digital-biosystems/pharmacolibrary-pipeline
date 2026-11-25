"""Rows that are not the drug's PK parameters stay out of a popPK record (ddd run of
2026-11-03): a sample size the LLM verifier linked (ibuprofen Brown_1998 'Total n'), a volume of
0 (ibuprofen Asif_2025 'PVL' = 0 L) and an endogenous biomarker's turnover rate (clopidogrel
Jung_2024 PRU 'K out')."""
from pharmacolib.pk import scholarv2 as v2


def test_sample_size_is_never_linked_by_the_llm(monkeypatch):
    monkeypatch.setattr(v2, "_llm_link_ontology", lambda *a, **k: "Q900")
    assert v2.link_parameter("Total n", make_backend_fn=lambda: None)["parameter_id"] == v2.NIL_ID
    assert v2.link_parameter("No. of subjects", make_backend_fn=lambda: None)["parameter_id"] \
        == v2.NIL_ID


def _model(tmp_path, rows, screen, drug="drug"):
    recs, _ = v2._rows_to_records(rows, ["Parameter", "Estimate"], "T", [drug], "structural")
    return recs, lambda: v2.interpret_paper("P", recs, screen,
                                            {"final_model_source": {"kind": "table"}},
                                            extracted_dir=tmp_path)


def test_zero_volume_is_dropped(tmp_path):
    _, run = _model(tmp_path, [["CL (L/h)", "2.1"], ["V (L)", "0"], ["Vp (L)", "12"]],
                    {"primary_analyte": "drug"})
    model = run()
    assert "Q61" not in {p["parameter_id"] for p in model["parameters"]} or all(
        v2._num(p["value"]) != 0 for p in model["parameters"])
    assert any("is not a parameter value" in f for f in model["interpretation_flags"])


def test_biomarker_turnover_row_leaves_a_drug_pk_record(tmp_path):
    recs, run = _model(tmp_path, [["CL (L/h)", "9257"], ["V (L)", "1464"], ["K out (h-1)", "0.006"]],
                       {"primary_analyte": "clopidogrel", "paper_class": "drug_pk",
                        "compounds": [{"name": "clopidogrel", "role": "parent",
                                       "has_parameters": "yes"},
                                      {"name": "PRU", "role": "endogenous_biomarker",
                                       "has_parameters": "yes"}]}, drug="clopidogrel")
    for r in recs:
        if r["label_verbatim"].startswith("K out"):
            # the row-role reading's verdict: PRU's elimination rate constant, linked as kel
            r.update(compound="PRU", compound_rule="llm", label_link="kel", label_link_first=True)
    model = run()
    assert not any(p.get("compound") == "PRU" for p in model["parameters"])
    assert any("dropped biomarker row" in f for f in model["interpretation_flags"])


def test_biomarker_turnover_paper_keeps_its_biomarker_rows(tmp_path):
    recs, run = _model(tmp_path, [["kout (h-1)", "0.03"], ["V (L)", "20"], ["CL (L/h)", "1.1"]],
                       {"primary_analyte": "uric acid", "paper_class": "biomarker_turnover",
                        "compounds": [{"name": "uric acid", "role": "endogenous_biomarker",
                                       "has_parameters": "yes"}]}, drug="allopurinol")
    for r in recs:
        r.update(compound="uric acid", compound_rule="llm")
    model = run()
    assert not any("dropped biomarker row" in f for f in model["interpretation_flags"])
