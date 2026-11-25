"""B1 + B4-T0 (IMPROVEMENTS_2609): a biomarker's V and CL must never become the drug's PK.

allopurinol Aksenov_2018 models uric-acid turnover under allopurinol (V_UA 19 L, CL_I
0.27 L/h, kP,0, Rmax, [P]50). The popPK screen rejected it, the review-secondary tier then
built `Allopurinol_Aksenov2018_reference` (PK_1C) from those two numbers, and the reviewer
accepted it. Three guards now:
  - the screen classifies such a paper `biomarker_turnover` and keeps it out of locate/transcribe;
  - the review-secondary builder refuses a CL/V whose label names a biomarker, and skips a
    paper whose popPK verdict names one;
  - the reviewer's T0_analyte_identity rejects any record that slipped through.
"""
from pathlib import Path

import yaml

from pharmacolib.pk import analyte
from pharmacolib.pk import reviewer_agent as ra
from pharmacolib.pk import review_params as rp
from pharmacolib.pk import scholarv2 as sv


def test_label_test_is_precise():
    names = {"allopurinol", "zyloprim"}
    assert analyte.label_names_biomarker("V UA (L)", names)
    assert analyte.label_names_biomarker("CL urate", names)
    assert not analyte.label_names_biomarker("CL I", names)               # no biomarker word
    assert not analyte.label_names_biomarker("CL/F (L/h)", names)
    assert not analyte.label_names_biomarker("allopurinol effect on urate", names)
    assert not analyte.label_names_biomarker("Vd (L) — guanine", names)  # 'ua' inside a word
    assert not analyte.label_names_biomarker("T4 clearance", {"levothyroxine"})  # T4 is a drug too


def test_screen_parser_reads_paper_class_and_biomarker_role():
    parsed = sv._parse_screen_response(
        "is_poppk: yes\npaper_class: biomarker_turnover\nmodels_target_drug: yes\n"
        "final_table_hint: Table 2\nsoftware: NONMEM\nhas_control_stream: no\n"
        "dose_compound: allopurinol\nprimary_analyte: uric acid\npopulation: gout patients\n"
        "age_class: adult\nn_subjects: 40\ncondition: gout\n"
        "compounds:\n  - uric acid | endogenous_biomarker | no | yes | yes\n"
        "  - allopurinol | parent | yes | no | no\nlinks: none\n")
    assert parsed["paper_class"] == "biomarker_turnover"
    assert parsed["compounds"][0]["role"] == "endogenous_biomarker"
    assert sv._paper_class("Biomarker Turnover") == "biomarker_turnover"
    assert sv._paper_class("garbage") == "unknown"


def test_verdict_reason_naming_a_biomarker_counts_but_a_plain_review_does_not(tmp_path):
    pdir = tmp_path / "papers"
    pdir.mkdir()
    (pdir / "_pk_relevance.yaml").write_text(yaml.safe_dump({
        "Aksenov_2018": {"verdict": "irrelevant",
                         "reason": "The study models uric acid disposition and uses allopurinol only as a perturbation"},
        "Review_2020": {"verdict": "irrelevant", "reason": "Narrative review without a model"},
    }))
    assert analyte.biomarker_paper_reason(analyte.poppk_verdict(pdir, "Aksenov_2018"))
    assert analyte.biomarker_paper_reason(analyte.poppk_verdict(pdir, "Review_2020")) is None
    (pdir / "_screenv2.yaml").write_text(yaml.safe_dump(
        {"Review_2020": {"is_poppk": "yes", "paper_class": "biomarker_turnover"}}))
    assert "biomarker_turnover" in analyte.biomarker_paper_reason(
        analyte.poppk_verdict(pdir, "Review_2020"))


def _review_records():
    return [{"parameter_id": "Q22", "label_verbatim": "CL I", "value": 0.27, "unit_verbatim": "L/h"},
            {"parameter_id": "Q61", "label_verbatim": "V UA", "value": 19, "unit_verbatim": "L"}]


def test_secondary_builder_refuses_a_biomarker_volume(monkeypatch):
    monkeypatch.setattr(rp, "_drug_names", lambda drug: {"allopurinol"})
    onto = sv._load_ontology()
    assert rp.build_review_pk_model("allopurinol", "Aksenov_2018", _review_records(), {}, onto) is None
    ok = [{"parameter_id": "Q22", "label_verbatim": "CL", "value": 0.27, "unit_verbatim": "L/h"},
          {"parameter_id": "Q61", "label_verbatim": "V", "value": 19, "unit_verbatim": "L"}]
    m = rp.build_review_pk_model("allopurinol", "Some_2020", ok, {}, onto)
    assert m and len(m["parameters"]) == 2


def _record(labels, source="review-secondary"):
    return {"stem": "Aksenov_2018", "topology_template": "1C", "parameterization": "mechanistic",
            "measured_compound": "allopurinol", "provenance": {"source": source, "stem": "Aksenov_2018"},
            "parameters": [{"parameter_id": "Q22", "label_verbatim": labels[0], "value": 0.27, "value_si": 7.5e-8},
                           {"parameter_id": "Q61", "label_verbatim": labels[1], "value": 19, "value_si": 0.019}]}


def test_reviewer_t0_rejects_on_a_biomarker_label():
    checks = ra.check_analyte_identity(_record(["CL I", "V UA"]), "allopurinol", {"allopurinol"}, None,
                                       pd_keys=["Aksenov_2018::U_UA"])
    assert checks[0]["status"] == "fail" and "U_UA" in checks[0]["note"]
    status, blocking, route, _ = ra.decide(checks, {}, _record(["CL I", "V UA"]))
    assert status == "rejected" and blocking == ["biomarker_kinetics_as_drug_pk"] and route == "scholar"


def test_reviewer_t0_rejects_a_secondary_record_on_a_biomarker_paper(tmp_path):
    pdir = tmp_path / "papers"
    pdir.mkdir()
    (pdir / "_pk_relevance.yaml").write_text(yaml.safe_dump({"Aksenov_2018": {
        "verdict": "irrelevant", "reason": "models uric acid disposition"}}))
    checks = ra.check_analyte_identity(_record(["CL", "V"]), "allopurinol", {"allopurinol"}, pdir)
    assert checks[0]["status"] == "fail"
    # a primary (table-transcribed) record with plain labels on the same paper is not touched
    checks = ra.check_analyte_identity(_record(["CL", "V"], source="table"), "allopurinol",
                                       {"allopurinol"}, pdir)
    assert checks[0]["status"] == "pass"


def test_reviewer_t0_passes_a_normal_drug_record():
    rec = _record(["CL/F (L/h)", "V/F (L)"], source="table")
    checks = ra.check_analyte_identity(rec, "allopurinol", {"allopurinol"}, None)
    assert checks[0]["status"] == "pass"
    status, *_ = ra.decide(checks, {}, rec, has_model=False)
    assert status == "not_modelled"          # unchanged behaviour downstream of a pass
