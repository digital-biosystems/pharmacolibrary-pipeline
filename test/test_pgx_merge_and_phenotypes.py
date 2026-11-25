"""One PGx record per paper and gene on the site, phenotype supplements folded into their
model's record, and the reviewer exercising phenotype scenarios (clopidogrel Jung_2024)."""
from pathlib import Path

import yaml

from pharmacolib.docs import build as B
from pharmacolib.docs import pgx_merge
from pharmacolib.pk import reviewer_agent as R

_FM1 = {"stem": "P_2024", "gene": "CYP2C19", "status": "extracted", "target_parameter_id": "Q45",
        "target_symbol": "fm1", "theta": {"EM": 0.0, "PM": -0.996}}
_FM2 = dict(_FM1, target_symbol="fm2", theta={"EM": 0.0, "PM": -2.432})
_ASSOC = {"stem": "P_2024", "gene": "CYP2C19", "status": "evidence_only"}
_GUIDE = {"gene": "CYP2C19", "status": "guideline_estimate", "source": "guideline_derived",
          "theta": {"PM": 0.5}}


def test_page_keys_merge_a_papers_quantitative_effects_of_one_gene():
    recs = {"P_2024::CYP2C19::Q45": _FM1, "P_2024::CYP2C19::Q45::fm2": _FM2,
            "P_2024::CYP2C19::Q100": _ASSOC, "guideline::CYP2C19::PA1::1": _GUIDE,
            "guideline::CYP2C19::PA1::2": _GUIDE,
            "Q_2020::CYP2C19::Q45": dict(_FM1, stem="Q_2020")}
    pk = pgx_merge.page_keys(recs)
    assert pk["P_2024::CYP2C19::Q45::fm2"] == "P_2024::CYP2C19::Q45"
    assert pk["P_2024::CYP2C19::Q100"] == "P_2024::CYP2C19::Q100"       # association: own page
    assert pk["guideline::CYP2C19::PA1::2"] == "guideline::CYP2C19::PA1::2"
    assert pk["Q_2020::CYP2C19::Q45"] == "Q_2020::CYP2C19::Q45"         # another paper


def _kb(tmp_path: Path, files: dict) -> Path:
    d = tmp_path / "drugs" / "drug_testdrug" / "papers"
    d.mkdir(parents=True)
    for name, data in files.items():
        (d / name).write_text(yaml.safe_dump(data, allow_unicode=True), encoding="utf-8")
    (d.parent / "manifest.yaml").write_text(yaml.safe_dump({"generic_name": "testdrug"}),
                                            encoding="utf-8")
    return tmp_path


def test_pgx_records_show_one_record_with_both_effects(tmp_path):
    kb = _kb(tmp_path, {"_interpretpgx.yaml": {"P_2024::CYP2C19::Q45": _FM1,
                                               "P_2024::CYP2C19::Q45::fm2": _FM2}})
    a = B.Artifacts(kb, "testdrug")
    recs = B._pgx_records(a)
    assert [r["id"] for r in recs] == ["pgx_P_2024_CYP2C19_Q45"]
    lines = "\n".join(B._pgx_fields(recs[0], recs[0]["rec"], "CYP2C19", {},
                                    {"doi": None}))
    assert "effect on fm1" in lines and "effect on fm2" in lines
    assert "-2.432" in lines
    assert "(fm1)" in B._pgx_targets_cell(recs[0]) and "(fm2)" in B._pgx_targets_cell(recs[0])


def test_phenotype_supplements_fold_into_the_papers_record(tmp_path):
    base = {"model_class": "compartmental", "status": "extracted", "population": "adults",
            "parameters": [{"parameter_id": "Q22", "value": 5.0, "unit": "L/h", "name": "CL"}]}
    sup = lambda ph, v: {"supplement_of": "P_2024", "phenotype": ph, "population": ph,
                         "status": "extracted",
                         "parameters": [{"parameter_id": "Q900", "label_verbatim": "fm1",
                                         "name": "fm1", "value": v}]}
    val = {"scholar_validation": {"provisional_status": "extracted", "checks": [],
                                  "scores": {}, "blocking_reasons": []}}
    kb = _kb(tmp_path, {
        "_interpretv2.yaml": {"P_2024": base, "P_2024::em": sup("em", "0.125"),
                              "P_2024::pm": sup("pm", "0.050")},
        "_validatev2.yaml": {"P_2024": val, "P_2024::em": val, "P_2024::pm": val}})
    recs = B._records(B.Artifacts(kb, "testdrug"), "testdrug")
    assert [r["key"] for r in recs] == ["P_2024::reference"]
    sups = recs[0]["phenotype_supplements"]
    assert [s["phenotype"] for s in sups] == ["em", "pm"]
    table = "\n".join(B._phenotype_values_table(sups))
    assert "| fm1 | 0.125 | 0.050 |" in table


def _cov_record(*covs):
    return {"parameters": [{"parameter_id": "Q900", "form": "power", "covariate": c,
                            "value": "-0.5"} for c in covs]}


def test_phenotype_runs_exercise_genotype_covariates():
    m = {"cmax": {"value": 1.0, "unit": "kg/m3"}}
    by = {"reference": m, "pgx:Poor": m, "pgx:Intermediate": m}
    assert R.check_covariate_scenarios(_cov_record("pm", "im"), [], by, 0.25) == []
    # a weight covariate is not exercised by a genotype run
    out = R.check_covariate_scenarios(_cov_record("pm", "WT"), [], by, 0.25)
    assert out[0]["blocking_reason"] == "covariates_not_exercised" and "WT" in out[0]["note"]
    # nothing but the reference simulated: still not exercised
    out = R.check_covariate_scenarios(_cov_record("pm"), [], {"reference": m}, 0.25)
    assert out[0]["blocking_reason"] == "covariates_not_exercised"


def test_phenotype_check_needs_the_effect_to_reach_the_model():
    ref = {"C_M1": {"cmax": {"value": 1.0}, "auc": {"value": 10.0}}}
    poor = {"C_M1": {"cmax": {"value": 0.28}, "auc": {"value": 2.8}}}
    ok = R.check_phenotype_scenarios({"Normal": ref, "Poor": poor}, "Normal")
    assert [c["status"] for c in ok] == ["pass"] and "-72 %" in ok[0]["note"]
    lost = R.check_phenotype_scenarios({"Normal": ref, "Poor": ref}, "Normal")
    assert lost[0]["status"] == "fail"
    assert lost[0]["blocking_reason"] == "covariates_defaulted_away"


def test_pgx_record_reads_simulated_when_the_reviewer_ran_its_phenotypes(tmp_path):
    val = {"pgx_validation": {"provisional_status": "extracted"}}
    review = {"P_2024::reference": {"review": {"final_status": "curated_candidate", "checks": [
        {"id": "T2_pgx_Poor", "kind": "covariate", "status": "pass"},
        {"id": "T2_pgx_Intermediate", "kind": "covariate", "status": "pass"}]}}}
    kb = _kb(tmp_path, {"_interpretpgx.yaml": {"P_2024::CYP2C19::Q45": _FM1},
                        "_validatepgx.yaml": {"P_2024::CYP2C19::Q45": val},
                        "_reviewv2.yaml": review})
    r = B._pgx_records(B.Artifacts(kb, "testdrug"))[0]
    assert r["status"] == "simulated"
    assert ">Simulated</span>" in B._pgx_badges("testdrug", r)
    # one phenotype that did not move the model: no
    review["P_2024::reference"]["review"]["checks"][1]["status"] = "fail"
    (tmp_path / "drugs/drug_testdrug/papers/_reviewv2.yaml").write_text(yaml.safe_dump(review))
    assert B._pgx_records(B.Artifacts(kb, "testdrug"))[0]["status"] == "extracted"
