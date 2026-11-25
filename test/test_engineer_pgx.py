"""pk.engineer_pgx: phenotype effects applied on the paper's scale, the fm scheme following them,
and the inherited Modelica model."""
import pytest

from pharmacolib.pk import engineer_pgx as g


@pytest.mark.parametrize("text,ph", [("pm", "Poor"), ("im", "Intermediate"), ("EM", "Normal"),
                                     ("poor metabolizer", "Poor"), ("theta_fm_um_power", "Ultra"),
                                     ("CYP2C19", None), ("*1/*6", None)])
def test_phenotype_of(text, ph):
    assert g.phenotype_of(text) == ph


def test_a_fraction_moves_on_the_logit_scale_jung_2024_table_3():
    # fm1 0.125 → 0.083 / 0.050 (IM / PM), fm2 0.960 → 0.852 / 0.678
    assert g.apply_effect(0.125, -0.450, "Q45", "power") == pytest.approx(0.0835, abs=5e-4)
    assert g.apply_effect(0.125, -0.996, "Q45", "power") == pytest.approx(0.0501, abs=5e-4)
    assert g.apply_effect(0.96, -1.428, "Q45", None) == pytest.approx(0.852, abs=5e-4)
    assert g.apply_effect(0.96, -2.432, "Q45", None) == pytest.approx(0.678, abs=5e-4)


def test_other_parameters_follow_the_stated_form():
    assert g.apply_effect(10.0, -0.0594, "Q27", "categorical_fractional") == pytest.approx(9.406)
    assert g.apply_effect(10.0, 0.5, "Q22", "exponential") == pytest.approx(10.0 * 2.718281828 ** 0.5)
    assert g.apply_effect(10.0, 0.5, "Q22", "ratio") == pytest.approx(5.0)


def test_the_fm_scheme_follows_the_phenotype():
    ref = {"fm_scheme": {"fractions": {"H4": "0.120", "CA": "0.84"}, "rest": "0.040",
                         "symbols": {"fm1": 0.125, "fm2": 0.96}},
           "parameters": [{"parameter_id": "Q45", "label_verbatim": "fm1", "value": "0.125"},
                          {"parameter_id": "Q45", "label_verbatim": "fm2", "value": "0.96"}]}
    rec = {**ref, "parameters": [{**ref["parameters"][0], "value": "0.0501"},
                                 {**ref["parameters"][1], "value": "0.678"}]}
    g._scheme_follow(rec, ref)
    sc = rec["fm_scheme"]
    assert sc["fractions"] == {"H4": "fm1*fm2", "CA": "(1-fm1)*fm2"}
    assert sc["rest"] == "(1-fm2)"
    assert sc["symbols"] == {"fm1": 0.0501, "fm2": 0.678}


def test_the_pgx_model_inherits_the_pk_model_and_indexes_by_phenotype():
    block = {"gene": "CYP2C19", "record": "Jung_2024",
             "phenotypes": {"Normal": {}, "Intermediate": {"CL1": 3.8e-4}, "Poor": {"CL1": 8.3e-4}},
             "_published": {"CL1": 1.0e-4}}
    name, mo = g.render_pgx_mo("Clopidogrel_Jung2024_reference", block)
    assert name == "Clopidogrel_Jung2024_reference_PGx_CYP2C19"
    assert "parameter PGx.MetabolizerStatus metabolizer = PGx.MetabolizerStatus.Normal" in mo
    # Unknown, Poor, Intermediate, Normal, Rapid, Ultra — no estimate → the reference value
    assert "CL1_by_phenotype[6] = {0.0001, 0.00083, 0.00038, 0.0001, 0.0001, 0.0001}" in mo
    assert "extends Clopidogrel_Jung2024_reference(CL1 = CL1_by_phenotype[Integer(metabolizer)])" in mo


def test_pgx_record_takes_theta_from_the_papers_popk_covariates(tmp_path):
    # clopidogrel Jung_2024: the PGx reading left θ empty (evidence only); the paper's popPK
    # record carries the CYP2C19 logit shifts on fm1 — they fill the PGx record
    import yaml
    from pharmacolib.pk import pgx_reconcile as pr
    (tmp_path / "papers").mkdir()
    popk = {"Jung_2024": {"measured_compound": "clopidogrel", "parameters": [
        {"parameter_id": "Q45", "label_verbatim": "fm1", "compound": "clopidogrel H4", "value": "0.125"},
        {"parameter_id": "Q900", "symbol": "theta_fm_im_power", "covariate": "im", "value": "-0.450",
         "appears_in": ["Q45"], "compound": "clopidogrel H4", "form": "power"},
        {"parameter_id": "Q900", "symbol": "theta_fm_pm_power", "covariate": "pm", "value": "-0.996",
         "appears_in": ["Q45"], "compound": "clopidogrel H4", "form": "power"}]}}
    (tmp_path / "papers" / "_interpretv2.yaml").write_text(yaml.safe_dump(popk))
    pgx = {"Jung_2024::CYP2C19::Q45": {"stem": "Jung_2024", "gene": "CYP2C19", "status": "evidence_only",
                                       "target_parameter_id": "Q45", "theta": {}, "mechanism": "formation",
                                       "target_parameter_hint": "fm1, fm2",
                                       "phenotype_map": {"unresolved": ["CYP2C19 phenotypes (PM", "EM)"]}}}
    (tmp_path / "papers" / "_interpretpgx.yaml").write_text(yaml.safe_dump(pgx))
    lines = pr.fill_from_popk(tmp_path, pgx)
    r = pgx["Jung_2024::CYP2C19::Q45"]
    assert len(lines) == 1 and r["status"] == "extracted" and r["form"] == "logit_additive"
    assert r["theta"] == {"EM": 0.0, "IM": -0.45, "PM": -0.996} and r["reference_category"] == "EM"


def test_pgx_evidence_classes():
    from pharmacolib.docs import build as B
    ev = lambda rec, v="extracted": B._pgx_evidence({"rec": rec, "status": v})  # noqa: E731
    assert ev({"status": "extracted", "theta": {"NM": 0, "PM": -0.5}}) == "quantitative"
    assert ev({"status": "evidence_only", "theta": {}}, "evidence_only") == "qualitative"
    assert ev({"status": "evidence_only", "mechanism": "safety_allele"}) == "safety allele"
    assert ev({"status": "guideline_estimate", "theta": {"PM": 1}}, "guideline_estimate") == "guideline estimate"
    assert ev({"status": "extracted"}, "rejected") == "rejected"
