"""B2–B4: endogenous biomarker kinetics, perturbing-drug effects and deterministic checks."""
import json

import pytest
import yaml

from pharmacolib.pk import biomarker_turnover as bt, scholarpd


def _record():
    return {
        "stem": "Aksenov_2018",
        "paper_class": "biomarker_turnover",
        "model_family": "indirect_response_i",
        "effect_direction": "inhibition",
        "response": {"name": "uric acid", "abbrev": "sUA", "unit_verbatim": "mg/L"},
        "driver": {"kind": "cited_pk", "driver_compound": "oxypurinol",
                   "driver_unit_verbatim": "mg/L", "pk_stem": "Hishe_2023"},
        "parameters": [
            {"label_verbatim": "V UA (L) — Value", "parameter_id": "Q61", "value": "20",
             "unit_verbatim": "L", "source": "tab_1:row3:col1"},
            {"label_verbatim": "k P,0 (mg/h) — Value", "parameter_id": "Q358", "value": "50.5",
             "unit_verbatim": "mg/h", "source": "tab_1:row1:col1"},
            {"label_verbatim": "F E,0 — Value", "parameter_id": "Q324", "value": "0.07",
             "unit_verbatim": "", "source": "tab_1:row2:col1"},
            {"label_verbatim": "CL I (L/h) — Value", "parameter_id": "Q358", "value": "0.3",
             "unit_verbatim": "L/h", "source": "tab_1:row4:col1"},
            {"label_verbatim": "Rmax oxypurinol", "parameter_id": "Q320", "value": "0.84",
             "unit_verbatim": "", "compound": "oxypurinol", "source": "text:1"},
            {"label_verbatim": "[P]50 oxypurinol (mg/L)", "parameter_id": "Q322", "value": "2",
             "unit_verbatim": "mg/L", "compound": "oxypurinol", "source": "text:2"},
        ],
    }


def test_b2_keeps_kinetics_effect_and_driver_as_linked_blocks():
    rec = _record()
    bt.annotate_record(rec, paper_class="biomarker_turnover")
    model = rec["biomarker_model"]
    assert set(model["biomarker_kinetics"]["parameters"]) == {
        "volume", "production_rate", "fraction_excreted", "clearance"
    }
    effect, = model["drug_effects"]
    assert effect["perturbing_drug"] == "oxypurinol"
    assert effect["target_process"] == "production"
    assert set(effect["parameters"]) == {"effect_max", "concentration_50"}
    assert model["driver"]["tier"] == "cited_driver"


def test_pd_screen_classifies_endogenous_turnover_and_drug_effect_separately():
    parsed = scholarpd._parse_pd_screen(
        "is_poppd: yes\npaper_class: biomarker_turnover\nmodel_family: indirect_response_I\n"
        "effect_direction: inhibition\neffect_form: additive\nsequential_fit: yes\n"
        "driver_compound: oxypurinol\ndriver_unit_verbatim: mg/L\n"
        "responses:\n  - serum urate | sUA | mg/L | continuous\n")
    assert parsed["paper_class"] == "biomarker_turnover"
    assert parsed["model_family"] == "indirect_response_i"
    assert parsed["driver_compound"] == "oxypurinol"


def test_interpreter_uses_pk_screen_class_and_keeps_a_biomarker_driver(monkeypatch, tmp_path):
    papers = tmp_path / "papers"
    papers.mkdir()
    (papers / "_screenpd.yaml").write_text(yaml.safe_dump({"Aksenov_2018": {
        "is_poppd": "yes", "paper_class": "unknown", "model_family": "indirect_response_i",
        "effect_direction": "inhibition", "effect_form": "unknown", "sequential_fit": "yes",
        "driver_compound": "oxypurinol", "driver_unit_verbatim": "mg/L",
        "responses": [{"name": "uric acid", "abbrev": "UUA", "unit": "mg/L",
                       "type": "continuous"}],
    }}))
    (papers / "_screenv2.yaml").write_text(yaml.safe_dump({"Aksenov_2018": {
        "paper_class": "biomarker_turnover"}}))
    monkeypatch.setattr(scholarpd, "papers_dir", lambda _drug: papers)
    transcribed = {"Aksenov_2018": {"records": [
        {"label_verbatim": "k P,0 (mg/h) — Value", "value": "50.5",
         "unit_verbatim": "mg/h", "source": "tab:1"},
        {"label_verbatim": "F E,0 — Value", "value": "0.07",
         "unit_verbatim": "", "source": "tab:2"},
        {"label_verbatim": "V UA (L) — Value", "value": "20",
         "unit_verbatim": "L", "source": "tab:3"},
        {"label_verbatim": "CL I (L/h) — Value", "value": "0.3",
         "unit_verbatim": "L/h", "source": "tab:4"},
    ]}}
    result = scholarpd.interpret_pd("allopurinol", transcribed, backend=None, force=True)
    record = result["Aksenov_2018::UUA"]
    assert record["paper_class"] == "biomarker_turnover"
    assert record["status"] == "extracted"
    assert record["biomarker_model"]["driver"]["tier"] == "none"
    assert "production_rate" in record["biomarker_model"]["biomarker_kinetics"]["parameters"]


def test_b4_derives_baseline_and_routes_cited_driver_as_external():
    rec = _record()
    bt.annotate_record(rec, paper_class="biomarker_turnover")
    model = rec["biomarker_model"]
    assert bt.steady_state(model) == pytest.approx(50.5 / (0.3 * 0.07))
    reviewed = bt.review_blocks(rec)
    assert any(c["id"] == "B4_steady_state" and c["status"] == "skipped"
               for c in reviewed["checks"])
    assert any(c["id"] == "B4_driver_link" and c["status"] == "pass"
               for c in reviewed["checks"])


def test_b4_missing_effect_block_routes_to_scholar_not_not_modelled():
    rec = _record()
    rec["parameters"] = rec["parameters"][:4]
    bt.annotate_record(rec, paper_class="biomarker_turnover")
    reviewed = bt.review_blocks(rec)
    assert reviewed["final_status"] == "needs_review"
    assert reviewed["route_to"] == "scholar"
    assert any(c["id"] == "B4_effect_link" for c in reviewed["checks"])


def test_b3_renders_volume_and_renal_clearance_model_with_effect_input():
    rec = _record()
    bt.annotate_record(rec, paper_class="biomarker_turnover")
    rendered = bt.render_modelica(rec)
    assert rendered is not None
    model_id, source = rendered
    assert model_id.startswith("Biomarker_IR_Aksenov_2018_sUA_")
    assert "Pharmacolibrary.Pharmacodynamic.TurnoverCompartment turnover(" in source
    assert "turnover.production_modifier = production_modifier;" in source
    assert "driver oxypurinol; tier=cited_driver" in source


def test_b3_type_ii_effect_modifies_loss_not_production():
    rec = _record()
    rec["model_family"] = "indirect_response_ii"
    bt.annotate_record(rec, paper_class="biomarker_turnover")
    effect, = rec["biomarker_model"]["drug_effects"]
    assert effect["target_process"] == "loss"
    _model_id, source = bt.render_modelica(rec)
    assert "turnover.loss_modifier = loss_modifier;" in source
    assert "loss_modifier = (1 - Rmax_1*" in source


def test_b3_composes_a_linked_pk_model_when_emitted(tmp_path):
    model_dir = tmp_path / "models" / "modelica"
    model_dir.mkdir(parents=True)
    model_id = "Allopurinol_Wen2023_final"
    (model_dir / f"{model_id}.mo").write_text("model stub end stub;\n")
    (model_dir / f"{model_id}.deviation.json").write_text(
        json.dumps({"measured_compound": "oxypurinol"}))
    rec = _record()
    rec["driver"]["pk_stem"] = "Wen_2023"
    bt.annotate_record(rec, paper_class="biomarker_turnover")
    prepared = bt.resolve_driver_models(tmp_path, rec)
    assert prepared["biomarker_model"]["driver"]["pk_model_id"] == model_id
    _model_id, source = bt.render_modelica(prepared)
    assert f"{model_id} pk_driver_1();" in source
    assert "driver_concentration_1 = pk_driver_1.C_central;" in source
