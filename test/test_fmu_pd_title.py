"""PD chart titles (export.fmu.pd_title): the relation as the paper names it."""
import json

from pharmacolib.export import fmu


def _model(tmp_path, driver, text=""):
    d = tmp_path / "drug_x"
    (d / "models" / "modelica" / "pd").mkdir(parents=True)
    (d / "extracted").mkdir()
    mo = d / "models" / "modelica" / "pd" / "X_PD_r.mo"
    mo.write_text("model X end X;")
    mo.with_suffix(".deviation.json").write_text(json.dumps({
        "record": "Smith_2020::R", "driver": driver,
        "response": {"name": "serum urate", "abbrev": "SU"}}))
    (d / "extracted" / "Smith_2020_extracted.txt").write_text(text)
    return d, mo


def test_a_concentration_driven_model_takes_the_papers_term(tmp_path):
    d, mo = _model(tmp_path, {"kind": "pk_record", "compound": "oxypurinol"},
                   "a concentration-effect model … the concentration–effect relationship … "
                   "exposure-response")
    t = fmu.pd_title(d, mo)
    assert t["title"] == "Concentration–effect simulated by the PD model"
    assert t["subtitle"] == "serum urate (SU) against oxypurinol concentration"
    lab = fmu.pd_labels(d, mo)
    assert (lab["x_label"], lab["y_label"]) == ("oxypurinol concentration", "serum urate (SU)")


def test_default_is_exposure_response_and_a_dose_driver_is_dose_response(tmp_path):
    d, mo = _model(tmp_path, {"kind": "conc_no_pk", "compound": "acetylsalicylic_acid"})
    assert fmu.pd_title(d, mo) == {
        "title": "Exposure–response simulated by the PD model",
        "subtitle": "serum urate (SU) against acetylsalicylic acid concentration"}
    d2, mo2 = _model(tmp_path / "b", {"kind": "dose_only"}, "exposure-response " * 5)
    assert fmu.pd_title(d2, mo2)["title"] == "Dose–response simulated by the PD model"
    assert fmu.pd_title(d2, mo2)["subtitle"].endswith("against dose")
