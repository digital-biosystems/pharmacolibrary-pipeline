"""export.fmu.payload_is_stale: a payload must carry its .mo's template and parameter values."""
import json

from pharmacolib.export import fmu

MO = """model X_A2026
  extends Pharmacolibrary.Pharmacokinetic.Models.PK_1C(weight = 70.0, Cl = 1e-05, Vd = 0.05, adminMass = {dose});
  annotation (Documentation(info = "{doc}"));
end X_A2026;
"""


def _drug(tmp_path, dose="1e-05", doc="model card"):
    d = tmp_path / "drug_x"
    (d / "models" / "modelica").mkdir(parents=True)
    (d / "models" / "fmu_params").mkdir(parents=True)
    mo = d / "models" / "modelica" / "X_A2026.mo"
    mo.write_text(MO.format(dose=dose, doc=doc))
    payload = {"model_id": "X_A2026", "template": fmu.model_template(mo),
               "parameters": fmu.model_parameters(mo)}
    (d / "models" / "fmu_params" / "X_A2026_params.json").write_text(json.dumps(payload))
    return d, mo


def test_current_payload_is_not_stale(tmp_path):
    d, _ = _drug(tmp_path)
    assert not fmu.payload_is_stale(d, "X_A2026")


def test_a_documentation_rewrite_is_not_a_model_change(tmp_path):
    d, mo = _drug(tmp_path)
    mo.write_text(MO.format(dose="1e-05", doc="<!-- drug-about -->about the drug; model card"))
    assert not fmu.payload_is_stale(d, "X_A2026")


def test_payload_of_an_older_mo_is_stale(tmp_path):
    d, mo = _drug(tmp_path)
    mo.write_text(MO.format(dose="4e-05", doc="model card"))          # re-emitted, new dose
    assert fmu.payload_is_stale(d, "X_A2026")


def test_no_payload_is_not_stale(tmp_path):
    d, _ = _drug(tmp_path)
    assert not fmu.payload_is_stale(d, "Other_B2026")
