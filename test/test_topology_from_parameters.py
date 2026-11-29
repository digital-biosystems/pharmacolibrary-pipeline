"""The compartment count comes from the record's peripheral parameters (engineer), and the
MATLAB/SBML/CellML struct from the canonical .mo (export.matlab.pk_params_from_mo)."""
import pytest

from pharmacolib.pk import engineer_agent as ea
from pharmacolib.export import matlab


def _p(pid, label, si, compound="x"):
    return {"parameter_id": pid, "label_verbatim": label, "value": si, "value_si": si,
            "compound": compound}


def _rec(topo, params):
    return {"topology_template": topo, "measured_compound": "x", "parameters": params}


def test_q_and_vp_make_a_1c_label_2c():
    r = _rec("1C", [_p("Q22", "CL", 1e-5), _p("Q63", "V1", 0.02), _p("Q30", "Q", 1e-6), _p("Q64", "Vp", 0.03)])
    n, why = ea.mammillary_compartments(r)
    assert n == 2 and "built as 2C" in why


def test_a_2c_label_without_peripheral_parameters_is_1c():
    r = _rec("2C", [_p("Q27", "CL/F", 1e-5), _p("Q76", "V/F", 0.6)])
    assert ea.mammillary_compartments(r)[0] == 1


def test_vp2_makes_three_compartments():
    r = _rec("2C", [_p("Q22", "CL", 1e-5), _p("Q63", "Vc", 0.02), _p("Q30", "Q1", 1e-6),
                    _p("Q64", "Vp1", 0.03), _p("Q99", "Q2", 2e-6), _p("Q77", "Vp2", 0.05)])
    assert ea.mammillary_compartments(r) == (3, "topology 2C but the record's peripheral parameters describe 3 compartment(s) — built as 3C")


def test_advan4_numbering_reads_v2_as_central():
    r = _rec("1C", [_p("Q27", "CL/F", 1e-5), _p("Q82", "V2/F, L", 0.1), _p("Q69", "Q/F", 1e-6),
                    _p("Q78", "V3/F, L", 0.5), _p("Q49", "ka", 1e-4)])
    r2 = ea.nonmem_central_v2(r)
    ids = [p["parameter_id"] for p in r2["parameters"]]
    assert ids[0] == "Q290" and "Q82" in ids and "Q78" not in ids
    assert ea.mammillary_compartments(r2)[0] == 2


def test_v1_reported_keeps_v2_v3_peripheral():
    r = _rec("3C", [_p("Q22", "CL", 1e-5), _p("Q63", "V1", 0.02), _p("Q64", "V2", 0.1),
                    _p("Q30", "Q2", 1e-6), _p("Q77", "V3", 0.5)])
    assert ea.nonmem_central_v2(r) is r


def test_export_struct_is_the_mo(tmp_path, monkeypatch):
    mo = tmp_path / "X_Y2020_reference.mo"
    mo.write_text("model X_Y2020_reference\n  extends Pharmacolibrary.Pharmacokinetic.Models.PK_2C_enteral(\n"
                  "    weight = 70.0, F = 0.5, Cl = 1e-05, Vd = 0.07, adminMass = 5e-06, ka = 0.0002,\n"
                  "    Tlag = 360.0, k12 = 2e-06, k21 = 2e-06, Vdp = 0.14);\nend X_Y2020_reference;\n")
    monkeypatch.setattr(matlab, "template_defaults", lambda t: {})
    p = matlab.pk_params_from_mo(mo)
    assert p["ncmt"] == 2 and p["route"] == "oral"
    assert p["Vc"] == pytest.approx(70.0) and p["CL"] == pytest.approx(36.0)
    assert p["Q"] == [pytest.approx(7.2)] and p["Vp"] == [pytest.approx(140.0)]
    assert p["ka"] == pytest.approx(0.72) and p["Tlag"] == pytest.approx(0.1)
    assert p["F"] == 0.5 and p["dose"] == pytest.approx(5.0)


def test_lone_v3_beside_vc_is_the_peripheral_volume():
    r = _rec("1C", [_p("Q27", "CL/F", 1e-5), _p("Q290", "Vc/F", 0.0077), _p("Q69", "Q/F", 2.7e-7),
                    _p("Q78", "V3/F", 0.0043)])
    assert ea.mammillary_compartments(r)[0] == 2


def test_metabolite_result_var_falls_back_on_a_mammillary_model(tmp_path):
    mo = tmp_path / "M.mo"
    mo.write_text("model M\n  extends Pharmacolibrary.Pharmacokinetic.Models.PK_2C_enteral(weight = 70.0);\nend M;\n")
    assert ea.result_var_of_model(mo, "C_M1") == "C_central"
    mo.write_text("model M\n  extends Pharmacolibrary.Pharmacokinetic.Models.PK_3M_9C(weight = 70.0);\nend M;\n")
    assert ea.result_var_of_model(mo, "C_M1") == "C_M1"
    assert ea.result_var_of_model(mo, "C_central") == "C_central"
