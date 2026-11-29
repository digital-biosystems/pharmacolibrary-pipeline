"""F3: the 2C/3C templates' k12/k21 (k13/k31) are intercompartmental CLEARANCES and Vdp (Vdp2)
the peripheral volumes (TransferFirstOrderNonSym: qm = cA*CLa - cB*CLb)."""
import re

from pharmacolib.pk import engineer_agent as ea


def _p(pid, name, si):
    return {"parameter_id": pid, "name": name, "value": si, "value_si": si, "unit_verbatim": "SI",
            "dimension_ok": True, "compound": "x", "source": ["table"]}


def _render(template, extra):
    rec = {"stem": "Test_2026", "measured_compound": "x", "parameterization": "mechanistic",
           "topology_template": template,
           "parameters": [_p("Q22", "CL", 1e-5), _p("Q63", "Vc", 0.05), *extra]}
    art = ea.ModelArtifacts(drug="x", stem="Test_2026", population="reference", record=rec)
    mo, defaulted = ea.render_model_body(art, model_name="X_Test2026")
    mods = dict(re.findall(r"^\s+(k\d\d|Vdp\d?) = ([0-9.eE+-]+)", mo, re.M))
    return mods, defaulted


def test_2c_maps_q_to_both_clearances_and_vp_to_vdp():
    mods, defaulted = _render("2C", [_p("Q30", "Q", 8e-7), _p("Q64", "Vp", 0.03)])
    assert float(mods["k12"]) == float(mods["k21"]) == 8e-7      # not Q/Vc, Q/Vp
    assert float(mods["Vdp"]) == 0.03                             # not the 0.9 L/kg default
    assert not {"k12", "k21", "Vdp"} & set(defaulted)


def test_3c_maps_the_second_pair_to_k13_k31_vdp2():
    mods, _ = _render("3C", [_p("Q30", "Q2", 8e-7), _p("Q64", "V2", 0.03),
                             _p("Q30", "Q3", 2e-7), _p("Q64", "V3", 0.4)])
    assert float(mods["k13"]) == float(mods["k31"]) == 2e-7
    assert float(mods["Vdp2"]) == 0.4


def test_missing_vp_is_reported_as_defaulted():
    mods, defaulted = _render("2C", [_p("Q30", "Q", 8e-7)])
    assert "Vdp" not in mods and "Vdp" in defaulted
