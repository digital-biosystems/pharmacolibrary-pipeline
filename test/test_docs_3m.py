"""Phase 3.2–3.5: sliders, every-molecule references, and per-component diagrams for the
parent–metabolite templates (PK_3M_3C / PK_3M_9C)."""
import json

from pharmacolib.docs import build as docs_build
from pharmacolib.export import diagram, fmu


def test_metabolite_sliders_only_where_the_template_has_them():
    meta_3m = {"vr": {k: 1 for k in ("adminMass", "CL1", "q1_m11", "CLm1", "Vd1m1")}}
    meta_1c = {"vr": {k: 1 for k in ("adminMass", "Cl", "VdPerKg")}}
    p = {"parameters": {"adminMass": 1e-4, "CL1": 1e-4, "q1_m11": 3e-4, "CLm1": 2e-5,
                        "Vd1m1": 0.05, "Cl": 1e-5, "VdPerKg": 1e-3}, "stop_time": 86400}
    keys_3m = [c["key"] for c in docs_build.sim_controls_for(p, meta_3m)]
    keys_1c = [c["key"] for c in docs_build.sim_controls_for(p, meta_1c)]
    assert {"CL1", "q1_m11", "CLm1", "Vd1m1"} <= set(keys_3m)
    assert not {"CL1", "q1_m11"} & set(keys_1c)


def test_reference_carries_every_molecule_measured_first(tmp_path):
    (tmp_path / "sim").mkdir()
    (tmp_path / "sim" / "M.json").write_text(json.dumps({
        "series": {"variable": "C_M1", "points": [{"x": 0, "y": 0}, {"x": 7200, "y": 1}]},
        "derived_metrics": {"cmax": 1e-4, "tmax": 3600},
        "outputs": {"C_M1": {"cmax": 1e-4, "tmax": 3600},
                    "C_central": {"cmax": 3e-6, "tmax": 1800},
                    "C_M2": {"cmax": 2.5e-3, "tmax": 9000}},
        "output_labels": {"C_central": "clopidogrel", "C_M1": "H4", "C_M2": "CA"}}))
    obs, ref, stop, tpeak = fmu._reference(tmp_path, "M")
    assert obs == ["C_M1", "C_central", "C_M2"]
    assert ref == {"C_M1": 1e-4, "C_central": 3e-6, "C_M2": 2.5e-3}
    assert tpeak["C_M2"] == 9000 and stop == 7200
    assert fmu._output_labels(tmp_path, "M")["C_M1"] == "H4"


def test_a_redeclared_model_keeps_its_own_fmu(tmp_path):
    mo = tmp_path / "m.mo"
    mo.write_text("model m\n  extends Pharmacolibrary.Pharmacokinetic.Models.PK_3M_9C(\n"
                  "    redeclare Pharmacolibrary.Sources.PeriodicDose periodicDose,\n"
                  "    Vd1 = 0.03\n  );\nend m;\n")
    assert fmu.model_template(mo) is None
    mo.write_text(mo.read_text().replace(
        "    redeclare Pharmacolibrary.Sources.PeriodicDose periodicDose,\n", ""))
    assert fmu.model_template(mo) == "PK_3M_9C"


def test_each_component_shows_its_own_bound_value():
    bindings = {"central": {"V": "Vd2"}, "central_M1": {"V": "Vd1m1"},
                "Qhm1": {"CLa": "qm11_1", "CLb": "q1_m11"}}
    svg = ('<svg><g data-component="central"><text>%V</text></g>'
           '<g data-component="central_M1"><text>%V</text></g>'
           '<g data-component="Qhm1"><text>%CLa</text><text>%CLb</text></g></svg>')
    out = diagram.substitute_components(svg, bindings,
                                        {"Vd2": 1.46392, "Vd1m1": 0.05145, "q1_m11": 3.0857e-4})
    assert "1.46e+03 L" in out and "51.5 L" in out
    assert "1.11e+03 L/h" in out            # formation 3.0857e-4 m3/s
    assert "%" not in out                    # the absent back-conversion is blanked, not "%CLa"


def test_template_bindings_come_from_the_library_source():
    b = diagram.template_bindings("PK_3M_3C")
    assert b["central_M1"] == {"V": "Vd1m1", "molarWeight": "MW_m1"} and b["CL_1"] == {"CL": "CL1"}
    assert b["Qhm1"] == {"CLa": "qm11_1", "CLb": "q1_m11"}


def test_structure_scorecard_is_separate_from_accuracy():
    from pharmacolib.evaluation import score_pk as et
    truth = {"P": {"structure": {"template": "parent_metabolite_central", "metabolites": [
        {"name": "M", "site": "central", "n_cmt": 2}]}}}
    interp = {"P::x": {"template_fit": {"template": "parent_metabolite_central"},
                       "metabolites": [{"name": "M", "site": "central", "n_cmt": 1}]}}
    st = et._structure_scores(truth, interp, {"P": "P::x"}, set())
    assert (st["hits"], st["fields"]) == (2, 3)          # template + site right, n_cmt wrong
