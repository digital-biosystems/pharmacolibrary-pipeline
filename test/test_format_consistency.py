"""export.format_consistency: unit conversion of the shipped scripts' outputs and the metrics.

No simulator runs here — the curves are synthetic. The end-to-end run needs omc, fmpy, node,
roadrunner, libcellml and octave, and is the module itself.
"""
import numpy as np
import pytest

from pharmacolib.export import format_consistency as fc


def _t(template, **p):
    params = {"observables": ["central.C"], "parameters": {}, **p}
    return {"template": template, "params": params}


def test_mg_per_l_is_mass_concentration_not_molar():
    # The library's C is a MassConcentration in kg/m3: 1 mg/L = 1e-3 kg/m3, whatever the molar
    # mass (dividing by it once made every SBML/CellML/MATLAB peak 1/MM too high).
    t = _t("PK_1C", molar_masses={"central.C": 0.448941})
    tt, ser, _ = fc.to_si(t, {"time_h": [0, 1, 2], "Cc_mg_per_L": [0.0, 2.0, 1.0]})
    assert tt.tolist() == [0, 3600, 7200]
    assert ser["central.C"].tolist() == pytest.approx([0.0, 2e-3, 1e-3])


def test_parent_metabolite_names_map_to_payload_observables():
    t = _t("PK_3M_9C", observables=["central.C", "C_M1"])
    _, ser, _ = fc.to_si(t, {"time_h": [0, 1], "C_central_mg_per_L": [0, 1], "C_M1_mg_per_L": [0, 3],
                             "C_M2_mg_per_L": [0, 9]})
    assert set(ser) == {"central.C", "C_M1"}          # C_M2 is not observed by this payload
    assert ser["C_M1"][1] == pytest.approx(3e-3)


def test_toxin_burdens_sum_to_retained_fraction():
    t = _t("TK_Retention_2", observables=["retainedFraction"], parameters={"adminMass": 1e-5})
    _, ser, _ = fc.to_si(t, {"time_h": [0, 1], "burden_pool_1_mg": [0, 6.0], "burden_pool_2_mg": [0, 2.0]})
    assert ser["retainedFraction"].tolist() == pytest.approx([0.0, 0.8])   # 8 mg of a 10 mg intake


def test_pd_sweep_exposure_becomes_the_time_axis():
    t = _t("PD_SigmoidEmaxSweep", observables=["response"], parameters={"exposure_per_s": 1e-6})
    tt, ser, _ = fc.to_si(t, {"exposure_si": [0, 1e-4], "response": [1.0, 2.0]})
    assert tt.tolist() == pytest.approx([0, 100])
    assert ser["response"].tolist() == [1.0, 2.0]


def _curve(t, t0=60.0, k=1e-4):
    return np.where(t < t0, 0.0, np.exp(-k * (t - t0)) - np.exp(-10 * k * (t - t0)))


def test_identical_curves_pass_cmax_and_auc():
    ct, ft = np.linspace(0, 86400, 4001), np.linspace(0, 86400, 1001)
    m = fc.compare(ct, _curve(ct), ft, _curve(ft), 0.02)
    assert set(m) == {"Cmax", "AUC"}
    assert all(r["pass"] for r in m.values()), m


def test_scaled_curve_fails_cmax_and_auc():
    ct = np.linspace(0, 86400, 4001)
    m = fc.compare(ct, _curve(ct), ct, 1.05 * _curve(ct), 0.02)
    assert m["Cmax"]["pass"] is False and m["Cmax"]["rel_diff"] == pytest.approx(0.05)
    assert m["AUC"]["pass"] is False and m["AUC"]["rel_diff"] == pytest.approx(0.05, rel=1e-3)


def test_peak_after_the_format_horizon_is_not_compared():
    ct = np.linspace(0, 200000, 2001)
    ft = np.linspace(0, 1000, 101)
    m = fc.compare(ct, _curve(ct, k=1e-6), ft, _curve(ft, k=1e-6), 0.02)
    assert m["Cmax"]["pass"] is None and "horizon" in m["Cmax"]["note"]
    assert m["AUC"]["pass"] is True                   # over 0–1000 s, which both cover


def test_fmu_step_rules_match_the_browser():
    # same rule as check-wasm-fmu.mjs pickStep(): adminDuration/n that puts the first dose
    # edge (adminTime + Tlag) on the grid
    assert fc.pick_step({"adminDuration": 600, "Tlag": 705.6}, {"adminTime": 60}) == pytest.approx(600 / 250)
    assert fc.pick_step({"adminDuration": 600}, {"adminTime": 60}) == pytest.approx(12.0)
    assert fc.time_grid({"adminDuration": 600}, {"adminTime": 60}, 86400, 12.0) is None
    g = fc.time_grid({"adminDuration": 600}, {"adminTime": 60}, 3024000, 12.0)
    assert g[-1] == 3024000 and len(g) < 9000 and 660.0 in g


def test_dose_start_zero_only_for_single_molecule_pk():
    assert fc.dose_at_zero("PK_2C_enteral") and fc.dose_at_zero("PK_1C")
    assert not fc.dose_at_zero("PK_3M_9C")            # exports already start at adminTime
    assert not fc.dose_at_zero("TK_Retention_1")
    assert not fc.dose_at_zero("PD_SigmoidEmaxSweep")


def test_shift_back_retimes_a_run_dosed_at_admin_time():
    tt, ser = fc.shift_back([0, 30, 60, 72, 84], {"central.C": [0, 0, 0, 1, 2]}, 60.0)
    assert tt.tolist() == [0, 12, 24]
    assert ser["central.C"].tolist() == [0, 1, 2]


def test_iv_bolus_export_matches_a_one_second_pulse():
    # the export holds Cmax at t = 0; the canonical 1 s pulse reaches it at t = 1 s
    ct = np.concatenate([[0.0, 1.0], np.arange(5.0, 86400.1, 5.0)])
    cy = np.where(ct < 1, ct, 1.0) * np.exp(-1e-4 * np.maximum(ct - 1, 0))
    ft = np.linspace(0, 86400, 501)
    fy = np.exp(-1e-4 * ft)
    m = fc.compare(ct, cy, ft, fy, 0.02)
    assert m["Cmax"]["pass"] and m["AUC"]["pass"]


def test_entity_dirs_with_only_a_source(monkeypatch, tmp_path):
    # --group without --drug: drugs is None (argparse append default); it used to raise TypeError
    d = tmp_path / "drug_x"
    d.mkdir()
    monkeypatch.setattr(fc.paths, "resolve_source_dirs", lambda src: [d])
    assert fc.entity_dirs(None, True, ["ddd"]) == [d]


def test_curve_around_zero_passes_on_its_own_scale():
    # a response that crosses 0: AUC ≈ 0, a 1e-3-of-scale difference is not a 100 % failure
    ct = np.linspace(0, 100, 501)
    cy = np.sin(2 * np.pi * ct / 100)
    m = fc.compare(ct, cy, ct, cy + 1e-3, 0.02)
    assert m["AUC"]["pass"] and "near zero" in m["AUC"]["note"]
    m = fc.compare(ct, cy, ct, cy + 0.5, 0.02)
    assert m["AUC"]["pass"] is False and m["Cmax"]["pass"] is False


def test_fmu_step_reads_the_payload_not_the_fmu_default():
    # pk-sim.js pickStep(): no adminDuration in the payload → 600 s → 12 s, whatever the FMU's
    # default (PK_3M_9C: a 1 s oral bolus, which gave 0.02 s where the browser runs 12 s)
    assert fc.pick_step({"infusionMass": 1e-5, "infusionDuration": 600}, {"adminTime": 60, "adminDuration": 1}) == 12.0


def test_resolution_note_flags_a_fail_the_output_grid_explains():
    ct = np.linspace(0, 3600, 3601)
    cy = np.exp(-ct / 50)                             # t½ ≈ 35 s, sampled every 180 s
    ft = np.linspace(0, 3600, 21)
    assert fc.compare(ct, cy, ft, np.exp(-ft / 50), 0.02)["AUC"]["pass"] is False
    assert "sampling" in fc.resolution_note(ct, cy, ft, np.exp(-ft / 50), 0.02)
    assert fc.resolution_note(ct, cy, ft, 2 * np.exp(-ft / 50), 0.02) == ""   # a model difference


def test_model_verdict_keeps_the_worst_failing_observable():
    rows = [{"model": "M", "format": "fmpy", "status": "PASS", "observable": "central.C",
             "Cmax_diff_pct": 0.1, "AUC_diff_pct": 0.1, "Cmax_pass": True, "AUC_pass": True},
            {"model": "M", "format": "fmpy", "status": "FAIL", "observable": "C_M1",
             "Cmax_diff_pct": 9.5, "AUC_diff_pct": 0.1, "Cmax_pass": False, "AUC_pass": True},
            {"model": "M", "format": "sbml", "status": "missing", "note": "no export"}]
    v = fc.model_verdicts(rows)["M"]
    assert v["fmpy"]["status"] == "FAIL" and v["fmpy"]["observable"] == "C_M1"
    assert v["fmpy"]["Cmax_pass"] is False and v["sbml"]["status"] == "missing"


def test_update_verdicts_merges_runs(tmp_path):
    fc.update_verdicts(tmp_path, [{"model": "A", "format": "sbml", "status": "PASS"}], 0.02)
    fc.update_verdicts(tmp_path, [{"model": "A", "format": "matlab", "status": "ERROR", "note": "x"},
                                  {"model": "B", "format": "sbml", "status": "PASS"}], 0.02)
    import json
    m = json.loads((tmp_path / "verdicts.json").read_text())["models"]
    assert set(m["A"]["formats"]) == {"sbml", "matlab"} and "B" in m


def test_docs_consistency_cell():
    from pharmacolib.docs import build
    ok = {"status": "PASS", "Cmax_pass": True, "AUC_pass": True}
    bad = {"status": "FAIL", "Cmax_diff_pct": 65.3, "AUC_diff_pct": 1.0, "Cmax_pass": False, "AUC_pass": True}
    assert "PASS" in build._consistency_cell("sbml", {"sbml": ok}, 0.02)
    cell = build._consistency_cell("fmi", {"fmpy": ok, "wasm": bad}, 0.02)
    assert "FAIL" in cell and "browser: Cmax +65.3 %" in cell and "AUC" not in cell.split("pk-check-why")[1]
    assert "reference" in build._consistency_cell("modelica", {"omc": {"status": "canonical"}}, 0.02)
    assert "not checked" in build._consistency_cell("matlab_simbio", {"sbml": ok}, 0.02)


def _mo_args(**kw):
    import argparse
    base = dict(drug=None, toxins=False, source=None, template=None, model=None, limit=0,
                dose="bolus", bolus_duration=1.0, mo_only=False)
    return argparse.Namespace(**{**base, **kw})


def test_models_without_a_payload_are_checked_through_their_mo(monkeypatch, tmp_path):
    d = tmp_path / "drug_x"
    (d / "models" / "modelica" / "pd").mkdir(parents=True)
    (d / "models" / "fmu_params").mkdir(parents=True)
    (d / "models" / "fmu").mkdir(parents=True)
    (d / "models" / "fmu_params" / "X_A_reference_params.json").write_text(
        '{"model_id": "X_A_reference", "template": "PK_1C", "observables": ["central.C"]}')
    (d / "models" / "modelica" / "X_A_reference.mo").write_text("model X_A_reference end X_A_reference;")
    (d / "models" / "modelica" / "X_B_reference.mo").write_text(
        "model X_B_reference\n  extends Pharmacolibrary.Pharmacokinetic.Models.PK_General_Linear(nComp = 2);\n"
        "  annotation(experiment(StartTime = 0, StopTime = 1036800, Tolerance = 1e-9));\nend X_B_reference;")
    (d / "models" / "fmu" / "X_B_reference.fmu").write_bytes(b"")
    (d / "models" / "modelica" / "pd" / "X_B_PD_y.mo").write_text(
        "model X_B_PD_y\n  extends Pharmacolibrary.Interfaces.PartialExposureResponseSweep(\n"
        "    E0 = 1, exposure_per_s = 0.001);\nequation\n  response = E0;\n"
        "  annotation(experiment(StartTime = 0, StopTime = 0.51, Interval = 0.00102));\nend X_B_PD_y;")
    (d / "models" / "modelica" / "pd" / "X_B_PD_z.mo").write_text(     # a class it cannot check
        "model X_B_PD_z\n  extends Some.Other.Class;\nend X_B_PD_z;")
    monkeypatch.setattr(fc, "entity_dirs", lambda *a: [d])

    ts = {t["model"]: t for t in fc.targets(_mo_args())}
    assert set(ts) == {"X_A_reference", "X_B_reference", "X_B_PD_y"}
    gl, pd = ts["X_B_reference"], ts["X_B_PD_y"]
    assert gl["payload"] == "" and gl["fmu"].endswith("X_B_reference.fmu") and gl["bolus"] == 1.0
    assert gl["params"]["observables"] == ["C_central"] and gl["params"]["stop_time"] == 1036800
    assert fc.kind(pd["template"]) == "pd" and pd["bolus"] is None and pd["fmu"] == ""
    assert pd["params"]["parameters"] == {"exposure_per_s": 0.001} and pd["params"]["stop_time"] == 0.51
    assert {t["model"] for t in fc.targets(_mo_args(mo_only=True))} == {"X_B_reference", "X_B_PD_y"}


def test_no_payload_means_no_webassembly(tmp_path):
    t = {"entity": "drug_x", "model": "X_B_PD_y", "payload": "", "params": {}, "template": "PD_x"}
    assert fc._wasm_job(tmp_path, t, tmp_path, 10) == "missing"
    assert fc.load_series(tmp_path, t, "wasm")["note"] == "missing"
