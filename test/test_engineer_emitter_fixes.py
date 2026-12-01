"""Two emitter fixes the format consistency check found (2026-12-01).

PK_General_Linear models carried no dose: they ran on the class defaults (100 mg into central)
while their SBML/CellML/MATLAB dosed the paper's amount through a depot. Log-linear PD sweeps
evaluated log(0) at the sweep's start: OpenModelica stopped, CellML raised, SBML/MATLAB wrote
−inf."""
import copy
import math
import re
from pathlib import Path

import yaml

from pharmacolib.export import pd_sweep as ps
from pharmacolib.pk import engineer_agent as ea
from pharmacolib.pk import engineer_pd as pd


def P(pid, v, comp=""):
    return {"parameter_id": pid, "value": str(v), "value_si": v, "compound": comp}


GL = {"measured_compound": "testdrug", "parameterization": "mechanistic",
      "topology_template": "general_linear",
      "parameters": [P("Q22", 4e-6), P("Q61", 0.03)]}


def _gl(rec):
    art = ea.ModelArtifacts(drug="testdrug", stem="Synthetic_2026", population="reference", record=rec)
    return ea._render_general_linear(art, model_name="M")


def test_general_linear_iv_carries_the_dose():
    mo, dfl = _gl(GL)
    assert re.search(r"adminMass = [0-9.e-]+", mo) and "F = 1," in mo
    assert "adminDuration = 600" in mo and "redeclare" not in mo
    assert mo.count("F = ") == 1                     # F no longer written twice


def test_general_linear_enteral_redeclares_the_dose_source():
    rec = copy.deepcopy(GL)
    rec["parameters"].append(P("Q49", 1.1e-3))       # ka [1/s]
    rec["bioavailability"] = {"form": "constant", "theta": 0.6}
    mo, dfl = _gl(rec)
    assert ("redeclare Pharmacolibrary.Sources.PeriodicDose_Enteral dose(adminPeriod = adminPeriod, "
            "adminMass = adminMass, doseCount = adminCount, adminDuration = adminDuration, F = F, "
            "firstAdminTime = adminTime, ka = 0.0011, Tlag = 0") in mo
    assert "F = 0.6," in mo and "F" not in dfl and "ka" not in dfl
    assert mo.rstrip().endswith("end M;") and re.search(r"\)\n  \);", mo)   # the redeclare closes the list


FIX = Path(__file__).parent / "fixtures" / "pd_sweep" / "tamoxifen__van_2026__QTcF.yaml"


def _log_linear():
    fx = yaml.safe_load(FIX.read_text(encoding="utf-8"))
    rec = copy.deepcopy(fx["record"])
    rec["model_family"] = "log_linear"
    b = pd.bind_pd_sweep(rec, drug=fx["drug"])
    return fx, b


def test_log_linear_sweep_is_finite_at_zero_exposure():
    fx, b = _log_linear()
    assert b["ss_form"] == pd.LOG_LINEAR_FORM
    mid, mo = pd.render_pd_sweep_mo(fx["drug"], "van_2026", b)
    stop = float(re.search(r"StopTime = ([0-9.e+-]+)", mo).group(1))
    per_s = float(re.search(r"exposure_per_s = ([0-9.e+-]+)", mo).group(1))
    floor = float(re.search(r"exposure_min = ([0-9.e+-]+)", mo).group(1))
    assert math.isclose(floor, stop * per_s / 500, rel_tol=1e-6)
    assert "response = E0 + slope*log(max(exposure, exposure_min));" in mo


def test_log_linear_exports_hold_the_same_floor():
    form = pd.LOG_LINEAR_FORM
    sbml = ps._expr_infix(form, pow_op="^", log_fn="ln", piecewise_max=True)
    assert sbml == "E0 + slope*ln(piecewise(exposure, exposure > exposure_min, exposure_min))"
    assert "<piecewise>" in ps._mathml(form) and "<ci>exposure_min</ci>" in ps._mathml(form)
    assert ps._expr_matlab(form) == "E0 + slope.*log(max(exposure, exposure_min))"
    py = ps._expr_infix(form, pow_op="**")              # the CellML script's own evaluation
    E0, slope, exposure_min = 1.0, 2.0, 1e-3
    for exposure in (0.0, 1e-3, 1.0):
        v = eval(py, {"log": math.log, "max": max}, locals())
        assert math.isfinite(v)
    entry = {"model_id": "M", "dev": {"parameters": {"slope": 2.0}}, "stop_time": 1000.0,
             "exposure_per_s": 1e-3, "exposure_min": None}
    assert math.isclose(ps._params(entry)["exposure_min"], 1000.0 * 1e-3 / 500)


def test_exports_translate_a_mammillary_general_linear_mo(tmp_path):
    from pharmacolib.export.matlab import general_linear_from_mo
    mo = tmp_path / "M.mo"
    mo.write_text(
        "model M\n  extends Pharmacolibrary.Pharmacokinetic.Models.PK_General_Linear(\n"
        "    nComp = 3, centralIdx = 1,\n    V = {0.02, 0.1, 0.05},\n    CLelim = {2e-06, 0.0, 0.0},\n"
        "    nEdge = 4,\n    edge = {{1, 2}, {2, 1}, {1, 3}, {3, 1}},\n"
        "    CLedge = {1e-06, 1e-06, 5e-07, 5e-07},\n    F = 0.8,\n    adminMass = 4e-05,\n"
        "    adminDuration = 600,\n    adminCount = 1,\n"
        "    redeclare Pharmacolibrary.Sources.PeriodicDose_Enteral dose(adminPeriod = adminPeriod, "
        "adminMass = adminMass, doseCount = adminCount, adminDuration = adminDuration, F = F, "
        "firstAdminTime = adminTime, ka = 0.001, Tlag = 1800)\n  );\nend M;\n")
    p = general_linear_from_mo(mo)
    assert p["ncmt"] == 3 and p["route"] == "oral" and p["Vc"] == 20.0 and p["Vp"] == [100.0, 50.0]
    assert p["CL"] == 7.2 and p["Q"] == [3.6, 1.8] and p["ka"] == 3.6 and p["F"] == 0.8
    assert p["Tlag"] == 0.5 and p["dose"] == 40.0
    # not mammillary (a peripheral → peripheral edge): no translation, the record is used
    mo.write_text(mo.read_text().replace("{3, 1}}", "{2, 3}}"))
    assert general_linear_from_mo(mo) is None
