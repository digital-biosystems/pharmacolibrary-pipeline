"""PK_3M parent–metabolite models beyond Modelica: covariates in the builder, the linear network
the MATLAB / SBML / CellML exports are generated from, the reviewer's per-metabolite checks,
and — the point of it all — every format simulating the SAME curves as OpenModelica.

Cross-format tests skip when their simulator is not installed (roadrunner, libcellml + scipy,
octave, omc); the reference they all meet is an independent scipy integration of the network.
"""
import copy
import json
import shutil
import subprocess

import numpy as np
import pytest

from pharmacolib.export import fmu, network
from pharmacolib.pk import engineer_agent as ea
from pharmacolib.pk import reviewer_agent as ra
from test_engineer_3m import CLOP, P

MM = {"clopidogrel": {"g_per_mol": 321.822, "source": "drugbank"},
      "H4": {"g_per_mol": 355.8, "source": "pubchem"},
      "CA": {"g_per_mol": 307.8, "source": "pubchem"}}


def _rec(**over):
    rec = copy.deepcopy(CLOP)
    rec["molar_masses"] = copy.deepcopy(MM)
    rec.update(over)
    return rec


def _mo(rec):
    art = ea.ModelArtifacts(drug="clopidogrel", stem="S", population="p", record=rec)
    return ea._render_3m(art, model_name="M")[0]


def _net(rec=None):
    return network.three_m_network(rec or _rec(), "clopidogrel", "S", "p")


# ── the Modelica expression evaluator (FMU payload + network) ─────────────────────────────

def test_eval_modelica_expressions_and_nothing_else():
    c = {"Cl_ref": 2e-6, "cov_sex_0": 0.0, "cov_x_1": False, "cov_wt": 70.0}
    assert fmu.eval_modelica("Cl_ref*(1 + (0.315)*cov_sex_0)", c) == 2e-6
    assert fmu.eval_modelica("Cl_ref + (1e-7)*(if cov_x_1 then 1 else 0)", c) == 2e-6
    assert fmu.eval_modelica("Cl_ref*(cov_wt/70.0)^(0.75)", c) == pytest.approx(2e-6)
    assert fmu.eval_modelica("max((Cl_ref) - (3e-6), 0)", c) == 0.0
    assert fmu.eval_modelica('__import__("os").getcwd()', c) is None
    assert fmu.eval_modelica("Cl_ref.real", c) is None


def test_payload_reads_a_covariate_scaled_parameter():
    # before: `Cl = Cl_ref*(…)` was skipped and the FMU ran the TEMPLATE's default Cl
    mo = ('model m\n  parameter Real Cl_ref = 2.26e-06 "Cl [m3/s]";\n'
          '  parameter Real cov_gender_0 = 0 "gender covariate";\n'
          '  extends Pharmacolibrary.Pharmacokinetic.Models.PK_1C(\n    weight = 70.0,\n'
          '    Cl = Cl_ref*(1 + (0.315)*cov_gender_0),\n    Vd = 0.0489\n  );\nend m;\n')
    p = fmu.parameters_from_text(mo)
    assert p["Cl"] == 2.26e-06 and p["VdPerKg"] == pytest.approx(0.0489 / 70)


# ── covariates in PK_3M (point 3) ─────────────────────────────────────────────────────────

def test_parent_covariate_scales_clearance_and_its_split():
    rec = _rec()
    rec["parameters"].append({"parameter_id": "Q900", "form": "power", "value": "0.75",
                              "covariate": "weight", "center": "70", "compound": "",
                              "appears_in": ["Q22"], "label_verbatim": "theta_wt_cl"})
    mo = _mo(rec)
    assert "parameter Real Q22_ref = 0.0025714666666666664" in mo
    assert "cov_weight" in mo and "q1_m11 = 0.12*(Q22_ref*(cov_weight/70.0)^(0.75))" in mo
    assert "CL1 = max(" in mo
    p = fmu.parameters_from_text(mo)                         # typical subject = the numbers
    assert p["q1_m11"] == pytest.approx(0.12 * 0.0025714666666666664)
    assert p["CL1"] == pytest.approx(0.04 * 0.0025714666666666664)
    assert "covariate effects applied (1): theta_wt_cl" in mo


def test_covariate_on_an_ambiguous_target_is_not_applied():
    # Jung_2024: untagged fm effects, but fm belongs to two metabolites
    rec = _rec()
    rec["parameters"].append({"parameter_id": "Q900", "form": "power", "value": "-0.45",
                              "covariate": "im", "compound": "", "appears_in": ["Q45"],
                              "label_verbatim": "theta_fm_im_power"})
    mo = _mo(rec)
    assert "_ref" not in mo.split("extends")[0]
    assert "NOT applied (target parameter ambiguous): theta_fm_im_power" in mo


# ── the network (point 2) ─────────────────────────────────────────────────────────────────

def test_network_conserves_molecules_across_conversion():
    net = _net()
    net["eliminations"] = []
    ids, K = network.rate_matrix(net)
    mw = {c["id"]: net["molar_masses"][o] for o, c in
          [(o, next(x for x in net["compartments"] if x["id"] == cid))
           for o, cid in net["outputs"].items()]}
    mol = {c["id"]: c["molecule"] for c in net["compartments"]}
    by_mol = {mol[cid]: mw[cid] for cid in mw}
    for j, src in enumerate(ids):                       # d(Σ A_i/MW_i)/dt has no A_j term
        assert sum(K[i][j] / by_mol[mol[ids[i]]] for i in range(len(ids))) \
            == pytest.approx(0.0, abs=1e-12)


def _reference_cmax(net, t_end=24.0, n=48001):
    """Independent scipy integration of the network with the template's dose pulse."""
    solve_ivp = pytest.importorskip("scipy.integrate").solve_ivp
    ids, K = network.rate_matrix(net)
    K = np.array(K)
    oral = net["route"] == "oral"
    di = ids.index(net["dose_into"])
    t1, t2 = net["dose_start"], net["dose_start"] + net["dose_duration"]
    rin = net["F"] * net["dose"] / net["dose_duration"]

    def f(on):
        def rhs(t, y):
            a = y[1:] if oral else y
            da = K @ a
            r = rin if on else 0.0
            if oral:
                ab = net["ka"] * y[0]
                da[di] += ab
                return np.r_[r - ab, da]
            da[di] += r
            return da
        return rhs

    grid = np.linspace(0, t_end, n)
    y = np.zeros(len(ids) + oral)
    T, Y = [], []
    for a, b, on in ((0, t1, False), (t1, t2, True), (t2, t_end, False)):
        te = grid[(grid >= a) & (grid <= b)]
        s = solve_ivp(f(on), (a, b), y, t_eval=np.unique(np.r_[a, te, b]), method="LSODA",
                      rtol=1e-10, atol=1e-14)
        T += list(s.t)
        Y += list(s.y.T)
        y = s.y[:, -1]
    Y = np.array(Y)
    V = {c["id"]: c["V"] for c in net["compartments"]}
    return {o: (Y[:, ids.index(cid) + oral] / V[cid]).max() for o, cid in net["outputs"].items()}


@pytest.fixture(scope="module")
def ref():
    return _reference_cmax(_net())


def test_sbml_matches_the_network(ref, tmp_path):
    # roadrunner runs in its own process: its bundled libsbml and python-libsbml (simplesbml)
    # in one interpreter segfault
    pytest.importorskip("simplesbml")
    import importlib.util
    if importlib.util.find_spec("roadrunner") is None:
        pytest.skip("roadrunner not installed")
    from pharmacolib.export import sbml
    xml = sbml.build_network_sbml(_net(), name="m")
    import libsbml
    doc = libsbml.readSBMLFromString(xml)
    doc.checkConsistency()
    errs = [doc.getError(i).getMessage() for i in range(doc.getNumErrors())
            if doc.getError(i).getSeverity() >= libsbml.LIBSBML_SEV_ERROR]
    assert not errs, errs[:2]
    (tmp_path / "m.sbml").write_text(xml)
    code = ("import roadrunner, json, sys\n"
            f"r = roadrunner.RoadRunner({str(tmp_path / 'm.sbml')!r})\n"
            "r.integrator.relative_tolerance, r.integrator.absolute_tolerance = 1e-10, 1e-14\n"
            f"o = {list(ref)!r}\n"
            "res = r.simulate(0, 24, 48001, ['time'] + o)\n"
            "print(json.dumps({k: float(res[:, i + 1].max()) for i, k in enumerate(o)}))\n")
    out = subprocess.run(["python", "-c", code], check=True, capture_output=True, text=True)
    got = json.loads(out.stdout.strip().splitlines()[-1])
    for o in ref:
        assert got[o] == pytest.approx(ref[o], rel=1e-5), o


def test_cellml_matches_the_network(ref, tmp_path):
    pytest.importorskip("libcellml")
    from pharmacolib.export import cellml
    net = _net()
    (tmp_path / "m.cellml").write_text(cellml.build_network_cellml(net, name="m"))
    from pharmacolib.export.network import runner_words
    (tmp_path / "run_m.py").write_text(cellml._RUNNER_NETWORK_PY.format(
        **runner_words(net), name="m", tstop=24, outs=net["labels"],
        edges=[net["dose_start"], net["dose_start"] + net["dose_duration"]])
        .replace("2001)", "48001)"))
    subprocess.run(["python", str(tmp_path / "run_m.py")], check=True, capture_output=True)
    d = json.loads((tmp_path / "m.json").read_text())
    for o in ref:
        assert max(d[o + "_mg_per_L"]) == pytest.approx(ref[o], rel=1e-5), o


@pytest.mark.skipif(not shutil.which("octave"), reason="octave not installed")
def test_matlab_matches_the_network(ref, tmp_path):
    from pharmacolib.export import matlab
    (tmp_path / "m_params.m").write_text(matlab.network_params_m("m_params", "clopidogrel",
                                                                _net(), "S"))
    (tmp_path / "network_rhs.m").write_text(matlab._NETWORK_RHS_M)
    (tmp_path / "simulate_network.m").write_text(matlab._SIMULATE_NETWORK_M)
    out = subprocess.run(["octave", "--no-gui", "--quiet", "--eval",
                          "p = m_params(); o = simulate_network(p, 0:0.0005:24); "
                          "fprintf('%.12g\\n', o.Cmax)"],
                         cwd=tmp_path, check=True, capture_output=True, text=True).stdout
    got = [float(x) for x in out.split()]
    for o, g in zip(ref, got):
        assert g == pytest.approx(ref[o], rel=1e-5), o


@pytest.mark.skipif(not shutil.which("omc"), reason="OpenModelica not installed")
def test_modelica_matches_the_network(ref, tmp_path):
    """The automated simulation test: the rendered PK_3M model, simulated by OpenModelica,
    against the network every other format is generated from."""
    pytest.importorskip("OMPython")
    from OMPython import OMCSessionZMQ
    lib = ea._default_libraries()
    (tmp_path / "M.mo").write_text(_mo(_rec()))
    omc = OMCSessionZMQ()
    try:
        omc.sendExpression(f'cd("{tmp_path}")')
        for f in lib:
            assert omc.sendExpression(f'loadFile("{f}")'), f
        assert omc.sendExpression(f'loadFile("{tmp_path}/M.mo")')
        r = omc.sendExpression("simulate(M, stopTime=86400, numberOfIntervals=172800, "
                               "tolerance=1e-10)")
        res = r["resultFile"]
        assert res, r
        for o in ref:
            y = np.array(omc.sendExpression(f'readSimulationResult("{res}", {{{o}}})')[0])
            assert y.max() * 1000 == pytest.approx(ref[o], rel=1e-5), o     # kg/m3 → mg/L
    finally:
        omc.sendExpression("quit()")


def test_iv_central_template_builds_a_network_without_depot():
    rec = _rec(template_fit={"template": "parent_metabolite_central",
                             "pharmacolibrary": "PK_3M_9C", "reason": "t"})
    rec["parameters"] = [p for p in rec["parameters"]
                         if p["parameter_id"] not in ("Q369", "Q49", "Q83")]
    net = _net(rec)
    assert net["route"] == "iv_bolus" and net["dose_into"] == "central"
    assert net["dose_start"] == pytest.approx(60 / 3600) and net["F"] == 1.0
    assert {t["param"] for t in net["transfers"]} >= {"q1_m11", "q1_m21"}
    got = _reference_cmax(net)
    assert all(v > 0 for v in got.values())


# ── reviewer (point 4) ───────────────────────────────────────────────────────────────────

def test_reviewer_judges_each_metabolite():
    rec = _rec()
    mo = _mo(rec)
    sim = {"outputs": {"C_central": {"cmax": 4.1e-6, "tmax": 2500},
                       "C_M1": {"cmax": 1.5e-4, "tmax": 2400}, "C_M2": {"cmax": 0.0}}}
    tg = [{"quantity": "cmax", "value": 0.15, "unit": "mg/L", "scenario": "reference",
           "source": "t", "label": "H4 Cmax"}]
    cs = {c["id"]: c for c in ra.check_metabolites(rec, mo, sim, tg, 0.2)}
    assert cs["T3_metabolite_built[H4]"]["status"] == "pass"
    assert cs["T3_metabolite_output[H4]"]["status"] == "pass"
    assert cs["T3_metabolite_output[CA]"]["status"] == "fail"       # flat metabolite curve
    assert cs["T3_molar_mass[H4]"]["status"] == "pass"
    assert cs["T1_cmax[H4]"]["status"] == "pass"                    # vs C_M1, not the parent

    rec2 = _rec(molar_masses={})
    cs2 = {c["id"]: c for c in ra.check_metabolites(rec2, _mo(rec2), sim, [], 0.2)}
    assert cs2["T3_molar_mass[H4]"]["status"] == "fail"
    assert cs2["T3_molar_mass[H4]"]["kind"] in ra.ADVISORY_CHECK_KINDS   # a caveat, not a fault
