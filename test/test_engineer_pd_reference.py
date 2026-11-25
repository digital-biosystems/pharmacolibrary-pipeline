"""The engineer's Jung_2024 PD model against Pharmacolibrary's hand-written
Examples/Clopidogrel/PD_dose_response.mo: same class, same parameters (the paper's units), same
curve."""
import re
from pathlib import Path

import pytest

from pharmacolib.pk import engineer_pd as e

from pharmacolib import paths as _paths

REF = _paths.modelica_library_dir() / "Examples" / "Clopidogrel" / "PD_dose_response.mo"

JUNG = {  # the curated Jung_2024::PRU record, as PD v3 writes it
    "stem": "Jung_2024", "model_family": "indirect_response_iv", "effect_direction": "stimulation",
    "effect_form": "proportional", "status": "extracted",
    "response": {"abbrev": "PRU", "name": "P2Y12 reaction unit", "unit_verbatim": ""},
    "driver": {"kind": "pk_record", "driver_compound": "clopidogrel H4",
               "driver_unit_verbatim": "ng/mL"},
    "parameters": [
        {"parameter_id": "Q327", "label_verbatim": "Kin", "value": "1.225", "unit_verbatim": ""},
        {"parameter_id": "Q328", "label_verbatim": "Kout", "value": "0.006", "unit_verbatim": "h-1"},
        {"parameter_id": "Q320", "label_verbatim": "Emax", "value": "57.84", "unit_verbatim": ""},
        {"parameter_id": "Q321", "label_verbatim": "EC50", "value": "67.32",
         "unit_verbatim": "ng/mL", "unit_system": "driver_concentration"},
        {"parameter_id": "Q325", "label_verbatim": "Hill", "value": "1.851", "unit_verbatim": ""},
        {"parameter_id": "Q324", "label_verbatim": "baseline PRU", "value": "212.67",
         "unit_verbatim": ""}]}


def _ref_params() -> dict:
    t = REF.read_text(encoding="utf-8")
    block = t[t.index("IndirectTurnoverSweep("):t.index(");")]
    return {k: float(v) for k, v in re.findall(r"(\w+)\s*=\s*([0-9.eE+-]+)", block)}


@pytest.mark.skipif(not REF.is_file(), reason="Pharmacolibrary checkout not present")
def test_jung_2024_matches_the_pharmacolibrary_example():
    b = e.bind_pd_sweep(JUNG, drug="clopidogrel")
    ref = _ref_params()
    assert b["template"] == "turnover" and b["mechanism"] == "IV"
    assert b["E0"] == pytest.approx(ref["E0"])            # the STATED baseline, not Kin/Kout
    assert b["Emax"] == pytest.approx(ref["Emax"])
    assert b["gamma"] == pytest.approx(ref["gamma"])
    xf = b["units"]["exposure"]["factor"]                   # ng/mL → kg/m3
    assert b["EC50"] / xf == pytest.approx(ref["EC50"])
    name, mo = e.render_pd_sweep_mo("clopidogrel", "Jung_2024", b)
    assert "extends Pharmacolibrary.Pharmacodynamic.IndirectTurnoverSweep(" in mo
    assert "EC50 = 6.732e-05" in mo and "Documentation(info" in mo
    # the same curve: response at 0, EC50 and the asymptote, in the reference's algebra
    pts = e.check_points(b)
    frac = lambda c: c ** ref["gamma"] / (ref["EC50"] ** ref["gamma"] + c ** ref["gamma"])  # noqa: E731
    for c, key in ((0.0, "at_0"), (ref["EC50"], "at_EC50")):
        assert pts[key] == pytest.approx(ref["E0"] / (1 + ref["Emax"] * frac(c)))
    assert pts["at_inf"] == pytest.approx(ref["E0"] / (1 + ref["Emax"]))


def test_the_sweep_range_shows_where_the_curve_moves():
    # 10×EC50 (673 ng/mL) drew Jung_2024 as a cliff then a flat line — the web simulator looked
    # constant; the range follows the half-change exposure (~7.4 ng/mL), at least 1.5×EC50
    b = e.bind_pd_sweep(JUNG, drug="clopidogrel")
    xf = b["units"]["exposure"]["factor"]
    rng = e.sweep_stop(b) / xf
    assert 95 < rng < 110
    _, mo = e.render_pd_sweep_mo("clopidogrel", "Jung_2024", b)
    assert "StopTime = 110," in mo
    # a direct sigmoid Emax keeps 10×EC50
    assert e.sweep_stop({"template": "sigmoid_emax", "EC50": 2.0, "gamma": 1.0}) == 20.0


def test_reviewer_direction_follows_the_turnover_mechanism(tmp_path):
    # IDR-IV: the drug STIMULATES loss, so the response FALLS — not a sign error (Jung_2024 was
    # rejected as one); an IDR-IV record that says 'inhibition' contradicts its own mechanism
    from pharmacolib.pk import reviewer_pd as rp
    b = e.bind_pd_sweep(JUNG, drug="clopidogrel")
    dev = {"kind": "pd_sweep", "record": "Jung_2024::PRU", "model_id": "M", "template": b["template"],
           "mechanism": b["mechanism"], "ss_form": b["ss_form"], "parameters": {k: b[k] for k in ("E0", "Emax", "EC50", "gamma", "slope")},
           "check_points": e.check_points(b), "units": b["units"], "driver": {"compound": "clopidogrel H4"},
           "defaulted": [], "flags": []}
    t2 = lambda r: next(c for c in r["checks"] if c["id"] == "T2_direction")  # noqa: E731
    ok = rp.review_sweep({**dev, "effect_direction": "stimulation"}, drug="clopidogrel", drug_dir=tmp_path)
    assert t2(ok)["status"] == "pass" and "IDR-IV" in t2(ok)["expected"]
    bad = rp.review_sweep({**dev, "effect_direction": "inhibition"}, drug="clopidogrel", drug_dir=tmp_path)
    assert t2(bad)["status"] == "fail" and "contradicts" in t2(bad)["note"]


def test_a_second_record_of_one_response_gets_its_own_model_id():
    a = e.pd_sweep_model_id("brexpiprazole", "Wong_2021", "occupancy", "Wong_2021::occupancy")
    b2 = e.pd_sweep_model_id("brexpiprazole", "Wong_2021", "occupancy", "Wong_2021::occupancy::2")
    assert a == "Brexpiprazole_Wong2021_PD_occupancy" and b2 == a + "_2"
    assert e.pd_sweep_model_id("linagliptin", "Retlich_2015", "DPP-4", "Retlich_2015::DPP_4") \
        .endswith("_PD_dpp_4")


def test_rebuild_drug_runs_every_downstream_step(monkeypatch, tmp_path):
    # the PD-only rebuild must also export and bundle — Graham_1996's Models tab stayed empty
    calls = []
    from pharmacolib import paths
    from pharmacolib.export import fmu, pd_sweep
    from pharmacolib.pk import bundle, reviewer_pd
    monkeypatch.setattr(paths, "find_drug_dir", lambda d: tmp_path)
    monkeypatch.setattr(e, "engineer_pd_sweeps", lambda d, write: (calls.append("sweeps"), [
        {"model_id": "M", "binding": {}}])[1])
    monkeypatch.setattr(pd_sweep, "export_drug", lambda d: calls.append("export"))
    monkeypatch.setattr(fmu, "write_payloads", lambda d, p: calls.append("payloads"))
    monkeypatch.setattr(reviewer_pd, "review_drug", lambda d, write: calls.append("review") or {})
    monkeypatch.setattr(bundle, "bundle_drug", lambda d, **k: calls.append("bundle") or {})
    e.rebuild_drug("x")
    assert calls == ["sweeps", "export", "payloads", "review", "bundle"]
