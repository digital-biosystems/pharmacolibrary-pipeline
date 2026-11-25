"""PD6 fixtures — the five extracted PD records under test/fixtures/pd_sweep gate the sweep
emission (pk.engineer_pd: PD1 render, PD2 binding + P9 column preference, PD3 units, PD5's
closed-form check points). expected.yaml is hand-authored from the papers; the records are
frozen verbatim from the KB's _interpretpd.yaml on 2026-09-21."""
from __future__ import annotations

import glob
from pathlib import Path

import pytest
import yaml

from pharmacolib.pk import engineer_pd as pd

FIX = Path(__file__).parent / "fixtures" / "pd_sweep"
EXPECTED = yaml.safe_load((FIX / "expected.yaml").read_text(encoding="utf-8"))
CASES = sorted(EXPECTED)


def _fixture(name: str) -> dict:
    return yaml.safe_load((FIX / f"{name}.yaml").read_text(encoding="utf-8"))


def _bind(name: str):
    fx = _fixture(name)
    return fx, pd.bind_pd_sweep(fx["record"], drug=fx["drug"])


@pytest.mark.parametrize("name", CASES)
def test_binding_matches_expected(name):
    exp = EXPECTED[name]
    fx, b = _bind(name)
    assert b is not None and not b.get("refused"), b
    assert b["template"] == exp["template"]
    if "mechanism" in exp:
        assert b["mechanism"] == exp["mechanism"]
    for k in ("E0", "Emax", "EC50", "gamma", "slope"):
        if k in exp:
            assert b[k] == pytest.approx(exp[k], rel=1e-3), k
    assert sorted(b["defaulted"]) == sorted(exp["defaulted"])
    for f in exp.get("flags_contain", []):
        assert any(fl.startswith(f) for fl in b["flags"]), (f, b["flags"])
    if exp.get("flags") == []:
        assert b["flags"] == []
    assert b["units"]["exposure"]["display_unit"] == exp["exposure_unit"]


@pytest.mark.parametrize("name", [n for n in CASES if "bound" in EXPECTED[n]])
def test_p9_column_preference_and_variability_rows(name):
    # Final over base (Wen), estimate over SD (Jung), estimate over RSE and never a
    # 'BSV on …' row (Pan), the off-drug intercept over 'Baseline QTcF' (van).
    exp = EXPECTED[name]
    _, b = _bind(name)
    for pname, want in exp["bound"].items():
        got = b["bound"][pname]
        assert got["parameter_id"] == want["parameter_id"], (pname, got)
        assert got["value"] == pytest.approx(want["value"]), (pname, got)
        if "label" in want:
            assert got["label"] == want["label"], (pname, got)


@pytest.mark.parametrize("name", CASES)
def test_check_points_are_the_records_algebra(name):
    exp = EXPECTED[name]
    _, b = _bind(name)
    cp = pd.check_points(b)
    for k, v in exp["check_points"].items():
        assert cp[k] == pytest.approx(v, rel=1e-3, abs=1e-9), (k, cp)


@pytest.mark.parametrize("name", CASES)
def test_render_extends_the_right_class(name):
    exp = EXPECTED[name]
    fx, b = _bind(name)
    mid, mo = pd.render_pd_sweep_mo(fx["drug"], fx["key"].split("::")[0], b)
    assert mid == exp["model_id"]
    assert f"extends {exp['extends']}(" in mo
    assert mo.startswith(f"model {mid}\n") and mo.rstrip().endswith(f"end {mid};")
    if "equation" in exp:
        assert exp["equation"] in mo
    if exp["extends"].endswith(("SigmoidEmaxSweep", "IndirectTurnoverSweep", "LinearSweep")):
        assert "\nequation" not in mo          # the library class holds the algebra


def test_column_rank_orders_final_over_estimate_over_base_and_refuses_uncertainty():
    r = pd.column_rank
    assert r("Imax (mg/dL) — Final model") < r("Imax (mg/dL) — Base model")
    assert r("E max — Population mean") is not None
    assert r("E max — Standard deviation") is None
    assert r("k out (/day) — RSE (%)") is None
    assert r("BSV on baseline (%) — Estimate") is None      # a variability ROW
    assert r("Intercept (off‐drug) (ms) — Estimate (SE)") is not None   # estimate (SE) IS the estimate
    assert r("E 0 (sec)") is not None                       # single-column value


def test_to_si_units():
    assert pd.to_si("1920", "ng/mL")["value_si"] == pytest.approx(1.92e-3)
    assert pd.to_si("7.6", "mg/dL")["value_si"] == pytest.approx(0.076)
    assert pd.to_si("116", "nmol/L")["si_unit"] == "mol/m3"
    assert pd.to_si("148", "sec")["si_unit"] == "s"
    # a slope's 'A/B/C' is A per (B/C): 0.01 ms per ng/mL = 10 s·m3/kg, not 1e13
    assert pd.to_si("0.01", "ms/ng/mL", slope=True)["value_si"] == pytest.approx(10.0)
    # a count / score is display-only: value kept, flagged
    c = pd.to_si("212.67", "PRU")
    assert c["display_only"] and c["value_si"] == pytest.approx(212.67)


def test_non_sweep_family_is_none_and_missing_potency_is_refused():
    assert pd.bind_pd_sweep({"model_family": "effect_compartment", "parameters": []}) is None
    b = pd.bind_pd_sweep({"model_family": "emax", "parameters": [
        {"parameter_id": "Q320", "value": "1", "unit_verbatim": ""}]})
    assert b["refused"] and "EC50" in b["refused"]


def test_every_fixture_file_has_an_expectation():
    files = {Path(f).stem for f in glob.glob(str(FIX / "*__*.yaml"))}
    assert files == set(CASES)


# ── PD5: the sweep reviewer (arithmetic only; no KB, no FMU) ───────────────────────────────

from pharmacolib.pk import reviewer_pd as rpd


def _review(name, names, direction=None):
    fx, b = _bind(name)
    mid, _ = pd.render_pd_sweep_mo(fx["drug"], fx["key"].split("::")[0], b)
    dev = pd._deviation_report(fx["drug"], fx["key"], mid, b)
    dev["effect_direction"] = direction or fx["record"].get("effect_direction")
    return rpd.review_sweep(dev, drug=fx["drug"], names=names)


def test_reviewer_verdicts_on_the_fixtures():
    # a sweep that passes is 'simulated': no PD check compares it with the paper's values
    r = _review("argatroban__Cox_2004__ACT", {"argatroban"})
    assert r["final_status"] == "simulated" and r["advisory_reasons"]       # caveat kept
    r = _review("allopurinol__Wen_2023__SU", {"allopurinol", "oxypurinol"})
    assert r["final_status"] == "simulated" and r["route_to"] == "none"
    r = _review("tamoxifen__van_2026__QTcF", {"tamoxifen"})
    assert r["final_status"] == "rejected" and any("off_target" in b for b in r["blocking_reasons"])
    assert _review("clopidogrel__Jung_2024__PRU", {"clopidogrel", "clopidogrel h4"})["final_status"] == "simulated"


def test_reviewer_catches_a_contradicted_direction_and_a_broken_check_point():
    r = _review("argatroban__Cox_2004__ACT", {"argatroban"}, direction="inhibition")
    assert r["final_status"] == "rejected" and any(b.startswith("T2") for b in r["blocking_reasons"])
    fx, b = _bind("argatroban__Cox_2004__ACT")
    mid, _ = pd.render_pd_sweep_mo(fx["drug"], "Cox_2004", b)
    dev = pd._deviation_report(fx["drug"], fx["key"], mid, b)
    dev["check_points"]["at_EC50"] = 999.0                # a deviation record that lies
    r = rpd.review_sweep(dev, drug="argatroban", names={"argatroban"})
    assert any(b.startswith("T1") for b in r["blocking_reasons"])


def test_on_target_accepts_metabolites_and_synonyms_and_unnamed():
    names = {"allopurinol", "oxypurinol", "zyloprim"}
    assert pd.is_on_target("oxypurinol", names)
    assert pd.is_on_target("Zyloprim", names)
    assert pd.is_on_target("", names) and pd.is_on_target("unknown", names)
    assert not pd.is_on_target("febuxostat", names)
    assert pd.is_on_target("clopidogrel H4", {"clopidogrel"})   # substring: a named metabolite
