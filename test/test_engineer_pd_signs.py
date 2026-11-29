"""PD binding: a log-scale potency, a negative Hill slope, a non-potency EC50 and a turnover
record without a baseline (engineer_pd.bind_pd_sweep)."""
import math

import pytest

from pharmacolib.pk import engineer_pd as ep


def _p(pid, label, value, unit=""):
    return {"parameter_id": pid, "label_verbatim": label, "value": value, "unit_verbatim": unit,
            "source": ["table"]}


def _rec(family, params, direction="unknown"):
    return {"model_family": family, "effect_direction": direction, "parameters": params,
            "driver": {"kind": "concentration", "driver_unit_verbatim": "nM"},
            "response": {"abbrev": "R", "name": "response", "unit_verbatim": ""}}


def test_log_molar_potency_is_bound_linear_and_sweeps_forward():
    b = ep.bind_pd_sweep(_rec("sigmoid_emax", [_p("Q320", "Emax", 0.98), _p("Q321", "EC50", -8.17, "log M")]))
    assert b["EC50"] == pytest.approx(10 ** -8.17 / 1e-9) and b["units"]["EC50"]["display_unit"] == "nM"
    assert any(f.startswith("log_potency") for f in b["flags"])
    _, mo = ep.render_pd_sweep_mo("x", "Bai_2010", {**b, "record_key": "Bai_2010::R"})
    stop = float(mo.split("StopTime = ")[1].split(",")[0])
    assert stop > 0


def test_negative_ec50_on_a_linear_scale_is_refused():
    b = ep.bind_pd_sweep(_rec("sigmoid_emax", [_p("Q320", "Emax", 0.3), _p("Q321", "EC50", -0.355, "nM")]))
    assert b["refused"] and "not > 0" in b["refused"]


def test_negative_hill_slope_with_imax_is_flipped_once():
    b = ep.bind_pd_sweep(_rec("sigmoid_emax", [_p("Q323", "Imax", 1.0), _p("Q321", "EC50", 2.0, "ng/mL"),
                                               _p("Q325", "Hill slope", -0.9)]))
    assert b["gamma"] == pytest.approx(0.9) and b["Emax"] == pytest.approx(-1.0)
    cp = ep.check_points(b)
    assert cp["at_0"] == 0 and cp["at_inf"] == pytest.approx(-1.0)      # decreasing, once


def test_negative_hill_slope_with_positive_emax_moves_the_decrease_to_emax():
    b = ep.bind_pd_sweep(_rec("sigmoid_emax", [_p("Q320", "Emax", 1.0), _p("Q321", "EC50", 2.0, "ng/mL"),
                                               _p("Q325", "Hill", -3.3)]))
    assert b["gamma"] == pytest.approx(3.3) and b["Emax"] == pytest.approx(-1.0)


def test_turnover_without_baseline_is_relative_to_it():
    b = ep.bind_pd_sweep(_rec("indirect_response_iv", [_p("Q320", "Emax", 1.5), _p("Q321", "EC50", 14.93, "mg/L")]))
    assert b["E0"] == 1.0 and "E0" in b["defaulted"]
    cp = ep.check_points(b)
    assert cp["at_0"] == 1.0 and 0 < cp["at_inf"] < 1 and math.isfinite(cp["at_EC50"])
