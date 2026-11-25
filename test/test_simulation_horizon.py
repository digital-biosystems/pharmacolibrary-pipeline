"""A day is the wrong horizon for a weekly analogue: semaglutide's terminal half-life is
about 7.5 days, so a 24 h simulation shows the absorption limb and nothing else."""
import math

from pharmacolib.pk.engineer_agent import simulation_horizon, _exp_stop


def _rec(**params):
    ps = []
    for pid, si in params.items():
        ps.append({"parameter_id": pid, "value_si": si, "value": si, "compound": "x"})
    return {"measured_compound": "x", "parameters": ps, "parameterization": "apparent"}


# semaglutide Carlsson_2018: CL/F 0.048 L/h, V/F 12.5 L, ka 0.0286 1/h
SEMA = _rec(Q27=1.3333e-08, Q76=0.0125, Q49=7.9444e-06)
# a short-half-life oral drug (ibuprofen-like): CL 6 L/h, V 10 L
SHORT = _rec(Q22=1.667e-06, Q61=0.010, Q49=5.6e-04)


def test_a_weekly_analogue_gets_weeks_not_a_day():
    s, basis = simulation_horizon(SEMA)
    assert basis == "derived"
    assert s / 86400 > 20                      # weeks, not hours
    assert s / 86400 <= 60                     # and not a year


def test_a_short_half_life_drug_keeps_the_day():
    s, _ = simulation_horizon(SHORT)
    assert s == 86400.0


def test_a_record_the_paper_timed_uses_that_window():
    rec = dict(SEMA)
    rec["study_design"] = {"duration_s": 35 * 86400}
    s, basis = simulation_horizon(rec)
    assert basis == "reported" and s == 35 * 86400


def test_a_reported_window_is_still_bounded():
    rec = dict(SEMA)
    rec["study_design"] = {"duration_s": 5 * 365 * 86400}      # five years
    s, _ = simulation_horizon(rec)
    assert s == 180 * 86400
    rec["study_design"] = {"duration_s": 600}                  # ten minutes
    s, _ = simulation_horizon(rec)
    assert s == 86400.0                                        # never below the old default


def test_a_record_with_no_disposition_falls_back_to_the_day():
    s, basis = simulation_horizon(_rec(Q49=5.6e-04))
    assert basis == "default" and s == 86400.0


def test_five_half_lives_is_what_is_covered():
    """The horizon must leave under 4 % of the dose in the body — that is what makes the
    curve look finished."""
    s, _ = simulation_horizon(SEMA)
    half = math.log(2) * 0.0125 / 1.3333e-08
    assert s >= 5 * half * 0.95


def test_the_modelica_annotation_carries_the_same_horizon():
    assert _exp_stop(SEMA) == int(round(simulation_horizon(SEMA)[0]))
    assert _exp_stop(SHORT) == 86400
