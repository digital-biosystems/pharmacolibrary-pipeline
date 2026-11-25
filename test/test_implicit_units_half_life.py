"""A rate constant printed without a unit takes its unit from the half-life the paper printed.

λ·t½ = ln2 holds exactly, so the time unit is arithmetic, not a convention. cesium_137 Jo_2024
printed λ1 1.90 and λ2 0.11 with no unit next to Tb1 0.36 day and Tb2 6.27 day. Asked for "the
popPK convention", the model answered 1/d for one tissue and 1/h for the other — the same table,
two answers — and 1/h would have emptied every pool 24× too fast.
"""
from pharmacolib.pk import implicit_units as iu

D = 86400.0


def _p(pid, value, *, unit="", si=None, label=None, source=None):
    p = {"parameter_id": pid, "label_verbatim": label or pid, "name": label or pid,
         "parameter_name": label or pid, "value": str(value), "unit_verbatim": unit,
         "value_si": si}
    if source:
        p["unit_source"] = source
    return p


def _jo():
    return {"parameters": [
        _p("Q67", 1.90, label="λ1"), _p("Q68", 0.11, label="λ2"),
        _p("Q59", 0.36, unit="day", si=0.36 * D, label="Tb1 (day)"),
        _p("Q60", 6.27, unit="day", si=6.27 * D, label="Tb2 (day)"),
    ]}


def test_jo_2024_rates_are_per_day_and_need_no_model():
    m = _jo()
    flags = iu.infer_missing_units(m, paper_text="", table_ctx="", make_backend_fn=None)
    l1, l2 = m["parameters"][0], m["parameters"][1]
    assert l1["unit_verbatim"] == "1/d" and l2["unit_verbatim"] == "1/d"
    assert l1["value_si"] == __import__("pytest").approx(1.90 / D)
    assert l1["unit_source"] == "inferred_half_life"
    assert len(flags) == 2 and all("printed half-life" in f for f in flags)


def test_the_llm_is_not_asked_when_arithmetic_settled_every_unit():
    def boom():
        raise AssertionError("the LLM must not be called")
    m = _jo()
    iu.infer_missing_units(m, paper_text="", table_ctx="", make_backend_fn=boom)
    assert all(p.get("value_si") for p in m["parameters"])


def test_the_phase_half_life_decides_before_any_other():
    """λ2 0.11 with t½β 6.27 d is per day; t½α 0.36 d alone would have said nothing for it."""
    m = _jo()
    left, _ = iu.units_from_half_lives(m, iu._targets(m))
    assert left == []


def test_a_half_life_linked_as_terminal_still_serves_the_fast_phase():
    """Jo_2024 muscle: the only printed half-life was linked Q57 (terminal) and is λ1's."""
    m = {"parameters": [_p("Q67", 2.33, label="λ1"),
                        _p("Q57", 0.30, unit="day", si=0.30 * D, label="Tb1 (day)")]}
    iu.units_from_half_lives(m, iu._targets(m))
    assert m["parameters"][0]["unit_verbatim"] == "1/d"


def test_an_inferred_half_life_settles_nothing():
    m = {"parameters": [_p("Q67", 1.90, label="λ1"),
                        _p("Q59", 0.36, unit="d", si=0.36 * D, source="inferred_convention")]}
    left, flags = iu.units_from_half_lives(m, iu._targets(m))
    assert len(left) == 1 and flags == []


def test_no_unit_fits_and_the_rate_is_left_for_the_llm():
    m = {"parameters": [_p("Q67", 5.0, label="λ1"),
                        _p("Q59", 0.36, unit="day", si=0.36 * D)]}
    left, _ = iu.units_from_half_lives(m, iu._targets(m))
    assert [p["parameter_id"] for p in left] == ["Q67"]
    assert not m["parameters"][0].get("unit_verbatim")


def test_an_absorption_rate_takes_the_unit_of_its_printed_half_life():
    """The rule is not toxicology's: ka 0.693/h beside t1/2ka 1 h is the same arithmetic."""
    m = {"parameters": [_p("Q49", 0.693, label="ka"),
                        _p("Q95", 1.0, unit="h", si=3600.0, label="t1/2ka")]}
    iu.units_from_half_lives(m, iu._targets(m))
    assert m["parameters"][0]["unit_verbatim"] == "1/h"


def test_a_printed_rate_unit_is_never_touched():
    m = {"parameters": [_p("Q67", 1.90, unit="1/h", si=1.90 / 3600, label="λ1"),
                        _p("Q59", 0.36, unit="day", si=0.36 * D)]}
    assert iu._targets(m) == []


def test_a_two_figure_rate_is_judged_at_its_printed_precision():
    """Jo_2024 muscle: λ2 0.11 beside Tb2 6.54 d. ln2/6.54 = 0.106, printed as 0.11 — 3.8 % off
    ln2 in the product, which is rounding, not another unit."""
    m = {"parameters": [_p("Q68", 0.11, label="λ2"),
                        _p("Q60", 6.54, unit="day", si=6.54 * D, label="Tb2 (day)")]}
    left, _ = iu.units_from_half_lives(m, iu._targets(m))
    assert left == [] and m["parameters"][0]["unit_verbatim"] == "1/d"


def test_precision_never_widens_enough_to_confuse_units():
    from pharmacolib.pk.retention import ln2_tolerance
    assert ln2_tolerance("1", "1") <= 0.25
    assert ln2_tolerance("2.33", "0.30") < 0.06


def test_a_half_life_that_has_its_own_rate_is_not_lent_to_another():
    """t½α belongs to λ1; λ2 with no t½β of its own must not take its unit from it."""
    m = {"parameters": [_p("Q67", "2.33", label="λ1"), _p("Q68", "17", label="λ2"),
                        _p("Q59", "0.30", unit="day", si=0.30 * D, label="t1/2α")]}
    left, _ = iu.units_from_half_lives(m, iu._targets(m))
    assert [p["parameter_id"] for p in left] == ["Q68"]
