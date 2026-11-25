"""A retention function is a model of its own, not a compartmental model missing its volume.

Toxicology and radiobiology report disposition as R(t) = Σ A_i·exp(-λ_i t): phase shares and
biological half-times, no volume, no clearance. Every such record failed C0c ("only
clearance/elimination extracted — the engineer needs volume") and, had it been built, would have
sat on the library's stand-in V and CL. Pharmacolibrary's TK_Retention builds the form itself.

The case behind it is cesium_137 Jo_2024 (Table 2: A1, λ1, A2, λ2, Tb1, Tb2 per tissue). Three
separate faults kept it out, each pinned below:
  * A1/A2 had no ontology code — A1 was dropped as NIL, A2 went to the equation-variable bucket;
  * 'Tb1 (day)' linked to the fast phase in one tissue and the TERMINAL half-life in the other,
    and 'Tb2 (day)' was dropped as NIL;
  * the unprinted unit of λ was inferred as 1/d for one tissue and 1/h for the other — the
    model would have emptied 24× too fast.
"""
import math

import pytest

from pharmacolib.pk import engineer_agent as ea
from pharmacolib.pk import retention
from pharmacolib.pk import scholarv2 as v2

LN2 = math.log(2)
D = 86400.0


def _p(pid, value, *, si=None, unit="", label=None, inferred=False):
    p = {"parameter_id": pid, "label_verbatim": label or pid, "name": label or pid,
         "value": str(value), "value_si": si, "unit_verbatim": unit, "compound": "137Cs",
         "dimension_ok": True}
    if inferred:
        p["unit_source"] = "inferred_convention"
    return p


def _rec(params, *, topology="1C", stem="Jo_2024"):
    return {"stem": stem, "measured_compound": "137Cs", "parameters": params,
            "topology_template": topology, "parameterization": "mechanistic", "links": []}


def _jo_muscle(*, with_a1=True, lam_unit_wrong=True):
    """Jo_2024, muscle and skin: λ printed without a unit and read as 1/h; Tb printed in days."""
    per = 3600.0 if lam_unit_wrong else D
    # values as PRINTED ("0.30", not 0.3): the λ·t½ check allows for the printed precision
    ps = [_p("Q67", "2.33", si=2.33 / per, label="λ1", inferred=True),
          _p("Q416", "0.48", unit="Bq/g-dry", label="A2 (Bq/g-dry)"),
          _p("Q68", "0.11", si=0.11 / per, label="λ2", inferred=True),
          _p("Q59", "0.30", si=0.30 * D, unit="day", label="Tb1 (day)"),
          _p("Q60", "6.27", si=6.27 * D, unit="day", label="Tb2 (day)")]
    if with_a1:
        ps.insert(0, _p("Q415", "0.30", unit="Bq/g-dry", label="A1 (Bq/g-dry)"))
    return _rec(ps)


def _sv(rec):
    return v2.validate_paper(rec, v2._reported_values([]),
                             v2._load_ontology())["scholar_validation"]


def _c0c(sv):
    return next(c for c in sv["checks"] if c["id"] == "C0c_disposition_complete")


# ── the fit ──────────────────────────────────────────────────────────────────────

def test_jo_2024_muscle_fits_two_pools_from_its_own_numbers():
    f = retention.fit(_jo_muscle())
    assert f["complete"] and f["missing"] == []
    assert f["n_pool"] == 2
    assert f["A"] == pytest.approx([0.30 / 0.78, 0.48 / 0.78])
    # rates corrected to per day, so the half-times are the paper's (0.30 d, 6.27 d)
    assert f["Tb_s"][0] / D == pytest.approx(0.30, rel=0.02)
    assert f["Tb_s"][1] / D == pytest.approx(6.27, rel=0.02)


def test_coefficients_in_a_measured_unit_are_shares_of_the_curve_and_say_so():
    f = retention.fit(_jo_muscle())
    assert "Bq/g-dry" in f["basis"] and "C(t)/C(0)" in f["basis"]


def test_a_missing_share_leaves_the_fit_incomplete_rather_than_guessed():
    f = retention.fit(_jo_muscle(with_a1=False))
    assert not f["complete"]
    assert f["A"] is None and "A1" in f["missing"]


def test_fractions_are_taken_as_printed_and_the_remainder_is_excreted():
    rec = _rec([_p("Q415", 0.1), _p("Q67", 1, si=1 / D), _p("Q416", 0.8), _p("Q68", 0.1, si=0.1 / D)])
    f = retention.fit(rec)
    assert f["A"] == pytest.approx([0.1, 0.8])
    assert f["basis"] == "fractions of the intake"


def test_percentages_become_fractions():
    rec = _rec([_p("Q415", 25, unit="%"), _p("Q59", 2, si=2 * D, unit="d"),
                _p("Q416", 75, unit="%"), _p("Q60", 110, si=110 * D, unit="d")])
    assert retention.fit(rec)["A"] == pytest.approx([0.25, 0.75])


def test_unitless_coefficients_summing_to_100_are_percentages():
    rec = _rec([_p("Q415", 10), _p("Q59", 2, si=2 * D, unit="d"),
                _p("Q416", 90), _p("Q60", 110, si=110 * D, unit="d")])
    assert retention.fit(rec)["A"] == pytest.approx([0.1, 0.9])


def test_coefficients_of_different_units_are_refused():
    rec = _rec([_p("Q415", 0.3, unit="Bq/g"), _p("Q67", 1, si=1 / D),
                _p("Q416", 0.5, unit="mg/L"), _p("Q68", 0.1, si=0.1 / D)])
    f = retention.fit(rec)
    assert not f["complete"] and f["A"] is None


def test_a_biological_half_life_alone_is_one_pool():
    f = retention.fit(_rec([_p("Q57", 3.8, si=3.8 * 365.25 * D, unit="y")]))
    assert f["complete"] and f["n_pool"] == 1 and f["A"] == [1.0]
    assert f["Tb_s"][0] == pytest.approx(3.8 * 365.25 * D)


def test_only_the_terminal_phase_is_one_pool_and_the_record_says_what_is_missing():
    f = retention.fit(_rec([_p("Q60", 6.27, si=6.27 * D, unit="d")]))
    assert f["complete"] and f["n_pool"] == 1
    assert any("earlier, faster phase is not modelled" in n for n in f["notes"])


def test_no_rate_and_no_half_life_is_not_a_fit():
    f = retention.fit(_rec([_p("Q415", 0.4), _p("Q416", 0.6)]))
    assert not f["complete"]


# ── rate unit cross-check ────────────────────────────────────────────────────────

def test_rates_of_inferred_unit_are_corrected_by_the_printed_half_life():
    c = retention.fit(_jo_muscle())["rate_unit_correction"]
    assert c is not None
    assert c["read_as"] == "1/h" and c["corrected_to"] == "1/d"
    assert c["factor"] == pytest.approx(1 / 24)


def test_a_half_life_is_compared_with_its_own_phase_first():
    """λ2 read per hour × Tb1 in days is 13 % from ln2 — inside a two-figure rounding allowance.
    Pairing across phases would call this record consistent as read and skip the correction."""
    c = retention.fit(_jo_muscle())["rate_unit_correction"]
    assert c is not None and c["corrected_to"] == "1/d"


def test_a_mislinked_terminal_half_life_still_finds_its_rate():
    """Jo_2024 muscle as first cached: the fast phase's 'Tb1 (day)' linked t½z (Q57), no t½α."""
    rec = _jo_muscle()
    for p in rec["parameters"]:
        if p["parameter_id"] == "Q59":
            p["parameter_id"] = "Q57"
    rec["parameters"] = [p for p in rec["parameters"] if p["parameter_id"] != "Q60"]
    c = retention.fit(rec)["rate_unit_correction"]
    assert c is not None and c["corrected_to"] == "1/d"


def test_a_consistent_record_is_left_alone():
    assert retention.fit(_jo_muscle(lam_unit_wrong=False))["rate_unit_correction"] is None


def test_a_printed_rate_unit_is_never_overridden():
    rec = _jo_muscle()
    for p in rec["parameters"]:
        p.pop("unit_source", None)
    assert retention.fit(rec)["rate_unit_correction"] is None


def test_a_half_life_of_inferred_unit_corrects_nothing():
    rec = _jo_muscle()
    for p in rec["parameters"]:
        if p["parameter_id"] in ("Q59", "Q60"):
            p["unit_source"] = "inferred_convention"
    assert retention.fit(rec)["rate_unit_correction"] is None


# ── routing ──────────────────────────────────────────────────────────────────────

def test_a_volume_or_a_clearance_keeps_the_compartmental_model():
    ps = _jo_muscle()["parameters"]
    assert not retention.applies(ps, toxin=True, has_volume=True)
    assert not retention.applies(ps, toxin=True, has_clearance=True)


def test_phase_coefficients_make_a_retention_function_for_any_substance():
    """A radiopharmaceutical is a drug; its whole-body retention is still a retention fit."""
    assert retention.applies(_jo_muscle()["parameters"], toxin=False)


def test_a_drug_half_life_without_shares_stays_compartmental():
    """A drug record with a half-life and no volume is a half-complete popPK model (C0c)."""
    assert not retention.applies([_p("Q57", 4, si=4 * 3600, unit="h")], toxin=False)


def test_a_toxicological_half_life_alone_is_a_retention_function():
    assert retention.applies([_p("Q57", 3.8, si=1.2e8, unit="y")], toxin=True)


def test_a_cached_1c_record_is_read_as_retention_but_a_2c_record_never_is():
    rec = _jo_muscle()
    assert retention.effective_topology(rec) == retention.TOPOLOGY
    assert retention.effective_topology({**rec, "topology_template": "2C"}) == "2C"


# ── validate ─────────────────────────────────────────────────────────────────────

def test_a_complete_retention_function_is_extracted():
    sv = _sv(_jo_muscle())
    assert sv["provisional_status"] == "extracted", sv["blocking_reasons"]
    c = _c0c(sv)
    assert c["status"] == "pass" and "TK_Retention" in c["note"]
    assert "1/d" in c["note"]              # the unit correction is visible to a curator


def test_an_incomplete_retention_function_names_what_it_lacks():
    sv = _sv(_jo_muscle(with_a1=False))
    assert sv["provisional_status"] == "needs_review"
    c = _c0c(sv)
    assert c["status"] == "fail" and "A1" in c["note"]
    assert "needs volume" not in c["note"]


def test_a_drug_record_with_only_a_half_life_keeps_its_old_verdict():
    sv = _sv(_rec([_p("Q57", 4, si=4 * 3600, unit="h")]))
    assert "only clearance/elimination extracted" in _c0c(sv)["note"]


def test_rules_version_was_bumped_so_cached_verdicts_are_rederived():
    assert v2.VALIDATE_RULES_VERSION >= 10


# ── engineer ─────────────────────────────────────────────────────────────────────

def _render(rec):
    rec = ea.resolve_buildable_template(rec)
    art = ea.ModelArtifacts(drug="cesium_137", stem="Jo_2024", population="muscle", record=rec)
    return rec, ea.render_model_body(art)


def test_the_engineer_builds_tk_retention_from_the_fit():
    rec, (mo, dfl) = _render(_jo_muscle())
    assert rec["topology_template"] == retention.TOPOLOGY
    assert "extends Pharmacolibrary.Pharmacokinetic.Models.TK_Retention(" in mo
    assert "nPool = 2" in mo
    assert dfl == []
    assert ea.result_var_for(rec) == "retainedFraction"


def test_a_missing_share_is_a_core_default_so_the_model_is_quarantined():
    _, (mo, dfl) = _render(_jo_muscle(with_a1=False))
    assert {"A[1]", "A[2]"} <= set(dfl)
    assert ea._core_defaults(dfl)


def test_the_horizon_follows_the_slowest_pool_not_the_terminal_label():
    rec = ea.resolve_buildable_template(_jo_muscle())
    stop, basis = ea.simulation_horizon(rec)
    assert basis == "derived" and stop >= 5 * 6.27 * D


def test_the_deviation_report_names_the_unit_correction():
    rec, (mo, dfl) = _render(_jo_muscle())
    art = ea.ModelArtifacts(drug="cesium_137", stem="Jo_2024", population="muscle", record=rec)
    kinds = {d["kind"] for d in ea.deviation_report(art, dfl)["deviations"]}
    assert {"retention_function", "rate_unit_corrected"} <= kinds


def test_a_compartmental_record_is_untouched_by_the_retention_resolution():
    rec = _rec([_p("Q22", 5, si=5e-3 / 3600, unit="L/h"), _p("Q63", 50, si=0.05, unit="L")])
    assert ea.resolve_buildable_template(rec) is rec


def _construction(rec, mo, dfl):
    from pharmacolib.pk import reviewer_agent as ra
    art = ea.ModelArtifacts(drug="cesium_137", stem="Jo_2024", population="muscle", record=rec)
    return {c["id"]: c for c in ra.check_construction_consistency(
        rec, mo, ea.deviation_report(art, dfl), {"variable": "retainedFraction"})}


def test_the_reviewer_checks_the_retention_template_like_any_other():
    rec, (mo, dfl) = _render(_jo_muscle())
    checks = _construction(rec, mo, dfl)
    for cid in ("T3_topology_template", "T3_output_variable", "T3_param_coverage"):
        assert checks[cid]["status"] == "pass", checks[cid]


def test_the_reviewer_catches_pools_that_differ_from_the_record():
    rec, (mo, dfl) = _render(_jo_muscle())
    tampered = mo.replace("nPool = 2", "nPool = 1")
    assert _construction(rec, tampered, dfl)["T3_param_coverage"]["status"] == "fail"


def test_the_reviewer_accepts_declared_default_shares_and_leaves_the_verdict_to_quarantine():
    rec, (mo, dfl) = _render(_jo_muscle(with_a1=False))
    assert _construction(rec, mo, dfl)["T3_param_coverage"]["status"] == "pass"


# ── ontology ─────────────────────────────────────────────────────────────────────

@pytest.mark.parametrize("label,pid", [
    ("A1 (Bq/g-dry)", "Q415"), ("A2", "Q416"), ("A3", "Q417"), ("λ3", "Q418"),
    ("Tb1 (day)", "Q59"), ("Tb2 (day)", "Q60"), ("Tb3", "Q89"),
    ("biological half-life", "Q57"),
])
def test_the_retention_vocabulary_links(label, pid):
    assert v2.link_parameter(label, v2._load_ontology())["parameter_id"] == pid


@pytest.mark.parametrize("label,pid", [
    ("TB", "Q100"),          # tuberculosis status in an anti-TB popPK covariate table
    ("gamma", "Q325"),       # the Hill coefficient keeps its name
])
def test_the_new_names_do_not_capture_other_words(label, pid):
    assert v2.link_parameter(label, v2._load_ontology())["parameter_id"] == pid


def test_a_phase_takes_whichever_of_rate_and_half_life_was_printed_more_precisely():
    """Jo_2024 muscle: λ2 0.11 (two figures) beside Tb2 6.54 d — the slow pool is 6.54 d."""
    rec = _jo_muscle(lam_unit_wrong=False)
    for p in rec["parameters"]:
        if p["parameter_id"] == "Q60":
            p.update(value="6.54", value_si=6.54 * D)
    f = retention.fit(rec)
    assert f["Tb_s"][1] / D == pytest.approx(6.54)
    assert f["Tb_s"][0] / D == pytest.approx(LN2 / 2.33)     # λ1 2.33 beats Tb1 0.30
    assert "Tb2" in f["inputs"][1]["lambda_source"] and "λ1" in f["inputs"][0]["lambda_source"]
