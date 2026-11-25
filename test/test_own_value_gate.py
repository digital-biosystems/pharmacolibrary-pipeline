"""A record must contain its own paper's numbers, or be rejected for missing them.

allopurinol Chu_2022 was published as that paper's model while holding a volume from
Aksenov_2018 and a ka and lag from Ekobena_2025 — its own clearance had lost its value to a
unit-parse failure, gap-fill supplied the rest, and C0 passed on the imported values. 88
records KB-wide were in that state.
"""
import pytest

from pharmacolib.pk import scholarv2 as v2
from pharmacolib.pk import strip_orphan_gapfill as strip


def _p(pid, value, *, origin=None, link=None, label=None):
    unit = "L" if pid in {"Q61", "Q63", "Q64", "Q65"} else \
           "1/h" if pid in {"Q47", "Q49"} else "L/h"
    p = {"parameter_id": pid, "label_verbatim": label or pid, "name": pid, "value": value,
         "unit_verbatim": unit, "compound": "allopurinol", "dimension_ok": True}
    if value is not None:
        p["value_si"] = (value / 3.6e6 if pid == "Q22" else
                          value * 1e-3 if pid in {"Q61", "Q63", "Q64", "Q65"} else
                          value / 3600 if pid in {"Q47", "Q49"} else value)
    if link:
        p["link_method"] = link
    if origin:
        p["origin_stem"] = origin
    return p


def _rec(params, stem="Chu_2022"):
    return {"stem": stem, "measured_compound": "allopurinol", "parameters": params,
            "topology_template": "1C", "parameterization": "apparent", "links": []}


# ── C0: the parameter has to be this paper's ───────────────────────────────────
def _validate(rec):
    reported = v2._reported_values([])          # no transcribe rows to check against
    return v2.validate_paper(rec, reported, v2._load_ontology())["scholar_validation"]


def _check(sv, cid):
    return next(c for c in sv["checks"] if c["id"] == cid)


def test_imported_values_do_not_make_a_record_buildable():
    """Chu_2022 exactly: own CL with no value, everything else from two other papers."""
    sv = _validate(_rec([_p("Q22", None, label="CL1"),
                         _p("Q61", 19.0, origin="Aksenov_2018", link="review_gapfill"),
                         _p("Q49", 2.6, origin="Ekobena_2025", link="review_gapfill")]))
    assert _check(sv, "C0_has_structural_params")["status"] == "fail"
    assert sv["provisional_status"] == "rejected"
    assert any("missing key parameters" in r and "come from other papers" in r
               for r in sv["blocking_reasons"])
    assert "other papers" in _check(sv, "C0_has_structural_params")["note"]


def test_one_own_number_is_enough_to_be_buildable():
    sv = _validate(_rec([_p("Q22", 5.0, label="CL/F"),
                         _p("Q61", 19.0, origin="Aksenov_2018", link="review_gapfill")]))
    assert _check(sv, "C0_has_structural_params")["status"] == "pass"
    assert sv["provisional_status"] != "rejected"


def test_a_paper_that_simply_reported_nothing_keeps_its_old_reason():
    """No values at all is an extraction miss, not a borrowed-values case."""
    sv = _validate(_rec([_p("Q22", None, label="CL1")]))
    assert sv["provisional_status"] == "rejected"
    # one name for one condition, whether or not borrowed values are still sitting in it
    assert any("missing key parameters" in r for r in sv["blocking_reasons"])
    assert not any("come from other papers" in r for r in sv["blocking_reasons"])


def test_the_repair_finds_the_reported_record():
    interp = {"Chu_2022": _rec([_p("Q22", None),
                                _p("Q61", 19.0, origin="Aksenov_2018", link="review_gapfill"),
                                _p("Q49", 2.6, origin="Ekobena_2025", link="review_gapfill"),
                                _p("Q900", {"AA": 0.0, "CA": 0.05})])}
    assert strip.orphan_gapfills(interp) == {"Chu_2022": ["Q61", "Q49"]}


def test_a_covariate_map_is_not_a_value_of_its_own():
    """Q900 is a relationship, not an estimate — it must not make a record look extracted."""
    interp = {"X_2020": _rec([_p("Q900", {"AA": 0.1}),
                              _p("Q61", 19.0, origin="Other_2019", link="review_gapfill")],
                             stem="X_2020")}
    assert "X_2020" in strip.orphan_gapfills(interp)


def test_numeric_equation_variable_alone_is_not_a_model_estimate():
    sv = _validate(_rec([_p("Q900", 3.22, label="TVCL")]))
    assert _check(sv, "C0_has_structural_params")["status"] == "fail"
    assert sv["provisional_status"] == "rejected"


def test_a_record_with_one_own_number_keeps_its_gap_fills():
    """Gap-fill completes a model; it is only refused when there is no model to complete."""
    interp = {"Y_2021": _rec([_p("Q22", 5.0),
                              _p("Q61", 19.0, origin="Other_2019", link="review_gapfill")],
                             stem="Y_2021")}
    assert strip.orphan_gapfills(interp) == {}


def test_values_from_the_records_own_stem_are_not_borrowing():
    """The review extractor reading the same paper a different way still describes it."""
    interp = {"Z_2022": _rec([_p("Q61", 19.0, origin="Z_2022", link="review_gapfill")],
                             stem="Z_2022")}
    assert strip.orphan_gapfills(interp) == {}


def test_foreign_review_values_cannot_supply_the_disposition_core():
    sv = _validate(_rec([
        _p("Q49", 0.5, label="ka"),
        _p("Q22", 5.0, origin="Other_2019", link="review_gapfill", label="CL"),
        _p("Q61", 19.0, origin="Aksenov_2018", link="review_gapfill", label="V"),
    ]))

    assert _check(sv, "C0_has_structural_params")["status"] == "pass"
    assert _check(sv, "C0b_disposition_core")["status"] == "warn"
    c0c = _check(sv, "C0c_disposition_complete")
    assert c0c["status"] == "fail"
    assert "Other_2019" in c0c["note"] and "Aksenov_2018" in c0c["note"]
    assert sv["provisional_status"] == "needs_review"
    assert any("review-gap-filled" in reason for reason in sv["blocking_reasons"])

    from pharmacolib.pk.review_text import _reason
    blocker = next(r for r in sv["blocking_reasons"] if "review-gap-filled" in r)
    guidance = _reason(blocker, record={}, drug="allopurinol", checks=[], ext={}, params_by_q={})
    assert guidance is not None and "Aksenov_2018" in guidance[1]


def test_foreign_gapfill_cannot_supply_the_missing_half_of_own_core():
    sv = _validate(_rec([
        _p("Q22", 5.0, label="CL"),
        _p("Q61", 19.0, origin="Aksenov_2018", link="review_gapfill", label="V"),
    ]))

    assert _check(sv, "C0b_disposition_core")["status"] == "pass"
    assert _check(sv, "C0c_disposition_complete")["status"] == "fail"
    assert sv["provisional_status"] == "needs_review"
    assert any("Aksenov_2018" in reason for reason in sv["blocking_reasons"])


def test_gapfill_without_origin_is_not_assumed_to_be_from_the_same_paper():
    sv = _validate(_rec([
        _p("Q49", 0.5, label="ka"),
        _p("Q22", 5.0, link="review_gapfill", label="CL"),
        _p("Q61", 19.0, link="review_gapfill", label="V"),
    ]))

    assert _check(sv, "C0_has_structural_params")["status"] == "pass"
    assert _check(sv, "C0c_disposition_complete")["status"] == "fail"
    assert sv["provisional_status"] == "needs_review"


def test_same_paper_gapfill_and_explicit_equation_evidence_can_complete_core():
    same_paper = _validate(_rec([
        _p("Q22", 5.0, origin="Chu_2022", link="review_gapfill", label="CL"),
        _p("Q61", 19.0, origin="Chu_2022", link="review_gapfill", label="V"),
    ]))
    assert same_paper["provisional_status"] == "extracted"

    split_record = _rec([
        _p("Q22", 5.0, origin="Chu_2022", link="review_gapfill", label="CL"),
        _p("Q61", 19.0, origin="Chu_2022", link="review_gapfill", label="V"),
    ], stem="Chu_2022::final")
    assert _validate(split_record)["provisional_status"] == "extracted"

    equation_cl = _p("Q22", None, label="CL")
    equation_cl.update(value_kind="equation", value_expression="TVCL * (WT/70)^0.75")
    equation_v = _p("Q61", 19.0, label="V")
    explicit_equation = _validate(_rec([equation_cl, equation_v]))
    assert _check(explicit_equation, "C0c_disposition_complete")["status"] == "pass"
    assert explicit_equation["provisional_status"] == "extracted"


def test_a_review_built_record_is_not_touched():
    """A review-secondary record IS the review's values, by design."""
    rec = _rec([_p("Q27", 21.0, origin="Rev_2020", link="review_gapfill")], stem="Rev_2020")
    rec["provenance"] = {"source": "review-secondary"}
    assert strip.orphan_gapfills({"Rev_2020": rec}) == {}
