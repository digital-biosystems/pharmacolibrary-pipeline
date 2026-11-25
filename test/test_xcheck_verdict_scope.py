"""Two narrowings of the cross-check, from the dg-N06A findings.

S32 — 'block' is the strongest verdict the docs show, and it was firing when the two readers
had not contradicted each other at all: 'block (agreement=0.5, 0 mismatch, 4 routed)' was 8 of
12 verdicts in dg-N06A-1 and 5 of 5 in dg-N06A-3. One reader finding a parameter the other
missed is a coverage difference; it flags.

G24 — a guideline record is a ClinPGx table lookup. Asking a second model to re-read the paper
produced 'secondary_empty' 45 times in dg-N06A-1, one wasted call each.
"""
import pytest

from pharmacolib.pk import scholarv2 as v2
from pharmacolib.pk import scholarpgx


def _screen(analyte="ibuprofen"):
    return {"dose_compound": analyte, "primary_analyte": analyte}


def _model(params):
    return {"parameters": params, "links": [], "topology_template": "1C"}


def _p(pid, value, label="CL/F"):
    # label_verbatim + value is what _params_by_key anchors on
    return {"parameter_id": pid, "label_verbatim": label, "name": label, "value": value,
            "unit_verbatim": "L/h", "compound": "ibuprofen"}


def test_one_sided_extraction_flags_rather_than_blocks():
    """The second reader found a parameter the first did not — no contradiction."""
    out = v2.compare_results(_model([_p("Q22", 5.0)]),
                             _model([_p("Q22", 5.0), _p("Q61", 10.0, "V/F")]),
                             _screen(), _screen())["cross_check"]
    assert out["summary"]["n_mismatch"] == 0
    assert out["status_effect"] == "flag"
    # the routed fields are unchanged — nothing is hidden, only the word changes
    assert out["routes"], "the one-sided field must still be routed"


def test_a_contradicted_value_still_blocks():
    out = v2.compare_results(_model([_p("Q22", 5.0)]), _model([_p("Q22", 50.0)]),
                             _screen(), _screen())["cross_check"]
    assert out["status_effect"] == "block"
    assert out["summary"]["n_mismatch"] >= 1


def test_a_contradicted_screen_topology_still_blocks():
    out = v2.compare_results(_model([_p("Q22", 5.0)]), _model([_p("Q22", 5.0)]),
                             _screen("ibuprofen"), _screen("S-ibuprofen"))["cross_check"]
    assert out["status_effect"] == "block"


def test_full_agreement_still_elevates():
    out = v2.compare_results(_model([_p("Q22", 5.0)]), _model([_p("Q22", 5.0)]),
                             _screen(), _screen())["cross_check"]
    assert out["status_effect"] == "elevate"


# ── G24 ────────────────────────────────────────────────────────────────────────
@pytest.mark.parametrize("key,rec,expect", [
    ("guideline::CYP2D6::PA166104966::0", {}, True),
    ("Smith_2020::CYP2C9::Q22", {"status": "guideline_estimate"}, True),
    ("Smith_2020::CYP2C9::Q22", {"status": "extracted"}, False),
])
def test_guideline_records_are_recognised(key, rec, expect):
    assert scholarpgx._is_guideline(key, rec) is expect


def test_guideline_records_are_not_cross_checked(monkeypatch, tmp_path):
    """No second reading is run for them, and they say why rather than looking unchecked."""
    pdir = tmp_path / "papers"
    pdir.mkdir()
    monkeypatch.setattr(scholarpgx, "papers_dir", lambda *_a, **_k: pdir)
    called = []
    monkeypatch.setattr(scholarpgx, "screen_pgx",
                        lambda *a, **k: called.append("screen") or {})

    interp = {"guideline::CYP2D6::PA1::0": {"status": "guideline_estimate", "gene": "CYP2D6"}}
    out = scholarpgx.second_cross_check_pgx("warfarin", interp, secondary_model="gpt-oss:120b")

    assert out == {}                      # nothing to check
    assert called == []                   # and no model was asked
    cc = interp["guideline::CYP2D6::PA1::0"]["cross_check"]
    assert cc["reliability"] == "not_applicable" and "ClinPGx" in cc["note"]


def test_a_null_compound_tag_keys_as_the_parent():
    """`compound: null` on one reader's row and a tagged row on the other's: the keys mixed
    None and str and compare_results' sort raised TypeError (clopidogrel Jung_2024::em,
    2026-11-03), which marked every clopidogrel model cross-check 'unchecked'."""
    untagged = dict(_p("Q22", 5.0), compound=None)
    tagged = _p("Q61", 10.0, "V/F")
    out = v2.compare_results(_model([untagged, tagged]), _model([dict(untagged), tagged]),
                             _screen(), _screen())["cross_check"]
    assert out["status_effect"] == "elevate"
