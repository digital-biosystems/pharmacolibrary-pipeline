"""The docs builder must not conjure a record page out of a stale validate-only verdict.

`_records()` unions the validate keys into the set of stems it renders, so an orphan validate
entry (a key interpret no longer emits — simvastatin Corsini_1999, dropped by a later
relevance screen) used to become a whole page: green "extracted" badge, no parameters, no
models, no simulator. The guard drops a key that has NO interpret record AND NO review.
The legitimate validate-only case — validated but not yet reviewer-run, which the docstring
promises to render — has an interpret record and must be untouched.
"""
from pathlib import Path

import yaml

from pharmacolib.docs import build as B

_VAL_EXTRACTED = {"scholar_validation": {"provisional_status": "extracted",
                                         "route_to": "engineer_replication",
                                         "blocking_reasons": [], "checks": [], "scores": {}}}
_INTERP = {"model_class": "1-compartment", "status": "extracted",
           "parameters": [{"parameter_id": "Q22", "value": 5.0, "unit": "L/h", "name": "CL"}]}


def _kb(tmp_path: Path, *, interpret: dict, validate: dict, review: dict | None = None) -> Path:
    d = tmp_path / "drugs" / "drug_testdrug" / "papers"
    d.mkdir(parents=True)
    (d / "_interpretv2.yaml").write_text(yaml.safe_dump(interpret), encoding="utf-8")
    (d / "_validatev2.yaml").write_text(yaml.safe_dump(validate), encoding="utf-8")
    if review is not None:
        (d / "_reviewv2.yaml").write_text(yaml.safe_dump(review), encoding="utf-8")
    (d.parent / "manifest.yaml").write_text(yaml.safe_dump({"generic_name": "testdrug"}),
                                            encoding="utf-8")
    return tmp_path


def _stems(records):
    return {r["stem"] for r in records}


def test_orphan_validate_only_key_renders_no_record(tmp_path, monkeypatch):
    kb = _kb(tmp_path,
             interpret={"Real_2020": _INTERP},
             validate={"Real_2020": _VAL_EXTRACTED, "Corsini_1999": _VAL_EXTRACTED})
    a = B.Artifacts(kb, "testdrug")
    recs = B._records(a, "testdrug")
    assert "Real_2020" in _stems(recs)
    assert "Corsini_1999" not in _stems(recs)


def test_validated_but_not_reviewed_record_is_still_rendered(tmp_path):
    # The docstring's promise: most drugs are scholar-validated but not yet reviewer-run.
    kb = _kb(tmp_path, interpret={"Real_2020": _INTERP}, validate={"Real_2020": _VAL_EXTRACTED})
    recs = B._records(B.Artifacts(kb, "testdrug"), "testdrug")
    assert _stems(recs) == {"Real_2020"}
    assert recs[0]["validate_status"] == "extracted"
    assert recs[0]["review"] == {}


def test_reviewed_record_is_kept_even_without_an_interpret_record(tmp_path):
    # A reviewer's decision is a real artifact; do not hide it because interpret moved on.
    review = {"Moved_2018::review reference": {
        "review": {"final_status": "not_modelled", "reviewed_at": "2026-09-11T08:00:00+00:00"}}}
    kb = _kb(tmp_path, interpret={}, validate={"Moved_2018": _VAL_EXTRACTED}, review=review)
    recs = B._records(B.Artifacts(kb, "testdrug"), "testdrug")
    assert "Moved_2018" in _stems(recs)


def test_orphan_is_dropped_regardless_of_its_cached_status(tmp_path):
    # Not only 'extracted' orphans mislead — a 'rejected' orphan is equally a page about nothing.
    rej = {"scholar_validation": {"provisional_status": "rejected", "route_to": "human_review",
                                  "blocking_reasons": ["x"], "checks": [], "scores": {}}}
    kb = _kb(tmp_path, interpret={"Real_2020": _INTERP},
             validate={"Real_2020": _VAL_EXTRACTED, "Gone_2001": rej})
    recs = B._records(B.Artifacts(kb, "testdrug"), "testdrug")
    assert "Gone_2001" not in _stems(recs)


def test_reference_review_reads_the_paper_record_not_the_previous_split(tmp_path):
    # clopidogrel Jung_2024: reviews '::em', '::im', '::pm' (phenotype supplements, each with its
    # own interpret record) and '::reference', which judged the BARE paper record. Sorted, the
    # reference key came last and inherited pm's record from the loop: wrong parameters and a
    # hash mismatch that read "stale".
    from pharmacolib.pk import review_freshness as rf
    base = dict(_INTERP, population="healthy adults")
    pm = {"population": "pm", "status": "extracted",
          "parameters": [{"parameter_id": "Q45", "value": 0.05, "name": "fm1"}]}
    val = _VAL_EXTRACTED["scholar_validation"]
    review = {f"P_2024::{s}": {"review": {"final_status": "needs_review",
                                          "input_hash": rf.input_hash(pm, val)}}
              for s in ("pm",)}
    review["P_2024::reference"] = {"review": {"final_status": "accepted_with_caveats",
                                              "input_hash": rf.input_hash(base, val)}}
    kb = _kb(tmp_path, interpret={"P_2024": base, "P_2024::pm": pm},
             validate={"P_2024": _VAL_EXTRACTED, "P_2024::pm": _VAL_EXTRACTED},
             review=review)
    recs = {r["key"]: r for r in B._records(B.Artifacts(kb, "testdrug"), "testdrug")}
    ref = recs["P_2024::reference"]
    assert ref["interpret"]["population"] == "healthy adults"
    assert ref["stale"] is False
    assert ref["effective_status"] == "accepted_with_caveats"
    assert recs["P_2024::pm"]["interpret"]["population"] == "pm"
