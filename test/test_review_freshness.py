"""A popPK review is stale only when what it judged changed (pk.review_freshness).

Until 2026-11-05 a review was stale whenever the paper was re-screened after it, even when the
re-screen derived the same record: 1,649 of 6,481 records read "stale". The reviewer now stores
``input_hash`` (interpret record + validate verdict). The docs page compares it with the current
inputs. A review written before the hash keeps the old time rule. Without --force, the reviewer
re-reviews exactly the records whose inputs changed.
"""
from datetime import datetime, timezone
from pathlib import Path

import yaml

from pharmacolib.pk import review_freshness as rf
from pharmacolib.pk import reviewer_agent as ra
from pharmacolib.pk.model_id import pk_model_id

_REC = {"stem": "Admiraal_2023", "population": "adults", "topology_template": "1C",
        "measured_compound": "dulaglutide", "parameterization": "apparent",
        "parameters": [{"id": "CL", "value": 1.0}], "covariate_definitions": {}}
_SV = {"provisional_status": "extracted", "route_to": "engineer_replication"}


def test_hash_ignores_key_order_and_timestamps():
    a = rf.input_hash(_REC, {**_SV, "validated_at": "2026-10-01T00:00:00Z"})
    b = rf.input_hash(dict(reversed(list(_REC.items()))), {**_SV, "validated_at": "2026-11-04T00:00:00Z"})
    assert a == b


def test_hash_changes_with_a_parameter_or_the_verdict():
    base = rf.input_hash(_REC, _SV)
    assert rf.input_hash({**_REC, "parameters": [{"id": "CL", "value": 2.0}]}, _SV) != base
    assert rf.input_hash(_REC, {**_SV, "provisional_status": "needs_review"}) != base


def test_hashed_review_is_stale_only_on_changed_inputs():
    h = rf.input_hash(_REC, _SV)
    later = datetime(2030, 1, 1, tzinfo=timezone.utc)
    review = {"reviewed_at": "2026-11-03T16:00:00+00:00", "input_hash": h}
    assert not rf.is_stale(review, h, later)           # re-screened, same record: current
    assert rf.is_stale(review, "0" * 16, None)         # record changed: stale


def test_review_without_hash_keeps_the_time_rule():
    review = {"reviewed_at": "2026-11-03T16:00:00+00:00"}
    assert rf.is_stale(review, "x", datetime(2026, 11, 3, 18, tzinfo=timezone.utc))
    assert not rf.is_stale(review, "x", datetime(2026, 11, 3, 15, tzinfo=timezone.utc))
    assert not rf.is_stale({}, "x", datetime(2030, 1, 1, tzinfo=timezone.utc))


# ── the reviewer: skip current reviews, redo changed ones, without --force ────────────────

def _kb(tmp_path: Path, record: dict, screened_at: str) -> Path:
    pdir = tmp_path / "papers"
    pdir.mkdir(exist_ok=True)
    (pdir / "_interpretv2.yaml").write_text(yaml.safe_dump({"Admiraal_2023": record}))
    (pdir / "_validatev2.yaml").write_text(yaml.safe_dump(
        {"Admiraal_2023": {"scholar_validation": dict(_SV)}}))
    (pdir / "_screenv2.yaml").write_text(yaml.safe_dump(
        {"Admiraal_2023": {"screened_at": screened_at}}))
    models = tmp_path / "models" / "modelica"
    models.mkdir(parents=True, exist_ok=True)
    mid = pk_model_id("dulaglutide", "Admiraal_2023", "reference")
    (models / f"{mid}.mo").write_text(
        "model M\n  extends Pharmacokinetic.Models.PK_1C_enteral(Cl=1, Vd=1, ka=1);\nend M;\n")
    return pdir


def _run(tmp_path, monkeypatch):
    monkeypatch.setattr(ra.paths, "find_drug_dir", lambda slug: tmp_path)
    ra.reviewer_agent_review("dulaglutide", backend="")
    return yaml.safe_load((tmp_path / "papers" / ra.REVIEW_FILE).read_text())


def test_reviewer_records_hash_skips_current_and_redoes_changed(tmp_path, monkeypatch):
    pdir = _kb(tmp_path, _REC, "2026-11-01T00:00:00+00:00")
    first = _run(tmp_path, monkeypatch)["Admiraal_2023::reference"]["review"]
    assert first["input_hash"] == rf.input_hash(_REC, _SV)

    # re-screened later, same record: kept as it was
    _kb(tmp_path, _REC, "2031-01-01T00:00:00+00:00")
    again = _run(tmp_path, monkeypatch)["Admiraal_2023::reference"]["review"]
    assert again["reviewed_at"] == first["reviewed_at"]

    # the record changed: reviewed again, with the new hash
    changed = {**_REC, "parameters": [{"id": "CL", "value": 3.0}]}
    _kb(tmp_path, changed, "2031-01-01T00:00:00+00:00")
    redo = _run(tmp_path, monkeypatch)["Admiraal_2023::reference"]["review"]
    assert redo["input_hash"] == rf.input_hash(changed, _SV)
    assert redo["reviewed_at"] != first["reviewed_at"]


def test_reviewer_redoes_an_unhashed_review_older_than_the_screen(tmp_path, monkeypatch):
    pdir = _kb(tmp_path, _REC, "2026-11-03T18:00:00+00:00")
    old = {"Admiraal_2023::reference": {"review": {
        "final_status": "extracted", "checks": [], "scores": {},
        "reviewed_at": "2026-11-03T16:00:00+00:00"}}}
    (pdir / ra.REVIEW_FILE).write_text(yaml.safe_dump(old))
    redo = _run(tmp_path, monkeypatch)["Admiraal_2023::reference"]["review"]
    assert redo["reviewed_at"] != "2026-11-03T16:00:00+00:00"
    assert redo["input_hash"] == rf.input_hash(_REC, _SV)


def test_reviewer_backfills_the_hash_of_a_current_unhashed_review(tmp_path, monkeypatch):
    pdir = _kb(tmp_path, _REC, "2026-11-01T00:00:00+00:00")
    old = {"Admiraal_2023::reference": {"review": {
        "final_status": "extracted", "checks": [], "scores": {},
        "reviewed_at": "2026-11-03T16:00:00+00:00"}}}
    (pdir / ra.REVIEW_FILE).write_text(yaml.safe_dump(old))
    kept = _run(tmp_path, monkeypatch)["Admiraal_2023::reference"]["review"]
    assert kept["reviewed_at"] == "2026-11-03T16:00:00+00:00"
    assert kept["input_hash"] == rf.input_hash(_REC, _SV)
