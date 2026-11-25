"""Offline tests for the validate cache going stale — the cause behind three classes of
wrong page on the docs site found in a KB-wide audit (107 drugs affected):

 * ORPHAN verdicts: validate remembers a key interpret no longer emits. 141 found, 101 of
   them 'extracted' — a green badge on a page with no parameters, no models, no simulator
   (simvastatin Corsini_1999: the relevance screen later dropped the paper).
 * STALE verdicts: a cached 'extracted' produced by OLD rules, reused forever after the rules
   changed. 257 found that the current code rejects (linagliptin Retlich_2015::description:
   the split-column guard landed, but its cached verdict predated it).
 * The docs builder manufacturing a record page from a validate-only key.
"""
import yaml

from pharmacolib.pk import scholarv2 as sv

_REPORTED = {"half_lives": {}, "auc": {}, "categories": {}}
# value_si as an interpret record carries it — without it C5_unit_missing (S6) holds the record.
_CL = {"parameter_id": "Q22", "value": 5.0, "unit": "L/h", "value_si": 5.0 / 3.6e6,
       "source": "table 1", "name": "CL"}
_VD = {"parameter_id": "Q63", "value": 40.0, "unit": "L", "value_si": 0.04,
       "source": "table 1", "name": "V"}


def _model(*params):
    return {"model_class": "1-compartment", "parameters": list(params)}


def _patch(monkeypatch, tmp_path):
    monkeypatch.setattr(sv, "papers_dir", lambda _drug: tmp_path)
    monkeypatch.setattr(sv, "_log", lambda *a, **k: None)


def _write_validate_cache(tmp_path, entries: dict):
    (tmp_path / sv.VALIDATE_FILE).write_text(yaml.safe_dump(entries), encoding="utf-8")


def _read_validate_cache(tmp_path) -> dict:
    return yaml.safe_load((tmp_path / sv.VALIDATE_FILE).read_text(encoding="utf-8")) or {}


def _stale_extracted_entry():
    """A cached verdict as an OLD validate wrote it: no rules_version key, status extracted."""
    return {"scholar_validation": {"provisional_status": "extracted",
                                   "route_to": "engineer_replication",
                                   "blocking_reasons": [], "checks": [],
                                   "scores": {"internal_consistency": 1.0}}}


# ── rules versioning ───────────────────────────────────────────────────────────────────────

def test_fresh_verdict_is_stamped_with_current_rules_version(monkeypatch, tmp_path):
    _patch(monkeypatch, tmp_path)
    out = sv.validate("drugx", {"Paper_2020": _model(_CL, _VD)})
    assert out["Paper_2020"][sv._RULES_KEY] == sv.VALIDATE_RULES_VERSION
    assert _read_validate_cache(tmp_path)["Paper_2020"][sv._RULES_KEY] == sv.VALIDATE_RULES_VERSION


def test_unversioned_cached_verdict_is_revalidated_not_reused(monkeypatch, tmp_path):
    # The Retlich case: the cache says 'extracted' under old rules; the model is a Vd-only
    # half-complete disposition the CURRENT rules route to review. Must not be reused.
    _patch(monkeypatch, tmp_path)
    _write_validate_cache(tmp_path, {"Paper_2020": _stale_extracted_entry()})
    out = sv.validate("drugx", {"Paper_2020": _model(_VD)})
    assert out["Paper_2020"]["scholar_validation"]["provisional_status"] == "needs_review"
    assert out["Paper_2020"][sv._RULES_KEY] == sv.VALIDATE_RULES_VERSION


def test_outdated_version_number_is_revalidated(monkeypatch, tmp_path):
    _patch(monkeypatch, tmp_path)
    entry = _stale_extracted_entry()
    entry[sv._RULES_KEY] = sv.VALIDATE_RULES_VERSION - 1
    _write_validate_cache(tmp_path, {"Paper_2020": entry})
    out = sv.validate("drugx", {"Paper_2020": _model(_VD)})
    assert out["Paper_2020"]["scholar_validation"]["provisional_status"] == "needs_review"


def test_current_version_cached_verdict_is_reused(monkeypatch, tmp_path):
    # Sentinel status no validate_paper would ever produce: if it survives, the cache was hit.
    _patch(monkeypatch, tmp_path)
    entry = _stale_extracted_entry()
    entry["scholar_validation"]["provisional_status"] = "SENTINEL_FROM_CACHE"
    entry[sv._RULES_KEY] = sv.VALIDATE_RULES_VERSION
    entry[sv._INPUT_KEY] = sv._interpret_hash(_model(_CL, _VD))
    _write_validate_cache(tmp_path, {"Paper_2020": entry})
    out = sv.validate("drugx", {"Paper_2020": _model(_CL, _VD)})
    assert out["Paper_2020"]["scholar_validation"]["provisional_status"] == "SENTINEL_FROM_CACHE"


def test_changed_interpret_record_is_revalidated(monkeypatch, tmp_path):
    # metformin Bardin_2012, 2026-11-03: renormalize_units gave CL/F and V/F their SI values,
    # but the verdict (C5 unit missing) was at the current rules version and was reused
    _patch(monkeypatch, tmp_path)
    entry = _stale_extracted_entry()
    entry["scholar_validation"]["provisional_status"] = "SENTINEL_FROM_CACHE"
    entry[sv._RULES_KEY] = sv.VALIDATE_RULES_VERSION
    entry[sv._INPUT_KEY] = sv._interpret_hash(_model(_VD))
    _write_validate_cache(tmp_path, {"Paper_2020": entry})
    out = sv.validate("drugx", {"Paper_2020": _model(_CL, _VD)})
    assert out["Paper_2020"]["scholar_validation"]["provisional_status"] == "extracted"
    assert out["Paper_2020"][sv._INPUT_KEY] == sv._interpret_hash(_model(_CL, _VD))


def test_force_revalidates_even_a_current_version_entry(monkeypatch, tmp_path):
    _patch(monkeypatch, tmp_path)
    entry = _stale_extracted_entry()
    entry["scholar_validation"]["provisional_status"] = "SENTINEL_FROM_CACHE"
    entry[sv._RULES_KEY] = sv.VALIDATE_RULES_VERSION
    _write_validate_cache(tmp_path, {"Paper_2020": entry})
    out = sv.validate("drugx", {"Paper_2020": _model(_CL, _VD)}, force=True)
    assert out["Paper_2020"]["scholar_validation"]["provisional_status"] == "extracted"


# ── orphan drop ────────────────────────────────────────────────────────────────────────────

def test_bare_stem_superseded_by_splits_is_dropped(monkeypatch, tmp_path):
    # Shape (a) — the case the original guard covered; must still work.
    _patch(monkeypatch, tmp_path)
    _write_validate_cache(tmp_path, {"Paper_2020": _stale_extracted_entry()})
    sv.validate("drugx", {"Paper_2020::grpA": _model(_CL, _VD), "Paper_2020::grpB": _model(_CL, _VD)})
    cache = _read_validate_cache(tmp_path)
    assert "Paper_2020" not in cache
    assert {"Paper_2020::grpA", "Paper_2020::grpB"} <= set(cache)


def test_split_that_interpret_no_longer_emits_is_dropped(monkeypatch, tmp_path):
    # Shape (b) — a re-interpret merged/renamed a split away; the old split key must go.
    _patch(monkeypatch, tmp_path)
    _write_validate_cache(tmp_path, {"Paper_2020::old_split": _stale_extracted_entry(),
                                     "Paper_2020::kept": _stale_extracted_entry()})
    sv.validate("drugx", {"Paper_2020::kept": _model(_CL, _VD)})
    cache = _read_validate_cache(tmp_path)
    assert "Paper_2020::old_split" not in cache
    assert "Paper_2020::kept" in cache


def test_paper_screened_out_entirely_is_dropped_when_named_in_touched_papers(monkeypatch, tmp_path):
    # Shape (c) — the Corsini case: the paper yields NO interpret key at all, so it can only
    # be named through touched_papers (the caller passes the screened set).
    _patch(monkeypatch, tmp_path)
    _write_validate_cache(tmp_path, {"Corsini_1999": _stale_extracted_entry(),
                                     "Other_2001": _stale_extracted_entry()})
    sv.validate("drugx", {"Other_2001": _model(_CL, _VD)},
                touched_papers={"Corsini_1999", "Other_2001"})
    cache = _read_validate_cache(tmp_path)
    assert "Corsini_1999" not in cache
    assert "Other_2001" in cache


def test_paper_not_touched_this_pass_is_left_alone(monkeypatch, tmp_path):
    # The safety property the original guard insisted on: interpreted covers only the papers
    # processed THIS pass, so a key absent from it means nothing unless its paper was touched.
    _patch(monkeypatch, tmp_path)
    _write_validate_cache(tmp_path, {"Untouched_1990": _stale_extracted_entry(),
                                     "Untouched_1990::sub": _stale_extracted_entry()})
    sv.validate("drugx", {"Other_2001": _model(_CL, _VD)})
    cache = _read_validate_cache(tmp_path)
    assert "Untouched_1990" in cache
    assert "Untouched_1990::sub" in cache


def test_untouched_paper_survives_even_when_touched_papers_is_given(monkeypatch, tmp_path):
    _patch(monkeypatch, tmp_path)
    _write_validate_cache(tmp_path, {"Untouched_1990": _stale_extracted_entry()})
    sv.validate("drugx", {"Other_2001": _model(_CL, _VD)}, touched_papers={"Other_2001"})
    assert "Untouched_1990" in _read_validate_cache(tmp_path)


def test_return_value_only_covers_keys_interpret_emitted(monkeypatch, tmp_path):
    _patch(monkeypatch, tmp_path)
    _write_validate_cache(tmp_path, {"Untouched_1990": _stale_extracted_entry()})
    out = sv.validate("drugx", {"Other_2001": _model(_CL, _VD)})
    assert set(out) == {"Other_2001"}
