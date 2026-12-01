"""The pipeline page's model tiles: per-drug verdict, model and replication counts in the
index entry (docs.build.model_stats_entry), their totals (docs.ledger.model_stats), the two
tiles, the counts in the Record status table, and the index-only backfill."""
import json

import yaml

from pharmacolib.docs import build as B
from pharmacolib.docs import build_set as BS
import pytest
from pharmacolib.docs import ledger as L


@pytest.fixture(autouse=True)
def _no_toxin_walk(monkeypatch):
    # the toxin tile walks the toxin store; the tests give it fixed numbers
    monkeypatch.setattr(L, "toxin_records", lambda: {
        "tk": {"records": 0, "toxins": 0}, "td": {"records": 0, "toxins": 0},
        "tgx": {"records": 0, "toxins": 0}})


def _chk(status, kind="replication"):
    return {"id": "T1_x", "kind": kind, "status": status}


def test_replication_class():
    assert B._replication_class(None) == "no_check"
    assert B._replication_class({"checks": [_chk("pass", "construction")]}) == "no_check"
    assert B._replication_class({"checks": [_chk("pass"), _chk("skipped")]}) == "pass"
    assert B._replication_class({"checks": [_chk("pass"), _chk("fail")]}) == "fail"
    assert B._replication_class({"checks": [_chk("skipped"), _chk("reported_not_gated")]}) \
        == "no_reference"
    recs = [{"review": {"checks": [_chk("pass")]}, "has_review": True, "stale": False},
            {"review": {"checks": [_chk("fail")]}, "has_review": True, "stale": True},
            {"review": {}, "has_review": False, "stale": False}]
    assert B._replication_counts(recs) == {"pass": 1, "stale": 1, "no_check": 1}


def _store(docs, entries):
    docs.mkdir(parents=True, exist_ok=True)
    (docs / ".index.json").write_text(json.dumps(entries))


ENTRIES = {
    "drug_a": {"slug": "a", "dir": "drug_a",
               "verdicts": {"pk": {"curated_candidate": 3, "rejected": 2, "model_quarantined": 1},
                            "pd": {"accepted_with_caveats": 1},
                            "pgx": {"extracted": 2, "evidence_only": 1}},
               "models": {"pk": 4, "pd": 1, "quarantined": 1},
               "replication": {"pass": 3, "fail": 1, "no_reference": 2}},
    "drug_b": {"slug": "b", "dir": "drug_b",
               "verdicts": {"pk": {"curated": 1}}, "models": {"pk": 1, "pd": 0, "quarantined": 0},
               "replication": {"pass": 1}},
    "drug_c": {"slug": "c", "dir": "drug_c"},                    # written before the fields
}
# a toxin of the same name: its own page directory, counted in the toxin half of each cell
TOXIN = {"toxin_b": {"slug": "b", "dir": "toxin_b", "verdicts": {"pk": {"curated_candidate": 2}},
                     "models": {"pk": 2, "pd": 0, "quarantined": 0}}}


def test_model_stats_and_tiles(tmp_path, monkeypatch):
    docs = tmp_path / "docs"
    _store(docs, ENTRIES)
    ms = L.model_stats(docs)
    assert ms["pages"] == 3 and ms["counted"] == 2
    assert ms["models"] == {"pk": 5, "pd": 1, "quarantined": 1}
    assert ms["replication"] == {"pass": 4, "fail": 1, "no_reference": 2}
    assert ms["verdicts"]["pk"] == {"reproduces": 3, "rejected": 2, "needs_review": 1,
                                    "curated": 1}
    assert ms["verdicts"]["pgx"] == {"not_simulated": 2, "other": 1}
    assert ms["internal"]["pk"]["model_quarantined"] == 1
    assert ms["by_scope"]["drug"]["pk"] == ms["verdicts"]["pk"] and ms["by_scope"]["toxin"] == {}

    monkeypatch.setattr(L, "library_counts", lambda: {"version": "26.11", "models": 1246})
    (t1, v1, s1), (t2, v2, s2, bar) = L._model_tiles(docs)
    assert t1 == "Generated models · replicate paper" and v1 == "7 · 4"
    assert s1.startswith("1,246 shipped in the 26.11 library")
    assert "replication fails 1" in s1 and "no reference values 2" in s1
    assert "counted over 2 of 3 drug pages" in s1
    assert t2.startswith("Record verdicts") and v2 == "11" and bar.startswith('<div class="bar">')
    assert 'title="Reproduces paper: 3"' in bar
    monkeypatch.setattr(L, "store_coverage", lambda _r: {"read": 0, "extracted": 0})
    monkeypatch.setattr(L, "_species", lambda: {})
    html_ = L._tiles([], docs)
    assert '<b>11</b><div class="bar">' in html_ and "replicate paper" in html_
    assert "reproduces paper 3" in s2 and "rejected 2" in s2 and "other 1" in s2
    assert L._model_tiles(None) == []
    _store(docs, {"drug_c": ENTRIES["drug_c"]})
    assert L._model_tiles(docs) == []                            # nothing counted yet


def test_status_table_counts(tmp_path, monkeypatch):
    docs = tmp_path / "docs"
    _store(docs, {**ENTRIES, **TOXIN})
    monkeypatch.setattr(BS, "_library_note", lambda: "")
    for f in ("_scholar_for_note", "_library_models", "live_numbers"):   # no KB/library scan
        monkeypatch.setattr(BS, f, lambda *_a: None)
    BS._write_pipeline(docs, "", force=True, written=[], skipped=[])
    text = (docs / "pipeline.md").read_text()
    assert ("| Status | Meaning | popPK (drug/toxin) | PD (drug/toxin) | PGx (drug/toxin) |"
            in text)
    row = next(x for x in text.splitlines() if x.startswith("| **Reproduces paper**"))
    assert row.endswith("| 3/2 | 0/0 | 0/0 |")
    row = next(x for x in text.splitlines() if x.startswith("| **Curated"))
    assert row.endswith("| 1/0 | 0/0 | 0/0 |")
    assert "| other |" in text and "Counted over 3 of 4 drug pages" in text


def test_index_only_backfill(tmp_path, monkeypatch):
    kb = tmp_path / "kb"
    d = kb / "drugs" / "drug_tolva"
    (d / "papers").mkdir(parents=True)
    (d / "models" / "modelica" / "pd").mkdir(parents=True)
    (d / "manifest.yaml").write_text(yaml.safe_dump({"generic_name": "tolva"}))
    (d / "models" / "modelica" / "Tolva_Smith2020_reference.mo").write_text("model M end M;")
    (d / "models" / "modelica" / "pd" / "Tolva_Smith2020_pd.mo").write_text("model P end P;")
    interp = {"model_class": "1C", "parameters": [{"parameter_id": "Q22", "value": "5"}]}
    (d / "papers" / "_interpretv2.yaml").write_text(yaml.safe_dump({"Smith_2020": interp}))
    (d / "papers" / "_reviewv2.yaml").write_text(yaml.safe_dump({"Smith_2020::reference": {
        "review": {"final_status": "curated_candidate",
                   "checks": [_chk("pass"), _chk("skipped")]}}}))
    docs = tmp_path / "docs"
    _store(docs, {"drug_tolva": {"slug": "tolva", "dir": "drug_tolva", "name": "tolva"}})
    monkeypatch.delenv("PHARMACOLIB_TOXIN_MODE", raising=False)
    assert BS.refresh_index_models(docs_dir=docs, kb_dir=kb) == 1
    e = json.loads((docs / ".index.json").read_text())["drug_tolva"]
    assert e["name"] == "tolva"                                   # the rest kept
    assert e["models"] == {"pk": 1, "pd": 1, "pgx": 0, "quarantined": 0}
    assert e["replication"] == {"pass": 1}
    assert e["verdicts"]["pk"] == {"curated_candidate": 1}
