"""The findings collector reports what a run DID, and never invents a conclusion."""
import json

import pytest

from pharmacolib.pk import run_findings as rf


LOG = """\
[2026-09-23 18:43:13] === [1/14] scholar_agent agomelatine ===
  [transient] Xie_2019: semantic_scholar answered 403/429/5xx or timed out — not recorded as failed
  [transient] Xie_2019: unpaywall answered 403/429/5xx or timed out — not recorded as failed
[scholarv2 xcheck] Dilli_2022: block (agreement=0.2, 3 mismatch, 4 routed)
[scholarv2 xcheck] Abduljalil_2010: elevate (agreement=1.0, 0 mismatch, 0 routed)
[scholarpd xcheck] Bespalov_2025::NR1: block (agreement=0.0, 4 routed)
[review xcheck] Główka_2019: flag (agreement=0.0, 0 mismatch)
[engineer_agent]   value unit 'l/h' not recognised — defaulting value
[2026-09-23 21:31:46] === [2/14] scholar_agent amitriptyline ===
[2026-09-23 21:31:46] ISSUES: screen_no_text=18  vision_parse_failed=0  grobid_fallback=2
[2026-09-23 21:31:46] TOKENS by stage: pd: 10/1  poppk: 20/2
"""


@pytest.fixture
def run(tmp_path, monkeypatch):
    log = tmp_path / "scholar-dg-TEST.log"
    log.write_text(LOG, encoding="utf-8")
    monkeypatch.setattr(rf, "run_record", lambda label: {
        "label": label, "host": "http://worker-03.example.invalid:11434", "drugs": 14,
        "processed": 13, "elapsed_h": 2.809, "status": "finished", "attempts": 2,
        "model": "qwen3.8:27b-mtp-q8_0", "tokens": {"in": 100, "out": 20, "calls": 8},
        "finished_at": "2026-09-23T21:31:46+00:00"})
    monkeypatch.setattr(rf.paths, "find_drug_dir", lambda *_a, **_k: None)
    return log


def test_verdicts_are_counted_per_tier(run, tmp_path):
    b = rf.collect("dg-TEST", log=run, out_dir=tmp_path)
    assert b["xcheck"] == {"scholarv2": {"block": 1, "elevate": 1},
                           "scholarpd": {"block": 1}, "review": {"flag": 1}}


def test_repeated_complaints_collapse_into_buckets_with_an_example(run, tmp_path):
    b = rf.collect("dg-TEST", log=run, out_dir=tmp_path)
    buckets = {r["bucket"]: r for r in b["buckets"]}
    assert buckets["OA source transient (retried next run)"]["count"] == 2
    assert "Xie_2019" in buckets["OA source transient (retried next run)"]["example"]
    assert buckets["unit not recognised — library default used"]["count"] == 1


def test_the_runs_own_issue_counters_are_reported_not_re_derived(run, tmp_path):
    b = rf.collect("dg-TEST", log=run, out_dir=tmp_path)
    assert b["issues"] == {"screen_no_text": 18, "vision_parse_failed": 0, "grobid_fallback": 2}


def test_drugs_and_stage_tokens_come_from_the_log(run, tmp_path):
    b = rf.collect("dg-TEST", log=run, out_dir=tmp_path)
    assert b["drugs_seen"] == ["agomelatine", "amitriptyline"]
    assert b["stage_tokens"] == "pd: 10/1  poppk: 20/2"


def test_a_delta_lists_only_what_changed(run, tmp_path):
    first = rf.collect("dg-TEST", log=run, out_dir=tmp_path)
    (tmp_path / "dg-TEST.json").write_text(json.dumps(first, default=str), encoding="utf-8")
    second = rf.collect("dg-TEST", log=run, out_dir=tmp_path)
    assert second["previous"] == []          # nothing changed → nothing said


def test_the_draft_entry_states_facts_and_asks_for_curation(run, tmp_path):
    b = rf.collect("dg-TEST", log=run, out_dir=tmp_path)
    entry = rf.draft_entry(b)
    assert entry.startswith("### dg-TEST — 2026-09-23 (configured endpoint; 13 of 14 drugs; 2 h 49 min)")
    assert "Auto-collected — not yet curated" in entry
    assert "TODO curate" in entry
    # it must not claim a cause or a fix — those are the curator's
    assert "should" not in entry.lower() and "because" not in entry.lower()


def test_the_entry_goes_above_the_newest_existing_one(tmp_path):
    f = tmp_path / "IMPROVEMENTS.md"
    f.write_text("# head\n\n## Scholar\n\n- S1 · thing\n\n### dg-OLD — 2026-09-01 (x)\n\n- old\n",
                 encoding="utf-8")
    rf.append_entry("### dg-NEW — 2026-09-24 (y)\n\n- new\n", path=f)
    body = f.read_text(encoding="utf-8")
    assert body.index("### dg-NEW") < body.index("### dg-OLD")   # newest first
    assert body.index("## Scholar") < body.index("### dg-NEW")   # the prose sections stay on top


def test_a_second_collection_of_the_same_run_replaces_its_entry(tmp_path):
    """The runner's hook and a hand-started waiter can both fire for one run — dph got two
    identical sections on 2026-09-24. A run has one entry."""
    f = tmp_path / "IMPROVEMENTS.md"
    f.write_text("# head\n\n### dg-OLD — 2026-09-01 (x)\n\n- old\n", encoding="utf-8")
    entry = "### dph — 2026-09-24 (node02; 18 of 18 drugs)\n\n- first collection\n"
    rf.append_entry(entry, path=f)
    rf.append_entry("### dph — 2026-09-24 (node02; 18 of 18 drugs)\n\n- second collection\n",
                    path=f)
    body = f.read_text(encoding="utf-8")
    assert body.count("### dph — 2026-09-24") == 1
    assert "second collection" in body and "first collection" not in body
    assert "### dg-OLD" in body                      # other entries are untouched


def test_append_replaces_the_same_runs_entry_even_if_its_counts_changed(tmp_path):
    f = tmp_path / "IMPROVEMENTS.md"
    f.write_text("# Improvements\n\n### dg-X — 2026-09-28 (node02; 5 of 9 drugs; 1 h)\n\nold\n\n"
                 "### dg-W — 2026-09-27 (node03; 1 of 1 drugs; 2 h)\n\nkeep\n", encoding="utf-8")
    assert rf.append_entry("### dg-X — 2026-09-28 (node02; 9 of 9 drugs; 2 h)\n\nnew\n", f)
    body = f.read_text(encoding="utf-8")
    assert body.count("### dg-X — 2026-09-28") == 1 and "new" in body and "old" not in body
    assert "keep" in body


def test_reviewer_set_writes_improvements_only_when_asked(monkeypatch):
    import sys
    from pharmacolib.pk import reviewer_agent_set as ras
    calls = {}
    monkeypatch.setattr(ras, "reviewer_agent_set", lambda **kw: {})
    monkeypatch.setattr(rf, "report", lambda label, **kw: calls.setdefault(label, kw))
    monkeypatch.setattr(sys, "argv", ["x", "--source", "dg-X", "--backend", "none"])
    ras.main()
    assert not calls                                     # default: reviewer as before
    monkeypatch.setattr(sys, "argv", ["x", "--source", "dg-X", "--backend", "none",
                                      "--improvements", "--text-backend", "ollama",
                                      "--text-model", "m1", "--text-url", "http://h:1"])
    ras.main()
    assert calls["dg-X"]["append"] is True and calls["dg-X"]["make_backend_fn"] is not None
    calls.clear()
    monkeypatch.setattr(sys, "argv", ["x", "--drug", "aspirin", "--improvements"])
    ras.main()
    assert not calls


def test_yield_funnel_says_where_each_drug_lost_its_records():
    from pharmacolib.pk import run_findings as rf
    lines = [
        "[2026-11-19 17:15:02] [scholar_agent] SUMMARY a: popPK_papers=0 relevant=0 records=0 iterations=3",
        "[2026-11-19 17:16:31] [scholar_agent] SUMMARY b: popPK_papers=2 relevant=0 records=0 iterations=3  [!] x",
        "[2026-11-19 17:17:31] [scholar_agent] SUMMARY c: popPK_papers=4 relevant=2 records=0 iterations=3",
        "[2026-11-19 17:18:31] [scholar_agent] SUMMARY d: popPK_papers=4 relevant=2 records=5 iterations=3",
        "[2026-11-19 17:19:31] [scholar_agent] SUMMARY a: popPK_papers=0 relevant=0 records=0 iterations=3",
    ]
    f = rf.yield_funnel(lines)
    assert f == {"drugs": 4, "with_records": 1, "records": 5, "no_papers": ["a"],
                 "none_relevant": ["b"], "relevant_no_records": ["c"]}
    # records without a single cross-check verdict is called out; zero records too
    assert any("cross-check silent" in w for w in rf.warnings_for(f, {}))
    assert not rf.warnings_for(f, {"scholarv2": {"flag": 1}})
    zero = rf.yield_funnel(lines[:3])
    assert any("zero yield" in w for w in rf.warnings_for(zero, {}))
