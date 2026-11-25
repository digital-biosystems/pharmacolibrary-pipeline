"""The drug-page summary counts use the same effective review status as record tables."""
from types import SimpleNamespace

from pharmacolib.docs import build


def test_effective_status_counts_and_pd_paper_collapse():
    pk = [
        {"effective_status": "accepted_with_caveats", "stem": "A_2020"},
        {"effective_status": "rejected", "stem": "B_2021"},
        {"effective_status": "needs_review", "stem": "C_2022"},
    ]
    assert build._effective_counts(pk) == (2, 1, 0)
    pd = [
        {"status": "rejected", "stem": "D_2020"},
        {"status": "extracted", "stem": "D_2020"},
        {"status": "evidence_only", "stem": "E_2021"},
    ]
    assert build._effective_counts(pd, status_key="status", by_paper=True) == (1, 0, 1)


def test_summary_uses_effective_records_not_validate_cache_counts(monkeypatch):
    monkeypatch.setattr(build, "_pd_records", lambda _a: [])
    monkeypatch.setattr(build, "_pgx_records", lambda _a: [])
    monkeypatch.setattr(build, "_paper_stats", lambda _a: {
        "papers": 0, "grobid": 0, "jats": 0, "oa": 0, "nonoa": 0, "nonmem": 0})
    monkeypatch.setattr(build, "_fmt_elapsed", lambda _a: "not captured")
    a = SimpleNamespace(
        token_usage={},
    )
    text = build._render_stats_row(a, [
        {"effective_status": "rejected", "stem": "paper"},
    ])
    assert "| 0/1/0 | 0/0/0 | 0/0/0 |" in text


def test_sidebar_marker_counts_use_effective_domain_status(monkeypatch):
    monkeypatch.setattr(build, "_pd_records", lambda _a: [
        {"status": "accepted_with_caveats", "stem": "PD_2020"},
        {"status": "rejected", "stem": "PD_2020"},
        {"status": "needs_review", "stem": "PD_2021"},
    ])
    monkeypatch.setattr(build, "_pgx_records", lambda _a: [
        {"status": "evidence_only", "stem": "PGx_2020"},
    ])
    a = SimpleNamespace(manifest={})
    pk = [{"effective_status": "accepted_with_caveats", "stem": "PK_2020",
           "reviewed_at": None, "upstream_at": None, "stale": False,
           "model_id": "PK_2020_reference", "scenario": "reference"}]
    entry = build._drug_marker_entry(a, "testdrug", pk)
    assert entry["counts"] == {"pk": 1, "pd": 2, "pgx": 0}
    # PD is counted per response (the research dataset's unit): PD_2020 has two records
    assert entry["tally"] == {"pk": [1, 0, 0], "pd": [2, 1, 0], "pgx": [0, 0, 1]}
    assert entry["papers"] == ["testdrug/PD_2020", "testdrug/PD_2021", "testdrug/PK_2020"]


def test_needs_review_counts_as_extracted_and_unknown_status_as_other():
    recs = [{"effective_status": s, "stem": f"P_{i}"} for i, s in enumerate(
        ["needs_review", "model_quarantined", "extracted", "curated", "rejected",
         "evidence_only", "not captured"])]
    assert build._effective_counts(recs) == (4, 1, 2)
