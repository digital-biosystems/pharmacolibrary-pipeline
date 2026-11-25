from types import SimpleNamespace

import yaml

from pharmacolib import drug_groups
from pharmacolib.literature import download as dl


def _reset_transport_state():
    dl._transient_failures = 0
    dl._host_failures.clear()
    dl._host_open_until.clear()


def test_get_retries_transient_status_then_succeeds(monkeypatch):
    _reset_transport_state()
    replies = iter([
        SimpleNamespace(status_code=403, headers={"Retry-After": "0"}),
        SimpleNamespace(status_code=200, headers={}),
    ])
    calls = []
    monkeypatch.setattr(dl, "_wait", lambda *a, **k: None)
    monkeypatch.setattr(dl.time, "sleep", lambda seconds: None)
    monkeypatch.setattr(dl.requests, "get", lambda url, **kwargs: calls.append(url) or next(replies))

    response = dl._get("https://oa.example/paper")

    assert response.status_code == 200
    assert len(calls) == 2
    assert dl._transient_failures == 1


def test_get_opens_circuit_after_repeated_transient_responses(monkeypatch):
    _reset_transport_state()
    monkeypatch.setattr(dl, "_DOWNLOAD_RETRIES", 0)
    monkeypatch.setattr(dl, "_CIRCUIT_THRESHOLD", 2)
    monkeypatch.setattr(dl, "_CIRCUIT_COOLDOWN", 60)
    monkeypatch.setattr(dl, "_wait", lambda *a, **k: None)
    now = [100.0]
    monkeypatch.setattr(dl.time, "monotonic", lambda: now[0])
    calls = []

    def unavailable(url, **kwargs):
        calls.append(url)
        return SimpleNamespace(status_code=503, headers={})

    monkeypatch.setattr(dl.requests, "get", unavailable)
    dl._get("https://oa.example/one")
    dl._get("https://oa.example/two")
    response = dl._get("https://oa.example/three")

    assert response is None
    assert len(calls) == 2
    assert dl._transient_failures == 3

    now[0] += 61
    dl._get("https://oa.example/four")
    assert len(calls) == 3


def test_group_source_resolves_only_group_drugs_with_cached_search(tmp_path, monkeypatch):
    group_drug = tmp_path / "drug_one"
    papers = group_drug / "papers"
    papers.mkdir(parents=True)
    (papers / "pubmed_results.yaml").write_text("queries: []\n", encoding="utf-8")
    missing_search = tmp_path / "drug_two"
    (missing_search / "papers").mkdir(parents=True)
    monkeypatch.setattr(drug_groups, "group_dirs", lambda group: [group_drug, missing_search])

    assert dl.resolve_drug_dirs(source="dg-C05B") == [group_drug]


def test_transient_source_misses_are_not_persisted_as_definitive_failures(tmp_path, monkeypatch):
    _reset_transport_state()
    monkeypatch.setattr(dl, "_fetch_suppl", False)
    monkeypatch.setattr(dl, "_CORE_KEY", "")
    monkeypatch.setattr(dl, "PUBLISHER_DIRECT", False)
    monkeypatch.setattr(dl, "FALLBACK_DOWNLOAD_URL", "")

    def transient_miss(*args, **kwargs):
        dl._note_transient()
        return None

    monkeypatch.setattr(dl, "try_europepmc", transient_miss)
    monkeypatch.setattr(dl, "try_semantic_scholar", transient_miss)
    monkeypatch.setattr(dl, "try_unpaywall", transient_miss)
    monkeypatch.setattr(dl, "try_openalex", transient_miss)

    outcome = dl.process_article(
        {"pmid": "123", "doi": "10.1234/example", "title": "Example paper",
         "authors": "Example A", "year": "2024"},
        tmp_path,
        force=False,
    )

    assert outcome == "metadata"
    metadata = yaml.safe_load((tmp_path / "Example_2024_metadata.yaml").read_text())
    assert "failed_sources" not in metadata


def test_configured_fallback_runs_after_oa_sources_miss(tmp_path, monkeypatch):
    _reset_transport_state()
    monkeypatch.setattr(dl, "_fetch_suppl", False)
    monkeypatch.setattr(dl, "_CORE_KEY", "")
    monkeypatch.setattr(dl, "PUBLISHER_DIRECT", False)
    monkeypatch.setattr(dl, "FALLBACK_DOWNLOAD_URL", "https://resolver.example")
    monkeypatch.setattr(dl, "_pdf_page_count", lambda pdf: 1)

    def miss(*args, **kwargs):
        return None

    monkeypatch.setattr(dl, "try_europepmc", miss)
    monkeypatch.setattr(dl, "try_semantic_scholar", miss)
    monkeypatch.setattr(dl, "try_unpaywall", miss)
    monkeypatch.setattr(dl, "try_openalex", miss)
    monkeypatch.setattr(
        dl, "try_fallback",
        lambda doi: (b"%PDF-example", "https://resolver.example/paper"),
    )

    outcome = dl.process_article(
        {"pmid": "123", "doi": "10.1234/example", "title": "Example paper",
         "authors": "Example A", "year": "2024"},
        tmp_path,
        force=False,
    )

    assert outcome == "pdf_fallback"
    metadata = yaml.safe_load((tmp_path / "Example_2024_metadata.yaml").read_text())
    assert metadata["pdf_source"] == "fallback"
    assert (tmp_path / "Example_2024.pdf").is_file()


def test_s2_batch_lookup_replaces_per_paper_requests(monkeypatch):
    """One POST per drug fills the cache; try_semantic_scholar then asks S2 nothing, falls
    through to the DOI only for a PMID S2 does not know, and a known paper without an OA copy
    is a definitive miss (no transient)."""
    from pharmacolib.literature import download as D
    posts, gets = [], []

    class R:
        def __init__(self, data): self.ok, self.status_code, self._d, self.headers = True, 200, data, {}
        def json(self): return self._d

    def fake_post(url, params=None, json=None, **kw):
        posts.append(list(json["ids"]))
        answer = {"PMID:1": {"openAccessPdf": {"url": "https://oa.example/1.pdf"}},
                  "PMID:2": {"openAccessPdf": None}, "PMID:3": None,
                  "DOI:10.1/three": {"openAccessPdf": {"url": "https://oa.example/3.pdf"}}}
        return R([answer.get(i) for i in json["ids"]])
    monkeypatch.setattr(D.requests, "post", fake_post)
    monkeypatch.setattr(D, "_get", lambda *a, **k: gets.append(a) or None)
    monkeypatch.setattr(D, "_wait", lambda *a, **k: None)
    monkeypatch.setattr(D, "_pdf_from_url", lambda u: b"%PDF-1.4 " + u.encode())
    D._s2_cache.clear()
    arts = [{"pmid": "1"}, {"pmid": "2", "doi": "10.1/two"}, {"pmid": "3", "doi": "10.1/three"}]
    assert D.s2_prefetch(arts) == 4
    assert posts == [["PMID:1", "PMID:2", "PMID:3"], ["DOI:10.1/three"]]
    assert D.try_semantic_scholar("1", "")[1] == "https://oa.example/1.pdf"
    before = D._transient_failures
    assert D.try_semantic_scholar("2", "10.1/two") is None and D._transient_failures == before
    assert D.try_semantic_scholar("3", "10.1/three")[1] == "https://oa.example/3.pdf"
    assert gets == []                                   # no per-paper S2 request at all
    D._s2_cache.clear()


def test_transient_line_names_the_cause():
    from pharmacolib.literature import download as D
    D._note_transient(reason="not asked (circuit paused after repeated failures)",
                      host="api.semanticscholar.org")
    assert D._last_transient == "not asked (circuit paused after repeated failures) at api.semanticscholar.org"
    D._note_transient("https://onlinelibrary.wiley.com/doi/pdf/x", reason="HTTP 403")
    assert D._last_transient == "HTTP 403 at onlinelibrary.wiley.com"


def _definitive_miss_run(tmp_path, monkeypatch, year, checked_at):
    _reset_transport_state()
    monkeypatch.setattr(dl, "_fetch_suppl", False)
    monkeypatch.setattr(dl, "_CORE_KEY", "")
    monkeypatch.setattr(dl, "PUBLISHER_DIRECT", False)
    monkeypatch.setattr(dl, "FALLBACK_DOWNLOAD_URL", "")
    tried = []
    for name in ("try_europepmc", "try_semantic_scholar", "try_unpaywall", "try_openalex"):
        monkeypatch.setattr(dl, name, lambda *a, _n=name, **k: tried.append(_n) or None)
    meta = tmp_path / f"Example_{year}_metadata.yaml"
    meta.write_text(yaml.safe_dump({
        "title": "Example paper", "pmid": "123", "doi": "10.1234/example", "year": str(year),
        "pdf_source": "none", "failed_checked_at": checked_at,
        "failed_sources": ["europepmc", "openalex", "semantic_scholar", "unpaywall"]}))
    outcome = dl.process_article(
        {"pmid": "123", "doi": "10.1234/example", "title": "Example paper",
         "authors": "Example A", "year": str(year)}, tmp_path, force=False)
    return outcome, tried, yaml.safe_load(meta.read_text())


def test_recent_papers_definitive_misses_are_rechecked_after_the_embargo_window(tmp_path, monkeypatch):
    from datetime import datetime, timedelta, timezone
    now = datetime.now(timezone.utc)
    old_check = (now - timedelta(days=120)).isoformat()
    outcome, tried, meta = _definitive_miss_run(tmp_path, monkeypatch, now.year - 1, old_check)
    assert len(tried) == 4 and outcome == "metadata"
    assert meta["failed_checked_at"] > old_check            # the new miss is dated afresh


def test_fresh_misses_and_old_papers_are_not_rechecked(tmp_path, monkeypatch):
    from datetime import datetime, timedelta, timezone
    now = datetime.now(timezone.utc)
    recent_check = (now - timedelta(days=10)).isoformat()
    assert _definitive_miss_run(tmp_path, monkeypatch, now.year - 1, recent_check)[0] == "skipped_exhausted"
    old_check = (now - timedelta(days=400)).isoformat()
    assert _definitive_miss_run(tmp_path, monkeypatch, now.year - 10, old_check)[0] == "skipped_exhausted"


def test_circuit_cooldown_doubles_for_each_trip_in_a_row_and_resets_on_an_answer(monkeypatch):
    dl._host_trips.clear()
    monkeypatch.setattr(dl, "_CIRCUIT_COOLDOWN", 60)
    monkeypatch.setattr(dl, "_CIRCUIT_COOLDOWN_MAX", 900)
    assert [dl._cooldown_for("s2.example") for _ in range(6)] == [60, 120, 240, 480, 900, 900]
    # the server's own Retry-After wins when it asks for more (capped)
    assert dl._cooldown_for("other.example", retry_after=300) == 300
    assert dl._cooldown_for("other.example", retry_after=5000) == 900
    dl._host_trips.clear()


def test_a_good_answer_resets_the_trip_count(monkeypatch):
    _reset_transport_state()
    dl._host_trips.clear()
    dl._host_trips["oa.example"] = 3
    monkeypatch.setattr(dl, "_wait", lambda *a, **k: None)
    monkeypatch.setattr(dl.requests, "get",
                        lambda url, **kw: SimpleNamespace(status_code=200, headers={}))
    assert dl._get("https://oa.example/ok").status_code == 200
    assert "oa.example" not in dl._host_trips


def test_retry_after_is_read_as_seconds_or_a_date():
    assert dl._retry_after_s(SimpleNamespace(headers={"Retry-After": "120"})) == 120.0
    assert dl._retry_after_s(SimpleNamespace(headers={})) == 0.0
    assert dl._retry_after_s(None) == 0.0
    assert dl._retry_after_s(SimpleNamespace(headers={"Retry-After": "soon"})) == 0.0
