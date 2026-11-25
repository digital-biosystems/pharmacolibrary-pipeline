"""literature.paging: further PubMed pages while a drug's popPK paper set holds few relevant
papers; fetch_pubmed.fetch_next_page; the title/abstract triage cache. Replaces
test_widen_low_fulltext.py (widen_if_low_fulltext was folded into paging, 2026-11-03)."""
import yaml

from pharmacolib.literature import fetch_pubmed as fp
from pharmacolib.literature import paging

CFG = {"max_results": 30, "page_size": 30, "min_relevant": 15, "max_pages": 3, "min_yield": 2}


def _arts(lo, hi):
    return [{"pmid": str(i), "title": f"t{i}", "abstract": f"a{i}"} for i in range(lo, hi)]


def _drug(tmp_path, queries, triage=None):
    d = tmp_path / "drug_testdrug"
    p = d / "papers"
    p.mkdir(parents=True)
    (p / "pubmed_results.yaml").write_text(yaml.safe_dump({"queries": queries}))
    if triage is not None:
        (p / paging.TRIAGE_FILE).write_text(yaml.safe_dump(triage))
    return d


def _q(qtype, total, lo, hi, **kw):
    return {"type": qtype, "query": f"{qtype} query", "total_in_pubmed": total,
            "returned": hi - lo, "articles": _arts(lo, hi), **kw}


def _scores(pmids, score):
    return {str(i): {"score": score} for i in pmids}


# ── decide ────────────────────────────────────────────────────────────────────

def _a(relevant=0, unscored=0, queries=(), reformulated=False):
    a = paging.Assessment(drug="x", relevant=relevant, unscored=unscored,
                          queries=list(queries), reformulated=reformulated)
    return paging.decide(a, CFG)


def test_decide_enough():
    assert _a(relevant=15).decision == "enough"


def test_decide_triage_when_unscored_could_reach_the_target():
    assert _a(relevant=5, unscored=10,
              queries=[paging.QueryState("population_pk", 100, 30, 0)]).decision == "triage"


def test_decide_exhausted_points_to_reformulation():
    a = _a(relevant=3, queries=[paging.QueryState("population_pk", 12, 12, 0)])
    assert a.decision == "exhausted" and "reformulate" in a.detail
    a = _a(relevant=3, queries=[paging.QueryState("population_pk", 12, 12, 0)],
           reformulated=True)
    assert "already used" in a.detail


def test_decide_page_and_page_cap():
    q = paging.QueryState("population_pk", 200, 30, 0)
    a = _a(relevant=5, queries=[q])
    assert a.decision == "page" and "+30 of 170" in a.detail
    assert _a(relevant=5, queries=[paging.QueryState("population_pk", 200, 120, 3)]
              ).decision == "page_cap"


# ── assess / count ────────────────────────────────────────────────────────────

def test_full_text_score_wins_over_triage_and_counts_once(tmp_path):
    d = _drug(tmp_path, [_q("population_pk", 40, 0, 3), _q("pkpd_modeling", 40, 2, 4),
                         _q("pharmacogenomics", 40, 10, 20)],
              triage=_scores([0, 1, 2, 3], 2))
    p = d / "papers"
    (p / "A_2020_metadata.yaml").write_text(yaml.safe_dump({"pmid": "0"}))
    (p / paging.RELEVANCE_FILE).write_text(yaml.safe_dump({"A_2020": {"score": 8}}))
    a = paging.assess(d, CFG)
    # pmid 0 relevant by full text; 1, 2, 3 irrelevant by triage (2 listed twice, counted
    # once); the pharmacogenomics query is not part of the popPK set
    assert (a.relevant, a.irrelevant, a.unscored) == (1, 3, 0)


# ── ensure_relevant ───────────────────────────────────────────────────────────

class _Fake:
    """fetch_page appends the next ranks to the stored query; triage scores pmids < cut."""

    def __init__(self, d, relevant_pmids):
        self.d, self.rel, self.calls = d, set(relevant_pmids), []

    def fetch_page(self, qtype, n):
        path = self.d / "papers" / "pubmed_results.yaml"
        rec = yaml.safe_load(path.read_text())
        q = next(x for x in rec["queries"] if x["type"] == qtype)
        depth = q.get("depth") or q["returned"]
        new = _arts(depth, min(depth + n, q["total_in_pubmed"]))
        q["articles"] += new
        q["depth"] = depth + len(new)
        q["pages"] = q.get("pages", 0) + 1
        path.write_text(yaml.safe_dump(rec))
        self.calls.append((qtype, depth, n))
        return new

    def triage(self, arts):
        path = self.d / "papers" / paging.TRIAGE_FILE
        cache = yaml.safe_load(path.read_text()) if path.is_file() else {}
        for a in arts:
            cache[a["pmid"]] = {"score": 8 if int(a["pmid"]) in self.rel else 1}
        path.write_text(yaml.safe_dump(cache))


def test_pages_until_enough_relevant(tmp_path):
    d = _drug(tmp_path, [_q("population_pk", 200, 0, 30)])
    f = _Fake(d, relevant_pmids=list(range(5)) + list(range(30, 45)))
    res = paging.ensure_relevant(d, cfg=CFG, triage=f.triage, fetch_page=f.fetch_page)
    assert res["stop"] == "enough"
    assert (res["relevant_before"], res["relevant_after"]) == (0, 20)
    assert f.calls == [("population_pk", 30, 30)]          # the next page starts at depth


def test_stops_on_low_yield(tmp_path):
    d = _drug(tmp_path, [_q("population_pk", 200, 0, 30)])
    f = _Fake(d, relevant_pmids=[1, 2, 3, 31])                # the second page adds one
    res = paging.ensure_relevant(d, cfg=CFG, triage=f.triage, fetch_page=f.fetch_page)
    assert res["stop"].startswith("low_yield") and res["pages"] == 1


def test_stops_when_pubmed_is_exhausted(tmp_path):
    d = _drug(tmp_path, [_q("population_pk", 12, 0, 12)])
    f = _Fake(d, relevant_pmids=[1])
    res = paging.ensure_relevant(d, cfg=CFG, triage=f.triage, fetch_page=f.fetch_page)
    assert res["stop"] == "exhausted" and f.calls == []


def test_stops_at_the_page_cap(tmp_path):
    d = _drug(tmp_path, [_q("population_pk", 1000, 0, 30)])
    f = _Fake(d, relevant_pmids=[i for i in range(1000) if i % 10 == 0])   # 3 per page
    res = paging.ensure_relevant(d, cfg=CFG, triage=f.triage, fetch_page=f.fetch_page)
    assert res["pages"] == 3 and res["stop"] == "page_cap"


def test_a_rerun_after_enough_fetches_nothing(tmp_path):
    d = _drug(tmp_path, [_q("population_pk", 200, 0, 30)])
    f = _Fake(d, relevant_pmids=range(0, 200, 2))
    paging.ensure_relevant(d, cfg=CFG, triage=f.triage, fetch_page=f.fetch_page)
    n = len(f.calls)
    res = paging.ensure_relevant(d, cfg=CFG, triage=f.triage, fetch_page=f.fetch_page)
    assert res["stop"] == "enough" and len(f.calls) == n


def test_cached_only_does_nothing(tmp_path, monkeypatch):
    monkeypatch.setenv("PK_CACHED_PAPERS_ONLY", "1")
    d = _drug(tmp_path, [_q("population_pk", 200, 0, 30)])
    f = _Fake(d, relevant_pmids=[])
    res = paging.ensure_relevant(d, cfg=CFG, triage=f.triage, fetch_page=f.fetch_page)
    assert res["stop"] == "cached_only" and f.calls == []


# ── fetch_pubmed ──────────────────────────────────────────────────────────────

def test_fetch_next_page_starts_at_depth_and_fetches_only_new_pmids(tmp_path, monkeypatch):
    d = _drug(tmp_path, [_q("population_pk", 100, 0, 30, depth=30),
                         _q("pkpd_modeling", 50, 40, 45)])
    seen = {}

    def esearch(query, n, retstart=0, **kw):
        seen["esearch"] = (query, n, retstart)
        return [str(i) for i in range(retstart, retstart + n)], 100

    def efetch(pmids):
        seen["efetch"] = list(pmids)
        return [{"pmid": p, "title": f"t{p}"} for p in pmids]

    monkeypatch.setattr(fp, "esearch", esearch)
    monkeypatch.setattr(fp, "efetch", efetch)
    new = fp.fetch_next_page(d, "population_pk", 30)
    assert seen["esearch"] == ("population_pk query", 30, 30)
    # 40-44 are already listed under pkpd_modeling: not fetched again, not new
    assert seen["efetch"] == [str(i) for i in range(30, 60) if not 40 <= i < 45]
    assert len(new) == 25
    q = yaml.safe_load((d / "papers" / "pubmed_results.yaml").read_text())["queries"][0]
    assert (q["depth"], q["pages"], q["returned"]) == (60, 1, 55)


def test_merge_keeps_the_deeper_reach_and_page_count(tmp_path):
    out = tmp_path / "pubmed_results.yaml"
    out.write_text(yaml.safe_dump({"queries": [
        {"type": "population_pk", "depth": 60, "pages": 1, "articles": _arts(0, 60)}]}))
    rec = fp._merge_with_existing(out, {"queries": [
        {"type": "population_pk", "depth": 30, "articles": _arts(0, 30)}]})
    q = rec["queries"][0]
    assert (q["depth"], q["pages"], q["returned"]) == (60, 1, 60)


def test_pre_1995_pass_trigger(monkeypatch):
    calls = []

    def esearch(query, n, maxdate=None, **kw):
        calls.append(maxdate)
        return [], esearch.total

    monkeypatch.setattr(fp, "esearch", esearch)
    monkeypatch.setattr(fp, "efetch", lambda pmids: [])
    for max_results, total, expect in ((10, 29, False), (10, 30, True),
                                       (30, 30, False), (30, 31, True)):
        calls.clear()
        esearch.total = total
        fp.query_pubmed("q", max_results)
        assert (fp._OLD_ERA_MAXDATE in calls) is expect, (max_results, total)


def test_default_is_the_thresholds_setting():
    assert fp.DEFAULT_MAX_RESULTS == paging.settings()["max_results"] == 30


# ── title/abstract triage ─────────────────────────────────────────────────────

def test_triage_caches_in_its_own_file_and_reuses_unchanged_entries(tmp_path, monkeypatch):
    from pharmacolib.pk import screen
    pdir = tmp_path / "papers"
    pdir.mkdir()
    monkeypatch.setattr(screen, "papers_dir", lambda drug: pdir)
    calls = []

    class B:
        def complete(self, system, user):
            calls.append(user)
            return "poppk: 7\npd: 2\npgx: 0\nreason: a popPK model"

    monkeypatch.setattr(screen, "make_backend", lambda *a, **k: B())
    arts = [{"pmid": "1", "title": "T", "abstract": "A"},
            {"pmid": "2", "title": "", "abstract": ""}]
    out = screen.triage_abstracts("x", arts, backend="einfracz", model="m")
    assert out["1"]["score"] == 7 and out["2"]["gate"] == "no_text" and len(calls) == 1
    assert not (pdir / screen.RELEVANCE_FILE).exists()   # download's skip list untouched
    screen.triage_abstracts("x", arts, backend="einfracz", model="m")
    assert len(calls) == 1                                 # unchanged text + model: reused
    screen.triage_abstracts("x", [{"pmid": "1", "title": "T", "abstract": "A2"}],
                            backend="einfracz", model="m")
    assert len(calls) == 2                                 # abstract changed: re-scored


# ── reformulation when PubMed is exhausted ────────────────────────────────────

def test_add_query_adds_a_label_and_returns_only_new_articles(tmp_path, monkeypatch):
    d = _drug(tmp_path, [_q("population_pk", 12, 0, 12)])
    monkeypatch.setattr(fp, "query_pubmed", lambda q, n: (_arts(10, 20), 40))
    new = fp.add_query(d, "fallback_custom", "x[tiab]")
    assert [a["pmid"] for a in new] == [str(i) for i in range(12, 20)]
    rec = yaml.safe_load((d / "papers" / "pubmed_results.yaml").read_text())
    q = rec["queries"][-1]
    assert (q["type"], q["depth"], q["total_in_pubmed"]) == ("fallback_custom", 30, 40)
    assert paging.assess(d, CFG).queries[-1].qtype == "fallback_custom"   # pageable


def _page_env(monkeypatch, tmp_path, first, second=None):
    from pharmacolib.pk import scholar_agent as sa
    d = _drug(tmp_path, [_q("population_pk", 12, 0, 12)])
    calls = []
    results = iter([first] + ([second] if second else []))
    monkeypatch.setattr(paging, "ensure_relevant", lambda *a, **k: next(results))
    monkeypatch.setattr(sa, "_reformulated_query",
                        lambda *a, **k: calls.append("reformulate") or "new query")
    monkeypatch.setattr(fp, "add_query",
                        lambda *a, **k: calls.append(("add", a[1], a[2])) or _arts(50, 53))
    import pharmacolib.literature.download as dl
    monkeypatch.setattr(dl, "download", lambda **k: calls.append("download"))
    return sa, d, calls


def test_exhausted_and_short_reformulates_once_then_downloads(tmp_path, monkeypatch):
    first = {"stop": "exhausted", "reformulated": False, "relevant_before": 3,
             "relevant_after": 3, "min_relevant": 15, "pages": 0, "new_articles": 0}
    second = {"stop": "low_yield", "relevant_after": 6, "pages": 1, "new_articles": 30}
    sa, d, calls = _page_env(monkeypatch, tmp_path, first, second)
    res = sa.page_if_few_relevant("testdrug", d / "papers")
    assert calls == ["reformulate", ("add", "fallback_custom", "new query"), "download"]
    assert (res["relevant_before"], res["relevant_after"], res["new_articles"]) == (3, 6, 33)


def test_no_second_reformulation(tmp_path, monkeypatch):
    first = {"stop": "exhausted", "reformulated": True, "relevant_after": 3,
             "min_relevant": 15, "new_articles": 0}
    sa, d, calls = _page_env(monkeypatch, tmp_path, first)
    sa.page_if_few_relevant("testdrug", d / "papers")
    assert calls == []
