"""The sharded ledger and curator queue: one small page per unit, every page at or under
the shard budget, every '#/' route a shard emits resolvable in form.

ledger.md grew to 14 MB and review.md to 766 KB — docsify fetched and parsed them whole and
froze the tab — so the pages are now shards (ledger/README.md + one page per panel, run
group and the retrieval queue; review/README.md + one page per reason, chunked). These
tests pin the split: the file names the sidebar, the overview index and the index.html
redirect all agree with.
"""
import pytest

from pharmacolib.docs import build_set, ledger


@pytest.fixture
def blob(monkeypatch, tmp_path):
    # _tiles/_corpus reach into the KB for coverage numbers; the shape of the tiles is
    # test_ledger_atc_tile.py's business. Here only the sharding is under test.
    monkeypatch.setattr(ledger.rx, "coverage_stats",
                        lambda d: {"by_domain": {"poppk": 0, "pd": 0, "pgx": 0}})
    monkeypatch.setattr(ledger.rx, "wanted_estimate",
                        lambda d: {"wanted": 0, "pct_hit": None})
    monkeypatch.setattr(ledger, "_species", lambda: {})
    monkeypatch.setattr(ledger, "_corpus", lambda rows, docs_dir=None: "")
    monkeypatch.setattr(ledger.paths, "DRUGS_ATC", str(tmp_path))
    monkeypatch.setattr(ledger.paths, "DRUGS_NON_ATC", str(tmp_path))
    total = {"drug": "TOTAL", "papers": 5, "poppk_extracted": 2, "poppk_rejected": 1,
             "poppk_other": 0, "pd_extracted": 0, "pd_rejected": 0, "pd_other": 0,
             "pgx_extracted": 0, "pgx_rejected": 0, "pgx_other": 0}
    rows = [
        {"drug": "metformin", "panel": "ddd", "papers": 5, "poppk_extracted": 2},
        dict(total, panel="ddd"),
        {"drug": "glibenclamide", "panel": "dg-A10B-1"},
        {"drug": "TOTAL", "panel": "dg-A10B-1", "papers": 3},
    ]
    runs = {"dg-A10B-1": {"status": "finished", "elapsed_h": 1.2, "attempts": 1}}
    wanted = [{"slug": "x", "drug": "X", "stem": "xstem", "domain": "poppk",
               "authors": None, "title": "T", "journal": "J", "year": 2026,
               "relevance_score": 3, "reason": "full text was never obtained"}]
    return {"kb_mtime": 0, "rows": rows, "runs": runs, "wanted": wanted}


def test_ledger_pages_one_per_unit_and_budgeted(blob, monkeypatch, tmp_path):
    monkeypatch.setattr(ledger, "collect", lambda docs_dir, refresh=False: blob)
    pages = ledger.ledger_pages(tmp_path, benchmark_root=str(tmp_path / "bench"))
    assert set(pages) == {"ledger/README.md", "ledger/p-ddd.md", "ledger/benchmarks.md",
                          "ledger/dg-A10B-1.md", "ledger/wanted.md"}
    for name, page in pages.items():
        assert len(page.encode("utf-8")) <= ledger._SHARD_MAX_BYTES, name

    ix = pages["ledger/README.md"]
    assert "| [**ddd**](/ledger/p-ddd)" in ix                     # panels index
    assert "| [dg-A10B-1](/ledger/dg-A10B-1)" in ix               # run-group index
    assert '\n| [dg-A10B-1](/ledger/dg-A10B-1) |' in ix    # each index row its own line
    assert "](/ledger/wanted)" in ix                              # retrieval-queue link
    for name in ("ledger/p-ddd.md", "ledger/dg-A10B-1.md", "ledger/wanted.md"):
        assert pages[name].startswith('<div class="pklg">'), name   # scoped presentation
        assert 'href="#/ledger/"' in pages[name]                   # every shard links back
    assert "<details open>" in pages["ledger/dg-A10B-1.md"]


def test_wanted_queue_chunks(monkeypatch, tmp_path):
    blob = {"kb_mtime": 0, "rows": [], "runs": {}, "wanted": [
        {"slug": f"s{i}", "drug": f"S{i}", "stem": f"r{i}", "domain": "poppk",
         "authors": None, "title": "T", "journal": "J", "year": 2026,
         "relevance_score": 3, "reason": "r"} for i in range(3)]}
    monkeypatch.setattr(ledger, "collect", lambda docs_dir, refresh=False: blob)
    monkeypatch.setattr(ledger, "_WANTED_MAX_ROWS", 2)
    monkeypatch.setattr(ledger.rx, "coverage_stats",
                        lambda d: {"by_domain": {"poppk": 0, "pd": 0, "pgx": 0}})
    monkeypatch.setattr(ledger.rx, "wanted_estimate", lambda d: {"wanted": 0})
    monkeypatch.setattr(ledger, "_corpus", lambda rows, docs_dir=None: "")
    pages = ledger.ledger_pages(tmp_path, benchmark_root=str(tmp_path / "bench"))
    assert set(pages) == {"ledger/README.md", "ledger/benchmarks.md", "ledger/wanted.md",
                          "ledger/wanted-2.md"}
    assert "rows 1–2 of 3" in pages["ledger/wanted.md"]
    assert 'href="#/ledger/wanted-2"' in pages["ledger/wanted.md"]   # raw-HTML continuation
    assert "Continued on" in pages["ledger/wanted.md"]
    assert "rows 3–3 of 3" in pages["ledger/wanted-2.md"]


def test_ledger_shard_name_is_url_safe():
    assert ledger._shard_name("dg-A10B-1") == "dg-A10B-1"
    assert ledger._shard_name("a b/c") == "a_b_c"


def test_ledger_over_budget_shard_raises(blob, monkeypatch, tmp_path):
    monkeypatch.setattr(ledger, "collect", lambda docs_dir, refresh=False: blob)
    monkeypatch.setattr(ledger, "_SHARD_MAX_BYTES", 10)
    with pytest.raises(RuntimeError):
        ledger.ledger_pages(tmp_path, benchmark_root=str(tmp_path / "bench"))


def test_review_pages_one_per_reason_with_root_hash_links():
    entries = {
        "metformin": {"name": "Metformin", "dir": "drug_metformin", "details": [
            {"xc": "disputed", "label": "popPK 2-par", "model_id": "rec1"}]},
        "naive": {"name": "Naive", "dir": "drug_naive", "details": [
            {"stale": True, "label": "b", "model_id": "rec2"}]},
    }
    pages = build_set.review_pages(entries)
    assert set(pages) == {"review/README.md", "review/disputed.md", "review/stale.md",
                          "review.md"}
    # the old relative links pointed at review/drugs/… once the page moved to a subroute;
    # rows must use the root-hash form the ledger and the ATC class pages use
    assert "/drugs/drug_metformin/" in pages["review/disputed.md"]
    assert "/drugs/drug_metformin/rec1.md" in pages["review/disputed.md"]
    assert "| Disputed by a second reader | 1 | [disputed](/review/disputed) |" \
        in pages["review/README.md"]


def test_review_pages_chunk_big_reasons(monkeypatch):
    entries = {f"d{i}": {"name": f"D{i}", "dir": f"drug_d{i}", "details": [
        {"xc": "disputed", "label": f"r{i}", "model_id": f"rec{i}"}]}
               for i in range(3)}
    monkeypatch.setattr(build_set, "_REVIEW_MAX_ROWS", 2)
    pages = build_set.review_pages(entries)
    assert set(pages) >= {"review/disputed-1.md", "review/disputed-2.md", "review.md"}
    assert "rows 1–2 of 3" in pages["review/disputed-1.md"]
    assert 'Continued on <a href="#/review/disputed-2">disputed-2</a>' \
        in pages["review/disputed-1.md"]                     # raw-HTML continuation
    assert "rows 3–3 of 3" in pages["review/disputed-2.md"]
    assert "| Disputed by a second reader | 3 | [1](/review/disputed-1), " \
        "[2](/review/disputed-2) |" in pages["review/README.md"]
