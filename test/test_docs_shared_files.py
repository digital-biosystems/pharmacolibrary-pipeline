"""Concurrent docs builds must not tear _sidebar.md or drop .index.json entries (on
2026-11-07 four engineer slots refreshing pages at once left the sidebar as one sidebar
followed by the tail of a longer one)."""
from multiprocessing import get_context
from pathlib import Path

from pharmacolib.docs import build as B
from pharmacolib.docs.nav import _MARK_END, _MARK_START, _splice_marker


def test_splice_heals_a_torn_sidebar(tmp_path):
    sb = tmp_path / "_sidebar.md"
    sb.write_text(f"head\n{_MARK_START}\nnew\n{_MARK_END}\n  - stray tail\n{_MARK_END}\n",
                  encoding="utf-8")
    out = _splice_marker(sb, "body")
    assert out == f"head\n{_MARK_START}\nbody\n{_MARK_END}\n"


def test_write_is_atomic_and_leaves_no_temp_file(tmp_path):
    p = tmp_path / "a.md"
    w, s = [], []
    B._write(p, "x" * 100, force=False, written=w, skipped=s)
    B._write(p, "x" * 100, force=False, written=w, skipped=s)
    assert p.read_text() == "x" * 100 and len(w) == 1 and len(s) == 1
    assert [f.name for f in tmp_path.iterdir()] == ["a.md"]


def _merge(args):
    docs_dir, i = args
    for k in range(5):
        B.merge_entries(Path(docs_dir), {f"drug_d{i}_{k}": {"slug": f"d{i}_{k}", "name": f"d{i}_{k}",
                                                             "atc_codes": [], "counts": {"pk": 1}}})


def test_parallel_merges_keep_every_entry(tmp_path):
    with get_context("fork").Pool(4) as pool:
        pool.map(_merge, [(str(tmp_path), i) for i in range(4)])
    entries = B.read_index_store(tmp_path)
    assert len(entries) == 20
    text = (tmp_path / "_sidebar.md").read_text(encoding="utf-8")
    assert text.count(_MARK_START) == 1 and text.count(_MARK_END) == 1
