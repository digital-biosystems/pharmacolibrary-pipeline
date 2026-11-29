"""ledger.cached_drug_rows: rows cached per drug, rebuilt only for drugs whose folders moved."""
import json
import os

from pharmacolib.docs import ledger


def _setup(tmp_path, monkeypatch, names):
    kb = tmp_path / "kb"
    for n in names:
        (kb / f"drug_{n}" / "papers").mkdir(parents=True)
    calls = []
    monkeypatch.setattr(ledger.rx, "_drug_dir",
                        lambda n: (kb / f"drug_{n}") if (kb / f"drug_{n}").is_dir() else None)

    def row(n):
        calls.append(n)
        return {"drug": n, "n": len(calls)}
    monkeypatch.setattr(ledger.rx, "drug_row", row)
    docs = tmp_path / "docs"
    docs.mkdir()
    return kb, docs, calls


def _touch_dir(p, t):
    os.utime(p, (t, t))


def test_only_moved_drug_is_rebuilt(tmp_path, monkeypatch):
    kb, docs, calls = _setup(tmp_path, monkeypatch, ["a", "b", "c"])
    rows, built = ledger.cached_drug_rows(["a", "b", "c"], docs)
    assert built == 3 and sorted(calls) == ["a", "b", "c"]

    calls.clear()
    rows, built = ledger.cached_drug_rows(["a", "b", "c"], docs)
    assert built == 0 and calls == [] and rows["b"]["drug"] == "b"

    (kb / "drug_b" / "papers" / "_validatev2.yaml").write_text("x")   # papers/ moves
    _touch_dir(kb / "drug_b" / "papers", 4_000_000_000)
    rows, built = ledger.cached_drug_rows(["a", "b", "c"], docs)
    assert built == 1 and calls == ["b"]


def test_force_and_rebuild_set(tmp_path, monkeypatch):
    _, docs, calls = _setup(tmp_path, monkeypatch, ["a", "b"])
    ledger.cached_drug_rows(["a", "b"], docs)
    calls.clear()
    _, built = ledger.cached_drug_rows(["a", "b"], docs, rebuild={"a"})
    assert built == 1 and calls == ["a"]
    calls.clear()
    _, built = ledger.cached_drug_rows(["a", "b"], docs, force=True)
    assert built == 2


def test_unresolved_drug_and_failing_row(tmp_path, monkeypatch):
    _, docs, calls = _setup(tmp_path, monkeypatch, ["a"])
    monkeypatch.setattr(ledger.rx, "drug_row",
                        lambda n: (_ for _ in ()).throw(RuntimeError("boom")))
    rows, built = ledger.cached_drug_rows(["a", "ghost"], docs)
    assert rows == {"a": None, "ghost": None} and built == 2


def test_legacy_single_key_cache_is_adopted(tmp_path, monkeypatch):
    kb, docs, calls = _setup(tmp_path, monkeypatch, ["a", "b"])
    _touch_dir(kb / "drug_a" / "papers", 1000)
    _touch_dir(kb / "drug_b" / "papers", 3000)          # moved after the legacy cache
    legacy = docs / ".atc_rows.json"
    legacy.write_text(json.dumps({"kb_mtime": 2000, "rows": {"a": {"drug": "a", "old": 1},
                                                             "b": {"drug": "b", "old": 1}}}))
    rows, built = ledger.cached_drug_rows(["a", "b"], docs, legacy=legacy)
    assert rows["a"] == {"drug": "a", "old": 1}          # adopted
    assert calls == ["b"] and built == 1                  # b rebuilt
    calls.clear()
    _, built = ledger.cached_drug_rows(["a", "b"], docs, legacy=legacy)
    assert built == 0 and calls == []
