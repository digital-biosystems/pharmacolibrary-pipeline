"""An empty PD v3 reading of a paper the PD relevance screen found extractable is read once
more with the screen's finding (dacarbazine Tabandeh_2025, 2026-11-03)."""
import yaml

from pharmacolib.pk import scholarpd_v3 as m


def _setup(tmp_path, monkeypatch, verdict="relevant", extractability=8):
    pdir = tmp_path / "drug_x" / "papers"
    pdir.mkdir(parents=True)
    (pdir / "_pd_relevance.yaml").write_text(yaml.safe_dump({"P_2025": {
        "verdict": verdict, "extractability": extractability, "relevance": 6,
        "reason": "reports dose-response curves and specific IC50 values"}}))
    monkeypatch.setattr(m.paths, "find_drug_dir", lambda name: tmp_path / "drug_x")
    monkeypatch.setattr(m, "user_prompt", lambda drug, manifest, text: "PAPER")
    calls = []

    def call_model(backend, system, user, schema):
        calls.append(user)
        pd = [{"response": "cell viability"}] if "NOTE:" in user else []
        return {"PD": pd, "paper_class": "exposure_response", "species": "in vitro"}, "", \
            {"calls": 1, "in": 10, "out": 3}
    monkeypatch.setattr(m.naive, "call_model", call_model)
    return pdir, calls


def _read(pdir, cache):
    return m._read("x", "P_2025", "text", {"source": "tei"}, {}, backend="b", model="m",
                   url="", slot="primary", raw_cache=cache, pdir_out=pdir, force=False,
                   backends={"b:m": object()})


def test_empty_reading_of_an_extractable_paper_is_read_again(tmp_path, monkeypatch):
    pdir, calls = _setup(tmp_path, monkeypatch)
    cache = {}
    out = _read(pdir, cache)
    assert len(calls) == 2 and out["PD"] == [{"response": "cell viability"}]
    assert cache["P_2025"]["second_reading"] is True and cache["P_2025"]["tokens"]["calls"] == 2
    assert _read(pdir, cache) == out and len(calls) == 2      # cached under the first hash


def test_no_second_reading_when_the_screen_found_nothing_extractable(tmp_path, monkeypatch):
    pdir, calls = _setup(tmp_path, monkeypatch, extractability=2)
    assert _read(pdir, {})["PD"] == [] and len(calls) == 1


def test_a_cached_empty_reading_gets_one_second_reading_on_request(tmp_path, monkeypatch):
    pdir, calls = _setup(tmp_path, monkeypatch)
    h0 = m.hashlib.sha1((m.SYSTEM_PROMPT + "PAPER" + "b:m").encode("utf-8")).hexdigest()[:16]
    untouched = {"P_2025": {"hash": h0, "model": "b:m", "answer": {"PD": []}}}
    monkeypatch.delenv("PK_PDV3_RETRY_EMPTY", raising=False)
    assert _read(pdir, untouched) == {"PD": []} and not calls
    monkeypatch.setenv("PK_PDV3_RETRY_EMPTY", "1")
    h = m.hashlib.sha1((m.SYSTEM_PROMPT + "PAPER" + "b:m").encode("utf-8")).hexdigest()[:16]
    cache = {"P_2025": {"hash": h, "model": "b:m", "answer": {"PD": []},
                        "tokens": {"calls": 1}, "source": "tei"}}
    out = _read(pdir, cache)
    assert len(calls) == 1 and "NOTE:" in calls[0] and out["PD"]
    assert cache["P_2025"]["second_tried"] is True and cache["P_2025"]["source"] == "tei"
    _read(pdir, cache)
    assert len(calls) == 1
