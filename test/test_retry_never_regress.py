"""The zero-extraction retry may only replace the first pass when it is strictly better.

The retry re-runs transcribe with force=True — it overwrites the paper's transcript and then
the interpret record. A retry that reads the table worse than the first pass used to take the
caches with it, with no way back: dg-N06A logged 'post-retry retry_primary (0 primary param(s)
now)'. The retry is deterministic (temperature 0), so an equal result is the same answer paid
for twice; only a better one wins, and a failed retry marks the stem exhausted so no later run
pays for the same re-read.
"""
import yaml
import pytest

from pharmacolib.pk import scholarv2 as v2


def _rec(n_params, status="extracted"):
    return {"status": status, "parameters":
            [{"label_verbatim": f"P{i}", "value": float(i), "compound": "x"} for i in range(n_params)]}


@pytest.mark.parametrize("prev,cand,better", [
    (_rec(0), _rec(1), True),                      # found something where there was nothing
    (_rec(1), _rec(0), False),                     # lost the one it had
    (_rec(1), _rec(1), False),                     # same answer, paid for twice
    (_rec(1, "rejected"), _rec(1, "extracted"), True),   # same values, better status
    (None, _rec(1), True),
])
def test_only_a_strictly_better_candidate_wins(prev, cand, better):
    assert v2._retry_improves(prev, cand) is better


@pytest.fixture
def papers(tmp_path, monkeypatch):
    pdir = tmp_path / "papers"
    pdir.mkdir()
    monkeypatch.setattr(v2, "papers_dir", lambda *_a, **_k: pdir)
    (pdir / v2.LOCATE_FILE).write_text(yaml.safe_dump({"Mc_2024": {"final_model_source": {}}}),
                                       encoding="utf-8")
    (pdir / v2.TRANSCRIBE_FILE).write_text(
        yaml.safe_dump({"Mc_2024": {"records": [{"label_verbatim": "CL/F", "value": 21.0}]}}),
        encoding="utf-8")
    return pdir


def _xres():
    return {"Mc_2024": {"cross_check": {"status_effect": "retry_primary"}}}


def test_a_worse_retry_restores_the_transcript_and_marks_exhausted(papers, monkeypatch):
    monkeypatch.setattr(v2, "transcribe", lambda *a, **k: _overwrite(papers))
    monkeypatch.setattr(v2, "interpret", lambda *a, **k: {"Mc_2024": _rec(0)})   # found nothing
    monkeypatch.setattr(v2, "validate", lambda *a, **k: {})

    interpreted, validated, xres = {"Mc_2024": _rec(1)}, {}, _xres()
    v2._retry_zero_extractions("ibuprofen", interpreted, validated, xres)

    assert len(interpreted["Mc_2024"]["parameters"]) == 1        # the first pass is kept
    tr = yaml.safe_load((papers / v2.TRANSCRIBE_FILE).read_text(encoding="utf-8"))
    assert tr["Mc_2024"]["records"][0]["value"] == 21.0          # and so is its transcript
    cc = xres["Mc_2024"]["cross_check"]
    assert cc["retry_exhausted"] is True and cc["retried_zero"] is True
    assert cc["status_effect"] == "retry_primary"                # the verdict is not rewritten


def test_a_better_retry_is_taken(papers, monkeypatch):
    monkeypatch.setattr(v2, "transcribe", lambda *a, **k: _overwrite(papers))
    monkeypatch.setattr(v2, "interpret", lambda *a, **k: {"Mc_2024": _rec(3)})
    monkeypatch.setattr(v2, "validate", lambda *a, **k: {"Mc_2024": {"status": "extracted"}})

    interpreted, validated, xres = {"Mc_2024": _rec(0)}, {}, _xres()
    v2._retry_zero_extractions("ibuprofen", interpreted, validated, xres)

    assert len(interpreted["Mc_2024"]["parameters"]) == 3
    assert validated["Mc_2024"]["status"] == "extracted"
    assert not (xres["Mc_2024"]["cross_check"] or {}).get("retry_exhausted")


def test_an_exhausted_stem_is_not_retried_again(papers, monkeypatch):
    calls = []
    monkeypatch.setattr(v2, "transcribe", lambda *a, **k: calls.append(1) or {})
    xres = {"Mc_2024": {"cross_check": {"status_effect": "retry_primary",
                                        "retried_zero": True, "retry_exhausted": True}}}
    assert v2._retry_zero_extractions("ibuprofen", {"Mc_2024": _rec(1)}, {}, xres) == []
    assert calls == []


def _overwrite(pdir):
    """What the real transcribe(force=True) does to the cache before interpret sees it."""
    (pdir / v2.TRANSCRIBE_FILE).write_text(
        yaml.safe_dump({"Mc_2024": {"records": []}}), encoding="utf-8")
    return {"Mc_2024": {"records": []}}
