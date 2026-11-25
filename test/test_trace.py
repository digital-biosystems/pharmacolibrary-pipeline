"""Per-run stage trace: what a run spent its time on, per drug and per stage.

Inspired by the agent-improvements branch's LangGraph --trace renderer. Master has no graph,
but scholar_agent._timed already wraps every phase — the information existed and was thrown
away at the end of each drug.
"""
import json

import pytest

from pharmacolib.pk import trace


@pytest.fixture
def traced(tmp_path):
    trace.configure("dg-TEST", out_dir=tmp_path)
    trace.drug("ibuprofen")
    trace.record("screen", 12.5)
    trace.record("poppk", 30.0)
    trace.drug("metformin")
    trace.record("screen", 5.0)
    trace.record("pd", 340.25, failed=True)
    return tmp_path


def test_events_are_appended_as_they_finish(traced):
    """A killed run must still leave everything that happened before the kill."""
    lines = (traced / "dg-TEST.jsonl").read_text(encoding="utf-8").strip().splitlines()
    assert len(lines) == 4
    first = json.loads(lines[0])
    assert first["drug"] == "ibuprofen" and first["stage"] == "screen" and first["seconds"] == 12.5


def test_totals_roll_up_per_stage_and_per_drug(traced):
    s = trace.summarise(trace.load("dg-TEST", out_dir=traced))
    assert s["by_stage"]["screen"] == {"seconds": 17.5, "n": 2}
    assert s["by_drug"]["metformin"]["seconds"] == 345.25
    assert list(s["by_stage"])[0] == "pd"          # slowest stage first
    assert s["slowest"][0]["stage"] == "pd"


def test_a_failed_stage_is_recorded_not_dropped(traced):
    events = trace.load("dg-TEST", out_dir=traced)
    assert [e for e in events if e.get("failed")][0]["stage"] == "pd"


def test_the_context_manager_records_even_when_the_block_raises(tmp_path):
    trace.configure("dg-RAISE", out_dir=tmp_path)
    with pytest.raises(ValueError):
        with trace.stage("interpret", drug="x"):
            raise ValueError("boom")
    events = trace.load("dg-RAISE", out_dir=tmp_path)
    assert events and events[0]["stage"] == "interpret" and events[0]["failed"] is True


def test_the_report_is_byte_identical_for_the_same_events(traced):
    a = trace.write_report("dg-TEST", out_dir=traced).read_text(encoding="utf-8")
    b = trace.write_report("dg-TEST", out_dir=traced).read_text(encoding="utf-8")
    assert a == b
    assert "<svg" in a and "dg-TEST" in a          # self-contained: no chart library, no fetch
    assert "http://" not in a and "https://" not in a


def test_a_half_written_last_line_does_not_break_the_reader(traced):
    with open(traced / "dg-TEST.jsonl", "a", encoding="utf-8") as f:
        f.write('{"stage": "killed mid-wr')          # what a SIGKILL leaves behind
    assert len(trace.load("dg-TEST", out_dir=traced)) == 4


def test_recording_without_a_label_is_a_no_op(tmp_path):
    trace.configure(None, out_dir=tmp_path)
    trace.record("screen", 1.0)
    assert list(tmp_path.glob("*.jsonl")) == []


def test_recording_can_be_switched_off(tmp_path, monkeypatch):
    monkeypatch.setenv("PK_TRACE", "0")
    trace.configure("dg-OFF", out_dir=tmp_path)
    trace.record("screen", 1.0)
    assert list(tmp_path.glob("*.jsonl")) == []


def test_an_unwritable_trace_never_fails_the_run(traced, monkeypatch):
    def _boom(*a, **k):
        raise OSError("read-only file system")
    monkeypatch.setattr("builtins.open", _boom)
    trace.record("screen", 1.0)                     # must not raise
