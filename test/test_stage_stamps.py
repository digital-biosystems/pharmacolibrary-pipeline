"""pk.stage_stamps: a set runner skips a drug whose stage finished at or after the cut-off."""
from datetime import datetime, timedelta, timezone

from pharmacolib.pk import stage_stamps as ss


def test_mark_then_done_since(tmp_path):
    d = tmp_path / "drug_x"
    d.mkdir()
    t = datetime(2026, 10, 22, 12, 0, tzinfo=timezone.utc)
    ss.mark(d, "scholar", at=t, git="abc1234", model="m")
    assert ss.finished_at(d, "scholar") == t
    assert ss.done_since(d, "scholar", t)                       # at the cut-off counts
    assert ss.done_since(d, "scholar", t - timedelta(hours=1))
    assert not ss.done_since(d, "scholar", t + timedelta(seconds=1))
    assert not ss.done_since(d, "engineer", t - timedelta(days=1))  # no stamp, never skipped
    assert not ss.done_since(d, "scholar", None)                # no cut-off, never skipped
    ss.mark(d, "engineer", at=t)
    assert set(ss.load(d)) == {"scholar", "engineer"} and ss.load(d)["scholar"]["git"] == "abc1234"


def test_parse_when_local_and_zoned(monkeypatch):
    assert ss.parse_when("2026-10-22T12:00+00:00") == datetime(2026, 10, 22, 12, tzinfo=timezone.utc)
    assert ss.parse_when("2026-10-22T14:00").tzinfo is not None   # naive → local zone
    assert ss.parse_when("") is None
    monkeypatch.setenv(ss.ENV, "2026-10-22")
    assert ss.since_from(None) == ss.parse_when("2026-10-22")
    assert ss.since_from("2026-10-23") == ss.parse_when("2026-10-23")


def test_unreadable_stamp_is_no_stamp(tmp_path):
    d = tmp_path / "drug_y"
    d.mkdir()
    (d / ss.STAMP_FILE).write_text("scholar: [unclosed", encoding="utf-8")
    assert ss.finished_at(d, "scholar") is None


def test_engineer_set_skips_stamped_and_stamps_finished(tmp_path, monkeypatch):
    from pharmacolib import paths
    from pharmacolib.pk import engineer_agent_set as eas
    a, b = tmp_path / "drug_a", tmp_path / "drug_b"
    for d in (a, b):
        d.mkdir()
    cut = datetime(2026, 10, 22, 12, tzinfo=timezone.utc)
    ss.mark(a, "engineer", at=cut + timedelta(hours=2))           # done with the new code
    ss.mark(b, "engineer", at=cut - timedelta(days=3))            # done before the fix
    monkeypatch.setattr(paths, "resolve_source_dirs", lambda *a_, **k: [a, b])
    monkeypatch.setattr(paths, "find_drug_dir", lambda n: tmp_path / f"drug_{n}")
    monkeypatch.setattr(paths, "find_drug_dir_fuzzy", lambda n: tmp_path / f"drug_{n}")
    ran = []
    monkeypatch.setattr(eas, "engineer_agent_create", lambda name, **k: ran.append(name) or {"m": 1})
    stats = eas.engineer_agent_set("x", only_with_records=False, skip_done_since=cut.isoformat())
    assert ran == ["b"] and stats["skipped_done"] == 1
    assert ss.finished_at(b, "engineer") > cut - timedelta(days=1)   # re-stamped now


LOG = """===== 2026-10-22 10:55:02  pwd=/repo =====
[2026-10-22 10:55:02] === [1/3] scholar_agent a ===
[2026-10-22 10:58:25] SIGTERM — run record for dbs closed as interrupted (on a)
===== 2026-10-22 10:59:23  pwd=/repo =====
[2026-10-22 10:59:23] === [1/3] scholar_agent a ===
Finished in 0.00h — drugs=1  pdfs=8  tables=24  charts=0  errors=0
[2026-10-22 11:38:49]   done a
[2026-10-22 11:38:49] === [2/3] scholar_agent b ===
[2026-10-22 11:40:00]   [ERROR] b: boom
[2026-10-22 11:40:01] === [3/3] c — combination product (atc: x, y); reading for interactions only
[2026-10-22 12:00:00] Finished in 1.00h — with_params=1  no_params=0  errors=1  total=3
=== [1/2] engineer_agent a ===
=== [2/2] engineer_agent b ===
  [ERROR] b: no params
Finished in 0.10h — with_models=1  no_params=0  errors=1  total=2
=== [1/2] reviewer_agent a ===
[2026-10-22 12:30:00] [reviewer_agent] a::x: needs_review
=== [2/2] reviewer_agent b ===
"""


def test_parse_log_keeps_only_finished_drugs(tmp_path):
    f = tmp_path / "run.log"
    f.write_text(LOG, encoding="utf-8")
    got = ss.parse_log(f)
    t = lambda s: ss.parse_when(s)
    assert got["scholar"] == {"a": t("2026-10-22T11:38:49")}     # b failed, c a combination
    assert got["engineer"] == {"a": t("2026-10-22T12:00:00")}    # b errored
    assert got["reviewer"] == {"a": t("2026-10-22T12:30:00")}    # b still open at end of log
