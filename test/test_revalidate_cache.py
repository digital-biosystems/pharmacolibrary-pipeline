"""Versioned cache revalidation can be audited without changing caches."""
import yaml

from pharmacolib.pk import revalidate_cache as rc, scholarv2


def test_cache_state_reports_stale_rule_stamps_and_screened_orphans(tmp_path):
    pdir = tmp_path / "papers"
    pdir.mkdir()
    (pdir / scholarv2.INTERPRET_FILE).write_text(yaml.safe_dump({"Live_2020": {}}))
    (pdir / scholarv2.SCREEN_FILE).write_text(yaml.safe_dump({"Live_2020": {}, "Gone_2010": {}}))
    (pdir / scholarv2.VALIDATE_FILE).write_text(yaml.safe_dump({
        "Live_2020": {scholarv2._RULES_KEY: scholarv2.VALIDATE_RULES_VERSION - 1},
        "Gone_2010": {scholarv2._RULES_KEY: scholarv2.VALIDATE_RULES_VERSION - 1},
    }))

    assert rc.cache_state(tmp_path) == {
        "interpreted": 1, "stale": 1, "orphans": 1,
        "current_version": scholarv2.VALIDATE_RULES_VERSION,
    }


def test_cache_revalidator_is_read_only_in_dry_run_and_calls_cached_validator(tmp_path, monkeypatch):
    drug_dir = tmp_path / "drug_testdrug"
    pdir = drug_dir / "papers"
    pdir.mkdir(parents=True)
    (pdir / scholarv2.INTERPRET_FILE).write_text(yaml.safe_dump({"Test_2020": {}}))
    monkeypatch.setattr(rc.paths, "resolve_source_dirs", lambda _source, drug=None: [drug_dir])
    called = []
    monkeypatch.setattr(rc.scholarv2, "revalidate_cached", lambda name: called.append(name) or {})

    preview = rc.revalidate("dg-C05B", dry_run=True)
    assert preview[0]["action"] == "would_revalidate"
    assert called == []
    result = rc.revalidate("dg-C05B")
    assert result[0]["action"] == "revalidated"
    assert called == ["testdrug"]
