"""literature.license: a recheck asks each paper once, resumes, logs changes, and a failed request
never replaces what a paper's metadata already says. No network."""
from __future__ import annotations

from types import SimpleNamespace

import yaml

from pharmacolib.literature import license as lic

CC = {"license": "cc-by", "oa_status": "gold", "license_source": "unpaywall"}
SHUT = {"license": "none", "oa_status": "closed", "license_source": "europepmc"}


def _paper(root, drug, stem, **meta):
    papers = root / drug / "papers"
    papers.mkdir(parents=True, exist_ok=True)
    path = papers / f"{stem}_metadata.yaml"
    path.write_text(yaml.dump(meta))
    return path


def _quiet_epmc(monkeypatch):
    monkeypatch.setattr(lic, "epmc_prefetch", lambda articles: 0)


def test_a_failed_unpaywall_request_with_no_licence_from_europe_pmc_says_nothing(monkeypatch):
    monkeypatch.setattr(lic, "_get", lambda *a, **k: None)
    monkeypatch.setattr(lic, "lookup_europepmc", lambda pmid, doi: SHUT)
    assert lic.lookup("10.1/x", "1") is None


def test_a_transient_status_is_unanswered_and_a_404_is_an_answer(monkeypatch):
    monkeypatch.setattr(lic, "lookup_europepmc", lambda pmid, doi: SHUT)
    monkeypatch.setattr(lic, "_get", lambda *a, **k: SimpleNamespace(status_code=429, ok=False))
    assert lic.lookup("10.1/x", "1") is None
    monkeypatch.setattr(lic, "_get", lambda *a, **k: SimpleNamespace(status_code=404, ok=False))
    assert lic.lookup("10.1/x", "1") == SHUT


def test_a_failed_unpaywall_request_still_takes_a_licence_from_europe_pmc(monkeypatch):
    found = {"license": "cc-by", "oa_status": "gold", "license_source": "europepmc"}
    monkeypatch.setattr(lic, "_get", lambda *a, **k: None)
    monkeypatch.setattr(lic, "lookup_europepmc", lambda pmid, doi: found)
    assert lic.lookup("10.1/x", "1") == found


def test_a_failed_lookup_leaves_the_file_alone_and_a_rerun_tries_again(tmp_path, monkeypatch):
    _quiet_epmc(monkeypatch)
    path = _paper(tmp_path, "drug_a", "A_2000", doi="10.1/a", license="cc-by", oa_status="gold",
                  license_checked="2026-09-01")
    before = path.read_text()
    monkeypatch.setattr(lic, "lookup", lambda doi, pmid: None)
    assert lic.process_dir(tmp_path / "drug_a", since="2026-11-07")["failed"] == 1
    assert path.read_text() == before
    monkeypatch.setattr(lic, "lookup", lambda doi, pmid: CC)
    assert lic.process_dir(tmp_path / "drug_a", since="2026-11-07")["looked_up"] == 1


def test_a_paper_in_two_drugs_is_asked_once_and_memo_survives_a_restart(tmp_path, monkeypatch):
    _quiet_epmc(monkeypatch)
    first = _paper(tmp_path, "drug_a", "A_2000", doi="10.1/A")
    second = _paper(tmp_path, "drug_b", "A_2000", doi="10.1/a")
    third = _paper(tmp_path, "drug_c", "A_2000", doi="10.1/a")
    calls = []
    monkeypatch.setattr(lic, "lookup", lambda doi, pmid: calls.append(doi) or CC)
    memo_path, memo = tmp_path / "memo.jsonl", {}
    lic.process_dir(tmp_path / "drug_a", since="2026-01-01", memo=memo, memo_path=memo_path)
    st = lic.process_dir(tmp_path / "drug_b", since="2026-01-01", memo=memo, memo_path=memo_path)
    assert len(calls) == 1 and st["from_memo"] == 1
    assert yaml.safe_load(second.read_text())["license"] == "cc-by" == yaml.safe_load(first.read_text())["license"]
    restarted = lic.load_memo(memo_path, "2026-01-01")
    st = lic.process_dir(tmp_path / "drug_c", since="2026-01-01", memo=restarted, memo_path=memo_path)
    assert len(calls) == 1 and st["from_memo"] == 1 and yaml.safe_load(third.read_text())["license"] == "cc-by"
    assert lic.load_memo(memo_path, "2999-01-01") == {}


def test_since_skips_a_copy_already_checked_and_rechecks_an_older_one(tmp_path, monkeypatch):
    _quiet_epmc(monkeypatch)
    _paper(tmp_path, "drug_a", "New_2000", doi="10.1/n", license="cc-by", license_checked="2026-11-07")
    _paper(tmp_path, "drug_a", "Old_2000", doi="10.1/o", license="none", license_checked="2026-09-01")
    _paper(tmp_path, "drug_a", "Never_2000", doi="10.1/v")
    asked = []
    monkeypatch.setattr(lic, "lookup", lambda doi, pmid: asked.append(doi) or CC)
    st = lic.process_dir(tmp_path / "drug_a", since="2026-11-07")
    assert sorted(asked) == ["10.1/o", "10.1/v"] and st["looked_up"] == 2


def test_a_changed_licence_is_logged_with_the_old_value_and_a_first_answer_is_not(tmp_path, monkeypatch, capsys):
    _quiet_epmc(monkeypatch)
    _paper(tmp_path, "drug_a", "Old_2000", doi="10.1/o", license="none", oa_status="closed",
           license_checked="2026-09-01")
    _paper(tmp_path, "drug_a", "Never_2000", doi="10.1/v")
    monkeypatch.setattr(lic, "lookup", lambda doi, pmid: CC)
    st = lic.process_dir(tmp_path / "drug_a", since="2026-11-07")
    lines = [x for x in capsys.readouterr().out.splitlines() if x.startswith("[license-change]")]
    assert st["changed"] == 1 and len(lines) == 1
    assert "drug_a/Old_2000: none (closed) -> cc-by (gold)" in lines[0]


def test_no_identifier_keeps_a_licence_recorded_earlier(tmp_path, monkeypatch):
    _quiet_epmc(monkeypatch)
    path = _paper(tmp_path, "drug_a", "A_2000", license="cc-by", oa_status="gold", license_checked="2026-09-01")
    st = lic.process_dir(tmp_path / "drug_a", since="2026-11-07")
    meta = yaml.safe_load(path.read_text())
    assert st["no_id"] == 1 and meta["license"] == "cc-by" and meta["license_checked"] >= "2026-11-07"


def test_an_unreadable_file_is_counted_and_the_batch_lookup_skips_a_paper_already_answered(tmp_path, monkeypatch):
    papers = tmp_path / "drug_a" / "papers"
    papers.mkdir(parents=True)
    (papers / "Bad_2000_metadata.yaml").write_text("a: [unclosed")
    _paper(tmp_path, "drug_a", "Known_2000", doi="10.1/k")
    _paper(tmp_path, "drug_a", "Fresh_2000", doi="10.1/f")
    asked = []
    monkeypatch.setattr(lic, "epmc_prefetch", lambda articles: asked.extend(a["doi"] for a in articles) or 0)
    monkeypatch.setattr(lic, "lookup", lambda doi, pmid: CC)
    st = lic.process_dir(tmp_path / "drug_a", since="2026-11-07", memo={"10.1/k": {**CC, "checked": "2026-11-07"}})
    assert st["unreadable"] == 1 and asked == ["10.1/f"]
    assert not list(papers.glob("*.tmp"))


def test_only_license_asks_only_copies_with_that_stored_licence(tmp_path, monkeypatch):
    _quiet_epmc(monkeypatch)
    _paper(tmp_path, "drug_a", "Unknown_2000", doi="10.1/u", license="unknown", license_checked="2026-09-01")
    _paper(tmp_path, "drug_a", "None_2000", doi="10.1/n", license="none", license_checked="2026-09-01")
    _paper(tmp_path, "drug_a", "Done_2000", doi="10.1/d", license="none", license_checked="2026-11-07")
    kept = _paper(tmp_path, "drug_a", "Open_2000", doi="10.1/o", license="cc-by", license_checked="2026-09-01")
    never = _paper(tmp_path, "drug_a", "Never_2000", doi="10.1/v")
    before = kept.read_text(), never.read_text()
    asked = []
    monkeypatch.setattr(lic, "lookup", lambda doi, pmid: asked.append(doi) or CC)
    st = lic.process_dir(tmp_path / "drug_a", since="2026-11-07", only={"unknown", "none"})
    assert sorted(asked) == ["10.1/n", "10.1/u"] and st["skipped"] == 2 and st["papers"] == 3
    assert (kept.read_text(), never.read_text()) == before


def test_a_failed_lookup_is_logged_with_its_reason(tmp_path, monkeypatch, capsys):
    _quiet_epmc(monkeypatch)
    _paper(tmp_path, "drug_a", "A_2000", doi="10.1/a")

    def paused(doi, pmid):
        lic.download._note_transient(reason="not asked (circuit paused after repeated failures)", host="u.example")

    monkeypatch.setattr(lic, "lookup", paused)
    lic.process_dir(tmp_path / "drug_a", since="2026-11-07")
    assert "[license-failed] drug_a/A_2000: not asked (circuit paused after repeated failures) at u.example" \
        in capsys.readouterr().out
    monkeypatch.setattr(lic, "lookup", lambda doi, pmid: None)
    lic.process_dir(tmp_path / "drug_a", since="2026-11-07")
    assert "drug_a/A_2000: no source knows the paper or answered" in capsys.readouterr().out


UNKNOWN = {"license": "unknown", "oa_status": "green", "license_source": "unpaywall"}


def test_an_unknown_answer_keeps_a_known_licence_and_its_evidence(tmp_path, monkeypatch, capsys):
    _quiet_epmc(monkeypatch)
    ev = {"basis": "pmcid_match", "file_license": "cc-by-nc"}
    path = _paper(tmp_path, "drug_a", "A_2000", doi="10.1/a", license="cc-by-nc", oa_status="green",
                  license_source="unpaywall", license_evidence=ev, license_checked="2026-09-01")
    shut = _paper(tmp_path, "drug_a", "B_2000", doi="10.1/b", license="none", oa_status="closed",
                  license_checked="2026-09-01")
    monkeypatch.setattr(lic, "lookup", lambda doi, pmid: UNKNOWN)
    st = lic.process_dir(tmp_path / "drug_a", since="2026-11-07")
    meta, closed = yaml.safe_load(path.read_text()), yaml.safe_load(shut.read_text())
    assert st["kept"] == 2 and st["changed"] == 0
    assert (meta["license"], meta["oa_status"], meta["license_evidence"]) == ("cc-by-nc", "green", ev)
    assert meta["license_checked"] >= "2026-11-07" and closed["license"] == "none"
    out = capsys.readouterr().out
    assert "[license-kept] drug_a/A_2000: cc-by-nc (green) kept" in out and "[license-change]" not in out
    assert lic.refresh_evidence(tmp_path / "drug_a", {"10.1/a": {**UNKNOWN, "checked": "2026-11-18"}}) == 0


def test_an_unknown_answer_still_replaces_unknown_and_a_known_answer_replaces_a_known_one(tmp_path, monkeypatch):
    _quiet_epmc(monkeypatch)
    was_unknown = _paper(tmp_path, "drug_a", "U_2000", doi="10.1/u", license="unknown", oa_status="closed",
                         license_checked="2026-09-01")
    fresh = _paper(tmp_path, "drug_a", "F_2000", doi="10.1/f")
    monkeypatch.setattr(lic, "lookup", lambda doi, pmid: UNKNOWN)
    lic.process_dir(tmp_path / "drug_a", since="2026-11-07")
    assert yaml.safe_load(was_unknown.read_text())["oa_status"] == "green"
    assert yaml.safe_load(fresh.read_text())["license"] == "unknown"
    known = _paper(tmp_path, "drug_b", "K_2000", doi="10.1/k", license="none", oa_status="closed",
                   license_checked="2026-09-01")
    monkeypatch.setattr(lic, "lookup", lambda doi, pmid: CC)
    assert lic.process_dir(tmp_path / "drug_b", since="2026-11-07")["changed"] == 1
    assert yaml.safe_load(known.read_text())["license"] == "cc-by"
