"""The research release: licence columns, exclusions, counts, flat tables, data dictionary
(release items 1-4)."""
import csv
import json
import sqlite3
from pathlib import Path
from types import SimpleNamespace

import pytest
import yaml

from pharmacolib.export import data_dictionary as dd
from pharmacolib.export import release_meta as rm
from pharmacolib.export import release_tables as rt
from pharmacolib.export import zenodo_pack as Z

INFO = {"created": "2026-11-19T10:00:00+00:00", "snapshot_date": "2026-11-19",
        "git_commit": "abc1234", "git_tag": "v26.11", "git_dirty": False, "allow_dirty": False}


def _w(p: Path, obj):
    p.parent.mkdir(parents=True, exist_ok=True)
    p.write_text(yaml.safe_dump(obj, allow_unicode=True, sort_keys=False))


def _param(pid, name, value, unit, **kw):
    return {"parameter_id": pid, "parameter_name": name, "name": name, "label_verbatim": name,
            "value": value, "unit_verbatim": unit, "unit_canonical": unit, "value_si": 1.0,
            "rse_percent": 5.0, "source": ["T1:row1:col1"], "link_method": "exact",
            "compound": "", "iiv": kw.get("iiv")}


@pytest.fixture
def kb(tmp_path):
    root = tmp_path / "kb" / "drugs"
    d = root / "drug_x"
    _w(d / "manifest.yaml", {"generic_name": "x", "drugbank_id": "DB0", "atc_codes": ["A01"],
                             "brands": ["Secret"], "categories": ["c"], "synonyms": ["xx"]})
    _w(d / "_stage_stamps.yaml", {"scholar": {"git": "abc1234+dirty", "finished_at": "2026-11-01"}})
    p = d / "papers"
    _w(p / "Open_2020_metadata.yaml", {"title": "Open paper", "doi": "10.1/o", "pmid": "1", "year": 2020,
                                       "license": "cc-by", "license_checked": "2026-11-10",
                                       "abstract": "secret abstract",
                                       "license_evidence": {"file_license": "cc-by", "basis": "pmc_oa"}})
    _w(p / "Closed_2021_metadata.yaml", {"title": "Closed paper", "doi": "10.1/c", "year": 2021,
                                         "license": "none", "license_checked": "2026-11-10"})
    rec = lambda stem, par: {"stem": stem, "measured_compound": "x", "population": "adults",
                             "topology_template": "1C", "parameterization": "apparent",
                             "status": "extracted", "parameters": par,
                             "cross_check": {"reliability": "unconfirmed", "agreement_rate": 0.75,
                                             "combined": {"verdict": "partial", "n_readers": 1,
                                                          "models": ["gpt-oss-120b"]}}}
    _w(p / "_interpretv2.yaml", {
        "Open_2020": rec("Open_2020", [_param("Q22", "CL", 5, "L/h", iiv={"value": 0.3, "statistic": "SD"}),
                                       _param("Q63", "V", 40, "L")]),
        "Closed_2021::reference": rec("Closed_2021", [_param("Q22", "CL", 6, "L/h")])})
    _w(p / "_reviewv2.yaml", {"Open_2020::reference": {"review": {"final_status": "simulated"}},
                              "Closed_2021::reference": {"review": {"final_status": "needs_review",
                                                                    "blocking_reasons": ["cross_check_disputed"]}}})
    (p / "Open_2020.pdf").write_bytes(b"%PDF")
    (p / "Closed_2021_abstract.txt").write_text("abstract")
    _w(d / "models" / "modelica" / "X_Open2020_reference.mo", "model")
    (d / "models" / "modelica" / "X_Open2020_reference.mo").write_text("model X end X;")
    e = d / "sources"; e.mkdir()
    (e / "drugbank.yaml").write_text("secret: 1")
    _w(root / "drug_y" / "manifest.yaml", {"generic_name": "y"})
    return root


def _build(kb, tmp_path, **kw):
    out = tmp_path / "out"
    out.mkdir()
    args = SimpleNamespace(dry_run=False, shard_gb=1.0, gzip=False, allow_nc=False,
                           exclude_manifest_only=kw.get("exclude", False), dataset="research",
                           source="x", include_supplements=False)
    tally, col = rm.Tally(), rt.Collector()
    dirs = sorted(kb.iterdir())
    rows = Z.build_research(dirs, out, args, tally=tally, collector=col, checked="2026-11-19")
    return out, rows, tally, col, args, dirs


def test_manifest_columns_filled_and_empty_ones_dropped(kb, tmp_path):
    out, rows, tally, col, args, dirs = _build(kb, tmp_path)
    cols = Z.write_manifest(out, rows)
    assert {"file_license", "licence_basis", "license_checked", "doi", "pmid"} <= set(cols)
    assert "version" not in cols and "link_to" not in cols            # empty everywhere → not shipped
    got = {r["path"]: r for r in csv.DictReader((out / "MANIFEST.csv").open(encoding="utf-8"))}
    meta = got["drugs/drug_x/papers/Open_2020_metadata.yaml"]
    assert (meta["file_license"], meta["licence_basis"], meta["doi"], meta["pmid"]) == \
        ("cc-by", "pmc_oa", "10.1/o", "1")
    assert got["drugs/drug_x/papers/Closed_2021_metadata.yaml"]["file_license"] == "none"
    assert got["drugs/drug_x/models/modelica/X_Open2020_reference.mo"]["file_license"] == "BSD-3-Clause"
    assert got["drugs/drug_x/papers/_interpretv2.yaml"]["file_license"] == "CC-BY-4.0"
    assert all(r["file_license"] and r["licence_basis"] for r in got.values())


def test_required_column_empty_everywhere_fails():
    rows = [{"path": "a", "archive": "x", "bytes": 1, "sha256": "s", "kind": "research", "drug": "d",
             "file_license": "", "licence_basis": ""}]
    with pytest.raises(ValueError, match="file_license"):
        rm.check_manifest(rows, Z.MANIFEST_FIELDS, Z.MANIFEST_REQUIRED)


def test_exclusions_are_counted_by_reason(kb, tmp_path):
    _, _, tally, _, _, _ = _build(kb, tmp_path)
    ex = tally.exclusions()
    assert ex["pdf"]["count"] == 1 and ex["publisher_abstract_text"]["count"] == 1
    assert ex["drugbank_source"]["count"] == 1
    assert ex["publisher_abstract_in_metadata"]["count"] == 1
    assert ex["closed_paper_text_cut_entries"]["count"] >= 1
    assert all(v["reason"] for k, v in ex.items() if k in ("pdf", "drugbank_source"))


def test_counts_and_manifest_only_variants(kb, tmp_path):
    out, rows, tally, col, args, dirs = _build(kb, tmp_path)
    c = rm.counts(tally, col.review_status, col.domain)
    assert c["drug_folders"] == 2 and c["folders_manifest_only"] == 1
    assert c["folders_with_papers"] == 1 and c["folders_with_models"] == 1
    assert c["records_by_type"] == {"pk": 2, "pd": 0, "pgx": 0}
    assert c["records_by_reviewer_status"] == {"needs_review": 1, "simulated": 1}
    assert c["models_by_format"] == {"Modelica (.mo)": 1}
    out2 = tmp_path / "o2"
    out2.mkdir()
    args.exclude_manifest_only = True
    t2, c2 = rm.Tally(), rt.Collector()
    Z.build_research(dirs, out2, args, tally=t2, collector=c2, checked="2026-11-19")
    assert t2.excluded["manifest_only_folder"] == 1
    assert rm.counts(t2, c2.review_status, c2.domain)["drug_folders"] == 1


def test_tables_match_the_yaml_and_carry_no_closed_text(kb, tmp_path):
    out, rows, tally, col, args, dirs = _build(kb, tmp_path)
    n = col.write_csv(out)
    col.write_sqlite(out / "pharmacolibrary-2026-11-19.sqlite", {"snapshot_date": "2026-11-19"})
    assert n["record"] == 2 and n["parameter"] == 3 and n["paper"] == 2
    assert rt.verify_tables(out, None, dict(tally.src_counts)) == []
    recs = {r["stem"]: r for r in csv.DictReader((out / "pharmacolibrary-record.csv").open(encoding="utf-8"))}
    assert recs["Open_2020"]["doi"] == "10.1/o" and recs["Open_2020"]["reviewer_status"] == "simulated"
    assert recs["Closed_2021"]["reviewer_status"] == "needs_review"
    assert recs["Closed_2021"]["xcheck_verdict"] == "partial" and recs["Closed_2021"]["xcheck_n_readers"] == "1"
    par = [r for r in csv.DictReader((out / "pharmacolibrary-parameter.csv").open(encoding="utf-8"))
           if r["parameter_id"] == "Q22" and r["iiv_value"]]
    assert par and par[0]["iiv_statistic"] == "SD" and par[0]["value_verbatim"] == "5"
    assert par[0]["unit_si"] != "" or par[0]["value_si"] != ""
    drug = open(out / "pharmacolibrary-drug.csv", encoding="utf-8").read()
    assert "Secret" not in drug and "brands" not in drug and "secret abstract" not in drug
    conn = sqlite3.connect(out / "pharmacolibrary-2026-11-19.sqlite")
    assert conn.execute("select count(*) from parameter").fetchone()[0] == 3
    assert conn.execute("select count(*) from qcode").fetchone()[0] > 100


def test_table_count_mismatch_is_reported(kb, tmp_path):
    out, rows, tally, col, args, dirs = _build(kb, tmp_path)
    col.write_csv(out)
    col.write_sqlite(out / "pharmacolibrary-2026-11-19.sqlite", {})
    wrong = dict(tally.src_counts, parameter=tally.src_counts["parameter"] + 1)
    assert rt.verify_tables(out, None, wrong)
    # and against the YAML inside real shards
    shards = sorted(out.glob("research-*.tar*"))
    assert shards and rt.verify_tables(out, shards) == []


def test_stage_commits_flag_dirty_and_unknown():
    sc = rm.stage_commits({"drug_x": {"scholar": {"git": "dc2f5d61+dirty"}, "engineer": {"git": "ffffffffff"}},
                           "drug_y": {"scholar": {"git": "dc2f5d61+dirty"}}})
    s = sc["scholar"][0]
    assert s["commit"] == "dc2f5d61" and s["drugs"] == 2 and s["dirty"] is True
    assert sc["engineer"][0]["in_repo"] is False and sc["engineer"][0]["repo"] == ""
    assert any("not in the repository" in p for p in rm.stage_commit_problems(sc))


def test_stage_commits_look_in_this_repository_before_the_stage_repo(tmp_path):
    import subprocess
    subprocess.run(["git", "init", "-q", str(tmp_path)], check=True)
    head = rm.git_state()["commit"][:8]
    sc = rm.stage_commits({"drug_x": {"engineer": {"git": head}, "scholar": {"git": "ffffffffff"}}}, tmp_path)
    assert sc["engineer"][0]["in_repo"] is True and sc["engineer"][0]["repo"] == "release"
    assert sc["scholar"][0]["in_repo"] is False and sc["scholar"][0]["repo"] == ""


def test_data_dictionary_documents_every_check_and_q_code(tmp_path):
    assert dd.undefined_check_ids() == []
    d = dd.write(tmp_path)
    text = (tmp_path / "DATA_DICTIONARY.md").read_text(encoding="utf-8")
    assert "X1_cross_check" in text and "T0_analyte_identity" in text and "| Q22 |" in text
    assert "`__xcheck`" in text and "`__xpd`" in text and "`__xpgx`" in text
    y = yaml.safe_load((tmp_path / "data_dictionary.yaml").read_text(encoding="utf-8"))
    assert {t for t in y["tables"]} == set(rt.TABLES)
    assert any(s["stage"] == "interpret" and s.get("parameter_fields") for s in y["stage_files"])
    for pf in ("value_si", "unit_canonical", "dimension_ok", "iiv", "rse_percent", "label_verbatim"):
        assert any(f["name"].startswith(pf) for s in y["stage_files"]
                   for f in s.get("parameter_fields", [])), pf


def _git(**kw):
    st = {"commit": "abc1234", "describe": "v26.11", "tag": "v26.11", "dirty": False,
          "dirty_paths": [], "pushed": True, "remote_branches": ["origin/master"]}
    st.update(kw)
    return lambda: st


def _run(monkeypatch, tmp_path, *argv, **git):
    import sys
    monkeypatch.setattr(rm, "git_state", _git(**git))
    monkeypatch.setattr(Z.paths, "resolve_source_dirs", lambda *a, **k: [])
    monkeypatch.setattr(sys, "argv", ["zenodo_pack", "--dataset", "research", "--source", "x",
                                      "--out", str(tmp_path / "o"), *argv])
    return Z.main()


def test_dirty_tree_is_refused_unless_allowed_and_the_flag_is_recorded(monkeypatch, tmp_path, capsys):
    assert _run(monkeypatch, tmp_path, dirty=True, dirty_paths=["pharmacolib/x.py"]) == 2
    assert "uncommitted changes" in capsys.readouterr().out
    # allowed: the build goes on (and stops at the empty MANIFEST, an error of its own)
    assert _run(monkeypatch, tmp_path, "--allow-dirty", dirty=True) == 1
    info = Z.release_info(SimpleNamespace(dataset="research", source="x", allow_nc=False,
                                          include_supplements=False, allow_dirty=True))
    assert info["allow_dirty"] is True and "snapshot_date" in info and "git_pushed" in info


def test_untagged_or_unpushed_head_is_refused(monkeypatch, tmp_path, capsys):
    assert _run(monkeypatch, tmp_path, tag=None) == 2
    assert "not tagged" in capsys.readouterr().out
    assert _run(monkeypatch, tmp_path, pushed=False) == 2
    assert "not on any remote branch" in capsys.readouterr().out


def test_one_snapshot_date_in_every_document(tmp_path):
    info = {**INFO, "git_pushed": True}
    args = SimpleNamespace(dataset="research", demo=False, nc_only=False, source="ddd", allow_nc=False,
                           kinds=None)
    rows = [{"path": "drugs/drug_x/manifest.yaml", "archive": "research-drugs-001.tar", "bytes": "10",
             "kind": "research", "drug": "drug_x", "link_to": ""}]
    Z.write_docs(tmp_path, args, info, rows, {}, ["drugs/drug_x"], {"counts": {}})
    Z.write_zenodo_description(tmp_path)
    rel = json.loads((tmp_path / "RELEASE.json").read_text())
    assert rel["snapshot_date"] == "2026-11-19" and rel["files"] == 1 and rel["git_commit"] == "abc1234"
    for f in ("README.md", "ZENODO_DESCRIPTION.md"):
        t = (tmp_path / f).read_text()
        assert "2026-11-19" in t and "abc1234" in t, f
    assert "1 files" in (tmp_path / "ZENODO_DESCRIPTION.md").read_text() \
        or "1 files," in (tmp_path / "README.md").read_text()
    cff = yaml.safe_load((tmp_path / "CITATION.cff").read_text())
    assert cff["date-released"] == "2026-11-19" and cff["commit"] == "abc1234"
    assert json.loads((tmp_path / ".zenodo.json").read_text())["version"] == "2026-11-19"


def test_public_url_normalises_remotes_and_drops_private_hosts():
    assert rm.public_url("git@github.com:org/pharmacolibrary-pipeline.git") == \
        "https://github.com/org/pharmacolibrary-pipeline"
    assert rm.public_url("https://github.com/org/repo.git/") == "https://github.com/org/repo"
    assert rm.public_url("ssh://git@github.com/org/repo") == "https://github.com/org/repo"
    assert rm.public_url("") == "" and rm.public_url("/some/local/path") == ""


def test_snapshot_line_links_the_commit_and_the_metadata_names_it():
    info = {**INFO_FOR_LINK, "git_commit_url": "https://github.com/org/repo/commit/abc1234",
            "git_url": "https://github.com/org/repo"}
    line = Z.snapshot_line(info)
    assert "[`abc1234`](https://github.com/org/repo/commit/abc1234)" in line
    assert '<a href="https://github.com/org/repo/commit/abc1234">abc1234</a>' in \
        Z._md_links_html(line.replace("`", ""))
    assert "https://" not in Z.snapshot_line({**INFO_FOR_LINK})


INFO_FOR_LINK = {"created": "2026-11-26T00:00:00+00:00", "snapshot_date": "2026-11-26",
                 "git_commit": "abc1234", "git_tag": "v26.11-rc14", "git_dirty": False, "allow_dirty": False}


def test_stage_stamps_name_the_public_commit_and_keep_the_development_commit(monkeypatch):
    import yaml
    from pharmacolib.export import zenodo_pack as zp
    raw = yaml.dump({"scholar": {"finished_at": "t1", "git": "9286dbd7", "model": "m"},
                     "reviewer": {"finished_at": "t2", "git": "deae1d3b+dirty"}}, sort_keys=False).encode()
    monkeypatch.setattr(zp, "_PUBLIC_STAMP", {})
    assert zp.public_stamps(raw) == raw                       # no public commit: untouched
    raw = yaml.dump({"scholar": {"finished_at": "t1", "git": "9286dbd7", "model": "m"},
                     "reviewer": {"finished_at": "t2", "git": "deae1d3b+dirty"},
                     "engineer": {"finished_at": "t3", "git": "a282c61"}}, sort_keys=False).encode()
    monkeypatch.setattr(zp, "_PUBLIC_STAMP", {"git": "8c8380fa", "git_url": "https://github.com/o/r/commit/8c8380fa",
                                              "development": {"9286dbd7", "deae1d3b"}})
    out = yaml.safe_load(zp.public_stamps(raw))
    assert out["engineer"] == {"finished_at": "t3", "git": "a282c61"}   # ran in this repository: kept
    assert out["scholar"] == {"finished_at": "t1", "git": "8c8380fa",
                              "git_url": "https://github.com/o/r/commit/8c8380fa",
                              "development_commit": "9286dbd7", "model": "m"}
    assert out["reviewer"]["development_commit"] == "deae1d3b+dirty" and out["reviewer"]["git"] == "8c8380fa"
