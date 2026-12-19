"""The public build leaves out DrugBank's full-database content; the local build keeps it, and
writes to its own folder (pharmacolib.publish_profile)."""
import sqlite3

import pytest
import yaml

from pharmacolib import drug_about, publish_profile as pp
from pharmacolib.docs import public_check


@pytest.fixture
def public(monkeypatch):
    monkeypatch.setenv(pp.ENV, pp.PUBLIC)


@pytest.fixture
def local(monkeypatch):
    monkeypatch.setenv(pp.ENV, pp.LOCAL)


def test_public_is_the_default(monkeypatch):
    monkeypatch.delenv(pp.ENV, raising=False)
    assert pp.profile() == pp.PUBLIC and not pp.drugbank_allowed()
    assert pp.default_docs_name() == "pharmacolibrary-docs"


def test_an_unknown_profile_is_refused(monkeypatch):
    monkeypatch.setenv(pp.ENV, "everything")
    with pytest.raises(ValueError):
        pp.profile()


def test_local_writes_its_own_folder(local, monkeypatch):
    from pharmacolib import paths
    monkeypatch.delenv("PHARMACOLIB_DOCS_DIR", raising=False)
    assert paths.docs_dir().name == "pharmacolibrary-docs-local"
    assert pp.drugbank_allowed()


def test_local_build_into_the_public_repo_is_refused(local, tmp_path):
    with pytest.raises(RuntimeError):
        pp.check_docs_dir(tmp_path / "pharmacolibrary-docs")
    marked = tmp_path / "site"
    marked.mkdir()
    (marked / pp.PROFILE_MARKER).write_text("public\n")
    with pytest.raises(RuntimeError):
        pp.check_docs_dir(marked)


def test_public_build_into_a_local_folder_is_refused(public, tmp_path):
    (tmp_path / pp.PROFILE_MARKER).write_text("local\n")
    with pytest.raises(RuntimeError):
        pp.check_docs_dir(tmp_path)
    assert pp.check_docs_dir(tmp_path / "scratch") == tmp_path / "scratch"   # no marker: allowed


def test_abstracts_need_an_open_licence_in_public(public):
    assert pp.abstract_allowed("cc-by") and pp.abstract_allowed("CC-BY-NC-ND")
    assert not pp.abstract_allowed("unknown") and not pp.abstract_allowed(None)
    assert not pp.abstract_allowed("other-oa")


def test_abstracts_all_allowed_locally(local):
    assert pp.abstract_allowed("unknown")


def _about(tmp_path, entry):
    d = tmp_path / "drug_x"
    (d / "sources").mkdir(parents=True)
    (d / "sources" / drug_about.ABOUT_FILE).write_text(yaml.safe_dump(entry))
    return d


ENTRY = {"drug": "x", "text": "X treats Y. It is taken by mouth.", "verified": False,
         "sources": ["Wikipedia", drug_about.DRUGBANK_SOURCE, "WHO ATC classification"],
         "sentences": [{"text": "X treats Y.", "basis": ["wikipedia_lead", "atc.levels"]},
                       {"text": "It is taken by mouth.", "basis": ["administration.routes"]}]}


def test_public_summary_drops_sentences_resting_on_drugbank(public, tmp_path):
    e = drug_about.published_about(_about(tmp_path, ENTRY))
    assert e["text"] == "X treats Y."
    assert drug_about.DRUGBANK_SOURCE not in e["sources"]
    assert "Wikipedia" in e["sources"]


def test_local_summary_is_unchanged(local, tmp_path):
    assert drug_about.published_about(_about(tmp_path, ENTRY)) == ENTRY


def test_public_summary_without_bases_that_used_drugbank_is_dropped(public, tmp_path):
    entry = {k: v for k, v in ENTRY.items() if k != "sentences"}
    assert drug_about.published_about(_about(tmp_path, entry)) == {}


def _site(tmp_path, *, drugbank_rows: bool, page: str) -> object:
    data = tmp_path / "data"
    data.mkdir()
    a = sqlite3.connect(data / "adme-1.sqlite")
    a.executescript("CREATE TABLE adme_actor (evidence TEXT); CREATE TABLE adme_text (x TEXT);")
    a.execute("INSERT INTO adme_actor VALUES (?)", ("drugbank_actor" if drugbank_rows else "paper_pgx",))
    a.commit()
    a.close()
    (data / "adme-latest.json").write_text('{"file": "adme-1.sqlite"}')
    (tmp_path / "drugs" / "drug_x").mkdir(parents=True)
    (tmp_path / "drugs" / "drug_x" / "README.md").write_text(page)
    return tmp_path


def test_check_finds_drugbank_content(public, tmp_path):
    site = _site(tmp_path, drugbank_rows=True, page="- **groups:** approved\n")
    problems = public_check.check(site)
    assert any("drugbank_actor" in p for p in problems)
    assert any("groups" in p for p in problems)


def test_check_passes_a_clean_site(public, tmp_path):
    site = _site(tmp_path, drugbank_rows=False, page="Tissue mappings from paper-derived PGx genes.\n")
    assert public_check.check(site) == []


# ── public_patch: an existing site, patched in place ──────────────────────────────────────

from pharmacolib.docs import public_patch  # noqa: E402


def test_patch_removes_the_badges_written_from_drugbank_groups(tmp_path):
    p = tmp_path / "A01A.md"
    p.write_text('<td><span class="chip bad">withdrawn (DrugBank)</span> '
                 '<span class="chip warn">popPK all rejected (4)</span>'
                 '<span class="chip mut">investigational</span></td>')
    assert public_patch.patch_chips(p)
    assert p.read_text() == '<td> <span class="chip warn">popPK all rejected (4)</span></td>'
    assert not public_patch.patch_chips(p)                     # a second run changes nothing


def test_patch_drops_the_groups_line_and_leaves_the_rest(tmp_path):
    page = tmp_path / "drugs" / "drug_x" / "README.md"
    page.parent.mkdir(parents=True)
    body = "- **DrugBank:** none\n- **groups:** approved\n\n## About\n\nWiki text.\n"
    page.write_text(body)
    assert public_patch.patch_drug_page(page, tmp_path) == ["groups"]
    assert page.read_text() == body.replace("- **groups:** approved\n", "")


def test_patch_knowledge_keeps_open_passages_and_rebuilds_the_index(public, tmp_path):
    from pharmacolib.export.knowledge_sqlite import SCHEMA
    data = tmp_path / "data"
    data.mkdir()
    db = data / "knowledge-0.sqlite"
    c = sqlite3.connect(db)
    c.executescript(SCHEMA)
    rows = [(1, "x", "drugbank", "description", None, "t", "DrugBank prose about x", "DrugBank", None, "DrugBank licence (no redistribution)"),
            (2, "x", "abstract", "s1", None, "t", "open abstract about x", "s1", None, "cc-by"),
            (3, "x", "abstract", "s2", None, "t", "closed abstract about x", "s2", None, "unknown")]
    c.executemany("INSERT INTO passage VALUES (?,?,?,?,?,?,?,?,?,?)", rows)
    c.execute("INSERT INTO passage_fts(docid, title, text) SELECT id, title, text FROM passage")
    c.commit()
    c.close()
    (data / "knowledge-latest.json").write_text('{"file": "knowledge-0.sqlite"}')
    st = public_patch.patch_knowledge(data)
    assert st["drugbank_removed"] == 1 and st["abstracts_removed"] == 1
    assert not db.exists()
    import json
    meta = json.loads((data / "knowledge-latest.json").read_text())
    assert meta["passages"] == 1 and meta["drugbank"] == 0
    c = sqlite3.connect(data / meta["file"])
    assert c.execute("SELECT docid FROM passage_fts WHERE passage_fts MATCH 'abstract'").fetchall() == [(2,)]
    c.close()
    assert public_patch.patch_knowledge(data)["file"] == meta["file"]   # idempotent


def test_text_only_sites_keep_the_pgx_rows_and_drop_an_empty_section():
    keep = ("## ADME sites\n\nTissue mappings from DrugBank molecular actors and paper-derived PGx "
            "genes. Compare drugs.\n\n| process | tissue | actors (role) | evidence |\n|---|---|---|---|\n"
            "| metabolism | liver | CYP3A4 (substrate) | DrugBank actor |\n"
            "| metabolism | liver | CYP2C19 (pgx) | paper PGx |\n\n<sub>Actors without a tissue in the table: X.</sub>\n\n")
    out = public_patch._sites_text_only(keep)
    assert "DrugBank" not in out and "CYP2C19" in out and "Actors without" not in out
    assert out.startswith("## ADME sites\n\nTissue mappings from paper-derived PGx genes. Compare drugs.")
    empty = ("## ADME sites\n\nTissue mappings from DrugBank molecular actors and paper-derived PGx genes.\n\n"
             "| process | tissue | actors (role) | evidence |\n|---|---|---|---|\n\n")
    assert public_patch._sites_text_only(empty) == ""
