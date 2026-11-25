"""The headline-numbers tables of the cover, About and Data pages are built from one source and
`numbers_check` holds them to it: a page edited out of step is reported."""
import json

import pytest

from pharmacolib.docs import build_set, data_page, numbers_check, numbers_view as nv
from pharmacolib.docs.nav import INDEX_STORE


def _e(d, pk, pd, pgx, papers, rej=(0, 0, 0), params=10, models=0):
    return {"dir": d, "counts": {"pk": pk, "pd": pd, "pgx": pgx},
            "tally": {"pk": [pk, rej[0], 0], "pd": [pd, rej[1], 0], "pgx": [pgx, rej[2], 5]},
            "papers": papers, "parameters": {"counted": params, "all": params + 7},
            "models": {"pk": models, "pd": 0, "pgx": 0, "quarantined": 1 if models else 0}}


_STORE = {
    "drug_x": _e("drug_x", 3, 0, 1, ["10.1/a", "x/B_2002"], rej=(1, 0, 0), models=2),
    "drug_y": _e("drug_y", 1200, 2, 0, ["10.1/a", "y/C_2003"]),
    "drug_z": _e("drug_z", 0, 0, 0, []),
    "toxin_t": _e("toxin_t", 1, 0, 0, ["10.1/a", "t/D_2004"], params=5, models=4),
}

TEMPLATE = (
    '<div class="pklg">\n'
    '<div class="tiles"><div class="tile"><i>Drugs and toxins with records</i><b>{{drugs}}</b><em>x</em></div>\n'
    '<div class="tile"><i>popPK · PD · PGx records</i><b>{{popPK}} · {{PD}} · {{PGx}}</b><em>x</em></div>\n'
    '<div class="tile"><i>Papers behind the records</i><b>{{papers_records}}</b><em>x</em></div>'
    '<div class="tile"><i>Parameter values</i><b>{{parameters}}</b><em>x</em></div></div>\n\n'
    '{{numbers_table}}\n</div>\n')

RELEASE = {"scope": "drugs", "drugs": 2, "papers": 3,
           "pk": {"counted": 1200, "rejected": 1, "other": 0},
           "pd": {"counted": 2, "rejected": 0, "other": 0},
           "pgx": {"counted": 1, "rejected": 0, "other": 5},
           "parameters": {"rows": 40, "counted": 20, "counted_by_website": 20},
           "models": {"generated_modelica": 3, "drugs_with_models": 1}}


@pytest.fixture
def docs(tmp_path, monkeypatch):
    (tmp_path / INDEX_STORE).write_text(json.dumps(_STORE))
    (tmp_path / "README-template.md").write_text(TEMPLATE)
    rj = tmp_path / "RELEASE.json"
    rj.write_text(json.dumps({"snapshot_date": "2026-11-20", "git_tag": "v26.11-rc4", "numbers": RELEASE}))
    nv.sync_release(rj, tmp_path)
    w, s = [], []
    build_set._write_intro(tmp_path, force=True, written=w, skipped=s)
    monkeypatch.setattr(build_set, "_scholar_for_note", lambda d: None)
    monkeypatch.setattr(build_set, "_library_models", lambda: None)
    (tmp_path / "pipeline.md").write_text("# About\n\n" + build_set._numbers_section(tmp_path))
    data_page.write(tmp_path)
    return tmp_path


def test_all_views_agree(docs):
    assert numbers_check.check(docs) == []


def test_about_shows_release_then_live_drugs_with_the_difference(docs):
    about = (docs / "pipeline.md").read_text()
    assert "| popPK records | 1,200 | 1,203 (+3) | 1 | 1,204 |" in about
    assert "| Drugs with a counted record | 2 | 2 (=) | 1 | 3 |" in about


def test_cover_has_the_per_row_table_and_an_as_of_date(docs):
    cover = (docs / "README.md").read_text()
    assert "| popPK records | 1,203 | 1 | 1,204 |" in cover and "Counted records (live," in cover
    assert (docs / "data" / "numbers.json").is_file()


def test_data_page_quotes_the_release(docs):
    assert "| popPK records | 1,200 |" in (docs / "data.md").read_text()


def test_a_page_edited_out_of_step_is_reported(docs):
    p = docs / "README.md"
    p.write_text(p.read_text().replace("| popPK records | 1,203 | 1 | 1,204 |",
                                       "| popPK records | 1,203 | 1 | 1,999 |"))
    bad = numbers_check.check(docs)
    assert any("cover popPK records (total)" in b for b in bad)
    p = docs / "data.md"
    p.write_text(p.read_text().replace("| popPK records | 1,200 |", "| popPK records | 1,201 |"))
    assert any("Data page popPK records" in b for b in numbers_check.check(docs))


def test_same_snapshot_demands_live_drugs_equal_to_the_release(docs):
    bad = numbers_check.check(docs, same_snapshot=True)
    assert any("same snapshot: popPK records" in b for b in bad)


def test_a_kb_folder_with_records_but_no_page_is_reported(docs, tmp_path, monkeypatch):
    from pharmacolib import paths
    kb = tmp_path / "kb"
    for name, n in (("drug_x", 1), ("drug_w", 2), ("drug_empty", 0)):       # x has an entry; w and empty not
        p = kb / name / "papers"
        p.mkdir(parents=True)
        (p / "_interpretv2.yaml").write_text("".join(f"s{i}::a: {{}}\n" for i in range(n)) or "{}\n")
    monkeypatch.setattr(paths, "resolve_source_dirs", lambda s: [kb / "drug_x", kb / "drug_w", kb / "drug_empty"])
    monkeypatch.setattr(paths, "iter_toxin_dirs", lambda: [])
    assert numbers_check.missing_pages(docs) == ["drug_w: 2 record(s) and no page"]
    assert any(b.startswith("no page: drug_w") for b in numbers_check.check(docs, kb=True))
