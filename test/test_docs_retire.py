"""A drug that no longer has results must leave the site: its record pages, its model bundle
directories nothing links to, and its entry in .index.json and the sidebar. The set build
skips such a drug, so before `retire_drug_docs` its old card and old counts stayed in the live
headline numbers (rc13: 50 drugs whose papers a re-read left without records)."""
import json

from pharmacolib.docs import build as B
from pharmacolib.docs.nav import INDEX_STORE


def _entry(slug, name):
    return {"slug": slug, "dir": f"drug_{slug}", "name": name, "atc_codes": [], "records": 2,
            "counts": {"pk": 0, "pd": 2, "pgx": 0}, "tally": {"pk": [0, 0, 0], "pd": [2, 0, 0], "pgx": [0, 0, 0]},
            "rendered": True}


def test_retire_removes_card_and_entry_and_keeps_the_others(tmp_path):
    for slug in ("emptied", "kept"):
        card = tmp_path / "drugs" / f"drug_{slug}"
        card.mkdir(parents=True)
        (card / "README.md").write_text("# card\n", encoding="utf-8")
        (card / "pd_Smith_2020_x.md").write_text("# record\n", encoding="utf-8")
    store = {"drug_emptied": _entry("emptied", "emptied"), "drug_kept": _entry("kept", "kept")}
    (tmp_path / INDEX_STORE).write_text(B.render_index_store(store), encoding="utf-8")

    gone = B.retire_drug_docs(["emptied", "never_rendered"], docs_dir=tmp_path)

    assert gone == ["drug_emptied"]                         # a drug that never had a card is not reported
    assert not (tmp_path / "drugs" / "drug_emptied").exists()
    assert (tmp_path / "drugs" / "drug_kept" / "pd_Smith_2020_x.md").is_file()
    left = json.loads((tmp_path / INDEX_STORE).read_text(encoding="utf-8"))
    assert list(left) == ["drug_kept"]
    assert "drug_emptied" not in (tmp_path / "_sidebar.md").read_text(encoding="utf-8")


def test_retire_leaves_a_directory_that_holds_other_files(tmp_path):
    card = tmp_path / "drugs" / "drug_emptied"
    (card / "unknown_dir").mkdir(parents=True)
    (card / "unknown_dir" / "x.txt").write_text("keep", encoding="utf-8")
    (card / "README.md").write_text("# card\n", encoding="utf-8")
    (tmp_path / INDEX_STORE).write_text(B.render_index_store({}), encoding="utf-8")

    assert B.retire_drug_docs(["emptied"], docs_dir=tmp_path) == ["drug_emptied"]
    assert not (card / "README.md").exists()
    assert (card / "unknown_dir" / "x.txt").is_file()
