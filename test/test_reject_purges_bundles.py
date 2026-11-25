"""A rejected record publishes no model.

allopurinol Chu_2024 was rejected for reporting none of its own parameters, and its page
correctly said so — while still offering CellML, SBML, MATLAB and SimBiology downloads of a
model assembled from three other papers' numbers. The engineer had stopped building its .mo
and FMU, but the other exporters write independently and nothing removed what they left. A
download is a stronger claim than a table row: whoever takes the zip never sees the badge.
"""
from pathlib import Path

import pytest

from pharmacolib.docs import build as B


@pytest.fixture
def published(tmp_path):
    mdir = tmp_path / "drugs" / "drug_allopurinol" / "Allopurinol_Chu2024_reference"
    mdir.mkdir(parents=True)
    for name in ("Allopurinol_Chu2024_reference_cellml.zip",
                 "Allopurinol_Chu2024_reference_sbml.zip",
                 "Allopurinol_Chu2024_reference_matlab.zip",
                 "Allopurinol_Chu2024_reference_matlab_simbio.zip",
                 "Allopurinol_Chu2024_reference_params.json",
                 "Allopurinol_Chu2024_reference.svg"):
        (mdir / name).write_text("x", encoding="utf-8")
    return tmp_path, mdir


def test_a_rejected_record_leaves_nothing_downloadable(published):
    docs, mdir = published
    out = "\n".join(B._render_models_tab(docs, "allopurinol",
                                         "Allopurinol_Chu2024_reference", rejected=True))
    assert not mdir.exists()                       # the whole directory goes
    assert "rejected" in out and "removed" in out
    assert ".zip" not in out                       # and no link is offered


def test_an_accepted_record_keeps_its_bundles(published):
    docs, mdir = published
    out = "\n".join(B._render_models_tab(docs, "allopurinol",
                                         "Allopurinol_Chu2024_reference", rejected=False))
    assert mdir.is_dir() and len(list(mdir.iterdir())) == 6
    assert "cellml.zip" in out


def test_the_purge_is_idempotent_and_safe_on_a_missing_directory(tmp_path):
    assert B.purge_model_bundles(tmp_path, "x", "X_2020_reference") == []


def test_only_model_artifacts_are_removed(published):
    """Something else in the directory keeps the directory."""
    docs, mdir = published
    (mdir / "notes.txt").write_text("hand-written", encoding="utf-8")
    B.purge_model_bundles(docs, "allopurinol", "Allopurinol_Chu2024_reference")
    assert mdir.is_dir()
    assert [f.name for f in mdir.iterdir()] == ["notes.txt"]


def test_orphan_page_cleanup_prunes_only_unlinked_zip_directories(tmp_path):
    card = tmp_path / "drugs" / "drug_allopurinol"
    card.mkdir(parents=True)
    (card / "Current_2024.md").write_text(
        "[model](../../drug_allopurinol/Current_2024/Current_2024_modelica.zip)")
    linked = card / "Current_2024"
    linked.mkdir()
    (linked / "Current_2024_modelica.zip").write_text("zip")
    orphan = card / "Old_2018"
    orphan.mkdir()
    (orphan / "Old_2018_modelica.zip").write_text("zip")
    mixed = card / "Notes"
    mixed.mkdir()
    (mixed / "extra.zip").write_text("zip")
    (mixed / "keep.txt").write_text("user content")

    removed = B.prune_orphan_bundle_dirs("allopurinol", tmp_path)

    assert removed == ["Old_2018"]
    assert linked.is_dir()
    assert mixed.is_dir()
