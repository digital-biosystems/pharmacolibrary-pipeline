"""The archive's README is kept in the KB beside the model (pk.bundle.KB_README): written from
the same string as the zip's README.md, removed with the format or model it describes."""
import zipfile

import pytest

from pharmacolib.pk import bundle

MID = "Tolvaptan_Lanke2019_base"


@pytest.fixture
def kb(tmp_path, monkeypatch):
    drug_dir = tmp_path / "kb" / "drugs" / "drug_tolvaptan"
    mo, sb = drug_dir / "models" / "modelica", drug_dir / "models" / "sbml"
    mo.mkdir(parents=True)
    sb.mkdir(parents=True)
    (mo / f"{MID}.mo").write_text(f"model {MID} end {MID};\n")
    (mo / f"run_{MID}.py").write_text("print('run')\n")
    (mo / f"{MID}.deviation.json").write_text('{"deviations": [{"kind": "k", "detail": "d"}]}')
    (sb / f"{MID}.sbml").write_text("<sbml/>\n")
    (sb / f"run_{MID}.py").write_text("print('run')\n")
    monkeypatch.setattr(bundle.paths, "find_drug_dir", lambda _drug: drug_dir)
    return drug_dir / "models"


def _zip_readme(path):
    with zipfile.ZipFile(path) as z:
        return z.read("README.md").decode("utf-8"), set(z.namelist())


def test_bundle_writes_the_zip_readme_into_the_kb(kb, tmp_path):
    res = bundle.bundle_record("tolvaptan", MID, docs_dir=tmp_path / "docs")
    for key, sub in (("modelica", "modelica"), ("sbml", "sbml")):
        kb_copy = kb / sub / f"{MID}.README.md"
        text, names = _zip_readme(res[key][1])
        assert kb_copy.read_text(encoding="utf-8") == text
        assert f"{MID}.README.md" not in names          # in the archive it is README.md only
    assert "## Known deviations" in (kb / "modelica" / f"{MID}.README.md").read_text()
    # unchanged inputs: the zips and the KB copies stay as they are
    again = bundle.bundle_record("tolvaptan", MID, docs_dir=tmp_path / "docs")
    assert {a for a, _ in again.values()} == {"unchanged"}
    assert bundle.kb_readmes("tolvaptan") == {"unchanged": 2}


def test_readme_goes_with_its_format_and_its_model(kb, tmp_path):
    bundle.bundle_record("tolvaptan", MID, docs_dir=tmp_path / "docs")
    (kb / "sbml" / f"{MID}.sbml").unlink()
    bundle.bundle_record("tolvaptan", MID, docs_dir=tmp_path / "docs")
    assert not (kb / "sbml" / f"{MID}.README.md").exists()
    assert (kb / "modelica" / f"{MID}.README.md").is_file()
    (kb / "modelica" / f"{MID}.mo").unlink()
    gone = bundle.prune_kb_readmes("tolvaptan")
    assert [f.name for f in gone] == [f"{MID}.README.md"]


def test_kb_readmes_backfill_writes_no_zip(kb, tmp_path):
    assert bundle.kb_readmes("tolvaptan", dry_run=True) == {"would write": 2}
    assert not list(kb.rglob("*.README.md"))
    assert bundle.kb_readmes("tolvaptan") == {"written": 2}
    assert not (tmp_path / "docs").exists()
    (kb / "sbml" / "Tolvaptan_Gone2020_reference.README.md").write_text("old\n")
    assert bundle.kb_readmes("tolvaptan") == {"unchanged": 2, "removed": 1}
