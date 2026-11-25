"""prune_kb --tier 1 deletes a verified supplement archive and leaves {zip}.pruned; download
must take that marker as "already downloaded", or the next --refresh-papers run fetches the
archive again."""
import zipfile

from pharmacolib import prune_kb
from pharmacolib.literature import download as dl


def _drug(tmp_path):
    papers = tmp_path / "drug_x" / "papers"
    (papers / "A_2020_supplement").mkdir(parents=True)
    (papers / "A_2020_supplement" / "s1.txt").write_text("table")
    with zipfile.ZipFile(papers / "A_2020_supplement.zip", "w") as z:
        z.writestr("s1.txt", "table")
    return papers


def test_tier1_leaves_a_marker_and_download_does_not_refetch(tmp_path, monkeypatch):
    papers = _drug(tmp_path)
    st = prune_kb.tier1([tmp_path / "drug_x"], apply=True)
    assert st["deleted"] == 1
    assert not (papers / "A_2020_supplement.zip").exists()
    assert (papers / "A_2020_supplement.zip.pruned").is_file()
    assert (papers / "A_2020_supplement" / "s1.txt").is_file()
    assert sorted(p.name for p in (papers / "A_2020_supplement").iterdir()) == ["s1.txt"]

    def no_network(*a, **k):
        raise AssertionError("a pruned supplement was fetched again")
    monkeypatch.setattr(dl, "try_supplementary", no_network)
    monkeypatch.setattr(dl, "pruned_stems", lambda d: set())
    assert dl._save_supplementary(papers, "A_2020", "1", "10.1/x", False) == 0


def test_a_zenodo_only_directory_does_not_block_the_supplement(tmp_path, monkeypatch):
    papers = tmp_path / "papers"
    (papers / "B_2021_supplement").mkdir(parents=True)
    (papers / "B_2021_supplement" / ".zenodo_123").write_text("")
    (papers / "B_2021_supplement" / "run.ctl").write_text("$PROB")
    called = []
    monkeypatch.setattr(dl, "try_supplementary", lambda *a, **k: called.append(1))
    monkeypatch.setattr(dl, "pruned_stems", lambda d: set())
    dl._save_supplementary(papers, "B_2021", "1", "10.1/y", False)
    assert called, "a Zenodo code drop must not stand in for the Europe PMC supplement"


def test_dry_run_touches_nothing(tmp_path):
    papers = _drug(tmp_path)
    prune_kb.tier1([tmp_path / "drug_x"], apply=False)
    assert (papers / "A_2020_supplement.zip").is_file()
    assert not (papers / "A_2020_supplement.zip.pruned").exists()
