"""extract.tables.process_pdf: a table pass never loses tables it does not replace.

Brown_1998 (ibuprofen) prints its parameter tables as images: GROBID has no grid, so a
whole-paper vision scan wrote {stem}_table_1..10. The next benchmark run's TEI pass cleaned
every numbered table first, read none, and transcribe — trusting the scan's marker — read
prose: ibuprofen fell from 14 true positives to 0 in every e-INFRA benchmark of 2026-11-01."""
import json

from pharmacolib.extract import tables


def _tables(d, paper, n, text="old"):
    for i in range(1, n + 1):
        (d / f"{paper}_table_{i}.json").write_text(json.dumps({"t": text}))
        (d / f"{paper}_table_{i}.md").write_text(text)


def _names(d):
    return sorted(p.name for p in d.iterdir())


def test_a_pass_that_reads_no_table_keeps_the_earlier_ones(tmp_path, monkeypatch):
    _tables(tmp_path, "P", 3)
    monkeypatch.setattr(tables, "extract_tables_tei", lambda *a, **k: 0)
    assert tables.process_pdf("x/P.pdf", str(tmp_path), str(tmp_path), "tei", "", "", "",
                              overwrite=False) == 0
    assert len(_names(tmp_path)) == 6


def test_stale_high_indices_go_after_a_pass_that_wrote_fewer(tmp_path, monkeypatch):
    _tables(tmp_path, "P", 4)
    (tmp_path / "P_table_p13_1.json").write_text("{}")       # a page vision re-read
    (tmp_path / "P_table_S2.json").write_text("{}")          # a supplement table
    (tmp_path / "PX_table_9.json").write_text("{}")          # another paper's

    def tei(pdf, extracted, out, overwrite):
        assert overwrite                                     # a cleaning pass rewrites
        _tables(tmp_path, "P", 2, text="new")
        return 2
    monkeypatch.setattr(tables, "extract_tables_tei", tei)
    assert tables.process_pdf("x/P.pdf", str(tmp_path), str(tmp_path), "tei", "", "", "",
                              overwrite=False) == 2
    assert _names(tmp_path) == ["PX_table_9.json", "P_table_1.json", "P_table_1.md",
                                "P_table_2.json", "P_table_2.md", "P_table_S2.json",
                                "P_table_p13_1.json"]


def test_tables_of_a_whole_paper_vision_scan_stand_in_for_the_tei_pass(tmp_path, monkeypatch):
    _tables(tmp_path, "P", 2, text="vision")
    (tmp_path / "P_vision_scan.json").write_text(json.dumps({"tables": 2}))
    monkeypatch.setattr(tables, "extract_tables_tei",
                        lambda *a, **k: (_ for _ in ()).throw(AssertionError("TEI pass ran")))
    assert tables.process_pdf("x/P.pdf", str(tmp_path), str(tmp_path), "tei", "", "", "",
                              overwrite=False) == 2
    assert (tmp_path / "P_table_1.json").read_text() == json.dumps({"t": "vision"})
    # --overwrite redoes the TEI pass
    monkeypatch.setattr(tables, "extract_tables_tei", lambda *a, **k: 0)
    assert tables.process_pdf("x/P.pdf", str(tmp_path), str(tmp_path), "tei", "", "", "",
                              overwrite=True) == 0
