"""literature.download._assign_slot: stems unique regardless of case (case-insensitive KB share)."""
from pharmacolib.literature.download import _assign_slot


def test_a_stem_differing_only_in_case_takes_the_next_slot(tmp_path):
    (tmp_path / "de_1991.pdf").write_text("x")
    (tmp_path / "de_1991_2_metadata.yaml").write_text("pmid: '9'\n")
    pdf, meta = _assign_slot(tmp_path, "De_1991", "1", "")
    assert pdf.name == "De_1991_3.pdf" and meta.name == "De_1991_3_metadata.yaml"


def test_an_article_keeps_its_own_slot(tmp_path):
    (tmp_path / "de_1991_metadata.yaml").write_text("pmid: '9'\n")
    pdf, _ = _assign_slot(tmp_path, "de_1991", "9", "")
    assert pdf.name == "de_1991.pdf"
