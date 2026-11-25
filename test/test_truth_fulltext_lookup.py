"""A truth paper counts as having its full text when the PDF, a text/XML copy or the parsed TEI is
there. The TEI sits in the drug folder's extracted/, beside papers/: looking for it under
papers/extracted/ made every paper of a PDF-free test knowledge base 'internal', so the regression
gate scored nothing and crashed on an accuracy of None."""
from pharmacolib.evaluation import truth as ct
def test_tei_beside_papers_counts_as_full_text(tmp_path):
    papers = tmp_path / "drug_x" / "papers"
    (tmp_path / "drug_x" / "extracted").mkdir(parents=True)
    papers.mkdir()
    (tmp_path / "drug_x" / "extracted" / "Smith_2020_extracted.tei.xml").write_text("<TEI/>", encoding="utf-8")
    assert ct.fulltext_available(papers, "Smith_2020")
    assert not ct.fulltext_available(papers, "Jones_2021")
    assert ct.internal_stems(papers, {"Smith_2020::a": {}, "Jones_2021": {}}) == {"Jones_2021"}


def test_pdf_still_counts(tmp_path):
    papers = tmp_path / "papers"
    papers.mkdir()
    (papers / "Smith_2020.pdf").write_bytes(b"%PDF")
    assert ct.fulltext_available(papers, "Smith_2020")
