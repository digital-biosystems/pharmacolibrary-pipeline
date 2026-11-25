"""Citation joins fall back to local metadata and cached TEI headers."""
from pharmacolib.docs.build import _citation_for


def test_metadata_citation_fallback_uses_local_doi_without_pubmed(tmp_path):
    papers = tmp_path / "papers"
    papers.mkdir()
    (papers / "Wen_2023_metadata.yaml").write_text(
        "title: Population PKPD of oxypurinol\nauthors: Wen YF; Brundage RC\n"
        "journal: British journal of clinical pharmacology\nyear: '2023'\n"
        "doi: 10.1111/bcp.15792\n", encoding="utf-8")
    citation = _citation_for("Wen_2023", {}, papers, tmp_path / "extracted")
    assert citation["matched"] and citation["matched_by"] == "metadata"
    assert citation["doi"] == "10.1111/bcp.15792"
    assert citation["authors"] == ["Wen YF", "Brundage RC"]


def test_tei_header_is_the_last_local_fallback(tmp_path):
    extracted = tmp_path / "extracted"
    extracted.mkdir()
    (extracted / "Paper_2021_extracted.tei.xml").write_text(
        """<TEI xmlns="http://www.tei-c.org/ns/1.0"><teiHeader><fileDesc><sourceDesc>
        <biblStruct><analytic><title>Measured disposition</title><author><persName>
        <forename>Ada</forename><surname>Example</surname></persName></author></analytic>
        <monogr><title>Clinical Pharmacology</title><imprint><date when="2021-01-01"/>
        </imprint></monogr><idno type="DOI">10.1234/example</idno></biblStruct>
        </sourceDesc></fileDesc></teiHeader></TEI>""", encoding="utf-8")
    citation = _citation_for("Paper_2021", {}, tmp_path / "no-papers", extracted)
    assert citation["matched"] and citation["matched_by"] == "tei"
    assert citation["doi"] == "10.1234/example"
    assert citation["year"] == "2021"
