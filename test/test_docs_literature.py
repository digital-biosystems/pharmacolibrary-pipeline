"""docs.literature: the literature census — unique papers by DOI across drugs and toxins, the
irrelevant ones included — and the About section and ledger tiles drawn from it."""
from pharmacolib.docs import literature as lit


def _folder(tmp_path, name, papers, *, pubmed=(), pk=None, pd=None):
    d = tmp_path / name
    (d / "papers").mkdir(parents=True)
    (d / "extracted").mkdir()
    for stem, doi, abstract, pdf, txt in papers:
        (d / "papers" / f"{stem}_metadata.yaml").write_text(
            (f"doi: {doi}\n" if doi else "") + f"pmid: '1{stem[-1]}'\n"
            + (f"abstract: A study of {stem}.\n" if abstract else "title: x\n"))
        if pdf:
            (d / "papers" / f"{stem}.pdf").write_bytes(b"%PDF")
        if txt:
            (d / "extracted" / f"{stem}_extracted.txt").write_text("x")
    if pubmed:
        import yaml
        (d / "papers" / "pubmed_results.yaml").write_text(yaml.safe_dump({"queries": [
            {"total_in_pubmed": 100, "articles": [{"pmid": p} for p in pubmed]}]}))
    for dom, rel in (("pk", pk), ("pd", pd)):
        if rel:
            import yaml
            (d / "papers" / f"_{dom}_relevance.yaml").write_text(yaml.safe_dump(rel))
    return lit.folder(d)


def test_census_counts_unique_papers_and_relevance(tmp_path):
    a = _folder(tmp_path, "drug_a", [("A_2020", "10.1/x", True, True, True),
                                     ("B_2021", "10.1/y", True, False, False)],
                pubmed=["1", "2"], pk={"A_2020": {"relevant": True}, "B_2021": {"relevant": False}})
    b = _folder(tmp_path, "drug_b", [("A_2020", "10.1/X", False, False, False)],   # same DOI
                pubmed=["2", "3"], pd={"A_2020": {"verdict": "not_relevant"}})
    t = _folder(tmp_path, "toxin_c", [("C_2019", None, True, True, False),
                                      ("D_2018", "10.1/y", False, False, False)],
                pk={"C_2019": {"relevant": False}})
    c = lit.tally({"drugs": [a, b], "toxins": [t]})
    d = c["drugs"]
    assert (d["papers"], d["abstract"], d["pdf"], d["fulltext"]) == (2, 2, 1, 1)
    assert (d["pubmed"], d["pubmed_hits"]) == (3, 200)
    assert (d["scored"], d["relevant"], d["not_relevant"]) == (2, 1, 1)
    assert (d["scored_pk"], d["relevant_pk"], d["scored_pd"], d["relevant_pd"]) == (2, 1, 1, 0)
    x = c["toxins"]
    assert (x["papers"], x["scored"], x["not_relevant"]) == (2, 1, 1)
    tot = c["total"]                                       # 10.1/y is cited by a drug and a toxin
    assert (tot["papers"], tot["pdf"], tot["pubmed"], tot["relevant"]) == (3, 2, 3, 1)


def test_about_section_and_tiles():
    c = lit.tally({"drugs": [{"pmids": ["1"], "hits": 5, "papers": [
        ("10.1/x", True, True, True, {"pk": True})]}], "toxins": []})
    page = lit.about_section(c, {"drugs": 1, "toxins": 0, "total": 1})
    assert "## Literature screened" in page
    assert "| Papers with metadata, relevant or not (unique) | 1 | 0 | 1 |" in page
    assert "| popPK: relevant / scored | 1 / 1 | 0 / 0 | 1 / 1 |" in page
    assert "| Papers behind a counted record | 1 | 0 | 1 |" in page
    t = lit.tiles(c, 1)
    assert t[0][1] == "1 · 1 · 1" and "in a record" in t[0][0]
    assert t[1][1] == "1 · 1 · 1"
