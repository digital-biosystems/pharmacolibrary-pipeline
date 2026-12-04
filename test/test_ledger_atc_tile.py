"""The ledger's ATC tile: all ATC drugs / read / with records, each drug counted once."""
import pytest
from pharmacolib.docs import ledger

_REAL_TOXIN_RECORDS = ledger.toxin_records


@pytest.fixture(autouse=True)
def _no_toxin_walk(monkeypatch):
    # the toxin tile walks the toxin store; the tests give it fixed numbers
    monkeypatch.setattr(ledger, "toxin_records", lambda: {
        "tk": {"records": 0, "toxins": 0}, "td": {"records": 0, "toxins": 0},
        "tgx": {"records": 0, "toxins": 0}})


def test_atc_coverage_counts_each_atc_drug_once_and_ignores_non_atc():
    rows = [
        {"drug": "metformin", "panel": "ddd", "elapsed_s": 10, "papers": 5, "poppk_extracted": 2},
        {"drug": "metformin", "panel": "dg-A10B-1", "elapsed_s": 9, "papers": 5},   # again
        {"drug": "aspirin", "panel": "dg-B01A", "papers": 3},                      # read, nothing
        {"drug": "never", "panel": "dg-X"},                                        # not reached
        {"drug": "investigational", "papers": 4, "pd_extracted": 1},               # no ATC code
        {"drug": "TOTAL", "papers": 99, "pd_extracted": 9},
    ]
    atc = {"drug_metformin", "drug_aspirin", "drug_never", "drug_unlisted"}
    assert ledger.atc_coverage(rows, atc) == {"total": 4, "processed": 2, "extracted": 1}


def test_first_tile_always_shows_read_and_record_counts_for_all_stores(monkeypatch):
    monkeypatch.setattr(ledger.rx, "coverage_stats", lambda _: {
        "by_domain": {"poppk": 0, "pd": 0, "pgx": 0},
    })
    monkeypatch.setattr(ledger.rx, "wanted_estimate", lambda _: {
        "wanted": 0, "pct_hit": None, "new_records": 0,
    })
    monkeypatch.setattr(ledger, "_species", lambda: {})
    monkeypatch.setattr(ledger.paths, "DRUGS_ATC", "/kb/drugs")
    monkeypatch.setattr(ledger.paths, "DRUGS_NON_ATC", "/kb/drugs_non_atc")
    monkeypatch.setattr(ledger.paths, "TOXINS", "/kb/toxins")
    coverage = {
        "/kb/drugs": {"read": 11, "extracted": 5},
        "/kb/drugs_non_atc": {"read": 22, "extracted": 7},
        "/kb/toxins": {"read": 33, "extracted": 9},
    }
    monkeypatch.setattr(ledger, "store_coverage", lambda root: coverage[str(root)])

    tiles = ledger._tiles([])

    assert tiles.startswith(
        '<div class="tiles"><div class="tile"><i>Drugs processed: ATC / non-ATC / toxins</i>'
        '<b>11 / 22 / 33</b><em>5 / 7 / 9 with ≥1 popPK/PD/PGx record before review'
        '</em></div>'
    )


def test_a_toxin_row_shows_its_common_name_and_links_its_page(tmp_path, monkeypatch):
    # toxin run groups name a toxin by its slug; the site keeps its page under drugs/toxin_*
    tox = tmp_path / "toxins"
    for slug, name in (("112_trichloroethane", "1,1,2-Trichloroethane"),
                       ("11_dichloroethane", "1,1-Dichloroethane")):
        (tox / f"toxin_{slug}").mkdir(parents=True)
        (tox / f"toxin_{slug}" / "manifest.yaml").write_text(f"common_name: {name}\n")
    site = tmp_path / "site"
    (site / "drugs" / "toxin_112_trichloroethane").mkdir(parents=True)
    (site / "drugs" / "toxin_112_trichloroethane" / "README.md").write_text("# x\n")
    monkeypatch.setattr(ledger.paths, "TOXINS", tox)
    assert (ledger._drug_cell("112_trichloroethane", site, "drugs")
            == '<a href="#/drugs/toxin_112_trichloroethane/">1,1,2-Trichloroethane</a>')
    assert ledger._drug_cell("11_dichloroethane", site, "drugs") == "1,1-Dichloroethane"
    assert ledger._drug_cell("metformin", site, "drugs") == "metformin"


def test_papers_and_wanted_tiles_share_the_extracted_ratio(monkeypatch):
    # "Papers: all · relevant · extracted" with the extracted shares below; "Wanted PDFs ·
    # expected extracted" applies extracted / relevant to the wanted queue (it used to show a
    # record-yield rate that read as the ratio of the two numbers beside it)
    monkeypatch.setattr(ledger.rx, "coverage_stats", lambda _: {
        "by_domain": {"poppk": 0, "pd": 0, "pgx": 0}})
    monkeypatch.setattr(ledger.rx, "wanted_estimate", lambda _: {
        "wanted": 13839, "pct_hit": 37.0, "new_records": 10104})
    monkeypatch.setattr(ledger, "_species", lambda: {})
    monkeypatch.setattr(ledger, "store_coverage", lambda root: {"read": 0, "extracted": 0})
    tiles = ledger._tiles([{"drug": "a", "papers": 1000, "relevant": 140,
                            "papers_extracted": 35}])
    assert ('<i>Ledger drugs&#x27; papers: all · relevant · extracted</i><b>1,000 · 140 · 35</b>'
            '<em>Extracted: 4% of all · 25% of relevant · before review · a paper once per drug'
            '</em>') in tiles
    assert ('<i>Wanted PDFs · expected extracted</i><b>13,839 · ~3,460</b>'
            '<em>At the extracted share of relevant papers (25%)</em>') in tiles
    assert "10,104" not in tiles and "37%" not in tiles


def test_the_toxin_tile_counts_tk_td_and_tgx_records(monkeypatch):
    # TK = popPK, TD = PD, TGx = PGx records of the toxin store, and the toxins carrying them
    monkeypatch.setattr(ledger.rx, "coverage_stats", lambda _: {
        "by_domain": {"poppk": 0, "pd": 0, "pgx": 0}})
    monkeypatch.setattr(ledger.rx, "wanted_estimate", lambda _: {
        "wanted": 0, "pct_hit": None, "new_records": 0})
    monkeypatch.setattr(ledger, "_species", lambda: {})
    monkeypatch.setattr(ledger, "store_coverage", lambda root: {"read": 0, "extracted": 0})
    monkeypatch.setattr(ledger, "toxin_records", lambda: {
        "tk": {"records": 4451, "toxins": 843}, "td": {"records": 815, "toxins": 243},
        "tgx": {"records": 71, "toxins": 18}})
    tiles = ledger._tiles([])
    assert "<i>Toxins: TK · TD · TGx records</i><b>4,451 · 815 · 71</b>" in tiles
    assert "in 843 · 243 · 18 toxins" in tiles


def test_toxin_records_counts_extracted_records_per_domain(tmp_path, monkeypatch):
    import yaml
    t = tmp_path / "toxin_x" / "papers"
    t.mkdir(parents=True)
    (t / "_interpretv2.yaml").write_text(yaml.safe_dump(
        {"a": {"status": "extracted"}, "b": {"status": "rejected"}, "c": {"status": "extracted"}}))
    (t / "_interpretpgx.yaml").write_text(yaml.safe_dump({"a": {"status": "extracted"}}))
    monkeypatch.setattr(ledger.paths, "iter_toxin_dirs", lambda: [tmp_path / "toxin_x"])
    monkeypatch.setattr(ledger, "_store_memo", {})
    assert _REAL_TOXIN_RECORDS() == {"tk": {"records": 2, "toxins": 1},
                                      "td": {"records": 0, "toxins": 0},
                                      "tgx": {"records": 1, "toxins": 1}}
