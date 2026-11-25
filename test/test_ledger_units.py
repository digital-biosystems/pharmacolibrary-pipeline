"""The ledger's corpus cards and its species card count different things, and must say so.

The corpus cards count every EXTRACTED record (interpret status); the species card counts
records that PASSED their checks (popPK: validate's provisional status; PGx: also the
guideline-derived estimates). Unlabelled, PGx 291 vs 137 and popPK ~2,255 vs 4,012 read as a
contradiction. This pins both definitions on one small store, so the totals reconcile."""
from pathlib import Path

import yaml

from pharmacolib.docs import ledger
from pharmacolib.pk import report_extraction as rx
from pharmacolib.pk import species


def _store(tmp_path: Path) -> Path:
    d = tmp_path / "drug_x"
    p = d / "papers"
    p.mkdir(parents=True)
    pk = {"A_2020": {"status": "extracted", "parameters": []},
          "B_2021": {"status": "extracted", "parameters": []},
          "C_2022": {"status": "route_to_review", "parameters": []}}
    val = {"A_2020": {"scholar_validation": {"provisional_status": "extracted"}},
           "B_2021": {"scholar_validation": {"provisional_status": "needs_review"}}}
    pgx = {"A_2020::CYP2C9": {"status": "extracted", "stem": "A_2020", "gene": "CYP2C9"},
           "G::CYP2C9": {"status": "guideline_estimate", "source": "guideline_derived",
                         "gene": "CYP2C9"},
           "B_2021::ABCB1": {"status": "evidence_only", "stem": "B_2021", "gene": "ABCB1"}}
    for name, data in (("_interpretv2.yaml", pk), ("_validatev2.yaml", val),
                       ("_interpretpgx.yaml", pgx)):
        (p / name).write_text(yaml.safe_dump(data), encoding="utf-8")
    return d


def test_corpus_and_species_totals_reconcile(tmp_path, monkeypatch):
    d = _store(tmp_path)
    corpus = rx.corpus_stats([d])
    monkeypatch.setattr("pharmacolib.paths.iter_drug_dirs", lambda: [d])
    species._STATS.clear()
    try:
        sp = species.species_stats(refresh=True)
    finally:
        species._STATS.clear()
    tot = {dom: sum(v[dom] for v in sp.values()) for dom in ("popPK", "PGx")}
    # corpus: every extracted record; species: those that passed the checks
    assert corpus["pk"]["total"] == 2 and tot["popPK"] == 1
    # PGx: the species card adds the guideline estimate the corpus card leaves out
    assert corpus["pgx"]["total"] == 1 and tot["PGx"] == 2


def test_every_card_names_its_counting_unit(monkeypatch):
    monkeypatch.setattr(ledger, "_species", lambda: {"human": {"popPK": 3, "PD": 1, "PGx": 2}})
    card = ledger._species_card()
    assert "accepted records by species" in card and "passed their checks" in card
    c = {"pk": {"total": 4, "simulatable": 2, "topology": {}, "parameterization": {},
                "covariates": 0},
         "pd": {"total": 1, "simulatable": 0, "family": {}, "driver": {}, "emax_runnable": 0,
                "turnover_runnable": 0, "effect_cmt": 0},
         "pgx": {"total": 2, "targets_pk": 1, "mechanism": {}, "gene_count": 1}}
    monkeypatch.setattr(rx, "corpus_stats", lambda: c)
    html = ledger._corpus([])
    assert html.count("<span>extracted records · before review</span>") == 3
    assert html.count("simulatable of the scholar-extracted ·") == 3
