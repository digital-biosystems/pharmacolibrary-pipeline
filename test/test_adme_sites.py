"""adme_sites (IMPROVEMENTS_2609 A1 + A2): the actor → site table, the prose keywords and the
pairwise DDI logic, on a synthetic harvest — no DrugBank file, no KB."""
from __future__ import annotations

from pharmacolib import adme_sites as adme


def test_every_actor_site_has_a_process_and_uberon_tissues():
    for gene, site in adme.ACTOR_SITES.items():
        assert site["process"] in adme.PROCESSES, gene
        assert site["tissues"] and all(u and ":" in u for _, u in site["tissues"]), gene


def test_text_sites_tie_the_organ_word_to_the_paragraphs_process():
    hits = adme.text_sites("Excreted mainly by the kidneys; about 20 % appears in the bile.", "excretion")
    tissues = {h["tissue"] for h in hits}
    assert {"kidney", "bile duct"} <= tissues
    assert all(h["process"] == "excretion" and h["quote"] for h in hits)
    assert adme.text_sites("", "absorption") == []


def test_shared_actors_and_affected_tissues(monkeypatch):
    # the local build, whose actors are DrugBank's own lists; the public build's open sources
    # (open_actors) are covered in test_open_actors.py
    monkeypatch.setenv("PHARMACOLIB_PROFILE", "local")
    # two drugs: A is a CYP2C19 substrate, B a CYP2C19 inhibitor and a CYP3A4 substrate;
    # both are ABCB1 substrates
    harvest = {
        "DB1": {"name": "A", "actors": [
            {"kind": "enzyme", "name": "CYP2C19", "gene": "CYP2C19", "organism": "Humans", "actions": ["substrate"]},
            {"kind": "transporter", "name": "P-gp", "gene": "ABCB1", "organism": "Humans", "actions": ["substrate"]},
            {"kind": "target", "name": "bacterial thing", "gene": "gyrA", "organism": "Escherichia coli", "actions": ["inhibitor"]},
        ], "text": {"absorption": "", "metabolism": "hepatic", "route_of_elimination": ""}},
        "DB2": {"name": "B", "actors": [
            {"kind": "enzyme", "name": "CYP2C19", "gene": "CYP2C19", "organism": "Humans", "actions": ["inhibitor"]},
            {"kind": "enzyme", "name": "CYP3A4", "gene": "CYP3A4", "organism": "Humans", "actions": ["substrate"]},
            {"kind": "transporter", "name": "P-gp", "gene": "ABCB1", "organism": "Humans", "actions": ["substrate"]},
        ], "text": {"absorption": "", "metabolism": "", "route_of_elimination": ""}},
    }
    ids = {"a": "DB1", "b": "DB2"}
    monkeypatch.setattr(adme.paths, "find_drug_dir", lambda d: __import__("pathlib").Path("/nonexistent") / d)
    monkeypatch.setattr(adme.paths, "load_manifest", lambda d: {"drugbank_id": ids[d.name]})
    rows = adme.drug_sites("a", harvest=harvest)
    assert not any(r["actor"] == "gyrA" for r in rows)          # non-human target dropped
    assert {(r["process"], r["tissue"]) for r in rows if r["actor"] == "CYP2C19"} == {("metabolism", "liver")}
    assert any(r["evidence"] == "drugbank_text" and r["tissue"] == "liver" for r in rows)

    shared = adme.shared_actors(["a", "b"], harvest=harvest)
    kinds = {s["actor"]: s["kind"] for s in shared}
    assert kinds == {"CYP2C19": "ddi_candidate", "ABCB1": "shared_substrate"}

    aff = adme.affected_tissues(["a", "b"], harvest=harvest)
    assert set(aff.perpetrator) == {"b"} and set(aff.victim) == {"a"}
    assert set(aff.tissue) == {"liver"} and set(aff.actor) == {"CYP2C19"}

    M = adme.tissue_matrix(["a", "b"], harvest=harvest)
    assert M.loc["a", ("metabolism", "liver")] == 3
    assert M.loc["b", ("metabolism", "small intestine")] == 3      # CYP3A4 in the gut


def test_actor_process_targets_have_no_adme_process():
    # a DrugBank target outside the hand table (semaglutide → GLP1R) used to show 'target' as
    # its process; a safety allele (HLA-B) fell through to 'distribution'
    assert adme.actor_process("GLP1R", "target", "target") is None
    assert adme.actor_process("HLA-B", "pgx_gene", "safety_allele") is None
    assert adme.actor_process("SLC5A2", "target", "inhibitor") is None      # hand table: target, kidney
    assert adme.actor_process("CYP3A4", "target", "inhibitor") == "metabolism"  # ADME site wins
    assert adme.actor_process("UNMAPPED1", "enzyme", "substrate") == "metabolism"
    assert adme.actor_process("UNMAPPED2", "transporter", "substrate") == "distribution"
    assert adme.actor_process("UNMAPPED3", "pgx_gene", "formation") == "metabolism"
    assert adme.actor_process("UNMAPPED4", "pgx_gene", "unknown") is None


def test_text_sites_prefer_the_llm_reading_and_fall_back_to_keywords(monkeypatch):
    # semaglutide route_of_elimination: 'Hepatic impairment …' is a mention, 'exhaled' a site
    text = ("This drug is mainly cleared by the kidneys. A smaller amount of 3.2% was found to "
            "be exhaled. Hepatic impairment does not appear to affect the clearance of this drug.")
    kw = {r["tissue"] for r in adme.text_sites_regex(text, "excretion")}
    assert {"kidney", "liver", "lung"} <= kw                     # keywords alone: liver too
    cache = {adme.text_key(text, "excretion"): {"sites": [
        {"tissue": "kidney", "quote": "mainly cleared by the kidneys"},
        {"tissue": "lung", "quote": "exhaled"}, {"tissue": "not-a-tissue", "quote": ""}]}}
    monkeypatch.setattr(adme, "_llm_cache", cache)
    rows = adme.text_sites(text, "excretion")
    assert [(r["tissue"], r["uberon"]) for r in rows] == [("kidney", "UBERON:0002113"),
                                                          ("lung", "UBERON:0002048")]
    # the key ignores whitespace, and another paragraph keeps the keyword match
    assert adme.text_sites(text.replace(". ", ".  "), "excretion") == rows
    assert {r["tissue"] for r in adme.text_sites("renal excretion", "excretion")} == {"kidney"}


def test_llm_answer_is_checked_against_the_paragraph(monkeypatch):
    from pharmacolib import adme_text_llm as tl

    class _B:
        def complete_json(self, system, user, schema):
            assert "Route of elimination" in system and "lung" in system
            return ('{"sites": [{"tissue": "lung", "quote": "was found to be exhaled"},'
                    ' {"tissue": "liver", "quote": "invented words"},'
                    ' {"tissue": "spleen", "quote": "x"}]}')
    got = tl.ask("Semaglutide", "route_of_elimination", "3.2% was found to be exhaled.",
                 make_backend_fn=_B)
    # the quote is checked, not kept: DrugBank's wording never reaches the committed cache
    assert got == {"sites": [{"tissue": "lung", "stated": True},
                             {"tissue": "liver", "stated": False}]}
