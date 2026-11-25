"""The review tier's substance gate, and the toxin-mode Europe PMC name term.

Both guard against the same failure, seen on the ttd/tg toxin runs: drug popPK papers
(rivaroxaban, bictegravir, an LLM-for-NONMEM paper) reached toxin_cadmium and toxin_nickel
through the Europe PMC full-text code query, and the review tier then built cadmium/nickel
records from them and gap-filled their clearances into the real toxicokinetic papers.
"""
import yaml

from pharmacolib.literature.fetch_pubmed import _epmc_name_term
from pharmacolib.pk.review_params import paper_names_substance

CADMIUM = {"cadmium", "cadmium ion", "cadmium(2+)", "cd2+"}


def _meta(tmp_path, stem, title, abstract=""):
    (tmp_path / f"{stem}_metadata.yaml").write_text(
        yaml.safe_dump({"title": title, "abstract": abstract}), encoding="utf-8")


def test_off_target_drug_paper_is_rejected(tmp_path):
    _meta(tmp_path, "Jia_2026",
          "Population pharmacokinetics of rivaroxaban after transjugular intrahepatic "
          "portosystemic shunt",
          "PURPOSE: Rivaroxaban, a new direct oral anticoagulant, has demonstrated better "
          "efficacy and safety than traditional anticoagulants.")
    assert paper_names_substance(tmp_path, "Jia_2026", CADMIUM) is False


def test_on_target_paper_is_kept(tmp_path):
    _meta(tmp_path, "Zhong_2024",
          "Toxicokinetics and Mussel Watch: Addressing Interspecies Differences for Coastal "
          "Cadmium Contamination Assessment")
    assert paper_names_substance(tmp_path, "Zhong_2024", CADMIUM) is True


def test_synonym_with_punctuation_matches(tmp_path):
    _meta(tmp_path, "X_2020", "Binding of Cadmium(2+) to metallothionein in rat kidney "
                              "after repeated oral exposure")
    assert paper_names_substance(tmp_path, "X_2020", {"cadmium(2+)"}) is True


def test_name_inside_a_longer_word_does_not_match(tmp_path):
    _meta(tmp_path, "Y_2021", "Leadership and decision-making in clinical pharmacology "
                              "teams: a qualitative study of hospital practice")
    assert paper_names_substance(tmp_path, "Y_2021", {"lead"}) is False


def test_no_text_is_not_a_rejection(tmp_path):
    # unverifiable must never become wrong: no metadata, no abstract -> None, caller keeps it
    assert paper_names_substance(tmp_path, "Missing_1999", CADMIUM) is None


def test_abstract_file_is_read(tmp_path):
    _meta(tmp_path, "Z_2019", "A toxicokinetic study in occupationally exposed workers")
    (tmp_path / "Z_2019_abstract.txt").write_text(
        "Urinary cadmium was measured in 120 smelter workers over five years.",
        encoding="utf-8")
    assert paper_names_substance(tmp_path, "Z_2019", CADMIUM) is True


def test_epmc_name_term_drug_form_unchanged():
    m = {"generic_name": "Cadmium", "synonyms": ["Cadmium ion"]}
    assert _epmc_name_term(m) == '(Cadmium OR "Cadmium ion")'


def test_epmc_name_term_toxin_form_is_title_abstract():
    m = {"generic_name": "Cadmium", "synonyms": ["Cadmium ion"]}
    assert _epmc_name_term(m, title_abstract=True) == (
        '(TITLE:"Cadmium" OR ABSTRACT:"Cadmium" OR '
        'TITLE:"Cadmium ion" OR ABSTRACT:"Cadmium ion")')


def test_consolidate_tells_validate_which_review_papers_it_stripped(tmp_path, monkeypatch):
    # A review model removed by consolidation (here: gated off-target) must reach validate as a
    # touched paper, or its 'extracted' verdict stays in _validatev2.yaml as an orphan that the
    # ledger and docs still count. cadmium kept five such drug-paper verdicts.
    from pharmacolib.pk import review_params as rp
    _meta(tmp_path, "Jia_2026", "Population pharmacokinetics of rivaroxaban after TIPS",
          "Rivaroxaban, a direct oral anticoagulant, was studied in 60 patients after shunting.")
    (tmp_path / rp.OUTPUT_FILE).write_text(yaml.safe_dump(
        {"Jia_2026": {"records": [{"parameter_id": "Q19", "value": 5.1}]}}), encoding="utf-8")
    (tmp_path / rp.v2.INTERPRET_FILE).write_text(yaml.safe_dump(
        {"Jia_2026": {"provenance": {"source": "review-secondary"}, "parameters": []}}),
        encoding="utf-8")
    calls = []
    monkeypatch.setattr(rp, "papers_dir", lambda drug: tmp_path)
    monkeypatch.setattr(rp, "_drug_names", lambda drug: CADMIUM)
    monkeypatch.setattr(rp.v2, "_load_ontology", lambda: {})
    monkeypatch.setattr(rp.v2, "validate",
                        lambda drug, interp, **kw: calls.append((dict(interp), kw)) or {})
    rp.consolidate_review_models("cadmium")
    final_interp, kw = calls[-1]
    assert "Jia_2026" not in final_interp
    assert "Jia_2026" in kw.get("touched_papers", set())
