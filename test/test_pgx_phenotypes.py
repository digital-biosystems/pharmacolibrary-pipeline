"""The /sites patient-phenotype vocabulary and direction rules (pharmacolib.pgx_phenotypes)."""
from pharmacolib import pgx_phenotypes as P


def test_guideline_labels_map_onto_the_activity_axis():
    assert P.code_of("CYP2C19 likely intermediate metabolizer d") == "IM"
    assert P.code_of("CYP2C19 Poor Metabolizer") == "PM"
    assert P.code_of("CYP2C9 Extensive Metabolizer") == "NM"
    assert P.code_of("Ultrarapid metabolizer (~5-30% of patients)") == "UM"
    assert P.code_of("SLCO1B1 decreased function") == "IM"
    assert P.code_of("SLCO1B1 poor function") == "PM"
    assert P.code_of("CYP2D6 UM") == "UM"
    assert P.code_of("HLA-B*57:01 positive") is None


def test_direction_follows_the_drugs_relation_to_the_gene():
    # clopidogrel: CYP2C19 forms the active metabolite — a poor metabolizer makes less of it
    # and keeps more parent
    assert P.direction("PM", "formation") == (2, "exposure ↑ · active metabolite ↓")
    # a drug CYP2C19 clears: a poor metabolizer keeps more of it
    assert P.direction("PM", "clearance") == (2, "exposure ↑")
    assert P.direction("UM", "clearance") == (-2, "exposure ↓")
    assert P.direction("NM", "clearance") == (0, "reference activity")
    assert P.direction("PM", "target") is None
    assert P.direction("positive", "clearance") is None


def test_transporter_wording():
    assert P.label_of("IM", "transporter") == "decreased function"
    assert P.label_of("PM", "metabolizer") == "poor metabolizer"


def test_genotype_function_and_activity_score_labels_map_to_the_axis():
    assert P.code_for("SLCO1B1", "SLCO1B1 521 TC") == "IM"
    assert P.code_for("SLCO1B1", "521 CC") == "PM"
    assert P.code_for("SLCO1B1", "Low function, Homozygous variant or mutant") == "PM"
    assert P.code_for("SLCO1B1", "Possible decreased function") == "IM"
    assert P.code_for("DPYD", "Activity Score 0") == "PM"
    assert P.code_for("DPYD", "DPD AS 1.5") == "IM"
    assert P.code_for("CYP2D6", "Activity score 3") == "UM"
    assert P.code_for("HLA-B", "HLA-B*5701 positive") is None      # stays its own label


def test_simvastatin_slco1b1_guideline_rows_are_parsed():
    """The CPIC and DPWG simvastatin–SLCO1B1 tables label rows by FUNCTION and by genotype
    ('SLCO1B1 521 TC'); the metabolizer-only row pattern found none of them."""
    from pharmacolib import paths
    from pharmacolib.literature.clinpgx_recommendations import (
        collect_clinpgx_recommendations)
    d = paths.find_drug_dir("drug_simvastatin")
    if d is None:
        import pytest
        pytest.skip("simvastatin not in this KB")
    rows = collect_clinpgx_recommendations("simvastatin", d, keep_all=True)
    if not rows:
        import pytest
        pytest.skip("no ClinPGx snapshot for simvastatin in this KB")
    labels = {r["phenotype_label"] for r in rows if "SLCO1B1" in r["genes"]}
    assert {"Normal function", "Decreased function", "Poor function"} <= labels
    assert any("521 TC" in l for l in labels)
    poor = next(r for r in rows if r["phenotype_label"] == "Poor function")
    assert poor["is_avoid"]                                   # 'prescribe an alternative statin'
    assert not any(r["phenotype_label"] in ("Phenotype", "Allele/Genotype/Phenotype") for r in rows)


def test_the_leading_phrase_decides_not_its_explanation():
    assert P.code_of("Intermediate function, Heterozygous (one normal function allele and one decreased)") == "IM"
    assert P.code_of("Low function, Homozygous variant or mutant (two decreased function alleles)") == "PM"
    assert P.code_of("Normal function, Homozygous wild-type (two normal function alleles)") == "NM"
