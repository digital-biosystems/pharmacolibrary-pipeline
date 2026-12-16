"""The label reader keeps only what a sentence plainly says about the drug it belongs to."""
from pharmacolib.inputs import openfda_labels as L

OTHER = {"ketoconazole", "rifampin", "midazolam", "imatinib", "telmisartan"}


def rows(text, drug, counts=None):
    return L.extract(text, drug, other_names=OTHER - {drug}, counts=counts)


def triples(text, drug, counts=None):
    return sorted((r["gene"], r["role"]) for r in rows(text, drug, counts))


def test_roles_the_label_states_about_its_own_drug():
    assert triples("Midazolam is metabolized by CYP3A4 and CYP3A5.", "midazolam") == [
        ("CYP3A4", "substrate"), ("CYP3A5", "substrate")]
    assert triples("Ketoconazole is a strong inhibitor of CYP3A4.", "ketoconazole") == [
        ("CYP3A4", "inhibitor")]
    assert triples("Rifampin induces CYP3A4.", "rifampin") == [("CYP3A4", "inducer")]
    assert triples("Imatinib is a substrate of BCRP, P-gp and OATP1A2.", "imatinib") == [
        ("ABCB1", "substrate"), ("ABCG2", "substrate"), ("SLCO1A2", "substrate")]


def test_strength_and_setting_come_from_the_sentence():
    r, = rows("Ketoconazole is a strong inhibitor of CYP3A4 in vitro.", "ketoconazole")
    assert (r["strength"], r["setting"]) == ("strong", "in vitro")
    r, = rows("Rifampin induces CYP3A4.", "rifampin")
    assert (r["strength"], r["setting"]) == (None, "clinical")


def test_a_sentence_about_another_drug_is_not_this_drug_s_row():
    # the label of midazolam quoting its perpetrator: the row belongs to ketoconazole
    counts = {}
    text = "Ketoconazole is a strong inhibitor of CYP3A4 and increased midazolam exposure."
    assert triples(text, "midazolam", counts) == []
    assert counts["other_subject"] == 1
    assert triples(text, "ketoconazole") == [("CYP3A4", "inhibitor")]


def test_a_negated_statement_is_counted_and_dropped():
    counts = {}
    assert triples("Telmisartan is not metabolized by CYP3A4.", "telmisartan", counts) == []
    assert triples("Telmisartan does not inhibit CYP2C9.", "telmisartan", counts) == []
    assert counts["negated"] == 2
    # a negation in the second clause leaves the first clause standing
    assert triples("Osimertinib is an inhibitor of BCRP and does not inhibit OAT1.",
                   "osimertinib") == [("ABCG2", "inhibitor")]


def test_a_pronoun_takes_the_subject_of_the_sentence_before_it():
    text = "Midazolam is metabolized by CYP3A4. It is a substrate of P-gp."
    assert ("ABCB1", "substrate") in triples(text, "midazolam")
    # after a sentence that names another drug, the pronoun is not resolved
    counts = {}
    after_other = "Ketoconazole inhibits CYP3A4. It is a substrate of P-gp."
    assert ("ABCB1", "substrate") not in triples(after_other, "midazolam", counts)
    assert counts["pronoun_unresolved"] == 1


def test_a_protein_that_names_no_gene_is_dropped():
    counts = {}
    assert triples("Telmisartan is metabolized by cytochrome P450 enzymes.",
                   "telmisartan", counts) == []
    # 'CYP3A' names a family whose members are known, so it is kept as both
    assert triples("Belumosudil is primarily metabolized by CYP3A.", "belumosudil") == [
        ("CYP3A4", "substrate"), ("CYP3A5", "substrate")]


def test_only_a_single_ingredient_label_can_be_attributed():
    one = {"openfda": {"generic_name": ["ACETAMINOPHEN"]}}
    two = {"openfda": {"generic_name": ["OXYCODONE AND ACETAMINOPHEN"]}}
    assert L.ingredients(one) == ["acetaminophen"]
    assert L.ingredients(two) == ["oxycodone", "acetaminophen"]        # label_for refuses it
    assert L.ingredients({"openfda": {"generic_name": ["IBUPROFEN TABLETS"]}}) == ["ibuprofen"]


def test_evaluate_counts_agreement_against_a_drugbank_database(tmp_path):
    import sqlite3
    db = tmp_path / "adme.sqlite"
    c = sqlite3.connect(db)
    c.execute("CREATE TABLE adme_actor (drug_slug TEXT, gene TEXT, role TEXT, evidence TEXT)")
    c.executemany("INSERT INTO adme_actor VALUES (?,?,?,'drugbank_actor')",
                  [("midazolam", "CYP3A4", "substrate"), ("imatinib", "ABCG2", "substrate")])
    c.commit()
    out = L.evaluate({"rows": [
        {"drug": "midazolam", "gene": "CYP3A4", "role": "substrate"},     # agree
        {"drug": "imatinib", "gene": "ABCG2", "role": "inhibitor"},       # role differs
        {"drug": "imatinib", "gene": "SLCO1A2", "role": "substrate"},     # new
        {"drug": "osimertinib", "gene": "ABCG2", "role": "inhibitor"},    # drug not in db
    ]}, db)
    assert (out["agree"], out["role_differs"], out["not_in_drugbank"], out["drug_absent"]) == (1, 1, 1, 1)
    assert out["precision_vs_drugbank"] == round(1 / 3, 3)
