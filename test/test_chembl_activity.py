"""A measured affinity against an ADME actor becomes an inhibitor row, and only that."""
from pathlib import Path

from pharmacolib.inputs import chembl_activity as A


def payload(rows, gene_of=None):
    return {"chembl_db_version": "ChEMBL_37", "threshold": A.THRESHOLD,
            "gene_of_target": gene_of or {"T1": "CYP2C9", "T2": "SLC22A6"}, "rows": rows}


def test_the_strongest_measurement_of_a_pair_wins_and_the_rest_are_counted():
    """Only the measurements at or above the cut count, so the number in the source text is
    the number of measurements that back the row."""
    p = payload([{"molecule": "CHEMBL1", "target": "T1", "type": "IC50", "pchembl": "6.2"},
                 {"molecule": "CHEMBL1", "target": "T1", "type": "Ki", "pchembl": "6.4"},
                 {"molecule": "CHEMBL1", "target": "T1", "type": "IC50", "pchembl": "4.0"}])
    best = A.best_per_pair(p, {"CHEMBL1": "ibuprofen"})
    assert list(best) == [("ibuprofen", "CYP2C9")]
    assert best[("ibuprofen", "CYP2C9")] == {"pchembl": 6.4, "type": "Ki", "n": 2}
    assert A.best_per_pair(p, {"CHEMBL1": "ibuprofen"}, threshold=3.0)[
        ("ibuprofen", "CYP2C9")]["n"] == 3


def test_one_measurement_is_not_enough():
    """A single screening point at a round concentration is the commonest row in the activity
    table and the least reliable: scored against DrugBank, asking for a second measurement
    beats asking for a stronger one."""
    p = payload([{"molecule": "CHEMBL1", "target": "T2", "type": "IC50", "pchembl": "8.0"}])
    assert A.MIN_MEASUREMENTS == 2
    assert A.best_per_pair(p, {"CHEMBL1": "ibuprofen"}) == {}
    assert A.best_per_pair(p, {"CHEMBL1": "ibuprofen"}, min_n=1) != {}


def test_a_value_under_the_threshold_is_dropped():
    p = payload([{"molecule": "CHEMBL1", "target": "T2", "type": "IC50", "pchembl": "4.9"},
                 {"molecule": "CHEMBL1", "target": "T2", "type": "IC50", "pchembl": "4.8"}])
    assert A.best_per_pair(p, {"CHEMBL1": "ibuprofen"}) == {}
    assert A.best_per_pair(p, {"CHEMBL1": "ibuprofen"}, threshold=4.0) != {}


def test_a_pharmacological_target_is_dropped_even_if_the_snapshot_holds_it():
    """A snapshot fetched before a gene left the list must not keep writing its rows."""
    p = payload([{"molecule": "CHEMBL1", "target": "T3", "type": "IC50", "pchembl": "8.0"},
                 {"molecule": "CHEMBL1", "target": "T3", "type": "Ki", "pchembl": "8.1"}],
                gene_of={"T3": "SLC6A4"})
    assert A.best_per_pair(p, {"CHEMBL1": "ibuprofen"}) == {}


def test_a_molecule_outside_the_knowledgebase_is_dropped():
    """ChEMBL's screening sets are mostly tool compounds; only a KB drug can carry a row."""
    p = payload([{"molecule": "CHEMBL999", "target": "T1", "type": "IC50", "pchembl": "8.0"},
                 {"molecule": "CHEMBL999", "target": "T1", "type": "Ki", "pchembl": "8.1"}])
    assert A.best_per_pair(p, {"CHEMBL1": "ibuprofen"}) == {}


def test_a_target_whose_gene_is_unknown_is_dropped():
    p = payload([{"molecule": "CHEMBL1", "target": "T9", "type": "IC50", "pchembl": "8.0"},
                 {"molecule": "CHEMBL1", "target": "T9", "type": "Ki", "pchembl": "8.1"}])
    assert A.best_per_pair(p, {"CHEMBL1": "ibuprofen"}) == {}


def test_a_missing_or_unparsable_value_is_dropped():
    p = payload([{"molecule": "CHEMBL1", "target": "T1", "type": "IC50", "pchembl": None},
                 {"molecule": "CHEMBL1", "target": "T1", "type": "IC50", "pchembl": ">5"}])
    assert A.best_per_pair(p, {"CHEMBL1": "ibuprofen"}) == {}


def test_the_pharmacological_targets_are_not_ddi_actors():
    """A drug that binds the serotonin transporter is acting on its target, not inhibiting a
    clearance route, and inputs.chembl's mechanism lane already states that."""
    actors = set(A.ddi_actors())
    assert {"SLC6A4", "MAOB", "AR", "ACHE"}.isdisjoint(actors)
    assert {"CYP2C9", "SLC22A6", "ABCB1", "SLCO1B1", "UGT1A1"} <= actors


def test_a_target_is_confirmed_against_its_own_gene_symbol(monkeypatch):
    """ChEMBL answers 'NAT1' with CHEMBL222, the norepinephrine transporter. A synonym match the
    target's own components do not confirm must not become a row."""
    answers = {
        "NAT1": {"targets": [{"target_chembl_id": "CHEMBL222", "target_components": [
            {"accession": "P23975", "target_component_synonyms": [
                {"syn_type": "GENE_SYMBOL", "component_synonym": "SLC6A2"}]}]}]},
        "CYP2C9": {"targets": [{"target_chembl_id": "CHEMBL3397", "target_components": [
            {"accession": "P11712", "target_component_synonyms": [
                {"syn_type": "GENE_SYMBOL", "component_synonym": "CYP2C9"}]}]}]},
    }
    monkeypatch.setattr(A._chembl, "_get",
                        lambda session, path, params, **kw: answers[params["target_synonym__iexact"]])
    out = A.resolve_targets(None, ["NAT1", "CYP2C9"])
    assert out == {"CYP2C9": ["CHEMBL3397"]}


def test_latest_is_empty_without_a_snapshot(tmp_path: Path):
    assert A.latest(tmp_path) == {}
