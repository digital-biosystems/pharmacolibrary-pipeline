"""The openly licensed actor sources: the FDA drug-interaction tables and ChEMBL."""
import json

import pytest

from pharmacolib import open_actors, publish_profile as pp
from pharmacolib.inputs import fda_ddi


# ── the FDA page ───────────────────────────────────────────────────────────────────────────

def _page(*tables: str) -> str:
    return "<html><body>" + "".join(tables) + "</body></html>"


def _table(number: str, header, rows) -> str:
    def tr(cells, tag="td"):
        return "<tr>" + "".join(f"<{tag}>{c}</{tag}>" for c in cells) + "</tr>"
    return (f"<p>Table {number}: examples</p><table>" + tr(header, "th")
            + "".join(tr(r) for r in rows) + "</table>")


FULL = _page(
    _table("1-1", ["Enzyme", "Marker reaction"], [["CYP1A2", "phenacetin O-deethylation"]]),
    _table("1-2", ["Enzyme", "Inhibitor"], [["CYP2B6", "clopidogrel (a) , sertraline"]]),
    _table("1-3", ["Enzyme", "Inducer"], [["CYP1A2", "omeprazole"]]),
    _table("2-1", ["Enzyme", "Sensitive index substrates unless otherwise noted"],
           [["CYP1A2", "caffeine, tizanidine"], ["CYP2B6 (a)", "-"]]),
    _table("2-2", ["Enzyme", "Strong index inhibitors", "Moderate index inhibitors"],
           [["CYP1A2", "fluvoxamine (a)", "-"]]),
    _table("2-3", ["", "Strong inducers", "Moderate inducers"], [["CYP2B6", "-", "rifampin (a)"]]),
    _table("3-1", ["Transporter", "Gene", "Substrate"],
           [["P-gp", "ABCB1", "digoxin, elacridar (GF120918)"]]),
    _table("3-2", ["Transporter", "Gene", "Inhibitor"], [["BCRP", "ABCG2", "novobiocin"]]),
)


def test_marker_reactions_are_not_read_as_drugs():
    rows = fda_ddi.parse(FULL)
    assert not [r for r in rows if r["table"] == "1-1"]
    assert "phenacetin O-deethylation" not in {r["drug"] for r in rows}


def test_footnote_letters_are_dropped_and_a_bracketed_synonym_is_kept():
    assert fda_ddi.split_names("clopidogrel (a) , sertraline") == ["clopidogrel", "sertraline"]
    assert fda_ddi.split_names("digoxin, elacridar (GF120918)") == ["digoxin", "elacridar", "GF120918"]
    assert fda_ddi.split_names("-") == [] and fda_ddi.split_names("") == []


def test_each_table_gives_its_role_setting_and_strength():
    rows = {(r["drug"], r["actor"]): r for r in fda_ddi.parse(FULL)}
    assert rows[("caffeine", "CYP1A2")]["role"] == "substrate"
    assert rows[("caffeine", "CYP1A2")]["setting"] == "clinical"
    assert rows[("fluvoxamine", "CYP1A2")]["strength"] == "strong"
    assert rows[("rifampin", "CYP2B6")]["strength"] == "moderate"
    assert rows[("clopidogrel", "CYP2B6")] == {
        "drug": "clopidogrel", "actor": "CYP2B6", "gene": "CYP2B6", "role": "inhibitor",
        "setting": "in vitro", "strength": None, "table": "1-2", "kind": "enzyme"}
    assert rows[("digoxin", "P-gp")]["gene"] == "ABCB1"
    assert rows[("digoxin", "P-gp")]["kind"] == "transporter"


def test_a_changed_layout_is_refused_rather_than_misread():
    with pytest.raises(ValueError, match="unexpected header"):
        fda_ddi.parse(_page(_table("2-1", ["Enzyme", "Something else"], [["CYP1A2", "caffeine"]])))
    with pytest.raises(ValueError, match="not found"):
        fda_ddi.parse(_page(_table("1-2", ["Enzyme", "Inhibitor"], [["CYP1A2", "furafylline"]])))


# ── gene names ─────────────────────────────────────────────────────────────────────────────

def test_a_transporter_alias_becomes_its_gene_and_a_family_name_stays_unmapped():
    assert open_actors.gene_symbol("P-gp") == "ABCB1"
    assert open_actors.gene_symbol("OATP1B1") == "SLCO1B1"
    assert open_actors.gene_symbol("CYP3A4") == "CYP3A4"
    assert open_actors.gene_symbol("Cytochrome P450s") is None      # a family, not a protein
    assert open_actors.gene_symbol("CYP3A4/CYP3A5") is None         # two, not one
    assert open_actors.split_enzymes("CYP3A4/CYP3A5") == ["CYP3A4", "CYP3A5"]


def test_a_cell_naming_several_proteins_becomes_one_gene_each():
    # the FDA writes a list in one cell; each protein has its own tissue and must be its own row
    assert open_actors.genes_of("SLCO1B1, SLCO1B3") == ["SLCO1B1", "SLCO1B3"]
    assert open_actors.genes_of("MATE1, MATE-2K") == ["SLC47A1", "SLC47A2"]
    # 'CYP3A4/5' is CYP3A4 and CYP3A5: the tail continues the stem of the part before it
    assert open_actors.genes_of("CYP3A4/5") == ["CYP3A4", "CYP3A5"]
    assert open_actors.split_enzymes("CYP3A4/5") == ["CYP3A4", "CYP3A5"]
    # a tail that carries its own letters takes only the prefix: 'CYP3A4/3A5', 'UGT1A1/1A9'
    assert open_actors.genes_of("CYP3A4/3A5") == ["CYP3A4", "CYP3A5"]
    assert open_actors.genes_of("UGT1A1/1A9") == ["UGT1A1", "UGT1A9"]


def test_the_cyp3a_family_meets_the_cyp3a4_5_rows_of_the_same_tables():
    # the FDA's clinical index tables say CYP3A where its in-vitro tables say CYP3A4/5
    assert open_actors.genes_of("CYP3A") == ["CYP3A4", "CYP3A5"]
    assert open_actors.genes_of("CYP3A4/5") == open_actors.genes_of("CYP3A")


def test_a_family_that_names_no_member_is_still_kept_verbatim():
    assert open_actors.genes_of("Cytochrome P450s") == ["Cytochrome P450s"]
    assert open_actors.genes_of("P450") == ["P450"]


def test_fda_rows_split_a_list_cell_and_keep_its_wording():
    payload = {"url": "https://fda.example/ddi", "rows": [
        {"drug": "Midazolam", "actor": "CYP3A", "gene": "CYP3A", "role": "substrate",
         "setting": "clinical", "strength": None, "table": "2-1", "kind": "enzyme"},
        {"drug": "Itraconazole", "actor": "CYP3A4/5", "gene": "CYP3A4/5", "role": "inhibitor",
         "setting": "in vitro", "strength": None, "table": "1-2", "kind": "enzyme"}]}
    rows = open_actors._fda_rows(payload, {"midazolam": "midazolam", "itraconazole": "itraconazole"})
    assert [(r[0], r[1], r[4]) for r in rows] == [
        ("midazolam", "CYP3A4", "substrate"), ("midazolam", "CYP3A5", "substrate"),
        ("itraconazole", "CYP3A4", "inhibitor"), ("itraconazole", "CYP3A5", "inhibitor")]
    # the cell's own wording stays in the source, so the row still says what the FDA printed
    assert rows[0][6] == "FDA table 2-1 (clinical) [CYP3A]"
    assert rows[2][6] == "FDA table 1-2 (in vitro) [CYP3A4/5]"
    # the victim's substrate gene and the perpetrator's inhibitor gene are now the same string
    assert {r[1] for r in rows if r[0] == "midazolam"} == {r[1] for r in rows if r[0] == "itraconazole"}


# ── the rows ───────────────────────────────────────────────────────────────────────────────

FDA_PAYLOAD = {"url": "https://fda.example/ddi", "rows": [
    {"drug": "Clopidogrel", "actor": "CYP2B6", "gene": "CYP2B6", "role": "inhibitor",
     "setting": "in vitro", "strength": None, "table": "1-2", "kind": "enzyme"},
    {"drug": "unknown-drug", "actor": "CYP1A2", "gene": "CYP1A2", "role": "substrate",
     "setting": "clinical", "strength": None, "table": "2-1", "kind": "enzyme"}]}
TARGETS = {"CHEMBL2001": {"organism": "Homo sapiens", "gene": "P2RY12", "genes": ["P2RY12"],
                          "uniprot": "Q9H244", "pref_name": "P2Y purinoceptor 12"},
           "CHEMBL1075091": {"organism": "Hepatitis B virus", "gene": "HBcAg",
                             "genes": ["HBcAg"], "uniprot": "Q03732"}}


def test_fda_rows_match_by_name_and_name_the_table():
    rows = open_actors._fda_rows(FDA_PAYLOAD, {"clopidogrel": "clopidogrel"})
    assert rows == [("clopidogrel", "CYP2B6", None, "enzyme", "inhibitor", "fda_ddi",
                     "FDA table 1-2 (in vitro)", "https://fda.example/ddi")]


def test_chembl_metabolism_rows_match_by_chembl_id_and_split_enzyme_pairs():
    payload = {"chembl_db_version": "ChEMBL_37", "rows": [
        {"drug_chembl_id": "CHEMBL1771", "enzyme_name": "CYP3A4/CYP2C19",
         "organism": "Homo sapiens", "target_chembl_id": None},
        {"drug_chembl_id": "CHEMBL999", "enzyme_name": "CYP3A4", "organism": "Homo sapiens"},
        {"drug_chembl_id": "CHEMBL1771", "enzyme_name": None, "organism": "Homo sapiens"}]}
    rows = open_actors._chembl_metabolism_rows(payload, {}, {"CHEMBL1771": "clopidogrel"})
    assert [(r[1], r[4], r[5]) for r in rows] == [("CYP3A4", "substrate", "chembl_metabolism"),
                                                  ("CYP2C19", "substrate", "chembl_metabolism")]
    assert rows[0][6] == "ChEMBL_37 metabolism"


def test_chembl_mechanism_rows_keep_human_targets_only():
    payload = {"chembl_db_version": "ChEMBL_37", "rows": [
        {"parent_molecule_chembl_id": "CHEMBL1771", "target_chembl_id": "CHEMBL2001",
         "action_type": "ANTAGONIST", "mechanism_of_action": "P2Y12 antagonist"},
        {"parent_molecule_chembl_id": "CHEMBL1771", "target_chembl_id": "CHEMBL1075091",
         "action_type": "INHIBITOR", "mechanism_of_action": "Core antigen inhibitor"}]}
    rows = open_actors._chembl_mechanism_rows(payload, TARGETS, {"CHEMBL1771": "clopidogrel"})
    assert [(r[1], r[2], r[3], r[4]) for r in rows] == [("P2RY12", "Q9H244", "target", "target")]


def test_published_is_empty_in_the_local_build(monkeypatch):
    monkeypatch.setenv(pp.ENV, pp.LOCAL)
    open_actors.by_slug.cache_clear()
    assert open_actors.published() == {}
    monkeypatch.setenv(pp.ENV, pp.PUBLIC)
    assert open_actors.published() is open_actors.by_slug()


def test_drug_rows_carry_the_hand_table_tissue(monkeypatch, tmp_path):
    monkeypatch.setenv(pp.ENV, pp.PUBLIC)
    monkeypatch.setattr(open_actors, "by_slug", lambda: {
        "clopidogrel": [("CYP2C19", None, "enzyme", "substrate", "fda_ddi", "FDA table 2-1", "u"),
                        ("ZZZ9", None, "enzyme", "substrate", "fda_ddi", "FDA table 2-1", "u")]})
    rows = open_actors.drug_rows("clopidogrel")
    mapped = [r for r in rows if r["actor"] == "CYP2C19"]
    assert mapped and all(r["tissue"] for r in mapped) and mapped[0]["process"] == "metabolism"
    unmapped = [r for r in rows if r["actor"] == "ZZZ9"]
    assert unmapped == [{"drug": "clopidogrel", "process": "metabolism", "tissue": None,
                         "uberon": None, "cell": None, "actor": "ZZZ9", "actor_kind": "enzyme",
                         "uniprot": None, "role": "substrate", "evidence": "fda_ddi",
                         "source": "FDA table 2-1", "url": "u"}]


def test_a_missing_snapshot_leaves_the_build_without_rows(monkeypatch, tmp_path):
    monkeypatch.setenv(pp.ENV, pp.PUBLIC)
    monkeypatch.setattr(fda_ddi, "latest", lambda *a, **k: {})
    from pharmacolib.inputs import chembl
    monkeypatch.setattr(chembl, "latest", lambda *a, **k: {})
    monkeypatch.setattr(open_actors, "kb_index", lambda: ({}, {}))
    open_actors.by_slug.cache_clear()
    assert open_actors.by_slug() == {}
    open_actors.by_slug.cache_clear()


def test_drug_sites_adds_the_open_rows_in_the_public_build(monkeypatch):
    from pharmacolib import adme_sites as adme
    monkeypatch.setenv(pp.ENV, pp.PUBLIC)
    monkeypatch.setattr(open_actors, "by_slug", lambda: {
        "a": [("CYP2C19", None, "enzyme", "substrate", "fda_ddi", "FDA table 2-1 (clinical)", "u")]})
    monkeypatch.setattr(adme.paths, "find_drug_dir",
                        lambda d: __import__("pathlib").Path("/nonexistent") / f"drug_{d}")
    monkeypatch.setattr(adme.paths, "load_manifest", lambda d: {})
    rows = adme.drug_sites("a", harvest={})
    assert [(r["actor"], r["role"], r["evidence"], r["process"]) for r in rows if r["tissue"] == "liver"] \
        == [("CYP2C19", "substrate", "fda_ddi", "metabolism")]
