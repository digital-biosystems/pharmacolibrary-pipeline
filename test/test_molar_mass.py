"""Molar masses: looked up (DrugBank → paper → PubChem by the paper's full name), never guessed;
set on the templates (MM / MW / MW_m*); carried to the simulator per observable."""
import copy
import json

import pytest

from pharmacolib.export import fmu
from pharmacolib.pk import engineer_agent as ea
from pharmacolib.pk import molar_mass as mm

MANIFEST = {"generic_name": "clopidogrel", "molecular_weight": "321.822", "drugbank_id": "DB00758",
            "synonyms": ["Clopidogrelum"]}
PUBCHEM = {"clopidogrel active metabolite": [{"cid": 10066813, "g_per_mol": 355.8,
                                              "title": "thiol", "formula": "C16H18ClNO4S"}],
           "calcium": [{"cid": 5460341, "g_per_mol": 40.08, "title": "Calcium", "formula": "Ca"}]}


@pytest.fixture(autouse=True)
def offline(monkeypatch):
    monkeypatch.setattr(mm, "_manifest", lambda drug: (dict(MANIFEST) if drug == "clopidogrel"
                                                       else {}, None))
    monkeypatch.setattr(mm, "candidates", lambda q, cache=None, network=False, limit=6:
                        PUBCHEM.get(mm._norm(q), []))


class Backend:
    """First call: the paper's names for the metabolites; second: the PubChem entry choice
    (the first candidate of each, as a model reading the formulas would)."""
    def __init__(self, answers, pick=True):
        self.answers, self.pick, self.users = answers, pick, []

    def complete_json(self, system, user, schema):
        self.users.append(user)
        if "picks" in schema["properties"]:
            import re
            n = [int(x) for x in re.findall(r"^(\d+)\. ", user, re.M)]
            cids = [int(x) for x in re.findall(r"CID (\d+):", user)]
            return json.dumps({"picks": [{"n": i, "cid": cids[0] if self.pick else 0,
                                          "reason": "formula fits"} for i in n]})
        return json.dumps({"compounds": self.answers})


def _rec():
    return {"metabolites": [{"name": "H4", "formed_from": "clopidogrel"},
                            {"name": "CA", "formed_from": "clopidogrel"}],
            "parameters": [{"parameter_id": "Q22", "value_si": 1e-3}]}


def test_parent_from_drugbank_metabolite_by_full_name_not_label():
    rec = _rec()
    flags = mm.resolve("clopidogrel", rec, make_backend_fn=lambda: Backend([
        {"n": 1, "full_name": "clopidogrel active metabolite", "mw": None, "evidence": "H4 …"},
        {"n": 2, "full_name": "", "mw": None, "evidence": ""}]))
    got = rec["molar_masses"]
    assert got["clopidogrel"]["source"] == "drugbank" and got["clopidogrel"]["g_per_mol"] == 321.822
    assert got["H4"]["source"] == "pubchem" and got["H4"]["g_per_mol"] == 355.8
    assert "CA" not in got and any("'CA'" in f for f in flags)      # undefined label: no guess


def test_paper_stated_value_wins_and_implausible_pubchem_is_refused():
    rec = _rec()
    flags = mm.resolve("clopidogrel", rec, make_backend_fn=lambda: Backend([
        {"n": 1, "full_name": "x", "mw": 355.8, "evidence": "H4 (MW 355.8)"},
        {"n": 2, "full_name": "calcium", "mw": None, "evidence": "CA"}]))
    assert rec["molar_masses"]["H4"]["source"] == "paper"
    assert "CA" not in rec["molar_masses"]
    assert any("no plausible PubChem entry for 'CA'" in f for f in flags)   # calcium never offered


def test_no_backend_touches_no_metabolite():
    rec = _rec()
    mm.resolve("clopidogrel", rec, make_backend_fn=None)
    assert set(rec["molar_masses"]) == {"clopidogrel"}


def test_transcribed_mw_row_is_the_papers_value():
    rec = _rec()
    rec["parameters"].append({"parameter_id": "Q374", "compound": "CA", "value": "307.8",
                              "value_si": 0.3078, "label_verbatim": "MW"})
    mm.resolve("clopidogrel", rec, make_backend_fn=None)
    assert rec["molar_masses"]["CA"] == pytest.approx(
        {"g_per_mol": 307.8, "source": "paper", "evidence": "MW = 307.8"})


def test_kg_per_mol_falls_back_to_the_manifest_for_the_parent_only():
    assert mm.kg_per_mol({}, None, "clopidogrel") == pytest.approx(0.321822)
    assert mm.kg_per_mol({}, "Clopidogrelum", "clopidogrel") == pytest.approx(0.321822)
    assert mm.kg_per_mol({}, "H4", "clopidogrel") == 0.0
    assert mm.kg_per_mol({"molar_masses": {"h4": {"g_per_mol": 355.8}}}, "H4",
                         "clopidogrel") == pytest.approx(0.3558)


def test_engineer_sets_template_molar_masses():
    from test_engineer_3m import CLOP
    rec = copy.deepcopy(CLOP)
    rec["molar_masses"] = {"H4": {"g_per_mol": 355.8, "source": "pubchem"},
                           "CA": {"g_per_mol": 307.8, "source": "pubchem"}}
    art = ea.ModelArtifacts(drug="clopidogrel", stem="S", population="reference", record=rec)
    mo, _ = ea._render_3m(art, model_name="M")
    assert "MW = 0.321822" in mo and "MW_m1 = 0.3558" in mo and "MW_m2 = 0.3078" in mo
    assert "molar_masses" in mo                                  # model card row

    one = {"measured_compound": "clopidogrel", "topology_template": "1C",
           "parameters": [{"parameter_id": "Q22", "value_si": 1e-4},
                          {"parameter_id": "Q61", "value_si": 0.05}]}
    art = ea.ModelArtifacts(drug="clopidogrel", stem="S", population="p", record=one)
    mo, _ = ea._render_mammillary(art, model_name="M")
    assert "MM = 0.321822" in mo


def test_payload_molar_masses_per_observable():
    assert fmu.molar_masses({"MM": 0.3}, ["C_central"]) == {"C_central": 0.3}
    assert fmu.molar_masses({"MW": 0.32, "MW_m1": 0.36}, ["C_central", "C_M1", "C_M2"]) == \
        {"C_central": 0.32, "C_M1": 0.36}
    assert fmu.molar_masses({"Cl": 1e-5}, ["central.C"]) == {}


def test_the_llm_may_reject_every_candidate():
    rec = _rec()
    b = Backend([{"n": 1, "full_name": "clopidogrel active metabolite", "mw": None,
                  "evidence": "H4"}, {"n": 2, "full_name": "", "mw": None, "evidence": ""}],
                pick=False)
    flags = mm.resolve("clopidogrel", rec, make_backend_fn=lambda: b)
    assert "H4" not in rec["molar_masses"]
    assert any("none of 1 PubChem candidate" in f for f in flags)
    assert "C16H18ClNO4S" in b.users[1]                        # the model saw the formula


def test_the_chosen_entry_keeps_its_cid_and_formula():
    rec = _rec()
    mm.resolve("clopidogrel", rec, make_backend_fn=lambda: Backend([
        {"n": 1, "full_name": "clopidogrel active metabolite", "mw": None, "evidence": "H4"},
        {"n": 2, "full_name": "", "mw": None, "evidence": ""}]))
    h4 = rec["molar_masses"]["H4"]
    assert h4["pubchem_cid"] == 10066813 and h4["formula"] == "C16H18ClNO4S"


# ── default dose: paper → dose-power reference → WHO ATC DDD → library default ────────────
def test_default_dose_falls_back_to_the_atc_ddd_for_the_route(tmp_path, monkeypatch):
    import yaml
    from pharmacolib import paths
    from pharmacolib.pk import doses
    d = tmp_path / "drug_x"
    (d / "sources").mkdir(parents=True)
    (d / "sources" / "atc.yaml").write_text(yaml.safe_dump([
        {"atc_code": "A01", "ddd": "1.5", "uom": "g", "adm_r": "O"},
        {"atc_code": "A02", "ddd": "750", "uom": "mg", "adm_r": "O"},
        {"atc_code": "A01", "ddd": "20", "uom": "mg", "adm_r": "P"}]))
    monkeypatch.setattr(paths, "find_drug_dir", lambda n: d if n in ("x", "drug_x") else None)
    assert doses.default_dose({}, "x", iv=False) == (750.0, "WHO ATC DDD 750 mg oral (A02)")
    assert doses.default_dose({}, "x", iv=True)[0] == 20.0
    assert doses.default_dose({"doses": {"values_mg": [5.0, 10.0]}}, "x", iv=False) == (5.0, "paper")
    ref = {"bioavailability": {"value_expression": "(Dose/30)**0.2"}}
    assert doses.default_dose(ref, "x", iv=False)[0] == 30.0
    assert doses.default_dose({}, "nodrug", iv=False) == (100.0, "library default")
    assert doses.default_dose({}, "nodrug", iv=True) == (10.0, "library default")


def test_a_dimer_or_two_to_one_salt_is_not_a_metabolite():
    from pharmacolib.pk.molar_mass import multi_molecule
    assert multi_molecule("C66H70F2N4O10", "C33H35FN2O5")          # 2 × atorvastatin
    assert not multi_molecule("C33H33FN2O4", "C33H35FN2O5")        # the lactone
    assert not multi_molecule("C2H4O2", "C33H35FN2O5")             # small, even counts
    assert not multi_molecule("C10H12N2O2", "C20H24N2O2")          # half-size fragment
