"""PD v3 deterministic checks: variability is not a parameter, the max-effect code follows the
direction, the PRU biomarker links."""
from pharmacolib.pk import scholarpd as v2pd
from pharmacolib.pk import scholarpd_v3 as v3


def _answer(direction="stimulation", emax_id="Q323"):
    p = lambda n, pid, v, u="": {"name": n, "symbol": n, "value": v, "unit": u,  # noqa: E731
                                 "parameter_id": pid, "quote": f"{n} | {v}"}
    return {"paper_class": "exposure_response", "species": "human", "PD": [{
        "response": "P2Y12 reaction unit (PRU)", "response_abbrev": "PRU", "response_unit": "",
        "response_type": "continuous", "model_family": "indirect_response_iv",
        "effect_direction": direction, "effect_form": "proportional", "equation": "",
        "model_statement": "", "driver_compound": "clopidogrel H4", "driver_unit": "ng/mL",
        "driver_kind": "concentration", "sequential_fit": "yes", "population_model": True,
        "parameters": [p("Kin", "Q327", "1.225"), p("Kout", "Q328", "0.006", "h-1"),
                       p("Emax", emax_id, "57.84"), p("EC50", "Q321", "67.32", "ng/mL"),
                       p("Hill", "Q325", "1.851"), p("baseline PRU", "Q336", "212.67"),
                       p("σ PRU", "Q315", "13.69"), p("IIV Kin", "Q312", "0.120")]}]}


def _recs(monkeypatch, ans):
    monkeypatch.setattr(v2pd, "resolve_driver", lambda *a, **k: {
        "kind": "pk_record", "driver_compound": "clopidogrel H4", "driver_unit_verbatim": "ng/mL",
        "sequential_fit": True, "pk_stem": "Jung_2024", "resolved_via": "metabolite_block"})
    text = "Kin 1.225 Kout 0.006 Emax 57.84 EC50 67.32 Hill 1.851 212.67 13.69 0.120"
    return v3.to_records("clopidogrel", "Jung_2024", ans, text, {}, model_label="t")


def test_variability_is_kept_apart_and_the_max_effect_follows_the_direction(monkeypatch):
    rec = _recs(monkeypatch, _answer())["Jung_2024::PRU"]
    ids = [p["parameter_id"] for p in rec["parameters"]]
    assert ids == ["Q327", "Q328", "Q320", "Q321", "Q325", "Q324"]
    assert [p["parameter_id"] for p in rec["variability"]] == ["Q315", "Q312"]
    assert any("Q323→Q320" in f for f in rec["interpretation_flags"])
    assert rec["parameters"][-1]["parameter_name"] == "E0"          # R0 (Q336) folded into E0
    assert rec["response"]["biomarker_id"] == "B73"


def test_inhibition_keeps_imax(monkeypatch):
    rec = _recs(monkeypatch, _answer("inhibition", "Q320"))["Jung_2024::PRU"]
    assert "Q323" in [p["parameter_id"] for p in rec["parameters"]]


def test_a_record_driven_by_another_drug_is_dropped(monkeypatch):
    names = {"clopidogrel", "plavix"}
    f = v3.other_drug_driver
    assert f("clopidogrel", {"driver_compound": "ropeginterferon alfa-2b", "kind": "conc_no_pk"},
             names) == "ropeginterferon alfa-2b"
    assert f("clopidogrel", {"driver_compound": "clopidogrel H4", "kind": "pk_record"}, names) is None
    assert f("clopidogrel", {"driver_compound": "Plavix", "kind": "dose_only"}, names) is None
    assert f("clopidogrel", {"driver_compound": "active metabolite", "kind": "not_resolved"},
             names) is None
    ans = _answer()
    ans["PD"][0]["driver_compound"] = "givinostat"
    monkeypatch.setattr(v3, "_drug_names", lambda d: names)
    monkeypatch.setattr(v2pd, "resolve_driver", lambda *a, **k: {
        "kind": "conc_no_pk", "driver_compound": "givinostat", "driver_unit_verbatim": "ng/mL",
        "sequential_fit": False, "pk_stem": None})
    assert v3.to_records("clopidogrel", "Tosca_2024", ans, "", {}, model_label="t") == {}


def test_abbreviated_metabolite_drivers_stay(monkeypatch):
    names = {"clopidogrel", "2-oxoclopidogrel"}
    for drv in ("Clop-AM", "clop-AM", "AM-H4", "M2", "2-oxo-clopidogrel"):
        assert v3.other_drug_driver("clopidogrel", {"driver_compound": drv, "kind": "conc_no_pk"},
                                    names) is None, drv
    assert v3.other_drug_driver("clopidogrel", {"driver_compound": "hematocrit",
                                                "kind": "conc_no_pk"}, names) == "hematocrit"


def test_paper_defined_abbreviation_is_the_drug():
    # bleomycin Gowda_2017: 'BLM' and 'BLM A2' were dropped as another drug's driver
    names = {"bleomycin", "4-hydroxytamoxifen"}
    text = "Bleomycin (BLM) was added. 4‑Hydroxytamoxifen (4-OHT; 7) and bleomycin (7) were compared."
    aliases = v3.defined_aliases(text, names)
    assert aliases == {"blm", "4-oht"}                    # a compound number is not an alias
    f = v3.other_drug_driver
    for drv in ("BLM", "BLM A2", "afimoxifene (4-OHT, 7)"):
        assert f("bleomycin", {"driver_compound": drv, "kind": "conc_no_pk"}, names, aliases) is None
    assert f("bleomycin", {"driver_compound": "BLM", "kind": "conc_no_pk"}, names) == "BLM"
    assert f("bleomycin", {"driver_compound": "hybrid 7", "kind": "conc_no_pk"},
             names, aliases) == "hybrid 7"


def test_unicode_hyphen_matches_the_manifest_name():
    # fluorouracil: '5‑FU' (U+2011) did not match the manifest's '5-FU'
    names = {"fluorouracil", "5-fu"}
    for drv in ("5‑FU", "C2 (5‑FU concentration in peripheral compartment)", "5–FU"):
        assert v3.other_drug_driver("fluorouracil", {"driver_compound": drv, "kind": "conc_no_pk"},
                                    names) is None, drv


def test_drugbank_metabolites_count_as_the_drug(monkeypatch):
    from pharmacolib import drugbank_metabolites as dm
    monkeypatch.setattr(dm, "_data", {"DB00675": [{"id": "DBMET1", "name": "4-Hydroxytamoxifen",
                                                   "from": "Tamoxifen"}]})
    monkeypatch.setattr(v3, "_load", lambda p: {"drugbank_id": "DB00675", "synonyms": []}
                        if p.name == "manifest.yaml" else {})
    assert "4-hydroxytamoxifen" in v3._drug_names("tamoxifen")


def test_misprinted_name_and_formula_are_the_drug(monkeypatch):
    # acepromazine Sedrish_1999 printed 'acpromazine'; ammonium chloride Maddaiah_1994's
    # driver was 'NH4Cl' (manifest Hill formula 'ClH4N'): both were dropped as another drug's
    f = v3.other_drug_driver
    monkeypatch.setattr(v3, "_drug_formula", lambda drug: None)
    monkeypatch.setattr(v3, "_manifest", lambda drug: {})
    assert f("acepromazine", {"driver_compound": "acpromazine", "kind": "conc_no_pk"},
             {"acepromazine"}) is None
    assert f("infliximab", {"driver_compound": "inflximab dose number", "kind": "dose_only"},
             {"infliximab"}) is None
    # one letter off but short, or two letters off: still another drug
    assert f("sotalol", {"driver_compound": "satalol", "kind": "conc_no_pk"},
             {"sotalol"}) == "satalol"
    assert f("prednisone", {"driver_compound": "prednisolone", "kind": "conc_no_pk"},
             {"prednisone"}) == "prednisolone"
    # a misprinted SYNONYM is not the drug's name: propanol's manifest lists 'proponol'
    assert f("propanol", {"driver_compound": "propofol", "kind": "conc_no_pk"},
             {"propanol", "proponol"}) == "propofol"
    monkeypatch.setattr(v3, "_drug_formula", lambda drug: v3._element_counts("ClH4N"))
    names = {"ammonium chloride"}
    assert f("ammonium_chloride", {"driver_compound": "NH4Cl", "kind": "dose_only"}, names) is None
    assert f("ammonium_chloride", {"driver_compound": "NaCl", "kind": "dose_only"}, names) == "NaCl"
    assert f("ammonium_chloride", {"driver_compound": "Mn", "kind": "dose_only"}, names) == "Mn"
