"""engineer_agent: PK_3M_3C / PK_3M_9C builders (Phase 2).

The clopidogrel record below carries the numbers of Pharmacolibrary's own example
(Examples/Clopidogrel/clopidogrel.mo); the model the engineer renders from it was simulated
against that example and matched to 5e-15 on parent, H4 and carboxylic acid (26 Sep)."""
import copy
import re

import pytest

from pharmacolib.pk import engineer_agent as ea


def P(pid, v, comp=""):
    return {"parameter_id": pid, "value": str(v), "value_si": v, "compound": comp}


CLOP = {
    "measured_compound": "clopidogrel", "parameterization": "mechanistic",
    "topology_template": "general_linear",
    "bioavailability": {"form": "constant", "theta": 1},
    "parameters": [P("Q63", 1.46392), P("Q64", 2.82398), P("Q22", 0.0025714666666666664),
                   P("Q30", 1.6331388888888885e-4), P("Q369", 2.3491666666666664e-4),
                   P("Q49", 0.005455555555555556), P("Q83", 705.6),
                   P("Q61", 0.05145, "H4"), P("Q22", 2.0625e-5, "H4"), P("Q45", 0.12, "H4"),
                   P("Q63", 0.01734, "CA"), P("Q64", 0.05189, "CA"),
                   P("Q30", 1.2433333333333332e-6, "CA"), P("Q22", 2.0133333333333333e-6, "CA"),
                   P("Q45", 0.84, "CA")],
    "links": [{"from": "clopidogrel", "to": "H4"}, {"from": "clopidogrel", "to": "CA"}],
    "metabolites": [{"name": "H4", "formed_from": "clopidogrel", "site": "hepatic", "n_cmt": 1},
                    {"name": "CA", "formed_from": "clopidogrel", "site": "hepatic", "n_cmt": 2}],
    "template_fit": {"template": "parent_metabolite_hepatic", "pharmacolibrary": "PK_3M_3C",
                     "reason": "test"},
}


def _render(rec):
    art = ea.ModelArtifacts(drug="clopidogrel", stem="Synthetic_2026", population="reference",
                            record=rec)
    return ea._render_3m(art, model_name="M")


def _mods(mo):
    return dict(re.findall(r"^\s+(\w+) = ([^,\n]+),?$", mo, re.M))


def test_clopidogrel_maps_like_the_library_example():
    mo, defaulted = _render(copy.deepcopy(CLOP))
    m = _mods(mo)
    cl = 0.0025714666666666664
    assert "extends Pharmacolibrary.Pharmacokinetic.Models.PK_3M_3C(" in mo
    assert float(m["Vd1"]) == float(m["Vd2"]) == 1.46392        # hepatic V = central V
    assert float(m["q1_m11"]) == pytest.approx(0.12 * cl)
    assert float(m["q1_m21"]) == pytest.approx(0.84 * cl)
    assert float(m["CL1"]) == pytest.approx(0.04 * cl)
    assert float(m["Vd2m2"]) == 0.05189 and "Vd2m1" not in m    # H4 is 1-compartment
    assert defaulted == []


def test_the_gate_and_the_dispatch():
    assert ea.three_m_template(CLOP) == "parent_metabolite_hepatic"
    rec = copy.deepcopy(CLOP)
    rec["parameters"] = [p for p in rec["parameters"] if p["compound"] != "CA"]   # CA: no V/CL
    assert ea.three_m_template(rec) is None                    # C8b gap → previous template
    art = ea.ModelArtifacts(drug="clopidogrel", stem="S", population="reference", record=CLOP)
    mo, _ = ea.render_model_body(art, model_name="M")
    assert ".PK_3M_3C(" in mo


def test_nested_fm_is_refused_not_guessed():
    # Jung_2024 reports fm1 as a share OF fm2 — the two do not split the parent's CL
    rec = copy.deepcopy(CLOP)
    for p in rec["parameters"]:
        if p["parameter_id"] == "Q45":
            p["value_si"] = 0.125 if p["compound"] == "H4" else 0.96
    assert _render(rec) is None


def test_missing_parent_clearance_is_refused():
    rec = copy.deepcopy(CLOP)
    rec["parameters"] = [p for p in rec["parameters"]
                         if not (p["parameter_id"] == "Q22" and not p["compound"])]
    assert _render(rec) is None


def test_hepatic_flow_defaults_when_not_reported():
    rec = copy.deepcopy(CLOP)
    rec["parameters"] = [p for p in rec["parameters"] if p["parameter_id"] != "Q369"]
    mo, defaulted = _render(rec)
    assert any("hepatic flow" in d for d in defaulted)


def test_central_template_with_iv_and_the_measured_metabolite_as_output():
    rec = copy.deepcopy(CLOP)
    rec["template_fit"] = {"template": "parent_metabolite_central",
                           "pharmacolibrary": "PK_3M_9C", "reason": "test"}
    rec["parameters"] = [p for p in rec["parameters"]
                         if p["parameter_id"] not in ("Q369", "Q49", "Q83")]
    rec["measured_compound"] = "CA"
    mo, _ = _render(rec)
    # IV on the template's own infusion source — no redeclare, so the shared template FMU runs it
    assert ".PK_3M_9C(" in mo and "redeclare" not in mo
    m = _mods(mo)
    assert float(m["adminMass"]) == 0 and float(m["infusionMass"]) > 0
    assert float(m["infusionDuration"]) == 600 and float(m["F"]) == 1
    assert ea.result_var_for(rec) == "C_M2"
    assert ea.result_var_for({**rec, "template_fit": {}}) == "C_central"   # not built → as before


def test_reviewer_checks_the_built_template():
    from pharmacolib.pk import reviewer_agent as ra
    import inspect
    src = inspect.getsource(ra)
    assert "three_m_template(record)" in src


def test_parent_cleared_only_by_formation_takes_the_sum():
    # brexpiprazole Frederiksen_2023_3: no parent CL, CL_BREX = CLM1 + CLM2
    rec = copy.deepcopy(CLOP)
    rec["template_fit"] = {"template": "parent_metabolite_central",
                           "pharmacolibrary": "PK_3M_9C", "reason": "test"}
    rec["parameters"] = [p for p in rec["parameters"]
                         if not (p["parameter_id"] in ("Q22", "Q369") and not p["compound"])
                         and p["parameter_id"] != "Q45"]
    rec["parameters"] += [P("Q370", 1e-5, "H4"), P("Q370", 3e-4, "CA")]
    mo, _ = _render(rec)
    m = _mods(mo)
    assert float(m["q1_m11"]) == 1e-5 and float(m["q1_m21"]) == 3e-4
    assert float(m["CL1"]) == 0.0


def test_fraction_metabolized_is_read_from_its_printed_value():
    # interpret leaves a dimensionless fm without value_si by design (Jung_2024 fm1 = 0.125)
    rec = copy.deepcopy(CLOP)
    for p in rec["parameters"]:
        if p["parameter_id"] == "Q45":
            p["value_si"] = None
    m = _mods(_render(rec)[0])
    assert float(m["q1_m11"]) == pytest.approx(0.12 * 0.0025714666666666664)


def test_a_refused_template_says_why_on_the_fallback_card():
    rec = copy.deepcopy(CLOP)
    for p in rec["parameters"]:
        if p["parameter_id"] == "Q45":
            p["value_si"] = 0.125 if p["compound"] == "H4" else 0.96     # nested fm
    art = ea.ModelArtifacts(drug="clopidogrel", stem="S", population="reference", record=rec)
    mo, _ = ea.render_model_body(art, model_name="M")
    assert ".PK_3M_" not in mo
    assert "PK_3M template not built: the formation clearances" in mo


def test_paper_iv_route_on_the_hepatic_template_enters_central():
    # PK_3M_3C with an IV paper dose: infusionMass into central (the liver is bypassed)
    rec = copy.deepcopy(CLOP)
    rec["doses"] = {"values_mg": [50.0], "route": "iv", "kind": "discrete"}
    mo, _ = _render(rec)
    m = _mods(mo)
    assert ".PK_3M_3C(" in mo and float(m["adminMass"]) == 0
    assert float(m["infusionMass"]) == 5e-05 and "ka" not in m
    from pharmacolib.export import network
    t, p, iv = network.parameters_from_mo(mo)
    net = network.network_from_params(t, p, iv=iv)
    assert iv and net["dose_into"] == "central" and net["dose"] == 50.0


def test_prune_exports_never_deletes_a_curated_exemplars_files(tmp_path, monkeypatch):
    from pharmacolib.pk import bundle
    root = tmp_path / "models"
    (root / "fmu_params").mkdir(parents=True)
    keep_me = root / "fmu_params" / "Clopidogrel_Jung2024_params.json"
    stale = root / "fmu_params" / "Clopidogrel_Old2020_reference_params.json"
    keep_me.write_text("{}"); stale.write_text("{}")
    monkeypatch.setattr(bundle, "models_root", lambda drug: root)
    monkeypatch.setattr(bundle, "curated_ids", lambda drug: ["Clopidogrel_Jung2024"])
    gone = bundle.prune_exports("clopidogrel", [])
    assert keep_me.is_file() and not stale.is_file() and gone == [stale]


def test_prune_orphan_exports_keeps_only_what_a_mo_backs(tmp_path, monkeypatch):
    from pharmacolib.pk import bundle
    root = tmp_path / "models"
    for sub in ("modelica", "sbml", "matlab/ode", "matlab/simbiology"):
        (root / sub).mkdir(parents=True)
    (root / "modelica" / "A_X2020_reference.mo").write_text("model")
    (root / "sbml" / "A_X2020_reference.sbml").write_text("<x/>")
    (root / "sbml" / "A_Old2010_reference.sbml").write_text("<x/>")          # no .mo
    (root / "matlab" / "ode" / "A_Old2010_reference_params.m").write_text("")
    for n in ("pk_rhs.m", "simulate_pk.m"):
        (root / "matlab" / "ode" / n).write_text("")                           # shared, no .mo backs them
    monkeypatch.setattr(bundle, "models_root", lambda drug: root)
    monkeypatch.setattr(bundle, "curated_ids", lambda drug: [])
    gone = {f.name for f in bundle.prune_orphan_exports("a")}
    assert gone == {"A_Old2010_reference.sbml", "A_Old2010_reference_params.m", "pk_rhs.m", "simulate_pk.m"}
    assert (root / "sbml" / "A_X2020_reference.sbml").is_file()
    assert not (root / "matlab").exists()
    assert bundle.model_ids("a") == ["A_X2020_reference"]
