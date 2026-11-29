"""engineer_agent refusal gate: invented peripherals, negative parameters, the Q3 mapping."""
from pharmacolib.pk import engineer_agent as ea
from pharmacolib.pk import reviewer_agent as ra

_2C = "model X\n  extends Pharmacolibrary.Pharmacokinetic.Models.PK_2C(\n    k12 = 1\n  );\nend X;\n"
_1C = "model X\n  extends Pharmacolibrary.Pharmacokinetic.Models.PK_1C_enteral(\n  );\nend X;\n"
_3M = "model X\n  extends Pharmacolibrary.Pharmacokinetic.Models.PK_3M_9C(\n  );\nend X;\n"


def test_defaulted_peripheral_of_a_2c_model_is_refused():
    # Flumequine Mevius_1990: a 2C record with no Q and no Vp
    assert ea._peripheral_defaults(["k12", "k21", "Vdp"], _2C) == ["k12", "k21", "Vdp"]
    assert ea._peripheral_defaults(["Tlag"], _2C) == []


def test_peripheral_gate_is_only_for_mammillary_templates():
    assert ea._peripheral_defaults(["k12", "Vdp"], _1C) == []
    assert ea._peripheral_defaults(["k12[M1]", "Vdp"], _3M) == []


def test_negative_rate_fraction_and_delay_are_listed(tmp_path, monkeypatch):
    # Ixazomib Gupta_2017: F, ka and Tlag bound from covariate shifts
    from pharmacolib.export import fmu
    monkeypatch.setattr(fmu, "model_parameters",
                        lambda p: {"F": -0.55, "ka": -3.0e-4, "Tlag": -5472.0, "Cl": 1e-5,
                                   "theta_cl_age": -0.3})
    out = ea._negative_parameters(tmp_path / "x.mo")
    assert [s.split("=")[0] for s in out] == ["F", "ka", "Tlag"]       # a covariate θ may be < 0


def test_q3_pairs_with_the_second_peripheral_whatever_its_row():
    ps = [{"parameter_id": "Q308", "value_si": 3.0}, {"parameter_id": "Q30", "value_si": 1.0}]
    assert [p["value_si"] for p in ea._all_by_ids(ps, ea._Q_IDS)] == [1.0, 3.0]


def test_cefiderocol_bilal_is_three_compartments_with_its_own_q3():
    rec = {"parameters": [
        {"parameter_id": "Q22", "value_si": 1.1e-3}, {"parameter_id": "Q63", "value_si": 7.78e-3},
        {"parameter_id": "Q30", "value_si": 1.7e-3}, {"parameter_id": "Q64", "value_si": 5.77e-3},
        {"parameter_id": "Q308", "value_si": 3.5e-5}, {"parameter_id": "Q77", "value_si": 7.98e-4}]}
    n, _ = ea.mammillary_compartments(rec)
    assert n == 3


def test_reviewer_quotes_the_engineer_refusal():
    st, blocking, route, _ = ra.decide([], {}, {}, quarantined=True, defaulted=["Tlag"],
                                       refusal="negative parameter value(s): F=-0.55")
    assert st == "model_quarantined" and route == "scholar"
    assert blocking == ["model_quarantined: negative parameter value(s): F=-0.55"]


def test_curator_queue_lists_engineer_refusals_first():
    from pharmacolib.docs import build_set
    entries = {"x": {"slug": "x", "name": "X", "details": [
        {"model_id": "X_A2020_reference", "label": "A_2020 · reference", "status": "Needs review",
         "internal": "model_quarantined", "xc": "disputed",
         "refused": "negative parameter value(s): F=-0.55"},
        {"model_id": "X_B2021_reference", "label": "B_2021 · reference", "status": "Needs review",
         "internal": "needs_review", "xc": "unchecked", "refused": ""}]}}
    pages = build_set.review_pages(entries)
    assert "| Refused by engineer | 1 |" in pages["review/README.md"]
    assert "negative parameter value(s): F=-0.55" in pages["review/refused.md"]
    assert "X_A2020_reference" not in pages.get("review/disputed.md", "")   # listed once


def test_engineer_refusal_reads_the_quarantined_report(tmp_path, monkeypatch):
    import json
    from pharmacolib import paths
    from pharmacolib.docs import build
    q = tmp_path / "models" / "modelica" / "_needs_review"
    q.mkdir(parents=True)
    (q / "X_A_ref.deviation.json").write_text(json.dumps({"deviations": [
        {"kind": "not_a_result", "detail": "peripheral parameter(s) ... default: Vdp"}]}))
    (q / "X_B_ref.deviation.json").write_text(json.dumps({"deviations": [
        {"kind": "defaulted_parameters", "detail": ["Cl"],
         "provenance": {"Cl": {"class": "missing_core"}}}]}))
    monkeypatch.setattr(paths, "find_drug_dir", lambda s: tmp_path)
    assert build.engineer_refusal("x", "X_A_ref").endswith("default: Vdp")
    assert build.engineer_refusal("x", "X_B_ref") == "core parameter(s) left to base-class default: Cl"
    assert build.engineer_refusal("x", "X_C_ref") == ""          # not quarantined


def _p(pid, si):
    return {"parameter_id": pid, "value_si": si}


_VC_TIERS = ({"Q63", "Q290", "Q61", "Q76"},)


def test_vp_from_vss_fills_the_one_missing_peripheral_volume():
    # Ciprofloxacin Forrest_1993: CL 17, Q 37, V 46, Vss 121 L, no Vp
    ps = [_p("Q61", 0.046), _p("Q65", 0.121), _p("Q30", 1.03e-5)]
    i, vp, note = ea.vp_from_vss(ps, None, _VC_TIERS, [None])
    assert i == 0 and abs(vp - 0.075) < 1e-12 and "121 − 46 = 75 L" in note


def test_vp_from_vss_refuses_what_it_cannot_derive_honestly():
    assert ea.vp_from_vss([_p("Q63", 1.57e-3), _p("Q65", 1.07e-3)], None, _VC_TIERS, [None]) is None
    assert ea.vp_from_vss([_p("Q290", 0.05), _p("Q65", 0.2)], None, _VC_TIERS, [None]) is None   # V1/F
    assert ea.vp_from_vss([_p("Q63", 0.05), _p("Q65", 0.2)], None, _VC_TIERS, [None, None]) is None
    assert ea.vp_from_vss([_p("Q63", 0.05)], None, _VC_TIERS, [None]) is None                     # no Vss


def test_vp_from_vss_third_compartment_subtracts_the_reported_peripheral():
    ps = [_p("Q63", 0.02), _p("Q65", 0.3)]
    i, vp, _ = ea.vp_from_vss(ps, None, _VC_TIERS, [0.1, None])
    assert i == 1 and abs(vp - 0.18) < 1e-12


def test_a_2c_label_the_parameters_do_not_fill_is_refused(monkeypatch):
    # Carteolol Ishizaki_1983: a 2C paper reporting V1, V and CL only
    monkeypatch.setattr(ea, "mammillary_compartments", lambda r: (1, "note"))
    rec = {"topology_template": "2C"}
    assert "reports no peripheral parameter" in ea.topology_refusal(rec, _1C.replace("_enteral", ""))
    monkeypatch.setattr(ea, "mammillary_compartments", lambda r: (2, None))
    assert ea.topology_refusal(rec, _2C) == ""
    assert ea.topology_refusal({"topology_template": "1C"}, _2C) == ""     # 1C label, Q reported
