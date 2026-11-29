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
