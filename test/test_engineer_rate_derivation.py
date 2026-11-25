import re

import pytest

from pharmacolib.pk import engineer_agent as ea
from pharmacolib.pk import reviewer_agent as ra


def _record(*, apparent=True):
    volume_id, volume_name, volume = (("Q76", "V/F", 82.38) if apparent
                                      else ("Q61", "V", 82.38))
    return {
        "stem": "Baklouti_2026",
        "measured_compound": "amoxicillin",
        "parameterization": "apparent" if apparent else "mechanistic",
        "topology_template": "1C",
        "parameters": [
            {"parameter_id": "Q49", "name": "ka", "value": 0.17,
             "value_si": 0.17 / 3600, "unit_verbatim": "h−1", "dimension_ok": True,
             "compound": "amoxicillin", "source": ["table:ka"]},
            {"parameter_id": volume_id, "name": volume_name, "value": volume,
             "value_si": volume * 1e-3, "unit_verbatim": "L", "dimension_ok": True,
             "compound": "amoxicillin", "source": ["table:volume"]},
            {"parameter_id": "Q47", "name": "Ke", "value": 0.31,
             "value_si": 0.31 / 3600, "unit_verbatim": "h−1", "dimension_ok": True,
             "compound": "amoxicillin", "source": ["table:ke"]},
        ],
    }


def test_apparent_ke_times_v_over_f_derives_cl_over_f_for_model():
    art = ea.ModelArtifacts(drug="amoxicillin", stem="Baklouti_2026",
                            population="reference", record=_record())

    mo, defaulted = ea.render_model_body(art, model_name="Amox_Baklouti")

    derived = next(p for p in art.record["parameters"]
                   if p.get("link_method") == "deterministic_derived")
    expected_si = (0.31 / 3600) * (82.38e-3)
    assert derived["parameter_id"] == "Q27"
    assert derived["value"] == pytest.approx(0.31 * 82.38)
    assert derived["value_si"] == pytest.approx(expected_si)
    assert derived["derivation"]["formula"] == "Ke × V/F = CL/F"
    assert derived["derivation"]["input_parameter_ids"] == ["Q47", "Q76"]
    assert "Cl" not in defaulted
    assert "Cl = Cl_ref" in mo
    emitted = re.search(r"parameter Real Cl_ref = ([^ ]+)", mo)
    assert emitted and float(emitted.group(1)) == pytest.approx(expected_si)

    deviation = ea.deviation_report(art, defaulted)
    assert deviation["derived_parameters"][0]["formula"] == "Ke × V/F = CL/F"
    check = next(c for c in ra.check_construction_consistency(art.record, mo, deviation, {})
                 if c["id"] == "T3_derived_parameters")
    assert check["status"] == "pass"


def test_mechanistic_ke_times_v_derives_true_clearance():
    art = ea.ModelArtifacts(drug="amoxicillin", stem="Baklouti_2026",
                            population="reference", record=_record(apparent=False))
    mo, defaulted = ea.render_model_body(art, model_name="Amox_Baklouti")

    derived = next(p for p in art.record["parameters"]
                   if p.get("link_method") == "deterministic_derived")
    assert derived["parameter_id"] == "Q22"
    assert derived["value"] == pytest.approx(0.31 * 82.38)
    assert derived["derivation"]["formula"] == "Ke × V = CL"
    assert "Cl" not in defaulted
    assert "Cl = Cl_ref" in mo


@pytest.mark.parametrize(
    "mutate",
    [
        lambda r: r.update(topology_template="2C"),
        lambda r: r["parameters"][1].update(compound="different drug"),
        lambda r: r["parameters"][2].update(dimension_ok=False),
        lambda r: r["parameters"].append(
            {"parameter_id": "Q27", "name": "CL/F", "value": 20,
             "value_si": 20 / 3.6e6, "dimension_ok": True,
             "compound": "amoxicillin"}),
    ],
)
def test_rate_derivation_refuses_unsupported_or_ambiguous_inputs(mutate):
    record = _record()
    mutate(record)

    assert ea._derive_kel_clearance(record) is record


# ── the same identity from a terminal HALF-LIFE (kel = ln2 / t½z) ─────────────────────────
def _half_life_record(*, apparent=True, half_life_id="Q57"):
    """A paper that reports a volume and a terminal half-life and NO clearance.

    alfentanil Meistelman_1987 exactly: V/F and t½z, no CL anywhere, so Cl rendered from the
    library stand-in (1e-7 m3/s) and the model was quarantined as missing its core. Toxicology
    reports a biological half-life as a matter of course, so every such record stopped there.
    """
    volume_id, volume_name = ("Q76", "V/F") if apparent else ("Q61", "V")
    return {
        "stem": "Meistelman_1987",
        "measured_compound": "alfentanil",
        "parameterization": "apparent" if apparent else "mechanistic",
        "topology_template": "1C",
        "parameters": [
            {"parameter_id": volume_id, "name": volume_name, "value": 20.0,
             "value_si": 20.0e-3, "unit_verbatim": "L", "dimension_ok": True,
             "compound": "alfentanil", "source": ["table:volume"]},
            {"parameter_id": half_life_id, "name": "t1/2z", "value": 2.0,
             "value_si": 7200.0, "unit_verbatim": "h", "dimension_ok": True,
             "compound": "alfentanil", "source": ["table:thalf"]},
        ],
    }


def test_terminal_half_life_and_volume_derive_a_clearance():
    import math
    art = ea.ModelArtifacts(drug="alfentanil", stem="Meistelman_1987",
                            population="reference", record=_half_life_record())
    _mo, defaulted = ea.render_model_body(art, model_name="Alf_Meistelman")
    derived = next(p for p in art.record["parameters"]
                   if p.get("link_method") == "deterministic_derived")
    assert derived["parameter_id"] == "Q27"                       # apparent → CL/F
    assert derived["value_si"] == pytest.approx(math.log(2) / 7200.0 * 20.0e-3)
    assert derived["derivation"]["formula"] == "ln2/t½z × V/F = CL/F"
    assert derived["derivation"]["method"] == "terminal_half_life_times_volume"
    assert derived["derivation"]["input_parameter_ids"] == ["Q57", "Q76"]
    assert "Cl" not in defaulted                                  # no longer the stand-in


def test_mechanistic_half_life_derives_a_true_clearance():
    art = ea.ModelArtifacts(drug="alfentanil", stem="Meistelman_1987", population="reference",
                            record=_half_life_record(apparent=False))
    ea.render_model_body(art, model_name="Alf_Meistelman")
    derived = next(p for p in art.record["parameters"]
                   if p.get("link_method") == "deterministic_derived")
    assert derived["parameter_id"] == "Q22"
    assert derived["derivation"]["formula"] == "ln2/t½z × V = CL"


@pytest.mark.parametrize("half_life_id", ["Q60", "Q89"])
def test_multicompartment_terminal_phases_are_refused(half_life_id):
    """t½β and t½γ are the terminal phases of a MULTICOMPARTMENT fit. Treating one as central
    elimination is the reinterpretation _derive_kel_clearance is contracted not to make."""
    art = ea.ModelArtifacts(drug="alfentanil", stem="Meistelman_1987", population="reference",
                            record=_half_life_record(half_life_id=half_life_id))
    _mo, defaulted = ea.render_model_body(art, model_name="Alf_Meistelman")
    assert not any(p.get("link_method") == "deterministic_derived"
                   for p in art.record["parameters"])
    assert "Cl" in defaulted


def test_a_reported_clearance_still_wins_over_the_half_life():
    rec = _half_life_record()
    rec["parameters"].append(
        {"parameter_id": "Q27", "name": "CL/F", "value": 9.0, "value_si": 9.0 / 3.6e6,
         "unit_verbatim": "L/h", "dimension_ok": True, "compound": "alfentanil",
         "source": ["table:cl"]})
    art = ea.ModelArtifacts(drug="alfentanil", stem="Meistelman_1987",
                            population="reference", record=rec)
    ea.render_model_body(art, model_name="Alf_Meistelman")
    assert not any(p.get("link_method") == "deterministic_derived"
                   for p in art.record["parameters"])


def test_a_half_life_with_no_volume_derives_nothing():
    rec = _half_life_record()
    rec["parameters"] = [p for p in rec["parameters"] if p["parameter_id"] == "Q57"]
    art = ea.ModelArtifacts(drug="alfentanil", stem="Meistelman_1987",
                            population="reference", record=rec)
    _mo, defaulted = ea.render_model_body(art, model_name="Alf_Meistelman")
    assert not any(p.get("link_method") == "deterministic_derived"
                   for p in art.record["parameters"])
    assert "Cl" in defaulted and "Vd" in defaulted
