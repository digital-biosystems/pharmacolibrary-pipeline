"""Unit → SI rules added 2026-11-03 ('unit not recognised').

Fractions, pint conversion gated on the ontology dimension, per-m² and per-70 kg units, a unit
printed in the label, half-life and random-effect links, statistic units, and the cache repair
(renormalize_units) that rolls these out without an LLM."""
import math

import pytest
import yaml

from pharmacolib.pk import engineer_agent as ea
from pharmacolib.pk import renormalize_units as ru
from pharmacolib.pk import scholarv2 as v2


def _si(value, unit, pclass, pid):
    return v2.canonicalize_unit(value, unit, pclass, pid=pid)[1]


# ── fractions ────────────────────────────────────────────────────────────────

@pytest.mark.parametrize("value,unit,pid,expected", [
    (0.43, "", "Q40", 0.43),
    (43, "%", "Q40", 0.43),
    (43, "", "Q40", 0.43),          # bounded fraction printed without a unit, above 1
    (1.3, "", "Q87", 1.3),          # Frel may exceed 1
    (150, "%", "Q45", None),        # still outside [0, 1]
])
def test_fraction_si(value, unit, pid, expected):
    got = _si(value, unit, "fraction", pid)
    assert got == pytest.approx(expected) if expected is not None else got is None


def test_fraction_without_pid_keeps_old_behaviour():
    assert v2.canonicalize_unit(43, "%", "fraction")[1] is None


# ── pint conversion gated on the ontology dimension ──────────────────────────

@pytest.mark.parametrize("pid,unit,value,expected", [
    ("Q32", "µg/mL", 10, 0.01),                 # Cmax → kg/m³
    ("Q17", "µg h/mL", 10, 36.0),               # AUC, space product
    ("Q88", "ng·h/ml", 100, 0.36),
    ("Q1", "mg/L", 2, 0.002),                   # Km
    ("Q66", "mg/h", 3.6, 1e-9),                 # Vmax (ontology dimension corrected)
    ("Q67", "min⁻¹", 0.1, 0.1 / 60),            # λ1 (ontology dimension corrected)
    ("Q83", "weeks", 1, 604800.0),
])
def test_generic_si(pid, unit, value, expected):
    pclass = v2._load_ontology() and v2._class_from_dim(
        v2._load_ontology()["dim"].get(pid, ""),
        v2._load_ontology()["id_row"][pid]["parameter_name"])
    assert _si(value, unit, pclass, pid) == pytest.approx(expected, rel=1e-9)


@pytest.mark.parametrize("pid,unit", [
    ("Q49", "h"),          # a time on a rate constant: dimension conflict, no SI
    ("Q49", "L/h"),        # 'KA (L/h)'
    ("Q32", "IU/ml"),      # international units do not convert
    ("Q32", "nmol/L"),     # molar: different dimension from the ontology's mass/volume
])
def test_no_si_when_dimension_differs(pid, unit):
    assert v2._si_generic(1.0, unit, v2._ontology_pint_dim(pid, v2._load_ontology())) is None


def test_per_m2_uses_reference_surface():
    got = _si(50, "ml/min/m2", "clearance", "Q22")
    assert got == pytest.approx(50 * 1.73 * 1e-6 / 60)


@pytest.mark.parametrize("unit", ["L/h.70 kg⁻¹", "L h⁻¹ 70 kg⁻¹", "L/h per 70 kg", "l/h/70 kg"])
def test_per_70kg_is_reference_weight_not_per_kg(unit):
    # 5 L/h per 70 kg at 70 kg is 5 L/h — the old '/kg' reading made it 350 L/h
    assert v2.canonicalize_unit(5, unit, "clearance")[1] == pytest.approx(5e-3 / 3600)


@pytest.mark.parametrize("unit,expected", [
    ("ml min-1 kg-1", "ml/min/kg"),        # min's exponent is not the reference weight
    ("L x h(-1)", "l/h"),                   # 'x' as a multiplication sign
    ("per cent", "%"),
    ("µg h/mL", "ug*h/ml"),
])
def test_prenormalize(unit, expected):
    assert v2._prenormalize_unit(unit) == expected


def test_engineer_time_words():
    assert ea._convert(2, "weeks", ea._TIME_FACTORS, warn=False) == 2 * 604800.0
    assert ea._convert(3, "minutes", ea._TIME_FACTORS, warn=False) == 180.0


# ── unit printed in the label ────────────────────────────────────────────────

@pytest.mark.parametrize("label,unit", [
    ("Ka (1/h)", "1/h"), ("F (%)", "%"), ("Qe ml/min/m2", "ml/min/m2"),
    ("Typical value of Vm (θ6, mg.h/L)", "mg.h/L"), ("CL/F", ""), ("Q/F", ""),
])
def test_unit_from_label(label, unit):
    assert v2._unit_from_label(label) == unit


# ── links ────────────────────────────────────────────────────────────────────

@pytest.mark.parametrize("label,pid", [
    ("t 1/2 beta", "Q60"), ("T 1/2 K a (h)", "Q95"), ("absorption half-life", "Q95"),
    ("t1/2,abs", "Q95"), ("elimination half-life", "Q57"), ("t½ (h)", "Q57"),
    ("ERR ADD", "Q315"), ("Var add RE", "Q315"), ("ηCL2", "Q312"),
    ("RSE of between subject variability of the elimination clearance", "Q312"),
    ("CL/F", "Q27"), ("ka", "Q49"), ("kel", "Q47"),
])
def test_links(label, pid):
    assert v2.link_parameter(label, unit="h")["parameter_id"] == pid


def test_half_life_with_unknown_qualifier_is_left_to_the_linker():
    assert v2._half_life_code(v2._norm("t1/2a")) is None


def test_ratio_codes_are_dimensionless():
    assert v2._class_from_dim("", "CL_ratio") == "fraction"


# ── cache repair ─────────────────────────────────────────────────────────────

def test_renormalize_file_repairs_a_record(tmp_path):
    f = tmp_path / "_interpretv2.yaml"
    rec = {"parameters": [
        {"parameter_id": "Q22", "parameter_name": "CL", "label_verbatim": "ERR ADD",
         "value": 0.003, "unit_verbatim": "", "value_si": None},
        {"parameter_id": "Q49", "parameter_name": "kabs", "label_verbatim": "Ka (1/h)",
         "value": 1.2, "unit_verbatim": "", "value_si": None},
        {"parameter_id": "Q47", "parameter_name": "kel", "label_verbatim": "t 1/2 beta",
         "value": 6, "unit_verbatim": "h", "value_si": None, "dimension_ok": False},
        {"parameter_id": "Q27", "parameter_name": "CL/F", "label_verbatim": "CL/F",
         "value": 25, "unit_verbatim": "%", "value_si": None},
        {"parameter_id": "Q40", "parameter_name": "Fab", "label_verbatim": "F",
         "value": 43, "unit_verbatim": "%", "value_si": None},
    ], "interpretation_flags": []}
    f.write_text(yaml.safe_dump({"Paper_2020": rec}), encoding="utf-8")
    st = ru.renormalize_file(f)
    out = yaml.safe_load(f.read_text(encoding="utf-8"))["Paper_2020"]
    by = {p["label_verbatim"]: p for p in out["parameters"]}
    assert "ERR ADD" not in by and out["residual_error"][0]["label_verbatim"] == "ERR ADD"
    assert by["Ka (1/h)"]["unit_source"] == "label"
    assert by["Ka (1/h)"]["value_si"] == pytest.approx(1.2 / 3600)
    assert by["t 1/2 beta"]["parameter_id"] == "Q60"
    assert by["t 1/2 beta"]["value_si"] == pytest.approx(6 * 3600)
    assert "CL/F" not in by                                  # '%' on a clearance: dropped
    assert by["F"]["value_si"] == pytest.approx(0.43)
    assert st["moved_random_effect"] == 1 and st["dropped_statistic"] == 1
    assert any("re-normalised" in fl for fl in out["interpretation_flags"])


# ── engineer: ka from an absorption half-life ────────────────────────────────

def test_ka_from_absorption_half_life():
    rec = {"parameterization": "apparent",
           "parameters": [{"parameter_id": "Q95", "value": 0.5, "unit_verbatim": "h",
                           "value_si": 1800.0}]}
    ab = ea.absorption_input(rec)
    assert ab["enteral"] and ab["ka_si"] == pytest.approx(math.log(2) / 1800.0)
    assert ab["derived"] and "ln2" in ab["derived"]


# ── metformin follow-up (2026-11-03): the parameters the rollout left without SI ──────────

@pytest.mark.parametrize("label,pid", [
    ("Corr ka–V/F", "Q314"),        # 'corr' folded into 'corrka' missed the word boundary
    ("w 2 CL=F", "Q312"),           # ω² read by OCR as 'w 2'
    ("w 2 ka", "Q312"),
    ("Corr. Q2 Q1", "Q314"),
])
def test_random_effect_spellings(label, pid):
    assert v2.link_parameter(label, unit="")["parameter_id"] == pid


@pytest.mark.parametrize("label", ["CL", "corrected CL", "Cortisol", "W2"])
def test_random_effect_rules_leave_plain_labels(label):
    assert v2._random_effect_kind(v2._norm(label)) is None


def test_quotient_unit_in_label():
    assert v2._unit_from_label("V1 (mg/kg)/(μg/mL)") == "(mg/kg)/(μg/mL)"
    # dose/concentration per kg is a volume per kg: 0.37 × 70 L
    assert _si(0.37, "(mg/kg)/(μg/mL)", "volume", "Q61") == pytest.approx(0.0259)


def test_truncated_unit_needs_the_code_dimension():
    vol = v2._ontology_pint_dim("Q61", v2._load_ontology())
    assert v2._truncated_unit("μg/mL", "(mg/kg)/(μg/mL)", vol)
    assert not v2._truncated_unit("L/kg", "(mg/kg)/(L/kg)", vol)      # cell unit already fits
    assert not v2._truncated_unit("h", "alpha", vol)                   # not a token run
    assert not v2._truncated_unit("μg/mL", "(mg/kg)/(μg/mL)", None)


def test_parameter_symbol_is_not_a_unit():
    assert v2._unit_from_label("TV (Tlag)") == ""
    assert v2._is_parameter_symbol("Tlag") and v2._is_parameter_symbol("F")
    for u in ("h", "L/h", "IU/mL", "%", "fold", "cells"):
        assert not v2._is_parameter_symbol(u)


@pytest.mark.parametrize("unit,pid,pclass,value,expected", [
    ("L/h/60 kg LBW", "Q27", "clearance", 55.8, 55.8e-3 / 3600),   # value at the reference
    ("L/60 kg LBW", "Q76", "volume", 558, 0.558),
    ("L/day/70 kg FFM", "Q27", "clearance", 8.64, 1e-7),
])
def test_body_size_reference_taken_as_printed(unit, pid, pclass, value, expected):
    assert _si(value, unit, pclass, pid) == pytest.approx(expected)


def test_mtt_is_a_time():
    assert _si(0.272, "h", "time", "Q81") == pytest.approx(0.272 * 3600)
    o = v2._load_ontology()
    assert v2._class_from_dim(o["dim"]["Q81"], "MTT") == "time"


def test_renormalize_symbol_and_truncated_units(tmp_path):
    f = tmp_path / "_interpretv2.yaml"
    rec = {"parameters": [
        {"parameter_id": "Q83", "parameter_name": "tlag", "label_verbatim": "TV (Tlag)",
         "value": 0.182, "unit_verbatim": "Tlag", "value_si": None},
        {"parameter_id": "Q61", "parameter_name": "V1", "label_verbatim": "V1 (mg/kg)/(μg/mL)",
         "value": 0.37, "unit_verbatim": "μg/mL", "value_si": None, "dimension_ok": False},
        {"parameter_id": "Q309", "parameter_name": "D1", "label_verbatim": "Corr ka–V/F",
         "value": 0.76, "unit_verbatim": "", "value_si": None},
    ], "interpretation_flags": []}
    f.write_text(yaml.safe_dump({"Patel_2019": rec}), encoding="utf-8")
    st = ru.renormalize_file(f)
    out = yaml.safe_load(f.read_text(encoding="utf-8"))["Patel_2019"]
    by = {p["label_verbatim"]: p for p in out["parameters"]}
    assert by["TV (Tlag)"]["unit_verbatim"] == "" and st["symbol_unit"] == 1
    v1 = by["V1 (mg/kg)/(μg/mL)"]
    assert v1["unit_verbatim"] == "(mg/kg)/(μg/mL)" and v1["dimension_ok"] is True
    assert v1["value_si"] == pytest.approx(0.0259) and st["truncated_unit"] == 1
    assert "Corr ka–V/F" not in by and out["covariance"][0]["value"] == 0.76
