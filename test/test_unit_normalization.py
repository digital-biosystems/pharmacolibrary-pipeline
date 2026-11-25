import pytest

from pharmacolib.pk import scholarv2 as sv


@pytest.mark.parametrize(
    ("value", "verbatim", "pclass", "expected_si"),
    [
        (2, "minutes", "time", 120.0),
        (2, "days", "time", 172800.0),
        (1, "perhour", "rate", 1 / 3600),
        (1, "per day", "rate", 1 / 86400),
        (60, "microliter/min", "clearance", 1e-9),
        (30, "milliliters/minute/kg", "clearance", 30e-6 / 60 * 70),
        (6.1, "liters/h", "clearance", 6.1e-3 / 3600),
        (1, "ml/minperkg", "clearance", 1e-6 / 60 * 70),
        (2, "ml.min", "clearance", 2e-6 / 60),
        (1, "lmin-/kg", "clearance", 1e-3 / 60 * 70),
    ],
)
def test_supported_unit_spellings_convert_to_si(value, verbatim, pclass, expected_si):
    canonical, value_si, ok = sv.canonicalize_unit(value, verbatim, pclass)

    assert ok
    assert canonical == {"time": "h", "rate": "1/h", "clearance": "L/h"}[pclass]
    assert value_si == pytest.approx(expected_si)


@pytest.mark.parametrize("verbatim", ["ml", "mg/L", "1/h", "fold", "n=170"])
def test_wrong_dimension_or_non_unit_clearance_remains_unconverted(verbatim):
    canonical, value_si, ok = sv.canonicalize_unit(1, verbatim, "clearance")

    assert not ok
    assert value_si is None
    assert canonical == verbatim


@pytest.mark.parametrize("verbatim", ["microliter/min", "ml/minperkg"])
def test_supported_clearance_aliases_match_ontology_dimension(verbatim):
    ontology = sv._load_ontology()

    actual = sv._unit_pint_dim(sv._prenormalize_unit(verbatim))
    expected = sv._ontology_pint_dim("Q22", ontology)

    assert actual == expected
