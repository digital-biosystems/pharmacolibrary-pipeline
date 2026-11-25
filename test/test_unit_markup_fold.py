"""Units a transcription wraps in markup or words are folded to a spelling pint reads
(tg-* run logs, 2026-11-18/19: `cc. per min.`, `h<sup>-1</sup>`, `ng•h/mL`, `mg/24hr` were unparsed)."""
import pytest

from pharmacolib.pk import scholarv2 as v2

TIME, VOL = "1 / [time]", "[length] ** 3 / [time]"


@pytest.mark.parametrize("raw,canon", [
    ("L/h/m<sup>2</sup>", "l/h/m2"),
    ("h<sup>-1</sup>", "1/h"),
    ("ng\\xa0ml<sup>-1</sup>", "ng/ml"),
    ("ng•h/mL", "ng·h/ml"),
    ("ml per min", "ml/min"),
    ("milliliters per minute", "ml/min"),
    ("cc. per min.", "ml/min"),
    ("mg/kg body weight", "mg/kg"),
    ("l/kg bwt", "l/kg"),
    ("mg/kg/24hr", "mg/kg/day"),
    ("mg/24hr", "mg/day"),
    ("mL/min per kilogram", "ml/min/kg"),
    ("ml/h per kg body weight", "ml/h/kg"),
    ("h‐1", "1/h"),                      # U+2010 hyphen
])
def test_markup_and_words_fold_to_a_canonical_unit(raw, canon):
    assert v2._prenormalize_unit(raw) == canon
    assert v2._unit_pint_dim(raw) is not None


def test_reference_weight_and_percent_forms_are_untouched():
    # 'per 70 kg' keeps its reference weight; 'per cent' stays a percentage
    assert v2._prenormalize_unit("L/h per 70 kg") == "l/h/70kg"
    assert v2._prenormalize_unit("per cent") == "%"
    assert v2._prenormalize_unit("mg/kg") == "mg/kg"


def test_a_non_unit_stays_unparsed():
    # no unit is invented for prose or a bare number
    for junk in ("null", "fold", "d = days, h = hours, m = minutes", "Oosten et al., 2017"):
        assert v2._unit_pint_dim(junk) is None
