"""The screen files an exposure/outcome paper without a model call (tg-* logs: 13 groups)."""
import pytest

from pharmacolib import paths
from pharmacolib.pk import screen

OUTCOME = ("Cohort study of incidence of neuropathy in workers. " * 20)
KINETIC = ("Urinary excretion half-life of the metabolite in exposed workers. " * 10)


def test_on_in_toxin_mode_and_off_for_drugs(monkeypatch):
    monkeypatch.delenv("PK_SCREEN_VOCAB_GATE", raising=False)
    monkeypatch.setattr(paths, "toxin_mode", lambda: True)
    assert screen._no_quantity_terms(OUTCOME)
    monkeypatch.setattr(paths, "toxin_mode", lambda: False)
    assert screen._no_quantity_terms(OUTCOME) is None


def test_env_overrides_the_default(monkeypatch):
    monkeypatch.setattr(paths, "toxin_mode", lambda: True)
    monkeypatch.setenv("PK_SCREEN_VOCAB_GATE", "0")
    assert screen._no_quantity_terms(OUTCOME) is None
    monkeypatch.setattr(paths, "toxin_mode", lambda: False)
    monkeypatch.setenv("PK_SCREEN_VOCAB_GATE", "1")
    assert screen._no_quantity_terms(OUTCOME)


@pytest.mark.parametrize("text", [
    KINETIC, "CYP2D6 genotype and response", "LD50 in rats", "tissue distribution in sheep",
    "Biodistribution of the compound", "serum concentration after dosing",
    "blood-gas partition coefficient",
])
def test_a_quantity_word_passes(monkeypatch, text):
    monkeypatch.setenv("PK_SCREEN_VOCAB_GATE", "1")
    assert screen._no_quantity_terms(text) is None
