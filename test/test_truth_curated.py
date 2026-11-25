"""A record confirmed by its paper's ground truth is shown as Curated (human-checked)."""
from types import SimpleNamespace

from pharmacolib.docs import build as B


def _a(ct):
    return SimpleNamespace(crosstruth=ct)


def test_truth_check_binds_the_record_not_the_paper():
    ct = {"Nik_2026": {"cross_check": {"reliability": "unconfirmed"}},
          "Nik_2026::base": {"cross_check": {"reliability": "confirmed"}}}
    a = _a(ct)
    assert B._truth_check(a, {"key": "Nik_2026::base", "stem": "Nik_2026",
                              "scenario": "base"})["reliability"] == "confirmed"
    # a split record never borrows the paper-level comparison
    assert B._truth_check(a, {"key": "Nik_2026::final", "stem": "Nik_2026",
                              "scenario": "final"}) == {}
    # the paper's only record ('reference') is keyed by the bare stem
    assert B._truth_check(a, {"key": "Nik_2026::reference", "stem": "Nik_2026",
                              "scenario": "reference"})["reliability"] == "unconfirmed"
