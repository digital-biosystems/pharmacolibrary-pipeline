"""S33 — the review tier's second reader must be shown the paper.

_param_sentences required a parameter keyword AND a digit in the SAME sentence, and nothing
else was ever added. Over 95 review papers that was a median 2,653 characters of a 29,741-char
body, and under 1,000 for 29 % of them; amoxicillin Albanell-Fernández_2025 got 202 characters
of 59,954 — one sentence with no number in it. The reader answered honestly with nothing, and
413 of 413 backfill records were stamped 'secondary_empty': a verdict about the evidence
wearing the clothes of a verdict about the models.
"""
import pytest

from pharmacolib.pk import review_params as rp


BODY_SPLIT = ("Clearance was reduced in the elderly cohort. "
              "Mean CL/F was 21 L/h in that group. "
              "The weather in Lisbon was pleasant throughout. ")


def test_a_number_in_the_neighbouring_sentence_still_counts():
    """Reviews routinely split the claim from the number."""
    out = rp._param_sentences(BODY_SPLIT)
    assert "Clearance was reduced" in out
    assert "21 L/h" in out
    assert "Lisbon" not in out                      # unrelated prose stays out


def test_a_self_contained_sentence_still_qualifies():
    out = rp._param_sentences("The apparent clearance was 21 L/h. Unrelated text here.")
    assert "21 L/h" in out and "Unrelated" not in out


def test_the_budget_is_respected():
    body = " ".join(f"Clearance was {i} L/h." for i in range(4000))
    assert len(rp._param_sentences(body, budget=500)) <= 500


# ── the floor ──────────────────────────────────────────────────────────────────
class _FakeRoot:
    """Minimal stand-in for a TEI root: an abstract and a results section."""
    def __init__(self, abstract="", results=""):
        self.abstract, self.results = abstract, results

    def find(self, path, ns):
        return _Node(self.abstract) if "abstract" in path and self.abstract else None

    def findall(self, path, ns):
        return [_Div("Results", self.results)] if self.results else []


class _Node:
    def __init__(self, text):
        self.text = text


class _Div:
    def __init__(self, head, body):
        self._head, self._body = head, body

    def find(self, path, ns):
        return _Node(self._head)


def test_the_fallback_supplies_the_abstract_and_results(monkeypatch):
    monkeypatch.setattr(rp.v2, "_cell_text",
                        lambda n: getattr(n, "text", None) or getattr(n, "_body", ""))
    root = _FakeRoot(abstract="CL/F 21 L/h in adults.", results="Volume was 19 L.")
    out = rp._fallback_evidence(root, 6000)
    assert "ABSTRACT:" in out and "21 L/h" in out


def test_no_tei_means_no_fallback_rather_than_a_crash():
    assert rp._fallback_evidence(None, 6000) == ""


# ── evidence_mismatch ──────────────────────────────────────────────────────────
def _pool(value=21.0):
    return {"Q27": {"value": value, "unit_verbatim": "L/h", "label_verbatim": "CL/F"}}


def test_two_readers_shown_different_papers_is_not_a_verdict_about_values():
    cc = rp.compare_review(_pool(), {}, evidence=(6000, 202))["cross_check"]
    assert cc["status_effect"] == "evidence_mismatch"
    assert "not shown the same paper" in cc["note"]
    assert cc["summary"]["evidence_chars"] == {"primary": 6000, "secondary": 202}


def test_comparable_evidence_and_an_empty_reader_is_still_secondary_empty():
    cc = rp.compare_review(_pool(), {}, evidence=(6000, 5800))["cross_check"]
    assert cc["status_effect"] == "secondary_empty"
    assert "note" not in cc


def test_without_evidence_accounting_nothing_changes():
    cc = rp.compare_review(_pool(), {})["cross_check"]
    assert cc["status_effect"] == "secondary_empty"
    assert "evidence_chars" not in cc["summary"]


def test_a_real_comparison_is_unaffected_by_the_evidence_fields():
    cc = rp.compare_review(_pool(21.0), _pool(21.0), evidence=(6000, 202))["cross_check"]
    assert cc["status_effect"] == "elevate"        # values agree: the evidence note is moot
