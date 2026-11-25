"""A review-built record must get a second reading too.

review_params records are consolidated into _interpretv2.yaml AFTER scholarv2 has already run
and cached its cross-check, so they used to carry none at all: amoxicillin's
Albanell-Fernández_2025 showed as "reviewed — candidate" with no reader, in a group run with
the cross-check on. The second reader for these is the review extractor itself, run with the
other model — the popPK one would screen the review out and report a false disagreement.
"""
import yaml
import pytest

from pharmacolib.pk import review_params as rp
from pharmacolib.pk import scholarv2 as v2


def _review_record(cl_value):
    return [{"label_verbatim": "CL/F", "parameter_id": "Q27", "parameter_name": "apparent clearance",
             "category_id": "G01", "link_method": "exact", "value": cl_value,
             "value_expression": None, "unit_verbatim": "L/h", "is_covariate_term": False,
             "parent_parameter_verbatim": None, "compound": "amoxicillin", "source": "prose"},
            {"label_verbatim": "t1/2", "parameter_id": "Q57", "parameter_name": "terminal half-life",
             "category_id": "G01", "link_method": "exact", "value": 1.1,
             "value_expression": None, "unit_verbatim": "h", "is_covariate_term": False,
             "parent_parameter_verbatim": None, "compound": "amoxicillin", "source": "prose"}]


@pytest.fixture
def drug(tmp_path, monkeypatch):
    d = tmp_path / "drug_amoxicillin"
    (d / "papers").mkdir(parents=True)
    (d / "manifest.yaml").write_text("generic_name: amoxicillin\n", encoding="utf-8")
    monkeypatch.setattr(rp.paths, "find_drug_dir", lambda *_a, **_k: d)
    monkeypatch.setattr(rp, "papers_dir", lambda *_a, **_k: d / "papers")
    monkeypatch.setattr(v2, "papers_dir", lambda *_a, **_k: d / "papers")
    return d


def _interp(drug_dir, cl_value):
    onto = v2._load_ontology()
    model = rp.build_review_pk_model("amoxicillin", "Albanell-Fernandez_2025",
                                     _review_record(cl_value), {}, onto)
    assert model is not None
    return {"Albanell-Fernandez_2025": model,
            "Other_2020": {"stem": "Other_2020", "parameters": [],
                           "provenance": {"source": "table"}}}


def test_agreeing_second_reading_is_recorded(drug):
    interp = _interp(drug, 21.0)
    res = rp.second_cross_check_review(
        "amoxicillin", interp, primary_model="qwen3.8:27b-mtp-q8_0",
        secondary_model="gpt-oss:120b",
        secondary_records={"Albanell-Fernandez_2025": _review_record(21.0)})

    assert set(res) == {"Albanell-Fernandez_2025"}          # the fitted record is not touched
    cc = res["Albanell-Fernandez_2025"]["cross_check"]
    assert cc["tier"] == "review-secondary"
    assert cc["status_effect"] == "elevate"
    assert cc["readers"]["gpt-oss-120b"]["status_effect"] == "elevate"   # keyed by canonical model id
    assert cc["models"] == {"primary": "qwen3.8:27b-mtp-q8_0", "secondary": "gpt-oss:120b"}

    cached = yaml.safe_load((drug / "papers" / "_xcheckv2.yaml").read_text(encoding="utf-8"))
    assert "Albanell-Fernandez_2025" in cached


def test_a_different_value_is_not_confirmed(drug):
    interp = _interp(drug, 21.0)
    res = rp.second_cross_check_review(
        "amoxicillin", interp, secondary_model="gpt-oss:120b",
        secondary_records={"Albanell-Fernandez_2025": _review_record(48.0)})
    cc = res["Albanell-Fernandez_2025"]["cross_check"]
    assert cc["status_effect"] != "elevate"
    assert cc["summary"]["n_mismatch"] >= 1
    assert v2.combine_readers(cc["readers"])["verdict"] != "confirmed"


def test_an_unreadable_second_pass_is_no_opinion_not_a_verdict(drug):
    """A second reader that found nothing has not disagreed — and must never confirm."""
    interp = _interp(drug, 21.0)
    res = rp.second_cross_check_review(
        "amoxicillin", interp, secondary_model="gpt-oss:120b",
        secondary_records={"Albanell-Fernandez_2025": []})
    cc = res["Albanell-Fernandez_2025"]["cross_check"]
    assert cc["status_effect"] == "secondary_empty"
    assert cc["summary"]["n_compared"] == 0
    assert v2.combine_readers(cc["readers"])["verdict"] != "confirmed"


def test_readers_accumulate_instead_of_overwriting(drug):
    interp = _interp(drug, 21.0)
    rp.second_cross_check_review("amoxicillin", interp, secondary_model="gpt-oss:120b",
                                 secondary_records={"Albanell-Fernandez_2025": _review_record(21.0)})
    res = rp.second_cross_check_review("amoxicillin", interp, secondary_model="gpt-5.6-luna",
                                       secondary_records={"Albanell-Fernandez_2025": _review_record(48.0)})
    readers = res["Albanell-Fernandez_2025"]["cross_check"]["readers"]
    assert set(readers) == {"gpt-oss-120b", "gpt-5.6-luna"}   # the first reader survives


# ── what is compared: the VALUES, not whether a model could be rebuilt ─────────
# The first version compared the two rebuilt models, and build_review_pk_model needs a
# clearance plus a volume or a terminal half-life. A second reader that missed the half-life
# produced no model, so the verdict described the builder rather than the numbers: all four
# verdicts of the first production run (Główka_2019, Chen_2025, Yan_2026, Zhang_2025) were
# that same 'no buildable model' flag, none of them a comparison.
def _rec(pid, value, unit, label="CL/F"):
    return {"label_verbatim": label, "parameter_id": pid, "parameter_name": label,
            "category_id": "G01", "link_method": "exact", "value": value,
            "value_expression": None, "unit_verbatim": unit, "is_covariate_term": False,
            "parent_parameter_verbatim": None, "compound": "amoxicillin", "source": "prose"}


def test_values_are_compared_even_when_the_second_reading_builds_no_model():
    """One clearance each, agreeing — a verdict about the number, not about the builder."""
    out = rp.compare_review(rp._review_pool([_rec("Q27", 21.0, "L/h")]),
                            rp._review_pool([_rec("Q27", 21.0, "L/h")]))["cross_check"]
    assert out["status_effect"] == "elevate"
    assert out["summary"]["n_compared"] == 1


def test_the_same_value_in_another_unit_agrees():
    """21 L/h and 350 mL/min are one clearance; only SI comparison can see that."""
    out = rp.compare_review(rp._review_pool([_rec("Q27", 21.0, "L/h")]),
                            rp._review_pool([_rec("Q27", 350.0, "mL/min")]))["cross_check"]
    assert out["status_effect"] == "elevate"
    assert out["fields"][0]["agreement"] in ("exact", "within_tolerance")


def test_a_different_clearance_blocks():
    out = rp.compare_review(rp._review_pool([_rec("Q27", 21.0, "L/h")]),
                            rp._review_pool([_rec("Q27", 48.0, "L/h")]))["cross_check"]
    assert out["status_effect"] == "block"
    assert out["summary"]["n_mismatch"] == 1


def test_a_value_only_one_reader_found_flags_but_does_not_block():
    out = rp.compare_review(
        rp._review_pool([_rec("Q27", 21.0, "L/h"), _rec("Q57", 1.1, "h", "t1/2")]),
        rp._review_pool([_rec("Q27", 21.0, "L/h")]))["cross_check"]
    assert out["status_effect"] == "flag"
    assert [f["agreement"] for f in out["fields"] if f["path"] == "values[Q57]"] == \
           ["only_one_extracted"]


def test_a_silent_second_reading_is_not_a_disagreement():
    out = rp.compare_review(rp._review_pool([_rec("Q27", 21.0, "L/h")]), {})["cross_check"]
    assert out["status_effect"] == "secondary_empty"
    assert out["routes"] == []


def test_silence_leaves_the_record_unchecked():
    interp = {"Główka_2019": {"parameters": [], "provenance": {"source": "review-secondary"}}}
    v2._apply_cross_check_reliability(
        interp, {"Główka_2019": rp.compare_review({"Q27": {"value": 1}}, {})})
    cc = interp["Główka_2019"]["cross_check"]
    assert cc["reliability"] == "unchecked" and cc["disagreements"] == []


def test_a_differing_model_structure_is_structural():
    extra = [{"path": "model.topology_template", "primary": "1C", "secondary": "2C",
              "agreement": "mismatch", "_structural": True, "note": ""}]
    out = rp.compare_review(rp._review_pool([_rec("Q27", 21.0, "L/h")]),
                            rp._review_pool([_rec("Q27", 21.0, "L/h")]),
                            extra_fields=extra)["cross_check"]
    assert out["status_effect"] == "block"
