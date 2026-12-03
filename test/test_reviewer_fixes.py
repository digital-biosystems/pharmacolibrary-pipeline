"""Reviewer fixes R1–R6 (REVIEWER_FIXES.md): T0 subject, X1 semantics, T1 always present,
scores without misleading zeros, one status vocabulary, severity on every check."""
from pathlib import Path

import pytest
import yaml

from pharmacolib import paths, status_vocab
from pharmacolib.pk import reviewer_agent as ra
from pharmacolib.pk import review_text


def _papers(tmp_path, relevance=None, title=None, stem="Zhang_2025"):
    pdir = tmp_path / "papers"
    pdir.mkdir()
    if relevance:
        (pdir / "_pk_relevance.yaml").write_text(yaml.safe_dump({stem: relevance}), encoding="utf-8")
    if title:
        (pdir / f"{stem}_metadata.yaml").write_text(
            yaml.safe_dump({"title": title, "abstract": title}), encoding="utf-8")
    return pdir


def _secondary(stem, mc="metformin"):
    return {"stem": stem, "measured_compound": mc,
            "provenance": {"source": "review-secondary", "stem": stem}, "parameters": []}


# ── R1 ─────────────────────────────────────────────────────────────────────────
def test_t0_fails_for_a_paper_without_metadata_whose_screen_says_comedication(tmp_path):
    pdir = _papers(tmp_path, relevance={
        "verdict": "irrelevant",
        "reason": "The study focuses on clozapine pharmacokinetics; metformin is only listed "
                  "as a concomitant medication with no PK parameters reported."})
    c = ra.check_analyte_identity(_secondary("Zhang_2025"), "metformin", {"metformin"}, pdir)[0]
    assert c["status"] == "fail" and c["blocking_reason"] == "paper_subject_is_other_drug"


def test_t0_fails_for_a_quetiapine_paper_in_the_metformin_folder(tmp_path):
    pdir = _papers(tmp_path, stem="Zheng_2024",
                   title="Model-informed precision dosing of quetiapine in bipolar affective disorder",
                   relevance={"verdict": "irrelevant", "reason": "The study reports population "
                              "pharmacokinetic parameters for quetiapine, not metformin; metformin "
                              "is only listed as a concomitant medication."})
    c = ra.check_analyte_identity(_secondary("Zheng_2024"), "metformin", {"metformin"}, pdir)[0]
    assert c["status"] == "fail"


def test_t0_fails_when_the_record_measures_another_compound_and_the_screen_agrees(tmp_path):
    pdir = _papers(tmp_path, stem="X_2020", relevance={"verdict": "irrelevant", "reason": "other topic"})
    rec = {"stem": "X_2020", "measured_compound": "clozapine", "parameters": []}
    c = ra.check_analyte_identity(rec, "metformin", {"metformin"}, pdir)[0]
    assert c["status"] == "fail" and "clozapine" in c["note"]


def test_t0_does_not_reject_on_a_different_name_alone(tmp_path):
    pdir = _papers(tmp_path, stem="X_2020")
    rec = {"stem": "X_2020", "measured_compound": "FSH", "parameters": []}
    assert ra.check_analyte_identity(rec, "follitropin", {"follitropin"}, pdir)[0]["status"] == "pass"


def test_t0_keeps_salts_enantiomers_moieties_and_class_members(tmp_path):
    pdir = _papers(tmp_path, stem="X_2020", relevance={"verdict": "irrelevant", "reason": "x"})
    for mc, drug in (("glycopyrronium", "glycopyrronium bromide"), ("theophylline", "aminophylline"),
                     ("levobupivacaine", "bupivacaine"), ("hexahydrocannabinol", "cannabinoids"),
                     ("para-aminosalicylic acid", "4_aminosalicylic_acid"), ("lithium", "lithium_chloride")):
        rec = {"stem": "X_2020", "measured_compound": mc, "parameters": []}
        assert ra.check_analyte_identity(rec, drug, {drug}, pdir)[0]["status"] == "pass", mc


def test_t0_allows_the_drug_its_salt_and_its_metabolite(tmp_path):
    pdir = _papers(tmp_path, stem="X_2020")
    for mc, mets in (("metformin", []), ("metformin hydrochloride", []),
                     ("clopidogrel carboxylic acid", []), ("H4", [{"name": "H4"}])):
        drug = "clopidogrel" if "clopidogrel" in mc or mc == "H4" else "metformin"
        rec = {"stem": "X_2020", "measured_compound": mc, "metabolites": mets, "parameters": []}
        assert ra.check_analyte_identity(rec, drug, {drug}, pdir)[0]["status"] == "pass", mc


def test_t0_title_naming_the_drug_wins(tmp_path):
    pdir = _papers(tmp_path, stem="X_2020", title="Population pharmacokinetics of metformin")
    rec = {"stem": "X_2020", "measured_compound": "lactate", "parameters": []}
    assert ra.check_analyte_identity(rec, "metformin", {"metformin"}, pdir)[0]["status"] == "pass"


KB_METFORMIN = paths.find_drug_dir("metformin")


@pytest.mark.skipif(KB_METFORMIN is None or not (KB_METFORMIN / "papers" / "_reviewv2.yaml").is_file(),
                    reason="knowledge base not available")
def test_metformin_zhang_2025_is_rejected_by_t0():
    pdir = KB_METFORMIN / "papers"
    interp = yaml.load((pdir / "_interpretv2.yaml").read_text(encoding="utf-8"), Loader=yaml.CSafeLoader)
    rec = interp.get("Zhang_2025")
    if rec is None:
        pytest.skip("Zhang_2025 is not in this knowledge base")
    c = ra.check_analyte_identity(rec, "metformin", ra._drug_name_set(KB_METFORMIN, "metformin"), pdir)[0]
    assert c["status"] == "fail"


# ── R2 ─────────────────────────────────────────────────────────────────────────
def _cc(fields=(), n_cmp=7, n_agree=6, status_effect="flag", model="gpt-oss-120b", extra=None):
    readers = {model: {"status_effect": status_effect, "n_compared": n_cmp, "n_agree": n_agree,
                       "agreement_rate": round(n_agree / n_cmp, 3), "fields": list(fields),
                       "checked_at": "2026-11-20"}}
    readers.update(extra or {})
    return {"cross_check": {"primary_model": "qwen3.8-27b", "readers": readers}}


ONE_SIDED = {"path": "values[Q312]", "primary": None, "secondary": 0.359,
             "agreement": "only_one_extracted"}


def test_x1_partial_with_one_sided_field_passes_and_reads_consistently():
    c = ra.check_cross_check(_cc([ONE_SIDED]))[0]
    assert c["status"] == "pass"
    assert "agreement 0.857" in c["obtained"] and "6 of 7" in c["obtained"]
    assert "1 of 1 reader(s) without a contradiction" in c["obtained"]


def test_x1_equal_numbers_stored_as_mismatch_are_not_a_mismatch():
    eq = {"path": "values[Q315]", "primary": 0.312, "secondary": 0.312, "agreement": "mismatch"}
    c = ra.check_cross_check(_cc([eq], n_agree=6, status_effect="block"))[0]
    assert c["status"] == "pass"
    assert "7 of 7" in c["obtained"]


def test_x1_a_real_contradiction_fails_and_caps_the_status():
    bad = {"path": "values[Q27]", "primary": 76.1, "secondary": 12.0, "agreement": "mismatch"}
    rec = {"cross_check": _cc([bad], n_agree=5, status_effect="block")["cross_check"]}
    checks = ra.check_cross_check(rec)
    assert checks[0]["status"] == "fail" and checks[0]["blocking_reason"] == "cross_check_disputed"
    status, blocking, route, _ = ra.decide(checks, {}, {}, has_model=True, has_sim=True)
    assert status == "needs_review" and route == "scholar"


def test_x1_low_agreement_fails_even_without_a_contradiction():
    one = [dict(ONE_SIDED, path=f"values[Q{i}]") for i in range(4)]
    assert ra.check_cross_check(_cc(one, n_cmp=8, n_agree=4))[0]["status"] == "pass"  # 0.5 = threshold
    assert ra.check_cross_check(_cc(one, n_cmp=10, n_agree=4))[0]["status"] == "fail"


def test_x1_counts_distinct_models_once_and_skips_empty_readers():
    two_spellings = _cc([], n_cmp=5, n_agree=5, status_effect="elevate", model="gpt-oss-120b",
                        extra={"gpt-oss:120b": {"status_effect": "elevate", "n_compared": 5,
                                                "n_agree": 5, "fields": [], "checked_at": "2026-11-21"}})
    c = ra.check_cross_check(two_spellings)[0]
    assert "1 of 1 reader(s)" in c["obtained"]
    assert ra.check_cross_check({"cross_check": {"reliability": "unchecked"}})[0]["status"] == "skipped"



def test_x1_a_third_reader_that_agrees_outvotes_a_contradicting_second():
    # operator policy 2026-12-03: first + third reading against the second
    bad = {"path": "screen.primary_analyte", "primary": "atorvastatin+atorvastatin lactone",
           "secondary": "atorvastatin", "agreement": "mismatch"}
    kimi = {"kimi-k3.1-pro": {"status_effect": "elevate", "n_compared": 7, "n_agree": 7,
                              "agreement_rate": 1.0, "fields": [], "checked_at": "2026-12-03"}}
    rec = _cc([bad], n_cmp=7, n_agree=6, status_effect="block", extra=kimi)
    c = ra.check_cross_check(rec)[0]
    assert c["status"] == "pass" and "verdict majority" in c["obtained"]
    assert "outvoted: gpt-oss-120b contradicted, kimi-k3.1-pro agreed" in c["obtained"]
    assert ra.check_cross_check(_cc([bad], n_cmp=7, n_agree=6, status_effect="block"))[0]["status"] == "fail"
    # a third reader that contradicts as well, or agrees on too little, does not outvote
    kimi_bad = {"kimi-k3.1-pro": dict(kimi["kimi-k3.1-pro"], status_effect="block", n_agree=6,
                                      fields=[bad])}
    assert ra.check_cross_check(_cc([bad], n_agree=6, status_effect="block", extra=kimi_bad))[0]["status"] == "fail"
    one = [dict(ONE_SIDED, path=f"values[Q{i}]") for i in range(6)]
    kimi_low = {"kimi-k3.1-pro": dict(kimi["kimi-k3.1-pro"], status_effect="flag", n_compared=10,
                                      n_agree=4, fields=one)}
    assert ra.check_cross_check(_cc([bad], n_agree=6, status_effect="block", extra=kimi_low))[0]["status"] == "fail"


def test_combined_verdict_majority():
    from pharmacolib.pk import scholarv2 as v2
    assert v2.majority_verdict(1, 1, 2) == "majority"
    assert v2.majority_verdict(0, 1, 1) == "disputed"
    assert v2.majority_verdict(1, 2, 3) == "disputed"
    assert v2.majority_verdict(2, 0, 2) == "confirmed" and v2.majority_verdict(0, 0, 1) == "partial"
    readers = {"gpt-oss-120b": {"status_effect": "block", "fields": [{"agreement": "mismatch"}]},
               "kimi-k3.1-pro": {"status_effect": "elevate", "fields": []}}
    assert v2.combine_readers(readers, "qwen3.8-27b")["verdict"] == "majority"

# ── R3 ─────────────────────────────────────────────────────────────────────────
def test_t1_not_run_when_the_paper_reports_nothing_to_compare():
    c = ra.check_replication({}, [], {}, 0.25)
    assert len(c) == 1 and c[0]["id"] == "T1_replication" and c[0]["status"] == "not_run"
    assert c[0]["reason"] == "no reference values"


def test_t1_unusable_values_are_skipped_with_a_precise_reason_and_not_counted():
    tgt = {"quantity": "cmax", "value": None, "unit": "mg/L", "scenario": "reference", "source": "s"}
    sm = {"cmax": {"value": 0.0018, "unit": "kg/m3"}}
    c = ra.check_replication({}, [tgt], sm, 0.25)[0]
    assert c["status"] == "skipped" and "no number" in c["note"]
    assert c["expected_unit"] == "mg/L" and c["obtained_unit"] == "kg/m3"


def test_t1_pass_carries_its_unit_and_prose_values_are_parsed():
    tgt = {"quantity": "cmax", "value": ra._parse_value("Cmax of 1.8 mg/L")[0], "unit": "mg/L",
           "scenario": "reference", "source": "s"}
    sm = {"cmax": {"value": 0.0018, "unit": "kg/m3"}}
    c = ra.check_replication({}, [tgt], sm, 0.25)[0]
    assert c["status"] == "pass" and c["expected_unit"] == c["obtained_unit"] == "kg/m3"
    assert ra._parse_value("1.2-2.4") == (None, None)
    assert ra._parse_value("1.8 (1.2-2.4)") == (1.8, None)


# ── R4 ─────────────────────────────────────────────────────────────────────────
def test_replication_fidelity_is_null_without_comparable_targets():
    checks = [ra._chk("T1_replication", "replication", "not_run"),
              ra._chk("T3_param_coverage", "construction", "pass")]
    s = ra.score({"parameters": []}, {}, {}, checks, [])
    assert s["replication_fidelity"] is None and s["construction_fidelity"] == 1.0


def test_unsourced_fraction_states_its_counts_on_the_coverage_parameters():
    rec = {"parameters": [{"parameter_id": "Q27", "name": "CL/F", "value": 1.0, "source": "Table 2"},
                          {"parameter_id": "Q76", "name": "V/F", "value": 2.0, "source": "Table 2"},
                          {"parameter_id": "Q49", "name": "ka", "value": 3.0, "source": "assumed"},
                          {"parameter_id": "Q312", "name": "omega", "value": .3, "source": "Table 2"}]}
    s = ra.score(rec, {}, {}, [], ["Tlag"])
    assert (s["unsourced_numerator"], s["unsourced_denominator"]) == (2, 4)
    assert s["_unsourced_fraction"] == 0.5


# ── R5 / R6 ────────────────────────────────────────────────────────────────────
def test_every_check_has_a_severity_and_t2_is_advisory():
    c = ra._chk("T2_covariates_not_exercised", "covariate", "fail")
    assert c["severity"] == "advisory"
    assert ra._chk("T3_param_coverage", "construction", "fail")["severity"] == "blocking"
    assert ra._chk("T1_auc", "replication", "reported_not_gated")["severity"] == "advisory"


def test_narrative_and_guidance_follow_the_public_status():
    checks = [ra._chk("T0_analyte_identity", "identity", "pass"),
              ra._chk("T1_replication", "replication", "not_run", reason="no reference values"),
              ra._chk("T2_covariates_not_exercised", "covariate", "fail"),
              ra._chk("X1_cross_check", "cross_check", "skipped")]
    n = ra.check_counts(checks)
    assert n == {"passed": 1, "blocking_fail": 0, "advisory_fail": 1, "skipped": 1, "not_run": 1,
                 "reported_not_gated": 0}
    text = ra._narrative({"stem": "x"}, checks, {"replication_fidelity": None,
                                                 "construction_fidelity": 1.0}, "simulated", "none", None)
    assert text.startswith("Simulated") and "accepted" not in text.lower()
    assert "1 advisory failure(s)" in text and "not applicable" in text
    g = review_text.plain_verdict({"stem": "x", "parameters": []}, drug="metformin",
                                  status="simulated", blocking=[], advisory=["T2_covariates_not_exercised"],
                                  checks=checks)
    assert g["summary"].startswith("Simulated;") and "Accepted" not in g["summary"]
    ok = review_text.plain_verdict({"stem": "x", "parameters": []}, drug="metformin",
                                   status="simulated", blocking=[], advisory=[], checks=[])
    assert ok["summary"].startswith("Simulated: every check")


def test_every_internal_verdict_maps_to_one_public_status():
    for internal in ("rejected", "model_quarantined", "not_modelled", "not_simulated", "needs_review",
                     "simulated", "accepted_with_caveats", "curated_candidate", "curated"):
        assert status_vocab.term(internal) is not None, internal
    assert status_vocab.label("model_quarantined") == "Needs review"
    assert status_vocab.label("not_modelled") == "Not simulated"
    assert status_vocab.label("curated_candidate") == "Reproduces paper"
