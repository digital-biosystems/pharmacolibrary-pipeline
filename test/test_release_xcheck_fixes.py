"""Release items 5b-5d: identity of the paper's subject, cross-check cap, equal-value
mismatch, canonical reader models (metformin Zheng_2024 is the worked example)."""
import yaml

from pharmacolib.pk import analyte, crosscheck_recompute as R, model_ids
from pharmacolib.pk import review_params as rp
from pharmacolib.pk import reviewer_agent as ra
from pharmacolib.pk import scholarv2 as v2


# ── 5d ───────────────────────────────────────────────────────────────────────────────
def test_model_ids_canonical():
    assert model_ids.canonical("gpt-oss:120b") == model_ids.canonical("gpt-oss-120b") == "gpt-oss-120b"
    assert model_ids.split("einfracz:gpt-oss-120b") == ("gpt-oss-120b", "einfracz")
    assert model_ids.canonical("qwen3.8:27b-mtp-q8_0") == "qwen3.8-27b"
    assert model_ids.canonical("glm-5.3-flash") != model_ids.canonical("gpt-oss-120b")


def _reader(effect, rate, at, fields=(), n_agree=5, n_compared=8):
    return {"status_effect": effect, "agreement_rate": rate, "checked_at": at, "n_agree": n_agree,
            "n_compared": n_compared, "fields": list(fields)}


def test_one_model_is_one_reader():
    readers = {"gpt-oss-120b": _reader("block", 0.625, "2026-11-03", [
                   {"path": "values[Q9]", "primary": 1, "secondary": 2, "agreement": "mismatch"}]),
               "gpt-oss:120b": _reader("block", 0.5, "2026-10-05")}
    c = v2.combine_readers(readers)
    assert c["n_readers"] == 1 and c["models"] == ["gpt-oss-120b"]
    canon = v2.canonical_readers(readers)
    assert canon["gpt-oss-120b"]["agreement_rate"] == 0.625          # the newest check wins
    assert canon["gpt-oss-120b"]["model_raw"] == ["gpt-oss-120b", "gpt-oss:120b"]


def test_primary_model_is_not_its_own_reader():
    readers = {"qwen3.8:27b-mtp-q8_0": _reader("elevate", 1.0, "2026-11-03")}
    assert v2.combine_readers(readers, "qwen3.8-27b")["verdict"] == "unchecked"
    assert v2.combine_readers(readers, "gpt-oss-120b")["verdict"] == "confirmed"


def test_merge_readers_keys_by_canonical_model_and_keeps_backend():
    cc = {"status_effect": "elevate", "summary": {"agreement_rate": 1.0, "n_compared": 2, "n_agree": 2}}
    prior = {"gpt-oss:120b": _reader("block", 0.5, "2026-10-05")}
    out = v2._merge_readers(prior, cc, "einfracz:gpt-oss-120b")
    assert list(out) == ["gpt-oss-120b"]
    assert out["gpt-oss-120b"]["backend"] == "einfracz" and out["gpt-oss-120b"]["status_effect"] == "elevate"


# ── 5c ───────────────────────────────────────────────────────────────────────────────
def test_equal_values_with_blank_unit_agree():
    a = {"value": 0.312, "unit_verbatim": "–"}
    b = {"value": "0.312", "unit_verbatim": ""}
    assert rp._values_agree("Q315", a, b, 0.02) == "exact"             # was 'mismatch'
    assert rp._values_agree("Q315", {"value": 0.312, "unit_verbatim": "mg"},
                            {"value": "0.312", "unit_verbatim": "g"}, 0.02) == "mismatch"
    assert rp._values_agree("Q315", {"value": 0.312, "unit_verbatim": "/h"},
                            {"value": "0.40", "unit_verbatim": "/h"}, 0.02) == "mismatch"


def _zheng_block():
    return {"agreement_rate": 0.625, "authoritative": "primary",
            "combined": {"models": ["gpt-oss-120b", "gpt-oss:120b"], "n_agree": 0, "n_readers": 2,
                         "verdict": "disputed"},
            "disagreements": [], "reliability": "unconfirmed", "secondary_model": "gpt-oss-120b",
            "readers": {
                "gpt-oss-120b": _reader("block", 0.625, "2026-11-03", [
                    {"path": "values[Q312]", "primary": None, "secondary": 0.285,
                     "agreement": "only_one_extracted", "note": "ω CL/F"},
                    {"path": "values[Q315]", "primary": 0.312, "secondary": 0.312,
                     "agreement": "mismatch", "note": "σ 1 vs "}]),
                "gpt-oss:120b": _reader("block", 0.5, "2026-10-05")}}


def test_recompute_zheng_block():
    new, facts = R.recompute_record_block(_zheng_block())
    assert facts["fixed"] == 1 and facts["collapsed"] == 1
    assert new["combined"]["n_readers"] == 1
    assert new["combined"]["verdict"] == "partial"                      # was disputed
    r = new["readers"]["gpt-oss-120b"]
    assert r["n_agree"] == 6 and r["agreement_rate"] == 0.75 and r["status_effect"] == "flag"
    assert new["agreement_rate"] == 0.75
    again, f2 = R.recompute_record_block(new)                           # idempotent
    assert again is new and f2["fixed"] == 0 and f2["collapsed"] == 0


def test_recompute_keeps_real_mismatch_and_empty_reader():
    blk = _zheng_block()
    blk["readers"]["gpt-oss-120b"]["fields"][1].update(secondary=0.5)
    new, facts = R.recompute_record_block(blk)
    assert facts["fixed"] == 0 and new["combined"]["verdict"] == "disputed"
    empty = {"reliability": "unchecked", "secondary_extraction": "empty", "readers": {"a": {}}}
    assert R.recompute_record_block(empty)[0] is empty


def test_verdict_entry_recompute_updates_summary():
    entry = {"cross_check": {
        "fields": [{"path": "values[Q315]", "primary": 0.312, "secondary": "0.312",
                    "agreement": "mismatch", "note": "– vs "},
                   {"path": "values[Q312]", "primary": 1, "secondary": 1, "agreement": "exact"}],
        "summary": {"n_compared": 2, "n_agree": 1, "n_mismatch": 1, "agreement_rate": 0.5},
        "status_effect": "block", "routes": ["values[Q315]"]}}
    new, n = R.recompute_verdict_entry(entry)
    cc = new["cross_check"]
    assert n == 1 and cc["summary"]["agreement_rate"] == 1.0 and cc["status_effect"] == "elevate"
    assert cc["routes"] == []


# ── 5b ───────────────────────────────────────────────────────────────────────────────
def test_x1_check_and_decide_cap():
    rec = {"cross_check": {"combined": {"verdict": "disputed", "n_readers": 1, "n_agree": 0},
                           "agreement_rate": 0.9}}
    x1 = ra.check_cross_check(rec)
    assert x1[0]["status"] == "fail" and x1[0]["blocking_reason"] == "cross_check_disputed"
    low = ra.check_cross_check({"cross_check": {"combined": {"verdict": "partial", "n_readers": 1},
                                                "agreement_rate": 0.4}})
    assert low[0]["status"] == "fail"
    ok = ra.check_cross_check({"cross_check": {"combined": {"verdict": "confirmed"},
                                               "agreement_rate": 0.9}})
    assert ok[0]["status"] == "pass"
    assert ra.check_cross_check({})[0]["status"] == "skipped"
    assert ra.check_cross_check({"cross_check": {"reliability": "unchecked"}})[0]["status"] == "skipped"

    replication = {"id": "T1_cl", "kind": "replication", "status": "pass"}
    base = [replication]
    status, blocking, route, _ = ra.decide(base + x1, {}, {})
    assert status == "needs_review" and blocking == ["cross_check_disputed"] and route == "scholar"
    assert ra.decide(base + ok, {}, {})[0] == "curated_candidate"
    # a record that would only be 'simulated' is capped too
    assert ra.decide(x1, {}, {})[0] == "needs_review"


def _paper(tmp_path, title, abstract, reason, verdict="irrelevant"):
    (tmp_path / "Zheng_2024_metadata.yaml").write_text(yaml.dump({"title": title, "abstract": abstract}))
    (tmp_path / "_pk_relevance.yaml").write_text(yaml.dump({"Zheng_2024": {"verdict": verdict,
                                                                            "reason": reason}}))
    return tmp_path


def test_t0_fails_for_a_paper_about_another_drug(tmp_path):
    d = _paper(tmp_path, "Model-informed precision dosing of quetiapine in bipolar disorder",
               "Quetiapine popPK; covariates included metformin.",
               "The study focuses on quetiapine, while metformin is only listed as a "
               "concomitant medication.")
    names = {"metformin", "glucophage"}
    rec = {"stem": "Zheng_2024", "measured_compound": "metformin",
           "provenance": {"source": "review-secondary"},
           "parameters": [{"parameter_id": "Q27", "label_verbatim": "CL/F"}]}
    t0 = ra.check_analyte_identity(rec, "metformin", names, d)[0]
    assert t0["status"] == "fail" and t0["blocking_reason"] == "paper_subject_is_other_drug"
    status, blocking, route, _ = ra.decide([t0], {}, rec)
    assert status == "rejected" and route == "scholar"


def test_t0_keeps_a_paper_that_names_the_drug(tmp_path):
    d = _paper(tmp_path, "Population pharmacokinetics of metformin in pregnancy", "Metformin…",
               "mentions concomitant medication", verdict="irrelevant")
    rec = {"stem": "Zheng_2024", "measured_compound": "metformin", "provenance": {}, "parameters": []}
    assert ra.check_analyte_identity(rec, "metformin", {"metformin"}, d)[0]["status"] == "pass"
    # the screen read the paper as modelling the target drug: always wins
    (tmp_path / "_screenv2.yaml").write_text(yaml.dump({"Zheng_2024": {
        "is_poppk": "yes", "models_target_drug": "yes"}}))
    (tmp_path / "Zheng_2024_metadata.yaml").write_text(yaml.dump({"title": "Cocktail study", "abstract": "x"}))
    assert analyte.subject_mismatch_reason(tmp_path, "Zheng_2024", {"metformin"}) is None


def test_restamp_release_rules_on_stored_reviews(tmp_path):
    from pharmacolib.pk import review_restamp as RR
    d = tmp_path / "drugs" / "drug_metformin"
    p = d / "papers"
    p.mkdir(parents=True)
    (d / "manifest.yaml").write_text(yaml.dump({"generic_name": "metformin"}))
    _paper(p, "Precision dosing of quetiapine", "Quetiapine popPK.", "metformin is only listed as a "
           "concomitant medication.")
    (p / "Other_2022_metadata.yaml").write_text(yaml.dump({"title": "Metformin popPK", "abstract": "metformin"}))
    base = {"measured_compound": "metformin", "provenance": {"source": "review-secondary"},
            "parameters": [{"parameter_id": "Q27", "label_verbatim": "CL/F"}]}
    disputed = {"combined": {"verdict": "disputed", "n_readers": 1, "n_agree": 0}, "agreement_rate": 0.9}
    (p / "_interpretv2.yaml").write_text(yaml.dump({
        "Zheng_2024": {**base, "stem": "Zheng_2024"},
        "Other_2022": {**base, "stem": "Other_2022", "cross_check": disputed},
        "Clean_2021": {**base, "stem": "Clean_2021"}}))
    rv = lambda s: {"review": {"final_status": s, "checks": [], "blocking_reasons": []}}
    (p / "_reviewv2.yaml").write_text(yaml.dump({"Zheng_2024::reference": rv("curated_candidate"),
                                                  "Other_2022::reference": rv("simulated"),
                                                  "Clean_2021::reference": rv("simulated")}))
    dry = RR.restamp_release(d)
    assert dry == {"identity_subject": {"curated_candidate->rejected": 1},
                   "xcheck_disputed": {"simulated->needs_review": 1}}
    assert "curated_candidate" in (p / "_reviewv2.yaml").read_text()      # a dry run writes nothing
    RR.restamp_release(d, write=True)
    got = yaml.safe_load((p / "_reviewv2.yaml").read_text())
    assert got["Zheng_2024::reference"]["review"]["final_status"] == "rejected"
    z = got["Other_2022::reference"]["review"]
    assert z["final_status"] == "needs_review" and z["blocking_reasons"] == ["cross_check_disputed"]
    assert z["restamped"]["rule"] == "xcheck_disputed"
    assert got["Clean_2021::reference"]["review"]["final_status"] == "simulated"
    assert RR.restamp_release(d) == {}                                     # idempotent


def test_canonical_readers_is_idempotent():
    readers = {"gpt-oss:120b": {"checked_at": "2026-09-30", "agreement_rate": 1.0},
               "einfracz:gpt-oss-120b": {"checked_at": "2026-10-01", "agreement_rate": 1.0}}
    once = v2.canonical_readers(readers)
    assert list(once) == ["gpt-oss-120b"]
    assert once["gpt-oss-120b"]["model_raw"] == ["einfracz:gpt-oss-120b", "gpt-oss:120b"]
    assert v2.canonical_readers(once) == once
    # a reader keyed by the canonical id with no spellings recorded gets its own key once
    fresh = v2.canonical_readers({"gpt-oss-120b": {"checked_at": "x"}})
    assert fresh["gpt-oss-120b"]["model_raw"] == ["gpt-oss-120b"]
    assert v2.canonical_readers(fresh) == fresh
