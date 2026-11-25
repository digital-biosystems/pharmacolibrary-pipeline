"""The 'simulated' rule: a verdict says the model reproduces its paper only after a passed
check against a value the paper reported — in the reviewer (decide) and for stored reviews
(pk.review_restamp)."""
import yaml

from pharmacolib.pk import review_restamp as R
from pharmacolib.pk import reviewer_agent as ra


def _c(kind, status, cid="T1_cmax"):
    return {"id": cid, "kind": kind, "status": status}


def test_decide_needs_a_passed_replication():
    rec = {"parameters": []}
    ok = [_c("construction", "pass", "T3_param_coverage")]
    assert ra.decide(ok + [_c("replication", "pass")], {}, rec)[0] == "curated_candidate"
    assert ra.decide(ok + [_c("replication", "skipped")], {}, rec)[0] == "simulated"
    assert ra.decide(ok + [_c("replication", "reported_not_gated", "T1_auc")], {}, rec)[0] \
        == "simulated"
    assert ra.decide(ok, {}, rec)[0] == "simulated"
    adv = [_c("covariate", "fail", "T2_covariates")]
    assert ra.decide(ok + adv + [_c("replication", "pass")], {}, rec)[0] == "accepted_with_caveats"
    st, _b, route, advisory = ra.decide(ok + adv, {}, rec)
    assert st == "simulated" and route == "none" and advisory
    assert ra.decide(ok + [_c("replication", "fail")], {}, rec)[0] == "needs_review"


def test_restamp_stored_reviews(tmp_path):
    p = tmp_path / "drug_x" / "papers"
    p.mkdir(parents=True)
    pk = {
        "A_2020::reference": {"review": {"final_status": "curated_candidate", "route_to": "none",
                                         "checks": [_c("replication", "pass")]}},
        "B_2021::reference": {"review": {"final_status": "curated_candidate", "route_to": "none",
                                         "review_narrative": "curated_candidate → none. 5 check(s) passed.",
                                         "checks": [_c("replication", "skipped")]}},
        "C_2022::reference": {"review": {"final_status": "accepted_with_caveats", "route_to": "none",
                                         "checks": []}},
        "D_2023::reference": {"review": {"final_status": "rejected", "checks": []}},
    }
    (p / "_reviewv2.yaml").write_text(yaml.safe_dump(pk, sort_keys=False))
    (p / "_reviewpd.yaml").write_text(yaml.safe_dump(
        {"x__A__E": {"final_status": "accepted_with_caveats", "route_to": "none", "checks": []}}))
    (p / "_reviewbiomarker.yaml").write_text(yaml.safe_dump({
        "x::A::B1": {"final_status": "accepted_with_caveats", "route_to": "none",
                     "checks": [_c(None, "pass", "B4_effect_1")]},
        "x::A::B2": {"final_status": "accepted_with_caveats", "route_to": "none",
                     "checks": [_c(None, "pass", "B4_driver_link")]}}))
    counts = R.restamp_drug(tmp_path / "drug_x")                   # dry run: counts only
    assert counts == {"pk": {"curated_candidate": 1, "accepted_with_caveats": 1},
                      "pd": {"accepted_with_caveats": 1}, "biomarker": {"accepted_with_caveats": 1}}
    assert "restamped" not in (p / "_reviewv2.yaml").read_text()
    R.restamp_drug(tmp_path / "drug_x", write=True, now="T")
    got = yaml.safe_load((p / "_reviewv2.yaml").read_text())
    assert list(got) == list(pk)                                    # order kept
    assert got["A_2020::reference"]["review"]["final_status"] == "curated_candidate"
    b = got["B_2021::reference"]["review"]
    assert b["final_status"] == "simulated" and b["restamped"] == {
        "from": "curated_candidate", "at": "T", "rule": R.RULE}
    assert b["review_narrative"].startswith("simulated → none. 5 check")
    assert got["C_2022::reference"]["review"]["final_status"] == "simulated"
    assert got["D_2023::reference"]["review"]["final_status"] == "rejected"
    bm = yaml.safe_load((p / "_reviewbiomarker.yaml").read_text())
    assert bm["x::A::B1"]["final_status"] == "accepted_with_caveats"
    assert bm["x::A::B2"]["final_status"] == "simulated"
    assert R.restamp_drug(tmp_path / "drug_x", write=True) == {}   # idempotent
