"""The agent funnel (docs.agent_funnel): what the scholar, the engineer and the reviewer did with
a drug's records, the rule behind each failure, and the About page section built from them."""
from types import SimpleNamespace

from pharmacolib.docs import agent_funnel as af


def test_rule_normalises_reasons():
    assert af.rule("C5 dimension mismatch on a structural parameter — unit dimension") == "C5"
    assert af.rule("C6_cl_magnitude failed (ratio None)") == "C6"
    assert af.rule("P11 driver unresolvable") == "P11"
    assert af.rule("model_quarantined: Cl, Vd left at base-class defaults") == "model_quarantined"
    assert af.rule("disposition incomplete — only volume extracted") == "disposition incomplete"
    assert af.rule("missing key parameters — none reported by this paper") == "missing key parameters"
    assert af.rule("unreported model parameter default(s): ka") == "unreported default"
    assert af.rule("") == "(no reason stated)"


def _pk(validate_status, review=None, blocking=()):
    return {"validate_status": validate_status, "effective_status": validate_status,
            "validate": {"provisional_status": validate_status, "blocking_reasons": list(blocking)},
            "review": review or {}}


def test_drug_funnel_counts_each_agent(monkeypatch):
    monkeypatch.setattr(af, "_pd_engineer_outcomes", lambda slug: {
        "A_2020::QT": ("built", None), "B_2021::ANC": ("refused", "no Emax/Imax")})
    clean = {"final_status": "simulated", "artifacts": {"model": "X.mo", "sim": "X.json"}}
    quarantined = {"final_status": "model_quarantined",
                   "artifacts": {"model": "_needs_review/Y.mo"},
                   "blocking_reasons": ["model_quarantined: Cl, Vd left at base-class defaults"]}
    failed = {"final_status": "needs_review", "artifacts": {"model": "Z.mo", "sim": "Z.json"},
              "checks": [{"id": "T3_topology_template", "status": "fail", "severity": "blocking",
                          "kind": "construction"}],
              "blocking_reasons": ["T3 topology template mismatch"]}
    recs = [_pk("extracted", clean), _pk("extracted", quarantined), _pk("extracted", failed),
            _pk("extracted"),
            _pk("rejected", {"final_status": "rejected",
                             "blocking_reasons": ["C8 unreachable/orphan compartment"]},
                blocking=["C8 unreachable/orphan compartment"]),
            _pk("needs_review", blocking=["disposition incomplete — only clearance"])]
    a = SimpleNamespace(
        validatepd={"A_2020::QT": {"pd_validation": {"provisional_status": "extracted"}},
                    "B_2021::ANC": {"pd_validation": {"provisional_status": "extracted"}},
                    "C_2022::DIS": {"pd_validation": {"provisional_status": "rejected",
                                                      "blocking_reasons": ["P11 driver"]}}},
        reviewpd={"A_2020::QT": {"final_status": "simulated", "checks": []}},
        reviewbiomarker={}, validatepgx={
            "D_2019::CYP2C9::Q22": {"pgx_validation": {"provisional_status": "extracted"}},
            "D_2019::VKORC1::Q22": {"pgx_validation": {"provisional_status": "evidence_only"}}})
    pd = [{"key": "A_2020::QT", "rec": {"status": "extracted"}},
          {"key": "B_2021::ANC", "rec": {"status": "extracted"}},
          {"key": "C_2022::DIS", "rec": {"status": "rejected"}}]
    pgx = [{"key": "D_2019::CYP2C9::Q22", "members": [("D_2019::CYP2C9::Q22", {})]},
           {"key": "D_2019::VKORC1::Q22", "members": [("D_2019::VKORC1::Q22", {})]}]
    f = af.drug_funnel(a, recs, pd, pgx, "warfarin")
    assert f["pk"]["scholar"] == {"passed": 4, "rejected": 1, "needs_review": 1}
    assert f["pk"]["scholar_rules"] == {"rejected|C8": 1, "needs_review|disposition incomplete": 1}
    assert f["pk"]["engineer"] == {"input": 4, "passed": 1, "quarantined": 1, "check_failed": 1,
                                   "not_built": 1}
    assert f["pk"]["engineer_rules"] == {"quarantined: parameters left at defaults": 1, "T3": 1,
                                         "not built": 1}
    assert f["pk"]["reviewer"] == {"simulated": 1, "needs_review": 2, "rejected": 1}
    assert f["pd"]["scholar"] == {"passed": 2, "rejected": 1}
    assert f["pd"]["engineer"] == {"input": 2, "passed": 1, "refused": 1}
    assert f["pd"]["engineer_rules"] == {"no Emax/Imax": 1}
    assert f["pgx"]["scholar"] == {"passed": 1, "other": 1}


def test_merge_and_about_section():
    one = {"pk": {"scholar": {"passed": 2, "rejected": 1}, "scholar_rules": {"rejected|C5": 1},
                  "engineer": {"input": 2, "passed": 1, "not_built": 1},
                  "engineer_rules": {"not built": 1},
                  "reviewer": {"simulated": 1, "rejected": 1},
                  "reviewer_rules": {"rejected|C5": 1}}}
    tot = af.merge(af.merge({}, one), one)
    assert tot["pk"]["scholar"] == {"passed": 4, "rejected": 2}
    page = af.about_section({"drug": tot, "toxin": one}, counted=3, pages=3)
    assert "## Validation by agent" in page
    assert "| popPK | 6/3 | 4/2 | 0/0 | 2/1 | 0/0 |" in page        # records, passed … other
    assert "C5 2/1" in page and "| C5 | unit present" in page
    assert "Simulated" in page and "Counted over" not in page
    line = af.group_line(tot)
    assert "4/0/2 popPK" in line and "1 of 2 popPK" not in line and "2 of 4 popPK" in line
