from pharmacolib.pk import engineer_agent as ea
from pharmacolib.pk import reviewer_agent as ra


def _deviation(defaulted):
    record = {"parameterization": "mechanistic", "topology_template": "PK_1C",
              "parameters": []}
    artifacts = ea.ModelArtifacts(drug="example", stem="Example_2020",
                                  population="reference", record=record)
    return record, ea.deviation_report(artifacts, defaulted)


def test_default_report_distinguishes_convention_from_missing_estimates():
    _, deviation = _deviation(["Tlag", "F", "ka", "Cl", "Vd"])
    item = next(d for d in deviation["deviations"]
                if d["kind"] == "defaulted_parameters")

    assert item["provenance"]["Tlag"]["class"] == "convention"
    assert item["provenance"]["F"]["class"] == "library_default"
    assert item["provenance"]["ka"]["class"] == "library_default"
    assert item["provenance"]["Cl"]["class"] == "missing_core"
    assert item["provenance"]["Vd"]["class"] == "missing_core"


def test_convention_default_is_accepted_but_unreported_model_defaults_route_to_scholar():
    record, convention_only = _deviation(["Tlag"])
    check, adjudications = ra.adjudicate_deviations(convention_only, record, None)
    assert check["status"] == "pass"
    assert adjudications[0]["acceptable"]
    t1 = {"id": "T1_cmax", "kind": "replication", "status": "pass"}
    assert ra.decide([check, t1], {}, record, has_model=True, has_sim=True)[0] == "curated_candidate"
    # nothing from the paper to compare with: it runs, it does not reproduce the paper
    assert ra.decide([check], {}, record, has_model=True, has_sim=True)[0] == "simulated"

    record, unreported = _deviation(["Tlag", "F", "ka"])
    check, adjudications = ra.adjudicate_deviations(unreported, record, None)
    assert check["status"] == "fail"
    assert check["blocking_reason"] == "unreported model parameter default(s): F, ka"
    assert not adjudications[0]["acceptable"]
    status, blocking, route, _ = ra.decide(
        [check], {}, record, has_model=True, has_sim=True)
    assert status == "needs_review"
    assert route == "scholar"
    assert blocking == [check["blocking_reason"]]


def test_llm_cannot_accept_a_library_default_as_source_evidence():
    class Backend:
        def complete(self, system, prompt):
            return "defaulted_parameters | yes | yes | plausible convention"

    record, deviation = _deviation(["F"])
    check, adjudications = ra.adjudicate_deviations(deviation, record, Backend)

    assert check["status"] == "fail"
    assert not adjudications[0]["acceptable"]
    from pharmacolib.pk.review_text import _reason
    guidance = _reason(check["blocking_reason"], record={}, drug="example", checks=[],
                       ext={}, params_by_q={})
    assert guidance is not None and "F" in guidance[0]


def test_apparent_parameterization_records_its_f_invariant_as_an_assumption():
    record = {"parameterization": "apparent", "topology_template": "PK_1C",
              "parameters": []}
    artifacts = ea.ModelArtifacts(drug="example", stem="Example_2020",
                                  population="reference", record=record)

    deviation = ea.deviation_report(artifacts, [])
    assumption = next(d for d in deviation["deviations"]
                      if d["kind"] == "apparent_assumption")
    assert assumption["provenance"]["F"] == {
        "class": "parameterization_invariant",
        "source": "apparent_parameterization",
        "value": 1.0,
    }
