"""Offline tests for two scholar defects found by a 92-log audit of dg runs.

#2 — a generated fallback PubMed query with no AND topic group ran as an unfiltered
     drug-name search (244 of 1,884 executed queries). _sanitize_query must guarantee the
     PK topic filter is present, whether the model omitted it or the hard-cut chopped it.
#3 — validate stamped status=extracted on a model with a volume but no clearance (or
     vice versa); the engineer then quarantined it as "NOT A RESULT" (26 records). The
     engineer needs BOTH, so a half-complete model must route to review, not to the
     engineer — and a model with NEITHER must still be rejected, as before.
"""
from pharmacolib import issues
from pharmacolib.pk import scholar_agent as sa
from pharmacolib.pk import scholarv2 as sv

TOPIC = sa._FALLBACK_TOPIC_GROUP


# ── #2: topic-group guarantee ─────────────────────────────────────────────────────────────

def _name_only(n_clauses: int, stem: str = "penthienate") -> str:
    return "(" + " OR ".join(f'"{stem} {i}"[tiab]' for i in range(n_clauses)) + ")"


def test_sanitize_appends_topic_group_when_model_omitted_it():
    issues.reset()
    q = '("mirogabalin"[tiab] OR "LY355335"[tiab])'
    out = sa._sanitize_query(q, "mirogabalin")
    assert out == f"{q} AND {TOPIC}"
    assert " AND " in out
    assert issues.counts()["fallback_query_no_topic"] == 1


def test_sanitize_leaves_a_correctly_formed_query_alone():
    issues.reset()
    q = f'("mirogabalin"[tiab] OR "LY355335"[tiab]) AND {TOPIC}'
    assert sa._sanitize_query(q, "mirogabalin") == q
    assert issues.counts()["fallback_query_no_topic"] == 0


def test_sanitize_respects_a_model_written_topic_group_even_if_different():
    # A topic group the model phrased its own way is still a topic group; do not double it.
    q = '("drugx"[tiab]) AND ("pharmacokinetics"[tiab] OR "NONMEM"[tiab])'
    out = sa._sanitize_query(q, "drugx")
    assert out == q
    assert out.count(" AND ") == 1


def test_sanitize_bare_unparenthesised_name_is_wrapped_before_and():
    out = sa._sanitize_query('mirogabalin[tiab]', "mirogabalin")
    assert out == f"(mirogabalin[tiab]) AND {TOPIC}"


def test_sanitize_topic_group_survives_a_runaway_that_needs_the_hard_cut():
    # A 299-clause name-only runaway: gets trimmed AND hard-cut, and must STILL end with the
    # topic filter, within the char cap, balanced.
    issues.reset()
    out = sa._sanitize_query(_name_only(299), "penthienate")
    assert out.endswith(f" AND {TOPIC}")
    assert len(out) <= sa._MAX_QUERY_CHARS
    assert out.count("(") == out.count(")")
    assert out.count('"') % 2 == 0
    assert issues.counts()["fallback_query_no_topic"] == 1


def test_sanitize_sheds_name_clauses_to_make_room_for_topic_group(monkeypatch):
    # Force a tiny cap so the name group ALONE fills the budget: the topic group is the part
    # that carries the search's meaning, so name clauses must give way, not the filter.
    monkeypatch.setattr(sa, "_MAX_QUERY_CHARS", len(TOPIC) + 120)
    monkeypatch.setattr(sa, "_MAX_QUERY_CLAUSES", 60)
    out = sa._sanitize_query(_name_only(30, stem="drug"), "drug")
    assert out.endswith(f" AND {TOPIC}")
    assert '"drug 0"[tiab]' in out            # never removes the last/first clause
    assert len(out) <= sa._MAX_QUERY_CHARS


def test_ensure_topic_group_is_noop_on_empty():
    assert sa._ensure_topic_group("", "x") == ""


def test_topic_group_never_overshoots_cap_when_name_group_is_one_unsplittable_clause():
    # Found by replaying 1,884 logged queries: a mid-word truncation leaves an unbalanced
    # quote, so _split_top_level reads the whole ~1,780-char name group as ONE clause,
    # clause-shedding has nothing to shed, and appending the topic group overshot the cap
    # by ~150 chars in 12 cases — exactly the 414 the sanitizer exists to prevent.
    body = " OR ".join(f'"ranimustine variant {i}"[tiab]' for i in range(60))
    fragment = "(" + body[: sa._MAX_QUERY_CHARS - 20] + '"[tiab] OR "RANIMUST'   # cut mid-word
    assert fragment.count('"') % 2 == 1                    # precondition: unbalanced
    out = sa._sanitize_query(fragment, "ranimustine")
    assert out.endswith(f" AND {TOPIC}")
    assert len(out) <= sa._MAX_QUERY_CHARS
    assert out.count("(") == out.count(")")
    assert out.count('"') % 2 == 0
    assert '"ranimustine variant 0"[tiab]' in out          # the real content survived


def test_new_issue_kind_is_registered_so_summary_prints_it_as_zero():
    issues.reset()
    assert "fallback_query_no_topic" in issues.KINDS
    assert "fallback_query_no_topic=0" in issues.summary()


# ── #3: disposition-complete gate in validate ──────────────────────────────────────────────

_REPORTED = {"half_lives": {}, "auc": {}, "categories": {}}
# Interpret records carry value_si (the SI value the engineer reads); a dimensioned code
# without one is what C5_unit_missing (S6) demotes, so the fixtures carry it.
_CL = {"parameter_id": "Q22", "value": 5.0, "unit": "L/h", "unit_verbatim": "L/h",
       "value_si": 5.0 / 3.6e6, "source": "table 1", "name": "CL"}
_VD = {"parameter_id": "Q63", "value": 40.0, "unit": "L", "unit_verbatim": "L",
       "value_si": 0.04, "source": "table 1", "name": "V"}
_VSS = {"parameter_id": "Q65", "value": 55.0, "unit": "L", "unit_verbatim": "L",
        "value_si": 0.055, "source": "table 1", "name": "Vss"}
# Q88 is AUC. This fixture used to carry "Q50", which is kexcr, an EXCRETION RATE CONSTANT —
# an elimination path, not an exposure metric. The mislabel was invisible while kexcr was absent
# from _ELIM_IDS; once it was added (rules v9) the "exposure-only paper" fixture started passing
# C0b, correctly, because the code it declared really is an elimination parameter.
_AUC = {"parameter_id": "Q88", "value": 100.0, "unit": "mg*h/L", "unit_verbatim": "mg*h/L",
        "source": "table 1", "name": "AUC"}


def _validate(*params):
    onto = sv._load_ontology()
    model = {"model_class": "1-compartment", "parameters": list(params)}
    return sv.validate_paper(model, _REPORTED, onto)["scholar_validation"]


def _check(res, cid):
    return next(c for c in res["checks"] if c["id"] == cid)


def test_volume_and_clearance_both_present_is_extracted_for_the_engineer():
    r = _validate(_CL, _VD)
    assert r["provisional_status"] == "extracted"
    assert r["route_to"] == "engineer_replication"
    assert _check(r, "C0c_disposition_complete")["status"] == "pass"


def test_volume_only_routes_to_review_not_to_the_engineer():
    r = _validate(_VD)
    assert r["provisional_status"] == "needs_review"
    assert r["route_to"] == "human_review"
    assert _check(r, "C0c_disposition_complete")["status"] == "fail"
    assert any("disposition incomplete" in b and "only volume" in b
               for b in r["blocking_reasons"])


def test_clearance_only_routes_to_review_not_to_the_engineer():
    r = _validate(_CL)
    assert r["provisional_status"] == "needs_review"
    assert r["route_to"] == "human_review"
    assert any("only clearance/elimination" in b for b in r["blocking_reasons"])


def test_half_complete_is_never_rejected():
    # Half-complete is not "not popPK": the other half may sit in a table the transcriber
    # missed. It must reach a reviewer, not be discarded.
    for params in ((_VD,), (_CL,)):
        assert _validate(*params)["provisional_status"] != "rejected"


def test_neither_volume_nor_clearance_is_still_rejected_by_c0b():
    # Pre-existing hard STOP must be untouched; C0c is not applicable and says so.
    r = _validate(_AUC)
    assert r["provisional_status"] == "rejected"
    assert _check(r, "C0b_disposition_core")["status"] == "fail"
    assert _check(r, "C0c_disposition_complete")["status"] == "skipped"
    assert not any("disposition incomplete" in b for b in r["blocking_reasons"])


def test_c0c_accepts_any_volume_and_any_elimination_id():
    # A peripheral volume + kel is a complete disposition too.
    vp = {"parameter_id": "Q64", "value": 20.0, "unit": "L", "value_si": 0.02, "source": "t", "name": "Vp"}
    kel = {"parameter_id": "Q47", "value": 0.1, "unit": "1/h", "value_si": 0.1 / 3600, "source": "t", "name": "kel"}
    assert _check(_validate(vp, kel), "C0c_disposition_complete")["status"] == "pass"


# ── S20: Vss is a distribution volume ─────────────────────────────────────────────────────

def test_cl_plus_vss_is_a_complete_disposition_for_the_engineer():
    # 12 records × "only clearance extracted" while the table had Vss (S20): CL + Vss builds
    # as 1C (the engineer marks it vss_as_v); it is not a half-complete model.
    r = _validate(_CL, _VSS)
    assert r["provisional_status"] == "extracted"
    assert _check(r, "C0c_disposition_complete")["status"] == "pass"


def test_engineer_binds_vss_only_when_no_vc_and_reports_it():
    from pharmacolib.pk import engineer_agent as ea
    only_vss = {"parameters": [_CL, _VSS]}
    both = {"parameters": [_CL, _VSS, _VD]}
    assert ea._vss_as_v(only_vss)
    assert not ea._vss_as_v(both)          # a reported Vc always wins
    _, vc_tiers, _ = ea._disposition_ids(only_vss)
    assert ea._first_by_tiers(only_vss["parameters"], vc_tiers)["parameter_id"] == "Q65"
    assert ea._first_by_tiers(both["parameters"], vc_tiers)["parameter_id"] == "Q63"


# ── S6: a dimensioned code without a unit is a blocker, not a skip ────────────────────────

def test_unitless_dimensioned_parameter_holds_the_record_at_review():
    # Sy_2015 reached the engineer with `CL/F = 25 %`; a clearance with no resolvable unit has
    # no value_si and the engineer would silently build from the library default.
    cl_no_unit = {**_CL, "unit": "", "unit_verbatim": "", "value_si": None}
    r = _validate(cl_no_unit, _VD)
    assert r["provisional_status"] == "needs_review"
    assert r["route_to"] == "human_review"
    assert _check(r, "C5_unit_missing_Q22")["status"] == "fail"
    assert any("without a unit" in b and "Q22" in b for b in r["blocking_reasons"])


def test_dimensionless_parameter_without_unit_is_not_demoted():
    # F (Q87) and a transit count carry no unit by nature — S6 must not touch them.
    f = {"parameter_id": "Q87", "value": 0.6, "unit": "", "unit_verbatim": "",
         "value_si": None, "source": "t", "name": "F"}
    r = _validate(_CL, _VD, f)
    assert r["provisional_status"] == "extracted"
    assert not any(c["id"].startswith("C5_unit_missing") for c in r["checks"])


# ── G14: sample sizes never reach a population key ────────────────────────────────────────

def test_population_slug_strips_sample_sizes_but_keeps_doses():
    assert sv._pop_slug("HDP (n = 17)") == "hdp"
    assert sv._pop_slug("HV (17)") == "hv"
    assert sv._pop_slug("metamizole n=8") == "metamizole"
    assert sv._pop_slug("5 mg/kg (n=3) fed") == "5_mg_kg_fed"
    assert sv._pop_slug("5 mg/kg") == "5_mg_kg"
    assert sv._pop_slug("n = 17") == "n_17"          # the header IS the count: keep something


def test_c0c_skipped_check_does_not_count_against_consistency_score():
    # "skipped" must not be tallied as a failure in internal_consistency.
    r = _validate(_AUC)
    applicable = [c for c in r["checks"] if c["status"] in ("pass", "fail")]
    assert all(c["id"] != "C0c_disposition_complete" for c in applicable)
