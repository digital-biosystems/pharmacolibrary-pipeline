"""Offline tests for the engineer's parent-metabolite handling.

Root cause behind clopidogrel Grafeneder_2024::hv — 'extracted' on the site, CL=79 and V=4128
in the record, and NO model, NO simulator: interpret picked the parent_metabolite composite
from the paper's prose, but the paper measured only the metabolite, and even the metabolite's
own CL/V never bound because their compound tag was empty. A KB audit found 198 such
quarantines, 86 carrying a numeric CL AND V the model never read.
"""
from pharmacolib.pk import engineer_agent as E

_CL_IDS, _VC_IDS = E._CL_IDS, E._VC_IDS


def _p(pid, value_si, compound=None, **kw):
    d = {"parameter_id": pid, "value": value_si, "value_si": value_si}
    if compound is not None:
        d["compound"] = compound
    d.update(kw)
    return d


# ── binding: untagged → measured compound ──────────────────────────────────────────────────

def test_untagged_param_binds_to_the_measured_compound():
    params = [_p("Q22", 1e-6, compound=""), _p("Q61", 4e-3, compound="")]
    hit = E._bind_for_compound(params, _CL_IDS, "metab", measured="metab")
    assert hit is not None and hit["value_si"] == 1e-6


def test_absent_compound_key_counts_as_untagged():
    params = [_p("Q22", 1e-6)]                      # no 'compound' key at all
    assert E._bind_for_compound(params, _CL_IDS, "metab", measured="metab") is not None


def test_untagged_param_is_never_borrowed_for_a_different_compound():
    # The parent's slots must stay EMPTY rather than take the metabolite's numbers.
    params = [_p("Q22", 1e-6, compound="")]
    assert E._bind_for_compound(params, _CL_IDS, "parent", measured="metab") is None


def test_explicit_tag_wins_over_untagged():
    params = [_p("Q22", 1e-6, compound=""), _p("Q22", 9e-6, compound="metab")]
    hit = E._bind_for_compound(params, _CL_IDS, "metab", measured="metab")
    assert hit["value_si"] == 9e-6


def test_strict_match_when_measured_is_unknown():
    params = [_p("Q22", 1e-6, compound="")]
    assert E._bind_for_compound(params, _CL_IDS, "metab", measured=None) is None
    assert E._first_by_tiers(params, (_CL_IDS,), "metab") is None            # legacy path


# ── composite populated? ───────────────────────────────────────────────────────────────────

def _rec(params, *, measured="metab", parent="parent", template="parent_metabolite"):
    return {"topology_template": template, "measured_compound": measured,
            "links": [{"from": parent, "to": measured, "relation": "metabolism"}],
            "parameters": params}


def test_composite_populated_when_parent_disposition_present():
    r = _rec([_p("Q22", 1e-6, compound="parent"), _p("Q61", 4e-3, compound="parent"),
              _p("Q22", 2e-6, compound="metab"), _p("Q61", 5e-3, compound="metab")])
    assert E._composite_is_populated(r) is True


def test_composite_not_populated_when_only_metabolite_reported():
    # The Grafeneder shape: one compound's CL/V, untagged, no parent, no formation rate.
    r = _rec([_p("Q22", 1e-6, compound=""), _p("Q61", 4e-3, compound="")])
    assert E._composite_is_populated(r) is False


def test_composite_not_populated_when_parent_value_si_missing():
    r = _rec([_p("Q22", None, compound="parent"), _p("Q61", 4e-3, compound="parent")])
    assert E._composite_is_populated(r) is False


def test_composite_populated_ignores_untagged_for_parent_when_parent_is_not_measured():
    # Untagged params belong to the MEASURED compound, so they cannot populate the parent.
    r = _rec([_p("Q22", 1e-6, compound=""), _p("Q61", 4e-3, compound="")], measured="metab")
    assert E._composite_is_populated(r) is False


def test_composite_populated_when_measured_is_the_parent_and_params_untagged():
    # A record measured on the PARENT with untagged CL/V: untagged → parent, so buildable.
    r = _rec([_p("Q22", 1e-6, compound=""), _p("Q61", 4e-3, compound="")], measured="parent")
    assert E._composite_is_populated(r) is True


# ── resolve_buildable_template ────────────────────────────────────────────────────────────

def test_unpopulated_composite_downgrades_to_1c_and_is_flagged():
    r = _rec([_p("Q22", 1e-6, compound=""), _p("Q61", 4e-3, compound="")])
    out = E.resolve_buildable_template(r)
    assert out["topology_template"] == "1C"
    assert E._DOWNGRADE_FLAG in out["interpretation_flags"]
    assert E.result_var_for(out) == "C_central"          # not the composite's Metabolite_C
    assert r["topology_template"] == "parent_metabolite"  # input not mutated


def test_a_composite_that_can_be_filled_becomes_pk_3m_9c():
    # PK_Parent_Metabolite is retired: parent CL/V, a formation clearance and the metabolite's
    # own CL/V are the same model on PK_3M_9C (one metabolite), which has a web simulator
    r = _rec([_p("Q22", 1e-6, compound="parent"), _p("Q61", 4e-3, compound="parent"),
              _p("Q370", 5e-7, compound="metab"), _p("Q61", 2e-3, compound="metab"),
              _p("Q22", 3e-7, compound="metab")])
    out = E.resolve_buildable_template(r)
    assert out["template_fit"]["pharmacolibrary"] == "PK_3M_9C"
    art = E.ModelArtifacts(drug="x", stem="S", population="p", record=out)
    mo, _ = E.render_model_body(art, model_name="M")
    assert ".PK_3M_9C(" in mo and "Models.PK_Parent_Metabolite" not in mo


def test_a_composite_that_cannot_be_filled_falls_back_to_1c_and_says_why():
    r = _rec([_p("Q22", 1e-6, compound="parent"), _p("Q61", 4e-3, compound="parent")])
    out = E.resolve_buildable_template(r)
    assert out["topology_template"] == "1C"
    assert any("not buildable on PK_3M_9C" in f for f in out["interpretation_flags"])


def test_non_composite_template_is_left_alone():
    r = _rec([_p("Q22", 1e-6, compound="")], template="2C")
    assert E.resolve_buildable_template(r) is r


def test_downgrade_is_idempotent():
    r = _rec([_p("Q22", 1e-6, compound=""), _p("Q61", 4e-3, compound="")])
    once = E.resolve_buildable_template(r)
    twice = E.resolve_buildable_template(once)
    assert twice["interpretation_flags"].count(E._DOWNGRADE_FLAG) == 1


def test_downgraded_record_renders_a_1c_model_with_the_papers_values():
    r = _rec([_p("Q22", 1.3166666666666666e-06, compound=""), _p("Q61", 0.004128, compound="")])
    r = E.resolve_buildable_template(r)
    art = E.ModelArtifacts(drug="clopidogrel", stem="Grafeneder_2024", population="hv", record=r)
    mo, defaulted = E.render_model_body(art)
    assert "PK_1C(" in mo and "Parent_Metabolite" not in mo
    assert "1.3166666666666666e-06" in mo and "0.004128" in mo
    assert not [d for d in defaulted if d.split("[")[0].lower() in ("cl", "vd", "v")]


# ── prune: graduated model clears its quarantine ghost ────────────────────────────────────

def test_prune_removes_quarantine_copy_when_shipped_copy_exists(tmp_path):
    models = tmp_path / "modelica"
    review = models / "_needs_review"
    review.mkdir(parents=True)
    mid = E.pk_model_id("clopidogrel", "Grafeneder_2024", "hv")
    (models / f"{mid}.mo").write_text("shipped")
    (models / f"{mid}.deviation.json").write_text("{}")
    (review / f"{mid}.mo").write_text("ghost")
    (review / f"{mid}.deviation.json").write_text("{}")
    other = E.pk_model_id("clopidogrel", "Other_2020", "reference")
    (review / f"{other}.mo").write_text("still quarantined, no shipped copy")

    E._prune_stale_models(models, "clopidogrel", keep_uids=["Grafeneder_2024::hv"])

    assert (models / f"{mid}.mo").exists()
    assert not (review / f"{mid}.mo").exists()
    assert not (review / f"{mid}.deviation.json").exists()
    assert (review / f"{other}.mo").exists()               # genuine quarantine untouched


def test_prune_removes_quarantine_ids_not_in_the_current_record_set(tmp_path):
    models = tmp_path / "modelica"
    review = models / "_needs_review"
    review.mkdir(parents=True)
    stale = E.pk_model_id("clopidogrel", "Old_2018", "reference")
    current = E.pk_model_id("clopidogrel", "Current_2024", "reference")
    (review / f"{stale}.mo").write_text("old id")
    (review / f"{stale}.deviation.json").write_text("{}")
    (review / f"{current}.mo").write_text("still current, quarantined")
    E._prune_stale_models(models, "clopidogrel", keep_uids=[],
                          quarantine_keep_uids=["Current_2024::reference"])
    assert not (review / f"{stale}.mo").exists()
    assert not (review / f"{stale}.deviation.json").exists()
    assert (review / f"{current}.mo").exists()
