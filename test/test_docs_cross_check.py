"""The two-model cross-check must be visible on a record page: a badge beside the status and
a block naming the pair, the agreement and every field the readings differ on."""
from pharmacolib.docs import build as b


ELEVATE = {"models": {"primary": "qwen3.8:27b-mtp-q8_0", "secondary": "gpt-oss:120b"},
           "summary": {"n_compared": 6, "n_agree": 6, "n_mismatch": 0, "agreement_rate": 1.0},
           "status_effect": "elevate",
           "fields": [{"path": "model.links", "primary": [], "secondary": [], "agreement": "exact"}]}
BLOCK = {"models": {"primary": "qwen3.8:27b-mtp-q8_0", "secondary": "gpt-oss:120b"},
         "summary": {"n_compared": 8, "n_agree": 4, "n_mismatch": 2, "agreement_rate": 0.5},
         "status_effect": "block",
         "fields": [{"path": "parameters[clearance]", "primary": 11.3, "secondary": None,
                     "agreement": "only_one_extracted"},
                    {"path": "screen.primary_analyte", "primary": "x", "secondary": "x",
                     "agreement": "exact"}]}


def test_badge_says_what_happened():
    assert "cross-checked" in b._xc_badge(ELEVATE)
    assert "pk-badge--green" in b._xc_badge(ELEVATE)
    assert "disputed" in b._xc_badge(BLOCK)
    assert "pk-badge--red" in b._xc_badge(BLOCK)
    assert "gpt-oss:120b" in b._xc_badge(BLOCK)        # the pair is in the tooltip


def test_no_badge_when_no_check_ran():
    assert b._xc_badge({}) == ""
    assert b._xc_badge({"status_effect": "something_else"}) == ""


def test_block_lists_only_the_disagreeing_fields():
    md = "\n".join(b._render_cross_check(BLOCK))
    assert "`gpt-oss:120b`" in md
    assert "0.5 (4/8 fields)" in md                    # n_agree, not n_compared - n_mismatch
    assert "1 field discrepancy" in md
    assert "`parameters[clearance]`" in md
    assert "screen.primary_analyte" not in md          # agreeing fields are not listed
    assert "retained regardless of cross-check verdict" in md


def test_full_agreement_says_so_without_a_table():
    md = "\n".join(b._render_cross_check(ELEVATE))
    assert "All readers agree" in md
    assert "<details>" not in md


# ── several readers ──────────────────────────────────────────────────────────────
TWO_READERS = {
    "models": {"primary": "qwen3.8:27b-mtp-q8_0", "secondary": "gpt-5.6-terra"},
    "readers": {
        "gpt-oss:120b": {"status_effect": "elevate", "agreement_rate": 1.0,
                         "n_compared": 6, "n_agree": 6, "fields": []},
        "gpt-5.6-terra": {"status_effect": "block", "agreement_rate": 0.5,
                          "n_compared": 8, "n_agree": 4,
                          "fields": [{"path": "parameters[clearance]", "primary": 11.3,
                                      "secondary": None, "agreement": "only_one_extracted"}]},
    },
}
BOTH_AGREE = {
    "models": {"primary": "qwen3.8:27b-mtp-q8_0", "secondary": "gpt-5.6-terra"},
    "readers": {
        "gpt-oss:120b": {"status_effect": "elevate", "agreement_rate": 1.0, "fields": []},
        "gpt-5.6-terra": {"status_effect": "elevate", "agreement_rate": 1.0, "fields": []},
    },
}


def test_a_second_reader_is_added_not_substituted():
    md = "\n".join(b._render_cross_check(TWO_READERS))
    assert "`gpt-oss:120b`" in md and "`gpt-5.6-terra`" in md
    assert "1 of 2 readers agree" in md


def test_one_disagreeing_reader_is_outvoted_by_one_that_agrees():
    """Operator policy 2026-12-03: a reader that agrees, with the first reading, outvotes one
    that contradicts ('majority'). Alone, or backed by a reader below the agreement threshold,
    the contradiction still disputes the record."""
    assert b._xc_combined(TWO_READERS)["verdict"] == "majority"
    assert "majority" in b._xc_badge(TWO_READERS) and "1/2" in b._xc_badge(TWO_READERS)
    low = {"readers": {**TWO_READERS["readers"], "gpt-oss:120b": {
        "status_effect": "flag", "agreement_rate": 0.4, "n_compared": 10, "n_agree": 4, "fields": []}}}
    assert b._xc_combined(low)["verdict"] == "disputed"
    assert "disputed" in b._xc_badge(low)


def test_confirmed_needs_every_reader():
    assert b._xc_combined(BOTH_AGREE)["verdict"] == "confirmed"
    badge = b._xc_badge(BOTH_AGREE)
    assert "cross-checked ✓ 2/2" in badge


def test_a_single_reader_record_still_renders_the_old_way():
    """Records written before the readers list are shown as one reader."""
    assert [m for m, _ in b._xc_readers(ELEVATE)] == ["gpt-oss:120b"]
    assert b._xc_combined(ELEVATE)["verdict"] == "confirmed"
    assert "2/" not in b._xc_badge(ELEVATE)            # no count for a single reader


def test_absent_check_renders_nothing():
    assert b._render_cross_check({}) == []


def test_entry_falls_back_to_the_paper_stem():
    cache = {"Smith_2020": {"cross_check": ELEVATE}}
    assert b._xc_entry(cache, "Smith_2020::elderly") == ELEVATE
    assert b._xc_entry(cache, "Other_2021") == {}


def test_badge_legend_lists_status_and_cross_check():
    md = "\n".join(b._badge_legend())
    for word in ("Curated (human-checked)", "Reproduces paper", "Reproduces with caveats",
                 "Needs review", "Not simulated", "Rejected",
                 "stale", "cross-checked ✓", "cross-check: disputed"):
        assert word in md, word
    assert "independent" in md          # the two badge families are explained as separate


def test_split_records_are_not_rendered_twice():
    """interpret/validate key a scenario split '{paper}::{scenario}' while the review groups
    its keys under the paper, so the paper stem and each split key both emitted the record."""
    class _A:
        review = {"Smith_2020::base": {"review": {}}, "Smith_2020::final": {"review": {}}}
        interpret = {"Smith_2020::base": {"parameters": []}, "Smith_2020::final": {"parameters": []}}
        validate = {"Smith_2020::base": {}, "Smith_2020::final": {}}
        screen = locate = curated = overrides = {}
        pubmed = {}
        dir = __import__("pathlib").Path("knowledgebase/drugs/drug_metformin")
        def upstream_time(self, stem): return None
    recs = b._records(_A(), "smith")
    assert sorted(r["key"] for r in recs) == ["Smith_2020::base", "Smith_2020::final"]


def test_split_record_carries_its_own_interpret_payload(tmp_path):
    """The loop is keyed by the paper stem when a review exists, but interpret/validate are
    keyed by the SCENARIO key — so a split rendered 'No resolved parameters' over a Models
    tab offering the built bundle (metformin Mak_2023::focei_estimates)."""
    class _A:
        review = {"Smith_2020::focei": {"review": {"final_status": "accepted_with_caveats"}},
                  "Smith_2020::saem": {"review": {"final_status": "accepted_with_caveats"}}}
        interpret = {"Smith_2020::focei": {"parameters": [{"parameter_id": "Q22", "value": 1}]},
                     "Smith_2020::saem": {"parameters": [{"parameter_id": "Q22", "value": 2}]}}
        validate = {"Smith_2020::focei": {"scholar_validation": {"provisional_status": "extracted"}},
                    "Smith_2020::saem": {"scholar_validation": {"provisional_status": "extracted"}}}
        screen = locate = curated = overrides = {}
        pubmed = {}
        dir = __import__("pathlib").Path("knowledgebase/drugs/drug_metformin")
        def upstream_time(self, stem): return None
    recs = {r["key"]: r for r in b._records(_A(), "smith")}
    assert len(recs) == 2
    assert recs["Smith_2020::focei"]["interpret"]["parameters"][0]["value"] == 1
    assert recs["Smith_2020::saem"]["interpret"]["parameters"][0]["value"] == 2
    assert recs["Smith_2020::saem"]["validate"].get("provisional_status") == "extracted"


def test_caveat_is_spelled_out_without_a_model():
    rv = {"final_status": "accepted_with_caveats",
          "advisory_reasons": ["covariates_not_exercised"],
          "checks": [{"id": "T2_covariates_not_exercised", "status": "fail", "kind": "covariate",
                      "note": "record has covariate_effects but the engineer simulated only the "
                              "reference individual"}]}
    rows = b._caveat_lines(rv)
    assert rows and rows[0][0] == "covariates_not_exercised"
    assert "covariate" in rows[0][1] and "Reference-individual" in rows[0][1]
    note = "\n".join(b._caveat_note(rv))
    assert note.startswith("> **Caveat** (`covariates_not_exercised`)")
    assert "covariates_not_exercised" in b._caveat_tip(rv)


def test_unknown_caveat_falls_back_to_the_check_note():
    rv = {"advisory_reasons": ["something_new"],
          "checks": [{"id": "something_new", "status": "fail", "kind": "covariate",
                      "note": "the reviewer's own words"}]}
    assert b._caveat_lines(rv)[0][1] == "the reviewer's own words"


def test_no_caveat_no_note():
    assert b._caveat_lines({"advisory_reasons": []}) == []
    assert b._caveat_note({}) == []
    assert b._caveat_tip({}) == ""


# ── a rejection must be explained by what blocked it ───────────────────────────
def test_guidance_explains_a_rejection_with_its_blocking_reason():
    """allopurinol Chu_2022 carried a red 'rejected' badge over the words 'every check the
    reviewer could run passed … promote to curated if it should be an exemplar'. The reviewer's
    checks pass vacuously on a record with no parameters; the blocking reason is the answer —
    re-said in plain words for a review written before the reviewer did so itself."""
    from pharmacolib.docs import build as B
    rv = {"final_status": "rejected",
          "blocking_reasons": ["missing key parameters — none reported by this paper"],
          "reviewer_guidance": {"problem": "every check the reviewer could run passed",
                                "actions": ["Confirm the model card and promote to 'curated'"]}}
    out = "\n".join(B._render_guidance(rv))
    assert "**The paper reports none of the model's key parameters.**" in out
    assert "every check the reviewer could run passed" not in out
    assert "promote to 'curated'" not in out


def test_guidance_is_a_statement_then_detail_without_advice_or_owner():
    """The fosphenytoin Tanaka_2013 note read "Why: … a core parameter had no value … How to
    address: Check _transcribev2.yaml … owner: scholar". The page now says WHICH value and why
    it is missing, and nothing about pipeline files, stages or agents."""
    from pharmacolib.docs import build as B
    rec = {"measured_compound": "phenytoin", "parameters": [
        {"parameter_id": "Q22", "name": "CL", "value": 1.61, "unit_verbatim": "L/h",
         "compound": "phenytoin"},
        {"parameter_id": "Q63", "name": "V1", "value": 20.3, "unit_verbatim": "L",
         "compound": "phenytoin"}]}
    rv = {"final_status": "model_quarantined", "route_to": "scholar",
          "blocking_reasons": ["model_quarantined: Vd left at base-class defaults"],
          "reviewer_guidance": {"problem": "the engineer built the model but a core parameter",
                                "actions": ["Check _transcribev2.yaml for the parameter"],
                                "owner": "scholar"}}
    cc = {"readers": {"gpt-oss:120b": {"status_effect": "block", "fields": [
        {"path": "model.links", "agreement": "differ",
         "primary": [["fosphenytoin sodium", "phenytoin", "metabolism"]], "secondary": []},
        {"path": "values[Q22]", "agreement": "differ", "primary": 1.61, "secondary": 1.48}]}}}
    out = "\n".join(B._render_guidance(rv, cc=cc, record=rec, drug="fosphenytoin",
                                        names={"fosphenytoin sodium"}))
    lines = [x for x in out.splitlines() if x.strip()]
    assert lines[1] == ("**No value for fosphenytoin's volume of distribution — all 2 extracted "
                        "parameters describe phenytoin, not fosphenytoin.**")
    assert "Extracted — phenytoin: CL 1.61 L/h, V1 20.3 L." in out
    assert "fosphenytoin sodium → phenytoin (metabolism)" in out and "the links between" in out
    assert "marked disputed" in out
    for gone in ("Why:", "How to address", "owner", "_transcribev2", "scholar", "engineer"):
        assert gone not in out, gone


def test_guidance_of_an_accepted_record_keeps_its_caveat():
    from pharmacolib.docs import build as B
    rv = {"final_status": "accepted_with_caveats",
          "blocking_reasons": [], "advisory_reasons": ["T2_covariates_not_exercised"],
          "reviewer_guidance": {"summary": "Accepted with a caveat: the covariate scenarios "
                                           "were not simulated.", "detail": "The base model "
                                "was simulated but not the covariate effects."}}
    out = "\n".join(B._render_guidance(rv))
    assert "**Accepted with a caveat: the covariate scenarios were not simulated.**" in out
    assert "The base model was simulated" in out


def test_dose_note_claims_the_default_only_when_it_is_one():
    from pharmacolib.docs import build as B
    wrong = "simulator's default is used"
    assert B._paper_doses({"dose_source": "curated model"}, 300.0).startswith(" _The dose is the curated")
    assert wrong not in B._paper_doses({}, 300.0)            # clopidogrel Jung_2024: no claim
    assert wrong in B._paper_doses({}, 100.0)                 # legacy payload at the default
    assert wrong in B._paper_doses({}, 100.0, iv=True)        # old engineer: 100 mg IV too
    assert wrong in B._paper_doses({"dose_source": "library default"}, 10.0, iv=True)
    assert "WHO ATC DDD 75 mg oral" in B._paper_doses({"dose_source": "WHO ATC DDD 75 mg oral (B01AC04)"}, 75.0)
    assert B._paper_doses({"paper_doses_mg": [300, 75]}, 300.0) == " Doses in the paper: 300, 75 mg."


def test_an_implausible_dose_power_reference_is_not_a_dose():
    from pharmacolib.pk import doses
    ref = {"bioavailability": {"value_expression": "(Dose/80000)β Fdose"}}
    mg, src = doses.default_dose(ref, "", iv=False)
    assert (mg, src) == (100.0, "library default")


def test_pd_table_names_each_record_and_says_what_it_is():
    """allopurinol Chu_2022 rendered three identical 'Chu_2022' rows (hypoxanthine, uric acid,
    xanthine): the link now carries the record suffix and an 'about' cell says what it is."""
    from pharmacolib.docs import build as B
    rec = {"response": {"name": "hypoxanthine", "abbrev": "Hx", "unit_verbatim": "mg/L"},
           "driver": {"driver_compound": "allopurinol and oxypurinol", "kind": "cited_pk",
                      "pk_stem": "Chu_2024"},
           "model_family": "indirect_response_i", "effect_direction": "inhibition"}
    rows = [{"key": "Chu_2022::Hx", "stem": "Chu_2022", "rec": rec, "id": "pd_Chu_2022_Hx",
             "status": "extracted", "citation": {"citation": "Chu 2022", "doi": ""}}]
    out = B._render_domain_table("Pharmacodynamics (PD)", rows, "allopurinol", None,
                                 about=B._pd_about)
    assert "| status | detail | about | model | citation | doi |" in out
    assert "[Chu_2022_Hx](" in out
    assert "hypoxanthine ← allopurinol and oxypurinol · indirect response" in out
    s = B._pd_sentence(rec, "allopurinol")
    assert s.startswith("Allopurinol and oxypurinol (concentrations from the PK model of Chu_2024) drive hypoxanthine")
    assert B._param_role({"category_id": "G3"}) == "PK (driver)"
    assert B._param_role({"category_id": "G11"}) == "PD (effect)"


def test_model_availability_reads_the_files(tmp_path, monkeypatch):
    from pharmacolib import paths
    from pharmacolib.docs import build as B
    d = tmp_path / "drug_x"
    (d / "models" / "fmu_params").mkdir(parents=True)
    (d / "models" / "modelica" / "_needs_review").mkdir(parents=True)
    (d / "models" / "fmu_params" / "X_A_params.json").write_text("{}")
    (d / "models" / "modelica" / "X_B.mo").write_text("model X_B end X_B;")
    (d / "models" / "modelica" / "_needs_review" / "X_C.mo").write_text("")
    monkeypatch.setattr(paths, "find_drug_dir", lambda n: d)
    assert B._model_availability("x", "X_A")["cell"] == "▶ model + simulator"
    assert B._model_availability("x", "X_B")["kind"] == "model"
    assert B._model_availability("x", "X_C")["kind"] == "held back"
    assert B._model_availability("x", "X_D")["cell"] == "—"


# ── a reader that answered nothing ─────────────────────────────────────────────────
# Cross-checks written before the 'secondary_empty' stamp: every field null, nothing agreed.
EMPTY = {"models": {"primary": "qwen3.8:27b-mtp-q8_0", "secondary": "gpt-oss:120b"},
         "summary": {"n_compared": 4, "n_agree": 0, "agreement_rate": 0.0},
         "status_effect": "block",
         "fields": [{"path": "model_family", "primary": "emax", "secondary": None,
                     "agreement": "mismatch"},
                    {"path": "driver_compound", "primary": "x", "secondary": None,
                     "agreement": "mismatch"}]}


def test_empty_reader_is_no_answer_not_disputed():
    from pharmacolib.pk.scholarv2 import reader_is_empty
    assert reader_is_empty(EMPTY)
    assert not reader_is_empty(BLOCK)                  # agreed on 4 fields, missed one
    badge = b._xc_badge(EMPTY)
    assert "no answer" in badge and "disputed" not in badge
    md = "\n".join(b._render_cross_check(EMPTY))
    assert "no answer" in md and "discrepanc" not in md.split("Cross-check definitions")[0]


def test_empty_reader_does_not_count_against_another():
    two = {"readers": {"gpt-oss:120b": {**EMPTY, "checked_at": "2026-10-01"},
                       "glm-5.3-flash": {"status_effect": "elevate", "agreement_rate": 1.0,
                                         "n_compared": 4, "n_agree": 4, "fields": [],
                                         "checked_at": "2026-11-14"}}}
    assert b._xc_combined(two)["verdict"] == "confirmed"
