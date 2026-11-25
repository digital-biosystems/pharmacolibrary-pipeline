"""ADR evidence records: snippet and number guards, plausibility, record shape."""
from pharmacolib.pk import scholaradr as A

TEXT = ("Allopurinol is generally well tolerated, but a rash requiring cessation of therapy occurs "
        "in 1-2% of patients.  Of 150 patients, 12 developed neutropenia (8.0%) [3].")
SQ = A.squash(TEXT)


def _detail(**kw):
    d = {"term": "rash", "term_verbatim": "rash", "organ_class": "skin", "adr_type": "B_idiosyncratic",
         "mechanism": "hypersensitivity", "description": "d",
         "evidence_snippet": "a rash requiring cessation of therapy occurs in 1-2% of patients",
         "seriousness": [], "severity_grade": 0, "reversible": "unknown", "incidence_text": "1-2%",
         "incidence_percent_low": "1", "incidence_percent_high": "2", "n_events": "", "n_exposed": "",
         "denominator": "patients", "comparator_incidence": "", "effect_measures": [],
         "dose_response": "", "exposure_markers": [], "toxicology": [], "onset_text": "",
         "onset_low": "", "onset_high": "", "onset_unit": "", "population": "", "population_n": "",
         "risk_modifiers": [], "management": "", "monitoring": [], "evidence_kind": "review",
         "causality": ""}
    d.update(kw)
    return d


def _rec(**kw):
    return A.build_record("allopurinol", "Dalbeth_2021", _detail(**kw), {}, SQ, {}, model_label="t")


def test_squash_ignores_case_space_and_hyphens():
    assert A.snippet_found("A  RASH requiring\ncessation of therapy", SQ)
    assert not A.snippet_found("a rash requiring discontinuation of therapy", SQ)


def test_verified_record_is_provisional_with_fraction():
    r = _rec()
    assert r["status"] == "provisional" and r["incidence"]["fraction"] == [0.01, 0.02]
    assert r["adr_id"] == "allopurinol/rash/skin"


def test_missing_snippet_rejects():
    r = _rec(evidence_snippet="patients developed a severe liver failure within days")
    assert r["status"] == "rejected" and not r["snippet_verified"]


def test_number_not_in_text_goes_to_review():
    r = _rec(incidence_text="7%", incidence_percent_low="7", incidence_percent_high="7")
    assert r["status"] == "route_to_review" and any("7" in f for f in r["flags"])


def test_events_over_exposed_and_range():
    assert _rec(n_events="12", n_exposed="150")["status"] == "provisional"
    assert _rec(n_events="150", n_exposed="12")["status"] == "route_to_review"
    assert _rec(incidence_percent_low="120", incidence_percent_high="120")["status"] == "route_to_review"


def test_unsupported_seriousness_dropped():
    r = _rec(seriousness=["life_threatening", "medically_important"])
    assert r["seriousness"] == ["medically_important"]


def test_zero_fraction_from_multigrade_text_dropped():
    r = _rec(incidence_text="grade 1-4: 4 (8.0%)", incidence_percent_low="0", incidence_percent_high="0")
    assert r["incidence"]["fraction"] is None


def test_laboratory_step_with_analyte_is_a_lab_test():
    r = _rec(monitoring=[{"tier": "laboratory", "purpose": "detect", "method": "biopsy", "target": "CBC",
                          "analyte": "neutrophils", "frequency": "", "trigger": "", "action": ""}])
    assert r["monitoring"][0]["method"] == "lab_test"
