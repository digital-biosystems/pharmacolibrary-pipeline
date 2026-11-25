from pharmacolib.evaluation import truth as ct
def test_agree_accepts_matching_value_when_extracted_unit_missing():
    verdict = ct._agree(
        {"value": "0.08", "unit_verbatim": ""},
        {"value": "0.08", "unit": "L/kg/hr"},
        0.25,
    )

    assert verdict["agreement"] == "match"
    assert verdict["fold_error"] == 1.0


def test_fm_scheme_view_scores_nested_fm_as_symbols_and_per_metabolite_fractions():
    # Jung_2024: fm1/fm2 are the model's symbols; each metabolite forms at fm1·fm2 / (1−fm1)·fm2
    from pharmacolib.evaluation import score_pk as et
    rec = {"measured_compound": "clopidogrel",
           "fm_scheme": {"fractions": {"H4": "fm1*fm2", "CA": "(1-fm1)*fm2"},
                         "symbols": {"fm1": 0.125, "fm2": 0.96}},
           "parameters": [
               {"parameter_id": "Q22", "compound": "clopidogrel", "value": "9257.28"},
               {"parameter_id": "Q45", "compound": "H4", "label_verbatim": "fm1", "value": "0.125"},
               {"parameter_id": "Q45", "compound": "CA", "label_verbatim": "fm2", "value": "0.960"}]}
    got = et._params_map(et.fm_scheme_view(rec), by_compound=True)
    assert set(got) == {("Q22", ""), ("Q900", "fm1"), ("Q900", "fm2"),
                        ("Q45", "@h4"), ("Q45", "@ca")}
    assert float(got[("Q45", "@h4")]["value"]) == 0.12
    assert float(got[("Q45", "@ca")]["value"]) == 0.84
    # no scheme → unchanged
    rec.pop("fm_scheme")
    assert et.fm_scheme_view(rec) is rec
