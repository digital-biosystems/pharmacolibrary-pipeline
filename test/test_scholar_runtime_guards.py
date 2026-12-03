"""Stage exceptions seen in group runs ("stage exception (caught, run
continued)"): each cost a drug a whole stage. These pin the fixes."""
from pharmacolib.pk import scholar_agent
from pharmacolib.pk import scholarv2 as v2

CL = next(iter(v2._CL_IDS))
VC = next(iter(v2._VC_IDS))
Q = next(iter(v2._Q_IDS))
VP = next(iter(v2._VP_IDS))


def _c1(params: dict, template: str = "1C"):
    idx = {pid: [{"value": val}] for pid, val in params.items()}
    return v2._c1_half_life({"topology_template": template}, idx, {"half_lives": {"beta": 3.0}})


def test_c1_zero_clearance_is_skipped_not_raised():
    # ibuprofen 2026-10-08: review_params failed (ZeroDivisionError: float division by zero)
    out = _c1({CL: 0, VC: 10})
    assert [c["status"] for c in out] == ["skipped"]


def test_c1_zero_volume_is_skipped():
    assert _c1({CL: 5, VC: 0})[0]["status"] == "skipped"


def test_c1_two_compartment_zero_q_is_skipped():
    out = _c1({CL: 5, VC: 10, Q: 0, VP: 20}, template="2C")
    assert out[0]["status"] == "skipped"


def test_c1_positive_values_still_checked():
    out = _c1({CL: 5, VC: 10})
    assert out[0]["id"] == "C1_half_life_beta" and out[0]["status"] in ("pass", "fail")


def _model(compound, form):
    return {"parameters": [{"label_verbatim": "CL/F", "parameter_id": CL, "value": 5.0,
                            "compound": compound}],
            "_forms": form}


def test_compare_results_tolerates_null_compound_and_form(monkeypatch):
    # clopidogrel 2026-11-03: second_cross_check failed (TypeError: '<' not supported
    # between instances of 'str' and 'NoneType')
    monkeypatch.setattr(v2, "_eqvar_effects_for",
                        lambda params, pid: [{"form": None}, {"form": "power"}])
    out = v2.compare_results(_model(None, None), _model("", None), {}, {})
    assert "cross_check" in out


def test_preload_imports_every_stage_module():
    # dbs 2026-11-03: a lazily imported scholarpd met a fetch_pubmed loaded hours earlier
    scholar_agent.preload_stage_modules()
    import sys
    missing = [m for m in scholar_agent._STAGE_MODULES
               if f"pharmacolib.{m}" not in sys.modules]
    assert not missing


def _read(value):
    return {"parameters": [{"label_verbatim": "CL/F", "parameter_id": CL, "value": value}]}


def _xcheck(tmp_path, monkeypatch, primary, secondary):
    monkeypatch.setattr(v2, "papers_dir", lambda drug: tmp_path)
    return v2.second_cross_check("x", primary, secondary_model="m2", secondary_interpreted=secondary,
                                 secondary_screen={})


def test_second_reader_other_split_matches_closest_reading(tmp_path, monkeypatch):
    # bare primary against two split readings: the one that agrees is the match
    res = _xcheck(tmp_path, monkeypatch, {"P_2020": _read(5.0)},
                  {"P_2020::A": _read(9.0), "P_2020::B": _read(5.0)})
    cc = res["P_2020"]["cross_check"]
    assert cc["matched_secondary"] == "P_2020::B"
    assert cc["summary"]["n_compared"] > 0 and "note" not in cc


def test_second_reader_split_primary_against_other_splits(tmp_path, monkeypatch):
    res = _xcheck(tmp_path, monkeypatch, {"P_2020::A": _read(5.0)},
                  {"P_2020::X": _read(5.0), "P_2020::Y": _read(1.0)})
    assert res["P_2020::A"]["cross_check"]["matched_secondary"] == "P_2020::X"


def test_second_reader_no_reading_of_the_paper_stays_no_model(tmp_path, monkeypatch):
    res = _xcheck(tmp_path, monkeypatch, {"P_2020": _read(5.0)}, {"Q_2019": _read(5.0)})
    assert res["P_2020"]["cross_check"]["note"] == "secondary extraction produced no model"


def test_compare_results_pairs_rows_whose_compound_tag_differs():
    # atorvastatin Karvaly_2021: the same three values tagged with different compounds were
    # six one-sided fields (agreement 0.3); paired, they agree
    def m(comp):
        return {"parameters": [
            {"label_verbatim": "Median Ka (range, 1/h)", "parameter_id": "Q49", "value": "1.74", "compound": comp},
            {"label_verbatim": "Median V/F (range, L)", "parameter_id": "Q76", "value": "358", "compound": comp}]}
    out = v2.compare_results(m("atorvastatin+atorvastatin lactone"), m("atorvastatin"),
                             {"primary_analyte": "atorvastatin+atorvastatin lactone"},
                             {"primary_analyte": "atorvastatin"})["cross_check"]
    assert not [f for f in out["fields"] if f["agreement"] == "only_one_extracted"]
    assert [f["path"] for f in out["fields"] if f["agreement"] == "mismatch"] == ["screen.primary_analyte"]


def test_llm_vss_needs_a_steady_state_cue(monkeypatch):
    # doxazosin Kaye_1986: "Volume of distribution (l kg-1)" linked Vss by the verifier
    monkeypatch.setattr(v2, "_llm_link_ontology", lambda *a, **k: "Q65")
    lk = v2.link_parameter("distribution (1 kg-')", "", "L/kg", make_backend_fn=lambda: None)
    assert lk["parameter_id"] == "Q61" and lk["link_method"] == "llm_vss_refused"
    lk = v2.link_parameter("volume at steady state (l kg-')", "", "L/kg", make_backend_fn=lambda: None)
    assert lk["parameter_id"] == "Q65"
    for generic in ("Volume of distribution (l/kg)", "Vd (L)", "apparent volume", "distribution volume"):
        assert v2._generic_volume_label(generic), generic
    for vss in ("Vssd (L/kg)", "(Vd)ss (L)", "Vd ,, (liters)", "V₉ss (L/kg)", "VssWGTBL",
                "distribution volume at assumed distribution equilibrium", "Total volume of distr. (l)"):
        assert not v2._generic_volume_label(vss), vss
