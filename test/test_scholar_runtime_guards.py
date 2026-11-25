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
