"""A table whose rows are substances and whose one parameter is named in the caption.

Aylward_2013 Table 4 prints dioxin congener half-lives: rows TCDD, PeCDD, …; columns three
estimation methods of this paper plus two other studies' values reprinted for comparison.
"""
from pharmacolib.pk import scholarv2 as v2
from pharmacolib.pk import substance_matrix as sm

CAP = ("Estimated half-lives of elimination (years) for selected dioxin congeners in the "
       "Seveso cohort")
TID = "Aylward_2013_table_4"
COLS = ["Apparent, concentration based", "Apparent, mass based", "Estimated intrinsic",
        "Flesch-Janys et al. 1996 (median)", "Rohde et al. 1999 (mean)"]
VALUES = {"TCDD": ["6.5", "7.0", "6.5", "7.2", "8.7"],
          "PeCDD": ["10.7", "11.6", "10.7", "15.7", "12.2"]}


def _rec(row, ci, value, *, tid=TID):
    col = COLS[ci]
    return {"label_verbatim": f"{row} — {col}", "value": value, "unit_verbatim": "years",
            "source": f"{tid}:row{list(VALUES).index(row)}:col{ci + 1}",
            "statistic": "estimate", "role_hint": "structural",
            "header_path": [{"text": col, "source": f"{tid}:header0:col{ci + 1}"}]}


def _table():
    return [_rec(row, ci, v) for row, vals in VALUES.items() for ci, v in enumerate(vals)]


def _names(*names):
    return {v2._norm(n) for n in names}


def _rewrite(records, names=("TCDD", "2,3,7,8-tetrachlorodibenzo-p-dioxin"),
             common="2,3,7,8-Tetrachlorodibenzo-p-dioxin"):
    return sm.rewrite(records, captions={TID: CAP}, target_names=_names(*names),
                      target_common_name=common)


def test_the_caption_names_one_parameter():
    assert sm.caption_parameter(CAP) == "Q57"
    assert sm.caption_parameter("Absorption half-lives of congeners") == "Q95"
    assert sm.caption_parameter("Distribution half-life and terminal half-life") is None
    assert sm.caption_parameter("Demographics of the cohort") is None


def test_only_this_substances_row_and_this_papers_columns_are_kept():
    out, notes = _rewrite(_table())
    assert {r["substance_row"] for r in out} == {"TCDD"}
    assert sorted(sm._column(r) for r in out) == sorted(COLS[:3])
    assert all(r["label_verbatim"].startswith(str(
        v2._load_ontology()["id_row"]["Q57"]["parameter_name"]).strip()) for r in out)
    assert all(r["parameter_from_caption"]["parameter_id"] == "Q57" for r in out)
    assert any("PeCDD" in n for n in notes)
    assert any("Flesch-Janys" in n and "not this paper's" in n for n in notes)


def test_a_position_prefixed_row_names_the_target_with_the_same_positions():
    recs = [dict(r, label_verbatim=r["label_verbatim"].replace("TCDD", "2,3,7,8-TCDD"))
            for r in _table()]
    out, _ = _rewrite(recs)
    assert {r["substance_row"] for r in out} == {"2,3,7,8-TCDD"}


def test_no_row_of_this_substance_drops_the_table():
    out, notes = _rewrite(_table(), names=("PCB 126",), common="PCB 126")
    assert out == [] and "no row names this substance" in notes[0]


def test_an_ordinary_parameter_table_is_left_alone():
    recs = [{"label_verbatim": f"{lbl} — Estimate", "value": "1", "source": f"{TID}:row{i}:col1",
             "header_path": [{"text": "Estimate"}]} for i, lbl in enumerate(["CL", "V1"])]
    out, notes = _rewrite(recs)
    assert out is recs and notes == []


def test_the_callers_records_are_not_annotated():
    recs = _table()
    _rewrite(recs)
    assert not any("interpret_notes" in r or "substance_row" in r for r in recs)


def test_each_estimation_method_is_its_own_record():
    out, _ = _rewrite(_table())
    other = {"label_verbatim": "Body weight — Mean", "value": "70", "source": "t2:row0:col1"}
    pops = sm.variant_split(out + [other])
    assert list(pops) == COLS[:3]
    for col, recs in pops.items():
        mine = [r for r in recs if r.get("substance_row")]
        assert len(mine) == 1 and sm._column(mine[0]) == col
        assert other in recs                       # another table's rows are shared


def test_a_single_kept_column_is_not_split():
    out, _ = _rewrite([r for r in _table() if sm._column(r) in (COLS[0], COLS[3])])
    assert sm.variant_split(out) == {}
