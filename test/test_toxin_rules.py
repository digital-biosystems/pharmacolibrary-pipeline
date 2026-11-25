"""Toxin-only extraction rules (pk.toxin_rules) — each case is a record the first tg run lost."""
import pytest

from pharmacolib.pk import scholarv2 as v2
from pharmacolib.pk import substance_matrix as sm
from pharmacolib.pk import toxin_rules as tr


@pytest.fixture(scope="module")
def onto():
    return v2._load_ontology()


@pytest.mark.parametrize("pid,label,unit,want", [
    ("Q47", "T1/2(h)", "h", "Q57"),                                  # Tang_2016
    ("Q26", "LUNG CLEARANCE RATE", "d⁻¹", "Q47"),                    # Morris_1989
    ("Q22", "clearance half-times", "", "Q57"),                      # Morris_1990, no unit yet
    ("Q50", "Clearance rate constants k Lung (1/day)", "1/day", "Q47"),  # Shinohara NiO D
    ("Q100", "first half-life", "days", "Q59"),                      # Pfab_1996
    ("Q100", "second half-life", "days", "Q60"),
    ("Q91", "Urine Se (µg/d)", "µg/d", "DROP"),                      # Robinson_1997
    ("Q49", "ku", "", "DROP"),                                       # Lanctôt_2017
    ("Q49", "uptake rate", "L g-1 day-1", "DROP"),                   # Ma_2025
])
def test_the_unit_or_the_label_decides(onto, pid, label, unit, want):
    assert tr.relink_by_unit(pid, label, unit, onto)[0] == want


@pytest.mark.parametrize("pid,label,unit", [
    ("Q22", "CL", "L/h"), ("Q57", "t1/2", "h"), ("Q50", "urinary excretion rate constant", "1/d"),
    ("Q47", "ke", "1/d"),
])
def test_a_consistent_link_is_left_alone(onto, pid, label, unit):
    assert tr.relink_by_unit(pid, label, unit, onto) == (None, "")


def test_ranges_take_the_midpoint_and_say_so():
    txt = ("an estimated serum half-life ranging from 3.8 to 5.7 days. Despite moderate uptake "
           "rates (ku: 0.064-0.29 L g-1 day-1), fast elimination (ke: 0.79-3.37 day-1).")
    recs = {r["label_verbatim"]: r for r in tr.range_records(txt, compound="Tl", source="s")}
    hl = recs["serum half-life"]
    assert hl["value"] == "4.75" and hl["unit_verbatim"] == "days"
    assert hl["interval"] == ["3.8", "5.7"] and hl["estimate_type"] == "range_midpoint"
    assert recs["ke"]["unit_verbatim"] == "day-1"
    assert tr.range_records(txt, compound="Tl", source="s", already={"ke", "uptake rate",
                                                                     "serum half-life"}) == []


def test_toxicology_sentences_are_kept():
    s = ("Tl bioaccumulation remained low due to fast elimination (ke: 0.79-3.37 day-1), with "
         "biological half-lives as short as 0.21 days.")
    from pharmacolib.pk.review_params import _param_sentences
    assert _param_sentences(s, kw_re=tr.TOXIN_KW_RE).strip()


def test_activity_is_an_amount():
    assert tr.is_activity_unit("kBq") and tr.is_activity_unit("µCi/g")
    assert not tr.is_activity_unit("mg") and not tr.is_activity_unit("")


def test_prose_time_units():
    assert [tr.normalise_unit(u) for u in ("mo", "yr", "wk", "days")] == \
        ["month", "year", "week", "days"]


def _cell(row, col, value, i, j):
    return {"label_verbatim": f"{row} — {col}", "value": value, "unit_verbatim": "",
            "source": f"S_table_6:row{i}:col{j}", "header_path": [{"text": col}]}


def test_a_transposed_table_is_one_record_per_variant():
    col = "Clearance rate constants k Lung (1/day)"
    recs = [_cell(v, col, x, i, 1) for i, (v, x) in
            enumerate([("NiO A", "0.0022"), ("NiO B", "0.0031"), ("NiO C", "0.0044")])]
    link = lambda lbl: "Q47" if "rate constant" in lbl.lower() else v2.NIL_ID
    out, notes = tr.transpose_variant_tables(recs, link)
    assert notes and all(r["label_verbatim"].startswith(col) for r in out)
    assert list(sm.variant_split(out)) == ["NiO A", "NiO B", "NiO C"]


def test_an_ordinary_parameter_table_is_not_transposed():
    recs = [_cell("CL", "Estimate", "1", 0, 1), _cell("V", "Estimate", "2", 1, 1)]
    link = lambda lbl: {"CL": "Q22", "V": "Q61"}.get(lbl.split(" — ")[0], v2.NIL_ID)
    assert tr.transpose_variant_tables(recs, link) == (recs, [])
