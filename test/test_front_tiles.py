"""The intro template's numbers-section tiles and the About page's numbers table: one definition
(release_numbers.py), taken from the per-drug entry store; never hard-coded, and missing data
degrades to '—', not 0."""
import json

from pharmacolib.docs.build_set import (_scholar_table, domain_tiles, front_tiles,
                                                live_numbers)
from pharmacolib.docs.nav import INDEX_STORE


def _e(d, pk, pd, pgx, papers, rej=(0, 0, 0), params=10, models=0):
    return {"dir": d, "counts": {"pk": pk, "pd": pd, "pgx": pgx},
            "tally": {"pk": [pk, rej[0], 0], "pd": [pd, rej[1], 0], "pgx": [pgx, rej[2], 5]},
            "papers": papers, "parameters": {"counted": params, "all": params + 7},
            "models": {"pk": models, "pd": 0, "pgx": 0, "quarantined": 1 if models else 0}}


_STORE = {
    "drug_x": _e("drug_x", 3, 0, 1, ["10.1/a", "x/B_2002"], rej=(1, 0, 0), models=2),
    "drug_y": _e("drug_y", 1200, 2, 0, ["10.1/a", "y/C_2003"]),       # 10.1/a: the same paper as x's
    "drug_z": _e("drug_z", 0, 0, 0, []),                                # nothing counted
    "toxin_t": _e("toxin_t", 1, 0, 0, ["10.1/a", "t/D_2004"], params=5, models=4),
}


def _put(tmp_path, store=_STORE, params=777):
    (tmp_path / INDEX_STORE).write_text(json.dumps(store))
    (tmp_path / "data").mkdir(exist_ok=True)
    (tmp_path / "data" / "latest.json").write_text(json.dumps(
        {"file": "x.sqlite", "bytes": 1, "records": 7, "drugs": 3, "parameters": params}))


def test_live_numbers_split_drugs_and_toxins_and_dedupe_papers(tmp_path):
    _put(tmp_path)
    n = live_numbers(tmp_path)
    assert n["drugs"]["drugs"] == 2 and n["toxins"]["drugs"] == 1 and n["total"]["drugs"] == 3
    assert n["drugs"]["pk"] == {"counted": 1203, "rejected": 1, "other": 0}
    assert n["total"]["pk"]["counted"] == 1204
    assert n["drugs"]["papers"] == 3            # a, x/B, y/C
    assert n["toxins"]["papers"] == 2           # a, t/D
    assert n["total"]["papers"] == 4            # a is one paper in both scopes
    # parameter values of the counted records only (x 10 + y 10; the toxin's 5)
    assert (n["drugs"]["parameters"], n["toxins"]["parameters"], n["total"]["parameters"]) == (20, 5, 25)
    # generated models: pk + quarantined (x: 2 + 1; the toxin: 4 + 1); drugs with one
    assert (n["drugs"]["models"], n["toxins"]["models"], n["total"]["models"]) == (3, 5, 8)
    assert (n["drugs"]["drugs_with_models"], n["total"]["drugs_with_models"]) == (1, 2)


def test_papers_are_unknown_while_an_entry_predates_the_field(tmp_path):
    store = dict(_STORE)
    old = dict(store["drug_y"]); del old["papers"]
    store["drug_y"] = old
    _put(tmp_path, store)
    n = live_numbers(tmp_path)
    assert n["drugs"]["papers"] is None and n["total"]["papers"] is None
    assert front_tiles(tmp_path)["papers_records"] == "—"


def test_front_tiles(tmp_path):
    _put(tmp_path)
    assert front_tiles(tmp_path) == {"drugs": "3", "drugs_only": "2", "toxins_only": "1",
                                     "papers_records": "4", "parameters": "25"}


def test_missing_data_degrades_to_a_dash_not_zero(tmp_path):
    assert set(front_tiles(tmp_path).values()) == {"—"}


def test_domain_tiles_count_records_and_drugs_per_domain(tmp_path):
    _put(tmp_path)
    assert domain_tiles(tmp_path) == {
        "popPK": "1,204", "drugs_popPK": "3",
        "PD": "2", "drugs_PD": "1",
        "PGx": "1", "drugs_PGx": "1"}


def test_domain_tiles_without_a_store_are_dashes(tmp_path):
    assert set(domain_tiles(tmp_path).values()) == {"—"}


def test_scholar_table_is_the_before_review_block_with_the_split(tmp_path):
    t = _scholar_table(
        tmp_path,
        {"drugs": {"pk": 10, "pd": 5, "pgx": 2, "drugs": 3}, "toxins": {"pk": 4, "pd": 1, "pgx": 0, "drugs": 1},
         "papers_per_drug": 99},
        {"drugs": 7, "toxins": 6, "drug_count": 2, "toxin_count": 2, "version": "26.11"})
    assert "| Drugs and toxins with a scholar-extracted record | 3 | 1 | 4 |" in t
    assert "| popPK rows | 10 | 4 | 14 |" in t
    assert "| Papers with a scholar-extracted record (a paper once per drug) | | | 99 |" in t
    assert "26.11 library" in t and "| 7 | 6 | 13 |" in t
    assert _scholar_table(tmp_path, None, None) == ""
