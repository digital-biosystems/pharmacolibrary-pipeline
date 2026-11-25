"""The sidebar search must find a drug the KB knows but has not extracted.

Before this, search_doc held only drugs carrying extracted records, so "perindopril" returned
nothing — or a paper about cilazapril, a different drug in the same class. Every ATC drug is now
indexed, an unextracted one pointing at its ATC level-3 class page.
"""
import sqlite3

import pytest

from pharmacolib.export import sqlite as ex


@pytest.fixture
def conn():
    c = sqlite3.connect(":memory:")
    c.executescript(ex.SCHEMA)
    c.execute("INSERT INTO drug VALUES ('drug_cilazapril','cilazapril','C09AA08',0)")
    return c


def test_unextracted_drug_points_at_its_atc_class(conn, monkeypatch):
    monkeypatch.setattr(ex, "_ATC_CATALOG",
                        ({"cilazapril": "C09A", "perindopril": "C09A"},
                         {"C09A": "ACE INHIBITORS, PLAIN"}))
    rows = ex._catalog_rows(conn)
    by_label = {r[1]: r for r in rows}

    assert by_label["perindopril"] == ("drug", "perindopril", "C09A · not extracted yet",
                                       "atc/C09A")
    # the class itself is searchable by code AND by name
    assert by_label["C09A Ace Inhibitors, Plain"] == ("atc", "C09A Ace Inhibitors, Plain",
                                                      "ATC class", "atc/C09A")
    # a drug that HAS a page is not duplicated into a class link
    assert "cilazapril" not in by_label


def test_no_catalog_is_not_an_error(conn, monkeypatch):
    monkeypatch.setattr(ex, "_ATC_CATALOG", ({}, {}))
    assert ex._catalog_rows(conn) == []
