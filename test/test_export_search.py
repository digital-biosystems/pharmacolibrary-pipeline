"""The sidebar search's rows: drugs by name, BRANDS and salts through drug_alias.

drug_alias was fully populated (schema comment: the Query question box resolves "Plavix"
through it) but _build_search never indexed it — a brand returned nothing. These rows are
what pk-sidebar-search.js turns into a drug page's header card, so an alias hit must keep
the generic name in its detail and land on drugs/<slug>/.
"""
import sqlite3

from pharmacolib.export import sqlite as ex


def _schema(conn):
    # exactly the tables _build_search reads
    conn.executescript("""
    CREATE TABLE drug      (slug TEXT PRIMARY KEY, generic_name TEXT, atc_codes TEXT,
                            is_toxin INTEGER DEFAULT 0);
    CREATE TABLE drug_alias(alias TEXT, slug TEXT REFERENCES drug(slug), kind TEXT,
                            PRIMARY KEY (alias, slug));
    CREATE TABLE paper     (stem TEXT, drug_slug TEXT, title TEXT, year INTEGER);
    CREATE TABLE qcode     (parameter_id TEXT PRIMARY KEY, name TEXT, synonyms TEXT);
    CREATE TABLE record    (id INTEGER PRIMARY KEY, drug_slug TEXT);
    CREATE TABLE pgx_record(record_id INTEGER, gene TEXT);
    CREATE TABLE search_doc(kind TEXT, label TEXT, detail TEXT, href TEXT);
    """)
    conn.execute("INSERT INTO drug VALUES ('drug_clopidogrel', 'clopidogrel', 'B01AC04', 0)")
    conn.execute("INSERT INTO drug VALUES ('drug_metformin', 'metformin', 'A10BA02', 0)")
    for alias, kind in (("plavix", "brand"), ("iscover", "brand"),
                        ("clopidogrel hydrogen sulfate", "synonym")):
        conn.execute("INSERT INTO drug_alias VALUES (?, 'drug_clopidogrel', ?)", (alias, kind))
    conn.execute("INSERT INTO drug_alias VALUES ('glucophage', 'drug_metformin', 'brand')")
    conn.commit()


def _searched(monkeypatch):
    monkeypatch.setattr(ex, "_ATC_CATALOG", ({}, {}))   # keeps the test off the real KB
    conn = sqlite3.connect(":memory:")
    _schema(conn)
    n = ex._build_search(conn)
    return conn, n


def test_aliases_are_indexed_to_their_drug_page(monkeypatch):
    conn, n = _searched(monkeypatch)
    detail, href = conn.execute(
        "SELECT detail, href FROM search_doc WHERE label='plavix'").fetchone()
    assert href == "drugs/drug_clopidogrel/"
    assert "clopidogrel" in detail          # the generic name rides beside the alias
    kinds = dict(conn.execute("SELECT label, kind FROM search_doc WHERE href = "
                              "'drugs/drug_metformin/' AND kind IN ('brand', 'synonym')"))
    assert kinds.get("glucophage") == "brand"


def test_drug_rows_and_aliases_coexist_without_duplicates(monkeypatch):
    conn, n = _searched(monkeypatch)
    total = conn.execute(
        "SELECT COUNT(*) FROM search_doc WHERE label='clopidogrel'").fetchone()[0]
    assert total == 1                       # the generic name row only; the drug itself,
                                            # not one row per alias spelling of it
    assert n > 0