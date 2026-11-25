"""A toxin must carry the name its literature uses, and no name that belongs to another.

T3DB records IUPAC and registry synonyms and no acronym, while toxicology papers write the
acronym almost exclusively. The identity checks all read the manifest's synonym list, so TCDD
papers were dropped as "models other drug(s)" — 1267-TCDD lost Emond_2005, Michalek_1999 and
Michalek_2002, 2378-TCDD lost Aylward_2005, Emond_2006 and Kossack_2023.

The two negative tests matter as much as the positive ones: the first version of this code
harvested parenthesised fragments out of chemical names and proposed 'II' for zinc, and gave the
bare 'TCDD' to all 22 tetrachloro positional isomers.
"""
from pharmacolib import toxin_synonyms as ts


def _m(common, synonyms=()):
    return {"common_name": common, "synonyms": list(synonyms)}


# ── derived congener shorthand ─────────────────────────────────────────────────
def test_only_the_2378_congener_is_named_and_only_by_the_bare_acronym():
    assert ts.congener_acronyms("2,3,7,8-Tetrachlorodibenzo-p-dioxin") == ["TCDD"]
    assert ts.congener_acronyms("2,3,7,8-Tetrachlorodibenzofuran") == ["TCDF"]


def test_another_positional_isomer_gets_nothing_at_all():
    """An unqualified 'TCDD' means the 2,3,7,8 isomer; 1,2,6,7-TCDD must not claim its papers.

    Nor does it get the position-qualified form. That was tried and removed: _screen_on_target
    substring-matches both ways, so a manifest holding '1,2,6,7-TCDD' matched a paper whose
    dose_compound was the bare 'TCDD' and 1267-TCDD accepted Michalek_1999 again.
    """
    for name in ("1,2,6,7-Tetrachlorodibenzo-p-dioxin",
                 "1,2,3,4-Tetrachlorodibenzo-p-dioxin",
                 "1,2,3,7,8-Pentachlorodibenzofuran",
                 "1,2,3,4,6,7,8-Heptachlorodibenzo-p-dioxin",
                 "3,4,6-Trichlorodibenzofuran",
                 "2,7-Dichlorodibenzo-p-dioxin"):
        assert ts.congener_acronyms(name) == [], name


def test_the_ring_system_steers_the_shorthand_tail():
    assert ts.congener_acronyms("2,3,7,8-Tetrachlorodibenzo-p-dioxin") == ["TCDD"]   # dioxin
    assert ts.congener_acronyms("2,3,7,8-Tetrachlorodibenzofuran") == ["TCDF"]       # furan


def test_brominated_congeners_use_the_b_tail():
    assert ts.congener_acronyms("2,3,7,8-Tetrabromodibenzofuran") == ["TBDF"]
    assert ts.congener_acronyms("2,3,7,8-Tetrabromodibenzo-p-dioxin") == ["TBDD"]


def test_a_non_congener_name_yields_nothing():
    for name in ("Cadmium", "Perfluorooctanoic acid", "", "Nickel chloride"):
        assert ts.congener_acronyms(name) == [], name


def test_a_name_numbering_a_position_above_nine_is_left_alone():
    """Not a congener of this ring system and it has no shorthand — never guess one."""
    assert ts.congener_acronyms(
        "1,2,3,4,6,7,8,9,10,10,11,11-Dodecachloro-1,4,4a,5a,6,9,9a,9b-"
        "octahydro-1,4:6,9-dimethanodibenzofuran") == []


def test_deca_and_nona_have_no_dioxin_shorthand():
    assert ts.congener_acronyms("1,2,3,4-Decachlorodibenzofuran") == []


# ── curated table ──────────────────────────────────────────────────────────────
def test_curated_names_are_added_for_a_non_congener():
    add = ts.extra_synonyms(_m("Perfluorooctanoic acid"), "perfluorooctanoic_acid")
    assert "PFOA" in add


def test_cesium_gains_the_word_its_papers_use():
    """Tanaka_2016 ('radiocesium') was refused by the substance gate for lacking this."""
    assert "radiocesium" in ts.extra_synonyms(_m("Cesium-137"), "cesium_137")


def test_the_shipped_table_actually_parses():
    """The guard for the silent failure: the first version of the file was invalid YAML, every
    curated name was inert and nothing said so. An empty table must not pass this."""
    table = ts.load_table()
    assert len(table) >= 20
    assert all(isinstance(v, list) and v for v in table.values())
    assert ts.TABLE.is_file()


def test_ambiguous_acronyms_are_deliberately_absent():
    """Each of these names a second, unrelated substance; see the table's header."""
    table = ts.load_table()
    flat = {n.lower() for names in table.values() for n in names}
    for bad in ("mda", "ddd", "dcm", "pcb", "pbde", "pah"):
        assert bad not in flat, bad


# ── no duplicates, no junk ─────────────────────────────────────────────────────
def test_a_name_the_manifest_already_has_is_not_added_again():
    m = _m("2,3,7,8-Tetrachlorodibenzo-p-dioxin", ["TCDD"])
    assert ts.extra_synonyms(m, "2378_tetrachlorodibenzo_p_dioxin") == []


def test_the_comparison_ignores_case():
    m = _m("2,3,7,8-Tetrachlorodibenzo-p-dioxin", ["tcdd"])
    assert ts.extra_synonyms(m, "2378_tetrachlorodibenzo_p_dioxin") == []


def test_enrich_is_idempotent():
    m = _m("2,3,7,8-Tetrachlorodibenzo-p-dioxin")
    assert ts.enrich(m, "2378_tetrachlorodibenzo_p_dioxin") == ["TCDD"]
    assert ts.enrich(m, "2378_tetrachlorodibenzo_p_dioxin") == []
    assert m["synonyms"] == ["TCDD"]


def test_nomenclature_fragments_are_never_proposed():
    """Oxidation states and CAS-index markers live in parentheses in chemical names. The
    withdrawn heuristic read them as acronyms and offered 'II' for zinc — a two-character token
    that would match almost any paper."""
    m = _m("Zinc chromate hydroxide (VI)",
           ["Chromic acid (H6CrO6), zinc salt (9CI)", "Zinc(II) chromate"])
    assert ts.extra_synonyms(m, "zinc_chromate_hydroxide") == []
