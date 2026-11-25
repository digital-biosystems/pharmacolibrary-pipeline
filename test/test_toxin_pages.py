"""Toxin category pages: T3DB category first, then chemical class (or element, if inorganic)."""
import json

from pharmacolib.docs import nav
from pharmacolib.docs import toxin_pages as tp


def test_an_inorganic_toxin_is_grouped_by_its_element_not_its_counter_ion():
    assert tp.element_of("Cadmium chloride") == "cadmium"
    assert tp.element_of("Sodium selenite") == "selenium"
    assert tp.element_of("Ammonium dichromate") == "chromium"
    assert tp.element_of("Sodium chloride") == "sodium"
    assert tp.element_of("Benzene") is None


def test_chem_class_levels():
    inorg = {"taxonomy": {"super_class": "Inorganic compounds",
                          "class": "Mixed metal/non-metal compounds"}}
    assert tp.chem_class(inorg, {"common_name": "Cadmium chloride"}) == "Cadmium and its compounds"
    org = {"taxonomy": {"super_class": "Organic compounds",
                        "class": "Organoheterocyclic compounds"}}
    assert tp.chem_class(org, {"common_name": "TCDD"}) == "Organoheterocyclic compounds"
    assert tp.chem_class({}, {"common_name": "Cesium-137"}) == "Cesium and its compounds"
    assert tp.chem_class({}, {"type": "Protein", "common_name": "Alpha-bungarotoxin"}) \
        == "Proteins and peptides"
    assert tp.chem_class({}, {"type": "Crystal", "common_name": "Tremolite asbestos"}) \
        == "Minerals and fibres"


def test_sidebar_groups_toxins_by_category_once_the_pages_exist(tmp_path):
    entries = {
        "toxin_benzene": {"slug": "benzene", "name": "Benzene", "dir": "toxin_benzene"},
        "toxin_parathion": {"slug": "parathion", "name": "Parathion", "dir": "toxin_parathion"},
    }
    flat = nav._toxin_section(entries, link_prefix="drugs", docs_dir=tmp_path)
    assert flat[0] == "- **Toxins**"
    (tmp_path / tp.META_FILE).write_text(json.dumps({"toxins": {
        "benzene": {"category": "AIR"}, "parathion": {"category": "PEST"}}}))
    lines = nav._toxin_section(entries, link_prefix="drugs", docs_dir=tmp_path)
    assert lines[0] == "- **Toxins by category**"
    i_pest = lines.index("  - [Pesticides](toxins/PEST.md)")
    i_air = lines.index("  - [Airborne pollutants](toxins/AIR.md)")
    assert i_pest < i_air                                   # specificity order, as the run groups
    assert "parathion" in lines[i_pest + 1] and lines[i_pest + 1].startswith("    - ")
    assert "benzene" in lines[i_air + 1]


def test_the_toxin_pass_keeps_the_toxin_index(tmp_path):
    # build_set --source toxins once deleted toxins/README.md as an old "set page"
    from pharmacolib.docs import build_set
    (tmp_path / "toxins").mkdir()
    (tmp_path / "toxins" / "README.md").write_text("# Toxins by category\n")
    build_set._drop_group_docs("toxins", docs_dir=tmp_path)
    assert (tmp_path / "toxins" / "README.md").is_file()
