"""Drug CLASS entries (cannabinoids, ATC N02BG10): registry, query, prompt, T0 and the manifest."""
import yaml

from pharmacolib import drug_classes as dc
from pharmacolib.literature.fetch_pubmed import build_name_term
from pharmacolib.pk import reviewer_agent as ra


def test_registry_and_class_pages():
    e = dc.class_info("cannabinoids")
    assert e["wikipedia_title"] == "Cannabinoid" and e["wikidata_id"] == "Q422936"
    assert dc.is_class("drug_cannabinoids") and not dc.is_class("metformin")


def test_members_are_searched_in_pubmed():
    q = build_name_term({"generic_name": "cannabinoids", "synonyms": [], "brands": []})
    assert '"cannabinoids"[tiab]' in q and '"hexahydrocannabinol"[tiab]' in q and '"JWH-018"[tiab]' in q
    assert "cannabidiol" not in q                         # has its own entry
    assert "metformin" in build_name_term({"generic_name": "metformin", "synonyms": [], "brands": []})


def test_screens_are_told_the_class_rule():
    t = dc.target_label("cannabinoids")
    assert "DRUG CLASS" in t and "hexahydrocannabinol" in t and "cannabidiol" in t
    assert dc.target_label("metformin") == "metformin"


def test_t0_accepts_a_member_and_rejects_a_member_with_its_own_entry(tmp_path):
    pdir = tmp_path / "papers"
    pdir.mkdir()
    names = {"cannabinoids", *(n.lower() for n in dc.member_names("cannabinoids"))}
    hhc = {"stem": "S_2025", "measured_compound": "hexahydrocannabinol", "parameters": []}
    assert ra.check_analyte_identity(hhc, "cannabinoids", names, pdir)[0]["status"] == "pass"
    cbd = {"stem": "C_2024", "measured_compound": "cannabidiol", "parameters": []}
    c = ra.check_analyte_identity(cbd, "cannabinoids", names, pdir)[0]
    assert c["status"] == "fail" and c["blocking_reason"] == "member_has_own_entry" and "cannabidiol" in c["note"]
    # the same record in the cannabidiol folder is not a class folder: nothing to reject
    assert ra.check_analyte_identity(cbd, "cannabidiol", {"cannabidiol"}, pdir)[0]["status"] == "pass"


def test_own_entry_matching_needs_whole_words():
    assert dc.own_entry_of("cannabinoids", "Population PK of CBD in children")[0] == "cannabidiol"
    assert dc.own_entry_of("cannabinoids", "Rhythmic CBDX binding") is None


def test_manifest_fields(tmp_path):
    d = tmp_path / "drug_cannabinoids"
    d.mkdir()
    (d / "manifest.yaml").write_text("generic_name: cannabinoids\natc_codes: [N02BG10]\n", encoding="utf-8")
    assert dc.apply_manifest(d) is True and dc.apply_manifest(d) is False
    m = yaml.safe_load((d / "manifest.yaml").read_text(encoding="utf-8"))
    assert m["entity_kind"] == "class" and m["wikidata_id"] == "Q422936"
    assert m["wikipedia"].endswith("/Cannabinoid") and "cannabidiol" in m["class_own_entries"]
