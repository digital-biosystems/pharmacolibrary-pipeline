"""A toxin page's About: Wikipedia/Wikidata matched by identifier, then T3DB's short facts."""
import yaml

from pharmacolib import toxin_about as ta


def _toxin(tmp_path, wiki=True):
    d = tmp_path / "toxin_x"
    (d / "sources").mkdir(parents=True)
    (d / "manifest.yaml").write_text(yaml.safe_dump({
        "common_name": "X", "t3db_id": "T3D0073", "categories": ["Pollutant"],
        "cas_registry_number": "1746-01-6", "chebi_id": "28119"}))
    (d / "sources" / "t3db.yaml").write_text(yaml.safe_dump({
        "description": "T3DB's own words. (L1)",
        "route_of_exposure": "Oral (L177) ; inhalation (L177) ; dermal (L177)",
        "mechanism_of_toxicity": "It binds the AhR. It alters CYP1A1. It does a third thing.",
        "carcinogenicity": "1, carcinogenic to humans. (L135)",
        "min_risk_level": "Acute Oral: 0.0002 ug/kg/day (L134) \n\nChronic Oral: 0.000001 ug/kg/day (L134)",
        "health_effects": "Not Available"}))
    if wiki:
        (d / "sources" / "wikidata.yaml").write_text(yaml.safe_dump(
            {"qid": "Q52822", "id": "Q52822", "matched_by": "inchikey"}))
        (d / "sources" / "wikipedia.yaml").write_text(yaml.safe_dump({
            "title": "X", "requested_title": "X", "extract": "X is a dioxin.",
            "revision_id": 5, "wikidata_id": "Q52822"}))
    return d


def test_the_t3db_facts_are_short_and_carry_no_reference_markers(tmp_path):
    rows = dict(ta.facts(_toxin(tmp_path)))
    assert rows["Route of exposure"] == "oral, inhalation, dermal"
    assert rows["Mechanism of toxicity"] == "It binds the AhR. It alters CYP1A1. …"
    assert rows["Carcinogenicity"] == "IARC group 1, carcinogenic to humans."
    assert rows["Minimal risk levels (ATSDR)"] == \
        "Acute Oral: 0.0002 ug/kg/day; Chronic Oral: 0.000001 ug/kg/day"
    assert "Health effects" not in rows                      # 'Not Available' is left out
    assert not any("(L" in v for v in rows.values())


def test_about_leads_with_wikipedia_and_attributes_every_source(tmp_path):
    md = ta.markdown(_toxin(tmp_path))
    assert md.startswith("X is a dioxin.")
    assert "CC BY-SA 4.0" in md and "T3DB T3D0073" in md
    assert "Wikidata Q52822" in md and "CAS 1746-01-6" in md


def test_without_a_wiki_match_the_t3db_description_leads(tmp_path):
    md = ta.markdown(_toxin(tmp_path, wiki=False))
    assert md.startswith("T3DB's own words.")
    assert "the description above is T3DB's too" in md


def test_lethal_dose_treatment_and_body_fluids_are_added(tmp_path):
    d = _toxin(tmp_path)
    t = yaml.safe_load((d / "sources" / "t3db.yaml").read_text())
    t.update({"lethaldose": "714 mg/kg is the lethal dose (L1). It varies.",
              "treatment": "Chelation with DMSA (L2). A second sentence.",
              "biofluid_locations": "['Blood', 'Cerebrospinal Fluid (CSF)', 'Urine']"})
    (d / "sources" / "t3db.yaml").write_text(yaml.safe_dump(t))
    rows = dict(ta.facts(d))
    assert rows["Lethal dose"] == "714 mg/kg is the lethal dose. …"
    assert rows["Treatment"] == "Chelation with DMSA. …"
    assert rows["Detected in"] == "blood, cerebrospinal fluid, urine"


def test_the_wikipedia_intro_is_cut_to_a_few_sentences():
    long = "Methanol is a liquid. It is toxic. It burns. It is made from gas. It is common."
    assert ta._trim_intro(long) == "Methanol is a liquid. It is toxic. It burns."
    assert ta._trim_intro("One sentence only.") == "One sentence only."
