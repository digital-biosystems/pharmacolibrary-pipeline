"""pk.species: the screen's answer first, else title/abstract rules; docs mark only non-human."""
import yaml

from pharmacolib.pk import species as sp


def test_title_names_the_animal():
    assert sp.classify("Pharmacokinetics of Amoxicillin in the Cat", "") == "cat"
    assert sp.classify("Rational quinidine dosage regimen in Thoroughbred racehorses", "") == "horse"
    assert sp.classify("Population pharmacokinetics of metformin in patients with T2DM",
                       "Adults received 500 mg.") == "human"


def test_abstract_decides_when_the_title_is_silent():
    assert sp.classify("Kinetics of drug X", "Sprague-Dawley rats received 10 mg/kg; rats were "
                                             "sampled for 24 h.") == "rat"
    assert sp.classify("Metabolism of drug X", "Human liver microsomes in vitro.") == "human"
    assert sp.classify("Metabolism of drug X", "Incubation with hepatocytes in vitro.") == "in vitro"
    assert sp.classify("", "") == "unknown"


def test_screen_answers_normalise():
    assert sp.normalise("male Sprague-Dawley rats") == "rat"
    assert sp.normalise("healthy volunteers") == "human"
    assert sp.normalise("unknown") is None
    assert sp.normalise("canine") == "dog"
    assert sp.normalise("human + animal") == "human + animal"
    assert sp.normalise("humans and rats") == "human + animal"
    assert sp.normalise("other organism (Escherichia coli)") == "other organism"
    assert sp.normalise("other animal (Xenopus laevis)") == "other animal"
    assert sp.normalise("other animal (beagle dogs)") == "dog"


def test_llm_sources_come_before_the_rules(tmp_path):
    p = tmp_path / "papers"
    p.mkdir()
    (p / "_screenv2.yaml").write_text(yaml.safe_dump({"A_2020": {"species": "dogs"}}))
    (p / "_pk_relevance.yaml").write_text(yaml.safe_dump(
        {"C_2022": {"species": "cat", "p_nonhuman": 0.98}}))
    (p / "_species.yaml").write_text(yaml.safe_dump(
        {"C_2022": {"species": "horse", "p_nonhuman": 0.9, "written_by": {"model": "m"}}}))
    (p / "A_2020_metadata.yaml").write_text(yaml.safe_dump({"title": "PK in patients"}))
    (p / "B_2021_metadata.yaml").write_text(yaml.safe_dump({"title": "PK in goats"}))
    (p / "C_2022_metadata.yaml").write_text(yaml.safe_dump({"title": "PK of drug X"}))
    ps = sp.PaperSpecies(tmp_path)
    a = ps.of("A_2020::CL")
    assert (a["species"], a["source"], a["rules"]) == ("dog", "popPK screen", "human")
    assert ps.of("B_2021")["source"] == "rules" and ps.of("B_2021")["species"] == "goat"
    c = ps.of("C_2022")                                   # own LLM pass wins
    assert (c["species"], c["source"], c["p_nonhuman"], c["model"]) == ("horse", "llm", 0.9, "m")
    assert ps.of(None, guideline=True)["species"] == "human"
    assert sp.is_human("human") and sp.is_human("unknown") and not sp.is_human("goat")


def test_llm_answer_is_normalised_and_its_evidence_checked():
    import json

    class B:
        def complete_json(self, system, user, schema):
            return json.dumps({"species": "Domestic cats", "p_nonhuman": 0.97,
                               "evidence": "in six healthy cats"})
    got = sp.ask("PK of X", "X was given in six healthy cats.", make_backend_fn=lambda: B())
    assert got == {"species": "cat", "answer": "Domestic cats", "p_nonhuman": 0.97,
                   "evidence": "in six healthy cats", "evidence_found": True}
    got = sp.ask("PK of X", "X was given to dogs.", make_backend_fn=lambda: B())
    assert got["evidence_found"] is False


def test_relevance_answer_carries_species():
    from pharmacolib.pk import screen
    txt = ("relevance: 8\nextractability: 7\nverdict: relevant\nreason: x\n"
           "species: Sprague-Dawley rats\np_nonhuman: 0.99")
    assert screen._parse_response(txt)[:3] == (8, 7, "relevant")
    assert screen._parse_species(txt) == {"species": "Sprague-Dawley rats", "p_nonhuman": 0.99}
    assert screen._parse_species("relevance: 3") == {}


def test_ledger_species_table_and_tile(monkeypatch):
    from pharmacolib.docs import ledger
    stats = {"human": {"popPK": 731, "PD": 615, "PGx": 236}, "in vitro": {"popPK": 6, "PD": 562, "PGx": 1},
             "mouse": {"popPK": 7, "PD": 169, "PGx": 0}, "rat": {"popPK": 38, "PD": 131, "PGx": 0},
             "cat": {"popPK": 11, "PD": 3, "PGx": 0}}
    monkeypatch.setattr(ledger, "_species", lambda: stats)
    t = ledger._species_card(top=4)
    assert "by species" in t and ">731<" in t and "1 others" in t and "total" not in t
    tiles = ledger._tiles([])
    assert "<b>1,582 · 569 · 176 · 169</b>" in tiles
    assert "human · in vitro · mouse · rat" in tiles
