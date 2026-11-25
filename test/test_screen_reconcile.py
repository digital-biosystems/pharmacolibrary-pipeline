"""popPK screen: an answer that contradicts itself is decided by its own evidence."""

from pharmacolib.pk import scholarv2 as v2


def screen(compound_fields, **kw):
    return {"is_poppk": "yes", "paper_class": "exposure_response", "dose_compound": "ibuprofen",
            "primary_analyte": "ibuprofen",
            "compounds": [{"name": "ibuprofen", **compound_fields}], **kw}


def test_exposure_response_with_the_drugs_own_parameters_is_not_excluded():
    # Brown_1998: is_poppk=yes, ibuprofen measured with ka/tlag/β, class 'no kinetic model'.
    assert v2._pop_pk_exclusion_reason(screen({"measured": "yes", "has_parameters": "yes"})) is None


def test_exposure_response_without_the_drugs_kinetics_is_still_excluded():
    reason = v2._pop_pk_exclusion_reason(screen({"measured": "yes", "has_parameters": "no"}))
    assert reason and reason.startswith("exposure_response")


def test_parameters_of_another_compound_do_not_rescue_the_paper():
    r = screen({"measured": "no", "has_parameters": "no"})
    r["compounds"].append({"name": "acetaminophen", "measured": "yes", "has_parameters": "yes"})
    assert v2._pop_pk_exclusion_reason(r)


def test_biomarker_turnover_is_excluded_regardless():
    r = screen({"measured": "yes", "has_parameters": "yes"}, paper_class=v2.BIOMARKER_PAPER_CLASS)
    assert v2._pop_pk_exclusion_reason(r)


def test_prompt_states_pkpd_papers_are_drug_pk():
    text = v2._SCREEN_PROMPT.format(grobid_sections="x", target_drug="ibuprofen")
    assert "integrated or sequential PK/PD" in text and "never\n  paper_class=exposure_response" in text


def _rejection(**kw):
    return {"is_poppk": "no", "paper_class": "drug_pk", "software": "NONMEM", **kw}


def test_contradicted_rejection_is_recognised_narrowly():
    assert v2._contradicted_rejection(_rejection())
    assert not v2._contradicted_rejection(_rejection(is_poppk="yes"))
    assert not v2._contradicted_rejection(_rejection(software="unknown"))
    assert not v2._contradicted_rejection(_rejection(paper_class="nca"))


def _run_screen(tmp_path, monkeypatch, answers):
    from types import SimpleNamespace
    from pharmacolib.pk import screen_schema
    papers = tmp_path / "papers"
    papers.mkdir()
    monkeypatch.setattr(v2.paths, "find_drug_dir", lambda _: tmp_path)
    monkeypatch.setattr(v2, "papers_dir", lambda _: papers)
    monkeypatch.setattr(v2, "_drug_name_set", lambda *a, **k: {"metformin"})
    monkeypatch.setattr(v2, "group_papers",
                        lambda *a, **k: [SimpleNamespace(stem="Sinnappah_2020", is_metadata=True)])
    monkeypatch.setattr(v2, "metadata_abstract", lambda *a: "abstract text")
    monkeypatch.setattr(v2, "make_backend", lambda *a: object())
    prompts = []
    monkeypatch.setattr(screen_schema, "ask", lambda b, s, u, *a, **k: prompts.append(u) or "r")
    replies = iter(answers)
    monkeypatch.setattr(v2, "_parse_screen_response", lambda _r: dict(next(replies)))
    return v2.screen("metformin", backend="ollama"), prompts


def test_contradicted_rejection_gets_one_different_second_reading(tmp_path, monkeypatch):
    yes = _rejection(is_poppk="yes", dose_compound="metformin", primary_analyte="metformin")
    kept, prompts = _run_screen(tmp_path, monkeypatch, [_rejection(), yes])
    assert kept == {"Sinnappah_2020"}
    assert len(prompts) == 2 and prompts[0] != prompts[1]


def test_consistent_rejection_is_asked_once(tmp_path, monkeypatch):
    kept, prompts = _run_screen(tmp_path, monkeypatch, [_rejection(software="none")])
    assert kept == set() and len(prompts) == 1


def test_empty_rejection_gets_a_second_reading():
    # Brown_1998: is_poppk=no with every field 'unknown' — a failed reading, not a verdict.
    empty = {"is_poppk": "no", "paper_class": "unknown", "dose_compound": "unknown",
             "primary_analyte": "unknown", "software": "unknown", "compounds": []}
    assert v2._contradicted_rejection(empty)


def test_unknown_dose_and_analyte_are_filled_from_the_answers_compounds():
    # gpt-oss-120b, Keij_2023: dose/analyte unknown, amoxicillin listed dosed+measured+parameters.
    r = v2._fill_screen_compounds({
        "is_poppk": "yes", "dose_compound": "unknown", "primary_analyte": "unknown",
        "compounds": [{"name": "amoxicillin", "role": "parent", "dosed": "yes", "measured": "yes",
                       "has_parameters": "yes"},
                      {"name": "clavulanic acid", "role": "co-administered", "dosed": "yes",
                       "measured": "no", "has_parameters": "no"}]}, "amoxicillin")
    assert (r["dose_compound"], r["primary_analyte"]) == ("amoxicillin", "amoxicillin")


def test_fill_leaves_named_and_ambiguous_fields_alone():
    named = {"is_poppk": "yes", "dose_compound": "allopurinol", "primary_analyte": "oxypurinol",
             "compounds": []}
    assert v2._fill_screen_compounds(dict(named), "allopurinol") == named
    two = {"is_poppk": "yes", "dose_compound": "unknown", "primary_analyte": "unknown",
           "compounds": [{"name": n, "role": "parent", "dosed": "yes", "measured": "yes",
                          "has_parameters": "yes"} for n in ("ibuprofen", "acetaminophen")]}
    assert v2._fill_screen_compounds(dict(two), "ibuprofen")["dose_compound"] == "unknown"
    nameless = {"is_poppk": "yes", "dose_compound": "unknown", "primary_analyte": "unknown",
                "compounds": [{"name": "", "dosed": "yes"}]}      # Van_2013 (tolvaptan)
    assert v2._fill_screen_compounds(nameless, "tolvaptan")["primary_analyte"] == "tolvaptan"


def _cached_run(tmp_path, monkeypatch, cached, answers):
    import yaml
    (tmp_path / "papers").mkdir()
    (tmp_path / "papers" / v2.SCREEN_FILE).write_text(yaml.safe_dump({"Sinnappah_2020": cached}))
    orig = tmp_path / "papers"
    prompts = []
    from types import SimpleNamespace
    from pharmacolib.pk import screen_schema
    monkeypatch.setattr(v2.paths, "find_drug_dir", lambda _: tmp_path)
    monkeypatch.setattr(v2, "papers_dir", lambda _: orig)
    monkeypatch.setattr(v2, "_drug_name_set", lambda *a, **k: {"metformin"})
    monkeypatch.setattr(v2, "group_papers",
                        lambda *a, **k: [SimpleNamespace(stem="Sinnappah_2020", is_metadata=True)])
    monkeypatch.setattr(v2, "metadata_abstract", lambda *a: "abstract text")
    monkeypatch.setattr(v2, "make_backend", lambda *a: object())
    monkeypatch.setattr(v2, "display_name", lambda d: d)
    monkeypatch.setattr(screen_schema, "ask", lambda b, s, u, *a, **k: prompts.append(u) or "r")
    replies = iter(answers)
    monkeypatch.setattr(v2, "_parse_screen_response", lambda _r: dict(next(replies)))
    kept = v2.screen("metformin", backend="ollama")
    cache = yaml.safe_load((orig / v2.SCREEN_FILE).read_text())["Sinnappah_2020"]
    return kept, prompts, cache


def test_cached_contradicted_rejection_gets_only_the_second_reading(tmp_path, monkeypatch):
    yes = _rejection(is_poppk="yes", dose_compound="metformin", primary_analyte="metformin")
    kept, prompts, cache = _cached_run(tmp_path, monkeypatch, _rejection(), [yes])
    assert kept == {"Sinnappah_2020"} and len(prompts) == 1
    assert v2._SECOND_READING.strip()[:20] in prompts[0]
    assert cache["second_reading_checked"]


def test_cached_rejection_is_reread_once_only(tmp_path, monkeypatch):
    kept, prompts, cache = _cached_run(tmp_path, monkeypatch,
                                       {**_rejection(), "second_reading_checked": True}, [])
    assert kept == set() and prompts == []


def test_cached_verdict_is_reused_and_backfilled_without_a_call(tmp_path, monkeypatch):
    cached = {"is_poppk": "yes", "paper_class": "drug_pk", "dose_compound": "unknown",
              "primary_analyte": "unknown",
              "compounds": [{"name": "metformin", "role": "parent", "dosed": "yes",
                             "measured": "yes", "has_parameters": "yes"}]}
    kept, prompts, cache = _cached_run(tmp_path, monkeypatch, cached, [])
    assert prompts == [] and kept == {"Sinnappah_2020"}
    assert cache["primary_analyte"] == "metformin"
