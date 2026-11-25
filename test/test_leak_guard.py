"""Prompt text and invalid types never reach a stored screen field (release item 5a)."""
from pharmacolib.pk import leak_guard as lg
from pharmacolib.pk import scholarv2 as v2


def test_n_subjects_accepts_counts_only():
    assert lg.clean_n_subjects(24) == 24
    assert lg.clean_n_subjects("24") == 24
    assert lg.clean_n_subjects("24.0") == 24
    assert lg.clean_n_subjects("1,234") == 1234
    assert lg.clean_n_subjects("N = 60") == 60
    for bad in (">=75", "></>24", "$37", "<null>", "N/A", "", None, 0, -3, True, "unknown",
                '{"value": "693"}', "# The final JSON object must contain only the fields listed"):
        assert lg.clean_n_subjects(bad) == "unknown", bad


def test_prompt_fragments_detected():
    assert lg.is_prompt_leak("# The final JSON object must contain only the fields listed in the prompt.")
    assert lg.is_prompt_leak("You are a pharmacokineticist")
    assert not lg.is_prompt_leak("healthy male adults")
    assert not lg.is_prompt_leak(24)


def test_screen_parser_rejects_leaked_n_subjects():
    text = ("is_poppk: 'yes'\npopulation: healthy male adults\n"
            "n_subjects: '# The final JSON object must contain only the fields listed in the "
            "prompt. The user asked to ignore YAML and return JSON.'\n"
            "condition: 'You are a careful reader'\n")
    out = v2._parse_screen_response(text)
    assert out["n_subjects"] == "unknown"
    assert out["condition"] == "unknown"
    assert out["population"] == "healthy male adults"


def test_repair_file_nulls_leaks(tmp_path):
    import yaml
    f = tmp_path / "_screenv2.yaml"
    f.write_text(yaml.dump({"A_2020": {"n_subjects": "# The final JSON object must contain only",
                                       "population": "adults"},
                            "B_2020": {"n_subjects": 12}}))
    cnt = lg.repair_file(f, write=False)
    assert cnt["_screenv2.yaml:n_subjects:prompt_text"] == 1
    assert "final JSON" in f.read_text()          # dry run writes nothing
    lg.repair_file(f, write=True)
    d = yaml.safe_load(f.read_text())
    assert d["A_2020"]["n_subjects"] == "unknown" and d["B_2020"]["n_subjects"] == 12
