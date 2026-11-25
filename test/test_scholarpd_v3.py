"""PD v3: one reading per paper, then deterministic checks — values must be in the text, PK rows
leave the PD record, the family is cross-checked against the parameter signature by class."""
from pharmacolib.pk import scholarpd_v3 as v3

TEXT = ("A PD submodel of clopidogrel H4 that stimulated the fractional turnover rate of PRU. "
        "| K in | 1.225 | | K out (h−1) | 0.006 | | E max | 57.84 | | EC50 (ng/mL) | 67.32 | "
        "| Hill | 1.851 | | V c (L) | 1,463.92 | Baseline PRU 212.67")

ANSWER = {"paper_class": "drug_pk", "species": "human", "PD": [{
    "response": "P2Y12 reaction unit", "response_abbrev": "PRU", "response_unit": "",
    "response_type": "continuous", "model_family": "indirect_response_iv",
    "effect_direction": "stimulation", "effect_form": "proportional", "equation": "",
    "model_statement": "stimulated the fractional turnover rate of PRU",
    "driver_compound": "clopidogrel H4", "driver_unit": "ng/mL", "driver_kind": "concentration",
    "sequential_fit": "yes", "population_model": True,
    "parameters": [
        {"name": "K in", "symbol": "Kin", "value": "1.225", "unit": "", "parameter_id": "Q327", "quote": "K in 1.225"},
        {"name": "K out", "symbol": "Kout", "value": "0.006", "unit": "h-1", "parameter_id": "Q328", "quote": ""},
        {"name": "E max", "symbol": "Emax", "value": "57.84", "unit": "", "parameter_id": "Q320", "quote": ""},
        {"name": "EC50", "symbol": "EC50", "value": "67.32", "unit": "ng/mL", "parameter_id": "Q321", "quote": ""},
        {"name": "Hill", "symbol": "gamma", "value": "1.851", "unit": "", "parameter_id": "Q325", "quote": ""},
        {"name": "Baseline PRU", "symbol": "E0", "value": "212.67", "unit": "PRU", "parameter_id": "Q324", "quote": ""},
        {"name": "V c", "symbol": "Vc", "value": "1463.92", "unit": "L", "parameter_id": "Q63", "quote": ""},
        {"name": "invented", "symbol": "ke0", "value": "9.99", "unit": "1/h", "parameter_id": "Q326", "quote": ""},
    ]}]}


def test_value_must_be_printed_in_the_paper():
    assert v3._num_in_text("1463.92", TEXT)          # thousands separator tolerated
    assert v3._num_in_text("0.0060", TEXT)           # trailing zero tolerated
    assert not v3._num_in_text("9.99", TEXT)


def test_answer_becomes_a_v2_shaped_record():
    recs = v3.to_records("no_such_drug", "Jung_2024", ANSWER, TEXT, {"source": "tei"},
                         model_label="ollama:test")
    r = recs["Jung_2024::PRU"]
    ids = [p["parameter_id"] for p in r["parameters"]]
    assert "Q63" not in ids                                   # the PK row is dropped
    assert {"Q320", "Q321", "Q324", "Q325", "Q327", "Q328"} <= set(ids)
    assert r["model_family"] == "indirect_response_iv" and r["template_id"] == "PD_IDR_IV"
    assert r["effect_direction"] == "stimulation" and r["status"] == "extracted"
    assert r["provenance"]["pd_version"] == "v3"
    flags = " ".join(r["interpretation_flags"])
    assert "PK row" in flags and "invented" in flags          # dropped row + unprinted value
    assert "but the parameters read as" not in flags          # IV vs the signature: same class


def test_catalog_is_pd_only():
    cat = v3.pd_catalog()
    assert "Q320" in cat and "Q327" in cat and "Q63:" not in cat and "Q22:" not in cat


def test_second_reader_confirms_or_disputes(tmp_path):
    import copy
    prim = v3.to_records("no_such_drug", "Jung_2024", ANSWER, TEXT, {}, model_label="ollama:a")
    same = v3.to_records("no_such_drug", "Jung_2024", copy.deepcopy(ANSWER), TEXT, {},
                         model_label="openai:b")
    v3._cross_check(prim, same, sec_label="openai:b", pdir_out=tmp_path)
    assert prim["Jung_2024::PRU"]["cross_check"]["reliability"] == "confirmed"
    other = copy.deepcopy(ANSWER)
    other["PD"][0]["model_family"] = "sigmoid_emax"
    prim2 = v3.to_records("no_such_drug", "Jung_2024", ANSWER, TEXT, {}, model_label="ollama:a")
    sec2 = v3.to_records("no_such_drug", "Jung_2024", other, TEXT, {}, model_label="openai:c")
    v3._cross_check(prim2, sec2, sec_label="openai:c", pdir_out=tmp_path / "x")
    assert prim2["Jung_2024::PRU"]["cross_check"]["reliability"] == "unconfirmed"
    assert (tmp_path / "_crosscheckpd.yaml").is_file()
