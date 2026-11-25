"""A hand-authored curated exemplar (papers/_curatedv2.yaml) is a popPK record of status
`curated`: the research tables list it (include_curated), the website database does not (yet)."""
from pathlib import Path

from pharmacolib.export import sqlite as dbx

FILES = {
    "_interpretv2.yaml": {"Smith_2020::pop": {"stem": "Smith_2020", "parameters": [
        {"parameter_id": "Q1", "name": "CL", "value": 5}]}},
    "_validatev2.yaml": {"Smith_2020::pop": {"scholar_validation": {"provisional_status": "extracted"}}},
    "_curatedv2.yaml": {"Smith_2020::EM": {"stem": "Smith_2020", "model_id": "Drug_Smith2020_EM",
                                           "parameters": [{"parameter_id": "Q1", "name": "CL", "value": 6},
                                                          {"parameter_id": "Q2", "name": "V", "value": 40}]}},
}


def test_curated_exemplar_is_a_curated_pk_record_with_its_parameters():
    out = dbx.drug_rows(Path("/x/drug_demo"), files=FILES, manifest={"generic_name": "demo"},
                        include_curated=True)
    rows = {r["uid"]: r for r in out["records"]}
    assert set(rows) == {"Smith_2020::pop", "Smith_2020::EM"}
    em = rows["Smith_2020::EM"]
    assert em["status"] == "curated" and em["domain"] == "pk" and em["model_id"] == "Drug_Smith2020_EM"
    assert len(em["parameters"]) == 2 and em["scenario"] == "EM"


def test_the_website_database_does_not_list_it_by_default():
    out = dbx.drug_rows(Path("/x/drug_demo"), files=FILES, manifest={"generic_name": "demo"})
    assert [r["uid"] for r in out["records"]] == ["Smith_2020::pop"]
