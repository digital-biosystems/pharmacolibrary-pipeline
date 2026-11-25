"""release_numbers.py: the one definition of the headline numbers (docs cover, About page,
research dataset)."""
from pharmacolib import release_numbers as rn


def test_bucket_counts_everything_with_a_public_term_except_rejected():
    for s in ("needs_review", "extracted", "simulated", "curated_candidate", "accepted_with_caveats",
              "model_quarantined", "route_to_review", "curated"):
        assert rn.bucket(s) == "counted", s
    assert rn.bucket("rejected") == "rejected"
    for s in ("evidence_only", "guideline_estimate", "", None, "not captured"):
        assert rn.bucket(s) == "other", s


def test_paper_is_the_doi_else_drug_and_stem():
    assert rn.paper_key("10.1/ABC", "x", "A_2001") == "10.1/abc"
    assert rn.paper_key("", "x", "A_2001") == "x/A_2001"
    assert rn.paper_key(None, "y", "A_2001") == "y/A_2001"        # same stem, another paper


def test_summarize_one_unit_per_record_and_a_merged_gene_takes_its_worst_status():
    rows = [
        {"domain": "pk", "unit": 1, "status": "needs_review", "drug": "x", "paper": "p1"},
        {"domain": "pk", "unit": 2, "status": "rejected", "drug": "x", "paper": "p2"},
        # PD: one per response, so two responses of one paper are two records
        {"domain": "pd", "unit": 3, "status": "extracted", "drug": "x", "paper": "p1"},
        {"domain": "pd", "unit": 4, "status": "extracted", "drug": "x", "paper": "p1"},
        # PGx: two effects of one gene are one record, rejected when its worst effect is
        {"domain": "pgx", "unit": "x::p3::CYP2C9", "status": "extracted", "drug": "x", "paper": "p3"},
        {"domain": "pgx", "unit": "x::p3::CYP2C9", "status": "rejected", "drug": "x", "paper": "p3"},
        {"domain": "pgx", "unit": "y::p4::CYP2D6", "status": "evidence_only", "drug": "y", "paper": "p4"},
        {"domain": "pgx", "unit": "y::p5::CYP2D6", "status": "extracted", "drug": "y", "paper": "p5"},
    ]
    n = rn.summarize(rows)
    assert n["pk"] == {"counted": 1, "rejected": 1, "other": 0}
    assert n["pd"] == {"counted": 2, "rejected": 0, "other": 0}
    assert n["pgx"] == {"counted": 1, "rejected": 1, "other": 1}
    assert n["drugs"] == 2                    # x (pk, pd) and y (pgx p5)
    assert n["papers"] == 2                   # p1 (pk, pd) and p5; p2, p3 rejected, p4 other


def test_research_description_states_the_counted_numbers():
    """zenodo_pack._contents renders RELEASE.json's numbers block into the README / description."""
    from collections import Counter
    from pharmacolib.export import zenodo_pack as zp
    nb = {"scope": "drugs", "drugs": 2, "papers": 3,
          "pk": {"counted": 10, "rejected": 4, "other": 0}, "pd": {"counted": 5, "rejected": 1, "other": 0},
          "pgx": {"counted": 2, "rejected": 0, "other": 7},
          "parameters": {"rows": 100, "counted": 60, "counted_by_website": 60},
          "models": {"generated_modelica": 9, "by_kind": {"pk": 5, "pd": 2, "pgx": 0, "quarantined": 2},
                     "drugs_with_models": 3},
          "record_rows_by_kind": {"pk": {"counted": 10, "rejected": 4, "unlisted": 3, "other": 0}}}
    nb["pk"]["other"] = 1
    s = {"bytes": 1_000_000, "shards": ["a"], "drug_folders": 5, "files": 50,
         "counts": {"records_by_type": {"pk": 14, "pd": 6, "pgx": 9}, "folders_manifest_only": 1,
                    "folders_with_papers": 3, "folders_with_extracted_records": 2,
                    "folders_with_models": 3, "models_by_format": {"Modelica (.mo)": 9}},
         "numbers": nb}
    text = " ".join(zp._contents("research", s, []))
    assert "2 drugs have at least one record that was not rejected, 10 popPK, 5 PD and 2 PGx records, from 3 papers" in text
    assert "100 rows in the parameter table, 60 of them of a counted record" in text
    assert "9 Modelica models (5 popPK, 2 PD sweeps, 0 PGx, and 2 quarantined" in text
    assert "in 3 drugs" in text
    assert "17 popPK rows: 10 of counted records, 4 of rejected ones and 3 phenotype-supplement rows" in text
    assert "Of the website's popPK records, 1 has a status outside the public vocabulary" in text
