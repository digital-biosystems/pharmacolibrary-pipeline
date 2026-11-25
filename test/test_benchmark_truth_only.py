"""A benchmark reads only the papers its curated truth names (evaluation.truth.truth_paper_stems)."""

import yaml

from pharmacolib.evaluation import truth as ct
def test_truth_stems_span_domains_and_drop_model_suffix_and_guidelines(tmp_path, monkeypatch):
    papers = tmp_path / "drugs" / "drug_examplol" / "papers"
    papers.mkdir(parents=True)
    (papers / "_truth_pk.yaml").write_text(yaml.safe_dump(
        {"Smith_2020::base": {}, "Smith_2020::final": {}, "Lee_2019": {}}))
    (papers / "_truth_pd.yaml").write_text(yaml.safe_dump({"Brown_1998::temperature": {}}))
    (papers / "_truth_pgx.yaml").write_text(yaml.safe_dump({"guideline": {}, "Kim_2021": {}}))
    monkeypatch.setenv(ct.TRUTH_ROOT_ENV, str(tmp_path))
    assert ct.truth_paper_stems("examplol") == {"Smith_2020", "Lee_2019", "Brown_1998", "Kim_2021"}


def test_curated_panel_drug_resolves_its_truth_papers():
    assert ct.truth_paper_stems("tolvaptan") == {"Van_2013"}
