"""A drug whose name carries a non-ASCII letter must still find its own papers directory.

slugify() drops every character outside [a-z0-9], so '2_deoxy_2_fluoro_α_d_glucose' slugs to
'drug_2_deoxy_2_fluoro_d_glucose' — a directory that does not exist, because the real one
keeps the α. 36 KB drugs are in that position, nearly all IUPAC names under drugs_non_atc/.
pk.crosscheck --source all failed on every one of them and skipped the drug.
"""
import pytest

from pharmacolib.pk import agent


@pytest.fixture
def kb(tmp_path, monkeypatch):
    root = tmp_path / "drugs_non_atc"
    for name in ("drug_2_deoxy_2_fluoro_α_d_glucose", "drug_ibuprofen"):
        (root / name / "papers").mkdir(parents=True)

    def _find(slug):
        p = root / (slug if str(slug).startswith("drug_") else f"drug_{slug}")
        return p if p.is_dir() else None

    monkeypatch.setattr("pharmacolib.paths.find_drug_dir", _find)
    return root


def test_an_ascii_name_still_resolves(kb):
    assert agent.papers_dir("ibuprofen") == kb / "drug_ibuprofen" / "papers"


def test_a_name_with_a_greek_letter_resolves_to_its_own_directory(kb):
    assert agent.papers_dir("2_deoxy_2_fluoro_α_d_glucose") == \
        kb / "drug_2_deoxy_2_fluoro_α_d_glucose" / "papers"


def test_a_drug_that_really_is_absent_still_raises(kb):
    with pytest.raises(FileNotFoundError):
        agent.papers_dir("not_a_drug_at_all")
