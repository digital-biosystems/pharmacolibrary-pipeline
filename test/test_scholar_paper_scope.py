"""Offline tests for explicit single-paper PD/PGx scoping."""
from pathlib import Path

import yaml

from pharmacolib.evaluation.add_curate import _match_score
from pharmacolib.pk import scholarpd, scholarpgx


def _write_cache(pdir: Path, name: str, data: dict) -> None:
    (pdir / name).write_text(yaml.safe_dump(data), encoding="utf-8")


def _patch_paper_dir(monkeypatch, tmp_path):
    monkeypatch.setattr(scholarpd, "papers_dir", lambda _drug: tmp_path)
    monkeypatch.setattr(scholarpd.paths, "find_drug_dir", lambda _slug: tmp_path)
    monkeypatch.setattr(scholarpgx, "papers_dir", lambda _drug: tmp_path)
    monkeypatch.setattr(scholarpgx.paths, "find_drug_dir", lambda _slug: tmp_path)


def test_population_label_prefers_emitted_dose_key():
    label = "IBU05(5 mg/kg)"
    assert _match_score(label, "ibu05") > _match_score(label, "ibu10")
    assert _match_score("5 mg/kg", "ibu05") > _match_score("5 mg/kg", "ibu10")
    assert _match_score("IBU10(10 mg/kg)", "ibu10") > _match_score("IBU10(10 mg/kg)", "ibu05")


def test_scope_cache_keeps_only_requested_stems():
    data = {"Brown_1998": {}, "Brown_1998::Temp": {}, "Other_2001::EC50": {}}

    assert set(scholarpd._scope_cache(data, {"Brown_1998"})) == {
        "Brown_1998", "Brown_1998::Temp"
    }
    assert scholarpd._scope_cache(data, None) is data


def test_pd_relevance_and_screen_do_not_return_stale_cache_entries(monkeypatch, tmp_path):
    _patch_paper_dir(monkeypatch, tmp_path)
    _write_cache(tmp_path, scholarpd.RELEVANCE_FILE, {
        "Brown_1998": {"relevance": 8, "extractability": 8},
        "Other_2001": {"relevance": 9, "extractability": 9},
    })
    _write_cache(tmp_path, scholarpd.SCREEN_FILE, {
        "Brown_1998": {"is_poppd": "yes", "responses": [{"name": "Temp"}]},
        "Other_2001": {"is_poppd": "yes", "responses": [{"name": "EC50"}]},
    })

    assert scholarpd.score_pd_relevance("ibuprofen", only_stems={"Brown_1998"}) == {
        "Brown_1998"
    }
    assert scholarpd.screen_pd("ibuprofen", only_stems={"Brown_1998"}) == {
        "Brown_1998"
    }


def test_pd_cache_fallbacks_keep_only_requested_stem(monkeypatch, tmp_path):
    _patch_paper_dir(monkeypatch, tmp_path)
    _write_cache(tmp_path, scholarpd.LOCATE_FILE, {
        "Brown_1998": {}, "Other_2001": {}
    })
    _write_cache(tmp_path, scholarpd.TRANSCRIBE_FILE, {
        "Brown_1998": {}, "Other_2001": {}
    })
    _write_cache(tmp_path, scholarpd.INTERPRET_FILE, {
        "Brown_1998::Temp": {"response_abbrev": "Temp"},
        "Other_2001::EC50": {"response_abbrev": "EC50"},
    })
    seen = {}

    def validate(_drug, interpreted, **_kwargs):
        seen.update(interpreted)
        return {}

    monkeypatch.setattr(scholarpd, "validate_pd", validate)
    result = scholarpd.scholarpd_agent_extract(
        "ibuprofen", stages=["validate"], only_stems={"Brown_1998"}, cross_check=False
    )

    assert set(result) == {"Brown_1998::Temp"}
    assert set(seen) == {"Brown_1998::Temp"}


def test_pgx_relevance_and_screen_do_not_return_stale_cache_entries(monkeypatch, tmp_path):
    _patch_paper_dir(monkeypatch, tmp_path)
    _write_cache(tmp_path, scholarpgx.RELEVANCE_FILE, {
        "Brown_1998": {"relevance": 8}, "Other_2001": {"relevance": 9}
    })
    _write_cache(tmp_path, scholarpgx.SCREEN_FILE, {
        "Brown_1998": {"is_pgx": "yes", "genes": [{"gene": "CYP2C9"}]},
        "Other_2001": {"is_pgx": "yes", "genes": [{"gene": "CYP2D6"}]},
    })

    assert scholarpgx.score_pgx_relevance("ibuprofen", only_stems={"Brown_1998"}) == {
        "Brown_1998"
    }
    assert scholarpgx.screen_pgx("ibuprofen", only_stems={"Brown_1998"}) == {
        "Brown_1998"
    }


def test_pgx_cache_fallbacks_keep_only_requested_stem(monkeypatch, tmp_path):
    _patch_paper_dir(monkeypatch, tmp_path)
    _write_cache(tmp_path, scholarpgx.LOCATE_FILE, {
        "Brown_1998": {}, "Other_2001": {}
    })
    _write_cache(tmp_path, scholarpgx.TRANSCRIBE_FILE, {
        "Brown_1998": {}, "Other_2001": {}
    })
    _write_cache(tmp_path, scholarpgx.INTERPRET_FILE, {
        "Brown_1998::CYP2C9::Q22": {"gene": "CYP2C9"},
        "Other_2001::CYP2D6::Q22": {"gene": "CYP2D6"},
    })
    seen = {}

    def validate(_drug, interpreted, **_kwargs):
        seen.update(interpreted)
        return {}

    monkeypatch.setattr(scholarpgx, "validate_pgx", validate)
    result = scholarpgx.scholarpgx_agent_extract(
        "ibuprofen", stages=["validate"], only_stems={"Brown_1998"}, cross_check=False
    )

    assert set(result) == {"Brown_1998::CYP2C9::Q22"}
    assert set(seen) == {"Brown_1998::CYP2C9::Q22"}
