"""Toxins: a needs_review record gets a model (flagged); drugs still build only `extracted`."""
import yaml

from pharmacolib import paths
from pharmacolib.pk import engineer_agent as ea


def _kb(tmp_path):
    p = tmp_path / "papers"
    p.mkdir()
    (p / "_interpretv2.yaml").write_text(yaml.safe_dump({
        "Ok_2020": {"status": "extracted", "parameters": []},
        "Nr_2021": {"status": "needs_review", "parameters": [], "interpretation_flags": ["x"]},
        "Rj_2022": {"status": "rejected", "parameters": []},
    }))
    sv = lambda st, route: {"scholar_validation": {"provisional_status": st, "route_to": route,
                                                   "blocking_reasons": ["range midpoint"]}}
    (p / "_validatev2.yaml").write_text(yaml.safe_dump({
        "Ok_2020": sv("extracted", "engineer_replication"),
        "Nr_2021": sv("needs_review", "human_review"),
        "Rj_2022": sv("rejected", "human_review"),
    }))
    return tmp_path


def test_a_toxin_needs_review_record_is_built_and_flagged(tmp_path, monkeypatch):
    d = _kb(tmp_path)
    monkeypatch.setattr(paths, "find_drug_dir", lambda slug: d)
    monkeypatch.setattr(paths, "toxin_mode", lambda: True)
    out = ea.check_pk_params("x")
    assert set(out) == {"Ok_2020::reference", "Nr_2021::reference"}
    nr = out["Nr_2021::reference"]
    assert nr["build_status"] == "needs_review"
    assert nr["interpretation_flags"][0] == "x"
    assert nr["interpretation_flags"][-1].startswith(ea.NEEDS_REVIEW_BUILD_FLAG)
    assert "range midpoint" in nr["interpretation_flags"][-1]
    assert "build_status" not in out["Ok_2020::reference"]


def test_a_drug_needs_review_record_is_still_skipped(tmp_path, monkeypatch):
    d = _kb(tmp_path)
    monkeypatch.setattr(paths, "find_drug_dir", lambda slug: d)
    monkeypatch.setattr(paths, "toxin_mode", lambda: False)
    assert set(ea.check_pk_params("x")) == {"Ok_2020::reference"}
