"""A cross-check pass stamps only the records it read. With tier='review' the fitted records
sat in the stamped map without a result and took the 'secondary model unavailable' stub over
their verdicts (749 drug popPK records, abacavir Archary_2019 among them)."""
import yaml

from pharmacolib.pk import crosscheck as xc
from pharmacolib.pk import review_params as rp
from pharmacolib.pk import scholarv2 as v2

FITTED = {"cross_check": {"reliability": "confirmed", "readers": {"gpt-oss-120b": {"n_agree": 9}}}}
REVIEW = {"provenance": {"source": "review-secondary"}}


def test_review_tier_pass_keeps_fitted_verdicts(tmp_path, monkeypatch):
    (tmp_path / v2.INTERPRET_FILE).write_text(yaml.safe_dump(
        {"Archary_2019": FITTED, "Shi_2008": REVIEW}))
    monkeypatch.setattr(v2, "papers_dir", lambda _d: tmp_path)
    monkeypatch.setattr(rp, "second_cross_check_review",
                        lambda drug, recs, **_: {"Shi_2008": {"cross_check": {
                            "status_effect": "flag", "agreement_rate": 0.8}}})
    xc.crosscheck_drug("abacavir", domains=("pk",), tier="review", backend="einfracz")
    out = yaml.safe_load((tmp_path / v2.INTERPRET_FILE).read_text())
    assert out["Archary_2019"]["cross_check"] == FITTED["cross_check"]
    assert out["Shi_2008"]["cross_check"]["reliability"] != "unchecked" or \
        "unavailable" not in out["Shi_2008"]["cross_check"].get("note", "")
