"""A relevance score made before the paper's PDF was on disk is re-scored (refine.scored_before_pdf)."""
import os
from datetime import datetime, timedelta, timezone

from pharmacolib.pk.refine import PaperSource, scored_before_pdf


def _pdf(tmp_path, age_s: float):
    f = tmp_path / "Hines_2020.pdf"
    f.write_bytes(b"%PDF-1.4")
    t = datetime.now(timezone.utc).timestamp() - age_s
    os.utime(f, (t, t))
    return PaperSource("Hines_2020", f, True, 1)


def _entry(age_s: float) -> dict:
    return {"relevance": 5, "scored_at":
            (datetime.now(timezone.utc) - timedelta(seconds=age_s)).isoformat()}


def test_pdf_added_after_score_is_stale(tmp_path):
    assert scored_before_pdf(_entry(86400), _pdf(tmp_path, 60))


def test_pdf_older_than_score_is_kept(tmp_path):
    assert not scored_before_pdf(_entry(60), _pdf(tmp_path, 86400))


def test_no_scored_at_is_kept(tmp_path):
    assert not scored_before_pdf({"relevance": 5}, _pdf(tmp_path, 60))


def test_metadata_only_paper_is_kept(tmp_path):
    m = tmp_path / "Hines_2020_metadata.yaml"
    m.write_text("title: x\n")
    paper = PaperSource("Hines_2020", m, False, 0, is_metadata=True)
    assert not scored_before_pdf(_entry(86400), paper)
