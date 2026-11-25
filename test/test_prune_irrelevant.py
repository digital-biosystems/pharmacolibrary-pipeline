"""literature.prune_irrelevant: which papers go, what stays, and that they are not fetched again."""
import yaml

from pharmacolib.literature import download as dl
from pharmacolib.literature import prune_irrelevant as pr


def _kb(tmp_path):
    d = tmp_path / "drug_x"
    p = d / "papers"
    p.mkdir(parents=True)
    for s in ("Gone_2020", "PgxRel_2021", "PdRel_2022", "Used_2023", "NoPd_2024", "PkRel_2025"):
        (p / f"{s}.pdf").write_bytes(b"%PDF" + b"x" * 100)
        (p / f"{s}_metadata.yaml").write_text("title: t\n")
    (p / "Gone_2020_supplement").mkdir()
    (p / "Gone_2020_supplement" / "S1.docx").write_bytes(b"y" * 50)
    irr = {"score": 0, "verdict": "irrelevant", "reason": "other drug"}
    (p / "_pk_relevance.yaml").write_text(yaml.safe_dump({
        "Gone_2020": irr, "PgxRel_2021": irr, "PdRel_2022": irr, "Used_2023": irr,
        "NoPd_2024": irr, "PkRel_2025": {"score": 8, "verdict": "relevant"}}))
    nr = {"verdict": "not_relevant", "reason": "no PD"}
    (p / "_pd_relevance.yaml").write_text(yaml.safe_dump({
        "Gone_2020": nr, "PgxRel_2021": nr, "PdRel_2022": {"verdict": "relevant"},
        "Used_2023": nr, "PkRel_2025": nr}))
    (p / "_pgx_relevance.yaml").write_text(yaml.safe_dump({"PgxRel_2021": {"verdict": "relevant"}}))
    (p / "_interpretpgx.yaml").write_text(yaml.safe_dump({"Used_2023::CYP2D6::Q22": {}}))
    return d


def test_only_papers_irrelevant_to_pk_and_pd_and_unused_are_pruned(tmp_path):
    d = _kb(tmp_path)
    assert [c["stem"] for c in pr.candidates(d)] == ["Gone_2020"]
    n, b = pr.prune_drug(d)
    p = d / "papers"
    assert n == 1 and b == 154
    assert not (p / "Gone_2020.pdf").exists() and not (p / "Gone_2020_supplement").exists()
    assert (p / "Gone_2020_metadata.yaml").exists()          # metadata kept
    for s in ("PgxRel_2021", "PdRel_2022", "Used_2023", "NoPd_2024", "PkRel_2025"):
        assert (p / f"{s}.pdf").exists(), s
    led = yaml.safe_load((p / dl.PRUNED_FILE).read_text())
    assert led["Gone_2020"]["files"] == ["Gone_2020.pdf", "Gone_2020_supplement"]


def test_pruned_stems_are_never_downloaded_again(tmp_path):
    d = _kb(tmp_path)
    pr.prune_drug(d)
    p = d / "papers"
    # a later screen re-scores it relevant: the ledger still blocks it
    rel = yaml.safe_load((p / "_pk_relevance.yaml").read_text())
    rel["Gone_2020"] = {"score": 9, "verdict": "relevant"}
    (p / "_pk_relevance.yaml").write_text(yaml.safe_dump(rel))
    assert "Gone_2020" in dl._relevance_skip_stems(p, 5)
    assert dl.pruned_stems(p) == {"Gone_2020"}
    assert dl._save_supplementary(p, "Gone_2020", "123", "10.1/x", True) == 0


def test_a_review_gap_fill_entry_with_values_keeps_the_paper(tmp_path):
    d = _kb(tmp_path)
    (d / "papers" / "_review_params.yaml").write_text(yaml.safe_dump({
        "Gone_2020": {"record_count": 0, "records": []},
        "NoPd_2024": {"record_count": 2, "records": [{"value": 1}]}}))
    assert [c["stem"] for c in pr.candidates(d)] == ["Gone_2020"]
