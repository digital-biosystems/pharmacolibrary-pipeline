"""A truth paper whose full text is missing is left out of TP/FP/FN/TN and the rates, and is
reported as `internal` (evaluation.truth.internal_stems; the three eval_truth scorers)."""
import yaml

from pharmacolib.evaluation import truth as ct
from pharmacolib.evaluation import score_pk as et
from pharmacolib.evaluation import score_pd as etpd
from pharmacolib.evaluation import score_pgx as etpgx
CL = {"parameter_id": "Q27", "name": "CL/F", "value": "16.0", "value_kind": "scalar", "unit": "l/h"}


def _kb(tmp_path, monkeypatch, pdf=("Open_2020",)):
    papers = tmp_path / "drugs" / "drug_examplol" / "papers"
    papers.mkdir(parents=True)
    truth = {"Open_2020": {"params": [CL]}, "Closed_2021": {"params": [CL]}}
    (papers / "_truth_pk.yaml").write_text(yaml.safe_dump(truth))
    (papers / "_interpretv2.yaml").write_text(yaml.safe_dump({"Open_2020": {"parameters": [CL]}}))
    for stem in pdf:
        (papers / f"{stem}.pdf").write_bytes(b"%PDF")
    monkeypatch.setenv("PHARMACOLIB_KB_ROOT", str(tmp_path))
    monkeypatch.setenv(ct.TRUTH_ROOT_ENV, str(tmp_path))
    monkeypatch.delenv("PK_EVAL_INTERNAL", raising=False)
    return papers


def test_fulltext_available_counts_pdf_text_and_tei_not_a_dangling_link(tmp_path):
    (tmp_path / "A.pdf").write_bytes(b"x")
    (tmp_path / "B.txt").write_text("x")
    (tmp_path / "extracted").mkdir()
    (tmp_path / "extracted" / "C_extracted.tei.xml").write_text("<TEI/>")
    (tmp_path / "D.pdf").symlink_to(tmp_path / "gone.pdf")
    (tmp_path / "E_abstract.txt").write_text("abstract only")
    got = {s: ct.fulltext_available(tmp_path, s) for s in "ABCDE"}
    assert got == {"A": True, "B": True, "C": True, "D": False, "E": False}


def test_pk_paper_without_full_text_is_internal_not_counted(tmp_path, monkeypatch):
    _kb(tmp_path, monkeypatch)
    r = et.eval_drug("examplol")
    assert (r["TP"], r["FN"], r["FP"]) == (1, 0, 0)         # Closed_2021 would add an FN
    assert r["papers"] == 1
    assert r["internal"]["stems"] == ["Closed_2021"]
    assert r["internal"]["FN"] == 1 and r["internal"]["TP"] == 0
    summ = ct.internal_summary([r])
    assert summ["papers"] == 1 and summ["drugs"] == {"examplol": ["Closed_2021"]}


def test_no_internal_when_every_paper_has_full_text(tmp_path, monkeypatch):
    _kb(tmp_path, monkeypatch, pdf=("Open_2020", "Closed_2021"))
    r = et.eval_drug("examplol")
    assert "internal" not in r and r["FN"] == 1 and r["papers"] == 2
    assert ct.internal_summary([r]) is None


def test_switch_scores_them_with_the_rest(tmp_path, monkeypatch):
    _kb(tmp_path, monkeypatch)
    monkeypatch.setenv("PK_EVAL_INTERNAL", "0")
    r = et.eval_drug("examplol")
    assert "internal" not in r and r["FN"] == 1 and r["papers"] == 2


def test_eval_set_returns_the_internal_block(tmp_path, monkeypatch, capsys):
    _kb(tmp_path, monkeypatch)
    out = et.eval_set(["examplol"], tolerance=1e-3, by_paper=False, csv_path=None)
    assert out["total"]["FN"] == 0 and out["internal"]["papers"] == 1
    assert "internal" in capsys.readouterr().out


def test_pd_and_pgx_split_the_same_way(tmp_path, monkeypatch):
    papers = _kb(tmp_path, monkeypatch)
    (papers / "_truth_pd.yaml").write_text(yaml.safe_dump(
        {"Open_2020::eff": {"params": [CL]}, "Closed_2021::eff": {"params": [CL]}}))
    (papers / "_truth_pgx.yaml").write_text(yaml.safe_dump(
        {"Open_2020::CYP2C9": {"theta": {"PM": 1.0}}, "Closed_2021::CYP2C9": {"theta": {"PM": 1.0}}}))
    for mod in (etpd, etpgx):
        r = mod.eval_drug("examplol")
        assert r["records"] == 1, mod.__name__
        assert r["internal"]["stems"] == ["Closed_2021"], mod.__name__
        assert r["internal"]["records"] == 1, mod.__name__
