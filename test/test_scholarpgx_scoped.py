import sys

from pharmacolib.pk import scholarpgx as spgx


def test_cli_accepts_repeatable_paper_scope(monkeypatch):
    captured = {}

    def fake_run(drug, **kwargs):
        captured.update(drug=drug, **kwargs)
        return {"Paper_2020::CYP2C9::Q22": {}}

    monkeypatch.setattr(spgx, "scholarpgx_agent_extract", fake_run)
    monkeypatch.setattr(sys, "argv", [
        "scholarpgx", "warfarin", "--paper", "Paper_2020", "--paper", "Paper_2021",
        "--stages", "screen,locate,transcribe,interpret,validate", "--force",
    ])

    spgx.main()

    assert captured["drug"] == "warfarin"
    assert captured["only_stems"] == {"Paper_2020", "Paper_2021"}
    assert captured["stages"] == ["screen", "locate", "transcribe", "interpret", "validate"]
    assert captured["force"] is True


def test_paper_scoped_audit_skips_drug_wide_retrieval_harvest_and_folds(tmp_path, monkeypatch):
    stems = {"Paper_2020"}
    monkeypatch.setattr(spgx, "papers_dir", lambda drug: tmp_path)
    monkeypatch.setattr(spgx, "retrieve_pgx",
                        lambda *a, **k: (_ for _ in ()).throw(AssertionError("retrieve ran")))
    monkeypatch.setattr(spgx, "score_pgx_relevance", lambda drug, **kw: stems)
    monkeypatch.setattr(spgx, "screen_pgx", lambda drug, **kw: stems)
    monkeypatch.setattr(spgx, "locate_pgx", lambda drug, screened, **kw: {})
    monkeypatch.setattr(spgx, "transcribe_pgx", lambda drug, located, **kw: {})
    monkeypatch.setattr(spgx, "interpret_pgx", lambda drug, transcribed, **kw: {})
    monkeypatch.setattr(spgx, "harvest_poppk_covariates",
                        lambda *a, **k: (_ for _ in ()).throw(AssertionError("popPK harvest ran")))
    monkeypatch.setattr(spgx, "harvest_guideline_estimates",
                        lambda *a, **k: (_ for _ in ()).throw(AssertionError("guideline harvest ran")))
    monkeypatch.setattr(spgx, "validate_pgx", lambda drug, interpreted, **kw: {})
    monkeypatch.setattr(spgx, "fold_pgx_pd_covariates",
                        lambda *a, **k: (_ for _ in ()).throw(AssertionError("PD fold ran")))
    monkeypatch.setattr(spgx, "fold_pgx_pk_covariates",
                        lambda *a, **k: (_ for _ in ()).throw(AssertionError("PK fold ran")))

    result = spgx.scholarpgx_agent_extract(
        "warfarin", only_stems=stems,
        stages=["retrieve", "relevance", "screen", "locate", "transcribe", "interpret", "validate"],
    )

    assert result == {}
