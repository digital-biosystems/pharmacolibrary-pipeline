"""The regression test KB holds paper content, so it lives in the machine's knowledgebase folder and
is never tracked; only the authored truth is in the repository."""
import importlib.util
from pathlib import Path

from pharmacolib import paths


def test_evaluation_state_is_in_the_knowledgebase_folder(monkeypatch, tmp_path):
    for var in ("PHARMACOLIB_EVAL_ROOT", "PHARMACOLIB_REGRESSION_KB", "PHARMACOLIB_BENCHMARK_ROOT"):
        monkeypatch.delenv(var, raising=False)
    assert paths.eval_root() == paths.configured_kb_root() / "_eval"
    assert paths.regression_kb_root() == paths.eval_root() / "regression"
    assert paths.benchmark_root() == paths.eval_root() / "benchmark"
    monkeypatch.setenv("PHARMACOLIB_EVAL_ROOT", str(tmp_path / "ev"))
    assert paths.regression_kb_root() == tmp_path / "ev" / "regression"
    assert paths.benchmark_root() == tmp_path / "ev" / "benchmark"
    monkeypatch.setenv("PHARMACOLIB_BENCHMARK_ROOT", str(tmp_path / "b"))
    assert paths.benchmark_root() == tmp_path / "b"


def test_the_overlay_root_does_not_move_the_regression_kb(monkeypatch, tmp_path):
    monkeypatch.delenv("PHARMACOLIB_REGRESSION_KB", raising=False)
    before = paths.regression_kb_root()
    monkeypatch.setenv("PHARMACOLIB_KB_ROOT", str(tmp_path / "overlay"))
    assert paths.regression_kb_root() == before


def test_only_truth_and_its_registry_are_under_the_truth_root():
    assert paths.TRUTH_ROOT == paths.REPO_ROOT / "data" / "truth"
    files = [p for p in paths.TRUTH_ROOT.rglob("*") if p.is_file()]
    # authored truth only: the truth records, and a hand-authored exemplar's spec and model
    # (export.curated), which are sources too and were lost once for being untracked
    assert files and all(p.name.startswith("_truth_") or p.name in ("curated.yaml", "_curated_models.yaml")
                         or (p.suffix == ".mo" and p.parent.name == "curated"
                             and p.parent.parent.name == "models") for p in files)


def test_public_tree_check_rejects_paper_content_under_test():
    spec = importlib.util.spec_from_file_location("check_public_tree",
                                                  paths.REPO_ROOT / "scripts" / "ops" / "check-public-tree.py")
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    rx = mod.FIXTURE_PAPER
    for bad in ("test/x/Smith_2020_extracted.tei.xml", "test/x/Smith_2020_table_1.json", "test/x/a_supplement.txt",
                "test/x/fig.gif", "test/x/drugbank.xml", "test/x/papers/_transcribev2.yaml"):
        assert rx.search(bad), bad
    for ok in ("test/x/papers/_truth_pk.yaml", "test/fixtures/pd_sweep/expected.yaml", "test/test_x.py"):
        assert not rx.search(ok), ok
