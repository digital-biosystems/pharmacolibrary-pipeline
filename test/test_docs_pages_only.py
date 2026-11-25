"""build_set --pages-only: a group's drug pages, nothing that spans the corpus."""
from pathlib import Path
from unittest.mock import patch

from pharmacolib.docs import build_set


def test_pages_only_skips_databases_and_site_wide_pages(tmp_path):
    drug = tmp_path / "drug_examplol"
    drug.mkdir()
    calls = []
    with patch.object(build_set, "_publish_fmu_templates"), \
         patch.object(build_set, "_publish_database", side_effect=lambda *a: calls.append("db")), \
         patch.object(build_set, "_publish_knowledge_database", side_effect=lambda *a: calls.append("kn")), \
         patch.object(build_set, "_publish_adme_database", side_effect=lambda *a: calls.append("adme")), \
         patch.object(build_set, "_write_ledger", side_effect=lambda *a, **k: calls.append("ledger")), \
         patch.object(build_set, "_write_atc_pages", side_effect=lambda *a, **k: calls.append("atc")), \
         patch.object(build_set, "_write_intro", side_effect=lambda *a, **k: calls.append("intro")), \
         patch.object(build_set.paths, "resolve_source_dirs", return_value=[drug]), \
         patch.object(build_set, "drug_has_results", return_value=True), \
         patch.object(build_set, "build_docs", side_effect=lambda name, **k: calls.append(name)
                      or {"written": ["p.md"], "skipped": [], "stats": {"records": 1}}):
        stats = build_set.build_docs_set("dg-X", docs_dir=tmp_path / "site", pages_only=True)
    assert calls == ["examplol"] and stats["rendered"] == 1
