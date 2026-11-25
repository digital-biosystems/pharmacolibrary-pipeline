from __future__ import annotations

import json
from pathlib import Path

import yaml

from pharmacolib.dashboard.app import create_app


def _app(tmp_path: Path):
    repo = tmp_path / "repo"
    (repo / "data" / "inputs").mkdir(parents=True)
    (repo / "data" / "runs").mkdir(parents=True)
    logs = repo / "logs"
    logs.mkdir()
    (repo / "data" / "inputs" / "drug_groups.yaml").write_text(yaml.safe_dump({
        "dg-A01A": {"atc": ["A01A"], "drugs": ["alpha", "beta"]},
        "dg-B01A": {"atc": ["B01A"], "drugs": ["gamma"]},
    }), encoding="utf-8")
    (repo / "data" / "inputs" / "drug_groups_rerun.yaml").write_text(yaml.safe_dump({
        "dg-RX-OA-03": {"drugs": ["rerun_drug"]},
    }), encoding="utf-8")
    (repo / "data" / "runs" / "dg-A01A.json").write_text(json.dumps({
        "label": "dg-A01A", "status": "finished", "attempts": 1,
        "processed": 2, "drugs": 2, "model": "test-model", "host": "http://ollama.test",
        "started_at": "2026-10-10T00:00:00+00:00", "finished_at": "2026-10-10T01:00:00+00:00",
    }), encoding="utf-8")
    (logs / "scholar-dg-A01A.log").write_text(
        "===== 2026-10-10 00:00:00 pwd=/test =====\n"
        "[2026-10-10 00:20:00] === [2/2] scholar_agent beta ===\n", encoding="utf-8")
    (logs / "xcheck-dg-A01A.log").write_text(
        "===== 2026-10-10 01:10:00 pwd=/test =====\n[xcheck] GROUP XCHECKED dg-A01A\n",
        encoding="utf-8")
    app = create_app({
        "TESTING": True,
        "REPO_ROOT": repo,
        "RUNS_DIR": repo / "data" / "runs",
        "REGISTRY_PATH": repo / "data" / "inputs" / "drug_groups.yaml",
        "RERUN_REGISTRY_PATH": repo / "data" / "inputs" / "drug_groups_rerun.yaml",
        "DOCS_DIR": repo / "docs",
        "COMPONENTS_DIR": repo / "components",
        "LOG_DIRS": [logs],
        "JOB_DB": repo / "data" / "runs" / "dashboard.sqlite3",
        "JOB_LOG_DIR": repo / "logs" / "dashboard",
    })
    return app.test_client()


def test_groups_show_run_state_and_progress(tmp_path):
    client = _app(tmp_path)
    response = client.get("/api/groups")
    assert response.status_code == 200
    rows = {row["label"]: row for row in response.json["groups"]}
    assert rows["dg-A01A"]["status"] == "finished"
    assert rows["dg-A01A"]["crosscheck_status"] == "finished"
    assert rows["dg-A01A"]["current_drug"] is None
    assert rows["dg-A01A"]["stage"] is None
    assert rows["dg-B01A"]["status"] == "never_run"
    assert rows["dg-B01A"]["drug_count"] == 1


def test_ad_hoc_rerun_groups_are_distinguished_from_atc_groups(tmp_path):
    rows = {group["label"]: group for group in _app(tmp_path).get("/api/groups").json["groups"]}
    assert rows["dg-RX-OA-03"]["group_type"] == "ad_hoc_rerun"
    assert rows["dg-RX-OA-03"]["drug_count"] == 1


def test_group_table_reports_crosscheck_status_per_domain(tmp_path):
    client = _app(tmp_path)
    response = client.get("/api/groups")
    row = next(group for group in response.json["groups"] if group["label"] == "dg-B01A")
    assert row["crosscheck_domains"] == {
        "pk": {"status": "not_done", "source": "no-xcheck-log"},
        "pd": {"status": "not_done", "source": "no-xcheck-log"},
        "pgx": {"status": "not_done", "source": "no-xcheck-log"},
    }


def test_xcheck_log_domains_distinguish_finished_and_interrupted(tmp_path):
    client = _app(tmp_path)
    repo = tmp_path / "repo"
    log = repo / "logs" / "xcheck-dg-B01A.log"
    log.write_text(
        "===== 2026-10-10 08:00:00 pwd=/test =====\n"
        "bash xcheck-group.sh dg-B01A --domains pk,pgx\n"
        "[crosscheck] 1 drug(s) · domains pk,pgx\n"
        "[xcheck] GROUP XCHECKED dg-B01A\n"
        "===== 2026-10-10 09:00:00 pwd=/test =====\n"
        "bash xcheck-group.sh dg-B01A --domains pd\n"
        "[crosscheck] 1 drug(s) · domains pd\n"
        "[crosscheck] === [1/1] gamma ===\n",
        encoding="utf-8")
    log.with_suffix(log.suffix + ".pid").write_text("999999999\n", encoding="utf-8")
    row = next(group for group in client.get("/api/groups").json["groups"]
               if group["label"] == "dg-B01A")
    assert row["crosscheck_domains"]["pk"]["status"] == "finished"
    assert row["crosscheck_domains"]["pgx"]["status"] == "finished"
    assert row["crosscheck_domains"]["pd"]["status"] == "interrupted"


def test_log_view_is_bounded_and_rejects_paths(tmp_path):
    client = _app(tmp_path)
    response = client.get("/api/logs/scholar-dg-A01A.log")
    assert response.status_code == 200
    assert "scholar_agent beta" in response.json["tail"]
    assert client.get("/api/logs/%2e%2e%2fREADME.md").status_code == 404
    assert client.get("/api/logs/not-a-job.log").status_code == 404


def test_shared_token_protects_pages_and_apis(tmp_path):
    repo = tmp_path / "repo"
    (repo / "data" / "inputs").mkdir(parents=True)
    (repo / "data" / "runs").mkdir(parents=True)
    (repo / "data" / "inputs" / "drug_groups.yaml").write_text("{}\n", encoding="utf-8")
    app = create_app({"TESTING": True, "REPO_ROOT": repo,
                      "RUNS_DIR": repo / "data" / "runs",
                      "REGISTRY_PATH": repo / "data" / "inputs" / "drug_groups.yaml",
                      "RERUN_REGISTRY_PATH": repo / "data" / "inputs" / "drug_groups_rerun.yaml",
                      "DOCS_DIR": repo / "docs", "COMPONENTS_DIR": repo / "components",
                      "LOG_DIRS": [], "DASHBOARD_TOKEN": "test-secret"})
    client = app.test_client()
    assert client.get("/").status_code == 401
    assert client.get("/api/groups", auth=("user", "test-secret")).status_code == 200


def test_ledger_reuses_published_site_under_mount(tmp_path):
    repo = tmp_path / "repo"
    (repo / "data" / "inputs").mkdir(parents=True)
    (repo / "data" / "runs").mkdir(parents=True)
    (repo / "data" / "inputs" / "drug_groups.yaml").write_text("{}\n", encoding="utf-8")
    docs = repo / "docs"
    docs.mkdir()
    (docs / "index.html").write_text(
        "<script>window.$docsify = {\n      loadSidebar: true,\n"
        "      alias: { '/.*/_sidebar.md': '/_sidebar.md' }\n    }</script>",
        encoding="utf-8")
    (docs / "_sidebar.md").write_text("- [Index](/)\n- [Ledger](/ledger)\n", encoding="utf-8")
    (docs / "ledger").mkdir()
    (docs / "ledger" / "README.md").write_text("# Existing ledger\n", encoding="utf-8")

    # Recreate with the generated docs site present.
    client = create_app({
        "TESTING": True,
        "REPO_ROOT": repo,
        "RUNS_DIR": repo / "data" / "runs",
        "REGISTRY_PATH": repo / "data" / "inputs" / "drug_groups.yaml",
        "DOCS_DIR": docs,
        "COMPONENTS_DIR": repo / "components",
        "LOG_DIRS": [repo / "logs"],
    }).test_client()

    response = client.get("/ledger")
    assert response.status_code == 302
    assert response.location == "/published/#/ledger/"
    index = client.get("/published/").get_data(as_text=True)
    assert "basePath: '/published/'" in index
    assert "'/published/_sidebar.md'" in index
    sidebar = client.get("/published/_sidebar.md").get_data(as_text=True)
    assert "](#/)" in sidebar
    assert b"# Existing ledger" in client.get("/published/ledger/README.md").data
