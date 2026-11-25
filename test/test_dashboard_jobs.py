from __future__ import annotations

import json
import os
from pathlib import Path

import pytest
import yaml

from pharmacolib.dashboard import app as dashboard_app
from pharmacolib.dashboard.jobs import ActiveJobConflict, JobStore
from pharmacolib.dashboard.resources import environment_for, list_resources
from pharmacolib.dashboard.worker import _command


def _dashboard(tmp_path: Path, monkeypatch):
    repo = tmp_path / "repo"
    (repo / "data" / "inputs").mkdir(parents=True)
    (repo / "data" / "runs").mkdir(parents=True)
    (repo / "logs").mkdir()
    registry = {"dg-A01A": {"atc": ["A01A"], "drugs": ["alpha", "beta"]}}
    (repo / "data" / "inputs" / "drug_groups.yaml").write_text(
        yaml.safe_dump(registry), encoding="utf-8")
    resource_config = tmp_path / "resources.yaml"
    resource_config.write_text(yaml.safe_dump({"resources": [{
        "id": "test-ollama", "name": "Test Ollama", "provider": "ollama",
        "endpoint": "http://ollama.test:11434", "model": "test-model",
        "vision_model": "test-model", "xcheck_model": "test-second-model", "enabled": True,
    }]}), encoding="utf-8")
    monkeypatch.setenv("PHARMACOLIB_DASHBOARD_RESOURCES", str(resource_config))
    app = dashboard_app.create_app({
        "TESTING": True, "REPO_ROOT": repo, "RUNS_DIR": repo / "data" / "runs",
        "REGISTRY_PATH": repo / "data" / "inputs" / "drug_groups.yaml",
        "DOCS_DIR": repo / "docs", "COMPONENTS_DIR": repo / "components",
        "LOG_DIRS": [repo / "logs"], "JOB_DB": tmp_path / "jobs.sqlite3",
        "JOB_LOG_DIR": tmp_path / "job-logs",
    })
    return app, app.test_client()


def test_resources_are_loaded_without_secret_values(tmp_path, monkeypatch):
    config = tmp_path / "resources.yaml"
    config.write_text(yaml.safe_dump({"resources": [
        {"id": "private-ollama", "name": "Private Ollama", "provider": "ollama",
         "endpoint": "http://127.0.0.1:11434", "model": "model-x"},
        {"id": "openai-test", "name": "OpenAI", "provider": "openai",
         "model": "gpt-test"},
    ]}), encoding="utf-8")
    monkeypatch.setenv("PHARMACOLIB_DASHBOARD_RESOURCES", str(config))
    monkeypatch.delenv("OPENAI_API_KEY", raising=False)
    monkeypatch.setenv("OPENAI_API_KEY_FILE", str(tmp_path / "missing-openai-key"))
    rows = {row["id"]: row for row in list_resources()}
    assert rows["private-ollama"]["credentials_ready"]
    assert not rows["openai-test"]["credentials_ready"]
    assert "OPENAI_API_KEY" in rows["openai-test"]["credential_note"]
    monkeypatch.setenv("OPENAI_API_KEY", "do-not-store-this")
    rows = list_resources()
    assert "do-not-store-this" not in repr(rows)


def test_resource_api_includes_builtin_remote_providers(tmp_path, monkeypatch):
    _, client = _dashboard(tmp_path, monkeypatch)
    payload = client.get("/api/resources").get_json()
    resources = {row["id"]: row for row in payload["resources"]}
    assert {"ollama-cloud", "einfracz", "openai"} <= set(resources)
    assert not any(rid.startswith("ollama-worker") for rid in resources)   # opt-in only
    assert list(resources)[:2] == ["einfracz", "ollama-cloud"]
    assert resources["ollama-cloud"]["external"] is True
    assert resources["ollama-cloud"]["in_run_xcheck"] is False
    assert resources["einfracz"]["in_run_xcheck"] is True
    assert resources["einfracz"]["capacity"] == 4


def test_private_hosts_are_user_configured(tmp_path, monkeypatch):
    monkeypatch.setenv("PHARMACOLIB_DASHBOARD_RESOURCES", str(tmp_path / "no-profile.yaml"))
    assert not any(r["id"].startswith("ollama-worker") for r in list_resources())
    profile = tmp_path / "opt-in.yaml"
    profile.write_text(yaml.safe_dump({"resources": [{
        "id": "ollama-worker-07", "name": "Worker 07", "provider": "ollama",
        "endpoint": "http://worker-07.example.invalid:11434",
        "model": "qwen3.8:27b-mtp-q8_0", "xcheck_model": "gpt-oss:120b",
        "allow_pool": True,
    }]}))
    monkeypatch.setenv("PHARMACOLIB_DASHBOARD_RESOURCES", str(profile))
    resources = {row["id"]: row for row in list_resources()}
    assert {"ollama-worker-07", "ollama-cloud", "einfracz", "openai"} <= set(resources)
    assert "ollama-worker-03" not in resources
    node07 = resources["ollama-worker-07"]
    assert node07["name"] == "Worker 07"
    assert node07["provider"] == "ollama"
    assert node07["endpoint"] == "http://worker-07.example.invalid:11434"
    assert node07["lease_key"] == node07["endpoint"]
    assert node07["capacity"] == 1
    assert node07["enabled"] and node07["credentials_ready"]
    assert node07["in_run_xcheck"] is True
    assert node07["allow_pool"] is True
    env = environment_for(node07, base={})
    assert env["DG_OLLAMA_URL"] == node07["endpoint"]
    assert env["DG_MODEL"] == "qwen3.8:27b-mtp-q8_0"
    assert env["DG_VISION_MODEL"] == "qwen3.8:27b-mtp-q8_0"
    assert env["DG_XCHECK_MODEL"] == "gpt-oss:120b"
    assert resources["ollama-cloud"]["provider"] == "ollama"
    assert resources["ollama-cloud"]["endpoint"] == "https://ollama.com"
    assert resources["einfracz"]["provider"] == "einfracz"
    assert resources["openai"]["provider"] == "openai"


def test_hosted_ollama_environment_uses_cloud_compatibility_defaults(tmp_path, monkeypatch):
    config = tmp_path / "resources.yaml"
    config.write_text(yaml.safe_dump({"resources": [{
        "id": "ollama-cloud", "provider": "ollama", "endpoint": "https://ollama.com",
        "model": "glm-5.3-flash", "requires_api_key": True, "no_xcheck": True,
    }]}), encoding="utf-8")
    key_file = tmp_path / "cloud-key"
    key_file.write_text("secret", encoding="utf-8")
    monkeypatch.setenv("PHARMACOLIB_DASHBOARD_RESOURCES", str(config))
    monkeypatch.setenv("OLLAMA_API_KEY_FILE", str(key_file))
    monkeypatch.delenv("OLLAMA_API_KEY", raising=False)
    resource = [r for r in list_resources() if r["id"] == "ollama-cloud"][0]
    env = environment_for(resource, base={"OLLAMA_API_KEY_FILE": str(key_file)})
    assert env["OLLAMA_API_KEY"] == "secret"
    assert env["PK_OLLAMA_SCHEMA_IN_PROMPT"] == "1"
    assert env["PK_OLLAMA_THINK_LEVEL"] == "low"
    assert env["DG_NO_XCHECK"] == "1"
    assert not resource["in_run_xcheck"]


def test_custom_compatible_credential_is_mapped_only_to_child_environment(tmp_path, monkeypatch):
    config = tmp_path / "resources.yaml"
    config.write_text(yaml.safe_dump({"resources": [{
        "id": "corp-openai", "name": "Corporate LLM", "provider": "openai",
        "endpoint": "https://llm.example.invalid/v1", "model": "model-z",
        "credential_env": "CORPORATE_LLM_API_KEY",
    }]}), encoding="utf-8")
    monkeypatch.setenv("PHARMACOLIB_DASHBOARD_RESOURCES", str(config))
    monkeypatch.setenv("CORPORATE_LLM_API_KEY", "sensitive-test-value")
    profile = next(resource for resource in list_resources() if resource["id"] == "corp-openai")
    child_env = environment_for(profile, base={"CORPORATE_LLM_API_KEY": "sensitive-test-value"})
    assert profile["credentials_ready"]
    assert child_env["OPENAI_API_KEY"] == "sensitive-test-value"
    assert "CORPORATE_LLM_API_KEY" not in child_env
    assert "OLLAMA_API_KEY" not in environment_for(
        profile, base={"CORPORATE_LLM_API_KEY": "sensitive-test-value",
                       "OLLAMA_API_KEY": "must-not-leak"})
    assert "sensitive-test-value" not in repr(profile)


def test_private_ollama_cloud_key_is_loaded_but_not_forwarded_to_internal_host(tmp_path, monkeypatch):
    key_file = tmp_path / "ollama_api_key"
    key_file.write_text("cloud-key-value\n", encoding="utf-8")
    config = tmp_path / "resources.yaml"
    config.write_text(yaml.safe_dump({"resources": [
        {"id": "ollama-cloud", "name": "Ollama Cloud", "provider": "ollama",
         "endpoint": "https://ollama.com", "model": "cloud-model", "requires_api_key": True},
        {"id": "ollama-internal", "name": "Internal Ollama", "provider": "ollama",
         "endpoint": "http://internal.example:11434", "model": "local-model"},
    ]}), encoding="utf-8")
    monkeypatch.setenv("PHARMACOLIB_DASHBOARD_RESOURCES", str(config))
    monkeypatch.setenv("OLLAMA_API_KEY_FILE", str(key_file))
    monkeypatch.delenv("OLLAMA_API_KEY", raising=False)
    resources = {row["id"]: row for row in list_resources()}
    cloud = environment_for(resources["ollama-cloud"], base={"OLLAMA_API_KEY_FILE": str(key_file)})
    internal = environment_for(resources["ollama-internal"],
                               base={"OLLAMA_API_KEY": "must-not-leak"})
    assert cloud["OLLAMA_API_KEY"] == "cloud-key-value"
    assert "OLLAMA_API_KEY" not in internal


def test_resource_profiles_reject_embedded_credentials(tmp_path, monkeypatch):
    config = tmp_path / "resources.yaml"
    config.write_text(yaml.safe_dump({"resources": [{
        "id": "unsafe", "name": "Unsafe", "provider": "openai", "model": "model",
        "api_key": "should-not-be-stored",
    }]}), encoding="utf-8")
    monkeypatch.setenv("PHARMACOLIB_DASHBOARD_RESOURCES", str(config))
    from pharmacolib.dashboard.resources import ResourceConfigError
    with pytest.raises(ResourceConfigError, match="never in resources.yaml"):
        list_resources()


def test_job_store_enforces_capacity_and_keeps_drug_leases(tmp_path):
    store = JobStore(tmp_path / "jobs.sqlite3")
    profile = {"id": "r1", "name": "R1", "provider": "ollama", "model": "m",
               "lease_key": "http://ollama.example:11434"}
    first = store.create({"kind": "group", "target": "dg-A01A", "target_key": "dg-A01A",
                          "resource": profile, "drug_keys": ["alpha", "beta"]},
                         tmp_path / "a.log")
    with pytest.raises(ActiveJobConflict):
        store.create({"kind": "drug", "target": "alpha", "target_key": "alpha",
                      "resource": {**profile, "id": "r2", "name": "Alias resource"},
                      "drug_keys": ["alpha"]},
                     tmp_path / "b.log")
    parallel_spec = {"kind": "drug", "target": "gamma", "target_key": "gamma",
                     "resource": {**profile, "id": "r2", "name": "Alias resource"},
                     "drug_keys": ["gamma"]}
    with pytest.raises(ActiveJobConflict, match="at capacity"):
        store.create(parallel_spec, tmp_path / "b.log")
    parallel_spec["allow_parallel"] = True
    with pytest.raises(ActiveJobConflict, match="at capacity"):
        store.create(parallel_spec, tmp_path / "b.log")
    store.update(first["id"], status="succeeded")
    second = store.create(parallel_spec, tmp_path / "b.log")
    assert second["status"] == "starting"


def test_stop_wins_the_starting_worker_race(tmp_path):
    store = JobStore(tmp_path / "jobs.sqlite3")
    job = store.create({"kind": "drug", "target": "alpha", "target_key": "alpha",
                        "resource": {"id": "r", "name": "R", "provider": "ollama", "model": "m"},
                        "drug_keys": ["alpha"]}, tmp_path / "job.log")
    assert store.request_stop(job["id"])["status"] == "stopping"
    assert not store.claim_start(job["id"], pid=123, pgid=123, proc_start="old")


def test_start_endpoint_accepts_only_registered_job_specs(tmp_path, monkeypatch):
    app, client = _dashboard(tmp_path, monkeypatch)
    monkeypatch.setattr(dashboard_app, "_resource_lock_live", lambda *_: False)
    launched = {}

    def fake_launch(_app, spec):
        launched["spec"] = spec
        return {"id": "fake-job", "kind": spec["kind"], "target": spec["target"],
                "resource_name": spec["resource"]["name"], "status": "starting"}

    monkeypatch.setattr(dashboard_app, "_launch_job", fake_launch)
    response = client.post("/api/jobs", json={"kind": "group", "target": "dg-A01A",
                                              "resource_id": "test-ollama"})
    assert response.status_code == 201
    assert response.json["job"]["target"] == "dg-A01A"
    assert launched["spec"]["drug_keys"] == ["alpha", "beta"]
    assert client.post("/api/jobs", json={"kind": "group", "target": "$(touch /tmp/nope)",
                                          "resource_id": "test-ollama"}).status_code == 400
    assert client.post("/api/jobs", json={"kind": "shell", "target": "anything",
                                          "resource_id": "test-ollama"}).status_code == 400


def test_busy_resource_shows_count_and_accepts_queued_job_without_overflow(tmp_path, monkeypatch):
    app, client = _dashboard(tmp_path, monkeypatch)
    resource_dir = app.config["REPO_ROOT"] / "data" / "runs" / ".hosts"
    resource_dir.mkdir(parents=True)
    lock = resource_dir / "http___ollama_test_11434.lock"
    lock.mkdir()
    (lock / "owner").write_text(f"{os.getpid()}\nmanual dg-existing", encoding="utf-8")
    resources = {row["id"]: row for row in client.get("/api/resources").json["resources"]}
    assert resources["test-ollama"]["slots_in_use"] == 1
    assert resources["test-ollama"]["capacity"] == 1
    assert resources["test-ollama"]["available_slots"] == 0

    payload = {"kind": "group", "target": "dg-A01A", "resource_id": "test-ollama"}
    accepted = client.post("/api/jobs", json={**payload, "allow_parallel": True})
    assert accepted.status_code == 201
    assert accepted.json["job"]["status"] == "queued"
    job = JobStore(app.config["JOB_DB"]).get(accepted.json["job"]["id"])
    assert json.loads(job["spec_json"])["allow_parallel"] is False
    monkeypatch.setattr(app.extensions["dashboard_dispatcher"].health, "_probe", lambda _: {
        "available": False, "state": "offline", "note": None, "models": set()})
    app.extensions["dashboard_dispatcher"].tick()
    assert JobStore(app.config["JOB_DB"]).get(job["id"])["status"] == "queued"


def test_resource_usage_counts_legacy_manual_crosscheck_log(tmp_path, monkeypatch):
    app, client = _dashboard(tmp_path, monkeypatch)
    log = app.config["REPO_ROOT"] / "logs" / "xcheck-dg-C09A.log"
    log.write_text(
        "[xcheck] host pinned by DG_OLLAMA_URL=http://ollama.test:11434\n"
        "[xcheck] dg-C09A: qwen × gpt on http://ollama.test:11434\n",
        encoding="utf-8")
    log.with_suffix(log.suffix + ".pid").write_text(f"{os.getpgrp()}\n", encoding="utf-8")
    resources = {row["id"]: row for row in client.get("/api/resources").json["resources"]}
    assert resources["test-ollama"]["slots_in_use"] == 1
    assert any(claim["label"] == "dg-C09A cross-check"
               for claim in resources["test-ollama"]["claims"])


def test_detected_manual_crosscheck_appears_in_dashboard_jobs(tmp_path, monkeypatch):
    app, client = _dashboard(tmp_path, monkeypatch)
    repo = app.config["REPO_ROOT"]
    log = repo / "logs" / "xcheck-dg-C09A.log"
    log.write_text("[xcheck] host pinned by DG_OLLAMA_URL=http://ollama.test:11434\n",
                   encoding="utf-8")
    log.with_suffix(log.suffix + ".pid").write_text(f"{os.getpgrp()}\n", encoding="utf-8")
    lock_root = repo / "data" / "runs" / ".hosts"
    lock = lock_root / "http___ollama_test_11434.lock"
    lock.mkdir(parents=True)
    (lock / "owner").write_text(
        f"{os.getpid()}\ncross-check dg-C09A / resource http://ollama.test:11434 (slot 1/1)\n",
        encoding="utf-8")

    response = client.get("/api/jobs")
    assert response.status_code == 200
    manual = [job for job in response.json["jobs"] if job.get("source") == "manual"]
    detected = [job for job in manual if job["target"] == "dg-C09A"]
    assert len(detected) == 1
    assert detected[0]["kind"] == "crosscheck"
    assert detected[0]["log_name"] == log.name


def test_stop_endpoint_never_accepts_a_terminal_job(tmp_path, monkeypatch):
    app, client = _dashboard(tmp_path, monkeypatch)
    store = JobStore(app.config["JOB_DB"])
    job = store.create({"kind": "drug", "target": "alpha", "target_key": "alpha",
                        "resource": {"id": "r", "name": "R", "provider": "ollama", "model": "m"},
                        "drug_keys": ["alpha"]}, app.config["JOB_LOG_DIR"] / "job.log")
    store.update(job["id"], status="succeeded")
    response = client.post(f"/api/jobs/{job['id']}/stop", json={})
    assert response.status_code == 409


def test_job_commands_are_fixed_pipeline_entrypoints():
    root = Path(dashboard_app.paths.REPO_ROOT)
    resource = {"id": "r", "name": "R", "provider": "ollama", "model": "m",
                "endpoint": "http://localhost:11434"}
    group = {"kind": "group", "target": "dg-A01A", "resource": resource}
    xcheck = {"kind": "crosscheck", "target": "dg-A01A", "domains": ["pd", "pgx"],
              "resource": resource}
    drug = {"kind": "drug", "target": "metformin", "resource": resource, "xcheck": True}
    assert _command(group) == ["bash", str(root / "scripts/runs/dg/run-group.sh"), "dg-A01A"]
    assert _command(xcheck)[-2:] == ["--domains", "pd,pgx"]
    assert _command(drug)[1:3] == [str(root / "scripts/agents/orchestrate.sh"), "metformin"]
    assert "--review-backend" in _command(drug)
    assert ";" not in " ".join(_command(drug))


def test_kb_crosscheck_state_from_drug_folders(tmp_path, monkeypatch):
    """A group whose logs are gone reads its cross-check state from the drug folders."""
    from pharmacolib.dashboard import app as dash
    for name, files in {"a": ["_interpretpd.yaml", "_crosscheckpd.yaml", "_interpretpgx.yaml"],
                        "b": ["_interpretpd.yaml"]}.items():
        pdir = tmp_path / f"drug_{name}" / "papers"
        pdir.mkdir(parents=True)
        for f in files:
            (pdir / f).write_text("X_2020:\n  status: extracted\n")
    monkeypatch.setattr(dash.paths, "find_drug_dir", lambda n: tmp_path / f"drug_{n}")
    got = dash.kb_crosscheck_domains(["a", "b"])
    assert got["pd"]["status"] == "partial" and got["pd"]["drugs_checked"] == 1
    assert got["pgx"]["status"] == "not_done"
    assert got["pk"]["status"] == "not_applicable"
