"""Offline queue tests: no provider requests or actual pipeline launches."""
from __future__ import annotations

import json
import logging
import os
import subprocess
import threading
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from types import SimpleNamespace

import pytest
import requests
import yaml

from pharmacolib.dashboard import app as dashboard_app
from pharmacolib.dashboard.jobs import JobStore
from pharmacolib.dashboard.pool import ResourceHealth, compatible_resource, model_family
from pharmacolib.dashboard.resources import get_resource
from pharmacolib.dashboard.scheduler import Dispatcher
from pharmacolib.dashboard.worker import _child_environment


MODELS = {"qwen3.8:27b-mtp-q8_0", "gpt-oss:120b"}
API_MODELS = {"qwen3.8-27b", "gpt-oss-120b"}


def _worker(n, **extra):
    """One private Ollama worker of the test profile (the dashboard has no built-in worker)."""
    return {"id": f"ollama-worker-{n}", "provider": "ollama",
            "endpoint": f"http://worker-{n}.example.invalid:11434",
            "model": "qwen3.8:27b-mtp-q8_0", "xcheck_model": "gpt-oss:120b",
            "allow_pool": True, **extra}

@pytest.fixture
def queue(tmp_path, monkeypatch):
    repo = tmp_path / "repo"
    (repo / "data/inputs").mkdir(parents=True)
    (repo / "data/runs").mkdir()
    (repo / "logs").mkdir()
    (repo / "data/inputs/drug_groups.yaml").write_text(yaml.safe_dump({
        "dg-A": {"drugs": ["alpha"]}, "dg-B": {"drugs": ["beta"]},
        "dg-C": {"drugs": ["gamma"]}, "dg-D": {"drugs": ["delta"]},
    }))
    profile = tmp_path / "resources.yaml"
    # Private workers opt into the compatible pool via the profile, not their DNS suffix.
    profile.write_text(yaml.safe_dump({"resources": [_worker(n) for n in ("03", "02", "07")]}))
    monkeypatch.setenv("PHARMACOLIB_DASHBOARD_RESOURCES", str(profile))
    monkeypatch.setenv("EINFRACZ_API_KEY", "test-only-key")
    # Real manual workflows on the development host must not affect synthetic queue capacity.
    monkeypatch.setattr(dashboard_app, "_manual_pipeline_processes", lambda _: [])
    app = dashboard_app.create_app({
        "TESTING": True, "REPO_ROOT": repo, "RUNS_DIR": repo / "data/runs",
        "REGISTRY_PATH": repo / "data/inputs/drug_groups.yaml", "LOG_DIRS": [repo / "logs"],
        "JOB_DB": tmp_path / "jobs.sqlite3", "JOB_LOG_DIR": tmp_path / "job-logs",
    })
    dispatcher = app.extensions["dashboard_dispatcher"]
    online = {"ollama-worker-03"}

    def health(resource, **_):
        return {"available": resource["id"] in online, "state": "online" if resource["id"] in online else "offline",
                "note": None, "models": API_MODELS if resource["provider"] == "einfracz" else MODELS}

    monkeypatch.setattr(dispatcher.health, "status", health)
    launched = []

    def launch(_app, job):
        launched.append(job)
        # Fake a persistent live supervisor without spawning anything.
        store.update(job["id"], status="running", pid=os.getpid(),
                     proc_start=dashboard_app._process_identity(os.getpid()))

    monkeypatch.setattr(dashboard_app, "_spawn_job", launch)
    store = JobStore(app.config["JOB_DB"])
    return SimpleNamespace(app=app, client=app.test_client(), dispatcher=dispatcher,
                           store=store, online=online, launched=launched, profile=profile)


def enqueue(queue, target="dg-A", resource="ollama-worker-03", **fields):
    response = queue.client.post("/api/jobs", json={"kind": "group", "target": target,
                                                  "resource_id": resource, **fields})
    assert response.status_code == 201, response.json
    assert response.json["job"]["status"] == "queued"
    return response.json["job"]["id"]


def test_prefers_selected_endpoint_and_waits_until_capacity_frees(queue):
    first, second = enqueue(queue), enqueue(queue, "dg-B")
    queue.dispatcher.tick()
    assert [j["id"] for j in queue.launched] == [first]
    assert queue.store.get(second)["status"] == "queued"
    assert queue.store.get(first)["resource_id"] == "ollama-worker-03"
    queue.store.update(first, status="succeeded")
    queue.dispatcher.tick()
    assert [j["id"] for j in queue.launched] == [first, second]


def test_busy_preferred_host_routes_to_other_worker(queue):
    queue.online.add("ollama-worker-07")
    first, second = enqueue(queue), enqueue(queue, "dg-B")
    queue.dispatcher.tick()
    assert queue.store.get(first)["resource_id"] == "ollama-worker-03"
    job = queue.store.get(second)
    assert job["resource_id"] == "ollama-worker-07"
    spec = json.loads(job["spec_json"])
    assert spec["preferred_resource"]["id"] == "ollama-worker-03"
    assert _child_environment(spec)["DG_OLLAMA_URL"] == "http://worker-07.example.invalid:11434"


def test_offline_preferred_host_routes_to_einfra_with_translated_models(queue):
    queue.online.clear()
    queue.online.add("einfracz")
    job_id = enqueue(queue)
    queue.dispatcher.tick()
    job = queue.store.get(job_id)
    assert job["resource_id"] == "einfracz"
    assert job["model"] == "qwen3.8-27b"
    spec = json.loads(job["spec_json"])
    env = _child_environment(spec)
    assert env["DG_BACKEND"] == "einfracz"
    assert env["DG_VISION_MODEL"] == "qwen3.8-27b"
    assert env["DG_XCHECK_MODEL"] == "gpt-oss-120b"
    assert env["DG_NO_XCHECK"] == "0"
    assert env["DG_WAIT_FOR_RESOURCE"] == "1"
    assert env["PK_OLLAMA_NO_FALLBACK"] == "1"
    assert "DG_ALLOW_RESOURCE_OVERLAP" not in env
    assert "test-only-key" not in job["spec_json"]


def test_einfra_capacity_is_hard_limit_without_parallel_override(queue):
    queue.online.clear()
    queue.online.add("einfracz")
    queue.profile.write_text(yaml.safe_dump({"resources": [{"id": "einfracz", "capacity": 2}] + [
        _worker(n, enabled=True) for n in ("03", "02", "07")]}))
    ids = [enqueue(queue, group, allow_parallel=True) for group in ("dg-A", "dg-B", "dg-C")]
    queue.dispatcher.tick()
    assert [queue.store.get(j)["status"] for j in ids] == ["running", "running", "queued"]


def test_pinned_job_does_not_fall_back_and_queue_survives_restart(queue):
    queue.online.clear()
    queue.online.add("ollama-worker-07")
    job_id = enqueue(queue, allow_pool=False)
    queue.dispatcher.tick()
    assert not queue.launched
    replacement = Dispatcher(JobStore(queue.store.path), usage=queue.dispatcher.usage,
                             ready=queue.dispatcher.ready, launch=queue.dispatcher.launch,
                             reconcile=queue.dispatcher.reconcile, logger=logging.getLogger(__name__))
    replacement.health = queue.dispatcher.health
    queue.online.add("ollama-worker-03")
    replacement.tick()
    assert queue.store.get(job_id)["resource_id"] == "ollama-worker-03"
    assert queue.store.get(job_id)["status"] == "running"


def test_cancel_queued_job_never_launches_and_has_no_leases(queue):
    job_id = enqueue(queue)
    result = queue.client.post(f"/api/jobs/{job_id}/stop", json={})
    assert result.status_code == 202
    assert result.json["job"]["status"] == "cancelled"
    queue.dispatcher.tick()
    assert not queue.launched
    assert not queue.store.reserve(job_id, get_resource("ollama-worker-03"))


def test_overlapping_drugs_wait_but_independent_work_can_pass(queue):
    queue.online.add("ollama-worker-07")
    first = enqueue(queue)
    second = enqueue(queue)  # same drugs, different queued invocation
    independent = enqueue(queue, "dg-B")
    queue.dispatcher.tick()
    assert [j["id"] for j in queue.launched] == [first, independent]
    assert queue.store.get(second)["status"] == "queued"
    queue.store.update(first, status="succeeded")
    queue.dispatcher.tick()
    assert queue.store.get(second)["status"] == "running"


def test_manual_drug_lock_blocks_dispatch_not_enqueue(queue):
    lock = queue.app.config["REPO_ROOT"] / "data/runs/.job-locks/drug_alpha.lock"
    lock.mkdir(parents=True)
    (lock / "owner").write_text(f"{os.getpid()}\nmanual drug workflow\n")
    job_id = enqueue(queue)
    queue.dispatcher.tick()
    assert queue.store.get(job_id)["status"] == "queued"
    (lock / "owner").unlink()
    lock.rmdir()
    queue.dispatcher.tick()
    assert queue.store.get(job_id)["status"] == "running"


def test_queue_status_and_runtime_offline_exclusion_are_public(queue):
    job_id = enqueue(queue)
    jobs = queue.client.get("/api/jobs").json
    assert jobs["queue_interval"] == 60
    row = next(j for j in jobs["jobs"] if j["id"] == job_id)
    assert row["queue_position"] == 1
    resources = {r["id"]: r for r in queue.client.get("/api/resources").json["resources"]}
    assert not resources["ollama-worker-07"]["available"]
    assert resources["ollama-worker-07"]["available_slots"] == 0
    assert resources["ollama-worker-07"]["enabled"]  # configuration is not rewritten


def test_crosscheck_pool_translates_only_secondary_and_keeps_primary_attribution(queue):
    queue.online.clear()
    queue.online.add("einfracz")
    record = queue.app.config["RUNS_DIR"] / "dg-A.json"
    record.write_text(json.dumps({"label": "dg-A", "model": "gpt-6-luna", "status": "finished"}))
    job_id = enqueue(queue, kind="crosscheck", domains=["pd"])
    queue.dispatcher.tick()
    spec = json.loads(queue.store.get(job_id)["spec_json"])
    assert spec["primary_model"] == "gpt-6-luna"
    assert spec["resource"]["xcheck_model"] == "gpt-oss-120b"
    assert _child_environment(spec)["DG_MODEL"] == "gpt-6-luna"


def test_atomic_reservation_blocks_concurrent_dispatch_and_resource_aliases(tmp_path):
    store = JobStore(tmp_path / "jobs.sqlite3")
    resource = {"id": "node03", "name": "Node 03", "provider": "ollama", "model": "qwen3.8:27b",
                "lease_key": "http://node03:11434", "capacity": 1}
    ids = [store.create({"kind": "drug", "target": name, "target_key": name,
                         "resource": resource, "drug_keys": [name]}, tmp_path / f"{name}.log", queued=True)["id"]
           for name in ("alpha", "beta")]
    alias = {**resource, "id": "alias"}
    with ThreadPoolExecutor(2) as executor:
        results = list(executor.map(lambda j: store.reserve(j, alias), ids))
    assert sum(results) == 1
    assert len(store.queued()) == 1


@pytest.mark.parametrize("model", ["qwen3.8:27b-mtp-q8_0", "qwen3.8-27b", "gpt-oss:120b", "gpt-oss-120b"])
def test_model_family_recognizes_provider_aliases(model):
    assert model_family(model) is not None


@pytest.mark.parametrize("model", ["qwen3.8-4b", "gpt-oss:20b", "glm-5.3-flash", "gpt-6-luna"])
def test_pool_never_substitutes_another_model_family(model):
    assert model_family(model) is None


def test_health_excludes_offline_host_and_recovers_on_next_probe(tmp_path, monkeypatch):
    profile = tmp_path / "opt-in.yaml"   # private workers are opt-in
    profile.write_text(yaml.safe_dump({"resources": [_worker("03", enabled=True)]}))
    monkeypatch.setenv("PHARMACOLIB_DASHBOARD_RESOURCES", str(profile))
    resource = get_resource("ollama-worker-03")
    calls = []

    def unavailable(*a, **kw):
        calls.append((a, kw))
        raise requests.ConnectionError("do-not-publish-secret")

    monkeypatch.setattr(requests, "get", unavailable)
    health = ResourceHealth(interval=60)
    status = health.status(resource, probe=True)
    assert not status["available"]
    assert "do-not-publish-secret" not in repr(status)
    health.status(resource, probe=True)
    assert len(calls) == 1
    monkeypatch.setattr(requests, "get", lambda *a, **kw: SimpleNamespace(
        raise_for_status=lambda: None, json=lambda: {"models": [{"name": name} for name in MODELS]}))
    health.interval = 0
    assert health.status(resource, probe=True)["available"]


def test_missing_required_reader_model_keeps_job_queued(queue):
    spec = {"kind": "group", "resource": get_resource("ollama-worker-03"), "allow_pool": True}
    destination = get_resource("einfracz")
    assert compatible_resource(spec, destination, {"available": True, "models": {"qwen3.8-27b"}}) is None


def test_gpt_primary_and_qwen_vision_translate_without_changing_family(queue):
    preferred = {**get_resource("ollama-worker-03"), "model": "gpt-oss:120b",
                 "vision_model": "qwen3.8:27b-mtp-q8_0", "xcheck_model": "qwen3.8:27b-mtp-q8_0"}
    result = compatible_resource({"kind": "group", "resource": preferred, "allow_pool": True},
                                 get_resource("einfracz"), {"available": True, "models": API_MODELS})
    assert result["model"] == "gpt-oss-120b"
    assert result["vision_model"] == "qwen3.8-27b"
    assert result["xcheck_model"] == "qwen3.8-27b"


def test_background_dispatch_runs_without_browser_polling(queue, monkeypatch):
    job_id = enqueue(queue)
    launched = threading.Event()
    original = queue.dispatcher.launch

    def launch(job):
        original(job)
        launched.set()

    monkeypatch.setattr(queue.dispatcher, "launch", launch)
    queue.dispatcher.start()
    try:
        assert launched.wait(5), "background dispatcher did not start the queued job"
        assert queue.store.get(job_id)["status"] == "running"
    finally:
        queue.dispatcher.stop()
        queue.dispatcher._thread.join(5)


def test_health_einfra_uses_model_catalog_and_private_credentials(queue, monkeypatch):
    captured = {}

    def get(url, **kwargs):
        captured.update(url=url, **kwargs)
        return SimpleNamespace(raise_for_status=lambda: None,
                               json=lambda: {"data": [{"id": model} for model in API_MODELS]})

    monkeypatch.setattr(requests, "get", get)
    health = ResourceHealth()
    resource = get_resource("einfracz")
    result = health.status(resource, probe=True)
    assert result["models"] == API_MODELS
    assert captured["url"] == "https://llm.ai.e-infra.cz/v1/models"
    assert captured["headers"]["Authorization"] == "Bearer test-only-key"
    assert "test-only-key" not in repr(result)


def test_alias_external_claims_cannot_bypass_capacity(tmp_path):
    store = JobStore(tmp_path / "jobs.sqlite3")
    resource = {"id": "r", "name": "R", "provider": "einfracz", "model": "qwen3.8-27b",
                "lease_key": "https://api.example/v1", "capacity": 2}
    job = store.create({"kind": "drug", "target": "alpha", "target_key": "alpha",
                        "resource": resource, "drug_keys": ["alpha"]}, tmp_path / "a.log", queued=True)
    assert not store.reserve(job["id"], resource, external_slots=2)
    assert store.reserve(job["id"], resource, external_slots=1)


def test_waiting_job_does_not_overtake_earlier_overlapping_work(queue):
    first = enqueue(queue, allow_pool=False)
    queue.online.clear()
    queue.online.add("ollama-worker-07")
    second = enqueue(queue)  # compatible free endpoint, but same drug as older pinned job
    independent = enqueue(queue, "dg-B")
    queue.dispatcher.tick()
    assert queue.store.get(first)["status"] == "queued"
    assert queue.store.get(second)["status"] == "queued"
    assert queue.store.get(independent)["status"] == "running"


def test_manual_resource_claim_routes_job_to_another_endpoint(queue):
    lock = queue.app.config["REPO_ROOT"] / "data/runs/.hosts/http___worker_03_example_invalid_11434.lock"
    lock.mkdir(parents=True)
    (lock / "owner").write_text(f"{os.getpid()}\nmanual other pipeline\n")
    queue.online.add("ollama-worker-07")
    job_id = enqueue(queue)
    queue.dispatcher.tick()
    assert queue.store.get(job_id)["resource_id"] == "ollama-worker-07"


def test_script_slot_claims_do_not_overflow_and_wait_option_retries(tmp_path):
    script = Path(dashboard_app.paths.REPO_ROOT) / "scripts/lib/job_lock.sh"
    root = tmp_path / "locks"
    lock = root / "resource.lock"
    lock.mkdir(parents=True)
    (lock / "owner").write_text(f"{os.getpid()}\nmanual job\n")
    env = {**os.environ, "JOB_LOCK_ROOT": str(root), "DG_ALLOW_RESOURCE_OVERLAP": "0",
           "DG_WAIT_FOR_RESOURCE": "0"}
    result = subprocess.run(["bash", "-c", 'source "$1"; claim_job_slots resource test 1', "bash", str(script)],
                            env=env, text=True, capture_output=True, timeout=5)
    assert result.returncode == 1
    assert len(list(root.iterdir())) == 1
    # Stub the poll sleep to free a synthetic lock on the first wait, without sleeping or
    # starting any real pipeline. The next atomic claim succeeds and is released normally.
    env["DG_WAIT_FOR_RESOURCE"] = "1"
    result = subprocess.run(["bash", "-c", '''source "$1"
sleep() { rm "$JOB_LOCK_ROOT/resource.lock/owner"; rmdir "$JOB_LOCK_ROOT/resource.lock"; }
claim_job_slots resource test 1
release_job_lock
''', "bash", str(script)], env=env, text=True, capture_output=True, timeout=5)
    assert result.returncode == 0
    assert "waiting for a resource slot" in result.stdout
    assert not list(root.iterdir())


def test_concurrent_dispatchers_do_not_launch_job_twice(queue):
    job_id = enqueue(queue)
    other = Dispatcher(JobStore(queue.store.path), usage=queue.dispatcher.usage,
                       ready=queue.dispatcher.ready, launch=queue.dispatcher.launch,
                       reconcile=queue.dispatcher.reconcile, logger=logging.getLogger(__name__))
    other.health = queue.dispatcher.health
    with ThreadPoolExecutor(2) as executor:
        list(executor.map(lambda dispatcher: dispatcher.tick(), [queue.dispatcher, other]))
    assert [job["id"] for job in queue.launched] == [job_id]


def test_queue_form_explains_pooling_and_waiting(queue):
    html = queue.client.get("/").get_data(as_text=True)
    assert 'id="job-pool"' in html
    assert "Add to queue" in html
    assert "waiting jobs are checked each minute" in html
    assert "can send data to e-INFRA" in html


def test_disabled_endpoint_is_never_used_even_when_online(queue):
    queue.profile.write_text(yaml.safe_dump({"resources": [
        _worker("07", enabled=False), _worker("03", enabled=True), _worker("02", enabled=True)]}))
    queue.online.clear()
    queue.online.add("ollama-worker-07")
    job_id = enqueue(queue)
    queue.dispatcher.tick()
    assert queue.store.get(job_id)["status"] == "queued"
