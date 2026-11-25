from pharmacolib import llm_defaults, publication_safety
from pharmacolib.pk import run_state


def test_setting_precedence(tmp_path, monkeypatch):
    monkeypatch.setattr(llm_defaults, "CONFIG_HOME", tmp_path)
    monkeypatch.delenv("OLLAMA_HOST", raising=False)
    monkeypatch.delenv("OLLAMA_HOST_FILE", raising=False)
    assert llm_defaults.ollama_host() == llm_defaults.LOOPBACK_OLLAMA_URL
    (tmp_path / "ollama_host").write_text("http://worker.example.invalid\n", encoding="utf-8")
    assert llm_defaults.ollama_host() == "http://worker.example.invalid"
    other = tmp_path / "override"
    other.write_text("http://other.example.invalid", encoding="utf-8")
    monkeypatch.setenv("OLLAMA_HOST_FILE", str(other))
    assert llm_defaults.ollama_host() == "http://other.example.invalid"
    monkeypatch.setenv("OLLAMA_HOST", "http://explicit.example.invalid")
    assert llm_defaults.ollama_host() == "http://explicit.example.invalid"


def test_private_run_endpoint_is_only_available_to_live_state(tmp_path, monkeypatch):
    endpoint = "http://worker.example.invalid"
    monkeypatch.setattr(run_state, "_pid_alive", lambda _: True)
    run_state.start_record("demo", drugs=1, host=endpoint, runs_dir=tmp_path)
    assert endpoint not in (tmp_path / "demo.json").read_text(encoding="utf-8")
    assert run_state.state("demo", runs_dir=tmp_path)["host"] == "configured endpoint"
    assert run_state.busy_hosts(runs_dir=tmp_path, log_dir=tmp_path) == [endpoint]
    run_state.finish_record("demo", processed=1, totals=None, tokens=None, elapsed_h=0,
                            runs_dir=tmp_path)
    assert run_state.busy_hosts(runs_dir=tmp_path, log_dir=tmp_path) == []
    assert run_state.read_record("demo", runs_dir=tmp_path)["host"] == "configured endpoint"


def test_log_redaction_removes_urls_and_credentials():
    endpoint = "http://worker.example.invalid"
    credential = "sk-" + "proj-" + "A" * 40
    text = publication_safety.redact_log(f"connection failed at {endpoint} token={credential}")
    assert endpoint not in text
    assert credential not in text


def test_private_dashboard_workers_must_explicitly_join_the_pool(tmp_path, monkeypatch):
    from pharmacolib.dashboard.pool import pool_endpoint
    from pharmacolib.dashboard.resources import list_resources

    path = tmp_path / "resources.yaml"
    path.write_text("""resources:
  - id: isolated
    provider: ollama
    endpoint: http://isolated.example.invalid
    model: qwen3.8:27b
  - id: shared
    provider: ollama
    endpoint: http://shared.example.invalid
    model: qwen3.8:27b
    allow_pool: true
""", encoding="utf-8")
    monkeypatch.setenv("PHARMACOLIB_DASHBOARD_RESOURCES", str(path))
    resources = {r["id"]: r for r in list_resources()}
    assert not pool_endpoint(resources["isolated"])
    assert pool_endpoint(resources["shared"])
