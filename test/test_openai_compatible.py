"""pk.agent.OPENAI_COMPATIBLE: an OpenAI-compatible provider is a base URL and a key."""
import os
import sys
from types import SimpleNamespace

import pytest

from pharmacolib.pk import agent


def test_einfracz_reads_its_key_from_the_environment_first(monkeypatch, tmp_path):
    f = tmp_path / "key"
    f.write_text("from-file\n")
    monkeypatch.setenv("EINFRACZ_API_KEY_FILE", str(f))
    monkeypatch.setenv("EINFRACZ_API_KEY", "from-env")
    monkeypatch.delenv("EINFRACZ_BASE_URL", raising=False)
    assert agent.openai_provider("einfracz") == ("https://llm.ai.e-infra.cz/v1/", "from-env")


def test_einfracz_falls_back_to_the_key_file(monkeypatch, tmp_path):
    f = tmp_path / "key"
    f.write_text("from-file\n")
    monkeypatch.delenv("EINFRACZ_API_KEY", raising=False)
    monkeypatch.setenv("EINFRACZ_API_KEY_FILE", str(f))
    monkeypatch.setenv("EINFRACZ_BASE_URL", "https://example.org/v1")
    assert agent.openai_provider("einfracz") == ("https://example.org/v1", "from-file")


def test_openai_reads_its_private_key_file(monkeypatch, tmp_path):
    f = tmp_path / "openai-key"
    f.write_text("openai-from-file\n")
    monkeypatch.delenv("OPENAI_API_KEY", raising=False)
    monkeypatch.setenv("OPENAI_API_KEY_FILE", str(f))
    assert agent.openai_provider("openai") == (None, "openai-from-file")


def test_ollama_key_file_is_used_only_for_hosted_ollama(monkeypatch, tmp_path):
    f = tmp_path / "ollama-key"
    f.write_text("ollama-from-file\n")
    monkeypatch.delenv("OLLAMA_API_KEY", raising=False)
    monkeypatch.setenv("OLLAMA_API_KEY_FILE", str(f))
    assert agent.ollama_api_key() == "ollama-from-file"
    assert agent.ollama_auth_headers("https://ollama.com") == {
        "Authorization": "Bearer ollama-from-file"}
    assert agent.ollama_auth_headers("http://internal-ollama:11434") == {}


def test_ollama_client_does_not_forward_cloud_key_to_internal_host(monkeypatch):
    calls = []

    def client_factory(*, host, headers, **kwargs):
        calls.append((host, headers, "OLLAMA_API_KEY" in os.environ))
        return object()

    monkeypatch.setitem(sys.modules, "ollama", SimpleNamespace(Client=client_factory))
    monkeypatch.setenv("OLLAMA_API_KEY", "private-cloud-key")
    agent.ollama_client("http://internal-ollama:11434")
    agent.ollama_client("https://ollama.com")
    assert calls == [
        ("http://internal-ollama:11434", {}, False),
        ("https://ollama.com", {"Authorization": "Bearer private-cloud-key"}, False),
    ]
    assert os.environ["OLLAMA_API_KEY"] == "private-cloud-key"


def test_no_key_is_an_error_naming_the_variable(monkeypatch, tmp_path):
    monkeypatch.delenv("EINFRACZ_API_KEY", raising=False)
    monkeypatch.setenv("EINFRACZ_API_KEY_FILE", str(tmp_path / "missing"))
    with pytest.raises(RuntimeError, match="EINFRACZ_API_KEY"):
        agent.openai_provider("einfracz")


def test_einfracz_defaults_to_qwen3_8_27b(monkeypatch):
    # the default backend since 2026-11-02 (llm_defaults); a model-less call gets its model
    monkeypatch.setenv("EINFRACZ_API_KEY", "k")
    from pharmacolib import llm_defaults
    assert llm_defaults.EINFRACZ_DEFAULT_MODEL == "qwen3.8-27b"
    assert agent.make_backend("einfracz", "", None).model == "qwen3.8-27b"
    assert agent.DEFAULT_VISION_MODELS["einfracz"] in ("qwen3.8-27b",
                                                        os.environ.get("EINFRACZ_VISION_MODEL"),
                                                        os.environ.get("EINFRACZ_MODEL"))
    with pytest.raises(ValueError, match="--model"):
        agent.make_backend("openai", "", None)
    b = agent.make_backend("einfracz", "qwen3.8-27b", None)
    assert b.provider == "einfracz" and b.client.base_url.host == "llm.ai.e-infra.cz"


def test_qwen_on_einfracz_is_sent_without_reasoning(monkeypatch):
    monkeypatch.delenv("EINFRACZ_THINK", raising=False)
    off = {"chat_template_kwargs": {"enable_thinking": False}}
    assert agent.openai_extra_body("einfracz", "qwen3.8-27b") == off
    assert agent.openai_extra_body("einfracz", "gpt-oss-120b") is None
    assert agent.openai_extra_body("openai", "qwen3.8-27b") is None
    monkeypatch.setenv("EINFRACZ_THINK", "1")
    assert agent.openai_extra_body("einfracz", "qwen3.8-27b") is None


def test_a_model_the_switch_was_not_measured_on_keeps_its_reasoning(monkeypatch):
    """enable_thinking=False is sent only to the families measured with it. qwen4.0-35b
    answered NONE for half the openFDA labels when it was served without reasoning."""
    monkeypatch.delenv("EINFRACZ_THINK", raising=False)
    off = {"chat_template_kwargs": {"enable_thinking": False}}
    assert agent.openai_extra_body("einfracz", "qwen3.8-27b") == off
    assert agent.openai_extra_body("einfracz", "kimi-k3") == off
    assert agent.openai_extra_body("einfracz", "qwen4.0-35b") is None
    assert agent.openai_extra_body("einfracz", "QWEN4.0-35B") is None
