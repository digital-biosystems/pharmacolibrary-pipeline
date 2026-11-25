"""The default LLM backend and model of every agent and extraction step.

Since 2026-11-02 the default is e-INFRA CZ (`einfracz`, OpenAI-compatible, key in
EINFRACZ_API_KEY or ~/.config/pharmacolibrary/einfracz_api_key) with qwen3.8-27b, which also
reads table images. Before that it was the Ollama host pool.

    PK_BACKEND=ollama      the old default for one run or one shell
    EINFRACZ_MODEL=…       another e-INFRA model as the default

An explicit --backend / --model always wins. Kept free of imports so any module, also a light
CLI, can read it without loading the agent stack.
"""
from __future__ import annotations

import os
from pathlib import Path

CONFIG_HOME = Path.home() / ".config" / "pharmacolibrary"
LOOPBACK_OLLAMA_URL = "http://127.0.0.1:11434"


def deployment_setting(env: str, filename: str, default: str = "") -> str:
    """Read environment, then an optional private one-value file, then the default."""
    value = os.environ.get(env, "").strip()
    if value:
        return value
    path = Path(os.environ.get(f"{env}_FILE", "").strip() or CONFIG_HOME / filename).expanduser()
    try:
        return path.read_text(encoding="utf-8").strip() or default
    except FileNotFoundError:
        return default


def ollama_host() -> str:
    return deployment_setting("OLLAMA_HOST", "ollama_host", LOOPBACK_OLLAMA_URL)


def local_ollama_host() -> str:
    return deployment_setting("PK_LOCAL_OLLAMA_URL", "local_ollama_url", LOOPBACK_OLLAMA_URL)

EINFRACZ_DEFAULT_MODEL = "qwen3.8-27b"
# the cross-check's second reader on e-INFRA: the other model family, as on the Ollama lane
EINFRACZ_XCHECK_MODEL = "gpt-oss-120b"

DEFAULT_BACKEND = (os.environ.get("PK_BACKEND") or "einfracz").strip().lower()
