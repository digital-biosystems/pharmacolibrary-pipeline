"""pk/model_ids.py — one canonical id per LLM, the serving backend kept apart (release item 5d).

The same model reaches the pipeline under several spellings: `gpt-oss-120b` (e-INFRA CZ),
`gpt-oss:120b` (Ollama tag), `einfracz:gpt-oss-120b` (backend-prefixed key), and a quantised
Ollama build `qwen3.8:27b-mtp-q8_0` of the model e-INFRA serves as `qwen3.8-27b`. Keyed by the
raw string, one model read a paper twice and was counted as two independent readers
(metformin `Zheng_2024`: `[gpt-oss-120b, gpt-oss:120b]`, n_readers 2).

    canonical("einfracz:gpt-oss-120b")        -> "gpt-oss-120b"
    canonical("gpt-oss:120b")                 -> "gpt-oss-120b"
    canonical("qwen3.8:27b-mtp-q8_0")         -> "qwen3.8-27b"
    split("einfracz:gpt-oss-120b")            -> ("gpt-oss-120b", "einfracz")
"""
from __future__ import annotations

import re

BACKENDS = ("einfracz", "ollama", "openai", "anthropic", "claude", "openrouter")

# build details that do not make another model: quantisation, multi-token-prediction build,
# serving tags
_BUILD_SUFFIX = re.compile(r"(?:-(?:mtp|instruct|it|chat|latest|fp\d+|bf16|awq|gguf)|"
                           r"-q\d(?:_[a-z0-9]+)*|-int\d+)+$")


def split(name) -> tuple[str, str | None]:
    """(canonical model id, serving backend or None) of a raw model string."""
    s = str(name or "").strip().lower()
    backend = None
    if ":" in s:
        head, rest = s.split(":", 1)
        if head in BACKENDS:
            backend, s = head, rest
    s = s.replace(":", "-").replace(" ", "-")
    # a vendor prefix ('openai/gpt-oss-120b') is not part of the model's name
    s = s.rsplit("/", 1)[-1]
    s = _BUILD_SUFFIX.sub("", s).replace("_", "-")
    return s, backend


def canonical(name) -> str:
    return split(name)[0]
