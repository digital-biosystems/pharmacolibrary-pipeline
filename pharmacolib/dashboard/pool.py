"""Model-compatible Ollama/e-INFRA routing and bounded, read-only endpoint probes."""
from __future__ import annotations

import os
import re
import threading
import time

import requests

from .resources import _read_key_file


def model_family(model: str) -> str | None:
    model = model.lower()
    if re.fullmatch(r"qwen3\.8[:-]27b(?:[-:].*)?", model):
        return "qwen3.8"
    if re.fullmatch(r"gpt-oss[:-]120b(?:[-:].*)?", model):
        return "gpt-oss"
    return None


def pool_endpoint(resource: dict) -> bool:
    return resource["provider"] == "einfracz" or (
        resource["provider"] == "ollama" and resource.get("allow_pool", False))


def execution_model(spec: dict) -> str:
    resource = spec.get("preferred_resource") or spec["resource"]
    if spec["kind"] == "crosscheck":
        return resource.get("xcheck_model") or resource["model"]
    return resource["model"]


def pooled(spec: dict) -> bool:
    preferred = spec.get("preferred_resource") or spec["resource"]
    return bool(spec.get("allow_pool", True) and pool_endpoint(preferred)
                and model_family(execution_model(spec)))


def _translate(model: str, resource: dict, models: set[str] | None) -> str | None:
    if not model:
        return ""
    family = model_family(model)
    if models is None:
        return model
    if model in models:
        return model
    if not family:
        return None
    defaults = (["qwen3.8:27b-mtp-q8_0", "qwen3.8:27b"] if family == "qwen3.8"
                else ["gpt-oss:120b"])
    if resource["provider"] == "einfracz":
        defaults = ["qwen3.8-27b"] if family == "qwen3.8" else ["gpt-oss-120b"]
    configured = [resource.get(k, "") for k in ("model", "vision_model", "xcheck_model")]
    candidates = configured + defaults + sorted(models)
    return next((m for m in candidates if m in models and model_family(m) == family), None)


def compatible_resource(spec: dict, resource: dict, health: dict) -> dict | None:
    """Translate only provider model aliases, never switch to a different model family.

    Cross-check jobs preserve primary_model as attribution; only the second reader runs.
    Other jobs require their primary, vision and (when enabled) second-reader models.
    """
    if not resource["enabled"] or not resource["credentials_ready"] or not health["available"]:
        return None
    preferred = spec.get("preferred_resource") or spec["resource"]
    if resource["id"] != preferred["id"] and not (pooled(spec) and pool_endpoint(resource)):
        return None
    result = dict(resource)
    models = health.get("models")
    keys = ["model", "vision_model"]
    if spec["kind"] == "crosscheck":
        second = _translate(execution_model(spec), resource, models)
        if not second:
            return None
        result["xcheck_model"] = second
        # Model is the actually executing reader in the job table, not the cached primary.
        result["model"] = second
        return result
    needs_check = (spec["kind"] == "group" and not preferred.get("no_xcheck")) or spec.get("xcheck")
    if needs_check:
        keys.append("xcheck_model")
    for key in keys:
        model = preferred.get(key) or preferred["model"]
        translated = _translate(model, resource, models)
        if not translated:
            return None
        result[key] = translated
    result["no_xcheck"] = not bool(needs_check)
    return result


class ResourceHealth:
    """Transient exclusions: an offline endpoint is automatically reconsidered next minute."""

    def __init__(self, interval: float = 60, timeout: float = 10):
        self.interval = interval
        self.timeout = timeout
        self._cache: dict[tuple, tuple[float, dict]] = {}
        self._lock = threading.Lock()

    def status(self, resource: dict, *, probe: bool = False) -> dict:
        if not resource["enabled"] or not resource["credentials_ready"]:
            return {"available": False, "state": "disabled", "note": resource.get("credential_note")
                    or "Disabled in configuration", "models": None}
        # Pool endpoints need model discovery. Other providers remain pinned and use their
        # existing credential/configuration checks (no new requests to unrelated services).
        if not pool_endpoint(resource):
            return {"available": True, "state": "configured", "note": None, "models": None}
        key = (resource["id"], resource["endpoint"], resource["credential_env"])
        with self._lock:
            previous = self._cache.get(key)
            if previous and (not probe or time.monotonic() - previous[0] < self.interval):
                return dict(previous[1])
            if not probe:
                return {"available": False, "state": "checking", "note": "Awaiting endpoint check",
                        "models": None}
        status = self._probe(resource)
        with self._lock:
            self._cache[key] = (time.monotonic(), status)
        return dict(status)

    def _probe(self, resource: dict) -> dict:
        endpoint = resource["endpoint"].rstrip("/")
        headers = {}
        if resource["provider"] == "einfracz":
            variable = resource["credential_env"]
            key = os.environ.get(variable, "").strip() or _read_key_file("einfracz", variable)
            headers["Authorization"] = f"Bearer {key}"
            url = endpoint + "/models"
        else:
            url = endpoint + "/api/tags"
        try:
            response = requests.get(url, headers=headers, timeout=self.timeout)
            response.raise_for_status()
            payload = response.json()
            if not isinstance(payload, dict):
                raise ValueError("invalid model catalog")
            entries = payload.get("data" if resource["provider"] == "einfracz" else "models")
            if not isinstance(entries, list):
                raise ValueError("invalid model catalog")
            models = {str(item.get("id") or item.get("name") or item.get("model"))
                      for item in entries if isinstance(item, dict)
                      and (item.get("id") or item.get("name") or item.get("model"))}
            if not models:
                return {"available": False, "state": "offline", "note": "No models available; retrying next check",
                        "models": set()}
            return {"available": True, "state": "online", "note": None, "models": models}
        except (requests.RequestException, ValueError, TypeError):
            # Do not serialize exception/response text: upstream errors can echo credentials.
            return {"available": False, "state": "offline", "note": "Endpoint unavailable; retrying next check",
                    "models": set()}
