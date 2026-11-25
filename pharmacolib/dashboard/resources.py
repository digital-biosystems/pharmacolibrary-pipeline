"""Configured execution resources for the dashboard scheduler.

Profile definitions contain endpoints/model IDs and secret *environment variable names*, never
API key values. User-specific profiles live outside the repository.
"""
from __future__ import annotations

import os
import re
import stat
from pathlib import Path
from urllib.parse import urlsplit

import yaml


DEFAULT_RESOURCES = [
    {
        "id": "einfracz", "name": "e-INFRA CZ", "provider": "einfracz",
        "endpoint": "https://llm.ai.e-infra.cz/v1/", "model": "qwen3.8-27b",
        "vision_model": "qwen3.8-27b", "xcheck_model": "gpt-oss-120b",
        "external": True, "capacity": 4, "enabled": True,
    },
    {
        "id": "ollama-cloud", "name": "Ollama Cloud · public API", "provider": "ollama",
        "endpoint": "https://ollama.com", "model": "glm-5.3-flash",
        "vision_model": "glm-5.3-flash", "requires_api_key": True,
        "no_xcheck": True, "external": True, "capacity": 2, "enabled": True,
    },
    {
        "id": "openai", "name": "OpenAI", "provider": "openai",
        "endpoint": "https://api.openai.com/v1", "model": "gpt-5.4-mini",
        "vision_model": "gpt-5.4-mini", "no_xcheck": True, "external": True,
        "capacity": 2, "enabled": True,
    },
]

_PROVIDERS = {"ollama", "openai", "einfracz", "anthropic"}
_ID = re.compile(r"^[a-z0-9][a-z0-9._-]{0,63}$")
_KEY_ENV = {"ollama": "OLLAMA_API_KEY", "openai": "OPENAI_API_KEY",
            "einfracz": "EINFRACZ_API_KEY", "anthropic": "ANTHROPIC_API_KEY"}
_KEY_FILES = {"ollama": "~/.config/pharmacolibrary/ollama_api_key",
              "openai": "~/.config/pharmacolibrary/openai_api_key",
              "einfracz": "~/.config/pharmacolibrary/einfracz_api_key",
              "anthropic": "~/.config/pharmacolibrary/anthropic_api_key"}
_PROFILE_FIELDS = {"id", "name", "provider", "endpoint", "model", "vision_model",
                   "xcheck_model", "enabled", "requires_api_key", "credential_env",
                   "no_xcheck", "external", "think_level", "insecure_ssl", "capacity", "allow_pool"}


class ResourceConfigError(ValueError):
    """A resource profile is invalid or references a missing credential."""


def config_path() -> Path:
    override = os.environ.get("PHARMACOLIB_DASHBOARD_RESOURCES")
    if override:
        return Path(override).expanduser()
    return Path.home() / ".config" / "pharmacolibrary" / "dashboard" / "resources.yaml"


def _key_file(provider: str, env_name: str) -> Path | None:
    if env_name != _KEY_ENV[provider] or provider not in _KEY_FILES:
        return None
    return Path(os.environ.get(env_name + "_FILE") or _KEY_FILES[provider]).expanduser()


def _read_key_file(provider: str, env_name: str) -> str:
    path = _key_file(provider, env_name)
    if path is None:
        return ""
    try:
        return path.read_text(encoding="utf-8").strip()
    except OSError:
        return ""


def _key_file_warning(profile: dict) -> str | None:
    env_name = profile.get("credential_env") or _KEY_ENV[profile["provider"]]
    path = _key_file(profile["provider"], env_name)
    if path is None:
        return None
    try:
        mode = stat.S_IMODE(path.stat().st_mode)
    except OSError:
        return None
    if mode & 0o077:
        return f"{path.name} is mode {mode:04o}; restrict it with chmod 600"
    return None


def _credentials(profile: dict) -> tuple[bool, str | None]:
    provider = profile["provider"]
    env_name = str(profile.get("credential_env") or _KEY_ENV[provider])
    needs_key = provider != "ollama" or bool(profile.get("requires_api_key")) \
        or "ollama.com" in (urlsplit(profile.get("endpoint") or "").hostname or "").lower()
    if not needs_key:
        return True, None
    if not re.fullmatch(r"[A-Z][A-Z0-9_]{2,63}", env_name):
        raise ResourceConfigError(f"invalid credential_env for {profile['id']}")
    if os.environ.get(env_name, "").strip():
        return True, None
    if _read_key_file(provider, env_name):
        return True, None
    return False, f"Configure {env_name} in the dashboard service environment"


def _validate(profile: dict) -> dict:
    if not isinstance(profile, dict):
        raise ResourceConfigError("each resource entry must be a mapping")
    unknown = set(profile) - _PROFILE_FIELDS
    if unknown:
        raise ResourceConfigError(
            f"unsupported resource fields {', '.join(sorted(unknown))}; configure credentials "
            "through a private key file or environment variable, never in resources.yaml")
    resource = dict(profile)
    resource_id = str(resource.get("id") or "")
    provider = str(resource.get("provider") or "").lower()
    if not _ID.fullmatch(resource_id):
        raise ResourceConfigError(f"invalid resource id {resource_id!r}")
    if provider not in _PROVIDERS:
        raise ResourceConfigError(f"unsupported provider {provider!r} for {resource_id}")
    resource["id"] = resource_id
    resource["provider"] = provider
    resource["name"] = str(resource.get("name") or resource_id)[:120]
    resource["model"] = str(resource.get("model") or "").strip()
    if not resource["model"]:
        raise ResourceConfigError(f"resource {resource_id} needs a model")
    resource["vision_model"] = str(resource.get("vision_model") or resource["model"]).strip()
    resource["xcheck_model"] = str(resource.get("xcheck_model") or "").strip()
    endpoint = str(resource.get("endpoint") or "").strip().rstrip("/")
    if provider == "ollama" or endpoint:
        parsed = urlsplit(endpoint)
        if parsed.scheme not in ("http", "https") or not parsed.hostname \
                or parsed.username or parsed.password or parsed.query or parsed.fragment:
            raise ResourceConfigError(
                f"resource {resource_id} needs an HTTP(S) endpoint without embedded credentials/query data")
    resource["endpoint"] = endpoint
    if provider == "ollama":
        resource["lease_key"] = endpoint
    elif provider == "openai":
        resource["lease_key"] = endpoint or "https://api.openai.com/v1"
    elif provider == "einfracz":
        resource["lease_key"] = endpoint or "https://llm.ai.e-infra.cz/v1/"
    else:
        resource["lease_key"] = endpoint or "https://api.anthropic.com"
    resource["lease_key"] = resource["lease_key"].rstrip("/")
    resource["enabled"] = bool(resource.get("enabled", True))
    resource["allow_pool"] = resource.get("allow_pool") is True
    resource["requires_api_key"] = bool(resource.get("requires_api_key", False))
    resource["no_xcheck"] = bool(resource.get("no_xcheck", False))
    resource["external"] = bool(resource.get("external", provider != "ollama" or
                                             "ollama.com" in (urlsplit(endpoint).hostname or "").lower()))
    try:
        resource["capacity"] = int(resource.get("capacity", 1))
    except (TypeError, ValueError) as exc:
        raise ResourceConfigError(f"capacity for {resource_id} must be an integer") from exc
    if not 1 <= resource["capacity"] <= 64:
        raise ResourceConfigError(f"capacity for {resource_id} must be between 1 and 64")
    resource["credential_env"] = str(resource.get("credential_env") or _KEY_ENV[provider])
    if not re.fullmatch(r"[A-Z][A-Z0-9_]{2,63}", resource["credential_env"]):
        raise ResourceConfigError(f"invalid credential_env for {resource_id}")
    ready, note = _credentials(resource)
    resource["credentials_ready"] = ready
    resource["credential_note"] = note
    resource["credential_warning"] = _key_file_warning(resource)
    resource["in_run_xcheck"] = not resource["no_xcheck"] and \
        (provider == "ollama" or bool(resource["xcheck_model"]))
    return resource


def list_resources(*, include_disabled: bool = True) -> list[dict]:
    """Load built-in provider choices, overlaid by optional private user profiles."""
    path = config_path()
    entries = [dict(item) for item in DEFAULT_RESOURCES]
    if path.is_file():
        try:
            document = yaml.safe_load(path.read_text(encoding="utf-8")) or {}
        except (OSError, yaml.YAMLError) as exc:
            raise ResourceConfigError(f"cannot read resource profiles {path}: {exc}") from exc
        user_entries = document.get("resources", []) if isinstance(document, dict) else None
        if not isinstance(user_entries, list):
            raise ResourceConfigError(f"{path} must contain a resources list")
        replacements = {}
        for item in user_entries:
            if not isinstance(item, dict) or not item.get("id"):
                raise ResourceConfigError("each user resource needs an id")
            replacements[str(item["id"])] = item
        merged = []
        found = set()
        for default in entries:
            replacement = replacements.get(default["id"])
            merged.append({**default, **replacement} if replacement else default)
            found.add(default["id"])
        merged.extend(item for item in user_entries if str(item["id"]) not in found)
        entries = merged
    resources = [_validate(item) for item in entries]
    ids = [r["id"] for r in resources]
    if len(ids) != len(set(ids)):
        raise ResourceConfigError("resource IDs must be unique")
    if not include_disabled:
        resources = [r for r in resources if r["enabled"] and r["credentials_ready"]]
    return resources


def get_resource(resource_id: str) -> dict:
    for resource in list_resources():
        if resource["id"] == resource_id:
            if not resource["enabled"]:
                raise ResourceConfigError(f"resource {resource_id} is disabled")
            if not resource["credentials_ready"]:
                raise ResourceConfigError(resource["credential_note"] or "resource credentials missing")
            return resource
    raise ResourceConfigError(f"unknown resource {resource_id!r}")


def environment_for(resource: dict, *, base: dict[str, str] | None = None) -> dict[str, str]:
    """Return child-process environment overrides for one profile; never inject secret values."""
    env = dict(base or os.environ)
    provider = resource["provider"]
    key_target = _KEY_ENV[provider]
    key_source = resource.get("credential_env") or key_target
    key_value = env.get(key_source, "").strip() or _read_key_file(provider, key_source)
    # The child receives only the selected provider's credential. A worker service may itself
    # have several keys configured for its own resource selector.
    for variable in set(_KEY_ENV.values()) | {"OPENAI_ADMIN_KEY"}:
        env.pop(variable, None)
    if key_source != key_target:
        env.pop(key_source, None)
    if key_value:
        env[key_target] = key_value
    env["DG_BACKEND"] = provider
    env["DG_MODEL"] = resource["model"]
    env["DG_VISION_MODEL"] = resource["vision_model"]
    env["DG_RESOURCE_SLOTS"] = str(resource["capacity"])
    env.pop("DG_XCHECK_MODEL", None)
    if resource.get("xcheck_model"):
        env["DG_XCHECK_MODEL"] = resource["xcheck_model"]
        env["PK_SCHOLAR_XCHECK_MODEL"] = resource["xcheck_model"]
    env.pop("DG_ALLOW_RESOURCE_OVERLAP", None)
    if resource["no_xcheck"]:
        env["DG_NO_XCHECK"] = "1"
        env["PK_SCHOLAR_XCHECK"] = "0"
    elif resource.get("xcheck_model"):
        env["DG_NO_XCHECK"] = "0"
        if provider != "ollama":
            env["PK_SCHOLAR_XCHECK"] = "1"
    if provider == "ollama":
        env["DG_OLLAMA_URL"] = resource["endpoint"]
        env.pop("OPENAI_BASE_URL", None)
        hosted_ollama = "ollama.com" in (urlsplit(resource["endpoint"]).hostname or "").lower()
        if hosted_ollama:
            env["PK_OLLAMA_SCHEMA_IN_PROMPT"] = "1"
            env["PK_OLLAMA_THINK_LEVEL"] = str(resource.get("think_level") or "low")
            if resource.get("insecure_ssl"):
                env["PK_AGENT_INSECURE_SSL"] = "1"
            else:
                env.pop("PK_AGENT_INSECURE_SSL", None)
        else:
            env.pop("OLLAMA_API_KEY", None)
    elif provider == "openai":
        if resource.get("endpoint"):
            env["OPENAI_BASE_URL"] = resource["endpoint"]
    elif provider == "einfracz":
        if resource.get("endpoint"):
            env["EINFRACZ_BASE_URL"] = resource["endpoint"]
        env["EINFRACZ_MODEL"] = resource["model"]
    elif provider == "anthropic" and resource.get("endpoint"):
        env["ANTHROPIC_BASE_URL"] = resource["endpoint"]
    return env
