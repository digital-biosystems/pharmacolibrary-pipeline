#!/usr/bin/env python3
"""
config_loader.py — read pharmacolib/config/{prompts,thresholds}.yaml, with the
current hardcoded value as an in-code fallback default for every lookup (scholar_agent's
prompts/thresholds are externalized so they are hot-swappable without a code deploy).

Deliberately minimal: a single dict-returning read per file, cached at process start, no
hot-reload, no schema validation. If the file is missing, unreadable, or a key is absent, every
caller supplies its own fallback via `.get(key, default)` — nothing breaks.

Usage:
  from pharmacolib.config_loader import PROMPTS, THRESHOLDS
  system = PROMPTS.get("scholar_agent", {}).get("fallback_query_system") or _HARDCODED_DEFAULT
  low_results = THRESHOLDS.get("low_results_threshold", 2)
"""

from __future__ import annotations

from pathlib import Path

import yaml

from pharmacolib import paths

CONFIG_DIR = paths.REPO_ROOT / "pharmacolib" / "config"


def _load_yaml(path: Path) -> dict:
    if not path.is_file():
        return {}
    try:
        return yaml.safe_load(path.read_text(encoding="utf-8")) or {}
    except yaml.YAMLError:
        return {}


PROMPTS: dict = _load_yaml(CONFIG_DIR / "prompts.yaml")
THRESHOLDS: dict = _load_yaml(CONFIG_DIR / "thresholds.yaml")

# ── modality-aware prompt lookup ──────────────────────────────────────────────
#
# The pipeline answers a different QUESTION for a toxin than for a drug — harmful
# concentration, adverse effect, susceptibility — while running the identical stages. That
# difference lives almost entirely in the prompts and the PubMed topics, so those are the
# seam: same code, swapped wording.
#
# The in-code text stays the authoritative default. Moving the prompt BODIES into YAML would
# mean transcribing ~23 multi-line strings, several carrying .format() placeholders, where a
# silent transcription error changes model behaviour without failing anything. So YAML holds
# OVERRIDES only, and a missing key means "use the code".
#
# Lookup order, first hit wins:
#     prompts.yaml -> [domain][modality][key]     e.g. pk -> toxin -> screen_system
#     prompts.yaml -> [domain][key]               modality-independent override
#     the default passed by the caller            today's hardcoded text
#
# Modality is read from the environment at import time because these are module-level
# constants, and a tg-* run exports PHARMACOLIB_TOXIN_MODE before the process starts
# (scripts/runs/dg/run-group.sh).

DRUG, TOXIN = "drug", "toxin"


def modality() -> str:
    """'toxin' during a tg-* run, else 'drug'. Same env flag paths.toxin_mode() reads."""
    from pharmacolib import paths
    return TOXIN if paths.toxin_mode() else DRUG


def prompt(domain: str, key: str, default):
    """A prompt/topic for *domain* ('pk','pd','pgx','pubmed'), overridable per modality."""
    block = PROMPTS.get(domain) or {}
    if not isinstance(block, dict):
        return default
    per_modality = block.get(modality())
    if isinstance(per_modality, dict) and per_modality.get(key) is not None:
        return per_modality[key]
    v = block.get(key)
    return default if v is None or isinstance(v, dict) else v
