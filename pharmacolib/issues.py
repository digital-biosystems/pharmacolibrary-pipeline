"""
issues.py — process-wide counters for the things a run should confess in its summary.

A week of dg-* logs held 66 silently failed fallback searches, 40 unparseable vision
replies, 45 GROBID fallbacks and 159 proceedings volumes — every one visible only with
grep. Each site now calls `note(kind)`; scholar_agent_set prints the totals on its last
line, next to the token spend. No dependencies, so any module can import it (pk.agent
imports extract.pdf, which is why this is not in either).
"""
from __future__ import annotations

_COUNTS: dict[str, int] = {}

# Known kinds, so a summary can print zeros for the ones that matter even when unseen.
KINDS = ("screen_no_text", "screen_no_quantity", "fallback_query_cut", "fallback_query_dropped",
         "fallback_query_no_topic", "vision_parse_failed", "grobid_fallback",
         "proceedings_skipped")


def note(kind: str, n: int = 1) -> None:
    _COUNTS[kind] = _COUNTS.get(kind, 0) + n


def counts() -> dict[str, int]:
    return {k: _COUNTS.get(k, 0) for k in KINDS} | {k: v for k, v in _COUNTS.items() if k not in KINDS}


def reset() -> None:
    _COUNTS.clear()


def summary() -> str:
    c = counts()
    return "  ".join(f"{k}={v}" for k, v in c.items())
