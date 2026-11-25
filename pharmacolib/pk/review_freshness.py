"""Is a popPK review still about the record it judged?

A review (``_reviewv2.yaml``) judges one interpret record together with the scholar's
validate verdict on it. Until 2026-11-05 a review counted as *stale* when its ``reviewed_at``
predated the paper's screen (``screened_at``) or relevance score (``scored_at``). That rule
compares times, not content. A scholar run that re-screened a paper and derived the SAME record
marked the review stale anyway, and a quarter of the corpus' popPK records (1,649 of 6,481)
read "stale" after the October and November scholar passes. Some were reviewed while the
scholar was still running on the same drug (ddd, 2026-11-03).

The reviewer now stores ``input_hash``, a fingerprint of exactly what it judged. The review is
stale only when the current interpret record or validate verdict hashes differently. A review
written before the hash existed keeps the time rule. The reviewer and the docs page share this
module, so both reach the same answer.
"""
from __future__ import annotations

import hashlib
import json
from datetime import datetime, timezone


def _strip_times(o):
    """Drop timestamp keys (``*_at``) anywhere in *o*: a re-run that stamps a new time on the
    same content is the same input."""
    if isinstance(o, dict):
        return {k: _strip_times(v) for k, v in o.items() if not str(k).endswith("_at")}
    if isinstance(o, list):
        return [_strip_times(v) for v in o]
    return o


def input_hash(interpret_record: dict | None, scholar_validation: dict | None) -> str:
    """Fingerprint of a review's inputs: the interpret record and the scholar's validate verdict
    (``scholar_validation``). Key order and timestamps do not count."""
    payload = {"interpret": _strip_times(interpret_record or {}),
               "validate": _strip_times(scholar_validation or {})}
    blob = json.dumps(payload, sort_keys=True, ensure_ascii=False, default=str)
    return hashlib.sha256(blob.encode("utf-8")).hexdigest()[:16]


def parse_ts(v):
    """ISO-8601 string → aware datetime, else None."""
    if not v:
        return None
    try:
        dt = datetime.fromisoformat(str(v).replace("Z", "+00:00"))
        return dt if dt.tzinfo else dt.replace(tzinfo=timezone.utc)
    except Exception:
        return None


def upstream_time(screen: dict | None, relevance: dict | None, paper: str):
    """Newest pre-review artifact time of *paper*: its screen or its relevance score."""
    times = [parse_ts(((screen or {}).get(paper) or {}).get("screened_at")),
             parse_ts(((relevance or {}).get(paper) or {}).get("scored_at"))]
    times = [t for t in times if t is not None]
    return max(times) if times else None


def is_stale(review: dict | None, current_hash: str, upstream) -> bool:
    """True when *review* (the inner ``review`` mapping) no longer matches its inputs.

    With ``input_hash``: stale iff it differs from *current_hash*. Without (written before
    2026-11-05): stale iff reviewed before *upstream* (the old time rule). No review: False,
    since there is nothing to be stale."""
    if not review:
        return False
    h = review.get("input_hash")
    if h:
        return h != current_hash
    reviewed_at = parse_ts(review.get("reviewed_at"))
    return bool(reviewed_at and upstream and reviewed_at < upstream)
