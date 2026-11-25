"""status_vocab.py — the one public vocabulary for a record's status (STATUS.md).

The pipeline writes many internal statuses (validate's `extracted`, the reviewer's
`curated_candidate` / `accepted_with_caveats` / `model_quarantined`, PGx `evidence_only` …).
A reader, the Query database and the paper see seven terms only, defined once here:

    reproduces      Reproduces paper
    caveats         Reproduces with caveats
    simulated       Simulated
    needs_review    Needs review
    not_simulated   Not simulated
    rejected        Rejected
    curated         Curated (human-checked)

`term(status)` maps an internal status to its term key; `label()` gives the words. A status
this table does not know maps to None, and callers show it as it is rather than guess.
"""
from __future__ import annotations

# key → (label, badge css class, definition)
TERMS: dict[str, tuple[str, str, str]] = {
    "reproduces": ("Reproduces paper", "pk-badge--green",
                   "The model built from the extracted parameters reproduces the paper's "
                   "reported reference values; not human-verified."),
    "caveats": ("Reproduces with caveats", "pk-badge--green",
                "Reproduces the paper's reference values, but an advisory check is open "
                "(for example, covariate scenarios not evaluated)."),
    "simulated": ("Simulated", "pk-badge--blue",
                  "The model is built and runs, and no check contradicts it, but no value the "
                  "paper reported was compared with its simulation (none reported, or none "
                  "extracted). Not a verdict."),
    "needs_review": ("Needs review", "pk-badge--orange",
                     "Incomplete, inconsistent or implausible extraction, or a failed "
                     "replication; the values are unverified."),
    "not_simulated": ("Not simulated", "pk-badge--neutral",
                      "Extracted and checked against closed-form rules, but no simulation has "
                      "compared it with the paper yet. Not a verdict."),
    "rejected": ("Rejected", "pk-badge--red",
                 "Not accepted; the values are shown for inspection only."),
    "curated": ("Curated (human-checked)", "pk-badge--green",
                "Authored or checked by a person against the paper."),
}

# internal status → term key
STATUS_TERM: dict[str, str] = {
    "curated": "curated",
    "curated_candidate": "reproduces",
    "accepted_with_caveats": "caveats",
    "simulated": "simulated",
    "needs_review": "needs_review",
    "route_to_review": "needs_review",
    "model_quarantined": "needs_review",
    "extracted": "not_simulated",
    "engineer_replication": "not_simulated",
    "not_simulated": "not_simulated",
    "not_modelled": "not_simulated",
    "rejected": "rejected",
}

ORDER = ("curated", "reproduces", "caveats", "simulated", "not_simulated", "needs_review",
         "rejected")


def term(status) -> str | None:
    return STATUS_TERM.get(str(status or ""))


def label(status) -> str:
    """The public words for an internal status; an unknown status as it is."""
    t = term(status)
    return TERMS[t][0] if t else str(status or "")


def css(status) -> str:
    t = term(status)
    return TERMS[t][1] if t else "pk-badge--neutral"


def definition(key: str) -> str:
    return TERMS[key][2]


