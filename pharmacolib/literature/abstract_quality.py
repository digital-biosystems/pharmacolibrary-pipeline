"""literature/abstract_quality.py — is a PubMed record's abstract a real abstract?

The title/abstract triage (pk.screen.triage_abstracts) may keep a paper from being
downloaded (literature.triage_gate), so its score must rest on a real summary of the paper.
Across the curated panels 227 of 6,728 listed papers (3.4 %) had no abstract and a dozen had a
one-line notice instead: "[This corrects the article DOI: …]". ibuprofen's Garg_1994 has no
abstract, was triaged from its title alone (1 of 10), and its full text scores 9 and holds a PD
record. Such a paper is never skipped: it is downloaded and its full-text screen decides.

Pure string checks, no I/O.
"""
from __future__ import annotations

import re

MIN_CHARS = 400
MIN_WORDS = 60

# Notices PubMed stores in the abstract field of a record that is not itself a paper's summary.
_NOTICE = re.compile(
    r"^\W*(this (corrects|retracts) the article|erratum|corrigendum|correction to|"
    r"retraction( note| notice)?\b|retracted:|expression of concern|"
    r"no abstract( available)?|abstract (not|un)available|"
    r"(comment|reply|response|letter) (on|to)\b)", re.I)
# A meeting record: the "abstract" is a congress or abstract-book header.
_MEETING = re.compile(
    r"^\W*(abstracts? (from|of|presented)|proceedings of|poster (session|abstracts?)|"
    r"(annual|international) (meeting|congress|symposium))\b", re.I)


def _norm(s) -> str:
    return " ".join(str(s or "").split())


def is_real_abstract(article: dict) -> tuple[bool, str]:
    """(True, "") when *article*'s abstract is a real summary, else (False, why)."""
    abstract = _norm(article.get("abstract"))
    if not abstract:
        return False, "no abstract"
    if _NOTICE.search(abstract):
        return False, "a notice (correction, retraction, comment), not an abstract"
    if _MEETING.search(abstract):
        return False, "a meeting header, not an abstract"
    title = _norm(article.get("title")).rstrip(".").lower()
    if title and abstract.rstrip(".").lower() == title:
        return False, "the abstract repeats the title"
    if len(abstract) < MIN_CHARS or len(abstract.split()) < MIN_WORDS:
        return False, f"too short ({len(abstract)} chars, {len(abstract.split())} words)"
    return True, ""
