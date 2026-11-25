#!/usr/bin/env python3
"""
literature/clinpgx_recommendations.py — parse ClinPGx/PharmGKB guideline dose recommendations
into phenotype -> dose-fraction pairs.

Sibling of clinpgx_citations.py: that module harvests the guideline's CITED PRIMARY PAPERS
(relatedChemicals + literature -> pubmed_results.yaml). This module reads the guideline's OWN
dose recommendation instead — a machine-readable, authoritative phenotype->dose statement (e.g.
CYP2D6 PM -> "avoid / 50% reduction") that exists even when the primary papers never yield a
per-genotype table (the #16 transcribe-binding failure).

`guideline.dosingInformation` / `guideline.recommendation` are PRESENCE BOOLEANS, not structured
content (verified against real amitriptyline/azathioprine guideline JSON) — the actual
phenotype/dose-fraction data lives in `guideline.textMarkdown.html`, an HTML blob containing one
or more <table> elements. This module HTML-parses those tables; column layout varies across
guidelines (CPIC vs DPWG, drug to drug), so parsing is row-wise and content-driven (first cell =
phenotype label, then scan the whole row for dose-fraction / avoid language) rather than
position-based.

Usage:
  from pharmacolib.literature.clinpgx_recommendations import (
      collect_clinpgx_recommendations)
  collect_clinpgx_recommendations("amitriptyline", drug_dir)
"""

from __future__ import annotations

import glob
import json
import re
from pathlib import Path

from pharmacolib.literature.clinpgx_citations import (
    GUIDELINE_DIR, _drug_name_set, _ids, _norm,
)

# A row is phenotype-relevant if its first cell names a gene/phenotype class, not some other
# guideline-table row (e.g. a footnote or a references row).
#
# Recognised forms (2026-09-30 audit: 46 of 152 guidelines with a recommendation yielded NO row
# with the metabolizer-only pattern): metabolizer classes, transporter FUNCTION classes
# (SLCO1B1 "Decreased function", "Low function"), risk / carrier status (HLA-B "positive",
# "high risk of hypersensitivity"), G6PD "deficient", RYR1 "susceptible", activity scores
# (DPYD), star diplotypes, and genotype notations (VKORC1 "GG", "-1639 AG", "rs9923231 AA",
# SLCO1B1 "521 TC", DPYD "c.1236GG", UGT1A1 TA repeats "6/7").
_PHENOTYPE_ROW_RE = re.compile(
    r"\bPM\b|\bIM\b|\bEM\b|\bUM\b|\bNM\b|\bRM\b|metaboli[sz]er|expresser|"
    r"\*\d+\s*/\s*\*\d+|\bgenotype\b|\bphenotype\b|"
    r"\bfunction\b|\bpositive\b|\bnegative\b|\bcarrier|\bdeficien|\bsusceptib|"
    r"\brisk of\b|activity score|\bAS\s*\d|HLA-[A-Z0-9]+\*|\*\d{2,}|\brs\d+|-\d+\s*[ACGT]{2}\b|"
    r"\b\d{2,4}\s*[ACGT]{2}\b|\bc\.\d+|^[ACGT]{2}$|^\d/\d$|homozygous|heterozygous|wild[- ]type",
    re.IGNORECASE)
# a table's header row, whose first cell names the column rather than a phenotype
_HEADER_CELL_RE = re.compile(r"^(?:allele/genotype/phenotype|phenotype|genotype|"
                             r"[a-z0-9-]+ genotype|dose adjustment|initial dose|likely phenotype)"
                             r"(?:\s*[a-z]?)$", re.IGNORECASE)

# 'an alternative statin', 'Choose an alternative', 'alternative P2Y12 inhibitor' — any
# alternative except an alternative DOSE / regimen, which is an adjustment, not a switch
_AVOID_RE = re.compile(r"\bavoid\b|\balternative\b(?!\s+(?:dos\w*|regimen|schedule|"
                       r"formulation|route))|do not use|contraindicat\w*", re.IGNORECASE)
# "recommend 60% of the standard dose" — the fraction IS the resulting dose directly.
_DOSE_FRACTION_RE = re.compile(
    r"(\d{1,3}(?:\.\d+)?)\s*%\s*of\s+(?:the\s+)?(?:recommended\s+|standard\s+)?"
    r"(?:starting\s+)?dose", re.IGNORECASE)
# "consider 25% reduction of recommended starting dose" — the fraction is what's REMOVED.
_DOSE_REDUCTION_RE = re.compile(r"(\d{1,3}(?:\.\d+)?)\s*%\s*(?:reduction|decrease)\b",
                                re.IGNORECASE)
_QUALITATIVE_REDUCE_RE = re.compile(r"\breduc\w*|\blower\w* the dose|\bdecrease\w* the dose",
                                    re.IGNORECASE)


def _dose_fraction(row_text: str) -> tuple[float | None, bool, bool]:
    """(dose_fraction, magnitude_assumed, is_avoid) parsed from one recommendation row's text.
    dose_fraction is CL_variant/CL_ref-equivalent (1.0 = no change); None when nothing
    quantifiable/actionable was found. magnitude_assumed=True marks the guardrail-#5.4 case: a
    qualitative 'reduce dose' statement with no percentage, given a generic 0.5 with wide
    uncertainty rather than fabricating precision the guideline didn't state."""
    if _AVOID_RE.search(row_text):
        return None, False, True
    m = _DOSE_FRACTION_RE.search(row_text)
    if m:
        return round(float(m.group(1)) / 100.0, 4), False, False
    m = _DOSE_REDUCTION_RE.search(row_text)
    if m:
        return round(1.0 - float(m.group(1)) / 100.0, 4), False, False
    if _QUALITATIVE_REDUCE_RE.search(row_text):
        return 0.5, True, False
    return None, False, False


def _parse_recommendation_rows(html: str) -> list[dict]:
    """[{'phenotype_label','row_text'}] for every phenotype-relevant <tr> in *html*'s
    <table>(s). Best-effort: returns [] if bs4 isn't installed or nothing is parseable —
    callers must treat an empty result as 'no recommendation recovered', not an error."""
    if not html:
        return []
    try:
        from bs4 import BeautifulSoup
    except ImportError:
        return []
    soup = BeautifulSoup(html, "html.parser")
    rows = []
    for table in soup.find_all("table"):
        for tr in table.find_all("tr"):
            cells = [c.get_text(" ", strip=True) for c in tr.find_all(["td", "th"])]
            if len(cells) < 2:
                continue
            phenotype_label = cells[0]
            if tr.find("th") and not tr.find("td"):
                continue                                  # a header row
            if _HEADER_CELL_RE.match(phenotype_label.strip()):
                continue
            if not _PHENOTYPE_ROW_RE.search(phenotype_label):
                continue
            rows.append({"phenotype_label": phenotype_label, "row_text": " | ".join(cells)})
    return rows


def collect_clinpgx_recommendations(drug: str, drug_dir: Path, *,
                                    keep_all: bool = False) -> list[dict]:
    """Every ClinPGx guideline phenotype->dose-fraction recommendation for *drug*. Pre-filtered
    on dosingInformation/recommendation being truthy, then HTML-parsed. Each item:
    {guideline_id, source, genes, phenotype_label, recommendation_text, dose_fraction,
    magnitude_assumed, is_avoid, pmids} — the caller (scholarpgx's guideline-estimate tier)
    applies the mechanism gate and never-'extracted' guardrails; this module only parses.

    *keep_all*: every phenotype row, not only the ones with a dose fraction or an avoid — the
    /sites page shows the guideline's row for ANY phenotype ("prescribe ≤20 mg/day", "prescribe
    the desired starting dose"); a guideline with no table at all yields one row per gene with
    phenotype_label '' and its summary as the text."""
    names = _drug_name_set(drug_dir, drug)
    out: list[dict] = []
    for fp in sorted(glob.glob(str(GUIDELINE_DIR / "*.json"))):
        try:
            d = json.load(open(fp, encoding="utf-8"))
        except (json.JSONDecodeError, OSError):
            continue
        g = d.get("guideline") or {}
        chem = {_norm(c.get("name")) for c in (g.get("relatedChemicals") or [])}
        if not (names & chem):
            continue
        if not (g.get("dosingInformation") or g.get("recommendation")):
            continue
        genes = [c.get("symbol") for c in (g.get("relatedGenes") or []) if c.get("symbol")]
        if not genes:
            continue
        source = str(g.get("source") or "").strip()
        html = ((g.get("textMarkdown") or {}).get("html")) or ""
        pmids = sorted({pmid for lit in (g.get("literature") or [])
                        for pmid, _doi in [_ids(lit)] if pmid})
        rows = _parse_recommendation_rows(html)
        if keep_all and not rows:
            summ = re.sub(r"<[^>]+>", " ", str((g.get("summaryMarkdown") or {}).get("html") or ""))
            summ = re.sub(r"\s+", " ", summ).strip()
            if summ:
                rows = [{"phenotype_label": "", "row_text": summ}]
        for row in rows:
            frac, assumed, avoid = _dose_fraction(row["row_text"])
            if frac is None and not avoid and not keep_all:
                continue
            out.append({
                "guideline_id": g.get("id"), "source": source, "genes": genes,
                "phenotype_label": row["phenotype_label"],
                "recommendation_text": row["row_text"],
                "dose_fraction": frac, "magnitude_assumed": assumed, "is_avoid": avoid,
                "pmids": pmids,
            })
    return out
