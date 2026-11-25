#!/usr/bin/env python3
"""
pk/screen.py — cheap popPK-relevance pre-screen for a drug's papers.

Before the expensive full extraction (figures/tables/charts + per-paper PK extraction +
judge), score each paper's FULL TEXT for the probability that population-PK /
compartmental parameters for the target drug can be extracted from it. Papers that score
below a threshold (reviews, wrong-drug/comparator mentions, in-vitro-only, qualitative)
are skipped — saving the vision + extraction + judge cost that was previously wasted on
them (e.g. ibuprofen's celecoxib/antiplatelet reviews).

Text-only + one short LLM call per paper. Results are cached in
papers/_pk_relevance.yaml {stem: {score, verdict, reason, relevant, scored_at}} so a
re-run is free. The text extraction also pre-warms extracted/{stem}_extracted.txt for
the subsequent full-extraction step.

Usage (Python):
  from pharmacolib.pk.screen import screen_papers, relevant_stems
  res = screen_papers("ibuprofen", backend="ollama")
  keep = relevant_stems(res, threshold=5)

CLI:
  python -m pharmacolib.pk.screen ibuprofen --backend ollama [--threshold 5]
"""

from __future__ import annotations

from pharmacolib.llm_defaults import ollama_host

from pharmacolib.llm_defaults import DEFAULT_BACKEND
import argparse
import re
import os
from datetime import datetime, timezone
from pathlib import Path

import yaml

from pharmacolib import issues, paths
from pharmacolib.pk.agent import (
    DEFAULT_MODELS, GROBID_DEFAULT_URL, MAX_PAPER_CHARS, make_backend, papers_dir, slugify,
)
from pharmacolib.pk.extract_full import (
    gather_text, gather_tables, gather_param_lines, ocr_sparse_pdf_pages,
)
from pharmacolib.config_loader import prompt
from pharmacolib.pk.refine import group_papers, metadata_abstract, scored_before_pdf

RELEVANCE_FILE = "_pk_relevance.yaml"
DEFAULT_THRESHOLD = 5
_MAX_CHARS = min(MAX_PAPER_CHARS, 24000)
# Sub-budgets for the evidence shown to the screen (high-value structured blocks first).
_SI_BUDGET = 8000
_TABLE_BUDGET = 9000
# Below this much evidence there is nothing for the model to judge. A week of dg-* logs put
# the top "irrelevant" reasons as "only the paper title", "only software metadata and a
# version string", "only a conference header", "no text" — a PDF whose extraction yielded
# a few hundred characters, scored by a 24k-context LLM call each time (screen was 37% of
# all input tokens). Such a paper is filed as no_text without a call; the reason names the
# gate so a reader can tell it from a model verdict. PK_SCREEN_MIN_CHARS overrides.
_MIN_EVIDENCE_CHARS = int(os.environ.get("PK_SCREEN_MIN_CHARS", "400") or 400)
_EVIDENCE_HEADERS = ("=== NUMERIC PARAMETER LINES ===", "=== TABLES ===",
                     "=== SUPPLEMENTARY MATERIAL (text) ===", "=== FULL TEXT ===",
                     "=== OCR RECOVERED TEXT ===")


def _too_thin(evidence: str) -> str | None:
    """Why this evidence is not worth a model call, or None if it is."""
    body = evidence
    for h in _EVIDENCE_HEADERS:
        body = body.replace(h, "")
    body = body.strip()
    if len(body) < _MIN_EVIDENCE_CHARS:
        return f"only {len(body)} chars of text extracted (< {_MIN_EVIDENCE_CHARS})"
    # A numeric table or parameter block is legitimately digit-heavy — the garble test is
    # for prose-only evidence, where a pdfplumber fallback on a scanned PDF yields noise.
    structured = any(h in evidence for h in (*_EVIDENCE_HEADERS[:3], _EVIDENCE_HEADERS[4]))
    letters = sum(ch.isalpha() for ch in body)
    if not structured and letters < 0.4 * len(body):
        return "extracted text is mostly non-alphabetic (garbled or binary)"
    return None

# A paper whose evidence names no kinetic, dynamic or genetic quantity at all — exposure and
# outcome studies of a toxin ("fish tissue levels after the spill", "cohort incidence") — cannot
# give the extractor a parameter, so the screen call is spent for nothing. The vocabulary is the
# union of the three domains' words and deliberately wide: on 10,711 scored toxin abstracts
# (2026-11-20) it passed 853 of 854 papers the screen kept and stopped 739 of 9,857 it
# rejected (7.5 % of the model calls saved, 0.1 % of the relevant papers lost). Full texts
# nearly always pass; the saving is on abstract-only evidence. On for toxins; elsewhere only
# with PK_SCREEN_VOCAB_GATE=1 (not measured on drugs). PK_SCREEN_VOCAB_GATE=0 turns it off.
_QUANTITY_TERMS = re.compile(
    r"half[- ]?li(?:fe|ves)|t\s?(?:1/2|½)|\bclearance\b|\bCL\b|\bAUC|\bC\s?max\b|\bt\s?max\b"
    r"|volume of distribution|\bVd\b|\bV(?:ss|d|c)\b|bioavailab|absorption rate|elimination"
    r"|excretion|pharmaco?kinetic|toxico?kinetic|\bPBPK\b|\bPBTK\b|compartment|\bk[ae]\b"
    r"|rate constant|(?:plasma|blood|serum) (?:level|concentration)"
    r"|\b(?:EC|IC|ED|LD|LC|TD)\s?50\b|\bEmax\b|\bNOAEL\b|\bLOAEL\b|\bBMDL?\b"
    r"|(?:dose|concentration|exposure)[- ]response|genotyp|\ballel|polymorphi|\bSNP\b|\bCYP\w+"
    r"|\bUGT\w*|\bNAT[12]\b|\bGST\w+|pharmacogen|toxicogen|toxicodynam|\bMTD\b|\bRfD\b|\bADI\b"
    r"|margin of safety|steady[- ]state|body burden|biological half|metabolite|distribution|uptake"
    r"|transfer|retention|deposition|accumulat|transport|kinetic|dosimetr|partition|solubility"
    r"|binding|permeab|release|biotransform|disposition|tissue level|residue", re.I)


def _vocab_gate_on() -> bool:
    v = os.environ.get("PK_SCREEN_VOCAB_GATE", "").strip().lower()
    if v:
        return v not in ("0", "false", "no", "off")
    from pharmacolib import paths
    return paths.toxin_mode()


def _no_quantity_terms(evidence: str) -> str | None:
    """Why this evidence names no quantity an extractor could read (no model call), or None."""
    if not _vocab_gate_on() or _QUANTITY_TERMS.search(evidence or ""):
        return None
    return "no kinetic, dynamic or genetic term in the evidence (exposure/outcome study)"


# Two-tier evidence-based screen. The model sees the SAME evidence the downstream
# extractor uses (numeric param lines, tables, supplementary material, full text) and
# gives BOTH: relevance (is this the right kind of paper) and extractability (are the
# numeric parameter values actually present & readable in this evidence right now).
_SCREEN_SYSTEM = """\
You screen a scientific paper for extraction of POPULATION-PHARMACOKINETIC parameters \
for the drug {drug}.

You are given the paper's EXTRACTED EVIDENCE — the SAME material a downstream extractor \
will use: numeric parameter lines, tables, supplementary material, and full text.

Give TWO independent integer scores 0-10:
relevance  = is this a pharmacokinetic study that reports QUANTITATIVE disposition \
parameters (clearance CL, volume V, intercompartmental clearance Q, absorption rate ka, \
half-life with a volume, or a compartmental/population-PK model) for {drug} as the \
SUBJECT drug (human OR animal)? A model of {drug}'s OWN METABOLITE after {drug} is dosed \
(oxypurinol after allopurinol, an active metabolite when the parent is not measurable) IS \
{drug}'s pharmacokinetics — score it as relevant as a model of {drug} itself. LOW if: review \
without original values; {drug} is only a comparator/probe/co-administered/diagnostic agent; \
in-vitro/mechanistic only; a DIFFERENT drug.
extractability = are the actual NUMERIC parameter VALUES for {drug} (or its metabolite) PRESENT and readable \
IN THE EVIDENCE ABOVE right now? LOW if the numbers are only referred to as being in \
supplementary material / a figure that is NOT included here, or no numeric values appear.

Also say in which SPECIES the data were measured (read it from the title, abstract and \
methods — veterinary and preclinical studies are common: "in cats", "Sprague-Dawley rats"):
species = human | rat | mouse | dog | cat | horse | cattle | sheep | goat | pig | rabbit | \
monkey | bird | fish | other animal (name it) | in vitro | human + animal | unknown
p_nonhuman = your probability 0.0-1.0 that the data are NOT from human subjects

Respond with EXACTLY six lines, nothing else:
relevance: <integer 0-10>
extractability: <integer 0-10>
verdict: <relevant|irrelevant>
reason: <one short sentence; note if the values appear to live in supplementary \
material or figures not provided>
species: <one of the species above>
p_nonhuman: <0.0-1.0>
"""
# Overridable per modality, like every other prompt in the pipeline. This one was a plain
# string for far longer than the rest, so PHARMACOLIB_TOXIN_MODE could not reach it: a tg-* run
# screened toxicokinetic papers with the question above, which demands "half-life WITH a volume"
# and scores "mechanistic" low — a PBPK paper answers no to both honestly. It is the gate that
# cut 1267-TCDD from 139 popPK papers to 9, and the toxin override widens the vocabulary without
# touching the six-line answer schema _parse_response and _parse_species read.
_SCREEN_SYSTEM = prompt("pk", "relevance_system", _SCREEN_SYSTEM)


def _parse_species(text: str) -> dict:
    """The species / p_nonhuman lines of a relevance answer (absent from a pre-2026-09-30
    cache and from a model that ignored them — then {})."""
    out: dict = {}
    for line in (text or "").splitlines():
        low = line.strip().lower()
        if low.startswith("species:"):
            v = line.split(":", 1)[1].strip()
            if v and v.lower() != "unknown":
                out["species"] = v
        elif low.startswith("p_nonhuman:"):
            try:
                out["p_nonhuman"] = max(0.0, min(1.0, float(line.split(":", 1)[1].strip())))
            except ValueError:
                pass
    return out


def _parse_response(text: str) -> tuple[int, int, str, str]:
    relevance, extractability, verdict, reason = 0, 0, "irrelevant", ""
    have_extr = False
    for line in (text or "").splitlines():
        low = line.strip().lower()
        if low.startswith("relevance:") or low.startswith("score:"):
            m = "".join(ch for ch in line.split(":", 1)[1] if ch.isdigit())
            relevance = max(0, min(10, int(m))) if m else 0
        elif low.startswith("extractability:") or low.startswith("extractable:"):
            m = "".join(ch for ch in line.split(":", 1)[1] if ch.isdigit())
            extractability = max(0, min(10, int(m))) if m else 0
            have_extr = True
        elif low.startswith("verdict:"):
            verdict = "relevant" if "relevant" in low and "irrelevant" not in low.split(":", 1)[1] else "irrelevant"
        elif low.startswith("reason:"):
            reason = line.split(":", 1)[1].strip()
    if not have_extr:                       # single-score model → assume params present
        extractability = relevance
    return relevance, extractability, verdict, reason


def _screen_evidence(drug_dir, paper, pdf_backend: str, grobid_url: str) -> str:
    """Assemble the evidence string the screen scores — the extractor's own evidence
    (numeric param lines, tables, supplementary material, prose), MINUS the expensive
    vision/chart step. High-value structured blocks first so they survive truncation."""
    text, _ = gather_text(drug_dir, paper.stem, paper.path, pdf_backend, grobid_url)
    tables_md, _ = gather_tables(drug_dir, paper.stem)
    param_lines, _ = gather_param_lines(drug_dir, paper.stem, paper.path)
    si_text = ""
    for d in (drug_dir / "papers", drug_dir / "extracted"):
        sp = d / f"{paper.stem}_supplement.txt"
        if sp.is_file():
            si_text = sp.read_text(encoding="utf-8", errors="replace").strip()
            break

    blocks: list[str] = []
    if param_lines:
        blocks.append("=== NUMERIC PARAMETER LINES ===\n" + "\n".join(param_lines))
    if tables_md:
        blocks.append("=== TABLES ===\n" + "\n\n".join(tables_md)[:_TABLE_BUDGET])
    if si_text:
        blocks.append("=== SUPPLEMENTARY MATERIAL (text) ===\n" + si_text[:_SI_BUDGET])
    head = "\n\n".join(blocks)
    prose = (text or "").strip()
    if prose:
        budget = max(_MAX_CHARS - len(head) - 200, 2000)
        blocks.append("=== FULL TEXT ===\n" + prose[:budget])
    evidence = "\n\n".join(blocks).strip()
    # Do not OCR every PDF. Only try sparse-page OCR after ordinary TEI/pdfplumber text,
    # cached parameter lines/tables, and supplementary text still fail the screen's evidence
    # floor. Recovered pages are cached by extract_full.gather_text for the later extractor.
    if not paper.is_metadata and _too_thin(evidence):
        ocr_text, provenance = ocr_sparse_pdf_pages(drug_dir, paper.stem, paper.path)
        if ocr_text and ocr_text not in evidence:
            blocks.append("=== OCR RECOVERED TEXT ===\n" + ocr_text[:_MAX_CHARS])
            evidence = "\n\n".join(blocks).strip()
            print(f"[screen] {paper.stem}: added selective OCR text ({provenance})",
                  flush=True)
    return evidence


def screen_papers(
    drug: str, *,
    backend: str = DEFAULT_BACKEND,
    model: str | None = None,
    ollama_url: str = ollama_host(),
    grobid_url: str = GROBID_DEFAULT_URL,
    pdf_backend: str = "grobid",
    threshold: int = DEFAULT_THRESHOLD,
    force: bool = False,
    only_stems: set[str] | None = None,
) -> dict:
    """Score papers' popPK relevance. Returns {stem: {...}} and caches it to
    papers/_pk_relevance.yaml. Cached entries are reused unless *force*.
    *only_stems*, when given, scores just those paper stems (e.g. only the
    population_pk-query papers)."""
    drug_dir = paths.find_drug_dir(slugify(drug))
    pdir = papers_dir(drug)
    cache_path = pdir / RELEVANCE_FILE
    results: dict = {}
    if cache_path.is_file():
        try:
            results = yaml.safe_load(cache_path.read_text(encoding="utf-8")) or {}
        except yaml.YAMLError:
            results = {}

    def _persist() -> None:
        pdir.mkdir(parents=True, exist_ok=True)
        cache_path.write_text(yaml.safe_dump(results, allow_unicode=True, sort_keys=True,
                                             default_flow_style=False), encoding="utf-8")

    backend_obj = None
    # This is the FIRST popPK gate: a paper that does not pass here is never screened,
    # located or transcribed. include_metadata_only puts papers with no full text into scope —
    # judging relevance is exactly what an abstract is for, and without it the majority of a
    # drug's retrieved papers were never scored at all (diflunisal: 9 of 54).
    papers = group_papers(pdir, include_metadata_only=True)
    for paper in papers:
        if only_stems is not None and paper.stem not in only_stems:
            continue
        if paper.stem in results and not force:
            if not scored_before_pdf(results[paper.stem], paper):
                continue                      # already scored — reuse the cached value
            print(f"[screen] {paper.stem}: scored before its PDF was on disk — "
                  "re-scoring from the PDF", flush=True)
        if paper.is_metadata:
            evidence, abstract_only = metadata_abstract(pdir, paper.stem), True
        else:
            # Gathering evidence touches files on disk; the LLM call below has always been
            # wrapped, but this was not, so a single missing or corrupt paper took the whole
            # drug down with it (tolvaptan lost all 19 popPK papers to one dangling PDF link).
            try:
                evidence = _screen_evidence(drug_dir, paper, pdf_backend, grobid_url)
            except Exception as e:
                print(f"[screen] WARNING: {paper.stem}: evidence unreadable ({e}); "
                      "falling back to its abstract")
                evidence = ""
            abstract_only = False
            if not evidence:                  # a PDF that yielded no usable text
                evidence = metadata_abstract(pdir, paper.stem)
                abstract_only = bool(evidence)
        thin = None if not evidence else _too_thin(evidence)
        if not evidence or thin:
            results[paper.stem] = {"score": 0, "relevance": 0, "extractability": 0,
                                   "verdict": "irrelevant",
                                   "reason": ("no extractable full text and no abstract" if not evidence
                                              else f"no_text gate: {thin}"),
                                   "relevant": False, "gate": "no_text",
                                   "scored_at": datetime.now(timezone.utc).isoformat()}
            _persist()
            issues.note("screen_no_text")
            print(f"[screen] {paper.stem}: no_text — {results[paper.stem]['reason']} "
                  "(no model call)", flush=True)
            continue
        no_quantity = _no_quantity_terms(evidence)
        if no_quantity:
            results[paper.stem] = {"score": 0, "relevance": 0, "extractability": 0,
                                   "verdict": "irrelevant",
                                   "reason": f"no_quantity gate: {no_quantity}",
                                   "relevant": False, "gate": "no_quantity",
                                   "scored_at": datetime.now(timezone.utc).isoformat(),
                                   **({"text_source": "abstract-only"} if abstract_only else {})}
            _persist()
            issues.note("screen_no_quantity")
            print(f"[screen] {paper.stem}: no_quantity — {no_quantity} (no model call)", flush=True)
            continue
        if len(evidence) > _MAX_CHARS:
            evidence = evidence[:_MAX_CHARS] + "\n\n[...truncated...]"
        if backend_obj is None:
            backend_obj = make_backend(backend, model or DEFAULT_MODELS[backend], ollama_url)
        try:
            resp = backend_obj.complete(_SCREEN_SYSTEM.format(drug=drug),
                                        f'Paper: {paper.stem}\n\n=== EVIDENCE ===\n{evidence}\n=== END ===')
        except Exception as e:
            print(f"[screen] WARNING: {paper.stem}: {e}")
            continue
        relevance, extractability, verdict, reason = _parse_response(resp)
        results[paper.stem] = {
            # `score` == relevance, kept for back-compat with readers that key on it.
            "score": relevance, "relevance": relevance, "extractability": extractability,
            "verdict": verdict, "reason": reason,
            "relevant": relevance >= threshold and extractability >= threshold,
            "scored_at": datetime.now(timezone.utc).isoformat(),
            # judged from the abstract alone, not full text — a downstream reader must be
            # able to tell this verdict apart from one reached on the whole paper
            **({"text_source": "abstract-only"} if abstract_only else {}),
            # the species the data were measured in (pk.species reads it for the docs badge)
            **_parse_species(resp),
        }
        # Persist after EVERY paper so an interrupted run keeps its progress — the next
        # run re-scores only the papers still missing from the cache.
        _persist()
        print(f"[screen] {paper.stem}: relevance={relevance} extractability={extractability} "
              f"{verdict} — {reason}", flush=True)

    # refresh the relevant flag against the current threshold for all entries
    for r in results.values():
        if isinstance(r, dict):
            rel = int(r.get("relevance", r.get("score", 0)))
            ext = int(r.get("extractability", rel))     # legacy entries: assume present
            r["relevant"] = rel >= threshold and ext >= threshold
    _persist()
    scoped = (results.items() if only_stems is None
              else ((stem, results[stem]) for stem in only_stems if stem in results))
    scoped_results = [r for _, r in scoped if isinstance(r, dict)]
    n_rel = sum(1 for r in scoped_results if r.get("relevant"))
    n_gate = sum(1 for r in scoped_results if r.get("gate") in ("no_text", "no_quantity"))
    print(f"{datetime.now().strftime('[%Y-%m-%d %H:%M:%S]')} [screen] {drug}: "
          f"{n_rel}/{len(scoped_results)} paper(s) popPK-extractable (threshold {threshold})"
          + (f", {n_gate} filed by a gate (no_text / no_quantity) without a model call" if n_gate else ""),
          flush=True)
    return results


# ── title/abstract triage (literature.paging, literature.triage_gate) ─────────
# A cheap score from the PubMed title + abstract alone, for papers not downloaded or screened
# yet: one short call scores all three domains. Two readers:
#   * literature.paging counts the popPK score to decide whether another PubMed page is
#     worth fetching;
#   * literature.triage_gate skips the DOWNLOAD of a paper whose abstract is real
#     (literature.abstract_quality) and scores at or below the domain's cut-off
#     (triage_skip_max; triage_skip_max_pgx for PGx) in every domain it was listed for. A paper without a real abstract is never skipped — its full text is
#     downloaded and the full-text screen decides.
# It lives in its own file, keyed by PMID (else DOI): the full-text relevance file
# (_pk_relevance.yaml) keeps its meaning, a verdict on the paper itself.
TRIAGE_FILE = "_pk_abstract_triage.yaml"
TRIAGE_VERSION = 2          # 2: popPK, PD and PGx scores + real_abstract (1: popPK only)

_TRIAGE_SYSTEM = """\
You triage a PubMed record for a knowledge base of quantitative models of the drug {drug}. \
You see only the title and abstract. Give three independent integer scores 0-10, each how \
likely the FULL paper reports what that domain extracts, for {drug} (or its own metabolite \
after {drug} is dosed) as the SUBJECT drug, in humans or animals:

poppk = quantitative pharmacokinetic disposition parameters: clearance, volume, absorption \
rate, half-life with a volume, or a compartmental / population-PK / PBPK model.
pd    = a quantitative exposure- or dose-response relationship or PK/PD model of {drug}'s \
effect: Emax, EC50/IC50, slope, an indirect-response, turnover or disease-progression model.
pgx   = a quantitative effect of a genotype or phenotype (CYP2C9, CYP2D6, SLCO1B1, HLA …) on \
{drug}'s exposure, a PK parameter or its response.

Score LOW (0-1) when the paper clearly cannot serve that domain: a review without original \
values; {drug} only a comparator, probe, background or co-administered drug; in-vitro or \
chemistry only; efficacy or safety outcomes without a model; a different drug. Score in the \
middle when the abstract does not say whether the values are reported.

Respond with EXACTLY four lines, nothing else:
poppk: <integer 0-10>
pd: <integer 0-10>
pgx: <integer 0-10>
reason: <one short sentence>
"""


def _triage_key(article: dict) -> str:
    return (str(article.get("pmid") or "").strip()
            or str(article.get("doi") or "").strip().lower())


def _parse_triage(text: str) -> tuple[dict, str]:
    scores: dict = {}
    reason = ""
    for line in (text or "").splitlines():
        k, _, v = line.partition(":")
        k = k.strip().lower().lstrip("-* ")
        if k in ("poppk", "pd", "pgx"):
            m = "".join(ch for ch in v.split("/")[0] if ch.isdigit())
            if m:
                scores[k] = max(0, min(10, int(m)))
        elif k == "reason":
            reason = v.strip()
    return scores, reason


def triage_abstracts(drug: str, articles: list[dict], *, backend: str = DEFAULT_BACKEND,
                     model: str | None = None,
                     ollama_url: str = ollama_host(),
                     force: bool = False) -> dict:
    """Score each article's title + abstract for popPK, PD and PGx (one short LLM call each).
    Cached in papers/_pk_abstract_triage.yaml keyed by PMID (else DOI): {score (= popPK, what
    paging counts), scores: {poppk, pd, pgx}, real_abstract, abstract_issue, reason, model,
    text_hash, triage_version}. An entry is reused while title+abstract, model and version are
    unchanged. An answer missing a score is not cached (retried next run). Returns the cache."""
    import hashlib
    from pharmacolib.literature.abstract_quality import is_real_abstract
    pdir = papers_dir(drug)
    path = pdir / TRIAGE_FILE
    cache: dict = {}
    if path.is_file():
        try:
            cache = yaml.safe_load(path.read_text(encoding="utf-8")) or {}
        except yaml.YAMLError:
            cache = {}
    model = model or DEFAULT_MODELS.get(backend)
    backend_obj = None
    n_new = 0
    for a in articles or []:
        key = _triage_key(a)
        if not key:
            continue
        title = " ".join(str(a.get("title") or "").split())
        abstract = " ".join(str(a.get("abstract") or "").split())
        h = hashlib.sha256(f"{title}\n{abstract}".encode()).hexdigest()[:16]
        prev = cache.get(key)
        if (not force and isinstance(prev, dict) and prev.get("text_hash") == h
                and prev.get("model") == model
                and prev.get("triage_version") == TRIAGE_VERSION):
            continue
        real, why = is_real_abstract(a)
        entry = {"text_hash": h, "model": model, "triage_version": TRIAGE_VERSION,
                 "real_abstract": real, "scored_at": datetime.now(timezone.utc).isoformat()}
        if why:
            entry["abstract_issue"] = why
        if not title and not abstract:
            entry.update(score=0, scores={"poppk": 0, "pd": 0, "pgx": 0},
                         reason="no title or abstract", gate="no_text")
        else:
            if backend_obj is None:
                backend_obj = make_backend(backend, model, ollama_url)
            try:
                resp = backend_obj.complete(
                    _TRIAGE_SYSTEM.format(drug=drug),
                    f"Title: {title}\n\nAbstract: {abstract or '(no abstract)'}")
            except Exception as e:
                print(f"[triage] WARNING: {key}: {e}", flush=True)
                continue
            scores, reason = _parse_triage(resp)
            if set(scores) != {"poppk", "pd", "pgx"}:
                print(f"[triage] WARNING: {key}: answer without all three scores — not "
                      f"cached: {(resp or '')[:120]!r}", flush=True)
                continue
            entry.update(score=scores["poppk"], scores=scores, reason=reason)
        cache[key] = entry
        n_new += 1
        pdir.mkdir(parents=True, exist_ok=True)
        path.write_text(yaml.safe_dump(cache, allow_unicode=True, sort_keys=True,
                                       default_flow_style=False), encoding="utf-8")
    if n_new:
        print(f"[triage] {drug}: scored {n_new} title/abstract(s) with {model}", flush=True)
    return cache


def relevant_stems(results: dict, threshold: int = DEFAULT_THRESHOLD) -> set[str]:
    """Stems worth EXTRACTING: relevant kind AND numeric params reachable in the evidence
    (relevance >= threshold AND extractability >= threshold). Legacy single-score entries
    (no extractability) fall back to relevance only."""
    out = set()
    for stem, r in (results or {}).items():
        if not isinstance(r, dict):
            continue
        rel = int(r.get("relevance", r.get("score", 0)))
        ext = int(r.get("extractability", rel))         # legacy: assume present
        if rel >= threshold and ext >= threshold:
            out.add(stem)
    return out


def kind_relevant_stems(results: dict, threshold: int = DEFAULT_THRESHOLD) -> set[str]:
    """Stems that are the RIGHT KIND of paper (relevance >= threshold) regardless of
    whether the numbers are reachable — used to queue paywalled / SI-only papers for a
    later full-text/SI fetch even though they can't be extracted right now."""
    return {stem for stem, r in (results or {}).items()
            if isinstance(r, dict) and int(r.get("relevance", r.get("score", 0))) >= threshold}


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("drug")
    ap.add_argument("--backend", choices=["ollama", "local", "openai", "einfracz", "anthropic", "claudecli"],
                    default=DEFAULT_BACKEND)
    ap.add_argument("--model")
    ap.add_argument("--ollama-url",
                    default=ollama_host())
    ap.add_argument("--grobid-url", default=GROBID_DEFAULT_URL)
    ap.add_argument("--threshold", type=int, default=DEFAULT_THRESHOLD)
    ap.add_argument("--force", action="store_true", help="re-score already-scored papers")
    args = ap.parse_args()
    res = screen_papers(args.drug, backend=args.backend, model=args.model,
                        ollama_url=args.ollama_url, grobid_url=args.grobid_url,
                        threshold=args.threshold, force=args.force)
    keep = relevant_stems(res, args.threshold)
    print(f"\nRelevant: {sorted(keep)}")


if __name__ == "__main__":
    main()
