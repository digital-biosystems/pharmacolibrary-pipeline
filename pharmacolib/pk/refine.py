#!/usr/bin/env python3
"""
pk/refine.py — Iterative population-PK extraction: one parameter set per paper/population.

Each paper is processed independently.  The script extracts ONE PK record per
distinct study population described in the paper (healthy adults, renally impaired,
paediatric, etc.).  All parameters are sourced from that single paper:

  source: literature   — value explicitly stated in the paper (DOI recorded)
  source: estimated    — value not in the paper; estimated from the drug's known
                         pharmacology and the population described in that paper

Clearance and volume_of_distribution are mandatory for any PK model: if a paper
does not state them, the agent estimates them from the population context.  All
other PK parameters (ka, Tlag, bioavailability, dose, …) are left null when absent.
Physicochemical / identity fields (molar_mass, logP, logS, ATC, DOI) are NOT
extracted here — they come from public databases / the drug manifest.

Records from different papers are NEVER merged — a healthy-adult record from
paper A and a paediatric record from paper B remain separate entries.

The loop stops when a configurable number of consecutive papers produce no PK
records (the paper contains no population-PK model).

Output files (in the drug's papers/ directory):
  _pk_refined.yaml    — all collected PK records, tagged with _source_paper
  _pk_refined_completeness.yaml — per-record completeness summary

Usage:
  python -m pharmacolib.pk.refine tamoxifen
  python -m pharmacolib.pk.refine warfarin  --backend anthropic --model claude-opus-4-8
  python -m pharmacolib.pk.refine abacavir  --backend openai    --model gpt-4.1
  python -m pharmacolib.pk.refine metformin --backend ollama --max-no-useful 3
"""

from __future__ import annotations

from pharmacolib.llm_defaults import ollama_host

from pharmacolib.llm_defaults import DEFAULT_BACKEND
import argparse
import os
from datetime import datetime
import re
import sys
from dataclasses import dataclass
from pathlib import Path
from typing import Optional

import yaml

from pharmacolib.pk.agent import (
    GROBID_DEFAULT_URL, MAX_PAPER_CHARS, Backend, DEFAULT_MODELS,
    DispositionModel, _pdf_text, grobid_available, make_backend,
    papers_dir, slugify, yaml_loads,
)


_ALIAS_CACHE: dict[str, list[str]] = {}


def _drug_aliases(drug: str) -> list[str]:
    """Return the drug's synonyms + brands (lowercased) from its manifest, for
    verifying a paper's subject drug against the target. Cached per drug; [] if the
    manifest can't be found/read."""
    key = (drug or "").strip().lower()
    if key in _ALIAS_CACHE:
        return _ALIAS_CACHE[key]
    aliases: list[str] = []
    try:
        from pharmacolib import paths as _paths
        d = _paths.find_drug_dir(slugify(drug))
        m = yaml.safe_load((d / "manifest.yaml").read_text(encoding="utf-8")) or {}
        seen = set()
        for nm in [*(m.get("synonyms") or []), *(m.get("brands") or [])]:
            nm = (nm or "").strip().lower()
            if nm and nm not in seen:
                seen.add(nm)
                aliases.append(nm)
    except Exception:
        aliases = []
    _ALIAS_CACHE[key] = aliases
    return aliases


# ── Completeness scoring ──────────────────────────────────────────────────────
# Used for reporting only — not for the stopping criterion.

_DISP_FIELDS: list[tuple[str, float]] = [
    ("clearance",               3.0),
    ("volume_of_distribution",  3.0),
    ("number_of_compartments",  1.0),
]
_MULTI_COMP_FIELDS: list[tuple[str, float]] = [
    ("peripheral_vd",                2.0),
    ("central_peripheral_clearance", 2.0),
]
_ROUTE_FIELDS: list[tuple[str, float, str]] = [
    ("bioavailability", 2.0, "all"),
    ("ka",              1.5, "oral"),
    ("Tlag",            0.5, "oral"),
    ("dose",            0.5, "all"),
]


def completeness_score(record: dict) -> tuple[float, list[str]]:
    """Return (score 0–1, gap list).

    Literature-sourced non-null fields score full weight.
    Estimated non-null fields score 30 % (partial credit).
    """
    is_lit = record.get("source") == "literature"
    n_comp = int(record.get("number_of_compartments") or 1)
    earned = total = 0.0
    gaps: list[str] = []

    for fname, w in _DISP_FIELDS:
        total += w
        val = record.get(fname)
        has_val = val is not None and val != []
        if has_val and is_lit:
            earned += w
        elif has_val:
            earned += w * 0.3
            gaps.append(f"{fname} (estimated)")
        else:
            gaps.append(f"{fname} (missing)")

    if n_comp > 1:
        for fname, w in _MULTI_COMP_FIELDS:
            total += w
            val = record.get(fname)
            has_val = bool(val) if isinstance(val, list) else val is not None
            if has_val and is_lit:
                earned += w
            elif has_val:
                earned += w * 0.3
                gaps.append(f"{fname} (estimated)")
            else:
                gaps.append(f"{fname} (missing)")

    routes = record.get("routes") or []
    if not routes:
        total += 3.0
        gaps.append("routes (missing)")
    else:
        for route in routes:
            rname = route.get("administering_route", "?")
            r_lit = route.get("source") == "literature"
            is_oral = bool(re.search(r"oral|po\b", rname, re.I))
            for fname, w, req in _ROUTE_FIELDS:
                if req == "oral" and not is_oral:
                    continue
                total += w
                val = route.get(fname)
                if val is not None and r_lit:
                    earned += w
                elif val is not None:
                    earned += w * 0.3
                    gaps.append(f"{rname}.{fname} (estimated)")
                else:
                    gaps.append(f"{rname}.{fname} (missing)")

    return (earned / max(total, 1.0)), gaps


# ── Paper inventory ───────────────────────────────────────────────────────────

@dataclass
class PaperSource:
    stem: str       # e.g. "Buckley_1989"
    path: Path      # .pdf, *_abstract.txt, or *_metadata.yaml when is_metadata
    is_pdf: bool
    size_kb: int
    # True when the only text available is the abstract inside {stem}_metadata.yaml. The
    # path is then a YAML file, NOT prose: a caller must read it with metadata_abstract()
    # rather than slurping the file, or the model is handed raw `doi:` / `pmid:` keys.
    is_metadata: bool = False


def group_papers(pdir: Path, *, include_metadata_only: bool = False) -> list[PaperSource]:
    """List available papers: PDFs first, then abstract-only stubs.

    For each unique paper stem, the PDF is preferred over the abstract .txt.
    Numbered variants (e.g. Kelly_2010_2) are treated as separate papers.

    *include_metadata_only* additionally yields stems that have NEITHER a PDF nor an
    `{stem}_abstract.txt`, but whose `{stem}_metadata.yaml` carries an abstract. Those stubs
    are rarely written — KB-wide there are ~2000 metadata records against ~160 abstract .txt
    files — so without this the majority of a drug's retrieved papers are invisible to every
    caller of this function: not judged irrelevant, never looked at. The relevance scorers opt
    in; the extraction stages do not, since there is no full text for them to work on.
    """
    by_stem: dict[str, dict[str, Path]] = {}
    meta_only: dict[str, Path] = {}
    pruned_pdf: set[str] = set()      # stems whose PDF is gone but may still have cached text
    for f in sorted(pdir.iterdir()):
        if f.name.startswith("_") or f.name in ("pubmed_results.yaml",):
            continue
        # is_file() and not merely "the name is here": a benchmark overlay links every paper
        # back into the canonical KB, so deleting a PDF there leaves a DANGLING link behind in
        # each overlay. iterdir() still yields it, and f.stat() below then raises
        # FileNotFoundError — which propagated out of screening and failed the whole drug.
        # A paper whose file is gone is simply not a PDF source; the abstract or metadata for
        # that stem still is, and this now falls through to them.
        # Every branch checks the file RESOLVES, not just that the name is listed. An
        # overlay's papers are symlinks into the canonical KB, so any file deleted there
        # leaves a dangling link in each overlay that iterdir() still reports — and the
        # abstract and metadata branches can dangle just as the PDF one can.
        present = f.is_file()
        if f.suffix == ".pdf":
            if present:
                by_stem.setdefault(f.stem, {})["pdf"] = f
            else:
                pruned_pdf.add(f.stem)
        elif f.name.endswith("_abstract.txt"):
            if present:
                by_stem.setdefault(f.name[: -len("_abstract.txt")], {}).setdefault("abstract", f)
        elif f.name.endswith("_metadata.yaml"):
            if present:
                meta_only[f.name[: -len("_metadata.yaml")]] = f

    papers: list[PaperSource] = []
    for stem, files in sorted(by_stem.items()):
        if "pdf" in files:
            f = files["pdf"]
            papers.append(PaperSource(stem, f, True, f.stat().st_size // 1024))
        elif "abstract" in files:
            f = files["abstract"]
            papers.append(PaperSource(stem, f, False, f.stat().st_size // 1024))

    # A PDF deleted after extraction (an oversized one pruned by hand, say) leaves its
    # GROBID text behind in extracted/. That text is the whole reason the PDF was kept, so
    # the paper keeps its full text and only loses the page images — far better than
    # demoting it to a 85-character metadata abstract. Non-PDF sources are read as plain
    # text by gather_text, which is exactly what this is.
    for stem in sorted(pruned_pdf - set(by_stem)):
        for cached in (pdir.parent / "extracted" / f"{stem}_extracted.txt",
                       pdir / f"{stem}_extracted.txt"):
            if cached.is_file() and cached.stat().st_size > 0:
                papers.append(PaperSource(stem, cached, False, cached.stat().st_size // 1024))
                break

    if include_metadata_only:
        have = {p.stem for p in papers}
        for stem, f in sorted(meta_only.items()):
            if stem in have or not metadata_abstract(pdir, stem):
                continue
            papers.append(PaperSource(stem, f, False, f.stat().st_size // 1024,
                                      is_metadata=True))

    papers.sort(key=lambda p: (0 if p.is_pdf else 1, p.stem))
    return papers


def metadata_abstract(pdir: Path, stem: str) -> str:
    """The abstract recorded in `{stem}_metadata.yaml`, or ''.

    The same text the paywall-queue scorer already reads — which is how papers with no full
    text get a relevance score there while being invisible to the relevance scorers.
    """
    mp = pdir / f"{stem}_metadata.yaml"
    if not mp.is_file():
        return ""
    try:
        import yaml as _yaml
        m = _yaml.safe_load(mp.read_text(encoding="utf-8")) or {}
    except (OSError, Exception):        # noqa: BLE001 - a broken metadata file is just "no abstract"
        return ""
    if not isinstance(m, dict):
        return ""
    parts = [str(m.get("title") or "").strip(), str(m.get("abstract") or "").strip()]
    return "\n\n".join(x for x in parts if x).strip()


def scored_before_pdf(entry, paper: PaperSource) -> bool:
    """True when a cached relevance score was made before the paper's PDF was on disk.

    A paper scored from its abstract alone (no PDF yet) kept that verdict after the PDF
    arrived by a refresh, a fallback download or by hand: the relevance screens skipped every
    stem already in their cache, so a PDF added later was never read (tolvaptan Hines_2020,
    put in by hand, filtered out by a 'narrative review' verdict from the abstract). The PDF's
    mtime later than `scored_at` marks that verdict stale. After the re-score `scored_at` is
    newer than the PDF, so a PDF that still yields no text is not re-scored again. An entry
    without a readable `scored_at` is kept, never re-scored."""
    if paper.is_metadata or not paper.is_pdf or not isinstance(entry, dict):
        return False
    try:
        scored = datetime.fromisoformat(str(entry.get("scored_at"))).timestamp()
        return paper.path.stat().st_mtime > scored
    except (TypeError, ValueError, OSError):
        return False


# ── Per-paper extraction ──────────────────────────────────────────────────────

_PAPER_SYSTEM_TEMPLATE = """\
You extract population‑PK parameter sets from a scientific paper for the drug {drug}.

TARGET DRUG: {drug}
CRITICAL — IS THIS PAPER ABOUT {drug}? A PubMed search can return papers that only
MENTION {drug} while actually modelling a DIFFERENT drug. Extract a record ONLY if
{drug} itself is the SUBJECT of the population-PK analysis. If {drug} appears merely
as a diagnostic/test agent (e.g. a breath-test substrate), a comparator, a DDI probe
substrate, a co-administered drug, a metabolite of another drug, an excipient, or is
only mentioned in passing — then this paper is NOT about {drug}: output exactly one
line `number_of_compartments: null` and nothing else. DO NOT estimate, DO NOT report
another drug's parameters under {drug}.
Also: extract parameters ONLY for {drug}. Ignore PK values for comparators, DDI probe
substrates, metabolites, or any other drug mentioned in the paper.

For EACH distinct study population described in the paper (e.g. healthy adults, renally impaired, hepatic impairment, paediatric, elderly, specific genotype), produce ONE disposition record.

Each record is a fixed list of lines in field_name: value format.
Output one record after another, separated by a single blank line.

Rules
1. READ the actual fitted values from the evidence — DO NOT GUESS. The sections
   "KEY NUMERIC PARAMETER LINES" and "TABLES" hold the real parameter values; read
   CL/F, V/F, Vc/F, Q, ka, etc. directly from there. Numbers may have mangled spacing,
   e.g. "CL/F(l/h) 16.0" means clearance = 16 L/h; "V/F(l) 111" means volume_of_distribution
   = 111 L. Always use such printed values.
2. Report apparent CL/F as clearance and apparent V/F or Vc/F as volume_of_distribution
   when only oral data are available (no IV arm); say so in the corresponding *_notes field.
3. clearance and volume_of_distribution must be provided (never null) — but ONLY for a
   paper that IS a population-PK study of {drug} (see CRITICAL above). ESTIMATION IS A
   LAST RESORT and applies ONLY to a single parameter missing from such a paper: estimate
   ONLY when the value is genuinely absent from EVERY section of the evidence. If a value
   appears anywhere in the evidence you MUST use it and MUST NOT replace it with an estimate.
   When you do estimate, write "estimated" in that field's *_notes. NEVER estimate to
   manufacture a record for a paper that is not about {drug}.
3b. COVARIATE MODELS: many population-PK papers do NOT give a single number for a
   parameter but define it by a COVARIATE EQUATION — a typical (population) value scaled by
   covariates such as body weight, age, renal function (CLcr/eGFR), body surface area, or a
   genotype/phenotype. When a parameter is reported this way, put the FULL equation as a
   STRING in that parameter's field, VERBATIM, instead of a single number. Examples:
     clearance: 12.6*(WT/70)**0.75*(1-0.3*CYP2D6_PM)
     volume_of_distribution: 110*(WT/70)
     ka: THETA_KA*exp(ETA)   (keep symbol names as printed if numbers are not given)
   Rules for equations: copy operators/exponents/covariate names as written (use ** or ^ for
   powers), keep the reference/centering values (e.g. WT/70), and DO NOT evaluate, simplify,
   or estimate — a downstream step evaluates the equation. If the paper gives BOTH a typical
   number AND a covariate equation, prefer the equation string (it carries the number too).
   A plain number is still fine when the parameter has no covariates. This applies to
   clearance, volume_of_distribution, ka, peripheral_vd and central_peripheral_clearance (Q).
4. All OTHER fields (ka, Tlag, bioavailability, dose, peripheral_vd, …) are null when not stated.
5. Produce ONE record per distinct population reported in the paper (e.g. healthy subjects,
   each CHF/NYHA class, hepatic impairment). Do not collapse them into one record.
6. If this paper contains NO population-PK model for {drug}, set number_of_compartments to null
   and do not list other parameters.

Output format
Respond ONLY with records in the line‑based format shown below.
No preamble, no explanations, no extra text. No quotes, no YAML, no JSON, no Markdown code fences.
Each record must contain all fields listed below, in this exact order.
Use a single colon and a single space: field_name: value.
For arrays, use square brackets with comma+space: [value1, value2].
For missing values, write null.
Fields (one per line, in this exact order)

For each population record, output:
`subject_drug` – the drug whose population-PK is ACTUALLY modelled in THIS paper, written verbatim as the paper names it (this is how we verify the paper is about {drug}; if the modelled drug is not {drug}, do not output a record — see CRITICAL)
`drug` – generic drug name ({drug})
`population` – short description of the population (e.g. “healthy adults”, “moderate renal impairment”, “CYP2C9*3 carriers”)
`number_of_compartments` – integer (1, 2, 3, …)
`volume_of_distribution` – number OR a covariate-equation string (see rule 3b), MANDATORY, never null; total V or central V (or V/F / Vc/F if only oral data); if absent from the paper, estimate a literature-typical value
`volume_of_distribution_unit` – e.g. L, L/kg
`volume_of_distribution_notes` – short free text; state whether Vd is apparent (V/F) and write "estimated" if you estimated it
`clearance` – number OR a covariate-equation string (see rule 3b), MANDATORY, never null; clearance of the drug (or CL/F if only oral data); if absent from the paper, estimate a literature-typical value
`clearance_unit` – e.g. L/h, L/h/kg
`clearance_notes` – short free text; state whether CL is apparent (CL/F) and write "estimated" if you estimated it
`peripheral_vd` – array of peripheral compartment volumes, or empty array [] for 1‑compartment models
`peripheral_vd_unit` – array of units corresponding to peripheral_vd, or []
`central_peripheral_clearance` – array of inter‑compartmental clearances (Q values), or []
`central_peripheral_clearance_unit` – array of units for Q, or []
`routes` – array of route labels found in this population (e.g. [oral], [iv], [oral, iv])
`bioavailability` – numeric between 0 and 1, or null if not reported
`ka` – first‑order absorption rate constant, or null
`ka_unit` – e.g. 1/h, or null
`Tlag` – numeric, or null
`Tlag_unit` – e.g. min, h, or null
`dose` – typical single dose for this population (per administration), or null
`dose_unit` – e.g. mg, mg/kg, or null
`dose_duration` – infusion duration or dosing‑interval descriptor if clearly defined, otherwise null
`notes` – short free text (note whether CL/Vd are apparent and/or estimated)

Example record (for illustration only; do NOT copy these values)
subject_drug: warfarin
drug: warfarin
population: healthy adults
number_of_compartments: 1
volume_of_distribution: 8.0
volume_of_distribution_unit: L
volume_of_distribution_notes: V/F from one-compartment oral model; IV data not available.
clearance: 0.18
clearance_unit: L/h
clearance_notes: CL/F from one-compartment oral model; IV data not available.
peripheral_vd: []
peripheral_vd_unit: []
central_peripheral_clearance: []
central_peripheral_clearance_unit: []
routes: [oral]
bioavailability: 0.97
ka: 0.9
ka_unit: 1/h
Tlag: 30.0
Tlag_unit: min
dose: 5.0
dose_unit: mg
dose_duration: null
notes: CL/F and V/F from one-compartment oral model; IV data not available.

(If there are multiple populations in the paper, output another record after a blank line, with the same field list and order.)\
"""


def _parse_scalar(s: str):
    """Parse a single value token: 'null' → None, numbers, strings."""
    s = s.strip()
    if not s or s.lower() == "null":
        return None
    try:
        return int(s)
    except ValueError:
        pass
    try:
        return float(s)
    except ValueError:
        pass
    return s


def _fmt3g(v) -> str:
    """Format a PK value for the summary table: 3 sig-figs for a number, or the string
    itself (covariate-model equations are strings now — never apply :g to them)."""
    if v is None:
        return "—"
    if isinstance(v, (int, float)):
        return f"{v:.3g}"
    s = str(v)
    return s if len(s) <= 12 else s[:11] + "…"


def _parse_value(raw: str):
    """Parse a field value: inline arrays [a, b] or a scalar."""
    raw = raw.strip()
    if raw.startswith("[") and raw.endswith("]"):
        inner = raw[1:-1].strip()
        if not inner:
            return []
        return [_parse_scalar(x) for x in inner.split(",")]
    return _parse_scalar(raw)


def _parse_block(block: str) -> dict:
    """Parse one blank-line-separated block of 'key: value' lines into a dict."""
    result: dict = {}
    for line in block.splitlines():
        line = line.strip().strip("`")
        if not line or line.startswith("#"):
            continue
        if ": " in line:
            key, _, val = line.partition(": ")
        elif line.endswith(":"):
            key, val = line[:-1], ""
        else:
            continue
        result[key.strip()] = _parse_value(val)
    return result


def parse_text_records(text: str, model_id: str, drug: str = "",
                       aliases: Optional[list[str]] = None) -> list[dict]:
    """Convert the model's line-based text output to a list of DispositionModel dicts.

    The model outputs one record per blank-line-separated block using the flat
    field format defined in _PAPER_SYSTEM_TEMPLATE.  This function:
      1. Splits into blocks.
      2. Parses each block deterministically (no LLM involvement).
      3. Maps the flat text fields to the DispositionModel / AbsorptionModel schema.
      4. Validates with DispositionModel.model_validate and silently drops invalid records.
      5. Filters out wrong-drug records — including papers whose subject_drug (the drug
         actually modelled in the paper) is a DIFFERENT drug that merely mentions the
         target (e.g. a diagnostic agent / comparator / DDI probe / co-administered drug).
      6. Filters blocks where number_of_compartments is null (model's "no popPK" signal).
    """
    from pharmacolib.pk.agent import _drug_matches

    # The target plus its known synonyms/brands; a paper's subject_drug must match one.
    targets = [drug] + list(aliases or []) if drug else []

    def _matches_target(name: str) -> bool:
        name = (name or "").strip()
        return bool(name) and any(_drug_matches(name, t) for t in targets)

    blocks = [b.strip() for b in re.split(r"\n\s*\n", text.strip()) if b.strip()]
    records: list[dict] = []

    for block in blocks:
        f = _parse_block(block)
        if not f:
            continue

        # number_of_compartments: null is the model's "no popPK" signal
        n_comp = f.get("number_of_compartments")
        if n_comp is None:
            continue

        # Subject-drug check: the drug actually modelled in the paper must be the
        # target (or a synonym/brand of it). This rejects off-target papers where the
        # target is only mentioned (diagnostic agent, comparator, probe, co-drug).
        subject = str(f.get("subject_drug") or "").strip()
        if targets and subject and not _matches_target(subject):
            print(f"[refine][off-target] drug={drug!r} dropped record: "
                  f"subject_drug={subject!r} is not {drug!r} or a known synonym/brand",
                  file=sys.stderr, flush=True)
            continue

        # Drug name check (the labelled generic). Skip the implicit "or drug" default
        # so a missing label can't silently pass as the target.
        block_drug = f.get("drug") or subject or drug
        if targets and not _matches_target(str(block_drug)):
            continue

        # Build routes list from flat absorption fields
        route_labels = f.get("routes") or []
        if isinstance(route_labels, str):
            route_labels = [route_labels]
        route_labels = [r for r in route_labels if isinstance(r, str) and r]

        cl_notes  = str(f.get("clearance_notes") or "")
        vd_notes  = str(f.get("volume_of_distribution_notes") or "")
        gen_notes = str(f.get("notes") or "")
        disp_estimated = any("estimat" in n.lower() for n in (cl_notes, vd_notes, gen_notes))

        routes = []
        for label in route_labels:
            is_oral = bool(re.search(r"oral|po\b", label, re.I))
            routes.append({
                "administering_route": label,
                "bioavailability":     f.get("bioavailability"),
                "ka":                  f.get("ka")   if is_oral else None,
                "ka_unit":             f.get("ka_unit")   or "1/h",
                "Tlag":                f.get("Tlag")  if is_oral else None,
                "Tlag_unit":           f.get("Tlag_unit")  or "min",
                "dose":                f.get("dose"),
                "dose_unit":           f.get("dose_unit")  or "mg",
                "dose_duration":       f.get("dose_duration"),
                "source":              "literature" if f.get("clearance") is not None else "estimated",
                "notes":               "",
            })

        # Combine clearance_notes and volume_of_distribution_notes into notes
        notes_parts = [p for p in [cl_notes, vd_notes, gen_notes] if p]
        notes = "  ".join(notes_parts)

        dm_dict = {
            "drug":                             block_drug,
            "pk_description":                   f.get("population") or "",
            "number_of_compartments":           n_comp,
            "volume_of_distribution":           f.get("volume_of_distribution"),
            "volume_of_distribution_unit":      f.get("volume_of_distribution_unit") or "L",
            "clearance":                        f.get("clearance"),
            "clearance_unit":                   f.get("clearance_unit") or "L/h",
            "peripheral_vd":                    f.get("peripheral_vd") or [],
            "peripheral_vd_unit":               f.get("peripheral_vd_unit") or [],
            "central_peripheral_clearance":     f.get("central_peripheral_clearance") or [],
            "central_peripheral_clearance_unit":f.get("central_peripheral_clearance_unit") or [],
            "routes":                           routes,
            # estimated when the model flagged CL/Vd as estimated in the notes
            "source": "estimated" if disp_estimated else "literature",
            "notes":                            notes,
        }

        # Skip records where both CL and Vd are missing
        if dm_dict["clearance"] is None and dm_dict["volume_of_distribution"] is None:
            continue

        try:
            rec = DispositionModel.model_validate(dm_dict)
        except Exception:
            continue

        rec.llm_id = model_id
        records.append(rec.model_dump())

    return records


def extract_records_from_text(
    backend: Backend,
    drug: str,
    source_label: str,
    evidence_text: str,
    model_id: str,
    evidence_kind: str = "full-text PDF",
) -> list[dict]:
    """Extract population-PK records from a block of evidence text.

    The evidence may be plain paper text or text enriched with table markdown and
    chart descriptions.  The model is asked for line-based output, which is then
    converted to records deterministically by parse_text_records().

    Returns a list of validated records (one per population), or [] if no popPK.
    """
    text = (evidence_text or "").strip()
    if len(text) > MAX_PAPER_CHARS:
        text = text[:MAX_PAPER_CHARS] + f"\n\n[...truncated at {MAX_PAPER_CHARS} chars...]"
    if not text:
        return []

    user = (
        f'Drug: "{drug}"\n'
        f"Source: {source_label} ({evidence_kind})\n\n"
        f"=== PAPER EVIDENCE ===\n{text}\n=== END ===\n\n"
        f'Extract all population-PK records for "{drug}" from this evidence.\n\n'
        f"REMINDER — output format is LINE-BASED text, NOT JSON and NOT YAML:\n"
        f"  - One 'field_name: value' per line (single colon, single space).\n"
        f"  - Separate multiple population records with one blank line.\n"
        f"  - Do NOT wrap output in brackets, braces, or code fences.\n"
        f"  - Do NOT nest values inside sub-objects.\n"
        f"  - If this evidence has no compartmental popPK model, output exactly one line:\n"
        f"    number_of_compartments: null"
    )

    system = _PAPER_SYSTEM_TEMPLATE.format(drug=drug)
    aliases = _drug_aliases(drug)

    # Attempt 1
    resp = backend.complete(system, user)
    records = parse_text_records(resp, model_id, drug=drug, aliases=aliases)
    if records:
        return records

    # Attempt 2: retry with the model's own (likely JSON) output, asking it to
    # rewrite into the line-based format the deterministic parser understands.
    if resp.strip():
        user2 = (
            f"Your previous output was not in the required format:\n\n{resp[:3000]}\n\n"
            f"Rewrite it as LINE-BASED text for drug {drug}: one 'field_name: value' per line, "
            f"records separated by a blank line, using EXACTLY the field names and order from "
            f"the instructions. No JSON, no YAML, no code fences, no nested objects. "
            f"Map apparent oral clearance (CL/F) to 'clearance' and apparent central volume "
            f"(Vc/F or V/F) to 'volume_of_distribution'. Produce one record per population."
        )
        resp2 = backend.complete(system, user2)
        return parse_text_records(resp2, model_id, drug=drug, aliases=aliases)
    return []


def extract_from_paper(
    backend: Backend,
    drug: str,
    paper: PaperSource,
    model_id: str,
    pdf_backend: str = "pdfplumber",
    grobid_url: str = GROBID_DEFAULT_URL,
) -> list[dict]:
    """Extract all population-PK records from one paper.

    Returns a list of validated records (one per distinct population).
    Returns [] when the paper contains no population-PK model.
    """
    if paper.is_pdf:
        text = _pdf_text(paper.path, pdf_backend, grobid_url)
    else:
        text = paper.path.read_text(encoding="utf-8", errors="replace")

    kind = "full-text PDF" if paper.is_pdf else "abstract only"
    return extract_records_from_text(
        backend, drug, paper.stem, text, model_id, evidence_kind=kind,
    )


# ── Main refinement loop ──────────────────────────────────────────────────────

def run_refinement(
    backend: Backend,
    drug: str,
    pdir: Path,
    model_id: str,
    max_no_useful: int = 2,
    pdf_backend: str = "pdfplumber",
    grobid_url: str = GROBID_DEFAULT_URL,
) -> list[dict]:
    """Process papers in priority order, collecting one PK record per population.

    Stops when `max_no_useful` consecutive papers yield no PK records.
    Returns the full list of collected records across all papers.
    """
    papers = group_papers(pdir)
    if not papers:
        print("[refine] no readable papers found in", pdir)
        return []

    n_pdf = sum(1 for p in papers if p.is_pdf)
    n_abs = len(papers) - n_pdf
    print(f"[refine] {len(papers)} papers: {n_pdf} PDF(s) + {n_abs} abstract-only")

    all_records: list[dict] = []
    no_useful = 0

    for i, paper in enumerate(papers, 1):
        kind = "PDF" if paper.is_pdf else "abstract"
        print(f"\n[paper {i}/{len(papers)}] {paper.stem}  ({kind}, {paper.size_kb} KB)",
              flush=True)

        records = extract_from_paper(
            backend, drug, paper, model_id,
            pdf_backend=pdf_backend, grobid_url=grobid_url,
        )

        if not records:
            print(f"[refine] no population-PK model found in {paper.stem}")
            no_useful += 1
        else:
            no_useful = 0
            # Tag each record with its origin
            for r in records:
                r["_source_paper"] = paper.stem
                r["_source_is_pdf"] = paper.is_pdf
                score, gaps = completeness_score(r)
                r["_completeness"] = round(score, 3)
                r["_gaps"] = gaps
            all_records.extend(records)
            pops = [r.get("pk_description", "?")[:60] for r in records]
            scores = [r["_completeness"] for r in records]
            print(f"[refine] {len(records)} record(s):  completeness "
                  f"{', '.join(f'{s:.0%}' for s in scores)}")
            for pop in pops:
                print(f"         · {pop}")

        if no_useful >= max_no_useful:
            print(f"\n[refine] stopping — {no_useful} consecutive papers with no popPK data")
            break

    # Summary
    print(f"\n[refine] collected {len(all_records)} record(s) "
          f"from {len(papers)} available papers")
    if all_records:
        scores = [r["_completeness"] for r in all_records]
        lit_count = sum(1 for r in all_records if r.get("source") == "literature")
        est_count = len(all_records) - lit_count
        print(f"[refine] completeness: min={min(scores):.0%}  "
              f"avg={sum(scores)/len(scores):.0%}  max={max(scores):.0%}")
        print(f"[refine] source: {lit_count} literature, {est_count} estimated")

    return all_records


# ── CLI ───────────────────────────────────────────────────────────────────────

def main() -> None:
    ap = argparse.ArgumentParser(
        description=__doc__,
        formatter_class=argparse.RawDescriptionHelpFormatter,
    )
    ap.add_argument("drug",
                    help="drug generic name (resolved to knowledgebase/drugs/drug_<slug>)")
    ap.add_argument("--backend", choices=["ollama", "local", "openai", "einfracz", "anthropic", "claudecli"], default=DEFAULT_BACKEND)
    ap.add_argument("--model", help="model id (defaults per backend: "
                    "ollama=qwen3.6:27b-q8_0, openai=gpt-4.1, anthropic=claude-opus-4-8)")
    ap.add_argument("--ollama-url",
                    default=ollama_host())
    ap.add_argument("--max-no-useful", type=int, default=2, metavar="N",
                    help="stop after N consecutive papers with no popPK model (default 2)")
    ap.add_argument("--pdf-backend", choices=["auto", "grobid", "pdfplumber"], default="auto",
                    help="PDF text extraction; 'auto' uses GROBID when reachable")
    ap.add_argument("--grobid-url", default=GROBID_DEFAULT_URL)
    ap.add_argument("--out-dir",
                    help="output directory (default: the drug's papers/ directory)")
    ap.add_argument("--print-only", action="store_true",
                    help="print results; do not write output files")
    args = ap.parse_args()

    model_id = args.model or DEFAULT_MODELS[args.backend]

    try:
        pdir = papers_dir(args.drug)
    except FileNotFoundError as e:
        ap.error(str(e))

    pdf_backend = args.pdf_backend
    if pdf_backend == "auto":
        pdf_backend = "grobid" if grobid_available(args.grobid_url) else "pdfplumber"
    elif pdf_backend == "grobid" and not grobid_available(args.grobid_url):
        print(f"[refine] GROBID not reachable at {args.grobid_url}; using pdfplumber")
        pdf_backend = "pdfplumber"

    print(f"# pk.refine: drug={args.drug}  backend={args.backend}  model={model_id}  "
          f"pdf={pdf_backend}\n# papers: {pdir}")

    backend = make_backend(args.backend, model_id, args.ollama_url)

    records = run_refinement(
        backend, args.drug, pdir, model_id,
        max_no_useful=args.max_no_useful,
        pdf_backend=pdf_backend,
        grobid_url=args.grobid_url,
    )

    if not records:
        print("\n[refine] No population-PK records extracted.")
        sys.exit(1)

    # Print summary table
    print(f"\n{'Paper':<30} {'Population':<40} {'CL':>8} {'Vd':>8} {'Compl':>6}  Src")
    print("-" * 96)
    for r in records:
        paper = r.get("_source_paper", "?")[:28]
        pop = (r.get("pk_description") or "?")[:38]
        cl = _fmt3g(r.get("clearance"))
        vd = _fmt3g(r.get("volume_of_distribution"))
        src = "lit" if r.get("source") == "literature" else "est"
        cpl = f"{r.get('_completeness', 0):.0%}"
        print(f"{paper:<30} {pop:<40} {cl:>8} {vd:>8} {cpl:>6}  {src}")

    if not args.print_only:
        out_dir = Path(args.out_dir) if args.out_dir else pdir
        out_dir.mkdir(parents=True, exist_ok=True)

        # Public records: strip internal _ metadata for clean output
        public = [{k: v for k, v in r.items() if not k.startswith("_")} for r in records]
        # Full records with metadata
        full = records

        pub_path  = out_dir / "_pk_refined.yaml"
        full_path = out_dir / "_pk_refined_full.yaml"

        pub_path.write_text(
            yaml.safe_dump(public, sort_keys=False, allow_unicode=True),
            encoding="utf-8",
        )
        full_path.write_text(
            yaml.safe_dump(full, sort_keys=False, allow_unicode=True),
            encoding="utf-8",
        )
        print(f"\nwrote {pub_path}  ({len(public)} record(s))")
        print(f"wrote {full_path}  (with _source_paper / _completeness metadata)")


if __name__ == "__main__":
    main()
