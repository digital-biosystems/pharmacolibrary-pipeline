#!/usr/bin/env python3
"""
pk/scholar_agent.py — end-to-end "scholar" agent for one drug: sources → papers →
extracted artifacts → PK parameters.

Where pk.agent.agent_extract() assumes papers/extracted/ are already populated and
only iterates the PK-extraction step, scholar_agent_extract() walks the WHOLE
pipeline for a single drug, calling the existing per-stage modules in order and
stopping early if an earlier, cheaper stage is not ready:

  1. check_sources()    — knowledgebase/drugs/drug_{name}/sources/*.yaml must already
                           exist (built by pharmacolib.build_kb). If missing,
                           log and exit rather than silently doing nothing useful.
  2. check_papers()      — knowledgebase/drugs/drug_{name}/papers/. If empty, fetch
                           PubMed hits (literature.fetch_pubmed) then download full
                           text (literature.download) for this drug only.
  3. check_extracted()   — knowledgebase/drugs/drug_{name}/extracted/. Runs the full
                           text/figures/tables/charts extraction (extract.run).
  4. PK extraction — DEFAULT: the scholarv2 pipeline (screen → locate → transcribe →
                           interpret → validate), writing papers/_*v2.yaml. Pass
                           legacy_pk=True / --legacy-pk to use the original
                           extract_pk_params() (pk.agent.agent_extract → pk/*_pk.yaml).

This is a SCAFFOLD: each step currently does the minimal "is it there, if not call
the existing pipeline function" check described above. Extend the TODOs in each
function with additional logic (retries, partial-result handling, smarter staleness
checks, etc.) as needed.

Usage (same argument set as pk.agent):
  python -m pharmacolib.pk.scholar_agent tolvaptan
  python -m pharmacolib.pk.scholar_agent tolvaptan --backend local --rounds 3
  python -m pharmacolib.pk.scholar_agent warfarin --backend anthropic --no-judge

Or from Python / a notebook:
  from pharmacolib.pk.scholar_agent import scholar_agent_extract
  scholar_agent_extract("tolvaptan", backend="ollama")
"""

from __future__ import annotations

from pharmacolib.llm_defaults import ollama_host

from pharmacolib.llm_defaults import DEFAULT_BACKEND
from pharmacolib.literature.fetch_pubmed import DEFAULT_MAX_RESULTS
import argparse
import contextlib
import json
import os
import re
import shutil
import sys
import time
from datetime import datetime, timezone
from pathlib import Path

import yaml

from pharmacolib import issues, paths
from pharmacolib.pk import agent as _agent
from pharmacolib.pk.agent import GROBID_DEFAULT_URL, resolve_vision, slugify

# ── vision recognition modes ─────────────────────────────────────────────────────────────
# Two things use the vision model, and only one of them feeds the pipeline:
#   tables  — transcribe's revise_on_gap: when the located parameter table has no TEI grid
#             (GROBID missed it, or it is an image), the page is re-read by the vision model
#             into extracted/{stem}_table_p{page}_N.json, which _extracted_table then reads.
#             ~1 call per affected paper; today's groups fired it 58 times and 70 of 82
#             attempts produced a table. This is the one that recovers records.
#   charts  — extract.charts digitises EVERY figure of every relevant paper into
#             {stem}_figure_N_chart_data.json. Nothing in scholarv2/scholarpd/scholarpgx,
#             the engineer or the reviewer reads those files (only the legacy pk.agent path
#             and rag/chunk.py do); 9 992 are cached, ~46 % are not charts at all, and the
#             step cost 4.8 M input / 4.3 M OUTPUT tokens across today's groups — about 40 %
#             of every token the runs generated — for output nothing consumes.
# The default is therefore 'tables'. PK_SCHOLAR_VISION overrides; --vision on the CLIs.
VISION_MODES = ("off", "tables", "charts", "all")
DEFAULT_VISION_MODE = "tables"


def vision_mode(value: str | None = None) -> str:
    """Normalise a --vision value (or PK_SCHOLAR_VISION) to one of VISION_MODES."""
    v = (value or os.environ.get("PK_SCHOLAR_VISION") or DEFAULT_VISION_MODE).strip().lower()
    if v in {"0", "no", "false", "none"}:
        v = "off"
    if v in {"1", "yes", "true", "on"}:
        v = "all"
    if v not in VISION_MODES:
        raise ValueError(f"--vision must be one of {VISION_MODES}, got {value!r}")
    return v
from pharmacolib.config_loader import PROMPTS, THRESHOLDS

REPO_ROOT = paths.REPO_ROOT

# Every module the scholar imports lazily (inside a function) during a run. A lazy import
# reads the file as it is on disk WHEN THE STAGE STARTS, while the modules imported at startup
# stay as they were: a code edit made mid-run then mixes two versions in one process. dbs
# 2026-11-03: scholarpd/scholarpgx were first imported hours into the run, after a commit had
# added fetch_pubmed.DEFAULT_MAX_RESULTS, against the fetch_pubmed loaded at startup without
# it → "ImportError: cannot import name 'DEFAULT_MAX_RESULTS'" and PD/PGx lost for both
# drugs (the same failure as config_loader.modality on 2026-09-07). Loading them all at
# startup pins the whole run to one version of the code; it costs ~0.3 s.
_STAGE_MODULES = (
    "extract.run", "literature.clinpgx_citations", "literature.download",
    "literature.fetch_pubmed", "literature.fetch_wanted", "literature.paging",
    "literature.triage_gate", "pk.agent", "evaluation.truth", "pk.crosscheck",
    "pk.engineer_agent", "pk.interactions", "pk.refresh_upgraded", "pk.review_params",
    "pk.run_state", "pk.scholaradr", "pk.scholarpd", "pk.scholarpd_v3", "pk.scholarpgx",
    "pk.scholarv2", "pk.scholarv3", "pk.stage_stamps", "pk.trace", "views.combinations",
)


def preload_stage_modules() -> None:
    """Import every lazily-imported stage module now, so a run never mixes code versions.
    A module that fails to import fails the run here, at startup, instead of costing one
    stage per drug hours later."""
    import importlib
    for name in _STAGE_MODULES:
        importlib.import_module(f"pharmacolib.{name}")


def _ts() -> str:
    """Local timestamp prefix for log lines, e.g. '[2026-07-01 13:26:07]'."""
    return datetime.now().strftime("[%Y-%m-%d %H:%M:%S]")


def _routed_record_count(drug: str) -> int:
    """Records that reached interpret and were routed for review rather than accepted.

    Distinct from _accepted_pk_records: those END the run early because the drug is done.
    These mean the opposite — the paper was read and judged unusable as-is — but they equally
    mean a wider PubMed query cannot help, because the limiting factor is the extraction, not
    the search.
    """
    pdir = paths.find_drug_dir(slugify(drug)) / "papers"
    f = pdir / "_interpretv2.yaml"
    if not f.is_file():
        return 0
    try:
        data = yaml.safe_load(f.read_text(encoding="utf-8")) or {}
    except (OSError, yaml.YAMLError):
        return 0
    return sum(1 for v in data.values()
               if isinstance(v, dict) and v.get("status") in ("route_to_review", "needs_review"))


def _accepted_pk_records(drug: str) -> dict:
    """Accepted (reconciled, reject-dropped) PK records already on disk in the drug's
    pk/ dir — {f'{stem}::{population}': record} or {}. Reuses engineer_agent's
    check_pk_params so cached results from any previous run/model are counted."""
    from pharmacolib.pk.engineer_agent import check_pk_params
    try:
        return check_pk_params(drug) or {}
    except Exception:
        return {}


# fetch_pubmed writes one queries[] entry per topic. Each scholar extractor targets a
# DIFFERENT query type, so it runs on its own paper set:
#   PK  → population_pk (+ its fallbacks)   — popPK/compartmental vocabulary
#   PD  → pkpd_modeling                     — Emax/EC50/exposure-response vocabulary
#   PGx → pharmacogenomics                  — genotype/phenotype/CPIC vocabulary (needs pgx=True)
# 'supplementary_code' = the Europe PMC full-text pass (fetch_pubmed) that surfaces papers
# shipping a fitted popPK/PD model as reusable code/data (Zenodo/NONMEM/control-stream). These
# are population-modelling papers, so route them to BOTH the PK and PD extractor paper sets
# (non-exclusive — scholarv2/scholarpd's own screen still gates any false positive).
# "imported_pdf" is a paper placed on disk by hand and registered by literature/
# import_manual (or import_pdfs). It arrived through no query, so it belongs to no domain a
# priori — route it to ALL THREE extractor paper sets and let each screen decide. Without
# this, registering a local paper puts it in pubmed_results.yaml and still not in any work
# list: Dede 2017 carries the toxicokinetic parameters for every ttd element and was invisible
# to popPK, PD and PGx alike.
_IMPORTED = "imported_pdf"
_POPPK_QUERY_TYPES = ("population_pk", "fallback_custom", "supplementary_code", _IMPORTED)


def _is_poppk_query(qtype: str) -> bool:
    # item #1: a pkpd_modeling paper contains the popPK submodel (CL, V) alongside the PD
    # part — union it into the PK extractor's paper set too (scholarv2's own screen() still
    # gates false positives that have no real popPK model). Non-exclusive with
    # _is_poppd_query — the SAME stem can legitimately land in both the PK and PD paper sets.
    return qtype in _POPPK_QUERY_TYPES or qtype == "pkpd_modeling" or qtype.startswith("fallback_pk")


def _is_poppd_query(qtype: str) -> bool:
    return (qtype in ("pkpd_modeling", "pd_effect", "supplementary_code", _IMPORTED)
            or qtype.startswith("fallback_pd"))


def _is_pgx_query(qtype: str) -> bool:
    return (qtype in ("pharmacogenomics", "pgx_poppk", "pgx_pk_effect", "clinpgx_citations",
                      _IMPORTED)
            or qtype.startswith("fallback_pgx"))


def _stems_for(drug: str, predicate) -> set[str]:
    """Downloaded paper stems whose PubMed article came from a query type matching
    *predicate*. Maps that query's articles' PMIDs/DOIs (from pubmed_results.yaml) to the
    on-disk stems via each paper's {stem}_metadata.yaml. Empty when no such query ran or
    none of its articles were downloaded."""
    drug_dir = paths.find_drug_dir(slugify(drug))
    papers = drug_dir / "papers"
    rp = papers / "pubmed_results.yaml"
    if not rp.is_file():
        return set()
    try:
        data = yaml.safe_load(rp.read_text(encoding="utf-8")) or {}
    except yaml.YAMLError:
        return set()

    pmids: set[str] = set()
    dois: set[str] = set()
    for q in data.get("queries", []):
        if not predicate(q.get("type", "")):
            continue
        for a in q.get("articles") or []:
            if a.get("pmid"):
                pmids.add(str(a["pmid"]).strip())
            if a.get("doi"):
                dois.add((a["doi"] or "").strip().lower())

    stems: set[str] = set()
    for meta in papers.glob("*_metadata.yaml"):
        # OSError as well as YAMLError: in a benchmark overlay every paper file is a symlink
        # into the canonical KB, so one deleted there leaves a link glob() still returns and
        # read_text() cannot open. Catching only the parse error let that kill the drug.
        try:
            m = yaml.safe_load(meta.read_text(encoding="utf-8")) or {}
        except (yaml.YAMLError, OSError):
            continue
        pmid = str(m.get("pmid", "")).strip()
        doi = (m.get("doi") or "").strip().lower()
        if (pmid and pmid in pmids) or (doi and doi in dois):
            stems.add(meta.stem[: -len("_metadata")])
    return stems


def _population_pk_stems(drug: str) -> set[str]:
    """Stems from the population_pk query (or its fallbacks) — the PK extractor's paper set."""
    return _stems_for(drug, _is_poppk_query)


def _population_pd_stems(drug: str) -> set[str]:
    """Stems from the pkpd_modeling query — the PD extractor's paper set."""
    return _stems_for(drug, _is_poppd_query)


def _pgx_stems(drug: str) -> set[str]:
    """Stems from the pharmacogenomics query — the PGx extractor's paper set."""
    return _stems_for(drug, _is_pgx_query)


def _rejected_stems(drug: str) -> set[str]:
    """Paper stems whose PREVIOUS validate() run produced provisional_status == 'rejected'
    (read from papers/_validatev2.yaml). Used by --only-rejected to re-run the whole
    scholarv2 pipeline (screen → locate → transcribe → interpret → validate) for just those
    papers — e.g. after a scholarv2 fix — without touching the papers already accepted."""
    drug_dir = paths.find_drug_dir(slugify(drug))
    vf = drug_dir / "papers" / "_validatev2.yaml"
    if not vf.is_file():
        return set()
    try:
        data = yaml.safe_load(vf.read_text(encoding="utf-8")) or {}
    except yaml.YAMLError:
        return set()
    rejected: set[str] = set()
    for stem, rec in data.items():
        sv = (rec or {}).get("scholar_validation") or {}
        if sv.get("provisional_status") == "rejected":
            rejected.add(stem)
    return rejected


# ── 1. sources ──────────────────────────────────────────────────────────────────

def check_sources(drug: str) -> dict:
    """Read knowledgebase/drugs/drug_{drug}/sources/*.yaml into an internal dict.

    Returns {stem: parsed_yaml} for every *.yaml file found in the drug's sources/
    dir (e.g. atc, ema_medicines, drugbank, clinpgx_guidelines, combination_metadata).

    The sources/ dir is built once, up front, by pharmacolib.build_kb — it
    is NOT something this agent should generate on the fly. If it is missing or
    empty, log and exit: the caller must run build_kb (and the views) first.

    TODO: decide which source files are mandatory vs optional for PK extraction to
    proceed (e.g. require manifest.yaml / atc.yaml but tolerate a missing
    clinpgx_guidelines.yaml), and validate the parsed structure rather than just
    "did it parse".
    """
    drug_dir = paths.find_drug_dir(slugify(drug))
    sources_dir = drug_dir / "sources"

    yaml_files = sorted(sources_dir.glob("*.yaml")) if sources_dir.is_dir() else []
    if not yaml_files:
        print(f"[scholar_agent] no sources found for {drug!r} (looked in {sources_dir}).")
        print("[scholar_agent] run `python -m pharmacolib.build_kb` "
              "(and the relevant views) to pregenerate sources first.")
        return None

    records: dict = {}
    for f in yaml_files:
        try:
            records[f.stem] = yaml.safe_load(f.read_text(encoding="utf-8"))
        except yaml.YAMLError as e:
            print(f"[scholar_agent] WARNING: could not parse {f}: {e}")

    print(f"[scholar_agent] check_sources: loaded {len(records)} source file(s) "
          f"from {sources_dir}")
    return records


# ── 2. papers ───────────────────────────────────────────────────────────────────

# The canonical popPK topic group. ONE definition, used three ways: quoted verbatim in the
# fallback-query prompt so the model copies it instead of paraphrasing it away; re-appended by
# _sanitize_query when a generated query arrives without any AND group (13% of them did — the
# model dropped the filter and ran an unfiltered drug-name search); and recognised by the
# topic-presence test so a query the model DID write correctly is left alone.
_FALLBACK_TOPIC_GROUP = ('("population pharmacokinetics"[tiab] OR "compartmental model"[tiab] '
                         'OR "pharmacokinetics"[tiab] OR "clearance"[tiab] '
                         'OR "volume of distribution"[tiab])')

# Externalized to config/prompts.yaml — this literal
# stays as the fallback default so nothing breaks if the config file/key is missing. Keep it
# in step with the YAML: the rules there each answer an observed failure mode (see the
# comment above the key in prompts.yaml).
_FALLBACK_QUERY_SYSTEM = PROMPTS.get("scholar_agent", {}).get("fallback_query_system") or f"""\
You are a biomedical literature search assistant. Output ONLY a single valid \
PubMed/NCBI eSearch boolean query string using [tiab] field tags — no \
explanation, no markdown, no surrounding quotes, just the raw query on one line.

The query MUST have exactly this shape: (NAME-GROUP) AND (TOPIC-GROUP).

NAME-GROUP rules:
- At most 8 clauses, each a real name this exact drug has actually been published under: \
the generic name, its known synonyms and brand names as given, and a pre-launch code name \
(e.g. "LY355335") if one exists.
- Include a name ONLY if you are confident it is genuinely used for this drug. If you know \
no alternate names, output just the generic name — a single clause is correct and complete.
- NEVER invent names. Do not generate salt or counter-ion forms (hydrochloride, tartrate, \
mesylate...), formulations (tablet, syrup, injection), grammatical variants, or the drug \
name combined with any other word. Do not pad the list.
- No duplicate clauses.

TOPIC-GROUP: copy this exactly, unchanged:
{_FALLBACK_TOPIC_GROUP}
"""


def _pubmed_total_articles(record: dict) -> int:
    """Sum of articles across every query type in a pubmed_results.yaml record."""
    queries = (record or {}).get("queries") or []
    return sum(len(q.get("articles") or []) for q in queries)


_FIELD_TAG_RE = re.compile(r"\[(tiab|ti|ab|pt|dp|majr|mh|all fields)\]", re.IGNORECASE)


def _repair_unbalanced_quotes(query: str) -> str:
    """Fix a common LLM slip: a quoted term missing its closing quote right before a field
    tag — e.g. '"ecotoxicolog*[tiab]' instead of '"ecotoxicolog*"[tiab]'. PubMed's esearch
    does NOT error on this; it silently reinterprets the rest of the boolean expression
    (confirmed: an intended OR-chain of NOT-exclusions turned into a near-useless AND-chain
    of unrelated terms), corrupting the query's semantics with no visible failure — exactly
    what caused the bleomycin/Hall_1982 miss. Scans left to right tracking quote parity;
    inserts a closing '"' immediately before a field tag whenever a quote is still open."""
    out = []
    open_quote = False
    i = 0
    while i < len(query):
        ch = query[i]
        if ch == '"':
            open_quote = not open_quote
        elif open_quote and ch == "[" and _FIELD_TAG_RE.match(query[i:]):
            out.append('"')
            open_quote = False
        out.append(ch)
        i += 1
    return "".join(out)


# A generated query goes verbatim into an esearch GET, so its length is a hard constraint,
# not a preference. These caps exist because the model's name expansion can run away: on
# dg-B02B-1 it emitted "Bothrops atrox prothrombinase-like visualnessfullynessfullyness"[tiab]
# and kept extending the suffix for 7,739 characters, and for a gene therapy it repeated
# "AAV5 k1", "k2", "k3" ~200 times over 5,964 characters. Both came back 414 Request-URI Too
# Long, so those drugs got NO literature at all — a silent search failure, not a slow one.
_MAX_QUERY_CHARS = int(os.environ.get("PK_MAX_QUERY_CHARS", "1800") or 1800)
_MAX_QUERY_CLAUSES = int(os.environ.get("PK_MAX_QUERY_CLAUSES", "60") or 60)


def _split_top_level(text: str, sep: str) -> list[str]:
    """Split on *sep* only at paren depth 0 and outside quotes, so the boolean structure
    survives: splitting a PubMed query naively would cut inside "volume of distribution"
    or break an OR-group away from its AND."""
    parts, buf, depth, in_q, i = [], [], 0, False, 0
    up, n = text.upper(), len(sep)
    while i < len(text):
        ch = text[i]
        if ch == '"':
            in_q = not in_q
        elif not in_q and ch == "(":
            depth += 1
        elif not in_q and ch == ")":
            depth = max(0, depth - 1)
        if not in_q and depth == 0 and up[i:i + n] == sep:
            parts.append("".join(buf))
            buf = []
            i += n
            continue
        buf.append(ch)
        i += 1
    parts.append("".join(buf))
    return [p.strip() for p in parts if p.strip()]


def _trim_or_group(segment: str, drug: str) -> str:
    """Deduplicate and cap the OR-clauses of one segment, preserving order."""
    inner = segment.strip()
    wrapped = inner.startswith("(") and inner.endswith(")")
    if wrapped:
        inner = inner[1:-1].strip()

    clauses = _split_top_level(inner, " OR ")
    if len(clauses) <= 1:
        return segment

    seen, kept = set(), []
    for c in clauses:
        key = " ".join(c.lower().split())
        if key in seen:
            continue
        seen.add(key)
        kept.append(c)

    dropped_dupes = len(clauses) - len(kept)
    capped = kept[:_MAX_QUERY_CLAUSES]
    dropped_cap = len(kept) - len(capped)

    if dropped_dupes or dropped_cap:
        print(f"[scholar_agent] {drug}: fallback query OR-group trimmed — "
              f"{len(clauses)} clause(s) -> {len(capped)} "
              f"({dropped_dupes} duplicate, {dropped_cap} over the "
              f"{_MAX_QUERY_CLAUSES}-clause cap)", flush=True)

    out = " OR ".join(capped)
    return f"({out})" if wrapped else out


def _sanitize_query(query: str, drug: str = "?") -> str:
    """Bound a generated PubMed query so a degenerate expansion cannot silently kill the
    search. Trims each OR-group, then, if still too long, drops whole clauses from the
    LONGEST group first — that is the drug-name expansion, where the runaway happens; the
    topic group at the other end is short and carries the PK/PD meaning."""
    if not query:
        return query
    segments = _split_top_level(query, " AND ")
    segments = [_trim_or_group(seg, drug) for seg in segments]
    out = " AND ".join(segments)

    while len(out) > _MAX_QUERY_CHARS and segments:
        idx = max(range(len(segments)), key=lambda i: len(segments[i]))
        inner = segments[idx].strip()
        wrapped = inner.startswith("(") and inner.endswith(")")
        body = inner[1:-1].strip() if wrapped else inner
        clauses = _split_top_level(body, " OR ")
        if len(clauses) <= 1:
            break                     # nothing left to give without losing a whole concept
        clauses = clauses[:max(1, len(clauses) // 2)]
        body = " OR ".join(clauses)
        segments[idx] = f"({body})" if wrapped else body
        out = " AND ".join(segments)

    # Last resort. The clause-wise trim above is blind to one failure mode seen 66 times in
    # a week: the model runs out of output mid-clause ('... "Sulfonylurea ... isomers"[tiab'),
    # the stray quote makes _split_top_level read the whole 15k-char tail as ONE quoted
    # clause, nothing trims, and eutils answers 414 — a silent search failure. Cut at the last
    # clause boundary under the cap, rebalance, and never return anything eutils will reject.
    if len(out) > _MAX_QUERY_CHARS:
        cut = out.rfind(" OR ", 0, _MAX_QUERY_CHARS)
        head = out[:cut] if cut > 0 else out[:_MAX_QUERY_CHARS]
        if head.count('"') % 2:
            head = head[:head.rfind('"')]
            head = head[:head.rfind(" OR ")] if " OR " in head else head
        head += ")" * (head.count("(") - head.count(")"))
        print(f"[scholar_agent] {drug}: fallback query still {len(out)} chars after trimming "
              f"(unbalanced or single-clause runaway) — hard-cut to {len(head)} chars", flush=True)
        issues.note("fallback_query_cut")
        out = head.strip()
        if not _split_top_level(out, " OR ") and not _split_top_level(out, " AND "):
            print(f"[scholar_agent] {drug}: fallback query unusable after hard cut — skipping",
                  flush=True)
            issues.note("fallback_query_dropped")
            return ""

    out = _ensure_topic_group(out, drug)

    if len(out) != len(query):
        print(f"[scholar_agent] {drug}: fallback query {len(query)} -> {len(out)} chars "
              f"(cap {_MAX_QUERY_CHARS})", flush=True)
    return out


def _ensure_topic_group(query: str, drug: str) -> str:
    """Guarantee the query carries a PK topic filter — the AND group that makes it a
    pharmacokinetics search rather than an any-mention search for the drug's name.

    A 92-log audit found 244 of 1,884 executed fallback queries (13%) with no AND group at
    all: the model wrote the name group and stopped. Those ran as bare drug-name searches
    and "gained" papers with zero PK relevance (mirogabalin: +12). The prompt now asks for
    the group explicitly, but a prompt is a request; this is the guarantee. It runs LAST in
    the sanitizer so a topic group lost to the hard-cut is restored too, and it is careful
    about the char cap: if the name group alone already fills the budget, clauses are shed
    from IT to make room — the topic filter is the part that carries the search's meaning.
    """
    if not query:
        return query
    segments = _split_top_level(query, " AND ")
    if len(segments) >= 2:
        return query                        # the model wrote its own topic group; keep it
    name_group = segments[0].strip() if segments else query.strip()
    # Trim the name group until the whole thing fits under the cap. Each round halves what
    # is left, mirroring the over-length loop above, and never removes the last clause.
    joiner_len = len(" AND ") + len(_FALLBACK_TOPIC_GROUP)
    budget = _MAX_QUERY_CHARS - joiner_len
    while len(name_group) > budget:
        wrapped = name_group.startswith("(") and name_group.endswith(")")
        body = name_group[1:-1].strip() if wrapped else name_group
        clauses = _split_top_level(body, " OR ")
        if len(clauses) <= 1:
            break
        clauses = clauses[:max(1, len(clauses) // 2)]
        body = " OR ".join(clauses)
        name_group = f"({body})" if wrapped else body
    if len(name_group) > budget:
        # Clause-shedding could not make room: the group parses as ONE clause. That happens
        # when an unbalanced quote (a mid-word truncation) swallows the rest of the string as
        # a single quoted token, so _split_top_level has nothing to split. Cut at the last
        # clause boundary that fits, drop any dangling half-quoted token, and rebalance —
        # the same recovery the hard-cut above uses. The cap is a hard promise: eutils
        # rejects an over-length URI with a 414 and the search silently returns nothing.
        cut = name_group.rfind(" OR ", 0, budget)
        head = name_group[:cut] if cut > 0 else name_group[:budget]
        if head.count('"') % 2:
            head = head[:head.rfind('"')]
            head = head[:head.rfind(" OR ")] if " OR " in head else head
        head = head.strip().rstrip("(").strip()
        head += ")" * (head.count("(") - head.count(")"))
        name_group = head
    if not (name_group.startswith("(") and name_group.endswith(")")):
        name_group = f"({name_group})"
    print(f"[scholar_agent] {drug}: fallback query had NO topic group (would run as an "
          f"unfiltered drug-name search) — appended the canonical popPK topic group", flush=True)
    issues.note("fallback_query_no_topic")
    return f"{name_group} AND {_FALLBACK_TOPIC_GROUP}"


def _clean_query_response(text: str) -> str:
    """Strip code fences / wrapping quotes an LLM may add around the query string, and
    repair an unbalanced-quote slip that would otherwise silently corrupt the query."""
    t = text.strip()
    if t.startswith("```"):
        t = t.strip("`").strip()
    if (t.startswith('"') and t.endswith('"')) or (t.startswith("'") and t.endswith("'")):
        t = t[1:-1].strip()
    if t.count('"') % 2:
        repaired = _repair_unbalanced_quotes(t)
        if repaired != t:
            print(f"[scholar_agent] fallback query had an unbalanced quote — repaired "
                  f"before use (was: {t!r})")
        t = repaired
    return t


def _generate_fallback_query(drug: str, drug_dir: Path, *,
                             backend: str, model: str | None, ollama_url: str,
                             hint: str | None = None) -> str | None:
    """Ask the LLM backend for a fallback PubMed query when the standard one found 0 hits
    (or, with *hint* set, when prior papers turned out irrelevant — see *hint*).

    Gives the model the drug's known synonyms/brand names (from manifest.yaml) and asks
    it to OR those together with plausible alternate names (a paper may report the drug
    under a synonym, brand name, or a pre-launch working/code name used before the
    official generic name was assigned) ANDed with population-PK / compartmental-model
    topic terms.

    hint: extra free-text context appended to the prompt — used by
    scholar_agent_extract()'s repeat-until loop on its 2nd+ iteration to explain that
    the PREVIOUS fallback query's papers did not pan out (no PK params extracted) and
    the query should be reformulated rather than repeated.
    """
    from pharmacolib.pk.agent import make_backend, DEFAULT_MODELS, DEFAULT_VISION_MODELS

    manifest_path = drug_dir / "manifest.yaml"
    synonyms, brands = [], []
    if manifest_path.is_file():
        try:
            manifest = yaml.safe_load(manifest_path.read_text(encoding="utf-8")) or {}
            synonyms = manifest.get("synonyms") or []
            brands = manifest.get("brands") or []
        except yaml.YAMLError:
            pass

    user = (
        f"Drug (official generic name): {drug}\n"
        f"Known synonyms: {', '.join(synonyms) or '(none on file)'}\n"
        f"Known brand names: {', '.join(brands) or '(none on file)'}\n\n"
        "A standard PubMed query for this drug's pharmacokinetics/pharmacodynamics "
        "returned ZERO results. The paper(s) may report this drug under a different "
        "name — a synonym, a brand name, or a pre-launch code name used before the "
        "official generic name was assigned. Construct ONE PubMed query string of the "
        "required shape (NAME-GROUP) AND (TOPIC-GROUP), using only names you are "
        "confident are genuinely used for this drug. Output only the query string."
    )
    if hint:
        user += f"\n\nAdditional context: {hint}"

    try:
        # model may be None (backend default) — resolve it, else make_backend gets a null
        # model id and Ollama rejects the ChatRequest ("1 validation error for ChatRequest").
        backend_obj = make_backend(backend, model or DEFAULT_MODELS[backend], ollama_url)
        resp = backend_obj.complete(_FALLBACK_QUERY_SYSTEM, user)
    except Exception as e:
        print(f"[scholar_agent] WARNING: fallback query generation failed: {e}")
        return None

    query = _sanitize_query(_clean_query_response(resp), drug)
    return query or None


def _log_fallback_outcome(drug: str, results_path: Path, before: int, fallback_query: str, *,
                          backend: str, model: str | None) -> None:
    """Log that the LLM-generated fallback query was used, for later monitoring.

    1. stdout — one grep-able key=value line a monitoring script can tail/parse live:
       [scholar_agent][fallback] drug=... before=... after=... gained=... query="..."
    2. durable — a scholar_agent_fallback block patched into the drug's own
       pubmed_results.yaml (re-read AFTER fetch_pubmed's retry rewrote it, so the
       fallback metadata is added on top rather than being clobbered by it). This
       lets a monitoring script tally fallback usage/gain by globbing
       knowledgebase/drugs/*/papers/pubmed_results.yaml at any later time, with no
       run log required.
    """
    try:
        record = yaml.safe_load(results_path.read_text(encoding="utf-8")) or {}
    except yaml.YAMLError:
        record = {}
    after = _pubmed_total_articles(record)
    gained = after - before

    print(f"[scholar_agent][fallback] drug={drug} before={before} after={after} "
          f"gained={gained} backend={backend} model={model or 'default'} "
          f"query={fallback_query!r}")

    record["scholar_agent_fallback"] = {
        "used": True,
        "query": fallback_query,
        "backend": backend,
        "model": model,
        "before_articles": before,
        "after_articles": after,
        "gained_articles": gained,
        "generated_at": datetime.now(timezone.utc).isoformat(),
    }
    results_path.write_text(yaml.safe_dump(record, allow_unicode=True, sort_keys=False,
                                           default_flow_style=False), encoding="utf-8")


# A standard fetch returning this many articles or fewer is treated as "too few" and
# triggers the LLM fallback requery (the drug may be reported under a synonym/brand/
# working name the standard query misses). 0 alone is not enough — 1-2 hits often means
# the main name didn't catch the relevant literature.
_LOW_RESULTS_THRESHOLD = THRESHOLDS.get("low_results_threshold", 2)


def _reformulated_query(drug: str, drug_dir: Path, *, backend: str, model: str | None,
                        ollama_url: str | None, screen_threshold: int = 5) -> str | None:
    """The LLM's reformulated PubMed query for *drug*, steered by the reasons earlier papers
    were judged irrelevant (as check_papers' forced requery does). None when it gives none."""
    reasons = _irrelevance_reasons(drug, screen_threshold)
    hint = ("The standard queries are exhausted and too few of their papers report "
            "population pharmacokinetics of this drug.")
    if reasons:
        hint += ("\nPapers were judged NOT relevant for these reasons:\n- "
                 + "\n- ".join(reasons)
                 + "\nReformulate the query to avoid these failure modes — e.g. other names "
                   "of the substance, exclude reviews, and exclude studies where the drug is "
                   "only a comparator/covariate.")
    return _generate_fallback_query(
        drug, drug_dir, backend=backend, model=model,
        ollama_url=ollama_url or ollama_host(),
        hint=hint)


def page_if_few_relevant(drug: str, papers_dir: Path, *, ncbi_key: str | None = None,
                         s2_key: str | None = None, backend: str | None = None,
                         model: str | None = None, ollama_url: str | None = None,
                         skip_stems: set | None = None, skip_known: bool = False) -> dict:
    """Fetch further PubMed pages while the drug's popPK paper set holds fewer than
    min_relevant_papers relevant papers (thresholds.yaml; literature.paging decides and
    triages the new titles/abstracts), then download what they added. Replaces
    widen_if_low_fulltext, which re-fetched at 30 per query when a drug had < 5 PDFs: the
    trigger is now the relevant count, not the PDF count, and it pages instead of re-listing.
    Never raises: a paging failure leaves the papers already listed as they are."""
    if os.environ.get("PK_CACHED_PAPERS_ONLY", "").strip() in ("1", "true", "yes"):
        return {"stop": "cached_only"}
    try:
        from pharmacolib.literature import paging
        kw = dict(backend=backend, model=model, ollama_url=ollama_url, ncbi_key=ncbi_key)
        res = paging.ensure_relevant(papers_dir.parent, **kw)
        # PubMed has nothing further for the queries as built: ask once for a reformulated
        # query (synonyms, brands, working names — steered by the stored irrelevance reasons)
        # and page it like the others. fetch_pubmed runs its fallback query only when a
        # primary query found nothing, so without this a drug with 23 mostly irrelevant hits
        # never got one.
        if (res.get("stop") == "exhausted" and not res.get("reformulated")
                and (res.get("relevant_after") or 0) < res.get("min_relevant", 0)):
            query = _reformulated_query(drug, papers_dir.parent, backend=backend or DEFAULT_BACKEND,
                                        model=model, ollama_url=ollama_url)
            if query:
                from pharmacolib.literature.fetch_pubmed import add_query
                new = add_query(papers_dir.parent, "fallback_custom", query, ncbi_key=ncbi_key)
                res2 = paging.ensure_relevant(papers_dir.parent, **kw)
                res = {**res2, "relevant_before": res.get("relevant_before"),
                       "pages": res.get("pages", 0) + res2.get("pages", 0),
                       "new_articles": res.get("new_articles", 0) + len(new)
                       + res2.get("new_articles", 0), "reformulated_query": query}
    except Exception as e:
        print(f"[scholar_agent] paging: {drug!r} failed ({type(e).__name__}: {e}) — "
              f"papers already listed kept")
        return {"stop": f"error: {type(e).__name__}"}
    if res.get("new_articles"):
        from pharmacolib.literature.download import download
        from pharmacolib.literature.triage_gate import triage_before_download
        triage_before_download(drug, backend=backend, model=model, ollama_url=ollama_url)
        download(drug=drug, s2_key=s2_key, skip_stems=skip_stems or None, skip_known=skip_known)
    return res


def _irrelevant_stems(drug: str, threshold: int = 5) -> set[str]:
    """Paper stems not to re-download: pruned as irrelevant, or scored popPK-IRRELEVANT
    (score < threshold) in papers/_pk_relevance.yaml and not kept by the PD or PGx relevance
    screen (download._relevance_skip_stems, the one rule)."""
    from pharmacolib.literature.download import _relevance_skip_stems
    drug_dir = paths.find_drug_dir(slugify(drug))
    return _relevance_skip_stems(drug_dir / "papers", threshold)


def _irrelevance_reasons(drug: str, threshold: int = 5, max_n: int = 8) -> list[str]:
    """Distinct one-line reasons a previous run gave for scoring papers popPK-irrelevant
    (from papers/_pk_relevance.yaml). Fed into the fallback-query prompt so the requery
    reformulates around the actual failure modes (wrong drug/isomer, reviews, covariate-
    only mentions, in-vitro, …) instead of blindly repeating."""
    drug_dir = paths.find_drug_dir(slugify(drug))
    rp = drug_dir / "papers" / "_pk_relevance.yaml"
    if not rp.is_file():
        return []
    try:
        data = yaml.safe_load(rp.read_text(encoding="utf-8")) or {}
    except yaml.YAMLError:
        return []
    seen, reasons = set(), []
    for e in data.values():
        if not (isinstance(e, dict) and int(e.get("score", 0)) < threshold):
            continue
        r = (e.get("reason") or "").strip()
        key = r.lower()[:80]
        if r and key not in seen:
            seen.add(key)
            reasons.append(r)
        if len(reasons) >= max_n:
            break
    return reasons


_WANTED_FILE = "_wanted_pdfs.yaml"
_WANTED_NOTE = (
    "Papers judged likely to contain EXTRACTABLE PK/PD/PGx data whose full-text PDF was NOT "
    "downloaded (paywalled / no Open-Access / resolver blocked). `domain` tags the target "
    "extractor (poppk | pd | pgx). Metadata-only papers never reach the full-text screen, so "
    "this queue is where they surface. Fetch each manually (institutional access), drop the "
    "PDF into this papers/ dir as {stem}.pdf, and re-run scholar_agent to extract from it.")


def _load_wanted(pdir: Path) -> dict:
    """Existing _wanted_pdfs.yaml as {stem: entry}. Legacy entries (pre-domain format) are
    migrated to domain='poppk' (the old file only held popPK-relevant papers)."""
    p = pdir / _WANTED_FILE
    if not p.is_file():
        return {}
    try:
        d = yaml.safe_load(p.read_text(encoding="utf-8")) or {}
    except yaml.YAMLError:
        return {}
    out = {}
    for e in (d.get("papers") or []):
        if isinstance(e, dict) and e.get("stem"):
            e.setdefault("domain", "poppk")
            out[e["stem"]] = e
    return out


def _save_wanted(pdir: Path, drug: str, by_stem: dict) -> None:
    """Write the merged wanted-PDF queue (or delete it when empty)."""
    out = pdir / _WANTED_FILE
    if not by_stem:
        if out.is_file():
            out.unlink()
        return
    papers = sorted(by_stem.values(),
                    key=lambda w: (-int(w.get("relevance_score", 0)), str(w.get("stem", ""))))
    pdir.mkdir(parents=True, exist_ok=True)
    out.write_text(yaml.safe_dump({
        "drug": drug,
        "generated_at": datetime.now(timezone.utc).isoformat(),
        "note": _WANTED_NOTE,
        "papers": papers,
    }, allow_unicode=True, sort_keys=False), encoding="utf-8")


def prune_wanted_pdfs(drug: str) -> int:
    """Drop any _wanted_pdfs.yaml entry whose PDF now exists on disk.

    _write_wanted_pdfs()/_queue_wanted_from_metadata() each only refresh the domain(s) they
    own (poppk / pd+pgx respectively), and only when THEY happen to run again for this drug —
    a paper fetched by a DIFFERENT route in the meantime (fetch_wanted.py's resolver, a
    separate `download()` run with different env vars, or a PDF dropped in manually per the
    queue's own instructions) leaves its entry stale until something re-touches that specific
    domain. This is a domain-agnostic sync: call it any time to bring the queue back in line
    with what's actually on disk, independent of which pipeline stages ran. Returns the
    number of entries removed."""
    drug_dir = paths.find_drug_dir(slugify(drug))
    pdir = drug_dir / "papers"
    by_stem = _load_wanted(pdir)
    if not by_stem:
        return 0
    still_wanted = {s: e for s, e in by_stem.items() if not (pdir / f"{s}.pdf").is_file()}
    removed = len(by_stem) - len(still_wanted)
    if removed:
        _save_wanted(pdir, drug, still_wanted)
        entry_word = "entry now has" if removed == 1 else "entries now have"
        print(f"{_ts()} [scholar_agent] {drug}: {removed} {_WANTED_FILE} {entry_word} a "
              f"PDF on disk — removed from the manual-fetch queue", flush=True)
    return removed


def _article_stem(a: dict) -> str:
    """Paper stem '{FirstAuthorSurname}_{year}' from a pubmed-shaped article (authors is a
    '; '-joined string) — matches literature.download._stem."""
    first = str(a.get("authors") or "unknown").split(";")[0].strip().split()
    surname = re.sub(r"[^\w-]", "", first[0]) if first else "unknown"
    year = re.sub(r"\D", "", str(a.get("year") or "")) or "0000"
    return f"{surname or 'unknown'}_{year}"


# High-probability-extractable signals scored from a paper's title+abstract (metadata only).
_PGX_GENE_RE = re.compile(
    r"\b(CYP\d[A-Z]?\d*\*?\w*|SLCO1B1|SLC\d+[A-Z]\d+|ABC[BCG]\d+|UGT\d[A-Z]\d+|TPMT|DPYD|NAT2|"
    r"VKORC1|COMT|G6PD|NUDT15|POR|HLA-[ABC]\*?\d+)\b", re.IGNORECASE)
_PGX_CTX_RE = re.compile(r"genotyp|polymorphism|\ballele|pharmacogen|variant|carrier|diplotype|"
                         r"metaboli[sz]er|\*\d", re.IGNORECASE)
_PK_CTX_RE = re.compile(r"pharmacokinet|clearance|\bAUC\b|\bC ?max\b|exposure|plasma concentration|"
                        r"half-?life|\bCL/?F?\b|volume of distribution|\bPK\b", re.IGNORECASE)
_PD_MODEL_RE = re.compile(r"\bE ?max\b|\bEC ?50\b|\bIC ?50\b|exposure[- ]response|PK[/-]PD|PKPD|"
                          r"pharmacodynamic model|concentration[- ]effect|indirect response|"
                          r"effect compartment|sigmoid|turnover model|\bE-R\b", re.IGNORECASE)
_REVIEW_RE = re.compile(r"\breview\b|\bguideline\b|\bmeta-analysis\b|\beditorial\b", re.IGNORECASE)

# OFF-TARGET signals: the drug is present but is NOT the subject of the EC50/IC50/gene hit —
# it is a disease-MODEL inducer ('bleomycin-induced fibrosis'), the potency belongs to OTHER
# compounds in a med-chem synthesis/screen ('SIRT2 inhibitors ... spin-off', 'discovery of
# derivatives'), the paper is a cancer cell-line cytotoxicity / genomics screen, or it is a
# method/tool paper. Every bleomycin PD 'wanted' entry was one of these — a bare EC50/IC50
# keyword scored +4 with nothing checking that bleomycin was the studied agent. Tokens are kept
# specific (synthesis/design med-chem, not the drug-class word 'inhibitor'; no 'assay'/
# 'radiation') so legit exposure-response and radiopharmaceutical-PK papers are NOT penalised.
_OFF_TARGET_RE = re.compile(
    r"-induced\b|\b(mouse|murine|rat|hamster|mice|rodent|animal|in[\s-]?vivo)[\s-]{0,4}model\b|"
    r"\bmodel of\b|induced\s+(pulmonary\s+|lung\s+)?(fibrosis|injury|inflammation)|"
    r"\b(derivatives?|analogu?es?|spin-?off|structure[-\s]activity|\bSAR\b|rational design|"
    r"synthesi[sz]\w*|scaffold|lead compound|discovery of|de novo design)\b|"
    r"\b(cell lines?|gene signature|drug-?target\w*|targeting genes|prognos\w+|lymphoblast|"
    r"cytotoxic\w*|susceptibilit\w+|alkylating|cross-?linking|anticancer|adenocarcinoma|"
    r"sensiti\w+ (to|of|in))\b|"
    r"\b(novel method|toxicity assessment|toxicolog\w+|respirometr\w+|promising tool|"
    r"screening (platform|method|assay))\b",
    re.IGNORECASE)
_OFF_TARGET_PENALTY = 4          # enough to sink a bare single-keyword (+4) match below threshold


def _off_target_penalty(text: str) -> int:
    """A negative score when the drug is only a model-inducer / med-chem-screen tool / cytotox
    or genomics subject / method-paper mention, not the studied agent — see _OFF_TARGET_RE."""
    return _OFF_TARGET_PENALTY if _OFF_TARGET_RE.search(text or "") else 0


def _score_pgx_extractable(text: str) -> tuple[int, list[str]]:
    """Heuristic 'this paper likely has a fitted genotype→PK/PD effect' score from title+abstract."""
    score, matched = 0, []
    g = _PGX_GENE_RE.search(text)
    if g:
        score += 4
        matched.append(g.group(0))
    if _PGX_CTX_RE.search(text):
        score += 1
    if _PK_CTX_RE.search(text):
        score += 3
        matched.append("PK/PD-context")
    if _REVIEW_RE.search(text) and not _PK_CTX_RE.search(text):
        score -= 4
    score -= _off_target_penalty(text)      # drug is a model-inducer / med-chem-screen subject
    return score, matched


def _score_pd_extractable(text: str) -> tuple[int, list[str]]:
    """Heuristic 'this paper likely has a fitted popPD/exposure-response model' score."""
    score, matched = 0, []
    m = _PD_MODEL_RE.search(text)
    if m:
        score += 4
        matched.append(re.sub(r"\s+", "", m.group(0)))
    if _PK_CTX_RE.search(text):
        score += 1
    if _REVIEW_RE.search(text):
        score -= 3
    score -= _off_target_penalty(text)      # bleomycin-induced-model / med-chem-screen / cytotox tool
    return score, matched


_PGX_QTYPES = ("pharmacogenomics", "pgx_poppk", "pgx_pk_effect", "clinpgx_citations")
_PD_QTYPES = ("pkpd_modeling", "pd_effect")


def _wanted_entry_from_article(a: dict, domain: str, score: int, matched: list[str]) -> dict:
    doi = (a.get("doi") or "").strip()
    return {
        "stem": _article_stem(a), "domain": domain,
        "title": a.get("title", ""), "authors": a.get("authors", ""),
        "year": str(a.get("year", "")), "journal": a.get("journal", ""),
        "doi": doi, "pmid": str(a.get("pmid", "")),
        "relevance_score": int(score), "matched": matched,
        "reason": f"metadata signals extractable {domain.upper()} data ({', '.join(matched)})",
        "pubmed_url": a.get("pubmed_url", "") or (f"https://www.ncbi.nlm.nih.gov/pubmed/{a.get('pmid')}"
                                                 if a.get("pmid") else ""),
        "doi_url": f"https://doi.org/{doi}" if doi else "",
    }


def _queue_wanted_from_metadata(drug: str,
                                pgx_threshold: int = THRESHOLDS.get("pgx_threshold", 5),
                                pd_threshold: int = THRESHOLDS.get("pd_threshold", 4)) -> int:
    """Queue high-probability PD/PGx papers that were NOT downloaded, scored from their PubMed
    title+abstract (in pubmed_results.yaml). These metadata-only papers never reach the
    full-text screen, so this is the only place a paywalled, clearly-relevant paper (e.g.
    'Impact of CYP3A5 genotype on tolvaptan pharmacokinetics') surfaces for manual fetch.
    Merges into _wanted_pdfs.yaml, owning the 'pd'/'pgx' domains. Returns the count added."""
    drug_dir = paths.find_drug_dir(slugify(drug))
    pdir = drug_dir / "papers"
    rp = pdir / "pubmed_results.yaml"
    if not rp.is_file():
        return 0
    try:
        record = yaml.safe_load(rp.read_text(encoding="utf-8")) or {}
    except yaml.YAMLError:
        return 0

    by_stem = _load_wanted(pdir)
    by_stem = {s: e for s, e in by_stem.items() if e.get("domain") not in ("pd", "pgx")}
    added = 0
    for q in record.get("queries", []):
        qt = q.get("type", "")
        if qt in _PGX_QTYPES or qt.startswith("fallback_pgx"):
            domain, scorer, thr = "pgx", _score_pgx_extractable, pgx_threshold
        elif qt in _PD_QTYPES or qt.startswith("fallback_pd"):
            domain, scorer, thr = "pd", _score_pd_extractable, pd_threshold
        else:
            continue
        for a in (q.get("articles") or []):
            stem = _article_stem(a)
            if (pdir / f"{stem}.pdf").is_file():
                continue                              # already have full text
            text = f"{a.get('title', '')} {a.get('abstract', '')}"
            score, matched = scorer(text)
            if score < thr:
                continue
            # keep the higher-scoring domain if a stem already queued this pass
            prev = by_stem.get(stem)
            if prev and int(prev.get("relevance_score", 0)) >= score:
                continue
            by_stem[stem] = _wanted_entry_from_article(a, domain, score, matched)
            added += 1
    _save_wanted(pdir, drug, by_stem)
    if added:
        n_pgx = sum(1 for e in by_stem.values() if e.get("domain") == "pgx")
        n_pd = sum(1 for e in by_stem.values() if e.get("domain") == "pd")
        print(f"{_ts()} [scholar_agent] {drug}: queued {added} un-downloaded high-probability "
              f"PD/PGx paper(s) → {_WANTED_FILE} (pgx={n_pgx} pd={n_pd})", flush=True)
        # Act on the queue instead of only writing it. These are the papers the screen judged
        # most likely to carry parameters, and until now nothing consumed the file: 422 papers
        # were queued across the dg-B01A groups and none was ever fetched. fetch_wanted goes
        # through the ordinary OA chain, so it needs no resolver configured; a failure there is
        # not worth losing the run over, hence the guard.
        if os.environ.get("PK_FETCH_WANTED", "1").strip().lower() not in {"0", "false", "no", "off"}:
            try:
                from pharmacolib.literature.fetch_wanted import fetch_wanted
                fetch_wanted(drug)
            except Exception as e:
                print(f"{_ts()} [scholar_agent] {drug}: fetch_wanted failed "
                      f"({type(e).__name__}: {e}) — queue left for a later pass", flush=True)
    return added


def _write_wanted_pdfs(drug: str, relevant: set[str], threshold: int) -> int:
    """Queue popPK-RELEVANT papers (abstract scored >= threshold) whose full-text PDF is NOT on
    disk — likely paywalled / resolver-blocked. Merges into _wanted_pdfs.yaml, owning the
    'poppk' domain (preserving any pd/pgx entries). Returns the number queued."""
    drug_dir = paths.find_drug_dir(slugify(drug))
    pdir = drug_dir / "papers"

    rel: dict = {}
    rp = pdir / "_pk_relevance.yaml"
    if rp.is_file():
        try:
            rel = yaml.safe_load(rp.read_text(encoding="utf-8")) or {}
        except yaml.YAMLError:
            rel = {}

    by_stem = _load_wanted(pdir)
    by_stem = {s: e for s, e in by_stem.items() if e.get("domain") != "poppk"}
    n = 0
    for stem in sorted(relevant):
        if (pdir / f"{stem}.pdf").is_file():
            continue                                  # full text already downloaded
        meta = {}
        mp = pdir / f"{stem}_metadata.yaml"
        if mp.is_file():
            try:
                meta = yaml.safe_load(mp.read_text(encoding="utf-8")) or {}
            except yaml.YAMLError:
                meta = {}
        e = rel.get(stem) if isinstance(rel.get(stem), dict) else {}
        doi = (meta.get("doi") or "").strip()
        by_stem[stem] = {
            "stem": stem, "domain": "poppk",
            "title": meta.get("title", ""), "authors": meta.get("authors", ""),
            "year": str(meta.get("year", "")), "journal": meta.get("journal", ""),
            "doi": doi, "pmid": str(meta.get("pmid", "")),
            "relevance_score": int((e or {}).get("score", 0)),
            "reason": (e or {}).get("reason", "") or "popPK-relevant (full-text screen)",
            "pubmed_url": meta.get("pubmed_url", ""),
            "doi_url": f"https://doi.org/{doi}" if doi else "",
        }
        n += 1
    _save_wanted(pdir, drug, by_stem)
    if n:
        print(f"{_ts()} [scholar_agent] {drug}: {n} popPK-relevant paper(s) missing full-text "
              f"PDF → {_WANTED_FILE} (paywall fetch queue)", flush=True)
    return n


def check_papers(drug: str, *, ncbi_key: str | None = None, s2_key: str | None = None,
                 max_results: int = DEFAULT_MAX_RESULTS, backend: str = DEFAULT_BACKEND,
                 model: str | None = None,
                 ollama_url: str = ollama_host(),
                 force_requery: bool = False, hint: str | None = None,
                 screen_threshold: int = 5,
                 ) -> Path:
    """Ensure knowledgebase/drugs/drug_{drug}/papers/ has at least one paper.

    If the papers/ dir is missing or empty, fetches PubMed hits for this drug
    (literature.fetch_pubmed) and then downloads full text / abstracts
    (literature.download), both scoped to this single drug.

    If the standard fetch_pubmed() call finds few articles (<= _LOW_RESULTS_THRESHOLD,
    i.e. 0, 1 or 2) across every query, asks the LLM backend to propose a fallback
    PubMed query (covering synonyms/brand names/working names the drug may be reported
    under) and re-runs fetch_pubmed() once more with that query as fallback_query= —
    see fetch_pubmed.py's fallback_query precedence: it replaces the constructed query
    and no other fallback is run.

    force_requery: bypass the "papers already exist" early-return AND the "too few
    articles" gate — always (re)generate a fallback query and re-fetch. Used by
    scholar_agent_extract()'s repeat-until loop on its 2nd+ iteration, when papers
    exist but turned out irrelevant (no PK params extracted from them), to force a
    reformulated query rather than silently keeping the same, unhelpful papers.
    hint: extra context passed to _generate_fallback_query() explaining WHY a
    requery is being forced (e.g. "previous papers were not PK-relevant"); ignored
    unless force_requery is True or the standard query found 0 articles.

    TODO: distinguish "no papers because PubMed had nothing" from "no papers
    because fetch/download failed" (currently both just leave the dir empty);
    consider --retry-empty / --force passthrough.
    """
    drug_dir = paths.find_drug_dir(slugify(drug))
    papers_dir = drug_dir / "papers"

    existing = list(papers_dir.glob("*.pdf")) + list(papers_dir.glob("*_abstract.txt")) \
        if papers_dir.is_dir() else []
    if existing and not force_requery:
        print(f"[scholar_agent] check_papers: {len(existing)} paper(s) already in {papers_dir}")
        page_if_few_relevant(drug, papers_dir, ncbi_key=ncbi_key, s2_key=s2_key,
                             backend=backend, model=model, ollama_url=ollama_url,
                             skip_stems=_irrelevant_stems(drug, screen_threshold))
        return papers_dir

    from pharmacolib.literature.fetch_pubmed import fetch_pubmed
    from pharmacolib.literature.download import download

    results_path = papers_dir / "pubmed_results.yaml"
    if force_requery and existing:
        print(f"[scholar_agent] check_papers: {len(existing)} paper(s) already in "
              f"{papers_dir} but forcing a requery ({hint or 'no hint given'})")
        record = {}
        if results_path.is_file():
            try:
                record = yaml.safe_load(results_path.read_text(encoding="utf-8")) or {}
            except yaml.YAMLError:
                record = {}
        before = _pubmed_total_articles(record)
    else:
        print(f"[scholar_agent] check_papers: no papers for {drug!r} yet — fetching")
        # pgx=True also runs the pharmacogenomics query so the PD (pkpd_modeling) and PGx
        # (pharmacogenomics) extractors have their own downloaded paper sets, not just PK's.
        fetch_pubmed(drug=drug, ncbi_key=ncbi_key, max_results=max_results, pgx=True)
        record = {}
        if results_path.is_file():
            try:
                record = yaml.safe_load(results_path.read_text(encoding="utf-8")) or {}
            except yaml.YAMLError:
                record = {}
        before = _pubmed_total_articles(record)

    if force_requery or before <= _LOW_RESULTS_THRESHOLD:
        if not force_requery:
            print(f"[scholar_agent] check_papers: standard query found only {before} "
                  f"article(s) (<= {_LOW_RESULTS_THRESHOLD}) for {drug!r} — asking "
                  f"{backend} for a fallback query")
        # Fold the previous run's stored irrelevance reasons into the hint so the requery
        # is reformulated around the actual failure modes, not blindly repeated.
        reasons = _irrelevance_reasons(drug, screen_threshold)
        eff_hint = hint
        if reasons:
            reason_block = ("The previous query's papers were judged NOT relevant to "
                            "population pharmacokinetics of this drug for these reasons:\n- "
                            + "\n- ".join(reasons)
                            + "\nReformulate the query to avoid these failure modes — e.g. "
                              "disambiguate the exact substance/isomer, exclude review "
                              "articles, and exclude studies where the drug is only a "
                              "comparator/covariate.")
            eff_hint = f"{hint}\n\n{reason_block}" if hint else reason_block
            print(f"[scholar_agent] check_papers: using {len(reasons)} stored "
                  f"irrelevance reason(s) to steer the requery")
        fallback_query = _generate_fallback_query(
            drug, drug_dir, backend=backend, model=model, ollama_url=ollama_url, hint=eff_hint)
        if fallback_query:
            print(f"[scholar_agent] check_papers: retrying with fallback query: "
                  f"{fallback_query}")
            fetch_pubmed(drug=drug, ncbi_key=ncbi_key, max_results=max_results,
                        force=True, fallback_query=fallback_query, pgx=True)
            _log_fallback_outcome(drug, results_path, before, fallback_query,
                                  backend=backend, model=model)
        else:
            print("[scholar_agent] check_papers: no fallback query generated — skipping retry")

    # Add ClinPGx/PharmGKB guideline-cited primary papers (curated PGx evidence, mostly
    # disjoint from the PubMed hits) to pubmed_results.yaml before downloading, so their full
    # text is fetched alongside the query results. No extra API cost (PMIDs already on disk).
    try:
        from pharmacolib.literature.clinpgx_citations import inject_clinpgx_citations
        inject_clinpgx_citations(drug)
    except Exception as e:
        print(f"[scholar_agent] check_papers: clinpgx citation injection skipped "
              f"({type(e).__name__}: {e})")

    # Skip re-downloading papers a previous run scored popPK-irrelevant (they may have
    # been pruned/deleted since) — avoids the re-download → re-extract → re-screen loop.
    skip = _irrelevant_stems(drug, screen_threshold)
    if skip:
        print(f"[scholar_agent] check_papers: skipping {len(skip)} known-irrelevant "
              f"paper(s) from download (prior relevance screen)")
    # score the listed papers' titles/abstracts first: download leaves out the clearly
    # irrelevant ones (literature.triage_gate)
    from pharmacolib.literature.triage_gate import triage_before_download
    triage_before_download(drug, backend=backend, model=model, ollama_url=ollama_url)
    download(drug=drug, s2_key=s2_key, skip_stems=skip or None)
    page_if_few_relevant(drug, papers_dir, ncbi_key=ncbi_key, s2_key=s2_key,
                         backend=backend, model=model, ollama_url=ollama_url, skip_stems=skip)

    # Surface high-probability PD/PGx papers that download couldn't fetch (paywalled / no OA)
    # into the wanted-PDF queue — these metadata-only papers never reach the full-text screen.
    try:
        _queue_wanted_from_metadata(drug)
    except Exception as e:
        print(f"[scholar_agent] check_papers: wanted-PDF metadata queue skipped "
              f"({type(e).__name__}: {e})")

    papers_dir.mkdir(parents=True, exist_ok=True)
    return papers_dir


def refresh_papers(drug: str, *, ncbi_key: str | None = None, s2_key: str | None = None,
                   max_results: int = DEFAULT_MAX_RESULTS, dry_run: bool = False,
                   redownload: bool = False, cached_only: bool = False) -> Path:
    """Force step 2 from scratch: re-fetch PubMed, re-download, prune everything else.

    Unlike check_papers() (which is gated on "papers already exist"), this always:
      1. fetch_pubmed(force=True, pgx=True) — rewrite papers/pubmed_results.yaml, RE-SENDING
                                    all three queries (population_pk, pkpd_modeling,
                                    pharmacogenomics) so the PK, PD and PGx paper sets are
                                    all refreshed.
      2. download()               — download newly-listed PDFs. By default skips PDFs already
                                    on disk but still retries not-yet-exhausted metadata-only
                                    records (real network calls); with *redownload* it passes
                                    force=True to retry EVERY source for EVERY paper (PK/PD/
                                    PGx), ignoring the per-paper failed-source memory; with
                                    *cached_only* it does the opposite — skip_known=True skips
                                    EVERY already-logged article (PDF or metadata-only) with NO
                                    network calls at all, so only genuinely new articles the
                                    requery surfaced get a download attempt. This is what makes
                                    a refresh cheap: re-fetching PubMed is fast (a few requests
                                    at the NCBI rate limit), it's re-chasing already-attempted
                                    metadata-only papers against 4+ OA sources each that's slow
                                    across a large batch. Downstream extraction (GROBID/JATS
                                    text, tables, vision charts) already reuses its own on-disk
                                    cache regardless of this flag — untouched either way.
      3. download(prune=True)     — delete any PDF/metadata whose PMID/DOI is no
                                    longer in the freshly-written pubmed_results.yaml.

    Intended as a standalone refresh: realign the on-disk papers/ corpus with the
    current PubMed query, dropping stale leftovers from earlier/broader queries.

    dry_run: only affects the prune step (report what would be removed without
    deleting); the fetch + download still run. redownload and cached_only are
    mutually exclusive in intent (full retry vs. no retry) — redownload wins if both given.
    """
    drug_dir = paths.find_drug_dir(slugify(drug))
    papers_dir = drug_dir / "papers"

    from pharmacolib.literature.fetch_pubmed import fetch_pubmed
    from pharmacolib.literature.download import download

    print(f"[scholar_agent] refresh_papers: re-fetching PubMed for {drug!r} "
          f"(max_results={max_results}, force, all query types)")
    fetch_pubmed(drug=drug, ncbi_key=ncbi_key, max_results=max_results, force=True, pgx=True)

    mode = ("force re-download all PK/PD/PGx" if redownload
            else "cached only — new articles only, no re-chasing" if cached_only
            else "skip already downloaded")
    print(f"[scholar_agent] refresh_papers: downloading listed papers for {drug!r} ({mode})")
    if not redownload:          # a --redownload retries everything; the gate does not apply
        from pharmacolib.literature.triage_gate import triage_before_download
        triage_before_download(drug)
    download(drug=drug, s2_key=s2_key, force=redownload,
             skip_known=cached_only and not redownload)
    page_if_few_relevant(drug, papers_dir, ncbi_key=ncbi_key, s2_key=s2_key,
                         skip_known=cached_only and not redownload)

    print(f"[scholar_agent] refresh_papers: pruning papers not in pubmed_results.yaml"
          f"{' (dry-run)' if dry_run else ''}")
    stats = download(drug=drug, prune=True, dry_run=dry_run)
    print(f"[scholar_agent] refresh_papers: prune {stats}")

    papers_dir.mkdir(parents=True, exist_ok=True)
    return papers_dir


# ── 3. extracted (text / figures / tables / charts) ─────────────────────────────

def check_extracted(drug: str, *, grobid_url: str = GROBID_DEFAULT_URL,
                    vision_backend: str = DEFAULT_BACKEND, ollama_url: str | None = None,
                    ollama_model: str | None = None, table_method: str = "tei",
                    force: bool = False, only_stems: set[str] | None = None,
                    charts: bool = True) -> Path:
    """Ensure knowledgebase/drugs/drug_{drug}/extracted/ has text/figure/table/chart
    artifacts, via the existing extract.run.extract_documents() batch pipeline.

    *only_stems*, when given (by the popPK-relevance pre-screen), restricts the
    expensive figure/table/chart extraction to those papers — irrelevant papers are
    skipped.

    TODO: per-artifact-kind checks (text vs figures vs tables vs charts) instead of
    delegating the "is it there" decision entirely to extract_documents(); surface
    its per-drug stats dict to the caller for logging/decisions.
    """
    from pharmacolib.extract.run import extract_documents, OLLAMA_DEFAULT_URL, OLLAMA_DEFAULT_MODEL

    drug_dir = paths.find_drug_dir(slugify(drug))
    extracted_dir = drug_dir / "extracted"

    print(f"[scholar_agent] check_extracted: running extract_documents for {drug!r}"
          + (f" ({len(only_stems)} relevant paper(s))" if only_stems is not None else ""))
    extract_documents(
        drug=drug,
        force=force,
        grobid_url=grobid_url,
        table_method=table_method,
        vision_backend=vision_backend,
        ollama_url=ollama_url or OLLAMA_DEFAULT_URL,
        ollama_model=ollama_model or OLLAMA_DEFAULT_MODEL,
        only_stems=only_stems,
        charts=charts,               # False = reuse cached chart_data only, no vision digitisation
    )
    return extracted_dir


# ── 4. PK parameters ─────────────────────────────────────────────────────────────

def extract_pk_params(drug: str, *, rounds: int = 1, min_gain: float = 0.5,
                      out_dir: str | None = None, only_stems: set[str] | None = None,
                      **extract_full_kwargs) -> dict:
    """Run the PK-parameter extraction/comparison agent (pk.agent.agent_extract).

    Off-target scoping: a PubMed popPK query for {drug} can return papers that only
    MENTION it while modelling a different drug (e.g. a paper on omeprazole that uses a
    13C-urea breath test). The extraction engine (pk.refine.extract_records_from_text)
    guards against this — its prompt extracts ONLY when {drug} is the SUBJECT of the
    popPK analysis and emits a subject_drug field, and parse_text_records() drops any
    record whose subject_drug isn't {drug} (or one of its manifest synonyms/brands).
    So no PK params are extracted for related/mentioned drugs.

    TODO: this currently just forwards to agent_extract() as-is. Once the earlier
    stages report richer status (e.g. which papers are new since the last run),
    use that here to skip already-good sources outright instead of letting
    agent_extract's own quality-gated overwrite logic decide every time.
    """
    from pharmacolib.pk.agent import agent_extract

    print(f"[scholar_agent] extract_pk_params: running agent_extract for {drug!r}")
    if only_stems is not None:
        extract_full_kwargs["only_stems"] = only_stems
    return agent_extract(drug, rounds=rounds, min_gain=min_gain, out_dir=out_dir,
                         **extract_full_kwargs)


# ── orchestration ────────────────────────────────────────────────────────────────

# Domain → (validate cache filename, wrapper key holding provisional_status). Same three
# closed-form validate() outputs scholarv2/scholarpd/scholarpgx each already produce
# per-paper/per-effect — read straight from disk rather than re-deriving, so this reflects
# whatever the run actually persisted (including a resumed/cached run that skipped stages).
_DOMAIN_VALIDATE = {
    "popPK": ("_validatev2.yaml", "scholar_validation"),
    "PD": ("_validatepd.yaml", "pd_validation"),
    "PGx": ("_validatepgx.yaml", "pgx_validation"),
}


def _status_counts(pdir: Path, fname: str, wrapper_key: str) -> dict:
    """{'extracted','rejected','other'} tally of provisional_status values in one domain's
    validate cache. 'other' covers needs_review/route_to_review/evidence_only/
    guideline_estimate/etc — everything that is neither a clean accept nor a clean reject."""
    counts = {"extracted": 0, "rejected": 0, "other": 0}
    path = pdir / fname
    if not path.is_file():
        return counts
    try:
        data = yaml.safe_load(path.read_text(encoding="utf-8")) or {}
    except yaml.YAMLError:
        return counts
    for v in data.values():
        if not isinstance(v, dict):
            continue
        status = (v.get(wrapper_key) or {}).get("provisional_status")
        if status == "extracted":
            counts["extracted"] += 1
        elif status == "rejected":
            counts["rejected"] += 1
        else:
            counts["other"] += 1
    return counts


def pipeline_status_counts(drug: str, *, drug_dir=None) -> dict:
    """{'popPK': {...}, 'PD': {...}, 'PGx': {...}} extracted/rejected/other tallies for
    *drug*, read from whatever validate caches are currently on disk. Used for the per-drug
    SUMMARY line and by scholar_agent_set.py to accumulate an end-of-run total."""
    # find_drug_dir() never fails: given an unknown name it returns a DEFAULT path under the
    # active KB root, so _status_counts() then reads a directory that does not exist and
    # reports zeros instead of raising. Panel lists carry Latin INN forms (telmisartanum,
    # doxazosinum, cilazaprilum, hydrochlorothiazidum) whose slug is the English name, so
    # resolve fuzzily FIRST — otherwise those drugs silently score 0 in every tally.
    # drug_dir short-circuits the lookup. A caller that has ALREADY resolved the entity must
    # be able to say so: re-resolving by name goes through find_drug_dir, which in toxin mode
    # prefers the toxin store, and thousands of chemicals there share a drug's name. The docs'
    # toxin pass regenerates the ledger, so ibuprofen's row was being counted from the
    # identity-only toxins/toxin_ibuprofen and reported 0/0/0.
    pdir = ((Path(drug_dir) if drug_dir else
             (paths.find_drug_dir_fuzzy(drug) or paths.find_drug_dir(slugify(drug)))) / "papers")
    return {domain: _status_counts(pdir, fname, key)
            for domain, (fname, key) in _DOMAIN_VALIDATE.items()}


def _one_row(counts: dict) -> str:
    """'popPK: extracted=N rejected=N | PD: extracted=N rejected=N | PGx: extracted=N
    rejected=N' — the single-row format requested for both the per-drug and end-of-run report."""
    return "  |  ".join(
        f"{domain}: extracted={c['extracted']} rejected={c['rejected']} other={c['other']}"
        for domain, c in counts.items())


_TOKEN_FILE = "_token_usage.yaml"

# Wall-clock start of the current per-drug extraction, keyed by drug, set when the token
# accountant is reset at the top of scholar_agent_extract. Read by _persist_token_usage to
# record started_at / elapsed_s (a real extraction-duration artifact, not a file mtime).
_RUN_STARTED: dict = {}


def _persist_token_usage(drug: str, *, backend: str | None = None,
                         model: str | None = None) -> dict:
    """Write this drug's LLM token usage (total + per-stage + per-model) to
    papers/_token_usage.yaml. *backend* and the resolved primary *model* are recorded up front
    (the exact per-model split still lives in by_model) so the run's config need not be dug out
    of the logs. Returns the rollup ({total, by_stage, by_model})."""
    from pharmacolib.pk import agent as _agent
    usage = _agent.token_usage_for_drug(drug)
    if usage["total"]["calls"]:
        pdir = paths.find_drug_dir(slugify(drug)) / "papers"
        pdir.mkdir(parents=True, exist_ok=True)
        now = datetime.now(timezone.utc)
        started = _RUN_STARTED.get(drug)
        window = {}
        if started is not None:
            window = {"started_at": started.isoformat(),
                      "elapsed_s": round((now - started).total_seconds(), 1)}
        resolved = model or (_agent.DEFAULT_MODELS.get(backend) if backend else None)
        cfg = {}
        if backend:
            cfg["backend"] = backend
        if resolved:
            cfg["model"] = resolved
        (pdir / _TOKEN_FILE).write_text(
            yaml.safe_dump({"drug": drug, **cfg,
                            "updated_at": now.isoformat(), **window,
                            **usage}, sort_keys=False, allow_unicode=True),
            encoding="utf-8")
    return usage


def _token_row(usage: dict) -> str:
    """'in=N out=N calls=N | poppk in/out | pd in/out | pgx in/out | vision in/out' one-liner."""
    t = usage["total"]
    parts = "  ".join(f"{stage}: {v['in']}/{v['out']}"
                      for stage, v in sorted(usage.get("by_stage", {}).items()))
    return (f"in={t['in']} out={t['out']} total={t['in'] + t['out']} calls={t['calls']}"
            + (f"  ({parts})" if parts else ""))


_IRRELEVANT_PAPERS_HINT = (
    "The papers returned by the previous query do not seem relevant to population "
    "pharmacokinetics of the drug of interest (no PK parameters could be extracted "
    "from them). Reformulate the query — try different synonyms/brand/working names "
    "and/or different population-PK phrasing — rather than repeating the same query."
)


def scholar_agent_extract(
    drug: str, *,
    max_iterations: int = 3,
    max_results: int = DEFAULT_MAX_RESULTS,
    rounds: int = 1,
    min_gain: float = 0.5,
    backend: str = DEFAULT_BACKEND,
    model: str | None = None,
    ollama_url: str = ollama_host(),
    pdf_backend: str = "auto",
    grobid_url: str = GROBID_DEFAULT_URL,
    vision_backend: str | None = None,
    vision_model: str | None = None,   # None → resolve_vision(): follows *model*
    vision_url: str | None = None,     # None → resolve_vision(): follows *ollama_url*
    judge: bool = True,
    max_papers: int | None = None,
    out_dir: str | None = None,
    screen: bool = True,
    screen_threshold: int = 5,
    force: bool = False,
    force_extract_pdf: bool = False,
    force_screen: bool = False,
    screen_force: bool = False,
    only_rejected: bool = False,
    timings_out: dict | None = None,
    extract_charts: bool | None = None,   # None → derived from *vision*; explicit value wins
    vision: str | None = None,             # off | tables | charts | all (see vision_mode)
    legacy_pk: bool = False,
    pd: bool = True,
    pgx: bool = True,
    pk: bool = True,
    reviews: bool = True,
    do_refresh: bool = False,
    redownload: bool = False,
    cached_only: bool = False,
    paper: str | None = None,
    papers: set[str] | None = None,
    scholar_version: str = "v2",
    v3_max_calls: int = 4,
    v3_max_chars: int = 90000,
    benchmark_mode: bool = False,
) -> dict:
    """Run the full scholar pipeline for one drug: sources → papers → extracted → PK.

    Step 4 (PK extraction) uses the scholarv2 pipeline by default (screen → locate →
    transcribe → interpret → validate → second_cross_check). Pass *legacy_pk=True* to use
    the original pk.agent extraction (extract_pk_params → agent_extract) instead.

    Callable from a notebook / script — e.g. ``scholar_agent_extract("tolvaptan")`` —
    or via the command line (``main()`` forwards parsed args here). Mirrors
    pk.agent's argument set since step 4 forwards straight into it.

    Repeats steps 2-4 (papers → extracted → PK params) up to max_iterations times,
    stopping as soon as a round produces non-empty PK params. On the 2nd+ iteration,
    check_papers() is forced to requery PubMed with a reformulated fallback query —
    the prior papers existed but yielded no PK params, so they're treated as
    irrelevant rather than reused as-is (see _IRRELEVANT_PAPERS_HINT). The list depth is
    max_results on every iteration; further pages of a query come from literature.paging
    (page_if_few_relevant) while the popPK paper set holds few relevant papers.

    TODO: wire the dicts/paths returned by steps 1-3 into step 4 (e.g. pass the
    parsed sources record, or the set of newly-downloaded papers) once that
    additional logic is added.
    """
    if scholar_version not in ("v2", "v3"):
        raise ValueError("scholar_version must be v2 or v3")
    if scholar_version == "v3":
        if legacy_pk:
            raise ValueError("--legacy-pk cannot be combined with --scholar-version v3")
        if papers is not None:
            raise ValueError("a paper set (benchmark truth-only) is not supported by scholar v3")
        from pharmacolib.pk import scholarv3
        return scholarv3.scholar_agent_extract(
            drug, backend=backend, model=model, ollama_url=ollama_url,
            pk=pk, pd=pd, pgx=pgx, reviews=reviews, force=force,
            force_screen=force_screen or screen_force, force_extract_pdf=force_extract_pdf,
            only_rejected=only_rejected, paper=paper, max_papers=max_papers,
            max_iterations=max_iterations, max_results=max_results, cached_only=cached_only,
            do_refresh=do_refresh, redownload=redownload, out_dir=out_dir,
            timings_out=timings_out, vision=vision, vision_backend=vision_backend,
            vision_model=vision_model, vision_url=vision_url, grobid_url=grobid_url,
            v3_max_calls=v3_max_calls, v3_max_chars=v3_max_chars,
            benchmark_mode=benchmark_mode)
    # Vision follows the run's model/host unless overridden — see agent.resolve_vision(). Done
    # here (not only in main()) so a notebook/script caller gets the same behaviour as the CLI.
    # vision_backend itself is deliberately NOT reassigned: None is meaningful downstream
    # (pk_vision_backend = vision_backend if extract_charts else None turns vision OFF), so it
    # keeps its "default to ollama at the use site" semantics and only the model/host resolve.
    _, vision_model, vision_url = resolve_vision(
        backend=backend, model=model, ollama_url=ollama_url,
        vision_backend=vision_backend or DEFAULT_BACKEND,
        vision_model=vision_model, vision_url=vision_url)
    # Which vision work runs (module comment above): charts only when asked for, the table
    # recovery unless switched off. An explicit extract_charts (older callers) still wins.
    vmode = vision_mode(vision)
    if extract_charts is None:
        extract_charts = vmode in ("charts", "all")
    vision_tables = vmode in ("tables", "all")

    # Step 1: check sources
    sources = check_sources(drug)                      # noqa: F841 — TODO: use it
    if sources is None:
        print(f"{_ts()} [scholar_agent] SUMMARY {drug}: no sources — skipped")
        return None

    # Token accounting: clear any stale rows for this drug and scope every LLM call in this
    # invocation to it. _timed() sets the finer per-stage attribution below.
    from pharmacolib.pk import agent as _agent
    _agent.reset_tokens(drug)
    _RUN_STARTED[drug] = datetime.now(timezone.utc)
    _agent.set_token_context(drug=drug, stage="setup")

    # Sync the manual-fetch queue with whatever's actually on disk BEFORE this run's own
    # domain-scoped refreshes (_write_wanted_pdfs / _queue_wanted_from_metadata) — catches a
    # PDF that arrived via fetch_wanted.py, a separate download() run, or a manual drop-in
    # since the queue was last touched, regardless of which domains this run processes.
    prune_wanted_pdfs(drug)

    # Optional per-drug paper refresh BEFORE extraction: re-send all three PubMed queries
    # (population_pk, pkpd_modeling, pharmacogenomics) and re-download; with *redownload* also
    # force-retry every existing PDF. Runs here so the freshly-fetched PK/PD/PGx papers feed
    # the extraction below in the SAME invocation (propagated from scholar_agent_set).
    if do_refresh:
        print(f"{_ts()} [scholar_agent] {drug!r}: refreshing papers before extraction "
              f"(redownload={redownload}, cached_only={cached_only})")
        refresh_papers(drug, max_results=max_results, redownload=redownload,
                       cached_only=cached_only)

    # --only-rejected: re-run the whole scholarv2 pipeline (screen → locate → transcribe →
    # interpret → validate) for JUST the papers a previous validate() rejected. Restrict the
    # candidate set to those stems and force the yaml stages to re-run (force implies the
    # reuse-cache short-circuit below is bypassed). Evidence (PDF text/figures/tables) is
    # reused unless --force-extract-pdf is also given.
    # --paper: restrict the ENTIRE pipeline (PK + PD + PGx) to a single paper stem. No PubMed
    # query, no fetch/download, no other paper considered. Implies cached-only; forces the yaml
    # stages so the one paper is (re-)processed even if a cache entry exists.
    if paper:
        cached_only = True
        force = True
        pdir_ = paths.find_drug_dir(slugify(drug)) / "papers"
        # The paper's text: its PDF, a plain-text copy ({stem}_abstract.txt: pasted full text),
        # or at least the abstract in its metadata (read as abstract-only).
        from pharmacolib.pk.refine import metadata_abstract
        if not ((pdir_ / f"{paper}.pdf").exists() or (pdir_ / f"{paper}_abstract.txt").is_file()
                or metadata_abstract(pdir_, paper)):
            print(f"{_ts()} [scholar_agent] {drug!r}: --paper {paper} → no {paper}.pdf, "
                  f"{paper}_abstract.txt or abstract in papers/ — download it first "
                  f"(or check the stem name)")
            return {}
        print(f"{_ts()} [scholar_agent] {drug!r}: --paper {paper} → single-paper run "
              f"(no fetch, no other papers)")
    # *papers*: the same scoping for a SET of stems — a benchmark's truth-only run reads just
    # the curated papers it is scored on. Each stage's own query set is INTERSECTED with it (not
    # replaced), so a scored paper is routed to PK/PD/PGx exactly as in a full run.
    if papers is not None:
        papers = set(papers)
        cached_only = True
        print(f"{_ts()} [scholar_agent] {drug!r}: restricted to {len(papers)} paper(s) "
              f"{sorted(papers)} (no fetch, no other papers)")

    def _scope(stems: set[str]) -> set[str]:
        return set(stems) if papers is None else set(stems) & papers

    rejected_only: set[str] | None = None
    if only_rejected:
        rejected_only = _rejected_stems(drug)
        if not rejected_only:
            print(f"{_ts()} [scholar_agent] {drug!r}: --only-rejected but no previously "
                  f"rejected papers in _validatev2.yaml — nothing to do")
            return {}
        # re-run ALL yaml stages including screen (the user wants screen→validate re-done),
        # but keep expensive PDF/figure re-extraction opt-in via --force-extract-pdf.
        force = True
        force_screen = True
        screen_force = True
        print(f"{_ts()} [scholar_agent] {drug!r}: --only-rejected → re-running "
              f"{len(rejected_only)} rejected paper(s): {sorted(rejected_only)}")

    # Per-drug run stats for the end-of-drug summary line (surfaces systemic failures like
    # "found papers but extracted nothing" at a glance instead of buried in the log).
    stats = {"poppk": 0, "relevant": 0, "records": 0, "iterations": 0, "reused": False}

    def _summary():
        flag = ("  [!] papers found but 0 records"
                if stats["poppk"] and not stats["records"] else "")
        print(f"{_ts()} [scholar_agent] SUMMARY {drug}: "
              f"popPK_papers={stats['poppk']} relevant={stats['relevant']} "
              f"records={stats['records']} iterations={stats['iterations']}"
              + ("  (reused cache)" if stats["reused"] else "") + flag, flush=True)
        print(f"{_ts()} [scholar_agent] STATUS {drug}: {_one_row(pipeline_status_counts(drug))}",
              flush=True)
        # Persist + log this drug's LLM token spend (papers/_token_usage.yaml + a TOKENS line).
        usage = _persist_token_usage(drug, backend=backend, model=model)
        if usage["total"]["calls"]:
            print(f"{_ts()} [scholar_agent] TOKENS {drug}: {_token_row(usage)}", flush=True)

    # timing-key → token-attribution stage, so wrapping _timed attributes every phase's calls.
    _STAGE_BY_KEY = {"pk_extract": "poppk", "pd_extract": "pd", "pgx_extract": "pgx",
                     "review_extract": "review", "extract_evidence": "vision"}

    def _timed(key: str, fn, *a, **k):
        """Run fn, accumulating its wall-time into timings_out[key] (benchmark), scoping its
        LLM calls to the matching token-attribution stage, and appending one trace event.

        The trace turns what was a per-drug total into a per-stage record that survives a
        killed run (pk.trace) — the same information the graph branch drew per node, from the
        instrumentation master already had."""
        from pharmacolib.pk import trace as _trace
        stage_name = _STAGE_BY_KEY.get(key, key)
        t = time.monotonic()
        failed = False
        try:
            with _agent.token_context(stage=stage_name):
                return fn(*a, **k)
        except BaseException:
            failed = True
            raise
        finally:
            dt = time.monotonic() - t
            if timings_out is not None:
                timings_out[key] = timings_out.get(key, 0.0) + dt
            _trace.record(stage_name, dt, drug=drug, key=key, failed=failed or None)

    def _run_downstream():
        """Steps 4b/4c — PD (scholarpd) then PGx (scholarpgx), each on its own PubMed query
        set, resolving against the PK models already written to _interpretv2.yaml. Gated by
        --no-pd/--no-pgx (or PK_SCHOLAR_PD/PGX=0), skipped for legacy_pk; never aborts the run.

        In the benchmark (out_dir set) PD/PGx DO run — the caller wraps the whole extract in
        scholar_benchmark._isolated_benchmark, which captures this run's popPK + PD/PGx caches to
        the bench dir and restores the canonical caches. PD/PGx read the benchmark's own canonical
        _interpretv2 (PK driver) during the run, which is why it is captured, not hidden."""
        if legacy_pk:
            return
        pd_on = os.environ.get("PK_SCHOLAR_PD", "1").strip().lower() not in {
            "0", "false", "no", "off"}
        if pd and pd_on:
            try:
                from pharmacolib.pk import scholarpd
                pd_stems = {paper} if paper else _scope(_population_pd_stems(drug))  # pkpd_modeling set
                # --paper: skip the PD 'retrieve' stage (it fetches+downloads the whole pkpd_modeling
                # query set) so no other paper is pulled in; only_stems={paper} then scopes the rest.
                pd_stages = ([s for s in scholarpd._STAGES if s != "retrieve"]
                             if paper or papers is not None else None)
                print(f"{_ts()} [scholar_agent] {drug!r}: {len(pd_stems)} PD paper(s) "
                      f"(pkpd_modeling query) to model")
                if os.environ.get("PK_PD_VERSION", "v3").strip().lower() == "v3":
                    # PD v3 (pk.scholarpd_v3): one reading call per paper, checks after it
                    from pharmacolib.pk import scholarpd_v3
                    # The cross-check's second reader, as for popPK and PGx (PK_SCHOLAR_XCHECK,
                    # off with --no-xcheck; never in a benchmark overlay). It was not passed here,
                    # so from 2026-10-01 (v3 the default) no PD record was cross-checked in-run —
                    # groups run "with cross-check" had popPK/PGx verdicts and PD 'unchecked'.
                    pd_primary = model or scholarpd.DEFAULT_PRIMARY_MODEL
                    pd_xc = (os.environ.get("PK_SCHOLAR_XCHECK", "1").strip().lower()
                             not in {"0", "false", "no", "off"}) and not out_dir
                    from pharmacolib.pk import scholarv2 as _v2x
                    pd_models = _timed("pd_extract", scholarpd_v3.extract_drug,
                        drug, backend=backend, model=pd_primary,
                        ollama_url=ollama_url, only_stems=pd_stems, force=force,
                        xcheck_backend=backend if pd_xc else None,
                        xcheck_model=_v2x.secondary_for(pd_primary, backend=backend) if pd_xc else None,
                        xcheck_url=ollama_url if pd_xc else None) or {}
                else:
                    pd_models = _timed("pd_extract", scholarpd.scholarpd_agent_extract,
                        drug, backend=backend, model=model or scholarpd.DEFAULT_PRIMARY_MODEL,
                        ollama_url=ollama_url, grobid_url=grobid_url, stages=pd_stages,
                        screen_threshold=screen_threshold, only_stems=pd_stems, force=force) or {}
                stats["pd_models"] = len(pd_models)
                print(f"{_ts()} [scholar_agent] {drug!r}: {len(pd_models)} PD model(s) "
                      f"extracted (scholarpd)")
                # PD review tier: complete a PD record from its OWN paper's secondary reference
                # values when the table pipeline missed them. Same env gate as the popPK tier,
                # and it runs AFTER scholarpd so there are records to fill.
                if os.environ.get("PK_SCHOLAR_REVIEW", "1").strip().lower() not in {
                        "0", "false", "no", "off"} and not out_dir:
                    try:
                        from pharmacolib.pk import review_params as _rp
                        _filled = _timed("review_pd_gapfill", _rp.consolidate_review_pd,
                                         drug, force=force,
                                         only_stems={paper} if paper else papers) or {}
                        stats["pd_gapfills"] = sum(len(v) for v in _filled.values())
                        if _filled:
                            print(f"{_ts()} [scholar_agent] {drug!r}: PD gap-fill added "
                                  f"{stats['pd_gapfills']} value(s) to {len(_filled)} record(s)")
                    except Exception as e:
                        print(f"{_ts()} [scholar_agent] {drug!r}: PD gap-fill failed "
                              f"({type(e).__name__}: {e}) — PD results kept")
            except Exception as e:
                print(f"{_ts()} [scholar_agent] {drug!r}: scholarpd failed "
                      f"({type(e).__name__}: {e}) — PK results kept")
        pgx_on = os.environ.get("PK_SCHOLAR_PGX", "1").strip().lower() not in {
            "0", "false", "no", "off"}
        if pgx and pgx_on:
            try:
                from pharmacolib.pk import scholarpgx
                pgx_stems = {paper} if paper else _scope(_pgx_stems(drug))   # pharmacogenomics set
                # --paper: skip the PGx 'retrieve' stage (fetch+download of the whole
                # pharmacogenomics query set); only_stems={paper} scopes the rest.
                pgx_stages = ([s for s in scholarpgx._STAGES if s != "retrieve"]
                              if paper or papers is not None else None)
                print(f"{_ts()} [scholar_agent] {drug!r}: {len(pgx_stems)} PGx paper(s) "
                      f"(pharmacogenomics query) to model")
                pgx_eff = _timed("pgx_extract", scholarpgx.scholarpgx_agent_extract,
                    drug, backend=backend, model=model or scholarpgx.DEFAULT_PRIMARY_MODEL,
                    ollama_url=ollama_url, grobid_url=grobid_url, stages=pgx_stages,
                    screen_threshold=screen_threshold, only_stems=pgx_stems, force=force) or {}
                stats["pgx_effects"] = len(pgx_eff)
                print(f"{_ts()} [scholar_agent] {drug!r}: {len(pgx_eff)} PGx effect(s) "
                      f"extracted (scholarpgx)")
            except Exception as e:
                print(f"{_ts()} [scholar_agent] {drug!r}: scholarpgx failed "
                      f"({type(e).__name__}: {e}) — PK/PD results kept")
        # ADR evidence records (pk.scholaradr): opt-in with PK_SCHOLAR_ADR=1 — one
        # identify call and one detail call per reaction, for every downloaded paper (or --paper)
        if os.environ.get("PK_SCHOLAR_ADR", "0").strip().lower() in {"1", "true", "yes", "on"}:
            try:
                from pharmacolib.pk import scholaradr
                adr = _timed("adr_extract", scholaradr.extract_drug, drug, backend_name=backend,
                             model=model, ollama_url=ollama_url,
                             only_stems=[paper] if paper else (sorted(papers) if papers else None),
                             force=force) or {}
                stats["adr_records"] = len(adr)
                print(f"{_ts()} [scholar_agent] {drug!r}: {len(adr)} ADR record(s) (scholaradr)")
            except Exception as e:
                print(f"{_ts()} [scholar_agent] {drug!r}: scholaradr failed "
                      f"({type(e).__name__}: {e}) — PK/PD/PGx results kept")

    # --no-pk: PD/PGx-ONLY re-run. Reuse the PK models a previous scholar run already wrote
    # (its _interpretv2.yaml — the driver source PD/PGx resolve against), and skip the whole
    # PK pipeline. Lets a second pass over a set do PD+PGx without redoing (or --force-ing) PK.
    if not pk:
        pdir = paths.find_drug_dir(slugify(drug)) / "papers"
        if not (pdir / "_interpretv2.yaml").is_file():
            print(f"{_ts()} [scholar_agent] {drug!r}: --no-pk but no _interpretv2.yaml on disk "
                  f"(PK never ran) — run the PK pipeline first. Skipping.")
            _summary()
            return {}
        pk_out = _accepted_pk_records(drug)
        stats["records"] = len(pk_out)
        print(f"{_ts()} [scholar_agent] {drug!r}: --no-pk → PD/PGx only on cached PK "
              f"({len(pk_out)} PK record(s))")
        _run_downstream()
        _summary()
        return pk_out

    params: dict = {}
    prev_poppk_stems: set[str] = set()          # item #2: growth tracking across iterations
    for iteration in range(1, max_iterations + 1):
        stats["iterations"] = iteration
        # The list no longer grows with each iteration (it was max_results * iteration):
        # literature.paging fetches further pages while relevant papers are few, so an
        # iteration > 1 changes the QUERY (the reformulated fallback), not its depth.
        iter_max_results = max_results
        print(f"{_ts()} [scholar_agent] === {drug!r}: iteration {iteration}/{max_iterations} "
              f"(max_results={iter_max_results}) ===")

        # Reuse cached results: if the drug already has ≥1 accepted PK study on disk and
        # we're not forcing a re-run, stop here — no re-extraction, no requery. (Without
        # this the extractor skips the cached per-paper outputs, returns no NEW records,
        # and the agent wrongly concludes "no PK params" and requeries.)
        if not (force or force_extract_pdf or force_screen or do_refresh):
            # The verdicts are re-derived BEFORE the cached records are read, so a record the
            # current validate rules demote (half-complete disposition, mis-split column …)
            # is excluded from the reused set instead of being handed to the engineer as
            # 'extracted'. Deterministic and cheap: a verdict already at the current rules
            # version is a file read; only stale ones are recomputed (closed-form, no LLM).
            # Without this the fast path below returned before validate ever ran, and a
            # rules change reached only drugs someone paid to --force.
            try:
                from pharmacolib.pk.scholarv2 import revalidate_cached
                revalidate_cached(drug)
            except FileNotFoundError:
                pass            # a drug with no papers directory (most toxins) has nothing to re-validate
            except Exception as e:
                print(f"{_ts()} [scholar_agent] {drug!r}: cached re-validate failed "
                      f"({type(e).__name__}: {e}) — verdicts on disk kept as they are")
            existing = _accepted_pk_records(drug)
            # "Done" goes stale when a paper GAINS full text after the fact — a later
            # download pass (FALLBACK_DOWNLOAD_URL, a new OA source, the S2 batch lookup that
            # replaced a throttled one) reaching a paper the pipeline had only ever seen as an
            # abstract, or had never seen at all. The cached verdict for THAT paper was reached
            # on evidence that no longer stands, while every other paper's is still good.
            # Refresh just those stems: the stage loops test only_stems before force, so this
            # re-runs the upgraded papers and touches nothing already extracted. Never for a
            # single --paper run, which is explicitly scoped by the caller. Run for a drug with
            # NO accepted record too: those are the likeliest to have ended empty BECAUSE their
            # full text never arrived, and the full pipeline below skips cached stems.
            if not existing and not paper and papers is None:
                try:
                    from pharmacolib.pk import refresh_upgraded as _ru
                    n0 = _ru.refresh_drug(
                        drug, domains=("pk", "pd", "pgx"),
                        backend=backend, model=model, ollama_url=ollama_url,
                        grobid_url=grobid_url, vision_backend=vision_backend,
                        vision_model=vision_model, vision_url=vision_url,
                        charts=extract_charts)
                    if sum(n0.values()):
                        print(f"{_ts()} [scholar_agent] {drug!r}: refreshed {sum(n0.values())} "
                              f"paper(s) that gained full text (no accepted record before)")
                        existing = _accepted_pk_records(drug)
                except Exception as e:
                    print(f"{_ts()} [scholar_agent] {drug!r}: full-text refresh failed "
                          f"({type(e).__name__}: {e})")
            elif existing:
                if not paper and papers is None:
                    try:
                        from pharmacolib.pk import refresh_upgraded as _ru
                        n_ref = _ru.refresh_drug(
                            drug, domains=("pk", "pd", "pgx"),
                            backend=backend, model=model, ollama_url=ollama_url,
                            grobid_url=grobid_url, vision_backend=vision_backend,
                            vision_model=vision_model, vision_url=vision_url,
                            charts=extract_charts)
                        if sum(n_ref.values()):
                            print(f"{_ts()} [scholar_agent] {drug!r}: refreshed "
                                  f"{sum(n_ref.values())} paper(s) that gained full text "
                                  f"since they were last assessed")
                            existing = _accepted_pk_records(drug)
                    except Exception as e:
                        # A refresh failure must not cost the cached records we already hold.
                        print(f"{_ts()} [scholar_agent] {drug!r}: full-text refresh failed "
                              f"({type(e).__name__}: {e}) — cached records kept")
                print(f"{_ts()} [scholar_agent] {drug!r}: reusing {len(existing)} "
                      f"cached PK record(s) — skipping extraction & requery "
                      f"(use --force / --force-extract-pdf / --force-screen to re-run)")
                stats.update(reused=True, records=len(existing))
                _summary()
                return existing

        # Step 2: check papers (force a reformulated, wider requery from iteration 2 on).
        # Skipped entirely for a --paper / paper-set run (no fetch, no requery).
        if not paper and papers is None:
            _timed("search_download", check_papers,
                drug, backend=backend, model=model, ollama_url=ollama_url,
                max_results=iter_max_results,
                force_requery=(iteration > 1),
                hint=_IRRELEVANT_PAPERS_HINT if iteration > 1 else None,
                screen_threshold=screen_threshold,
            )
        # Step 2.4: restrict to papers from the population_pk PubMed query. The
        # pubmed_results.yaml holds several query types (population_pk, pkpd_modeling,
        # pharmacogenomics, …); only population_pk (+ its fallbacks) targets the
        # compartmental/popPK parameters this workflow extracts, so other-type papers
        # are ignored.
        # --paper overrides the query-based selection: the pipeline runs on JUST this stem
        # (scholarv2's own screen still classifies it; if it isn't popPK it's dropped as usual).
        only_stems = {paper} if paper else _scope(_population_pk_stems(drug))
        if rejected_only is not None:
            only_stems &= rejected_only         # --only-rejected: just the rejected papers
            if not only_stems:
                print(f"{_ts()} [scholar_agent] {drug!r}: no rejected population_pk papers "
                      f"to re-run — skipping")
                break
        elif not paper and iteration == max_iterations and only_stems <= prev_poppk_stems:
            # item #2: last iteration and the requery added no NEW population_pk-typed
            # paper(s) — repeating the identical, already-failing set would just waste it.
            # Widen with the PD (pkpd_modeling) paper set as a secondary PK source before
            # giving up entirely; scholarv2's own screen() still gates any paper that turns
            # out to have no real popPK model, so this only adds candidates, not false PASSes.
            secondary = _scope(_population_pd_stems(drug)) - only_stems
            if secondary:
                print(f"{_ts()} [scholar_agent] {drug!r}: last iteration, requery added no "
                      f"new population_pk paper(s) — widening with {len(secondary)} "
                      f"pkpd_modeling paper(s) as a secondary PK source before giving up")
                only_stems = only_stems | secondary
        prev_poppk_stems = only_stems
        if not only_stems:
            print(f"{_ts()} [scholar_agent] {drug!r}: no downloaded population_pk papers "
                  f"on iteration {iteration} — skipping extraction")
            if paper or papers is not None:
                break           # a scoped run never requeries: a second iteration repeats the first
            continue
        stats["poppk"] = len(only_stems)
        print(f"{_ts()} [scholar_agent] {drug!r}: {len(only_stems)} population_pk paper(s) "
              f"to process")

        # Step 2.5: popPK-relevance pre-screen (fulltext-only, one cheap LLM call per
        # paper). Scores ONLY the population_pk papers; those likely to yield popPK
        # parameters proceed to the expensive figure/table/chart extraction and per-paper
        # PK extraction + judge; reviews / wrong-drug / in-vitro-only papers are skipped.
        if screen:
            from pharmacolib.pk.screen import (
                screen_papers, relevant_stems, kind_relevant_stems)
            res = _timed("screen", screen_papers,
                drug, backend=backend, model=model, ollama_url=ollama_url,
                grobid_url=grobid_url, threshold=screen_threshold, only_stems=only_stems,
                # --force-screen is the scholarv2 compound screen (its help says so); the
                # relevance screen here is cached unless --force. Re-running it too cost
                # amino_acids 106 papers x 6k tokens for verdicts that do not change.
                force=screen_force or force)
            poppk = only_stems
            # Two-tier gate: EXTRACT only papers where the numeric params are actually
            # reachable in the evidence (relevance AND extractability); the wider "right
            # kind of paper" set (relevance only) drives the paywall/SI fetch queue.
            kind = kind_relevant_stems(res, screen_threshold) & poppk
            only_stems = relevant_stems(res, screen_threshold) & poppk
            stats["relevant"] = len(only_stems)
            # Queue kind-relevant papers whose full-text PDF is missing (paywalled) for a
            # later fallback/manual fetch.
            _write_wanted_pdfs(drug, kind, screen_threshold)
            # Kind-relevant, PDF present, but NOT extractable → the values are likely in
            # supplementary material / figures not yet captured. Flag them (a re-run after
            # SI download / --force chart extraction may recover the numbers).
            drug_dir = paths.find_drug_dir(slugify(drug))
            si_only = sorted(s for s in (kind - only_stems)
                             if (drug_dir / "papers" / f"{s}.pdf").is_file())
            if si_only:
                print(f"{_ts()} [scholar_agent] {drug!r}: {len(si_only)} relevant paper(s) "
                      f"with no reachable params (likely in SI/figures): {si_only}")
            if not only_stems:
                print(f"{_ts()} [scholar_agent] {drug!r}: no popPK-extractable population_pk "
                      f"papers on iteration {iteration} — skipping extraction")
                if paper or papers is not None:
                    break       # a scoped run never requeries: a second iteration repeats the first
                continue
        else:
            stats["relevant"] = len(only_stems)

        # item #4: this agent-level screen asks a softer "do PK numbers LOOK extractable"
        # question and can disagree with scholarv2's own, stricter "is a popPK MODEL present"
        # screen (a formulation/PK-only paper can look numerically extractable with no
        # compartmental model at all — the doxazosin case). When a prior run already cached
        # is_poppk=='no' for a stem in scholarv2's screen, don't pay for another full
        # extract_evidence/pk_extract pass on it here — treat that cache as authoritative
        # once it exists, rather than re-discovering the same "no model" result the hard way.
        # --force / --force-screen re-screen in scholarv2, so the cached 'no' must not drop the
        # paper here first: it did, and a forced rerun after a screen-prompt fix still skipped
        # every paper the old prompt had rejected. A 'no' read from the abstract alone is not
        # authoritative once the PDF is on disk either — scholarv2 re-screens the full text.
        if only_stems and not (force or force_screen):
            v2_screen_path = (paths.find_drug_dir(slugify(drug)) / "papers"
                              / "_screenv2.yaml")
            if v2_screen_path.is_file():
                try:
                    v2_screen_cache = yaml.safe_load(
                        v2_screen_path.read_text(encoding="utf-8")) or {}
                except yaml.YAMLError:
                    v2_screen_cache = {}
                _pdir = v2_screen_path.parent
                known_no_model = {s for s in only_stems
                                  if isinstance(v2_screen_cache.get(s), dict)
                                  and v2_screen_cache[s].get("is_poppk") == "no"
                                  and not (v2_screen_cache[s].get("text_source")
                                           == "abstract-only"
                                           and (_pdir / f"{s}.pdf").is_file())}
                if known_no_model:
                    print(f"{_ts()} [scholar_agent] {drug!r}: skipping "
                          f"{len(known_no_model)} paper(s) already known to have no popPK "
                          f"model (scholarv2 screen cache): {sorted(known_no_model)}")
                    only_stems = only_stems - known_no_model
                    if not only_stems:
                        print(f"{_ts()} [scholar_agent] {drug!r}: no popPK-extractable "
                              f"population_pk papers on iteration {iteration} — skipping "
                              f"extraction")
                        continue

        # Step 3: check extracted (relevant papers only). Evidence (GROBID text / figures /
        # tables / vision-digitised charts) is REUSED by default — `--force` does NOT re-run
        # it (so the benchmark never re-scans figures). Only `--force-extract-pdf` overwrites
        # the extracted artifacts (fulltext/figures/tables/charts).
        # The vision model/host must be passed explicitly. Without ollama_model this fell
        # through to extract.run.OLLAMA_DEFAULT_MODEL, so a run launched with --model X still
        # digitised figures with qwen3.6:27b-q8_0 and reported two models in its token summary.
        _timed("extract_evidence", check_extracted,
            drug, grobid_url=grobid_url,
            vision_backend=vision_backend or DEFAULT_BACKEND,
            ollama_url=vision_url or ollama_url,
            ollama_model=vision_model,
            only_stems=only_stems, charts=extract_charts, force=force_extract_pdf,
        )
        # Step 4: extract PK parameters (relevant papers only). When charts are disabled
        # (benchmark), pass vision_backend=None so the extractor's gather_charts reuses
        # cached chart_data ONLY and never digitises a missing figure with the vision model.
        pk_vision_backend = vision_backend if extract_charts else None
        if legacy_pk:
            _timed("pk_extract", extract_pk_params,
                drug, rounds=rounds, min_gain=min_gain, out_dir=out_dir,
                backend=backend, model=model, ollama_url=ollama_url,
                pdf_backend=pdf_backend, grobid_url=grobid_url,
                vision_backend=pk_vision_backend, vision_model=vision_model,
                vision_url=vision_url, judge=judge, max_papers=max_papers,
                only_stems=only_stems, force=force,
            )
            # Legacy success: accepted records written to the drug's pk/ dir.
            params = _accepted_pk_records(drug)
        else:
            # Default: the scholarv2 pipeline (screen → locate → transcribe → interpret →
            # validate → second_cross_check). Writes papers/_*v2.yaml; its return is the
            # per-paper interpreted models, which drive success detection.
            from pharmacolib.pk import scholarv2
            params = _timed("pk_extract", scholarv2.extract_pk_params_variant,
                drug, rounds=rounds, min_gain=min_gain, out_dir=out_dir,
                backend=backend, model=model, ollama_url=ollama_url,
                pdf_backend=pdf_backend, grobid_url=grobid_url,
                vision_backend=pk_vision_backend, vision_model=vision_model,
                vision_url=vision_url, only_stems=only_stems,
                force=force, force_screen=force_screen,
                force_extract_pdf=force_extract_pdf,
                revise_on_gap=vision_tables,   # --vision off/charts: no page re-read
            ) or {}

        stats["records"] = len(params)
        if params:
            print(f"{_ts()} [scholar_agent] {drug!r}: {len(params)} PK modelled "
                f"paper(s) present on iteration {iteration} — stopping")
            # Step 4a2: SECONDARY reference values from REVIEW papers — extract consolidated
            # PK parameters a review states, build a validate-gated model from them, and gap-fill
            # missing parameters in the primary records (primary always wins). --no-reviews /
            # PK_SCHOLAR_REVIEW=0 to skip; not in the benchmark (out_dir) or legacy path.
            review_on = os.environ.get("PK_SCHOLAR_REVIEW", "1").strip().lower() not in {
                "0", "false", "no", "off"}
            if reviews and review_on and not legacy_pk and not out_dir:
                try:
                    from pharmacolib.pk import review_params as _rp
                    review_stems = {paper} if paper else papers
                    _timed("review_extract", _rp.extract_review_params,
                        drug, backend=backend, model=model,
                        ollama_url=ollama_url, grobid_url=grobid_url, force=force,
                        only_stems=review_stems)
                    built = _timed("review_consolidate", _rp.consolidate_review_models,
                        drug, backend=backend, model=model,
                        ollama_url=ollama_url, force=force,
                        only_stems=review_stems) or {}
                    stats["review_models"] = len(built)
                    print(f"{_ts()} [scholar_agent] {drug!r}: {len(built)} review model(s) "
                          f"built + primaries gap-filled (review_params)")
                    # These records are born AFTER scholarv2 ran its cross-check, so they
                    # carried no second reading at all — amoxicillin's Albanell-Fernández_2025
                    # stood in the docs as "reviewed — candidate" with no reader, in a group
                    # run with the check on. Check them here, with the review extractor itself
                    # as the second reader (review_params.second_cross_check_review).
                    xcheck_on = os.environ.get("PK_SCHOLAR_XCHECK", "1").strip().lower() \
                        not in {"0", "false", "no", "off"}
                    if built and xcheck_on:
                        try:
                            import yaml as _yaml
                            from pharmacolib.pk import scholarv2 as _v2
                            _ip = _v2.papers_dir(drug) / _v2.INTERPRET_FILE
                            interp = (_yaml.safe_load(_ip.read_text(encoding="utf-8"))
                                      if _ip.is_file() else {}) or {}
                            xres = _timed("review_xcheck", _rp.second_cross_check_review,
                                drug, interp, primary_model=model or _v2.DEFAULT_PRIMARY_MODEL,
                                backend=backend, ollama_url=ollama_url, grobid_url=grobid_url)
                            if xres:
                                # only the review records just read: stamping the whole cache
                                # gave every fitted record the 'secondary model unavailable'
                                # stub and erased its cross-check (749 drug popPK records)
                                interp = {k: v for k, v in interp.items() if k in xres}
                                _v2._apply_cross_check_reliability(interp, xres)
                                _v2._stamp_interpret_cache(drug, interp)
                                print(f"{_ts()} [scholar_agent] {drug!r}: cross-checked "
                                      f"{len(xres)} review record(s)")
                        except Exception as e:
                            print(f"{_ts()} [scholar_agent] {drug!r}: review cross-check failed "
                                  f"({type(e).__name__}: {e}) — records kept unchecked")
                except Exception as e:
                    print(f"{_ts()} [scholar_agent] {drug!r}: review_params failed "
                          f"({type(e).__name__}: {e}) — primary results kept")
            _run_downstream()          # steps 4b/4c: PD then PGx on the fresh PK models
            break
        print(f"{_ts()} [scholar_agent] {drug!r}: no PK parameters on iteration {iteration}")

        # A paper that reached interpret and was ROUTED (route_to_review / needs_review) has
        # been read: the pipeline found its table, transcribed it and made a judgement. Another
        # iteration re-screens the same PDFs against a wider query and reaches the same
        # judgement — Dede 2017 was screened three times in one arsenic run, ~15 minutes apart,
        # each pass ending in route_to_review. Widening the search only helps when nothing has
        # been read yet, so stop once something has.
        try:
            routed = _routed_record_count(drug)
        except Exception:
            routed = 0
        if routed:
            print(f"{_ts()} [scholar_agent] {drug!r}: {routed} record(s) already routed for "
                  f"review — a wider query would re-read the same papers; stopping iterations "
                  f"(--force to redo them)")
            break

    if not params:
        # item #18: PD/PGx were previously only ever invoked inside the `if params:` branch
        # above — a drug with no extractable popPK (but a real PD dose-response model, or PGx
        # safety flags / evidence_only / risk_association records, none of which require an
        # attached popPK parameter) got NOTHING (betaxolol: a real Sambol_1991 Emax/D50 PD
        # model and 2 queued PGx candidates were silently discarded). Run downstream here too
        # — scholarpd/scholarpgx already soft-skip only the PK-attachment-dependent parts when
        # _interpretv2.yaml is absent/empty (see their own PK_INTERPRET_FILE handling).
        _run_downstream()
    _summary()
    return params


# ── benchmark mode ──────────────────────────────────────────────────────────────

def bench_tag(backend: str, model: str | None, scholar_version: str = "v2") -> str:
    """Filesystem-safe tag for a backend+model combo, e.g. 'ollama__qwen3_6_35b'.

    For the OpenAI backend a set OPENAI_REASONING_EFFORT is appended (e.g.
    'openai__gpt_5_6_luna__high') so benchmark runs at different reasoning efforts land in
    sibling dirs instead of overwriting each other. Unset effort ⇒ tag unchanged (backward
    compatible with existing benchmark/ output)."""
    if scholar_version not in ("v2", "v3"):
        raise ValueError("scholar_version must be v2 or v3")
    m = re.sub(r"[^A-Za-z0-9]+", "_", (model or "default")).strip("_")
    tag = f"{backend}__{m}"
    eff = (os.environ.get("OPENAI_REASONING_EFFORT") or "").strip()
    if backend == "openai" and eff:
        tag += "__" + re.sub(r"[^A-Za-z0-9]+", "_", eff).strip("_")
    if os.environ.get("PK_PD_VERSION", "v3").strip().lower() == "v2":
        tag += "__pdv2"                 # the staged PD (v2) — its own overlay beside the default v3
    return f"v3__{tag}" if scholar_version == "v3" else tag


def _bench_domain_counts(path: Path, wrapper: str) -> dict:
    """extracted/rejected/other tally over a captured validate cache, by provisional_status.

    *path* is a copied _validate*.yaml in the bench dir; *wrapper* is the validation wrapper key
    ('scholar_validation' | 'pd_validation' | 'pgx_validation'). Keys are papers for popPK
    (_validatev2) and records for PD/PGx. Anything that is neither 'extracted' nor 'rejected'
    (needs_review / route_to_review / evidence_only / guideline_estimate / missing) is 'other'."""
    counts = {"extracted": 0, "rejected": 0, "other": 0}
    if not path.is_file():
        return counts
    try:
        data = yaml.safe_load(path.read_text(encoding="utf-8")) or {}
    except Exception:
        return counts
    if not isinstance(data, dict):
        return counts
    for v in data.values():
        st = ((v or {}).get(wrapper) or {}).get("provisional_status")
        counts["extracted" if st == "extracted" else "rejected" if st == "rejected"
               else "other"] += 1
    return counts


def bench_overlay_dir(bench: Path) -> Path:
    """The papers-shaped KB overlay drug dir for a benchmark drug: benchmark/{tag}/kb/drugs/
    drug_{slug}/. A reader points PHARMACOLIB_KB_ROOT (or docs --kb-dir) at benchmark/{tag}/kb
    and consumes this model's extraction like any KB drug."""
    return bench.parent / "kb" / "drugs" / bench.name


def _bench_symlink(src: Path, dst: Path) -> None:
    """Relative symlink dst→src (idempotent; identity/evidence is tag-invariant, so linked not
    copied). Never fatal."""
    if dst.is_symlink() or dst.exists():
        return
    try:
        dst.parent.mkdir(parents=True, exist_ok=True)
        dst.symlink_to(os.path.relpath(src, dst.parent))
    except OSError:
        pass


def _copy_overlay_evidence(src: Path, dst: Path) -> None:
    """COPY extracted/ into the overlay — never symlink it.

    A symlink here is not read-only. transcribe's text-pointer recovery path re-runs vision
    table extraction when it finds no usable extracted table, and that write goes THROUGH the
    symlink into the canonical knowledgebase: a benchmark run rewrote 85 canonical table files
    across the ddd panel and DEGRADED them (Brown_1998_table_2 went from 11 rows to 4, its title
    OCR'd from 'Nonfits' to 'Notion'), so every later run — benchmark or production — read worse
    evidence than the one before. knowledgebase/ is gitignored, so that damage is unrecoverable.

    Copying makes the isolation real, at ~86 MB per tag for the ddd panel. A pre-fix overlay
    whose extracted/ is still a symlink is converted here, before the run can write anything."""
    if dst.is_symlink():
        dst.unlink()                       # a pre-fix overlay: drop the link, copy in its place
    if not src.is_dir():
        return
    # {stem}_table_p{page}_N.* are the vision model's re-reads of a table page — model output,
    # not evidence. Copying the canonical ones made every benchmark reuse the production
    # model's (local qwen's) reading instead of making its own, so they stay out: the tag's
    # own re-reads are written into its overlay and reused by its later runs. Copies left by
    # an older overlay (byte-identical to the canonical file) are dropped here.
    if dst.is_dir():
        for f in dst.iterdir():
            c = src / f.name
            if _VISION_TABLE_RE.search(f.name) and c.is_file() and f.is_file():
                try:
                    if f.read_bytes() == c.read_bytes():
                        f.unlink()
                except OSError:
                    pass
    shutil.copytree(src, dst, dirs_exist_ok=True,
                    ignore=lambda _d, names: [n for n in names if _VISION_TABLE_RE.search(n)])


_VISION_TABLE_RE = re.compile(r"_table_p\d+_\d+\.(?:json|md)$")


def _link_overlay_identity(canon_drug: Path, overlay: Path) -> None:
    """Populate the overlay with the tag-invariant identity/evidence (manifest, sources,
    extracted TEI/tables, pubmed hits, PDFs/metadata/abstracts), so it is a complete drug dir
    whose only run-specific files are this run's model caches.

    Symlinked where the pipeline only ever READS (manifest, sources, PDFs/metadata/abstracts);
    extracted/ is COPIED, because the pipeline does write there — see _copy_overlay_evidence."""
    if (canon_drug / "manifest.yaml").exists():
        _bench_symlink(canon_drug / "manifest.yaml", overlay / "manifest.yaml")
    if (canon_drug / "sources").is_dir():
        _bench_symlink(canon_drug / "sources", overlay / "sources")
    _copy_overlay_evidence(canon_drug / "extracted", overlay / "extracted")
    cpap, opap = canon_drug / "papers", overlay / "papers"
    opap.mkdir(parents=True, exist_ok=True)
    if (cpap / "pubmed_results.yaml").exists():
        _bench_symlink(cpap / "pubmed_results.yaml", opap / "pubmed_results.yaml")
    if cpap.is_dir():
        # Drop links whose target is gone BEFORE relinking. The overlay is refreshed by
        # adding links for whatever the canonical KB currently holds, and nothing ever
        # removed the ones it no longer holds — so a PDF pruned by hand (an oversized one,
        # say) stayed on as a dangling link in every overlay, for every model, indefinitely.
        for stale in opap.iterdir():
            if stale.is_symlink() and not stale.exists():
                stale.unlink()
        for pat in ("*.pdf", "*_metadata.yaml", "*_abstract.txt"):
            for p in cpap.glob(pat):
                _bench_symlink(p, opap / p.name)


@contextlib.contextmanager
def _isolated_benchmark(drug: str, bench: Path):
    """Run a benchmark drug against a PRIVATE KB overlay so the canonical store is never touched —
    which makes two benchmarks on the SAME --source (different backends) safe to run in parallel.

    Builds benchmark/{tag}/kb/drugs/drug_{slug}/ with the tag-invariant identity (manifest,
    sources, pubmed_results, PDFs/metadata) SYMLINKED from the canonical drug dir, extracted/
    COPIED (the pipeline writes there — see _copy_overlay_evidence), and a writable, empty
    papers/. Sets PHARMACOLIB_KB_ROOT=benchmark/{tag}/kb for the
    duration so find_drug_dir resolves to the overlay — scholarv2/scholarpd/scholarpgx then write
    _interpretv2/_validate*/_interpretpd/… straight into the private papers/, never the canonical
    store. No snapshot/restore; the env is restored on exit. The run reads only the (symlinked,
    read-only) evidence, so nothing else is shared between concurrent runs.

    NB: benchmarking assumes the drug's evidence (GROBID TEI, table/chart JSON in extracted/) is
    already materialised — it is, since only extracted drugs are benchmarked. extracted/ used to
    be symlinked on the assumption that the run only reads it; that assumption was false (the
    transcribe recovery path re-runs vision and writes), so it is copied now."""
    # Resolve the CANONICAL drug dir BEFORE the env override so the symlink targets are canonical.
    canon_drug = paths.find_drug_dir(drug)
    overlay = bench_overlay_dir(bench)              # benchmark/{tag}/kb/drugs/drug_{slug}
    _link_overlay_identity(canon_drug, overlay)     # symlink evidence + mkdir writable papers/
    kb_root = overlay.parent.parent                 # benchmark/{tag}/kb
    prev = os.environ.get("PHARMACOLIB_KB_ROOT")
    os.environ["PHARMACOLIB_KB_ROOT"] = str(kb_root)
    try:
        yield
    finally:
        if prev is None:
            os.environ.pop("PHARMACOLIB_KB_ROOT", None)
        else:
            os.environ["PHARMACOLIB_KB_ROOT"] = prev


def scholar_benchmark(
    drug: str, *,
    backend: str = DEFAULT_BACKEND,
    model: str | None = None,
    ollama_url: str = ollama_host(),
    out_root: str = str(paths.benchmark_root()),
    grobid_url: str = GROBID_DEFAULT_URL,
    vision_backend: str = DEFAULT_BACKEND,
    vision_model: str | None = None,   # None → resolve_vision(): follows *model*
    vision_url: str | None = None,     # None → resolve_vision(): follows *ollama_url*
    rounds: int = 1,
    repeats: int = 1,
    min_gain: float = 0.5,
    judge: bool = True,
    max_papers: int | None = None,
    screen_threshold: int = 5,
    max_results: int = DEFAULT_MAX_RESULTS,
    pd: bool = True,
    pgx: bool = True,
    vision: str | None = None,          # 'off' | 'tables' (default) — charts are never run here
    scholar_version: str = "v2",
    v3_max_calls: int = 4,
    v3_max_chars: int = 90000,
    pk: bool = True,
    truth_only: bool = True,
) -> dict:
    """Benchmark the NON-VISION LLM steps of the scholar pipeline for ONE drug with a given
    backend+model.

    REUSES every cached input — downloaded papers, GROBID/pdfplumber full text, and the
    vision-derived figure/table/chart data — so NO GROBID call and NO vision-LLM call is
    made; only the text-LLM work runs (relevance screen + PK extraction + judge), and it
    runs FORCED-fresh (ignores prior LLM output). All output is written under
    out_root/{backend}__{model}/{drug}/ (isolated from the canonical pk/), and per-task +
    total wall-times are recorded, so different backend/model combos can be compared.

    rounds defaults to 1: the multi-round refinement loop's gain-based early-stop makes the
    amount of work model-/run-dependent, which confounds the timing comparison — one
    extraction pass is the clean comparable unit (raise --rounds to benchmark the loop).
    repeats>1 runs the whole thing N times and reports mean/min/max per task to quantify the
    residual sampling noise (temp=0 is not bit-exact; API backends ignore the seed).

    *pd*/*pgx* default True — the benchmark deliberately exercises the whole pipeline. Pass
    False (CLI --no-pd/--no-pgx) to time and score popPK ALONE: PD+PGx are ~39% of benchmark
    wall time, and evaluation.score_benchmark scores popPK only, because _truth_pk.yaml is the only
    curated ground truth there is. The resulting benchmark.json then reports PD/PGx domain
    counts of zero — nothing ran, which is not the same as nothing being found.

    Returns the timing/record summary (also written as benchmark.json)."""
    # Same inheritance as scholar_agent_extract: a benchmark that silently digitised figures
    # with a different model than the one being benchmarked was measuring a blend of two.
    _, vision_model, vision_url = resolve_vision(
        backend=backend, model=model, ollama_url=ollama_url,
        vision_backend=vision_backend or DEFAULT_BACKEND,
        vision_model=vision_model, vision_url=vision_url)
    tag = bench_tag(backend, model, scholar_version)
    slug = slugify(drug)
    drug_dir = paths.find_drug_dir(slug)          # FileNotFoundError if the drug is unknown
    # *truth_only* (default): read only the papers the curated truth names — evaluation.score_benchmark
    # scores nothing else, and screening the rest of a drug's papers was most of a run's time.
    # Resolved before the overlay is entered (the truth lives in data/truth). A drug
    # without curated truth, or scholar v3, runs on every paper as before.
    papers: set[str] | None = None
    if truth_only and scholar_version == "v2":
        from pharmacolib.evaluation import truth as _ct
        papers = _ct.truth_paper_stems(drug) or None
        if papers is None:
            print(f"{_ts()} [benchmark] {slug}: no curated truth — reading every paper", flush=True)
    bench = Path(out_root) / tag / slug                    # run report dir (benchmark.json, …)
    bench.mkdir(parents=True, exist_ok=True)
    overlay_papers = bench_overlay_dir(bench) / "papers"   # KB overlay: this model's caches, flat
    overlay_papers.mkdir(parents=True, exist_ok=True)

    runs: list[dict] = []                          # one timings dict per repeat
    error: str | None = None
    for rep in range(1, repeats + 1):
        timings: dict = {}
        t0 = time.monotonic()
        # force=True        → re-run the text LLM (screen short-circuit bypassed, PK re-extracted)
        # screen_force=True → re-score relevance with THIS model (don't reuse cached scores)
        # max_iterations=1  → single pass; reuse the existing papers, no requery
        # out_dir=bench/pk  → PK records isolated from the canonical store
        # evidence (grobid text + vision charts) is reused (check_extracted is never forced)
        # Per-model isolation: a backend failure (API down, TLS, missing model, ...) must not
        # abort the sweep — record the error, still write a summary, and stop this combo's
        # repeats. The caller (scholar_agent_set / the sweep script) then moves to the next.
        try:
            # scholarv2/PD/PGx write their model caches to papers_dir (out_dir is a no-op for
            # scholarv2), so isolate + capture: the run writes the canonical caches, we copy the
            # popPK caches to bench/pk/ and the PD/PGx caches to bench/downstream/, then restore
            # the canonical caches to their pre-benchmark state.
            with _isolated_benchmark(slug, bench):
                if scholar_version == "v3":
                    # Supplement directories must be writable private copies: v3 can parse
                    # local SI but benchmark acquisition is disabled.
                    for src in (drug_dir / "papers").glob("*_supplement"):
                        if src.is_dir():
                            shutil.copytree(src, overlay_papers / src.name, dirs_exist_ok=True)
                scholar_agent_extract(
                    drug, backend=backend, model=model, ollama_url=ollama_url,
                    max_iterations=1, max_results=max_results, rounds=rounds, min_gain=min_gain,
                    grobid_url=grobid_url, vision_backend=vision_backend,
                    vision_model=vision_model, vision_url=vision_url,
                    judge=judge, max_papers=max_papers, screen=True,
                    screen_threshold=screen_threshold, force=True, screen_force=True,
                    out_dir=str(overlay_papers), timings_out=timings,
                    pk=pk, pd=pd, pgx=pgx,
                    extract_charts=False,  # reuse cached chart data only — no vision digitisation
                    vision=vision,         # --vision off turns the table re-read off too
                    scholar_version=scholar_version,
                    v3_max_calls=v3_max_calls, v3_max_chars=v3_max_chars,
                    benchmark_mode=True, papers=papers,
                )
        except Exception as e:
            error = f"{type(e).__name__}: {e}"
            timings["total"] = time.monotonic() - t0
            runs.append(timings)
            print(f"{_ts()} [benchmark] {slug} [{tag}] FAILED on repeat {rep}/{repeats}: "
                  f"{error}", flush=True)
            break
        timings["total"] = time.monotonic() - t0
        runs.append(timings)
        if repeats > 1:
            print(f"{_ts()} [benchmark] {slug} [{tag}] repeat {rep}/{repeats}: "
                  f"total={timings['total']:.1f}s", flush=True)

    # This model's fresh relevance scores were written into the private overlay (env override) —
    # mirror them into the flat run-report dir for convenience.
    rel = overlay_papers / "_pk_relevance.yaml"
    if rel.is_file():
        shutil.copy(rel, bench / "_pk_relevance.yaml")

    stats = _bench_stats(runs)                      # {task: {mean,min,max,n}}
    mean_s = {k: v["mean"] for k, v in stats.items()}
    # Extracted models captured by _isolated_benchmark: popPK in bench/pk/_validatev2.yaml (keyed
    # per paper), PD/PGx in bench/downstream/_validate{pd,pgx}.yaml (keyed per record). Count
    # extracted/rejected/other per domain from the provisional_status so runs are comparable.
    from pharmacolib.pk import scholarv2 as _v2, scholarpd as _pd, scholarpgx as _pgx
    domain_counts = {
        "popPK": _bench_domain_counts(overlay_papers / _v2.VALIDATE_FILE, "scholar_validation"),
        "PD": _bench_domain_counts(overlay_papers / _pd.VALIDATE_FILE, "pd_validation"),
        "PGx": _bench_domain_counts(overlay_papers / _pgx.VALIDATE_FILE, "pgx_validation"),
    }
    record_files = sorted(p.name for p in overlay_papers.glob("*.yaml"))
    summary = {
        "drug": slug, "backend": backend, "model": model or "default", "tag": tag,
        "scholar_version": scholar_version,
        "records": sum(domain_counts["popPK"].values()),   # popPK papers modelled (e+r+o)
        "domain_counts": domain_counts, "record_files": record_files,
        "rounds": rounds, "repeats": repeats, "error": error,
        "papers": sorted(papers) if papers is not None else "all",
        "timings_s": mean_s,                        # mean per task (set aggregator sums these)
        "tokens": (_agent.token_usage_for_drug(drug) or {}).get("total"),
        "timings_stats_s": stats,                   # mean/min/max/n per task
        "runs_s": [{k: round(v, 2) for k, v in sorted(r.items())} for r in runs],
        "generated_at": datetime.now(timezone.utc).isoformat(),
    }
    if scholar_version == "v3":
        from pharmacolib.pk._scholarv3.store import Store
        from pharmacolib.pk._scholarv3.metrics import ledger
        summary["integrity"] = ledger(Store(overlay_papers).read())
    (bench / "benchmark.json").write_text(json.dumps(summary, indent=2), encoding="utf-8")
    spread = "" if repeats == 1 else "  (mean of %d)" % repeats
    if error:
        status = f"FAILED ({error})"
    else:
        dc = domain_counts
        status = ("popPK {p[extracted]}/{p[rejected]}/{p[other]} "
                  "PD {d[extracted]}/{d[rejected]}/{d[other]} "
                  "PGx {g[extracted]}/{g[rejected]}/{g[other]} (e/r/o){s}").format(
                      p=dc["popPK"], d=dc["PD"], g=dc["PGx"], s=spread)
    print(f"{_ts()} [benchmark] {slug} [{tag}]: {status} → {bench} | "
          + "  ".join(f"{k}={v:.1f}s" for k, v in sorted(mean_s.items())), flush=True)
    return summary


def _bench_stats(runs: list[dict]) -> dict:
    """Per-task mean/min/max/n across the repeat runs."""
    keys: set[str] = set().union(*[set(r) for r in runs]) if runs else set()
    out: dict = {}
    for k in sorted(keys):
        vals = [r[k] for r in runs if k in r]
        if vals:
            out[k] = {"mean": round(sum(vals) / len(vals), 2),
                      "min": round(min(vals), 2), "max": round(max(vals), 2), "n": len(vals)}
    return out


# ── CLI ───────────────────────────────────────────────────────────────────────

def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("drug", help="drug generic name (resolved to knowledgebase/drugs/drug_<slug>)")
    ap.add_argument("--scholar-version", "--scholar", choices=["v2", "v3"], default="v2",
                    help="scholar implementation (default: v2); v3 uses evidence-adaptive PK/PD/PGx")
    ap.add_argument("--v3-max-calls", type=int, default=4,
                    help="v3 reader call budget per paper, including recovery/cross-check (default 4)")
    ap.add_argument("--v3-max-chars", type=int, default=90000,
                    help="v3 evidence characters per reader call (default 90000)")
    ap.add_argument("--refresh-papers", action="store_true",
                    help="force step 2 only: re-fetch PubMed, re-download all listed "
                         "papers, prune any PDFs not in pubmed_results.yaml, then exit "
                         "(skips extraction / PK params)")
    ap.add_argument("--dry-run", action="store_true",
                    help="with --refresh-papers: preview the prune without deleting")
    ap.add_argument("--redownload", action="store_true",
                    help="with --refresh-papers: force re-download of EVERY PK/PD/PGx PDF "
                         "(download force=True — retries all sources, ignores the failed-source "
                         "memory), not just newly-listed ones.")
    ap.add_argument("--cached-only", action="store_true",
                    help="with --refresh-papers: refresh the PubMed listing but skip EVERY "
                         "already-logged article (PDF or metadata-only) with no network calls "
                         "— only genuinely new articles get a download attempt. Opposite of "
                         "--redownload; cached full text/figures are always reused regardless. "
                         "Ignored if --redownload is also given.")
    ap.add_argument("--ncbi-key", help="NCBI eUtils API key (raises PubMed rate limit)")
    ap.add_argument("--s2-key", help="Semantic Scholar API key (raises download rate limit)")
    ap.add_argument("--max-iterations", type=int, default=3,
                    help="max repeat-until iterations of papers->extracted->PK "
                         "(stops early once PK params are found; default 3)")
    ap.add_argument("--max-results", type=int, default=DEFAULT_MAX_RESULTS,
                    help=f"PubMed hits listed per query (default {DEFAULT_MAX_RESULTS}, "
                         f"thresholds.yaml pubmed_max_results); further pages come from "
                         f"literature.paging while relevant papers are few")
    ap.add_argument("--rounds", type=int, default=None,
                    help="max extraction rounds; keep the best per source (default 1 — a "
                         "2nd round only helps if the per-round LLM call is varied, see "
                         "agent.agent_extract docstring)")
    ap.add_argument("--min-gain", type=float, default=0.5,
                    help="min quality gain (0-10 scale) to overwrite an existing file (default 0.5)")
    # forwarded to extract_full() via extract_pk_params():
    ap.add_argument("--backend", choices=["ollama", "local", "openai", "einfracz", "anthropic", "claudecli"], default=DEFAULT_BACKEND)
    ap.add_argument("--model", help="model id (backend-specific default if omitted)")
    ap.add_argument("--ollama-url",
                    default=ollama_host())
    ap.add_argument("--pdf-backend", choices=["auto", "grobid", "pdfplumber"], default="auto")
    ap.add_argument("--grobid-url", default=GROBID_DEFAULT_URL)
    ap.add_argument("--vision-backend", choices=["ollama", "local", "claude", "openai", "einfracz"], default=None,
                    help="enable figure/chart digitisation with this vision backend")
    ap.add_argument("--vision-model", default=None,
                    help="figure/chart model (default: --model, since most models "
                         "are multimodal)")
    ap.add_argument("--vision-url", default=None,
                    help="vision host (default: --ollama-url)")
    ap.add_argument("--vision", choices=list(VISION_MODES), default=None,
                    help="what the vision model is used for: 'tables' (default; re-read a "
                         "located parameter table the TEI has no grid for — the one vision "
                         "output the pipeline consumes), 'charts' (digitise every figure into "
                         "chart_data.json — nothing downstream reads it), 'all', 'off'. Env: "
                         "PK_SCHOLAR_VISION.")
    ap.add_argument("--no-judge", action="store_true", help="skip the LLM-as-judge scoring step")
    ap.add_argument("--max-papers", type=int, default=None)
    ap.add_argument("--out-dir", help="output dir for pk/{author}_{year}_pk.yaml (default: drug pk/)")
    ap.add_argument("--no-screen", action="store_true",
                    help="skip the popPK-relevance pre-screen (extract every paper)")
    ap.add_argument("--screen-threshold", type=int, default=5,
                    help="min relevance score (0-10) for a paper to proceed to "
                         "extraction (default 5)")
    ap.add_argument("--force", action="store_true",
                    help="re-run the modelling yaml stages (locate→transcribe→interpret→"
                         "validate) even when accepted PK records already exist. Does NOT "
                         "re-screen papers nor re-extract PDF evidence (text/figures/tables/"
                         "charts) — those are reused. Use --force-extract-pdf / --force-screen "
                         "for those.")
    ap.add_argument("--force-extract-pdf", action="store_true",
                    help="re-extract PDF evidence (fulltext, figures, tables, charts) — "
                         "overwrites cached extracted artifacts and re-digitises figures "
                         "with the vision model. Expensive; off by default.")
    ap.add_argument("--force-screen", action="store_true",
                    help="re-run the scholarv2 compound/popPK screen (rewrites _screenv2.yaml) "
                         "instead of reusing the cached classification.")
    ap.add_argument("--only-rejected", action="store_true",
                    help="re-run the WHOLE scholarv2 pipeline (acquire→screen→locate→transcribe→"
                         "interpret→validate) for ONLY the papers a previous validate() marked "
                         "'rejected' (from _validatev2.yaml). Forces the yaml + screen stages to "
                         "re-run for those stems; reuses PDF evidence unless --force-extract-pdf.")
    ap.add_argument("--paper", metavar="STEM",
                    help="restrict the ENTIRE pipeline (PK + PD + PGx) to a SINGLE paper stem "
                         "(e.g. --paper Zhang_2025). No PubMed query, no fetch/download, no other "
                         "paper considered. Implies --cached-only and forces the yaml stages. The "
                         "paper's text must already be in the drug's papers/ dir: {STEM}.pdf, "
                         "{STEM}_abstract.txt (plain text) or an abstract in {STEM}_metadata.yaml.")
    ap.add_argument("--legacy-pk", action="store_true",
                    help="use the original pk.agent PK extraction (extract_pk_params) for "
                         "step 4 instead of the default scholarv2 pipeline "
                         "(screen→locate→transcribe→interpret→validate).")
    ap.add_argument("--no-pd", action="store_true",
                    help="skip the population-PD extraction (scholarpd) that otherwise runs "
                         "after a successful PK pipeline (also disabled via PK_SCHOLAR_PD=0).")
    ap.add_argument("--no-pgx", action="store_true",
                    help="skip the pharmacogenomic-effect extraction (scholarpgx) that "
                         "otherwise runs after PK/PD (also disabled via PK_SCHOLAR_PGX=0).")
    ap.add_argument("--no-pk", action="store_true",
                    help="PD/PGx-ONLY: skip the PK pipeline and run PD+PGx against the PK "
                         "models a previous run already wrote (_interpretv2.yaml). Use to add "
                         "PD/PGx to a set whose PK was already extracted, without redoing PK.")
    ap.add_argument("--no-reviews", action="store_true",
                    help="skip the secondary review-paper extraction (review_params) that "
                         "otherwise runs after PK (also disabled via PK_SCHOLAR_REVIEW=0).")
    ap.add_argument("--benchmark", action="store_true",
                    help="BENCHMARK mode: re-run only the non-vision LLM steps (relevance "
                         "screen + PK extraction + judge) FORCED-fresh with --backend/"
                         "--model, reusing all cached papers/GROBID text/vision data. "
                         "Output is isolated under --out/{backend}__{model}/ and per-task "
                         "+ total times are recorded for comparison.")
    ap.add_argument("--out", default=str(paths.benchmark_root()),
                    help="benchmark output root (default: benchmark/)")
    ap.add_argument("--repeats", type=int, default=1,
                    help="--benchmark: run each drug N times and report mean/min/max per "
                         "task to quantify sampling noise (default 1)")
    ap.add_argument("--all-papers", action="store_true",
                    help="--benchmark: read EVERY paper of the drug, not only the papers its curated truth "
                         "names (the default: nothing else is scored). Drugs without truth always "
                         "read every paper.")
    ap.add_argument("--effort", choices=["minimal", "low", "medium", "high"],
                    default=(os.environ.get("OPENAI_REASONING_EFFORT") or "").strip() or None,
                    help="OpenAI reasoning effort for gpt-5/o-series models (default: env "
                         "OPENAI_REASONING_EFFORT, else the API's per-model default). Ignored "
                         "by non-reasoning models. Also folded into the benchmark output tag.")
    ap.add_argument("--no-xcheck", action="store_true",
                    help="skip the two-model cross-check (sets PK_SCHOLAR_XCHECK=0). The check "
                         "re-runs the LLM stages with a second model to mark each extraction "
                         "'confirmed'/'unconfirmed'; it roughly doubles cost and the FIRST "
                         "extraction stays authoritative either way, so skipping loses only the "
                         "agreement signal. Applies to PK, PD and PGx. --benchmark forces it "
                         "off (a benchmark measures one model).")
    ap.add_argument("--xcheck-model", default=None,
                    help="model for the cross-check's second reading (env "
                         "PK_SCHOLAR_XCHECK_MODEL). Default: the other family — a qwen (or "
                         "any non-gpt-oss) primary is checked by gpt-oss:120b, a gpt-oss "
                         "primary by qwen3.8:27b-mtp-q8_0.")
    ap.add_argument("--no-fallback", action="store_true",
                    help="never reroute an unreachable Ollama host to the local fallback "
                         "(which would silently swap the MODEL). Instead log loudly and poll "
                         "the host every --wait-seconds until it answers, then retry the same "
                         "call — so a dropped connection can be fixed by hand mid-run.")
    ap.add_argument("--wait-seconds", type=float, default=20,
                    help="--no-fallback poll interval in seconds (default 20)")
    ap.add_argument("--wait-max-seconds", type=float, default=0,
                    help="--no-fallback: give up after this many seconds (default 0 = wait "
                         "indefinitely)")
    args = ap.parse_args()
    preload_stage_modules()          # one code version for the whole run (_STAGE_MODULES)

    if args.no_xcheck:
        # Read at call time by scholarv2/scholarpd/scholarpgx, so setting it here is in time.
        os.environ["PK_SCHOLAR_XCHECK"] = "0"
    if getattr(args, "benchmark", False):
        # A benchmark measures ONE model. scholarv2 already skipped the check when writing to
        # an overlay (out_dir), but scholarpd/scholarpgx did not, so a benchmark run was
        # spending half its calls on a second model and stamping the overlay with its verdicts.
        os.environ["PK_SCHOLAR_XCHECK"] = "0"
    if getattr(args, "xcheck_model", None):
        os.environ["PK_SCHOLAR_XCHECK_MODEL"] = args.xcheck_model
    if args.legacy_pk and args.scholar_version == "v3":
        ap.error("--legacy-pk cannot be combined with --scholar-version v3")
    if args.no_fallback:
        os.environ[_agent.NO_FALLBACK_ENV] = "1"
        os.environ[_agent.WAIT_SECONDS_ENV] = str(args.wait_seconds)
        if args.wait_max_seconds:
            os.environ[_agent.WAIT_MAX_ENV] = str(args.wait_max_seconds)

    # Effort is consumed by OpenAIBackend via the env var, so every backend built anywhere in
    # the pipeline (primary, secondary cross-check, judge, PD/PGx) picks it up uniformly.
    if args.effort:
        os.environ["OPENAI_REASONING_EFFORT"] = args.effort

    if args.benchmark:
        result = scholar_benchmark(
            args.drug, backend=args.backend, model=args.model, ollama_url=args.ollama_url,
            out_root=args.out, grobid_url=args.grobid_url,
            vision_backend=args.vision_backend or DEFAULT_BACKEND, vision_model=args.vision_model,
            vision_url=args.vision_url,
            rounds=args.rounds if args.rounds is not None else 1, repeats=args.repeats,
            min_gain=args.min_gain, judge=not args.no_judge, max_papers=args.max_papers,
            screen_threshold=args.screen_threshold, max_results=args.max_results,
            pk=not args.no_pk, pd=not args.no_pd, pgx=not args.no_pgx, vision=args.vision,
            scholar_version=args.scholar_version,
            v3_max_calls=args.v3_max_calls, v3_max_chars=args.v3_max_chars,
            truth_only=not args.all_papers)
        if args.scholar_version == "v3" and result.get("error"):
            raise SystemExit(1)
        return

    if args.refresh_papers:
        refresh_papers(args.drug, ncbi_key=args.ncbi_key, s2_key=args.s2_key,
                       max_results=args.max_results, dry_run=args.dry_run,
                       redownload=args.redownload, cached_only=args.cached_only)
        return

    decisions = scholar_agent_extract(
        args.drug, max_iterations=args.max_iterations, max_results=args.max_results,
        rounds=args.rounds if args.rounds is not None else 1, min_gain=args.min_gain,
        out_dir=args.out_dir,
        backend=args.backend, model=args.model, ollama_url=args.ollama_url,
        pdf_backend=args.pdf_backend, grobid_url=args.grobid_url,
        vision_backend=args.vision_backend, vision_model=args.vision_model,
        vision_url=args.vision_url, judge=not args.no_judge, max_papers=args.max_papers,
        screen=not args.no_screen, screen_threshold=args.screen_threshold,
        force=args.force, force_extract_pdf=args.force_extract_pdf,
        force_screen=args.force_screen, only_rejected=args.only_rejected,
        vision=args.vision,
        legacy_pk=args.legacy_pk, pd=not args.no_pd, pgx=not args.no_pgx,
        pk=not args.no_pk, reviews=not args.no_reviews, paper=args.paper,
        scholar_version=args.scholar_version,
        v3_max_calls=args.v3_max_calls, v3_max_chars=args.v3_max_chars,
        cached_only=args.cached_only,
    )

    if not decisions:
        print("No PK parameters were produced.")
        # A single-paper run that finds no popPK model has still done its job (PD and PGx ran,
        # and a review or PD-only paper has none): not a failure for orchestrate.sh to report.
        sys.exit(0 if args.paper else 1)
    print(f"\nDone: {len(decisions)} source file(s) considered.")


if __name__ == "__main__":
    main()
