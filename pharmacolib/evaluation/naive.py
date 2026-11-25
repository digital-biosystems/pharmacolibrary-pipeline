#!/usr/bin/env python3
"""
pk/scholar_naive.py — the ONE-CALL scholar: a benchmark baseline, never a producer.

The staged scholar (scholarv2 → scholarpd → scholarpgx) reads a paper in five narrow LLM steps
with deterministic code and validators between them. This module is the control: per paper,
ONE LLM call whose input is a well-formed prompt plus the paper's full text, whose output is a
schema-constrained JSON with popPK + PD + PGx records at once. It exists so that

  * the staged pipeline can be scored against a floor on the same curated truth, and
  * different backends/models can be ranked on a single, cheap, deterministic-input task.

It writes ONLY to a benchmark overlay, benchmark/naive__{backend}__{model}[__links]/kb/…, in
exactly the cache shapes the evaluators read (_interpretv2 / _interpretpd / _interpretpgx +
validate stubs), so `evaluation.score_benchmark --tag naive__… --domain pk|pd|pgx` scores it like any
other tag and the comparison table lists it beside the staged ones. The canonical
knowledgebase is never touched.

Input per paper: the TEI on disk — extracted/{stem}_extracted.tei.xml,
which is JATS-derived when Europe PMC had the XML (extract/jats.py converts to the same TEI
shape) and GROBID otherwise — serialised with its structure kept: title, abstract, body
paragraphs under their section heads, EVERY table as a pipe-delimited block with its caption,
formulas verbatim. References/acknowledgements dropped. Then {stem}_extracted.txt, then the
metadata abstract (stamped abstract-only). Truncated at --max-chars, paragraphs first and
tables last; the serialised text is saved next to the output so two models get byte-identical
input.

Post-processing is the pipeline's own deterministic code (N4): scholarv2.link_parameter for
every parameter label, scholarpd.link_biomarker for the response, the pipeline's key
conventions ({stem}[::population], {stem}::{response}, {stem}::{gene}::{target}). With
--llm-links the prompt carries the Q-code catalog and the model assigns ids itself (N5); the
deterministic linker then only fills what the model left blank.

Usage:
  python -m pharmacolib.evaluation.naive --source ddd --truth-only
  python -m pharmacolib.evaluation.naive --drug metformin --backend openai --model gpt-5.4
  python -m pharmacolib.evaluation.naive --source ddd --truth-only --llm-links --force
  python -m pharmacolib.evaluation.score_benchmark --tag naive__ollama__qwen3_8_27b_mtp_q8_0 --by-paper
  python -m pharmacolib.evaluation.score_benchmark --tag naive__ollama__qwen3_8_27b_mtp_q8_0 --domain pd
"""
from __future__ import annotations

from pharmacolib.llm_defaults import ollama_host

from pharmacolib.llm_defaults import DEFAULT_BACKEND
import argparse
import hashlib
import json
import os
import re
import sys
import time
import xml.etree.ElementTree as ET
from datetime import datetime
from pathlib import Path

import yaml

from pharmacolib import paths
from pharmacolib.pk import agent as _agent
from pharmacolib.evaluation import truth as ct
from pharmacolib.pk import scholarpd as spd
from pharmacolib.pk import scholarpgx as spgx
from pharmacolib.pk import scholarv2 as v2
from pharmacolib.pk.agent import DEFAULT_MODELS, make_backend, slugify
from pharmacolib.pk.scholar_agent import (
    _bench_symlink, bench_overlay_dir, bench_tag,
)

TAG_PREFIX = "naive"
RAW_FILE = "_naive_raw.yaml"           # per stem: verbatim model JSON, prompt hash, tokens, time
INPUT_SUFFIX = "_naive_input.txt"
DEFAULT_MAX_CHARS = 120_000
DEFAULT_TRUTH_ROOT = paths.TRUTH_ROOT
# The Ollama backend's context is fixed at 32k unless PK_OLLAMA_NUM_CTX says otherwise; a whole
# paper at --max-chars 120k is ~30k tokens plus the answer, so the naive run asks for more.
DEFAULT_NUM_CTX = "65536"
# One whole-paper call answers in minutes, not seconds — the backend's 600 s read timeout
# (PK_OLLAMA_TIMEOUT) cut off a 36 k-char paper on a slow host. Raised unless the caller set it.
DEFAULT_TIMEOUT_S = "1800"
# Below this the extracted text is a stub (a cover page, a paywall notice) — same floor as the
# staged screen's PK_SCREEN_MIN_CHARS; the abstract is the better input then.
MIN_TEXT_CHARS = int(os.environ.get("PK_SCREEN_MIN_CHARS", "400") or 400)

_TEI = v2._TEI_NS
_XMLID = v2._XMLID
_DROP_HEADS = re.compile(r"^(references?|bibliograph|acknowledg|funding|conflicts? of interest|"
                         r"competing interests?|author contributions?|declaration|disclosure|"
                         r"supplementary (material|information|data)|data availability)",
                         re.IGNORECASE)


def _ts() -> str:
    return datetime.now().strftime("%Y-%m-%d %H:%M:%S")


def _log(msg: str) -> None:
    print(f"[{_ts()}] [naive] {msg}", flush=True)


# ── 1. input text ──────────────────────────────────────────────────────────────────────────

def _txt(el) -> str:
    return " ".join("".join(el.itertext()).split()) if el is not None else ""


def _tei_blocks(root) -> tuple[list[str], list[str], list[str]]:
    """(front, paragraphs, tables) — each item one text block. Tables carry their caption
    and every row as a pipe-delimited line; formulas are appended verbatim to the paragraphs."""
    front, paras, tables = [], [], []
    title = root.find(".//tei:sourceDesc//tei:analytic/tei:title", _TEI)
    if title is None:
        title = root.find(".//tei:titleStmt/tei:title", _TEI)
    if _txt(title):
        front.append("TITLE: " + _txt(title))
    abstract = root.find(".//tei:profileDesc/tei:abstract", _TEI)
    if _txt(abstract):
        front.append("ABSTRACT: " + _txt(abstract))
    body = root.find(".//tei:text/tei:body", _TEI)
    if body is None:
        return front, paras, tables
    for div in body.findall("tei:div", _TEI):
        head = _txt(div.find("tei:head", _TEI))
        if head and _DROP_HEADS.match(head):
            continue
        if head:
            paras.append(f"## {head}")
        for p in div.findall("tei:p", _TEI):
            t = _txt(p)
            if t:
                paras.append(t)
        for f in div.findall(".//tei:formula", _TEI):
            t = _txt(f)
            if t:
                paras.append("FORMULA: " + t)
    # formulas that sit outside a div (GROBID puts some at body level)
    for f in body.findall("tei:formula", _TEI):
        t = _txt(f)
        if t:
            paras.append("FORMULA: " + t)
    for fig in root.findall(".//tei:figure", _TEI):
        cap = _txt(fig.find("tei:head", _TEI))
        desc = _txt(fig.find("tei:figDesc", _TEI))
        if fig.get("type") == "table":
            rows = v2._full_rows(root, fig.get(_XMLID)) if fig.get(_XMLID) else []
            lines = [f"TABLE: {cap} {desc}".strip()]
            for r in rows:
                if any(c.strip() for c in r):
                    lines.append(" | ".join(c.strip() for c in r))
            note = fig.find("tei:note", _TEI)
            if _txt(note):
                lines.append("NOTE: " + _txt(note))
            if len(lines) > 1:
                tables.append("\n".join(lines))
        elif cap or desc:
            tables.append(f"FIGURE: {cap} {desc}".strip())
    return front, paras, tables


def _extracted_tables(drug_dir: Path, stem: str) -> tuple[list[str], set[str]]:
    """The pipeline's own table exports (extracted/{stem}_table_N.md and the vision page
    re-reads {stem}_table_pP_N.md — the evidence the staged transcribe reads when GROBID's grid
    is missing or mangled) as text blocks, plus the 'table N' labels they cover. Same cached
    evidence as scholar_benchmark reuses; no vision call is made here.

    These WIN over a TEI table with the same label: GROBID's <figure type="table"> for
    tolvaptan Van_2013's Table 2 is the abstract sentence pasted under the caption, while
    Van_2013_table_p8_1.md holds the real grid (θ −6.69, −8.72 …). Keeping the TEI version and
    dropping the export — the earlier rule — meant neither model ever saw the table."""
    out, labels = [], set()
    for md in sorted((drug_dir / "extracted").glob(f"{stem}_table_*.md")):
        try:
            txt = md.read_text(encoding="utf-8", errors="replace").strip()
        except OSError:
            continue
        if not txt:
            continue
        first = txt.splitlines()[0].lstrip("# ").strip()
        lbl = v2._table_label(first)
        if lbl:
            labels.add(lbl)
        out.append("TABLE: " + txt.lstrip("# "))
    return out, labels


def _assemble(front: list[str], paras: list[str], tables: list[str],
              max_chars: int) -> tuple[str, dict]:
    """Join the blocks under a char budget — paragraphs give way first, tables last."""
    meta = {"truncated": False, "chars_dropped": 0}
    head = "\n\n".join(front)
    tab = "\n\n".join(tables)
    body = "\n\n".join(paras)
    full = len(head) + len(tab) + len(body) + 6
    if full <= max_chars:
        return "\n\n".join(x for x in (head, body, tab) if x), meta
    budget = max_chars - len(head) - len(tab) - 6
    if budget > 2000:                           # keep the tables whole, cut the prose
        cut = body[:budget]
        meta.update(truncated=True, chars_dropped=len(body) - budget)
        return "\n\n".join(x for x in (head, cut, tab) if x), meta
    # tables alone exceed the budget: keep the front + as many tables as fit, then the prose
    out = [head]
    used = len(head)
    kept = 0
    for t in tables:
        if used + len(t) + 2 > max_chars:
            break
        out.append(t); used += len(t) + 2; kept += 1
    rest = max_chars - used - 2
    if rest > 500:
        out.append(body[:rest]); used += min(rest, len(body))
    meta.update(truncated=True, chars_dropped=full - used,
                tables_dropped=len(tables) - kept)
    return "\n\n".join(x for x in out if x), meta


def build_input(drug_dir: Path, stem: str, *, max_chars: int,
                include_supplement: bool = False) -> tuple[str, dict]:
    """The paper's text for the one call, plus {source, truncated, chars_dropped, chars}."""
    meta: dict = {"source": None}
    root = None
    for d in (drug_dir / "extracted", drug_dir / "papers"):
        tei = d / f"{stem}_extracted.tei.xml"
        if tei.is_file():
            try:
                root = ET.fromstring(tei.read_text(encoding="utf-8", errors="replace"))
                meta["source"] = "tei"
            except ET.ParseError:
                root = None
            break
    text = ""
    if root is not None:
        front, paras, tables = _tei_blocks(root)
        extra, covered = _extracted_tables(drug_dir, stem)
        if extra:
            # the export wins; a TEI table with the same 'table N' label is the worse copy
            tei_keep = [t for t in tables
                        if not (t.startswith("TABLE") and v2._table_label(t.splitlines()[0]) in covered)]
            meta["tei_tables_replaced"] = len(tables) - len(tei_keep)
            tables = extra + tei_keep
            meta["tables_from_extract"] = len(extra)
        if include_supplement:
            sup = v2._supplement_text(drug_dir, stem, v2.GROBID_DEFAULT_URL
                                      if hasattr(v2, "GROBID_DEFAULT_URL") else "http://localhost:8070")
            if sup:
                paras.append("## SUPPLEMENT\n" + sup)
        if paras or tables:
            text, tmeta = _assemble(front, paras, tables, max_chars)
            meta.update(tmeta, n_tables=len([t for t in tables if t.startswith("TABLE")]))
    if not text:
        for d in (drug_dir / "extracted", drug_dir / "papers"):
            txt = d / f"{stem}_extracted.txt"
            if txt.is_file():
                raw = txt.read_text(encoding="utf-8", errors="replace").strip()
                if len(raw) >= MIN_TEXT_CHARS:
                    meta["source"] = "text"
                    text = raw[:max_chars]
                    meta.update(truncated=len(raw) > max_chars,
                                chars_dropped=max(0, len(raw) - max_chars))
                break
    if not text:
        md = drug_dir / "papers" / f"{stem}_metadata.yaml"
        ab = drug_dir / "papers" / f"{stem}_abstract.txt"
        abstract = ""
        title = ""
        if md.is_file():
            try:
                m = yaml.safe_load(md.read_text(encoding="utf-8")) or {}
                abstract = str(m.get("abstract") or "")
                title = str(m.get("title") or "")
            except yaml.YAMLError:
                pass
        if not abstract and ab.is_file():
            abstract = ab.read_text(encoding="utf-8", errors="replace")
        if abstract.strip():
            meta["source"] = "abstract-only"
            text = (f"TITLE: {title}\n\n" if title else "") + "ABSTRACT: " + abstract.strip()
    meta["chars"] = len(text)
    return text, meta


# ── 2. prompt + schema ─────────────────────────────────────────────────────────────────────

SYSTEM_PROMPT = """You are a pharmacometric curator. You read ONE scientific paper and report, in a single JSON object, every FITTED MODEL ESTIMATE it reports for the drug named by the user, in three domains:

1. popPK — population / compartmental pharmacokinetic model parameters of the DRUG (or its named metabolites). Report the typical (population) value of each structural parameter (clearances, volumes, rate constants, absorption ka / lag / transit, bioavailability), the covariate coefficients (θ on weight, age, renal function …) and any parameter defined by an equation. One record per population / analysis / final model: if the paper fits separate models for two populations or reports two estimation methods, emit two records — but a JOINT parent + metabolite model is ONE record (set compound on the record to the parent and keep the metabolite's parameters in the same list; their labels say which compound they belong to). Fractions metabolised (fm), formation rate constants and metabolite volumes/clearances are popPK parameters of that joint model. Do NOT report: inter-individual variability, residual error, RSE / CI / shrinkage, bootstrap values, or non-compartmental summary statistics (AUC, Cmax) unless the paper fits no model at all.
2. PD — pharmacodynamic (exposure–response) model parameters: which response/biomarker, which model family, and its parameters (Emax, EC50, E0, gamma, keo, kin/kout, slope …). One record per modelled response.
3. PGx — pharmacogenomic effects: a gene whose genotype/phenotype changes a PK or PD parameter, with the effect per category exactly as the paper parameterises it (a fractional multiplier, an additive shift, an exponent), and the reference category. A safety allele (HLA hypersensitivity) is a record with safety_allele=true and no effects.

Where the numbers come from:
- THE PARAMETER-ESTIMATE TABLE(S) are the source of every popPK/PD value when the paper has one. Never take numbers from the abstract, the discussion, a figure legend, or a summary sentence when a table exists; never take initial estimates, starting values, prior/literature values or bootstrap medians. When the paper tabulates more than one fitted parameter set (SAEM / FOCEI, base model / final model, two populations), emit one record per set and name it in `analysis` — a tabulated base model is a record of its own, not something to skip. A MODEL-BUILDING table (Run 1, Run 2 … Run N; base → intermediate → final steps of one analysis) is the exception: it yields ONE record, the final run.
- `population` and `analysis` are the paper's own SHORT labels as printed ("IBU05", "SAEM", "NYHA class 1–2", "final model"), never a descriptive sentence and never a sample size — the label is the key another reader will look the record up by.
- Copy names, values and units VERBATIM from the paper (the printed number and the printed unit, e.g. "17,200 mL" → value "17200", unit "mL"). Never convert units. Never invent a value. `value` is ONE number as printed: no ranges ("92.6% to 108%"), no fractions written as text ("3/4"), no prose — a quantity the paper gives only as a range or a sentence is omitted, not paraphrased.
- Only estimates ABOUT THE NAMED DRUG (or its metabolites, flagged by compound). A paper that models a different drug and merely mentions this one has no records.

How a popPK record is structured:
- `kind: structural` rows are the REFERENCE / typical individual's values only — one row per parameter (CL, V, Q, ka, F, Tlag …). Typical values quoted for sub-groups ("CL/F for NYHA class 3–4", "CL in poor metabolisers") are NOT extra structural rows; they are the result of a covariate and belong under it (or are omitted).
- `kind: covariate` rows are the covariate coefficients exactly as the parameter table lists them — one row per covariate CATEGORY or continuous term, with the printed θ (an exponent, a fractional change, an additive shift, a relative factor), never a summary percentage from the text. `symbol` for a covariate row is the paper's PRINTED symbol, verbatim, when the table has one ("θ3", "θRFexp", "TVCL", "θPNA"); only when the paper prints none, compose it from the PARAMETER it acts on, the COVARIATE and the FORM: "theta_CL_F_body_weight_power", "theta_V1_F_CHF_NYHA_1_2_shift". Never rename a printed symbol into a description, and never reuse the parameter's own symbol (do not write symbol "CL/F" on a weight exponent).
- When a parameter is DEFINED by a covariate equation (CL = TVCL·(WT/70)^0.75·(PNA/6.8)^θ), the typical value (TVCL) is STILL the structural row for that parameter; add the equation as an extra `kind: equation` row (equation verbatim, `value` empty) and each θ as a covariate row with its own symbol ("CL_PNA_power").
- Half-lives, AUC, Cmax reported IN the parameter table (as model outputs) are reported like any other row; those quoted only in the text or a figure legend are not.
- If the paper reports separate parameter sets per genotype / phenotype group (EM / IM / PM, *1/*1 vs *1/*2), emit one popPK record per group with `population` = the group label, and put the genotype→parameter effect itself under PGx — not as a popPK covariate row.

Other rules:
- If the paper reports no fitted model in a domain, that domain's list is empty. A review, a case report, an in-vitro study, or a paper with no parameter estimates yields empty lists.
- species: "human" for clinical / volunteer / patient data, otherwise the species. Non-human parameters still go in the record with the species set.
- paper_class: drug_pk (PK of the drug), metabolite_pk, biomarker_turnover (a biomarker's own kinetics), exposure_response, review, other.
- Keep the answer compact: no prose outside the JSON."""

LINK_HINT = """
Assign parameter_id from this catalog (the Q-code whose name/synonyms match the paper's label; leave it "" if none fits; Q900 is for a covariate coefficient or any other equation variable):
"""


def _param_schema(llm_links: bool) -> dict:
    props = {
        "name": {"type": "string", "description": "parameter label verbatim from the paper"},
        "symbol": {"type": "string", "description": "short symbol as printed (CL/F, Vc, ka, θ3 …)"},
        "value": {"type": "string", "description": "the printed number, verbatim; empty for an equation-defined parameter"},
        "unit": {"type": "string", "description": "the printed unit, verbatim; empty if none printed"},
        "kind": {"type": "string", "enum": ["structural", "covariate", "equation", "other"]},
        "equation": {"type": "string", "description": "the defining equation when kind=equation, else empty"},
    }
    req = ["name", "symbol", "value", "unit", "kind"]
    if llm_links:
        props["parameter_id"] = {"type": "string", "description": "Q-code from the catalog, or empty"}
    return {"type": "object", "properties": props, "required": req}


def output_schema(llm_links: bool = False) -> dict:
    p = _param_schema(llm_links)
    return {
        "type": "object",
        "properties": {
            "paper_class": {"type": "string",
                            "enum": ["drug_pk", "metabolite_pk", "biomarker_turnover",
                                     "exposure_response", "review", "other"]},
            "species": {"type": "string"},
            "compound_measured": {"type": "string"},
            "popPK": {"type": "array", "items": {
                "type": "object",
                "properties": {
                    "population": {"type": "string", "description": "who was modelled (e.g. 'adults', 'neonates', 'healthy volunteers'); empty if not stated"},
                    "analysis": {"type": "string", "description": "what distinguishes this parameter set from the paper's others — the table column or model label, verbatim (e.g. 'SAEM', 'FOCEI', 'final model', 'base model', 'IV'); empty if the paper reports one set"},
                    "compound": {"type": "string", "description": "drug or metabolite these parameters describe"},
                    "model": {"type": "string", "description": "e.g. 1-compartment first-order absorption, 2-compartment IV, transit"},
                    "parameterization": {"type": "string", "enum": ["clearance", "rate_constant", "apparent", "mixed", "unknown"]},
                    "parameters": {"type": "array", "items": p},
                },
                "required": ["population", "analysis", "compound", "model", "parameterization",
                             "parameters"]}},
            "PD": {"type": "array", "items": {
                "type": "object",
                "properties": {
                    "response": {"type": "string", "description": "the modelled response / biomarker, verbatim"},
                    "response_abbrev": {"type": "string"},
                    "response_unit": {"type": "string"},
                    "population": {"type": "string"},
                    "model_family": {"type": "string",
                                     "enum": sorted(spd._MODEL_FAMILIES) + ["unknown"]},
                    "effect_direction": {"type": "string", "enum": ["inhibition", "stimulation", "unknown"]},
                    "effect_form": {"type": "string", "enum": ["additive", "proportional", "unknown"]},
                    "driver_compound": {"type": "string"},
                    "driver_kind": {"type": "string",
                                    "enum": ["concentration", "effect_compartment", "dose", "none"]},
                    "population_model": {"type": "boolean", "description": "true for a population (NLME) PD fit, false for a descriptive / individual fit"},
                    "parameters": {"type": "array", "items": p},
                },
                "required": ["response", "response_abbrev", "response_unit", "population",
                             "model_family", "effect_direction", "effect_form", "driver_compound",
                             "driver_kind", "population_model", "parameters"]}},
            "PGx": {"type": "array", "items": {
                "type": "object",
                "properties": {
                    "gene": {"type": "string"},
                    "mechanism": {"type": "string",
                                  "enum": ["metabolism", "transport", "formation", "target", "safety_allele", "unknown"]},
                    "applies_to": {"type": "string", "enum": ["pk", "pd", "none"]},
                    "target_parameter_name": {"type": "string", "description": "the parameter the genotype changes, verbatim (CL/F, fm1, EC50 …)"},
                    "reference_category": {"type": "string", "description": "the genotype/phenotype the effects are relative to"},
                    "phenotype_system": {"type": "string", "description": "CPIC, DPWG, activity score, star alleles, genotype …"},
                    "form": {"type": "string", "enum": ["categorical_fractional", "additive_shift", "power", "unknown"]},
                    "effects": {"type": "array", "items": {
                        "type": "object",
                        "properties": {
                            "category": {"type": "string", "description": "phenotype or genotype label as printed (PM, IM, *1/*2 …)"},
                            "value": {"type": "string", "description": "the printed effect, verbatim"},
                            "unit": {"type": "string"},
                            "parameter": {"type": "string", "description": "the parameter this effect acts on, verbatim (fm1, CL/F …) — when the gene affects several parameters, name it on every effect"},
                        },
                        "required": ["category", "value", "parameter"]}},
                    "safety_allele": {"type": "boolean"},
                    "quantitative": {"type": "boolean", "description": "false when the paper reports an association only, no parameter effect"},
                },
                "required": ["gene", "mechanism", "applies_to", "target_parameter_name",
                             "reference_category", "phenotype_system", "form", "effects",
                             "safety_allele", "quantitative"]}},
        },
        "required": ["paper_class", "species", "popPK", "PD", "PGx"],
    }


def _catalog_text() -> str:
    o = v2._load_ontology()
    lines = []
    for pid, r in sorted(o["id_row"].items(), key=lambda kv: int(re.sub(r"\D", "", kv[0]) or 0)):
        try:
            syn = json.loads(r.get("parameter_synonyms") or "[]")
        except json.JSONDecodeError:
            syn = []
        syn_s = ", ".join(str(s) for s in syn[:6])
        lines.append(f"{pid}: {r.get('parameter_name','')}"
                     + (f" ({syn_s})" if syn_s else "")
                     + (f" [{r.get('units')}]" if r.get("units") else ""))
    return "\n".join(lines)


def user_prompt(drug: str, manifest: dict, text: str, *, llm_links: bool) -> str:
    names = [drug]
    for k in ("synonyms", "brands", "brand_names"):
        v = manifest.get(k) or []
        if isinstance(v, str):
            v = [v]
        names += [str(x) for x in v if x][:12]
    seen, uniq = set(), []
    for n in names:
        if n.lower() not in seen:
            seen.add(n.lower()); uniq.append(n)
    head = (f"DRUG: {drug}\nALSO KNOWN AS: {', '.join(uniq[1:]) or '—'}\n\n"
            "Extract every fitted popPK, PD and PGx estimate for this drug from the paper below.\n")
    if llm_links:
        head += LINK_HINT + _catalog_text() + "\n"
    return head + "\n===== PAPER =====\n" + text + "\n===== END =====\n"


# ── 3. the call ────────────────────────────────────────────────────────────────────────────

def _parse_json(txt: str) -> dict:
    s = (txt or "").strip()
    s = re.sub(r"^```(?:json)?\s*|\s*```$", "", s, flags=re.S)
    try:
        d = json.loads(s)
        return d if isinstance(d, dict) else {}
    except json.JSONDecodeError:
        pass
    i, j = s.find("{"), s.rfind("}")
    if 0 <= i < j:
        try:
            d = json.loads(s[i:j + 1])
            return d if isinstance(d, dict) else {}
        except json.JSONDecodeError:
            return {}
    return {}


def call_model(backend, system: str, user: str, schema: dict) -> tuple[dict, str, dict]:
    """(parsed, raw_text, {in, out, calls, seconds}) for one paper."""
    before = _agent.token_totals()
    t0 = time.monotonic()
    raw = backend.complete_json(system, user, schema)
    if not (raw or "").strip():
        # gpt-oss:120b under Ollama's grammar-constrained decoding returned EMPTY content on
        # every paper (its reasoning channel spent the tokens; the content channel stayed
        # blank, twice — the backend's own empty-retry included). Fall back once to the
        # schema-in-prompt form; every other backend never reaches this branch.
        raw = _agent.Backend.complete_json(backend, system, user, schema)
    secs = time.monotonic() - t0
    after = _agent.token_totals()
    tok = {"in": 0, "out": 0, "calls": 0}
    for k, v in after.items():
        b = before.get(k, {"in": 0, "out": 0, "calls": 0})
        tok["in"] += v["in"] - b["in"]; tok["out"] += v["out"] - b["out"]
        tok["calls"] += v["calls"] - b["calls"]
    tok["seconds"] = round(secs, 2)
    return _parse_json(raw), raw, tok


# ── 4. deterministic post-processing → evaluator shapes ──────────────────────────────────

_COV_RE = re.compile(r"(?:^|\W)(?:θ|theta|beta|β|coef|coefficient|exponent|covariate|effect of|"
                     r"slope on|fraction(?:al)? change|per (?:kg|year))", re.I)


def _slug(s: str) -> str:
    return re.sub(r"[^a-z0-9]+", "_", str(s or "").lower()).strip("_")


def _pk_link(p: dict, role: str, *, llm_links: bool, ontology: dict) -> tuple[str, str]:
    """(parameter_id, link_method) for one naive parameter."""
    pid = str(p.get("parameter_id") or "").strip() if llm_links else ""
    if pid and pid in ontology["id_row"]:
        return pid, "llm"
    # A covariate coefficient is an equation variable by the truth's convention (Q900 keyed by
    # symbol), never the structural code its label mentions: 'θ weight on CL/F' linked to a
    # clearance code scores as a wrong CL AND a missing θ.
    if p.get("kind") == "covariate":
        return v2.EQVAR_ID, "covariate_kind"
    label = str(p.get("name") or p.get("symbol") or "")
    unit = str(p.get("unit") or "")
    link = v2.link_parameter(label, role, unit)
    lid = link.get("parameter_id") or v2.NIL_ID
    if lid == v2.NIL_ID and p.get("symbol") and p.get("symbol") != label:
        link = v2.link_parameter(str(p["symbol"]), role, unit)
        lid = link.get("parameter_id") or v2.NIL_ID
    if lid == v2.NIL_ID and (p.get("kind") in ("covariate", "equation") or _COV_RE.search(label)):
        return v2.EQVAR_ID, "covariate_rule"
    return lid, str(link.get("link_method") or "deterministic")


def _param_record(p: dict, role: str, stem: str, *, llm_links: bool, ontology: dict) -> dict:
    pid, how = _pk_link(p, role, llm_links=llm_links, ontology=ontology)
    name = str(p.get("name") or "").strip()
    symbol = str(p.get("symbol") or "").strip()
    value = str(p.get("value") or "").strip()
    kind = "equation" if (p.get("kind") == "equation" or (not value and p.get("equation"))) else "scalar"
    rec = {
        "parameter_id": pid,
        "parameter_name": (ontology["id_row"].get(pid) or {}).get("parameter_name", name),
        "label_verbatim": name,
        "symbol": _slug(symbol or name) if pid == v2.EQVAR_ID else (symbol or None),
        "value": None if kind == "equation" else value,
        "value_kind": kind,
        "unit_verbatim": str(p.get("unit") or "").strip() or None,
        "role": role if role else "structural",
        "link_method": how,
        "source": f"{stem}:naive",
    }
    if p.get("compound"):
        rec["compound"] = str(p["compound"])
    if kind == "equation":
        rec["equation"] = str(p.get("equation") or "")
    return rec


def _dedupe_ids(params: list[dict]) -> tuple[list[dict], list[str]]:
    """The evaluators key a record's parameters by Q-code (Q900 rows by symbol), so two rows on
    one code collapse to the LAST one. Keep the FIRST scalar per code (the paper's primary
    estimate — 'ka,fasted' before 'ka,fed'); an equation row that collides with a scalar becomes
    a Q900 equation variable keyed by its symbol; a later scalar duplicate is dropped and named
    in a flag rather than silently overwriting the first."""
    # The scalar typical value owns the Q-code (the truth's convention in 5 of 7 files; only
    # Keij_2023 / Van_2013 carry an equation-defined code); an equation row landing on a code
    # a scalar holds becomes a Q900 row keyed eq_<symbol>, so it is kept, not dropped.
    out, flags, seen = [], [], set()
    scalars = [p for p in params if p.get("value_kind") != "equation"]
    equations = [p for p in params if p.get("value_kind") == "equation"]
    for p in scalars + equations:
        pid = p.get("parameter_id")
        key = (pid, p.get("symbol") or "") if pid == v2.EQVAR_ID else (pid, "")
        if key not in seen:
            seen.add(key); out.append(p); continue
        if p.get("value_kind") == "equation" and pid != v2.EQVAR_ID:
            # The equation describes the scalar row that owns the code: attach it there. A
            # separate Q900 eq_* row scored as a spurious parameter on every model that
            # writes equations out (sol: 10 of 37 FPs), for information the truth keeps as a
            # field, not a row.
            for q in out:
                if q.get("parameter_id") == pid and q.get("value_kind") != "equation":
                    q.setdefault("equation", p.get("equation"))
                    break
            continue
        flags.append(f"duplicate {pid}: '{p.get('label_verbatim')}' = {p.get('value')} "
                     f"{p.get('unit_verbatim') or ''} dropped (first occurrence kept)")
    return out, flags


def _key_slug(s: str) -> str:
    """Population/analysis slug without sample sizes ('HDP (n = 17)' → 'hdp' — G14): drops an
    'n' token followed by a number, 'n17', and '<number> subjects/patients/participants'."""
    toks = _slug(s).split("_")
    out, i = [], 0
    while i < len(toks):
        t = toks[i]
        nxt = toks[i + 1] if i + 1 < len(toks) else ""
        if t == "n" and nxt.isdigit():
            i += 2; continue
        if re.fullmatch(r"n\d+", t):
            i += 1; continue
        if t.isdigit() and nxt in ("subjects", "patients", "participants"):
            i += 2; continue
        out.append(t); i += 1
    return "_".join(x for x in out if x)


def _merge_by_compound(recs: list[dict]) -> list[dict]:
    """Records that differ ONLY by compound are one joint parent/metabolite model — the truth
    keys them as one paper — so fold them: the parameters are concatenated (each stamped with
    its compound), the record's compound becomes the parent's (the first)."""
    groups: dict[tuple, dict] = {}
    for r in recs:
        k = (_slug(r.get("population")), _slug(r.get("analysis")))
        params = [({**p, "compound": r.get("compound")} if isinstance(p, dict) else p)
                  for p in (r.get("parameters") or [])]
        if k in groups:
            g = groups[k]
            g["parameters"] = list(g["parameters"]) + params
            g["compounds"] = list(g.get("compounds") or []) + [r.get("compound")]
        else:
            groups[k] = {**r, "parameters": params, "compounds": [r.get("compound")]}
    return list(groups.values())


def _pop_key(stem: str, records: list[dict]) -> list[str]:
    """One record → bare stem (a bare truth key binds to it); several → stem::{label}, where the
    label is the SHORTEST set that distinguishes the records: the populations when they differ,
    the analyses when they differ, both otherwise, an index as the last resort. Shortest wins
    because the curator keys on the paper's short group label ('ibu05', 'saem') and a
    descriptive population sentence never aligns with it."""
    if len(records) <= 1:
        return [stem]
    pops = [_key_slug(r.get("population")) for r in records]
    anas = [_key_slug(r.get("analysis")) for r in records]
    both = [("_".join(x for x in (p_, a_) if x)) for p_, a_ in zip(pops, anas)]
    cands = [c for c in (pops, anas, both) if all(c) and len(set(c)) == len(records)]
    if cands:
        labels = min(cands, key=lambda c: sum(len(x) for x in c))
    else:
        labels = both
    keys, seen = [], set()
    for i, lab in enumerate(labels):
        s = lab or _slug(records[i].get("compound")) or f"model_{i + 1}"
        while s in seen:
            s += "_"
        seen.add(s)
        keys.append(f"{stem}::{s}")
    return keys


def to_pk_records(stem: str, out: dict, meta: dict, *, llm_links: bool,
                  ontology: dict) -> dict:
    recs = [r for r in (out.get("popPK") or []) if isinstance(r, dict)]
    recs = [r for r in recs if r.get("parameters")]
    recs = _merge_by_compound(recs)
    result = {}
    for key, r in zip(_pop_key(stem, recs), recs):
        params = [_param_record(p, "structural" if p.get("kind") in (None, "", "structural") else
                                str(p.get("kind")), stem, llm_links=llm_links, ontology=ontology)
                  for p in (r.get("parameters") or []) if isinstance(p, dict)]
        params = [p for p in params if p.get("value") not in (None, "") or p.get("value_kind") == "equation"]
        # A row the ontology cannot name is not a parameter of the model — the staged
        # interpret drops it too ("dropped unlinked row (NIL)"); keep it visible beside them.
        unlinked = [p for p in params if p.get("parameter_id") == v2.NIL_ID]
        params = [p for p in params if p.get("parameter_id") != v2.NIL_ID]
        params, flags = _dedupe_ids(params)
        # An equation row that found no scalar to ride on is not a parameter either: a model
        # that writes every covariate relation out (sol: 9 of 25 FPs were value-less
        # `kind: equation` rows) must not be scored on prose it copied faithfully. They stay
        # on the record as `equations`, where the engineer can read them.
        equations = [{"symbol": p.get("symbol"), "label": p.get("label_verbatim"),
                      "parameter_id": p.get("parameter_id"), "equation": p.get("equation")}
                     for p in params if p.get("value_kind") == "equation"]
        params = [p for p in params if p.get("value_kind") != "equation"]
        result[key] = {
            "stem": stem,
            "population": str(r.get("population") or "") or None,
            "analysis": str(r.get("analysis") or "") or None,
            "compound": str(r.get("compound") or "") or None,
            "compounds": [c for c in (r.get("compounds") or []) if c],
            "model_description": str(r.get("model") or ""),
            "parameterization": str(r.get("parameterization") or "unknown"),
            "species": str(out.get("species") or ""),
            "paper_class": str(out.get("paper_class") or ""),
            "parameters": params,
            "equations": equations,
            "unlinked_rows": unlinked,
            "status": "extracted",
            "interpretation_flags": flags,
            "provenance": {"stem": stem, "source": meta.get("source"), "method": "naive_one_call",
                           "truncated": bool(meta.get("truncated"))},
        }
        if meta.get("source") == "abstract-only":
            result[key]["interpretation_flags"].append(
                "abstract-only: reported summary statistics, not a fitted model")
    return result


def to_pd_records(stem: str, out: dict, meta: dict, pk_keys: list[str], *, llm_links: bool,
                  ontology: dict) -> dict:
    result = {}
    seen: dict[str, int] = {}
    for r in (out.get("PD") or []):
        if not isinstance(r, dict):
            continue
        name = str(r.get("response") or "").strip()
        abbrev = str(r.get("response_abbrev") or "").strip() or name
        if not name and not abbrev:
            continue
        slug = spd._abbrev_slug(abbrev)
        seen[slug] = seen.get(slug, 0) + 1
        key = f"{stem}::{slug}" + (f"::{_slug(r.get('population')) or seen[slug]}" if seen[slug] > 1 else "")
        fam = str(r.get("model_family") or "unknown").strip().lower()
        if fam not in spd._MODEL_FAMILIES:
            fam = "unknown"
        bio = spd.link_biomarker(name, abbrev, str(r.get("response_unit") or ""))
        dk = str(r.get("driver_kind") or "none")
        driver_kind = ("pk_record" if dk in ("concentration", "effect_compartment") and pk_keys
                       else "conc_no_pk" if dk in ("concentration", "effect_compartment")
                       else "dose_only" if dk == "dose" else "not_resolved")
        params = [_param_record(p, "pd", stem, llm_links=llm_links, ontology=ontology)
                  for p in (r.get("parameters") or []) if isinstance(p, dict)]
        params = [p for p in params if p.get("value") not in (None, "") or p.get("value_kind") == "equation"]
        result[key] = {
            "stem": stem,
            "response_abbrev": slug,
            "response": {"name": name, "abbrev": abbrev, "biomarker_id": bio.get("biomarker_id"),
                         "link_method": bio.get("link_method"),
                         "unit_verbatim": str(r.get("response_unit") or "")},
            "population": str(r.get("population") or "") or None,
            "model_family": fam,
            "template_id": spd._FAMILY_TEMPLATE.get(fam),
            "effect_direction": str(r.get("effect_direction") or "unknown").lower(),
            "effect_form": str(r.get("effect_form") or "unknown").lower(),
            "driver": {"kind": driver_kind, "driver_compound": str(r.get("driver_compound") or ""),
                       "pk_stem": stem if driver_kind == "pk_record" else None},
            "pd_tier": "population" if r.get("population_model") else "descriptive",
            "parameters": params,
            "status": "extracted",
            "interpretation_flags": [],
            "provenance": {"stem": stem, "source": meta.get("source"), "method": "naive_one_call"},
        }
    return result


def to_pgx_records(stem: str, out: dict, meta: dict, *, llm_links: bool, ontology: dict) -> dict:
    result = {}
    for r in (out.get("PGx") or []):
        if not isinstance(r, dict):
            continue
        gene = str(r.get("gene") or "").strip()
        if not gene:
            continue
        mech = str(r.get("mechanism") or "unknown").strip().lower()
        if mech not in spgx._MECHANISMS:
            mech = "unknown"
        safety = bool(r.get("safety_allele")) or mech == "safety_allele"
        tname = str(r.get("target_parameter_name") or "").strip()
        tid = None
        if tname and not safety:
            fake = {"name": tname, "parameter_id": r.get("target_parameter_id")}
            tid, _ = _pk_link(fake, "structural", llm_links=llm_links, ontology=ontology)
            if tid in (v2.NIL_ID, v2.EQVAR_ID):
                tid = None
        applies = str(r.get("applies_to") or spgx._MECH_APPLIES.get(mech, "unknown")).lower()
        # An effect may name the parameter it acts on; a gene acting on two parameters (CYP2C19
        # on fm1 AND fm2) is two records, as the staged pipeline keys them, not one theta dict
        # whose repeated phenotype labels overwrite each other.
        by_target: dict[str, dict] = {}
        for e in (r.get("effects") or []):
            if not (isinstance(e, dict) and str(e.get("category") or "").strip()):
                continue
            pname = str(e.get("parameter") or "").strip() or tname
            by_target.setdefault(pname, {})[str(e["category"]).strip()] = str(e.get("value") or "").strip()
        if not by_target:
            by_target[tname] = {}
        for pname, theta in by_target.items():
            t_id = tid
            if pname and pname != tname and not safety:
                t_id, _ = _pk_link({"name": pname}, "structural", llm_links=False, ontology=ontology)
                if t_id in (v2.NIL_ID, v2.EQVAR_ID):
                    t_id = None
            key = f"{stem}::{gene}::" + ("safety" if safety else (t_id or v2.NIL_ID))
            while key in result:
                key += "_"
            result[key] = _pgx_record(stem, gene, mech, safety, pname or tname, t_id, applies,
                                      r, theta, meta)
    return result


def _pgx_record(stem, gene, mech, safety, tname, tid, applies, r, theta, meta) -> dict:
    return {
        "stem": stem,
        "gene": gene,
        "mechanism": mech,
        "applies_to": "none" if safety else applies,
        "target_parameter_name": tname or None,
        "target_parameter_id": None if safety else tid,
        "reference_category": str(r.get("reference_category") or "") or None,
        "phenotype_system": str(r.get("phenotype_system") or "") or None,
        "form": str(r.get("form") or "unknown"),
        "quantitative": bool(theta) and r.get("quantitative", True) is not False,
        "theta": theta,
        "safety_flags": ([{"gene": gene, "kind": "safety_allele"}] if safety else []),
        "evidence_type": "safety_allele" if safety else ("parameter_effect" if theta else "association"),
        "route_to": "safety_context" if safety else ("engineer" if theta and tid else "human_review"),
        "status": "extracted",
        "interpretation_flags": [],
        "provenance": {"stem": stem, "gene": gene, "source": meta.get("source"),
                       "method": "naive_one_call"},
    }


# ── 5. overlay I/O ─────────────────────────────────────────────────────────────────────────

def _load_yaml(p: Path) -> dict:
    if not p.is_file():
        return {}
    try:
        return yaml.safe_load(p.read_text(encoding="utf-8")) or {}
    except yaml.YAMLError:
        return {}


def _dump_yaml(p: Path, data: dict) -> None:
    p.parent.mkdir(parents=True, exist_ok=True)
    p.write_text(yaml.safe_dump(data, sort_keys=False, allow_unicode=True, width=120),
                 encoding="utf-8")


def _link_identity(canon: Path, overlay: Path) -> None:
    """Overlay = symlinked identity/evidence + a private papers/. Unlike the staged benchmark,
    the naive scholar never writes under extracted/, so it is linked rather than copied."""
    for name in ("manifest.yaml", "sources", "extracted"):
        if (canon / name).exists():
            _bench_symlink(canon / name, overlay / name)
    opap = overlay / "papers"
    opap.mkdir(parents=True, exist_ok=True)
    cpap = canon / "papers"
    for stale in opap.iterdir():
        if stale.is_symlink() and not stale.exists():
            stale.unlink()
    for pat in ("pubmed_results.yaml", "*.pdf", "*_metadata.yaml", "*_abstract.txt"):
        for p in cpap.glob(pat):
            _bench_symlink(p, opap / p.name)


def _strip_stem(name: str) -> str | None:
    for suf in ("_extracted.tei.xml", "_extracted.txt", "_metadata.yaml", "_abstract.txt", ".pdf"):
        if name.endswith(suf):
            return name[: -len(suf)]
    return None


def paper_stems(canon: Path, drug: str, *, truth_only: bool) -> list[str]:
    if truth_only:
        return sorted(ct.truth_paper_stems(drug))
    stems = set()
    for d in (canon / "extracted", canon / "papers"):
        if d.is_dir():
            for p in d.iterdir():
                s = _strip_stem(p.name)
                if s and not s.startswith("_") and not s.endswith("_supplement"):
                    stems.add(s)
    return sorted(stems)


def _write_caches(opap: Path, pk: dict, pd: dict, pgx: dict, *, stems_done: set[str]) -> None:
    """Merge this run's records into the overlay caches, replacing every key of the stems
    processed (so a re-run cannot leave a stale record from a previous answer)."""
    def _merge(fname: str, new: dict, wrapper: str, vfile: str) -> None:
        old = _load_yaml(opap / fname)
        kept = {k: v for k, v in old.items() if str(k).partition("::")[0] not in stems_done}
        kept.update(new)
        _dump_yaml(opap / fname, kept)
        vold = _load_yaml(opap / vfile)
        vkept = {k: v for k, v in vold.items() if str(k).partition("::")[0] not in stems_done}
        for k in new:
            vkept[k] = {wrapper: {"provisional_status": "extracted", "route_to": "benchmark",
                                  "checks": [], "note": "naive one-call scholar — no validation"}}
        _dump_yaml(opap / vfile, vkept)
    _merge(v2.INTERPRET_FILE, pk, "scholar_validation", v2.VALIDATE_FILE)
    _merge(spd.INTERPRET_FILE, pd, "pd_validation", spd.VALIDATE_FILE)
    _merge(spgx.INTERPRET_FILE, pgx, "pgx_validation", spgx.VALIDATE_FILE)


# ── 6. per drug ────────────────────────────────────────────────────────────────────────────

def run_drug(drug: str, *, backend_name: str, model: str, ollama_url: str, out_root: Path,
             truth_only: bool, max_chars: int, llm_links: bool, force: bool,
             include_supplement: bool, max_papers: int | None, dry_run: bool,
             tag: str, rederive: bool = False) -> dict:
    slug = slugify(drug)
    canon = paths.find_drug_dir(slug)
    bench = out_root / tag / slug
    overlay = bench_overlay_dir(bench)
    _link_identity(canon, overlay)
    opap = overlay / "papers"
    manifest = _load_yaml(canon / "manifest.yaml")
    stems = paper_stems(canon, drug, truth_only=truth_only)
    if max_papers:
        stems = stems[:max_papers]
    raw = _load_yaml(opap / RAW_FILE)
    if rederive:
        # Post-processing changed (linker rule, key convention, record shape): rebuild every
        # cache from the answers already on disk. No LLM call, seconds per drug.
        ontology = v2._load_ontology()
        n = 0
        for stem, entry in raw.items():
            out = (entry or {}).get("response")
            if not isinstance(out, dict):
                continue
            meta = (entry or {}).get("input") or {}
            pk = to_pk_records(stem, out, meta, llm_links=llm_links, ontology=ontology)
            pd = to_pd_records(stem, out, meta, list(pk), llm_links=llm_links, ontology=ontology)
            pgx = to_pgx_records(stem, out, meta, llm_links=llm_links, ontology=ontology)
            _write_caches(opap, pk, pd, pgx, stems_done={stem})
            n += 1
        _log(f"{slug}: re-derived {n} paper(s) from {RAW_FILE} (no LLM call)")
        return {"drug": slug, "papers": n, "dry_run": True}
    todo = [s for s in stems if force or s not in raw]
    _log(f"{slug}: {len(stems)} paper(s), {len(todo)} to run"
         + (" [truth-only]" if truth_only else "") + (" [llm-links]" if llm_links else "")
         + f" → {overlay}")
    if dry_run:
        for s in stems:
            text, meta = build_input(canon, s, max_chars=max_chars,
                                     include_supplement=include_supplement)
            print(f"  {s:40} {meta.get('source') or 'NO TEXT':14} {meta.get('chars', 0):>7} chars"
                  + ("  TRUNCATED" if meta.get("truncated") else ""))
        return {"drug": slug, "papers": len(stems), "dry_run": True}

    backend = make_backend(backend_name, model, ollama_url) if todo else None
    schema = output_schema(llm_links)
    ontology = v2._load_ontology()
    pk_all, pd_all, pgx_all = {}, {}, {}
    done: set[str] = set()
    t_drug = time.monotonic()
    tok_drug = {"in": 0, "out": 0, "calls": 0, "seconds": 0.0}
    with _agent.token_context(slug, "naive"):
        for i, stem in enumerate(todo, 1):
            text, meta = build_input(canon, stem, max_chars=max_chars,
                                     include_supplement=include_supplement)
            if not text:
                _log(f"{slug}: {stem}: no text at all — skipped")
                raw[stem] = {"skipped": "no_text", "input": meta, "at": _ts()}
                done.add(stem)
                continue
            (opap / f"{stem}{INPUT_SUFFIX}").write_text(text, encoding="utf-8")
            user = user_prompt(drug, manifest, text, llm_links=llm_links)
            phash = hashlib.sha256((SYSTEM_PROMPT + user).encode("utf-8")).hexdigest()[:16]
            _log(f"{slug}: [{i}/{len(todo)}] {stem}: {meta.get('source')} {meta.get('chars')} chars"
                 + (" (truncated)" if meta.get("truncated") else "") + " → one call")
            try:
                out, raw_txt, tok = call_model(backend, SYSTEM_PROMPT, user, schema)
            except Exception as e:                                          # noqa: BLE001
                _log(f"{slug}: {stem}: FAILED ({type(e).__name__}: {e})")
                raw[stem] = {"error": f"{type(e).__name__}: {e}", "input": meta,
                             "prompt_sha": phash, "at": _ts()}
                done.add(stem)
                _dump_yaml(opap / RAW_FILE, raw)     # a failure is a result too — resumable
                continue
            pk = to_pk_records(stem, out, meta, llm_links=llm_links, ontology=ontology)
            pd = to_pd_records(stem, out, meta, list(pk), llm_links=llm_links, ontology=ontology)
            pgx = to_pgx_records(stem, out, meta, llm_links=llm_links, ontology=ontology)
            pk_all.update(pk); pd_all.update(pd); pgx_all.update(pgx)
            done.add(stem)
            for k in ("in", "out", "calls"):
                tok_drug[k] += tok[k]
            tok_drug["seconds"] += tok["seconds"]
            raw[stem] = {
                "at": _ts(), "prompt_sha": phash, "model": model, "backend": backend_name,
                "input": meta, "tokens": tok,
                "paper_class": out.get("paper_class"), "species": out.get("species"),
                "n_popPK": len(pk), "n_PD": len(pd), "n_PGx": len(pgx),
                "parsed": bool(out),
                "response": out if out else raw_txt[:4000],
            }
            _log(f"{slug}: {stem}: class={out.get('paper_class')} species={out.get('species')} "
                 f"popPK={len(pk)} PD={len(pd)} PGx={len(pgx)} "
                 f"tokens in={tok['in']} out={tok['out']} {tok['seconds']:.0f}s")
            # persist after every paper so an interrupted run resumes where it stopped
            _write_caches(opap, pk, pd, pgx, stems_done={stem})
            _dump_yaml(opap / RAW_FILE, raw)
    elapsed = time.monotonic() - t_drug
    n_pk = len(_load_yaml(opap / v2.INTERPRET_FILE))
    n_pd = len(_load_yaml(opap / spd.INTERPRET_FILE))
    n_pgx = len(_load_yaml(opap / spgx.INTERPRET_FILE))
    summary = {
        "drug": slug, "tag": tag, "backend": backend_name, "model": model,
        "papers": len(stems), "run_now": len(todo), "truth_only": truth_only,
        "llm_links": llm_links, "max_chars": max_chars,
        "records": n_pk + n_pd + n_pgx,
        "domains": {"popPK": n_pk, "PD": n_pd, "PGx": n_pgx},
        "tokens": tok_drug,
        "timings_s": {"total": round(elapsed, 2), "llm": round(tok_drug["seconds"], 2)},
        "generated_at": _ts(),
    }
    bench.mkdir(parents=True, exist_ok=True)
    (bench / "benchmark.json").write_text(json.dumps(summary, indent=2), encoding="utf-8")
    _log(f"{slug}: done — popPK={n_pk} PD={n_pd} PGx={n_pgx} records | "
         f"{tok_drug['calls']} call(s), tokens in={tok_drug['in']} out={tok_drug['out']}, "
         f"{elapsed / 60:.1f} min")
    return summary


def _write_summary(out_root: Path, tag: str, source: str, runs: list[dict]) -> Path:
    """summary.json in the shape eval_benchmark's partial-overlay check reads (merged per drug)."""
    summ_path = out_root / tag / "summary.json"
    prev = []
    if summ_path.is_file():
        try:
            prev = (json.loads(summ_path.read_text(encoding="utf-8")) or {}).get("per_drug") or []
        except (OSError, ValueError):
            prev = []
    fresh = {r.get("drug") for r in runs}
    merged = sorted([r for r in prev if r.get("drug") not in fresh] + runs,
                    key=lambda r: str(r.get("drug") or ""))
    agg: dict = {}
    for r in merged:
        for k, v in (r.get("timings_s") or {}).items():
            agg[k] = round(agg.get(k, 0.0) + float(v), 2)
    out = {"tag": tag, "source": source, "kind": "naive_one_call", "drugs": len(merged),
           "total_records": sum(r.get("records", 0) for r in merged),
           "timings_total_s": agg, "per_drug": merged, "generated_at": _ts()}
    summ_path.parent.mkdir(parents=True, exist_ok=True)
    summ_path.write_text(json.dumps(out, indent=2), encoding="utf-8")
    return summ_path


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--source", default=None, help="drug set (ddd, dbs, dph, dg-…)")
    ap.add_argument("--drug", action="append", default=None, help="one drug (repeatable)")
    ap.add_argument("--backend", default=DEFAULT_BACKEND, choices=["ollama", "local", "openai", "einfracz", "anthropic"])
    ap.add_argument("--model", default=None, help="model id (default: the backend's default)")
    ap.add_argument("--ollama-url", default=ollama_host())
    ap.add_argument("--effort", choices=["minimal", "low", "medium", "high"], default=None,
                    help="OpenAI reasoning effort (exports OPENAI_REASONING_EFFORT; folded into the tag)")
    ap.add_argument("--no-fallback", action="store_true",
                    help="never reroute to the local Ollama: wait for the host and retry")
    ap.add_argument("--truth-only", action="store_true",
                    help="only the papers named in the drug's _truth_{pk,pd,pgx}.yaml")
    ap.add_argument("--truth-root", default=str(DEFAULT_TRUTH_ROOT))
    ap.add_argument("--max-chars", type=int, default=DEFAULT_MAX_CHARS)
    ap.add_argument("--max-papers", type=int, default=None, help="cap papers per drug (smoke test)")
    ap.add_argument("--with-supplement", action="store_true",
                    help="append the supplement text under the same --max-chars")
    ap.add_argument("--llm-links", action="store_true",
                    help="put the Q-code catalog in the prompt and let the model assign ids (tag suffix __links)")
    ap.add_argument("--out", default=str(paths.benchmark_root()), help="benchmark output root")
    ap.add_argument("--tag", default=None, help="override the output tag (default naive__{backend}__{model})")
    ap.add_argument("--force", action="store_true", help="re-run papers already answered")
    ap.add_argument("--dry-run", action="store_true", help="list papers + input sizes, no LLM call")
    ap.add_argument("--rederive", action="store_true",
                    help="rebuild the overlay caches from the stored answers (_naive_raw.yaml) "
                         "after a post-processing change — no LLM call")
    args = ap.parse_args(argv)

    if not args.source and not args.drug:
        ap.error("one of --source or --drug is required")
    if args.no_fallback:
        os.environ["PK_OLLAMA_NO_FALLBACK"] = "1"
    if args.effort:
        os.environ["OPENAI_REASONING_EFFORT"] = args.effort
    os.environ.setdefault("PK_OLLAMA_NUM_CTX", DEFAULT_NUM_CTX)
    os.environ.setdefault("PK_OLLAMA_TIMEOUT", DEFAULT_TIMEOUT_S)
    # OllamaBackend read the env at import time (class attribute); re-apply for this process.
    _agent.OllamaBackend._TIMEOUT = float(os.environ["PK_OLLAMA_TIMEOUT"])
    os.environ.setdefault(ct.TRUTH_ROOT_ENV, str(Path(args.truth_root).resolve()))
    model = args.model or DEFAULT_MODELS[args.backend]
    tag = args.tag or (f"{TAG_PREFIX}__{bench_tag(args.backend, model)}"
                       + ("__links" if args.llm_links else ""))
    out_root = Path(args.out)

    if args.drug:
        drugs = [d for d in args.drug]
        source = ",".join(drugs)
    else:
        dirs = [d for d in paths.resolve_source_dirs(args.source) if d is not None]
        drugs = [d.name[len("drug_"):] for d in dirs if d.name.startswith("drug_")]
        source = args.source
    _log(f"tag={tag} backend={args.backend} model={model} host={args.ollama_url} "
         f"drugs={len(drugs)} truth_root={os.environ[ct.TRUTH_ROOT_ENV]}")
    runs = []
    t0 = time.monotonic()
    for d in drugs:
        try:
            r = run_drug(d, backend_name=args.backend, model=model, ollama_url=args.ollama_url,
                         out_root=out_root, truth_only=args.truth_only, max_chars=args.max_chars,
                         llm_links=args.llm_links, force=args.force,
                         include_supplement=args.with_supplement, max_papers=args.max_papers,
                         dry_run=args.dry_run, tag=tag, rederive=args.rederive)
        except FileNotFoundError as e:
            _log(f"{d}: {e} — skipped")
            continue
        if not r.get("dry_run"):
            runs.append(r)
    if runs:
        p = _write_summary(out_root, tag, source, runs)
        tot = {k: sum((r.get("tokens") or {}).get(k, 0) for r in runs) for k in ("in", "out", "calls")}
        _log(f"ALL DONE — {len(runs)} drug(s), {tot['calls']} call(s), tokens in={tot['in']} "
             f"out={tot['out']}, {(time.monotonic() - t0) / 60:.1f} min → {p}")
        _log(f"score: python -m pharmacolib.evaluation.score_benchmark --tag {tag} "
             f"[--domain pd|pgx] [--by-paper]")
    return 0


if __name__ == "__main__":
    sys.exit(main())
