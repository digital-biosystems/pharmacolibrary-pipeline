#!/usr/bin/env python3
"""
pk/scholarpk_v3.py — PK v3: the staged screen and locate, then ONE reading call per paper,
then the staged pipeline's deterministic interpret and validate.

    python -m pharmacolib.pk.scholarpk_v3 --source ddd --overlay \\
        --backend ollama --model glm-5.3-flash --ollama-url https://ollama.com \\
        --screen-from benchmark/ollama__glm_5_3_flash
    python -m pharmacolib.evaluation.score_benchmark --tag pkv3__ollama__glm_5_3_flash

WHY. On the ddd truth the staged popPK path (screen → locate → transcribe → interpret →
validate) is the most accurate (qwen3.8 0.872, glm-5.3-flash 0.819) and the one-call reading
(evaluation.naive) the cheapest (17 calls vs ~1,800) at 0.73 — it misses parameters the staged
path finds, mostly because nothing after its call applies the pipeline's own rules (compound
tags, metabolite codes, units, population split, validation). PD v3 (pk.scholarpd_v3) showed
the reverse arrangement works for PD: one reading, deterministic checks after it. PK v3 is that
hybrid for popPK:

  screen   the staged screen (one call per paper; reused from --screen-from when that overlay
           already ran it with the same model, so both strategies share the same gate)
  locate   the staged locate (deterministic; LLM tie-break only), which names the final
           model's parameter table(s)
  read     ONE schema-constrained call per located paper on the whole serialised paper
           (scholar_naive's input) with the located table(s) named up front. It returns one
           row per (parameter, estimate column) — the printed row label, column header, value
           and unit, the compound it describes (from the screen's list), its kind, a catalog
           Q-code and the verbatim quote — plus the model's equations and, for a model with
           two fractions metabolised, how they combine (pk.fm_scheme's question).
  check    deterministic, no LLM: each row is located in the TEI table grid (a row found there
           gets the staged table-cell coordinate, so interpret treats it as authoritative); a
           value found nowhere in the paper is dropped; the rows are written as
           _transcribev2.yaml and run through scholarv2.interpret WITHOUT a backend (the same
           linker, units, compound tags, metabolite codes, population split and topology the
           staged path applies — the reader's Q-code only names a row the linker cannot), the
           read fm combination is stamped (fm_scheme.stamp), then scholarv2.validate.

Output is the staged shapes (_transcribev2 / _interpretv2 / _validatev2), provenance stamped
pk_version v3, so engineer, reviewer, docs and evaluation.score_pk consume it unchanged. The raw
answer per paper is cached in papers/_pkv3_raw.yaml (keyed by input hash + model). --overlay
writes benchmark/pkv3__{backend}__{model}/kb/ and never touches the canonical store.
"""
from __future__ import annotations

from pharmacolib.llm_defaults import ollama_host

from pharmacolib.llm_defaults import DEFAULT_BACKEND
import argparse
import hashlib
import json
import os
import re
import shutil
import sys
import time
import xml.etree.ElementTree as ET
from datetime import datetime, timezone
from pathlib import Path

import yaml

from pharmacolib import paths
from pharmacolib.pk import agent as _agent
from pharmacolib.evaluation import truth as ct
from pharmacolib.pk import fm_scheme
from pharmacolib.evaluation import naive as naive
from pharmacolib.pk import scholarv2 as v2
from pharmacolib.pk.agent import DEFAULT_MODELS, make_backend
from pharmacolib.pk.scholarpd_v3 import _num_in_text

VERSION = "v3"
TAG_PREFIX = "pkv3"
RAW_FILE = "_pkv3_raw.yaml"
DEFAULT_MAX_CHARS = naive.DEFAULT_MAX_CHARS
# the staged screen/locate caches a --screen-from overlay lends this one (same model, same gate)
_GATE_FILES = (v2.SCREEN_FILE, v2.LOCATE_FILE, "_pk_relevance.yaml")

SYSTEM_PROMPT = """You are a pharmacometric curator reading ONE scientific paper. Report the POPULATION PHARMACOKINETIC model parameters the paper estimates for the drug named by the user (and its metabolites), as one JSON object.

The user names the paper's parameter-estimate table(s) — read those first; they are the source of every value when they exist. Transcribe those tables COMPLETELY: every parameter row and every VALUE column — base model and final model, each estimation method, each population or dose group, and a column reproducing another study's model for comparison — skipping only statistics columns (RSE, SE, CI, shrinkage, bootstrap). Report ONE ROW PER (parameter, value column):
- table: the table's label as printed ("Table 2", "Supplementary Table S3"), or "" for a value printed only in the text.
- label: the ROW LABEL verbatim, including a unit printed in it ("CL/F (L/h)", "V c (=VH) (L)", "θ WT on CL").
- column: the header of the column the value sits in, verbatim ("Estimate", "Population mean", "Final model", "Adults", "SAEM"). When the table has several ESTIMATE columns (populations, dose groups, base and final model, two estimation methods) report the row once per column, and make `column` name the GROUP: when the group label sits in a spanning header above a generic one, join them ("IBU05 x̄", "Adults Estimate") — two values of one row must never share the same column. "" when the table has a single value column.
- value: ONE number exactly as printed (no unit, no uncertainty, no range); "" when the parameter is defined only by an equation.
- unit: the unit verbatim from the row label, the column header or the caption; "" when none is printed.
- uncertainty: the RSE / SE / CI printed beside the value ("12.3", "0.85–1.21"), else "".
- compound: which molecule the parameter describes — one of the names the user lists. A metabolite's own volume, clearance, intercompartmental clearance and fraction formed belong to that METABOLITE; the parent's to the parent.
- kind: structural (a typical value of the model: CL, V, Q, ka, Tlag, F, fm, Ktr, Vmax, Km …) | covariate (a coefficient θ of a covariate relation: an exponent, a fractional change, a shift, a factor) | variability (inter-individual / inter-occasion variability ω, CV%, SD of an eta) | residual (residual error σ) | derived (a model output: half-life, AUC, Cmax).
- on_parameter: for a covariate row, the parameter it acts on as printed ("CL/F", "fm1"); else "".
- parameter_id: the Q-code from the catalog whose name or synonyms match the row ("" if none fits; Q900 for a covariate coefficient or any other equation variable).
- quote: the few words of the row or sentence the value is printed in, verbatim.

Also give:
- equations: every model or covariate equation the paper prints, as {lhs, rhs} verbatim ("CL" , "θ1 · (WT/70)^0.75").
- fm_combination: ONLY when the model reports a fraction metabolised (fm) for two or more metabolites. For EACH metabolite: the fraction of the parent's clearance (or dose) that forms it — the number the paper reports ("predicted fmH4/fmcarbo values were 0.120/0.84" → "0.120" and "0.84"), else an expression in the paper's own fm symbols ("fm1*fm2", "(1-fm1)*fm2"); rest: the fraction to other routes as the paper states it ("1-fm2"), else ""; evidence: the sentence(s), verbatim. Otherwise an empty list and empty strings.

Rules:
- Outside the located table(s): only estimates of this paper's own model. Never initial estimates, prior values, bootstrap medians, values quoted in the text from other studies, or non-compartmental summaries when a model is fitted.
- Copy numbers and units verbatim; never convert, round or compute. A quantity given only as a range or in prose without a number is omitted.
- Do not report statistics columns (RSE, SE, CI, shrinkage, bootstrap) as rows — put them in uncertainty.
- Only parameters of the named drug's model. A paper with no population PK model for this drug returns empty lists.
- JSON only, no prose."""


def _schema(compounds: list[str]) -> dict:
    comp = {"type": "string", "enum": compounds + [""]} if compounds else {"type": "string"}
    row = {"type": "object", "properties": {
        "table": {"type": "string"}, "label": {"type": "string"}, "column": {"type": "string"},
        "value": {"type": "string"}, "unit": {"type": "string"},
        "uncertainty": {"type": "string"}, "compound": comp,
        "kind": {"type": "string", "enum": ["structural", "covariate", "variability",
                                            "residual", "derived"]},
        "on_parameter": {"type": "string"}, "parameter_id": {"type": "string"},
        "quote": {"type": "string"}},
        "required": ["table", "label", "column", "value", "unit", "uncertainty", "compound",
                     "kind", "on_parameter", "parameter_id", "quote"]}
    return {"type": "object", "properties": {
        "rows": {"type": "array", "items": row},
        "equations": {"type": "array", "items": {
            "type": "object", "properties": {"lhs": {"type": "string"}, "rhs": {"type": "string"}},
            "required": ["lhs", "rhs"]}},
        "fm_combination": {"type": "object", "properties": {
            "fractions": {"type": "array", "items": {
                "type": "object", "properties": {"metabolite": comp,
                                                 "expression": {"type": "string"}},
                "required": ["metabolite", "expression"]}},
            "rest": {"type": "string"}, "evidence": {"type": "string"}},
            "required": ["fractions", "rest", "evidence"]}},
        "required": ["rows", "equations", "fm_combination"]}


def _ts() -> str:
    return datetime.now().strftime("%Y-%m-%d %H:%M:%S")


def _log(msg: str) -> None:
    print(f"[{_ts()}] [pk v3] {msg}", flush=True)


def _load(f: Path) -> dict:
    try:
        return (yaml.safe_load(f.read_text(encoding="utf-8")) or {}) if f.is_file() else {}
    except (OSError, yaml.YAMLError):
        return {}


def _dump(f: Path, data: dict) -> None:
    f.parent.mkdir(parents=True, exist_ok=True)
    tmp = f.with_suffix(".tmp")
    tmp.write_text(yaml.safe_dump(data, sort_keys=False, allow_unicode=True, width=120),
                   encoding="utf-8")
    tmp.replace(f)


# ── the gate: screen + locate ─────────────────────────────────────────────────────────────

def molecules(screen: dict) -> tuple[list[str], list[str]]:
    """(parents, metabolites) the screen names for a paper — the compound vocabulary of the
    reading call."""
    par, met = [], []
    for c in (screen or {}).get("compounds") or []:
        n = str((c or {}).get("name") or "").strip()
        role = str((c or {}).get("role") or "")
        if not n:
            continue
        if role == "metabolite":
            met.append(n)
        elif role in ("parent", "prodrug") or str(c.get("dosed")) == "yes":
            par.append(n)
    if not par and screen.get("dose_compound"):
        par.append(str(screen["dose_compound"]))
    return par, met


def located_tables(root, loc: dict) -> list[str]:
    """'Table 2 — caption' for each table locate named (final model + per compound)."""
    ids = []
    fm = (loc or {}).get("final_model_source") or {}
    if fm.get("kind") == "table" and fm.get("id"):
        ids.append(fm["id"])
    for pc in (loc or {}).get("per_compound_sources") or []:
        t = (pc or {}).get("parameter_table")
        if t and t not in ids:
            ids.append(t)
    caps = {t["id"]: t["caption"] for t in v2._tables(root)} if root is not None else {}
    return [f"{caps.get(i) or i}"[:200] for i in ids]


# ── the reading call ──────────────────────────────────────────────────────────────────────

def user_prompt(drug: str, manifest: dict, text: str, tables: list[str], parents: list[str],
                metabolites: list[str]) -> str:
    names = [drug] + [str(x) for x in (manifest.get("synonyms") or [])[:8] if x]
    head = (f"DRUG: {drug}\nALSO KNOWN AS: {', '.join(dict.fromkeys(names[1:])) or '—'}\n"
            f"COMPOUNDS (use these names for `compound`): parent: {', '.join(parents) or drug}"
            + (f"; metabolites: {', '.join(metabolites)}" if metabolites else "") + "\n")
    head += ("PARAMETER-ESTIMATE TABLE(S) located in this paper:\n"
             + ("\n".join(f"- {t}" for t in tables) if tables else
                "- none located: read the parameters from the text / any table that holds them")
             + "\n")
    head += "\nQ-CODE CATALOG:\n" + naive._catalog_text() + "\n"
    return head + "\n===== PAPER =====\n" + text + "\n===== END =====\n"


def read_paper(drug, stem, text, manifest, tables, parents, metabolites, *, backend, model,
               url, raw_cache, pdir, force, backends) -> tuple[dict | None, dict]:
    """One reading of one paper, cached per (input hash, model). (answer, tokens)."""
    label = f"{backend}:{model}"
    user = user_prompt(drug, manifest, text, tables, parents, metabolites)
    h = hashlib.sha1((SYSTEM_PROMPT + user + label).encode("utf-8")).hexdigest()[:16]
    prev = raw_cache.get(stem) or {}
    if not force and prev.get("hash") == h and isinstance(prev.get("answer"), dict):
        # a cached reading still cost what it cost: report it, so a re-derive keeps the tag's
        # token totals (eval_benchmark reads them from benchmark.json)
        return prev["answer"], dict(prev.get("tokens") or {})
    if label not in backends:
        backends[label] = make_backend(backend, model, url)
    try:
        out, raw, tok = naive.call_model(backends[label], SYSTEM_PROMPT, user,
                                         _schema(parents + metabolites))
    except Exception as e:                                          # noqa: BLE001
        _log(f"{drug}/{stem}: reading failed ({type(e).__name__}: {e})")
        return None, {}
    raw_cache[stem] = {"hash": h, "model": label, "answer": out, "tokens": tok,
                       "at": datetime.now(timezone.utc).isoformat(timespec="seconds")}
    _dump(pdir / RAW_FILE, raw_cache)
    return out, tok


# ── deterministic: answer → transcribe-shaped rows ───────────────────────────────────────

def _numval(s) -> float | None:
    t = str(s or "").strip().replace(",", "").replace("−", "-").replace("–", "-")
    try:
        return float(t)
    except ValueError:
        return None


def _norm_label(s: str) -> str:
    return re.sub(r"[^a-z0-9]+", "", str(s or "").lower())


def cell_source(root, table: str, label: str, value: str) -> str | None:
    """The staged table-cell coordinate '{tid}:row{r}:col{c}' of a read value: the TEI table
    whose caption carries the row's table label, the cell whose parsed number equals the value,
    preferring the row whose label matches. None when the grid does not hold it."""
    want = _numval(value)
    if root is None or want is None:
        return None
    tl = v2._table_label(str(table or "")).lower()
    best = None
    for t in v2._tables(root):
        if tl and v2._table_label(t["caption"]).lower() != tl:
            continue
        for ri, row in enumerate(v2._full_rows(root, t["id"])):
            for ci, cell in enumerate(row[1:], start=1):
                p = v2._parse_numeric_cell(cell.strip()) if cell.strip() else None
                got = _numval((p or {}).get("value"))
                if got is None or abs(got - want) > 1e-9 * max(1.0, abs(want)):
                    continue
                score = 2 if _norm_label(row[0]) == _norm_label(label) else (
                    1 if _norm_label(row[0]) and _norm_label(row[0]) in _norm_label(label) else 0)
                if best is None or score > best[0]:
                    best = (score, f"{t['id']}:row{ri}:col{ci}")
    return best[1] if best else None


_VAR_PREFIX = {"variability": "iiv", "residual": "residual_error"}


def to_transcribe(stem: str, out: dict, root, text: str, screen: dict,
                  located: list[str] | None = None) -> dict:
    """The answer as _transcribev2 records ({records, extraction_notes}), checked against the
    paper: a row is kept when its value sits in the TEI grid (→ table-cell source) or anywhere
    in the paper text (→ a text source); otherwise dropped and named in a note. *located* —
    the located tables' captions: a model OUTPUT (AUC, Cavg per dose group) from any other
    table is a validation target, not a parameter column of its own."""
    loc_labels = {v2._table_label(c).lower() for c in (located or []) if v2._table_label(c)}
    parents, metabolites = molecules(screen)
    mets = {m.lower(): m for m in metabolites}
    recs, notes = [], []
    grid: dict = {}            # ('row'|'col', table) → {label|column: 1-based index}
    for r in out.get("rows") or []:
        if not isinstance(r, dict) or not str(r.get("label") or "").strip():
            continue
        label = str(r["label"]).strip()
        col = str(r.get("column") or "").strip()
        value = str(r.get("value") or "").strip()
        kind = str(r.get("kind") or "structural")
        expr = None
        if value and _numval(value) is None:
            # a formula the reader put in value ('1.2·(WT/70)^0.75') is an expression
            expr, value = value, ""
            if not re.search(r"[A-Za-z]", expr):
                notes.append(f"dropped {label!r}: value {expr!r} is not a number")
                continue
        src = cell_source(root, r.get("table"), label, value) if value else None
        if value and not src:
            if not _num_in_text(value, text):
                notes.append(f"dropped {label!r} = {value}: not found in the paper")
                continue
            tbl = str(r.get("table") or "").strip()
            if tbl:
                # a table GROBID did not grid (an image table the vision re-read holds, a
                # supplement table): still a table cell, so interpret treats its covariates as
                # the authoritative source, not footnote prose — the coordinate is the reading's
                rows_t = grid.setdefault(("row", tbl), {})
                cols_t = grid.setdefault(("col", tbl), {})
                ri = rows_t.setdefault(label, len(rows_t) + 1)
                ci = cols_t.setdefault(col, len(cols_t) + 1)
                src = f"{stem}:v3_{re.sub(r'[^a-z0-9]+', '_', tbl.lower()).strip('_')}:row{ri}:col{ci}"
            else:
                src = f"{stem}:v3_text"
        if not value and not expr:
            continue
        comp = mets.get(str(r.get("compound") or "").strip().lower(), "")
        # a table row is structural whatever it reports (the staged transcribe reads a table's
        # AUC / t½ rows the same way); a model output quoted only in the text is a validation
        # target, as the staged prose reader tags it
        in_located = (not loc_labels or
                      v2._table_label(str(r.get("table") or "")).lower() in loc_labels)
        role = ("covariate" if kind == "covariate" else
                "validation" if kind == "derived" and not (r.get("table") and in_located)
                else "structural")
        rec = v2._rec(
            label_verbatim=f"{label} — {col}" if col else label,
            value=value or None, value_expression=expr,
            unit_verbatim=str(r.get("unit") or "").strip() or v2._unit_from_label(label),
            uncertainty_value=str(r.get("uncertainty") or "").strip() or None,
            compound=comp, is_covariate_term=kind == "covariate",
            parent_parameter_verbatim=None,
            role_hint=role, source=src or f"{stem}:v3_text")
        rec["reader_parameter_id"] = str(r.get("parameter_id") or "").strip() or None
        rec["reader_quote"] = str(r.get("quote") or "")[:200]
        # what a covariate acts on, kept beside the record — NOT parent_parameter_verbatim,
        # which interpret reads as an equation-defined parameter (Van_2013's CL/F became one)
        rec["reader_on_parameter"] = str(r.get("on_parameter") or "").strip() or None
        if kind in _VAR_PREFIX:
            rec["section_role"] = _VAR_PREFIX[kind]
            rec["section_context"] = col or kind
        if role == "validation":
            rec["source_section"] = "results"
        recs.append(rec)
    notes += _tag_fm_rows(recs, out, metabolites)
    has_fm = bool(_fm_answer(out)["fractions"])
    # codes a row already gives a typical VALUE for: an equation for one of them only restates
    # the covariate model around that value (Van_2013 'CL/F = X·(WT/80)^0.372, X = 16.0 …') and
    # interpret would make the parameter equation-defined and move 16.0 into a variable
    valued = {v2.link_parameter(_base(r["label_verbatim"]), "", r.get("unit_verbatim") or "")
              .get("parameter_id") for r in recs
              if r.get("role_hint") == "structural" and r.get("value") and not r.get("section_role")}
    valued.discard(v2.NIL_ID)
    for e in out.get("equations") or []:
        lhs, rhs = str((e or {}).get("lhs") or "").strip(), str((e or {}).get("rhs") or "").strip()
        if has_fm and re.match(r"f\s*m", lhs, re.I):
            # how the fm combine is fm_combination's answer (stamped as the fm_scheme); as an
            # equation it would turn the per-metabolite fm into one equation-defined fm
            continue
        lpid = v2.link_parameter(re.sub(r"^(?:population\s+mean|typical)\s+", "", lhs, flags=re.I)
                                 ).get("parameter_id")
        if lpid in valued:
            notes.append(f"equation for {lhs!r} kept out: the table gives its typical value")
            continue
        if lhs and rhs:
            recs.append({"label_verbatim": lhs, "value": None, "value_expression": rhs,
                         "role_hint": "model_equation", "compound": "",
                         "source": f"{stem}:methods_prose"})
    return {"records": recs, "extraction_notes": notes,
            "text_source": None, "pk_version": VERSION}


def _base(label: str) -> str:
    return str(label or "").split(" — ", 1)[0].strip()


def _tag_fm_rows(recs: list[dict], out: dict, metabolites: list[str]) -> list[str]:
    """A model with one fm per metabolite prints them as numbered symbols on the parent's rows
    (Jung_2024: fm1, fm2). The staged pipeline tags fm_i to metabolite i and pk.fm_scheme says
    how they combine; untagged, the two collide on the parent's Q45 and one is dropped. When
    the reading answered the combination for as many metabolites as there are numbered fm
    symbols, tag them in order (fm1 → the first metabolite) — and the symbol's covariate and
    variability rows ('fm1~IM') with it."""
    fc = [str(x.get("metabolite") or "") for x in ((out.get("fm_combination") or {})
                                                   .get("fractions") or [])
          if isinstance(x, dict) and str(x.get("expression") or "").strip()]
    order = [m for m in metabolites if m in fc]
    syms = sorted({_base(r["label_verbatim"]) for r in recs
                   if not r.get("compound") and r.get("role_hint") == "structural"
                   and not r.get("section_role")
                   and (r.get("reader_parameter_id") == "Q45"
                        or re.fullmatch(r"f\s*m\s*\d+", _base(r["label_verbatim"]), re.I))},
                  key=lambda s: int((re.findall(r"\d+", s) or ["0"])[-1]))
    if len(order) < 2 or len(syms) != len(order):
        return []
    tag = dict(zip(syms, order))
    for r in recs:
        b = _base(r["label_verbatim"])
        hit = next((s for s in syms if re.match(rf"{re.escape(s)}(?![A-Za-z0-9])", b)), None)
        if hit and not r.get("compound"):
            r["compound"] = tag[hit]
    return [f"fm symbols tagged in order of the metabolites: "
            + ", ".join(f"{s} → {m}" for s, m in tag.items())]


def _fm_answer(out: dict) -> dict:
    fc = (out or {}).get("fm_combination") or {}
    fr = {str(x.get("metabolite") or ""): str(x.get("expression") or "")
          for x in fc.get("fractions") or [] if isinstance(x, dict) and x.get("metabolite")}
    return {"fractions": fr, "rest": fc.get("rest") or "", "evidence": fc.get("evidence") or ""}


# ── per drug ──────────────────────────────────────────────────────────────────────────────

def paper_set(pdir: Path, drug: str, *, truth_only: bool) -> list[str]:
    """The located papers (the staged gate), narrowed to the truth papers with --truth-only."""
    stems = sorted(_load(pdir / v2.LOCATE_FILE))
    if truth_only:
        t = {str(k).split("::")[0] for k in ct._load_file(ct.truth_path(drug))}
        stems = [s for s in stems if s in t]
    return stems


def extract_drug(drug: str, *, backend: str, model: str, ollama_url: str | None,
                 truth_only: bool = False, force: bool = False,
                 max_chars: int = DEFAULT_MAX_CHARS) -> dict:
    """Read every located paper of *drug* (in the active KB root — an overlay when
    PHARMACOLIB_KB_ROOT points at one) and run interpret + validate. Returns a summary."""
    slug = re.sub(r"[^a-z0-9]+", "_", drug.lower()).strip("_")
    d = paths.find_drug_dir(slug)
    pdir = d / "papers"
    t0 = time.monotonic()
    tok_all = {"in": 0, "out": 0, "calls": 0, "seconds": 0.0}
    screened = {s for s, v in _load(pdir / v2.SCREEN_FILE).items() if isinstance(v, dict)}
    if not (pdir / v2.LOCATE_FILE).is_file():
        _log(f"{slug}: no locate cache — running the staged screen + locate with {model}")
        screened = v2.screen(drug, backend=backend, model=model, ollama_url=ollama_url)
        v2.locate(drug, screened, backend=backend, model=model, ollama_url=ollama_url)
    screen = _load(pdir / v2.SCREEN_FILE)
    loc = _load(pdir / v2.LOCATE_FILE)
    stems = paper_set(pdir, drug, truth_only=truth_only)
    manifest = _load(d / "manifest.yaml")
    raw_cache = _load(pdir / RAW_FILE)
    backends: dict = {}
    transcribed, fm_answers = {}, {}
    _log(f"{slug}: {len(stems)} located paper(s) to read with {backend}:{model}")
    with _agent.token_context(slug, "pkv3"):
        for stem in stems:
            text, meta = naive.build_input(d, stem, max_chars=max_chars)
            if not text.strip():
                continue
            root = v2._load_tei_root(d, stem)
            parents, metabolites = molecules(screen.get(stem) or {})
            tables = located_tables(root, loc.get(stem) or {})
            out, tok = read_paper(drug, stem, text, manifest, tables, parents, metabolites,
                                  backend=backend, model=model, url=ollama_url,
                                  raw_cache=raw_cache, pdir=pdir, force=force, backends=backends)
            if out is None:
                continue
            for k in ("in", "out", "calls"):
                tok_all[k] += int(tok.get(k) or 0)
            tok_all["seconds"] += float(tok.get("seconds") or 0)
            tr = to_transcribe(stem, out, root, text, screen.get(stem) or {}, tables)
            if meta.get("source") == "abstract-only":
                tr["text_source"] = v2.ABSTRACT_ONLY
            transcribed[stem] = tr
            fm_answers[stem] = _fm_answer(out)
            _log(f"{slug}/{stem}: {len(out.get('rows') or [])} row(s) read → "
                 f"{len(tr['records'])} kept" + (f"; {len(tr['extraction_notes'])} note(s)"
                                                 if tr["extraction_notes"] else ""))
    cur = _load(pdir / v2.TRANSCRIBE_FILE)
    cur.update(transcribed)
    _dump(pdir / v2.TRANSCRIBE_FILE, cur)
    # interpret WITHOUT a backend: the staged deterministic rules only
    interp = v2.interpret(drug, transcribed, backend=None, force=True)
    for key, rec in interp.items():
        stem = v2._base_stem(key)
        rec.setdefault("provenance", {})["pk_version"] = VERSION
        fl = fm_scheme.stamp(rec, fm_answers.get(stem) or {})
        if fl:
            rec.setdefault("interpretation_flags", []).append(fl)
    allr = _load(pdir / v2.INTERPRET_FILE)
    allr.update(interp)
    _dump(pdir / v2.INTERPRET_FILE, allr)
    val = v2.validate(drug, interp, force=True)
    n_ok = sum(1 for v in val.values()
               if ((v or {}).get("scholar_validation") or {}).get("provisional_status") == "extracted")
    el = time.monotonic() - t0
    _log(f"{slug}: {len(interp)} popPK record(s) from {len(transcribed)} paper(s), {n_ok} "
         f"extracted | {tok_all['calls']} call(s), tokens in={tok_all['in']} "
         f"out={tok_all['out']}, {el / 60:.1f} min")
    return {"drug": d.name, "backend": backend, "model": model, "papers": len(stems),
            "records": len(interp), "extracted": n_ok, "tokens": tok_all,
            "timings_s": {"total": round(el, 2), "llm": round(tok_all["seconds"], 2)},
            "generated_at": _ts()}


def overlay_tag(backend: str, model: str | None) -> str:
    m = re.sub(r"[^A-Za-z0-9]+", "_", model or "default").strip("_")
    tag = f"{TAG_PREFIX}__{backend}__{m}"
    eff = (os.environ.get("OPENAI_REASONING_EFFORT") or "").strip()
    return tag + (f"__{eff}" if backend == "openai" and eff else "")


def _seed_gate(canon: Path, ov: Path, screen_from: Path | None) -> str:
    """Copy the staged screen/locate caches into the overlay (never over existing ones)."""
    src = screen_from / "kb" / "drugs" / canon.name / "papers" if screen_from else None
    got = []
    for f in _GATE_FILES:
        dst = ov / "papers" / f
        if dst.exists() or src is None or not (src / f).is_file():
            continue
        shutil.copyfile(src / f, dst)
        got.append(f)
    return ", ".join(got)


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    g = ap.add_mutually_exclusive_group(required=True)
    g.add_argument("--drug", action="append")
    g.add_argument("--source")
    ap.add_argument("--backend", default=DEFAULT_BACKEND)
    ap.add_argument("--model", default=None)
    ap.add_argument("--ollama-url", default=ollama_host())
    ap.add_argument("--overlay", action="store_true",
                    help="write to benchmark/pkv3__{backend}__{model}/kb/, not the canonical KB")
    ap.add_argument("--out", default=str(paths.benchmark_root()))
    ap.add_argument("--screen-from", default=None,
                    help="a staged benchmark overlay (benchmark/{tag}) whose screen + locate "
                         "caches this run reuses — the same gate as the strategy it is compared "
                         "with; without it the staged screen + locate run here")
    ap.add_argument("--truth-only", action="store_true",
                    help="read only the located papers that carry curated PK truth")
    ap.add_argument("--force", action="store_true", help="ignore cached readings")
    ap.add_argument("--max-chars", type=int, default=DEFAULT_MAX_CHARS)
    a = ap.parse_args(argv)
    os.environ.setdefault("PK_OLLAMA_NUM_CTX", naive.DEFAULT_NUM_CTX)
    os.environ.setdefault("PK_OLLAMA_TIMEOUT", naive.DEFAULT_TIMEOUT_S)
    model = a.model or DEFAULT_MODELS.get(a.backend)
    dirs = ([paths.find_drug_dir(re.sub(r"[^a-z0-9]+", "_", x.lower()).strip("_")) for x in a.drug]
            if a.drug else paths.resolve_source_dirs(a.source))
    dirs = [x for x in dirs if x is not None]
    tag = overlay_tag(a.backend, model)
    out_root = Path(a.out)
    runs = []
    for d in dirs:
        drug = paths.entity_name(d)
        if a.overlay:
            ov = out_root / tag / "kb" / "drugs" / d.name
            naive._link_identity(d, ov)
            seeded = _seed_gate(d, ov, Path(a.screen_from) if a.screen_from else None)
            if seeded:
                _log(f"{d.name}: gate from {a.screen_from}: {seeded}")
            os.environ["PHARMACOLIB_KB_ROOT"] = str((out_root / tag / "kb").resolve())
        try:
            s = extract_drug(drug, backend=a.backend, model=model, ollama_url=a.ollama_url,
                             truth_only=a.truth_only, force=a.force, max_chars=a.max_chars)
        except Exception as e:                                      # noqa: BLE001
            _log(f"{d.name}: FAILED ({type(e).__name__}: {e})")
            s = {"drug": d.name, "error": f"{type(e).__name__}: {e}"}
        runs.append(s)
        if a.overlay:
            bj = out_root / tag / d.name / "benchmark.json"
            bj.parent.mkdir(parents=True, exist_ok=True)
            bj.write_text(json.dumps({**s, "tag": tag, "scholar_version": "pkv3"}, indent=2),
                          encoding="utf-8")
    if a.overlay:
        naive._write_summary(out_root, tag, a.source or ",".join(a.drug), runs)
    _log(f"DONE: {sum(int(r.get('records') or 0) for r in runs)} popPK record(s)"
         + (f" → {out_root}/{tag}/kb" if a.overlay else ""))
    return 0


if __name__ == "__main__":
    sys.exit(main())
