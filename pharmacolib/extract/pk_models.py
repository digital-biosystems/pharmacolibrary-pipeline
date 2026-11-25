#!/usr/bin/env python3
"""
extract_pk_models.py — Extract population PK compartmental model parameters
from downloaded papers for a given drug.

Pipeline
--------
For each PDF in knowledgebase/drugs/drug_{NAME}/papers/:

  Step 1  Content extraction
          pdfplumber extracts full text and tables per page.
          Saved as papers/{stem}_content.yaml.

  Step 2  PopPK classification
          LLM decides whether the paper is a population PK study describing
          a compartmental model.  Papers that are not popPK are skipped.

  Step 3  Parameter extraction
          LLM extracts every compartmental model described in the paper.
          A paper may report more than one model (e.g. healthy subjects AND
          patients with renal impairment).  Each gets its own entry.
          Parameters carry a source reference (table number / page / text).

  Step 4  Missing-parameter estimation
          Standard parameters required for the model type that are absent
          are first looked up in other papers for the same drug.  If still
          missing, the LLM estimates a value with scientific rationale.
          Source is marked "estimated" or "other_paper".

Output
------
  papers/{stem}_content.yaml      — extracted text/tables per page
  papers/{stem}_pk_models.yaml    — models extracted from that paper
  pk_models.json                  — consolidated across all papers

Usage
-----
  python extract_pk_models.py --drug tolvaptan
  python extract_pk_models.py --drug tolvaptan --backend claude
  python extract_pk_models.py --drug tolvaptan --overwrite --no-estimate
"""

from pharmacolib import paths
from pharmacolib.llm_defaults import ollama_host

import argparse
import json
import os
import re
import sys
import time
from pathlib import Path

import requests

from pharmacolib.pk.agent import ollama_auth_headers as _ollama_auth_headers
import yaml

try:
    import pdfplumber
except ImportError:
    sys.exit("pdfplumber not installed — run: pip install pdfplumber")

# ---------------------------------------------------------------------------
# Paths / defaults
# ---------------------------------------------------------------------------

ANTHROPIC_MODEL   = "claude-opus-4-8"
OPENAI_MODEL      = "gpt-4.1"

OLLAMA_DEFAULT_URL   = ollama_host()
OLLAMA_DEFAULT_MODEL = "qwen3.6:27b-q8_0"

_THINKING_PATTERNS = ("qwen3", "qwq", "deepseek-r1", "r1-")

# Parameters that define a "complete" model for each structure.
# Keys are (n_compartments, route).  Apparent params (oral) use _F suffix.
_REQUIRED: dict[tuple, list[str]] = {
    (1, "oral"):       ["CL_F", "Vc_F", "ka"],
    (1, "iv"):         ["CL",   "Vc"],
    (2, "oral"):       ["CL_F", "Vc_F", "Q_F", "Vp_F", "ka"],
    (2, "iv"):         ["CL",   "Vc",   "Q",   "Vp"],
    (3, "oral"):       ["CL_F", "Vc_F", "Q2_F","Vp2_F","Q3_F","Vp3_F","ka"],
    (3, "iv"):         ["CL",   "Vc",   "Q2",  "Vp2",  "Q3",  "Vp3"],
}

# ---------------------------------------------------------------------------
# PDF content extraction
# ---------------------------------------------------------------------------

def extract_pdf_content(pdf_path: Path) -> list[dict]:
    """Return [{page, text, tables}] for every page of the PDF."""
    pages = []
    try:
        with pdfplumber.open(pdf_path) as pdf:
            for i, page in enumerate(pdf.pages):
                text = (page.extract_text() or "").strip()
                tables = []
                for tbl in page.extract_tables():
                    rows = []
                    for row in tbl:
                        cells = [str(c or "").replace("\n", " ").strip() for c in row]
                        rows.append("  |  ".join(cells))
                    tables.append("\n".join(rows))
                pages.append({"page": i + 1, "text": text, "tables": tables})
    except Exception as exc:
        print(f"    [WARN] pdfplumber error on {pdf_path.name}: {exc}")
    return pages


def pages_to_str(pages: list[dict], max_chars: int = 32000) -> str:
    """Flatten pages to a single string, tables inline."""
    parts = []
    for p in pages:
        block = f"=== Page {p['page']} ===\n{p['text']}"
        for t in p.get("tables") or []:
            block += f"\n[TABLE]\n{t}\n[/TABLE]"
        parts.append(block)
    full = "\n\n".join(parts)
    if len(full) > max_chars:
        full = full[:max_chars] + f"\n[... truncated at {max_chars} chars ...]"
    return full


# ---------------------------------------------------------------------------
# LLM call layer
# ---------------------------------------------------------------------------

def _is_thinking(model: str) -> bool:
    return any(p in model.lower() for p in _THINKING_PATTERNS)


def llm_call(prompt: str, backend: str,
             ollama_url: str = OLLAMA_DEFAULT_URL,
             ollama_model: str = OLLAMA_DEFAULT_MODEL) -> str:
    if backend == "ollama":
        return _ollama(prompt, ollama_url, ollama_model)
    if backend == "claude":
        from pharmacolib.pk.agent import AnthropicBackend
        return AnthropicBackend(model=ANTHROPIC_MODEL).complete("", prompt)
    if backend == "openai":
        from pharmacolib.pk.agent import OpenAIBackend
        return OpenAIBackend(model=OPENAI_MODEL).complete("", prompt)
    raise ValueError(f"Unknown backend: {backend}")


def _ollama(prompt: str, url: str, model: str) -> str:
    thinking = _is_thinking(model)
    num_predict = 8192 if thinking else 3072
    payload = {
        "model":      model,
        "prompt":     prompt,
        "stream":     True,
        "think":      thinking,
        "keep_alive": "1h",
        "options":    {"num_predict": num_predict},
    }
    resp = requests.post(
        f"{url.rstrip('/')}/api/generate", headers=_ollama_auth_headers(url),
        json=payload, stream=True,
        timeout=(30, 600),
    )
    if not resp.ok:
        raise RuntimeError(f"Ollama HTTP {resp.status_code}: {resp.text[:300]}")
    parts = []
    thinking_chars = 0
    done_reason = None
    for line in resp.iter_lines():
        if not line:
            continue
        chunk = json.loads(line)
        if "error" in chunk:
            raise RuntimeError(f"Ollama error: {chunk['error']}")
        parts.append(chunk.get("response", ""))
        thinking_chars += len(chunk.get("thinking", ""))
        if chunk.get("done"):
            done_reason = chunk.get("done_reason")
            break
    text = "".join(parts).strip()
    # Fallback: thinking model emitted EOS without a response — retry without thinking
    if not text and thinking and done_reason == "stop":
        print("    [ollama] thinking gave no response — retrying with think=False")
        payload["think"] = False
        payload["options"]["num_predict"] = 3072
        resp2 = requests.post(
            f"{url.rstrip('/')}/api/generate", headers=_ollama_auth_headers(url),
            json=payload, stream=True,
            timeout=(30, 300),
        )
        resp2.raise_for_status()
        parts2 = []
        for line in resp2.iter_lines():
            if not line:
                continue
            chunk = json.loads(line)
            parts2.append(chunk.get("response", ""))
            if chunk.get("done"):
                break
        text = "".join(parts2).strip()
    if not text:
        raise RuntimeError("Ollama returned empty response")
    return text


# ---------------------------------------------------------------------------
# YAML / JSON parsing helper
# ---------------------------------------------------------------------------

from pharmacolib.pk.agent import yaml_loads as parse_yaml_response


# ---------------------------------------------------------------------------
# LLM prompts
# ---------------------------------------------------------------------------

_CLASSIFY_PROMPT = """\
You are a pharmacokinetics expert.

Read the following scientific paper text and decide whether it describes a
population pharmacokinetic (popPK) analysis that fits a COMPARTMENTAL model
(e.g. one-compartment, two-compartment) to plasma concentration–time data.

Papers that describe ONLY:
  - PK summaries (AUC, Cmax, t½) without fitting a structural model
  - PD or PKPD models without a separate PK compartmental component
  - Literature reviews
should be classified as is_popPK: false.

Paper text:
{text}

Output ONLY YAML:
is_popPK: true|false
compartments: <integer or null>
route: <oral|iv|im|sc|other or null>
software: <NONMEM|Monolix|other or null>
populations:   # list of distinct patient/subject groups the model was built for
  - <string>
notes: <one sentence summary, or null>
"""

_EXTRACT_PROMPT = """\
You are a pharmacokinetics expert. Extract ALL compartmental PK model
parameter estimates from the paper text below.

A single paper may report separate models for different populations
(e.g. healthy subjects vs. patients with renal impairment, or different
dose groups). Extract EACH as a separate entry in the models list.

OCR notes: subscripts sometimes appear on the next line (e.g. "V\\n  c"
means Vc). Greek letters may appear as their names (omega, sigma).
Parameter names like CL/F, V/F mean apparent clearance/volume (oral dosing).

Paper reference: {ref}
Paper text:
{text}

Output ONLY YAML with this exact schema:

models:
  - population: <string — label for this group, e.g. "healthy adults">
    n_subjects: <integer or null>
    compartments: <integer>
    route: <oral|iv|im|sc|other>
    parameters:
      # Use canonical names: CL_F (apparent CL), Vc_F, Q_F, Vp_F, ka, Tlag, F
      # For IV: CL, Vc, Q, Vp
      # For 3-compartment add: Q2_F/Q2, Vp2_F/Vp2, Q3_F/Q3, Vp3_F/Vp3
      <param_name>:
        value: <number or null>
        unit: <string>
        iiv_cv_pct: <number or null>     # inter-individual variability %CV
        sem_pct: <number or null>        # standard error of mean %
        notes: <string or null>          # e.g. covariate formula, dose-dependence
        source_detail: <"Table N", "text p.N", "Fig. N", etc.>
    covariates:
      - parameter: <param_name>
        covariate: <string>
        effect: <string>           # e.g. "power 0.372", "-6.69 L/h for CHF NYHA 1-2"
    notes: <string or null>
"""

_ESTIMATE_PROMPT = """\
You are a pharmacokinetics expert.

The compartmental PK model below is missing some standard parameters.
Use the known parameters, the drug name, and pharmacokinetic principles
to estimate reasonable values for the missing parameters.

Drug: {drug}
Model: {compartments}-compartment, {route}
Population: {population}

Known parameters:
{known}

Parameters to estimate:
{missing}

For each missing parameter provide:
  value: <number>
  unit: <string>
  rationale: <one sentence scientific justification>
  confidence: low | medium | high

Also consider: if the route is oral and only apparent parameters (CL/F, Vc/F)
are known, F cannot be determined without IV data — set value: null and explain.

Output ONLY YAML:
estimates:
  <param_name>:
    value: <number or null>
    unit: <string>
    rationale: <string>
    confidence: low|medium|high
"""


# ---------------------------------------------------------------------------
# Paper reference builder
# ---------------------------------------------------------------------------

def _paper_ref(meta: dict, pdf_path: Path) -> dict:
    pmid = str(meta.get("pmid", "")).strip()
    return {
        "file":       pdf_path.name,
        "authors":    (meta.get("authors") or "").strip(),
        "year":       str(meta.get("year") or "").strip(),
        "title":      (meta.get("title") or "").strip(),
        "pmid":       pmid,
        "pubmed_url": f"https://pubmed.ncbi.nlm.nih.gov/{pmid}" if pmid else "",
        "doi":        (meta.get("doi") or "").strip(),
    }


def _ref_short(meta: dict) -> str:
    first = (meta.get("authors") or "Unknown").split(";")[0].split()[0]
    year  = str(meta.get("year") or "")
    return f"{first} {year}".strip() or meta.get("file", "unknown")


# ---------------------------------------------------------------------------
# Per-paper processing
# ---------------------------------------------------------------------------

def process_paper(pdf_path: Path, meta: dict, papers_dir: Path,
                  backend: str, ollama_url: str, ollama_model: str,
                  overwrite: bool) -> list[dict]:
    """
    Extract PK models from one PDF.  Returns list of model dicts (may be empty).
    Writes {stem}_content.yaml and {stem}_pk_models.yaml.
    """
    stem        = pdf_path.stem
    content_out = papers_dir / f"{stem}_content.yaml"
    models_out  = papers_dir / f"{stem}_pk_models.yaml"

    # ── Step 1: content extraction ────────────────────────────────────────────
    if not content_out.exists() or overwrite:
        print(f"  Extracting text from {pdf_path.name} ...", flush=True)
        pages = extract_pdf_content(pdf_path)
        with open(content_out, "w", encoding="utf-8") as f:
            yaml.dump({"pages": pages}, f, allow_unicode=True,
                      sort_keys=False, default_flow_style=False)
    else:
        with open(content_out, encoding="utf-8") as f:
            pages = (yaml.safe_load(f) or {}).get("pages", [])

    full_text = pages_to_str(pages)
    if not full_text.strip():
        print(f"  [SKIP] {pdf_path.name}: no extractable text")
        return []

    # ── Step 2: classify ──────────────────────────────────────────────────────
    if not models_out.exists() or overwrite:
        print(f"  Classifying {pdf_path.name} ...", flush=True)
        classify_text = pages_to_str(pages[:6], max_chars=10000)  # abstract + methods
        try:
            raw = llm_call(
                _CLASSIFY_PROMPT.format(text=classify_text),
                backend, ollama_url, ollama_model,
            )
            assessment = parse_yaml_response(raw)
        except Exception as exc:
            print(f"    [WARN] classification failed: {exc}")
            # Don't write a stub — let the paper be retried next run
            return []

        if not assessment.get("is_popPK"):
            print(f"  [SKIP] {pdf_path.name}: not a popPK paper "
                  f"({assessment.get('notes', '')})")
            # Write a stub so we don't re-classify on next run
            with open(models_out, "w", encoding="utf-8") as f:
                yaml.dump({"is_popPK": False,
                           "assessment": assessment,
                           "models": []},
                          f, allow_unicode=True, sort_keys=False)
            return []

        print(f"  [popPK] {pdf_path.name}: "
              f"{assessment.get('compartments','?')}C, "
              f"populations={assessment.get('populations', [])}")

        # ── Step 3: parameter extraction ─────────────────────────────────────
        ref_short = _ref_short(meta)
        print(f"  Extracting PK parameters from {pdf_path.name} ...", flush=True)
        try:
            raw = llm_call(
                _EXTRACT_PROMPT.format(text=full_text, ref=ref_short),
                backend, ollama_url, ollama_model,
            )
            extracted = parse_yaml_response(raw)
        except Exception as exc:
            print(f"    [WARN] extraction failed: {exc}")
            extracted = {"models": []}

        raw_models = (extracted or {}).get("models") or []

        # Attach paper reference to every model
        paper_ref = _paper_ref(meta, pdf_path)
        for m in raw_models:
            m["paper"] = paper_ref

        # Write per-paper output
        with open(models_out, "w", encoding="utf-8") as f:
            yaml.dump({"is_popPK": True,
                       "assessment": assessment,
                       "models": raw_models},
                      f, allow_unicode=True, sort_keys=False,
                      default_flow_style=False)

        return raw_models

    else:
        # Already processed — load existing
        with open(models_out, encoding="utf-8") as f:
            data = yaml.safe_load(f) or {}
        if not data.get("is_popPK"):
            return []
        return data.get("models") or []


# ---------------------------------------------------------------------------
# Missing-parameter estimation
# ---------------------------------------------------------------------------

def _canonical_params(compartments: int, route: str) -> list[str]:
    """Return the list of required parameters for this model type."""
    key = (compartments, route.lower() if route else "oral")
    return _REQUIRED.get(key, _REQUIRED.get((compartments, "oral"), []))


def _find_in_other_models(param: str, models: list[dict],
                           exclude_id: str) -> dict | None:
    """Look for param in models from other papers."""
    for m in models:
        if m.get("_id") == exclude_id:
            continue
        p = (m.get("parameters") or {}).get(param)
        if p and p.get("value") is not None:
            paper = m.get("paper", {})
            return {
                "value":        p["value"],
                "unit":         p.get("unit", ""),
                "source":       "other_paper",
                "source_paper": _ref_short(paper),
                "source_pmid":  paper.get("pmid", ""),
            }
    return None


def estimate_missing(model: dict, all_models: list[dict],
                     drug_name: str,
                     backend: str, ollama_url: str, ollama_model: str) -> None:
    """
    Fill in missing required parameters in `model` in-place.
    Tries other papers first; falls back to LLM estimation.
    """
    compartments = model.get("compartments") or model.get("model_structure", {}).get("compartments", 1)
    route        = model.get("route") or model.get("model_structure", {}).get("route", "oral")
    population   = model.get("population", "unspecified")
    params = model.get("parameters") or {}
    model["parameters"] = params
    required     = _canonical_params(compartments, route)
    model_id     = model.get("_id", "")

    missing = [p for p in required if p not in params or
               ((params[p] or {}).get("value") is None and
                "notes" not in (params.get(p) or {}))]
    if not missing:
        return

    to_estimate = []
    for p in missing:
        found = _find_in_other_models(p, all_models, model_id)
        if found:
            params[p] = found
        else:
            to_estimate.append(p)

    if not to_estimate:
        return

    known_yaml = yaml.dump({k: v for k, v in params.items() if (v or {}).get("value") is not None},
                           default_flow_style=False)
    print(f"    Estimating {to_estimate} for {population!r} ...", flush=True)
    try:
        raw = llm_call(
            _ESTIMATE_PROMPT.format(
                drug=drug_name,
                compartments=compartments,
                route=route,
                population=population,
                known=known_yaml,
                missing=", ".join(to_estimate),
            ),
            backend, ollama_url, ollama_model,
        )
        result = parse_yaml_response(raw)
        estimates = (result or {}).get("estimates") or {}
        for p, est in estimates.items():
            params[p] = {
                "value":      est.get("value"),
                "unit":       est.get("unit", ""),
                "source":     "estimated",
                "rationale":  est.get("rationale", ""),
                "confidence": est.get("confidence", "low"),
            }
    except Exception as exc:
        print(f"    [WARN] estimation failed: {exc}")
        for p in to_estimate:
            params[p] = {"value": None, "source": "missing",
                         "notes": f"estimation failed: {exc}"}


# ---------------------------------------------------------------------------
# Per-drug orchestration
# ---------------------------------------------------------------------------

def process_drug(drug_dir: Path, backend: str,
                 ollama_url: str, ollama_model: str,
                 overwrite: bool, no_estimate: bool) -> None:
    papers_dir = drug_dir / "papers"
    if not papers_dir.exists():
        print(f"No papers/ directory in {drug_dir.name}")
        return

    drug_name = paths.entity_name(drug_dir)  # strip "drug_" prefix

    # Collect all PDFs and their metadata
    pdfs: list[tuple[Path, dict]] = []
    for pdf_path in sorted(papers_dir.glob("*.pdf")):
        meta_path = papers_dir / f"{pdf_path.stem}_metadata.yaml"
        meta: dict = {}
        if meta_path.exists():
            with open(meta_path, encoding="utf-8") as f:
                meta = yaml.safe_load(f) or {}
        pdfs.append((pdf_path, meta))

    if not pdfs:
        print(f"No PDFs found in {papers_dir}")
        return

    print(f"\n{'='*60}")
    print(f"Drug: {drug_name}  ({len(pdfs)} PDF(s))")
    print(f"{'='*60}")

    all_models: list[dict] = []

    for pdf_path, meta in pdfs:
        models = process_paper(
            pdf_path, meta, papers_dir,
            backend, ollama_url, ollama_model, overwrite,
        )
        all_models.extend(models)

    if not all_models:
        print(f"\nNo population PK models found for {drug_name}.")
        return

    # Assign stable IDs
    for i, m in enumerate(all_models):
        paper_stem = Path(m.get("paper", {}).get("file", "unknown")).stem
        pop_label  = re.sub(r"[^\w]+", "_", m.get("population", "model")).lower()
        m["_id"]   = f"{paper_stem}_{pop_label}_{i+1}"

    # ── Step 4: missing-parameter estimation ─────────────────────────────────
    if not no_estimate:
        print(f"\nChecking for missing parameters ...")
        for m in all_models:
            estimate_missing(m, all_models, drug_name, backend, ollama_url, ollama_model)

    # Remove internal ID helper before saving
    for m in all_models:
        m.pop("_id", None)

    # ── Consolidate to pk_models.json ────────────────────────────────────────
    output = {
        "drug":         drug_name,
        "generated_at": __import__("datetime").datetime.now(
            __import__("datetime").timezone.utc).isoformat(),
        "n_models":     len(all_models),
        "models":       all_models,
    }
    out_path = drug_dir / "pk_models.json"
    with open(out_path, "w", encoding="utf-8") as f:
        json.dump(output, f, indent=2, ensure_ascii=False)

    print(f"\n[OK] {len(all_models)} model(s) written to {out_path}")
    for m in all_models:
        paper = m.get("paper", {})
        print(f"     • {_ref_short(paper)}: "
              f"{m.get('compartments','?')}C {m.get('route','?')} — "
              f"{m.get('population','?')}  "
              f"({len(m.get('parameters') or {})} params)")


# ---------------------------------------------------------------------------
# CLI
# ---------------------------------------------------------------------------

def main() -> None:
    parser = argparse.ArgumentParser(
        description="Extract population PK model parameters from downloaded papers.",
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog=__doc__,
    )
    parser.add_argument("--drug",          metavar="NAME", required=True,
                        help="Drug name — matches drug_{NAME} directory")
    parser.add_argument("--backend",       default=os.environ.get("CHART_BACKEND", "ollama"),
                        choices=["ollama", "claude", "openai"],
                        help="LLM backend (default: ollama)")
    parser.add_argument("--ollama-url",    default=None,
                        help=f"Ollama base URL (default: {OLLAMA_DEFAULT_URL})")
    parser.add_argument("--ollama-model",  default=OLLAMA_DEFAULT_MODEL,
                        help=f"Ollama model (default: {OLLAMA_DEFAULT_MODEL})")
    parser.add_argument("--overwrite",     action="store_true",
                        help="Re-process papers that already have output files")
    parser.add_argument("--no-estimate",   action="store_true",
                        help="Skip missing-parameter estimation step")
    args = parser.parse_args()

    from pharmacolib import paths as kb_paths
    drug_dir = kb_paths.find_drug_dir(args.drug)   # spans drugs/ + drugs_non_atc/
    if not drug_dir.is_dir():
        sys.exit(f"ERROR: directory not found: {drug_dir}")

    ollama_url = args.ollama_url or OLLAMA_DEFAULT_URL

    process_drug(
        drug_dir,
        backend=args.backend,
        ollama_url=ollama_url,
        ollama_model=args.ollama_model,
        overwrite=args.overwrite,
        no_estimate=args.no_estimate,
    )


if __name__ == "__main__":
    main()
