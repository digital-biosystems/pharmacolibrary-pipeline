#!/usr/bin/env python3
"""
pk/scholaradr.py — adverse-drug-reaction (ADR) evidence records, one drug × one paper at a time.

    python -m pharmacolib.pk.scholaradr --drug fluorouracil --paper Smith_2010 \
        --backend ollama --ollama-url http://example.invalid --model qwen3.8:27b-mtp-q8_0
    python -m pharmacolib.pk.scholaradr --source do1 --max-papers 5 --backend einfracz --model qwen3.8-27b

Implements layer 1 of the ADR record design: papers/_adr_evidence.yaml, an item per (paper, reaction):
reaction term, organ class, type, a VERBATIM snippet of the paper, a description, and what can
be measured (incidence, effect measures, onset, exposure and toxicology markers), risk modifiers,
management and the monitoring steps the paper recommends.

CALLS. Per paper:
  1. identify   one call: the distinct adverse reactions the paper reports for the drug, each with
                the sentence that evidences it (verbatim). 'none' is an allowed answer.
  2. detail     one call PER reaction: the full record for that reaction only. A reaction read in
                isolation cannot take the numbers of its neighbour.
Both calls begin with the same system prompt and the same paper text, and put their question
AFTER the paper, so the server's prompt cache serves the paper to every call after the first.

CHECKS (deterministic, no LLM), as the other extractors do:
  - the snippet must occur in the paper text (whitespace, ligature and hyphen differences are
    ignored) — otherwise the record is 'rejected' (kept, for inspection, not used);
  - every number of the incidence and effect measures must occur in the paper text — otherwise
    'route_to_review' with a flag;
  - plausibility: 0 <= incidence <= 100 %, events <= exposed.
Raw answers are cached in papers/_adr_raw.yaml (input hash + model); --force rereads.
"""
from __future__ import annotations

from pharmacolib.llm_defaults import DEFAULT_BACKEND
import argparse
import hashlib
import re
import sys
import time
import unicodedata
from datetime import datetime, timezone
from pathlib import Path

import yaml

from pharmacolib import paths
from pharmacolib.evaluation import naive as naive
from pharmacolib.pk.agent import DEFAULT_MODELS, make_backend

VERSION = "adr-v1"
OUT_FILE = "_adr_evidence.yaml"
RAW_FILE = "_adr_raw.yaml"
DEFAULT_MAX_CHARS = naive.DEFAULT_MAX_CHARS
DEFAULT_MAX_ADRS = 12

ORGAN_CLASSES = ["skin", "liver", "kidney_urinary", "blood", "cardiovascular", "nervous_system",
                 "gastrointestinal", "immune_hypersensitivity", "endocrine_metabolic",
                 "respiratory", "musculoskeletal", "eye", "ear", "reproductive_fetal",
                 "infection", "neoplasm", "psychiatric", "local_site", "general", "other"]
ADR_TYPES = ["A_dose_related", "B_idiosyncratic", "C_chronic", "D_delayed", "E_withdrawal",
             "F_treatment_failure", "unknown"]
MECHANISMS = ["hypersensitivity", "pharmacological_extension", "off_target",
              "reactive_metabolite", "drug_interaction", "pharmacogenetic", "cumulative_toxicity",
              "immune_mediated", "unknown"]
SERIOUSNESS = ["death", "life_threatening", "hospitalisation", "disability", "congenital",
               "medically_important", "not_serious", "unknown"]
EVIDENCE_KINDS = ["meta_analysis", "rct", "cohort", "case_control", "case_series", "case_report",
                  "review", "label", "guideline", "in_vitro", "animal", "pk_pd_model", "other"]
MODIFIER_TYPES = ["genotype", "organ_function", "dose", "age", "sex", "ancestry",
                  "co_medication", "comorbidity", "exposure", "other"]
MONITOR_TIERS = ["home", "primary_care", "laboratory", "hospital"]

SYSTEM_PROMPT = (
    "You are a drug-safety curator reading ONE scientific paper about ONE drug. You extract "
    "ADVERSE DRUG REACTIONS (harmful, unintended responses to the drug at normal doses, plus "
    "toxicity at high exposure) that the paper itself reports, studies or reviews for that drug. "
    "Rules: (1) every snippet and verbatim field is copied EXACTLY from the paper, never "
    "paraphrased; (2) only reactions of the named drug (or its metabolite) count — not of other "
    "drugs in a combination unless the paper attributes them to the combination; (3) a symptom of "
    "the disease being treated is not a reaction unless the paper attributes it to the drug; "
    "(4) numbers are copied as printed, with their unit; leave a field empty (\"\") when the paper "
    "does not give it — never infer or estimate a number; (5) answer only with the JSON object."
)

IDENTIFY_SCHEMA = {"type": "object", "properties": {
    "paper_kind": {"type": "string", "enum": EVIDENCE_KINDS},
    "reactions": {"type": "array", "items": {"type": "object", "properties": {
        "term": {"type": "string"},
        "organ_class": {"type": "string", "enum": ORGAN_CLASSES},
        "snippet": {"type": "string"}},
        "required": ["term", "organ_class", "snippet"]}}},
    "required": ["paper_kind", "reactions"]}

_STR = {"type": "string"}
_EFFECT = {"type": "object", "properties": {
    "kind": {"type": "string", "enum": ["RR", "OR", "HR", "IRR", "risk_difference", "NNH", "other"]},
    "value": _STR, "ci95": _STR, "modifier": _STR, "reference": _STR},
    "required": ["kind", "value", "ci95", "modifier", "reference"]}
_EXPOSURE = {"type": "object", "properties": {
    "analyte": _STR, "metric": _STR, "relation": _STR, "value": _STR, "unit": _STR},
    "required": ["analyte", "metric", "relation", "value", "unit"]}
_TOX = {"type": "object", "properties": {
    "metric": {"type": "string", "enum": ["LD50", "LDLo", "TDLo", "NOAEL", "LOAEL", "MTD", "DLT",
                                         "other"]},
    "value": _STR, "unit": _STR, "species": _STR, "route": _STR},
    "required": ["metric", "value", "unit", "species", "route"]}
_MODIFIER = {"type": "object", "properties": {
    "type": {"type": "string", "enum": MODIFIER_TYPES}, "factor": _STR, "gene": _STR,
    "allele": _STR, "direction": {"type": "string", "enum": ["increases", "decreases", "unknown"]},
    "note": _STR},
    "required": ["type", "factor", "gene", "allele", "direction", "note"]}
_MONITOR = {"type": "object", "properties": {
    "tier": {"type": "string", "enum": MONITOR_TIERS},
    "purpose": {"type": "string", "enum": ["detect", "confirm", "grade", "differentiate", "exclude"]},
    "method": {"type": "string", "enum": ["patient_report", "self_measurement", "lab_test",
                                          "imaging", "ecg", "biopsy", "genotype", "other"]},
    "target": _STR, "analyte": _STR, "frequency": _STR, "trigger": _STR, "action": _STR},
    "required": ["tier", "purpose", "method", "target", "analyte", "frequency", "trigger", "action"]}
DETAIL_SCHEMA = {"type": "object", "properties": {
    "term": _STR, "term_verbatim": _STR,
    "organ_class": {"type": "string", "enum": ORGAN_CLASSES},
    "adr_type": {"type": "string", "enum": ADR_TYPES},
    "mechanism": {"type": "string", "enum": MECHANISMS},
    "description": _STR, "evidence_snippet": _STR,
    "seriousness": {"type": "array", "items": {"type": "string", "enum": SERIOUSNESS}},
    "severity_grade": {"type": "integer"},                    # CTCAE 1-5; 0 = not stated
    "reversible": {"type": "string", "enum": ["yes", "no", "unknown"]},
    "incidence_text": _STR,                                   # as printed, e.g. "1-2%", "12/150"
    "incidence_percent_low": _STR, "incidence_percent_high": _STR,
    "n_events": _STR, "n_exposed": _STR,
    "denominator": {"type": "string", "enum": ["patients", "patient_years", "doses", "courses",
                                               "unknown"]},
    "comparator_incidence": _STR,
    "effect_measures": {"type": "array", "items": _EFFECT},
    "dose_response": _STR,
    "exposure_markers": {"type": "array", "items": _EXPOSURE},
    "toxicology": {"type": "array", "items": _TOX},
    "onset_text": _STR, "onset_low": _STR, "onset_high": _STR, "onset_unit": _STR,
    "population": _STR, "population_n": _STR,
    "risk_modifiers": {"type": "array", "items": _MODIFIER},
    "management": _STR,
    "monitoring": {"type": "array", "items": _MONITOR},
    "evidence_kind": {"type": "string", "enum": EVIDENCE_KINDS},
    "causality": _STR},
    "required": ["term", "term_verbatim", "organ_class", "adr_type", "mechanism", "description",
                 "evidence_snippet", "seriousness", "severity_grade", "reversible",
                 "incidence_text", "incidence_percent_low", "incidence_percent_high", "n_events",
                 "n_exposed", "denominator", "comparator_incidence", "effect_measures",
                 "dose_response", "exposure_markers", "toxicology", "onset_text", "onset_low",
                 "onset_high", "onset_unit", "population", "population_n", "risk_modifiers",
                 "management", "monitoring", "evidence_kind", "causality"]}


def _ts() -> str:
    return datetime.now().strftime("%Y-%m-%d %H:%M:%S")


def _log(msg: str) -> None:
    print(f"[{_ts()}] [adr] {msg}", flush=True)


# ── prompts ───────────────────────────────────────────────────────────────────────────────

def paper_block(drug: str, manifest: dict, text: str) -> str:
    """Everything before the question: identical for the identify call and every detail call."""
    names = [str(x) for k in ("synonyms", "brands") for x in (manifest.get(k) or [])][:12]
    return (f"DRUG: {drug}\nALSO KNOWN AS: {', '.join(dict.fromkeys(names)) or '—'}\n\n"
            "===== PAPER =====\n" + text + "\n===== END =====\n\n")


IDENTIFY_TASK = (
    "TASK: list the distinct adverse reactions of the drug that this paper reports, studies or "
    "reviews (one entry per reaction TERM, merge synonyms, merge grades of the same reaction). "
    "For each: term (a short normal medical term), organ_class, and snippet = the one or two "
    "sentences of the paper that best evidence it, copied exactly (at most 400 characters). "
    "paper_kind = the study type. If the paper reports no adverse reaction of the drug, return an "
    "empty list."
)


def detail_task(term: str, snippet: str) -> str:
    return (
        f"TASK: describe ONE adverse reaction of the drug in full: \"{term}\" (evidence already "
        f"found: \"{snippet}\"). Use only what the paper says about THIS reaction.\n"
        "- term_verbatim: the words the paper uses. evidence_snippet: the best 1-2 sentences, "
        "copied exactly. description: one plain sentence stating what happens, in whom, how often "
        "— using only facts of the paper.\n"
        "- seriousness: ICH criteria that the paper states or clearly implies; severity_grade: the "
        "CTCAE grade (1-5) if graded, else 0.\n"
        "- incidence_text: the frequency as printed (\"1-2%\", \"12/150\", \"grade 3-4: 8%\"); "
        "incidence_percent_low/high: the same as percent numbers (equal when one value); "
        "n_events, n_exposed when given; denominator; comparator_incidence = the control arm's "
        "frequency.\n"
        "- effect_measures: RR/OR/HR with CI per risk modifier (e.g. carrier vs non-carrier). "
        "exposure_markers: a concentration/AUC/dose level the paper links to the reaction. "
        "toxicology: animal or in-vitro doses (LD50, NOAEL …) with species and route.\n"
        "- onset: when after starting the drug (onset_text as printed; low/high/unit as numbers). "
        "population: who was studied; risk_modifiers: factors that raise or lower the risk "
        "(genotype with gene and allele, kidney/liver function, dose, age, co-medication).\n"
        "- management: what the paper says to do. monitoring: how the paper says to watch for it, "
        "as steps — tier home (symptoms the patient reports, self-measurements), primary_care, "
        "laboratory (named test), hospital — with trigger and action. Empty list if not stated.\n"
        "- evidence_kind of THIS statement; causality = any causality assessment reported.\n"
        "Leave every field you cannot fill from the paper as \"\" / [] / 0 / \"unknown\"."
    )


# ── text matching ─────────────────────────────────────────────────────────────────────────

_FOLD = str.maketrans({"‐": "-", "‑": "-", "‒": "-", "–": "-", "—": "-", "−": "-",
                       "‘": "'", "’": "'", "“": '"', "”": '"', "µ": "μ",
                       "­": ""})


def squash(s: str) -> str:
    """Whitespace-, hyphen-, ligature- and case-insensitive form for substring checks."""
    s = unicodedata.normalize("NFKC", s or "").translate(_FOLD).lower()
    s = re.sub(r"-\s*\n\s*", "", s)                     # hyphenation at a line break
    return re.sub(r"[\s ]+", " ", s).strip()


def snippet_found(snippet: str, text_squashed: str) -> bool:
    sq = squash(snippet).strip(" .…\"'")
    if len(sq) < 12:
        return False
    if sq in text_squashed:
        return True
    # a model may join two sentences or drop a bracketed citation: accept when its pieces occur
    parts = [p.strip() for p in re.split(r"\s*(?:\.\.\.|…|\[\.\.\.\]|\.\s)\s*", sq) if len(p.strip()) >= 12]
    return bool(parts) and all(p in text_squashed for p in parts)


_NUM = re.compile(r"\d+(?:[.,]\d+)?")


def numbers_in(s: str) -> list[str]:
    return [m.replace(",", ".") for m in _NUM.findall(s or "")]


def number_in_text(n: str, text_squashed: str) -> bool:
    cands = {n, n.replace(".", ",")}
    if "." in n:
        cands.add(n.rstrip("0").rstrip("."))
    return any(re.search(rf"(?<![\d.,]){re.escape(c)}(?![\d])", text_squashed) for c in cands if c)


def _num(s: str):
    m = _NUM.search(str(s or ""))
    return float(m.group(0).replace(",", ".")) if m else None


def _fix_step(m: dict) -> dict:
    """A laboratory step with a named analyte is a lab test, not a biopsy or self-measurement."""
    m = dict(m)
    if m.get("tier") == "laboratory" and m.get("analyte") and m.get("method") in (
            "biopsy", "self_measurement", "patient_report", "other"):
        m["method"] = "lab_test"
    return m


# ── one record ────────────────────────────────────────────────────────────────────────────

def _slug(s: str) -> str:
    return re.sub(r"[^a-z0-9]+", "_", (s or "").lower()).strip("_")[:48] or "adr"


def build_record(drug: str, stem: str, d: dict, ident: dict, text_sq: str, meta: dict,
                 *, model_label: str) -> dict:
    """The layer-1 ADR record from one detail answer, checked against the paper."""
    flags: list[str] = []
    snippet = (d.get("evidence_snippet") or ident.get("snippet") or "").strip()
    sn_ok = snippet_found(snippet, text_sq)
    if not sn_ok and ident.get("snippet") and snippet_found(ident["snippet"], text_sq):
        snippet, sn_ok = ident["snippet"].strip(), True
        flags.append("detail snippet not in text; identify snippet used")
    if not sn_ok:
        flags.append("snippet not found in the paper text")
    lo, hi = _num(d.get("incidence_percent_low")), _num(d.get("incidence_percent_high"))
    if lo is not None and hi is None:
        hi = lo
    ne, nx = _num(d.get("n_events")), _num(d.get("n_exposed"))
    nums_ok = True
    for field in ("incidence_text", "n_events", "n_exposed", "comparator_incidence",
                  "population_n"):
        for n in numbers_in(str(d.get(field) or "")):
            if not number_in_text(n, text_sq):
                nums_ok = False
                flags.append(f"{field}: number {n} not in the paper text")
    for e in d.get("effect_measures") or []:
        for n in numbers_in(str(e.get("value") or "")) + numbers_in(str(e.get("ci95") or "")):
            if not number_in_text(n, text_sq):
                nums_ok = False
                flags.append(f"effect measure: number {n} not in the paper text")
                break
    if lo is not None and not (0 <= lo <= 100 and 0 <= (hi if hi is not None else lo) <= 100):
        flags.append("incidence outside 0-100 %")
        nums_ok = False
    if ne is not None and nx is not None and ne > nx:
        flags.append("events exceed exposed")
        nums_ok = False
    if lo == 0 and hi == 0 and any(float(n) > 0 for n in numbers_in(d.get("incidence_text") or "")):
        lo = hi = None                       # a zero read off a multi-grade text: not a fraction
        flags.append("incidence fraction dropped: text gives non-zero values, fields gave 0")
    seriousness = [x for x in (d.get("seriousness") or []) if x != "unknown"]
    ctx = " ".join([snippet, d.get("description") or "", d.get("term_verbatim") or ""]).lower()
    for sv, rx in (("death", r"\bdeath|\bdied|\bfatal"), ("life_threatening", r"life[- ]threat|\bfatal"),
                   ("hospitalisation", r"hospital")):
        if sv in seriousness and not re.search(rx, ctx):
            seriousness.remove(sv)
            flags.append(f"seriousness '{sv}' dropped: the cited text does not say it")
    status = "rejected" if not sn_ok else ("provisional" if nums_ok else "route_to_review")
    term = (d.get("term") or ident.get("term") or "").strip()
    grade = int(d.get("severity_grade") or 0)
    onset = None
    if d.get("onset_text") or d.get("onset_low"):
        onset = {"text": d.get("onset_text") or "", "low": _num(d.get("onset_low")),
                 "high": _num(d.get("onset_high")) or _num(d.get("onset_low")),
                 "unit": d.get("onset_unit") or "", "relative_to": "start_of_treatment"}
    organ = d.get("organ_class") or ident.get("organ_class") or "other"
    return {
        "adr_id": f"{_slug(drug)}/{_slug(term)}/{organ}",
        "stem": stem, "drug": drug, "co_drugs": [],
        "term_verbatim": d.get("term_verbatim") or "", "term": term, "organ_class": organ,
        "adr_type": d.get("adr_type") or "unknown", "mechanism": d.get("mechanism") or "unknown",
        "description": (d.get("description") or "").strip(),
        "evidence_snippet": snippet, "snippet_verified": sn_ok,
        "seriousness": seriousness,
        "severity_grade": grade or None,
        "reversible": d.get("reversible") or "unknown",
        "incidence": {
            "text": d.get("incidence_text") or "",
            "fraction": ([round(lo / 100, 6), round(hi / 100, 6)] if lo is not None else None),
            "n_events": ne, "n_exposed": nx,
            "denominator": d.get("denominator") or "unknown",
            "comparator": d.get("comparator_incidence") or "",
        },
        "effect_measures": [e for e in d.get("effect_measures") or [] if e.get("value")],
        "dose_response": d.get("dose_response") or "",
        "exposure_markers": [e for e in d.get("exposure_markers") or [] if e.get("value")],
        "toxicology": [t for t in d.get("toxicology") or [] if t.get("value")],
        "onset": onset,
        "population": {"description": d.get("population") or "", "n": _num(d.get("population_n"))},
        "risk_modifiers": [m for m in d.get("risk_modifiers") or [] if m.get("factor") or m.get("gene")],
        "management": d.get("management") or "",
        "monitoring": [_fix_step(m) for m in d.get("monitoring") or []
                       if m.get("target") or m.get("analyte")],
        "evidence_kind": d.get("evidence_kind") or "other",
        "causality": d.get("causality") or "",
        "extraction": {"version": VERSION, "model": model_label, "source": meta.get("source"),
                       "snippet_verified": sn_ok, "numbers_verified": nums_ok,
                       "at": datetime.now(timezone.utc).isoformat(timespec="seconds")},
        "status": status, "flags": flags,
    }


# ── calls with a cache ────────────────────────────────────────────────────────────────────

def _load(p: Path) -> dict:
    try:
        return yaml.safe_load(p.read_text(encoding="utf-8")) or {} if p.is_file() else {}
    except Exception:
        return {}


def _dump(p: Path, data: dict) -> None:
    p.write_text(yaml.safe_dump(data, sort_keys=True, allow_unicode=True, width=120),
                 encoding="utf-8")


def _call(backend, label: str, key: str, user: str, schema: dict, raw_cache: dict, *,
          force: bool, save) -> dict | None:
    h = hashlib.sha1((SYSTEM_PROMPT + user + label).encode("utf-8")).hexdigest()[:16]
    prev = raw_cache.get(key) or {}
    if not force and prev.get("hash") == h and isinstance(prev.get("answer"), dict):
        return prev["answer"]
    out, tok = None, {}
    for attempt in (1, 2):          # an unparsable answer (cut off, empty) is usually not repeated
        try:
            out, _raw, tok = naive.call_model(backend, SYSTEM_PROMPT, user, schema)
        except Exception as e:
            _log(f"{key}: call by {label} failed ({type(e).__name__}: {e})")
            return None
        if out:
            break
        _log(f"{key}: call by {label} returned no parsable JSON (attempt {attempt})")
    if not out:
        return None
    raw_cache[key] = {"hash": h, "model": label, "answer": out, "tokens": tok,
                      "at": datetime.now(timezone.utc).isoformat(timespec="seconds")}
    save()
    return out


def read_paper(drug: str, stem: str, drug_dir: Path, manifest: dict, *, backend, label: str,
               raw_cache: dict, force: bool, save, max_chars: int, max_adrs: int) -> dict:
    """{record key: record} for one paper (empty when it reports no adverse reaction)."""
    text, meta = naive.build_input(drug_dir, stem, max_chars=max_chars)
    if not text.strip():
        return {}
    text_sq = squash(text)
    block = paper_block(drug, manifest, text)
    ident = _call(backend, label, f"{stem}::identify", block + IDENTIFY_TASK, IDENTIFY_SCHEMA,
                  raw_cache, force=force, save=save)
    if ident is None:
        return {}
    seen: dict[str, dict] = {}
    for r in ident.get("reactions") or []:
        t = (r.get("term") or "").strip()
        if t and _slug(t) not in seen:
            seen[_slug(t)] = r
    items = list(seen.values())
    if len(items) > max_adrs:
        _log(f"{drug}/{stem}: {len(items)} reactions identified — reading the first {max_adrs}")
        items = items[:max_adrs]
    _log(f"{drug}/{stem}: {len(items)} reaction(s) identified"
         + (f": {', '.join(r['term'] for r in items)}" if items else ""))
    out: dict = {}
    for r in items:
        det = _call(backend, label, f"{stem}::detail::{_slug(r['term'])}",
                    block + detail_task(r["term"], r.get("snippet") or ""), DETAIL_SCHEMA,
                    raw_cache, force=force, save=save)
        if det is None:
            continue
        rec = build_record(drug, stem, det, r, text_sq, meta, model_label=label)
        n = 1 + sum(1 for k in out if k.startswith(f"{stem}::{_slug(rec['term'])}::"))
        out[f"{stem}::{_slug(rec['term'])}::{n}"] = rec
    return out


def paper_stems(drug_dir: Path) -> list[str]:
    ext = drug_dir / "extracted"
    stems = set()
    try:
        names = [p.name for p in ext.iterdir()]
    except OSError:
        names = []
    for n in names:
        for suf in ("_extracted.txt", "_extracted.tei.xml"):
            if n.endswith(suf):
                s = n[:-len(suf)]
                if s and not s.startswith("_") and not s.endswith("_supplement"):
                    stems.add(s)
    return sorted(stems)


def extract_drug(drug: str, *, backend_name: str, model: str, ollama_url: str | None = None,
                 only_stems: list[str] | None = None, max_papers: int | None = None,
                 force: bool = False, max_chars: int = DEFAULT_MAX_CHARS,
                 max_adrs: int = DEFAULT_MAX_ADRS, out_papers: Path | None = None) -> dict:
    d = paths.find_drug_dir(re.sub(r"[^a-z0-9]+", "_", drug.lower()).strip("_"))
    if d is None:
        return {}
    model = model or DEFAULT_MODELS.get(backend_name)
    pdir = out_papers or (d / "papers")
    manifest = _load(d / "manifest.yaml")
    stems = only_stems or paper_stems(d)
    if max_papers:
        stems = stems[:max_papers]
    label = f"{backend_name}:{model}"
    raw_cache = _load(pdir / RAW_FILE)
    backend = make_backend(backend_name, model, ollama_url)
    save = lambda: _dump(pdir / RAW_FILE, raw_cache)            # noqa: E731
    cur = _load(pdir / OUT_FILE)
    new: dict = {}
    read: set[str] = set()
    _log(f"{drug}: {len(stems)} paper(s) with {label}")
    t0 = time.monotonic()
    for stem in stems:
        recs = read_paper(drug, stem, d, manifest, backend=backend, label=label,
                          raw_cache=raw_cache, force=force, save=save, max_chars=max_chars,
                          max_adrs=max_adrs)
        read.add(stem)
        for k, r in recs.items():
            _log(f"{drug}/{k}: {r['organ_class']} / {r['adr_type']} — {r['status']}"
                 + (f" [{'; '.join(r['flags'])}]" if r["flags"] else "")
                 + (f" — incidence {r['incidence']['text']}" if r["incidence"]["text"] else ""))
        new.update(recs)
    cur = {k: v for k, v in cur.items() if str(k).split("::")[0] not in read}
    cur.update(new)
    _dump(pdir / OUT_FILE, cur)
    ok = sum(1 for r in new.values() if r["status"] == "provisional")
    _log(f"{drug}: {len(new)} ADR record(s) from {len(read)} paper(s) — {ok} provisional, "
         f"{sum(1 for r in new.values() if r['status'] == 'route_to_review')} to review, "
         f"{sum(1 for r in new.values() if r['status'] == 'rejected')} rejected "
         f"({time.monotonic() - t0:.0f}s)")
    return new


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    g = ap.add_mutually_exclusive_group(required=True)
    g.add_argument("--drug", action="append")
    g.add_argument("--source", help="a panel or dg- group (e.g. do1)")
    ap.add_argument("--paper", action="append", help="only this paper stem (repeatable)")
    ap.add_argument("--max-papers", type=int, default=None)
    ap.add_argument("--max-adrs", type=int, default=DEFAULT_MAX_ADRS,
                    help="reactions read per paper (one detail call each)")
    ap.add_argument("--backend", default=DEFAULT_BACKEND)
    ap.add_argument("--model", default=None)
    ap.add_argument("--ollama-url", default=None)
    ap.add_argument("--max-chars", type=int, default=DEFAULT_MAX_CHARS)
    ap.add_argument("--force", action="store_true", help="ignore cached answers")
    a = ap.parse_args(argv)
    import os
    os.environ.setdefault("PK_OLLAMA_NUM_CTX", naive.DEFAULT_NUM_CTX)
    os.environ.setdefault("PK_OLLAMA_TIMEOUT", naive.DEFAULT_TIMEOUT_S)
    dirs = ([paths.find_drug_dir(re.sub(r"[^a-z0-9]+", "_", x.lower()).strip("_")) for x in a.drug]
            if a.drug else paths.resolve_source_dirs(a.source))
    n = 0
    for d in [x for x in dirs if x is not None]:
        n += len(extract_drug(paths.entity_name(d), backend_name=a.backend, model=a.model,
                              ollama_url=a.ollama_url, only_stems=a.paper,
                              max_papers=a.max_papers, force=a.force, max_chars=a.max_chars,
                              max_adrs=a.max_adrs))
    print(f"[adr] {n} record(s) written", flush=True)
    return 0


if __name__ == "__main__":
    sys.exit(main())
