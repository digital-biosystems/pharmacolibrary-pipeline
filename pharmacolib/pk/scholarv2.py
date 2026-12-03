#!/usr/bin/env python3
"""
pk/scholarv2.py — variant of the scholar_agent PK-parameter extraction task (v2).

This module holds an ALTERNATIVE implementation of step 4 (population-PK parameter
extraction) of the scholar pipeline in pk.scholar_agent. It is a drop-in replacement
for scholar_agent.extract_pk_params(): same signature and same return contract, so it
can be swapped in at scholar_agent_extract step 4 / the benchmark once built.

The variant runs a 6-stage pipeline per drug:

  1. screen()             — pick papers worth extracting from  [IMPLEMENTED]
  2. locate()             — find where the popPK parameters live in each paper
  3. transcribe()         — pull the raw values out of those locations
  4. interpret()          — turn raw values into structured popPK records
  5. validate()           — sanity-check units / ranges / completeness
  6. second_cross_check() — independent re-check of the validated records

Usage (once fully implemented):
  from pharmacolib.pk.scholarv2 import extract_pk_params_variant
  records = extract_pk_params_variant("tolvaptan")
"""
from __future__ import annotations

from pharmacolib.llm_defaults import deployment_setting, local_ollama_host, ollama_host

from pharmacolib.llm_defaults import DEFAULT_BACKEND
import contextlib
import csv
import difflib
import functools
import math
import json as _json
import os
import re
import unicodedata
from datetime import datetime, timezone
from pathlib import Path
from xml.etree import ElementTree as ET

import yaml
from pharmacolib import drug_classes as _drug_classes

from pharmacolib import paths
from pharmacolib.pk.agent import (
    DEFAULT_MODELS, GROBID_DEFAULT_URL, make_backend, papers_dir, slugify,
)
from pharmacolib.pk import (compound_rows, doses, fm_scheme, implicit_units,
                                     metabolite_topology, molar_mass, retention, row_roles,
                                     substance_matrix, toxin_rules)
from pharmacolib.pk.extract_full import gather_text
from pharmacolib.pk.refine import group_papers, metadata_abstract
from pharmacolib.config_loader import modality, prompt

_TEI_NS = {"tei": "http://www.tei-c.org/ns/1.0"}
_XMLID = "{http://www.w3.org/XML/1998/namespace}id"


def _ts() -> str:
    """Local timestamp prefix for log lines, e.g. '[2026-07-15 13:26:07]'."""
    return datetime.now().strftime("[%Y-%m-%d %H:%M:%S]")


def _log(*args, **kwargs):
    """print() with a leading local-datetime stamp, so scholarv2 stage logs are timestamped."""
    print(_ts(), *args, **kwargs)


SCREEN_FILE = "_screenv2.yaml"
LOCATE_FILE = "_locatev2.yaml"
_SECTIONS_BUDGET = 16000   # chars of GROBID sections shown to the screen LLM
_MIN_TEI_SECTIONS = 800    # below this, TEI parse is too thin → use full text instead
_SI_BUDGET = 6000          # chars of supplementary-material text shown to the screen


# ── 1. screen ─────────────────────────────────────────────────────────────────

# The screen prompt: determine WHICH compounds are modelled and HOW they relate.
_SCREEN_PROMPT = """\
You are screening a pharmacokinetic paper to determine WHICH compounds are
modelled and HOW they relate. A study may dose one compound and measure another
(a metabolite), or model several linked compounds together.

The drug this screen is FOR: {target_drug}

TEXT (title, abstract, methods, table and figure captions):
{grobid_sections}

Write your answer as flat YAML using EXACTLY the keys below. One key per line,
in this order. Do not nest, do not indent, do not add commentary before or after.
If a value is unknown, write: unknown

is_poppk:            # yes or no - is a population or compartmental PK model present?
paper_class:         # one of: drug_pk | metabolite_pk | biomarker_turnover | exposure_response | other
                     #   drug_pk: the modelled concentrations are {target_drug}'s — INCLUDING an
                     #     integrated or sequential PK/PD paper whose focus is the effect but
                     #     which estimates {target_drug}'s own kinetic parameters (ka, tlag, CL,
                     #     V, an elimination rate constant or half-life from a fitted model)
                     #   metabolite_pk: a metabolite of {target_drug} is what is modelled
                     #   biomarker_turnover: the kinetic model describes an ENDOGENOUS substance
                     #     (uric acid, glucose, cholesterol, INR, platelets, a hormone …) — its
                     #     production, volume and clearance — and {target_drug} only perturbs
                     #     it (Rmax, Imax, IC50 on production or loss). Those V and CL are the
                     #     biomarker's, NOT the drug's pharmacokinetics.
                     #   exposure_response: NO kinetic parameter of any compound is estimated;
                     #     the effect is related directly to dose or to observed concentrations
models_target_drug:  # yes or no - is {target_drug} (under ANY name: synonym, brand, code or
                     #   abbreviation such as BCNU, ACNU, MTX, 5-FU) the dose_compound or the
                     #   primary_analyte? 'no' when it is only a co-medication or comparator.
final_table_hint:    # if is_poppk=yes, the table that reports the FINAL fitted PK parameter
                     #   estimates (e.g. "Table 2" or its caption's first few words), else unknown
software:            # NONMEM, Monolix, nlmixr, etc., or unknown
has_control_stream:  # yes or no - is NONMEM/model code in the supplement?
dose_compound:       # the compound the subject actually receives
primary_analyte:     # the compound whose concentrations the model chiefly describes
                     # NOTE: dose_compound and primary_analyte MAY DIFFER
population:          # short label for the study population the FINAL parameters describe,
                     #   e.g. "healthy adults", "preterm newborns", "paediatric oncology patients"
age_class:           # one of: neonate | infant | child | adolescent | adult | elderly | mixed | unknown
n_subjects:          # number of subjects in the analysis (a plain integer), or unknown
condition:           # health/disease state, e.g. healthy | patent ductus arteriosus | renal impairment
species:             # the species the data were measured in: human | rat | mouse | dog | cat |
                     #   horse | cattle | sheep | goat | pig | rabbit | monkey | bird | fish |
                     #   other animal (name it) | in vitro | unknown

# List each compound on its own line under 'compounds', one per line, as:
#   - name | role | dosed | measured | has_parameters
# where role = parent | metabolite | co-administered | analyte-only | endogenous_biomarker
#       (endogenous_biomarker = a substance the body makes, whose kinetics the model
#        describes; it is never 'dosed')
#       dosed = yes/no (subject receives it)
#       measured = yes/no (its concentrations are modelled)
#       has_parameters = yes/no (paper gives it V/CL or a compartment)
compounds:
  -

# List each parent->metabolite (or interconversion) link on its own line under
# 'links', one per line, as:
#   - from | to | relation | link_parameter
# where relation = metabolism | hydrolysis | interconversion
#       link_parameter = Kfm | Fm | formation clearance | none
# If there are no links, write 'links: none' on a single line.
links:
  -

RULES:
- dose_compound and primary_analyte may be different. Allopurinol dosed,
  oxypurinol measured is a valid, common case. Do NOT collapse them to one name.
- A model of an endogenous substance's turnover under the drug (uric acid under
  allopurinol, INR under warfarin) is paper_class=biomarker_turnover with the substance
  listed as role=endogenous_biomarker; is_poppk may still be yes for that model, but the
  drug's own V/CL are then NOT reported.
- is_poppk and paper_class must agree: a fitted kinetic model (is_poppk=yes) is never
  paper_class=exposure_response. A PK/PD paper that fits {target_drug}'s kinetics and then
  links them to an effect is drug_pk.
- population describes the group the FINAL model parameters characterise (the whole
  analysis dataset), not a covariate subgroup. Prefer the paper's own wording.
- species is REQUIRED whenever the paper states it (veterinary and preclinical studies are
  common: "in cats", "Sprague-Dawley rats", "Thoroughbred horses"). Write human only when
  the subjects are people; do not assume it.
- List EVERY compound, including inactive metabolites, with its role.
- A compound measured but with has_parameters=no is mentioned but not modelled;
  still list it.
- Use the pipe character '|' to separate fields on the list lines.
- Output ONLY the YAML. No prose, no code fences."""
_SCREEN_PROMPT = prompt("pk", "screen_prompt", _SCREEN_PROMPT)

# One-shot worked example (allopurinol dosed, oxypurinol measured) shown to anchor
# the exact output format the screen must produce.
_SCREEN_EXAMPLE = """\
is_poppk: yes
models_target_drug: yes
final_table_hint: Table 2
software: NONMEM
has_control_stream: yes
dose_compound: allopurinol
primary_analyte: oxypurinol
population: adults with gout
age_class: adult
n_subjects: 24
condition: gout
species: human
compounds:
  - allopurinol | parent | yes | no | no
  - oxypurinol | metabolite | no | yes | yes
links:
  - allopurinol | oxypurinol | metabolism | Kfm"""

_SCREEN_SYSTEM = (
    "You are a meticulous pharmacokinetics screening assistant. The paper may be in a "
    "language other than English (German, French, Japanese, etc.) — read it in that "
    "language; do not treat non-English text as unreadable or irrelevant. "
    "Output ONLY flat YAML — no prose, no code fences.\n\n"
    "Worked example of a correctly formatted answer (for a different paper):\n\n"
    + _SCREEN_EXAMPLE
)
_SCREEN_SYSTEM = prompt("pk", "screen_system", _SCREEN_SYSTEM)


def _tei_sections(tei_xml: str) -> str:
    """Pull title + abstract + methods sections + figure/table captions out of a
    GROBID TEI document, labelled. Returns '' if nothing usable is found."""
    try:
        root = ET.fromstring(tei_xml)
    except ET.ParseError:
        return ""

    def _txt(el) -> str:
        return " ".join("".join(el.itertext()).split()) if el is not None else ""

    blocks: list[str] = []

    title = root.find(".//tei:sourceDesc//tei:analytic/tei:title", _TEI_NS)
    if title is None:
        title = root.find(".//tei:titleStmt/tei:title", _TEI_NS)
    if _txt(title):
        blocks.append("TITLE: " + _txt(title))

    abstract = root.find(".//tei:profileDesc/tei:abstract", _TEI_NS)
    if _txt(abstract):
        blocks.append("ABSTRACT: " + _txt(abstract))

    # Methods / materials / model sections (by <head> text).
    method_kw = ("method", "material", "model", "pharmacokinetic analysis",
                 "population", "data analysis")
    for div in root.findall(".//tei:text/tei:body/tei:div", _TEI_NS):
        head = div.find("tei:head", _TEI_NS)
        htxt = _txt(head).lower()
        if htxt and any(k in htxt for k in method_kw):
            body = _txt(div)
            if body:
                blocks.append("METHODS (" + _txt(head) + "): " + body)

    # Figure and table captions.
    caps: list[str] = []
    for fig in root.findall(".//tei:figure", _TEI_NS):
        kind = "TABLE" if (fig.get("type") == "table") else "FIGURE"
        cap = _txt(fig.find("tei:head", _TEI_NS)) or _txt(fig.find("tei:figDesc", _TEI_NS))
        if cap:
            caps.append(f"{kind}: {cap}")
    if caps:
        blocks.append("CAPTIONS:\n" + "\n".join(caps))

    return "\n\n".join(blocks).strip()


def _main_sections(drug_dir: Path, paper, pdf_backend: str, grobid_url: str) -> str:
    """Main-text sections: TEI-derived title/abstract/methods/captions when a GROBID TEI
    is cached, else the plain extracted full text. Capped to _SECTIONS_BUDGET chars."""
    for d in (drug_dir / "extracted", drug_dir / "papers"):
        tei = d / f"{paper.stem}_extracted.tei.xml"
        if tei.is_file():
            sections = _tei_sections(tei.read_text(encoding="utf-8", errors="replace"))
            if len(sections) >= _MIN_TEI_SECTIONS:
                return sections[:_SECTIONS_BUDGET]
            break   # TEI present but too thin → fall through to full text
    # Fallback: whatever full text we can get (also pre-warms the extracted cache).
    text, _ = gather_text(drug_dir, paper.stem, paper.path, pdf_backend, grobid_url)
    return (text or "").strip()[:_SECTIONS_BUDGET]


def _docx_text(path: Path) -> str:
    """Extract plain text from a .docx without python-docx (unzip word/document.xml)."""
    import re
    import zipfile
    try:
        with zipfile.ZipFile(path) as z:
            xml = z.read("word/document.xml").decode("utf-8", "replace")
    except Exception:
        return ""
    xml = re.sub(r"</w:p>", "\n", xml)          # paragraph breaks → newlines
    return re.sub(r"\s+\n", "\n", re.sub(r"<[^>]+>", " ", xml)).strip()


def _supplement_text(drug_dir: Path, stem: str, grobid_url: str) -> str:
    """Text of a paper's supplementary material (control streams, SI tables live here).
    Reuses a cached extracted/{stem}_supplement.txt; otherwise extracts from the raw
    files in papers/{stem}_supplement/ (.pdf/.docx/.txt) and caches the result."""
    for d in (drug_dir / "extracted", drug_dir / "papers"):
        p = d / f"{stem}_supplement.txt"
        if p.is_file():
            t = p.read_text(encoding="utf-8", errors="replace").strip()
            if t:
                return t

    # Both supplement shapes, for the same reason extract/supplement.py reads both: Europe PMC
    # unpacks into papers/<stem>_supplement/, while a hand-imported paper leaves loose
    # papers/<stem>_supplementary_N.pdf files. Reading only the directory meant a paywalled
    # paper's supplement — the ONLY route to its SI, since a non-OA paper has no PMCID and
    # Europe PMC serves nothing for it — never reached the screen.
    supdir = drug_dir / "papers" / f"{stem}_supplement"
    sources = sorted(supdir.iterdir()) if supdir.is_dir() else []
    sources += sorted((drug_dir / "papers").glob(f"{stem}_supplementary_*"))
    if not sources:
        return ""
    parts: list[str] = []
    for f in sources:
        if not f.is_file():
            continue
        ext = f.suffix.lower()
        try:
            if ext == ".txt":
                parts.append(f.read_text(encoding="utf-8", errors="replace"))
            elif ext == ".pdf":
                from pharmacolib.extract.pdf import read_pdf_text
                parts.append(read_pdf_text(str(f), "pdfplumber", grobid_url))
            elif ext == ".docx":
                parts.append(_docx_text(f))
        except Exception as e:
            _log(f"[scholarv2 screen] supplement {f.name}: {e}", flush=True)
    text = "\n\n".join(p for p in parts if p and p.strip()).strip()
    if text:                                       # cache for reuse
        try:
            (drug_dir / "extracted").mkdir(parents=True, exist_ok=True)
            (drug_dir / "extracted" / f"{stem}_supplement.txt").write_text(
                text, encoding="utf-8")
        except Exception:
            pass
    return text


def _grobid_sections(drug_dir: Path, paper, pdf_backend: str, grobid_url: str) -> str:
    """Assemble the text the screen sees: main-text sections (TEI/full text) plus the
    supplementary material (where NONMEM control streams / SI tables live)."""
    blocks: list[str] = []
    main = _main_sections(drug_dir, paper, pdf_backend, grobid_url)
    if main:
        blocks.append(main)
    si = _supplement_text(drug_dir, paper.stem, grobid_url)
    if si:
        blocks.append("=== SUPPLEMENTARY MATERIAL ===\n" + si[:_SI_BUDGET])
    return "\n\n".join(blocks).strip()


def _parse_pipe(line: str) -> list[str]:
    return [p.strip() for p in str(line).split("|")]


# Formation parameters of a parent → metabolite edge: formation clearance, formation rate
# constant, fraction metabolised.
_FORMATION_PIDS = ("Q370", "Q305", "Q45")
_NO_LINK_END = {"", "none", "n/a", "na", "null", "nil", "unknown", "-", "—", "–"}


def _real_links(links) -> list[dict]:
    """The screen's links that name both ends. A screen with no transfer to report may still
    answer a placeholder row — 'none | none | none | none' (Brown_1998: ibuprofen with an
    acetaminophen comparator arm) or empty ends (Carceles_1995_3: amoxicillin with clavulanic
    acid). Kept, it sends a one-compartment model down the general-linear branch with an
    unlinked edge (Q100), and C8 rejects the record."""
    return [l for l in links or [] if isinstance(l, dict)
            and str(l.get("from") or "").strip().lower() not in _NO_LINK_END
            and str(l.get("to") or "").strip().lower() not in _NO_LINK_END]


def _yn(v) -> str:
    """Normalise a YAML-parsed yes/no (bool or str) to 'yes'/'no'/'unknown'."""
    if isinstance(v, bool):
        return "yes" if v else "no"
    s = str(v).strip().lower()
    if s in ("yes", "true"):
        return "yes"
    if s in ("no", "false"):
        return "no"
    return "unknown"


_PAPER_CLASSES = ("drug_pk", "metabolite_pk", "biomarker_turnover", "exposure_response", "other")


def _paper_class(v) -> str:
    x = str(v or "").strip().lower().replace("-", "_").replace(" ", "_")
    return x if x in _PAPER_CLASSES else "unknown"


def _parse_screen_response(text: str) -> dict:
    """Parse the flat-YAML screen answer into a structured dict.
    Compounds/links pipe-lines are split into fields. Returns {} on total failure."""
    raw = (text or "").strip()
    if raw.startswith("```"):
        raw = raw.strip("`")
        raw = raw.split("\n", 1)[1] if "\n" in raw else raw   # drop a leading 'yaml' fence tag
    try:
        data = yaml.safe_load(raw) or {}
    except yaml.YAMLError:
        return {"_raw": raw}
    if not isinstance(data, dict):
        return {"_raw": raw}

    compounds = []
    for c in (data.get("compounds") or []):
        if not c:
            continue
        f = _parse_pipe(c)
        compounds.append({
            "name": f[0] if len(f) > 0 else "",
            "role": f[1] if len(f) > 1 else "",
            "dosed": _yn(f[2]) if len(f) > 2 else "unknown",
            "measured": _yn(f[3]) if len(f) > 3 else "unknown",
            "has_parameters": _yn(f[4]) if len(f) > 4 else "unknown",
        })

    links_val = data.get("links")
    links = []
    if isinstance(links_val, list):
        for l in links_val:
            if not l or str(l).strip().lower() == "none":
                continue
            f = _parse_pipe(l)
            links.append({
                "from": f[0] if len(f) > 0 else "",
                "to": f[1] if len(f) > 1 else "",
                "relation": f[2] if len(f) > 2 else "",
                "link_parameter": f[3] if len(f) > 3 else "",
            })
    links = _real_links(links)

    return _guard_screen({
        "is_poppk": _yn(data.get("is_poppk")),
        # the model's own verdict on drug identity — rescues a paper whose compound names are
        # an abbreviation the manifest does not list ('ACNU' for nimustine); absent ('unknown')
        # in a screen cache written before the key existed
        "models_target_drug": _yn(data.get("models_target_drug")),
        # what the kinetic model is OF — absent ('unknown') in a screen cache written before
        # the key existed; see pk.analyte for what a biomarker_turnover class switches off
        "paper_class": _paper_class(data.get("paper_class")),
        "final_table_hint": str(data.get("final_table_hint", "unknown")).strip(),
        "software": str(data.get("software", "unknown")).strip(),
        "has_control_stream": _yn(data.get("has_control_stream")),
        "dose_compound": str(data.get("dose_compound", "unknown")).strip(),
        "primary_analyte": str(data.get("primary_analyte", "unknown")).strip(),
        "population": str(data.get("population", "unknown")).strip(),
        "age_class": str(data.get("age_class", "unknown")).strip().lower(),
        "n_subjects": data.get("n_subjects", "unknown"),
        "condition": str(data.get("condition", "unknown")).strip(),
        # Species and route are 'unknown' for a drug run — the drug screen prompt does not ask
        # for them, because human and oral/IV are the overwhelming default. They are parsed
        # here so a toxin screen prompt (prompts.yaml: pk.toxin.screen_prompt) can ask for them
        # without a code change: toxicokinetic data is rat/mouse/dog before it is human, and
        # inhalation/dermal/gavage before it is oral, and a TK parameter is uninterpretable
        # without both.
        "species": str(data.get("species", "unknown")).strip().lower(),
        "route": str(data.get("route", "unknown")).strip().lower(),
        "compounds": compounds,
        "links": links,
    })


def _guard_screen(parsed: dict) -> dict:
    """Prompt or template text, or a non-integer subject count, never reaches a stored field
    (pk.leak_guard, release item 5a): such a field is 'unknown'."""
    from pharmacolib.pk import leak_guard
    out, bad = leak_guard.sanitize_screen(parsed)
    if bad:
        print(f"[screen] rejected leaked/invalid field(s): {', '.join(bad)}")
    return out


def _sfx(fname: str, suffix: str) -> str:
    """Append a cache suffix before the .yaml extension (secondary cross-check pass writes
    to separate files so it never clobbers the primary caches). '' → unchanged."""
    return fname if not suffix else f"{fname[:-5]}{suffix}.yaml"


def _prune_off_target(pdir: Path, stems: set[str]) -> None:
    """Delete *stems* (screened as off-target — a DIFFERENT drug) from the downstream
    modelling caches (locate/transcribe/interpret/validate). Interpret/validate only ever
    add or update the stems they process, so a stem that was modelled by an EARLIER run and
    is now dropped at screen would otherwise linger as stale junk (and be scored by
    eval_truth). Primary caches only — never touched during the suffixed cross-check pass."""
    if not stems:
        return
    for fname in (LOCATE_FILE, TRANSCRIBE_FILE, INTERPRET_FILE, VALIDATE_FILE):
        p = pdir / fname
        if not p.is_file():
            continue
        try:
            d = yaml.safe_load(p.read_text(encoding="utf-8")) or {}
        except yaml.YAMLError:
            continue
        drop = stems & set(d)
        if drop:
            for s in drop:
                del d[s]
            p.write_text(yaml.safe_dump(d, allow_unicode=True, sort_keys=True,
                                        default_flow_style=False), encoding="utf-8")
            _log(f"[scholarv2 screen] pruned {len(drop)} off-target stem(s) from {fname}: "
                 f"{', '.join(sorted(drop))}", flush=True)


def display_name(drug: str) -> str:
    """The substance's real name for use IN A PROMPT, not its slug.

    The relevance call was being handed the directory slug, so the model was asked about
    "1267_tetrachlorodibenzo_p_dioxin" rather than "1,2,6,7-Tetrachlorodibenzo-p-dioxin" —
    visible in its own reasons, which quoted the slug back. A mangled name makes the identity
    judgement harder exactly where it matters most.
    """
    try:
        d = paths.find_drug_dir_fuzzy(drug) or paths.find_drug_dir(slugify(drug))
        nm = (paths.load_manifest(d) or {}).get("generic_name")
        if nm:
            return str(nm).strip()
    except Exception:
        pass
    return str(drug).replace("_", " ")


# Substring matching needs a name long enough not to hit by accident ('AX', 'Amox'); a short
# name is still a name — 'BCNU' IS carmustine, 'MTX' IS methotrexate — so it matches as a whole
# token instead of being thrown away. 695 manifests carry such an abbreviation; dropping them
# made the screen call every carmustine paper that says "BCNU" a different drug.
_SUBSTRING_MIN_CHARS = 5


def _drug_name_set(drug_dir: Path, drug: str, *, include_short: bool = False) -> set[str]:
    """Normalised drug names (generic + synonyms + brands + CLI string + slug) for
    scoping a screened paper to THIS drug. Names shorter than _SUBSTRING_MIN_CHARS are
    dropped — the callers substring-match — unless *include_short*, for a caller that
    matches them as whole tokens (see _screen_on_target)."""
    names = {_norm(drug), _norm(slugify(drug).replace("_", " "))}
    # Normalising load: a T3DB toxin manifest has common_name, not generic_name, so reading
    # the file raw returned no names at all for a toxin — and every identity check that
    # depends on this set silently passed.
    m = paths.load_manifest(drug_dir)
    if m:
        names.add(_norm(m.get("generic_name")))
        for key in ("synonyms", "brands"):
            for v in (m.get(key) or []):
                names.add(_norm(v))
    floor = 3 if include_short else _SUBSTRING_MIN_CHARS
    return {n for n in names if n and len(n) >= floor}


def _name_tokens(text: str) -> set[str]:
    """Whole tokens of a compound string, for exact matching of short names: 'BCNU (carmustine)'
    → {'bcnu', 'carmustine'}; a hyphenated abbreviation ('3TC', 'L-T3') keeps its pieces."""
    return {t for t in re.split(r"[^a-z0-9]+", _norm(text)) if t}


def _screen_on_target(rec: dict, names: set[str]) -> bool:
    """True if a screened paper actually models THIS drug: its dose_compound,
    primary_analyte, or any listed compound name matches the drug name set
    (bidirectional substring on normalised strings for names of >= _SUBSTRING_MIN_CHARS,
    whole-token equality for shorter ones). Papers whose compound info is entirely unknown
    are kept (conservative); papers that name only OTHER drugs are dropped (e.g. an
    amikacin/vancomycin/gentamicin review screened for amoxicillin)."""
    if not names:
        return True
    fields = [rec.get("dose_compound"), rec.get("primary_analyte")]
    # A listed compound is evidence only when the paper DOSES, MEASURES or PARAMETERISES it.
    # A mention is not: every BEAM-regimen melphalan or etoposide paper lists carmustine as
    # co-medication, and Goddard_1985 (mitozolomide) lists 'BCNU | analyte-only | no | no | no'
    # — matching on those made them carmustine popPK papers.
    fields += [c.get("name") for c in (rec.get("compounds") or []) if isinstance(c, dict)
               and str(c.get("role") or "").strip().lower() != "co-administered"
               and "yes" in (c.get("dosed"), c.get("measured"), c.get("has_parameters"))]
    cands = [_norm(f) for f in fields]
    cands = [c for c in cands if c and c not in ("unknown", "none", "")]
    if not cands:
        return True                                   # no compound info parsed — don't over-filter
    long_names = {n for n in names if len(n) >= _SUBSTRING_MIN_CHARS}
    short_tokens = {n for n in names if len(n) < _SUBSTRING_MIN_CHARS}
    for c in cands:
        for n in long_names:
            if n in c or c in n:
                return True
        if short_tokens and (short_tokens & _name_tokens(c)):
            return True
    # No name matched — the paper may call the drug by a CODE the manifest lacks (nimustine has
    # no 'ACNU' synonym anywhere). The screen was told which drug it is for and answered; trust
    # a 'yes' as the rescue only when the dosed/measured compound IS such a code — a short
    # token with a capital or digit ('ACNU', 'T-DM1', 'PEG40'). A plain name that failed to
    # match ('methotrexate' for carmustine) is a different drug whatever the model says
    # (Blasco_2010 answered yes).
    if rec.get("models_target_drug") != "yes":
        return False
    codes = [f for f in (rec.get("dose_compound"), rec.get("primary_analyte")) if _looks_like_code(f)]
    if not codes:
        return False
    # The model can be wrong about what a code stands for: it called BCNU nimustine (BCNU is
    # carmustine; ACNU is nimustine). A code that some OTHER manifest lists as its synonym is
    # that drug's, and the rescue does not apply — the KB knows better than the answer.
    own = {_norm(n) for n in names}
    for c in codes:
        owners = _code_owner(c)
        if owners and _norm(c) not in own and not any(_norm(o) in own or o in own for o in owners):
            return False
    return True


def _pop_pk_exclusion_reason(screen_record: dict) -> str | None:
    """Explicit non-drug-PK classes can stop before locate/transcribe; never infer from absent CL/V."""
    paper_class = str((screen_record or {}).get("paper_class") or "").strip().lower()
    if paper_class == BIOMARKER_PAPER_CLASS:
        return ("biomarker_turnover — the model describes an endogenous analyte's kinetics, "
                "not the drug's; see the PD record")
    if paper_class == "exposure_response" and not _models_own_kinetics(screen_record):
        return ("exposure_response — no fitted compartmental PK model; do not send to "
                "popPK locate/transcribe")
    return None


def _models_own_kinetics(screen_record: dict) -> bool:
    """The screen's own evidence that the dosed or analysed compound's kinetics are modelled:
    it is listed as measured with V/CL or a compartment. exposure_response ('no kinetic model')
    then contradicts the answer it sits in — Brown_1998 (ibuprofen antipyresis PK/PD, Table III
    ka/tlag/β per dose group) came back is_poppk=yes, ibuprofen measured with parameters, and
    paper_class=exposure_response, and was excluded from popPK on that class alone."""
    r = screen_record or {}
    targets = {_norm(r.get(k)) for k in ("dose_compound", "primary_analyte")} - {"", "unknown"}
    return any(isinstance(c, dict) and _norm(c.get("name")) in targets
               and c.get("measured") == "yes" and c.get("has_parameters") == "yes"
               for c in (r.get("compounds") or []))


_NLME_SOFTWARE_RE = re.compile(r"nonmem|monolix|nlmixr|pumas|phoenix|winnonmix|nlme|adapt|"
                               r"pmetrics|saemix|psn|mrgsolve|stan\b", re.I)


def _contradicted_rejection(screen_record: dict) -> bool:
    """A popPK rejection that the same answer argues against, or that says nothing at all.

    Sinnappah_2020 (metformin, NONMEM, 'Table 2' final parameters) came back has_parameters=no
    / is_poppk=no while classed drug_pk with population-modelling software, in one run of five,
    and its 16 parameters were never read. Brown_1998 (ibuprofen) came back is_poppk=no with
    every other field 'unknown' and no compound — a failed reading, not a verdict. Either earns
    one more reading."""
    r = screen_record or {}
    if r.get("is_poppk") == "yes":
        return False
    unknown = lambda k: str(r.get(k) or "unknown").strip().lower() in ("unknown", "none", "")
    if all(unknown(k) for k in ("paper_class", "dose_compound", "primary_analyte")) \
            and not r.get("compounds"):
        return True
    return (str(r.get("paper_class") or "").strip().lower() == "drug_pk"
            and bool(_NLME_SOFTWARE_RE.search(str(r.get("software") or ""))))


def _fill_screen_compounds(screen_record: dict, drug: str) -> dict:
    """Backfill an 'unknown' dose_compound / primary_analyte from the answer's own compound list.

    gpt-oss-120b answers dose=unknown, analyte=unknown while listing 'amoxicillin | parent |
    dosed yes | measured yes | parameters yes' (Dubbelboer_2025, Keij_2023, Nikolaidis_2026,
    Sinnappah_2020, Jung_2024 …). The record's measured_compound then became 'unknown' and every
    parameter, tagged with the drug, was scored as another compound's. The listed parent that
    is dosed (resp. measured with parameters) fills the field; a popPK answer that names no
    compound at all is about the drug it was asked about."""
    r = screen_record
    if not isinstance(r, dict) or r.get("is_poppk") != "yes":
        return r
    unknown = lambda v: str(v or "unknown").strip().lower() in ("unknown", "none", "")
    comps = [c for c in (r.get("compounds") or []) if isinstance(c, dict) and not unknown(c.get("name"))]
    parents = [c for c in comps if str(c.get("role") or "").strip().lower() in ("parent", "")]
    def pick(pred):
        hits = [c["name"] for c in parents if pred(c)]
        return hits[0] if len(hits) == 1 else None
    filled = []
    if unknown(r.get("dose_compound")):
        v = pick(lambda c: c.get("dosed") == "yes") or (None if comps else drug)
        if v:
            r["dose_compound"] = v
            filled.append("dose_compound")
    if unknown(r.get("primary_analyte")):
        v = (pick(lambda c: c.get("measured") == "yes" and c.get("has_parameters") == "yes")
             or (None if comps else drug))
        if v:
            r["primary_analyte"] = v
            filled.append("primary_analyte")
    if filled:
        r["compounds_filled"] = filled
    return r


_SECOND_READING = ("\n\nSECOND READING: an earlier answer for this paper said it has no popPK "
                   "model, yet classed it drug_pk with population-modelling software. Re-check "
                   "whether the paper reports the fitted parameter values of its model.")


_CODE_OWNER_INDEX: dict | None = None


def _code_owner(code: str) -> set[str]:
    """The KB drugs whose manifest lists *code* as a short synonym/brand ('BCNU' → {carmustine}).
    Built once from every manifest; only names under _SUBSTRING_MIN_CHARS + 2 chars are indexed,
    which is the abbreviation range the rescue below is about."""
    global _CODE_OWNER_INDEX
    if _CODE_OWNER_INDEX is None:
        idx: dict = {}
        for d in paths.iter_drug_dirs():
            m = paths.load_manifest(d) or {}
            for key in ("synonyms", "brands"):
                for v in (m.get(key) or []):
                    n = _norm(v)
                    if n and len(n) <= _SUBSTRING_MIN_CHARS + 2:
                        idx.setdefault(n, set()).add(d.name[len("drug_"):])
        _CODE_OWNER_INDEX = idx
    return _CODE_OWNER_INDEX.get(_norm(code), set())


def _looks_like_code(name) -> bool:
    """'ACNU', 'T-DM1', 'PEG40', 'DP' — a short token with an upper-case letter or a digit,
    as opposed to a spelled-out compound name."""
    t = str(name or "").strip()
    return 1 < len(t) <= 8 and " " not in t and any(ch.isupper() or ch.isdigit() for ch in t)


def screen(drug: str, *,
           backend: str = DEFAULT_BACKEND,
           model: str | None = None,
           ollama_url: str = ollama_host(),
           grobid_url: str = GROBID_DEFAULT_URL,
           pdf_backend: str = "grobid",
           force: bool = False,
           only_stems: set[str] | None = None,
           cache_suffix: str = "",
           **_) -> set[str]:
    """Screen each downloaded paper to determine which compounds are modelled and how
    they relate (dose vs. analyte, parent/metabolite links, popPK model present).

    One LLM call per paper on its GROBID sections (title/abstract/methods/captions).
    The parsed result per stem is cached to papers/_screenv2.yaml; cached entries are
    reused unless *force*. Returns the set of paper stems where a population/compartmental
    PK model is present (is_poppk = yes) — the papers worth carrying into locate().
    """
    drug_dir = paths.find_drug_dir(slugify(drug))
    pdir = papers_dir(drug)
    cache_path = pdir / _sfx(SCREEN_FILE, cache_suffix)
    results: dict = {}
    if cache_path.is_file():
        try:
            results = yaml.safe_load(cache_path.read_text(encoding="utf-8")) or {}
        except yaml.YAMLError:
            results = {}

    def _persist() -> None:
        pdir.mkdir(parents=True, exist_ok=True)
        cache_path.write_text(
            yaml.safe_dump(results, allow_unicode=True, sort_keys=True,
                           default_flow_style=False), encoding="utf-8")

    backend_obj = None
    # include_metadata_only: a paper with no PDF still has a title+abstract in its metadata,
    # and judging relevance is exactly what an abstract is for. Without this the majority of
    # a drug's retrieved papers were never scored at all — not judged irrelevant, never seen —
    # which also made the abstract-only transcribe path unreachable, since a paper must clear
    # relevance to get there.
    for paper in group_papers(pdir, include_metadata_only=True):
        if only_stems is not None and paper.stem not in only_stems:
            continue
        recheck = False
        if paper.stem in results and not force:
            cached = results[paper.stem]
            if not isinstance(cached, dict):
                continue
            # A cached verdict is reused — only upgraded where a newer rule needs no new
            # reading of the paper, or one targeted reading: a rejection that contradicts
            # itself or came back empty gets the second reading once
            # (second_reading_checked), and an 'unknown' dose/analyte is backfilled from the
            # answer's own compound list. Everything else costs nothing on a rerun.
            # A verdict read from the abstract while the paper had no PDF is stale once the
            # PDF is on disk (refresh, fallback download): the full text is screened instead.
            if (cached.get("text_source") == ABSTRACT_ONLY and not paper.is_metadata
                    and cached.get("is_poppk") != "yes"):
                _log(f"[scholarv2 screen] {paper.stem}: abstract-only verdict "
                     f"(is_poppk={cached.get('is_poppk')}) — PDF now on disk, re-screening",
                     flush=True)
            elif not (_contradicted_rejection(cached) and not cached.get("second_reading_checked")):
                filled = _fill_screen_compounds(dict(cached), display_name(drug).lower())
                if filled != cached:
                    results[paper.stem] = filled
                    _persist()
                continue
            else:
                recheck = True
        if paper.is_metadata:
            sections, abstract_only = metadata_abstract(pdir, paper.stem), True
        else:
            sections = _grobid_sections(drug_dir, paper, pdf_backend, grobid_url)
            abstract_only = False
            if not sections:                       # a PDF that yielded no usable text
                sections = metadata_abstract(pdir, paper.stem)
                abstract_only = bool(sections)
        if not sections:
            results[paper.stem] = {"is_poppk": "unknown",
                                   "reason": "no extractable full text and no abstract",
                                   "screened_at": datetime.now(timezone.utc).isoformat()}
            _persist()
            continue
        if backend_obj is None:
            backend_obj = make_backend(backend, model or DEFAULT_MODELS[backend], ollama_url)
        # a toxin is asked about by its name, not its directory slug
        # ('1267_tetrachlorodibenzo_p_dioxin' → '1,2,6,7-Tetrachlorodibenzo-p-dioxin')
        user = _SCREEN_PROMPT.format(
            grobid_sections=sections,
            target_drug=_drug_classes.target_label(drug, display_name(drug) if paths.toxin_mode() else drug))

        def _ask(prompt: str) -> dict:
            # Schema first (screen_schema): the compounds/links pipe lines are assembled from
            # named fields, so a model that names its fields cannot shift them by one slot.
            from pharmacolib.pk import screen_schema as _schema
            resp = _schema.ask(backend_obj, _SCREEN_SYSTEM, prompt, _schema.PopPKScreen,
                               label=f"pk/{paper.stem}", log=_log)
            if resp is None:
                resp = backend_obj.complete(_SCREEN_SYSTEM, prompt)
            return _parse_screen_response(resp)
        try:
            parsed = results[paper.stem] if recheck else _ask(user)
            if _contradicted_rejection(parsed):
                # The request differs from the first, so a caching service (e-INFRA CZ) cannot
                # hand back the same answer.
                again = _ask(user + _SECOND_READING)
                _log(f"[scholarv2 screen] {paper.stem}: second reading of a contradicted "
                     f"rejection → is_poppk={again.get('is_poppk')}", flush=True)
                if again.get("is_poppk") == "yes":
                    again["second_reading"] = (f"first reading is_poppk={parsed.get('is_poppk')} "
                                               f"contradicted its class/software or was empty")
                    parsed = again
                parsed["second_reading_checked"] = True
            parsed = _fill_screen_compounds(parsed, display_name(drug).lower())
            if recheck and parsed.get("is_poppk") != "yes":
                results[paper.stem] = parsed       # verdict stands; never re-read again
                _persist()
                continue
        except Exception as e:
            _log(f"[scholarv2 screen] WARNING: {paper.stem}: {e}", flush=True)
            continue
        parsed["screened_at"] = datetime.now(timezone.utc).isoformat()
        if abstract_only:
            # judged from the abstract alone — downstream must be able to tell this apart
            # from a verdict reached on full text
            parsed["text_source"] = ABSTRACT_ONLY
        results[paper.stem] = parsed
        _persist()
        _log(f"[scholarv2 screen] {paper.stem}: is_poppk={parsed.get('is_poppk')} "
              f"dose={parsed.get('dose_compound')} analyte={parsed.get('primary_analyte')}",
              flush=True)

    names = _drug_name_set(drug_dir, drug, include_short=True)
    keep, off_target = set(), []
    off_target_cleared = False
    for stem, r in results.items():
        # honour only_stems for the RETURN too (not just the processing loop above) — otherwise a
        # --paper / single-stem run would still hand every cached popPK paper to locate/transcribe.
        if only_stems is not None and stem not in only_stems:
            continue
        if not (isinstance(r, dict) and r.get("is_poppk") == "yes"):
            continue
        # A biomarker-turnover paper has a kinetic model — of the biomarker. Its V/CL would
        # be minted as the drug's (allopurinol Aksenov_2018: V_UA, CL_I as PK_1C). It belongs
        # to the PD pipeline (indirect response) and is kept out of locate/transcribe here.
        exclusion_reason = _pop_pk_exclusion_reason(r)
        if exclusion_reason:
            if not r.get("excluded_reason"):
                r["excluded_reason"] = exclusion_reason
                _persist()
            _log(f"[scholarv2 screen] {stem}: excluded from popPK — {r['excluded_reason']}")
            continue
        if r.pop("excluded_reason", None):             # cleared by a newer rule — see above
            off_target_cleared = True
        if _screen_on_target(r, names):
            keep.add(stem)
            # a paper rescued by a newer rule (short synonyms, models_target_drug) must lose the
            # stale verdict, or every later scan still reports it as dropped
            if r.get("off_target"):
                r.pop("off_target", None)
                r.pop("off_target_reason", None)
                off_target_cleared = True
        else:
            off_target.append(stem)
            if not r.get("off_target"):               # annotate + persist once for transparency
                r["off_target"] = "yes"
                r["off_target_reason"] = (
                    f"models other drug(s) (dose={r.get('dose_compound')}, "
                    f"analyte={r.get('primary_analyte')}) — not {drug}")
    if off_target_cleared and not off_target:
        _persist()
    if off_target:
        _persist()
        _log(f"[scholarv2 screen] {drug}: dropped {len(off_target)} off-target paper(s) "
             f"(different drug): {', '.join(sorted(off_target))}", flush=True)
        if not cache_suffix:                          # primary pass: purge stale downstream junk
            _prune_off_target(pdir, set(off_target))
    _log(f"[scholarv2 screen] {drug}: "
         f"{len(keep)}/{len(results)} paper(s) with a popPK model for this drug", flush=True)
    return keep


# ── 2. locate ─────────────────────────────────────────────────────────────────
#
# Given a paper's GROBID TEI and the screen() compound map, return POINTERS (element
# ids / supplement filenames) to the regions that hold the final model's parameters,
# covariate equations, bioavailability, random effects and validation targets — never
# the values themselves. Deterministic rules do the work (Steps A/B/D/E/F); the LLM is
# used only to break a near-tie between finalist tables (Step C), on captions+headers.
# Low confidence / a tie sets ambiguous=true and refuses to guess a table.

# Parameter-bearing signals. STRONG terms qualify a table as a parameter-table candidate
# (Step A); the bare single-letter symbols are only weak corroboration, never sufficient
# alone (they false-match demographics headers).
_STRONG_PARAM_KW = (
    "clearance", "volume of distribution", "volume", "theta", "θ", "omega", "ω",
    "estimate", "parameter", "%rse", "%sem", "%cv", "iiv", "iov", "intercompartmental",
    "absorption rate", "distribution volume", "pharmacokinetic parameter",
    "population pk", "poppk", "vd/f", "cl/f", "ka",
)
_UNCERTAINTY_KW = ("%rse", "%sem", "%cv", "rse", "sem", "confidence interval",
                   " ci ", "(ci", "95%")

# A transcribe record's label may carry the source COLUMN header after ' — ' (transcribe.py
# appends "{row} — {col_header}" for multi-column estimate tables, e.g. "ka (h−1) — 95%CI").
# When a row is split into Estimate / RSE / 95%CI columns, only the ESTIMATE column is the
# point value; the others are dispersion/interval and must NOT be read as the parameter value.
def _is_interval_col(col: str) -> bool:
    """A dispersion/interval COLUMN qualifier that holds bounds, not a point value: 95%CI,
    confidence interval, range, SD, IQR, percentile, min/max, lower/upper."""
    return bool(re.search(r"(95\s*%?\s*ci|\bci\b|confidence|\brange\b|\bsd\b|\biqr\b|"
                          r"percentile|\bmin\b|\bmax\b|lower|upper|\b5th\b|\b95th\b|"
                          r"std\.?\s*dev)", col, re.IGNORECASE))
_FINAL_KW = ("final model", "final population", "final pk", "final parameter", "final ")
_INTERMEDIATE_KW = ("base model", "structural model", "univariate", "step 1", "step 2",
                    "run 1", "run 2", "base pk", "intermediate")
_COVARIATE_EQ_RE = re.compile(
    r"\(wt/|\bwt\s*/|\^|\*\*|=\s*θ|=\s*\d|1\s*\+|cl\s*=|v\s*=|/70|/kg", re.IGNORECASE)
_BIOAVAIL_RE = re.compile(r"bioavailab|relative f\b|\bf\s*=|\(dose/|absolute f\b", re.IGNORECASE)

# A bioavailability row label, tolerant of a trailing unit/qualifier in parens or after a comma
# ('F', 'F (%)', 'F, %', 'F (oral)', 'Fab', 'Frel', 'relative F', 'oral bioavailability'). Applied
# to the label with any '(...)' / ', ...' tail stripped, so the exact-set membership miss on
# 'F (%)' (which left bioavailability as a generic parameter) no longer happens.
_BIOAVAIL_LABEL_RE = re.compile(
    r"^(f|fab|frel|f\s*rel|bioavailab\w*|(?:absolute|oral|systemic|relative)\s+"
    r"(?:oral\s+)?(?:bioavailab\w*|availability|f)|systemic\s+availability)$", re.IGNORECASE)

# A captured "unit" that is really a dispersion/stat COLUMN header leaked onto a value row
# (e.g. an 'RSE %' column read as the F row's unit) — not a physical unit. Dropped so it never
# stands in for the real (fraction/%) unit or drives a bogus value_si.
_META_UNIT_RE = re.compile(
    r"relative\s+standard\s+error|\brse\b|std\.?\s*err|\bsem\b|\bse\b|%?\s*cv\b|"
    r"confidence\s*interval|\bci\b|\biqr\b|\brange\b", re.IGNORECASE)


def _strip_bioavail_tail(label: str) -> str:
    """Label minus a trailing '(...)'/', ...' unit-or-qualifier tail, for the bioavailability test."""
    return re.sub(r"\s*[\(,].*$", "", str(label or "")).strip()


def _clean_unit(unit: str) -> str:
    """Blank a unit string that is actually a leaked dispersion/stat column header (RSE/SE/CV/CI).

    A unit cell that is really the whole ROW LABEL ('CL/F, liters/h', 'V/F, liters' — what the
    LLM transcriber wrote for de_2014) is reduced to the unit it carries: the label's own
    extractor already knows every shape a printed unit takes, so reuse it rather than let the
    normaliser fail on 'cl/f' and C5 reject the record."""
    u = str(unit or "")
    if _META_UNIT_RE.search(u):
        return ""
    if u and not _looks_like_unit(_prenormalize_unit(u)):
        inner = _unit_from_label(u)
        if inner:
            return inner
    return unit
_RANDEFF_RE = re.compile(r"%cv|ω²|omega²|\biiv\b|\biov\b|inter-?individual|interindividual",
                         re.IGNORECASE)
_NONMEM_SIG = ("$PROBLEM", "$THETA", "$OMEGA", "$SIGMA", "$SUBROUTINE", "$EST",
               "$DATA", "$PK", "$ERROR", "$PRED", "$MODEL")

# Demographics / baseline-characteristics tables masquerade as parameter tables (they carry
# 'creatinine clearance', 'weight', 'age') but hold NO model estimates. They must never be
# selected as the final-model parameter source (Change 3a).
_DEMOG_KW = ("characteristic", "demographic", "baseline", "gender", "ethnicity",
             "race", "inclusion", "patient population", "study population",
             "median (range)", "mean (range)")
_PARAM_ESTIMATE_KW = ("estimate", "%rse", "%sem", "%cv", " rse", " sem", "theta", "θ",
                      "final model", "population pk", "poppk", "typical value",
                      "population mean", "interindividual", "inter-individual")
# demographic VARIABLE names — a characteristics table lists these as first-column row labels,
# not in its caption/header (Van_2013 Table 1: caption is just 'Table 1 .').
_DEMOG_ROW_KW = ("age", "weight", "gender", "sex", "race", "ethnicity", "albumin",
                 "creatinine", "bilirubin", "height", "bmi", "nyha", "child-pugh",
                 "hematocrit", "cirrhosis", "severity", "caucasian", "hyponatremia")


def _is_demographics(tbl: dict) -> bool:
    """A table that reads as demographics/characteristics AND carries no parameter-estimate
    signal — exclude it as a final-model source (Change 3a). The demographic signal often
    lives ONLY in the first-column row labels (Age/Weight/Gender/Race/NYHA/…), so scan the
    cells too, not just caption/header; the parameter-estimate guard keeps a real parameter
    table (whose cells carry %SEM / 'Final estimate' / covariate rows) from being vetoed."""
    cap = tbl["caption"].lower()
    blob = f"{tbl['caption']} {' '.join(tbl['header'])} {tbl['note']} {tbl.get('cells','')}".lower()
    row_hits = sum(1 for k in _DEMOG_ROW_KW if _has_word(blob, (k,)))
    demog = (_has_word(cap, _DEMOG_KW)
             or _has_word(blob, ("age", "body weight", "gestational", "creatinine", "gender"))
             or row_hits >= 3)
    return demog and not _has_kw(blob, _PARAM_ESTIMATE_KW)


# A prose sentence that cites another study — its numbers describe a DIFFERENT paper and must
# never be salvaged as this paper's parameters (Change 3c/3d). Reference markers, "et al.",
# comparative phrasing, and parenthetical years all flag a citation.
_CITATION_RE = re.compile(
    r"\bet al\b|previously (?:reported|described|shown|published)|has been reported|"
    r"have been reported|reported (?:by|previously|earlier|in)|earlier stud|other stud|"
    r"in (?:adults|children|healthy volunteers|the literature)|\bref(?:\.|erence)?\s*\d|"
    r"\[\d+\]|\(\d{4}\)|\bcf\.\b", re.IGNORECASE)


def _is_citation_sentence(s: str) -> bool:
    return bool(_CITATION_RE.search(s or ""))


# Section classification from the TEI <head>. Parameter values may be salvaged only from the
# Results / final-model sections; the Introduction/Background cite other studies.
_RESULTS_HEADS = ("result", "final model", "population pharmacokinetic",
                  "pharmacokinetic analysis", "parameter estimate", "model development",
                  "pk analysis", "modeling result", "modelling result")
_INTRO_HEADS = ("introduction", "background", "literature")


def _section_kind(head_lower: str) -> str:
    h = head_lower or ""
    if any(k in h for k in _INTRO_HEADS):
        return "introduction"
    if any(k in h for k in _RESULTS_HEADS):
        return "results"
    if "discussion" in h or "conclusion" in h:
        return "discussion"
    if any(k in h for k in ("method", "material")):
        return "methods"
    return "other"


def _body_sections(root) -> list[tuple[str, str]]:
    """Body divs as (head_lower, paragraph_text) pairs, for section-scoped prose salvage."""
    out = []
    for div in root.findall(".//tei:text/tei:body/tei:div", _TEI_NS):
        head = div.find("tei:head", _TEI_NS)
        htxt = (_cell_text(head) if head is not None else "").lower()
        txt = " ".join(_cell_text(p) for p in div.findall(".//tei:p", _TEI_NS))
        if txt:
            out.append((htxt, txt))
    return out


def _cell_text(el) -> str:
    return " ".join("".join(el.itertext()).split())


def _tables(root) -> list[dict]:
    """Every TEI table as {id, caption, note, header, cells, n_rows}. caption = head+figDesc."""
    out = []
    for fig in root.findall(".//tei:figure", _TEI_NS):
        if fig.get("type") != "table":
            continue
        head = _cell_text(fig.find("tei:head", _TEI_NS)) if fig.find("tei:head", _TEI_NS) is not None else ""
        figd = fig.find("tei:figDesc", _TEI_NS)
        figd = _cell_text(figd) if figd is not None else ""
        note = fig.find("tei:note", _TEI_NS)
        note = _cell_text(note) if note is not None else ""
        table = fig.find("tei:table", _TEI_NS)
        rows = table.findall("tei:row", _TEI_NS) if table is not None else []
        header = [_cell_text(c) for c in rows[0].findall("tei:cell", _TEI_NS)] if rows else []
        cells = " ".join(_cell_text(c) for r in rows for c in r.findall("tei:cell", _TEI_NS))
        out.append({
            "id": fig.get(_XMLID) or f"tab_{len(out)}",
            "caption": (head + " " + figd).strip(),
            "note": note,
            "header": header,
            "cells": cells,
            "n_rows": len(rows),
        })
    return out


def _figures(root) -> list[dict]:
    """Non-table figures as {id, caption}."""
    out = []
    for fig in root.findall(".//tei:figure", _TEI_NS):
        if fig.get("type") == "table":
            continue
        head = fig.find("tei:head", _TEI_NS)
        figd = fig.find("tei:figDesc", _TEI_NS)
        cap = " ".join(x for x in (_cell_text(head) if head is not None else "",
                                   _cell_text(figd) if figd is not None else "") if x).strip()
        out.append({"id": fig.get(_XMLID) or f"fig_{len(out)}", "caption": cap})
    return out


def _table_ref_context(root) -> dict:
    """Map table id -> concatenated text of body paragraphs that <ref> it (for Step B)."""
    ctx: dict[str, list[str]] = {}
    for p in root.findall(".//tei:body//tei:p", _TEI_NS):
        ptext = _cell_text(p)
        for ref in p.findall(".//tei:ref", _TEI_NS):
            tgt = (ref.get("target") or "").lstrip("#")
            if tgt:
                ctx.setdefault(tgt, []).append(ptext)
    return {k: " ".join(v) for k, v in ctx.items()}


def _body_text(root) -> str:
    return " ".join(_cell_text(p) for p in root.findall(".//tei:body//tei:p", _TEI_NS))


def _has_kw(text: str, kws) -> bool:
    t = (text or "").lower()
    return any(k in t for k in kws)


def _has_word(text: str, words) -> bool:
    """Word-bounded keyword test — avoids 'race' matching 'racemate', 'cl' matching 'included'."""
    t = (text or "").lower()
    return any(re.search(rf"(?<![a-z]){re.escape(w)}(?![a-z])", t) for w in words)


def _is_param_candidate(tbl: dict) -> bool:
    blob = f"{tbl['caption']} {' '.join(tbl['header'])} {tbl['cells']} {tbl['note']}"
    return _has_kw(blob, _STRONG_PARAM_KW)


def _score_final(tbl: dict, ref_text: str, max_rows: int) -> tuple[int, list[str]]:
    """Step B — score a candidate as the FINAL model table. Returns (score, reasons)."""
    score, why = 0, []
    cap = tbl["caption"].lower()
    blob = f"{tbl['caption']} {' '.join(tbl['header'])} {tbl['cells']} {tbl['note']}"
    if _has_kw(cap, _FINAL_KW):
        score += 3; why.append("caption says 'final'")
    if _has_kw(cap, _INTERMEDIATE_KW):
        score -= 2; why.append("caption says base/structural/step (intermediate)")
    if _has_kw(blob, _UNCERTAINTY_KW):
        score += 2; why.append("has uncertainty column (%RSE/%CV/CI)")
    if _has_kw(ref_text, ("final model", "parameter estimates", "shown in table")):
        score += 2; why.append("body text ties it to final model / parameter estimates")
    if _has_kw(blob, ("estimate", "θ", "theta", "typical value", "population mean",
                      "interindividual", "inter-individual")):
        score += 1; why.append("carries parameter-estimate signal")
    if _has_kw(cap, ("reported", "literature", "previously", "reference value",
                     "characteristics", "demographic")):
        score -= 3; why.append("caption reads as literature/demographics, not this model")
    if tbl["n_rows"] == max_rows and max_rows > 0:
        score += 1; why.append("most rows among candidates (final covariate model)")
    return score, why


# NONMEM control-record tags used to repair text extracted from lossy sources (PDF/DOCX):
# pdfplumber routinely emits '$ THETA', a stray '$' at a line break, or a lower-cased tag,
# none of which match the exact-'$TAG' signature scan or the block splitter below.
_NM_TAGS = ("PROBLEM", "INPUT", "DATA", "SUBROUTINES", "SUBROUTINE", "MODEL", "PK", "DES",
            "ERROR", "PRED", "THETA", "THETAI", "THETAR", "OMEGA", "SIGMA", "ESTIMATION",
            "ESTIMATE", "EST", "COVARIANCE", "TABLE", "ABBREVIATED", "MIX", "PRIOR",
            "SIMULATION", "MSFI", "CONTR", "OMIT", "SCATTER", "AES", "AESINITIAL")
_NM_TAG_REPAIR_RE = re.compile(r"\$\s*(" + "|".join(_NM_TAGS) + r")\b", re.IGNORECASE)


def _repair_nonmem_text(txt: str) -> str:
    """Repair NONMEM control-stream text recovered from a PDF/DOCX so the exact-'$TAG'
    signature scan (_NONMEM_SIG) and the '$([A-Z]+)' block splitter can see the records.
    Re-glues '$ THETA' / '$\\nTHETA', upper-cases the tag, and normalises the Unicode minus
    (U+2212, common in typeset supplements) to ASCII so THETA inits keep their sign. Only the
    control-record tags are glued, so a lone '$' in prose is left untouched. Idempotent on
    already-clean control files."""
    if not txt:
        return txt
    txt = txt.replace("−", "-")
    return _NM_TAG_REPAIR_RE.sub(lambda m: "$" + m.group(1).upper(), txt)


def _nonmem_file_text(path: Path, grobid_url: str) -> str:
    ext = path.suffix.lower()
    try:
        if ext in (".mod", ".ctl", ".lst", ".txt", ".nm"):
            return path.read_text(encoding="utf-8", errors="replace")
        if ext == ".pdf":
            from pharmacolib.extract.pdf import read_pdf_text
            # PDF text is lossy: repair mangled '$TAG' markers before the caller scans/parses it.
            return _repair_nonmem_text(read_pdf_text(str(path), "pdfplumber", grobid_url) or "")
        if ext == ".docx":
            return _repair_nonmem_text(_docx_text(path))
    except Exception:
        return ""
    return ""


def _find_control_stream(supplement_files: list, grobid_url: str) -> tuple[str | None, list[str]]:
    """Step F — locate the NONMEM final-run file among supplement files. Prefer .lst
    (final estimates+SE) over .ctl/.mod over other formats. Returns (filename, reasons)."""
    pref = {".lst": 0, ".res": 0, ".ctl": 1, ".mod": 1, ".nm": 1, ".txt": 2,
            ".pdf": 3, ".docx": 3}
    hits = []
    for f in supplement_files:
        p = Path(f)
        txt = _nonmem_file_text(p, grobid_url)
        found = [s for s in _NONMEM_SIG if s in txt]
        if len(found) >= 2:                       # ≥2 distinct control-record tags
            hits.append((pref.get(p.suffix.lower(), 5), p.name, found))
    if not hits:
        return None, []
    hits.sort(key=lambda h: h[0])
    _, name, found = hits[0]
    return name, [f"NONMEM control records {found[:4]} in {name}"]


def _validation_quantities(body: str) -> list[str]:
    """Step E — reported typical-value quantities usable as validation targets."""
    t = body.lower()
    q = []
    half = ("half-life" in t or "half life" in t or "t 1/2" in t or "t1/2" in t or "t½" in t)
    if half and ("alpha" in t or "α" in t or "distribution phase" in t):
        q.append("t_half_alpha")
    if half and ("beta" in t or "β" in t or "elimination phase" in t or "terminal" in t):
        q.append("t_half_beta")
    if half and not q:
        q.append("t_half")
    if "cmax" in t or "c max" in t or "peak concentration" in t:
        q.append("cmax")
    if "tmax" in t or "t max" in t or "time to peak" in t:
        q.append("tmax")
    if "auc" in t:
        q.append("auc")
    return q


def _table_text_pointer(body: str) -> dict | None:
    """Find a likely parameter-table mention in body prose when TEI table parsing fails.

    Returns {label, sentence} where label is normalized like 'table iii'.
    Prefers sentences that mention parameter-estimate style keywords.
    """
    if not body:
        return None
    sents = [s.strip() for s in re.split(r"(?<=[.])\s+", body) if s.strip()]
    # Phrase signals for a parameter table. Bare symbols (cl/kel/k21) are matched with word
    # boundaries — a plain substring test made 'in-CL-uded' fire and pointed a demographics
    # sentence at the wrong table (Change 3a/3c).
    _phrase = ("pharmacokinetic parameters", "parameter estimates", "final model",
               "mean pharmacokinetic", "population pharmacokinetic")
    _symbol_re = re.compile(r"\b(kel|k21|clearance|volume of distribution|cl/f|vd/f)\b",
                            re.IGNORECASE)

    def _has_param(s: str) -> bool:
        sl = s.lower()
        return any(k in sl for k in _phrase) or bool(_symbol_re.search(sl))

    def _is_demog(s: str) -> bool:
        sl = s.lower()
        return _has_word(sl, _DEMOG_KW) or "included in" in sl

    def _score_sentence(s: str) -> int:
        sl = s.lower()
        sc = 0
        if re.match(r"\s*table\s+([ivx]+|\d+)\b", s, re.IGNORECASE):
            sc += 3                                      # a caption ('Table III …'), not a cross-ref
        if "pharmacokinetic parameters" in sl:
            sc += 2
        if "final model" in sl:
            sc += 1
        if "bootstrap" in sl:
            sc -= 1                                      # prefer the primary final-model table
        return sc

    def _scan(cands, rank=False):
        seq = sorted(cands, key=_score_sentence, reverse=True) if rank else cands
        for s in seq:
            m = re.search(r"\btable\s+([ivx]+|\d+)\b", s, re.IGNORECASE)
            if m:
                return {"label": f"table {m.group(1).lower()}", "sentence": s[:500]}
        return None

    # 1) parameter-bearing, non-demographics sentences; rank so a table CAPTION ('Table III
    #    Mean Pharmacokinetic Parameters … Final Model') beats a mid-sentence cross-reference
    #    ('… bootstrap analysis (Table IV) agreed …'). Citation filtering is NOT applied here:
    #    this only *points* at a table (read deterministically by vision); it never salvages a
    #    value. The citation filter guards prose value-salvage in transcribe().
    strong = [s for s in sents if _has_param(s) and not _is_demog(s)]
    ptr = _scan(strong, rank=True)
    if ptr:
        return ptr
    # 2) never fall back onto a demographics sentence as the parameter pointer.
    return _scan([s for s in sents if not _is_demog(s)])


def locate_paper(stem: str, tei_root, screen_result: dict, supplement_files: list,
                 *, make_backend_fn=None, grobid_url: str = GROBID_DEFAULT_URL) -> dict:
    """Build the locate manifest for one paper (see module spec). Pointers only."""
    tables = _tables(tei_root)
    figures = _figures(tei_root)
    ref_ctx = _table_ref_context(tei_root)
    body = _body_text(tei_root)

    # Step A — parameter-bearing candidates (Change 3a: a demographics/characteristics table
    # with no parameter-estimate signal can never be the final-model source).
    candidates = [t for t in tables if _is_param_candidate(t) and not _is_demographics(t)]
    max_rows = max((t["n_rows"] for t in candidates), default=0)

    # Step B — score.
    scored = []
    for t in candidates:
        sc, why = _score_final(t, ref_ctx.get(t["id"], ""), max_rows)
        scored.append((sc, t, why))
    scored.sort(key=lambda x: x[0], reverse=True)

    manifest: dict = {
        "final_model_source": {"kind": None, "id": None, "confidence": "low", "reason": ""},
        "per_compound_sources": [],
        "covariate_equations": {"kind": "none", "ids": []},
        "bioavailability_source": {"kind": "none", "ids": []},
        "random_effects_source": {"kind": "none", "id": None},
        "validation_targets": {"ids": [], "quantities": _validation_quantities(body)},
        "control_stream": {"present": False, "final_run_file": None},
        "ambiguous": False,
    }

    # item #15: prefer the table scholarv2's own screen() already identified as carrying the
    # final PK parameters (when it supplied a hint) over an arbitrary low-confidence structural
    # pick — the screen reads the paper's own prose/captions ("Table 2") and may disambiguate
    # cases the TEI table-structure scoring alone cannot. Only overrides when the hinted table
    # is at least near-competitive on its own score (within 1), so a hint never promotes a
    # clearly-worse table (e.g. a demographics table someone mis-cited).
    hint = str(screen_result.get("final_table_hint") or "").strip().lower()
    hint_tbl = None
    if hint and hint != "unknown" and scored:
        for sc, t, why in scored:
            blob = f"{t.get('id','')} {t.get('caption','')}".lower()
            if hint in blob or (t.get("id") and str(t["id"]).lower() in hint):
                hint_tbl = (sc, t, why)
                break

    winner = None
    if scored:
        top_score, top_tbl, top_why = scored[0]
        second_score = scored[1][0] if len(scored) > 1 else None
        if hint_tbl is not None and hint_tbl[1] is not top_tbl and hint_tbl[0] >= top_score - 1:
            winner, conf = hint_tbl[1], "high"
            reason = (f"screen identified this table ({screen_result.get('final_table_hint')!r}); "
                     + ("; ".join(hint_tbl[2]) or "score-competitive with the top pick"))
        elif second_score is not None and top_score == second_score:
            # Step C — LLM tie-break on captions+headers only.
            winner, conf, reason = _llm_tiebreak(
                [s for s in scored if s[0] == top_score], make_backend_fn)
            if winner is None:
                manifest["ambiguous"] = True
                manifest["final_model_source"].update(
                    kind="table", id=None, confidence="low",
                    reason="two candidate tables tied; needs human review")
        else:
            winner = top_tbl
            margin = top_score - (second_score if second_score is not None else -99)
            conf = "high" if (margin >= 2 or len(scored) == 1) else "medium"
            reason = "; ".join(top_why) or "top-scored parameter table"
        if winner is not None and not manifest["ambiguous"]:
            manifest["final_model_source"].update(
                kind="table", id=winner["id"], confidence=conf, reason=reason)

    # Step F — control-stream override (source of truth if a NONMEM run is provided).
    if screen_result.get("has_control_stream") == "yes":
        cs_file, cs_why = _find_control_stream(supplement_files, grobid_url)
        if cs_file:
            manifest["control_stream"] = {"present": True, "final_run_file": cs_file}
            manifest["final_model_source"] = {
                "kind": "control_stream", "id": cs_file, "confidence": "high",
                "reason": "; ".join(cs_why)}
            manifest["ambiguous"] = False
            if winner is not None:               # demote the table to a cross-check target
                manifest["validation_targets"]["ids"].append(winner["id"])

    # Fallback pointer when no table candidate was detected by TEI parsing. The screen's
    # final-table hint is more specific than the first table reference in the prose.
    if manifest["final_model_source"]["kind"] is None:
        ptr = None
        if hint and hint != "unknown":
            ptr = {"label": str(screen_result["final_table_hint"]), "sentence": ""}
        else:
            ptr = _table_text_pointer(body)
        if ptr is not None:
            manifest["final_model_source"] = {
                "kind": "table_text_pointer",
                "id": ptr["label"],
                "confidence": "high" if hint else "low",
                "reason": (f"screen identified final parameter table {ptr['label']}"
                           if hint else f"no TEI parameter table; prose points to {ptr['label']}")
            }
            manifest["text_pointer"] = ptr

    # Step D — map tables/stream to compounds (bind by screen_result, never re-derive).
    final_id = manifest["final_model_source"]["id"]
    for c in (screen_result.get("compounds") or []):
        if str(c.get("has_parameters")).lower() != "yes":
            continue
        name = c.get("name", "")
        # a table whose caption/header names this compound wins; else the final source.
        tbl_id = next((t["id"] for _, t, _ in scored
                       if name and name.lower() in f"{t['caption']} {' '.join(t['header'])}".lower()),
                      final_id)
        manifest["per_compound_sources"].append(
            {"compound": name, "parameter_table": tbl_id})

    # Step E — auxiliary regions.
    if winner is not None:
        eq_src = f"{winner['note']} {winner['caption']}"
        if _COVARIATE_EQ_RE.search(eq_src):
            manifest["covariate_equations"] = {"kind": "table_footnote", "ids": [winner["id"]]}
        elif _COVARIATE_EQ_RE.search(ref_ctx.get(winner["id"], "")):
            manifest["covariate_equations"] = {"kind": "text", "ids": [winner["id"]]}
        # random effects: in the winner table, or a separate candidate table.
        wblob = f"{winner['caption']} {' '.join(winner['header'])} {winner['cells']} {winner['note']}"
        if _RANDEFF_RE.search(wblob):
            manifest["random_effects_source"] = {"kind": "same_table", "id": winner["id"]}
        else:
            sep = next((t["id"] for _, t, _ in scored
                        if t["id"] != winner["id"]
                        and _RANDEFF_RE.search(f"{t['caption']} {t['cells']} {t['note']}")), None)
            if sep:
                manifest["random_effects_source"] = {"kind": "separate_table", "id": sep}

    # bioavailability: figure captions then body text.
    ba_ids = [f["id"] for f in figures if _BIOAVAIL_RE.search(f["caption"])]
    if ba_ids:
        manifest["bioavailability_source"] = {"kind": "figure", "ids": ba_ids}
    elif _BIOAVAIL_RE.search(body):
        manifest["bioavailability_source"] = {"kind": "text", "ids": []}

    return manifest


def _llm_tiebreak(finalists: list, make_backend_fn) -> tuple[dict | None, str, str]:
    """Step C — ask the LLM which finalist table is the final model, from captions+headers
    ONLY. Returns (winning_table_or_None, confidence, reason)."""
    if make_backend_fn is None or len(finalists) < 2:
        return None, "low", "tie, no LLM available"
    lines = []
    for _, t, _ in finalists:
        lines.append(f"id: {t['id']}\ncaption: {t['caption']}\nheader: {t['header']}")
    prompt = ("Two or more tables could be the FINAL population-PK model parameter table. "
              "From the captions and header rows ONLY, reply with the single id of the FINAL "
              "model table and a short reason, as:\nid: <id>\nreason: <one line>\n\n"
              + "\n\n".join(lines))
    try:
        backend = make_backend_fn()
        resp = backend.complete("You pick the final population-PK parameter table. "
                                "Answer with 'id:' and 'reason:' only.", prompt)
    except Exception as e:
        return None, "low", f"tie, LLM error: {e}"
    m = re.search(r"id:\s*(\S+)", resp or "")
    chosen = m.group(1).strip() if m else None
    rm = re.search(r"reason:\s*(.+)", resp or "")
    reason = (rm.group(1).strip() if rm else "LLM tie-break")[:200]
    for _, t, _ in finalists:
        if chosen and (chosen == t["id"] or chosen.lstrip("#") == t["id"]):
            return t, "medium", reason
    return None, "low", "tie, LLM could not decide"


def _load_tei_root(drug_dir: Path, stem: str, *, grobid_url: str | None = None):
    """The paper's GROBID/JATS TEI root, or None.

    When the TEI is not on disk but the PDF is, and *grobid_url* is given, the text extraction
    is run first (it writes extracted/{stem}_extracted.tei.xml) and the load retried. The
    combination-product path reaches locate/transcribe without the extract step the main
    pipeline runs, so every one of its 1384 papers was read "no TEI" from prose — the TEI
    being written seconds later by the very fallback that had given up on it."""
    def _read():
        for d in (drug_dir / "extracted", drug_dir / "papers"):
            tei = d / f"{stem}_extracted.tei.xml"
            if tei.is_file():
                try:
                    return ET.fromstring(tei.read_text(encoding="utf-8", errors="replace"))
                except ET.ParseError:
                    return None
        return None

    root = _read()
    if root is not None or not grobid_url:
        return root
    pdf = drug_dir / "papers" / f"{stem}.pdf"
    if not pdf.is_file():
        return None
    try:
        from pharmacolib.pk.extract_full import gather_text
        gather_text(drug_dir, stem, pdf, "grobid", grobid_url)
    except Exception as e:                                        # noqa: BLE001
        _log(f"[scholarv2] {stem}: text extraction before TEI load failed "
             f"({type(e).__name__}: {e})", flush=True)
        return None
    return _read()


def locate(drug: str, screened: set[str], *,
           backend: str = DEFAULT_BACKEND,
           model: str | None = None,
           ollama_url: str = ollama_host(),
           grobid_url: str = GROBID_DEFAULT_URL,
           force: bool = False,
           **_) -> dict:
    """Locate the parameter-bearing regions for each screened paper. Returns
    {stem: manifest} and caches to papers/_locatev2.yaml. Reads each paper's GROBID TEI,
    its screen() result (papers/_screenv2.yaml) and its supplement files."""
    drug_dir = paths.find_drug_dir(slugify(drug))
    pdir = papers_dir(drug)

    screen_cache = {}
    sp = pdir / SCREEN_FILE
    if sp.is_file():
        screen_cache = yaml.safe_load(sp.read_text(encoding="utf-8")) or {}

    cache_path = pdir / LOCATE_FILE
    results: dict = {}
    if cache_path.is_file():
        try:
            results = yaml.safe_load(cache_path.read_text(encoding="utf-8")) or {}
        except yaml.YAMLError:
            results = {}

    def _persist():
        pdir.mkdir(parents=True, exist_ok=True)
        cache_path.write_text(yaml.safe_dump(results, allow_unicode=True, sort_keys=False,
                                             default_flow_style=False), encoding="utf-8")

    # lazy backend for Step C tie-breaks only
    def _mk():
        return make_backend(backend, model or DEFAULT_MODELS[backend], ollama_url)

    for stem in sorted(screened):
        if stem in results and not force:
            continue
        root = _load_tei_root(drug_dir, stem, grobid_url=grobid_url)
        if root is None:
            results[stem] = {"ambiguous": True, "final_model_source":
                             {"kind": None, "id": None, "confidence": "low",
                              "reason": "no GROBID TEI available"}}
            _persist()
            continue
        # Both supplement shapes, as in extract/supplement.py and _supplement_text: Europe PMC
        # unpacks into <stem>_supplement/, a hand-imported paper leaves loose
        # <stem>_supplementary_N.pdf. These feed _find_control_stream and the transcriber, so
        # with the directory-only glob a paywalled paper's supplement was invisible here too —
        # and a paywalled paper has no PMCID, so manual import is its only route.
        supdir = pdir / f"{stem}_supplement"
        sup_files = sorted(str(f) for f in supdir.iterdir() if f.is_file()) if supdir.is_dir() else []
        sup_files += sorted(str(f) for f in pdir.glob(f"{stem}_supplementary_*") if f.is_file())
        manifest = locate_paper(stem, root, screen_cache.get(stem, {}), sup_files,
                                make_backend_fn=_mk, grobid_url=grobid_url)
        results[stem] = manifest
        _persist()
        fm = manifest["final_model_source"]
        _log(f"[scholarv2 locate] {stem}: final={fm['kind']}:{fm['id']} "
              f"conf={fm['confidence']} ambiguous={manifest['ambiguous']}", flush=True)

    return {s: results[s] for s in screened if s in results}


# ── 3. transcribe ─────────────────────────────────────────────────────────────
#
# Copy the VERBATIM contents of each located region into flat typed records — one per
# reported value. No interpretation, no unit conversion, no rounding, no evaluating
# expressions, no canonicalising labels. Deterministic parsing of table geometry and
# NONMEM control records is primary (Steps 1/2/5); the LLM (Step 3) is a per-region,
# extraction-only fallback for spans geometry cannot resolve (footnotes, prose). Every
# record carries a `source` coordinate; unreadable cells go to extraction_notes.

TRANSCRIBE_FILE = "_transcribev2.yaml"

# A cell is an EXPRESSION (formula) when it mixes a variable/operator with the number.
_EXPR_RE = re.compile(r"(?=.*[A-Za-z])(?=.*[\^/*=]|.*Dose)", re.IGNORECASE)
_RANGE_RE = re.compile(r"^\(?\s*([+-]?\d[\d.]*)\s*[–\-]\s*([+-]?\d[\d.]*)\s*\)?$")
_PAREN_UNC_RE = re.compile(r"^([+-]?\d[\d.]*)\s*\(\s*([\d.]+)\s*\)$")
# '<number> (FIX)' / '(FIXED)' / a bare trailing 'fixed' — a value the authors held constant.
_FIXED_VAL_RE = re.compile(r"^([+-]?\d[\d.]*)\s*(?:\(\s*fix(?:ed)?\s*\)|fix(?:ed)?)$",
                           re.IGNORECASE)
_PM_UNC_RE = re.compile(r"^([+-]?\d[\d.]*)\s*±\s*([\d.]+)$")
# Accepts an optional EXPONENT: a NONMEM/nlmixr %RSE or OMEGA is routinely printed as
# '4.84e-5', and without the exponent branch _parse_numeric_cell returns None, the cell is
# logged as "unparsed" and the number is silently lost (Mak_2023 table 2 col2: V and
# Dfasted lost their SAEM %RSE this way). _protect_decimal and _num already handle it.
_PLAIN_NUM_RE = re.compile(r"^[+-]?\.?\d[\d.]*(?:[eE][+-]?\d+)?$")
# footnote / reference markers that attach to a table cell's value (superscripts ¹²³⁰⁴-⁹,
# daggers, section marks, asterisks) — these choke the numeric parser and drop the row.
_FOOTNOTE_SUP_RE = re.compile(r"[¹²³⁰ⁱ⁴-⁹†‡§∗]+")
_TRAIL_FOOTNOTE_RE = re.compile(r"(?<=\d)\s+[a-z](?:,[a-z])*$")
_UNIT_IN_LABEL_RE = re.compile(r"\(([^)0-9]*[A-Za-z][^)]*)\)\s*$")
# A bare short symbol ('q1', 'k1', 'θ2') — in a NONMEM-style table this is almost always a
# DIMENSIONLESS allometric/Hill exponent from an equation row ('CL/F = CL/Fref × (WT/70)^q1'),
# never a clearance/volume value itself. Used to withhold section-header unit inheritance
# from it (see _rows_to_records / interpret_paper) — inheriting there would fabricate an SI
# conversion of an exponent, worse than leaving unit_verbatim empty.
_BARE_SYMBOL_RE = re.compile(r"^[A-Za-zθαβγηω]{1,3}\d{0,2}$")
_COVARIATE_LABEL_RE = re.compile(
    r"effect|on cl|on v|power|exponent|shift|slope|coefficient|θ\d|\bwt\b|weight|"
    r"age|sex|covariate|/70|/80", re.IGNORECASE)


def _protect_decimal(num: str) -> str:
    """'.927' → '0.927'; strip 3-digit-group thousands commas. No other transform."""
    num = num.strip()
    if num.startswith(".") or num.startswith("-.") or num.startswith("+."):
        num = num.replace(".", "0.", 1) if not num[0] in "+-" else num[0] + "0." + num[2:]
    return re.sub(r"(\d),(\d{3}\b)", r"\1\2", num)


def _parse_numeric_cell(text: str) -> dict | None:
    """Split a printed cell into central value / expression / uncertainty / range,
    preserving the printed digits exactly. Returns None for non-numeric label cells."""
    s = (text or "").strip().replace("+/-", "±")
    # Fold a leading unicode minus to ASCII. 'Ϫ' (U+03EA) is what a Symbol-font minus
    # becomes in pdfplumber/GROBID text ('Ϫ0.19 (56.3)' — Sy_2015's covariate effects), the
    # same glitch _prenormalize_unit folds as 'h Ϫ1'; unfolded, the cell fails every numeric
    # regex and a whole covariate row is "unparsed".
    s = re.sub(r"^[−–—Ϫ]", "-", s)
    s = re.sub(r"(\d),(\d{3})(?=\D|$)", r"\1\2", s)   # strip 3-digit-group thousands commas
    # European decimal-comma notation ("0,8 ± 0,2", German/French/etc tables) vs the English
    # thousands-group comma just stripped above ("1,234"): a comma followed by only 1-2
    # digits (not 3+) that survives is almost always a decimal mark, not a thousands
    # separator. The ±/range/plain-number regexes below only recognise '.' as decimal, so
    # without this a perfectly numeric non-English cell silently fails every one of them and
    # the whole row is dropped as "non-numeric" (confirmed: Schober_1978's German "0,8 ± 0,2"
    # clearance/Vd values, correctly OCR'd by the vision step, were lost here — not an LLM
    # language-capability gap, this regex layer runs before any LLM sees the value).
    s = re.sub(r"(\d),(\d{1,2})(?!\d)", r"\1.\2", s)
    # Strip footnote/reference markers BEFORE numeric parsing — a superscripted cell like
    # 'CL/F¹  2.92' or a trailing '7.28 a' otherwise fails _PLAIN_NUM_RE and the value is
    # silently dropped (the Van_2013 CL/F & Vc/F rows). Values themselves never carry these.
    s = _FOOTNOTE_SUP_RE.sub("", s).strip()
    s = _TRAIL_FOOTNOTE_RE.sub("", s).strip()
    if not s or not re.search(r"\d", s):
        return None
    rec = {"value": None, "value_expression": None,
           "uncertainty_value": None, "uncertainty_label_verbatim": "",
           "is_range": False}
    if _EXPR_RE.search(s) and re.search(r"[\^/*=]|Dose", s, re.IGNORECASE):
        rec["value_expression"] = s
        return rec
    m = _RANGE_RE.match(s)
    if m:
        rec["value"] = _protect_decimal(m.group(1))
        rec["uncertainty_value"] = _protect_decimal(m.group(2))  # 2nd endpoint
        rec["uncertainty_label_verbatim"] = "range"
        rec["is_range"] = True
        return rec
    m = _PM_UNC_RE.match(s)
    if m:
        rec["value"] = _protect_decimal(m.group(1))
        rec["uncertainty_value"] = _protect_decimal(m.group(2))
        rec["uncertainty_label_verbatim"] = "±"
        return rec
    m = _PAREN_UNC_RE.match(s)
    if m:
        rec["value"] = _protect_decimal(m.group(1))
        rec["uncertainty_value"] = _protect_decimal(m.group(2))
        rec["uncertainty_label_verbatim"] = "()"   # deviation/RSE — interpret() decides
        return rec
    # A parameter the authors FIXED rather than estimated: '1.1 (fixed)', '0 (FIX)',
    # '0.55 (FIX)', '0.20 fixed'. The value is as real as any other — it is part of the
    # published model and must be carried into it — but the parenthetical is a qualifier,
    # not a number, so _PAREN_UNC_RE cannot match and the cell used to fall through to
    # "mixed cell we can't split" and be dropped ENTIRELY. Measured: Sinnappah_2020 lost
    # θCLR/F = 0 and θF1 = 0.55, Wen_2023 lost Kfm = 1.1 — and when every cell in a row is
    # qualified this way, row_has_value goes false and the row's label is not even read.
    # Fixed parameters are disproportionately the mechanistically interesting ones (a
    # clearance fixed to zero, a bioavailability fixed to a literature value), so losing
    # them silently is worse than losing a typical estimate.
    m = _FIXED_VAL_RE.match(s)
    if m:
        rec["value"] = _protect_decimal(m.group(1))
        rec["uncertainty_label_verbatim"] = "fixed"
        return rec
    if _PLAIN_NUM_RE.match(s):
        rec["value"] = _protect_decimal(s)
        return rec
    # a mixed cell we can't split confidently → leave for extraction_notes
    return None


# A trailing footnote marker (superscript run or a single lowercase letter) after the unit
# paren — 'CL (L/h)ᵇ', 'V (L)a' — otherwise breaks the end-anchored _UNIT_IN_LABEL_RE.
_UNIT_TRAILER_RE = re.compile(r"[¹²³⁰ⁱ⁴-⁹ᵃ-ᶻ†‡§∗]+\s*$")
# An UNBALANCED trailing unit paren the vision/OCR step left unclosed — 'θ CL (L/h/70 kg',
# 'CL (l h' — capture everything after the last '(' to end of string (no closing ')').
_UNIT_OPEN_RE = re.compile(r"\(([^)]*[A-Za-z][^)]*)$")
# '<label> — <column>': the LLM transcriber's label+column join (em/en dash or hyphen with a
# space either side). Stripped before the end-anchored unit match; a hyphen INSIDE a token
# ('t1/2-beta') has no surrounding spaces and is untouched.
_LABEL_COLUMN_SUFFIX_RE = re.compile(r"\s+[—–-]\s+.*$")
# '[unit]' — square-bracket unit; every capture is gated on _looks_like_unit by the caller.
_UNIT_IN_BRACKETS_RE = re.compile(r"\[([^\]]{1,30})\]")
# Unit-token whitelist: each ALPHA token of an unclosed capture must be a known unit (numbers
# and per-operators are allowed), so a covariate parenthetical like '(FFAT)' is never mistaken
# for a unit. Kept deliberately small — clearance/volume/rate/mass/amount/time units only.
_UNIT_ALPHA_TOKEN_RE = re.compile(
    r"^(l|ml|dl|cl|µl|ul|nl|liters?|litres?|h|hr|hrs|hour|hours|min|mins|sec|s|day|d|wk|week|"
    r"mo|month|kg|g|mg|µg|ug|mcg|ng|pg|mol|mmol|µmol|umol|nmol|pmol|iu|u|m2|m²)"
    r"(-1|⁻¹|\^-1)?$", re.IGNORECASE)


def _looks_like_unit(s: str) -> bool:
    """True when every token of *s* is a known unit token, a bare number (e.g. the 70 of
    'L/h/70 kg'), or a per-operator — used to gate an unclosed-paren capture."""
    toks = [t for t in re.split(r"[/\s·*.]+", s.strip()) if t]
    if not toks or not any(re.search(r"[A-Za-z]", t) for t in toks):
        return False
    return all(_UNIT_ALPHA_TOKEN_RE.match(t) or re.fullmatch(r"\d+", t) for t in toks)


def _unit_from_label(label: str) -> str:
    """_unit_from_label_raw without a parameter symbol mistaken for a unit: 'TV (Tlag)' prints
    the symbol in parentheses, not a unit (metformin Yoon_2013 stored unit 'Tlag')."""
    u = _unit_from_label_raw(label)
    return "" if u and _is_parameter_symbol(u) else u


def _is_parameter_symbol(unit: str) -> bool:
    """True when *unit* is not a unit but an ontology parameter name or synonym ('Tlag', 'ka')
    — something pint cannot read and that is no enzyme/statistic unit either."""
    n = _norm(unit).strip()
    if not n or _unit_pint_dim(unit) is not None:
        return False
    if _NON_PINT_UNIT_RE.search(n) or _STAT_UNIT_RE.fullmatch(n.replace(" ", "")):
        return False
    o = _load_ontology()
    return n in o["by_name"] or n in o["by_syn"]


def _unit_tokens(u: str) -> list[str]:
    return [t for t in re.split(r"[/*()\s]+", _prenormalize_unit(u)) if t]


def _truncated_unit(cell_unit: str, label_unit: str, onto_pdim) -> bool:
    """True when the row's unit is a fragment (a run of whole unit tokens) of the fuller unit
    printed in its label and only the label's unit has the code's ontology dimension:
    'V1 (mg/kg)/(μg/mL)' with unit 'μg/mL' (metformin Patel_2019 — the transcriber kept the
    last parenthesis, a concentration, on a volume). 'Vz/F (mg/kg)/(L/kg)' with 'L/kg' stays."""
    if onto_pdim is None:
        return False
    a, b = _unit_tokens(cell_unit), _unit_tokens(label_unit)
    if not a or len(a) >= len(b):
        return False
    if not any(b[i:i + len(a)] == a for i in range(len(b) - len(a) + 1)):
        return False
    return _unit_pint_dim(label_unit) == onto_pdim and _unit_pint_dim(cell_unit) != onto_pdim


# '(mg/kg)/(µg/mL)': a quotient of two parenthesised units, a dose-normalised volume
_UNIT_PAREN_RATIO_RE = re.compile(r"(\([^()]+\)\s*/\s*\([^()]+\))\s*$")


def _unit_from_label_raw(label: str) -> str:
    """Extract a unit printed inside the parameter label/column header. Tolerant of (a) a
    trailing footnote marker after the closing paren and (b) an unbalanced (unclosed) trailing
    unit paren the extractor mangled — the two ways a real header unit ('CL (L/h)ᵇ',
    'θ CL (L/h/70 kg') otherwise slips through and the row silently defaults downstream.

    A TRANSPOSED table moves the parameter header into the row label together with its statistic
    ('Vd/F (L/kg) x\u0304', 'ka (hr\u207b\u00b9) SE'). The end-anchored paren then no longer matches and the
    unit was dropped for every such row - so strip the statistic marker first.

    Two more shapes, found on clopidogrel Grafeneder_2024 (CL=79 and V=4128 extracted,
    both defaulted in the model because neither carried a unit):
      (c) the LLM transcriber appends the COLUMN to the label, 'Clearance [ml/min] — HV',
          so the unit is no longer at the end — strip a trailing ' — <column>' first;
      (d) the unit is in SQUARE BRACKETS, '[ml/min]', not parens. A KB scan found 545 numeric
          records with an empty unit and a bracketed label — but '[19]' citation markers are
          bracketed too, so a bracket capture is gated on _looks_like_unit, never taken bare.
    """
    s = _UNIT_TRAILER_RE.sub("", (label or "").strip()).strip()
    s = _STAT_DISPERSION_RE.sub("", _STAT_CENTRAL_RE.sub("", s)).strip()
    s = _UNIT_TRAILER_RE.sub("", s).strip()
    # (c) '<label> — <column>' : the column suffix hides the end-anchored unit
    s = _LABEL_COLUMN_SUFFIX_RE.sub("", s).strip()
    # a parenthesis holding a symbol AND the unit, '(θ6, mg.h/L)': the unit is the last
    # comma part (the generic paren match below cannot start at a Greek symbol)
    m = _UNIT_PAREN_COMMA_RE.search(s)
    if m and _looks_like_unit(_prenormalize_unit(m.group(1).strip())):
        return m.group(1).strip()
    m = _UNIT_PAREN_RATIO_RE.search(s)
    if m and all(_looks_like_unit(_prenormalize_unit(part.strip("() ")))
                 for part in re.split(r"\)\s*/\s*\(", m.group(1))):
        return m.group(1).strip()
    m = _UNIT_IN_LABEL_RE.search(s)                      # closed, end-anchored paren
    if m:
        return m.group(1).strip()
    # '(1/h)', '(%)': a reciprocal or a percentage — the paren match above needs a letter
    # before any digit, so 'Ka (1/h)' kept no unit (Stojanova_2026, 43 rows like it)
    m = _UNIT_RECIPROCAL_PAREN_RE.search(s)
    if m:
        return m.group(1).strip()
    # (d) '[unit]' anywhere in the label, gated so a '[19]' citation never passes
    for m in _UNIT_IN_BRACKETS_RE.finditer(s):
        if _looks_like_unit(m.group(1)):
            return m.group(1).strip()
    m = _UNIT_OPEN_RE.search(s)                          # unbalanced trailing '(...'
    if m and _looks_like_unit(m.group(1)):
        return m.group(1).strip()
    # (e) a COMMA-separated trailing unit, 'CL/F, liters/h' / 'K tr , h Ϫ1' (Sy_2015,
    # de_2014: every structural row carried its unit this way and none was captured, so
    # CL/F=8.14 reached the engineer unit-less). Gated like (d): the tail must be nothing
    # but unit tokens once the Symbol-font minus is folded.
    if "," in s:
        tail = s.rsplit(",", 1)[1].strip()
        if tail and _looks_like_unit(_prenormalize_unit(tail)):
            return tail
    # (f) a unit set off by a space only, 'Qe ml/min/m2' (bleomycin Alberts_1978): the last
    # word must contain a '/' and be nothing but unit tokens, and a label must precede it
    tail = _space_unit_tail(s)
    if tail:
        return tail
    return ""


_UNIT_PAREN_COMMA_RE = re.compile(r"\([^()]*,\s*([^(),]+)\)\s*$")
_UNIT_RECIPROCAL_PAREN_RE = re.compile(r"\(\s*(1\s*/\s*[A-Za-z][^()]*|%)\s*\)\s*$")


def _space_unit_tail(s: str) -> str:
    parts = (s or "").strip().rsplit(None, 1)
    if len(parts) != 2 or not parts[0].strip() or "/" not in parts[1]:
        return ""
    tail = parts[1].strip()
    toks = [t for t in re.split(r"[/\s·*.]+", _prenormalize_unit(tail)) if t]
    if len(toks) < 2 or not _looks_like_unit(_prenormalize_unit(tail)):
        return ""
    return tail


# Tokens that are NOT units but leak in from an adjacent table cell / column header — most
# commonly a cohort-size annotation ('n=1000', 'N = 44') or a bare count. Left in place they
# are stored as the parameter's unit, fail canonicalization, drag the paper's internal-
# consistency score down, and make the engineer log 'unit n=1000 not recognised — defaulting'.
_NON_UNIT_RE = re.compile(
    r"^\s*(?:[nN]\s*[=:]\s*[\d,\s]+|\d[\d,\s]*|%|subjects?|patients?|participants?|cases?)\s*$"
)


def _sanitize_unit_verbatim(u) -> str:
    """Drop a non-unit token (sample size / bare count / '%') from a captured unit field so it
    never becomes a parameter's unit. Real units are returned unchanged."""
    s = str(u or "").strip()
    return "" if _NON_UNIT_RE.match(s) else s


def _rec(**kw) -> dict:
    base = {"label_verbatim": "", "value": None, "value_expression": None,
            "unit_verbatim": "", "uncertainty_value": None,
            "uncertainty_label_verbatim": "", "compound": "",
            "is_covariate_term": False, "parent_parameter_verbatim": None,
            "role_hint": "unknown", "source": ""}
    base.update(kw)
    base["unit_verbatim"] = _sanitize_unit_verbatim(base.get("unit_verbatim"))
    return base


def _table_by_id(tables: list[dict], tid: str) -> dict | None:
    return next((t for t in tables if t["id"] == tid), None)


def _full_rows(tei_root, tid: str) -> list[list[str]]:
    """Full cell grid for a TEI table id (all rows), not just the header."""
    for fig in tei_root.findall(".//tei:figure", _TEI_NS):
        if fig.get("type") == "table" and (fig.get(_XMLID) == tid):
            table = fig.find("tei:table", _TEI_NS)
            if table is None:
                return []
            from .table_semantics import xml_grid
            return xml_grid(table)[0]
    return []


def _table_label(text: str) -> str:
    """The 'table N' label from a caption/title (whitespace-normalised), or ''."""
    m = re.search(r"\btable\s+([ivx]+|\d+)\b", (text or "").lower())
    return f"table {m.group(1)}" if m else ""


def _extracted_table(extracted_dir: Path, stem: str, caption: str) -> dict | None:
    """Find an extract.tables JSON for this stem whose title/footnote matches the pointer
    caption (GROBID often mangles the TEI grid; the vision/TEI table export is cleaner)."""
    cap = (caption or "").lower()
    cap_label = _table_label(cap)
    best = None
    for jf in sorted(extracted_dir.glob(f"{stem}_table_*.json")):
        try:
            import json
            d = json.loads(jf.read_text(encoding="utf-8"))
        except Exception:
            continue
        title = ((d.get("title") or "") + " " + (d.get("footnotes") or "")).lower()
        # 1) same 'Table N' label as the located pointer (most reliable — survives spacing
        #    and punctuation differences like 'Table 3 .' vs 'Table 3.')
        if cap_label and cap_label == _table_label(title):
            return d
        # 2) both explicitly the FINAL model table
        if "final" in title and "final" in cap:
            return d
        # 3) prefix-substring fallback
        if title and cap and (title[:12] in cap or cap[:12] in title):
            best = d
    return best


def _load_extracted_tables(extracted_dir: Path, stem: str) -> list[dict]:
    """Every extract.tables JSON export for a stem, in table order."""
    import json
    out = []
    for jf in sorted(extracted_dir.glob(f"{stem}_table_*.json")):
        try:
            d = json.loads(jf.read_text(encoding="utf-8"))
        except Exception:
            continue
        if isinstance(d, dict):
            out.append(d)
    # Supplement tables are indexed 'S1', 'S2' … (extract.supplement), main-text ones 1, 2 …;
    # sort main text first, then the SI, each in numeric order.
    return sorted(out, key=lambda d: (_tid_key(d.get("table_index"))))


def _tid_key(tid) -> tuple:
    """Sort key for a table_index that may be numeric (main text) or 'S3' (supplementary)."""
    s = str(tid if tid is not None else "").strip()
    m = re.match(r"^([A-Za-z]*)\s*(\d+)", s)
    if m:
        return (1 if m.group(1).upper().startswith("S") else 0, int(m.group(2)))
    return (2, 0)


def _tid_label(tid) -> str:
    """Human/LLM-facing table id ('4', 'S3'). Never a float — 'table 3.0' confuses the prompt."""
    s = str(tid if tid is not None else "").strip()
    n = _num(s)
    return str(int(n)) if n is not None and float(n).is_integer() else (s or "?")


def _param_table_score(d: dict, hint: str) -> int | None:
    """Deterministic parameter-table score for one extracted table. None ⇒ rejected by the
    quality gate (concentration-time / demographics / no parameter signal at all)."""
    title = ((d.get("title") or "") + " " + (d.get("footnotes") or "")).lower()
    headers = " ".join(str(h) for h in (d.get("headers") or [])).lower()
    blob = f"{title} {headers}"
    rows = d.get("rows") or []

    # Quality gate: a concentration-time or demographics table is NEVER the parameter
    # source unless the pointer's label explicitly names it. And a table must look like
    # parameters (strong keyword or CL/V/Kel/θ header) to qualify. Otherwise skip it so
    # the caller falls back to flattened-sentence recovery instead of a wrong table.
    label_match = bool(hint) and hint == _table_label(blob)
    # A SENSITIVITY-analysis table re-reports one model under perturbed assumptions (ka ±25%,
    # outliers excluded). Its numbers duplicate the model table it perturbs, so it is never the
    # parameter source — the axis classifier drops its columns anyway, but keeping the table out
    # avoids transcribing a near-duplicate grid.
    is_sensitivity = bool(_SENSITIVITY_RE.search(_decat(title)))
    is_conc = any(k in blob for k in ("concentration", "conc.", "concentration-time"))
    is_demog = _has_word(blob, _DEMOG_KW) or _has_word(
        blob, ("age", "gestational", "creatinine", "gender"))
    has_param = (any(k in blob for k in _STRONG_PARAM_KW)
                 or _has_word(headers, ("cl", "kel", "theta", "θ", "ka"))
                 or "final" in blob)
    if (is_conc or is_demog or is_sensitivity) and not label_match:
        return None
    if not (label_match or has_param):
        return None

    score = 0
    if label_match:
        score += 4
    if "final" in blob:
        score += 2
    if any(k in blob for k in _STRONG_PARAM_KW):
        score += 2
    score += min(len(rows), 6)
    return score


def _best_extracted_param_table(extracted_dir: Path, stem: str, label_hint: str = "") -> dict | None:
    """Pick the most likely parameter table among extracted JSON tables for a stem.

    Used as a recovery path when locate has only a text pointer and no TEI table id.
    """
    hint = (label_hint or "").lower().strip()
    best, best_score = None, -1
    for d in _load_extracted_tables(extracted_dir, stem):
        score = _param_table_score(d, hint)
        if score is not None and score > best_score:
            best, best_score = d, score
    return best


def _table_digest(d: dict, max_rows: int = 2) -> str:
    """Compact caption + header + first data rows view of an extracted table, for the LLM
    relevance prompt (the markdown export is too long to send for every table)."""
    head = " | ".join(str(h) for h in (d.get("headers") or []))[:400]
    rows = ["  ".join(str(c) for c in r)[:300] for r in (d.get("rows") or [])[:max_rows]]
    return (f"caption: {str(d.get('title') or '')[:220]}\n"
            f"columns: {head}\n" + "".join(f"row: {r}\n" for r in rows))


def _llm_param_tables(tables: list[dict], compounds: list[str], label_hint: str,
                      make_backend_fn) -> list[int]:
    """Ask the LLM which extracted tables report ESTIMATED PK PARAMETERS for the target
    compound(s). A paper routinely splits its final model over several tables (Brown_1998:
    Table III absorption/elimination + Table IV volume/clearance), so the single best-scoring
    table loses half the model. Returns the chosen `table_index` list ([] when no backend or
    the reply is unusable — caller falls back to the deterministic score)."""
    if make_backend_fn is None or not tables:
        return []
    who = ", ".join([c for c in compounds if c]) or "the paper's analyte"
    listing = "\n\n".join(f"[{_tid_label(d.get('table_index')) or i + 1}]\n{_table_digest(d)}"
                          for i, d in enumerate(tables))
    system = (
        "You select which tables of a pharmacokinetics paper report ESTIMATED PHARMACOKINETIC "
        "MODEL PARAMETERS. Include a table when it reports estimates of absorption, "
        "distribution, elimination or exposure parameters (ka, tlag, F, V/Vd, CL, Q, k10/kel, "
        "half-life, AUC, θ/typical values) for the target compound — INCLUDING when the paper "
        "splits them across several tables (one for absorption/elimination, another for "
        "volume/clearance): list every such table. "
        "Table numbers prefixed 'S' are SUPPLEMENTARY tables; a paper's final model often lives "
        "there rather than in the main text, so treat them exactly like main-text tables. "
        "EXCLUDE pharmacodynamic/effect-model tables (Emax, EC50, ke0, Hill/sigmoid, effect "
        "compartment, response slope), demographics/baseline-characteristics tables, dosing "
        "schedules, goodness-of-fit or model-comparison statistics, and observed "
        "concentration-time listings. A table that reports the parameters for SEVERAL drugs or "
        "dose arms side by side still counts if one of them is the target compound. "
        "Reply with ONLY the chosen table numbers, comma-separated (e.g. '3, 4'). "
        "Reply 'none' if no table qualifies.")
    user = (f"Target compound(s): {who}\n"
            + (f"The paper's prose points at: {label_hint}\n" if label_hint else "")
            + f"\nTables:\n\n{listing}")
    try:
        resp = make_backend_fn().complete(system, user)
    except Exception:
        return []
    picks = [m.upper() for m in re.findall(r"\bS?\s*\d+\b", str(resp or ""))]
    picks = [re.sub(r"\s+", "", p) for p in picks]
    valid = {_tid_label(d.get("table_index")).upper() for d in tables}
    seen, out = set(), []
    for n in picks:
        if n in valid and n not in seen:
            seen.add(n)
            out.append(n)
    return out


_PHENOTYPE_CELL_RE = re.compile(
    r"^\s*(?:(?:PM|IM|EM|UM|RM|NM)s?|(?:poor|intermediate|extensive|normal|ultra[- ]?rapid|rapid)"
    r"(?:[- ]?metaboli[sz]ers?)?|\*\d+\w*\s*/\s*\*\d+\w*)\s*$", re.I)


def _phenotype_table(d: dict) -> bool:
    """A table that reports PK parameters per metabolizer phenotype / genotype: ≥2 stub or
    header cells are phenotype labels and ≥2 cells on the other axis name PK parameters.
    Jung_2024 (clopidogrel) Table 3 — fm1, fm2, fmH4, fmcarbo per CYP2C19 EM/IM/PM — was read
    only when the LLM's table choice happened to include it."""
    headers = [str(h or "") for h in d.get("headers") or []]
    rows = [r for r in d.get("rows") or [] if r]
    stub = [str(r[0] or "") for r in rows]
    for pheno, other in ((stub, headers[1:]), (headers[1:], stub)):
        if sum(bool(_PHENOTYPE_CELL_RE.match(c)) for c in pheno) >= 2 and sum(
                link_parameter(c)["parameter_id"] != NIL_ID for c in other if c.strip()) >= 2:
            return True
    return False


def _vision_scan_done(extracted_dir: Path, stem: str) -> int | None:
    """Tables a previous whole-paper vision scan of *stem* produced, or None if none ran — or
    if the tables it wrote are no longer there (a later table pass removed them: the marker
    alone made transcribe skip the scan and read Brown_1998's prose instead of its tables)."""
    mark = Path(extracted_dir) / f"{stem}_vision_scan.json"
    if not mark.is_file():
        return None
    try:
        n = int(_json.loads(mark.read_text(encoding="utf-8")).get("tables") or 0)
    except (ValueError, OSError):
        return None
    if n and not all((Path(extracted_dir) / f"{stem}_table_{i}.json").is_file()
                     for i in range(1, n + 1)):
        return None
    return n


def _mark_vision_scan(extracted_dir: Path, stem: str, n: int, *, backend: str = "",
                      model: str = "", page=None) -> None:
    try:
        (Path(extracted_dir) / f"{stem}_vision_scan.json").write_text(_json.dumps({
            "tables": n, "backend": backend, "model": model, "page_tried": page,
            "at": datetime.now(timezone.utc).isoformat()}), encoding="utf-8")
    except OSError:
        pass


def _relevant_param_tables(extracted_dir: Path, stem: str, *, label_hint: str = "",
                           compounds: list[str] | None = None,
                           make_backend_fn=None, limit: int = 4) -> tuple[list[dict], list[str]]:
    """Every extracted table that carries PK parameters for this paper, LLM-selected when a
    backend is available and deterministically scored otherwise. Returns (tables, notes)."""
    tables = _load_extracted_tables(extracted_dir, stem)
    tables = [d for d in tables if d.get("rows")]
    if not tables:
        return [], []
    hint = (label_hint or "").lower().strip()
    chosen = _llm_param_tables(tables, compounds or [], label_hint, make_backend_fn)
    if chosen:
        by_idx = {_tid_label(d.get("table_index")).upper(): d for d in tables}
        picked = [by_idx[n] for n in chosen if n in by_idx][:limit]
        # The LLM sees a sensitivity table's caption ('Sensitivity analysis for the full PK
        # model') and reads it as a parameter table — it does report the parameters, perturbed.
        # Drop it when a real model table survives; its columns would otherwise merge into the
        # model it perturbs.
        _real = [d for d in picked if not _SENSITIVITY_RE.search(_decat(d.get("title")))]
        if _real and len(_real) < len(picked):
            notes_drop = [str(_tid_label(d.get("table_index"))) for d in picked if d not in _real]
            picked = _real
        else:
            notes_drop = []
        _pheno = [d for d in tables if d not in picked and _phenotype_table(d)]
        if picked and _pheno:
            picked += _pheno[:max(0, limit - len(picked)) or 1]
        if picked:
            _n = [f"LLM selected parameter table(s) "
                  f"{', '.join(_tid_label(d.get('table_index')) for d in picked)}"]
            if _pheno:
                _n.append("phenotype-stratified table(s) "
                          f"{', '.join(_tid_label(d.get('table_index')) for d in _pheno)} "
                          f"read with them")
            if notes_drop:
                _n.append(f"dropped sensitivity-analysis table(s) {', '.join(notes_drop)} from "
                          f"the LLM selection — perturbations of a model, not a model")
            return picked, _n
    scored = [(s, d) for s, d in ((_param_table_score(d, hint), d) for d in tables)
              if s is not None]
    if not scored:
        return [], []
    scored.sort(key=lambda x: x[0], reverse=True)
    top = scored[0][0]
    # keep the near-competitive companions too (a split final model scores alike on both halves)
    picked = [d for s, d in scored if s >= top - 2][:limit]
    picked += [d for d in tables if d not in picked and _phenotype_table(d)][:1]
    return picked, ([f"no LLM table selection; kept {len(picked)} deterministically-scored "
                     f"parameter table(s)"] if len(picked) > 1 else [])


def _section_variability_kind(text: str) -> str | None:
    """Classify explicit table section headings so their estimate rows are not structural PK."""
    normalized = _norm(text or "")
    # Dotted abbreviations: Dubbelboer_2025's 'I.I.V. (%)' column read as structural estimates.
    normalized = re.sub(r"(?<=\b[a-z])\.", "", normalized)
    compact = re.sub(r"[\s_-]+", "", normalized)
    if (any(x in compact for x in ("betweensubject", "interindividual"))
            or re.search(r"\b(iiv|bsv|wsv)\b", normalized)):
        return "iiv"
    if (any(x in compact for x in ("betweenoccasion", "interoccasion"))
            or re.search(r"\b(iov|bov)\b", normalized)):
        return "iov"
    if (any(x in compact for x in ("residualvariability", "residualerror"))
            or re.search(r"\b(ruv|sigma)\b", normalized)):
        return "residual_error"
    if ("covariance" in compact
            or re.match(r"^(corr|correlation|rho|ρ)(?:\b|\s|\()", normalized)):
        return "covariance"
    return None


def _region_section_context(text: str) -> tuple[str, str | None]:
    """Read a nearby, short section/header line from a transcribed table region."""
    for line in (str(text or "").splitlines())[:5]:
        candidate = line.strip()
        if candidate and len(candidate) <= 160:
            kind = _section_variability_kind(candidate)
            if kind:
                return candidate, kind
    return "", None


def _rows_to_records(rows: list[list[str]], headers: list[str], tid: str,
                     compounds_for_table: list[str], role_hint: str, *,
                     caption: str = "", note: str = "", coordinates=None) -> tuple[list, list]:
    """Legacy shape adapter for the shared parser used by all three domains."""
    from .table_semantics import from_rows
    table = from_rows(rows, headers, table_id=tid, caption=caption, note=note,
                      coordinates=coordinates)
    return _records_from_table(table, compounds_for_table, role_hint)


@functools.lru_cache(maxsize=65536)
def _table_label_score(label):
    # a pure function of the label (no backend is passed); the same label recurs across the
    # representations and passes (`facts`, `quality`, `select_representation`) of one table
    return bool(label and link_parameter(str(label))["parameter_id"] != NIL_ID)


def _records_from_table(table, compounds_for_table, role_hint):
    from .table_semantics import facts, quality, PARSER_VERSION
    fs = facts(table, label_score=_table_label_score, parse_cell=_parse_numeric_cell)
    notes = [f"table {table.id}: {issue}" for issue in quality(table, label_score=_table_label_score,
                                                                       parse_cell=_parse_numeric_cell)]
    records = []
    for f in fs:
        label, col = f["label_verbatim"], f["column_path"]
        if not label:
            continue
        compound = (compounds_for_table[0] if len(compounds_for_table) == 1 else
                    next((c for c in compounds_for_table if c and c.lower() in col.lower()), ""))
        section_role = (_section_variability_kind(f["section"])
                        or _section_variability_kind(col))
        selected = f["statistic"] in ("estimate", "expression")
        uncertainty = f.get("uncertainty") or {}
        unit = f["unit_verbatim"]
        # Bare equation exponents cannot inherit a disposition section's physical unit.
        if (_BARE_SYMBOL_RE.match(label) and f["unit_candidates"]
                and all(c["scope"] == "section" for c in f["unit_candidates"])):
            unit = ""
        records.append(_rec(
            label_verbatim=f"{label} — {col}" if col else label,
            value=f.get("value"), value_expression=f.get("value_expression"),
            unit_verbatim=unit, uncertainty_value=uncertainty.get("value"),
            uncertainty_label_verbatim=uncertainty.get("kind", ""),
            uncertainty=uncertainty or None, uncertainties=f.get("uncertainties", []),
            interval=f.get("interval"), intervals=f.get("intervals", []),
            interval_kind=f.get("interval_kind"), interval_source=f.get("interval_source", []),
            compound=compound, is_covariate_term=bool(_COVARIATE_LABEL_RE.search(label)),
            role_hint=("covariate" if _COVARIATE_LABEL_RE.search(label) else role_hint)
                      if selected and f["estimate_type"] != "NCA" else
                      "observation" if selected else "table_statistic",
            section_context=f["section"] if _section_variability_kind(f["section"]) else col if section_role else "",
            section_role=section_role, table_section=f["section"],
            source=f["source"], statistic=f["statistic"],
            column_role=f["column_role"], header_path=f["header_path"],
            unit_source=f["unit_source"], unit_candidates=f["unit_candidates"],
            table_issues=f["issues"], gene_context=f["gene"],
            label_source=f["label_source"], section_source=f["section_source"],
            conditions=f["conditions"],
            estimate_type=f["estimate_type"], printed=f["printed"],
            table_parser_version=PARSER_VERSION, fixed=f.get("fixed", False)))
    if any(f["orientation"] == "columns" for f in fs):
        notes.append(f"transposed table {table.id}: logical view retains original source coordinates")
    return records, notes


def _read_table_records(root, tid, compounds, role_hint, *, extracted_dir=None,
                        stem="", revise_fn=None):
    """Quality-aware, bounded table recovery; no union of competing representations."""
    from .table_semantics import from_xml, from_export, from_markdown, select_representation, Table
    meta = _table_by_id(_tables(root), tid) or {}
    element = next((fig.find("tei:table", _TEI_NS) for fig in root.findall(".//tei:figure", _TEI_NS)
                    if fig.get(_XMLID) == tid), None)
    primary = (from_xml(element, tid, meta.get("caption", ""), meta.get("note", ""),
                        f"{stem}_extracted.tei.xml") if element is not None else
               Table(tid, meta.get("caption", ""), []))
    candidates = [primary]

    def alternatives():
        if extracted_dir is None:
            return
        label = _table_label(primary.caption)
        for data in _load_extracted_tables(extracted_dir, stem):
            if label and label == _table_label(str(data.get("title") or "")):
                ident = f"{stem}_table_{data.get('table_index', '?')}"
                candidates.append(from_export(data, ident, ident + ".json"))
        for path in sorted(extracted_dir.glob(f"{stem}_table_*.md")):
            if any(t.source_file == path.with_suffix('.json').name for t in candidates):
                continue
            table = from_markdown(path.read_text(encoding="utf-8"), path.stem, path.name)
            if label and label == _table_label(table.caption):
                candidates.append(table)

    alternatives()
    selected, decision = select_representation(
        candidates, label_score=_table_label_score, parse_cell=_parse_numeric_cell)
    severe = {"no_numeric_grid", "unknown_column_role", "missing_label", "conflicting_units",
              "ambiguous_uncertainty_binding", "no_point_estimates", "units_need_context",
              "missing_unit_binding", "unparsed_numeric_cell", "ambiguous_numeric_format"}
    selected_quality = next(s["quality"] for s in decision["representations"] if s["id"] == selected.id)
    attempted = False
    if severe.intersection(selected_quality) and revise_fn is not None:
        attempted = True
        if revise_fn(stem, tid, primary.caption):
            candidates = [primary]
            alternatives()
            selected, decision = select_representation(
        candidates, label_score=_table_label_score, parse_cell=_parse_numeric_cell)
    recs, notes = _records_from_table(selected, compounds, role_hint)
    decision["recovery_attempted"] = attempted
    decision["evidence"] = [t.snapshot() for t in candidates]
    if decision["disagreements"]:
        notes.append(f"table {tid}: representations disagree; selected evidence retained, not merged")
        for rec in recs:
            rec["table_issues"].append("representation_disagreement")
    return recs, notes, decision


_SD_HEADER_RE = re.compile(r"^(?:between[- ]subject |inter-?individual |random effects? )?"
                           r"(?:standard deviation|s\.?d\.?)(?:\s*\(?(?:of )?(?:eta|η|random effects?)\)?)?$",
                           re.I)
_CORRELATION_RE = re.compile(r"^\s*(?:cor|corr|correlation|cov|covariance)\b", re.I)


def _table_of(rec: dict) -> str:
    return str(rec.get("source") or "").split(":row", 1)[0]


def reclassify_sd_columns(records: list[dict]) -> tuple[list[dict], list[str]]:
    """A 'Standard deviation' column beside a 'Population mean' column is the parameters'
    inter-individual variability (release item 5e).

    Monolix prints a parameter table as `Parameter | Population mean | Standard deviation`:
    the second column is the SD of the random effect, a variability ESTIMATE with its own
    RSE in brackets, filled only for the parameters that carry one (Jung_2024 Table 2: Vc 0.331
    (17.7), CLc 0.343 (17.7); Vp and ka have none; `Cor(Vc, CLc)` has only an SD cell). The
    table parser read it as the estimate's dispersion (column_role 'uncertainty'), so interpret
    never saw it: 0 of 19 clopidogrel parameters carried `iiv`.

    The column is an IIV column — not a dispersion of the neighbouring estimate — when its
    header is a bare 'standard deviation' / 'SD', its own cells carry a bracketed number, and
    the same table has an estimate column whose cells carry one too. A plain 'Mean | SD' table of
    demographics has no bracket in the SD cells and is left alone. The rows are marked
    `section_role: iiv` (+ `iiv_statistic: 'SD'`) so `_route_section_statistics` files them under
    model['iiv']; a row named Cor/Cov goes to the covariance list. The bracketed number is the
    RSE only when the table says so (the sibling estimate column's kind), else it stays an
    unlabelled `uncertainty`. Idempotent; runs on cached transcripts too (pk.reinterpret)."""
    by_table: dict[str, list[dict]] = {}
    for r in records:
        by_table.setdefault(_table_of(r), []).append(r)
    out, flags = [], []
    for tid, rows in by_table.items():
        est_has_bracket = any(r.get("statistic") == "estimate" and r.get("uncertainty")
                              for r in rows)
        sd_cols = {}
        for r in rows:
            hp = r.get("header_path") or []
            leaf = str((hp[-1] if hp else {}).get("text") or "")
            if r.get("column_role") == "uncertainty" and _SD_HEADER_RE.match(leaf.strip()):
                sd_cols.setdefault(leaf, []).append(r)
        mark = []
        for leaf, col in sd_cols.items():
            if est_has_bracket and sum(1 for r in col if r.get("uncertainty")) >= max(1, len(col) // 2):
                mark += col
        marked = {id(r) for r in mark}
        sibling = next((str((r.get("uncertainty") or {}).get("kind") or "") for r in rows
                        if r.get("statistic") == "estimate" and r.get("uncertainty")), "")
        for r in rows:
            if id(r) in marked and not r.get("iiv_statistic"):
                r = dict(r)
                target = str(r.get("label_verbatim") or "").split(" — ", 1)[0].strip()
                unc = dict(r.get("uncertainty") or {})
                if unc:
                    unc["kind"] = sibling if sibling in ("RSE", "CV") else "unspecified"
                r.update(statistic="estimate", role_hint="structural", iiv_statistic="SD",
                         section_role="covariance" if _CORRELATION_RE.match(target) else "iiv",
                         uncertainty=unc or None, uncertainty_value=unc.get("value"),
                         uncertainty_label_verbatim=unc.get("kind", ""))
                flags.append(f"{tid}: 'Standard deviation' column read as inter-individual "
                             f"variability for {target!r}")
            out.append(r)
    # keep the original order
    order = {id(r): i for i, r in enumerate(records)}
    return out if not flags else _restore_order(records, out), flags


def _restore_order(records: list[dict], regrouped: list[dict]) -> list[dict]:
    """regrouped holds the same records (some replaced by copies) grouped by table; put them
    back in the original order by (source, label, header) identity."""
    key = lambda r: (r.get("source"), r.get("label_verbatim"))
    pos = {key(r): i for i, r in enumerate(records)}
    return sorted(regrouped, key=lambda r: pos.get(key(r), 1 << 30))


def _route_section_statistics(records: list[dict], model: dict) -> tuple[list[dict], list[str]]:
    """Move rows under explicit BSV/IOV/residual/covariance headings out of structural params."""
    keep, flags = [], []
    for rec in records:
        if rec.get("role_hint") == "table_statistic":
            keep.append(rec)
            continue
        kind = rec.get("section_role") or _section_variability_kind(rec.get("section_context", ""))
        if kind not in ("iiv", "iov", "residual_error", "covariance"):
            keep.append(rec)
            continue
        target = str(rec.get("label_verbatim") or "").split(" — ", 1)[0].strip()
        model[kind].append({"target": target or None, "value": rec.get("value"),
                            **({"statistic": rec["iiv_statistic"]} if rec.get("iiv_statistic") else {}),
                            "rse_percent": rec.get("uncertainty_value")
                                if not rec.get("table_parser_version") or
                                (rec.get("uncertainty") or {}).get("kind") == "RSE" else None,
                            "uncertainty": rec.get("uncertainty"),
                            "compound": rec.get("compound"),
                            "source": rec.get("source"),
                            "section_context": rec.get("section_context")})
        flags.append(f"table section {kind}: {target!r} routed out of structural estimates "
                     f"({rec.get('section_context')!r})")
    return keep, flags


# Step 3 — LLM per-region extraction (extraction-only, one region per call).
_TRANSCRIBE_SYSTEM = (
    "You transcribe a single region of a pharmacokinetics paper VERBATIM. "
    "Copy exactly what is printed. Do NOT interpret, convert units, round, scale, "
    "evaluate expressions, or rename labels. Output ONLY a JSON object {\"records\": [...]}; "
    "omit anything you cannot read. Each record has keys: label_verbatim, value "
    "(number as printed or null), value_expression (formula string or null), "
    "unit_verbatim, uncertainty_value (or null), uncertainty_label_verbatim, "
    "is_covariate_term (true/false), parent_parameter_verbatim (or null). "
    "The paper may be in a language other than English (German, French, Japanese, etc.) — "
    "read labels/units in that language and transcribe them verbatim as printed (do not "
    "translate). A decimal value may use a comma as the decimal mark (e.g. '0,8' = 0.8 in "
    "German/French notation, not a thousands separator) — copy the printed value exactly; "
    "do not skip or omit a row just because its language or number format differs from "
    "English/US convention."
)
_TRANSCRIBE_SYSTEM = prompt("pk", "transcribe_system", _TRANSCRIBE_SYSTEM)

# Transient hint appended to the transcribe LLM system prompt during a zero-extraction
# retry pass (fix C — see second_cross_check / extract_pk_params_variant). Empty in the
# normal deterministic pass; set by _with_retry_hint() only for the one-shot primary re-run
# of a paper where the primary model extracted nothing but the secondary model did. Module
# global rather than a threaded param because it must reach every _llm_region_records() call
# inside transcribe_paper without touching each of the ~5 span call-sites; the retry runs a
# single stem synchronously in-process, so there is no concurrency concern.
_RETRY_HINT = ""
_RETRY_HINT = prompt("pk", "retry_hint", _RETRY_HINT)

# Default hint text for the zero-extraction retry: nudges the model past the failure modes
# that most often produce a spuriously empty extraction (already-fixed decimal-comma and
# non-English cases still worth stating for the model), without leaking any secondary-model
# values (primary must reach its own conclusion — operator policy: primary wins).
_ZERO_RETRY_HINT = (
    "A prior pass of THIS paper extracted zero pharmacokinetic parameters, yet the paper is "
    "expected to contain them. Re-read every table carefully. Do not skip a row because its "
    "label is non-English, because a value uses a comma decimal mark (e.g. '0,8' = 0.8), "
    "because a cell carries a footnote marker, or because the table layout is transposed. "
    "Transcribe every numeric parameter cell you can read, verbatim."
)
_ZERO_RETRY_HINT = prompt("pk", "zero_retry_hint", _ZERO_RETRY_HINT)


@contextlib.contextmanager
def _with_retry_hint(hint: str):
    """Temporarily set the module-global transcribe retry hint for a one-shot primary re-run,
    restoring the prior value on exit (nested/exception-safe)."""
    global _RETRY_HINT
    prev = _RETRY_HINT
    _RETRY_HINT = hint or ""
    try:
        yield
    finally:
        _RETRY_HINT = prev

# JSON Schema for grammar-constrained decoding (spec Step 3: makes malformed output
# impossible for open-weight models rather than salvaging it with a regex after the fact).
_TRANSCRIBE_SCHEMA = {
    "type": "object",
    "properties": {
        "records": {
            "type": "array",
            "items": {
                "type": "object",
                "properties": {
                    "label_verbatim": {"type": "string"},
                    "value": {"type": ["number", "string", "null"]},
                    "value_expression": {"type": ["string", "null"]},
                    "unit_verbatim": {"type": "string"},
                    "uncertainty_value": {"type": ["number", "string", "null"]},
                    "uncertainty_label_verbatim": {"type": "string"},
                    "is_covariate_term": {"type": "boolean"},
                    "parent_parameter_verbatim": {"type": ["string", "null"]},
                },
                "required": ["label_verbatim"],
            },
        }
    },
    "required": ["records"],
}


# A figure legend that fits/illustrates ONE subject (or reports goodness-of-fit residues) prints
# per-individual numbers, never the model's typical values.
_ILLUSTRATIVE_CAPTION_RE = re.compile(
    r"\b(?:in|for|of)\s+(?:a|one|an?\s+single|this)\s+(?:\w+\s+){0,2}"
    r"(?:patient|subject|individual|child|volunteer)\b"
    # NOT 'typical' — a 'typical patient' figure is the MODEL's prediction, a legitimate F source
    r"|\b(?:representative|illustrative|example)\s+(?:\w+\s+){0,2}"
    r"(?:patient|subject|individual|child|profile|fit)\b"
    r"|\bgoodness of fit\b|\bsum of squared\b|\br\s*2\s*=|\bobserved data\b"
    r"|\bpredicted fit\b|\bindividual (?:fits?|profiles?|predictions?)\b"
    r"|\bspaghetti\b|\bvisual predictive check\b",
    re.IGNORECASE)


def _parse_json_records(txt: str) -> list | None:
    """Tolerant parse of a transcribe reply into a list of record dicts. Accepts a schema
    object {"records":[...]}, a bare array, or those wrapped in ``` fences / prose. Returns
    None only when nothing array-like can be recovered."""
    import json
    txt = (txt or "").strip()
    if txt.startswith("```"):
        txt = txt.strip("`").split("\n", 1)[-1]
    for candidate in (txt, ):
        try:
            obj = json.loads(candidate)
        except json.JSONDecodeError:
            obj = None
        if isinstance(obj, dict) and isinstance(obj.get("records"), list):
            return obj["records"]
        if isinstance(obj, list):
            return obj
    m = re.search(r"\"records\"\s*:\s*(\[.*\])", txt, re.DOTALL) or re.search(r"(\[.*\])", txt, re.DOTALL)
    if not m:
        return None
    try:
        return json.loads(m.group(1))
    except json.JSONDecodeError:
        return None


def _llm_region_records(region_text: str, role_hint: str, compound: str,
                        source_id: str, make_backend_fn) -> tuple[list, list]:
    if not region_text.strip() or make_backend_fn is None:
        return [], []
    prompt = (f"REGION ({role_hint}), source id {source_id}:\n\n{region_text[:6000]}\n\n"
              "Return ONLY the JSON object with a 'records' array of verbatim records.")
    try:
        # Grammar-constrained decoding (spec Step 3) — guarantees a schema-valid JSON object
        # on backends that support it; base backends embed the schema in the prompt.
        system = _TRANSCRIBE_SYSTEM + (f"\n\n{_RETRY_HINT}" if _RETRY_HINT else "")
        resp = make_backend_fn().complete_json(system, prompt, _TRANSCRIBE_SCHEMA)
    except Exception as e:
        return [], [f"LLM region {source_id}: {e}"]
    items = _parse_json_records(resp)
    if items is None:
        return [], [f"LLM region {source_id}: no JSON records returned"]
    section_context, section_role = _region_section_context(region_text)
    out = []
    for it in items if isinstance(items, list) else []:
        if not isinstance(it, dict) or not it.get("label_verbatim"):
            continue
        label = str(it.get("label_verbatim", ""))
        # The model frequently leaves unit_verbatim empty while the unit sits inside the label
        # it copied ('Clearance [ml/min] — HV'). The grammar path already recovers this via
        # _unit_from_label; this path did not, so an LLM-transcribed row lost its unit, got no
        # value_si, and the engineer defaulted it — with the number right there in the record.
        unit = str(it.get("unit_verbatim", "") or "").strip() or _unit_from_label(label)
        out.append(_rec(
            label_verbatim=label,
            value=it.get("value"),
            value_expression=it.get("value_expression"),
            unit_verbatim=unit,
            uncertainty_value=it.get("uncertainty_value"),
            uncertainty_label_verbatim=str(it.get("uncertainty_label_verbatim", "") or ""),
            compound=compound,
            is_covariate_term=bool(it.get("is_covariate_term", False)),
            parent_parameter_verbatim=it.get("parent_parameter_verbatim"),
            role_hint=role_hint,
            section_context=section_context,
            section_role=section_role,
            source=source_id,
        ))
    return out, []


# Step 5 — NONMEM control-stream parsing (deterministic).
_NM_BLOCK_RE = re.compile(r"\$([A-Z]+)")
_THETA_INIT_RE = re.compile(r"\([^)]*\)|[-+]?\d[\d.eE+-]*(?:\s+FIX)?")


def _nonmem_records(text: str, filename: str, primary_compound: str) -> tuple[list, list]:
    """Parse $THETA/$OMEGA/$SIGMA as positional verbatim lists, and $PK/$DES/$ERROR/
    $MODEL/$SUBROUTINES as verbatim code blocks. THETA(n)→meaning is NOT resolved here."""
    records, notes = [], []
    # split into (block_name, block_body) segments
    parts = _NM_BLOCK_RE.split(text)
    # parts = [pre, NAME1, body1, NAME2, body2, ...]
    segs = [(parts[i], parts[i + 1]) for i in range(1, len(parts) - 1, 2)]
    for name, body in segs:
        blk = body.strip()
        # strip a trailing next-block artifact already handled by split
        if name in ("THETA", "OMEGA", "SIGMA"):
            role = "structural" if name == "THETA" else "random_effect"
            # strip NONMEM ';' comments (units/labels) so they aren't mistaken for inits
            code = re.sub(r";[^\n]*", "", blk.split("\n\n")[0])
            inits = [t for t in _THETA_INIT_RE.findall(code)
                     if re.search(r"\d", t)]        # a real init always has a digit
            for idx, tok in enumerate(inits, start=1):
                tok = tok.strip()
                if not tok:
                    continue
                # a comment on the same line may name the compound
                comp = primary_compound
                records.append(_rec(
                    label_verbatim=f"${name}({idx})",
                    value=(tok if _PLAIN_NUM_RE.match(tok) else None),
                    value_expression=(None if _PLAIN_NUM_RE.match(tok) else tok),
                    compound=comp, role_hint=role,
                    source=f"{filename}:${name}:idx{idx}",
                ))
        elif name in ("PK", "DES", "ERROR", "PRED"):
            records.append(_rec(
                label_verbatim=f"${name} block",
                value_expression=blk[:4000],
                compound=primary_compound, role_hint="covariate",
                source=f"{filename}:${name}",
            ))
        elif name in ("SUBROUTINES", "SUBROUTINE", "MODEL"):
            records.append(_rec(
                label_verbatim=f"${name} tokens",
                value_expression=" ".join(blk.split())[:500],
                compound=primary_compound, role_hint="structural",
                source=f"{filename}:${name}",
            ))
    if not records:
        notes.append(f"no NONMEM control records parsed from {filename}")
    return records, notes


# ADVAN subroutine → (compartment topology, has-absorption depot). This is a NONMEM grammar,
# not prose: the ADVAN number fixes the structure with zero ambiguity, so a control stream is
# the single highest-confidence structure source when it ships one.
_ADVAN_TOPOLOGY = {
    1: ("1C", False), 2: ("1C", True),          # 1-cmt IV / +absorption depot
    3: ("2C", False), 4: ("2C", True),          # 2-cmt IV / +absorption depot
    11: ("3C", False), 12: ("3C", True),        # 3-cmt IV / +absorption depot
    5: ("general_linear", False), 7: ("general_linear", False),  # user-defined LINEAR system
}
# General ODE / saturable subroutines — linearity must be read from $DES, never assumed.
_ADVAN_NONLINEAR = {6, 8, 9, 10, 13, 14, 15}


def _parse_advan_trans(text: str) -> dict:
    """Deterministically read model STRUCTURE from a NONMEM $SUBROUTINES/$MODEL line.
    ADVAN# fixes the compartment topology (and whether there is an absorption depot);
    TRANS# fixes the parameterisation (TRANS≥2 → clearance CL/V/Q; TRANS1 → micro rate
    constants). ADVAN6/8/9/13… are general ODE systems whose linearity is judged from $DES.
    Depot (oral absorption) ⇒ apparent CL/F, V/F; a pure-IV model ⇒ true CL, V. Returns {}
    when no ADVAN token is present."""
    t = (text or "").upper()
    m = re.search(r"ADVAN\s*0*(\d+)", t)
    if not m:
        return {}
    advan = int(m.group(1))
    tm = re.search(r"TRANS\s*0*(\d+)", t)
    trans = int(tm.group(1)) if tm else None
    nonlinear = advan in _ADVAN_NONLINEAR
    topo, depot = _ADVAN_TOPOLOGY.get(advan, ("general_linear", False))
    if advan == 10:                              # 1-cmt Michaelis-Menten elimination
        topo, depot = "1C", False
    return {
        "advan": advan, "trans": trans, "topology": topo,
        "has_absorption": depot, "nonlinear": nonlinear,
        "param_form": "rate_constant" if trans == 1 else "clearance",
        "parameterization": "apparent" if depot else "mechanistic",
    }


def _table_fig_page(tei_root, tid: str) -> int | None:
    """Page of a TEI table from its <figure coords="page,..."> attribute, if present."""
    for fig in tei_root.findall(".//tei:figure", _TEI_NS):
        if fig.get("type") == "table" and fig.get(_XMLID) == tid:
            coords = fig.get("coords")
            if coords:
                try:
                    return int(str(coords).split(",")[0])
                except ValueError:
                    return None
    return None


# Distinctive parameter-value labels; the page with the most DISTINCT hits is the grid.
_PARAM_PAGE_TOKENS = (
    "cl/f", "vc/f", "vp/f", "cld/f", "vd/f", "q/f", "cl (", "v1", "v2", "vss",
    " ka", "tlag", "t lag", "%rse", "%cv", " rse", "estimate", "omega", "θ",
    "inter-individual", "interindividual", "residual",
)


def _locate_table_page(pdf_path: str, caption: str, coord_page: int | None) -> int | None:
    """Find the 1-based PDF page holding the located parameter table. Prefer TEI coords;
    else score each page by DISTINCT parameter-label tokens (the caption phrase alone is
    unreliable — it recurs in body references) and pick the densest page."""
    if coord_page:
        return coord_page
    phrase = re.sub(r"^\s*Table\s+[IVX0-9]+\s*\.?\s*", "", caption or "")[:45].strip().lower()
    try:
        import pdfplumber
        best_page, best_score = None, 0
        with pdfplumber.open(pdf_path) as pdf:
            for i, page in enumerate(pdf.pages, start=1):
                t = (page.extract_text() or "").lower()
                score = sum(1 for tok in _PARAM_PAGE_TOKENS if tok in t)
                if phrase and phrase in t:
                    score += 1                   # small bonus if the caption sits here too
                if score > best_score:
                    best_page, best_score = i, score
        return best_page if best_score >= 2 else None
    except Exception:
        return None


def _revise_table_page(pdf_path: str, extracted_dir: Path, stem: str, page: int,
                       backend: str, url: str, model: str) -> int:
    """Run vision table extraction on a SINGLE identified page (not the whole paper).
    Saves tables as {stem}_table_p{page}_N so the existing tables are not clobbered."""
    import shutil
    from pharmacolib.extract.tables import (
        render_pdf_pages, query_vision, parse_json_from_response, _save_table,
    )
    pages, tmp = render_pdf_pages(pdf_path)
    n = 0
    try:
        targets = [(pn, png) for pn, png in pages if pn == page] or pages[:1]
        for pn, png in targets:
            raw = query_vision(png, backend, url, model)
            try:
                data = parse_json_from_response(raw)
            except Exception:
                continue
            for k, t in enumerate(data.get("tables", []) or [], start=1):
                _save_table(t, stem, pdf_path, f"p{pn}_{k}", pn, str(extracted_dir), overwrite=True)
                n += 1
    finally:
        shutil.rmtree(tmp, ignore_errors=True)
    return n


def transcribe_paper(stem: str, tei_root, locate_manifest: dict, supplement_files: list,
                     screen_result: dict, *, extracted_dir: Path,
                     make_backend_fn=None, grobid_url: str = GROBID_DEFAULT_URL,
                     revise_fn=None) -> dict:
    """Transcribe every located region of one paper into verbatim records (see spec).
    *revise_fn(stem) -> bool*, when given, is called if the final-model table's grid is
    unusable and no clean extract.tables JSON exists — it re-runs vision table extraction
    to fill the source-extraction gap, after which the JSON is retried."""
    records: list = []
    notes: list = []
    table_evidence: list = []
    tables = _tables(tei_root)
    per_comp = locate_manifest.get("per_compound_sources") or []
    primary = screen_result.get("primary_analyte") or screen_result.get("dose_compound") or ""
    fm = locate_manifest.get("final_model_source") or {}

    # Step 5 — control-stream branch (source of truth; do not read prose tables as primary)
    if fm.get("kind") == "control_stream":
        fname = fm.get("id")
        path = next((Path(f) for f in supplement_files if Path(f).name == fname), None)
        if path is not None:
            recs, ns = _nonmem_records(_nonmem_file_text(path, grobid_url), fname, primary)
            # per-compound: keep primary tag; note the compound split is interpret()'s job
            records += recs
            notes += ns
        else:
            notes.append(f"control_stream file {fname} not found among supplements")
        # Also transcribe the paper's own final-model table (demoted to a validation target by
        # locate) as role_hint='validation' records, so interpret() can cross-check the bound
        # $THETA typical values against what the paper printed (spec Step 8).
        for tid in ((locate_manifest.get("validation_targets") or {}).get("ids") or []):
            if not isinstance(tid, str) or not _table_by_id(tables, tid):
                continue
            vrecs, vns, evidence = _read_table_records(
                tei_root, tid, [primary] if primary else [], "validation",
                extracted_dir=extracted_dir, stem=stem)
            records += vrecs
            notes += vns
            table_evidence.append(evidence)

    else:
        # Step 1/2 — final-model table, deterministic grid parse (+ extracted fallback).
        tid = fm.get("id")
        # Only a real TEI table id ('tab_N') takes the grid-parse path; a prose 'table iii'
        # pointer (kind=table_text_pointer) has no TEI grid → the recovery branch below.
        if fm.get("kind") == "table" and tid:
            comps_for_tbl = [pc["compound"] for pc in per_comp
                             if pc.get("parameter_table") == tid] or (
                                 [primary] if primary else [])
            rows = _full_rows(tei_root, tid)
            tbl_meta = _table_by_id(tables, tid) or {}
            headers = tbl_meta.get("header", [])
            recs, ns, evidence = _read_table_records(
                tei_root, tid, comps_for_tbl, "structural", extracted_dir=extracted_dir,
                stem=stem, revise_fn=revise_fn)
            records += recs
            notes += ns
            table_evidence.append(evidence)
            if not any(r.get("role_hint") == "structural" for r in recs):
                notes.append(f"final table {tid}: no supported point estimates; targeted recovery unresolved")
            # COMPANION tables. Locating one table does not mean the model lives in one table:
            # a paper splits it across tables (absorption here, clearance there) or reports its
            # base and full models as separate SUPPLEMENTARY tables (Carlsson_2018 S2/S3, which
            # the located main-text grid knows nothing about). Select the rest exactly as the
            # text-pointer path does and transcribe those too, skipping the one already read.
            _loc_label = _table_label(tbl_meta.get("caption", ""))
            extra, ns_x = _relevant_param_tables(
                extracted_dir, stem, label_hint=tbl_meta.get("caption", ""),
                compounds=(comps_for_tbl or ([primary] if primary else [])) + [
                    str(c.get("name", "")) for c in (screen_result.get("compounds") or [])],
                make_backend_fn=make_backend_fn)
            for ext2 in extra:
                title2 = str(ext2.get("title") or "")
                if _loc_label and _table_label(title2) == _loc_label:
                    continue                       # already transcribed as the located table
                if not ext2.get("rows"):
                    continue
                from .table_semantics import from_export
                table = from_export(ext2, f"{stem}_table_{ext2.get('table_index','?')}")
                recs2, ns2 = _records_from_table(table, comps_for_tbl, "structural")
                table_evidence.append({"parser_version": recs2[0]["table_parser_version"] if recs2 else None,
                                       "selected": table.id, "evidence": [table.snapshot()]})
                _stage2 = _stage_of(title2)
                if _stage2:
                    for r in recs2:
                        r["model_stage"] = _stage2
                records += recs2
                notes += ns2
                notes.append(f"companion parameter table "
                             f"{_tid_label(ext2.get('table_index'))} transcribed "
                             f"({len(recs2)} record(s)"
                             + (f", model stage '{_stage2}'" if _stage2 else "") + ")")
            notes += ns_x
        else:
            # Recovery path: locate found only a text pointer (no TEI table id). Re-extract
            # likely table page and parse extracted table JSON instead of returning no records.
            ptr = locate_manifest.get("text_pointer") or {}
            label_hint = str(ptr.get("label", "") or fm.get("id", "") or "")
            sentence = str(ptr.get("sentence", "") or "")
            # Reuse an already-extracted parameter table if a prior extract.tables pass produced
            # one ({stem}_table_N.json with rows); only re-run vision when none is usable. Without
            # this the pointer path re-visioned every paper even after a full extraction pass —
            # redundant, and (under the benchmark's symlinked extracted/) it rewrote canonical.
            ext = _best_extracted_param_table(extracted_dir, stem, label_hint=label_hint)
            if not (ext and ext.get("rows")) and revise_fn is not None:
                notes.append("no TEI final-model table id; trying text-pointer table recovery")
                revise_fn(stem, None, sentence or label_hint)
            comps_for_tbl = [pc["compound"] for pc in per_comp if pc.get("parameter_table")]
            if not comps_for_tbl:
                comps_for_tbl = [primary] if primary else []
            # The prose pointer names ONE table, but a paper often splits its final model over
            # several (absorption/elimination in one, volume/clearance in another) — transcribe
            # every table the LLM judges to carry PK parameter estimates for this compound, not
            # just the best-scoring one.
            exts, ns0 = _relevant_param_tables(
                extracted_dir, stem, label_hint=label_hint,
                compounds=(comps_for_tbl or ([primary] if primary else [])) + [
                    str(c.get("name", "")) for c in (screen_result.get("compounds") or [])],
                make_backend_fn=make_backend_fn)
            notes += ns0
            recs = []
            for ext in exts:
                from .table_semantics import from_export
                table = from_export(ext, f"{stem}_table_{ext.get('table_index','?')}")
                trecs, ns = _records_from_table(table, comps_for_tbl, "structural")
                table_evidence.append({"selected": table.id, "evidence": [table.snapshot()]})
                # A paper can split its model-building stages across TABLES rather than columns
                # (Carlsson_2018: Table S2 = base model, S3 = full model). The stage is then a
                # property of the table's caption; stamp it so interpret() can split on it —
                # otherwise both tables' 'Estimate' columns collide into one model and the base
                # estimates silently overwrite the full ones.
                _stage = _stage_of(str(ext.get("title") or ""))
                if _stage:
                    for r in trecs:
                        r["model_stage"] = _stage
                recs += trecs
                records += trecs
                notes += ns
            # GROBID commonly flattens a parameter table INTO the reference sentence (the pointer
            # sentence then carries 'V (mL) 183  K21 (h-1) 0.0423  CL S (mL/h) 5' …). When no
            # extracted grid was usable, parse those inline final-model numbers as STRUCTURAL
            # records (this is the table's own text, Results-scoped — not a literature citation).
            if not recs and sentence and re.search(r"\d", sentence):
                recs2, ns2 = _llm_region_records(
                    sentence, "structural", comps_for_tbl[0] if comps_for_tbl else primary,
                    f"{stem}:{label_hint or 'table'}_flattened", make_backend_fn)
                records += recs2
                notes += ns2
                notes.append(f"text-pointer recovery: parsed {len(recs2)} structural record(s) "
                             f"from the flattened {label_hint or 'table'} sentence")
            elif not recs:
                notes.append("text-pointer recovery found no readable extracted parameter table")

    # Covariate-equation region (footnote/text) — Step 3 LLM verbatim.
    cov = locate_manifest.get("covariate_equations") or {}
    if cov.get("kind") in ("table_footnote", "text") and cov.get("ids"):
        tid = cov["ids"][0]
        tmeta = _table_by_id(tables, tid) or {}
        region = f"{tmeta.get('caption','')}\n{tmeta.get('note','')}".strip()
        recs, ns = _llm_region_records(region, "covariate", primary,
                                       f"{tid}:footnote", make_backend_fn)
        for r in recs:
            r["is_covariate_term"] = True
        records += recs
        notes += ns

    # Bioavailability region — figure caption / text.
    ba = locate_manifest.get("bioavailability_source") or {}
    if ba.get("kind") == "figure" and ba.get("ids"):
        figs = {f["id"]: f["caption"] for f in _figures(tei_root)}
        # An ILLUSTRATIVE figure legend fits ONE example subject and prints that individual's
        # numbers plus goodness-of-fit residues (Brown_1998 Fig. 1: 'Slope and cycle functions in
        # a placebo patient … Slope = -0.31 A°C/hr … r2 = .98'). Those are per-individual, not
        # model estimates, so the caption must never be read for parameters.
        keep, skipped = [], []
        for i in ba["ids"]:
            cap = figs.get(i, "")
            (skipped if _ILLUSTRATIVE_CAPTION_RE.search(cap) else keep).append(i)
        if skipped:
            notes.append(f"skipped illustrative/example figure caption(s) {', '.join(skipped)} "
                         f"— per-individual fit, not model parameters")
        region = "\n".join(figs.get(i, "") for i in keep).strip()
        if region:
            recs, ns = _llm_region_records(region, "bioavailability", primary,
                                           f"{keep[0]}:caption", make_backend_fn)
            records += recs
            notes += ns

    # Validation targets — reported typical values in prose (Step 3), tagged validation.
    # Section-scoped: read ONLY Results/final-model (and Discussion) prose, never the
    # Introduction/Background, and drop citation sentences — those numbers cite OTHER studies
    # (Change 3c/3d). Each record is stamped with source_section so interpret() can refuse to
    # promote a value that did not come from the Results.
    vt = locate_manifest.get("validation_targets") or {}
    if vt.get("quantities"):
        # Match reported typicals by keyword AND by parameter ABBREVIATION — a Results
        # sentence like 'The CL/F was 16.0 l/h for a typical healthy subject, 7.28 l/h for
        # NYHA Class 3' names no full word ('clearance'), so the abbreviation + 'l/h' cue is
        # what surfaces the per-category typicals the C2 reconstruction needs (Van_2013).
        target_re = re.compile(
            r"half-life|t ?1/2|t½|c ?max|t ?max|\bauc\b|clearance|volume of distribution|"
            r"\bcl ?d?\s*/\s*f\b|\bv ?[cptz]?\s*/\s*f\b|\bq ?\d?\s*/\s*f\b|\bl\s*/\s*h\b",
            re.IGNORECASE)
        sections = _body_sections(tei_root)
        if not sections:            # thin TEI (no divs): fall back to whole body, still filtered
            sections = [("", _body_text(tei_root))]
        for head_lower, text in sections:
            sec = _section_kind(head_lower)
            if sec in ("introduction", "methods"):
                continue            # never salvage parameters cited from other work
            sents = [s for s in re.split(r"(?<=[.])\s+", text)
                     if target_re.search(s) and not _is_citation_sentence(s)]
            region = " ".join(sents)[:5000]
            if not region:
                continue
            recs, ns = _llm_region_records(region, "validation", primary,
                                           f"{stem}:{sec or 'body'}_prose", make_backend_fn)
            for r in recs:
                r["source_section"] = sec or "unknown"
            records += recs
            notes += ns

    # Capture verbatim model/covariate equations stated in the paper PROSE (methods/model text) —
    # these define equation-based parameters (CL = TVCL*(WT/70)^0.75 …, VA = TVV1*(WT/70)) that no
    # table cell carries. Emitted as role_hint='model_equation' records so interpret() binds the
    # LHS to a Q-code and marks the parameter equation-defined (item: equation capture).
    eqs = _harvest_equations_from_tables(extracted_dir, stem)         # vision-table cells (best, clean)
    for _lhs, _eq in _harvest_model_equations(_tei_body_text(tei_root)).items():
        eqs.setdefault(_lhs, _eq)                                     # clean-TEI prose regex
    if not eqs:                                                       # GROBID-mangled prose → LLM
        eqs = _llm_extract_equations(_tei_all_text(tei_root),
                                     make_backend_fn if callable(make_backend_fn) else None)
    for lhs, eq in eqs.items():
        records.append({"label_verbatim": lhs, "value": None, "value_expression": eq,
                        "role_hint": "model_equation", "compound": primary,
                        "source": f"{stem}:methods_prose"})
        notes.append(f"captured model equation {lhs} = {eq}")

    # Guardrail: every record MUST have a source coordinate; drop those that don't.
    kept = []
    for r in records:
        if r.get("source"):
            kept.append(r)
        else:
            notes.append(f"dropped record without source: {r.get('label_verbatim')!r}")

    from .table_semantics import PARSER_VERSION
    return {"records": kept, "extraction_notes": notes,
            "table_parser_version": PARSER_VERSION, "table_evidence": table_evidence}


# ── abstract / prose fallback ────────────────────────────────────────────────────
# Every parameter-reading path in this module is TEI-and-table driven, so a paper with no
# full text used to reach screen (which reads the abstract happily) and then die: locate
# returned "no GROBID TEI available" and transcribe returned zero records, even though the
# abstract sitting in papers/{stem}_abstract.txt often prints CL/V/t½ outright. This reads
# those sentences with the SAME grammar-constrained extractor the TEI regions use.
#
# What comes out is a summary statistic ('mean clearance was 0.43 L/kg/h'), not a fitted
# population model, so the resulting record is stamped provenance.source = 'abstract-only'
# and flagged — a consumer can filter on it, and validate's plausibility checks still apply.
ABSTRACT_ONLY = "abstract-only"


def _toxin_prose_kinetics(drug_dir, stem: str, out: dict, screen_result: dict,
                           make_backend_fn) -> dict:
    """Toxin only (toxin_rules A5): when the located tables gave no kinetic row, read the
    paper's own prose for one. Tanaka_1988 located an organ-weight table while the text states
    'biological half-time of 7.7 months'. The prose rows are role_hint 'validation', so interpret
    takes them only through its salvage, i.e. only when the tables produced no kinetics."""
    from pharmacolib.pk.review_params import _param_sentences
    recs = out.get("records") or []
    if any(toxin_rules.TOXIN_KW_RE.search(str(r.get("label_verbatim") or ""))
           and _num(r.get("value")) is not None for r in recs):
        return out
    txt = Path(drug_dir) / "extracted" / f"{stem}_extracted.txt"
    try:
        text = txt.read_text(encoding="utf-8", errors="ignore") if txt.is_file() else ""
    except OSError:
        text = ""
    # the Introduction cites other studies — keep the body from Results on when it is marked
    m = re.search(r"\n\s*(?:\d+\.?\s*)?results\b", text, re.I)
    body = text[m.start():] if m else text
    sentences = _param_sentences(body, kw_re=toxin_rules.TOXIN_KW_RE)
    if not sentences.strip():
        return out
    primary = screen_result.get("primary_analyte") or screen_result.get("dose_compound") or ""
    prose, notes = _llm_region_records(sentences, "validation", primary, f"{stem}:prose",
                                       make_backend_fn)
    _lab = lambda r: _norm(str(r.get("label_verbatim")).split(" — ", 1)[0])
    _rng = toxin_rules.range_records(
        sentences, compound=primary, source=f"{stem}:prose",
        already={_lab(r) for r in prose if _num(r.get("value")) is not None})
    _got = {_lab(r) for r in _rng}
    prose = [r for r in prose if _num(r.get("value")) is not None or _lab(r) not in _got] + _rng
    for r in prose:
        r["role_hint"] = "validation"
        r["unit_verbatim"] = toxin_rules.normalise_unit(r.get("unit_verbatim"))
    if not prose:
        return out
    out = dict(out)
    out["records"] = recs + prose
    out["extraction_notes"] = list(out.get("extraction_notes") or []) + [
        f"toxin: the located table(s) gave no kinetic value — {len(prose)} record(s) read from "
        f"the paper's prose"] + list(notes)
    return out


def _transcribe_from_text(drug_dir: Path, pdir: Path, stem: str, screen_result: dict,
                          make_backend_fn, *, pdf_backend: str = "grobid",
                          grobid_url: str = GROBID_DEFAULT_URL) -> dict:
    """Transcribe a paper that has no TEI from its abstract (or raw PDF text)."""
    from pharmacolib.pk.extract_full import gather_text
    from pharmacolib.pk.review_params import _param_sentences

    src = pdir / f"{stem}.pdf"
    if not src.is_file():
        src = pdir / f"{stem}_abstract.txt"
    # A paper with no PDF usually carries its abstract in {stem}_metadata.yaml — the same
    # text the screen judged it on — and only sometimes in a loose _abstract.txt. Reading the
    # .txt alone left 392 transcribe entries "no PDF or abstract text to fall back on" while
    # the metadata held a parameter-bearing abstract (carmustine Levin_1978: BCNU half-life
    # and clearance in the abstract, no full text since 1978).
    meta_abs = "" if src.is_file() else metadata_abstract(pdir, stem)
    if not src.is_file() and not meta_abs:
        return {"records": [], "extraction_notes": ["no GROBID TEI available, and no PDF or "
                                                    "abstract text to fall back on"]}
    if make_backend_fn is None:                   # deterministic replay: no LLM, no fallback
        return {"records": [], "extraction_notes": ["no GROBID TEI available (text fallback "
                                                    "needs a backend)"]}
    try:
        if meta_abs:
            text, prov = meta_abs, f"abstract in {stem}_metadata.yaml"
        else:
            text, prov = gather_text(drug_dir, stem, src, pdf_backend, grobid_url)
    except Exception as e:
        return {"records": [], "extraction_notes": [f"text fallback failed: {type(e).__name__}: {e}"]}
    # A toxin's abstract speaks toxicology ('half-lives', ke, ku, 'depuration', BCF), which
    # the drug keyword list misses (toxin_rules A1: thallium Ma_2025 kept no sentence).
    _toxin = paths.toxin_mode()
    sentences = _param_sentences(text or "", kw_re=toxin_rules.TOXIN_KW_RE if _toxin else None)
    if not sentences.strip():
        return {"records": [], "extraction_notes": [
            f"no GROBID TEI available; {prov} carries no parameter-bearing sentence"]}
    primary = screen_result.get("primary_analyte") or screen_result.get("dose_compound") or ""
    # role_hint MUST be one interpret's Path A accepts ("structural"/"covariate"/
    # "bioavailability") — anything else is dropped before a parameter is ever built. The
    # abstract provenance rides on the record's source and the entry's text_source instead.
    recs, notes = _llm_region_records(sentences, "structural", primary,
                                      f"{stem}:abstract", make_backend_fn)
    if _toxin:
        # A value printed only as a range ('half-life ranging from 3.8 to 5.7 days') — the
        # reader returns nothing for it; the midpoint is taken and the record goes to review.
        _lab = lambda r: _norm(str(r.get("label_verbatim")).split(" — ", 1)[0])
        _rng = toxin_rules.range_records(
            sentences, compound=primary, source=f"{stem}:abstract",
            already={_lab(r) for r in recs if _num(r.get("value")) is not None})
        if _rng:
            # the reader's value-less row for the same quantity gives way to the range's
            _got = {_lab(r) for r in _rng}
            recs = [r for r in recs if _num(r.get("value")) is not None
                    or _lab(r) not in _got] + _rng
        for r in recs:
            r["unit_verbatim"] = toxin_rules.normalise_unit(r.get("unit_verbatim"))
            notes = list(notes) + [f"{len(_rng)} value(s) printed only as a range — midpoint "
                                   f"taken, record routed to review"]
    return {"records": recs,
            "extraction_notes": [f"no GROBID TEI available — transcribed from {prov} "
                                 f"({len(recs)} record(s)); values are summary statistics, "
                                 f"not a fitted model"] + list(notes),
            "text_source": ABSTRACT_ONLY}


def transcribe(drug: str, located: dict, *,
               backend: str = DEFAULT_BACKEND,
               model: str | None = None,
               ollama_url: str = ollama_host(),
               grobid_url: str = GROBID_DEFAULT_URL,
               revise_on_gap: bool = True,
               vision_backend: str | None = None,
               vision_model: str | None = None,
               vision_url: str | None = None,
               force: bool = False,
               force_extract_pdf: bool = False,
               cache_suffix: str = "",
               **_) -> dict:
    """Transcribe the located regions of each paper into verbatim records. Returns
    {stem: {records, extraction_notes}} and caches to papers/_transcribev2.yaml.

    On a source-extraction gap (final-model table grid unusable and no clean extracted
    table JSON), and when *revise_on_gap*, re-runs vision table extraction for that paper
    (extract.tables --method vision) to recover the grid before falling back to the LLM."""
    drug_dir = paths.find_drug_dir(slugify(drug))
    pdir = papers_dir(drug)
    extracted_dir = drug_dir / "extracted"

    screen_cache = {}
    sp = pdir / _sfx(SCREEN_FILE, cache_suffix)
    if sp.is_file():
        screen_cache = yaml.safe_load(sp.read_text(encoding="utf-8")) or {}

    cache_path = pdir / _sfx(TRANSCRIBE_FILE, cache_suffix)
    results: dict = {}
    if cache_path.is_file():
        try:
            results = yaml.safe_load(cache_path.read_text(encoding="utf-8")) or {}
        except yaml.YAMLError:
            results = {}

    def _persist():
        pdir.mkdir(parents=True, exist_ok=True)
        cache_path.write_text(yaml.safe_dump(results, allow_unicode=True, sort_keys=False,
                                             default_flow_style=False), encoding="utf-8")

    def _mk():
        return make_backend(backend, model or DEFAULT_MODELS[backend], ollama_url)

    # Vision re-extraction fallback for a source-extraction gap. Vision needs a
    # vision-capable model, so it defaults to the transcribe backend (openai/anthropic
    # are vision-capable; for ollama it uses the vision table model).
    def _make_revise():
        if not revise_on_gap:
            return None
        from pharmacolib.extract.tables import process_pdf, OLLAMA_DEFAULT_MODEL
        vb = vision_backend or (backend if backend in ("openai", "einfracz", "anthropic", "claude") else "ollama")
        from pharmacolib.pk.agent import DEFAULT_VISION_MODELS
        # an Ollama tag means nothing to a hosted backend: fall back to that backend's default
        vm = vision_model or model or DEFAULT_VISION_MODELS.get(vb) or OLLAMA_DEFAULT_MODEL
        vu = vision_url or ollama_url

        def _revise(stem: str, tid: str | None = None, caption: str = "") -> bool:
            pdf = pdir / f"{stem}.pdf"
            if not pdf.is_file():
                _log(f"[scholarv2 transcribe] no PDF for {stem}; cannot re-extract tables",
                      flush=True)
                return False
            # Prefer targeting the ONE page the located table sits on (1 LLM call, not N).
            root = _load_tei_root(drug_dir, stem)
            coord_page = _table_fig_page(root, tid) if (root is not None and tid) else None
            page = _locate_table_page(str(pdf), caption, coord_page)
            # A whole-paper vision scan already ran on an earlier pass: its tables are on disk
            # ({stem}_table_N.json). Re-running it cost up to a quarter of an hour per paper on
            # every rerun (Dubbelboer_2025); only --force-extract-pdf repeats it.
            _prev = None if force_extract_pdf else _vision_scan_done(extracted_dir, stem)
            if _prev is not None:
                _log(f"[scholarv2 transcribe] reusing the whole-paper vision scan of {stem} "
                     f"({_prev} table(s); use --force-extract-pdf to re-extract)", flush=True)
                return _prev > 0

            def _mark_scan(n: int) -> None:
                _mark_vision_scan(extracted_dir, stem, n, backend=vb, model=vm, page=page)
            try:
                if page:
                    # Reuse a cached page-table vision extraction across runs (the stale-table
                    # clean now preserves {stem}_table_p{page}_N.json). Only --force-extract-pdf
                    # re-runs the expensive vision call.
                    cached = sorted(extracted_dir.glob(f"{stem}_table_p{page}_*.json"))
                    if cached and not force_extract_pdf:
                        _log(f"[scholarv2 transcribe] reusing {len(cached)} cached vision "
                              f"table(s) on p.{page} for {stem} "
                              f"(use --force-extract-pdf to re-extract)", flush=True)
                        return True
                    _log(f"[scholarv2 transcribe] re-extracting table on p.{page} "
                          f"(vision/{vb}) for {stem} ...", flush=True)
                    n = _revise_table_page(str(pdf), extracted_dir, stem, page, vb, vu, vm)
                    if n == 0:
                        # The text-scored page was wrong — a common failure when the real table is
                        # an IMAGE (no extractable text, so page-token scoring picks a prose page).
                        # Fall back to a whole-paper vision scan to find the image table (e.g.
                        # Brown_1998 Table III/IV on p.13, which pdfplumber sees as blank).
                        _log(f"[scholarv2 transcribe] p.{page} yielded no table for {stem} — "
                              f"scanning the whole paper (vision/{vb}) ...", flush=True)
                        n = process_pdf(str(pdf), str(extracted_dir), str(extracted_dir),
                                        method="vision", backend=vb, ollama_url=vu,
                                        ollama_model=vm, overwrite=True, clean=True)
                        _mark_scan(n)
                else:
                    _log(f"[scholarv2 transcribe] table page not identified; "
                          f"re-extracting whole paper (vision/{vb}) for {stem} ...", flush=True)
                    n = process_pdf(str(pdf), str(extracted_dir), str(extracted_dir),
                                    method="vision", backend=vb, ollama_url=vu,
                                    ollama_model=vm, overwrite=True, clean=True)
                    _mark_scan(n)
                _log(f"[scholarv2 transcribe] vision extraction produced {n} table(s)",
                      flush=True)
                return n > 0
            except Exception as e:
                _log(f"[scholarv2 transcribe] vision re-extraction failed for {stem}: {e}",
                      flush=True)
                return False
        return _revise

    revise_fn = _make_revise()

    for stem, manifest in located.items():
        if stem in results and not force:
            continue
        root = _load_tei_root(drug_dir, stem, grobid_url=grobid_url)
        if root is None:
            # No full text: read the abstract instead of giving up (provenance abstract-only).
            results[stem] = _transcribe_from_text(
                drug_dir, pdir, stem, screen_cache.get(stem, {}), _mk,
                pdf_backend="grobid", grobid_url=grobid_url)
            _persist()
            _log(f"[scholarv2 transcribe] {stem}: no TEI — "
                 f"{len(results[stem]['records'])} record(s) from text fallback", flush=True)
            continue
        # Both supplement shapes, as in extract/supplement.py and _supplement_text: Europe PMC
        # unpacks into <stem>_supplement/, a hand-imported paper leaves loose
        # <stem>_supplementary_N.pdf. These feed _find_control_stream and the transcriber, so
        # with the directory-only glob a paywalled paper's supplement was invisible here too —
        # and a paywalled paper has no PMCID, so manual import is its only route.
        supdir = pdir / f"{stem}_supplement"
        sup_files = sorted(str(f) for f in supdir.iterdir() if f.is_file()) if supdir.is_dir() else []
        sup_files += sorted(str(f) for f in pdir.glob(f"{stem}_supplementary_*") if f.is_file())
        _log(f"[scholarv2 transcribe] {stem}: starting (vision table re-extraction + "
             f"LLM region transcription) ...", flush=True)
        out = transcribe_paper(stem, root, manifest, sup_files, screen_cache.get(stem, {}),
                               extracted_dir=extracted_dir, make_backend_fn=_mk,
                               grobid_url=grobid_url, revise_fn=revise_fn)
        if paths.toxin_mode() and _mk is not None:
            out = _toxin_prose_kinetics(drug_dir, stem, out, screen_cache.get(stem, {}), _mk)
        results[stem] = out
        _persist()
        _log(f"[scholarv2 transcribe] {stem}: {len(out['records'])} record(s), "
              f"{len(out['extraction_notes'])} note(s)", flush=True)

    return {s: results[s] for s in located if s in results}


# ── 4. interpret ──────────────────────────────────────────────────────────────
#
# Assign MEANING to the verbatim transcribe() records: link labels to canonical
# parameters, canonicalize units (keeping verbatim), merge central/deviation pairs,
# classify covariate effects into a closed vocabulary, bind NONMEM THETA indices via
# the $PK code, assemble parent/metabolite topology, and run cheap internal-consistency
# pre-checks. Deterministic by default; the LLM is used only for (a) an unresolved
# label→ontology link and (b) classifying a covariate equation's FORM — never to produce
# or alter a number. Physics validation is validate()'s job.

INTERPRET_FILE = "_interpretv2.yaml"

# pk_ontology — canonical parameter vocabulary + synonym map + dimension class.
_ONTOLOGY = {
    "clearance":                    {"class": "clearance",
        "syn": ["cl/f", "cl", "cl/fm", "clf", "clearance", "cl1", "cl1/f"]},
    "central_volume":               {"class": "volume",
        "syn": ["vc/f", "vc", "v1/f", "v1", "vc/fm", "central volume", "v/f", "v"]},
    "peripheral_volume":            {"class": "volume",
        "syn": ["vp/f", "vp", "v2/f", "v2", "peripheral volume"]},
    "intercompartmental_clearance": {"class": "clearance",
        "syn": ["cld/f", "cld2/f", "cld", "q/f", "q", "intercompartmental clearance", "cl2/f", "cl2"]},
    "absorption_rate":              {"class": "rate",
        "syn": ["ka", "absorption rate", "ka/f"]},
    "lag_time":                     {"class": "time",
        "syn": ["tlag", "t lag", "alag", "lag time", "tlag1"]},
    "bioavailability":              {"class": "fraction",
        "syn": ["f", "relative oral bioavailability", "bioavailability", "relative f", "frel"]},
    "iiv":                          {"class": "variance",
        "syn": ["iiv", "inter-individual variability", "interindividual", "bsv"]},
    "iov":                          {"class": "variance",
        "syn": ["iov", "inter-occasion variability"]},
    "residual_error":               {"class": "variance",
        "syn": ["residual", "residual error", "proportional error", "additive error", "sigma"]},
}
# canonical display unit + engineer_agent factor table per dimension class
_CLASS_UNIT = {"clearance": ("L/h", "_CL_FACTORS"), "volume": ("L", "_VOL_FACTORS"),
               "rate": ("1/h", "_RATE_FACTORS"), "time": ("h", "_TIME_FACTORS"),
               "fraction": ("", None), "variance": ("", None), "other": ("", None)}
_CLASS_DIM = {"clearance": "volume/time", "volume": "volume",
              "rate": "1/time", "time": "time"}   # canonical dimension per class

# value_si is in SI BASE units, which are NOT unit_canonical: a clearance canonicalised to
# "L/h" has a value_si in m³/s, three orders of magnitude and a time base away. Nothing
# recorded which unit value_si was in, so every consumer that showed the two columns side by
# side implied the wrong one — a reader doing arithmetic on a 4.67e-06 labelled L/h is out by
# a factor of 3.6 million. This names it.
_SI_UNIT_BY_DIM = {
    "[length] ** 3 / [time]": "m3/s",     # clearance
    "[length] ** 3": "m3",                # volume
    "1 / [time]": "1/s",                  # rate constant
    "[time]": "s",                        # time, half-life, lag
    "[mass] / [length] ** 3": "kg/m3",    # concentration, Km
    "[mass] * [time] / [length] ** 3": "kg*s/m3",   # AUC
    "[time] * [mass] / [length] ** 3": "kg*s/m3",   # AUC, printed time-first ('h·mg/L')
    "[mass] / [time]": "kg/s",            # Vmax, zero-order input
    "[mass]": "kg",                       # amount, dose
}
_SI_UNIT_BY_CANON = {"L/h": "m3/s", "L": "m3", "1/h": "1/s", "h": "s"}


def si_unit(unit_dimension: str | None = None, unit_canonical: str | None = None,
            unit_verbatim: str | None = None) -> str | None:
    """The unit value_si is expressed in, or None when the parameter is dimensionless.

    Dimension first because it is what the converter actually keyed on, then the canonical
    unit, then the verbatim one — a record can carry a converted value_si while both the
    dimension and the canonical unit are empty (an older record, or one whose label the
    canonicaliser declined), and those still have a knowable SI unit.
    """
    dim = (unit_dimension or "").strip()
    if dim in _SI_UNIT_BY_DIM:
        return _SI_UNIT_BY_DIM[dim]
    canon = (unit_canonical or "").strip()
    if canon in _SI_UNIT_BY_CANON:
        return _SI_UNIT_BY_CANON[canon]

    # Verbatim units are written every way a journal allows: 'L h−1', 'L.h-1', 'ml/min/kg',
    # '1/h'. Shape is enough to place the class, which is all that is needed here.
    raw = (unit_verbatim or "").strip().lower()
    if not raw:
        return None
    vol = r"(?:l|ml|dl|cl|µl|ul|liter|litre)"
    per = r"[/.·*\s]"
    if re.search(rf"^\s*1{per}*(?:h|hr|hour|min|s|sec|d|day)\b", raw):
        return "1/s"
    has_vol = re.search(rf"\b{vol}\b", raw) is not None
    has_time = re.search(r"(h|hr|hour|min|s|sec|d|day)\b", raw) is not None
    if has_vol and has_time:
        return "m3/s"
    if has_vol:
        return "m3"
    if has_time:
        return "s"
    return None

ONTOLOGY_CSV = paths.REPO_ROOT / "data" / "inputs" / "pk_ontology" / "pk_parameters.csv"
NIL_ID = "Q100"          # explicit no-match target (the CSV's NIL row)
EQVAR_ID = "Q900"        # generic "equation variable" — assigned ONLY by the equation-variable
                         # post-pass (_apply_equation_variable_model), never by label linking;
                         # instances are keyed by (compound, EQVAR_ID, symbol)
# structural disposition parameter ids (clearances, volumes, absorption rate, lag) — a
# model needs at least one of these to be build-able; used for the prose-salvage fallback.
_DISPOSITION_IDS = {
    "Q22", "Q27", "Q23", "Q24", "Q79",          # clearances
    "Q30", "Q99", "Q69", "Q80",                 # intercompartmental clearances
    "Q61", "Q63", "Q64", "Q76", "Q290", "Q82",  # volumes
    "Q49", "Q83",                               # absorption rate, lag time
}
_UNITS_MODULE_PATH = (paths.REPO_ROOT / "third_party" / "units_normalization"
                      / "units_normalisation.py")


@functools.lru_cache(maxsize=1)
def _unit_normaliser():
    """Load the vendored unit normaliser (canonical-STRING equality, for the aggregation
    key). Dimensional validation is a SEPARATE concern handled by pint — see _unit_pint_dim.
    Returns the normalise_unit_with_split fn, or None if the module can't be loaded."""
    import importlib.util
    try:
        spec = importlib.util.spec_from_file_location("units_normalisation",
                                                      str(_UNITS_MODULE_PATH))
        mod = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(mod)
        return mod.normalise_unit_with_split
    except Exception as e:
        _log(f"[scholarv2 interpret] unit normaliser unavailable ({e}); "
              f"falling back to verbatim units", flush=True)
        return None


def _bad_canonical(s: str) -> bool:
    """A normaliser result is malformed if it is empty or leaves a stray operator token."""
    return (not s) or bool(re.search(r"\[\s*[.·*x×]\s*\]", s))


# ── Dimensional validation via pint (replaces the hand-rolled dimension algorithm) ──

@functools.lru_cache(maxsize=1)
def _ureg():
    import pint
    return pint.UnitRegistry()


# ontology `units`-column words → pint base-dimension expressions
_ONTO_WORD_RE = re.compile(
    r"mass of protein|concentration|volume|mass|time|amount|length|area", re.I)
_ONTO_WORD_TO_PINT = {
    "mass of protein": "[mass]", "concentration": "[mass]/[length]**3",
    "volume": "[length]**3", "mass": "[mass]", "time": "[time]",
    "amount": "[substance]", "length": "[length]", "area": "[length]**2"}
_DIMLESS_UNITS = {"", "%", "percent", "fraction", "ratio", "dimensionless", "iu"}


def _pint_dimensionality(expr: str):
    try:
        return _ureg().get_dimensionality(expr)
    except Exception:
        return None


def _pint_unit_expr(s: str) -> str:
    """A normalised unit string as a pint expression: a product written with a space or a
    mid-dot ('µg h/mL', 'ng·h/ml' — _norm turns '·' into a space) becomes '*'."""
    s = (s or "").replace("·", "*").strip()
    s = re.sub(r"(?<=[a-z0-9)%])\s+(?=[a-z(])", "*", s)
    return s.replace(" ", "")


def _unit_pint_dim(unit_str: str):
    """pint dimensionality of a unit instance (e.g. 'l/h' → [length]**3/[time]).
    None when unparsable. Percent/ratio/IU → dimensionless."""
    if not unit_str:
        return None
    s = _pint_unit_expr(_norm(_prenormalize_unit(unit_str)))
    # Strip a per-body-weight normalisation ('/kg', '/70kg', '/70 kg'): weight-normalised PK
    # units (ml/h/kg → clearance, l/kg → volume) are dimensionally the quantity they
    # normalise, not a [mass] error — the reference-weight multiplication recovers the
    # absolute value (engineer_agent handles it via per_kg). Without this, per-kg CL/V are
    # falsely flagged as a C5 dimension mismatch and the whole model is rejected.
    s = re.sub(r"/\s*\d*\s*kg\b", "", s).strip()
    # likewise a per-body-surface normalisation ('ml/min/m2', 'l/m²'): dimensionally the
    # quantity it normalises; _si_generic multiplies the reference surface back in
    s = _PER_M2_RE.sub("", s).strip()
    if s in _DIMLESS_UNITS:
        return _ureg().get_dimensionality("")
    return _pint_dimensionality(s)


# ── generic SI conversion (pint) — any unit whose dimension matches the ontology's ──────────
# The class tables (engineer_agent._CL_FACTORS …) only cover clearance, volume, rate and time,
# and a parameter's class comes from its ontology row: a concentration (Cmax), an exposure
# (AUC), a Michaelis-Menten Km/Vmax or a rate the linker classed 'other' got no value_si even
# when pint knew its dimension exactly (2,373 parameters in the 2026-11-03 census). This
# converts those — but ONLY when the printed unit's dimension equals the ontology dimension of
# the linked code: a unit that disagrees with its parameter is an extraction error and stays
# without an SI value (never a unit guessed from the parameter label; S6 still applies).
_PER_KG_RE = re.compile(r"/\s*(\d+(?:\.\d+)?)?\s*kg\b")
_PER_M2_RE = re.compile(r"/\s*(?:1\.73\s*)?m\s*(?:\^|\*\*)?\s*[2²]\b|/\s*m²")
# enzyme / international units: pint reads 'U' as an enzyme unit (mol/s) — not a mass or volume
_NON_PINT_UNIT_RE = re.compile(r"\b(?:iu|miu|kiu|u|mu|ku|units?|cells?|copies)\b")
REFERENCE_BSA_M2 = 1.73         # body-surface reference for a per-m² unit (stamped on the record)


def _si_generic(value, unit: str, onto_pdim, *, weight: float = 70.0,
                bsa: float = REFERENCE_BSA_M2) -> float | None:
    """SI magnitude of *value* in *unit* via pint, or None. Requires the unit's dimension
    (after removing a per-kg / per-m² normalisation) to equal *onto_pdim*."""
    v = _num(value)
    if v is None or onto_pdim is None or not str(unit or "").strip():
        return None
    s = _pint_unit_expr(_norm(_prenormalize_unit(str(unit))))
    if not s or s in _DIMLESS_UNITS or _NON_PINT_UNIT_RE.search(s):
        return None
    scale = 1.0
    m = _PER_KG_RE.search(s)
    if m:
        scale *= weight / (float(m.group(1)) if m.group(1) else 1.0)
        s = _PER_KG_RE.sub("", s, count=1)
    if _PER_M2_RE.search(s):
        scale *= bsa
        s = _PER_M2_RE.sub("", s, count=1)
    s = s.strip("/*.")
    if not s:
        return None
    try:
        q = _ureg().Quantity(v, s)
        if q.dimensionality != onto_pdim:
            return None
        return float(q.to_base_units().magnitude) * scale
    except Exception:
        return None


# Fractions bounded to [0, 1] by definition (bioavailabilities, fraction excreted/unbound/
# metabolised). Frel (Q87) and the ratio codes may exceed 1 and are only scaled, never bounded.
_BOUNDED_FRACTION_IDS = {"Q40", "Q41", "Q42", "Q43", "Q44", "Q45", "Q46"}
_PERCENT_UNITS = {"%", "percent", "per cent", "%of dose", "% of dose"}


def _fraction_si(value, unit: str, pid: str | None) -> tuple[float | None, str]:
    """(value_si, note) for a dimensionless parameter. A fraction's SI value IS the number;
    a printed percentage is divided by 100. For a bounded fraction a unit-less value in
    (1, 100] can only be a percentage (the engineer and the MATLAB emitter already read it so);
    anything still outside [0, 1] gets no SI value. note is '' or a short explanation."""
    v = _num(value)
    if v is None:
        return None, ""
    u = _norm(str(unit or "")).strip()
    if u in _PERCENT_UNITS or u.startswith("%"):
        si, note = v / 100.0, ""
    elif not u or u in ("fraction", "ratio", "dimensionless", "1", "-"):
        si, note = v, ""
    else:
        return None, f"unit {unit!r} on a dimensionless parameter"
    if pid in _BOUNDED_FRACTION_IDS:
        if si > 1.0 and not u and si <= 100.0:
            return si / 100.0, "printed without a unit and above 1 — read as a percentage"
        if not 0.0 <= si <= 1.0:
            return None, f"fraction {v!r}{(' ' + str(unit)) if unit else ''} outside [0, 1]"
    return si, note


def _ontology_pint_dim(pid: str, o: dict):
    """pint dimensionality for a parameter_id's ontology `units` template. Uses the CSV
    template when present, else infers volume/time/... for apparent PK params whose units
    cell is blank (CL/F etc.). None → dimensionless/unknown → Step-8 check skipped."""
    raw = (o["dim"].get(pid) or "").strip()
    if not raw:
        name = o["id_row"].get(pid, {}).get("parameter_name", "")
        raw = _CLASS_DIM.get(_class_from_dim("", name), "")   # e.g. clearance → volume/time
    if not raw:
        return None
    if _norm(raw) in _DIMLESS_UNITS:
        return _ureg().get_dimensionality("")
    expr = _ONTO_WORD_RE.sub(lambda m: _ONTO_WORD_TO_PINT[m.group(0).lower()], raw)
    return _pint_dimensionality(expr)


def _norm(s) -> str:
    """Normalize for matching: NFKC, lowercase, fold common unicode, collapse whitespace."""
    s = unicodedata.normalize("NFKC", str(s or "")).lower()
    s = s.replace("μ", "u").replace("–", "-").replace("−", "-").replace("·", " ")
    # 'ß' (German sharp s) is how OCR/vision reads a typeset β; no PK symbol uses it. Brown_1998's
    # 'ß (hr-1)' otherwise fell to the LLM verifier, which linked it to MRT (Q53) and the
    # record failed its dimension check.
    s = s.replace("ß", "β")
    return re.sub(r"\s+", " ", s).strip()


# A TRANSPOSED table puts the statistic in the parameter's own label ('tlag (hr) x̄' next to
# 'tlag (hr) SE'), where an upright table would use separate columns. The central-tendency marker
# is noise to strip; the DISPERSION marker means the row's value is an error, not the estimate —
# such a row must never link to the parameter (it would overwrite the estimate with its SE).
_STAT_CENTRAL_RE = re.compile(
    r"[\s(]+(?:x̄|x̅|x‾|mean|median|geometric\s*mean|gm)\s*\)?\s*$", re.IGNORECASE)
_STAT_DISPERSION_RE = re.compile(
    r"[\s(]+(?:se|sem|sd|std\.?\s*dev\.?|%?\s*cv\s*%?|%?\s*rse|iqr|range|95\s*%?\s*ci)\s*\)?\s*$",
    re.IGNORECASE)
# subscripts are INDICES ('V₁' → 'V1', 'AUC₀' → 'AUC0'), unlike superscripts (footnote markers)
_SUBSCRIPT_FOLD = str.maketrans("₀₁₂₃₄₅₆₇₈₉₋₊", "0123456789-+")


def _norm_label_token(label: str) -> str:
    """Reduce a verbatim label to its bare parameter token: drop the column suffix
    ('— Final estimate'/'— %SEM'), a trailing statistic marker ('x̄'), and any trailing unit
    parens. Strip UNICODE SUPERSCRIPT footnote markers ('Vp²/F' → 'Vp/F') — a superscript digit
    is a footnote reference, not a compartment index; a genuine second-peripheral code is written
    with a normal digit ('Vp2/F', 'V2/F'). Without this, 'Vp²/F' links to Q78 (V3/F, 2nd
    peripheral) instead of Q82 (V2/F), collapsing the model to 1C and breaking the half-life
    (Van_2013). Subscripts and the infinity/arrow glyphs are folded to ASCII so a typeset label
    reaches its ontology synonym ('AUC₀→∞' → 'AUC0-inf' → Q17, not NIL).

    Returns '' for a dispersion row (…SE / …SD / …%CV), which the caller links to NIL."""
    s = label.split(" — ")[0]
    if _STAT_DISPERSION_RE.search(s):
        return ""
    s = _STAT_CENTRAL_RE.sub("", s)
    s = re.sub(r"\([^)]*\)\s*$", "", s)
    # A comma-separated trailing unit ('CL/F, liters/h', 'K tr , h Ϫ1') is the same
    # decoration as a trailing unit paren — _unit_from_label captures it, so the token must
    # lose it too, or 'k tr , h ϫ1' reaches the linker whole and goes NIL.
    if "," in s and _looks_like_unit(_prenormalize_unit(s.rsplit(",", 1)[1].strip())):
        s = s.rsplit(",", 1)[0]
    if _space_unit_tail(s):                 # 'Qe ml/min/m2' → 'Qe'
        s = s.strip().rsplit(None, 1)[0]
    s = _FOOTNOTE_SUP_RE.sub("", s)
    s = s.translate(_SUBSCRIPT_FOLD)
    for a, b in (("→", "-"), ("⟶", "-"), ("➔", "-"), ("~", "-"), ("∞", "inf")):
        s = s.replace(a, b)
    return s.strip()


def _class_from_dim(dimstr: str, name: str = "") -> str:
    """Dimension class from the ontology `units` template; infer from the name when the
    units cell is blank (e.g. CL/F=Q27 has empty units → clearance)."""
    d = _norm(dimstr).replace(" ", "")
    if d in ("volume/time", "(volume/time)"):
        return "clearance"
    if d == "volume":
        return "volume"
    if d == "1/time":
        return "rate"
    if d == "time":
        return "time"
    if d in ("", "%", "fraction", "dimensionless"):
        n = _norm(name)
        # a RATIO of two clearances/AUCs is dimensionless; 'CL_ratio' (Q31) was classed a
        # clearance by its 'cl' prefix and every ratio row then failed its dimension check
        if "ratio" in n:
            return "fraction"
        if n.startswith("cl") or "clearance" in n or n in ("q", "q/f"):
            return "clearance"
        if n.startswith("v") or "volume" in n:
            return "volume"
        if n.startswith("k") or "rate" in n:
            return "rate"
        if "lag" in n or n.startswith("t"):
            return "time"
        return "fraction"
    return "other"


@functools.lru_cache(maxsize=1)
def _load_ontology() -> dict:
    """Build by_name / by_synonym / dimension_of / id_row / APPARENT_IDS from the CSV.
    Synonyms are JSON-decoded (the cell is a JSON list, not a string)."""
    by_name: dict[str, str] = {}
    by_syn: dict[str, str] = {}
    id_row: dict[str, dict] = {}
    dim: dict[str, str] = {}
    if ONTOLOGY_CSV.is_file():
        with open(ONTOLOGY_CSV, encoding="utf-8-sig") as f:
            for r in csv.DictReader(f):
                pid = (r.get("parameter_id") or "").strip()
                if not pid:
                    continue
                id_row[pid] = r
                dim[pid] = r.get("units") or ""
                if pid == EQVAR_ID:
                    # generic equation-variable bucket: known id (kept in id_row/dim) but NEVER a
                    # label-link target — its synonyms ('model coefficient', 'reference value', …)
                    # would otherwise hijack real labels. Assigned only by the post-pass.
                    continue
                by_name.setdefault(_norm(r.get("parameter_name")), pid)
                try:
                    syns = _json.loads(r.get("parameter_synonyms") or "[]")
                except _json.JSONDecodeError:
                    syns = []
                for s in syns:
                    by_syn.setdefault(_norm(s), pid)
    apparent = {pid for pid, r in id_row.items()
                if _norm(r.get("parameter_name")).endswith("/f")
                or "apparent" in _norm(r.get("parameter_name"))}
    return {"by_name": by_name, "by_syn": by_syn, "id_row": id_row,
            "dim": dim, "apparent": apparent}


def _pk_twin_of(pid: str, o: dict) -> str | None:
    """The non-PD ontology id carrying the same parameter_name as *pid*, or None."""
    name = _norm((o["id_row"].get(pid) or {}).get("parameter_name"))
    if not name:
        return None
    for other, r in o["id_row"].items():
        if other != pid and r.get("category_id") not in _PD_CATEGORY_IDS \
                and _norm(r.get("parameter_name")) == name:
            return other
    return None


def _mk_link(pid: str, method: str, conf: float, o: dict) -> dict:
    r = o["id_row"].get(pid, {})
    return {"parameter_id": pid, "parameter_name": r.get("parameter_name", ""),
            "category_id": r.get("category_id", ""),
            "class": _class_from_dim(o["dim"].get(pid, ""), r.get("parameter_name", "")),
            "link_method": method, "link_confidence": round(conf, 2)}


# ── compartment-numbering: caption prose outranks the label ────────────────────────────
# Codes whose ONLY distinguishing feature is a compartment number. Their meaning depends on a
# numbering convention, and the convention is the paper's, not the ontology's.
_COMPARTMENT_NUMBERED_IDS = {"Q61", "Q63", "Q64", "Q77",          # V, V1, V2, V3
                             "Q76", "Q290", "Q82", "Q78",         # V/F, V1/F, V2/F, V3/F
                             "Q30", "Q69", "Q80"}                 # Q, Q/F, Q2/F
# A label that carries a compartment number: V2, V2/F, θV3/F, Q2/F, V 2 …
_NUMBERED_COMPARTMENT_RE = re.compile(r"(?<![a-z0-9])[vq]\s*[1-9](?![0-9])")


def _apparent_counterpart(pid: str, o: dict) -> str | None:
    """Q63 (V1) → Q290 (V1/F): the same compartment, bioavailability-adjusted. Derived from the
    ontology itself by name, so it stays correct as codes are added."""
    name = (o["id_row"].get(pid, {}).get("parameter_name") or "").strip()
    return o["by_name"].get(_norm(f"{name}/F")) if name and not name.endswith("/F") else None


def _compartment_caption_override(label: str, caption: str, unit: str, o: dict) -> dict | None:
    """Resolve a NUMBERED compartment symbol from the caption's prose instead of its number.

    Sinnappah_2020 reports θV2/F and θV3/F and its own footnote says 'θV2/F = apparent central
    volume; θV3/F = apparent peripheral volume' — NONMEM ADVAN numbering, where compartment 1 is
    the depot and the central compartment is 2. The ontology numbers from the central compartment
    instead (V1/F central, V2/F peripheral, V3/F second peripheral), so taking the label at face
    value shifts EVERY volume in the model out by one compartment and silently invents a third
    compartment for a two-compartment model.

    The number is a convention; the prose is not. So where a paper spells the symbol out, the
    prose wins — but only under four constraints, because caption text is otherwise a poor
    authority:

      * the label must actually carry a compartment number (nothing else is affected);
      * the label's own link must be one of the numbering-dependent codes;
      * the prose must link EXACTLY — a fuzzy or boundary hit on caption text is not evidence;
      * the prose's code must itself be a compartment code, so an unrelated sentence that happens
        to be adjacent cannot retarget the row.

    Apparentness is carried over from the LABEL, not the prose: a footnote reading 'V2 = volume of
    the central compartment' next to a 'θV2/F' label still means the APPARENT central volume, so
    the /F counterpart is substituted when the label is apparent and the prose is not.
    """
    definition = _label_definition(label, caption)
    if not definition:
        # A footnote often defines the BARE symbol while the column prints the apparent form
        # ('V2 = volume of the central compartment' against a 'θV2/F' label). Retry without the
        # typical-value prefix and the /F; apparentness is restored from the label below.
        stripped = re.sub(r"^(?:θ|theta|tv)\s*", "", str(label)).strip()
        stripped = re.sub(r"\s*/\s*f\b", "", stripped, flags=re.IGNORECASE).strip()
        if stripped and stripped != label:
            definition = _label_definition(stripped, caption)
    if not definition:
        return None
    tok = _norm(_norm_label_token(label))
    if not _NUMBERED_COMPARTMENT_RE.search(tok):
        return None
    lab_pid = o["by_name"].get(tok) or o["by_syn"].get(tok)
    if lab_pid is None:                        # θ-prefixed etc. — retry without the prefix
        folded = _norm(re.sub(r"^(?:θ|theta|tv)\s*", "", tok))
        lab_pid = o["by_name"].get(folded) or o["by_syn"].get(folded)
    if lab_pid not in _COMPARTMENT_NUMBERED_IDS:
        return None
    prose = link_parameter(definition, "", unit)          # rules only; no caption, no backend
    if prose.get("link_method") != "exact":
        return None
    pid = prose["parameter_id"]
    if pid not in _COMPARTMENT_NUMBERED_IDS:
        return None
    if "/f" in tok and pid not in o["apparent"]:
        pid = _apparent_counterpart(pid, o) or pid
    if pid == lab_pid:
        return None
    return _mk_link(pid, "caption_compartment", 0.9, o)


# A label that names only a GENERIC volume of distribution — 'Volume of distribution (l/kg)',
# 'distribution volume', 'Vd', 'V' — with nothing else in it. The LLM verifier's Vss (Q65) is
# refused for such a label (link_parameter). Deliberately narrow: steady-state volumes are
# printed in too many shapes to recognise ('Vssd', 'V₉ss', '(Vd)ss', 'VssWGTBL', 'distribution
# volume at assumed distribution equilibrium'), so a label is only judged when it is plainly
# generic.
_GENERIC_V_LABEL_RE = re.compile(
    r"(?i)^(?:apparent\s+)?(?:(?:volume\s+of\s+)?distribution(?:\s+volume)?|volume|vd?)$")
_V_GENERAL_ID = "Q61"     # V — the volume of distribution when the paper names no kind


def _generic_volume_label(label: str) -> bool:
    core = re.sub(r"\s*\([^()]*\)?\s*$", "", str(label or "")).strip()
    return bool(_GENERIC_V_LABEL_RE.match(re.sub(r"\s+", " ", core)))


# Chemical element symbols that are ANALYTE names in a toxicology paper, never parameters.
# Deliberately excludes symbols this ontology uses as parameter names in their own right —
# V (volume), F (bioavailability), Q (flow), N — since those resolve on an exact tier long
# before the guard below and excluding them keeps the guard from ever competing with a real
# parameter. Lower-cased for comparison against _norm(label).
_ELEMENT_SYMBOLS = {
    "ag", "al", "as", "au", "ba", "be", "bi", "br", "cd", "ce", "cl", "co", "cr", "cs", "cu",
    "fe", "ga", "ge", "hf", "hg", "in", "ir", "li", "mg", "mn", "mo", "na", "nb", "nd", "ni",
    "os", "pb", "pd", "pt", "rb", "re", "rh", "ru", "sb", "sc", "se", "si", "sn", "sr", "ta",
    "te", "th", "ti", "tl", "u", "v_element", "w", "zn", "zr",
}


# generic volume code → (compartment named in the label, specific code), first match wins
_BOUNDARY_COMPARTMENT = {
    "Q61": ((r"\b(?:second|2nd|deep) peripheral\b", "Q77"), (r"\bperipheral\b", "Q64"),
            (r"\bcentral\b", "Q63")),
    "Q76": ((r"\b(?:second|2nd|deep) peripheral\b", "Q78"), (r"\bperipheral\b", "Q82"),
            (r"\bcentral\b", "Q290")),
}


_RE_LINK_ID = {"iiv": "Q312", "iov": "Q313", "covariance": "Q314", "residual_error": "Q315"}
# NFKC (_norm) turns '½' into '1⁄2' with a FRACTION slash, hence [/⁄]
_HALF_LIFE_RE = re.compile(r"(?:^|[^a-z])(?:t\s*1\s*[/⁄]\s*2|t\s*½|t\s*half|half[\s-]*life|halflife)")
# an effect-site equilibration or a PD half-life is not a PK disposition half-life
_HALF_LIFE_SKIP_RE = re.compile(r"ke\s*0|keo|equilibrat|effect|onset|offset|k\s*1\s*2|k\s*2\s*1|"
                                r"response|biomarker|turnover|kout|kin\b")


def _half_life_code(tok: str) -> str | None:
    """Q-code of the half-life a normalised label names, or None when it names none."""
    t = tok or ""
    if not _HALF_LIFE_RE.search(t) or _HALF_LIFE_SKIP_RE.search(t):
        return None
    if re.search(r"\bk\s*a\b|\babs|absorption|\bk\s*01\b", t):
        return "Q95"                                 # t1/2ka
    if re.search(r"α|alpha|distribution", t):
        return "Q59"                                 # t1/2α
    if re.search(r"β|beta", t):
        return "Q60"                                 # t1/2β
    if re.search(r"γ|gamma", t):
        return "Q89"                                 # t1/2γ
    # Terminal only when nothing else qualifies the half-life: a qualifier this rule cannot
    # read ('t1/2a' — α or absorption? —, a metabolite or tissue name) is left to the linker.
    rest = _HALF_LIFE_RE.sub(" ", t)
    rest = re.sub(r"\b(?:terminal|elimination|elim|el|z|λ\s*z|lambda\s*z|plasma|serum|mean|"
                  r"apparent|of|the|phase|observed|estimated|final|typical|value|h|hr|hours?|"
                  r"min|days?|d)\b|[(),.:;\-\s\d/]", " ", rest)
    if rest.strip():
        return None
    return "Q57"                                     # t1/2z — terminal / elimination


@functools.lru_cache(maxsize=4096)
def _boundary_re(key: str):
    """The whole-token pattern of one ontology key, compiled once. The tail of `link_parameter`
    tries every key against every label; compiling per call overflowed re's 512-entry cache and
    made a table of thousands of rows (a supplement's raw data listing) run for hours."""
    return re.compile(rf"(?<![a-z0-9_/.]){re.escape(key)}(?![a-z0-9_/.])")


def link_parameter(label: str, role_hint: str = "", unit: str = "",
                   make_backend_fn=None, caption: str = "") -> dict:
    """Tiered ontology entity-link (Step 2): verbatim label → Q-code. Returns a dict with
    parameter_id/parameter_name/category_id/class/link_method/link_confidence. The caller
    retains label_verbatim. NIL → Q100.

    Exact / subscript-fold / typical-value-prefix / special-case matches are trusted and returned
    immediately. The BRITTLE tail — boundary, fuzzy, and NIL — is where per-paper regex debt
    accumulates, so when a backend is available it is handed to a context-aware LLM VERIFIER
    (label + role + unit + table *caption* + the deterministic guess + the ontology options),
    which confirms or corrects the guess. Gated on make_backend_fn: with no backend the behaviour
    is exactly the previous deterministic result, so nothing regresses."""
    o = _load_ontology()
    tok = _norm(_norm_label_token(label))
    if not tok:
        return _mk_link(NIL_ID, "nil", 0.0, o)

    # A variability / residual-error label is never a structural parameter, whatever a fuzzy
    # match or the LLM verifier would make of it. interpret() routes these rows before linking,
    # but other callers (review_params, prose salvage) link raw labels: ibuprofen Albert_1984
    # received CL = 'ERR ADD' from a review, 'Var add RE' became Km, 'ηCL2' a second Q.
    rk = _random_effect_kind(_norm(label))
    if rk:
        return _mk_link(_RE_LINK_ID[rk], "random_effect_rule", 0.95, o)
    # A half-life is a time, never the rate constant it describes: 't 1/2 beta' linked to kel
    # (Q47), 'absorption half-life' to Fab (Q40) and 't1/2,abs' to t1/2z, and each then failed
    # its dimension check. The qualifier picks the phase.
    hl = _half_life_code(tok)
    if hl:
        return _mk_link(hl, "half_life_rule", 0.95, o)

    # Compartment numbering is the paper's convention, not the ontology's, so a caption that
    # spells the symbol out outranks the number. Runs BEFORE the tier chain because a numbered
    # label matches exactly and would otherwise return early. See the helper for the guards.
    ov = _compartment_caption_override(label, caption, unit, o)
    if ov is not None:
        return ov

    # OCR/table labels often split tokens as "Cl 2 /F" or "Q 2".
    # Resolve these deterministically before generic matching so they do not
    # collapse to CL/CL/F via fuzzy/substring matching.
    if re.fullmatch(r"(?:cl|q|cld)\s*2\s*/\s*f", tok):
        return _mk_link("Q69", "special_case", 0.95, o)
    if re.fullmatch(r"(?:qp)\s*2\s*/\s*f", tok):
        return _mk_link("Q80", "special_case", 0.95, o)
    if re.fullmatch(r"(?:cl|q|cld)\s*2", tok):
        return _mk_link("Q30", "special_case", 0.95, o)
    if re.fullmatch(r"(?:cl\s*p|clp)\s*/\s*f", tok):
        return _mk_link("Q27", "special_case", 0.95, o)
    # 'VM' is the Michaelis-Menten maximum elimination RATE (mass/time), not a volume. The
    # ontology carries Vmax as Q66 but has no 'VM' synonym, so the token fell through to
    # substring matching and linked to Q61 ('V', a volume). C5 then correctly failed it on
    # dimensions — and because the parameter is structural, the failure blocked the whole
    # record: tanezumab/Jonsson_2016 lost 22 transcribed records to this single link.
    if re.fullmatch(r"v\s*m(?:ax)?", tok):
        return _mk_link("Q66", "special_case", 0.95, o)
    # 'fm1', 'fm2', 'Fm_2': the index numbers the METABOLITE, which is the parameter's compound
    # tag (compound_rows), not a different quantity — it is still a fraction metabolised.
    if re.fullmatch(r"f\s*m\s*[_,]?\s*[1-9]", tok):
        return _mk_link("Q45", "special_case", 0.95, o)

    pid = o["by_name"].get(tok) or o["by_syn"].get(tok)          # tier 1 — exact
    if pid:
        return _mk_link(pid, "exact", 1.0, o)
    # tier 1b — subscript-fold exact: labels write distribution codes with a subscript
    # underscore ('CL_d/F', 'V_p/F'); the ontology synonym is un-underscored ('CLd/F',
    # 'Vp/F'). Fold the underscore and retry EXACT so CL_d/F links to Q69, not Q22 via a
    # loose substring (the Van_2013 CL_d/F→CL mislink).
    folded = tok.replace("_", "")
    if folded != tok:
        pid = o["by_name"].get(folded) or o["by_syn"].get(folded)
        if pid:
            return _mk_link(pid, "exact", 1.0, o)
    # tier 1c — typical-value prefix fold: 'TVCL'/'POPCL'/'TYPCL' are the typical-value SYMBOL of
    # CL (the paper's NONMEM notation), not distinct parameters. Strip a leading TV/POP/TYP and
    # retry EXACT so TVCL→Q22, TVV1→Q63, TVQ→Q30 — the value is the parameter's typical value.
    tv = re.sub(r"^(?:tv|pop|typ)(?=[a-z])", "", folded)
    if tv != folded:
        pid = o["by_name"].get(tv) or o["by_syn"].get(tv)
        if pid:
            return _mk_link(pid, "tv_prefix", 0.95, o)
    # tier 1d — whitespace / alias fold: a PDF table splits a subscript off its symbol
    # ('V c', 'Q p', 'k a', 'T lag') and an inline alias rides along in parentheses
    # ('V c (=VH)'). Drop a parenthetical alias and the internal spaces, then retry EXACT.
    # Exact-only on purpose: a fold that does not hit an ontology name or synonym changes
    # nothing and falls through to the tail below, so this cannot mislink.
    ws = re.sub(r"\s*\([^)]*\)\s*", " ", folded)      # '(=vh)' alias → separator
    ws = re.sub(r"\s+", "", ws)
    if ws and ws != folded:
        pid = o["by_name"].get(ws) or o["by_syn"].get(ws)
        if pid:
            return _mk_link(pid, "space_fold", 0.95, o)
    # tier 1e — 'central' subscript: 'CLc' is the clearance FROM the central compartment, which
    # for CL and V is exactly the ontology's base code — Q22/Q61 have no separate central
    # variant, and the curated truth for Jung_2024 records CLc as Q22. Deliberately restricted
    # to those two symbols: for an intercompartmental Q the central/peripheral qualifier IS the
    # parameter's meaning, so folding 'Qc' to 'Q' would both erase that and collide with the
    # 'Qp' in the same table.
    base = re.fullmatch(r"(cl|v)\s*c", ws or folded)
    if base:
        pid = o["by_name"].get(base.group(1)) or o["by_syn"].get(base.group(1))
        if pid:
            return _mk_link(pid, "central_subscript", 0.9, o)
    # tier 1f — route qualifier: a paper that doses by several routes suffixes the route to the
    # symbol ('k apo', 'K asc', 'T lagpo', 'F oral', 'FSC' — Dubbelboer_2025). None of these
    # links as printed, so all went to the LLM verifier, which made 'k apo' an elimination
    # rate (Q47). Strip the route and retry EXACT; a stem that is not an ontology symbol
    # changes nothing.
    route = re.fullmatch(r"(.+?)(?:po|sc|iv|im|oral|subcutaneous|intravenous|intramuscular)",
                         ws or folded)
    if route:
        pid = o["by_name"].get(route.group(1)) or o["by_syn"].get(route.group(1))
        if pid:
            return _mk_link(pid, "route_fold", 0.9, o)
    # ── low-confidence tail (boundary → fuzzy → nil) — the brittle, regex-prone region ─────
    det_pid, det_method, det_conf = None, "nil", 0.0
    keyed = sorted(list(o["by_name"].items()) + list(o["by_syn"].items()),
                   key=lambda kv: len(kv[0]), reverse=True)       # tier 2 — boundary-exact
    # Word-boundary constraint: subscript/solidus qualifiers ('_','/','.') are part of the
    # code, so a key may match only when it is a WHOLE delimited token. This bans the
    # substring hijack where 'cl' matched inside 'cl_d/f' (CL ⊂ CL_d/F).
    # 'inter-compartmental' is the ontology's 'intercompartmental'; without the fold the
    # longest match inside "Inter-compartmental clearance, DM-3412 (QMET)" was 'clearance'.
    btok = re.sub(r"\binter-\s*compartment", "intercompartment", tok)
    # A subscript underscore inside a qualified label ('k_a,fasted', a vision read of
    # 'ka,fasted' — Mak_2023) bans every key by the rule above; the exact tier's fold
    # ('CL_d/F' → 'CLd/F') is retried here when the label as printed matched nothing.
    for cand in dict.fromkeys((btok, re.sub(r"(?<=[a-z])_(?=[a-z0-9])", "", btok))):
        for key, kid in keyed:
            if len(key) >= 2 and _boundary_re(key).search(cand):
                det_pid, det_method, det_conf = kid, "boundary", 0.8
                break
        if det_pid is not None:
            break
    # A descriptive label ('Volume of distribution, DM-3412 peripheral compartment (V5)')
    # matches the generic 'volume of distribution' first; the compartment it names decides.
    if det_method == "boundary" and det_pid in _BOUNDARY_COMPARTMENT:
        for pat, target in _BOUNDARY_COMPARTMENT[det_pid]:
            if re.search(pat, btok):
                # The label SAYS which compartment. Final — never handed to the LLM verifier,
                # which re-reads the paper's numeral instead: brexpiprazole Frederiksen_2023_3
                # numbers its central volume V2, and the verifier turned "…central compartment
                # (V2)" into Q64, "(V3)" into Q77 and "…DM-3412 peripheral compartment (V5)"
                # into NIL.
                return _mk_link(target, "boundary_compartment", 0.9, o)
    if det_pid is None:                                           # tier 3 — fuzzy
        m = difflib.get_close_matches(tok, list(o["by_name"]) + list(o["by_syn"]), n=1, cutoff=0.9)
        if m:
            det_pid = o["by_name"].get(m[0]) or o["by_syn"].get(m[0])
            det_method = "fuzzy"
            det_conf = difflib.SequenceMatcher(None, tok, m[0]).ratio()
    # tier 3b — CAPTION DEFINITION rescue. Only when the label itself resolved to nothing: a
    # symbol like 'θCLNR/F' defeats every tier above (θ is not a recognised typical-value
    # prefix, and the '/F' suffix breaks the word-boundary match), yet the footnote spells out
    # 'θCLNR/F = apparent nonrenal clearance', which links exactly. Without this the row was
    # dropped as NIL and a neighbouring 'θCLNR ID1' — one PATIENT's value — was taken as the
    # model's clearance instead.
    #
    # Deliberately a rescue, not an override: labels that already link (θka, θV2/F) are
    # untouched, because definition text can be semantically broader than the symbol (the
    # paper's V2/V3 numbering is not the ontology's) and re-linking them would move settled
    # results.
    definition = _label_definition(label, caption)
    if det_pid is None and definition:
        dlk = link_parameter(definition, role_hint, unit)     # no backend: rules only
        if dlk["parameter_id"] != NIL_ID:
            det_pid, det_method, det_conf = dlk["parameter_id"], "caption_definition", 0.7

    # A bare CHEMICAL ELEMENT SYMBOL is an analyte name, not a parameter. In a toxicology
    # corpus these are everywhere as column headers — a five-element PBPK paper labels columns
    # As, Cd, Cr, Ni, Pb — and the verifier will confidently match one to a parameter whose
    # symbol looks similar. Dede 2017's 'Pb' (lead) became Q411 'Pb:a', the blood:air
    # partition coefficient, at confidence 0.6, while the deterministic tiers had correctly
    # returned NIL. The guard fires ONLY where the deterministic answer is already NIL, so a
    # symbol that IS a real parameter in this ontology (V, F, CL, Q, ka) is untouched: those
    # resolve on an earlier tier and never reach here.
    if det_pid is None and _norm(label).strip() in _ELEMENT_SYMBOLS:
        return _mk_link(NIL_ID, "nil_element_symbol", 0.0, o)
    # A SAMPLE SIZE is a count of subjects, not a parameter. Brown_1998's 'Total n' = 39 was
    # linked by the verifier as an equation variable (Q900) in one dose arm and left NIL in the
    # other. Same shape as the element guard: only where the deterministic answer is NIL, and
    # never a bare 'n' (a Hill coefficient or a transit-compartment count).
    if (det_pid is None and _norm(label).strip() != "n"
            and _SAMPLE_SIZE_LABEL_RE.match(str(label or "").strip())):
        return _mk_link(NIL_ID, "nil_sample_size", 0.0, o)

    # tier 4 — context-aware LLM VERIFIER over the brittle tail (only here; exact/tv/special
    # already returned above). Confirms or corrects the deterministic guess using the caption
    # AND, when the paper defines the symbol, that definition verbatim.
    if make_backend_fn is not None:
        vpid = _llm_link_ontology(label, role_hint, unit, o, make_backend_fn,
                                  guess=det_pid, caption=caption, definition=definition)
        if vpid and vpid in o["id_row"]:
            # The UNIT is evidence the LLM does not get to overrule. Refuse a *correction*
            # whose dimension contradicts the observed unit while the deterministic guess's
            # does not: qwen3.8 rewrote 'θka (h⁻¹)' from Q49 (kabs, 1/time) to Q95 (t½,ka,
            # time), which then failed the C5 dimension check and — because one failing check
            # rejects the whole model — discarded four correct parameters with it, costing
            # 8 of that run's 10 false negatives.
            #
            # Narrow by construction: it fires only when the LLM DISAGREES with a
            # deterministic guess AND its own choice is dimensionally impossible. A model that
            # confirms the guess is untouched, a genuine correction ('t½ (h)' Q49→Q95) still
            # applies because there the unit backs the LLM, and a link the deterministic tier
            # could not make at all (det_pid is None, e.g. 'Fred'→Q87) is never blocked.
            # The unit is often printed INSIDE the label ('θka (h–1)') and not passed
            # separately; without this the veto had no unit to reason about and the LLM's
            # answer stood — which is exactly how Q95 survived into the 08-25/08-26 benchmark
            # runs even though the veto was already in place.
            _u = unit or _unit_in_label(label)
            if (det_pid and vpid != det_pid
                    and _dim_conflicts(vpid, _u, o) and not _dim_conflicts(det_pid, _u, o)):
                return _mk_link(det_pid, f"{det_method}_llm_dim_refused", det_conf, o)
            # Vss is a claim about HOW the volume was derived (at steady state), and a label
            # that does not say so does not support it. Kaye_1986's Table 2 prints only
            # "Volume of distribution (l kg-1)"; the verifier read the garbled label as Q65
            # (Vss) while the second reader linked Q61 (V), and the record lost its
            # "Reproduces paper" verdict over a link the paper never made. Without a
            # steady-state cue — a label naming only a generic volume, and no definition in
            # the caption saying otherwise — the volume is the general V (Q61), or the
            # deterministic guess when there was one.
            if vpid in _VSS_IDS and _generic_volume_label(label) and not definition:
                fb = det_pid if det_pid and det_pid not in _VSS_IDS else _V_GENERAL_ID
                return _mk_link(fb, "llm_vss_refused", 0.6, o)
            method = ("llm" if det_pid is None else
                      "llm_confirmed" if vpid == det_pid else "llm_corrected")
            return _mk_link(vpid, method, 0.6, o)
    if det_pid:
        return _mk_link(det_pid, det_method, det_conf, o)
    return _mk_link(NIL_ID, "nil", 0.0, o)


def _unit_in_label(label: str) -> str:
    """The unit a label prints in its own parentheses — 'θka (h–1)' → 'h–1'. Used only as a
    fallback when no unit was passed alongside the label; returns '' when the parenthetical is
    not unit-shaped (a compartment number, a population, a footnote marker)."""
    m = re.findall(r"\(([^()]{1,20})\)", str(label or ""))
    for cand in reversed(m):                       # the trailing parenthetical is the unit
        c = cand.strip()
        if not c or c.isdigit():
            continue
        try:
            if _unit_pint_dim(_prenormalize_unit(c)):
                return c
        except Exception:
            continue
    return ""


# pint dimension string → the vocabulary the ontology CSV uses in its `units` column.
_PINT_TO_ONTO_DIM = {
    "1 / [time]": "1/time",
    "[time]": "time",
    "[length] ** 3": "volume",
    "[length] ** 3 / [time]": "volume/time",
    "[mass] / [length] ** 3": "mass/volume",
}


def _label_definition(label: str, caption: str) -> str:
    """The paper's OWN definition of *label*, pulled from the table caption/footnote legend.

    Parameter tables routinely define their symbols in the footnote — Sinnappah_2020's reads
    'θCLNR/F = apparent nonrenal clearance; θCLR/F = apparent renal clearance; …'. That legend
    is the most authoritative statement of what a symbol means, and it is already on disk; the
    linker just never read it. Returns '' when the caption defines nothing for this label.
    """
    if not label or not caption:
        return ""
    core = re.split(r"\s+[—–-]\s+", str(label))[0]        # drop the ' — column' suffix
    core = re.sub(r"\s*\([^)]*\)\s*$", "", core).strip()   # drop a trailing unit paren
    if len(core) < 2:
        return ""
    # Captions come out of the PDF with HARD LINE WRAPS, so a definition is routinely split
    # mid-phrase: Sinnappah_2020's footnote reads 'θV3/F =apparent peripheral\nvolume'. Stopping
    # at the newline yielded 'apparent peripheral', which links to nothing, and the definition
    # was silently lost — while its neighbour θV2/F, which happened not to wrap, resolved fine.
    # Flatten first, then end the definition at a ';' or at the next 'symbol =' in the legend.
    flat = re.sub(r"\s+", " ", caption)
    # The symbol must START a legend entry, not sit INSIDE a longer one: without the lookbehind,
    # core='V2' matches the 'V2 =' inside Sinnappah_2020's 'ωV2 = between subject variability of
    # the central volume', and the variability's description comes back as the volume's own
    # definition. Greek dispersion prefixes and alphanumerics all disqualify a match.
    m = re.search(rf"(?<![A-Za-z0-9\u03c9\u03c3\u03b7\u03b8%]){re.escape(core)}\s*=\s*(.+?)"
                  rf"(?=\s*;|\s+\S{{1,24}}\s*=|$)", flat)
    if m:
        return m.group(1).strip()
    # An abbreviation legend without '=': 'k3 first-order absorption rate constant; tlag …'
    # (Van_2013), the symbol starting an entry after '.', ';' or ':'. A vision read prints the
    # symbol with a subscript underscore ('k_3'), the legend without.
    for c in dict.fromkeys([core, core.replace("_", "")]):
        m = re.search(rf"(?:^|[.;:]\s+){re.escape(c)}[,:]?\s+([a-z][^;.=]{{3,80}})", flat)
        if m:
            return m.group(1).strip()
    return ""


def _legend_snippet(label: str, legend: str, context: str) -> str:
    """The legend entry that defines *label*, when the linker's short caption context lost it
    (the 700-character table context ends before Van_2013's 'k3 first-order absorption rate
    constant'). '' when the context already holds it or the legend does not define it."""
    d = _label_definition(label, legend)
    if not d or d in (context or ""):
        return ""
    core = re.sub(r"\s*\([^)]*\)\s*$", "", re.split(r"\s+[—–-]\s+", str(label))[0]).strip()
    return f"{core.replace('_', '')} {d}"


_GREEK_LATIN = {"α": "a", "β": "b", "γ": "g", "δ": "d", "κ": "k", "ε": "e"}


def _legend_entry(symbol: str, caption: str) -> str:
    """A footnote legend's definition of a one-letter symbol, in either 'X = def' or the
    abbreviation-list form 'X, def;'. A PDF read turns Nikolaidis_2026's legend symbol 'a'
    ('a, residual error model parameter') into the table's 'α', so a Greek letter is also
    looked up by its Latin twin."""
    flat = re.sub(r"\s+", " ", caption or "")
    sym = str(symbol or "").strip()
    if not flat or not sym:
        return ""
    for s_ in dict.fromkeys([sym, _GREEK_LATIN.get(sym, sym)]):
        m = re.search(rf"(?:^|[;:.]\s*)(?:Abbreviations?:\s*)?{re.escape(s_)}\s*[,=]\s*([^;]+)", flat)
        if m:
            return m.group(1).strip()
    return ""


def _beta_effect(label: str, caption: str) -> tuple[str, str] | None:
    """('V/F', 'exercise session A') for 'βV/Fexercise session A' — a β glued to a parameter
    symbol and followed by a level is that parameter's covariate effect (Nikolaidis_2026:
    'β, effect of exercise'). Unmatched, the row went to the LLM verifier, which made it a
    peripheral volume of −0.37 L and rejected the final model. A bare 'β (h⁻¹)' (elimination
    rate) has nothing glued to it and is untouched; a legend that defines β as something
    other than an effect vetoes the reading."""
    core = re.split(r"\s+[—–]\s+", str(label or ""))[0].strip()
    m = re.match(r"^(?:β|ß|beta)\s*(\S.*)$", core)
    if not m:
        return None
    legend = _legend_entry("β", caption)
    if legend and not re.search(r"effect|covariate|coefficient|shift", legend, re.I):
        return None
    rest = m.group(1)
    for i in range(len(rest) - 1, 0, -1):
        head, tail = rest[:i].strip(), rest[i:].strip(" _-:,")
        if not head or not re.search(r"[A-Za-z]{2}", tail) or re.match(r"^\(", tail):
            continue
        lk = link_parameter(head)
        if lk["parameter_id"] != NIL_ID and lk["link_method"] in (
                "exact", "space_fold", "tv_prefix", "route_fold", "special_case"):
            return head, tail
    return None


def _dim_conflicts(pid: str, unit: str, o: dict) -> bool:
    """True only when *pid*'s ontology dimension is KNOWN and CONTRADICTS the observed unit.

    Unknown on either side is not a conflict — most ontology rows carry no dimension, and a
    blank or unparseable unit says nothing. This is deliberately one-directional evidence:
    it can refuse a link, never propose one.
    """
    onto = _norm(o["dim"].get(pid, "")).replace(" ", "")
    if not onto:
        return False
    # interpret passes the unit as 'h-1 (dimension: 1 / [time])' — the annotation is for the
    # LLM. pint cannot parse that string, so the veto saw "unknown" and never fired: qwen3.8's
    # Q49→Q95 rewrite of 'θka (h-1)' went through as llm_corrected (metformin Nikolaidis_2026,
    # 2026-09-16), exactly the case the veto below was written for.
    unit = re.sub(r"\s*\(dimension:[^)]*\)\s*$", "", str(unit or ""))
    try:
        pdim = _unit_pint_dim(unit)
    except Exception:
        return False
    obs = _PINT_TO_ONTO_DIM.get(str(pdim)) if pdim is not None else None
    return bool(obs) and obs != onto


def _llm_link_ontology(label: str, role_hint: str, unit: str, o: dict,
                       make_backend_fn, guess: str | None = None, caption: str = "",
                       definition: str = "") -> str | None:
    """Bounded, context-aware LLM verify/link: choose ONE ontology id (or Q100), given the label,
    role, unit, the located table *caption*, and the deterministic *guess* to confirm or correct.
    Value-free, never free-form — only an id from the list is accepted."""
    opts = "; ".join(f"{pid}={r.get('parameter_name','')}" for pid, r in o["id_row"].items())
    guess_txt = (f"\ndeterministic guess (confirm if correct, else correct it): {guess}"
                 f" = {o['id_row'].get(guess, {}).get('parameter_name', '')}" if guess else "")
    cap_txt = f"\ntable caption/context: {caption[:400]}" if caption else ""
    # The paper's own words for THIS symbol, lifted out of the legend rather than left for the
    # model to find inside a truncated caption — it is the highest-signal evidence available,
    # and it is what distinguishes 'θCLNR/F = apparent nonrenal clearance' from the adjacent
    # 'θCLNR ID1 = the fractional effect on clearance for patient ID 1'.
    def_txt = f"\nthe paper defines this label as: {definition[:200]}" if definition else ""
    try:
        resp = make_backend_fn().complete(
            "You map a pharmacokinetic parameter label to ONE ontology id, using the table "
            "caption and the parameter's role/unit as context. The label may be non-English "
            "(e.g. German 'Halbwertszeit'=half-life, 'Verteilungsvolumen'=volume of distribution) "
            "or use paper-specific notation — recognize it regardless. A deterministic guess is "
            "given; keep it if right, correct it if the caption/unit shows otherwise. "
            "Answer with exactly one id from the list, or Q100 if none fits. No other text.",
            f"Label: {label}\nrole: {role_hint}\nunit: {unit}{def_txt}{cap_txt}{guess_txt}\n"
            f"Options: {opts}")
    except Exception:
        return None
    m = re.search(r"\bQ\d+\b", resp or "")
    return m.group(0) if (m and m.group(0) in o["id_row"]) else None


def _llm_classify_structure(caption: str, headers: list, param_names: list,
                            make_backend_fn) -> dict | None:
    """#2 — one bounded LLM call per paper: classify the model STRUCTURE from the table caption +
    headers + the parameter names present. Returns {compartment_count:int, parameterization:
    'clearance'|'rate_constant'|'mixed'|'unknown'} or None. Advisory only — the caller flags a
    disagreement with the deterministic result, never overwrites it (LLM proposes, deterministic
    disposes)."""
    if make_backend_fn is None:
        return None
    ctx = (f"caption: {caption[:400]}\nheaders: {', '.join(str(h) for h in headers)[:200]}\n"
           f"parameters: {', '.join(str(n) for n in param_names)[:200]}")
    try:
        resp = make_backend_fn().complete(
            "You classify a population-PK model's STRUCTURE from its parameter table. Report the "
            "number of disposition COMPARTMENTS (1, 2 or 3) and whether it is parameterized in "
            "CLEARANCES (CL, V, Q) or first-order RATE CONSTANTS (ke, k12, k21) or MIXED. "
            "Answer EXACTLY as 'compartments=<n>; parameterization=<clearance|rate_constant|mixed>'. "
            "No other text.", ctx)
    except Exception:
        return None
    if not resp:
        return None
    mc = re.search(r"compartments\s*=\s*([123])", resp, re.IGNORECASE)
    mp = re.search(r"parameterization\s*=\s*(clearance|rate_constant|mixed)", resp, re.IGNORECASE)
    if not mc:
        return None
    return {"compartment_count": int(mc.group(1)),
            "parameterization": (mp.group(1).lower() if mp else "unknown")}


def _llm_column_roles(cols: list, caption: str, make_backend_fn) -> dict:
    """#3 — classify each parameter-table COLUMN header (once per paper) as estimate | rse | ci |
    population | other, from the whole set + caption. Returns {col_lower: role}. Empty when no backend, so the
    caller falls back to the deterministic _is_rse_col/_is_interval_col regexes (no regression).
    This is the structural fix for column-attribution leaks (an RSE/CI column read as the value or
    leaking into a unit) that the per-column regexes chase after the fact."""
    if make_backend_fn is None or not cols:
        return {}
    try:
        resp = make_backend_fn().complete(
            "Classify each parameter-table COLUMN header as exactly one role: 'estimate' (the "
            "reported point value), 'rse' (relative standard error / SE / SEM / CV / %RSE), 'ci' "
            "(confidence interval / range / SD / IQR / percentile bounds), 'population' (the "
            "column is a STRATUM, not a statistic — a treatment arm, dose group, cohort, or "
            "model stage such as 'ibu05', 'base', 'final'; its cells ARE point values for that "
            "stratum), or 'other'. Use the caption for context. Reply one line per column as "
            "'header = role'. No other text.",
            f"caption: {caption[:300]}\ncolumns:\n" + "\n".join(str(c) for c in cols))
    except Exception:
        return {}
    out = {}
    for line in (resp or "").splitlines():
        m = re.match(r"\s*(.+?)\s*=\s*(estimate|rse|ci|population|other)\s*$", line, re.IGNORECASE)
        if m:
            out[m.group(1).strip().lower()] = m.group(2).lower()
    return out


# unicode superscript exponent digits/signs → ASCII, so 'h⁻¹' folds the same as 'h-1'
_SUPERSCRIPT_MAP = str.maketrans("⁰¹²³⁴⁵⁶⁷⁸⁹⁻⁺", "0123456789-+")


_BODY_SIZE_REF_RE = re.compile(
    r"\s*(?:/|\bper\b)\s*\d+(?:\.\d+)?\s*kg\s*(?:lbw|lbm|ffm|ibw|nfm|fat[- ]?free mass|lean body (?:weight|mass))\b")


_UNIT_ESCAPES = re.compile(r"\\(?:xa0|u00a0|u202f|u2009|u2005)", re.I)
_UNIT_BODY_WORDS = re.compile(
    r"(/\s*(?:\d+(?:\.\d+)?\s*)?kg)\s*(?:body\s*weight|body\s*wt|bodyweight|bwt|bw)\b")


def _fold_unit_markup(x: str) -> str:
    """The wrappers a transcription puts around a unit, folded before any unit rule reads it:
    HTML (`h<sup>-1</sup>`, `L/h/m<sup>2</sup>`), escapes the model wrote as text (`ng\\xa0ml`),
    a bullet product dot (`ng•h/mL`), `cc` (= mL), a full stop closing a word (`cc. per min.`),
    `per` between two unit words (`ml per min` → `ml/min`; the reference-weight 'per 70 kg'
    forms are rewritten by `_prenormalize_unit` below, which sees them first), `kilogram` and
    a body-weight tag (`mg/kg body weight`, `l/kg bwt` → `/kg`), and a 24-hour divisor
    (`mg/24hr` → `mg/day`). Each rewrite is to a spelling the canonicaliser already reads; a
    string that still does not parse stays an honest `unparsed`."""
    x = re.sub(r"</?su[pb]>", "", x or "", flags=re.I)
    x = re.sub(r"</?[a-z][^>]{0,20}>", "", x, flags=re.I)
    x = _UNIT_ESCAPES.sub(" ", x).replace("\u00a0", " ").replace("\u202f", " ").replace("\u2009", " ")
    x = x.replace("•", "·").replace("∙", "·")
    low = x.lower()
    low = re.sub(r"\bkilograms?\b", "kg", low)
    low = re.sub(r"\bgrams?\b", "g", low)
    low = re.sub(r"\bcc\b\.?", "ml", low)
    low = re.sub(r"(?<=[a-z])\.(?=\s|$)", "", low)                 # 'min.' → 'min'
    low = re.sub(r"(?<=[a-z0-9])\s+per\s+(?=[a-z])", "/", low)      # 'ml per min' → 'ml/min'
    low = _UNIT_BODY_WORDS.sub(r"\1", low)
    low = re.sub(r"/\s*24\s*(?:h|hr|hrs|hours?)\b", "/day", low)
    return low if low != x.lower() else x


def _prenormalize_unit(u: str) -> str:
    """Map OCR/vision unit corruption to the canonicalizer's keys. Handles: exponent notations
    for a rate (superscript 'h⁻¹', caret 'h^-1', paren 'h^(-1)', '**') → '1/h'; vision mojibake
    ('L h À1'→'L/h', where 'À' is a corrupted superscript-minus; '˙'/'∙'→'·'; 'µ'/'μ'→'u');
    space/mid-dot PRODUCTS with a trailing negative exponent ('L h⁻¹'→'l/h', 'µg·L⁻¹'→'ug/l');
    and per-body-weight terms ('L/h.70 kg⁻¹'→'l/h/kg'). Without this the value_si is not
    computed and the model is rejected on a unit/dimension error."""
    x = _fold_unit_markup((u or "").strip())
    # 1. character-level de-mojibake / unicode folding
    x = x.translate(_SUPERSCRIPT_MAP)                          # ⁻¹ → -1
    x = re.sub(r"[−–—‒‐‑]", "-", x)                            # unicode minus/hyphens/dashes → -
    x = x.replace("À", "-").replace("Ϫ", "-")                  # mojibake superscript-minus (L h À1, h Ϫ1)
    x = x.replace("˙", "·").replace("∙", "·").replace("⋅", "·")   # dot-above/bullet → mid-dot
    x = x.replace("µ", "u").replace("μ", "u")                  # micro-sign variants → u
    x = x.lower().strip()
    # Full unit words emitted by transcription are aliases only when they name a
    # recognized unit token. Do longest volume names first so "microliter" cannot
    # be partially reduced to "microl" by the generic "liter" rule.
    for pattern, replacement in (
        (r"\bmicro\s*lit(?:er|re)s?\b", "ul"),
        (r"\bmilli\s*lit(?:er|re)s?\b", "ml"),
        (r"\bdeci\s*lit(?:er|re)s?\b", "dl"),
        (r"\blit(?:er|re)s?\b", "l"),
        (r"\bminutes?\b", "min"),
        (r"\bseconds?\b", "s"),
        (r"\bdays?\b", "day"),
        (r"\bweeks?\b|\bwks?\b", "week"),
        (r"\bhours?\b", "h"),
    ):
        x = re.sub(pattern, replacement, x)
    # A body size and a time printed as a product after the slash are both in the denominator:
    # 'L/kg·h' is litres per kilogram per hour (amoxicillin Dubbelboer_2025), 'mL/min·kg' per
    # minute per kilogram — read left to right it became L·h/kg, a dimension error that
    # rejected the model. Only that pair: an AUC's 'µg/ml*hr' IS a product.
    _t, _b = r"(?:h|hr|hrs|min|s|d|day)", r"(?:kg|m2|m²)"
    x = re.sub(rf"/\s*({_b})\s*[·*]\s*({_t})\b", r"/\1/\2", x)
    x = re.sub(rf"/\s*({_t})\s*[·*]\s*({_b})\b", r"/\1/\2", x)
    # A few transcriptions fuse "per" into a valid volume/time/body-mass unit.
    # Expand only this recognized grammar; do not turn arbitrary words into units.
    # spaced 'L/h per 70 kg' is the same reference-weight unit as the fused form below
    x = re.sub(r"\s+per\s+((?:\d+(?:\.\d+)?)?)\s*kg\b", r"per\1kg", x)
    x = re.sub(r"\b(ul|ml|dl|l)/(min|h|day)per((?:\d+(?:\.\d+)?)?kg)\b",
               r"\1/\2/\3", x)
    reciprocal = re.fullmatch(r"per\s*(hour|hr|h|minute|min|day|d)", x)
    if reciprocal:
        denominator = reciprocal.group(1)
        x = "1/" + {"hour": "h", "hr": "h", "h": "h",
                    "minute": "min", "min": "min", "day": "day", "d": "day"}[denominator]
    # 'per cent' is a percentage; a multiplication sign 'x'/'×' between unit words is a product
    # ('L x h(-1)' read as lux·…) — make it the space the product split below expects
    x = re.sub(r"^per\s*cent$", "%", x)
    # a reference weight of a NAMED body-size measure, 'L/h/60 kg LBW', 'L/70 kg FFM': the value
    # is the typical value at that reference individual — taken as printed. Scaling by
    # weight/60 would treat the total-weight 70 kg as 60 kg of lean mass (metformin Bardin_2012)
    x = _BODY_SIZE_REF_RE.sub("", x)
    x = re.sub(r"(?<=[a-z)])\s+[x×]\s+(?=[a-z(\d])", " ", x)
    # 2. exponent decoration → bare '-1' (spaces kept for the product split below)
    x = x.replace("**", "^")
    x = re.sub(r"\^?\((-?\d+)\)", r"\1", x)                    # h^(-1)/h(-1) → h-1
    x = x.replace("^", "")                                     # h^-1 → h-1
    # 3. per-body-weight reference term → '/kg' (the dim check strips it; value_si uses per_kg)
    # The digits must follow a separator: in 'ml min-1 kg-1' the '1' before ' kg' is min's
    # exponent, and '\d*' alone took it ('ml min-/kg', unparseable).
    # A number before kg⁻¹ is the REFERENCE weight: 'L/h.70 kg⁻¹' is litres per hour per 70 kg
    # (value × weight/70), not per kilogram — reducing it to '/kg' multiplied the value by 70.
    x = re.sub(r"(?:[·.\s/]+(\d+(?:\.\d+)?)\s*|(?<=[a-z])(\d{2,}(?:\.\d+)?)\s*|[·.\s/]*)kg\s*-1",
               lambda m: f"/{m.group(1) or m.group(2) or ''}kg", x)   # 'kg-1' → /kg, '.70 kg-1' → /70kg
    # 4. product with a trailing negative-exponent token → division, requiring a REAL separator
    #    (space / mid-dot / dot) so 'l h-1'→'l/h' but 'hr-1' stays a single reciprocal token
    for _ in range(4):
        nx = re.sub(r"(\w+)\s*[·.\s]\s*([a-z]+)\s*-1", r"\1/\2", x)
        if nx == x:
            break
        x = nx
    # what is left of a space between two unit words is a PRODUCT ('µg h/mL', 'mg h l-1' after
    # the exponent fold): keep it as '*'. Deleting it glued 'ug h' into 'ugh', which nothing
    # parses (amoxicillin Lees_2015's three AUCs had no dimension). A space after a number
    # stays deleted — '70 kg' is the reference weight '70kg'.
    x = re.sub(r"(?<=[a-z)])\s+(?=[a-z(])", "*", x)
    x = x.replace(" ", "")
    m = {"h-1": "1/h", "hr-1": "1/hr", "min-1": "1/min", "day-1": "1/day", "d-1": "1/d",
         "/h/l": "l/h", "/l/h": "l/h", "/hr/l": "l/hr", "l/h/": "l/h",
         "/min/l": "l/min", "/l/min": "l/min"}
    if x in m:
        return m[x]
    # A BARE LEADING SLASH is a reciprocal written the way tables write it: '/h', '/min'. The
    # canonicaliser copes ('/h' -> [1]/[h]) but pint does not parse a leading operator, so
    # _unit_pint_dim returned None, the parameter was stamped unit_dimension_unknown and
    # value_si stayed empty — which is how allopurinol Wen_2023's kfm ('/h') reached the
    # engineer with no usable number at all.
    #
    # AFTER the table above, not before: '/l/h' and '/min/l' are already mapped there, and
    # prefixing them first turned '/l/h' into '1/l/h' and lost the match.
    if x.startswith("/") and len(x) > 1:
        return "1" + x
    # generic first-order reciprocal: a bare '<unit>-1' → '1/<unit>' (min-1→1/min, l-1→1/l)
    g = re.match(r"^([a-z]+)-1$", x)
    if g:
        return f"1/{g.group(1)}"
    return x


def canonicalize_unit(value, unit_verbatim: str, pclass: str,
                      weight: float = 70.0, pid: str | None = None
                      ) -> tuple[str, float | None, bool]:
    """(unit_canonical, value_si, ok). Keeps verbatim on failure and flags ok=False.
    value_si is the SI magnitude for validation/emission only — the reported value is
    never replaced.

    With *pid* (the linked Q-code) two more cases convert: a fraction (its value, a printed
    percentage /100, see _fraction_si) and any unit pint can read whose dimension equals the
    code's ontology dimension (_si_generic) — concentrations, AUCs, Km/Vmax, rate constants
    the class tables do not list, per-m² units. Without *pid* the behaviour is unchanged."""
    from pharmacolib.pk import engineer_agent as ea
    canon_unit, table_name = _CLASS_UNIT.get(pclass, ("", None))
    if table_name is None:                        # dimensionless (fraction/variance) or other
        if pid and pclass == "fraction":
            si, _note = _fraction_si(value, unit_verbatim, pid)
            return (unit_verbatim or canon_unit), si, si is not None or not str(value or "").strip()
        if pid and pclass == "other":
            si = _si_generic(value, unit_verbatim, _ontology_pint_dim(pid, _load_ontology()),
                             weight=weight)
            if si is not None:
                return unit_verbatim, si, True
        return (unit_verbatim or canon_unit), None, True
    try:
        v = float(value) if value is not None else None
    except (TypeError, ValueError):
        v = None
    unit_norm = _prenormalize_unit(unit_verbatim)
    # Two source-verified OCR/legacy spellings occur in clearance labels: a period in place
    # of the slash (``mL.min``) and a fused ``L min⁻¹/kg`` (``lmin-/kg``). Keep these narrow
    # and clearance-only; do not infer dimensions from a parameter label or repair arbitrary
    # strings such as ``1x/hx/kg``.
    if pclass == "clearance":
        compact = re.sub(r"\s+", "", str(unit_verbatim or "").lower())
        unit_norm = {"ml.min": "ml/min", "lmin-/kg": "l/min/kg"}.get(compact, unit_norm)
    table = getattr(ea, table_name)
    key = ea._unit_key(unit_norm)
    if pclass == "clearance":
        value_si = ea._compute_cl_si(v, unit_norm, weight, warn=False) if v is not None else None
        ok = ea._cl_recognised(unit_norm)          # table OR generic vol/time[/mass] decomposition
    elif pclass == "volume":
        value_si = (ea._convert(v, unit_norm, table, per_kg=ea._VOL_PER_KG, warn=False)
                    if v is not None else None)
        ok = ea._vol_recognised(unit_norm)
    else:
        value_si = ea._convert(v, unit_norm, table, warn=False) if v is not None else None
        ok = key in table
    if (value_si is None or not ok) and pid and v is not None:
        # a unit the class table does not list ('weeks', 'ml/min/m2', 'l/m2'): pint, gated on
        # the ontology dimension of the linked code
        si = _si_generic(v, unit_verbatim, _ontology_pint_dim(pid, _load_ontology()),
                         weight=weight)
        if si is not None:
            return canon_unit, si, True
    return (canon_unit if ok else (unit_verbatim or canon_unit)), value_si, ok


# ── covariate-label classification (closed vocabulary) ─────────────────────────

_COV_NAME_RE = re.compile(r"\b(weight|wt|body\s*weight|age|sex|gender|crcl|creatinine|"
                          r"albumin|sodium|na\b|bilirubin|race|genotype|bmi|height|"
                          r"nyha|chf|cirrhosis|child-pugh|hyponatremia|"
                          # covariate families a FULL-model table reports as bare levels
                          r"ethnicity|renal|hepatic|egfr|gfr|injection\s*site|formulation|"
                          r"food|fed|fasted|smoking|region|country|antibod\w*|ada|"
                          r"maintenance\s*dose|dose\s*level|disease\s*duration|hba1c)\b",
                          re.IGNORECASE)
# 'Family - level' as a full-model table writes it: 'Race - black', 'Renal - Severe impairment',
# 'Injection site - upper arm', 'Age 65-74 years'. The row IS the level; its value is that
# level's multiplier relative to the reference subject.
# The separator needs surrounding space: 'Sex - male' splits, 'Age 65-74 years' must not (the
# dash there is a numeric range, and splitting on it made the level read as '74 years').
_COV_LEVEL_RE = re.compile(r"^\s*(?P<fam>[A-Za-z][\w /]*?)\s+[-–—:]\s+(?P<lvl>.+?)\s*$")
# caption of a table that reports a covariate model (the other way to enter that context when the
# paper does not split base/full into separate tables)
# covariates that are CONTINUOUS — a bare row for one of these carries an exponent, not a factor
_CONTINUOUS_COV_RE = re.compile(r"\b(weight|wt|bmi|height|age|crcl|creatinine|egfr|gfr|albumin|"
                                r"bilirubin|sodium|hba1c|disease\s*duration)\b", re.IGNORECASE)
_COVARIATE_TABLE_RE = re.compile(r"covariate|full\s+(?:population\s+)?(?:pk|pharmacokinetic)\s+model",
                                 re.IGNORECASE)
# item #8: pharmacogene covariate rows (e.g. "CL/F ×1.21 for CYP3A5 expressers") — a bare gene
# symbol or CPIC phenotype-class token, not one of the demographic/organ-function names above.
_PHARMACOGENE_COV_RE = re.compile(
    r"\bCYP\d[A-Z]\d+\b|\bUGT\d[A-Z]\d+\b|\bABC[BCG]\d+\b|\bSLCO?\d[A-Z]?\d*\b|\bNR1I2\b|"
    r"\bTPMT\b|\bNUDT15\b|\bDPYD\b|\bVKORC1\b|\bNAT2\b|\bCOMT\b|\bG6PD\b|\bMT-?RNR1\b|"
    r"\b(?:PM|IM|EM|UM|RM)\b|(?:non[- ]?)?expresser|"
    r"(?:poor|intermediate|extensive|normal|ultra[- ]?rapid|rapid)[- ]?metaboliz?er",
    re.IGNORECASE)


_POWER_RATIO_RE = re.compile(r"~|\(\s*[\w%]+\s*/\s*\d+(?:\.\d+)?\s*\)")

# A row that is a covariate-model COEFFICIENT (an exponent/slope θ), e.g. 'θPNA', 'thetaGA',
# 'theta_PNA', 'θ_GA'. group(2) is the covariate the coefficient acts on (PNA, GA). These are
# paper-specific, not ontology parameters, so they were NIL-dropped — instead keep them as named
# covariate_coefficients (value → the printed number) so the covariate equation stays complete.
_THETA_COEF_RE = re.compile(r"^\s*(?:θ|theta)\s*[_-]?\s*([A-Za-z][A-Za-z0-9]*)\s*$", re.IGNORECASE)

# A verbatim covariate EQUATION worth keeping literally (a (COV/ref)^ power term, an exp(θ·…)
# form, or a TV<param> base with multiplicative/additive covariate factors). Stored as-is — never
# decomposed into operator/exponent structure (that is where mis-parsing gaps/errors creep in).
_COV_EQUATION_RE = re.compile(
    r"\(\s*[A-Za-z]\w*\s*/\s*[\d.]+\s*\)\s*(?:\^|\*\*)|exp\s*\(.*(?:θ|theta)|\bTV[A-Z]{1,4}\b")

# LHS symbol of a model/covariate equation stated in prose ("CL = TVCL*(WT/70)^0.75 ..."). Short
# identifier: a parameter symbol like CL, V, Vc, VA, Cli, Q, ka — never a full sentence.
_MODEL_EQ_LHS = r"[A-Za-zθ][A-Za-z0-9_/]{0,9}"
# lazy RHS with a sentence-boundary lookahead — stops at '. ' (period+SPACE, so decimals like
# 0.75 / 6.8 are safe), ';', newline, or end. Prevents one greedy match swallowing several
# equations stated in the same paragraph.
_MODEL_EQ_RE = re.compile(rf"(?<![A-Za-z0-9_])({_MODEL_EQ_LHS})\s*=\s*(.+?)(?=\.\s|\.$|;|\n|$)")
_EQ_STOP_RE = re.compile(r"\s+where\b|\s+in which\b|\.\s|,\s+respectively|\bwas\b|\bwere\b",
                         re.IGNORECASE)


def _demangle_equation(s: str) -> str:
    """Repair a PDF/vision-mangled equation deterministically: '×'/'·' → '*', restore the division
    slash inside a '(covariate center)' group ('(BW70)'→'(BW/70)', '(PNA6.8)'→'(PNA/6.8)'), and
    restore the exponent caret dropped after a ')' (')0.75'→')^0.75', ')θPNA'→')^θPNA'). Safe on an
    already-clean equation (idempotent-ish); only fires on the specific mangling patterns."""
    s = str(s or "").replace("×", "*").replace("·", "*").replace("−", "-")
    s = re.sub(r"\(([A-Za-zθ]+)\s*([0-9][0-9.]*)\)", r"(\1/\2)", s)      # (BW70) → (BW/70)
    s = re.sub(r"\)\s*([0-9][0-9.]*|θ[A-Za-zθ]*)", r")^\1", s)          # )0.75 → )^0.75 ; )θPNA → )^θPNA
    return s


def _harvest_equations_from_tables(extracted_dir, stem: str) -> dict:
    """Harvest model/covariate equations from the vision-extracted table JSONs ({stem}_table_*.json)
    — the most reliable source: the equation is a clean, ISOLATED cell (no trailing table value bled
    on, unlike GROBID prose). De-mangled deterministically. Returns {lhs_symbol: equation}."""
    import json as _j
    out: dict = {}
    for jf in sorted(Path(extracted_dir).glob(f"{stem}_table_*.json")):
        try:
            d = _j.loads(jf.read_text(encoding="utf-8"))
        except Exception:
            continue
        cells: list[str] = [str(d.get("footnotes") or "")]
        for row in (d.get("data") or d.get("rows") or []):
            if isinstance(row, (list, tuple)):
                cells += [str(c) for c in row]
            elif isinstance(row, dict):
                cells += [str(v) for v in row.values()]
            else:
                cells.append(str(row))
        for c in cells:
            if "=" not in c:
                continue
            lhs, _, rhs = c.partition("=")
            lhs = re.sub(r"\([^)]*\)", "", lhs).strip()               # strip a unit like (L/h)
            if not re.fullmatch(_MODEL_EQ_LHS, lhs):
                continue
            rhs = _demangle_equation(rhs).strip().rstrip(" .,")
            if len(rhs) <= 220 and _COV_EQUATION_RE.search(rhs) and _is_real_equation(rhs):
                out.setdefault(lhs, rhs)
    return out


def _is_real_equation(rhs: str) -> bool:
    """Reject truncated/garbage LLM output (e.g. 'TVC'): a real covariate equation has a
    '(covariate/center)' division group with an exponent/multiply, or an exp(θ·…) term."""
    r = str(rhs or "")
    return bool((("/" in r) and (("^" in r) or ("*" in r) or ("×" in r)))
                or re.search(r"exp\s*\(.*(?:θ|theta)", r))


def _harvest_model_equations(text: str) -> dict:
    """Scan paper prose (methods/model text + footnotes) for verbatim model/covariate equations
    of the form `PARAM = <expression with a (COV/ref)^ power, exp(θ·…), or TV<param> term>`.
    Returns {lhs_symbol: rhs_verbatim}. Verbatim only — never decomposed (interpret binds the LHS
    to a Q-code, the post-pass moves the base term to a Q900 row). First occurrence wins."""
    out: dict = {}
    for m in _MODEL_EQ_RE.finditer(str(text or "")):
        lhs = m.group(1).strip()
        rhs = _EQ_STOP_RE.split(m.group(2).strip(), 1)[0].strip().rstrip(" .,")
        if lhs.lower() in ("exp", "e", "where", "and", "or", "the", "if", "log", "ln"):
            continue
        if len(rhs) > 220 or not (_COV_EQUATION_RE.search(rhs) and _is_real_equation(rhs)):
            continue
        out.setdefault(lhs, rhs)
    return out


def _tei_body_text(root, limit: int = 20000) -> str:
    """Concatenated body-paragraph text of a parsed GROBID TEI (methods/results prose), for
    equation harvesting. '' if the root is missing or has no <p> text."""
    if root is None:
        return ""
    try:
        paras = []
        for p in root.findall(".//tei:text/tei:body//tei:p", _TEI_NS):
            t = " ".join("".join(p.itertext()).split())
            if t:
                paras.append(t)
        return "\n".join(paras)[:limit]
    except Exception:
        return ""


def _tei_all_text(root, limit: int = 40000) -> str:
    """ALL body text of a parsed TEI (paragraphs + tables + formulas), collapsed. GROBID often
    concatenates a model equation into the parameter-table region, so the clean-prose <p> view
    misses it — this fuller view feeds the LLM equation normalizer."""
    if root is None:
        return ""
    try:
        body = root.find(".//tei:text/tei:body", _TEI_NS)
        return " ".join("".join((body if body is not None else root).itertext()).split())[:limit]
    except Exception:
        return ""


# A candidate PK-model-equation blob in PDF-mangled text: an LHS symbol, '=', then a run that
# shows mangled-equation markers (× multiply, a caret, a TV<param> typical-value term, a θ
# coefficient, or a '(covariate center)' group like '(BW70)'). Detection only — the LLM cleans it.
_EQ_CANDIDATE_RE = re.compile(
    r"[A-Za-zθ]{1,10}(?:\s*\([^)]{0,14}\))?\s*=\s*[^\n=]{0,180}?"
    r"(?:×|\^|\bTV[A-Z]|θ|\([A-Za-z]{1,6}\s*[0-9])")


def _llm_extract_equations(text: str, backend_fn) -> dict:
    """Extract clean, verbatim PK model/covariate equations from PDF-mangled text via ONE gated
    LLM call. GROBID drops '/' and '^' and renders '·/×' inconsistently, and bleeds the next table
    cell onto the equation's tail — deterministic repair is unsafe, so the LLM normalizes each
    candidate blob (× → *, restore '/' inside (cov center), restore '^' before an exponent) and
    trims the trailing non-equation token. Returns {lhs: equation}. Empty without a backend."""
    if backend_fn is None:
        return {}
    cands = []
    for m in _EQ_CANDIDATE_RE.finditer(str(text or "")):
        blob = m.group(0).strip()
        if blob not in cands:
            cands.append(blob)
        if len(cands) >= 10:
            break
    if not cands:
        return {}
    listing = "\n".join(f"- {c}" for c in cands)
    try:
        resp = backend_fn().complete(
            "You normalize population-PK MODEL EQUATIONS extracted from a PDF where symbols were "
            "mangled: '×' or '·' means multiply (*), a division slash inside a '(covariate "
            "center)' group was dropped (so '(BW70)'→'(BW/70)', '(PNA6.8)'→'(PNA/6.8)'), and the "
            "exponent caret after a ')' was dropped (so ')0.75'→')^0.75', ')θPNA'→')^θPNA'). Each "
            "input line is 'LHS = mangled_RHS' possibly with a trailing table value/token bled on. "
            "For EACH line that is a real structural/covariate model equation, output one line:\n"
            "  <lhs_symbol> | <clean_RHS>\n"
            "Use * / ^ only; keep the paper's symbols (TVCL, θPNA, BW, …) verbatim; DROP any "
            "trailing token that is not part of the equation; strip units from the LHS (CLA(L/h)→"
            "CLA). If a line is NOT a model equation, skip it. Output only the pipe lines, nothing "
            "else.", listing)
    except Exception:
        return {}
    out: dict = {}
    for line in str(resp or "").splitlines():
        if "|" not in line:
            continue
        lhs, _, rhs = line.partition("|")
        lhs, rhs = lhs.strip().lstrip("-* ").strip(), rhs.strip()
        if lhs and rhs and _COV_EQUATION_RE.search(rhs) and _is_real_equation(rhs):
            out.setdefault(lhs, rhs)
    return out


# Paper-specific covariate helper variables → (meaning, inferred unit). Keyed by covariate symbol,
# NOT required in pk_ontology. Unknown symbols keep the symbol as meaning and blank (uninferred) unit.
_COVARIATE_META = {
    "bw": ("body weight", "kg"), "wt": ("body weight", "kg"), "weight": ("body weight", "kg"),
    "bodyweight": ("body weight", "kg"), "ffm": ("fat-free mass", "kg"),
    "lbm": ("lean body mass", "kg"), "pna": ("postnatal age", "days"),
    "postnatalage": ("postnatal age", "days"), "ga": ("gestational age", "weeks"),
    "gestationalage": ("gestational age", "weeks"), "pma": ("postmenstrual age", "weeks"),
    "postmenstrualage": ("postmenstrual age", "weeks"), "age": ("age", "years"),
    "crcl": ("creatinine clearance", "mL/min"), "clcr": ("creatinine clearance", "mL/min"),
    "scr": ("serum creatinine", "mg/dL"), "creatinine": ("serum creatinine", "mg/dL"),
    "egfr": ("estimated GFR", "mL/min/1.73m2"), "gfr": ("glomerular filtration rate", "mL/min"),
    "alb": ("albumin", "g/L"), "albumin": ("albumin", "g/L"), "bsa": ("body surface area", "m2"),
    "bmi": ("body mass index", "kg/m2"), "ht": ("height", "cm"), "height": ("height", "cm"),
}


def _covariate_meta(name: str) -> dict:
    """(meaning, inferred unit) for a covariate symbol — dictionary-inferred, flagged, no ontology."""
    key = re.sub(r"[^a-z0-9]", "", str(name or "").lower())
    meaning, unit = _COVARIATE_META.get(key, (str(name or ""), ""))
    d = {"meaning": meaning}
    if unit:
        d.update(unit=unit, unit_inferred=True)
    return d


def _classify_covariate_label(label: str, *, in_covariate_model: bool = False) -> dict | None:
    """Classify a covariate row/label into the closed form vocabulary from its STRUCTURE
    (values come from the transcribed number, never here). Returns None if not covariate.

    *in_covariate_model* relaxes the trigger-phrase requirement for a FULL/covariate-model table,
    where each covariate LEVEL is its own row and the value is a bare multiplier relative to the
    reference subject ('Body weight' 0.774, 'Sex - male' 1.04, 'Renal - Severe impairment' 0.920).
    Such a label carries no 'power'/'effect'/'for' phrase, so outside that context it stays
    unclassified — a bare 'Age' elsewhere is far more likely a demographics row."""
    low = label.split(" — ")[0].lower()
    cov = _COV_NAME_RE.search(low)
    cov_name = cov.group(0) if cov else ""
    gene = _PHARMACOGENE_COV_RE.search(low)
    gene_name = gene.group(0) if gene else ""
    # NONMEM tilde-power / bare-ratio notation: 'CL/F ~ (WT/70)', 'V/F (CRCL/100)' — a row
    # whose label itself states the allometric/covariate ratio (COV/reference), no "power"/
    # "exponent" word needed. Without this the label falls through to the generic structural
    # path: the exponent value gets mistaken for a typical parameter value, and the "(WT/70)"
    # text spuriously ends up copied into unit_verbatim by the transcriber (the recurring
    # "clearance unit 'wt/70' not recognised" log noise — it was never a unit at all).
    if (cov_name or gene_name) and _POWER_RATIO_RE.search(low):
        return {"form": "power", "covariate": cov_name or gene_name}
    if "power" in low or "exponent" in low:
        return {"form": "power", "covariate": cov_name or "weight"}
    if low.startswith("decrease") or low.startswith("increase") or " for " in low or "shift" in low:
        return {"form": "additive_shift", "covariate": cov_name or gene_name or "category",
                "reference_category": _cov_reference_category(low)}
    # word-boundary, not substring: 'on ' matched inside 'injecti-on- site' and returned an
    # effect row with no reference category, dropping the level ('upper arm')
    _effect_on = re.search(r"\beffect\b|\bon\b", low)
    if cov_name and _effect_on:
        return {"form": "linear_fractional", "covariate": cov_name}
    if gene_name and _effect_on:
        return {"form": "linear_fractional", "covariate": gene_name}
    # 'K apo_covariate sex "male"' (Dubbelboer_2025): the label names the parameter, says
    # 'covariate' and gives the level — a categorical coefficient on that parameter.
    _named = re.search(r"\bcovariate\b", low.replace("_", " "))
    if cov_name and _named:
        lvl = low.replace("_", " ")[cov.end():].strip(" -–—:,\"'“”‘’()")
        return {"form": "linear_fractional", "covariate": cov_name,
                "reference_category": (lvl or _cov_reference_category(low)).title()}
    if gene_name:
        # A bare pharmacogene/phenotype row with no "power"/"effect"/"on "/" for " trigger
        # phrase — e.g. a $THETA covariate-model row "CYP3A5 expresser status" with a plain
        # numeric fold-change value. Without this, such rows fall through to the generic
        # structural-parameter path, fail ontology linking (NIL), and are silently dropped —
        # the reason atazanavir/bisoprolol popPK models never carried a pharmacogene
        # covariate_effects entry even though the source table had one.
        return {"form": "linear_fractional", "covariate": gene_name,
                "reference_category": _cov_reference_category(low)}
    if in_covariate_model:
        m = _COV_LEVEL_RE.match(low)
        fam = (m.group("fam") if m else low).strip()
        lvl = (m.group("lvl") if m else "").strip()
        if _COV_NAME_RE.search(fam) or (cov_name and not m):
            name = (_COV_NAME_RE.search(fam).group(0) if _COV_NAME_RE.search(fam)
                    else cov_name).strip()
            # A BARE continuous covariate ('Body weight', with no level and no number) enters the
            # model as an exponent on the ratio to its reference — Carlsson_2018's 0.774 is the
            # allometric power on CL/F centred at 85 kg, not a multiplicative factor. A level row
            # ('Sex - male', 'Age >74 years') is the categorical factor.
            if not lvl and not re.search(r"\d", low) and _CONTINUOUS_COV_RE.search(name):
                return {"form": "power", "covariate": name}
            # No explicit separator: the level is whatever follows the family name
            # ('Age >74 years' -> '>74 years', 'Maintenance dose 0.5 mg' -> '0.5 mg').
            if not lvl:
                lvl = re.sub(re.escape(name), "", low, count=1).strip(" -–—:,")
            return {"form": "linear_fractional", "covariate": name,
                    "reference_category": (lvl or _cov_reference_category(low)).title()}
    return None


def _covariate_head(label: str) -> str:
    """The parameter a covariate-level row names before its covariate: 'V_c/F-Weight power' ->
    'V_c/F', 'fm1~PM' -> 'fm1' (Jung_2024); the label itself when it names none."""
    return re.split(r"[-–—~]|\bfor\b|[\s_]covariate\b", label, 1)[0].strip()


def _cov_symbol(label: str) -> str:
    """Stable symbol for a covariate-level Q900 row: the verbatim label slugged
    ('Renal - Severe impairment' -> 'renal_severe_impairment'). Deterministic and auditable —
    the paper's own wording, not an invented theta name."""
    s = re.sub(r"\s*—.*$", "", str(label or ""))
    s = s.replace(">", "gt ").replace("<", "lt ").replace("\u2265", "ge ").replace("\u2264", "le ")
    s = re.sub(r"[^0-9a-zA-Z.]+", "_", s.strip().lower()).strip("_")
    return s or "covariate"


def _cov_reference_category(low: str) -> str:
    # Ordered by specificity: capture the DISCRIMINATING level first. re.search returns the
    # leftmost match, so a bare 'chf' earlier in the string ('for CHF, NYHA Class 3 or 4')
    # would otherwise win and collapse NYHA 1/2 and 3/4 to the same 'Chf' identity — two
    # additive shifts on one parameter must be uniquely identifiable (the Van_2013 bug).
    for pat in (r"nyha class\s*[0-9]+(?:\s*or\s*[0-9]+)?",
                r"child-pugh[^,;]*",
                r"moderate hyponatremia|severe hyponatremia|hyponatremia",
                r"cirrhosis", r"chf"):
        m = re.search(pat, low)
        if m:
            return m.group(0).strip().title()
    return ""


def _center_for_parent(parent_canon: str, cov_name: str, texts: list[str]) -> str | None:
    """Extract a covariate reference/center (e.g. 80 in (Weight/80)) from equation strings."""
    for t in texts:
        for m in re.finditer(r"\b(?:wt|weight|age|crcl)\s*/\s*(\d+(?:\.\d+)?)", t, re.IGNORECASE):
            return m.group(1)
    return None


def _num(x):
    try:
        return float(x)
    except (TypeError, ValueError):
        return None


def _nm_param_base(s) -> str:
    """Normalise a NONMEM $PK variable name or a table label to a comparable base symbol,
    dropping the apparent '/F'/'/Fm' suffix and any '(unit)' — so a $PK 'CL' matches the
    paper's 'CL/F (l/h)'. Used only for the Step-8 theta cross-check; ambiguous pairs (V2 vs
    Vc) simply fail to match and are skipped rather than mis-flagged."""
    t = re.sub(r"\s*\([^)]*\)", "", str(s or "")).strip().lower()
    t = t.replace("/fm", "").replace("/f", "")
    return re.sub(r"[^a-z0-9]", "", t)


def _nm_theta_init(rec: dict):
    """Initial/typical estimate of a $THETA record. A NONMEM init is a bare number, or a
    '(low, init)' / '(low, init, up)' tuple (init is the middle/second number), or 'init FIX'.
    Returns the estimate as a float, or None when non-numeric."""
    v = _num(rec.get("value"))
    if v is not None:
        return v
    ex = str(rec.get("value_expression") or "")
    nums = [float(n) for n in re.findall(r"[-+]?\d*\.?\d+(?:[eE][-+]?\d+)?", ex)]
    if not nums:
        return None
    if "(" in ex and "," in ex and len(nums) >= 2:
        return nums[1]                         # (low, init[, up]) → the init is the 2nd number
    return nums[0]


def _footnote_texts_for_records(records: list[dict], extracted_dir: Path,
                                stem: str = "") -> list[str]:
    """Collect footnote/expression text usable for covariate centers: any value_expression
    strings, plus footnotes from this paper's extracted tables (the covariate center like
    (Weight/80) usually lives in a table footnote, possibly a differently-numbered export)."""
    import json
    texts = [str(r["value_expression"]) for r in records if r.get("value_expression")]
    if not stem:
        for r in records:
            m = re.match(r"([A-Za-z0-9]+_\d{4})_table_", str(r.get("source", "")))
            if m:
                stem = m.group(1)
                break
    for jf in sorted(extracted_dir.glob(f"{stem}_table_*.json")) if stem else []:
        try:
            d = json.loads(jf.read_text(encoding="utf-8"))
            if d.get("footnotes"):
                texts.append(str(d["footnotes"]))
        except Exception:
            pass
    return texts


# ── control-stream THETA binding ───────────────────────────────────────────────

_PK_ASSIGN_RE = re.compile(
    r"\b([A-Za-z]\w*)\s*=\s*([^\n;]*?THETA\((\d+)\)[^\n;]*)", re.IGNORECASE)


def _bind_theta_from_pk(pk_code: str) -> dict:
    """Bind THETA(n) → parameter name by reading $PK assignments. Returns {n: {param, expr}}.
    The FIRST THETA(n) in an assignment to NAME is treated as NAME's typical value; a second
    THETA in the same line (e.g. a (WT/80)**THETA(m)) is tagged as a covariate exponent."""
    binding: dict[int, dict] = {}
    for m in _PK_ASSIGN_RE.finditer(pk_code or ""):
        name, expr, first_idx = m.group(1), m.group(2), int(m.group(3))
        binding.setdefault(first_idx, {"param": name.upper(), "role": "typical", "expr": expr.strip()})
        for extra in re.finditer(r"THETA\((\d+)\)", expr):
            idx = int(extra.group(1))
            if idx != first_idx:
                binding.setdefault(idx, {"param": f"{name.upper()}~covariate", "role": "covariate",
                                        "expr": expr.strip()})
    return binding


def _des_is_linear(des_code: str) -> bool:
    """Heuristic: DES is linear unless it contains MM/product/time-varying terms."""
    c = (des_code or "").upper()
    if re.search(r"\bVM\b|\bKM\b|MICHAELIS", c):
        return False
    # a DADT term multiplying two amounts A(i)*A(j) → nonlinear
    if re.search(r"A\(\d+\)\s*\*\s*A\(\d+\)", c):
        return False
    return True


# ── inter-compartment topology helpers (Change 1 & 2) ─────────────────────────
# A transfer term is either a rate constant (k·A, units 1/time) or a clearance (CL·C, units
# volume/time). The engineer needs the KIND to convert (CL_edge = k·V); never coerce one to
# the other.
def _link_parameter_kind(link_class: str) -> str:
    if link_class == "clearance":
        return "clearance"
    if link_class == "rate":
        return "rate_constant"
    return "unknown"


# Prose evidence of a genuinely NONLINEAR model (saturable / product / time-varying) — the
# only thing that forces manual model classification. First-order transfers (uni- or
# bidirectional) are linear and build-able, regardless of the relation word or link count.
_NONLINEAR_KW = ("michaelis", "menten", "saturab", "vmax", "v max", "tmdd",
                 "target-mediated", "target mediated", "capacity-limited",
                 "capacity limited", "nonlinear", "non-linear", "auto-induction",
                 "autoinduction", "time-varying", "time varying")


def _prose_indicates_nonlinear(screen_result: dict, links: list) -> bool:
    blob = " ".join(
        f"{l.get('relation','')} {l.get('link_parameter','')} {l.get('kinetics','')} "
        f"{l.get('note','')}" for l in links).lower()
    blob += " " + str(screen_result.get("kinetics", "")).lower()
    return any(k in blob for k in _NONLINEAR_KW)


def _shared_parameter_constraints(parameters: list, compound_names: list) -> list:
    """A parameter tagged with ≥2 compound names was estimated shared across them (e.g. V and
    Kel equal for R- and S-enantiomers) — emit the constraint so the engineer binds ONE value
    to both compartments instead of inventing two."""
    names = [n for n in compound_names if n]
    shared = []
    for p in parameters:
        comp = str(p.get("compound", ""))
        matched = [n for n in names if n and n.lower() in comp.lower()]
        if len(matched) >= 2:
            shared.append({"param": p.get("parameter_name") or p.get("name"),
                           "parameter_id": p.get("parameter_id"), "compounds": matched})
    return shared


def _paper_table_context(extracted_dir, stem: str, limit: int = 700) -> str:
    """Concatenated title + footnotes of the paper's extracted tables — the caption context fed to
    the LLM link-verifier (#1) so an ambiguous label (e.g. 'F' under a 'bioavailability' caption)
    resolves from paper context, not a bare token."""
    import json as _j
    parts = []
    try:
        for jf in sorted(Path(extracted_dir).glob(f"{stem}_table_*.json")):
            try:
                d = _j.loads(jf.read_text(encoding="utf-8"))
            except Exception:
                continue
            t = str(d.get("title") or "").strip()
            fn = str(d.get("footnotes") or "").strip()
            if t or fn:
                parts.append(f"{t} {fn}".strip())
    except Exception:
        return ""
    return " | ".join(parts)[:limit]


def _col_of(label: str) -> str:
    return label.split(" — ", 1)[1].strip().lower() if " — " in label else ""


# A header that NAMES a point estimate, once its parenthetical annotations are stripped.
# Words that name the POINT-VALUE column. 'mean' and 'model' were added for 'Population mean
# (%CV)' and 'Final model (RSE %)' — 35 estimate values lost to the dispersion regex below —
# with 'of the mean' excluded so 'standard error of the mean' stays a dispersion column.
_EST_COL_RE = re.compile(r"\b(estimates?|typical|value|(?<!of the )mean|model)\b",
                         re.IGNORECASE)
_COL_ANNOT_RE = re.compile(r"[\(\[][^\)\]]*[\)\]]")


def _is_rse_col(col: str) -> bool:
    """A relative-standard-error / dispersion column that scales the estimate (RSE/SEM/CV/SE).

    A COMPOSITE header — 'Base Estimate (RSE%) [η-shrinkage%]' — names the estimate and merely
    annotates what else the cell carries; the cell is '71.5 (12.3) [8.1]', whose point value
    _parse_numeric_cell already splits out via _PAREN_UNC_RE. Matching the bare word 'RSE'
    inside such a header called the ESTIMATE column an RSE column, which removed it from
    _estimate_columns, left Nikolaidis_2026 with zero estimate columns, and so silently
    cancelled its base/final split — 8 parameters lost with no error anywhere.

    So an RSE verdict is withheld when an estimate word survives the annotation strip. Only the
    annotation is stripped, never the whole parenthesis-free header, so a column that is ONLY a
    dispersion marker ('SAEM %RSE', 'rse (%)', '%sem', 'cv%') is unaffected — as is
    'Final Bootstrap median (RSE%)', which names a median rather than an estimate and would
    otherwise become a spurious third model."""
    if not re.search(r"(%\s*rse|\brse\b|%\s*sem|\bsem\b|%\s*cv|\bcv\b%?|\bse\b|"
                     r"std\.?\s*err|standard\s*error)", col, re.IGNORECASE):
        return False
    return not _EST_COL_RE.search(_COL_ANNOT_RE.sub(" ", col or ""))


_DIAG_COL_RE = re.compile(r"shrink\w*|\bp[- ]?value\b|\bcond(ition)?\s*number\b|"
                          r"\bofv\b|\bdelta\s*ofv\b|\bn\b\s*$|\bnumber of (subjects|obs)",
                          re.IGNORECASE)


def _is_diag_col(col: str) -> bool:
    """A DIAGNOSTIC column — η-shrinkage, p-value, OFV, condition number, subject counts. It sits
    beside the estimate and its RSE/CI, carries a number, and is not any parameter's value. Table
    S2 of Carlsson_2018 ends in 'Shrinkage (%)': unrecognised, it overwrote CL/F's 0.0480 with
    7.9, because every column that is not CI/RSE was read as the estimate.

    A COMBINED header that names the estimate alongside its diagnostics ('parameter estimate,
    shrinkage [%] (relative standard error %)' — Keij_2023) is an estimate column: the diagnostic
    word appears, but the column still carries the value."""
    c = (col or "").strip().lower()
    # A column that IS the diagnostic (optionally with its unit) is one regardless of wording —
    # 'p-value' would otherwise be spared by the 'value' guard below.
    if re.fullmatch(r"[^a-z]*(?:%?\s*(?:η|eta)?[- ]?shrink\w*|p[- ]?value|ofv|delta\s*ofv|"
                    r"cond(?:ition)?\s*number|n|number of (?:subjects|observations))"
                    r"\s*[\[(]?[^a-z]*[\])]?\s*", c):
        return True
    if re.search(r"\b(estimate|value|typical|mean|median|final|theta)\b|θ", c):
        return False
    return bool(_DIAG_COL_RE.search(c))


def _is_unc_col(col: str) -> bool:
    """Any non-point-estimate column — an RSE/SEM/CV/SE dispersion column OR a 95%CI / range /
    SD interval column. Such a column must never be read as the parameter's point value. The old
    substring set missed '95%CI' (no leading space before 'ci'), so the CI lower bound leaked in
    as the value; use word-boundary matching via _is_rse_col / _is_interval_col instead."""
    return _is_rse_col(col) or _is_interval_col(col)


def _is_table_cell_source(sources) -> bool:
    """True when a record came from a resolved table cell (…:rowN:colN) — the authoritative
    covariate source. Footnote/prose LLM records are documentation, not authoritative."""
    return any(re.search(r":row\d+:col\d+$", str(s or "")) for s in (sources or []))


def _is_loose_region_source(sources) -> bool:
    """True when EVERY source is a loose LLM region (a table footnote or figure caption) —
    prose the LLM read for covariate centers/equations, never a value grid. Such a region
    must not mint a base typical value by grabbing a loose number (the Van_2013 CL/F=2.92,
    which was the hyponatremia shift −2.92 lifted from a footnote). Same class as the
    Gregoire intro-salvage bug."""
    ss = [str(s or "") for s in (sources or [])]
    return bool(ss) and all(s.endswith((":footnote", ":caption")) for s in ss)


# PD ontology categories. A popPK model never sources its parameters from these — an effect-model
# code appearing in a PK extraction is a mislink or a leak from a PD table/figure (Brown_1998's
# Fig. 1 legend: 'k e0' → Q324 E0, 'Slope' → Q335). PD extraction is scholarpd's job.
_PD_CATEGORY_IDS = {"G11", "G13", "G14"}

# Variability & Error codes (G10) that describe the RANDOM-EFFECT model, not a structural
# parameter — they belong in model['iiv'] / ['iov'] / ['residual_error'] / ['covariance'].
# Q318 (shrinkage) is a diagnostic, not an estimate. Q319 (allometric_exponent) is deliberately
# absent: it IS a structural covariate exponent.
_RANDOM_EFFECT_IDS = {"Q312": "iiv", "Q313": "iov", "Q314": "covariance",
                      "Q315": "residual_error", "Q316": "residual_error",
                      "Q317": "residual_error"}
_DIAGNOSTIC_IDS = {"Q318"}                      # shrinkage — reported, never a model parameter


def _random_effect_kind(base_low: str) -> str | None:
    # Space-fold first: vision tables print 'ω 2 CL', 'ω 2 V1' with a space, so 'ω2' as a
    # prefix test misses them and the row gets mislinked to a structural CL/V with a 'CV%'
    # unit. Also recognise the word spellings of variability (BSV/IIV/BOV/IOV/WSV) that
    # popPK tables use for the same ω²/σ² quantities.
    b = re.sub(r"\s+", "", base_low)
    # a vision read numbers the variance: 'ω_3² for k_3', 'σ_1²' (Van_2013) — the subscript
    # sat between ω and ² and every prefix test below missed it
    b = re.sub(r"^([ωσ])_?\d+(?=[²2])", r"\1", b)
    # The variability token is not always the label's PREFIX: popPK tables write the statistic
    # first ('CV IIV ka,fasted, %', 'CV% BSV CL'), so a prefix-only test let those rows through
    # to the ontology, where they linked to Q312/Q315 and became structural parameters.
    if (b.startswith(("ω²", "ω2", "omega")) or "ω²" in b or "ω2" in b
            or "iiv" in b or "bsv" in b or "wsv" in b or "betweensubject" in b
            or "betweenpatient" in b or "interindividual" in b or "inter-individual" in b
            or "intersubject" in b or "inter-subject" in b):
        return "iiv"
    # η (eta) is the individual random effect: 'ηCL2', 'eta_CL', 'ETA1'
    if re.match(r"^(?:η|eta[_(]?(?:\d|cl|v|ka|q|k))", b):
        return "iiv"
    # ω² read by OCR as 'w 2': 'w 2 CL=F', 'w 2 ka' (metformin Yoon_2013's discussion prose
    # linked both to the structural CL and ka, without a unit)
    if re.match(r"^w\s?[2²]\s+[a-zθ(]", base_low):
        return "iiv"
    if b.startswith(("iov", "bov")) or "iov" in b or "bov" in b or b.startswith("betweenoccasion"):
        return "iov"
    # A Greek variability symbol glued to a parameter name — 'ωka', 'ωV/F' (no ² printed),
    # 'γka', 'γCL/F' (Nikolaidis_2026 writes its second random-effect level γ) — is that
    # parameter's variance, never its typical value. Without this 'γka' linked to Q95 and
    # 'γV/F' to Q78 as structural parameters (two false positives per model). A bare 'γ' is
    # left alone: on its own it is the Hill coefficient.
    if re.match(r"^ω(?![²2])[a-zθ(]", b):
        return "iiv"
    if re.match(r"^γ[a-zθ(]", b):
        return "iov"
    if (b.startswith(("σ²", "σ2", "σ", "sigma")) or "residual" in b or "σ²" in b or "ruv" in b
            or b.startswith(("proportionalerror", "additiveerror", "combinederror"))):
        return "residual_error"
    # NONMEM-style abbreviations of the error model: 'ERR ADD', 'Err prop', 'add. err',
    # 'Var add RE', 'prop RE' (the spaced label, so word boundaries hold)
    if (re.search(r"\berr(?:or)?\b\.?\s*(?:add|prop|exp|comb)", base_low)
            or re.search(r"\b(?:add|prop|exp|comb)\w*\.?\s+err(?:or)?\b", base_low)
            or re.search(r"\b(?:add|prop|exp)\w*\.?\s+re\b", base_low)):
        return "residual_error"
    # A correlation of random effects ('Corr. Q2 Q1', 'Corr(Vc, CLc)', 'ρ (CLmet,V5)') is a
    # covariance-block entry. Without this, daunorubicin Drevin_2022's 'Corr. Q2 Q1' linked to
    # an intercompartmental clearance, had no unit, and held the whole record at review.
    if ("covariance" in b or re.match(r"^(?:corr\b|corr\.|corr\(|correlation|ρ|rho\b)", b)):
        return "covariance"
    # the word boundary after 'corr' only holds on the SPACED label: 'Corr ka–V/F' folds to
    # 'corrka–v/f' (metformin Nikolaidis_2026, linked to Q309 without a unit)
    if re.match(r"^\s*(?:corr|cor|rho)\b", base_low):
        return "covariance"
    return None


_EQ_SYMBOL_RE = re.compile(r"[A-Za-zθ][A-Za-z0-9_.θ]*")
_EQ_FUNC_WORDS = {"exp", "log", "ln", "if", "then", "else", "and", "or", "min", "max"}


def _eq_symbols(eq: str) -> list[str]:
    """Distinct identifier-like symbols (variables/coefficients) in a verbatim equation,
    order-preserving; drops function words. Used to populate a structural parameter's
    equation_refs so a consumer (engineer) knows which equation-variable rows feed it."""
    out, seen = [], set()
    for m in _EQ_SYMBOL_RE.findall(str(eq or "")):
        tok = m.strip(".")
        if not tok or tok.lower() in _EQ_FUNC_WORDS or re.fullmatch(r"[0-9.]+", tok):
            continue
        if tok not in seen:
            seen.add(tok)
            out.append(tok)
    return out


def _clean_symbol(sym: str) -> str:
    """Symbol for an equation-variable row without a trailing unit annotation: 'TVCL (L/h)' → 'TVCL',
    'TVV1 (L)' → 'TVV1'. Keeps bare symbols (θPNA, CYP3A5) unchanged. Ensures the symbol identity
    matches across extraction and curated truth."""
    return re.sub(r"\s*\([^)]*\)\s*$", "", str(sym or "")).strip() or str(sym or "").strip()


def _mk_eqvar(*, symbol, value, compound, appears_in=None, unit="", value_si=None,
              role_hint="unknown", covariate=None, form=None, center=None,
              reference_category="", rse_percent=None, source=None, expression=None):
    """Build a generic 'equation variable' parameter row (parameter_id=Q900). Holds a named
    term/coefficient reported verbatim inside a model/covariate equation — a typical-value
    term (TVCL/TVV1), a covariate coefficient/exponent (θGA), etc. Meaning is NOT canonicalized;
    the paper's symbol is kept verbatim and `role_hint` is a soft structural tag (default
    'unknown'). `appears_in` links it to the structural parameter_id(s) whose equation uses it.
    Optional structured attrs (covariate/form/center/reference_category) let a consumer rebuild
    covariate scaling without a verbatim equation. Identity = (compound, Q900, symbol)."""
    symbol = _clean_symbol(symbol)
    return {
        "parameter_id": EQVAR_ID, "is_equation_variable": True,
        "symbol": symbol, "label_verbatim": symbol,
        "name": symbol, "parameter_name": "equation variable", "category_id": "G15",
        "value": value, "value_si": value_si, "value_kind": "scalar",
        "unit_verbatim": unit, "role_hint": role_hint,
        "appears_in": list(appears_in or []), "compound": compound,
        "covariate": covariate, "form": form, "center": center,
        "reference_category": reference_category or "", "rse_percent": rse_percent,
        "expression": expression,
        "source": source if isinstance(source, list) else ([source] if source else []),
    }


def _eqvar_effects_for(params: list[dict], pid: str) -> list[dict]:
    """Reconstruct covariate-effect dicts (form/theta/covariate/center/reference_category) for a
    structural parameter *pid* from the equation-variable (Q900) rows that reference it and carry
    a structured `form`. Replaces the old per-parameter `covariate_effects` list for consumers
    (engineer scaling, cross-check). Order-stable."""
    out = []
    for r in params:
        if r.get("parameter_id") != EQVAR_ID or not r.get("form"):
            continue
        if pid not in (r.get("appears_in") or []):
            continue
        out.append({"form": r.get("form"), "theta": r.get("value"),
                    "covariate": r.get("covariate"), "center": r.get("center"),
                    "reference_category": r.get("reference_category", ""),
                    "rse_percent": r.get("rse_percent"), "source": r.get("source")})
    return out


def _apply_equation_variable_model(model: dict, flags: list) -> None:
    """Post-pass: convert the interim covariate representation into the equation-variable model.
      • covariate_coefficients {θ:val}          → Q900 rows (role_hint=coefficient)
      • per-parameter covariate_effects (already turned into pending Q900 rows in the attach
        loop) stay as Q900 rows; the nested field is removed.
      • a structural parameter that has a captured verbatim equation (covariate_equations[name])
        OR any structured Q900 effect referencing it becomes equation-defined: value→a Q900
        'typical_value' row, its own value=null, value_kind='equation'.
      • every remaining structural parameter gets value_kind = scalar | not_reported.
    Identity of Q900 rows is deduped on (compound, symbol)."""
    params = model["parameters"]
    compound0 = model.get("measured_compound") or ""
    eqs = model.get("covariate_equations") or {}
    new_rows: list[dict] = []

    def _param_by_name(nm):
        nm = (nm or "").strip()
        for p in params:
            if p.get("parameter_id") == EQVAR_ID:
                continue
            if (p.get("parameter_name") or "").strip() == nm or (p.get("name") or "").strip() == nm:
                return p
        return None

    def _parents_for_symbol(sym):
        pids = []
        for lhs, eq in eqs.items():
            if sym in _eq_symbols(eq):
                p = _param_by_name(lhs)
                if p and p.get("parameter_id") not in pids:
                    pids.append(p.get("parameter_id"))
        return pids

    # (A) covariate_coefficients → Q900 coefficient rows
    for sym, val in (model.pop("covariate_coefficients", {}) or {}).items():
        m = _THETA_COEF_RE.match(sym)
        new_rows.append(_mk_eqvar(symbol=sym, value=val, compound=compound0,
                                  appears_in=_parents_for_symbol(sym),
                                  role_hint="coefficient",
                                  covariate=(m.group(1) if m else None)))

    # (B) equation-defined structural parameters (verbatim equation captured for them)
    for lhs, eq in eqs.items():
        p = _param_by_name(lhs)
        if not p:
            continue
        pid = p.get("parameter_id")
        if p.get("value") is not None:
            new_rows.append(_mk_eqvar(symbol=p.get("label_verbatim") or lhs, value=p.get("value"),
                                      value_si=p.get("value_si"), unit=p.get("unit_verbatim", ""),
                                      compound=p.get("compound") or compound0, appears_in=[pid],
                                      role_hint="typical_value", rse_percent=p.get("rse_percent"),
                                      source=p.get("source")))
        p["value"], p["value_si"] = None, None
        p["value_kind"] = "equation"
        p["equation"] = eq
        p["equation_refs"] = _eq_symbols(eq)
        flags.append(f"{pid} ({lhs}) is equation-defined: value moved to equation-variable "
                     f"'{p.get('label_verbatim') or lhs}'; equation kept verbatim")

    # append generic rows, dedup on (compound, symbol)
    seen = {(r.get("compound"), r.get("symbol")) for r in params
            if r.get("parameter_id") == EQVAR_ID}
    for r in new_rows:
        key = (r.get("compound"), r.get("symbol"))
        if key in seen:
            continue
        seen.add(key)
        params.append(r)

    # (C) value_kind for the rest; drop the deprecated nested field everywhere
    for p in params:
        p.pop("covariate_effects", None)
        p.pop("covariate_combination", None)
        if p.get("parameter_id") == EQVAR_ID or "value_kind" in p:
            continue
        if "orphan_covariate_effect" in p:
            continue
        p["value_kind"] = "scalar" if p.get("value") is not None else "not_reported"


def _bind_model_equations(model: dict, records: list[dict], primary: str, flags: list) -> None:
    """Bind role_hint='model_equation' transcribe records (verbatim `LHS = equation` captured from
    prose) to structural parameters. link LHS→Q-code; find the structural param for that code, else
    RETARGET the equation's base-term row (leading TV<param>/symbol, e.g. TVV1) onto the code, else
    create a bare equation-defined param. Registers model['covariate_equations'][name]=equation; the
    post-pass then nulls the structural value and moves the base term to a Q900 row."""
    params = model["parameters"]
    for r in records:
        if r.get("role_hint") != "model_equation":
            continue
        lhs = str(r.get("label_verbatim") or "").strip()
        eq = r.get("value_expression") or ""
        if not (lhs and eq):
            continue
        # The equation's LHS (e.g. 'CLA', 'VA') is often paper-specific and links to NIL; the
        # RHS BASE TERM (the leading TV<param> / typical-value symbol, e.g. TVCL→Q22, TVV1→Q63)
        # is the reliable anchor. Prefer the existing base-term row; then the LHS/base-term link.
        syms = _eq_symbols(eq)
        base_sym = syms[0] if syms else ""
        tgt = next((p for p in params
                    if p.get("parameter_id") not in (EQVAR_ID, None)
                    and "orphan_covariate_effect" not in p
                    and _norm(p.get("label_verbatim")) == _norm(base_sym)), None)
        if tgt is None:
            lk = link_parameter(lhs)
            if lk["parameter_id"] == NIL_ID and base_sym:
                lk = link_parameter(base_sym)            # fall back to the base term's code
            pid, pname = lk["parameter_id"], lk["parameter_name"]
            if pid == NIL_ID:
                flags.append(f"model equation '{lhs} = {eq}' not bound — neither LHS nor base "
                             f"term {base_sym!r} linked to an ontology parameter")
                continue
            tgt = next((p for p in params if p.get("parameter_id") == pid
                        and p.get("parameter_id") != EQVAR_ID
                        and "orphan_covariate_effect" not in p), None)
            if tgt is None:                              # no reported row → bare equation-defined param
                tgt = {"parameter_id": pid, "parameter_name": pname, "name": pname or lhs,
                       "label_verbatim": lhs, "compound": r.get("compound") or primary,
                       "value": None, "category_id": lk["category_id"],
                       "link_method": lk["link_method"], "link_confidence": lk["link_confidence"],
                       "source": [r.get("source")]}
                params.append(tgt)
        key = tgt.get("parameter_name") or tgt.get("name") or lhs
        model.setdefault("covariate_equations", {})[key] = eq
        flags.append(f"bound model equation to {tgt.get('parameter_id')} "
                     f"({key}): {lhs} = {eq}")


def _apparent_twin_map(onto: dict) -> dict:
    """{absolute_id: apparent_id} derived from the ontology BY NAME — 'CL' -> 'CL/F',
    'V1' -> 'V1/F', 'Q2' -> 'Q2/F'. Built rather than hardcoded so a new pair added to the
    ontology is picked up without editing this file."""
    id_row = onto.get("id_row") or {}
    by_name = {(r.get("parameter_name") or "").strip().lower(): pid for pid, r in id_row.items()}
    out = {}
    for pid, row in id_row.items():
        nm = (row.get("parameter_name") or "").strip()
        if not nm or nm.endswith("/F"):
            continue
        twin = by_name.get(f"{nm}/F".lower())
        if twin and twin != pid:
            out[pid] = twin
    return out


# A record is EXTRAVASCULAR when it carries an absorption parameter; the same test
# export.matlab uses to decide route ("oral = ka present").
_ABSORPTION_IDS = {"Q49", "Q83"}
# An explicitly estimated/reported bioavailability makes the absolute parameters identifiable.
_F_IDS = {"Q40"}


def _flag_apparent_by_design(model: dict, onto: dict, flags: list) -> bool:
    """ADVISORY ONLY: note that the study design would make the reported disposition
    parameters apparent, without touching the codes the paper actually printed.

    This deliberately does NOT re-link Q-codes, and an earlier version of it did. The rule it
    applied — extravascular dosing (an absorption parameter present) AND no identifiable F
    => every disposition parameter is apparent — is the standard pharmacometric one, but as a
    REWRITE it was wrong twice over:

      * It contradicted curated ground truth. Mak_2023 (metformin) prints plain 'CL' and 'V';
        the truth file records Q22/Q61 because that is what the paper reports. Re-linking them
        to Q27/Q76 turned 4 true positives into 4 false positives plus 4 false negatives and
        dropped the popPK regression from 0.944 to 0.856.
      * Its own motivating example turned out not to be apparent at all. Jung_2024
        (clopidogrel) reports 'CLc = 9257 L/h' and 'Vc = 1464 L', which look impossible as
        absolute values — but the paper models first-pass STRUCTURALLY, inserting a hepatic
        compartment between depot and central and assuming the whole dose is absorbed into it.
        There is no F anywhere in that model to divide by; the values are large because only a
        small residual fraction of the dose reaches the parent plasma compartment. Re-linking
        them to CL/F misdescribes the model rather than repairing it.

    What survives is the observation, not the rewrite: extraction records what the paper
    reports, and a reader who needs to know the values are apparent-by-design gets told so in
    the flags. Deciding between "apparent because F is unidentifiable" and "absolute because
    first-pass is in the structure" needs the model topology, not the presence of a ka.
    """
    params = model.get("parameters") or []
    if not any(p.get("parameter_id") in _ABSORPTION_IDS for p in params):
        return False                                  # no absorption term: treat as systemic
    ba = model.get("bioavailability") or {}
    if _num(ba.get("theta")) is not None or any(p.get("parameter_id") in _F_IDS for p in params):
        return False                                  # F identified: absolute values stand
    twin = _apparent_twin_map(onto)
    noted = []
    for p in params:
        pid = p.get("parameter_id")
        if pid not in _DISPOSITION_IDS or not twin.get(pid):
            continue
        p["apparent_by_design"] = True          # annotation; parameter_id/name untouched
        noted.append(f"{pid} ({p.get('label_verbatim')})")
    if not noted:
        return False
    flags.append(
        "apparent-by-design (ADVISORY, codes unchanged): extravascular dosing with no "
        "identifiable F, so these reported disposition parameters are likely apparent unless "
        "the model puts first-pass in its structure — " + "; ".join(noted[:8]))
    return True


# ── metabolite disposition codes: apparent (fm-divided) or the metabolite's own ───────────
# Q351 CLm/F, Q367 Vm/F and their size-normalised forms Q375 CLm,norm/F, Q376 Vm,norm/F are
# fm-DIVIDED: the paper measured only the metabolite, so its CL and V are inseparable from the
# fraction of the dose converted to it, exactly as CL/F and V/F are from F. Which family a
# metabolite row belongs to is decided by whether the MODEL identifies fm:
#   * fm identifiable — an explicit fm (Q45), a formation clearance (Q370), or a formation rate
#     (Q305) beside the PARENT's own clearance or volume: the metabolite's CL/V are its own
#     (Q22/Q61, or Q354/Q352 normalised), and keeping an apparent code is the double correction
#     C7 rejects (glm-5.3-flash linked Jung_2024's 'CLm2' to Q351).
#   * not identifiable — the measured analyte is a metabolite and the parent has no disposition
#     parameter: the analyte's CL/V ARE the apparent metabolite codes, whatever the label said
#     (Wright_2017 prints 'θCL' for CL/Foxy, Wen_2023 'CL/fm' beside a combined absorption-and-
#     formation rate Kfm — a rate constant alone does not make fm identifiable).
# A per-standard-size unit ('L/h/70 kg FFM', 'L/70 kg TBW', '/kg') or a normalised link
# (Q352-Q355) selects the normalised code.
_MET_CL_CODES = {"Q22", "Q27", "Q351", "Q354", "Q355", "Q375"}
_MET_V_CODES = {"Q61", "Q76", "Q367", "Q352", "Q353", "Q376"}
_NORMALISED_CODES = {"Q352", "Q353", "Q354", "Q355", "Q375", "Q376"}
_PER_SIZE_UNIT_RE = re.compile(r"/\s*(?:\d+(?:\.\d+)?\s*)?kg\b|\bper\s+(?:\d+\s*)?kg\b|/\s*1\.73\s*m",
                               re.IGNORECASE)
_PARENT_DISPOSITION = {"Q22", "Q27", "Q23", "Q24", "Q354", "Q355",
                       "Q61", "Q63", "Q76", "Q290", "Q352", "Q353", "Q65"}


def _metabolite_apparent_codes(params: list[dict], screen_result: dict, primary: str,
                               metabolites: set) -> list[str]:
    """Re-code metabolite CL/V rows between the apparent (fm-divided) and own families in place;
    returns the interpretation flags. See the block comment above."""
    flags: list[str] = []
    mets = {str(m).strip().lower() for m in metabolites or ()}
    if not mets:
        return flags
    dose = str(screen_result.get("dose_compound") or "").strip().lower()
    home = str(primary or "").strip().lower()

    def comp(p):
        return str(p.get("compound") or primary or "").strip().lower()

    ids = {p.get("parameter_id") for p in params}
    parent_disp = bool(dose) and dose not in mets and any(
        comp(p) == dose and p.get("parameter_id") in _PARENT_DISPOSITION for p in params)
    fm_known = bool(ids & {"Q45", "Q370"}) or ("Q305" in ids and parent_disp)
    metabolite_only = home in mets and not parent_disp and not fm_known

    def recode(p, pid, why):
        if p.get("parameter_id") == pid:
            return
        name = _load_ontology()["id_row"].get(pid, {}).get("parameter_name") or pid
        flags.append(f"metabolite {comp(p)}: {p.get('parameter_id')}→{pid} — {why}")
        p["parameter_id"], p["parameter_name"], p["name"] = pid, name, name

    for p in params:
        pid = p.get("parameter_id")
        if comp(p) not in mets or pid not in (_MET_CL_CODES | _MET_V_CODES):
            continue
        # the unit, or the label when the unit lost it ('θV (L/70 kg TBW)' kept as unit 'L')
        normalised = (pid in _NORMALISED_CODES
                      or bool(_PER_SIZE_UNIT_RE.search(str(p.get("unit_verbatim") or "")))
                      or bool(_PER_SIZE_UNIT_RE.search(str(p.get("label_verbatim") or ""))))
        is_cl = pid in _MET_CL_CODES
        if fm_known and pid in {"Q351", "Q367", "Q375", "Q376"}:
            own = ("Q354" if normalised else "Q22") if is_cl else ("Q352" if normalised else "Q61")
            recode(p, own, "the model states fm, so its CL/V are not fm-divided")
        elif metabolite_only and comp(p) == home:
            app = ("Q375" if normalised else "Q351") if is_cl else ("Q376" if normalised else "Q367")
            recode(p, app, "only the metabolite is measured and fm is not identifiable, so its "
                           "CL/V are apparent (fm-divided)"
                           + (", normalised to a standard size" if normalised else ""))
    return flags


# ── unit gaps: why a dimensioned parameter has no SI value ─────────────────────────────────
_STAT_UNIT_RE = re.compile(
    r"%|percent|%cv|cv%?|%?rse%?|shrinkage%?|%shrinkage|-?fold|x-?fold|ratio")
_UNIT_GAPS_LOGGED: set = set()


def _unit_gap_kind(value, unit, value_si, unit_pdim, onto_pdim) -> str | None:
    """Why a numeric parameter of a DIMENSIONED code has no SI value; None when it has one or
    needs none. Kinds: 'no unit', 'unparsed', 'dimension conflict', 'no conversion'."""
    if value_si is not None or _num(value) is None or onto_pdim is None:
        return None
    if onto_pdim == _ureg().get_dimensionality(""):
        return None                                   # dimensionless code
    if not str(unit or "").strip():
        return "no unit"
    if unit_pdim is None:
        return "unparsed"
    if unit_pdim != onto_pdim:
        return "dimension conflict"
    return "no conversion"


def _log_unit_gap(stem: str, pid: str, label: str, unit, kind: str) -> None:
    """One log line per (code, unit, kind) per process — the run log names the cause and the
    parameter, where the engineer's old line said 'value unit … not recognised'."""
    key = (pid, str(unit or ""), kind)
    if key in _UNIT_GAPS_LOGGED:
        return
    _UNIT_GAPS_LOGGED.add(key)
    _log(f"[scholarv2 interpret] [unit gap] {kind} — {stem}: {pid} {label!r} "
         f"unit {str(unit or '')!r} — no SI value", flush=True)


def interpret_paper(stem: str, records: list[dict], screen_result: dict,
                    locate_manifest: dict, *, extracted_dir: Path,
                    make_backend_fn=None, model_class: str | None = None) -> dict:
    """Assemble one structured model record from verbatim transcribe records (see spec)."""
    # notes an earlier paper-level pass left on the records (substance_matrix) — they explain
    # why rows are missing or relabelled, so they lead the record's flags
    flags: list[str] = list(dict.fromkeys(n for r in records
                                          for n in (r.get("interpret_notes") or [])))
    advan_topology: str | None = None    # set from a NONMEM control stream's $SUBROUTINES ADVAN#
    fm = locate_manifest.get("final_model_source") or {}
    kind = fm.get("kind")
    primary = screen_result.get("primary_analyte") or screen_result.get("dose_compound") or ""
    texts = _footnote_texts_for_records(records, extracted_dir, stem)
    table_ctx = _paper_table_context(extracted_dir, stem)   # caption context for the LLM linker (#1)
    # every table's full legend — the 700-character linker context cuts a late table's footnote
    legend_ctx = _paper_table_context(extracted_dir, stem, limit=20000)

    def _cap_for(label: str) -> str:
        snip = _legend_snippet(label, legend_ctx, table_ctx)
        return f"{table_ctx} | {snip}" if snip else table_ctx

    # Study population the FINAL parameters describe (from screen). 'population' is the label
    # the engineer keys each model on ({stem}::{population} → id/filename/card); leave it None
    # when unknown so the engineer falls back to its 'reference' individual. The structured
    # study_population block is provenance.
    def _known(v):
        s = str(v or "").strip()
        return s if s and s.lower() != "unknown" else None

    _pop = _known(screen_result.get("population"))
    population = _pop

    model: dict = {
        "stem": stem,
        "measured_compound": primary,
        "population": population,
        "study_population": {
            "label": _pop,
            "age_class": _known(screen_result.get("age_class")),
            "n_subjects": _known(screen_result.get("n_subjects")),
            "condition": _known(screen_result.get("condition")),
            "species": _known(screen_result.get("species")),
        },
        "parameterization": None,
        # base | full | final when the paper reports several model-building stages (set by
        # interpret() from the split axis); None when the paper reports a single model.
        "model_stage": None,
        "parameters": [],
        "covariate_definitions": {},
        "covariate_coefficients": {},     # paper-specific θ coefficients (name → value)
        "covariate_equations": {},        # verbatim covariate equations, keyed by parameter name
        "bioavailability": None,
        "iiv": [], "iov": [], "residual_error": [], "covariance": [],
        "metabolite": None, "links": [],
        "topology_template": None,
        "provenance": {"modality": modality(), "final_model_source": fm, "stem": stem},
        "status": "extracted",
    }

    # ── Path B: control-stream binding ────────────────────────────────────────
    if kind == "control_stream":
        pk_code = next((r.get("value_expression") for r in records
                        if str(r.get("label_verbatim", "")).startswith("$PK")), "") or ""
        # $SUBROUTINES ADVAN#/TRANS# / $MODEL fix STRUCTURE + parameterisation deterministically —
        # the highest-confidence source in the whole pipeline (pure parsing, no LLM judgement).
        subr_text = " ".join(
            str(r.get("value_expression", "")) for r in records
            if str(r.get("label_verbatim", "")).startswith(("$SUBROUTINE", "$MODEL")))
        advan = _parse_advan_trans(subr_text)
        # A metabolite model (≥2 compounds carry parameters) keeps the parent/metabolite handling
        # in Step 7; a single-compound stream takes its structure straight from ADVAN.
        _param_compounds = [c for c in (screen_result.get("compounds") or [])
                            if str(c.get("has_parameters")).lower() == "yes"]
        is_metabolite = len(_param_compounds) >= 2
        binding = _bind_theta_from_pk(pk_code)
        thetas = [r for r in records if str(r.get("label_verbatim", "")).startswith("$THETA")]
        if not binding:
            # Structure is still known from ADVAN; only demote when even that is missing.
            if advan.get("topology"):
                flags.append("control_stream: no THETA→param binding in $PK — structure taken "
                             f"from ADVAN{advan['advan']}; THETA meanings unresolved")
            else:
                flags.append("control_stream: no THETA→param binding found in $PK — route_to_review")
                model["status"] = "route_to_review"
        for r in thetas:
            m = re.search(r"\$THETA\((\d+)\)", r["label_verbatim"])
            idx = int(m.group(1)) if m else None
            b = binding.get(idx, {}) if idx is not None else {}
            model["parameters"].append({
                "theta_index": idx, "bound_param": b.get("param"),
                "role": b.get("role", "unbound"),
                "value": r.get("value"), "value_expression": r.get("value_expression"),
                "compound": r.get("compound") or primary,
                "binding_expr": b.get("expr"),
                "source": r.get("source"),
            })
            if idx is not None and idx not in binding:
                flags.append(f"$THETA({idx}) has no $PK binding — index may be misassigned")
        # $DES linearity (only meaningful for the general-ODE ADVANs; ADVAN1-4/11/12 are linear
        # by construction). A saturable/product term forces manual model classification.
        des = next((r.get("value_expression") for r in records
                    if str(r.get("label_verbatim", "")).startswith("$DES")), "")
        nonlinear = bool(advan.get("nonlinear")) or bool(des and not _des_is_linear(des))
        if nonlinear:
            flags.append("control_stream: nonlinear kinetics (MM/product $DES or general ODE "
                         "ADVAN) — manual_model_class, route_to_review")
            model["status"] = "route_to_review"

        # Structure + apparent-ness straight from ADVAN/TRANS (deterministic). Only a genuine
        # metabolite model (Step 7) still gets the apparent_wrt_Fm parent/metabolite treatment.
        if advan.get("topology") and not is_metabolite:
            advan_topology = "manual_model_class" if nonlinear else advan["topology"]
            model["parameterization"] = advan["parameterization"]
            flags.append(
                f"control_stream ADVAN{advan['advan']}"
                + (f" TRANS{advan['trans']}" if advan.get("trans") else "")
                + f": topology={advan_topology}, parameterization={model['parameterization']}"
                + f" ({advan['param_form']})")
        else:
            # metabolite model, or a control stream with no ADVAN token to parse
            model["parameterization"] = "apparent_wrt_Fm"
            flags.append("apparent-ness: parameterization=apparent_wrt_Fm (metabolite model)")
        # Step 8 cross-check: compare the bound $THETA typical values against the paper's own
        # final table (transcribed as role_hint='validation' by transcribe). Mismatch ⇒ wrong
        # run or THETA misbinding (spec Step 8). A raw .ctl carries STARTING values that may
        # legitimately differ from the published final table, so a mismatch there only flags;
        # a .lst/.res (final estimates + SE) mismatch is real and routes to review.
        val_recs = [r for r in records if r.get("role_hint") == "validation"]
        if val_recs:
            tbl_by_base: dict[str, float] = {}
            for r in val_recs:
                b, v = _nm_param_base(r.get("label_verbatim", "")), _num(r.get("value"))
                if b and v is not None:
                    tbl_by_base.setdefault(b, v)
            cs_final = str(fm.get("id", "")).lower().endswith((".lst", ".res"))
            checked = mism = 0
            for p in model["parameters"]:
                if p.get("role") != "typical" or not p.get("bound_param"):
                    continue
                est = _nm_theta_init(p)
                tv = tbl_by_base.get(_nm_param_base(p["bound_param"]))
                if est is None or tv is None:
                    continue
                checked += 1
                if abs(est - tv) > 0.05 * max(abs(tv), abs(est), 1e-9):
                    mism += 1
                    flags.append(f"theta_crosscheck: {p['bound_param']}={est} vs paper table "
                                 f"{tv} — mismatch (wrong run or THETA misbinding)")
            if checked and mism:
                flags.append(f"theta_crosscheck: {mism}/{checked} bound THETA(s) disagree with "
                             "the paper's final table"
                             + ("" if cs_final else " (control stream carries starting values "
                                "— advisory, not blocking)"))
                if cs_final:
                    model["status"] = "route_to_review"
            elif checked:
                flags.append(f"theta_crosscheck: {checked} bound THETA(s) match the paper's "
                             "final table")
            else:
                flags.append("theta_crosscheck: table present but its labels did not align to "
                             "bound THETAs (skipped)")
        else:
            flags.append("theta_crosscheck: skipped (no in-paper final table to compare)")

    # ── Path A: table parameters ──────────────────────────────────────────────
    else:
        # A parent–metabolite table prints both molecules' rows; tag the metabolite rows
        # before grouping, or (compound, parameter_id) collides and the metabolite's CL/V are
        # dropped as duplicates of the parent's (see compound_rows).
        records, _ctag_flags = compound_rows.assign_row_compounds(records, screen_result)
        flags += _ctag_flags
        records, _sd_flags = reclassify_sd_columns(records)
        flags += _sd_flags
        records, _section_flags = _route_section_statistics(records, model)
        flags += _section_flags
        _metab_order = compound_rows._molecules(screen_result)[1]   # the screen's (paper's) order
        _metab_set = set(_metab_order)
        _biomarker_compounds = {str(c["name"]).lower() for c in screen_result.get("compounds") or []
                                if isinstance(c, dict) and c.get("name")
                                and str(c.get("role") or "").lower() == "endogenous_biomarker"}
        # A model with a HEPATIC compartment (Jung_2024) names its hepatic ⇄ central exchange
        # 'Q c' / 'Q H'; the generic linker reads any 'Q…' as the peripheral Q (Q30), which
        # then drops the real 'Q p' as a duplicate. Decided from the paper's own model text.
        _hepatic_model = bool(_metab_set) and metabolite_topology.formation_site(
            metabolite_topology.paper_text(extracted_dir, stem))[0] == metabolite_topology.HEPATIC
        # group by (compound, base label without column), merging value / %SEM records
        # #3 — classify the table's column headers once via LLM (estimate/rse/ci/other); the
        # per-record routing below prefers this over the _is_rse_col/_is_interval_col regexes.
        # No backend ⇒ empty ⇒ falls back to the regexes (byte-identical behaviour).
        _cols = sorted({_col_of(r.get("label_verbatim", "")) for r in records
                        if _col_of(r.get("label_verbatim", ""))})
        _col_roles = _llm_column_roles(_cols, table_ctx, make_backend_fn)

        groups: dict[tuple, dict] = {}
        for r in records:
            role = r.get("role_hint")
            if role not in ("structural", "covariate", "bioavailability"):
                continue
            base = str(r.get("label_verbatim", "")).split(" — ", 1)[0].strip()
            key = (r.get("compound", ""), base)
            g = groups.setdefault(key, {"base": base, "compound": r.get("compound", ""),
                                        "link_label": r.get("label_link"),
                                        "link_first": bool(r.get("label_link_first")),
                                        "compound_rule": r.get("compound_rule"),
                                        "row_role": r.get("row_role"),
                                        "reader_pid": r.get("reader_parameter_id"),
                                        "value": None, "value_expression": None,
                                         "rse": None, "ci_low": None, "ci_high": None,
                                         "uncertainty": None, "uncertainties": [], "interval": None,
                                         "interval_kind": None, "intervals": [], "table_context": {},
                                        "unit": "", "role": role, "stage": r.get("model_stage"),
                                        "is_cov": r.get("is_covariate_term"), "sources": []})
            col = _col_of(r.get("label_verbatim", ""))
            _crole = _col_roles.get(col)          # LLM verdict (or None → regexes alone)
            # UNION, not override: the regexes are the floor, so a backend can only ADD an
            # rse/ci detection they missed — the leak #3 was introduced to fix — and can never
            # unmask a column they already caught. Overriding made a backend run worse than the
            # backend-free one (qwen called 'final bootstrap median (rse%)' an 'estimate' on one
            # run and 'rse' on the next, which would feed an RSE in as the point value).
            # …but a backend verdict of rse/ci is held to the SAME estimate-word guard that
            # _is_rse_col applies to the regex: a COMPOSITE header ('Mean value (RSE %)',
            # 'Estimate (CV%)', 'Final model (RSE %)') names the estimate and annotates what
            # else the cell carries. qwen answered 'rse' for 'Mean value (RSE %) b in' on
            # Sy_2015, which sank CL/F=8.14, V/F=48.9 and Ktr=0.617 into the RSE slot, left
            # every row "value-less", and rebuilt the record from one prose number — 345 such
            # values across 79 papers. The guard strips only the parenthesised annotation, so
            # a bare 'RSE (%)' / '95% CI' column still takes the backend's word.
            _col_named_estimate = bool(_EST_COL_RE.search(_COL_ANNOT_RE.sub(" ", col or "")))
            _is_ci = _is_interval_col(col) or (_crole == "ci" and not _col_named_estimate)
            _is_rse = _is_rse_col(col) or (_crole == "rse" and not _col_named_estimate)
            # Source-grounded table roles override flattened-label heuristics.
            if r.get("table_parser_version"):
                _is_ci = r.get("statistic") == "interval"
                _is_rse = r.get("statistic") == "uncertainty"
            if _crole in ("rse", "ci") and _col_named_estimate and not (_is_ci or _is_rse):
                flags.append(f"column {col!r} classified {_crole!r} by the LLM but kept as the "
                             f"estimate: the header names the point value")
            # Diagnostic columns are never a value. The LLM verdict is ADVISORY here and can
            # only confirm the regex, never create a skip on its own: its taxonomy has no
            # bucket for a stratum column, so it answered 'other' for treatment arms
            # ('apap'/'ibu05'/'ibu10') and model stages ('base') — and skipping those deleted
            # whole populations that the backend-free path extracts in full.
            if _is_diag_col(col):
                continue                          # diagnostic column — never a value
            if _crole == "other":
                flags.append(f"column {col!r} classified 'other' by the LLM but kept: the "
                             f"deterministic diagnostic-column test disagrees (a stratum "
                             f"column is a value column, not a statistic)")
            if _is_ci:
                # 95%CI / range → keep the interval bounds; the transcribe cell parses
                # "0.085–0.35" as value=low, uncertainty_value=high. NEVER the point value.
                if g["ci_low"] is None:
                    g["ci_low"] = r.get("value")
                    g["ci_high"] = r.get("uncertainty_value")
            elif _is_rse:
                g["rse"] = r.get("value")
            elif g["value"] is None or _crole == "estimate":
                # FIRST estimate column wins. Assigning unconditionally let every later column
                # overwrite the point estimate, so a table ending in a diagnostic or a second
                # summary column reported that column's number as the parameter's value.
                g["value"] = r.get("value")
                g["value_expression"] = r.get("value_expression")
                # Label fallback for the unit, so a transcribe cache written BEFORE the LLM
                # path learned to recover it ('Clearance [ml/min] — HV', unit_verbatim='')
                # is rescued here without re-transcribing — interpret is the deterministic
                # stage, so this reaches every existing record on a plain re-run.
                g["unit"] = _clean_unit(r.get("unit_verbatim", "")
                                         or _unit_from_label(r.get("label_verbatim", "")))
                if r.get("table_parser_version"):
                    if "competing_summary_estimates" in (r.get("table_issues") or []):
                        model["status"] = "route_to_review"
                        flags.append(f"competing summary columns for {base!r}; not population strata")
                    if "representation_disagreement" in (r.get("table_issues") or []):
                        model["status"] = "route_to_review"
                        flags.append(f"table representations disagree for {base!r}; source reconciliation required")
                    if "conflicting_units" in (r.get("table_issues") or []):
                        g["unit"] = ""
                        model["status"] = "route_to_review"
                        flags.append(f"conflicting source units for {base!r}: {r.get('unit_candidates')}")
                    g["uncertainty"] = r.get("uncertainty")
                    g["uncertainties"] = r.get("uncertainties", [])
                    rse = next((u for u in [r.get("uncertainty") or {}] + g["uncertainties"]
                                if u.get("kind") == "RSE"), {})
                    g["rse"] = rse.get("value")
                    g["interval"], g["interval_kind"] = r.get("interval"), r.get("interval_kind")
                    g["intervals"] = r.get("intervals", [])
                    if r.get("interval_kind") == "CI" and r.get("interval") and len(r["interval"]) == 2:
                        g["ci_low"], g["ci_high"] = r["interval"]
                    g["table_context"] = {k: r.get(k) for k in (
                        "table_parser_version", "header_path", "unit_source", "unit_candidates",
                        "label_source", "section_source", "interval_source", "table_issues", "conditions")}
                # A composite header says what the parenthesis holds — 'Estimate (RSE%)' with
                # a cell '8.14 (11.3)' — so the paren value IS the RSE; a bare '(…)' beside a
                # 'Mean value (RSE %)' header used to leave rse_percent empty.
                if (g["rse"] is None and r.get("uncertainty_value") is not None
                        and str(r.get("uncertainty_label_verbatim") or "") in ("()", "")
                        and any(_is_rse_col(a) for a in _COL_ANNOT_RE.findall(col or ""))):
                    g["rse"] = r.get("uncertainty_value")
            g["sources"].append(r.get("source"))

        onto = _load_ontology()
        apparent = False
        param_index: dict[tuple, dict] = {}     # (compound, parameter_id) -> param entry
        # Did a located parameter TABLE actually yield cells for this paper? Decides whether a
        # footnote/caption record is allowed to mint a parameter (provenance rule below).
        table_backed = any(_is_table_cell_source([r.get("source")]) for r in records)
        # item #15: aggregate NIL-vs-linked ratio for TABLE-CELL rows only (footnote/prose
        # loose numbers aren't part of "wrong table" diagnosis) — a table that mostly fails to
        # link is a signal the wrong table was located, not that the ontology is missing N
        # obscure parameters. Checked after the loop, below.
        n_table_candidates = 0
        n_table_nil = 0
        # Section-header unit propagation: a NONMEM-style table often states the unit once,
        # on a value-less section-header row ('Apparent systemic clearance, CL/F (l h -1)'),
        # then reports the actual numbers on separate child rows with no unit repeated
        # ('CL/Fref', 'q1', ...). The header row is dropped below (no value), taking its unit
        # with it before the later same-Q-code sibling-inheritance pass ever sees it — the
        # child rows end up with unit_verbatim='' and silently default in the engineer. Track
        # the most recently seen header-row unit and offer it to the next unit-less row(s);
        # the existing Step-1 dimension check (_bad_canonical/unit_dimension_mismatch) is the
        # safety net if a propagation turns out wrong, exactly as for any other captured unit.
        _SECTION_UNIT_RE = re.compile(r"[\(\[]\s*([^()\[\]]{1,20})\s*[\)\]]\s*$")
        section_unit = ""
        for (compound, base), g in groups.items():
            base_low = _norm(base)

            # random effects (not ontology parameters). A 'CV%' / '%CV' unit is itself proof of
            # a variability estimate (a structural CL/V is never in CV%), so treat such a row as
            # IIV even when the label lost its ω²/BSV token — prevents a CV% value being linked
            # as a structural clearance and defaulted.
            unit_low = re.sub(r"\s+", "", str(g.get("unit", "")).lower())
            rk = _random_effect_kind(base_low)
            if (not rk and len(re.split(r"\s+[—–]\s+", base)[0].strip()) <= 2
                    and re.search(r"residual|error model",
                                  _legend_entry(re.split(r"\s+[—–]\s+", base)[0].strip(),
                                                legend_ctx), re.I)):
                rk = "residual_error"             # 'α' = the legend's 'a, residual error …'
            if not rk and unit_low in ("cv%", "%cv", "cv"):
                rk = "iiv"
            if rk:
                tgt = re.sub(r"^(ω²|omega²?|σ²|sigma²?|iiv|bsv|iov|bov|wsv|covariance|ω|γ)\s*(for|of)?\s*",
                             "", re.sub(r"^([ωσ])_?\d+(?=[²2])", r"\1", base_low)).strip()
                entry = {"target": tgt or None, "value": g["value"], "rse_percent": g["rse"],
                         "compound": compound, "source": g["sources"]}
                model[rk if rk != "covariance" else "covariance"].append(entry)
                continue

            # bioavailability (ontology has no dedicated F code → keyword-detected, kept
            # model-level; prefer the row carrying the dose expression).
            if "bioavailab" in base_low or _BIOAVAIL_LABEL_RE.match(_strip_bioavail_tail(base)):
                ve = g["value_expression"] or ""
                exp = re.search(r"\)\s*[\^]?\s*([+-]?\d[\d.]*)", ve) or \
                    re.search(r"([+-]?\d[\d.]*)\s*$", ve)
                cand = {"form": "power_of_dose" if "dose" in ve.lower() else "constant",
                        "theta": exp.group(1) if exp else g["value"],
                        "value_expression": ve or None, "rse_percent": g["rse"],
                        "label_verbatim": base, "source": g["sources"]}
                cur = model["bioavailability"]
                if cur is None or (cand["value_expression"] and not cur.get("value_expression")):
                    model["bioavailability"] = cand
                # The model-level block is for consumers that rebuild dosing; the row is ALSO a
                # reported parameter and the ontology has codes for it (Frel/Fab), so emit it as
                # one too. Dose-dependent bioavailability is an EQUATION, not a scalar.
                _lkf = link_parameter(base, role_hint="bioavailability", unit=g["unit"],
                                      make_backend_fn=make_backend_fn,
                                      caption=_cap_for(base))
                if _lkf["parameter_id"] != NIL_ID and (compound, _lkf["parameter_id"]) not in param_index:
                    _fe = {"parameter_id": _lkf["parameter_id"],
                           "parameter_name": _lkf["parameter_name"],
                           "name": _lkf["parameter_name"] or base, "category_id": _lkf["category_id"],
                           "link_method": _lkf["link_method"],
                           "link_confidence": _lkf["link_confidence"],
                           "label_verbatim": base, "compound": compound,
                           "value": None if ve else g["value"],
                           "value_expression": ve or None,
                           "value_kind": "equation" if ve else "scalar",
                           "rse_percent": g["rse"], "unit_verbatim": "" if ve else g["unit"],
                           "covariate_effects": [], "iiv": None, "source": g["sources"]}
                    if ve:
                        _fe["equation"] = ve
                    model["parameters"].append(_fe)
                    param_index[(compound, _lkf["parameter_id"])] = _fe
                continue

            # Drop value-less label fragments ('k a', 'V c', 'SEM', 'CV', 'Weight' …) BEFORE
            # the ontology link so they never trigger an LLM link call or pollute the model.
            if _num(g["value"]) is None and not g["value_expression"]:
                m = _SECTION_UNIT_RE.search(base)
                if m:
                    section_unit = m.group(1).strip()
                flags.append(f"dropped value-less row: {base!r}"
                             + (f" (captured trailing unit {section_unit!r} for child rows)"
                                if m else ""))
                continue

            # Step 1 — units: canonical string (equality, vendored normaliser) + dimension
            # (validation, pint); verbatim kept. Known vision/OCR glitches (h-1, /h/l) are
            # prenormalised first; the true printed form stays in unit_verbatim for audit.
            inherited_section_unit = False
            unit_from_label = False
            # Backfill #6: a unit printed in THIS row's own label/column header that transcribe
            # missed (unbalanced paren / trailing footnote — 'CL (L/h)ᵇ', 'θ CL (L/h/70 kg') is
            # the strongest source; recover it before falling back to the section unit.
            if g["unit"] and _is_parameter_symbol(g["unit"]):
                flags.append(f"{base!r}: unit {g['unit']!r} is a parameter symbol — dropped")
                g["unit"] = ""
            if not g["unit"] and not _BARE_SYMBOL_RE.match(base.strip()):
                own = _unit_from_label(base)
                if own:
                    g["unit"] = own
                    unit_from_label = True
            if not g["unit"] and section_unit and not _BARE_SYMBOL_RE.match(base.strip()):
                g["unit"] = section_unit
                inherited_section_unit = True
            if g["unit"] and _BODY_SIZE_REF_RE.search(g["unit"].lower()):
                flags.append(f"{base!r}: unit {g['unit']!r} — value taken at the paper's "
                             f"reference body size")
            norm_fn = _unit_normaliser()
            unit_clean = _prenormalize_unit(g["unit"]) if g["unit"] else ""
            unit_canon = norm_fn(unit_clean) if (norm_fn and unit_clean) else ""
            _pdim = _unit_pint_dim(g["unit"])
            unit_dim = str(_pdim) if _pdim is not None else ""

            # Step 2 — ontology entity-link (retain label_verbatim). unit_dimension is passed
            # to the LLM fallback as an advisory signal only (never overrides an exact match).
            if (_hepatic_model and compound not in _metab_set
                    and re.match(r"^\s*Q\s*[_,.]?\s*(?:c|h|hep|hepatic)\b", base, re.I)):
                lk = _mk_link("Q369", "hepatic_exchange", 0.9, onto)
                flags.append(f"linked {base!r} → Q369 (QH): hepatic ⇄ central exchange of a "
                             f"hepatic-compartment model, not the peripheral Q")
            else:
                lk = link_parameter(g["link_label"] if g.get("link_first") else base,
                                    role_hint=g.get("role", ""),
                                    unit=f"{g['unit']} (dimension: {unit_dim})" if unit_dim else g["unit"],
                                    make_backend_fn=make_backend_fn, caption=_cap_for(base))
            # A metabolite's own 'CLm1' is its ELIMINATION; only a label that says formation (or
            # names parent → metabolite, compound_rule 'formation') is a formation clearance.
            if (lk["parameter_id"] == "Q370" and compound in _metab_set
                    and g.get("compound_rule") not in ("formation", "back_conversion")
                    and g.get("row_role") != "formation_clearance"
                    and not re.search(r"form|from\b.*\bto\b", base, re.I)):
                flags.append(f"relinked {base!r} Q370 → Q22 for {compound}: a metabolite's own "
                             f"clearance is its elimination, not its formation")
                lk = _mk_link("Q22", "metabolite_elimination", 0.85, onto)
            # A metabolite row whose label carries the compound marker ('CLm1', 'V p2',
            # 'Vd DEA') may not link as printed; the compound is already on the tag, so retry
            # without the marker. Only on NIL — a label that links as printed keeps its code.
            if lk["parameter_id"] == NIL_ID and g.get("link_label"):
                _lk2 = link_parameter(g["link_label"], role_hint=g.get("role", ""),
                                      unit=f"{g['unit']} (dimension: {unit_dim})" if unit_dim else g["unit"],
                                      make_backend_fn=make_backend_fn,
                                      caption=_cap_for(base))
                if _lk2["parameter_id"] != NIL_ID:
                    flags.append(f"linked {base!r} as {g['link_label']!r} → {_lk2['parameter_id']} "
                                 f"({_lk2['parameter_name']}) for {compound} — compound marker "
                                 f"removed")
                    lk = _lk2
            # PK v3 (pk.scholarpk_v3): the reading call names a catalog Q-code per row. The
            # deterministic linker keeps the last word; the reader's code only fills a row it
            # cannot name, and never one whose printed unit contradicts the code's dimension.
            _rp = str(g.get("reader_pid") or "").strip()
            if (lk["parameter_id"] == NIL_ID and _rp in onto["id_row"]
                    and _rp not in (NIL_ID, EQVAR_ID) and not _dim_conflicts(_rp, g["unit"], onto)):
                lk = _mk_link(_rp, "reader", 0.8, onto)
                flags.append(f"linked {base!r} → {_rp} as the reading call named it "
                             f"(the label alone links to nothing)")
            if paths.toxin_mode():
                _new, _why = toxin_rules.relink_by_unit(lk["parameter_id"], base, g["unit"], onto)
                if _new == "DROP":
                    flags.append(f"dropped {base!r} → {lk['parameter_id']}: {_why}")
                    continue
                if _new and _new != lk["parameter_id"]:
                    flags.append(f"relinked {base!r} {lk['parameter_id']} → {_new}: {_why} "
                                 f"(the unit decides, not the label)")
                    lk = _mk_link(_new, "toxin_unit_relink", 0.85, onto)
            pid, pclass = lk["parameter_id"], lk["class"]
            from_table_cell = _is_table_cell_source(g["sources"])
            if from_table_cell:
                n_table_candidates += 1

            # covariate effect? A FULL/covariate-model table reports each covariate LEVEL as a
            # bare multiplier row, with no trigger phrase in the label — recognise those only in
            # that context (see _classify_covariate_label).
            _cov_ctx = (g.get("stage") in ("full", "final")
                        or bool(_COVARIATE_TABLE_RE.search(table_ctx or "")))
            cov = _classify_covariate_label(base, in_covariate_model=_cov_ctx)
            _beta = _beta_effect(base, legend_ctx)
            if _beta:
                cov = {"form": "linear_fractional", "covariate": _beta[1],
                       "reference_category": ""}
                if pid != NIL_ID:
                    flags.append(f"{base!r} is a β covariate effect on {_beta[0]}, not "
                                 f"{pid} ({lk['link_method']} link set aside)")
                pid = NIL_ID
            # A table can report distinct absorption-rate estimates by dosing condition as
            # ordinary structural rows (e.g. 'ka, fasted (h-1)'). They are not covariate
            # coefficients merely because the condition name is in the label.
            # The same holds for a bioavailability reported per dosing condition ('F fed' —
            # Mak_2023, footnote 'F fed, relative bioavailability under fed state'): it is the
            # Frel estimate for that condition, dimensionless by nature, so the unit test that
            # protects ka cannot apply; the label shape alone decides.
            # Subscript underscores are folded: vision prints Mak_2023's 'ka,fasted' as 'k_a,fasted'.
            _cond_tok = _norm_label_token(base).replace("_", "")
            if (cov and cov.get("form") == "linear_fractional"
                    and ((re.match(r"^\s*k\s*a\s*,\s*(?:fed|fasted)\b", _cond_tok, re.I)
                          and g.get("unit"))
                         or re.match(r"^\s*(?:f(?:\s*rel)?|d1?)\s*[,\s]\s*(?:fed|fasted)\s*$",
                                     _cond_tok, re.I))):
                cov = None                       # F/Frel/D (zero-order duration) per condition
            # A covariate LEVEL never links to an ontology parameter (it names a subject group,
            # not a PK quantity), so it would fall through to the NIL drop and be lost with it —
            # the whole covariate model of a full-model paper. Emit it as a Q900 equation-variable
            # row keyed by the paper's own wording, attached to the clearance it scales.
            if (cov and pid == NIL_ID and _num(g["value"]) is not None
                    and not g["unit"] and _is_table_cell_source(g["sources"])):
                # Name it after the parameter it modifies when the label says so
                # ('V_c/F-Weight power' -> theta_v1_f_weight_power), matching the symbols the
                # covariate-effect path emits; a bare level row ('Sex - male') keeps its own
                # slug, since it names no parent.
                # 'fm1~PM' (Jung_2024) names its parent before the tilde, as 'V_c/F-Weight' does
                # before the dash: unsplit it linked nothing and fell to the first clearance row
                # below, so the PM shift on logit(fm1) became exp(−0.996) on the H4 clearance
                _tilde = not _beta and "~" in base
                _head = _beta[0] if _beta else _covariate_head(base)
                _hp = link_parameter(_head) if _head and _head != base else {"parameter_id": NIL_ID}
                parent = next((x["parameter_id"] for x in model["parameters"]
                               if x["parameter_id"] == _hp.get("parameter_id")), None)
                if parent and not _tilde:
                    sym = _cov_symbol("_".join(x for x in (
                        "theta", _hp.get("parameter_name") or parent,
                        cov.get("covariate") or "cov", cov.get("reference_category") or "",
                        "power" if cov.get("form") == "power" else "") if x))
                else:
                    sym = _cov_symbol(base)
                    parent = next((x["parameter_id"] for x in model["parameters"]
                                   if x.get("category_id") == "G3"), None)
                model["parameters"].append(_mk_eqvar(
                    symbol=sym, value=g["value"], compound=compound,
                    appears_in=[parent] if parent else [], role_hint="covariate_effect",
                    covariate=cov["covariate"], form=cov["form"],
                    reference_category=cov.get("reference_category", ""),
                    rse_percent=g["rse"], source=g["sources"], expression=base))
                model["covariate_definitions"].setdefault(cov["covariate"], {"reference": None})
                flags.append(f"covariate level {base!r} → Q900:{sym} = {g['value']} "
                             f"({cov['form']} on {parent or 'the model'})")
                continue
            if cov and pid != NIL_ID and not _is_table_cell_source(g["sources"]):
                model["covariate_definitions"].setdefault(cov["covariate"], {"reference": None})
                flags.append(f"covariate {cov['covariate']} for {lk['parameter_name']} from "
                             f"footnote/prose kept as documentation only ({g['sources']})")
                continue
            if cov and pid != NIL_ID:
                # search the row's OWN label first (a tilde/ratio label like 'CL/F ~ (WT/70)'
                # states its own reference inline), then fall back to footnote/equation texts.
                center = (_center_for_parent(pid, cov.get("covariate", ""), [base] + texts)
                          if cov["form"] == "power" else None)
                effect = {"form": cov["form"], "covariate": cov["covariate"],
                          "theta": g["value"], "center": center,
                          "reference_category": cov.get("reference_category", ""),
                          "parent_parameter": lk["parameter_name"],
                          "parent_parameter_id": pid, "rse_percent": g["rse"],
                          "expression": g["value_expression"] or base,   # documentation only
                          "source": g["sources"]}
                model.setdefault("_pending_effects", []).append((compound, pid, effect))
                model["covariate_definitions"].setdefault(
                    cov["covariate"], {"reference": center if cov["form"] == "power"
                                       else cov.get("reference_category", "")})
                continue

            # Never back-fill a base typical value from a footnote/caption loose number. A
            # covariate-tagged region record that did NOT classify as a covariate effect (no
            # 'decrease/power/effect' structure) but links to a real PK code is a loose number
            # lifted from prose — emit NIL and flag, don't promote it to the base parameter.
            # (Van_2013: 'CL/F 2.92' from tab_1:footnote was the hyponatremia shift, not CL/F.)
            if g.get("is_cov") and _is_loose_region_source(g["sources"]):
                flags.append(f"NIL: refused to back-fill base {lk['parameter_name'] or base!r} "
                             f"from footnote/prose loose number {g['value']!r} (source "
                             f"{g['sources']}); the table cell was unparseable — needs review")
                continue

            # structural parameter. Drop NIL (unlinked) rows — compound headers, dose-design
            # metrics (DI/Dose50/Dosemax) etc. Flagged so a genuinely-missing PK parameter can
            # be added to the ontology, but NOT emitted as a parameter and NOT allowed to
            # block the model that the linked parameters do support.
            if pid == NIL_ID:
                # Covariate-model COEFFICIENT (θ<cov>) — paper-specific, not an ontology parameter.
                # Keep it as a named covariate_coefficient (+ infer the covariate's meaning/unit)
                # instead of dropping, so the covariate equation stays complete.
                mcoef = _THETA_COEF_RE.match(base)
                if mcoef and _num(g["value"]) is not None:
                    cov = mcoef.group(1)
                    model["covariate_coefficients"][base.strip()] = _num(g["value"])
                    model["covariate_definitions"].setdefault(cov, _covariate_meta(cov))
                    flags.append(f"kept covariate coefficient {base.strip()}={g['value']} "
                                 f"(covariate {cov}) — not an ontology parameter")
                    continue
                if from_table_cell:
                    n_table_nil += 1
                flags.append(f"dropped unlinked row (NIL): {base!r} — extend the ontology if "
                             f"this is a real PK parameter (source {g['sources']})")
                continue
            # Random-effect backstop — the label-level detector above (_random_effect_kind) misses
            # exotic spellings, but the ONTOLOGY knows: a G10 variability code is the random-effect
            # model, so route it to the right block instead of emitting a structural parameter.
            if pid in _RANDOM_EFFECT_IDS:
                kind_re = _RANDOM_EFFECT_IDS[pid]
                model[kind_re].append({"target": None, "value": g["value"],
                                       "rse_percent": g["rse"], "compound": compound,
                                       "label_verbatim": base, "source": g["sources"]})
                flags.append(f"routed {base!r} → {pid} ({lk['parameter_name']}) to "
                             f"{kind_re} — variability estimate, not a structural parameter")
                continue
            if pid in _DIAGNOSTIC_IDS:
                flags.append(f"dropped diagnostic row {base!r} → {pid} "
                             f"({lk['parameter_name']}) — reported statistic, not a parameter")
                continue

            # (c) PD guard — an effect-model code is never a popPK model parameter. Keeps a
            # mislinked or PD-table row (E0, slope, Emax/EC50, ke0) out of the PK model entirely.
            if lk.get("category_id") in _PD_CATEGORY_IDS:
                # The ontology names some parameters twice — Q306 ktr (G6, transit absorption)
                # and Q338 ktr (G13, signal transduction) share name AND synonyms — and the
                # linker can land on either. In a popPK record the PK twin is the meaning:
                # Sy_2015's 'K tr , h Ϫ1' went to Q338 and was dropped here, and the IIV row
                # 'Ktr 44.7 (%CV)' then took Q306 in its place.
                twin = _pk_twin_of(pid, onto)
                if twin:
                    flags.append(f"relinked {base!r} {pid} → {twin} — same-named PK parameter "
                                 f"preferred over the PD code in a popPK record")
                    pid = twin
                    lk = _mk_link(twin, "pd_twin_relink", lk.get("link_confidence", 0.7), onto)
            if lk.get("category_id") in _PD_CATEGORY_IDS:
                flags.append(f"dropped PD-category row {base!r} → {pid} "
                             f"({lk['parameter_name']}, category {lk.get('category_id')}) — "
                             f"pharmacodynamic parameters belong to scholarpd, not the PK model "
                             f"(source {g['sources']})")
                continue
            # (d) In a model of the DRUG's kinetics (paper_class drug_pk), a row of an
            # endogenous biomarker is the PD part's turnover, not the drug's PK: Jung_2024's PRU
            # 'K out (h−1)' = 0.006 linked as Q47 kel. A biomarker_turnover paper is left alone —
            # there the biomarker's kinetics ARE the record (pk.analyte).
            if (compound and compound.lower() in _biomarker_compounds
                    and str(screen_result.get("paper_class") or "") == "drug_pk"):
                flags.append(f"dropped biomarker row {base!r} → {pid} ({compound}) — the "
                             f"endogenous biomarker's turnover belongs to scholarpd, not the "
                             f"drug's PK model (source {g['sources']})")
                continue
            # (e) A clearance, volume or rate constant of 0 or below is not a parameter value: a
            # count or an outcome landed on a PK code (Asif_2025's 'PVL' = 0 — periventricular
            # leukomalacia cases — linked by the LLM as V, in L).
            _v0 = _num(g["value"])
            if (lk.get("class") in ("clearance", "volume", "rate") and _v0 is not None
                    and _v0 <= 0 and not g.get("value_expression")):
                flags.append(f"dropped {base!r} → {pid} = {g['value']}: a "
                             f"{lk.get('class')} of {g['value']} is not a parameter value "
                             f"(source {g['sources']})")
                continue

            # (a) Provenance rule — only a LOCATED PARAMETER SOURCE (table cell / control stream)
            # may CREATE a parameter. A figure caption or table footnote is documentation: it may
            # annotate a parameter the tables already reported, never introduce a new Q-code.
            # Without this, Fig. 1's legend minted model parameters the paper's parameter tables
            # never reported. Caption-only papers (no table-cell record at all) keep the old
            # behaviour, so a paper whose grid was unreadable can still be salvaged.
            if (table_backed and _is_loose_region_source(g["sources"])
                    and (compound, pid) not in param_index):
                flags.append(f"documentation only: {base!r} → {pid} ({lk['parameter_name']}) "
                             f"comes from {g['sources']}, not from a located parameter table — "
                             f"not emitted as a model parameter")
                continue

            # A statistic printed as the unit of a clearance/volume/rate/time row ('%', 'CV%',
            # 'RSE %', 'shrinkage %', 'fold') says the number is a variability or a ratio, not
            # the estimate. Kept, it took the parameter's slot (dedup keeps the FIRST row, so
            # the real estimate further down was dropped) and was then defaulted downstream.
            if (pclass in ("clearance", "volume", "rate", "time") and g["unit"]
                    and _STAT_UNIT_RE.fullmatch(_norm(g["unit"]).replace(" ", ""))):
                flags.append(f"dropped {base!r} → {pid}: unit {g['unit']!r} is a statistic "
                             f"(%, CV, RSE, shrinkage or fold), not a {pclass} — the row is a "
                             f"variability or a ratio, not the estimate")
                _log_unit_gap(stem, pid, base, g["unit"], "statistic")
                continue

            if pid in onto["apparent"]:
                apparent = True

            # Step 1 guards (unit_canon / unit_dim computed above)
            if inherited_section_unit:
                flags.append(f"unit {g['unit']!r} inherited from a section-header row for "
                             f"{lk['parameter_name'] or base} (not printed on this row itself) — "
                             f"see the unit_dimension_mismatch check below if this is wrong")
            if g["unit"] and _bad_canonical(unit_canon):
                flags.append(f"unit_normalisation_failed: {g['unit']!r} → {unit_canon!r} "
                             f"({lk['parameter_name'] or base})")
            if g["unit"] and not unit_dim:
                flags.append(f"unit_dimension_unknown: {g['unit']!r} ({lk['parameter_name'] or base})")
            # the row kept a fragment of the label's fuller unit, and only the label's unit has
            # the code's dimension: 'V1 (mg/kg)/(μg/mL)' stored with 'μg/mL' (Patel_2019)
            if g["unit"] and not _BARE_SYMBOL_RE.match(base.strip()):
                own = _unit_from_label(base)
                if own and _truncated_unit(g["unit"], own, _ontology_pint_dim(pid, onto)):
                    flags.append(f"{base!r}: unit {g['unit']!r} is part of the label's "
                                 f"{own!r} — the label's unit used")
                    g["unit"] = own
                    unit_from_label = True
                    _pdim = _unit_pint_dim(own)
                    unit_dim = str(_pdim) if _pdim is not None else ""
                    _uc = _prenormalize_unit(own)
                    unit_canon = norm_fn(_uc) if (norm_fn and _uc) else ""
            # value_si retained for validate() (engineer_agent factors); reported value untouched
            _, value_si, _ = canonicalize_unit(g["value"], g["unit"], pclass, pid=pid)
            # Step 8 — ontology dimension check via pint (unit dimensionality vs ontology template)
            onto_pdim = _ontology_pint_dim(pid, onto)
            if pclass == "fraction" and value_si is not None:
                _fsi, _fnote = _fraction_si(g["value"], g["unit"], pid)
                if _fnote:
                    flags.append(f"{base!r} → {pid}: {_fnote}")
            _gap = _unit_gap_kind(g["value"], g["unit"], value_si, _pdim, onto_pdim)
            if _gap:
                _log_unit_gap(stem, pid, base, g["unit"], _gap)
            dim_ok = None
            if _pdim is not None and onto_pdim is not None:
                dim_ok = (_pdim == onto_pdim)
                if not dim_ok:
                    flags.append(f"unit_dimension_mismatch: {base!r} → {pid} "
                                 f"(unit {str(_pdim)!r} vs ontology {str(onto_pdim)!r}) — route to review")
            # Dedup: one structural parameter per (compound, parameter_id). A repeated id
            # is usually a footnote shift/value mis-read as a second base parameter (e.g. a
            # 'CL/F decrease … 2.92' row appearing as a 2nd CL/F). Keep the FIRST (the typical
            # value) so covariate effects attach to it, not to the duplicate.
            # A three-compartment table numbers its intercompartmental clearances 'Q 1'/'Q 2'.
            # 'Q 2' alone is the usual name of THE intercompartmental clearance (special_case →
            # Q30), but beside a Q30 already taken it is the second one (Q99), not a duplicate
            # (Dubbelboer_2025 lost Q2 = 0.009 L/kg/h this way).
            if (pid == "Q30" and (compound, "Q30") in param_index
                    and (compound, "Q99") not in param_index
                    and re.fullmatch(r"(?:q|cl|cld)\s*_?\s*[23]", _norm(_norm_label_token(base)))):
                lk = _mk_link("Q99", "second_intercompartmental", 0.9, onto)
                pid = "Q99"
                flags.append(f"{base!r} linked to Q99: a second intercompartmental clearance "
                             f"beside the Q30 already present")
            # A fraction metabolised (Q45) belongs to the metabolite it forms. A second one on a
            # metabolite that already has one, while another metabolite has none, is that other
            # metabolite's, not a duplicate: the row-role reading put Jung_2024's fm1 = 0.125
            # and fm2 = 0.96 both on clopidogrel H4 (2026-11-03 run), fm2 was dropped, and the
            # carboxylic acid lost its fraction and the fm scheme. The free metabolite is taken
            # in the screen's order. Only a fraction (0 < value <= 1) whose label is not a
            # covariate effect moves: ifosfamide Valentin_2023 also prints 'Effect of
            # aprepitant on Fm2 (θAPR_Fm2)' = 1.06, and the Q305/Q370 duplicates in the KB
            # (sodium nitrite, enoxolone) are reaction constants, not a second metabolite's edge.
            _fv = _num(g["value"])
            if ((compound, pid) in param_index and pid == "Q45" and compound in _metab_set
                    and _fv is not None and 0 < _fv <= 1
                    and not re.search(r"\beffect\b|θ|theta|\bon\s+f", base, re.I)):
                _free = [m for m in _metab_order if m != compound and (m, pid) not in param_index]
                if _free:
                    flags.append(f"{base!r} ({pid}, value {g['value']!r}) moved from {compound} "
                                 f"to {_free[0]}: a second formation parameter on one "
                                 f"metabolite while {_free[0]} has none")
                    compound = _free[0]
            if (compound, pid) in param_index:
                flags.append(f"dropped duplicate {pid} ({base!r}, value {g['value']!r}) — "
                             f"already have one for this compound")
                # Kept on the record so a reviewer sees what was not used (a second
                # half-life, a fed-state ka …), and a SECOND formation parameter with a
                # different value on one metabolite is a conflict, not a duplicate: which
                # value forms the metabolite is unknown, so the record goes to review.
                _kept = param_index[(compound, pid)]
                if _num(_kept.get("value")) != _fv:
                    model.setdefault("dropped_duplicates", []).append(
                        {"parameter_id": pid, "compound": compound, "label_verbatim": base,
                         "value": g["value"], "unit_verbatim": g["unit"],
                         "kept_value": _kept.get("value"), "source": g["sources"]})
                    if pid in _FORMATION_PIDS and compound in _metab_set:
                        model["status"] = "route_to_review"
                        flags.append(f"conflicting {pid} for {compound}: {base!r} = "
                                     f"{g['value']!r} vs {_kept.get('label_verbatim')!r} = "
                                     f"{_kept.get('value')!r} — route to review")
                continue
            entry = {"parameter_id": pid, "parameter_name": lk["parameter_name"],
                     "name": lk["parameter_name"] or base,
                     "category_id": lk["category_id"],
                     "link_method": lk["link_method"], "link_confidence": lk["link_confidence"],
                     "label_verbatim": base, "compound": compound,
                     "value": g["value"], "value_expression": g["value_expression"],
                     "rse_percent": g["rse"], "unit_verbatim": g["unit"],
                     "ci_low": g.get("ci_low"), "ci_high": g.get("ci_high"),
                     "unit_canonical": unit_canon, "unit_dimension": unit_dim,
                     "aggregation_key": unit_canon,   # same unit across studies → one bucket
                     "value_si": value_si, "dimension_ok": dim_ok,
                     "covariate_effects": [], "iiv": None, "source": g["sources"]}
            if g.get("table_context"):
                entry["uncertainty"] = g.get("uncertainty")
                entry["uncertainties"] = g.get("uncertainties")
                entry["interval"], entry["interval_kind"] = g.get("interval"), g.get("interval_kind")
                entry["intervals"] = g.get("intervals")
                entry["table_context"] = g["table_context"]
            if inherited_section_unit:
                entry["unit_inherited"] = True
            if unit_from_label:
                entry["unit_source"] = "label"   # printed in the row's own label/header
            # Keep a covariate equation VERBATIM (never decomposed) when the row carries one, so
            # the full covariate model (multiplicative OR additive, nested, exponents) is
            # reconstructable regardless of form — and note the covariates it references.
            ve = g["value_expression"] or ""
            if ve and _COV_EQUATION_RE.search(ve):
                key = lk["parameter_name"] or base
                model["covariate_equations"][key] = ve
                for cov in re.findall(r"\(\s*([A-Za-z]\w*)\s*/\s*[\d.]", ve):
                    model["covariate_definitions"].setdefault(cov, _covariate_meta(cov))
            model["parameters"].append(entry)
            param_index[(compound, pid)] = entry

        # item #15: a table where most cells fail to link is almost certainly the WRONG
        # table (analytical/isotope/demographics table picked instead of the real PK table —
        # the ascorbic-acid Q84 AUC%ext case: 8 rows correctly dropped as NIL, but the residual
        # 1 linked cell still got built into a junk structural parameter that then failed unit-
        # dimension validation). Require a minimum sample size (avoid false positives on small,
        # genuinely-linked tables) and that almost nothing survived linking.
        if (n_table_candidates >= 4 and n_table_nil / n_table_candidates >= 0.7
                and len([p for p in model["parameters"]
                        if _is_table_cell_source(p.get("source"))]) <= 1):
            model["status"] = "route_to_review"
            flags.append(
                f"table mostly unlinked ({n_table_nil}/{n_table_candidates} table-cell rows "
                f"NIL) — likely the wrong table was located, not {n_table_candidates - n_table_nil}"
                f" genuinely-missing ontology parameter(s); route_to_review instead of building "
                f"a model from the residual linked cell(s)")

        # Unit inheritance: a parameter row that lost its '(L/h)' unit — the vision extractor
        # dropped the unit column or repeated the label without it (Roberts_2025 'Remdesivir CL'
        # vs 'CL (L/h)') — has an empty unit and would be defaulted downstream. Fill it from a
        # SIBLING parameter with the SAME Q-code that did capture a unit (same ontology id ⇒
        # same dimension), then recompute value_si so the model uses the real unit, not a default.
        unit_by_pid: dict[str, str] = {}
        for p in model["parameters"]:
            pid = p.get("parameter_id")
            if pid and pid != NIL_ID and str(p.get("unit_verbatim", "")).strip():
                unit_by_pid.setdefault(pid, p["unit_verbatim"])
        norm_fn = _unit_normaliser()
        for p in model["parameters"]:
            if str(p.get("unit_verbatim", "")).strip():
                continue
            inh = unit_by_pid.get(p.get("parameter_id"))
            if not inh:
                continue
            pclass = _class_from_dim("", p.get("parameter_name", "") or p.get("name", ""))
            uclean = _prenormalize_unit(inh)
            _, vsi, _ = canonicalize_unit(p.get("value"), inh, pclass, pid=p.get("parameter_id"))
            pdim = _unit_pint_dim(inh)
            p["unit_verbatim"] = inh
            p["unit_canonical"] = (norm_fn(uclean) if (norm_fn and uclean) else p.get("unit_canonical"))
            p["unit_dimension"] = str(pdim) if pdim is not None else p.get("unit_dimension")
            if vsi is not None:
                p["value_si"] = vsi
            p["unit_inherited"] = True
            flags.append(f"unit inherited for {p.get('name')} ({p.get('parameter_id')}): "
                         f"{inh!r} from a same-Q-code sibling (this row's label had no unit)")

        # attach pending covariate effects to their parent parameters (by parameter_id).
        # Covariate identity must be UNIQUE per (parent, covariate, reference_category): two
        # additive shifts on one parameter sharing the same identity are structurally invalid
        # (they cannot both be applied). Reject the collider and flag rather than emit it.
        _cov_seen: set[tuple] = set()
        for compound, pid, effect in model.pop("_pending_effects", []):
            p = param_index.get((compound, pid))
            ident = (compound, pid, effect.get("covariate", ""),
                     (effect.get("reference_category") or "").lower())
            if effect.get("form") == "additive_shift" and ident in _cov_seen:
                flags.append(f"dropped duplicate covariate effect {ident[2]!r}/"
                             f"{effect.get('reference_category')!r} on {pid} — ambiguous "
                             f"identity (two shifts cannot share one category)")
                continue
            _cov_seen.add(ident)
            # A covariate effect is now an equation-variable (Q900) row that references the parent
            # structural parameter via appears_in — not a nested covariate_effects entry. It carries
            # the structured form/covariate/center/theta so the engineer can rebuild scaling.
            # Symbol must name the PARENT: 'CHF NYHA 1 or 2' shifts BOTH CL/F (-6.69 l/h) and
            # Vc/F (-44.5 l) in Van_2013, and a parent-less symbol collided — the two rows share
            # one identity (compound, Q900, symbol) and one silently overwrote the other.
            sym = _cov_symbol("_".join(x for x in (
                "theta", (p or {}).get("parameter_name") or pid or "",
                effect.get("covariate") or "cov",
                effect.get("reference_category") or "",
                "power" if effect.get("form") == "power" else "") if x))
            # An ADDITIVE shift is expressed in the parent's own unit (l/h, l) — without it a
            # consumer cannot tell -6.69 l/h from a -6.69-fold factor. A power/exponent is
            # dimensionless and keeps no unit.
            _shift_unit = ((p or {}).get("unit_verbatim") or ""
                           if effect.get("form") == "additive_shift" else "")
            _theta = _num(effect.get("theta"))
            _row = _mk_eqvar(
                symbol=sym, value=effect.get("theta"), compound=compound,
                appears_in=[pid] if p is not None else [], unit=_shift_unit,
                role_hint="covariate_effect", covariate=effect.get("covariate"),
                form=effect.get("form"), center=effect.get("center"),
                reference_category=effect.get("reference_category", ""),
                rse_percent=effect.get("rse_percent"), source=effect.get("source"),
                expression=effect.get("expression"))
            if effect.get("form") == "additive_shift" and _theta is not None:
                # The SIGN of the printed number is the direction, not the label's wording.
                # Van_2013 labels the cirrhosis Vc/F row 'Decrease …' but prints +71.9, and its
                # own footnote confirms an increase (183 l vs 111 l healthy). Trust the number.
                _row["direction"] = "decrease" if _theta < 0 else "increase"
                _label = str(effect.get("expression") or "").lower()
                if _theta > 0 and re.search(r"\bdecrease|\breduction|\breduced\b", _label):
                    _row["label_sign_conflict"] = True
                    flags.append(f"{sym}: label says 'decrease' but the reported value is "
                                 f"{effect.get('theta')} (positive) — curated as an INCREASE, "
                                 f"per the printed number")
            model["parameters"].append(_row)
            if p is None:
                flags.append(f"covariate effect for {pid} has no base parameter row "
                             f"(kept as unattached equation-variable)")
        # attach IIV to its parameter (link the IIV target through the ontology too)
        for eff in model["iiv"]:
            tgt_id = link_parameter(eff["target"])["parameter_id"] if eff.get("target") else None
            # a variability row printed against the SAME row label as an estimate belongs to
            # that estimate (Jung_2024 'Q c (L/h)' beside 'Q c (L/h)'); the ontology id alone
            # picks the first parameter of that code, which for CL or Q is another molecule's
            p = next((x for x in param_index.values()
                      if eff.get("target") and x.get("iiv") is None
                      and _norm(str(x.get("label_verbatim") or "")) == _norm(str(eff["target"]))
                      and (x.get("compound") or "") == (eff.get("compound") or "")), None)
            if p is None:
                p = next((x for x in param_index.values()
                          if tgt_id and tgt_id != NIL_ID and x.get("parameter_id") == tgt_id), None)
            if p is not None and p.get("iiv") is None:
                p["iiv"] = {"value": eff["value"], "rse_percent": eff["rse_percent"],
                            **({"statistic": eff["statistic"]} if eff.get("statistic") else {}),
                            "source": eff.get("source")}

        # Salvage: when the parameter TABLE could not be read (GROBID-mangled / table_text_
        # pointer), the disposition values often survive only in the results prose as
        # `validation` records (e.g. 'CL 2', 'Vd 62'). If NO disposition structural parameter
        # was emitted, promote prose values that link to a disposition Q-code so the model is
        # build-able instead of empty (flagged, so the reviewer knows the source is prose).
        # A toxin's prose states half-lives and rate constants (Pfab_1996: thiomersal mercury
        # half-lives 2.2 and 40.5 days) — for a toxin those are salvaged too (toxin_rules A3).
        _salv_ids = (_DISPOSITION_IDS | retention.KINETIC_IDS | retention.COEF_IDS
                     if paths.toxin_mode() else _DISPOSITION_IDS)
        _has_disp = any(p.get("parameter_id") in _salv_ids for p in model["parameters"])
        if not _has_disp:
            for r in records:
                if r.get("role_hint") != "validation":
                    continue
                if r.get("is_covariate_term"):
                    continue
                # never promote a value that came from (or defaulted to) the Introduction /
                # Background — those cite other studies (Change 3d).
                if r.get("source_section") in ("introduction", "background"):
                    continue
                base = str(r.get("label_verbatim", "")).split(" — ", 1)[0].strip()
                # IIV/IOV/RUV prose reports describe variability around a structural parameter,
                # never that parameter's typical value.
                if _random_effect_kind(_norm(base)):
                    continue
                val = _num(r.get("value"))
                if val is None:
                    continue
                lk2 = link_parameter(base, unit=r.get("unit_verbatim", ""))
                if paths.toxin_mode():
                    _n2, _w2 = toxin_rules.relink_by_unit(lk2["parameter_id"], base,
                                                          r.get("unit_verbatim", ""), onto)
                    if _n2 == "DROP":
                        continue
                    if _n2:
                        lk2 = _mk_link(_n2, "toxin_unit_relink", 0.85, onto)
                pid2 = lk2["parameter_id"]
                comp2 = r.get("compound", "") or primary
                if pid2 not in _salv_ids or (comp2, pid2) in param_index:
                    continue
                uc, vsi, _ = canonicalize_unit(r.get("value"), r.get("unit_verbatim", ""), lk2["class"],
                                               pid=pid2)
                if pid2 in onto["apparent"]:
                    apparent = True
                entry = {"parameter_id": pid2, "parameter_name": lk2["parameter_name"],
                         "name": lk2["parameter_name"] or base, "category_id": lk2["category_id"],
                         "link_method": lk2["link_method"], "link_confidence": lk2["link_confidence"],
                         "label_verbatim": base, "compound": comp2, "value": r.get("value"),
                         "value_expression": None, "rse_percent": None,
                         "unit_verbatim": r.get("unit_verbatim", ""), "unit_canonical": uc,
                         "value_si": vsi, "salvaged_from_prose": True,
                         "source_section": r.get("source_section") or "results",
                         "covariate_effects": [], "iiv": None, "source": [r.get("source")]}
                model["parameters"].append(entry)
                param_index[(comp2, pid2)] = entry
                flags.append(f"salvaged {pid2} ({base!r}={r.get('value')}) from results prose "
                             f"— parameter table was unreadable")

        # A table that prints no units at all (implicit NONMEM L / h): the LLM assigns them —
        # the paper's own statement first, else the popPK convention — and every one is
        # stamped unit_source=inferred_* (implicit_units; operator policy 26 Sep 2026).
        flags += implicit_units.infer_missing_units(
            model, paper_text=metabolite_topology.paper_text(extracted_dir, stem),
            table_ctx=table_ctx, make_backend_fn=make_backend_fn)

        _recoded = _metabolite_apparent_codes(model["parameters"], screen_result, primary,
                                              _metab_set)
        flags += _recoded
        # a re-code into Q351/Q367/Q375/Q376 makes the record apparent: CL/fm is per F·fm
        if _recoded and any(p.get("parameter_id") in onto["apparent"] for p in model["parameters"]):
            apparent = True
        flags += compound_rows.normalise_metabolite_volumes(
            model["parameters"], compound_rows._molecules(screen_result)[1])

        # Step 3 — apparent-ness from the linked Q-codes (not string-sniffing). Study design
        # is recorded as an advisory flag only and never overrides the printed codes; see
        # _flag_apparent_by_design for the two ways the rewrite got this wrong.
        if not apparent:
            _flag_apparent_by_design(model, onto, flags)
        model["parameterization"] = "apparent" if apparent else "mechanistic"
        flags.append(f"apparent-ness (ontology-grounded): parameterization="
                     f"{model['parameterization']}, measured_compound={primary}")
        if apparent:
            model["invariants"] = ["F==1", "Fm==1", "no_molar_correction"]

        # Step 8 — reference round-trip: base typical values present & numeric
        for p in model["parameters"]:
            if p.get("value") is not None and _num(p["value"]) is None and not p.get("value_expression"):
                flags.append(f"round-trip: {p.get('name')} value not numeric ({p.get('value')!r})")
        # Unit issues that route a structural parameter to review (spec guardrails):
        # dimension mismatch, un-resolvable dimension (unknown), or a malformed canonical.
        def _unit_issue(p):
            # A retention coefficient (A1–A3) is a share in whatever the paper measured — Bq/g
            # dry tissue, % of intake, mg/L — so no unit is wrong for it; the engineer
            # normalises the set (retention.fit) and refuses mixed units there.
            if p.get("parameter_id") in retention.COEF_IDS:
                return False
            if p.get("dimension_ok") is False:
                return True
            if p.get("unit_verbatim") and not p.get("unit_dimension"):    # unit_dimension_unknown
                return True
            if p.get("unit_verbatim") and _bad_canonical(p.get("unit_canonical", "")):
                return True
            return False
        if any(_unit_issue(p) for p in model["parameters"]):
            model["status"] = "route_to_review"
        # block promotion when any structural link is NIL or has a unit issue
        if any(p.get("parameter_id") == NIL_ID or _unit_issue(p)
               for p in model["parameters"]):
            flags.append("held at status:extracted — NIL link or unit issue "
                         "(mismatch/unknown/normalisation-failed) present")

    # ── Step 7 — inter-compartment topology (Change 1 & 2) ────────────────────
    # Classify by TERM LINEARITY, not by the relation word or the link count. A first-order
    # directed transfer (k·A or CL·C) — unidirectional or bidirectional — is LINEAR and
    # build-able; a chain / parent→metabolite / enantiomer interconversion maps to the general
    # linear ODE builder. Only a saturable / product / time-varying term forces manual model
    # classification.
    links = _real_links(screen_result.get("links"))   # cached screens predate the filter
    compounds = [c for c in (screen_result.get("compounds") or [])
                 if str(c.get("has_parameters")).lower() == "yes"]
    # A toxin record holding only half-lives / rate constants is a retention function: the
    # screen's 'links' (two dose arms read as an interconversion, a co-exposure as an
    # 'interaction') would send it to general-linear with an unlinked edge and C8 would reject
    # it (toxin_rules B: selenic_acid Lanctôt_2017, sodium_arsenate Liu_2006).
    if (links and paths.toxin_mode()
            and not any(p.get("parameter_id") in _CL_IDS | {"Q351", "Q375", "Q66", "Q63",
                                                             "Q290", "Q64", "Q82", "Q61", "Q76"}
                        and _num(p.get("value")) is not None for p in model["parameters"])
            and retention.applies(model["parameters"], stem=str(model.get("stem") or stem or ""),
                                  toxin=True)):
        flags.append(f"toxin: {len(links)} screen link(s) set aside — the record holds only "
                     f"half-lives / rate constants, a retention function")
        links = []
    # A toxin record none of whose rows belongs to a metabolite, and none of whose screen links
    # names a transfer parameter, models one substance: the links describe chemistry (Ag2Se
    # quantum dots → silver, selenium; Tang_2016), not edges the paper estimated.
    if (links and paths.toxin_mode()
            and not any(p.get("compound") and _norm(p.get("compound")) != _norm(primary)
                        for p in model["parameters"])
            and all(link_parameter(str(l.get("link_parameter") or ""))["parameter_id"]
                    in (NIL_ID, EQVAR_ID) for l in links)):
        flags.append(f"toxin: {len(links)} screen link(s) set aside — no transfer parameter "
                     f"and no metabolite row; one substance's kinetics")
        links = []
    if links and len(compounds) >= 2:
        # Build EVERY directed link, tagging each with its transfer-parameter kind
        # (rate_constant vs clearance) so the engineer converts correctly (CL_edge = k·V).
        model_links, any_unlinked = [], False
        for l in links:
            lpv = l.get("link_parameter")
            lpl = link_parameter(lpv or "") if lpv else {"parameter_id": NIL_ID, "class": ""}
            # The formation parameter tagged with the edge's target IS the edge. Used when the
            # screen's name for the edge does not link ('CLM1' — brexpiprazole: 'Clearance
            # from brexpiprazole to DM-3412 (CLM1)' → Q370), and also when it links to a
            # formation code the target does not carry: the screen called both of Jung_2024's
            # edges 'Kfm' (Q305, a rate constant) while the paper estimates fractions
            # metabolised, fm1/fm2 (Q45) on the two metabolites.
            _tgt = str(l.get("to") or "").strip().lower()
            _tagged = [p.get("parameter_id") for p in model["parameters"]
                       if p.get("parameter_id") in _FORMATION_PIDS
                       and str(p.get("compound") or "").strip().lower() == _tgt]
            if _tagged and (lpl["parameter_id"] == NIL_ID
                            or (lpl["parameter_id"] in _FORMATION_PIDS
                                and lpl["parameter_id"] not in _tagged)):
                if lpl["parameter_id"] != NIL_ID:
                    flags.append(f"edge {l.get('from')} → {l.get('to')}: {lpv!r} "
                                 f"({lpl['parameter_id']}) relinked to {_tagged[0]}, the "
                                 f"formation parameter the metabolite carries")
                lpl = _mk_link(_tagged[0], "edge_from_tagged_parameter", 0.9, _load_ontology())
            model_links.append({
                "from": l.get("from"), "to": l.get("to"), "relation": l.get("relation"),
                "link_parameter": lpv, "link_parameter_id": lpl["parameter_id"],
                "link_parameter_kind": _link_parameter_kind(lpl.get("class", ""))})
            if lpl["parameter_id"] == NIL_ID and lpv:
                any_unlinked = True
        model["links"] = model_links

        # shared-parameter constraints (e.g. V, Kel equal for R & S enantiomers).
        shared = _shared_parameter_constraints(
            model["parameters"], [c.get("name") for c in compounds])
        if shared:
            model["shared_parameters"] = shared

        single_metab = (len(links) == 1
                        and str(links[0].get("relation") or "").lower()
                        in ("", "metabolism", "formation", "biotransformation"))
        if _prose_indicates_nonlinear(screen_result, links):
            # genuinely saturable / product / time-varying → human model classification.
            model["topology_template"] = "manual_model_class"
            model["status"] = "route_to_review"
            flags.append("topology: prose indicates saturable/MM/TMDD/time-varying kinetics "
                         "— manual_model_class")
        elif any_unlinked:
            # transfer parameter not in the ontology → can't build the edge (ontology gap,
            # NOT nonlinearity). Route to review to add Kfm/formation-rate/rate-constant.
            model["topology_template"] = "parent_metabolite" if single_metab else "general_linear"
            model["status"] = "route_to_review"
            flags.append("topology: transfer parameter unlinked (Q100) — add "
                         "Kfm/formation-rate/rate-constant to the ontology; routing to review")
        elif single_metab:
            # one central→metabolite first-order formation → the dedicated composite template.
            lp0 = model_links[0]
            model["metabolite"] = {"name": links[0].get("to"),
                                   "link_parameter": links[0].get("link_parameter"),
                                   "link_parameter_id": lp0["link_parameter_id"],
                                   "link_parameter_kind": lp0["link_parameter_kind"]}
            model["topology_template"] = "parent_metabolite"
        else:
            # ≥2 first-order transfers, interconversion, chains, non-central links, or multiple
            # metabolites → the general linear ODE builder (PK_General_Linear), NOT human review.
            model["topology_template"] = "general_linear"
            flags.append(f"topology: {len(links)} first-order transfer(s) across "
                         f"{len(compounds)} compounds → general_linear")
    elif advan_topology:
        # Structure came straight from the control stream's $SUBROUTINES ADVAN# — authoritative,
        # and the only reliable source here (control-stream THETA records carry no parameter_id,
        # so the compartment counter below would always collapse them to 1C).
        model["topology_template"] = advan_topology
    else:
        # Count DISTINCT structural volume compartments only — a real parameter row with a
        # numeric value, never an orphan covariate-effect placeholder (those carry a volume
        # parameter_id but no value). Without the guard a stray orphan Q63 inflates a 2C model
        # to 3C, which then breaks the half-life check (Van_2013).
        # A metabolite's volumes are not the parent's compartments (compound_rows tags them).
        _metab_names = set(compound_rows._molecules(screen_result)[1])
        cmt_ids = {p.get("parameter_id") for p in model["parameters"]
                   if p.get("parameter_id") in ("Q63", "Q290", "Q64", "Q82", "Q61", "Q76")
                   and p.get("value") is not None and "orphan_covariate_effect" not in p
                   and p.get("compound") not in _metab_names}
        n_cmt = len(cmt_ids)
        model["topology_template"] = {0: "1C", 1: "1C", 2: "2C", 3: "3C"}.get(min(n_cmt, 3), "1C")
        # No volume and no clearance, but phase rates or half-lives (and their coefficients,
        # or a toxicological record): a retention function R(t) = Σ A_i·exp(-λ_i t), which
        # TK_Retention builds and no compartmental template can fill.
        if n_cmt == 0 and retention.applies(
                model["parameters"], stem=str(model.get("stem") or stem or ""),
                toxin=paths.toxin_mode(), has_volume=False,
                has_clearance=any(p.get("parameter_id") in _CL_IDS | {"Q351", "Q375", "Q66"}
                                  and _num(p.get("value")) is not None
                                  for p in model["parameters"])):
            model["topology_template"] = retention.TOPOLOGY
            flags.append("topology: phase rates/half-lives with no volume or clearance — a "
                         "retention function (TK_Retention)")

    # 1.1/1.3 — the metabolites this model carries (where each is formed, how many
    # compartments) and the parent–metabolite template it fits (PK_3M_3C hepatic/first-pass,
    # PK_3M_9C central, PK_Parent_Metabolite 1C+1C). ADVISORY until the engineer has builders
    # for them: topology_template is left as it was, so nothing downstream changes today.
    _others, _metabs = compound_rows._molecules(screen_result)
    if _metabs:
        _parent = _others[0] if _others else primary
        if model.get("topology_template") in ("manual_model_class", "route_to_review"):
            _site, _ev = metabolite_topology.CENTRAL, ""
        else:
            _site, _ev = metabolite_topology.formation_site(
                metabolite_topology.paper_text(extracted_dir, stem), model["parameters"])
        model["metabolites"] = metabolite_topology.describe(
            _metabs, _parent, _real_links(screen_result.get("links")), model["parameters"], _site, _ev)
        if model.get("topology_template") in ("manual_model_class", "route_to_review"):
            model["template_fit"] = {"template": None, "pharmacolibrary": None,
                                     "reason": "nonlinear / manual model class"}
        elif model_class and model_class != "compartmental":
            # an NCA table (Grafeneder_2024), a PBPK model (Tsamandouras_2015) or a turnover
            # model (Ivaturi_2017) names a parent and a metabolite too — but has no
            # compartments to map onto a PK_3M template (row_roles' model_class)
            model["template_fit"] = {"template": None, "pharmacolibrary": None,
                                     "reason": f"{model_class} model — not a compartmental "
                                               f"parent–metabolite model"}
        else:
            model["template_fit"] = metabolite_topology.fit_template(
                model["metabolites"], _parent, _real_links(screen_result.get("links")),
                model["parameters"])
        _tf = model["template_fit"]
        flags.append(f"template fit: {_tf['pharmacolibrary'] or 'none'} — {_tf['reason']}"
                     + (f" (site {_site}: {_ev[:120]!r})" if _ev else ""))

    # #2 — advisory LLM structure classification (compartments + parameterization). Never
    # overwrites the deterministic topology; only records the verdict and flags a disagreement so
    # a reviewer can adjudicate (e.g. a stray peripheral volume inflating 1C→2C, or vice-versa).
    _struct = _llm_classify_structure(
        table_ctx, [], [p.get("name") or p.get("parameter_name") for p in model["parameters"]],
        make_backend_fn)
    if _struct:
        model["structure_hint"] = _struct
        _det_n = {"1C": 1, "2C": 2, "3C": 3}.get(model.get("topology_template"))
        if _det_n and _struct.get("compartment_count") and _struct["compartment_count"] != _det_n:
            flags.append(f"structure disagreement: deterministic {model['topology_template']} vs "
                         f"LLM {_struct['compartment_count']}C — review compartment count")

    # Amount-only compartment: a peripheral compartment defined by rate constants (a peripheral
    # OUTPUT rate kout_peripheral/Q346, e.g. Kmilk_e) with NO reported volume for it (no V2/V3).
    # Such a compartment's AMOUNT is modelable but its CONCENTRATION is not identifiable without
    # an assumed volume (e.g. Baklouti breast-milk: Vmilk not reported, set = V_central). Flag it
    # so the engineer emits an amount compartment and never invents a phantom volume.
    _pids = {p.get("parameter_id") for p in model["parameters"] if p.get("value") is not None}
    _periph_vol = _pids & {"Q64", "Q77", "Q82", "Q78"}          # V2/V3 (apparent or not)
    if ("Q346" in _pids) and not _periph_vol:
        model["amount_only_compartment"] = True
        flags.append("amount-only peripheral compartment: a peripheral output rate "
                     "(kout_peripheral) is present with no reported volume — model its AMOUNT; "
                     "concentration is not identifiable without an assumed volume")

    # Bind any prose-captured model equations to structural params (before the post-pass, which
    # reads model['covariate_equations'] to null values + emit Q900 base terms).
    _bind_model_equations(model, records, primary, flags)

    # Equation-variable model (runs AFTER topology/amount-only, which depend on structural values):
    # covariate_coefficients + covariate effects → generic Q900 rows; equation-defined structural
    # params get value=null + verbatim equation; every param gets a value_kind. Deprecates the
    # nested covariate_effects field (consumers use _eqvar_effects_for on the Q900 rows instead).
    _apply_equation_variable_model(model, flags)

    # 1-compartment volume-code normalization (covariate-independent, topology-gated). A 1C model
    # has ONE volume — no central/peripheral split — so a "central" code (V1/Q63, V1/F/Q290) that
    # came from a verbatim 'V1'/'TVV1' label is really the GENERAL volume (V/Q61, V/F/Q76). Remap
    # it (structural param + the appears_in of its Q900 equation-variable rows). Runs AFTER the
    # equation-variable post-pass so equation-defined volumes and their base terms are already
    # settled. Skip + flag when a genuine peripheral volume is present (then it is truly ≥2C) or the
    # general target already exists (dual-volume contradiction → review).
    if model.get("topology_template") == "1C":
        _V1_TO_V = {"Q63": ("Q61", "V"), "Q290": ("Q76", "V/F")}
        struct = [p for p in model["parameters"]
                  if p.get("parameter_id") != EQVAR_ID and "orphan_covariate_effect" not in p]
        present = {p.get("parameter_id") for p in struct}
        if not (present & {"Q64", "Q77", "Q82", "Q78"}):        # no real peripheral volume
            remap: dict = {}
            for p in struct:
                tgt = _V1_TO_V.get(p.get("parameter_id"))
                if not tgt:
                    continue
                code, name = tgt
                if code in present:
                    flags.append(f"1C volume {p['parameter_id']} kept: {code} already present — "
                                 f"review duplicate volume")
                    continue
                flags.append(f"1C volume normalization: {p['parameter_id']}→{code} "
                             f"(single-compartment model has no central/peripheral split; "
                             f"'{p.get('label_verbatim')}' is the general volume)")
                remap[p["parameter_id"]] = code
                p["parameter_id"], p["parameter_name"], p["name"] = code, name, name
                present.add(code)
            if remap:                                            # fix Q900 appears_in references
                for p in model["parameters"]:
                    if p.get("parameter_id") == EQVAR_ID:
                        p["appears_in"] = [remap.get(a, a) for a in (p.get("appears_in") or [])]

    _mark_pgx_covariates(model, flags)
    if paths.toxin_mode():
        _mid = [p.get("label_verbatim") for p in model["parameters"]
                if toxin_rules.is_range_midpoint(p, records)]
        if _mid:
            model["status"] = "route_to_review"
            flags.append(f"toxin: {', '.join(map(str, _mid))} printed only as a range — the "
                         f"value is the range's midpoint; route to review")
    model["interpretation_flags"] = flags
    if model["status"] == "route_to_review":
        flags.append("status held at route_to_review — not promoted")
    return model


# A covariate that is a pharmacogene, a metabolizer phenotype or a genotype.
_PGX_COVARIATE_RE = re.compile(_PHARMACOGENE_COV_RE.pattern
                               + r"|\bgenotype|\bphenotype|\ballele|\brs\d{3,}|\*\d+",
                               re.IGNORECASE)


def _mark_pgx_covariates(model: dict, flags: list) -> None:
    """Hand a pharmacogenetic covariate effect to the PGx domain.

    A genotype/phenotype coefficient ('fm1~PM' = −0.996, Jung_2024) is curated once, in the PGx
    ground truth, as the paper's equation plus θ per phenotype; the PK truth keeps the
    reference-phenotype model. The PK record still carries the row (the engineer needs it to
    simulate a phenotype), stamped domain=pgx so the PK scorer leaves it to the PGx scorer.
    Its symbol is the paper's label ('fm1~IM' → fm1_im), not a constructed theta name: two
    effects on fm1 and fm2 were both 'theta_fm_im_power', told apart only by compound."""
    for p in model.get("parameters") or []:
        if p.get("parameter_id") != EQVAR_ID or p.get("role_hint") != "covariate_effect":
            continue
        cov = " ".join(str(p.get(k) or "") for k in ("covariate", "reference_category"))
        if not _PGX_COVARIATE_RE.search(cov):
            continue
        p["domain"] = "pgx"
        expr = re.split(r"\s+[—–]\s+", str(p.get("expression") or ""))[0].strip()
        if "~" in expr:
            sym = _clean_symbol(_cov_symbol(expr.replace("~", " ")))
            if sym and sym != p.get("symbol"):
                p["symbol"] = p["label_verbatim"] = p["name"] = sym
        flags.append(f"pharmacogenetic covariate {p.get('symbol')!r} ({cov.strip()}) — PGx domain")


def _base_stem(key: str) -> str:
    """The paper stem behind an interpret/validate key: '{stem}::{population}' → '{stem}'."""
    return str(key or "").split("::", 1)[0]


# Sample-size annotations in a population column header: 'HDP (n = 17)', 'n=16', ', N 12',
# 'HV (17)'. They are not part of the population's identity and differ between papers,
# tables and re-runs, yet they used to land in the KEY — pantoprazole `Grafeneder_2024::hdp_n_17`
# beside clopidogrel's `Grafeneder_2024::hdp` for the same column (G14). Everything downstream
# (model id, docs page, truth alignment, diff_stages) hangs off the key, so strip them BEFORE
# slugging. A bare count in parentheses is dropped only when it is the whole group; a dose or
# unit in parentheses ('(5 mg/kg)') is kept.
_POP_SAMPLE_SIZE_RE = re.compile(
    r"[\s,;:]*[\[(]?\s*\bn\s*[=:]?\s*\d+\s*[\])]?"      # n = 17 / (n=17) / [N 17]
    r"|[\s,;:]*\(\s*\d+\s*\)"                                 # HV (17)
    r"|[\s,;:]*\bn\s*=\s*\d+",                                # trailing n=17 without brackets
    re.I)


_SAMPLE_SIZE_LABEL_RE = re.compile(
    r"(?:total\s+)?(?:n|no\.?\s*of\s+\w+|number\s+of\s+\w+|sample\s+size)"
    r"\s*(?:\([^)]*\))?\s*$", re.I)


def _pop_slug(label: str) -> str:
    """Filesystem/key-safe slug for a population/subgroup column label (mirrors scholarpd's
    {stem}::{abbrev} keying). '5 mg/kg' → '5_mg_kg'; 'HDP (n = 17)' → 'hdp' (G14).
    A TeX formula's preamble and commands are dropped first (a PMC header 'Sh\\documentclass
    [12pt]{minimal} \\usepackage{amsmath} … $$\\eta$$ … η%' keyed ibuprofen Morse_2022 as
    'sh_documentclass_12pt_minimal_usepackage_…'), and the slug is cut at 60 characters, past
    every population key in the KB (the longest is 54)."""
    raw = re.sub(r"\\documentclass.*?\\begin\{document\}|\\end\{document\}", " ",
                 str(label or ""), flags=re.S)
    raw = re.sub(r"\\[A-Za-z]+|\$", " ", raw)
    stripped = _POP_SAMPLE_SIZE_RE.sub("", raw)
    if not stripped.strip():          # the header WAS the count ('n = 17') — keep something
        stripped = raw
    s = re.sub(r"[^a-z0-9]+", "_", stripped.lower()).strip("_")
    if len(s) > 60:
        s = s[:60].rsplit("_", 1)[0] or s[:60]
    return s or "pop"


def _tag_population_from_parent(records: list[dict]) -> list[dict]:
    """Vision / whole-paper LLM records carry the population or dose arm in
    `parent_parameter_verbatim` ('IBU05') instead of the ' — COL' label suffix the table parser
    emits. _population_split keys on the suffix, so untagged rows look column-less and leak into
    EVERY population (every arm inheriting every arm's ka). Rewrite such a row's label to
    '{base} — {pop}' whenever its parent matches a population column the table rows already
    established. Returns a new record list (inputs are not mutated)."""
    cols = {c for c in (_col_of(r.get("label_verbatim", "")) for r in records)
            if c and not _is_unc_col(c)}
    if not cols:
        return records
    out = []
    for r in records:
        parent = str(r.get("parent_parameter_verbatim") or "").strip()
        label = str(r.get("label_verbatim") or "").strip()
        if label and parent and parent.lower() in cols and not _col_of(label):
            r = {**r, "label_verbatim": f"{label} — {parent}", "parent_parameter_verbatim": None}
        out.append(r)
    return out


# ── split-axis classification ────────────────────────────────────────────────────────────────
# Several estimate columns side by side can mean THREE different things, and they must not be
# treated alike:
#   subgroup     a population / dose arm — each column IS its own model     (Brown_1998 IBU05/IBU10)
#   stage        a model-building stage of the SAME population — base (no covariates) vs full
#                (all covariates) vs final (post-selection). Also its own model, but keyed by
#                stage, not by population.                                  (Carlsson_2018 S2/S3)
#   sensitivity  a perturbation of one model (ka ±25%, outliers excluded, alternative estimation
#                run). NOT a model — extracting it mints phantom populations. (Carlsson_2018 S4)
_STAGE_BASE_RE = re.compile(r"\bbase(line)?\s*(pk\s*)?model\b|\bstructural\s*model\b|\bbase\b(?!\s*line\s*charac)",
                            re.IGNORECASE)
_STAGE_FULL_RE = re.compile(r"\bfull\s*(pk\s*|population\s*)?model\b|\bfull\b|\bcovariate\s*model\b|"
                            r"\ball\s*covariates\b", re.IGNORECASE)
_STAGE_FINAL_RE = re.compile(r"\bfinal\s*(pk\s*|population\s*)?model\b|\bfinal\b|\breduced\s*model\b",
                             re.IGNORECASE)
# A column header that names WHAT KIND of number the column holds, or a table-structure column —
# never WHO the parameters describe. Yesterday's dg logs split Kim_2017 into the "populations"
# 'symbol', 'unit', 'parameter'; Igarashi_2021 into 'mean' and 'standard error of the mean';
# others into 'iiv (%)', 'shrinkage (%)', 'bulk ess', a bare '902.06'. _is_rse_col only knows
# the abbreviated forms and _is_diag_col only diagnostics, so each of these became a model of
# its own and validate passed it (consistency=1.0).
#
# Two kinds are told apart. An ANNOTATION column (symbol, unit, SE, RSE, IIV, shrinkage …)
# is never a model: it is dropped from a split and a "population" so named is rejected. An
# ESTIMATE-LIKE column ('typical value', 'population mean', 'parameter estimates (RSE %)') IS
# the model's value column — it stays a split candidate, because dropping it loses the model
# itself when the table's other columns are categories or a literature comparison (Jung_2024:
# 'population mean' beside fm1…fmothers; Sinnappah_2020: 'parameter estimates' beside 'Duong
# et al'). Matched as a WHOLE header (a trailing unit/percent/paren allowed), so 'Japanese
# analysis' or 'single dose' is untouched.
_ANNOTATION_HEADER_RE = re.compile(
    r"^\s*(?:"
    r"symbols?|units?|parameters?(?:\s*names?)?|definitions?|descriptions?|abbreviations?|"
    r"(?:standard|std\.?)\s*(?:errors?|deviations?)(?:\s+of\s+the\s+mean)?|"
    r"s\.?e\.?m?\.?|s\.?d\.?|%?\s*r\.?s\.?e\.?%?|%?\s*cv%?|"
    r"(?:%\s*)?(?:iiv|bsv|iov|isv)(?:\s*\(?%\)?)?|"
    r"inter-?(?:individual|subject|occasion)\s+variability|residual\s+variability|"
    r"(?:eta|η)?[- ]?shrinkage|(?:bulk|tail)\s+ess|ess|r-?hat|ȓ|r̂|"
    r"[-−]?\s*2\s*log-?likelihood|ofv|p[- ]?values?|sources?|references?|nonmem|models?"
    r")\s*(?:[\[(][^\])]*[\])])?\s*(?:%|\(%\)|\[%\])?\s*$", re.IGNORECASE)
_NUMERIC_HEADER_RE = re.compile(r"^[\s\d.,±+\-−–%/()]+$")
# Token form for composite headers ('interindividual variability (%)', 'standard error of the
# mean'): every word is an annotation word or filler, and none is an estimate word.
_ANNOT_TOKENS = {"se", "sem", "sd", "rse", "cv", "ci", "standard", "error", "errors",
                 "deviation", "iiv", "bsv", "iov", "shrinkage", "eta", "ess", "symbol",
                 "symbols", "unit", "units", "definition", "definitions", "variability",
                 "interindividual", "intersubject", "residual"}
_ESTIMATE_TOKENS = {"estimate", "estimates", "estimated", "value", "values", "typical", "mean",
                    "means", "average", "median"}
_FILLER_TOKENS = {"population", "pk", "model", "models", "final", "base", "full", "parameter",
                  "parameters", "covariate", "covariates", "of", "the", "and", "name", "names",
                  "a", "b", "c", "with", "s", "e", "m", "d", "rsd"}


def _is_structural_header(col: str) -> bool:
    """True when a column header is an ANNOTATION of the estimates ('symbol', 'unit',
    'standard error of the mean', 'iiv (%)') or a bare number — a column that is never a
    model, so never a population of its own. An estimate-like header ('typical value',
    'population mean') is NOT structural: see the note above."""
    c = _norm(col)
    if not c:
        return False
    c = re.sub(r"(?<![a-z])([a-z])\.(?=[a-z]\.|\s|$|\()", r"\1", c)   # 'i.i.v.' → 'iiv', 's.e.' → 'se'
    if _ANNOTATION_HEADER_RE.match(c) or _NUMERIC_HEADER_RE.match(c):
        return True
    toks = [t for t in re.split(r"[^a-z0-9%]+", c) if t and not re.fullmatch(r"[\d.%]+", t)]
    if any(t in _ESTIMATE_TOKENS for t in toks):
        return False
    return bool(toks) and any(t in _ANNOT_TOKENS for t in toks) \
        and all(t in _ANNOT_TOKENS or t in _FILLER_TOKENS for t in toks)


_SENSITIVITY_RE = re.compile(
    r"[-+±]\s*\d+\s*%|\bsensitivity\b|\bexclud\w*\b|\bwithout\b|\bomitting\b|\boutlier\w*\b|"
    r"\balternative\b|\bscenario\b|\bperturb\w*\b|\bre-?estimat\w*\b|\bassum\w+\b|\bbootstrap\b",
    re.IGNORECASE)


def _decat(s) -> str:
    """Separate a glued caption label from its text ('S4Sensitivity' → 'S4 Sensitivity') so
    word-boundary matching works on captions assembled from Word runs."""
    return re.sub(r"(?<=[0-9])(?=[A-Z])", " ", str(s or ""))


def _stage_of(col: str) -> str | None:
    """'base' | 'full' | 'final' when a column label names a model-building stage, else None.
    'final' is tested first: Carlsson_2018 S4 heads its reference column 'Final model (full
    model)', which is the final one — the parenthetical only says the final model IS the full."""
    c = _decat(col)
    if _SENSITIVITY_RE.search(c):
        return None
    if _STAGE_FINAL_RE.search(c):
        return "final"
    if _STAGE_FULL_RE.search(c):
        return "full"
    if _STAGE_BASE_RE.search(c):
        return "base"
    return None


def _llm_split_axis(cols: list[str], caption: str, make_backend_fn) -> dict:
    """One gated LLM call: classify each estimate column as subgroup | stage | sensitivity.
    Empty when no backend, so the deterministic keyword verdict stands (no regression)."""
    if make_backend_fn is None or not cols:
        return {}
    try:
        resp = make_backend_fn().complete(
            "A population-PK parameter table puts several ESTIMATE columns side by side. Classify "
            "each column header as exactly one of: 'subgroup' (a distinct study population, dose "
            "arm, drug or subgroup — its own model), 'stage' (a model-building stage of the SAME "
            "population: base/structural model without covariates, full model with all covariates, "
            "final model after selection), 'sensitivity' (a robustness variant of one model: a "
            "parameter fixed to another value, outliers excluded, a re-run under an alternative "
            "assumption or scenario), or 'statistic' (not a model at all: the column holds a "
            "statistic or annotation of the estimates — standard error, RSE, CV, IIV, shrinkage, "
            "a unit, a symbol, a parameter definition; NOT the estimate column itself). An "
            "alternative ESTIMATION ALGORITHM (SAEM vs FOCEi vs "
            "bootstrap of the same model) is NOT a sensitivity variant — it reports a complete "
            "parameter set, so classify it as 'subgroup'. Use the caption for context. Reply one "
            "line per column as 'header = class'. No other text.",
            f"caption: {caption[:300]}\ncolumns:\n" + "\n".join(str(c) for c in cols))
    except Exception:
        return {}
    out = {}
    for line in (resp or "").splitlines():
        m = re.match(r"\s*(.+?)\s*=\s*(subgroup|stage|sensitivity|statistic)\s*$", line,
                     re.IGNORECASE)
        if m:
            out[m.group(1).strip().lower()] = m.group(2).lower()
    return out


def _classify_split_axis(cols: list[str], caption: str = "", make_backend_fn=None) -> dict:
    """{column_lower: 'subgroup'|'stage'|'sensitivity'} for the estimate columns of a split.

    Deterministic keywords decide first and are authoritative (a '±25%' or 'base model' header is
    not a judgement call); the LLM only classifies what the keywords left as the 'subgroup'
    default, so with no backend the behaviour is the old all-subgroups split."""
    verdict, unknown = {}, []
    for c in cols:
        if _is_structural_header(c):
            verdict[c] = "statistic"
        elif _SENSITIVITY_RE.search(c):
            verdict[c] = "sensitivity"
        elif _stage_of(c):
            verdict[c] = "stage"
        else:
            unknown.append(c)
    if unknown:
        llm = _llm_split_axis(unknown, caption, make_backend_fn)
        for c in unknown:
            v = llm.get(c.lower(), "subgroup")
            # The model may call an ESTIMATE column 'statistic' because its header also names
            # the uncertainty ('Parameter estimates (RSE %)' — Sinnappah_2020, which lost its
            # split and every truth key with it). A header with an estimate word is the model's
            # value column whatever the verdict says; only the deterministic rule above may
            # class it, and it did not.
            if v == "statistic" and any(t in _ESTIMATE_TOKENS
                                        for t in re.split(r"[^a-z0-9%]+", _norm(c))):
                v = "subgroup"
            verdict[c] = v
    # A lone 'stage' column among subgroups is a mis-fire (e.g. one arm literally named 'Final
    # dose'): a stage split needs at least two stages to compare.
    if sum(1 for v in verdict.values() if v == "stage") < 2:
        verdict = {c: ("subgroup" if v == "stage" else v) for c, v in verdict.items()}
    # A sensitivity column perturbs a REFERENCE model, so at least one column must survive as that
    # reference. If every estimate column classified as 'sensitivity' the verdict is wrong (they
    # are the models) — demote them all rather than extract nothing. 'statistic' columns are
    # exempt: all-statistic ('estimate' + 'standard error') simply means ONE model, no split.
    if verdict and all(v == "sensitivity" for v in verdict.values()):
        verdict = {c: "subgroup" for c in verdict}
    return verdict


def _estimate_columns(records: list[dict]) -> dict:
    """{estimate column → its distinct base parameter labels}. An estimate column is a value
    column that is NOT an RSE/SEM or a CI/interval column."""
    from collections import defaultdict
    est: dict[str, set] = defaultdict(set)
    for r in records:
        if r.get("role_hint") not in ("structural", "covariate", "bioavailability"):
            continue
        col = _col_of(r.get("label_verbatim", ""))
        if r.get("table_parser_version") and re.fullmatch(
                r"(?:population )?(?:mean|median|typical value)(?:\s*\([^)]*\))?", col, re.I):
            continue  # A statistic is not a population/model-instance axis.
        if not col or _is_rse_col(col) or _is_interval_col(col):
            continue
        base = str(r.get("label_verbatim", "")).split(" — ", 1)[0].strip()
        if base:
            est[col].add(base)
    return est


def _stage_split(records: list[dict]) -> dict:
    """{stage: records} when the paper reports its model-building stages in SEPARATE TABLES
    (base model in one, full model in another) — the cross-table counterpart of the column-level
    stage split. Records carrying no stage tag (prose, footnotes, a shared table) go to every
    stage. Returns {} unless at least two distinct stages were tagged."""
    stages = {r.get("model_stage") for r in records if r.get("model_stage")}
    if len(stages) < 2:
        return {}
    return {s: [r for r in records if r.get("model_stage") in (None, "", s)]
            for s in sorted(stages)}


# Words that say what KIND of number a column holds, not WHICH model it belongs to. Stripped
# before pairing a statistic column with its estimate column, so 'SAEM %RSE' and 'SAEM Estimates'
# are recognised as the same model's value and uncertainty.
_COL_STAT_WORDS = {"estimate", "estimates", "est", "rse", "%rse", "rse%", "ci", "95%", "90%",
                   "sem", "%sem", "se", "sd", "iqr", "range", "bootstrap", "median", "mean",
                   "value", "values", "interval", "confidence", "percent", "%"}


def _col_tokens(col: str) -> set:
    """The model-identifying tokens of a column header (statistic words removed)."""
    return {t for t in re.split(r"[^a-z0-9]+", _norm(col or "")) if t and t not in _COL_STAT_WORDS}


def _companion_columns(cols, pops) -> dict:
    """{rse_or_ci_column: the estimate column it qualifies}.

    A split parameter table repeats the statistic per model — 'SAEM Estimates' + 'SAEM %RSE',
    'FOCEi Estimates' + 'FOCEi %RSE' — so a %RSE column belongs to the estimate column it shares
    its qualifier with. Without this pairing _population_split hands each model ONLY its own
    column, the companion never reaches interpret_paper, and every parameter of a split model
    comes out with rse_percent=None even though the paper printed one.

    Matched on shared non-statistic tokens; an ambiguous column (no unique best match) is left
    unassigned, since attaching an uncertainty to the wrong model is worse than omitting it.
    """
    out = {}
    pop_toks = {p: _col_tokens(p) for p in pops}
    for c in cols:
        if not c or c in pops or not (_is_rse_col(c) or _is_interval_col(c)):
            continue
        ct = _col_tokens(c)
        if not ct:
            continue
        scored = sorted(((len(ct & t), p) for p, t in pop_toks.items()), reverse=True)
        if scored and scored[0][0] > 0 and (len(scored) == 1 or scored[0][0] > scored[1][0]):
            out[c] = scored[0][1]
    return out


def _population_split(records: list[dict], axis: dict | None = None) -> dict:
    """Detect a paper that reports SEVERAL popPK models side by side — one per ESTIMATE column of
    the parameter table (e.g. a '5 mg/kg' and a '10 mg/kg' dose arm, each with its own CL/V).
    Returns {column: records_for_that_column}; the shared, column-less records go to every model.
    Returns {} for the normal single-model paper.

    A split is only declared when ≥2 estimate columns each carry ≥2 distinct structural parameters
    (a real model per column), so a stray second column never triggers it. *axis* (from
    _classify_split_axis) drops SENSITIVITY columns before the count — a robustness variant is a
    perturbation of one model, not a model of its own."""
    est = _estimate_columns(records)
    axis = axis or {}
    pops = [c for c, bases in est.items()
            if len(bases) >= 2
            and axis.get(c, "subgroup") not in ("sensitivity", "statistic")
            and not _is_structural_header(c)]
    if len(pops) < 2:
        return {}
    out = {}
    all_cols = {_col_of(r.get("label_verbatim", "")) for r in records}
    companion = _companion_columns(all_cols, pops)   # 'saem %rse' → 'saem estimates'
    for p in pops:                                  # each model: its own column + companions + shared
        keep = {"", p} | {c for c, tgt in companion.items() if tgt == p}
        out[p] = [r for r in records if _col_of(r.get("label_verbatim", "")) in keep]
    return out


def _record_table(r: dict) -> str:
    src = r.get("source")
    src = src[0] if isinstance(src, list) and src else src
    return re.split(r":(?:row|header)\d", str(src or ""), 1)[0]


def _unsplit_table_records(records: list[dict], pops: dict) -> list[dict]:
    """Records of a table that carries NONE of the population columns. Jung_2024 (clopidogrel)
    prints the model in Table 2 and the fractions metabolised per CYP2C19 phenotype in Table 3;
    the phenotype columns split the paper, and every Table 2 row — not a phenotype column and
    not column-less — was dropped from all three models (clopidogrel 0.72 → 0.00). Such a table
    is the paper's base model."""
    split_tables = {_record_table(r) for recs in pops.values() for r in recs
                    if _col_of(r.get("label_verbatim", ""))}
    return [r for r in records if _record_table(r) not in split_tables]


def _fm_metabolite(suffix: str, metabolites: list[str], parent: str) -> str | None:
    """The metabolite an fm symbol's suffix names: 'H4' → 'clopidogrel H4', 'carbo' →
    'clopidogrel carboxylic acid'. A token of the name that the suffix abbreviates, never the
    parent's own name; None unless exactly one metabolite matches."""
    suf = suffix.strip().lower()
    if len(suf) < 2 or suf.isdigit():
        return None
    par = _norm(parent)
    hits = {m for m in metabolites
            for t in re.findall(r"[a-z0-9]+", _norm(m))
            if t != par and len(t) >= 2 and (t.startswith(suf) or suf == t)}
    return hits.pop() if len(hits) == 1 else None


def _phenotype_supplement(stem: str, pcol: str, records: list[dict], base: dict) -> dict:
    """A metabolizer phenotype's own values, kept beside the paper's base model.

    Jung_2024 Table 3 gives fm1, fm2, fmH4, fmcarbo and fmothers per CYP2C19 phenotype. Read as
    an ordinary model, the fm rows all linked to Q45, collided as duplicates, and the record —
    no volume, no clearance — was rejected as 'not a compartmental model'; all 15 values were
    lost. A phenotype's row is the base model's quantity in that phenotype: an fm symbol stays
    the paper's symbol (Q900), an fm named after a metabolite ('fmH4') is that metabolite's
    fraction (Q45), anything else links as printed."""
    onto = _load_ontology()
    parent = str(base.get("measured_compound") or "")
    mets = [str(m.get("name")) for m in (base.get("metabolites") or [])
            if isinstance(m, dict) and m.get("name")]
    mets += [str(p.get("compound")) for p in base.get("parameters") or []
             if p.get("compound") and str(p.get("compound")) not in mets
             and _norm(p.get("compound")) != _norm(parent)]
    params, seen, flags = [], set(), []
    for r in records:
        if r.get("statistic") not in (None, "estimate") or _num(r.get("value")) is None:
            continue
        label = str(r.get("label_verbatim") or "").split(" — ", 1)[0].strip()
        src = r.get("source")
        m = re.match(r"(?i)^f\s*m[\s_]*(.*)$", label)
        if m:
            met = _fm_metabolite(re.sub(r"[^A-Za-z0-9]", "", m.group(1)), mets, parent)
            if met:
                row = {**_mk_link("Q45", "phenotype_fm", 0.9, onto), "name": "fm",
                       "label_verbatim": label, "compound": met, "value": str(r["value"]),
                       "value_kind": "scalar", "unit_verbatim": r.get("unit_verbatim") or "",
                       "source": src if isinstance(src, list) else [src]}
                row.pop("class", None)
            else:
                row = _mk_eqvar(symbol=label, value=str(r["value"]), compound=None,
                                role_hint="fraction_metabolized", source=src)
        else:
            lk = link_parameter(label)
            if lk["parameter_id"] == NIL_ID:
                row = _mk_eqvar(symbol=label, value=str(r["value"]), compound=None, source=src)
            else:
                row = {**lk, "name": lk["parameter_name"] or label, "label_verbatim": label,
                       "compound": r.get("compound") or parent, "value": str(r["value"]),
                       "value_kind": "scalar", "unit_verbatim": r.get("unit_verbatim") or "",
                       "source": src if isinstance(src, list) else [src]}
                row.pop("class", None)
        key = (row["parameter_id"], row.get("symbol") or "", str(row.get("compound") or ""))
        if key in seen:
            flags.append(f"dropped repeated {label!r} for phenotype {pcol!r}")
            continue
        seen.add(key)
        params.append(row)
    return {"stem": stem, "measured_compound": parent, "population": pcol,
            "split_column": pcol, "supplement_of": stem, "phenotype": pcol,
            "parameterization": base.get("parameterization"), "parameters": params,
            "metabolites": base.get("metabolites") or [], "status": "extracted",
            "interpretation_flags": flags + [
                f"phenotype supplement: '{pcol}' values of {stem}'s base model "
                f"({len(params)} parameter(s)) — combine with that model, not a model on its own"]}


def _llm_other_drugs(drug: str, labels: list[str], make_backend_fn) -> set[str]:
    """One gated LLM call: of these population/row labels, which denote a DIFFERENT drug (not
    *drug* nor a dose/subgroup of it)? A multi-drug comparison table (Brown_1998: APAP / IBU05 /
    IBU10 for an ibuprofen paper) tabulates other drugs' parameters that must not be extracted as
    the target's. Returns the labels that are a different drug (empty without a backend)."""
    if make_backend_fn is None or not labels:
        return set()
    try:
        resp = make_backend_fn().complete(
            f"The target drug is {drug!r}. For each label below, say whether it denotes a DIFFERENT "
            f"drug (a different active substance) rather than {drug} itself or a dose/subgroup of "
            f"{drug} (e.g. '5 mg/kg', 'elderly', a genotype). Labels may be abbreviations (APAP = "
            f"acetaminophen, ASA = aspirin, IBU = ibuprofen). Reply ONLY with the labels that are a "
            f"DIFFERENT drug, comma-separated, or 'none'.\nLabels: " + " | ".join(labels), "")
    except Exception:
        return set()
    r = str(resp or "").strip().lower()
    if not r or r == "none":
        return set()
    return {l for l in labels if _norm(l) and _norm(l) in _norm(r)}


def _drug_populations(drug: str, drug_dir, pops: dict, make_backend_fn) -> tuple[dict, list]:
    """Filter transposed-table populations to the TARGET drug's. Keep a population whose label
    matches the drug's name set; a label that names a DIFFERENT drug (LLM-classified when a backend
    is available) is dropped. Subgroup descriptors that name no drug are kept. Returns (kept, dropped)."""
    names = _drug_name_set(drug_dir, drug)
    kept, ambiguous = {}, []
    for p, recs in pops.items():
        n = _norm(p)
        if n and any(nm in n or n in nm for nm in names):
            kept[p] = recs                                  # clearly the target drug
        else:
            ambiguous.append(p)
    others = _llm_other_drugs(drug, ambiguous, make_backend_fn)
    dropped = []
    for p in ambiguous:
        if p in others:
            dropped.append(p)
        else:
            kept[p] = pops[p]                               # subgroup / not a different drug → keep
    return kept, dropped


def interpret(drug: str, transcribed: dict, *,
              backend: str = DEFAULT_BACKEND,
              model: str | None = None,
              ollama_url: str = ollama_host(),
              force: bool = False,
              cache_suffix: str = "",
              **_) -> dict:
    """Interpret each paper's verbatim records into a structured model. Returns {key: model} and
    caches to papers/_interpretv2.yaml. A paper reporting several populations/subgroups yields one
    model per population, keyed {stem}::{population} (like scholarpd); a normal paper keys by {stem}."""
    drug_dir = paths.find_drug_dir(slugify(drug))
    pdir = papers_dir(drug)
    extracted_dir = drug_dir / "extracted"

    screen_cache, loc_cache = {}, {}
    if (pdir / _sfx(SCREEN_FILE, cache_suffix)).is_file():
        screen_cache = yaml.safe_load((pdir / _sfx(SCREEN_FILE, cache_suffix)).read_text(encoding="utf-8")) or {}
    if (pdir / LOCATE_FILE).is_file():          # locate is deterministic → shared, no suffix
        loc_cache = yaml.safe_load((pdir / LOCATE_FILE).read_text(encoding="utf-8")) or {}

    cache_path = pdir / _sfx(INTERPRET_FILE, cache_suffix)
    results: dict = {}
    if cache_path.is_file():
        try:
            results = yaml.safe_load(cache_path.read_text(encoding="utf-8")) or {}
        except yaml.YAMLError:
            results = {}

    def _persist():
        pdir.mkdir(parents=True, exist_ok=True)
        cache_path.write_text(yaml.safe_dump(results, allow_unicode=True, sort_keys=False,
                                             default_flow_style=False), encoding="utf-8")

    # backend falsy (None/"") → NO LLM: interpret runs fully deterministically (regex ontology
    # tiers + the deterministic topology/post-pass; the #1/#2/#3 verifiers + equation normalizer
    # are all gated on make_backend_fn). Used by the regression harness's deterministic mode.
    _mk = (lambda: make_backend(backend, model or DEFAULT_MODELS[backend], ollama_url)) if backend \
        else None

    for stem, tr in transcribed.items():
        # skip if this stem is already done (as a bare model OR as split {stem}::pop models)
        if not force and (stem in results or any(k.startswith(f"{stem}::") for k in results)):
            continue
        # Drop this stem's previous result(s) before re-interpreting. The split can CHANGE shape
        # between runs (a bare {stem} becoming {stem}::base + {stem}::full once the supplement
        # tables are read), and without a purge the superseded key lingers in the cache — where
        # truth alignment can still match it.
        for _k in [k for k in results if k == stem or k.startswith(f"{stem}::")]:
            del results[_k]
        records = _tag_population_from_parent((tr or {}).get("records", []))
        _screen, _loc = screen_cache.get(stem, {}), loc_cache.get(stem, {})
        # A substance × variant matrix — rows are congeners, the parameter is named only in the
        # caption (Aylward_2013 Table 4: dioxin half-lives) — becomes this substance's row,
        # labelled with the caption's parameter, BEFORE the population split reads its columns.
        _mf = paths.load_manifest(drug_dir) or {}
        records, _mx_notes = substance_matrix.rewrite(
            records, captions=substance_matrix.captions_by_table(tr),
            target_names=_drug_name_set(drug_dir, drug, include_short=True),
            target_common_name=str(_mf.get("generic_name") or _mf.get("common_name") or ""))
        for _n in _mx_notes:
            _log(f"[scholarv2 interpret] {stem}: {_n}", flush=True)
        if paths.toxin_mode():
            records, _tx_notes = toxin_rules.transpose_variant_tables(
                records, lambda lbl: link_parameter(lbl)["parameter_id"])
            for _n in _tx_notes:
                _log(f"[scholarv2 interpret] {stem}: {_n}", flush=True)
        # A parent–metabolite paper: which molecule each row is and what it is, read by the
        # LLM from the paper's model description (row_roles) — once per paper, before the
        # population split, since every population column shares the table's rows.
        records, _rr = row_roles.assign(
            records, _screen, paper_text=metabolite_topology.paper_text(extracted_dir, stem),
            table_ctx=_paper_table_context(extracted_dir, stem), make_backend_fn=_mk)
        # What does an extra estimate column MEAN here — another subgroup, another model-building
        # stage, or a sensitivity variant? Sensitivity columns are dropped from the split; stage
        # columns still yield one model each, but keyed by stage and tagged model_stage.
        # A substance matrix's columns are already known to be estimation methods: no LLM call.
        _variants = substance_matrix.variant_split(records)
        axis = {} if _variants else _classify_split_axis(
            sorted(_estimate_columns(records)), _paper_table_context(extracted_dir, stem), _mk)
        _dropped = sorted(c for c, k in axis.items() if k == "sensitivity")
        if _dropped:
            _log(f"[scholarv2 interpret] {stem}: ignoring sensitivity-analysis column(s) "
                 f"{', '.join(_dropped)} — perturbations of one model, not separate models",
                 flush=True)
        # a substance matrix's own estimate columns: one record per estimation method
        pops = _variants
        if pops:
            axis = {c: "variant" for c in pops}
            _log(f"[scholarv2 interpret] {stem}: estimate-method split of a substance matrix "
                 f"({', '.join(pops)})", flush=True)
        elif (pops := _stage_split(records)):
            axis = {s: "stage" for s in pops}
            _log(f"[scholarv2 interpret] {stem}: model-stage split across tables "
                 f"({', '.join(sorted(pops))})", flush=True)
        else:
            pops = _population_split(records, axis)
        _variant = bool(pops) and all(axis.get(c) == "variant" for c in pops)
        _base = (_unsplit_table_records(records, pops)
                 if pops and not _variant and not _stage_split(records) else [])
        if not any(r.get("role_hint") in ("structural", "covariate") for r in _base):
            _base = []
        staged = {c for c in pops if axis.get(c) == "stage"}
        # drop populations that are a DIFFERENT drug — stage columns too: Balakirouchenane_2020
        # prints 'Final TRA Model' (trametinib's, a co-administered drug) beside 'Base/Final
        # DAB/OHD Model', and as a second 'final' it overwrote dabrafenib's final model
        if len(pops) >= 2 and not _variant:
            pops, _other = _drug_populations(drug, drug_dir, pops, _mk)
            if _other:
                _log(f"[scholarv2 interpret] {stem}: dropped {len(_other)} population(s) of a "
                     f"different drug: {', '.join(sorted(_other))}", flush=True)
        _log(f"[scholarv2 interpret] {stem}: starting ({len(records)} record(s)"
             + (f", {len(pops)} population(s)" if pops else "")
             + " → ontology linking + topology) ...", flush=True)
        # interpret_paper always gets the REAL stem (its file lookups glob {stem}_table_*.json etc.);
        # only the RESULT key carries the population suffix. One surviving population collapses to
        # the bare stem (no split needed); zero surviving falls back to the whole record set.
        if _base and pops:
            out = interpret_paper(stem, _base, _screen, _loc,
                                  extracted_dir=extracted_dir, make_backend_fn=_mk,
                                  model_class=_rr["model_class"])
            # A model, not a stray random-effect or demographics table: needs ≥2 parameters.
            if len(out["parameters"]) < 2:
                _base = []
        if _base and pops:
            out["interpretation_flags"].append(
                f"base model from table(s) without population columns "
                f"({', '.join(sorted({_record_table(r) for r in _base}))}); "
                f"populations {', '.join(sorted(pops))} kept as separate records")
            results[stem] = out
            _persist()
            _log(f"[scholarv2 interpret] {stem}: {len(out['parameters'])} param(s), "
                 f"status={out['status']} (base model; populations split from another table)",
                 flush=True)
        if len(pops) == 1 and not _base:
            (pcol, precs), = pops.items()
            out = interpret_paper(stem, precs, _screen, _loc,
                                  extracted_dir=extracted_dir, make_backend_fn=_mk,
                                  model_class=_rr["model_class"])
            if axis.get(pcol) == "stage":
                out["model_stage"] = _stage_of(pcol)
            else:
                out["population"] = out.get("population") or pcol
            results[stem] = out
            _persist()
            _log(f"[scholarv2 interpret] {stem}: {len(out['parameters'])} param(s), "
                 f"status={out['status']} (single relevant population '{pcol}')", flush=True)
        elif len(pops) >= 2 or (pops and _base):
            for pcol, precs in sorted(pops.items()):
                if _base and _PHENOTYPE_CELL_RE.match(pcol):
                    key = f"{stem}::{_pop_slug(pcol)}"
                    out = _phenotype_supplement(stem, pcol, precs, results[stem])
                    results[key] = out
                    _persist()
                    _log(f"[scholarv2 interpret] {key}: {len(out['parameters'])} param(s) "
                         f"(phenotype supplement of {stem})", flush=True)
                    continue
                stage = (pcol if pcol in ("base", "full", "final")
                         else _stage_of(pcol)) if axis.get(pcol) == "stage" else None
                # A STAGE split is the same population modelled twice (base vs full vs final), so
                # the key carries the stage and `population` keeps its own meaning — overwriting it
                # with 'base model' would lose who the parameters describe.
                key = f"{stem}::{stage or _pop_slug(pcol)}"
                if key in results:
                    # two columns of one stage (two tables' 'final') — never overwrite a model
                    key = f"{stem}::{stage}_{_pop_slug(pcol)}" if stage else f"{key}_2"
                out = interpret_paper(stem, precs, _screen, _loc,
                                      extracted_dir=extracted_dir, make_backend_fn=_mk,
                                      model_class=_rr["model_class"])
                out["model_stage"] = stage
                if axis.get(pcol) == "variant":
                    out["estimate_variant"] = pcol      # estimation method; same population
                    out["split_column"] = pcol
                    out["interpretation_flags"].append(
                        f"estimate-method split: '{pcol}' is one of {len(pops)} estimates of "
                        f"{stem}'s substance matrix ({', '.join(pops)}); same population, "
                        f"different estimation method")
                elif stage:
                    out["interpretation_flags"].append(
                        f"model-stage split: '{pcol}' is the {stage} model of {stem} "
                        f"(paper reports {len(pops)} stages: {', '.join(sorted(pops))}); "
                        f"same population, different model-building step")
                else:
                    out["population"] = out.get("population") or pcol
                    out["split_column"] = pcol          # the table column this model came from
                    out["interpretation_flags"].append(
                        f"population split: '{pcol}' subgroup of {stem} "
                        f"(paper reports {len(pops)} populations: {', '.join(sorted(pops))})")
                results[key] = out
                _persist()
                _log(f"[scholarv2 interpret] {key}: {len(out['parameters'])} param(s), "
                     f"status={out['status']} "
                     f"({'model stage ' + stage if stage else ('estimate ' if axis.get(pcol) == 'variant' else 'population ') + repr(pcol)})",
                     flush=True)
        else:
            out = interpret_paper(stem, records, _screen, _loc,
                                  extracted_dir=extracted_dir, make_backend_fn=_mk,
                                  model_class=_rr["model_class"])
            results[stem] = out
            _persist()
            _log(f"[scholarv2 interpret] {stem}: {len(out['parameters'])} param(s), "
                  f"parameterization={out['parameterization']}, status={out['status']}, "
                  f"{len(out['interpretation_flags'])} flag(s)", flush=True)

        for key in [k for k in results if k == stem or k.startswith(f"{stem}::")]:
            if _rr["flags"]:
                results[key].setdefault("interpretation_flags", []).extend(_rr["flags"])
            if _rr["model_class"]:
                results[key]["model_class"] = _rr["model_class"]
            if _rr["genotype_groups"]:
                results[key]["genotype_groups"] = _rr["genotype_groups"]

        # Molar masses of the modelled molecules (parent: DrugBank; metabolites: the paper's own
        # value, else PubChem by the full name the paper defines) — the engineer sets them on
        # the template so a conversion forms moles, not kilograms, and C is also in mol/m3.
        _ptext = None
        _dose_by_pop: dict = {}
        for key in [k for k in results if k == stem or k.startswith(f"{stem}::")]:
            rec = results[key]
            if not rec.get("parameters"):
                continue
            if _ptext is None:
                _ptext = metabolite_topology.paper_text(extracted_dir, stem)
            rec.setdefault("interpretation_flags", []).extend(molar_mass.resolve(
                drug, rec, paper_text=_ptext, make_backend_fn=_mk))
            # the doses the model was fitted to (the paper's Methods; pk.doses) — the
            # engineer's default dose and the simulator's dose choices
            _pop = str(rec.get("population") or "")
            if _pop not in _dose_by_pop:
                _dose_by_pop[_pop] = doses.extract(_ptext, population=_pop, make_backend_fn=_mk)
            if _dose_by_pop[_pop]:
                rec["doses"] = _dose_by_pop[_pop]
            _fl = fm_scheme.decide(rec, paper_text=_ptext, make_backend_fn=_mk)
            if _fl:
                rec["interpretation_flags"].append(_fl)
        _persist()

        # A paper transcribed from its abstract carries SUMMARY STATISTICS, not a fitted model.
        # Stamp every record it produced so a consumer can tell the two apart without digging
        # through extraction notes, and say so in the flags.
        if (tr or {}).get("text_source") == ABSTRACT_ONLY:
            for key in [k for k in results if k == stem or k.startswith(f"{stem}::")]:
                rec = results[key]
                rec.setdefault("provenance", {})["source"] = ABSTRACT_ONLY
                rec.setdefault("interpretation_flags", []).append(
                    "abstract-only: no full text was available, so these values were read from "
                    "the abstract's prose — reported summary statistics, not a fitted model")
            _persist()

    # A split paper is keyed {stem}::{population}; matching the bare stem alone returned NONE of
    # its models, so a drug whose every paper split (tegafur: 3 papers, 10 models) came back as
    # "0 paper(s) modelled" — validate/cross-check never ran on those models and the agent
    # re-queried for papers it had already read.
    return {k: v for k, v in results.items() if _base_stem(k) in transcribed}


# ── 5. validate ───────────────────────────────────────────────────────────────
#
# Judge the interpret() model with CLOSED-FORM arithmetic only — no model is built and no
# ODE is simulated (that is the engineer agent's job). Checks C1–C8 are identities,
# eigenvalues of a ≤3×3 matrix, graph reachability, or flag comparisons. Never mutates
# extracted values; never uses an LLM; deterministic. Simulation-based replication
# (Cmax/Tmax/VPC) and any exponential-decay approximation are explicitly out of scope.

VALIDATE_FILE = "_validatev2.yaml"

# Bump whenever validate_paper's RULES change (a new check, a changed threshold, a changed
# routing decision). validate() reuses a cached verdict only if it was produced under the
# current version; an older one is re-derived. Without this, a rule fix reaches new records
# only: a KB-wide audit found 257 records still stamped 'extracted' by rules the current code
# rejects — the split-column guard and the disposition-complete check had landed, but every
# cached verdict predated them and was reused forever, painting a green badge on the site
# over a model the engineer would quarantine. Interpret's cache is NOT versioned: its LLM
# steps are expensive and its output is data, not a verdict; validate is cheap, closed-form
# and deterministic, so re-deriving it is the right cost to pay for the verdict being true.
VALIDATE_RULES_VERSION = 10    # 10: a retention function (TK_Retention) is complete on its own
                               #     terms — every pool has a rate and a share, no volume
                               # 9: elimination = also kexcr/kmet/Vmax/λ2/terminal t½; distribution
                               #    core = also Kp/blood:air/fu_tissue (toxicokinetics, PBPK)
                               # 8: C5 names the unit/parameter conflict; fractions, pint SI
# (7: phenotype supplements are not judged as models)
_RULES_KEY = "rules_version"
# the interpret record a verdict was derived from: a cache repair that changes the record
# without a rules change (renormalize_units) must re-derive the verdict, not reuse it
_INPUT_KEY = "interpret_hash"


def _interpret_hash(model) -> str:
    import hashlib
    blob = _json.dumps(model, sort_keys=True, default=str, ensure_ascii=False)
    return hashlib.sha1(blob.encode("utf-8")).hexdigest()[:16]
_HEPATIC_BLOOD_FLOW_LH = 90.0          # ~1.5 L/min; a true CL above this without an
                                       # extrahepatic flag is implausible
_TOL = 0.25                            # ±25% band for numeric identity checks

# C9 — per-parameter physiological windows on value_si (SI, so all papers/units compare on the
# same basis). DELIBERATELY GENEROUS: only a physically-impossible magnitude (a sub-drop Vd, a
# clearance 1000× hepatic flow) trips it — those are unit/scale extraction errors, never real
# biology. value_si is m³·s⁻¹ for clearance, m³ for volume (whole-body; per-kg already folded in).
_CL_SI_MIN = 0.001 / 3.6e6             # 0.001 L/h  (below → implausibly low even for a slow mAb)
_CL_SI_MAX = 10000.0 / 3.6e6          # 10000 L/h  (above → impossible even for apparent CL/F)
_V_SI_MIN  = 0.5e-3                    # 0.5 L      (below plasma volume ~3 L — a 0.1 mL Vd is a bug)
_V_SI_MAX  = 1.0e2                     # 100000 L   (above → impossible even for a lipophilic drug)

# ontology ids grouped by structural role (apparent + non-apparent variants)
_CL_IDS = {"Q22", "Q27", "Q23", "Q24"}
_VC_IDS = {"Q63", "Q290", "Q61", "Q76"}
_VP_IDS = {"Q64", "Q82"}
_Q_IDS = {"Q30", "Q99", "Q69", "Q80"}
_VSS_IDS = {"Q65"}     # Vss — a distribution volume when no Vc/V is reported (S20): CL + Vss is
                       # a buildable 1C model (terminal phase and AUC exact; the engineer marks
                       # it `vss_as_v`). Not in _VC_IDS: where a Vc exists it must win.
_FM_IDS = {"Q45"}
# Disposition CORE: a compartmental popPK model is only identifiable with a distribution VOLUME
# and an ELIMINATION path (clearance — apparent or not — OR an elimination rate constant). A
# "model" with NEITHER is an exposure/outcome paper (AUC/Cmax/Tmax, dose-response), not popPK,
# even when the paper says 'population PK'. Used by validate C0b as a hard STOP.
_ALL_VOL_IDS = _VC_IDS | _VP_IDS | _VSS_IDS | {"Q77", "Q78", "Q367", "Q376"}  # every volume (central/periph/ss, /F, Vm/F)
# ELIMINATION paths. Clearance and kel were the only ones recognised, which is the vocabulary of
# a drug popPK paper. Each addition below is an elimination path in its own right and has a
# Modelica template that builds from it:
#   Q50 kexcr / Q51 kmet  — an excretion or metabolism rate constant IS elimination by definition
#   Q66 Vmax              — saturable elimination (Pharmacokinetic/MichaelisMentenDrivenElimination.mo,
#                            Models/PK_1C_MichaelisMenten.mo); Km (Q1) is its affinity, not a second path
#   Q68 λ2                — the terminal macro-rate of a biexponential disposition model
#   Q57/Q60/Q89 t½(z/β/γ) — a TERMINAL half-life fixes kel exactly (kel = ln2/t½)
# Toxicology reports a biological half-life or a retention λ where a drug paper reports CL, so
# without these every toxicokinetic record failed C0b: cesium_137 Jo_2024 carried λ1, λ2, Tb1 and
# Tb2 and was rejected as "no distribution volume and no clearance/elimination".
# Q59 (distribution t½) and Q95 (absorption t½) describe a phase that is NOT elimination — they
# stay out, as does Q67 (λ1, the fast phase).
_ELIM_IDS = _CL_IDS | {"Q351", "Q375", "Q47",      # clearances (incl CLm/F) + kel
                       "Q50", "Q51",               # kexcr, kmet
                       "Q66",                       # Vmax
                       "Q68",                       # λ2 (terminal macro-rate)
                       "Q57", "Q60", "Q89"}         # terminal t½ (z / β / γ)
# DISTRIBUTION core, per MODEL CLASS — not per substance. A whole-body PBPK model states
# distribution as partition coefficients and tissue binding rather than a lumped volume, and
# Models/PBPK_whole_body.mo is parameterised that way (Kp per tissue, fractional volumes from BW),
# so there a Kp set establishes the core exactly as a volume does.
#
# It must NOT do so for a LUMPED compartmental model: a tissue:plasma ratio does not give a 1C
# model its distribution volume. 8 records KB-wide carry a G17 code and no conventional volume,
# and 6 of them are topology 1C (butorphanol Saeed_2026, desflurane Wissing_2000, miltefosine
# Kip_2018 …) — accepting Kp there would hand each of them a disposition core it never reported.
# Hence the gate is the record's own topology, which also means a DRUG paper reporting a PBPK
# model gets the PBPK rule: the axis is what the paper modelled, not what the substance is.
_PBPK_TOPOLOGIES = {"pbpk", "pbpk_whole_body", "pbtk", "tk_pbpk"}
_TK_DISTRIB_IDS = {"Q410", "Q411", "Q413"}        # Kp, blood:air, fu_tissue
# Body burden (Q414) is an amount, not a distribution descriptor, so it is in neither set.


def _distrib_core_ids(model: dict) -> set:
    """The ids that establish THIS model's distribution core, by its topology."""
    topo = str((model or {}).get("topology_template") or "").strip().lower()
    return _ALL_VOL_IDS | _TK_DISTRIB_IDS if topo in _PBPK_TOPOLOGIES else _ALL_VOL_IDS
# reported/derived half-life parameter codes (t½z/α/β/γ/ka) — their presence means the paper
# tabulates half-lives separately, so a bare unlabeled reported 't½' is not authoritative
_HALFLIFE_PARAM_IDS = {"Q57", "Q59", "Q60", "Q89", "Q95"}


def _chk(cid, status, *, expected=None, obtained=None, tolerance=None, source="", note=""):
    ratio = None
    try:
        if expected not in (None, 0) and obtained is not None:
            ratio = round(float(obtained) / float(expected), 4)
    except (TypeError, ValueError, ZeroDivisionError):
        ratio = None
    return {"id": cid, "status": status, "expected": expected, "obtained": obtained,
            "ratio": ratio, "tolerance": tolerance, "source": source, "note": note}


def _within(obtained, expected, tol=_TOL) -> bool:
    try:
        return abs(float(obtained) - float(expected)) <= tol * abs(float(expected))
    except (TypeError, ValueError):
        return False


def _first_param(idx: dict, ids: set):
    for pid in ids:
        for p in idx.get(pid, []):
            if _num(p.get("value")) is not None:
                return _num(p["value"]), p
    return None, None


def _reported_values(records: list[dict]) -> dict:
    """Quantities the paper itself tabulated (from transcribe): reported half-lives (the
    typical/healthy phase values), reported AUC, and footnote category typicals for C2."""
    rv = {"half_lives": {}, "auc": None, "categories": {}}
    for r in records or []:
        lab = (r.get("label_verbatim") or "")
        low = lab.lower()
        val = _num(r.get("value"))
        if r.get("role_hint") == "validation":
            if "1/2" in low or "half" in low or "t½" in low:
                phase = ("alpha" if ("α" in low or "alpha" in low)
                         else "beta" if ("β" in low or "beta" in low) else "t_half")
                if val is not None:
                    rv["half_lives"].setdefault(phase, val)   # first = typical/healthy
            if "auc" in low and val is not None:
                rv["auc"] = rv["auc"] or val
        # Category typicals: a footnote/prose value is a per-category typical only when its
        # label actually names a category (NYHA class, Child-Pugh, cirrhosis, healthy/typical,
        # severity). A bare 'CL/F 2.92' from a footnote is a loose number, not a typical — it
        # must never seed a reconstruction target (the Van_2013 footnote-2.92 pollution).
        src = str(r.get("source", ""))
        # A category typical must be an ABSOLUTE value in the parameter's own unit, never a
        # RELATIVE measure — a '% of healthy' / 'reduced to X%' / 'fold' figure (the Van_2013
        # abstract '45.5% for NYHA 3/4') is not a reconstruction target and would fail against
        # the absolute base+shift. Skip records whose unit or label marks a relative measure.
        unit_low = str(r.get("unit_verbatim", "")).strip().lower()
        relative = (unit_low in ("%", "percent", "fold", "%cv", "x", "×")
                    or re.search(r"reduced to|relative to|% of|\bfold\b|percent", low))
        if val is not None and not relative \
                and (":footnote" in src or r.get("role_hint") == "validation"):
            if _CATEGORY_QUAL_RE.search(low) and not _STAT_JUNK_RE.search(low):
                rv["categories"].setdefault(low, val)
    return rv


# a reported typical is category-specific only if its label names the category/severity level
_CATEGORY_QUAL_RE = re.compile(
    r"nyha|child-pugh|cirrhos|hepatic|renal|healthy|typical|reference|class\s*\d|"
    r"severe|moderate|mild|hyponatrem|\bchf\b", re.IGNORECASE)
# …but a sentence that names a category AND a parameter can still be a STATISTIC, not a
# typical value — the p-value / ΔMVOF / significance-test numbers that mention 'CL/F' and
# 'NYHA' must never seed a reconstruction target (the Van_2013 p-value 0.03428 mis-captured
# as the CL/F NYHA 3/4 typical).
_STAT_JUNK_RE = re.compile(
    r"mvof|p-?\s*value|\bp\s*[<>=]|significan|test of|removal of|objective function|"
    r"degrees of freedom|covarian|correlation|shrinkage|condition number|\brse\b|"
    r"\bcv\b|\bci\b|confidence interval|eigenvalue|increase from|decrease from", re.IGNORECASE)


def _structural_params(model: dict) -> list[dict]:
    return [p for p in model.get("parameters", [])
            if p.get("parameter_id") and "value" in p]


def _foreign_review_gapfill(param: dict, stem: str) -> bool:
    """True only for a review value borrowed from a different paper.

    A review pass over this same paper is still evidence from this paper. A gap-fill with no
    origin_stem is unverified and therefore cannot establish the paper's disposition core.
    """
    if param.get("link_method") != "review_gapfill":
        return False
    origin = str(param.get("origin_stem") or "").split("::", 1)[0]
    target = str(stem or "").split("::", 1)[0]
    return not origin or origin != target


def _has_own_value(param: dict, stem: str) -> bool:
    """A numeric estimate or explicit equation from this paper, not a covariate variable."""
    if param.get("parameter_id") in (NIL_ID, EQVAR_ID) or _foreign_review_gapfill(param, stem):
        return False
    if _num(param.get("value")) is not None:
        return True
    return param.get("value_kind") == "equation" and bool(
        param.get("value_expression") or param.get("equation"))


# ── C1 — half-life vs V/CL (eigenvalue form) ──────────────────────────────────

def _c1_half_life(model, idx, reported) -> list[dict]:
    rep = reported["half_lives"]
    cl, _ = _first_param(idx, _CL_IDS)
    vc, _ = _first_param(idx, _VC_IDS)
    if vc is None:
        vc, _ = _first_param(idx, _VSS_IDS)      # S20: t½ = ln2·Vss/CL for a CL + Vss record
    exp_a = rep.get("alpha")
    exp_b = rep.get("beta") or rep.get("t_half")
    # A bare 't_half' (no α/β phase label) is NOT authoritative for the terminal phase — it may
    # be an absorption/effective/mis-captured value. Treat a mismatch against it as soft (not a
    # human_review block) when the model is multiphasic or the paper tabulates a half-life
    # parameter separately, or the mismatch is extreme (>3×) — the parameters can still be right.
    beta_is_generic = rep.get("beta") is None and rep.get("t_half") is not None
    if cl is None or vc is None or not (exp_a or exp_b):
        return [_chk("C1_half_life", "skipped", note="no V/CL or no reported half-life")]
    # A zero or negative CL/V has no half-life: dividing by it raised ZeroDivisionError and
    # cost the drug its whole review pass (ibuprofen 2026-10-08, review_params: a review's
    # "CLR/F 0" gap-filled into a record). C8 already reports the value as implausible.
    if cl <= 0 or vc <= 0:
        return [_chk("C1_half_life", "skipped", note="non-positive V/CL — no half-life")]
    import numpy as np
    ln2 = math.log(2.0)
    tmpl = str(model.get("topology_template", "") or "")
    multiphasic = tmpl.startswith(("2C", "3C")) or tmpl in ("parent_metabolite", "general_linear")
    has_hl_param = any(p.get("parameter_id") in _HALFLIFE_PARAM_IDS
                       for p in model.get("parameters", []))
    if tmpl.startswith("2C") or (tmpl == "" and _first_param(idx, _Q_IDS)[0] is not None):
        q, _ = _first_param(idx, _Q_IDS)
        vp, _ = _first_param(idx, _VP_IDS)
        if q is None or vp is None:
            return [_chk("C1_half_life", "skipped", note="2C but Q/Vp missing/unconvertible")]
        if q <= 0 or vp <= 0:
            return [_chk("C1_half_life", "skipped", note="2C with non-positive Q/Vp — no half-life")]
        # rate matrix on amounts (values in consistent clinical units L, L/h → 1/h)
        k10, k12, k21 = cl / vc, q / vc, q / vp
        M = np.array([[-(k10 + k12), k21], [k12, -k21]])
        lam = [abs(float(e.real)) for e in np.linalg.eigvals(M) if abs(e.real) > 1e-12]
        phases = sorted(ln2 / l for l in lam)          # [α fast, β slow]
        obt_a, obt_b = (phases[0], phases[-1]) if phases else (None, None)
    else:                                              # 1C
        obt_a, obt_b = None, ln2 * vc / cl
    out = []
    if exp_a and obt_a is not None:
        out.append(_chk("C1_half_life_alpha", "pass" if _within(obt_a, exp_a) else "fail",
                        expected=exp_a, obtained=round(obt_a, 3), tolerance=_TOL,
                        source="reported t½α", note="eigenvalue t½, no simulation"))
    if exp_b and obt_b is not None:
        within = _within(obt_b, exp_b)
        extreme = (max(obt_b, exp_b) / min(obt_b, exp_b) > 3.0) if min(obt_b, exp_b) > 0 else True
        soft = beta_is_generic and (multiphasic or has_hl_param or extreme)
        if within:
            status, note = "pass", "eigenvalue t½, no simulation"
        elif soft:
            status = "skipped"     # non-gating: reported t½ not authoritative for terminal phase
            note = ("unlabeled reported t½ mismatches eigenvalue terminal t½ — treated as a "
                    "non-blocking note (multiphasic model / separate t½ parameter / >3× off; "
                    "the reported value is likely a different phase or mis-captured)")
        else:
            status, note = "fail", "eigenvalue t½, no simulation"
        out.append(_chk("C1_half_life_beta", status,
                        expected=exp_b, obtained=round(obt_b, 3), tolerance=_TOL,
                        source="reported t½β", note=note))
    return out or [_chk("C1_half_life", "skipped", note="no comparable phase")]


# ── C2 — reference-individual round-trip ──────────────────────────────────────

def _c2_reference(model, reported) -> list[dict]:
    out = []
    # category typicals only (drop 'decrease/increase' shift rows — those are not typicals)
    cats = {lab: v for lab, v in reported["categories"].items()
            if not re.search(r"\bdecrease|\bincrease", lab)}
    centers = {}
    seen_ids = set()
    has_cov_effects = False
    sign_checked = False        # did we evaluate base+shift plausibility for ≥1 scenario?
    for p in model.get("parameters", []):
        base = _num(p.get("value"))
        pid = p.get("parameter_id")
        pclass = _class_from_dim("", p.get("parameter_name", "") or p.get("name", ""))
        ptok = _norm(_norm_label_token(p.get("label_verbatim", ""))).replace(" ", "")  # cl/f, vc/f
        for eff in _eqvar_effects_for(model.get("parameters", []), pid):
            has_cov_effects = True
            # With a numeric base we CAN assess scenario plausibility: additive shifts are
            # sign-checked below; multiplicative forms (power/exponential/proportional) of a
            # positive covariate keep sign, so a positive base is inherently plausible (the
            # base-sign check flags a negative one). Either way the scenario is verifiable.
            # a fraction or a rate constant is as checkable as a clearance: its base is there
            # (Jung_2024's CYP2C19 effects act on fm, base 0.125 — 'no base value' was wrong)
            if base is not None and (pclass in ("clearance", "volume")
                                     or (base > 0 and pid not in (EQVAR_ID, NIL_ID))):
                sign_checked = True
            if eff.get("form") == "power":
                c = _num(eff.get("center"))
                if c is not None:
                    centers.setdefault(eff.get("covariate", "wt"), set()).add(c)
            if eff.get("form") == "additive_shift" and base is not None:
                theta = _num(eff.get("theta"))
                if theta is None:
                    continue
                # Sign/plausibility: an additive shift that drives a clearance or volume
                # NEGATIVE is physically impossible and an automatic reject — this fires even
                # when no reported category typical exists to compare against, so a bad base
                # (Van_2013: CL/F=2.92 + NYHA3/4 −8.72 = −5.80 L/h) can never pass silently.
                if pclass in ("clearance", "volume") and (base + theta) < 0:
                    refcat = (eff.get("reference_category") or eff.get("covariate") or "").lower()
                    cid = f"C2_sign_{pid}_{re.sub(r'[^a-z0-9]+','_',refcat)[:24]}"
                    if cid not in seen_ids:
                        seen_ids.add(cid)
                        out.append(_chk(cid, "fail",
                                        expected=round(base + theta, 4), obtained=None,
                                        source=f"base {base} + shift {theta} ({refcat})",
                                        note=f"negative {pclass} for {pid} scenario "
                                             f"{refcat!r} — implausible, base value or shift wrong"))
                refcat = (eff.get("reference_category") or eff.get("covariate") or "").lower()
                toks = [w for w in re.split(r"\W+", refcat) if len(w) >= 1 and w not in ("or", "of")]
                words = [t for t in toks if not t.isdigit()]
                nums = {t for t in toks if t.isdigit()}
                # A category matches when it names THIS parameter and every WORD token, and —
                # for a level covariate — shares at least one class NUMBER with the effect.
                # The paper often reports a level the model GROUPS (typical for 'NYHA Class 3'
                # vs the model's single 'Class 3 or 4' shift), so require number OVERLAP, not
                # every number. Its value must also be a PLAUSIBLE typical for this parameter —
                # same order as the base (0.05×–20×), never a p-value / % reduction.
                def _plausible(v):
                    a = _num(v)
                    return a is not None and a > 0 and (0.05 * base) <= a <= (20.0 * base) \
                        if base and base > 0 else (_num(v) is not None)

                def _cat_match(lab):
                    if not (ptok and ptok in lab.replace(" ", "")):
                        return False
                    if not all(w in lab for w in words):
                        return False
                    if nums and not (nums & set(re.findall(r"\d+", lab))):
                        return False
                    return True
                rep = next((v for lab, v in cats.items()
                            if _cat_match(lab) and _plausible(v)), None)
                if rep is None:
                    continue
                expected = base + theta
                cid = f"C2_reconstruct_{pid}_{re.sub(r'[^a-z0-9]+','_',refcat)[:24]}"
                if cid in seen_ids:
                    continue
                seen_ids.add(cid)
                out.append(_chk(cid, "pass" if _within(rep, expected, 0.05) else "fail",
                                expected=round(expected, 4), obtained=rep, tolerance=0.05,
                                source=f"footnote category {refcat!r}",
                                note="base + additive_shift reproduces category typical"))
        # a negative base clearance/volume is itself implausible
        if base is not None and base < 0 and pclass in ("clearance", "volume"):
            cid = f"C2_base_sign_{pid}"
            if cid not in seen_ids:
                seen_ids.add(cid)
                out.append(_chk(cid, "fail", expected=None, obtained=base,
                                note=f"negative base {pclass} {base} for {pid} — implausible"))
        # base must reproduce the reference/healthy category typical for this parameter
        if base is not None and ptok:
            ref = next((v for lab, v in cats.items()
                        if ptok in lab.replace(" ", "") and re.search(r"healthy|typical|reference", lab)), None)
            if ref is not None:
                cid = f"C2_base_{pid}"
                if cid not in seen_ids:
                    seen_ids.add(cid)
                    out.append(_chk(cid, "pass" if _within(ref, base, 0.05) else "fail",
                                    expected=base, obtained=ref, tolerance=0.05,
                                    source="footnote reference category",
                                    note="typical value reproduces reference-individual value"))
    # power-center consistency (catches a WT/70 vs WT/80 reference-value error)
    for cov, cs in centers.items():
        if len(cs) > 1:
            out.append(_chk(f"C2_center_consistency_{cov}", "fail",
                            expected=None, obtained=sorted(cs),
                            note=f"{cov} covariate centers disagree {sorted(cs)} — reference-value error"))
    if out:
        return out
    # No reconstruction target existed (the paper's per-category typicals were not captured —
    # open-weight transcribers routinely miss the redundant Results-prose restatement). If the
    # scenarios were nonetheless sign-plausible (base present, every additive shift keeps
    # clearance/volume ≥ 0), that is a positive internal-consistency signal — PASS with a note,
    # do NOT block a correctly-extracted record on a missing cross-check.
    if sign_checked:
        return [_chk("C2_reference", "pass",
                     note="covariate scenarios are sign-plausible (all clearances/volumes ≥ 0); "
                          "no reported per-category typicals were captured to cross-check against")]
    # Effects present but we could not even sign-check them (missing/non-numeric base value):
    # a genuine coverage gap the reviewer must see — never a silent skip.
    if has_cov_effects:
        return [_chk("C2_reference", "fail", note="record has covariate effects but no base "
                     "value to sign-check or reconstruct — covariate scenarios unverified")]
    return [_chk("C2_reference", "skipped", note="no covariate categories to reconstruct")]


# ── C3/C4 — CL↔AUC identities (only if AUC reported; never gate fidelity) ──────

def _c3_c4(model, idx, reported) -> list[dict]:
    auc = reported.get("auc")
    if not auc:
        return [_chk("C3_cl_dose_auc", "skipped", note="AUC∞ not reported"),
                _chk("C4_auc_closed_form", "skipped", note="AUC∞ not reported / no dose")]
    # We only assert the definitional identity when both AUC and CL are present; dose is
    # rarely tabulated, so C4 stays advisory. Never gate fidelity on AUC (spec).
    cl, _ = _first_param(idx, _CL_IDS)
    out = [_chk("C4_auc_closed_form", "skipped",
                note="AUC∞=F·Dose/CL is definitional; dose not tabulated → advisory only")]
    out.append(_chk("C3_cl_dose_auc", "skipped",
                    note="dose not tabulated; CL≈F·Dose/AUC∞ not checkable"))
    return out


# ── C5 — dimension check (uses interpret's dimension_ok) ───────────────────────

def _c5_dimension(model, onto: dict | None = None) -> list[dict]:
    """C5_dimension_*: the unit's pint dimensionality against the ontology's (interpret's
    dimension_ok). C5_unit_missing_*: a DIMENSIONED Q-code (clearance, volume, rate …) whose
    row carries no resolvable unit — value_si is None, so the engineer can only substitute the
    base-class default for it (Sy_2015 reached the engineer with `CL/F = 25 %`; 268 of 895
    `extracted` records had a unit-less CL/V/Q on 2026-09-21). "dimension unknown" is a
    blocker, not a skip (S6): validate routes the record to review instead of stamping it
    extracted one stage before the engineer quarantines it. A dimensionless code (F, n
    transit, exponents) or one the ontology gives no dimension for still skips."""
    out = []
    dimless = _ureg().get_dimensionality("")
    _toxin = paths.toxin_mode()
    for p in _structural_params(model):
        dok = p.get("dimension_ok")
        pid = p["parameter_id"]
        if _toxin and toxin_rules.is_activity_unit(p.get("unit_verbatim")):
            # radioactivity is how toxicology states an amount (Morris_1989: initial lung burden
            # 1.20 kBq); it has no mass conversion, and a retention model does not use it
            out.append(_chk(f"C5_dimension_{pid}", "pass", obtained=p.get("unit_verbatim"),
                            source=p.get("source"),
                            note="radioactivity (Bq/Ci) — an amount, no mass conversion"))
            continue
        if dok is False:
            # expected is the PARAMETER's dimension (the ontology's), obtained the unit's — the
            # old check printed the unit's dimension as 'expected', so the verdict read as if
            # the unit were right and the parameter wrong
            onto_pdim = _ontology_pint_dim(pid, onto) if onto else None
            out.append(_chk(f"C5_dimension_{pid}", "fail",
                            expected=str(onto_pdim) if onto_pdim is not None else None,
                            obtained=f"{p.get('unit_verbatim')} ({p.get('unit_dimension')})",
                            source=p.get("source"),
                            note=(f"unit dimension conflicts with the parameter: "
                                  f"{p.get('label_verbatim')!r} → {pid} printed in "
                                  f"{p.get('unit_verbatim')!r}")))
        elif dok is None:
            onto_pdim = _ontology_pint_dim(pid, onto) if onto else None
            dimensioned = onto_pdim is not None and onto_pdim != dimless
            if (dimensioned and p.get("value_si") is None and pid != NIL_ID
                    and _num(p.get("value")) is not None):
                out.append(_chk(f"C5_unit_missing_{pid}", "fail",
                                expected=str(onto_pdim), obtained=p.get("unit_verbatim") or "",
                                source=p.get("source"),
                                note=("dimensioned parameter without a resolvable unit — no SI "
                                      "value; the engineer would substitute the library default")))
            else:
                out.append(_chk(f"C5_dimension_{pid}", "skipped",
                                note="no ontology dimension / unresolvable unit"))
        else:
            out.append(_chk(f"C5_dimension_{p['parameter_id']}", "pass",
                            expected=p.get("unit_dimension"), source=p.get("source")))
    return out or [_chk("C5_dimension", "skipped", note="no structural parameters")]


# ── C6 — clearance-magnitude sanity ───────────────────────────────────────────

def _c6_cl_magnitude(model, idx) -> list[dict]:
    apparent = str(model.get("parameterization", "")).startswith("apparent")
    if apparent:
        return [_chk("C6_cl_magnitude", "skipped", note="apparent CL (/F) exempt — F unknown")]
    # a model with a hepatic (first-pass) compartment clears the drug FROM the liver: its CL is
    # an intrinsic hepatic clearance, which may exceed liver blood flow — the flow is the
    # separate QH (Jung_2024 clopidogrel: CLc 9257 L/h against QH 846 L/h)
    if (model.get("template_fit") or {}).get("template") == "parent_metabolite_hepatic" \
            or any(p.get("parameter_id") == "Q369" for p in model.get("parameters") or []):
        return [_chk("C6_cl_magnitude", "skipped",
                     note="hepatic-compartment model — CL is intrinsic hepatic clearance")]
    cl, p = _first_param(idx, {"Q22", "Q23", "Q24"})   # true (non-apparent) CL only
    if cl is None:
        return [_chk("C6_cl_magnitude", "skipped", note="no true (non-apparent) clearance")]
    status = "fail" if cl > _HEPATIC_BLOOD_FLOW_LH else "pass"
    return [_chk("C6_cl_magnitude", status, expected=f"<= {_HEPATIC_BLOOD_FLOW_LH} L/h",
                 obtained=cl, source=p.get("source") if p else "",
                 note="true CL above hepatic blood flow without extrahepatic flag" if status == "fail" else "")]


# ── C9 — per-parameter physiological window (unit/scale sanity across papers) ──

def _c9_phys_window(model) -> list[dict]:
    """Each structural clearance/volume must fall inside a generous physiological window (on the
    unit-normalised value_si). A value outside it is a unit/scale extraction error — e.g. a Vd of
    0.1 mL, or a CL 1000× hepatic blood flow — not genuine inter-study variability, so it is a
    hard reject. Applies uniformly to apparent (CL/F, V/F) and non-apparent parameters (unlike
    C6's hepatic-flow upper bound, which is exempt for CL/F); this is what catches the impossible
    outliers that otherwise sat next to sane values across a drug's papers, unflagged."""
    out = []
    for p in _structural_params(model):
        pid = p.get("parameter_id")
        vsi = _num(p.get("value_si"))
        if vsi is None or vsi <= 0:
            continue                     # can't judge magnitude without a normalised SI value
        if pid in _CL_IDS:
            lo, hi, name, disp = _CL_SI_MIN, _CL_SI_MAX, "clearance", f"{vsi * 3.6e6:.3g} L/h"
        elif pid in (_VC_IDS | _VP_IDS | _VSS_IDS):
            lo, hi, name, disp = _V_SI_MIN, _V_SI_MAX, "volume", f"{vsi * 1e3:.3g} L"
        else:
            continue
        if p.get("compound") and p.get("compound") != model.get("measured_compound"):
            # a METABOLITE's own disposition: a minor metabolite's estimated volume can be far
            # below any parent drug's (brexpiprazole's DM-3412: V4 = 0.447 L, IIV 212 %), so its
            # lower bound is two decades looser; the upper bound (a unit error) stays
            lo = lo / 100.0
        ok = lo <= vsi <= hi
        out.append(_chk(f"C9_phys_window_{pid}", "pass" if ok else "fail",
                        obtained=disp, expected=f"{name} within physiological range",
                        source=p.get("source") if p else "",
                        note="" if ok else
                        f"{name} {disp} outside plausible window — unit/scale extraction error"))
    return out or [_chk("C9_phys_window", "skipped", note="no structural parameters")]


# ── C7 — apparent-parameter coherence (double-correction trap) ────────────────

def _c7_apparent(model) -> list[dict]:
    if not str(model.get("parameterization", "")).startswith("apparent"):
        return [_chk("C7_apparent_coherence", "skipped", note="mechanistic parameterization")]
    violations = []
    # An explicit fraction-metabolized < 1 is a double correction only on top of metabolite
    # values that already absorb it — CLm/F = CLm/(F·fm) (Q351), Vm/F (Q367), and their
    # normalised Q375/Q376. With the parent
    # apparent (CL/F) and the metabolite's own CL/V, formation = fm·CL/F is consistent: every
    # value is per F. glm-5.3-flash's Jung_2024 (apparent parent, fm1/fm2, own CLm/Vm) was
    # rejected here and scored 0 for clopidogrel.
    fm_divided = any(p.get("parameter_id") in ("Q351", "Q367", "Q375", "Q376")
                     for p in model.get("parameters", []))
    for p in model.get("parameters", []):
        if p.get("parameter_id") in _FM_IDS and fm_divided:
            v = _num(p.get("value"))
            if v is not None and not _within(v, 1.0, 1e-6):
                violations.append(f"Fm={v} present with apparent parameterization")
    meta = model.get("metabolite") or {}
    mv = _num(meta.get("fraction_metabolized")) if isinstance(meta, dict) else None
    if mv is not None and not _within(mv, 1.0, 1e-6):
        violations.append(f"metabolite Fm={mv}")
    ba = model.get("bioavailability") or {}
    if ba.get("form") == "constant":
        bv = _num(ba.get("theta"))
        if bv is not None and bv < 1.0 and not _within(bv, 1.0, 1e-6):
            violations.append(f"absolute F={bv} with apparent parameterization")
    if violations:
        return [_chk("C7_apparent_coherence", "fail", expected="F==1, Fm==1, no molar corr.",
                     obtained="; ".join(violations), note="double-correction of apparent params")]
    return [_chk("C7_apparent_coherence", "pass",
                 note="apparent → F=Fm=1, no molar correction (satisfied)")]


# ── C8 — topology / link completeness (graph reachability, static) ────────────

def _c8_topology(model) -> list[dict]:
    tmpl = str(model.get("topology_template", "") or "")
    # Only genuinely nonlinear / unclassifiable models fail here (reserve the "manual model
    # class" note for them). First-order interconversion/chains are 'general_linear' → valid.
    if tmpl in ("route_to_review", "manual_model_class"):
        return [_chk("C8_topology", "fail",
                     note="nonlinear/complex topology — manual model class")]
    if tmpl == "general_linear":
        bad = [l for l in (model.get("links") or [])
               if not l.get("link_parameter_id") or l.get("link_parameter_id") == NIL_ID]
        if bad:
            return [_chk("C8_topology", "fail",
                         expected="ontology-linked transfer parameter on every edge",
                         obtained=[l.get("link_parameter") for l in bad],
                         note="general-linear edge with unlinked transfer parameter")]
        has_v = any(p.get("parameter_id") in (_VC_IDS | _VP_IDS | _VSS_IDS)
                    for p in model.get("parameters", []))
        if not has_v:
            return [_chk("C8_topology", "fail",
                         note="general-linear graph has no volume to anchor a compartment")]
        return [_chk("C8_topology", "pass",
                     note="first-order linear multi-compartment graph; all edges linked")]
    idx = {}
    for p in model.get("parameters", []):
        if p.get("parameter_id"):
            idx.setdefault(p["parameter_id"], []).append(p)
    has_vc = _first_param(idx, _VC_IDS)[0] is not None
    has_vp = _first_param(idx, _VP_IDS)[0] is not None
    has_q = _first_param(idx, _Q_IDS)[0] is not None
    # peripheral compartment must be connected by an intercompartmental clearance
    if has_vp and not has_q:
        return [_chk("C8_topology", "fail", note="peripheral compartment has no Q — unreachable/orphan")]
    if tmpl.startswith(("2C", "3C")) and not has_vc:
        return [_chk("C8_topology", "fail", note="no central volume for multi-compartment model")]
    # metabolite block needs a linked link_parameter
    meta = model.get("metabolite")
    if meta:
        lp_id = meta.get("link_parameter_id")
        if not lp_id or lp_id == NIL_ID:
            return [_chk("C8_topology", "fail",
                         expected="linked Kfm/Fm/formation clearance",
                         obtained=meta.get("link_parameter"),
                         note="metabolite link_parameter unlinked (ontology gap)")]
    return [_chk("C8_topology", "pass", note="all compartments reachable; links present")]


def validate_paper(model: dict, reported: dict, ontology: dict) -> dict:
    """Run C1–C8 on one interpret() model; assign provisional status + routing (see spec)."""
    if model.get("supplement_of"):
        # A phenotype's own values of another record's model (_phenotype_supplement): there is
        # no disposition core to check, and judging it as a model rejected every one of them.
        ps = model.get("parameters") or []
        ok = bool(ps)
        scores = {"provenance_completeness": round(sum(bool(p.get("source")) for p in ps)
                                                   / max(1, len(ps)), 3),
                  "internal_consistency": None, "unlinked_fraction": 0.0}
        return {"scholar_validation": {
            "checks": [], "scores": scores,
            "provisional_status": "needs_review" if ok else "rejected",
            "blocking_reasons": [f"phenotype supplement of {model['supplement_of']} — "
                                 f"combine with that model before building"],
            "route_to": "phenotype_supplement" if ok else "human_review"}}
    idx = {}
    for p in model.get("parameters", []):
        if p.get("parameter_id"):
            idx.setdefault(p["parameter_id"], []).append(p)

    checks: list[dict] = []
    checks += _c1_half_life(model, idx, reported)
    checks += _c2_reference(model, reported)
    checks += _c3_c4(model, idx, reported)
    checks += _c5_dimension(model, ontology)
    checks += _c6_cl_magnitude(model, idx)
    checks += _c9_phys_window(model)
    checks += _c7_apparent(model)
    checks += _c8_topology(model)
    # C8b — ADVISORY ('ok'/'warn', never pass/fail: it neither blocks nor moves the consistency
    # score): does the parent–metabolite template this record fits have the numbers to be built?
    if (model.get("template_fit") or {}).get("template"):
        _gaps = metabolite_topology.completeness(model)
        checks.append(_chk("C8b_metabolite_complete", "warn" if _gaps else "ok",
                           expected=model["template_fit"]["pharmacolibrary"],
                           obtained=_gaps or None,
                           note=("; ".join(_gaps) + " — the engineer would default these"
                                 if _gaps else "every metabolite has a volume and an "
                                 "elimination path; formation is quantified")))

    def _has(prefix, status):
        return any(c["id"].startswith(prefix) and c["status"] == status for c in checks)

    # ── scores ────────────────────────────────────────────────────────────────
    struct = _structural_params(model)
    total = max(1, len(struct))
    nil_n = sum(1 for p in struct if p.get("parameter_id") == NIL_ID)
    sourced = sum(1 for p in struct if p.get("source"))
    # C0 — an interpret() model with no numeric, ontology-linked structural parameter is
    # not build-able (table unreadable / none present). Prevents an empty model being
    # promoted to 'extracted' and handed to the engineer with nothing to build.
    #
    # The parameter has to be THIS PAPER'S. A value gap-filled from another paper's review
    # makes a record look buildable while the paper it names contributed nothing: allopurinol
    # Chu_2022 passed C0 on a volume from Aksenov_2018 and a ka and lag from Ekobena_2025,
    # its own clearance having lost its value to a unit-parse failure. 88 records KB-wide were
    # in that state. Values gap-filled from the record's OWN stem still count — the review
    # extractor read the same paper a different way.
    own_stem = str(model.get("stem") or "")
    buildable = [p for p in struct if _has_own_value(p, own_stem)]
    imported = [p for p in struct if p.get("parameter_id") not in (NIL_ID, EQVAR_ID)
                and (_num(p.get("value")) is not None
                     or (p.get("value_kind") == "equation"
                         and (p.get("value_expression") or p.get("equation"))))
                and _foreign_review_gapfill(p, own_stem)]
    checks.insert(0, _chk("C0_has_structural_params",
                          "pass" if buildable else "fail", obtained=len(buildable),
                          note=("≥1 numeric structural parameter present" if buildable
                                else ("missing key parameters — this paper reports none; the "
                                      f"{len(imported)} value(s) present come from other "
                                      "papers' reviews" if imported else
                                      "no structural parameters extracted — nothing to build"))))
    # C0b — disposition CORE: a compartmental popPK model needs a distribution VOLUME and an
    # ELIMINATION path (clearance or kel). A model carrying NEITHER (only exposure metrics like
    # AUC/Cmax/Tmax, or dose→outcome rows) is not popPK even if the paper says so — a hard STOP.
    # Equation-defined params (value=null, value_kind='equation') count as present.
    _own_core = {p.get("parameter_id") for p in struct
                 if _has_own_value(p, own_stem)}
    _borrowed_core = {p.get("parameter_id") for p in imported}
    _distrib_ids = _distrib_core_ids(model)
    _has_vol = bool(_own_core & _distrib_ids)
    _has_elim = bool(_own_core & _ELIM_IDS)
    # A RETENTION function (TK_Retention) has no volume by construction: each pool is an
    # elimination phase with a share of the intake. Judged by the volume+elimination rule it
    # always "lacks volume" — cesium_137 Jo_2024 (λ1, λ2, A1, A2 per tissue) failed C0c that way.
    # The topology is re-derived for a record cached as '1C' before interpret knew the form.
    _topo_eff = retention.effective_topology(
        model, toxin=paths.toxin_mode(), has_volume=_has_vol,
        has_clearance=bool(_own_core & (_CL_IDS | {"Q351", "Q375", "Q66"})))
    _rfit = retention.fit(model) if _topo_eff == retention.TOPOLOGY else None
    if _rfit is not None:
        _has_elim = _has_elim or bool(_own_core & retention.KINETIC_IDS)
    _borrowed_vol = bool(_borrowed_core & _distrib_ids)
    _borrowed_elim = bool(_borrowed_core & _ELIM_IDS)
    _borrowed_stems = sorted({str(p.get("origin_stem")) for p in imported
                              if p.get("origin_stem")})
    _borrowed_note = ("review-gap-filled from other paper(s): "
                      + ", ".join(_borrowed_stems)
                      if _borrowed_stems else
                      "review-gap-filled with no verified same-paper source")
    checks.insert(1, _chk("C0b_disposition_core",
                          ("pass" if (_has_vol or _has_elim) else
                           "warn" if (_borrowed_vol or _borrowed_elim) else "fail"),
                          note=("disposition core present "
                                f"(volume={_has_vol}, clearance/elimination={_has_elim})"
                                if (_has_vol or _has_elim) else
                                (f"disposition values are {_borrowed_note}; they do not establish "
                                 "this paper's own PK model"
                                 if (_borrowed_vol or _borrowed_elim) else
                                 "no distribution volume AND no clearance/elimination — exposure/"
                                 "outcome paper, not a compartmental popPK model"))))
    # C0c — disposition COMPLETE: the engineer builds only from BOTH a volume AND an
    # elimination path (engineer_agent._CORE_DEFAULT_NAMES = {cl, vd, ...}); a model missing
    # either is quarantined downstream as "NOT A RESULT — core parameter(s) left to base-class
    # default". C0b passes on EITHER, so a half-complete model used to sail through to
    # status=extracted / route_to=engineer_replication — a dg-log audit found 26 such records
    # stamped extracted and then quarantined. That is a false success in the ledger, found
    # one stage too late. Half-complete is not "not popPK" (C0b's hard STOP): the paper may
    # well report the other half in a table the transcriber missed, so it routes to review,
    # never to rejected. A disposition made complete only by foreign review values also routes
    # to review; C0b marks that case as a warning so it does not claim the source paper itself
    # is an exposure-only study.
    _complete = _has_vol and _has_elim
    _has_any_disposition = (_has_vol or _has_elim or _borrowed_vol or _borrowed_elim)
    if _complete:
        _c0c_note = "volume and clearance/elimination both present from this paper — buildable"
    elif _borrowed_vol or _borrowed_elim:
        own_half = ("volume" if _has_vol else
                    "clearance/elimination" if _has_elim else "no disposition parameter")
        _c0c_note = (f"{own_half} from this paper; {_borrowed_note} — borrowed values do not "
                     "complete its disposition core")
    elif _has_vol:
        _c0c_note = ("only volume extracted — the engineer needs clearance/elimination; the "
                     "missing half would be silently filled from the library default")
    elif _has_elim:
        _c0c_note = ("only clearance/elimination extracted — the engineer needs volume; the "
                     "missing half would be silently filled from the library default")
    else:
        _c0c_note = "no disposition core present"
    if _rfit is not None:
        _complete = _rfit["complete"]
        if _complete:
            _c0c_note = (f"retention function, {_rfit['n_pool']} pool(s), every pool with its "
                         f"rate and its share ({_rfit['basis']}) — buildable on TK_Retention")
        else:
            _c0c_note = ("retention function missing " + ", ".join(_rfit["missing"])
                         + " — TK_Retention cannot be filled")
        if _rfit["notes"]:
            _c0c_note += "; " + "; ".join(_rfit["notes"])
    checks.insert(2, _chk("C0c_disposition_complete",
                          ("pass" if _complete else "fail") if _has_any_disposition else "skipped",
                          note=_c0c_note))
    applicable = [c for c in checks if c["status"] in ("pass", "fail")]
    passed = sum(1 for c in applicable if c["status"] == "pass")
    scores = {
        "provenance_completeness": round(sourced / total, 3),
        "internal_consistency": round(passed / max(1, len(applicable)), 3),
        "unlinked_fraction": round(nil_n / total, 3),
    }

    # ── status + routing ────────────────────────────────────────────────────────
    blocking: list[str] = []
    route_to = "none"
    c0_fail = _has("C0_has_structural_params", "fail")

    # Auto-triage: no structural numeric parameters means nothing model-buildable
    # was extracted from this paper. This is an extraction/evidence miss, not a
    # manual model-classification task.
    if c0_fail:
        status = "rejected"
        route_to = "human_review"
        # One name for one condition: this paper reports none of the key parameters. Whether
        # other papers' values happen to sit in the record (before the strip) or not (after)
        # is a detail for the note, not a different verdict.
        _c0 = next((c for c in checks if c["id"] == "C0_has_structural_params"), {})
        blocking.append(
            "missing key parameters — none reported by this paper"
            + (" (the values present come from other papers' reviews)"
               if "other papers" in str(_c0.get("note", "")) else ""))
        return {"scholar_validation": {
            "checks": checks, "scores": scores, "provisional_status": status,
            "blocking_reasons": blocking, "route_to": route_to}}

    # rejected — no disposition core (STOP: not a popPK model, only exposure/outcome metrics)
    if _has("C0b_disposition_core", "fail"):
        blocking.append("no kinetic quantity — no half-life, rate constant, volume or "
                        "clearance (exposure/outcome paper)" if paths.toxin_mode() else
                        "no distribution volume and no clearance/elimination — not a "
                        "compartmental popPK model (exposure/outcome paper)")
    # C0c — a model split off a table column such as 'symbol', 'unit' or 'standard error of
    # the mean' is a mis-split column of another model, not a population: its values are that
    # column's numbers (an SE, a unit) filed as parameters. Never let it through. The column is
    # `split_column` on a fresh interpret; an older cache only names it in the split flag.
    _col = model.get("split_column") or next(
        (m.group(1) for f in (model.get("interpretation_flags") or [])
         for m in [re.match(r"population split: '(.+?)' subgroup of ", str(f))] if m), "")
    if _is_structural_header(_col):
        blocking.append(f"split column {_col!r} is a table statistic/structure column, not a "
                        f"study population (mis-split estimate table)")
    # rejected — structural closed-form failure
    if _has("C7_apparent", "fail"):
        blocking.append("C7 apparent-parameter coherence violated (double correction)")
    if _has("C5_dimension", "fail"):
        # name the conflict: 'KA (L/h)' is a paper/extraction error a curator can see at once
        _c5 = [c for c in checks if c["id"].startswith("C5_dimension") and c["status"] == "fail"]
        _what = "; ".join(f"{c['id'].rsplit('_', 1)[-1]} unit {c.get('obtained')} vs "
                          f"{c.get('expected')}" for c in _c5[:3])
        blocking.append("C5 dimension mismatch on a structural parameter"
                        + (f" — unit dimension conflicts with the parameter: {_what}" if _what else ""))
    if _has("C8_topology", "fail") and "manual model class" not in \
            next((c["note"] for c in checks if c["id"] == "C8_topology"), ""):
        blocking.append("C8 unreachable/orphan compartment or unlinked metabolite")
    # negative clearance/volume (base or covariate scenario) is physically impossible → reject
    if _has("C2_sign", "fail") or _has("C2_base_sign", "fail"):
        blocking.append("C2 negative clearance/volume in a covariate scenario or base "
                        "(implausible — base value or shift is wrong)")
    # physically-impossible magnitude (sub-drop Vd, CL ≫ hepatic flow) — a unit/scale error → reject
    if _has("C9_phys_window", "fail"):
        blocking.append("C9 clearance/volume outside physiological window "
                        "(implausible magnitude — unit/scale extraction error)")

    nonlinear = any(c["id"] == "C8_topology" and c["status"] == "fail"
                    and "manual model class" in c["note"] for c in checks)
    # A toxin value printed only as a range was given its midpoint by toxin_rules (A2) — our
    # number, not the paper's: a person decides before the engineer builds on it.
    _range_mid = paths.toxin_mode() and any(
        "printed only as a range" in str(f) for f in model.get("interpretation_flags") or [])

    if blocking:
        status = "rejected"
        route_to = "human_review"
    elif (_has("C0c_disposition_complete", "fail")
          or _has("C5_unit_missing", "fail")
          or _has("C1_half_life", "fail")
          or _has("C2_reconstruct", "fail") or _has("C2_center_consistency", "fail")
          or _has("C2_reference", "fail")
          or _has("C3_cl_dose_auc", "fail") or _has("C6_cl_magnitude", "fail")
          or nil_n > 0 or nonlinear or _range_mid):
        status = "needs_review"
        if _range_mid:
            blocking.append("a value printed only as a range — the record carries its midpoint")
        if _has("C0c_disposition_complete", "fail"):
            _c0c_note = next((c["note"] for c in checks
                              if c["id"] == "C0c_disposition_complete"), "")
            blocking.append(f"disposition incomplete — {_c0c_note}")
        if _has("C5_unit_missing", "fail"):
            _missing = [c["id"][len("C5_unit_missing_"):] for c in checks
                        if c["id"].startswith("C5_unit_missing_") and c["status"] == "fail"]
            blocking.append(f"C5 dimensioned parameter(s) without a unit: {', '.join(_missing)} "
                            f"— no SI value to build from")
        if nil_n > 0:
            blocking.append(f"{nil_n} structural parameter(s) NIL (ontology gap)")
            route_to = "ontology_gap"
        if nonlinear:
            blocking.append("nonlinear topology")
            route_to = "manual_model_class"
        if route_to == "none":
            route_to = "human_review"
        for cid in ("C1_half_life_alpha", "C1_half_life_beta", "C2", "C6_cl_magnitude"):
            for c in checks:
                if c["id"].startswith(cid) and c["status"] == "fail":
                    blocking.append(f"{c['id']} failed (ratio {c['ratio']})")
    else:
        status = "extracted"          # scholar's success ceiling — hand to the engineer
        route_to = "engineer_replication"

    return {"scholar_validation": {
        "checks": checks, "scores": scores, "provisional_status": status,
        "blocking_reasons": blocking, "route_to": route_to}}


def validate(drug: str, interpreted: dict, *, force: bool = False, **_) -> dict:
    """Closed-form validation of each interpret() model. Returns {stem: {...}} and caches
    to papers/_validatev2.yaml. Reported values come from the transcribe cache."""
    pdir = papers_dir(drug)
    onto = _load_ontology()
    tr_cache = {}
    if (pdir / TRANSCRIBE_FILE).is_file():
        tr_cache = yaml.safe_load((pdir / TRANSCRIBE_FILE).read_text(encoding="utf-8")) or {}

    cache_path = pdir / VALIDATE_FILE
    results: dict = {}
    if cache_path.is_file():
        try:
            results = yaml.safe_load(cache_path.read_text(encoding="utf-8")) or {}
        except yaml.YAMLError:
            results = {}

    def _persist():
        pdir.mkdir(parents=True, exist_ok=True)
        cache_path.write_text(yaml.safe_dump(results, allow_unicode=True, sort_keys=False,
                                             default_flow_style=False), encoding="utf-8")

    for stem, model in interpreted.items():
        cached = results.get(stem)
        # Reuse only a verdict produced under the CURRENT rules. An entry with no version
        # key predates versioning and is re-derived too — that is exactly the population the
        # audit found wrong.
        ihash = _interpret_hash(model)
        if (cached is not None and not force
                and cached.get(_RULES_KEY) == VALIDATE_RULES_VERSION
                and cached.get(_INPUT_KEY) == ihash):
            continue
        if cached is not None and not force:
            why = (f"is from rules v{cached.get(_RULES_KEY, 0)}, current "
                   f"v{VALIDATE_RULES_VERSION}" if cached.get(_RULES_KEY) != VALIDATE_RULES_VERSION
                   else "predates a change to the interpreted record")
            _log(f"[scholarv2 validate] {stem}: cached verdict {why} — re-validating",
                 flush=True)
        # a split model is keyed {realstem}::{population}; its transcribe records live under realstem
        reported = _reported_values((tr_cache.get(stem.split("::", 1)[0]) or {}).get("records", []))
        out = validate_paper(model, reported, onto)
        out[_RULES_KEY] = VALIDATE_RULES_VERSION
        out[_INPUT_KEY] = ihash
        results[stem] = out
        _persist()
        sv = out["scholar_validation"]
        _log(f"[scholarv2 validate] {stem}: {sv['provisional_status']} "
              f"(consistency={sv['scores']['internal_consistency']}, "
              f"route={sv['route_to']}, {len(sv['blocking_reasons'])} blocker(s))", flush=True)

    # Drop cache entries ORPHANED by this pass: a key whose PAPER interpret processed here
    # but whose KEY interpret no longer emitted. results is loaded from the cache and
    # otherwise only ever grows, so a record that stops existing upstream survives in the
    # verdict cache forever — and nothing downstream reads it as stale: the docs renderer
    # pairs it with an empty interpret lookup and prints a green "extracted" badge over "No
    # resolved parameters", and the ledger counts it as a real record. A KB-wide audit found
    # 141 such orphans, 101 of them stamped 'extracted' (e.g. simvastatin Corsini_1999: the
    # relevance screen later dropped the paper, so locate/transcribe/interpret all forgot it,
    # but validate remembered).
    #
    # Three shapes, one rule. (a) bare {stem} re-keyed to {stem}::{population} splits; (b) a
    # split that a re-interpret merged away or renamed; (c) a paper screened out entirely, so
    # NO key of it survives. The original guard covered (a) only. Scoping is by PAPER, taken
    # from the keys interpret DID emit this pass, plus the papers screened this pass when the
    # caller passes them — interpreted alone cannot name a paper that produced zero records.
    # A paper this pass never touched is left alone: interpreted covers only the papers
    # processed here, so absence alone means nothing.
    touched_papers = {k.split("::", 1)[0] for k in interpreted}
    touched_papers |= {str(p) for p in (_.get("touched_papers") or ())}
    orphans = [k for k in list(results)
               if k not in interpreted and k.split("::", 1)[0] in touched_papers]
    if orphans:
        for k in orphans:
            why = ("superseded by population-split records"
                   if "::" not in k and any(str(i).startswith(f"{k}::") for i in interpreted)
                   else "interpret no longer emits this record for a paper processed this pass")
            del results[k]
            _log(f"[scholarv2 validate] {k}: dropped orphan cache entry — {why}", flush=True)
        _persist()

    return {s: results[s] for s in interpreted if s in results}


def revalidate_cached(drug: str) -> dict:
    """Re-derive validate over a drug's EXISTING interpret cache — no LLM, no network.

    scholar_agent's cache fast path ("reusing N cached PK record(s)") returns before the
    scholarv2 pipeline runs, so validate() never sees a cached drug and a rules change
    (VALIDATE_RULES_VERSION) reaches only drugs that are re-extracted with --force. That
    defeats the versioning: a KB-wide audit found 257 verdicts the current rules reject,
    still stamped 'extracted', on drugs nobody would ever --force again. This is the hook
    the fast path calls first. It is exactly validate() on the caches: verdicts already at
    the current version are reused (a no-op costing one file read), stale ones re-derived,
    orphans of the screened papers dropped. Returns {} when there is no interpret cache.
    """
    pdir = papers_dir(drug)
    ip = pdir / INTERPRET_FILE
    if not ip.is_file():
        return {}
    try:
        interpreted = yaml.safe_load(ip.read_text(encoding="utf-8")) or {}
    except yaml.YAMLError:
        return {}
    touched: set = set()
    sp = pdir / "_screenv2.yaml"
    if sp.is_file():
        try:
            touched = set(yaml.safe_load(sp.read_text(encoding="utf-8")) or {})
        except yaml.YAMLError:
            touched = set()
    return validate(drug, interpreted, touched_papers=touched)


# ── 6. second_cross_check ─────────────────────────────────────────────────────
#
# Extraction redundancy: re-run the LLM-DEPENDENT sub-steps (screen topology, transcribe
# LLM spans, interpret LLM link/covariate-form) with a genuinely different open-weight
# model, then reconcile. Agreement across two independent models raises confidence
# (elevate); a disagreement is a signal, never auto-resolved — mismatches route to human
# review. Deterministic steps (GROBID/numeric/unit/validate) are not re-run. The
# comparison itself is deterministic arithmetic, not a third LLM judging.

XCHECK_SUFFIX = "__xcheck"
# ONE default for every scholar stage. scholarpd/scholarpgx fall back to this when the
# caller passes no model, while the popPK path reads agent.DEFAULT_MODELS — the two had
# drifted (this said qwen3.6, the hosts carry qwen3.8), so a run started without --model
# (orchestrate.sh) extracted popPK with one model and got HTTP 404 on every PD/PGx call:
# 711 of them on the ddd rerun, every PD/PGx verdict empty, no error at the end.
from pharmacolib.pk.agent import DEFAULT_MODELS as _AGENT_DEFAULT_MODELS
from pharmacolib.pk.analyte import BIOMARKER_PAPER_CLASS
DEFAULT_PRIMARY_MODEL = _AGENT_DEFAULT_MODELS["ollama"]
# The cross-check's second reader must be a DIFFERENT model family, not a smaller sibling:
# two qwen checkpoints share their tokenizer, their table-reading habits and most of their
# training data, so they agree on the same misreads and 'confirmed' meant little. The pairing
# is therefore qwen (or anything else) ↔ gpt-oss:120b, and gpt-oss ↔ qwen3.8:27b-mtp-q8_0.
# Both hosts (node02, node03) serve both models. PK_SCHOLAR_XCHECK_MODEL overrides the choice.
XCHECK_QWEN_MODEL = "qwen3.8:27b-mtp-q8_0"
XCHECK_GPT_MODEL = "gpt-oss:120b"
DEFAULT_SECONDARY_MODEL = XCHECK_GPT_MODEL      # the default primary is qwen


def secondary_for(primary_model: str | None, *, backend: str = DEFAULT_BACKEND) -> str:
    """The cross-check model for this primary: gpt-oss reads what qwen wrote and the other
    way round. Any non-gpt-oss primary (qwen, gemma, mistral, an OpenAI model) is checked by
    gpt-oss:120b; a gpt-oss primary is checked by qwen3.8:27b-mtp-q8_0."""
    env = (os.environ.get("PK_SCHOLAR_XCHECK_MODEL") or "").strip()
    if env:
        return env
    if backend == "einfracz":
        # e-INFRA serves both families under its own ids: the second reader stays on e-INFRA
        # instead of falling back to an Ollama tag the API cannot serve
        from pharmacolib.llm_defaults import EINFRACZ_DEFAULT_MODEL, EINFRACZ_XCHECK_MODEL
        return EINFRACZ_DEFAULT_MODEL if str(primary_model or "").strip().lower().startswith("gpt-oss") \
            else EINFRACZ_XCHECK_MODEL
    return XCHECK_QWEN_MODEL if str(primary_model or "").strip().lower().startswith("gpt-oss") \
        else XCHECK_GPT_MODEL


def _xcheck_backend(primary_backend: str, secondary_model: str) -> str:
    """Backend for the second cross-check run. The secondary is, by design, a genuinely
    different OPEN-WEIGHT model served by Ollama; when the primary backend is a hosted API
    (openai/anthropic/claude) it cannot serve an Ollama model tag (e.g. 'gpt-oss:120b'), so
    the secondary run 404s and EVERY record degrades to cross-check 'unchecked'. In that case
    route the cross-check to Ollama instead of inheriting the primary backend. The operator
    can force a specific backend with PK_SCHOLAR_XCHECK_BACKEND (e.g. when both primary and
    secondary are hosted models)."""
    override = os.environ.get("PK_SCHOLAR_XCHECK_BACKEND", "").strip().lower()
    if override:
        return override
    if primary_backend != "ollama" and ":" in (secondary_model or ""):
        return "ollama"
    return primary_backend


def _xcheck_ollama_url(default_url: str) -> str:
    """Ollama host for the cross-check run, overridable so an OpenAI-primary run can point the
    open-weight secondary at a reachable Ollama server (PK_SCHOLAR_XCHECK_OLLAMA_URL)."""
    return os.environ.get("PK_SCHOLAR_XCHECK_OLLAMA_URL", "").strip() or default_url


def _secondary_available(backend: str, model: str, ollama_url: str) -> tuple[bool, str]:
    """Preflight for the cross-check (secondary) model: is it configured AND reachable?
    Returns (available, reason). NEVER raises — a negative result means 'skip the cross-check
    and flag the records not-cross-checked', not 'abort the drug run'. For Ollama the model
    must actually be pulled on the host; for a hosted API the credential must be present."""
    if not str(model or "").strip():
        return False, "no secondary model configured"
    try:
        if backend in ("ollama", "local"):
            from ollama import Client
            host = local_ollama_host() if backend == "local" else (ollama_url or ollama_host())
            resp = Client(host=host, timeout=10).list()
            models = getattr(resp, "models", None)
            if models is None and isinstance(resp, dict):
                models = resp.get("models", [])
            tags = set()
            for m in (models or []):
                name = getattr(m, "model", None) or getattr(m, "name", None)
                if name is None and isinstance(m, dict):
                    name = m.get("model") or m.get("name")
                if name:
                    tags.add(name)
            bases = {t.split(":", 1)[0] for t in tags}
            ok = model in tags or f"{model}:latest" in tags or model in bases
            return (ok, "" if ok else f"model {model!r} not pulled on {host}")
        from pharmacolib.pk.agent import OPENAI_COMPATIBLE, openai_provider
        if backend in OPENAI_COMPATIBLE:          # openai, einfracz: env key or key file
            try:
                openai_provider(backend)
                return True, ""
            except RuntimeError as e:
                return False, str(e)
        if backend in ("anthropic", "claude"):
            return (bool(deployment_setting("ANTHROPIC_API_KEY", "anthropic_api_key")),
                    "Anthropic credential not configured")
        if backend == "claudecli":
            import shutil
            return (bool(shutil.which("claude")), "claude CLI not on PATH")
        return False, f"unknown cross-check backend {backend!r}"
    except Exception as e:
        # Under --no-fallback an unreachable host is waited out by the call itself; skipping
        # the cross-check here would change a benchmark's result instead of pausing it.
        from pharmacolib.pk.agent import no_fallback
        if no_fallback():
            return True, ""
        return False, f"availability probe failed ({type(e).__name__}: {e})"
# structural / high-consequence ontology ids — a link/value/form disagreement here blocks.
# The toxicokinetic and saturable-elimination codes carry the same consequence: a wrong partition
# coefficient or Vmax/Km mis-links a PBPK model as surely as a wrong clearance mis-links a 1C one.
_STRUCTURAL_IDS = (_CL_IDS | _VC_IDS | _VP_IDS | _Q_IDS | {"Q49", "Q83"}
                   | {"Q410", "Q411", "Q412", "Q413"}   # G17 Kp, blood:air, Kp_derm, fu_tissue
                   | {"Q66", "Q1"}                       # Vmax, Km
                   | {"Q47", "Q50", "Q51", "Q68"}        # kel, kexcr, kmet, λ2
                   | {"Q67", "Q418"} | set(retention.COEF_IDS))   # λ1, λ3, A1–A3 (retention)


def _sig_figs(num_str: str) -> int:
    s = re.sub(r"[^\d.]", "", str(num_str))
    if "." in s:
        s = s.lstrip("0")
        return len(s.replace(".", "")) or 1
    return len(s.lstrip("0")) or 1


def _round_sig(x: float, n: int) -> float:
    if x == 0 or n <= 0:
        return 0.0
    return round(x, -int(math.floor(math.log10(abs(x)))) + (n - 1))


def _numeric_agreement(a, b, tol: float = 0.01) -> str:
    """Rounding-aware: exact (equal or match to the fewer sig-figs), within_tolerance
    (rel diff ≤ tol), else mismatch. '16.0' vs '16' → exact."""
    fa, fb = _num(a), _num(b)
    if fa is None or fb is None:
        return "mismatch" if (fa is None) != (fb is None) else "exact"
    if fa == fb:
        return "exact"
    n = min(_sig_figs(a), _sig_figs(b))
    if _round_sig(fa, n) == _round_sig(fb, n):
        return "exact"
    rel = abs(fa - fb) / max(abs(fa), abs(fb), 1e-12)
    return "within_tolerance" if rel <= tol else "mismatch"


def _is_structural(pid: str) -> bool:
    return pid in _STRUCTURAL_IDS


def _field(path, primary, secondary, agreement, note="", structural=False):
    return {"path": path, "primary": primary, "secondary": secondary,
            "agreement": agreement, "note": note, "_structural": structural}


def _params_by_key(model: dict) -> dict:
    """Key param records by (compound, bare-label) — a stable anchor across models. The
    unit paren is stripped from the label so two models rendering 'CL/F (l/h)' vs
    'CL/F (/h/l)' still align (then their values/links are compared)."""
    out = {}
    for p in model.get("parameters", []):
        if "value" in p and p.get("label_verbatim"):
            # `or ""`: a row tagged `compound: null` (the parent, untagged) must key like a row
            # with no tag at all — a None here made compare_results' sort raise (clopidogrel
            # Jung_2024::em, 2026-11-03) and the whole drug fell back to 'unchecked'.
            key = (p.get("compound") or "", _norm(_norm_label_token(p["label_verbatim"])))
            out.setdefault(key, p)
    return out


def compare_results(primary: dict, secondary: dict,
                    prim_screen: dict, sec_screen: dict, tol: float = 0.01) -> dict:
    """Deterministic field-by-field reconciliation of two interpret() models + their screen
    topologies. Returns the cross_check payload."""
    fields: list[dict] = []

    # ── compound topology (screen) — high-consequence ─────────────────────────
    for key in ("dose_compound", "primary_analyte"):
        pv, sv = (prim_screen or {}).get(key), (sec_screen or {}).get(key)
        agree = "exact" if _norm(pv or "") == _norm(sv or "") else "mismatch"
        fields.append(_field(f"screen.{key}", pv, sv, agree,
                             note="dose≠analyte distinction" if key == "primary_analyte" else "",
                             structural=True))
    pl = [(_norm(l.get("from", "")), _norm(l.get("to", "")), _norm(l.get("relation", "")))
          for l in (primary.get("links") or [])]
    sl = [(_norm(l.get("from", "")), _norm(l.get("to", "")), _norm(l.get("relation", "")))
          for l in (secondary.get("links") or [])]
    fields.append(_field("model.links", pl, sl,
                         "exact" if pl == sl else "mismatch",
                         note="parent→metabolite topology", structural=True))

    # ── apparent-ness — highest consequence ───────────────────────────────────
    fields.append(_field("model.parameterization",
                         primary.get("parameterization"), secondary.get("parameterization"),
                         "exact" if primary.get("parameterization") == secondary.get("parameterization")
                         else "mismatch", note="V/F vs V — apparent-ness", structural=True))

    # ── bioavailability.theta (e.g. the ^-0.111 exponent) ─────────────────────
    pb = (primary.get("bioavailability") or {}).get("theta")
    sb = (secondary.get("bioavailability") or {}).get("theta")
    if pb is not None or sb is not None:
        ag = ("only_one_extracted" if (pb is None) != (sb is None)
              else _numeric_agreement(pb, sb, tol))
        fields.append(_field("model.bioavailability.theta", pb, sb, ag,
                             note="dose-power exponent", structural=True))

    # ── per-parameter: link (parameter_id), value, covariate form ─────────────
    pmap, smap = _params_by_key(primary), _params_by_key(secondary)
    # Pair a parameter the two readers tagged with different compounds when its label is
    # unique on both unmatched sides. Karvaly_2021 (atorvastatin) tagged the same three rows
    # 'atorvastatin+atorvastatin lactone' in one reading and 'atorvastatin' in the other: the
    # equal values 1.74 / 0.135 / 358 became six one-sided fields and agreement fell to 0.3.
    # The compound disagreement itself is already a field (screen.primary_analyte).
    p_only = [k for k in pmap if k not in smap]
    s_only = [k for k in smap if k not in pmap]
    for k in p_only:
        same_p = [x for x in p_only if x[1] == k[1]]
        same_s = [x for x in s_only if x[1] == k[1]]
        if len(same_p) == 1 and len(same_s) == 1:
            smap[k] = smap.pop(same_s[0])
    for k in sorted(set(pmap) | set(smap), key=lambda t: (t[0], t[1])):
        pp, sp = pmap.get(k), smap.get(k)
        label = k[1]
        struct = _is_structural((pp or sp or {}).get("parameter_id", ""))
        if pp is None or sp is None:
            present = pp or sp
            fields.append(_field(f"parameters[{label}]", pp and pp.get("value"),
                                 sp and sp.get("value"), "only_one_extracted",
                                 note="present in one extraction only", structural=struct))
            continue
        # link
        if pp.get("parameter_id") != sp.get("parameter_id"):
            fields.append(_field(f"parameters[{label}].parameter_id",
                                 pp.get("parameter_id"), sp.get("parameter_id"),
                                 "mismatch", note="ontology link disagreement", structural=True))
        # value
        fields.append(_field(f"parameters[{label}].value", pp.get("value"), sp.get("value"),
                             _numeric_agreement(pp.get("value"), sp.get("value"), tol),
                             structural=struct))
        # RSE (descriptive)
        if pp.get("rse_percent") is not None or sp.get("rse_percent") is not None:
            fields.append(_field(f"parameters[{label}].rse_percent", pp.get("rse_percent"),
                                 sp.get("rse_percent"),
                                 _numeric_agreement(pp.get("rse_percent"), sp.get("rse_percent"), tol),
                                 note="descriptive", structural=False))
        # covariate forms (now reconstructed from the Q900 equation-variable rows)
        # `or ""`, not a .get default: an effect stored as `form: null` sorted against a
        # string raises TypeError, and the whole drug's cross-check falls back to 'unchecked'
        pf = sorted(e.get("form") or "" for e in
                    _eqvar_effects_for(primary.get("parameters", []), pp.get("parameter_id")))
        sf = sorted(e.get("form") or "" for e in
                    _eqvar_effects_for(secondary.get("parameters", []), sp.get("parameter_id")))
        if pf or sf:
            fields.append(_field(f"parameters[{label}].covariate_forms", pf, sf,
                                 "exact" if pf == sf else "mismatch",
                                 note="covariate form sets the equation semantics",
                                 structural=True))

    # ── summary + status effect ───────────────────────────────────────────────
    compared = [f for f in fields if f["agreement"] != "skipped"]
    n_agree = sum(1 for f in compared if f["agreement"] in ("exact", "within_tolerance"))
    n_mismatch = sum(1 for f in compared if f["agreement"] == "mismatch")
    routes = [f["path"] for f in compared
              if f["agreement"] in ("mismatch", "only_one_extracted")]

    # Asymmetric-zero (fix C): primary extracted NO parameter records but secondary did. This
    # is a stronger, qualitatively different signal than a normal field disagreement ("primary
    # found a different number") — it means the primary pass produced nothing at all while a
    # second independent model found real parameters, so the primary deserves a bounded retry
    # BEFORE its empty result is accepted. Keyed off the param maps (value-bearing labelled
    # records), not the raw fields list, so it is not confused by screen/topology-only fields.
    primary_zero_secondary_nonzero = (not pmap) and bool(smap)

    _conflict = ("mismatch", "only_one_extracted")
    # S32 — 'block' is the strongest thing the badge can say, so it is reserved for two readers
    # that CONTRADICT each other on a structural field. One reader finding a parameter the
    # other did not is a coverage difference, not a contradiction, and it was producing the
    # verdict that dominated the dg-N06A runs: 'block (agreement=0.5, 0 mismatch, 4 routed)' —
    # 8 of 12 verdicts in N06A-1, 5 of 5 in N06A-3, none of them about a disputed number. It
    # still flags, and the routed fields are unchanged, so nothing is hidden; only the word
    # changes, and with it what a reader is told the two models actually disagreed about.
    if primary_zero_secondary_nonzero:
        status_effect = "retry_primary"  # primary got nothing, secondary got real params
    elif any(f["agreement"] == "mismatch" and f["_structural"] for f in compared):
        status_effect = "block"          # structural/high-consequence CONTRADICTION
    elif any(f["agreement"] in _conflict for f in compared):
        status_effect = "flag"           # descriptive disagreement, or one-sided extraction
    else:
        status_effect = "elevate"        # all fields agree across two models

    for f in fields:
        f.pop("_structural", None)
    return {"cross_check": {
        "models": {"primary": DEFAULT_PRIMARY_MODEL, "secondary": DEFAULT_SECONDARY_MODEL},
        "fields": fields,
        "summary": {"n_compared": len(compared), "n_agree": n_agree,
                    "n_mismatch": n_mismatch,
                    "agreement_rate": round(n_agree / max(1, len(compared)), 3),
                    "primary_zero_secondary_nonzero": primary_zero_secondary_nonzero},
        "status_effect": status_effect, "routes": routes,
        "secondary_param_count": len(smap)}}


def _run_secondary(drug: str, stems: set, *, secondary_model: str, backend: str,
                   ollama_url: str, grobid_url: str) -> tuple[dict, dict]:
    """Re-run the LLM-dependent sub-steps with the secondary model into suffixed caches
    (never clobbers the primary). Returns (secondary_interpreted, secondary_screen)."""
    pdir = papers_dir(drug)
    stems = {_base_stem(s) for s in stems}          # '{stem}::{pop}' keys → the paper itself
    loc_cache = {}
    if (pdir / LOCATE_FILE).is_file():
        loc_cache = yaml.safe_load((pdir / LOCATE_FILE).read_text(encoding="utf-8")) or {}
    screen(drug, backend=backend, model=secondary_model, ollama_url=ollama_url,
           grobid_url=grobid_url, force=True, only_stems=stems, cache_suffix=XCHECK_SUFFIX)
    located = {s: loc_cache[s] for s in stems if s in loc_cache}
    tr = transcribe(drug, located, backend=backend, model=secondary_model,
                    ollama_url=ollama_url, grobid_url=grobid_url,
                    revise_on_gap=False, force=True, cache_suffix=XCHECK_SUFFIX)
    interp = interpret(drug, tr, backend=backend, model=secondary_model,
                       ollama_url=ollama_url, force=True, cache_suffix=XCHECK_SUFFIX)
    sec_screen = {}
    sp = pdir / _sfx(SCREEN_FILE, XCHECK_SUFFIX)
    if sp.is_file():
        sec_screen = yaml.safe_load(sp.read_text(encoding="utf-8")) or {}
    return interp, sec_screen


def second_cross_check(drug: str, primary_interpreted: dict, *,
                       primary_model: str = DEFAULT_PRIMARY_MODEL,
                       secondary_model: str | None = None,
                       backend: str = DEFAULT_BACKEND,
                       ollama_url: str = ollama_host(),
                       grobid_url: str = GROBID_DEFAULT_URL,
                       tolerance: float = 0.01,
                       secondary_interpreted: dict | None = None,
                       secondary_screen: dict | None = None,
                       force: bool = False, **_) -> dict:
    """Extraction redundancy across two open-weight models. For each paper, re-runs the
    LLM-dependent steps with *secondary_model* and reconciles against *primary_interpreted*.
    Computes a per-paper agreement verdict (elevate/flag/block) and caches to
    papers/_xcheckv2.yaml. The caller (_apply_cross_check_reliability) turns the verdict into
    a reliability keyword: agreement → 'confirmed'; disagreement → 'unconfirmed' with the
    FIRST extraction kept authoritative (operator policy — the mismatch is a retry signal for
    a downstream agent, not a rejection).

    *secondary_interpreted*/*secondary_screen* may be injected (skips the live run) for
    testing. Returns {stem: cross_check}."""
    secondary_model = secondary_model or secondary_for(primary_model, backend=backend)
    pdir = papers_dir(drug)
    prim_screen_all = {}
    if (pdir / SCREEN_FILE).is_file():
        prim_screen_all = yaml.safe_load((pdir / SCREEN_FILE).read_text(encoding="utf-8")) or {}

    stems = set(primary_interpreted)
    if secondary_interpreted is None:
        xbackend = _xcheck_backend(backend, secondary_model)
        xurl = _xcheck_ollama_url(ollama_url)
        avail, why = _secondary_available(xbackend, secondary_model, xurl)
        if not avail:
            _log(f"[scholarv2 xcheck] {drug}: cross-check model unavailable ({why}) — "
                 f"skipping cross-check; records accepted and flagged not-cross-checked",
                 flush=True)
            return {}                       # caller stamps every record reliability 'unchecked'
        secondary_interpreted, secondary_screen = _run_secondary(
            drug, stems, secondary_model=secondary_model, backend=xbackend,
            ollama_url=xurl, grobid_url=grobid_url)

    cache_path = pdir / "_xcheckv2.yaml"
    results: dict = {}
    if cache_path.is_file():
        try:
            results = yaml.safe_load(cache_path.read_text(encoding="utf-8")) or {}
        except yaml.YAMLError:
            results = {}

    for stem, prim_model in primary_interpreted.items():
        base = _base_stem(stem)
        # A split primary ({stem}::{pop}) is compared with the secondary's SAME split when the
        # second model split the table the same way, else with its bare paper model (it read
        # the same table, just did not split it). Screen results are per paper, not per split.
        sec_model = (secondary_interpreted or {}).get(stem)
        if sec_model is None and base != stem:
            sec_model = (secondary_interpreted or {}).get(base)
        # Neither the same split nor the bare paper model exists: the second model read the
        # paper but split its populations another way (a bare primary against split readings,
        # or `{stem}::A` against `{stem}::B`). Compare against every reading of the paper and
        # keep the closest one; the key is named in the verdict.
        cands = {}
        if sec_model is None:
            cands = {k: m for k, m in (secondary_interpreted or {}).items()
                     if isinstance(m, dict) and _base_stem(k) == base}
        if sec_model is None and not cands:
            results[stem] = {"cross_check": {"status_effect": "flag",
                             "routes": [], "note": "secondary extraction produced no model",
                             "summary": {"n_compared": 0, "n_agree": 0, "n_mismatch": 0,
                                         "agreement_rate": 0.0}}}
            continue
        matched = None
        if sec_model is not None:
            out = compare_results(prim_model, sec_model,
                                  prim_screen_all.get(base, {}),
                                  (secondary_screen or {}).get(base, {}), tol=tolerance)
        else:
            best = None
            for k in sorted(cands):
                o = compare_results(prim_model, cands[k], prim_screen_all.get(base, {}),
                                    (secondary_screen or {}).get(base, {}), tol=tolerance)
                sm = o["cross_check"]["summary"]
                score = (sm["n_compared"] > 0, sm["agreement_rate"], sm["n_compared"])
                if best is None or score > best[0]:
                    best, matched, out = (score, k), k, o
            out["cross_check"]["matched_secondary"] = matched
        out["cross_check"]["models"] = {"primary": primary_model, "secondary": secondary_model}
        # Several readers, not one slot. The cache used to be keyed by stem alone, so a second
        # cross-check with a different secondary model silently REPLACED the first: run
        # gpt-oss:120b then an OpenAI model and the first verdict was gone, with nothing in
        # the record or the docs to say it had ever existed. Each reader now keeps its own
        # entry under 'readers', keyed by model, and re-running one model updates only its
        # own slot. The top-level cross_check stays the newest reader's, so every existing
        # consumer (reviewer_agent._load_crosscheck, the docs, the compare tooling) keeps
        # working unchanged.
        prior = _readers_of((results.get(stem) or {}).get("cross_check") or {})
        out["cross_check"]["readers"] = _merge_readers(prior, out["cross_check"], secondary_model)
        results[stem] = out
        cc = out["cross_check"]
        _log(f"[scholarv2 xcheck] {stem}: {cc['status_effect']} "
              f"(agreement={cc['summary']['agreement_rate']}, "
              f"{cc['summary']['n_mismatch']} mismatch, {len(cc['routes'])} routed)", flush=True)

    pdir.mkdir(parents=True, exist_ok=True)
    cache_path.write_text(yaml.safe_dump(results, allow_unicode=True, sort_keys=False,
                                         default_flow_style=False), encoding="utf-8")
    return {s: results[s] for s in primary_interpreted if s in results}


# ── orchestration ─────────────────────────────────────────────────────────────

def _readers_of(prev_cc: dict) -> dict:
    """The reader map of a cached verdict, MIGRATING one written before readers existed.

    Without this, a second cross-check over a cache in the old single-slot shape starts from
    an empty map and the first reader's verdict is lost — exactly the overwrite the readers
    list was added to prevent."""
    prev_cc = prev_cc or {}
    readers = dict(prev_cc.get("readers") or {})
    if readers:
        return readers
    model = (prev_cc.get("models") or {}).get("secondary") or prev_cc.get("secondary_model")
    if not model or not prev_cc.get("status_effect"):
        return {}
    summary = prev_cc.get("summary") or {}
    return {str(model): {
        "status_effect": prev_cc.get("status_effect"),
        "agreement_rate": summary.get("agreement_rate", prev_cc.get("agreement_rate")),
        "n_compared": summary.get("n_compared"),
        "n_agree": summary.get("n_agree"),
        "checked_at": prev_cc.get("checked_at"),
        "migrated": True,
        "fields": [f for f in (prev_cc.get("fields") or prev_cc.get("disagreements") or [])
                   if str(f.get("agreement")) != "exact"],
    }}


def model_ids_canonical(name) -> str:
    from pharmacolib.pk import model_ids
    return model_ids.canonical(name)


def canonical_readers(readers: dict | None) -> dict:
    """{canonical model id: entry} — readers keyed by raw model string (`gpt-oss-120b`,
    `gpt-oss:120b`, `einfracz:gpt-oss-120b`) collapse to one entry per model (pk.model_ids),
    the newest check winning; the raw spellings and the serving backend stay on the entry
    (`model_raw`, `backend`). One model is one reader, whatever it was served by."""
    from pharmacolib.pk import model_ids
    out: dict = {}
    for raw, entry in (readers or {}).items():
        if not isinstance(entry, dict):
            continue
        canon, backend = model_ids.split(raw)
        e = dict(entry)
        e.setdefault("backend", backend)
        have = entry.get("model_raw")
        have = [have] if isinstance(have, str) else list(have or [])
        # an entry already keyed by the canonical id and carrying its raw spellings is final:
        # adding its own key again would change it on every pass (the recompute is idempotent)
        e["model_raw"] = sorted({*have} if (have and str(raw) == canon) else {*have, str(raw)})
        prev = out.get(canon)
        if prev is None or str(e.get("checked_at") or "") >= str(prev.get("checked_at") or ""):
            if prev is not None:
                e["model_raw"] = sorted({*e["model_raw"], *prev["model_raw"]})
            out[canon] = e
        else:
            prev["model_raw"] = sorted({*prev["model_raw"], *e["model_raw"]})
    return out


def _merge_readers(prior: dict, cc: dict, secondary_model: str, backend: str | None = None) -> dict:
    """{canonical model: verdict} for every second reader that has looked at this paper."""
    from pharmacolib.pk import model_ids
    readers = canonical_readers(prior)
    canon, prefix = model_ids.split(secondary_model)
    readers[canon] = {
        "status_effect": cc.get("status_effect"),
        "agreement_rate": (cc.get("summary") or {}).get("agreement_rate"),
        "n_compared": (cc.get("summary") or {}).get("n_compared"),
        "n_agree": (cc.get("summary") or {}).get("n_agree"),
        "checked_at": datetime.now(timezone.utc).isoformat(),
        "backend": backend or prefix,
        "model_raw": [str(secondary_model)],
        "fields": [f for f in (cc.get("fields") or [])
                   if f.get("agreement") in ("mismatch", "only_one_extracted")],
    }
    return readers


# How several readers combine into ONE verdict for the record. Conservative on purpose: the
# point of a second reading is to find disagreement, so 'confirmed' requires every reader
# that answered to agree. Taking the most favourable verdict would make each extra reader a
# search for one that will agree, and 'confirmed' would stop meaning anything.
_NO_ANSWER = (None, "", [], {})


def reader_is_empty(entry: dict | None) -> bool:
    """True when a second reader gave no opinion: stamped 'secondary_empty', or (cross-checks
    written before that stamp existed) every compared field has no secondary value at all.

    Such a reading was scored as total disagreement — 5,498 PD and 2,723 PGx dg records were
    'disputed' by a reader that returned nothing (many by v2's staged re-screen of PD v3
    records, which found '0/0 papers'). Silence is not disagreement: it counts as no reader."""
    e = entry or {}
    if e.get("status_effect") == "secondary_empty" or (e.get("summary") or {}).get("secondary_empty"):
        return True
    # Readers often store only their DISAGREEING fields, so a reader that agreed on most of
    # the record and missed one parameter also lists only null secondaries: it is empty only
    # when it agreed on nothing as well.
    n_agree = (e.get("summary") or {}).get("n_agree", e.get("n_agree"))
    if n_agree is None:
        rate = (e.get("summary") or {}).get("agreement_rate", e.get("agreement_rate"))
        n_agree = 0 if rate in (0, 0.0) else None
    if n_agree != 0:
        return False
    fields = [f for f in (e.get("fields") or []) if isinstance(f, dict) and "secondary" in f]
    return bool(fields) and all(f.get("secondary") in _NO_ANSWER for f in fields)


def combine_readers(readers: dict, primary_model: str | None = None) -> dict:
    """{'verdict', 'n_agree', 'n_readers', 'models'} over {model: entry}. A reader that gave
    no answer (reader_is_empty) is not counted; readers are counted per DISTINCT model
    (canonical_readers), and a reader that is the primary's own model is not independent."""
    from pharmacolib.pk import model_ids
    entries = {m: e for m, e in canonical_readers(readers).items()
               if (e or {}).get("status_effect") and not reader_is_empty(e)}
    if primary_model:
        entries.pop(model_ids.canonical(primary_model), None)
    if not entries:
        return {"verdict": "unchecked", "n_agree": 0, "n_readers": 0, "models": []}
    agree = [m for m, e in entries.items() if e["status_effect"] == "elevate"]
    blocked = [m for m, e in entries.items() if e["status_effect"] == "block"]
    verdict = majority_verdict(len(agree), len(blocked), len(entries), n_backing(entries.values()))
    return {"verdict": verdict, "n_agree": len(agree), "n_readers": len(entries),
            "models": sorted(entries)}


def n_backing(entries) -> int:
    """Readers that back the first reading: no contradiction ('block'), and an agreement rate
    that reaches xcheck_min_agreement (X1's threshold)."""
    try:
        from pharmacolib.pk.reviewer_agent import xcheck_min_agreement
        thr = xcheck_min_agreement()
    except Exception:
        thr = 0.5
    n = 0
    for e in entries:
        r = (e or {}).get("agreement_rate")
        if (e or {}).get("status_effect") != "block" and (r is None or float(r) >= thr):
            n += 1
    return n


def majority_verdict(n_agree: int, n_blocked: int, n_readers: int,
                     n_backers: int | None = None) -> str:
    """The combined verdict of the readers that answered.

    confirmed — every reader agrees. disputed — a reader contradicts a structural parameter.
    majority — a reader contradicts, but at least as many readers back the first reading
    (n_backing: no contradiction, agreement at the threshold): with the first reading they
    outvote it (operator policy 2026-12-03: first + third reading against the second). The
    first reading alone against one contradicting reader stays disputed.
    partial — no contradiction, but not every reader agrees (one-sided fields)."""
    if n_readers and n_agree == n_readers:
        return "confirmed"
    if n_blocked:
        n_not = n_readers - n_blocked if n_backers is None else n_backers
        return "majority" if n_not >= 1 and n_not >= n_blocked else "disputed"
    return "partial"


# combined verdicts that leave the first reading confirmed (reliability 'confirmed')
CONFIRMING_VERDICTS = ("confirmed", "majority")


def _apply_cross_check_reliability(interpreted: dict, xres: dict) -> None:
    """Stamp each interpreted model with a cross-check reliability verdict (operator policy).

    Two models AGREE (status_effect 'elevate') → reliability 'confirmed' (the extraction is
    corroborated). They DISAGREE ('flag'/'block') → the FIRST (primary) extraction is kept
    AUTHORITATIVE and the model is marked 'unconfirmed', with the disagreeing fields recorded
    so a downstream agent can revise the scholar prompts/process and retry. A missing/failed
    secondary run → 'unchecked'. This never mutates the primary parameters nor the validate
    status — disagreement is a signal, not a rejection."""
    for stem, model in interpreted.items():
        cc = (xres.get(stem) or {}).get("cross_check") or {}
        if not cc:
            model["cross_check"] = {"reliability": "unchecked",
                                    "note": "not cross-checked (secondary model unavailable or not set)"}
            continue
        # A secondary that read nothing for this record has no opinion about it. Scoring its
        # silence as disagreement is what made PD block 94 % of its verdicts; PGx and PD both
        # distinguish it, and the review tier (review_params.compare_review) now emits it too.
        if reader_is_empty(cc) or (cc.get("readers") and combine_readers(cc["readers"])["verdict"] == "unchecked"):
            model["cross_check"] = {
                "reliability": "unchecked",
                "authoritative": "primary",
                "secondary_extraction": "empty",
                "note": ("secondary model produced no extraction for this record — "
                         "not evidence against primary"),
                "disagreements": [],
                "readers": cc.get("readers") or {}}
            continue
        disagreements = [
            {"path": f.get("path"), "primary": f.get("primary"),
             "secondary": f.get("secondary"), "agreement": f.get("agreement")}
            for f in cc.get("fields", [])
            if f.get("agreement") in ("mismatch", "only_one_extracted")]
        primary_model = (cc.get("models") or {}).get("primary")
        readers = canonical_readers(cc.get("readers") or {})
        combined = combine_readers(readers, primary_model)
        block = {
            # 'reliability' stays the single word every existing consumer reads. With more
            # than one reader it is the COMBINED verdict: confirmed only when every reader
            # that answered agreed.
            "reliability": ("confirmed" if combined["verdict"] in CONFIRMING_VERDICTS
                            else "unconfirmed" if combined["verdict"] in ("partial", "disputed")
                            else "confirmed" if cc.get("status_effect") == "elevate"
                            else "unconfirmed"),
            "authoritative": "primary",          # first extraction wins on disagreement
            "primary_model": model_ids_canonical(primary_model) if primary_model else None,
            "secondary_model": (model_ids_canonical((cc.get("models") or {}).get("secondary"))
                                if (cc.get("models") or {}).get("secondary") else None),
            "agreement_rate": (cc.get("summary") or {}).get("agreement_rate"),
            "disagreements": disagreements,      # empty when confirmed
            "readers": readers,                  # {model: verdict} — every second reading
            "combined": combined,                # verdict + how many readers agreed
        }
        # Fix C: an asymmetric-zero verdict that survived the bounded primary retry (primary
        # STILL empty while secondary found params) — record it explicitly so a downstream
        # reviewer can route the paper to a human/engineer. Primary remains authoritative
        # (empty), never overwritten by the secondary.
        if cc.get("status_effect") == "retry_primary":
            block["note"] = ("primary extracted zero params, secondary found "
                             f"{cc.get('secondary_param_count', '?')}; "
                             + ("retried, still empty" if cc.get("retried_zero")
                                else "retry pending"))
            block["primary_zero_secondary_nonzero"] = True
        model["cross_check"] = block


def _stamp_interpret_cache(drug: str, interpreted: dict) -> None:
    """Re-persist papers/_interpretv2.yaml with the cross-check reliability block merged into
    each model (interpret() wrote the models before the cross-check verdict existed)."""
    pdir = papers_dir(drug)
    cache_path = pdir / INTERPRET_FILE
    data: dict = {}
    if cache_path.is_file():
        try:
            data = yaml.safe_load(cache_path.read_text(encoding="utf-8")) or {}
        except yaml.YAMLError:
            data = {}
    data.update(interpreted)
    pdir.mkdir(parents=True, exist_ok=True)
    cache_path.write_text(yaml.safe_dump(data, allow_unicode=True, sort_keys=False,
                                         default_flow_style=False), encoding="utf-8")


_STATUS_RANK = {"extracted": 0, "needs_review": 1, "route_to_review": 2, "rejected": 3}


def _retry_score(model: dict | None) -> tuple:
    """How good an interpret record is, for 'strictly better' comparisons. Higher sorts first:
    value-bearing parameters, then a better validate status, then raw parameter count."""
    if not model:
        return (-1, -9, -1)
    return (len(_params_by_key(model)),
            -_STATUS_RANK.get(str(model.get("status") or ""), 9),
            len(model.get("parameters") or []))


def _retry_improves(previous: dict | None, candidate: dict | None) -> bool:
    """Only a STRICTLY better candidate replaces what is on disk. Equal is not better: the
    retry is deterministic (temperature 0), so an equal result is the same answer paid for
    twice, and taking it would still overwrite the transcript it came from."""
    return _retry_score(candidate) > _retry_score(previous)


def _restore_after_failed_retry(drug, stem, base, prev_interp, prev_val, prev_tr,
                                interpreted: dict, validated: dict, xres: dict) -> None:
    """Put back what the retry overwrote, and mark the stem so no later run pays for the same
    deterministic re-read. The verdict itself is left as it was — the retry produced no new
    evidence, so it must not change what the cross-check concluded."""
    pdir = papers_dir(drug)
    if prev_interp is not None:
        interpreted[stem] = prev_interp
    if prev_val is not None:
        validated[stem] = prev_val
    if prev_tr is not None:
        p = pdir / TRANSCRIBE_FILE
        try:
            cache = yaml.safe_load(p.read_text(encoding="utf-8")) or {} if p.is_file() else {}
        except yaml.YAMLError:
            cache = {}
        cache[base] = prev_tr
        p.write_text(yaml.safe_dump(cache, allow_unicode=True, sort_keys=False,
                                    default_flow_style=False), encoding="utf-8")
    entry = xres.setdefault(stem, {"cross_check": {}})
    cc = entry.setdefault("cross_check", {})
    cc["retried_zero"] = True
    cc["retry_exhausted"] = True
    cc["retry_note"] = ("the zero-extraction retry did not improve on the first pass; the "
                        "first pass is kept and this paper is not retried again")
    _log(f"[scholarv2 xcheck] {stem}: post-retry no better than the first pass — "
         f"original kept, marked exhausted", flush=True)


def _retry_zero_extractions(drug: str, interpreted: dict, validated: dict, xres: dict, *,
                            secondary_model: str = DEFAULT_SECONDARY_MODEL, **kwargs) -> list:
    """Fix C — bounded primary retry for the asymmetric-zero case.

    For each stem whose cross-check verdict is 'retry_primary' (the primary model extracted
    ZERO parameter records while the secondary model found real ones), give the PRIMARY model
    one second attempt with an explicit zero-extraction hint appended to the transcribe prompt,
    then re-reconcile against the ALREADY-COMPUTED secondary extraction (loaded from the
    suffixed caches, so the secondary model is not re-run). This never promotes the secondary
    model's values — the primary must reach its own result; the retry only guards against a
    spuriously empty primary pass (e.g. a decimal-comma / non-English / footnoted table the
    first pass silently dropped). One-shot per stem (guarded by cross_check.retried_zero) so it
    cannot loop. Mutates *interpreted*/*validated*/*xres* in place; returns retried stems.

    *kwargs* carries the primary backend/model/url params (force/force_screen already popped by
    the caller)."""
    retry_stems = [
        s for s, r in (xres or {}).items()
        if ((r.get("cross_check") or {}).get("status_effect") == "retry_primary"
            and not (r.get("cross_check") or {}).get("retried_zero"))]
    if not retry_stems:
        return []

    pdir = papers_dir(drug)

    def _load(name):
        p = pdir / name
        if p.is_file():
            try:
                return yaml.safe_load(p.read_text(encoding="utf-8")) or {}
            except yaml.YAMLError:
                return {}
        return {}

    loc_cache = _load(LOCATE_FILE)                                   # primary, deterministic
    sec_interp = _load(_sfx(INTERPRET_FILE, XCHECK_SUFFIX))          # retained secondary run
    sec_screen = _load(_sfx(SCREEN_FILE, XCHECK_SUFFIX))
    prim_screen_all = _load(SCREEN_FILE)

    retried: list = []
    for stem in retry_stems:
        base = _base_stem(stem)                      # '{stem}::{pop}' → the paper to re-read
        if base not in loc_cache:
            continue
        _log(f"[scholarv2 xcheck] {stem}: retry_primary — re-running primary "
             f"with zero-extraction hint", flush=True)
        # NEVER REGRESS. The retry re-runs transcribe with force=True, which OVERWRITES this
        # paper's transcript, and then overwrites the interpret record with whatever came
        # back. A retry that reads the table worse than the first pass therefore used to
        # replace a good transcript with a bad one and there was no way back: dg-N06A showed
        # 'post-retry retry_primary (0 primary param(s) now)' — a second deterministic read
        # that found nothing and still took the caches with it. So the previous state is held
        # and restored unless the candidate is strictly better.
        prev_interp = interpreted.get(stem)
        prev_val = validated.get(stem)
        prev_tr = (_load(TRANSCRIBE_FILE) or {}).get(base)
        located_sub = {base: loc_cache[base]}
        with _with_retry_hint(_ZERO_RETRY_HINT):
            tr = transcribe(drug, located_sub, force=True, **kwargs)
            it = interpret(drug, tr, force=True, **kwargs)
        # the retry may split the paper differently: take this key, else its bare model
        new_model = it.get(stem) if stem in it else it.get(base)
        val = validate(drug, {stem: new_model} if new_model is not None else {},
                       force=True, **kwargs)
        if new_model is None or not _retry_improves(prev_interp, new_model):
            _restore_after_failed_retry(drug, stem, base, prev_interp, prev_val, prev_tr,
                                        interpreted, validated, xres)
            retried.append(stem)         # the exhaustion stamp must be persisted
            continue
        interpreted[stem] = new_model
        if stem in val:
            validated[stem] = val[stem]

        sec_model = sec_interp.get(stem)
        if sec_model is None and base != stem:
            sec_model = sec_interp.get(base)
        if sec_model is not None:
            out = compare_results(new_model, sec_model,
                                  prim_screen_all.get(base, {}), sec_screen.get(base, {}))
            out["cross_check"]["models"] = {"primary": DEFAULT_PRIMARY_MODEL,
                                            "secondary": secondary_model}
        else:
            out = xres.get(stem, {"cross_check": {}})
        out["cross_check"]["retried_zero"] = True
        xres[stem] = out
        retried.append(stem)
        n_now = len(_params_by_key(new_model))
        cc = out.get("cross_check", {})
        _log(f"[scholarv2 xcheck] {stem}: post-retry {cc.get('status_effect', 'n/a')} "
             f"({n_now} primary param(s) now)", flush=True)

    if retried:                                                     # persist updated verdicts
        cache_path = pdir / "_xcheckv2.yaml"
        all_x = _load("_xcheckv2.yaml")
        for s in retried:
            all_x[s] = xres[s]
        pdir.mkdir(parents=True, exist_ok=True)
        cache_path.write_text(yaml.safe_dump(all_x, allow_unicode=True, sort_keys=False,
                                             default_flow_style=False), encoding="utf-8")
    return retried


def extract_pk_params_variant(drug: str, *, rounds: int = 1, min_gain: float = 0.5,
                              out_dir: str | None = None,
                              only_stems: set[str] | None = None,
                              cross_check: bool | None = None,
                              secondary_model: str | None = None,
                              **extract_full_kwargs) -> dict:
    """Population-PK extraction as the scholarv2 pipeline: screen → locate → transcribe →
    interpret → validate → second_cross_check. Signature mirrors
    scholar_agent.extract_pk_params so it can be swapped in at step 4.

    second_cross_check re-runs the LLM steps with a second model of a DIFFERENT family
    (secondary_for: qwen ↔ gpt-oss:120b, gpt-oss ↔ qwen3.8:27b-mtp-q8_0) and is now
    MANDATORY: agreement marks the model reliability 'confirmed'; disagreement keeps the FIRST
    extraction authoritative and marks it 'unconfirmed' (with the disagreeing fields) for a
    downstream agent to act on. Disable with PK_SCHOLAR_XCHECK=0; it is auto-skipped when
    *out_dir* is set (the single-model benchmark). When the cross-check model is not
    configured or not reachable the step is SKIPPED (not failed): the primary extractions
    are accepted and flagged 'unchecked' (not cross-checked). *cross_check* is tri-state: True forces
    it on, False forces it off, None (default) follows PK_SCHOLAR_XCHECK / --no-xcheck.

    `rounds`/`min_gain` are accepted for signature compatibility but unused: scholarv2 is
    deterministic per paper, so N-sample self-consensus adds nothing — its redundancy is
    the (opt-in) two-model second_cross_check instead.

    Returns ALL interpret() models keyed by paper stem, each carrying its validate()
    status. Returning every modelled paper (not only validate-accepted ones) is deliberate:
    the scholar_agent requery loop treats a non-empty return as "relevant papers were
    modelled — stop widening the PubMed query". A paper that was modelled but flagged
    (needs_review) is still the right kind of paper; requerying for MORE papers would not
    fix an intrinsic issue (e.g. a mis-read Vp). Downstream gating on validate status is
    the engineer's job (it builds only status=extracted / route_to=engineer_replication).
    {} only when no popPK model could be built at all.
    """
    _log(f"[scholarv2] extract_pk_params_variant: pipeline for {drug!r}")
    # `force` re-runs ALL yaml stages (screen→locate→transcribe→interpret→validate). The
    # screen stage re-runs on `force` OR `force_screen` — either flag re-does the compound/
    # popPK classification + drug-scoping gate (cache _screenv2.yaml). `force_screen` is kept
    # as a way to re-screen WITHOUT redoing the (expensive) modelling stages.
    force = bool(extract_full_kwargs.pop("force", False))
    force_screen = bool(extract_full_kwargs.pop("force_screen", False))
    # PDF-evidence force: re-run the vision page-table re-extraction (otherwise the cached
    # {stem}_table_p{page}_N.json is reused across runs).
    force_extract_pdf = bool(extract_full_kwargs.pop("force_extract_pdf", False))
    screened    = screen(drug, only_stems=only_stems, force=force or force_screen,
                         **extract_full_kwargs)
    located     = locate(drug, screened, force=force, **extract_full_kwargs)
    transcribed = transcribe(drug, located, force=force,
                             force_extract_pdf=force_extract_pdf, **extract_full_kwargs)
    interpreted = interpret(drug, transcribed, force=force, **extract_full_kwargs)
    # touched_papers: every paper this pass SCREENED, not only those that yielded a record.
    # It lets validate() drop a cached verdict for a paper the screen has since rejected —
    # such a paper produces no interpret key at all, so interpreted alone cannot name it.
    validated   = validate(drug, interpreted, force=force,
                           touched_papers=set(screened), **extract_full_kwargs)

    # Mandatory two-model cross-check (operator policy): agree → reliability 'confirmed';
    # disagree → keep the FIRST extraction authoritative, mark 'unconfirmed', record the
    # disagreeing fields for a downstream agent. Skipped in the single-model benchmark
    # (out_dir set) and behind the PK_SCHOLAR_XCHECK=0 escape hatch. A failed/absent secondary
    # model must never abort the drug run — the models are then marked 'unchecked'.
    _xcheck_on = os.environ.get("PK_SCHOLAR_XCHECK", "1").strip().lower() not in {
        "0", "false", "no", "off"}
    # Tri-state, matching scholarpd/scholarpgx: True forces the check on, False forces it OFF,
    # None (the default) defers to PK_SCHOLAR_XCHECK / --no-xcheck. The old two-state form was
    # `cross_check or _xcheck_on`, under which False was indistinguishable from unset and a
    # caller could not turn the check off in-process at all.
    if interpreted and (cross_check or (cross_check is None and _xcheck_on)) and not out_dir:
        xres: dict = {}
        # The second reader is chosen from the PRIMARY's family (see secondary_for): a qwen
        # run is checked by gpt-oss:120b, a gpt-oss run by qwen3.8:27b-mtp-q8_0.
        secondary_model = secondary_model or secondary_for(extract_full_kwargs.get("model"),
                                                           backend=extract_full_kwargs.get("backend", DEFAULT_BACKEND))
        _log(f"[scholarv2 xcheck] {drug}: primary "
             f"{extract_full_kwargs.get('model') or DEFAULT_PRIMARY_MODEL} × secondary {secondary_model}")
        try:
            xres = second_cross_check(drug, interpreted, secondary_model=secondary_model,
                                      **extract_full_kwargs)
        except Exception as e:
            _log(f"[scholarv2] {drug}: second_cross_check failed "
                 f"({type(e).__name__}: {e}) — models marked cross-check 'unchecked'")
        # Fix C: where the primary extracted nothing but the secondary found real parameters,
        # give the primary one bounded, hinted retry before its empty result is accepted. Never
        # promotes secondary values (primary wins) — it only re-reconciles after the retry.
        try:
            retried = _retry_zero_extractions(drug, interpreted, validated, xres,
                                              secondary_model=secondary_model,
                                              **extract_full_kwargs)
            if retried:
                _log(f"[scholarv2] {drug}: retried primary on {len(retried)} zero-extraction "
                     f"paper(s): {', '.join(retried)}")
        except Exception as e:
            _log(f"[scholarv2] {drug}: zero-extraction retry failed "
                 f"({type(e).__name__}: {e}) — keeping original primary result")
        _apply_cross_check_reliability(interpreted, xres)
        _stamp_interpret_cache(drug, interpreted)
        n_conf = sum(1 for m in interpreted.values()
                     if (m.get("cross_check") or {}).get("reliability") == "confirmed")
        n_unconf = sum(1 for m in interpreted.values()
                       if (m.get("cross_check") or {}).get("reliability") == "unconfirmed")
        _log(f"[scholarv2] {drug}: cross-check {n_conf} confirmed / {n_unconf} unconfirmed "
             f"(primary kept authoritative) / {len(interpreted) - n_conf - n_unconf} unchecked")

    n_accepted = sum(
        1 for s in interpreted
        if (validated.get(s, {}).get("scholar_validation", {}) or {})
        .get("provisional_status") == "extracted")
    n_rejected = sum(
        1 for s in interpreted
        if (validated.get(s, {}).get("scholar_validation", {}) or {})
        .get("provisional_status") == "rejected")
    n_review = max(0, len(interpreted) - n_accepted - n_rejected)
    _log(f"[scholarv2] {drug}: {len(interpreted)} paper(s) modelled "
          f"({n_accepted} accepted / {n_review} need review / {n_rejected} rejected)")

    # Ground-truth comparison (opt-in per drug): when a hand-curated _truth_pk.yaml exists,
    # score this extraction against it → _crosstruth.yaml. Absent file ⇒ no-op. Never mutates
    # the extraction; disable with PK_SCHOLAR_TRUTH=0.
    _truth_on = os.environ.get("PK_SCHOLAR_TRUTH", "1").strip().lower() not in {
        "0", "false", "no", "off"}
    if _truth_on:
        try:
            from pharmacolib.evaluation import truth as _ct
            if (papers_dir(drug) / _ct.TRUTH_FILE).is_file():
                _ct.compare_to_truth(drug)
        except Exception as e:                                       # noqa: BLE001
            _log(f"[scholarv2] {drug}: ground-truth compare failed "
                 f"({type(e).__name__}: {e})")
    return interpreted
