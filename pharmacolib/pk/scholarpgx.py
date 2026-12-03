#!/usr/bin/env python3
"""
pk/scholarpgx.py — PHARMACOGENOMIC-effect extraction, sibling of scholarv2.py / scholarpd.py.

scholarv2 extracts population PK, scholarpd population PD. scholarpgx extracts how a
pharmacogene's variant CHANGES a PK or PD parameter. Structurally this is COVARIATE
extraction: the output is a set of θ modifiers on named parameters, expressed in the SAME
closed-form covariate vocabulary (categorical_fractional / additive_shift / power) already
used by PK/PD interpret(). It introduces no new algebra. What it adds:
  - gene identity + a diplotype→phenotype mapping layer (per-gene, reusable across drugs);
  - a `mechanism` tag that decides which parameter the θ attaches to and whether it is PK
    or PD (metabolism/transport/formation → PK; target → PD);
  - handling for effects that are NOT parameter covariates: HLA-type SAFETY alleles predict
    hypersensitivity, not a parameter change — routed to safety_flags, never a θ.

Hard DAG dependency: scholarv2 (and scholarpd for PD-parameter effects) must have run for
the drug — an extracted θ must ATTACH to a parameter that already exists in _interpretv2.yaml
/ _interpretpd.yaml. A θ on a non-existent parameter is not_resolved (blocks).

Artifacts under {kb}/drugs/drug_{slug}/papers/ (skip-if-exists unless force):
  _pgx_relevance.yaml, _screenpgx.yaml, _locatepgx.yaml, _transcribepgx.yaml,
  _interpretpgx.yaml, _validatepgx.yaml, _crosscheckpgx.yaml — the interpret/validate/
  crosscheck files keyed by {stem}::{gene}::{parameter_id} (one paper → several gene×param
  effects, e.g. warfarin CYP2C9-on-CL AND VKORC1-on-EC50).

Usage:
  python -m pharmacolib.pk.scholarpgx warfarin [--stages screen,locate] [--force]
"""

from __future__ import annotations

from pharmacolib.llm_defaults import ollama_host

from pharmacolib.llm_defaults import DEFAULT_BACKEND
from pharmacolib.literature.fetch_pubmed import DEFAULT_MAX_RESULTS
import argparse
import os
import re
import sys
from pathlib import Path

import yaml

from pharmacolib import paths
from pharmacolib.pk import scholarv2 as v2
from pharmacolib.pk import screen_schema as _schema
from pharmacolib.pk import scholarpd as pd
from pharmacolib.pk.agent import (
    DEFAULT_MODELS, GROBID_DEFAULT_URL, make_backend, papers_dir, slugify,
)
from pharmacolib.pk.refine import group_papers, metadata_abstract, scored_before_pdf
from pharmacolib.config_loader import modality, prompt

_log = v2._log
_num = v2._num
_norm = v2._norm
_sfx = v2._sfx
_yn = v2._yn
_parse_pipe = v2._parse_pipe
NIL_ID = v2.NIL_ID
DEFAULT_PRIMARY_MODEL = v2.DEFAULT_PRIMARY_MODEL
DEFAULT_SECONDARY_MODEL = v2.DEFAULT_SECONDARY_MODEL

# reuse scholarpd's small IO/format helpers verbatim
_load_cache = pd._load_cache
_scope_cache = pd._scope_cache
_persist = pd._persist
_now = pd._now
_flat_yaml = pd._flat_yaml
_int = pd._int

RELEVANCE_FILE = "_pgx_relevance.yaml"
SCREEN_FILE = "_screenpgx.yaml"
LOCATE_FILE = "_locatepgx.yaml"
TRANSCRIBE_FILE = "_transcribepgx.yaml"
INTERPRET_FILE = "_interpretpgx.yaml"
VALIDATE_FILE = "_validatepgx.yaml"
XCHECK_FILE = "_crosscheckpgx.yaml"

PK_INTERPRET_FILE = v2.INTERPRET_FILE                 # _interpretv2.yaml (θ attaches to these)
PD_INTERPRET_FILE = pd.INTERPRET_FILE                 # _interpretpd.yaml

PGX_REFERENCE = paths.REPO_ROOT / "data" / "inputs" / "pgx" / "pgx_reference.yaml"

# mechanism → (applies_to, legal target Q-codes). A target mechanism on CL, or a metabolism
# mechanism on EC50, is a contradiction (G3).
_MECH_APPLIES = {"metabolism": "pk", "transport": "pk", "formation": "pk",
                 "target": "pd", "safety_allele": "none", "unknown": "unknown"}
_CL_IDS = {"Q22", "Q27", "Q23", "Q24", "Q26", "Q25", "Q79", "Q3",      # clearances, incl. the
           "Q351", "Q375"}                                          # metabolite's CL/fm
_FORM_IDS = {"Q305", "Q45", "Q30", "Q69", "Q99", "Q80"}               # formation / kfm / fm
_F_V_IDS = {"Q40", "Q87", "Q41", "Q42", "Q43", "Q61", "Q63", "Q76", "Q290", "Q64", "Q82",
            "Q367", "Q376"}
_TARGET_IDS = {"Q320", "Q321", "Q322", "Q323", "Q324", "Q325", "Q326", "Q327", "Q328"}
_MECH_LEGAL_IDS = {
    "metabolism": _CL_IDS | _FORM_IDS,
    "transport": _F_V_IDS | _CL_IDS | _TARGET_IDS,   # BCRP → baseline urate (Vora_2021)
    "formation": _FORM_IDS | _CL_IDS,
    "target": _TARGET_IDS,
}
_MECHANISMS = set(_MECH_APPLIES)

# Apparent/true parameter FAMILIES — a genotype effect on "CL" attaches to whichever the
# drug's PK model actually carries (CL Q22 for an IV drug, CL/F Q27 for oral), and likewise
# for volumes. Attachment is family-aware, not exact-Q-code.
_PARAM_FAMILY = {
    # ── PK ──
    "Q22": "CL", "Q27": "CL", "Q23": "CL", "Q24": "CL", "Q26": "CL", "Q25": "CL", "Q79": "CL",
    "Q351": "CL", "Q375": "CL",                                  # metabolite CL/fm (normalised)
    "Q30": "Q", "Q69": "Q", "Q99": "Q", "Q80": "Q",
    "Q61": "V", "Q63": "V", "Q76": "V", "Q290": "V", "Q367": "V", "Q376": "V",
    "Q64": "V2", "Q82": "V2",
    "Q305": "FORM", "Q45": "FORM",
    "Q49": "KA",
    "Q40": "F", "Q87": "F",
    # ── PD (a genotype 'sensitivity' effect attaches to whichever potency/effect param the
    #    PD model carries — EC50 vs IC50 vs C50 vs KD are one POTENCY family, etc.) ──
    "Q321": "POTENCY", "Q322": "POTENCY", "Q331": "POTENCY",     # EC50 / IC50 / KD (drug potency)
    "Q320": "EMAX", "Q323": "EMAX",                              # Emax / Imax (max effect)
    "Q324": "BASELINE", "Q336": "BASELINE",                      # E0 / R0 (response baseline)
    "Q325": "HILL", "Q326": "KE0", "Q327": "KIN", "Q328": "KOUT",
}
# PD parameter families a genotype PD effect targets (used to route by affected_process).
_PD_POTENCY_IDS = {"Q321", "Q322", "Q331"}
_PD_BASELINE_IDS = {"Q324", "Q336"}
# NCA exposure metrics a genotype effect is often reported on. AUC ∝ 1/CL, so a genotype's
# AUC ratio maps to an INVERSE CL effect (attached to the clearance family). Cmax is softer
# but for a fixed F/ka also scales ~1/CL, so treated the same with a flag.
_EXPOSURE_AUC = {"Q88", "Q17", "Q74", "Q19", "Q18", "Q189"}
_EXPOSURE_CMAX = {"Q32", "Q174"}
_EXPOSURE_IDS = _EXPOSURE_AUC | _EXPOSURE_CMAX


def _family_attach(pid: str, present: set[str]) -> str | None:
    """Return a Q-code actually present in the drug's model that is the SAME parameter as
    *pid* (apparent/true family), or None. So a CL/F(Q27) effect attaches to a model's CL(Q22)."""
    if pid in present:
        return pid
    fam = _PARAM_FAMILY.get(pid)
    if fam:
        for q in present:
            if _PARAM_FAMILY.get(q) == fam:
                return q
    return None


# A genotype/phenotype token: a diplotype (*1/*2), a SNP genotype (T/T, C/T, GG, GA), an I/D,
# a carrier label, OR a metabolizer-phenotype class (PM/IM/EM/UM/NM/RM, "poor metabolizer",
# expresser/non-expresser) — item #16.1: tables are commonly stratified by phenotype class, not
# just diplotype, and the transcriber must bind that dimension too (previously only diplotype/
# SNP tokens matched, so a PM/IM/EM/UM header fell through to the unbound plain-row fallback).
# Used to split "{genotype} — {metric}" stratified NCA table rows.
_GENOTYPE_RE = re.compile(
    # allele/allele: nucleotides or allele words only — a bare letters/letters matched CL/fm,
    # V/F and so read every popPK parameter table as genotype-stratified (allopurinol Wen_2023)
    r"^(?:\*\d+\w*/\*\d+\w*|(?:wt|mut|var|ref|ins|del|[ACGT]{1,3})/(?:wt|mut|var|ref|ins|del|[ACGT]{1,3})|"
    r"[ACGT]{2}|"
    r"\d{2,5}[ACGT]{2}|\d{2,5}[ACGT]>[ACGT]|I/[ID]|D/[ID]|"
    r"(?:non[- ]?)?carrier|wild[- ]?type|variant|homozyg\w*|heterozyg\w*|"
    r"(?:non[- ]?)?expresser|PM|IM|EM|UM|NM|RM|"
    r"(?:poor|intermediate|extensive|normal|ultra[- ]?rapid|rapid)[- ]?metaboliz?er)$",
    re.IGNORECASE)


def _clean_geno(s: str) -> str:
    """Strip a subject count / parenthetical from a genotype cell so it matches _GENOTYPE_RE:
    '3435CC, n = 18' → '3435CC', '*1/*2 (n=5)' → '*1/*2'."""
    s = re.sub(r",?\s*n\s*=\s*\d+", "", str(s or ""), flags=re.IGNORECASE)
    s = re.sub(r"\s*\([^)]*\)", "", s)
    return s.strip()


def _split_geno_metric(label: str) -> tuple[str | None, str]:
    """Split a stratified label into (genotype, metric), with the genotype on EITHER side —
    '{genotype} — {metric}' (genotype in the row) OR '{metric} — {genotype}' (genotype in the
    column of a transposed table, e.g. 'Plasma tolvaptan — 3435CC'). (None, label) when neither
    side is a genotype."""
    parts = re.split(r"\s+[—–]\s+|\s+-\s+", str(label or ""), maxsplit=1)
    if len(parts) != 2:
        return None, str(label or "")
    a, b = parts[0].strip(), parts[1].strip()
    if _GENOTYPE_RE.match(_clean_geno(a)):
        return _clean_geno(a), b
    if _GENOTYPE_RE.match(_clean_geno(b)):
        return _clean_geno(b), a                     # genotype was the column header
    return None, str(label or "")


def _parse_genotype_stratified_table(rows: list, tid: str) -> list[dict]:
    """Read a genotype-stratified table into '{metric} — {genotype}' records with the MEDIAN
    value, whether genotypes are COLUMN headers (metrics in rows — the common transposed layout)
    or ROW labels. Recovers per-genotype values the plain grid parser drops because they are
    'median (IQR)' cells."""
    if len(rows) < 2:
        return []
    return _genotype_records(v2._rows_to_records(rows, rows[0], tid, [], "structural")[0])


def _genotype_records(records):
    """PGx-specific labels over shared facts; statistics never become phenotype values."""
    out = []
    for record in records:
        if record.get("role_hint") not in ("structural", "covariate", "observation"):
            continue
        geno, metric = _split_geno_metric(record.get("label_verbatim", ""))
        if geno:
            out.append({**record, "label_verbatim": f"{metric} — {geno}",
                        "value": _num(record.get("value")), "phenotype_label": geno})
    return out


# ── covariate-model θ: a genotype fitted INTO the paper's popPK/PD model ─────────
# Three printed forms, one reading. The model table states the θ itself, so this outranks a
# genotype-stratified NCA table (descriptive) and needs no LLM:
#   'θgenotype(CA)= 0.354 (29.3)'  a cell under the parameter's equation row
#                                  'BaselineSUA(mg/dl)=θ×(1+θgenotype)×…' (allopurinol Vora_2021)
#   'SLC22A12 rs505802 T allele'   a per-allele coefficient (0.32) under 'Effects of covariates
#                                  on CL/fm', or '… A allele on IC50' — expanded to genotypes by
#                                  the stated genetic model (allopurinol Wen_2023)
#   'fm1~IM'                       a per-phenotype coefficient on the named parameter
#                                  (clopidogrel Jung_2024)
_NUM_RE = re.compile(r"[-+]?\d+(?:\.\d+)?")
_THETA_CELL_RE = re.compile(r"^\s*θ\s*([A-Za-z][\w ]*?)\s*\(\s*([^()]+?)\s*\)\s*=\s*([-+]?\d+(?:\.\d+)?)")
_ALLELE_ROW_RE = re.compile(
    r"^(?:(?P<gene>[A-Z][A-Z0-9-]{1,}[0-9][A-Z0-9-]*)\s+)?(?:(?P<rs>rs\d+)\s*)?"
    r"(?:(?P<ref>[ACGT])\s*>\s*)?(?P<allele>[ACGT])\s*allele(?:\s+carriers?)?"
    r"(?:\s+on\s+(?P<target>.+?))?$")
_CAT_ROW_RE = re.compile(r"^(?P<target>[A-Za-z][\w/ ]{0,24}?)\s*[~:]\s*(?P<cat>[A-Za-z]{2}|[ACGT]{2})$")
_SECTION_ON_RE = re.compile(r"\b(?:effects?\s+of\s+)?covariates?\s+on\s+(.+)$", re.IGNORECASE)
_CAMEL_RE = re.compile(r"(?<=[a-z])(?=[A-Z])")


_METABOLIZER_CATS = {"PM", "IM", "EM", "NM", "RM", "UM"}


def _signed(text: str) -> float | None:
    m = _NUM_RE.search(str(text or "").replace("−", "-").replace("–", "-"))
    return float(m.group()) if m else None


def _footnote_markers(note: str) -> set[str]:
    """Footnote letters a table note defines ('aAn additive genetic model …' → {'a'}). GROBID
    runs the marker into the previous word ('serum urateaAn additive'), so any a–h directly
    before a capitalised word counts; a label loses one only where it cannot be a word."""
    return set(re.findall(r"([a-h])(?=[A-Z](?:[a-z]|\s))", note or ""))


def _strip_marker(label: str, markers: set[str]) -> str:
    lab = " ".join(str(label or "").split())
    if lab and lab[-1] in markers and len(lab) > 1 and not lab[-2].islower():
        return lab[:-1].rstrip()
    for m in markers:                                    # 'T allelea' → 'T allele'
        if lab.endswith(f"allele{m}"):
            return lab[:-1]
    return lab


def _equation_target(label: str) -> str:
    """'BaselineSUA(mg/dl)=θ…' → 'Baseline SUA'; 'V/Fm(L)=θ…' → 'V/Fm'."""
    head = re.split(r"[(=]", str(label or ""), maxsplit=1)[0].strip()
    return _CAMEL_RE.sub(" ", head) if " " not in head else head


def _genetic_model(blob: str) -> str | None:
    m = re.search(r"\b(additive|dominant|recessive)\b", blob or "", re.IGNORECASE)
    return m.group(1).lower() if m else None


def _snp_alleles(text: str, rs: str | None) -> tuple[str, str] | None:
    """(reference, variant) nucleotide of a SNP as the paper writes it: 'rs505802C>T'."""
    if not rs:
        return None
    m = re.search(re.escape(rs) + r"\s*([ACGT])\s*>\s*([ACGT])", text or "")
    return (m.group(1), m.group(2)) if m else None


def _value_column(header: list[str]) -> int:
    for want in ("final", "estimate", "value", "mean"):
        for i, h in enumerate(header):
            if i and want in str(h).lower():
                return i
    return 1


def covariate_effects(rows: list[list[str]], note: str, text: str, tid: str) -> list[dict]:
    """Genotype/phenotype covariate effects a model table states, one dict per (target,
    gene): {target_label, gene, variant, theta: {category: θ}, reference, genetic_model,
    theta_per_allele, source}. θ is what the table prints, on the paper's own scale."""
    if not rows:
        return []
    markers = _footnote_markers(note)
    vcol = _value_column(rows[0])
    out: dict[tuple, dict] = {}
    section, eq_target, eq_raw = None, None, ""
    for ri, row in enumerate(rows[1:], 1):
        cells = [" ".join(str(c or "").split()) for c in row]
        if not any(cells):
            continue
        label = _strip_marker(cells[0], markers)
        if len(set(cells)) == 1:                         # a spanning section row
            m = _SECTION_ON_RE.search(label)
            section = m.group(1).replace(" ", "") if m else None
            eq_target = None
            continue
        if label and "=" in label:
            eq_target, eq_raw = _equation_target(label), label
        elif label:
            eq_target = None
        # form 1: θname(category) = value, in any cell of the row
        for ci, c in enumerate(cells[1:], 1):
            m = _THETA_CELL_RE.match(c.replace("−", "-"))
            if not m or not eq_target:
                continue
            cat = _clean_geno(m.group(2))
            if not _GENOTYPE_RE.match(cat):
                continue                                 # θgender(male): not a genotype
            e = out.setdefault((eq_target, None), {
                "target_label": eq_target, "gene": None, "variant": None, "theta": {},
                "form": "fractional" if re.search(r"\(\s*1\s*\+\s*θ", eq_raw) else None,
                "source": f"{tid}:row{ri}"})
            e["theta"][cat] = float(m.group(3))
        # form 2: per-allele coefficient
        m = _ALLELE_ROW_RE.match(label)
        if m and (m.group("target") or section):
            v = _signed(cells[vcol] if vcol < len(cells) else "")
            target = _strip_marker(m.group("target") or section, markers)
            alleles = _snp_alleles(text, m.group("rs")) or (
                (m.group("ref"), m.group("allele")) if m.group("ref") else None)
            if v is not None and alleles and alleles[1] == m.group("allele"):
                ref, alt = alleles
                gm = _genetic_model(f"{note} {label}") or "additive"
                het, hom = {"additive": (v, 2 * v), "dominant": (v, v),
                            "recessive": (0.0, v)}[gm]
                out[(target, m.group("gene"))] = {
                    "target_label": target, "gene": m.group("gene"), "variant": m.group("rs"),
                    "theta": {ref + ref: 0.0, ref + alt: round(het, 10), alt + alt: round(hom, 10)},
                    "reference": ref + ref, "genetic_model": gm, "theta_per_allele": v,
                    "genetic_model_stated": _genetic_model(f"{note} {label}") is not None,
                    "form": "fractional" if re.search(r"1\s*\+", note or "") else None,
                    "source": f"{tid}:row{ri}"}
            continue
        # form 3: target~category
        m = _CAT_ROW_RE.match(label)
        if m and _GENOTYPE_RE.match(_clean_geno(m.group("cat"))):
            v = _signed(cells[vcol] if vcol < len(cells) else "")
            if v is not None:
                tgt = m.group("target").strip()
                e = out.setdefault((tgt, None), {"target_label": tgt, "gene": None, "variant": None,
                                                 "theta": {}, "form": None,
                                                 "source": f"{tid}:row{ri}"})
                e["theta"][_clean_geno(m.group("cat"))] = v
    for e in out.values():
        if e.get("reference") is None:
            zero = [k for k, t in e["theta"].items() if abs(t) < 1e-12]
            e["reference"] = zero[0] if len(zero) == 1 else None
        if e.get("reference") is None and set(e["theta"]) <= _METABOLIZER_CATS:
            # 'fm1~IM', 'fm1~PM' printed, the normal-function phenotype is the unprinted
            # reference: EM in a paper that says extensive metabolisers, else NM
            ref = "EM" if re.search(r"\bEMs?\b|extensive metaboli", text or "") else "NM"
            e["theta"] = {ref: 0.0, **e["theta"]}
            e["reference"] = ref
    return [e for e in out.values() if e["theta"]]


def _text_reference(text: str, categories) -> str | None:
    """The reference category the paper names: 'homozygous reference (CC)', 'compared with
    reference … (CC)', 'CC (reference)'. None unless exactly one listed category is named."""
    cats = {str(c) for c in categories}
    found = set()
    for m in re.finditer(r"\breference\b[^().;]{0,60}\(\s*([A-Za-z*0-9/]{1,8})\s*\)", text or ""):
        found.add(m.group(1))
    for m in re.finditer(r"\b([A-Za-z*0-9/]{2,8})\s*\(\s*reference\s*\)", text or "", re.IGNORECASE):
        found.add(m.group(1))
    hit = found & cats
    return next(iter(hit)) if len(hit) == 1 else None


def _paper_text(drug_dir: Path, stem: str) -> str:
    f = drug_dir / "extracted" / f"{stem}_extracted.txt"
    try:
        return f.read_text(encoding="utf-8", errors="replace")
    except OSError:
        return ""


def _table_grid(root, tid: str) -> tuple[list[list[str]], str]:
    """(rows of cell text, note) of one TEI table."""
    for fig in root.findall(".//tei:figure", v2._TEI_NS):
        if fig.get("type") != "table" or (fig.get(v2._XMLID) or "") != tid:
            continue
        note = fig.find("tei:note", v2._TEI_NS)
        table = fig.find("tei:table", v2._TEI_NS)
        rows = [[v2._cell_text(c) for c in r.findall("tei:cell", v2._TEI_NS)]
                for r in (table.findall("tei:row", v2._TEI_NS) if table is not None else [])]
        return rows, v2._cell_text(note) if note is not None else ""
    return [], ""


def _paper_params(drug_dir: Path, stem: str) -> dict[str, tuple[str, str]]:
    """{normalised label: (Q-code, 'pk'|'pd')} of the same paper's popPK and PD records — the
    target a covariate row names is the parameter the paper's own model carries."""
    out: dict[str, tuple[str, str]] = {}
    for fname, dom in (("_interpretv2.yaml", "pk"), ("_interpretpd.yaml", "pd")):
        try:
            recs = yaml.safe_load((drug_dir / "papers" / fname).read_text(encoding="utf-8")) or {}
        except (OSError, yaml.YAMLError):
            continue
        for k, r in recs.items():
            if str(k).split("::")[0] != stem or not isinstance(r, dict):
                continue
            for p in r.get("parameters") or []:
                pid = p.get("parameter_id")
                if not pid or pid in ("Q900", NIL_ID):
                    continue
                for lab in (p.get("label_verbatim"), p.get("symbol"), p.get("parameter_name")):
                    n = _label_key(lab)
                    if n:
                        out.setdefault(n, (pid, dom))
    return out


def _label_key(label) -> str:
    """'CL/fm (L/h)' → 'cl/fm'; 'CL/f m' → 'cl/fm'; 'Baseline SUA' → 'baselinesua'."""
    s = re.split(r"\s[(\[]|\(", str(label or ""), maxsplit=1)[0]
    return re.sub(r"[\s_]+", "", s).lower()


# ── PGx reference (phenotype vocab + gene maps + safety alleles) ────────────────
_PGX_REF: dict | None = None


def _load_pgx_reference() -> dict:
    global _PGX_REF
    if _PGX_REF is not None:
        return _PGX_REF
    ref = {"phenotypes": [], "genes": {}, "safety_alleles": []}
    if PGX_REFERENCE.is_file():
        try:
            ref = yaml.safe_load(PGX_REFERENCE.read_text(encoding="utf-8")) or ref
        except yaml.YAMLError:
            pass
    # phenotype synonym index
    pheno_by_syn: dict[str, str] = {}
    for p in ref.get("phenotypes", []):
        pheno_by_syn.setdefault(_norm(p.get("id")), p.get("id"))
        pheno_by_syn.setdefault(_norm(p.get("name")), p.get("id"))
        for s in (p.get("synonyms") or []):
            pheno_by_syn.setdefault(_norm(s), p.get("id"))
    ref["_pheno_by_syn"] = pheno_by_syn
    _PGX_REF = ref
    return ref


def normalize_phenotype(label: str) -> str | None:
    """Map a phenotype/diplotype label to a controlled phenotype id (UM/RM/NM/IM/PM/NS/SS),
    else None. Diplotype strings (*1/*2) are NOT phenotypes — resolve those per gene."""
    return _load_pgx_reference()["_pheno_by_syn"].get(_norm(label))


def _safety_lookup(gene: str, allele: str, drug: str) -> dict | None:
    """Reference-backed safety-allele row for (gene, drug) — gene alone is not enough (item
    #17): MT-RNR1 is a real safety allele only for aminoglycosides, not for an unrelated drug
    swept in from a multi-drug review. gene AND drug must both match; allele is a soft
    tiebreak only (free-text LLM screens rarely normalize allele strings consistently), never
    a hard requirement — and NEVER falls back to a different drug's row."""
    ref = _load_pgx_reference()
    g, a, d = _norm(gene), _norm(allele), _norm(drug)
    same_gene_drug = [row for row in ref.get("safety_alleles", [])
                      if _norm(row.get("gene")) == g and _norm(row.get("drug")) == d]
    if not same_gene_drug:
        return None
    for row in same_gene_drug:
        if _norm(row.get("allele")) in (a, _norm("*" + str(allele).lstrip("*"))):
            return row
    return same_gene_drug[0]


# ── driver-parameter existence (θ must attach to a real parameter) ─────────────
def _existing_param_ids(drug: str) -> tuple[set[str], set[str]]:
    """Q-codes present in the drug's PK (_interpretv2) and PD (_interpretpd) records."""
    pdir = papers_dir(drug)
    pk = _load_cache(pdir, PK_INTERPRET_FILE)
    pdd = _load_cache(pdir, PD_INTERPRET_FILE)
    pk_ids = {p.get("parameter_id") for m in pk.values() if isinstance(m, dict)
              for p in (m.get("parameters") or []) if p.get("parameter_id")}
    pd_ids = {p.get("parameter_id") for m in pdd.values() if isinstance(m, dict)
              for p in (m.get("parameters") or []) if p.get("parameter_id")}
    return pk_ids, pd_ids


# ── 0. retrieve ────────────────────────────────────────────────────────────────
# The PGx paper set is fetch_pubmed's native 'pharmacogenomics' query (built there from the
# drug aliases AND genotype/phenotype/gene vocabulary), requested via pgx=True.
def retrieve_pgx(drug: str, *, ncbi_key: str | None = None, max_results: int = DEFAULT_MAX_RESULTS) -> None:
    """Reuse the PK/PD corpus (heavy overlap); record a pharmacogenomics query and copy the
    bundled diplotype→phenotype reference into sources/ (read-only citation)."""
    pdir = papers_dir(drug)
    rec = _load_cache(pdir, "pubmed_results.yaml")
    have = any((q.get("type") == "pharmacogenomics") for q in (rec.get("queries") or []))
    # publish the CPIC/PharmVar reference pointer into sources/ (idempotent)
    try:
        drug_dir = paths.find_drug_dir(slugify(drug))
        sdir = drug_dir / "sources"
        sdir.mkdir(parents=True, exist_ok=True)
        if PGX_REFERENCE.is_file():
            (sdir / "cpic.yaml").write_text(
                yaml.safe_dump({"note": "diplotype→phenotype + safety-allele reference (bundled "
                                        "CPIC/PharmVar subset); read-only, per-gene, reused "
                                        "across drugs", "reference_file": str(PGX_REFERENCE)},
                               allow_unicode=True, sort_keys=False), encoding="utf-8")
    except Exception:
        pass
    # ClinPGx/PharmGKB guideline-cited primary papers → pubmed_results.yaml (curated PGx
    # evidence, mostly disjoint from the query hits). Idempotent; no extra API cost.
    try:
        from pharmacolib.literature.clinpgx_citations import inject_clinpgx_citations
        inject_clinpgx_citations(drug)
    except Exception as e:
        _log(f"[scholarpgx retrieve] {drug}: clinpgx citations skipped ({type(e).__name__}: {e})")
    if os.environ.get("PK_CACHED_PAPERS_ONLY", "").strip() in ("1", "true", "yes"):
        _log(f"[scholarpgx retrieve] {drug}: PK_CACHED_PAPERS_ONLY — no PubMed fetch, no download")
        return
    try:
        # fetch_pubmed's NATIVE pharmacogenomics query (pgx=True) is the PGx corpus. No force
        # (do not clobber the PK/PD query results); download picks up all query types (incl.
        # the clinpgx_citations just injected).
        from pharmacolib.literature.download import download
        if not have:
            from pharmacolib.literature.fetch_pubmed import fetch_pubmed
            fetch_pubmed(drug=drug, ncbi_key=ncbi_key, max_results=max_results, pgx=True)
        download(drug=drug)
    except Exception as e:
        _log(f"[scholarpgx retrieve] {drug}: PGx fetch skipped ({type(e).__name__}: {e})")


# ── 1. score_pgx_relevance (adds quantitative flag) ────────────────────────────
_REL_SYSTEM = ("You score whether a paper reports a PHARMACOGENOMIC effect on a PK or PD "
               "parameter. Output ONLY flat YAML with keys relevance, extractability, "
               "quantitative, verdict, reason.")
_REL_SYSTEM = prompt("pgx", "relevance_system", _REL_SYSTEM)
_REL_PROMPT = ("Does this paper report how a gene variant/genotype/phenotype changes a "
               "pharmacokinetic or pharmacodynamic parameter of {drug}?\n\nTEXT:\n{sections}\n\n"
               "relevance:      # 0-10, pharmacogenomic effect on a PK/PD parameter for the drug\n"
               "extractability: # 0-10, are the effects reachable (tables/text) here\n"
               "quantitative:   # yes/no - is there a FITTED effect size (theta), not just an "
               "association (e.g. 'PM had higher AUC')\n"
               "verdict:        # relevant | not_relevant\n"
               "reason:         # one line\nOutput ONLY the YAML.")
_REL_PROMPT = prompt("pgx", "relevance_prompt", _REL_PROMPT)


def _safety_relevance_rescue(drug: str, sections: str, meta_title: str = "") -> bool:
    """Deterministic pre-LLM relevance rescue (item #7). A paper mentioning this drug's
    reference safety-allele gene plus an adverse-outcome term is PGx-relevant regardless of
    what the LLM would score — these are exactly the papers a pure 'fitted PK/PD parameter
    effect' relevance prompt drops (HLA/MT-RNR1 hypersensitivity papers report no theta), which
    then lost the safety flag entirely (e.g. allopurinol HLA-B*58:01, amikacin MT-RNR1)."""
    ref = _load_pgx_reference()
    rows = [r for r in ref.get("safety_alleles", []) if _norm(r.get("drug")) == _norm(drug)]
    if not rows:
        return False
    blob = _norm(f"{meta_title} {sections}").replace("-", "").replace(" ", "")
    for row in rows:
        gene = _norm(row.get("gene", "")).replace("-", "").replace(" ", "")
        if not gene or gene not in blob:
            continue
        allele = _norm(row.get("allele", ""))
        if allele and allele.replace("-", "").replace(" ", "") in blob:
            return True
        if _TOX_OUTCOME_RE.search(f"{meta_title} {sections}"):
            return True
    return False


def score_pgx_relevance(drug: str, *, backend=DEFAULT_BACKEND, model=None,
                        ollama_url=ollama_host(),
                        grobid_url=GROBID_DEFAULT_URL, pdf_backend="grobid",
                        threshold: int = 5, force: bool = False,
                        only_stems: set[str] | None = None, **_k) -> set[str]:
    drug_dir = paths.find_drug_dir(slugify(drug))
    pdir = papers_dir(drug)
    results = _load_cache(pdir, RELEVANCE_FILE)
    backend_obj = None
    # include_metadata_only + the abstract fallback: see scholarv2.screen_relevance — a paper
    # with no full text still has a title+abstract worth judging, and without this the
    # majority of a drug's papers were never scored at all.
    for paper in group_papers(pdir, include_metadata_only=True):
        if only_stems is not None and paper.stem not in only_stems:
            continue
        if paper.stem in results and not force:
            if not scored_before_pdf(results[paper.stem], paper):
                continue
            _log(f"[scholarpgx relevance] {paper.stem}: scored before its PDF was on disk "
                 "— re-scoring from the PDF")
        if paper.is_metadata:
            sections, abstract_only = metadata_abstract(pdir, paper.stem), True
        else:
            sections = v2._grobid_sections(drug_dir, paper, pdf_backend, grobid_url)
            abstract_only = False
            if not sections:                       # a PDF that yielded no usable text
                sections = metadata_abstract(pdir, paper.stem)
                abstract_only = bool(sections)
        if not sections:
            results[paper.stem] = {"relevance": 0, "extractability": 0, "quantitative": "no",
                                   "verdict": "not_relevant",
                                   "reason": "no full text and no abstract",
                                   "scored_at": _now()}
            _persist(pdir, RELEVANCE_FILE, results)
            continue
        title = ""
        mp = pdir / f"{paper.stem}_metadata.yaml"
        if mp.is_file():
            try:
                title = (yaml.safe_load(mp.read_text(encoding="utf-8")) or {}).get("title", "")
            except yaml.YAMLError:
                title = ""
        if _safety_relevance_rescue(drug, sections, title):
            results[paper.stem] = {
                "relevance": max(threshold, 5), "extractability": 5, "quantitative": "no",
                "verdict": "relevant", "safety_candidate": "yes",
                "reason": "deterministic safety-allele rescue (reference-backed, bypassed LLM)",
                "scored_at": _now()}
            _persist(pdir, RELEVANCE_FILE, results)
            continue
        if backend_obj is None:
            backend_obj = make_backend(backend, model or DEFAULT_MODELS[backend], ollama_url)
        try:
            parsed = _flat_yaml(backend_obj.complete(
                _REL_SYSTEM, _REL_PROMPT.format(drug=drug, sections=sections)))
        except Exception as e:
            _log(f"[scholarpgx relevance] WARNING {paper.stem}: {e}")
            continue
        results[paper.stem] = {
            "relevance": _int(parsed.get("relevance")),
            "extractability": _int(parsed.get("extractability")),
            "quantitative": _yn(parsed.get("quantitative")),
            "verdict": (parsed.get("verdict") or "").strip().lower() or "not_relevant",
            "reason": (parsed.get("reason") or "").strip(), "scored_at": _now(),
            # judged from the abstract alone, not full text
            **({"text_source": v2.ABSTRACT_ONLY} if abstract_only else {})}
        _persist(pdir, RELEVANCE_FILE, results)
    scoped = _scope_cache(results, only_stems)
    keep = {s for s, r in scoped.items()
            if isinstance(r, dict) and _int(r.get("relevance")) >= threshold}
    _log(f"[scholarpgx relevance] {drug}: {len(keep)}/{len(scoped)} PGx-relevant")
    return keep


# ── 2. screen_pgx ──────────────────────────────────────────────────────────────
_SCREEN_PGX_PROMPT = """\
You are screening a paper for PHARMACOGENOMIC effects — how a gene variant changes a PK or
PD parameter. A genotype effect may act on FORMATION (prodrug activation) rather than
elimination. HLA-type alleles (HLA-A/B/C) are SAFETY predictors (hypersensitivity), NOT
parameter modifiers — tag those mechanism=safety_allele.

TEXT (title, abstract, methods, captions):
{sections}

Write flat YAML with EXACTLY these keys, one per line, no nesting, no commentary.
Unknown → write: unknown

is_pgx:          # yes/no - does the paper report a pharmacogenomic effect on a PK/PD parameter?

# One gene effect per line under 'genes', as:
#   - gene | variants | mechanism | affected_process | target_parameter_hint
# where mechanism = metabolism | transport | target | formation | safety_allele | unknown
#       affected_process = elimination | formation | absorption | response_sensitivity | safety
#       target_parameter_hint = the PK/PD parameter the effect modifies (CL/F, EC50, Kfm, ...)
genes:
  -

effect_basis:    # phenotype | diplotype | allele_carrier | activity_score
guideline_ref:   # CPIC | DPWG | PharmGKB | none

RULES:
- mechanism says HOW the gene acts; target_parameter_hint says WHAT it changes. They are
  independent: a transporter or enzyme can change a PD parameter (a urate transporter
  changing baseline serum urate), not only a PK one. target = the drug's own receptor or
  target protein. safety_allele → a safety predictor, NOT a parameter (e.g. HLA-B*57:01).
- When the paper fits the genotype INTO its PK/PD model (a covariate θ in the final-model
  table), target_parameter_hint is the parameter the model attaches it to, written as the
  paper writes it (CL/fm, IC50, Baseline SUA, fm1) — not a parameter merely compared
  between genotype groups.
- Do not assume the effect is on elimination — a prodrug's genotype effect is on formation.
- List EVERY gene effect on its own line. Use '|' to separate fields. Output ONLY the YAML."""
_SCREEN_PGX_PROMPT = prompt("pgx", "screen_prompt", _SCREEN_PGX_PROMPT)

_SCREEN_PGX_SYSTEM = ("You are a meticulous pharmacogenomics screening assistant. The paper "
                      "may be in a language other than English (German, French, Japanese, "
                      "etc.) — read it in that language; do not treat non-English text as "
                      "unreadable or irrelevant. Output ONLY flat YAML — no prose, no code "
                      "fences.")
_SCREEN_PGX_SYSTEM = prompt("pgx", "screen_system", _SCREEN_PGX_SYSTEM)


# Protein and legacy names papers use for pharmacogenes, by HGNC symbol. A screen gene the
# paper never names, under its symbol or one of these, is not the paper's gene (allopurinol
# Vora_2021: the screen said ABCB1 for a paper naming BCRP 64 times and ABCB1 never).
GENE_ALIASES = {
    "ABCB1": ("MDR1", "P-gp", "P-glycoprotein", "Pgp"), "ABCG2": ("BCRP",),
    "ABCC2": ("MRP2",), "SLCO1B1": ("OATP1B1",), "SLCO1B3": ("OATP1B3",),
    "SLCO2B1": ("OATP2B1",), "SLC22A1": ("OCT1",), "SLC22A2": ("OCT2",),
    "SLC22A6": ("OAT1",), "SLC22A8": ("OAT3",), "SLC22A12": ("URAT1",),
    "SLC2A9": ("GLUT9",), "SLC47A1": ("MATE1",), "SLC47A2": ("MATE2-K", "MATE2"),
}
_ALIAS_TO_GENE = {a.upper(): g for g, al in GENE_ALIASES.items() for a in al}
_GENE_TOKEN_RE = re.compile(r"(?<![\w-])[A-Za-z][A-Za-z0-9-]*[A-Za-z0-9](?![\w-])")


def _genes_in_text(text: str) -> set[str]:
    """HGNC symbols of the pharmacogenes a text names, by symbol or by alias."""
    out = set()
    for tok in _GENE_TOKEN_RE.findall(text or ""):
        u = tok.upper()
        if u in _ALIAS_TO_GENE:
            out.add(_ALIAS_TO_GENE[u])
        elif tok == u and (_PHARMACOGENE_RE.fullmatch(tok) or u in GENE_ALIASES):
            out.add(u)
    return out


def _ground_genes(genes: list[dict], text: str) -> list[dict]:
    """Keep the screen's genes the paper names. One it does not name becomes the one
    pharmacogene the paper names that the screen left out, if there is exactly one (stamped
    `gene_from_screen`); otherwise it is dropped. A gene outside the alias table and the
    pharmacogene pattern (HLA alleles, receptors) is left as the screen gave it."""
    named = _genes_in_text(text)
    have = {str(g.get("gene") or "").upper() for g in genes}
    spare = sorted(named - have)
    out = []
    for g in genes:
        sym = str(g.get("gene") or "").strip()
        u = _ALIAS_TO_GENE.get(sym.upper(), sym.upper())
        known = u in GENE_ALIASES or _PHARMACOGENE_RE.fullmatch(u)
        if not known or u in named:
            out.append(g)
        elif len(spare) == 1:
            _log(f"[scholarpgx screen] gene {sym} not in the paper; the paper names {spare[0]}")
            out.append({**g, "gene": spare[0], "gene_from_screen": sym})
            spare = []
        else:
            _log(f"[scholarpgx screen] gene {sym} not in the paper; dropped")
    return out


def _merge_duplicate_genes(genes: list[dict]) -> list[dict]:
    """Merge multiple screen entries for the SAME gene (item #12) — the LLM screen often
    emits one line PER variant-group for a gene (amiodarone/Yang_2019: CYP3A4 ×3, one per
    '*17,*24' / '*2,*11,...' / '*3,*9,...' cluster), which otherwise spawns one duplicate
    interpret pass per line for an identical gene×parameter key. Union variants (comma-
    joined, de-duplicated), keep the first non-"unknown"/non-empty mechanism/
    affected_process/target_parameter_hint seen across the group."""
    by_gene: dict[str, dict] = {}
    order: list[str] = []
    for g in genes:
        key = _norm(g.get("gene", ""))
        if not key:
            continue
        if key not in by_gene:
            by_gene[key] = dict(g)
            order.append(key)
            continue
        merged = by_gene[key]
        variants = [v.strip() for v in
                   f"{merged.get('variants','')},{g.get('variants','')}".split(",") if v.strip()]
        merged["variants"] = ", ".join(dict.fromkeys(variants))     # de-dup, keep order
        if merged.get("mechanism", "unknown") == "unknown" and g.get("mechanism", "unknown") != "unknown":
            merged["mechanism"] = g["mechanism"]
        if not merged.get("affected_process") and g.get("affected_process"):
            merged["affected_process"] = g["affected_process"]
        if not merged.get("target_parameter_hint") and g.get("target_parameter_hint"):
            merged["target_parameter_hint"] = g["target_parameter_hint"]
    return [by_gene[k] for k in order]


def _parse_pgx_screen(text: str) -> dict:
    d = _flat_yaml(text)
    genes = []
    for line in (d.get("genes") or []):
        if not line or str(line).strip().lower() in ("none", "unknown"):
            continue
        f = _parse_pipe(line)
        mech = _norm(f[2]) if len(f) > 2 else "unknown"
        mech = mech if mech in _MECHANISMS else "unknown"
        genes.append({
            "gene": (f[0] if len(f) > 0 else "").strip(),
            "variants": (f[1] if len(f) > 1 else "").strip(),
            "mechanism": mech,
            "affected_process": (f[3] if len(f) > 3 else "").strip(),
            "target_parameter_hint": (f[4] if len(f) > 4 else "").strip(),
        })
    genes = _merge_duplicate_genes(genes)
    return v2._guard_screen({
        "is_pgx": _yn(d.get("is_pgx")),
        "genes": genes,
        "effect_basis": (str(d.get("effect_basis") or "unknown").strip().lower()),
        "guideline_ref": (str(d.get("guideline_ref") or "none").strip()),
    })


def screen_pgx(drug: str, *, backend=DEFAULT_BACKEND, model=None,
               ollama_url=ollama_host(),
               grobid_url=GROBID_DEFAULT_URL, pdf_backend="grobid", force=False,
               only_stems: set[str] | None = None, cache_suffix: str = "", **_k) -> set[str]:
    drug_dir = paths.find_drug_dir(slugify(drug))
    pdir = papers_dir(drug)
    fname = _sfx(SCREEN_FILE, cache_suffix)
    results = _load_cache(pdir, fname)
    backend_obj = None
    for paper in group_papers(pdir):
        if only_stems is not None and paper.stem not in only_stems:
            continue
        if paper.stem in results and not force:
            continue
        sections = v2._grobid_sections(drug_dir, paper, pdf_backend, grobid_url)
        if not sections:
            results[paper.stem] = {"is_pgx": "unknown", "reason": "no full text",
                                   "screened_at": _now()}
            _persist(pdir, fname, results)
            continue
        if backend_obj is None:
            backend_obj = make_backend(backend, model or DEFAULT_MODELS[backend], ollama_url)
        user = _SCREEN_PGX_PROMPT.format(sections=sections)
        try:
            resp = _schema.ask(backend_obj, _SCREEN_PGX_SYSTEM, user, _schema.PGxScreen,
                               label=f"pgx/{paper.stem}", log=_log)
            parsed = _parse_pgx_screen(resp if resp is not None
                                       else backend_obj.complete(_SCREEN_PGX_SYSTEM, user))
        except Exception as e:
            _log(f"[scholarpgx screen] WARNING {paper.stem}: {e}")
            continue
        parsed["genes"] = _ground_genes(parsed.get("genes") or [], sections)
        parsed["screened_at"] = _now()
        results[paper.stem] = parsed
        _persist(pdir, fname, results)
        _log(f"[scholarpgx screen] {paper.stem}: is_pgx={parsed.get('is_pgx')} "
             f"genes={[g['gene'] for g in parsed.get('genes') or []]}")
    scoped = _scope_cache(results, only_stems)
    keep = {s for s, r in scoped.items()
            if isinstance(r, dict) and r.get("is_pgx") == "yes" and (r.get("genes") or [])}
    _log(f"[scholarpgx screen] {drug}: {len(keep)}/{len(scoped)} paper(s) with a PGx effect")
    return keep


# ── 3. locate_pgx ────────────────────────────────────────────────────────────
# A fitted covariate/effect table (θ per phenotype, %RSE) vs a descriptive comparison
# (mean AUC by genotype). Only the former is a parameter source.
_EFFECT_TABLE_KW = ("effect", "covariate", "theta", "θ", "estimate", "%rse", "%cv",
                    "genotype effect", "phenotype effect", "fold change", "ratio")
_ASSOC_TABLE_KW = ("mean auc", "mean cmax", "comparison", "by genotype", "difference between",
                   "demographic")
_GP_MAP_RE = re.compile(r"poor metaboli|intermediate metaboli|extensive metaboli|normal metaboli|"
                        r"ultrarapid|activity score|diplotype|\bCPIC\b|phenotype was", re.IGNORECASE)
# A PGx effect table must carry the DRUG's PK metrics stratified by genotype — NOT an
# endogenous CYP-activity marker table (4β-hydroxycholesterol / cholesterol / vitamin-D), which
# reports the phenotype probe, not the drug's exposure. Score on these signals, don't keyword-match.
_DRUG_PK_METRIC_RE = re.compile(
    r"\bauc\w*|\bc ?max\b|\bc ?min\b|\bc ?trough\b|clearance|\bcl/?f?\b|half-?life|\bt ?1/2\b|"
    r"\bt ?max\b|volume of distribution|\bv[dcz]?/?f?\b|plasma (?:exposure|concentration)|"
    r"\bexposure\b|\bcss\b|bioavailab", re.IGNORECASE)
_ENDOGENOUS_RE = re.compile(
    r"4 ?β|4-?beta|hydroxycholesterol|\bohc\b|cholesterol|vitamin ?d|25-?oh|25ohd|\bcortisol\b|"
    r"6 ?β-?hydroxy|endogenous|activity marker", re.IGNORECASE)
_GENO_STRAT_RE = re.compile(
    r"\*\d|expresser|non-?expresser|\b[ACGT]/[ACGT]\b|carrier|\bgenotype\b|\d{2,4}[ACGT]>[ACGT]",
    re.IGNORECASE)
# item #10 locate-miss: a $THETA/covariate-model PARAMETER table where a pharmacogene appears
# as a covariate ROW with a fractional/%/fold-change value — not a genotype-stratified column
# layout, but still a real drug-PK effect source.
_PHARMACOGENE_RE = re.compile(
    r"\bCYP\d[A-Z]\d+\b|\bUGT\d[A-Z]\d+\b|\bABC[BCG]\d+\b|\bSLCO?\d[A-Z]\d+\b|\bTPMT\b|"
    r"\bNUDT15\b|\bDPYD\b|\bVKORC1\b|\bNAT2\b|\bCOMT\b|\bG6PD\b|\bMT-?RNR1\b|\bHLA-[A-Z]\d*\b",
    re.IGNORECASE)
_COVARIATE_ROW_RE = re.compile(
    r"fold[- ]?change|×\s?\d|x\s?\d\.\d|\d+(?:\.\d+)?[- ]?fold|\bratio\b|[-+]?\d{1,3}\s?%",
    re.IGNORECASE)
# item #16.2: table TYPES that are never a genotype-vs-PK effect source, even when they
# happen to mention "AUC" (ROC-curve area, not exposure AUC) or other PK words in passing.
_ROC_RE = re.compile(r"\bsensitivit\w*|\bspecificit\w*|\broc\b|receiver operating|\bcut-?off\b|"
                     r"\bauroc\b", re.IGNORECASE)
_DEMOGRAPHIC_RE = re.compile(r"\bage\b.{0,15}\byears?\b|\bn\s*\(%\)|baseline characteristic|"
                             r"\bdemographic|\bmale\b.{0,20}\bfemale\b|study population",
                             re.IGNORECASE)


def _score_effect_table(t: dict) -> tuple[int, int, int, int]:
    """(score, pk_metric_hits, endogenous_hits, covariate_style) for a genotype table as the
    DRUG-PK effect source. Rewards drug PK metrics + a genotype stratification OR a
    covariate-style pharmacogene row (#10); penalises endogenous-marker tables and non-effect
    table TYPES — ROC/diagnostic-performance and study-characteristics/demographics (#16.2)."""
    blob = _norm(f"{t.get('caption','')} {' '.join(t.get('header') or [])} "
                 f"{t.get('note','')} {t.get('cells','')}")
    pk = len(_DRUG_PK_METRIC_RE.findall(blob))
    endo = len(_ENDOGENOUS_RE.findall(blob))
    geno = 1 if _GENO_STRAT_RE.search(blob) else 0
    eff = 1 if any(k in blob for k in _EFFECT_TABLE_KW) else 0
    covariate_style = 1 if (_PHARMACOGENE_RE.search(blob) and _COVARIATE_ROW_RE.search(blob)) else 0
    roc = 1 if (_ROC_RE.search(blob) and not geno) else 0
    demographic = 1 if (not (geno or covariate_style)
                        and (any(k in blob for k in _ASSOC_TABLE_KW)
                             or _DEMOGRAPHIC_RE.search(blob))) else 0
    score = (2 * pk + 2 * geno + eff + 2 * covariate_style
             - 3 * endo - 4 * roc - 3 * demographic)
    return (score, pk, endo, covariate_style)


def _drug_name_set(drug_dir: Path, drug: str) -> set[str]:
    """Normalised names for THIS drug (+ synonyms/brands from manifest.yaml) — used to scope
    tables/records to the target drug (item #14) and reject cross-drug contamination from
    multi-drug review tables (e.g. a study-counts table listing Aripiprazole/Clozapine/
    Haloperidol rows). Mirrors literature.clinpgx_citations._drug_name_set."""
    names = {_norm(drug), _norm(slugify(drug).replace("_", " "))}
    mp = drug_dir / "manifest.yaml"
    if mp.is_file():
        try:
            m = yaml.safe_load(mp.read_text(encoding="utf-8")) or {}
        except yaml.YAMLError:
            m = {}
        names.add(_norm(m.get("generic_name")))
        for key in ("synonyms", "brands"):
            for v in (m.get(key) or []):
                names.add(_norm(v))
    return {n for n in names if n and len(n) > 2}


_OTHER_DRUG_HEADER_RE = re.compile(r"^[A-Z][a-z]{3,}$")


def _multi_drug_table(t: dict, own_names: set[str]) -> bool:
    """True when a table's header row looks like a multi-drug summary (≥2 Title-Case
    drug-like header tokens) and none of them is the target drug — the Milosavljevic-style
    per-drug study-counts table that contaminates locate/transcribe with another drug's rows
    (item #14). Doesn't reject single-drug papers whose captions never restate the drug name."""
    header = t.get("header") or []
    other = [h for h in header if _OTHER_DRUG_HEADER_RE.match(str(h).strip())
             and _norm(h) not in own_names]
    if len(other) < 2:
        return False
    return not any(_norm(h) in own_names for h in header)


def locate_pgx(drug: str, screened: set[str], *, backend=DEFAULT_BACKEND, model=None,
               ollama_url=ollama_host(),
               grobid_url=GROBID_DEFAULT_URL, force=False, cache_suffix: str = "", **_k) -> dict:
    drug_dir = paths.find_drug_dir(slugify(drug))
    pdir = papers_dir(drug)
    fname = _sfx(LOCATE_FILE, cache_suffix)
    results = _load_cache(pdir, fname)
    own_names = _drug_name_set(drug_dir, drug)

    for stem in sorted(screened):
        if stem in results and not force:
            continue
        root = v2._load_tei_root(drug_dir, stem)
        manifest = {
            "effect_table": {"table_id": None, "confidence": "low"},
            "evidence_only_tables": [],
            "genotype_phenotype_source": {"kind": "none", "id": None},
            "affected_parameter_source": {"kind": "none", "id": None},
            "ambiguous": False,
        }
        if root is None:
            manifest["ambiguous"] = True
            results[stem] = manifest
            _persist(pdir, fname, results)
            continue
        tables = v2._tables(root)
        body = v2._body_text(root) if hasattr(v2, "_body_text") else ""
        # Score every gene-related table as the DRUG-PK-by-genotype effect source; pick the
        # best-scoring one that actually carries a drug PK metric or a covariate-style effect
        # row. Endogenous-marker / ROC / demographic / multi-drug-meta tables score negative
        # or are rejected outright and become evidence_only, never the parameter source.
        best = None
        paper_text = _paper_text(drug_dir, stem)
        for t in tables:
            if _multi_drug_table(t, own_names):
                manifest["evidence_only_tables"].append(t["id"])   # item #14: wrong-drug table
                continue
            blob = _norm(f"{t.get('caption','')} {' '.join(t.get('header') or [])} "
                         f"{t.get('note','')} {t.get('cells','')}")
            # a fitted genotype θ in the model table (θgenotype(CA)=, 'rs… T allele',
            # 'fm1~IM'): the paper's own estimate, preferred over any table derived from
            # genotype strata — Vora_2021's descriptive NCA table scored 48 on PK words
            # against 10 for the final-model table that states the θ
            fitted = 1 if covariate_effects(*_table_grid(root, t["id"]), paper_text, t["id"]) else 0
            gene_hit = fitted or bool(re.search(
                r"cyp|vkorc1|slco1b1|ugt|tpmt|dpyd|nat2|abc[bcg]|slc\d|comt|genotype|phenotype|allele",
                blob))
            if not gene_hit:
                continue
            score, pk, endo, covariate_style = _score_effect_table(t)
            if ((pk > 0 or covariate_style or fitted) and (score > 0 or fitted)
                    and (best is None or (fitted, score) > best[0])):
                best = ((fitted, score), t["id"])
            elif pk == 0 or endo > pk:
                manifest["evidence_only_tables"].append(t["id"])   # descriptive / endogenous
        if best:
            manifest["effect_table"] = {"table_id": best[1],
                                        "confidence": "high" if best[0][0] or best[0][1] >= 6
                                        else "medium"}
        if manifest["effect_table"]["table_id"]:
            manifest["affected_parameter_source"] = {"kind": "same_table",
                                                     "id": manifest["effect_table"]["table_id"]}
        # genotype→phenotype definition (methods prose or a cited CPIC table)
        if body and _GP_MAP_RE.search(body):
            manifest["genotype_phenotype_source"] = {"kind": "text", "id": None}
        else:
            for t in tables:
                if _GP_MAP_RE.search(_norm(t.get("caption", "")) + " " + _norm(t.get("note", ""))):
                    manifest["genotype_phenotype_source"] = {"kind": "table", "id": t["id"]}
                    break
        results[stem] = manifest
        _persist(pdir, fname, results)
        _log(f"[scholarpgx locate] {stem}: effect_table={manifest['effect_table']['table_id']} "
             f"evidence_only={len(manifest['evidence_only_tables'])} "
             f"gp_map={manifest['genotype_phenotype_source']['kind']}")
    return {s: results[s] for s in screened if s in results}


# ── 4. transcribe_pgx ──────────────────────────────────────────────────────────
_REFERENCE_RE = re.compile(r"\bref(?:erence)?\b|\bbaseline\b|=\s*0\b|\(ref\)", re.IGNORECASE)
# item #10: letter-spaced watermark noise bleeding into a table cell from the PDF's own
# watermark text (e.g. "... M 3.54 ... a n u s c r i p t ..." = "manuscript" bleeding into the
# numbers) — strip before parsing so it doesn't contaminate labels/values.
_WATERMARK_RE = re.compile(r"(?:\b[A-Za-z]\s){3,}[A-Za-z]\b")


def _looks_like_other_drug(label: str, own_names: set[str]) -> bool:
    """A row/label that names a different drug — item #14 record-level defense-in-depth,
    complementing the table-level _multi_drug_table reject in locate_pgx (catches the case
    where a per-drug summary row slipped past table-level scoping, e.g. a lone 'Clozapine 25'
    row in an otherwise-mixed table)."""
    tok = str(label or "").split(" ", 1)[:1]
    if not tok:
        return False
    tok = tok[0].strip(" .:,")
    return bool(_OTHER_DRUG_HEADER_RE.match(tok)) and _norm(tok) not in own_names


def transcribe_pgx(drug: str, located: dict, *, backend=DEFAULT_BACKEND, model=None,
                   ollama_url=ollama_host(),
                   grobid_url=GROBID_DEFAULT_URL, force=False, cache_suffix: str = "", **_k) -> dict:
    """Verbatim per-phenotype θ rows from the effect table, each tagged with its phenotype
    label as printed, plus the reference phenotype (θ=0) captured explicitly (a sign error
    follows from mis-identifying it). fixed:true for fixed-not-estimated effects."""
    drug_dir = paths.find_drug_dir(slugify(drug))
    pdir = papers_dir(drug)
    fname = _sfx(TRANSCRIBE_FILE, cache_suffix)
    results = _load_cache(pdir, fname)
    own_names = _drug_name_set(drug_dir, drug)

    for stem, man in located.items():
        if stem in results and not force:
            continue
        root = v2._load_tei_root(drug_dir, stem)
        records: list = []
        notes: list = []
        table_evidence = []
        reference_phenotype = None
        tid = (man.get("effect_table") or {}).get("table_id")
        if root is not None and tid:
            # Genotype-stratified path FIRST: recovers per-genotype median values from a
            # transposed table (genotypes in the header, values as 'median (IQR)') that the
            # plain grid parser drops. Falls back to _rows_to_records when the table is not
            # genotype-stratified.
            recs, ns, decision = v2._read_table_records(
                root, tid, [], "structural", extracted_dir=drug_dir / "extracted", stem=stem)
            table_evidence.append(decision)
            notes += ns
            gs = _genotype_records(recs)
            if gs:
                gs = [r for r in gs if not _looks_like_other_drug(
                    r.get("label_verbatim", ""), own_names)]
                for r in gs:
                    r["phenotype_label"] = r.get("label_verbatim", "")
                records += gs
                notes.append(f"effect_table {tid}: genotype-stratified ({len(gs)} cell record(s))")
            elif recs:
                for r in recs:
                    if r.get("role_hint") == "table_statistic":
                        continue
                    lab = r.get("label_verbatim", "")
                    rowblob = _norm(lab)
                    # reference row: θ==0 or labelled reference/baseline
                    val = _num(r.get("value"))
                    if reference_phenotype is None and (
                            (val is not None and abs(val) < 1e-9) or _REFERENCE_RE.search(lab)):
                        reference_phenotype = lab
                        r["is_reference"] = True
                    r["phenotype_label"] = lab
                    r["fixed"] = bool(r.get("fixed") or pd._FIXED_RE.search(rowblob))
                # item #10: flag (don't silently persist as clean evidence) when the generic
                # fallback produced many rows but almost none bound to a real genotype/
                # phenotype token — the transcriber captured label+value but never bound which
                # genotype the value belongs to (the aripiprazole/amiodarone failure pattern).
                bound = sum(1 for r in recs
                           if _is_genotype_label(_clean_geno(r.get("phenotype_label", ""))))
                if recs and bound / len(recs) < 0.34:
                    notes.append(
                        f"effect_table {tid}: {len(recs)} record(s), only {bound} bound to a "
                        f"genotype/phenotype token — likely wrong table or unbound extraction; "
                        f"flagged for review, not treated as clean evidence")
                recs = [r for r in recs if not _looks_like_other_drug(
                    r.get("label_verbatim") or r.get("phenotype_label") or "", own_names)]
                records += recs                   # recs entries were mutated in place above
            else:
                notes.append(f"effect_table {tid}: GROBID grid degenerate")
        covariate = []
        if root is not None and tid:
            grid, tnote = _table_grid(root, tid)
            covariate = covariate_effects(grid, tnote, _paper_text(drug_dir, stem), tid)
            if covariate:
                notes.append(f"effect_table {tid}: {len(covariate)} covariate-model effect(s) "
                             f"({', '.join(e['target_label'] for e in covariate)})")
        from .table_semantics import PARSER_VERSION
        results[stem] = {"records": records, "extraction_notes": notes,
                         "covariate_effects": covariate,
                         "reference_phenotype": reference_phenotype,
                         "table_parser_version": PARSER_VERSION, "table_evidence": table_evidence}
        _persist(pdir, fname, results)
        _log(f"[scholarpgx transcribe] {stem}: {len(records)} record(s), "
             f"reference={reference_phenotype!r}")
    return {s: results[s] for s in located if s in results}


# ── 5. interpret_pgx (attach θ, resolve phenotype map, mechanism routing) ───────
def _gene_phenotypes(gene: str) -> set[str]:
    """Phenotype ids a gene can produce — used to assign each transcribed θ row to the right
    gene when one table mixes several genes (warfarin: CYP2C9 NM/IM/PM + VKORC1 NS/SS)."""
    ref = _load_pgx_reference()
    gdef = (ref.get("genes") or {}).get(gene) or (ref.get("genes") or {}).get(gene.upper()) or {}
    dp_values = set((gdef.get("diplotype_phenotype") or {}).values())
    if dp_values:
        return dp_values
    kind = gdef.get("kind")
    if kind == "target":
        return {"NS", "SS"}
    return {"UM", "RM", "NM", "IM", "PM"}       # default metabolizer axis


def _is_genotype_label(s: str) -> bool:
    return bool(_GENOTYPE_RE.match(str(s or "").strip()))


def resolve_phenotype_map(gene: str, diplotypes: list[str], paper_map: dict | None = None) -> dict:
    """Map the paper's diplotypes/genotype/phenotype labels to standardized categories.
      1. paper defines the map explicitly            → kind: paper_defined.
      2. metabolizer diplotype → phenotype via CPIC  → kind: standardized, cite the system.
      3. plain genotype/carrier labels (T/T, *1/*2, carrier) that the paper stratifies on
         directly → kind: genotype_defined (the genotype IS the category — legitimate for
         transporter/association genes with no CPIC metabolizer phenotype).
      4. else → kind: unresolved (flag)."""
    ref = _load_pgx_reference()
    gdef = (ref.get("genes") or {}).get(gene) or (ref.get("genes") or {}).get(gene.upper()) or {}
    system = gdef.get("system")
    mapping: dict[str, str] = {}
    unresolved = []
    genotype_only = []
    for d in diplotypes:
        dn = str(d).strip()
        if paper_map and dn in paper_map:
            mapping[dn] = paper_map[dn]
            continue
        ph = normalize_phenotype(dn)                        # already a phenotype label?
        if ph:
            mapping[dn] = ph
            continue
        dp = (gdef.get("diplotype_phenotype") or {})        # diplotype → phenotype via reference
        key = dn if dn in dp else dn.replace(" ", "")
        if key in dp:
            mapping[dn] = dp[key]
        elif _is_genotype_label(dn):                        # genotype/carrier axis: category IS the genotype
            mapping[dn] = dn
            genotype_only.append(dn)
        else:
            unresolved.append(dn)
    if unresolved:
        kind = "partial" if mapping else "unresolved"
    elif paper_map:
        kind = "paper_defined"
    elif genotype_only and len(genotype_only) == len(mapping):
        kind = "genotype_defined"                           # transporter/association genes
    elif mapping:
        kind = "standardized"
    else:
        kind = "unresolved"
    return {"kind": kind,
            "phenotype_system": (system if kind == "standardized"
                                 else "genotype" if kind == "genotype_defined"
                                 else (paper_map and "paper-specific") or system),
            "mapping": mapping, "unresolved": unresolved,
            "uses_activity_score": bool(gdef.get("uses_activity_score"))}


_EXPOSURE_LABEL_RE = re.compile(
    r"plasma (?:concentration|level|exposure)|\bexposure\b|\bAUC\w*\b|\bC ?max\b|\bC ?min\b|"
    r"\bC ?trough\b|\bconcentration\b|ng/ ?ml|µg/ ?ml|mg/ ?l|\bcss\b", re.IGNORECASE)

# SNP → adverse-OUTCOME association keywords (an outcome, NOT a PK/PD parameter).
_TOX_OUTCOME_RE = re.compile(
    r"hepatotox\w*|liver (?:injury|failure|toxicity)|drug-induced liver|\btoxicity\b|"
    r"adverse (?:drug )?(?:reaction|event)|\bADR\b|hypersensitiv\w*|Stevens-?Johnson|\bSJS\b|"
    r"\bTEN\b|toxic epidermal|nephrotox\w*|cardiotox\w*|myopath\w*|rhabdomyolys\w*|"
    r"susceptibilit\w*|\brisk of\b", re.IGNORECASE)


def _paper_outcome(pdir, stem: str, rel: dict) -> str | None:
    """The adverse OUTCOME a SNP-association paper reports (hepatotoxicity/ADR/…), from its
    title+abstract + the relevance reason. None when it is not an outcome-association paper."""
    txt = str((rel or {}).get("reason") or "")
    mp = pdir / f"{stem}_metadata.yaml"
    if mp.is_file():
        try:
            m = yaml.safe_load(mp.read_text(encoding="utf-8")) or {}
            txt += f" {m.get('title', '')} {m.get('abstract', '')}"
        except yaml.YAMLError:
            pass
    mt = _TOX_OUTCOME_RE.search(txt)
    return re.sub(r"\s+", " ", mt.group(0)).strip().lower() if mt else None


def _genotype_stratified_theta(records: list, make_backend_fn, drug: str = "") -> dict:
    """Extract a covariate θ from a genotype-stratified NCA/PK table whose rows are
    '{genotype} — {metric}' (e.g. 'T/T — AUC∞', 'T/C — AUC∞', 'C/C — AUC∞'). Groups values by
    metric and genotype, picks the reference genotype (largest n), and builds a fractional θ per
    genotype vs that reference. For an exposure metric (AUC/Cmax ∝ 1/CL) the θ is INVERTED so it
    is a clearance effect. Returns {} when the rows are not genotype-stratified.

    Result: {"target_id","exposure_inverted","metric_id","metric_label","reference","theta"} or {}."""
    by_metric: dict[str, dict] = {}                     # metric label → {genotype: value}
    info: dict[str, tuple] = {}                         # metric label → (pid, is_exposure, is_parent)
    n_by_geno: dict[str, float] = {}
    dnorm = _norm(drug)
    for r in records:
        geno, metric = _split_geno_metric(r.get("label_verbatim") or r.get("phenotype_label") or "")
        if not geno:
            continue
        val = _num(r.get("value"))
        if val is None:
            continue
        if _norm(metric) in ("n", "subjects", "number"):
            n_by_geno[geno] = val
            continue
        by_metric.setdefault(metric, {})[geno] = val
        if metric not in info:
            # deterministic link only (exact/fuzzy) — the exposure-by-label fallback covers a
            # NIL drug-concentration metric, so no per-metric LLM call is needed.
            pid = v2.link_parameter(metric, "pgx", r.get("unit_verbatim", ""), None)["parameter_id"]
            mnorm = _norm(metric)
            is_exp = pid in _EXPOSURE_IDS or bool(_EXPOSURE_LABEL_RE.search(metric))
            # the PARENT drug's exposure (mentions the drug, not a metabolite code DM-xxx/M1)
            is_parent = bool(dnorm and dnorm in mnorm) and not re.search(
                r"\bdm-?\d|\bm[0-9]\b|metabolit|glucuronid|\bratio\b", mnorm)
            info[metric] = (pid, is_exp, is_parent)
    if not by_metric:
        return {}
    # Rank: a direct clearance metric first; then the PARENT drug's exposure (∝1/CL); then any
    # exposure; then a volume metric. A metabolite's exposure and a NIL non-PK metric are last.
    def _rank(ml):
        pid, is_exp, is_parent = info[ml]
        if _PARAM_FAMILY.get(pid) == "CL":
            return 0
        if is_exp and is_parent:
            return 1
        if is_exp:
            return 2
        if _PARAM_FAMILY.get(pid) == "V":
            return 3
        return 9
    # a contrast needs two strata: a metric with one parsed genotype (brexpiprazole Elmokadem
    # CL/F, whose EM cell '1473. 1' does not parse) must not outrank one that has them
    contrasts = [m for m in by_metric if sum(v is not None for v in by_metric[m].values()) >= 2]
    if not contrasts:
        return {}
    metric = min(contrasts, key=_rank)
    if _rank(metric) == 9:
        return {}                                       # no PK-mappable metric among the strata
    pid, is_exp, _ = info[metric]
    geno_vals = {g: v for g, v in by_metric[metric].items() if v is not None}
    if len(geno_vals) < 2:
        return {}                                       # need ≥2 genotypes for a contrast
    invert = is_exp                                     # exposure (AUC/Cmax/concentration) ∝ 1/CL
    ref = (max(geno_vals, key=lambda g: n_by_geno.get(g, 0)) if n_by_geno
           else sorted(geno_vals)[0])
    ref_v = geno_vals.get(ref)
    if not ref_v:
        return {}
    theta = {}
    for g, v in geno_vals.items():
        if v == 0 or ref_v == 0:
            continue
        ratio = v / ref_v
        theta[g] = round((1.0 / ratio - 1.0) if invert else (ratio - 1.0), 4)
    target = "Q22" if (_PARAM_FAMILY.get(pid) == "CL" or invert) else \
             ("Q61" if _PARAM_FAMILY.get(pid) == "V" else pid)
    return {"target_id": target, "exposure_inverted": invert,
            "metric_id": pid, "metric_label": metric, "reference": ref, "theta": theta}


_FRACTION_IDS = {"Q45", "Q40", "Q87", "Q41", "Q42", "Q43"}   # = engineer_pgx._FRACTION_IDS


def _applies_for(pid: str | None, mech: str) -> str:
    """PK or PD by the parameter the effect acts on; the mechanism only when the target says
    nothing. A transporter can act on a PD response (BCRP on baseline serum urate)."""
    if pid in _TARGET_IDS:
        return "pd"
    if pid in (_CL_IDS | _FORM_IDS | _F_V_IDS | _EXPOSURE_IDS):
        return "pk"
    return _MECH_APPLIES.get(mech, "unknown")


def _prefer_paper_id(pid: str | None, paper_ids: set[str]) -> str | None:
    """The paper's own code of the same family: a clearance hint 'CL' (Q22) on a paper whose
    model carries CL/fm (Q351) is that CL/fm."""
    if not pid or pid in paper_ids:
        return pid
    for fam in (_CL_IDS, _F_V_IDS, _FORM_IDS, _TARGET_IDS):
        if pid in fam:
            own = paper_ids & fam
            return next(iter(own)) if len(own) == 1 else pid
    return pid


def _effects_for_gene(effects: list[dict], gene: str, genes: list[dict]) -> list[dict]:
    """The covariate-model effects of one screened gene: those naming it (alias-aware), and
    those naming no gene ('θgenotype', 'fm1~IM') when the paper has one non-safety gene."""
    def hg(g):
        g = str(g or "").strip().upper()
        return _ALIAS_TO_GENE.get(g, g)
    own = [e for e in effects if e.get("gene") and hg(e["gene"]) == hg(gene)]
    plain = [e for e in effects if not e.get("gene")]
    param_genes = [g for g in genes if g.get("mechanism") != "safety_allele"
                   and not str(g.get("gene", "")).upper().startswith("HLA")]
    return own + (plain if len(param_genes) == 1 and hg(param_genes[0].get("gene")) == hg(gene)
                  else [])


def _covariate_records(stem: str, gene: str, mech: str, effects: list[dict], drug_dir: Path,
                       pk_ids: set, pd_ids: set, mk, pname, quantitative: bool) -> dict:
    """One record per effect the paper's model table states for this gene."""
    params = _paper_params(drug_dir, stem)
    paper_ids = {pid for pid, _ in params.values()}
    out: dict[str, dict] = {}
    for e in effects:
        label = e["target_label"]
        hit = params.get(_label_key(label))
        if hit:
            pid, dom = hit
        else:
            # the ontology's own match first; the LLM verifier only when that finds nothing (it
            # turned 'Baseline SUA', which the ontology links to E0 Q324, into NIL)
            pid, dom = v2.link_parameter(label, "pgx", "", None)["parameter_id"], None
            if pid in (None, NIL_ID) and mk:
                pid = v2.link_parameter(label, "pgx", "", mk)["parameter_id"]
        pid = _prefer_paper_id(pid, paper_ids)
        applies = dom or _applies_for(pid, mech)
        present = pk_ids if applies == "pk" else pd_ids if applies == "pd" else set()
        attached = pid if pid in present else _family_attach(pid, present)
        pid = attached or pid
        theta = dict(e["theta"])
        form = ("logit_additive" if pid in _FRACTION_IDS and e.get("form") != "fractional"
                else "categorical_fractional")
        phmap = resolve_phenotype_map(gene, list(theta))
        flags = [f"θ per {'phenotype' if set(theta) <= _METABOLIZER_CATS else 'genotype'} from "
                 f"the paper's model table ({e['source']}) on {label}"
                 + (" (logit scale — a fraction)" if form == "logit_additive" else "")]
        if e.get("genetic_model"):
            flags.append(f"per-allele θ {e['theta_per_allele']:+g} expanded by the "
                         f"{e['genetic_model']} genetic model"
                         + ("" if e.get("genetic_model_stated") else " (not stated; assumed)"))
        key = f"{stem}::{gene}::{pid}"
        if key in out:
            key = f"{key}::{_label_key(label)}"
        out[key] = {
            "stem": stem, "gene": gene, "target_parameter_id": pid,
            "target_parameter_name": pname(pid), "target_symbol": label,
            "target_parameter_hint": label, "applies_to": applies, "mechanism": mech,
            "form": form, "reference_category": e.get("reference"), "theta": theta,
            "exposure_inverted": False, "phenotype_system": phmap.get("phenotype_system"),
            "phenotype_map": phmap, "combination": "product", "quantitative": True,
            "attachment_resolved": attached is not None,
            "genetic_model": e.get("genetic_model"), "theta_per_allele": e.get("theta_per_allele"),
            "provenance": {"modality": modality(), "stem": stem, "gene": gene,
                           "theta_source": e["source"], "variant": e.get("variant")},
            "evidence_type": "covariate_effect",
            "status": "extracted" if attached else "route_to_review",
            "interpretation_flags": flags + ([] if attached else [
                f"θ target {pid} ({label!r}) has no matching parameter in the drug's "
                f"{applies.upper()} record — cannot attach"])}
    return out


def interpret_pgx(drug: str, transcribed: dict, *, backend=DEFAULT_BACKEND, model=None,
                  ollama_url=ollama_host(),
                  force=False, cache_suffix: str = "", **_k) -> dict:
    """One record PER (gene, target parameter) — keyed {stem}::{gene}::{parameter_id}. Attaches
    a θ (categorical_fractional) to an EXISTING PK/PD parameter; safety alleles → safety_flags,
    never a θ; mechanism sets applies_to + legal targets. → _interpretpgx.yaml."""
    pdir = papers_dir(drug)
    fname = _sfx(INTERPRET_FILE, cache_suffix)
    results = _load_cache(pdir, fname)
    screen_cache = _load_cache(pdir, _sfx(SCREEN_FILE, cache_suffix))
    rel_cache = _load_cache(pdir, RELEVANCE_FILE)
    pk_ids, pd_ids = _existing_param_ids(drug)
    _onto = v2._load_ontology()

    def _pname(pid):
        return (_onto["id_row"].get(pid) or {}).get("parameter_name", "")

    # backend falsy (None/"") → NO LLM: interpret runs deterministically (regex ontology tiers
    # only; link_parameter's verifier tail is gated on make_backend_fn). Mirrors scholarv2
    # .interpret() so the regression harness's deterministic mode can replay this stage.
    _mk = (lambda: make_backend(backend, model or DEFAULT_MODELS[backend], ollama_url)) if backend \
        else None

    for stem, tr in transcribed.items():
        sc = screen_cache.get(stem, {})
        genes = sc.get("genes") or []
        if not genes:
            continue
        if any(k.startswith(f"{stem}::") for k in results) and not force:
            continue
        # Reprocessing this stem: drop its stale keys first — a re-run may change the target
        # Q-code (e.g. AUC→CL remap), which would otherwise leave duplicate old-key records.
        for k in [k for k in results if k.startswith(f"{stem}::")]:
            del results[k]
        quantitative = _yn((rel_cache.get(stem) or {}).get("quantitative")) == "yes"
        records = (tr or {}).get("records", [])
        reference_phenotype = (tr or {}).get("reference_phenotype")
        # SNP→adverse-OUTCOME association (hepatotoxicity/adverse reaction/susceptibility) is NOT
        # a PK/PD parameter effect — a no-θ effect from such a paper is a risk_association, not a
        # plain evidence_only covariate. Detect the outcome from title/abstract + relevance reason.
        outcome = _paper_outcome(pdir, stem, rel_cache.get(stem) or {})
        # Genotype-stratified θ uses the whole table's genotype rows; when a paper co-tabulates
        # several PK-affecting genes, the same genotype table can't be split per gene from the
        # row labels alone — flag that risk on those records.
        _n_pk_genes = sum(1 for gg in genes
                          if _MECH_APPLIES.get(gg.get("mechanism", "unknown")) == "pk")

        for g in genes:
            gene = g.get("gene", "")
            mech = g.get("mechanism", "unknown")
            if not gene:
                continue
            # ── safety alleles: never a covariate θ ──────────────────────────
            # Trigger is reference-driven (item #11.2): any gene present in the safety_alleles
            # reference (any drug), or mitochondrial (MT- prefix) — not just an HLA-prefix
            # string match, so MT-RNR1/G6PD/DPYD/TPMT/NUDT15/etc. are recognized too, not only
            # what the LLM screen happened to label mechanism=="safety_allele".
            allele = g.get("variants", "") or ""
            ref_gene_hit = _norm(gene).startswith("mt") or any(
                _norm(row.get("gene")) == _norm(gene)
                for row in _load_pgx_reference().get("safety_alleles", []))
            if mech == "safety_allele" or _norm(gene).startswith("hla") or ref_gene_hit:
                sf = _safety_lookup(gene, allele, drug)
                key = f"{stem}::{gene}::safety"
                if sf is not None:
                    # Reference-gated: gene AND drug both matched (item #11.4/#17) — a real,
                    # drug-specific safety allele. Emit the flag.
                    results[key] = {
                        "stem": stem, "gene": gene, "mechanism": "safety_allele",
                        "safety_flags": [{"gene": gene, "allele": allele,
                                          "outcome": sf.get("outcome", "hypersensitivity"),
                                          "guideline": sf.get("guideline",
                                                              sc.get("guideline_ref", "none"))}],
                        "status": "extracted", "route_to": "safety_context",
                        "interpretation_flags": ["safety allele — routed to safety_flags, no θ"],
                    }
                    _log(f"[scholarpgx interpret] {key}: safety_allele → safety_flags (no θ)")
                else:
                    # Gene looked safety-relevant (LLM guess, or HLA-prefix) but is NOT
                    # reference-backed for THIS drug — do not fabricate a safety flag (fixes
                    # false positives like atenolol/GRK5, MT-RNR1 swept onto azathioprine from
                    # a multi-drug review). Downgrade to evidence_only, not extracted.
                    results[key] = {
                        "stem": stem, "gene": gene, "mechanism": "safety_allele",
                        "safety_flags": [],
                        "status": "evidence_only",
                        "interpretation_flags": [
                            "mechanism looked like a safety allele but gene+drug is not "
                            "reference-backed in pgx_reference.yaml — not emitted as a safety "
                            "flag (possible cross-drug contamination from a multi-drug review)"],
                    }
                    _log(f"[scholarpgx interpret] {key}: safety_allele NOT reference-backed for "
                         f"{drug!r} → evidence_only (no fabricated flag)")
                continue

            # ── the paper's model table states the θ itself (θgenotype rows, per-allele
            # coefficients, fm1~IM): taken as printed, before any NCA-table derivation ──
            ceffs = _effects_for_gene((tr or {}).get("covariate_effects") or [], gene, genes)
            if ceffs:
                for key, rec in _covariate_records(stem, gene, mech, ceffs, pdir.parent, pk_ids,
                                                   pd_ids, _mk, _pname, quantitative).items():
                    results[key] = rec
                    _log(f"[scholarpgx interpret] {key}: model-table θ "
                         f"{rec['theta']} on {rec['target_symbol']} ({rec['target_parameter_id']},"
                         f" {rec['applies_to']}) status={rec['status']}")
                continue

            # ── parameter covariate: attach θ to an EXISTING PK/PD parameter ──
            hint = g.get("target_parameter_hint", "")
            applies = _MECH_APPLIES.get(mech, "unknown")
            present = pk_ids if applies == "pk" else pd_ids if applies == "pd" else set()
            flags: list[str] = []
            exposure_inverted = False

            # Primary path: a genotype-stratified NCA/PK table ('{genotype} — {metric}' rows).
            # Builds a real fractional θ per genotype and, for an AUC/Cmax metric, inverts it to a
            # clearance effect. This is what most PGx-association papers actually contain.
            gstrat = _genotype_stratified_theta(records, _mk, drug)
            if gstrat.get("theta"):
                theta = gstrat["theta"]
                raw_target = gstrat["target_id"]
                reference_category = gstrat["reference"]
                exposure_inverted = gstrat["exposure_inverted"]
                phmap = resolve_phenotype_map(gene, list(theta.keys()))
                flags.append(f"genotype-stratified θ from {gstrat['metric_id']} "
                             f"({_pname(gstrat['metric_id'])})"
                             + (" — AUC/Cmax inverted to a clearance effect (∝1/CL)"
                                if exposure_inverted else ""))
                named = _text_reference(_paper_text(pdir.parent, stem), theta)
                if named and named != reference_category:
                    base = 1.0 + float(theta[named])
                    theta = {k: round((1.0 + float(v)) / base - 1.0, 10) for k, v in theta.items()}
                    flags.append(f"reference genotype = {named} (named by the paper; θ rebased "
                                 f"from {reference_category})")
                    reference_category = named
                elif named:
                    flags.append(f"reference genotype = {named} (named by the paper)")
                else:
                    flags.append(f"reference genotype = {reference_category} (most-populous "
                                 f"stratum; paper did not designate a reference — engineer may "
                                 f"rebase)")
                if _n_pk_genes > 1:
                    flags.append(f"multi-gene table ({_n_pk_genes} PK genes): genotype→gene "
                                 f"assignment unverified — θ may conflate co-tabulated genes")
            else:
                # Fallback: CPIC metabolizer phenotype/diplotype rows.
                gene_phenos = _gene_phenotypes(gene)
                gdef_dp = ((_load_pgx_reference().get("genes") or {}).get(gene)
                           or (_load_pgx_reference().get("genes") or {}).get(gene.upper()) or {}
                           ).get("diplotype_phenotype") or {}
                theta = {}
                for r in records:
                    if (r.get("role_hint") == "table_statistic"
                            or r.get("gene_context") and r["gene_context"] != gene):
                        continue
                    ph_label = (r.get("phenotype_label") or r.get("label_verbatim") or "").strip()
                    val = _num(r.get("value"))
                    if val is None or not ph_label:
                        continue
                    ph = normalize_phenotype(ph_label)
                    if ph is None and ph_label in gdef_dp:
                        ph = gdef_dp[ph_label]
                    if ph is None or ph not in gene_phenos:
                        continue
                    theta[ph] = val
                diplotypes = [d for d in g.get("variants", "").split(",") if d.strip()]
                phmap = resolve_phenotype_map(gene, list(theta.keys()) or diplotypes)
                raw_target = v2.link_parameter(hint, "pgx", "", _mk)["parameter_id"]
                reference_category = None
                if reference_phenotype is not None:
                    rp = normalize_phenotype(reference_phenotype) or gdef_dp.get(reference_phenotype.strip())
                    if rp in gene_phenos:
                        reference_category = rp
                if reference_category is None:
                    zero = [ph for ph, tv in theta.items()
                            if _num(tv) is not None and abs(_num(tv)) < 1e-9]
                    if len(zero) == 1:
                        reference_category = zero[0]

            # Family-aware attachment: a CL/F(Q27) or AUC-derived effect attaches to whichever
            # clearance the model actually carries (CL Q22 for IV, CL/F Q27 for oral); likewise V.
            # A metabolism/transport effect whose hint resolved to a bare exposure metric
            # (Cmax/AUC/Ct — no genotype-stratified table, so _genotype_stratified_theta's own
            # inversion never ran) is still logically a CL-family target; _PARAM_FAMILY has no
            # entries for exposure-metric ids, so attach via a CL probe instead (item #20).
            raw_target = _prefer_paper_id(
                raw_target, {pid for pid, _ in _paper_params(pdir.parent, stem).values()})
            applies = _applies_for(raw_target, mech)
            present = pk_ids if applies == "pk" else pd_ids if applies == "pd" else set()
            attach_target = raw_target
            if (mech in ("metabolism", "transport") and raw_target in _EXPOSURE_IDS
                    and _PARAM_FAMILY.get(raw_target) is None):
                attach_target = "Q22"
            attached = _family_attach(attach_target, present) if applies in ("pk", "pd") else None
            pid = attached or raw_target
            attachment_ok = attached is not None
            key = f"{stem}::{gene}::{pid}"

            model_rec = {
                "stem": stem, "gene": gene,
                "target_parameter_id": pid, "target_parameter_name": _pname(pid),
                "target_parameter_hint": hint,
                "applies_to": applies,
                "mechanism": mech,
                "form": "categorical_fractional",
                "reference_category": reference_category,
                "theta": theta,
                "exposure_inverted": exposure_inverted,
                "phenotype_system": phmap.get("phenotype_system"),
                "phenotype_map": phmap,
                "combination": "product",
                "quantitative": quantitative,
                "attachment_resolved": bool(attachment_ok),
                "provenance": {"modality": modality(), "stem": stem, "gene": gene},
                "status": "extracted", "interpretation_flags": flags,
            }
            # Status (ordering matters): no extracted θ ⇒ evidence_only (association only, never a
            # fabricated θ) and attachment is moot; a real θ that cannot attach ⇒ route_to_review.
            # A θ genuinely extracted from a genotype-stratified drug-PK table is NOT association-
            # only even when the relevance screen guessed quantitative=no — the table overrides it.
            if not theta:
                model_rec["status"] = "evidence_only"
                if outcome:
                    # SNP → adverse outcome (not a parameter effect): route to a risk-association
                    # block, distinct from a genuine-but-incomplete PK/PD covariate.
                    model_rec["evidence_type"] = "risk_association"
                    model_rec["risk_association"] = {
                        "gene": gene, "variants": g.get("variants", ""),
                        "outcome": outcome, "guideline": sc.get("guideline_ref", "none")}
                    model_rec["route_to"] = "safety_context"
                    flags.append(f"SNP→{outcome} association (adverse outcome, not a PK/PD "
                                 f"parameter effect) — risk_association, not a covariate θ")
                else:
                    flags.append("association-only evidence (no extracted θ) — not a covariate")
                    if quantitative:
                        flags.append("relevance flagged quantitative but no per-genotype θ table reached")
            elif not attachment_ok:
                model_rec["status"] = "route_to_review"
                flags.append(f"θ target {raw_target} ({hint!r}) has no matching parameter in the "
                             f"drug's {applies.upper()} record — cannot attach")
            if phmap["kind"] == "unresolved":
                flags.append("genotype→phenotype map unresolved (no paper/CPIC/genotype mapping)")
            if reference_category is None:
                flags.append("reference category (θ=0) not captured — must not be inferred")
            results[key] = model_rec
            _log(f"[scholarpgx interpret] {key}: mech={mech} applies={applies} "
                 f"target={pid} attach={attachment_ok} theta={len(theta)} "
                 f"status={model_rec['status']}")
        _persist(pdir, fname, results)
    # A paper that fits the gene into its popPK model states θ there (clopidogrel Jung_2024:
    # logit shifts of fm per CYP2C19 phenotype); a record this reading left without θ takes
    # them from those rows (pk.pgx_reconcile) — before validate, so it is judged as quantitative.
    try:
        from pharmacolib.pk.pgx_reconcile import fill_from_popk
        filled = fill_from_popk(pdir.parent, results)
        for line in filled:
            _log(f"[scholarpgx interpret] {line}")
        if filled:
            _persist(pdir, fname, results)
    except Exception as e:                         # never cost the reading itself
        _log(f"[scholarpgx interpret] θ from the popPK model not applied ({type(e).__name__}: {e})")
    return {k: v for k, v in results.items()
            if any(k.startswith(f"{s}::") for s in transcribed)}


# ── 6. validate_pgx (G1-G9) ────────────────────────────────────────────────────
_chk = pd._chk


def validate_pgx(drug: str, interpreted: dict, *, force=False, cache_suffix: str = "", **_k) -> dict:
    """Closed-form PGx validation. G2 (target Q-code exists), G7 (phenotype map resolved) and
    G8 (safety allele carries no θ covariate) are STRUCTURAL → rejected on failure.
    Association-only (evidence_only) is not extracted. → _validatepgx.yaml."""
    pdir = papers_dir(drug)
    fname = _sfx(VALIDATE_FILE, cache_suffix)
    results = _load_cache(pdir, fname)
    pk_ids, pd_ids = _existing_param_ids(drug)
    # interpret dropped a re-read paper's old keys (a gene or target that changed); their
    # verdicts go too, or a gene the paper never names stays 'extracted' here
    stems = {str(k).split("::")[0] for k in interpreted}
    stale = [k for k in results if str(k).split("::")[0] in stems and k not in interpreted]
    for k in stale:
        del results[k]
    if stale:
        _persist(pdir, fname, results)

    for key, m in interpreted.items():
        if key in results and not force:
            continue
        checks: list[dict] = []
        # safety-flag record: only G8 applies (it is correctly NOT a covariate)
        if m.get("mechanism") == "safety_allele":
            has_theta = m.get("theta") is not None
            checks.append(_chk("G8_safety_not_covariate", "fail" if has_theta else "pass",
                               note="safety allele must live in safety_flags, not carry a θ covariate"))
            status = "extracted" if not has_theta else "rejected"
            route = "safety_context" if not has_theta else "human_review"
            results[key] = {"pgx_validation": {"checks": checks,
                            "provisional_status": status, "blocking_reasons": [],
                            "route_to": route}}
            _persist(pdir, fname, results)
            _log(f"[scholarpgx validate] {key}: {status} (safety)")
            continue

        # popPK-covariate / guideline-derived records (items #9, #5/#19): fixed provisional
        # status, bypassing the G-check pipeline entirely — these must NEVER be promoted to
        # 'extracted' by coincidentally passing checks designed for table-extracted θ (they
        # were built from a bare covariate value or a guideline dose fraction, not a verified
        # per-genotype table). Cross-check (which reruns a fresh interpret_pgx that never
        # produces these keys) cannot elevate them either — no G-check pipeline runs here.
        if m.get("source") in ("popPK_covariate", "guideline_derived"):
            status = m.get("status") or "route_to_review"
            results[key] = {"pgx_validation": {
                "checks": [], "provisional_status": status, "blocking_reasons": [],
                "route_to": m.get("route_to", "pgx_review")}}
            _persist(pdir, fname, results)
            _log(f"[scholarpgx validate] {key}: {status} (source={m.get('source')}, "
                 f"never elevated to extracted)")
            continue

        mech = m.get("mechanism", "unknown")
        pid = m.get("target_parameter_id")
        applies = m.get("applies_to")
        theta = m.get("theta") or {}
        ref = m.get("reference_category")
        phmap = m.get("phenotype_map") or {}

        # G1 — reference phenotype has θ=0 (definitional)
        if ref is not None:
            rv = theta.get(ref, theta.get(normalize_phenotype(ref) or ref))
            ok = (rv is None) or abs(_num(rv) or 0.0) < 1e-9
            checks.append(_chk("G1_reference_zero", "pass" if ok else "fail",
                               note=f"reference={ref}, θ={rv}"))
        else:
            checks.append(_chk("G1_reference_zero", "fail", note="reference phenotype not captured"))
        # G2 (STRUCTURAL) — target Q-code exists in the drug's PK/PD record
        exists = pid in (pk_ids if applies == "pk" else pd_ids if applies == "pd" else set())
        checks.append(_chk("G2_target_exists", "pass" if exists else "fail",
                           note=f"{pid} in {applies} record" if exists else f"{pid} absent"))
        # G3 — mechanism ↔ target coherence
        legal = _MECH_LEGAL_IDS.get(mech, set())
        g3 = "skipped" if pid == NIL_ID else ("pass" if pid in legal else "fail")
        checks.append(_chk("G3_mechanism_target", g3,
                           note=f"{mech} → {pid} ({'legal' if g3=='pass' else 'illegal'})"))
        # G4 — direction plausibility (decreased-function lowers metabolic clearance)
        g4 = "skipped"
        if mech in ("metabolism", "formation") and theta:
            pm = theta.get("PM"); nm = theta.get("NM", 0.0)
            if pm is not None and _num(pm) is not None:
                # a PM should REDUCE clearance (fractional θ < 0) for a metabolism effect
                g4 = "pass" if _num(pm) <= _num(nm or 0.0) else "fail"
        checks.append(_chk("G4_direction", g4,
                           note="PM lowers metabolic clearance" if g4 != "skipped" else "no PM θ"))
        # G5 — round-trip (skip unless the paper tabulates per-phenotype parameter values)
        checks.append(_chk("G5_roundtrip", "skipped", note="no tabulated per-phenotype values"))
        # G6 — phenotype-set completeness vs the gene's standard categories
        checks.append(_chk("G6_phenotype_completeness",
                           "pass" if not phmap.get("unresolved") else "fail",
                           note=f"unresolved={phmap.get('unresolved')}"))
        # G7 (STRUCTURAL) — phenotype map resolved
        checks.append(_chk("G7_phenotype_map", "fail" if phmap.get("kind") == "unresolved" else "pass",
                           note=f"map kind={phmap.get('kind')}"))
        # G8 (STRUCTURAL) — a covariate must not be a safety allele
        checks.append(_chk("G8_not_safety", "pass",
                           note="covariate mechanism is not safety_allele"))
        # G9 — θ dimensionless for categorical_fractional
        checks.append(_chk("G9_theta_dimension",
                           "pass" if m.get("form") == "categorical_fractional" else "skipped",
                           note="categorical_fractional θ is dimensionless"))

        def _has(cid, st):
            return any(c["id"] == cid and c["status"] == st for c in checks)

        blocking = []
        if _has("G2_target_exists", "fail"):
            blocking.append("G2 target parameter absent from the drug's PK/PD record")
        if _has("G7_phenotype_map", "fail"):
            blocking.append("G7 genotype→phenotype map unresolved")
        if _has("G8_not_safety", "fail"):
            blocking.append("G8 safety allele emitted as a covariate")
        if m.get("status") == "evidence_only":
            status, route = "evidence_only", "none"
        elif blocking:
            status, route = "rejected", "human_review"
        elif any(_has(c, "fail") for c in ("G1_reference_zero", "G3_mechanism_target",
                                           "G4_direction", "G6_phenotype_completeness")):
            status, route = "needs_review", "human_review"
        else:
            status, route = "extracted", "engineer_replication"

        results[key] = {"pgx_validation": {"checks": checks, "provisional_status": status,
                        "blocking_reasons": blocking, "route_to": route}}
        _persist(pdir, fname, results)
        _log(f"[scholarpgx validate] {key}: {status} (route={route}, {len(blocking)} blocker(s))")
    return {k: results[k] for k in interpreted if k in results}


# ── 7. second_cross_check_pgx ──────────────────────────────────────────────────
XCHECK_SUFFIX = "__xpgx"
_PGX_BLOCKING = ("mechanism", "target_parameter_id", "reference_category", "applies_to",
                 "safety_allele")


def compare_pgx(primary: dict, secondary: dict, tol: float = 0.01) -> dict:
    fields = []

    def _f(path, pv, sv, agree, structural=False):
        return {"path": path, "primary": pv, "secondary": sv, "agreement": agree,
                "_structural": structural}

    for k in ("mechanism", "target_parameter_id", "reference_category", "applies_to"):
        pv, sv = primary.get(k), secondary.get(k)
        fields.append(_f(k, pv, sv, "exact" if _norm(str(pv)) == _norm(str(sv)) else "mismatch",
                         structural=True))
    # per-phenotype θ
    pt, st = primary.get("theta") or {}, secondary.get("theta") or {}
    for ph in sorted(set(pt) | set(st)):
        pv, sv = pt.get(ph), st.get(ph)
        if pv is None or sv is None:
            fields.append(_f(f"theta[{ph}]", pv, sv, "only_one_extracted", structural=False))
        else:
            fields.append(_f(f"theta[{ph}]", pv, sv,
                             v2._numeric_agreement(pv, sv, tol), structural=False))
    # safety-vs-covariate disagreement
    p_safe = bool(primary.get("safety_flags"))
    s_safe = bool(secondary.get("safety_flags"))
    if p_safe != s_safe:
        fields.append(_f("safety_allele", p_safe, s_safe, "mismatch", structural=True))

    compared = [f for f in fields if f["agreement"] != "skipped"]
    n_agree = sum(1 for f in compared if f["agreement"] in ("exact", "within_tolerance"))
    routes = [f["path"] for f in compared if f["agreement"] in ("mismatch", "only_one_extracted")]
    conflict = ("mismatch", "only_one_extracted")

    # Secondary produced NOTHING for this record (#2). The re-run's screen/interpret never
    # emitted this stem::gene::pid key, so every field above compared against None and would
    # otherwise cascade to a spurious structural 'block' — i.e. the secondary model's SILENCE
    # would be counted as evidence against a real primary extraction. It is not: an empty
    # secondary is 'no opinion', not a disagreement. Detect it and short-circuit to a distinct
    # verdict (reliability becomes 'unchecked', primary untouched) rather than 'unconfirmed'.
    _SEC_CONTENT_KEYS = ("mechanism", "target_parameter_id", "applies_to",
                         "reference_category", "gene", "theta", "safety_flags")
    secondary_empty = not any(secondary.get(k) for k in _SEC_CONTENT_KEYS)

    if secondary_empty:
        effect = "secondary_empty"
        routes = []                     # nothing to route — no genuine disagreement
    elif any(f["agreement"] in conflict and f["_structural"] for f in compared):
        effect = "block"
    elif any(f["agreement"] in conflict for f in compared):
        effect = "flag"
    else:
        effect = "elevate"
    for f in fields:
        f.pop("_structural", None)
    return {"cross_check": {"fields": fields,
            "summary": {"n_compared": len(compared), "n_agree": n_agree,
                        "agreement_rate": round(n_agree / max(1, len(compared)), 3),
                        "secondary_empty": secondary_empty},
            "status_effect": effect, "routes": routes}}


GUIDELINE_STEM = "guideline"


def _is_guideline(key: str, rec: dict) -> bool:
    """A record that came from the ClinPGx guideline tables rather than from a paper — the
    same test eval_truth_pgx._is_guideline uses, so scorer and cross-check agree on what a
    guideline record is."""
    return (str(key).partition("::")[0] == GUIDELINE_STEM
            or str((rec or {}).get("status", "")) == "guideline_estimate")


def _stamp_guideline(guideline: dict) -> None:
    """Say WHY a guideline record has no second reading, rather than leaving it looking like a
    record nobody got round to checking."""
    for rec in guideline.values():
        if isinstance(rec, dict):
            rec["cross_check"] = {
                "reliability": "not_applicable",
                "authoritative": "guideline",
                "note": ("ClinPGx guideline lookup — a second model has no independent "
                         "reading to offer; not an extraction")}


def second_cross_check_pgx(drug: str, primary_interpreted: dict, *,
                           secondary_model: str | None = None, backend=DEFAULT_BACKEND,
                           ollama_url=ollama_host(),
                           grobid_url=GROBID_DEFAULT_URL, force=False, **_k) -> dict:
    """Re-run the LLM-dependent PGx sub-steps with a second model; reconcile per
    {stem}::{gene}::{parameter_id}. Blocking set: mechanism, target_parameter_id,
    reference_category, applies_to, safety-vs-covariate. → _crosscheckpgx.yaml."""
    pdir = papers_dir(drug)
    # G24 — a guideline record is a ClinPGx table lookup, not a reading of a paper: there is
    # no second opinion to have about it, and eval_truth_pgx already hides these from scoring
    # unless --include-guideline. Cross-checking them spent most of the PGx budget on silence:
    # 45 of dg-N06A-1's 53 verdicts came back 'secondary_empty', one wasted call each, because
    # the second model was asked to re-read a paper that says nothing about a guideline row.
    guideline = {k: v for k, v in (primary_interpreted or {}).items() if _is_guideline(k, v)}
    primary_interpreted = {k: v for k, v in (primary_interpreted or {}).items()
                           if k not in guideline}
    if guideline:
        _log(f"[scholarpgx xcheck] {drug}: {len(guideline)} guideline record(s) not "
             f"cross-checked (ClinPGx lookup, not an extraction)")
        _stamp_guideline(guideline)
    if not primary_interpreted:
        if guideline:
            _persist(pdir, INTERPRET_FILE, {**_load_cache(pdir, INTERPRET_FILE), **guideline})
        return {}
    # The secondary is a different open-weight model (Ollama); don't inherit a hosted-API
    # primary backend that can't serve it — see v2._xcheck_backend.
    backend = v2._xcheck_backend(backend, secondary_model)
    ollama_url = v2._xcheck_ollama_url(ollama_url)
    # If the cross-check model is unset or unreachable, do NOT cross-check: accept the primary
    # extractions and flag them not-cross-checked ('unchecked') rather than 404-ing per step.
    avail, why = v2._secondary_available(backend, secondary_model, ollama_url)
    if not avail:
        _log(f"[scholarpgx xcheck] {drug}: cross-check model unavailable ({why}) — "
             f"skipping cross-check; effects accepted and flagged not-cross-checked")
        _apply_pgx_reliability(primary_interpreted, {})
        _persist(pdir, INTERPRET_FILE, {**_load_cache(pdir, INTERPRET_FILE),
                                        **primary_interpreted, **guideline})
        return {}
    stems = sorted({k.split("::", 1)[0] for k in primary_interpreted})
    sc = screen_pgx(drug, backend=backend, model=secondary_model, ollama_url=ollama_url,
                    grobid_url=grobid_url, force=True, only_stems=set(stems), cache_suffix=XCHECK_SUFFIX)
    located = _load_cache(pdir, LOCATE_FILE)
    located = {s: located[s] for s in stems if s in located}
    tr = transcribe_pgx(drug, located, backend=backend, model=secondary_model,
                        ollama_url=ollama_url, grobid_url=grobid_url, force=True,
                        cache_suffix=XCHECK_SUFFIX)
    sec = interpret_pgx(drug, tr, backend=backend, model=secondary_model, ollama_url=ollama_url,
                        force=True, cache_suffix=XCHECK_SUFFIX)

    results = _load_cache(pdir, XCHECK_FILE)
    for key, prim in primary_interpreted.items():
        out = compare_pgx(prim, sec.get(key, {}))
        out["cross_check"]["models"] = {"primary": DEFAULT_PRIMARY_MODEL, "secondary": secondary_model}
        prior = v2._readers_of((results.get(key) or {}).get("cross_check") or {})
        out["cross_check"]["readers"] = v2._merge_readers(prior, out["cross_check"], secondary_model)
        results[key] = out
        cc = out["cross_check"]
        _log(f"[scholarpgx xcheck] {key}: {cc['status_effect']} "
             f"(agreement={cc['summary']['agreement_rate']}, {len(cc['routes'])} routed)")
    _persist(pdir, XCHECK_FILE, results)
    _apply_pgx_reliability(primary_interpreted, results)
    _persist(pdir, INTERPRET_FILE, {**_load_cache(pdir, INTERPRET_FILE),
                                    **primary_interpreted, **guideline})
    return {k: results[k] for k in primary_interpreted if k in results}


def _apply_pgx_reliability(interpreted: dict, xres: dict) -> None:
    """Same operator policy as scholarv2/scholarpd: agree → 'confirmed'; disagree → first
    extraction authoritative, 'unconfirmed' + disagreeing fields; missing → 'unchecked'."""
    for key, model in interpreted.items():
        cc = (xres.get(key) or {}).get("cross_check") or {}
        if not cc:
            model["cross_check"] = {"reliability": "unchecked",
                                    "note": "not cross-checked (secondary model unavailable or not set)"}
            continue
        # #2: a secondary that extracted nothing for this record is 'no opinion', not a
        # disagreement — it must not mark a real primary extraction 'unconfirmed'. Treat it as
        # 'unchecked' (equivalent to the secondary run being unavailable for this record) and
        # record no disagreements. Primary stays authoritative and untouched.
        if v2.reader_is_empty(cc) or (cc.get("readers") and v2.combine_readers(cc["readers"])["verdict"] == "unchecked"):
            model["cross_check"] = {
                "reliability": "unchecked",
                "authoritative": "primary",
                "secondary_extraction": "empty",
                "note": ("secondary model produced no extraction for this record — "
                         "not evidence against primary"),
                "secondary_model": (cc.get("models") or {}).get("secondary"),
                "disagreements": [],
                "readers": cc.get("readers") or {}}
            continue
        dis = [{"path": f.get("path"), "primary": f.get("primary"), "secondary": f.get("secondary"),
                "agreement": f.get("agreement")}
               for f in cc.get("fields", []) if f.get("agreement") in ("mismatch", "only_one_extracted")]
        primary_model = (cc.get("models") or {}).get("primary")
        readers = v2.canonical_readers(cc.get("readers") or {})
        combined = v2.combine_readers(readers, primary_model)
        model["cross_check"] = {
            "reliability": ("confirmed" if combined["verdict"] in v2.CONFIRMING_VERDICTS
                            else "unconfirmed" if combined["verdict"] in ("partial", "disputed")
                            else "confirmed" if cc.get("status_effect") == "elevate"
                            else "unconfirmed"),
            "authoritative": "primary",
            "primary_model": v2.model_ids_canonical(primary_model) if primary_model else None,
            "secondary_model": (v2.model_ids_canonical((cc.get("models") or {}).get("secondary"))
                                if (cc.get("models") or {}).get("secondary") else None),
            "agreement_rate": (cc.get("summary") or {}).get("agreement_rate"),
            "disagreements": dis,
            "readers": readers,
            "combined": combined}


def _strip_pgx_eqvars(m: dict) -> None:
    """Idempotent removal of prior pgx-sourced equation-variable (Q900) rows + pgx-sourced
    covariate_definitions from a model. Replaces the old strip of source=='pgx' entries out of
    each parameter's covariate_effects list (covariate_effects is deprecated)."""
    params = m.get("parameters") or []
    m["parameters"] = [p for p in params
                       if not (p.get("parameter_id") == v2.EQVAR_ID
                               and "pgx" in (p.get("source") or []))]
    cd = m.get("covariate_definitions") or {}
    for g in [k for k, v in cd.items() if (v or {}).get("source") == "pgx"]:
        cd.pop(g, None)


def _append_pgx_eqvar(m: dict, ppid: str, eff: dict, key: str, interpretation: str) -> None:
    """Append a pgx-sourced equation-variable (Q900) row to model *m* representing a genotype→θ
    covariate effect on structural parameter *ppid*. Carries the structured form/covariate/theta
    the engineer needs PLUS the pgx-specific provenance (gene/mechanism/phenotype_*), replacing
    the old per-parameter covariate_effects entry with source=='pgx'."""
    gene = eff.get("gene")
    m.setdefault("parameters", []).append({
        "parameter_id": v2.EQVAR_ID, "is_equation_variable": True,
        "symbol": gene, "label_verbatim": gene, "name": gene,
        "parameter_name": "equation variable", "category_id": "G15",
        "value": eff.get("theta"), "value_si": None, "value_kind": "scalar",
        "role_hint": "covariate_effect", "appears_in": [ppid],
        "form": eff.get("form", "categorical_fractional"),
        "covariate": gene, "gene": gene, "center": None,
        "reference_category": eff.get("reference_category"),
        "mechanism": eff.get("mechanism"),
        "phenotype_system": eff.get("phenotype_system"),
        "phenotype_map": eff.get("phenotype_map"),
        "applies_to_parameter_id": ppid, "interpretation": interpretation,
        "source": ["pgx"], "pgx_key": key, "pgx_stem": eff.get("stem"),
    })


def _duplicate_theta_genes(pgx: dict) -> set:
    """Keys whose θ map is byte-identical to another gene's from the SAME paper.

    A genotype table gives each gene its own effect. When five genes of one paper come out
    carrying exactly the same 10-genotype map (metformin/Saiz-Rodríguez_2023), the map was
    copied, not measured — one table's column assigned to every gene the screen listed. Folding
    those into a popPK model multiplies one extraction error by the number of models: 95 Q900
    rows across 18 records in one benchmark run, every one of them a false positive.

    Conservative: only genes of the same stem are compared (two papers reporting the same
    effect is agreement, not duplication), and a single-entry θ is ignored (a lone reference
    category legitimately repeats)."""
    by_stem: dict = {}
    for key, eff in (pgx or {}).items():
        eff = eff or {}
        theta = eff.get("theta") or {}
        if len(theta) < 2:
            continue
        sig = repr(sorted((str(k), v) for k, v in theta.items()))
        by_stem.setdefault((eff.get("stem"), sig), []).append((key, eff.get("gene")))
    dup = set()
    for (stem, _sig), hits in by_stem.items():
        if len({g for _, g in hits}) > 1:            # same map, different genes → copied
            dup |= {k for k, _ in hits}
            _log(f"[scholarpgx fold] {stem}: {len(hits)} genes share one θ map "
                 f"({', '.join(sorted(str(g) for _, g in hits))}) — not folded (copied, not measured)")
    return dup


# ── 8. fold_pgx_pd_covariates (PGx → PD sensitivity covariate) ─────────────────
def fold_pgx_pd_covariates(drug: str, *, cache_suffix: str = "") -> int:
    """Fold every genotype→PD θ into the drug's PD model(s) as a `covariate_effect`.

    A PGx record with ``applies_to == 'pd'`` and a real θ (e.g. genotype→EC50) means the
    drug's *sensitivity* is genotype-dependent — a poor-metaboliser or reduced-target-
    function carrier needs a different dose. That is exactly a covariate on the PD model's
    potency/Emax/baseline parameter, and folding it here is what makes it reach the engineer.

    Only *reliable* PGx effects are folded: validate provisional_status == 'extracted'. The
    θ attaches to the family-matched PD parameter (POTENCY: EC50↔IC50↔C50, EMAX, BASELINE…).
    Idempotent (strips prior ``source: pgx`` effects first) and validate-gated: if adding the
    covariate would drop any PD model out of 'extracted', that model's pgx effects are
    reverted — the primary PD model always wins. Returns the number of (model, param) folds.
    """
    pdir = papers_dir(drug)
    pgx = _load_cache(pdir, _sfx(INTERPRET_FILE, cache_suffix))
    pdd = _load_cache(pdir, pd._sfx(PD_INTERPRET_FILE, cache_suffix))
    if not pgx or not pdd:
        return 0
    pval = _load_cache(pdir, _sfx(VALIDATE_FILE, cache_suffix))

    def _reliable(key: str) -> bool:
        return ((pval.get(key, {}) or {}).get("pgx_validation", {}) or {}
                ).get("provisional_status") == "extracted"

    # idempotent strip of prior pgx-sourced covariates
    for m in pdd.values():
        _strip_pgx_eqvars(m)

    # baseline PD status (models that are 'extracted' must not degrade)
    base = pd.validate_pd(drug, pdd, force=True, cache_suffix=cache_suffix)

    def _status(vmap, key):
        return ((vmap.get(key, {}) or {}).get("pd_validation", {}) or {}).get("provisional_status")

    folds = 0
    touched: dict[str, list[str]] = {}   # pd model key → list of gene covariates added
    copied = _duplicate_theta_genes(pgx)
    for key, eff in pgx.items():
        eff = eff or {}
        if eff.get("applies_to") != "pd" or not eff.get("theta"):
            continue
        if eff.get("status") in ("evidence_only", "route_to_review", "rejected"):
            continue
        if not _reliable(key):
            continue
        if key in copied:                       # one table's map copied across several genes
            continue
        target = eff.get("target_parameter_id")
        fam = _PARAM_FAMILY.get(target)
        gene = eff.get("gene")
        for mkey, m in pdd.items():
            # snapshot the matching structural params BEFORE appending eqvar rows (never mutate
            # the parameters list while iterating it)
            targets = [p.get("parameter_id") for p in (m.get("parameters") or [])
                       if p.get("parameter_id") == target
                       or (fam and _PARAM_FAMILY.get(p.get("parameter_id")) == fam)]
            for ppid in targets:
                _append_pgx_eqvar(m, ppid, eff, key,
                                  "genotype-dependent PD sensitivity → dose-relevant")
                folds += 1
            if targets:
                m.setdefault("covariate_definitions", {})[gene] = {
                    "source": "pgx", "mechanism": eff.get("mechanism"),
                    "phenotype_system": eff.get("phenotype_system"),
                    "target_parameter_id": target, "pgx_key": key}
                touched.setdefault(mkey, []).append(gene)

    if not folds:
        pd._persist(pdir, pd._sfx(PD_INTERPRET_FILE, cache_suffix), pdd)
        return 0

    # validate-gated revert: a folded covariate must never drop a PD model from 'extracted'
    after = pd.validate_pd(drug, pdd, force=True, cache_suffix=cache_suffix)
    reverted = 0
    for mkey in list(touched):
        if _status(base, mkey) == "extracted" and _status(after, mkey) != "extracted":
            _strip_pgx_eqvars(pdd[mkey])
            reverted += 1
            _log(f"[scholarpgx fold] {mkey}: reverted pgx covariate(s) — PD model must stay 'extracted'")
    if reverted:
        pd.validate_pd(drug, pdd, force=True, cache_suffix=cache_suffix)

    pd._persist(pdir, pd._sfx(PD_INTERPRET_FILE, cache_suffix), pdd)
    _log(f"[scholarpgx fold] {drug}: folded {folds} genotype→PD covariate(s) into "
         f"{len(touched)} PD model(s) ({reverted} reverted)")
    return folds


def fold_pgx_pk_covariates(drug: str, *, cache_suffix: str = "") -> int:
    """Fold every genotype→PK θ into the drug's popPK model(s) as a `covariate_effect` —
    the PK mirror of fold_pgx_pd_covariates (which does this for PD). Without this, a PGx
    record with applies_to=='pk' (metabolism/transport/formation mechanism) sits in
    _interpretpgx.yaml fully shaped but invisible to engineer_agent.py, which only ever reads
    _interpretv2.yaml — the Modelica covariate-emission code (_covariate_model,
    categorical_fractional/linear_fractional branches) already knows how to render it, it just
    never gets the chance to.

    Only *reliable* PGx effects are folded: validate provisional_status == 'extracted' — this
    naturally excludes the popPK_covariate/guideline_derived tiers (harvest_poppk_covariates /
    harvest_guideline_estimates), which are deliberately never validated to 'extracted'. The
    θ attaches to the family-matched PK parameter (CL: Q22/Q27/..., V: Q61/Q63/..., via the
    same _PARAM_FAMILY table _family_attach uses). Idempotent (strips prior ``source: pgx``
    effects first) and validate-gated: if adding the covariate would drop any PK model out of
    'extracted', that model's pgx effects are reverted — the primary PK model always wins.
    Returns the number of (model, param) folds.
    """
    pdir = papers_dir(drug)
    pgx = _load_cache(pdir, _sfx(INTERPRET_FILE, cache_suffix))
    pkd = _load_cache(pdir, PK_INTERPRET_FILE)
    if not pgx or not pkd:
        return 0
    pval = _load_cache(pdir, _sfx(VALIDATE_FILE, cache_suffix))

    def _reliable(key: str) -> bool:
        return ((pval.get(key, {}) or {}).get("pgx_validation", {}) or {}
                ).get("provisional_status") == "extracted"

    # idempotent strip of prior pgx-sourced covariates
    for m in pkd.values():
        _strip_pgx_eqvars(m)

    # baseline PK status (models that are 'extracted' must not degrade)
    base = v2.validate(drug, pkd, force=True)

    def _status(vmap, key):
        return ((vmap.get(key, {}) or {}).get("scholar_validation", {}) or {}).get("provisional_status")

    folds = 0
    touched: dict[str, list[str]] = {}   # pk model key → list of gene covariates added
    copied = _duplicate_theta_genes(pgx)
    for key, eff in pgx.items():
        eff = eff or {}
        if eff.get("applies_to") != "pk" or not eff.get("theta"):
            continue
        if eff.get("status") in ("evidence_only", "route_to_review", "rejected"):
            continue
        if not _reliable(key):
            continue
        if key in copied:                       # one table's map copied across several genes
            continue
        target = eff.get("target_parameter_id")
        fam = _PARAM_FAMILY.get(target)
        gene = eff.get("gene")
        for mkey, m in pkd.items():
            targets = [p.get("parameter_id") for p in (m.get("parameters") or [])
                       if p.get("parameter_id") == target
                       or (fam and _PARAM_FAMILY.get(p.get("parameter_id")) == fam)]
            for ppid in targets:
                _append_pgx_eqvar(m, ppid, eff, key,
                                  "genotype-dependent PK covariate (metabolism/transport/"
                                  "formation) → dose-relevant")
                folds += 1
            if targets:
                m.setdefault("covariate_definitions", {})[gene] = {
                    "source": "pgx", "mechanism": eff.get("mechanism"),
                    "phenotype_system": eff.get("phenotype_system"),
                    "target_parameter_id": target, "pgx_key": key}
                touched.setdefault(mkey, []).append(gene)

    if not folds:
        _persist(pdir, PK_INTERPRET_FILE, pkd)
        return 0

    # validate-gated revert: a folded covariate must never drop a PK model from 'extracted'
    after = v2.validate(drug, pkd, force=True)
    reverted = 0
    for mkey in list(touched):
        if _status(base, mkey) == "extracted" and _status(after, mkey) != "extracted":
            _strip_pgx_eqvars(pkd[mkey])
            reverted += 1
            _log(f"[scholarpgx fold] {mkey}: reverted pgx covariate(s) — PK model must stay 'extracted'")
    if reverted:
        v2.validate(drug, pkd, force=True)

    _persist(pdir, PK_INTERPRET_FILE, pkd)
    _log(f"[scholarpgx fold] {drug}: folded {folds} genotype→PK covariate(s) into "
         f"{len(touched)} PK model(s) ({reverted} reverted)")
    return folds


def harvest_poppk_covariates(drug: str, *, cache_suffix: str = "",
                             only_stems: set[str] | None = None) -> dict:
    """Surface a pharmacogene covariate_effect already captured on a popPK model's parameter
    (item #9 — the inverse of fold_pgx_pd_covariates) directly as a scholarpgx PGx record,
    instead of requiring a standalone genotype-stratified table to be located/transcribed for
    the SAME paper. Antiretroviral/immunosuppressant popPK papers (Savic_2012, Kile_2012,
    Foissac_2011...) commonly report the genotype effect as a NONMEM $THETA covariate
    ("CL/F ×1.21 for CYP3A5 expressers") rather than a standalone table — scholarv2.interpret's
    _classify_covariate_label now captures that covariate_effect (pharmacogene-aware); this
    harvests it.

    Deliberately conservative: no reference_category/phenotype map is known from a bare
    covariate_effect (only the fold/fractional value the paper reported), so these records
    never validate to G1/G7 and stay at most 'route_to_review' — a human confirms the sign/
    magnitude convention before it is treated as a real θ. This is a coverage/visibility win
    (the effect is no longer invisible), not a claim of table-extraction-grade reliability.

    Idempotent (strips prior source=='popPK_covariate' records first). Keyed
    '{stem}::{gene}::popcov::{parameter_id}' — a distinct namespace from interpret_pgx's own
    table-derived '{stem}::{gene}::{parameter_id}' keys, so this never overwrites (or is
    overwritten by) a real per-genotype θ extracted from that same paper's own table."""
    pdir = papers_dir(drug)
    pk = _load_cache(pdir, PK_INTERPRET_FILE)
    if not pk:
        return {}
    fname = _sfx(INTERPRET_FILE, cache_suffix)
    results = _load_cache(pdir, fname)
    for k in [k for k, v in results.items()
             if isinstance(v, dict) and v.get("source") == "popPK_covariate"]:
        del results[k]

    _onto = v2._load_ontology()

    def _pname(pid):
        return (_onto["id_row"].get(pid) or {}).get("parameter_name", "")

    ref_genes = _load_pgx_reference().get("genes") or {}
    new: dict = {}
    for stem, m in pk.items():
        if only_stems is not None and stem not in only_stems:
            continue
        if not isinstance(m, dict):
            continue
        # read the pharmacogene covariates off the equation-variable (Q900) rows (each carries
        # covariate/gene + value=θ + appears_in=the structural parameter it modifies)
        for ev in (m.get("parameters") or []):
            if ev.get("parameter_id") != v2.EQVAR_ID:
                continue
            gene_raw = str(ev.get("covariate") or ev.get("gene") or "")
            gm = _PHARMACOGENE_RE.search(gene_raw)
            if not gm:
                continue
            gene = gm.group(0).upper()
            theta_val = _num(ev.get("value"))
            if theta_val is None:
                continue
            gdef = ref_genes.get(gene) or ref_genes.get(gene.upper()) or {}
            mech = "transport" if gdef.get("kind") == "transporter" else "metabolism"
            for pid in (ev.get("appears_in") or []):
                key = f"{stem}::{gene}::popcov::{pid}"
                rec = {
                    "stem": stem, "gene": gene,
                    "target_parameter_id": pid, "target_parameter_name": _pname(pid),
                    "target_parameter_hint": gene_raw,
                    "applies_to": "pk", "mechanism": mech,
                    "form": ev.get("form", "linear_fractional"),
                    "reference_category": ev.get("reference_category") or None,
                    "theta": {"reported": theta_val},
                    "exposure_inverted": False,
                    "phenotype_system": None,
                    "phenotype_map": {"kind": "unresolved"},
                    "combination": "product",
                    "quantitative": True,
                    "attachment_resolved": True,
                    "provenance": {"modality": modality(), "stem": stem, "gene": gene, "popPK_parameter_id": pid,
                                  "popPK_covariate": ev},
                    "status": "route_to_review", "route_to": "pgx_review",
                    "source": "popPK_covariate",
                    "interpretation_flags": [
                        f"surfaced from a popPK model covariate (equation-variable) on {pid} "
                        f"({_pname(pid)}) — no standalone genotype table required (item #9), "
                        f"but the reported value's sign/magnitude convention vs the "
                        f"categorical_fractional norm is unverified — needs review before "
                        f"treating as a confirmed θ"],
                }
                results[key] = rec
                new[key] = rec
    if new:
        _persist(pdir, fname, results)
        _log(f"[scholarpgx popcov] {drug}: {len(new)} popPK-covariate PGx record(s) surfaced "
             f"(route_to_review — pending sign/magnitude confirmation)")
    return new


def _guideline_estimate_records(drug: str) -> dict:
    """Build 'guideline_estimate' PGx records from ClinPGx guideline recommendations —
    a fallback when a paper's genotype-effect table couldn't be located/transcribed
    but the CPIC/DPWG guideline itself states a dose recommendation. Guardrails (all mandatory):
      1. Mechanism-gated: only metabolizer/transporter genes (reference-driven via
         pgx_reference.yaml `kind`, never the LLM's free guess) — target/safety genes skipped.
      2. dose_fraction -> CL inversion assumes linear PK — flagged as an assumption; this
         codebase has no per-drug PK-linearity signal to verify it against.
      3. status is ALWAYS 'guideline_estimate' / source 'guideline_derived' — validate_pgx
         hard-fixes this (never runs the G-check pipeline that could promote to 'extracted').
      4. Provenance = guideline id + source (CPIC/DPWG) + cited PMIDs + verbatim recommendation
         text (never just a bare number).
      5. Phenotype resolved via normalize_phenotype()/the CPIC reference only — unresolved
         stays unresolved (recorded honestly, never guessed)."""
    from pharmacolib.literature.clinpgx_recommendations import (
        collect_clinpgx_recommendations)
    _PHENOTYPE_TOKEN_RE = re.compile(
        r"\b(?:PM|IM|EM|UM|NM|RM)\b|"
        r"(?:poor|intermediate|extensive|normal|ultra[- ]?rapid|rapid)[- ]?metaboliz?er",
        re.IGNORECASE)

    def _extract_phenotype_token(label: str) -> str | None:
        # Guideline phenotype cells are usually "GENE PHENOTYPE" ("CYP2D6 UM"), not a bare
        # controlled-vocabulary token — pull just the phenotype part before normalizing,
        # else normalize_phenotype's exact-string synonym lookup never matches.
        m = _PHENOTYPE_TOKEN_RE.search(str(label or ""))
        return m.group(0) if m else None

    drug_dir = paths.find_drug_dir(slugify(drug))
    ref_genes = _load_pgx_reference().get("genes") or {}
    try:
        recs = collect_clinpgx_recommendations(drug, drug_dir)
    except Exception as e:
        _log(f"[scholarpgx guideline_estimate] {drug}: recommendation parse skipped "
             f"({type(e).__name__}: {e})")
        return {}

    out: dict = {}
    for i, row in enumerate(recs):
        for gene in (row.get("genes") or []):
            gdef = ref_genes.get(gene) or ref_genes.get(str(gene).upper()) or {}
            kind = gdef.get("kind")
            if kind not in ("metabolizer", "transporter"):
                continue                                          # guardrail 1
            mech = "transport" if kind == "transporter" else "metabolism"
            phenotype = normalize_phenotype(                                  # guardrail 5
                _extract_phenotype_token(row["phenotype_label"]) or row["phenotype_label"])
            frac = row.get("dose_fraction")
            theta = {}
            flags = ["guideline-derived estimate, NOT extracted from a per-genotype PK table"]
            if row.get("is_avoid"):
                flags.append("guideline recommends avoid/alternative therapy — not a CL θ")
            elif frac is not None and phenotype is not None:
                theta = {phenotype: round(frac - 1.0, 4)}
                flags.append("dose-fraction → CL inversion assumes linear PK (unverified)")
            elif frac is not None:
                flags.append("phenotype label did not resolve to a controlled phenotype id — "
                             "θ withheld rather than attached to an unresolved category")
            if row.get("magnitude_assumed"):
                flags.append("magnitude assumed (qualitative 'reduce dose' language, no "
                             "percentage given in the guideline)")
            key = f"guideline::{gene}::{row.get('guideline_id')}::{i}"
            out[key] = {
                "gene": gene, "mechanism": mech, "applies_to": "pk",
                "target_parameter_id": "Q22", "target_parameter_name": "CL",
                "form": "categorical_fractional", "reference_category": None,
                "theta": theta,
                "phenotype_system": gdef.get("system"),
                "phenotype_map": ({"kind": "reference", "phenotype": phenotype} if phenotype
                                  else {"kind": "unresolved"}),
                "status": "guideline_estimate",
                "route_to": "safety_context" if row.get("is_avoid") else "pgx_review",
                "source": "guideline_derived",
                "provenance": {"modality": modality(), 
                    "guideline_id": row.get("guideline_id"),
                    "guideline_source": row.get("source"),
                    "cited_pmids": row.get("pmids"),
                    "phenotype_label_verbatim": row["phenotype_label"],
                    "recommendation_text_verbatim": row["recommendation_text"],
                },
                "interpretation_flags": flags,
            }
    return out


def harvest_guideline_estimates(drug: str, interpreted: dict, *, cache_suffix: str = "") -> dict:
    """Merge guideline-estimate records into _interpretpgx.yaml — but ONLY for a gene that has
    no real per-genotype θ already (a table-extracted 'extracted' record always wins; this tier
    fills the residual, never overrides). Idempotent (strips prior source=='guideline_derived'
    records first)."""
    pdir = papers_dir(drug)
    fname = _sfx(INTERPRET_FILE, cache_suffix)
    results = _load_cache(pdir, fname)
    for k in [k for k, v in results.items()
             if isinstance(v, dict) and v.get("source") == "guideline_derived"]:
        del results[k]

    genes_with_real_theta = {
        (v or {}).get("gene") for v in interpreted.values()
        if isinstance(v, dict) and v.get("theta") and v.get("status") == "extracted"
           and v.get("source") not in ("popPK_covariate", "guideline_derived")
    }
    pk_ids, _pd_ids = _existing_param_ids(drug)

    kept: dict = {}
    for key, rec in _guideline_estimate_records(drug).items():
        if rec["gene"] in genes_with_real_theta:
            continue
        attached = _family_attach(rec["target_parameter_id"], pk_ids)
        rec["target_parameter_id"] = attached or rec["target_parameter_id"]
        rec["attachment_resolved"] = attached is not None
        results[key] = rec
        kept[key] = rec
    if kept:
        _persist(pdir, fname, results)
        _log(f"[scholarpgx guideline_estimate] {drug}: {len(kept)} guideline-derived "
             f"estimate(s) added (gene had no extracted θ)")
    return kept


# ── orchestration ──────────────────────────────────────────────────────────────
_STAGES = ["retrieve", "relevance", "screen", "locate", "transcribe", "interpret",
           "validate", "crosscheck"]


def scholarpgx_agent_extract(
    drug: str, *,
    kb_dir: Path = Path("./knowledgebase"),
    backend: str = DEFAULT_BACKEND,
    model: str = DEFAULT_PRIMARY_MODEL,
    secondary_model: str | None = None,
    ollama_url: str = ollama_host(),
    grobid_url: str = GROBID_DEFAULT_URL,
    stages: list[str] | None = None,
    screen_threshold: int = 5,
    cross_check: bool | None = None,
    only_stems: set[str] | None = None,
    force: bool = False,
) -> dict:
    """Full PGx pipeline for one drug. Requires scholarv2 (and scholarpd for target-mechanism
    effects) to have run — a θ attaches to an existing PK/PD parameter. *only_stems* restricts
    the run to the PGx paper set (the pharmacogenomics PubMed query); None = every downloaded
    paper. Returns interpret_pgx records keyed {stem}::{gene}::{parameter_id}."""
    stages = stages or _STAGES
    pdir = papers_dir(drug)
    scoped_paper_run = only_stems is not None
    # item #18: previously a hard DAG abort here — but safety_flags (HLA/MT-RNR1/G6PD/...) and
    # evidence_only/risk_association records never attach to a PK/PD parameter at all (see the
    # safety_allele branch and the `if not theta:` branch in interpret_pgx), so they're fully
    # extractable even when scholarv2 never ran / found nothing for this drug. Only the
    # covariate-θ-attachment path genuinely needs PK_INTERPRET_FILE, and _existing_param_ids()
    # already degrades gracefully (empty sets) when it's missing — warn and continue instead.
    if not (pdir / PK_INTERPRET_FILE).is_file():
        _log(f"[scholarpgx] {drug}: {PK_INTERPRET_FILE} missing — proceeding anyway (safety "
             f"flags / evidence_only / risk_association don't require a PK/PD attachment; "
             f"covariate θ-attachment will simply not resolve)")
    if only_stems is not None:
        _log(f"[scholarpgx] {drug}: {len(only_stems)} PGx paper(s) to model (pharmacogenomics set)")
        if not only_stems:
            return {}

    kw = dict(backend=backend, model=model, ollama_url=ollama_url, grobid_url=grobid_url, force=force)
    if "retrieve" in stages:
        if scoped_paper_run:
            _log(f"[scholarpgx] {drug}: skipped drug-wide retrieve in paper-scoped run")
        else:
            retrieve_pgx(drug)
    relevant = only_stems
    if "relevance" in stages:
        relevant = score_pgx_relevance(drug, threshold=screen_threshold, only_stems=only_stems, **kw)
    if "screen" in stages:
        screened = screen_pgx(drug, only_stems=relevant, **kw)
    else:
        screened = {s for s, r in _load_cache(pdir, SCREEN_FILE).items()
                    if isinstance(r, dict) and r.get("is_pgx") == "yes"}
        if only_stems is not None:
            screened &= only_stems
    located = (locate_pgx(drug, screened, **kw) if "locate" in stages
               else _scope_cache(_load_cache(pdir, LOCATE_FILE), only_stems))
    transcribed = (transcribe_pgx(drug, located, **kw) if "transcribe" in stages
                   else _scope_cache(_load_cache(pdir, TRANSCRIBE_FILE), only_stems))
    interpreted = (interpret_pgx(drug, transcribed, **kw) if "interpret" in stages
                   else _scope_cache(_load_cache(pdir, INTERPRET_FILE), only_stems))
    if only_stems is not None:
        # Keep cache reuse and future stage implementations from widening an explicit paper run.
        interpreted = _scope_cache(interpreted, only_stems)
        transcribed = _scope_cache(transcribed, only_stems)
        located = _scope_cache(located, only_stems)
    if "interpret" in stages:
        pcon = os.environ.get("PK_SCHOLAR_POPPK_COV", "1").strip().lower() not in {
            "0", "false", "no", "off"}
        if pcon and not scoped_paper_run:
            try:
                interpreted.update(harvest_poppk_covariates(drug, only_stems=only_stems))
            except Exception as e:
                _log(f"[scholarpgx] {drug}: popPK-covariate harvest failed "
                     f"({type(e).__name__}: {e})")
        elif pcon:
            _log(f"[scholarpgx] {drug}: skipped drug-wide popPK-covariate harvest in "
                 "paper-scoped run")
        gon = os.environ.get("PK_SCHOLAR_GUIDELINE_EST", "1").strip().lower() not in {
            "0", "false", "no", "off"}
        if gon and not scoped_paper_run:
            try:
                interpreted.update(harvest_guideline_estimates(drug, interpreted))
            except Exception as e:
                _log(f"[scholarpgx] {drug}: guideline-estimate harvest failed "
                     f"({type(e).__name__}: {e})")
        elif gon:
            _log(f"[scholarpgx] {drug}: skipped drug-wide guideline harvest in paper-scoped run")
    validated = validate_pgx(drug, interpreted, force=force) if "validate" in stages else {}

    xon = os.environ.get("PK_SCHOLAR_XCHECK", "1").strip().lower() not in {"0", "false", "no", "off"}
    if "crosscheck" in stages and interpreted and (cross_check or (cross_check is None and xon)):
        try:
            # a different model FAMILY reads it back (v2.secondary_for): qwen is checked
            # by gpt-oss:120b, gpt-oss by qwen3.8:27b-mtp-q8_0
            secondary_model = secondary_model or v2.secondary_for(model, backend=backend)
            second_cross_check_pgx(drug, interpreted, secondary_model=secondary_model,
                                   backend=backend, ollama_url=ollama_url, grobid_url=grobid_url)
        except Exception as e:
            _log(f"[scholarpgx] {drug}: cross-check failed ({type(e).__name__}: {e})")
            _apply_pgx_reliability(interpreted, {})

    # Fold reliable genotype→PD effects onto the drug's PD model(s) as sensitivity covariates
    # (needs scholarpd to have already produced _interpretpd.yaml; validate-gated, primary wins).
    if ("validate" in stages and not scoped_paper_run and interpreted
            and (pdir / PD_INTERPRET_FILE).is_file()):
        fon = os.environ.get("PK_SCHOLAR_FOLD_PD", "1").strip().lower() not in {"0", "false", "no", "off"}
        if fon:
            try:
                fold_pgx_pd_covariates(drug)
            except Exception as e:
                _log(f"[scholarpgx] {drug}: PGx→PD fold failed ({type(e).__name__}: {e})")

    # Fold reliable genotype→PK effects onto the drug's popPK model(s) as covariates (mirrors
    # the PD fold above) — needs scholarv2 to have already produced _interpretv2.yaml, which
    # scholarpgx_agent_extract already hard-requires at entry, so it's always present here.
    if ("validate" in stages and not scoped_paper_run and interpreted
            and (pdir / PK_INTERPRET_FILE).is_file()):
        fkon = os.environ.get("PK_SCHOLAR_FOLD_PK", "1").strip().lower() not in {"0", "false", "no", "off"}
        if fkon:
            try:
                fold_pgx_pk_covariates(drug)
            except Exception as e:
                _log(f"[scholarpgx] {drug}: PGx→PK fold failed ({type(e).__name__}: {e})")
    if "validate" in stages and scoped_paper_run:
        _log(f"[scholarpgx] {drug}: skipped drug-wide PGx→PK/PD folds in paper-scoped audit")

    n_ext = sum(1 for k in interpreted
                if (validated.get(k, {}).get("pgx_validation", {}) or {})
                .get("provisional_status") == "extracted")
    n_safe = sum(1 for m in interpreted.values() if (m or {}).get("mechanism") == "safety_allele")
    _log(f"[scholarpgx] {drug}: {len(interpreted)} PGx effect(s) "
         f"({n_ext} extracted, {n_safe} safety-flag)")
    return interpreted


def main():
    ap = argparse.ArgumentParser(
        description="Pharmacogenomic-effect extraction (sibling of scholarv2/scholarpd).\n"
                    "Targeted audit: --paper STEM --stages screen,locate,transcribe,interpret,validate "
                    "--force (no drug-wide retrieval, guideline harvest, or PK/PD folds).")
    ap.add_argument("drug")
    ap.add_argument("--kb-dir", default=Path("./knowledgebase"), type=Path)
    ap.add_argument("--backend", default=DEFAULT_BACKEND,
                    choices=["ollama", "local", "openai", "einfracz", "anthropic", "claudecli"])
    ap.add_argument("--model", default=DEFAULT_PRIMARY_MODEL)
    ap.add_argument("--secondary-model", default=None,
                    help="cross-check model (default: the other family — see scholarv2.secondary_for)")
    ap.add_argument("--ollama-url",
                    default=ollama_host())
    ap.add_argument("--grobid-url", default=GROBID_DEFAULT_URL)
    ap.add_argument("--stages", default=None, help="comma subset of: " + ",".join(_STAGES))
    ap.add_argument("--paper", action="append", default=None, metavar="STEM",
                    help="restrict to one paper stem (repeatable); no drug-wide retrieval/harvest/folds")
    ap.add_argument("--screen-threshold", type=int, default=5)
    ap.add_argument("--force", action="store_true")
    args = ap.parse_args()
    stages = [s.strip() for s in args.stages.split(",")] if args.stages else None
    res = scholarpgx_agent_extract(
        args.drug, kb_dir=args.kb_dir, backend=args.backend, model=args.model,
        secondary_model=args.secondary_model, ollama_url=args.ollama_url,
        grobid_url=args.grobid_url, stages=stages, screen_threshold=args.screen_threshold,
        force=args.force, only_stems=set(args.paper) if args.paper else None)
    if not res:
        print("No PGx effects were produced.")
        sys.exit(1)
    print(f"Done: {len(res)} PGx effect(s) → papers/{INTERPRET_FILE}")


if __name__ == "__main__":
    main()
