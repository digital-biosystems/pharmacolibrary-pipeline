"""
adme_sites.py — WHERE a drug's absorption / distribution / metabolism / excretion happen
(organ, tissue, cell, enzyme, transporter), and which of those sites two drugs share
(IMPROVEMENTS_2609 "ADME sites", A1 + A2 — the deterministic half; A3, the paper half, is
not here).

Three sources, none of them an LLM:

  1. DrugBank's curated actor lists — the <enzymes>, <transporters>, <carriers> and <targets>
     blocks of the full XML (build_kb strips them from the per-drug slice to keep it small),
     each with the protein, its gene, UniProt id, organism and the drug's role on it
     (substrate / inhibitor / inducer …), plus the <absorption>, <metabolism> and
     <route-of-elimination> prose. harvest_drugbank() streams the 1.9 GB file ONCE for every
     DrugBank id in the KB and caches data/derived/drugbank_adme.json (a few minutes).
  2. ACTOR_SITES — a hand table for the ~70 ADME genes: process, tissue (UBERON), cell type
     (CL). Tissue is a property of the protein, not of the paper, so "CYP2C19 substrate"
     becomes "metabolism · liver · hepatocyte" deterministically, once (A2).
  3. TEXT_SITES — organ / tissue keywords in the DrugBank ADME prose ("renal excretion",
     "first-pass metabolism in the liver", "absorbed from the small intestine"), each tied to
     the process whose paragraph it appears in. Evidence tier `drugbank_text`.

The KB's own PGx records (papers/_interpretpgx.yaml, one gene per record) are a fourth
source when present: evidence tier `paper_pgx`, the gene mapped through the same table.

What it deliberately does NOT do (A6): infer a site from a clearance value. A record with CL
and V says nothing about where; only a named actor, a named organ in the prose, or a paper's
explicit statement counts.

    python -m pharmacolib.adme_sites --harvest              # build the cache
    python -m pharmacolib.adme_sites --drug clopidogrel     # one drug's site table
    python -m pharmacolib.adme_sites --drugs clopidogrel,omeprazole,atorvastatin
"""
from __future__ import annotations

import argparse
import json
import re
import xml.etree.ElementTree as ET
from collections import defaultdict
from pathlib import Path

import yaml

from pharmacolib import paths

DRUGBANK_XML = paths.RAW_INPUTS / "drugbank" / "full database.xml"
CACHE = paths.REPO_ROOT / "data" / "derived" / "drugbank_adme.json"
_NS = "{http://www.drugbank.ca}"

PROCESSES = ("absorption", "distribution", "metabolism", "excretion", "target")

# ── A2: actor → site ──────────────────────────────────────────────────────────────────────
# (process, [(tissue, UBERON), ...], cell type). Tissues are where the protein does its ADME
# job for a systemic drug; a transporter at several barriers lists them all. Sources: the
# FDA/EMA DDI guidance transporter lists, the ITC white papers, and the Human Protein Atlas
# tissue profiles for the CYP/UGT families. Extend freely — it is a table, not a model.
_LIVER = ("liver", "UBERON:0002107")
_GUT = ("small intestine", "UBERON:0002108")
_KIDNEY = ("kidney", "UBERON:0002113")
_BBB = ("blood-brain barrier", "UBERON:0000120")
_BILE = ("bile duct", "UBERON:0002394")
_LUNG = ("lung", "UBERON:0002048")
_BLOOD = ("blood", "UBERON:0000178")
_PLACENTA = ("placenta", "UBERON:0001987")
_SKIN = ("skin", "UBERON:0002097")
_ADRENAL = ("adrenal gland", "UBERON:0002369")
_MUSCLE = ("skeletal muscle", "UBERON:0001134")

# The process an UPTAKE transporter that reads "absorption" in the gut serves elsewhere: at
# the kidney it reabsorbs from the tubule (renal handling, so excretion), in the liver it
# takes the drug up into the hepatocyte (as OATP1B1 does, metabolism), in muscle it moves
# the drug into the tissue (distribution). One process for the whole protein listed OCTN2's
# kidney and muscle under "absorption" on the Sites page.
_UPTAKE_PROCESS = {
    "kidney": "excretion", "liver": "metabolism", "skeletal muscle": "distribution",
}
_BRAIN = ("brain", "UBERON:0000955")
# sex-specific tissues: the /sites anatomogram draws each on its own body (female: placenta,
# mammary gland, ovary; male: testis, prostate gland)
_TESTIS = ("testis", "UBERON:0000473")
_PROSTATE = ("prostate gland", "UBERON:0002367")

ACTOR_SITES: dict[str, dict] = {
    # phase I
    "CYP3A4": {"process": "metabolism", "tissues": [_LIVER, _GUT], "cell": "hepatocyte / enterocyte"},
    "CYP3A5": {"process": "metabolism", "tissues": [_LIVER, _GUT, _KIDNEY], "cell": "hepatocyte / enterocyte"},
    "CYP3A7": {"process": "metabolism", "tissues": [_LIVER], "cell": "fetal hepatocyte"},
    "CYP2D6": {"process": "metabolism", "tissues": [_LIVER, _BRAIN], "cell": "hepatocyte"},
    "CYP2C9": {"process": "metabolism", "tissues": [_LIVER], "cell": "hepatocyte"},
    "CYP2C19": {"process": "metabolism", "tissues": [_LIVER], "cell": "hepatocyte"},
    "CYP2C8": {"process": "metabolism", "tissues": [_LIVER], "cell": "hepatocyte"},
    "CYP2B6": {"process": "metabolism", "tissues": [_LIVER], "cell": "hepatocyte"},
    "CYP1A2": {"process": "metabolism", "tissues": [_LIVER], "cell": "hepatocyte"},
    "CYP1A1": {"process": "metabolism", "tissues": [_LUNG, _GUT], "cell": "epithelial"},
    "CYP1B1": {"process": "metabolism", "tissues": [_LUNG, _SKIN], "cell": "extrahepatic"},
    "CYP2E1": {"process": "metabolism", "tissues": [_LIVER], "cell": "hepatocyte"},
    "CYP2A6": {"process": "metabolism", "tissues": [_LIVER], "cell": "hepatocyte"},
    "CYP2J2": {"process": "metabolism", "tissues": [_GUT, ("heart", "UBERON:0000948")], "cell": "enterocyte / cardiomyocyte"},
    "CYP4F2": {"process": "metabolism", "tissues": [_LIVER, _KIDNEY], "cell": "hepatocyte"},
    "CYP11B1": {"process": "target", "tissues": [_ADRENAL], "cell": "adrenocortical"},
    "CYP19A1": {"process": "target", "tissues": [("adipose tissue", "UBERON:0001013"), ("ovary", "UBERON:0000992"), _TESTIS], "cell": "granulosa / Leydig / adipocyte"},
    "CYP17A1": {"process": "target", "tissues": [_ADRENAL, _TESTIS], "cell": "adrenocortical / Leydig"},
    "SRD5A1": {"process": "target", "tissues": [_PROSTATE, _SKIN, _LIVER], "cell": "5α-reductase type 1"},
    "SRD5A2": {"process": "target", "tissues": [_PROSTATE], "cell": "prostate stroma (5α-reductase type 2)"},
    "AR": {"process": "target", "tissues": [_PROSTATE], "cell": "prostate epithelium (androgen receptor)"},
    "CES1": {"process": "metabolism", "tissues": [_LIVER], "cell": "hepatocyte"},
    "CES2": {"process": "metabolism", "tissues": [_GUT, _LIVER], "cell": "enterocyte"},
    "FMO3": {"process": "metabolism", "tissues": [_LIVER], "cell": "hepatocyte"},
    "MAOA": {"process": "metabolism", "tissues": [_LIVER, _GUT, _BRAIN], "cell": "neuron / hepatocyte"},
    "MAOB": {"process": "metabolism", "tissues": [_BRAIN, ("platelet", "CL:0000233")], "cell": "glia / platelet"},
    "ADH1B": {"process": "metabolism", "tissues": [_LIVER], "cell": "hepatocyte"},
    "ALDH2": {"process": "metabolism", "tissues": [_LIVER], "cell": "hepatocyte (mitochondrial)"},
    "DPYD": {"process": "metabolism", "tissues": [_LIVER, _BLOOD], "cell": "hepatocyte / PBMC"},
    "XDH": {"process": "metabolism", "tissues": [_LIVER, _GUT], "cell": "hepatocyte / enterocyte"},
    "AOX1": {"process": "metabolism", "tissues": [_LIVER], "cell": "hepatocyte"},
    "BCHE": {"process": "metabolism", "tissues": [_BLOOD, _LIVER], "cell": "plasma"},
    "ACHE": {"process": "target", "tissues": [("neuromuscular junction", "UBERON:0011919"), _BLOOD], "cell": "erythrocyte / synapse"},
    "EPHX1": {"process": "metabolism", "tissues": [_LIVER], "cell": "hepatocyte"},
    "NQO1": {"process": "metabolism", "tissues": [_LIVER], "cell": "hepatocyte"},
    "POR": {"process": "metabolism", "tissues": [_LIVER], "cell": "hepatocyte"},
    # phase II
    "UGT1A1": {"process": "metabolism", "tissues": [_LIVER, _GUT], "cell": "hepatocyte"},
    "UGT1A3": {"process": "metabolism", "tissues": [_LIVER], "cell": "hepatocyte"},
    "UGT1A4": {"process": "metabolism", "tissues": [_LIVER], "cell": "hepatocyte"},
    "UGT1A6": {"process": "metabolism", "tissues": [_LIVER, _GUT], "cell": "hepatocyte"},
    "UGT1A9": {"process": "metabolism", "tissues": [_LIVER, _KIDNEY], "cell": "hepatocyte"},
    "UGT2B7": {"process": "metabolism", "tissues": [_LIVER, _KIDNEY, _GUT], "cell": "hepatocyte"},
    "UGT2B15": {"process": "metabolism", "tissues": [_LIVER], "cell": "hepatocyte"},
    "UGT2B17": {"process": "metabolism", "tissues": [_LIVER, _GUT], "cell": "hepatocyte"},
    "SULT1A1": {"process": "metabolism", "tissues": [_LIVER, _GUT], "cell": "hepatocyte"},
    "SULT1E1": {"process": "metabolism", "tissues": [_LIVER], "cell": "hepatocyte"},
    "NAT1": {"process": "metabolism", "tissues": [_LIVER, _BLOOD], "cell": "hepatocyte"},
    "NAT2": {"process": "metabolism", "tissues": [_LIVER, _GUT], "cell": "hepatocyte"},
    "TPMT": {"process": "metabolism", "tissues": [_LIVER, _BLOOD], "cell": "hepatocyte / erythrocyte"},
    "COMT": {"process": "metabolism", "tissues": [_LIVER, _KIDNEY, _BRAIN], "cell": "hepatocyte"},
    "GSTM1": {"process": "metabolism", "tissues": [_LIVER], "cell": "hepatocyte"},
    "GSTP1": {"process": "metabolism", "tissues": [_LIVER, _LUNG], "cell": "hepatocyte"},
    "GSTT1": {"process": "metabolism", "tissues": [_LIVER, _BLOOD], "cell": "hepatocyte"},
    # efflux transporters
    # An efflux pump at several barriers does a different ADME job at each (tissue_process,
    # see _BARRIER_PROCESS): P-gp limits absorption in the gut, keeps the drug out of the
    # brain, placenta and testis, and secretes it into bile and urine. One process for the
    # whole protein put ABCB1's kidney, BBB, placenta and testis cells under "absorption".
    "ABCB1": {"process": "absorption", "tissues": [_GUT, _LIVER, _KIDNEY, _BBB, _PLACENTA, _TESTIS], "cell": "enterocyte apical / canalicular / proximal tubule / blood–testis barrier", "by_tissue": True},
    "ABCG2": {"process": "absorption", "tissues": [_GUT, _LIVER, _BBB, ("mammary gland", "UBERON:0001911"), _TESTIS], "cell": "enterocyte apical / canalicular / blood–testis barrier", "by_tissue": True},
    "ABCC2": {"process": "excretion", "tissues": [_LIVER, _KIDNEY, _GUT], "cell": "canalicular / proximal tubule", "by_tissue": True},
    "ABCC3": {"process": "excretion", "tissues": [_LIVER, _GUT], "cell": "hepatocyte basolateral"},
    "ABCC4": {"process": "excretion", "tissues": [_KIDNEY, _LIVER], "cell": "proximal tubule"},
    "ABCB11": {"process": "excretion", "tissues": [_LIVER], "cell": "canalicular (BSEP)"},
    "ABCC1": {"process": "distribution", "tissues": [_LUNG, _BBB], "cell": "basolateral"},
    # uptake transporters
    "SLCO1B1": {"process": "metabolism", "tissues": [_LIVER], "cell": "hepatocyte sinusoidal (OATP1B1)"},
    "SLCO1B3": {"process": "metabolism", "tissues": [_LIVER], "cell": "hepatocyte sinusoidal (OATP1B3)"},
    "SLCO2B1": {"process": "absorption", "tissues": [_GUT, _LIVER], "cell": "enterocyte apical (OATP2B1)", "tissue_process": _UPTAKE_PROCESS},
    "SLCO1A2": {"process": "absorption", "tissues": [_GUT, _BBB], "cell": "enterocyte / endothelium (OATP1A2)", "by_tissue": True},
    "SLC22A1": {"process": "metabolism", "tissues": [_LIVER], "cell": "hepatocyte sinusoidal (OCT1)"},
    "SLC22A2": {"process": "excretion", "tissues": [_KIDNEY], "cell": "proximal tubule basolateral (OCT2)"},
    "SLC22A3": {"process": "distribution", "tissues": [_LIVER, _MUSCLE, _PLACENTA], "cell": "OCT3"},
    "SLC22A6": {"process": "excretion", "tissues": [_KIDNEY], "cell": "proximal tubule basolateral (OAT1)"},
    "SLC22A8": {"process": "excretion", "tissues": [_KIDNEY], "cell": "proximal tubule basolateral (OAT3)"},
    "SLC22A7": {"process": "metabolism", "tissues": [_LIVER, _KIDNEY], "cell": "OAT2"},
    "SLC22A4": {"process": "absorption", "tissues": [_GUT, _KIDNEY], "cell": "OCTN1", "tissue_process": _UPTAKE_PROCESS},
    "SLC22A5": {"process": "absorption", "tissues": [_GUT, _KIDNEY, _MUSCLE], "cell": "OCTN2", "tissue_process": _UPTAKE_PROCESS},
    "SLC47A1": {"process": "excretion", "tissues": [_KIDNEY, _LIVER], "cell": "proximal tubule apical (MATE1)"},
    "SLC47A2": {"process": "excretion", "tissues": [_KIDNEY], "cell": "proximal tubule apical (MATE2-K)"},
    "SLC15A1": {"process": "absorption", "tissues": [_GUT], "cell": "enterocyte apical (PEPT1)"},
    "SLC15A2": {"process": "excretion", "tissues": [_KIDNEY], "cell": "proximal tubule (PEPT2)"},
    "SLC10A1": {"process": "metabolism", "tissues": [_LIVER], "cell": "hepatocyte sinusoidal (NTCP)"},
    "SLC10A2": {"process": "absorption", "tissues": [("ileum", "UBERON:0002116")], "cell": "enterocyte (ASBT)"},
    "SLC29A1": {"process": "distribution", "tissues": [_BLOOD, _LIVER], "cell": "ENT1"},
    "SLC28A2": {"process": "absorption", "tissues": [_GUT, _KIDNEY], "cell": "CNT2", "tissue_process": _UPTAKE_PROCESS},
    "SLC5A2": {"process": "target", "tissues": [_KIDNEY], "cell": "proximal tubule (SGLT2)"},
    "SLC6A4": {"process": "target", "tissues": [_BRAIN, ("platelet", "CL:0000233")], "cell": "serotonergic neuron"},
    "ALB": {"process": "distribution", "tissues": [_BLOOD], "cell": "plasma (albumin binding)"},
    "ORM1": {"process": "distribution", "tissues": [_BLOOD], "cell": "plasma (α1-acid glycoprotein)"},
    "ORM2": {"process": "distribution", "tissues": [_BLOOD], "cell": "plasma (α1-acid glycoprotein)"},
}

# The process a `by_tissue` transporter serves at each of its tissues: the gut wall limits or
# carries absorption; a blood–tissue barrier (brain, placenta, testis, milk) shapes
# distribution; the canalicular membrane and the proximal tubule excrete. A tissue missing
# here keeps the entry's own process.
_BARRIER_PROCESS = {
    _GUT[0]: "absorption", "ileum": "absorption",
    _BBB[0]: "distribution", _BRAIN[0]: "distribution", _PLACENTA[0]: "distribution",
    _TESTIS[0]: "distribution", "mammary gland": "distribution",
    _LIVER[0]: "excretion", _KIDNEY[0]: "excretion", _BILE[0]: "excretion",
}


def site_process(site: dict | None, tissue: str | None) -> str | None:
    """The ADME process of *site* (an ACTOR_SITES entry) at *tissue*."""
    if not site:
        return None
    if tissue in (site.get("tissue_process") or {}):
        return site["tissue_process"][tissue]
    if site.get("by_tissue") and tissue in _BARRIER_PROCESS:
        return _BARRIER_PROCESS[tissue]
    return site["process"]


# ── text sites: organ words in the ADME prose ─────────────────────────────────────────────
TEXT_SITES: tuple[tuple[str, tuple[str, str]], ...] = (
    (r"\b(hepatic|liver|hepatocyte|first[- ]pass)\b", _LIVER),
    (r"\b(renal|kidney|kidneys|glomerular|tubular|urine|urinary)\b", _KIDNEY),
    (r"\b(bile|biliary|faeces|feces|fecal|faecal)\b", _BILE),
    (r"\b(intestin\w*|gut|enterocyte\w*|duodenum|jejunum|ileum|gastrointestinal|GI tract)\b", _GUT),
    (r"\b(stomach|gastric)\b", ("stomach", "UBERON:0000945")),
    (r"\b(lung|lungs|pulmonary|alveolar|exhal\w*|expired air|breath)\b", _LUNG),
    (r"\b(plasma esterase\w*|blood esterase\w*|serum esterase\w*|erythrocyte\w*|red blood cell\w*)\b", _BLOOD),
    (r"\b(skin|dermal|transdermal|epiderm\w*)\b", _SKIN),
    (r"\b(brain|cerebro\w*|blood[- ]brain barrier|CNS|central nervous system)\b", _BRAIN),
    (r"\b(placenta\w*)\b", _PLACENTA),
    (r"\b(testis|testes|testicular|seminal fluid|semen)\b", _TESTIS),
    # not the indication: 'patients with metastatic prostate cancer' names the disease
    (r"\b(prostat\w*)\b(?!\s+(?:cancer|carcinoma|tumou?r|adenocarcinoma))", _PROSTATE),
    (r"\b(breast milk|milk)\b", ("mammary gland", "UBERON:0001911")),
    (r"\b(muscle|intramuscular)\b", _MUSCLE),
    (r"\b(adipose|fat tissue)\b", ("adipose tissue", "UBERON:0001013")),
)
_TEXT_FIELD_PROCESS = {"absorption": "absorption", "metabolism": "metabolism",
                       "route_of_elimination": "excretion"}


# ── A1: harvest the full XML once ─────────────────────────────────────────────────────────

def _txt(el, tag: str) -> str:
    x = el.find(_NS + tag)
    return (x.text or "").strip() if x is not None and x.text else ""


def _actors(drug_el, kind: str) -> list[dict]:
    out = []
    block = drug_el.find(_NS + kind)
    if block is None:
        return out
    for a in block:
        poly = a.find(_NS + "polypeptide")
        out.append({
            "kind": kind[:-1],                      # enzymes → enzyme
            "name": _txt(a, "name"),
            "gene": _txt(poly, "gene-name") if poly is not None else "",
            "uniprot": poly.get("id") if poly is not None else "",
            "organism": _txt(a, "organism"),
            "actions": [x.text for x in a.iter(_NS + "action") if x.text],
            "known_action": _txt(a, "known-action"),
        })
    return out


def harvest_drugbank(ids: set[str] | None = None, *, xml_path: Path = DRUGBANK_XML,
                     cache: Path = CACHE, force: bool = False) -> dict:
    """{drugbank_id: {name, actors[], text{absorption, metabolism, route_of_elimination}}}
    for every drug in *ids* (default: every DrugBank id in the KB's manifests), streamed
    from the full XML once and cached. A cache that already covers the ids is reused."""
    if ids is None:
        ids = kb_drugbank_ids()
    data: dict = {}
    if cache.is_file() and not force:
        try:
            data = json.loads(cache.read_text(encoding="utf-8"))
        except (OSError, ValueError):
            data = {}
        if ids <= set(data.get("_covered", [])):
            return {k: v for k, v in data.items() if not k.startswith("_")}
    if not xml_path.is_file():
        raise FileNotFoundError(f"DrugBank XML not found: {xml_path} (place the licensed download in the shared raw inputs)")
    want = set(ids) | set(data.get("_covered", []))
    found = {k: v for k, v in data.items() if not k.startswith("_")}
    n = 0
    for _ev, el in ET.iterparse(str(xml_path), events=("end",)):
        if el.tag != _NS + "drug" or el.get("type") is None:
            # a <drug> without a type attribute is a nested mention (inside
            # <drug-interactions>): id + name only, and it would overwrite the real entry
            continue
        pid = el.find(_NS + "drugbank-id")
        if pid is None or pid.text not in want:
            el.clear()
            continue
        did = pid.text
        actors = []
        for kind in ("enzymes", "transporters", "carriers", "targets"):
            actors += _actors(el, kind)
        found[did] = {
            "name": _txt(el, "name"),
            "actors": actors,
            "text": {"absorption": _txt(el, "absorption"), "metabolism": _txt(el, "metabolism"),
                     "route_of_elimination": _txt(el, "route-of-elimination")},
        }
        n += 1
        el.clear()
    cache.parent.mkdir(parents=True, exist_ok=True)
    out = dict(found)
    out["_covered"] = sorted(want)
    cache.write_text(json.dumps(out, ensure_ascii=False), encoding="utf-8")
    print(f"[adme_sites] harvested {n} drug(s) from DrugBank → {cache} ({len(found)} cached)")
    return found


def kb_drugbank_ids() -> set[str]:
    ids = set()
    for d in paths.iter_drug_dirs():
        m = paths.load_manifest(d) or {}
        if m.get("drugbank_id"):
            ids.add(str(m["drugbank_id"]))
    return ids


# ── per drug: the site table ──────────────────────────────────────────────────────────────

_ROLE = {"substrate": "substrate", "inhibitor": "inhibitor", "inducer": "inducer",
         "antagonist": "target", "agonist": "target", "binder": "binder", "ligand": "target",
         "product of": "product", "activator": "activator", "carrier": "carrier",
         "other": "other", "unknown": "unknown"}

# The ADME process an actor row stands for. The hand table's own process wins when it is an
# ADME one (a target that is also a CYP keeps 'metabolism'); otherwise the kind or the role
# says it (an enzyme, or a PGx 'metabolism'/'formation' gene → metabolism; a transporter,
# carrier or PGx 'transport' gene → distribution). A drug target, a safety allele (HLA-B)
# or an unknown role has NO ADME process — None, rendered '—' — instead of a guessed
# 'distribution' or the role repeated as a process. docs/assets/js/pk-sites.js processOf()
# is the same rule.
_KIND_PROCESS = {"enzyme": "metabolism", "transporter": "distribution", "carrier": "distribution"}
_ROLE_PROCESS = {"metabolism": "metabolism", "formation": "metabolism", "transport": "distribution"}


def actor_process(gene: str, kind: str | None, role: str | None,
                  tissue: str | None = None) -> str | None:
    site = ACTOR_SITES.get(gene or "")
    if site and site["process"] != "target":
        return site_process(site, tissue)
    if kind == "target" or (site and site["process"] == "target"):
        return None
    return _KIND_PROCESS.get(kind or "") or _ROLE_PROCESS.get(role or "")


# The keyword table above cannot tell a site from a mention: "Hepatic impairment does not
# appear to affect the clearance" made the liver a semaglutide excretion site, while "3.2 % was
# found to be exhaled" (lungs) matched nothing. pharmacolib.adme_text_llm has an LLM
# read each paragraph once and name the sites it STATES, from the same tissue list; its answers
# are cached here, keyed by (process, paragraph), so the docs build stays offline and
# deterministic. A paragraph the LLM has not read keeps the keyword match.
TEXT_SITES_LLM = paths.REPO_ROOT / "data" / "adme" / "text_sites_llm.json"
TEXT_TISSUES: dict[str, str] = {t: u for _rx, (t, u) in TEXT_SITES}
_llm_cache: dict | None = None


def text_key(text: str, process: str) -> str:
    import hashlib
    flat = re.sub(r"\s+", " ", text).strip()
    return hashlib.sha1(f"{process}\n{flat}".encode()).hexdigest()


def text_sites_llm_cache(reload: bool = False) -> dict:
    global _llm_cache
    if _llm_cache is None or reload:
        try:
            _llm_cache = json.loads(TEXT_SITES_LLM.read_text(encoding="utf-8"))
        except (OSError, ValueError):
            _llm_cache = {}
    return _llm_cache


def text_sites_regex(text: str, process: str) -> list[dict]:
    """Organ keywords in one ADME paragraph → [{process, tissue, uberon, quote}]."""
    out = []
    if not text:
        return out
    for rx, (tissue, uberon) in TEXT_SITES:
        m = re.search(rx, text, re.I)
        if m:
            lo, hi = max(0, m.start() - 60), min(len(text), m.end() + 60)
            out.append({"process": process, "tissue": tissue, "uberon": uberon,
                        "quote": re.sub(r"\s+", " ", text[lo:hi]).strip()})
    return out


def text_sites(text: str, process: str) -> list[dict]:
    """The sites one ADME paragraph states → [{process, tissue, uberon, quote}]: the LLM's
    reading when cached (adme_text_llm), else the keyword match."""
    if not text:
        return []
    hit = text_sites_llm_cache().get(text_key(text, process))
    if hit is None:
        return text_sites_regex(text, process)
    return [{"process": process, "tissue": x["tissue"], "uberon": TEXT_TISSUES.get(x["tissue"]),
             "quote": x.get("quote") or ""} for x in hit.get("sites") or []
            if x.get("tissue") in TEXT_TISSUES]


def published(harvest: dict) -> dict:
    """The part of a DrugBank harvest a build may publish: all of it in the local build, none
    of it in the public one (pharmacolib.publish_profile). Pass the result as harvest= to
    drug_sites() and the matrices: an empty harvest leaves only the paper-derived PGx rows."""
    from pharmacolib import publish_profile as pp
    return harvest if pp.drugbank_allowed() else {}


def drug_sites(drug: str, *, harvest: dict | None = None) -> list[dict]:
    """Every (process, tissue, actor, role, evidence) row for one KB drug.

    evidence ∈ drugbank_actor (curated actor + hand table), drugbank_text (organ word in
    the ADME prose), paper_pgx (a gene the KB's PGx records name), and in the public build
    fda_ddi / chembl_metabolism / chembl_mechanism (pharmacolib.open_actors, which replaces
    DrugBank's actors there). Actors the hand table does not know keep tissue None — still a
    row, so the matrix can show "CYP-something substrate, site unmapped" rather than
    nothing."""
    d = paths.find_drug_dir(drug)
    if d is None:
        return []
    m = paths.load_manifest(d) or {}
    did = str(m.get("drugbank_id") or "")
    rows: list[dict] = []
    # the openly licensed actors, which stand in for DrugBank's lists in the public build
    from pharmacolib import open_actors
    rows += open_actors.drug_rows(d.name[len("drug_"):] if d.name.startswith("drug_") else d.name)
    h = harvest if harvest is not None else harvest_drugbank({did} if did else set())
    rec = h.get(did) if did else None
    if rec:
        for a in rec["actors"]:
            if a.get("organism") and a["organism"].lower() not in ("humans", "human", ""):
                continue                              # a bacterial target is not an ADME site
            gene = a.get("gene") or ""
            site = ACTOR_SITES.get(gene)
            roles = [_ROLE.get(x.lower(), x.lower()) for x in (a.get("actions") or [])] or ["unknown"]
            tissues = site["tissues"] if site else [(None, None)]
            for tissue, uberon in tissues:
                for role in roles:
                    rows.append({"drug": drug, "process": actor_process(gene, a["kind"], role, tissue), "tissue": tissue, "uberon": uberon,
                                 "cell": site["cell"] if site else None, "actor": gene or a["name"],
                                 "actor_kind": a["kind"], "uniprot": a.get("uniprot"), "role": role,
                                 "evidence": "drugbank_actor"})
        for field, process in _TEXT_FIELD_PROCESS.items():
            for t in text_sites(rec["text"].get(field, ""), process):
                rows.append({"drug": drug, "process": process, "tissue": t["tissue"], "uberon": t["uberon"],
                             "cell": None, "actor": None, "actor_kind": None, "uniprot": None, "role": None,
                             "evidence": "drugbank_text", "quote": t["quote"]})
    # the KB's own PGx records: gene → the same table
    f = d / "papers" / "_interpretpgx.yaml"
    if f.is_file():
        try:
            recs = yaml.safe_load(f.read_text(encoding="utf-8")) or {}
        except Exception:
            recs = {}
        seen = set()
        for key, r in recs.items():
            if not isinstance(r, dict):
                continue
            gene = str(r.get("gene") or (key.split("::")[1] if "::" in key else "")).upper()
            if not gene or gene in seen:
                continue
            seen.add(gene)
            site = ACTOR_SITES.get(gene)
            for tissue, uberon in (site["tissues"] if site else [(None, None)]):
                rows.append({"drug": drug, "process": actor_process(gene, "pgx_gene", str(r.get("mechanism") or ""), tissue),
                             "tissue": tissue, "uberon": uberon, "cell": (site or {}).get("cell"),
                             "actor": gene, "actor_kind": "pgx_gene", "uniprot": None,
                             "role": str(r.get("mechanism") or "pgx"), "evidence": "paper_pgx",
                             "stem": key.split("::")[0]})
    return rows


# ── across drugs: matrices ────────────────────────────────────────────────────────────────

EVIDENCE_WEIGHT = {"drugbank_actor": 3, "fda_ddi": 3, "paper_pgx": 2, "chembl_metabolism": 2,
                   "drugbank_text": 1, "chembl_mechanism": 1}

# how the section's lead sentence names each tier
EVIDENCE_SOURCE = {"drugbank_actor": "DrugBank molecular actors",
                   "fda_ddi": "the FDA's drug-interaction tables",
                   "paper_pgx": "paper-derived PGx genes",
                   "chembl_metabolism": "ChEMBL metabolism data",
                   "chembl_mechanism": "ChEMBL drug mechanisms",
                   "drugbank_text": "DrugBank's ADME text"}


def sources_sentence(evidences) -> str:
    """'the FDA's drug-interaction tables, ChEMBL metabolism data and paper-derived PGx genes'
    — the sources behind a drug's rows, strongest first, each named once."""
    names: list[str] = []
    for e in evidences:
        n = EVIDENCE_SOURCE.get(e)
        if n and n not in names:
            names.append(n)
    if len(names) > 1:
        return ", ".join(names[:-1]) + " and " + names[-1]
    return names[0] if names else ""


# what the site's evidence column says for each tier
EVIDENCE_LABEL = {"drugbank_actor": "DrugBank actor", "fda_ddi": "FDA table",
                  "paper_pgx": "PGx paper", "chembl_metabolism": "ChEMBL metabolism",
                  "drugbank_text": "DrugBank ADME", "chembl_mechanism": "ChEMBL mechanism"}


def tissue_matrix(drugs: list[str], *, harvest: dict | None = None, processes=PROCESSES):
    """DataFrame drugs × (process, tissue) with the strongest evidence weight in each cell
    (3 curated actor, 2 paper PGx gene, 1 prose mention, 0 none)."""
    import pandas as pd
    h = harvest if harvest is not None else harvest_drugbank(_ids_of(drugs))
    cells: dict = defaultdict(int)
    for drug in drugs:
        for r in drug_sites(drug, harvest=h):
            if r["tissue"] and r["process"] in processes:
                k = (drug, r["process"], r["tissue"])
                cells[k] = max(cells[k], EVIDENCE_WEIGHT.get(r["evidence"], 1))
    cols = sorted({(p, t) for (_, p, t) in cells}, key=lambda x: (processes.index(x[0]) if x[0] in processes else 99, x[1]))
    df = pd.DataFrame(0, index=drugs, columns=pd.MultiIndex.from_tuples(cols, names=["process", "tissue"]) if cols else [])
    for (drug, p, t), w in cells.items():
        df.loc[drug, (p, t)] = w
    return df


# evidence whose role (substrate / inhibitor / inducer) is a curated drug-to-actor statement:
# DrugBank's lists in a local build; in the public one the FDA tables, ChEMBL, and the FDA's
# own product labels, whether a pattern or a model read the sentence. paper_pgx names a gene
# without such a role, so it cannot make a DDI candidate.
_ACTOR_EVIDENCE = ("drugbank_actor", "fda_ddi", "chembl_metabolism", "chembl_mechanism",
                   "chembl_activity", "clinpgx_pk", "rxclass",
                   "openfda_label", "openfda_label_llm")


def shared_actors(drugs: list[str], *, harvest: dict | None = None) -> list[dict]:
    """Every actor two of the drugs share, with both roles — the DDI candidates. A row is a
    'ddi_candidate' when one drug is a substrate and the other an inhibitor or inducer of
    the same actor; 'shared_substrate' when both are substrates (competition); else
    'shared'."""
    h = harvest if harvest is not None else harvest_drugbank(_ids_of(drugs))
    by_actor: dict = defaultdict(dict)
    for drug in drugs:
        for r in drug_sites(drug, harvest=h):
            if r["actor"] and r["evidence"] in _ACTOR_EVIDENCE:
                by_actor[r["actor"]].setdefault(drug, set()).add(r["role"])
    out = []
    for actor, per_drug in by_actor.items():
        ds = sorted(per_drug)
        for i in range(len(ds)):
            for j in range(i + 1, len(ds)):
                a, b = ds[i], ds[j]
                ra, rb = per_drug[a], per_drug[b]
                site = ACTOR_SITES.get(actor) or {}
                kind = "shared"
                if ("substrate" in ra and (rb & {"inhibitor", "inducer"})) or \
                   ("substrate" in rb and (ra & {"inhibitor", "inducer"})):
                    kind = "ddi_candidate"
                elif "substrate" in ra and "substrate" in rb:
                    kind = "shared_substrate"
                out.append({"actor": actor, "drug_a": a, "roles_a": sorted(ra), "drug_b": b,
                            "roles_b": sorted(rb), "kind": kind,
                            "process": site.get("process"),
                            "tissues": [t for t, _ in site.get("tissues", [])]})
    return out


def affected_tissues(drugs: list[str], *, harvest: dict | None = None):
    """DataFrame (perpetrator, victim) → tissues where the victim's absorption / metabolism /
    excretion actor is inhibited or induced by the perpetrator — 'which tissues can be
    theoretically affected' when the two are co-administered."""
    import pandas as pd
    rows = []
    for s in shared_actors(drugs, harvest=harvest):
        if s["kind"] != "ddi_candidate":
            continue
        for perp, victim, rp, rv in ((s["drug_a"], s["drug_b"], s["roles_a"], s["roles_b"]),
                                     (s["drug_b"], s["drug_a"], s["roles_b"], s["roles_a"])):
            if "substrate" in rv and (set(rp) & {"inhibitor", "inducer"}):
                site = ACTOR_SITES.get(s["actor"])
                for t in s["tissues"] or [None]:
                    rows.append({"perpetrator": perp, "victim": victim, "actor": s["actor"],
                                 "effect": "/".join(sorted(set(rp) & {"inhibitor", "inducer"})),
                                 "process": site_process(site, t) or s["process"], "tissue": t})
    return pd.DataFrame(rows, columns=["perpetrator", "victim", "actor", "effect", "process", "tissue"])


def _ids_of(drugs: list[str]) -> set[str]:
    ids = set()
    for drug in drugs:
        d = paths.find_drug_dir(drug)
        m = paths.load_manifest(d) if d else None
        if m and m.get("drugbank_id"):
            ids.add(str(m["drugbank_id"]))
    return ids


def main() -> None:
    ap = argparse.ArgumentParser(description="ADME sites per drug (DrugBank actors + tissue table).")
    ap.add_argument("--harvest", action="store_true", help="stream the full DrugBank XML for every KB id")
    ap.add_argument("--force", action="store_true")
    ap.add_argument("--drug")
    ap.add_argument("--drugs", help="comma-separated: the shared-actor / affected-tissue tables")
    args = ap.parse_args()
    if args.harvest:
        harvest_drugbank(force=args.force)
    if args.drug:
        for r in drug_sites(args.drug):
            print(f"  {r['process']:<12} {str(r['tissue']):<22} {str(r['actor']):<10} {str(r['role']):<10} {r['evidence']}")
    if args.drugs:
        ds = [x.strip() for x in args.drugs.split(",") if x.strip()]
        print(tissue_matrix(ds).to_string())
        for s in shared_actors(ds):
            print(f"  {s['kind']:<17} {s['actor']:<9} {s['drug_a']} {s['roles_a']} ↔ {s['drug_b']} {s['roles_b']}  {s['tissues']}")
        print(affected_tissues(ds).to_string())


if __name__ == "__main__":
    main()
