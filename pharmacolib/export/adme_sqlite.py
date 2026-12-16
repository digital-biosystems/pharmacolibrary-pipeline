"""
export/adme_sqlite.py — the ADME-sites database the docs site's /sites page queries in the
browser (IMPROVEMENTS_2609 "ADME sites", A5 — the on-demand heat-map).

A second, small static SQLite file beside the query database (export.sqlite): the query DB
holds the 682 drugs with pipeline results; a site comparison should be able to combine ANY
drug in the KB, so this one carries every KB drug with a curated actor, an ADME paragraph or a record (~9k), its
curated ADME actors, the actor → tissue table and the prose keyword hits. sql.js loads it
only on the /sites page (the way /query loads the other), nothing is sent anywhere.

    adme_drug     slug, generic_name, drugbank_id, atc_codes, has_records
    adme_synonym  drug_slug, name                     (the picker's autocomplete)
    adme_actor    drug_slug, gene, uniprot, kind, role, evidence, source, page, doi
                  evidence: drugbank_actor (local build only) | fda_ddi |
                  chembl_metabolism | chembl_mechanism | openfda_label |
                  openfda_label_llm | paper_pgx | clinpgx_annotation |
                  clinpgx_label | clinpgx_relation ; source: 'drugbank' | the FDA table and
                  setting | the ChEMBL release | the label's setting, and for
                  openfda_label_llm the model that read the sentence and whether it inferred
                  the role from an interaction study | the PGx stem | the ClinPGx level /
                  regulator / evidence kinds; url = the ClinPGx, FDA, openFDA or ChEMBL page;
                  for paper_pgx, page = the record's page on the site (drugs/drug_x/pgx_….md,
                  the same id docs.build gives it) and doi = the paper's, so the table view
                  can link the gene to the paper it came from
    adme_site     gene, process, tissue, uberon, cell (pharmacolib.adme_sites.ACTOR_SITES)
    adme_text     drug_slug, process, tissue, uberon, quote
    adme_meta     key, value                          (harvest date, counts)
    adme_phenotype      gene, code, label, activity, kind   the phenotypes a reader can pick
                        (pharmacolib.pgx_phenotypes: UM/RM/NM/IM/PM, activity +2…−2;
                        a target/safety gene's guideline labels with activity NULL)
    adme_pgx_guideline  drug_slug, gene, code, label, source, guideline_id, recommendation, avoid
                        one row per guideline phenotype (literature.clinpgx_recommendations)
    adme_pgx_effect     drug_slug, gene, code, parameter, form, theta, stem, page, doi
                        a paper's per-phenotype effect (a KB PGx record's θ; guideline-derived
                        estimates excluded — the guideline row already says it)
    adme_pgx_relation   drug_slug, gene, relation   'formation' (the gene makes the active
                        metabolite) | 'clearance', from the KB's PGx records' mechanism

Deterministic: rows are inserted in sorted order, so the same inputs give the same bytes,
and build() byte-compares before writing. Same publish shape as the query DB — a hashed
filename plus data/adme-latest.json as the stable pointer (docs.build_set).

    python -m pharmacolib.export.adme_sqlite --out build/adme.sqlite
"""
from __future__ import annotations

import argparse
import json
import re
import sqlite3
import tempfile
from pathlib import Path

import yaml

from pharmacolib import paths
from pharmacolib import adme_sites as adme
from pharmacolib import open_actors
from pharmacolib import pgx_phenotypes as pgxp

SCHEMA = """
CREATE TABLE adme_drug (
  slug          TEXT PRIMARY KEY,
  generic_name  TEXT NOT NULL,
  drugbank_id   TEXT,
  atc_codes     TEXT,
  has_records   INTEGER NOT NULL DEFAULT 0
);
CREATE TABLE adme_synonym (
  drug_slug TEXT NOT NULL REFERENCES adme_drug(slug),
  name      TEXT NOT NULL
);
CREATE TABLE adme_actor (
  drug_slug TEXT NOT NULL REFERENCES adme_drug(slug),
  gene      TEXT NOT NULL,
  uniprot   TEXT,
  kind      TEXT,
  role      TEXT NOT NULL,
  evidence  TEXT NOT NULL,
  source    TEXT,
  page      TEXT,
  doi       TEXT,
  url       TEXT
);
CREATE TABLE adme_site (
  gene    TEXT NOT NULL,
  process TEXT NOT NULL,
  tissue  TEXT NOT NULL,
  uberon  TEXT,
  cell    TEXT
);
CREATE TABLE adme_text (
  drug_slug TEXT NOT NULL REFERENCES adme_drug(slug),
  process   TEXT NOT NULL,
  tissue    TEXT NOT NULL,
  uberon    TEXT,
  quote     TEXT
);
CREATE TABLE adme_meta (key TEXT PRIMARY KEY, value TEXT);
CREATE TABLE adme_phenotype (
  gene     TEXT NOT NULL,
  code     TEXT NOT NULL,
  label    TEXT NOT NULL,
  activity INTEGER,
  kind     TEXT
);
CREATE TABLE adme_pgx_guideline (
  drug_slug      TEXT NOT NULL,
  gene           TEXT NOT NULL,
  code           TEXT NOT NULL,
  label          TEXT,
  source         TEXT,
  guideline_id   TEXT,
  recommendation TEXT,
  avoid          INTEGER NOT NULL DEFAULT 0
);
CREATE TABLE adme_pgx_effect (
  drug_slug TEXT NOT NULL,
  gene      TEXT NOT NULL,
  code      TEXT NOT NULL,
  parameter TEXT,
  form      TEXT,
  theta     REAL,
  stem      TEXT,
  page      TEXT,
  doi       TEXT
);
CREATE TABLE adme_pgx_relation (
  drug_slug TEXT NOT NULL,
  gene      TEXT NOT NULL,
  relation  TEXT NOT NULL
);
CREATE INDEX ix_pgxg_drug ON adme_pgx_guideline(drug_slug);
CREATE INDEX ix_pgxe_drug ON adme_pgx_effect(drug_slug);
CREATE INDEX ix_actor_drug ON adme_actor(drug_slug);
CREATE INDEX ix_text_drug ON adme_text(drug_slug);
"""

_ROLE = adme._ROLE


def slug_dir(d: Path) -> str:
    """The drug's page directory on the site: drugs/<dir name> (docs.build._page_dir)."""
    return f"drugs/{d.name}"


def _paper_doi(d: Path, stem: str) -> str | None:
    f = d / "papers" / f"{stem}_metadata.yaml"
    if not f.is_file():
        return None
    try:
        m = yaml.safe_load(f.read_text(encoding="utf-8")) or {}
    except Exception:
        return None
    doi = str(m.get("doi") or "").strip()
    return doi or None


# a guideline row that describes the gene ACTIVATING the drug (clopidogrel: "reduced
# clopidogrel active metabolite formation"; tamoxifen: "conversion of tamoxifen to the active
# metabolite endoxifen"; codeine: "morphine formation")
# — explicit activation wording only: a bare 'active metabolite' also appears where the gene
# INACTIVATES (DPYD / TPMT: "exposure to active metabolites"; UGT1A1: SN-38 glucuronidation)
_ACTIVATION = re.compile(r"active metabolite (?:formation|production)|conversion of \w+ (?:in)?to (?:the )?"
                         r"(?:active|morphine|endoxifen|O-desmethyl)|morphine formation|"
                         r"formation of (?:the )?active", re.I)
# (not a bare 'prodrug': DPYD's text says "5-fluorouracil prodrug-based regimens" of the
# drug it INACTIVATES)


def _guideline_gene_labels(other_labels: dict) -> set:
    """Every gene named by a ClinPGx guideline annotation; the phenotype labels of its tables
    that are off the activity axis are added to *other_labels* (gene → {(code, label)})."""
    import glob as _glob
    from pharmacolib.literature.clinpgx_recommendations import (
        GUIDELINE_DIR, _parse_recommendation_rows)
    genes: set = set()
    for fp in sorted(_glob.glob(str(GUIDELINE_DIR / "*.json"))):
        try:
            g = (json.loads(Path(fp).read_text(encoding="utf-8")) or {}).get("guideline") or {}
        except (OSError, ValueError):
            continue
        gs = [str(x.get("symbol")).upper() for x in (g.get("relatedGenes") or []) if x.get("symbol")]
        genes.update(gs)
        for r in _parse_recommendation_rows(((g.get("textMarkdown") or {}).get("html")) or ""):
            label = re.sub(r"\s+[a-z]$", "", str(r.get("phenotype_label") or "").strip())
            named = [x for x in gs if re.match(rf"{re.escape(x)}\b", label, re.I)]
            for gene in named or gs:
                if pgxp.code_for(gene, label):
                    continue                      # on the axis: the axis codes cover it
                code = re.sub(rf"^{re.escape(gene)}\s*", "", label, flags=re.I) or label
                other_labels.setdefault(gene, set()).add((code, label))
    return genes


def _guideline_rows(drug: str, d: Path) -> list[tuple]:
    """(gene, code, label, source, guideline_id, recommendation, avoid) per guideline
    phenotype row. A label off the activity axis ('HLA-B*57:01 positive') is its own code."""
    from pharmacolib.literature.clinpgx_recommendations import (
        collect_clinpgx_recommendations)
    try:
        rows = collect_clinpgx_recommendations(drug, d, keep_all=True)
    except Exception:
        return []
    out, seen = [], set()
    for r in rows:
        label = re.sub(r"\s+[a-z]$", "", str(r.get("phenotype_label") or "").strip())  # footnote mark
        cells = [c.strip() for c in str(r.get("recommendation_text") or "").split(" | ")]
        # a table row's first cell is its phenotype label; a general row (no table) is all text
        text = (" | ".join(c for c in cells[1:] if c) if label else " ".join(cells))[:900]
        genes = [str(g).upper() for g in (r.get("genes") or [])]
        # a multi-gene guideline (sertraline: CYP2B6 + CYP2C19) prints each row under the gene
        # it is about — 'CYP2C19 Poor Metabolizer' is not a CYP2B6 phenotype
        named = [g for g in genes if re.match(rf"{re.escape(g)}\b", label, re.I)]
        for gene in named or genes:
            # the activity axis (incl. the gene's genotype / diplotype tables), else the label
            # itself (a target / safety gene's 'HLA-B*57:01 positive'); '*' for a guideline
            # with no phenotype table — its general recommendation, shown for any non-normal
            # phenotype of the gene
            if not label:
                code = "*"
            else:
                code = (pgxp.code_for(gene, label)
                        or re.sub(rf"^{re.escape(gene)}\s*", "", label, flags=re.I) or label)
            k = (gene, code, label, r.get("guideline_id"))
            if k in seen:
                continue
            seen.add(k)
            out.append((gene, code, label, r.get("source"), r.get("guideline_id"), text,
                        int(bool(r.get("is_avoid")))))
    return out


def _picker_worthy(name: str, generic: str) -> bool:
    """A synonym worth autocompleting: short, mostly letters, not the generic name with a
    salt or brand suffix, no IUPAC punctuation."""
    n = name.strip()
    if not n or len(n) > 28 or len(n) < 3:
        return False
    if any(ch in n for ch in "()[],;:/=") or sum(c.isdigit() for c in n) > 2:
        return False
    if generic.lower() in n.lower():
        return False
    return sum(c.isalpha() or c in " -" for c in n) >= len(n) - 1


# ── ClinPGx evidence (knowledgebase/inputs/clinpgx) ────────────────────────────────────────
# Three ClinPGx exports become evidence rows beside DrugBank's actors and the KB's paper PGx:
#   clinpgx_annotation  clinical annotations at level 1A–2B (CLINPGX_LEVELS); the role is the
#                       phenotype category — metabolism/PK, efficacy, toxicity, dosage
#   clinpgx_label       a regulator's label names the gene; the role is the testing level
#   clinpgx_relation    a gene–drug relationship ClinPGx calls 'associated', kept only when
#                       backed by more than single variant studies (summary/clinical/label/
#                       guideline annotations, pathways, multilink) — 7.5k of 13k pairs
# relationships match the drug by its PharmGKB id (manifest pharmgkb_ids); annotations and
# labels carry names only, matched to the generic name or a synonym.
CLINPGX = paths.RAW_INPUTS / "clinpgx"
CLINPGX_LEVELS = ("1A", "1B", "2A", "2B")
_REL_STRONG = {"SummaryAnnotation", "ClinicalAnnotation", "LabelAnnotation",
               "GuidelineAnnotation", "Pathway", "MultilinkAnnotation"}
_CAT_ROLE = {"metabolism/pk": "metabolism/PK", "efficacy": "efficacy", "toxicity": "toxicity",
             "dosage": "dosage", "pd": "PD", "other": "other"}


def _tsv(path: Path) -> list[dict]:
    import csv
    import sys
    csv.field_size_limit(sys.maxsize)
    if not path.is_file():
        return []
    with path.open(encoding="utf-8", newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def clinpgx_evidence(name_slug: dict, pa_slug: dict) -> dict:
    """{slug: [(gene, role, evidence, source, url)]} from the three ClinPGx exports, deduped
    and sorted. *name_slug*: lower-cased generic name / synonym → slug; *pa_slug*: PharmGKB
    chemical id → slug."""
    agg: dict = {}                     # (slug, gene, role, ev) → {"src": set, "urls": [...]}

    def add(slug, gene, role, ev, source, url):
        if slug and gene:
            e = agg.setdefault((slug, gene.upper(), role, ev), {"src": set(), "urls": [], "n": 0})
            e["src"].add(source)
            e["n"] += 1
            if url and url not in e["urls"]:
                e["urls"].append(url)

    def names(cell):
        return [x.strip().lower() for x in re.split(r"[;,]", cell or "") if x.strip()]

    for r in _tsv(CLINPGX / "clinicalAnnotations" / "clinical_annotations.tsv"):
        lvl = (r.get("Level of Evidence") or "").strip()
        if lvl not in CLINPGX_LEVELS:
            continue
        cats = [c.strip().lower() for c in (r.get("Phenotype Category") or "").split(";") if c.strip()]
        for drug in names(r.get("Drug(s)")):
            for gene in [g.strip() for g in (r.get("Gene") or "").split(";") if g.strip()]:
                for c in cats or ["other"]:
                    add(name_slug.get(drug), gene, _CAT_ROLE.get(c, c), "clinpgx_annotation",
                        f"level {lvl}", r.get("URL") or None)
    for r in _tsv(CLINPGX / "drugLabels" / "drugLabels.tsv"):
        level = (r.get("Testing Level") or "").strip().lower() or "label mention"
        url = f"https://www.clinpgx.org/labelAnnotation/{r.get('PharmGKB ID')}" if r.get("PharmGKB ID") else None
        for drug in names(r.get("Chemicals")):
            for gene in [g.strip() for g in (r.get("Genes") or "").split(";") if g.strip()]:
                add(name_slug.get(drug), gene, level, "clinpgx_label",
                    f"{(r.get('Source') or '').strip()} label", url)
    for r in _tsv(CLINPGX / "relationships" / "relationships.tsv"):
        if (r.get("Association") or "") != "associated":
            continue
        t1, t2 = r.get("Entity1_type"), r.get("Entity2_type")
        if {t1, t2} != {"Gene", "Chemical"}:
            continue
        ev = {e.strip() for e in (r.get("Evidence") or "").split(",") if e.strip()}
        if not ev & _REL_STRONG:
            continue
        gene, chem = ((r["Entity1_name"], r["Entity2_id"]) if t1 == "Gene"
                      else (r["Entity2_name"], r["Entity1_id"]))
        gid = r["Entity1_id"] if t1 == "Gene" else r["Entity2_id"]
        add(pa_slug.get(chem), gene, "associated" + (" (PD)" if r.get("PD") else ""),
            "clinpgx_relation", ", ".join(sorted(ev & _REL_STRONG)),
            f"https://www.clinpgx.org/gene/{gid}")
    # one row per (gene, role, evidence kind): the best annotation level and how many, the
    # regulators named together, the first ClinPGx page as the link
    out: dict = {}
    for (slug, gene, role, ev), e in sorted(agg.items()):
        src = sorted(e["src"])
        if ev == "clinpgx_annotation":
            best = min(src)                                   # '1A' < '1B' < '2A' < '2B'
            source = best + (f" · {e['n']} annotations" if e["n"] > 1 else "")
            url = next((u for u in e["urls"]), None)
        elif ev == "clinpgx_label":
            source = ", ".join(x.replace(" label", "") for x in src) + " label"
            url = e["urls"][0] if e["urls"] else None
        else:
            source, url = "; ".join(src), (e["urls"][0] if e["urls"] else None)
        out.setdefault(slug, []).append((gene, role, ev, source, url))
    return out


def build(out_path: Path, *, harvest: dict | None = None) -> dict:
    """Write the database. Returns counts + 'changed'."""
    from pharmacolib import publish_profile as pp
    h = harvest if harvest is not None else adme.harvest_drugbank()
    # the public build carries no DrugBank actor or ADME-text row, and no DrugBank product
    # names among the picker's synonyms (publish_profile)
    h = adme.published(h)
    name_keys = ("synonyms", "brands") if pp.drugbank_allowed() else ("synonyms",)
    tmp = Path(tempfile.mkdtemp()) / "adme.sqlite"
    conn = sqlite3.connect(tmp)
    conn.execute("PRAGMA page_size = 4096")
    conn.executescript(SCHEMA)
    st = {"drugs": 0, "actors": 0, "text": 0, "synonyms": 0, "sites": 0,
          "pgx_guidelines": 0, "pgx_effects": 0}
    pgx_genes: set = set()
    other_labels: dict = {}

    for gene in sorted(adme.ACTOR_SITES):
        site = adme.ACTOR_SITES[gene]
        for tissue, uberon in site["tissues"]:
            conn.execute("INSERT INTO adme_site VALUES (?,?,?,?,?)",
                         (gene, adme.site_process(site, tissue), tissue, uberon, site.get("cell")))
            st["sites"] += 1

    dirs = sorted({d for d in paths.iter_drug_dirs() if d is not None}, key=lambda p: p.name)
    # ClinPGx evidence, keyed by slug: one pass over the manifests for the names (generic name
    # first, then synonyms — an ambiguous synonym keeps the first drug) and PharmGKB ids
    manifests: dict = {}
    name_slug: dict = {}
    pa_slug: dict = {}
    for d in dirs:
        m = paths.load_manifest(d) or {}
        manifests[d] = m
        if m.get("generic_name"):
            sl = d.name[len("drug_"):] if d.name.startswith("drug_") else d.name
            name_slug.setdefault(str(m["generic_name"]).strip().lower(), sl)
            for pa in m.get("pharmgkb_ids") or []:
                pa_slug.setdefault(str(pa), sl)
    for d in dirs:
        m = manifests[d]
        if m.get("generic_name"):
            sl = d.name[len("drug_"):] if d.name.startswith("drug_") else d.name
            for syn in m.get("synonyms") or []:
                name_slug.setdefault(str(syn).strip().lower(), sl)
    cx = clinpgx_evidence(name_slug, pa_slug)
    # the FDA tables and ChEMBL: the public build's replacement for DrugBank's actor lists
    ox = open_actors.published()
    st["clinpgx"] = 0
    st["open_actors"] = 0
    for d in dirs:
        m = manifests[d]
        name = m.get("generic_name")
        if not name:
            continue
        slug = d.name[len("drug_"):] if d.name.startswith("drug_") else d.name
        did = str(m.get("drugbank_id") or "") or None
        atc = ",".join(str(a) for a in (m.get("atc_codes") or [])) or None
        has = int((d / "papers" / "_interpretv2.yaml").is_file()
                  or (d / "papers" / "_interpretpd.yaml").is_file())
        rec = h.get(did) if did else None
        # A drug with no actor, no prose site and no record cannot put a cell on the map;
        # 14.7k of the 23.7k KB entries are such (no DrugBank id, or an id with nothing
        # curated), and carrying them only makes the picker offer empty rows.
        if not ((rec and (rec["actors"] or any(rec["text"].values()))) or has or slug in cx
                or slug in ox):
            continue
        conn.execute("INSERT INTO adme_drug VALUES (?,?,?,?,?)", (slug, name, did, atc, has))
        st["drugs"] += 1
        # Synonyms feed the picker only: short, pronounceable names for drugs that have
        # something to show (an actor or a record). The manifests carry 105k names, most of
        # them IUPAC strings and salt/brand variants of the generic name — 12 MB of file for
        # an autocomplete nobody types into.
        if (rec and rec["actors"]) or has or slug in cx or slug in ox:
            syns = {str(x).strip() for k in name_keys for x in (m.get(k) or [])}
            keep = sorted(x for x in syns if _picker_worthy(x, name))[:6]
            for s in keep:
                conn.execute("INSERT INTO adme_synonym VALUES (?,?)", (slug, s))
                st["synonyms"] += 1
        for gene, uniprot, kind, role, evidence, source, url in ox.get(slug, ()):
            conn.execute("INSERT INTO adme_actor VALUES (?,?,?,?,?,?,?,?,?,?)",
                         (slug, gene, uniprot, kind, role, evidence, source, None, None, url))
            st["open_actors"] += 1
        if rec:
            for a in sorted(rec["actors"], key=lambda a: (a.get("gene") or a.get("name") or "", a.get("kind") or "")):
                if a.get("organism") and a["organism"].lower() not in ("humans", "human", ""):
                    continue
                gene = a.get("gene") or a.get("name") or ""
                for role in sorted({_ROLE.get(x.lower(), x.lower()) for x in (a.get("actions") or [])} or {"unknown"}):
                    conn.execute("INSERT INTO adme_actor VALUES (?,?,?,?,?,?,?,?,?,?)",
                                 (slug, gene, a.get("uniprot"), a.get("kind"), role, "drugbank_actor", "drugbank", None, None, None))
                    st["actors"] += 1
            for field, process in adme._TEXT_FIELD_PROCESS.items():
                for t in adme.text_sites(rec["text"].get(field, ""), process):
                    conn.execute("INSERT INTO adme_text VALUES (?,?,?,?,?)",
                                 # no quote: DrugBank's wording is not republished
                                 (slug, process, t["tissue"], t["uberon"], ""))
                    st["text"] += 1
        f = d / "papers" / "_interpretpgx.yaml"
        if f.is_file():
            try:
                recs = yaml.safe_load(f.read_text(encoding="utf-8")) or {}
            except Exception:
                recs = {}
            seen = set()
            rel: dict = {}
            formation_papers: dict = {}
            # a paper's quantitative effects of one gene share one page on the site
            from pharmacolib.docs.pgx_merge import page_keys
            page_of = page_keys({k: v for k, v in recs.items() if isinstance(v, dict)})
            for key in sorted(recs):
                r = recs[key]
                if not isinstance(r, dict):
                    continue
                gene = str(r.get("gene") or (key.split("::")[1] if "::" in key else "")).upper()
                if gene and r.get("source") != "guideline_derived":
                    mech = str(r.get("mechanism") or "")
                    # every 'formation' call is an evidence_only LLM reading, right for
                    # clopidogrel/CYP2C19 and codeine/CYP2D6, wrong for simvastatin/CYP2C19
                    # (a co-medication paper): the formation DIRECTION comes only from the
                    # guideline's wording — see the guideline pass below
                    if mech == "formation":
                        formation_papers.setdefault(gene, set()).add(key.split("::")[0])
                    if mech in ("metabolism", "transport", "formation"):
                        rel.setdefault(gene, "clearance")
                    stem_ = key.split("::")[0]
                    page_ = f"{slug_dir(d)}/pgx_" + (re.sub(r"[^A-Za-z0-9]+", "_", page_of.get(key, key)).strip("_")[:60] or "record") + ".md"
                    for ph, th in sorted((r.get("theta") or {}).items()):
                        c = pgxp.code_of(ph)
                        try:
                            thv = float(th)
                        except (TypeError, ValueError):
                            continue
                        if c:
                            conn.execute("INSERT INTO adme_pgx_effect VALUES (?,?,?,?,?,?,?,?,?)",
                                         (slug, gene, c, r.get("target_parameter_name"),
                                          r.get("form"), thv, stem_, page_, _paper_doi(d, stem_)))
                            st["pgx_effects"] += 1
                    pgx_genes.add(gene)
                if not gene or gene in seen:
                    continue
                seen.add(gene)
                stem = key.split("::")[0]
                # The record's page id is docs.build._dom_record_id('pgx', page key) — the key, or
                # for a merged effect its group's first key (docs.pgx_merge) — with every
                # non-alphanumeric run folded to '_', bounded at 60 — reproduced here so
                # the site can link the gene to the record without a second lookup table.
                page = f"{slug_dir(d)}/pgx_" + (re.sub(r"[^A-Za-z0-9]+", "_", page_of.get(key, key)).strip("_")[:60] or "record") + ".md"
                conn.execute("INSERT INTO adme_actor VALUES (?,?,?,?,?,?,?,?,?,?)",
                             (slug, gene, None, "pgx_gene", str(r.get("mechanism") or "pgx"),
                              "paper_pgx", stem, page, _paper_doi(d, stem), None))
                st["actors"] += 1
        else:
            rel, formation_papers = {}, {}
        for gene, role, ev, source, url in cx.get(slug, []):
            conn.execute("INSERT INTO adme_actor VALUES (?,?,?,?,?,?,?,?,?,?)",
                         (slug, gene, None, "pgx_gene" if gene in adme.ACTOR_SITES else "target",
                          role, ev, source, None, None, url))
            st["clinpgx"] += 1
        # the guideline's own row per phenotype (CPIC / DPWG …), parsed from ClinPGx
        grows = _guideline_rows(name, d) if (d / "sources" / "clinpgx_guidelines.yaml").is_file() else []
        activates = {g[0] for g in grows if _ACTIVATION.search(g[5] or "")}
        # the direction flips on 'formation', so only the guideline's own wording sets it;
        # a paper's formation call (all evidence_only) counts as a relation, not a direction
        for gene in activates:
            rel[gene] = "formation"
        for gene, relation in sorted(rel.items()):
            conn.execute("INSERT INTO adme_pgx_relation VALUES (?,?,?)", (slug, gene, relation))
        if grows:
            for g in grows:
                conn.execute("INSERT INTO adme_pgx_guideline VALUES (?,?,?,?,?,?,?,?)",
                             (slug, *g))
                if g[1] != "*":           # a general row is not a phenotype one can pick
                    other_labels.setdefault(g[0], set()).add((g[1], g[2]))
                pgx_genes.add(g[0])
                st["pgx_guidelines"] += 1

    # the phenotypes a reader can pick: the activity axis for a metabolizer / transporter gene
    # (CPIC's own subset where pgx_reference lists one: CYP2C9 has no UM), a target or safety
    # gene's guideline labels otherwise
    ref = pgxp._reference()
    # EVERY gene a ClinPGx guideline names, with the phenotype labels of its tables (any drug,
    # recommendation flag or not) — the /sites picker offers the complete set, not only the
    # genes of KB drugs with a parsed guideline (31 of 41 before)
    all_genes = _guideline_gene_labels(other_labels)
    # the picker's genes: the ones a guideline names, plus the curated reference — not every
    # string an LLM-extracted PGx record carries ('5-HTRS', 'ABCG2 (BCRP)'), which made 521
    for gene in sorted(set((ref.get("genes") or {})) | all_genes):
        kind = pgxp.kind_of(gene, ref)
        if not kind and any(c in pgxp.ACTIVITY for c, _ in other_labels.get(gene, ())):
            kind = "metabolizer"          # not in pgx_reference, but its guideline uses the axis
        if not kind and not other_labels.get(gene):
            # no reference entry and no parsed label: the gene family says which axis applies
            if re.match(r"(?:CYP|UGT|NAT|TPMT|NUDT|DPYD|COMT|FMO|GST|SULT)", gene):
                kind = "metabolizer"
            elif re.match(r"(?:SLC|ABC)", gene):
                kind = "transporter"
        if not kind and not other_labels.get(gene):
            # a receptor / target gene whose guideline states no phenotype table: one generic
            # choice, so the gene can be picked and its guideline's general row shown
            conn.execute("INSERT INTO adme_phenotype VALUES (?,?,?,?,?)",
                         (gene, "carrier", "variant carrier (see the guideline)", None, None))
            continue
        if kind in ("metabolizer", "transporter"):
            dp = set(((ref.get("genes") or {}).get(gene) or {}).get("diplotype_phenotype", {}).values())
            codes = [c for c in pgxp.AXIS if not dp or c in dp or c == "NM"]
            if kind == "transporter":
                codes = [c for c in codes if c != "RM"]
            for c in codes:
                conn.execute("INSERT INTO adme_phenotype VALUES (?,?,?,?,?)",
                             (gene, c, pgxp.label_of(c, kind), pgxp.ACTIVITY[c], kind))
        else:
            for c, lab in sorted(other_labels.get(gene, ())):
                conn.execute("INSERT INTO adme_phenotype VALUES (?,?,?,?,?)",
                             (gene, c, lab, pgxp.ACTIVITY.get(c), kind or None))
    for k, v in (("harvest_drugs", str(len(h))), ("built_from", "pharmacolib.export.adme_sqlite"),
                 ("processes", ",".join(adme.PROCESSES))):
        conn.execute("INSERT INTO adme_meta VALUES (?,?)", (k, v))
    conn.commit()
    conn.execute("VACUUM")
    conn.close()
    data = tmp.read_bytes()
    st["bytes"] = len(data)
    out_path = Path(out_path)
    out_path.parent.mkdir(parents=True, exist_ok=True)
    st["changed"] = not (out_path.is_file() and out_path.read_bytes() == data)
    if st["changed"]:
        out_path.write_bytes(data)
    return st


def main() -> int:
    ap = argparse.ArgumentParser(description="Build the ADME-sites SQLite for the docs /sites page.")
    ap.add_argument("--out", default="build/adme.sqlite")
    args = ap.parse_args()
    st = build(Path(args.out))
    print(f"[adme_sqlite] {args.out}: {st['drugs']} drugs, {st['actors']} actors, {st['text']} text sites, "
          f"{st['synonyms']} synonyms, {st['bytes'] / 1e6:.1f} MB{' (unchanged)' if not st['changed'] else ''}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
