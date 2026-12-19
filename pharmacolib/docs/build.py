#!/usr/bin/env python3
"""
docs/build.py — deterministically render a docsify-servable markdown tree for one drug
from the knowledge-base artifacts. No LLM, no network, no inference.

Every fact on a page traces to an artifact field. Given unchanged inputs the script
produces byte-identical output and writes nothing (render → hash → write only on change;
--force overrides). See the module spec for the full contract.

Usage:
    python -m pharmacolib.docs.build tolvaptan [--docs-dir ./docs] [--force]

    from pharmacolib.docs.build import build_docs
    build_docs("tolvaptan")
"""
from __future__ import annotations

import argparse
import csv
import html
import json
import collections
import contextlib
import os
import re
import sys
import xml.etree.ElementTree as ET
from datetime import datetime, timezone
from pathlib import Path

import yaml

from pharmacolib.pk import review_freshness

# ── artifact loading (read-only, graceful) ────────────────────────────────────

PIPELINE_VERSION = "scholarv2"


# libyaml's safe loader when PyYAML was built with it: the same objects as yaml.safe_load (all
# 208 stage files of four large drugs compared equal, 2026-11-16) in a sixth of the time —
# parsing was 95 % of loading a drug's Artifacts (metformin: 27.8 of 29.3 s).
_YAML_LOADER = getattr(yaml, "CSafeLoader", yaml.SafeLoader)


def _load_yaml(path: Path):
    """Parse a YAML artifact; None when absent/unreadable (never raises)."""
    try:
        if not path.is_file():
            return None
        return yaml.load(path.read_text(encoding="utf-8"), Loader=_YAML_LOADER)
    except Exception:
        return None


def _load_json(path: Path):
    try:
        if not path.is_file():
            return None
        return json.loads(path.read_text(encoding="utf-8"))
    except Exception:
        return None


def _slug(drug: str) -> str:
    """drug_<slug> directory slug: lowercase, non-alphanumerics → '_'."""
    return re.sub(r"[^a-z0-9]+", "_", drug.strip().lower()).strip("_")


# ── escaping ──────────────────────────────────────────────────────────────────

def _cell(v) -> str:
    """Escape a value for a markdown TABLE cell (| < >), collapse ALL newlines/CRs to a
    space. CRs must be stripped or write/read-back (universal newlines) breaks idempotence.
    A missing value is an EMPTY cell: "not captured" in every blank cell of a parameter or
    check table drowned the values a reader came for (the phrase stays in the identity block,
    where a missing identifier is itself the information)."""
    s = "" if v is None else str(v)
    s = re.sub(r"[\r\n]+", " ", s)
    s = s.replace("|", "\\|").replace("<", "&lt;").replace(">", "&gt;")
    return s.strip()


def _num(v) -> str:
    """A COMPUTED number for display, at 4 significant figures (value_si 1.5166666667e-05 →
    1.517e-05). Only for values the pipeline derived — a paper's reported value is shown as
    printed, never re-rounded. Non-numbers pass through _cell."""
    if isinstance(v, bool) or not isinstance(v, (int, float)):
        return _cell(v)
    if isinstance(v, int):
        return str(v)
    return f"{v:.4g}"


def _unit_text(u) -> str:
    """The vendored normaliser's canonical string as a reader writes it: '[l] / [[h] · [kg]]'
    → 'l/(h·kg)', '[1] / [h]' → '1/h'. Display only — the bracketed form is the record's
    aggregation key and what _bad_canonical inspects, so the KB keeps it."""
    s = str(u or "").strip()
    if "[" not in s:
        return _cell(s)
    s = re.sub(r"\[([^\[\]\s·/*]+)\]", r"\1", s)       # leaf tokens: [l] → l
    s = s.replace("[", "(").replace("]", ")")              # remaining groups → parentheses
    s = re.sub(r"\s*([/·*])\s*", r"\1", s)
    return _cell(s)


def _si_unit_of(p: dict) -> str:
    """The unit value_si is in (scholarv2.si_unit), shown beside it — value_si alone read as a
    bare 1.517e-05 next to a canonical 'L/h' it is not expressed in."""
    if p.get("value_si") is None:
        return ""
    from pharmacolib.pk.scholarv2 import si_unit
    return _cell(si_unit(p.get("unit_dimension"), p.get("unit_canonical"),
                         p.get("unit_verbatim")) or "")


def _md_table(header: list[str], rows: list[list[str]], *, keep: tuple = ()) -> list[str]:
    """A markdown table without the columns that are empty in every row (an IIV column with
    no IIV anywhere, a check table's ratio/tol when no check has one). '—' counts as empty.
    *keep* names columns shown regardless. Returns the lines plus a trailing blank."""
    def blank(c):
        return str(c).strip() in ("", "—")
    cols = [i for i, h in enumerate(header)
            if h in keep or any(not blank(r[i]) for r in rows)]
    out = ["| " + " | ".join(header[i] for i in cols) + " |",
           "|" + "---|" * len(cols)]
    out += ["| " + " | ".join(r[i] for i in cols) + " |" for r in rows]
    return out + [""]


def _shown_legend(legend: list[tuple], table: list[str]) -> list[tuple]:
    """Legend rows for the columns a _md_table kept."""
    head = {c.strip() for c in (table[0].strip("|").split("|") if table else [])}
    return [r for r in legend if r[0] in head]


def _txt(v) -> str:
    """Escape for inline body text (< >). Normalise CRLF/CR → LF so written and read-back
    content compare equal (Path.read_text applies universal newlines)."""
    s = "not captured" if v is None else str(v)
    s = s.replace("\r\n", "\n").replace("\r", "\n")
    return s.replace("<", "&lt;").replace(">", "&gt;").strip() or "not captured"


def _attr(v) -> str:
    """Escape a value for an HTML component attribute (quotes, <, >)."""
    s = "" if v is None else str(v)
    return (s.replace("&", "&amp;").replace('"', "&quot;").replace("'", "&#39;")
            .replace("<", "&lt;").replace(">", "&gt;").replace("\n", " ").strip())


# ── timestamps / staleness ────────────────────────────────────────────────────

def _parse_ts(v):
    """ISO-8601 string → aware datetime, else None."""
    if not v:
        return None
    try:
        s = str(v).replace("Z", "+00:00")
        dt = datetime.fromisoformat(s)
        return dt if dt.tzinfo else dt.replace(tzinfo=timezone.utc)
    except Exception:
        return None


# ── citation join (derived, fragile — see spec) ───────────────────────────────

def _split_stem(stem: str):
    """'Van_2013' → ('Van','2013'); 'Sandbaumhuter_2021_2' → ('Sandbaumhuter','2021')."""
    m = re.match(r"^(.+?)_(\d{4})(?:_\d+)?$", stem)
    if m:
        return m.group(1), m.group(2)
    return stem, ""


def _citation_for(stem: str, pubmed: dict, papers_dir: Path | None = None,
                  extracted_dir: Path | None = None) -> dict:
    """Join a paper stem through local metadata, PubMed, then its TEI header.

    Ambiguous PubMed joins are not guessed; a local per-paper metadata or TEI identifier is
    preferred over returning a false citation.
    """
    author, year = _split_stem(stem)
    out = {"matched": False, "citation": f"not matched (stem {stem})", "doi": None,
           "title": None, "journal": None, "year": year, "url": None, "authors": [],
           "matched_by": None}

    def _from_fields(fields: dict, source: str) -> dict | None:
        title = str(fields.get("title") or "").strip()
        authors = fields.get("authors") or []
        journal = str(fields.get("journal") or "").strip()
        doi = str(fields.get("doi") or "").strip() or None
        year_value = str(fields.get("year") or year).strip()
        if not (title or authors or doi):
            return None
        if isinstance(authors, str):
            authors = [x.strip() for x in re.split(r"[;,]", authors) if x.strip()]
        citation = short_citation(authors, title, journal, year_value, fallback_author=author)
        url = fields.get("url") or fields.get("pubmed_url")
        if not url and doi:
            url = f"https://doi.org/{doi}"
        return {"matched": True, "citation": citation, "doi": doi, "title": title or None,
                "journal": journal or None, "year": year_value, "url": url,
                "authors": authors, "matched_by": source}

    # DOI/author metadata lives beside each local PDF, including where PubMed did not return
    # the paper or the author spelling does not line up with the file stem.
    if papers_dir is not None:
        meta_path = Path(papers_dir) / f"{stem}_metadata.yaml"
        try:
            meta = yaml.safe_load(meta_path.read_text(encoding="utf-8")) or {}
        except (OSError, yaml.YAMLError):
            meta = {}
        local = _from_fields(meta, "metadata") if isinstance(meta, dict) else None
        if local:
            return local

    if not isinstance(pubmed, dict):
        return _tei_citation(stem, author, year, extracted_dir) or out
    cands = []
    for q in pubmed.get("queries", []) or []:
        for a in q.get("articles", []) or []:
            ay = str(a.get("year", "")).strip()
            authors = a.get("authors") or []
            first = ""
            if isinstance(authors, list) and authors:
                first = str(authors[0])
            elif isinstance(authors, str):
                first = authors.split(",")[0]
            surname = first.strip().split()[0] if first.strip() else ""
            if ay == year and surname and surname.lower().startswith(author.split()[0].lower()[:4]):
                cands.append(a)
    # unique by pmid/doi to avoid the same article appearing across query types
    uniq = {}
    for a in cands:
        uniq[a.get("pmid") or a.get("doi") or id(a)] = a
    cands = list(uniq.values())
    if len(cands) != 1:
        return _tei_citation(stem, author, year, extracted_dir) or out
    a = cands[0]
    authors = a.get("authors") or []
    lead = (authors[0] if isinstance(authors, list) and authors
            else str(authors).split(",")[0] if authors else author)
    if isinstance(authors, str):
        authors = [x.strip() for x in re.split(r"[;,]", authors) if x.strip()]
    out.update(matched=True, doi=a.get("doi"), title=a.get("title"),
               journal=a.get("journal"), url=a.get("url"), authors=authors, matched_by="pubmed",
               citation=f"{lead} et al. ({a.get('year', year)}). "
                        f"{a.get('journal', '')} {a.get('volume', '')}".strip())
    return out


def _tei_citation(stem: str, author: str, fallback_year: str,
                  extracted_dir: Path | None) -> dict | None:
    """Best-effort citation from the already-cached TEI header; never reads the network."""
    if extracted_dir is None:
        return None
    path = Path(extracted_dir) / f"{stem}_extracted.tei.xml"
    try:
        root = ET.parse(path).getroot()
    except (OSError, ET.ParseError):
        return None

    def _first_text(paths: tuple[str, ...]) -> str:
        for query in paths:
            node = root.find(query, {"tei": "http://www.tei-c.org/ns/1.0"})
            if node is not None:
                value = " ".join("".join(node.itertext()).split())
                if value:
                    return value
        return ""

    ns = {"tei": "http://www.tei-c.org/ns/1.0"}
    title = _first_text((".//tei:sourceDesc//tei:analytic/tei:title",
                         ".//tei:sourceDesc//tei:monogr/tei:title"))
    journal = _first_text((".//tei:sourceDesc//tei:monogr/tei:title",))
    names = []
    for node in root.findall(".//tei:sourceDesc//tei:analytic/tei:author", ns):
        name = " ".join("".join(node.itertext()).split())
        if name:
            names.append(name)
    if not names:
        for node in root.findall(".//tei:sourceDesc//tei:monogr/tei:author", ns):
            name = " ".join("".join(node.itertext()).split())
            if name:
                names.append(name)
    date = root.find(".//tei:sourceDesc//tei:imprint/tei:date", ns)
    year = (str(date.get("when") or "")[:4] if date is not None else "") or fallback_year
    doi = ""
    for node in root.findall(".//tei:idno", ns):
        if str(node.get("type") or "").lower() == "doi":
            doi = "".join(node.itertext()).strip()
            break
    if not (title or names or doi):
        return None
    return {"matched": True, "citation": short_citation(names, title, journal, year,
                                                        fallback_author=author),
            "doi": doi or None, "title": title or None, "journal": journal or None,
            "year": year, "url": f"https://doi.org/{doi}" if doi else None,
            "authors": names, "matched_by": "tei"}


# ── model id ──────────────────────────────────────────────────────────────────

def _id_scenario(a: "Artifacts", paper: str, scenario: str) -> str:
    """The scenario the ENGINEER will use for this record's id: the interpret key's.

    A record page can be keyed off the REVIEW file, whose keys were written when interpret
    still used the population text as the scenario — tolvaptan carries 'Bhatt_2014::review
    reference' while interpret has a bare 'Bhatt_2014'. Deriving the id from the review key
    then produces Tolvaptan_Bhatt2014_review_reference for a model the engineer emits as
    Tolvaptan_Bhatt2014_reference, and the page links no bundle.

    Identity belongs to the interpret record; the review contributes status, not naming. So
    use the review's scenario only when interpret actually has that key, and otherwise fall
    back to what interpret holds.
    """
    interp = a.interpret or {}
    if f"{paper}::{scenario}" in interp:
        return scenario
    if paper in interp:
        return "reference"
    return scenario


def _model_id(review: dict, drug_name: str, stem: str, scenario: str,
              models_dir: Path | None = None) -> str:
    """From review.artifacts.model basename (minus extension); else the engineer's own id rule.

    The first branch already returns the engineer's .mo filename, so the fallback must produce
    the same string — this id is what joins a page to the engineer's artifacts: the deviation
    report it reads and the download bundles the Models tab lists are found by matching it.

    It used to derive its own ({Drug}_{Author}{Year}_{scenario}, capitalize + local slugify)
    and had drifted. A population-split record arrives here with stem='Grafeneder_2024::hdp'
    (the interpret key, which _records treats as a stem), and the '::hdp' fell into the
    author-year token: the page called itself Clopidogrel_Grafeneder2024hdp_hdp while the
    engineer wrote Clopidogrel_Grafeneder2024_hdp. Only 9 of 151 emitted records matched their
    page, so the deviation report silently disappeared from the rest.
    """
    from pharmacolib.pk.model_id import pk_model_id

    art = (review.get("artifacts") or {}).get("model")
    if art and (models_dir is None or (Path(models_dir) / Path(str(art)).name).is_file()):
        return Path(str(art)).stem
    # The review names a model that is no longer on disk — a reviewer record outliving the
    # engineer run that produced it. Trusting the name then points the page at a model, and a
    # bundle directory, that nothing will ever write. Derive instead, which is what the
    # engineer will emit next time.
    return pk_model_id(drug_name, stem, scenario or "reference")


# ── verification badge ────────────────────────────────────────────────────────

# Badge words and colours come from the ONE public vocabulary (status_vocab, STATUS.md):
# six terms for every internal status, so the site, the Query database and the paper say the
# same thing. not_modelled / not_simulated / validate's extracted are PIPELINE STATE — the
# evidence to judge the record does not exist yet — and read neutral "Not simulated".
from pharmacolib import status_vocab as _vocab

_BADGE = {s: (_vocab.css(s), _vocab.label(s)) for s in _vocab.STATUS_TERM}


def _stamp(ts) -> str:
    """A UTC minute stamp for a footer — never the build time (see the footer's note)."""
    if not ts:
        return ""
    try:
        return ts.strftime("%Y-%m-%d %H:%M UTC")
    except AttributeError:
        # an ISO string ('2026-10-19T20:10:18.651293+00:00') reads as the same minute stamp
        return str(ts)[:16].replace("T", " ") + (" UTC" if "T" in str(ts) else "")


_STATUS_CODE_RE = None


def _plain_codes(text) -> str:
    """A flag or note line with the pipeline's status identifiers in the public vocabulary:
    'status held at route_to_review' reads 'status held at "Needs review"'. Only the
    underscored identifiers are replaced; a plain word such as 'extracted' is English."""
    global _STATUS_CODE_RE
    if _STATUS_CODE_RE is None:
        codes = sorted((c for c in _vocab.STATUS_TERM if "_" in c), key=len, reverse=True)
        _STATUS_CODE_RE = re.compile(r"\b(" + "|".join(map(re.escape, codes)) + r")\b")
    return _STATUS_CODE_RE.sub(lambda m: f'"{_vocab.label(m.group(1))}"', str(text))


def _footer_release() -> str:
    """The footer's provenance in the reader's words: the site release, not the generator's
    module name or the extraction code's internal version tag."""
    return f"Pharmacolibrary {RELEASE}" if RELEASE else "Pharmacolibrary"


def _status_label(status) -> str:
    """The badge's words for an internal status ('accepted_with_caveats' → 'accepted
    (caveats)'), so prose never prints the pipeline's identifier."""
    return _BADGE.get(str(status), (None, str(status or "")))[1]


def _badge(status: str, stale: bool = False, *, title: str = "") -> str:
    css_class, label = _BADGE.get(str(status), ("pk-badge--neutral", str(status)))
    tip = f' title="{_txt(title)}"' if title else ""
    base = f'<span class="pk-badge {css_class}"{tip}>{_txt(label)}</span>'
    if stale:
        return base + ' <span class="pk-badge pk-badge--stale">stale</span>'
    return base


# ── record assembly ───────────────────────────────────────────────────────────


def _page_dir(slug: str) -> str:
    """The docs directory name for an entity: toxin_<slug> for a toxin page, else drug_<slug>.

    Kept separate from the KB directory because the docs tree is flat under docs/drugs/ and a
    toxin rendered as "drug_arsenic" would both mislead and collide with the drug of that name.
    Decided by the same PHARMACOLIB_TOXIN_MODE flag the rest of a toxin run uses, so a drug run
    is byte-identical to before.
    """
    from pharmacolib import paths as _p
    return (f"toxin_{slug}" if _p.toxin_mode() else f"drug_{slug}")


class Artifacts:
    """All artifacts for one drug, loaded once."""

    def __init__(self, kb_dir: Path, slug: str):
        # Store order MUST match paths.find_drug_dir: the toxin store wins in toxin mode, the
        # drug store otherwise. 781 T3DB toxins are also drug_* directories, and checking the
        # drug store first regardless meant a toxin pass read the DRUG's artifacts and wrote
        # them to toxin_<slug>/ — the first toxin render produced toxin_salbutamol,
        # toxin_warfarin and toxin_zolmitriptan, duplicating drug pages under toxin names.
        from pharmacolib import paths as _p
        d = None
        if _p.toxin_mode():
            # No fallback to the drug store: a toxin-mode build of a DRUG (the ddd panel run
            # with PHARMACOLIB_TOXIN_MODE=1) read drug_metformin and wrote it out as
            # toxin_metformin/. A slug the toxin store lacks has no toxin page to build.
            d = kb_dir / "toxins" / f"toxin_{slug}"
        if d is None:
            d = kb_dir / "drugs" / f"drug_{slug}"
            if not d.is_dir():
                d = kb_dir / "drugs_non_atc" / f"drug_{slug}"
        self.dir = d
        p = d / "papers"
        self.papers = p
        self.manifest = _load_yaml(d / "manifest.yaml") or {}
        # A T3DB toxin manifest names the compound common_name ('1,1,2-Trichloroethane');
        # without this every toxin page and sidebar line showed its slug.
        if not self.manifest.get("generic_name") and self.manifest.get("common_name"):
            self.manifest["generic_name"] = self.manifest["common_name"]
        self.drugbank = _load_yaml(d / "sources" / "drugbank.yaml") or {}
        from pharmacolib.inputs.wiki_about import load_source
        self.wikipedia = load_source(d / "sources" / "wikipedia.yaml")
        self.wikidata = load_source(d / "sources" / "wikidata.yaml")
        self.pubmed = _load_yaml(p / "pubmed_results.yaml") or {}
        self.relevance = _load_yaml(p / "_pk_relevance.yaml") or {}
        self.relevancepd = _load_yaml(p / "_pd_relevance.yaml") or {}
        self.relevancepgx = _load_yaml(p / "_pgx_relevance.yaml") or {}
        self.screen = _load_yaml(p / "_screenv2.yaml") or {}
        self.locate = _load_yaml(p / "_locatev2.yaml") or {}
        self.transcribe = _load_yaml(p / "_transcribev2.yaml") or {}
        self.interpret = _load_yaml(p / "_interpretv2.yaml") or {}
        self.validate = _load_yaml(p / "_validatev2.yaml") or {}
        self.review = _load_yaml(p / "_reviewv2.yaml") or {}
        # PD / PGx domains (rendered as their own sections on the drug page).
        self.interpretpd = _load_yaml(p / "_interpretpd.yaml") or {}
        self.validatepd = _load_yaml(p / "_validatepd.yaml") or {}
        self.reviewpd = _load_yaml(p / "_reviewpd.yaml") or {}        # pk.reviewer_pd (PD5)
        self.reviewbiomarker = _load_yaml(p / "_reviewbiomarker.yaml") or {}
        self.interpretpgx = _load_yaml(p / "_interpretpgx.yaml") or {}
        self.adr = _load_yaml(p / "_adr_evidence.yaml") or {}      # pk.scholaradr (ADR layer 1)
        self.validatepgx = _load_yaml(p / "_validatepgx.yaml") or {}
        self.overrides = _load_yaml(p / "_manual_overridesv2.yaml") or {}
        # Hand-authored exemplar models (export.curated). A separate cache from the extraction
        # on purpose — the scorers must never see it — so it is read separately here too.
        self.curated = _load_yaml(p / "_curatedv2.yaml") or {}
        self.token_usage = _load_yaml(p / "_token_usage.yaml") or {}
        self.crosstruth = (_load_yaml(p / "_crosstruth.yaml") or {}).get("results") or {}
        # The scholar's TWO-MODEL cross-check (a second reader of a different family re-reads
        # the paper; scholarv2.secondary_for). Distinct from _crosstruth.yaml above, which
        # compares against the curated ground truth — one is redundancy, the other is truth.
        self.xcheck = _load_yaml(p / "_xcheckv2.yaml") or {}
        self.xcheckpd = _load_yaml(p / "_crosscheckpd.yaml") or {}
        # one-sentence LLM summaries of PD records in the paper's terms (pk.pd_summary)
        self.pd_summaries = _load_yaml(p / "_pd_summaries.yaml") or {}
        self.xcheckpgx = _load_yaml(p / "_crosscheckpgx.yaml") or {}
        self.exists = d.is_dir()

    def upstream_time(self, stem: str):
        """Newest upstream (pre-review) ARTIFACT timestamp for staleness. Artifact-only (never
        file mtime): mtime is non-deterministic (changes on checkout/re-run) and would violate
        the byte-identical guarantee and over-flag every record after any pipeline touch."""
        times = []
        sc = (self.screen or {}).get(stem) or {}
        times.append(_parse_ts(sc.get("screened_at")))
        rel = (self.relevance or {}).get(stem) or {}
        times.append(_parse_ts(rel.get("scored_at")))
        times = [t for t in times if t is not None]
        return max(times) if times else None


# Statuses whose parameter values are shown. The reviewer's clean verdict is
# 'curated_candidate' (every gate passed; promotion to 'curated' stays a human decision) and
# 'accepted_with_caveats' (gates passed, advisory notes) — both are the reviewer AGREEING with
# the scholar, so they must show at least what a bare 'extracted' shows. They were absent here
# because the reviewer never reached those branches while it looked for models under the
# wrong id; the first run that did rendered its best records with a neutral badge and every
# value withheld (values are shown for every status now; this set still decides the badge
# colour, the coverage counts and the "not verified" note).
_ACCEPTED = ("extracted", "engineer_replication", "curated", "curated_candidate",
             "accepted_with_caveats", "simulated")


def _status_counts(recs: list[dict]) -> dict:
    """Tally records by EFFECTIVE (current) status + staleness, for coverage + index."""
    st = {"curated": 0, "extracted": 0, "needs_review": 0, "rejected": 0, "stale": 0}
    for r in recs:
        if r["stale"]:
            st["stale"] += 1
        s = r["effective_status"]
        if s in ("extracted", "engineer_replication", "accepted_with_caveats",
                 "curated_candidate", "simulated"):
            st["extracted"] += 1
        elif s == "curated":
            st["curated"] += 1
        elif s in ("needs_review", "route_to_review", "model_quarantined"):
            st["needs_review"] += 1
        elif s == "rejected":
            st["rejected"] += 1
    return st


def _is_restricted(review: dict, interp: dict) -> bool:
    """Publishing gate: a record sourced from `restricted/` is NEVER rendered. Check the
    review artifact paths and the interpret source coordinates for a restricted/ segment."""
    blobs = [str((review.get("artifacts") or {}).get(k, "")) for k in ("model", "sim", "deviation")]
    for p in interp.get("parameters", []) or []:
        srcs = p.get("source") or []
        blobs += [str(s) for s in (srcs if isinstance(srcs, list) else [srcs])]
    return any(re.search(r"(^|/)restricted/", b) for b in blobs)


def _records(a: Artifacts, drug_name: str) -> list[dict]:
    """One record per modelled paper. Keys off _reviewv2 ({stem}::{scenario}) when a review
    exists, ELSE falls back to a validate-only record per _validatev2 stem — most drugs are
    scholar-validated but not yet reviewer-run, so keying on review alone would show nothing.
    Joins screen/interpret/validate, detects staleness, resolves model_id + citation, drops
    restricted/-sourced records. Stable-sorted by (stem, scenario)."""
    # group review keys by stem
    review_keys: dict[str, list[str]] = {}
    for key in (a.review or {}).keys():
        stem = key.split("::", 1)[0] if "::" in key else key
        review_keys.setdefault(stem, []).append(key)

    # every modelled stem = union of validate + interpret + review stems
    stems = set((a.validate or {}).keys()) | set((a.interpret or {}).keys()) | set(review_keys)
    # …minus the split keys a PAPER stem already expands to. A scenario-split record is keyed
    # '{paper}::{scenario}' in interpret/validate while the review groups its keys under the
    # paper, so the paper stem emits one record per review key AND each split key emits the
    # same record again: metformin showed 16 of its 52 records twice — two identical rows
    # linking one page (Nikolaidis_2026_base, Mak_2023_focei_estimates, …). A review key
    # equal to its own paper stem is not a split and must not remove that stem.
    covered = {k for paper, ks in review_keys.items() if paper in stems
               for k in ks if k != paper}
    stems -= covered
    recs = []
    for stem in sorted(stems):
        # `stem` here is whatever keyed the record, and for a population split that is the
        # INTERPRET KEY '{paper}::{population}' — interpret and validate are keyed that way, so
        # they are looked up by it. Everything else belongs to the PAPER and is keyed by the
        # paper stem alone: screen, locate, the upstream timestamp, the PubMed citation. Those
        # were being looked up by the full key and missing every time, which is why 410 split
        # pages read "not matched (stem Grafeneder_2024::hdp)" instead of carrying a citation.
        paper = stem.split("::", 1)[0]
        interp = (a.interpret or {}).get(stem) or {}
        val = ((a.validate or {}).get(stem) or {}).get("scholar_validation") or {}
        stem_interp, stem_val = interp, val
        scr = (a.screen or {}).get(paper) or {}
        loc = (a.locate or {}).get(paper) or {}
        up = a.upstream_time(paper)
        # a review may split one stem into several scenario records; else one validate record
        keys = sorted(review_keys.get(stem, [])) or [stem]
        for key in keys:
            review = (a.review.get(key) or {}).get("review") or {} if "::" in key or key in (a.review or {}) else {}
            scenario = key.split("::", 1)[1] if "::" in key else "reference"
            # interpret/validate are keyed by the SCENARIO key. The loop above is keyed by the
            # paper stem when a review exists, and the lookups before it therefore miss for a
            # split: metformin Mak_2023::focei_estimates rendered "No resolved parameters"
            # over a Models tab that offered the built bundle and a simulator that ran on the
            # four parameters the page had just claimed not to have. Re-read by the scenario
            # key, keeping the stem lookup for records that are not split.
            # Each key falls back to the STEM's record, never to the previous key's: a review
            # keyed '{paper}::reference' judged the bare paper record (its input_hash matches
            # it), but sorted after '::pm' it inherited the pm supplement left in `interp` —
            # clopidogrel Jung2024_reference showed pm's three fractions and read "stale".
            interp, val = stem_interp, stem_val
            if key != stem:
                interp = (a.interpret or {}).get(key) or stem_interp
                val = (((a.validate or {}).get(key) or {}).get("scholar_validation")
                       or stem_val)
            if _is_restricted(review, interp):
                continue
            # A PHANTOM 'reference' scenario. With no review for this stem the key falls back
            # to the bare stem, and interpret is then looked up by that bare key — but
            # interpret records are keyed <stem>::<population>. Validate, meanwhile, can still
            # hold a stale BARE entry from before the keys were split, so the lookup half-hits:
            # a green "extracted" badge over "No resolved parameters" (clopidogrel
            # Grafeneder_2024, and 36 such records across 23 drugs). There is nothing to render
            # — no parameters, no parameterization, no topology — so render nothing. Guarded on
            # suffixed siblings existing, so a genuine bare-keyed record is untouched.
            if (not interp and "::" not in key
                    and any(str(ik).startswith(f"{stem}::") for ik in (a.interpret or {}))):
                continue
            # An ORPHAN validate verdict: a key validate remembers but interpret no longer
            # emits, and that no reviewer ever looked at. The split-sibling guard above is one
            # shape of this; a paper the relevance screen later dropped (simvastatin
            # Corsini_1999) is another, with no siblings to guard on. `stems` unions the
            # validate keys, so such an entry would otherwise conjure a whole record page — a
            # green "extracted" badge, no parameters, no models, no simulator — out of a stale
            # verdict. A verdict is about a model; with no model there is nothing it can be
            # about. validate() now drops these at the source; this is the render-side guard
            # for caches written before it did. A record with a review is kept: the reviewer's
            # decision is a real artifact even when its interpret input has since moved.
            if not interp and not review and val:
                continue
            reviewed_at = _parse_ts(review.get("reviewed_at"))
            # stale = the review judged a different record or verdict than the current one
            # (its input_hash); a review from before the hash keeps the time rule
            # (pk.review_freshness)
            stale = review_freshness.is_stale(review, review_freshness.input_hash(interp, val), up)
            review_status = review.get("final_status")
            validate_status = val.get("provisional_status")
            # Current truth: the live validate status when there is NO review, or when the
            # review is stale (predates the upstream re-run). Only a fresh review overrides it.
            effective_status = (validate_status if (not review or stale) else review_status)
            recs.append({
                "key": key if "::" in key else f"{stem}::{scenario}",
                "stem": paper, "scenario": scenario,
                "model_id": _model_id(review, drug_name, paper,
                                      _id_scenario(a, paper, scenario),
                                      a.dir / "models" / "modelica"),
                "review": review, "interpret": interp, "validate": val,
                "screen": scr, "locate": loc,
                "stale": stale, "reviewed_at": reviewed_at, "upstream_at": up,
                "citation": _citation_for(paper, a.pubmed, getattr(a, "papers", None),
                                          Path(getattr(a, "dir", ".")) / "extracted"),
                "review_status": review_status, "validate_status": validate_status,
                "effective_status": effective_status,
                "has_review": bool(review),
            })

    # Phenotype supplements (scholarv2: one phenotype's values of the paper's model, "combine
    # with that model, not a model on its own") are not records of their own: they sit as a
    # table on the record of the model they belong to. Kept as records only when that model
    # rendered no record here.
    base_of = {id(r["interpret"]): r for r in recs if not r["interpret"].get("supplement_of")}
    kept = []
    for r in recs:
        of = r["interpret"].get("supplement_of")
        base = base_of.get(id((a.interpret or {}).get(of))) if of else None
        if base is not None:
            base.setdefault("phenotype_supplements", []).append(r["interpret"])
        else:
            kept.append(r)
    recs = kept

    # Curated exemplars: hand-authored models, carried ALONGSIDE the extracted records rather
    # than replacing them, so the two can be compared. 'curated' is a status the badge table
    # and _ACCEPTED already know. model_id is declared by the author, so the page and its
    # download bundles agree and cannot collide with the extracted ids of the same paper
    # (Clopidogrel_Jung2024 beside Clopidogrel_Jung2024_population_mean).
    for key, rec in (a.curated or {}).items():
        if not isinstance(rec, dict):
            continue
        paper = str(rec.get("stem") or key).split("::", 1)[0]
        scenario = key.split("::", 1)[1] if "::" in key else "reference"
        recs.append({
            "key": key, "stem": paper, "scenario": scenario,
            "model_id": rec.get("model_id") or _model_id({}, drug_name, paper, scenario),
            "review": {}, "interpret": rec, "validate": {},
            "screen": (a.screen or {}).get(paper) or {},
            "locate": (a.locate or {}).get(paper) or {},
            "stale": False, "reviewed_at": None, "upstream_at": a.upstream_time(paper),
            "citation": _citation_for(paper, a.pubmed, getattr(a, "papers", None),
                                      Path(getattr(a, "dir", ".")) / "extracted"),
            "review_status": None, "validate_status": "curated",
            "effective_status": "curated", "has_review": False,
            "curated": True,
        })
    # Checked by a person through the ground truth: a record whose values the comparison with
    # the hand-made truth of its paper confirms (compare_truth → _crosstruth.yaml, reliability
    # 'confirmed') is Curated (human-checked) whatever the reviewer said — the truth IS a
    # person's reading of the paper, and these values agree with it. The reviewer's verdict is
    # kept beside it ('status_before_truth').
    for r in recs:
        if r.get("curated"):
            continue
        cc = _truth_check(a, r)
        if cc.get("reliability") == "confirmed":
            r["status_before_truth"] = r["effective_status"]
            r["effective_status"] = "curated"
            r["truth_confirmed"] = cc
    recs.sort(key=lambda r: (_status_order(r["effective_status"]), r["stem"], r["scenario"]))
    return recs


# ── parameter rows (interpret ← transcribe join) ──────────────────────────────


def _covariate_text(effs) -> str:
    if not effs:
        return "—"
    parts = []
    for e in effs:
        form = e.get("form", "?")
        cov = e.get("covariate", "?")
        theta = e.get("theta")
        ref = e.get("reference_category") or e.get("center")
        seg = f"{form} on {cov}={theta}"
        if ref:
            seg += f" ({ref})"
        parts.append(seg)
    return "; ".join(parts)


def _iiv_text(p: dict) -> str:
    iiv = p.get("iiv")
    if not iiv:
        return ""
    if isinstance(iiv, dict):
        return _cell(f"{iiv.get('value')} ({iiv.get('rse_percent')}% RSE)")
    return _cell(iiv)


# ══════════════════════════════════════════════════════════════════════════════
#  RENDERERS
# ══════════════════════════════════════════════════════════════════════════════

def _render_identity(a: Artifacts, slug: str) -> str:
    m, db = a.manifest, a.drugbank
    L = []
    L.append(f"- **generic name:** {_txt(m.get('generic_name'))}")
    atc = m.get("atc_codes") or []
    # A toxin has no ATC code by nature, and a drug without one is investigational: "not
    # captured" read as a gap in the pipeline in both cases.
    from pharmacolib import paths as _p
    if atc:
        L.append(f"- **ATC codes:** {', '.join(f'`{c}`' for c in atc)}")
    elif not _p.toxin_mode():
        L.append("- **ATC codes:** none (no WHO ATC code)")
    dbid = m.get("drugbank_id")
    ids = []
    tid = (a.manifest or {}).get("t3db_id") or (a.manifest or {}).get("accession")
    if _is_toxin(a) and tid:
        # a toxin's reference database is T3DB; DrugBank only when T3DB links one
        ids.append(f"**T3DB:** [{tid}](http://www.t3db.ca/toxins/{tid})")
        if dbid:
            ids.append(f"**DrugBank:** [{dbid}](https://go.drugbank.com/drugs/{dbid})")
    else:
        ids.append(f"**DrugBank:** [{dbid}](https://go.drugbank.com/drugs/{dbid})" if dbid
                   else "**DrugBank:** none")
    cid = m.get("pubchem_compound_id")
    ids.append(f"**PubChem:** [CID {cid}](https://pubchem.ncbi.nlm.nih.gov/compound/{cid})" if cid
               else "**PubChem:** none")
    L.append("- " + " · ".join(ids))
    if m.get("molecular_weight"):
        L.append(f"- **molar mass:** {_txt(m.get('molecular_weight'))} g/mol"
                 + (f" ({_txt(m.get('molecular_formula'))})" if m.get("molecular_formula") else "")
                 + " — DrugBank")
    groups = db.get("groups") or []
    from pharmacolib import publish_profile as _pp
    # DrugBank status groups: a drug's, not a toxin's; from DrugBank's full database, so not
    # in the public build (publish_profile)
    if _pp.drugbank_allowed() and not (_is_toxin(a) and not groups):
        L.append(f"- **groups:** {_txt(', '.join(map(str, groups))) if groups else 'not captured'}")
    L.append("")
    return "\n".join(L)


def _prose(v) -> str:
    """Normalise trusted DrugBank prose without escaping its inline markup."""
    s = "" if v is None else str(v)
    return s.replace("\r\n", "\n").replace("\r", "\n").strip()


def _is_toxin(a: Artifacts) -> bool:
    return str(getattr(getattr(a, "dir", None), "name", "") or "").startswith("toxin_")


def _render_about(a: Artifacts) -> str:
    """Keep existing sourced summaries; fall back to attributed DrugBank or wiki prose. A toxin
    has no DrugBank entry: its About comes from toxin_about (Wikipedia/Wikidata matched by the
    T3DB identifiers, plus T3DB's short toxicology facts)."""
    from pharmacolib import drug_about
    if _is_toxin(a):
        from pharmacolib import toxin_about
        body = toxin_about.markdown(a.dir)
        return f"## About\n\n{body}" if body else ""
    body = drug_about.markdown(a.dir) if getattr(a, "dir", None) else ""
    if body:
        return f"## About\n\n{body}"
    db = a.drugbank
    from pharmacolib import publish_profile as _pp
    # DrugBank's own prose only in the local build; the public one falls back to the wiki
    if not _pp.drugbank_allowed() or not any(_prose(db.get(k)) for k in ("description", "indication")):
        return _render_wiki_about(a)
    L = ["## About", ""]
    for field, title in (("description", "Description"), ("indication", "Indication")):
        if db.get(field):
            L.append(f"**{title}.** {_prose(db.get(field))}")
            L.append("")
    dbid = (a.manifest or {}).get("drugbank_id") or db.get("drugbank_id")
    url = "https://go.drugbank.com/drugs/" + str(dbid) if dbid else "https://go.drugbank.com"
    label = "DrugBank " + str(dbid) if dbid else "DrugBank"
    L += [f'<p><small>Source: <a href="{_attr(url)}">{html.escape(label)}</a> · '
          '<a href="https://go.drugbank.com/releases/latest">DrugBank licence</a>, not for '
          'redistribution</small></p>', ""]
    return "\n".join(L)


# Reference values: the NUMBERS (with units) in DrugBank's PK fields, without its wording. Each
# row keeps only numbers carrying a unit of that quantity's kind, so a dose ('75 mg') or a
# fraction bound to red cells ('10 to 20%' in the Vd text) cannot pose as the value.
_RV_NUM = r"\d{1,3}(?:,\d{3})+(?:\.\d+)?|\d+(?:\.\d+)?"
_RV_RANGE = rf"(?:{_RV_NUM})(?:\s*(?:±|-|–|to)\s*(?:{_RV_NUM}))?"
_RV_FIELDS = (
    ("volume_of_distribution", "Volume of distribution",
     r"L/kg|mL/kg|L/m2|L/m²|mL|L|litres?|liters?", None),
    ("clearance", "Clearance",
     r"mL/min/kg|mL/min/1\.73\s?m2|mL/min|L/h/kg|L/hr/kg|mL/h/kg|L/h|L/hr|L/day|mL/h", None),
    ("half_life", "Half-life", r"hours?|hrs?|h|minutes?|mins?|min|days?|weeks?", None),
    ("protein_binding", "Protein binding", r"%", None),
    ("absorption", "Absorption / bioavailability", r"%", r"bioavailab|absorb"),
)
_RV_UNIT = {"l": "L", "ml": "mL", "litre": "L", "litres": "L", "liter": "L", "liters": "L",
            "l/hr": "L/h", "l/hr/kg": "L/h/kg", "hour": "h", "hours": "h", "hr": "h",
            "hrs": "h", "minute": "min", "minutes": "min", "mins": "min", "day": "d",
            "days": "d", "week": "wk", "weeks": "wk"}


def _rv_numbers(text: str, units: str, keep: str | None) -> list[str]:
    out: list[str] = []
    t = re.sub(r"\[[A-Z]\d+\]|<[^>]+>", " ", str(text or ""))
    for sent in re.split(r"(?<=[.;])\s+", t):
        if keep and not re.search(keep, sent, re.I):
            continue
        # '10% to 25%': the unit repeated on both ends is one range
        sent = re.sub(rf"({_RV_NUM})\s*(?:{units})\s*(-|–|to)\s*(?=(?:{_RV_NUM})\s*(?:{units}))",
                      r"\1 \2 ", sent, flags=re.I)
        for m in re.finditer(rf"({_RV_RANGE})\s*({units})(?![A-Za-z/])", sent, re.I):
            val = re.sub(r"\s*(?:-|–|to)\s*", "–", m.group(1))
            val = re.sub(r"\s*±\s*", " ± ", val)
            u = _RV_UNIT.get(m.group(2).lower(), m.group(2))
            item = f"{val} {u}" if u != "%" else f"{val} %"
            if item not in out:
                out.append(item)
    return out[:6]


def _render_wiki_about(a: Artifacts) -> str:
    """Offline fallback from explicitly linked, cached wiki sources; no name guesses."""
    from pharmacolib.inputs.wiki_about import (
        first_paragraph, matched_sources, references, wikipedia_title, wikipedia_url,
    )
    wiki, data = getattr(a, "wikipedia", {}), getattr(a, "wikidata", {})
    title, entity = references(a.manifest, a.drugbank, wiki, data)
    wiki_matches, data_matches = matched_sources(title, entity, wiki, data)
    paragraph = first_paragraph(wiki.get("extract")) if wiki_matches else ""
    source = "Wikipedia"
    if not paragraph:
        paragraph = first_paragraph(data.get("description")) if data_matches else ""
        source = "Wikidata"
    links = []
    if title:
        article = wikipedia_title(wiki.get("title")) if wiki_matches else title
        revision = wiki.get("revision_id") if wiki_matches else None
        links.append(f'<a href="{html.escape(wikipedia_url(article, revision), quote=True)}">Wikipedia</a>')
    if entity:
        links.append(f'<a href="https://www.wikidata.org/wiki/{entity}">Wikidata</a>')
    if not links:
        return ""
    L = ["## About", ""]
    if paragraph:
        L += [f'<p><b>Description ({source}).</b> {html.escape(paragraph)}</p>', ""]
    else:
        L += ["_Introductory text not cached; see the linked source._", ""]
    attribution = 'Source: ' + ' · '.join(links)
    if paragraph and source == "Wikipedia":
        attribution += ' · <a href="https://creativecommons.org/licenses/by-sa/4.0/">CC BY-SA 4.0</a>'
    elif paragraph:
        attribution += ' · <a href="https://creativecommons.org/publicdomain/zero/1.0/">CC0</a>'
    L += [f"<p><small>{attribution}</small></p>", ""]
    return "\n".join(L)


_OA_SOURCES = {"europepmc", "unpaywall", "semantic_scholar", "openalex", "core", "pmc", "s2"}


def _paper_stats(a: Artifacts) -> dict:
    """Corpus counts: papers (PDFs), GROBID/JATS full-text (TEI, classified by grobid marker),
    OA/non-OA (pdf_source), NONMEM (interpret records with a control_stream evidence)."""
    pdfs = sorted(a.papers.glob("*.pdf")) if a.papers.is_dir() else []
    ext = a.dir / "extracted"
    teis = sorted(ext.glob("*_extracted.tei.xml")) if ext.is_dir() else []
    grobid = 0
    for t in teis:
        try:
            grobid += 1 if "grobid" in t.read_text(errors="ignore")[:4000].lower() else 0
        except Exception:
            pass
    oa = nonoa = 0
    for m in (a.papers.glob("*_metadata.yaml") if a.papers.is_dir() else []):
        stem = m.name[:-len("_metadata.yaml")]
        if not (a.papers / f"{stem}.pdf").is_file():
            continue
        src = ""
        try:
            for ln in m.read_text(errors="ignore").splitlines():
                if ln.startswith("pdf_source:"):
                    src = ln.split(":", 1)[1].strip()
                    break
        except Exception:
            pass
        if src in _OA_SOURCES:
            oa += 1
        elif src:
            nonoa += 1
    nonmem = 0
    for rec in (a.interpret or {}).values():
        blob = json.dumps(rec, default=str)
        if "control_stream" in blob or "NONMEM control" in blob:
            nonmem += 1
    return {"papers": len(pdfs), "grobid": grobid, "jats": len(teis) - grobid,
            "oa": oa, "nonoa": nonoa, "nonmem": nonmem}


def _fmt_elapsed(a: Artifacts) -> str:
    """Extraction wall-time from _token_usage.yaml's recorded elapsed_s (written by the scholar
    agent for the run that produced it — a real duration artifact, not a file mtime). Older
    caches without elapsed_s show 'not captured' rather than a cross-run guess."""
    secs = (a.token_usage or {}).get("elapsed_s")
    if not isinstance(secs, (int, float)) or secs < 0:
        return "not captured"
    h, rem = divmod(int(secs), 3600)
    m, s = divmod(rem, 60)
    return f"{h}:{m:02d}:{s:02d}" if h else f"{m}:{s:02d}"


def _effective_counts(records: list[dict], *, status_key: str = "effective_status",
                      by_paper: bool = False) -> tuple[int, int, int]:
    """(extracted, rejected, other) for page stats, the sidebar and the ledger, from one
    effective verdict source: reviewer when fresh, else validate."""
    # "extracted" is every record with values a reader can open that was not rejected: in the
    # public vocabulary (STATUS.md) Curated, Reproduces paper, Reproduces with caveats, Not
    # simulated and Needs review. Rejected is its own bucket; "other" is a status outside the
    # vocabulary — PGx evidence_only, a record whose status was not captured — which carries
    # no finding. A record count, not a trust count: the badge on each record says how far it
    # was checked. Counting only the checked records made the sidebar show tolvaptan as
    # (0/1/1) beside eight popPK records on its page, while the ledger counted the scholar's
    # own validate cache, so the two disagreed whenever the reviewer did.
    def bucket(row):
        t = _vocab.term(str(row.get(status_key) or ""))
        if t is None:
            return "other"
        return "rejected" if t == "rejected" else "extracted"

    statuses = [bucket(r) for r in records]
    if by_paper:
        rank = {"extracted": 3, "rejected": 2, "other": 1}
        best = {}
        for row, value in zip(records, statuses):
            paper = str(row.get("stem") or row.get("key") or "").split("::", 1)[0]
            if paper not in best or rank[value] > rank[best[paper]]:
                best[paper] = value
        statuses = list(best.values())
    return tuple(statuses.count(k) for k in ("extracted", "rejected", "other"))


def _render_stats_row(a: Artifacts, recs: list[dict]) -> str:
    """One-row summary using the same effective status as the domain tables."""
    tu = a.token_usage or {}
    tot = tu.get("total") or {}
    _ts = _parse_ts(tu.get("updated_at"))
    extracted_at = _cell(_ts.strftime("%Y-%m-%d %H:%M") if _ts else "not captured")
    pk = "/".join(map(str, _effective_counts(recs)))
    pd = "/".join(map(str, _effective_counts(_pd_records(a), status_key="status")))
    pgx = "/".join(map(str, _effective_counts(_pgx_records(a), status_key="status")))
    toks = f"{tot.get('in', 0):,}/{tot.get('out', 0):,}" if tot else "not captured"
    # Prefer the explicit backend/model the run recorded; fall back to the per-model token keys.
    if tu.get("backend") or tu.get("model"):
        llm = " / ".join(x for x in (tu.get("backend"), tu.get("model")) if x)
    else:
        llm = ", ".join(sorted((tu.get("by_model") or {}).keys())) or "not captured"
    ps = _paper_stats(a)
    L = ["## Extraction summary", "",
         "| extracted at | time | popPK e/r/o | PD e/r/o (paper) | PGx e/r/o | tokens in/out | "
         "LLM | papers | GROBID/JATS | OA/non-OA | NONMEM |",
         "|---|---|---|---|---|---|---|---|---|---|---|",
         "| " + " | ".join([
             extracted_at, _cell(_fmt_elapsed(a)), pk, pd, pgx, _cell(toks), _cell(llm),
             str(ps["papers"]), f"{ps['grobid']}/{ps['jats']}", f"{ps['oa']}/{ps['nonoa']}",
             str(ps["nonmem"]),
         ]) + " |", ""]
    return "\n".join(L)


def _clip(s: str, n: int) -> str:
    s = str(s or "").strip()
    return s if len(s) <= n else s[:n - 1].rstrip() + "…"


# A journal field often arrives with the bibliographic tail attached, e.g.
# "Veterinary anaesthesia and analgesia 50(6):477–484". The volume/issue/pages carry no
# identifying value in a one-line cell, so they are stripped before clipping.
_JOURNAL_TAIL = re.compile(r"\s+\d+\s*(\(\d+[^)]*\))?\s*[:;,].*$|\s+\d+\s*\(\d+[^)]*\)\s*$")


def _short_journal(journal: str, n: int = 28) -> str:
    return _clip(_JOURNAL_TAIL.sub("", str(journal or "").strip()), n)


def short_citation(authors, title, journal, year, *, fallback_author: str = "") -> str:
    """One-line citation: '{author} et al., {title}, {journal} ({year})'.

    ONE form everywhere — the popPK / PD / PGx record tables and both manual-fetch queues —
    so the same paper reads identically wherever it appears. A single author is named alone;
    more than one collapses to the first plus 'et al.', which is what makes the cell short
    enough to sit beside other columns.
    """
    if isinstance(authors, str):
        authors = [x.strip() for x in re.split(r"[;,]", authors) if x.strip()]
    authors = [str(a).strip() for a in (authors or []) if str(a).strip()]
    if authors:
        names = authors[0] + (" et al." if len(authors) > 1 else "")
    else:
        names = fallback_author or ""
    # comma-separated: author, title, journal — then the year parenthesised on the end
    head = ", ".join(p for p in (names, _clip(title or "", 40), _short_journal(journal)) if p)
    out = " ".join(p for p in (head, f"({year})" if year else "") if p)
    return out or "—"


def _short_cite(r: dict) -> str:
    """The record tables' citation cell. Falls back to the stem surname when no PubMed
    author was matched."""
    cit = r.get("citation") or {}
    stem_author, ystem = _split_stem(r.get("stem") or "")
    return _cell(short_citation(cit.get("authors"), cit.get("title"), cit.get("journal"),
                                cit.get("year") or ystem, fallback_author=stem_author))


def _pk_status_cell(r: dict, a: "Artifacts | None" = None, slug: str = "") -> str:
    """Status badge (plus the cross-check badge when a second model read the paper), then
    (for rejected/needs-review/stale records) blocking + route_to on their own lines under
    the badge — the info previously in the separate flagged section."""
    # One trust badge per row (plus the species, which says whose data it is); the
    # cross-check badge is on the record page, under Evidence & review.
    sp = _species_badge(slug, r["stem"]) if slug else ""
    parts = [(_badge(r["effective_status"], r["stale"]) + sp).replace("|", "/")]
    # 'accepted (caveats)' is the one accepted status that withholds something. Name the
    # caveat here, the way a blocking reason is named for a flagged record, so the table does
    # not force a click to learn what the word means.
    for reason, text in _caveat_lines(r["review"]):
        parts.append(f"<sub>caveat: {_cell(_clip(text, 110))}</sub>")
    flagged = r["stale"] or r["effective_status"] in ("rejected", "needs_review", "route_to_review",
                                                      "model_quarantined")
    if flagged:
        rv = r["review"]
        src = rv if (rv and not r["stale"]) else r["validate"]
        if r["stale"]:
            parts.append(f"<sub>stale — current check: {_cell(_status_label(r['validate_status']))}</sub>")
        for b in (src.get("blocking_reasons") or [])[:2]:
            parts.append(f"<sub>blocking: {_cell(_clip(b, 80))}</sub>")
        # route_to (engineer_replication, human_review, …) is the pipeline's next hop, not
        # something a reader can act on; the reviewer guidance on the record page says why.
    return "<br>".join(parts)


def _doi_link(r: dict) -> str:
    """DOI cell as a link, or '—' when unmatched."""
    doi = (r.get("citation") or {}).get("doi")
    return f"[{_cell(doi)}](https://doi.org/{_cell(doi)})" if doi else "—"


_EXCLUDED_PIDS = {"Q900", "Q100"}      # equation variables / unlinked rows are not parameters


def _param_counts(interp: dict) -> tuple[int, int]:
    """(structural parameters with a value, covariate effects) of a popPK record."""
    ps = interp.get("parameters") or []
    n = sum(1 for p in ps if p.get("parameter_id") and p.get("parameter_id") not in _EXCLUDED_PIDS
            and _has_value(p))
    cov = sum(1 for p in ps if p.get("parameter_id") == "Q900" and p.get("form"))
    return n, cov


def _model_structure(a: "Artifacts | None", r: dict) -> dict:
    """What the record's model IS, read from the model the engineer built (the template its
    .mo extends and the compartments it fills), else from the interpret topology.

    {short: table cell, long: sentence for the detail page, template: class name or None,
     built: bool}."""
    interp = r.get("interpret") or {}
    text = ""
    if a is not None:
        for sub in ("", "_needs_review"):
            mo = a.dir / "models" / "modelica" / sub / f"{r['model_id']}.mo"
            if mo.is_file():
                text = mo.read_text(encoding="utf-8", errors="replace")
                break
    m = re.search(r"extends\s+[\w.]*\.((?:PK|PD|TK)_\w+)\s*\(", text)
    tmpl = m.group(1) if m else None
    if not tmpl:
        topo = str(interp.get("topology_template") or "")
        n = {"1C": 1, "2C": 2, "3C": 3}.get(topo)
        base = (f"{n}-compartment" if n else
                {"parent_metabolite": "parent + metabolite", "general_linear": "general linear",
                 "manual_model_class": "nonlinear / manual", "route_to_review": "nonlinear / manual",
                 "retention": "retention function"}
                .get(topo, topo or "—"))
        return {"short": f"{base} (no model)", "long": f"{base}; no model was built for this "
                f"record", "template": None, "built": False}
    from pharmacolib.export.fmu import parameters_from_text
    p = parameters_from_text(text)
    iv = bool(re.search(r"\bredeclare\b", text))
    mm = re.match(r"PK_(\d)C(_enteral)?$", tmpl)
    if mm:
        route = "oral" if mm.group(2) else "IV"
        short = f"{mm.group(1)}-compartment, {route}"
        return {"short": short, "long": f"{short} mammillary model", "template": tmpl, "built": True}
    if tmpl.startswith("PK_3M_"):
        names = [str(x.get("name")) for x in (interp.get("metabolites") or [])[:2]]
        hepatic = tmpl == "PK_3M_3C"
        vols = ("Vd1", "Vd2", "Vd3")
        n_par = sum(1 for v in vols if p.get(v, 0) > 0)
        mets = []
        for i, nm in enumerate(names, start=1):
            k = sum(1 for j in (1, 2, 3) if p.get(f"Vd{j}m{i}", 0) > 0)
            if k:
                mets.append((nm, k))
        par = (f"parent {n_par - 1}-cmt + liver" if hepatic else f"parent {n_par}-cmt")
        short = f"{par} + {len(mets)} metabolite{'s' if len(mets) != 1 else ''} (" \
                + ", ".join(f"{k}-cmt" for _, k in mets) + ")"
        long = (f"parent–metabolite model: parent with {n_par - 1 if hepatic else n_par} "
                f"compartment(s){' plus a liver compartment (first pass)' if hepatic else ''}; "
                + "; ".join(f"metabolite {nm}: {k} compartment(s)" for nm, k in mets)
                + f"; formed {'in the liver' if hepatic else 'from the central compartment'}"
                + f"; {'IV' if iv else 'oral'} dose")
        return {"short": short, "long": long, "template": tmpl, "built": True}
    if tmpl == "PK_General_Linear":
        n = re.search(r"nComp\s*=\s*(\d+)", text)
        short = f"{n.group(1) if n else '?'}-compartment general linear"
        return {"short": short, "long": short + " model (non-mammillary edges)", "template": tmpl,
                "built": True}
    if tmpl == "PK_Parent_Metabolite":             # retired template; older quarantined .mo files
        short = "parent + 1 metabolite (1-cmt each)"
        return {"short": short, "long": "parent–metabolite composite: parent and metabolite one "
                "compartment each, first-order formation", "template": tmpl, "built": True}
    if tmpl == "TK_Retention":
        n = re.search(r"nPool\s*=\s*(\d+)", text)
        k = n.group(1) if n else "?"
        short = f"retention, {k} pool{'s' if k != '1' else ''}"
        return {"short": short, "long": f"whole-body retention function, {k} exponential "
                f"pool{'s' if k != '1' else ''} (burden and retained fraction; no volume)",
                "template": tmpl, "built": True}
    if tmpl == "PK_1C_MichaelisMenten":
        short = "1-compartment, Michaelis–Menten"
        return {"short": short, "long": short + " elimination", "template": tmpl, "built": True}
    return {"short": tmpl, "long": tmpl, "template": tmpl, "built": True}


def _model_availability(slug: str, model_id: str | None) -> dict:
    """Whether a record's link leads to a model and a simulator: 'simulator' (the in-browser
    simulator's parameter file exists — so the model does too), 'model' (a Modelica model,
    no simulator), 'held back' (built, but quarantined: a core parameter had no value),
    'none'."""
    from pharmacolib import paths as _p
    d = _p.find_drug_dir(_slug(slug)) if model_id else None
    if d is None:
        return {"kind": "none", "cell": "—",
                "line": "No model was generated from this record."}
    mdir = d / "models" / "modelica"
    if (d / "models" / "fmu_params" / f"{model_id}_params.json").is_file():
        return {"kind": "simulator", "cell": "▶ model + simulator",
                "line": "Model and browser simulation available in **Models** and **Simulation**."}
    if (mdir / f"{model_id}.mo").is_file() or (mdir / "pd" / f"{model_id}.mo").is_file():
        return {"kind": "model", "cell": "model (no simulator)",
                "line": "Model available in **Models**; browser simulation unavailable."}
    if (mdir / "_needs_review" / f"{model_id}.mo").is_file():
        return {"kind": "held back", "cell": "held back",
                "line": "Model withheld: a core parameter is unspecified."}
    return {"kind": "none", "cell": "—", "line": "No model was generated from this record."}


# ── drug-page summary: forest plots across studies ────────────────────────────

# The parameters a reader compares across papers, by Q-code, each shown in ONE display unit
# converted from value_si (SI base units). Apparent (/F) codes are kept apart from the
# absolute ones by their own label, never merged.
_XSTUDY = (
    ("CL", ("Q22", "Q27"), "L/h", 3.6e6),
    ("V", ("Q61", "Q63", "Q76", "Q290"), "L", 1e3),
    ("ka", ("Q49",), "1/h", 3600.0),
    ("t½", ("Q57",), "h", 1 / 3600.0),
    ("F", ("Q40",), "", 1.0),
)


def _is_parent(p: dict, names: set) -> bool:
    """A row of the drug itself, not of a metabolite (untagged rows are the parent's)."""
    c = str(p.get("compound") or "").strip().lower()
    return not c or c in names


def _per_kg(p: dict) -> bool:
    return bool(re.search(r"kg", str(p.get("unit_verbatim") or ""), re.I))


def _volume_per_kg(r: dict) -> bool | None:
    """Whether the paper reported the parent's central volume per kg body weight: True, False,
    or None when the record carries no volume row to tell."""
    rows = [p for p in (r.get("interpret") or {}).get("parameters") or []
            if p.get("parameter_id") in _XSTUDY[1][1] and _has_value(p)
            and not str(p.get("compound") or "").strip()]
    if not rows:
        return None
    return any(_per_kg(p) for p in rows)


def _study_population(interp: dict | None) -> dict:
    """interpret's study_population as a dict; a few records carry a bare string there
    (clopidogrel: the population's label), read as {"label": that string}."""
    sp = (interp or {}).get("study_population") or {}
    if isinstance(sp, str):
        return {"label": sp}
    return sp if isinstance(sp, dict) else {}


def _population_of(r: dict) -> tuple[str, object]:
    sp = _study_population(r.get("interpret"))
    pop = sp.get("label") or (r.get("interpret") or {}).get("population") \
        or (r.get("screen") or {}).get("population") or ""
    return str(pop), _n_subjects(sp)


def _is_healthy(r: dict) -> bool:
    sp = _study_population(r.get("interpret"))
    text = f"{_population_of(r)[0]} {sp.get('condition') or ''}".lower()
    return "healthy" in text or "volunteer" in text


def _xstudy_rows(a: "Artifacts", slug: str, recs: list[dict]) -> list[dict]:
    """One row per (record, parameter) for the cross-study table, rejected records left out."""
    names = {n.lower() for n in _drug_names(a, slug)}
    out = []
    for r in recs:
        if _vocab.term(r["effective_status"]) == "rejected":
            continue
        pop, n = _population_of(r)
        sp = _species_of(slug, r["stem"]).get("species")
        for p in (r.get("interpret") or {}).get("parameters") or []:
            if not (p.get("parameter_id") and _has_value(p) and _is_parent(p, names)):
                continue
            for label, codes, unit, factor in _XSTUDY:
                if p["parameter_id"] not in codes:
                    continue
                si = p.get("value_si")
                if label == "F":
                    try:
                        disp = float(p["value"])
                        disp = disp / 100.0 if disp > 1.0 else disp     # 85 % → 0.85
                    except (TypeError, ValueError):
                        disp = None
                else:
                    disp = si * factor if isinstance(si, (int, float)) else None
                out.append({"param": label, "name": p.get("name") or label, "unit": unit,
                            "value": disp, "per_kg": _per_kg(p),
                            "reported": f"{p.get('value')} {p.get('unit_verbatim') or ''}".strip(),
                            "pop": pop, "n": n, "species": sp, "r": r})
    order = {lab: k for k, (lab, *_rest) in enumerate(_XSTUDY)}
    out.sort(key=lambda x: (order[x["param"]], str(x["name"]), x["value"] is None,
                            x["value"] if x["value"] is not None else 0, x["r"]["stem"]))
    return out


def _forest_svg(rows: list[dict], param: str) -> str:
    """A static forest plot (log axis) of one parameter across studies: one dot per record,
    coloured by status. Deterministic — fixed geometry, values rounded to 4 figures."""
    pts = [x for x in rows if x["param"] == param and isinstance(x["value"], (int, float))
           and x["value"] > 0]
    if len(pts) < 2:
        return ""
    import math
    lo = math.floor(math.log10(min(x["value"] for x in pts)))
    hi = math.ceil(math.log10(max(x["value"] for x in pts)))
    hi = hi if hi > lo else lo + 1
    W, left, right, rowh, top = 560, 190, 20, 16, 22
    H = top + rowh * len(pts) + 26
    span = W - left - right

    def X(v):
        return left + span * (math.log10(v) - lo) / (hi - lo)

    color = {"curated": "#2e7d32", "reproduces": "#2e7d32", "caveats": "#66bb6a",
             "not_simulated": "#78909c", "needs_review": "#ef6c00"}
    unit = pts[0]["unit"]
    out = [f'<svg class="pk-forest" xmlns="http://www.w3.org/2000/svg" width="{W}" height="{H}" '
           f'viewBox="0 0 {W} {H}" role="img" aria-label="{html.escape(param)} across studies">',
           f'<text x="{left}" y="14" font-size="12" font-weight="600">{html.escape(param)} ({unit}, log scale)</text>']
    for k in range(lo, hi + 1):
        x = X(10 ** k)
        out.append(f'<line x1="{x:.1f}" y1="{top - 4}" x2="{x:.1f}" y2="{H - 22}" stroke="#ddd"/>')
        out.append(f'<text x="{x:.1f}" y="{H - 8}" font-size="10" text-anchor="middle">{10.0 ** k:g}</text>')
    for i, x in enumerate(pts):
        y = top + rowh * i + rowh / 2
        lab = f"{x['r']['stem']} · {x['name']}" + (" ·/kg" if x["per_kg"] else "")
        c = color.get(_vocab.term(x["r"]["effective_status"]) or "", "#78909c")
        out.append(f'<text x="{left - 6}" y="{y + 4:.1f}" font-size="11" text-anchor="end">{html.escape(lab[:34])}</text>')
        out.append(f'<circle cx="{X(x["value"]):.1f}" cy="{y:.1f}" r="4" fill="{c}">'
                   f'<title>{html.escape(lab)}: {x["value"]:.4g} {unit}</title></circle>')
    out.append("</svg>")
    return "".join(out)


def _reference_record(a: "Artifacts", slug: str, recs: list[dict]) -> dict | None:
    """The drug's "start here" model, chosen deterministically among the records that run in
    the browser: status first — Curated, then Reproduces paper, then Reproduces with caveats,
    then Not simulated, then Needs review (status_vocab.ORDER; rejected never) — then a
    healthy population, then a human study, then values from the paper rather than a review,
    then the paper stem."""
    rank = {t: k for k, t in enumerate(_vocab.ORDER)}
    cands = []
    for r in recs:
        t = _vocab.term(r["effective_status"])
        if t in (None, "rejected") or _model_availability(slug, r["model_id"])["kind"] != "simulator":
            continue
        params = (r.get("interpret") or {}).get("parameters") or []
        from_review = any(str(p.get("link_method") or "").startswith("review") for p in params)
        human = _species_of(slug, r["stem"]).get("species") == "human"
        cands.append(((rank.get(t, 9), not _is_healthy(r), not human, from_review,
                       r["stem"], r["scenario"] or ""), r))
    return min(cands, key=lambda c: c[0])[1] if cands else None


def _render_cross_study(a: "Artifacts", slug: str, recs: list[dict]) -> str:
    """The drug page's summary: where to start, then a forest plot each of CL and V across
    every non-rejected popPK record, in one display unit each. Values given per kg are shown
    at 70 kg and marked ·/kg; values whose unit did not convert are left out of the plot."""
    rows = _xstudy_rows(a, slug, recs)
    ref = _reference_record(a, slug, recs)
    L = []
    if ref:
        pop, n = _population_of(ref)
        L += ["## Start here", "",
              f"> **{_txt(_record_label(ref))}** — {_badge(ref['effective_status'], ref['stale'])} "
              f"{_txt(pop) or 'population not captured'}"
              + (f", n = {_txt(n)}" if n else "")
              + f". [Run it in the simulator](drugs/{_page_dir(slug)}/{ref['model_id']}.md?tab=Simulation)"
              f" · [record](drugs/{_page_dir(slug)}/{ref['model_id']}.md)", "",
              "<sub>Chosen automatically: the best-status record that runs in the browser, "
              "preferring a healthy, human population and values taken from the paper.</sub>", ""]
    # Only the forest plots of CL and V: the per-record table that used to sit above them
    # repeated the records table and the record pages, and buried the plots (removed
    # 2026-11-04). A drug with fewer than two convertible values of either gets no section.
    figs = [f for f in (_forest_svg(rows, "CL"), _forest_svg(rows, "V")) if f]
    if not figs:
        return "\n".join(L)
    L += ["## Parameters across studies", "",
          '<div class="pk-forest-row">' + "".join(figs) + "</div>", ""]
    notes = ["One dot per record, coloured by status; values converted from the record's SI "
             "value to one unit per parameter."]
    if any(x["per_kg"] for x in rows if x["param"] in ("CL", "V")):
        notes.append("·/kg: given per kg in the paper, shown for a 70 kg adult.")
    L += ["<sub>" + " ".join(notes) + " Rejected records are left out.</sub>", ""]
    return "\n".join(L)


def _record_filter_attrs(slug: str, r: dict) -> str:
    """Data attributes the site's record filter reads (pk-record-panel.js): a hidden span in
    the row's first cell, since a markdown table row cannot carry attributes itself."""
    sp = str(_species_of(slug, r["stem"]).get("species") or "unknown")
    age = str(_study_population(r.get("interpret")).get("age_class") or "unknown")
    age = ("paediatric" if age in ("pediatric", "paediatric", "neonate", "infant", "child",
                                   "adolescent") else "adult" if age in ("adult", "elderly")
           else "mixed" if age == "mixed" else "unknown")
    status = _vocab.label(r["effective_status"])
    sim = "yes" if _model_availability(slug, r["model_id"])["kind"] == "simulator" else "no"
    return (f'<span class="pk-rf" hidden data-species="{_attr(sp)}" data-age="{age}" '
            f'data-status="{_attr(status)}" data-sim="{sim}"></span>')


def _render_records_table(recs: list[dict], slug: str, a: "Artifacts | None" = None) -> str:
    """One row per paper, its other records (scenarios, estimation methods, dose arms) nested
    beneath it as ↳ rows; papers ordered by their best record's status, then stem. Each row
    carries the attributes the site's filter reads."""
    L = ["## popPK records", "",
         "| status | detail | model | model structure | params | citation | doi |",
         "|---|---|---|---|---|---|---|"]
    groups: dict = {}
    for r in recs:                        # recs arrive status-sorted: first = best of the paper
        groups.setdefault(r["stem"], []).append(r)
    for stem, rs in sorted(groups.items(),
                           key=lambda kv: (_status_order(kv[1][0]["effective_status"]), kv[0])):
        for k, r in enumerate(rs):
            detail_href = f"drugs/{_page_dir(slug)}/{r['model_id']}.md"
            ms = _model_structure(a, r)
            n, cov = _param_counts(r.get("interpret") or {})
            label = _cell(_record_label(r)) if k == 0 else f"↳ {_cell(r['scenario'] or 'reference')}"
            L.append("| " + " | ".join([
                _record_filter_attrs(slug, r) + _pk_status_cell(r, a, slug),
                f"[{label}]({detail_href})",
                _model_availability(slug, r["model_id"])["cell"],
                _cell(ms["short"]),
                f"{n}" + (f" (+{cov} cov.)" if cov else ""),
                _short_cite(r) if k == 0 else "",
                _doi_link(r) if k == 0 else "",
            ]) + " |")
    L.append("")
    return "\n".join(L)


def _drug_names(a: "Artifacts", slug: str) -> set:
    """generic name, synonyms and brands — what a record's compound tag may call the drug."""
    m = a.manifest or {}
    names = {str(slug), str(m.get("generic_name") or "")}
    for k in ("synonyms", "brands"):
        names.update(str(n) for n in (m.get(k) or []))
    return {n for n in names if n}


def _is_excluded(r: dict) -> bool:
    """A relevance record marks a paper excluded — across domains. popPK sets relevant:false;
    PD/PGx set verdict:not_relevant (no boolean). Cover both."""
    if r.get("relevant") is False:
        return True
    return str(r.get("verdict") or "").strip().lower() in {"not_relevant", "not relevant",
                                                            "irrelevant"}


def _render_wanted_pdfs(a: Artifacts) -> str:
    """Papers that scored RELEVANT from title/abstract but whose full text was never obtained.

    Written by the scholar agent to papers/_wanted_pdfs.yaml. These are the manual-fetch
    queue: a paywalled or proxy-blocked PDF the pipeline judged worth reading. Each row
    carries a resolvable DOI link, so a reader can follow it in the browser or copy it into
    a library resolver, and the `save as` stem is the filename the pipeline expects back —
    drop the PDF in papers/ under that name and the next run picks it up.
    """
    y = _load_yaml(a.papers / "_wanted_pdfs.yaml")
    papers = (y or {}).get("papers") or []
    if not papers:
        return ""
    rank = {"poppk": 0, "pd": 1, "pgx": 2}
    papers = sorted(papers, key=lambda r: (rank.get(str(r.get("domain") or "poppk"), 9),
                                           -(r.get("relevance_score") or 0),
                                           str(r.get("stem"))))
    L = ["## Full-text requests", "",
         f"_{len(papers)} abstract-screened relevant papers lack full text. Retrieve via the DOI, "
         "save to `papers/` as `&lt;save as&gt;.pdf`, and rerun extraction._", ""]
    L.append("| save as | citation | domain | score | DOI | PubMed | why wanted |")
    L.append("|---|---|---|---|---|---|---|")
    for r in papers:
        doi = r.get("doi")
        doi_cell = (f"[{_cell(doi)}]({r.get('doi_url') or f'https://doi.org/{doi}'})"
                    if doi else "")
        pmid = r.get("pmid")
        pm_cell = (f"[{_cell(pmid)}]({r.get('pubmed_url')})"
                   if pmid and r.get("pubmed_url") else _cell(pmid))
        L.append("| " + " | ".join([
            f"`{_cell(r.get('stem'))}.pdf`",
            _cell(short_citation(r.get("authors"), r.get("title"), r.get("journal"),
                                 r.get("year"),
                                 fallback_author=_split_stem(r.get("stem") or "")[0])),
            _cell((r.get("domain") or "popPK")).replace("poppk", "popPK"),
            _cell(r.get("relevance_score")),
            doi_cell, pm_cell,
            _cell(r.get("reason")),
        ]) + " |")
    L.append("")
    if (y or {}).get("generated_at"):
        L.append(f"<sub>queue written {_stamp(y['generated_at'])}"
                 + (f" · relevance threshold {_txt(y.get('threshold'))}"
                    if y.get("threshold") is not None else "") + "</sub>")
        L.append("")
    return "\n".join(L)


def _render_excluded(a: Artifacts) -> str:
    """Screened-and-excluded papers across ALL three domains (popPK, PD, PGx). One row per
    (domain, paper) so a paper excluded in several domains is listed once per domain."""
    sources = [("popPK", a.relevance), ("PD", a.relevancepd), ("PGx", a.relevancepgx)]
    rows = []
    for domain, cache in sources:
        for stem in sorted(cache or {}):
            r = cache.get(stem) or {}
            if _is_excluded(r):
                rows.append((domain, stem, r))
    if not rows:
        return ""
    rank = {"popPK": 0, "PD": 1, "PGx": 2}
    rows.sort(key=lambda x: (x[1], rank.get(x[0], 9)))     # group by paper, domain order within
    L = ["## Screened and excluded", "",
         "| domain | paper | verdict | relevance | extractability | reason |",
         "|---|---|---|---|---|---|"]
    for domain, stem, r in rows:
        L.append("| " + " | ".join([
            domain, _cell(stem), _cell(r.get("verdict")), _cell(r.get("relevance")),
            _cell(r.get("extractability")), _cell(r.get("reason")),
        ]) + " |")
    L.append("")
    return "\n".join(L)


def _render_coverage(a: Artifacts, recs: list[dict]) -> str:
    pm = a.pubmed or {}
    total = returned = 0
    for q in pm.get("queries", []) or []:
        total += int(q.get("total_in_pubmed") or 0)
        returned += int(q.get("returned") or 0)
    n_screened = len(a.screen or {})
    n_relevant = sum(1 for v in (a.relevance or {}).values() if (v or {}).get("relevant"))
    st = _status_counts(recs)
    fb = ((pm.get("scholar_agent_fallback") or {}).get("used")
          if isinstance(pm.get("scholar_agent_fallback"), dict) else None)
    L = ["## Coverage", "",
         f"- **PubMed hits:** {total} matched, {returned} returned",
         f"- **screened:** {n_screened}  ·  **relevant:** {n_relevant}",
         f"- **records:** {len(recs)}  ·  extracted {st['extracted']}  ·  "
         f"needs review {st['needs_review']}  ·  rejected {st['rejected']}  ·  stale {st['stale']}",
         f"- **scholar-agent fallback query used:** {_txt(fb) if fb is not None else 'not captured'}",
         ""]
    return "\n".join(L)


# ── PD / PGx sections ──────────────────────────────────────────────────────────

def _pd_status(a: Artifacts, key: str) -> str:
    bmr = ((getattr(a, "reviewbiomarker", None) or {}).get(key) or {}).get("final_status")
    if bmr:
        return str(bmr)
    # The sweep reviewer's verdict (PD5) outranks the scholar's validate status once a sweep
    # model exists for the record — the same precedence the popPK table gives the reviewer.
    rv = ((getattr(a, "reviewpd", None) or {}).get(key) or {}).get("final_status")
    if rv:
        return str(rv)
    return str(((a.validatepd or {}).get(key) or {}).get("pd_validation", {})
               .get("provisional_status") or "")


def _pgx_status(a: Artifacts, key: str) -> str:
    return str(((a.validatepgx or {}).get(key) or {}).get("pgx_validation", {})
               .get("provisional_status") or "")


# What a caveat IS, in one sentence each. Deterministic — the reviewer emits a fixed
# vocabulary of advisory reasons (ADVISORY_CHECK_KINDS = {"covariate"} today), so a lookup
# says as much as a model would and always says the same thing. An unknown reason falls back
# to the reviewer's own check note, which is also deterministic.
_CAVEAT_TEXT = {
    "covariates_not_exercised":
        "Reference-individual predictions reproduce the source; covariate scenarios were not evaluated.",
    "model_not_built": "No generated model; replication was not evaluated.",
    "not_simulated": "Model available; simulation-based replication was not evaluated.",
}


def _caveat_lines(rv: dict) -> list[tuple[str, str]]:
    """[(reason, one-sentence meaning)] for a record's advisory reasons — what the 'caveats'
    in the badge actually are. The sentence is a lookup, falling back to the reviewer's own
    note for the check that raised it; no model is involved."""
    reasons = [str(x) for x in (rv or {}).get("advisory_reasons") or []]
    if not reasons:
        return []
    by_id = {str(c.get("blocking_reason") or c.get("id")): str(c.get("note") or "")
             for c in (rv.get("checks") or []) if c.get("status") == "fail"}
    return [(r, _CAVEAT_TEXT.get(r) or by_id.get(r) or "see the reviewer checks below")
            for r in dict.fromkeys(reasons)]


def _caveat_tip(rv: dict) -> str:
    """The caveat as one line, for the badge's own tooltip."""
    rows = _caveat_lines(rv)
    return " · ".join(f"{r}: {t}" for r, t in rows)


def _caveat_note(rv: dict) -> list[str]:
    """The line under the badge on a record page: what the caveat is, in words."""
    rows = _caveat_lines(rv)
    if not rows:
        return []
    if len(rows) == 1:
        reason, text = rows[0]
        return [f"> **Caveat** (`{_txt(reason)}`): {_txt(text)}", ""]
    L = ["> **Caveats:**", ""]
    L += [f"> - `{_txt(r)}` — {_txt(t)}" for r, t in rows]
    L.append("")
    return L


def _badge_legend(summary: str = "Status and cross-check definitions") -> list[str]:
    """Every badge a drug page or a record page can show, with what it means. Raw HTML for
    the same reason _legend is: docsify does not re-enter markdown inside an HTML block, and
    the first column is a rendered badge rather than a code span."""
    rows = [(f'<span class="pk-badge {_vocab.TERMS[k][1]}">{_vocab.TERMS[k][0]}</span>',
             _vocab.definition(k)) for k in _vocab.ORDER]
    rows += [
        (_badge("extracted", stale=True).split("</span> ", 1)[-1],
         "Reviewed before the paper was last screened; a new review is pending, so the status comes from the automatic checks."),
        (_XC_BADGE_LEGEND_ROWS[0][0], _XC_BADGE_LEGEND_ROWS[0][1]),
        (_XC_BADGE_LEGEND_ROWS[1][0], _XC_BADGE_LEGEND_ROWS[1][1]),
        (_XC_BADGE_LEGEND_ROWS[2][0], _XC_BADGE_LEGEND_ROWS[2][1]),
        ('<span class="pk-badge pk-badge--species">rat</span>',
         "Non-human or in-vitro evidence; parameters and simulations describe the stated experimental system."),
    ]
    body = "".join(f"<tr><td>{b}</td><td>{d}</td></tr>" for b, d in rows)
    return ["<details class=\"legend\">",
            f"<summary>{summary}</summary>",
            '<table><thead><tr><th>Badge</th><th>Definition</th></tr></thead>'
            f"<tbody>{body}</tbody></table>",
            "<p><small><b>Status</b> reports validation and review outcomes; <b>cross-check</b> "
            "reports agreement between independent extractions. Agreement does not establish "
            "plausibility, model validity, or clinical applicability.</small></p>",
            "</details>", ""]


def _legend(summary: str, rows: list[tuple], *, notes: list[tuple] = ()) -> list[str]:
    """A collapsed column legend, rendered as RAW HTML.

    Not markdown: docsify's parser does not re-enter markdown inside an HTML block, so a
    markdown table written between <details> tags renders as literal pipes. The page is
    otherwise markdown, so this is the one place that has to be hand-built.
    """
    def esc(x):
        return str(x).replace("&", "&amp;").replace("<", "&lt;").replace(">", "&gt;")

    body = "".join(
        f"<tr><td><code>{esc(c)}</code></td><td>{esc(d)}</td></tr>" for c, d in rows)
    extra = "".join(
        f"<tr><td><code>{esc(c)}</code></td><td>{esc(d)}</td></tr>" for c, d in notes)
    sep = ('<tr><th colspan="2" style="text-align:left;padding-top:10px">'
           'placeholders</th></tr>') if notes else ""
    return ["<details class=\"legend\">",
            f"<summary>{esc(summary)}</summary>",
            '<table><thead><tr><th>Field</th><th>Definition</th></tr></thead>'
            f"<tbody>{body}{sep}{extra}</tbody></table>",
            "</details>", ""]


# What every parameter row's columns mean. The vocabularies here are the ones the pipeline
# actually writes, not a guess: link_method and source were read off the KB.
_PLACEHOLDERS = [
    ("(empty cell)", "Not recorded; not equivalent to zero. A column empty in every row is not shown."),
    ("—", "Not applicable or not displayed."),
    ("not verified", "Record not accepted; displayed estimates remain unverified."),
]

_PARAM_LEGEND = [
    ("label (paper)", "Verbatim source label (label_verbatim)."),
    ("Q-code · name", "Matched ontology identifier and parameter name; e.g. Q22: clearance, Q27: CL/F, Q49: ka."),
    ("value", "Reported parameter estimate."),
    ("unit", "Verbatim source unit (unit_verbatim)."),
    ("value_si", "Normalised estimate in SI base units, 4 significant figures; absent when unit conversion is unavailable."),
    ("unit_si", "SI unit of value_si (m3/s for a clearance, m3 for a volume, 1/s for a rate constant, s for a time)."),
    ("unit_canonical", "Canonical unit associated with the parameter's Q-code."),
    ("RSE%", "Reported relative standard error (%)."),
    ("link", "Ontology-mapping method and confidence. exact/boundary/fuzzy/tv_prefix/caption_compartment/special_case: deterministic; llm/llm_confirmed/llm_corrected: LLM-assisted; review/review_gapfill: secondary-review source; boundary_relink: corrected mapping."),
    ("source", "Source location: colN (table column), other_prose (text), review (secondary source), or pgx (PGx record)."),
    ("covariates", "Parameter-specific covariate effects."),
    ("IIV", "Reported interindividual variability."),
]

_VALIDATION_LEGEND = [
    ("check", "Validation identifier. C0: structural parameters; C0b: volume or clearance/elimination; C0c: both; C1: half-life consistency; C2: covariate-effect plausibility; C3: clearance–dose–AUC consistency; C4: analytic AUC; C5: dimensional consistency."),
    ("status", "pass, fail, or skipped. Skipped checks lack required inputs and provide no validation evidence."),
    ("expected", "Source- or ontology-derived reference value."),
    ("obtained", "Value derived from the extracted record or simulation."),
    ("ratio", "Obtained/reference value."),
    ("tol", "Acceptance tolerance."),
    ("source", "Reference-value provenance."),
    ("scenario", "Evaluated covariate scenario (reviewer checks)."),
    ("note", "Evaluation or exclusion rationale."),
]

def _link_text(p: dict) -> str:
    """'exact (0.95)'; the method alone without a confidence, nothing without a method."""
    m, c = _cell(p.get("link_method")), _num(p.get("link_confidence"))
    return f"{m} ({c})" if m and c else m


def _param_role(p: dict) -> str:
    """PK (the driver's concentrations) vs PD (the effect) vs variability — a PD record's
    table mixes them: allopurinol Chu_2022's rows are allopurinol/oxypurinol clearances and
    volumes, the PK that drives the effect, not the effect itself."""
    c = str(p.get("category_id") or "")
    n = int(c[1:]) if c[1:].isdigit() else None
    if n is None or n >= 100:
        return "—"
    if n <= 9:
        return "PK (driver)"
    if n == 10:
        return "variability"
    if 11 <= n <= 14:
        return "PD (effect)"
    return "model term"


def _param_table_md(params: list[dict]) -> list[str]:
    """Compact parameter table (label / Q-code·name / value / unit / value_si / link / source),
    shared by the PD (and future) sections. Only rows with a Q-code AND a value are shown."""
    real = [p for p in (params or []) if p.get("parameter_id") and _has_value(p)]
    if not real:
        return ["_No resolved parameters._", ""]
    rows = []
    for p in real:
        srcs = p.get("source") or []
        srcs = srcs if isinstance(srcs, list) else [srcs]
        rows.append([
            _param_role(p),
            _cell(p.get("label_verbatim")),
            f"`{_cell(p.get('parameter_id'))}` · {_cell(p.get('name'))}",
            _cell(p.get("value")), _cell(p.get("unit_verbatim")), _num(p.get("value_si")),
            _si_unit_of(p), _link_text(p),
            _cell(", ".join(str(s) for s in srcs)),
        ])
    out = _md_table(["role", "label (paper)", "Q-code · name", "value", "unit", "value_si",
                     "unit_si", "link", "source"], rows, keep=("value", "unit"))
    out += _legend("Parameter definitions", _shown_legend(_PARAM_LEGEND, out),
                   notes=_PLACEHOLDERS)
    return out


def _pgx_effect_text(rec: dict) -> str:
    """A short effect string: θ per phenotype (categorical), or the form, or evidence type."""
    theta = rec.get("theta")
    if isinstance(theta, dict) and theta:
        return ", ".join(f"{_txt(k)}={_cell(v)}" for k, v in list(theta.items())[:6])
    return _txt(rec.get("form") or rec.get("evidence_type") or "—")


def _dom_record_id(prefix: str, key: str) -> str:
    """Filename-safe, bounded id for a PD/PGx record's detail page ('pd_'/'pgx_' + slug(key))."""
    return f"{prefix}_" + (re.sub(r"[^A-Za-z0-9]+", "_", key).strip("_")[:60] or "record")


# Record order on a drug page: the most authoritative first. A curated exemplar is a person's
# model and outranks everything; accepted extractions come next; anything rejected or not yet
# captured sits at the bottom, where it does not push the usable records off the top of a long
# table. Ties keep the previous order (stem, then key), so the sort is stable and a rebuild of
# unchanged artifacts still produces an identical page.
_STATUS_RANK = {"curated": 0, "curated_candidate": 1, "accepted_with_caveats": 1,
                "engineer_replication": 1, "extracted": 1, "simulated": 1,
                "needs_review": 2, "route_to_review": 2, "model_quarantined": 2, "stale": 3,
                "rejected": 4, "not captured": 5}


def _status_order(status: object) -> int:
    return _STATUS_RANK.get(str(status or "").strip(), 3)


def _pd_records(a: Artifacts) -> list[dict]:
    """Enumerate PD records ({stem}::{abbrev}) with a detail-page id, status and citation."""
    out = []
    for key in sorted(a.interpretpd or {}):
        rec = a.interpretpd.get(key) or {}
        stem = rec.get("stem") or key.split("::", 1)[0]
        out.append({"key": key, "stem": stem, "rec": rec,
                    "id": _dom_record_id("pd", key),
                    "status": _pd_status(a, key) or rec.get("status") or "not captured",
                    "citation": _citation_for(stem, a.pubmed, a.papers, a.dir / "extracted")})
    out.sort(key=lambda r: _status_order(r["status"]))
    return out


def _pgx_phenotypes_simulated(a: Artifacts, stem: str) -> bool:
    """Did the reviewer run this paper's phenotypes on its popPK model, each one moving the
    curves? True when a review of the paper carries T2_pgx_* checks and all of them pass
    (reviewer_agent.check_phenotype_scenarios)."""
    for key, entry in (a.review or {}).items():
        if str(key).split("::", 1)[0] != stem:
            continue
        pgx = [c for c in ((entry or {}).get("review") or {}).get("checks") or []
               if str(c.get("id", "")).startswith("T2_pgx_")]
        if pgx and all(c.get("status") == "pass" for c in pgx):
            return True
    return False


def _pgx_records(a: Artifacts) -> list[dict]:
    """Enumerate PGx records ({stem}::{gene}::{pid}) with a detail-page id, status and citation.
    A paper's quantitative effects of one gene are ONE record (docs.pgx_merge): 'members' lists
    each effect's (key, record), and the status is the least favourable of theirs."""
    from pharmacolib.docs import pgx_merge
    src = a.interpretpgx or {}
    groups: dict[str, list[str]] = {}
    for key, page in pgx_merge.page_keys(src).items():
        groups.setdefault(page, []).append(key)
    out = []
    for key, keys in groups.items():
        rec = src.get(key) or {}
        stem = rec.get("stem") or key.split("::", 1)[0]
        status = max((_pgx_status(a, k) or (src.get(k) or {}).get("status") or "not captured"
                      for k in keys), key=_status_order)
        if status == "extracted" and _pgx_phenotypes_simulated(a, stem):
            status = "simulated"
        out.append({"key": key, "stem": stem, "rec": rec,
                    "members": [(k, src.get(k) or {}) for k in keys],
                    "id": _dom_record_id("pgx", key),
                    "status": status,
                    "citation": _citation_for(stem, a.pubmed, a.papers, a.dir / "extracted")})
    out.sort(key=lambda r: _status_order(r["status"]))
    return out


def _render_domain_table(title: str, records: list[dict], slug: str,
                         a: Artifacts | None = None, about=None, model_of=None) -> str:
    """popPK-style table (status | detail | about | citation | doi) for a PD/PGx record list.
    The detail link names the RECORD, not just the paper: one paper yields several records
    (allopurinol Chu_2022: hypoxanthine, uric acid, xanthine), which used to render as three
    identical 'Chu_2022' rows. *about* says in a few words what each record is."""
    if not records:
        return ""
    L = [f"## {title}", "",
         "| status | detail | about | model | citation | doi |",
         "|---|---|---|---|---|---|"]
    for r in records:
        href = f"drugs/{_page_dir(slug)}/{r['id']}.md"
        L.append("| " + " | ".join([
            (_badge(r["status"]) + _species_badge(slug, r["stem"])).replace("|", "/"),
            f"[{_cell(str(r['key']).replace('::', '_'))}]({href})",
            _cell(about(r["rec"]) if about else ""),
            _model_availability(slug, model_of(r))["cell"] if model_of else "—",
            _short_cite(r),
            _doi_link(r),
        ]) + " |")
    L.append("")
    return "\n".join(L)


def _render_pd_section(a: Artifacts, slug: str) -> str:
    return _render_domain_table("Pharmacodynamics (PD)", _pd_records(a), slug, a,
                                about=_pd_about,
                                model_of=lambda r: _pd_sweep_id(slug, r) or r["id"])


# PD model families in words (the reader's question: what drives what, and how)
_PD_FAMILY = {
    "emax": "direct Emax (saturable) effect",
    "sigmoid_emax": "direct sigmoid Emax (Hill) effect",
    "linear": "direct linear effect",
    "log_linear": "direct log-linear effect",
    "direct_effect": "direct effect",
    "effect_compartment": "delayed effect through an effect compartment",
    "indirect_response_i": "indirect response — drug inhibits the production of {r}",
    "indirect_response_ii": "indirect response — drug inhibits the loss of {r}",
    "indirect_response_iii": "indirect response — drug stimulates the production of {r}",
    "indirect_response_iv": "indirect response — drug stimulates the loss of {r}",
    "transduction": "delayed effect through transit (transduction) compartments",
    "tmdd": "target-mediated drug disposition",
    "disease_progression": "disease-progression model",
    "categorical": "categorical (graded) response model",
    "tte": "time-to-event model",
}
_PD_DRIVER = {
    "cited_pk": "concentrations from the PK model of {pk}",
    "pk_record": "concentrations from this paper's PK model",
    "conc_no_pk": "measured concentrations",
    "dose_only": "the dose",
}


def _pd_parts(rec: dict) -> dict:
    resp = rec.get("response") or {}
    r = str(resp.get("name") or rec.get("response_abbrev") or "the response")
    fam = str(rec.get("model_family") or "unknown")
    drv = rec.get("driver") or {}
    comp = str(drv.get("driver_compound") or "").strip()
    how = _PD_DRIVER.get(str(drv.get("kind") or ""), "")
    return {"response": r, "unit": str(resp.get("unit_verbatim") or "").strip(),
            "family": fam, "family_words": _PD_FAMILY.get(fam, "").format(r=r),
            "direction": str(rec.get("effect_direction") or ""), "compound": comp,
            "driver_words": how.format(pk=drv.get("pk_stem") or "another paper") if how else ""}


def _pd_about(rec: dict) -> str:
    """'hypoxanthine ← allopurinol and oxypurinol · indirect response — drug inhibits the
    production of hypoxanthine' — a table cell."""
    p = _pd_parts(rec)
    if rec.get("paper_class") == "biomarker_turnover":
        return f"{p['response']} biomarker turnover ← {p['compound'] or 'endogenous kinetics'}"
    head = p["response"] + (f" ← {p['compound']}" if p["compound"] else "")
    tail = p["family_words"] or (f"{p['direction']} effect" if p["direction"] not in ("", "unknown")
                                 else "model not identified")
    return f"{head} · {tail}"


def _pd_sentence(rec: dict, drug: str) -> str:
    """One plain sentence from the record's own fields: what drives what, and how."""
    p = _pd_parts(rec)
    who = p["compound"] or drug
    src = f" ({p['driver_words']})" if p["driver_words"] else ""
    what = p["response"] + (f" (in {p['unit']})" if p["unit"] else "")
    verb = "drive" if " and " in who or "," in who else "drives"
    if p["family_words"]:
        how = f": {p['family_words']}"
    elif p["direction"] not in ("", "unknown"):
        how = f" ({p['direction']}; the model form was not identified)"
    else:
        how = " (the model form was not identified)"
    return f"{_cap_first(who)}{src} {verb} {what}{how}."


def _cap_first(s: str) -> str:
    return s[:1].upper() + s[1:] if s else s


# ── ADME sites (A5, step 3) ───────────────────────────────────────────────────
# The per-drug half of the /sites page, rendered at build time: where DrugBank's curated
# actors (and the KB's PGx genes) put the drug's absorption / metabolism / excretion, through
# the same tissue table the site page uses. Deterministic and offline — it reads the
# DrugBank harvest cache (data/derived/drugbank_adme.json, built once by
# `adme_sites --harvest`); on a machine without it the section is simply absent.
_ADME_HARVEST: dict | None = None


def _adme_harvest() -> dict:
    global _ADME_HARVEST
    if _ADME_HARVEST is None:
        from pharmacolib import adme_sites as _adme
        _ADME_HARVEST = {}
        if _adme.CACHE.is_file():
            try:
                _ADME_HARVEST = {k: v for k, v in json.loads(_adme.CACHE.read_text(encoding="utf-8")).items()
                                 if not k.startswith("_")}
            except (OSError, ValueError):
                _ADME_HARVEST = {}
    return _ADME_HARVEST


# ── adverse drug reactions ────────────────────────────────────────────────────────────────
# Records of pk.scholaradr (papers/_adr_evidence.yaml, ADR layer 1): one per (paper,
# reaction). The page merges them per reaction term, grouped by organ class, with the
# reaction, a one-sentence description, the frequency the papers print, the risk factors, how
# to watch for it, and the source papers; the verbatim evidence sentences sit in a fold-out.
_ADR_ORGAN_LABEL = {
    "skin": "Skin", "liver": "Liver", "kidney_urinary": "Kidney and urinary tract",
    "blood": "Blood", "cardiovascular": "Cardiovascular", "nervous_system": "Nervous system",
    "gastrointestinal": "Gastrointestinal", "immune_hypersensitivity": "Immune / hypersensitivity",
    "endocrine_metabolic": "Endocrine and metabolic", "respiratory": "Respiratory",
    "musculoskeletal": "Musculoskeletal", "eye": "Eye", "ear": "Ear",
    "reproductive_fetal": "Reproductive and foetal", "infection": "Infection",
    "neoplasm": "Neoplasm", "psychiatric": "Psychiatric", "local_site": "Local site",
    "general": "General", "other": "Other",
}
_ADR_EVIDENCE_LABEL = {
    "meta_analysis": "meta-analysis", "rct": "randomised trial", "cohort": "cohort",
    "case_control": "case-control", "case_series": "case series", "case_report": "case report",
    "review": "review", "label": "product label", "guideline": "guideline",
    "in_vitro": "in vitro", "animal": "animal", "pk_pd_model": "PK/PD model", "other": "other",
}
_ADR_DESC_MAX = 300
_ADR_QUOTES_MAX = 4


def _adr_records(a) -> list[dict]:
    """The ADR records a page may show: not rejected (the snippet was found in the paper)."""
    out = []
    for key, r in sorted((getattr(a, "adr", None) or {}).items()):
        if isinstance(r, dict) and r.get("status") != "rejected" and r.get("term"):
            out.append(dict(r, _key=key))
    return out


def _adr_cut(text: str, n: int) -> str:
    text = re.sub(r"\s+", " ", str(text or "")).strip()
    if len(text) <= n:
        return text
    cut = text[:n].rsplit(" ", 1)[0].rstrip(",;:")
    return cut + "…"


def _adr_source(a, stem: str) -> str:
    cit = _citation_for(stem, a.pubmed, getattr(a, "papers", None),
                        (a.dir / "extracted") if getattr(a, "dir", None) else None)
    label = _split_stem(stem)
    label = f"{label[0].replace('_', ' ')} {label[1]}".strip()
    return f"[{_cell(label)}]({cit['url']})" if cit.get("url") else _cell(label)


def _adr_rank(r: dict) -> tuple:
    inc = r.get("incidence") or {}
    return (r.get("status") == "provisional", bool(inc.get("text")), bool(inc.get("fraction")),
            bool(r.get("risk_modifiers")), len(r.get("description") or ""))


def _render_adr_section(a, slug: str) -> str:
    recs = _adr_records(a)
    if not recs:
        return ""
    by_term: dict = {}
    for r in recs:
        by_term.setdefault((str(r["term"]).strip().lower()), []).append(r)
    by_organ: dict = {}
    for term, rs in by_term.items():
        organ = collections.Counter(r.get("organ_class") or "other" for r in rs).most_common(1)[0][0]
        by_organ.setdefault(organ, []).append((term, rs))
    n_papers = len({r["stem"] for r in recs})
    L = ["## Adverse drug reactions (ADR)", "",
         f"{len(by_term)} reaction(s) reported in {n_papers} paper(s). Read from the full texts by "
         "a language model, which also wrote the one-sentence descriptions; each sentence quoted "
         "under a reaction was checked to occur in the paper, the rest is not checked by a person. "
         "Frequencies are as the papers print them, for their own populations and definitions.", ""]
    for organ in sorted(by_organ, key=lambda o: (o == "other", _ADR_ORGAN_LABEL.get(o, o))):
        L += [f"### {_ADR_ORGAN_LABEL.get(organ, organ)}", "",
              "| reaction | description | reported frequency | risk factors | how to watch | source papers |",
              "|---|---|---|---|---|---|"]
        for term, rs in sorted(by_organ[organ], key=lambda t: (-len(t[1]), t[0])):
            rs = sorted(rs, key=_adr_rank, reverse=True)
            best = rs[0]
            name = _cell(best["term"][:1].upper() + best["term"][1:])
            flag = " <sub>(to review)</sub>" if all(r.get("status") != "provisional" for r in rs) else ""
            desc = _adr_cut(best.get("description") or "", _ADR_DESC_MAX)
            freq = next((_adr_cut((r.get("incidence") or {}).get("text"), 140) for r in rs
                         if (r.get("incidence") or {}).get("text")), "")
            mods = []
            for r in rs:
                for m in r.get("risk_modifiers") or []:
                    t = str(m.get("factor") or "").strip()
                    ga = " ".join(x for x in (m.get("gene"), m.get("allele")) if x)
                    if ga and ga not in t:
                        t = f"{t} ({ga})" if t else ga
                    if t and t not in mods:
                        mods.append(t)
            watch = []
            for r in rs:
                for st in r.get("monitoring") or []:
                    t = f"{st.get('tier')}: {st.get('target') or st.get('analyte')}"
                    if t not in watch:
                        watch.append(t)
            srcs = []
            for r in rs:
                src = _adr_source(a, r["stem"])
                if src not in srcs:
                    srcs.append(src)
            L.append("| " + " | ".join([
                name + flag, _cell(desc) if desc else "—", _cell(freq) if freq else "—",
                _cell("; ".join(mods[:4])) if mods else "—",
                _cell("; ".join(watch[:2])) if watch else "—",
                ", ".join(srcs[:6]) + (f" +{len(srcs) - 6}" if len(srcs) > 6 else ""),
            ]) + " |")
        L.append("")
        for term, rs in sorted(by_organ[organ], key=lambda t: (-len(t[1]), t[0])):
            rs = sorted(rs, key=_adr_rank, reverse=True)
            quotes = []
            for r in rs:
                q = _adr_cut(r.get("evidence_snippet") or "", 420)
                if q:
                    kind = _ADR_EVIDENCE_LABEL.get(r.get("evidence_kind"), "")
                    quotes.append(f"> “{_txt(q)}” — {_adr_source(a, r['stem'])}"
                                  + (f" <sub>({_txt(kind)})</sub>" if kind else ""))
            if quotes:
                L += [f"<details><summary>Evidence: {_txt(rs[0]['term'])} ({len(rs)})</summary>", ""]
                L += [q + "\n" for q in quotes[:_ADR_QUOTES_MAX]]
                L += ["</details>", ""]
    return "\n".join(L)


def _render_sites_section(a: Artifacts, slug: str) -> str:
    from pharmacolib import adme_sites as _adme
    # DrugBank's actor lists in the local build; in the public build they are replaced by
    # the FDA tables and ChEMBL (open_actors), so an empty harvest is not an empty section
    h = _adme.published(_adme_harvest())
    try:
        rows = _adme.drug_sites(_slug(slug), harvest=h)
    except Exception:
        return ""
    if not rows:
        return ""
    # one line per (process, tissue): the actors with their roles, strongest evidence first
    agg: dict = {}
    for r in rows:
        if not r.get("tissue"):
            continue
        key = (r["process"], r["tissue"])
        g = agg.setdefault(key, {"actors": {}, "w": 0, "text": False, "ev": set()})
        g["w"] = max(g["w"], _adme.EVIDENCE_WEIGHT.get(r["evidence"], 1))
        g["ev"].add(r["evidence"])
        if r.get("actor"):
            g["actors"].setdefault(r["actor"], set()).add(str(r.get("role") or ""))
        elif r.get("evidence") == "drugbank_text":
            g["text"] = True
    unmapped = sorted({f"{r['actor']} ({r['role']})" for r in rows if r.get("actor") and not r.get("tissue")})
    order = {p: i for i, p in enumerate(_adme.PROCESSES)}
    sources = sorted({r["evidence"] for r in rows},
                     key=lambda e: -_adme.EVIDENCE_WEIGHT.get(e, 1))
    lead = ("Tissue mappings from " + _txt(_adme.sources_sentence(sources)) + ". ") if sources else ""
    L = ["## ADME sites", "",
         lead +
         f"Compare drugs in [Sites & interactions](sites?drugs={_txt(_slug(slug))}).", "",
         "| process | tissue | actors (role) | evidence |", "|---|---|---|---|"]
    for (proc, tissue), g in sorted(agg.items(), key=lambda kv: (order.get(kv[0][0], 99), kv[0][1])):
        acts = ", ".join(f"`{_txt(k)}` {'/'.join(sorted(v for v in vs if v))}".strip()
                         for k, vs in sorted(g["actors"].items()))
        if not acts and g["text"]:
            # the site is STATED in DrugBank's ADME text; its wording is not republished
            acts = "<sub>named in DrugBank's ADME text</sub>"
        ev = sorted(g["ev"], key=lambda e: -_adme.EVIDENCE_WEIGHT.get(e, 1))
        label = _adme.EVIDENCE_LABEL.get(ev[0], "") if ev else ""
        L.append(f"| {_txt(proc) if proc else '—'} | {_txt(tissue)} | {acts or '—'} | {_txt(label)} |")
    if unmapped:
        L += ["", f"<sub>Actors without a tissue in the table: {_txt(', '.join(unmapped))}.</sub>"]
    L.append("")
    return "\n".join(L)


# What a PGx record's TARGET means. The record key is {stem}::{gene}::{target}: when the
# target is a Q-code it names the PK/PD parameter the genotype shifts — the record's theta is
# a per-phenotype multiplier ON that parameter. Two targets are not parameters at all and
# must not be read as one.
_PGX_TARGET_NOTE = {
    "Q100": "no parameter target — an association/risk finding, not a parameter shift",
    "safety": "adverse-reaction risk (HLA / safety allele) — no parameter shift",
}


def _pgx_target_cell(rec: dict, key: str) -> str:
    """'`Q27` · CL/F' — the PK/PD parameter this genotype moves, or the non-parameter note."""
    seg = key.split("::")
    pid = rec.get("target_parameter_id") or (seg[2] if len(seg) > 2 else "")
    name = (rec.get("target_parameter_name")
            or rec.get("target_parameter_hint") or "")
    note = _PGX_TARGET_NOTE.get(str(pid))
    if note:
        return f"`{_cell(pid)}` — {_cell(note)}"
    if not pid:
        return "not captured"
    return f"`{_cell(pid)}`" + (f" · {_cell(name)}" if name else "")


def _pgx_symbol(rec: dict) -> str:
    """The paper's own name of the parameter an effect moves ('fm2'), else its generic name."""
    return str(rec.get("target_symbol") or rec.get("target_parameter_hint")
               or rec.get("target_parameter_name") or rec.get("target_parameter_id") or "")


def _pgx_targets_cell(r: dict) -> str:
    """The affects cell: one target, or each merged effect's target with the paper's symbol."""
    members = r.get("members") or [(r["key"], r["rec"])]
    if len(members) == 1:
        return _pgx_target_cell(r["rec"], r["key"])
    return "<br>".join(_pgx_target_cell(rec, k) + f" ({_cell(_pgx_symbol(rec))})"
                       for k, rec in members)


# A PGx record answers two questions, and one badge cannot hold both: HOW STRONG is the
# evidence (a per-phenotype effect on a model parameter, an association with no effect size, a
# guideline's estimate, a safety allele), and is there a MODEL to run. 'evidence only' answered
# the first badly — validate also passes a safety allele or a guideline row as 'extracted' — and
# hid the second: clopidogrel Jung_2024's CYP2C19 record read 'evidence only' beside a working
# phenotype simulator.
_PGX_EVIDENCE = {
    "quantitative": ("pk-badge--green", "Phenotype/genotype-specific effect on a named model parameter (θ)."),
    "qualitative": ("pk-badge--neutral", "Gene–drug association without a quantitative parameter effect."),
    "guideline estimate": ("pk-badge--neutral", "CPIC/DPWG-derived estimate, not a primary-paper estimate."),
    "safety allele": ("pk-badge--neutral", "Adverse-reaction risk allele; no quantitative PK/PD parameter effect."),
    "needs review": ("pk-badge--orange", "the extraction is incomplete or inconsistent."),
    "rejected": ("pk-badge--red", "not accepted."),
}

_PGX_FIELD_LEGEND = [
    ("gene", "Associated gene; papers with multiple genes contribute multiple records."),
    ("affects", "Target PK/PD parameter (Q-code and name); θ scales its baseline value. Q100 denotes a non-parameter association; safety denotes adverse-reaction risk. PA identifiers indicate ClinPGx/PharmGKB guideline-derived records."),
    ("mechanism", "Metabolism, transport, target, formation, safety_allele, or unknown."),
    ("detail", "Source-paper identifier and full-record link."),
]


def _pgx_evidence(r: dict) -> str:
    """The record's evidence class — one of _PGX_EVIDENCE."""
    rec = r.get("rec") or {}
    v, s = str(r.get("status") or ""), str(rec.get("status") or r.get("status") or "")
    if "rejected" in (v, s):
        return "rejected"
    if v in ("route_to_review", "needs_review") or s in ("route_to_review", "needs_review"):
        return "needs review"
    if rec.get("mechanism") == "safety_allele":
        return "safety allele"
    if "guideline_estimate" in (v, s):
        return "guideline estimate"
    if s == "extracted" and isinstance(rec.get("theta"), dict) and rec["theta"]:
        return "quantitative"
    return "qualitative"


def _pgx_model_kind(slug: str, r: dict) -> str | None:
    """'simulatable' when the paper's model runs per phenotype in the browser, 'model' when only
    the PGx Modelica model exists, else None."""
    pk = _pgx_sim_model(slug, r["stem"], _pgx_gene(r))
    if pk:
        return "simulatable"
    from pharmacolib import paths as _p
    d = _p.find_drug_dir(_slug(slug))
    gene = re.sub(r"[^A-Za-z0-9]", "", _pgx_gene(r))
    if d and gene and any((d / "models" / "modelica" / "pgx").glob(f"*_PGx_{gene}.mo")):
        return "model"
    return None


def _pgx_badges(slug: str, r: dict) -> str:
    ev = _pgx_evidence(r)
    css, tip = _PGX_EVIDENCE[ev]
    # the public status first (Simulated, Not simulated …) where the record has one; an
    # association or guideline record has none and shows its evidence class alone
    t = _vocab.term(r.get("status"))
    if t and _vocab.TERMS[t][0].lower() == ev.lower():
        t = None                                     # 'Needs review' twice says it once
    out = (f'<span class="pk-badge {_vocab.TERMS[t][1]}" title="{_txt(_vocab.definition(t))}">'
           f'{_txt(_vocab.TERMS[t][0])}</span> ' if t else "")
    out += f'<span class="pk-badge {css}" title="{_txt(tip)}">{_txt(ev)}</span>'
    kind = _pgx_model_kind(slug, r)
    if kind == "simulatable":
        out += (' <span class="pk-badge pk-badge--green" title="the paper\'s model runs per '
                'phenotype in the Simulation tab">▶ simulatable</span>')
    elif kind == "model":
        out += ' <span class="pk-badge pk-badge--neutral">model only</span>'
    return out


def _pgx_badge_legend() -> list[str]:
    rows = [(f'<span class="pk-badge {css}">{_txt(k)}</span>', tip)
            for k, (css, tip) in _PGX_EVIDENCE.items()]
    rows += [('<span class="pk-badge pk-badge--green">▶ simulatable</span>',
              "Phenotype-specific browser simulation and downloadable PGx model available."),
             ('<span class="pk-badge pk-badge--neutral">model only</span>',
              "PGx model available; browser simulation unavailable.")]
    body = "".join(f"<tr><td>{b}</td><td>{_txt(t)}</td></tr>" for b, t in rows)
    return ['<details class="pk-legend"><summary>PGx evidence and model availability'
            '</summary><table><tbody>' + body + "</tbody></table></details>", ""]


def _render_pgx_section(a: Artifacts, slug: str) -> str:
    """PGx gets its own table rather than the shared PD/PGx one: several records commonly
    share a paper (one per gene), so without the gene and target columns the rows are
    indistinguishable — allopurinol's two Chung_2016 records rendered as identical lines."""
    records = _pgx_records(a)
    if not records:
        return ""
    L = ["## Pharmacogenomics (PGx)", "",
         "| status | gene | affects | mechanism | detail | citation | doi |",
         "|---|---|---|---|---|---|---|"]
    for r in records:
        rec = r["rec"]
        seg = r["key"].split("::")
        gene = rec.get("gene") or (seg[1] if len(seg) > 1 else None)
        href = f"drugs/{_page_dir(slug)}/{r['id']}.md"
        L.append("| " + " | ".join([
            (_pgx_badges(slug, r)
             + _species_badge(slug, r["stem"], guideline=_pgx_is_guideline(r))).replace("|", "/"),
            f"**{_cell(gene)}**",
            _pgx_targets_cell(r),
            _cell(rec.get("mechanism")),
            f"[{_cell(r['stem'])}]({href})",
            _short_cite(r),
            _doi_link(r),
        ]) + " |")
    L.append("")
    L += _pgx_badge_legend()
    L += _legend("PGx field definitions", _PGX_FIELD_LEGEND, notes=_PLACEHOLDERS)
    return "\n".join(L)


def _render_pd_detail_page(a: Artifacts, slug: str, r: dict, docs_dir: Path) -> str:
    rec, cit = r["rec"], r["citation"]
    resp = rec.get("response") or {}
    rname = resp.get("name") or rec.get("response_abbrev") or r["key"].split("::")[-1]
    tier = rec.get("pd_tier")
    driver = (rec.get("driver") or {}).get("kind") or "not captured"
    L = [_detail_crumbs(a, slug, f"{r['stem']} · PD {rname}") + _recnav(a, r["id"])
         + '<div class="pk-tab-mark" data-tab="Information"></div>\n\n'
         + f"# {_txt(rname)} — PD  {_badge(r['status'])}"
         + _xc_badge(_xc_entry(a.xcheckpd, r["key"])) + _species_badge(slug, r["stem"]), ""]
    L += _pgx_badge_legend()
    L += _badge_legend()
    L += _species_line(slug, r["stem"])
    # what the record is ABOUT before any field: a reader landing on "hypoxanthine — PD" with
    # allopurinol clearances in the table could not tell what drives what
    L += ["## Record summary", "",
          "**As extracted:** " + _txt(_pd_sentence(rec, a.manifest.get("generic_name") or slug)), ""]
    L += ["**Model:** " + _model_availability(slug, _pd_sweep_id(slug, r) or r["id"])["line"], ""]
    summ = (a.pd_summaries or {}).get(r["key"]) or {}
    if summ.get("summary"):
        L += [f"> {_txt(summ['summary'])}", ">",
              f"> <sub>Source-based summary by "
              f"{_txt((summ.get('written_by') or {}).get('model') or 'an LLM')} from the paper's "
              f"text; not human-verified</sub>", ""]
    L.append(f"- **paper:** `{_txt(r['stem'])}`")
    L.append(f"- **model family:** `{_cell(rec.get('model_family'))}`")
    L.append(f"- **driver:** `{_cell(driver)}`")
    if tier:
        L.append(f"- **tier:** {_txt(tier)}")
    L.append(f"- **effect:** {_cell(rec.get('effect_direction'))}/{_cell(rec.get('effect_form'))}")
    L.append("")
    L.append("## Citation")
    L.append(f"{_txt(cit['citation'])}")
    if cit.get("doi"):
        L.append(f"  ·  DOI: [{cit['doi']}](https://doi.org/{cit['doi']})")
    L.append("")
    L.append("## Parameters")
    # PD v3 keeps IIV / residual error apart (rec['variability']); shown, role 'variability'
    L += _param_table_md((rec.get("parameters") or []) + (rec.get("variability") or []))

    # Biomarker-turnover pages are a distinct PD page type: kinetics, per-drug effects and the
    # driver are presented as linked blocks, and the same response identity cross-lists it in
    # the biomarker table.
    bmodel = rec.get("biomarker_model") or {}
    if rec.get("paper_class") == "biomarker_turnover" and bmodel:
        kin = bmodel.get("biomarker_kinetics") or {}
        kpars = kin.get("parameters") or {}
        effects = bmodel.get("drug_effects") or []
        rv = (getattr(a, "reviewbiomarker", None) or {}).get(r["key"]) or {}
        tier = (bmodel.get("driver") or {}).get("tier") or "none"
        L += ["", "## Biomarker turnover model", "",
              f"This page models **{_txt((resp or {}).get('name') or rname)}** as an endogenous "
              "turnover response, separately from the drug's pharmacokinetics.", "",
              f"- **driver tier:** `{_cell(tier)}`",
              f"- **turnover quantities linked:** {_txt(', '.join(sorted(kpars)) or 'none')}",
              f"- **effect blocks:** {len(effects)}"]
        for effect in effects:
            ep = effect.get("parameters") or {}
            L.append(f"  - {_txt(effect.get('perturbing_drug') or 'unspecified driver')}: "
                     f"{_txt(effect.get('mechanism') or 'turnover effect')} on "
                     f"{_txt(effect.get('target_process') or 'unspecified process')}; linked "
                     f"values: {_txt(', '.join(sorted(ep)) or 'none')}")
        if rv:
            L.append(f"- **turnover review:** {_badge(rv.get('final_status') or 'needs_review')}")
            for check in rv.get("checks") or []:
                L.append(f"  - `{_txt(check.get('id'))}` — {_txt(check.get('status'))}: "
                         f"{_txt(check.get('note') or '')}")
        from pharmacolib import paths as _paths
        model_path = (_paths.find_drug_dir(_slug(slug)) / "models" / "modelica" / "pd"
                      if _paths.find_drug_dir(_slug(slug)) else None)
        if model_path:
            from pharmacolib.pk.biomarker_turnover import modelica_id
            matched = modelica_id(rec)
            if (model_path / f"{matched}.mo").is_file():
                L.append(f"- **turnover simulator:** `{_txt(matched)}` (Modelica source and "
                         "linked parameter report are available in the Models tab)")
        L.append("")

    # The engineer's PD sweep model (pk.engineer_pd, PD4a) carries its own id — the model
    # id, not the page id — and lives in models/modelica/pd/. When it exists, the Models and
    # Simulation tabs are about it: its parameter payload drives the in-browser sweep.
    sweep_id = _pd_sweep_id(slug, r)
    model_id = sweep_id or r["id"]
    if sweep_id:
        L.append("")
        if rec.get("paper_class") == "biomarker_turnover":
            L += _render_biomarker_model_summary(a, r["key"], sweep_id)
        else:
            L += _render_pd_sweep_summary(slug, sweep_id)
            L += _render_pd_review(a, r["key"])
    L.append("")
    L += _render_cross_check(_xc_entry(a.xcheckpd, r["key"]), what="PD record")

    L.append('<div class="pk-tab-mark" data-tab="Models"></div>')
    L.append("")
    L += _render_models_tab(docs_dir, slug, model_id, page=r["id"],
                            rejected=str(r.get("status") or "").lower() == "rejected")
    L.append('<div class="pk-tab-mark" data-tab="Simulation"></div>')
    L.append("")
    L += _render_simulation_tab(docs_dir, slug, model_id)
    L.append('<div class="pk-tab-end"></div>')
    L.append("")
    L.append("---")
    L.append(f"<sub>{DISCLAIMER} {_report_link(slug, r)}</sub>  ")
    L.append(f"<sub>← back to [{_txt(a.manifest.get('generic_name') or slug)}]"
             f"(drugs/{_page_dir(slug)}/)</sub>")
    L.append("")
    return "\n".join(L)


def _pd_sweep_id(slug: str, r: dict) -> str | None:
    """The sweep model id when the engineer emitted one for this PD record, else None."""
    from pharmacolib import paths as _p
    from pharmacolib.pk.engineer_pd import pd_sweep_model_id
    rec = r["rec"]
    d = _p.find_drug_dir(_slug(slug))
    if rec.get("paper_class") == "biomarker_turnover":
        from pharmacolib.pk.biomarker_turnover import modelica_id
        mid = modelica_id(rec)
        return mid if d and (d / "models" / "modelica" / "pd" / f"{mid}.mo").is_file() else None
    abbrev = (rec.get("response") or {}).get("abbrev") or rec.get("response_abbrev") \
        or r["key"].split("::")[-1]
    mid = pd_sweep_model_id(slug, r["stem"], abbrev, r["key"])
    if d and (d / "models" / "modelica" / "pd" / f"{mid}.mo").is_file():
        return mid
    return None


def _render_pd_review(a: Artifacts, key: str) -> list[str]:
    """The sweep reviewer's checks (pk.reviewer_pd): one row per check, then the reasons."""
    rv = ((getattr(a, "reviewpd", None) or {}).get(key) or {})
    if not rv:
        return []
    L = ["## Review", "",
         f"Verdict {_badge(rv.get('final_status') or 'not captured')}"
         + (f" · route to `{_txt(rv['route_to'])}`" if rv.get("route_to") not in (None, "none") else ""),
         "", "| check | status | note |", "|---|---|---|"]
    for c in rv.get("checks") or []:
        L.append(f"| `{_txt(c.get('id'))}` | {_txt(c.get('status'))} | {_txt(c.get('note') or '')} |")
    for kind, items in (("Blocking", rv.get("blocking_reasons")), ("Advisory", rv.get("advisory_reasons"))):
        if items:
            L += ["", f"{kind}:", ""] + [f"- {_txt(x)}" for x in items]
    L.append("")
    return L


def _render_pd_sweep_summary(slug: str, mid: str) -> list[str]:
    """What the engineer bound for the sweep: the algebra, the values in the paper's units,
    the closed-form check points, and every default and flag — from the .deviation.json."""
    from pharmacolib import paths as _p
    d = _p.find_drug_dir(_slug(slug))
    dev = d / "models" / "modelica" / "pd" / f"{mid}.deviation.json" if d else None
    if not dev or not dev.is_file():
        return []
    try:
        j = json.loads(dev.read_text(encoding="utf-8"))
    except (json.JSONDecodeError, OSError):
        return []
    units, pars = j.get("units") or {}, j.get("parameters") or {}
    L = ["## Exposure-response model", "",
         f"`{_txt(mid)}` — {_txt(j.get('template'))}"
         + (f" (indirect response type {_txt(j['mechanism'])})" if j.get("mechanism") else "")
         + f", `response = {_txt(j.get('ss_form'))}`", "",
         "| parameter | value (paper units) | SI |", "|---|---|---|"]
    for k in ("E0", "Emax", "EC50", "gamma", "slope"):
        v = pars.get(k)
        if v is None:
            continue
        u = units.get(k) or {}
        f = u.get("factor") or 1.0
        disp = f"{v / f:.4g} {u.get('display_unit') or ''}".strip() if not u.get("display_only", True) \
            else f"{v:.4g} {u.get('display_unit') or ''}".strip()
        si = f"{v:.4g} {u.get('si_unit') or ''}".strip() if not u.get("display_only", True) else "—"
        L.append(f"| {k} | {_txt(disp)} | {_txt(si)} |")
    cp = j.get("check_points") or {}
    if cp:
        L += ["", "Closed-form check points (response, SI): "
              + ", ".join(f"`{_txt(k)}` = {v:.4g}" for k, v in cp.items() if isinstance(v, (int, float)))]
    devs = j.get("deviations") or []
    if devs:
        L += ["", "Deviations:", ""]
        for dv in devs:
            det = dv.get("detail")
            det = ", ".join(det) if isinstance(det, list) else str(det or "")
            L.append(f"- `{_txt(dv.get('kind'))}` — {_txt(det)}")
    L.append("")
    return L


def _render_biomarker_model_summary(a: Artifacts, key: str, mid: str) -> list[str]:
    """Summary and deterministic reviewer badge for the biomarker-turnover model page type."""
    report = a.dir / "models" / "modelica" / "pd" / f"{mid}.biomarker.json"
    try:
        data = json.loads(report.read_text(encoding="utf-8"))
    except (OSError, json.JSONDecodeError):
        return []
    model = data.get("model") or {}
    driver = model.get("driver") or {}
    kinetics = model.get("biomarker_kinetics") or {}
    effects = model.get("drug_effects") or []
    rv = (getattr(a, "reviewbiomarker", None) or {}).get(key) or data.get("review") or {}
    L = ["## Biomarker simulator", "", f"`{_txt(mid)}` — endogenous turnover component.",
         f"Driver tier `{_cell(driver.get('tier') or 'none')}`; driver "
         f"`{_cell(driver.get('driver_compound') or 'not linked')}`.",
         f"Turnover quantities: {_txt(', '.join(sorted((kinetics.get('parameters') or {}).keys())) or 'incomplete')}.",
         f"Effect blocks: {len(effects)}."]
    if rv:
        L.append(f"Review {_badge(rv.get('final_status') or 'needs_review')} · "
                 f"route `{_cell(rv.get('route_to') or 'none')}`.")
    L.append("")
    return L


# Plain-language field values for a PGx record page. A raw dump printed "not captured" for every
# field a record does not carry — but 87 % of PGx records are association-only (evidence_only),
# where target, effect and phenotype map do not APPLY rather than went missing, and the
# evidence is the paper itself.
_PGX_STATUS_TEXT = {
    "extracted": "quantitative — the paper gives the genotype's effect on a model parameter",
    "guideline_estimate": "from a CPIC/DPWG guideline, not from this paper's numbers",
    "evidence_only": "association only — the paper links the gene to the drug, but no "
                     "quantitative effect was extracted, so it changes no model",
    "route_to_review": "needs review — the extraction is incomplete or inconsistent",
    "rejected": "rejected",
}
_PGX_MECHANISM_TEXT = {
    "metabolism": "metabolism — the gene's enzyme clears the drug",
    "transport": "transport — the gene's transporter moves the drug",
    "formation": "formation — the gene's enzyme forms an active metabolite",
    "target": "target — the gene's product is what the drug acts on",
    "safety_allele": "safety allele — a variant that raises the risk of an adverse reaction, "
                     "not a change in exposure",
    "unknown": "not stated in the paper",
}
_PGX_APPLIES_TEXT = {"pk": "pharmacokinetics (exposure)", "pd": "pharmacodynamics (response)",
                     "unknown": "not stated in the paper"}
_PGX_PHENO_TEXT = {
    "reference": "standard phenotypes (PM / IM / NM / RM / UM) from the reference table",
    "standardized": "the paper's groups mapped to standard phenotypes",
    "genotype_defined": "groups defined by genotype (e.g. *1/*1, *1/*3), as the paper reports them",
    "partial": "only some of the paper's groups could be mapped to standard phenotypes",
    "unresolved": "the paper's genotype groups were not mapped to standard phenotypes",
}
_PGX_EVIDENCE_TEXT = {"risk_association": "risk association (case–control or cohort study)"}


def _pgx_fields(r: dict, rec: dict, gene, pm: dict, cit: dict) -> list[str]:
    # what the RECORD is (interpret's status: evidence_only / extracted / guideline_estimate),
    # not the page's validation badge — validate passes an association-only record as
    # 'extracted' when nothing in it is inconsistent
    status = str(rec.get("status") or r.get("status") or "")
    # a paper's quantitative effects of one gene share this page (docs.pgx_merge)
    members = r.get("members") or [(r["key"], rec)]
    mech = str(rec.get("mechanism") or "unknown")
    quantitative = status in ("extracted", "guideline_estimate")
    guideline = _pgx_is_guideline(r)
    sflags = [f for f in (rec.get("safety_flags") or []) if isinstance(f, dict)]
    prov = rec.get("provenance") or {}
    if mech == "safety_allele" and sflags:
        what = ("safety flag — a reference-backed risk allele: carriers have a higher risk of an "
                "adverse reaction; it changes no model parameter")
    else:
        ev = _pgx_evidence({**r, "rec": rec})
        what = f"{ev} — {_PGX_EVIDENCE[ev][1]}" if ev in _PGX_EVIDENCE else \
            _PGX_STATUS_TEXT.get(status, _txt(status) or "—")
        tsrc = [str(t) for t in dict.fromkeys(
            (m.get("provenance") or {}).get("theta_source") for _, m in members) if t]
        if tsrc:
            what += f" (θ from {_txt(', '.join(tsrc))})"
    L = [f"- **what it is:** {what}"]
    if guideline:
        src = prov.get("guideline_source") or rec.get("phenotype_system") or "CPIC / DPWG"
        gid = prov.get("guideline_id")
        L.append(f"- **source:** the {_txt(src)} dosing guideline"
                 + (f" ([ClinPGx {gid}](https://www.clinpgx.org/guidelineAnnotation/{gid}))"
                    if gid else ", via ClinPGx"))
    else:
        doi = f" — [doi]({'https://doi.org/' + cit['doi']})" if cit.get("doi") else ""
        L.append(f"- **source:** this paper, `{_txt(r['stem'])}`{doi}")
    L.append(f"- **gene:** {_cell(gene)}")
    L.append(f"- **mechanism:** {_PGX_MECHANISM_TEXT.get(mech, _txt(mech))}")
    applies = rec.get("applies_to")
    if mech == "safety_allele" and not applies:
        applies_txt = "adverse-reaction risk — no PK or PD parameter"
    else:
        applies_txt = _PGX_APPLIES_TEXT.get(str(applies), _txt(applies) if applies else "—")
    L.append(f"- **applies to:** {applies_txt}")
    for sf in sflags:
        L.append(f"- **risk allele:** {_txt(sf.get('gene') or gene)} {_txt(sf.get('allele') or '')}"
                 f" → {_txt(sf.get('outcome') or 'adverse reaction')}"
                 + (f" ({_txt(sf.get('guideline'))})" if sf.get("guideline") else ""))
    if guideline and prov.get("phenotype_label_verbatim"):
        L.append(f"- **phenotype (as the guideline names it):** {_txt(prov['phenotype_label_verbatim'])}")
    tid = rec.get("target_parameter_id")
    tname = rec.get("target_parameter_name") or rec.get("target_parameter_hint")
    if len(members) > 1:
        L.append("- **parameters it changes:** " + ", ".join(
            f"{_txt(_pgx_symbol(m))}" + (f" (`{_txt(m['target_parameter_id'])}`)"
                                          if m.get("target_parameter_id") else "")
            for _, m in members))
        for _, m in members:
            L.append(f"- **effect on {_txt(_pgx_symbol(m))} (θ per phenotype, "
                     f"{_txt(m.get('form') or 'form not stated')}):** {_cell(_pgx_effect_text(m))}")
    elif tid or tname:
        L.append(f"- **parameter it changes:** {_txt(tname or '')}"
                 + (f" (`{_txt(tid)}`)" if tid else ""))
    else:
        L.append("- **parameter it changes:** none"
                 + (" — a safety allele is a risk flag, not a parameter shift"
                    if mech == "safety_allele" else ""))
    theta = rec.get("theta")
    if len(members) > 1:
        pass                                    # each effect's θ is listed above
    elif isinstance(theta, dict) and theta:
        L.append(f"- **effect (θ per phenotype, {_txt(rec.get('form') or 'form not stated')}):** "
                 f"{_cell(_pgx_effect_text(rec))}")
    elif sflags:
        L.append("- **effect:** a risk, not a parameter shift — see the risk allele above")
    elif guideline:
        L.append("- **effect:** not converted to a θ — the guideline gives dosing advice "
                 "(below), not a fold-change on the parameter")
    else:
        L.append("- **effect:** " + ("not quantified" if not quantitative
                                      else "not captured in the extraction"))
    if guideline and prov.get("recommendation_text_verbatim"):
        rt = str(prov["recommendation_text_verbatim"])
        L.append(f"- **guideline recommendation:** {_txt(rt[:600] + ('…' if len(rt) > 600 else ''))}")
    kind = pm.get("kind")
    if kind and not (guideline and str(kind) == "unresolved"):
        L.append(f"- **phenotype groups:** {_PGX_PHENO_TEXT.get(str(kind), _txt(kind))}")
    ev = rec.get("evidence_type")
    if ev:
        L.append(f"- **study type:** {_PGX_EVIDENCE_TEXT.get(str(ev), _txt(ev))}")
    flags = [str(f) for f in dict.fromkeys(
        f for _, m in members for f in (m.get("interpretation_flags") or [])) if str(f).strip()]
    if flags:
        L += ["", "### Notes from the extraction", ""]
        L += [f"- {_txt(_plain_codes(f))}" for f in flags]
    L.append("")
    return L


# the least reassuring second reading of a merged PGx record leads its badge
_XC_VERDICT_RANK = {"disputed": 0, "partial": 1, "majority": 2, "confirmed": 3}


def _pgx_xc_worst(a: Artifacts, r: dict) -> dict:
    """The cross-check whose verdict the page's badge shows: the record's own, or for merged
    effects (docs.pgx_merge) the least favourable of theirs."""
    entries = [_xc_entry(a.xcheckpgx, k) for k, _ in (r.get("members") or [(r["key"], None)])]
    entries = [e for e in entries if e] or [{}]
    return min(entries, key=lambda e: _XC_VERDICT_RANK.get(_xc_combined(e).get("verdict"), 3))


def _render_pgx_detail_page(a: Artifacts, slug: str, r: dict, docs_dir: Path) -> str:
    rec, cit = r["rec"], r["citation"]
    pm = rec.get("phenotype_map") or {}
    gene = rec.get("gene") or r["key"].split("::")[1] if "::" in r["key"] else rec.get("gene")
    L = [_detail_crumbs(a, slug, f"{r['stem']} · PGx {gene}") + _recnav(a, r["id"])
         + '<div class="pk-tab-mark" data-tab="Information"></div>\n\n'
         + f"# {_txt(gene)} — PGx  {_pgx_badges(slug, r)}"
         + _xc_badge(_pgx_xc_worst(a, r))
         + _species_badge(slug, r["stem"], guideline=_pgx_is_guideline(r)), ""]
    L += _badge_legend()
    L += _species_line(slug, r["stem"], guideline=_pgx_is_guideline(r))
    L += _pgx_fields(r, rec, gene, pm, cit)
    L.append("## Citation")
    L.append(f"{_txt(cit['citation'])}")
    if cit.get("doi"):
        L.append(f"  ·  DOI: [{cit['doi']}](https://doi.org/{cit['doi']})")
    L.append("")
    members = r.get("members") or [(r["key"], rec)]
    rows = [p for _, m in members for p in (m.get("parameters") or []) + (m.get("variability") or [])]
    if rows:
        L.append("## Parameters")
        L += _param_table_md(rows)
    L.append("")
    if len(members) == 1:
        L += _render_cross_check(_xc_entry(a.xcheckpgx, r["key"]), what="PGx record")
    else:
        for k, m in members:
            L += _render_cross_check(_xc_entry(a.xcheckpgx, k),
                                     what=f"PGx effect on {_txt(_pgx_symbol(m))}")

    L.append('<div class="pk-tab-mark" data-tab="Models"></div>')
    L.append("")
    pk_sim = _pgx_sim_model(slug, r["stem"], _pgx_gene(r))
    from pharmacolib.pk.engineer_pgx import curated_pgx_payload
    curated_pgx = curated_pgx_payload(a.dir, r["stem"], _pgx_gene(r)) if pk_sim else None
    # the record's model is the PGx model (pk.engineer_pgx): the paper's PK model inherited,
    # the phenotype its parameter — {pk}_PGx_{gene}, bundled by pk.bundle
    pgx_mid = f"{pk_sim}_PGx_{re.sub(r'[^A-Za-z0-9]', '', _pgx_gene(r))}"[:63] if pk_sim else None
    L += _render_models_tab(docs_dir, slug, pgx_mid or r["id"], page=r["id"],
                            rejected=str(r.get("status") or "").lower() == "rejected")
    L.append('<div class="pk-tab-mark" data-tab="Simulation"></div>')
    L.append("")
    if pk_sim:
        # the paper's popPK model, run per phenotype (pk.engineer_pgx): the same simulator as
        # the PK record's, with the gene's phenotype as its first control
        if curated_pgx and curated_pgx["base_model_id"] == pk_sim:
            L += [f"_PGx scenarios use the curated PK reference "
                  f"([{_txt(pk_sim)}]({_txt(pk_sim)}.md)). Normal metaboliser retains its exact "
                  f"parameters and regimen; other phenotypes apply source-derived effects._", ""]
            L += _render_simulation_tab(docs_dir, slug, curated_pgx["model_id"], payload=curated_pgx)
        else:
            L += [f"_The {_txt(_pgx_gene(r))} phenotype acts on the paper's popPK model "
                  f"([{_txt(pk_sim)}]({_txt(pk_sim)}.md)): pick a phenotype to run that model with "
                  f"the parameters the paper states for it; the reference phenotype's curve is drawn "
                  f"beside it._", ""]
            L += _render_simulation_tab(docs_dir, slug, pk_sim)
    else:
        L += _render_simulation_tab(docs_dir, slug, r["id"])
    L.append('<div class="pk-tab-end"></div>')
    L.append("")
    L.append("---")
    L.append(f"<sub>{DISCLAIMER} {_report_link(slug, r)}</sub>  ")
    L.append(f"<sub>← back to [{_txt(a.manifest.get('generic_name') or slug)}]"
             f"(drugs/{_page_dir(slug)}/)</sub>")
    L.append("")
    return "\n".join(L)


def _crumbs(items: list) -> str:
    """Stamp a breadcrumb trail for the page's plugin to render.

    The BUILDER emits the labels because only it knows them: a route says
    /drugs/drug_abacavir/Abacavir_Zhang2015_reference, and a plugin splitting that URL can
    only show the directory names. Here the drug's generic name, the ATC class title and the
    paper's stem are already in hand, so the trail reads the way a person would say it.

    Rendered as a data attribute rather than markup so docsify's renderer leaves it alone —
    the same trick the tab markers use.
    """
    if not items:
        return ""
    payload = html.escape(json.dumps(items, separators=(",", ":")), quote=True)
    return f'<div class="pk-crumbs" data-crumbs="{payload}"></div>\n'


def _record_label(r: dict) -> str:
    """'Bardhi_2026_reference' — the paper stem plus the scenario, which is what the model
    id and the page name carry; the stem alone hid which of a paper's records a link led to."""
    return f"{r['stem']}_{r['scenario'] or 'reference'}"


def _pgx_gene(r: dict) -> str:
    rec = r.get("rec") or {}
    return str(rec.get("gene") or (r["key"].split("::")[1] if r["key"].count("::") else "")).upper()


def _pgx_sim_model(slug: str, stem: str, gene: str) -> str | None:
    """The simulatable popPK model of *stem* whose payload carries *gene*'s phenotype block
    (pk.engineer_pgx), else None."""
    from pharmacolib import paths as _p
    from pharmacolib.pk.model_id import camel, stem_author_year
    d = _p.find_drug_dir(_slug(slug))
    if d is None or not gene:
        return None
    from pharmacolib.pk.engineer_pgx import curated_pgx_payload
    curated = curated_pgx_payload(d, stem, gene)
    if curated:
        return curated["base_model_id"]
    pdir = d / "models" / "fmu_params"
    pref = f"{camel(_p.entity_name(d))}_{stem_author_year(stem)}"
    for jf in sorted(pdir.glob(f"{pref}*_params.json")) if pdir.is_dir() else []:
        if "_PD_" in jf.name or "_PGx_" in jf.name:
            continue
        try:
            pg = (json.loads(jf.read_text(encoding="utf-8")) or {}).get("pgx") or {}
        except (OSError, ValueError):
            continue
        if str(pg.get("gene") or "").upper() == gene:
            return jf.name[:-len("_params.json")]
    return None


def _recnav(a: "Artifacts", here: str = "") -> str:
    """Stamp the drug's SIMULATABLE records for the page plugin's compact side panel.

    One link per record that has a model AND an in-browser simulator — popPK, then PD, then
    PGx, each with its status — so a reader on any of the drug's pages can hop between the
    models they can run without going back to the drug page; a record with no simulator is
    in the drug page's tables only. *here* is the id of the page being rendered, marked
    current. The list is computed once per drug (see _build_drug) and reused for every page.
    """
    items = getattr(a, "recnav_items", None) or []
    if not items:
        return ""
    payload = [dict(it, here=(it["id"] == here)) for it in items]
    payload = html.escape(json.dumps(payload, separators=(",", ":")), quote=True)
    return f'<div class="pk-recnav" data-items="{payload}"></div>\n'


def _recnav_items(recs: list[dict], slug: str, a: "Artifacts | None" = None) -> list[dict]:
    """The side panel's items: every popPK, PD and PGx record whose model has an in-browser
    simulator (_model_availability == 'simulator'), grouped in that order."""
    def sim(model_id) -> bool:
        return bool(model_id) and _model_availability(slug, model_id)["kind"] == "simulator"

    def badge(status) -> tuple[str, str]:
        return _BADGE.get(str(status), ("pk-badge--neutral", str(status)))

    out = []
    for r in recs:
        if not sim(r["model_id"]):
            continue
        css, label = badge(r["effective_status"])
        out.append({"id": r["model_id"], "label": _record_label(r), "group": "popPK",
                    "href": f"drugs/{_page_dir(slug)}/{r['model_id']}.md",
                    "status": label + (" · stale" if r["stale"] else ""), "css": css})
    if a is None:
        return out
    for r in _pd_records(a):
        if not sim(_pd_sweep_id(slug, r) or r["id"]):
            continue
        css, label = badge(r["status"])
        resp = (r["rec"].get("response") or {}).get("abbrev") or r["rec"].get("response_abbrev")
        out.append({"id": r["id"], "label": f"{r['stem']} · {resp or 'PD'}", "group": "PD",
                    "href": f"drugs/{_page_dir(slug)}/{r['id']}.md", "status": label, "css": css})
    for r in _pgx_records(a):
        if not (sim(r["id"]) or _pgx_sim_model(slug, r["stem"], _pgx_gene(r))):
            continue
        # the status first, as popPK and PD show it; the evidence class second
        ev = _pgx_evidence(r)
        if _vocab.term(r["status"]) is None:         # evidence_only, guideline: no public status
            css, label = _PGX_EVIDENCE[ev][0], ev
        else:
            css, label = badge(r["status"])
            if ev.lower() != label.lower():
                label += f" · {ev}"
        gene = r["rec"].get("gene") or (r["key"].split("::")[1] if "::" in r["key"] else "PGx")
        out.append({"id": r["id"], "label": f"{r['stem']} · {gene}", "group": "PGx",
                    "href": f"drugs/{_page_dir(slug)}/{r['id']}.md", "status": label, "css": css})
    return out


def _detail_crumbs(a: "Artifacts", slug: str, here: str) -> str:
    """Drugs › ATC class › drug › this record — the trail every record page carries (PK, PD
    and PGx alike)."""
    name = a.manifest.get("generic_name") or slug
    return _crumbs(_root_crumbs(a)
                   + [{"label": name, "href": f"drugs/{_page_dir(slug)}/"}, {"label": here}])


def _root_crumbs(a: "Artifacts") -> list:
    """The trail above an entity page: Drugs › its ATC class, or Toxins › its category
    (docs/toxin_pages.py — T3DB's primary category, the toxin analogue of the class)."""
    if _is_toxin(a):
        from pharmacolib.docs.toxin_pages import CATEGORY_TITLES
        from pharmacolib.toxin_groups import primary_label
        short = primary_label(a.manifest or {})
        return [{"label": "Toxins", "href": "toxins/README.md"},
                {"label": CATEGORY_TITLES.get(short, (short, ""))[0], "href": f"toxins/{short}.md"}]
    return [{"label": "Drugs", "href": "README.md"}] + _atc_crumb(a)


def _atc_crumb(a: "Artifacts") -> list:
    """The drug's ATC level-3 class, when it has one and the class page exists."""
    codes = [c for c in (a.manifest.get("atc_codes") or []) if len(c) >= 4]
    if not codes:
        return []
    l3 = codes[0][:4]
    return [{"label": l3, "href": f"atc/{l3}.md"}]


_MM_SOURCE = {"drugbank": "DrugBank", "pubchem": "PubChem", "paper": "the paper"}


def _render_molecules(a: Artifacts, slug: str) -> str:
    """The molecules this drug's models simulate and the molar mass each uses — one row per
    molecule, not per paper: a molar mass is a property of the structure, and every record
    that models the molecule uses the same value (pk.molar_mass). Parent from the manifest
    (DrugBank), metabolites from the records' molar_masses (the paper, else the PubChem entry
    the LLM matched to the paper's name)."""
    m = a.manifest
    rows: dict[str, dict] = {}
    name = m.get("generic_name") or slug
    for key, rec in (a.interpret or {}).items():
        for comp, v in (rec.get("molar_masses") or {}).items():
            if not isinstance(v, dict) or not v.get("g_per_mol"):
                continue
            r = rows.setdefault(str(comp).lower(), {"name": comp, **v, "papers": set()})
            r["papers"].add(str(key).split("::")[0])
    for rec in (a.interpret or {}).values():                   # metabolites with no mass
        for mt in rec.get("metabolites") or []:
            rows.setdefault(str(mt.get("name")).lower(),
                            {"name": mt.get("name"), "papers": set()})
    if not rows:
        return ""
    parent_keys = {str(name).lower()} | {str(x).lower() for x in m.get("synonyms") or []}
    # one molecule, several papers' names (SR26334 = clopidogrel carboxylic acid): one row per
    # PubChem entry, the other names as aliases
    by_cid: dict = {}
    for k in list(rows):
        r = rows[k]
        cid = r.get("pubchem_cid") or (re.search(r"PubChem CID (\d+)", str(r.get("evidence") or ""))
                                       or [None, None])[1]
        if not cid:
            continue
        cid = str(cid)
        if cid in by_cid and by_cid[cid] is not r:
            keep = by_cid[cid]
            keep.setdefault("aliases", []).append(r["name"])
            keep["papers"] |= r["papers"]
            del rows[k]
        else:
            by_cid[cid] = r
    L = ["## Molecular properties", "",
         "> Molar masses support mass–molar conversion and metabolite stoichiometry. Sources: "
         "DrugBank (parent), reported values or identity-matched PubChem entries (metabolites).", "",
         "| molecule | role | molar mass (g/mol) | formula | source | PubChem | records |",
         "|---|---|---|---|---|---|---|"]
    order = sorted(rows.values(), key=lambda r: (str(r["name"]).lower() not in parent_keys,
                                                  str(r["name"]).lower()))
    for r in order:
        is_parent = str(r["name"]).lower() in parent_keys
        # a record stamped before pubchem_cid was a field names it in its evidence
        cid = r.get("pubchem_cid") or (re.search(r"PubChem CID (\d+)", str(r.get("evidence") or ""))
                                       or [None, None])[1]
        if not cid and is_parent:
            cid = m.get("pubchem_compound_id")
        if is_parent and not r.get("formula"):
            r["formula"] = m.get("molecular_formula")
        L.append("| " + " | ".join([
            _cell(r["name"]) + (f" ({_cell(', '.join(r['aliases']))})" if r.get("aliases") else ""),
            "parent" if is_parent else "metabolite",
            f"{float(r['g_per_mol']):g}" if r.get("g_per_mol") else "— (mass units only)",
            _cell(r.get("formula") or "—"),
            _MM_SOURCE.get(str(r.get("source")), _cell(r.get("source") or "—")),
            f"[{cid}](https://pubchem.ncbi.nlm.nih.gov/compound/{cid})" if cid else "—",
            _cell(", ".join(sorted(r["papers"])) or "—"),
        ]) + " |")
    L.append("")
    return "\n".join(L)


def _render_drug_page(a: Artifacts, slug: str, recs: list[dict]) -> str:
    m = a.manifest
    name = m.get("generic_name") or slug
    L = [_crumbs(_root_crumbs(a)
                 + [{"label": name}]) + _recnav(a), f"# {name}", ""]
    for section in (_render_identity(a, slug), _render_about(a), _render_molecules(a, slug),
                    _render_cross_study(a, slug, recs) if recs else "",
                    _render_records_table(recs, slug, a) if recs else "## popPK records\n\n_not available_\n",
                    _render_pd_section(a, slug), _render_pgx_section(a, slug),
                    _render_adr_section(a, slug),
                    _render_sites_section(a, slug),
                    # one badge legend for the page: the same badges appear in the popPK, PD
                    # and PGx tables above, so it sits under the last of them
                    "\n".join(_badge_legend())):
        if section:
            L.append(section)
    # How the pipeline got here — run statistics, literature coverage, the full-text queue
    # and the papers screened out — is for a curator, not a reader: folded, at the bottom.
    pipeline = [x for x in (_render_stats_row(a, recs), _render_coverage(a, recs),
                            _render_wanted_pdfs(a), _render_excluded(a)) if x]
    if pipeline:
        L += ['<details class="pk-pipeline"><summary>Pipeline details</summary>', ""]
        L += pipeline
        L += ["", "</details>", ""]
    L.append("---")
    newest = max([r.get("upstream_at") for r in recs if r.get("upstream_at")] or [None],
                 default=None)
    L.append(f"<sub>{DISCLAIMER} {_report_link(slug)}</sub>  ")
    L.append(f"<sub>{_footer_release()}"
             + (f" · newest extraction {_stamp(newest)}" if newest else "")
             + "</sub>")
    L.append("")
    return "\n".join(L)


# ── detail page ───────────────────────────────────────────────────────────────

# ── downloadable model bundles ────────────────────────────────────────────────
#
# Written by the ENGINEER, not by this builder — it only reports what is on disk. One
# directory per record, named for the record, beside the page that links it:
#
#   docs/drugs/drug_tolvaptan/Tolvaptan_Lanke2019_reference/
#       Tolvaptan_Lanke2019_reference_modelica.zip
#       Tolvaptan_Lanke2019_reference_matlab.zip
#       …
#
# The zip name repeats the record id because it is what the reader ends up with in their
# downloads folder, where 'modelica.zip' says nothing about which model it holds.
#
# The links are raw HTML, not markdown: docsify rewrites markdown links into hash routes,
# which would send a .zip through the router instead of downloading it.
MODEL_FORMATS = (
    ("modelica",     "Modelica",             "<code>.mo</code> + Modelica script"),
    ("fmi",          "FMI 2.0 (FMU)",        "parameters + fmpy driver (FMU below)"),
    ("matlab",       "MATLAB &amp; GNU Octave", "<code>.m</code> ODE function + driver"),
    ("matlab_simbio", "MATLAB (SimBiology)",  "<code>.sbproj</code> + driver"),
    ("sbml",         "SBML",                 "<code>.xml</code> (L3V2) + Python driver"),
    ("cellml",       "CellML",               "<code>.cellml</code> + Python driver"),
)


# Which checker formats stand for each download row in the consistency column: the FMI
# archive's model is the template FMU, run both in FMPy and in the browser's WebAssembly build;
# SimBiology needs MATLAB's toolbox and is not checked.
CONSISTENCY_FORMATS = {
    "modelica": ("omc",), "fmi": ("fmpy", "wasm"), "matlab": ("matlab",),
    "sbml": ("sbml",), "cellml": ("cellml",),
}
_CONSISTENCY_LABEL = {"fmpy": "FMPy", "wasm": "browser", "matlab": "Octave", "sbml": "SBML",
                      "cellml": "CellML", "omc": "OpenModelica"}
_VERDICTS: dict = {}


def _consistency_verdicts() -> dict:
    """export.format_consistency's verdicts.json ({tol, updated, models: {id: {formats}}}),
    read once per process; {} when the check has not run on this machine — the column is then
    left out, so a build never depends on it."""
    if "v" not in _VERDICTS:
        from pharmacolib import paths as _p
        f = Path(os.environ.get("PHARMACOLIB_CONSISTENCY_VERDICTS", "")
                 or _p.KB / "_eval" / "format_consistency" / "verdicts.json")
        try:
            _VERDICTS["v"] = json.loads(f.read_text(encoding="utf-8"))
        except (OSError, ValueError):
            _VERDICTS["v"] = {}
    return _VERDICTS["v"]


def _signed_pct(x) -> str:
    if x is None:
        return "n/a"
    return f"{'+' if x > 0 else '−' if x < 0 else '±'}{abs(x):.3g} %"


def _consistency_cell(key: str, verdicts: dict, tol: float) -> str:
    """PASS / FAIL for one download row: Cmax and AUC of this format's run against the .mo in
    OpenModelica. A FAIL names the metric(s) out of tolerance, or that the run did not complete."""
    fmts = CONSISTENCY_FORMATS.get(key)
    if not fmts:
        return '<span class="pk-missing">not checked</span>'
    tol_pct = f"{100 * tol:g} %"
    if key == "modelica":
        v = verdicts.get("omc") or {}
        if v.get("status") == "canonical":
            return ('<span class="pk-check" title="the canonical run every other format is '
                    'compared with">reference</span>')
        if v.get("status") == "ERROR":
            return ('<span class="pk-check pk-check-fail">FAIL</span> '
                    '<span class="pk-check-why">did not simulate</span>')
        return '<span class="pk-missing">not checked</span>'
    seen = [(f, verdicts[f]) for f in fmts if f in verdicts]
    judged = [(f, v) for f, v in seen if v.get("status") in ("PASS", "FAIL", "ERROR")]
    if not judged:
        return '<span class="pk-missing">not checked</span>'
    bad = [(f, v) for f, v in judged if v["status"] != "PASS"]
    if not bad:
        return (f'<span class="pk-check pk-check-pass" title="Cmax and AUC within {tol_pct} of '
                f'the .mo run">PASS</span>')
    why = []
    for f, v in bad:
        who = f"{_CONSISTENCY_LABEL.get(f, f)}: " if len(fmts) > 1 else ""
        if v["status"] == "ERROR":
            why.append(f"{who}run failed")
            continue
        parts = [f"{m} {_signed_pct(v.get(m + '_diff_pct'))}" for m in ("Cmax", "AUC")
                 if v.get(m + "_pass") is False]
        why.append(who + (", ".join(parts) or f"&gt; {tol_pct}")
                   + (" (coarse output grid)" if v.get("grid") else ""))
    tip = (f"Cmax and AUC against the .mo run in OpenModelica, tolerance {tol_pct}"
           + "".join(f"; {_CONSISTENCY_LABEL.get(f, f)}: {html.escape(str(v.get('note') or v.get('grid') or ''), quote=True)}"
                     for f, v in bad if v.get("note") or v.get("grid")))
    return (f'<span class="pk-check pk-check-fail" title="{tip}">FAIL</span> '
            f'<span class="pk-check-why">{"; ".join(why)}</span>')


_VERSIONS: dict = {}


def _omc_version() -> str:
    """The OpenModelica that drew the diagrams, from `omc --version` ("1.26.7").

    Read once per process and cached. The build must not fail because omc is absent — a docs
    build is deterministic and offline-capable — so an unknown version degrades to a bare
    "OpenModelica" in the caption.
    """
    if "omc" not in _VERSIONS:
        v = ""
        try:
            import subprocess
            out = subprocess.run(["omc", "--version"], capture_output=True, text=True,
                                 timeout=10).stdout
            m = re.search(r"(\d+\.\d+\.\d+)", out or "")
            v = m.group(1) if m else ""
        except Exception:
            v = ""
        _VERSIONS["omc"] = v
    return _VERSIONS["omc"]


def _lib_version() -> str:
    """The Pharmacolibrary version the generated models import, from its package.mo."""
    if "lib" not in _VERSIONS:
        v = ""
        for cand in (Path.home() / "Pharmacolibrary" / "Pharmacolibrary" / "package.mo",):
            try:
                m = re.search(r'version\s*=\s*"([^"]+)"', cand.read_text(encoding="utf-8"))
                if m:
                    v = m.group(1)
                    break
            except OSError:
                continue
        _VERSIONS["lib"] = f"v{v}" if v else ""
    return _VERSIONS["lib"]


def _fmt_bytes(n: int) -> str:
    for unit, size in (("MB", 1 << 20), ("kB", 1 << 10)):
        if n >= size:
            return f"{n / size:.1f} {unit}"
    return f"{n} B"


def _fmu_template(slug: str, model_id: str) -> str | None:
    """The generic FMU this record's parameters belong to, or None if it ships a full FMU."""
    from pharmacolib import paths as _p
    d = _p.find_drug_dir(_slug(slug))
    if d is None:
        return None
    jf = d / "models" / "fmu_params" / f"{model_id}_params.json"
    if not jf.is_file():
        return None
    try:
        return json.loads(jf.read_text(encoding="utf-8")).get("template")
    except (json.JSONDecodeError, OSError):
        return None


def _template_link(docs_dir: Path, template: str) -> str:
    """The SECOND half of the FMI download: the shared, compiled template FMU.

    One binary serves every model of this structure, so it is published once at the site root
    rather than copied into each record's archive — which is what took the site from 566 MB of
    FMUs to about 2 MB.
    """
    f = Path(docs_dir) / "models" / "fmu" / f"{template}.fmu"
    if not f.is_file():
        return (f'<br><span class="pk-missing">generic {template}.fmu not published yet</span>')
    # Root-relative like the bundle links above, for the same reason: docsify does not rewrite
    # raw anchors, and a leading "/" breaks on a project site published under a subpath.
    return (f'<br><a href="models/fmu/{template}.fmu" download>{template}.fmu</a>'
            f' <span class="pk-size">({_fmt_bytes(f.stat().st_size)}, shared)</span>')


def _write_diagram(docs_dir: Path, slug: str, model_id: str, *,
                   payload: dict | None = None) -> str | None:
    """Write this record's diagram next to its bundles; return the filename, or None.

    The picture is the TEMPLATE's diagram — six of them serve every model — with this
    record's parameter values substituted into the icon labels the library already carries
    (%CL, %V …). Per-record SVGs are a few kB of text, and writing one lets a reader see the
    structure and the numbers together without opening anything.
    """
    from pharmacolib import paths as _p
    from pharmacolib.export import diagram as _diag

    try:
        if payload is None:
            d = _p.find_drug_dir(_slug(slug))
            if d is None:
                return None
            jf = d / "models" / "fmu_params" / f"{model_id}_params.json"
            if not jf.is_file():
                return None              # no generic template (PK_General_Linear) — no diagram
            payload = json.loads(jf.read_text(encoding="utf-8"))
        svg = _diag.for_record(payload.get("template"), payload.get("parameters") or {})
    except (json.JSONDecodeError, OSError):
        return None
    if not svg:
        return None
    dest = Path(docs_dir) / "drugs" / _page_dir(slug) / model_id / f"{model_id}.svg"
    dest.parent.mkdir(parents=True, exist_ok=True)
    # Byte-compare before writing: an unchanged diagram must not show as a changed file in
    # the published repo on every rebuild.
    if not dest.is_file() or dest.read_text(encoding="utf-8") != svg:
        dest.write_text(svg, encoding="utf-8")
    return dest.name


# What a rejected record may leave behind on the site: nothing. The engineer stops building
# for it (its .mo and FMU disappear on the next run), but the other exporters write their
# archives independently and nothing removed them — allopurinol Chu_2024, rejected for having
# no parameters of its own, still offered CellML, SBML, MATLAB and SimBiology downloads of a
# model assembled from three other papers. A download is a stronger claim than a table row:
# whoever takes the zip never sees the badge again.
_PURGE_SUFFIXES = ("_modelica.zip", "_fmi.zip", "_matlab.zip", "_matlab_simbio.zip",
                   "_sbml.zip", "_cellml.zip", "_params.json", "_sim_controls.json", ".svg")


def purge_model_bundles(docs_dir: Path, slug: str, model_id: str) -> list[str]:
    """Remove every published artifact of *model_id*. Returns the names removed.

    Called when a record's verdict is 'rejected': the page keeps explaining the record (that
    is the point of publishing a rejection), but it must not hand anyone a model."""
    mdir = Path(docs_dir) / "drugs" / _page_dir(slug) / model_id
    if not mdir.is_dir():
        return []
    removed = []
    for f in sorted(mdir.iterdir()):
        if f.is_file() and any(f.name.endswith(sfx) for sfx in _PURGE_SUFFIXES):
            try:
                f.unlink()
                removed.append(f.name)
            except OSError:
                pass
    try:
        next(mdir.iterdir())
    except StopIteration:
        mdir.rmdir()                      # nothing left of it
    except OSError:
        pass
    return removed


def _diagram_figure(docs_dir: Path, slug: str, model_id: str) -> list[str]:
    """The record's Modelica diagram as a figure (written by _write_diagram), or nothing."""
    svg_name = _write_diagram(docs_dir, slug, model_id)
    if not svg_name:
        return []
    return [f'<figure class="pk-models-diagram"><img src="drugs/{_page_dir(slug)}/{model_id}/{svg_name}" '
            f'alt="{model_id} diagram">'
            f"<figcaption>Modelica diagram · Pharmacolibrary"
            + (f" {_lib_version()}" if _lib_version() else "")
            + " · OpenModelica"
            + (f" {_omc_version()}" if _omc_version() else "")
            + ".</figcaption></figure>", ""]


def _render_models_tab(docs_dir: Path, slug: str, model_id: str,
                       *, rejected: bool = False, diagram: bool = True,
                       citation: dict | None = None, page: str | None = None) -> list[str]:
    """The bundle table for one record. Reports presence only — nothing here generates.

    On a REJECTED record it also removes what is there: the verdict says the record is not a
    model of its paper, and a published archive would outlive the page that says so."""
    mdir = Path(docs_dir) / "drugs" / _page_dir(slug) / model_id
    if rejected:
        gone = purge_model_bundles(docs_dir, slug, model_id)
        if gone:
            print(f"    - removed {len(gone)} published artifact(s) of {model_id} "
                  f"(record rejected)")
        return ["## Models", "",
                "<p>Downloads unavailable: the record is <b>rejected</b>. Previously generated model archives are removed.</p>", ""]
    # Root-RELATIVE, deliberately. These are raw HTML anchors, which docsify does not rewrite,
    # so the browser resolves them against the document URL. On a GitHub Pages project site
    # that document is https://<org>.github.io/<repo>/, and a leading "/" would send every
    # download to https://<org>.github.io/drugs/… — a 404 outside the site. Without the slash
    # it resolves under whatever base the site is published at, root or subpath.
    href_base = f"drugs/{_page_dir(slug)}/{model_id}"

    template = _fmu_template(slug, model_id)
    store = _consistency_verdicts()
    verdicts = ((store.get("models") or {}).get(model_id) or {}).get("formats") or {}
    tol = float(store.get("tol") or 0.02)

    rows, present = [], 0
    for key, label, contents in MODEL_FORMATS:
        fname = f"{model_id}_{key}.zip"
        f = mdir / fname
        if key == "fmi" and not template:
            # No generic template for this structure (PK_General_Linear): the archive carries
            # its own compiled FMU, so describe it as that and show a single link.
            contents = "<code>.fmu</code> + fmpy driver"
        if f.is_file():
            present += 1
            cell = (f'<a href="{href_base}/{fname}" download>{fname}</a>'
                    f' <span class="pk-size">({_fmt_bytes(f.stat().st_size)})</span>')
            if key == "fmi" and template:
                cell += _template_link(docs_dir, template)
        else:
            cell = '<span class="pk-missing">unavailable</span>'
        check = (f"<td>{_consistency_cell(key, verdicts, tol)}</td>"
                 if verdicts and f.is_file() else "<td></td>" if verdicts else "")
        rows.append(f"<tr><td><b>{label}</b></td><td>{contents}</td><td>{cell}</td>{check}</tr>")

    # One HTML block: the table and the diagram side by side on a wide screen, the table
    # first and the diagram under it on a narrow one (flex-wrap; see .pk-models-grid in
    # index.html). Raw HTML throughout, because docsify does not re-enter markdown inside
    # an HTML block — the notes are written as <p> for the same reason.
    if present:
        notes = ["<p>Archives contain model source, a simulation script, and execution instructions.</p>"]
        if template:
            notes.append(f"<p><b>FMI requires two downloads:</b> the record-specific parameters/driver archive "
                         f"and the shared <code>{template}.fmu</code>. Place the FMU beside the script "
                         f"or specify <code>--fmu PATH</code>.</p>")
    else:
        notes = ["<p>No model archives available.</p>"]
    if verdicts and present:
        checked = ((store.get("models") or {}).get(model_id) or {}).get("checked")
        notes.append(f"<p><b>Consistency:</b> each format's script run against the <code>.mo</code> "
                     f"in OpenModelica; PASS when Cmax and AUC agree within {100 * tol:g} %"
                     + (f" (checked {checked})" if checked else "") + ".</p>")
    # A popPK record page shows its diagram in the Information tab (diagram=False here).
    figure = "".join(_diagram_figure(docs_dir, slug, model_id)) if diagram else ""
    L = ["## Model downloads", "",
         '<div class="pk-models-grid"><div class="pk-models-table">',
         '<table class="pk-models"><thead><tr><th>format</th><th>archive contents</th>'
         "<th>download</th>" + ("<th>consistency</th>" if verdicts else "") + "</tr></thead><tbody>",
         *rows,
         "</tbody></table>",
         *notes,
         "</div>" + figure + "</div>", ""]
    if present:
        L += _model_card(docs_dir, slug, model_id, template, citation, page=page)
    return L


# SI units of the template parameters and outputs, for the interface table. vr.json names a
# variable but not its unit; these are the units the templates declare (Modelica SI types).
_IFACE_UNITS = {
    "Cl": "m3/s", "CL1": "m3/s", "CLm1": "m3/s", "CLm2": "m3/s", "q1_m11": "m3/s",
    "q1_m21": "m3/s", "VdPerKg": "m3/kg", "Vd1m1": "m3", "Vd1m2": "m3", "Vd": "m3",
    "ka": "1/s", "k12": "m3/s", "k21": "m3/s", "k13": "m3/s", "k31": "m3/s", "Tlag": "s",
    "VdpPerKg": "m3/kg", "Vdp2PerKg": "m3/kg", "Vdp": "m3", "Vdp2": "m3",
    "adminMass": "kg", "adminDuration": "s", "adminPeriod": "s", "adminTime": "s",
    "weight": "kg", "MM": "kg/mol", "F": "1", "adminCount": "1",
}
_IFACE_ROLE = {"weight": "subject", "adminMass": "dosing", "adminDuration": "dosing",
               "adminPeriod": "dosing", "adminCount": "dosing", "adminTime": "dosing",
               "Tlag": "dosing", "F": "dosing", "MM": "compound"}


def _model_card(docs_dir: Path, slug: str, model_id: str, template: str | None,
                citation: dict | None, *, page: str | None = None) -> list[str]:
    """What a modeller needs beside the downloads: the model's interface (the parameters the
    record sets and the outputs it reads), what the template was built and checked with, and
    how to cite it. Every line is read from files the build already has — the record's
    params.json and the template's vr.json — so nothing here claims a check that did not run.
    """
    from pharmacolib import paths as _p
    L: list[str] = []
    d = _p.find_drug_dir(_slug(slug))
    jf = d / "models" / "fmu_params" / f"{model_id}_params.json" if d else None
    payload, meta = {}, {}
    try:
        payload = json.loads(jf.read_text(encoding="utf-8")) if jf and jf.is_file() else {}
    except (json.JSONDecodeError, OSError):
        payload = {}
    vr_file = Path(docs_dir) / "assets" / "fmu" / f"{template}.vr.json" if template else None
    try:
        meta = json.loads(vr_file.read_text(encoding="utf-8")) if vr_file and vr_file.is_file() else {}
    except (json.JSONDecodeError, OSError):
        meta = {}
    vr = meta.get("vr") or {}
    params = payload.get("parameters") or {}
    rows = []
    for k in sorted(params, key=lambda k: (_IFACE_ROLE.get(k, "model"), k)):
        if vr and k not in vr:
            continue
        rows.append(["input", _IFACE_ROLE.get(k, "model"), f"`{k}`", _num(params[k]),
                     _IFACE_UNITS.get(k, "")])
    for o in payload.get("observables") or []:
        rows.append(["output", "concentration", f"`{o}`", "", "kg/m3"])
    if rows:
        L += ["## Model interface", "",
              "The parameters this record sets on the template, in the template's SI units, "
              "and the outputs the simulator reads.", "",
              *_md_table(["direction", "role", "name", "value", "unit (SI)"], rows)]

    tested = []
    if meta.get("model"):
        tested.append(f"Template `{meta['model']}`"
                      + (f", compiled by {meta['generation_tool']}" if meta.get("generation_tool")
                         else "") + ".")
    if payload.get("reference_peaks"):
        tested.append("Reference peak computed with FMPy from the compiled FMU; the Simulation "
                      "tab re-runs the same FMU in the browser and compares its peak with it.")
    if str(template or "").startswith("PK_3M"):
        tested.append("Parent–metabolite exports (MATLAB, SBML, CellML) are checked against "
                      "OpenModelica, Octave and roadrunner to 1e-5 in the generator's test "
                      "suite (`test/test_three_m_formats.py`).")
    elif template:
        tested.append("No automated comparison across the download formats runs for this "
                      "template yet; the FMI archive is the reference implementation.")
    if tested:
        L += ["## Tested with", "", *[f"- {t}" for t in tested], ""]

    L += _cite_box(slug, model_id, citation, page=page)
    return L


def _cite_box(slug: str, model_id: str, citation: dict | None, *,
              page: str | None = None) -> list[str]:
    """How to cite: the source paper (the parameters are its), then this record.

    *page* is the record page the link opens. A popPK page is named by its model id; a PD or
    PGx page is not (pgx_Jung_2024_CYP2C19_Q45 serves Clopidogrel_Jung2024_reference_PGx_CYP2C19),
    and the model id alone linked to a page that does not exist."""
    cit = citation or {}
    url = f"{SITE_URL}#/drugs/{_page_dir(slug)}/{page or model_id}"
    rel = f" {RELEASE}" if RELEASE else ""
    L = ["## How to cite", ""]
    if cit.get("matched"):
        doi = cit.get("doi")
        L.append(f"**Source paper** (the parameters are its): {_full_citation(cit)}"
                 + (f" [doi:{_txt(doi)}](https://doi.org/{doi})" if doi else ""))
        L.append("")
    L.append(f"**This record:** Pharmacolibrary{rel}, model `{model_id}`. <{url}>")
    L.append("")
    key = re.sub(r"[^A-Za-z0-9]", "", model_id)[:60]
    bib = [f"@misc{{pharmacolibrary_{key},",
           f"  title  = {{{{Pharmacolibrary model {model_id}}}}},",
           "  author = {{Pharmacolibrary}},"]
    if RELEASE:
        bib.append(f"  version = {{{RELEASE}}},")
    bib.append(f"  url    = {{{url}}},")
    if cit.get("doi"):
        bib.append(f"  note   = {{Parameters from doi:{cit['doi']}}},")
    bib.append("}")
    L += ["```bibtex", *bib, "```", "",
          "Licence of the model files: not set yet. The parameter values belong to the cited "
          "paper.", ""]
    return L


def _paper_doses(payload: dict, mg: float | None = None, *, iv: bool = False) -> str:
    """' Doses in the paper: 15, 30, 60 mg.' — else where the model's dose came from. Says
    'the simulator's default' only when it IS the library default: a payload written before
    dose_source existed claims it only for 100 mg oral / 10 mg IV (the curated clopidogrel
    Jung_2024 model's 300 mg loading dose read 'not captured; default used')."""
    d = payload.get("paper_doses_mg") or []
    src = str(payload.get("dose_source") or "")
    if not d:
        if src.startswith("WHO ATC DDD"):
            return (f" _The paper's dose was not captured; the default is the {src} "
                    f"(defined daily dose)._")
        if src == "curated model":
            return " _The dose is the curated model's own, taken from the paper._"
        if src.startswith("paper"):
            return " _The dose is the paper's reference dose from the model's dose term._"
        # no source recorded (a payload older than dose_source): the old engineer gave every
        # model 100 mg, IV ones included, and the current one 10 mg IV
        legacy = (100.0, 10.0) if iv else (100.0,)
        if src == "library default" or (not src and mg is not None
                                        and any(abs(mg - x) < 1e-6 for x in legacy)):
            return " _The paper's dose was not captured; the simulator's default is used._"
        return ""
    if payload.get("paper_doses_kind") == "range" and len(d) == 2:
        return f" Doses in the paper: {d[0]:g}–{d[1]:g} mg."
    return f" Dose{'s' if len(d) > 1 else ''} in the paper: {', '.join(f'{x:g}' for x in d)} mg."


def _dosing_summary(template: str, payload: dict) -> str:
    """One line above the simulator: how the dose is given in THIS model — the route the
    template implies and the schedule the parameter file sets (the simulator's defaults, not
    necessarily the paper's regimen). '' for a PD sweep, which has no dose."""
    if payload.get("x_axis") or not template or not template.startswith("PK_"):
        return ""
    p = payload.get("parameters") or {}
    mg = float(p.get("adminMass", 1e-4)) * 1e6
    dur = float(p.get("adminDuration", 1.0))
    n = int(round(float(p.get("adminCount", 1))))
    period = p.get("adminPeriod")
    sched = ("single dose" if n == 1 else
             f"{'repeated' if n < 0 else f'{n} doses'} every {float(period) / 3600:g} h"
             if period else f"{n} doses")
    if template.startswith("PK_3M_") and float(p.get("infusionMass", 0) or 0) > 0 \
            and not float(p.get("adminMass", 1e-4) or 0):
        img = float(p["infusionMass"]) * 1e6
        idur = float(p.get("infusionDuration", dur))
        how = "bolus" if idur <= 1 else f"infusion over {idur / 60:g} min"
        return (f"**Administration: intravenous** — {img:g} mg {how} into the parent central "
                f"compartment, {sched}." + _paper_doses(payload, img, iv=True))
    if template.endswith("_enteral") or template.startswith("PK_3M_"):
        bits = [f"ka {float(p['ka']) * 3600:.3g} /h" if p.get("ka") is not None else "",
                f"lag {float(p['Tlag']) / 60:.3g} min" if p.get("Tlag") else "",
                f"F {float(p['F']):g}" if p.get("F") is not None else ""]
        where = (" into a hepatic compartment first (first pass)" if template == "PK_3M_3C"
                 else "")
        return (f"**Administration: oral** — {mg:g} mg, {sched}, first-order absorption"
                f"{where} ({', '.join(b for b in bits if b)})." + _paper_doses(payload, mg))
    how = "bolus" if dur <= 1 else f"infusion over {dur / 60:g} min"
    return (f"**Administration: intravenous** — {mg:g} mg {how}, {sched}."
            + _paper_doses(payload, mg, iv=True))


def _paper_reference(review: dict | None) -> dict:
    """The paper's own peak for the simulator to draw beside its curve.

    The reviewer's T1_cmax checks carry the paper's reported Cmax already converted to the
    simulator's unit (kg/m3), each with its source passage. Only the reference scenario is
    used: a covariate scenario's Cmax belongs to a different parameter set than the one the
    simulator starts from. A metabolite's check (`T1_cmax[name]`) names its observable.
    """
    out = []
    for c in ((review or {}).get("checks") or []):
        cid = str(c.get("id") or "")
        if not cid.startswith("T1_cmax") or c.get("scenario") not in (None, "reference"):
            continue
        try:
            v = float(c.get("expected"))
        except (TypeError, ValueError):
            continue
        if v <= 0:
            continue
        m = re.match(r"T1_cmax\[(.+)\]$", cid)
        e = {"value_si": v, "source": str(c.get("source") or "")}
        if m:
            e["observable"] = m.group(1)
        if e not in out:
            out.append(e)
    return {"cmax": out} if out else {}


def _render_simulation_tab(docs_dir: Path, slug: str, model_id: str, *,
                           payload: dict | None = None,
                           reference: dict | None = None,
                           volume_per_kg: bool | None = None) -> list[str]:
    """The in-browser simulator for one record: a <dbs-fmusim> element pointed at three files.

    Everything it needs is DATA the pipeline already produces — the record's extracted
    parameters (fmu_params/*_params.json), the compiled template's WebAssembly build and its
    value-reference map (assets/fmu/) — plus a per-record controls file written here. Nothing
    is simulated at build time; the browser instantiates the FMU, runs it, and checks its own
    peak against the FMPy reference the engineer recorded. A byte-identical page on an
    unchanged record is preserved, like every other artifact this module writes.
    """
    from pharmacolib import paths as _p

    # No heading and no preamble: the simulator is the tab, and it should be visible without
    # scrolling. Its footnote sits under it.
    L = []

    d = _p.find_drug_dir(_slug(slug))
    jf = d / "models" / "fmu_params" / f"{model_id}_params.json" if d else None
    if payload is None and (not jf or not jf.is_file()):
        mo = d / "models" / "modelica" / f"{model_id}.mo" if d else None
        pd_mo = d / "models" / "modelica" / "pd" / f"{model_id}.mo" if d else None
        if pd_mo is not None and pd_mo.is_file():
            # A PD sweep whose family has no shared browser template (a linear E0 + slope·C,
            # an Emax without a sweep build): the model exists, only the browser run does not.
            L += ["_Browser simulation unavailable: this PD model family has no browser "
                  "template yet. The **Models** tab provides the model in Modelica, SBML, "
                  "CellML and MATLAB._", ""]
            return L
        if mo is None or not mo.is_file():
            # Most such pages: the engineer builds only records validation passed, so a
            # rejected or needs-review record has no model at all — saying "no shared template"
            # here sent readers looking for a WebAssembly build that could not exist.
            L += ["_Browser simulation unavailable: no model was built for this record. The "
                  "engineer builds a model only from a record that passed validation; see the "
                  "record's status and the checks that blocked it._", ""]
            return L
        # PK_General_Linear ships its own compiled FMU per record; there is no shared template
        # build to run in the browser, so nothing can be offered here yet.
        L += ["_Browser simulation unavailable: no shared WebAssembly template. "
              "The **Models** tab provides the record-specific FMI archive._", ""]
        return L
    if payload is None:
        try:
            payload = json.loads(jf.read_text(encoding="utf-8"))
        except (json.JSONDecodeError, OSError):
            L += ["_The record's parameter file could not be read._", ""]
            return L

    template = payload.get("template")
    assets = Path(docs_dir) / "assets" / "fmu"
    wasm, meta = assets / f"{template}.js", assets / f"{template}.vr.json"
    if not (template and wasm.is_file() and meta.is_file()):
        L += [f'<span class="pk-missing">the {template or "template"} WebAssembly build is not '
              "published to assets/fmu/ yet — run the explicit export.fmu --wasm build</span>", ""]
        return L

    if reference:
        # the site copy only; the KB file is the engineer's and stays as it was
        payload = {**payload, "paper_reference": reference}
    written = _write_sim_assets(docs_dir, slug, model_id, payload, meta,
                                volume_per_kg=volume_per_kg)
    if not written:
        L += ["_The simulator's parameter files could not be written._", ""]
        return L
    params_name, controls_name = written

    # Root-relative, one line. Relative for the same reason as every other raw anchor on the
    # page (see _render_models_tab). ONE LINE because CommonMark only treats a custom tag as an
    # HTML block when the opening tag is complete on its first line; split across lines it
    # would be parsed as a paragraph of inline HTML and the element would not upgrade.
    href_base = f"drugs/{_page_dir(slug)}/{model_id}"
    if payload.get("review_status") == "needs_review":
        L += ['<span class="pk-missing">This model was built from a record that validation left '
              "at <b>needs review</b>: its values are not yet confirmed. See the record's "
              "blocking checks before relying on the curve.</span>", ""]
    dosing = _dosing_summary(template, payload)
    if dosing:
        L += [dosing, ""]
    L += [
        f'<dbs-fmusim paramsurl="{href_base}/{params_name}" '
        f'metaurl="assets/fmu/{template}.vr.json" '
        f'wasmurl="assets/fmu/{template}.js" '
        f'controlsurl="{href_base}/{controls_name}"></dbs-fmusim>', "",
        f"<sub>WebAssembly simulation using extracted parameters. The reference check compares "
        f"the browser peak with the recorded FMPy result and is disabled after parameter edits. "
        f"Template `{template}` · parameters `{params_name}` · controls `{controls_name}`. "
        f"*Simulator value* denotes a template default, not an extracted estimate.</sub>", "",
    ]
    return L


# The slider catalogue. Every FMU parameter the generic templates expose that a reader might
# meaningfully vary, in display order, with the unit it is shown in. `scale` converts the
# model's SI value (s, kg, m^3) to that display unit; sliders work in display units. A record's
# controls file is this list FILTERED to the parameters that record actually carries (plus
# `sim`/`fallback` entries), so a page never offers a slider for a value the paper never
# reported — Cl is absent from 8 enteral records, k21 from 13 two-compartment ones.
#
# `mult: true` — the slider is a multiplier of the record's own value, so 1.00× is exactly
# what the paper says. Used for every rate/volume/mass parameter EXCEPT Tlag: 274 records pin
# Tlag = 0, and a multiplier of zero can never move, so lag is an absolute range in minutes.
#
# adminDuration is deliberately NOT here. The export writes a fixed duration to encode an oral
# dose vs an infusion; letting a reader drag it would invent a regimen the record never
# described. It is still sent to the FMU at its extracted value (dbs-fmusim sends every key in
# `parameters`, sliders or not).
SIM_CONTROL_CATALOG: tuple[dict, ...] = (
    {"key": "adminMass", "label": "Dose", "unit": "mg", "scale": 1e6, "min": 0.1, "max": 4, "step": 0.05, "mult": True},
    {"key": "Cl", "label": "Clearance", "unit": "L/h", "scale": 3.6e6, "min": 0.2, "max": 3, "step": 0.05, "mult": True},
    {"key": "VdPerKg", "label": "Vd per kg", "unit": "L/kg", "scale": 1e3, "min": 0.2, "max": 3, "step": 0.05, "mult": True},
    {"key": "ka", "label": "Absorption rate ka", "unit": "1/h", "scale": 3600, "min": 0.2, "max": 5, "step": 0.05, "mult": True},
    {"key": "Tlag", "label": "Absorption lag", "unit": "min", "scale": 1 / 60, "min": 0, "max": 120, "step": 1},
    # k12…k31 are the templates' intercompartmental CLEARANCES (Q), not rate constants
    {"key": "k12", "label": "Q central→peripheral (k12)", "unit": "L/h", "scale": 3.6e6, "min": 0.2, "max": 5, "step": 0.05, "mult": True},
    {"key": "k21", "label": "Q peripheral→central (k21)", "unit": "L/h", "scale": 3.6e6, "min": 0.2, "max": 5, "step": 0.05, "mult": True},
    {"key": "VdpPerKg", "label": "Peripheral volume per kg", "unit": "L/kg", "scale": 1e3, "min": 0.2, "max": 3, "step": 0.05, "mult": True},
    {"key": "k13", "label": "Q central→deep (k13)", "unit": "L/h", "scale": 3.6e6, "min": 0.2, "max": 5, "step": 0.05, "mult": True},
    {"key": "k31", "label": "Q deep→central (k31)", "unit": "L/h", "scale": 3.6e6, "min": 0.2, "max": 5, "step": 0.05, "mult": True},
    {"key": "Vdp2PerKg", "label": "Deep volume per kg", "unit": "L/kg", "scale": 1e3, "min": 0.2, "max": 3, "step": 0.05, "mult": True},
    # parent + metabolite templates (PK_3M_3C / PK_3M_9C): the formation split and each
    # metabolite's own disposition — only records built on them carry these keys
    {"key": "CL1", "label": "Parent clearance, other routes", "unit": "L/h", "scale": 3.6e6, "min": 0.2, "max": 3, "step": 0.05, "mult": True},
    {"key": "q1_m11", "label": "Formation of metabolite 1", "unit": "L/h", "scale": 3.6e6, "min": 0.2, "max": 3, "step": 0.05, "mult": True},
    {"key": "q1_m21", "label": "Formation of metabolite 2", "unit": "L/h", "scale": 3.6e6, "min": 0.2, "max": 3, "step": 0.05, "mult": True},
    {"key": "CLm1", "label": "Metabolite 1 clearance", "unit": "L/h", "scale": 3.6e6, "min": 0.2, "max": 3, "step": 0.05, "mult": True},
    {"key": "Vd1m1", "label": "Metabolite 1 volume", "unit": "L", "scale": 1e3, "min": 0.2, "max": 3, "step": 0.05, "mult": True},
    {"key": "CLm2", "label": "Metabolite 2 clearance", "unit": "L/h", "scale": 3.6e6, "min": 0.2, "max": 3, "step": 0.05, "mult": True},
    {"key": "Vd1m2", "label": "Metabolite 2 volume", "unit": "L", "scale": 1e3, "min": 0.2, "max": 3, "step": 0.05, "mult": True},
    {"key": "weight", "label": "Body weight", "unit": "kg", "scale": 1, "min": 40, "max": 120, "step": 1},
    {"key": "F", "label": "Bioavailability", "unit": "", "scale": 1, "min": 0.05, "max": 1, "step": 0.05},
    {"key": "adminCount", "label": "Number of doses", "unit": "", "scale": 1, "min": 1, "max": 20, "step": 1},
    {"key": "adminPeriod", "label": "Dosage period", "unit": "h", "scale": 1 / 3600, "min": 1, "max": 48, "step": 0.5, "fallback": True},
    {"key": "stop_time", "label": "Simulated time", "unit": "h", "scale": 1 / 3600, "min": 8, "max": 120, "step": 1, "sim": True},
)


def pd_sim_controls_for(payload: dict) -> list[dict]:
    """Sliders for a PD sweep payload (x_axis set). Unlike the PK catalogue these cannot be a
    fixed list: the response unit (s, mg/dL, PRU …) and the exposure unit (ng/mL, mg/L, µM)
    are the record's own, so each control's display unit and scale come from the payload's
    `units`. Multipliers for E0 / Emax / EC50 (1.00× = the paper), an absolute Hill slider,
    and the sweep range in exposure display units (the `sim` control drives stop_time —
    exposure_per_s is one display unit per second, so the two are the same number)."""
    params = payload.get("parameters") or {}
    units = payload.get("units") or {}
    xa = payload.get("x_axis") or {}
    ya = payload.get("y_axis") or {}
    yunit, yscale = ya.get("display_unit") or "", 1.0 / (ya.get("factor") or 1.0)
    xunit, xscale = xa.get("display_unit") or "", 1.0 / (xa.get("factor") or 1.0)
    out = []
    if params.get("E0"):
        out.append({"key": "E0", "label": "Baseline E0", "unit": yunit, "scale": yscale,
                    "min": 0.2, "max": 3, "step": 0.05, "mult": True})
    if params.get("Emax"):
        out.append({"key": "Emax", "label": "Effect term Emax", "unit": yunit, "scale": yscale,
                    "min": 0.2, "max": 3, "step": 0.05, "mult": True})
    if params.get("EC50"):
        out.append({"key": "EC50", "label": "Potency EC50", "unit": xunit, "scale": xscale,
                    "min": 0.1, "max": 10, "step": 0.1, "mult": True})
    if "gamma" in params:
        out.append({"key": "gamma", "label": "Hill coefficient", "unit": "", "scale": 1,
                    "min": 0.5, "max": 5, "step": 0.1})
    # the range the engineer chose (engineer_pd.sweep_stop: where the curve moves), in display
    # units — 1 display unit per second — else 10×EC50
    ec50_disp = (params.get("EC50") or 0) * xscale
    stop_disp = (payload.get("stop_time") or 0) * (xa.get("per_s") or 1.0) * xscale
    span = stop_disp or (ec50_disp * 10 if ec50_disp else 1000.0)
    # named by what is swept, as extracted ('Clopidogrel H4 concentration range', 'Dose range')
    xl = str(xa.get("label") or "").strip()
    out.append({"key": "stop_time", "label": f"{xl[:1].upper()}{xl[1:]} range" if xl else "Exposure range",
                "unit": xunit,
                "scale": (xa.get("per_s") or 1.0) * xscale,
                "min": round(span / 10, 6), "max": round(span * 5, 6),
                "step": round(span / 100, 6), "sim": True})
    return out


def _time_control(c: dict, payload: dict) -> dict:
    """The "Simulated time" slider in a unit the record can be read in.

    Hours are right for a tablet and useless for a weekly GLP-1 analogue: semaglutide runs
    for 42 days, which as "1008 h" on an 8-120 h slider is a number nobody can set. The unit
    follows the record's own horizon — hours up to two days, days up to three weeks, weeks
    beyond — and the range is built around that horizon rather than around a tablet's.
    """
    stop = float(payload.get("stop_time") or 86400.0)
    if stop <= 48 * 3600:
        unit, sec, step = "h", 3600.0, 1.0
    elif stop < 14 * 86400:
        unit, sec, step = "d", 86400.0, 0.5
    else:
        # a fortnight or more is read in weeks: "3.00 wk" is a horizon a person can set,
        # "504 h" is a number they have to divide
        unit, sec, step = "wk", 7 * 86400.0, 0.5
    span = stop / sec
    c.update(unit=unit, scale=1 / sec, step=step,
             min=max(step, round(span / 8 / step) * step),
             max=max(round(span * 2 / step) * step, span + step))
    return c


def _period_control(c: dict, payload: dict) -> dict:
    """The dosing interval, scaled to the same horizon as the run.

    An 8-hourly tablet and a once-weekly analogue cannot share a 1-48 h slider: on a 3-week
    simulation, every position on that slider is "several doses a day", and the weekly
    schedule the record actually describes is unreachable. The interval tracks the horizon —
    a week's default on a weeks-long run, a day's floor, eight weeks' ceiling — while a
    short run keeps the hours it always had.
    """
    stop = float(payload.get("stop_time") or 86400.0)
    if stop < 14 * 86400:
        return c                                   # hours, as before
    day = 86400.0
    c.update(unit="d", scale=1 / day, min=1, max=56, step=1,
             default_s=7 * day)                    # a week, the usual interval at this scale
    return c


def sim_controls_for(payload: dict, meta: dict, *,
                     volume_per_kg: bool | None = None) -> list[dict]:
    """The catalogue filtered to what THIS record can drive — the same rule dbs-fmusim applies
    at runtime (startValue()), applied here so the file says exactly what will render.

    A control is kept when the record pins its key; a `fallback` control when the template
    pins it instead; a `sim` control always. A `mult` control whose base value is 0 is dropped
    rather than rendered as a slider that cannot move.

    The templates compute the volume as VdPerKg × weight, so body weight moves only the
    volume. When the paper gave an absolute volume (`volume_per_kg` False), weight has no
    meaning for the model and its slider is dropped, with a note on the volume slider; when
    it is unknown (None) the slider stays and says what it does. A control may carry a
    `note`, shown under it, and `needs` (another key that must exceed 1 for it to matter).
    """
    if payload.get("x_axis"):
        return pd_sim_controls_for(payload)
    params = payload.get("parameters") or {}
    tpl_params = meta.get("parameters") or {}
    vr = meta.get("vr") or {}
    out = []
    for c in SIM_CONTROL_CATALOG:
        k = c["key"]
        if c.get("sim"):
            out.append(_time_control(dict(c), payload)); continue
        if k == "adminPeriod":
            c = _period_control(dict(c), payload)
        if k not in vr:
            continue                          # the template has no such parameter at all
        if k in params:
            if c.get("mult") and not params[k]:
                continue
            doses_mg = payload.get("paper_doses_mg") or []
            if k == "adminMass" and len(doses_mg) == 2 and payload.get("paper_doses_kind") == "range":
                lo, hi = float(doses_mg[0]), float(doses_mg[1])
                # the paper's range, and only it: an absolute slider from its low to its high end
                out.append({"key": k, "label": "Dose", "unit": "mg", "scale": 1e6,
                            "min": lo, "max": hi, "step": round((hi - lo) / 100, 6) or lo})
                continue
            if k == "adminMass" and len(doses_mg) > 1:
                # the doses the paper gave, and only those: a choice, not a slider
                out.append({"key": k, "label": "Dose", "unit": "mg", "scale": 1e6,
                            "choices": [float(x) for x in doses_mg]})
                continue
            c = dict(c)
            if k == "weight":
                if volume_per_kg is False:
                    continue
                if volume_per_kg is None:
                    c["note"] = "Scales the volume (V = Vd per kg × weight) and nothing else."
            elif k == "VdPerKg" and volume_per_kg is False:
                c["note"] = ("The paper reports an absolute volume; it is held at "
                             f"{float(params.get('weight') or 70):g} kg × Vd per kg.")
            out.append(c)
        elif c.get("fallback") and k in tpl_params:
            out.append(dict(c))
    for c in out:
        if c["key"] == "adminPeriod" and any(o["key"] == "adminCount" for o in out):
            c["needs"] = "adminCount"           # one dose has no interval
    return out


def _write_sim_assets(docs_dir: Path, slug: str, model_id: str, payload: dict,
                      meta_path: Path, *,
                      volume_per_kg: bool | None = None) -> tuple[str, str] | None:
    """Publish the two per-record files the simulator fetches, next to the record's bundles.

    The KB is not served, so the record's params.json is copied onto the site; the controls
    file is derived from it. Both are byte-compared before writing, so an unchanged record
    leaves both files untouched in the published repo.
    """
    try:
        meta = json.loads(meta_path.read_text(encoding="utf-8"))
    except (json.JSONDecodeError, OSError):
        return None
    dest_dir = Path(docs_dir) / "drugs" / _page_dir(slug) / model_id
    dest_dir.mkdir(parents=True, exist_ok=True)
    params_name = f"{model_id}_params.json"
    controls_name = f"{model_id}_sim_controls.json"
    # sort_keys + fixed indent: the same record must serialise to the same bytes every build.
    params_text = json.dumps(payload, indent=1, sort_keys=True, ensure_ascii=False) + "\n"
    controls_text = json.dumps(sim_controls_for(payload, meta, volume_per_kg=volume_per_kg),
                               indent=1,
                               ensure_ascii=False) + "\n"
    for name, text in ((params_name, params_text), (controls_name, controls_text)):
        f = dest_dir / name
        if not f.is_file() or f.read_text(encoding="utf-8") != text:
            f.write_text(text, encoding="utf-8")
    return params_name, controls_name


def _xc_verdict_line(cc: dict, record: dict | None = None) -> str:
    """One sentence on what the independent readers make of this record — concrete: which
    reader, which field, which two values."""
    readers = _xc_readers(cc or {})
    if not readers:
        return ""
    combined = _xc_combined(cc)
    verdict = combined.get("verdict")
    if verdict == "confirmed":
        who = ", ".join(f"`{m}`" for m, _ in readers)
        return f"Independently confirmed by {who}."
    from pharmacolib.pk.scholarv2 import reader_is_empty
    worst = None
    for model, e in readers:
        if reader_is_empty(e):
            continue
        fields = [f for f in ((e or {}).get("fields") or [])
                  if str(f.get("agreement")) != "exact"]
        if fields and (worst is None or (e or {}).get("status_effect") == "block"):
            worst = (model, e, fields)
            if (e or {}).get("status_effect") == "block":
                break
    if not worst:
        return ""
    model, e, fields = worst
    f = fields[0]
    a_val, b_val = _xc_value(f.get("primary")), _xc_value(f.get("secondary"))
    more = (f"; it also differs on {len(fields) - 1} more field"
            + ("s" if len(fields) > 2 else "")) if len(fields) > 1 else ""
    block = (e or {}).get("status_effect") == "block"
    return (f"A second, independent reading of the paper (`{model}`) disagrees on "
            f"{_xc_field(f.get('path'), record)}: this record has {a_val}, the second reading "
            f"{b_val}{more}. "
            + ("That field shapes the model, so the record is marked disputed."
               if block else "That field does not shape the model."))


def _xc_field(path, record: dict | None = None) -> str:
    """The compared field in words: 'model.links' → 'the links between molecules',
    'values[Q22]' → 'CL' (the record's own label for that parameter)."""
    p = str(path or "").strip()
    named = {"model.links": "the links between molecules",
             "model.topology_template": "the model structure",
             "model.parameterization": "how the model is parameterised",
             "model.bioavailability.theta": "bioavailability",
             "screen.dose_compound": "which compound was dosed",
             "screen.primary_analyte": "which molecule was measured",
             "measured_compound": "which molecule was measured",
             "metabolites": "the metabolites", "population": "the population"}
    if p in named:
        return named[p]
    m = re.match(r"values\[(Q\d+)\]$", p)
    if m:
        lab = next((str(x.get("name") or x.get("label_verbatim") or "").split(" — ")[0]
                    for x in (record or {}).get("parameters") or []
                    if x.get("parameter_id") == m.group(1)), "")
        return f"the value of {_txt(lab)}" if lab else f"parameter {m.group(1)}"
    m = re.match(r"parameters\[(.+)\]$", p)
    if m:
        return f"the value of {_txt(m.group(1))}"
    return f"`{_txt(p)}`"


def _xc_value(v) -> str:
    """A cross-check value for prose: links as 'A → B (kind)', empty as 'none'."""
    if v in (None, "", [], {}):
        return "none"
    if isinstance(v, list) and all(isinstance(x, (list, tuple)) and len(x) >= 2 for x in v):
        return "; ".join(f"{_txt(x[0])} → {_txt(x[1])}" + (f" ({_txt(x[2])})" if len(x) > 2 else "")
                         for x in v[:3]) + (" …" if len(v) > 3 else "")
    return _cell(v)


def _render_guidance(rv: dict, *, heading: str = "### Reviewer guidance",
                     cc: dict | None = None, record: dict | None = None,
                     drug: str = "", names: set | None = None) -> list:
    """What is wrong with the record, in one bold sentence, then what the record shows.

    No "Why:" label (the sentence is the answer), no advice and no owning agent: the old
    "How to address: Check _transcribev2.yaml … re-run interpret" and "owner: scholar" named
    pipeline internals that mislead a domain expert and go stale with the code. A review
    written before the reviewer said it this way (only 'problem'/'actions') is re-said here
    from the record and its blocking reasons (pk.review_text, deterministic). When independent
    readers disagree, that is part of the picture and is stated concretely.
    """
    from pharmacolib.pk import review_text
    rv = rv or {}
    g = rv.get("reviewer_guidance") or {}
    summary, detail = str(g.get("summary") or "").strip(), str(g.get("detail") or "").strip()
    by = str(g.get("generated_by") or "")
    if not summary and (rv.get("blocking_reasons") or rv.get("final_status") or g):
        pv = review_text.plain_verdict(
            record or {}, drug=drug, status=str(rv.get("final_status") or ""),
            blocking=list(rv.get("blocking_reasons") or []),
            advisory=list(rv.get("advisory_reasons") or []),
            checks=list(rv.get("checks") or []), gap=g.get("suspected_gap"), names=names)
        summary, detail, by = pv["summary"], pv["detail"], pv["generated_by"]
    xc = _xc_verdict_line(cc or {}, record)
    if not summary and not xc:
        return []
    L = [heading, ""]
    if summary:
        L += [f"**{_txt(summary)}**", ""]
    if detail:
        L += [_txt(detail), ""]
    if xc:
        L += [xc, ""]
    # who put the verdict into words: an LLM note names its model, so a reader can weigh it
    model = str((g.get("written_by") or {}).get("model") or "") if by == "llm" else ""
    if model:
        L += [f"<sub>reviewed by {_txt(model)}</sub>", ""]
    elif by == "llm":
        L += ["<sub>reviewed by an LLM (model not recorded)</sub>", ""]
    elif by == "template" and summary:
        L += ["<sub>reviewed by rule template (no LLM)</sub>", ""]
    elif by == "raw":
        L += ["<sub>the checker's own wording — not yet put into words by an LLM</sub>", ""]
    return L


# The public site the page URL in a problem report points at. Overridable for a fork or a
# staging site. Where the report goes is pharmacolib.docs.issues' business: pages link /issues.
SITE_URL = os.environ.get("PHARMACOLIB_SITE_URL", "https://pharmacolibrary.github.io/")
# The release a build belongs to (e.g. v26.09), named in the footer and in a problem report.
# Empty by default: a per-commit tag would rewrite every page on every commit, which the
# hash-before-write determinism exists to prevent.
RELEASE = os.environ.get("PHARMACOLIB_RELEASE", "")

DISCLAIMER = ("Research data extracted by software from published papers; not clinically "
              "validated and not for dosing decisions.")


def _full_citation(cit: dict) -> str:
    """The citation as a record page shows it: every author up to six (then 'et al.'), the
    full title and journal — the drug page's table clips both to fit a cell."""
    if not cit.get("matched"):
        return _txt(cit.get("citation"))
    names = [str(n) for n in (cit.get("authors") or []) if str(n).strip()]
    who = ", ".join(names[:6]) + (" et al." if len(names) > 6 else "")
    bits = [b for b in (who, cit.get("title"), cit.get("journal")) if b]
    if not bits:
        return _txt(cit.get("citation"))
    out = ". ".join(str(b).strip().rstrip(".") for b in bits)
    return _txt(out + (f" ({cit['year']})" if cit.get("year") else "") + ".")


def _n_subjects(sp: dict):
    """study_population.n_subjects; a few records carry the whole screen answer as a JSON
    string there, from which the count is taken."""
    n = (sp or {}).get("n_subjects")
    if isinstance(n, str) and n.strip().startswith("{"):
        try:
            n = json.loads(n).get("n_subjects")
        except (ValueError, AttributeError):
            n = None
    return n if n not in ("", "unknown", "None") else None


def _render_population(r: dict) -> list[str]:
    """Who was studied and how they were dosed, from interpret's study_population and doses."""
    interp, scr = r["interpret"], r["screen"] or {}
    sp = _study_population(interp)
    L = ["## Population and dosing", ""]
    pop = sp.get("label") or interp.get("population") or scr.get("population")
    bits = [f"**Population:** {_txt(pop)}" if pop else ""]
    if sp.get("condition") and str(sp["condition"]).lower() not in ("unknown", "none"):
        bits.append(f"condition {_txt(sp['condition'])}")
    if sp.get("age_class") and sp["age_class"] not in ("unknown",):
        bits.append(f"age group {_txt(sp['age_class'])}")
    n = _n_subjects(sp)
    if n:
        bits.append(f"n = {_txt(n)}")
    line = " · ".join(b for b in bits if b)
    if line:
        L += [line + ".", ""]
    d = interp.get("doses") or {}
    if isinstance(d, dict) and (d.get("values_mg") or d.get("values") or d.get("route")):
        vals = d.get("values_mg") or d.get("values") or []
        unit = "mg" if d.get("values_mg") else (d.get("unit") or "")
        amount = ", ".join(f"{v:g}" if isinstance(v, (int, float)) else str(v) for v in vals)
        parts = [f"{amount} {unit}".strip() if amount else "",
                 str(d.get("route")) if d.get("route") not in (None, "unknown") else "",
                 str(d.get("regimen")) if d.get("regimen") not in (None, "unknown") else "",
                 f"every {d['interval_h']:g} h" if isinstance(d.get("interval_h"), (int, float)) else ""]
        L += ["**Dosing:** " + _txt(", ".join(x for x in parts if x)) + ".", ""]
    dose, meas = scr.get("dose_compound"), interp.get("measured_compound")
    if dose and meas and str(dose).lower() != str(meas).lower():
        L += [f"**Dosed compound ≠ measured compound:** dosed {_txt(dose)}, measured {_txt(meas)}.", ""]
    if len(L) == 2:
        L += ["_The paper's population and dosing were not captured._", ""]
    return L


def _trust_line(r: dict, rv: dict) -> list[str]:
    """The one plain sentence under the badge: what the status means for THIS record. It keeps
    the old "reviewer before any numbers" intent — a reader meets the verdict first — while the
    reviewer's full note moves into Evidence & review."""
    status = r["effective_status"]
    t = _vocab.term(status)
    out = []
    if r["stale"]:
        out.append(f"This record was reviewed on {_stamp(r['reviewed_at'])} "
                   f"({_txt(_status_label(r['review_status']))}), but the paper was screened again "
                   f"on {_stamp(r['upstream_at'])}, so that review may no longer match the record. "
                   "Until it is reviewed again, the status shown comes from the automatic checks.")
    g = (rv or {}).get("reviewer_guidance") or {}
    if t in ("needs_review", "rejected") and g.get("summary"):
        out.append(_txt(str(g["summary"]).strip()))
    elif t in ("needs_review", "rejected"):
        out.append("The values below are the extraction as recorded and are not verified; "
                   "Evidence & review says what failed.")
    elif t == "not_simulated" and not r["has_review"]:
        out.append("Extracted and checked against closed-form rules; no simulation has been "
                   "compared with the paper yet.")
    return ([f"> {' '.join(out)}", ""] if out else [])


def _report_link(slug: str, r: dict | None = None) -> str:
    """'Report a problem' — an issue pre-filled with what identifies the record, or the drug
    when `r` is None, through the site's /issues page (docs.issues), which forwards it to the
    tracker. A popPK record names itself by model_id, a PD or PGx record by id."""
    from pharmacolib.docs.issues import report_link
    rid = (r.get("model_id") or r.get("id")) if r else None
    page = f"{SITE_URL}#/drugs/{_page_dir(slug)}/" + (rid or "")
    lines = [f"Drug: {slug}"]
    if r:
        lines += [f"Record: {rid}", f"Paper: {r.get('stem')}"]
    body = "\n".join(lines + [f"Page: {page}", f"Build: {RELEASE or PIPELINE_VERSION}", "",
                              "What is wrong:", ""])
    title = f"[{slug}] {rid}" if r else f"[{slug}]"
    what = "this record" if r else "this page"
    return report_link(f"Report a problem with {what}", title, body)


def _phenotype_values_table(sups: list[dict]) -> list[str]:
    """The paper's values per phenotype group for this model (phenotype supplements, folded
    in by _records): one row per label, one column per group, as printed."""
    if not sups:
        return []
    groups = [str(s.get("phenotype") or s.get("population") or "?") for s in sups]
    labels: dict[str, dict[str, str]] = {}
    for g, s in zip(groups, sups):
        for p in s.get("parameters") or []:
            lab = str(p.get("label_verbatim") or p.get("name") or "")
            if lab and _has_value(p):
                labels.setdefault(lab, {})[g] = _cell(p.get("value")) + (
                    f" {_cell(p.get('unit_verbatim'))}" if p.get("unit_verbatim") else "")
    if not labels:
        return []
    L = ["### Values per phenotype", "",
         "The paper gives these values for each phenotype group of this model.", ""]
    L += _md_table(["label"] + [_cell(g) for g in groups],
                   [[_cell(lab)] + [v.get(g, "—") for g in groups] for lab, v in labels.items()])
    return L


def _render_detail_page(a: Artifacts, slug: str, r: dict, docs_dir: Path) -> str:
    """A record page, reading layer first: what the paper is, who was studied, the model and
    its parameters, the caveats — then ONE folded "Evidence & review" block with the audit
    detail (reviewer note, cross-checks, the C/T checks, departures, the full parameter
    columns). Nothing is dropped; the order says what a reader needs first."""
    interp = r["interpret"]
    rv = r["review"]
    stem = r["stem"]
    cit = r["citation"]
    name = a.manifest.get("generic_name") or slug
    cc = _xc_entry(a.xcheck, r.get("key") or r["stem"])

    # Tabs. The marks are sentinels the tab plugin in index.html splits on (doneEach hook):
    # everything before the first is page header and stays put, each mark opens a panel, and
    # pk-tab-end closes the last one so the footer stays outside. Splitting in the DOM rather
    # than wrapping the markdown is deliberate — docsify does not re-enter markdown inside an
    # HTML block, so a wrapper div would render the whole Information tab as literal text.
    #
    # The Information mark comes FIRST, before the title: the title and the status badge
    # belong to that tab, so the Models and Simulation tabs open with their own content at
    # the top of the page instead of under a header to scroll past.
    L = [_crumbs(_root_crumbs(a)
                 + [{"label": name, "href": f"drugs/{_page_dir(slug)}/"},
                    {"label": f"{r['stem']} · {r['scenario']}"}]) + _recnav(a, r["model_id"]),
         '<div class="pk-tab-mark" data-tab="Information"></div>', "",
         f"# {name} — `{r['model_id']}`", "",
         # one trust badge here; the cross-check badge and the legend are in Evidence & review
         f"> ## {_badge(r['effective_status'], r['stale'], title=_caveat_tip(rv))}"
         + _species_badge(slug, r["stem"]), ""]
    L += _trust_line(r, rv)
    meas = interp.get("measured_compound")
    # Record metadata is not a web component. The working simulator is emitted below.
    L.append('<div class="pk-model-meta" hidden'
             f' drug="{_attr(name)}"'
             f' model-id="{_attr(r["model_id"])}"'
             f' status="{_attr(r["effective_status"])}"'
             f' stale="{_attr("true" if r["stale"] else "false")}"'
             f' population="{_attr(r["screen"].get("population"))}"'
             f' measured-compound="{_attr(meas)}"'
             f' parameterization="{_attr(interp.get("parameterization"))}"'
             f' topology="{_attr(interp.get("topology_template"))}"'
             "></div>")
    L.append("")

    # 1. citation, in full
    L.append("## Citation")
    L.append(_full_citation(cit))
    if cit.get("doi"):
        L.append(f"  ·  DOI: [{cit['doi']}](https://doi.org/{cit['doi']})")
    L.append("")

    # 2. population and dosing
    L += _render_population(r)
    L += _species_line(slug, r["stem"])

    # 3. the model, with its diagram (moved up from the Models tab)
    ms = _model_structure(a, r)
    n, cov = _param_counts(interp)
    L.append("## Model")
    L.append("")
    L.append(f"**Structure:** {_txt(ms['long'])}"
             + (f" — template `{ms['template']}`" if ms["template"] else "") + ".  ")
    params = interp.get("parameters") or []
    apparent_names = sorted({p.get("name") for p in params
                             if p.get("name") and str(p.get("name")).endswith("/F")})
    pzn = interp.get("parameterization")
    if apparent_names:
        L.append(f"**Parameterization:** {', '.join(apparent_names)} — {_txt(pzn)}, "
                 f"F unknown (apparent — bioavailability not identifiable).  ")
    elif pzn:
        L.append(f"**Parameterization:** {_txt(pzn)}.  ")
    L.append(f"**Parameters:** {n} extracted"
             + (f", plus {cov} covariate effect{'s' if cov != 1 else ''}" if cov else "") + ".  ")
    L.append("**Availability:** " + _model_availability(slug, r["model_id"])["line"])
    L.append("")
    L += _diagram_figure(docs_dir, slug, r["model_id"])

    # 4. parameters — the reading columns only. Values are ALWAYS shown. A not-accepted
    # record used to have its numbers withheld ("—(suppressed)"), which left a page whose
    # Models tab offered the built bundles and whose Simulation tab ran the FMU on exactly
    # those numbers while the Information tab hid them (ibuprofen Brown_1998::ibu05,
    # needs_review on a T1 miss). The badge and the note carry the verdict.
    unverified = r["effective_status"] not in _ACCEPTED
    real = [p for p in params if p.get("parameter_id") and _has_value(p)]
    unresolved = [p for p in params if not (p.get("parameter_id") and _has_value(p))]
    L.append("## Parameters")
    if unverified:
        L.append(f"> ⚠️ Status \"{_txt(_status_label(r['effective_status']))}\": these are the "
                 "values as extracted, **not verified**. Any model or simulator on the other "
                 "tabs runs on these numbers.")
        L.append("")
    prov = _provenance_panel(a, slug, r, docs_dir, real) if real else None
    if prov:
        L += [prov[0], ""]
    if real:
        table = _md_table(["label", "parameter", "value", "unit", "RSE%", "covariates", "IIV"],
                          [[_cell(p.get("label_verbatim")), _cell(p.get("name")),
                            _cell(p.get("value")), _cell(p.get("unit_verbatim")),
                            _cell(p.get("rse_percent")),
                            _cell(_covariate_text(p.get("covariate_effects"))), _iiv_text(p)]
                           for p in real], keep=("value", "unit"))
        L += table
        if prov:
            L += ([] if L[-1] == "" else [""]) + [prov[1], ""]
    else:
        L.append("_No resolved parameters._\n")
    L += _phenotype_values_table(r.get("phenotype_supplements") or [])

    # 5. caveats as plain sentences
    caveats = [t for _, t in _caveat_lines(rv)]
    cur = ((a.overrides or {}).get(stem) or {}).get("_curation") if a.overrides else None
    if caveats:
        L += ["## Caveats", ""] + [f"- {_txt(t)}" for t in caveats] + [""]
    tc = r.get("truth_confirmed")
    if tc:
        before = r.get("status_before_truth")
        L += ["## Curated through the ground truth", "",
              f"A person extracted this paper's parameters by hand for the benchmark ground "
              f"truth, and this record's values agree with it ({_cell(tc.get('matched'))} of "
              f"{_cell(tc.get('truth_param_count'))} parameters within "
              f"{_cell(tc.get('tolerance'))}), so it is shown as Curated (human-checked). "
              + (f"The automatic reviewer's verdict was {_txt(_vocab.label(before))} "
                 f"({_txt(before)})." if before else ""), ""]
    if cur:
        L.append("## Manual curation")
        L.append(f"- **curated by:** {_txt(cur.get('curated_by'))}")
        L.append(f"- **date:** {_txt(cur.get('curated_at'))}")
        L.append(f"- **source checked:** {_txt(cur.get('source_checked'))}")
        L.append(f"- **reason:** {_txt(cur.get('reason'))}")
        L.append("")

    # 6. Evidence & review: every audit detail, folded. Markdown inside <details> renders
    # because each part is separated from the tags by a blank line.
    L += ['<details class="pk-evidence"><summary>Evidence &amp; review</summary>', ""]
    L += [f"**Status and checks:** {_badge(r['effective_status'], r['stale'], title=_caveat_tip(rv))}"
          + _xc_badge(cc) + _species_badge(slug, r["stem"]), ""]
    L += _badge_legend()
    L += _render_guidance(rv, cc=cc, record=interp, drug=name, names=_drug_names(a, slug))
    if not r["has_review"]:
        L.append("_No reviewer record yet — the status is the scholar's closed-form checks; "
                 "simulation-based reviewer checks have not been run._\n")
    if real:
        rows = []
        for p in real:
            srcs = p.get("source") or []
            srcs = srcs if isinstance(srcs, list) else [srcs]
            rows.append([
                _cell(p.get("label_verbatim")),
                f"`{_cell(p.get('parameter_id'))}` · {_cell(p.get('name'))}",
                _cell(p.get("value")), _cell(p.get("unit_verbatim")),
                _num(p.get("value_si")), _si_unit_of(p), _unit_text(p.get("unit_canonical")),
                _cell(p.get("rse_percent")), _link_text(p),
                _cell(", ".join(str(s) for s in srcs)),
                _cell(_covariate_text(p.get("covariate_effects"))),
                _iiv_text(p),
            ])
        L.append("### All parameter columns")
        L.append("")
        table = _md_table(["label (paper)", "Q-code · name", "value", "unit", "value_si",
                           "unit_si", "unit_canonical", "RSE%", "link", "source", "covariates",
                           "IIV"], rows, keep=("value", "unit"))
        L += table
        L += _legend("Parameter definitions", _shown_legend(_PARAM_LEGEND, table),
                     notes=_PLACEHOLDERS)
    if unresolved:
        L.append("### Unresolved rows _(no Q-code or no value — not parameters)_")
        L.append("")
        L += _md_table(["label (paper)", "Q-code", "value", "link"],
                       [[_cell(p.get("label_verbatim") or p.get("name")),
                         _cell(p.get("parameter_id")), _cell(p.get("value")),
                         _cell(p.get("link_method"))] for p in unresolved])
    L.append(_render_departures(a, r))
    L.append(_render_validation(a, r))
    # No "Raw artifacts" list: it printed paths built from the local KB directory, which mean
    # nothing on the public site and disclose the machine's layout.
    L += ["", "</details>", ""]

    L.append('<div class="pk-tab-mark" data-tab="Models"></div>')
    L.append("")
    _rejected = str(r.get("effective_status") or "").lower() == "rejected"
    L += _render_models_tab(docs_dir, slug, r["model_id"], rejected=_rejected, diagram=False,
                            citation=cit)

    L.append('<div class="pk-tab-mark" data-tab="Simulation"></div>')
    L.append("")
    L += _render_simulation_tab(docs_dir, slug, r["model_id"],
                                reference=_paper_reference(r.get("review")),
                                volume_per_kg=_volume_per_kg(r))

    L.append('<div class="pk-tab-end"></div>')
    L.append("")
    L.append("---")
    L.append(f"<sub>{DISCLAIMER} {_report_link(slug, r)}</sub>  ")
    # The stamp is the RECORD'S OWN artifact time, not the build time: this renderer is
    # deterministic (render → hash → write only on change), and a build timestamp would make
    # every page differ on every run — thousands of no-op diffs, and the "skipped" count that
    # proves nothing changed would never be non-zero again.
    L.append(f"<sub>{_footer_release()}"
             + (f" · extracted {_stamp(r.get('upstream_at'))}" if r.get("upstream_at") else "")
             + "</sub>")
    L.append("")
    return "\n".join(L)


def _provenance_panel(a: "Artifacts", slug: str, r: dict, docs_dir: Path,
                      real: list[dict]) -> tuple[str, str] | None:
    """The two lines that make the parameter table a picker for <dbs-provenance>: a hidden
    marker placed before the table naming each row's parameter key, and the folded panel
    after it. Writes the record's _provenance.json beside its other per-model files.

    The marker is a separate element, not a wrapper: docsify does not re-enter markdown inside
    an HTML block, so a <div> around the table would print it as text. pk-provenance-hook.js
    finds the table that follows the marker, makes its rows selectable, and sets the panel's
    `param` attribute; `?param=<key>` in the route opens the panel on that parameter. Both
    lines are ONE line each: a custom tag split across lines is not an HTML block in
    CommonMark and would not upgrade. None for a record without stage provenance (curated).
    """
    from pharmacolib.docs import provenance as _prov
    try:
        doc = _prov.record_doc(a, slug, r)
    except Exception as e:                       # noqa: BLE001 - a page renders without it
        print(f"[provenance] {slug} {r.get('model_id')}: {type(e).__name__}: {e}")
        return None
    if not doc:
        return None
    name = _prov.write_doc(docs_dir, _page_dir(slug), doc)
    keys = {id(p): k for p, _, k in _prov.keyed_params(r)}
    row_keys = " ".join(keys.get(id(p), "-") for p in real)
    href = f"drugs/{_page_dir(slug)}/{r['model_id']}/{name}"
    return (f'<div class="pk-prov-rows" hidden data-keys="{_attr(row_keys)}"></div>',
            '<details class="pk-provenance"><summary>Parameter provenance: select a row of '
            'the table to trace its value from the paper to the model</summary>'
            f'<dbs-provenance srcurl="{_attr(href)}" list="off"></dbs-provenance></details>')


def _has_value(p: dict) -> bool:
    """A populated parameter row needs a point VALUE. A row with only a value_expression
    (a covariate equation / OCR-garbled formula, e.g. Q61 'F ¼ XÁ Weight…') is not a
    parameter — it goes to the unresolved-rows table."""
    return p.get("value") is not None


def _render_departures(a: Artifacts, r: dict) -> str:
    interp = r["interpret"]
    L = ["## Departures & gaps", ""]
    dev = _load_json(a.dir / "models" / "modelica"
                     / f"{r['model_id']}.deviation.json") or {}
    devs = dev.get("deviations") or []
    if devs:
        L.append("**Deviations:**")
        for d in devs:
            cons = f" — consequence: {_txt(d.get('consequence'))}" if d.get("consequence") else ""
            L.append(f"- `{_txt(d.get('kind'))}`: {_txt(d.get('detail'))}{cons}")
        L.append("")
    defaulted = dev.get("defaulted") or []
    if defaulted:
        L.append("**Defaulted parameters:** " + ", ".join(_txt(x) for x in defaulted))
        L.append("")
    # UNION, in order, deduplicated — not `interp or dev`. The engineer appends its own flags
    # to the deviation report (e.g. "composite downgraded to a 1C model of the measured
    # compound"), decisions taken AFTER interpret that the reader must see. With `or`, any
    # interpret flag at all shadowed every engineer flag, so a record whose template was
    # rewritten at build time said nothing about it on its page.
    _seen: set = set()
    flags = [f for f in [*(interp.get("interpretation_flags") or []),
                         *(dev.get("interpretation_flags") or [])]
             if not (str(f) in _seen or _seen.add(str(f)))]
    if flags:
        L.append("**Interpretation flags:**")
        for f in flags:
            L.append(f"- {_txt(_plain_codes(f))}")
        L.append("")
    notes = ((a.transcribe or {}).get(r["stem"]) or {}).get("extraction_notes") or []
    if notes:
        L.append("**Extraction notes:**")
        for n in notes:
            L.append(f"- {_txt(_plain_codes(n))}")
        L.append("")
    if len(L) == 2:
        L.append("_None recorded._\n")
    return "\n".join(L)


_GT_BADGE = {"confirmed": "pk-badge--green", "unconfirmed": "pk-badge--orange"}


_PARAMETER_NAMES: dict[str, str] | None = None


def _parameter_name(parameter_id: object) -> str:
    """Return the canonical PK ontology name for a Q-code, if available."""
    global _PARAMETER_NAMES
    if _PARAMETER_NAMES is None:
        # paths.INPUTS, not a __file__-relative walk: this module used to live in the repo
        # root, where 'data/inputs/...' happened to resolve.
        from pharmacolib import paths as _paths
        ontology = _paths.INPUTS / "pk_ontology" / "pk_parameters.csv"
        try:
            with ontology.open(encoding="utf-8-sig", newline="") as handle:
                _PARAMETER_NAMES = {
                    row["parameter_id"].strip(): row.get("parameter_name", "").strip()
                    for row in csv.DictReader(handle)
                    if (row.get("parameter_id") or "").strip()
                }
        except OSError:
            _PARAMETER_NAMES = {}
    return _PARAMETER_NAMES.get(str(parameter_id or ""), "")


_XC_BADGE = {"elevate": "pk-badge--green", "flag": "pk-badge--orange",
             "block": "pk-badge--red", "retry_primary": "pk-badge--orange"}
_XC_WORD = {"elevate": "confirmed", "flag": "partly confirmed",
            "block": "not confirmed", "retry_primary": "primary re-run"}
# The badge beside the status badge. It names the CHECK, not the record — 'cross-checked'
# alone would read as "verified", which a disagreement is the opposite of.
_XC_LABEL = {"elevate": "cross-checked ✓", "flag": "cross-check: partial",
             "block": "cross-check: disputed", "retry_primary": "cross-check: re-run"}
_XC_LEGEND = [
    ("second reader", "Additional extraction model; the default uses a different model family. Multiple readers are supported."),
    ("agreement", "Proportion of compared fields in agreement."),
    ("verdict", "confirmed: full agreement; partly confirmed: non-structural discrepancy; not confirmed: structural discrepancy; primary re-run: hinted retry after an empty primary extraction."),
    ("combined", "Confirmed only when all responding readers agree; a structural discrepancy makes the result disputed."),
    ("kept", "Primary extraction retained; discrepancies require review rather than automatic replacement."),
]


_XC_BADGE_LEGEND_ROWS = [
    ('<span class="pk-badge pk-badge--green">cross-checked ✓</span>',
     "All responding readers agree on all compared fields; fractions indicate agreeing/total readers."),
    ('<span class="pk-badge pk-badge--orange">cross-check: partial</span>',
     "At least one non-structural discrepancy or incomplete reader agreement."),
    ('<span class="pk-badge pk-badge--red">cross-check: disputed</span>',
     "At least one structural-parameter discrepancy; primary extraction retained pending review."),
    ('<span class="pk-badge pk-badge--neutral">cross-check: no answer</span>',
     "A second reader re-read the paper but extracted nothing for this record: neither evidence for nor against it."),
]


# Backends that only host open-weight models: 'ollama:gpt-oss:120b' and
# 'einfracz:gpt-oss-120b' are the same weights served from two places, so the prefix is
# dropped. A provider prefix ('openai:gpt-6-luna') stays part of the name.
_HOST_BACKENDS = ("ollama", "ollama-cloud", "ollama_cloud", "einfracz")


def _reader_key(model) -> str:
    """A reader's model name without its backend spelling: 'gpt-oss:120b', 'gpt-oss-120b',
    'GPT-OSS_120B', 'ollama:gpt-oss:120b' and 'einfracz:gpt-oss-120b' are one model. A
    provider prefix ('openai:gpt-6-luna') names a different service and is kept apart only by
    what follows it."""
    m = str(model or "").strip().lower()
    head, sep, rest = m.partition(":")
    if sep and head in _HOST_BACKENDS and rest:
        m = rest
    return re.sub(r"[:_\s]+", "-", m)


def _xc_readers(cc: dict) -> list[tuple]:
    """[(model, entry)] for every second reader that looked at this paper, newest first.

    A record cross-checked by two models carries one entry per model; a record from before
    the readers list existed carries only the flat fields, which are presented as one reader
    so the page looks the same either way."""
    readers = (cc or {}).get("readers") or {}
    if readers:
        newest = sorted(readers.items(),
                        key=lambda kv: str((kv[1] or {}).get("checked_at") or ""), reverse=True)
        # One model under two backends' spellings (e-INFRA's gpt-oss-120b, Ollama's
        # gpt-oss:120b) is ONE reader read twice: keep its newest reading, or the badge counts
        # the same model as two independent agreements.
        seen: set = set()
        out = []
        for m, e in newest:
            k = _reader_key(m)
            if k not in seen:
                seen.add(k)
                out.append((m, e))
        return out
    model = (cc.get("models") or {}).get("secondary") or cc.get("secondary_model")
    if not model:
        return []
    summary = cc.get("summary") or {}
    return [(model, {"status_effect": cc.get("status_effect"),
                     "agreement_rate": summary.get("agreement_rate", cc.get("agreement_rate")),
                     "n_compared": summary.get("n_compared"), "n_agree": summary.get("n_agree"),
                     "fields": [f for f in (cc.get("fields") or cc.get("disagreements") or [])
                                if str(f.get("agreement")) != "exact"]})]


def _xc_combined(cc: dict) -> dict:
    """The record's verdict over ALL its readers — never the most favourable one.

    'confirmed' requires every reader that answered to agree; one reader disagreeing on a
    structural parameter makes the record 'disputed' — unless at least as many readers agree,
    which with the first reading outvotes it: 'majority' (scholarv2.majority_verdict).
    """
    from pharmacolib.pk.scholarv2 import majority_verdict, n_backing, reader_is_empty
    readers = _xc_readers(cc)
    # The stored verdict is kept unless merging same-model readers changed the reader set it
    # was computed over, or a reader gave no answer (stored verdicts from before
    # reader_is_empty counted such a reader as a disagreement).
    if ((cc or {}).get("combined") and len(readers) == len((cc or {}).get("readers") or readers)
            and not any(reader_is_empty(e) for _, e in readers)):
        return cc["combined"]
    entries = {m: e for m, e in readers
               if (e or {}).get("status_effect") and not reader_is_empty(e)}
    if not entries:
        return {"verdict": "unchecked", "n_agree": 0, "n_readers": 0}
    agree = [m for m, e in entries.items() if e["status_effect"] == "elevate"]
    blocked = [m for m, e in entries.items() if e["status_effect"] == "block"]
    verdict = majority_verdict(len(agree), len(blocked), len(entries), n_backing(entries.values()))
    return {"verdict": verdict, "n_agree": len(agree), "n_readers": len(entries)}


_XC_VERDICT_BADGE = {"confirmed": "pk-badge--green", "partial": "pk-badge--orange",
                     "majority": "pk-badge--green", "disputed": "pk-badge--red"}
_XC_VERDICT_LABEL = {"confirmed": "cross-checked ✓", "partial": "cross-check: partial",
                     "majority": "cross-checked ✓ (majority)", "disputed": "cross-check: disputed"}


_SPECIES: dict = {}


def _species_of(slug: str, stem: str | None, *, guideline: bool = False) -> dict:
    """{'species', 'source'} of the paper behind a record (pk.species: the popPK screen's
    answer, else the title/abstract rules). Cached per drug."""
    from pharmacolib.pk import species as _sp
    if slug not in _SPECIES:
        from pharmacolib import paths as _p
        d = _p.find_drug_dir(_slug(slug))
        _SPECIES[slug] = _sp.PaperSpecies(d) if d else None
    ps = _SPECIES[slug]
    if ps is None:
        return {"species": _sp.UNKNOWN, "source": ""}
    return ps.of(stem, guideline=guideline)


def _species_how(sp: dict) -> str:
    """Who decided the species, with the model's probability when it gave one."""
    p = sp.get("p_nonhuman")
    prob = f", p(non-human) {p:.2f}" if isinstance(p, (int, float)) else ""
    return {"llm": f"an LLM reading of the title and abstract"
                   + (f" by {sp['model']}" if sp.get("model") else "") + prob,
            "relevance screen": f"the LLM relevance screen{prob}",
            "popPK screen": "the LLM popPK screen",
            "rules": "keyword rules on the title and abstract — no LLM answer yet",
            }.get(sp.get("source"), "the paper")


def _species_badge(slug: str, stem: str | None, *, guideline: bool = False) -> str:
    """A badge for a record that is NOT from a human study (animal, mixed, in vitro); nothing
    for a human or undetermined one. The model and its simulation are still shown — a
    veterinary popPK model is still a model — the badge only says whose it is."""
    from pharmacolib.pk import species as _sp
    sp = _species_of(slug, stem, guideline=guideline)
    if _sp.is_human(sp["species"]):
        return ""
    how = _species_how(sp)
    tip = {"in vitro": "In-vitro data (cells, tissue or microsomes), not measured in people",
           "human + animal": "The paper reports both human and animal data",
           "other organism": "Data from bacteria, fungi or plants, not measured in people"}.get(
        sp["species"], f"Animal study ({sp['species']}), not measured in people")
    return (f' <span class="pk-badge pk-badge--species" title="{_txt(tip)} (from {how}).">'
            f'{_txt(sp["species"])}</span>')


def _pgx_is_guideline(r: dict) -> bool:
    rec = r.get("rec") or {}
    return (str(r.get("status")) == "guideline_estimate"
            or rec.get("source") == "guideline_derived" or rec.get("status") == "guideline_estimate")


def _species_line(slug: str, stem: str | None, *, guideline: bool = False) -> list[str]:
    """The record page's plain statement of a non-human source, under the badges."""
    from pharmacolib.pk import species as _sp
    sp = _species_of(slug, stem, guideline=guideline)
    if _sp.is_human(sp["species"]):
        return []
    how = _species_how(sp)
    if sp["species"] == "human + animal":
        body = ("The paper reports both human and animal data; check which group this record "
                "describes before reading it as human pharmacology")
    else:
        what = {"in vitro": "an in-vitro study (cells, tissue or microsomes)",
                "other organism": "a study in another organism (bacteria, fungi or plants)",
                }.get(sp["species"], f"an animal study ({sp['species']})")
        body = (f"This record comes from {what}, not from people. The values, the model and its "
                "simulation are shown as the paper reports them — they describe that system, "
                "not human pharmacology")
    return [f"> **Species: {_txt(sp['species'])}.** {body} (read from {how}).", ""]


def _xc_badge(cc: dict) -> str:
    """A second badge beside the record's status: was this reading confirmed by another model?

    Only for a record the check actually ran on — most of the KB is unchecked, and a grey
    'not cross-checked' on every page would say nothing while crowding the status that
    matters. The title carries the pair and the rate, so the badge stays two words."""
    if not cc:
        return ""
    from pharmacolib.pk.scholarv2 import reader_is_empty
    readers = _xc_readers(cc)
    combined = _xc_combined(cc)
    verdict = combined.get("verdict")
    if readers and all(reader_is_empty(e) for _, e in readers):
        # Every second reader came back with nothing: the check ran but has no opinion. The
        # old fallback below read its 'block' stamp and called such a record disputed.
        who = ", ".join(m for m, _ in readers)
        return (f' <span class="pk-badge pk-badge--neutral" title="{_txt(who)} re-read this '
                f'paper but extracted nothing for this record — no evidence for or against '
                f'it. Primary extraction retained.">cross-check: no answer</span>')
    if verdict in _XC_VERDICT_LABEL:
        label = _XC_VERDICT_LABEL[verdict]
        css = _XC_VERDICT_BADGE[verdict]
        n, total = combined.get("n_agree", 0), combined.get("n_readers", 0)
        if total > 1:
            label += f" {n}/{total}"
        tip = ("re-read by " + ", ".join(f"{m} ({_XC_WORD.get(str((e or {}).get('status_effect')), '?')}"
                                         + (f", agreement {e.get('agreement_rate')}"
                                            if (e or {}).get("agreement_rate") is not None else "")
                                         + ")" for m, e in readers)
                 + ". Primary extraction retained.")
        return f' <span class="pk-badge {css}" title="{_txt(tip)}">{label}</span>'
    effect = str(cc.get("status_effect") or "")
    if effect not in _XC_LABEL:
        return ""
    summary = cc.get("summary") or {}
    rate = summary.get("agreement_rate", cc.get("agreement_rate"))
    sec = (cc.get("models") or {}).get("secondary") or cc.get("secondary_model") or "a second model"
    tip = (f"{sec} re-read this paper"
           + (f"; the two readings agree on {rate} of the compared fields" if rate is not None else "")
           + ". Primary extraction retained.")
    return (f' <span class="pk-badge {_XC_BADGE.get(effect, "pk-badge--neutral")}" '
            f'title="{_txt(tip)}">{_XC_LABEL[effect]}</span>')


def _xc_entry(cache: dict, key: str) -> dict:
    """The cross-check for this record: by its own key, else by the paper stem (the popPK
    cache is keyed by stem while a record key may carry a scenario, 'Smith_2020::elderly')."""
    if not cache:
        return {}
    hit = cache.get(key) or cache.get(str(key).split("::")[0]) or {}
    return (hit or {}).get("cross_check") or {}


def _render_cross_check(cc: dict, *, what: str = "record") -> list[str]:
    """Every second reading of this record: who read it, whether it agreed, and on which
    fields it did not. Absent (no check ran) renders nothing — 'unchecked' is the state of
    most of the KB and a badge saying so on every page is noise."""
    if not cc:
        return []
    readers = _xc_readers(cc)
    if not readers:
        return []
    combined = _xc_combined(cc)
    verdict = combined.get("verdict", "unchecked")
    n, total = combined.get("n_agree", 0), combined.get("n_readers", len(readers))
    head = ("**Cross-check (independent readings):** "
            + f'<span class="pk-badge {_XC_VERDICT_BADGE.get(verdict, "pk-badge--neutral")}">'
            + f'{_XC_VERDICT_LABEL.get(verdict, verdict)}</span>'
            + (f"  ·  {n} of {total} readers agree" if total > 1 else ""))
    first = (cc.get("models") or {}).get("primary")
    L = [head + ("  \n" + f"Primary extraction: `{_txt(first)}`; retained regardless of cross-check verdict." if first else ""), ""]
    L.append("| second reader | verdict | agreement | disagreements |")
    L.append("|---|---|---|---|")
    from pharmacolib.pk.scholarv2 import reader_is_empty
    for model, entry in readers:
        e = entry or {}
        if reader_is_empty(e):
            L.append(f"| `{_txt(model)}` | no answer | – | – (extracted nothing for this {what}) |")
            continue
        fields = [f for f in (e.get("fields") or []) if str(f.get("agreement")) != "exact"]
        rate = e.get("agreement_rate")
        n_cmp, n_agr = e.get("n_compared"), e.get("n_agree")
        L.append("| " + " | ".join([
            f"`{_txt(model)}`",
            _XC_WORD.get(str(e.get("status_effect")), _cell(e.get("status_effect"))),
            (_cell(rate) + (f" ({n_agr}/{n_cmp} fields)" if n_cmp and n_agr is not None else "")),
            str(len(fields)) if fields else "none",
        ]) + " |")
    L.append("")
    rows = [(m, f) for m, e in readers if not reader_is_empty(e)
            for f in ((e or {}).get("fields") or []) if str(f.get("agreement")) != "exact"]
    if rows:
        L.append(f"<details><summary>{len(rows)} field {'discrepancy' if len(rows) == 1 else 'discrepancies'}</summary>")
        L.append("")
        L.append("| second reader | field | first reading | second reading | agreement |")
        L.append("|---|---|---|---|---|")
        for model, f in sorted(rows, key=lambda r: (str(r[0]), str(r[1].get("path")))):
            L.append("| " + " | ".join([
                f"`{_txt(model)}`", f"`{_txt(f.get('path'))}`", _cell(f.get("primary")),
                _cell(f.get("secondary")), _cell(f.get("agreement")),
            ]) + " |")
        L += ["", "</details>", ""]
    elif verdict == "unchecked":
        L += [f"_No second reader extracted anything for this {what}; it is not cross-checked._", ""]
    else:
        L += [f"_All readers agree on the compared fields of this {what}._", ""]
    L += _legend("Cross-check definitions", _XC_LEGEND)
    L.append("")
    return L


def _truth_check(a: Artifacts, r: dict) -> dict:
    """The ground-truth comparison of this RECORD: keyed by the record ('Mak_2023::focei_
    estimates'), or by the bare paper stem for the paper's only, 'reference' record. A split
    record must not borrow the paper-level comparison — metformin Nikolaidis_2026 (unconfirmed)
    and Nikolaidis_2026::base (confirmed) are two different comparisons."""
    ct = getattr(a, "crosstruth", None) or {}
    e = ct.get(r.get("key"))
    if e is None and r.get("scenario") == "reference":
        e = ct.get(r.get("stem"))
    return (e or {}).get("cross_check") or {}


def _render_ground_truth(a: Artifacts, r: dict) -> list[str]:
    """Ground-truth comparison (compare_truth → _crosstruth.yaml) for this record, if present."""
    cc = _truth_check(a, r)
    if not cc:
        return []
    rel = cc.get("reliability") or "unchecked"
    badge = f'<span class="pk-badge {_GT_BADGE.get(rel, "pk-badge--neutral")}">{_txt(rel)}</span>'
    rate = cc.get("agreement_rate")
    if str(cc.get("expected", "")).lower() == "none":
        # Negative ground truth — the paper should yield NO popPK params for this drug.
        fpn = cc.get("false_positives", 0)
        head = ("**Ground-truth comparison:** " + badge
                + f"  (expected: no popPK params — {fpn} false positive"
                + ("s" if fpn != 1 else "") + ")")
        head += f"\n\n> {_txt(cc.get('note'))}" if cc.get("note") else ""
        L = [head, ""]
        if not (cc.get("fields")):
            return L + ["_no params extracted — correct (true negative)._", ""]
    else:
        L = ["**Ground-truth comparison:** " + badge
             + f"  ({_cell(cc.get('matched'))}/{_cell(cc.get('truth_param_count'))} matched"
             + (f", agreement {rate}" if rate is not None else "")
             + f", tol {_cell(cc.get('tolerance'))})", ""]
    L += ["| o_id | agreement | extracted | truth | fold |",
          "|---|---|---|---|---|"]
    for f in sorted(cc.get("fields") or [], key=lambda x: str(x.get("parameter_id"))):
        parameter_id = _cell(f.get("parameter_id"))
        parameter_name = _parameter_name(f.get("parameter_id"))
        L.append("| " + " | ".join([
            f"`{parameter_id}`" + (f" · {_cell(parameter_name)}" if parameter_name else ""),
            _cell(f.get("agreement")),
            _cell(f"{f.get('extracted')} {f.get('extracted_unit') or ''}".strip()),
            _cell(f"{f.get('truth')} {f.get('truth_unit') or ''}".strip()),
            _cell(f.get("fold_error")),
        ]) + " |")
    L.append("")
    return L


def _render_validation(a: Artifacts, r: dict) -> str:
    L = ["## Validation", ""]
    L += _render_cross_check(_xc_entry(a.xcheck, r.get("key") or r["stem"]))
    L += _render_ground_truth(a, r)
    val = r["validate"]
    checks = val.get("checks") or []
    shown = [c for c in checks if c.get("status") in ("pass", "fail")]
    if shown:
        L.append("**Scholar closed-form checks:**")
        L.append("")
        L += _md_table(["check", "status", "expected", "obtained", "ratio", "tol", "source"],
                       [[_cell(c.get("id")), _cell(c.get("status")), _num(c.get("expected")),
                         _num(c.get("obtained")), _num(c.get("ratio")), _num(c.get("tolerance")),
                         _cell(c.get("source"))]
                        for c in sorted(shown, key=lambda x: str(x.get("id")))])
    rchecks = (r["review"].get("checks") or [])
    rshown = [c for c in rchecks if c.get("status") in ("pass", "fail", "skipped")]
    if rshown:
        L.append("**Reviewer per-scenario checks:**")
        L.append("")
        L += _md_table(["check", "scenario", "status", "expected", "obtained", "ratio", "note"],
                       [[_cell(c.get("id")), _cell(c.get("scenario")), _cell(c.get("status")),
                         _num(c.get("expected")), _num(c.get("obtained")), _num(c.get("ratio")),
                         _cell(c.get("note"))]
                        for c in sorted(rshown, key=lambda x: (str(x.get("scenario")),
                                                               str(x.get("id"))))])
    if len(L) == 2:
        L.append("_No comparable checks._\n")
    else:
        L += _legend("Validation definitions", _VALIDATION_LEGEND,
                     notes=_PLACEHOLDERS)
    return "\n".join(L)


# ══════════════════════════════════════════════════════════════════════════════
#  MARKER-REGION FILES (_sidebar.md, README.md)
# ══════════════════════════════════════════════════════════════════════════════

# The sidebar and index renderers are shared with the other entry point — see
# docs/nav.py, which owns the single definition of both.
from pharmacolib.docs.nav import (INDEX_STORE, _MARK_END, _MARK_START,
                                          _read_marker_entries,
                                          read_index_store, render_index_store, strip_marker,
                                          _render_sidebar_body, _splice_marker)


def _replication_class(review: dict | None) -> str:
    """How the reviewer's replication checks (T1, kind 'replication': the simulated model
    against the paper's reported values) came out for one popPK record:
    pass — at least one compared value within tolerance and none outside it;
    fail — at least one outside; no_reference — checks ran but the paper gave nothing to
    compare (all skipped or reported, not gated); no_check — no replication check at all (no
    review, no model or simulation, or no reference value to set one up). The reviewer's
    curated_candidate needs no failed check, not a passed one: most carry no_check."""
    st = {str(c.get("status")) for c in (review or {}).get("checks") or []
          if c.get("kind") == "replication"}
    if not st:
        return "no_check"
    if "fail" in st:
        return "fail"
    return "pass" if "pass" in st else "no_reference"


def _replication_counts(recs: list[dict]) -> dict:
    """{class: n} over a drug's popPK records. A review older than its inputs judged another
    model, so its replication is counted as 'stale', not as a result."""
    out: dict = {}
    for r in recs:
        k = "stale" if (r.get("has_review") and r.get("stale")) else _replication_class(r.get("review"))
        out[k] = out.get(k, 0) + 1
    return out


def _model_file_counts(a: Artifacts) -> dict:
    """Modelica models the engineer generated for the drug: popPK in models/modelica/, PD in
    models/modelica/pd/, and quarantined ones (built, not shipped: a core parameter fell to
    its library default) in models/modelica/_needs_review/."""
    m = Path(getattr(a, "dir", ".")) / "models" / "modelica"
    out = {}
    for key, sub in (("pk", m), ("pd", m / "pd"), ("pgx", m / "pgx"),
                     ("quarantined", m / "_needs_review")):
        try:
            out[key] = sum(1 for f in sub.glob("*.mo") if f.is_file())
        except OSError:
            out[key] = 0
    return out


def _verdict_counts(statuses) -> dict:
    """{internal status: n} — the pipeline's own words (curated_candidate,
    accepted_with_caveats, model_quarantined …); readers map them to status_vocab terms."""
    out: dict = {}
    for s in statuses:
        s = str(s or "")
        out[s] = out.get(s, 0) + 1
    return out


def _n_params(rec) -> int:
    """Parameter values of one interpreted record (the research dataset's `parameter` rows)."""
    return sum(1 for p in (rec or {}).get("parameters") or [] if isinstance(p, dict))


def _record_numbers(a: Artifacts, recs: list[dict], slug: str = "") -> tuple[dict, dict, list, dict]:
    """(tally, counts, papers, parameters) of one drug: [extracted, rejected, other] and the
    extracted count per domain, the keys of the papers carrying a counted record, and the
    parameter values {"counted": n, "all": n} (of the counted records / of every record). The
    statuses are the
    effective ones of the tables (reviewer when fresh, else validate); `counted` is
    release_numbers.bucket == 'counted' (= the 'extracted' bucket of _effective_counts)."""
    from pharmacolib import release_numbers as _rn
    # a hand-authored curated exemplar is a record and is counted (status Curated); a phenotype
    # supplement is not in `recs` at all: it is shown on the record of its model
    pd_recs, pgx_recs = _pd_records(a), _pgx_records(a)
    tally = {
        "pk": list(_effective_counts(recs)),
        "pd": list(_effective_counts(pd_recs, status_key="status")),
        "pgx": list(_effective_counts(pgx_recs, status_key="status")),
    }
    counts = {d: t[0] for d, t in tally.items()}
    drug = getattr(getattr(a, "dir", None), "name", None) or slug
    keys = set()
    params = {"counted": 0, "all": 0}
    for rows, status_key, src in ((recs, "effective_status", "interpret"), (pd_recs, "status", "rec"),
                                  (pgx_recs, "status", "rec")):
        for r in rows:
            n = (sum(_n_params(m) for _, m in r.get("members") or []) if r.get("members")
                 else _n_params(r.get(src)))
            params["all"] += n
            if _rn.bucket(r.get(status_key)) == "counted":
                params["counted"] += n
                stem = str(r.get("stem") or "").split("::", 1)[0]
                keys.add(_rn.paper_key((r.get("citation") or {}).get("doi"), drug, stem))
    return tally, counts, sorted(keys), params


def record_statuses(a: Artifacts, recs: list[dict]) -> dict:
    """The website's final status of every record it counts or shows, for the research tables:
    {"pk": {(stem, scenario): status}, "pd": {key: status}, "pgx": {member key: (page key, status)}}.
    A record the website does not list on its own (a phenotype supplement) is absent."""
    return {
        "pk": {(str(r["stem"]), str(r.get("scenario") or "reference")): r["effective_status"]
               for r in recs},
        "pd": {r["key"]: r["status"] for r in _pd_records(a)},
        "pgx": {k: (r["key"], r["status"]) for r in _pgx_records(a) for k, _ in r["members"]},
    }


def engineer_refusal(slug: str, model_id: str | None) -> str:
    """Why the engineer refused to ship *model_id* ('' when it did not).

    A refused model sits in models/modelica/_needs_review/ with its deviation report. The
    reason is the report's `not_a_result` entry (engineer_agent writes it: defaulted core or
    peripheral parameters, a negative rate); a model quarantined before that entry existed
    is described from its defaulted core parameters."""
    if not model_id:
        return ""
    from pharmacolib import paths as _p
    try:
        d = _p.find_drug_dir(_slug(slug))
    except Exception:                                                  # noqa: BLE001
        return ""
    if d is None:
        return ""
    mdir = d / "models" / "modelica"
    dev = mdir / "_needs_review" / f"{model_id}.deviation.json"
    if (mdir / f"{model_id}.mo").is_file() or not dev.is_file():
        return ""
    try:
        devs = json.loads(dev.read_text(encoding="utf-8")).get("deviations") or []
    except (OSError, ValueError):
        devs = []
    for x in devs:
        if x.get("kind") == "not_a_result" and x.get("detail"):
            return str(x["detail"])
    core = [n for x in devs if x.get("kind") == "defaulted_parameters"
            for n, pv in (x.get("provenance") or {}).items()
            if isinstance(pv, dict) and pv.get("class") == "missing_core"]
    return ("core parameter(s) left to base-class default: " + ", ".join(core)) if core \
        else "held back by the engineer"


def model_stats_entry(a: Artifacts, recs: list[dict], slug: str = "") -> dict:
    """The index entry's model fields: verdicts per domain, generated model files and the
    replication outcome of each popPK record (ledger.model_stats sums them for the tiles). Also
    the counts of the entry (counts, tally, papers), so `build_set --index-only` brings them up
    to date with the counting rules."""
    tally, counts, papers, params = _record_numbers(a, recs, slug)
    from pharmacolib.docs import agent_funnel
    name = re.sub(r"^(drug|toxin)_", "", getattr(getattr(a, "dir", None), "name", "") or "") or slug
    try:
        agents = agent_funnel.drug_funnel(a, recs, _pd_records(a), _pgx_records(a), name)
    except Exception as e:                       # noqa: BLE001 — counts never stop a page
        print(f"[docs] agent funnel {name}: {type(e).__name__}: {e}")
        agents = {}
    return {
        "counts": counts, "tally": tally, "papers": papers, "parameters": params,
        # what the scholar, engineer and reviewer did with these records, and the rules
        # behind each failure (docs.agent_funnel; summed by ledger.model_stats)
        "agents": agents,
        "verdicts": {
            "pk": _verdict_counts(r["effective_status"] for r in recs),
            "pd": _verdict_counts(r["status"] for r in _pd_records(a)),
            "pgx": _verdict_counts(r["status"] for r in _pgx_records(a)),
        },
        "models": _model_file_counts(a),
        "replication": _replication_counts(recs),
    }


def _drug_marker_entry(a: Artifacts, slug: str, recs: list[dict]) -> dict:
    name = a.manifest.get("generic_name") or slug
    st = _status_counts(recs)
    last = None
    for r in recs:
        for t in (r["reviewed_at"], r["upstream_at"]):
            if t and (last is None or t > last):
                last = t
    # Per-domain counts share the effective status shown in the tables: fresh reviewer verdict
    # over validate, else validate. One count per record the page shows: a PD record per response,
    # a PGx record per paper and gene (release_numbers.py: the same unit as the research dataset).
    tally, counts, papers, params = _record_numbers(a, recs, slug)
    # The best status any record of the drug reached, in the public vocabulary, and how many
    # records run in the browser — the ATC class pages lead with these (ledger.atc_group_page).
    terms = [_vocab.term(x) for x in ([r["effective_status"] for r in recs]
                                      + [r["status"] for r in _pd_records(a)]
                                      + [r["status"] for r in _pgx_records(a)])]
    ranked = [t for t in _vocab.ORDER if t in terms]
    return {
        "slug": slug, "name": name, "atc_codes": a.manifest.get("atc_codes") or [],
        "best_status": ranked[0] if ranked else None,
        "simulatable": len(getattr(a, "recnav_items", None) or []),
        # The page directory, so the sidebar can link a toxin without assuming drug_<slug>.
        # Written for every entry, but only ever differs for a toxin — an existing marker
        # entry without the field falls back to drug_<slug> in nav._drug_line, so nothing
        # already in docs/README.md changes.
        "dir": _page_dir(slug),
        "counts": counts,
        # the papers with at least one counted record (release_numbers.paper_key): the front
        # page and the About page count distinct papers over these (docs.build_set.live_numbers)
        "papers": papers, "parameters": params,
        # extracted/rejected/other per domain: the ledger's e/r/o columns read these, so the
        # ledger and the sidebar count the same records (ledger.apply_tally).
        "tally": tally,
        "records": len(recs),
        **model_stats_entry(a, recs, slug),
        "curated": st["curated"], "extracted": st["extracted"],
        "needs_review": st["needs_review"], "rejected": st["rejected"], "stale": st["stale"],
        "last_change": (last.isoformat() if last else None),
        # per record: what the curator queue (review.md) sorts on — the public status, the
        # pipeline's own (model_quarantined and route_to_review both read "Needs review"),
        # whether the verdict is older than its inputs, and the second readers' verdict
        "details": [{"model_id": r["model_id"], "label": f"{r['stem']} · {r['scenario']}",
                     "status": _vocab.term(r["effective_status"]),
                     "internal": str(r["effective_status"] or ""),
                     "stale": bool(r["stale"]),
                     # the engineer built this record's model and refused to ship it
                     "refused": engineer_refusal(slug, r["model_id"]),
                     "xc": _xc_combined(_xc_entry(getattr(a, "xcheck", None),
                                                  r.get("key") or r["stem"]))
                     .get("verdict", "unchecked")}
                    for r in recs],
    }


# ══════════════════════════════════════════════════════════════════════════════
#  WRITE (hash-compare)
# ══════════════════════════════════════════════════════════════════════════════

def _atomic_write_text(path: Path, content: str) -> None:
    """Write through a temporary file in the same directory, then rename it over *path*. A
    reader, or a second build, sees the old file or the new one, never a half-written one:
    write_text truncates first, and on 2026-11-07 four engineer slots refreshing docs at once
    left _sidebar.md as one sidebar followed by the tail of a longer one."""
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_name(f".{path.name}.{os.getpid()}.tmp")
    try:
        tmp.write_text(content, encoding="utf-8")
        os.replace(tmp, path)
    finally:
        tmp.unlink(missing_ok=True)


def _write(path: Path, content: str, *, force: bool, written: list, skipped: list):
    if not force and path.is_file() and path.read_text(encoding="utf-8") == content:
        skipped.append(str(path))
        return
    _atomic_write_text(path, content)
    written.append(str(path))


@contextlib.contextmanager
def _shared_files_lock(docs_dir: Path):
    """Hold an exclusive lock while .index.json and _sidebar.md are read, merged and written.
    Parallel builds (engineer slots each refresh their drug's pages) otherwise read the same
    store and the last writer drops the others' entries. The lock file lives in the temp
    directory, keyed by the site path, so the site repository gets no stray file."""
    import fcntl
    import hashlib
    import tempfile
    key = hashlib.sha1(str(Path(docs_dir).resolve()).encode()).hexdigest()[:12]
    with open(Path(tempfile.gettempdir()) / f"pk-docs-{key}.lock", "w") as fh:
        fcntl.flock(fh, fcntl.LOCK_EX)
        try:
            yield
        finally:
            fcntl.flock(fh, fcntl.LOCK_UN)


def prune_orphan_bundle_dirs(slug: str, docs_dir: Path) -> list[str]:
    """Remove zip-only model bundle directories no current generated page links to.

    Page orphan cleanup and model archive cleanup are separate: deleting an obsolete .md page
    must also retire its now-unreachable bundle directory, while directories containing any
    non-zip content remain untouched.
    """
    card = Path(docs_dir) / "drugs" / _page_dir(_slug(slug))
    if not card.is_dir():
        return []
    pages = list(card.glob("*.md"))
    keep = {page.stem for page in pages}
    page_text = []
    for page in pages:
        try:
            page_text.append(page.read_text(encoding="utf-8"))
        except OSError:
            continue
    for directory in (p for p in card.iterdir() if p.is_dir()):
        if any(f"/{directory.name}/" in text for text in page_text):
            keep.add(directory.name)
    from pharmacolib.pk.bundle import prune_bundles
    return [p.name for p in prune_bundles(slug, sorted(keep), docs_dir=Path(docs_dir))]


def retire_drug_docs(slugs, *, docs_dir: Path | None = None, force: bool = False,
                     written: list | None = None, skipped: list | None = None) -> list[str]:
    """Remove the card and the index entry of every drug in *slugs* that has no results any more.

    A set build skips a drug without results, so a drug whose records all vanished (a re-read of
    its papers extracted none, a reviewer rejection emptied it) kept its old record pages and its
    old entry in .index.json: the sidebar counts, the ledger and the live headline numbers still
    showed records the knowledge base no longer holds. Generated pages go, then model bundle
    directories no page links to, then the card directory once it is empty (anything else in it
    stays); the entry leaves the store and the sidebar is rendered from what remains. Returns the
    page directories that had a card or an entry."""
    from pharmacolib import paths as _p
    docs_dir = Path(docs_dir) if docs_dir else _p.docs_dir()
    written = [] if written is None else written
    skipped = [] if skipped is None else skipped
    gone: list[str] = []
    entries_gone: set[str] = set()
    with _shared_files_lock(docs_dir):
        store = read_index_store(docs_dir)
        for slug in slugs:
            name = _page_dir(_slug(slug))
            card = docs_dir / "drugs" / name
            had = card.is_dir() or name in store
            if card.is_dir():
                for md in card.glob("*.md"):
                    md.unlink()
                prune_orphan_bundle_dirs(slug, docs_dir)
                if not any(card.iterdir()):
                    card.rmdir()
            if name in store:
                entries_gone.add(name)
            if had:
                gone.append(name)
        if entries_gone:
            for name in entries_gone:
                store.pop(name, None)
            sb = docs_dir / "_sidebar.md"
            _write(sb, _splice_marker(sb, _render_sidebar_body(store, docs_dir=docs_dir)),
                   force=force, written=written, skipped=skipped)
            _write(docs_dir / INDEX_STORE, render_index_store(store),
                   force=force, written=written, skipped=skipped)
    return gone


def clear_generated_drug_docs(*, docs_dir: Path | None = None, force: bool = False) -> dict:
    """Remove generated drug cards and reset generated root navigation/index entries.

    Content outside the AUTOGEN marker regions remains untouched. Call this before a source
    build to produce a site containing only the cards and navigation for that source.
    """
    from pharmacolib import paths as _p
    docs_dir = Path(docs_dir) if docs_dir else _p.docs_dir()
    written: list[str] = []
    skipped: list[str] = []
    removed = 0
    # Generated pages go; SUBDIRECTORIES stay. Every .md in a drug card is written by this
    # builder, but the per-record model bundles beside them are engineer output that nothing
    # here can rebuild — an rmtree of the card would take hours of generated archives with it,
    # silently, on a --clean that only meant to reset the pages. The card directory itself is
    # removed only once it holds nothing else.
    drug_root = docs_dir / "drugs"
    if drug_root.is_dir():
        for path in [*drug_root.glob("drug_*"), *drug_root.glob("toxin_*")]:
            if not path.is_dir():
                continue
            for md in path.glob("*.md"):
                md.unlink()
            if not any(path.iterdir()):
                path.rmdir()
            removed += 1

    # The sidebar is regenerated from its own marker region; the README's region is gone
    # (stripped on build) and the entry store is the thing that must be emptied with it.
    sb = docs_dir / "_sidebar.md"
    _write(sb, _splice_marker(sb, ""), force=force, written=written, skipped=skipped)
    _write(docs_dir / INDEX_STORE, render_index_store({}),
           force=force, written=written, skipped=skipped)
    return {"removed": removed, "written": written, "skipped": skipped}


# ══════════════════════════════════════════════════════════════════════════════
#  ENTRY POINT
# ══════════════════════════════════════════════════════════════════════════════

def purge_misrouted_toxin_pages(*, docs_dir: Path | None = None,
                                kb_dir: Path | None = None, dry_run: bool = False) -> list[str]:
    """Remove docs/drugs/toxin_<slug>/ cards whose slug is not in the toxin store, and their
    .index.json entries. Before Artifacts stopped falling back to the drug store, a toxin-mode
    build of a drug wrote one (toxin_metformin, toxin_clopidogrel, …): a drug page under a
    toxin name. Returns the removed directory names."""
    import shutil
    from pharmacolib import paths as _p
    docs_dir = Path(docs_dir) if docs_dir else _p.docs_dir()
    kb_dir = Path(kb_dir) if kb_dir is not None else _p.kb_root()
    root = docs_dir / "drugs"
    gone = sorted(d.name for d in root.glob("toxin_*")
                  if d.is_dir() and not (kb_dir / "toxins" / d.name).is_dir()) if root.is_dir() else []
    if dry_run or not gone:
        return gone
    for name in gone:
        shutil.rmtree(root / name)
    entries = read_index_store(docs_dir)
    if any(k in entries for k in gone):
        for k in gone:
            entries.pop(k, None)
        _atomic_write_text(docs_dir / INDEX_STORE, render_index_store(entries))
        sb = docs_dir / "_sidebar.md"
        _atomic_write_text(sb, _splice_marker(sb, _render_sidebar_body(entries, docs_dir=docs_dir)))
    return gone


def build_docs(drug: str, *, docs_dir: Path | None = None,
               kb_dir: Path | None = None, force: bool = False,
               update_shared: bool = True) -> dict:
    """Render one drug's pages. With *update_shared* False the site-wide files (.index.json,
    _sidebar.md) are left alone and the drug's index entry is only returned (`entry`), for
    a caller that renders many drugs — in parallel — and merges every entry once at the end
    (merge_entries). Each drug's own files live under drugs/<dir>/ alone, so drugs render
    independently."""
    from pharmacolib import paths as _p
    docs_dir = Path(docs_dir) if docs_dir else _p.docs_dir()
    kb_dir = Path(kb_dir) if kb_dir is not None else _p.kb_root()
    slug = _slug(drug)
    a = Artifacts(kb_dir, slug)
    written: list = []
    skipped: list = []
    stats = {"records": 0, "stale": [], "identity_gaps": [], "unmatched_citations": [],
             "orphans": []}

    if not a.exists:
        return {"written": written, "skipped": skipped,
                "stats": {**stats, "error": f"no KB dir for drug_{slug}"}}

    recs = _records(a, a.manifest.get("generic_name") or slug)
    a.recnav_items = _recnav_items(recs, slug, a)    # the side panel, once per drug
    stats["records"] = len(recs)
    stats["stale"] = [r["key"] for r in recs if r["stale"]]
    stats["unmatched_citations"] = [r["stem"] for r in recs if not r["citation"]["matched"]]
    stats["identity_gaps"] = [k for k in ("InChIKey", "UNII", "molar_mass", "logP")]

    drug_dir = docs_dir / "drugs" / _page_dir(slug)

    # drug page
    _write(drug_dir / "README.md", _render_drug_page(a, slug, recs),
           force=force, written=written, skipped=skipped)

    # one detail page per review key
    for r in recs:
        _write(drug_dir / f"{r['model_id']}.md", _render_detail_page(a, slug, r, docs_dir),
               force=force, written=written, skipped=skipped)

    # detail page per PD and per PGx record
    for r in _pd_records(a):
        _write(drug_dir / f"{r['id']}.md", _render_pd_detail_page(a, slug, r, docs_dir),
               force=force, written=written, skipped=skipped)
    for r in _pgx_records(a):
        _write(drug_dir / f"{r['id']}.md", _render_pgx_detail_page(a, slug, r, docs_dir),
               force=force, written=written, skipped=skipped)

    # Delete pages this build no longer generates. Every .md here is written by this function,
    # so anything not just written is a record that has gone away — re-keyed by a population
    # split, dropped from the KB, or newly skipped — and without this it stays on the site
    # forever, reachable and wrong. Only --clean removed pages before, and that clears the whole
    # tree, so an incremental rebuild could never retire one.
    generated = {"README.md"} | {Path(x).name for x in written} | {Path(x).name for x in skipped}
    orphans = sorted(pp for pp in drug_dir.glob("*.md") if pp.name not in generated)
    for pp in orphans:
        pp.unlink()
    stats["orphans"] = [pp.name for pp in orphans]
    stats["orphan_bundles"] = prune_orphan_bundle_dirs(slug, docs_dir)

    # marker-region files: merge this drug's entry, regroup, splice
    entry = _drug_marker_entry(a, slug, recs)
    if update_shared:
        merge_entries(docs_dir, {_page_dir(slug): entry}, force=force,
                      written=written, skipped=skipped)
    return {"written": written, "skipped": skipped, "stats": stats, "entry": entry}


def merge_entries(docs_dir: Path, new: dict, *, force: bool = False,
                  written: list | None = None, skipped: list | None = None) -> None:
    """Merge drug index entries (keyed by page directory) into .index.json and re-render the
    sidebar from it — once per drug for a single-drug build, once per set for build_set.
    Re-rendering the whole store after every drug made a serial set build O(N²) and two
    concurrent builds lose each other's entries; merged once, neither happens."""
    written = [] if written is None else written
    skipped = [] if skipped is None else skipped
    docs_dir = Path(docs_dir)
    with _shared_files_lock(docs_dir):
        _merge_entries_locked(docs_dir, new, force=force, written=written, skipped=skipped)


def _merge_entries_locked(docs_dir: Path, new: dict, *, force: bool, written: list,
                          skipped: list) -> None:
    sb_path = docs_dir / "_sidebar.md"
    # The sidebar is rendered from the SIDECAR store, not from comments inside itself. It
    # used to carry one <!-- docs.py:sidebar {json} --> per drug purely so this line could
    # read them back; that was 0.48 MB shipped to every visitor to hold data .index.json
    # already holds. A tree with no entries would silently drop every other drug, so fall
    # back to the old comments when the sidecar is missing — that is the migration path for
    # a docs/ tree generated before this change.
    sb_entries = read_index_store(docs_dir) or _read_marker_entries(sb_path, "sidebar")
    # Keyed by PAGE DIRECTORY, so a drug and a same-named toxin (toxin_ibuprofen exists
    # alongside drug_ibuprofen) each keep their own entry instead of the toxin pass — which
    # runs second — overwriting the drug's with its (0/0/0).
    sb_entries.update(new)
    _write(sb_path, _splice_marker(sb_path, _render_sidebar_body(sb_entries, docs_dir=docs_dir)),
           force=force, written=written, skipped=skipped)

    # Per-drug entry store. The landing page no longer carries a drug table (the ledger and
    # the sidebar's ATC tree are how drugs are reached), so entries live in a JSON sidecar
    # instead of inside the README. build_set's panel pages read them from here.
    ix_entries = read_index_store(docs_dir)
    ix_entries.update(new)
    _write(docs_dir / INDEX_STORE, render_index_store(ix_entries),
           force=force, written=written, skipped=skipped)
    # Retire the legacy marker region if this docs/ tree still has one (entries were read
    # out of it just above, so nothing is lost).
    ix_path = docs_dir / "README.md"
    if ix_path.is_file() and _MARK_START in ix_path.read_text(encoding="utf-8"):
        _write(ix_path, strip_marker(ix_path), force=force, written=written, skipped=skipped)


def drug_has_results(drug: str, *, kb_dir: Path | None = None) -> bool:
    """True when *drug* has at least one modelled record in popPK, PD or PGx — i.e. a page for
    it would say something. Public wrapper over _drug_has_models for the set builder."""
    slug = _slug(drug)
    from pharmacolib import paths as _p
    root = Path(kb_dir) if kb_dir is not None else _p.kb_root()
    return _drug_has_models(Artifacts(root, slug), slug)


def _drug_has_models(a: "Artifacts", slug: str) -> bool:
    """A drug is renderable when it has at least one modelled/validated record in ANY domain
    (popPK, PD, or PGx) — OR a manual-fetch queue.

    The queue case matters precisely because it has no records: a drug whose relevant papers
    were all paywalled extracts nothing, so a records-only gate hid the drugs with the
    STRONGEST case for a human to go and fetch a PDF. Such a page is minimal by construction
    — identity, then 'Full text wanted' — and that is the point of it.
    """
    if not a.exists:
        return False
    return bool(_records(a, a.manifest.get("generic_name") or slug)
                or a.interpretpd or a.interpretpgx or getattr(a, "adr", None)
                or (a.papers / "_wanted_pdfs.yaml").is_file())


def build_all(*, source: str | None = None, drugs: list[str] | None = None,
              docs_dir: Path | None = None, kb_dir: Path | None = None,
              force: bool = False, clean: bool = False) -> dict:
    """Render a docsify card for EVERY drug in the KB (or a *source* set / explicit *drugs*
    list) that has a usable extracted model. Drugs with nothing usable are skipped. Reuses the
    same build_docs() per drug — so the all-drugs sweep and the per-drug orchestrator render
    are byte-identical."""
    from pharmacolib import paths as _p
    docs_dir = Path(docs_dir) if docs_dir else _p.docs_dir()
    kb_dir = Path(kb_dir) if kb_dir is not None else _p.kb_root()
    cleared = {"removed": 0, "written": [], "skipped": []}
    if clean:
        cleared = clear_generated_drug_docs(docs_dir=docs_dir, force=force)
    if drugs is not None:
        slugs = [_slug(d) for d in drugs]
    elif source:
        from pharmacolib import paths
        slugs = [d.name[len("drug_"):] for d in paths.resolve_source_dirs(source)]
    else:
        slugs = []
        for root in ("drugs", "drugs_non_atc"):
            rp = kb_dir / root
            if rp.is_dir():
                slugs += [p.name[len("drug_"):] for p in sorted(rp.glob("drug_*")) if p.is_dir()]

    usable = built = skipped = errors = written = 0
    for slug in slugs:
        a = Artifacts(kb_dir, slug)
        if not _drug_has_models(a, slug):
            skipped += 1
            continue
        usable += 1
        try:
            res = build_docs(slug, docs_dir=docs_dir, kb_dir=kb_dir, force=force)
            written += len(res["written"]); built += 1
        except Exception as e:
            errors += 1
            print(f"[docs] ERROR {slug}: {type(e).__name__}: {e}")
    print(f"[docs] build_all: {usable} drug(s) with models — {built} rendered "
          f"({written} file(s) written), {skipped} skipped (no usable model), {errors} error(s)")
    return {
        "usable": usable,
        "built": built,
        "removed": cleared["removed"],
        "written": written + len(cleared["written"]),
        "skipped": skipped,
        "errors": errors,
    }


def main():
    ap = argparse.ArgumentParser(description="Render docsify markdown from the KB (one drug, a "
                                             "source set, or every drug with a usable model).")
    ap.add_argument("drug", nargs="?", help="drug generic name (omit with --all/--source)")
    ap.add_argument("--all", action="store_true",
                    help="render every drug in the KB that has an extracted model")
    ap.add_argument("--source",
                    help="render a drug set (all|dbs|dph|ddd|pgx|pgx_only|atc|combinations)")
    ap.add_argument("--docs-dir", type=Path,
                    help="site output directory (default: paths.docs_dir(): "
                         "../pharmacolibrary-docs for the public profile, "
                         "../pharmacolibrary-docs-local for the local one, or "
                         "$PHARMACOLIB_DOCS_DIR)")
    ap.add_argument("--profile", choices=("public", "local"), default=None,
                    help="publish profile (default: $PHARMACOLIB_PROFILE, else public). public "
                         "leaves out what may not be redistributed (DrugBank's full database, "
                         "abstracts without an open licence); local writes everything, for "
                         "the unpublished local site (pharmacolib.publish_profile)")
    ap.add_argument("--kb-dir", type=Path, default=None,
                    help="KB root (default: environment/local project setting)")
    ap.add_argument("--force", action="store_true", help="rewrite regardless of content hash")
    ap.add_argument("--clean", action="store_true",
                    help="remove generated drug cards and reset generated navigation/index")
    ap.add_argument("--purge-misrouted-toxins", action="store_true",
                    help="remove toxin_<slug>/ cards whose slug is not in the toxin store "
                         "(drug pages a toxin-mode build wrote under a toxin name)")
    args = ap.parse_args()
    from pharmacolib import publish_profile as _pp
    _pp.set_profile(args.profile)
    if args.docs_dir:
        _pp.check_docs_dir(args.docs_dir)

    if args.purge_misrouted_toxins:
        gone = purge_misrouted_toxin_pages(docs_dir=args.docs_dir, kb_dir=args.kb_dir)
        print(f"[docs] removed {len(gone)} misrouted toxin card(s): {', '.join(gone) or 'none'}")
        return

    if args.all or args.source:
        build_all(source=(args.source or None), docs_dir=args.docs_dir,
                  kb_dir=args.kb_dir, force=args.force, clean=args.clean)
        return
    if not args.drug:
        ap.error("give a drug name, or --all / --source")

    res = build_docs(args.drug, docs_dir=args.docs_dir, kb_dir=args.kb_dir, force=args.force)
    st = res["stats"]
    print(f"[docs] {args.drug}: wrote {len(res['written'])}, skipped {len(res['skipped'])}, "
          f"records={st.get('records')}, stale={st.get('stale')}")
    if st.get("error"):
        print(f"[docs] ERROR: {st['error']}")
        sys.exit(1)
    for w in res["written"]:
        print(f"  + {w}")


if __name__ == "__main__":
    main()
