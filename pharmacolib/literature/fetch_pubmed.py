#!/usr/bin/env python3
"""
fetch_pubmed_papers.py — Query PubMed for pharmacokinetic/pharmacodynamic
literature for each drug in knowledgebase/drugs/.

Strategy per drug
-----------------
The drug name term ORs the generic name + a few synonyms + brand names + INN/USAN
aliases (e.g. "paracetamol" OR "acetaminophen" OR "Tylenol"). Two primary queries:
1. population_pk (PRIMARY interest) — name AND popPK/compartmental-model vocabulary
   ("population pharmacokinetics", popPK, NONMEM, nonlinear mixed effects,
    one/two/three-compartment, "pharmacokinetic model*", …).
2. pkpd_modeling — name AND PK/PD-modeling vocabulary: the modeling concept in the
   TITLE ("exposure-response", "PK/PD", "pharmacodynamic model*", …) OR explicit
   model parameterization in tiab (Emax, sigmoid Emax, Hill coefficient/equation,
   EC50, effect compartment, indirect-response/turnover model).
3. If (1) returned 0 → type-specific fallback query (vaccine/biologic/small-mol/other).
4. If (2) returned 0 → second type-specific fallback query.

Strategy for combination drugs (have sources/combination_metadata.yaml)
------------------------------------------------------------------------
"X and Y" specific combinations (e.g. artemether and lumefantrine):
  name_term = ("artemether and lumefantrine"[tiab]
                OR ("artemether"[tiab] AND "lumefantrine"[tiab]))

"X, combinations" class entries (e.g. ibuprofen, combinations):
  name_term      = "ibuprofen"[tiab]   ← base drug only
  combo_qualifier= ("combination"[tiab] OR "combined"[tiab]
                     OR "co-administration"[tiab]
                     OR "Reprexain"[tiab] OR "Vicoprofen"[tiab] …)

Pharmacogenomics strategy (--pgx)
----------------------------------
When --pgx is supplied the script also runs a pharmacogenomics query and
appends it as type "pharmacogenomics" in pubmed_results.yaml.

For existing files that already contain a "pharmacogenomics" entry the
update is skipped unless --force is also given.

The query uses two complementary sub-terms AND'd with the drug name:

  1. Broad PGx:   "pharmacogenomics"[tiab] OR "pharmacogenetics"[tiab]
                  OR MeSH equivalents

  2. Gene-variant: polymorphism/variant/genotype/allele AND drug-response term

  3. Gene-specific: symbols from sources/clinpgx_guidelines.yaml when present,
                    otherwise the 12 most common pharmacogenes (CYP2D6, CYP2C9,
                    CYP2C19, CYP3A4/5, SLCO1B1, ABCB1, …).

For combination drugs the PGx name_term uses component names (same as PK/PD)
but the combo_qualifier is omitted so PGx papers about each component
individually are also captured. Genes are pooled across all components.

Results are written to:
  knowledgebase/drugs/drug_{name}/papers/pubmed_results.yaml

Existing files are skipped so interrupted runs resume safely.
Use --force to overwrite. Use --ncbi-key to raise the rate limit
from 1 req/s to 10 req/s (NCBI policy for registered API keys).

Estimated time: ~4 requests/drug × 23 000 drugs × 1 s/request ≈ 26 h
(with --ncbi-key: ≈ 2.5 h)

Usage:
  python fetch_pubmed_papers.py [options]

Options:
  --drug NAME         Process only drug_{NAME}, then exit
  --limit N           Stop after N drugs are processed
  --force             Overwrite existing pubmed_results.yaml files
  --max-results N     Articles fetched per query (default: 30, thresholds.yaml)
  --ncbi-key KEY      NCBI API key (raises rate limit to 10 req/s)
  --start-from NAME   Skip all drug dirs that sort before drug_{NAME}
  --source SOURCE     Drug set: all (default), pgx, atc, combinations
  --pgx               Also query for pharmacogenomics (appends to existing files)
"""

import argparse
import os
import re
import time
from datetime import datetime, timezone
from pathlib import Path
from xml.etree import ElementTree as ET

import requests
import yaml


from pharmacolib import paths, publication_safety, tls
from pharmacolib.config_loader import THRESHOLDS, prompt

# Hits listed per query on a first fetch (thresholds.yaml pubmed_max_results). Further pages
# are fetched only where the drug's popPK set stays short of relevant papers
# (literature.paging).
DEFAULT_MAX_RESULTS = int(THRESHOLDS.get("pubmed_max_results", 30))
REPO_ROOT        = paths.REPO_ROOT
KB               = paths.KB
KB_DRUGS         = paths.DRUGS_ATC
KB_ATC_VIEW      = paths.DRUGS_VIEW_ATC
KB_PGX_VIEW      = paths.DRUGS_VIEW_PGX
KB_COMBOS_VIEW   = paths.DRUGS_VIEW_COMBINATIONS

ESEARCH_URL = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi"
EFETCH_URL  = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi"

# Minimum seconds between any two NCBI requests.
# 1.0 without API key (NCBI allows 3/s; we stay conservative).
# 0.11 with API key   (NCBI allows 10/s).
_DEFAULT_INTERVAL = 1.0
# NCBI's 10/s is per KEY, shared by every process using it: a dozen dg groups pacing at 0.11 s
# each would ask for ~100/s. PK_NCBI_KEY_INTERVAL slows each process down (e.g. 0.5 with ~15
# groups in parallel); eutils 429s are retried once (_RETRY_STATUS). Default 0.34 (3/s per
# process): the dg lanes run up to ~15 groups at once on one key.
_KEY_INTERVAL     = float(os.environ.get("PK_NCBI_KEY_INTERVAL", "0.34") or 0.34)


def _ncbi_key_default() -> str:
    """NCBI_API_KEY, else the private key file (NCBI_API_KEY_FILE, default
    ~/.config/pharmacolibrary/ncbi_api_key, mode 600, outside the repository) — so group runs
    started by a queue use the key without it passing through a script or a log."""
    k = os.environ.get("NCBI_API_KEY", "").strip()
    if k:
        return k
    f = Path(os.environ.get("NCBI_API_KEY_FILE") or
             Path.home() / ".config" / "pharmacolibrary" / "ncbi_api_key")
    try:
        return f.read_text(encoding="utf-8").strip()
    except OSError:
        return ""


_last_request: float = 0.0
_ncbi_key: str       = _ncbi_key_default()      # --ncbi-key overrides
_interval: float     = _KEY_INTERVAL if _ncbi_key else _DEFAULT_INTERVAL


def configure_ncbi(ncbi_key: str | None) -> None:
    """Set the NCBI eUtils API key (and the faster 10/s pacing it allows) for callers that
    use efetch/esearch directly without going through fetch_pubmed() — e.g. a one-off script."""
    global _ncbi_key, _interval
    if ncbi_key:
        _ncbi_key = ncbi_key
        _interval = _KEY_INTERVAL


# ── HTTP layer ────────────────────────────────────────────────────────────────

# eutils answers 500/502/503, an occasional 400 on a well-formed efetch, or a 429 when the
# shared rate budget is busy — three such answers in two days of dg logs, each one silently
# dropping that query's paper set for the drug. One retry after a short pause is enough for
# all of them; a 414 (query too long) or a real 404 is not retried.
_RETRY_STATUS = {400, 429, 500, 502, 503, 504}
_RETRY_PAUSE = 3.0


def _get(url: str, params: dict) -> requests.Response:
    global _last_request
    if _ncbi_key:
        params = {**params, "api_key": _ncbi_key}
    resp = None
    for attempt in range(2):
        wait = _interval - (time.monotonic() - _last_request)
        if wait > 0:
            time.sleep(wait)
        try:
            resp = requests.get(url, params=params, timeout=30, verify=tls.verify())
        except requests.RequestException as exc:
            _last_request = time.monotonic()
            if attempt == 0:
                time.sleep(_RETRY_PAUSE)
                continue
            raise publication_safety.scrub_exception(exc) from None
        _last_request = time.monotonic()
        if resp.status_code in _RETRY_STATUS and attempt == 0:
            time.sleep(_RETRY_PAUSE)
            continue
        break
    try:
        resp.raise_for_status()
    except requests.RequestException as exc:
        raise publication_safety.scrub_exception(exc) from None
    return resp


# ── PubMed search + fetch ─────────────────────────────────────────────────────

def esearch(query: str, max_results: int, *, mindate: str | None = None,
           maxdate: str | None = None, retstart: int = 0) -> tuple[list[str], int]:
    """Return (pmid_list, total_count). sort=relevance always (NCBI's default is most-
    recent-first, which buries a drug's classical/pre-1990s literature under decades of
    newer, often-irrelevant hits — see query_pubmed()'s date-restricted supplementary pass
    for why that alone isn't always enough). *mindate*/*maxdate* (year strings, e.g. '1970')
    optionally restrict to a publication-date range (datetype=pdat). *retstart* skips that
    many ranked hits: the next page of a query (literature.paging)."""
    params = {
        "db":      "pubmed",
        "term":    query,
        "retmax":  max_results,
        "retmode": "json",
        "sort":    "relevance",
    }
    if retstart:
        params["retstart"] = int(retstart)
    if mindate or maxdate:
        # NCBI eutils silently IGNORES the date filter unless BOTH mindate and maxdate are
        # given — maxdate alone (confirmed empirically) returns the full, unrestricted
        # result set with no error or warning. Default the missing bound wide open.
        params["datetype"] = "pdat"
        params["mindate"] = mindate or "1900"
        params["maxdate"] = maxdate or "3000"
    resp = _get(ESEARCH_URL, params)
    result = resp.json()["esearchresult"]
    return result["idlist"], int(result.get("count", 0))


def efetch(pmids: list[str]) -> list[dict]:
    """Return parsed article dicts for the given PMIDs."""
    if not pmids:
        return []
    resp = _get(EFETCH_URL, {
        "db":      "pubmed",
        "id":      ",".join(pmids),
        "retmode": "xml",
    })
    root = ET.fromstring(resp.content)
    return [_parse_article(a) for a in root.findall(".//PubmedArticle")]


def _parse_article(elem) -> dict:
    art     = elem.find(".//Article")
    if art is None:
        art = elem
    journal = art.find(".//Journal")
    pag     = art.find(".//Pagination")
    ids     = elem.find(".//ArticleIdList")

    def _all_text(el) -> str:
        # ALL descendant text, not just el.text — PubMed wraps subscripts/superscripts/
        # italics in inline tags (<sub>, <sup>, <i>, <b>). el.text stops at the first such
        # child, so e.g. an abstract's "V<sub>c</sub>/F = 40.2 L, ..." would be truncated to
        # "V" and every numeric value after it lost. itertext() keeps children + tails.
        return "".join(el.itertext()) if el is not None else ""

    def txt(node, path, default=""):
        if node is None:
            return default
        el = node.find(path)
        if el is None:
            return default
        return (_all_text(el) or default).strip()

    title = txt(art, "ArticleTitle").rstrip(".")
    year  = (art.findtext(".//PubDate/Year")
             or elem.findtext(".//PubMedPubDate[@PubStatus='pubmed']/Year")
             or elem.findtext(".//PubMedPubDate/Year")
             or "")
    id_list = list(ids) if ids is not None else []
    doi  = next((i.text for i in id_list if i.get("IdType") == "doi"), None)
    pmid = next((i.text for i in id_list if i.get("IdType") == "pubmed"), "")

    authors = []
    for a in art.findall(".//Author"):
        ln  = a.findtext("LastName")
        ini = a.findtext("Initials")
        if ln and ini:
            authors.append(f"{ln} {ini}")
    if len(authors) > 6:
        authors = authors[:6] + ["et al."]

    abstract_parts = []
    for ab in art.findall(".//Abstract/AbstractText"):
        label = ab.get("Label")
        part  = _all_text(ab).strip()          # itertext: keep numbers after <sub>/<sup>/…
        if part:
            abstract_parts.append(f"{label}: {part}" if label else part)
    abstract = " ".join(abstract_parts)

    return dict(
        pmid     = pmid,
        title    = title,
        authors  = "; ".join(authors),
        journal  = txt(journal, "Title"),
        year     = year,
        volume   = txt(journal, ".//Volume"),
        issue    = txt(journal, ".//Issue"),
        pages    = (txt(pag, "StartPage") + "–" + txt(pag, "EndPage")).strip("–"),
        doi      = doi or "",
        url      = f"https://pubmed.ncbi.nlm.nih.gov/{pmid}" if pmid else "",
        abstract = abstract,
    )


# A drug whose real hit count is this many times max_results (or more) is exactly the case
# where relevance-sort competes a small, decades-old classical-PK literature against a much
# larger modern corpus (mechanistic/toxicology/disease-model papers that just mention the
# drug) — NCBI's relevance ranking is not guaranteed stable, so an old, highly on-topic paper
# can still miss the cut even under sort=relevance. See the Hall_1982/bleomycin case: real
# CL/Vd-per-patient PK data from 1982, correctly relevance-ranked in the top ~16-30 of 164
# hits on a manual re-check, yet never actually fetched by the historical run.
_SUPPLEMENT_OLD_RATIO = 3
# ...and at least this many hits in all. The trigger used to be the ratio alone, i.e. 30 hits
# at the old 10-per-query default; with 30 per query that became 90 and dropped the pass for
# most drugs it was written for. Now: the query was cut AND it has >= 30 hits.
_SUPPLEMENT_OLD_MIN_TOTAL = 30
_OLD_ERA_MAXDATE = "1995"     # pre-dates "population pharmacokinetics"/NONMEM as common phrasing
_OLD_ERA_TOP_N = 10


def query_pubmed(query: str, max_results: int, *, supplement_old: bool = True
                 ) -> tuple[list[dict], int]:
    """Run esearch then efetch. Returns (articles, total_in_pubmed).

    When the query matches far more than max_results, only the top slice (by relevance) is
    ever fetched — logs how many hits are left on the table so a large gap is visible
    instead of silent. When the gap is large (>= _SUPPLEMENT_OLD_RATIO x max_results) and
    *supplement_old*, also runs a second, small pass restricted to pre-1995 publications
    (still sort=relevance, just within that date range) and merges any new PMIDs in — this
    is where a drug's classical/pre-population-PK-era literature tends to live, and it's
    exactly what a single large modern-heavy hit set can bury regardless of relevance sort.
    """
    pmids, total = esearch(query, max_results)
    if total > max_results:
        print(f"[fetch_pubmed] query matched {total} article(s) in PubMed — only the top "
              f"{max_results} (by relevance) fetched this pass, {total - max_results} not "
              f"retrieved.")
    articles = efetch(pmids)  # second request; skipped if pmids is empty

    if supplement_old and total > max_results and total >= min(
            _SUPPLEMENT_OLD_MIN_TOTAL, max_results * _SUPPLEMENT_OLD_RATIO):
        seen = {str(a.get("pmid", "")) for a in articles}
        old_pmids, old_total = esearch(query, _OLD_ERA_TOP_N, maxdate=_OLD_ERA_MAXDATE)
        new_old_pmids = [p for p in old_pmids if p not in seen]
        if new_old_pmids:
            old_articles = efetch(new_old_pmids)
            print(f"[fetch_pubmed] pre-{_OLD_ERA_MAXDATE} supplementary pass: "
                  f"{old_total} historical hit(s), added {len(old_articles)} not already "
                  f"in the main {max_results}-result pass.")
            articles = articles + old_articles

    return articles, total


# ── Europe PMC full-text search ───────────────────────────────────────────────
# PubMed only indexes title+abstract, so a paper whose model code is deposited on Zenodo (the
# DOI lives in the full-text data-availability statement) is invisible to a PubMed 'zenodo'
# query — confirmed: `zenodo[tiab] AND primaquine` = 0, while Europe PMC full-text `zenodo AND
# primaquine AND pharmacokinetic` = 11 and surfaced the exact popPK paper (PMID 38719803).
# Europe PMC indexes the WHOLE article, so it finds these code-bearing papers. This runs as an
# ADDITIONAL first-pass query; its hits merge (by PMID/DOI) into the same pubmed_results.yaml
# and flow into every downstream step alongside the PubMed hits.
_EPMC_SEARCH_URL = "https://www.ebi.ac.uk/europepmc/webservices/rest/search"
# Full-text signals that a paper ships a fitted popPK/PD model as reusable code/data.
_EPMC_CODE_TOPIC = ('(zenodo OR NONMEM OR "control stream" OR "control streams" OR '
                    '"model code" OR "code is available" OR nlmixr OR Monolix)')
_EPMC_CODE_TOPIC = prompt("pubmed", "epmc_code_topic", _EPMC_CODE_TOPIC)


def _epmc_name_term(manifest: dict, title_abstract: bool = False) -> str:
    """A plain-text `(name OR synonym …)` term for Europe PMC (no PubMed [tiab] field tags,
    which Europe PMC does not understand). Multi-word names are phrase-quoted.

    title_abstract=True restricts each name to Europe PMC's TITLE/ABSTRACT fields while the
    rest of the query stays full-text. The toxin runs need it: a full-text match on an element
    or solvent name means nothing — 'Cadmium AND NONMEM AND pharmacokinetic*' matched 77
    papers (cadmium-zinc-telluride SPECT cameras, reagent lists), and the 20 that came back
    for toxin_cadmium were all drug popPK papers (rivaroxaban, bictegravir, an LLM-for-NONMEM
    paper) that cost a download and a screen each and then fed the review tier. Restricted,
    the same query matches 1. A drug's popPK paper names the drug in its abstract, so the
    restriction would suit drugs too (primaquine: 76 -> 21, all primaquine papers), but drug
    runs keep the full-text form until that is measured on the dg panels."""
    names = [manifest.get("generic_name", "")]
    names += (manifest.get("synonyms") or [])[:4]
    names += (manifest.get("brands") or [])[:2]
    terms = []
    seen = set()
    for n in names:
        n = re.sub(r"\s+", " ", str(n or "").strip())
        if not n or n.lower() in seen:
            continue
        seen.add(n.lower())
        q = f'"{n}"' if (" " in n or title_abstract) else n
        terms.append(f"TITLE:{q} OR ABSTRACT:{q}" if title_abstract else q)
    return "(" + " OR ".join(terms) + ")" if terms else ""


# Proceedings volumes, congress abstract books and journal supplements come back from
# both indexes looking like articles — a title, a year, a DOI — with no authors and a page
# range of hundreds. A week of dg-* runs downloaded 159 of them (39,906 pages) from Europe
# PMC, filed each as `unknown_<year>` (the stem has no author to use), then threw the PDF
# away at the page cap and screened the leftover title. The test is cheap and runs before
# any download.
_PROCEEDINGS_TITLE = re.compile(
    r"\b(congress|conference|symposium|proceedings|annual meeting|scientific meeting|"
    r"abstracts? (book|of the|presented)|poster (session|abstracts)|supplement)\b", re.I)
_PAGE_SPAN_MAX = 100          # pages; PK_MAX_PDF_PAGES in download.py uses the same number


def _page_span(pages: str) -> int:
    m = re.match(r"\s*(\d+)\s*-\s*(\d+)", pages or "")
    if not m:
        return 0
    a, b = int(m.group(1)), int(m.group(2))
    if b < a and len(m.group(2)) < len(m.group(1)):        # "1234-56" → 1234-1256
        b = int(m.group(1)[:len(m.group(1)) - len(m.group(2))] + m.group(2))
    return max(0, b - a + 1)


def is_proceedings(article: dict) -> str | None:
    """Why this record is a proceedings volume / abstract book rather than a paper, or
    None. Needs the article shape of _parse_article / _epmc_normalise."""
    if (article.get("authors") or "").strip():
        return None                                  # an authored record is a paper
    title = article.get("title") or ""
    pages = article.get("pages") or ""
    pub_types = " ".join(article.get("pub_types") or []).lower()
    if "congress" in pub_types or "conference" in pub_types:
        return f"publication type {pub_types!r}"
    if _PROCEEDINGS_TITLE.search(title):
        return f"unauthored, title {title[:60]!r}"
    span = _page_span(pages)
    if span > _PAGE_SPAN_MAX:
        return f"unauthored, {span}-page range {pages!r}"
    return None


def _epmc_normalise(r: dict) -> dict:
    """Map a Europe PMC 'core' result to the same article shape as _parse_article (so it merges
    seamlessly with PubMed hits and every downstream stem/metadata step treats it identically)."""
    ji = r.get("journalInfo") or {}
    journal = ((ji.get("journal") or {}).get("title") or "").strip()
    authors = re.sub(r",\s*", "; ", (r.get("authorString") or "").rstrip("."))  # match '; '-joined
    pmid = str(r.get("pmid") or "").strip()
    return dict(
        pmid=pmid,
        title=(r.get("title") or "").rstrip("."),
        authors=authors,
        journal=journal,
        year=str(r.get("pubYear") or ""),
        volume=str(ji.get("volume") or ""),
        issue=str(ji.get("issue") or ""),
        pages=(r.get("pageInfo") or ""),
        doi=(r.get("doi") or "").strip(),
        url=(f"https://pubmed.ncbi.nlm.nih.gov/{pmid}" if pmid
             else f"https://europepmc.org/article/{r.get('source','MED')}/{r.get('id','')}"),
        abstract=(r.get("abstractText") or "").strip(),
        pub_types=[str(x) for x in ((r.get("pubTypeList") or {}).get("pubType") or [])],
    )


def europepmc_search(query: str, max_results: int) -> tuple[list[dict], int]:
    """Europe PMC full-text search. Returns (articles, hitCount), articles normalised to the
    PubMed article shape. Only records carrying a PMID or DOI are kept (a paper with neither
    can't be resolved for download). Never raises — a failure returns ([], 0)."""
    try:
        # No `sort` param: Europe PMC's default ordering IS by relevance, and passing
        # sort=relevance is rejected (HTTP 200 but hitCount=None / zero results).
        resp = requests.get(_EPMC_SEARCH_URL, params={
            "query": query, "format": "json", "resultType": "core",
            "pageSize": max(1, min(max_results, 100)),
        }, timeout=30, verify=tls.verify())
        resp.raise_for_status()
        data = resp.json()
    except Exception:
        return [], 0
    total = int(data.get("hitCount") or 0)
    out = []
    dropped = 0
    for r in (data.get("resultList") or {}).get("result", []) or []:
        art = _epmc_normalise(r)
        if not (art["pmid"] or art["doi"]):
            continue
        why = is_proceedings(art)
        if why:
            dropped += 1
            print(f"    [epmc] dropped non-paper: {why}", flush=True)
            continue
        out.append(art)
    if dropped:
        print(f"    [epmc] {dropped} proceedings/supplement record(s) dropped before download",
              flush=True)
    return out, total


# ── Drug-type detection ───────────────────────────────────────────────────────

_VACCINE_WORDS  = {
    "vaccine", "vaccination", "toxoid", "adjuvant",
    "immunisation", "immunization", "antigen",
}
_BIOLOGIC_WORDS = {
    "monoclonal antibody", "recombinant", "fusion protein",
    "immunoglobulin", "biosimilar", "biologic",
    "enzyme replacement", "gene therapy", "cell therapy",
}


def detect_drug_type(manifest: dict, drugbank: dict) -> str:
    name = manifest.get("generic_name", "").lower()
    blob = " ".join(filter(None, [
        drugbank.get("description", ""),
        drugbank.get("indication", ""),
        drugbank.get("mechanism_of_action", ""),
    ])).lower()

    has_pk = any(drugbank.get(f) for f in
                 ["absorption", "half_life", "clearance", "volume_of_distribution"])
    has_cas = bool(drugbank.get("cas_number"))

    if any(w in name for w in _VACCINE_WORDS) or any(w in blob for w in _VACCINE_WORDS):
        return "vaccine"
    if any(w in name for w in _BIOLOGIC_WORDS) or any(w in blob for w in _BIOLOGIC_WORDS):
        return "biologic"
    if has_pk or has_cas:
        return "small_molecule"
    return "other"


# Primary PK/PD topic terms.
#
# Earlier versions restricted the "pharmacokinetics" query to
# '"pharmacokinetics"[tiab] OR "pharmacokinetic"[tiab]' AND-ed with a
# compartment-model special term, and the "pharmacodynamics" query to just
# '"pharmacodynamics"[tiab] OR "pharmacodynamic"[tiab]'. Both were too narrow:
# many PK papers report half-life/clearance/bioavailability/AUC without ever
# using the word "pharmacokinetic(s)", and many PD papers describe mechanism
# of action, dose-response, potency, EC50/IC50, etc. without the word
# "pharmacodynamic(s)". Broadening these topic terms (as plain OR terms,
# not an extra AND-ed restriction) turns many previously zero-hit queries
# into queries with real results.
# Population PK / compartmental-modeling topic — the PRIMARY query. The user's
# interest is population pharmacokinetic / compartmental analyses (a small subset
# of all PK papers). This is a MANDATORY constraint (ANDed with the drug name): a
# returned paper MUST be a population-PK study OR a compartmental analysis — the
# bare "pharmacokinetics" / "pharmacokinetic model" umbrella is deliberately NOT
# accepted, so a generic PK paper that is neither population nor compartmental is
# excluded.
#
# Two required families OR'd together:
#   _POP_TERMS         — population-PK vocabulary + population-PK fitting methods
#                        (NONMEM/Monolix/nlmixr/nonlinear mixed effects, which only
#                        appear in population analyses).
#   _COMPARTMENT_TERMS — explicit compartmental-model / compartmental-analysis terms.
_POP_TERMS = (
    '"population pharmacokinetics"[tiab] OR "population pharmacokinetic"[tiab] OR '
    '"population PK"[tiab] OR "popPK"[tiab] OR "pop-PK"[tiab] OR '
    '"nonlinear mixed effects"[tiab] OR "nonlinear mixed-effects"[tiab] OR '
    '"mixed-effects model*"[tiab] OR "NONMEM"[tiab] OR "Monolix"[tiab] OR "nlmixr"[tiab]'
)
_COMPARTMENT_TERMS = (
    '"compartmental model*"[tiab] OR "compartmental analysis"[tiab] OR '
    '"compartment model*"[tiab] OR "one-compartment"[tiab] OR '
    '"two-compartment"[tiab] OR "three-compartment"[tiab] OR "multi-compartment"[tiab]'
)
_POPPK_TOPIC = f"{_POP_TERMS} OR {_COMPARTMENT_TERMS}"
_POPPK_TOPIC = prompt("pubmed", "poppk_topic", _POPPK_TOPIC)

# Combination-product topic. A fixed-dose combination has no population PK model of its own —
# nobody fits "codeine and acetylsalicylic acid" as a unit — so running _POPPK_TOPIC against a
# combination name mostly returns efficacy trials (dg-N02A-1: 8 combination entries, 336 papers,
# 0 records). What DOES get published for these products is bioequivalence of the fixed-dose
# form, and the PK of one component measured in the presence of the other. This topic targets
# that, and the interaction vocabulary is what pk.interactions later harvests.
_COMBO_PK_TOPIC = (
    # the fixed-dose form itself
    '"bioequivalence"[tiab] OR "bioequivalent"[tiab] OR '
    '"fixed-dose combination"[tiab] OR "fixed dose combination"[tiab] OR '
    '"single-pill combination"[tiab] OR "co-formulated"[tiab] OR "coformulated"[tiab] OR '
    # one component measured alongside the other
    '"drug-drug interaction"[tiab] OR "drug interaction*"[tiab] OR '
    '"pharmacokinetic interaction*"[tiab] OR '
    '"co-administration"[tiab] OR "coadministration"[tiab] OR "co-administered"[tiab] OR '
    # the readouts such a study reports
    '"AUC ratio"[tiab] OR "geometric mean ratio"[tiab] OR "Cmax ratio"[tiab] OR '
    '"relative bioavailability"[tiab]'
)
_COMBO_PK_TOPIC = prompt("pubmed", "combo_pk_topic", _COMBO_PK_TOPIC)

# Pharmacodynamic / exposure-response modeling topic. Targets papers that actually
# build a PK/PD or exposure-response model — the modeling concept is required in
# the TITLE for relevance, OR the abstract carries explicit model-parameterization
# vocabulary (Emax, Hill, EC50, effect compartment, indirect-response/turnover).
_PKPD_MODEL_TOPIC = (
    # modeling concept — title-restricted for precision
    '"exposure-response"[ti] OR "exposure response"[ti] OR '
    '"PK/PD"[ti] OR "PKPD"[ti] OR "PK-PD"[ti] OR '
    '"pharmacokinetic-pharmacodynamic"[ti] OR '
    '"pharmacodynamic model*"[ti] OR "pharmacodynamic modelling"[ti] OR '
    '"pharmacodynamic modeling"[ti] OR "exposure-response model*"[ti] OR '
    # explicit parameterization — abstract or title
    '"Emax"[tiab] OR "sigmoid Emax"[tiab] OR "Emax model*"[tiab] OR '
    '"Hill coefficient"[tiab] OR "Hill equation"[tiab] OR '
    '"EC50"[tiab] OR "effect compartment"[tiab] OR '
    '"indirect response model*"[tiab] OR "turnover model*"[tiab]'
)
_PKPD_MODEL_TOPIC = prompt("pubmed", "pkpd_topic", _PKPD_MODEL_TOPIC)

# Higher-recall PD variant: the same modeling concept in ABSTRACT+title (not title-only). The
# title-restricted pkpd_modeling query misses almost every PD paper (few say 'PK/PD' in the
# title); this catches the exposure-response / PK-PD / Emax papers that describe the model in
# the abstract. The relevance/screen stages then keep only the ones with a fitted PD model.
_PD_EFFECT_TOPIC = (
    '"pharmacodynamic*"[tiab] OR "PK/PD"[tiab] OR "PKPD"[tiab] OR "PK-PD"[tiab] OR '
    '"pharmacokinetic-pharmacodynamic"[tiab] OR "exposure-response"[tiab] OR '
    '"exposure response"[tiab] OR "concentration-effect"[tiab] OR "dose-response"[tiab] OR '
    '"Emax"[tiab] OR "sigmoid Emax"[tiab] OR "EC50"[tiab] OR "IC50"[tiab] OR '
    '"Hill coefficient"[tiab] OR "effect compartment"[tiab] OR "indirect response"[tiab] OR '
    '"turnover model"[tiab] OR "response model"[tiab] OR "PD model*"[tiab]'
)
_PD_EFFECT_TOPIC = prompt("pubmed", "pd_effect_topic", _PD_EFFECT_TOPIC)


# Fallback topic pairs: (result_label, pubmed_term)
_FALLBACKS: dict[str, list[tuple[str, str]]] = {
    "vaccine": [
        ("immunogenicity",
         '"immunogenicity"[tiab]'),
        ("antibody_response",
         '"antibody response"[tiab] OR "immune response"[tiab] OR "seroconversion"[tiab]'),
        ("safety_efficacy",
         '"safety"[tiab] AND ("clinical trial"[pt] OR "randomized"[tiab])'),
    ],
    "biologic": [
        ("immunogenicity",
         '"immunogenicity"[tiab]'),
        ("biological_activity",
         '"biological activity"[tiab] OR "binding affinity"[tiab] OR "in vitro"[tiab]'),
        ("dose_response",
         '"dose response"[tiab] OR "dose-response"[tiab]'),
    ],
    "small_molecule": [
        ("dose_response",
         '"dose response"[tiab] OR "dose-response"[tiab]'),
        ("dosimetry",
         '"dosimetry"[tiab] OR "dosage"[tiab] OR "drug concentration"[tiab]'),
        ("toxicity",
         '"toxicity"[tiab] OR "adverse effects"[tiab] OR "side effects"[tiab]'),
    ],
    "other": [
        ("dose_response",
         '"dose response"[tiab] OR "dose-response"[tiab]'),
        ("biological_activity",
         '"biological activity"[tiab] OR "mechanism of action"[tiab]'),
        ("toxicity",
         '"toxicity"[tiab]'),
    ],
}


# ── Query builder ─────────────────────────────────────────────────────────────

_CHEM_RE = re.compile(r"[\(\)\[\],\d]{3,}|^[A-Z]{5,}$")  # likely formula or acronym

# INN/BAN <-> USAN name pairs that diverge enough that PubMed [tiab] searches
# for one name miss papers that only use the other (e.g. a "paracetamol"
# query misses US literature that exclusively says "acetaminophen"). Manifest
# synonym lists are frequently incomplete for these well-known cases, so they
# are added explicitly here. Mapping is generated as bidirectional below.
_INN_USAN_PAIRS: list[tuple[str, str]] = [
    ("paracetamol", "acetaminophen"),
    ("salbutamol", "albuterol"),
    ("adrenaline", "epinephrine"),
    ("noradrenaline", "norepinephrine"),
    ("lignocaine", "lidocaine"),
    ("glibenclamide", "glyburide"),
    ("rifampicin", "rifampin"),
    ("pethidine", "meperidine"),
    ("dextropropoxyphene", "propoxyphene"),
    ("ciclosporin", "cyclosporine"),
    ("frusemide", "furosemide"),
    ("amfetamine", "amphetamine"),
    ("dexamfetamine", "dextroamphetamine"),
    ("methylphenobarbital", "mephobarbital"),
    ("oestradiol", "estradiol"),
    ("oestrogen", "estrogen"),
    ("amoxycillin", "amoxicillin"),
    ("cefalexin", "cephalexin"),
    ("chlorpheniramine", "chlorphenamine"),
    ("colistimethate", "colistimethate sodium"),
    ("dicycloverine", "dicyclomine"),
    ("mesalazine", "mesalamine"),
    ("meticillin", "methicillin"),
    ("sulfamethoxazole", "sulphamethoxazole"),
    ("thyroxine", "levothyroxine"),
]

_INN_USAN_ALIASES: dict[str, list[str]] = {}
for _a, _b in _INN_USAN_PAIRS:
    _INN_USAN_ALIASES.setdefault(_a, []).append(_b)
    _INN_USAN_ALIASES.setdefault(_b, []).append(_a)


def build_name_term(manifest: dict, max_extra: int = 3, max_brands: int = 2) -> str:
    """
    Return an OR-joined [tiab] term covering the generic name, up to
    max_extra synonyms, up to max_brands brand names, and any known INN/USAN
    alias names — so a paper reporting the drug under a synonym or a brand is
    still found (e.g. "paracetamol" OR "acetaminophen" OR "Tylenol").

    Synonyms/brands that look like chemical formulas, are very long, or (for
    brands) look like combination-product / kit-code descriptions are skipped;
    duplicates are de-duped case-insensitively.
    """
    generic = manifest["generic_name"]
    seen    = {generic.strip().lower()}
    terms   = [f'"{generic}"[tiab]']

    added = 0
    for syn in manifest.get("synonyms", []):
        if added >= max_extra:
            break
        syn = syn.strip()
        if not syn or len(syn) > 60 or _CHEM_RE.search(syn) or syn.lower() in seen:
            continue
        terms.append(f'"{syn}"[tiab]')
        seen.add(syn.lower())
        added += 1

    brands_added = 0
    for brand in manifest.get("brands", []):
        if brands_added >= max_brands:
            break
        brand = brand.strip()
        if (not brand or len(brand) < 3 or len(brand) > 30
                or brand.lower() in seen
                or _CHEM_RE.search(brand) or _BRAND_SKIP_RE.search(brand)):
            continue
        terms.append(f'"{brand}"[tiab]')
        seen.add(brand.lower())
        brands_added += 1

    for alias in _INN_USAN_ALIASES.get(generic.strip().lower(), []):
        if alias.lower() not in seen:
            terms.append(f'"{alias}"[tiab]')
            seen.add(alias.lower())

    # a drug CLASS (data/inputs/drug_classes.yaml): the class's members without an entry of their own
    from pharmacolib import drug_classes
    for member in (drug_classes.member_names(generic) if drug_classes.is_class(generic)
                   else (manifest.get("class_members") or [])):
        if str(member).lower() not in seen:
            terms.append(f'"{member}"[tiab]')
            seen.add(str(member).lower())

    return "(" + " OR ".join(terms) + ")"


# ── Combination-aware query building ─────────────────────────────────────────

def load_combination_meta(drug_dir: Path) -> dict | None:
    """Return parsed combination_metadata.yaml, or None if not a combination drug."""
    meta_path = drug_dir / "sources" / "combination_metadata.yaml"
    if not meta_path.is_file():
        return None
    with open(meta_path, encoding="utf-8") as f:
        return yaml.safe_load(f) or None


_BRAND_SKIP_RE = re.compile(
    r"^\d|"           # starts with a digit (kit codes, lot numbers)
    r"\d{3,}|"        # contains 3+ consecutive digits
    r" and | \+ ",    # "Drug A and Drug B" is a generic description, not a brand
    re.IGNORECASE,
)


def _brand_terms(combo_meta: dict, max_brands: int = 4) -> list[str]:
    """
    Return [tiab] terms for distinctive brand names of the combination product.
    Brands that look like generic drug descriptions or kit codes are excluded.
    Only brands that appear in the ``markets`` list (FDA/EMA registered) are used.
    Brand names that equal a component generic name are also excluded.
    """
    comp_names_low = {
        (c.get("name") or "").lower()
        for c in combo_meta.get("components", [])
    }
    terms = []
    for prod in combo_meta.get("products", []):
        brand   = (prod.get("brand") or "").strip()
        markets = prod.get("markets") or []
        if (markets
                and brand
                and 3 <= len(brand) <= 30
                and brand.lower() not in comp_names_low
                and not _BRAND_SKIP_RE.search(brand)):
            terms.append(f'"{brand}"[tiab]')
        if len(terms) >= max_brands:
            break
    return terms


def build_combination_terms(
    manifest: dict,
    combo_meta: dict,
) -> tuple[str, str]:
    """
    Return (name_term, combo_qualifier) for a combination drug.

    name_term       — the subject part of the PubMed query
    combo_qualifier — extra AND clause that narrows to combination context;
                      empty string when not needed (specific "X and Y" combos)

    "X and Y" type  → name_term covers the full phrase and the AND of component
                      names; no qualifier needed because both names constrain it.
    "X, combinations" type → name_term is the base drug name alone; qualifier
                      adds combination context via standard terms + brand names.
    """
    generic    = manifest["generic_name"]
    components = combo_meta.get("components", [])
    comp_names = [c["name"] for c in components if c.get("name")]

    if len(comp_names) >= 2:
        # Specific "X and Y" combination:
        #   full phrase OR co-occurrence of all component names
        full_phrase = f'"{generic}"[tiab]'
        and_parts   = " AND ".join(f'"{n}"[tiab]' for n in comp_names[:3])
        name_term   = f'({full_phrase} OR ({and_parts}))'
        return name_term, ""

    # "X, combinations" — single named base drug
    base      = comp_names[0] if comp_names else generic
    name_term = f'"{base}"[tiab]'

    # Qualifier: standard combination terms + registered brand names
    std_terms   = [
        '"combination"[tiab]',
        '"combined"[tiab]',
        '"co-administration"[tiab]',
        '"concomitant"[tiab]',
    ]
    brand_t     = _brand_terms(combo_meta)
    all_terms   = std_terms + brand_t
    combo_qualifier = "(" + " OR ".join(all_terms) + ")"
    return name_term, combo_qualifier


# ── Pharmacogenomics query building ──────────────────────────────────────────

# Pharmacogenes covering the major PK/PD pathways, used when no drug-specific
# gene data is available from clinpgx_guidelines.yaml.
_CORE_PHARMACOGENES: list[str] = [
    # Phase I metabolism (CYPs)
    "CYP2D6", "CYP2C9", "CYP2C19", "CYP3A4", "CYP3A5", "CYP1A2", "CYP2B6",
    # Transporters
    "SLCO1B1", "ABCB1", "ABCG2",
    # Phase II / conjugation
    "UGT1A1", "UGT2B7", "DPYD", "TPMT", "NUDT15",
    # Pharmacodynamic targets / safety
    "G6PD", "HLA-B", "HLA-A", "VKORC1", "COMT", "OPRM1",
]


def load_pgx_genes(drug_dir: Path) -> list[str]:
    """
    Return gene symbols from sources/clinpgx_guidelines.yaml, or [] if absent.
    """
    pgx_path = drug_dir / "sources" / "clinpgx_guidelines.yaml"
    if not pgx_path.is_file():
        return []
    with open(pgx_path, encoding="utf-8") as f:
        data = yaml.safe_load(f)
    if not data:
        return []
    genes: set[str] = set()
    for guideline in data:
        for rg in (guideline.get("relatedGenes") or []):
            sym = (rg.get("symbol") or "").strip()
            if sym:
                genes.add(sym)
    return sorted(genes)


def load_pgx_genes_for_combo(drug_dir: Path, combo_meta: dict) -> list[str]:
    """
    For combination drugs, pool PGx genes from the combination dir itself
    AND from every component's drug dir.
    """
    genes: set[str] = set(load_pgx_genes(drug_dir))
    for comp in (combo_meta.get("components") or []):
        comp_dir_name = comp.get("drug_dir")
        if comp_dir_name:
            from pharmacolib import paths as kb_paths
            genes.update(load_pgx_genes(kb_paths.find_drug_dir(comp_dir_name)))
    return sorted(genes)


def build_pgx_topic(pgx_genes: list[str]) -> str:
    """
    Return the topic portion of a pharmacogenomics PubMed query.

    Three sub-arms:
      1. Explicit PGx terms (tiab + MeSH)
      2. Gene-variant + drug-response compound term
      3. Gene symbol terms (drug-specific or core fallback)
    """
    broad = (
        '"pharmacogenomics"[tiab] OR "pharmacogenetics"[tiab] OR '
        '"pharmacogenomics"[MH] OR "pharmacogenetics"[MH]'
    )

    gene_variant = (
        '("genetic variant"[tiab] OR "polymorphism"[tiab] OR "SNP"[tiab] OR '
        '"genotype"[tiab] OR "allele"[tiab] OR "haplotype"[tiab]) AND '
        '("pharmacokinetics"[tiab] OR "drug response"[tiab] OR "drug metabolism"[tiab] OR '
        '"efficacy"[tiab] OR "toxicity"[tiab] OR "adverse drug reaction"[tiab])'
    )

    genes_to_use = (pgx_genes or _CORE_PHARMACOGENES)[:14]
    gene_symbols = " OR ".join(f'"{g}"[tiab]' for g in genes_to_use)

    return f'({broad}) OR ({gene_variant}) OR ({gene_symbols})'


# Genotype terms and measured-PK/PD-effect terms for the precise `pgx_pk_effect` query.
_PGX_GENOTYPE_TERMS = (
    '"genotype"[tiab] OR "genotypes"[tiab] OR "polymorphism"[tiab] OR "polymorphisms"[tiab] OR '
    '"variant"[tiab] OR "variants"[tiab] OR "allele"[tiab] OR "alleles"[tiab] OR "haplotype"[tiab] OR '
    '"pharmacogenetic"[tiab] OR "pharmacogenomic"[tiab] OR "poor metabolizer"[tiab] OR '
    '"poor metaboliser"[tiab] OR "intermediate metabolizer"[tiab] OR "ultrarapid metabolizer"[tiab]'
)
_PGX_GENOTYPE_TERMS = prompt("pubmed", "pgx_genotype_terms", _PGX_GENOTYPE_TERMS)
_PGX_PKEFFECT_TERMS = (
    '"pharmacokinetic"[tiab] OR "pharmacokinetics"[tiab] OR "clearance"[tiab] OR '
    '"drug exposure"[tiab] OR "AUC"[tiab] OR "Cmax"[tiab] OR "plasma concentration"[tiab] OR '
    '"plasma concentrations"[tiab] OR "systemic exposure"[tiab] OR "metabolism"[tiab] OR '
    '"half-life"[tiab] OR "pharmacodynamic"[tiab] OR "pharmacodynamics"[tiab] OR "drug response"[tiab]'
)
_PGX_PKEFFECT_TERMS = prompt("pubmed", "pgx_pkeffect_terms", _PGX_PKEFFECT_TERMS)


def build_pgx_pk_effect_topic(pgx_genes: list[str]) -> str:
    """Topic for the `pgx_pk_effect` query: (genotype terms OR gene symbols) AND (measured
    PK/PD-effect terms). ANDed with the drug name by the caller. More precise than the broad
    `pharmacogenomics` query — every hit both names a genotype AND measures a PK/PD effect, so
    genotype→exposure papers (incl. NCA studies like 'CYP3A5 genotype on drug pharmacokinetics')
    rank at the top and survive a small max_results, instead of being buried under reviews/GWAS."""
    genes = " OR ".join(f'"{g}"[tiab]' for g in (pgx_genes or _CORE_PHARMACOGENES)[:14])
    return f'(({_PGX_GENOTYPE_TERMS}) OR ({genes})) AND ({_PGX_PKEFFECT_TERMS})'


def _pgx_max_results(max_results: int) -> int:
    """A genotype×PK paper often ranks below reviews/GWAS, so the PGx queries get a higher floor
    than the shared --max-results (override with PGX_MAX_RESULTS)."""
    floor = int(os.environ.get("PGX_MAX_RESULTS", "20") or "20")
    return max(int(max_results), floor)


def build_pgx_name_term(
    manifest: dict,
    combo_meta: dict | None,
) -> str:
    """
    Return the name/drug portion of the PGx query.

    For combination drugs, use each component name individually (no combo
    qualifier) so that PGx literature about each component is captured.
    For "X and Y" type: require both component names to co-occur.
    For "X, combinations": use the base drug name alone.
    For non-combinations: use the standard name + synonym term.
    """
    if combo_meta is None:
        return build_name_term(manifest)

    components  = combo_meta.get("components", [])
    comp_names  = [c["name"] for c in components if c.get("name")]

    if len(comp_names) >= 2:
        # Both component names must co-occur (no full-phrase OR needed for PGx)
        and_parts = " AND ".join(f'"{n}"[tiab]' for n in comp_names[:3])
        return f'({and_parts})'

    # Single base drug from "X, combinations"
    base = comp_names[0] if comp_names else manifest["generic_name"]
    return f'"{base}"[tiab]'


# ── Per-drug processing ───────────────────────────────────────────────────────


def _article_key(a: dict) -> str:
    """Identity of an article for de-duplication: PMID, else DOI, else the title."""
    return (str(a.get("pmid") or "").strip()
            or str(a.get("doi") or "").strip().lower()
            or " ".join(str(a.get("title") or "").lower().split()))


def _merge_with_existing(out_path, record: dict) -> dict:
    """Union this run's articles with what the file already holds, per query type.

    A re-fetch rebuilds each query as a fresh top-N, so writing it verbatim REPLACES the
    accumulated set. That is why the fallback pass reported a LOSS:

        [fallback] drug=arsenic before=205 after=146 gained=-59

    59 papers already downloaded and screened simply left the work list, then came back on
    the next iteration (+57) — churn, not progress, for two LLM calls and two PubMed
    round-trips each way. Merging keeps retrieval monotonic: a query can add papers, never
    silently drop them. Query types the new run did not touch are carried through untouched,
    which is what preserves an imported_pdf group registered outside the fetch.
    """
    try:
        prev = yaml.safe_load(out_path.read_text(encoding="utf-8")) or {} if out_path.is_file() else {}
    except (OSError, yaml.YAMLError):
        return record
    prev_q = {q.get("type"): q for q in (prev.get("queries") or []) if isinstance(q, dict)}
    if not prev_q:
        return record

    merged, seen_types = [], set()
    for q in record.get("queries") or []:
        t = q.get("type")
        seen_types.add(t)
        old_q = prev_q.get(t) or {}
        old_arts = old_q.get("articles") or []
        # pages fetched earlier stay counted, and the list keeps the deepest reach so far
        for k in ("depth", "pages"):
            if old_q.get(k) and int(old_q.get(k) or 0) > int(q.get(k) or 0):
                q = dict(q)
                q[k] = old_q[k]
        if old_arts:
            have = {_article_key(a) for a in (q.get("articles") or [])}
            carried = [a for a in old_arts if _article_key(a) not in have]
            if carried:
                q = dict(q)
                q["articles"] = list(q.get("articles") or []) + carried
                q["returned"] = len(q["articles"])
        merged.append(q)
    # groups this run never ran (e.g. imported_pdf, or pgx when --pgx was off)
    for t, q in prev_q.items():
        if t not in seen_types:
            merged.append(q)
    record["queries"] = merged
    return record

def compute_name_terms(drug_dir: Path, manifest: dict) -> tuple[str, str, dict | None]:
    """Return (name_term, combo_qualifier, combo_meta) for a drug directory."""
    combo_meta = load_combination_meta(drug_dir)
    if combo_meta:
        name_term, combo_qualifier = build_combination_terms(manifest, combo_meta)
    else:
        name_term, combo_qualifier = build_name_term(manifest), ""
    return name_term, combo_qualifier, combo_meta


def process_drug(drug_dir: Path, max_results: int, force: bool, do_pgx: bool = False,
                  retry_empty: bool = False, fallback_query: str | None = None) -> str:
    """
    Process one drug. Returns 'done', 'skipped', 'placeholder', or 'no_manifest'.

    fallback_query: when set (non-empty), used VERBATIM as the fallback query string
    in place of the constructed/_FALLBACKS-derived term, the first time a primary
    PK/PD query returns 0 hits — and no other fallback query is run for this drug.
    """
    out_path = drug_dir / "papers" / "pubmed_results.yaml"

    # Normalising load: a T3DB toxin manifest names the entity common_name, not generic_name,
    # and the check below would otherwise reject every toxin as "no_manifest".
    manifest = paths.load_manifest(drug_dir)
    if not manifest.get("generic_name"):
        return "no_manifest"

    # A WHO ATC catch-all row ("various", "combinations") names no substance, so there is no
    # query to build: searching its parent-class name returns papers about whatever the words
    # matched, attributable to none of the codes. Skipped BEFORE papers/ is created so these
    # entities stay manifest-only.
    if manifest.get("atc_placeholder"):
        return "placeholder"

    # A toxin_* directory arrives with only manifest.yaml and sources/ — nothing has ever
    # created papers/ for it — and the write below then raised ENOENT for every entity while
    # the caller merely logged [skip], so a whole group "finished" having fetched nothing.
    out_path.parent.mkdir(parents=True, exist_ok=True)

    # ── Retry-empty update path ────────────────────────────────────────────────
    # When --retry-empty is set and the file already exists:
    #  - re-run the "population_pk" / "pkpd_modeling" queries that previously
    #    returned zero results (name term now also covers synonyms/brands/INN-USAN
    #    aliases such as paracetamol/acetaminophen/Tylenol);
    #  - append either query if the record doesn't have it yet.
    # Queries that already returned results are left untouched.
    _PRIMARY_TOPICS = {"population_pk": _POPPK_TOPIC, "pkpd_modeling": _PKPD_MODEL_TOPIC,
                       "combination_pk": _COMBO_PK_TOPIC}
    if retry_empty and out_path.exists() and not force:
        with open(out_path, encoding="utf-8") as f:
            record = yaml.safe_load(f) or {}
        queries = record.get("queries", [])
        existing_types = {q.get("type") for q in queries}
        empty_types = {
            q.get("type") for q in queries
            if q.get("type") in _PRIMARY_TOPICS
            and q.get("total_in_pubmed", 0) == 0
        }
        missing_types = [t for t in _PRIMARY_TOPICS if t not in existing_types]

        if not empty_types and not missing_types:
            return "skipped"

        name_term, combo_qualifier, _ = compute_name_terms(drug_dir, manifest)

        def build_query(topic_term: str) -> str:
            if combo_qualifier:
                return f"{name_term} AND {combo_qualifier} AND ({topic_term})"
            return f"{name_term} AND ({topic_term})"

        for q in queries:
            qtype = q.get("type")
            if qtype not in empty_types:
                continue
            query = build_query(_PRIMARY_TOPICS[qtype])
            try:
                articles, total = query_pubmed(query, max_results)
            except Exception as exc:
                print(f"      [WARN] {qtype}: {exc}", flush=True)
                articles, total = [], 0
            q["query"]           = query
            q["total_in_pubmed"] = total
            q["returned"]        = len(articles)
            q["articles"]        = articles

        for qtype in missing_types:
            query = build_query(_PRIMARY_TOPICS[qtype])
            try:
                articles, total = query_pubmed(query, max_results)
            except Exception as exc:
                print(f"      [WARN] {qtype}: {exc}", flush=True)
                articles, total = [], 0
            queries.append({
                "type":            qtype,
                "query":           query,
                "total_in_pubmed": total,
                "returned":        len(articles),
                "articles":        articles,
            })
        record["queries"] = queries

        record["retried_empty_at"] = datetime.now(timezone.utc).isoformat()
        with open(out_path, "w", encoding="utf-8") as f:
            yaml.dump(record, f, allow_unicode=True, sort_keys=False,
                      default_flow_style=False)
        return "done"

    # ── PGx-only update path ──────────────────────────────────────────────────
    # When --pgx is set and the file already exists, append the PGx query
    # without re-running the PK/PD queries (unless --force).
    if do_pgx and out_path.exists() and not force:
        with open(out_path, encoding="utf-8") as f:
            record = yaml.safe_load(f) or {}
        existing_types = {q.get("type") for q in record.get("queries", [])}
        if "pharmacogenomics" in existing_types:
            return "skipped"
        # Append the PGx queries to the existing record (higher result floor).
        combo_meta  = load_combination_meta(drug_dir)
        pgx_genes   = (load_pgx_genes_for_combo(drug_dir, combo_meta)
                       if combo_meta else load_pgx_genes(drug_dir))
        pgx_name    = build_pgx_name_term(manifest, combo_meta)
        pgx_topic   = build_pgx_topic(pgx_genes)
        pgx_max     = _pgx_max_results(max_results)
        genes_used  = pgx_genes or _CORE_PHARMACOGENES[:14]

        def _run_pgx(qtype: str, query: str) -> None:
            try:
                arts, total = query_pubmed(query, pgx_max)
            except Exception as exc:
                print(f"      [WARN] {qtype}: {exc}", flush=True)
                arts, total = [], 0
            record.setdefault("queries", []).append({
                "type": qtype, "query": query, "pgx_genes_used": genes_used,
                "total_in_pubmed": total, "returned": len(arts), "articles": arts,
            })

        _run_pgx("pharmacogenomics", f"{pgx_name} AND ({pgx_topic})")
        _run_pgx("pgx_pk_effect", f"{pgx_name} AND ({build_pgx_pk_effect_topic(pgx_genes)})")
        _run_pgx("pgx_poppk", f"{pgx_name} AND ({pgx_topic}) AND ({_POPPK_TOPIC})")
        record["pgx_queried_at"] = datetime.now(timezone.utc).isoformat()
        with open(out_path, "w", encoding="utf-8") as f:
            yaml.dump(record, f, allow_unicode=True, sort_keys=False,
                      default_flow_style=False)
        return "done"

    # ── Full processing path ──────────────────────────────────────────────────
    if out_path.exists() and not force:
        return "skipped"

    drugbank_path = drug_dir / "sources" / "drugbank.yaml"
    drugbank = {}
    if drugbank_path.exists():
        with open(drugbank_path, encoding="utf-8") as f:
            drugbank = yaml.safe_load(f) or {}

    drug_type   = detect_drug_type(manifest, drugbank)
    fallbacks   = _FALLBACKS.get(drug_type, _FALLBACKS["other"])
    name_term, combo_qualifier, combo_meta = compute_name_terms(drug_dir, manifest)

    record = {
        "drug":           manifest["generic_name"],
        "drug_type":      drug_type,
        "is_combination": combo_meta is not None,
        "queried_at":     datetime.now(timezone.utc).isoformat(),
        "queries":        [],
    }

    def run(label: str, topic_term: str, special_term: str = "", raw: bool = False) -> int:
        if raw:
            # fallback_query takes precedence over the constructed query — used as-is.
            query = topic_term
        elif combo_qualifier:
            query = f"{name_term} AND {combo_qualifier} AND ({topic_term})"
        else:
            query = f"{name_term} AND ({topic_term})"
        if special_term:
            query = f"{query} AND ({special_term})"
        try:
            articles, total = query_pubmed(query, max_results)
        except Exception as exc:
            print(f"      [WARN] {label}: {exc}", flush=True)
            articles, total = [], 0
        record["queries"].append({
            "type":            label,
            "query":           query,
            "total_in_pubmed": total,
            "returned":        len(articles),
            # how far down PubMed's ranking this list reaches; paging continues from here
            "depth":           min(total, max_results),
            "articles":        articles,
        })
        return total

    # Additional first-pass query: Europe PMC FULL-TEXT search for papers that ship a fitted
    # popPK/PD model as reusable code/data (Zenodo/NONMEM/control-stream — invisible to PubMed's
    # title+abstract index). Hits merge by PMID/DOI into the same results file and flow into
    # every downstream step alongside the PubMed hits.
    def run_epmc(label: str, topic_term: str) -> int:
        # toxins: the substance name must be in the title/abstract (see _epmc_name_term)
        nt = _epmc_name_term(manifest, title_abstract=paths.toxin_mode())
        query = (f"{nt} AND {topic_term} AND (pharmacokinetic* OR pharmacodynamic* OR "
                 f"popPK OR PKPD)") if nt else ""
        articles, total = (europepmc_search(query, max_results) if query else ([], 0))
        print(f"[fetch_pubmed] Europe PMC full-text query ({label}): matched {total} "
              f"article(s), fetched {len(articles)} (papers depositing model code — "
              f"zenodo/NONMEM/control-stream — that PubMed's title+abstract index misses).",
              flush=True)
        record["queries"].append({
            "type":            label,
            "query":           query,
            "source":          "europepmc",
            "total_in_pubmed": total,          # (Europe PMC hitCount; key kept for shape parity)
            "returned":        len(articles),
            "articles":        articles,
        })
        return total

    # Primary query: population PK / compartmental model (the main interest).
    poppk_total = run("population_pk", _POPPK_TOPIC)
    # A COMBINATION product also gets the combination topic — bioequivalence of the fixed-dose
    # form and component-level PK measured alongside the other component. That, not a popPK
    # model of the product as a unit, is what exists for these.
    if combo_meta:
        run("combination_pk", _COMBO_PK_TOPIC)
    # PK/PD (exposure-response) modeling query — title-restricted (precise) …
    pkpd_total  = run("pkpd_modeling", _PKPD_MODEL_TOPIC)
    # … plus the higher-recall PD variant (modeling terms in the ABSTRACT too) so the PD paper
    #   set is not one title-matched paper. This is the PD analogue of pgx_pk_effect.
    run("pd_effect", _PD_EFFECT_TOPIC)
    # Europe PMC full-text pass for deposited-model-code papers (routes to popPK/PD downstream).
    run_epmc("supplementary_code", _EPMC_CODE_TOPIC)

    # Fallbacks when a primary query returns 0 hits.
    # fallback_query (if given) takes precedence over the constructed/_FALLBACKS
    # query and is the ONLY fallback run — the standard fallback chain is skipped.
    if fallback_query:
        if poppk_total == 0 or pkpd_total == 0:
            run("fallback_custom", fallback_query, raw=True)
    else:
        if poppk_total == 0 and len(fallbacks) >= 1:
            fb_label, fb_term = fallbacks[0]
            run(f"fallback_pk_{fb_label}", fb_term)
        if pkpd_total == 0 and len(fallbacks) >= 2:
            fb_label, fb_term = fallbacks[1]
            run(f"fallback_pd_{fb_label}", fb_term)

        all_zero = all(q["total_in_pubmed"] == 0 for q in record["queries"])
        if all_zero and len(fallbacks) >= 3:
            fb_label, fb_term = fallbacks[2]
            run(f"fallback_broad_{fb_label}", fb_term)

    # Pharmacogenomics queries (higher result floor — a genotype×PK paper often ranks below
    # reviews/GWAS in the broad query).
    if do_pgx:
        pgx_genes = (load_pgx_genes_for_combo(drug_dir, combo_meta)
                     if combo_meta else load_pgx_genes(drug_dir))
        pgx_name  = build_pgx_name_term(manifest, combo_meta)
        pgx_topic = build_pgx_topic(pgx_genes)
        pgx_max   = _pgx_max_results(max_results)
        genes_used = pgx_genes or _CORE_PHARMACOGENES[:14]

        def _run_pgx(qtype: str, query: str) -> None:
            try:
                arts, total = query_pubmed(query, pgx_max)
            except Exception as exc:
                print(f"      [WARN] {qtype}: {exc}", flush=True)
                arts, total = [], 0
            record["queries"].append({
                "type": qtype, "query": query, "pgx_genes_used": genes_used,
                "total_in_pubmed": total, "returned": len(arts), "articles": arts,
            })

        # 1. broad pharmacogenomics
        _run_pgx("pharmacogenomics", f"{pgx_name} AND ({pgx_topic})")
        # 2. pgx_pk_effect — drug AND genotype AND a MEASURED PK/PD effect (catches NCA
        #    genotype→exposure papers that the broad query buries, e.g. 'CYP3A5 genotype on PK').
        _run_pgx("pgx_pk_effect", f"{pgx_name} AND ({build_pgx_pk_effect_topic(pgx_genes)})")
        # 3. pgx_poppk — genotype ANDed with popPK vocabulary (fitted-covariate-model papers).
        _run_pgx("pgx_poppk", f"{pgx_name} AND ({pgx_topic}) AND ({_POPPK_TOPIC})")
        record["pgx_queried_at"] = datetime.now(timezone.utc).isoformat()

    out_path.parent.mkdir(parents=True, exist_ok=True)
    record = _merge_with_existing(out_path, record)
    with open(out_path, "w", encoding="utf-8") as f:
        yaml.dump(record, f, allow_unicode=True, sort_keys=False,
                  default_flow_style=False)

    return "done"


# ── Directory collection ──────────────────────────────────────────────────────

def dirs_from_view(view_root: Path) -> list[Path]:
    """
    Walk a symlink view directory, resolve every symlink to its real drug_*
    directory, deduplicate, and return a sorted list.
    Works for both drugs_view_atc (5-level deep) and drugs_view_pgx (2-level deep).
    """
    seen: set[Path] = set()
    result: list[Path] = []
    for entry in view_root.rglob("*"):
        if entry.is_symlink():
            target = entry.resolve()
            if target.is_dir() and target.name.startswith("drug_") and target not in seen:
                seen.add(target)
                result.append(target)
    return sorted(result)


# ── Programmatic entry point ────────────────────────────────────────────────────

def resolve_drug_dirs(source: str = "all", drug: str | None = None,
                      start_from: str | None = None) -> list[Path]:
    """Resolve the list of drug_* directories for a source set.

    source: 'all' | 'pgx' | 'atc' | 'combinations'.  When *drug* is given, only that
    drug is returned (source is ignored).  *start_from* drops dirs sorting before
    drug_{start_from}.
    """
    if drug:
        from pharmacolib import paths as kb_paths
        dirs = [kb_paths.find_drug_dir(drug)]
    elif source == "pgx":
        if not KB_PGX_VIEW.exists():
            raise FileNotFoundError(f"PGx view not found: {KB_PGX_VIEW}\n"
                                    "Build it with: python -m pharmacolib.views.pgx")
        dirs = dirs_from_view(KB_PGX_VIEW)
        print(f"Source: drugs_view_pgx  ({len(dirs)} unique drugs)")
    elif source == "atc":
        if not KB_ATC_VIEW.exists():
            raise FileNotFoundError(f"ATC view not found: {KB_ATC_VIEW}\n"
                                    "Build it with: python -m pharmacolib.views.atc")
        dirs = dirs_from_view(KB_ATC_VIEW)
        print(f"Source: drugs_view_atc  ({len(dirs)} unique drugs)")
    elif source == "combinations":
        if not KB_COMBOS_VIEW.exists():
            raise FileNotFoundError(f"Combinations view not found: {KB_COMBOS_VIEW}\n"
                                    "Build it with: python -m pharmacolib.views.combinations")
        dirs = dirs_from_view(KB_COMBOS_VIEW)
        print(f"Source: drugs_view_combinations  ({len(dirs)} unique drugs)")
    elif source == "dbs":
        from pharmacolib import paths as kb_paths
        dirs = kb_paths.drugs_of_interest_dirs()
        print(f"Source: dbs (drugs of interest)  ({len(dirs)} drugs)")
    elif source == "all":
        from pharmacolib import paths as kb_paths
        dirs = kb_paths.iter_drug_dirs()   # spans drugs/ + drugs_non_atc/
        print(f"Source: all drugs  ({len(dirs)} drugs)")
    else:
        raise ValueError(f"unknown source: {source!r} (use 'all', 'pgx', 'atc', 'dbs' or 'combinations')")

    if start_from:
        target = f"drug_{start_from}"
        dirs = [d for d in dirs if d.name >= target]
    return dirs


def fetch_pubmed(
    source: str = "all",
    drug: str | None = None,
    limit: int = 0,
    force: bool = False,
    max_results: int = DEFAULT_MAX_RESULTS,
    ncbi_key: str | None = None,
    start_from: str | None = None,
    pgx: bool = False,
    retry_empty: bool = False,
    skip_atc: bool = False,
    fallback_query: str | None = None,
) -> dict:
    """Fetch PubMed PK/PD papers for a set of drugs, one drug at a time.

    Callable from a notebook / script — e.g. ``fetch_pubmed(source="pgx", force=True)`` —
    or via the command line (``main()`` forwards parsed args here).  Each keyword maps
    to the matching CLI flag.

    Args:
        source:      'all' | 'pgx' | 'atc' | 'combinations' (ignored when *drug* set).
        drug:        process only drug_{drug}.
        limit:       stop after N drugs processed (0 = all).
        force:       overwrite existing papers/pubmed_results.yaml.
        max_results: articles fetched per query.
        ncbi_key:    NCBI API key (raises the rate limit from 1 to 10 req/s).
        start_from:  skip drug dirs sorting before drug_{start_from} (resume helper).
        pgx:         also run pharmacogenomics queries.
        retry_empty: re-run only previously-empty PK/PD queries in existing files.
        skip_atc:    protect ATC-linked drugs from being overwritten by *force*.
        fallback_query: when set, used verbatim as the ONLY fallback query (in place
                        of the constructed/_FALLBACKS chain) when a primary PK/PD
                        query returns 0 hits. Intended for single-drug (--drug) use.

    Returns:
        {"total", "done", "skipped", "errors"}.
    """
    global _interval, _ncbi_key

    if ncbi_key:
        _ncbi_key = ncbi_key
        _interval = _KEY_INTERVAL
    if _ncbi_key:
        print(f"NCBI API key set — at most {1/_interval:.0f} req/s from this process")
    else:
        print("No NCBI API key — rate limit: 1 req/s  (pass ncbi_key=... to speed up)")

    dirs = resolve_drug_dirs(source=source, drug=drug, start_from=start_from)

    # skip_atc: build set of ATC-linked drug dirs that must not be overwritten
    atc_protected: set[Path] = set()
    if skip_atc:
        if not KB_ATC_VIEW.exists():
            print("Warning: skip_atc given but drugs_view_atc view not found — no effect")
        else:
            atc_protected = set(dirs_from_view(KB_ATC_VIEW))
            print(f"skip_atc: {len(atc_protected)} ATC-linked drug(s) protected from re-fetch\n")

    total_dirs = len(dirs)
    done = skipped = errors = placeholders = 0
    t0 = time.monotonic()

    print(f"Querying PubMed + Europe PMC full-text for {total_dirs} drug directories...\n")

    for drug_dir in dirs:
        if limit and done >= limit:
            print(f"\nlimit {limit} reached, stopping.")
            break

        name = paths.entity_name(drug_dir)
        do_force = force and (drug_dir not in atc_protected)
        try:
            status = process_drug(drug_dir, max_results, do_force,
                                  do_pgx=pgx, retry_empty=retry_empty,
                                  fallback_query=fallback_query)
        except Exception as exc:
            print(f"  [ERROR] {name}: {exc}", flush=True)
            errors += 1
            continue

        if status == "done":
            done += 1
            elapsed = time.monotonic() - t0
            rate    = done / elapsed if elapsed > 0 else 0
            eta_s   = (total_dirs - done - skipped) / rate if rate > 0 else 0
            eta_h   = eta_s / 3600
            print(f"  [{done:5d}] {name:<60s}  "
                  f"rate={rate:.2f}/s  ETA={eta_h:.1f}h", flush=True)
        elif status == "skipped":
            skipped += 1
        elif status == "placeholder":
            placeholders += 1
        # 'no_manifest' is silently skipped

    elapsed = time.monotonic() - t0
    print(f"\nFinished in {elapsed/3600:.2f}h — "
          f"done={done}  skipped={skipped}  errors={errors}"
          + (f"  atc-placeholders={placeholders}" if placeholders else ""))
    return {"total": total_dirs, "done": done, "skipped": skipped, "errors": errors}


# ── Command-line wrapper ────────────────────────────────────────────────────────

def add_query(drug_dir: Path, label: str, query: str, max_results: int = DEFAULT_MAX_RESULTS,
              *, ncbi_key: str | None = None) -> list[dict]:
    """Run one extra query verbatim and add it to the drug's pubmed_results.yaml as query type
    *label* (merged into an existing one of that label). Returns the articles not listed
    before. Unlike fetch_pubmed(fallback_query=...), which runs the fallback only when a
    primary query found nothing, this runs it for a drug whose queries are exhausted with too
    few relevant papers (literature.paging)."""
    global _interval, _ncbi_key
    if ncbi_key:
        _ncbi_key, _interval = ncbi_key, _KEY_INTERVAL
    out_path = Path(drug_dir) / "papers" / "pubmed_results.yaml"
    try:
        record = yaml.safe_load(out_path.read_text(encoding="utf-8")) or {}
    except (OSError, yaml.YAMLError):
        record = {}
    listed = {_article_key(a) for x in record.get("queries") or []
              for a in (x.get("articles") or [])}
    articles, total = query_pubmed(query, max_results)
    new = [a for a in articles if _article_key(a) not in listed]
    queries = [q for q in record.get("queries") or [] if q.get("type") != label]
    old = next((q for q in record.get("queries") or [] if q.get("type") == label), {})
    keep = [a for a in old.get("articles") or [] if _article_key(a) not in
            {_article_key(b) for b in articles}]
    arts = articles + keep
    queries.append({"type": label, "query": query, "total_in_pubmed": total,
                    "returned": len(arts), "depth": min(total, max_results),
                    "articles": arts,
                    "added_at": datetime.now(timezone.utc).isoformat()})
    record["queries"] = queries
    out_path.parent.mkdir(parents=True, exist_ok=True)
    with open(out_path, "w", encoding="utf-8") as f:
        yaml.dump(record, f, allow_unicode=True, sort_keys=False, default_flow_style=False)
    print(f"[fetch_pubmed] {Path(drug_dir).name} {label}: {total} hit(s), "
          f"{len(new)} new article(s) — {query}", flush=True)
    return new


def fetch_next_page(drug_dir: Path, qtype: str, page_size: int, *,
                    ncbi_key: str | None = None) -> list[dict]:
    """Fetch the next *page_size* ranked hits of one stored query and add them to the drug's
    pubmed_results.yaml. Returns the articles that were not listed yet (any query type).

    The page starts at the query's `depth` (how far down PubMed's ranking the list already
    reaches; `returned` for a file written before depth was recorded). PubMed's relevance
    order can shift between requests, so a hit can be seen twice or skipped; the list is a
    union by PMID/DOI, so a repeat costs nothing and nothing listed is ever dropped. Only
    PMIDs not listed anywhere in the file are fetched with efetch."""
    global _interval, _ncbi_key
    if ncbi_key:
        _ncbi_key, _interval = ncbi_key, _KEY_INTERVAL
    out_path = Path(drug_dir) / "papers" / "pubmed_results.yaml"
    try:
        record = yaml.safe_load(out_path.read_text(encoding="utf-8")) or {}
    except (OSError, yaml.YAMLError):
        return []
    q = next((x for x in record.get("queries") or [] if x.get("type") == qtype), None)
    if not q or not q.get("query"):
        return []
    depth = int(q.get("depth") or q.get("returned") or 0)
    pmids, total = esearch(q["query"], int(page_size), retstart=depth)
    listed = {_article_key(a) for x in record.get("queries") or []
              for a in (x.get("articles") or [])}
    new_pmids = [p for p in pmids if str(p) not in listed]
    new = [a for a in efetch(new_pmids) if _article_key(a) not in listed]
    q["articles"] = list(q.get("articles") or []) + new
    q["returned"] = len(q["articles"])
    q["total_in_pubmed"] = total
    q["depth"] = min(total, depth + len(pmids)) if pmids else total
    q["pages"] = int(q.get("pages") or 0) + 1
    q["paged_at"] = datetime.now(timezone.utc).isoformat()
    with open(out_path, "w", encoding="utf-8") as f:
        yaml.dump(record, f, allow_unicode=True, sort_keys=False, default_flow_style=False)
    print(f"[fetch_pubmed] {Path(drug_dir).name} {qtype}: page {q['pages']} — ranks "
          f"{depth + 1}-{depth + len(pmids)} of {total}, {len(new)} new article(s)", flush=True)
    return new


def main() -> None:
    parser = argparse.ArgumentParser(
        description="Fetch PubMed PK/PD papers for drugs in the knowledgebase.",
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog=__doc__,
    )
    parser.add_argument("--source", choices=["all", "pgx", "atc", "dbs", "dph", "ddd", "dse", "combinations"],
                        default="all",
                        help="Which drug set to process: "
                             "'all' = every drug in knowledgebase/drugs/ (default); "
                             "'pgx' = drugs reachable via knowledgebase/drugs_view_pgx/ symlinks; "
                             "'atc' = drugs reachable via knowledgebase/drugs_view_atc/ symlinks; "
                             "'dbs' = the curated drugs-of-interest list (paths.DRUGS_OF_INTEREST); "
                             "'combinations' = combination drugs in knowledgebase/drugs_view_combinations/")
    parser.add_argument("--drug",        metavar="NAME", help="Process only drug_{NAME}")
    parser.add_argument("--limit",       type=int, default=0, metavar="N",
                        help="Stop after N drugs processed (0 = all)")
    parser.add_argument("--force",       action="store_true",
                        help="Overwrite existing pubmed_results.yaml")
    parser.add_argument("--max-results", type=int, default=DEFAULT_MAX_RESULTS, metavar="N",
                        help=f"Articles fetched per query (default {DEFAULT_MAX_RESULTS}, "
                             f"thresholds.yaml pubmed_max_results)")
    parser.add_argument("--ncbi-key",   metavar="KEY",
                        help="NCBI API key — raises rate limit from 1 to 10 req/s")
    parser.add_argument("--start-from", metavar="NAME",
                        help="Skip drug dirs that sort before drug_{NAME}")
    parser.add_argument("--pgx", action="store_true",
                        help="Also query pharmacogenomics; appends to existing "
                             "files if the pharmacogenomics entry is missing")
    parser.add_argument("--retry-empty", action="store_true",
                        help="For existing pubmed_results.yaml files, re-run only "
                             "the primary pharmacokinetics/pharmacodynamics queries "
                             "that previously returned 0 results, using the "
                             "broadened PK/PD topic terms. Other queries are left "
                             "untouched.")
    parser.add_argument("--skip-atc", action="store_true",
                        help="Protect drugs reachable via drugs_view_atc from being "
                             "overwritten.  Useful with --force to re-fetch all other "
                             "sources while keeping correctly-fetched ATC results intact.")
    parser.add_argument("--fallback-query", metavar="QUERY",
                        help="Verbatim PubMed query used as the ONLY fallback when a "
                             "primary PK/PD query returns 0 hits — takes precedence "
                             "over the constructed/_FALLBACKS query, and no other "
                             "fallback query is run. Intended for single-drug (--drug) use.")
    args = parser.parse_args()

    fetch_pubmed(
        source=args.source,
        drug=args.drug,
        limit=args.limit,
        force=args.force,
        max_results=args.max_results,
        ncbi_key=args.ncbi_key,
        start_from=args.start_from,
        pgx=args.pgx,
        retry_empty=args.retry_empty,
        skip_atc=args.skip_atc,
        fallback_query=args.fallback_query,
    )


if __name__ == "__main__":
    main()
