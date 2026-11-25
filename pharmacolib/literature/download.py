#!/usr/bin/env python3
"""
download_papers.py — Download full-text PDFs for PubMed query results.

For each article in papers/pubmed_results.yaml, attempts to obtain the
full text in this order (open-access sources first, fallback last):

  1. Europe PMC        — OA full-text PDF via PMCID (PMID/DOI lookup)
  2. Semantic Scholar  — free API, open-access PDF links (openAccessPdf)
  3. Unpaywall         — OA resolver by DOI (publisher + repository copies)
  4. OpenAlex          — OA location pdf_url by DOI/PMID
  5. CORE              — OA aggregator by DOI (only when CORE_API_KEY is set)
  6. Publisher-direct  — publisher's own PDF (Wiley/Springer/T&F/SAGE/…), legal
                         only from institutional IP (only when PUBLISHER_DIRECT=1)
  7. Fallback resolver — FALLBACK_DOWNLOAD_URL/{doi} (last resort; only tried
                         when the FALLBACK_DOWNLOAD_URL env var is set)
  8. Metadata-only record — {first_author}_{year}_metadata.yaml (no PDF found)

Strategy rationale: give Europe PMC's direct PMC deposit first refusal, then
query other OA indexes before the optional publisher/fallback routes. Repeated
transient failures open a short per-host circuit so one unavailable provider
cannot add a retry delay to every paper in a batch.

Failed-source memory: when no PDF is found, the metadata-only record lists the
open-access sources tried in `failed_sources`. A later run skips those and only
attempts OA sources not yet tried (e.g. a source added since) — unless the paper is
at most PK_FAILED_RECHECK_YEARS (3) old and the miss is older than
PK_FAILED_RECHECK_DAYS (90): an embargo may have lifted, so its sources are tried
once more ('[recheck]'). Transient misses are never remembered. The opt-in
publisher-direct / fallback sources are NOT remembered (their misses are
environment-dependent — off institutional IP / resolver down), so they are retried
every run while enabled. When every recordable source has failed and nothing else
is enabled the article is 'skipped_exhausted'. `--force` ignores the memory and
retries every source for records that DON'T yet have a PDF (metadata-only). It does
NOT re-fetch a PDF already on disk — re-downloading an identical PDF is wasted and
would churn the file, needlessly invalidating downstream extraction (PDF
re-extraction is opt-in via --force-extract-pdf on the agents, never a --force side
effect). Use --redownload-pdf to genuinely replace an on-disk PDF; a byte-identical
re-fetch is still skipped (file + mtime preserved).

Successful PDFs are saved as {first_author}_{year}.pdf in the drug's
papers/ directory. A numeric suffix (_2, _3, …) is added on collision, and a
byte-identical PDF already present is adopted rather than duplicated.
Duplicate PMIDs across queries are processed only once per drug.
Already-present PDFs are skipped (even under --force); abstract-only articles are retried.

--source controls which drugs are visited:
  all  — every drug_* in knowledgebase/drugs/           (default)
  pgx  — unique drugs via knowledgebase/drugs_view_pgx/
  atc  — unique drugs via knowledgebase/drugs_view_atc/
  dg-* — one ATC run group (e.g. dg-C05B), for batch-prefetching cached search results

Resuming an interrupted run:
  --start-from NAME   skip drugs whose directory name sorts before drug_{NAME}
  --start-index N     skip the first N-1 drugs and start from the Nth entry
                      (N is the 1-based counter shown in the output, e.g.
                       if you stopped at "[  939] clomifene", use --start-index 939)

Pruning stale files (--prune):
  Remove PDFs and *_metadata.yaml files whose PMID/DOI is no longer listed in
  pubmed_results.yaml.  Use this after re-running fetch_pubmed_papers.py to
  discard files from a previous search that returned irrelevant articles.

    python download_papers.py --prune               # prune all drugs
    python download_papers.py --prune --drug NAME   # prune one drug
    python download_papers.py --prune --dry-run     # preview without deleting

  Files without any PMID or DOI in their metadata are always kept.

Usage:
  python download_papers.py [--source all|pgx|atc|dg-<ATC-group>]
                            [--drug NAME] [--limit N] [--force]
                            [--start-from NAME] [--start-index N]
                            [--s2-key KEY]
                            [--prune [--dry-run]]

Batch-prefetch cached search results for an ATC group before extraction:
  python -m pharmacolib.literature.download --source dg-C05B --force

Transient recovery defaults: 2 retries, exponential backoff capped at 8s, and
a 60s per-host cooldown after 3 transient failures. Tune with
PK_DOWNLOAD_RETRIES, PK_DOWNLOAD_BACKOFF_BASE, PK_DOWNLOAD_BACKOFF_MAX,
PK_DOWNLOAD_CIRCUIT_THRESHOLD, and PK_DOWNLOAD_CIRCUIT_COOLDOWN.
"""

import argparse
import os
import random
import re
import time
from datetime import datetime, timezone
from email.utils import parsedate_to_datetime
from pathlib import Path
from urllib.parse import urlparse

import requests
import yaml

# Requests verify TLS (see _get). Behind a proxy that re-signs HTTPS, point REQUESTS_CA_BUNDLE at its
# CA, or set PK_AGENT_INSECURE_SSL=1 to skip verification (pharmacolib.tls).
from pharmacolib import tls

# ── Paths ─────────────────────────────────────────────────────────────────────
from pharmacolib import issues, paths
from pharmacolib.literature.fetch_pubmed import is_proceedings
REPO_ROOT   = paths.REPO_ROOT
KB          = paths.KB
KB_DRUGS    = paths.DRUGS_ATC
KB_ATC_VIEW = paths.DRUGS_VIEW_ATC
KB_PGX_VIEW = paths.DRUGS_VIEW_PGX

# ── External endpoints ────────────────────────────────────────────────────────
S2_URL        = "https://api.semanticscholar.org/graph/v1/paper"
UNPAYWALL_URL = "https://api.unpaywall.org/v2/{doi}"
OPENALEX_URL  = "https://api.openalex.org/works/{idkind}:{id}"
EUROPEPMC_SEARCH = "https://www.ebi.ac.uk/europepmc/webservices/rest/search"
EUROPEPMC_SEARCH_POST = "https://www.ebi.ac.uk/europepmc/webservices/rest/searchPOST"
EUROPEPMC_PDF    = "https://europepmc.org/articles/{pmcid}?pdf=render"
EUROPEPMC_SUPPL  = "https://www.ebi.ac.uk/europepmc/webservices/rest/{pmcid}/supplementaryFiles"
# NCBI's PMC Open Access subset as AWS Open Data (pmc-oa-opendata): the article PDF of every
# OA-subset paper at {PMCID}.{version}/{PMCID}.{version}.pdf, served straight from S3. The
# web PDF links (europepmc.org …?pdf=render, ncbi.nlm.nih.gov/pmc/…/pdf/) sit behind
# Cloudflare / a JavaScript check since 2026 and answer every scripted client 403.
PMC_OA_BUCKET    = "https://pmc-oa-opendata.s3.amazonaws.com"
_PMC_URL_RE = re.compile(r"(?:ncbi\.nlm\.nih\.gov/pmc/articles/|pmc\.ncbi\.nlm\.nih\.gov/articles/"
                         r"|europepmc\.org/(?:articles|abstract/pmc|pmc/articles)/)(?:pmc)?(\d+)",
                         re.I)

# CORE (core.ac.uk) — large OA aggregator. Needs a free API key (CORE_API_KEY);
# skipped when unset, so it is only attempted once a key is configured.
CORE_URL = "https://api.core.ac.uk/v3/search/works"
_CORE_KEY = os.environ.get("CORE_API_KEY", "").strip()

# Optional last-resort fallback resolver. Set FALLBACK_DOWNLOAD_URL to a base URL
# that returns a paper's full text when the DOI is appended as
# FALLBACK_DOWNLOAD_URL/{doi}. When unset (empty), the fallback step is skipped.
FALLBACK_DOWNLOAD_URL = os.environ.get("FALLBACK_DOWNLOAD_URL", "").strip().rstrip("/")

# Publisher-direct download via institutional IP (subscription content — legal only
# from a host inside the subscribing network). Off by default; enable with
# PUBLISHER_DIRECT=1 when running on institutional IP. Because it is opt-in, an
# off-IP run never records these as "failed" (they get tried the first on-IP run).
PUBLISHER_DIRECT = os.environ.get("PUBLISHER_DIRECT", "").strip().lower() not in ("", "0", "false", "no")
# Publishers refuse non-browser UAs; publisher-direct requests spoof a browser.
BROWSER_UA = ("Mozilla/5.0 (Windows NT 10.0; Win64; x64) AppleWebKit/537.36 "
              "(KHTML, like Gecko) Chrome/124.0.0.0 Safari/537.36")
# DOI registrant (10.xxxx) -> direct-PDF URL templates ({doi} substituted, in order).
# Registrants with no clean template (e.g. Oxford 10.1093) fall back to scraping the
# DOI landing page for a PDF link.
_PUBLISHER_TEMPLATES = {
    "10.1002": ["https://onlinelibrary.wiley.com/doi/pdfdirect/{doi}",
                "https://onlinelibrary.wiley.com/doi/pdf/{doi}?download=true"],   # Wiley
    "10.1111": ["https://onlinelibrary.wiley.com/doi/pdfdirect/{doi}",
                "https://onlinelibrary.wiley.com/doi/pdf/{doi}?download=true"],   # Wiley
    "10.1096": ["https://onlinelibrary.wiley.com/doi/pdfdirect/{doi}"],           # Wiley/FASEB
    "10.1007": ["https://link.springer.com/content/pdf/{doi}.pdf"],               # Springer
    "10.1038": ["https://link.springer.com/content/pdf/{doi}.pdf"],               # Nature/Springer
    "10.1186": ["https://link.springer.com/content/pdf/{doi}.pdf"],               # BMC/Springer
    "10.1080": ["https://www.tandfonline.com/doi/pdf/{doi}?download=true"],       # Taylor & Francis
    "10.1177": ["https://journals.sagepub.com/doi/pdf/{doi}"],                    # SAGE
    "10.1152": ["https://journals.physiology.org/doi/epdf/{doi}"],                # American Physiological Society (AJP-*, J Appl Physiol, ...)
}

# Unpaywall + OpenAlex want a contact email ("polite pool"); any valid address works.
# Override with UNPAYWALL_EMAIL if you want replies routed to you.
_CONTACT_EMAIL = os.environ.get("UNPAYWALL_EMAIL", "pk-knowledge@users.noreply.github.com")

TIMEOUT = 15  # seconds — short enough to fail fast
UA = "pharmacolib/1.0 (academic research; contact via GitHub)"

# ── Rate-limit state ──────────────────────────────────────────────────────────
# S2 public: 1 req/s without key.  Fallback resolver: conservative 1 req/s.
_last_s2:  float = 0.0
_last_web: float = 0.0
def _s2_key_default() -> str:
    """S2_API_KEY, else the private key file (S2_API_KEY_FILE, default
    ~/.config/pharmacolibrary/s2_api_key, mode 600, outside the repository) — so group runs
    started by the queue use the key without it passing through a script or a log."""
    k = os.environ.get("S2_API_KEY", "").strip()
    if k:
        return k
    f = Path(os.environ.get("S2_API_KEY_FILE") or
             Path.home() / ".config" / "pharmacolibrary" / "s2_api_key")
    try:
        return f.read_text(encoding="utf-8").strip()
    except OSError:
        return ""


_s2_key:   str   = _s2_key_default()   # --s2-key overrides


# Pacing is per HOST: one request a second to any one server, as before, but a paper's
# lookups go to several different servers in turn (Europe PMC, Unpaywall, OpenAlex, the
# publisher's PDF host) and no longer wait for each other. With one 1 s gap per process,
# ketamine's ~1,150 requests spent ~19 of 23 minutes waiting. S2 keeps its own bucket: its
# limit belongs to the key, not to a host.
_last_host: dict[str, float] = {}


def _wait(bucket: str, host: str = "") -> None:
    global _last_s2, _last_web
    gap = 1.0
    if bucket == "s2":
        ref = _last_s2
    else:
        ref = _last_host.get(host, 0.0) if host else _last_web
    wait = gap - (time.monotonic() - ref)
    if wait > 0:
        time.sleep(wait)
    now = time.monotonic()
    if bucket == "s2":
        _last_s2 = now
    elif host:
        _last_host[host] = now
    else:
        _last_web = now


# A miss is only worth REMEMBERING (metadata `failed_sources`, never retried without --force)
# when the source has said the paper is not there. A 403 from Europe PMC's render endpoint,
# a 429, a 5xx or a timeout says nothing about the paper — yet 5 % of the metadata-only
# records in the KB were OA papers with a PMCID that one such answer had marked failed for
# good (Borle 1970, Sicari 2020, Dias 2026 all fetch on the next try). Every request that
# fails that way bumps this counter; process_article reads it around each source attempt
# and leaves a transient miss unrecorded so the next run tries the source again.
_transient_failures: int = 0
_TRANSIENT_STATUS = {403, 408, 425, 429, 500, 502, 503, 504}
_DOWNLOAD_RETRIES = max(0, int(os.environ.get("PK_DOWNLOAD_RETRIES", "2") or 0))
_DOWNLOAD_BACKOFF_BASE = max(0.0, float(os.environ.get("PK_DOWNLOAD_BACKOFF_BASE", "1") or 0))
_DOWNLOAD_BACKOFF_MAX = max(
    _DOWNLOAD_BACKOFF_BASE,
    float(os.environ.get("PK_DOWNLOAD_BACKOFF_MAX", "8") or 8),
)
_CIRCUIT_THRESHOLD = max(1, int(os.environ.get("PK_DOWNLOAD_CIRCUIT_THRESHOLD", "3") or 3))
_CIRCUIT_COOLDOWN = max(1.0, float(os.environ.get("PK_DOWNLOAD_CIRCUIT_COOLDOWN", "60") or 60))
# A host that trips the circuit again right after its cooldown is still refusing us (Semantic
# Scholar's 429 pool, a 403 wall): each further trip in a row doubles the pause, up to
# PK_DOWNLOAD_CIRCUIT_COOLDOWN_MAX (900 s); one answer that is not transient resets it. A flat
# 60 s pause let a group pay 3,876 transient failures in two days (tg-* logs, 2026-11-18/19).
_CIRCUIT_COOLDOWN_MAX = max(_CIRCUIT_COOLDOWN,
                            float(os.environ.get("PK_DOWNLOAD_CIRCUIT_COOLDOWN_MAX", "900") or 900))
_host_failures: dict[str, int] = {}
_host_open_until: dict[str, float] = {}
_host_trips: dict[str, int] = {}


def _cooldown_for(host: str, retry_after: float = 0.0) -> float:
    """The pause for the host's next circuit trip: the cooldown doubled for every trip in a row
    (capped), or the server's own Retry-After when that is longer."""
    trips = _host_trips.get(host, 0)
    _host_trips[host] = trips + 1
    return max(min(_CIRCUIT_COOLDOWN_MAX, _CIRCUIT_COOLDOWN * (2 ** trips)),
               min(_CIRCUIT_COOLDOWN_MAX, float(retry_after or 0.0)))


# What the LAST transient miss was — the '[transient]' line names it, because "semantic_scholar
# answered 403/429/5xx" used to cover three different things: the S2 API rate-limiting us, a
# request never sent because that host's circuit was open, and the PUBLISHER's PDF host
# refusing the download S2 pointed at (doi.org, Wiley, MDPI bot blocks).
_last_transient: str = ""


def _note_transient(url: str | None = None, reason: str = "", host: str = "",
                    retry_after: float = 0.0) -> None:
    global _transient_failures, _last_transient
    _transient_failures += 1
    _last_transient = f"{reason or 'transient'} at {host or (urlparse(url).netloc.lower() if url else '?')}"
    if not url:
        return
    host = urlparse(url).netloc.lower()
    if not host:
        return
    failures = _host_failures.get(host, 0) + 1
    if failures >= _CIRCUIT_THRESHOLD:
        _host_failures[host] = 0
        cooldown = _cooldown_for(host, retry_after)
        _host_open_until[host] = time.monotonic() + cooldown
        print(f"  [circuit] {host}: {_CIRCUIT_THRESHOLD} transient failures; "
              f"pausing requests for {cooldown:g}s", flush=True)
    else:
        _host_failures[host] = failures


def _retry_after_s(resp: requests.Response | None) -> float:
    """The server's Retry-After in seconds (a number or an HTTP date), 0 when absent."""
    raw = ((getattr(resp, "headers", None) or {}).get("Retry-After") or "").strip() if resp is not None else ""
    if not raw:
        return 0.0
    try:
        return max(0.0, float(raw))
    except ValueError:
        try:
            date = parsedate_to_datetime(raw)
            if date.tzinfo is None:
                date = date.replace(tzinfo=timezone.utc)
            return max(0.0, (date - datetime.now(timezone.utc)).total_seconds())
        except (TypeError, ValueError, OverflowError):
            return 0.0


def _retry_delay(resp: requests.Response | None, attempt: int) -> float:
    """Bounded exponential backoff, honoring Retry-After when supplied."""
    if resp is not None:
        retry_after = resp.headers.get("Retry-After", "").strip()
        try:
            return min(_DOWNLOAD_BACKOFF_MAX, max(0.0, float(retry_after)))
        except ValueError:
            try:
                date = parsedate_to_datetime(retry_after)
                if date.tzinfo is None:
                    date = date.replace(tzinfo=timezone.utc)
                delay = (date - datetime.now(timezone.utc)).total_seconds()
                return min(_DOWNLOAD_BACKOFF_MAX, max(0.0, delay))
            except (TypeError, ValueError, OverflowError):
                pass
    cap = min(_DOWNLOAD_BACKOFF_MAX, _DOWNLOAD_BACKOFF_BASE * (2 ** attempt))
    return random.uniform(0.0, cap) if cap else 0.0


# Hosts behind a Cloudflare bot check (they answer every scripted client 403 with
# `cf-mitigated: challenge`). Learned the first time a host challenges us and kept across runs
# in data/runs/cloudflare_hosts.yaml, so no later run sends them a request at all; an entry
# older than PK_CF_RECHECK_DAYS (30) is probed once more, in case the gate has been lifted.
_CF_RECHECK_DAYS = float(os.environ.get("PK_CF_RECHECK_DAYS", "30") or 30)
_cf_hosts: dict | None = None
_gated_hits = 0
_last_gated = ""


def _cf_file():
    from pharmacolib import paths
    return paths.REPO_ROOT / "data" / "runs" / "cloudflare_hosts.yaml"


def _cf_load() -> dict:
    global _cf_hosts
    if _cf_hosts is None:
        try:
            _cf_hosts = (yaml.safe_load(_cf_file().read_text(encoding="utf-8")) or {}) \
                if _cf_file().is_file() else {}
        except (OSError, yaml.YAMLError):
            _cf_hosts = {}
    return _cf_hosts


def _cf_gated(host: str) -> bool:
    e = _cf_load().get(host)
    if not isinstance(e, dict):
        return False
    try:
        from datetime import datetime, timezone
        last = datetime.fromisoformat(str(e.get("last_seen")))
        return (datetime.now(timezone.utc) - last).total_seconds() < _CF_RECHECK_DAYS * 86400
    except (TypeError, ValueError):
        return True


def _cf_mark(host: str) -> None:
    """Record *host* as Cloudflare-gated (merge-safe: re-read before write, several runs
    share the file)."""
    from datetime import datetime, timezone
    now = datetime.now(timezone.utc).isoformat(timespec="seconds")
    f = _cf_file()
    try:
        cur = (yaml.safe_load(f.read_text(encoding="utf-8")) or {}) if f.is_file() else {}
    except (OSError, yaml.YAMLError):
        cur = {}
    e = cur.get(host) if isinstance(cur.get(host), dict) else {"first_seen": now, "hits": 0}
    e["last_seen"], e["hits"] = now, int(e.get("hits") or 0) + 1
    cur[host] = e
    try:
        f.parent.mkdir(parents=True, exist_ok=True)
        f.write_text(yaml.safe_dump(cur, sort_keys=True), encoding="utf-8")
    except OSError:
        pass
    _cf_load()[host] = e
    print(f"  [gated] {host} answers with a Cloudflare bot check — recorded in "
          f"{f.name}; not asked again for {_CF_RECHECK_DAYS:.0f} days", flush=True)


def _get(url: str, bucket: str = "web", **kwargs) -> requests.Response | None:
    """Rate-limited GET with bounded retries and a per-host transient-failure circuit.

    A source that is returning 403/429/5xx or dropping connections is not queried again
    for the circuit cooldown after repeated failures. Those misses remain transient and
    are not persisted in `failed_sources`, so a later run will retry them.
    """
    global _gated_hits, _last_gated
    host = urlparse(url).netloc.lower()
    now = time.monotonic()
    if _cf_gated(host):
        _gated_hits += 1
        _last_gated = host
        return None
    if _host_open_until.get(host, 0.0) > now:
        _note_transient(reason="not asked (circuit paused after repeated failures)", host=host)
        return None
    _host_open_until.pop(host, None)

    hdrs = kwargs.setdefault("headers", {})
    if bucket == "s2" and _s2_key:
        hdrs["x-api-key"] = _s2_key
    hdrs.setdefault("User-Agent", UA)   # respect a caller-supplied UA (browser UA)
    kwargs.setdefault("timeout", TIMEOUT)
    kwargs.setdefault("allow_redirects", True)
    # TLS is verified unless PK_AGENT_INSECURE_SSL=1 (a failed handshake is swallowed by the except below).
    kwargs.setdefault("verify", tls.verify())

    resp = None
    attempts = _DOWNLOAD_RETRIES + 1
    for attempt in range(attempts):
        _wait(bucket, host)
        try:
            resp = requests.get(url, **kwargs)
        except requests.RequestException as exc:
            resp = None
            _note_transient(url, reason=f"no response ({type(exc).__name__})")
            if attempt + 1 < attempts and _host_open_until.get(host, 0.0) <= time.monotonic():
                time.sleep(_retry_delay(None, attempt))
                continue
            break
        final_url = getattr(resp, "url", None) or url
        if (resp.status_code == 403
                and (getattr(resp, "headers", None) or {}).get("cf-mitigated") == "challenge"):
            # Cloudflare's bot check: it will not clear in a cooldown, so retrying the host
            # this run only burns time (and trips the circuit for every other paper on it).
            # Park the host that ANSWERED, not the one asked: a doi.org link that redirects
            # to a Cloudflare-fronted publisher must not stop every other DOI resolution.
            final = urlparse(final_url).netloc.lower() or host
            _host_open_until[final] = float("inf")
            if not _cf_gated(final):
                _cf_mark(final)
            _gated_hits += 1
            _last_gated = final
            break
        if resp.status_code in _TRANSIENT_STATUS:
            # charge the host that answered: a publisher's 403 after a doi.org redirect
            # used to trip the doi.org circuit and pause every other DOI for a minute
            _note_transient(final_url, reason=f"HTTP {resp.status_code}",
                            retry_after=_retry_after_s(resp))
            if attempt + 1 < attempts and _host_open_until.get(host, 0.0) <= time.monotonic():
                time.sleep(_retry_delay(resp, attempt))
                continue
        else:
            _host_failures.pop(host, None)
            _host_trips.pop(host, None)
        break
    return resp


# ── PDF detection ─────────────────────────────────────────────────────────────

def _is_pdf(data: bytes) -> bool:
    return len(data) > 4 and data[:4] == b"%PDF"


# A PubMed hit for a conference abstract supplement resolves to the WHOLE proceedings
# volume (e.g. 'Abstracts of the XXV Congress of the ISTH', 997 pages) because the drug
# is named in one abstract among hundreds. Such a file is not an extractable paper: GROBID's
# pdfalto segfaults on it, and the pdfplumber fallback then exhausts host memory. Reject it
# at download time, where it costs one fetch instead of a dead pipeline run.
MAX_PDF_PAGES = int(os.environ.get("PK_MAX_PDF_PAGES", "100") or 100)

# The page count is only knowable after the whole file is in memory, which for a 997-page
# proceedings volume means transferring ~100 MB to learn we do not want it. Content-Length
# tells us the same thing for free, so the byte cap rejects the volume before the body is
# read; the page cap stays as the accurate check for whatever gets past it.
MAX_PDF_BYTES = int(os.environ.get("PK_MAX_PDF_BYTES", str(40 * 1024 * 1024)) or 0)


def _pdf_page_count(data: bytes) -> int:
    """Page count of an in-memory PDF, or -1 when it cannot be determined."""
    try:
        import fitz  # pymupdf: parses the page tree only, no rendering
        with fitz.open(stream=data, filetype="pdf") as doc:
            return doc.page_count
    except Exception:
        return -1


def _pmc_oa_pdf(pmcid: str) -> tuple[bytes, str] | None:
    """The article PDF from the PMC Open Access bucket (newest version), or None when the
    paper is not in the OA subset. Two requests: an S3 listing, then the file."""
    num = re.sub(r"\D", "", str(pmcid or ""))
    if not num:
        return None
    resp = _get(PMC_OA_BUCKET + "/", bucket="web",
                params={"list-type": "2", "prefix": f"PMC{num}."})
    if resp is None or not resp.ok:
        return None
    keys = re.findall(r"<Key>(PMC\d+\.(\d+)/PMC\d+\.\d+\.pdf)</Key>", resp.text or "")
    if not keys:
        return None
    key = max(keys, key=lambda k: int(k[1]))[0]
    url = f"{PMC_OA_BUCKET}/{key}"
    pdf = _pdf_from_url(url)
    return (pdf, url) if pdf else None


# Europe PMC's bulk PDF area: one zip per open-access article, a static file server (no API,
# no Cloudflare), directory PMCxxxx<ceil(PMCID/10,000)> — PMC7123456 → PMCxxxx713,
# PMC10234567 → PMCxxxx1024. Tried when NCBI's OA bucket has no PDF for the PMCID. It trails
# the newest articles (up to ~PMC13.3 M in October 2026).
EUROPEPMC_BULK_PDF = "https://ftp.ebi.ac.uk/pub/databases/pmc/pdf/OA/PMCxxxx{bucket:03d}/PMC{num}.zip"


def _pmc_bulk_zip_pdf(pmcid: str) -> tuple[bytes, str] | None:
    """The article PDF from Europe PMC's bulk OA zip, or None."""
    import io
    import zipfile
    num = re.sub(r"\D", "", str(pmcid or ""))
    if not num:
        return None
    url = EUROPEPMC_BULK_PDF.format(bucket=(int(num) + 9999) // 10000, num=num)
    resp = _get(url, bucket="web")
    if resp is None or not resp.ok or not resp.content:
        return None
    if 0 < MAX_PDF_BYTES < len(resp.content):
        return None
    try:
        with zipfile.ZipFile(io.BytesIO(resp.content)) as z:
            pdfs = sorted((i for i in z.infolist() if i.filename.lower().endswith(".pdf")),
                          key=lambda i: -i.file_size)      # the article, not a small supplement
            if not pdfs or (0 < MAX_PDF_BYTES < pdfs[0].file_size):
                return None
            data = z.read(pdfs[0])
    except (zipfile.BadZipFile, OSError):
        return None
    return (data, url) if _is_pdf(data) else None


def _pdf_from_url(url: str, bucket: str = "web") -> bytes | None:
    """Fetch a PDF, refusing anything over MAX_PDF_BYTES without transferring it.

    Every download strategy funnels through here, so the cap applies uniformly: a
    proceedings volume offered by three different OA indexes is rejected three times at
    the header, not downloaded three times and rejected after the fact. A PMC / Europe PMC
    article link (from Unpaywall, OpenAlex, S2 …) is served from the PMC OA bucket first.
    """
    m = _PMC_URL_RE.search(url or "")
    if m and not url.startswith(PMC_OA_BUCKET):
        got = _pmc_oa_pdf(m.group(1))
        if got:
            return got[0]
    resp = _get(url, bucket=bucket, stream=True)
    if resp is None or not resp.ok:
        return None
    try:
        declared = 0
        try:
            declared = int(resp.headers.get("Content-Length") or 0)
        except ValueError:
            declared = 0
        if 0 < MAX_PDF_BYTES < declared:
            print(f"  [oversize] {declared / 1e6:.0f} MB declared "
                  f"(> PK_MAX_PDF_BYTES={MAX_PDF_BYTES / 1e6:.0f} MB) — not fetched: "
                  f"{url[:90]}", flush=True)
            return None
        buf = bytearray()
        for chunk in resp.iter_content(65536):
            if not chunk:
                continue
            buf.extend(chunk)
            # A server that sends no Content-Length still cannot spend more than the cap.
            if 0 < MAX_PDF_BYTES < len(buf):
                print(f"  [oversize] exceeded PK_MAX_PDF_BYTES mid-transfer — aborted: "
                      f"{url[:90]}", flush=True)
                return None
            # _is_pdf needs more than 4 bytes to judge, so wait for 5 before deciding —
            # testing at exactly 4 makes it answer False for every real PDF.
            if len(buf) >= 5 and not _is_pdf(bytes(buf[:5])):
                return None          # HTML interstitial / error page: stop at once
        data = bytes(buf)
    except requests.RequestException as exc:
        _note_transient(url, reason=f"PDF download failed ({type(exc).__name__})")
        return None
    finally:
        resp.close()
    return data if _is_pdf(data) else None


def _extract_pdf_link(html: str, base_url: str = "") -> str | None:
    """
    Extract a PDF URL from an HTML page.
    Handles <embed src="...">, <iframe src="...">, href links,
    and onclick/JSON with escaped slashes (\\/).
    """
    from urllib.parse import urlparse

    for pattern in (
        # primary: <embed src="https://.../pdf/10.../doi.pdf">
        r'<embed[^>]+src=["\']([^"\']+\.pdf[^"\']*)["\']',
        # iframe: <iframe src="...">
        r'<iframe[^>]+src=["\']([^"\']+\.pdf[^"\']*)["\']',
        # onclick / location.href with escaped or plain URL containing .pdf
        r"location\.href\s*=\s*['\"]([^'\"]+\.pdf[^'\"]*)['\"]",
        # plain href to .pdf
        r'href=["\']([^"\']+\.pdf(?:\?[^"\']*)?)["\']',
        # href containing /pdf/ path segment
        r'href=["\']([^"\']+/pdf/[^"\']+)["\']',
        # JSON field
        r'"pdf_url"\s*:\s*"([^"]+)"',
    ):
        m = re.search(pattern, html, re.IGNORECASE)
        if m:
            url = m.group(1)
            # unescape JavaScript-escaped slashes (\/ → /)
            url = url.replace("\\/", "/")
            # resolve protocol-relative URLs (//host/path)
            if url.startswith("//"):
                scheme = urlparse(base_url).scheme or "https"
                url = f"{scheme}:{url}"
            # resolve root-relative URLs (/path)
            elif url.startswith("/") and base_url:
                p = urlparse(base_url)
                url = f"{p.scheme}://{p.netloc}{url}"
            return url
    return None


# ── Strategy 1: Semantic Scholar ──────────────────────────────────────────────

# Semantic Scholar's open-access links for a whole drug, fetched in ONE batch request. Without
# a key the API shares one public pool: probed 2026-09-29, two requests at 1 req/s were
# answered and every further one got 429. Two lookups per paper (PMID, then DOI) therefore
# tripped the circuit 70 times in one group (dg-D08A-1: 575 of 989 transient lines were S2).
# id → OA pdf url, "" when S2 knows the paper and has no OA copy (a definitive miss), "?" when
# S2 does not know that id (the paper's other id is then tried, as the per-paper path did).
_S2_BATCH = "https://api.semanticscholar.org/graph/v1/paper/batch"
_s2_cache: dict[str, str] = {}


def s2_prefetch(articles: list[dict]) -> int:
    """Look every article's PMID (else DOI) up in S2's batch endpoint, ≤500 ids a request;
    fills _s2_cache. Returns ids resolved. A failed batch leaves them uncached, and
    try_semantic_scholar falls back to per-paper requests for those."""
    ids = []
    for a in articles:
        pmid, doi = str(a.get("pmid") or "").strip(), str(a.get("doi") or "").strip()
        i = f"PMID:{pmid}" if pmid else (f"DOI:{doi}" if doi else None)
        if i and i not in _s2_cache and i not in ids:
            ids.append(i)
    got = _s2_batch(ids)
    # a PMID S2 does not know: its DOI, in a second batch
    retry = []
    for a in articles:
        pmid, doi = str(a.get("pmid") or "").strip(), str(a.get("doi") or "").strip()
        if pmid and doi and _s2_cache.get(f"PMID:{pmid}") == "?" and f"DOI:{doi}" not in _s2_cache:
            retry.append(f"DOI:{doi}")
    return got + (_s2_batch(retry) if retry else 0)


def _s2_batch(ids: list[str]) -> int:
    got = 0
    for k in range(0, len(ids), 500):
        chunk = ids[k:k + 500]
        hdrs = {"User-Agent": UA}
        if _s2_key:
            hdrs["x-api-key"] = _s2_key
        data = None
        for attempt in range(_DOWNLOAD_RETRIES + 2):
            _wait("s2")
            try:
                resp = requests.post(_S2_BATCH, params={"fields": "openAccessPdf,externalIds"},
                                     json={"ids": chunk}, headers=hdrs, timeout=60, verify=tls.verify())
            except requests.RequestException:
                resp = None
            if resp is not None and resp.ok:
                try:
                    data = resp.json()
                except ValueError:
                    data = None
                break
            # 400/404: S2 rejects ids it cannot parse ("No valid paper ids given" for a
            # one-DOI second batch) — an answer about those ids, not a busy server: they are
            # unknown, and asking again one by one would get the same reply
            if resp is not None and resp.status_code in (400, 404):
                data = [None] * len(chunk)
                break
            time.sleep(_retry_delay(resp, attempt + 1))
        if not isinstance(data, list):
            print(f"  [s2] batch lookup of {len(chunk)} paper(s) failed — per-paper requests "
                  f"as fallback", flush=True)
            continue
        for i, rec in zip(chunk, data):
            _s2_cache[i] = "\n".join(_s2_candidates(rec)) if isinstance(rec, dict) else "?"
            got += 1
    return got


def _s2_candidates(rec: dict) -> list[str]:
    """PDF candidates from one S2 paper record, best first: the PMC Open Access copy when S2
    knows a PubMed Central id (served from the OA bucket, no publisher in the way), then S2's
    openAccessPdf url — which is often only a doi.org link to a publisher landing page, and
    many of those are behind a Cloudflare bot check now."""
    out = []
    pmc = str(((rec.get("externalIds") or {}).get("PubMedCentral")) or "").strip()
    if pmc:
        num = re.sub(r"\D", "", pmc)
        out.append(f"https://www.ncbi.nlm.nih.gov/pmc/articles/PMC{num}/")
    url = str(((rec.get("openAccessPdf") or {}).get("url")) or "").strip()
    if url and url not in out:
        out.append(url)
    return out


def try_semantic_scholar(pmid: str, doi: str) -> tuple[bytes, str] | None:
    """Query Semantic Scholar for an open-access PDF. Returns (pdf, source_url)."""
    for paper_id in filter(None, [
        f"PMID:{pmid}" if pmid else None,
        f"DOI:{doi}"   if doi  else None,
    ]):
        if paper_id in _s2_cache:                   # the drug's batch lookup answered it
            cached = _s2_cache[paper_id]
            if cached == "?":
                continue                            # S2 does not know this id: the other one
            if not cached:
                return None                         # S2 has the paper and no OA copy
            for pdf_url in cached.split("\n"):
                pdf = _pdf_from_url(pdf_url)
                if pdf:
                    return (pdf, pdf_url)
            return None
        resp = _get(f"{S2_URL}/{paper_id}", bucket="s2",
                    params={"fields": "openAccessPdf,externalIds"})
        if not resp or not resp.ok:
            continue
        for pdf_url in _s2_candidates(resp.json() or {}):
            pdf = _pdf_from_url(pdf_url)
            if pdf:
                return (pdf, pdf_url)
    return None


# ── Strategy 2: Unpaywall (open access) ───────────────────────────────────────

def try_unpaywall(doi: str) -> tuple[bytes, str] | None:
    """Resolve an open-access PDF for *doi* via Unpaywall. Returns (pdf, source_url).

    Unpaywall aggregates legal OA copies (publisher + repository). We try the
    best OA location's PDF link first, then any other OA location offering a PDF.
    """
    if not doi:
        return None
    resp = _get(UNPAYWALL_URL.format(doi=doi), bucket="web",
                params={"email": _CONTACT_EMAIL})
    if not resp or not resp.ok:
        return None
    try:
        data = resp.json()
    except ValueError:
        return None

    locations = []
    best = data.get("best_oa_location")
    if best:
        locations.append(best)
    locations.extend(data.get("oa_locations") or [])

    for loc in locations:
        for url in (loc.get("url_for_pdf"), loc.get("url")):
            if not url:
                continue
            pdf = _pdf_from_url(url)
            if pdf:
                return (pdf, url)
    return None


# ── Strategy 3: Europe PMC (open access full text) ────────────────────────────

# Europe PMC core records for a whole drug, fetched in a few batch requests. One lookup per
# paper sent hundreds of searches to www.ebi.ac.uk per drug, each paced at 1 s; the API
# answered with 503s, the circuit paused the host, and 5,104 papers in one night's dg logs
# lost their Europe PMC route that way. One searchPOST answers 200 ids in ~1 s (100 ketamine
# PMIDs: 52 with a PMCID, 36 open access). Key "PMID:<id>" / "DOI:<lowercased doi>" → the
# core record, or None when Europe PMC was asked and does not have it (a definitive miss —
# no per-paper request follows). An id missing from the cache was never asked (batch failed).
_epmc_cache: dict[str, dict | None] = {}
_EPMC_CHUNK = 200


def _epmc_post(query: str) -> list[dict] | None:
    """All core records matching *query* (searchPOST, cursor-paged), or None on failure."""
    out: list[dict] = []
    cursor = "*"
    while True:
        data = None
        for attempt in range(_DOWNLOAD_RETRIES + 2):
            _wait("web", "www.ebi.ac.uk")
            try:
                resp = requests.post(EUROPEPMC_SEARCH_POST, timeout=60, verify=tls.verify(),
                                     headers={"User-Agent": UA},
                                     data={"query": query, "format": "json", "resultType": "core",
                                           "pageSize": 1000, "cursorMark": cursor})
            except requests.RequestException:
                resp = None
            if resp is not None and resp.ok:
                try:
                    data = resp.json()
                except ValueError:
                    data = None
                break
            time.sleep(_retry_delay(resp, attempt))
        if data is None:
            return None
        res = (data.get("resultList") or {}).get("result") or []
        out.extend(res)
        nxt = data.get("nextCursorMark")
        if not res or not nxt or nxt == cursor or len(out) >= int(data.get("hitCount") or 0):
            return out
        cursor = nxt


def epmc_prefetch(articles: list[dict]) -> int:
    """Look every article up in Europe PMC by PMID (else DOI), ≤200 ids per searchPOST;
    fills _epmc_cache. Returns ids answered. A failed batch leaves its ids uncached, and
    _europepmc_core falls back to the per-paper request for those."""
    pmids, dois = [], []
    for a in articles:
        pmid, doi = str(a.get("pmid") or "").strip(), str(a.get("doi") or "").strip().lower()
        if pmid and pmid.isdigit():
            if f"PMID:{pmid}" not in _epmc_cache and pmid not in pmids:
                pmids.append(pmid)
        elif doi and f"DOI:{doi}" not in _epmc_cache and doi not in dois and '"' not in doi:
            dois.append(doi)
    got = 0
    for k in range(0, len(pmids), _EPMC_CHUNK):
        chunk = pmids[k:k + _EPMC_CHUNK]
        res = _epmc_post("EXT_ID:(" + " OR ".join(chunk) + ") AND SRC:MED")
        if res is None:
            continue
        found = {str(r.get("pmid") or ""): r for r in res}
        for pm in chunk:
            _epmc_cache[f"PMID:{pm}"] = found.get(pm)
        got += len(chunk)
    for k in range(0, len(dois), _EPMC_CHUNK):
        chunk = dois[k:k + _EPMC_CHUNK]
        res = _epmc_post("DOI:(" + " OR ".join(f'"{d}"' for d in chunk) + ")")
        if res is None:
            continue
        found = {str(r.get("doi") or "").lower(): r for r in res}
        for d in chunk:
            _epmc_cache[f"DOI:{d}"] = found.get(d)
        got += len(chunk)
    return got


def _europepmc_core(pmid: str, doi: str) -> dict | None:
    """Look one article up in Europe PMC (by PMID, else DOI) and return its `core`
    record (carries pmcid, isOpenAccess, hasSuppl, …), or None. The drug's batch lookup
    (epmc_prefetch) answers first; only an id it never asked goes out on its own."""
    key = f"PMID:{pmid}" if pmid else (f"DOI:{doi.strip().lower()}" if doi else "")
    if key and key in _epmc_cache:
        return _epmc_cache[key]
    if pmid:
        query = f"EXT_ID:{pmid} AND SRC:MED"
    elif doi:
        query = f'DOI:"{doi}"'
    else:
        return None
    resp = _get(EUROPEPMC_SEARCH, bucket="web",
                params={"query": query, "format": "json", "pageSize": 1,
                        "resultType": "core"})
    if not resp or not resp.ok:
        return None
    try:
        results = (resp.json().get("resultList") or {}).get("result") or []
    except ValueError:
        return None
    return results[0] if results else None


def try_europepmc(pmid: str, doi: str) -> tuple[bytes, str] | None:
    """Fetch an OA full-text PDF from Europe PMC. Returns (pdf, source_url).

    Looks the article up by PMID (or DOI), and if Europe PMC marks it open access
    and has a PMCID, downloads the PMC full-text PDF.
    """
    rec = _europepmc_core(pmid, doi)
    if not rec:
        return None
    if str(rec.get("isOpenAccess", "")).upper() != "Y":
        return None
    pmcid = (rec.get("pmcid") or "").strip()
    if not pmcid:
        return None

    got = _pmc_oa_pdf(pmcid)          # the OA bucket: no Cloudflare in the way
    if got:
        return got
    got = _pmc_bulk_zip_pdf(pmcid)    # Europe PMC's bulk zip: a static file, no Cloudflare
    if got:
        return got
    pdf_url = EUROPEPMC_PDF.format(pmcid=pmcid)
    pdf = _pdf_from_url(pdf_url)
    return (pdf, pdf_url) if pdf else None


# ── Supplementary material (Europe PMC; PK tables often live here) ────────────

def try_supplementary(pmid: str, doi: str, *, core: dict | None = None
                      ) -> tuple[bytes, str] | None:
    """Fetch the OA supplementary-files ZIP for an article from Europe PMC.

    popPK parameter tables (CL/V/Q/ka estimates) are frequently in the SI rather than
    the main text. Returns (zip_bytes, source_url) or None. *core* lets the caller pass
    an already-fetched Europe PMC core record to avoid a duplicate lookup.
    """
    rec = core if core is not None else _europepmc_core(pmid, doi)
    if not rec:
        return None
    if str(rec.get("hasSuppl", "")).upper() != "Y":
        return None
    pmcid = (rec.get("pmcid") or "").strip()
    if not pmcid:
        return None

    url = EUROPEPMC_SUPPL.format(pmcid=pmcid)
    resp = _get(url, bucket="web")
    if not resp or not resp.ok:
        return None
    data = resp.content
    # Europe PMC returns a ZIP (PK\x03\x04) of the supplementary files.
    if len(data) > 4 and data[:2] == b"PK":
        return (data, url)
    return None


# ── Strategy 4: OpenAlex (open access) ────────────────────────────────────────

def try_openalex(pmid: str, doi: str) -> tuple[bytes, str] | None:
    """Resolve an OA PDF via OpenAlex. Returns (pdf, source_url).

    Tries the work's best OA location, then its primary location, then any
    location exposing a direct pdf_url.
    """
    for idkind, ident in filter(lambda x: x[1], [("doi", doi), ("pmid", pmid)]):
        resp = _get(OPENALEX_URL.format(idkind=idkind, id=ident), bucket="web",
                    params={"mailto": _CONTACT_EMAIL})
        if not resp or not resp.ok:
            continue
        try:
            data = resp.json()
        except ValueError:
            continue

        seen: set[str] = set()
        candidates = [data.get("best_oa_location"), data.get("primary_location")]
        candidates.extend(data.get("locations") or [])
        for loc in candidates:
            if not loc:
                continue
            url = loc.get("pdf_url")
            if not url or url in seen:
                continue
            seen.add(url)
            pdf = _pdf_from_url(url)
            if pdf:
                return (pdf, url)
    return None


# ── Strategy 5: CORE (open-access aggregator; opt-in via CORE_API_KEY) ────────

def try_core(doi: str) -> tuple[bytes, str] | None:
    """Resolve an OA PDF via CORE (core.ac.uk). Returns (pdf, source_url).
    Needs CORE_API_KEY. Searches works by DOI and downloads the first result that
    exposes a downloadUrl serving a real PDF."""
    if not doi or not _CORE_KEY:
        return None
    resp = _get(CORE_URL, bucket="web",
                params={"q": f'doi:"{doi}"', "limit": 5},
                headers={"Authorization": f"Bearer {_CORE_KEY}"})
    if not resp or not resp.ok:
        return None
    try:
        results = resp.json().get("results") or []
    except ValueError:
        return None
    for work in results:
        url = work.get("downloadUrl")
        if not url:
            continue
        pdf = _pdf_from_url(url)
        if pdf:
            return (pdf, url)
    return None


# ── Strategy 6: publisher-direct via institutional IP (opt-in; subscription) ──

def _get_browser(url: str) -> requests.Response | None:
    return _get(url, bucket="web", headers={"User-Agent": BROWSER_UA})


# Junk PDFs commonly linked on publisher landing pages (marketing banners, covers,
# tables-of-contents) — never the article itself.
_PDF_JUNK_MARKERS = ("pb-assets", "/asset", "wechat", "banner", "advert", "cover",
                     "/toc", "flyer", "promo")


def _pdf_link_is_article(url: str, doi: str) -> bool:
    """A scraped PDF link is trusted only when it looks like the article's own PDF:
    it carries the DOI (or its suffix) in the path and hits no known junk marker.
    Guards against grabbing a publisher's promo/cover PDF from the landing page."""
    u = url.lower()
    if any(j in u for j in _PDF_JUNK_MARKERS):
        return False
    suffix = doi.split("/", 1)[-1].lower()
    return doi.lower() in u or (len(suffix) >= 6 and suffix in u)


def try_publisher_direct(doi: str) -> tuple[bytes, str] | None:
    """Fetch the publisher's own PDF for *doi* (Wiley/Springer/T&F/SAGE templates,
    else a DOI-landing-page scrape).  Works only from a host inside the institution's
    subscription; gated by PUBLISHER_DIRECT.  Returns (pdf, source_url)."""
    if not doi or not PUBLISHER_DIRECT:
        return None
    registrant = doi.split("/", 1)[0]                       # e.g. "10.1002"
    urls = [t.format(doi=doi) for t in _PUBLISHER_TEMPLATES.get(registrant, [])]
    if not urls:                                            # unknown publisher → scrape landing page
        urls = [f"https://doi.org/{doi}"]
    for url in urls:
        resp = _get_browser(url)
        if not resp or not resp.ok:
            continue
        if _is_pdf(resp.content):
            return (resp.content, url)
        if "html" in resp.headers.get("Content-Type", "").lower():
            link = _extract_pdf_link(resp.text, str(resp.url))
            # Only trust a scraped link that is plausibly THIS article's PDF (guards
            # against promo/cover PDFs the publisher links on the landing page).
            if link and _pdf_link_is_article(link, doi):
                r2 = _get_browser(link)
                if r2 is not None and r2.ok and _is_pdf(r2.content):
                    return (r2.content, link)
    return None


# ── Strategy 7: fallback resolver (last resort; opt-in via env) ───────────────

def try_fallback(doi: str) -> tuple[bytes, str] | None:
    """
    Try the optional fallback resolver at FALLBACK_DOWNLOAD_URL/{doi}.
    Returns (pdf, source_url), or None when FALLBACK_DOWNLOAD_URL is unset or the
    lookup fails. The resolver may return the PDF directly or an HTML page with the
    PDF inside an <embed>/<iframe>/href; in the latter case we extract the URL and
    fetch the PDF directly.
    """
    if not doi or not FALLBACK_DOWNLOAD_URL:
        return None
    url = f"{FALLBACK_DOWNLOAD_URL}/{doi}"
    resp = _get(url, bucket="web")
    if not resp or not resp.ok:
        return None
    if _is_pdf(resp.content):
        return (resp.content, url)
    if "html" in resp.headers.get("Content-Type", "").lower():
        pdf_url = _extract_pdf_link(resp.text, url)
        if pdf_url:
            pdf = _pdf_from_url(pdf_url)
            if pdf:
                return (pdf, pdf_url)
    return None


# ── Filename helpers ──────────────────────────────────────────────────────────

def _stem(authors: str, year: str) -> str:
    first = (authors or "unknown").split(";")[0].strip().split()[0]
    first = re.sub(r"[^\w-]", "", first) or "unknown"
    year  = re.sub(r"\D", "", str(year)) or "0000"
    return f"{first}_{year}"


def _find_existing_article(papers_dir: Path, pmid: str, doi: str
                           ) -> tuple[Path, Path | None] | None:
    """
    Scan all *_metadata.yaml files in papers_dir and return
    (meta_path, pdf_path_or_None) for the record matching this PMID/DOI.
    Returns None when no identifiers are provided or no match is found.
    """
    if not pmid and not doi:
        return None
    for meta_path in sorted(papers_dir.glob("*_metadata.yaml")):
        try:
            m = yaml.safe_load(meta_path.read_text(encoding="utf-8")) or {}
        except Exception:
            continue
        if (pmid and pmid == str(m.get("pmid", "")).strip()) or \
           (doi  and doi  == (m.get("doi") or "").strip()):
            if meta_path.stem.endswith("_metadata"):
                pdf_stem = meta_path.stem[:-len("_metadata")]
                pdf = meta_path.parent / f"{pdf_stem}.pdf"
                return meta_path, (pdf if pdf.exists() else None)
    return None


def _assign_slot(papers_dir: Path, stem: str, pmid: str, doi: str
                 ) -> tuple[Path, Path]:
    """
    Return (pdf_path, meta_path) for the first slot that is either completely
    free or already owned by this article (same PMID/DOI).  Slots occupied by
    an existing PDF or by a different article's metadata-only file are skipped.
    """
    # Case-insensitively: 'de Boer' and 'De Vries' both give a de_/De_ stem, and on a
    # case-insensitive filesystem (a shared folder the knowledgebase may live on) de_1991.pdf and
    # De_1991.pdf are ONE file — the second paper silently overwrote the first. A slot whose
    # name exists in another case belongs to another paper.
    other_case = {p.name.lower(): p.name for p in papers_dir.iterdir()} if papers_dir.is_dir() else {}
    def _taken(name: str) -> bool:
        return name.lower() in other_case and other_case[name.lower()] != name
    for cs in [stem] + [f"{stem}_{i}" for i in range(2, 10001)]:
        pdf  = papers_dir / f"{cs}.pdf"
        meta = papers_dir / f"{cs}_metadata.yaml"
        if _taken(pdf.name) or _taken(meta.name):
            continue  # the same slot in another case: another article's
        if pdf.exists():
            continue  # slot taken by an existing PDF
        if not meta.exists():
            return pdf, meta  # completely free slot
        # Metadata-only file present — check whether it belongs to this article
        try:
            m = yaml.safe_load(meta.read_text(encoding="utf-8")) or {}
            m_pmid = str(m.get("pmid", "")).strip()
            m_doi  = (m.get("doi") or "").strip()
            if (pmid and pmid == m_pmid) or (doi and doi == m_doi):
                return pdf, meta  # our own slot
        except Exception:
            pass
        # Another article's slot — keep looking
    raise RuntimeError(f"No available file slot for stem {stem!r}")


# ── Content deduplication ─────────────────────────────────────────────────────

def _pdf_digest(data: bytes) -> str:
    import hashlib
    return hashlib.md5(data).hexdigest()


def _find_duplicate_pdf(papers_dir: Path, stem: str, pdf_bytes: bytes) -> Path | None:
    """A PDF byte-identical to *pdf_bytes* already on disk under the same {author}_{year}
    stem family (the base stem or a _N sibling). This is typically a manually-placed
    {author}_{year}.pdf that carries NO metadata, so _find_existing_article can't recognise
    it by PMID/DOI and _assign_slot would otherwise write a byte-for-byte {stem}_N duplicate
    (the Schober_1978 / Schober_1978_2 case). Returns the existing file's path, or None.

    Scan is scoped to the stem family because _assign_slot only ever numbers within it, so a
    duplicate can only land there — no need to hash every PDF in the directory."""
    n = len(pdf_bytes)
    if n == 0:
        return None
    target = _pdf_digest(pdf_bytes)
    for cand in [papers_dir / f"{stem}.pdf", *sorted(papers_dir.glob(f"{stem}_*.pdf"))]:
        try:
            if cand.is_file() and cand.stat().st_size == n \
               and _pdf_digest(cand.read_bytes()) == target:
                return cand
        except OSError:
            continue
    return None


def _own_extracted(extracted_dir: Path, stem: str, all_stems: set) -> list:
    """Extracted artifacts that belong to *stem* — files under extracted/ matching
    '{stem}_*'. Attribution is by LONGEST stem prefix so a sibling's files are not stolen:
    'Schober_1978_2_table_1.json' matches both 'Schober_1978_' and 'Schober_1978_2_', and is
    correctly attributed to the longer 'Schober_1978_2', not to 'Schober_1978'."""
    if not extracted_dir.is_dir():
        return []
    out = []
    for f in extracted_dir.glob(f"{stem}_*"):
        owner = max((t for t in all_stems if f.name.startswith(f"{t}_")),
                    key=len, default=stem)
        if owner == stem:
            out.append(f)
    return out


def _stem_state_score(papers_dir: Path, stem: str, all_stems: set) -> tuple:
    """Rank how much pipeline state a stem carries, to pick the CANONICAL member of a set of
    byte-identical PDFs. Prefers (1) a stem with metadata, (2) more OWN extracted artifacts,
    (3) an abstract, (4) the shorter/base name (no _N suffix). Higher tuple sorts first."""
    has_meta = (papers_dir / f"{stem}_metadata.yaml").exists()
    n_extracted = len(_own_extracted(papers_dir.parent / "extracted", stem, all_stems))
    has_abstract = (papers_dir / f"{stem}_abstract.txt").exists()
    return (has_meta, n_extracted, has_abstract, -len(stem))


def dedup_drug(papers_dir: Path, dry_run: bool = False) -> dict:
    """Collapse byte-identical duplicate PDFs in a papers/ dir — e.g. a manual
    {author}_{year}.pdf plus a pipeline-fetched {author}_{year}_2.pdf of the SAME bytes.

    Groups PDFs by content hash; within each duplicate group keeps the canonical stem
    (_stem_state_score — the one carrying the most pipeline state) and fully removes each
    redundant member: its PDF, _metadata.yaml, _abstract.txt, AND its OWN extracted artifacts
    (attributed by longest-prefix so a kept sibling's files are never touched). Returns
    {"groups","removed_pdf","removed_meta","removed_extracted","kept"}."""
    import collections
    if not papers_dir.is_dir():
        return {}
    by_hash: dict[str, list[str]] = collections.defaultdict(list)
    for pdf in sorted(papers_dir.glob("*.pdf")):
        try:
            by_hash[_pdf_digest(pdf.read_bytes())].append(pdf.stem)
        except OSError:
            continue

    all_stems = {p.stem for p in papers_dir.glob("*.pdf")}
    extracted = papers_dir.parent / "extracted"
    groups = removed_pdf = removed_meta = removed_extracted = kept = 0
    for _h, stems in by_hash.items():
        if len(stems) < 2:
            continue
        groups += 1
        keep = max(stems, key=lambda s: _stem_state_score(papers_dir, s, all_stems))
        kept += 1
        for s in stems:
            if s == keep:
                continue
            own = _own_extracted(extracted, s, all_stems)
            for suffix in (".pdf", "_metadata.yaml", "_abstract.txt"):
                f = papers_dir / f"{s}{suffix}"
                if f.exists():
                    if not dry_run:
                        f.unlink()
                    if suffix == ".pdf":
                        removed_pdf += 1
                    elif suffix == "_metadata.yaml":
                        removed_meta += 1
            for f in own:
                if not dry_run:
                    f.unlink()
                removed_extracted += 1
            action = "would remove" if dry_run else "removed"
            print(f"  [dedup] {action} duplicate '{s}' (identical to kept '{keep}'): "
                  f"PDF + {len(own)} extracted artifact(s)", flush=True)
    return {"groups": groups, "removed_pdf": removed_pdf, "removed_meta": removed_meta,
            "removed_extracted": removed_extracted, "kept": kept}


# ── Metadata writer ───────────────────────────────────────────────────────────

def _write_metadata(meta_path: Path, article: dict,
                    pdf_source: str, pdf_url: str, force: bool,
                    failed_sources: list[str] | None = None,
                    oversize_pages: int = 0) -> None:
    """
    Write (or overwrite if force) a _metadata.yaml file for one article.
    Always called — whether a PDF was obtained or not.
    pdf_source: 'semantic_scholar' | 'fallback' | 'none'
    pdf_url:    actual URL the PDF was fetched from, or ''
    failed_sources: source labels that were tried and returned no PDF for this
        article.  Persisted only on metadata-only (pdf_source='none') records so a
        later run skips those sources unless a new one is added (or --force). Cleared
        once a PDF is obtained.
    """
    if meta_path.exists() and not force:
        return

    journal = (article.get("journal") or "").strip()
    vol     = (article.get("volume") or "").strip()
    issue   = (article.get("issue") or "").strip()
    pages   = (article.get("pages") or "").strip()
    if vol:   journal += f" {vol}"
    if issue: journal += f"({issue})"
    if pages: journal += f":{pages}"

    pmid = str(article.get("pmid", "")).strip()
    record = {
        "title":       (article.get("title") or "").strip(),
        "authors":     (article.get("authors") or "").strip(),
        "journal":     journal,
        "year":        str(article.get("year") or "").strip(),
        "doi":         (article.get("doi") or "").strip(),
        "pmid":        pmid,
        "pubmed_url":  f"https://pubmed.ncbi.nlm.nih.gov/{pmid}" if pmid else "",
        "abstract":    (article.get("abstract") or "").strip(),
        "pdf_source":  pdf_source,
        "pdf_url":     pdf_url,
        "downloaded_at": (
            __import__("datetime").datetime.now(
                __import__("datetime").timezone.utc
            ).isoformat()
            if pdf_source != "none" else ""
        ),
        # Only meaningful while no PDF is held: which sources have already been tried
        # and failed (so a re-run skips them). Dropped once a PDF is obtained.
        "failed_sources": (sorted(set(failed_sources))
                           if pdf_source == "none" and failed_sources else []),
        # When those sources last answered "no PDF" — _failures_expired() retries a recent
        # paper's sources once an embargo may have lifted.
        "failed_checked_at": (
            __import__("datetime").datetime.now(__import__("datetime").timezone.utc).isoformat()
            if pdf_source == "none" and failed_sources else ""),
        # Set once a source returned a document too large to be a paper. It is a property of
        # the DOCUMENT, so it makes every source unusable for this article, and later runs
        # skip the fetch entirely instead of rediscovering it.
        "oversize_pages": (oversize_pages
                           if pdf_source == "none" and oversize_pages > 0 else 0),
    }
    # Drop empty strings / empty lists to keep the file tidy
    record = {k: v for k, v in record.items() if v != "" and v != [] and v != 0}
    with open(meta_path, "w", encoding="utf-8") as f:
        yaml.dump(record, f, allow_unicode=True, sort_keys=False,
                  default_flow_style=False)


# A remembered "no PDF" answer is final for an old paper, but a recent one is often under a
# publisher embargo (PMC / Europe PMC release 6–12 months after publication; Unpaywall and
# OpenAlex pick up the OA copy then). Such a paper's failed sources are retried once they are
# older than PK_FAILED_RECHECK_DAYS, and only while the paper is at most PK_FAILED_RECHECK_YEARS
# old — after that the answer rarely changes and the retry is wasted requests.
_FAILED_RECHECK_DAYS = float(os.environ.get("PK_FAILED_RECHECK_DAYS", "90") or 90)
_FAILED_RECHECK_YEARS = int(os.environ.get("PK_FAILED_RECHECK_YEARS", "3") or 3)


def _failures_expired(meta: dict, meta_path: Path) -> bool:
    from datetime import datetime, timezone
    now = datetime.now(timezone.utc)
    try:
        year = int(str(meta.get("year") or "0")[:4])
    except ValueError:
        year = 0
    if not year or now.year - year > _FAILED_RECHECK_YEARS:
        return False
    when = None
    try:
        when = datetime.fromisoformat(str(meta.get("failed_checked_at")))
    except (TypeError, ValueError):
        try:
            when = datetime.fromtimestamp(meta_path.stat().st_mtime, timezone.utc)
        except OSError:
            return False
    if when.tzinfo is None:
        when = when.replace(tzinfo=timezone.utc)
    return (now - when).days >= _FAILED_RECHECK_DAYS


# ── Supplementary-material saving ─────────────────────────────────────────────

_fetch_suppl: bool = True   # toggled off by download(supplement=False) / --no-supplement


# papers/{stem}_supplement.zip.pruned: left by prune_kb in place of an archive it verified
# against its directory and deleted. Beside the directory, not in it: locate hands every file
# in the directory to the scholar, so a marker there would change its input.
SUPPL_ZIP_PRUNED = ".pruned"


def _save_supplementary(papers_dir: Path, base_stem: str, pmid: str, doi: str,
                        force: bool) -> int:
    """Download an article's OA supplementary ZIP (Europe PMC) and extract it next to
    the paper as {base_stem}_supplement/ (with the raw {base_stem}_supplement.zip).

    PK parameter tables often live in the SI. Idempotent: skips when the ZIP is
    already present unless *force*. Returns the number of files extracted (0 = none/no SI).
    """
    if not _fetch_suppl or (not pmid and not doi):
        return 0
    if base_stem in pruned_stems(papers_dir):      # pruned as irrelevant: never re-fetched
        return 0
    zip_path = papers_dir / f"{base_stem}_supplement.zip"
    out_dir = papers_dir / f"{base_stem}_supplement"
    if zip_path.exists() and not force:
        return 0
    # prune_kb --tier 1 deletes the archive once its directory holds every member and leaves
    # {zip}.pruned. Without that check, every pruned archive was downloaded again by the next
    # --refresh-papers run. A directory alone is not proof: a Zenodo code drop
    # (fetch_zenodo_for_stem) writes into the same directory.
    if not force and zip_path.with_name(zip_path.name + SUPPL_ZIP_PRUNED).is_file():
        return 0

    result = try_supplementary(pmid, doi)
    if result is None:
        return 0
    data, url = result
    zip_path.write_bytes(data)

    import io, zipfile
    n = 0
    try:
        with zipfile.ZipFile(io.BytesIO(data)) as zf:
            out_dir.mkdir(parents=True, exist_ok=True)
            for name in zf.namelist():
                if name.endswith("/"):
                    continue
                safe = Path(name).name                    # flatten; avoid path traversal
                if not safe:
                    continue
                blob = zf.read(name)
                # Same page cap as the article path: an SI PDF can also be book-length
                # (a whole trial protocol or appendix volume), and it reaches the same
                # readers, so it must not be written either.
                if _is_pdf(blob):
                    npages = _pdf_page_count(blob)
                    if 0 < MAX_PDF_PAGES < npages:
                        print(f"      [suppl] {safe}: {npages}-page PDF "
                              f"(> PK_MAX_PDF_PAGES={MAX_PDF_PAGES}) — not saved", flush=True)
                        continue
                (out_dir / safe).write_bytes(blob)
                n += 1
    except zipfile.BadZipFile:
        return 0
    print(f"      [suppl] {n} file(s) from {url}", flush=True)
    return n


# ── Zenodo model-code fetching ────────────────────────────────────────────────
# A paper's data-availability statement often names a Zenodo deposit holding the NONMEM control
# streams / R scripts / datasets that back the published popPK model. Those files are exactly
# what the scholarv2 control_stream extractor consumes, so when a Zenodo record id is found in a
# paper's text its files are downloaded into papers/{stem}_supplement/ (the same directory
# _save_supplementary uses) and the existing NONMEM path picks them up with no further change.

ZENODO_API = "https://zenodo.org/api/records/{rid}"
# A Zenodo DOI ('10.5281/zenodo.NNNN', anywhere — incl. inside a doi.org/zenodo.org URL) or a
# record URL ('zenodo.org/record[s]/NNNN'). Both yield the numeric record id.
_ZENODO_RE = re.compile(r"10\.5281/zenodo\.(\d+)|zenodo\.org/records?/(\d+)", re.IGNORECASE)
_ZENODO_MAX_FILE_BYTES = 50 * 1024 * 1024        # cap per file so a raw-data blob can't run away
_ZENODO_MAX_TOTAL_BYTES = 200 * 1024 * 1024      # cap per record
# Pull model code + the tabular data/scripts around it; skip large binaries the extractors can't read.
_ZENODO_KEEP_EXT = {".mod", ".ctl", ".lst", ".res", ".nm", ".nmctl", ".txt", ".csv", ".tab",
                    ".r", ".rmd", ".do", ".m", ".dat", ".xpt", ".yaml", ".yml", ".json",
                    ".xlsx", ".xls", ".docx", ".pdf", ".zip"}


def _zenodo_record_id(text: str) -> str | None:
    """First Zenodo record/deposit id mentioned in *text* (from a DOI or a zenodo.org URL)."""
    m = _ZENODO_RE.search(text or "")
    return (m.group(1) or m.group(2)) if m else None


def _zenodo_files(rid: str) -> list[tuple[str, str, int]]:
    """(filename, download_url, size) for every file of a Zenodo record, or [] on failure.
    A concept DOI resolves to the latest version's files via the same endpoint."""
    resp = _get(ZENODO_API.format(rid=rid), bucket="web")
    if resp is None or resp.status_code != 200:
        return []
    try:
        rec = resp.json()
    except ValueError:
        return []
    out = []
    for f in rec.get("files", []) or []:
        key = f.get("key") or f.get("filename") or ""
        link = ((f.get("links") or {}).get("self") or (f.get("links") or {}).get("download") or "")
        if key and link:
            out.append((Path(key).name, link, int(f.get("size") or 0)))
    return out


def fetch_zenodo_for_stem(drug_dir: Path, stem: str, force: bool = False) -> int:
    """Scan a paper's available text (extracted full text / supplement text, then its abstract)
    for a Zenodo record id; if found, download that record's model-code/data files into
    papers/{stem}_supplement/ so the control_stream extractor can use them. Idempotent via a
    papers/{stem}_supplement/.zenodo_{rid} marker (a run won't re-hit the API). Returns files
    downloaded."""
    papers, extracted = drug_dir / "papers", drug_dir / "extracted"
    text = ""
    for p in (extracted / f"{stem}_extracted.txt", extracted / f"{stem}_supplement.txt"):
        if p.is_file():
            text += "\n" + p.read_text(encoding="utf-8", errors="ignore")
    meta = papers / f"{stem}_metadata.yaml"
    if meta.is_file():
        try:
            text += "\n" + str((yaml.safe_load(meta.read_text(encoding="utf-8")) or {}).get("abstract", ""))
        except yaml.YAMLError:
            pass
    if stem in pruned_stems(papers):
        return 0
    rid = _zenodo_record_id(text)
    if not rid:
        return 0
    out_dir = papers / f"{stem}_supplement"
    marker = out_dir / f".zenodo_{rid}"
    if marker.exists() and not force:
        return 0
    files = _zenodo_files(rid)
    out_dir.mkdir(parents=True, exist_ok=True)
    total = n = 0
    for name, url, size in files:
        if Path(name).suffix.lower() not in _ZENODO_KEEP_EXT:
            continue
        if size and size > _ZENODO_MAX_FILE_BYTES:
            continue
        if total + (size or 0) > _ZENODO_MAX_TOTAL_BYTES:
            break
        dest = out_dir / name
        if dest.exists() and not force:
            continue
        resp = _get(url, bucket="web", timeout=60)
        if resp is None or resp.status_code != 200:
            continue
        dest.write_bytes(resp.content)
        total += len(resp.content); n += 1
    marker.write_text("", encoding="utf-8")     # scanned this record — don't re-hit the API
    if n:
        print(f"      [zenodo] {stem}: {n} file(s) from zenodo record {rid} → {out_dir.name}/",
              flush=True)
    return n


def fetch_zenodo_drug(drug_dir: Path, force: bool = False) -> dict:
    """Fetch Zenodo-linked model code/data for every paper of a drug whose text references a
    Zenodo record. Returns {'papers_with_zenodo', 'files'}."""
    papers = drug_dir / "papers"
    if not papers.is_dir():
        return {}
    stems = {p.stem for p in papers.glob("*.pdf")}
    stems |= {mp.name[:-len("_metadata.yaml")] for mp in papers.glob("*_metadata.yaml")}
    hits = files = 0
    for stem in sorted(stems):
        got = fetch_zenodo_for_stem(drug_dir, stem, force=force)
        if got:
            hits += 1
            files += got
    return {"papers_with_zenodo": hits, "files": files}


# ── Per-article processing ────────────────────────────────────────────────────

def process_article(article: dict, papers_dir: Path, force: bool,
                    skip_stems: set | None = None, skip_known: bool = False,
                    redownload_pdf: bool = False, triage_skip: dict | None = None) -> str:
    """
    Returns: 'pdf_s2' | … | 'metadata' | 'skipped' | 'skipped_irrelevant'
             | 'skipped_exhausted' | 'skipped_oversize' | 'skipped_proceedings' | 'no_content'

    'skipped_exhausted': a metadata-only record already lists every available source
    in failed_sources, so there is nothing new to try (use --force to retry all).

    Articles are identified by PMID/DOI so that two papers by the same first
    author in the same year (e.g. a PK study and a PGx study) each get their
    own slot and are never mistakenly skipped because of a stem collision.

    *skip_stems*: paper stems a previous run scored popPK-IRRELEVANT — such papers
    are not (re)downloaded (avoids re-fetching a paper that was pruned/deleted after
    being judged off-target), unless *force*. A PDF still on disk is left untouched.

    *skip_known*: treat ANY already-logged article (a `_metadata.yaml` exists for
    this PMID/DOI, PDF or metadata-only) as done — skip it with no network calls at
    all, including a metadata-only record that would normally be retried against
    not-yet-tried sources. For a "refresh the PubMed listing but don't re-chase
    papers I've already looked for" run: only genuinely NEW articles the requery
    surfaced get a download attempt. Distinct from *force* (which retries
    EVERYTHING, even previously-failed sources) — this is the opposite end of the
    spectrum from *force*, not a variant of it.

    A *_metadata.yaml is always written alongside any outcome.  Metadata-only
    records (pdf_source=none) are retried on subsequent runs; a new file is
    never created for an article that already has one.
    """
    pmid    = str(article.get("pmid", "")).strip()
    doi     = (article.get("doi") or "").strip()
    authors = (article.get("authors") or "").strip()
    year    = str(article.get("year") or "").strip()
    stem    = _stem(authors, year)

    # A proceedings volume or abstract book is not a paper: no download, no metadata record
    # (an `unknown_<year>` file would otherwise sit in papers/ and be screened every run).
    why = is_proceedings(article)
    if why:
        print(f"  [proceedings] {stem}: skipped — {why}", flush=True)
        issues.note("proceedings_skipped")
        return "skipped_proceedings"

    # Known-irrelevant (from a prior relevance screen): don't (re)download it.
    if skip_stems and not force and stem in skip_stems:
        return "skipped_irrelevant"

    # Find whether this exact article (by PMID/DOI) was already processed.
    existing = _find_existing_article(papers_dir, pmid, doi)
    if existing:
        _, existing_pdf = existing
        # A PDF already on disk is authoritative. `--force` retries FAILED / metadata-only
        # records against all sources — it does NOT re-fetch a PDF we already hold: re-downloading
        # a byte-identical PDF is wasted bandwidth and, by rewriting the file, needlessly
        # invalidates the downstream extraction that keys off it (PDF re-extraction is opt-in via
        # --force-extract-pdf, never a side effect of --force). Use --redownload-pdf to genuinely
        # replace an existing PDF (e.g. a corrupt/wrong download).
        if existing_pdf is not None and not redownload_pdf:
            return "skipped"
    # Clearly irrelevant by its real abstract in every domain that listed it
    # (literature.triage_gate): keep the metadata record, fetch no full text.
    gate_key = pmid or doi.lower()
    if triage_skip and not force and gate_key in triage_skip:
        if existing:
            meta_path, _ = existing
        else:
            _, meta_path = _assign_slot(papers_dir, stem, pmid, doi)
            _write_metadata(meta_path, article, "none", "", True)
        try:
            m = yaml.safe_load(meta_path.read_text(encoding="utf-8")) or {}
            if m.get("skipped_by_triage") != triage_skip[gate_key]:
                m["skipped_by_triage"] = triage_skip[gate_key]
                meta_path.write_text(yaml.safe_dump(m, allow_unicode=True, sort_keys=False,
                                                    default_flow_style=False), encoding="utf-8")
        except (OSError, yaml.YAMLError):
            pass
        return "skipped_triage"
    if existing and not force:
        if skip_known:
            return "skipped"  # already logged (metadata-only) — never re-chase it
        # metadata-only record exists → fall through to retry the download
        # Metadata-only record exists → fall through to retry the download

    # Ordered download sources — (stat_key, label, attempt_fn, recordable).
    # Open-access first (legal, full text).  `recordable` marks sources whose failure
    # is INTRINSIC to the paper (it simply isn't there) — only these are remembered in
    # `failed_sources`.  The opt-in publisher-direct / fallback sources fail for
    # ENVIRONMENT reasons (off institutional IP, resolver down), so their misses are
    # never recorded: they are retried on every run until they succeed or are disabled.
    sources = [
        # Europe PMC leads: it serves the PMC full-text deposit directly, needs no key and
        # no rate-limit budget, and in the dg-B01A corpus it landed 232 PDFs from FOURTH
        # place — i.e. from whatever the three sources ahead of it had already left behind.
        # Given first refusal it converts the same papers with one request instead of four.
        ("pdf_europepmc", "europepmc",        lambda: try_europepmc(pmid, doi),        True),
        ("pdf_s2",        "semantic_scholar", lambda: try_semantic_scholar(pmid, doi), True),
        ("pdf_unpaywall", "unpaywall",        lambda: try_unpaywall(doi),              True),
        ("pdf_openalex",  "openalex",         lambda: try_openalex(pmid, doi),         True),
    ]
    if _CORE_KEY:
        sources.append(("pdf_core", "core", lambda: try_core(doi), True))
    if PUBLISHER_DIRECT:
        sources.append(("pdf_publisher", "publisher_direct", lambda: try_publisher_direct(doi), False))
    if FALLBACK_DOWNLOAD_URL:
        sources.append(("pdf_fallback", "fallback", lambda: try_fallback(doi), False))

    # Recordable sources already tried and failed are listed in the metadata-only
    # record's `failed_sources`; skip them (unless --force) so a re-run only attempts
    # recordable sources not yet tried — e.g. an OA source added since the last run.
    # Non-recordable (opt-in) sources are always attempted when enabled.
    prev_failed: set[str] = set()
    prev_oversize = 0
    if existing:
        meta_path0, _ = existing
        try:
            _m = yaml.safe_load(meta_path0.read_text(encoding="utf-8")) or {}
            prev_failed = set(_m.get("failed_sources", []) or [])
            prev_oversize = int(_m.get("oversize_pages") or 0)
        except Exception:
            prev_failed = set()

    # A previous run already established that this article resolves to an oversized volume.
    # No source can return anything smaller — they all resolve the same DOI to the same
    # publisher deposit — so re-running would re-download tens of megabytes to reach the
    # identical rejection. --force re-tests it (e.g. after raising PK_MAX_PDF_PAGES).
    if prev_oversize and not force:
        return "skipped_oversize"

    if prev_failed and not force and existing and _failures_expired(_m, existing[0]):
        print(f"  [recheck] {stem}: open-access sources {', '.join(sorted(prev_failed))} last "
              f"answered 'no PDF' over {_FAILED_RECHECK_DAYS:g} days ago for a "
              f"{_m.get('year') or '?'} paper — an embargo may have lifted, retrying", flush=True)
        prev_failed = set()

    to_try = [s for s in sources
              if force or not s[3] or s[1] not in prev_failed]

    # Every recordable source has failed before and nothing else is enabled → skip fast.
    if not to_try:
        return "skipped_exhausted"

    newly_failed: list[str] = []
    oversize_pages = 0
    for stat_key, label, attempt, recordable in to_try:
        transient_before = _transient_failures
        gated_before = _gated_hits
        result = attempt()
        if result is None:
            if recordable and _gated_hits > gated_before and _transient_failures == transient_before:
                # only a Cloudflare-gated host stood in the way: not the paper's absence, so
                # not recorded as failed — and costs no request next run while the gate stays
                print(f"  [gated] {stem}: {label} — {_last_gated} is behind a Cloudflare "
                      f"bot check, not asked", flush=True)
            elif recordable and _transient_failures == transient_before:
                newly_failed.append(label)          # a definitive miss: the paper is not there
            elif recordable:
                print(f"  [transient] {stem}: {label} — {_last_transient} — "
                      f"not recorded as failed, retried next run", flush=True)
            continue
        pdf, pdf_url = result
        npages = _pdf_page_count(pdf)
        if 0 < MAX_PDF_PAGES < npages:
            print(f"  [oversize] {stem}: {label} returned a {npages}-page PDF "
                  f"(> PK_MAX_PDF_PAGES={MAX_PDF_PAGES}) — proceedings volume, not a paper; "
                  f"rejected", flush=True)
            if recordable:
                newly_failed.append(label)
            # Every remaining source resolves this same DOI to this same volume, so trying
            # them re-downloads it and rejects it again on the identical criterion — in the
            # dg-B01A run one 187-page volume was fetched from unpaywall, europepmc AND
            # openalex in a single pass. Stop, and record it on the article below.
            oversize_pages = npages
            break
        if existing:
            # Reuse the slot already assigned to this article
            meta_path, _ = existing
            pdf_stem = meta_path.stem[:-len("_metadata")]
            pdf_path = meta_path.parent / f"{pdf_stem}.pdf"
        else:
            # Content-dedup: a byte-identical PDF may already sit under this stem family —
            # typically a manually-placed {author}_{year}.pdf with no metadata that
            # _find_existing_article could not match. Adopt it (label it with this article's
            # metadata) instead of writing a {stem}_N duplicate.
            dup = _find_duplicate_pdf(papers_dir, stem, pdf)
            if dup is not None:
                meta_path = dup.with_name(f"{dup.stem}_metadata.yaml")
                _write_metadata(meta_path, article, label, pdf_url, True)
                _save_supplementary(papers_dir, dup.stem, pmid, doi, force)
                print(f"  [dedup] {stem}: identical PDF already on disk as {dup.name} — "
                      f"labelled it, no duplicate written", flush=True)
                return "deduplicated"
            pdf_path, meta_path = _assign_slot(papers_dir, stem, pmid, doi)
        # Preserve the file (and its mtime) when a --redownload-pdf re-fetch returns the SAME
        # bytes — rewriting an identical PDF only churns the mtime and can trigger a needless
        # re-extraction downstream. Refresh the metadata (source/url may have changed) but skip
        # the write.
        if pdf_path.exists() and pdf_path.stat().st_size == len(pdf) \
                and _pdf_digest(pdf_path.read_bytes()) == _pdf_digest(pdf):
            _write_metadata(meta_path, article, label, pdf_url, True)
            print(f"  [unchanged] {pdf_path.name}: re-fetched PDF is byte-identical — "
                  f"kept existing file", flush=True)
            return "unchanged"
        pdf_path.write_bytes(pdf)
        # Always update metadata when writing a PDF (covers none→pdf upgrades);
        # failed_sources is cleared now that a PDF is held.
        _write_metadata(meta_path, article, label, pdf_url, True)
        _save_supplementary(papers_dir, pdf_path.stem, pmid, doi, force)
        return stat_key

    # No PDF obtained — write or retain a metadata-only record (no duplicates),
    # recording the union of previously- and newly-failed sources. Still try the
    # supplementary material: PK tables can be in the SI even without the main full text.
    all_failed = sorted(prev_failed | set(newly_failed))
    if article.get("title") or article.get("abstract"):
        if existing:
            meta_path, _ = existing  # keep the slot we already have
        else:
            _, meta_path = _assign_slot(papers_dir, stem, pmid, doi)
        # force=True so an existing record's failed_sources is refreshed on each retry.
        _write_metadata(meta_path, article, "none", "", True, failed_sources=all_failed,
                        oversize_pages=oversize_pages)
        _save_supplementary(papers_dir, meta_path.stem[:-len("_metadata")], pmid, doi, force)
        return "metadata"

    return "no_content"


# ── Prune stale files ────────────────────────────────────────────────────────

def prune_drug(drug_dir: Path, dry_run: bool = False) -> dict:
    """
    Delete PDFs and *_metadata.yaml files whose PMID/DOI is no longer present
    in pubmed_results.yaml.  Files that carry neither PMID nor DOI are kept.

    Returns {"removed_pdf": int, "removed_meta": int, "kept": int}.
    """
    results_path = drug_dir / "papers" / "pubmed_results.yaml"
    papers_dir   = drug_dir / "papers"

    if not results_path.exists() or not papers_dir.exists():
        return {}

    data = yaml.safe_load(results_path.read_text(encoding="utf-8")) or {}

    referenced_pmids: set[str] = set()
    referenced_dois:  set[str] = set()
    for query in data.get("queries", []):
        for article in query.get("articles", []):
            pmid = str(article.get("pmid", "")).strip()
            doi  = (article.get("doi") or "").strip().lower()
            if pmid:
                referenced_pmids.add(pmid)
            if doi:
                referenced_dois.add(doi)

    removed_pdf = removed_meta = kept = 0

    for meta_path in sorted(papers_dir.glob("*_metadata.yaml")):
        try:
            m = yaml.safe_load(meta_path.read_text(encoding="utf-8")) or {}
        except Exception:
            kept += 1  # unreadable → keep to be safe
            continue

        pmid = str(m.get("pmid", "")).strip()
        doi  = (m.get("doi") or "").strip().lower()

        # Keep if we have no identifier to match on, or if either matches.
        if not pmid and not doi:
            kept += 1
            continue
        if (pmid and pmid in referenced_pmids) or (doi and doi in referenced_dois):
            kept += 1
            continue

        # Not referenced — remove the paired PDF first, then the metadata.
        pdf_path = meta_path.parent / (meta_path.stem[: -len("_metadata")] + ".pdf")
        if pdf_path.exists():
            if not dry_run:
                pdf_path.unlink()
            removed_pdf += 1

        if not dry_run:
            meta_path.unlink()
        removed_meta += 1

    return {"removed_pdf": removed_pdf, "removed_meta": removed_meta, "kept": kept}


# ── Per-drug processing ───────────────────────────────────────────────────────

RELEVANCE_FILE = "_pk_relevance.yaml"
RELEVANCE_THRESHOLD_DEFAULT = 5
# Papers literature.prune_irrelevant deleted (PDF + supplement) as irrelevant to popPK AND PD:
# a permanent skip — a later screen re-scoring the kept abstract does not bring them back.
PRUNED_FILE = "_pruned_irrelevant.yaml"


def pruned_stems(papers_dir: Path) -> set[str]:
    p = Path(papers_dir) / PRUNED_FILE
    if not p.is_file():
        return set()
    try:
        return set(yaml.safe_load(p.read_text(encoding="utf-8")) or {})
    except yaml.YAMLError:
        return set()


def _domain_kept(papers_dir: Path) -> set[str]:
    """Stems the PD or PGx relevance screen kept (papers/_pd_relevance.yaml >= pd_threshold,
    _pgx_relevance.yaml >= pgx_threshold, thresholds.yaml)."""
    from pharmacolib.config_loader import THRESHOLDS
    kept: set[str] = set()
    for fname, key, default in (("_pd_relevance.yaml", "pd_threshold", 4),
                                ("_pgx_relevance.yaml", "pgx_threshold", 5)):
        thr = int((THRESHOLDS or {}).get(key, default))
        p = Path(papers_dir) / fname
        if not p.is_file():
            continue
        try:
            data = yaml.safe_load(p.read_text(encoding="utf-8")) or {}
        except yaml.YAMLError:
            continue
        for stem, e in data.items():
            if isinstance(e, dict):
                try:
                    if int(e.get("relevance", e.get("score", 0)) or 0) >= thr:
                        kept.add(stem)
                except (TypeError, ValueError):
                    pass
    return kept


def _relevance_skip_stems(papers_dir: Path, threshold: int) -> set[str]:
    """Paper stems a previous popPK-relevance screen scored IRRELEVANT (score < threshold)
    in papers/_pk_relevance.yaml — so download won't re-fetch papers already judged
    off-target (and possibly pruned since) — UNLESS the PD or PGx relevance screen kept
    them. The popPK score alone used to decide, so an exposure-response or genotype paper
    (popPK 0, PD 8) was never re-fetched once its PDF had gone."""
    rp = papers_dir / RELEVANCE_FILE
    pruned = pruned_stems(papers_dir)
    if not rp.is_file():
        return pruned
    try:
        data = yaml.safe_load(rp.read_text(encoding="utf-8")) or {}
    except yaml.YAMLError:
        return pruned
    low = {stem for stem, e in data.items()
           if isinstance(e, dict) and int(e.get("score", 0)) < threshold}
    return pruned | (low - _domain_kept(papers_dir))


def process_drug(drug_dir: Path, force: bool, skip_stems: set | None = None,
                 respect_relevance: bool = True,
                 relevance_threshold: int = RELEVANCE_THRESHOLD_DEFAULT,
                 skip_known: bool = False, redownload_pdf: bool = False) -> dict:
    results_path = drug_dir / "papers" / "pubmed_results.yaml"
    if not results_path.exists():
        return {}

    with open(results_path, encoding="utf-8") as f:
        data = yaml.safe_load(f) or {}

    papers_dir = drug_dir / "papers"
    # When the caller didn't supply an explicit skip set, derive it from the drug's own
    # prior relevance screen so a STANDALONE download run (CLI / bootstrap) also avoids
    # re-downloading known-irrelevant papers. Disable with respect_relevance=False.
    if skip_stems is None and respect_relevance:
        skip_stems = _relevance_skip_stems(papers_dir, relevance_threshold)
        if skip_stems:
            print(f"  [relevance] {paths.entity_name(drug_dir)}: skipping {len(skip_stems)} paper(s) "
                  f"scored irrelevant (<{relevance_threshold})", flush=True)
    # Papers whose real abstract scored clearly irrelevant in every listing domain
    # (literature.triage_gate). --force retries everything, the gate included.
    triage_skip: dict = {}
    if not force:
        try:
            from pharmacolib.literature import triage_gate
            triage_skip = triage_gate.skip_map(drug_dir, data)
        except Exception as e:
            print(f"  [triage gate] {paths.entity_name(drug_dir)}: off for this drug "
                  f"({type(e).__name__}: {e})", flush=True)
    stats: dict[str, int] = {
        "pdf_s2": 0, "pdf_unpaywall": 0, "pdf_europepmc": 0,
        "pdf_openalex": 0, "pdf_core": 0, "pdf_publisher": 0, "pdf_fallback": 0,
        "metadata": 0, "skipped": 0, "skipped_irrelevant": 0, "skipped_triage": 0,
        "skipped_exhausted": 0,
        "skipped_oversize": 0, "skipped_proceedings": 0,
        "no_content": 0, "deduplicated": 0, "unchanged": 0,
    }
    seen: set[str] = set()

    # one S2 batch request for the drug's papers instead of two lookups per paper (see
    # s2_prefetch); skipped when every article is already settled and skip_known asks for
    # no network
    if not skip_known:
        _all = [a for q in data.get("queries", []) for a in q.get("articles", [])]
        # Europe PMC is the first source tried per paper: answer it for the whole drug in a
        # few batch requests first (epmc_prefetch), then S2 likewise
        epmc_prefetch(_all)
        s2_prefetch(_all)

    for query in data.get("queries", []):
        for article in query.get("articles", []):
            pmid = str(article.get("pmid", "")).strip()
            key  = pmid or f"{article.get('doi','')}/{article.get('title','')}"
            if key in seen:
                continue
            seen.add(key)
            status = process_article(article, papers_dir, force, skip_stems=skip_stems,
                                     skip_known=skip_known, redownload_pdf=redownload_pdf,
                                     triage_skip=triage_skip)
            stats[status] = stats.get(status, 0) + 1

    return stats


# ── Drug-set collection ───────────────────────────────────────────────────────

def dirs_from_view(view_root: Path) -> list[Path]:
    seen: set[Path] = set()
    result: list[Path] = []
    for entry in view_root.rglob("*"):
        if entry.is_symlink():
            target = entry.resolve()
            if target.is_dir() and target.name.startswith("drug_") and target not in seen:
                seen.add(target)
                result.append(target)
    return sorted(result)


def _count_remaining(dirs: list[Path]) -> tuple[int, int]:
    """Return (total_articles, articles_without_pdf) across dirs."""
    total = 0
    need_pdf = 0
    for d in dirs:
        rp = d / "papers" / "pubmed_results.yaml"
        if not rp.exists():
            continue
        data = yaml.safe_load(rp.read_text(encoding="utf-8")) or {}
        seen: set[str] = set()
        for q in data.get("queries", []):
            for a in q.get("articles", []):
                key = str(a.get("pmid", "")) or f"{a.get('doi','')}/{a.get('title','')}"
                seen.add(key)
        total += len(seen)
        papers_dir = d / "papers"
        for key in seen:
            # Rough check: stem would require re-parsing, so just count existing PDFs
            pass
        need_pdf += len(seen) - len(list(papers_dir.glob("*.pdf")))
    return total, max(need_pdf, 0)


# ── Drug-set resolution ─────────────────────────────────────────────────────────

def resolve_drug_dirs(source: str = "all", drug: str | None = None) -> list[Path]:
    """Resolve drug_* dirs for a source set, ATC run group, or a single *drug*.

    Only drugs that already have papers/pubmed_results.yaml are returned (nothing to
    download otherwise).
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
    elif source == "dbs":
        from pharmacolib import paths as kb_paths
        dirs = kb_paths.drugs_of_interest_dirs()
        print(f"Source: dbs (drugs of interest)  ({len(dirs)} drugs)")
    elif source == "all":
        from pharmacolib import paths as kb_paths
        dirs = kb_paths.iter_drug_dirs()   # spans drugs/ + drugs_non_atc/
        print(f"Source: all drugs  ({len(dirs)} drugs)")
    elif source.startswith("dg-"):
        from pharmacolib.drug_groups import group_dirs
        dirs = group_dirs(source)
        print(f"Source: {source} (ATC run group)  ({len(dirs)} drugs)")
    else:
        # every other set the pipeline knows (dph, ddd, dse, dn1, deu, tn1/ttd, tg-*, …):
        # paths.resolve_source_dirs is the one registry, and raises with the list itself
        from pharmacolib import paths as kb_paths
        dirs = kb_paths.resolve_source_dirs(source)
        print(f"Source: {source}  ({len(dirs)} drugs)")

    return [d for d in dirs if (d / "papers" / "pubmed_results.yaml").exists()]


# ── Programmatic entry point ────────────────────────────────────────────────────

def download(
    source: str = "all",
    drug: str | None = None,
    limit: int = 0,
    force: bool = False,
    s2_key: str | None = None,
    start_from: str | None = None,
    start_index: int = 0,
    prune: bool = False,
    dry_run: bool = False,
    supplement: bool = True,
    skip_stems: set | None = None,
    respect_relevance: bool = True,
    relevance_threshold: int = RELEVANCE_THRESHOLD_DEFAULT,
    skip_known: bool = False,
    dedup: bool = False,
    redownload_pdf: bool = False,
    fetch_zenodo: bool = False,
) -> dict:
    """Download full-text PDFs (Semantic Scholar → fallback → metadata-only) per drug.

    Callable from a notebook / script — e.g. ``download(source="pgx", force=True)`` — or
    via the command line (``main()`` forwards parsed args here).  Each keyword maps to
    the matching CLI flag.

    Args:
        source:      'all' | 'pgx' | 'atc' | 'dbs' | 'dg-*' (ignored when *drug* set).
        drug:        process only drug_{drug}.
        limit:       stop after N drugs processed (0 = all).
        force:       overwrite existing PDF / abstract files.
        s2_key:      Semantic Scholar API key (raises the rate limit).
        start_from:  skip drugs sorting before drug_{start_from}.
        start_index: 1-based index to resume from (as shown in the output).
        prune:       remove PDFs/metadata whose PMID/DOI is no longer in
                     pubmed_results.yaml, then return (no download).
        dry_run:     with prune=True, report what would be removed without deleting.
        skip_known:  skip EVERY already-logged article (PDF or metadata-only) with no
                     network calls — only attempt genuinely new articles. For refreshing
                     the PubMed listing without re-chasing already-attempted downloads.

    Returns:
        prune mode  → {"mode":"prune","removed_pdf","removed_meta","kept"};
        download    → {"mode":"download","pdf_s2","pdf_fallback","metadata","skipped",
                       "no_content","errors","done"}.
    """
    global _s2_key, _fetch_suppl

    if s2_key:
        _s2_key = s2_key
    _fetch_suppl = supplement

    dirs = resolve_drug_dirs(source=source, drug=drug)

    # ── Prune mode ────────────────────────────────────────────────────────────
    if prune:
        label = "DRY-RUN " if dry_run else ""
        print(f"{label}Pruning stale files for {len(dirs)} drug(s)...\n")
        total_pdf = total_meta = total_kept = 0
        for drug_dir in dirs:
            name = paths.entity_name(drug_dir)
            try:
                stats = prune_drug(drug_dir, dry_run=dry_run)
            except Exception as exc:
                print(f"  [ERROR] {name}: {exc}", flush=True)
                continue
            if not stats:
                continue
            total_pdf  += stats["removed_pdf"]
            total_meta += stats["removed_meta"]
            total_kept += stats["kept"]
            if stats["removed_pdf"] or stats["removed_meta"]:
                action = "would remove" if dry_run else "removed"
                print(
                    f"  {name:<55s}  "
                    f"{action} {stats['removed_pdf']} PDF(s), "
                    f"{stats['removed_meta']} metadata file(s)  "
                    f"(kept {stats['kept']})",
                    flush=True,
                )
        print(f"\n{'DRY-RUN: ' if dry_run else ''}"
              f"Removed {total_pdf} PDF(s) and {total_meta} metadata file(s) "
              f"across all drugs  ({total_kept} file(s) kept).")
        return {"mode": "prune", "removed_pdf": total_pdf,
                "removed_meta": total_meta, "kept": total_kept}

    # ── Dedup mode ────────────────────────────────────────────────────────────
    if dedup:
        label = "DRY-RUN " if dry_run else ""
        print(f"{label}Deduplicating byte-identical PDFs for {len(dirs)} drug(s)...\n")
        t_groups = t_pdf = t_meta = t_extracted = 0
        for drug_dir in dirs:
            try:
                stats = dedup_drug(drug_dir / "papers", dry_run=dry_run)
            except Exception as exc:
                print(f"  [ERROR] {paths.entity_name(drug_dir)}: {exc}", flush=True)
                continue
            if not stats:
                continue
            t_groups += stats["groups"]; t_pdf += stats["removed_pdf"]
            t_meta += stats["removed_meta"]; t_extracted += stats["removed_extracted"]
        print(f"\n{'DRY-RUN: ' if dry_run else ''}"
              f"{t_groups} duplicate group(s): {'would remove ' if dry_run else 'removed '}"
              f"{t_pdf} PDF(s), {t_meta} metadata file(s), "
              f"{t_extracted} extracted artifact(s)")
        return {"mode": "dedup", "groups": t_groups, "removed_pdf": t_pdf,
                "removed_meta": t_meta, "removed_extracted": t_extracted}

    # ── Zenodo mode ───────────────────────────────────────────────────────────
    if fetch_zenodo:
        print(f"Fetching Zenodo-linked model code/data for {len(dirs)} drug(s)...\n")
        t_papers = t_files = 0
        for drug_dir in dirs:
            try:
                stats = fetch_zenodo_drug(drug_dir, force=force)
            except Exception as exc:
                print(f"  [ERROR] {paths.entity_name(drug_dir)}: {exc}", flush=True)
                continue
            if stats and stats.get("files"):
                t_papers += stats["papers_with_zenodo"]
                t_files += stats["files"]
                print(f"  {paths.entity_name(drug_dir):<55s}  {stats['papers_with_zenodo']} paper(s), "
                      f"{stats['files']} file(s)", flush=True)
        print(f"\nZenodo: {t_files} file(s) from {t_papers} paper(s) across all drugs "
              f"→ dropped into papers/{{stem}}_supplement/ for the control_stream extractor.")
        return {"mode": "zenodo", "papers_with_zenodo": t_papers, "files": t_files}

    if start_from:
        target = f"drug_{start_from}"
        dirs = [d for d in dirs if d.name >= target]

    if start_index > 1:
        dirs = dirs[start_index - 1:]

    # ── Time estimate ─────────────────────────────────────────────────────────
    print(f"Drugs with pubmed results : {len(dirs)}")
    print("Counting articles...", end=" ", flush=True)
    total_articles, need_pdf = _count_remaining(dirs)
    # ~2s per article: 1s S2 gap + 1s fallback gap (when both needed)
    # On average S2 finds ~20% so many articles need only 1 request: ~1.4s avg
    secs_each = 1.4
    eta_h = need_pdf * secs_each / 3600
    print(f"done")
    print(f"Total unique articles     : {total_articles}")
    print(f"Articles needing PDF      : {need_pdf}")
    print(f"Estimated time            : {eta_h:.1f}h  "
          f"({need_pdf} articles × {secs_each}s, OA-first)")
    print()
    extra = "".join([
        "→ CORE "             if _CORE_KEY else "",
        "→ publisher-direct " if PUBLISHER_DIRECT else "",
        "→ fallback "         if FALLBACK_DOWNLOAD_URL else "",
    ])
    print("Strategy: Europe PMC → Semantic Scholar → Unpaywall → OpenAlex "
          f"{extra}→ metadata-only record")
    print()

    # ── Process ───────────────────────────────────────────────────────────────
    totals: dict[str, int] = {
        "pdf_s2": 0, "pdf_unpaywall": 0, "pdf_europepmc": 0,
        "pdf_openalex": 0, "pdf_core": 0, "pdf_publisher": 0, "pdf_fallback": 0,
        "metadata": 0, "skipped": 0, "skipped_irrelevant": 0, "skipped_triage": 0, "skipped_exhausted": 0,
        "skipped_oversize": 0, "skipped_proceedings": 0,
        "no_content": 0, "deduplicated": 0, "unchanged": 0,
    }
    done = max(start_index - 1, 0)
    errors = 0
    t0 = time.monotonic()

    for drug_dir in dirs:
        if limit and done >= limit:
            print(f"\nlimit {limit} reached, stopping.")
            break

        name = paths.entity_name(drug_dir)
        try:
            stats = process_drug(drug_dir, force, skip_stems=skip_stems,
                                 respect_relevance=respect_relevance,
                                 relevance_threshold=relevance_threshold,
                                 skip_known=skip_known, redownload_pdf=redownload_pdf)
        except Exception as exc:
            print(f"  [ERROR] {name}: {exc}", flush=True)
            errors += 1
            continue

        if not stats:
            continue

        for k, v in stats.items():
            totals[k] = totals.get(k, 0) + v

        done += 1
        total_pdf = sum(v for k, v in stats.items() if k.startswith("pdf_"))
        if total_pdf or stats.get("abstract", 0):
            elapsed = time.monotonic() - t0
            src_parts = [f"{k[4:]}={v}" for k, v in stats.items()
                         if k.startswith("pdf_") and v]
            print(
                f"  [{done:5d}] {name:<55s}  "
                f"pdf={total_pdf}({', '.join(src_parts) or '-'})  "
                f"meta={stats['metadata']}  skip={stats['skipped']}  "
                + (f"triage={stats['skipped_triage']}  " if stats.get("skipped_triage") else "")
                + f"{elapsed/60:.1f}m",
                flush=True,
            )

    elapsed = time.monotonic() - t0
    total_pdf = sum(v for k, v in totals.items() if k.startswith("pdf_"))
    print(f"\nFinished in {elapsed/3600:.2f}h")
    print(f"  PDFs downloaded : {total_pdf}")
    print(f"    via Sem.Schol.: {totals['pdf_s2']}")
    print(f"    via Unpaywall : {totals['pdf_unpaywall']}")
    print(f"    via EuropePMC : {totals['pdf_europepmc']}")
    print(f"    via OpenAlex  : {totals['pdf_openalex']}")
    print(f"    via CORE      : {totals['pdf_core']}")
    print(f"    via publisher : {totals['pdf_publisher']}")
    print(f"    via fallback  : {totals['pdf_fallback']}")
    print(f"  Metadata only   : {totals['metadata']}")
    print(f"  Skipped (PDF ok): {totals['skipped']}")
    print(f"  Skipped irrelev.: {totals['skipped_irrelevant']}")
    print(f"  Skipped triage  : {totals.get('skipped_triage', 0)}")
    print(f"  Skipped exhaust.: {totals['skipped_exhausted']}")
    print(f"  Skipped oversize: {totals['skipped_oversize']}")
    print(f"  Skipped proceed.: {totals.get('skipped_proceedings', 0)}")
    print(f"  Unchanged PDF   : {totals.get('unchanged', 0)}")
    print(f"  Deduplicated    : {totals.get('deduplicated', 0)}")
    print(f"  No content      : {totals['no_content']}")
    print(f"  Drug errors     : {errors}")
    return {"mode": "download", **totals, "errors": errors, "done": done}


# ── Command-line wrapper ────────────────────────────────────────────────────────

def main() -> None:
    parser = argparse.ArgumentParser(
        description=__doc__,
        formatter_class=argparse.RawDescriptionHelpFormatter,
    )
    parser.add_argument("--source", default="all",
                        help="Drug set: all, pgx, atc, dbs, or an ATC run group "
                             "such as dg-C05B (default: all)")
    parser.add_argument("--drug",       metavar="NAME",
                        help="Process only drug_{NAME}")
    parser.add_argument("--limit",      type=int, default=0, metavar="N",
                        help="Stop after N drugs processed (0 = all)")
    parser.add_argument("--force",      action="store_true",
                        help="Retry every source for metadata-only records (papers with no PDF "
                             "yet). Does NOT re-fetch a PDF already on disk (that is wasted and "
                             "would churn the file); use --redownload-pdf for that. PDF "
                             "re-extraction stays opt-in via --force-extract-pdf on the agents.")
    parser.add_argument("--redownload-pdf", action="store_true",
                        help="Also re-fetch PDFs already on disk (to replace a corrupt/wrong "
                             "download). A byte-identical re-fetch is still skipped (file + "
                             "mtime preserved).")
    parser.add_argument("--s2-key",    metavar="KEY",
                        help="Semantic Scholar API key (optional, raises rate limit)")
    parser.add_argument("--start-from", metavar="NAME",
                        help="Skip drugs sorting before drug_{NAME}")
    parser.add_argument("--start-index", type=int, default=0, metavar="N",
                        help="1-based index to resume from (as shown in output, e.g. 939)")
    parser.add_argument("--prune",   action="store_true",
                        help="Remove PDFs and metadata files whose PMID/DOI is no longer "
                             "in pubmed_results.yaml, then exit (no download)")
    parser.add_argument("--fetch-zenodo", action="store_true",
                        help="For each paper whose text references a Zenodo record (data-"
                             "availability DOI / URL), download that record's model-code/data "
                             "files (NONMEM control streams, R scripts, datasets) into "
                             "papers/{stem}_supplement/ for the control_stream extractor, then "
                             "exit (no PDF download). Run after extraction so full text exists; "
                             "--force re-fetches. Combine with --drug / --source to scope.")
    parser.add_argument("--dedup",   action="store_true",
                        help="Collapse byte-identical duplicate PDFs (e.g. a manual "
                             "{author}_{year}.pdf plus a fetched {author}_{year}_2.pdf of the "
                             "same file) — keep the richest-state stem, remove the rest, then "
                             "exit (no download). Combine with --dry-run to preview.")
    parser.add_argument("--dry-run", action="store_true",
                        help="With --prune / --dedup: show what would be removed without deleting")
    parser.add_argument("--no-supplement", action="store_true",
                        help="Do not download supplementary material (Europe PMC SI ZIP)")
    parser.add_argument("--include-irrelevant", action="store_true",
                        help="Do NOT skip papers a prior relevance screen scored irrelevant "
                             "(by default such papers in _pk_relevance.yaml are not re-downloaded)")
    parser.add_argument("--relevance-threshold", type=int, default=RELEVANCE_THRESHOLD_DEFAULT,
                        help=f"Score below which a screened paper is skipped "
                             f"(default {RELEVANCE_THRESHOLD_DEFAULT})")
    parser.add_argument("--skip-known", action="store_true",
                        help="Skip every already-logged article (PDF or metadata-only) with "
                             "no network calls at all — only attempt genuinely new articles. "
                             "Opposite of --force: use after a PubMed refresh to fetch just "
                             "what's newly listed, without re-chasing already-attempted papers.")
    args = parser.parse_args()

    download(
        source=args.source,
        drug=args.drug,
        limit=args.limit,
        force=args.force,
        s2_key=args.s2_key,
        start_from=args.start_from,
        start_index=args.start_index,
        prune=args.prune,
        dedup=args.dedup,
        fetch_zenodo=args.fetch_zenodo,
        dry_run=args.dry_run,
        supplement=not args.no_supplement,
        respect_relevance=not args.include_irrelevant,
        relevance_threshold=args.relevance_threshold,
        skip_known=args.skip_known,
        redownload_pdf=args.redownload_pdf,
    )


if __name__ == "__main__":
    main()
