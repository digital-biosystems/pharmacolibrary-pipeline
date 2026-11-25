#!/usr/bin/env python3
"""
literature/paging.py — fetch further PubMed pages for a drug while its popPK paper set holds
too few relevant papers.

PubMed returns a query's hits by relevance, and the pipeline lists only the first
`pubmed_max_results` of them. For a drug whose first page is mostly noise (the drug only a
comparator, reviews, other species) that leaves few papers worth extracting, while PubMed
holds many more hits. This module decides, per drug, whether another page is worth asking for:

  relevant >= min_relevant_papers           -> enough, nothing to do
  a pageable query has more hits in PubMed  -> fetch the next page_size of them
  every pageable query is exhausted         -> paging cannot help; the reformulated (LLM
                                               fallback) query is the remaining lever
  max_pubmed_pages reached                  -> stop
  a page added fewer than min_page_yield
  relevant papers                           -> stop (PubMed's ranking has run dry)

"Relevant" counts papers of the popPK paper set (the population_pk and pkpd_modeling
queries and their fallbacks): a paper's full-text relevance score (papers/_pk_relevance.yaml)
where it has one, else its title/abstract triage score (papers/_pk_abstract_triage.yaml),
else it is unscored. The triage file is separate on purpose: download skips stems scored
below threshold in _pk_relevance.yaml, and an abstract false negative must never stop a
paper's full text from being fetched.

Settings (pharmacolib/config/thresholds.yaml): pubmed_max_results, pubmed_page_size,
min_relevant_papers, max_pubmed_pages, min_page_yield.

  python -m pharmacolib.literature.paging --source dbs --dry-run
  python -m pharmacolib.literature.paging --drug telmisartan --dry-run
  python -m pharmacolib.literature.paging --drug telmisartan   # page, triage, download

A drug whose queries are exhausted with too few relevant papers gets one reformulated query
(scholar_agent.page_if_few_relevant: the LLM's query, steered by the stored irrelevance
reasons), added as query type fallback_custom and paged like the primary ones.
"""
from __future__ import annotations

import argparse
import os
import sys
from dataclasses import dataclass, field
from pathlib import Path

import yaml

from pharmacolib import paths
from pharmacolib.config_loader import THRESHOLDS

RELEVANCE_FILE = "_pk_relevance.yaml"
TRIAGE_FILE = "_pk_abstract_triage.yaml"
RELEVANCE_THRESHOLD = 5          # pk.screen.DEFAULT_THRESHOLD; not imported (no LLM stack)

# PubMed queries feeding the popPK paper set that can be asked for a further page: the two
# primary queries and the reformulated (LLM) query. The Europe PMC supplementary_code query,
# the built-in fallback_pk_* chain and imported PDFs cannot.
PAGEABLE_TYPES = ("population_pk", "pkpd_modeling", "fallback_custom")
POPPK_TYPES = PAGEABLE_TYPES + ("supplementary_code", "imported_pdf")


def settings() -> dict:
    """The paging settings, thresholds.yaml over the built-in defaults."""
    t = THRESHOLDS or {}
    return {
        "max_results": int(t.get("pubmed_max_results", 30)),
        "page_size": int(t.get("pubmed_page_size", 30)),
        "min_relevant": int(t.get("min_relevant_papers", 15)),
        "max_pages": int(t.get("max_pubmed_pages", 3)),
        "min_yield": int(t.get("min_page_yield", 2)),
    }


def is_poppk_type(qtype: str) -> bool:
    qtype = str(qtype or "")
    return qtype in POPPK_TYPES or qtype.startswith("fallback_pk")


def _load(path: Path) -> dict:
    if not path.is_file():
        return {}
    try:
        return yaml.safe_load(path.read_text(encoding="utf-8")) or {}
    except (OSError, yaml.YAMLError):
        return {}


def _article_ids(a: dict) -> tuple[str, str]:
    return str(a.get("pmid") or "").strip(), str(a.get("doi") or "").strip().lower()


def stem_index(papers_dir: Path) -> dict[str, str]:
    """{pmid or doi: stem} from the papers' {stem}_metadata.yaml files."""
    out: dict[str, str] = {}
    for meta in papers_dir.glob("*_metadata.yaml"):
        m = _load(meta)
        stem = meta.name[: -len("_metadata.yaml")]
        pmid = str(m.get("pmid") or "").strip()
        doi = str(m.get("doi") or "").strip().lower()
        if pmid:
            out.setdefault(pmid, stem)
        if doi:
            out.setdefault(doi, stem)
    return out


@dataclass
class QueryState:
    qtype: str
    total: int            # hits PubMed reports for the query
    depth: int            # how far down PubMed's ranking the list reaches
    pages: int            # extra pages fetched so far

    @property
    def more(self) -> int:
        return max(0, self.total - self.depth)


@dataclass
class Assessment:
    drug: str
    relevant: int = 0
    irrelevant: int = 0
    unscored: int = 0
    queries: list[QueryState] = field(default_factory=list)
    reformulated: bool = False
    decision: str = ""
    detail: str = ""
    first_pass_gain: int = 0      # extra hits a first pass at pubmed_max_results would list
    unscored_articles: list[dict] = field(default_factory=list, repr=False)

    @property
    def scored(self) -> int:
        return self.relevant + self.irrelevant


def query_states(record: dict) -> list[QueryState]:
    out = []
    for q in (record or {}).get("queries") or []:
        t = q.get("type")
        if t not in PAGEABLE_TYPES:
            continue
        try:
            total = int(q.get("total_in_pubmed") or 0)
            # `depth` is written by paging; a record from before it has only `returned`, which
            # can also hold articles carried over by a merge — an approximation for old files
            depth = int(q.get("depth") or q.get("returned") or 0)
            pages = int(q.get("pages") or 0)
        except (TypeError, ValueError):
            continue
        out.append(QueryState(t, total, depth, pages))
    return out


def count_relevant(papers_dir: Path, record: dict,
                   threshold: int = RELEVANCE_THRESHOLD) -> tuple[int, int, list[dict]]:
    """(relevant, irrelevant, unscored articles) over the popPK paper set, one per paper."""
    rel = _load(papers_dir / RELEVANCE_FILE)
    tri = _load(papers_dir / TRIAGE_FILE)
    index = stem_index(papers_dir)
    seen: set[str] = set()
    relevant = irrelevant = 0
    unscored: list[dict] = []
    for q in (record or {}).get("queries") or []:
        if not is_poppk_type(q.get("type")):
            continue
        for a in q.get("articles") or []:
            pmid, doi = _article_ids(a)
            key = pmid or doi or str(a.get("title") or "").strip().lower()
            if not key or key in seen:
                continue
            seen.add(key)
            stem = index.get(pmid) or index.get(doi)
            score = None
            e = rel.get(stem) if stem else None
            if isinstance(e, dict) and e.get("score") is not None:
                score = e.get("score")
            else:
                t = tri.get(pmid) or tri.get(doi) if (pmid or doi) else None
                if isinstance(t, dict) and t.get("score") is not None:
                    score = t.get("score")
            try:
                score = None if score is None else float(score)
            except (TypeError, ValueError):
                score = None
            if score is None:
                unscored.append(a)
            elif score >= threshold:
                relevant += 1
            else:
                irrelevant += 1
    return relevant, irrelevant, unscored


def decide(a: Assessment, cfg: dict) -> Assessment:
    """Fill a.decision / a.detail from the counts. Pure: no I/O."""
    pageable = [q for q in a.queries if q.more > 0]
    if a.relevant >= cfg["min_relevant"]:
        a.decision, a.detail = "enough", f"{a.relevant} >= {cfg['min_relevant']}"
    elif a.unscored and a.relevant + a.unscored >= cfg["min_relevant"]:
        # the unscored papers alone could reach the target: score them before paging
        a.decision = "triage"
        a.detail = f"score {a.unscored} unscored first ({a.relevant} relevant so far)"
    elif not pageable:
        a.decision = "exhausted"
        a.detail = ("PubMed has no further hits; reformulated query already used"
                    if a.reformulated else
                    "PubMed has no further hits; reformulate the query (LLM fallback)")
    elif all(q.pages >= cfg["max_pages"] for q in pageable):
        a.decision, a.detail = "page_cap", f"{cfg['max_pages']} page(s) already fetched"
    else:
        nxt = [f"{q.qtype} +{min(cfg['page_size'], q.more)} of {q.more}"
               for q in pageable if q.pages < cfg["max_pages"]]
        a.decision = "page"
        a.detail = ("; ".join(nxt)
                    + (f" (and triage {a.unscored} unscored)" if a.unscored else ""))
    return a


def assess(drug_dir: Path, cfg: dict | None = None) -> Assessment:
    cfg = cfg or settings()
    pdir = Path(drug_dir) / "papers"
    record = _load(pdir / "pubmed_results.yaml")
    a = Assessment(drug=paths.entity_name(Path(drug_dir)))
    a.relevant, a.irrelevant, unscored = count_relevant(pdir, record)
    a.unscored = len(unscored)
    a.unscored_articles = unscored
    a.queries = query_states(record)
    a.reformulated = any(str(q.get("type", "")).startswith(("fallback_pk", "fallback_custom"))
                         for q in record.get("queries") or [])
    a.first_pass_gain = sum(max(0, min(q.total, cfg["max_results"]) - q.depth)
                            for q in a.queries)
    return decide(a, cfg)


def _cached_only() -> bool:
    return os.environ.get("PK_CACHED_PAPERS_ONLY", "").strip().lower() in ("1", "true", "yes")


def ensure_relevant(drug_dir: Path, *, backend: str | None = None, model: str | None = None,
                    ollama_url: str | None = None, ncbi_key: str | None = None,
                    cfg: dict | None = None, triage=None, fetch_page=None) -> dict:
    """Page through PubMed until the drug's popPK paper set holds cfg['min_relevant']
    relevant papers, or paging stops (exhausted / page cap / low yield). Unscored listed
    papers are triaged from their title and abstract first. Returns {'relevant_before',
    'relevant_after', 'pages', 'new_articles', 'stop'}; the caller downloads the new
    articles. *triage* / *fetch_page* are injectable for tests."""
    cfg = cfg or settings()
    drug_dir = Path(drug_dir)
    drug = paths.entity_name(drug_dir)
    if triage is None:
        from pharmacolib.pk.screen import triage_abstracts
        from pharmacolib.llm_defaults import DEFAULT_BACKEND

        def triage(arts):
            kw = {"backend": backend or DEFAULT_BACKEND, "model": model}
            if ollama_url:
                kw["ollama_url"] = ollama_url
            return triage_abstracts(drug, arts, **kw)
    if fetch_page is None:
        from pharmacolib.literature.fetch_pubmed import fetch_next_page

        def fetch_page(qtype, n):
            return fetch_next_page(drug_dir, qtype, n, ncbi_key=ncbi_key)

    out = {"relevant_before": None, "relevant_after": None, "pages": 0,
           "new_articles": 0, "stop": ""}
    if _cached_only():
        out["stop"] = "cached_only"
        return out
    a = assess(drug_dir, cfg)
    out["relevant_before"] = a.relevant
    for _ in range(cfg["max_pages"] * len(PAGEABLE_TYPES) + 1):   # hard bound on rounds
        # score what is listed but unscored whenever the target is not met: it decides
        # paging, and after a reformulated query it is all the new papers
        if a.relevant < cfg["min_relevant"] and a.unscored_articles:
            triage(a.unscored_articles)
            a = assess(drug_dir, cfg)
        if a.decision != "page":
            out["stop"] = a.decision
            break
        before = a.relevant
        for q in a.queries:
            if q.more > 0 and q.pages < cfg["max_pages"]:
                new = fetch_page(q.qtype, min(cfg["page_size"], q.more)) or []
                out["pages"] += 1
                out["new_articles"] += len(new)
        a = assess(drug_dir, cfg)
        if a.unscored_articles:
            triage(a.unscored_articles)
            a = assess(drug_dir, cfg)
        if a.relevant >= cfg["min_relevant"]:
            out["stop"] = "enough"
            break
        if a.relevant - before < cfg["min_yield"]:
            out["stop"] = f"low_yield (+{a.relevant - before} < {cfg['min_yield']})"
            break
    out["relevant_after"] = a.relevant
    out["decision"] = a.decision
    out["reformulated"] = a.reformulated
    out["min_relevant"] = cfg["min_relevant"]
    print(f"[paging] {drug}: relevant {out['relevant_before']} -> {out['relevant_after']}, "
          f"{out['pages']} page(s), {out['new_articles']} new article(s), stop={out['stop']}"
          + (" — PubMed exhausted: the reformulated (fallback) query is the remaining lever"
             if out["stop"] == "exhausted" else ""), flush=True)
    return out


def report(assessments: list[Assessment], cfg: dict, out=sys.stdout) -> None:
    print(f"settings: max_results={cfg['max_results']} page_size={cfg['page_size']} "
          f"min_relevant={cfg['min_relevant']} max_pages={cfg['max_pages']} "
          f"min_yield={cfg['min_yield']}", file=out)
    print(f"{'drug':22} {'rel':>4} {'irr':>4} {'unsc':>4}  {'popPK tot/depth':>15} "
          f"{'pkpd tot/depth':>15} {'top30+':>6}  decision", file=out)
    for a in assessments:
        qs = {q.qtype: q for q in a.queries}

        def cell(t):
            q = qs.get(t)
            return f"{q.total}/{q.depth}" if q else "-"
        print(f"{a.drug:22} {a.relevant:>4} {a.irrelevant:>4} {a.unscored:>4}  "
              f"{cell('population_pk'):>15} {cell('pkpd_modeling'):>15} "
              f"{a.first_pass_gain:>6}  {a.decision}: {a.detail}", file=out)
    by: dict[str, int] = {}
    for a in assessments:
        by[a.decision] = by.get(a.decision, 0) + 1
    print(f"\n{len(assessments)} drug(s): " + ", ".join(f"{k} {v}" for k, v in sorted(by.items()))
          + f"; a first pass at {cfg['max_results']} lists "
          f"{sum(a.first_pass_gain for a in assessments)} more popPK/PKPD hit(s)", file=out)


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    src = ap.add_mutually_exclusive_group(required=True)
    src.add_argument("--drug", action="append")
    src.add_argument("--source", help="a panel or selector for paths.resolve_source_dirs")
    ap.add_argument("--dry-run", action="store_true",
                    help="report what paging would do; fetch and score nothing")
    ap.add_argument("--backend", help="triage LLM backend (default: the pipeline default)")
    ap.add_argument("--model")
    ap.add_argument("--ollama-url")
    ap.add_argument("--ncbi-key")
    args = ap.parse_args(argv)
    cfg = settings()
    if args.source:
        dirs = [Path(d) for d in paths.resolve_source_dirs(args.source)]
    else:
        dirs = [paths.find_drug_dir(d.strip().lower().replace(" ", "_")) for d in args.drug]
    if args.dry_run:
        report([assess(d, cfg) for d in dirs], cfg)
        return 0
    # the scholar's own step: page, reformulate once if exhausted, download what was added
    from pharmacolib.pk.scholar_agent import page_if_few_relevant
    for d in dirs:
        page_if_few_relevant(paths.entity_name(d), Path(d) / "papers", ncbi_key=args.ncbi_key,
                             backend=args.backend, model=args.model, ollama_url=args.ollama_url)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
