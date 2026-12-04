"""docs/literature.py — the literature the pipeline screened: every paper it fetched for a drug or a
toxin, relevant or not, and how far each one went (abstract, PDF, full text, relevance verdict).

Counted from the knowledge base itself, not from the ledger rows (those reach only the panels and
run groups):

  pubmed      unique PMIDs the PubMed searches returned (papers/pubmed_results.yaml); a search
              matches more hits than it fetches, so `pubmed_hits` (the sum of the searches'
              hit counts, not unique) is kept beside it.
  papers      unique papers with a metadata file (papers/<stem>_metadata.yaml), keyed by DOI
              (lower case), else PMID, else <folder>/<stem>: a paper several drugs cite counts once.
  abstract    of those, the ones whose metadata carries an abstract.
  pdf         a PDF on disk; fulltext: text extracted from it (extracted/<stem>_extracted.txt).
  scored      an LLM relevance verdict in any domain (papers/_{pk,pd,pgx}_relevance.yaml; full
              text where there is one, else the abstract); relevant: relevant in at least one
              domain; not_relevant: scored and relevant in none. Per domain: scored_<d>,
              relevant_<d>.

The scopes are `drugs` (ATC and non-ATC), `toxins` and `total` (the union: a paper both a drug and
a toxin cite counts once). The About page renders `about_section`, the ledger `tiles`; the counts
are written to <docs>/data/literature.json so a reader can check them.
"""
from __future__ import annotations

import json
import os
from pathlib import Path

DOMAINS = ("pk", "pd", "pgx")
DATA_FILE = "literature.json"                    # in <docs>/data/
_memo: dict = {}


def _load_yaml(f: Path) -> dict:
    import yaml
    try:
        Loader = getattr(yaml, "CSafeLoader", yaml.SafeLoader)
        return yaml.load(f.read_text(encoding="utf-8"), Loader=Loader) or {}
    except Exception:                            # noqa: BLE001 — one unreadable file, not the walk
        return {}


def _meta_head(f: Path) -> tuple:
    """(doi, pmid, has_abstract) from the top-level keys of a metadata file, without parsing it."""
    doi = pmid = None
    ab = False
    try:
        with open(f, encoding="utf-8", errors="replace") as fh:
            for ln in fh:
                if ln.startswith("doi:"):
                    doi = ln[4:].strip().strip("'\"").lower() or None
                elif ln.startswith("pmid:"):
                    pmid = ln[5:].strip().strip("'\"") or None
                elif ln.startswith("abstract:"):
                    ab = len(ln.strip()) > len("abstract: ''")
    except OSError:
        pass
    return doi, pmid, ab


def _relevant(v: dict):
    """True / False for one relevance verdict (popPK writes `relevant`, PD and PGx `verdict`)."""
    if "relevant" in v:
        return bool(v.get("relevant"))
    if "verdict" in v:
        return v.get("verdict") == "relevant"
    return None


def folder(d: Path) -> dict:
    """One drug or toxin folder: {"pmids": [...], "hits": n, "papers": [(key, abstract, pdf,
    fulltext, {domain: relevant})]}."""
    d = Path(d)
    p, e = d / "papers", d / "extracted"
    out = {"pmids": [], "hits": 0, "papers": []}
    try:
        files = os.listdir(p)
    except OSError:
        return out
    if "pubmed_results.yaml" in files:
        for q in _load_yaml(p / "pubmed_results.yaml").get("queries") or []:
            try:
                out["hits"] += int(q.get("total_in_pubmed") or 0)
            except (TypeError, ValueError):
                pass
            out["pmids"] += [str(a["pmid"]) for a in q.get("articles") or []
                             if isinstance(a, dict) and a.get("pmid")]
    pdfs = {f[:-4] for f in files if f.endswith(".pdf")}
    try:
        txt = {f[:-len("_extracted.txt")] for f in os.listdir(e) if f.endswith("_extracted.txt")}
    except OSError:
        txt = set()
    rel: dict = {}
    for dom in DOMAINS:
        name = f"_{dom}_relevance.yaml"
        if name in files:
            for k, v in _load_yaml(p / name).items():
                if isinstance(v, dict):
                    rel.setdefault(str(k), {})[dom] = _relevant(v)
    for f in files:
        if not f.endswith("_metadata.yaml") or f.startswith("_"):
            continue
        stem = f[:-len("_metadata.yaml")]
        doi, pmid, ab = _meta_head(p / f)
        key = doi or (f"pmid:{pmid}" if pmid else f"{d.name}/{stem}")
        out["papers"].append((key, ab, stem in pdfs, stem in txt, rel.get(stem, {})))
    return out


def _blank() -> dict:
    return {"pubmed": 0, "pubmed_hits": 0, "papers": 0, "abstract": 0, "pdf": 0, "fulltext": 0,
            "scored": 0, "relevant": 0, "not_relevant": 0,
            **{f"{k}_{d}": 0 for d in DOMAINS for k in ("scored", "relevant")}}


def tally(by_scope: dict) -> dict:
    """{scope: counts} for `drugs`, `toxins` and their union `total` from {scope: [folder(), ...]}."""
    seen: dict = {}
    pmids: dict = {}
    hits: dict = {}
    for scope, folders in by_scope.items():
        u = seen.setdefault(scope, {})
        pm = pmids.setdefault(scope, set())
        for f in folders:
            pm.update(f["pmids"])
            hits[scope] = hits.get(scope, 0) + f["hits"]
            for key, ab, pdf, txt, rel in f["papers"]:
                x = u.setdefault(key, [False, False, False, {}])
                x[0] |= ab
                x[1] |= pdf
                x[2] |= txt
                for dom, ok in rel.items():
                    x[3][dom] = bool(x[3].get(dom)) or bool(ok)
    allp: dict = {}
    for u in seen.values():
        for key, x in u.items():
            y = allp.setdefault(key, [False, False, False, {}])
            for i in range(3):
                y[i] |= x[i]
            for dom, ok in x[3].items():
                y[3][dom] = bool(y[3].get(dom)) or ok
    seen["total"] = allp
    pmids["total"] = set().union(*pmids.values()) if pmids else set()
    hits["total"] = sum(hits.values())
    out = {}
    for scope, u in seen.items():
        c = _blank()
        c["pubmed"], c["pubmed_hits"] = len(pmids.get(scope, ())), hits.get(scope, 0)
        for ab, pdf, txt, rel in u.values():
            c["papers"] += 1
            c["abstract"] += ab
            c["pdf"] += pdf
            c["fulltext"] += txt
            if rel:
                c["scored"] += 1
                c["relevant" if any(rel.values()) else "not_relevant"] += 1
            for dom, ok in rel.items():
                c[f"scored_{dom}"] += 1
                c[f"relevant_{dom}"] += bool(ok)
        out[scope] = c
    return out


def census(*, workers: int = 8) -> dict:
    """The counts of the whole knowledge base ({drugs, toxins, total}); memoised per process, as
    the About page and the ledger both draw them."""
    if "census" in _memo:
        return _memo["census"]
    from pharmacolib import paths
    scopes = {"drugs": list(paths.iter_drug_dirs()), "toxins": list(paths.iter_toxin_dirs())}
    by_scope = {}
    for scope, dirs in scopes.items():
        try:
            from concurrent.futures import ProcessPoolExecutor
            with ProcessPoolExecutor(workers) as ex:
                by_scope[scope] = list(ex.map(folder, dirs, chunksize=50))
        except Exception:                        # noqa: BLE001 — no worker pool: walk in turn
            by_scope[scope] = [folder(d) for d in dirs]
    _memo["census"] = out = tally(by_scope)
    return out


def write(docs_dir: Path, counts: dict) -> Path:
    p = Path(docs_dir) / "data" / DATA_FILE
    p.parent.mkdir(parents=True, exist_ok=True)
    p.write_text(json.dumps(counts, indent=1, sort_keys=True) + "\n", encoding="utf-8")
    return p


def _v(x) -> str:
    return "—" if x is None else f"{int(x):,}"


_ROWS = (
    ("pubmed", "PubMed results fetched (unique PMIDs)"),
    ("papers", "Papers with metadata, relevant or not (unique)"),
    ("abstract", "… with an abstract"),
    ("pdf", "… with a PDF downloaded"),
    ("fulltext", "… with the full text extracted"),
    ("scored", "Papers given a relevance verdict by an LLM"),
    ("relevant", "… relevant to popPK, PD or PGx"),
    ("not_relevant", "… relevant to none"),
)


def about_section(c: dict, in_record: dict | None = None) -> str:
    """'## Literature screened': the counts of `census` per scope, and the papers behind the
    counted records (live numbers) as the funnel's last row."""
    if not c:
        return ""
    sc = ("drugs", "toxins", "total")
    t = ["| Literature | Drugs | Toxins | Total |", "|---|---:|---:|---:|"]
    t += [f"| {label} | " + " | ".join(_v(c[s][k]) for s in sc) + " |" for k, label in _ROWS]
    for dom, label in (("pk", "popPK"), ("pd", "PD"), ("pgx", "PGx")):
        t.append(f"| {label}: relevant / scored | "
                 + " | ".join(f"{c[s][f'relevant_{dom}']:,} / {c[s][f'scored_{dom}']:,}" for s in sc)
                 + " |")
    if in_record and all(in_record.get(s) is not None for s in sc):
        t.append("| Papers behind a counted record | "
                 + " | ".join(_v(in_record[s]) for s in sc) + " |")
    return ("## Literature screened\n\n"
            "Every paper the pipeline fetched for a drug or a toxin, the irrelevant ones included. "
            "A paper counts once per column by its DOI (else its PMID), however many drugs cite "
            "it; the total counts a paper cited by a drug and a toxin once. Relevance is judged on "
            "the full text where there is one, else on the abstract. The PubMed searches matched "
            f"{c['total']['pubmed_hits']:,} hits in all (not unique); only the top results of "
            "each search are fetched.\n\n" + "\n".join(t) + "\n\n")


def tiles(c: dict, in_record: int | None = None) -> list[tuple]:
    """The ledger's literature tiles (label, value, sub-line), over drugs and toxins together."""
    if not c:
        return []
    t = c["total"]
    rec = f" · {in_record:,}" if in_record is not None else ""
    return [
        ("Literature: papers · relevant" + (" · in a record" if rec else "") + " (unique)",
         f"{t['papers']:,} · {t['relevant']:,}{rec}",
         f"Drugs and toxins, irrelevant papers included; {t['scored']:,} given a relevance verdict"
         + ("; in a record: counted after review" if rec else "")),
        ("Literature: abstracts · PDFs · full texts (unique)",
         f"{t['abstract']:,} · {t['pdf']:,} · {t['fulltext']:,}",
         f"{t['pubmed']:,} unique PMIDs fetched from PubMed"),
    ]
