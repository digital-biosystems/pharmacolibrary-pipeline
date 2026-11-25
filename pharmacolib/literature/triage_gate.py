"""literature/triage_gate.py — keep clearly irrelevant papers from being downloaded, judged
from their title and abstract.

A listed paper is NOT downloaded when all of these hold:
  * its abstract is real (literature.abstract_quality) — without one only the full text can
    tell, so the paper is downloaded and the full-text screen decides;
  * the title/abstract triage (pk.screen.triage_abstracts, version 2) scored it at or below
    its domain's cut-off in EVERY domain whose query listed it (popPK, PD, PGx) — a paper
    listed by the PD query is kept on its PD score even when its popPK score is 0. The
    cut-off is triage_skip_max (thresholds.yaml, default 1) for popPK and PD and
    triage_skip_max_pgx (default 0) for PGx: PGx reviews score 1 on their abstract yet often
    carry a gene-drug effect the full-text PGx screen keeps;
  * it is not exempt: a curated truth paper, a ClinPGx guideline citation, an imported PDF,
    a paper queued in _wanted_pdfs.yaml, or one listed only by a query with no domain here.

It still gets its metadata record (title, abstract) as a metadata-only paper, stamped
`skipped_by_triage`, so abstract-level readers keep seeing it. --force / --redownload in
download ignore the gate; PK_TRIAGE_GATE=0 turns it off; it is off for toxins (the triage
prompt asks a drug's questions).

Measured on 286 ddd papers that have a full-text relevance score (2026-11-03, qwen3.8-27b,
popPK-only triage): skipping scores 0-1 skipped 174 papers (170 irrelevant by full text);
of the four relevant ones lost, one had no abstract (now downloaded) and one was a PD paper
(now kept on its PD score).

  python -m pharmacolib.literature.triage_gate --source ddd         # report only
  python -m pharmacolib.literature.triage_gate --source ddd --triage   # score first
"""
from __future__ import annotations

import argparse
import os
import sys
from pathlib import Path

import yaml

from pharmacolib import paths
from pharmacolib.config_loader import THRESHOLDS

TRIAGE_FILE = "_pk_abstract_triage.yaml"
TRIAGE_VERSION = 2
WANTED_FILE = "_wanted_pdfs.yaml"

_POPPK = {"population_pk", "fallback_custom", "supplementary_code", "pkpd_modeling",
          "combination_pk", "pharmacokinetics"}
_PD = {"pkpd_modeling", "pd_effect", "pharmacodynamics"}
_PGX = {"pharmacogenomics", "pgx_pk_effect", "pgx_poppk"}


def skip_max(domain: str | None = None) -> int:
    """The highest triage score that still skips a paper, for *domain* (poppk, pd, pgx)."""
    t = THRESHOLDS or {}
    base = int(t.get("triage_skip_max", 1))
    if domain == "pgx":
        return int(t.get("triage_skip_max_pgx", min(base, 0)))
    return base


def enabled() -> bool:
    if os.environ.get("PK_TRIAGE_GATE", "1").strip().lower() in ("0", "false", "no", "off"):
        return False
    return not paths.toxin_mode()


def domains_of(qtype: str) -> set[str] | None:
    """The domains a query type serves; None for a type the gate must never act on."""
    t = str(qtype or "")
    out = set()
    if t in _POPPK or t.startswith(("fallback_pk", "fallback_broad")):
        out.add("poppk")
    if t in _PD or t.startswith("fallback_pd"):
        out.add("pd")
    if t in _PGX:
        out.add("pgx")
    return out or None


def article_key(a: dict) -> str:
    return (str(a.get("pmid") or "").strip()
            or str(a.get("doi") or "").strip().lower())


def _load(path: Path) -> dict:
    if not path.is_file():
        return {}
    try:
        return yaml.safe_load(path.read_text(encoding="utf-8")) or {}
    except (OSError, yaml.YAMLError):
        return {}


def listed(record: dict) -> dict[str, tuple[dict, set[str] | None]]:
    """{article key: (article, domains)}; domains None when any listing query is exempt."""
    out: dict = {}
    for q in (record or {}).get("queries") or []:
        dom = domains_of(q.get("type"))
        for a in q.get("articles") or []:
            k = article_key(a)
            if not k:
                continue
            art, prev = out.get(k, (a, set()))
            if prev is None or dom is None:
                out[k] = (art, None)
            else:
                out[k] = (art, prev | dom)
    return out


def exempt_keys(drug_dir: Path) -> set[str]:
    """PMIDs/DOIs never skipped: curated truth papers and papers queued as wanted."""
    pdir = Path(drug_dir) / "papers"
    keys: set[str] = set()
    stems: set[str] = set()
    try:
        from pharmacolib.evaluation.truth import truth_paper_stems
        stems |= set(truth_paper_stems(paths.entity_name(Path(drug_dir))) or ())
    except Exception:
        pass
    wanted = _load(pdir / WANTED_FILE)
    for e in (wanted.get("papers") if isinstance(wanted.get("papers"), list)
              else wanted.values() if isinstance(wanted, dict) else []):
        if isinstance(e, dict):
            for f in ("pmid", "doi"):
                v = str(e.get(f) or "").strip().lower()
                if v:
                    keys.add(v)
            if e.get("stem"):
                stems.add(str(e["stem"]))
    for stem in stems:
        m = _load(pdir / f"{stem}_metadata.yaml")
        for f in ("pmid", "doi"):
            v = str(m.get(f) or "").strip().lower()
            if v:
                keys.add(v)
    return keys


def has_pdf_keys(pdir: Path) -> set[str]:
    """PMIDs/DOIs of papers whose PDF is already on disk (nothing to gate)."""
    out: set[str] = set()
    for meta in pdir.glob("*_metadata.yaml"):
        stem = meta.name[: -len("_metadata.yaml")]
        if not (pdir / f"{stem}.pdf").is_file():
            continue
        m = _load(meta)
        for f in ("pmid", "doi"):
            v = str(m.get(f) or "").strip().lower()
            if v:
                out.add(v)
    return out


def skip_map(drug_dir: Path, record: dict | None = None, limit: int | None = None
             ) -> dict[str, str]:
    """{article key: reason} for the papers download should not fetch. *limit* overrides
    every domain's cut-off (skip_max) with one value."""
    if not enabled():
        return {}
    drug_dir = Path(drug_dir)
    pdir = drug_dir / "papers"
    if record is None:
        record = _load(pdir / "pubmed_results.yaml")
    lim = {d: (skip_max(d) if limit is None else limit) for d in ("poppk", "pd", "pgx")}
    tri = _load(pdir / TRIAGE_FILE)
    exempt = exempt_keys(drug_dir)
    out: dict[str, str] = {}
    for k, (a, domains) in listed(record).items():
        if domains is None or k in exempt or str(a.get("doi") or "").strip().lower() in exempt:
            continue
        t = tri.get(k)
        if not isinstance(t, dict) or t.get("triage_version") != TRIAGE_VERSION:
            continue
        if not t.get("real_abstract"):
            continue
        scores = t.get("scores") or {}
        if any(d not in scores for d in domains):
            continue
        if all(int(scores[d]) <= lim[d] for d in domains):
            out[k] = "triage " + ", ".join(f"{d} {scores[d]} <= {lim[d]}"
                                           for d in sorted(domains))
    return out


def to_triage(drug_dir: Path, record: dict | None = None) -> list[dict]:
    """Listed articles the gate could act on that have no current triage entry: not exempt,
    no PDF on disk, no version-2 triage."""
    drug_dir = Path(drug_dir)
    pdir = drug_dir / "papers"
    if record is None:
        record = _load(pdir / "pubmed_results.yaml")
    tri = _load(pdir / TRIAGE_FILE)
    exempt = exempt_keys(drug_dir) | has_pdf_keys(pdir)
    out = []
    for k, (a, domains) in listed(record).items():
        if domains is None or k in exempt:
            continue
        if str(a.get("doi") or "").strip().lower() in exempt:
            continue
        t = tri.get(k)
        if isinstance(t, dict) and t.get("triage_version") == TRIAGE_VERSION:
            continue
        out.append(a)
    return out


def triage_before_download(drug: str, *, backend: str | None = None, model: str | None = None,
                           ollama_url: str | None = None) -> int:
    """Triage the listed papers the gate could act on, so download can apply it. Returns how
    many were sent. Never raises: without scores the gate simply skips nothing."""
    if not enabled():
        return 0
    try:
        drug_dir = paths.find_drug_dir(drug)
        arts = to_triage(drug_dir)
        if not arts:
            return 0
        from pharmacolib.llm_defaults import DEFAULT_BACKEND
        from pharmacolib.pk.screen import triage_abstracts
        kw = {"backend": backend or DEFAULT_BACKEND, "model": model}
        if ollama_url:
            kw["ollama_url"] = ollama_url
        triage_abstracts(paths.entity_name(drug_dir), arts, **kw)
        return len(arts)
    except Exception as e:
        print(f"[triage_gate] {drug}: triage failed ({type(e).__name__}: {e}) — "
              f"nothing skipped for its papers", flush=True)
        return 0


def report(dirs: list[Path], out=sys.stdout) -> None:
    print(f"skip when every listing domain scores at or below its cut-off: "
          f"popPK/PD <= {skip_max()}, PGx <= {skip_max('pgx')}; "
          f"gate {'on' if enabled() else 'OFF'}", file=out)
    print(f"{'drug':22} {'listed':>6} {'no PDF':>6} {'triaged':>7} {'unreal':>6} "
          f"{'skip':>5}", file=out)
    tot = [0] * 5
    for d in dirs:
        pdir = Path(d) / "papers"
        record = _load(pdir / "pubmed_results.yaml")
        lst = listed(record)
        have = has_pdf_keys(pdir)
        nopdf = [k for k in lst if k not in have]
        tri = _load(pdir / TRIAGE_FILE)
        triaged = [k for k in nopdf if (tri.get(k) or {}).get("triage_version") == TRIAGE_VERSION]
        unreal = [k for k in triaged if not tri[k].get("real_abstract")]
        skip = [k for k in skip_map(d, record) if k not in have]
        row = [len(lst), len(nopdf), len(triaged), len(unreal), len(skip)]
        tot = [a + b for a, b in zip(tot, row)]
        print(f"{paths.entity_name(Path(d)):22} " + " ".join(
            f"{v:>{w}}" for v, w in zip(row, (6, 6, 7, 6, 5))), file=out)
    print(f"{'total':22} " + " ".join(f"{v:>{w}}" for v, w in zip(tot, (6, 6, 7, 6, 5))),
          file=out)


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    src = ap.add_mutually_exclusive_group(required=True)
    src.add_argument("--drug", action="append")
    src.add_argument("--source")
    ap.add_argument("--triage", action="store_true",
                    help="first score the untriaged papers the gate could act on (LLM calls)")
    ap.add_argument("--backend")
    ap.add_argument("--model")
    ap.add_argument("--ollama-url")
    args = ap.parse_args(argv)
    dirs = ([Path(d) for d in paths.resolve_source_dirs(args.source)] if args.source
            else [paths.find_drug_dir(d.strip().lower().replace(" ", "_")) for d in args.drug])
    if args.triage:
        for d in dirs:
            triage_before_download(paths.entity_name(d), backend=args.backend,
                                   model=args.model, ollama_url=args.ollama_url)
    report(dirs)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
