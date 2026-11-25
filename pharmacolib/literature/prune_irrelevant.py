"""Delete the PDFs and supplements of papers the relevance screens judged irrelevant, and keep
them from being downloaded again.

A paper is pruned when
  * the popPK relevance screen scored it irrelevant (papers/_pk_relevance.yaml, score below
    the download threshold — the flag download.py already skips on),
  * the PD relevance screen ALSO judged it not relevant (papers/_pd_relevance.yaml), and
  * no screen judged it relevant (PGx included) and no record, validation, review or truth
    file uses it.
The PGx screen has not run for most drugs, so it is not required — a paper it never read can be
pruned; one it called relevant cannot.

What goes: {stem}.pdf and the {stem}_supplement/ directory (or .zip). What stays: the
metadata, the abstract and extracted/ text — a later --force screen reads the same evidence and
gives the same verdict instead of re-judging an abstract. Each pruned stem is recorded in
papers/_pruned_irrelevant.yaml, which download.py and the supplement fetchers treat as a
permanent skip (whatever a later screen scores).

    python -m pharmacolib.literature.prune_irrelevant --all --dry-run
    python -m pharmacolib.literature.prune_irrelevant --all --exclude-source dbs,dph,dse
    python -m pharmacolib.literature.prune_irrelevant --drug clopidogrel
"""
from __future__ import annotations

import argparse
import re
import shutil
from datetime import datetime, timezone
from pathlib import Path

import yaml

from pharmacolib import paths
from pharmacolib.literature import download as dl

# stage files whose keys are papers the pipeline USES (a pruned PDF would break a rebuild)
_USED_RE = re.compile(r"_(interpret|validate|review|transcribe|locate|truth|crosscheck|xcheck)")


def _load(p: Path) -> dict:
    try:
        return yaml.safe_load(p.read_text(encoding="utf-8")) or {}
    except (OSError, yaml.YAMLError):
        return {}


def _size(p: Path) -> int:
    if p.is_file():
        return p.stat().st_size
    return sum(f.stat().st_size for f in p.rglob("*") if f.is_file()) if p.is_dir() else 0


def candidates(drug_dir: Path, threshold: int = dl.RELEVANCE_THRESHOLD_DEFAULT) -> list[dict]:
    """[{stem, files, bytes, pk_reason, pd_reason, pgx}] for one drug — see the module doc."""
    pdir = drug_dir / "papers"
    pk = _load(pdir / "_pk_relevance.yaml")
    if not pk:
        return []
    pd = _load(pdir / "_pd_relevance.yaml")
    pgx = _load(pdir / "_pgx_relevance.yaml")
    used: set[str] = set()
    for f in pdir.glob("_*.yaml"):
        if not _USED_RE.match(f.name):
            continue
        data = _load(f)
        if f.name.startswith("_review_params"):
            # the review gap-fill reads EVERY paper and keeps an entry per paper; only one it
            # took values from (secondary PD/PK descriptions, review tables) uses the PDF
            used |= {str(k).split("::")[0] for k, v in data.items()
                     if isinstance(v, dict) and (v.get("records") or v.get("record_count"))}
        else:
            used |= {str(k).split("::")[0] for k in data}
    out = []
    for pdf in sorted(pdir.glob("*.pdf")):
        s = pdf.stem
        e, d, g = pk.get(s), pd.get(s), pgx.get(s)
        if not isinstance(e, dict) or e.get("verdict") == "relevant":
            continue
        try:
            if int(e.get("score", 0) or 0) >= threshold:
                continue
        except (TypeError, ValueError):
            continue
        if not isinstance(d, dict) or d.get("verdict") != "not_relevant":
            continue
        if isinstance(g, dict) and g.get("verdict") == "relevant":
            continue
        if s in used:
            continue
        files = [pdf] + [p for p in (pdir / f"{s}_supplement", pdir / f"{s}_supplement.zip")
                         if p.exists()]
        out.append({"stem": s, "files": files, "bytes": sum(_size(p) for p in files),
                    "pk_reason": str(e.get("reason") or "")[:200],
                    "pd_reason": str(d.get("reason") or "")[:200],
                    "pgx": (g or {}).get("verdict") if isinstance(g, dict) else None})
    return out


def prune_drug(drug_dir: Path, *, dry_run: bool = False) -> tuple[int, int]:
    """Delete one drug's candidates and record them. Returns (papers, bytes)."""
    cands = candidates(drug_dir)
    if not cands or dry_run:
        return len(cands), sum(c["bytes"] for c in cands)
    pdir = drug_dir / "papers"
    ledger_path = pdir / dl.PRUNED_FILE
    ledger = _load(ledger_path)
    now = datetime.now(timezone.utc).isoformat(timespec="seconds")
    for c in cands:
        for p in c["files"]:
            shutil.rmtree(p) if p.is_dir() else p.unlink(missing_ok=True)
        ledger[c["stem"]] = {"pruned_at": now, "bytes": c["bytes"],
                             "files": [p.name for p in c["files"]],
                             "pk_reason": c["pk_reason"], "pd_reason": c["pd_reason"],
                             "pgx_verdict": c["pgx"]}
    tmp = ledger_path.with_suffix(".tmp")
    tmp.write_text(yaml.safe_dump(ledger, sort_keys=True, allow_unicode=True), encoding="utf-8")
    tmp.replace(ledger_path)
    return len(cands), sum(c["bytes"] for c in cands)


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0],
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    g = ap.add_mutually_exclusive_group(required=True)
    g.add_argument("--drug")
    g.add_argument("--source")
    g.add_argument("--all", action="store_true")
    ap.add_argument("--exclude-source", default="",
                    help="comma-separated panels/groups to leave alone (e.g. ones running now)")
    ap.add_argument("--dry-run", action="store_true")
    ap.add_argument("--verbose", action="store_true", help="list every pruned paper")
    a = ap.parse_args()
    if a.drug:
        dirs = [paths.find_drug_dir("drug_" + re.sub(r"[^a-z0-9]+", "_", a.drug.lower()).strip("_"))]
    elif a.source:
        dirs = paths.resolve_source_dirs(a.source)
    else:
        dirs = list(paths.iter_drug_dirs())
    skip = set()
    for src in filter(None, (s.strip() for s in a.exclude_source.split(","))):
        skip |= {d.name for d in paths.resolve_source_dirs(src) if d}
    n = b = drugs = 0
    for d in sorted({d for d in dirs if d}, key=lambda p: p.name):
        if d.name in skip:
            continue
        if a.verbose:
            for c in candidates(d):
                print(f"  {d.name}/{c['stem']}  {c['bytes'] / 1e6:.1f} MB  — {c['pk_reason'][:90]}")
        k, kb = prune_drug(d, dry_run=a.dry_run)
        if k:
            drugs += 1
            n += k
            b += kb
    verb = "would prune" if a.dry_run else "pruned"
    print(f"[prune-irrelevant] {verb} {n} paper(s), {b / 1e9:.2f} GB, in {drugs} drug(s)"
          + (f" (skipped {len(skip)} drug(s) of {a.exclude_source})" if skip else ""))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
