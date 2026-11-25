"""
refresh_upgraded.py — re-run the pipeline over papers that GAINED FULL TEXT since they were
last screened, and over nothing else.

THE PROBLEM
    scholar_agent stops early for a drug that already holds accepted PK records: "reusing N
    cached record(s) — skipping extraction". That is right almost always, and wrong in exactly
    one case — a paper the pipeline once saw only as an ABSTRACT (or never saw at all) now has
    a PDF on disk, because a later download pass reached it. Setting FALLBACK_DOWNLOAD_URL and
    re-running dg-B02A fetched 16 such PDFs; 13 were never screened, and the run's extraction
    totals did not move by a single record.

    `--force` would process them, but it also re-does every paper already extracted — the
    expensive majority. This module re-does only the papers whose evidence actually changed.

WHY NO --force IS NEEDED
    Each stage loop tests `only_stems` BEFORE it tests `force` (scholarv2.py:468-470), so
    force=True scoped by only_stems={stale} re-runs exactly those stems and leaves every other
    cached paper untouched.

WHAT COUNTS AS STALE
    Full text is on disk NOW, and the cached screen was made without it:
      * PK only — no entry in the screen cache at all. scholarv2's screen covers EVERY paper
        (include_metadata_only=True), so absence there really does mean "never seen". The PD
        and PGx screens run only on their own relevance-kept subset, so absence is normal
        there and is NOT treated as stale — otherwise every off-domain paper would look stale
        forever.
      * text_source == 'abstract-only' — a verdict reached on strictly less evidence.
      * reason == 'no extractable full text' — the PD/PGx marker for the same thing.
      * screened_at older than the metadata's downloaded_at — the general case, which also
        catches --redownload-pdf replacing a corrupt file.

    Re-screening can CHANGE an existing verdict, not merely add one: the model now reads the
    paper instead of its abstract. That is the point, but it means records can move as well as
    appear, so --dry-run reports what would be touched before anything is paid for.

    python -m pharmacolib.pk.refresh_upgraded --source dg-B02A --dry-run
    python -m pharmacolib.pk.refresh_upgraded --source dg-B02A
    python -m pharmacolib.pk.refresh_upgraded --drug aprotinin --domains pk,pd
"""
from __future__ import annotations

from pharmacolib.llm_defaults import ollama_host

from pharmacolib.llm_defaults import DEFAULT_BACKEND
import argparse
import os
from datetime import datetime, timezone
from pathlib import Path

import yaml

from pharmacolib import paths

# (relevance cache, screen cache) per domain. Both matter: screen only ever runs on the
# papers relevance kept, so absence from the screen cache means "not relevance-kept", NOT
# "never seen" — reading it as staleness flagged 84 papers for dg-B02A where 16 PDFs had
# actually arrived, and would have re-processed papers deliberately excluded.
# The third field says whether "no decision at all" counts as stale. Only PK scores every
# downloaded paper, so only there does absence mean "nothing has looked at this yet". PD and
# PGx run their OWN PubMed queries and score only what those return, so a paper outside that
# set was never in their scope — counting it stale flagged 186 papers for dg-B02A against
# PK's 29, and would have paid for PD/PGx passes over papers neither domain ever wanted.
_DOMAIN_FILES = {
    "pk":  ("_pk_relevance.yaml",  "_screenv2.yaml",  True),
    "pd":  ("_pd_relevance.yaml",  "_screenpd.yaml",  False),
    "pgx": ("_pgx_relevance.yaml", "_screenpgx.yaml", False),
}
DOMAINS = tuple(_DOMAIN_FILES)


def _load(path: Path) -> dict:
    if not path.is_file():
        return {}
    try:
        d = yaml.safe_load(path.read_text(encoding="utf-8"))
        return d if isinstance(d, dict) else {}
    except (OSError, yaml.YAMLError):
        return {}


def _has_full_text(drug_dir: Path, stem: str) -> bool:
    """A PDF on disk, or extracted full text already derived from one."""
    if (drug_dir / "papers" / f"{stem}.pdf").is_file():
        return True
    ex = drug_dir / "extracted"
    return ((ex / f"{stem}_extracted.tei.xml").is_file()
            or (ex / f"{stem}_extracted.txt").is_file())


def _downloaded_at(pdir: Path, stem: str) -> str:
    """When the full text arrived: the metadata's `downloaded_at`, else the PDF's mtime (UTC
    ISO). A PDF put into papers/ by hand has no `downloaded_at` (download never wrote one), so
    without the mtime it was never seen as new (tolvaptan Hines_2020)."""
    got = str((_load(pdir / f"{stem}_metadata.yaml") or {}).get("downloaded_at") or "")
    if got:
        return got
    try:
        return datetime.fromtimestamp((pdir / f"{stem}.pdf").stat().st_mtime,
                                      timezone.utc).isoformat()
    except OSError:
        return ""


def stale_stems(drug: str, domain: str = "pk") -> dict[str, str]:
    """{stem: reason} for papers whose most advanced cached decision predates their full text.

    Judged against the FURTHEST stage that actually reached the paper, because that is the
    decision full text could overturn: a screen verdict if it was screened, otherwise the
    relevance verdict, otherwise nothing has looked at it at all.
    """
    rel_file, screen_file, absence_is_stale = _DOMAIN_FILES[domain]
    drug_dir = paths.find_drug_dir_fuzzy(drug) or paths.find_drug_dir(drug)
    if not drug_dir or not drug_dir.is_dir():
        return {}
    pdir = drug_dir / "papers"
    screen = _load(pdir / screen_file)
    relevance = _load(pdir / rel_file)

    out: dict[str, str] = {}
    for pdf in sorted(pdir.glob("*.pdf")):
        stem = pdf.stem
        if not _has_full_text(drug_dir, stem):
            continue
        got = _downloaded_at(pdir, stem)

        entry = screen.get(stem)
        if isinstance(entry, dict):
            if str(entry.get("text_source", "")).strip() == "abstract-only":
                out[stem] = "screened on the abstract only"
            elif str(entry.get("reason", "")).strip() == "no extractable full text":
                out[stem] = "screened with no full text"
            else:
                seen = str(entry.get("screened_at") or "")
                if seen and got and got > seen:
                    out[stem] = f"full text newer than the screen ({got[:19]} > {seen[:19]})"
            continue

        rel = relevance.get(stem)
        if isinstance(rel, dict):
            scored = str(rel.get("scored_at") or "")
            if rel.get("relevant") is True:
                out[stem] = "judged relevant but never screened"
            elif scored and got and got > scored:
                # The relevance verdict was reached from the abstract alone and the full text
                # has landed since. That verdict is exactly what the paper can now overturn.
                out[stem] = f"full text newer than the relevance verdict ({got[:19]} > {scored[:19]})"
            continue

        if absence_is_stale:
            out[stem] = "never assessed"
    return out


def refresh_drug(drug: str, *, domains=("pk",), dry_run: bool = False, **kw) -> dict[str, int]:
    """Re-run the stale stems of *drug* for each domain. Returns {domain: n_stems}."""
    found = {d: stale_stems(drug, d) for d in domains}
    total = sum(len(v) for v in found.values())
    if not total:
        return {d: 0 for d in domains}

    for d, stems in found.items():
        for stem, why in sorted(stems.items()):
            print(f"  [{d}] {drug}/{stem}: {why}")
    if dry_run:
        return {d: len(v) for d, v in found.items()}

    pk_stems = set(found.get("pk") or {})
    if pk_stems:
        # The new PDFs have no TEI/text yet, so derive it first — no force needed, the
        # artifacts simply do not exist. Then screen->...->validate, scoped and forced.
        from pharmacolib.pk.scholar_agent import check_extracted
        from pharmacolib.pk import scholarv2
        check_extracted(drug, grobid_url=kw.get("grobid_url") or scholarv2.GROBID_DEFAULT_URL,
                        vision_backend=kw.get("vision_backend") or DEFAULT_BACKEND,
                        ollama_url=kw.get("vision_url") or kw.get("ollama_url"),
                        ollama_model=kw.get("vision_model"),
                        only_stems=pk_stems, charts=kw.get("charts", True), force=False)
        scholarv2.extract_pk_params_variant(
            drug, backend=kw.get("backend", DEFAULT_BACKEND), model=kw.get("model"),
            ollama_url=kw.get("ollama_url"), grobid_url=kw.get("grobid_url"),
            only_stems=pk_stems, force=True)

    for d, mod_name, fn_name in (("pd", "scholarpd", "scholarpd_agent_extract"),
                                 ("pgx", "scholarpgx", "scholarpgx_agent_extract")):
        stems = set(found.get(d) or {})
        if not stems:
            continue
        mod = __import__(f"pharmacolib.pk.{mod_name}", fromlist=[fn_name])
        getattr(mod, fn_name)(
            drug, backend=kw.get("backend", DEFAULT_BACKEND),
            model=kw.get("model") or mod.DEFAULT_PRIMARY_MODEL,
            ollama_url=kw.get("ollama_url") or os.environ.get(
                "OLLAMA_HOST", ollama_host()),
            only_stems=stems, force=True)

    return {d: len(v) for d, v in found.items()}


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    src = ap.add_mutually_exclusive_group(required=True)
    src.add_argument("--drug")
    src.add_argument("--source", help="a panel or dg-* group name")
    ap.add_argument("--domains", default="pk,pd,pgx")
    ap.add_argument("--dry-run", action="store_true",
                    help="list the stale papers and exit, processing nothing")
    ap.add_argument("--backend", default=DEFAULT_BACKEND)
    ap.add_argument("--model")
    ap.add_argument("--ollama-url", default=os.environ.get(
        "OLLAMA_HOST", ollama_host()))
    ap.add_argument("--grobid-url")
    args = ap.parse_args()

    domains = [d.strip() for d in args.domains.split(",") if d.strip() in _DOMAIN_FILES]
    if args.drug:
        drugs = [args.drug]
    else:
        # Same resolver scholar_agent_set uses, so --source accepts exactly the panel and
        # dg-* group names the rest of the pipeline does.
        drugs = [d.name[len("drug_"):] for d in paths.resolve_source_dirs(args.source)]

    grand = 0
    touched = 0
    for drug in drugs:
        n = refresh_drug(drug, domains=domains, dry_run=args.dry_run,
                         backend=args.backend, model=args.model,
                         ollama_url=args.ollama_url, grobid_url=args.grobid_url)
        got = sum(n.values())
        grand += got
        touched += bool(got)
    verb = "would refresh" if args.dry_run else "refreshed"
    print(f"\n[refresh_upgraded] {verb} {grand} stale paper(s) across {touched} drug(s) "
          f"of {len(drugs)}")


if __name__ == "__main__":
    main()
