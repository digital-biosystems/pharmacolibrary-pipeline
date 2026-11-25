#!/usr/bin/env python3
"""
literature/license.py — record each paper's open-access licence in its metadata.

WHY

The RAG chunk store carries the papers' full text, and a public repository cannot carry
that unless the paper's licence allows redistribution. Nothing in the pipeline knew the
licence: download.py records where a PDF came from (pdf_source) but not what the reader
is allowed to do with it. This step asks Unpaywall (best_oa_location.license, oa_status),
then Europe PMC (license, isOpenAccess) for the rest, and writes the answer into the
paper's {stem}_metadata.yaml — the canonical per-paper record, so export/sqlite.py picks
it up deterministically and export-demo.py can decide per chunk what may ship in clear.

    license:         cc-by | cc-by-nc-nd | cc0 | publisher-specific-oa | none | unknown
    oa_status:       gold | hybrid | green | bronze | closed        (Unpaywall's vocabulary)
    license_source:  unpaywall | europepmc
    license_checked: 2026-09-15

`is_redistributable(license)` is the one rule everything else applies: a Creative Commons
licence or public domain may be copied into a public repository; anything else
("publisher-specific-oa", "implied-oa", bronze OA with no licence, closed, unknown) may
not, however freely the PDF was downloadable.

    python -m pharmacolib.literature.license --source ddd
    python -m pharmacolib.literature.license --drug tolvaptan --force
    python -m pharmacolib.literature.license --source all --with-text   # only papers the chunk store quotes
    python -m pharmacolib.literature.license --source all --since 2026-11-07 --memo logs/license-lookups.jsonl
    python -m pharmacolib.literature.license --source all --since 2026-11-07 --only-license unknown,none

--with-text restricts the lookup to papers with extracted full text or tables — the only
ones whose licence decides anything (a paper that is just a PubMed hit contributes no
verbatim text). Across the KB that is ~10k of 48k papers, at one polite request a second.

--since DATE rechecks every copy not checked on or after DATE, so a stopped recheck resumes where it
ended. --memo keeps each answer by paper in a JSONL file, so a paper held by many drugs is asked
once. --only-license limits a run to copies whose stored licence is one of the values given; a copy
with no licence recorded yet is not among them. A licence that changes is logged as `[license-change]`.
An answer of "unknown" never replaces a licence already recorded (other than "unknown"): the paper
keeps its licence, oa_status and license_evidence, only license_checked moves, and the line is
logged as `[license-kept]`.
When Unpaywall gives no answer because of a failed request, a paper Europe PMC cannot give a licence
for keeps its record until a later run, and `[license-failed]` names the reason.
"""
from __future__ import annotations

import argparse
import datetime as dt
import json
import os
from pathlib import Path

import yaml

from pharmacolib import paths
from pharmacolib.literature import download
from pharmacolib.literature.download import (UNPAYWALL_URL, _CONTACT_EMAIL, _TRANSIENT_STATUS,
                                                      _epmc_cache, _europepmc_core, _get, epmc_prefetch)

REDISTRIBUTABLE_PREFIXES = ("cc-", "cc0", "pd", "public-domain", "public domain")


def is_redistributable(license: str | None) -> bool:
    """May text under this licence be copied into a public repository? Creative Commons
    (any variant — NC and ND still permit verbatim non-commercial redistribution) and
    public domain: yes. Everything else, including 'unknown' and None: no."""
    lic = (license or "").strip().lower()
    return bool(lic) and lic.startswith(REDISTRIBUTABLE_PREFIXES)


OPEN_ACCESS_STATUSES = ("gold", "hybrid", "green", "bronze", "diamond")
TEXT_CLASSES = ("redistribute", "redistribute-nd", "cite", "closed")


def text_class(license: str | None, oa_status: str | None = None) -> str:
    """What a paper's text may do outside the project:

        redistribute     CC (no ND) or public domain: the text may be copied and shared
        redistribute-nd  CC with NoDerivatives: verbatim copies only (format changes allowed)
        cite             readable open access without a reuse licence (publisher-specific-oa,
                         other-oa, or an open-access status with no licence recorded): short
                         excerpts with their source, nothing more
        closed           everything else, 'unknown' and 'none' included

    Same rule as is_redistributable for the first two; it adds the open-access papers whose
    licence does not permit reuse, which a demo may still quote."""
    lic = (license or "").strip().lower()
    if is_redistributable(lic):
        return "redistribute-nd" if lic.startswith("cc") and "-nd" in lic else "redistribute"
    if lic in ("publisher-specific-oa", "other-oa", "implied-oa", "author-manuscript"):
        return "cite"
    oa = (oa_status or "").strip().lower()
    if lic in ("", "unknown") and oa in OPEN_ACCESS_STATUSES:
        return "cite"
    return "closed"


def _norm(lic: str | None) -> str | None:
    if not lic:
        return None
    lic = str(lic).strip().lower()
    # Europe PMC spells them "cc by-nc-nd", Unpaywall "cc-by-nc-nd"; one form for both.
    if lic.startswith("cc "):
        lic = "cc-" + lic[3:].replace(" ", "-")
    return lic or None


class Unanswered(Exception):
    """The source could not be asked or failed; its silence says nothing about the paper."""


def lookup_unpaywall(doi: str) -> dict | None:
    """Unpaywall's answer; None when it does not know the DOI."""
    resp = _get(UNPAYWALL_URL.format(doi=doi), bucket="web", params={"email": _CONTACT_EMAIL})
    if resp is None or resp.status_code in _TRANSIENT_STATUS:
        raise Unanswered(doi)
    if not resp.ok:
        return None
    try:
        j = resp.json()
    except ValueError:
        return None
    best = j.get("best_oa_location") or {}
    lic = _norm(best.get("license"))
    if not lic and not j.get("is_oa"):
        lic = "none"
    locs = []
    for loc in (j.get("oa_locations") or []):
        locs.append({k: v for k, v in {
            "url": loc.get("url_for_pdf") or loc.get("url"),
            "license": _norm(loc.get("license")),
            "version": loc.get("version"),
            "host_type": loc.get("host_type"),
        }.items() if v})
    return {"license": lic or "unknown", "oa_status": j.get("oa_status") or "closed",
            "license_source": "unpaywall", "locations": locs}


def lookup_europepmc(pmid: str | None, doi: str | None) -> dict | None:
    core = _europepmc_core(pmid or "", doi or "")
    if not core:
        return None
    lic = _norm(core.get("license"))
    is_oa = str(core.get("isOpenAccess", "N")).upper() == "Y"
    if not lic:
        lic = "unknown" if is_oa else "none"
    return {"license": lic, "oa_status": "gold" if is_oa else "closed",
            "license_source": "europepmc", "pmcid": core.get("pmcid") or None}


def lookup(doi: str | None, pmid: str | None) -> dict | None:
    """Unpaywall first (it carries the licence string for most OA papers), Europe PMC
    when Unpaywall has nothing or no DOI exists. None when nothing can be said: a failed Unpaywall
    request followed by no licence from Europe PMC is not evidence that the paper has none."""
    unanswered = False
    try:
        out = lookup_unpaywall(doi) if doi else None
    except Unanswered:
        out, unanswered = None, True
    if out and out["license"] not in ("unknown", "none"):
        return out
    epmc = lookup_europepmc(pmid, doi)
    if epmc and epmc["license"] not in ("unknown", "none"):
        return epmc
    if unanswered:
        return None
    return out or epmc


def _url_key(u: str | None) -> str:
    """host + path of a URL, scheme/www/query/trailing slash dropped: two spellings of the same
    file compare equal."""
    from urllib.parse import urlsplit
    sp = urlsplit((u or "").strip().lower())
    return (sp.netloc.removeprefix("www.") + sp.path.rstrip("/")) if sp.netloc else ""


def _pmcid(u: str | None) -> str | None:
    """'PMC3029819' from a PMC / Europe PMC / OA-bucket URL (version suffix '.1' dropped)."""
    import re
    m = re.search(r"pmc(\d{4,9})", (u or "").lower())
    return f"PMC{m.group(1)}" if m else None


# Sources whose copy cannot be tied to an open-access location by provenance alone. A file from
# one of these is redistributable only when its URL matches a location whose licence is known.
UNVERIFIABLE_SOURCES = ("fallback", "manual", "publisher_direct", "none", "")


def file_licence(meta: dict, res: dict) -> dict:
    """The licence of the FILE held, not of the paper.

    Unpaywall's licence belongs to the paper's best open-access location, which may be a
    repository copy or another version than the PDF this KB downloaded. The file's own licence
    is known only when
      * its download URL matches an Unpaywall location (basis ``location_url_match``: that
        location's licence), or
      * it came from Europe PMC / the PMC open-access bucket and Europe PMC gave the article a
        licence (basis ``pmc_oa``).
    Anything else (a ``fallback`` / ``manual`` / ``publisher_direct`` copy, an unmatched URL) has
    file_license ``None`` and basis ``unverified``; no file is shared on that. Returns the mapping
    stored as ``license_evidence`` in {stem}_metadata.yaml."""
    src = str(meta.get("pdf_source") or "").strip().lower()
    url = str(meta.get("pdf_url") or "").strip()
    ev = {"file_source": src or "none", "file_url": url, "paper_license": res.get("license"),
          "paper_license_source": res.get("license_source")}
    if src in ("none", "") or not meta.get("downloaded_at"):
        return {**ev, "basis": "no_file", "file_license": None}
    key = _url_key(url)
    for loc in res.get("locations") or []:
        if key and _url_key(loc.get("url")) == key:
            return {**ev, "basis": "location_url_match", "file_license": loc.get("license"),
                    "version": loc.get("version"), "host_type": loc.get("host_type")}
    # A PMC copy is fetched from the PMC OA bucket or Europe PMC's render URL, while Unpaywall
    # lists the same article under an ncbi/europepmc landing URL: the PMCID ties them together.
    pmc = _pmcid(url)
    if pmc:
        for loc in res.get("locations") or []:
            if _pmcid(loc.get("url")) == pmc and loc.get("license"):
                return {**ev, "basis": "pmcid_match", "file_license": loc.get("license"),
                        "version": loc.get("version"), "host_type": loc.get("host_type"),
                        "pmcid": pmc}
    if res.get("license_source") == "europepmc" and res.get("license") not in (None, "unknown", "none") \
            and (src == "europepmc" or "ncbi.nlm.nih.gov" in url or "pmc-oa-opendata" in url
                 or "europepmc.org" in url or "ebi.ac.uk" in url):
        return {**ev, "basis": "pmc_oa", "file_license": res["license"], "pmcid": res.get("pmcid")}
    return {**ev, "basis": "unverified", "file_license": None}


def stems_with_text(d: Path) -> set[str]:
    """Papers whose text reaches the chunk store: a GROBID TEI or an extracted table
    (rag/chunk.py reads exactly these)."""
    edir = d / "extracted"
    if not edir.is_dir():
        return set()
    stems = {f.name[:-len("_extracted.tei.xml")] for f in edir.glob("*_extracted.tei.xml")}
    stems |= {f.name[:f.name.find("_table_")] for f in edir.glob("*_table_*.md")}
    return stems


def _paper_key(doi: str | None, pmid: str | None) -> str | None:
    return doi.lower() if doi else (f"pmid:{pmid}" if pmid else None)


def load_memo(path: Path, since: str | None = None) -> dict[str, dict]:
    """Paper key → its answer, keeping answers from `since` on; empty when the file is absent."""
    if not path.is_file():
        return {}
    memo = {}
    for line in path.read_text(encoding="utf-8").splitlines():
        if line.strip():
            row = json.loads(line)
            if not since or row["checked"] >= since:
                memo[row.pop("key")] = row
    return memo


def _write_meta(path: Path, meta: dict) -> None:
    """Replaced in one step, so a stopped run cannot leave half a metadata file."""
    tmp = path.with_name(path.name + ".tmp")
    tmp.write_text(yaml.dump(meta, allow_unicode=True, sort_keys=False, default_flow_style=False))
    os.replace(tmp, path)


def _read_meta(path: Path) -> dict | None:
    """The metadata mapping; None when the file cannot be read as one."""
    try:
        meta = yaml.safe_load(path.read_text()) or {}
    except (yaml.YAMLError, UnicodeDecodeError, OSError):
        return None
    return meta if isinstance(meta, dict) else None


def _keeps_known(meta: dict, res: dict) -> bool:
    """True when the answer is 'unknown' but the metadata already records a licence other than
    'unknown': a source that no longer names a licence does not revoke the one it named before."""
    new = str(res.get("license") or "").strip().lower()
    stored = str(meta.get("license") or "").strip().lower()
    return new == "unknown" and stored not in ("", "unknown")


def process_dir(d: Path, *, force: bool = False, dry_run: bool = False, with_text: bool = False,
                since: str | None = None, memo: dict[str, dict] | None = None,
                memo_path: Path | None = None, only: set[str] | None = None) -> dict:
    st = {"papers": 0, "looked_up": 0, "redistributable": 0, "no_id": 0, "failed": 0, "skipped": 0,
          "changed": 0, "kept": 0, "unreadable": 0, "from_memo": 0}
    keep = stems_with_text(d) if with_text else None
    memo = {} if memo is None else memo
    today = str(dt.date.today())
    todo = []
    for meta_path in sorted((d / "papers").glob("*_metadata.yaml")):
        stem = meta_path.name[:-len("_metadata.yaml")]
        if keep is not None and stem not in keep:
            st["skipped"] += 1
            continue
        meta = _read_meta(meta_path)
        if meta is not None and only is not None and str(meta.get("license") or "").strip().lower() not in only:
            st["skipped"] += 1
            continue
        st["papers"] += 1
        if meta is None:
            st["unreadable"] += 1
            continue
        done = str(meta.get("license_checked") or "") >= since if since else (meta.get("license") and not force)
        if done:
            st["redistributable"] += is_redistributable(meta.get("license"))
            continue
        doi, pmid = (meta.get("doi") or "").strip() or None, str(meta.get("pmid") or "").strip() or None
        if not doi and not pmid:
            st["no_id"] += 1
            if not dry_run:
                # nothing to ask with, so a licence recorded earlier stands
                if not meta.get("license"):
                    meta.update({"license": "unknown", "oa_status": "closed", "license_source": "none"})
                meta["license_checked"] = today
                _write_meta(meta_path, meta)
            continue
        if dry_run:
            st["looked_up"] += 1
            continue
        todo.append((meta_path, meta, doi, pmid))

    asked = [{"pmid": pmid, "doi": doi} for _, _, doi, pmid in todo if _paper_key(doi, pmid) not in memo]
    if asked:
        epmc_prefetch(asked)
    for meta_path, meta, doi, pmid in todo:
        key = _paper_key(doi, pmid)
        res = memo.get(key)
        if res is not None:
            st["from_memo"] += 1
        else:
            transient_before = download._transient_failures
            res = lookup(doi, pmid)
            if res is None:
                st["failed"] += 1
                why = download._last_transient if download._transient_failures != transient_before \
                    else "no source knows the paper or answered"
                print(f"[license-failed] {d.name}/{meta_path.name[:-len('_metadata.yaml')]}: {why}", flush=True)
                continue
            res = {**res, "checked": today}
            memo[key] = res
            if memo_path:
                with memo_path.open("a", encoding="utf-8") as fh:
                    fh.write(json.dumps({"key": key, **res}, ensure_ascii=False) + "\n")
            st["looked_up"] += 1
        fields = {k: res[k] for k in ("license", "oa_status", "license_source")}
        old = (meta.get("license"), meta.get("oa_status"))
        if _keeps_known(meta, res):
            # an "unknown" answer says nothing about the licence: the one recorded earlier stands,
            # with its evidence; only the check date moves, so a resumed run does not ask again
            st["kept"] += 1
            st["redistributable"] += is_redistributable(meta.get("license"))
            print(f"[license-kept] {d.name}/{meta_path.name[:-len('_metadata.yaml')]}: "
                  f"{old[0]} ({old[1]}) kept; {fields['license_source']} now says "
                  f"{fields['license']} ({fields['oa_status']})", flush=True)
            meta["license_checked"] = today
            _write_meta(meta_path, meta)
            continue
        st["redistributable"] += is_redistributable(fields["license"])
        if meta.get("license") and old != (fields["license"], fields["oa_status"]):
            st["changed"] += 1
            print(f"[license-change] {d.name}/{meta_path.name[:-len('_metadata.yaml')]}: "
                  f"{old[0]} ({old[1]}) -> {fields['license']} ({fields['oa_status']}) "
                  f"{fields['license_source']}", flush=True)
        meta.update(fields)
        meta["license_evidence"] = file_licence(meta, res)
        meta["license_checked"] = today
        _write_meta(meta_path, meta)
    _epmc_cache.clear()      # full records with abstracts: one drug's would fill memory across the KB
    return st


def refresh_evidence(d: Path, memo: dict[str, dict]) -> int:
    """Re-derive license_evidence from stored answers (no network): after a change to
    file_licence, or for papers looked up before the field existed. Returns files rewritten."""
    n = 0
    for meta_path in sorted((d / "papers").glob("*_metadata.yaml")):
        meta = _read_meta(meta_path)
        if not meta:
            continue
        doi, pmid = (meta.get("doi") or "").strip() or None, str(meta.get("pmid") or "").strip() or None
        res = memo.get(_paper_key(doi, pmid) or "")
        if res is None or _keeps_known(meta, res):
            continue
        ev = file_licence(meta, res)
        if ev != meta.get("license_evidence"):
            meta["license_evidence"] = ev
            _write_meta(meta_path, meta)
            n += 1
    return n


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--source", default="ddd")
    ap.add_argument("--drug", metavar="NAME")
    ap.add_argument("--force", action="store_true", help="re-query papers that already have a licence")
    ap.add_argument("--dry-run", action="store_true", help="count what would be queried; write nothing")
    ap.add_argument("--with-text", action="store_true",
                    help="only papers with extracted full text or tables (the ones the store quotes)")
    ap.add_argument("--since", metavar="YYYY-MM-DD",
                    help="recheck every copy not checked on or after this date; a rerun resumes")
    ap.add_argument("--memo", type=Path, help="JSONL of answers by paper: a paper in many drugs is asked once")
    ap.add_argument("--only-license", metavar="A,B",
                    help="only copies whose stored licence is one of these, e.g. unknown,none")
    ap.add_argument("--refresh-evidence", action="store_true",
                    help="re-derive license_evidence from --memo answers only; no lookups")
    args = ap.parse_args()

    if args.refresh_evidence:
        if not args.memo:
            ap.error("--refresh-evidence needs --memo")
        memo = load_memo(args.memo)
        n = sum(refresh_evidence(d, memo) for d in paths.resolve_source_dirs(args.source, drug=args.drug))
        print(f"[license] evidence refreshed in {n} metadata file(s) from {len(memo)} stored answers")
        return 0
    only = {x.strip().lower() for x in args.only_license.split(",") if x.strip()} if args.only_license else None
    dirs = paths.resolve_source_dirs(args.source, drug=args.drug)
    memo = load_memo(args.memo, args.since) if args.memo else {}
    if args.memo:
        args.memo.parent.mkdir(parents=True, exist_ok=True)
    tot: dict[str, int] = {}
    for d in dirs:
        st = process_dir(d, force=args.force, dry_run=args.dry_run, with_text=args.with_text,
                         since=args.since, memo=memo, memo_path=args.memo, only=only)
        for k, v in st.items():
            tot[k] = tot.get(k, 0) + v
        print(f"[license] {d.name}: papers={st['papers']} looked_up={st['looked_up']} "
              f"redistributable={st['redistributable']} no_id={st['no_id']} failed={st['failed']}",
              flush=True)
    print(f"[license] total: " + " ".join(f"{k}={v}" for k, v in tot.items())
          + ("  (dry run)" if args.dry_run else ""))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
