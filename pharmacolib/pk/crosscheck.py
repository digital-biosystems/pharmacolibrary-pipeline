"""
pk/crosscheck.py — run ONLY the two-model cross-check over drugs whose pipeline already ran.

The scholar's cross-check re-reads each paper with a second model of a different family
(scholarv2.secondary_for: a qwen primary is checked by gpt-oss:120b, a gpt-oss primary by
qwen3.8:27b-mtp-q8_0) and marks every extracted record 'confirmed' / 'unconfirmed'. A run
started with --no-xcheck — every dg-* group so far — has the records but not the verdicts.
This module adds them WITHOUT re-running screen/locate/transcribe/interpret/validate:

    python -m pharmacolib.pk.crosscheck --source dg-A07E
    python -m pharmacolib.pk.crosscheck --drug tolvaptan --domains pk,pd
    python -m pharmacolib.pk.crosscheck --source dg-A07E --model gpt-oss:120b   # flip the pair
    python -m pharmacolib.pk.crosscheck --source ddd --domains pk --only-blocked \
        --backend openai --xcheck-model gpt-5.6-luna     # tie-break what gpt-oss disputed

Per drug and domain it reads the primary cache (_interpretv2 / _interpretpd / _interpretpgx),
runs the second model over exactly those papers into the __xcheck-suffixed caches, writes the
verdicts (_xcheckv2.yaml / _crosscheckpd.yaml / _crosscheckpgx.yaml) and merges the
reliability block back into the primary cache. Drugs with no records are skipped in seconds,
so a whole group can be pointed at this and it only pays for what exists.

--model is the PRIMARY the records were extracted with (the cross-check model is derived from
it); the stamp inside _interpretv2.yaml is used when --model is omitted.
"""
from __future__ import annotations

from pharmacolib.llm_defaults import ollama_host

from pharmacolib.llm_defaults import DEFAULT_BACKEND
import argparse
import os
import time
from pathlib import Path

import yaml

from pharmacolib import paths
from pharmacolib.pk import scholarv2 as v2
from pharmacolib.pk import scholarpd, scholarpgx

DOMAINS = ("pk", "pd", "pgx")


def _log(msg: str) -> None:
    print(f"[crosscheck] {msg}", flush=True)


def _load(pdir: Path, name: str) -> dict:
    f = pdir / name
    if not f.is_file():
        return {}
    try:
        return yaml.safe_load(f.read_text(encoding="utf-8")) or {}
    except yaml.YAMLError:
        return {}


def _primary_model_of(interpreted: dict, fallback: str) -> str:
    """The model that produced these records, from interpret's own stamp."""
    for m in interpreted.values():
        if isinstance(m, dict):
            stamp = (m.get("provenance") or {}).get("model") or m.get("model")
            if stamp:
                return str(stamp)
    return fallback


def _blocked_only(pdir: Path, cache: str, interp: dict) -> dict:
    """The records an earlier reader DISPUTED — the tie-breaker's input.

    A second opinion is worth paying for where the first checker objected, not over records
    it already confirmed. 'block' is a structural disagreement, 'retry_primary' is the first
    reading extracting nothing where the checker found parameters; both are exactly the cases
    a stronger reader should settle. A record nothing has checked yet is NOT included — that
    is a first pass, not a tie-break."""
    f = pdir / cache
    if not f.is_file():
        return {}
    try:
        prev = yaml.safe_load(f.read_text(encoding="utf-8")) or {}
    except Exception:
        return {}
    disputed = {k for k, v in prev.items()
                if ((v or {}).get("cross_check") or {}).get("status_effect")
                in ("block", "retry_primary")}
    return {k: v for k, v in interp.items()
            if k in disputed or str(k).split("::")[0] in disputed}


def crosscheck_drug(drug: str, *, domains=DOMAINS, backend: str = DEFAULT_BACKEND,
                    model: str | None = None, secondary_model: str | None = None,
                    ollama_url: str | None = None, grobid_url: str | None = None,
                    force: bool = False, only_blocked: bool = False,
                    only_empty: bool = False,
                    only_keys: set[str] | None = None, tier: str = "all") -> dict:
    """Cross-check one drug's existing records. Returns {domain: n_records}.

    *only_keys* restricts the pass to named interpret keys — for repairing a specific set of
    records (a reader whose verdict was lost, a paper a curator disputes) without paying for
    the whole drug. *tier* ('all', 'fitted', 'review') restricts PK to one kind of record:
    'review' backfills the review-built records, which were consolidated after the scholar's
    own cross-check had already run and so were never checked at all."""
    pdir = v2.papers_dir(drug)
    ollama_url = ollama_url or ollama_host()
    grobid_url = grobid_url or v2.GROBID_DEFAULT_URL
    done = {}

    if "pk" in domains:
        interp = _load(pdir, v2.INTERPRET_FILE)
        if only_blocked:
            interp = _blocked_only(pdir, "_xcheckv2.yaml", interp)
        if only_empty:
            from pharmacolib.pk.xcheck_empty import empty_keys
            keep = empty_keys(pdir, "pk", interp)
            interp = {k: v for k, v in interp.items() if k in keep}
        if only_keys:
            interp = {k: v for k, v in interp.items() if k in only_keys}
        if interp:
            primary = model or _primary_model_of(interp, v2.DEFAULT_PRIMARY_MODEL)
            sec = secondary_model or v2.secondary_for(primary, backend=backend)
            # A review-built record has to be re-read by the REVIEW extractor, not by the popPK
            # one: the primary check re-runs screen/locate/transcribe, and a review screens as
            # is_poppk=no, so the secondary would report "no model" and every review record
            # would be flagged for a disagreement no reader actually had.
            fitted = {k: v for k, v in interp.items()
                      if ((v or {}).get("provenance") or {}).get("source") != "review-secondary"}
            reviewed = {k: v for k, v in interp.items() if k not in fitted}
            if tier == "review":
                fitted = {}
            elif tier == "fitted":
                reviewed = {}
            if not fitted and not reviewed:
                interp = {}
            else:
                _log(f"{drug} pk: {len(fitted)} fitted + {len(reviewed)} review record(s), "
                     f"{primary} × {sec}")
            xres = {}
            if fitted:
                xres = v2.second_cross_check(drug, fitted, primary_model=primary,
                                             secondary_model=sec, backend=backend,
                                             ollama_url=ollama_url, grobid_url=grobid_url,
                                             force=force)
            if reviewed:
                from pharmacolib.pk import review_params as _rp
                xres.update(_rp.second_cross_check_review(
                    drug, reviewed, primary_model=primary, secondary_model=sec,
                    backend=backend, ollama_url=ollama_url, grobid_url=grobid_url))
            # Stamp only the records this pass read: with tier='review' the fitted records
            # are in interp but not in xres, and the 'unchecked' stub replaced their verdicts.
            interp = {**fitted, **reviewed}
            v2._apply_cross_check_reliability(interp, xres)
            v2._stamp_interpret_cache(drug, interp)
            done["pk"] = len(interp)

    if "pd" in domains and (pdir / scholarpd.INTERPRET_FILE).is_file():
        interp = _load(pdir, scholarpd.INTERPRET_FILE)
        if only_blocked:
            interp = _blocked_only(pdir, scholarpd.XCHECK_FILE, interp)
        if only_empty:
            from pharmacolib.pk.xcheck_empty import empty_keys
            keep = empty_keys(pdir, "pd", interp)
            interp = {k: v for k, v in interp.items() if k in keep}
        if only_keys:
            interp = {k: v for k, v in interp.items() if k in only_keys}
        if interp:
            primary = model or _primary_model_of(interp, v2.DEFAULT_PRIMARY_MODEL)
            sec = secondary_model or v2.secondary_for(primary, backend=backend)
            # PD v3 records (the default PD path since 2026-10-01) were read in ONE whole-paper
            # call and have no staged screen/locate/transcribe caches: v2's staged check
            # re-screened '0/0 papers' for them and wrote a secondary_empty verdict for every
            # record. They get v3's own second reading; only v2 records take the staged path.
            v3 = {k: v for k, v in interp.items()
                  if ((v or {}).get("provenance") or {}).get("pd_version") == "v3"}
            staged = {k: v for k, v in interp.items() if k not in v3}
            _log(f"{drug} pd: {len(interp)} record(s) ({len(v3)} v3), {primary} × {sec}")
            if v3:
                from pharmacolib.pk import scholarpd_v3
                scholarpd_v3.cross_check_drug(drug, xcheck_backend=backend, xcheck_model=sec,
                                              xcheck_url=ollama_url, only_keys=set(v3),
                                              force=force)
            if staged:
                scholarpd.second_cross_check_pd(drug, staged, secondary_model=sec, backend=backend,
                                                ollama_url=ollama_url, grobid_url=grobid_url)
            done["pd"] = len(interp)

    if "pgx" in domains and (pdir / scholarpgx.INTERPRET_FILE).is_file():
        interp = _load(pdir, scholarpgx.INTERPRET_FILE)
        if only_blocked:
            interp = _blocked_only(pdir, scholarpgx.XCHECK_FILE, interp)
        if only_empty:
            from pharmacolib.pk.xcheck_empty import empty_keys
            keep = empty_keys(pdir, "pgx", interp)
            interp = {k: v for k, v in interp.items() if k in keep}
        if only_keys:
            interp = {k: v for k, v in interp.items() if k in only_keys}
        if interp:
            primary = model or _primary_model_of(interp, v2.DEFAULT_PRIMARY_MODEL)
            sec = secondary_model or v2.secondary_for(primary, backend=backend)
            _log(f"{drug} pgx: {len(interp)} record(s), {primary} × {sec}")
            scholarpgx.second_cross_check_pgx(drug, interp, secondary_model=sec, backend=backend,
                                              ollama_url=ollama_url, grobid_url=grobid_url)
            done["pgx"] = len(interp)

    if not done:
        _log(f"{drug}: no records in {','.join(domains)} — skipped")
    return done


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--source", default=None,
                    help="drug set: a dg-* / tg-* group, a panel (ddd, dbs, dph, dse) or 'all'")
    ap.add_argument("--drug", default=None, help="one drug (overrides --source)")
    ap.add_argument("--domains", default="pk,pd,pgx")
    ap.add_argument("--backend", default=DEFAULT_BACKEND)
    ap.add_argument("--model", default=None,
                    help="the PRIMARY model the records came from (default: interpret's own stamp)")
    ap.add_argument("--xcheck-model", default=None,
                    help="second reader (default: the other family — scholarv2.secondary_for)")
    ap.add_argument("--ollama-url", default=os.environ.get("OLLAMA_HOST"))
    ap.add_argument("--grobid-url", default=None)
    ap.add_argument("--start-from", default=None, help="resume at this drug (alphabetical)")
    ap.add_argument("--force", action="store_true", help="re-check papers already cross-checked")
    ap.add_argument("--keys", default=None,
                    help="comma-separated interpret keys to check (repair a named set of "
                         "records instead of the whole drug)")
    ap.add_argument("--only-blocked", action="store_true",
                    help="tie-breaker: only the records an earlier reader disputed "
                         "(status_effect block / retry_primary). Each reader keeps its own "
                         "slot in cross_check.readers, so this ADDS an opinion.")
    ap.add_argument("--only-empty", action="store_true",
                    help="only the records whose every second reader answered nothing "
                         "(pk.xcheck_empty); the new reader ADDS its opinion beside them")
    ap.add_argument("--tier", choices=("all", "fitted", "review"), default="all",
                    help="which PK records to check: 'review' does only the review-built ones "
                         "(consolidated after the scholar's own cross-check had run, so never "
                         "checked), 'fitted' only the primary extractions.")
    a = ap.parse_args()

    domains = tuple(d.strip() for d in a.domains.split(",") if d.strip())
    if a.drug:
        dirs = [paths.find_drug_dir(a.drug)]
    else:
        dirs = paths.resolve_source_dirs(a.source or "all")
    names = [paths.entity_name(d) for d in dirs if d is not None]
    if a.start_from:
        try:
            names = names[names.index(a.start_from):]
        except ValueError:
            pass
    _log(f"{len(names)} drug(s) · domains {','.join(domains)}")
    t0 = time.time()
    totals = {d: 0 for d in domains}
    for i, name in enumerate(names, 1):
        _log(f"=== [{i}/{len(names)}] {name} ===")
        try:
            got = crosscheck_drug(name, domains=domains, backend=a.backend, model=a.model,
                                  secondary_model=a.xcheck_model, ollama_url=a.ollama_url,
                                  grobid_url=a.grobid_url, force=a.force,
                                  only_blocked=a.only_blocked, only_empty=a.only_empty,
                                  only_keys={k.strip() for k in a.keys.split(",")} if a.keys else None,
                                  tier=a.tier)
        except Exception as e:                      # one drug must not end the group
            _log(f"{name}: FAILED ({type(e).__name__}: {e})")
            continue
        for k, v in got.items():
            totals[k] = totals.get(k, 0) + v
    _log(f"done in {(time.time() - t0) / 60:.1f} min · "
         + ", ".join(f"{k} {v}" for k, v in totals.items()))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
