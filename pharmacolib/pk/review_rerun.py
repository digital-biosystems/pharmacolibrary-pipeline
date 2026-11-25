"""pk/review_rerun.py — re-run the reviewer over the knowledge base and report what changed.

Dry run (default) reviews every record of every drug WITHOUT writing and produces

  review_rerun_diff.csv           drug, domain, record, old/new internal and public status, reason
  review_rerun_transitions.csv    from → to counts by record type (public statuses)
  review_check_summary.csv        per check group (T0, T1, T2, T3, T4, T6, X1) and record type: counts
                                  of pass, blocking_fail, advisory_fail, skipped, not_run,
                                  reported_not_gated (check entries)
  review_status_distribution.csv  final public status by record type
  review_xcheck_coverage.csv      records with and without a second reading, by record type

    python -m pharmacolib.pk.review_rerun --source all --out build/review_rerun [--jobs 8]
    python -m pharmacolib.pk.review_rerun --source all --write      # persist the new reviews

The reviewer never re-extracts and never changes a record; only `_reviewv2.yaml`, `_reviewpd.yaml`
and `_reviewbiomarker.yaml` change. The re-run is deterministic: no LLM adjudicates T6 and no
LLM words the verdict (a cause without a template keeps the checker's words).
"""
from __future__ import annotations

import argparse
import csv
import os
import sys
import time
from collections import Counter, defaultdict
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import yaml

from pharmacolib import paths, status_vocab

try:
    _Loader = yaml.CSafeLoader
except AttributeError:                                   # pragma: no cover
    _Loader = yaml.SafeLoader

CHECK_GROUPS = ("T0", "T1", "T2", "T3", "T4", "T6", "X1")
STATES = ("pass", "blocking_fail", "advisory_fail", "skipped", "not_run", "reported_not_gated")
DOMAIN_FILES = {"pk": "_reviewv2.yaml", "pd": "_reviewpd.yaml", "biomarker": "_reviewbiomarker.yaml"}
INTERP = {"pk": "_interpretv2.yaml", "pd": "_interpretpd.yaml", "pgx": "_interpretpgx.yaml"}


def _load(f: Path) -> dict:
    try:
        return yaml.load(f.read_text(encoding="utf-8"), Loader=_Loader) or {} if f.is_file() else {}
    except Exception:
        return {}


def _review(entry: dict) -> dict:
    """The review dict of an entry of any of the three review files."""
    if not isinstance(entry, dict):
        return {}
    return entry.get("review") if isinstance(entry.get("review"), dict) else entry


def group_of(cid: str) -> str:
    g = str(cid).split("_", 1)[0]
    return "T1" if g == "T1b" else g


def check_state(c: dict) -> str | None:
    st = c.get("status")
    if st == "pass":
        return "pass"
    if st == "advisory" or (st == "fail" and c.get("severity") == "advisory"):
        return "advisory_fail"
    if st == "fail":
        return "blocking_fail"
    return st if st in ("skipped", "not_run", "reported_not_gated") else None


def _changed(old: dict, new: dict) -> str:
    """Why a record's verdict changed: the check ids whose status differs, else the blocking reasons."""
    om = {c.get("id"): c.get("status") for c in old.get("checks") or []}
    nm = {c.get("id"): c.get("status") for c in new.get("checks") or []}
    diff = sorted(k for k in set(om) | set(nm) if om.get(k) != nm.get(k))
    if diff:
        return "; ".join(f"{k}: {om.get(k, '-')}→{nm.get(k, '-')}" for k in diff[:6]) \
            + (f" (+{len(diff) - 6} more)" if len(diff) > 6 else "")
    nb = new.get("blocking_reasons") or []
    return ("; ".join(map(str, nb[:3])) if nb else "") or "no check changed"


def _label(status) -> str:
    return status_vocab.label(status) if status else ""


def run_drug(args: tuple) -> dict:
    """Review one drug (all domains). Returns the diff rows and the tallies, never the reviews."""
    name, write = args
    from pharmacolib.pk import reviewer_agent as ra
    from pharmacolib.pk import reviewer_pd
    d = paths.find_drug_dir(name)
    out = {"drug": name, "rows": [], "checks": Counter(), "status": Counter(), "xcov": Counter(),
           "errors": []}
    if d is None:
        return out
    pdir = Path(d) / "papers"
    old = {dom: _load(pdir / f) for dom, f in DOMAIN_FILES.items()}
    new: dict[str, dict] = {}
    try:
        if (pdir / INTERP["pk"]).is_file():
            new["pk"] = ra.reviewer_agent_review(name, backend=None, force=True, write=write)
        if True:
            new["pd"] = reviewer_pd.review_drug(name, write=write) or {}
            from pharmacolib.pk import biomarker_turnover
            new["biomarker"] = biomarker_turnover.review_all(Path(d)) or {}
    except Exception as e:                                # one drug must not end the run
        out["errors"].append(f"{type(e).__name__}: {e}")
        return out
    for dom, reviews in new.items():
        kind = "pk" if dom == "pk" else "pd"
        for uid, entry in reviews.items():
            nr = _review(entry)
            orr = _review(old[dom].get(uid) or {})
            ns, os_ = nr.get("final_status"), orr.get("final_status")
            out["status"][(kind, _label(ns))] += 1
            for c in nr.get("checks") or []:
                st = check_state(c)
                g = group_of(c.get("id", ""))
                if st and g in CHECK_GROUPS:
                    out["checks"][(kind, g, st)] += 1
            if dom == "pk":
                has_x = any(c.get("id") == "X1_cross_check" and c.get("status") != "skipped"
                            for c in nr.get("checks") or [])
                reviewed = bool(nr.get("checks"))
                out["xcov"][(kind, "with second reading" if has_x else
                             ("without second reading" if reviewed else "not reviewed (pass-through)"))] += 1
            if uid not in old[dom] or os_ != ns:
                out["rows"].append({"drug": name, "domain": kind if dom != "biomarker" else "pd-biomarker",
                                    "record": uid, "old_status": os_ or "", "new_status": ns or "",
                                    "old_public": _label(os_), "new_public": _label(ns),
                                    "reason": ("new review" if uid not in old[dom] else _changed(orr, nr))})
        for uid in set(old[dom]) - set(reviews):
            orr = _review(old[dom][uid])
            out["rows"].append({"drug": name, "domain": kind, "record": uid,
                                "old_status": orr.get("final_status") or "", "new_status": "",
                                "old_public": _label(orr.get("final_status")), "new_public": "",
                                "reason": "review removed (no current record)"})
    # second-reading coverage of every domain, from the records themselves
    from pharmacolib.pk.reviewer_agent import reader_summaries
    for dom, f in INTERP.items():
        for key, rec in _load(pdir / f).items():
            if not isinstance(rec, dict):
                continue
            cc = rec.get("cross_check") or {}
            n = (cc.get("combined") or {}).get("n_readers") or 0
            has = bool(reader_summaries(cc)) or n > 0
            out["xcov"][(dom, "records with a second reading" if has else "records without")] += 1
    return out


def _write_csv(path: Path, header: list, rows: list) -> None:
    with path.open("w", newline="", encoding="utf-8") as fh:
        w = csv.writer(fh)
        w.writerow(header)
        w.writerows(rows)


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--source", default="all")
    ap.add_argument("--drug", default=None)
    ap.add_argument("--out", default="build/review_rerun")
    ap.add_argument("--jobs", type=int, default=8)
    ap.add_argument("--write", action="store_true", help="persist the new reviews (default: dry run)")
    a = ap.parse_args()
    dirs = [paths.find_drug_dir(a.drug)] if a.drug else paths.resolve_source_dirs(a.source)
    names = [paths.entity_name(d) for d in dirs if d is not None]
    out = Path(a.out)
    out.mkdir(parents=True, exist_ok=True)
    t0 = time.time()
    print(f"[review_rerun] {len(names)} drug(s), {'WRITE' if a.write else 'dry run'}, {a.jobs} job(s)",
          flush=True)
    rows, checks, status, xcov, errors = [], Counter(), Counter(), Counter(), []
    work = [(n, a.write) for n in names]
    with ProcessPoolExecutor(max_workers=max(1, a.jobs)) as ex:
        for i, r in enumerate(ex.map(run_drug, work, chunksize=4), 1):
            rows += r["rows"]
            checks.update(r["checks"])
            status.update(r["status"])
            xcov.update(r["xcov"])
            errors += [f"{r['drug']}: {e}" for e in r["errors"]]
            if i % 100 == 0:
                print(f"[review_rerun] {i}/{len(names)} drugs, {len(rows)} changed so far, "
                      f"{(time.time() - t0) / 60:.1f} min", flush=True)
    hdr = ["drug", "domain", "record", "old_status", "new_status", "old_public", "new_public", "reason"]
    rows.sort(key=lambda r: (r["drug"], r["domain"], r["record"]))
    _write_csv(out / "review_rerun_diff.csv", hdr, [[r[h] for h in hdr] for r in rows])
    trans = Counter((r["domain"], r["old_public"] or "(none)", r["new_public"] or "(removed)")
                    for r in rows)
    _write_csv(out / "review_rerun_transitions.csv", ["domain", "from", "to", "records"],
               [[k[0], k[1], k[2], v] for k, v in sorted(trans.items(), key=lambda kv: (kv[0][0], -kv[1]))])
    _write_csv(out / "review_check_summary.csv", ["record_type", "check"] + list(STATES),
               [[t, g] + [checks.get((t, g, s), 0) for s in STATES]
                for t in ("pk", "pd") for g in CHECK_GROUPS if any(checks.get((t, g, s)) for s in STATES)])
    _write_csv(out / "review_status_distribution.csv", ["record_type", "public_status", "records"],
               [[k[0], k[1], v] for k, v in sorted(status.items())])
    _write_csv(out / "review_xcheck_coverage.csv", ["record_type", "second_reading", "records"],
               [[k[0], k[1], v] for k, v in sorted(xcov.items())])
    if errors:
        (out / "review_rerun_errors.txt").write_text("\n".join(errors) + "\n", encoding="utf-8")
    print(f"[review_rerun] {len(rows)} verdict(s) changed or new, {len(errors)} drug error(s), "
          f"{(time.time() - t0) / 60:.1f} min → {out}", flush=True)
    return 0


if __name__ == "__main__":
    sys.exit(main())
