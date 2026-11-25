"""pk/review_restamp.py — apply the 'simulated' rule to reviews already written.

Since 2026-11-16 a reviewer says a model reproduces its paper (curated_candidate,
accepted_with_caveats) only when the simulation was compared with a value the paper reported
and matched it; a model that runs with nothing contradicting it, but nothing from the paper to
compare with, is 'simulated' (reviewer_agent.decide, reviewer_pd, biomarker_turnover). Before
that, 1,774 of 1,909 popPK curated_candidate records had no passed replication check, and no
PD sweep is compared with the paper at all.

Re-running the reviewers would apply the rule too, but the popPK reviewer re-simulates and
asks a model for its narrative. This changes only the final status of the stored verdicts
that the rule now refuses — every other field is kept — and stamps what it changed:

    review.restamped: {from: curated_candidate, at: <UTC>, rule: no_paper_replication}

    python -m pharmacolib.pk.review_restamp --source all            # count (dry run)
    python -m pharmacolib.pk.review_restamp --source all --write
    python -m pharmacolib.pk.review_restamp --source toxins --write

Files: papers/_reviewv2.yaml (popPK: no passed T1 replication check), _reviewpd.yaml (PD
sweeps: never compared with the paper), _reviewbiomarker.yaml (no passed B4_effect check).
Idempotent: a restamped verdict is 'simulated' and is not touched again. No model is called.

Release rules (2026-11-19, `--release-rules`; popPK `_reviewv2.yaml` only), applied to stored
reviews without re-running the reviewers:

  identity_subject  T0 fails (→ rejected, route scholar) when the paper is about another drug
                    and this drug is a co-medication or covariate (analyte.subject_mismatch_reason)
  xcheck_disputed   X1 fails (→ needs_review, route scholar) when a second reader disputes the
                    record or agrees on less than `xcheck_min_agreement` of the compared fields

    python -m pharmacolib.pk.review_restamp --source all --release-rules [--write]
"""
from __future__ import annotations

import argparse
from datetime import datetime, timezone
from pathlib import Path

import yaml

from pharmacolib import paths
from pharmacolib.pk.reviewer_agent import REPRODUCES, replicated

RULE = "no_paper_replication"
_LOADER = getattr(yaml, "CSafeLoader", yaml.SafeLoader)


def _load(p: Path) -> dict:
    try:
        return yaml.load(p.read_text(encoding="utf-8"), Loader=_LOADER) or {}
    except (OSError, yaml.YAMLError):
        return {}


def _restamp(rv: dict, now: str) -> None:
    old = rv["final_status"]
    rv["final_status"] = "simulated"
    rv["route_to"] = "none"
    rv["restamped"] = {"from": old, "at": now, "rule": RULE}
    # the deterministic narrative opens with the verdict ("curated_candidate → none. …");
    # an LLM-written one is left as written, the stamp above says what changed
    nar = rv.get("review_narrative")
    if isinstance(nar, str) and nar.startswith(f"{old} → "):
        rv["review_narrative"] = "simulated → none. " + nar.split(". ", 1)[-1]


def _pk_entries(data: dict):
    for key, e in data.items():
        rv = (e or {}).get("review") if isinstance(e, dict) else None
        if isinstance(rv, dict):
            yield key, rv, replicated(rv.get("checks"))


def _pd_entries(data: dict):
    for key, rv in data.items():
        if isinstance(rv, dict):
            yield key, rv, False                     # a PD sweep never meets the paper's values


def _biomarker_entries(data: dict):
    for key, rv in data.items():
        if isinstance(rv, dict):
            yield key, rv, any(str(c.get("id", "")).startswith("B4_effect")
                               and c.get("status") == "pass" for c in rv.get("checks") or [])


FILES = (("_reviewv2.yaml", _pk_entries, "pk"), ("_reviewpd.yaml", _pd_entries, "pd"),
         ("_reviewbiomarker.yaml", _biomarker_entries, "biomarker"))


def restamp_drug(drug_dir: Path, *, write: bool = False, now: str | None = None) -> dict:
    """{domain: {from_status: n}} restamped (or that would be, without *write*)."""
    now = now or datetime.now(timezone.utc).isoformat()
    out: dict = {}
    for fname, entries, dom in FILES:
        p = Path(drug_dir) / "papers" / fname
        if not p.is_file():
            continue
        data = _load(p)
        changed = 0
        for _key, rv, ok in entries(data):
            if rv.get("final_status") in REPRODUCES and not ok:
                out.setdefault(dom, {}).setdefault(rv["final_status"], 0)
                out[dom][rv["final_status"]] += 1
                _restamp(rv, now)
                changed += 1
        if changed and write:
            # the writers' own dump settings: popPK keeps insertion order, PD sorts keys
            p.write_text(yaml.safe_dump(data, allow_unicode=True, sort_keys=(dom != "pk"),
                                        default_flow_style=False), encoding="utf-8")
    return out


def _interp_record(interp: dict, uid: str) -> dict:
    paper, _, scenario = uid.partition("::")
    return interp.get(uid) or (interp.get(paper) if scenario in ("", "reference") else None) or {}


def restamp_release(drug_dir: Path, *, write: bool = False, now: str | None = None) -> dict:
    """Apply identity_subject then xcheck_disputed to one drug's stored popPK reviews.
    -> {rule: {"from->to": n}}"""
    from pharmacolib.pk import reviewer_agent as ra
    now = now or datetime.now(timezone.utc).isoformat()
    pdir = Path(drug_dir) / "papers"
    p = pdir / "_reviewv2.yaml"
    out: dict = {}
    if not p.is_file():
        return out
    data, interp = _load(p), _load(pdir / "_interpretv2.yaml")
    names = ra._drug_name_set(Path(drug_dir), Path(drug_dir).name.removeprefix("drug_"))
    drug = Path(drug_dir).name.removeprefix("drug_")
    changed = False
    for uid, entry in data.items():
        rv = (entry or {}).get("review") if isinstance(entry, dict) else None
        if not isinstance(rv, dict) or rv.get("final_status") in ("rejected",):
            continue
        rec = _interp_record(interp, uid)
        if not rec:
            continue
        old = rv.get("final_status")
        # 1. T0 — another drug's paper
        t0 = ra.check_analyte_identity(rec, drug, names, pdir)
        if t0[0]["status"] == "fail" and t0[0].get("blocking_reason") == "paper_subject_is_other_drug":
            rv["checks"] = [t0[0] if c.get("id") == "T0_analyte_identity" else c
                            for c in rv.get("checks") or []]
            rv.update(final_status="rejected", route_to="scholar",
                      blocking_reasons=[t0[0]["blocking_reason"]])
            rv["restamped"] = {"from": old, "at": now, "rule": "identity_subject"}
            out.setdefault("identity_subject", {}).setdefault(f"{old}->rejected", 0)
            out["identity_subject"][f"{old}->rejected"] += 1
            changed = True
            continue
        # 2. X1 — a second reader disputes the values
        if old in REPRODUCES + ("simulated",):
            x1 = ra.check_cross_check(rec)[0]
            if x1["status"] == "fail":
                rv["checks"] = [c for c in rv.get("checks") or [] if c.get("id") != "X1_cross_check"] + [x1]
                rv.update(final_status="needs_review", route_to="scholar",
                          blocking_reasons=[x1["blocking_reason"]])
                rv["restamped"] = {"from": old, "at": now, "rule": "xcheck_disputed"}
                out.setdefault("xcheck_disputed", {}).setdefault(f"{old}->needs_review", 0)
                out["xcheck_disputed"][f"{old}->needs_review"] += 1
                changed = True
    if changed and write:
        p.write_text(yaml.safe_dump(data, allow_unicode=True, sort_keys=False,
                                    default_flow_style=False), encoding="utf-8")
    return out


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--source", default="all", help="drug set (paths.resolve_source_dirs)")
    ap.add_argument("--drug")
    ap.add_argument("--toxin")
    ap.add_argument("--write", action="store_true", help="write the files (default: count only)")
    ap.add_argument("--release-rules", action="store_true",
                    help="apply identity_subject and xcheck_disputed (popPK) instead of the "
                         "no_paper_replication rule")
    args = ap.parse_args()
    if args.source == "toxins" or args.toxin:
        import os
        os.environ["PHARMACOLIB_TOXIN_MODE"] = "1"
    dirs = [d for d in paths.resolve_source_dirs(args.source, drug=args.drug, toxin=args.toxin) if d]
    total: dict = {}
    drugs = 0
    now = datetime.now(timezone.utc).isoformat()
    for i, d in enumerate(dirs, 1):
        res = (restamp_release if args.release_rules else restamp_drug)(d, write=args.write, now=now)
        if res:
            drugs += 1
        for dom, h in res.items():
            for s, n in h.items():
                total.setdefault(dom, {}).setdefault(s, 0)
                total[dom][s] += n
        if i % 500 == 0:
            print(f"[review_restamp] {i:,}/{len(dirs):,}", flush=True)
    verb = "restamped" if args.write else "would restamp"
    print(f"[review_restamp] {verb} in {drugs:,} of {len(dirs):,} folder(s): "
          + ("; ".join(f"{dom} " + ", ".join(f"{s} {n:,}" for s, n in h.items())
                       for dom, h in total.items()) or "nothing"))


if __name__ == "__main__":
    main()
