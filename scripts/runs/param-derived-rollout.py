#!/usr/bin/env python3
"""scripts/runs/param-derived-rollout.py — roll the 2026-12-02 secondary-tier rules out to the
cached knowledge base, with no LLM call:

  - review_params.off_target_reason: a paper whose PK relevance pre-screen says 'irrelevant'
    (another substance's kinetics, or none) gives no secondary model and no gap-fill value;
  - reviewer_agent.param_derived: a model built from reported values (NCA, a review) is held
    at needs_review ("Needs review", blocking reason 'param_derived: …'), never Simulated;
  - bundle.prune_bundles: a dropped record's directory goes with its params/svg sidecars.

Per folder that has a secondary tier (papers/_review_params.yaml):
  backup → consolidate_review_models (cache only; validate) → if _interpretv2.yaml changed or a
  secondary model is present: engineer (content-aware) → FMU payloads → reviewer (--force,
  deterministic, no text LLM) → bundle (prunes KB exports) → docs page (prunes bundle dirs).

    python scripts/runs/param-derived-rollout.py --scope drugs            # drugs + drugs_non_atc
    PHARMACOLIB_TOXIN_MODE=1 python scripts/runs/param-derived-rollout.py --scope toxins
    ... --only bupivacaine,defibrotide    # a few folders
    ... --dry-run                          # list the folders, change nothing

The backup holds each folder's _interpretv2/_validatev2/_reviewv2 under
knowledgebase/_backups/param-derived-<scope>-<stamp>/ (restore by copying back). A summary of
status changes is written to the backup directory as transitions.tsv.
"""
from __future__ import annotations

import argparse
import collections
import hashlib
import os
import shutil
import sys
import time
import traceback
from datetime import datetime
from pathlib import Path

import yaml

REPO = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(REPO))

from pharmacolib import paths  # noqa: E402

_L = getattr(yaml, "CSafeLoader", yaml.SafeLoader)
FILES = ("_interpretv2.yaml", "_validatev2.yaml", "_reviewv2.yaml")


def _digest(f: Path) -> str:
    return hashlib.sha1(f.read_bytes()).hexdigest() if f.is_file() else ""


def _statuses(f: Path) -> dict:
    try:
        d = yaml.load(f.read_text(encoding="utf-8"), Loader=_L) or {}
    except (OSError, yaml.YAMLError):
        return {}
    return {k: ((v or {}).get("review") or {}).get("final_status") for k, v in d.items()
            if isinstance(v, dict)}


def _has_secondary(f: Path) -> bool:
    return f.is_file() and "review-secondary" in f.read_text(encoding="utf-8")


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--scope", choices=("drugs", "toxins"), required=True)
    ap.add_argument("--only", default="", help="comma-separated folder names (drug or toxin)")
    ap.add_argument("--dry-run", action="store_true")
    ap.add_argument("--no-docs", action="store_true")
    a = ap.parse_args()
    toxins = a.scope == "toxins"
    if toxins != (os.environ.get("PHARMACOLIB_TOXIN_MODE") == "1"):
        ap.error("toxins need PHARMACOLIB_TOXIN_MODE=1, drugs need it unset")

    kb = paths.kb_root()
    roots = ["toxins"] if toxins else ["drugs", "drugs_non_atc"]
    dirs = sorted(d.parent.parent for r in roots
                  for d in (kb / r).glob("*/papers/_review_params.yaml"))
    if a.only:
        want = {x.strip() for x in a.only.split(",") if x.strip()}
        dirs = [d for d in dirs if paths.entity_name(d) in want or d.name in want]
    print(f"[rollout] {a.scope}: {len(dirs)} folder(s) with a secondary tier", flush=True)
    if a.dry_run:
        for d in dirs[:20]:
            print("  ", d.relative_to(kb))
        return 0

    os.environ.setdefault("PK_OMC_DOCKER", "openmodelica/openmodelica:v1.26.3-gui")
    from pharmacolib.docs.build import build_docs
    from pharmacolib.export.fmu import write_payloads
    from pharmacolib.pk.bundle import bundle_drug
    from pharmacolib.pk.engineer_agent_set import engineer_agent_set
    from pharmacolib.pk.review_params import consolidate_review_models
    from pharmacolib.pk.reviewer_agent_set import reviewer_agent_set

    stamp = datetime.now().strftime("%Y%m%d-%H%M")
    backup = kb / "_backups" / f"param-derived-{a.scope}-{stamp}"
    trans = collections.Counter()
    rows = []
    stats = collections.Counter()
    t0 = time.monotonic()
    for i, d in enumerate(dirs, 1):
        name = paths.entity_name(d)
        who = {"toxin": name} if toxins else {"drug": name}
        pdir = d / "papers"
        out = backup / d.parent.name / d.name / "papers"
        out.mkdir(parents=True, exist_ok=True)
        for f in FILES:
            if (pdir / f).is_file():
                shutil.copy2(pdir / f, out / f)
        before = _statuses(pdir / "_reviewv2.yaml")
        h0 = _digest(pdir / "_interpretv2.yaml")
        print(f"\n=== [{i}/{len(dirs)}] {name} ===", flush=True)
        try:
            consolidate_review_models(name)
            changed = _digest(pdir / "_interpretv2.yaml") != h0
            if not (changed or _has_secondary(pdir / "_interpretv2.yaml")):
                stats["unchanged"] += 1
                continue
            stats["changed" if changed else "relabel_only"] += 1
            engineer_agent_set(**who, libraries=None, stop_time=86400.0, result_var="central.C",
                               simulate=True, force=False)
            write_payloads(name, d)
            reviewer_agent_set(**who, graph=False, backend=None, model=None, tolerance=0.25,
                               force=True, text_backend=None)
            bundle_drug(name, quiet=True)
            if not a.no_docs:
                build_docs(name)
        except Exception as e:                     # one folder never stops the rollout
            stats["errors"] += 1
            print(f"[rollout] ERROR {name}: {type(e).__name__}: {e}", flush=True)
            traceback.print_exc()
            continue
        after = _statuses(pdir / "_reviewv2.yaml")
        for k in set(before) | set(after):
            if before.get(k) != after.get(k):
                trans[(before.get(k), after.get(k))] += 1
                rows.append(f"{name}\t{k}\t{before.get(k)}\t{after.get(k)}")
    (backup / "transitions.tsv").write_text("folder\trecord\tbefore\tafter\n" + "\n".join(rows) + "\n",
                                            encoding="utf-8")
    print(f"\n[rollout] {a.scope}: {dict(stats)} in {(time.monotonic() - t0) / 3600:.2f} h; "
          f"backup {backup}", flush=True)
    for (b, af), n in trans.most_common():
        print(f"  {b} -> {af}: {n}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
