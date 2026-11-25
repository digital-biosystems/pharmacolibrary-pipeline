#!/usr/bin/env python3
"""
pk/relink_ontology.py — refresh stored ontology links after the ontology CSV changes.

Adding a row to data/inputs/pk_ontology/pk_parameters.csv changes what `link_parameter` WOULD
return, but every paper already interpreted keeps the Q-code it was given, in
papers/_interpretv2.yaml. Without this step a new ontology row only affects papers extracted
from then on, and the regression score does not move at all — the ontology edit looks like a
no-op even when it is correct.

Re-running interpret is the alternative, and it is the wrong tool here: it costs an LLM call per
paper, it needs the extracted/ tables (which the frozen regression fixtures do not carry), and
it re-rolls every other decision in that stage, so an ontology fix would arrive mixed with
unrelated LLM drift.

WHAT IT WILL AND WILL NOT CHANGE. Only the entity link is rewritten — value, unit, RSE, source
and every other field are untouched. A record is relinked only when the new link comes from a
deterministic tier (exact / subscript-fold / tv_prefix / boundary / special_case — never fuzzy,
never an LLM tier) AND one of:

  * the stored link is NIL (Q100) — a real gap, which is what a new ontology row is for;
  * the new link is EXACT — an exact hit on a newly added name or synonym is strong enough
    evidence to replace a weaker guess;
  * the new id is named by --only-to, i.e. a human has scoped this rollout to specific codes.

CONFIDENCE ALONE IS NOT ENOUGH, and that is not a theoretical worry. Ranking purely by stored
confidence, a sweep of the canonical store relinks 35 records of which only 2 are the intended
fix. The other 33 are downgrades: 'CL std /F oral (l/h/70 kg)' is stored as Q27 (CL/F) from an
LLM link at 0.5 and a bare boundary match to Q22 (CL) scores 0.8, so a numeric comparison
happily throws away the apparent-clearance distinction. Deterministic does not mean better —
it means cheaper. Hence the tier rule above, and hence --only-to for a targeted rollout.

AMBIGUOUS SYNONYMS ARE REFUSED. _load_ontology builds its synonym index with setdefault, so when
two rows claim the same token the winner is whichever appears first in the CSV — 'β' is a synonym
of both Q47 (kel, via 'λ') and Q68 (λ2, via 'beta'), and 'exact' is returned for the earlier row
with full confidence. An exact match on a contested token is therefore CSV row order, not
evidence, and relinking on it would flip settled links for no reason. Such labels are skipped and
counted as `ambiguous` in the summary so the collision can be fixed in the CSV instead.

Q900 (equation-variable) is NEVER relinked. It is not a failed match that a new ontology row
could improve on — it is a deliberate assignment from the post-pass marking a symbol that lives
inside a covariate equation. Measured on the regression KB, dropping this guard relinks
amoxicillin/Keij_2023 TVCL→Q22 and TVV1→Q63, silently converting two equation variables back
into structural parameters and inventing two false positives against the truth.

Usage:
  python -m pharmacolib.pk.relink_ontology --kb data/truth --dry-run
  python -m pharmacolib.pk.relink_ontology --kb data/truth --drug metformin
  python -m pharmacolib.pk.relink_ontology --kb knowledgebase --only-to Q356,Q357
"""
from __future__ import annotations

import argparse
import collections
import functools
import json as _json
from pathlib import Path

import yaml

from pharmacolib.pk import scholarv2 as v2

# Tiers produced by the rule-based matchers. A relink is accepted only from one of these:
# 'fuzzy' and the LLM tiers are exactly the brittle ones that must not overturn a stored link.
DETERMINISTIC = ("exact", "subscript", "tv_prefix", "boundary", "special_case")
SKIPPED: collections.Counter = collections.Counter()


def _is_deterministic(method: str) -> bool:
    m = (method or "").lower()
    return any(m == d or m.startswith(d + "_") for d in DETERMINISTIC)


def ambiguous_tokens(o: dict) -> set[str]:
    """Normalised tokens claimed by more than one ontology row (name or synonym). A match on one
    of these is decided by CSV order, so it is not evidence — see the module docstring."""
    claims: dict[str, set[str]] = {}
    for pid, row in o["id_row"].items():
        if pid in (v2.EQVAR_ID, v2.NIL_ID):
            continue
        toks = [row.get("parameter_name") or ""]
        try:
            toks += _json.loads(row.get("parameter_synonyms") or "[]")
        except Exception:
            pass
        for t in toks:
            t = v2._norm(t)
            if t:
                claims.setdefault(t, set()).add(pid)
    return {t for t, pids in claims.items() if len(pids) > 1}


def _accept(old_id: str, new: dict, only_to: set[str]) -> bool:
    """Is this relink an improvement rather than a cheaper guess? See the module docstring."""
    method = (new.get("link_method") or "").lower()
    if not _is_deterministic(method):
        return False
    if only_to:
        return new.get("parameter_id") in only_to
    return old_id == v2.NIL_ID or method == "exact"


def relink_file(path: Path, linker, *, only_to: set[str] | None = None,
                ambiguous: set[str] | None = None, dry_run: bool = False) -> list[tuple]:
    """Relink one _interpretv2.yaml. Returns [(key, label, old_id, new_id, method, conf), ...]."""
    try:
        data = yaml.safe_load(path.read_text(encoding="utf-8")) or {}
    except Exception:
        return []
    changes = []
    for key, blk in data.items():
        if not isinstance(blk, dict):
            continue
        for p in blk.get("parameters") or []:
            label = p.get("label_verbatim") or p.get("label") or ""
            if not label:
                continue
            if p.get("parameter_id") == v2.EQVAR_ID:
                continue          # deliberate post-pass assignment — see the module docstring
            if ambiguous and v2._norm(v2._norm_label_token(str(label))) in ambiguous:
                SKIPPED["ambiguous"] += 1
                continue
            new = linker(str(label))
            new_id, method = new.get("parameter_id"), new.get("link_method", "")
            if new_id == p.get("parameter_id"):
                continue
            if not _accept(str(p.get("parameter_id") or ""), new, only_to or set()):
                continue
            changes.append((key, label, p.get("parameter_id"), new_id, method,
                            new.get("link_confidence")))
            p["parameter_id"] = new_id
            p["parameter_name"] = new.get("parameter_name", "")
            p["name"] = new.get("parameter_name", "")
            p["category_id"] = new.get("category_id", "")
            p["link_method"] = f"{method}_relink"
            p["link_confidence"] = new.get("link_confidence")
    if changes and not dry_run:
        path.write_text(yaml.safe_dump(data, sort_keys=False, allow_unicode=True,
                                       default_flow_style=False), encoding="utf-8")
    return changes


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--kb", default="knowledgebase", help="KB root to relink")
    ap.add_argument("--drug", action="append", default=None, help="restrict to this drug (repeatable)")
    ap.add_argument("--only-to", default="",
                    help="comma-separated Q-codes this rollout may relink INTO (e.g. Q356,Q357). "
                         "Scopes a new-ontology-row rollout to exactly those codes; without it "
                         "only NIL gaps and exact matches are relinked")
    ap.add_argument("--dry-run", action="store_true", help="report without writing")
    args = ap.parse_args()

    root = Path(args.kb)
    if not root.is_dir():
        print(f"[relink] no such KB root: {root}")
        return 2

    # link_parameter re-reads the CSV on every call; one cached load turns a whole-KB sweep from
    # minutes into seconds. No backend is passed, so the LLM tiers never run here by construction.
    cached = functools.lru_cache(maxsize=1)(v2._load_ontology)
    orig, v2._load_ontology = v2._load_ontology, cached
    linker = lambda lab: v2.link_parameter(lab)

    only_to = {q.strip() for q in args.only_to.split(",") if q.strip()}
    if only_to:
        unknown = sorted(q for q in only_to if q not in v2._load_ontology()["id_row"])
        if unknown:
            print(f"[relink] --only-to names unknown Q-code(s): {', '.join(unknown)}")
            return 2

    ambiguous = ambiguous_tokens(v2._load_ontology())
    files = sorted(root.rglob("_interpretv2.yaml"))
    if args.drug:
        want = {f"drug_{d}" for d in args.drug}
        files = [f for f in files if f.parent.parent.name in want]

    try:
        total, tally = 0, collections.Counter()
        for f in files:
            ch = relink_file(f, linker, only_to=only_to, ambiguous=ambiguous,
                             dry_run=args.dry_run)
            if not ch:
                continue
            print(f"\n── {f.parent.parent.name[len('drug_'):]}  ({f})")
            for key, label, old, new, method, conf in ch:
                print(f"   {key:34} {str(label)[:30]:32} {old} → {new}  ({method} {conf})")
                tally[f"{old}→{new}"] += 1
                total += 1
    finally:
        v2._load_ontology = orig

    verb = "would relink" if args.dry_run else "relinked"
    print(f"\n[relink] {verb} {total} record(s) across {len(files)} interpret cache(s)")
    for k, n in tally.most_common():
        print(f"          {k:16} {n}")
    if SKIPPED["ambiguous"]:
        print(f"[relink] skipped {SKIPPED['ambiguous']} record(s) whose label is claimed by more "
              f"than one ontology row (fix the collision in the CSV, not here)")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
