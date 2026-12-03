"""pk/crosscheck_recompute.py — re-derive stored cross-check verdicts (release items 5c, 5d).

Two defects made stored verdicts wrong:

  5c  a numeric field was a 'mismatch' between equal values: the unit text differed
      ('–' vs '') or the type did (0.312 vs '0.312') — metformin Zheng_2024, Q315.
  5d  one model was counted as several readers because its id was spelled several ways
      (`gpt-oss-120b`, `gpt-oss:120b`, `einfracz:gpt-oss-120b`), or a reader was the
      primary's own model (pk.model_ids).

This re-derives, from what the caches hold and without calling a model:

  * every disagreeing numeric field whose two values are equal after normalising type
    (and whose units, when the field notes them, are compatible) becomes 'exact';
  * per reader: n_agree, agreement_rate, status_effect;
  * readers collapse to one entry per canonical model (the newest check wins), the serving
    backend kept on the entry; a reader that is the primary's own model is not a reader;
  * per record: combined {verdict, n_agree, n_readers, models}, reliability, agreement_rate,
    disagreements, primary_model / secondary_model.

Files: `_interpretv2|pd|pgx.yaml` (the record's `cross_check` block) and `_xcheckv2.yaml`,
`_crosscheckpd.yaml`, `_crosscheckpgx.yaml` (the verdict caches). Idempotent.

    python -m pharmacolib.pk.crosscheck_recompute --source all                 # count
    python -m pharmacolib.pk.crosscheck_recompute --source all --write
    python -m pharmacolib.pk.crosscheck_recompute --source all --report out.json
"""
from __future__ import annotations

import argparse
import json
from collections import Counter
from datetime import datetime, timezone
from pathlib import Path

import yaml

from pharmacolib.pk import model_ids
from pharmacolib.pk import scholarv2 as v2

_LOADER = getattr(yaml, "CSafeLoader", yaml.SafeLoader)
INTERPRET_FILES = ("_interpretv2.yaml", "_interpretpd.yaml", "_interpretpgx.yaml")
VERDICT_FILES = ("_xcheckv2.yaml", "_crosscheckpd.yaml", "_crosscheckpgx.yaml")
_CONFLICT = ("mismatch", "only_one_extracted")
# fields whose two values are numbers to be compared as numbers
_NUMERIC_PATH_SUFFIX = (".value", ".rse_percent", ".theta")


def _is_numeric_path(path: str) -> bool:
    p = str(path or "")
    return p.startswith("values[") or p.endswith(_NUMERIC_PATH_SUFFIX)


def _units_of(note: str):
    """('unit', 'unit') from a review-tier field note 'a vs b', else None."""
    if " vs " in str(note or ""):
        a, b = str(note).split(" vs ", 1)
        return a, b
    return None


def field_equal(f: dict) -> str | None:
    """The agreement a 'mismatch' field should have when its values are equal after
    normalisation (type, rounding, relative tolerance, blank units), else None."""
    if f.get("agreement") != "mismatch" or not _is_numeric_path(f.get("path")):
        return None
    a, b = f.get("primary"), f.get("secondary")
    if v2._num(a) is None or v2._num(b) is None:
        return None
    units = _units_of(f.get("note"))
    if units:
        from pharmacolib.pk import review_params as rp
        if not rp._units_compatible(*units):
            return None
    r = v2._numeric_agreement(a, b)
    return r if r in ("exact", "within_tolerance") else None


def _effect(fields: list[dict], old_effect: str | None) -> str | None:
    """status_effect after reclassification. Only values we can re-derive are changed: a
    reader that was 'block' stays 'block' while a mismatch remains (the stored fields no
    longer say which mismatch was structural)."""
    if old_effect in (None, "secondary_empty", "evidence_mismatch", "retry_primary"):
        return old_effect
    if any(f.get("agreement") == "mismatch" for f in fields):
        return old_effect if old_effect == "block" else "flag"
    if any(f.get("agreement") in _CONFLICT for f in fields):
        return "flag"
    return "elevate"


def recompute_reader(entry: dict) -> tuple[dict, int]:
    """(reader entry with reclassified fields and recomputed counts, fields reclassified)."""
    e = dict(entry)
    fixed = 0
    fields = []
    for f in e.get("fields") or []:
        f = dict(f)
        new = field_equal(f)
        if new:
            f["agreement"], f["note"] = new, (f.get("note") or "")
            fixed += 1
        fields.append(f)
    if not fixed:
        return e, 0
    e["fields"] = fields
    n_cmp = e.get("n_compared") or 0
    e["n_agree"] = min(n_cmp, (e.get("n_agree") or 0) + fixed)
    if n_cmp:
        e["agreement_rate"] = round(e["n_agree"] / n_cmp, 3)
    e["status_effect"] = _effect(fields, e.get("status_effect"))
    return e, fixed


def _reliability(combined: dict, status_effect) -> str:
    return ("confirmed" if combined["verdict"] in v2.CONFIRMING_VERDICTS
            else "unconfirmed" if combined["verdict"] in ("partial", "disputed")
            else "confirmed" if status_effect == "elevate" else "unconfirmed")


def recompute_record_block(cc: dict) -> tuple[dict, dict]:
    """A record's `cross_check` block (the interpret caches' shape) → (new block, facts).
    facts: fixed (fields reclassified), collapsed (reader entries merged), self_reads (readers
    that were the primary), before/after (combined verdicts)."""
    facts = {"fixed": 0, "collapsed": 0, "self_reads": 0,
             "before": (cc.get("combined") or {}).get("verdict"),
             "before_readers": (cc.get("combined") or {}).get("n_readers")}
    readers = cc.get("readers") or {}
    if not readers or cc.get("reliability") == "unchecked" or cc.get("secondary_extraction") == "empty":
        # no reading, or an empty one: it stays what it was (silence is not disagreement)
        facts["after"] = facts["before"]
        return cc, facts
    canon = v2.canonical_readers(readers)
    facts["collapsed"] = len(readers) - len(canon)
    fixed_readers = {}
    for m, e in canon.items():
        ne, n = recompute_reader(e)
        facts["fixed"] += n
        fixed_readers[m] = ne
    primary = cc.get("primary_model") or (cc.get("models") or {}).get("primary")
    if primary and model_ids.canonical(primary) in fixed_readers:
        facts["self_reads"] = 1
    combined = v2.combine_readers(fixed_readers, primary)
    out = dict(cc)
    out["readers"] = fixed_readers
    out["combined"] = combined
    sec = cc.get("secondary_model")
    sec_c = model_ids.canonical(sec) if sec else None
    newest = fixed_readers.get(sec_c) or (max(fixed_readers.values(),
                                              key=lambda e: str(e.get("checked_at") or ""))
                                          if fixed_readers else {})
    if newest:
        if newest.get("agreement_rate") is not None:
            out["agreement_rate"] = newest["agreement_rate"]
        if cc.get("disagreements") is not None:
            out["disagreements"] = [
                {"path": f.get("path"), "primary": f.get("primary"),
                 "secondary": f.get("secondary"), "agreement": f.get("agreement")}
                for f in newest.get("fields") or [] if f.get("agreement") in _CONFLICT]
    out["reliability"] = _reliability(combined, newest.get("status_effect") if newest else None)
    if primary:
        out["primary_model"] = model_ids.canonical(primary)
    if sec:
        out["secondary_model"] = sec_c
    facts["after"] = combined["verdict"]
    facts["after_readers"] = combined["n_readers"]
    changed = facts["fixed"] or facts["collapsed"] or facts["self_reads"] \
        or facts["before"] != facts["after"]
    return (out if changed else cc), facts


def recompute_verdict_entry(entry: dict) -> tuple[dict, int]:
    """One `{key: {"cross_check": {...}}}` entry of a verdict cache: reclassify equal numeric
    fields, redo the summary, status_effect and routes, canonicalise the readers."""
    cc = dict((entry or {}).get("cross_check") or {})
    if not cc:
        return entry, 0
    fixed = 0
    fields = []
    for f in cc.get("fields") or []:
        f = dict(f)
        new = field_equal(f)
        if new:
            f["agreement"] = new
            fixed += 1
        fields.append(f)
    out = dict(cc)
    if cc.get("readers"):
        canon = v2.canonical_readers(cc["readers"])
        out["readers"] = {m: recompute_reader(e)[0] for m, e in canon.items()}
    if fixed:
        out["fields"] = fields
        s = dict(cc.get("summary") or {})
        compared = [f for f in fields if f.get("agreement") != "skipped"]
        s["n_agree"] = sum(1 for f in compared if f["agreement"] in ("exact", "within_tolerance"))
        s["n_mismatch"] = sum(1 for f in compared if f["agreement"] == "mismatch")
        s["n_compared"] = len(compared)
        s["agreement_rate"] = round(s["n_agree"] / max(1, len(compared)), 3)
        out["summary"] = s
        out["status_effect"] = _effect(fields, cc.get("status_effect"))
        out["routes"] = [f["path"] for f in compared if f["agreement"] in _CONFLICT]
    if out == cc:
        return entry, 0
    return {**entry, "cross_check": out}, fixed


def _dump(p: Path, data: dict, sort_keys: bool) -> None:
    p.write_text(yaml.safe_dump(data, allow_unicode=True, sort_keys=sort_keys,
                                default_flow_style=False), encoding="utf-8")


def recompute_drug(drug_dir: Path, *, write: bool = False) -> Counter:
    """Counter of what changed in one drug folder (and was written, with *write*)."""
    cnt: Counter = Counter()
    pdir = Path(drug_dir) / "papers"
    for fn in INTERPRET_FILES:
        p = pdir / fn
        if not p.is_file():
            continue
        data = yaml.load(p.read_text(encoding="utf-8"), Loader=_LOADER) or {}
        changed = False
        for key, rec in data.items():
            cc = (rec or {}).get("cross_check") if isinstance(rec, dict) else None
            if not isinstance(cc, dict) or not cc.get("readers"):
                continue
            new, facts = recompute_record_block(cc)
            cnt[f"{fn}:records"] += 1
            cnt[f"{fn}:fields_reclassified"] += facts["fixed"]
            cnt[f"{fn}:readers_collapsed"] += facts["collapsed"]
            cnt[f"{fn}:self_reads"] += facts["self_reads"]
            if facts["fixed"]:
                cnt[f"{fn}:records_with_reclassified_field"] += 1
            if facts["before_readers"] is not None and facts.get("after_readers") is not None \
                    and facts["after_readers"] < facts["before_readers"]:
                cnt[f"{fn}:n_readers_lowered"] += 1
            if facts["before"] != facts.get("after"):
                cnt[f"{fn}:verdict:{facts['before']}->{facts.get('after')}"] += 1
            if new is not cc:
                rec["cross_check"] = new
                changed = True
        if changed and write:
            _dump(p, data, sort_keys=fn != "_interpretv2.yaml")
    for fn in VERDICT_FILES:
        p = pdir / fn
        if not p.is_file():
            continue
        data = yaml.load(p.read_text(encoding="utf-8"), Loader=_LOADER) or {}
        changed = False
        for key, entry in data.items():
            if not isinstance(entry, dict):
                continue
            new, n = recompute_verdict_entry(entry)
            if new is not entry:
                data[key] = new
                changed = True
                cnt[f"{fn}:entries_changed"] += 1
                cnt[f"{fn}:fields_reclassified"] += n
        if changed and write:
            _dump(p, data, sort_keys=False)
    return cnt


def main() -> int:
    from pharmacolib import paths
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--source", default="all")
    ap.add_argument("--drug")
    ap.add_argument("--write", action="store_true", help="write the caches (default: count)")
    ap.add_argument("--report", type=Path, help="write the counts as JSON")
    args = ap.parse_args()
    total: Counter = Counter()
    for d in paths.resolve_source_dirs(args.source, drug=args.drug):
        if d:
            total.update(recompute_drug(d, write=args.write))
    for k, n in sorted(total.items()):
        print(f"{n:7d}  {k}")
    if args.report:
        args.report.write_text(json.dumps(dict(sorted(total.items())), indent=1), encoding="utf-8")
    print(f"[crosscheck_recompute] {'written' if args.write else 'dry run'} "
          f"{datetime.now(timezone.utc).isoformat(timespec='seconds')}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
