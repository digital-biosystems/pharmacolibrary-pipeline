#!/usr/bin/env python3
"""
pk/eval_truth_pd.py — score PD extraction against the hand-curated ground truth
(_truth_pd.yaml), the PD counterpart of evaluation.score_pk.

A PD record is NOT just a bag of Q-coded scalars: most of the extraction is the record-level
CLASSIFICATION (which biomarker, which model family, which effect form, what drives it). Real
records routinely carry `parameters: []` and are still a full extraction. Scoring only the
parameters would report 0/0 for those papers. So PD is scored with THREE scorecards:

  detection       did the pipeline produce a record for each response the paper models?
                  Keyed {stem}::{response_abbrev}, TP/FP/FN/TN over the curated papers.
  parameters      exactly evaluation.score_pk's rules — per-drug Q-code universe, literal
                  value+unit agreement (a wrong unit is a wrong extraction).
  classification  the pinned record-level fields (biomarker_id, model_family, effect_form,
                  effect_direction, driver_kind, pd_tier, status, template_id): hits/fields.

Reported accuracy pools DETECTION + PARAMETERS only. Classification stays a separate column on
purpose: pooling it lets a paper with many parameters hide a systematically wrong effect_form.

Truth is authored, never written by the pipeline. Only fields PRESENT in the truth block are
scored, so a curator pins what the paper actually states and leaves the rest out. Values are
compared literally (case-folded): pinning `model_family: unknown` is a legitimate curation of a
paper that reports no model, and scores a hit only against an extracted `unknown`.

Usage:
  python -m pharmacolib.evaluation.score_pd                      # every curated drug (test KB)
  python -m pharmacolib.evaluation.score_pd --drug ibuprofen --by-paper
  python -m pharmacolib.evaluation.score_pd --kb-root benchmark/{tag}/kb \
      --truth-root data/truth --json benchmark/{tag}/regression_pd.json
"""
from __future__ import annotations

import argparse
import csv as _csv
import json
import os
from pathlib import Path

from pharmacolib import paths
from pharmacolib.evaluation import truth as ct
from pharmacolib.pk import scholarpd as spd
# Shared scoring primitives live in evaluation.score_pk (the PK scorer). They are imported rather than
# duplicated so PD and PK stay numerically comparable; the planned eval_common refactor will
# promote them to a neutral home without changing behaviour.
from pharmacolib.evaluation.score_pk import (
    TEST_KB, _fmt, _kv_agree, _label_score, _load, _params_map,
)

DOMAIN = "pd"

# Record-level classification fields: truth key → how to read it out of an interpret record.
CLASS_FIELDS: dict[str, callable] = {
    "biomarker_id":     lambda r: (r.get("response") or {}).get("biomarker_id"),
    "model_family":     lambda r: r.get("model_family"),
    "template_id":      lambda r: r.get("template_id"),
    "effect_form":      lambda r: r.get("effect_form"),
    "effect_direction": lambda r: r.get("effect_direction"),
    "driver_kind":      lambda r: (r.get("driver") or {}).get("kind"),
    "pd_tier":          lambda r: r.get("pd_tier"),
    "status":           lambda r: r.get("status"),
}


def _norm_val(v) -> str:
    return str(v if v is not None else "").strip().lower()


def _truth_class(block: dict) -> dict:
    """{field: value} for the classification fields the curator actually pinned. `biomarker_id`
    may be written either at the top level or under `response:` (where the scaffold puts it)."""
    out = {}
    for f in CLASS_FIELDS:
        v = block.get(f)
        if v in (None, "") and f == "biomarker_id":
            v = (block.get("response") or {}).get("biomarker_id")
        if v not in (None, ""):
            out[f] = v
    return out


def _is_negative(block: dict) -> bool:
    return str((block or {}).get("expected", "")).lower() == "none"


def _truth_params(block: dict) -> dict:
    """{(parameter_id, symbol): row} for a truth record; empty for an `expected: none` entry."""
    if _is_negative(block):
        return {}
    return _params_map({"parameters": (block or {}).get("params", [])})


def _align_keys(truth: dict, interp: dict, *, threshold: float = 0.5,
                tolerance: float = 1e-3) -> dict:
    """{truth_key: interpret_key}. A PD key is {stem}::{response_abbrev}, and the abbrev is the
    paper's own wording slugged by the pipeline ('Temp' vs 'temperature', 'PDA_Closure' vs
    'pda_closure'). Exact matches bind first; the rest bind to the best-scoring UNCLAIMED
    extraction key of the SAME paper, so scoring measures the extraction, not the curator's
    guess at the slug."""
    out = {k: k for k in truth if k in interp}
    claimed = set(out.values())
    cands = []
    for tk in truth:
        if tk in out:
            continue
        stem, _, tlabel = tk.partition("::")
        for ik in interp:
            if not ik.startswith(f"{stem}::") or ik in claimed:
                continue
            ilabel = ik.split("::", 1)[1]
            rec = interp.get(ik) or {}
            resp = rec.get("response") or {}
            s = max(_label_score(tlabel, ilabel),
                    _label_score(tlabel, str(resp.get("abbrev") or "")),
                    _label_score(tlabel, str(resp.get("name") or "")))
            if s >= threshold:
                cands.append((s, tk, ik))
    for s, tk, ik in sorted(cands, key=lambda c: -c[0]):
        if tk in out or ik in claimed:
            continue
        out[tk] = ik
        claimed.add(ik)
    # A label the slug rules cannot pair (truth 'Temp::ibu05' for one dose arm, extraction
    # 'Rectal_temperature' and 'Rectal_temperature::2') still pairs by content: the share of the
    # truth record's parameters an unclaimed record of the same paper reproduces, Q-code and value.
    cands = []
    for tk in truth:
        t = _truth_params(truth[tk] or {})
        if tk in out or not t:
            continue
        stem = tk.partition("::")[0]
        for ik in interp:
            if not ik.startswith(f"{stem}::") or ik in claimed:
                continue
            e = _params_map(interp.get(ik) or {})
            hits = sum(1 for q in t if q in e
                       and _kv_agree(e[q], t[q], tolerance).get("agreement") == "match")
            if hits / len(t) >= threshold:
                cands.append((hits / len(t), tk, ik))
    for s, tk, ik in sorted(cands, key=lambda c: (-c[0], c[1], c[2])):
        if tk in out or ik in claimed:
            continue
        out[tk] = ik
        claimed.add(ik)
    return out


def _rejected(pdir: Path, interp: dict | None = None,
              require_validated: bool = False) -> set:
    """Record keys validate did NOT accept — rejected outright, or never checked at all (see the
    note in evaluation.score_pk: scoring an unvalidated record as if it had passed rewards a run whose
    validate stage did not finish). An empty/missing cache falls back to scoring everything."""
    validated = _load(pdir, spd.VALIDATE_FILE)
    out = {k for k, v in validated.items()
           if ((v or {}).get("pd_validation", {}) or {}).get("provisional_status") == "rejected"}
    if require_validated and validated and interp:
        out |= {k for k in interp if k not in validated}
    return out


def _counts(tp: int, fp: int, fn: int, tn: int) -> dict:
    prec = tp / (tp + fp) if (tp + fp) else None
    rec = tp / (tp + fn) if (tp + fn) else None
    total = tp + tn + fp + fn
    return {"TP": tp, "FP": fp, "FN": fn, "TN": tn,
            "precision": prec, "recall": rec,
            "accuracy": (tp + tn) / total if total else None,
            "f1": (2 * prec * rec / (prec + rec)) if (prec and rec) else None}


def eval_drug(drug: str, *, tolerance: float = 1e-3, require_validated: bool = False,
              _only: set | None = None, _skip: set | None = None) -> dict:
    """Three scorecards + the per-record rows for one drug. {} if the drug has no _truth_pd.yaml.
    Papers whose full text is missing are scored apart as `internal` (see evaluation.score_pk)."""
    pdir = paths.find_drug_dir(drug) / "papers"
    truth = ct._load_file(ct.truth_path(drug, domain=DOMAIN))
    if not truth:
        return {}
    if _only is None and _skip is None:
        internal = ct.internal_stems(pdir, truth)
        res = eval_drug(drug, tolerance=tolerance, require_validated=require_validated, _skip=internal)
        if internal:
            res["internal"] = {"reason": "full text of the paper is missing",
                               "stems": sorted(internal),
                               **{k: v for k, v in eval_drug(
                                   drug, tolerance=tolerance, require_validated=require_validated,
                                   _only=internal).items() if k not in ("drug", "rows")}}
        return res
    truth_all = truth
    truth = {k: v for k, v in truth_all.items()
             if (_only is None or str(k).partition("::")[0] in _only)
             and (_skip is None or str(k).partition("::")[0] not in _skip)}
    interp = _load(pdir, spd.INTERPRET_FILE)
    rejected = _rejected(pdir, interp, require_validated)
    keymap = _align_keys(truth, interp, tolerance=tolerance)

    universe = set()                       # parameter universe = every Q-code in this drug's truth
    for blk in truth_all.values():
        universe |= set(_truth_params(blk))

    d_tp = d_fp = d_fn = d_tn = 0          # detection
    p_tp = p_fp = p_fn = p_tn = 0          # parameters
    c_hits = c_fields = 0                  # classification
    rows = []                              # (record, scope, label, class, extracted, truth)

    claimed = set(keymap.values())
    for tkey in sorted(truth):
        block = truth[tkey] or {}
        ekey = keymap.get(tkey)
        rec = (interp.get(ekey) or {}) if (ekey and ekey not in rejected) else {}
        negative = _is_negative(block)

        # ── detection ────────────────────────────────────────────────────────
        if negative:
            if rec:
                d_fp += 1
                rows.append((tkey, "detection", "record", "FP", ekey, None))
            else:
                d_tn += 1
                rows.append((tkey, "detection", "record", "TN", None, None))
        elif rec:
            d_tp += 1
        else:
            d_fn += 1
            rows.append((tkey, "detection", "record", "FN", None, tkey))

        # ── parameters ───────────────────────────────────────────────────────
        t = _truth_params(block)
        e = _params_map(rec) if rec else {}
        for q in sorted(set(universe) | set(e)):
            lbl = q[0] if not q[1] else f"{q[0]}:{q[1]}"
            in_t, in_e = q in t, q in e
            if in_t and in_e:
                verdict = _kv_agree(e[q], t[q], tolerance)
                if verdict.get("agreement") == "match":
                    p_tp += 1
                else:
                    p_fn += 1
                    rows.append((tkey, "param", lbl, "FN", verdict.get("extracted"),
                                 verdict.get("truth")))
            elif in_t:
                p_fn += 1
                rows.append((tkey, "param", lbl, "FN", None, t[q].get("value")))
            elif in_e:
                p_fp += 1
                rows.append((tkey, "param", lbl, "FP", e[q].get("value"), None))
            else:
                p_tn += 1

        # ── classification ───────────────────────────────────────────────────
        # A negative record asserts there is NO PD model in the paper, so its record-level fields
        # describe nothing and are not scored — the detection scorecard already carries the verdict.
        for field, tv in ({} if negative else _truth_class(block)).items():
            c_fields += 1
            ev = CLASS_FIELDS[field](rec) if rec else None
            if _norm_val(ev) == _norm_val(tv):
                c_hits += 1
            else:
                rows.append((tkey, "class", field, "MISS", ev, tv))

    # extraction records for a CURATED paper that the truth does not describe at all → spurious
    curated_stems = {k.partition("::")[0] for k in truth}
    for ekey in sorted(interp):
        if ekey in claimed or ekey in rejected:
            continue
        if ekey.partition("::")[0] in curated_stems:
            d_fp += 1
            rows.append((ekey, "detection", "record", "FP", ekey, None))

    detection = _counts(d_tp, d_fp, d_fn, d_tn)
    params = _counts(p_tp, p_fp, p_fn, p_tn)
    pooled = _counts(d_tp + p_tp, d_fp + p_fp, d_fn + p_fn, d_tn + p_tn)
    return {"drug": drug, "records": len(truth), "universe": len(universe),
            "detection": detection, "params": params,
            "classification": {"fields": c_fields, "hits": c_hits,
                               "accuracy": (c_hits / c_fields) if c_fields else None},
            **pooled, "rows": rows}


def aggregate(results: list[dict]) -> dict:
    """Pooled scorecards over per-drug eval_drug() results."""
    out = {}
    for card in ("detection", "params"):
        s = {k: sum(r[card][k] for r in results) for k in ("TP", "FP", "FN", "TN")}
        out[card] = _counts(s["TP"], s["FP"], s["FN"], s["TN"])
    cf = sum(r["classification"]["fields"] for r in results)
    ch = sum(r["classification"]["hits"] for r in results)
    out["classification"] = {"fields": cf, "hits": ch, "accuracy": (ch / cf) if cf else None}
    pooled = {k: sum(r[k] for r in results) for k in ("TP", "FP", "FN", "TN")}
    out.update(_counts(pooled["TP"], pooled["FP"], pooled["FN"], pooled["TN"]))
    out["records"] = sum(r["records"] for r in results)
    out["drugs"] = len(results)
    return out


def _row(name: str, r: dict) -> str:
    d, p, c = r["detection"], r["params"], r["classification"]
    cls = f"{c['hits']}/{c['fields']}" if c["fields"] else "—"
    return (f"{name:16}{r['records']:>6}"
            f"{d['TP']:>4}{d['FP']:>4}{d['FN']:>4}{d['TN']:>4}"
            f"{p['TP']:>5}{p['FP']:>4}{p['FN']:>4}{p['TN']:>4}"
            f"{cls:>9}{_fmt(c['accuracy']):>8}{_fmt(r['accuracy']):>8}{_fmt(r['f1']):>8}")


def eval_set(drugs: list[str], *, tolerance: float, by_paper: bool,
             csv_path: str | None, require_validated: bool = False) -> dict:
    """Score *drugs*, print the table, return {"drugs": [...], "total": {...}}."""
    results = []
    for d in drugs:
        try:
            r = eval_drug(d, tolerance=tolerance, require_validated=require_validated)
        except FileNotFoundError:
            r = {}
        if r:
            results.append(r)
    if not results:
        print("[eval-pd] no drug with a _truth_pd.yaml in the selection")
        return {}
    hdr = (f"{'drug':16}{'recs':>6}{'dTP':>4}{'dFP':>4}{'dFN':>4}{'dTN':>4}"
           f"{'pTP':>5}{'pFP':>4}{'pFN':>4}{'pTN':>4}{'class':>9}{'cAcc':>8}{'acc':>8}{'F1':>8}")
    print(hdr); print("-" * len(hdr))
    for r in results:
        print(_row(r["drug"], r))
    agg = aggregate(results)
    internal = ct.internal_summary(results)
    print("-" * len(hdr))
    print(_row("TOTAL", agg))
    print(f"\ndetection: acc={_fmt(agg['detection']['accuracy'])}  "
          f"parameters: acc={_fmt(agg['params']['accuracy'])}  "
          f"classification: {agg['classification']['hits']}/{agg['classification']['fields']} "
          f"({_fmt(agg['classification']['accuracy'])})  "
          f"pooled acc={_fmt(agg['accuracy'])}")
    if internal:
        print(f"\n[internal] {internal['papers']} truth paper(s) without full text are left out of "
              f"the totals above ({', '.join(f'{d}: {len(v)}' for d, v in internal['drugs'].items())}); "
              f"their own counts TP={internal['TP']} FP={internal['FP']} FN={internal['FN']} "
              f"TN={internal['TN']} are tagged internal")
    if by_paper:
        print("\n=== per-record findings ===")
        for r in results:
            for key, scope, label, cls, ext, tru in r["rows"]:
                print(f"  {r['drug']:12} {key:28} {scope:10} {label:18} {cls:4} "
                      f"ext={ext} truth={tru}")
    if csv_path:
        with open(csv_path, "w", newline="", encoding="utf-8") as f:
            w = _csv.writer(f)
            w.writerow(["drug", "record", "scope", "label", "class", "extracted", "truth"])
            for r in results:
                for row in r["rows"]:
                    w.writerow([r["drug"], *row])
        print(f"\n[eval-pd] per-record rows → {csv_path}")
    return {"drugs": [{k: v for k, v in r.items() if k != "rows"} for r in results],
            "total": agg, **({"internal": internal} if internal else {})}


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--drug")
    ap.add_argument("--source", default=None,
                    choices=["all", "dbs", "dph", "ddd", "dse", "pgx", "pgx_only", "atc",
                             "combinations"],
                    help="restrict to a source's drug set (default: every drug in the KB)")
    ap.add_argument("--kb-root", help="KB root to read truth + interpret from "
                    "(default: the regression test KB, data/truth)")
    ap.add_argument("--no-test-kb", action="store_true",
                    help="use the real/active KB (or $PHARMACOLIB_KB_ROOT) instead of the test KB")
    ap.add_argument("--truth-root", help="KB root holding _truth_pd.yaml, when the truth does NOT "
                    "live beside the extraction being scored")
    ap.add_argument("--tolerance", type=float, default=1e-3,
                    help="relative epsilon for a value match (default 1e-3)")
    ap.add_argument("--by-paper", action="store_true", help="list every finding")
    ap.add_argument("--csv", help="write per-record findings to CSV")
    ap.add_argument("--json", help="write the per-drug + aggregate scores to this JSON file")
    args = ap.parse_args()

    if args.kb_root:
        os.environ["PHARMACOLIB_KB_ROOT"] = str(Path(args.kb_root).resolve())
    elif not args.no_test_kb and not os.environ.get("PHARMACOLIB_KB_ROOT"):
        if TEST_KB.is_dir():
            os.environ["PHARMACOLIB_KB_ROOT"] = str(TEST_KB)
        else:
            print(f"[eval-pd] test KB not found at {TEST_KB} — run pharmacolib/evaluation/build_test_kb.py "
                  f"(or pass --no-test-kb)")
            return
    if args.truth_root:
        os.environ[ct.TRUTH_ROOT_ENV] = str(Path(args.truth_root).resolve())
    elif args.kb_root and not os.environ.get(ct.TRUTH_ROOT_ENV) and TEST_KB.is_dir():
        if Path(args.kb_root).resolve() != TEST_KB.resolve():
            os.environ[ct.TRUTH_ROOT_ENV] = str(TEST_KB)
    print(f"[eval-pd] KB root: {paths.kb_root()}")
    if os.environ.get(ct.TRUTH_ROOT_ENV):
        print(f"[eval-pd] truth root: {os.environ[ct.TRUTH_ROOT_ENV]}")

    if args.drug:
        drugs = [args.drug]
    elif args.source:
        drugs = [d.name[len("drug_"):] for d in paths.resolve_source_dirs(args.source)]
    else:
        drugs = [d.name[len("drug_"):] for d in paths.iter_drug_dirs()]
    summary = eval_set(drugs, tolerance=args.tolerance, by_paper=args.by_paper, csv_path=args.csv)
    if args.json:
        Path(args.json).parent.mkdir(parents=True, exist_ok=True)
        Path(args.json).write_text(json.dumps(summary, indent=2), encoding="utf-8")
        print(f"[eval-pd] scores → {args.json}")


if __name__ == "__main__":
    main()
