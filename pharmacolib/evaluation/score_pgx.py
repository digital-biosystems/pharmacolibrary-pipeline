#!/usr/bin/env python3
"""
pk/eval_truth_pgx.py — score PGx extraction against the hand-curated ground truth
(_truth_pgx.yaml), the PGx counterpart of evaluation.score_pk / evaluation.score_pd.

A PGx record carries no Q-coded parameter list at all. Its payload is a per-phenotype effect
map (`theta`), the PK/PD parameter it attaches to, and the routing decision (a real covariate θ
vs association-only evidence vs a safety allele). So it is scored with three scorecards:

  detection       did the pipeline produce a record for each gene the paper reports?
                  Keyed {stem}::{gene}, TP/FP/FN/TN over the curated papers. Only records
                  with status 'extracted' count; evidence_only and route_to_review are not
                  findings.
  theta           per (gene, phenotype): the effect size, within a relative tolerance.
                  A phenotype the paper never reported is a false positive — fabricated θ
                  is the failure this scorecard exists to catch.
  classification  the pinned record fields (mechanism, applies_to, target_parameter_id,
                  reference_category, phenotype_system, status, evidence_type, route_to,
                  safety_flag): hits/fields.

Reported accuracy pools DETECTION + THETA. Classification stays separate for the same reason
as in PD: a gene with many phenotypes must not be able to hide a wrong attachment target.

The truth is keyed {stem}::{gene}, deliberately NOT the pipeline's
{stem}::{gene}::{target_parameter_id}: the target Q-code is a SCORED FIELD, so folding it into
the key would make one wrong attachment score as both a false positive and a false negative and
count the same mistake twice.

GUIDELINE-DERIVED RECORDS (stem 'guideline', status 'guideline_estimate') are hidden from the
scorer by default: they are deterministic lookups from the ClinPGx reference data, not an LLM
reading a paper. A curated `guideline::{gene}` truth block therefore scores as a missed record
until --include-guideline is passed; guideline records the truth does not mention are never
counted either way (spurious records are only counted for stems the truth curates).

Usage:
  python -m pharmacolib.evaluation.score_pgx                       # curated drugs (test KB)
  python -m pharmacolib.evaluation.score_pgx --drug warfarin --by-paper
  python -m pharmacolib.evaluation.score_pgx --kb-root benchmark/{tag}/kb \
      --truth-root data/truth --json benchmark/{tag}/regression_pgx.json
"""
from __future__ import annotations

import argparse
import csv as _csv
import json
import os
from pathlib import Path

from pharmacolib import paths
from pharmacolib.evaluation import truth as ct
from pharmacolib.pk import scholarpgx as spgx
# Shared scoring primitives (see the note in evaluation.score_pd).
from pharmacolib.evaluation.score_pk import TEST_KB, _fmt, _label_score, _load, _to_number
from pharmacolib.evaluation.score_pd import _counts, _norm_val

DOMAIN = "pgx"

# Record-level fields: truth key → how to read it out of an interpret record.
CLASS_FIELDS: dict[str, callable] = {
    "mechanism":            lambda r: r.get("mechanism"),
    "applies_to":           lambda r: r.get("applies_to"),
    "target_parameter_id":  lambda r: r.get("target_parameter_id"),
    "reference_category":   lambda r: r.get("reference_category"),
    "phenotype_system":     lambda r: r.get("phenotype_system"),
    "status":               lambda r: r.get("status"),
    "evidence_type":        lambda r: r.get("evidence_type"),
    "route_to":             lambda r: r.get("route_to"),
    # presence, not content: does the record carry a safety flag at all?
    "safety_flag":          lambda r: "yes" if r.get("safety_flags") else "no",
}

GUIDELINE_STEM = "guideline"


def _is_guideline(key: str, rec: dict) -> bool:
    return (key.partition("::")[0] == GUIDELINE_STEM
            or str((rec or {}).get("status", "")) == "guideline_estimate")


def _is_negative(block: dict) -> bool:
    return str((block or {}).get("expected", "")).lower() == "none"


def _truth_class(block: dict) -> dict:
    """{field: value} for the fields the curator pinned. `safety_flag` accepts a bool."""
    out = {}
    for f in CLASS_FIELDS:
        v = block.get(f)
        if isinstance(v, bool):
            v = "yes" if v else "no"
        if v not in (None, ""):
            out[f] = v
    return out


def _truth_theta(block: dict) -> dict:
    """{phenotype: value} for a truth record; empty for a negative or association-only entry."""
    if _is_negative(block):
        return {}
    return {str(k): v for k, v in (block.get("theta") or {}).items()}


def truth_effects(block: dict) -> list[dict]:
    """The gene's effects, one per parameter it acts on: [{target_parameter_id, target_symbol,
    equation, theta}]. A record may list several under `effects:` (Jung_2024's CYP2C19 acts on
    fm1 AND fm2); the original single-target form (`target_parameter_id` + `theta` at the top)
    reads as one effect. `equation` is the paper's expression, kept as written — documentation
    and the consistency check's input, never a scored string; θ is what is scored."""
    if _is_negative(block):
        return []
    if block.get("effects"):
        return [{"target_parameter_id": e.get("target_parameter_id"),
                 "target_symbol": e.get("target_symbol"), "equation": e.get("equation"),
                 "theta": {str(k): v for k, v in (e.get("theta") or {}).items()}}
                for e in block["effects"] if isinstance(e, dict)]
    th = _truth_theta(block)
    return ([{"target_parameter_id": block.get("target_parameter_id"), "target_symbol": None,
              "equation": block.get("equation"), "theta": th}] if th else [])


def _theta_agree(ext, tru, tol: float) -> tuple[bool, str]:
    """Relative agreement, with an absolute fallback at a truth of 0 (the reference category,
    where a relative error is undefined and every value is infinitely far from it)."""
    ev, _ = _to_number(ext)
    tv, _ = _to_number(tru)
    if ev is None or tv is None:
        return _norm_val(ext) == _norm_val(tru), "value_missing"
    if abs(tv) < 1e-12:
        return abs(ev) <= max(tol, 1e-9), "value_mismatch"
    return (abs(ev - tv) / abs(tv)) <= tol, "value_mismatch"


def _gene_records(truth: dict, interp: dict, *, threshold: float = 0.8) -> dict:
    """{truth_key: [interpret keys of that paper's gene]} — every record the pipeline produced
    for the gene (one per target), best gene-name match first. Bound once: a record claimed by
    one truth key is not offered to another."""
    out: dict[str, list] = {}
    claimed: set[str] = set()
    for tk in sorted(truth):
        stem, _, tgene = tk.partition("::")
        cands = []
        for ik in interp:
            parts = ik.split("::")
            if ik in claimed or len(parts) < 2 or parts[0] != stem:
                continue
            sc = _gene_score(tgene, parts[1])
            if sc >= threshold:
                cands.append((-sc, ik))
        out[tk] = [ik for _, ik in sorted(cands)]
        claimed.update(out[tk])
    return out


def _bind_effects(effects: list[dict], recs: list[str], interp: dict) -> list:
    """For each truth effect, the gene record that carries it: same target_parameter_id (and
    target symbol, when the record names one) first, else the first record left. A gene with
    one effect and one record binds as before."""
    left, out = list(recs), []
    for eff in effects:
        want, sym = str(eff.get("target_parameter_id") or ""), eff.get("target_symbol")
        def rank(ik):
            r = interp.get(ik) or {}
            tgt = str(r.get("target_parameter_id") or (ik.split("::") + ["", ""])[2])
            return (0 if want and tgt == want else 1,
                    0 if sym and str(r.get("target_symbol") or "") == sym else 1)
        pick = min(left, key=rank) if left else None
        if pick is not None:
            left.remove(pick)
        out.append(pick)
    return out


def _gene_score(a: str, b: str) -> float:
    """How well two gene names agree; an alias names the same gene (truth 'BCRP' is the
    pipeline's 'ABCG2')."""
    ha, hb = (spgx._ALIAS_TO_GENE.get(str(g or "").strip().upper(), str(g or "").strip().upper())
              for g in (a, b))
    return 1.0 if ha == hb else _label_score(a, b)


def _align_keys(truth: dict, interp: dict, *, threshold: float = 0.8) -> dict:
    """{truth_key: interpret_key}. Truth is keyed {stem}::{gene}; the pipeline emits
    {stem}::{gene}::{target_parameter_id} (or ::safety). Bind on (stem, gene) — gene symbols are
    matched leniently so a case/format difference ('CYP2C19' vs 'cyp2c19') still binds, but the
    threshold is high because two genes of the same family (CYP2C9 / CYP2C19) must NOT collide.
    When one gene produced several records (several targets), the one whose target matches the
    truth is preferred, so a wrong attachment is scored as a wrong field, not a missing record."""
    out: dict[str, str] = {}
    claimed: set[str] = set()
    for tk in sorted(truth):
        stem, _, tgene = tk.partition("::")
        want = str((truth[tk] or {}).get("target_parameter_id") or "")
        best, best_s = None, 0.0
        for ik in interp:
            if ik in claimed:
                continue
            parts = ik.split("::")
            if len(parts) < 2 or parts[0] != stem:
                continue
            s = _gene_score(tgene, parts[1])
            if s < threshold:
                continue
            if want and len(parts) > 2 and parts[2] == want:
                s += 0.5                       # exact target: prefer this record for this gene
            if s > best_s:
                best, best_s = ik, s
        if best:
            out[tk] = best
            claimed.add(best)
    return out


def eval_drug(drug: str, *, tolerance: float = 1e-3, include_guideline: bool = False,
              _only: set | None = None, _skip: set | None = None) -> dict:
    """Three scorecards + per-record rows for one drug. {} if the drug has no _truth_pgx.yaml.
    Papers whose full text is missing are scored apart as `internal` (see evaluation.score_pk)."""
    pdir = paths.find_drug_dir(drug) / "papers"
    truth = ct._load_file(ct.truth_path(drug, domain=DOMAIN))
    if not truth:
        return {}
    if _only is None and _skip is None:
        internal = ct.internal_stems(pdir, truth)
        res = eval_drug(drug, tolerance=tolerance, include_guideline=include_guideline, _skip=internal)
        if internal:
            res["internal"] = {"reason": "full text of the paper is missing",
                               "stems": sorted(internal),
                               **{k: v for k, v in eval_drug(
                                   drug, tolerance=tolerance, include_guideline=include_guideline,
                                   _only=internal).items() if k not in ("drug", "rows")}}
        return res
    truth = {k: v for k, v in truth.items()
             if (_only is None or str(k).partition("::")[0] in _only)
             and (_skip is None or str(k).partition("::")[0] not in _skip)}
    interp = _load(pdir, spgx.INTERPRET_FILE)
    if not include_guideline:
        interp = {k: v for k, v in interp.items() if not _is_guideline(k, v)}
    # only an extracted record is a finding: an evidence_only record is the pipeline saying it
    # noticed the gene and did NOT extract it (Chung_2016::CYP2C9, a cross-drug mention in a
    # review, is held back exactly so), and route_to_review awaits a person
    interp = {k: v for k, v in interp.items() if (v or {}).get("status") == "extracted"}
    validated = _load(pdir, spgx.VALIDATE_FILE)
    rejected = {k for k, v in validated.items()
                if ((v or {}).get("pgx_validation", {}) or {}).get("provisional_status")
                == "rejected"}
    generecs = _gene_records(truth, interp)

    d_tp = d_fp = d_fn = d_tn = 0
    t_tp = t_fp = t_fn = 0
    c_hits = c_fields = 0
    rows = []

    claimed_here: set[str] = set()
    for tkey in sorted(truth):
        block = truth[tkey] or {}
        live = [k for k in generecs.get(tkey, []) if k not in rejected]
        effects = truth_effects(block)
        bound = _bind_effects(effects, live, interp)
        ekey = next((k for k in bound if k), live[0] if live else None)
        rec = (interp.get(ekey) or {}) if ekey else {}
        used = {k for k in bound if k} | ({ekey} if ekey else set())
        negative = _is_negative(block)

        # ── detection ────────────────────────────────────────────────────────
        if negative:
            if rec:
                d_fp += 1
                rows.append((tkey, "detection", "record", "FP", ekey, None))
            else:
                d_tn += 1
        elif rec:
            d_tp += 1
        else:
            d_fn += 1
            rows.append((tkey, "detection", "record", "FN", None, tkey))

        # ── theta ────────────────────────────────────────────────────────────
        # One comparison per effect; a single-effect record keeps its plain phenotype labels.
        pairs = list(zip(effects, bound)) or ([({"theta": {}}, ekey)] if ekey else [])
        for eff, bkey in pairs:
            t_theta = eff.get("theta") or {}
            brec = interp.get(bkey) or {} if bkey else {}
            e_theta = {str(k): v for k, v in (brec.get("theta") or {}).items()}
            tag = (f"{eff.get('target_symbol') or eff.get('target_parameter_id')}:"
                   if len(effects) > 1 else "")
            for ph in sorted(set(t_theta) | set(e_theta)):
                in_t, in_e = ph in t_theta, ph in e_theta
                if in_t and in_e:
                    ok, why = _theta_agree(e_theta[ph], t_theta[ph], tolerance)
                    if ok:
                        t_tp += 1
                    else:
                        t_fn += 1
                        rows.append((tkey, "theta", tag + ph, "FN", e_theta[ph], t_theta[ph]))
                elif in_t:
                    t_fn += 1
                    rows.append((tkey, "theta", tag + ph, "FN", None, t_theta[ph]))
                else:
                    t_fp += 1          # a phenotype the paper never reported — fabricated θ
                    rows.append((tkey, "theta", tag + ph, "FP", e_theta[ph], None))

        # ── classification ───────────────────────────────────────────────────
        for field, tv in ({} if negative else _truth_class(block)).items():
            c_fields += 1
            ev = CLASS_FIELDS[field](rec) if rec else None
            if _norm_val(ev) == _norm_val(tv):
                c_hits += 1
            else:
                rows.append((tkey, "class", field, "MISS", ev, tv))
        if block.get("effects") and not negative:
            # each effect's attachment target is a field of its own
            for eff, bkey in zip(effects, bound):
                tv = eff.get("target_parameter_id")
                if not tv:
                    continue
                c_fields += 1
                ev = (interp.get(bkey) or {}).get("target_parameter_id") if bkey else None
                if _norm_val(ev) == _norm_val(tv):
                    c_hits += 1
                else:
                    rows.append((tkey, "class", f"{eff.get('target_symbol') or tv}:target_parameter_id",
                                 "MISS", ev, tv))
        claimed_here.update(used)

    # a record for a CURATED paper that the truth does not describe → spurious gene
    curated_stems = {k.partition("::")[0] for k in truth}
    claimed = claimed_here
    for ekey in sorted(interp):
        if ekey in claimed or ekey in rejected:
            continue
        if ekey.partition("::")[0] in curated_stems:
            d_fp += 1
            rows.append((ekey, "detection", "record", "FP", ekey, None))

    detection = _counts(d_tp, d_fp, d_fn, d_tn)
    theta = _counts(t_tp, t_fp, t_fn, 0)      # no TN: a phenotype absent from both is not an event
    pooled = _counts(d_tp + t_tp, d_fp + t_fp, d_fn + t_fn, d_tn)
    return {"drug": drug, "records": len(truth),
            "detection": detection, "theta": theta,
            "classification": {"fields": c_fields, "hits": c_hits,
                               "accuracy": (c_hits / c_fields) if c_fields else None},
            **pooled, "rows": rows}


def aggregate(results: list[dict]) -> dict:
    out = {}
    for card in ("detection", "theta"):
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
    d, t, c = r["detection"], r["theta"], r["classification"]
    cls = f"{c['hits']}/{c['fields']}" if c["fields"] else "—"
    return (f"{name:16}{r['records']:>6}"
            f"{d['TP']:>4}{d['FP']:>4}{d['FN']:>4}{d['TN']:>4}"
            f"{t['TP']:>5}{t['FP']:>4}{t['FN']:>4}"
            f"{cls:>9}{_fmt(c['accuracy']):>8}{_fmt(r['accuracy']):>8}{_fmt(r['f1']):>8}")


def eval_set(drugs: list[str], *, tolerance: float, by_paper: bool, csv_path: str | None,
             include_guideline: bool = False) -> dict:
    results = []
    for d in drugs:
        try:
            r = eval_drug(d, tolerance=tolerance, include_guideline=include_guideline)
        except FileNotFoundError:
            r = {}
        if r:
            results.append(r)
    if not results:
        print("[eval-pgx] no drug with a _truth_pgx.yaml in the selection")
        return {}
    hdr = (f"{'drug':16}{'recs':>6}{'dTP':>4}{'dFP':>4}{'dFN':>4}{'dTN':>4}"
           f"{'θTP':>5}{'θFP':>4}{'θFN':>4}{'class':>9}{'cAcc':>8}{'acc':>8}{'F1':>8}")
    print(hdr); print("-" * len(hdr))
    for r in results:
        print(_row(r["drug"], r))
    agg = aggregate(results)
    internal = ct.internal_summary(results)
    print("-" * len(hdr))
    print(_row("TOTAL", agg))
    print(f"\ndetection: acc={_fmt(agg['detection']['accuracy'])}  "
          f"theta: acc={_fmt(agg['theta']['accuracy'])}  "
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
                print(f"  {r['drug']:12} {key:30} {scope:10} {label:20} {cls:4} "
                      f"ext={ext} truth={tru}")
    if csv_path:
        with open(csv_path, "w", newline="", encoding="utf-8") as f:
            w = _csv.writer(f)
            w.writerow(["drug", "record", "scope", "label", "class", "extracted", "truth"])
            for r in results:
                for row in r["rows"]:
                    w.writerow([r["drug"], *row])
        print(f"\n[eval-pgx] per-record rows → {csv_path}")
    return {"drugs": [{k: v for k, v in r.items() if k != "rows"} for r in results],
            "total": agg, **({"internal": internal} if internal else {})}


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--drug")
    ap.add_argument("--source", default=None,
                    choices=["all", "dbs", "dph", "ddd", "dse", "pgx", "pgx_only", "atc",
                             "combinations"])
    ap.add_argument("--kb-root", help="KB root to read truth + interpret from "
                    "(default: the regression test KB)")
    ap.add_argument("--no-test-kb", action="store_true",
                    help="use the real/active KB (or $PHARMACOLIB_KB_ROOT) instead of the test KB")
    ap.add_argument("--truth-root", help="KB root holding _truth_pgx.yaml, when it does not live "
                    "beside the extraction being scored")
    ap.add_argument("--tolerance", type=float, default=1e-3,
                    help="relative epsilon for a θ match (default 1e-3)")
    ap.add_argument("--include-guideline", action="store_true",
                    help="also score guideline-derived records (ClinPGx reference lookups, "
                         "excluded by default — they are not an LLM extraction)")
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
            print(f"[eval-pgx] test KB not found at {TEST_KB} — run "
                  f"pharmacolib/evaluation/build_test_kb.py (or pass --no-test-kb)")
            return
    if args.truth_root:
        os.environ[ct.TRUTH_ROOT_ENV] = str(Path(args.truth_root).resolve())
    elif args.kb_root and not os.environ.get(ct.TRUTH_ROOT_ENV) and TEST_KB.is_dir():
        if Path(args.kb_root).resolve() != TEST_KB.resolve():
            os.environ[ct.TRUTH_ROOT_ENV] = str(TEST_KB)
    print(f"[eval-pgx] KB root: {paths.kb_root()}")
    if os.environ.get(ct.TRUTH_ROOT_ENV):
        print(f"[eval-pgx] truth root: {os.environ[ct.TRUTH_ROOT_ENV]}")

    if args.drug:
        drugs = [args.drug]
    elif args.source:
        drugs = [d.name[len("drug_"):] for d in paths.resolve_source_dirs(args.source)]
    else:
        drugs = [d.name[len("drug_"):] for d in paths.iter_drug_dirs()]
    summary = eval_set(drugs, tolerance=args.tolerance, by_paper=args.by_paper,
                       csv_path=args.csv, include_guideline=args.include_guideline)
    if args.json:
        Path(args.json).parent.mkdir(parents=True, exist_ok=True)
        Path(args.json).write_text(json.dumps(summary, indent=2), encoding="utf-8")
        print(f"[eval-pgx] scores → {args.json}")


if __name__ == "__main__":
    main()
