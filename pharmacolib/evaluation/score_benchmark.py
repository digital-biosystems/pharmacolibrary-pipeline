#!/usr/bin/env python3
"""
pk/eval_benchmark.py — score BENCHMARK runs against the curated ground truth.

A benchmark run (`scholar_agent_set --benchmark`) writes each backend/model combo's extraction
into its own KB overlay, benchmark/{tag}/kb/, so this reads that overlay exactly like a KB —
the results being scored are THAT RUN's, never the canonical knowledgebase and never whatever
the regression harness last wrote into data/truth.

The curated truth (`_truth_pk.yaml`) lives in the regression KB, not in the overlay, so the two
roots are given separately: PHARMACOLIB_KB_ROOT = the overlay (what was extracted),
PHARMACOLIB_TRUTH_ROOT = data/truth (what is correct). Scoring itself is
evaluation.score_pk — same confusion counts, same tolerance, same per-paper universe — so a benchmark
tag's numbers are directly comparable with `scripts/eval/regtest.sh`'s.

Only papers listed in a drug's truth file are scored, so an overlay holding the drug's whole
paper set is fine: the extra papers are ignored rather than counted as false positives. The
'ddd' benchmark panel is exactly the curated set (metformin, ibuprofen, amoxicillin,
semaglutide, tolvaptan), so a `--source ddd` benchmark is fully scorable.

Each run writes its own report to benchmark/{tag}/regression.json and prints the delta against
both the previous report (drift) and the tag's ACCEPTED baseline,
benchmark/{tag}/regression_baseline.json, which only --update-baseline writes. The exit code
gates on the baseline — non-zero when accuracy dropped by more than --eps — so a regression
cannot quietly become the new normal the way it would if each run rebased on the last.

Usage:
  python -m pharmacolib.evaluation.score_benchmark                     # every tag with an overlay
  python -m pharmacolib.evaluation.score_benchmark --backend ollama --model qwen3.6:27b-q8_0
  python -m pharmacolib.evaluation.score_benchmark --tag openai__gpt_5_6_luna__high --by-paper
  python -m pharmacolib.evaluation.score_benchmark --drug metformin --tag ollama__gpt_oss_120b
  python -m pharmacolib.evaluation.score_benchmark --tag ollama__gpt_oss_120b --update-baseline
"""
from __future__ import annotations

import argparse
import json
import os
from datetime import datetime, timezone
from pathlib import Path

from pharmacolib import paths
from pharmacolib.evaluation import truth as ct
from pharmacolib.evaluation import score_pk as et
from pharmacolib.evaluation import score_pd as etpd
from pharmacolib.evaluation import score_pgx as etpgx
from pharmacolib.pk.scholar_agent import bench_tag

DEFAULT_OUT = str(paths.benchmark_root())
DEFAULT_TRUTH_ROOT = paths.TRUTH_ROOT
REPORT_FILE = "regression.json"            # THIS run's report — always (re)written
BASELINE_FILE = "regression_baseline.json"  # ACCEPTED scores — only written by --update-baseline

# Scorers per extraction domain (same registry as the regression harness). Each domain writes its
# OWN report/baseline files so scoring one never overwrites another's accepted scores.
EVALS = {"pk": et, "pd": etpd, "pgx": etpgx}


def _report_file(domain: str) -> str:
    return REPORT_FILE if domain == "pk" else f"regression_{domain}.json"


def _baseline_file(domain: str) -> str:
    return BASELINE_FILE if domain == "pk" else f"regression_{domain}_baseline.json"


def overlay_kb(out_root: Path, tag: str) -> Path:
    """The KB overlay a benchmark run wrote for *tag* (scholar_agent.bench_overlay_dir's root)."""
    return out_root / tag / "kb"


def discover_tags(out_root: Path) -> list[str]:
    """Every tag under *out_root* that has a KB overlay to score (sorted; ignores stray files
    and pre-overlay benchmark dirs, which hold only per-drug benchmark.json)."""
    if not out_root.is_dir():
        return []
    return sorted(d.name for d in out_root.iterdir()
                  if d.is_dir() and overlay_kb(out_root, d.name).is_dir())


def _elapsed_s(out_root: Path, tag: str) -> float | None:
    """Total wall-clock the benchmark spent on this tag, summed over its per-drug reports."""
    total = 0.0
    seen = False
    for bj in sorted((out_root / tag).glob("drug_*/benchmark.json")):
        try:
            data = json.loads(bj.read_text(encoding="utf-8"))
        except (OSError, ValueError):
            continue
        t = (data.get("timings_s") or {}).get("total")
        if isinstance(t, (int, float)):
            total += float(t)
            seen = True
    return total if seen else None


def _tokens(out_root: Path, tag: str) -> dict | None:
    """LLM tokens the tag's extraction spent, summed over its drugs: {in, out, calls}.

    Two sources, first one that answers wins per drug: the per-drug benchmark.json `tokens`
    block (the naive scholar writes it) and the overlay's papers/_token_usage.yaml `total`
    (what the staged pipeline persists per drug — the LAST run's accumulator, which for a
    `--benchmark` overlay is exactly that run). None when neither exists."""
    tot = {"in": 0, "out": 0, "calls": 0}
    seen = False
    for bj in sorted((out_root / tag).glob("drug_*/benchmark.json")):
        try:
            t = (json.loads(bj.read_text(encoding="utf-8")) or {}).get("tokens") or {}
        except (OSError, ValueError):
            t = {}
        if not t:
            tu = bj.parent.parent / "kb" / "drugs" / bj.parent.name / "papers" / "_token_usage.yaml"
            try:
                import yaml
                t = (yaml.safe_load(tu.read_text(encoding="utf-8")) or {}).get("total") or {}
            except (OSError, ValueError, ImportError):
                t = {}
        if t:
            seen = True
            for k in tot:
                tot[k] += int(t.get(k) or 0)
    return tot if seen else None


def _read_json(p: Path) -> dict:
    try:
        return json.loads(p.read_text(encoding="utf-8"))
    except (OSError, ValueError):
        return {}


def _fmt(x) -> str:
    return f"{x:.3f}" if isinstance(x, float) else "—"


def _agg_accuracy(rows: list[dict]) -> float | None:
    """Aggregate accuracy over *rows*, from the confusion counts where they exist.

    Recomputed rather than averaged, so a drug with many records weighs more than one with
    few — the same way `total` is built. Domains whose rows carry no TP/FP/FN/TN (PD, PGx)
    fall back to the mean of the per-drug accuracies.
    """
    if not rows:
        return None
    if all(all(k in r for k in ("TP", "FP", "FN", "TN")) for r in rows):
        tp = sum(r["TP"] for r in rows); fp = sum(r["FP"] for r in rows)
        fn = sum(r["FN"] for r in rows); tn = sum(r["TN"] for r in rows)
        d = tp + fp + fn + tn
        return (tp + tn) / d if d else None
    accs = [r["accuracy"] for r in rows if r.get("accuracy") is not None]
    return sum(accs) / len(accs) if accs else None


def _gate_on_shared(report: dict, baseline: dict) -> dict | None:
    """Compare a report with its baseline over the drugs they BOTH cover.

    A baseline records the scores of one drug set. Comparing a tag's `total` against it after
    the set has changed compares two different questions: add a drug that scores below the
    tag's mean and the aggregate falls, which is not a regression but looks exactly like one.
    That is what failed openai__gpt_5_6_terra__high — 0.746 vs a 0.775 baseline, where the six
    drugs the baseline actually covers still score 0.775 to three decimals.

    So the gate runs on the intersection, and drugs added or dropped since the baseline are
    reported rather than silently folded into a number.
    """
    cur = {r.get("drug"): r for r in (report.get("drugs") or []) if r.get("drug")}
    base = {r.get("drug"): r for r in (baseline.get("drugs") or []) if r.get("drug")}
    if not cur or not base:
        return None                      # legacy baseline with no per-drug detail
    shared = sorted(set(cur) & set(base))
    if not shared:
        return None
    return {
        "shared": shared,
        "added": sorted(set(cur) - set(base)),
        "dropped": sorted(set(base) - set(cur)),
        "accuracy": _agg_accuracy([cur[d] for d in shared]),
        "baseline_accuracy": _agg_accuracy([base[d] for d in shared]),
    }


def _partial_overlay(out_root: Path, tag: str, scored: list[str]) -> dict | None:
    """Is the overlay these scores came from still being written? None when it looks complete.

    summary.json is written only when a sweep REACHES ITS END, so it is the marker of a
    finished run. Two ways an overlay can be mid-flight:

      * a drug is scored that summary.json has never heard of — it is being extracted now;
      * a drug's papers/ is newer than summary.json — it is being RE-extracted (--force),
        which the drug-set test alone cannot see because the drug is already listed.

    This matters because scoring is cheap and read-only, so it is natural to run
    benchmark-regression-all.sh while a sweep is in progress. The numbers that come back look
    exactly like final ones; without this flag nothing in regression.json says otherwise, and
    a partial score can be quoted, compared, or (worst) accepted as a baseline.
    """
    summ_path = out_root / tag / "summary.json"
    summ = _read_json(summ_path)
    if not summ:
        return {"partial": True,
                 "reason": "no summary.json — no sweep of this tag has run to completion"}
    failed = [r.get("drug") for r in summ.get("per_drug", []) if r.get("error")]
    if failed:
        return {"partial": True, "reason": "benchmark extraction failed for one or more drugs",
                "drugs": failed}
    listed = {str(r.get("drug", "")).removeprefix("drug_") for r in (summ.get("per_drug") or [])}
    unlisted = sorted(d for d in scored if d not in listed)
    if unlisted:
        return {"partial": True,
                "reason": "scored drug(s) absent from summary.json — extraction in progress",
                "drugs": unlisted}
    try:
        cutoff = summ_path.stat().st_mtime
        newer = sorted(d for d in scored
                       if (out_root / tag / "kb" / "drugs" / f"drug_{d}" / "papers").exists()
                       and (out_root / tag / "kb" / "drugs" / f"drug_{d}" / "papers"
                            ).stat().st_mtime > cutoff)
    except OSError:
        return None
    if newer:
        return {"partial": True,
                "reason": "drug(s) re-extracted since the last completed sweep",
                "drugs": newer}
    return None


def eval_tag(tag: str, *, out_root: Path, truth_root: Path, drugs: list[str] | None = None,
             tolerance: float = 1e-3, by_paper: bool = False, save: bool = True,
             domain: str = "pk", require_validated: bool = True) -> dict:
    """Score one benchmark tag's overlay against the curated truth. {} if it has no overlay or
    no scorable drug. Reads the previously saved report (if any) before overwriting it, so the
    returned summary carries the accuracy delta."""
    kb = overlay_kb(out_root, tag)
    if not kb.is_dir():
        print(f"[bench-eval] {tag}: no KB overlay at {kb} — nothing to score")
        return {}

    # Point the readers: extraction comes from the overlay, truth from the curated regression KB.
    # Both are read dynamically per call, so switching them per tag inside one process is safe.
    os.environ["PHARMACOLIB_KB_ROOT"] = str(kb.resolve())
    os.environ[ct.TRUTH_ROOT_ENV] = str(truth_root.resolve())

    names = drugs or [d.name[len("drug_"):] for d in paths.iter_drug_dirs()]
    print(f"\n=== {tag} ===")
    print(f"[bench-eval] extraction: {kb}")
    print(f"[bench-eval] truth     : {truth_root}")
    # require_validated: comparing tags is exactly the case the flag exists for — a tag whose
    # validate stage did not finish must not collect true positives for records its own gate
    # never checked (see evaluation.score_pk.eval_drug).
    # The PGx scorer has no validate gate to require (guideline records are its own toggle, off
    # here as in regtest), so it does not take the flag — passing it was a TypeError that made
    # `--domain pgx` unusable for every tag.
    kw = {} if domain == "pgx" else {"require_validated": require_validated}
    summary = EVALS[domain].eval_set(names, tolerance=tolerance, by_paper=by_paper, csv_path=None,
                                     **kw)
    if not summary:
        return {}

    report_path = out_root / tag / _report_file(domain)
    previous = _read_json(report_path)          # the last run's report (drift, informational)
    baseline = _read_json(out_root / tag / _baseline_file(domain))   # accepted scores (the gate)

    report = {
        "tag": tag,
        "domain": domain,
        "kb_root": str(kb),
        "truth_root": str(truth_root),
        "tolerance": tolerance,
        "require_validated": require_validated,
        "elapsed_s": _elapsed_s(out_root, tag),
        "tokens": _tokens(out_root, tag),
        "generated_at": datetime.now(timezone.utc).isoformat(),
        **summary,
    }
    part = _partial_overlay(out_root, tag, [d.get("drug") for d in (summary.get("drugs") or [])])
    report["partial"] = part or False
    if part:
        print(f"[bench-eval] {tag}: PARTIAL — {part['reason']}"
              + (f" ({', '.join(part['drugs'])})" if part.get("drugs") else "")
              + "; these scores describe an unfinished run")
    acc = (summary.get("total") or {}).get("accuracy")
    for label, src in (("previous", previous), ("baseline", baseline)):
        a = (src.get("total") or {}).get("accuracy") if isinstance(src.get("total"), dict) else None
        report[label] = {"accuracy": a, "generated_at": src.get("generated_at")} if a is not None else None
        if a is not None and acc is not None:
            print(f"[bench-eval] {tag}: accuracy {acc:.3f}  {label}={a:.3f}  Δ={acc - a:+.3f}  "
                  f"(recorded {src.get('generated_at', '?')})")

    if save:
        report_path.parent.mkdir(parents=True, exist_ok=True)
        report_path.write_text(json.dumps(report, indent=2), encoding="utf-8")
        print(f"[bench-eval] scores → {report_path}")
    return report


def print_comparison(reports: list[dict]) -> None:
    """Cross-tag table: the point of benchmarking several models is accuracy AGAINST cost."""
    if len(reports) < 2:
        return
    hdr = (f"{'tag':34}{'drugs':>6}{'TP':>5}{'FP':>5}{'FN':>5}{'TN':>5}"
           f"{'prec':>8}{'recall':>8}{'acc':>8}{'F1':>8}{'time_s':>10}{'tok_in':>9}{'tok_out':>9}")
    print("\n=== benchmark comparison (accuracy vs the same curated truth) ===")
    print(hdr); print("-" * len(hdr))

    def _k(n) -> str:                      # 1234567 → '1.2M', 45678 → '46k'
        if n is None:
            return "—"
        return f"{n / 1e6:.1f}M" if n >= 1e6 else (f"{n / 1e3:.0f}k" if n >= 1e3 else str(n))

    for r in sorted(reports, key=lambda x: ((x.get("total") or {}).get("accuracy") or -1),
                    reverse=True):
        t = r.get("total") or {}
        el = r.get("elapsed_s")
        tk = r.get("tokens") or {}
        print(f"{r['tag'][:33]:34}{t.get('drugs', 0):>6}{t.get('TP', 0):>5}{t.get('FP', 0):>5}"
              f"{t.get('FN', 0):>5}{t.get('TN', 0):>5}{_fmt(t.get('precision')):>8}"
              f"{_fmt(t.get('recall')):>8}{_fmt(t.get('accuracy')):>8}{_fmt(t.get('f1')):>8}"
              f"{(f'{el:.0f}' if isinstance(el, float) else '—'):>10}"
              f"{_k(tk.get('in')):>9}{_k(tk.get('out')):>9}")
    print("-" * len(hdr))
    internal = [(r["tag"], (r.get("internal") or {}).get("papers")) for r in reports if r.get("internal")]
    if internal:
        print("internal (truth papers without full text, not in the counts above): "
              + ", ".join(f"{t[:30]} {n}" for t, n in internal))


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--out", default=DEFAULT_OUT,
                    help=f"benchmark output root (default: {DEFAULT_OUT}/)")
    ap.add_argument("--tag", action="append", default=None,
                    help="benchmark tag to score (repeatable; default: every tag with an overlay)")
    ap.add_argument("--backend", help="derive the tag from a backend+model instead of --tag")
    ap.add_argument("--model", help="model for --backend (default: the backend's default tag)")
    ap.add_argument("--scholar-version", choices=["v2", "v3"], default="v2",
                    help="variant when deriving a tag from --backend/--model (default v2)")
    ap.add_argument("--effort", choices=["minimal", "low", "medium", "high"],
                    help="OpenAI reasoning effort — part of the tag, so pass the same value the "
                         "benchmark ran with")
    ap.add_argument("--drug", action="append", default=None,
                    help="score only this drug (repeatable; default: every drug in the overlay)")
    ap.add_argument("--domain", choices=["pk", "pd", "pgx"], default="pk",
                    help="extraction domain to score (default: pk). Each domain keeps its own "
                         "regression[_{domain}].json report and baseline.")
    ap.add_argument("--truth-root", default=str(DEFAULT_TRUTH_ROOT),
                    help="KB root holding the curated truth file (default: data/truth)")
    ap.add_argument("--tolerance", type=float, default=1e-3,
                    help="relative epsilon for a value match (default 1e-3)")
    ap.add_argument("--eps", type=float, default=0.001,
                    help="allowed accuracy drop vs this tag's accepted baseline")
    ap.add_argument("--update-baseline", action="store_true",
                    help="accept these scores as the tag's baseline "
                         "(writes benchmark/{tag}/regression_baseline.json)")
    ap.add_argument("--no-require-validated", action="store_true",
                    help="score records validate never checked as if they had passed (the old "
                         "behaviour; flatters a tag whose validate stage did not finish)")
    ap.add_argument("--by-paper", action="store_true", help="list every FP/FN parameter")
    ap.add_argument("--no-save", action="store_true",
                    help="report only; do not write benchmark/{tag}/regression.json")
    args = ap.parse_args()

    out_root = Path(args.out)
    truth_root = Path(args.truth_root)
    if not truth_root.is_dir():
        print(f"[bench-eval] truth root not found: {truth_root} — "
              f"run pharmacolib/evaluation/build_test_kb.py first")
        return 2

    if args.effort:                        # bench_tag reads it from the env, as the benchmark does
        os.environ["OPENAI_REASONING_EFFORT"] = args.effort
    if args.backend:
        tags = [bench_tag(args.backend, args.model, args.scholar_version)]
    elif args.tag:
        tags = list(args.tag)
    else:
        tags = discover_tags(out_root)
    if not tags:
        print(f"[bench-eval] no benchmark overlay under {out_root}/ — "
              f"run a --benchmark sweep first")
        return 2

    reports = [r for r in (eval_tag(t, out_root=out_root, truth_root=truth_root, drugs=args.drug,
                                    tolerance=args.tolerance, by_paper=args.by_paper,
                                    save=not args.no_save, domain=args.domain,
                                    require_validated=not args.no_require_validated)
                           for t in tags) if r]
    if not reports:
        print("[bench-eval] nothing scored (no overlay had a drug with curated truth)")
        return 2

    print_comparison(reports)

    if args.update_baseline:
        for r in reports:
            bp = out_root / r["tag"] / _baseline_file(args.domain)
            if r.get("partial"):
                print(f"[bench-eval] {r['tag']}: REFUSING to baseline an unfinished run "
                      f"({(r['partial'] or {}).get('reason', '')})")
                continue
            bp.write_text(json.dumps(r, indent=2), encoding="utf-8")
            print(f"[bench-eval] baseline updated → {bp}")
        return 0

    # The gate is the ACCEPTED baseline, not the last run: overwriting regression.json every run
    # means comparing against it would let a regression quietly become the new normal.
    regressed, ungated, partial = [], [], []
    for r in reports:
        base = (r.get("baseline") or {}).get("accuracy")
        acc = (r.get("total") or {}).get("accuracy")
        if r.get("partial"):
            # A partial overlay is missing records it has not extracted YET, which shows up as
            # false negatives — it would fail the gate for a reason that is not a regression.
            partial.append(r["tag"])
            continue
        if base is None:
            ungated.append(r["tag"])
            continue
        # Gate on the drugs the baseline actually covers, not on a total whose drug set may
        # have moved underneath it.
        shared = _gate_on_shared(r, _read_json(out_root / r["tag"] / _baseline_file(args.domain)))
        if shared:
            acc, base = shared["accuracy"], shared["baseline_accuracy"]
            note = ""
            if shared["added"]:
                note += f"  (+{len(shared['added'])} drug(s) since baseline: "
                note += ", ".join(shared["added"]) + " — not gated)"
            if shared["dropped"]:
                note += f"  (-{len(shared['dropped'])} baseline drug(s) missing: "
                note += ", ".join(shared["dropped"]) + ")"
            if note:
                print(f"[bench-eval] {r['tag']}: gating on {len(shared['shared'])} shared "
                      f"drug(s){note}")
        if acc is not None and base is not None and acc < base - args.eps:
            regressed.append(f"{r['tag']} ({acc:.3f} < {base:.3f})")
    for tag in partial:
        print(f"[bench-eval] {tag}: NOT GATED — scored from an unfinished run")
    for tag in ungated:
        print(f"[bench-eval] {tag}: no accepted baseline — run --update-baseline to set one")
    if regressed:
        print(f"[bench-eval] FAIL — accuracy regressed vs the accepted baseline for: "
              f"{', '.join(regressed)}")
        return 1
    print("[bench-eval] PASS")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
