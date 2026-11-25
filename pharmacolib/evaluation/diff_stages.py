#!/usr/bin/env python3
"""
pk/diff_stages.py — compare the pipeline's per-stage output between two KB roots.

Answers "what changed, and at which stage" for any two roots that hold the same drugs:
the frozen regression fixtures vs a fresh run, two benchmark overlays (model A vs model B),
or a benchmark overlay vs the fixtures.

WHY NOT `diff` THE YAML: `_transcribev2.yaml` is verbatim LLM output, so wording, ordering
and rounding wobble between runs that mean the same thing. Measured on the regression KB, a
fresh run of the SAME model differed in 18 of 88 transcribe records for tolvaptan/Van_2013
while scoring identically (1.000 both ways), and in 46 of 60 records for
metformin/Nikolaidis_2026 where the score really did drop. Raw text diffs therefore report
mostly noise and bury the few records that matter.

So this compares STAGE INVARIANTS — the decisions each stage makes, not the prose it emits:

  screen      is_poppk, primary_analyte, population, n_subjects, final_table_hint
  locate      which table was chosen as the final model source (+ confidence), covariate kind
  transcribe  how many verbatim records came out (counts, not text)
  interpret   the KEY SET (a paper splitting into {stem}::base/::full is the signal that the
              companion-table handling fired), and per key the parameter count + Q-code set
  validate    provisional_status per key

The same invariants are compared for the PD and PGx pipelines (stages screen_pd … validate_pgx):
PD adds the model family, what drives the effect, the biomarker and the PD tier; PGx adds the
gene set, the θ target parameter, the phenotype-reference category and whether the θ attached.
Those stages are empty — and silent — for a root that has no PD/PGx caches.

Those are stable across equivalent runs and move only when behaviour actually changes, which
makes a real regression legible: 'semaglutide/Carlsson_2018 transcribe 92 → 15 records, and
interpret lost the ::base/::full split'.

Usage:
  python -m pharmacolib.evaluation.diff_stages --a data/truth --b benchmark/{tag}/kb
  python -m pharmacolib.evaluation.diff_stages --a benchmark/{tagA}/kb --b benchmark/{tagB}/kb \\
      --drug semaglutide --score --truth-root data/truth
"""
from __future__ import annotations

import argparse
import os
from pathlib import Path

import yaml

from pharmacolib import paths
from pharmacolib.pk import scholarpd as spd
from pharmacolib.pk import scholarpgx as spgx
from pharmacolib.pk import scholarv2 as v2

# Fields per stage whose CHANGE means the pipeline decided differently. Everything else in
# these caches (timestamps, prose reasons, verbatim labels) varies between equivalent runs.
SCREEN_FIELDS = ("is_poppk", "primary_analyte", "population", "n_subjects", "final_table_hint")
# PD/PGx screens decide different things: PD picks the model family and what drives the effect,
# PGx picks which genes the paper is about.
SCREEN_FIELDS_PD = ("is_poppd", "has_exposure_response", "model_family", "effect_direction",
                    "effect_form", "driver_compound", "sequential_fit")
SCREEN_FIELDS_PGX = ("guideline_ref",)

# Stage order for printing. PD/PGx stages are empty for a root without those caches, so they
# simply never appear in a PK-only diff.
STAGES = ("screen", "locate", "transcribe", "interpret", "validate",
          "screen_pd", "locate_pd", "transcribe_pd", "interpret_pd", "validate_pd",
          "screen_pgx", "locate_pgx", "transcribe_pgx", "interpret_pgx", "validate_pgx")


def _load(pdir: Path, name: str) -> dict:
    p = pdir / name
    if not p.is_file():
        return {}
    try:
        return yaml.safe_load(p.read_text(encoding="utf-8")) or {}
    except Exception:
        return {}


def _papers_dir(kb_root: Path, drug: str) -> Path | None:
    for sub in ("drugs", "drugs_non_atc"):
        d = kb_root / sub / f"drug_{drug}" / "papers"
        if d.is_dir():
            return d
    return None


def _norm_id(v):
    """Table ids differ only in case/spacing between runs ('table 2' vs 'Table 2') — that is
    the same decision, so compare them normalised."""
    if not isinstance(v, str):
        return v
    return " ".join(v.split()).casefold()


def _qcodes(model: dict) -> list[str]:
    return sorted({str(p.get("parameter_id")) for p in (model.get("parameters") or [])
                   if p.get("parameter_id")})


def stage_summary(kb_root: Path, drug: str) -> dict:
    """The invariant view of one drug's pipeline output under *kb_root*."""
    pdir = _papers_dir(kb_root, drug)
    if pdir is None:
        return {}
    screen, locate = _load(pdir, v2.SCREEN_FILE), _load(pdir, v2.LOCATE_FILE)
    transcribe = _load(pdir, v2.TRANSCRIBE_FILE)
    interpret, validate = _load(pdir, v2.INTERPRET_FILE), _load(pdir, v2.VALIDATE_FILE)

    out: dict = {st: {} for st in STAGES}
    for stem, blk in (screen or {}).items():
        b = blk if isinstance(blk, dict) else {}
        out["screen"][stem] = {k: b.get(k) for k in SCREEN_FIELDS}
    for stem, blk in (locate or {}).items():
        fm = ((blk or {}).get("final_model_source") or {}) if isinstance(blk, dict) else {}
        cov = ((blk or {}).get("covariate_equations") or {}) if isinstance(blk, dict) else {}
        out["locate"][stem] = {"kind": fm.get("kind"), "id": _norm_id(fm.get("id")),
                               "confidence": fm.get("confidence"), "covariates": cov.get("kind")}
    for stem, blk in (transcribe or {}).items():
        recs = (blk or {}).get("records") if isinstance(blk, dict) else None
        out["transcribe"][stem] = {"records": len(recs) if isinstance(recs, list) else 0}
    for key, blk in (interpret or {}).items():
        b = blk if isinstance(blk, dict) else {}
        out["interpret"][key] = {"params": len(b.get("parameters") or []),
                                 "qcodes": _qcodes(b),
                                 "parameterization": b.get("parameterization")}
    for key, blk in (validate or {}).items():
        sv = ((blk or {}).get("scholar_validation") or {}) if isinstance(blk, dict) else {}
        out["validate"][key] = {"status": sv.get("provisional_status")}

    # ── PD ────────────────────────────────────────────────────────────────────
    screen_pd, locate_pd = _load(pdir, spd.SCREEN_FILE), _load(pdir, spd.LOCATE_FILE)
    transcribe_pd = _load(pdir, spd.TRANSCRIBE_FILE)
    interpret_pd, validate_pd = _load(pdir, spd.INTERPRET_FILE), _load(pdir, spd.VALIDATE_FILE)
    for stem, blk in (screen_pd or {}).items():
        b = blk if isinstance(blk, dict) else {}
        row = {k: b.get(k) for k in SCREEN_FIELDS_PD}
        row["responses"] = sorted(str((r or {}).get("abbrev") or (r or {}).get("name") or "")
                                  for r in (b.get("responses") or []))
        out["screen_pd"][stem] = row
    for stem, blk in (locate_pd or {}).items():
        b = blk if isinstance(blk, dict) else {}
        blockd = (b.get("pd_block") or {})
        out["locate_pd"][stem] = {"table_id": _norm_id(blockd.get("table_id")),
                                  "confidence": blockd.get("confidence"),
                                  "driver_source": (b.get("driver_source") or {}).get("kind"),
                                  "equation_source": (b.get("pd_equation_source") or {}).get("kind")}
    for stem, blk in (transcribe_pd or {}).items():
        recs = (blk or {}).get("records") if isinstance(blk, dict) else None
        out["transcribe_pd"][stem] = {"records": len(recs) if isinstance(recs, list) else 0}
    for key, blk in (interpret_pd or {}).items():
        b = blk if isinstance(blk, dict) else {}
        out["interpret_pd"][key] = {"params": len(b.get("parameters") or []),
                                    "qcodes": _qcodes(b),
                                    "model_family": b.get("model_family"),
                                    "driver": (b.get("driver") or {}).get("kind"),
                                    "biomarker": (b.get("response") or {}).get("biomarker_id"),
                                    "pd_tier": b.get("pd_tier"),
                                    "status": b.get("status")}
    for key, blk in (validate_pd or {}).items():
        pv = ((blk or {}).get("pd_validation") or {}) if isinstance(blk, dict) else {}
        out["validate_pd"][key] = {"status": pv.get("provisional_status")}

    # ── PGx ───────────────────────────────────────────────────────────────────
    screen_pgx, locate_pgx = _load(pdir, spgx.SCREEN_FILE), _load(pdir, spgx.LOCATE_FILE)
    transcribe_pgx = _load(pdir, spgx.TRANSCRIBE_FILE)
    interpret_pgx = _load(pdir, spgx.INTERPRET_FILE)
    validate_pgx = _load(pdir, spgx.VALIDATE_FILE)
    for stem, blk in (screen_pgx or {}).items():
        b = blk if isinstance(blk, dict) else {}
        row = {k: b.get(k) for k in SCREEN_FIELDS_PGX}
        row["genes"] = sorted(str((g or {}).get("gene") or "") for g in (b.get("genes") or []))
        row["mechanisms"] = sorted({str((g or {}).get("mechanism") or "")
                                    for g in (b.get("genes") or [])})
        out["screen_pgx"][stem] = row
    for stem, blk in (locate_pgx or {}).items():
        b = blk if isinstance(blk, dict) else {}
        eff = (b.get("effect_table") or {})
        out["locate_pgx"][stem] = {"table_id": _norm_id(eff.get("table_id")),
                                   "confidence": eff.get("confidence"),
                                   "genotype_phenotype": (b.get("genotype_phenotype_source")
                                                          or {}).get("kind")}
    for stem, blk in (transcribe_pgx or {}).items():
        recs = (blk or {}).get("records") if isinstance(blk, dict) else None
        out["transcribe_pgx"][stem] = {"records": len(recs) if isinstance(recs, list) else 0,
                                       "reference": (blk or {}).get("reference_phenotype")}
    for key, blk in (interpret_pgx or {}).items():
        b = blk if isinstance(blk, dict) else {}
        out["interpret_pgx"][key] = {"target": b.get("target_parameter_id"),
                                     "mechanism": b.get("mechanism"),
                                     "applies_to": b.get("applies_to"),
                                     "theta": len(b.get("theta") or {}),
                                     "reference": b.get("reference_category"),
                                     "attached": b.get("attachment_resolved"),
                                     "status": b.get("status")}
    for key, blk in (validate_pgx or {}).items():
        gv = ((blk or {}).get("pgx_validation") or {}) if isinstance(blk, dict) else {}
        out["validate_pgx"][key] = {"status": gv.get("provisional_status")}
    return out


def _restrict_to_common(a: dict, b: dict) -> tuple[dict, dict]:
    """Drop keys only one side has. A fixture KB holds only the curated papers while a
    production overlay holds the drug's whole paper set, so 'extra paper' rows are expected
    noise when those two are compared — this focuses the diff on shared papers."""
    ra, rb = {}, {}
    for stage in a:
        # An interpret/validate key is {stem} or {stem}::{sub}; a paper counts as shared when
        # its STEM is on both sides, so a lost ::base/::full split still shows up as a change.
        stems_a = {k.split("::", 1)[0] for k in a[stage]}
        stems_b = {k.split("::", 1)[0] for k in b[stage]}
        common = stems_a & stems_b
        ra[stage] = {k: v for k, v in a[stage].items() if k.split("::", 1)[0] in common}
        rb[stage] = {k: v for k, v in b[stage].items() if k.split("::", 1)[0] in common}
    return ra, rb


def diff_summaries(a: dict, b: dict) -> dict:
    """Per stage: {'only_a': [...], 'only_b': [...], 'changed': [(key, field, va, vb), ...]}."""
    result = {}
    for stage in STAGES:
        sa, sb = a.get(stage, {}), b.get(stage, {})
        only_a = sorted(set(sa) - set(sb))
        only_b = sorted(set(sb) - set(sa))
        changed = []
        for key in sorted(set(sa) & set(sb)):
            for field in sorted(set(sa[key]) | set(sb[key])):
                va, vb = sa[key].get(field), sb[key].get(field)
                if va != vb:
                    changed.append((key, field, va, vb))
        result[stage] = {"only_a": only_a, "only_b": only_b, "changed": changed,
                         "common": len(set(sa) & set(sb))}
    return result


def _fmt(v) -> str:
    if isinstance(v, list):
        return f"[{len(v)}] {','.join(str(x) for x in v[:6])}{'…' if len(v) > 6 else ''}"
    return str(v)


def print_drug_diff(drug: str, d: dict, *, label_a: str, label_b: str, verbose: bool) -> bool:
    """Print one drug's diff. Returns True when anything differed."""
    any_change = any(v["only_a"] or v["only_b"] or v["changed"] for v in d.values())
    if not any_change and not verbose:
        print(f"── {drug}: identical at every stage")
        return False
    print(f"── {drug}")
    for stage in STAGES:
        v = d.get(stage) or {"only_a": [], "only_b": [], "changed": [], "common": 0}
        if not (v["only_a"] or v["only_b"] or v["changed"]):
            if verbose:
                print(f"   {stage:15} unchanged ({v['common']} key(s))")
            continue
        print(f"   {stage:15} {v['common']} common key(s)")
        for k in v["only_a"]:
            print(f"     - only in {label_a}: {k}")
        for k in v["only_b"]:
            print(f"     + only in {label_b}: {k}")
        for key, field, va, vb in v["changed"]:
            print(f"     ~ {key} [{field}]  {_fmt(va)}  →  {_fmt(vb)}")
    return True


def diff_roots(root_a: Path, root_b: Path, drugs: list[str], *,
               label_a: str = "A", label_b: str = "B", verbose: bool = False,
               common_papers: bool = False) -> int:
    """Print the stage diff for each drug. Returns the number of drugs that differ."""
    print(f"[diff] {label_a} = {root_a}")
    print(f"[diff] {label_b} = {root_b}\n")
    differing = 0
    for drug in drugs:
        a, b = stage_summary(root_a, drug), stage_summary(root_b, drug)
        if not a or not b:
            missing = label_a if not a else label_b
            print(f"── {drug}: not present in {missing} — skipped")
            continue
        if common_papers:
            a, b = _restrict_to_common(a, b)
        if print_drug_diff(drug, diff_summaries(a, b), label_a=label_a, label_b=label_b,
                           verbose=verbose):
            differing += 1
    print(f"\n[diff] {differing}/{len(drugs)} drug(s) differ")
    return differing


def score_root(kb_root: Path, drugs: list[str], truth_root: Path, *,
               tolerance: float = 1e-3) -> dict:
    """Score one root against the curated truth (evaluation.score_pk), leaving the env as found."""
    from pharmacolib.evaluation import truth as ct
    from pharmacolib.evaluation import score_pk as et
    prev_kb = os.environ.get("PHARMACOLIB_KB_ROOT")
    prev_truth = os.environ.get(ct.TRUTH_ROOT_ENV)
    os.environ["PHARMACOLIB_KB_ROOT"] = str(kb_root.resolve())
    os.environ[ct.TRUTH_ROOT_ENV] = str(truth_root.resolve())
    try:
        return et.eval_set(drugs, tolerance=tolerance, by_paper=False, csv_path=None) or {}
    finally:
        for k, val in (("PHARMACOLIB_KB_ROOT", prev_kb), (ct.TRUTH_ROOT_ENV, prev_truth)):
            if val is None:
                os.environ.pop(k, None)
            else:
                os.environ[k] = val


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--a", required=True, help="baseline KB root (e.g. data/truth)")
    ap.add_argument("--b", required=True, help="KB root to compare against it")
    ap.add_argument("--drug", action="append", default=None,
                    help="restrict to this drug (repeatable; default: every drug in --a)")
    ap.add_argument("--verbose", action="store_true", help="also list the unchanged stages")
    ap.add_argument("--common-papers", action="store_true",
                    help="only compare papers present in BOTH roots (use when one holds the "
                         "curated subset and the other the drug's whole paper set)")
    ap.add_argument("--score", action="store_true",
                    help="also score both roots against the curated truth")
    ap.add_argument("--truth-root", default="data/truth",
                    help="KB root holding _truth_pk.yaml (default: data/truth)")
    ap.add_argument("--tolerance", type=float, default=1e-3)
    args = ap.parse_args()

    root_a, root_b = Path(args.a), Path(args.b)
    for r in (root_a, root_b):
        if not r.is_dir():
            print(f"[diff] no such KB root: {r}")
            return 2
    if args.drug:
        drugs = list(args.drug)
    else:
        prev = os.environ.get("PHARMACOLIB_KB_ROOT")
        os.environ["PHARMACOLIB_KB_ROOT"] = str(root_a.resolve())
        try:
            drugs = [d.name[len("drug_"):] for d in paths.iter_drug_dirs()]
        finally:
            if prev is None:
                os.environ.pop("PHARMACOLIB_KB_ROOT", None)
            else:
                os.environ["PHARMACOLIB_KB_ROOT"] = prev

    diff_roots(root_a, root_b, drugs, label_a="A", label_b="B", verbose=args.verbose,
               common_papers=args.common_papers)

    if args.score:
        truth = Path(args.truth_root)
        for label, root in (("A", root_a), ("B", root_b)):
            print(f"\n=== score {label} = {root} ===")
            score_root(root, drugs, truth, tolerance=args.tolerance)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
