#!/usr/bin/env python3
"""
pk/compare_truth.py — manual per-paper ground truth for popPK parameters, and a cross-check-style
comparison of an extraction against it.

Two operations, both per drug:

1. SCAFFOLD  (`--scaffold`) — write a simplified, hand-editable truth file
   `papers/_truth_pk.yaml` from the machine `_interpretv2.yaml`. One block per population-PK
   paper (stem), listing each parameter's Q-code / name / value / unit. `--seed` (default)
   pre-fills the extracted values so you correct them in place; `--blank` nulls the values so
   you type from scratch. An existing `_truth_pk.yaml` is NEVER overwritten unless `--force`
   (your curation is preserved). The pipeline never writes this file.

     Chen_2025:
       compound: metformin
       params:
         - parameter_id: Q27      # Q-code is the match key
           name: CL/F
           value: 141.0
           unit: L/h

2. COMPARE  (`--compare`) — ONLY when `_truth_pk.yaml` exists for the drug. Match each truth
   parameter to the extraction by `parameter_id` (fallback: normalised name), compare the
   VALUE on the unit-normalised SI magnitude (fold-error within tolerance) and the UNIT on its
   dimension, and write a cross-check-shaped verdict to `papers/_crosstruth.yaml`:
       reliability: confirmed | unconfirmed   (all truth params matched, or not)
       authoritative: truth                   (truth is the reference; extraction is never mutated)
       agreement_rate, disagreements: [...]
   Per-parameter agreement: match | value_mismatch | unit_mismatch | missing_in_extraction |
   extra_in_extraction | value_missing. Absent truth file → no-op (returns {}), exactly like the
   two-model cross-check is a no-op when disabled.

Usage:
  python -m pharmacolib.evaluation.truth --drug metformin --scaffold [--blank] [--force]
  python -m pharmacolib.evaluation.truth --drug metformin --compare [--tolerance 0.25]
  python -m pharmacolib.evaluation.truth --source ddd --compare
"""
from __future__ import annotations

import argparse
import os
import re
from datetime import datetime, timezone
from pathlib import Path

import yaml

from pharmacolib import paths
from pharmacolib.pk import scholarv2 as v2
from pharmacolib.pk.agent import slugify

# One curated truth file per extraction domain. TRUTH_FILE stays the popPK name so every
# existing caller (eval_truth, add_curate, the regression harness) is unaffected.
TRUTH_FILES = {"pk": "_truth_pk.yaml", "pd": "_truth_pd.yaml", "pgx": "_truth_pgx.yaml"}
TRUTH_FILE = TRUTH_FILES["pk"]
CROSSTRUTH_FILE = "_crosstruth.yaml"
# Ground truth is a CURATED INPUT that travels WITH its knowledge base: it lives in the drug's
# papers/ dir, resolved through the active KB root. In the regression harness the pipeline runs with
# PHARMACOLIB_KB_ROOT=data/truth, so the (tracked) truth there is picked up automatically;
# a production KB run simply has no truth file → eval is a no-op. Legacy fallback: the old
# data/inputs/ground_truth/ location (read-only) for any not-yet-migrated file.
LEGACY_TRUTH_ROOT = paths.INPUTS / "ground_truth"

# PHARMACOLIB_TRUTH_ROOT decouples WHERE THE TRUTH LIVES from WHICH EXTRACTION IS SCORED. The two
# roots coincide in the regression harness, but not when scoring a benchmark overlay: the
# extraction to score is benchmark/{tag}/kb (PHARMACOLIB_KB_ROOT) while the curated truth only
# exists in data/truth. Point this at the latter and eval reads each root for what it owns.
TRUTH_ROOT_ENV = "PHARMACOLIB_TRUTH_ROOT"


CANONICAL_TRUTH_ROOT = paths.TRUTH_ROOT


def truth_root() -> Path | None:
    """The KB root to read _truth_pk.yaml from, when it differs from the active KB root."""
    env = (os.environ.get(TRUTH_ROOT_ENV) or "").strip()
    return Path(env) if env else None


def _papers_dir(drug: str):
    return paths.find_drug_dir(slugify(drug)) / "papers"


def truth_path(drug: str, *, domain: str = "pk") -> Path:
    """Ground-truth file for a drug, resolved against the ACTIVE KB root:
    {KB_ROOT}/drugs[_non_atc]/drug_{slug}/papers/_truth_pk.yaml. $PHARMACOLIB_TRUTH_ROOT, when
    set, is searched FIRST (same layout) so an extraction in one root can be scored against truth
    curated in another. Falls back to the legacy data/inputs/ground_truth/ location (read) when
    only that older copy exists."""
    slug = slugify(drug)                                 # already carries the 'drug_' prefix
    fname = TRUTH_FILES[domain]
    root = truth_root()
    if root is None:
        # The curated truth lives in the regression KB (the ddd panel is defined by it). A copy
        # under the active KB is a snapshot that goes stale: clopidogrel's 2026-09-01 copy still
        # coded H4 as Q351/Q367 after the 2026-09-26 compound recoding, and every record page
        # compared against it.
        root = CANONICAL_TRUTH_ROOT if (CANONICAL_TRUTH_ROOT / "drugs").is_dir() else None
    if root is not None:
        # Resolved directly, not via find_drug_dir, which only ever looks under the ACTIVE KB root.
        for sub in ("drugs", "drugs_non_atc"):
            cand = root / sub / slug / "papers" / fname
            if cand.is_file():
                return cand
    primary = _papers_dir(drug) / fname
    if primary.is_file():
        return primary
    legacy = LEGACY_TRUTH_ROOT / paths.find_drug_dir(slug).name / fname
    return legacy if legacy.is_file() else primary       # default to the KB-root papers/ location


def _load_file(p: Path) -> dict:
    if not p or not p.is_file():
        return {}
    try:
        return yaml.safe_load(p.read_text(encoding="utf-8")) or {}
    except Exception:
        return {}


def truth_paper_stems(drug: str) -> set[str]:
    """Paper stems curated in ANY domain's truth for *drug* — the only papers a benchmark is
    scored on. Record keys are 'Stem' or 'Stem::model'; guideline-derived PGx entries are not
    papers."""
    stems: set[str] = set()
    for dom in TRUTH_FILES:
        for k in _load_file(truth_path(drug, domain=dom)):
            s = str(k).partition("::")[0]
            if s and s != "guideline":
                stems.add(s)
    return stems


def fulltext_available(pdir, stem: str) -> bool:
    """Does the paper folder hold the paper's full text: its PDF (a symlink that no longer
    resolves does not count), a text or XML full text, or the parsed TEI of `extracted/`."""
    pdir = Path(pdir)
    names = (f"{stem}.pdf", f"{stem}.txt", f"{stem}.xml", f"{stem}_jats.xml")
    # the parsed TEI sits in the drug folder's extracted/, beside papers/ (the lookup used to
    # try papers/extracted/, which no drug has, so a frozen test KB without PDFs scored nothing)
    tei = f"{stem}_extracted.tei.xml"
    return (any((pdir / n).is_file() for n in names)        # is_file follows a symlink
            or (pdir.parent / "extracted" / tei).is_file()
            or (pdir / "extracted" / tei).is_file())


def internal_stems(pdir, truth: dict) -> set[str]:
    """Paper stems of *truth* (record keys 'Stem' or 'Stem::model') whose full text is missing in
    *pdir*: a closed-source paper that was not shipped or never downloaded. The scorers keep these
    out of TP/FP/FN/TN and report them as `internal`, since a reader cannot reproduce the result
    without the paper. PK_EVAL_INTERNAL=0 scores them with the rest."""
    if os.environ.get("PK_EVAL_INTERNAL", "1").strip().lower() in ("0", "false", "no"):
        return set()
    stems = {str(k).partition("::")[0] for k in truth}
    return {s for s in stems if s and s != "guideline" and not fulltext_available(pdir, s)}


def internal_summary(results: list[dict]) -> dict | None:
    """Pooled view of the `internal` blocks of per-drug results, or None when no drug has one.
    Kept apart from the totals; the counts are what the closed-source papers would add."""
    rows = [(r["drug"], r["internal"]) for r in results if r.get("internal")]
    if not rows:
        return None
    out = {"reason": "full text of the paper is missing (closed source, not shipped); "
                     "left out of TP/FP/FN/TN and every rate",
           "drugs": {d: i["stems"] for d, i in rows},
           "papers": sum(len(i["stems"]) for _, i in rows)}
    for k in ("TP", "FP", "FN", "TN"):
        out[k] = sum(int(i.get(k) or 0) for _, i in rows)
    return out


def _load(pdir, name) -> dict:
    return _load_file(pdir / name)


def _dump(pdir, name, data) -> None:
    (pdir / name).write_text(
        yaml.safe_dump(data, sort_keys=False, allow_unicode=True, default_flow_style=False),
        encoding="utf-8")


def _real_params(rec: dict) -> list[dict]:
    """Structural parameters carrying a Q-code AND a numeric-ish value (skip covariate/NIL rows)."""
    out = []
    for p in (rec.get("parameters") or []):
        if p.get("parameter_id") and p.get("value") not in (None, "", "NIL", "nil"):
            out.append(p)
    return out


def _norm_name(s: str) -> str:
    return re.sub(r"[^a-z0-9]", "", str(s or "").lower())


# ── SCAFFOLD ──────────────────────────────────────────────────────────────────

def scaffold_truth(drug: str, *, seed: bool = True, force: bool = False,
                   domain: str = "pk") -> dict:
    """Write the tracked ground truth from the domain's interpret cache.
    Returns {'written':bool,'stems':int}."""
    if domain == "pd":
        return _scaffold_pd(drug, seed=seed, force=force)
    if domain == "pgx":
        return _scaffold_pgx(drug, seed=seed, force=force)
    if domain != "pk":
        raise ValueError(f"no scaffold for domain {domain!r} yet")
    pdir = _papers_dir(drug)
    tpath = _papers_dir(drug) / TRUTH_FILE   # KB-root papers/ (travels with the active KB)
    if tpath.is_file() and not force:
        print(f"[truth] {drug}: {tpath} exists — kept (use --force to overwrite)")
        return {"written": False, "stems": 0}
    interp = _load(pdir, v2.INTERPRET_FILE)
    if not interp:
        print(f"[truth] {drug}: no {v2.INTERPRET_FILE} — nothing to scaffold")
        return {"written": False, "stems": 0}
    truth: dict = {}
    for stem in sorted(interp):
        rec = interp.get(stem) or {}
        params = _real_params(rec)
        if not params:
            continue
        compound = rec.get("measured_compound") or (params[0].get("compound") if params else None)
        rows = []
        for p in params:
            row = {"parameter_id": p.get("parameter_id")}
            # a metabolite's parameter keeps its tag — the scorer keys (Q-code, compound)
            pc = str(p.get("compound") or "").strip()
            if pc and pc.lower() != str(compound or "").strip().lower():
                row["compound"] = pc
            row.update({
                "name": p.get("name") or p.get("parameter_name"),
                "value": (p.get("value") if seed else None),
                "unit": (p.get("unit_verbatim") or p.get("unit_canonical") if seed else None),
            })
            rows.append(row)
        truth[stem] = {"compound": compound, "params": rows}
    if not truth:
        print(f"[truth] {drug}: no structural parameters found — nothing to scaffold")
        return {"written": False, "stems": 0}
    header = ("# _truth_pk.yaml — HAND-CURATED popPK ground truth. The pipeline NEVER writes this.\n"
              f"# {'seeded from ' + v2.INTERPRET_FILE + ' (correct the values)' if seed else 'blank template'}. "
              "Match key is parameter_id (Q-code), plus `compound` for a metabolite's row.\n")
    tpath.parent.mkdir(parents=True, exist_ok=True)
    tpath.write_text(header + yaml.safe_dump(truth, sort_keys=False, allow_unicode=True,
                                             default_flow_style=False), encoding="utf-8")
    print(f"[truth] {drug}: wrote {TRUTH_FILE} — {len(truth)} paper(s), "
          f"{sum(len(v['params']) for v in truth.values())} parameter(s) "
          f"({'seeded' if seed else 'blank'})")
    return {"written": True, "stems": len(truth)}


def _scaffold_pd(drug: str, *, seed: bool = True, force: bool = False) -> dict:
    """Seed _truth_pd.yaml from _interpretpd.yaml — one block per {stem}::{response_abbrev}.

    A PD record is mostly CLASSIFICATION (biomarker, model family, effect form, driver), so the
    scaffold pins those alongside the parameters. Everything written here is the MACHINE's answer
    and has to be checked against the paper: delete a field the paper does not state (absent
    fields are not scored), fix the ones it does, and set `expected: none` on a paper that models
    no PD response at all.
    """
    from pharmacolib.pk import scholarpd as spd

    pdir = _papers_dir(drug)
    tpath = pdir / TRUTH_FILES["pd"]
    if tpath.is_file() and not force:
        print(f"[truth-pd] {drug}: {tpath} exists — kept (use --force to overwrite)")
        return {"written": False, "stems": 0}
    interp = _load(pdir, spd.INTERPRET_FILE)
    if not interp:
        print(f"[truth-pd] {drug}: no {spd.INTERPRET_FILE} — nothing to scaffold")
        return {"written": False, "stems": 0}
    truth: dict = {}
    for key in sorted(interp):
        rec = interp.get(key) or {}
        resp = rec.get("response") or {}
        rows = []
        for p in _real_params(rec):
            rows.append({
                "parameter_id": p.get("parameter_id"),
                "name": p.get("label_verbatim") or p.get("parameter_name"),
                "value": (p.get("value") if seed else None),
                "unit": (p.get("unit_verbatim") if seed else None),
            })
        block = {
            "expected": "params",
            "response": {"abbrev": resp.get("abbrev"), "name": resp.get("name"),
                         "biomarker_id": (resp.get("biomarker_id") if seed else None)},
            "params": rows,
        }
        if seed:
            block.update({
                "model_family": rec.get("model_family"),
                "template_id": rec.get("template_id"),
                "effect_form": rec.get("effect_form"),
                "effect_direction": rec.get("effect_direction"),
                "driver_kind": (rec.get("driver") or {}).get("kind"),
                "pd_tier": rec.get("pd_tier"),
            })
        truth[key] = block
    header = ("# _truth_pd.yaml — HAND-CURATED PD ground truth. The pipeline NEVER writes this.\n"
              f"# {'seeded from ' + spd.INTERPRET_FILE + ' — CHECK EVERY FIELD against the paper' if seed else 'blank template'}.\n"
              "# Key: {stem}::{response_abbrev}. Params match on parameter_id (Q-code); the\n"
              "# record-level fields are scored only when present, so delete what the paper\n"
              "# does not state. `expected: none` marks a paper with no PD model.\n")
    tpath.parent.mkdir(parents=True, exist_ok=True)
    tpath.write_text(header + yaml.safe_dump(truth, sort_keys=False, allow_unicode=True,
                                             default_flow_style=False), encoding="utf-8")
    print(f"[truth-pd] {drug}: wrote {TRUTH_FILES['pd']} — {len(truth)} record(s), "
          f"{sum(len(v['params']) for v in truth.values())} parameter(s) "
          f"({'seeded' if seed else 'blank'})")
    return {"written": True, "stems": len(truth)}


def _scaffold_pgx(drug: str, *, seed: bool = True, force: bool = False) -> dict:
    """Seed _truth_pgx.yaml from _interpretpgx.yaml — one block per {stem}::{gene}.

    The pipeline keys records {stem}::{gene}::{target_parameter_id}; the truth drops the target
    from the key and scores it as a field (see evaluation.score_pgx). Guideline-derived records
    (stem 'guideline' / status 'guideline_estimate') are skipped: they are ClinPGx reference
    lookups, not an extraction, and the scorer excludes them by default.

    Everything written here is the MACHINE's answer — check it against the paper, delete fields
    it does not state, and set `expected: none` for a gene the paper does not actually report.
    """
    from pharmacolib.pk import scholarpgx as spgx

    pdir = _papers_dir(drug)
    tpath = pdir / TRUTH_FILES["pgx"]
    if tpath.is_file() and not force:
        print(f"[truth-pgx] {drug}: {tpath} exists — kept (use --force to overwrite)")
        return {"written": False, "stems": 0}
    interp = _load(pdir, spgx.INTERPRET_FILE)
    if not interp:
        print(f"[truth-pgx] {drug}: no {spgx.INTERPRET_FILE} — nothing to scaffold")
        return {"written": False, "stems": 0}
    truth: dict = {}
    for key in sorted(interp):
        rec = interp.get(key) or {}
        parts = key.split("::")
        if parts[0] == "guideline" or rec.get("status") == "guideline_estimate":
            continue
        tkey = "::".join(parts[:2])
        block = {"expected": "theta" if rec.get("theta") else "evidence_only"}
        if seed:
            block.update({
                "mechanism": rec.get("mechanism"),
                "applies_to": rec.get("applies_to"),
                "target_parameter_id": rec.get("target_parameter_id"),
                "reference_category": rec.get("reference_category"),
                "phenotype_system": rec.get("phenotype_system"),
                "status": rec.get("status"),
                "safety_flag": bool(rec.get("safety_flags")),
                "theta": {str(k): v for k, v in (rec.get("theta") or {}).items()},
            })
        else:
            block["theta"] = {}
        truth[tkey] = block
    if not truth:
        print(f"[truth-pgx] {drug}: only guideline-derived records — nothing to scaffold")
        return {"written": False, "stems": 0}
    header = ("# _truth_pgx.yaml — HAND-CURATED PGx ground truth. The pipeline NEVER writes this.\n"
              f"# {'seeded from ' + spgx.INTERPRET_FILE + ' — CHECK EVERY FIELD against the paper' if seed else 'blank template'}.\n"
              "# Key: {stem}::{gene} (the target Q-code is a scored FIELD, not part of the key).\n"
              "# Record-level fields are scored only when present. `expected: none` marks a gene\n"
              "# the paper does not report.\n")
    tpath.parent.mkdir(parents=True, exist_ok=True)
    tpath.write_text(header + yaml.safe_dump(truth, sort_keys=False, allow_unicode=True,
                                             default_flow_style=False), encoding="utf-8")
    print(f"[truth-pgx] {drug}: wrote {TRUTH_FILES['pgx']} — {len(truth)} record(s), "
          f"{sum(len(v.get('theta') or {}) for v in truth.values())} θ value(s) "
          f"({'seeded' if seed else 'blank'})")
    return {"written": True, "stems": len(truth)}


# ── COMPARE ───────────────────────────────────────────────────────────────────

def _to_si(value, unit, name) -> float | None:
    """SI magnitude for a (value, unit) using the same converter the pipeline uses for value_si."""
    try:
        pclass = v2._class_from_dim("", name or "")
        _, vsi, _ = v2.canonicalize_unit(value, unit or "", pclass)
        return vsi
    except Exception:
        return None


def _agree(e_param: dict | None, t_param: dict | None, tol: float) -> dict:
    """Per-parameter agreement verdict comparing extraction vs truth."""
    if t_param is None:
        return {"agreement": "extra_in_extraction",
                "extracted": e_param.get("value") if e_param else None, "truth": None}
    if e_param is None:
        return {"agreement": "missing_in_extraction",
                "extracted": None, "truth": t_param.get("value")}
    name = t_param.get("name") or e_param.get("name")
    e_si = e_param.get("value_si")
    if e_si is None:
        e_si = _to_si(e_param.get("value"), e_param.get("unit_verbatim") or e_param.get("unit_canonical"), name)
    t_si = _to_si(t_param.get("value"), t_param.get("unit"), name)
    base = {"extracted": e_param.get("value"), "extracted_unit": e_param.get("unit_verbatim"),
            "truth": t_param.get("value"), "truth_unit": t_param.get("unit")}
    # Preferred: compare on the unit-normalised SI magnitude (units already folded in, so
    # L/h vs mL/min compare correctly). Fall back to raw value only when SI is unavailable AND
    # the units are literally the same.
    if e_si is not None and t_si not in (None, 0):
        fold = max(e_si / t_si, t_si / e_si)
        agree = "match" if fold <= 1 + tol else "value_mismatch"
        return {**base, "agreement": agree, "fold_error": round(fold, 3)}
    try:
        ev, tv = float(e_param.get("value")), float(t_param.get("value"))
        # A missing unit on either side is not a conflict — the value + Q-code carry the identity.
        # Only flag unit_mismatch when BOTH reported units are present and differ.
        t_unit = str(t_param.get("unit") or "").strip()
        e_unit = str(e_param.get("unit_verbatim") or "").strip()
        same_unit = (not t_unit or not e_unit) or _norm_name(e_unit) == _norm_name(t_unit)
        fold = max(ev / tv, tv / ev) if ev and tv else float("inf")
        agree = "match" if (same_unit and fold <= 1 + tol) else (
            "unit_mismatch" if not same_unit else "value_mismatch")
        return {**base, "agreement": agree, "fold_error": round(fold, 3) if fold != float("inf") else None}
    except (TypeError, ValueError, ZeroDivisionError):
        return {**base, "agreement": "value_missing"}


def compare_to_truth(drug: str, *, tolerance: float = 0.25) -> dict:
    """Compare _interpretv2 against _truth_pk.yaml (if present) → _crosstruth.yaml. No-op if the
    truth file is absent. Never mutates the extraction. Returns the verdict dict (per stem)."""
    pdir = _papers_dir(drug)
    truth = _load_file(truth_path(drug))
    if not truth:
        return {}
    interp = _load(pdir, v2.INTERPRET_FILE)
    result: dict = {}
    for stem in sorted(truth):
        t_block = truth.get(stem) or {}
        # keyed (Q-code, compound) — the scorer's key (eval_truth._pkey): a parent–metabolite
        # record carries Q22 for the parent AND for each metabolite, and a Q-code-only key let
        # the last one (clopidogrel carboxylic acid's 7.248 L/h) stand in for the parent's CL
        from pharmacolib.evaluation.score_pk import _pkey, fm_scheme_view
        e_rec = fm_scheme_view(interp.get(stem) or {})
        e_home = str(e_rec.get("measured_compound") or "").strip().lower()
        e_params = {_pkey(ep, e_home): ep for ep in _real_params(e_rec)}
        # Negative ground truth: the paper should yield NO popPK params for this drug (e.g. the
        # drug is only a coadministration covariate). Correct extraction is empty; any accepted
        # param is a false positive.
        if str(t_block.get("expected", "params")).lower() == "none":
            fp = [{"parameter_id": pid, "agreement": "false_positive",
                   "extracted": ep.get("value"), "truth": None} for pid, ep in e_params.items()]
            result[stem] = {"cross_check": {
                "reliability": "confirmed" if not fp else "unconfirmed",
                "authoritative": "truth", "expected": "none",
                "matched": 0 if fp else 1, "truth_param_count": 0,
                "false_positives": len(fp), "tolerance": tolerance,
                "agreement_rate": (0.0 if fp else 1.0),
                "disagreements": fp, "fields": fp,
                "note": t_block.get("reason") or "expected no popPK params for this drug",
            }}
            continue
        t_home = str(t_block.get("compound") or "").strip().lower()
        t_params = {_pkey(tp, t_home): tp for tp in (t_block.get("params") or [])
                    if tp.get("parameter_id")}
        fields = []
        for pid in sorted(set(t_params) | set(e_params)):
            # only score params the truth actually specifies; note extras separately
            if pid not in t_params and pid not in e_params:
                continue
            v = _agree(e_params.get(pid), t_params.get(pid), tolerance)
            v["parameter_id"] = pid[0] + (pid[1] if str(pid[1]).startswith("@") else
                                          (":" + pid[1] if pid[1] else ""))
            fields.append(v)
        scored = [f for f in fields if f["agreement"] != "extra_in_extraction"]
        matched = sum(1 for f in scored if f["agreement"] == "match")
        total = len(scored)
        disagreements = [f for f in fields if f["agreement"] != "match"]
        result[stem] = {
            "cross_check": {
                "reliability": "confirmed" if (total and matched == total) else "unconfirmed",
                "authoritative": "truth",
                "agreement_rate": round(matched / total, 3) if total else None,
                "matched": matched, "truth_param_count": total,
                "tolerance": tolerance,
                "disagreements": disagreements,
                "fields": fields,
            }
        }
    out = {"drug": drug, "compared_at": datetime.now(timezone.utc).isoformat(),
           "tolerance": tolerance, "results": result}
    _dump(pdir, CROSSTRUTH_FILE, out)
    n_conf = sum(1 for r in result.values() if r["cross_check"]["reliability"] == "confirmed")
    print(f"[truth] {drug}: compared {len(result)} paper(s) vs {TRUTH_FILE} — "
          f"{n_conf} confirmed / {len(result) - n_conf} unconfirmed → {CROSSTRUTH_FILE}")
    return result


# ── CLI ─────────────────────────────────────────────────────────────────────

def _drugs(args) -> list[str]:
    if args.drug:
        return [args.drug]
    return [d.name[len("drug_"):] for d in paths.resolve_source_dirs(args.source)]


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--drug")
    ap.add_argument("--source", default="dbs",
                    choices=["all", "dbs", "dph", "ddd", "dse", "pgx", "pgx_only", "atc", "combinations"])
    ap.add_argument("--domain", choices=["pk", "pd", "pgx"], default="pk",
                    help="extraction domain to scaffold: pk (_truth_pk.yaml from _interpretv2), "
                         "pd (_truth_pd.yaml from _interpretpd) or pgx (_truth_pgx.yaml from "
                         "_interpretpgx). --compare is pk-only; score PD/PGx with "
                         "evaluation.score_pd / evaluation.score_pgx")
    ap.add_argument("--scaffold", action="store_true", help="write the domain's truth file")
    ap.add_argument("--compare", action="store_true", help="score _interpretv2 vs _truth_pk.yaml")
    ap.add_argument("--blank", action="store_true", help="--scaffold with null values (else seeded)")
    ap.add_argument("--force", action="store_true", help="--scaffold overwrites an existing truth file")
    ap.add_argument("--tolerance", type=float, default=0.25, help="fold-error tolerance for a match")
    args = ap.parse_args()
    if not (args.scaffold or args.compare):
        ap.error("give --scaffold and/or --compare")
    for drug in _drugs(args):
        try:
            if args.scaffold:
                scaffold_truth(drug, seed=not args.blank, force=args.force, domain=args.domain)
            if args.compare:
                if args.domain != "pk":
                    ap.error("--compare is pk-only; score PD/PGx with "
                             "evaluation.score_pd / evaluation.score_pgx")
                if not compare_to_truth(drug, tolerance=args.tolerance):
                    print(f"[truth] {drug}: no {TRUTH_FILE} — compare skipped")
        except FileNotFoundError as e:
            print(f"[truth] {drug}: skipped ({e})")


if __name__ == "__main__":
    main()
