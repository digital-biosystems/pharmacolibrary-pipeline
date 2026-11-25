#!/usr/bin/env python3
"""
pk/interactions.py — capture a drug-drug interaction as an EFFECT on a parameter.

A fixed-dose combination has no population PK model of its own; what the literature reports is
one component's exposure measured WITH and WITHOUT the other — "AUC increased 1.8-fold when
co-administered with X", "geometric mean ratio 0.62 (0.55-0.71)". That is not a new model, it
is a fractional effect on an existing parameter of the VICTIM drug, exactly the shape
scholarpgx already uses for a genotype θ:

    victim CL/F  ×  (1 + theta)   with theta = -0.38 in the presence of the perpetrator

So interactions are stored and folded the same way a PGx effect is, which means the engineer's
covariate emission needs no new branch and the reviewer sees a familiar record.

WHAT IS HARVESTED. Only rows the pipeline ALREADY transcribed for the combination product's own
papers: a ratio-shaped record (fold / ratio / % change) whose label names a PK metric (AUC, Cmax,
CL, t½) and whose context names co-administration. Nothing is inferred from prose and nothing is
computed from two absolute values — a ratio the paper did not print is not an interaction it
reported.

WHAT IS NOT DONE HERE. Composing a combination's model out of its components' models. An
interaction effect says how one component's parameter MOVES; it does not supply the parameter.

  papers/_interactions.yaml   {stem}::{perpetrator}::{victim}::{parameter_id} → effect record
"""
from __future__ import annotations

from pharmacolib.llm_defaults import DEFAULT_BACKEND
import argparse
import re
from pathlib import Path

import yaml

from pharmacolib import paths
from pharmacolib.pk import scholarv2 as v2
from pharmacolib.pk.agent import papers_dir, slugify

OUTPUT_FILE = "_interactions.yaml"
# Combination papers are read into their OWN caches: they are not popPK evidence and must never
# be confused with it if the drug is later run through the full pipeline.
IX_SUFFIX = "__ix"

# A ratio-shaped readout: the paper printed a RELATIVE quantity, which is what an interaction is.
_RATIO_RE = re.compile(
    r"\b(?:ratio|fold|fold[- ]change|GMR|geometric mean ratio|relative|%\s*change|"
    r"percent change|increase[d]?|decrease[d]?)\b", re.I)
# The metrics an interaction is reported on, and the ontology code each maps to.
# Codes taken from the ontology, not guessed: Q13 does not exist — Cmax is Q32. The metric a
# ratio is reported ON decides which parameter the effect attaches to.
_METRIC_IDS = {
    "auc": "Q17", "auc0-inf": "Q17", "auc0-t": "Q17", "auclast": "Q17",
    "cmax": "Q32", "cl/f": "Q27", "cl": "Q22", "t1/2": "Q57", "half-life": "Q57",
}
_CONTEXT_RE = re.compile(
    r"co-?administ|concomitant|combination|with\s+\w+|presence of|plus\b|\+\s*\w", re.I)


def _load(pdir: Path, name: str) -> dict:
    p = pdir / name
    if not p.is_file():
        return {}
    try:
        return yaml.safe_load(p.read_text(encoding="utf-8")) or {}
    except Exception:
        return {}


def _metric_id(label: str) -> str | None:
    low = re.sub(r"\s+", "", str(label or "").lower())
    for key, pid in _METRIC_IDS.items():
        if re.sub(r"\s+", "", key) in low:
            return pid
    return None


def _as_fraction(value, label: str) -> float | None:
    """The paper's number as a FRACTIONAL effect: 1.8-fold → +0.8, 62% → -0.38, +38% → +0.38.
    A bare ratio below 0.2 or above 20 is refused — that is not a plausible interaction, it is
    a mis-parsed cell."""
    try:
        v = float(str(value).strip().rstrip("%"))
    except (TypeError, ValueError):
        return None
    low = str(label or "").lower()
    is_ratio = "fold" in low or "ratio" in low or "gmr" in low
    if is_ratio and ("%" in low or "percent" in low) and 20 < v < 2000:
        return v / 100.0 - 1.0                   # 'GMR, %' = 78.8 → ×0.788 → -0.212
    if "%" in str(value) or "percent" in low or "% change" in low:
        return v / 100.0 if abs(v) < 100 else (v - 100.0) / 100.0
    if is_ratio:
        if not (0.2 <= v <= 20):
            return None
        return v - 1.0
    return None


def _victim_and_perpetrator(components: list[str], compound: str, label: str
                            ) -> tuple[str | None, str | None]:
    """Which component the ratio is reported ON (victim) and which one is co-administered
    (perpetrator). Needs two components to tell apart; a three-way combination takes the
    first component not named as the victim."""
    comps = [c for c in components if c]
    if len(comps) < 2:
        return None, None
    low = {c: c.lower() for c in comps}
    victim = None
    comp = (compound or "").strip().lower()
    if comp:
        for c in comps:                        # the transcribed compound names a component
            if low[c] in comp or comp in low[c]:
                victim = c
                break
    if victim is None:
        named = [c for c in comps if low[c] in label.lower()]
        if len(named) == 1:                    # the label names exactly one component
            victim = named[0]
    if victim is None:
        return None, None
    others = [c for c in comps if c != victim]
    return victim, (others[0] if others else None)


def harvest(drug: str, *, cache_suffix: str = "") -> dict:
    """Scan the drug's transcribed records for ratio-shaped interaction readouts."""
    pdir = papers_dir(drug)
    transcribed = _load(pdir, v2._sfx(v2.TRANSCRIBE_FILE, cache_suffix)) \
        or _load(pdir, v2.TRANSCRIBE_FILE)
    screen = _load(pdir, v2.SCREEN_FILE)
    combo = _load(pdir.parent / "sources", "combination_metadata.yaml")
    components = [c.get("name") for c in (combo.get("components") or []) if c.get("name")]

    out: dict = {}
    for stem, tr in transcribed.items():
        primary = (screen.get(stem) or {}).get("primary_analyte") or ""
        for r in (tr or {}).get("records") or []:
            label = str(r.get("label_verbatim") or "")
            if not (_RATIO_RE.search(label) or _RATIO_RE.search(str(r.get("unit_verbatim") or ""))):
                continue
            pid = _metric_id(label)
            if not pid:
                continue
            theta = _as_fraction(r.get("value"), label)
            if theta is None:
                continue
            if not _CONTEXT_RE.search(label):
                continue
            # victim = the component the row is about; perpetrator = the other one. The row's
            # own compound field decides, else the component the label names; a fall-back to the
            # DRUG name was the bug that kept this at zero for 168 runs — the drug here is the
            # combination ('oxycodone_and_naltrexone'), every component is a substring of it,
            # so no "other" component ever survived.
            victim, perp = _victim_and_perpetrator(
                components, r.get("compound") or primary, label)
            if not victim or not perp:
                continue
            key = f"{stem}::{perp}::{victim}::{pid}"
            out[key] = {
                "stem": stem, "perpetrator": perp, "victim": victim,
                "target_parameter_id": pid,
                "target_parameter_name": (v2._load_ontology()["id_row"].get(pid) or {}
                                          ).get("parameter_name", ""),
                "form": "fractional",
                "theta": round(theta, 4),
                "label_verbatim": label,
                "value_verbatim": r.get("value"),
                "unit_verbatim": r.get("unit_verbatim"),
                "source": r.get("source"),
                "evidence": "reported ratio",
                "status": "extracted",
                "interpretation_flags": [
                    "interaction effect harvested from a REPORTED ratio; it moves the victim's "
                    "parameter and does not supply one"],
            }
    # Written even when empty: an absent file means "never read", an empty one means
    # "read, no reported ratio found" — a re-run and the ledger need to tell those apart.
    pdir.mkdir(parents=True, exist_ok=True)
    (pdir / OUTPUT_FILE).write_text(
        yaml.safe_dump(out, allow_unicode=True, sort_keys=True, default_flow_style=False)
        if out else "{}\n",
        encoding="utf-8")
    return out


def combination_stems(drug: str) -> set:
    """Downloaded stems that came from the combination_pk query — the paper set an interaction
    can be read from. Falls back to every downloaded stem when that query never ran, so a KB
    fetched before the topic existed still yields something."""
    from pharmacolib.pk.scholar_agent import _stems_for
    stems = _stems_for(drug, lambda qt: qt == "combination_pk")
    if stems:
        return stems
    pdir = papers_dir(drug)
    return {f.name[: -len("_metadata.yaml")] for f in pdir.glob("*_metadata.yaml")}


def run_combination(drug: str, *, backend: str = DEFAULT_BACKEND, model: str | None = None,
                    ollama_url: str | None = None, grobid_url: str | None = None,
                    fetch: bool = True, force: bool = False) -> dict:
    """The cheap path for a COMBINATION product: fetch its combination_pk papers, read them as
    far as TRANSCRIBE, and harvest interaction effects. Returns {"stems": n, "effects": {...}}.

    It deliberately stops before interpret/validate. Those stages build a popPK MODEL, and a
    fixed-dose combination has none of its own — running them is what cost dg-N02A-1 1.89 h for
    zero records. Transcribe is the last stage whose output an interaction needs.
    """
    from pharmacolib.literature import download as _dl
    from pharmacolib.literature import fetch_pubmed as _fp

    drug_dir = paths.find_drug_dir(slugify(drug))
    if fetch:
        try:
            _fp.process_drug(drug_dir, max_results=_fp.DEFAULT_MAX_RESULTS, force=force,
                             retry_empty=True)
            _dl.process_drug(drug_dir, force=False)
        except Exception as e:
            print(f"[interactions] {drug}: fetch/download skipped ({type(e).__name__}: {e})")

    stems = combination_stems(drug)
    if not stems:
        print(f"[interactions] {drug}: no downloaded combination paper — nothing to read")
        return {"stems": 0, "effects": {}}

    # NO screen() here. screen decides "does this paper fit a popPK model", and a
    # bioequivalence or interaction study does not — the first version of this path screened
    # every combination paper out ("0/0 paper(s) with a popPK model") and transcribed nothing.
    # locate() takes the stem set directly, so the popPK gate is simply not in the way.
    #
    # The caches are suffixed so this read can never be mistaken for, or collide with, a popPK
    # run of the same drug: papers/_locatev2__ix.yaml, papers/_transcribev2__ix.yaml.
    kw = {"backend": backend, "model": model, "force": force, "cache_suffix": IX_SUFFIX}
    if ollama_url:
        kw["ollama_url"] = ollama_url
    if grobid_url:
        kw["grobid_url"] = grobid_url
    located = v2.locate(drug, set(stems), **kw)
    v2.transcribe(drug, located, **kw)

    effects = harvest(drug, cache_suffix=IX_SUFFIX)
    print(f"[interactions] {drug}: {len(stems)} combination paper(s) read, "
          f"{len(effects)} interaction effect(s)")
    return {"stems": len(stems), "effects": effects}


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("drug")
    ap.add_argument("--run", action="store_true",
                    help="fetch the combination_pk papers and read them to transcribe first "
                         "(default: harvest from what is already on disk)")
    ap.add_argument("--backend", default=DEFAULT_BACKEND)
    ap.add_argument("--model", default=None)
    ap.add_argument("--ollama-url", default=None)
    ap.add_argument("--force", action="store_true")
    args = ap.parse_args()
    if args.run:
        got = run_combination(args.drug, backend=args.backend, model=args.model,
                              ollama_url=args.ollama_url, force=args.force)["effects"]
    else:
        got = harvest(args.drug)
    print(f"[interactions] {args.drug}: {len(got)} effect(s) → papers/{OUTPUT_FILE}")
    for k, v in sorted(got.items()):
        print(f"   {k}  theta={v['theta']:+.3f}  {v['label_verbatim'][:60]!r}")


if __name__ == "__main__":
    main()
