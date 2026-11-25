"""Re-run interpret + validate for chosen papers from their CACHED transcripts.

    python -m pharmacolib.pk.reinterpret --paper clopidogrel:Jung_2024 \\
        --paper brexpiprazole:Frederiksen_2023_3 --ollama-url http://example.invalid
    python -m pharmacolib.pk.reinterpret --list candidates.txt --backend none

WHY

Interpret is where the parent–metabolite work lives (compound tags, template_fit, metabolite
volumes, formation edges). When it changes, papers already extracted keep the records the old
code wrote until someone re-runs them — and re-running the whole scholar re-screens, re-locates
and re-transcribes (hours of LLM time) for a change that needs none of that. This reuses
_screenv2 / _locatev2 / _transcribev2 as they are and rewrites only _interpretv2 and
_validatev2 for the named papers (every {stem}::population key of each), leaving every other
paper of the drug untouched.

`--backend none` interprets with no LLM (the deterministic linker only, as the regression gate
does); otherwise the linker's LLM verifier and column-role classifier use the given host and
model, which should be the model the rest of the KB was extracted with.
"""
from __future__ import annotations

from pharmacolib.llm_defaults import ollama_host

from pharmacolib.llm_defaults import DEFAULT_BACKEND
import argparse
import sys
from pathlib import Path

import yaml

from pharmacolib.pk import scholarv2 as v2

# Ollama's tag for the model the KB was extracted with, kept for anyone who imported it. The CLI
# no longer defaults to it: since the default backend became e-INFRA (c335727e) this name was sent
# to a server that calls the model 'qwen3.8-27b', every LLM step answered 400 and was swallowed,
# and the re-interpretation silently ran on the deterministic linker alone.
DEFAULT_MODEL = "qwen3.8:27b-mtp-q8_0"


def _model_for(backend: str, model: str | None) -> str | None:
    """The model to ask: the one named, else the backend's own default name for it."""
    if model or not backend or backend == "none":
        return model
    from pharmacolib.pk.agent import DEFAULT_MODELS
    return DEFAULT_MODELS.get(backend) or DEFAULT_MODEL


def _targets(args) -> list[tuple[str, str]]:
    out = []
    for spec in args.paper or []:
        drug, _, stem = spec.partition(":")
        out.append((drug.strip(), stem.strip()))
    if args.list:
        for line in Path(args.list).read_text(encoding="utf-8").splitlines():
            line = line.split("#", 1)[0].strip()
            if line:
                drug, _, stem = line.partition(":")
                out.append((drug.strip(), stem.strip()))
    return [t for t in out if t[0] and t[1]]


def reinterpret(drug: str, stems: list[str], *, backend: str, model: str,
                ollama_url: str) -> dict:
    pdir = v2.papers_dir(drug)
    tf = pdir / v2.TRANSCRIBE_FILE
    if not tf.is_file():
        print(f"[reinterpret] {drug}: no {v2.TRANSCRIBE_FILE} — skipped")
        return {}
    cache = yaml.safe_load(tf.read_text(encoding="utf-8")) or {}
    todo = {s: cache[s] for s in stems if s in cache}
    for s in stems:
        if s not in cache:
            print(f"[reinterpret] {drug}/{s}: not transcribed — skipped")
    if not todo:
        return {}
    kw = ({"backend": None} if backend == "none"          # falsy backend = no LLM at all
          else {"backend": backend, "model": model, "ollama_url": ollama_url})
    interpreted = v2.interpret(drug, todo, force=True, **kw)
    mine = {k: v for k, v in interpreted.items()
            if k in todo or any(k.startswith(f"{s}::") for s in todo)}
    v2.validate(drug, mine, force=True)
    return mine


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--paper", action="append", metavar="DRUG:STEM")
    ap.add_argument("--list", help="file of DRUG:STEM lines ('#' comments)")
    ap.add_argument("--backend", default=DEFAULT_BACKEND, help="ollama | openai | anthropic | none")
    ap.add_argument("--model", default=None,
                    help="default: the backend's own default model (agent.DEFAULT_MODELS)")
    ap.add_argument("--ollama-url", default=ollama_host())
    args = ap.parse_args()
    targets = _targets(args)
    if not targets:
        ap.error("give --paper DRUG:STEM (repeatable) or --list FILE")
    by_drug: dict[str, list[str]] = {}
    for d, s in targets:
        by_drug.setdefault(d, []).append(s)
    n = 0
    for drug, stems in by_drug.items():
        recs = reinterpret(drug, stems, backend=args.backend, model=_model_for(args.backend, args.model),
                           ollama_url=args.ollama_url)
        for k, r in recs.items():
            fit = (r.get("template_fit") or {}).get("pharmacolibrary")
            print(f"[reinterpret] {drug}/{k}: {len(r.get('parameters') or [])} param(s), "
                  f"template_fit={fit}, status={r.get('status')}", flush=True)
            n += 1
    print(f"[reinterpret] {n} record(s) rewritten across {len(by_drug)} drug(s)")
    return 0


if __name__ == "__main__":
    sys.exit(main())
