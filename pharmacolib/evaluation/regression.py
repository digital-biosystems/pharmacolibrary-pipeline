#!/usr/bin/env python3
"""Regression harness for the scholar extraction pipeline.

Runs the pipeline over the curated regression KB (data/truth — selected papers + curated
ground truth, NO PubMed fetch/download) and scores each drug against its `_truth_pk.yaml`.

Two modes:
  LIVE (default)   full pipeline WITH the LLM: screen → locate → transcribe → interpret → validate
                   (+ best-effort PD/PGx), then eval. Catches everything; non-deterministic, so it
                   scores against a baseline with a tolerance.
  --deterministic  reuse the frozen _screenv2/_locatev2/_transcribev2 caches and re-run ONLY the
                   deterministic stages (interpret with NO LLM → validate), then eval. Fast, offline,
                   reproducible — the CI gate for code changes to linking / post-pass / topology / folds.

Scoring: PK eval_truth (TP/FP/FN/TN, accuracy/precision/recall/F1) per drug + aggregate. Compared to
<knowledgebase>/_eval/regression/baseline_scores.yaml; exits non-zero if accuracy drops below baseline − --eps.

  python -m pharmacolib.evaluation.regression                      # LIVE, ollama
  python -m pharmacolib.evaluation.regression --deterministic      # offline CI gate
  python -m pharmacolib.evaluation.regression --deterministic --update-baseline
  python -m pharmacolib.evaluation.regression --drug amoxicillin --backend ollama --model qwen3.6:27b-q8_0
"""
from __future__ import annotations

from pharmacolib.llm_defaults import ollama_host

import argparse
import os
import sys
from pathlib import Path

import yaml

REPO = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(REPO))
from pharmacolib import paths as _paths  # noqa: E402

# Caches and parsed papers: the machine's own <knowledgebase>/_eval/regression (build_test_kb.py fills
# it from the real KB). The curated truth is tracked in data/truth.
TEST_KB = _paths.regression_kb_root()
TRUTH_KB = _paths.REGRESSION_TRUTH_ROOT
NO_KB = 5            # exit code: the test KB is missing or holds nothing to score (a skip, not a result)
# The expected scores belong to the caches they were measured on, so they sit beside them in the test KB
# (--update-baseline writes them; a test KB without them is not gated).
BASELINE = TEST_KB / "baseline_scores.yaml"
# --compare-fixtures scratch root. Gitignored: it is a throwaway re-derivation of the frozen
# fixtures, and it must never be mistaken for (or written over) the tracked ones.
FIXTURE_RUN = _paths.eval_root() / "scratch" / "fixture_run" / "kb"
# --live scratch root, separate from FIXTURE_RUN so an LLM regression and a --compare-fixtures
# run can proceed independently without overwriting each other's re-derivation.
LIVE_RUN = _paths.eval_root() / "scratch" / "live_run" / "kb"
# Caches the live run must regenerate — everything else in a drug dir is identity/evidence.
LLM_CACHES = ("_screenv2", "_locatev2", "_transcribev2", "_interpretv2", "_validatev2",
              "_screenpd", "_locatepd", "_transcribepd", "_interpretpd", "_validatepd",
              "_screenpgx", "_locatepgx", "_transcribepgx", "_interpretpgx", "_validatepgx",
              "_pk_relevance", "_pd_relevance", "_pgx_relevance", "_crosstruth", "_token_usage")

# Point every path-keyed reader at the regression KB, and silence the mandatory cross-check
# (a second LLM pass — non-deterministic and irrelevant to truth scoring).
os.environ["PHARMACOLIB_KB_ROOT"] = str(TEST_KB)
os.environ.setdefault("PK_SCHOLAR_XCHECK", "0")
os.environ.setdefault("PK_SCHOLAR_TRUTH", "0")          # don't auto-write _crosstruth during the run
sys.path.insert(0, str(REPO))

from pharmacolib import paths                                   # noqa: E402
from pharmacolib.llm_defaults import DEFAULT_BACKEND          # noqa: E402
from pharmacolib.pk import scholarv2 as v2                      # noqa: E402
from pharmacolib.evaluation import score_pk as et                     # noqa: E402
from pharmacolib.evaluation import score_pd as etpd                # noqa: E402
from pharmacolib.evaluation import score_pgx as etpgx              # noqa: E402
from pharmacolib.pk import agent as _agent                      # noqa: E402


def _curated_drugs() -> list[str]:
    return [d.name[len("drug_"):] for d in paths.iter_drug_dirs()]


def _load_yaml(p: Path) -> dict:
    return (yaml.safe_load(p.read_text(encoding="utf-8")) or {}) if p.is_file() else {}


# Scorers, one per extraction domain. Each exposes eval_drug(drug, *, tolerance) -> dict with an
# 'accuracy' key, so the harness treats them uniformly.
EVALS = {"pk": et, "pd": etpd, "pgx": etpgx}

# Value tolerance per domain. The popPK gate has always run at 0.25, a fold-error-style slack for
# reported parameter values. That is far too loose for PD/PGx: a PGx theta is a FRACTIONAL effect
# around zero, so 0.25 made an extracted 0.0183 compare equal to a truth of 0.0 and scored a wrong
# theta as a hit. PD/PGx therefore use their scorers' own 1e-3 epsilon unless --tolerance is passed.
DOMAIN_TOLERANCE = {"pk": 0.25, "pd": 1e-3, "pgx": 1e-3}


def _score_line(domain: str, r: dict) -> str:
    def f(x):
        return f"{x:.3f}" if isinstance(x, float) else "—"
    head = (f"  {domain.upper():4} acc={f(r['accuracy'])} prec={f(r['precision'])} "
            f"rec={f(r['recall'])} F1={f(r['f1'])} "
            f"(TP{r['TP']} FP{r['FP']} FN{r['FN']} TN{r['TN']})")
    if domain == "pk" and r.get("structure"):
        st = r["structure"]
        head += f"  [structure {st['hits']}/{st['fields']}]"
    if domain in ("pd", "pgx"):
        c = r["classification"]
        second = "params" if domain == "pd" else "theta"
        head += (f"  [detect acc={f(r['detection']['accuracy'])} | "
                 f"{second} acc={f(r[second]['accuracy'])} | "
                 f"class {c['hits']}/{c['fields']}]")
    return head


def _keep(r: dict) -> dict:
    """The score fields persisted to the baseline (drop the bulky per-row detail)."""
    out = {k: r[k] for k in ("accuracy", "precision", "recall", "f1", "TP", "FP", "FN", "TN")}
    for card in ("detection", "params", "theta", "classification"):
        if card in r:
            out[card] = {k: v for k, v in r[card].items()}
    if "structure" in r:                                # PK parent–metabolite structure card
        out["structure"] = {k: r["structure"][k] for k in ("fields", "hits")}
    return out


def run_live(drug: str, *, backend: str, model: str | None, ollama_url: str) -> None:
    v2.extract_pk_params_variant(drug, backend=backend, model=model, ollama_url=ollama_url,
                                 force=True, force_screen=True)
    # best-effort PD/PGx so the FULL pipeline exercises (eval is PK-only until PD/PGx truth exists).
    # CRITICAL: drop the 'retrieve' stage — it runs fetch_pubmed + download and would pull papers
    # OUTSIDE the curated set into the test KB. The regression must NEVER fetch.
    for mod, fn in (("scholarpd", "scholarpd_agent_extract"),
                    ("scholarpgx", "scholarpgx_agent_extract")):
        try:
            m = __import__(f"pharmacolib.pk.{mod}", fromlist=[fn])
            stages = [s for s in getattr(m, "_STAGES", []) if s != "retrieve"]
            getattr(m, fn)(drug, backend=backend, model=model or v2.DEFAULT_MODELS[backend],
                           ollama_url=ollama_url, force=True, stages=stages or None)
        except Exception as e:                          # PD/PGx must never fail the PK gate
            print(f"  [warn] {mod} extract skipped for {drug}: {type(e).__name__}: {e}")


def run_deterministic(drug: str, domains=("pk",)) -> None:
    pdir = paths.find_drug_dir(drug) / "papers"
    if "pk" in domains:
        transcribed = _load_yaml(pdir / v2.TRANSCRIBE_FILE)
        if not transcribed:
            print(f"  [warn] {drug}: no frozen _transcribev2.yaml — run LIVE once to seed it")
        else:
            interpreted = v2.interpret(drug, transcribed, backend=None, force=True)   # NO LLM
            v2.validate(drug, interpreted, force=True)
    if "pd" in domains:
        # Same contract as PK: replay the frozen _transcribepd fixture through the LLM-free
        # interpret (backend=None) and the closed-form validate.
        from pharmacolib.pk import scholarpd as spd
        from pharmacolib.pk import scholarpd_v3 as spd3
        tpd = _load_yaml(pdir / spd.TRANSCRIBE_FILE)
        has_v3 = (pdir / spd3.RAW_FILE).is_file()
        if not tpd and not has_v3:
            print(f"  [warn] {drug}: no frozen {spd.TRANSCRIBE_FILE} — run LIVE once to seed it")
        if tpd:
            ipd = spd.interpret_pd(drug, tpd, backend=None, force=True)
            spd.validate_pd(drug, ipd, force=True)
        if has_v3:
            # PD v3 (the default): replay the frozen one-call readings through its
            # deterministic checks — the stems it read replace their v2 records
            spd3.replay_drug(drug)
    if "pgx" in domains:
        from pharmacolib.pk import scholarpgx as spgx
        tpgx = _load_yaml(pdir / spgx.TRANSCRIBE_FILE)
        if not tpgx:
            print(f"  [warn] {drug}: no frozen {spgx.TRANSCRIBE_FILE} — run LIVE once to seed it")
        else:
            ipgx = spgx.interpret_pgx(drug, tpgx, backend=None, force=True)
            spgx.validate_pgx(drug, ipgx, force=True)


def _build_scratch_kb(drugs: list[str], dest=None) -> None:
    """Copy the regression KB to *dest* (default FIXTURE_RUN) minus the LLM caches, so a live run re-derives
    screen/locate/transcribe from the same evidence (PDFs, GROBID TEI, tables) the fixtures
    were built from. The tracked fixtures are never written to.

    The curated _truth_pk.yaml is deliberately NOT copied: truth is read through
    --truth-root, so the scratch KB holds only re-derivable pipeline output.
    """
    import shutil
    dest = Path(dest) if dest is not None else FIXTURE_RUN
    if dest.exists():
        shutil.rmtree(dest)
    for drug in drugs:
        src = TEST_KB / "drugs" / f"drug_{drug}"
        if not src.is_dir():
            continue
        dst = dest / "drugs" / f"drug_{drug}"
        shutil.copytree(src, dst)
        for f in list((dst / "papers").glob("_*.yaml")):
            if f.stem.split("__")[0] in LLM_CACHES or f.stem == "_truth_pk":
                f.unlink()
    print(f"[regression] scratch KB built at {dest} "
          f"({len(drugs)} drug(s), LLM caches cleared)")


def _pk_tol(args) -> float:
    """--compare-fixtures scores popPK only, so it keeps the popPK tolerance."""
    return args.tolerance if args.tolerance is not None else DOMAIN_TOLERANCE["pk"]


def _score(kb_root, drugs: list[str], truth_root, tolerance: float) -> dict:
    from pharmacolib.evaluation import diff_stages as ds
    return ds.score_root(Path(kb_root), drugs, Path(truth_root), tolerance=tolerance)


def _acc(summary: dict):
    return (summary.get("total") or {}).get("accuracy") if summary else None


def run_live_scratch(drugs: list[str], args) -> int:
    """LIVE regression: run the full LLM pipeline over a THROWAWAY copy of the regression KB
    and score it against the curated truth.

    Same question as the deterministic gate ("does the pipeline still reproduce the truth?"),
    but exercising the stages the deterministic mode skips — screen, locate, transcribe and the
    LLM interpret tier. It writes to a scratch root, never to the tracked fixtures, so the
    deterministic gate's frozen input is unaffected by an LLM run.
    """
    _build_scratch_kb(drugs, LIVE_RUN)
    prev_root = os.environ["PHARMACOLIB_KB_ROOT"]
    print(f"\n[regression] LIVE run ({args.backend}/{args.model or 'default'}) ...")
    os.environ["PHARMACOLIB_KB_ROOT"] = str(LIVE_RUN)
    try:
        for drug in drugs:
            print(f"── {drug} ──────────────────────────────")
            run_live(drug, backend=args.backend, model=args.model, ollama_url=args.ollama_url)
    finally:
        os.environ["PHARMACOLIB_KB_ROOT"] = prev_root
    print(f"\n[regression] LIVE output is in {LIVE_RUN} (the tracked fixtures were NOT modified)")
    return 0


def compare_fixtures(drugs: list[str], args) -> int:
    """Re-derive the frozen fixtures with a live run and report what moved, and where.

    Three scores separate the two things a 'regression' can mean:
      A  frozen fixture   + deterministic interpret  — what scripts/eval/regtest.sh reports today
      B  FRESH transcribe + deterministic interpret  — is the LLM transcribe still as good?
      C  FRESH transcribe + live interpret           — the full live pipeline
    A→B is the transcribe stage's contribution, B→C the interpret stage's.
    """
    from pharmacolib.evaluation import diff_stages as ds
    _build_scratch_kb(drugs, FIXTURE_RUN)
    prev_root = os.environ["PHARMACOLIB_KB_ROOT"]

    print(f"\n[compare-fixtures] LIVE re-derivation ({args.backend}/{args.model or 'default'}) ...")
    os.environ["PHARMACOLIB_KB_ROOT"] = str(FIXTURE_RUN)
    try:
        for drug in drugs:
            print(f"── {drug} ──────────────────────────────")
            run_live(drug, backend=args.backend, model=args.model, ollama_url=args.ollama_url)
    finally:
        os.environ["PHARMACOLIB_KB_ROOT"] = prev_root

    print("\n" + "=" * 78)
    print("STAGE DIFF — frozen fixture (A) vs fresh live re-derivation (B)")
    print("=" * 78)
    ds.diff_roots(TEST_KB, FIXTURE_RUN, drugs, label_a="fixture", label_b="fresh",
                  verbose=args.verbose)

    print("\n" + "=" * 78)
    print("SCORES")
    print("=" * 78)
    print("\n--- C: fresh transcribe + LIVE interpret ---")
    c = _score(FIXTURE_RUN, drugs, args.truth_root, _pk_tol(args))

    print("\n--- B: fresh transcribe + DETERMINISTIC interpret ---")
    os.environ["PHARMACOLIB_KB_ROOT"] = str(FIXTURE_RUN)
    try:
        for drug in drugs:
            run_deterministic(drug)
    finally:
        os.environ["PHARMACOLIB_KB_ROOT"] = prev_root
    b = _score(FIXTURE_RUN, drugs, args.truth_root, _pk_tol(args))

    print("\n--- A: frozen fixture + DETERMINISTIC interpret (what scripts/eval/regtest.sh reports) ---")
    for drug in drugs:
        run_deterministic(drug)              # rewrites only the gitignored interpret/validate
    a = _score(TEST_KB, drugs, args.truth_root, _pk_tol(args))

    aa, ab, ac = _acc(a), _acc(b), _acc(c)
    def f(x):
        return f"{x:.3f}" if isinstance(x, float) else "—"
    print("\n" + "=" * 78)
    print(f"  A  fixture transcribe + deterministic interpret   accuracy={f(aa)}")
    print(f"  B  fresh   transcribe + deterministic interpret   accuracy={f(ab)}"
          + (f"   (transcribe stage: {ab - aa:+.3f})" if isinstance(aa, float) and isinstance(ab, float) else ""))
    print(f"  C  fresh   transcribe + live          interpret   accuracy={f(ac)}"
          + (f"   (interpret stage: {ac - ab:+.3f})" if isinstance(ab, float) and isinstance(ac, float) else ""))
    print("=" * 78)
    print(f"[compare-fixtures] the fixtures were NOT modified; fresh output is in {FIXTURE_RUN}")
    if isinstance(aa, float) and isinstance(ab, float) and ab < aa - args.eps:
        print("[compare-fixtures] WARNING — the pipeline no longer re-derives the frozen "
              "fixtures. The deterministic gate replays them, so it cannot see this drop.")
        return 1
    return 0


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--deterministic", action="store_true",
                    help="reuse frozen caches; interpret with NO LLM (offline CI gate)")
    ap.add_argument("--drug", help="one drug (default: every drug in the regression KB)")
    ap.add_argument("--backend", default=DEFAULT_BACKEND)
    ap.add_argument("--model", default=None)
    ap.add_argument("--ollama-url", default=os.environ.get(
        "OLLAMA_HOST", ollama_host()))
    ap.add_argument("--domains", default="pk",
                    help="comma-separated extraction domains to score: pk, pd, pgx "
                         "(default: pk). "
                         "A drug without that domain's truth file is skipped for it.")
    ap.add_argument("--gate-domains", default="pk",
                    help="comma-separated domains whose regression FAILS the run (default: pk). "
                         "A domain scored but not gated is reported only — use this while a new "
                         "domain's baseline is still settling.")
    ap.add_argument("--tolerance", type=float, default=None,
                    help="value tolerance for eval, applied to EVERY scored domain "
                         f"(default: per domain — {DOMAIN_TOLERANCE})")
    ap.add_argument("--eps", type=float, default=0.001, help="allowed accuracy drop vs baseline")
    ap.add_argument("--update-baseline", action="store_true")
    ap.add_argument("--live-scratch", action="store_true",
                    help="run the full LIVE (LLM) pipeline over a throwaway copy of the "
                         "regression KB and stop — the tracked fixtures are never written. "
                         "scripts/eval/regtest-llm.sh wraps this and reports the scores")
    ap.add_argument("--compare-fixtures", action="store_true",
                    help="re-derive the frozen screen/locate/transcribe fixtures with a LIVE "
                         "run into a scratch KB (the tracked fixtures are never written), then "
                         "report the per-stage diff plus three scores that separate the "
                         "transcribe stage's contribution from the interpret stage's")
    ap.add_argument("--truth-root", default=str(TRUTH_KB),
                    help="KB root holding the curated _truth_pk.yaml (default: data/truth)")
    ap.add_argument("--verbose", action="store_true",
                    help="--compare-fixtures: also list the stages that did not change")
    ap.add_argument("--no-fallback", action="store_true",
                    help="never reroute an unreachable Ollama host to the local fallback "
                         "(which would silently swap the MODEL). Instead log loudly and poll "
                         "the host every --wait-seconds until it answers, then retry the same "
                         "call — so a dropped connection can be fixed by hand mid-run.")
    ap.add_argument("--wait-seconds", type=float, default=20,
                    help="--no-fallback poll interval in seconds (default 20)")
    ap.add_argument("--wait-max-seconds", type=float, default=0,
                    help="--no-fallback: give up after this many seconds (default 0 = wait "
                         "indefinitely)")
    args = ap.parse_args()

    if args.no_fallback:
        os.environ[_agent.NO_FALLBACK_ENV] = "1"
        os.environ[_agent.WAIT_SECONDS_ENV] = str(args.wait_seconds)
        if args.wait_max_seconds:
            os.environ[_agent.WAIT_MAX_ENV] = str(args.wait_max_seconds)

    domains = [d.strip() for d in args.domains.split(",") if d.strip()]
    unknown = [d for d in domains if d not in EVALS]
    if unknown:
        ap.error(f"unknown domain(s) {unknown} — choose from {sorted(EVALS)}")
    gate_domains = {d.strip() for d in args.gate_domains.split(",") if d.strip()}

    drugs = [args.drug] if args.drug else _curated_drugs()
    if drugs and args.live_scratch:
        return run_live_scratch(drugs, args)
    if drugs and args.compare_fixtures:
        return compare_fixtures(drugs, args)
    if not drugs:
        print(f"[regression] no drugs in {TEST_KB} — run pharmacolib/evaluation/build_test_kb.py first")
        return NO_KB
    mode = "deterministic" if args.deterministic else "live"
    print(f"[regression] mode={mode}  KB={TEST_KB}  drugs={drugs}  "
          f"domains={domains}  gated={sorted(gate_domains)}\n")

    results: dict[str, dict] = {}
    for drug in drugs:
        print(f"── {drug} ──────────────────────────────")
        if args.deterministic:
            run_deterministic(drug, domains)
        else:
            run_live(drug, backend=args.backend, model=args.model, ollama_url=args.ollama_url)
        per_domain = {}
        for domain in domains:
            tol = args.tolerance if args.tolerance is not None else DOMAIN_TOLERANCE[domain]
            r = EVALS[domain].eval_drug(drug, tolerance=tol)
            if not r:
                print(f"  [warn] no {domain} ground truth for {drug} — skipped")
                continue
            per_domain[domain] = r
            print(_score_line(domain, r))
        print()
        if per_domain:
            results[drug] = per_domain

    if not results:
        print("[regression] nothing scored (no ground truth found)")
        return NO_KB

    # baseline compare / update — {drug: {domain: scores}}
    scores = {d: {dom: _keep(r) for dom, r in per.items()} for d, per in results.items()}
    if args.update_baseline:
        # MERGE, never overwrite: a run scoring only one domain must not wipe the other domains'
        # baselines (e.g. `--update-baseline --domains pd` keeping the popPK numbers intact).
        merged = {}
        for d, per in _load_yaml(BASELINE).items():
            merged[d] = {"pk": per} if "accuracy" in per else dict(per)
        for d, per in scores.items():
            merged.setdefault(d, {}).update(per)
        BASELINE.parent.mkdir(parents=True, exist_ok=True)
        BASELINE.write_text(yaml.safe_dump(merged, sort_keys=True), encoding="utf-8")
        print(f"[regression] baseline updated → {BASELINE} "
              f"({', '.join(sorted({dom for per in scores.values() for dom in per}))})")
        return 0

    if not BASELINE.is_file():
        print(f"[regression] no {BASELINE} — freeze the scores of this test KB first: "
              f"run_regression.py --deterministic --update-baseline")
        return NO_KB
    base = _load_yaml(BASELINE)
    print("=" * 68)
    regressed = []
    for d, per in results.items():
        # A legacy baseline entry is flat popPK scores; read it as the 'pk' domain.
        b_all = base.get(d, {})
        if "accuracy" in b_all:
            b_all = {"pk": b_all}
        for domain, r in per.items():
            if r["accuracy"] is None:        # every truth paper of the drug lacks its full text here
                print(f"  {d:16} {domain:4} SKIP (no paper with full text in the test KB)")
                continue
            b_acc = (b_all.get(domain) or {}).get("accuracy")
            gated = domain in gate_domains
            if b_acc is None:
                print(f"  {d:16} {domain:4} acc={r['accuracy']:.3f}  "
                      f"(no baseline — run --update-baseline)")
                continue
            delta = r["accuracy"] - b_acc
            ok = delta >= -args.eps
            flag = "OK" if ok else ("REGRESSED" if gated else "regressed (not gated)")
            if not ok and gated:
                regressed.append(f"{d}/{domain}")
            print(f"  {d:16} {domain:4} acc={r['accuracy']:.3f}  baseline={b_acc:.3f}  "
                  f"Δ={delta:+.3f}  {flag}")
    print("=" * 68)
    if regressed:
        print(f"[regression] FAIL — accuracy regressed for: {', '.join(regressed)}")
        return 1
    print("[regression] PASS")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
