"""pk/bench_periodic.py — the history of the periodic ddd benchmark of the e-INFRA CZ models.

scripts/eval/benchmark-periodic.sh runs, for every model in data/inputs/einfracz_models.yaml
(`einfraczmodels`), the naive one-call scholar and then the staged scholar on the ddd panel,
scores both with evaluation.score_benchmark in popPK, PD and PGx, and calls `record` here. `record`
appends one row per model, variant (naive | staged) and domain to data/benchmarks/history.jsonl,
and the per-drug scores to data/benchmarks/history_drugs.jsonl. Both files are append-only
and tracked in git, so the trend survives the deletion of the benchmark overlays (`cleanup`).

Pooled: the domain "all" is popPK + PD + PGx with the TP/FP/FN/TN counts summed, and its
precision, recall, accuracy and F1 recomputed from the sums — one cumulative score per model
and scholar, which the docs ledger shows; it exists for a run only when all three domains were
scored. Time and tokens are the run's (one pass reads all three domains).

Baseline: the FIRST recorded run of a (model, variant, domain) is its baseline. A later run is
'improved' or 'regressed' only when its F1 moves more than NOISE_F1 from the baseline. NOISE_F1
is the run-to-run spread of identical runs on these 17 papers. A row whose truth_hash differs
from its baseline's was scored against a different curated truth, so the comparison is flagged
'truth changed' rather than judged.

  python -m pharmacolib.evaluation.periodic models [--models a,b] [--format pairs]
  python -m pharmacolib.evaluation.periodic record --run-id ID --out ROOT --model M \\
         --vision V --variant staged --tag TAG --exit RC     # a second call for the same
                                                             # run/model/variant appends nothing
  python -m pharmacolib.evaluation.periodic cleanup --out ROOT --tag TAG [--keep regressed]
  python -m pharmacolib.evaluation.periodic report [--run-id ID] [--domain pk]
  python -m pharmacolib.evaluation.periodic prune --keep-runs 26
  python -m pharmacolib.evaluation.periodic probe-vision [--models a,b]
"""
from __future__ import annotations

import argparse
import fcntl
import hashlib
import json
import shutil
import subprocess
import sys
from datetime import datetime
from pathlib import Path

from pharmacolib import paths

MODELS_FILE = paths.REPO_ROOT / "data" / "inputs" / "einfracz_models.yaml"
HISTORY_DIR = paths.REPO_ROOT / "data" / "benchmarks"
HISTORY = HISTORY_DIR / "history.jsonl"
HISTORY_DRUGS = HISTORY_DIR / "history_drugs.jsonl"
TRUTH_ROOT = paths.TRUTH_ROOT
PERIODIC_ROOT = paths.benchmark_root() / "periodic"
PANEL = "ddd"
DOMAINS = ("pk", "pd", "pgx")
DOMAIN_ORDER = ("all",) + DOMAINS          # "all" = the three pooled (with_pooled)
VARIANTS = ("naive", "staged")
NOISE_F1 = 0.03
_REPORT = {"pk": "regression.json", "pd": "regression_pd.json", "pgx": "regression_pgx.json"}
_COUNTS = ("TP", "FP", "FN", "TN")
_SCORES = ("precision", "recall", "accuracy", "f1")


# ── model list ───────────────────────────────────────────────────────────────────────────
def load_models(path: Path = MODELS_FILE, only: list[str] | None = None) -> list[dict]:
    """[{model, vision (bool), vision_model}] in file order; `only` keeps those names, in
    the order given, and raises on a name the file does not list."""
    import yaml
    data = yaml.safe_load(Path(path).read_text(encoding="utf-8")) or {}
    fallback = data.get("vision_fallback") or "qwen3.8-27b"
    out = []
    for e in data.get("einfraczmodels") or []:
        m = str(e["model"])
        vis = bool(e.get("vision", True))
        out.append({"model": m, "vision": vis, "vision_model": m if vis else fallback})
    if only:
        by = {e["model"]: e for e in out}
        missing = [m for m in only if m not in by]
        if missing:
            raise SystemExit(f"bench_periodic: not in {path.name}: {', '.join(missing)}")
        out = [by[m] for m in only]
    return out


def staged_tag(model: str) -> str:
    from pharmacolib.pk.scholar_agent import bench_tag
    return bench_tag("einfracz", model)


def naive_tag(model: str) -> str:
    return f"naive__{staged_tag(model)}"


# ── provenance ───────────────────────────────────────────────────────────────────────────
def truth_hash(root: Path = TRUTH_ROOT) -> str:
    """Hash of every curated truth file: a change means the scores are not comparable."""
    h = hashlib.sha256()
    for p in sorted(Path(root).rglob("_truth_*.yaml")):
        if p.name.endswith(".draft.yaml"):
            continue
        h.update(str(p.relative_to(root)).encode())
        h.update(p.read_bytes())
    return h.hexdigest()[:12]


def git_rev() -> str:
    try:
        rev = subprocess.run(["git", "-C", str(paths.REPO_ROOT), "rev-parse", "--short", "HEAD"],
                             capture_output=True, text=True, timeout=10).stdout.strip()
        dirty = subprocess.run(["git", "-C", str(paths.REPO_ROOT), "status", "--porcelain",
                                "--untracked-files=no", "--", "pharmacolib"],
                               capture_output=True, text=True, timeout=30).stdout.strip()
        return f"{rev}+dirty" if dirty else rev
    except (OSError, subprocess.SubprocessError):
        return "unknown"


# ── history ──────────────────────────────────────────────────────────────────────────────
def _append(path: Path, rows: list[dict]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with open(path, "a", encoding="utf-8") as fh:
        fcntl.flock(fh, fcntl.LOCK_EX)          # parallel model chains append to one file
        for r in rows:
            fh.write(json.dumps(r, sort_keys=True) + "\n")
        fh.flush()
        fcntl.flock(fh, fcntl.LOCK_UN)


def load_history(path: Path = HISTORY) -> list[dict]:
    rows = []
    try:
        lines = Path(path).read_text(encoding="utf-8").splitlines()
    except OSError:
        return rows
    for ln in lines:
        ln = ln.strip()
        if ln:
            try:
                rows.append(json.loads(ln))
            except ValueError:
                continue
    return rows


def _num(v):
    return v if isinstance(v, (int, float)) else None


def rows_from_reports(bench_dir: Path, *, run_id: str, model: str, vision_model: str,
                      variant: str, tag: str, exit_code: int, date: str, rev: str,
                      thash: str) -> tuple[list[dict], list[dict]]:
    """(history rows, per-drug rows) from bench_dir/regression{,_pd,_pgx}.json. A domain
    without a report (the run failed before scoring) gives a row with exit and no scores, so
    a failure is part of the trend, not a gap."""
    rows, drows = [], []
    for dom in DOMAINS:
        base = {"run_id": run_id, "date": date, "git_rev": rev, "panel": PANEL, "model": model,
                "vision_model": vision_model, "variant": variant, "tag": tag, "domain": dom,
                "truth_hash": thash, "exit": exit_code}
        try:
            rep = json.loads((bench_dir / _REPORT[dom]).read_text(encoding="utf-8"))
        except (OSError, ValueError):
            rows.append({**base, "scored": False})
            continue
        t = rep.get("total") or {}
        tok = rep.get("tokens") or {}
        row = {**base, "scored": True,
               **{k: int(t.get(k) or 0) for k in _COUNTS},
               **{k: _num(t.get(k)) for k in _SCORES},
               "drugs": int(t.get("drugs") or 0),
               "partial": bool(rep.get("partial")),
               # truth papers without full text: kept out of the counts above, tagged internal
               "internal_papers": int((rep.get("internal") or {}).get("papers") or 0),
               "elapsed_s": _num(rep.get("elapsed_s")),
               "tok_in": _num(tok.get("in")), "tok_out": _num(tok.get("out")),
               "calls": _num(tok.get("calls"))}
        rows.append(row)
        for d in rep.get("drugs") or []:
            drows.append({"run_id": run_id, "date": date, "model": model, "variant": variant,
                          "domain": dom, "drug": d.get("drug"),
                          **{k: int(d.get(k) or 0) for k in _COUNTS},
                          **{k: _num(d.get(k)) for k in _SCORES}})
    return rows, drows


def _ratio(a, b):
    return a / b if b else None


def with_pooled(history: list[dict]) -> list[dict]:
    """The history plus, after the last row of each (run, model, variant), a pooled row with
    domain 'all' (see the module doc). Rows that already are pooled are left alone."""
    last: dict[tuple, int] = {}
    groups: dict[tuple, list[dict]] = {}
    for i, r in enumerate(history):
        if r.get("domain") == "all":
            continue
        k = (r.get("run_id"), r.get("model"), r.get("variant"))
        last[k] = i
        groups.setdefault(k, []).append(r)
    pooled: dict[int, dict] = {}
    for k, rows in groups.items():
        by = {r["domain"]: r for r in rows}
        first = rows[0]
        base = {key: first.get(key) for key in ("run_id", "date", "git_rev", "panel", "model",
                                                "vision_model", "variant", "tag")}
        base.update({"domain": "all", "exit": max(int(r.get("exit") or 0) for r in rows),
                     "truth_hash": (by.get("pk") or first).get("truth_hash")})
        if not all(d in by and by[d].get("scored") for d in DOMAINS):
            pooled[last[k]] = {**base, "scored": False}
            continue
        c = {m: sum(int(by[d].get(m) or 0) for d in DOMAINS) for m in _COUNTS}
        prec = _ratio(c["TP"], c["TP"] + c["FP"])
        rec = _ratio(c["TP"], c["TP"] + c["FN"])
        f1 = (2 * prec * rec / (prec + rec)) if prec and rec else (0.0 if prec == 0 or rec == 0 else None)
        src = by["pk"]
        pooled[last[k]] = {**base, "scored": True, **c, "precision": prec, "recall": rec,
                           "accuracy": _ratio(c["TP"] + c["TN"], sum(c.values())), "f1": f1,
                           "drugs": src.get("drugs"), "partial": any(by[d].get("partial") for d in DOMAINS),
                           "elapsed_s": src.get("elapsed_s"), "tok_in": src.get("tok_in"),
                           "tok_out": src.get("tok_out"), "calls": src.get("calls")}
    out: list[dict] = []
    for i, r in enumerate(history):
        out.append(r)
        if i in pooled:
            out.append(pooled[i])
    return out


def baselines(history: list[dict]) -> dict[tuple, dict]:
    """(model, variant, domain) → its first scored row (history is in append order)."""
    out: dict[tuple, dict] = {}
    for r in history:
        if r.get("scored"):
            out.setdefault((r["model"], r["variant"], r["domain"]), r)
    return out


def verdict(row: dict, base: dict | None) -> str:
    if not row.get("scored"):
        return "failed"
    if base is None or base is row or base.get("run_id") == row.get("run_id"):
        return "baseline"
    if base.get("truth_hash") != row.get("truth_hash"):
        return "truth changed"
    f, b = row.get("f1"), base.get("f1")
    if f is None or b is None:
        return "stable"
    if f < b - NOISE_F1:
        return "regressed"
    if f > b + NOISE_F1:
        return "improved"
    return "stable"


def annotate(history: list[dict]) -> list[dict]:
    """Every row (pooled rows included) with `baseline_f1`, `prev_f1` (the same series' previous
    scored run) and `verdict`; in history order."""
    history = with_pooled(history)
    base = baselines(history)
    prev: dict[tuple, dict] = {}
    out = []
    for r in history:
        k = (r.get("model"), r.get("variant"), r.get("domain"))
        b = base.get(k)
        p = prev.get(k)
        out.append({**r, "baseline_f1": (b or {}).get("f1"),
                    "baseline_run": (b or {}).get("run_id"),
                    "prev_f1": (p or {}).get("f1"), "verdict": verdict(r, b)})
        if r.get("scored"):
            prev[k] = r
    return out


def latest(history: list[dict]) -> list[dict]:
    """The newest annotated row per (model, variant, domain), in model-file order."""
    ann = annotate(history)
    last: dict[tuple, dict] = {}
    for r in ann:
        last[(r["model"], r["variant"], r["domain"])] = r
    try:
        order = {e["model"]: i for i, e in enumerate(load_models())}
    except Exception:
        order = {}
    return sorted(last.values(), key=lambda r: (order.get(r["model"], 99), r["model"],
                                                VARIANTS.index(r["variant"])
                                                if r["variant"] in VARIANTS else 9,
                                                DOMAIN_ORDER.index(r["domain"])
                                                if r["domain"] in DOMAIN_ORDER else 9))


def series(history: list[dict], *, variant: str = "staged", domain: str = "all",
           field: str = "f1") -> dict[str, list[tuple[str, float | None]]]:
    """model → [(run_id, value)] in run order, for the trend charts (domain 'all' = pooled)."""
    out: dict[str, list] = {}
    for r in with_pooled(history):
        if r.get("variant") == variant and r.get("domain") == domain:
            out.setdefault(r["model"], []).append((r["run_id"], r.get(field)))
    return out


def runs(history: list[dict]) -> list[dict]:
    """One entry per run: run_id, date, git revisions, truth hashes, models, failures."""
    by: dict[str, dict] = {}
    for r in history:
        e = by.setdefault(r["run_id"], {"run_id": r["run_id"], "date": r.get("date"),
                                        "git_rev": set(), "truth_hash": set(),
                                        "models": set(), "failed": set()})
        e["git_rev"].add(r.get("git_rev"))
        e["truth_hash"].add(r.get("truth_hash"))
        e["models"].add(r.get("model"))
        if not r.get("scored") or r.get("exit"):
            e["failed"].add(r.get("model"))
    return [{**e, **{k: sorted(x for x in e[k] if x) for k in
                     ("git_rev", "truth_hash", "models", "failed")}}
            for e in sorted(by.values(), key=lambda e: e["run_id"])]


# ── commands ─────────────────────────────────────────────────────────────────────────────
def _run_date(bench_dir: Path) -> str:
    """When the tag's extraction finished: `generated_at` of its summary.json, else now."""
    try:
        t = json.loads((bench_dir / "summary.json").read_text(encoding="utf-8")).get("generated_at")
        if t:
            return datetime.fromisoformat(str(t)).astimezone().isoformat(timespec="seconds")
    except (OSError, ValueError, TypeError):
        pass
    return datetime.now().astimezone().isoformat(timespec="seconds")


def cmd_record(a) -> int:
    hist_path = Path(a.history)
    if any(r.get("run_id") == a.run_id and r.get("model") == a.model and r.get("variant") == a.variant
           for r in load_history(hist_path)):
        print(f"[bench-record] {a.model} {a.variant} is already recorded in run {a.run_id}; nothing appended")
        return 0
    bench_dir = Path(a.out) / a.tag
    rows, drows = rows_from_reports(
        bench_dir, run_id=a.run_id, model=a.model, vision_model=a.vision,
        variant=a.variant, tag=a.tag, exit_code=a.exit,
        date=a.date or _run_date(bench_dir), rev=git_rev(), thash=truth_hash())
    _append(hist_path, rows)
    if drows:
        _append(hist_path.with_name(HISTORY_DRUGS.name), drows)
    ann = annotate(load_history(hist_path))
    mine = [r for r in ann if r["run_id"] == a.run_id and r["model"] == a.model
            and r["variant"] == a.variant]
    for r in mine:
        print(_line(r))
    return 0


def _f(x, nd=3):
    return f"{x:.{nd}f}" if isinstance(x, (int, float)) else "—"


def _k(n):
    if not isinstance(n, (int, float)):
        return "—"
    return f"{n / 1e6:.2f}M" if n >= 1e6 else (f"{n / 1e3:.0f}k" if n >= 1e3 else str(int(n)))


def _line(r: dict) -> str:
    if not r.get("scored"):
        return (f"[bench-periodic] {r['model']:20} {r['variant']:6} {r['domain']:3}  "
                f"NOT SCORED (exit {r.get('exit')})")
    return (f"[bench-periodic] {r['model']:20} {r['variant']:6} {r['domain']:3}  "
            f"TP={r['TP']} FP={r['FP']} FN={r['FN']} TN={r['TN']}  "
            f"P={_f(r['precision'])} R={_f(r['recall'])} acc={_f(r['accuracy'])} "
            f"F1={_f(r['f1'])} (baseline {_f(r.get('baseline_f1'))}, {r['verdict']})  "
            f"time={_f(r.get('elapsed_s'), 0)}s in={_k(r.get('tok_in'))} out={_k(r.get('tok_out'))}")


def cmd_report(a) -> int:
    hist = load_history(Path(a.history))
    if not hist:
        print("[bench-periodic] no history yet — run scripts/eval/benchmark-periodic.sh")
        return 2
    rows = [r for r in annotate(hist) if r["run_id"] == a.run_id] if a.run_id else latest(hist)
    rows = [r for r in rows if not a.domain or r["domain"] == a.domain]
    hdr = (f"{'model':20}{'variant':8}{'dom':5}{'TP':>5}{'FP':>5}{'FN':>5}{'TN':>5}"
           f"{'prec':>7}{'recall':>7}{'acc':>7}{'F1':>7}{'base':>7}  {'verdict':14}"
           f"{'time_s':>8}{'tok_in':>8}{'tok_out':>8}{'calls':>7}")
    print(f"=== periodic ddd benchmark — {'run ' + a.run_id if a.run_id else 'latest run per model'} ===")
    print(hdr); print("-" * len(hdr))
    for r in rows:
        if not r.get("scored"):
            print(f"{r['model'][:19]:20}{r['variant']:8}{r['domain']:5}  not scored (exit {r.get('exit')})")
            continue
        print(f"{r['model'][:19]:20}{r['variant']:8}{r['domain']:5}{r['TP']:>5}{r['FP']:>5}"
              f"{r['FN']:>5}{r['TN']:>5}{_f(r['precision'], 2):>7}{_f(r['recall'], 2):>7}"
              f"{_f(r['accuracy'], 2):>7}{_f(r['f1'], 3):>7}{_f(r.get('baseline_f1'), 3):>7}  "
              f"{r['verdict']:14}{_f(r.get('elapsed_s'), 0):>8}{_k(r.get('tok_in')):>8}"
              f"{_k(r.get('tok_out')):>8}{_k(r.get('calls')):>7}")
    print("-" * len(hdr))
    return 1 if any(r["verdict"] == "regressed" for r in rows) else 0


def cmd_cleanup(a) -> int:
    """Delete the overlay of a scored tag: its kb/ (the copied extracted/ evidence, ~70 MB
    a drug, and the stage caches; the PDFs in it are symlinks into the knowledgebase) and the
    per-drug folders. The regression*.json and summary.json stay (a few kB)."""
    bench = Path(a.out) / a.tag
    if not bench.is_dir():
        return 0
    if a.keep == "all":
        print(f"[bench-periodic] keep {bench} (--keep all)")
        return 0
    if a.keep == "regressed":
        mine = [r for r in annotate(load_history(Path(a.history)))
                if r["run_id"] == a.run_id and r["tag"] == a.tag]
        if any(r["verdict"] in ("regressed", "failed") for r in mine):
            print(f"[bench-periodic] keep {bench} (regressed or failed)")
            return 0
    root = PERIODIC_ROOT.resolve()
    if root not in bench.resolve().parents:
        raise SystemExit(f"bench_periodic: refusing to delete outside {root}: {bench}")
    freed = 0
    for p in [bench / "kb", *sorted(bench.glob("drug_*"))]:
        if p.is_dir() and not p.is_symlink():
            freed += sum(f.lstat().st_size for f in p.rglob("*") if not f.is_symlink() and f.is_file())
            shutil.rmtree(p)
    print(f"[bench-periodic] cleaned {bench}: freed {freed / 1e6:.0f} MB")
    return 0


def cmd_prune(a) -> int:
    """Keep the result folders of the newest --keep-runs runs; the history rows stay."""
    root = PERIODIC_ROOT
    dirs = sorted(d for d in root.glob("*") if d.is_dir()) if root.is_dir() else []
    for d in dirs[:-a.keep_runs] if a.keep_runs > 0 else dirs:
        shutil.rmtree(d)
        print(f"[bench-periodic] pruned {d}")
    return 0


def cmd_models(a) -> int:
    only = [m.strip() for m in (a.models or "").replace(" ", ",").split(",") if m.strip()]
    for e in load_models(only=only or None):
        if a.format == "pairs":
            print(f"{e['model']}:{e['vision_model']}")
        else:
            print(e["model"], e["vision_model"], staged_tag(e["model"]), naive_tag(e["model"]))
    return 0


def cmd_probe_vision(a) -> int:
    """Send each model a PNG showing '47'; prints whether it read the number. The result is
    for a person to copy into einfracz_models.yaml — nothing is written."""
    import base64
    import io
    from PIL import Image, ImageDraw, ImageFont
    import requests
    from pharmacolib.pk import agent as _agent
    img = Image.new("RGB", (160, 80), "white")
    try:
        font = ImageFont.truetype("/usr/share/fonts/truetype/dejavu/DejaVuSans-Bold.ttf", 48)
    except OSError:
        font = None
    ImageDraw.Draw(img).text((40, 10), "47", fill="black", font=font)
    buf = io.BytesIO(); img.save(buf, "PNG")
    url = "data:image/png;base64," + base64.b64encode(buf.getvalue()).decode()
    base, key = _agent.openai_provider("einfracz")
    base = str(base).rstrip("/")
    only = [m.strip() for m in (a.models or "").split(",") if m.strip()]
    rc = 0
    for e in load_models(only=only or None):
        body = {"model": e["model"], "max_tokens": 400, "messages": [{"role": "user", "content": [
            {"type": "text", "text": "What number is written in the image? Answer with the number only."},
            {"type": "image_url", "image_url": {"url": url}}]}]}
        if e["model"].startswith("qwen"):
            body["chat_template_kwargs"] = {"enable_thinking": False}
        try:
            r = requests.post(f"{base}/chat/completions", json=body, timeout=120,
                              headers={"Authorization": f"Bearer {key}"})
            ans = (r.json()["choices"][0]["message"].get("content") or "") if r.ok else f"HTTP {r.status_code}"
        except Exception as ex:                        # noqa: BLE001 — a probe reports, never raises
            ans = f"error {type(ex).__name__}"
        reads = "47" in ans
        if reads != e["vision"]:
            rc = 1
        print(f"{e['model']:22} reads image: {'yes' if reads else 'no '}   file says: "
              f"{'yes' if e['vision'] else 'no '}   answer: {ans.strip()[:60]!r}")
    return rc


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--history", default=str(HISTORY))
    sub = ap.add_subparsers(dest="cmd", required=True)
    p = sub.add_parser("models"); p.add_argument("--models"); p.add_argument("--format", choices=["table", "pairs"], default="table")
    p = sub.add_parser("record")
    for k in ("--run-id", "--out", "--model", "--vision", "--tag"):
        p.add_argument(k, required=True)
    p.add_argument("--variant", choices=VARIANTS, required=True)
    p.add_argument("--exit", type=int, default=0)
    p.add_argument("--date", default="", help="ISO time of the run (default: summary.json's generated_at)")
    p = sub.add_parser("cleanup")
    p.add_argument("--out", required=True); p.add_argument("--tag", required=True)
    p.add_argument("--run-id", default="")
    p.add_argument("--keep", choices=["none", "regressed", "all"], default="none")
    p = sub.add_parser("report"); p.add_argument("--run-id"); p.add_argument("--domain", choices=DOMAIN_ORDER)
    p = sub.add_parser("prune"); p.add_argument("--keep-runs", type=int, default=26)
    p = sub.add_parser("probe-vision"); p.add_argument("--models")
    a = ap.parse_args(argv)
    return {"models": cmd_models, "record": cmd_record, "cleanup": cmd_cleanup,
            "report": cmd_report, "prune": cmd_prune, "probe-vision": cmd_probe_vision}[a.cmd](a)


if __name__ == "__main__":
    sys.exit(main())
