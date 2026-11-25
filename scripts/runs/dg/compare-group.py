#!/usr/bin/env python3
"""
scripts/runs/dg/compare-group.py — one report per re-run ATC group: the previous run vs this one.

    python scripts/runs/dg/compare-group.py dg-C09A knowledgebase/_snapshots/dg-C09A-<stamp>

Reads what rerun-all-compare.sh saved BEFORE the group re-ran — the run record
(record_before.json), the previous scholar log (scholar-<label>.prev.log) and the stage
caches / models / reviews of every drug (drugs/…) — and compares them with the run record,
log and knowledgebase after. Writes <snapshot>/COMPARE.md and prints it.

The point is a page a person can read per group without opening either log: what got
slower or faster, which issue counters moved, which papers changed verdict at which stage
(evaluation.diff_stages), and how the review verdicts shifted — so that improvements can be argued
from the corpus, not from one drug.
"""
from __future__ import annotations

import collections
import json
import re
import subprocess
import sys
from pathlib import Path

import yaml

REPO = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(REPO))
from pharmacolib import paths  # noqa: E402


def _load_json(p: Path) -> dict:
    try:
        return json.loads(p.read_text(encoding="utf-8"))
    except Exception:
        return {}


def _load_yaml(p: Path) -> dict:
    try:
        return yaml.safe_load(p.read_text(encoding="utf-8")) or {}
    except Exception:
        return {}


def _issues(log_text: str) -> dict:
    """The last 'ISSUES: k=v k=v' line of a log, as a dict."""
    out = {}
    for line in log_text.splitlines():
        if "ISSUES:" in line:
            out = {k: int(v) for k, v in re.findall(r"(\w+)=(\d+)", line.split("ISSUES:", 1)[1])}
    return out


def _last_run_segment(log_text: str) -> str:
    """run_logged appends a '===== <date>' banner per run; keep the last run only."""
    parts = re.split(r"(?m)^===== .*=====\s*$", log_text)
    # The last banner may be an engineer/reviewer pass appended to the same log (dg-A11C
    # carries one); the segment wanted is the last SCHOLAR run.
    scholar = [p for p in parts if "[scholar_agent]" in p or "[scholarv2" in p]
    return (scholar or parts or [log_text])[-1]


def _log_stats(seg: str) -> dict:
    """Counts a reader would otherwise grep for."""
    st = collections.Counter()
    st["screen_relevant"] = len(re.findall(r"^\[screen\] .*? relevant —", seg, re.M))
    st["screen_irrelevant"] = len(re.findall(r"^\[screen\] .*? irrelevant —", seg, re.M))
    st["transcribe_started"] = len(re.findall(r"\[scholarv2 transcribe\] .*: starting", seg))
    st["interpret_extracted"] = len(re.findall(r"\[scholarv2 interpret\] .*status=extracted", seg))
    st["interpret_route_to_review"] = len(re.findall(r"\[scholarv2 interpret\] .*status=route_to_review", seg))
    st["validate_rejected"] = len(re.findall(r"\[scholarv2 validate\] .*: rejected", seg))
    st["validate_extracted"] = len(re.findall(r"\[scholarv2 validate\] .*: extracted", seg))
    st["tracebacks"] = len(re.findall(r"^Traceback", seg, re.M))
    st["host_unreachable"] = len(re.findall(r"unreachable|waiting for host", seg))
    st["ollama_errors"] = len(re.findall(r"(?i)ollama.*(error|timeout)", seg))
    st["pdf_grobid_fallback"] = len(re.findall(r"grobid.*fall(ing)? ?back|pdfplumber", seg, re.I))
    return dict(st)


def _review_tally(root: Path, drug_dirs: list[Path]) -> tuple[collections.Counter, dict]:
    """Reviewer verdicts per drug under *root* (a snapshot or the live KB)."""
    tally = collections.Counter()
    per_drug = {}
    for d in drug_dirs:
        r = root / d.parent.name / d.name / "papers" / "_reviewv2.yaml" if root != REPO / "knowledgebase" \
            else d / "papers" / "_reviewv2.yaml"
        c = collections.Counter()
        for k, v in _load_yaml(r).items():
            c[str(((v or {}).get("review") or {}).get("final_status"))] += 1
        tally.update(c)
        per_drug[d.name] = dict(c)
    return tally, per_drug


def _fmt_counter(c: dict) -> str:
    return "  ".join(f"{k}={v}" for k, v in sorted(c.items())) or "—"


def _delta_table(before: dict, after: dict, title: str) -> list[str]:
    keys = sorted(set(before) | set(after))
    L = [f"### {title}", "", "| key | before | after | Δ |", "|---|---|---|---|"]
    for k in keys:
        b, a = before.get(k, 0), after.get(k, 0)
        try:
            d = a - b
            ds = f"{d:+}" if d else "0"
        except TypeError:
            ds = ""
        L.append(f"| {k} | {b} | {a} | {ds} |")
    return L + [""]


def main() -> int:
    label, snap = sys.argv[1], Path(sys.argv[2])
    drug_dirs = [d for d in paths.resolve_source_dirs(label) if d is not None]
    rec_before = _load_json(snap / "record_before.json")
    rec_after = _load_json(REPO / "data" / "runs" / f"{label}.json")
    log_before = (snap / f"scholar-{label}.prev.log").read_text(encoding="utf-8", errors="replace") \
        if (snap / f"scholar-{label}.prev.log").is_file() else ""
    log_after_path = REPO / "logs" / f"scholar-{label}.log"
    log_after = _last_run_segment(log_after_path.read_text(encoding="utf-8", errors="replace")) \
        if log_after_path.is_file() else ""
    seg_before = _last_run_segment(log_before)

    L = [f"# {label} — previous run vs re-run", "",
         f"snapshot: `{snap.relative_to(REPO) if snap.is_relative_to(REPO) else snap}`  ·  "
         f"drugs: {len(drug_dirs)}  ·  "
         f"code before/after: `{(snap / 'CODE_COMMIT_BEFORE').read_text().strip() if (snap / 'CODE_COMMIT_BEFORE').is_file() else '?'}` → "
         f"`{(snap / 'CODE_COMMIT_AFTER').read_text().strip() if (snap / 'CODE_COMMIT_AFTER').is_file() else '?'}`", ""]

    # run record
    def _rec_row(r):
        tot = r.get("totals") or {}
        tk = r.get("tokens") or {}
        return {"elapsed_h": r.get("elapsed_h"), "drugs": r.get("drugs"), "processed": r.get("processed"),
                "host": (r.get("host") or "").replace("http://", ""), "model": r.get("model"),
                "status": r.get("status"), "llm_calls": tk.get("calls"), "tokens_in": tk.get("in"),
                "tokens_out": tk.get("out"),
                **{f"{dom}_{k}": v for dom, c in tot.items() for k, v in (c or {}).items()}}
    L += ["## Run record", "", "| field | before | after |", "|---|---|---|"]
    rb, ra = _rec_row(rec_before), _rec_row(rec_after)
    for k in sorted(set(rb) | set(ra)):
        L.append(f"| {k} | {rb.get(k, '')} | {ra.get(k, '')} |")
    L.append("")

    # issues + log stats
    L += _delta_table(_issues(seg_before), _issues(log_after), "ISSUES counters (last line of each log)")
    L += _delta_table(_log_stats(seg_before), _log_stats(log_after), "Log signals (grep counts, last run of each log)")

    # review verdicts
    tb, pb = _review_tally(snap, drug_dirs)
    ta, pa = _review_tally(REPO / "knowledgebase", drug_dirs)
    L += _delta_table(tb, ta, "Reviewer verdicts (popPK records)")
    L += ["### Verdicts per drug", "", "| drug | before | after |", "|---|---|---|"]
    for d in drug_dirs:
        L.append(f"| {d.name} | {_fmt_counter(pb.get(d.name, {}))} | {_fmt_counter(pa.get(d.name, {}))} |")
    L.append("")

    # stage diff
    L += ["## Stage decisions that changed (evaluation.diff_stages)", "", "```"]
    try:
        out = subprocess.run([sys.executable, "-m", "pharmacolib.evaluation.diff_stages",
                              "--a", str(snap), "--b", str(REPO / "knowledgebase")],
                             capture_output=True, text=True, cwd=REPO, timeout=600)
        L.append((out.stdout or "").strip() or "(no output)")
        if out.stderr.strip():
            L += ["", "stderr:", out.stderr.strip()[-2000:]]
    except Exception as e:  # noqa: BLE001
        L.append(f"diff_stages failed: {e}")
    L += ["```", ""]

    # tracebacks / errors worth a look
    errs = [ln for ln in log_after.splitlines()
            if re.search(r"Traceback|FAILED|ERROR|Error:", ln) and "tokens" not in ln][:40]
    if errs:
        L += ["## Error lines in the new log (first 40)", "", "```", *[e[:200] for e in errs], "```", ""]

    text = "\n".join(L)
    (snap / "COMPARE.md").write_text(text, encoding="utf-8")
    print(text)
    return 0


if __name__ == "__main__":
    sys.exit(main())
