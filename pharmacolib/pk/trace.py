#!/usr/bin/env python3
"""
pk/trace.py — what a run spent its time and tokens on, per drug and per stage.

Inspired by the `agent-improvements` branch's LangGraph `--trace` renderer, which drew one bar
per graph node. Master has no graph to instrument, but it has the same information in a better
place: `scholar_agent._timed` already wraps every phase and `pk.agent.token_context` already
attributes every LLM call to a stage. Until now both were spent on one printed line per drug
and a total at the end of a run — enough to notice that a run was slow, never enough to say
which stage of which drug it was.

An event is appended as soon as a stage finishes, so a run that is killed still leaves a
readable trace of everything before the kill. The renderer is plain HTML with inline SVG: no
dependency, no network, and byte-identical output for the same events.

    python -m pharmacolib.pk.trace dg-N06A-1              # → data/runs/traces/*.html
    python -m pharmacolib.pk.trace dph --top 15

Recording is opt-out (`PK_TRACE=0`) and costs one appended JSON line per stage.
"""
from __future__ import annotations

import argparse
import html
import json
import os
import time
from datetime import datetime, timezone
from pathlib import Path

TRACE_DIR = Path("data/runs/traces")

_state: dict = {"label": None, "drug": None, "path": None}


def enabled() -> bool:
    return os.environ.get("PK_TRACE", "1").strip().lower() not in {"0", "false", "no", "off"}


def configure(label: str | None, *, out_dir: Path | None = None) -> None:
    """Start (or continue) the trace for a run label. A run with no label is not traced —
    a stray file named after a drug would be indistinguishable from a real run's."""
    if not label or not enabled():
        _state.update(label=None, path=None)
        return
    d = Path(out_dir) if out_dir else TRACE_DIR
    d.mkdir(parents=True, exist_ok=True)
    _state.update(label=label, path=d / f"{label}.jsonl")


def drug(name: str | None) -> None:
    """Every event until the next call belongs to this drug."""
    _state["drug"] = name


def record(stage: str, seconds: float, **meta) -> None:
    """One finished stage. Never raises: a trace must not be able to fail a run."""
    path = _state.get("path")
    if not path:
        return
    event = {"t": datetime.now(timezone.utc).isoformat(timespec="seconds"),
             "drug": _state.get("drug"), "stage": stage, "seconds": round(float(seconds), 3)}
    event.update({k: v for k, v in meta.items() if v not in (None, "", {}, [])})
    try:
        with open(path, "a", encoding="utf-8") as f:
            f.write(json.dumps(event, sort_keys=True, default=str) + "\n")
    except OSError:
        pass


class stage:                                                      # noqa: N801 — used as `with`
    """`with trace.stage('interpret', drug='ibuprofen'):` — times the block and records it."""

    def __init__(self, name: str, **meta):
        self.name, self.meta, self.t0 = name, meta, 0.0

    def __enter__(self):
        self.t0 = time.monotonic()
        return self

    def __exit__(self, exc_type, exc, tb):
        self.meta.setdefault("failed", bool(exc_type) or None)
        record(self.name, time.monotonic() - self.t0, **self.meta)
        return False


# ── reading and rendering ────────────────────────────────────────────────────────
def load(label: str, *, out_dir: Path | None = None) -> list[dict]:
    p = (Path(out_dir) if out_dir else TRACE_DIR) / f"{label}.jsonl"
    if not p.is_file():
        return []
    events = []
    for line in p.read_text(encoding="utf-8").splitlines():
        line = line.strip()
        if not line:
            continue
        try:
            events.append(json.loads(line))
        except json.JSONDecodeError:
            continue                        # a half-written last line after a kill
    return events


def summarise(events: list[dict]) -> dict:
    """Totals per stage and per drug, and the slowest single stages."""
    by_stage: dict = {}
    by_drug: dict = {}
    for e in events:
        s = str(e.get("stage") or "?")
        d = str(e.get("drug") or "—")
        sec = float(e.get("seconds") or 0.0)
        a = by_stage.setdefault(s, {"seconds": 0.0, "n": 0})
        a["seconds"] += sec
        a["n"] += 1
        b = by_drug.setdefault(d, {"seconds": 0.0, "n": 0})
        b["seconds"] += sec
        b["n"] += 1
    return {"total_seconds": round(sum(e.get("seconds") or 0.0 for e in events), 1),
            "events": len(events),
            "by_stage": dict(sorted(by_stage.items(), key=lambda kv: -kv[1]["seconds"])),
            "by_drug": dict(sorted(by_drug.items(), key=lambda kv: -kv[1]["seconds"])),
            "slowest": sorted(events, key=lambda e: -(e.get("seconds") or 0.0))[:20]}


def _hms(sec: float) -> str:
    sec = int(round(sec))
    h, m, s = sec // 3600, (sec % 3600) // 60, sec % 60
    return f"{h}:{m:02d}:{s:02d}" if h else f"{m}:{s:02d}"


def _bars(rows: list[tuple[str, float, int]], width: int = 720) -> str:
    """A horizontal bar per row, as inline SVG — no chart library, no fonts to load."""
    if not rows:
        return "<p class='muted'>nothing recorded</p>"
    top = max(r[1] for r in rows) or 1.0
    bar_h, gap = 22, 6
    height = len(rows) * (bar_h + gap)
    out = [f"<svg viewBox='0 0 {width} {height}' role='img' width='100%' height='{height}'>"]
    for i, (label, seconds, n) in enumerate(rows):
        y = i * (bar_h + gap)
        w = max(2.0, (seconds / top) * (width - 250))
        out.append(f"<rect x='150' y='{y}' width='{w:.1f}' height='{bar_h}' rx='3' "
                   f"class='bar'></rect>")
        out.append(f"<text x='144' y='{y + 15}' text-anchor='end' class='lab'>"
                   f"{html.escape(label)}</text>")
        out.append(f"<text x='{150 + w + 8:.1f}' y='{y + 15}' class='val'>"
                   f"{_hms(seconds)}  ({n}×)</text>")
    out.append("</svg>")
    return "".join(out)


def render(label: str, events: list[dict], *, top: int = 20) -> str:
    s = summarise(events)
    stage_rows = [(k, v["seconds"], v["n"]) for k, v in list(s["by_stage"].items())[:top]]
    drug_rows = [(k, v["seconds"], v["n"]) for k, v in list(s["by_drug"].items())[:top]]
    slow = "".join(
        f"<tr><td>{html.escape(str(e.get('drug') or '—'))}</td>"
        f"<td>{html.escape(str(e.get('stage') or '?'))}</td>"
        f"<td class='n'>{_hms(e.get('seconds') or 0)}</td>"
        f"<td class='muted'>{html.escape(str(e.get('t') or ''))}</td></tr>"
        for e in s["slowest"][:top])
    return f"""<!doctype html>
<html lang="en"><head><meta charset="utf-8">
<title>{html.escape(label)} — run trace</title>
<style>
  :root {{ --ink:#111827; --muted:#6b7280; --line:#e5e7eb; --bar:#0074d9; --bg:#fff; }}
  @media (prefers-color-scheme: dark) {{
    :root:not([data-theme="light"]) {{ --ink:#e5e7eb; --muted:#9ca3af; --line:#374151;
                                       --bar:#3b9dff; --bg:#0b1020; }} }}
  body {{ background:var(--bg); color:var(--ink); margin:0 auto; padding:24px 16px;
          max-width:900px; font:14px/1.5 ui-sans-serif,system-ui,-apple-system,sans-serif; }}
  h1 {{ font-size:20px; margin:0 0 4px; }} h2 {{ font-size:15px; margin:28px 0 8px; }}
  .muted {{ color:var(--muted); }}
  .bar {{ fill:var(--bar); }} .lab {{ fill:var(--ink); font-size:12px; }}
  .val {{ fill:var(--muted); font-size:12px; }}
  table {{ border-collapse:collapse; width:100%; font-size:13px; }}
  th,td {{ text-align:left; padding:5px 8px; border-bottom:1px solid var(--line); }}
  td.n {{ text-align:right; font-variant-numeric:tabular-nums; }}
</style></head><body>
<h1>{html.escape(label)} — run trace</h1>
<p class="muted">{s['events']} stage event(s), {_hms(s['total_seconds'])} of recorded stage
time. Wall-clock is longer: only instrumented stages are here.</p>
<h2>time by stage</h2>{_bars(stage_rows)}
<h2>time by drug</h2>{_bars(drug_rows)}
<h2>slowest single stages</h2>
<table><thead><tr><th>drug</th><th>stage</th><th>time</th><th>finished</th></tr></thead>
<tbody>{slow}</tbody></table>
</body></html>
"""


def write_report(label: str, *, out_dir: Path | None = None, top: int = 20) -> Path | None:
    events = load(label, out_dir=out_dir)
    if not events:
        return None
    d = Path(out_dir) if out_dir else TRACE_DIR
    d.mkdir(parents=True, exist_ok=True)
    p = d / f"{label}.html"
    body = render(label, events, top=top)
    if not p.is_file() or p.read_text(encoding="utf-8") != body:
        p.write_text(body, encoding="utf-8")            # deterministic: same events, same file
    (d / f"{label}.summary.json").write_text(
        json.dumps(summarise(events), indent=1, sort_keys=True, default=str) + "\n",
        encoding="utf-8")
    return p


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("label")
    ap.add_argument("--top", type=int, default=20)
    ap.add_argument("--out-dir", type=Path, default=TRACE_DIR)
    a = ap.parse_args()
    events = load(a.label, out_dir=a.out_dir)
    if not events:
        print(f"[trace] no events for {a.label} in {a.out_dir}")
        return 1
    s = summarise(events)
    print(f"[trace] {a.label}: {s['events']} event(s), {_hms(s['total_seconds'])} of stage time")
    for k, v in list(s["by_stage"].items())[:a.top]:
        print(f"  {k:<18} {_hms(v['seconds']):>8}  ({v['n']}×)")
    p = write_report(a.label, out_dir=a.out_dir, top=a.top)
    print(f"[trace] wrote {p}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
