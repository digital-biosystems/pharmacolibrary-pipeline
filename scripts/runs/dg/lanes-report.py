#!/usr/bin/env python3
"""
scripts/runs/dg/lanes-report.py — one status block for every dg lane (queue log + run records).

    python scripts/runs/dg/lanes-report.py            # window: the last 2 hours
    python scripts/runs/dg/lanes-report.py --hours 6

Per lane (a queue log dg-queue*.log): alive or dead, groups finished / failed in the window,
running groups with drug progress and error lines, and the popPK / PD / PGx records the groups
finished in the window produced (extracted / rejected / other, from each run record's totals).
Then the ddd benchmark, local and share free space.
"""
from __future__ import annotations

import argparse
import datetime as dt
import json
import os
import re
import shutil
import subprocess
from collections import Counter
from pathlib import Path

UTC = dt.timezone.utc
# lane: (queue log, the model its groups run) — a run record names its model, so a group
# belongs to the lane whose model ran it, whichever queue log mentions it
LANES = {"main": ("logs/dg-queue.log", "qwen3.8:27b-mtp-q8_0"), "cloud": ("logs/dg-queue-cloud.log", "glm-5.3-flash"),
         "openai": ("logs/dg-queue-openai.log", "gpt-6-luna"), "einfracz": ("logs/dg-queue-einfracz.log", "qwen3.8-27b")}
ERR = re.compile(r"Traceback|PermissionError|Operation not permitted|OSError")


def P(s):
    if not s:
        return None
    x = dt.datetime.fromisoformat(s)
    return x if x.tzinfo else x.replace(tzinfo=UTC)


def alive(pid_file: Path) -> bool:
    try:
        os.kill(int(pid_file.read_text().strip()), 0)
        return True
    except (OSError, ValueError):
        return False


def section(log: Path) -> str:
    t = log.read_text(errors="ignore") if log.exists() else ""
    return t[t.rfind("\n===== "):]


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--hours", type=float, default=2.0)
    a = ap.parse_args()
    now = dt.datetime.now(UTC)
    since = now - dt.timedelta(hours=a.hours)
    print(f"{now:%Y-%m-%d %H:%M} UTC — window {a.hours:g} h")
    records = []
    for f in Path("data/runs").glob("dg-*.json"):
        try:
            records.append((f.stem, json.loads(f.read_text())))
        except (OSError, json.JSONDecodeError):
            pass
    for lane, (qlog, model) in LANES.items():
        q = Path(qlog)
        if not q.exists():
            continue
        done = failed = 0
        totals: dict = {}
        running = []
        for g, r in sorted(records):
            if r.get("model") != model:
                continue
            fi, st = P(r.get("finished_at")), r.get("status")
            if st == "running" and alive(Path(f"logs/scholar-{g}.log.pid")):
                sec = section(Path(f"logs/scholar-{g}.log"))
                k = re.findall(r"=== \[(\d+)/(\d+)\] scholar_agent (\S+)", sec)
                running.append(f"{g} {k[-1][0]}/{k[-1][1]} {k[-1][2]}" if k else f"{g} (preparing)")
                errs = len(ERR.findall(sec))
                if errs:
                    running[-1] += f" errs={errs}"
            elif fi and fi >= since:
                if st == "finished":
                    done += 1
                    for dom, c in (r.get("totals") or {}).items():
                        totals.setdefault(dom, Counter()).update(c)
                else:
                    failed += 1
        # groups started but not yet registered (download/prefetch before the run record)
        text = q.read_text(errors="ignore")
        for g in sorted(set(re.findall(r"starting (dg-\S+)", text))):
            if alive(Path(f"logs/scholar-{g}.log.pid")) and not any(g in x for x in running):
                r = dict(records).get(g, {})
                if r.get("status") != "running" or r.get("model") != model:
                    running.append(f"{g} (preparing)")
        print(f"\n{lane:9} {'alive' if alive(Path(qlog + '.pid')) else 'DEAD '}  done {done}  failed/interrupted {failed}")
        print("   running: " + ("; ".join(running) or "—"))
        if totals:
            print("   records (extracted/rejected/other): " + "  ".join(
                f"{d} {c['extracted']}/{c['rejected']}/{c['other']}" for d, c in sorted(totals.items())))
    b = Path("logs/ddd-benchmark-einfracz-qwen3.8-flash-next.log")
    if b.exists():
        t = b.read_text(errors="ignore")
        k = re.findall(r"=== \[(\d)/7\] benchmark (\S+)", t)
        state = "alive" if alive(Path(str(b) + ".pid")) else "finished/stopped"
        print(f"\nbenchmark einfracz qwen3.8-flash-next: {state}, {('drug ' + k[-1][0] + '/7 ' + k[-1][1]) if k else '—'}")
    mounts = [("local /", "/")] + [(m, m) for m in os.environ.get("LANES_EXTRA_MOUNTS", "").split(os.pathsep) if m]
    for label, path in mounts:
        u = shutil.disk_usage(path)
        print(f"{label:14} free {u.free / 1e9:6.1f} GB of {u.total / 1e9:6.1f} GB")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
