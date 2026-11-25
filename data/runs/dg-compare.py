"""popPK / PD / PGx extracted per dg group: the current --force pass vs the previous run.

Baseline = the run record committed in git (data/runs/dg-*.json at HEAD — the previous run);
current = the working-tree record of every group the current pass has FINISHED (started after
PASS_START). Prints per-group deltas and the totals.
    python data/runs/dg-compare.py [--all]
"""
import json, subprocess, sys
from pathlib import Path

PASS_START = "2026-10-03T22:00"
D = ("popPK", "PD", "PGx")


def ext(rec):
    t = rec.get("totals") or {}
    return {k: int((t.get(k) or {}).get("extracted") or 0) for k in D}


rows, tb, ta, n = [], {k: 0 for k in D}, {k: 0 for k in D}, 0
for f in sorted(Path("data/runs").glob("dg-*.json")):
    try:
        cur = json.loads(f.read_text())
    except ValueError:
        continue
    if str(cur.get("started_at") or "") < PASS_START or cur.get("status") != "finished":
        continue
    try:
        old = json.loads(subprocess.run(["git", "show", f"HEAD:{f}"], capture_output=True,
                                        text=True, check=True).stdout)
    except (subprocess.CalledProcessError, ValueError):
        old = {}
    b, a = ext(old), ext(cur)
    n += 1
    for k in D:
        tb[k] += b[k]; ta[k] += a[k]
    rows.append((cur.get("label"), cur.get("drugs"), b, a, old.get("finished_at", "—")[:10]))

print(f"{n} group(s) re-run in this pass (finished)")
print(f"{'group':<14}{'drugs':>6}  " + "  ".join(f"{k:>14}" for k in D) + "   previous run")
for lab, nd, b, a, prev in rows:
    if "--all" in sys.argv or any(a[k] != b[k] for k in D):
        print(f"{lab:<14}{nd or 0:>6}  " + "  ".join(f"{b[k]:>5}→{a[k]:<5}({a[k]-b[k]:+d})" for k in D) + f"   {prev}")
print("TOTAL" + " " * 15 + "  ".join(f"{tb[k]:>5}→{ta[k]:<5}({ta[k]-tb[k]:+d})" for k in D))
