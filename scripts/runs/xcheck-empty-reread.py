"""Re-read the records whose every second reader answered nothing (pk.xcheck_empty) with a
new reader on e-INFRA CZ: glm-5.3-flash, or qwen3.8-27b where the primary itself was a glm
model. ONE slot: drugs and calls run one after another. Resumes from --start-from.

    python scripts/runs/xcheck-empty-reread.py --drugs-from logs/xcheck-empty-dry.log [--drug X]
"""
import argparse
import re
import sys
import time

from pharmacolib import paths
from pharmacolib.pk import crosscheck as xc
from pharmacolib.pk import xcheck_empty as xe
from pharmacolib.pk import scholarv2 as v2

ap = argparse.ArgumentParser()
ap.add_argument("--drugs-from", help="an xcheck_empty log: the drugs with empty readings")
ap.add_argument("--drug", default=None)
ap.add_argument("--start-from", default=None)
ap.add_argument("--glm", default="glm-5.3-flash")
ap.add_argument("--qwen", default="qwen3.8-27b")
a = ap.parse_args()

if a.drug:
    todo = {a.drug: None}
else:
    todo = {}
    for line in open(a.drugs_from, encoding="utf-8"):
        m = re.match(r"\[xcheck_empty\] (\S+): (.*)", line)
        if m:
            todo[m.group(1)] = {d: int(n) for d, n in re.findall(r"(pk|pd|pgx) (\d+) empty", m.group(2))
                                if int(n)}
names = sorted(todo)
if a.start_from and a.start_from in names:
    names = names[names.index(a.start_from):]
print(f"[reread] {len(names)} drug(s)", flush=True)
t0 = time.time()
for i, name in enumerate(names, 1):
    d = paths.find_drug_dir(name)
    if d is None:
        continue
    print(f"[reread] === [{i}/{len(names)}] {name} ===", flush=True)
    for domain in (todo[name] or {"pk": 1, "pd": 1, "pgx": 1}):
        icache = xe.FILES[domain][0]
        interp = xe._load(d / "papers" / icache)
        keys = xe.empty_keys(d / "papers", domain, interp)
        if not keys:
            continue
        primary = xc._primary_model_of({k: interp[k] for k in keys}, v2.DEFAULT_PRIMARY_MODEL)
        reader = a.qwen if "glm" in primary.lower() else a.glm
        print(f"[reread] {name} {domain}: {len(keys)} record(s), primary {primary} → {reader}",
              flush=True)
        try:
            xc.crosscheck_drug(name, domains=(domain,), backend="einfracz", model=primary,
                               secondary_model=reader, only_empty=True)
        except Exception as e:                 # one drug must not end the run
            print(f"[reread] {name} {domain}: FAILED ({type(e).__name__}: {e})", flush=True)
    xe.repair_drug(d, write=True)              # what is still empty stays 'unchecked'
print(f"[reread] DONE in {(time.time() - t0) / 3600:.1f} h", flush=True)
