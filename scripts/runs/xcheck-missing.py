"""Cross-check the records that have no second reading, with the other model family on e-INFRA CZ.

secondary_for picks the reader: gpt-oss-120b for a qwen/glm/OpenAI primary, qwen3.8-27b for a
gpt-oss primary. The work list is built by the scan in the file given with --todo
({drug: {domain: [interpret keys]}}); this script takes shard SHARD of SHARDS (drugs dealt out
by record count so the shards are even). One process = one e-INFRA slot (max 4).

    python scripts/runs/xcheck-missing.py --todo todo.json --shard 0 --shards 4 [--drug X] [--dry-run]
"""
import argparse
import json
import sys
import time
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))

from pharmacolib.pk import crosscheck as xc  # noqa: E402

ap = argparse.ArgumentParser()
ap.add_argument("--todo", required=True)
ap.add_argument("--shard", type=int, default=0)
ap.add_argument("--shards", type=int, default=4)
ap.add_argument("--drug", default=None)
ap.add_argument("--dry-run", action="store_true")
ap.add_argument("--force", action="store_true", help="re-read papers already cross-checked")
ap.add_argument("--secondary-model", default=None, help="the reader (default: the other family from the primary)")
a = ap.parse_args()

todo = json.load(open(a.todo, encoding="utf-8"))
size = {n: sum(len(k) for k in d.values()) for n, d in todo.items()}
load = [0] * a.shards
mine = []
for n in sorted(size, key=lambda n: -size[n]):      # greedy: biggest drug to the lightest shard
    i = load.index(min(load))
    load[i] += size[n]
    if i == a.shard:
        mine.append(n)
if a.drug:
    mine = [n for n in mine if n == a.drug]
mine.sort()
print(f"[xcheck-missing] shard {a.shard}/{a.shards}: {len(mine)} drug(s), {load[a.shard]} record(s)", flush=True)
t0 = time.time()
for i, name in enumerate(mine, 1):
    for dom, keys in todo[name].items():
        print(f"[xcheck-missing] [{i}/{len(mine)}] {name} {dom}: {len(keys)} record(s)", flush=True)
        if a.dry_run:
            continue
        try:
            xc.crosscheck_drug(name, domains=(dom,), backend="einfracz", only_keys=set(keys), force=a.force,
                             secondary_model=a.secondary_model)
        except Exception as e:                       # one drug must not end the shard
            print(f"[xcheck-missing] {name} {dom}: FAILED ({type(e).__name__}: {e})", flush=True)
print(f"[xcheck-missing] DONE shard {a.shard} in {(time.time() - t0) / 3600:.1f} h", flush=True)
