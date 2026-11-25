"""Re-run the scholar on e-INFRA CZ for closed papers an earlier run read through a public LLM
service (OpenAI, ollama.com). ONE slot per process: run SHARDS processes for SHARDS slots (max 4).

For each drug of the work list ({drug: {"full": [stems], "abs": [stems]}}), per paper:
  1. the title/abstract triage is re-scored (pk.screen.triage_abstracts, force) — its cache entry
     names the model, and the old entry was written by the public service;
  2. `pk.scholar_agent DRUG --paper STEM --backend einfracz --model qwen3.8-27b --force
     --force-screen` re-runs relevance, screen, locate, transcribe, interpret and validate for
     PK, PD and PGx on that paper alone, and the second reader (gpt-oss-120b, also e-INFRA).
Resumable: finished (drug, stem) pairs are appended to --done and skipped on the next start.

    python scripts/runs/closed-rerun.py --todo todo.json --scope full --shard 0 --shards 4 --done logs/closed-rerun-done-0.txt
"""
import argparse
import json
import subprocess
import sys
import time
from pathlib import Path

import yaml

from pharmacolib import paths

ap = argparse.ArgumentParser()
ap.add_argument("--todo", required=True)
ap.add_argument("--scope", choices=("full", "abs", "both"), default="full")
ap.add_argument("--shard", type=int, default=0)
ap.add_argument("--shards", type=int, default=4)
ap.add_argument("--done", required=True)
ap.add_argument("--model", default="qwen3.8-27b")
ap.add_argument("--timeout", type=int, default=1200, help="seconds per paper")
ap.add_argument("--dry-run", action="store_true")
a = ap.parse_args()

todo = json.load(open(a.todo, encoding="utf-8"))
scopes = ("full", "abs") if a.scope == "both" else (a.scope,)
work = {d: [s for sc in scopes for s in v[sc]] for d, v in todo.items()}
work = {d: s for d, s in work.items() if s}
load = [0] * a.shards
mine = []
for d in sorted(work, key=lambda d: -len(work[d])):          # greedy: biggest drug to the lightest shard
    i = load.index(min(load))
    load[i] += len(work[d])
    if i == a.shard:
        mine.append(d)
mine.sort()
done = set(Path(a.done).read_text().split("\n")) if Path(a.done).is_file() else set()
print(f"[closed-rerun] shard {a.shard}/{a.shards} scope {a.scope}: {len(mine)} drug(s), {load[a.shard]} paper(s), "
      f"{len(done)} already done", flush=True)


def articles(drug_dir: Path, stems: list) -> list:
    out = []
    for s in stems:
        try:
            m = yaml.safe_load((drug_dir / "papers" / f"{s}_metadata.yaml").read_text(encoding="utf-8")) or {}
        except Exception:
            continue
        if m.get("pmid") or m.get("doi"):
            out.append({"title": m.get("title"), "abstract": m.get("abstract"),
                        "pmid": m.get("pmid"), "doi": m.get("doi")})
    return out


t0 = time.time()
n = 0
for drug in mine:
    d = paths.find_drug_dir(f"drug_{drug}")
    stems = [s for s in work[drug] if f"{drug}/{s}" not in done]
    if not stems or d is None:
        continue
    print(f"[closed-rerun] === {drug}: {len(stems)} paper(s) ===", flush=True)
    if not a.dry_run:
        try:
            from pharmacolib.pk import screen
            screen.triage_abstracts(drug, articles(d, stems), backend="einfracz", model=a.model, force=True)
        except Exception as e:                                  # triage only gates paging; carry on
            print(f"[closed-rerun] {drug}: triage failed ({type(e).__name__}: {e})", flush=True)
    for s in stems:
        n += 1
        print(f"[closed-rerun] [{n}] {drug}/{s}  ({(time.time() - t0) / 60:.0f} min)", flush=True)
        if a.dry_run:
            continue
        cmd = [sys.executable, "-m", "pharmacolib.pk.scholar_agent", drug, "--paper", s,
               "--backend", "einfracz", "--model", a.model, "--force", "--force-screen"]
        try:
            r = subprocess.run(cmd, timeout=a.timeout)
            ok = r.returncode == 0
        except subprocess.TimeoutExpired:
            ok = False
            print(f"[closed-rerun] {drug}/{s}: TIMEOUT after {a.timeout}s", flush=True)
        if ok:
            with open(a.done, "a", encoding="utf-8") as fh:
                fh.write(f"{drug}/{s}\n")
        else:
            print(f"[closed-rerun] {drug}/{s}: FAILED", flush=True)
print(f"[closed-rerun] DONE shard {a.shard} in {(time.time() - t0) / 3600:.1f} h", flush=True)
