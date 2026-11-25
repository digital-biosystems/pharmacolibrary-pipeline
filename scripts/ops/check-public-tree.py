#!/usr/bin/env python3
"""Check tracked working-tree files (or staged Git contents with --staged)."""
from __future__ import annotations

import argparse
import json
import re
from pathlib import Path
import subprocess
import sys

ROOT = Path(__file__).resolve().parents[2]
# Parsed papers, supplements, figures, publisher files and stage caches built from papers: third-party
# content (or derived from it) that belongs in the knowledgebase, not in the tracked tree.
FIXTURE_PAPER = re.compile(r"_extracted\.|_table_\d|_supplement|\.(?:docx|xlsx|pdf|gif|jpe?g)$|"
                           r"/drugbank\.(?:xml|yaml)$|/_(?:screen|locate|transcribe)(?:v2|pd|pgx)\.yaml$")
sys.path.insert(0, str(ROOT))

from pharmacolib.publication_safety import PRIVATE_HOST, PRIVATE_PATH, SECRET


def git(*args: str) -> bytes:
    return subprocess.check_output(["git", "-C", str(ROOT), *args])


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--staged", action="store_true", help="scan changes staged for the next commit")
    args = parser.parse_args()
    names = (git("diff", "--cached", "--name-only", "--diff-filter=ACMRT", "-z") if args.staged
             else git("ls-files", "-z")).decode().split("\0")
    problems = 0
    for name in filter(None, names):
        path = ROOT / name
        if not args.staged and not path.exists():
            continue
        if PRIVATE_HOST.search(name) or SECRET.search(name):
            print("A tracked filename contains a private identifier (not printed)")
            problems += 1
            continue
        if name.startswith(("test/", "data/truth/")) and FIXTURE_PAPER.search(name):
            print(f"{name}: paper content must not be tracked in test/ (build it with "
                  f"pharmacolib/evaluation/build_test_kb.py into the knowledgebase)")
            problems += 1
            continue
        if (".ipynb_checkpoints" in path.parts or name.startswith(".config/pharmacolibrary/")
                or name.startswith("data/runs/.runtime/")):
            print(f"{name}: private or generated file must not be tracked")
            problems += 1
            continue
        raw = git("show", f":{name}") if args.staged else path.read_bytes()
        text = raw.decode("utf-8", errors="replace")
        for pattern, message in ((PRIVATE_HOST, "private endpoint"), (PRIVATE_PATH, "machine-local path"),
                                 (SECRET, "potential credential")):
            hit = pattern.search(text)
            if hit:
                print(f"{name}:{text.count(chr(10), 0, hit.start()) + 1}: {message} (value omitted)")
                problems += 1
        if path.suffix == ".ipynb":
            cells = json.loads(text)["cells"]
            if any(c.get("outputs") or c.get("execution_count") is not None for c in cells):
                print(f"{name}: clear notebook outputs and execution counts")
                problems += 1
    if problems:
        return 1
    print("Tracked tree passed the endpoint, credential-pattern and notebook-output checks.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
