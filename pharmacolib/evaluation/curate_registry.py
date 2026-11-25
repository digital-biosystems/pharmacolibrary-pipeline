#!/usr/bin/env python3
"""Small helpers for the automated curation workflow (used by scripts/eval/addcurate.sh).

  register <drug> <stem>        add drug/stem to data/truth/curated.yaml (idempotent)
  has-extraction <drug> <stem>  exit 0 if the test KB already has an interpret entry for {stem}
                                (or a per-population {stem}::* split), else exit 1
  show-keys <drug> <stem>       print the _interpretv2 keys for {stem} (population reconciliation)
"""
from __future__ import annotations

import os
import sys
from pathlib import Path

import yaml

REPO = Path(__file__).resolve().parents[2]
REGISTRY = REPO / "data" / "truth" / "curated.yaml"
sys.path.insert(0, str(REPO))

from pharmacolib import paths                          # noqa: E402
os.environ.setdefault("PHARMACOLIB_KB_ROOT", str(paths.regression_kb_root()))   # the frozen test KB
from pharmacolib.pk import scholarv2 as v2             # noqa: E402
from pharmacolib.pk.agent import slugify               # noqa: E402


def _registry() -> dict:
    return (yaml.safe_load(REGISTRY.read_text(encoding="utf-8")) or {}) if REGISTRY.is_file() else {}


def _interpret(drug: str) -> dict:
    d = paths.find_drug_dir(slugify(drug))
    p = (d / "papers" / v2.INTERPRET_FILE) if d else None
    if not (p and p.is_file()):
        return {}
    return yaml.safe_load(p.read_text(encoding="utf-8")) or {}


def _keys_for(drug: str, stem: str) -> list[str]:
    return [k for k in _interpret(drug) if k == stem or k.startswith(f"{stem}::")]


def register(drug: str, stem: str) -> None:
    reg = _registry()
    reg.setdefault(drug, [])
    if stem not in reg[drug]:
        reg[drug].append(stem)
        REGISTRY.write_text(
            "# Registry of curated regression papers: drug -> [paper stems].\n"
            + yaml.safe_dump(reg, sort_keys=True, allow_unicode=True), encoding="utf-8")
        print(f"[curate] registered {drug}/{stem} -> {REGISTRY.name}")
    else:
        print(f"[curate] {drug}/{stem} already registered")


def has_extraction(drug: str, stem: str) -> None:
    sys.exit(0 if _keys_for(drug, stem) else 1)


def show_keys(drug: str, stem: str) -> None:
    ks = _keys_for(drug, stem)
    if ks:
        print(f"[curate] interpret keys for {stem}: {ks}")
    else:
        print(f"[curate] no interpret entry for {stem} yet — process it "
              f"(scripts/eval/paperdrug.sh {drug} {stem}) then "
              f"scripts/eval/buildkb.sh {drug}")


def main() -> None:
    if len(sys.argv) != 4:
        raise SystemExit("usage: curate_registry.py {register|has-extraction|show-keys} <drug> <stem>")
    cmd, drug, stem = sys.argv[1], sys.argv[2], sys.argv[3]
    {"register": register, "has-extraction": has_extraction, "show-keys": show_keys}[cmd](drug, stem)


if __name__ == "__main__":
    main()
