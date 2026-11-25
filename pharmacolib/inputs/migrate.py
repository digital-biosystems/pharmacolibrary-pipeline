"""Move bulk inputs from older checkouts into the shared KB source store.

Preview: python -m pharmacolib.inputs.migrate
Apply:   python -m pharmacolib.inputs.migrate --apply
"""
from __future__ import annotations

import argparse
import shutil
from pathlib import Path

from pharmacolib import paths

DATASETS = ("drugbank", "ema", "clinpgx", "t3db", "pubchem", "anatomogram")


def migrate(source: Path, destination: Path, *, apply: bool = False) -> list[tuple[Path, Path]]:
    """Move whole datasets, never merge or overwrite an existing destination.

    Preflight every target before moving anything. Missing sources are already
    migrated (or were never downloaded), making repeated calls harmless.
    """
    moves = [(source / name, destination / name) for name in DATASETS
             if (source / name).exists() or (source / name).is_symlink()]
    for old, new in moves:
        if new.exists() or new.is_symlink():
            raise FileExistsError(f"Refusing to overwrite {new}; reconcile it with {old} first")
    if apply and moves:
        destination.mkdir(parents=True, exist_ok=True)
        for old, new in moves:
            shutil.move(str(old), str(new))
    return moves


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--apply", action="store_true", help="move files (default: preview only)")
    args = parser.parse_args()
    for old, new in migrate(paths.INPUTS, paths.raw_inputs_root(), apply=args.apply):
        print(f"{'Moved' if args.apply else 'Would move'} {old} -> {new}")


if __name__ == "__main__":
    main()
