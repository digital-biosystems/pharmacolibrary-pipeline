"""Refresh published model diagrams for ddd only, without a connected KB or full build.

Uses the parameter payload each existing page already serves. Only SVG files and the
Models tab's figure are updated; simulation inputs, source text and tables are preserved.
python -m pharmacolib.docs.diagrams --source ddd --write
"""
from __future__ import annotations

import argparse
import html
import json
from pathlib import Path
import re

from pharmacolib import paths
from pharmacolib.docs import build
from pharmacolib.export import diagram


GRID = re.compile(
    r'(<div class="pk-models-grid"><div class="pk-models-table">.*?</div>)'
    r'(?:<figure class="pk-models-diagram">.*?</figure>)?(</div>)', re.S)


def refresh_published(docs_dir: Path, drugs: list[str], *, write: bool = False) -> dict:
    if paths.toxin_mode():
        raise ValueError("Drug diagram refresh cannot run in toxin mode")
    stats = {"pages": 0, "renderable": 0, "updated": 0, "unsupported": 0}
    for drug in drugs:
        slug = build._slug(drug)
        directory = docs_dir / "drugs" / f"drug_{slug}"
        for page in sorted(directory.glob("*.md")):
            before = page.read_text(encoding="utf-8")
            grid = GRID.search(before)
            if not grid:
                continue
            stats["pages"] += 1
            match = re.search(r'paramsurl="(drugs/drug_' + re.escape(slug) + r'/([^/]+)/[^\"]+_params\.json)"', before)
            if not match:
                continue
            try:
                payload = json.loads((docs_dir / match[1]).read_text(encoding="utf-8"))
            except (OSError, ValueError):
                continue
            mid = match[2]
            if payload.get("model_id") not in (None, mid):
                raise ValueError(f"Model identity mismatch in {page}")
            svg = diagram.for_record(payload.get("template"), payload.get("parameters") or {})
            if not svg:
                stats["unsupported"] += 1
                continue
            stats["renderable"] += 1
            filename = f"{mid}.svg"
            if write:
                filename = build._write_diagram(docs_dir, slug, mid, payload=payload)
            src = f"drugs/drug_{slug}/{mid}/{filename}"
            figure = (f'<figure class="pk-models-diagram"><img src="{html.escape(src, quote=True)}" '
                      f'alt="{html.escape(mid, quote=True)} diagram">'
                      '<figcaption>Modelica template diagram with reference parameters.</figcaption></figure>')
            after = before[:grid.start()] + grid[1] + figure + grid[2] + before[grid.end():]
            if after != before:
                if write:
                    page.write_text(after, encoding="utf-8")
                stats["updated"] += 1
    return stats


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--source", choices=("ddd",), default="ddd")
    parser.add_argument("--docs-dir", type=Path)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    stats = refresh_published(args.docs_dir or paths.docs_dir(), paths.drugs_ddd(), write=args.write)
    print(f"{'Updated' if args.write else 'Would update'} ddd diagrams: {stats}")
    print("Only ddd SVGs and Models figures were refreshed; no full-site regeneration was run.")


if __name__ == "__main__":
    main()
