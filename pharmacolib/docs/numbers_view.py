"""docs/numbers_view.py — the headline-numbers tables of the docs, rendered from ONE place.

The cover, the About page and the Data page show tables built here from the same two sources:
the website's live numbers (`build_set.live_numbers`, drugs / toxins / total) and the numbers of
the research release (`data/release-numbers.json`, copied from the dataset's RELEASE.json by
`python -m pharmacolib.docs.numbers_view --sync RELEASE.json`; the drugs scope only).
`scripts/check-numbers.py` parses these tables back and holds them to each other.

Definitions: pharmacolib/release_numbers.py.
"""
from __future__ import annotations

import json
import re
from pathlib import Path

from pharmacolib import release_numbers as rn

RELEASE_FILE = "release-numbers.json"            # in <docs>/data/
NUMBERS_FILE = "numbers.json"                    # in <docs>/data/ — the live numbers as built


def v(x) -> str:
    return "—" if x is None else f"{int(x):,}"


def load_release(docs_dir: Path) -> dict | None:
    """{version, snapshot_date, git_tag, numbers} of the research release, or None."""
    try:
        d = json.loads((Path(docs_dir) / "data" / RELEASE_FILE).read_text(encoding="utf-8"))
        rn.flat_release(d["numbers"])
        return d
    except (OSError, ValueError, KeyError):
        return None


def sync_release(release_json: Path, docs_dir: Path) -> Path:
    """Copy what the docs need of a research RELEASE.json into <docs>/data/release-numbers.json."""
    r = json.loads(Path(release_json).read_text(encoding="utf-8"))
    from pharmacolib.docs.data_page import ZENODO_VERSION
    out = {"version": r.get("version") or ZENODO_VERSION, "snapshot_date": r.get("snapshot_date"),
           "git_tag": r.get("git_tag"), "git_commit": r.get("git_commit"), "numbers": r["numbers"]}
    p = Path(docs_dir) / "data" / RELEASE_FILE
    p.parent.mkdir(parents=True, exist_ok=True)
    p.write_text(json.dumps(out, indent=1, sort_keys=True) + "\n", encoding="utf-8")
    return p


def write_live(docs_dir: Path, live: dict, as_of: str) -> Path:
    """<docs>/data/numbers.json: the live numbers the pages were built from."""
    p = Path(docs_dir) / "data" / NUMBERS_FILE
    p.parent.mkdir(parents=True, exist_ok=True)
    p.write_text(json.dumps({"as_of": as_of, **{s: rn.flat_live(live[s]) for s in live}},
                            indent=1, sort_keys=True) + "\n", encoding="utf-8")
    return p


def _md(head: list[str], rows: list[list[str]]) -> str:
    return "\n".join(["| " + " | ".join(head) + " |", "|---|" + "---:|" * (len(head) - 1)]
                     + ["| " + " | ".join(r) + " |" for r in rows])


COVER_HEAD = "Counted records"
ABOUT_HEAD = "After validation and review"
DATA_HEAD = "Research dataset"


def cover_table(live: dict, as_of: str) -> str:
    """Drugs | Toxins | Total for every headline row, live."""
    f = {s: rn.flat_live(live[s]) for s in ("drugs", "toxins", "total")}
    rows = [[label] + [v(f[s][k]) for s in ("drugs", "toxins", "total")] for k, label in rn.ROWS]
    return _md([f"{COVER_HEAD} (live, {as_of})", "Drugs", "Toxins", "Total"], rows)


def about_table(live: dict, release: dict | None, as_of: str) -> str:
    """Release column (Zenodo research dataset, drugs only), then the live drugs column with its
    difference from the release, the toxins and the total."""
    f = {s: rn.flat_live(live[s]) for s in ("drugs", "toxins", "total")}
    rel = rn.flat_release(release["numbers"]) if release else None
    head = [f"{ABOUT_HEAD} (live, {as_of})"]
    if rel:
        tag = release.get("version") or release.get("git_tag") or "release"
        head += [f"Release {tag} (Zenodo, drugs; snapshot {release.get('snapshot_date')})"]
    head += ["Live: drugs" + (" (vs release)" if rel else ""), "Live: toxins", "Live: total"]
    rows = []
    for k, label in rn.ROWS:
        cells = [label]
        if rel:
            cells.append(v(rel[k]))
        d = v(f["drugs"][k]) + ((" " + rn.delta(f["drugs"][k], rel[k])) if rel else "")
        cells += [d, v(f["toxins"][k]), v(f["total"][k])]
        rows.append(cells)
    return _md(head, rows)


def data_table(release: dict) -> str:
    """The research dataset's own numbers (drugs only), as on the Zenodo record."""
    rel = rn.flat_release(release["numbers"])
    tag = release.get("version") or release.get("git_tag") or "release"
    head = [f"{DATA_HEAD} {tag} (snapshot {release.get('snapshot_date')}, drugs only)", "Count"]
    return _md(head, [[label, v(rel[k])] for k, label in rn.ROWS])


# ── parsing back (scripts/check-numbers.py) ─────────────────────────────────────────────────
def parse_table(text: str, first_cell_prefix: str) -> dict | None:
    """{row label: [cell, ...]} of the first markdown table whose header starts with the prefix;
    a cell is its integer (a delta in parentheses and thousands commas dropped) or None for '—'."""
    lines = text.splitlines()
    for i, ln in enumerate(lines):
        if ln.startswith("| " + first_cell_prefix):
            out = {}
            for row in lines[i + 2:]:
                if not row.startswith("|"):
                    break
                cells = [c.strip() for c in row.strip().strip("|").split("|")]
                vals = []
                for c in cells[1:]:
                    c = re.sub(r"\(.*?\)", "", c).replace(",", "").strip()
                    vals.append(int(c) if c.lstrip("-").isdigit() else None)
                out[cells[0]] = vals
            return out
    return None


def main(argv=None) -> int:
    import argparse
    from pharmacolib import paths
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--sync", metavar="RELEASE.json", help="copy the numbers of a research release")
    ap.add_argument("--docs-dir", type=Path, default=None)
    a = ap.parse_args(argv)
    docs = a.docs_dir or paths.docs_dir()
    if a.sync:
        print(f"[numbers] wrote {sync_release(Path(a.sync), docs)}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
