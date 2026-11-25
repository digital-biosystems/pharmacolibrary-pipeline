#!/usr/bin/env python3
"""
extract/supplement.py — extract tables from downloaded supplementary material into the
same per-paper table-JSON the PK extractor already reads.

literature.download saves an article's supplementary files as
  papers/{stem}_supplement/         (xlsx, csv, docx, pdf, images …)
PK parameter tables (CL/V/Q/ka population estimates) frequently live there rather than
in the main text. This module converts the table-bearing SI files to
  extracted/{stem}_table_S{N}.json   {title, markdown, table_index, source, source_file}
which matches gather_tables()'s glob `{stem}_table_*.json`, so the existing
pk.extract_full / pk.refine evidence pipeline picks them up with no further wiring.

Supported SI file types (dependency-light — stdlib zip/xml, csv, pdfplumber):
  .xlsx (openpyxl if present, else minimal XML reader) · .csv/.tsv · .docx (XML) · .pdf

Usage:
  python -m pharmacolib.extract.supplement --drug tamoxifen [--overwrite]
  python -m pharmacolib.extract.supplement --source pgx
"""

from __future__ import annotations

import argparse
import csv as _csv
import io
import json
import re
import zipfile
from pathlib import Path
from xml.etree import ElementTree as ET

from pharmacolib import paths

_SUPPL_SUFFIX = "_supplement"
_MIN_ROWS = 1            # ignore "tables" with no data rows
_MAX_TABLES_PER_FILE = 40
# A parameter table has tens of rows. A sheet with thousands is a data file (individual
# concentrations, simulated profiles): Cai_2025's two 20,000-25,000-row sheets became 375,096
# heroin records and 427 MB stage caches, rewritten after every paper (2026-11-14).
_MAX_ROWS = 500


# ── markdown ──────────────────────────────────────────────────────────────────

def _clean(cell) -> str:
    return re.sub(r"\s+", " ", str(cell if cell is not None else "")).strip()


def _rows_to_markdown(rows: list[list]) -> str | None:
    """GitHub-flavoured markdown table from a list of rows (first row = header)."""
    rows = [[_clean(c) for c in r] for r in rows if any(_clean(c) for c in r)]
    if len(rows) < 1:
        return None
    ncol = max(len(r) for r in rows)
    rows = [r + [""] * (ncol - len(r)) for r in rows]
    header, body = rows[0], rows[1:]
    if not body and _MIN_ROWS > 0:
        return None
    out = ["| " + " | ".join(header) + " |",
           "| " + " | ".join(["---"] * ncol) + " |"]
    out += ["| " + " | ".join(r) + " |" for r in body]
    return "\n".join(out)


# ── per-type table readers (return list of row-lists, one per table) ──────────

def _tables_from_csv(path: Path) -> list[list[list]]:
    delim = "\t" if path.suffix.lower() in (".tsv", ".tab") else ","
    try:
        with path.open(encoding="utf-8-sig", newline="") as f:
            return [list(_csv.reader(f, delimiter=delim))]
    except Exception:
        return []


_W = "{http://schemas.openxmlformats.org/wordprocessingml/2006/main}"


def _tables_from_docx(path: Path) -> list[list[list]]:
    try:
        with zipfile.ZipFile(path) as z:
            xml = z.read("word/document.xml")
    except Exception:
        return []
    try:
        root = ET.fromstring(xml)
    except ET.ParseError:
        return []
    tables: list[list[list]] = []
    for tbl in root.iter(f"{_W}tbl"):
        rows = []
        for tr in tbl.iter(f"{_W}tr"):
            cells = []
            for tc in tr.iter(f"{_W}tc"):
                text = "".join(t.text or "" for t in tc.iter(f"{_W}t"))
                cells.append(text)
            if cells:
                rows.append(cells)
        if len(rows) >= _MIN_ROWS:
            tables.append(rows)
    return tables


def _split_caption_label(cap: str) -> str:
    """'Table S4Sensitivity analysis…' → 'Table S4. Sensitivity analysis…'.

    Word puts the caption label and its text in separate runs, so concatenating the runs glues
    them. The glued form breaks word-boundary matching downstream (\\bsensitivity\\b never fires
    after 'S4'), which is how a sensitivity table read as a model table."""
    return re.sub(r"^(Table\s+[A-Z]?\d+[a-z]?)(?=[A-Z])", r"\1. ", str(cap or "").strip())


def _docx_table_titles(path: Path) -> list[str]:
    """Caption of each .docx table, in the same order _tables_from_docx returns them.

    Word writes the caption as the PARAGRAPH preceding the table ('Table S2Parameter estimates
    from the base PK model'), never inside it. Without it every SI table is titled 'Supplementary
    table (file, table 2)', which tells a downstream table selector nothing — the caption is what
    says base vs full vs sensitivity. Walks the body in document order (same traversal as
    _tables_from_docx) remembering the last non-empty paragraph."""
    try:
        with zipfile.ZipFile(path) as z:
            root = ET.fromstring(z.read("word/document.xml"))
    except Exception:
        return []
    titles, last_p = [], ""
    for el in root.iter():
        if el.tag == f"{_W}p":
            txt = re.sub(r"\s+", " ", "".join(t.text or "" for t in el.iter(f"{_W}t"))).strip()
            if txt:
                last_p = txt
        elif el.tag == f"{_W}tbl":
            titles.append(_split_caption_label(last_p))
            last_p = ""            # a caption belongs to one table only
    return titles


_TABLE_CAPTIONERS = {".docx": _docx_table_titles}

_X = "{http://schemas.openxmlformats.org/spreadsheetml/2006/main}"


def _col_index(ref: str) -> int:
    """'B7' → column index 1 (0-based)."""
    letters = re.match(r"[A-Z]+", ref or "")
    if not letters:
        return 0
    n = 0
    for ch in letters.group(0):
        n = n * 26 + (ord(ch) - 64)
    return n - 1


def _tables_from_xlsx(path: Path) -> list[list[list]]:
    # Prefer openpyxl when available (handles every quirk); else minimal XML reader.
    try:
        import openpyxl   # type: ignore
        wb = openpyxl.load_workbook(path, read_only=True, data_only=True)
        out = []
        for ws in wb.worksheets:
            rows = [[c for c in row] for row in ws.iter_rows(values_only=True)]
            if any(any(_clean(c) for c in r) for r in rows):
                out.append(rows)
        return out
    except ImportError:
        pass
    except Exception:
        return []

    # Minimal XML fallback: shared strings + each sheet grid.
    try:
        with zipfile.ZipFile(path) as z:
            shared: list[str] = []
            if "xl/sharedStrings.xml" in z.namelist():
                sroot = ET.fromstring(z.read("xl/sharedStrings.xml"))
                for si in sroot.iter(f"{_X}si"):
                    shared.append("".join(t.text or "" for t in si.iter(f"{_X}t")))
            sheets = sorted(n for n in z.namelist()
                            if n.startswith("xl/worksheets/") and n.endswith(".xml"))
            out = []
            for sn in sheets:
                root = ET.fromstring(z.read(sn))
                grid: list[list[str]] = []
                for row in root.iter(f"{_X}row"):
                    cells: dict[int, str] = {}
                    for c in row.iter(f"{_X}c"):
                        v = c.find(f"{_X}v")
                        if v is None or v.text is None:
                            continue
                        val = v.text
                        if c.get("t") == "s":            # shared-string index
                            try:
                                val = shared[int(val)]
                            except (ValueError, IndexError):
                                pass
                        cells[_col_index(c.get("r", ""))] = val
                    if cells:
                        width = max(cells) + 1
                        grid.append([cells.get(i, "") for i in range(width)])
                if grid:
                    out.append(grid)
            return out
    except Exception:
        return []


def _tables_from_pdf(path: Path) -> list[list[list]]:
    try:
        import pdfplumber
    except ImportError:
        return []
    tables: list[list[list]] = []
    try:
        with pdfplumber.open(path) as pdf:
            for page in pdf.pages:
                for t in page.extract_tables() or []:
                    if t and len(t) >= _MIN_ROWS:
                        tables.append(t)
                if len(tables) >= _MAX_TABLES_PER_FILE:
                    break
    except Exception:
        return []
    return tables


_READERS = {
    ".csv": _tables_from_csv, ".tsv": _tables_from_csv, ".tab": _tables_from_csv,
    ".docx": _tables_from_docx,
    ".xlsx": _tables_from_xlsx, ".xlsm": _tables_from_xlsx,
    ".pdf": _tables_from_pdf,
}


# ── SI body TEXT readers (prose, not tables) ──────────────────────────────────

def _text_from_docx(path: Path) -> str:
    try:
        with zipfile.ZipFile(path) as z:
            root = ET.fromstring(z.read("word/document.xml"))
    except Exception:
        return ""
    paras = []
    for p in root.iter(f"{_W}p"):
        txt = "".join(t.text or "" for t in p.iter(f"{_W}t")).strip()
        if txt:
            paras.append(txt)
    return "\n".join(paras)


def _text_from_pdf(path: Path) -> str:
    try:
        import pdfplumber
    except ImportError:
        return ""
    parts = []
    try:
        with pdfplumber.open(path) as pdf:
            for page in pdf.pages:
                t = (page.extract_text() or "").strip()
                if t:
                    parts.append(t)
    except Exception:
        return ""
    return "\n\n".join(parts)


def _text_from_txt(path: Path) -> str:
    try:
        return path.read_text(encoding="utf-8", errors="replace")
    except OSError:
        return ""


_TEXT_READERS = {
    ".docx": _text_from_docx, ".pdf": _text_from_pdf,
    ".txt": _text_from_txt, ".md": _text_from_txt, ".csv": _text_from_txt,
    ".tsv": _text_from_txt,
}
_SI_TEXT_MAX = 60_000   # cap the SI prose fed into evidence


# ── per-drug driver ───────────────────────────────────────────────────────────

def extract_supplement_tables(drug_dir: Path, *, overwrite: bool = False,
                              only_stems: set[str] | None = None) -> dict:
    """Convert SI tables under papers/{stem}_supplement/ into
    extracted/{stem}_table_S{N}.json. *only_stems* limits to those paper stems.
    Returns {"suppl_dirs","files","tables"}."""
    papers_dir = drug_dir / "papers"
    extracted_dir = drug_dir / "extracted"
    stats = {"suppl_dirs": 0, "files": 0, "tables": 0, "text_files": 0}
    if not papers_dir.is_dir():
        return stats

    # Two acquisition paths write supplementary material under different names, and only the
    # first was ever discovered here:
    #   download.py (Europe PMC)  -> <stem>_supplement/        a DIRECTORY of files
    #   import_pdfs.py (manual)   -> <stem>_supplementary_N.pdf  loose FILES
    # So a hand-imported supplement sat on disk unread. That is not a corner case: a paywalled
    # paper has no PMCID and Europe PMC serves nothing for it, so manual import is the ONLY
    # route to its supplement — and for Dede 2017 the supplement is where the toxicokinetic
    # parameters live (Tables S1-S5, one PBPK/PBTK parameter set per element), while the main
    # text carries none. The readers already handle .pdf; only discovery was missing.
    groups: dict[str, list[Path]] = {}
    for suppl in sorted(papers_dir.glob(f"*{_SUPPL_SUFFIX}")):
        if suppl.is_dir():
            groups.setdefault(suppl.name[: -len(_SUPPL_SUFFIX)], []).extend(sorted(suppl.iterdir()))
    for f in sorted(papers_dir.glob("*_supplementary_*")):
        if f.is_file():
            m = re.match(r"^(?P<stem>.+)_supplementary_\d+$", f.stem)
            if m:
                groups.setdefault(m.group("stem"), []).append(f)

    for stem, suppl_files in sorted(groups.items()):
        if only_stems is not None and stem not in only_stems:
            continue
        stats["suppl_dirs"] += 1

        existing = sorted(extracted_dir.glob(f"{stem}_table_S*.json"))
        text_path = extracted_dir / f"{stem}_supplement.txt"
        if (existing or text_path.is_file()) and not overwrite:
            continue
        for p in existing:
            p.unlink()

        extracted_dir.mkdir(parents=True, exist_ok=True)
        idx = 0
        text_parts: list[str] = []
        for f in suppl_files:
            reader = _READERS.get(f.suffix.lower())
            if reader:
                stats["files"] += 1
                captioner = _TABLE_CAPTIONERS.get(f.suffix.lower())
                captions = captioner(f) if captioner else []
                for ti, rows in enumerate(reader(f), 1):
                    if len(rows) > _MAX_ROWS:
                        print(f"  [suppl] {stem}: skipped {f.name} table {ti} — {len(rows)} rows, "
                              f"a data file, not a parameter table (limit {_MAX_ROWS})", flush=True)
                        continue
                    md = _rows_to_markdown(rows)
                    if not md:
                        continue
                    idx += 1
                    cap = captions[ti - 1] if ti - 1 < len(captions) else ""
                    grid = [[_clean(c) for c in r] for r in rows
                            if any(_clean(c) for c in r)]
                    out = extracted_dir / f"{stem}_table_S{idx}.json"
                    out.write_text(json.dumps({
                        # the SI's own caption when we could recover it (it carries base/full/
                        # sensitivity), else the generic fallback
                        "title": cap or f"Supplementary table ({f.name}, table {ti})",
                        # headers/rows make the table READABLE by the scholar pipeline, which
                        # parses grids ({headers, rows}); markdown alone is only human/LLM prose.
                        "headers": grid[0] if grid else [],
                        "rows": grid[1:] if len(grid) > 1 else [],
                        "footnotes": "",
                        "markdown": md,
                        "table_index": f"S{idx}",
                        "source": "supplementary",
                        "source_file": f.name,
                    }, ensure_ascii=False, indent=2), encoding="utf-8")
                    stats["tables"] += 1
            # SI body text (prose describing the model/methods often carries params too)
            treader = _TEXT_READERS.get(f.suffix.lower())
            if treader:
                t = (treader(f) or "").strip()
                if t:
                    text_parts.append(f"--- {f.name} ---\n{t}")

        if text_parts:
            si_text = ("\n\n".join(text_parts))[:_SI_TEXT_MAX]
            text_path.write_text(si_text, encoding="utf-8")
            stats["text_files"] += 1
        if idx or text_parts:
            print(f"  [suppl] {stem}: {idx} table(s)"
                  f"{' + SI text' if text_parts else ''} from {len(suppl_files)} supplement file(s)", flush=True)
    return stats


def run(source: str = "dbs", drug: str | None = None, *, overwrite: bool = False,
        limit: int = 0) -> dict:
    dirs = paths.resolve_source_dirs(source, drug)
    totals = {"drugs": 0, "suppl_dirs": 0, "files": 0, "tables": 0}
    for d in dirs:
        if limit and totals["drugs"] >= limit:
            break
        s = extract_supplement_tables(d, overwrite=overwrite)
        if s["suppl_dirs"]:
            totals["drugs"] += 1
            for k in ("suppl_dirs", "files", "tables"):
                totals[k] += s[k]
    print(f"\nSupplementary tables: {totals['tables']} from {totals['files']} file(s) "
          f"across {totals['drugs']} drug(s).")
    return totals


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--source", choices=["all", "dbs", "dph", "ddd", "dse", "pgx", "atc", "combinations"],
                    default="dbs")
    ap.add_argument("--drug", help="process only this drug")
    ap.add_argument("--limit", type=int, default=0)
    ap.add_argument("--overwrite", action="store_true",
                    help="re-extract SI tables even if {stem}_table_S*.json exist")
    args = ap.parse_args()
    run(args.source, args.drug, overwrite=args.overwrite, limit=args.limit)


if __name__ == "__main__":
    main()
