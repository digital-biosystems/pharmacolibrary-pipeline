"""docs/provenance.py — the provenance of every parameter of a record, for <dbs-provenance>.

One JSON file per model, beside the model's _params.json on the docs site:

    drugs/drug_<slug>/<model_id>/<model_id>_provenance.json

It follows each parameter through the stages that touched it: the cell it was printed in
(transcribe), what it was taken to mean (interpret), the checks that concern it (validate),
whether a second reader agreed (cross-check), the Modelica parameter it became (engineer) and
the record's verdict (reviewer). It reads the knowledge base and writes only the docs site:
nothing here changes a stage file or a record.

Licence gate: the table is shipped whole only when the paper's licence allows redistribution
(literature.license.is_redistributable, the rule the research dataset applies). For any other
paper only the cited cells are shipped, each with its row label and column header — the values
the record page already shows.

    python -m pharmacolib.docs.provenance clopidogrel --out DIR
"""
from __future__ import annotations

import argparse
import json
import re
from pathlib import Path

SCHEMA = 1
SUFFIX = "_provenance.json"

# The stages in the order they run, and what runs them. 'rules+llm': deterministic, with the
# LLM only as a fallback or tie-break (never producing a number).
STAGES = (
    ("preprocess", "Preprocess", "rules"),
    ("screen", "Screen", "llm"),
    ("locate", "Locate", "rules+llm"),
    ("transcribe", "Transcribe", "rules+llm"),
    ("interpret", "Interpret", "rules+llm"),
    ("validate", "Validate", "rules"),
    ("xcheck", "Cross-check", "llm"),
    ("engineer", "Engineer", "rules"),
    ("reviewer", "Reviewer", "rules+llm"),
)

_CELL_RE = re.compile(r"^(?P<table>.+):row(?P<row>\d+):col(?P<col>\d+)$")
_ASSIGN_RE = re.compile(r"\b([A-Za-z_]\w*)\s*=\s*([-+]?\d[\d.]*(?:[eE][-+]?\d+)?)\s*(?=[,);\"])")


def parse_cell(src: str) -> tuple[str, int, int] | None:
    """'psp413053-tbl-0002:row4:col1' -> ('psp413053-tbl-0002', 4, 1)."""
    m = _CELL_RE.match(str(src or "").strip())
    return (m["table"], int(m["row"]), int(m["col"])) if m else None


def _sources(p: dict) -> list[str]:
    s = p.get("source") or []
    return [str(x) for x in (s if isinstance(s, list) else [s]) if x]


def _num(x) -> float | None:
    try:
        return float(x)
    except (TypeError, ValueError):
        return None


def _norm_text(x) -> str:
    return re.sub(r"\s+", "", str(x or "")).replace("\u2212", "-").lower()


def locate_in_grid(rows: list, r: int, c: int, printed: str | None) -> tuple[int, int] | None:
    """Where the cell `rowR:colC` sits in the stored grid. The coordinates are those transcribe
    read with; for a PDF-parsed table its row numbering can differ from the stored grid (header
    rows counted differently), so the printed text is looked for near (r, c) first. None when
    the text is not in the grid."""
    want = _norm_text(printed)

    def at(i, j):
        return rows[i][j] if 0 <= i < len(rows) and 0 <= j < len(rows[i]) else None

    if not want:
        return (r, c) if at(r, c) is not None else None
    if _norm_text(at(r, c)) == want:
        return r, c
    for d in (1, -1, 2, -2, 3, -3):
        if _norm_text(at(r + d, c)) == want:
            return r + d, c
    hits = [(i, j) for i, row in enumerate(rows) for j, v in enumerate(row) if _norm_text(v) == want]
    return hits[0] if len(hits) == 1 else None


# ── stage pieces ─────────────────────────────────────────────────────────────────────────────

def _evidence_tables(transcribe_doc: dict) -> dict[str, dict]:
    """{table id: {caption, rows}} from transcribe's table_evidence (the grid the cell
    coordinates refer to; an extracted/*_table_N.json is a different parse)."""
    out: dict[str, dict] = {}
    for te in (transcribe_doc or {}).get("table_evidence") or []:
        for ev in (te or {}).get("evidence") or []:
            if ev.get("id") and ev.get("rows"):
                out.setdefault(str(ev["id"]), {"caption": ev.get("caption") or "",
                                               "rows": ev["rows"]})
    return out


def _transcribed(transcribe_doc: dict, cell: str) -> dict | None:
    """The verbatim record read from `cell` (the estimate, not a statistic beside it)."""
    hits = [r for r in (transcribe_doc or {}).get("records") or [] if r.get("source") == cell]
    if not hits:
        return None
    r = next((h for h in hits if h.get("column_role") == "estimate"), hits[0])
    unc = r.get("uncertainty") or {}
    return {
        "label": r.get("label_verbatim"),
        "printed": r.get("printed"),
        "value": r.get("value"),
        "unit": r.get("unit_verbatim"),
        "uncertainty": ({"value": unc.get("value"), "kind": unc.get("kind")}
                        if unc.get("value") not in (None, "") else None),
        "header_path": [h.get("text") for h in r.get("header_path") or [] if h.get("text")],
        "section": r.get("table_section") or None,
        "fixed": bool(r.get("fixed")),
        "cell": cell,
    }


def _interpreted(p: dict, si_unit: str | None) -> dict:
    iiv = p.get("iiv") or {}
    return {
        "ontology": p.get("parameter_id"),
        "name": p.get("name"),
        "value": p.get("value"),
        "unit": p.get("unit_verbatim") or None,
        "si": _num(p.get("value_si")),
        "si_unit": si_unit,
        "dimension": p.get("unit_dimension"),
        "link": p.get("link_method"),
        "confidence": p.get("link_confidence"),
        "apparent": bool(p.get("apparent_by_design")),
        "iiv": ({"statistic": iiv.get("statistic"), "value": iiv.get("value"),
                 "cell": iiv.get("source")} if iiv.get("value") not in (None, "") else None),
        "covariates": [c.get("covariate") or c.get("name") for c in p.get("covariate_effects") or []
                       if isinstance(c, dict)] or None,
    }


def _checks_for(p: dict, checks: list[dict]) -> list[dict]:
    """Validate checks about this parameter: those citing its cell; else, when a check cites
    no cell, those named for its ontology id (C5_dimension_Q22, C9_phys_window_Q22)."""
    cells, pid = set(_sources(p)), str(p.get("parameter_id") or "")
    out = []
    for c in checks or []:
        cid = str(c.get("id") or "")
        src = c.get("source")
        srcs = {str(s) for s in (src if isinstance(src, list) else [src]) if s}
        if (srcs & cells) or (not srcs and pid and cid.endswith(f"_{pid}")):
            out.append({"id": cid, "status": c.get("status"), "note": c.get("note") or None})
    return out


def _xcheck_for(p: dict, xc: dict) -> dict | None:
    """The second reader's verdict on this parameter (fields keyed by its bare label)."""
    fields = (xc or {}).get("fields") or []
    if not fields:
        return None
    from pharmacolib.pk.scholarv2 import _norm, _norm_label_token
    label = _norm(_norm_label_token(p.get("label_verbatim") or ""))
    base = f"parameters[{label}]"
    mine = [f for f in fields if str(f.get("path", "")) == base
            or str(f.get("path", "")).startswith(base + ".")]
    if not mine:
        return {"agreement": "not_compared"}
    order = ("mismatch", "only_one_extracted", "within_tolerance", "exact")
    worst = min(mine, key=lambda f: order.index(f["agreement"])
                if f.get("agreement") in order else 0)
    return {"agreement": worst.get("agreement"), "secondary": worst.get("secondary"),
            "note": worst.get("note") or None}


def _engineered(p: dict, mo_text: str, defaulted: list) -> dict | None:
    """The Modelica parameter this value became: a name of the template the ontology id maps
    to, carrying the same SI value. None when the model was not built."""
    if not mo_text:
        return None
    from pharmacolib.pk.reviewer_agent import _MO_TOKENS
    pid = str(p.get("parameter_id") or "")
    tokens = _MO_TOKENS.get(pid, ())
    si = _num(p.get("value_si"))
    prefixes = tuple(tokens) + ((pid.lower() + "_",) if pid else ())
    hit = None
    assigns = _ASSIGN_RE.findall(mo_text)
    if si is not None:
        for name, val in assigns:
            v = _num(val)
            if (v is not None and abs(v - si) <= 1e-6 * max(abs(si), 1e-300)
                    and (not prefixes or name.lower().startswith(prefixes))):
                hit = {"modelica": name, "value": v, "how": "as read"}
                break
    label = str(p.get("name") or "")
    out = {"tokens": list(tokens) or None,
           "defaulted": any(label and label in str(d) for d in defaulted) or None}
    if hit:
        return out | hit
    # not carried as read: the template derives it (hepatic extraction, a fraction split into
    # rate constants, a covariate expression); name the template slots it can feed
    cands = sorted({n for n, _ in assigns if tokens and n.lower().startswith(tuple(tokens))})
    return out | {"how": "derived", "candidates": cands or None}


# ── one record ───────────────────────────────────────────────────────────────────────────────

def keyed_params(rec: dict) -> list[tuple[dict, str, str]]:
    """(parameter, compound, key) for every parameter of a docs record that has a value and a
    Q-code, in record order. The key is unique within the record and stable across builds; the
    record page's parameter table and the provenance JSON both name parameters by it."""
    interp, scr = rec.get("interpret") or {}, rec.get("screen") or {}
    parent = interp.get("measured_compound") or scr.get("primary_analyte") or ""
    out, seen = [], set()
    for p in interp.get("parameters") or []:
        if p.get("value") in (None, "") or not p.get("parameter_id"):
            continue
        compound = p.get("compound") or parent
        key = re.sub(r"[^A-Za-z0-9]+", "_", f"{p.get('name')}_{compound}").strip("_").lower()
        n, k = 2, key
        while k in seen:
            k, n = f"{key}_{n}", n + 1
        seen.add(k)
        out.append((p, compound, k))
    return out


def record_provenance(rec: dict, *, transcribe_doc: dict, xcheck_doc: dict | None,
                      mo_text: str, deviation: dict | None, licence: str | None,
                      citation: dict | None = None, si_unit_of=None,
                      refusal: str | None = None) -> dict:
    """The provenance JSON of one docs record (a build._records row). Pure: no file access."""
    from pharmacolib.literature.license import is_redistributable
    interp = rec.get("interpret") or {}
    val = rec.get("validate") or {}
    review = rec.get("review") or {}
    scr, loc = rec.get("screen") or {}, rec.get("locate") or {}
    xc = (xcheck_doc or {}).get("cross_check") or {}
    open_ = is_redistributable(licence)
    defaulted = [x for d in (deviation or {}).get("deviations") or []
                 if d.get("kind") == "defaulted_parameters" for x in d.get("detail") or []]

    params, used = [], {}
    grids = _evidence_tables(transcribe_doc)
    for p, compound, k in keyed_params(rec):
        cells = _sources(p)
        cell = next((c for c in cells if parse_cell(c)), None)
        tr = _transcribed(transcribe_doc, cell) if cell else None
        grid = None
        if cell:
            t, r_, c_ = parse_cell(cell)
            g = grids.get(t)
            pos = locate_in_grid(g["rows"], r_, c_, (tr or {}).get("printed")) if g else None
            if pos:
                grid = {"table": t, "row": pos[0], "col": pos[1]}
            used.setdefault(t, []).append((cell, pos, tr))
        params.append({
            "key": k,
            "label": p.get("label_verbatim") or p.get("name"),
            "compound": compound,
            "cells": cells,
            "grid": grid,
            "transcribe": (tr if cell else
                           {"origin": cells[0].rsplit(":", 1)[-1], "source": cells[0]}
                           if cells else None),
            "interpret": _interpreted(p, si_unit_of(p) if si_unit_of else None),
            "validate": _checks_for(p, val.get("checks")),
            "xcheck": _xcheck_for(p, xc),
            "engineer": _engineered(p, mo_text, defaulted),
        })

    tables = {}
    for tid, hits in used.items():
        g = grids.get(tid)
        if not g:
            continue
        rows = g["rows"]
        if open_:
            tables[tid] = {"caption": g["caption"], "rows": rows}
            continue

        def at(i, j):
            return rows[i][j] if 0 <= i < len(rows) and 0 <= j < len(rows[i]) else ""
        cells_out = {}
        for cell, pos, tr in hits:
            tr = tr or {}
            label = str(tr.get("label") or "").split(" — ")[0]
            cells_out[cell] = {
                "row_label": at(pos[0], 0) if pos else label,
                "header": (tr.get("header_path") or [at(0, pos[1]) if pos else ""])[-1],
                "text": tr.get("printed") or (at(*pos) if pos else "")}
        tables[tid] = {"caption": g["caption"], "cells": cells_out}

    cit = citation or {}
    return {
        "schema": SCHEMA,
        "model_id": rec.get("model_id"),
        "record": rec.get("key"),
        "paper": {"stem": rec.get("stem"), "title": cit.get("title"), "doi": cit.get("doi"),
                  "year": cit.get("year"), "journal": cit.get("journal"),
                  "licence": licence or None, "open": open_},
        "stages": [{"id": i, "label": lab, "engine": e} for i, lab, e in STAGES],
        "screen": {k: scr.get(k) for k in ("is_poppk", "paper_class", "software", "population",
                                           "final_table_hint") if scr.get(k) not in (None, "")}
                  | ({"compounds": [{"name": c.get("name"), "role": c.get("role")}
                                    for c in scr.get("compounds") or []]}
                     if scr.get("compounds") else {}),
        "locate": {k: (loc.get("final_model_source") or {}).get(k)
                   for k in ("kind", "id", "confidence")} if loc.get("final_model_source") else None,
        "validate": {"status": val.get("provisional_status"), "route_to": val.get("route_to"),
                     "scores": val.get("scores")} if val else None,
        "xcheck": ({"models": xc.get("models"), "summary": xc.get("summary"),
                    "effect": xc.get("status_effect")} if xc else None),
        "engineer": ({"status": "built", "model": f"{rec.get('model_id')}.mo",
                      "template": (re.search(r"\bextends\s+([\w.]+)", mo_text) or [None, None])[1]}
                     if mo_text else {"status": "refused", "reason": refusal} if refusal
                     else {"status": "not_built"}),
        "reviewer": ({"status": review.get("public_status") or review.get("final_status"),
                      "counts": review.get("check_counts")} if review else None),
        "tables": tables,
        "parameters": params,
    }


# ── one drug ─────────────────────────────────────────────────────────────────────────────────

def record_doc(a, slug: str, r: dict) -> dict | None:
    """The provenance JSON of one record of build.Artifacts `a`, or None when it has none to
    show: a hand-curated record (no stage files), no model id, or no valued parameter."""
    from pharmacolib.docs import build as b
    if r.get("curated") or not r.get("model_id"):
        return None
    paper = r["stem"]
    mo = a.dir / "models" / "modelica" / f"{r['model_id']}.mo"
    refused = (a.dir / "models" / "modelica" / "_needs_review" / f"{r['model_id']}.mo").is_file()
    dev = a.dir / "models" / "modelica" / f"{r['model_id']}.deviation.json"
    meta = b._load_yaml(a.papers / f"{paper}_metadata.yaml") or {}
    try:
        deviation = json.loads(dev.read_text(encoding="utf-8")) if dev.is_file() else None
    except (OSError, ValueError):
        deviation = None
    doc = record_provenance(
        r, transcribe_doc=(a.transcribe or {}).get(paper) or {},
        xcheck_doc=(a.xcheck or {}).get(paper),
        mo_text=mo.read_text(encoding="utf-8") if mo.is_file() else "",
        deviation=deviation, licence=meta.get("license"),
        citation=r.get("citation"), si_unit_of=b._si_unit_of,
        refusal=b.engineer_refusal(slug, r["model_id"]) if refused and not mo.is_file() else None)
    return doc if doc["parameters"] else None


def write_doc(docs_dir: Path, page_dir: str, doc: dict) -> str:
    """Write <docs_dir>/drugs/<page_dir>/<model_id>/<model_id>_provenance.json, only when its
    bytes change (an unchanged record leaves the published file untouched). Returns its name."""
    name = f"{doc['model_id']}{SUFFIX}"
    p = Path(docs_dir) / "drugs" / page_dir / doc["model_id"] / name
    p.parent.mkdir(parents=True, exist_ok=True)
    text = json.dumps(doc, ensure_ascii=False, separators=(",", ":"), default=str)
    if not p.is_file() or p.read_text(encoding="utf-8") != text:
        p.write_text(text, encoding="utf-8")
    return name


def drug_provenance(kb_dir: Path, slug: str) -> list[dict]:
    """The provenance JSON of every extracted record of a drug that names a model."""
    from pharmacolib.docs import build as b
    a = b.Artifacts(kb_dir, slug)
    if not a.exists:
        return []
    docs = (record_doc(a, slug, r) for r in b._records(a, a.manifest.get("generic_name") or slug))
    return [d for d in docs if d]


def write_drug(kb_dir: Path, slug: str, docs_dir: Path) -> list[Path]:
    """Write drugs/drug_<slug>/<model_id>/<model_id>_provenance.json under docs_dir."""
    return [Path(docs_dir) / "drugs" / f"drug_{slug}" / d["model_id"] / write_doc(docs_dir, f"drug_{slug}", d)
            for d in drug_provenance(kb_dir, slug)]


def main() -> None:
    from pharmacolib import paths
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("drugs", nargs="+", help="drug slugs")
    ap.add_argument("--kb-dir", type=Path, default=None)
    ap.add_argument("--out", type=Path, required=True, help="docs directory to write into")
    a = ap.parse_args()
    kb = a.kb_dir or paths.kb_root()
    for slug in a.drugs:
        files = write_drug(kb, slug, a.out)
        size = sum(f.stat().st_size for f in files)
        print(f"[provenance] {slug}: {len(files)} model(s), {size / 1024:.1f} KB")


if __name__ == "__main__":
    main()
