"""
substance_matrix.py — a table whose ROWS are substances and whose parameter is in the CAPTION.

Toxicology tabulates one kinetic parameter for many congeners side by side. Aylward_2013, Table 4,
"Estimated half-lives of elimination (years) for selected dioxin congeners …":

    Congener | Apparent, concentration based | Apparent, mass based | Estimated intrinsic | Flesch-Janys et al. 1996 (median) | Rohde et al. 1999 (mean)
    TCDD     | 6.5 (5.0–8.2)                 | 7.0 (5.3–8.9)        | 6.5 (5.0–8.2)       | 7.2                               | 8.7
    PeCDD    | 10.7 (7.1–20.1)               | …

Transcribe reads it faithfully — 'TCDD — Apparent, concentration based' = 6.5 years — but the label
names a SUBSTANCE, not a parameter, so interpret linked nothing and dropped all 38 rows as NIL
("table mostly unlinked — likely the wrong table was located"). It was the right table.

The rewrite is deterministic and fires only when the table is unambiguously this shape:
  * the caption names exactly ONE kinetic parameter (CAPTION_PARAMETERS) — it becomes the label;
  * no row label links to an ontology parameter by itself (else it is an ordinary parameter
    table and is left alone);
  * the rows that name THIS substance (the manifest's names, including the acronym
    toxin_synonyms adds) are kept; every other substance's row is dropped and flagged — it is that
    substance's record, read when that substance is extracted;
  * a column headed by a citation ('Flesch-Janys et al. 1996 (median)') is another study's
    estimate reprinted for comparison, not this paper's, and is dropped and flagged.
The surviving columns are the paper's own estimate variants. Each becomes a record of its own
(variant_split): Aylward_2013 gives TCDD three half-lives — apparent from concentrations,
apparent from body burden, and intrinsic — three estimation methods, not three populations.
"""
from __future__ import annotations

import re

# Caption phrase → parameter. The specific half-lives are tried first and their text is masked,
# so 'absorption half-life' does not ALSO count as a plain half-life; two different parameters
# left in one caption means it is not a one-parameter matrix and nothing is rewritten.
_HL = r"half[- ]?(?:li(?:fe|ves)|times?)"
CAPTION_PARAMETERS = (
    (re.compile(rf"\babsorption\s+{_HL}", re.I), "Q95"),
    (re.compile(rf"\bdistribution\s+{_HL}", re.I), "Q59"),
    (re.compile(rf"\b{_HL}\b|\bt\s?1/2\b|t½", re.I), "Q57"),
    (re.compile(r"\belimination\s+rate\s+constants?\b|\brate\s+constants?\s+(?:of|for)\s+"
                r"elimination\b", re.I), "Q47"),
)

# 'Flesch-Janys et al. 1996 (median)', 'Rohde et al. 1999', 'Smith and Jones (2004)'
_CITATION = re.compile(
    r"\b[A-Z][A-Za-z'À-ſ\-]+(?:\s+et\s+al\.?|\s+(?:and|&)\s+[A-Z][A-Za-z'\-]+)"
    r",?\s*\(?(?:19|20)\d{2}[a-z]?\)?")
_POSITIONS = re.compile(r"^\s*(\d(?:\s*,\s*\d)*)\s*-\s*")
_SEP = " — "                      # transcribe's 'row label — column header'


def caption_parameter(caption: str) -> str | None:
    """The one parameter a caption names, or None (none, or more than one)."""
    text = caption or ""
    found = set()
    for rx, pid in CAPTION_PARAMETERS:
        if rx.search(text):
            found.add(pid)
            text = rx.sub(" ", text)
    return found.pop() if len(found) == 1 else None


def captions_by_table(transcript: dict) -> dict[str, str]:
    """{table id → caption} from a transcript's table_evidence, under every representation id
    (TEI 't4' and 'Aylward_2013_table_4' are the same table)."""
    out: dict[str, str] = {}
    for te in (transcript or {}).get("table_evidence") or []:
        if not isinstance(te, dict):
            continue
        caps = [e.get("caption") for e in te.get("evidence") or []
                if isinstance(e, dict) and e.get("caption")]
        if not caps:
            continue
        ids = {te.get("selected")} | {r.get("id") for r in te.get("representations") or []
                                      if isinstance(r, dict)}
        ids |= {e.get("id") for e in te.get("evidence") or [] if isinstance(e, dict)}
        for i in ids - {None, ""}:
            out.setdefault(str(i), str(caps[0]))
    return out


def _table_of(rec: dict) -> str:
    return str(rec.get("source") or "").split(":row", 1)[0]


def _row_label(rec: dict) -> str:
    return str(rec.get("label_verbatim") or "").split(_SEP, 1)[0].strip()


def _column(rec: dict) -> str:
    hp = [str(h.get("text") or "") for h in rec.get("header_path") or [] if isinstance(h, dict)]
    if hp and hp[-1]:
        return hp[-1]
    lab = str(rec.get("label_verbatim") or "")
    return lab.split(_SEP, 1)[1].strip() if _SEP in lab else ""


def _names_this(label: str, names: set[str], norm, common_positions: str) -> bool:
    """Does a row label name the target? Exactly one of its names — or, for a position-prefixed
    label ('2,3,7,8-TCDD'), its bare form when the target carries the SAME positions."""
    n = norm(label)
    if n and n in names:
        return True
    m = _POSITIONS.match(label or "")
    if m and common_positions and re.sub(r"\s", "", m.group(1)) == common_positions:
        return norm(label[m.end():]) in names
    return False


def rewrite(records: list[dict], *, captions: dict[str, str], target_names: set[str],
            target_common_name: str = "") -> tuple[list[dict], list[str]]:
    """Return (records with every substance matrix rewritten, notes for the record's flags).

    Records of any other table pass through untouched, in their original order.
    """
    from pharmacolib.pk import scholarv2 as v2
    onto = v2._load_ontology()
    pm = _POSITIONS.match(target_common_name or "")
    common_positions = re.sub(r"\s", "", pm.group(1)) if pm else ""
    by_table: dict[str, list[dict]] = {}
    for r in records:
        by_table.setdefault(_table_of(r), []).append(r)

    drop: set[int] = set()
    rewritten: dict[int, dict] = {}
    notes: list[str] = []
    for tid, recs in by_table.items():
        cap = captions.get(tid)
        if not tid or not cap:
            continue
        pid = caption_parameter(cap)
        if not pid:
            continue
        rows = list(dict.fromkeys(_row_label(r) for r in recs if _row_label(r)))
        if len(rows) < 2:
            continue
        if any(v2.link_parameter(lbl, onto)["parameter_id"] not in (v2.NIL_ID, v2.EQVAR_ID)
               for lbl in rows):
            continue                       # rows are parameters: an ordinary table
        label = str(onto["id_row"][pid]["parameter_name"]).strip()
        mine = [lbl for lbl in rows if _names_this(lbl, target_names, v2._norm, common_positions)]
        others = [lbl for lbl in rows if lbl not in mine]
        cited = sorted({_column(r) for r in recs if _CITATION.search(_column(r))})
        if not mine:
            drop |= {id(r) for r in recs}
            notes.append(f"substance matrix {tid} ('{cap[:90]}'): no row names this substance — "
                         f"its {len(rows)} row(s) ({', '.join(rows[:8])}) are other substances' "
                         f"values; none taken")
            continue
        for r in recs:
            lbl, col = _row_label(r), _column(r)
            if lbl not in mine or col in cited:
                drop.add(id(r))
                continue
            new = dict(r)
            new.update(label_verbatim=f"{label}{_SEP}{col}" if col else label,
                       label_original=r.get("label_verbatim"), substance_row=lbl,
                       parameter_from_caption={"parameter_id": pid, "caption": cap[:300]})
            rewritten[id(r)] = new
        notes.append(f"substance matrix {tid}: the caption names the parameter ({label}, "
                     f"{pid}: '{cap[:90]}'); row {', '.join(repr(m) for m in mine)} is this "
                     f"substance" + (f"; rows of other substances not taken: "
                                     f"{', '.join(others[:10])}" if others else ""))
        if cited:
            notes.append(f"substance matrix {tid}: column(s) {', '.join(repr(c) for c in cited)} "
                         f"reprint another study's estimate for comparison — not this paper's, "
                         f"not taken")
    if not drop and not rewritten:
        return records, []
    # copies: the caller's records are the transcript as loaded, which is not ours to annotate
    out = [dict(rewritten.get(id(r), r)) for r in records if id(r) not in drop]
    for r in out:
        r["interpret_notes"] = list(dict.fromkeys(list(r.get("interpret_notes") or []) + notes))
    return out, notes


def variant_split(records: list[dict]) -> dict[str, list[dict]]:
    """{estimate column → records} when a rewritten substance matrix kept ≥2 of this paper's own
    estimate columns; {} otherwise. Each variant gets its own column's rows plus every record of
    another table (the rest of the paper, shared). A variant is an estimation METHOD of one
    population, so it is never a population and never passes the different-drug filter."""
    # substance_row: a substance matrix's own row; variant_row: a transposed table's variant
    # (toxin_rules.transpose_variant_tables) — both carry the variant in their column
    mx = [r for r in records if r.get("substance_row") or r.get("variant_row")]
    cols = list(dict.fromkeys(_column(r) for r in mx if _column(r)))
    if len(cols) < 2:
        return {}
    tables = {_table_of(r) for r in mx}
    shared = [r for r in records if _table_of(r) not in tables]
    return {c: [r for r in mx if _column(r) == c] + shared for c in cols}
