"""
toxin_rules.py — extraction and validation rules that apply ONLY to toxins.

Every function here is called behind `paths.toxin_mode()`; a drug run never reaches it. The
rules come from the first tg run after the toxicokinetics screen (2026-11-08): of 40 toxin
records that were not extracted, most lost values the paper prints, because the pipeline's
vocabulary and gates were written for popPK tables:

  A1  the abstract fallback kept sentences by a drug keyword list ('half-life' but not
      'half-lives', no ke/ku/BCF/'elimination rate') — thallium Ma_2025, Qian_2026 → 0 records;
  A2  a value printed only as a range ('half-life ranging from 3.8 to 5.7 days', Chen_2026) —
      the reader returned nothing;
  A4  transposed tables — rows are material variants (NiO A, NiO B), the parameter is in the
      column header ('Clearance rate constants k Lung (1/day)', Shinohara_2017) — every row
      linked to nothing and was dropped;
  A5  the located table carries no kinetics while the prose does (Tanaka_1988: 'biological
      half-time 7.7 months');
  C   radioactivity is an amount in toxicology (an initial lung burden of 1.20 kBq, Morris_1989)
      and has no mass conversion;
  D   labels link against their unit — 'T1/2 (h)' → kel, 'LUNG CLEARANCE RATE (d⁻¹)' → renal
      clearance, 'clearance half-time' (28 d) → CL — so a record holding a half-life and a rate
      read as one with a clearance of the wrong dimension.
"""
from __future__ import annotations

import re

# ── A1: parameter-bearing sentences in toxicology prose ──────────────────────────────────────
TOXIN_KW_RE = re.compile(
    r"half[- ]?li(?:fe|ves)|half[- ]?times?|\bt ?1/2\b|t½|\bk[eu]\b|\bk(?:el|dep|elim|tot)\b|"
    r"rate constants?|elimination rate|uptake rate|depuration|excretion rate|clearance|"
    r"retention|retained|body burden|\bBCF\b|bioconcentration|bioaccumulation factor|"
    r"partition coefficient|permeability coefficient|\bV ?max\b|\bK ?m\b|absorbed fraction|"
    r"fraction absorbed|absorption|volume of distribution|\bV[dz]?\b|toxicokinetic",
    re.IGNORECASE)


# ── A2: ranges ───────────────────────────────────────────────────────────────────────────────
_RANGE_NAME = (r"(?P<name>(?:biological |serum |blood |plasma |whole[- ]body |terminal |"
               r"elimination |retention )?half[- ]?li(?:fe|ves)|half[- ]?times?|t ?1/2|"
               r"\bk[eu]\b|elimination rate(?: constants?)?|uptake rate(?: constants?)?|"
               r"depuration rate(?: constants?)?)")
_NUMBER = r"\d+(?:\.\d+)?"
_RANGE_RE = re.compile(
    _RANGE_NAME + r"[^.;]{0,60}?(?P<lo>" + _NUMBER + r")\s*(?:to|-|–|—|and)\s*(?P<hi>"
    + _NUMBER + r")\s*(?P<unit>(?:L\s*g-?1\s*(?:days?|d)-?1|(?:days?|hours?|h|min|years?|"
    r"months?|weeks?|d|y)\b(?:\s*-?1|⁻¹)?))", re.IGNORECASE)


def range_records(text: str, *, compound: str, source: str,
                  already: set[str] | None = None) -> list[dict]:
    """Records for kinetic values printed ONLY as a range: the midpoint as the value, the
    range as `interval`, stamped `estimate_type: range_midpoint` so interpret sends the record
    to review — the midpoint is our number, not the paper's. A name the reader already
    transcribed (*already*, normalised labels) is skipped."""
    seen = set(already or ())
    out = []
    for m in _RANGE_RE.finditer(text or ""):
        name = re.sub(r"\s+", " ", m.group("name").strip())
        key = name.lower()
        if key in seen:
            continue
        lo, hi = float(m.group("lo")), float(m.group("hi"))
        if not 0 < lo < hi:
            continue
        seen.add(key)
        mid = (lo + hi) / 2
        out.append({
            "label_verbatim": name, "value": f"{mid:.4g}", "value_expression": None,
            "unit_verbatim": m.group("unit").strip(), "interval": [m.group("lo"), m.group("hi")],
            "interval_kind": "range", "intervals": [], "compound": compound,
            "role_hint": "structural", "statistic": "estimate",
            "estimate_type": "range_midpoint", "source": source,
            "printed": m.group(0).strip(), "uncertainty": None, "uncertainties": [],
            "is_covariate_term": False, "parent_parameter_verbatim": None,
            "header_path": [], "section_context": "", "conditions": []})
    return out


def is_range_midpoint(param: dict, records: list[dict]) -> bool:
    srcs = {str(s) for s in (param.get("source") or [])} if isinstance(
        param.get("source"), list) else {str(param.get("source"))}
    return any(r.get("estimate_type") == "range_midpoint" and str(r.get("source")) in srcs
               and str(r.get("label_verbatim")).split(" — ", 1)[0].strip()
               == str(param.get("label_verbatim"))
               for r in records)


_UNIT_ALIAS = [(re.compile(r"^\s*(?:mo|mos|mon|mths?|months?)\s*$", re.I), "month"),
               (re.compile(r"^\s*(?:yrs?|years?|y)\s*$", re.I), "year"),
               (re.compile(r"^\s*(?:wks?|weeks?)\s*$", re.I), "week")]


def normalise_unit(unit: str) -> str:
    """Toxicology's long time units as prose abbreviates them ('7.7 mo', '6.5 yr')."""
    for rx, canon in _UNIT_ALIAS:
        if rx.match(str(unit or "")):
            return canon
    return unit


# ── A4: transposed tables ────────────────────────────────────────────────────────────────────
_SEP = " — "


def _row_label(r: dict) -> str:
    return str(r.get("label_verbatim") or "").split(_SEP, 1)[0].strip()


def _column(r: dict) -> str:
    hp = [str(h.get("text") or "") for h in r.get("header_path") or [] if isinstance(h, dict)]
    if hp and hp[-1]:
        return hp[-1]
    lab = str(r.get("label_verbatim") or "")
    return lab.split(_SEP, 1)[1].strip() if _SEP in lab else ""


def _table_of(r: dict) -> str:
    return str(r.get("source") or "").split(":row", 1)[0]


def transpose_variant_tables(records: list[dict], link) -> tuple[list[dict], list[str]]:
    """A table whose ROWS are variants of the substance (particle sizes, dose forms, sexes) and
    whose COLUMNS are the parameters. *link(label) → parameter_id* is interpret's linker.

    Fires per table only when no row label links to a parameter and at least one column
    header does. Each such cell is relabelled '{column header} — {row label}' — the parameter
    first, the variant as its column — and marked `variant_row`, so variant_split makes one
    record per variant. Rows of a column that links to nothing pass through unchanged (and are
    dropped as unlinked, as before)."""
    from pharmacolib.pk import scholarv2 as v2
    nil = {v2.NIL_ID, v2.EQVAR_ID}
    by_table: dict[str, list[dict]] = {}
    for r in records:
        by_table.setdefault(_table_of(r), []).append(r)
    rewritten: dict[int, dict] = {}
    notes: list[str] = []
    for tid, recs in by_table.items():
        if not tid or ":" in tid and tid.endswith(("abstract", "prose")):
            continue
        rows = list(dict.fromkeys(_row_label(r) for r in recs if _row_label(r)))
        if len(rows) < 2 or any(link(lbl) not in nil for lbl in rows):
            continue
        cols = list(dict.fromkeys(_column(r) for r in recs if _column(r)))
        linked_cols = [c for c in cols if link(c) not in nil]
        if not linked_cols:
            continue
        for r in recs:
            col, row = _column(r), _row_label(r)
            if col not in linked_cols or not row:
                continue
            new = dict(r)
            new.update(label_verbatim=f"{col}{_SEP}{row}", label_original=r.get("label_verbatim"),
                       header_path=[{"text": row, "source": f"{tid}:row_label"}],
                       variant_row=row)
            rewritten[id(r)] = new
        notes.append(f"transposed table {tid}: rows are variants ({', '.join(rows[:6])}), the "
                     f"parameters are the column headers ({', '.join(linked_cols[:6])}) — read "
                     f"one record per variant")
    if not rewritten:
        return records, []
    out = [dict(rewritten.get(id(r), r)) for r in records]
    for r in out:
        r["interpret_notes"] = list(dict.fromkeys(list(r.get("interpret_notes") or []) + notes))
    return out, notes


# ── C: radioactivity ─────────────────────────────────────────────────────────────────────────
_ACTIVITY_RE = re.compile(r"^\s*(?:[kKMGmµuμnp]?Bq|[mµuμnp]?Ci)\b", re.IGNORECASE)


def is_activity_unit(unit: str) -> bool:
    """Bq, kBq, MBq, µCi, nCi … (alone or per body mass/volume: 'kBq/g')."""
    return bool(_ACTIVITY_RE.match(str(unit or "")))


# ── D: relink by the unit's dimension ────────────────────────────────────────────────────────
_HL_LABEL_RE = re.compile(r"half[- ]?(?:li(?:fe|ves)|times?)|\bt ?1/2|t½|\bT ?b\d?\b", re.I)
_RATE_LABEL_RE = re.compile(r"\brate\b|constant|\bk(?:e|el|u|dep|elim|lung)?\b|\bλ|lambda",
                            re.I)
_EXCRETED_RE = re.compile(r"urin|fec|faec|excret", re.I)
_HALF_LIFE_IDS = {"Q57", "Q59", "Q60", "Q89", "Q95"}
_ORDINAL = {"first": "Q59", "1st": "Q59", "fast": "Q59", "initial": "Q59", "early": "Q59",
            "second": "Q60", "2nd": "Q60", "slow": "Q60", "late": "Q60",
            "third": "Q89", "3rd": "Q89"}


def ordinal_half_life(label: str) -> str | None:
    """'first half-life' → t½α (Q59), 'second half-life' → t½β (Q60), 'third' → t½γ (Q89):
    the phases of a retention function as toxicology names them (Pfab_1996, thiomersal:
    2.2 and 40.5 days). None unless the label is a half-life with exactly one such word."""
    if not _HL_LABEL_RE.search(label or ""):
        return None
    hits = {c for w, c in _ORDINAL.items() if re.search(rf"\b{w}\b", label or "", re.I)}
    return hits.pop() if len(hits) == 1 else None


def relink_by_unit(pid: str, label: str, unit: str, onto: dict) -> tuple[str | None, str]:
    """(new Q-code, reason) when a toxin row's printed unit contradicts the code it linked to
    and the label says what it is; (None, '') otherwise.

    time       + a half-life word        → its phase half-life (_half_life_code) or Q57
    1/time     + a rate word or 'clearance' → Q47 (Q50 when the label says urine/faeces)
    mass/time  + an excretion word        → None with a reason: an excretion RATE is an
                                            observation, not a model parameter (caller drops)
    """
    from pharmacolib.pk import scholarv2 as v2
    udim = v2._unit_pint_dim(unit)
    # 'ku' is the bioaccumulation uptake from the medium (L g⁻¹ d⁻¹), printed with or without
    # its unit (Lanctôt_2017: ku 32.4, no unit) — never a body rate constant unless in 1/time
    if (re.fullmatch(r"\s*k\s*_?\s*u\s*(?:\(.*\))?\s*", label or "", re.I)
            and udim != v2._ureg().get_dimensionality("1/[time]")):
        return "DROP", ("the uptake rate from the exposure medium (bioaccumulation), not a "
                        "body toxicokinetic parameter")
    # a half-life word never names a clearance, volume or rate, whatever unit came with it
    # (Morris_1990 'clearance half-times' = 28 d linked CL before its unit was known)
    if _HL_LABEL_RE.search(label or "") and pid not in _HALF_LIFE_IDS:
        hl = ordinal_half_life(label) or v2._half_life_code(v2._norm(v2._norm_label_token(label)))
        return (hl if hl in onto["id_row"] else "Q57"), "a half-life by its label"
    # Q50 is excretion into urine/faeces; a lung or tissue 'clearance rate constant' is the
    # elimination rate of that pool (Shinohara_2017 NiO D linked Q50, NiO A–C Q47)
    if pid == "Q50" and not _EXCRETED_RE.search(label or ""):
        return "Q47", "a pool's clearance rate constant, not excretion into urine or faeces"
    pdim = v2._ontology_pint_dim(pid, onto) if pid not in (v2.NIL_ID, v2.EQVAR_ID) else None
    if udim is None or (pdim is not None and udim == pdim):
        return None, ""
    ureg = v2._ureg()
    time, per_time = ureg.get_dimensionality("[time]"), ureg.get_dimensionality("1/[time]")
    mass_per_time = ureg.get_dimensionality("[mass]/[time]")
    if udim == time and _HL_LABEL_RE.search(label or ""):
        hl = v2._half_life_code(v2._norm(v2._norm_label_token(label)))
        new = hl if hl in onto["id_row"] else "Q57"
        return new, f"a half-life printed in {unit!r}"
    if udim == per_time and (_RATE_LABEL_RE.search(label or "") or
                             re.search(r"clearance", label or "", re.I)):
        return ("Q50" if _EXCRETED_RE.search(label) else "Q47"), f"a rate constant in {unit!r}"
    vol_per_mass_time = ureg.get_dimensionality("[length]**3/[mass]/[time]")
    if udim == vol_per_mass_time and re.search(r"\bku\b|uptake", label or "", re.I):
        return "DROP", (f"a water-uptake rate in {unit!r} (bioaccumulation from the medium), "
                        f"not a body toxicokinetic parameter")
    if udim == mass_per_time and _EXCRETED_RE.search(label or ""):
        return "DROP", f"an excretion rate in {unit!r} — an observation, not a model parameter"
    return None, ""
