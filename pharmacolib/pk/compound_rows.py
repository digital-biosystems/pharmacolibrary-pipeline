"""Which molecule a transcribed parameter row describes — the parent, or metabolite *i*.

A parent–metabolite paper prints both molecules' parameters in one table, and transcribe
records each row with ``compound: ''`` unless the table itself was split per compound. Interpret
then keyed every row on ``('', Q-code)``, so the metabolite's CL and V collided with the
parent's and were dropped as duplicates: clopidogrel Jung_2024 lost ``V m1``, ``CLm1``,
``CLm2`` and ``Q m2`` that way, and ``V p2`` (the carboxylic acid's peripheral volume) became
the parent's third compartment.

:func:`assign_row_compounds` fills that tag from the row label alone, deterministically, before
interpret groups the rows. Only rows transcribe left untagged are touched, and a row resolved
to the PARENT stays untagged — the engineer already binds an untagged parameter to the measured
compound (``engineer_agent._bind_for_compound``), so single-compound behaviour is unchanged.

Rules, strongest first (the first that fires decides):

``name``          the label names the compound: its full name, or a token of it that is
                  distinctive against the other compounds ('σ H4', 'RUV Doxorubicinol',
                  'σ carbo' → 'carboxylic').
``m_index``       an explicit metabolite index: 'M1', 'OMZ-M2' → the i-th metabolite (or the
                  one whose own name is 'M<i>').
``m_suffix``      a PK symbol with a metabolite suffix: 'CLm1', 'V m1', 'Q m2', 'CLmet'; an
                  unindexed 'CLm'/'Vm' only when the paper has exactly ONE metabolite, and 'Vm'
                  only with a volume unit (otherwise it is Vmax).
``abbreviation``  a token next to a PK symbol that abbreviates exactly one compound as an
                  anchored subsequence: 'CL DEA' → N-desethylamiodarone, 'σ SDCIT' →
                  S-desmethylcitalopram, 'CL 5FUH2' → 5-fluorodihydrouracil.
``continuation``  'V p2' / 'Q p2' in a table whose previous tagged row was metabolite 2 — the
                  peripheral compartment OF that metabolite (Jung_2024's carboxylic acid).

What no label rule can resolve — bare compartment numbering such as doxorubicin Mc_2024's
V1…V4 / CL1…CL4, where only the model diagram says which belongs to which molecule — stays
untagged, exactly as before.
"""
from __future__ import annotations

import re

# Roles whose parameters a parent–metabolite model is built from. Co-administered drugs,
# biomarkers and analyte-only entries are not molecules of THIS model.
_PARENT_ROLES = {"parent", "prodrug"}
_METAB_ROLES = {"metabolite"}

# Tokens that are PK vocabulary, statistics or covariates — never a compound abbreviation.
_NOT_ABBREV = {
    "cl", "clr", "clnr", "clh", "clint", "v", "vd", "vc", "vp", "vss", "vz", "q", "k", "ka",
    "ke", "kel", "ktr", "f", "fm", "fu", "tlag", "lag", "alag", "mtt", "d1", "dur", "t", "tmax",
    "cmax", "auc", "mrt", "iiv", "iov", "bsv", "rse", "se", "sd", "cv", "ci", "sem", "eta",
    "omega", "sigma", "theta", "tv", "typ", "pop", "prop", "add", "exp", "err", "ruv", "res",
    "residual", "error", "fixed", "fix", "value", "estimate", "mean", "median", "final",
    "base", "model", "and", "on", "of", "for", "the", "in", "to", "from", "with", "by", "per",
    "effect", "wt", "bw", "bsa", "age", "sex", "crcl", "clcr", "egfr", "alb", "alt", "ast",
    "alp", "bil", "ldh", "scr", "ht", "hct", "dose", "day", "h", "hr", "min", "l", "ml", "kg",
    "mg", "ug", "ng", "mol", "umol", "nmol", "plasma", "blood", "urine", "total", "free",
    "unbound", "central", "peripheral", "periph", "depot", "gut", "liver", "hepatic",
    "apparent", "clearance", "volume", "rate", "constant", "absorption", "elimination",
    "distribution", "intercompartmental", "bioavailability", "fraction", "metabolite",
    "metabolites", "parent", "hv", "hdp", "wt", "het", "mut", "em", "im", "pm", "um", "nm",
    "nr", "r", "iv", "po", "sc", "pk", "pd", "ss", "bid", "qd", "tid", "max", "vmax", "km",
    "kin", "kout", "emax", "ec50", "ic50", "hill", "gam", "gamma", "lbw", "ffm", "ibw", "bmi",
}

# Words of a compound name that do not identify it.
_NAME_STOP = {"acid", "metabolite", "active", "inactive", "the", "of", "and", "total", "free",
              "unbound", "plasma", "sodium", "potassium", "hydrochloride", "hcl", "salt",
              "sulfate", "sulphate", "mesylate", "maleate", "phosphate", "acetate"}

# 'CLm1', 'V m1', 'Q_m2', 'CL,m', 'CLmet', 'Vm (L)'. The symbol must start the label (after an
# optional θ/TV prefix) so a covariate row naming a parameter mid-sentence does not fire.
_M_SUFFIX_RE = re.compile(
    r"^\W*(?:θ\s*|theta\s*|tv\s*)?(CL|Cl|cl|V|Vd|Q|q)\s*[_,.]?\s*(?:m|M|met|Met|MET)\s*([1-9])?"
    r"(?![a-zA-Z0-9])")
_M_INDEX_RE = re.compile(r"(?<![A-Za-z0-9])M\s?([1-9])(?![0-9])")
_LABEL_VOLUME_RE = re.compile(r"[,(]\s*(?:m?l|litre|liter)s?(?:\s*/\s*kg)?\s*\)?\s*$", re.I)
_P_CONT_RE = re.compile(r"^\W*(V|Vd|Q|CL)\s*[_,.]?\s*p\s*([1-9])(?![0-9])", re.I)
_VOLUME_UNIT_RE = re.compile(r"^\s*[\[(]?\s*(?:m?l|litre|liter|dl)s?(?:\s*/\s*kg)?\s*[\])]?\s*$",
                             re.I)
_PK_SYMBOL_RE = re.compile(r"(?<![A-Za-z])(CL|Cl|V|Vd|Q|k|K|σ|RUV|ω|F)(?![a-z])")
_TOKEN_RE = re.compile(r"[A-Za-z0-9']+")


def _alnum(s: str) -> str:
    return re.sub(r"[^a-z0-9]", "", s.lower())


def _words(name: str) -> list[str]:
    return [w for w in re.split(r"[^a-z0-9]+", name.lower()) if w]


def _molecules(screen_result: dict) -> tuple[list[str], list[str]]:
    """([other names], [metabolite names]).

    *metabolites* — the TAG TARGETS — are the metabolites that carry parameters, in the screen's
    order (which follows the paper's, and is what 'M1'/'M2' count against). *others* are every
    other compound the screen names — the parent first, then co-administered drugs, other
    parents, biomarkers, parameter-less metabolites. They are never tagged, but they must be
    CANDIDATES, or a row about them is claimed by the metabolite whose name happens to contain
    theirs: 'Midazolam' is not '1-OH midazolam', 'Tezacaftor' is not 'M1-tezacaftor', and
    'CL(SCIT)' is S-citalopram, not S-desmethylcitalopram."""
    parents, others, metabs = [], [], []
    for c in screen_result.get("compounds") or []:
        if not isinstance(c, dict) or not c.get("name"):
            continue
        name, role = str(c["name"]), str(c.get("role") or "").lower()
        if role in _METAB_ROLES and str(c.get("has_parameters")).lower() == "yes":
            metabs.append(name)
        elif role in _PARENT_ROLES:
            parents.append(name)
        else:
            others.append(name)
    for extra in (screen_result.get("dose_compound"), screen_result.get("primary_analyte")):
        if extra and extra not in parents + others + metabs:
            parents.append(str(extra))
    return parents + others, metabs


def _name_words(name: str) -> list[str]:
    return [w for w in _words(name) if w not in _NAME_STOP]


def _distinctive_tokens(names: list[str]) -> dict[str, set[str]]:
    """name → its words that no OTHER compound's name contains (≥ 2 chars, not stop words).
    'clopidogrel H4' → {'h4'}; 'O-desmethyl-tramadol' → {'desmethyl'} next to tramadol."""
    words = {n: {w for w in _name_words(n) if len(w) >= 2} for n in names}
    out = {}
    for n in names:
        others = set().union(*(words[o] for o in names if o != n)) if len(names) > 1 else set()
        out[n] = words[n] - others
    return out


def _unique_best(scored: dict[str, float]) -> str | None:
    if not scored:
        return None
    ranked = sorted(scored.items(), key=lambda kv: -kv[1])
    if len(ranked) > 1 and ranked[0][1] == ranked[1][1]:
        return None
    return ranked[0][0]


def _by_name(label: str, names: list[str],
             tokens: dict[str, set[str]]) -> str | set[str] | None:
    """The compound the label NAMES, on word boundaries, most specific first — or the SET of
    them when it names two unrelated compounds."""
    lset = set(_words(label))
    # 1. every word of the name is a word of the label; the name with MORE words wins, so
    #    'Tezacaftor-M1' is M1-tezacaftor and 'RUV Doxorubicinol' is not doxorubicin.
    full = {n: set(ws) for n in names if (ws := _name_words(n)) and set(ws) <= lset}
    if full:
        # drop a name nested in a longer matched one; two that remain are a transfer
        # ('Clearance from brexpiprazole to DM-3412') and resolve_label reports it as such
        kept = {n for n, ws in full.items() if not any(ws < o for m, o in full.items() if m != n)}
        return kept.pop() if len(kept) == 1 else kept
    # 2. the name run together with a neighbour ('σ2MEGX'), accepted only when no LETTER
    #    continues it on either side — 'SN38G' is not SN38.
    flat = _alnum(label)
    glued = {}
    for n in names:
        a = _alnum(n)
        if len(a) < 4:
            continue
        for m in re.finditer(re.escape(a), flat):
            before = flat[m.start() - 1] if m.start() else ""
            after = flat[m.end()] if m.end() < len(flat) else ""
            if not before.isalpha() and not after.isalpha():
                glued[n] = float(len(a))
    if glued:
        return _unique_best(glued)
    # 3. a distinctive word of exactly one name, or a ≥4-letter prefix of one ('σ carbo')
    hits = set()
    for n in names:
        for t in lset:
            for w in tokens.get(n, ()):
                # a word short and letter-only ('ara' of f-ara-ATP) is too generic to name a
                # compound on its own; 'h4', 'm1', 'megx', 'carboxylic' are not
                if not (len(w) >= 4 or any(ch.isdigit() for ch in w)):
                    continue
                if t == w or (len(t) >= 4 and t.isalpha() and w.startswith(t)):
                    hits.add(n)
    return next(iter(hits)) if len(hits) == 1 else None


def _abbrev_score(abbr: str, name: str) -> float | None:
    """Anchored subsequence match of *abbr* in *name*: the first letter must start a word of
    the name, then every further letter appears in order. A trailing digit the name does not
    spell ('H2' of dihydro) may go unmatched. Score = abbreviation length / name length, so the
    SHORTER name that still spells it wins ('SCIT' → S-citalopram over S-desmethylcitalopram)."""
    a = _alnum(abbr)
    core = a.rstrip("0123456789")
    if sum(ch.isalpha() for ch in core) < 3:
        return None
    flat = _alnum(name)
    starts, pos = {0}, 0
    for w in _words(name):
        i = flat.find(w, pos)
        if i >= 0:
            starts.add(i)
            pos = i + len(w)
    for s in sorted(starts):
        if flat[s] != a[0]:
            continue
        j, ok = s + 1, True
        for n, ch in enumerate(a[1:], start=1):
            k = flat.find(ch, j)
            if k < 0:
                if ch.isdigit() and n >= len(core):
                    continue
                ok = False
                break
            j = k + 1
        if ok:
            return len(core) / max(len(flat), 1)
    return None


def _by_abbreviation(label: str, names: list[str]) -> set[str]:
    """Compounds abbreviated in the label, each capitalised token resolved on its own — so
    'CL HCQ_DesCQ' yields BOTH hydroxychloroquine and desethylchloroquine (a transfer)."""
    if not _PK_SYMBOL_RE.search(label):
        return set()
    out = set()
    for tok in _TOKEN_RE.findall(label.replace("_", " ")):
        t = tok.strip("'")
        tl = t.lower()
        if tl in _NOT_ABBREV or len(tl) < 2 or len(tl) > 8 or sum(c.isalpha() for c in t) < 2:
            continue
        # an abbreviation is written in capitals ('DEA', 'SDCIT', '5FUH2'), not a lower-case word
        if sum(c.isupper() for c in t) < 2:
            continue
        hit = _unique_best({n: sc for n in names if (sc := _abbrev_score(t, n)) is not None})
        if hit:
            out.add(hit)
    return out


def _metab_by_index(i: int, metabs: list[str]) -> str | None:
    named = [m for m in metabs if f"m{i}" in _words(m)]
    if len(named) == 1:
        return named[0]
    return metabs[i - 1] if 1 <= i <= len(metabs) else None


def _row_key(source: str) -> tuple[str, int]:
    m = re.match(r"(.*?):row(\d+)", str(source or ""))
    return (m.group(1), int(m.group(2))) if m else (str(source or ""), 0)


def resolve_label(label: str, unit: str, others: list[str], metabs: list[str],
                  tokens: dict[str, set[str]] | None = None) -> tuple[str | None, str | None]:
    """(compound, rule) for one row label; (None, None) when no rule fires, and
    (None, 'transfer') when the label names TWO molecules ('CL OMZ-M2', 'CL HCQ_DesCQ') — a
    formation/conversion term, which belongs to the link, not to either compound."""
    names = list(others) + metabs
    if tokens is None:
        tokens = _distinctive_tokens(names)
    base = label.split(" — ", 1)[0]
    col = label.split(" — ", 1)[1] if " — " in label else ""

    hits: list[tuple[str, str]] = []
    n = _by_name(base, names, tokens) or (_by_name(col, names, tokens) if col else None)
    if isinstance(n, set):
        return None, "transfer"
    if n:
        hits.append((n, "name"))
    m = _M_INDEX_RE.search(base)
    if m and metabs:
        hit = _metab_by_index(int(m.group(1)), metabs)
        if hit:
            hits.append((hit, "m_index"))
    m = _M_SUFFIX_RE.match(base)
    if m and metabs:
        sym, idx = m.group(1), m.group(2)
        rest = base[m.end():]
        # an unindexed 'Vm' is Vmax unless something says volume: a volume unit (in the unit
        # field or printed in the label — 'Vm/F, L'), or the /F (/fm) of an apparent volume,
        # which a Vmax never carries ('V m /F m', Ngo_2020)
        vol_ok = (not sym.lower().startswith("v") or idx
                  or _VOLUME_UNIT_RE.match(unit or "")
                  or re.match(r"\s*/\s*f", rest, re.I)
                  or _LABEL_VOLUME_RE.search(base))
        if vol_ok:
            if idx:
                hit = _metab_by_index(int(idx), metabs)
                if hit:
                    hits.append((hit, "m_suffix"))
            elif len(metabs) == 1:
                hits.append((metabs[0], "m_suffix"))
    hits += [(a, "abbreviation") for a in sorted(_by_abbreviation(base, names))]
    if not hits:
        return None, None
    if len({c for c, _ in hits}) > 1:
        return None, "transfer"
    return hits[0]


def _position(label: str, comp: str, names: list[str] | None = None) -> int:
    """Where *comp* is first named in *label* — its full name, a word of it, or an anchored
    abbreviation token ('HCQ', 'DesCQ') — or -1."""
    low = label.lower()
    ws = _name_words(comp)
    hits = [re.search(rf"(?<![a-z0-9]){re.escape(w)}(?![a-z0-9])", low) for w in ws]
    if ws and all(hits):                        # every word of the name — not 'dm' of DM-3411
        return min(h.start() for h in hits)
    for m in _TOKEN_RE.finditer(label.replace("_", " ")):
        t = m.group(0)
        if t.lower() in _NOT_ABBREV or sum(c.isupper() for c in t) < 2:
            continue
        # the name this token abbreviates BEST ('DesCQ' → desethylchloroquine, not
        # didesethylchloroquine), as in _by_abbreviation
        best = _unique_best({n: sc for n in (names or [comp])
                             if (sc := _abbrev_score(t, n)) is not None})
        if best == comp:
            return m.start()
    return -1


_EDGE_RE = re.compile(r"\bcl|clearance|\bk\b|\bk[_ ]?\d|rate constant|formation|conversion|"
                      r"\bfm\b|fraction", re.I)
_RATIO_RE = re.compile(r"\bratio\b|\bcmax\b|\bauc\b|\bmr\b|metabolic ratio", re.I)


def resolve_transfer(label: str, others: list[str],
                     metabs: list[str]) -> tuple[str | None, str | None]:
    """A label naming two molecules is an edge between them. Parent first, metabolite second
    ('Clearance from brexpiprazole to DM-3412 (CLM1)', 'CL HCQ_DesCQ', 'CL OMZ-M2') is the
    metabolite's FORMATION → (metabolite, 'formation'); metabolite first, parent second is
    back-conversion → (metabolite, 'back_conversion'). Anything else → (None, 'transfer')."""
    base = label.split(" — ", 1)[0]
    # only an EDGE quantity is formation / back-conversion: a clearance or a rate. A ratio
    # naming both molecules ('Cmax ratio CAM:CLO', 'AUC M/P') is a comparison, not an edge.
    if not _EDGE_RE.search(base) or _RATIO_RE.search(base):
        return None, "transfer"
    names = list(others) + metabs
    found = []
    for n in names:
        pos = _position(base, n, names)
        if pos >= 0:
            found.append((pos, n))
    m = _M_INDEX_RE.search(base)
    if m and metabs:
        hit = _metab_by_index(int(m.group(1)), metabs)
        if hit and hit not in [n for _, n in found]:
            found.append((m.start(), hit))
    found = sorted(found)
    # nested names (tezacaftor inside M1-tezacaftor) collapse onto the longer one
    uniq = []
    for pos, n in found:
        # the SAME words matched twice ('tezacaftor' inside 'M1-tezacaftor' at one position)
        if not any(n != o and po == pos and set(_name_words(n)) < set(_name_words(o))
                   for po, o in found):
            if n not in [u for _, u in uniq]:
                uniq.append((pos, n))
    if len(uniq) == 2:
        (_, a), (_, b) = uniq
        if a not in metabs and b in metabs:
            return b, "formation"
        if a in metabs and b not in metabs:
            return a, "back_conversion"
    return None, "transfer"


_M_MARK_RE = re.compile(
    r"^(\W*(?:θ\s*|theta\s*|tv\s*)?(?:CL|Cl|cl|V|Vd|Q|q))(\s*[_,.]?\s*(?:m|M|met|Met|MET)\s*[1-9]?)"
    r"(?![a-zA-Z0-9])")


def link_label(label: str, rule: str | None, names: list[str]) -> str | None:
    """The row label with its COMPOUND MARKER removed, for the ontology linker to retry on
    when the verbatim label does not link: 'CLm1 (L/h)' → 'CL (L/h)', 'V p2' → 'V p',
    'CL M1 /F' → 'CL /F', 'Vd DEA , L/kg' → 'Vd , L/kg'. None when nothing was removed."""
    base = label.split(" — ", 1)[0]
    out = base
    if rule == "m_suffix":
        out = _M_MARK_RE.sub(r"\1", base, count=1)
    elif rule == "m_index":
        out = re.sub(r"[-_ ]?(?<![A-Za-z0-9])M\s?[1-9](?![0-9])", "", base, count=1)
    elif rule == "continuation":
        out = re.sub(r"^(\W*(?:V|Vd|Q|CL)\s*[_,.]?\s*p)\s*[1-9]", r"\1", base, count=1, flags=re.I)
    elif rule in ("formation", "back_conversion"):
        kind = "formation" if rule == "formation" else "back-conversion"
        if re.search(r"\bk\b|rate constant|\bk[_ ]?f", base, re.I):
            return f"{kind} rate constant"
        if re.search(r"\bcl|clearance", base, re.I):
            return f"{kind} clearance"
        return None
    elif rule == "abbreviation":
        for tok in _TOKEN_RE.findall(base.replace("_", " ")):
            if tok.lower() not in _NOT_ABBREV and any(_abbrev_score(tok, n) for n in names):
                out = re.sub(r"(?<![A-Za-z0-9])" + re.escape(tok) + r"(?![A-Za-z0-9])", "", out)
    out = re.sub(r"\s{2,}", " ", out).strip()
    return out if out != base and re.search(r"[A-Za-z]", out) else None


def assign_row_compounds(records: list[dict], screen_result: dict) -> tuple[list[dict], list[str]]:
    """Copy of *records* with ``compound`` filled for metabolite rows, plus interpret flags.

    A no-op (records returned as-is) unless the screen lists at least one metabolite that
    carries parameters."""
    others, metabs = _molecules(screen_result)
    if not metabs:
        return records, []
    tokens = _distinctive_tokens(others + metabs)
    out, counts, rules = [], {}, {}
    ctx: dict[str, str | None] = {}              # table → metabolite of the last tagged row
    order = sorted(range(len(records)), key=lambda i: _row_key(records[i].get("source")))
    resolved: dict[int, tuple[str, str | None]] = {}
    rules_by_row: dict[int, str] = {}
    for i in order:
        r = records[i]
        if str(r.get("compound") or "").strip() or r.get("compound_rule") == "llm":
            continue                  # already decided (transcribe, or row_roles' LLM verdict)
        label = str(r.get("label_verbatim") or "")
        table = _row_key(r.get("source"))[0]
        comp, rule = resolve_label(label, str(r.get("unit_verbatim") or ""), others, metabs,
                                   tokens)
        if rule == "transfer":
            comp, rule = resolve_transfer(label, others, metabs)
        if comp is None:
            m = _P_CONT_RE.match(label.split(" — ", 1)[0])
            cur = ctx.get(table)
            if m and cur and cur in metabs and metabs.index(cur) + 1 == int(m.group(2)):
                comp, rule = cur, "continuation"
        if comp is not None:
            ctx[table] = comp if comp in metabs else None
        if comp in metabs:
            resolved[i] = (comp, link_label(label, rule, others + metabs))
            rules_by_row[i] = rule
            counts[comp] = counts.get(comp, 0) + 1
            rules[rule] = rules.get(rule, 0) + 1
    for i, r in enumerate(records):
        if i not in resolved:
            out.append(r)
            continue
        comp, ll = resolved[i]
        extra = {"compound_rule": rules_by_row.get(i)}
        if ll:
            extra["label_link"] = ll
            # 'V p2' after metabolite 2 is THAT metabolite's peripheral volume, while the
            # ontology reads 'Vp2' as a second peripheral (Q77): link on the stripped label first
            if rules_by_row.get(i) in ("continuation", "formation", "back_conversion"):
                # a formation edge's label names a clearance ('Clearance from X to Y') and
                # would link as the parent's CL; its meaning is the edge
                extra["label_link_first"] = True
        out.append({**r, "compound": comp, **extra})
    flags = []
    if counts:
        flags.append("compound tags: " + ", ".join(f"{n} row(s) → {c}" for c, n in counts.items())
                     + " (" + ", ".join(f"{k} {v}" for k, v in sorted(rules.items())) + ")")
    return out, flags


_V_GENERAL, _V_CENTRAL = "Q61", "Q63"
_V_PERIPHERAL = {"Q64", "Q77", "Q82", "Q78"}


def normalise_metabolite_volumes(params: list[dict], metabs: list[str]) -> list[str]:
    """Per metabolite, the counterpart of interpret's 1C volume rule: a metabolite that has a
    peripheral volume is multi-compartment, so its bare 'V' (Q61, what 'V m2' links to once
    the marker is removed) is the CENTRAL volume, Q63. In place; returns interpret flags."""
    flags = []
    for m in metabs:
        mine = [p for p in params if p.get("compound") == m]
        ids = {p.get("parameter_id") for p in mine}
        # 'V p2' of metabolite 2 links to the SECOND peripheral volume (Q77, 'Vp2'), but the 2 is
        # the molecule's index: a molecule has no second peripheral compartment without a first
        for second, first in (("Q77", "Q64"), ("Q78", "Q82")):
            if second in ids and first not in ids:
                for p in mine:
                    if p.get("parameter_id") == second:
                        p["parameter_id"] = first
                        p["parameter_name"] = p["name"] = "V2" if first == "Q64" else "V2/F"
                        flags.append(f"metabolite volume: {p.get('label_verbatim')!r} "
                                     f"{second}→{first} for {m} — its only peripheral volume is "
                                     f"its first; the 2 numbers the molecule")
                ids = (ids - {second}) | {first}
        if ids & _V_PERIPHERAL:
            if _V_CENTRAL in ids:
                continue
            src, dst, why = _V_GENERAL, _V_CENTRAL, "it has a peripheral compartment, so V is " \
                                                     "the central volume"
        else:
            # 1-compartment: a 'central' volume is THE volume, as interpret's 1C rule says
            if _V_GENERAL in ids:
                continue
            src, dst, why = _V_CENTRAL, _V_GENERAL, "it is 1-compartment, so its central " \
                                                     "volume is its only volume"
        for p in mine:
            if p.get("parameter_id") == src:
                p["parameter_id"] = dst
                p["parameter_name"] = p["name"] = "V1" if dst == _V_CENTRAL else "V"
                flags.append(f"metabolite volume: {p.get('label_verbatim')!r} {src}→{dst} for "
                             f"{m} — {why}")
    return flags
