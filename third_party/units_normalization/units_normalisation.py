from __future__ import annotations

import re
from collections import Counter

# pandas is used ONLY by the optional sample_units_* corpus helpers; imported lazily there
# so the core normaliser (standardise_unit_string / normalise_unit_with_split) is stdlib-only.

# -----------------------------------------------------------------------------
# UNIT synonyms and normalisations
# -----------------------------------------------------------------------------

UNIT_SYNONYMS = {
" kg ": [" kilogram " , " kilograms "] ,
" g ": [" gram " , " grams "] ,
" mg ": [" milligram " , " milligrams "] ,
"µg ": [" micrograms " , " micro g " , " microg " , " microgram " , "µg " , " mug ", " mcg ", " ug "] ,
" ng ": [" nanogram " , " nanograms "] ,
" pg ": [" picogram " , " picograms "] ,
" nM ": [" nmol " , " nanomol "] ,
" mM ": [" mmol " , " milimol "] ,
"µM ": [" mumol " , " micromol " , " micromols " , " micro mol ", " micro-mol ", " mumol " , "µmol " , "µmol " , "µM ", " uM ", " um "] ,
" pM ": [" pmol " , " pmols " , " picomol "],

" l ": [" liters " , " litre " , " liter " , " litres "] ,
" dl ": [" deciliter " , " deciliters " , " dliter "] ,
" ml ": [" milliliter " , " millilitre " , " milliliters " , " millilitres " , " mliter "] ,
" nl ": [" nanoliter " , " nanolitre " , " nanoliters "] ,
"µl ": [" microliters " , " microlitre ", " microliter " , " micro l " , " microl " , "µl " , " ul "] ,

" month ": [" months "] ,
" d ": [" days " , " day "] ,
" h ": [" hr " , " hrs " , " hour " , " hours "] ,
" min ": [" minutes " , " minute " , " mins "] ,
" s ": [" sec "] ,
" ms ": [" milisec " , " miliseconds " , " msec "] ,

".": [" x " , "*" , "×", "∗", "⁎", "•", "•" ,"･", "⋅", "·", "∙","･", "･"] ,
"%": [" percent " , " percentage "] ,
"IU": ["iu", "IU", "international units"],
}
# Multiplication-operator characters that must be consumed BEFORE tokenising, so they
# never survive as a stray '[.]' token (they map to the '·' separator).
_MULT_OPS_RE = re.compile(r"[*×∗⁎•･⋅∙]")

UNIT_MAGNITUDES = {
" TIME ": [" ms " , " s " , " min " , " h " , " d " , " month "] ,
" MASS ": [" ng " , "µg " , " mg " , " g " , " kg " , " pg "] ,
" VOLUME ": [" nl " , "µl " , " ml " , " l " , " dl "] ,
" CONCENTRATION ": [" pM " , " nM " , "µM " , " mM " , " M "] ,
" PERCENTAGE ": ["%"] ,
}

ZERO_EXP_RE = re.compile(r"(?:\^?\s*[−\-]?\s*0|\u2070)$")
DECIMAL_RE = DECIMAL_RE = re.compile(r"\d+\.\d+")
NON_DECIMAL_DOT_RE = re.compile(r"\.")
HYPHEN_BETWEEN_UNITS_RE = re.compile(r"(?<=[A-Za-zµμ%])-(?=[A-Za-zµμ%])")
# Attach a leading number to the immediately following unit token (keeps decimals)
NUM_ATTACH_UNIT_RE = re.compile(
    r"(?:^|(?<=\s)|(?<=·)|(?<=/))"      # token boundary
    r"(\d+(?:\.\d+)?)\s*"               # number (int or decimal)
    r"([A-Za-zµμ%][A-Za-z0-9µμ%]*(?:\^\s*[−\-]?\s*\d+)?)"  # unit(+optional ^exp)
)
_NUMERIC_LEADING_TOKEN = re.compile(r"^\d+(?:\.\d+)?[A-Za-zµμ%]")
_EXP_ONLY_TOKEN = re.compile(r"^\^\s*[−\-]?\s*\d+$")
TRAILING_EXP_RE = re.compile(r"\^\s*([−\-]?\s*\d+)\s*$")
NEG_ONE_NO_CARET_RE = re.compile(r"\s*[−\-]\s*1\s*$")
_SPLIT_DELIMS = re.compile(r"\s*(?:;|:|,|\bor\b|\band\b|\|)\s*", flags=re.I)
_BRACKETS = re.compile(r"[\(\)\[\]\{\}]")
_BASE_UNIT_RE = re.compile(r"^(\d+(?:\.\d+)?)?([A-Za-zµμ%][A-Za-z0-9µμ%]*?)$")
# Dimension words (from the ontology `units` column) must never be unglued into unit
# letters (e.g. 'mass' → 'm'+'ass'). This module normalises unit INSTANCES; dimension
# templates are handled by a separate dimension layer (see interpret Step 8).
_DO_NOT_SPLIT_RAW = ["zero_hour", "mass", "volume", "time", "concentration",
                     "amount", "dose", "length", "area"]

# --- Helpers to normalise text and build a synonym map ---
# --- 1) Clean your dicts (strip spaces, lower-case for lookup) ---
def clean_unit_dicts(UNIT_SYNONYMS):
    cleaned = {}
    for canon, syns in UNIT_SYNONYMS.items():
        canon_clean = canon.strip()
        cleaned[canon_clean] = [s.strip() for s in syns]
    return cleaned

UNIT_SYNONYMS = clean_unit_dicts(UNIT_SYNONYMS)

# Build a lookup from normalised synonym -> canonical token
def _norm(s: str) -> str:
    s = s.replace("μ", "µ").replace("−", "-")
    s = re.sub(r"\s+", " ", s.strip())
    return s.lower()

DO_NOT_SPLIT_TOKENS = { _norm(t) for t in _DO_NOT_SPLIT_RAW }

UNIT_MAP = {}
for canon, syns in UNIT_SYNONYMS.items():
    # keep desired casing of canonical tokens (e.g. pM, nM, µM, mM, M)
    UNIT_MAP[_norm(canon)] = canon
    for s in syns:
        UNIT_MAP[_norm(s)] = canon

# Build phrase replacements for multi-word synonyms (e.g. "micro g" -> "µg")
PHRASE_REPL = []
for canon, syns in UNIT_SYNONYMS.items():
    for s in syns:
        if " " in s.strip():
            pat = re.compile(rf"\b{_norm(s)}\b")
            PHRASE_REPL.append((pat, canon))


# --- Clean magnitudes and build category maps ---
def _clean_magnitudes(UNIT_MAGNITUDES):
    out = {}
    for cat, toks in UNIT_MAGNITUDES.items():
        out[cat.strip().upper()] = [t.strip() for t in toks]
    return out

UNIT_MAGNITUDES = _clean_magnitudes(UNIT_MAGNITUDES)

# default category order (TIME before MASS so 'h' sorts before 'mg')
DEFAULT_CATEGORY_ORDER = ["TIME", "MASS", "VOLUME", "CONCENTRATION", "PERCENTAGE"]
_CAT_INDEX = {c: i for i, c in enumerate(DEFAULT_CATEGORY_ORDER)}

# map unit -> category and magnitude index within category
_UNIT_TO_CAT = {}
_MAG_INDEX = {}
for cat, toks in UNIT_MAGNITUDES.items():
    _MAG_INDEX[cat] = {_norm(t): i for i, t in enumerate(toks)}
    for t in toks:
        _UNIT_TO_CAT[_norm(t)] = cat

def _token_category_info(tok: str, unit_category_map=None, category_order=None):
    """Return (cat_idx, mag_idx, canon_lower, exp_int) for sorting."""
    unit_category_map = unit_category_map or _UNIT_TO_CAT
    cat_index_map = {c: i for i, c in enumerate(category_order)} if category_order else _CAT_INDEX

    base, exp = _split_exp(tok)
    letters = _unit_letters(base)
    canon = _canon_token(letters)              # canonicalise synonyms
    norm = _norm(canon)
    cat = unit_category_map.get(norm, "ZZ_OTHER")
    cat_idx = cat_index_map.get(cat, 10**6)
    mag_idx = _MAG_INDEX.get(cat, {}).get(norm, 10**6)
    try:
        exp_int = int(exp) if exp is not None else 0
    except Exception:
        exp_int = 0
    return (cat_idx, mag_idx, canon.lower(), exp_int, tok)


# Build a list of known unit tokens (lowercased, µ-normalised) for splitting
_UNIT_SPLIT_TOKENS = set()
for canon, syns in UNIT_SYNONYMS.items():
    _UNIT_SPLIT_TOKENS.add(_norm(canon))
    for s in syns:
        _UNIT_SPLIT_TOKENS.add(_norm(s))
for cat, toks in UNIT_MAGNITUDES.items():
    for t in toks:
        _UNIT_SPLIT_TOKENS.add(_norm(t))

# Fill common gaps if not already present
_UNIT_SPLIT_TOKENS.update(map(_norm, [
    "mg", "ug", "ng", "ml", "mL", "L", "m", "min", "hr", "h", "s", "ms"
]))

# Sort longest-first for greedy matching
_UNIT_SPLIT_LIST = sorted(_UNIT_SPLIT_TOKENS, key=len, reverse=True)

#####

_EXP_AT_START = re.compile(r"^\^\s*[−\-]?\s*\d+")

def _unglue_units_in_token(tok: str) -> list[str]:
    """
    Split glued strings like 'hng' -> ['h', 'ng'] or 'µgml^-1' -> ['µg', 'ml^-1'].
    Assumes tok has no spaces/· already. Works on lowercased/µ-normalised text.
    """
    s = tok
    out = []
    i = 0
    n = len(s)

    while i < n:
        # If an exponent starts here, append it to previous token (if any)
        if s[i] == '^' and out:
            m = _EXP_AT_START.match(s[i:])
            if m:
                out[-1] += m.group(0)
                i += m.end()
                continue

        matched = False
        for u in _UNIT_SPLIT_LIST:
            if s.startswith(u, i):
                j = i + len(u)
                # pull a trailing exponent (if any) into this unit
                m = _EXP_AT_START.match(s[j:])
                if m:
                    out.append(s[i:j + m.end()])
                    i = j + m.end()
                else:
                    out.append(s[i:j])
                    i = j
                matched = True
                break
        if matched:
            continue

        # Fallback: no known unit starts here. Consume a MAXIMAL run of letters as ONE
        # token (never shred an unknown word char-by-char into [li]·[mi] garbage — that
        # produced bug #1). Non-letters advance singly.
        if s[i].isalpha() or s[i] in "µμ%":
            j = i
            while j < n and (s[j].isalpha() or s[j] in "µμ%"):
                j += 1
            out.append(s[i:j])
            i = j
        else:
            if out:
                out[-1] += s[i]
            else:
                out.append(s[i])
            i += 1

    return out


def _canon_token(tok: str) -> str:
    key = _norm(tok)                       # your existing normaliser
    return UNIT_MAP.get(key, tok.strip().lower())
# --- 2) The normaliser ---
_power_suffix = re.compile(r"\^(-?\d+)$")  # matches '^k' at end (k may be negative)
_super_zero_suffix = re.compile(r"[⁰]+$")  # one or more superscript zeros at end

def choose_candidate(cands, how="first"):
    if not cands:
        return ""
    if how == "with_slash":
        for c in cands:
            if "/" in c:
                return c
        return cands[0]
    elif how == "longest":
        return max(cands, key=len)
    else:
        return cands[0]


def _protect_decimals(text):
    mapping = {}
    def repl(m):
        key = f"__DEC_{len(mapping)}__"
        mapping[key] = m.group(0)
        return key
    return DECIMAL_RE.sub(repl, text), mapping

def _restore_decimals(text, mapping):
    for k, v in mapping.items():
        text = text.replace(k, v)
    return text

def _fmt_tok_bracketed(tok: str) -> str:
    m = TRAILING_EXP_RE.search(tok)
    if m:
        exp = m.group(1).replace(" ", "")
        base = TRAILING_EXP_RE.sub("", tok).strip()
        return f"[{base}]^{exp}"
    return f"[{tok}]"

def _format_tokens_bracketed(
    num_tokens,
    den_tokens,
    *,
    single_divide: bool = True,
    group_brackets: bool = True,
    sort_tokens: bool = True,
    sort_strategy: str = "category",
    unit_category_map: dict | None = None,
    category_order: list[str] | None = None,
) -> str:
    """
    Render bracketed units with exactly one '/', and only wrap a side in an
    outer group [ ... ] if that side contains >1 token. If there is no
    denominator, never add an outer group to the numerator.
    """
    # Optional sorting
    if sort_tokens:
        num_tokens = _sort_tokens(list(num_tokens), strategy=sort_strategy,
                                  unit_category_map=unit_category_map, category_order=category_order)
        den_tokens = _sort_tokens(list(den_tokens), strategy=sort_strategy,
                                  unit_category_map=unit_category_map, category_order=category_order)

    # Per-token rendering (each token stays like [mg] or [h]^{−1})
    num_inner = " · ".join(_fmt_tok_bracketed(t) for t in num_tokens if t) if num_tokens else ""
    den_inner = " · ".join(_fmt_tok_bracketed(t) for t in den_tokens if t) if den_tokens else ""

    # If there is a denominator, decide grouping side-by-side
    if den_inner:
        num_group = num_inner
        den_group = den_inner
        if group_brackets:
            if len(num_tokens) > 1:
                num_group = f"[{num_inner}]"
            if len(den_tokens) > 1:
                den_group = f"[{den_inner}]"

        return f"{num_group} / {den_group}" if num_inner else f"[1] / {den_group}"

    # No denominator → never add an outer group to the numerator
    return num_inner





def _split_exp(tok: str):
    m = TRAILING_EXP_RE.search(tok)
    if not m:
        return tok, None
    exp = m.group(1).replace(" ", "")
    base = TRAILING_EXP_RE.sub("", tok).strip()
    return base, exp

def _unit_letters(base: str) -> str:
    m = _BASE_UNIT_RE.match(base)
    return m.group(2) if m else base

def _token_sort_key(tok: str):
    base, exp = _split_exp(tok)
    letters = _unit_letters(base).lower()
    return (letters, exp or "", tok)

def _sort_tokens(tokens, *, strategy="alpha", unit_category_map=None, category_order=None):
    if len(tokens) <= 1:
        return tokens
    if strategy == "category":
        return sorted(tokens, key=lambda t: _token_category_info(t, unit_category_map, category_order))
    # default alpha fallback
    return sorted(tokens, key=_token_sort_key)


# --- Cancellation across numerator/denominator (handles exponents) ---
def _accumulate(tokens):
    acc = Counter()
    for tok in tokens:
        base, exp = _split_exp(tok)
        e = int(exp) if exp is not None else 1
        acc[_canon_token(base)] += e
    return acc

def _cancel(num_tokens, den_tokens):
    num_acc = _accumulate(num_tokens)
    den_acc = _accumulate(den_tokens)
    new_num, new_den = [], []
    for base in set(num_acc) | set(den_acc):
        net = num_acc[base] - den_acc[base]
        if net > 0:
            new_num.append(base if net == 1 else f"{base}^{net}")
        elif net < 0:
            k = -net
            new_den.append(base if k == 1 else f"{base}^{k}")
    return new_num, new_den

# --- Core standardiser with fraction-of-fraction handling & cancellation ---
def standardise_unit_string(
        u: str,
        *,
        denom_joiner: str = "·",  # <-- restored for compatibility
        bracketed: bool = True,
        single_divide: bool = True,
        group_brackets: bool = True,
        sort_tokens: bool = True,
        sort_strategy: str = "alpha",
        unit_category_map: dict | None = None,
        category_order: list[str] | None = None,
) -> str:
    """
    Standardise units, enforce a single division, canonicalise order, and
    cancel common factors (including integer exponents). Group brackets only
    when a denominator exists.
    """
    if not isinstance(u, str) or not u.strip():
        return ""

    raw = u

    # 0) Messy delimiter split (e.g., ';' ':' etc.) → choose best fragment
    if _SPLIT_DELIMS.search(raw):
        parts = [p.strip() for p in _SPLIT_DELIMS.split(raw) if p and p.strip()]
        cands = [
            standardise_unit_string(
                p,
                denom_joiner=denom_joiner,  # <-- pass through
                bracketed=bracketed,
                single_divide=single_divide,
                group_brackets=group_brackets,
                sort_tokens=sort_tokens,
                sort_strategy="category",
                unit_category_map=unit_category_map,
                category_order=category_order,
            )
            for p in parts
        ]
        for c in cands:
            if " / " in c or "/" in c:
                return c
        return max(cands, key=len) if cands else ""

    # 1) Keep a flag for fraction-of-a-fraction: (a/b)/(c/d)
    is_frac_of_frac = bool(re.search(r"\)\s*/\s*\(", raw))

    # 2) Clean + normalise
    s = raw.strip()
    s = _BRACKETS.sub(" ", s)
    s = s.replace("μ", "µ").replace("−", "-")
    s = _MULT_OPS_RE.sub("·", s)                         # '*', '×', … → multiply separator
    s = re.sub(r"(?<=\S)\s+x\s+(?=\S)", " · ", s)        # spaced 'x' as multiply
    s = re.sub(r"\bper\b", "/", s, flags=re.I)
    s = re.sub(r"[\/⁄]", "/", s)

    s = re.sub(r"(?<!\d)\.(\d+)", r"0.\1", s)
    s, dec_map = _protect_decimals(s)
    s = NON_DECIMAL_DOT_RE.sub("·", s)                   # '.' between units → multiply
    s = _restore_decimals(s, dec_map)

    s = HYPHEN_BETWEEN_UNITS_RE.sub("·", s)              # '-' between units → multiply
    s = re.sub(r"\s+", " ", s).strip().lower()

    for pat, repl in PHRASE_REPL:
        s = pat.sub(repl, s)

    s = re.sub(r"(\^\s*[−\-]?\s*\d+)(?=\s*[A-Za-zµμ%])", r"\1 · ", s)
    s = NUM_ATTACH_UNIT_RE.sub(r"\1\2", s)               # attach numbers to following unit

    # 3) Split on '/' into groups (we will reduce to ONE division)
    groups = [g.strip() for g in s.split("/")]

    # Grouping rules:
    # - fraction-of-fraction: (a/b)/(c/d)  => numerator groups [0,3], denominator groups [1,2]
    # - 4 groups w/o explicit fraction-of-fraction → pair rule (a,b) / (c,d)
    # - generic: first group numerator; the rest denominator (stacked denoms)
    if is_frac_of_frac and len(groups) >= 4:
        groups_num = [groups[0], groups[3]]
        groups_den = [groups[1], groups[2]]
    elif len(groups) == 4:
        groups_num = groups[:2]
        groups_den = groups[2:]
    else:
        groups_num = [groups[0]] if groups else []
        groups_den = groups[1:] if len(groups) > 1 else []

    # 4) Tokenise and classify, applying exponent rules
    def tokenise(text):
        prim = [t for t in re.split(r"[·\s]+", text.strip()) if t]
        merged = []

        for t in prim:
            t_norm = _norm(t)

            # --- never split these tokens ---
            if t_norm in DO_NOT_SPLIT_TOKENS:
                merged.append(t_norm)
                continue

            # keep number+unit together (e.g., 0.927m, 68kg^-1)
            if _NUMERIC_LEADING_TOKEN.match(t_norm):
                pieces = [t_norm]

            # otherwise, allow “unglue” of stuck unit letters like hng
            elif re.search(r"[A-Za-zµμ]", t_norm):
                pieces = _unglue_units_in_token(t_norm)
            else:
                pieces = [t_norm]

            # --- merge exponent-only pieces into the previous token ---
            for p in pieces:
                if _EXP_ONLY_TOKEN.match(p) and merged:
                    merged[-1] += p  # attach "^k" to the previous unit
                else:
                    merged.append(p)

        return [p for p in merged if p]

    num, den = [], []

    # numerator pass
    for g in groups_num:
        for tok in tokenise(g):
            if "^" in tok or "⁰" in tok:
                tok = ZERO_EXP_RE.sub("", tok)
            base, exp = _split_exp(tok)
            if exp is not None:
                k = exp.lstrip("-+")  # '1', '2', ...
                if exp.startswith("-"):
                    den.append(_canon_token(base) if k == "1" else f"{_canon_token(base)}^{k}")
                else:
                    num.append(_canon_token(base) if k == "1" else f"{_canon_token(base)}^{k}")
                continue
            if NEG_ONE_NO_CARET_RE.search(base):
                base = NEG_ONE_NO_CARET_RE.sub("", base).strip()
                den.append(_canon_token(base))
                continue
            num.append(_canon_token(base))

    # denominator pass
    for g in groups_den:
        for tok in tokenise(g):
            if "^" in tok or "⁰" in tok:
                tok = ZERO_EXP_RE.sub("", tok)
            base, exp = _split_exp(tok)
            if exp is not None:
                k = exp.lstrip("-+")
                if exp.startswith("-"):
                    num.append(_canon_token(base) if k == "1" else f"{_canon_token(base)}^{k}")
                else:
                    den.append(_canon_token(base) if k == "1" else f"{_canon_token(base)}^{k}")
                continue
            if NEG_ONE_NO_CARET_RE.search(base):
                base = NEG_ONE_NO_CARET_RE.sub("", base).strip()
                num.append(_canon_token(base))
                continue
            den.append(_canon_token(base))

    # 5) Cross-cancel common factors (including exponents)
    num, den = _cancel(num, den)
    # Drop empties and any residual operator tokens ('.', '·', '*', 'x') that survived
    # tokenisation (bug #2 — a multiply operator must never render as a '[.]' unit).
    _OP_ONLY = {".", "·", "*", "x", "×"}
    num = [t for t in num if t and t.strip() and _split_exp(t)[0] not in _OP_ONLY]
    den = [t for t in den if t and t.strip() and _split_exp(t)[0] not in _OP_ONLY]

    # 6) Render (single divide, bracketed tokens; group brackets only if denominator exists)
    if bracketed:
        return _format_tokens_bracketed(
            num, den,
            single_divide=single_divide,
            group_brackets=group_brackets,
        )

    # Non-bracketed legacy rendering still uses denom_joiner
    num = _sort_tokens(num)
    den = _sort_tokens(den)

    num_str = "·".join(num)
    den_str = denom_joiner.join(den)  # <-- used here
    if num_str and den_str:
        return f"{num_str}/{den_str}"
    if den_str and not num_str:
        return f"1/{den_str}"
    return num_str

# ---------- Split-aware wrapper (unchanged signature) ----------
def normalise_unit_with_split(raw: str, chooser="first", denom_joiner="·", bracketed=True):
    """
    Clean messy multi-valued unit cells (e.g., 'l); (l/kg'):
      - drop brackets
      - split on ; : , or/or |
      - standardise each fragment
      - choose one candidate by `chooser` ('first' | 'with_slash' | 'longest')
    """
    if not isinstance(raw, str) or not raw.strip():
        return ""

    s = _BRACKETS.sub(" ", raw)
    parts = [p.strip() for p in _SPLIT_DELIMS.split(s) if p and p.strip()]
    if not parts:
        return standardise_unit_string(raw, denom_joiner=denom_joiner, bracketed=bracketed)

    cands = [standardise_unit_string(p, denom_joiner=denom_joiner, bracketed=bracketed) for p in parts]

    if chooser == "with_slash":
        for c in cands:
            if " / " in c or "/" in c:
                return c
        return cands[0]
    elif chooser == "longest":
        return max(cands, key=len)
    else:
        return cands[0]

# --- Dimension layer (spec #5) -------------------------------------------------
# standardise_unit_string() answers "are two units the SAME?" (equality/aggregation).
# unit_dimension() answers "what KIND of quantity is this?" (dimensional validation) —
# e.g. is a value linked to CL/F actually volume/time? It maps each canonical base unit to
# its magnitude category and composes a dimension string comparable to the ontology's
# `units` column ('volume/time', '(mass*time)/volume', '1/time', …). A separate concern;
# do not fold it into the equality function.
_CAT_TO_DIM = {"MASS": "mass", "TIME": "time", "VOLUME": "volume",
               "CONCENTRATION": "concentration", "PERCENTAGE": "%"}


def unit_dimension(raw: str) -> str:
    """Best-effort DIMENSION of a unit string, e.g. 'l/h'→'volume/time',
    'ng·h/mL'→'(mass*time)/volume', '1/h'→'1/time', 'µM'→'concentration'.
    Unknown tokens are passed through as their canonical base. '' for empty input."""
    canon = standardise_unit_string(raw, bracketed=False)
    if not canon:
        return ""
    num_s, den_s = (canon.split("/", 1) + [""])[:2] if "/" in canon else (canon, "")

    # canonical dimension order so composed strings match the ontology convention
    # (e.g. mass*time, not time*mass)
    _dim_order = {"mass": 0, "amount": 1, "concentration": 2, "volume": 3, "time": 4, "%": 5}

    def _dims(part):
        out = []
        for tok in re.split(r"[·\s]+", part.strip()):
            if not tok:
                continue
            if tok == "1":
                out.append("1")
                continue
            base, _ = _split_exp(tok)
            cat = _UNIT_TO_CAT.get(_norm(_canon_token(base)))
            out.append(_CAT_TO_DIM.get(cat, base))
        out = [d for d in out if d]
        return sorted(out, key=lambda d: (_dim_order.get(d, 99), d))

    num = _dims(num_s)
    den = _dims(den_s)
    num_str = "*".join(num) if num else "1"
    if len(num) > 1:
        num_str = f"({num_str})" if den else num_str
    if not den:
        return num_str
    den_str = "*".join(den)
    if len(den) > 1:
        den_str = f"({den_str})"
    return f"{num_str}/{den_str}"


# --- Sense Check ---------------------------------------------------------------

def _unit_pairs(df) -> "pd.DataFrame":
    """Return (parameter_cui, parameter_units_raw, parameter_units_std) rows."""
    import pandas as pd
    out = pd.DataFrame({
        "parameter_cui": df["parameter_cui"],
        "parameter_units_raw": df["parameter_units"].fillna("").astype(str),
        "parameter_units_std": df["parameter_units_std"].fillna("").astype(str),
    })
    # keep rows where either side is non-empty
    mask = (out["parameter_units_raw"].str.strip() != "") | (out["parameter_units_std"].str.strip() != "")
    return out.loc[mask].copy()


def sample_units_global(df, n: int = 50, only_changed: bool = False, random_state: int = 42) -> "pd.DataFrame":
    """
    Sample up to n unique raw units (with their std mapping) across the whole DB.
    Set only_changed=True to focus on rows where standardisation actually changed something.
    """
    pairs = _unit_pairs(df)
    if only_changed:
        pairs = pairs[pairs["parameter_units_raw"] != pairs["parameter_units_std"]]

    # unique on the raw unit string
    pairs_uniq = pairs.drop_duplicates(subset=["parameter_units_raw"])

    n_take = min(n, len(pairs_uniq))
    return (
        pairs_uniq.sample(n=n_take, random_state=random_state)
                  .sort_values(["parameter_units_raw"])
                  .reset_index(drop=True)
    )


def sample_units_by_cui(
    df,
    per_cui: int = 5,
    n_cuis: int = 10,
    cuis=None,                         # optional explicit list of CUIs to sample from
    only_changed: bool = False,
    random_state: int = 42,
) -> "pd.DataFrame":
    """
    Stratified sample: up to `per_cui` unique raw units per parameter_cui,
    for either the top `n_cuis` (by frequency) or a provided list `cuis`.
    """
    import pandas as pd
    rng = random_state
    pairs = _unit_pairs(df)
    if only_changed:
        pairs = pairs[pairs["parameter_units_raw"] != pairs["parameter_units_std"]]

    # Choose CUIs
    if cuis is None:
        top_cuis = (
            df["parameter_cui"]
            .value_counts(dropna=False)
            .head(n_cuis)
            .index.tolist()
        )
    else:
        top_cuis = list(cuis)

    chunks = []
    for cui in top_cuis:
        g = pairs[pairs["parameter_cui"] == cui].drop_duplicates(subset=["parameter_units_raw"])
        if len(g) == 0:
            continue
        n_take = min(per_cui, len(g))
        chunks.append(g.sample(n=n_take, random_state=rng))

        # nudge the seed per group for reproducibility while varying choices
        rng = (rng * 1664525 + 1013904223) % (2**32)

    out = pd.concat(chunks, axis=0) if chunks else pairs.iloc[0:0].copy()
    return out.sort_values(["parameter_cui", "parameter_units_raw"]).reset_index(drop=True)

