"""The phenotype a person can carry for a pharmacogene, and what it does to a drug.

The /sites page lets a reader add their own pharmacogene phenotypes ("CYP2C19 poor
metabolizer") next to a drug set. This module is the vocabulary behind it and the rules that
turn (gene, phenotype, the drug's relation to the gene) into a direction — read by
export.adme_sqlite into the browser database, and mirrored by pk-sites.js.

One activity axis, as the KB's PGx records and data/inputs/pgx/pgx_reference.yaml already
use it for metabolizer AND transporter genes:

    UM +2   RM +1   NM 0 (reference)   IM −1   PM −2

worded per gene kind: an enzyme's 'poor metabolizer', a transporter's 'poor function'. A
target or safety gene (VKORC1, HLA-B, G6PD …) has no activity axis: its phenotypes are the
guideline's own labels ('HLA-B*57:01 positive'), and it has no PK direction — the guideline
line is the whole answer.

Direction, for a phenotype below normal (above normal: reversed):
    the gene clears the drug (substrate: metabolism / transport)  → exposure ↑
    the gene forms an active metabolite                            → exposure ↑ · active metabolite ↓
Both are said for a formation gene: the parent rises when less of it is converted — a prodrug
(clopidogrel, codeine, tamoxifen) loses its effect, a drug active itself (venlafaxine,
atomoxetine) gains exposure while losing the metabolite. 'Forms an active metabolite' is read
from the CPIC/DPWG guideline's own wording for that drug–gene pair (export.adme_sqlite): the
papers' 'formation' calls are all evidence_only LLM readings and include co-medication noise.
"""
from __future__ import annotations

import re

AXIS = ("UM", "RM", "NM", "IM", "PM")
ACTIVITY = {"UM": 2, "RM": 1, "NM": 0, "IM": -1, "PM": -2}
_METABOLIZER = {"UM": "ultrarapid metabolizer", "RM": "rapid metabolizer",
                "NM": "normal metabolizer", "IM": "intermediate metabolizer",
                "PM": "poor metabolizer"}
_TRANSPORTER = {"UM": "increased function", "RM": "increased function",
                "NM": "normal function", "IM": "decreased function", "PM": "poor function"}

# guideline labels → the axis ('CYP2C19 likely intermediate metabolizer d', 'SLCO1B1 decreased
# function'); order matters: 'ultrarapid' before 'rapid', 'poor function' before 'function'
_LABEL = (
    (r"ultra[- ]?rapid", "UM"),
    (r"\brapid metaboli", "RM"),
    (r"\b(?:normal|extensive) metaboli", "NM"),
    (r"\bintermediate metaboli", "IM"),
    (r"\bpoor metaboli", "PM"),
    (r"\bincreased function", "UM"),
    (r"\bnormal function", "NM"),
    (r"\b(?:possible |possibly )?decreased function", "IM"),
    (r"\bintermediate function", "IM"),
    (r"\b(?:poor|no|low) function", "PM"),
    (r"(?<![A-Za-z])(UM|RM|NM|EM|IM|PM)(?![A-Za-z])", None),
)


def kind_of(gene: str, reference: dict | None = None) -> str:
    """'metabolizer' | 'transporter' | 'target' | 'safety' | '' from pgx_reference.yaml."""
    ref = reference if reference is not None else _reference()
    g = (ref.get("genes") or {}).get(str(gene).upper()) or {}
    return str(g.get("kind") or "")


def code_of(label: str) -> str | None:
    """The axis code of a guideline phenotype label, else None (a target/safety label).
    The leading phrase decides: 'Intermediate function, Heterozygous (one normal function
    allele …)' is IM although 'normal function' appears in its explanation."""
    head = re.split(r"[,(;]", str(label or ""), maxsplit=1)[0]
    if head.strip() and head != str(label or ""):
        c = code_of(head)
        if c:
            return c
    s = str(label or "")
    for pat, code in _LABEL:
        m = re.search(pat, s, re.I)
        if m:
            c = code or m.group(1).upper()
            return "NM" if c == "EM" else c
    return None


def code_for(gene: str, label: str, reference: dict | None = None) -> str | None:
    """code_of, then the gene's own variant / diplotype tables in pgx_reference.yaml — a
    guideline row labelled by genotype ('SLCO1B1 521 TC', '*1/*5, *1/*15')."""
    c = code_of(label)
    if c:
        return c
    g = ((reference if reference is not None else _reference()).get("genes") or {}).get(
        str(gene).upper()) or {}
    norm = lambda x: re.sub(r"\s+", "", str(x)).upper()
    lab = norm(re.sub(rf"^{re.escape(str(gene))}\s*", "", str(label), flags=re.I))
    for k, v in (g.get("variant_phenotype") or {}).items():
        if norm(k) == lab:
            return v
    # an activity score ('Activity Score 0', 'DPD AS 1.5'): the gene's CPIC ranges in
    # pgx_reference.yaml, activity_score_phenotype: {">2.0": UM, "1.25-2.0": NM, "0": PM}
    m = re.search(r"(?:activity score|\bAS)\s*(?:of\s*)?(\d+(?:\.\d+)?)", str(label), re.I)
    if m and g.get("activity_score_phenotype"):
        a = float(m.group(1))
        for rng, code in g["activity_score_phenotype"].items():
            r = str(rng).replace("–", "-").strip()
            try:
                if r.startswith(">") and a > float(r[1:]):
                    return code
                if "-" in r.lstrip("-"):
                    lo, hi = (float(x) for x in r.split("-", 1))
                    if lo <= a <= hi:
                        return code
                elif not r.startswith(">") and abs(a - float(r)) < 1e-9:
                    return code
            except ValueError:
                continue
    dmap = g.get("diplotype_phenotype") or {}
    hits = {dmap.get(x.strip()) for x in re.split(r",|\bor\b", str(label)) if dmap.get(x.strip())}
    return hits.pop() if len(hits) == 1 else None


def label_of(code: str, kind: str) -> str:
    return (_TRANSPORTER if kind == "transporter" else _METABOLIZER).get(code, code)


def direction(code: str, relation: str) -> tuple[int, str] | None:
    """(sign, words) for a phenotype on a drug the gene acts on: relation 'formation' (the
    gene makes the active metabolite) or 'clearance' (it eliminates / transports the drug).
    None when the phenotype has no activity (target/safety) or the relation is unknown."""
    a = ACTIVITY.get(code)
    if a is None or relation not in ("formation", "clearance"):
        return None
    if a == 0:
        return 0, "reference activity"
    if relation == "formation":
        return (-a, "exposure ↓ · active metabolite ↑" if a > 0 else "exposure ↑ · active metabolite ↓")
    return (-a, "exposure ↓" if a > 0 else "exposure ↑")


_REF: dict | None = None


def _reference() -> dict:
    global _REF
    if _REF is None:
        import yaml
        from pharmacolib import paths
        f = paths.REPO_ROOT / "data" / "inputs" / "pgx" / "pgx_reference.yaml"
        try:
            _REF = yaml.safe_load(f.read_text(encoding="utf-8")) or {}
        except OSError:
            _REF = {}
    return _REF
