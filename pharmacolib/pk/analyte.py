"""
pk/analyte.py — is a disposition parameter the DRUG's, or an endogenous biomarker's?

A paper can model the kinetics of something the drug acts ON rather than the drug itself:
uric acid under allopurinol (Aksenov_2018: V_UA, CL_I, kP,0, Rmax), glucose under an
antidiabetic, INR under warfarin. Its V and CL are the biomarker's turnover, not the drug's
pharmacokinetics — but they look exactly like a CL/V pair, so every tier that assembles a
popPK record from labelled numbers can mint a drug model out of them. This module is the one
place that says "that label is not the drug", used by the review-secondary builder (refuse to
build), the reviewer (reject what was built) and the docs (say why).

Two signals, both deterministic:

  label_names_biomarker(label)   the parameter label itself names an endogenous analyte
                                 ('V UA', 'CL urate', 'glucose Vd', 'INR kout')
  biomarker_paper_reason(...)    the popPK screen classified the paper biomarker_turnover, or
                                 its not-drug-PK verdict names a biomarker in its reason

The token list is deliberately short and unambiguous — a common biomarker's name or its
standard abbreviation as a whole word. It is not a synonym dictionary: a miss here costs one
false model, a false hit would silence a real drug record, so the list errs on precision.
"""
from __future__ import annotations

import re
from pathlib import Path

import yaml

# Whole-word tokens naming an endogenous analyte. Lower-case; matched with word boundaries so
# 'ua' does not fire inside 'guanine'. 'inr' etc. are tolerated because a PK label never
# contains them as a whole word.
_BIOMARKER_TOKENS = (
    # Only analytes that are never themselves a dosed drug in this KB. Insulin, cortisol,
    # T4, calcium, potassium, fibrinogen, erythropoietin … are biomarkers in one paper and
    # the drug in the next (levothyroxine IS T4), so they are deliberately absent: a false
    # hit would silence a real drug record, a miss costs one wrong model the reviewer's
    # other checks can still catch.
    "uric acid", "urate", "ua", "sua", "uua",
    "fpg", "hba1c", "c-peptide",
    "cholesterol", "ldl", "ldl-c", "hdl", "hdl-c", "triglyceride", "triglycerides",
    "creatinine", "cystatin", "egfr",
    "inr", "prothrombin time", "platelet", "platelets", "neutrophil", "neutrophils",
    "hemoglobin", "haemoglobin", "hematocrit", "haematocrit",
    "tsh", "ft3", "ft4", "crp", "il-6", "tnf-alpha", "lactate", "bilirubin",
    "biomarker", "endogenous",
)
_TOKEN_RE = re.compile(r"(?<![a-z0-9])(" + "|".join(re.escape(t) for t in _BIOMARKER_TOKENS)
                       + r")(?![a-z0-9])", re.IGNORECASE)

BIOMARKER_PAPER_CLASS = "biomarker_turnover"


def biomarker_token(label: str) -> str | None:
    """The biomarker token a label names, or None. 'V UA (L)' → 'UA'; 'CL/F (L/h)' → None."""
    m = _TOKEN_RE.search(str(label or ""))
    return m.group(1) if m else None


def label_names_biomarker(label: str, drug_names: set[str] | None = None) -> bool:
    """True when *label* names an endogenous analyte and not the drug. A label that carries
    both ('allopurinol effect on urate') is the drug's — the biomarker word is context."""
    lab = str(label or "").lower()
    if not lab:
        return False
    for n in (drug_names or ()):
        n = str(n or "").strip().lower()
        if len(n) >= 4 and n in lab:
            return False
    return biomarker_token(lab) is not None


def disposition_labels(record: dict, ids: set[str]) -> list[str]:
    """label_verbatim of the record's parameters whose id is in *ids* (the CL/V codes)."""
    return [str(p.get("label_verbatim") or p.get("name") or "")
            for p in (record.get("parameters") or []) if p.get("parameter_id") in ids]


def poppk_verdict(papers_dir: Path, stem: str) -> dict:
    """What the popPK relevance pre-screen and the screen said about *stem*.

    -> {"relevance": 'irrelevant'|'relevant'|None, "is_poppk": 'yes'|'no'|None,
        "paper_class": str|None, "reason": str}
    Missing caches give None fields; callers treat None as "no opinion".
    """
    out = {"relevance": None, "is_poppk": None, "paper_class": None, "reason": ""}
    paper = str(stem).split("::", 1)[0]
    try:
        rel = yaml.safe_load((papers_dir / "_pk_relevance.yaml").read_text(encoding="utf-8")) or {}
        r = rel.get(paper) or {}
        if r:
            out["relevance"] = str(r.get("verdict") or "").strip().lower() or None
            out["reason"] = str(r.get("reason") or "")
    except Exception:
        pass
    try:
        scr = yaml.safe_load((papers_dir / "_screenv2.yaml").read_text(encoding="utf-8")) or {}
        s = scr.get(paper) or {}
        if s:
            out["is_poppk"] = str(s.get("is_poppk") or "").strip().lower() or None
            pc = str(s.get("paper_class") or "").strip().lower()
            out["paper_class"] = pc or None
            out["reason"] = out["reason"] or str(s.get("excluded_reason") or "")
    except Exception:
        pass
    return out


def biomarker_paper_reason(verdict: dict) -> str | None:
    """Why the paper's own screen verdicts say its kinetics are a BIOMARKER's, or None.

    Deliberately narrow: the review-secondary tier builds reference-value records from papers
    that are not popPK papers by design (reviews, PD papers), so `is_poppk=no` on its own is
    no evidence. (An `irrelevant` relevance verdict now keeps a paper out of that tier
    altogether — review_params.off_target_reason — so it no longer reaches here.) It counts
    only when the screen
    classified the paper biomarker_turnover, or when the verdict's reason itself names a
    biomarker ('models uric acid disposition …')."""
    if verdict.get("paper_class") == BIOMARKER_PAPER_CLASS:
        return "screen classified the paper biomarker_turnover"
    reason = str(verdict.get("reason") or "")
    if verdict.get("relevance") == "irrelevant" or verdict.get("is_poppk") == "no":
        tok = biomarker_token(reason)
        if tok:
            return (f"popPK screen judged the paper not drug PK, naming {tok!r}: "
                    f"{reason[:140]}")
    return None


# ── a paper about ANOTHER drug (release item 5b) ────────────────────────────────────────
#
# metformin `Zheng_2024` is "Model-informed precision dosing of quetiapine in bipolar affective
# disorder": metformin is one of its covariates. The relevance pre-screen said so ("metformin,
# which is only listed as a concomitant medication") and the review-secondary tier still built
# a metformin record from the paper's values; T0 passed it because no label named a biomarker.
# The paper's subject is a different drug when the title never names the folder's drug AND
# either the screen says the drug is a co-medication/covariate, or the screen's own verdict is
# 'irrelevant' and the abstract never names the drug either. A title that names it, or a screen
# that read the paper as modelling the target drug, always wins.

_COMED_RE = re.compile(
    r"concomitant|co-?medicat|co-?administ|co-?prescri|comedic|only (?:listed|mentioned|appears?)|"
    r"covariate|background (?:therapy|medication)|not (?:about|the (?:subject|focus))|"
    r"rather than|instead of|different drug|another drug", re.I)


def _names_in(text: str, drug_names) -> int:
    """How many times *text* names the drug (any name of 4+ characters, whole word)."""
    low = str(text or "").lower()
    n = 0
    for name in drug_names or ():
        name = str(name or "").strip().lower()
        if len(name) < 4 or name.startswith("drug_"):
            continue
        n += len(re.findall(rf"(?<![a-z0-9]){re.escape(name)}(?![a-z0-9])", low))
    return n


def subject_mismatch_reason(papers_dir: Path | None, stem: str, drug_names,
                            measured_compound: str | None = None) -> str | None:
    """Why the paper's subject is not this folder's drug, or None. Reads the paper's
    `{stem}_metadata.yaml` (title, abstract), `_pk_relevance.yaml` and `_screenv2.yaml`."""
    if papers_dir is None:
        return None
    paper = str(stem).split("::", 1)[0]
    pdir = Path(papers_dir)

    def _load(name):
        try:
            return yaml.safe_load((pdir / name).read_text(encoding="utf-8")) or {}
        except Exception:
            return {}

    meta = _load(f"{paper}_metadata.yaml")
    title, abstract = str(meta.get("title") or ""), str(meta.get("abstract") or "")
    names = set(drug_names or ())
    if measured_compound:
        names.add(str(measured_compound))
    # No title and no abstract (a paper the pipeline never fetched metadata for) leaves the
    # screen's own words as the evidence: metformin Zhang_2025 is a clozapine paper with no
    # metadata file, and returning None here passed it. The abstract-based rule below needs
    # an abstract to say 'never names the drug'; the screen/relevance rules do not.
    if _names_in(title, names):
        return None
    rel = (_load("_pk_relevance.yaml").get(paper) or {})
    scr = (_load("_screenv2.yaml").get(paper) or {})
    if str(scr.get("is_poppk") or "").lower() == "yes" and \
            str(scr.get("models_target_drug") or "").lower() == "yes":
        return None                     # the screen read the paper as modelling this drug
    reason = str(rel.get("reason") or scr.get("excluded_reason") or "")
    irrelevant = str(rel.get("verdict") or "").lower() == "irrelevant"
    if str(scr.get("models_target_drug") or "").lower() == "no":
        return ("the screen says the paper does not model this drug"
                + (f": {reason[:140]}" if reason else ""))
    if (irrelevant or str(scr.get("is_poppk") or "").lower() == "no") and _COMED_RE.search(reason):
        return f"the paper is about another drug; this one is a co-medication or covariate: {reason[:160]}"
    if irrelevant and abstract and not _names_in(abstract, names):
        return "neither the title nor the abstract names this drug and the relevance screen rejected the paper"
    return None


def _alnum(t) -> str:
    return re.sub(r"[^a-z0-9]", "", str(t or "").lower())


def _shares_stem(a: str, b: str, n: int = 6) -> bool:
    """True when two names share a run of n+ letters (glycopyrronium / glycopyrronium bromide,
    theophylline / aminophylline, hexahydrocannabinol / cannabinoids, para-aminosalicylic acid /
    4-aminosalicylic acid), or one contains the other. A salt, an enantiomer, an active moiety
    or a class member is the same drug family."""
    a, b = _alnum(a), _alnum(b)
    if not a or not b:
        return False
    if a in b or b in a:
        return True
    if len(a) > len(b):
        a, b = b, a
    return any(a[i:i + n] in b for i in range(0, max(1, len(a) - n + 1)))


def measured_compound_mismatch(record: dict, drug_names, papers_dir: Path | None = None) -> str | None:
    """The record's measured compound is not the drug or a relative of it, AND the paper's own
    screen says so.

    A name that shares a stem with one of the drug's names is the drug family (salt,
    enantiomer, active moiety, class member) and never mismatches. Acronyms (FSH, ch14.18,
    GalNAc-siRNA) share no stem, so a different name alone proves nothing: it counts only when
    the screen says the paper does not model this drug (`models_target_drug: no`) or the
    relevance screen called it irrelevant. A paper whose title names the drug is never
    rejected on this rule."""
    mc = str((record or {}).get("measured_compound") or "").strip()
    if not mc or papers_dir is None:
        return None
    if any(_shares_stem(mc, n) for n in (drug_names or ()) if len(str(n)) >= 4 and not str(n).startswith("drug_")):
        return None
    for m in (record or {}).get("metabolites") or []:
        name = str((m or {}).get("name") if isinstance(m, dict) else m or "")
        if name and _shares_stem(mc, name, 5):
            return None
    stem = str((record or {}).get("stem") or ((record or {}).get("provenance") or {}).get("stem") or "")
    paper = stem.split("::", 1)[0]
    pdir = Path(papers_dir)

    def _load(name):
        try:
            return yaml.safe_load((pdir / name).read_text(encoding="utf-8")) or {}
        except Exception:
            return {}

    meta = _load(f"{paper}_metadata.yaml")
    if _names_in(str(meta.get("title") or ""), drug_names):
        return None
    scr = (_load("_screenv2.yaml").get(paper) or {})
    rel = (_load("_pk_relevance.yaml").get(paper) or {})
    says_other = str(scr.get("models_target_drug") or "").lower() == "no" \
        or str(rel.get("verdict") or "").lower() == "irrelevant"
    if not says_other:
        return None
    return f"the record measures {mc!r}, which is not this drug or a relative of it, and the screen says the paper is not about this drug"
