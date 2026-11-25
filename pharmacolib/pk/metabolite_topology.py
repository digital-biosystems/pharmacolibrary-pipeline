"""Where each metabolite is formed, and which parent–metabolite template the model fits.

Pharmacolibrary has two templates for a parent with up to two metabolites:

``PK_3M_3C`` (``parent_metabolite_hepatic``)
    the oral dose enters a HEPATIC compartment between the depot and the central one, and the
    metabolites are formed there — first-pass formation (clopidogrel Jung_2024). Parent: hepatic
    + central + 1 peripheral; each metabolite ≤ 2 compartments; M1 may convert back.
``PK_3M_9C`` (``parent_metabolite_central``)
    the metabolites are formed from the parent's CENTRAL compartment. Parent ≤ 3 compartments,
    each metabolite ≤ 3.

:func:`describe` returns the record's ``metabolites`` list (1.1) and :func:`fit_template` the
template it fits (1.3). The site is read from the paper's own words, deterministically:

* **hepatic** — the MODEL has a hepatic/liver compartment ("a hepatic compartment was inserted
  between the depot and central compartments"), or the record carries a hepatic volume/flow
  (Q368 VH, Q369 QH).
* **presystemic** — the model forms a metabolite on first pass / presystemically ("first-pass
  formation of M1 was modelled …"). PK_3M_3C covers it too: a small hepatic volume is the
  first-pass step.
* **central** — neither.

A sentence only counts when it talks about the MODEL (model, compartment, estimated, assumed,
incorporated …) and is not negated ("first-pass formation did not improve the fit", clopidogrel
Danielak_2017). The reference list is cut off first: its titles say "first-pass metabolism" in
papers whose model has none.
"""
from __future__ import annotations

import re
from pathlib import Path

HEPATIC, PRESYSTEMIC, CENTRAL = "hepatic", "presystemic", "central"

TEMPLATE_HEPATIC = "parent_metabolite_hepatic"
TEMPLATE_CENTRAL = "parent_metabolite_central"
PHARMACOLIBRARY = {TEMPLATE_HEPATIC: "PK_3M_3C", TEMPLATE_CENTRAL: "PK_3M_9C",
                   "parent_metabolite": "PK_3M_9C"}   # PK_Parent_Metabolite retired

# Volume codes per compartment role. VH (Q368) is the hepatic compartment, not a parent
# compartment the templates count.
_CENTRAL_V = {"Q61", "Q63", "Q76", "Q290", "Q367", "Q376"}   # Q367/Q376 Vm/F (normalised)
_PERIPH1_V = {"Q64", "Q82"}
_PERIPH2_V = {"Q77", "Q78"}
_HEPATIC_IDS = {"Q368", "Q369"}

_HEPATIC_CMT_RE = re.compile(
    r"\b(?:hepatic|liver)\s+(?:effect\s+)?(?:compartment|pool|depot)s?\b"
    r"|\b(?:gut|intestin\w*|enterocyte)\s+(?:wall\s+)?and\s+(?:hepatic|liver)\s+compartments?\b",
    re.I)
_PRESYS_RE = re.compile(r"\bfirst[\s-]*pass\b|\bpre-?\s?systemic\b", re.I)
_MODEL_CTX_RE = re.compile(
    r"\bmodel(?:l?ed|l?ing)?\b|\bcompartment|\bestimat|\bassum|\bincorporat|\binsert|"
    r"\baccount(?:ed)? for\b|\bdescrib|\bparameteri[sz]|\bstructur|\bformation\b", re.I)
_NEGATION_RE = re.compile(
    r"\b(?:not|no|did not|does not|was not|were not|without|neither|nor|failed to|"
    r"rejected|discarded|abandoned|did not improve|no improvement|not supported|"
    r"not significant|unable)\b"
    # a component that was TRIED is not yet a component of the final model ('several issues
    # were tested: first-pass effect, absorption lag time …' — Danielak_2017, which then
    # dropped it)
    r"|\b(?:tested|explored|investigated|evaluated|examined|attempted|tried|considered)\b",
    re.I)
_REFS_RE = re.compile(r"\n\s*(?:references|bibliography|literature cited)\s*\n", re.I)
# a sentence end, optionally followed by superscript citation numbers ('clopidogrel.28,29 To')
_SENT_RE = re.compile(r"(?<=[.!?])(?:\d+(?:[,\u2013-]\d+)*)?\s+(?=[A-Z(])")


def paper_text(extracted_dir, stem: str, limit: int = 400_000) -> str:
    """The paper's extracted text without its reference list ('' when absent)."""
    p = Path(extracted_dir) / f"{stem}_extracted.txt"
    try:
        text = p.read_text(encoding="utf-8", errors="replace")[:limit]
    except OSError:
        return ""
    cut = list(_REFS_RE.finditer(text))
    return text[:cut[-1].start()] if cut else text


def _sentences(text: str) -> list[str]:
    return [s.strip() for s in _SENT_RE.split(re.sub(r"\s+", " ", text)) if s.strip()]


def formation_site(text: str, params: list[dict] | None = None) -> tuple[str, str]:
    """(site, evidence) for the paper's model: hepatic / presystemic / central."""
    ids = {p.get("parameter_id") for p in (params or [])}
    if ids & _HEPATIC_IDS:
        which = sorted(ids & _HEPATIC_IDS)
        return HEPATIC, f"the record carries a hepatic compartment parameter ({', '.join(which)})"
    hepatic = presys = None
    for s in _sentences(text):
        if len(s) > 600 or _NEGATION_RE.search(s):
            continue
        if hepatic is None and _HEPATIC_CMT_RE.search(s) and _MODEL_CTX_RE.search(s):
            hepatic = s
        elif presys is None and _PRESYS_RE.search(s) and _MODEL_CTX_RE.search(s) \
                and re.search(r"\bmetabol|\bformation|\bconver", s, re.I):
            presys = s
    if hepatic:
        return HEPATIC, hepatic[:300]
    if presys:
        return PRESYSTEMIC, presys[:300]
    return CENTRAL, ""


def n_compartments(params: list[dict], compound: str | None,
                   metabs: set[str] | frozenset = frozenset()) -> int:
    """Compartments the record's volumes give *compound* (None = the parent: every parameter
    not tagged with one of the metabolites). 0 when it has no volume at all."""
    if compound is None:
        mine = [p for p in params if p.get("compound") not in metabs]
    else:
        mine = [p for p in params if p.get("compound") == compound]
    ids = {p.get("parameter_id") for p in mine if p.get("value") is not None
           or p.get("value_kind") == "equation"}
    n = 1 if ids & _CENTRAL_V else 0
    n += 1 if ids & _PERIPH1_V else 0
    n += 1 if ids & _PERIPH2_V else 0
    return n


def describe(metabs: list[str], parent: str | None, links: list[dict], params: list[dict],
             site: str, evidence: str) -> list[dict]:
    """The record's ``metabolites`` list: one entry per parameter-bearing metabolite."""
    out = []
    for m in metabs:
        src = next((l.get("from") for l in links
                    if str(l.get("to") or "").strip().lower() == m.lower()), None) or parent
        entry = {"name": m, "formed_from": src,
                 "site": site if src == parent else CENTRAL,
                 "n_cmt": n_compartments(params, m)}
        if evidence and entry["site"] != CENTRAL:
            entry["evidence"] = evidence
        out.append(entry)
    return out


def fit_template(metabolites: list[dict], parent: str | None, links: list[dict],
                 params: list[dict]) -> dict:
    """{template, pharmacolibrary, reason}; template None when neither 3M template (nor the
    1-compartment PK_Parent_Metabolite) can hold the model — it stays general_linear."""
    def no(reason):
        return {"template": None, "pharmacolibrary": None, "reason": reason}

    if not metabolites:
        return no("no parameter-bearing metabolite")
    # Only the metabolite measured (oxypurinol after allopurinol): its CL/V are fm-divided
    # (Q351/Q367, normalised Q375/Q376) and the parent has no compartment of its own, so a
    # parent–metabolite template would build the parent from library defaults. The engineer's
    # metabolite-measured one-compound path builds it instead (formation rate as the input).
    if n_compartments(params, None, {m["name"] for m in metabolites}) == 0:
        return no("only the metabolite is modelled — no parent compartment")
    if len(metabolites) > 2:
        return no(f"{len(metabolites)} metabolites — the templates hold two")
    names = {m["name"].lower() for m in metabolites}
    if any(str(m.get("formed_from") or "").lower() in names for m in metabolites):
        return no("a metabolite is formed from another metabolite (a chain)")
    back = [l for l in links if str(l.get("from") or "").lower() in names
            and str(l.get("to") or "").lower() == str(parent or "").lower()]
    n_parent = n_compartments(params, None, {m["name"] for m in metabolites})
    n_metab = [m["n_cmt"] for m in metabolites]
    hepatic = any(m["site"] in (HEPATIC, PRESYSTEMIC) for m in metabolites)

    if hepatic:
        if back and (len(back) > 1 or str(back[0].get("from")).lower()
                     != metabolites[0]["name"].lower()):
            return no("back-conversion from a metabolite other than M1")
        if n_parent > 2 or max(n_metab) > 2:
            return no(f"hepatic formation, but compartments parent {n_parent} / metabolites "
                      f"{n_metab} exceed PK_3M_3C (parent 2 + hepatic, metabolites ≤ 2)")
        return {"template": TEMPLATE_HEPATIC, "pharmacolibrary": "PK_3M_3C",
                "reason": f"{'hepatic compartment' if any(m['site'] == HEPATIC for m in metabolites) else 'first-pass formation'}; "
                          f"parent {n_parent} + hepatic, metabolites {n_metab}"}
    if back:
        return no("back-conversion needs PK_3M_3C, but formation is not hepatic")
    if n_parent > 3 or max(n_metab) > 3:
        return no(f"compartments parent {n_parent} / metabolites {n_metab} exceed PK_3M_9C (≤ 3)")
    # one metabolite, 1-compartment each, used to be PK_Parent_Metabolite: PK_3M_9C with one
    # metabolite is the same model, with a web simulator (shared template), an IV source and
    # molar formation, which the composite has not
    return {"template": TEMPLATE_CENTRAL, "pharmacolibrary": "PK_3M_9C",
            "reason": f"formed from central; parent {n_parent}, metabolites {n_metab}"}


_CL_IDS = {"Q22", "Q27", "Q351", "Q375"}  # a metabolite's OWN elimination (Q370 forms it)
_ELIM_K_IDS = {"Q47", "Q51", "Q373"}
_FORMATION_IDS = {"Q45", "Q305", "Q370"}


def completeness(model: dict) -> list[str]:
    """What a template fit is missing to be BUILT from the record's own numbers — the
    engineer would otherwise take the library default and publish it as the paper's. One line
    per gap; empty when every metabolite has a volume and an elimination path and the
    formation is quantified."""
    fit = model.get("template_fit") or {}
    if not fit.get("template"):
        return []
    params = model.get("parameters") or []
    gaps = []
    for m in model.get("metabolites") or []:
        mine = {p.get("parameter_id") for p in params if p.get("compound") == m["name"]
                and (p.get("value") is not None or p.get("value_kind") == "equation")}
        missing = []
        if not m.get("n_cmt"):
            missing.append("no volume")
        if not mine & (_CL_IDS | _ELIM_K_IDS):
            missing.append("no clearance/elimination")
        if missing:
            gaps.append(f"{m['name']}: {', '.join(missing)}")
    ids = {p.get("parameter_id") for p in params}
    link_ids = {l.get("link_parameter_id") for l in model.get("links") or []}
    if not (ids | link_ids) & _FORMATION_IDS:
        gaps.append("no formation parameter (fm, kfm or CLfm)")
    return gaps
