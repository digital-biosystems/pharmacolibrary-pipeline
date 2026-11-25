"""Which molecule each parameter row belongs to, and what it is — decided by the LLM from the
paper's own model description, for papers that model a parent and its metabolites.

WHY

A parent–metabolite table numbers its compartments the way the authors' NONMEM code did:
'V4/F', 'V5/F', 'Qm/F' (dabrafenib, Balakirouchenane_2020), 'V 4', 'V 5', 'Q 5'
(doxorubicin, Pérez-Blanco_2016), 'VM1', 'VM2' (tramadol, Healy_2025), 'Vc m /F'
(ticagrelor, Åstrand_2019), 'V2/F', 'V3/F' for the metabolites while V1/F is the parent's
(omeprazole, Zhao_2018). The deterministic tagger (compound_rows) reads marker conventions and
cannot know a numbering: those rows were left on the parent and dropped as duplicates, or
unlinked, and 15 of the 17 papers that fit a parent–metabolite template lost the metabolite's
volume or clearance that way. A table-level mapping in transcribe even tagged every dabrafenib
row 'trametinib'. Numbering is defined by the paper's model description, so an LLM reads it.

WHAT

One call per paper (the rows are the table's, whichever population column a value came from):
  model_class  compartmental | noncompartmental | pbpk | turnover | other — a template fit is
               only meaningful for a compartmental model (Grafeneder_2024 is an NCA table,
               Tsamandouras_2015 a PBPK model, Ivaturi_2017 an intracellular turnover model);
  per row      the molecule it belongs to (one of the screen's names, or 'none') and its role
               (central volume, peripheral volume, clearance, formation clearance, fm, …).

Applied: the row's `compound` is set to the metabolite (or cleared for the parent), and a
structural role gives the linker a canonical label ('V4/F' of the metabolite → 'Vc/F') via the
same label_link / label_link_first mechanism compound_rows uses; rows marked `compound_rule:
llm` are left alone by the deterministic tagger. No backend → nothing changes (the regression's
deterministic mode keeps its behaviour).
"""
from __future__ import annotations

import json
import re

_ROLES = {
    # role → canonical label for the ontology linker ('/F' appended when the row is apparent)
    "central_volume": "Vc", "peripheral_volume": "Vp", "second_peripheral_volume": "Vp2",
    "clearance": "CL", "intercompartmental_clearance": "Q",
    "second_intercompartmental_clearance": "Qp2",
    "formation_clearance": "formation clearance", "fraction_metabolized": "fm",
    "formation_rate_constant": "formation rate constant",
    "back_conversion_clearance": "back-conversion clearance",
    "elimination_rate_constant": "kel", "absorption_rate_constant": "ka",
    "absorption_lag": "Tlag", "hepatic_blood_flow": "hepatic blood flow",
    "hepatic_volume": "hepatic volume",
    # kept as printed (the linker's own reading, or not a structural parameter)
    "distribution_rate_constant": None, "bioavailability": None, "covariate_effect": None,
    "variability": None, "residual_error": None, "summary_statistic": None, "other": None,
}
_FORMATION_ROLES = {"formation_clearance", "fraction_metabolized", "formation_rate_constant",
                    "back_conversion_clearance"}
MODEL_CLASSES = ("compartmental", "noncompartmental", "pbpk", "turnover", "other")
_APPARENT_RE = re.compile(r"/\s*F(?:\s*m)?\b|\bapparent\b", re.I)
_MODEL_WORDS = re.compile(r"compartment|metabolit|structural model|formation|convert|conversion|"
                          r"pbpk|physiolog|non-?compartmental|turnover|model structure|"
                          r"depot|absorption|nonmem|parameteri[sz]", re.I)

_SYSTEM = (
    "You read the parameter table of a pharmacokinetic paper that models a parent drug and its "
    "metabolite(s). Using the paper's own description of its model (which compartment is whose, "
    "how compartments are numbered, how metabolites are formed), give:\n"
    "model_class: 'compartmental' for a compartmental (population) PK model; "
    "'noncompartmental' when the table reports NCA results (Cmax, AUC, t1/2 per group) rather "
    "than model parameters; 'pbpk' for a physiologically based model (tissue partition "
    "coefficients, permeabilities, organ flows); 'turnover' for a turnover / indirect-response "
    "model (kin, kout); 'other' otherwise.\n"
    "For each numbered row: molecule — exactly one of the listed molecule names, or 'none' for "
    "a row about no single molecule (a correlation, a residual error on several); role — one of "
    + ", ".join(_ROLES) + ".\n"
    "Compartment numbers are the MODEL's (e.g. V4/V5 may be the metabolite's central and "
    "peripheral volumes; V2 may be the parent's central volume in an oral model). A covariate "
    "effect ON a parameter is role covariate_effect, never the parameter itself. A formation "
    "or back-conversion parameter (formation clearance, fm, formation rate constant) belongs to "
    "the METABOLITE it forms: give that metabolite as its molecule.\n"
    "group / reference: when the table reports ONE parameter separately per genotype or "
    "phenotype group (e.g. 'CLMO (OCT1-G0)', 'CLMO (OCT1-G1)', 'CL (CYP2D6 PM)'), give the row's "
    "group label in group, and reference=true for the group the paper treats as the "
    "reference / typical subject (wild type, normal metabolizer, or the group the others are "
    "expressed relative to) — exactly one reference per parameter; when the paper names none, "
    "the group with normal enzyme/transporter function (normal metabolizer, two functional "
    "alleles, wild type) is the reference. Otherwise group='' and "
    "reference=false.\nOutput JSON only.")


def _schema(names: list[str]) -> dict:
    return {
        "type": "object",
        "properties": {
            "model_class": {"type": "string", "enum": list(MODEL_CLASSES)},
            "rows": {"type": "array", "items": {
                "type": "object",
                "properties": {"n": {"type": "integer"},
                               "molecule": {"type": "string", "enum": names + ["none"]},
                               "role": {"type": "string", "enum": list(_ROLES)},
                               "group": {"type": "string"},
                               "reference": {"type": "boolean"}},
                "required": ["n", "molecule", "role", "group", "reference"]}}},
        "required": ["model_class", "rows"],
    }


def _section_molecule(section, names: list[str]) -> str | None:
    """The one molecule a table section heading names, or None (no heading, none, or several).
    Longer names are matched first so 'clopidogrel H4' does not also count as 'clopidogrel'."""
    text = " " + re.sub(r"[^a-z0-9]+", " ", str(section or "").lower()) + " "
    if not text.strip():
        return None
    found = []
    for n in sorted(names, key=len, reverse=True):
        key = " " + re.sub(r"[^a-z0-9]+", " ", n.lower()).strip() + " "
        if key.strip() and key in text:
            found.append(n)
            text = text.replace(key, " ")
    return found[0] if len(found) == 1 else None


def _base(label) -> str:
    return str(label or "").split(" — ", 1)[0].strip()


def _excerpt(text: str, labels: list[str], limit: int = 6000) -> str:
    paras = [x.strip() for x in re.split(r"\n\s*\n|(?<=\.)\s{2,}", text or "") if x.strip()]
    syms = {t.lower() for lb in labels for t in re.findall(r"[A-Za-z][A-Za-z0-9]{0,6}", lb)
            if len(t) >= 2}
    scored = []
    for i, p in enumerate(paras):
        low = p.lower()
        s = 3 * len(_MODEL_WORDS.findall(p)[:3]) + sum(
            1 for t in syms if re.search(rf"(?<![a-z0-9]){re.escape(t)}(?![a-z0-9])", low))
        if s >= 3:
            scored.append((-s, i, p[:1200]))
    picked, used = [], 0
    for _, i, p in sorted(scored):
        if used + len(p) <= limit:
            picked.append((i, p))
            used += len(p)
    return "\n\n".join(p for _, p in sorted(picked))


def assign(records: list[dict], screen_result: dict, *, paper_text: str, table_ctx: str,
           make_backend_fn) -> tuple[list[dict], dict]:
    """(records with compound/label_link set by the LLM, info) — info = {model_class, flags}.
    A no-op unless the screen lists a metabolite with parameters and a backend is available."""
    from pharmacolib.pk import compound_rows
    others, metabs = compound_rows._molecules(screen_result)
    info: dict = {"model_class": None, "flags": [], "genotype_groups": []}
    if not metabs or make_backend_fn is None:
        return records, info
    parent = str(screen_result.get("dose_compound") or screen_result.get("primary_analyte")
                 or (others[0] if others else ""))
    names = list(dict.fromkeys([n for n in [parent] + others + metabs if n]))
    rows: list[str] = []
    example: dict[str, dict] = {}
    for r in records:
        if r.get("role_hint") not in ("structural", "covariate", "bioavailability"):
            continue
        b = _base(r.get("label_verbatim"))
        if b and b not in example:
            rows.append(b)
            example[b] = r
    if not rows:
        return records, info
    lines = [f"{n}. {b} = {example[b].get('value')} {example[b].get('unit_verbatim') or ''}".rstrip()
             for n, b in enumerate(rows, start=1)]
    roles_of = ", ".join(f"{n} ({'parent' if n == parent else 'metabolite' if n in metabs else 'other'})"
                         for n in names)
    user = (f"MOLECULES: {roles_of}\n\nTABLE CAPTIONS / FOOTNOTES:\n{table_ctx or '(none)'}\n\n"
            f"PAPER TEXT (model description excerpts):\n{_excerpt(paper_text, rows) or '(none)'}"
            f"\n\nROWS:\n" + "\n".join(lines))
    try:
        raw = make_backend_fn().complete_json(_SYSTEM, user, _schema(names))
        ans = json.loads(raw[raw.find("{"):raw.rfind("}") + 1])
    except Exception as e:
        info["flags"].append(f"row roles: LLM call failed ({type(e).__name__}) — deterministic "
                             f"compound tags kept")
        return records, info
    mc = str(ans.get("model_class") or "")
    info["model_class"] = mc if mc in MODEL_CLASSES else None
    verdict: dict[str, tuple[str, str]] = {}
    group_of: dict[str, tuple[str, bool]] = {}
    for a in ans.get("rows") or []:
        try:
            b = rows[int(a.get("n")) - 1]
        except (TypeError, ValueError, IndexError):
            continue
        mol, role = str(a.get("molecule") or "none"), str(a.get("role") or "other")
        if mol not in names + ["none"] or role not in _ROLES:
            continue
        verdict[b] = (mol, role)
        grp = str(a.get("group") or "").strip()
        if grp:
            group_of[b] = (grp, bool(a.get("reference")))
    # a per-group parameter with no (or several) reference groups cannot give ONE typical value
    by_param: dict[tuple, list[str]] = {}
    for b, (grp, ref) in group_of.items():
        by_param.setdefault(verdict[b], []).append(b)
    for key, labs in by_param.items():
        refs = [b for b in labs if group_of[b][1]]
        if len(labs) == 1:                        # one row is not a per-group parameter
            group_of.pop(labs[0], None)
            continue
        if len(refs) != 1:
            info["flags"].append(f"row roles: {len(labs)} per-group rows of {key[0]} "
                                 f"{key[1]} but {len(refs)} reference group(s) — kept as printed")
            for b in labs:
                group_of.pop(b, None)

    out, moved, relabelled = [], {}, 0
    pinned = 0
    for r in records:
        v = verdict.get(_base(r.get("label_verbatim")))
        sec = _section_molecule(r.get("table_section"), names)
        if v and sec and sec != v[0] and v[0] != "none" and v[1] not in _FORMATION_ROLES:
            # The table's own section heading names one molecule ('Clopidogrel' above V c … Q p,
            # 'Clopidogrel H4 and clopidogrel carboxylic acid' above the fm/metabolite rows); a
            # verdict that moves a row out of it is overruled — Jung_2024's parent 'Q p' was put
            # on the carboxylic acid and pushed that metabolite's own 'Q m2' out as a duplicate.
            v = (sec, v[1])
            pinned += 1
        if not v or r.get("role_hint") not in ("structural", "covariate", "bioavailability"):
            out.append(r)
            continue
        mol, role = v
        if role in _FORMATION_ROLES and mol not in metabs:
            # the edge belongs to the metabolite it forms (ontology convention for Q370/Q45);
            # an answer naming the parent is left to compound_rows' transfer rule, which reads
            # 'Clearance from X to Y' deterministically
            out.append(r)
            continue
        new = dict(r)
        grp = group_of.get(_base(r.get("label_verbatim")))
        if grp and not grp[1]:
            # another genotype group's value of a parameter: a pharmacogenomic contrast, not a
            # second structural parameter — kept on the record, out of the structural path
            new["role_hint"] = "genotype_group"
            new["genotype_group"] = grp[0]
            info["genotype_groups"].append({
                "label": _base(r.get("label_verbatim")), "group": grp[0], "molecule": mol,
                "role": role, "value": r.get("value"), "unit": r.get("unit_verbatim") or "",
                "reference": False})
            out.append(new)
            continue
        if grp:
            new["genotype_group"] = grp[0]
            info["genotype_groups"].append({
                "label": _base(r.get("label_verbatim")), "group": grp[0], "molecule": mol,
                "role": role, "value": r.get("value"), "unit": r.get("unit_verbatim") or "",
                "reference": True})
        if mol in metabs:
            new["compound"] = mol
        elif mol != "none":
            # the parent is untagged (compound_rows convention); another drug keeps its name
            new["compound"] = "" if mol == parent else mol
        new["compound_rule"] = "llm"
        new["row_role"] = role
        if role == "covariate_effect" and new.get("role_hint") == "structural":
            # 'β BSA (m2) on Clm' is an effect ON Clm, not a second Clm (Drevin_2022 linked it
            # as the metabolite's CL beside the real one)
            new["role_hint"] = "covariate"
        canon = _ROLES[role]
        if canon:
            b = _base(r.get("label_verbatim"))
            link = canon + ("/F" if _APPARENT_RE.search(b) and "/" not in canon else "")
            new["label_link"] = link
            # a metabolite's row and any row whose printed name is a compartment NUMBER
            # ('V4/F', 'V2/F' = the parent's central volume) link by role, not as printed
            new["label_link_first"] = bool(mol in metabs or re.search(r"\d", b))
            relabelled += 1
        if str(new.get("compound") or "") != str(r.get("compound") or ""):
            key = f"{r.get('compound') or 'parent'}→{new.get('compound') or 'parent'}"
            moved[key] = moved.get(key, 0) + 1
        out.append(new)
    # one entry per (label, group): a label repeats across estimate/RSE columns
    seen, uniq = set(), []
    for g in info["genotype_groups"]:
        k = (g["label"], g["group"])
        if k not in seen:
            seen.add(k)
            uniq.append(g)
    info["genotype_groups"] = uniq
    if uniq:
        info["flags"].append("row roles: per-genotype parameters — typical value from the "
                             "reference group: " + ", ".join(
                                 f"{g['label']}" for g in uniq if g["reference"]))
    if pinned:
        info["flags"].append(f"row roles: {pinned} row(s) kept on the molecule their table "
                             f"section names, against the LLM's assignment")
    info["flags"].append(
        f"row roles (LLM): model_class={info['model_class']}; {len(verdict)}/{len(rows)} row "
        f"label(s) assigned, {relabelled} linked by role"
        + (("; re-tagged " + ", ".join(f"{k} ×{n}" for k, n in moved.items())) if moved else ""))
    return out, info
