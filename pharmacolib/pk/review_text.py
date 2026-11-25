"""A review verdict in plain words: one sentence on what is wrong, then what the record shows.

The reviewer's gates speak in check ids ('model_quarantined: Vd left at base-class defaults',
'C8 unreachable/orphan compartment'). Its guidance used to wrap them in a generic playbook
sentence, a runbook step and an owning agent ("Why: … a core parameter had no value … How to
address: Check _transcribev2.yaml … owner: scholar") — neither WHICH parameter nor WHY, and
advice naming pipeline internals that misleads a pharmacometrician and goes stale.

TWO WAYS TO SAY IT

* A TEMPLATE, for the few causes that are both frequent and mechanical — the sentence is fully
  determined by fields on the record, so a template is exact and costs nothing. Measured on
  the corpus (2026-09-28, 1 936 blocked records) nine classes qualify and cover ~70 % of the
  causes: core parameters left at library defaults (13.6 %), nothing structural extracted
  (10.5 %), only clearance or only volume (8.5 %), the C6 window with no ratio (6.4 %),
  dimensioned values without a unit (6.2 %), no volume and no clearance (5.9 %), a failed
  replication with its paper/model numbers (5.5 %), no key parameter reported (2.9 %), a
  statistic column split off as a population (1.4 %) — plus the two pipeline states (not
  built, not simulated). A template states the fact and its numbers, never a guessed cause.

* The LLM, for everything else: causes whose meaningful sentence depends on the record (WHICH
  compartment is unconnected, WHICH unit has the wrong kind, WHAT the undocumented deviation
  was), combinations, and any cause the code has never seen. It gets the record and the
  findings as facts, and the template sentences of the causes that have one as established
  text; the prompt (overridable as `reviewer: verdict_system` in config/prompts.yaml) forbids
  advice and pipeline names, and every number it writes must be in the facts or it is asked
  once more, then dropped. Its answer is cached on the review by a hash of the facts, so a
  `--force` re-review of an unchanged record does not call it again.

  Paper-specific knowledge belongs to the LLM's reading of the facts, not to new templates:
  a template is added only when a cause is frequent and its sentence mechanical.

Without an LLM, a cause with no template is shown in the checker's own words rather than
paraphrased by a guess.
"""
from __future__ import annotations

from pharmacolib.llm_defaults import ollama_host

from pharmacolib.llm_defaults import DEFAULT_BACKEND
import hashlib
import json
import re

_PARAM_WORDS = {
    "cl": "clearance", "clelim": "elimination clearance", "vd": "volume of distribution",
    "v": "volume of distribution", "ka": "absorption rate constant", "tlag": "absorption lag time",
    "f": "bioavailability", "k12": "central→peripheral rate constant",
    "k21": "peripheral→central rate constant", "k13": "central→second-peripheral rate constant",
    "k31": "second-peripheral→central rate constant", "q": "intercompartmental clearance",
    "q1": "intercompartmental clearance", "q2": "second intercompartmental clearance",
    "formation_rate": "formation", "kfm": "formation rate constant",
}
_SALTS = ("sodium", "potassium", "calcium", "hydrochloride", "hcl", "mesylate", "maleate",
          "sulfate", "sulphate", "phosphate", "acetate", "citrate", "tartrate", "fumarate",
          "succinate", "bromide", "chloride", "disodium", "besylate", "tosylate")
_CHECK_WORDS = {
    "cmax": "peak concentration (Cmax)", "tmax": "time of the peak (tmax)",
    "t_half_terminal": "terminal half-life", "t_half_beta": "terminal half-life",
    "t_half_alpha": "distribution half-life", "auc": "AUC", "cl": "clearance",
    "half_life_beta": "terminal half-life", "half_life": "half-life",
}


def _key(s) -> str:
    s = re.sub(r"[^a-z0-9]+", " ", str(s or "").lower()).strip()
    for salt in _SALTS:
        s = re.sub(rf"\s+{salt}$", "", s)
    return s


def _join(items: list[str]) -> str:
    items = [i for i in items if i]
    if len(items) <= 1:
        return "".join(items)
    return ", ".join(items[:-1]) + " and " + items[-1]


def _cap(s: str) -> str:
    return s[:1].upper() + s[1:] if s else s


def _drug_label(drug: str) -> str:
    return str(drug or "").replace("_", " ").strip()


def _is_drug(name, drug: str, names: set | None = None) -> bool:
    k = _key(name)
    return not k or k == _key(drug) or k in {_key(n) for n in (names or ())}


def _missing_phrase(toks: list[str], drug: str) -> str:
    """['Cl', 'Vd'] → "vincristine's clearance and volume of distribution";
    ['Cl[5-FU]', 'Vd[5-FU]', 'formation_rate'] → "5-FU's clearance and volume of distribution
    and its formation rate"."""
    by_mol: dict[str, list[str]] = {}
    formation = False
    for tok in toks:
        tok = re.sub(r"~.*$", "", str(tok).strip())      # 'formation_rate~unit_class_mismatch(…)'
        m = re.match(r"([^\[]+)(?:\[([^\]]+)\])?", tok)
        base, mol = (m.group(1).strip(), m.group(2)) if m else (tok, None)
        if base.lower() == "formation_rate":
            formation = True
            continue
        mol = None if mol in (None, "central") else mol
        by_mol.setdefault(mol or drug, []).append(_PARAM_WORDS.get(base.lower(), base))
    parts = [f"{mol}'s {_join(words)}" for mol, words in by_mol.items()]
    if formation:
        mets = [m for m in by_mol if m != drug]
        parts.append(f"the rate at which {mets[0]} is formed" if len(mets) == 1
                     else "the metabolite's formation rate")
    return _join(parts)


def _num(v) -> str:
    try:
        f = float(v)
    except (TypeError, ValueError):
        return str(v)
    return f"{f:.3g}"


def extracted(record: dict, drug: str, names: set | None = None) -> dict[str, list[str]]:
    """{molecule: ['CL 1.61 L/h', …]} — the structural values the record carries, by the
    molecule each row was attributed to (an untagged row is the drug's)."""
    out: dict[str, list[str]] = {}
    for p in (record or {}).get("parameters") or []:
        if p.get("value") is None or p.get("is_covariate_term") or p.get("parameter_id") == "Q900" \
                or str(p.get("role_hint") or "") in ("covariate", "iiv", "iov", "residual",
                                                     "genotype_group"):
            continue
        comp = str(p.get("compound") or "").strip()
        mol = drug if _is_drug(comp, drug, names) else comp
        lab = str(p.get("name") or p.get("label_verbatim") or p.get("parameter_id") or "?")
        lab = lab.split(" — ")[0].strip()
        unit = str(p.get("unit_verbatim") or "").strip()
        out.setdefault(mol, []).append(f"{lab} {_num(p.get('value'))}" + (f" {unit}" if unit else ""))
    return out


def _extracted_sentence(ext: dict[str, list[str]], limit: int = 8) -> str:
    if not ext:
        return "No parameter values were extracted."
    parts = []
    for mol, vals in ext.items():
        more = f", … (+{len(vals) - limit})" if len(vals) > limit else ""
        parts.append(f"{mol}: " + ", ".join(vals[:limit]) + more)
    return "Extracted — " + "; ".join(parts) + "."


def _others_clause(ext: dict, drug: str) -> str:
    """' — all 6 extracted parameters describe phenytoin, not fosphenytoin' when none is the
    drug's own: the usual cause of a missing parent value (prodrug, metabolite-only table)."""
    if not ext or drug in ext:
        return ""
    n = sum(len(v) for v in ext.values())
    return (f" — {'all ' if n > 1 else 'the '}{n} extracted parameter{'s' if n > 1 else ''} "
            f"describe{'' if n > 1 else 's'} {_join(list(ext))}, not {drug}")


def _check(checks: list, cid: str) -> dict:
    return next((c for c in checks or [] if str(c.get("id")) == cid), {}) or {}


def _quantity(cid: str) -> str:
    q = re.sub(r"^[A-Z]\d+_", "", cid)
    return _CHECK_WORDS.get(q, q.replace("_", " "))


def _reason(reason: str, *, record: dict, drug: str, checks: list, ext: dict,
            params_by_q: dict) -> tuple[str, str, bool] | None:
    """(summary, explanation, show extracted values) for a reason that has a TEMPLATE, else
    None — the LLM says it."""
    r = str(reason or "").strip()
    low = r.lower()

    m = re.match(r"model_quarantined:\s*(.+?)\s+left at base-class defaults", r)
    if m:
        toks = [t for t in re.split(r",\s*(?![^\[]*\])", m.group(1)) if t.strip()]
        missing = _missing_phrase(toks, drug)
        return (f"No value for {missing}{_others_clause(ext, drug)}",
                f"The model was built, but {missing} had no value, so a library placeholder "
                f"stood in and the model was held back rather than published with an invented "
                f"number.", True)
    if low.startswith("no structural parameters extracted"):
        return ("No model parameters were extracted from this paper",
                "Nothing in the extracted data describes the drug's disposition, so there is "
                "no model to build.", False)
    m = re.match(r"split column '(.+?)' is a table statistic", r)
    if m:
        return (f"'{m.group(1)}' is a column of the estimates table, not a study population",
                f"The table was split into one record per column, and '{m.group(1)}' holds a "
                f"statistic rather than a second set of estimates.", False)
    if low.startswith("missing key parameters"):
        rest = r.split("—", 1)[1].strip() if "—" in r else ""
        return ("The paper reports none of the model's key parameters",
                ("The values on this record come from other papers." if "other p" in rest
                 else "No clearance, volume or rate constant of the model is reported in it."),
                True)
    if low.startswith("no distribution volume and no clearance"):
        why = re.search(r"\(([^)]+)\)", r)
        return ("No volume or clearance — not a compartmental population PK model",
                "The paper reports no distribution volume and no clearance or elimination rate"
                + (f"; it is an {why.group(1)}" if why else "") + ".", False)
    if low.startswith("disposition incomplete —") and "review-gap-filled" in low:
        donors = re.search(r"review-gap-filled from other paper\(s\): (.+?)(?: —|$)", r,
                           re.IGNORECASE)
        source_note = (f" ({donors.group(1)})" if donors else
                       " whose same-paper source could not be verified")
        source_kind = "Review values from other papers" if donors else "Gap-filled values"
        return ("This paper's disposition core is incomplete",
                "A volume and a clearance/elimination estimate from this paper are needed to "
                "build its model. " + source_kind + source_note
                + " cannot stand in for this paper's evidence.", True)
    m = re.match(r"disposition incomplete — only (.+?) extracted", r)
    if m:
        have = m.group(1).replace("clearance/elimination", "clearance")
        need = "volume" if "clearance" in have else "clearance"
        return (f"Only {have} was extracted — no {need}",
                f"A model needs both clearance and volume; without the {need} it could only be "
                f"built on a library default, so it was not.", True)
    if low.startswith("c5 dimensioned parameter(s) without a unit"):
        qs = re.findall(r"Q\d+", r)
        labs = _join([params_by_q.get(q, q) for q in qs])
        return (f"{_cap(labs)} {'has' if len(qs) == 1 else 'have'} no unit",
                "Without a unit the value cannot be converted, so the model cannot use it.", True)
    if r.startswith("C6_cl_magnitude") and "ratio None" in r:
        return ("The clearance plausibility check could not be computed",
                "The check had no reference to compare the clearance against, so the value is "
                "unverified rather than shown to be wrong.", True)
    if low.startswith("unreported model parameter default(s):"):
        names = r.split(":", 1)[1].strip()
        return (f"{_cap(names)} use library defaults, not estimates from this paper",
                "These values affect the simulated profile but are not supported by this paper; "
                "they need to be extracted or explicitly justified as conventions.", True)
    m = re.match(r"(T1_\w+|C1_half_life\w*)(?: failed)?(?: \(ratio ([^)]+)\))?$", r)
    if m:
        c = _check(checks, m.group(1))
        ratio = m.group(2) if m.group(2) not in (None, "None") else c.get("ratio")
        exp, obt = c.get("expected"), c.get("obtained")
        nums = (f" (paper {_num(exp)}, model {_num(obt)})" if exp is not None and obt is not None
                else f" (model/paper ratio {_num(ratio)})" if ratio not in (None, "None") else "")
        q = _quantity(m.group(1))
        return (f"The model does not reproduce the paper's {q}{nums}",
                f"Simulated as the paper dosed it, the model's {q} differs from the value the "
                f"paper reports by more than the tolerance.", True)
    if r.startswith("T2_covariates_not_exercised"):
        return ("The covariate scenarios were not simulated",
                "The base model was simulated, not the covariate effects the record defines.",
                False)
    if low == "model_not_built":
        return ("No model has been built from this record yet", "", False)
    if low == "not_simulated":
        return ("The model was built but has not been simulated yet", "", False)
    return None


def _gap_sentence(gap: dict | None, keys: list[str]) -> str:
    """The reviewer's named pipeline limitation, said without naming pipeline internals — and
    not at all when a reason above has already said it."""
    if not gap:
        return ""
    comp = str(gap.get("component") or "")
    ev = [str(e) for e in gap.get("evidence") or []]
    said = " ".join(keys).lower()
    if comp == "reviewer_tooling":
        return ("" if "ratio none" in said else
                "The check could not compute a comparison, so this is inconclusive rather "
                "than a demonstrated error.")
    if comp == "fulltext":
        return ("Only the abstract was available, so reported summary statistics stand in "
                "for a fitted model.")
    if comp == "engineer":
        return "" if "nonlinear" in said else "No model template covers this structure."
    if comp == "scholar":
        return ("A reported unit could not be converted"
                + (f" ({_join(ev)})" if ev else "") + ", so that value has no SI equivalent.")
    if comp == "ontology":
        return "A reported parameter has no ontology code, so it could not be linked."
    return _cap(str(gap.get("statement") or "")) + "." if gap.get("statement") else ""


# ── the LLM, for causes without a template ─────────────────────────────────────────────

VERDICT_SYSTEM = (
    "You write the verdict note of a pharmacokinetic model review, for a pharmacometrician "
    "reading the record's page. The FACTS are one model record extracted from one paper "
    "(molecules, parameters with values, units and — under 'meaning' — what each parameter "
    "is; trust the meaning over the label) and the review's findings "
    "(the reasons it was refused or held back, the checks that failed with their numbers, the "
    "model builder's substitutions, a second reader's disagreements).\n"
    "Write:\n"
    "- summary: ONE sentence, at most 30 words, saying what is wrong with this record — and so "
    "why it was refused or not published — concretely: which parameter, which molecule, "
    "which value. Not a question, no label like 'Why:'.\n"
    "- detail: two to four sentences on what in the record shows it. If the findings are "
    "inconclusive (a check that could not compute), say so plainly.\n"
    "Rules: use ONLY the facts; every number you write must appear in the facts. Give NO "
    "advice, no next steps, no 'check'/'re-run'/'verify'. Write for a pharmacometrician who "
    "knows nothing of this software: never mention files, software components (engineer, "
    "scholar, reviewer, pipeline, stage, template, base class, conversion table, rule), "
    "check ids (C8, T6 …), ontology codes (Q22 …) or model variable names (central.C); say "
    "what they mean in pharmacokinetic terms. "
    "ESTABLISHED sentences are already correct for their causes — keep their content and "
    "add what the other causes mean.\n"
    "Glossary: 'left at base-class defaults' = no value was extracted, so a library "
    "placeholder would have been used, and the model was held back; 'unit … missing from the "
    "conversion table' = a unit that could not be converted to SI; 'topology' = model "
    "structure; 'ratio None' = the check "
    "could not compute a comparison; 'abstract-only' = only the paper's abstract was read, so "
    "its summary statistics stand in for a fitted model; 'unreachable/orphan compartment or "
    "unlinked metabolite' = a compartment or metabolite has no path from the dose; "
    "'deviations' = what the model builder assumed, defaulted or changed.")
_SCHEMA = {"type": "object",
           "properties": {"summary": {"type": "string"}, "detail": {"type": "string"}},
           "required": ["summary", "detail"]}
_NUM = re.compile(r"(?<![\w.])[-−]?\d+(?:[.,]\d+)?(?:e[-+]?\d+)?", re.I)


_ONTOLOGY: dict | None = None


def _meaning(pid) -> str:
    """What a linked parameter IS, from the PK ontology ('Q23' → 'CLb: Blood clearance …') —
    a bare label misleads the writer (midazolam's 'fe' read as bioavailability, 'λ2' as the
    terminal half-life). '' for an unlinked row or the generic equation-variable bucket."""
    global _ONTOLOGY
    if not pid or pid in ("Q900", "Q100"):
        return ""
    if _ONTOLOGY is None:
        try:
            from pharmacolib.pk.scholarv2 import _load_ontology
            _ONTOLOGY = _load_ontology().get("id_row") or {}
        except Exception:
            _ONTOLOGY = {}
    r = _ONTOLOGY.get(str(pid)) or {}
    name = str(r.get("parameter_name") or "").strip()
    desc = re.split(r"(?<=\.)\s", str(r.get("parameter_description") or "").strip())[0]
    return (f"{name}: {desc}" if desc else name)[:160].rstrip()


def facts(record: dict, *, drug: str, names: set | None, status: str, blocking: list,
          advisory: list, checks: list, gap: dict | None, deviations: list | None = None,
          cross_check: list | None = None, established: list | None = None) -> str:
    """The facts the LLM may use, as compact YAML."""
    import yaml
    rec = record or {}
    params = []
    for p in (rec.get("parameters") or [])[:40]:
        row = {k: p.get(k) for k in ("name", "label_verbatim", "value", "unit_verbatim",
                                     "compound", "role_hint") if p.get(k) not in (None, "", [])}
        m = _meaning(p.get("parameter_id"))
        if m:
            row["meaning"] = m
        params.append(row)
    f = {"drug": drug, "drug_names": sorted(names or [])[:6] or None,
         "paper": rec.get("stem"), "population": rec.get("population"),
         "measured_compound": rec.get("measured_compound"),
         "structure": rec.get("topology_template"),
         "source_text": (rec.get("provenance") or {}).get("source")
         if isinstance(rec.get("provenance"), dict) else None,
         "metabolites": rec.get("metabolites") or None, "links": rec.get("links") or None,
         "parameters": params or None,
         "verdict": status, "reasons": list(blocking or []) or None,
         "caveats": list(advisory or []) or None,
         "failed_checks": [{k: c.get(k) for k in ("id", "expected", "obtained", "ratio", "note")
                            if c.get(k) not in (None, "")}
                           for c in checks or [] if c.get("status") == "fail"] or None,
         "pipeline_limitation": (gap or {}).get("statement"),
         "model_builder_substitutions": deviations or None,
         "second_reader_disagrees_on": cross_check or None,
         "established": established or None}
    return yaml.safe_dump({k: v for k, v in f.items() if v not in (None, [], {})},
                          sort_keys=False, allow_unicode=True, width=110)


def xc_disagreements(cc: dict) -> list[dict]:
    """[{field, this_record, second_reader, reader}] from a record's cross_check block — the
    fields an independent reading of the paper did not agree on."""
    cc = cc or {}
    readers = cc.get("readers") or {}
    if not readers and (cc.get("fields") or cc.get("disagreements")):
        readers = {str((cc.get("models") or {}).get("secondary") or cc.get("secondary_model")
                       or "second reader"): {"fields": cc.get("fields") or cc.get("disagreements")}}
    out = []
    for model, e in readers.items():
        for f in (e or {}).get("fields") or []:
            if str(f.get("agreement")) == "exact":
                continue
            out.append({"field": f.get("path"), "this_record": f.get("primary"),
                        "second_reader": f.get("secondary"), "reader": model})
    return out[:8]


# Software vocabulary a domain reader cannot use — a generic OUTPUT check (like the number
# check), not a statement about any cause.
_JARGON = re.compile(r"\b(?:engineer|scholar|reviewer agent|pipeline|base[- ]class|template|"
                     r"conversion table|deterministic|stage|yaml|json)\b|\b[CT]\d+[a-z]?_\w+|"
                     r"\b[CT]\d+[a-z]?\b(?= check)|\bQ\d{2,3}\b|\b\w+\.C\b", re.I)


def _numbers_ok(text: str, fact_text: str) -> list[str]:
    """Numbers in *text* that are not in the facts (small counts are allowed)."""
    have = {n.replace("−", "-").replace(",", ".").rstrip("0").rstrip(".")
            for n in _NUM.findall(fact_text)}
    bad = []
    for n in _NUM.findall(text):
        k = n.replace("−", "-").replace(",", ".").rstrip("0").rstrip(".")
        try:
            small = float(k) == int(float(k)) and abs(float(k)) <= 12
        except ValueError:
            small = False
        if k and k not in have and not small:
            bad.append(n)
    return bad


def _llm(fact_text: str, make_backend_fn) -> tuple[dict | None, str]:
    from pharmacolib.config_loader import prompt
    system = prompt("reviewer", "verdict_system", VERDICT_SYSTEM)
    note = ""
    for _ in range(2):
        try:
            raw = make_backend_fn().complete_json(system, "FACTS:\n" + fact_text + note, _SCHEMA)
            a = json.loads(raw[raw.find("{"):raw.rfind("}") + 1])
        except Exception as e:
            return None, f"LLM call failed ({type(e).__name__})"
        summ, det = str(a.get("summary") or "").strip(), str(a.get("detail") or "").strip()
        if not summ:
            note = "\n\nYour previous answer had an empty summary."
            continue
        bad = _numbers_ok(summ + " " + det, fact_text)
        jargon = sorted({m.group(0) for m in _JARGON.finditer(summ + " " + det)})
        if not bad and not jargon:
            return {"summary": summ, "detail": det}, ""
        note = "\n\nYOUR PREVIOUS ANSWER:\n" + json.dumps({"summary": summ, "detail": det})
        if bad:
            note += (f"\nIt used numbers that are not in the facts: {', '.join(bad[:5])}. "
                     f"Use only numbers from the facts.")
        if jargon:
            note += (f"\nIt used software terms a pharmacometrician cannot know: "
                     f"{', '.join(jargon[:6])}. Say what they mean in PK terms instead.")
    return None, "LLM answer unusable (numbers not in the facts, or software terms)"


def plain_verdict(record: dict, *, drug: str, status: str, blocking: list, advisory: list = (),
                  checks: list = (), gap: dict | None = None, names: set | None = None,
                  make_backend_fn=None, written_by: dict | None = None,
                  deviations: list | None = None,
                  cross_check: list | None = None, previous: dict | None = None) -> dict:
    """{'summary', 'detail', 'generated_by': template|llm|raw, 'facts_hash'?} for a verdict."""
    record = record or {}
    drug = _drug_label(drug or record.get("drug") or "the drug")
    ext = extracted(record, drug, names)
    by_q = {}
    for p in record.get("parameters") or []:
        q = p.get("parameter_id")
        if q and q not in by_q:
            by_q[q] = str(p.get("name") or p.get("label_verbatim") or q).split(" — ")[0]
    reasons = [str(b) for b in (blocking or []) if str(b).strip()]
    fails = [str(c.get("id")) for c in (checks or []) if c.get("status") == "fail"
             and not any(str(c.get("id")) in b for b in reasons)]
    keys = list(dict.fromkeys(reasons + fails)) or [str(a) for a in advisory or []]
    caveat_only = not reasons and bool(advisory) and str(status) not in ("rejected",
                                                                         "needs_review")
    from pharmacolib import status_vocab
    label = status_vocab.label(status)
    parts = [(k, _reason(k, record=record, drug=drug, checks=list(checks or []), ext=ext,
                         params_by_q=by_q)) for k in keys]
    open_keys = [k for k, t in parts if t is None]
    done = [t for _, t in parts if t is not None]

    tail = []
    g = _gap_sentence(gap, keys)
    if g:
        tail.append(g)
    if ext and drug not in ext and not any("extracted parameter" in t[0] for t in done):
        tail.append(f"None of the extracted parameters is {drug}'s own; they describe "
                    f"{_join(list(ext))}.")
    show = any(t[2] for t in done) or bool(open_keys)
    listing = _extracted_sentence(ext) if show and (ext or done) else ""

    if open_keys and make_backend_fn is not None:
        fact_text = facts(record, drug=drug, names=names, status=status, blocking=reasons,
                          advisory=list(advisory or []), checks=list(checks or []), gap=gap,
                          deviations=deviations, cross_check=cross_check,
                          established=[t[0] + ". " + t[1] for t in done] or None)
        h = hashlib.sha1(fact_text.encode("utf-8")).hexdigest()[:16]
        prev = previous or {}
        who = dict(written_by or {})
        # reused only when the same facts went to the same model: a note is labelled with the
        # model that wrote it, so a backfill with another model must actually re-ask
        if prev.get("generated_by") == "llm" and prev.get("facts_hash") == h \
                and prev.get("summary") and \
                (prev.get("written_by") or {}).get("model") == who.get("model"):
            return {k: prev[k] for k in ("summary", "detail", "generated_by", "facts_hash",
                                         "written_by", "written_at") if k in prev}
        got, why = _llm(fact_text, make_backend_fn)
        if got:
            from datetime import datetime, timezone
            det = " ".join(x for x in [got["detail"], listing] if x)
            return {"summary": got["summary"].rstrip(".") + ".", "detail": det,
                    "generated_by": "llm", "facts_hash": h, "written_by": who or None,
                    "written_at": datetime.now(timezone.utc).isoformat(timespec="seconds")}
        print(f"[review_text] {record.get('stem')}: {why} — checker's words kept", flush=True)

    heads, seen = [], set()
    for h_, _, _ in done:                        # T1_t_half_beta and _terminal read alike
        k = re.sub(r"\s*\([^)]*\)$", "", h_)
        if k not in seen:
            seen.add(k)
            heads.append(h_)
    heads += [k for k in open_keys]              # no template, no LLM: the checker's words
    if heads:
        summary = "; ".join([heads[0]] + [x[:1].lower() + x[1:] for x in heads[1:2]]) \
            + (f" (+{len(heads) - 2} more)" if len(heads) > 2 else "")
        if caveat_only:
            # the public status leads, so the sentence cannot contradict the badge
            summary = f"{label}; " + summary[:1].lower() + summary[1:] + " (advisory)"
    else:
        summary = (f"{label}: every check that could be run on this record passed"
                   + ("; no value reported in the paper was compared with the simulation"
                      if str(status) == "simulated" else ""))
    detail = [t[1] for t in done if t[1]] + tail + ([listing] if listing else [])
    return {"summary": summary.rstrip(".") + ".",
            "detail": " ".join(dict.fromkeys(detail)).strip(),
            "generated_by": "raw" if open_keys else "template"}


# ── backfill: put existing reviews into words without re-reviewing ─────────────────────

def written_by_label(backend: str, model: str | None, url: str | None) -> dict:
    """{model, backend, host} of the LLM that wrote a note — rendered on the page as
    'reviewed by {model}'. The host is the URL's hostname only (never credentials)."""
    from urllib.parse import urlparse
    host = urlparse(url or "").hostname or "" if backend == "ollama" else backend
    return {"model": model or "", "backend": backend, "host": host}


def backfill(drug: str, *, make_backend_fn, written_by: dict | None = None,
             force: bool = False) -> int:
    """Rewrite reviewer_guidance {summary, detail} of every review of *drug* whose note is
    not already a template or an LLM answer for the same facts. Returns records changed."""
    import yaml
    from pathlib import Path
    from pharmacolib import paths
    from pharmacolib.pk import reviewer_agent as ra
    d = paths.find_drug_dir(f"drug_{re.sub(r'[^a-z0-9]+', '_', drug.lower()).strip('_')}")
    if not d:
        return 0
    pdir = Path(d) / "papers"
    rf = pdir / ra.REVIEW_FILE
    if not rf.is_file():
        return 0
    reviews = yaml.safe_load(rf.read_text(encoding="utf-8")) or {}
    interp = yaml.safe_load((pdir / "_interpretv2.yaml").read_text(encoding="utf-8")) \
        if (pdir / "_interpretv2.yaml").is_file() else {}
    xcheck = yaml.safe_load((pdir / "_xcheckv2.yaml").read_text(encoding="utf-8")) \
        if (pdir / "_xcheckv2.yaml").is_file() else {}
    names = ra._drug_name_set(d, drug)
    n = 0
    for uid, v in reviews.items():
        rv = (v or {}).get("review") or {}
        g = rv.get("reviewer_guidance") or {}
        if not rv or (g.get("generated_by") == "template" and not force):
            continue
        paper = uid.split("::")[0]
        rec = (interp or {}).get(uid) or (interp or {}).get(paper) or {}
        dev = None
        art = (rv.get("artifacts") or {}).get("deviation")
        if art and (Path(d) / "models" / "modelica" / art).is_file():
            dev = json.loads((Path(d) / "models" / "modelica" / art).read_text(encoding="utf-8"))
        new = ra._guidance(rec, rv.get("checks") or [], rv.get("scores") or {},
                           rv.get("final_status"), rv.get("route_to"),
                           rv.get("blocking_reasons") or [], rv.get("advisory_reasons") or [],
                           make_backend_fn, drug=drug, names=names, deviation=dev,
                           written_by=written_by,
                           cross_check=ra._xc_of(xcheck, uid, paper),
                           previous=None if force else g)
        if new.get("summary") != g.get("summary") or new.get("detail") != g.get("detail"):
            rv["reviewer_guidance"] = new
            n += 1
            by = ((new.get("written_by") or {}).get("model") if new["generated_by"] == "llm"
                  else new["generated_by"])
            print(f"[review_text] {drug}/{uid} [{by}]: {new['summary']}", flush=True)
    if n:
        ra._persist(rf, reviews)
    return n


def main() -> int:
    import argparse
    import sys
    ap = argparse.ArgumentParser(description="Put existing review verdicts into plain words "
                                 "(templates; the LLM for causes without one).")
    g = ap.add_mutually_exclusive_group(required=True)
    g.add_argument("--drug", action="append")
    g.add_argument("--source")
    ap.add_argument("--backend", default=DEFAULT_BACKEND, choices=["ollama", "openai", "einfracz", "anthropic",
                                                            "claude", "none"])
    ap.add_argument("--model", default="qwen3.8:27b-mtp-q8_0")
    ap.add_argument("--ollama-url", default=ollama_host())
    ap.add_argument("--force", action="store_true", help="ignore cached LLM text")
    ap.add_argument("--workers", type=int, default=1,
                    help="drugs in parallel (a hosted API takes several; a local host 1)")
    args = ap.parse_args()
    from pharmacolib import paths
    from pharmacolib.pk.agent import make_backend
    drugs = args.drug or [p.name[len("drug_"):] for p in paths.resolve_source_dirs(args.source)]
    make = None if args.backend == "none" else \
        (lambda: make_backend(args.backend, args.model, args.ollama_url))
    who = None if make is None else written_by_label(args.backend, args.model, args.ollama_url)
    print(f"[review_text] {len(drugs)} drug(s); text by "
          + (f"{who['model']} ({who['host']})" if who else "templates only"), flush=True)
    if args.workers > 1:
        from concurrent.futures import ThreadPoolExecutor
        with ThreadPoolExecutor(args.workers) as ex:
            total = sum(ex.map(lambda dr: backfill(dr, make_backend_fn=make, written_by=who,
                                                   force=args.force), drugs))
    else:
        total = sum(backfill(dr, make_backend_fn=make, written_by=who, force=args.force)
                    for dr in drugs)
    print(f"[review_text] {total} review note(s) rewritten across {len(drugs)} drug(s)")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
