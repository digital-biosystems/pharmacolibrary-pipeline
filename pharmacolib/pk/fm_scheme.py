"""How a paper's fractions metabolised combine — read by the LLM when they cannot all be
fractions of the parent's clearance.

Jung_2024 (clopidogrel) reports fm1 = 0.125 (H4) and fm2 = 0.96 (carboxylic acid): 1.085 of the
parent's clearance, which no model can form. The paper's fm2 is the fraction METABOLISED and
fm1 is H4's share of it — H4 = fm1·fm2 = 0.12, CA = (1 − fm1)·fm2 = 0.84, 0.04 left to other
routes (the curated exemplar and Pharmacolibrary's own clopidogrel example read it so). Another
paper can mean the sequential reading (the second fm applies to what the first leaves). Which
one is a statement in the paper's model description, so the LLM reads it and the engineer
applies it:

    fm_scheme: {fractions: {H4: "fm1*fm2", CA: "(1-fm1)*fm2"},
                symbols: {fm1: 0.125, fm2: 0.96}, evidence: "..."}

The LLM writes each metabolite's fraction of the parent's clearance as an expression in the
paper's own fm symbols (what the paper states — Jung writes fmH4 = fm1·fm2); the code evaluates
it (the whitelisted evaluator of export.fmu) and refuses fractions that cannot all be formed.

Only asked when two metabolites carry an fm and their sum exceeds 1.
"""
from __future__ import annotations

import json
import re

_SYSTEM = (
    "A population PK model of a parent drug and two metabolites reports a fraction "
    "metabolised (fm) for each, and the fm values sum to more than 1, so they are not both "
    "fractions of the parent's total clearance. From the paper's model description, give for "
    "EACH metabolite the fraction of the parent's clearance (or dose) that forms it. PREFER "
    "the resulting fraction the paper REPORTS (e.g. 'predicted fmH4/fmcarbo values were "
    "0.120/0.84' -> '0.120' and '0.84'); otherwise an arithmetic expression in the paper's fm "
    "symbols listed below (only those symbols, numbers, + - * / and parentheses), e.g. "
    "'fm1*fm2' or '(1-fm1)*fm2'. Never invent a combination the paper does not state; give "
    "an empty expression if it says nothing. rest — the fraction going to OTHER routes, as "
    "the paper states it (e.g. 'fmothers = 1−fm2' -> '1-fm2'), or empty. Quote the "
    "sentence(s). JSON only.")


def _schema(names: list[str]) -> dict:
    return {"type": "object",
            "properties": {"fractions": {"type": "array", "items": {
                "type": "object",
                "properties": {"metabolite": {"type": "string", "enum": names},
                               "expression": {"type": "string"}},
                "required": ["metabolite", "expression"]}},
                "rest": {"type": "string"},
                "evidence": {"type": "string"}},
            "required": ["fractions", "rest", "evidence"]}


def _symbol(label: str, n: int) -> str:
    s = re.sub(r"[^A-Za-z0-9_]", "", str(label or ""))
    return s if re.match(r"[A-Za-z_]", s or "") else f"fm{n}"


def needed(rec: dict) -> list[tuple[str, float]]:
    """[(metabolite, fm)] when two metabolites carry an fm summing above 1, else []."""
    names = [m.get("name") for m in (rec.get("metabolites") or [])[:2] if m.get("name")]
    fms = []
    for n in names:
        p = next((p for p in rec.get("parameters") or [] if p.get("parameter_id") == "Q45"
                  and str(p.get("compound") or "") == n), None)
        try:
            v = float(p.get("value")) if p else None
        except (TypeError, ValueError):
            v = None
        if v is not None and v > 1:
            v = v / 100.0
        if v is not None:
            fms.append((n, v))
    return fms if len(fms) == 2 and sum(v for _, v in fms) > 1.0 + 1e-6 else []


def decide(rec: dict, *, paper_text: str, make_backend_fn) -> str | None:
    """Stamp rec['fm_scheme'] = {fractions: {metabolite: expr}, symbols: {sym: fm}, evidence}
    from the paper; returns a flag line, or None when not needed."""
    fms = needed(rec)
    if not fms or make_backend_fn is None:
        return None
    names = [n for n, _ in fms]
    syms = {}
    for i, (n, v) in enumerate(fms, start=1):
        lab = next((p.get("label_verbatim") for p in rec.get("parameters") or []
                    if p.get("parameter_id") == "Q45" and p.get("compound") == n), None)
        syms[_symbol(lab, i)] = (n, v)
    paras = [x.strip() for x in re.split(r"\n\s*\n|(?<=\.)\s{2,}", paper_text or "") if x.strip()]
    hits = [p[:900] for p in paras if re.search(r"\bf\s*m\w*|fraction|formation|"
                                                r"metaboli[sz]ed", p, re.I)][:10]
    user = ("fm SYMBOLS (metabolite, value):\n"
            + "\n".join(f"- {sym} = {v:g}  ({n})" for sym, (n, v) in syms.items())
            + "\n\nPAPER TEXT (excerpts):\n" + ("\n\n".join(hits) or "(none)"))
    from pharmacolib.export.fmu import eval_modelica
    symvals = {k: v for k, (_, v) in syms.items()}
    scheme, got, note = None, None, ""
    for attempt in range(2):
        try:
            raw = make_backend_fn().complete_json(_SYSTEM, user + note, _schema(names))
            a = json.loads(raw[raw.find("{"):raw.rfind("}") + 1])
        except Exception as e:
            return f"fm scheme: LLM call failed ({type(e).__name__}) — fm values left as printed"
        fr = {x.get("metabolite"): str(x.get("expression") or "").strip()
              for x in a.get("fractions") or [] if x.get("metabolite") in names}
        scheme = {"fractions": fr, "rest": str(a.get("rest") or "").strip(),
                  "symbols": symvals, "evidence": str(a.get("evidence") or "")[:300]}
        got = fractions({"fm_scheme": scheme}, {})
        rest = eval_modelica(scheme["rest"], symvals) if scheme["rest"] else None
        total = (sum(got.values()) if got else 0.0) + (rest or 0.0)
        if got and set(got) == set(names) and (rest is None or abs(total - 1.0) <= 0.02):
            break
        # a formula printed as '1−fm1∙fm2' where the paper meant (1−fm1)∙fm2 (parentheses lost
        # in the PDF text) sums to more than 1 with the rest: say so and ask once more
        note = (f"\n\nYOUR PREVIOUS ANSWER: fractions {fr}, rest {scheme['rest']!r} add up to "
                f"{total:.3f}, not 1. Prefer the fractions the paper REPORTS as numbers; a "
                f"formula in the extracted text may have lost its parentheses.")
        got = None
    if not got or set(got) != set(names):
        return (f"fm scheme: fm values sum to {sum(v for _, v in fms):.3g} > 1 and the paper's "
                f"combination could not be read consistently — no parent–metabolite template built")
    rec["fm_scheme"] = scheme
    return ("fm scheme: " + ", ".join(f"{m} = {fr[m]} = {got[m]:.3g} of CL" for m in names))


def stamp(rec: dict, answer: dict) -> str | None:
    """decide() from an answer already in hand — PK v3's reading call asks the same question
    (pk.scholarpk_v3): *answer* = {fractions: {metabolite: expression}, rest, evidence}.
    Stamps rec['fm_scheme'] only when it evaluates to fractions that can all be formed."""
    fms = needed(rec)
    if not fms or not answer:
        return None
    names = [n for n, _ in fms]
    symvals = {}
    for i, (n, v) in enumerate(fms, start=1):
        lab = next((p.get("label_verbatim") for p in rec.get("parameters") or []
                    if p.get("parameter_id") == "Q45" and p.get("compound") == n), None)
        symvals[_symbol(lab, i)] = v
    low = {str(k).strip().lower(): str(v or "").strip()
           for k, v in (answer.get("fractions") or {}).items()}
    fr = {n: low.get(n.lower(), "") for n in names}
    from pharmacolib.export.fmu import eval_modelica
    rest_x = str(answer.get("rest") or "").strip()
    rest = eval_modelica(rest_x.replace("−", "-"), symvals) if rest_x else None

    def _try(fr_):
        sc = {"fractions": fr_, "rest": rest_x, "symbols": symvals,
              "evidence": str(answer.get("evidence") or "")[:300]}
        g = fractions({"fm_scheme": sc}, {})
        ok = bool(g) and set(g) == set(names) and (
            rest is None or abs(sum(g.values()) + rest - 1.0) <= 0.02)
        return sc, (g if ok else None)

    fr = {m: e.replace("−", "-").replace("∙", "*").replace("·", "*") for m, e in fr.items()}
    scheme, got = _try(fr)
    if got is None:
        # the PDF text loses parentheses: '1−fm1∙fm2' printed for (1−fm1)∙fm2 (Jung_2024) —
        # the reading copies it faithfully and the fractions no longer add up with the rest
        fixed = {m: re.sub(r"^\s*1\s*-\s*(\w+)\s*\*\s*(\w+)\s*$", r"(1-\1)*\2", e)
                 for m, e in fr.items()}
        if fixed != fr:
            scheme, got = _try(fixed)
            fr = fixed if got else fr
    if got is None:
        return (f"fm scheme: the reading's combination {fr} (rest {rest_x!r}) does not give "
                f"fractions that can all be formed and add up to 1 — fm values left as printed")
    rec["fm_scheme"] = scheme
    return ("fm scheme (read with the parameters): "
            + ", ".join(f"{m} = {fr[m]} = {got[m]:.3g} of CL" for m in names))


def fractions(rec: dict, fm: dict[str, float]) -> dict[str, float] | None:
    """{metabolite: fraction of the parent's CL forming it} from the record's fm_scheme, or
    None when it does not evaluate to fractions that can all be formed (each in [0, 1], the
    sum ≤ 1)."""
    from pharmacolib.export.fmu import eval_modelica
    sc = rec.get("fm_scheme") or {}
    syms = dict(sc.get("symbols") or {})
    out = {}
    for m, expr in (sc.get("fractions") or {}).items():
        v = eval_modelica(expr, syms) if expr else None
        if v is None or not (0.0 <= v <= 1.0):
            return None
        out[m] = v
    if not out or sum(out.values()) > 1.0 + 1e-6:
        return None
    return out
