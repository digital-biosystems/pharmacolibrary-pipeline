"""docs/agent_funnel.py — what each agent did with a drug's records: the scholar's validation,
the engineer's build and the reviewer's verdict, with the rules behind every failure.

One drug's counts are written into its index entry (build.model_stats_entry → "agents"); the
ledger sums them (ledger.model_stats → "agents") and the About page renders the totals
(build_set._agents_section). The unit is the record the drug page shows: a popPK record per
model, a PD record per response, a PGx record per paper and gene (release_numbers.py).

  scholar   every record: the closed-form validation (validate's provisional status) —
            passed (extracted, a PGx guideline estimate), needs review, rejected, or other
            (PGx evidence only, a hand-authored curated record, no verdict).
  engineer  the records the scholar passed (the engineer builds nothing else):
            popPK  built and simulated with no construction failure / a construction or
                   deviation check failed / quarantined (a parameter left at its default) /
                   built but not simulated / not built;
            PD     a sweep or biomarker model bound / refused (a missing Emax, EC50, slope) /
                   not a sweep model family (time-to-event, categorical, …).
            PGx has no engineer: its effects are applied to the popPK model.
  reviewer  the records with a reviewer verdict, in the public vocabulary (status_vocab).

Each failure is attributed to its rules: the agent's blocking reasons, normalised to a rule
code (C5, P11, T6, …) or a short phrase (rule()); a record failing on several rules counts
once under each. RULES says what every code means, for the glossary.
"""
from __future__ import annotations

import re

from pharmacolib import status_vocab

DOMAINS = ("pk", "pd", "pgx")

# What every rule checks, in a few words — the glossary under the About page's tables.
RULES: dict[str, str] = {
    # scholar, popPK (scholarv2.validate)
    "C0": "at least one numeric structural parameter",
    "C1": "half-life consistent with the extracted volume and clearance",
    "C2": "covariate model: reference values, signs and centring consistent",
    "C3": "clearance consistent with dose / AUC",
    "C4": "AUC consistent with its closed form",
    "C5": "unit present and of the parameter's dimension",
    "C6": "clearance of a plausible magnitude",
    "C7": "apparent parameters (CL/F, V/F) not double-corrected",
    "C8": "every compartment reachable; metabolites linked",
    "C9": "clearance and volume inside the physiological window",
    "missing key parameters": "the paper reports none of the model's key parameters",
    "disposition incomplete": "only a volume or only a clearance from this paper",
    "no distribution volume and no clearance/elimination": "no disposition parameter at all",
    "no kinetic quantity": "nothing kinetic was extracted",
    "a value printed only as a range": "a parameter given only as a range",
    "nonlinear topology": "a nonlinear (Michaelis-Menten, TMDD) model outside the templates",
    "split column is a table statistic": "a population split on a statistics column",
    # scholar, PD (scholarpd.validate_pd)
    "P1": "response at zero exposure equals the baseline",
    "P4": "turnover baseline equals kin/kout",
    "P6": "EC50 has the dimension of the driver concentration",
    "P8": "effect direction coherent with Emax",
    "P9": "values positive where required",
    "P10": "EC50 inside the observed exposure range",
    "P11": "the driver (dose or concentration) can be resolved",
    "P12": "response unit matches the biomarker",
    "categorical outside the template set": "a categorical response: no template",
    "tte outside the template set": "a time-to-event response: no template",
    # scholar, PGx (scholarpgx.validate)
    "G1": "reference phenotype captured",
    "G2": "the target parameter exists in the drug's PK/PD record",
    "G3": "mechanism and target parameter agree",
    "G6": "every phenotype resolved",
    "G7": "genotype-to-phenotype map resolved",
    "G9": "effect size has a valid dimension",
    # engineer, popPK (engineer_agent + reviewer construction checks)
    "not built": "no model was generated",
    "not simulated": "the model was generated but not simulated",
    "quarantined: parameters left at defaults": "a core or peripheral parameter left at its "
                                                "base-class default",
    "quarantined: peripheral compartment missing": "a 2C/3C record without its peripheral "
                                                   "parameters",
    "quarantined: negative parameter value": "a negative rate or volume",
    "T3": "construction: template, output variable, parameter coverage, derived parameters",
    "T6": "the engineer deviated from the record (a substitution or default)",
    # engineer, PD (engineer_pd)
    "no Emax/Imax": "no maximum effect: the effect term is missing",
    "no EC50/IC50": "no potency to sweep against",
    "no slope": "a linear record without its slope",
    "EC50 not a potency": "the EC50 is an interaction or covariate term",
    "biomarker kinetics incomplete": "production or loss of the biomarker missing",
    "not a sweep family": "a model family the engineer does not build (time-to-event, "
                          "categorical, effect compartment, TMDD, …)",
    # reviewer, popPK (reviewer_agent) and PD (reviewer_pd)
    "B4": "biomarker turnover: production, loss and driver links complete",
    "T0": "the analyte (or PD driver) is the drug, a synonym or a metabolite",
    "T1": "replication: the simulation reproduces the paper's reported values",
    "T2": "covariate scenarios / effect direction",
    "T4": "PD: E0 or Emax defaulted — a row the paper has is missing",
    "X1": "the second reader (cross-check) disputes the record",
    "cross_check_disputed": "the second reader (cross-check) disputes the record",
    "model_quarantined": "the engineer quarantined the model",
    "param_derived": "a model built from reported values (NCA, a review), not a fitted model",
    "unreported default": "a parameter the paper does not report (F, ka) set by default",
    "off_target_driver": "the response is driven by another drug",
    "paper_subject_is_other_drug": "the paper models another substance",
    "biomarker_kinetics_as_drug_pk": "biomarker kinetics read as drug PK",
    "analyte_mismatch": "the analyte is not this drug",
}

_CODE = re.compile(r"^([CPGTXB]\d+)[a-z]?(?:[_ ]|$)")
_SNAKE = re.compile(r"^([a-z][a-z0-9]*(?:_[a-z0-9]+)+):")


def rule(reason) -> str:
    """One blocking reason → its rule: a check code ('C5', 'P11', 'T6'), a snake-case kind
    ('model_quarantined'), or the reason's first clause."""
    s = str(reason or "").strip()
    m = _CODE.match(s)
    if m:
        return m.group(1)
    m = _SNAKE.match(s)
    if m:
        return m.group(1)
    low = s.lower()
    for key, pat in (("disposition incomplete", "disposition incomplete"),
                     ("missing key parameters", "missing key parameters"),
                     ("unreported default", "unreported model parameter default"),
                     ("split column is a table statistic", "split column"),
                     ("phenotype supplement", "phenotype supplement of"),
                     ("a value printed only as a range", "printed only as a range")):
        if low.startswith(pat):
            return key
    head = re.split(r" — |: | \(", s, maxsplit=1)[0]
    return re.sub(r"\s+", " ", head)[:70] or "(no reason stated)"


def _failed_checks(block: dict) -> list[str]:
    return [str(c.get("id") or "") for c in block.get("checks") or []
            if isinstance(c, dict) and c.get("status") == "fail"
            and c.get("severity", "blocking") == "blocking"]


def rules_of(block: dict) -> set[str]:
    """The rules a verdict failed on: its blocking reasons, else its failed blocking checks."""
    out = {rule(b) for b in block.get("blocking_reasons") or []}
    if not out:
        out = {rule(c) for c in _failed_checks(block)}
    return out or {"(no reason stated)"}


def _scholar_bucket(status) -> str:
    s = str(status or "")
    if s in ("extracted", "guideline_estimate", "engineer_replication"):
        return "passed"
    if s in ("needs_review", "route_to_review"):
        return "needs_review"
    if s == "rejected":
        return "rejected"
    return "other"


def _quarantine_rule(reason: str) -> str:
    t = str(reason or "").lower()
    if "default" in t:
        return "quarantined: parameters left at defaults"
    if "peripheral" in t:
        return "quarantined: peripheral compartment missing"
    if "negative" in t:
        return "quarantined: negative parameter value"
    return "quarantined: " + (rule(reason) if reason else "held back by the engineer")


def _pk_engineer(review: dict) -> tuple[str, set[str]]:
    """(outcome, rules) of the engineer for one popPK record the scholar passed, from the
    reviewer's view of the artifacts (model, simulation, construction checks)."""
    art = review.get("artifacts") or {}
    model = str(art.get("model") or "")
    construction = {re.sub(r"\[.*\]$", "", c.get("id", "")).split("_")[0]
                    for c in review.get("checks") or []
                    if isinstance(c, dict) and c.get("status") == "fail"
                    and c.get("severity") == "blocking"
                    and c.get("kind") in ("construction", "deviation")}
    if not model:
        return "not_built", {"not built"}
    if "_needs_review" in model:
        why = [str(b)[len("model_quarantined:"):].strip()
               for b in review.get("blocking_reasons") or []
               if str(b).startswith("model_quarantined:")]
        return "quarantined", {_quarantine_rule(w) for w in why} or {_quarantine_rule("")}
    if not art.get("sim"):
        return "not_simulated", {"not simulated"}
    if construction:
        return "check_failed", construction
    return "passed", set()


_PD_REFUSAL = (("no emax", "no Emax/Imax"), ("no ec50", "no EC50/IC50"), ("no slope", "no slope"),
               ("not a potency", "EC50 not a potency"),
               ("biomarker kinetics", "biomarker kinetics incomplete"))


def _pd_engineer_outcomes(slug: str) -> dict:
    """{record key: (outcome, rule)} from a dry run of the PD engineer (write=False: binds the
    records, writes nothing). Deterministic and cheap — no model is rendered or simulated."""
    from pharmacolib.pk import engineer_pd
    out = {}
    for e in engineer_pd.engineer_pd_sweeps(slug, write=False):
        if e.get("action") == "refused":
            why = str((e.get("binding") or {}).get("refused") or e.get("reason") or "")
            r = next((lab for pat, lab in _PD_REFUSAL if pat in why.lower()), rule(why))
            out[e["key"]] = ("refused", r)
        else:
            out[e["key"]] = ("built", None)
    return out


def _new() -> dict:
    return {"scholar": {}, "scholar_rules": {}, "engineer": {}, "engineer_rules": {},
            "reviewer": {}, "reviewer_rules": {}}


def _add(d: dict, k: str, n: int = 1) -> None:
    d[k] = d.get(k, 0) + n


def drug_funnel(a, recs: list[dict], pd_recs: list[dict], pgx_recs: list[dict],
                slug: str) -> dict:
    """{domain: {scholar, scholar_rules, engineer, engineer_rules, reviewer, reviewer_rules}}
    for one drug. *recs* are the popPK rows of build._records, *pd_recs* / *pgx_recs* those of
    build._pd_records / _pgx_records — the records the drug page shows."""
    out = {d: _new() for d in DOMAINS}

    # ── popPK
    f = out["pk"]
    for r in recs:
        val = r.get("validate") or {}
        b = _scholar_bucket(r.get("validate_status"))
        if r.get("curated") or (r.get("effective_status") == "curated"):
            b = "other"
        _add(f["scholar"], b)
        if b in ("needs_review", "rejected"):
            for x in rules_of(val):
                _add(f["scholar_rules"], f"{b}|{x}")
        review = r.get("review") or {}
        if b == "passed":
            _add(f["engineer"], "input")
            outcome, why = _pk_engineer(review)
            _add(f["engineer"], outcome)
            for x in why:
                _add(f["engineer_rules"], x)
        if review.get("final_status"):
            term = status_vocab.term(review["final_status"]) or "other"
            _add(f["reviewer"], term)
            if term in ("needs_review", "rejected"):
                for x in rules_of(review):
                    _add(f["reviewer_rules"], f"{term}|{x}")

    # ── PD
    f = out["pd"]
    pd_eng = None
    for r in pd_recs:
        key = r["key"]
        val = ((a.validatepd or {}).get(key) or {}).get("pd_validation") or {}
        b = _scholar_bucket(val.get("provisional_status") or (r.get("rec") or {}).get("status"))
        _add(f["scholar"], b)
        if b in ("needs_review", "rejected"):
            for x in rules_of(val):
                _add(f["scholar_rules"], f"{b}|{x}")
        rec = r.get("rec") or {}
        bio = (getattr(a, "reviewbiomarker", None) or {}).get(key)
        rv = bio or (a.reviewpd or {}).get(key) or {}
        rv = rv.get("review") if isinstance(rv.get("review"), dict) else rv
        if rec.get("status") == "extracted":            # the engineer's own gate (engineer_pd)
            if pd_eng is None:
                try:
                    pd_eng = _pd_engineer_outcomes(slug)
                except Exception:                       # noqa: BLE001 — counts, not a build
                    pd_eng = {}
            _add(f["engineer"], "input")
            outcome, why = pd_eng.get(key, ("not_sweep", "not a sweep family"))
            if outcome == "built" and "T1_closed_form" in _failed_checks(rv):
                outcome, why = "check_failed", "T1"
            _add(f["engineer"], {"built": "passed"}.get(outcome, outcome))
            if why:
                _add(f["engineer_rules"], why)
        if rv.get("final_status"):
            term = status_vocab.term(rv["final_status"]) or "other"
            _add(f["reviewer"], term)
            if term in ("needs_review", "rejected"):
                why = rules_of(rv)
                if bio and why == {"(no reason stated)"}:
                    # the biomarker reviewer gives no reason: its B4 checks were skipped for
                    # want of production / loss / driver links (pk.biomarker_turnover)
                    why = {"B4"}
                for x in why:
                    _add(f["reviewer_rules"], f"{term}|{x}")

    # ── PGx (one record per paper and gene; no engineer, no reviewer)
    f = out["pgx"]
    for r in pgx_recs:
        vals = [((a.validatepgx or {}).get(k) or {}).get("pgx_validation") or {}
                for k, _ in r.get("members") or [(r["key"], r.get("rec"))]]
        statuses = [v.get("provisional_status") or "" for v in vals]
        worst = next((s for s in ("rejected", "needs_review", "route_to_review") if s in statuses),
                     None)
        b = _scholar_bucket(worst or next((s for s in statuses if _scholar_bucket(s) == "passed"),
                                          statuses[0] if statuses else ""))
        _add(f["scholar"], b)
        if b in ("needs_review", "rejected"):
            for x in set().union(*(rules_of(v) for v in vals
                                   if _scholar_bucket(v.get("provisional_status")) == b)):
                _add(f["scholar_rules"], f"{b}|{x}")
    return {d: {k: v for k, v in f.items() if v} for d, f in out.items()}


def merge(total: dict, part: dict) -> dict:
    """Add one drug's funnel into *total* (in place); returns it."""
    for dom, blocks in (part or {}).items():
        t = total.setdefault(dom, {})
        for name, counts in (blocks or {}).items():
            tb = t.setdefault(name, {})
            for k, n in (counts or {}).items():
                _add(tb, k, int(n or 0))
    return total


# ── rendering (About page section, ledger group line) ─────────────────────────────────────

_DOM_LABEL = {"pk": "popPK", "pd": "PD", "pgx": "PGx"}
_SCHOLAR_COLS = (("passed", "Passed"), ("needs_review", "Needs review"),
                 ("rejected", "Rejected"), ("other", "Other"))
_ENGINEER_COLS = (("passed", "Built, passed"), ("check_failed", "Check failed"),
                  ("quarantined", "Quarantined"), ("not_simulated", "Not simulated"),
                  ("not_built", "Not built"), ("refused", "Refused"),
                  ("not_sweep", "No template"))


def _n(x) -> str:
    return f"{int(x or 0):,}"


def _get(ag: dict, scope: str, dom: str, block: str) -> dict:
    return ((ag.get(scope) or {}).get(dom) or {}).get(block) or {}


def _pair(ag: dict, dom: str, block: str, key: str) -> str:
    return "/".join(_n(_get(ag, s, dom, block).get(key)) for s in ("drug", "toxin"))


def _top_rules(ag: dict, dom: str, block: str, prefix: str | None, top: int) -> list[str]:
    tot: dict = {}
    for s in ("drug", "toxin"):
        for k, n in _get(ag, s, dom, block).items():
            if prefix is not None:
                if not k.startswith(prefix + "|"):
                    continue
                k = k.split("|", 1)[1]
            tot.setdefault(k, [0, 0])[0 if s == "drug" else 1] += int(n or 0)
    ranked = sorted(tot.items(), key=lambda kv: -sum(kv[1]))[:top]
    return [f"{k} {_n(d)}/{_n(t)}" for k, (d, t) in ranked]


def _rules_line(label: str, items: list[str]) -> str:
    return f"- *{label}:* " + " · ".join(items) + "\n" if items else ""


def about_section(ag: dict, *, counted: int = 0, pages: int = 0, top: int = 6) -> str:
    """The About page's 'Validation by agent' section from ledger.model_stats()['agents']."""
    if not any(ag.get(s) for s in ("drug", "toxin")):
        return ""
    doms = [d for d in DOMAINS if any((ag.get(s) or {}).get(d) for s in ("drug", "toxin"))]
    used: set[str] = set()

    def note(items):
        used.update(i.rsplit(" ", 1)[0] for i in items)
        return items

    L = ["## Validation by agent", "",
         "Every record passes three agents. The **scholar** extracts it and validates it against "
         "closed-form rules; the **engineer** builds and simulates a model of each record the "
         "scholar passed; the **reviewer** compares the simulation with the paper and gives "
         "the final verdict. Each cell is *drug records / toxin records*. A record failing "
         "several rules counts once under each, so rule counts can add up to more than the "
         "records.", "",
         "### Scholar (validation of the extraction)", "",
         "| Domain | Records | " + " | ".join(lb for _, lb in _SCHOLAR_COLS) + " |",
         "|---|" + "---:|" * (len(_SCHOLAR_COLS) + 1)]
    for d in doms:
        rec = "/".join(_n(sum(_get(ag, s, d, "scholar").values())) for s in ("drug", "toxin"))
        L.append(f"| {_DOM_LABEL[d]} | {rec} | "
                 + " | ".join(_pair(ag, d, "scholar", k) for k, _ in _SCHOLAR_COLS) + " |")
    L.append("")
    L.append("*Other*: PGx evidence-only records and hand-authored records, which the scholar "
             "does not validate.\n")
    for d in doms:
        for b, lb in (("rejected", "rejected"), ("needs_review", "needs review")):
            L.append(_rules_line(f"{_DOM_LABEL[d]} {lb}",
                                 note(_top_rules(ag, d, "scholar_rules", b, top))).rstrip("\n"))
    L += ["", "### Engineer (model build and simulation)", "",
          "The engineer takes the records the scholar passed (PD: those its interpretation "
          "marks extracted, which can differ from validation's verdict). popPK: a Modelica "
          "model built and "
          "simulated (*Check failed*: a construction or deviation check failed; *Quarantined*: "
          "a parameter left at its default). PD: an exposure-response sweep bound (*Refused*: "
          "a parameter the sweep needs is missing; *No template*: a model family the engineer "
          "does not build). PGx effects are applied to the popPK model, so PGx has no row.", "",
          "| Domain | Input | " + " | ".join(lb for _, lb in _ENGINEER_COLS) + " |",
          "|---|" + "---:|" * (len(_ENGINEER_COLS) + 1)]
    for d in ("pk", "pd"):
        if d in doms:
            L.append(f"| {_DOM_LABEL[d]} | {_pair(ag, d, 'engineer', 'input')} | "
                     + " | ".join(_pair(ag, d, "engineer", k) for k, _ in _ENGINEER_COLS) + " |")
    L.append("")
    for d in ("pk", "pd"):
        L.append(_rules_line(f"{_DOM_LABEL[d]} failures",
                             note(_top_rules(ag, d, "engineer_rules", None, top))).rstrip("\n"))
    terms = [t for t in status_vocab.ORDER
             if any(_get(ag, s, d, "reviewer").get(t) for s in ("drug", "toxin") for d in doms)]
    L += ["", "### Reviewer (final verdict)", "",
          "Records with a reviewer verdict, in the [status vocabulary](#record-status).", "",
          "| Domain | Reviewed | " + " | ".join(status_vocab.TERMS[t][0] for t in terms) + " |",
          "|---|" + "---:|" * (len(terms) + 1)]
    for d in ("pk", "pd"):
        if d in doms:
            rv = "/".join(_n(sum(_get(ag, s, d, "reviewer").values())) for s in ("drug", "toxin"))
            L.append(f"| {_DOM_LABEL[d]} | {rv} | "
                     + " | ".join(_pair(ag, d, "reviewer", t) for t in terms) + " |")
    L.append("")
    for d in ("pk", "pd"):
        for t in ("needs_review", "rejected"):
            L.append(_rules_line(f"{_DOM_LABEL[d]} {status_vocab.TERMS[t][0].lower()}",
                                 note(_top_rules(ag, d, "reviewer_rules", t, top))).rstrip("\n"))
    L.append("")
    gl = [f"| {k} | {RULES[k]} |" for k in sorted(used, key=lambda x: (len(x) > 4, x))
          if k in RULES]
    if gl:
        L += ["<details>", "<summary>What the rules check</summary>", "",
              "| Rule | Checks |", "|---|---|", *gl, "", "</details>", ""]
    if pages and counted < pages:
        L.append(f"Counted over {counted:,} of {pages:,} drug pages; the rest predate these "
                 "counts.\n")
    return "\n".join(x for x in L if x is not None) + "\n"


def group_line(ag: dict) -> str:
    """One line of a ledger panel or run group: scholar · engineer · reviewer totals."""
    def tot(dom, block, *keys):
        return sum(int(((ag.get(dom) or {}).get(block) or {}).get(k) or 0) for k in keys)
    if not ag:
        return ""
    sch = [f"{tot(d, 'scholar', 'passed')}/{tot(d, 'scholar', 'needs_review')}/"
           f"{tot(d, 'scholar', 'rejected')} {_DOM_LABEL[d]}" for d in DOMAINS
           if (ag.get(d) or {}).get("scholar")]
    eng = [f"{tot(d, 'engineer', 'passed')} of {tot(d, 'engineer', 'input')} {_DOM_LABEL[d]}"
           for d in ("pk", "pd") if (ag.get(d) or {}).get("engineer")]
    rv = {}
    for d in ("pk", "pd"):
        for t, n in ((ag.get(d) or {}).get("reviewer") or {}).items():
            rv[t] = rv.get(t, 0) + int(n or 0)
    rvs = [f"{status_vocab.TERMS[t][0]} {rv[t]:,}" for t in status_vocab.ORDER if rv.get(t)]
    return ('<p class="pnote">Validation by agent — scholar passed/needs review/rejected: '
            + (", ".join(sch) or "—") + " · engineer built and passed: "
            + (", ".join(eng) or "—") + " · reviewer: " + (", ".join(rvs) or "—")
            + ' (<a href="#/pipeline?id=validation-by-agent">definitions</a>)</p>\n')
