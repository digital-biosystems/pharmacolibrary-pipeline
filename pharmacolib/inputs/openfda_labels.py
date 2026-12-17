"""Drug-to-actor roles read from the FDA's own product labels (openFDA).

    https://api.fda.gov/drug/label.json — the Structured Product Labels the FDA publishes.
    openFDA dedicates its content to the public domain (CC0 1.0, https://open.fda.gov/license),
    and the labels themselves are a work of the manufacturers published by the U.S. Government.

Why: the public build lost DrugBank's curated enzyme and transporter lists. The FDA's table of
substrates, inhibitors and inducers (`inputs.fda_ddi`) replaces them for 74 drugs; the labels
reach thousands, because almost every label states in prose what the FDA's table states for a
handful of index drugs:

    "Telmisartan is not metabolized by the cytochrome P450 system and had no effects in vitro
     on cytochrome P450 enzymes, except for some inhibition of CYP2C19."

This module turns such sentences into the same rows `open_actors` already shapes:
(drug, gene, kind, role, setting, strength) with the sentence kept as the quote.

Prose is not a table, so the reading is deliberately narrow. A row is written only when all of
these hold; everything else is dropped rather than guessed:

  one ingredient     The label's openfda.generic_name must name ONE active ingredient. A
                     combination label ("hydrocodone bitartrate and acetaminophen") states
                     facts about both, and nothing in the sentence says which one, so the
                     whole label is skipped (SKIPPED['combination']).
  the drug is the    A label quotes other drugs constantly ("ketoconazole, a strong CYP3A4
  subject            inhibitor, increased the AUC of ..."). The subject of the role phrase
                     must be this drug, its pronoun, or a word for its own substance; a
                     sentence that names another KB drug before the role phrase is dropped
                     (SKIPPED['other_subject']).
  not negated        "does not inhibit", "is not a substrate", "is not expected to inhibit"
                     (SKIPPED['negated']). A negative statement is a fact, but it is not the
                     row shape adme_sites uses, so it is counted and dropped.
  a named protein    The actor must resolve to a gene symbol through open_actors.genes_of:
                     CYP3A4, "P-gp", "OATP1B1". "cytochrome P450 enzymes" names no member and
                     is dropped (SKIPPED['vague_actor']).

    python -m pharmacolib.inputs.openfda_labels --sample 150     # fetch and write a snapshot
    python -m pharmacolib.inputs.openfda_labels --adme --llm     # + the model's second pass
    python -m pharmacolib.inputs.openfda_labels --evaluate       # score it against DrugBank

--llm adds a second pass over what the patterns refuse. Measured on 25 labels, 254 sentences
name both the drug and an actor and the patterns convert 37 of them; of the 217 left, 100 are
a coadministration clause and 20 a bare result. Those carry the rows the public build most
needs, and no pattern can reach them, because the role word belongs to the OTHER drug:

    "Taletrectinib C max decreased by 42% and AUC by 86% following concomitant administration
     of rifampin (strong CYP3A and P-gp inducer)."           -> taletrectinib: CYP3A substrate
    "Effect of Capivasertib on UGT1A1 Substrates: TRUQAP is predicted to increase raltegravir
     (UGT1A1 substrate) AUC by up to 1.7-fold."               -> capivasertib: UGT1A1 inhibitor

The model reads only those leftover sentences, one call per label, and may answer only with
the genes the sentence itself names (llm_rows checks every one against the sentence and drops
the rest). Its rows carry pattern 'llm', basis 'stated' or 'inferred', and the sentence, so
they stay separable from the pattern rows for ever after.

writes openfda-labels-<date>.json into the raw inputs, shaped like `inputs.fda_ddi`'s snapshot
so `open_actors` can read it the same way.

Rate limit: without an API key openFDA allows 1,000 requests a day per IP and 40 a minute; one
request covers one ingredient. A key raises that to 120,000 a day and 240 a minute. The key is
read from OPENFDA_API_KEY, else the private file OPENFDA_API_KEY_FILE (default
~/.config/pharmacolibrary/openfda_api_key, mode 600, outside the repository), the same way
`literature.fetch_pubmed` reads the NCBI key, so a queued run uses it without the key passing
through a script or a log.
"""
from __future__ import annotations

import argparse
import json
import os
import re
import threading
import time
import urllib.parse
from concurrent.futures import ThreadPoolExecutor
from datetime import date, datetime, timezone
from pathlib import Path

import requests

from pharmacolib import paths, tls

API = "https://api.fda.gov/drug/label.json"
# openFDA's own pacing: 240 requests a minute with a key, 40 without
DELAY_WITH_KEY = 0.26
DELAY_NO_KEY = 1.6
SOURCE = "FDA product labels (openFDA, api.fda.gov/drug/label)"
LICENCE = "public domain (CC0 1.0, https://open.fda.gov/license)"
# the label sections that carry interaction prose; order matters only for the quote
SECTIONS = ("clinical_pharmacology", "pharmacokinetics", "drug_interactions",
            "drug_and_or_laboratory_test_interactions")
ROLES = ("substrate", "inhibitor", "inducer")

# ── the actor vocabulary ───────────────────────────────────────────────────────────────────
# What a label may call an ADME protein. The regex finds the candidate; open_actors.genes_of
# turns it into gene symbols (and refuses a family that names no member).
_ACTOR = (r"(?:CYP\s?[0-9]+[A-Z]+[0-9]*(?:\s*/\s*[0-9A-Z]+)?|UGT\s?[0-9]+[A-Z]+[0-9]*|"
          r"SULT[0-9]+[A-Z]+[0-9]*|NAT[12]|TPMT|DPYD|ALDH2|ADH1[ABC]|CES[12]|"
          r"P-?gp|P-?glycoprotein|BCRP|BSEP|MRP[0-9]|OATP[0-9][A-Z][0-9]|OAT[0-9]|OCT[0-9]|"
          r"MATE-?[0-9](?:\s?-?\s?K)?|ABC[BCG][0-9]+|SLCO[0-9][A-Z][0-9]|SLC[0-9]+A[0-9]+|"
          r"URAT1|OCTN[12]|ENT[12]|NTCP|PEPT[12])")
_ACTORS = re.compile(_ACTOR, re.I)
# an actor list in one phrase: "CYP2C9 and CYP2C19", "CYP1A2, CYP2C19 and CYP3A4"
_ACTOR_LIST = rf"(?P<actors>{_ACTOR}(?:\s*(?:,|and|or|/)\s*{_ACTOR})*)"

# ── the sentence patterns ──────────────────────────────────────────────────────────────────
# Each is (name, role, regex). The regex must match from the start of the subject, so the
# subject guard below can see what the sentence is about. SUBJ matches the drug itself.
_SUBJ = r"(?P<subj>[A-Za-z][A-Za-z0-9‐-―\-'’, ]{0,60}?)"
_STRENGTH = r"(?:(?P<strength>strong|moderate|weak|potent)\s+)?"
# the adverbs a label puts after the verb. 'not' and 'only' are included on purpose: the
# sentence must MATCH so the negation guard below can see it and count it, instead of the
# pattern quietly failing on "is not metabolized by CYP3A4"
_ADV = r"(?:(?:[a-z]+ly|not|also|only|in\s+part)\s+){0,3}"
PATTERNS: tuple[tuple[str, str, re.Pattern], ...] = (
    ("is_inhibitor", "inhibitor", re.compile(
        rf"{_SUBJ}\b(?:is|was|are|were)\s+{_ADV}an?\s+{_STRENGTH}inhibitors?\s+of\s+{_ACTOR_LIST}", re.I)),
    ("inhibits", "inhibitor", re.compile(
        rf"{_SUBJ}\b(?:inhibits?|inhibited)\s+(?:the\s+activity\s+of\s+)?{_ACTOR_LIST}", re.I)),
    ("inhibition_of", "inhibitor", re.compile(
        rf"{_SUBJ}\b(?:causes?|caused|showed|shows|produces?)\s+{_STRENGTH}inhibition\s+of\s+{_ACTOR_LIST}", re.I)),
    ("is_inducer", "inducer", re.compile(
        rf"{_SUBJ}\b(?:is|was|are|were)\s+{_ADV}an?\s+{_STRENGTH}inducers?\s+of\s+{_ACTOR_LIST}", re.I)),
    ("induces", "inducer", re.compile(
        rf"{_SUBJ}\b(?:induces?|induced)\s+(?:the\s+activity\s+of\s+)?{_ACTOR_LIST}", re.I)),
    ("is_substrate", "substrate", re.compile(
        rf"{_SUBJ}\b(?:is|was|are|were)\s+{_ADV}an?\s+substrates?\s+(?:of|for)\s+{_ACTOR_LIST}", re.I)),
    # "... is metabolized to its active metabolite in part by CYP2C19": the product of the
    # step may stand between the verb and the enzyme, and the enzyme is still the drug's
    ("metabolized_by", "substrate", re.compile(
        rf"{_SUBJ}\b(?:is|was|are|were)\s+{_ADV}"
        rf"(?:metabolized|metabolised|hydrolyzed|hydrolysed|glucuronidated)\s+{_ADV}"
        rf"(?:to\s+(?:its|the|an?)\s+(?:[a-z0-9‐-―\-]+\s+){{0,3}}(?:metabolite|moiety|form|derivative)s?\s+{_ADV})?"
        rf"(?:in\s+the\s+liver\s+)?by\s+{_ACTOR_LIST}", re.I)),
    ("transported_by", "substrate", re.compile(
        rf"{_SUBJ}\b(?:is|was|are|were)\s+{_ADV}(?:transported|effluxed)\s+by\s+{_ACTOR_LIST}", re.I)),
    # a prodrug's label states the substrate fact about the metabolite it forms, not about
    # itself: "The active metabolite is formed mostly by CYP2C19 with contribution from
    # several other CYP enzymes, including CYP1A2, CYP2B6 and CYP3A." The enzyme that forms a
    # metabolite of this drug acts on this drug, so the row belongs to the drug, and the
    # subject guard below marks it so the source can say whose step it is.
    ("formed_by", "substrate", re.compile(
        rf"{_SUBJ}\b(?:is|was|are|were)\s+{_ADV}(?:formed|generated|produced|bioactivated)"
        rf"\s+{_ADV}(?:in\s+part\s+)?by\s+{_ACTOR_LIST}", re.I)),
)
# the rest of an enumeration, after the pattern has already taken the first actor of the
# sentence: "formed mostly by CYP2C19 with contribution from several other CYP enzymes,
# including CYP1A2, CYP2B6 and CYP3A" states the same role for the genes after "including".
# Only the text after the matched actors is read, and only up to the next drug name.
_ALSO_TAIL = re.compile(rf"\b(?:including|such\s+as|namely|notably|i\.e\.|e\.g\.)[,:]?\s+{_ACTOR_LIST}", re.I)
# a negation anywhere between the subject and the role word kills the sentence
_NEGATION = re.compile(r"\b(?:not|no|neither|nor|without|unlikely|minimal|negligible)\b", re.I)
_IN_VITRO = re.compile(r"\bin\s?vitro\b", re.I)
# a metabolite of this drug, as the label names it: "the active metabolite", "the acyl-\u03b2-
# glucuronide metabolite", "its thiol metabolite", "the 2-oxo intermediate metabolite". A
# sentence about one of these is about a step this drug passes through, so its enzyme is an
# actor on this drug; "the active metabolite of clopidogrel" while reading another label is
# still refused, because the sentence names another KB drug.
_METABOLITE = (r"(?:the|its)\s+(?:[a-z0-9\u03b1-\u03c9\u2010-\u2015'\-]+\s+){0,3}"
               r"(?:metabolite|moiety|intermediate)")
# "it", "the drug", "<drug> tablets", "<drug> injection": the label talking about itself
_SELF_WORDS = re.compile(r"^(?:it|its|the\s+drug|the\s+active\s+\w+|this\s+\w+|"
                         r"the\s+(?:parent|unchanged)\s+(?:drug|compound))$", re.I)
# the same, as the opening words of a sentence ("It is extensively metabolized by CYP3A4.")
_SELF_START = re.compile(r"^(?:it|the\s+drug|this\s+(?:drug|product|medicine)|"
                         r"the\s+(?:parent|unchanged)\s+(?:drug|compound)|"
                         rf"{_METABOLITE})\b", re.I)
_METABOLITE_SUBJ = re.compile(rf"(?:^|\b(?:and|or|,)\s+){_METABOLITE}\s*$", re.I)
_DOSE_FORM = re.compile(r"\b(?:tablets?|capsules?|injections?|solutions?|suspensions?|"
                        r"oral|intravenous|extended[- ]release)\b", re.I)
# the salt, ester or hydrate a label puts after the name: 'clopidogrel bisulfate' is the
# clopidogrel label, and the ingredient the KB calls 'clopidogrel'
_SALT = re.compile(
    r"\s+(?:bi)?(?:hydrochloride|hydrobromide|hydroiodide|sulfate|sulphate|bisulfate|"
    r"phosphate|diphosphate|acetate|maleate|besylate|benzoate|tartrate|bitartrate|mesylate|"
    r"citrate|fumarate|hemifumarate|succinate|malate|lactate|gluconate|nitrate|bromide|"
    r"chloride|iodide|carbonate|bicarbonate|salicylate|stearate|palmitate|pamoate|tosylate|"
    r"napsylate|xinafoate|furoate|propionate|dipropionate|valerate|acetonide|pivalate|"
    r"sodium|potassium|calcium|magnesium|meglumine|tromethamine|trometamol|olamine|"
    r"di|mono|tri|hemi|sesqui)?(?:hydrate|anhydrous)?$", re.I)


def _base_name(ingredient: str) -> str:
    """'clopidogrel bisulfate' -> 'clopidogrel'. The salt is dropped once only, so a name
    whose own last word is a salt word is not eaten twice."""
    out = _SALT.sub("", _norm(ingredient)).strip()
    return out or _norm(ingredient)
# sentences are split on a full stop that is not inside a number or an abbreviation
_SENTENCE = re.compile(r"(?<=[.;])\s+(?=[A-Z0-9(])")


def _norm(s: str) -> str:
    return " ".join(str(s or "").replace(" ", " ").split())


def sentences(text: str) -> list[str]:
    """*text* as sentences, with the numbered section headings ('12.3 Pharmacokinetics')
    dropped from the front of each."""
    out = []
    for part in _SENTENCE.split(_norm(text)):
        part = re.sub(r"^\d+(?:\.\d+)*\s+(?:[A-Z][\w/-]*\s+){0,4}", "", part).strip()
        if part:
            out.append(part)
    return out


def ingredients(label: dict) -> list[str]:
    """The label's active ingredients, from openfda.generic_name (then substance_name)."""
    of = label.get("openfda") or {}
    names = of.get("generic_name") or of.get("substance_name") or []
    out: list[str] = []
    for n in names:
        for part in re.split(r"\s+and\s+|\s+with\s+|,|;|/", str(n), flags=re.I):
            part = _DOSE_FORM.sub(" ", part)
            part = _norm(part).strip(" .*").lower()
            if len(part) > 2 and part not in out:
                out.append(part)
    return out


# A drug name is read as a whole word. The KB's synonym list carries names as short as one
# letter ('d', 'f', 'm', 'ac', 'li', 'co'), and as a bare substring 'f' sits inside almost every
# sentence of a label, so the substring test this module used made "this sentence names another
# drug" true everywhere. That switched off the pronoun-subject lane (carries_subject could never
# stay true) and cut every enumeration tail at offset 0, which is why the clopidogrel sentence
# "The active metabolite is formed mostly by CYP2C19 ... including CYP1A2, CYP2B6 and CYP3A"
# produced nothing (2026-12-17). Names shorter than three characters are dropped outright; the
# rest must stand as whole words.
_MIN_NAME = 3
_WORDS = re.compile(r"[a-z0-9][a-z0-9'\u2019\-]*")


def names_in(text: str, other_names) -> set:
    """The names of *other_names* that *text* uses as a whole word, or as two whole words."""
    toks = _WORDS.findall(str(text).lower())
    hits = {t for t in toks if len(t) >= _MIN_NAME and t in other_names}
    hits.update(p for p in (f"{a} {b}" for a, b in zip(toks, toks[1:])) if p in other_names)
    return hits


def _subject_is_drug(subject: str, drug: str, other_names: set) -> bool:
    """True when the role phrase is about *drug* and not about another drug the sentence
    quotes. The subject is the text before the verb: it must end with the drug's own name (or
    a word for it), and must not name a different drug."""
    s = _norm(subject).strip(" ,;()")
    if not s:
        return False
    low = s.lower()
    if drug.lower() in low:
        tail = low[low.rfind(drug.lower()) + len(drug):]
        # "ketoconazole, a CYP3A4 inhibitor, and <drug>" is fine; "<drug> with ketoconazole" is not
        return not (names_in(tail, other_names) - {drug.lower()})
    if _SELF_WORDS.match(s) or _SELF_WORDS.match(_DOSE_FORM.sub("", low).strip()):
        return True
    return False


def extract(text: str, drug: str, *, other_names: set | None = None,
            section: str | None = None, counts: dict | None = None) -> list[dict]:
    """The role rows one label section states about *drug*. *other_names* are the names of
    other drugs (open_actors.kb_index()), used to drop a sentence about one of them."""
    from pharmacolib.open_actors import genes_of
    other = {n.lower() for n in (other_names or ())}
    counts = counts if counts is not None else {}
    rows: list[dict] = []
    # a sentence may say "It is metabolized by CYP3A4": the pronoun is this drug only when
    # the sentence before it named this drug and named no other drug (openFDA labels quote
    # other drugs constantly, and a pronoun that follows one of those is not about us)
    carries_subject = False
    for sentence in sentences(text):
        low = sentence.lower()
        names_here = names_in(sentence, other)
        mine = drug.lower() in low
        pronoun_ok = carries_subject and _SELF_START.match(sentence)
        carries_subject = mine and not names_here
        if not mine and not pronoun_ok:
            if _ACTORS.search(sentence) and _SELF_START.match(sentence):
                counts["pronoun_unresolved"] = counts.get("pronoun_unresolved", 0) + 1
            continue
        if not _ACTORS.search(sentence):
            continue
        for name, role, pat in PATTERNS:
            for m in pat.finditer(sentence):
                subject = m.group("subj")
                head = sentence[:m.start("actors")]
                if _NEGATION.search(head[max(0, m.start("subj")):]):
                    counts["negated"] = counts.get("negated", 0) + 1
                    continue
                subj_norm = _norm(subject).strip(" ,;()")
                via_metabolite = bool(_METABOLITE_SUBJ.search(subj_norm)) and not (
                    names_in(subj_norm, other) - {drug.lower()})
                if not (_subject_is_drug(subject, drug, other) or via_metabolite
                        or (pronoun_ok and _SELF_START.match(subj_norm))):
                    counts["other_subject"] = counts.get("other_subject", 0) + 1
                    continue
                if via_metabolite:
                    counts["via_metabolite"] = counts.get("via_metabolite", 0) + 1
                actor_text = m.group("actors")
                tail = sentence[m.end("actors"):]
                # the tail stops at the first other drug it names: what follows that name is
                # said of that drug, not of this one
                tail_low = tail.lower()
                cut = min([len(tail)] + [m2.start() for m2 in
                                         (re.search(rf"\b{re.escape(n)}\b", tail_low)
                                          for n in names_in(tail, other) - {drug.lower()})
                                         if m2])
                also = _ALSO_TAIL.search(tail[:cut])
                if also and not _NEGATION.search(tail[:also.start()]):
                    actor_text += ", " + also.group("actors")
                for actor in _ACTORS.findall(actor_text):
                    genes = genes_of(_norm(actor).replace(" ", ""))
                    if not genes or any(g.upper() in {"P450", "CYTOCHROME P450S"} for g in genes):
                        counts["vague_actor"] = counts.get("vague_actor", 0) + 1
                        continue
                    kind = "enzyme" if re.match(r"(CYP|UGT|SULT|NAT|TPMT|DPYD|ALDH|ADH|CES)", genes[0], re.I) \
                        else "transporter"
                    for gene in genes:
                        rows.append({"drug": drug, "actor": _norm(actor), "gene": gene,
                                     "kind": kind, "role": role,
                                     "setting": "in vitro" if _IN_VITRO.search(sentence) else "clinical",
                                     "strength": (m.groupdict().get("strength") or "").lower() or None,
                                     "pattern": name, "section": section,
                                     "subject": "metabolite" if via_metabolite else "drug",
                                     "quote": sentence[:400]})
    return rows


# ── the model's second pass ────────────────────────────────────────────────────────────────
# Bump on every prompt change: a cached answer written by an older prompt is read again by the
# next run (and used until then).
PROMPT_VERSION = 3
# the lane this pass runs on: e-INFRA CZ, the project's default deployment (llm_defaults).
# It ran on Ollama's public cloud with glm-5.3-flash before 2026-12-17.
LLM_BACKEND = "einfracz"
LLM_MODEL = "qwen4.0-35b"
LLM_URL = ""

SYSTEM = """You read sentences from the FDA product label of {drug} and report what each one
says about which enzymes or transporters handle {drug}.

Report a row ONLY for {drug} itself, never for another drug the sentence names.
A row is (sentence, gene, role) where role is one of: substrate, inhibitor, inducer.

Use these readings:
* "{drug} is metabolized by GENE", "{drug} is a substrate of GENE" -> substrate, basis stated.
* "{drug} inhibits GENE", "{drug} is an inducer of GENE" -> inhibitor / inducer, basis stated.
* Another drug called an INHIBITOR of GENE raises {drug} exposure (AUC or Cmax up), or an
  INDUCER of GENE lowers it -> {drug} is a SUBSTRATE of GENE, basis inferred.
* {drug} raises the exposure of another drug called a SUBSTRATE of GENE -> {drug} is an
  INHIBITOR of GENE; {drug} lowers it -> {drug} is an INDUCER of GENE, basis inferred.
* A heading like "Effect of {drug} on GENE Substrates" followed by a rise in the other drug's
  exposure -> {drug} is an INHIBITOR of GENE, basis inferred.

Report NOTHING for a sentence that:
* denies the effect ("does not inhibit", "is not a substrate", "no clinically meaningful
  effect", "not expected to", "did not change"), including the denied part of a mixed
  sentence. A sentence that denies some genes and affirms others gives rows for the affirmed
  genes ONLY.
* only predicts or recommends something, with no measured or stated handling of {drug}.
* describes a different drug, or a metabolite of a different drug.

One more reading, because a prodrug's label states the fact about what it forms: an enzyme
that FORMS or further handles a metabolite of {drug} acts on {drug}, so
"the active metabolite is formed by GENE" -> {drug} is a SUBSTRATE of GENE, basis stated.

For each sentence you may use ONLY the genes listed with it. Use the gene exactly as listed.

Answer with one row per line and NOTHING else, in this exact form:

    <sentence number> | <gene> | <role> | <stated or inferred> | <strong, moderate, weak or ->

For example:

    3 | CYP3A4 | substrate | inferred | strong
    7 | ABCB1 | inhibitor | stated | -

Write no heading, no explanation and no empty rows. Write NONE on its own line if no sentence
supports a row."""

# glm-5.3-flash on Ollama's public cloud ignores format=<JSON Schema>: it answers in prose
# whatever the schema says, so this pass asks for lines and parses lines. A JSON object is
# accepted too, for a backend whose grammar-constrained decoding does work.
# "3 | CYP3A4 | substrate | inferred | strong", and the same with the sentence echoed back:
# "[0] Taletrectinib C max decreased ... | CYP3A5 | substrate". A line without a pipe is prose.
_ROW_LINE = re.compile(r"^\s*\[?(?P<i>\d+)\]?\s*[|:]?\s*(?P<rest>.*\|.+)$")
_cache_lock = threading.Lock()


def parse_reply(raw: str) -> list[dict]:
    """The model's answer as [{sentence, gene, role, basis, strength}], from either the line
    form or a JSON object. Anything else in the text is ignored."""
    text = str(raw or "")
    start, end = text.find("{"), text.rfind("}")
    if 0 <= start < end:
        try:
            d = json.loads(text[start:end + 1])
            if isinstance(d.get("rows"), list):
                return [x for x in d["rows"] if isinstance(x, dict)]
        except ValueError:
            pass
    out = []
    for line in text.splitlines():
        m = _ROW_LINE.match(line)
        if not m:
            continue
        parts = [p.strip() for p in m.group("rest").split("|")]
        if len(parts) < 2:
            continue
        # a model that echoes the sentence first puts the gene after it: take the last fields
        gene, role = parts[-2], parts[-1]
        basis, strength = "", ""
        if len(parts) >= 3 and parts[-1].lower() in {"stated", "inferred"}:
            gene, role, basis = parts[-3], parts[-2], parts[-1]
        elif len(parts) >= 4:
            gene, role, basis, strength = parts[-4], parts[-3], parts[-2], parts[-1]
        out.append({"sentence": int(m.group("i")), "gene": gene, "role": role,
                    "basis": basis, "strength": strength})
    return out


def candidates(label: dict, drug: str, rows: list[dict]) -> list[tuple[str, list[str], str]]:
    """[(sentence, the genes it names, section)] for the sentences that name *drug* and an
    actor and that the patterns did NOT convert. These, and only these, go to the model."""
    from pharmacolib.open_actors import genes_of
    done = {r["quote"] for r in rows}
    out = []
    for section in SECTIONS:
        for text in label.get(section) or ():
            for sentence in sentences(text):
                if drug.lower() not in sentence.lower() or sentence[:400] in done:
                    continue
                genes: list[str] = []
                for actor in _ACTORS.findall(sentence):
                    for g in genes_of(_norm(actor).replace(" ", "")):
                        if g.upper() not in {"P450", "CYTOCHROME P450S"} and g not in genes:
                            genes.append(g)
                if genes:
                    out.append((sentence, genes, section))
    return out


def _kind_of(gene: str) -> str:
    return "enzyme" if re.match(r"(CYP|UGT|SULT|NAT|TPMT|DPYD|ALDH|ADH|CES)", gene, re.I)         else "transporter"


def llm_rows(drug: str, cands: list[tuple[str, list[str], str]], *, make_backend_fn,
             counts: dict | None = None) -> list[dict]:
    """One call over a label's leftover sentences -> rows. A gene the sentence does not name
    is dropped (so is a sentence index the model invents): the model chooses among the genes
    the sentence states, it does not supply them."""
    counts = counts if counts is not None else {}
    if not cands:
        return []
    listing = "\n\n".join(
        f"[{i}] genes: {', '.join(g)}\n{s[:600]}" for i, (s, g, _) in enumerate(cands))
    try:
        raw = make_backend_fn().complete(SYSTEM.format(drug=drug),
                                         f"SENTENCES:\n{listing[:24000]}")
    except Exception as e:
        counts["llm_failed"] = counts.get("llm_failed", 0) + 1
        print(f"[openfda]   {drug}: LLM call failed ({type(e).__name__})", flush=True)
        return []
    out: list[dict] = []
    seen: set[tuple] = set()
    for x in parse_reply(raw):
        x = x or {}
        try:
            i = int(x.get("sentence"))
        except (TypeError, ValueError):
            counts["llm_bad_sentence"] = counts.get("llm_bad_sentence", 0) + 1
            continue
        if not 0 <= i < len(cands):
            counts["llm_bad_sentence"] = counts.get("llm_bad_sentence", 0) + 1
            continue
        sentence, genes, section = cands[i]
        gene = _norm(x.get("gene")).upper()
        role = _norm(x.get("role")).lower()
        if gene not in genes:
            counts["llm_gene_not_in_sentence"] = counts.get("llm_gene_not_in_sentence", 0) + 1
            continue
        if role not in ROLES:
            counts["llm_bad_role"] = counts.get("llm_bad_role", 0) + 1
            continue
        key = (gene, role, i)
        if key in seen:
            continue
        seen.add(key)
        strength = _norm(x.get("strength")).lower()
        out.append({"drug": drug, "actor": gene, "gene": gene, "kind": _kind_of(gene),
                    "role": role, "setting": "in vitro" if _IN_VITRO.search(sentence) else "clinical",
                    "strength": strength if strength in {"strong", "moderate", "weak"} else None,
                    "pattern": "llm",
                    "basis": "inferred" if _norm(x.get("basis")).lower() == "inferred" else "stated",
                    "section": section, "quote": sentence[:400]})
    counts["llm_rows"] = counts.get("llm_rows", 0) + len(out)
    if not out:
        # the labels the model answered nothing for. A run where this is a large share of the
        # labels read has a model that is refusing, not a corpus that says nothing: qwen4.0-35b
        # served with reasoning off answered NONE for 316 of 646 labels (2026-12-17), which the
        # other counters could not show, because a refusal breaks none of their rules.
        counts["llm_no_rows"] = counts.get("llm_no_rows", 0) + 1
    return out


def _cache_file(out_dir: Path) -> Path:
    return Path(out_dir) / "llm-cache.json"


def load_cache(out_dir: Path) -> dict:
    try:
        return json.loads(_cache_file(out_dir).read_text(encoding="utf-8"))
    except (OSError, ValueError):
        return {}


def cache_key(label: dict, drug: str, model: str) -> str:
    """A label version, the prompt and the model: the same three give the same rows, so a
    rebuild asks nothing and the snapshot is reproducible."""
    setid = (label.get("set_id") or label.get("id") or
             (label.get("openfda") or {}).get("spl_set_id") or [""])
    setid = setid[0] if isinstance(setid, list) else setid
    return f"{setid or drug}|{label.get('version') or ''}|v{PROMPT_VERSION}|{model}"


# ── fetching ───────────────────────────────────────────────────────────────────────────────

def api_key() -> str:
    """OPENFDA_API_KEY, else the private key file. Never logged, never written to a snapshot."""
    k = os.environ.get("OPENFDA_API_KEY", "").strip()
    if k:
        return k
    f = Path(os.environ.get("OPENFDA_API_KEY_FILE") or
             Path.home() / ".config" / "pharmacolibrary" / "openfda_api_key")
    try:
        return f.read_text(encoding="utf-8").strip()
    except OSError:
        return ""


# how many times one request is tried before the name is given up on
_RETRIES = 3


class _BadQuery(Exception):
    """openFDA refused the query built from a drug's name: that name has no label to read."""


class _Transient(Exception):
    """openFDA failed on its own side. The name may well have a label; this run will not see
    it. One name is skipped, and the pass is marked incomplete so its snapshot cannot replace
    a complete one."""


def _hide_key(text: str, key: str) -> str:
    """*text* with the API key taken out. The key belongs in the request and nowhere else."""
    out = str(text)
    if key:
        out = out.replace(key, "***").replace(urllib.parse.quote(key), "***")
    return re.sub(r"(api_key=)[^&\s]+", r"\1***", out)


def _get(session, params: dict, *, timeout: float, delay: float) -> dict:
    time.sleep(delay)
    key = api_key()
    if key:
        params = {**params, "api_key": key}
    for attempt in range(_RETRIES):
        r = session.get(API, params=params, timeout=timeout, verify=tls.verify())
        if r.status_code < 500:
            break
        # openFDA answers 500 for the odd name ("Mycobacterium vaccae") and under load. It is
        # the server's moment, not the name's end, so wait and ask again.
        if attempt < _RETRIES - 1:
            time.sleep(2.0 * (attempt + 1))
    if r.status_code >= 500:
        raise _Transient(_hide_key(f"openFDA answered {r.status_code} for "
                                   f"{params.get('search', '')[:120]}", key))
    if r.status_code == 404:                       # openFDA says 'no matches' with a 404
        return {}
    if r.status_code == 429:
        raise RuntimeError(
            "openFDA rate limit reached (%s); try again later"
            % ("120,000 requests a day with a key" if key else
               "1,000 requests a day without a key: put one in "
               "~/.config/pharmacolibrary/openfda_api_key"))
    if r.status_code == 400:
        # a name openFDA will not parse as a query (an IUPAC name carrying ~ and quotes, say).
        # There is no label behind such a name, so it is this name's end, not the run's.
        raise _BadQuery(f"openFDA rejected the query for {params.get('search', '')[:120]}")
    try:
        r.raise_for_status()
    except Exception as e:
        # requests puts the whole request URL in the message, and the key rides in the query
        # string, so an unhandled error would print the key into a log. Never let it through.
        raise RuntimeError(_hide_key(str(e), key)) from None
    return r.json()


# What breaks an openFDA phrase: the quote that delimits it, and a backslash. Everything else
# in a drug's name, spaces included, goes in as it reads, because requests percent-encodes the
# query string itself. Quoting the name here as well encoded the space twice ("%2520"), so
# openfda.generic_name never matched any multi-word name: 1,726 of the ADME database's 6,790
# names, a quarter of them, silently returned nothing (2026-12-17).
_QUERY_BREAK = re.compile(r'["\\]')


def _phrase(name: str) -> str:
    """*name* as a phrase openFDA will parse."""
    return '"%s"' % _QUERY_BREAK.sub(" ", str(name)).strip()


def prose_length(label: dict) -> int:
    """How much interaction prose a label carries. Among the labels of one ingredient the
    fullest is the one to read: a repackager's OTC Drug Facts sheet names the ingredient and
    states nothing about its enzymes, while the prescribing information has section 12.3."""
    return sum(len(t) for section in SECTIONS for t in (label.get(section) or ()))


def label_for(session, name: str, *, timeout: float = 30, delay: float = 0.3,
              counts: dict | None = None) -> dict | None:
    """The single-ingredient label of *name* that carries the most interaction prose, or None.
    The ingredient may be written as a salt of the name ('clopidogrel bisulfate'). A label
    naming more than one active ingredient is refused and counted as 'combination': nothing in
    its prose says which ingredient a sentence is about."""
    q = f"openfda.generic_name:{_phrase(name)}"
    try:
        d = _get(session, {"search": q, "limit": 25, "sort": "effective_time:desc"},
                 timeout=timeout, delay=delay)
    except _BadQuery:
        # the KB holds a few systematic chemical names ("N~3~-cyclopropyl-N~4~'-..."); openFDA
        # cannot parse one as a query and nothing is registered under it anyway
        if counts is not None:
            counts["bad_query"] = counts.get("bad_query", 0) + 1
        return None
    except _Transient as e:
        if counts is not None:
            counts["server_error"] = counts.get("server_error", 0) + 1
            counts["incomplete"] = True
        print(f"[openfda] {name}: {e}", flush=True)
        return None
    want = name.lower()
    best = None
    combination = False
    for label in d.get("results") or ():
        ing = ingredients(label)
        if len(ing) == 1 and (ing[0] == want or _base_name(ing[0]).lower() == want):
            if best is None or prose_length(label) > prose_length(best):
                best = label
            continue
        combination = combination or (len(ing) > 1 and
                                      any(_base_name(x).lower() == want for x in ing))
    if best is not None:
        return best
    if combination and counts is not None:
        counts["combination"] = counts.get("combination", 0) + 1
    return None


def rows_of_label(label: dict, drug: str, other_names: set, counts: dict) -> list[dict]:
    out: list[dict] = []
    for section in SECTIONS:
        for text in label.get(section) or ():
            out += extract(text, drug, other_names=other_names, section=section, counts=counts)
    return out


def download(names: list[str], out_dir: Path | None = None, *, timeout: float = 30,
             delay: float | None = None, write: bool = True, make_backend_fn=None,
             model: str = LLM_MODEL, workers: int = 4, force: bool = False) -> dict:
    """Fetch a label per name and extract its rows. With *make_backend_fn* the sentences the
    patterns refused go to the model in a second pass, one call per label, cached on disk.
    Returns the payload."""
    if delay is None:
        delay = DELAY_WITH_KEY if api_key() else DELAY_NO_KEY
    from pharmacolib.open_actors import kb_index
    out_dir = Path(out_dir) if out_dir else paths.raw_inputs_root() / "openfda_labels"
    kb_names, _ = kb_index()
    other = set(kb_names)
    session = requests.Session()
    counts = {"labels": 0, "combination": 0, "no_label": 0}
    rows: list[dict] = []
    pending: list[tuple[str, str, list]] = []          # the model's work, after the fetching
    for i, name in enumerate(names, 1):
        try:
            label = label_for(session, name, timeout=timeout, delay=delay, counts=counts)
        except RuntimeError as e:
            # the rate limit, or anything else that makes the rest of the names pointless
            print(f"[openfda] stopped at {i}/{len(names)}: {e}")
            counts["incomplete"] = True
            counts["stopped_at"] = i
            break
        if not label:
            counts["no_label"] += 1
            continue
        counts["labels"] += 1
        mine = rows_of_label(label, name, other - {name}, counts)
        rows += mine
        if make_backend_fn is not None:
            cands = candidates(label, name, mine)
            counts["llm_sentences"] = counts.get("llm_sentences", 0) + len(cands)
            if cands:
                pending.append((name, cache_key(label, name, model), cands))
        if i % 100 == 0:
            print(f"[openfda] {i}/{len(names)} names, {counts['labels']} labels, "
                  f"{len(rows)} rows", flush=True)
    if pending:
        rows += llm_pass(pending, out_dir, make_backend_fn=make_backend_fn, workers=workers,
                         force=force, counts=counts)
    payload = {"source": SOURCE, "url": API, "licence": LICENCE,
               "retrieved": datetime.now(timezone.utc).isoformat(timespec="seconds"),
               "names_tried": len(names), "counts": counts, "rows": rows}
    if make_backend_fn is not None:
        payload["llm"] = {"model": model, "prompt_version": PROMPT_VERSION}
    if write:
        out_dir.mkdir(parents=True, exist_ok=True)
        out = out_dir / f"openfda-labels-{date.today().isoformat()}.json"
        # A pass that did not read every name must not replace a snapshot that did. A 500 from
        # openFDA on one name once ended a whole pass at 1,510 of 6,790 names, and the 228 rows
        # it had by then were written over a complete 10,287-row snapshot of the same date
        # (2026-12-17). An incomplete pass is kept beside it instead, for whoever wants to look.
        if counts.get("incomplete"):
            out = out_dir / f"openfda-labels-{date.today().isoformat()}.partial.json"
            print(f"[openfda] the pass did not finish: writing {out.name}, "
                  f"leaving any complete snapshot of today in place", flush=True)
        out.write_text(json.dumps(payload, indent=1, ensure_ascii=False) + "\n", encoding="utf-8")
        print(f"[openfda] {len(rows)} rows over {len({r['drug'] for r in rows})} drugs "
              f"({counts}) -> {out}")
    return payload


def adme_names(adme_sqlite: Path, *, min_rows: int = 0) -> list[str]:
    """The generic names of the drugs an ADME sites database covers, so the reader asks the
    labels about exactly the drugs the site can show. *min_rows* keeps only drugs that already
    carry at least that many actor rows."""
    import sqlite3
    db = Path(adme_sqlite)
    if db.is_dir():
        db = sorted(db.glob("adme-*.sqlite"))[-1]
    c = sqlite3.connect(f"file:{db}?mode=ro", uri=True)
    if min_rows:
        sql = ("SELECT d.generic_name FROM adme_drug d JOIN adme_actor a ON a.drug_slug = d.slug"
               " GROUP BY d.slug HAVING COUNT(*) >= ?")
        rows = c.execute(sql, (min_rows,)).fetchall()
    else:
        rows = c.execute("SELECT generic_name FROM adme_drug").fetchall()
    out, seen = [], set()
    for (name,) in rows:
        name = _norm(name)
        if name and name.lower() not in seen:
            seen.add(name.lower())
            out.append(name)
    return sorted(out)


def llm_pass(pending: list[tuple[str, str, list]], out_dir: Path, *, make_backend_fn,
             workers: int = 4, force: bool = False, counts: dict | None = None) -> list[dict]:
    """The model's rows for every label with leftover sentences, cached by (label version,
    prompt, model). The cache is written as the answers arrive, so a run that stops keeps what
    it has read and the next one asks only for the rest."""
    counts = counts if counts is not None else {}
    out_dir = Path(out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    cache = load_cache(out_dir)
    todo = [(d, k, c) for d, k, c in pending if force or k not in cache]
    counts["llm_cached"] = len(pending) - len(todo)
    print(f"[openfda] model pass: {len(todo)} labels to read, "
          f"{counts['llm_cached']} already cached", flush=True)
    done = [0]

    def one(job):
        drug, key, cands = job
        got = llm_rows(drug, cands, make_backend_fn=make_backend_fn, counts=counts)
        with _cache_lock:
            cache[key] = got
            done[0] += 1
            if done[0] % 20 == 0:
                _cache_file(out_dir).write_text(json.dumps(cache, indent=1, ensure_ascii=False)
                                                + "\n", encoding="utf-8")
                print(f"[openfda] model pass {done[0]}/{len(todo)}", flush=True)

    if todo:
        with ThreadPoolExecutor(max_workers=max(1, workers)) as pool:
            list(pool.map(one, todo))
        with _cache_lock:
            _cache_file(out_dir).write_text(json.dumps(cache, indent=1, ensure_ascii=False)
                                            + "\n", encoding="utf-8")
    out: list[dict] = []
    for _, key, _ in pending:
        out += cache.get(key) or []
    return out


def latest(out_dir: Path | None = None) -> dict:
    out_dir = Path(out_dir) if out_dir else paths.raw_inputs_root() / "openfda_labels"
    # ".partial.json" is the snapshot of a pass that did not read every name, and it sorts
    # after the complete one of the same date: never read it as the newest.
    files = sorted(f for f in out_dir.glob("openfda-labels-*.json")
                   if ".partial." not in f.name) if out_dir.is_dir() else []
    if not files:
        return {}
    try:
        return json.loads(files[-1].read_text(encoding="utf-8"))
    except (OSError, ValueError):
        return {}


# ── evaluation ─────────────────────────────────────────────────────────────────────────────

def evaluate(payload: dict, adme_sqlite: Path) -> dict:
    """Score the rows against DrugBank's own lists in a LOCAL ADME database: how many
    (drug, gene, role) triples DrugBank also states (agree), how many it contradicts in role
    (role_differs), and how many are new (not_in_drugbank). DrugBank is a silver standard, not
    a truth: a row it lacks may still be right."""
    import sqlite3
    c = sqlite3.connect(f"file:{adme_sqlite}?mode=ro", uri=True)
    db: dict = {}
    for slug, gene, role in c.execute(
            "SELECT drug_slug, gene, role FROM adme_actor WHERE evidence = 'drugbank_actor'"):
        db.setdefault((slug, gene), set()).add(role)
    out = {"rows": 0, "agree": 0, "role_differs": 0, "not_in_drugbank": 0, "drug_absent": 0}
    drugs_with_db = {k[0] for k in db}
    seen = set()
    for r in payload.get("rows") or ():
        key = (r["drug"], r["gene"], r["role"])
        if key in seen:
            continue
        seen.add(key)
        out["rows"] += 1
        roles = db.get((r["drug"], r["gene"]))
        if roles is None:
            out["drug_absent" if r["drug"] not in drugs_with_db else "not_in_drugbank"] += 1
        elif r["role"] in roles:
            out["agree"] += 1
        else:
            out["role_differs"] += 1
    judged = out["agree"] + out["role_differs"] + out["not_in_drugbank"]
    out["precision_vs_drugbank"] = round(out["agree"] / judged, 3) if judged else None
    return out


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--names", help="comma-separated generic names (default: a KB sample)")
    ap.add_argument("--sample", type=int, default=50, help="how many KB drugs to try")
    ap.add_argument("--seed", type=int, default=7)
    ap.add_argument("--out", type=Path, default=None)
    ap.add_argument("--delay", type=float, default=None,
                    help="seconds between requests (default: %.2f with a key, %.1f without)"
                         % (DELAY_WITH_KEY, DELAY_NO_KEY))
    ap.add_argument("--adme", type=Path, nargs="?", metavar="ADME_SQLITE",
                    const=Path("../pharmacolibrary-docs/data"),
                    help="take the names from an ADME sites database (a folder takes its newest)")
    ap.add_argument("--min-rows", type=int, default=0,
                    help="with --adme, only drugs that already carry this many actor rows")
    ap.add_argument("--limit", type=int, default=0, help="stop after this many names")
    ap.add_argument("--llm", action="store_true",
                    help="read the sentences the patterns refuse with a model as well")
    ap.add_argument("--backend", default=LLM_BACKEND)
    ap.add_argument("--model", default=LLM_MODEL)
    ap.add_argument("--ollama-url", default=LLM_URL)
    ap.add_argument("--workers", type=int, default=4, help="parallel model calls")
    ap.add_argument("--force", action="store_true", help="re-read labels the cache already holds")
    ap.add_argument("--evaluate", type=Path, metavar="ADME_SQLITE", nargs="?", const=Path(
        "../pharmacolibrary-docs-local/data"), help="score the newest snapshot against DrugBank")
    a = ap.parse_args(argv)
    if a.evaluate is not None:
        p = Path(a.evaluate)
        if p.is_dir():
            p = sorted(p.glob("adme-*.sqlite"))[-1]
        payload = latest(a.out)
        if not payload:
            print("[openfda] no snapshot to evaluate")
            return 1
        print(f"[openfda] {payload['counts']}")
        print(f"[openfda] evaluate against {p}: {evaluate(payload, p)}")
        return 0
    if a.names:
        names = [n.strip() for n in a.names.split(",") if n.strip()]
    elif a.adme:
        names = adme_names(a.adme, min_rows=a.min_rows)
        print(f"[openfda] {len(names)} drug names from {a.adme}")
    else:
        import random
        from pharmacolib.open_actors import kb_index
        kb, _ = kb_index()
        random.seed(a.seed)
        names = sorted(random.sample(sorted(kb), min(a.sample, len(kb))))
    if a.limit:
        names = names[:a.limit]
    make_backend_fn = None
    if a.llm:
        from pharmacolib.pk.agent import make_backend
        make_backend_fn = lambda: make_backend(a.backend, a.model, a.ollama_url)   # noqa: E731
        print(f"[openfda] model pass on {a.backend}/{a.model} ({a.ollama_url})")
    download(names, a.out, delay=a.delay, make_backend_fn=make_backend_fn, model=a.model,
             workers=a.workers, force=a.force)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
