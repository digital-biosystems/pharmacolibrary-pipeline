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
    python -m pharmacolib.inputs.openfda_labels --evaluate       # score it against DrugBank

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
import time
import urllib.parse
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
    ("metabolized_by", "substrate", re.compile(
        rf"{_SUBJ}\b(?:is|was|are|were)\s+{_ADV}"
        rf"(?:metabolized|metabolised|hydrolyzed|hydrolysed|glucuronidated)\s+(?:in\s+the\s+liver\s+)?by\s+{_ACTOR_LIST}", re.I)),
    ("transported_by", "substrate", re.compile(
        rf"{_SUBJ}\b(?:is|was|are|were)\s+{_ADV}(?:transported|effluxed)\s+by\s+{_ACTOR_LIST}", re.I)),
)
# a negation anywhere between the subject and the role word kills the sentence
_NEGATION = re.compile(r"\b(?:not|no|neither|nor|without|unlikely|minimal|negligible)\b", re.I)
_IN_VITRO = re.compile(r"\bin\s?vitro\b", re.I)
# "it", "the drug", "<drug> tablets", "<drug> injection": the label talking about itself
_SELF_WORDS = re.compile(r"^(?:it|its|the\s+drug|the\s+active\s+\w+|this\s+\w+|"
                         r"the\s+(?:parent|unchanged)\s+(?:drug|compound))$", re.I)
# the same, as the opening words of a sentence ("It is extensively metabolized by CYP3A4.")
_SELF_START = re.compile(r"^(?:it|the\s+drug|this\s+(?:drug|product|medicine)|"
                         r"the\s+(?:parent|unchanged)\s+(?:drug|compound))\b", re.I)
_DOSE_FORM = re.compile(r"\b(?:tablets?|capsules?|injections?|solutions?|suspensions?|"
                        r"oral|intravenous|extended[- ]release|hydrochloride|sulfate|sodium|"
                        r"maleate|besylate|tartrate|mesylate|citrate|fumarate|succinate)\b", re.I)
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
        return not any(n in tail for n in other_names if n != drug.lower())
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
        names_here = {n for n in other if n in low}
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
                if not (_subject_is_drug(subject, drug, other)
                        or (pronoun_ok and _SELF_START.match(_norm(subject)))):
                    counts["other_subject"] = counts.get("other_subject", 0) + 1
                    continue
                for actor in _ACTORS.findall(m.group("actors")):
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
                                     "quote": sentence[:400]})
    return rows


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


def _get(session, params: dict, *, timeout: float, delay: float) -> dict:
    time.sleep(delay)
    key = api_key()
    if key:
        params = {**params, "api_key": key}
    r = session.get(API, params=params, timeout=timeout, verify=tls.verify())
    if r.status_code == 404:                       # openFDA says 'no matches' with a 404
        return {}
    if r.status_code == 429:
        raise RuntimeError(
            "openFDA rate limit reached (%s); try again later"
            % ("120,000 requests a day with a key" if key else
               "1,000 requests a day without a key: put one in "
               "~/.config/pharmacolibrary/openfda_api_key"))
    r.raise_for_status()
    return r.json()


def label_for(session, name: str, *, timeout: float = 30, delay: float = 0.3,
              counts: dict | None = None) -> dict | None:
    """The newest single-ingredient label whose generic name is *name*, or None. A label that
    names more than one active ingredient is refused and counted as 'combination': nothing in
    its prose says which ingredient a sentence is about."""
    q = f'openfda.generic_name:"{urllib.parse.quote(name)}"'
    d = _get(session, {"search": q, "limit": 10, "sort": "effective_time:desc"},
             timeout=timeout, delay=delay)
    combination = False
    for label in d.get("results") or ():
        ing = ingredients(label)
        if ing == [name.lower()]:
            return label
        combination = combination or (name.lower() in ing and len(ing) > 1)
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
             delay: float | None = None, write: bool = True) -> dict:
    """Fetch a label per name and extract its rows. Returns the payload."""
    if delay is None:
        delay = DELAY_WITH_KEY if api_key() else DELAY_NO_KEY
    from pharmacolib.open_actors import kb_index
    out_dir = Path(out_dir) if out_dir else paths.raw_inputs_root() / "openfda_labels"
    kb_names, _ = kb_index()
    other = set(kb_names)
    session = requests.Session()
    counts = {"labels": 0, "combination": 0, "no_label": 0}
    rows: list[dict] = []
    for i, name in enumerate(names, 1):
        try:
            label = label_for(session, name, timeout=timeout, delay=delay, counts=counts)
        except RuntimeError as e:
            print(f"[openfda] stopped at {i}/{len(names)}: {e}")
            break
        if not label:
            counts["no_label"] += 1
            continue
        counts["labels"] += 1
        rows += rows_of_label(label, name, other - {name}, counts)
        if i % 100 == 0:
            print(f"[openfda] {i}/{len(names)} names, {counts['labels']} labels, "
                  f"{len(rows)} rows", flush=True)
    payload = {"source": SOURCE, "url": API, "licence": LICENCE,
               "retrieved": datetime.now(timezone.utc).isoformat(timespec="seconds"),
               "names_tried": len(names), "counts": counts, "rows": rows}
    if write:
        out_dir.mkdir(parents=True, exist_ok=True)
        out = out_dir / f"openfda-labels-{date.today().isoformat()}.json"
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


def latest(out_dir: Path | None = None) -> dict:
    out_dir = Path(out_dir) if out_dir else paths.raw_inputs_root() / "openfda_labels"
    files = sorted(out_dir.glob("openfda-labels-*.json")) if out_dir.is_dir() else []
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
    download(names, a.out, delay=a.delay)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
