"""drug_about.py — a short, LLM-written summary of each drug, in its own words.

The docs site and the Modelica models carried DrugBank's description and indication text
verbatim, unattributed. DrugBank's text is under DrugBank's licence, which does not allow
redistribution: only the local build quotes it, with attribution (id, link, licence — the Query
chat's passages do), and a page's About and a model's Documentation are better as a summary
grounded in open, structured facts. This module writes
at most five plain sentences (about 110 words) per drug that answer four questions:

  A  what the drug is (its class) and for what disease / indication it is (or was) used;
  C  how it is given: the usual route, the other routes and what each is for, and whether it
     is absorbed by mouth;
  D  whether blood levels are measured to choose the dose (only when the TDM list or Wikipedia
     says so — about_facts.py, tdm_list.py);
  B  if it is no longer used, why it was withdrawn; if it is used, where and how widely.

GROUNDING. The LLM writes from structured facts only, so its text is not a paraphrase of
anyone's prose:
  * Wikidata (CC0): label, short description, 'medical condition treated' (P2175), 'subject
    has role' (P2868), 'instance of' / 'subclass of' (P31/P279), 'significant event' (P793),
    'legal status (medicine)' (P3493) — matched by DrugBank ID (P715), else by ATC code (P267);
    cached per drug in sources/wikidata.yaml;
  * the WHO ATC classification: the drug's codes and the names of their levels;
  * EMA's medicines list (structured fields only): how many single-substance EU products are
    authorised / withdrawn / refused, and their MeSH therapeutic areas;
  * DrugBank's status GROUPS (approved / withdrawn / investigational / vet_approved) — a
    category, not text;
  * DrugBank's routes and dosage forms (structured product fields), a flag for poor or good
    oral absorption, the TDM list's entry for the drug, and the English Wikipedia lead
    (CC BY-SA 4.0, fetched through the Wikidata item, cached in sources/wikipedia.yaml) —
    about_facts.sheet. The lead is used for its facts, never its wording.
A drug with a Wikidata item is summarised from it and cites it (a link); a drug without one is
written from the model's general knowledge and flagged UNVERIFIED.

CHECKS (deterministic, after the call): no digits (counts and dates are what a model invents);
the stated status must not contradict DrugBank's groups or Wikidata's withdrawal event (else
the status sentence is dropped); no run of 8 words shared with the drug's DrugBank text or the
Wikipedia lead (else the sentence is dropped) — so their prose cannot leak back in, even by
accident; a route named in the "how it is given" sentence must be one of the drug's routes (or
the lead's); a monitoring sentence needs a monitoring fact; an absorption claim needs an
absorption fact.

Cached per drug in sources/about_llm.yaml (facts hash + prompt version + model), so the docs
build and the Modelica export stay offline and deterministic. Labelled wherever shown:
'written by {model} from Wikidata …, not checked by a person'.

    python -m pharmacolib.drug_about --fetch --source all
    python -m pharmacolib.drug_about --write --source all --model glm-5.3-flash \\
        --ollama-url https://ollama.com --workers 4        # scripts/runs/drug-about-cloud.sh
    python -m pharmacolib.drug_about --apply-models --source all   # Modelica docs
    python -m pharmacolib.drug_about --show --drug phenacetin
"""
from __future__ import annotations

from pharmacolib.llm_defaults import DEFAULT_BACKEND
import argparse
import csv
import hashlib
import json
import re
import threading
import time
from datetime import datetime, timezone
from pathlib import Path

import yaml

from pharmacolib import paths

WIKIDATA_FILE = "wikidata.yaml"
ABOUT_FILE = "about_llm.yaml"
PROMPT_VERSION = 2          # 2: how it is given, blood-level monitoring, Wikipedia lead (2026-11-17)
SPARQL = "https://query.wikidata.org/sparql"
UA = "pharmacolibrary-pipeline/1.0 (https://github.com/creative-connections/pharmacolibrary)"
ATC_CSV = paths.who_atc_csv() or paths.REPO_ROOT / "data" / "inputs" / "atc_codes" / "output" / "WHO ATC-DDD.csv"
EMA_JSON = paths.RAW_INPUTS / "ema" / "Medicines_output_medicines_en.json"
_PROPS = {"P2175": "conditions_treated", "P2868": "roles", "P31": "instance_of",
          "P279": "subclass_of", "P793": "events", "P3493": "legal_status"}
_lock = threading.Lock()


def _load(f: Path) -> dict:
    try:
        return (yaml.safe_load(f.read_text(encoding="utf-8")) or {}) if f.is_file() else {}
    except (OSError, yaml.YAMLError):
        return {}


def _dump(f: Path, data: dict) -> None:
    f.parent.mkdir(parents=True, exist_ok=True)
    tmp = f.with_suffix(".tmp")
    tmp.write_text(yaml.safe_dump(data, sort_keys=False, allow_unicode=True, width=110),
                   encoding="utf-8")
    tmp.replace(f)


def _now() -> str:
    return datetime.now(timezone.utc).isoformat(timespec="seconds")


# ── facts: Wikidata ──────────────────────────────────────────────────────────────────────

def _sparql(query: str) -> list[dict]:
    import requests
    for attempt in range(4):
        try:
            r = requests.get(SPARQL, params={"query": query, "format": "json"},
                             headers={"User-Agent": UA}, timeout=120)
            if r.status_code == 429 or r.status_code >= 500:
                time.sleep(10 * (attempt + 1))
                continue
            r.raise_for_status()
            return r.json()["results"]["bindings"]
        except Exception:                                           # noqa: BLE001
            if attempt == 3:
                raise
            time.sleep(5 * (attempt + 1))
    return []


def _qid(uri: str) -> str:
    return uri.rsplit("/", 1)[-1]


def _match_items(ids: list[str], prop: str, names: dict[str, str] | None = None) -> dict[str, tuple[str, str]]:
    """{id → (QID, label)} for DrugBank IDs (P715) or ATC codes (P267). Several items can carry one id
    — tolvaptan's DrugBank id is also on its (R)-enantiomer, labelled with the chemical name
    and a subclass of tolvaptan — so the item whose English label is the drug's name wins,
    else the shortest label (the drug, not a stereoisomer or a salt)."""
    vals = " ".join(f'"{i}"' for i in ids)
    rows = _sparql(f"""SELECT ?item ?v ?label WHERE {{ VALUES ?v {{ {vals} }} ?item wdt:{prop} ?v .
        OPTIONAL {{ ?item rdfs:label ?label FILTER(lang(?label)="en") }} }}""")
    cands: dict[str, list[tuple[str, str]]] = {}
    for r in rows:
        cands.setdefault(r["v"]["value"], []).append(
            (_qid(r["item"]["value"]), (r.get("label") or {}).get("value", "")))
    out: dict[str, str] = {}
    for v, cs in cands.items():
        want = str((names or {}).get(v) or "").strip().lower()
        cs.sort(key=lambda c: (c[1].strip().lower() != want, len(c[1]) or 999, c[0]))
        out[v] = cs[0]
    return out


def _item_facts(qids: list[str]) -> dict[str, dict]:
    """{QID → {label, description, conditions_treated: [...], ...}} for a batch of items."""
    vals = " ".join(f"wd:{q}" for q in qids)
    props = " ".join(f"wdt:{p}" for p in _PROPS)
    head = _sparql(f"""SELECT ?item ?label ?desc WHERE {{ VALUES ?item {{ {vals} }}
        OPTIONAL {{ ?item rdfs:label ?label FILTER(lang(?label)="en") }}
        OPTIONAL {{ ?item schema:description ?desc FILTER(lang(?desc)="en") }} }}""")
    out = {q: {"qid": q, "url": f"https://www.wikidata.org/wiki/{q}"} for q in qids}
    for r in head:
        e = out[_qid(r["item"]["value"])]
        e["label"] = (r.get("label") or {}).get("value", e.get("label", ""))
        e["description"] = (r.get("desc") or {}).get("value", e.get("description", ""))
    rows = _sparql(f"""SELECT ?item ?p ?valLabel WHERE {{ VALUES ?item {{ {vals} }}
        VALUES ?p {{ {props} }} ?item ?p ?val .
        SERVICE wikibase:label {{ bd:serviceParam wikibase:language "en". }} }}""")
    for r in rows:
        key = _PROPS.get(_qid(r["p"]["value"]))
        lab = (r.get("valLabel") or {}).get("value", "")
        if key and lab and not re.fullmatch(r"Q\d+", lab):
            lst = out[_qid(r["item"]["value"])].setdefault(key, [])
            if lab not in lst:
                lst.append(lab)
    return out


def fetch_wikidata(dirs: list[Path], *, force: bool = False, batch: int = 150) -> int:
    """Write sources/wikidata.yaml for each drug (an entry with qid null when Wikidata has no
    item for it — so a later run does not ask again unless --force)."""
    todo = [d for d in dirs if force or not (d / "sources" / WIKIDATA_FILE).is_file()]
    man = {d: (paths.load_manifest(d) or {}) for d in todo}
    by_db = {str(m.get("drugbank_id")): d for d, m in man.items() if m.get("drugbank_id")}
    found: dict[Path, tuple[str, str]] = {}
    off_label: set[Path] = set()
    # a drug CLASS (data/inputs/drug_classes.yaml) has its own Wikidata item: the one Wikidata lists
    # the ATC code on is a single member (N02BG10 sits on JWH-018), never the class
    from pharmacolib import drug_classes
    for d, m in man.items():
        e = drug_classes.class_info(str(m.get("generic_name") or d.name))
        if e and e.get("wikidata_id"):
            found[d] = (str(e["wikidata_id"]), "class")
    keys = sorted(by_db)
    for i in range(0, len(keys), batch):
        names = {k: str((man.get(by_db[k]) or {}).get("generic_name") or "") for k in keys[i:i + batch]}
        for db, (q, lab) in _match_items(keys[i:i + batch], "P715", names).items():
            if by_db[db] in found:
                continue
            found[by_db[db]] = (q, "drugbank")
            if lab.strip().lower() != names.get(db, "").strip().lower():
                off_label.add(by_db[db])
    # a DrugBank match whose label is not the drug's name (tolvaptan's id sits on its
    # (R)-enantiomer) is checked against the ATC code's item: the one named like the drug wins
    by_atc: dict[str, Path] = {}
    for d, m in man.items():
        if d in found and d not in off_label:
            continue
        for c in m.get("atc_codes") or []:
            by_atc.setdefault(str(c), d)
    keys = sorted(by_atc)
    for i in range(0, len(keys), batch):
        names = {k: str((man.get(by_atc[k]) or {}).get("generic_name") or "") for k in keys[i:i + batch]}
        for c, (q, lab) in _match_items(keys[i:i + batch], "P267", names).items():
            d = by_atc[c]
            if d not in found:
                found[d] = (q, "atc")
            elif d in off_label and lab.strip().lower() == names.get(c, "").strip().lower():
                found[d] = (q, "atc")
                off_label.discard(d)
    qids = sorted({q for q, _ in found.values()})
    facts: dict[str, dict] = {}
    for i in range(0, len(qids), 60):
        facts.update(_item_facts(qids[i:i + 60]))
    for d in todo:
        q, how = found.get(d, (None, "none"))
        entry = dict(facts.get(q) or {}) if q else {"qid": None}
        entry.update({"matched_by": how, "fetched_at": _now()})
        _dump(d / "sources" / WIKIDATA_FILE, entry)
    print(f"[about] wikidata: {len(found)}/{len(todo)} drug(s) matched "
          f"({sum(1 for v in found.values() if v[1] == 'atc')} by ATC code)", flush=True)
    return len(found)


# ── facts: ATC names, EMA, DrugBank groups ────────────────────────────────────────────────

_ATC_NAMES: dict[str, str] | None = None
_EMA: list[dict] | None = None


def atc_names() -> dict[str, str]:
    global _ATC_NAMES
    if _ATC_NAMES is None:
        _ATC_NAMES = {}
        if ATC_CSV.is_file():
            with ATC_CSV.open(encoding="utf-8") as f:
                for r in csv.DictReader(f):
                    _ATC_NAMES[r["atc_code"]] = r["atc_name"]
    return _ATC_NAMES


def _ema_rows() -> list[dict]:
    global _EMA
    if _EMA is None:
        try:
            d = json.loads(EMA_JSON.read_text(encoding="utf-8"))
            _EMA = d if isinstance(d, list) else (d.get("data") or [])
        except (OSError, ValueError):
            _EMA = []
    return _EMA


def ema_facts(names: list[str]) -> dict:
    """Single-substance EU (centrally authorised) human products of this drug: counts by status
    and their MeSH therapeutic areas — structured fields only, no indication text."""
    want = {n.strip().lower() for n in names if n}
    status: dict[str, int] = {}
    areas: list[str] = []
    for r in _ema_rows():
        if r.get("category") != "Human":
            continue
        subs = {s.strip().lower() for s in str(r.get("active_substance") or "").split(";")}
        if len(subs) != 1 or not (subs & want):
            continue
        s = str(r.get("medicine_status") or "unknown")
        status[s] = status.get(s, 0) + 1
        for a in str(r.get("therapeutic_area_mesh") or "").split(";"):
            a = a.strip()
            if a and a not in areas:
                areas.append(a)
    return {"eu_products_by_status": status, "eu_therapeutic_areas": areas[:8]} if status else {}


def facts_for(d: Path) -> dict:
    """Everything the summary is written from (no prose of anyone's)."""
    m = paths.load_manifest(d) or {}
    wd = _load(d / "sources" / WIKIDATA_FILE)
    db = _load(d / "sources" / "drugbank.yaml")
    names = [str(m.get("name") or paths.entity_name(d))] + [
        str(x) for x in (m.get("synonyms") or [])[:5]]
    an = atc_names()
    atc = []
    for c in m.get("atc_codes") or []:
        c = str(c)
        atc.append({"code": c, "levels": [an.get(c[:n], "") for n in (1, 3, 4, 5) if an.get(c[:n])]})
    f = {"drug": names[0], "synonyms": names[1:], "atc": atc,
         "drugbank_status_groups": list(db.get("groups") or []),
         "ema": ema_facts(names)}
    if wd.get("qid"):
        f["wikidata"] = {k: wd.get(k) for k in ("qid", "label", "description",
                                                *(_PROPS.values())) if wd.get(k)}
    from pharmacolib import about_facts
    f.update(about_facts.sheet(d))
    return f


# ── the LLM call ─────────────────────────────────────────────────────────────────────────

SYSTEM = """You write a SHORT plain-language summary of ONE drug for a pharmacology website, from the FACTS given (JSON). Plain sentences, at most five, at most 110 words in all. Write these, in this order, each only if the FACTS support it:
A. What the drug is (its class) and the main diseases or indications it treats (one sentence).
C. How it is given: the usual route, other routes and what each is used for; when "oral_absorption" is "poor", say it is poorly absorbed by mouth; absorption belongs to the oral route only (one or two sentences). Use "administration" and "wikipedia_lead".
D. Only when FACTS has "monitoring": say that blood levels (drug concentrations) are measured to choose the correct dose, and whether this is routine or in selected patients when "practice" says so (one sentence). When FACTS has no "monitoring", write NO D sentence and never say whether the drug is monitored.
B. If the drug is no longer used: why it was withdrawn. If it is used: where and how widely (one sentence, in words such as "widely used", "used mainly in …", "authorised in the European Union", "restricted to hospital use").
Rules:
- Use the FACTS. When FACTS has a "wikidata" entry, every statement must be supported by the FACTS; say less rather than guess. When it has none, write only A and B, from well-established general knowledge.
- Name only routes that are in administration.routes or stated in wikipedia_lead.
- wikipedia_lead is another author's text: take its facts, never its wording or sentence structure.
- NO numbers: no years, counts, doses, percentages. A number that is part of a name in the FACTS ("type 2 diabetes mellitus", "COVID-19") is fine.
- Your own words. Do not copy phrases from any drug database, label or encyclopedia.
- Name a country or region only if it is in the FACTS (the EU is, when "ema" is). Do not say "exclusively", "only" or "always" unless the FACTS do.
- status: in_use | withdrawn | restricted | veterinary | investigational | unknown.
- basis: for each sentence, which FACTS fields support it (e.g. "wikidata.conditions_treated", "wikipedia_lead", "administration", "oral_absorption", "monitoring", "atc", "ema", "drugbank_status_groups", "general_knowledge").
JSON only."""

SCHEMA = {"type": "object", "properties": {
    "status": {"type": "string", "enum": ["in_use", "withdrawn", "restricted", "veterinary",
                                          "investigational", "unknown"]},
    "sentences": {"type": "array", "maxItems": 5, "items": {"type": "object", "properties": {
        "question": {"type": "string", "enum": ["A", "B", "C", "D"]},
        "text": {"type": "string"},
        "basis": {"type": "array", "items": {"type": "string"}}},
        "required": ["question", "text", "basis"]}}},
    "required": ["status", "sentences"]}

ORDER = "ACDB"                  # the order the sentences are shown in
MAX_WORDS = 130                 # the prompt asks for 110; more than this is cut from the end


def _facts_hash(facts: dict) -> str:
    return hashlib.sha1(json.dumps(facts, sort_keys=True, ensure_ascii=False)
                        .encode("utf-8")).hexdigest()[:16]


def _words(s: str) -> list[str]:
    return re.findall(r"[a-z0-9]+", str(s or "").lower())


def _shares_ngram(text: str, sources: list[str], n: int = 8) -> bool:
    w = _words(text)
    grams = {" ".join(w[i:i + n]) for i in range(len(w) - n + 1)}
    if not grams:
        return False
    for s in sources:
        sw = _words(s)
        if any(" ".join(sw[i:i + n]) in grams for i in range(len(sw) - n + 1)):
            return True
    return False


def _status_ok(status: str, groups: list[str], wd: dict) -> bool:
    """Does the stated status contradict the categorical facts? (unknown facts never do)"""
    g = {str(x).lower() for x in groups or []}
    events = " ".join(wd.get("events") or []).lower()
    withdrawn_fact = "withdrawn" in g or "withdraw" in events
    if status == "withdrawn":
        return withdrawn_fact or not g
    if status == "in_use":
        return not g or bool(g & {"approved", "nutraceutical"}) or "vet_approved" in g
    if status == "veterinary":
        return not g or "vet_approved" in g
    if status == "investigational":
        return not g or bool(g & {"investigational", "experimental"})
    return True


# countries and regions the facts must carry before a sentence may name them
_PLACES = re.compile(r"\b(United States|U\.S\.A?\.?|USA|America|Japan|China|India|Canada|Australia|"
                     r"United Kingdom|Britain|Germany|France|Italy|Spain|Brazil|Russia|Africa|Asia)\b")


def _allowed_routes(facts: dict) -> set[str]:
    from pharmacolib import about_facts as af
    allowed = {af._ROUTE_ALIAS.get(r, r) for r in (facts.get("administration") or {}).get("routes") or []}
    return allowed | af.detect_routes(facts.get("wikipedia_lead") or "")


def check(answer: dict, facts: dict, drugbank_text: list[str]) -> tuple[list[dict], list[str]]:
    """(sentences kept, in display order; notes on what was dropped and why)."""
    from pharmacolib import about_facts as af
    kept, notes = [], []
    lead = str(facts.get("wikipedia_lead") or "")
    # a number is allowed only as part of a name the facts carry ('type 2 diabetes mellitus',
    # 'COVID-19', 'HIV-1') — never a year, count or dose the model brought itself
    allowed = set(re.findall(r"\d+", json.dumps(
        {k: facts.get(k) for k in ("wikidata", "atc", "ema")}, ensure_ascii=False)))
    allowed -= set(re.findall(r"\d+", json.dumps((facts.get("wikidata") or {}).get("qid") or "")))
    status_ok = _status_ok(str(answer.get("status") or "unknown"),
                           facts.get("drugbank_status_groups") or [], facts.get("wikidata") or {})
    routes_ok = _allowed_routes(facts)
    for s in (answer.get("sentences") or [])[:5]:
        t = re.sub(r"\s+", " ", str((s or {}).get("text") or "")).strip()
        q = str((s or {}).get("question") or "")
        if not t:
            continue
        stray = [n for n in re.findall(r"\d+", t) if n not in allowed]
        if stray:
            notes.append(f"dropped ({q}): number(s) {', '.join(stray)} not in the facts — {t[:80]}")
            continue
        if _shares_ngram(t, list(drugbank_text) + ([lead] if lead else [])):
            notes.append(f"dropped ({q}): shares 8 words with DrugBank's or Wikipedia's text")
            continue
        if q == "B" and not status_ok:
            notes.append(f"dropped ({q}): status '{answer.get('status')}' contradicts "
                         f"DrugBank groups {facts.get('drugbank_status_groups')}")
            continue
        if q == "C":
            bad = sorted(r for r in af.detect_routes(t) if not af.route_allowed(r, routes_ok))
            if bad:
                notes.append(f"dropped (C): route(s) {', '.join(bad)} not among the drug's routes "
                             f"{sorted(routes_ok) or 'none known'}")
                continue
        places = [x for x in _PLACES.findall(t) if x.lower() not in json.dumps(facts, ensure_ascii=False).lower()]
        if places:
            notes.append(f"dropped ({q}): place(s) {', '.join(sorted(set(places)))} not in the facts")
            continue
        if q == "D" and not facts.get("monitoring"):
            notes.append("dropped (D): no monitoring fact for this drug")
            continue
        if re.search(r"\babsorb|bioavailab", t, re.I) and not (
                facts.get("oral_absorption") or re.search(r"absorb|bioavailab", lead, re.I)):
            notes.append(f"dropped ({q}): an absorption claim without an absorption fact")
            continue
        if q in ("C", "D") and not facts.get("wikidata"):
            notes.append(f"dropped ({q}): not written for a drug without a Wikidata item")
            continue
        kept.append({"question": q, "text": t, "basis": list((s or {}).get("basis") or [])})
    kept.sort(key=lambda x: ORDER.index(x["question"]) if x["question"] in ORDER else 9)
    while kept and sum(len(x["text"].split()) for x in kept) > MAX_WORDS:
        cut = kept.pop()
        notes.append(f"dropped ({cut['question']}): the summary is over {MAX_WORDS} words")
    return kept, notes


def write_one(d: Path, *, make_backend_fn, written_by: dict, force: bool = False) -> dict | None:
    facts = facts_for(d)
    fh = _facts_hash(facts)
    out_f = d / "sources" / ABOUT_FILE
    prev = _load(out_f)
    if (not force and prev.get("facts_hash") == fh and prev.get("prompt") == PROMPT_VERSION
            and (prev.get("written_by") or {}).get("model") == written_by.get("model")):
        return prev
    db = _load(d / "sources" / "drugbank.yaml")
    db_text = [str(db.get(k) or "") for k in ("description", "indication", "pharmacodynamics",
                                             "metabolism", "mechanism_of_action", "toxicity")]
    user = "FACTS:\n" + json.dumps(facts, ensure_ascii=False, indent=1)
    best = None
    for attempt in range(2):
        try:
            raw = make_backend_fn().complete_json(SYSTEM, user, SCHEMA)
            ans = json.loads(raw[raw.find("{"):raw.rfind("}") + 1])
        except Exception as e:                                      # noqa: BLE001
            print(f"[about]   {d.name}: LLM call failed ({type(e).__name__})", flush=True)
            continue
        kept, notes = check(ans, facts, db_text)
        if best is None or len(kept) > len(best[1]):
            best = (ans, kept, notes)
        if not notes:
            break
        # one more try, told what was dropped and why
        user += ("\n\nYOUR PREVIOUS ANSWER HAD SENTENCES DROPPED:\n- " + "\n- ".join(notes)
                 + "\nRewrite the summary without those problems.")
    if best is None:
        return None
    ans, kept, notes = best
    wd = facts.get("wikidata") or {}
    used = {b.split(".")[0] for x in kept for b in x["basis"]}
    wp = __import__("pharmacolib.about_facts", fromlist=["x"]).wikipedia(d)
    srcs = ((["Wikidata"] if wd.get("qid") else ["general knowledge"])
            + (["Wikipedia"] if wp and "wikipedia_lead" in used else [])
            + (["DrugBank routes and dosage forms"] if used & {"administration", "oral_absorption"} else [])
            + (["WHO ATC classification"] if facts.get("atc") else [])
            + (["EMA medicines list"] if facts.get("ema") else [])
            + (["TDM list"] if "monitoring" in used else []))
    entry = {
        "drug": facts["drug"], "status": ans.get("status"),
        "sentences": kept, "text": " ".join(s["text"] for s in kept),
        "verified": bool(wd.get("qid")),
        "wikidata": {"qid": wd["qid"], "url": f"https://www.wikidata.org/wiki/{wd['qid']}"}
        if wd.get("qid") else None,
        "sources": srcs,
        "wikipedia": ({"title": wp.get("title"), "url": wp.get("url"),
                       "revision_id": wp.get("revision_id")} if "Wikipedia" in srcs else None),
        "dropped": notes, "written_by": written_by, "prompt": PROMPT_VERSION,
        "facts_hash": fh, "at": _now(),
    }
    _dump(out_f, entry)
    return entry


# ── rendering: docs page and Modelica Documentation ───────────────────────────────────────

def about(d: Path) -> dict:
    return _load(Path(d) / "sources" / ABOUT_FILE)


# Facts that come from DrugBank's full database (facts_for, about_facts.sheet): its prose
# fields (older entries cite them as 'drugbank.<field>'), the products' routes and dosage
# forms, the oral-absorption flag read from its absorption text, and its status groups. A sentence resting on any of them is left out of the public build.
DRUGBANK_FACTS = frozenset({"drugbank", "administration", "oral_absorption", "drugbank_status_groups",
                            "absence_of_administration", "absence_of_administration_field",
                            "facts_empty_administration"})
DRUGBANK_SOURCE = "DrugBank routes and dosage forms"


def published_about(d: Path) -> dict:
    """about(), as this build may publish it (pharmacolib.publish_profile).

    The local build gets the cached entry unchanged. The public build drops every sentence
    whose basis names a DrugBank fact (DRUGBANK_FACTS) and DrugBank from the sources; an
    entry without per-sentence bases that used DrugBank is dropped whole. Use this, not
    about(), for anything written to the site or the Modelica library."""
    from pharmacolib import publish_profile as pp
    e = about(d)
    if not e or pp.drugbank_allowed():
        return e
    srcs = list(e.get("sources") or [])
    sents = e.get("sentences")
    if not isinstance(sents, list):
        return {} if DRUGBANK_SOURCE in srcs else e
    kept = [s for s in sents
            if not ({str(b).split(".")[0] for b in (s.get("basis") or [])} & DRUGBANK_FACTS)]
    if len(kept) == len(sents) and DRUGBANK_SOURCE not in srcs:
        return e
    out = dict(e)
    out["sentences"] = kept
    out["text"] = " ".join(str(s.get("text") or "") for s in kept).strip()
    out["sources"] = [x for x in srcs if x != DRUGBANK_SOURCE]
    return out


_PLAIN_SOURCES = {"DrugBank routes and dosage forms": "DrugBank's routes and dosage forms",
                  "WHO ATC classification": "the WHO ATC classification",
                  "EMA medicines list": "the EMA medicines list",
                  "TDM list": "the Pharmacolibrary list of drugs whose blood levels are measured"}


def _join(parts: list[str]) -> str:
    return parts[0] if len(parts) == 1 else ", ".join(parts[:-1]) + " and " + parts[-1]


def label_line(entry: dict) -> tuple[str, str]:
    """(markdown, html) provenance line under the summary."""
    model = (entry.get("written_by") or {}).get("model") or "an LLM"
    srcs = entry.get("sources") or []
    wp = entry.get("wikipedia") or {}
    md_parts: list[str] = []
    html_parts: list[str] = []
    if entry.get("verified") and entry.get("wikidata"):
        q, u = entry["wikidata"]["qid"], entry["wikidata"]["url"]
        md_parts.append(f"[Wikidata {q}]({u})")
        html_parts.append(f'<a href="{u}">Wikidata {q}</a>')
    if "Wikipedia" in srcs and wp.get("url"):
        md_parts.append(f"[Wikipedia]({wp['url']}) (CC BY-SA 4.0)")
        html_parts.append(f'<a href="{wp["url"]}">Wikipedia</a> (CC BY-SA 4.0)')
    for k in srcs:
        if k in _PLAIN_SOURCES:
            md_parts.append(_PLAIN_SOURCES[k])
            html_parts.append(_PLAIN_SOURCES[k])
    if entry.get("verified") and entry.get("wikidata"):
        md = f"Summary written by `{model}` from {_join(md_parts)}; not checked by a person."
        html = f"Summary written by {model} from {_join(html_parts)}; not checked by a person."
    else:
        tail = (" and " + _join(md_parts)) if md_parts else ""
        tail_h = (" and " + _join(html_parts)) if html_parts else ""
        md = (f"⚠️ **Unverified** — written by `{model}` from general knowledge (no Wikidata "
              f"entry found){tail}; not checked by a person.")
        html = (f"<b>Unverified</b> — written by {model} from general knowledge (no Wikidata "
                f"entry found){tail_h}; not checked by a person.")
    return md, html


def markdown(d: Path) -> str:
    e = published_about(d)
    if not e.get("text"):
        return ""
    md, _ = label_line(e)
    return f"{e['text']}\n\n<small>{md}</small>\n"


_BEGIN, _END = "<!-- drug-about -->", "<!-- /drug-about -->"


def html_block(d: Path) -> str:
    """The About block for a Modelica Documentation(info=…) string: quotes as entities, so it
    can sit inside the Modelica string literal unescaped."""
    e = published_about(d)
    if not e.get("text"):
        return ""
    esc = lambda s: (str(s).replace("&", "&amp;").replace("<", "&lt;").replace(">", "&gt;")
                     .replace('"', "&quot;"))
    _, lab = label_line(e)
    lab = lab.replace('"', '\\"')         # a link's quotes, escaped for the Modelica string
    return (f"{_BEGIN}<h4>About {esc(e.get('drug') or '')}</h4><p>{esc(e['text'])}</p>"
            f"<p><small>{lab}</small></p>{_END}")


def apply_to_mo(mo: Path, d: Path) -> bool:
    """Put (or refresh) the drug's About block at the top of the model's Documentation info;
    a model without a Documentation annotation gets one. The model's equations are untouched.
    Returns True when the file changed."""
    block = html_block(d)
    try:
        text = mo.read_text(encoding="utf-8")
    except OSError:
        return False
    new = re.sub(re.escape(_BEGIN) + r".*?" + re.escape(_END), "", text, flags=re.S)
    if block:
        m = re.search(r'Documentation\s*\(\s*info\s*=\s*"(<html>)?(<head>.*?</head>)?(<body>)?',
                      new, flags=re.S)
        if m:
            new = new[:m.end()] + block + new[m.end():]
        else:
            name = re.search(r"^\s*(?:model|block)\s+(\w+)", new, flags=re.M)
            end = re.search(rf"^\s*end\s+{re.escape(name.group(1))}\s*;", new,
                            flags=re.M) if name else None
            if end:
                new = (new[:end.start()]
                       + f'  annotation (Documentation(info = "<html><body>{block}</body></html>"));\n'
                       + new[end.start():])
    if new != text:
        mo.write_text(new, encoding="utf-8")
        return True
    return False


def apply_models(d: Path) -> int:
    """apply_to_mo over every model the engineer wrote for this drug (PK, PD, PGx)."""
    md = d / "models" / "modelica"
    if not md.is_dir():
        return 0
    return sum(apply_to_mo(mo, d) for mo in sorted(md.rglob("*.mo")))


# ── CLI ───────────────────────────────────────────────────────────────────────────────────

def _dirs(a) -> list[Path]:
    if a.drug:
        return [x for x in (paths.find_drug_dir("drug_" + re.sub(r"[^a-z0-9]+", "_",
                                                                 n.lower()).strip("_"))
                            for n in a.drug) if x]
    if a.source == "all":
        return [d for d in paths.iter_drug_dirs() if "drugs_non_atc" not in str(d)]
    return [d for d in paths.resolve_source_dirs(a.source) if d]


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0],
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    g = ap.add_mutually_exclusive_group(required=True)
    g.add_argument("--drug", action="append")
    g.add_argument("--source", help="a panel / group, or 'all' (every ATC drug)")
    ap.add_argument("--fetch", action="store_true", help="fetch Wikidata facts")
    ap.add_argument("--write", action="store_true", help="write the summaries (LLM)")
    ap.add_argument("--apply-models", action="store_true",
                    help="put the summary into each engineer model's Documentation")
    ap.add_argument("--show", action="store_true")
    ap.add_argument("--force", action="store_true")
    ap.add_argument("--backend", default=DEFAULT_BACKEND)
    ap.add_argument("--model", default="glm-5.3-flash")
    ap.add_argument("--ollama-url", default="https://ollama.com")
    ap.add_argument("--workers", type=int, default=1)
    a = ap.parse_args(argv)
    dirs = _dirs(a)
    if a.fetch:
        fetch_wikidata(dirs, force=a.force)
    if a.write:
        from pharmacolib.pk.agent import make_backend
        from pharmacolib.pk.review_text import written_by_label
        who = written_by_label(a.backend, a.model, a.ollama_url)
        mk = lambda: make_backend(a.backend, a.model, a.ollama_url)
        done = [0]

        def one(d):
            e = write_one(d, make_backend_fn=mk, written_by=who, force=a.force)
            with _lock:
                done[0] += 1
                if done[0] % 50 == 0:
                    print(f"[about] {done[0]}/{len(dirs)}", flush=True)
            return e
        if a.workers > 1:
            from concurrent.futures import ThreadPoolExecutor
            with ThreadPoolExecutor(a.workers) as ex:
                list(ex.map(one, dirs))
        else:
            for d in dirs:
                one(d)
        print(f"[about] {done[0]} drug(s) summarised with {a.model}", flush=True)
    if a.apply_models:
        n = sum(apply_models(d) for d in dirs)
        print(f"[about] {n} Modelica model(s) updated", flush=True)
    if a.show:
        for d in dirs:
            e = about(d)
            print(f"{d.name}: [{e.get('status')}] {'verified' if e.get('verified') else 'UNVERIFIED'}"
                  f"\n  {e.get('text')}\n  dropped: {e.get('dropped')}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
