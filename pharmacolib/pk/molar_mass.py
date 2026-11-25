"""Molar masses of the molecules a popPK record models — looked up, never guessed.

    python -m pharmacolib.pk.molar_mass --drug clopidogrel          # stamp cached records
    python -m pharmacolib.pk.molar_mass --source ddd --backend none # parent + PubChem only

WHY

Pharmacolibrary's templates carry a molar mass per compartment (PK_1C `MM`, PK_3M_* `MW`,
`MW_m1`, `MW_m2`; 0 = not supplied). With it a model reports C in kg/m3 AND mol/m3, and a
parent→metabolite conversion forms MW_m/MW kg of metabolite per kg of parent — one molecule
becomes one molecule — instead of the 1:1 mass the templates assume without it.

A molar mass is a published fact about a structure, so it is looked up, not estimated:

  parent      — the drug's DrugBank calculated property (manifest `molecular_weight`), else
                PubChem by the manifest's CID or the drug's name;
  metabolite  — the value the paper itself states (a transcribed Q374 row, or the prose the LLM
                reads); else PubChem by the metabolite's FULL name as the paper defines it
                ("clopidogrel active thiol metabolite", not the table label "H4") — the LLM reads
                that definition, because a bare label is ambiguous: PubChem resolves "CA" to
                calcium. A PubChem answer implausible for a metabolite of this parent (outside
                0.2–3× the parent's mass) is refused and flagged.

Nothing found → the compound has no molar mass, the model keeps 0, and every number stays in
mass units. Each value is stamped with its source (drugbank | paper | pubchem) and evidence.

PubChem answers (hits and misses) are cached per drug in sources/pubchem_molar_mass.yaml, so a
re-run makes no request. Without an LLM backend (the deterministic regression) nothing leaves
the machine: only the manifest value and cached answers are used.
"""
from __future__ import annotations

from pharmacolib.llm_defaults import ollama_host

from pharmacolib.llm_defaults import DEFAULT_BACKEND
import argparse
import json
import os
import re
import sys
import urllib.parse
from pathlib import Path

import yaml

MW_ID = "Q374"
PUBCHEM = "https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound"
CACHE_FILE = "pubchem_molar_mass.yaml"
_RATIO = (0.2, 3.0)            # a metabolite's mass relative to its parent's
_MW_WORDS = re.compile(r"molecular\s+(?:weight|mass)|molar\s+mass|\bg\s*/\s*mol\b|\bM\s*[Ww]\b|"
                       r"\bM\s*r\b|\bDa\b|dalton", re.I)

_SYSTEM = (
    "You identify the molecules of a population pharmacokinetic paper. For each numbered "
    "compound label give: full_name — the compound's chemical or common name exactly as the "
    "paper defines the label (e.g. 'clopidogrel active thiol metabolite', 'O-desmethyltramadol',"
    " 'brexpiprazole S-oxide'); never an abbreviation, and '' if the paper does not define it; "
    "mw — its molecular weight / molar mass in g/mol ONLY if the paper states it, else null; "
    "When the paper only labels a metabolite ('H4', 'M1'), use its description (enzyme, "
    "reaction, activity) to match it to one of the drug's metabolites KNOWN TO DRUGBANK, if "
    "listed, and give that metabolite's common or chemical name as full_name (the name a "
    "chemical database would use, e.g. 'clopidogrel active metabolite' for DrugBank's "
    "'Active Metabolite of Clopidogrel'). "
    "evidence — the sentence you took either from. Output JSON only.")

_SCHEMA = {
    "type": "object",
    "properties": {"compounds": {"type": "array", "items": {
        "type": "object",
        "properties": {"n": {"type": "integer"}, "full_name": {"type": "string"},
                       "mw": {"type": ["number", "null"]}, "evidence": {"type": "string"}},
        "required": ["n", "full_name", "mw", "evidence"]}}},
    "required": ["compounds"],
}


def _norm(name) -> str:
    return re.sub(r"\s+", " ", str(name or "")).strip().lower()


def _manifest(drug: str) -> tuple[dict, Path | None]:
    from pharmacolib import paths
    d = paths.find_drug_dir(drug)
    if not d:
        return {}, None
    try:
        return yaml.safe_load((Path(d) / "manifest.yaml").read_text(encoding="utf-8")) or {}, Path(d)
    except (OSError, yaml.YAMLError):
        return {}, Path(d)


def _is_parent(name: str, drug: str, manifest: dict) -> bool:
    n = _norm(name)
    if not n or n in (_norm(drug), _norm(manifest.get("generic_name"))):
        return True
    return n in {_norm(s) for s in manifest.get("synonyms") or []}


# ── PubChem (cached) ─────────────────────────────────────────────────────────────────────

def _load_cache(drug_dir: Path | None) -> dict:
    if not drug_dir:
        return {}
    try:
        return yaml.safe_load((drug_dir / "sources" / CACHE_FILE).read_text(encoding="utf-8")) or {}
    except (OSError, yaml.YAMLError):
        return {}


def _save_cache(drug_dir: Path | None, cache: dict) -> None:
    if drug_dir and cache and Path(drug_dir).is_dir():
        (drug_dir / "sources").mkdir(exist_ok=True)
        (drug_dir / "sources" / CACHE_FILE).write_text(
            yaml.safe_dump(cache, sort_keys=True, allow_unicode=True), encoding="utf-8")


_LAST_CALL = [0.0]
_MIN_INTERVAL = 0.3                  # PubChem asks for ≤ 5 requests/s; stay well under it


def _rest(url: str):
    """GET a PUG REST url, throttled, with exponential backoff on 503 / 429 ('ServerBusy' —
    PubChem blocks a client that keeps hammering it). None on a network error or persistent
    busy; the response otherwise (the caller reads its status)."""
    import time as _t
    import requests
    verify = os.environ.get("PK_AGENT_INSECURE_SSL") != "1"
    for attempt in range(5):
        wait = _MIN_INTERVAL - (_t.time() - _LAST_CALL[0])
        if wait > 0:
            _t.sleep(wait)
        _LAST_CALL[0] = _t.time()
        try:
            r = requests.get(url, timeout=30, verify=verify)
        except requests.RequestException:
            return None
        if r.status_code in (429, 503) or "ServerBusy" in r.text[:300]:
            _t.sleep(2 ** attempt * 2)
            continue
        return r
    return None


def candidates(name: str, *, cache: dict, network: bool, limit: int = 6) -> list[dict]:
    """PubChem compounds a name can mean: [{cid, title, formula, g_per_mol}]. The local index
    (pubchem_local, the FTP mirror) first; PUG REST only for a name it does not have. Cached
    per drug, misses too."""
    key = f"cands:{_norm(name)}"
    if key in cache:
        return cache[key] or []
    from pharmacolib import pubchem_local
    out = [{"cid": c["cid"], "title": c["title"], "formula": c["formula"],
            "g_per_mol": c["mw"]} for c in pubchem_local.lookup(name, limit)
           if c.get("mw")]
    if not out and not pubchem_local.available():
        if not network:
            return []
        r = _rest(f"{PUBCHEM}/name/{urllib.parse.quote(str(name))}/cids/JSON")
        if r is None:
            return []                                   # not cached: a network error is not a miss
        cids = ((r.json().get("IdentifierList") or {}).get("CID") or [])[:limit] \
            if r.status_code == 200 else []
        if cids:
            r = _rest(f"{PUBCHEM}/cid/{','.join(map(str, cids))}/property/"
                      f"MolecularWeight,Title,MolecularFormula/JSON")
            if r is None or r.status_code != 200:
                return []
            for p in (r.json().get("PropertyTable") or {}).get("Properties") or []:
                if p.get("MolecularWeight"):
                    out.append({"cid": p.get("CID"), "title": p.get("Title") or "",
                                "formula": p.get("MolecularFormula") or "",
                                "g_per_mol": float(p["MolecularWeight"])})
    cache[key] = out
    return out


def pubchem(query: str, *, by: str = "name", cache: dict, network: bool) -> dict | None:
    """{cid, g_per_mol, title, formula} of the first compound a name (or a CID) resolves to."""
    if by == "cid":
        from pharmacolib import pubchem_local
        c = pubchem_local.compound(int(query)) if str(query).isdigit() else None
        if c and c.get("mw"):
            return {"cid": c["cid"], "g_per_mol": c["mw"], "title": c["title"],
                    "formula": c["formula"]}
        key = f"cid:{query}"
        if key in cache:
            return cache[key]
        if not network:
            return None
        r = _rest(f"{PUBCHEM}/cid/{urllib.parse.quote(str(query))}/property/"
                  f"MolecularWeight,Title,MolecularFormula/JSON")
        if r is None:
            return None
        hit = None
        if r.status_code == 200:
            p = ((r.json().get("PropertyTable") or {}).get("Properties") or [{}])[0]
            if p.get("MolecularWeight"):
                hit = {"cid": p.get("CID"), "g_per_mol": float(p["MolecularWeight"]),
                       "title": p.get("Title") or "", "formula": p.get("MolecularFormula") or ""}
        cache[key] = hit
        return hit
    c = candidates(query, cache=cache, network=network)
    return c[0] if c else None


_PICK_SYSTEM = (
    "You match metabolites of a drug to their PubChem entries. For each numbered metabolite you "
    "get the paper's name and description of it, the parent drug's formula, and candidate "
    "PubChem compounds (CID, title, formula, molecular weight). Choose the candidate that IS "
    "this metabolite: its formula must follow from the parent's by the transformation the "
    "paper describes (hydroxylation +O, N-demethylation −CH2, S-oxidation +O, glucuronidation "
    "+C6H8O6, hydrolysis of an ester, …). Answer cid 0 when no candidate fits — never the "
    "closest wrong one. Output JSON only.")
_PICK_SCHEMA = {
    "type": "object",
    "properties": {"picks": {"type": "array", "items": {
        "type": "object",
        "properties": {"n": {"type": "integer"}, "cid": {"type": "integer"},
                       "reason": {"type": "string"}},
        "required": ["n", "cid", "reason"]}}},
    "required": ["picks"],
}


def formula_delta(parent: str, child: str) -> str:
    """'+O', '−CH2', '+C6H8O6' — what turns the parent's formula into the candidate's; ''
    when either is unknown. Given to the model so it compares chemistry, not spelling."""
    import re as _re
    el = _re.compile(r"([A-Z][a-z]?)(\d*)")

    def counts(f):
        f = _re.sub(r"[+\-]\d*$", "", str(f or ""))
        if not f or not _re.fullmatch(r"(?:[A-Z][a-z]?\d*)+", f):
            return None
        out = {}
        for e, n in el.findall(f):
            out[e] = out.get(e, 0) + (int(n) if n else 1)
        return out
    a, b = counts(parent), counts(child)
    if a is None or b is None:
        return ""
    order = ["C", "H"] + sorted((set(a) | set(b)) - {"C", "H"})
    gain = "".join(f"{e}{d if d > 1 else ''}" for e in order if (d := b.get(e, 0) - a.get(e, 0)) > 0)
    loss = "".join(f"{e}{-d if d < -1 else ''}" for e in order if (d := b.get(e, 0) - a.get(e, 0)) < 0)
    return " ".join(x for x in ((f"+{gain}" if gain else ""), (f"−{loss}" if loss else ""))
                    if x) or "same formula"


def _counts(f) -> dict | None:
    f = re.sub(r"[+\-]\d*$", "", str(f or ""))
    if not f or not re.fullmatch(r"(?:[A-Z][a-z]?\d*)+", f):
        return None
    out: dict = {}
    for e, n in re.findall(r"([A-Z][a-z]?)(\d*)", f):
        out[e] = out.get(e, 0) + (int(n) if n else 1)
    return out


def multi_molecule(formula: str, parent_formula: str) -> bool:
    """True when a candidate is n (≥2) copies of a parent-sized unit — a dimer or a 2:1 salt
    entry such as PubChem's 'Atorvastatin acid' CID 70680954, C66H70F2N4O10 = 2 × the parent.
    A metabolite is one molecule; the pick LLM noticed 'exactly double the parent' and chose it
    anyway, so this is refused before it is offered."""
    from math import gcd
    from functools import reduce
    c, p = _counts(formula), _counts(parent_formula)
    if not c or not p:
        return False
    g = reduce(gcd, c.values())
    if g < 2:
        return False
    unit = sum(c.values()) / g
    return 0.5 <= unit / max(1, sum(p.values())) <= 1.5


def _name_variants(name: str) -> list[str]:
    """The name and its reordering: DrugBank writes 'Active Metabolite of Clopidogrel' where
    PubChem has 'clopidogrel active metabolite'."""
    out = [name]
    m = re.match(r"^(.+?)\s+of\s+(.+)$", name.strip(), re.I)
    if m:
        out.append(f"{m.group(2)} {m.group(1)}")
    return out


def _pick(make_backend_fn, parent: str, parent_formula: str,
          items: list[tuple[str, str, str, list[dict]]]) -> tuple[dict[int, tuple], list[str]]:
    """{item index: (candidate, reason)} chosen by the LLM among each metabolite's candidates."""
    lines = []
    for i, (label, full, ev, cands) in enumerate(items, start=1):
        lines.append(f"{i}. {label} — {full or '(not defined)'}; paper: {ev[:240]!r}")
        for c in [c for c in cands if not multi_molecule(c["formula"], parent_formula)]:
            d = formula_delta(parent_formula, c["formula"])
            lines.append(f"   CID {c['cid']}: {c['title']} — {c['formula']}, {c['g_per_mol']:g} g/mol"
                         + (f" (Δ vs parent: {d})" if d else ""))
    user = (f"PARENT: {parent} ({parent_formula or 'formula unknown'})\n\nMETABOLITES:\n"
            + "\n".join(lines)
            + f"\n\nAnswer ALL {len(items)} metabolite(s): one entry per number, cid 0 if none fits.")
    schema = json.loads(json.dumps(_PICK_SCHEMA))
    schema["properties"]["picks"]["minItems"] = len(items)
    picks = []
    for attempt in range(2):                  # a reply that skips a metabolite is asked again
        try:
            raw = make_backend_fn().complete_json(_PICK_SYSTEM, user, schema)
            picks = json.loads(raw[raw.find("{"):raw.rfind("}") + 1]).get("picks") or []
        except Exception as e:
            return {}, [f"molar mass: PubChem entry choice failed ({type(e).__name__})"]
        if {int(p.get("n") or 0) for p in picks if str(p.get("n") or "").isdigit()} \
                >= set(range(1, len(items) + 1)):
            break
    out = {}
    for p in picks:
        try:
            i, cid = int(p.get("n")), int(p.get("cid") or 0)
        except (TypeError, ValueError):
            continue
        if not (1 <= i <= len(items)) or not cid:
            continue
        hit = next((c for c in items[i - 1][3] if int(c["cid"]) == cid
                    and not multi_molecule(c["formula"], parent_formula)), None)
        if hit:
            out[i - 1] = (hit, str(p.get("reason") or "")[:200])
    return out, []


# ── resolution ───────────────────────────────────────────────────────────────────────────

def parent_molar_mass(drug: str, *, network: bool = False, cache: dict | None = None) -> dict | None:
    """{g_per_mol, source, evidence} for the drug itself: DrugBank first, then PubChem."""
    man, d = _manifest(drug)
    try:
        mw = float(man.get("molecular_weight"))
        if mw > 0:
            out = {"g_per_mol": mw, "source": "drugbank",
                   "evidence": f"DrugBank calculated property ({man.get('drugbank_id', '')})"}
            if man.get("pubchem_compound_id"):
                out["pubchem_cid"] = int(man["pubchem_compound_id"])
            if man.get("molecular_formula"):
                out["formula"] = man["molecular_formula"]
            return out
    except (TypeError, ValueError):
        pass
    own = cache if cache is not None else _load_cache(d)
    hit = None
    if man.get("pubchem_compound_id"):
        hit = pubchem(man["pubchem_compound_id"], by="cid", cache=own, network=network)
    hit = hit or pubchem(man.get("generic_name") or drug, cache=own, network=network)
    if cache is None:
        _save_cache(d, own)
    if hit:
        return {"g_per_mol": hit["g_per_mol"], "source": "pubchem", "pubchem_cid": hit["cid"],
                "formula": hit.get("formula") or "",
                "evidence": f"PubChem CID {hit['cid']} ({hit['title']})"}
    return None


def _stated_in_table(model: dict, compound: str | None) -> dict | None:
    """A transcribed MW row (Q374) for this compound, in g/mol."""
    for p in model.get("parameters") or []:
        if p.get("parameter_id") != MW_ID or _norm(p.get("compound")) != _norm(compound):
            continue
        si = p.get("value_si")
        try:
            g = float(si) * 1000.0 if si is not None else float(p.get("value"))
        except (TypeError, ValueError):
            continue
        if g > 0:
            return {"g_per_mol": g, "source": "paper",
                    "evidence": f"{p.get('label_verbatim') or 'MW'} = {p.get('value')} "
                                f"{p.get('unit_verbatim') or ''}".strip()}
    return None


def _excerpts(text: str, labels: list[str], limit: int = 6000) -> str:
    """Paragraphs that define a label or state a molar mass — the model decides what they say."""
    paras = [x.strip() for x in re.split(r"\n\s*\n|(?<=\.)\s{2,}", text or "") if x.strip()]
    pats = [re.compile(rf"(?<![\w-]){re.escape(lb)}(?![\w-])", re.I) for lb in labels if lb]
    scored = []
    for i, para in enumerate(paras):
        score = 3 * bool(_MW_WORDS.search(para)) + sum(1 for p in pats if p.search(para))
        if score:
            scored.append((-score, i, para[:1000]))
    picked, used = [], 0
    for _, i, para in sorted(scored):
        if used + len(para) <= limit:
            picked.append((i, para))
            used += len(para)
    return "\n\n".join(p for _, p in sorted(picked))


def resolve(drug: str, model: dict, *, paper_text: str = "", make_backend_fn=None,
            network: bool | None = None) -> list[str]:
    """Stamp model['molar_masses'] = {compound: {g_per_mol, source, evidence}}. In place;
    returns flags. The parent is the drug; the compounds are it plus model['metabolites'] (and
    a measured compound that is neither)."""
    network = (make_backend_fn is not None) if network is None else network
    man, d = _manifest(drug)
    cache = _load_cache(d)
    parent = str(next((m.get("formed_from") for m in model.get("metabolites") or []
                       if m.get("formed_from")), "") or drug)
    names = [parent] + [m.get("name") for m in model.get("metabolites") or [] if m.get("name")]
    measured = model.get("measured_compound")
    if measured and _norm(measured) not in {_norm(n) for n in names}:
        names.append(measured)

    out: dict[str, dict] = {}
    flags: list[str] = []
    todo: list[str] = []
    for n in dict.fromkeys(names):
        if _is_parent(n, drug, man):
            # the database value is the structure's; a paper's MW for the parent may be a salt's
            got = parent_molar_mass(drug, network=network, cache=cache)
            if got:
                out[n] = got
            continue
        got = _stated_in_table(model, n)
        if got:
            out[n] = got
        else:
            todo.append(n)

    if todo and make_backend_fn is not None:
        lines = [f"{i}. {lb}" for i, lb in enumerate(todo, start=1)]
        from pharmacolib import drugbank_metabolites
        known = drugbank_metabolites.metabolites(man.get("drugbank_id"))
        hint = ("\n\nMETABOLITES OF THIS DRUG KNOWN TO DRUGBANK (reaction: from -> metabolite):\n"
                + "\n".join(f"- {k['from']} -> {k['name']}" for k in known)) if known else ""
        user = (f"The parent drug is {parent}.\n\nPAPER TEXT (excerpts):\n"
                f"{_excerpts(paper_text, todo) or '(none)'}{hint}\n\nCOMPOUND LABELS:\n"
                + "\n".join(lines))
        try:
            raw = make_backend_fn().complete_json(_SYSTEM, user, _SCHEMA)
            answers = json.loads(raw[raw.find("{"):raw.rfind("}") + 1]).get("compounds") or []
        except Exception as e:
            answers = []
            flags.append(f"molar mass: LLM call failed ({type(e).__name__}) — metabolites left "
                         f"in mass units")
        pmw = (out.get(parent) or {}).get("g_per_mol")
        pending = []                                   # (label, full name, evidence, candidates)
        for a in answers:
            try:
                label = todo[int(a.get("n")) - 1]
            except (TypeError, ValueError, IndexError):
                continue
            ev = str(a.get("evidence") or "")[:300]
            try:
                stated = float(a.get("mw")) if a.get("mw") is not None else None
            except (TypeError, ValueError):
                stated = None
            if stated and stated > 0:
                out[label] = {"g_per_mol": stated, "source": "paper", "evidence": ev}
                continue
            full = str(a.get("full_name") or "").strip()
            cands, seen = [], set()
            # the paper's name, its label, and — when the model matched it to a DrugBank
            # metabolite — that metabolite's DrugBank name
            db_names = [k["name"] for k in known
                        if full and (_norm(k["name"]) in _norm(full) or _norm(full) in _norm(k["name"]))]
            for q in dict.fromkeys(x for n in [full, label] + db_names if n
                                   for x in _name_variants(n)):
                for c in candidates(q, cache=cache, network=network):
                    if c["cid"] not in seen:
                        seen.add(c["cid"])
                        cands.append(c)
            if pmw:                                    # an implausible mass is never offered
                cands = [c for c in cands if _RATIO[0] <= c["g_per_mol"] / pmw <= _RATIO[1]]
            if not cands:
                flags.append(f"molar mass: no plausible PubChem entry for {label!r} "
                             f"({full or 'no full name in the paper'!r}) — left in mass units")
                continue
            pending.append((label, full, ev, cands[:8]))
        if pending:
            chosen, fl = _pick(make_backend_fn, parent,
                               str((out.get(parent) or {}).get("formula") or ""), pending)
            flags += fl
            for i, (label, full, ev, cands) in enumerate(pending):
                if i not in chosen:
                    flags.append(f"molar mass: none of {len(cands)} PubChem candidate(s) is "
                                 f"{label!r} (LLM) — left in mass units")
                    continue
                hit, why = chosen[i]
                out[label] = {"g_per_mol": hit["g_per_mol"], "source": "pubchem",
                              "pubchem_cid": int(hit["cid"]), "formula": hit.get("formula") or "",
                              "evidence": f"PubChem CID {hit['cid']} ({hit['title']}) for "
                                          f"{full or label!r}: {why}"[:300]}
    _save_cache(d, cache)
    for n in dict.fromkeys(names):
        if n not in out:
            flags.append(f"molar mass: none found for {n!r} — its concentrations stay mass-only")
    if out:
        model["molar_masses"] = out
    return flags


def kg_per_mol(record: dict, compound: str | None, drug: str) -> float:
    """The molar mass (kg/mol) the engineer sets for a compound; 0 = not supplied (the
    templates' own meaning). A record interpreted before molar masses existed still gets the
    parent's from the manifest — a local lookup, no network."""
    mm = {_norm(k): v for k, v in (record.get("molar_masses") or {}).items()}
    got = mm.get(_norm(compound)) if compound else None
    if not got:
        man, _ = _manifest(drug)
        if not compound or _is_parent(compound, drug, man):
            got = mm.get(_norm(drug)) or parent_molar_mass(drug, network=False)
    try:
        return float(got["g_per_mol"]) / 1000.0 if got else 0.0
    except (TypeError, ValueError, KeyError):
        return 0.0


# ── backfill CLI ─────────────────────────────────────────────────────────────────────────

def backfill(drug: str, *, make_backend_fn, force: bool = False) -> int:
    """Stamp molar_masses on a drug's cached interpret records without re-interpreting."""
    from pharmacolib.pk import metabolite_topology
    from pharmacolib.pk import scholarv2 as v2
    pdir = v2.papers_dir(drug)
    f = pdir / v2.INTERPRET_FILE
    if not f.is_file():
        return 0
    cache = yaml.safe_load(f.read_text(encoding="utf-8")) or {}
    n = 0
    for key, rec in cache.items():
        if not isinstance(rec, dict) or (rec.get("molar_masses") and not force):
            continue
        stem = key.split("::", 1)[0]
        flags = resolve(drug, rec, make_backend_fn=make_backend_fn,
                        paper_text=metabolite_topology.paper_text(pdir / "extracted", stem))
        if rec.get("molar_masses"):
            n += 1
        print(f"[molar_mass] {drug}/{key}: "
              + ", ".join(f"{c}={v['g_per_mol']:g} ({v['source']})"
                          for c, v in (rec.get("molar_masses") or {}).items())
              + ("".join(f"\n    {fl}" for fl in flags if "none found" not in fl)), flush=True)
    stamped = {k: r["molar_masses"] for k, r in cache.items()
               if isinstance(r, dict) and r.get("molar_masses")}
    # Re-read just before writing and set ONLY molar_masses: a group run or the doses backfill
    # may have rewritten this cache meanwhile, and the copy read at the start would drop it.
    fresh = yaml.safe_load(f.read_text(encoding="utf-8")) or {}
    for k, mm in stamped.items():
        if isinstance(fresh.get(k), dict):
            fresh[k]["molar_masses"] = mm
    f.write_text(yaml.safe_dump(fresh, sort_keys=False, allow_unicode=True, width=120),
                 encoding="utf-8")
    return n


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    g = ap.add_mutually_exclusive_group(required=True)
    g.add_argument("--drug", action="append")
    g.add_argument("--source", help="a curated panel (ddd, dbs, dph, dse)")
    ap.add_argument("--backend", default=DEFAULT_BACKEND, help="ollama | openai | anthropic | none")
    ap.add_argument("--model", default="qwen3.8:27b-mtp-q8_0")
    ap.add_argument("--ollama-url", default=ollama_host())
    ap.add_argument("--force", action="store_true", help="re-resolve records already stamped")
    args = ap.parse_args()
    from pharmacolib import paths
    drugs = args.drug or list(getattr(paths, f"DRUGS_{args.source.upper()}"))
    make = None
    if args.backend != "none":
        from pharmacolib.pk import scholarv2 as v2
        make = lambda: v2.make_backend(args.backend, args.model, args.ollama_url)  # noqa: E731
    total = sum(backfill(d, make_backend_fn=make, force=args.force) for d in drugs)
    print(f"[molar_mass] {total} record(s) stamped across {len(drugs)} drug(s)")
    return 0


if __name__ == "__main__":
    sys.exit(main())
