"""about_facts.py — the facts a drug's About summary is written from, beyond Wikidata.

drug_about asked two questions (what is it for, is it still used) and had no facts for the
two a reader needs next: HOW is it given, and are BLOOD LEVELS measured to set the dose.
This module supplies them, all from structured or open sources, none of them DrugBank's prose:

  administration   DrugBank's routes and dosage forms (its product/dosage lists, structured
                   fields in sources/drugbank.xml), counted by how many products use each;
  oral_absorption  'poor' / 'good' when DrugBank's absorption text says so (a flag, not text);
  monitoring       the drug is on the therapeutic-drug-monitoring list (tdm_list.py), by the
                   project's curated entry or by Wikipedia's own statement, with where the
                   evidence comes from;
  wikipedia_lead   the English Wikipedia article's lead section (CC BY-SA 4.0), found through
                   the drug's Wikidata item (matched by DrugBank id or ATC code) — never by
                   name — and cached in sources/wikipedia.yaml. The summary is written in new
                   words (drug_about's 8-word overlap check covers the lead too) and cites it.

The docs build and the Modelica export read only the caches, so they stay offline:

    python -m pharmacolib.about_facts --fetch-wikipedia --source dku
    python -m pharmacolib.about_facts --show --drug vancomycin
"""
from __future__ import annotations

import argparse
import re
import time
from datetime import datetime, timezone
from pathlib import Path

import yaml

from pharmacolib import paths

WIKIPEDIA_FILE = "wikipedia.yaml"
LEAD_MAX_CHARS = 2200
UA = "Pharmacolibrary/1.0 (https://github.com/digital-biosystems/pharmacolibrary-pipeline)"

# ── routes ───────────────────────────────────────────────────────────────────────────────
# canonical route → (case-insensitive words, case-sensitive abbreviations) a sentence uses
_ROUTE_WORDS = {
    "intravenous": (r"intravenous(?:ly)?|infusions?|into a vein", r"\bI\.?V\.?\b"),
    "oral": (r"\boral(?:ly)?\b|by mouth|taken orally|\btablets?\b|\bcapsules?\b", ""),
    "intramuscular": (r"intramuscular(?:ly)?", r"\bI\.?M\.?\b"),
    "subcutaneous": (r"subcutaneous(?:ly)?|under the skin", ""),
    "topical": (r"topical(?:ly)?|applied to the skin|\bcreams?\b|\bointments?\b", ""),
    "inhalation": (r"inhal(?:ed|ation|er)", ""),
    "ophthalmic": (r"ophthalmic|eye drops?|intravitreal", ""),
    "rectal": (r"rectal(?:ly)?|suppositor", ""),
    "nasal": (r"nasal(?:ly)?", ""),
    "transdermal": (r"transdermal|\bpatch(?:es)?\b", ""),
    "intrathecal": (r"intrathecal(?:ly)?", ""),
    "sublingual": (r"sublingual(?:ly)?|under the tongue", ""),
    "vaginal": (r"vaginal(?:ly)?", ""),
}
_ROUTE_RX = {r: (re.compile(w, re.I), re.compile(ab) if ab else None)
             for r, (w, ab) in _ROUTE_WORDS.items()}
# DrugBank's own spellings, folded onto the canonical names
_ROUTE_ALIAS = {"respiratory (inhalation)": "inhalation", "inhalation": "inhalation",
                "dermal": "topical", "cutaneous": "topical", "topical": "topical",
                "ophthalmic": "ophthalmic", "intravitreal": "ophthalmic", "intraocular": "ophthalmic",
                "oral": "oral", "intravenous": "intravenous", "intramuscular": "intramuscular",
                "subcutaneous": "subcutaneous", "rectal": "rectal", "nasal": "nasal",
                "transdermal": "transdermal", "intrathecal": "intrathecal",
                "sublingual": "sublingual", "buccal": "sublingual", "vaginal": "vaginal",
                "parenteral": "parenteral", "enteral": "oral"}
_DROP_ROUTES = {"other", "not applicable", "unknown", ""}
INJECTABLE = {"intravenous", "intramuscular", "subcutaneous", "intrathecal", "parenteral"}


def detect_routes(text: str) -> set[str]:
    """Canonical routes a sentence names; a bare 'injection' is its own entry."""
    t = str(text or "")
    found = {r for r, (words, abbr) in _ROUTE_RX.items()
             if words.search(t) or (abbr is not None and abbr.search(t))}
    if re.search(r"\binject(?:ion|ions|ed|able)\b", t, re.I):
        found.add("injection")
    return found


def route_allowed(route: str, allowed: set[str]) -> bool:
    if route in allowed:
        return True
    if route == "injection":
        return bool(allowed & INJECTABLE)
    if route == "parenteral":
        return bool(allowed & INJECTABLE)
    return False


def drugbank_routes(d: Path, *, top: int = 6) -> dict:
    """{routes: [...], forms: [...]} from the route/form tags of DrugBank's dosage and
    product lists, most-used first. Structured fields only."""
    f = Path(d) / "sources" / "drugbank.xml"
    try:
        xml = f.read_text(encoding="utf-8", errors="replace")
    except OSError:
        return {}
    counts: dict[str, int] = {}
    for raw in re.findall(r"<route>([^<]*)</route>", xml):
        for part in raw.split(";"):
            r = _ROUTE_ALIAS.get(part.strip().lower(), part.strip().lower())
            if r not in _DROP_ROUTES:
                counts[r] = counts.get(r, 0) + 1
    forms: dict[str, int] = {}
    for raw in re.findall(r"<form>([^<]+)</form>", xml):
        k = raw.strip().lower()
        if k:
            forms[k] = forms.get(k, 0) + 1
    out = {}
    if counts:
        # a route one stray product carries (infliximab's "Subcutaneous; Topical") is noise:
        # keep a route used by at least 2 products and 5 % of all route entries
        total = sum(counts.values())
        ranked = sorted(counts.items(), key=lambda kv: (-kv[1], kv[0]))
        keep = [r for r, c in ranked if c >= max(2, 0.05 * total)] or [ranked[0][0]]
        if "parenteral" in keep and set(keep) & (INJECTABLE - {"parenteral"}):
            keep.remove("parenteral")                  # a vague entry beside the specific ones
        out["routes"] = keep[:top]
    if forms:
        out["forms"] = [x for x, _ in sorted(forms.items(), key=lambda kv: (-kv[1], kv[0]))][:top]
    return out


def oral_absorption(d: Path) -> str:
    """'poor' / 'good' when DrugBank's absorption text states it; '' otherwise."""
    try:
        db = yaml.safe_load((Path(d) / "sources" / "drugbank.yaml").read_text(encoding="utf-8")) or {}
    except (OSError, yaml.YAMLError):
        return ""
    t = str(db.get("absorption") or "").lower()
    if re.search(r"poorly absorbed|not (?:well |significantly |appreciably )?absorbed|"
                 r"negligible (?:oral )?absorption|minimal(?:ly)? absorb|low oral bioavailab", t):
        return "poor"
    if re.search(r"well absorbed|completely absorbed|rapidly (?:and completely )?absorbed|"
                 r"high oral bioavailab", t):
        return "good"
    return ""


# ── Wikipedia lead ───────────────────────────────────────────────────────────────────────

def _load(p: Path) -> dict:
    try:
        d = yaml.safe_load(Path(p).read_text(encoding="utf-8"))
    except (OSError, yaml.YAMLError):
        return {}
    return d if isinstance(d, dict) else {}


def wikipedia(d: Path) -> dict:
    """The cached Wikipedia record of the drug, only when it belongs to the drug's Wikidata
    item (a stale cache must not lend another drug's text)."""
    src = Path(d) / "sources"
    wiki, wd = _load(src / WIKIPEDIA_FILE), _load(src / "wikidata.yaml")
    qid = str(wd.get("qid") or wd.get("id") or "")
    wq = str(wiki.get("wikidata_id") or "")
    if not wiki.get("lead") or not qid:
        return {}
    if wq and wq != qid and not wiki.get("explicit_link"):
        return {}
    return wiki


def _clean_lead(text: str) -> str:
    paras = [" ".join(p.split()) for p in re.split(r"\n\s*\n|\n", str(text or "")) if p.strip()]
    lead = " ".join(paras)
    return lead[:LEAD_MAX_CHARS].rsplit(" ", 1)[0] if len(lead) > LEAD_MAX_CHARS else lead


def _default_get(throttle: list):
    import requests

    def get(url, *, params):
        for attempt in range(5):
            wait = 1.0 - (time.monotonic() - throttle[0])
            if wait > 0:
                time.sleep(wait)
            throttle[0] = time.monotonic()
            r = requests.get(url, params=params, timeout=40, headers={"User-Agent": UA})
            if r.status_code == 429 or r.status_code >= 500:
                ra = r.headers.get("Retry-After", "")
                time.sleep(float(ra) if ra.isdigit() else 30.0)
                continue
            r.raise_for_status()
            return r.json()
        r.raise_for_status()
        return r.json()
    return get


def fetch_leads(dirs: list[Path], *, force: bool = False, get=None,
                hints: dict[Path, str] | None = None) -> int:
    """Cache the English Wikipedia lead of each drug with a Wikidata item (matched by DrugBank
    id / ATC code by drug_about --fetch): item → enwiki sitelink → the article's plain-text
    lead. Batched (50 items, 20 articles a request). `hints` maps a folder to an article title
    the source itself links (T3DB's Wikipedia link, for a toxin whose Wikidata item — the
    ion — has no article); it is used only when the item has no sitelink. Returns how many
    drugs got a lead."""
    get = get or _default_get([0.0])
    hints = hints or {}
    todo: dict[str, list[Path]] = {}
    for d in dirs:
        qid = str(_load(Path(d) / "sources" / "wikidata.yaml").get("qid") or "")
        if not qid:
            continue
        if not force and wikipedia(d):
            continue
        todo.setdefault(qid, []).append(Path(d))
    qids = sorted(todo)
    title_of: dict[str, str] = {}
    for i in range(0, len(qids), 50):
        batch = qids[i:i + 50]
        data = get("https://www.wikidata.org/w/api.php", params={
            "action": "wbgetentities", "format": "json", "ids": "|".join(batch),
            "props": "sitelinks", "sitefilter": "enwiki"})
        for q, item in (data.get("entities") or {}).items():
            t = ((item.get("sitelinks") or {}).get("enwiki") or {}).get("title")
            if t:
                title_of[q] = t
    # article title → [(item, folder, taken from a source's own link)]
    want: dict[str, list[tuple[str, Path, bool]]] = {}
    for q, ds in todo.items():
        for d in ds:
            if q in title_of:
                want.setdefault(title_of[q], []).append((q, d, False))
            elif hints.get(d):
                want.setdefault(hints[d], []).append((q, d, True))
    n = 0
    titles = sorted(want)
    now = datetime.now(timezone.utc).isoformat(timespec="seconds")
    for i in range(0, len(titles), 20):
        batch = titles[i:i + 20]
        data = get("https://en.wikipedia.org/w/api.php", params={
            "action": "query", "format": "json", "formatversion": 2, "redirects": 1,
            "titles": "|".join(batch), "prop": "extracts|pageprops|revisions", "exintro": 1,
            "explaintext": 1, "exlimit": "max", "rvprop": "ids"})
        q_data = data.get("query") or {}
        redirect_to = {r.get("from"): r.get("to") for r in (q_data.get("redirects") or [])}
        norm = {r.get("from"): r.get("to") for r in (q_data.get("normalized") or [])}
        back = {}
        for t in batch:
            tt = norm.get(t, t)
            back[redirect_to.get(tt, tt)] = t
        for page in q_data.get("pages") or []:
            props = page.get("pageprops") or {}
            asked = back.get(page.get("title"))
            lead = _clean_lead(page.get("extract"))
            if (not asked or "missing" in page or page.get("ns") != 0
                    or "disambiguation" in props or not lead):
                continue
            rev = ((page.get("revisions") or [{}])[0]).get("revid")
            title = page.get("title")
            url = "https://en.wikipedia.org/wiki/" + title.replace(" ", "_")
            if isinstance(rev, int):
                url += f"?oldid={rev}"
            paras = [" ".join(x.split()) for x in str(page.get("extract") or "").split("\n")
                     if x.strip()]
            for q, d, hinted in want.get(asked, []):
                if not hinted and props.get("wikibase_item") and props["wikibase_item"] != q:
                    continue                               # the article is another item
                f = d / "sources" / WIKIPEDIA_FILE
                rec = {**_load(f), "title": title, "requested_title": asked,
                       "extract": paras[0] if paras else lead,      # first paragraph, as before
                       "lead": lead, "revision_id": rev, "url": url,
                       "wikidata_id": props.get("wikibase_item") or q,
                       "license": "CC BY-SA 4.0", "retrieved_at": now}
                if hinted:
                    rec["explicit_link"] = "t3db"
                f.parent.mkdir(parents=True, exist_ok=True)
                f.write_text(yaml.safe_dump(rec, allow_unicode=True, sort_keys=False),
                             encoding="utf-8")
                n += 1
    print(f"[about_facts] wikipedia lead: {n} of {sum(len(v) for v in todo.values())} drug(s) "
          f"({len(title_of)} of {len(qids)} items have an English article)", flush=True)
    return n


# ── the sheet ────────────────────────────────────────────────────────────────────────────

def sheet(d: Path) -> dict:
    """The new facts for drug_about.facts_for: only what exists; an empty dict says nothing."""
    from pharmacolib import tdm_list
    d = Path(d)
    out: dict = {}
    adm = drugbank_routes(d)
    if adm:
        out["administration"] = adm
    ab = oral_absorption(d)
    if ab:
        out["oral_absorption"] = ab
    mon = tdm_list.monitoring_fact(d)
    if mon:
        out["monitoring"] = mon
    w = wikipedia(d)
    if w:
        out["wikipedia_lead"] = w["lead"]
    return out


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0],
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    g = ap.add_mutually_exclusive_group(required=True)
    g.add_argument("--drug", action="append")
    g.add_argument("--source", help="a panel / group, or 'all'")
    ap.add_argument("--fetch-wikipedia", action="store_true")
    ap.add_argument("--force", action="store_true")
    ap.add_argument("--show", action="store_true")
    a = ap.parse_args(argv)
    from pharmacolib import drug_about
    dirs = drug_about._dirs(a)
    if a.fetch_wikipedia:
        fetch_leads(dirs, force=a.force)
    if a.show:
        for d in dirs:
            s = sheet(d)
            print(f"{d.name}: " + ", ".join(f"{k}={str(v)[:90]}" for k, v in s.items()))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
