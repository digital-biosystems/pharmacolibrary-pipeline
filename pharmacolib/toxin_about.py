"""toxin_about.py — the About section of a toxin page, from open identifiers and T3DB.

A toxin has no DrugBank entry, so the drug page's About (drug_about's summary, else DrugBank or
wiki prose) had nothing to show. A toxin's T3DB record carries the identifiers that name it
elsewhere, and its own short toxicology fields:

  * Wikidata (CC0) is matched by identifier, never by name: InChIKey (P235), then PubChem CID
    (P662), CAS number (P231), ChEBI id (P683). The match is cached in sources/wikidata.yaml,
    and inputs.wiki_about.enrich then caches the item's description and its English Wikipedia
    article's introduction (CC BY-SA 4.0) in sources/wikipedia.yaml — the same caches and
    checks the drug pages use.
  * T3DB (sources/t3db.yaml, free for non-commercial use with attribution): categories, route
    of exposure, sources and uses, mechanism of toxicity, health effects, lethal dose,
    carcinogenicity, ATSDR minimal risk levels, acute toxicity, treatment and the body fluids
    the compound is detected in (what a blood or urine test can measure) — short, attributed,
    with T3DB's reference markers ("(L177, L178)") removed. The first sentences only of the
    long prose fields.

The docs build reads only the caches, so it stays offline and deterministic:

    python -m pharmacolib.toxin_about --fetch --source tn1     # Wikidata + Wikipedia
    python -m pharmacolib.toxin_about --fetch --rendered ../pharmacolibrary-docs
    python -m pharmacolib.toxin_about --show --toxin 2378_tetrachlorodibenzo_p_dioxin
"""
from __future__ import annotations

import argparse
import html
import re
from datetime import datetime, timezone
from pathlib import Path

import yaml

from pharmacolib import paths

T3DB_URL = "http://www.t3db.ca/toxins/{id}"
# (manifest key, Wikidata property, label); the first that matches wins
_ID_PROPS = (("inchikey", "P235", "InChIKey"), ("pubchem_compound_id", "P662", "PubChem CID"),
             ("cas_registry_number", "P231", "CAS number"), ("chebi_id", "P683", "ChEBI id"))
_REF = re.compile(r"\s*\((?:\s*[A-Z]{1,2}\d+\s*,?)+\)")       # T3DB reference markers


def _load(p: Path) -> dict:
    try:
        d = yaml.safe_load(p.read_text(encoding="utf-8")) if p.is_file() else {}
    except (OSError, yaml.YAMLError):
        d = {}
    return d if isinstance(d, dict) else {}


def _id_value(key: str, v) -> str:
    s = str(v or "").strip()
    if key == "inchikey":
        s = s.removeprefix("InChIKey=")
    if key == "chebi_id":
        s = s.removeprefix("CHEBI:")
    return s if s and s.lower() not in ("none", "not available") else ""


def match_wikidata(dirs: list[Path], *, force: bool = False, batch: int = 150) -> dict[Path, str]:
    """{toxin dir: QID} for the toxins Wikidata knows by one of their identifiers; writes the
    match to sources/wikidata.yaml (qid null when nothing matched, so it is not asked again)."""
    from pharmacolib.drug_about import _sparql, _qid
    todo = [d for d in dirs if force or not _load(d / "sources" / "wikidata.yaml").get("matched_by")]
    man = {d: _load(d / "manifest.yaml") for d in todo}
    found: dict[Path, tuple[str, str]] = {}
    for key, prop, _ in _ID_PROPS:
        want: dict[str, Path] = {}
        for d, m in man.items():
            v = _id_value(key, m.get(key))
            if d not in found and v:
                want.setdefault(v, d)
        keys = sorted(want)
        for i in range(0, len(keys), batch):
            vals = " ".join(f'"{k}"' for k in keys[i:i + batch])
            for r in _sparql(f"SELECT ?item ?v WHERE {{ VALUES ?v {{ {vals} }} ?item wdt:{prop} ?v . }}"):
                d = want.get(r["v"]["value"])
                if d is not None and d not in found:
                    found[d] = (_qid(r["item"]["value"]), key)
    now = datetime.now(timezone.utc).isoformat(timespec="seconds")
    for d in todo:
        q, how = found.get(d, (None, "none"))
        f = d / "sources" / "wikidata.yaml"
        prev = _load(f)
        entry = prev if (q and str(prev.get("qid") or prev.get("id") or "") == q) else {}
        entry.update({"qid": q, "id": q, "matched_by": how, "matched_at": now})
        if q:
            entry["url"] = f"https://www.wikidata.org/wiki/{q}"
        f.parent.mkdir(parents=True, exist_ok=True)
        f.write_text(yaml.safe_dump(entry, allow_unicode=True, sort_keys=False), encoding="utf-8")
    print(f"[toxin_about] wikidata: {len(found)}/{len(todo)} toxin(s) matched "
          + ", ".join(f"{sum(1 for v in found.values() if v[1] == k)} by {lab}"
                      for k, _, lab in _ID_PROPS), flush=True)
    return {d: q for d, (q, _) in found.items()}


def about_facts_title(link: str) -> str:
    """The English Wikipedia article title in T3DB's own link ('http://en.wikipedia.org/wiki/Lead'),
    else ''. Only that host; nothing is guessed from the toxin's name."""
    from pharmacolib.inputs.wiki_about import wikipedia_title
    return wikipedia_title(re.sub(r"^http://", "https://", link.strip()))


def fetch(dirs: list[Path], *, force: bool = False) -> int:
    """Match Wikidata, then cache each matched item's description and Wikipedia intro."""
    from pharmacolib.inputs.wiki_about import enrich
    import time
    import requests
    matched = match_wikidata(dirs, force=force)
    last = [0.0]

    def get(url, *, params):
        # Wikidata and Wikipedia answer a burst of hundreds of requests with 429: one request
        # per second, and a 429/5xx waits out Retry-After (else 30 s) up to four times
        for attempt in range(5):
            wait = 1.0 - (time.monotonic() - last[0])
            if wait > 0:
                time.sleep(wait)
            last[0] = time.monotonic()
            r = requests.get(url, params=params, timeout=30, headers={
                "User-Agent": "Pharmacolibrary/1.0 (https://github.com/digital-biosystems/pharmacolibrary-pipeline)"})
            if r.status_code == 429 or r.status_code >= 500:
                ra = r.headers.get("Retry-After", "")
                time.sleep(float(ra) if ra.isdigit() else 30.0)
                continue
            r.raise_for_status()
            return r.json()
        r.raise_for_status()
        return r.json()

    n = 0
    for d in dirs:
        if not _load(d / "sources" / "wikidata.yaml").get("qid"):
            continue
        try:
            n += bool(enrich(d, force=force, get=get))
        except Exception as e:                                      # noqa: BLE001
            print(f"[toxin_about]   {d.name}: wiki cache skipped ({e})", flush=True)
    # the English article's lead through the matched Wikidata item (about_facts) — the first
    # paragraph becomes the intro, so a toxin whose explicit-reference lookup found nothing
    # is no longer left with Wikidata's one-word description
    from pharmacolib import about_facts
    hints = {}
    for d in dirs:
        link = str(_load(d / "sources" / "t3db.yaml").get("wikipidia") or "")     # T3DB's spelling
        t = about_facts_title(link)
        if t:
            hints[d] = t
    n += about_facts.fetch_leads([d for d in dirs if _load(d / "sources" / "wikidata.yaml").get("qid")],
                                 force=force, get=get, hints=hints)
    print(f"[toxin_about] {len(matched)} matched, {n} wiki cache(s) written", flush=True)
    return n


# ── rendering ────────────────────────────────────────────────────────────────────────────

def _clean(v) -> str:
    s = _REF.sub("", str(v or "")).replace("\r", "")
    return re.sub(r"[ \t]+", " ", s).strip()


def _sentences(v, n: int) -> str:
    s = re.sub(r"\s+", " ", _clean(v))
    parts = re.split(r"(?<=[A-Za-z0-9\)%][.!?])\s+(?=[A-Z])", s)
    out = " ".join(parts[:n]).strip()
    return out + (" …" if len(parts) > n else "")


def _lines(v) -> list[str]:
    return [x.strip(" ;") for x in re.split(r"\n\s*\n|\s*;\s*(?=[A-Z])", _clean(v)) if x.strip(" ;")]


def _iarc(s: str) -> str:
    """T3DB states the IARC classification as '1, carcinogenic to humans.'"""
    m = re.match(r"^(1|2A|2B|3|4)\s*,\s*(.+)$", s)
    return f"IARC group {m.group(1)}, {m.group(2)}" if m else s


def _route(v) -> str:
    parts = [p.strip() for p in re.split(r"\s*;\s*", _clean(v)) if p.strip()]
    return ", ".join(dict.fromkeys(p[:1].lower() + p[1:] for p in parts))


def _fluids(v) -> str:
    """T3DB's biofluid list ("['Blood', 'Urine']") as 'blood, urine'; locations that are not
    body fluids a test can take are left out."""
    import ast
    try:
        items = ast.literal_eval(v) if isinstance(v, str) else list(v or [])
    except (ValueError, SyntaxError):
        items = [x for x in re.split(r"[;,]", str(v or "")) if x.strip()]
    out = []
    for x in items:
        x = re.sub(r"\s*\(.*?\)", "", str(x)).strip().lower()
        if x and x not in out:
            out.append(x)
    return ", ".join(out)


def facts(d: Path) -> list[tuple[str, str]]:
    """(label, text) rows from T3DB, in reading order; empty fields left out."""
    t = _load(d / "sources" / "t3db.yaml")
    m = _load(d / "manifest.yaml")
    cats = m.get("categories") or t.get("categories") or []
    if isinstance(cats, str):
        cats = [cats]
    rows = [("Category", ", ".join(str(c) for c in cats)),
            ("Route of exposure", _route(t.get("route_of_exposure"))),
            ("Sources and uses", _sentences(t.get("use_source"), 2)),
            ("Mechanism of toxicity", _sentences(t.get("mechanism_of_toxicity"), 2)),
            ("Health effects", _sentences(t.get("health_effects"), 2)),
            ("Lethal dose", _sentences(t.get("lethaldose"), 1)),
            ("Carcinogenicity", _iarc(_sentences(t.get("carcinogenicity"), 1))),
            ("Minimal risk levels (ATSDR)", "; ".join(_lines(t.get("min_risk_level"))[:4])),
            ("Acute toxicity", "; ".join(_lines(t.get("toxicity"))[:3])),
            ("Treatment", _sentences(t.get("treatment"), 1)),
            ("Detected in", _fluids(t.get("biofluid_locations")))]
    bad = ("not available", "none", "no indication of carcinogenicity to humans (not listed by iarc).")
    return [(k, v) for k, v in rows if v and v.strip().lower() not in bad]


def _trim_intro(text: str, sentences: int = 3, words: int = 90) -> str:
    """The first few sentences of an encyclopedia paragraph, so the About stays short."""
    parts = re.split(r"(?<=[a-z0-9\)%][.!?])\s+(?=[A-Z])", " ".join(str(text or "").split()))
    out: list[str] = []
    for part in parts[:sentences]:
        if out and sum(len(x.split()) for x in out) + len(part.split()) > words:
            break
        out.append(part)
    return " ".join(out)


def _intro(d: Path) -> tuple[str, str]:
    """(paragraph, attribution html) from the cached Wikipedia intro, else the Wikidata
    description, else T3DB's own description."""
    from pharmacolib.inputs.wiki_about import (
        first_paragraph, matched_sources, references, wikipedia_url)
    src = d / "sources"
    wiki, data = _load(src / "wikipedia.yaml"), _load(src / "wikidata.yaml")
    title, entity = references({}, {}, wiki, data)
    wm, dm = matched_sources(title, entity, wiki, data)
    wm = wm or bool(wiki.get("explicit_link") and first_paragraph(wiki.get("extract")))
    if wm and first_paragraph(wiki.get("extract")):
        url = wikipedia_url(title if not wiki.get("title") else wiki["title"], wiki.get("revision_id"))
        return (_trim_intro(first_paragraph(wiki["extract"])),
                f'<a href="{html.escape(url, quote=True)}">Wikipedia</a> · '
                '<a href="https://creativecommons.org/licenses/by-sa/4.0/">CC BY-SA 4.0</a>')
    if dm and first_paragraph(data.get("description")):
        desc = first_paragraph(data["description"])
        return (desc[:1].upper() + desc[1:] + ("" if desc.endswith(".") else "."),
                f'<a href="https://www.wikidata.org/wiki/{entity}">Wikidata {entity}</a> · '
                '<a href="https://creativecommons.org/publicdomain/zero/1.0/">CC0</a>')
    t = _load(src / "t3db.yaml")
    if t.get("description"):
        return _sentences(t["description"], 3), ""
    return "", ""


def markdown(d: Path) -> str:
    """The toxin page's About section body (markdown + small HTML), or '' with nothing to say."""
    d = Path(d)
    para, attr = _intro(d)
    rows = facts(d)
    if not para and not rows:
        return ""
    m = _load(d / "manifest.yaml")
    tid = str(m.get("t3db_id") or m.get("accession") or "")
    t3 = (f'<a href="{T3DB_URL.format(id=tid)}">T3DB {html.escape(tid)}</a>' if tid else "T3DB")
    L: list[str] = []
    if para:
        L += [para, ""]
        if attr:
            L += [f"<p><small>Source: {attr}</small></p>", ""]
    for k, v in rows:
        L.append(f"- **{k}:** {v}")
    if rows:
        L += ["", f"<p><small>Toxicology facts: {t3} (free for non-commercial use with "
                  f"attribution), quoted in part; reference markers removed"
              + ("" if attr else "; the description above is T3DB's too") + ".</small></p>"]
    wd = _load(d / "sources" / "wikidata.yaml")
    ids = []
    if wd.get("qid") and "Wikidata" not in attr:
        ids.append(f'<a href="https://www.wikidata.org/wiki/{wd["qid"]}">Wikidata {wd["qid"]}</a>')
    if m.get("cas_registry_number"):
        ids.append(f"CAS {html.escape(str(m['cas_registry_number']))}")
    if m.get("chebi_id"):
        c = str(m["chebi_id"]).removeprefix("CHEBI:")
        ids.append(f'<a href="https://www.ebi.ac.uk/chebi/searchId.do?chebiId=CHEBI:{c}">ChEBI {c}</a>')
    if ids:
        L += ["", f"<p><small>Also: {' · '.join(ids)}</small></p>"]
    return "\n".join(L) + "\n"


def _dirs(args) -> list[Path]:
    from pharmacolib.docs.toxin_pages import toxin_mode
    if args.toxin:
        d = paths.find_toxin_dir(args.toxin)
        return [d] if d.is_dir() else []
    if args.rendered:
        from pharmacolib.docs.nav import read_index_store
        e = read_index_store(Path(args.rendered))
        slugs = sorted({str(v.get("slug")) for k, v in e.items()
                        if str(k).startswith("toxin_") or str(v.get("dir", "")).startswith("toxin_")})
        return [d for d in (paths.find_toxin_dir(s) for s in slugs) if d.is_dir()]
    with toxin_mode():
        return list(paths.resolve_source_dirs(args.source))


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--fetch", action="store_true", help="match Wikidata and cache wiki intros")
    ap.add_argument("--show", action="store_true", help="print the About section")
    ap.add_argument("--toxin", help="one toxin")
    ap.add_argument("--source", default="tn1", help="a toxin panel or tg-* group")
    ap.add_argument("--rendered", metavar="DOCS_DIR", help="every toxin with a page on that site")
    ap.add_argument("--force", action="store_true")
    a = ap.parse_args(argv)
    dirs = _dirs(a)
    if a.fetch:
        fetch(dirs, force=a.force)
    if a.show:
        for d in dirs:
            print(f"## {d.name}\n\n{markdown(d)}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
