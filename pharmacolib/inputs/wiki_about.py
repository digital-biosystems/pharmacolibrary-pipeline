"""Cache explicitly linked Wikipedia/Wikidata introductions for offline docs builds.

No name search: identifiers must come from the drug's manifest or DrugBank source.
Usage: python -m pharmacolib.inputs.wiki_about arketamine
       python -m pharmacolib.inputs.wiki_about --non-atc
"""
from __future__ import annotations

import argparse
from datetime import datetime, timezone
from html.parser import HTMLParser
from pathlib import Path
import re
from urllib.parse import quote, unquote, urlparse

import yaml

from pharmacolib import paths


def load_source(path: Path) -> dict:
    try:
        value = yaml.safe_load(path.read_text(encoding="utf-8"))
        return value if isinstance(value, dict) else {}
    except (OSError, ValueError, yaml.YAMLError):
        return {}


def wikipedia_title(value) -> str:
    """An explicit English article title or URL, never a guessed generic name."""
    if not isinstance(value, str):
        return ""
    value = value.strip()
    if "://" in value:
        try:
            url = urlparse(value)
        except ValueError:
            return ""
        if url.scheme != "https" or url.netloc != "en.wikipedia.org" or not url.path.startswith("/wiki/"):
            return ""
        value = unquote(url.path[6:])
    if not value or ":" in value or any(ord(c) < 32 for c in value):
        return ""
    return value.replace("_", " ")


def wikidata_id(value) -> str:
    if not isinstance(value, str):
        return ""
    value = value.strip()
    if value.startswith("https://www.wikidata.org/wiki/"):
        value = value.removeprefix("https://www.wikidata.org/wiki/")
    return value if re.fullmatch(r"Q[1-9][0-9]*", value) else ""


def references(manifest: dict, drugbank: dict, wikipedia: dict, wikidata: dict) -> tuple[str, str]:
    title, entity = "", ""
    for source in (manifest, drugbank):
        ids = source.get("external_ids")
        ids = ids if isinstance(ids, dict) else {}
        title = title or wikipedia_title(source.get("wikipedia") or ids.get("wikipedia"))
        entity = entity or wikidata_id(source.get("wikidata_id") or source.get("wikidata")
                                       or ids.get("wikidata_id") or ids.get("wikidata"))
    title = title or wikipedia_title(wikipedia.get("title") or wikipedia.get("url"))
    entity = entity or wikidata_id(wikidata.get("id") or wikidata.get("qid") or wikidata.get("url") or wikipedia.get("wikidata_id"))
    title = title or wikipedia_title(wikidata.get("wikipedia_title"))
    return title, entity


def matched_sources(title: str, entity: str, wikipedia: dict, wikidata: dict) -> tuple[bool, bool]:
    """A stale cache must not lend another drug's prose or revision to these links."""
    titles = [wikipedia_title(wikipedia.get(key)).casefold() for key in ("title", "requested_title")]
    wiki_matches = bool(title and title.casefold() in titles)
    data_matches = bool(entity and wikidata_id(wikidata.get("id") or wikidata.get("qid") or wikidata.get("url")) == entity)
    if wiki_matches and entity and wikipedia.get("wikidata_id") and wikidata_id(wikipedia["wikidata_id"]) != entity:
        wiki_matches = False
    return wiki_matches, data_matches


def wikipedia_url(title: str, revision=None) -> str:
    url = "https://en.wikipedia.org/wiki/" + quote(title.replace(" ", "_"), safe="")
    if isinstance(revision, int) and not isinstance(revision, bool) and revision > 0:
        url += "?oldid=" + str(revision)
    return url


def first_paragraph(value) -> str:
    if not isinstance(value, str):
        return ""
    paragraphs = re.split(r"\n\s*\n", value.replace("\r\n", "\n").replace("\r", "\n").strip())
    return " ".join(paragraphs[0].split()) if paragraphs else ""


def wikipedia_intro(value) -> str:
    """Preserve actual paragraph boundaries: MediaWiki plaintext uses single newlines."""
    if not isinstance(value, str):
        return ""
    if not re.search(r"<p\b", value, re.I):
        return first_paragraph(value)

    class Paragraphs(HTMLParser):
        def __init__(self):
            super().__init__(convert_charrefs=True)
            self.current = None
            self.paragraphs = []

        def handle_starttag(self, tag, attrs):
            if tag == "p":
                self.current = []
            elif tag == "br" and self.current is not None:
                self.current.append(" ")

        def handle_data(self, text):
            if self.current is not None:
                self.current.append(text)

        def handle_endtag(self, tag):
            if tag == "p" and self.current is not None:
                text = " ".join("".join(self.current).split())
                if text:
                    self.paragraphs.append(text)
                self.current = None

    parser = Paragraphs()
    parser.feed(value)
    return parser.paragraphs[0] if parser.paragraphs else ""


def fetch_wikipedia(title: str, get) -> dict:
    data = get("https://en.wikipedia.org/w/api.php", params={
        "action": "query", "format": "json", "formatversion": 2, "redirects": 1,
        "titles": title, "prop": "extracts|pageprops|revisions", "exintro": 1,
        "rvprop": "ids",
    })
    pages = data.get("query", {}).get("pages", [])
    if len(pages) != 1:
        raise ValueError("Wikipedia did not return a unique article")
    page = pages[0]
    props = page.get("pageprops") or {}
    if "missing" in page or page.get("ns") != 0 or "disambiguation" in props:
        raise ValueError("Wikipedia reference is missing or is not a specific article")
    title = wikipedia_title(page.get("title"))
    extract = wikipedia_intro(page.get("extract"))
    if not title or not extract:
        raise ValueError("Wikipedia article has no introductory paragraph")
    revisions = page.get("revisions") or [{}]
    revision = revisions[0].get("revid")
    return {"title": title, "extract": extract, "revision_id": revision,
            "url": wikipedia_url(title, revision), "wikidata_id": wikidata_id(props.get("wikibase_item")),
            "license": "CC BY-SA 4.0", "retrieved_at": datetime.now(timezone.utc).isoformat(timespec="seconds")}


def fetch_wikidata(entity: str, get) -> dict:
    data = get("https://www.wikidata.org/w/api.php", params={
        "action": "wbgetentities", "format": "json", "ids": entity,
        "props": "descriptions|sitelinks", "languages": "en", "sitefilter": "enwiki",
    })
    item = data.get("entities", {}).get(entity, {})
    if not item or "missing" in item or item.get("id") != entity:
        raise ValueError("Wikidata entity is missing")
    return {"id": entity, "qid": entity, "url": "https://www.wikidata.org/wiki/" + entity,
            "description": item.get("descriptions", {}).get("en", {}).get("value", ""),
            "wikipedia_title": item.get("sitelinks", {}).get("enwiki", {}).get("title", ""),
            "license": "CC0", "retrieved_at": datetime.now(timezone.utc).isoformat(timespec="seconds")}


def enrich(drug_dir: Path, *, force: bool = False, get=None) -> bool:
    """Populate fallback caches only; never change a manifest or DrugBank data."""
    manifest = load_source(drug_dir / "manifest.yaml")
    source = drug_dir / "sources"
    drugbank = load_source(source / "drugbank.yaml")
    if any(str(drugbank.get(key) or "").strip() for key in ("description", "indication")):
        return False
    wiki = load_source(source / "wikipedia.yaml")
    data = load_source(source / "wikidata.yaml")
    title, entity = references(manifest, drugbank, wiki, data)
    if not title and not entity:
        return False
    wiki_matches, data_matches = matched_sources(title, entity, wiki, data)
    if not force and ((wiki_matches and first_paragraph(wiki.get("extract")))
                      or (data_matches and first_paragraph(data.get("description")))):
        return False
    if get is None:
        import requests

        def get(url, *, params):
            response = requests.get(url, params=params, timeout=30, headers={
                "User-Agent": "Pharmacolibrary/1.0 (https://github.com/digital-biosystems/pharmacolibrary-pipeline)",
            })
            response.raise_for_status()
            return response.json()

    updates = {}
    if entity:
        try:
            data = fetch_wikidata(entity, get)
            updates["wikidata"] = data
            title = title or wikipedia_title(data.get("wikipedia_title"))
        except (ValueError, OSError) as error:
            if not title:
                raise
            print(f"{drug_dir.name}: Wikidata unavailable ({error}); trying linked Wikipedia article")
    if title:
        try:
            wiki = fetch_wikipedia(title, get)
            wiki["requested_title"] = title
            updates["wikipedia"] = wiki
        except (ValueError, OSError) as error:
            if not (matched_sources(title, entity, wiki, data)[1] and first_paragraph(data.get("description"))):
                raise
            print(f"{drug_dir.name}: Wikipedia unavailable ({error}); using Wikidata description")
        if "wikipedia" in updates and wiki.get("wikidata_id") and entity and wiki["wikidata_id"] != entity:
            raise ValueError("Wikipedia and Wikidata identifiers disagree; refusing to cache")
    source.mkdir(parents=True, exist_ok=True)
    for name, value in updates.items():
        if name == "wikidata":
            # The summary pipeline shares this cache: retain its structured facts for the
            # same entity, but never carry facts across an explicitly changed identity.
            previous = load_source(source / "wikidata.yaml")
            previous_id = wikidata_id(previous.get("id") or previous.get("qid") or previous.get("url"))
            if previous_id == value["id"]:
                value = {**previous, **value}
        (source / f"{name}.yaml").write_text(yaml.safe_dump(value, allow_unicode=True, sort_keys=False), encoding="utf-8")
    return bool(updates)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    group = parser.add_mutually_exclusive_group(required=True)
    group.add_argument("drug", nargs="?")
    group.add_argument("--non-atc", action="store_true", help="enrich drug manifests without ATC codes")
    parser.add_argument("--force", action="store_true", help="refresh existing fallback caches")
    args = parser.parse_args()
    drugs = [d for d in paths.iter_drug_dirs() if not any(load_source(d / "manifest.yaml").get("atc_codes") or [])] \
        if args.non_atc else [paths.find_drug_dir(args.drug)]
    failures = 0
    for drug in drugs:
        try:
            if not drug.is_dir():
                raise ValueError("drug is not present in the connected knowledgebase")
            print(f"{drug.name}: {'cached' if enrich(drug, force=args.force) else 'unchanged (existing prose/cache or no explicit wiki reference)'}")
        except Exception as error:
            failures += 1
            print(f"{drug.name}: ERROR {error}")
    if failures:
        raise SystemExit(1)


if __name__ == "__main__":
    main()
