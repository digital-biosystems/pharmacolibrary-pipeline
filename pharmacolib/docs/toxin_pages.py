"""Toxin category pages: the toxin analogue of the ATC class pages.

A toxin has no ATC code, so the site groups toxins in two levels built from T3DB's own data:

1. **Category** — T3DB's `categories` list, reduced to ONE primary category by the specificity
   order of `toxin_groups.CATEGORY_PRIORITY` (a pesticide that is also an industrial chemical
   and synthetic is a pesticide). The same buckets name the tg-* run groups, so a category page
   and a run group cover the same territory.
2. **Chemical class** — for an organic toxin the ClassyFire `class` of T3DB's taxonomy (e.g.
   "Organoheterocyclic compounds"), else its super class; for an inorganic toxin the element
   its name is built on ("Cadmium and its compounds"), since the element decides its kinetics;
   protein toxins as "Proteins and peptides", T3DB crystals (asbestos) as "Minerals and fibres".

Pages: `toxins/README.md` (every category with counts and its chemical classes) and
`toxins/<LABEL>.md` (one table per chemical class). Only toxins with a rendered page are listed
— 3,575 toxins are in the store, and a worklist of all of them is the run groups' job.
`.toxin_meta.json` in the docs directory keeps {slug: {category, label, chem_class}} for the
sidebar (docs/nav.py), which groups its toxin section the same way.
"""
from __future__ import annotations

import json
import os
import re
from contextlib import contextmanager
from pathlib import Path

import yaml

from pharmacolib import paths

META_FILE = ".toxin_meta.json"

# short label -> (page title, one-line description)
CATEGORY_TITLES: dict[str, tuple[str, str]] = {
    "PCB": ("Polychlorinated biphenyls", "PCB congeners: persistent industrial organochlorines."),
    "UREM": ("Uremic toxins", "Solutes retained in kidney failure."),
    "CIG": ("Cigarette toxins", "Constituents of tobacco smoke."),
    "BACT": ("Bacterial toxins", "Toxins made by bacteria."),
    "FUNG": ("Fungal toxins", "Mycotoxins and other fungal metabolites."),
    "PLANT": ("Plant toxins", "Toxins made by plants."),
    "ANIM": ("Animal toxins", "Venoms and other toxins made by animals."),
    "PROT": ("Protein toxins", "Toxic proteins and peptides."),
    "PEST": ("Pesticides", "Insecticides, herbicides, fungicides and rodenticides."),
    "FOOD": ("Food toxins", "Contaminants and natural toxicants in food."),
    "HOUS": ("Household toxins", "Chemicals people meet at home."),
    "AIR": ("Airborne pollutants", "Pollutants taken in with air."),
    "POLL": ("Pollutants", "Environmental pollutants of water, soil and food."),
    "IND": ("Industrial and workplace toxins", "Solvents, metals and process chemicals."),
    "DRUG": ("Drugs", "Medicines that T3DB also lists as toxins."),
    "NAT": ("Natural toxins", "Naturally occurring toxins without a more specific source."),
    "SYN": ("Synthetic toxins", "Synthetic chemicals without a more specific category."),
    "MISC": ("Unclassified", "Toxins T3DB gives no category."),
}


@contextmanager
def toxin_mode():
    """Resolve names in the toxin store for the duration (781 toxins share a drug's name)."""
    old = os.environ.get("PHARMACOLIB_TOXIN_MODE")
    os.environ["PHARMACOLIB_TOXIN_MODE"] = "1"
    try:
        yield
    finally:
        if old is None:
            os.environ.pop("PHARMACOLIB_TOXIN_MODE", None)
        else:
            os.environ["PHARMACOLIB_TOXIN_MODE"] = old


def _yaml(p: Path) -> dict:
    try:
        d = yaml.safe_load(p.read_text(encoding="utf-8")) if p.is_file() else {}
    except (OSError, yaml.YAMLError):
        d = {}
    return d if isinstance(d, dict) else {}


# Elements an inorganic toxin is grouped by, and the anion words that name one (ammonium
# dichromate is a chromium compound). Toxicology groups inorganic toxins by element: the
# element, not the counter-ion, decides the kinetics and the toxicity.
_ELEMENTS = {
    "aluminium", "aluminum", "antimony", "arsenic", "barium", "beryllium", "bismuth", "boron",
    "bromine", "cadmium", "caesium", "calcium", "cesium", "chlorine", "chromium", "cobalt",
    "copper", "fluorine", "gallium", "germanium", "gold", "indium", "iodine", "iron", "lead",
    "lithium", "magnesium", "manganese", "mercury", "molybdenum", "nickel", "osmium",
    "palladium", "phosphorus", "platinum", "plutonium", "polonium", "potassium", "radium",
    "radon", "rhodium", "selenium", "silver", "sodium", "strontium", "sulfur", "tellurium",
    "thallium", "thorium", "tin", "titanium", "tungsten", "uranium", "vanadium", "zinc",
    "zirconium",
}
_ANION_ELEMENT = {
    "chromate": "chromium", "dichromate": "chromium", "arsenate": "arsenic",
    "arsenite": "arsenic", "selenite": "selenium", "selenate": "selenium",
    "diuranate": "uranium", "uranate": "uranium", "uranyl": "uranium", "plumbate": "lead",
    "permanganate": "manganese", "vanadate": "vanadium", "thallous": "thallium",
    "mercuric": "mercury", "mercurous": "mercury", "cupric": "copper", "cuprous": "copper",
    "ferric": "iron", "ferrous": "iron", "stannous": "tin", "stannic": "tin",
    "plumbous": "lead", "cobaltous": "cobalt", "nickelous": "nickel",
}
_ALIAS = {"aluminum": "aluminium", "caesium": "cesium"}
_COUNTER_IONS = {"sodium", "potassium", "calcium", "magnesium", "lithium", "barium"}


def element_of(name: str) -> str | None:
    """The element an inorganic toxin's name is built on: the first word that is an element,
    else an anion word naming one (ammonium dichromate -> chromium)."""
    words = [w for w in re.split(r"[^a-z]+", str(name).lower()) if w]
    found: list[str] = []
    for w in words:
        if w in _ELEMENTS:
            found.append(_ALIAS.get(w, w))
        else:
            el = _ANION_ELEMENT.get(w) or next(
                (e for stem, e in _ANION_ELEMENT.items() if w.endswith(stem)), None)
            if el:
                found.append(el)
    # an alkali or alkaline-earth counter-ion gives way to the element it carries:
    # sodium selenite is a selenium compound, potassium dichromate a chromium one
    for el in found:
        if el not in _COUNTER_IONS:
            return el
    return found[0] if found else None


def chem_class(t3db: dict, manifest: dict) -> str:
    """The second grouping level of a toxin.

    Inorganic toxins (ClassyFire super class 'Inorganic compounds', or no taxonomy at all) by
    the element their name is built on — "Cadmium and its compounds"; organic toxins by their
    ClassyFire class (else super class); T3DB type Protein as "Proteins and peptides", Crystal
    as "Minerals and fibres"."""
    tax = t3db.get("taxonomy") if isinstance(t3db.get("taxonomy"), dict) else {}
    sup = str(tax.get("super_class") or "").strip()
    name = str(manifest.get("common_name") or t3db.get("common_name") or "")
    kind = str(manifest.get("type") or t3db.get("class") or "").lower()
    if kind == "protein":
        return "Proteins and peptides"
    if sup in ("", "Inorganic compounds") or sup.lower() == "not available":
        el = element_of(name)
        if el:
            return f"{el.capitalize()} and its compounds"
    for k in ("class", "super_class"):
        v = str(tax.get(k) or "").strip()
        if v and v.lower() not in ("not available", "none"):
            return v
    if kind == "crystal":
        return "Minerals and fibres"
    return "Unclassified"


def toxin_meta(toxin_dir: Path) -> dict:
    """{category, label, chem_class} of one toxin directory."""
    from pharmacolib.toxin_groups import primary_label
    m = _yaml(toxin_dir / "manifest.yaml")
    t = _yaml(toxin_dir / "sources" / "t3db.yaml")
    short = primary_label(m)
    return {"category": short, "label": CATEGORY_TITLES.get(short, (short, ""))[0],
            "chem_class": chem_class(t, m)}


def read_meta(docs_dir: Path) -> dict:
    try:
        d = json.loads((docs_dir / META_FILE).read_text(encoding="utf-8"))
        return d.get("toxins") or {}
    except (OSError, ValueError):
        return {}


def write_toxin_pages(docs_dir: Path, *, force: bool, written: list, skipped: list) -> int:
    """Write toxins/README.md and one page per populated category. Returns the page count."""
    from pharmacolib.docs.build_set import _write, _ts
    from pharmacolib.docs.ledger import kb_mtime, toxin_category_page
    from pharmacolib.docs.nav import read_index_store
    from pharmacolib.pk import report_extraction as rx

    entries = read_index_store(docs_dir)
    tox = {str(e.get("slug")): e for k, e in entries.items()
           if (str(k).startswith("toxin_") or str(e.get("dir", "")).startswith("toxin_"))
           and e.get("rendered", True) and e.get("slug")}
    if not tox:
        return 0
    slugs = sorted(tox)
    cache_path = docs_dir / ".toxin_rows.json"
    with toxin_mode():
        stamp = kb_mtime(slugs)
        cache: dict = {}
        if not force and cache_path.is_file():
            try:
                blob = json.loads(cache_path.read_text(encoding="utf-8"))
                if blob.get("kb_mtime") == stamp and set(blob.get("rows") or {}) == set(slugs):
                    cache = blob
            except (OSError, ValueError):
                cache = {}
        hit = bool(cache)
        if not hit:
            rows, meta = {}, {}
            for slug in slugs:
                d = paths.find_toxin_dir(slug)
                meta[slug] = toxin_meta(d) if d else {"category": "MISC", "label": "Unclassified",
                                                      "chem_class": "Unclassified"}
                try:
                    rows[slug] = rx.drug_row(slug)
                except Exception:
                    rows[slug] = None
            cache = {"kb_mtime": stamp, "rows": rows, "meta": meta}
            cache_path.write_text(json.dumps(cache, indent=1, sort_keys=True, default=str),
                                  encoding="utf-8")
    rows, meta = cache["rows"], cache["meta"]
    (docs_dir / META_FILE).write_text(json.dumps({"toxins": meta}, indent=1, sort_keys=True),
                                      encoding="utf-8")

    # category -> chemical class -> rows
    tree: dict[str, dict[str, list]] = {}
    for slug in slugs:
        r = rows.get(slug)
        if not r:
            continue
        m = meta.get(slug) or {}
        tree.setdefault(m.get("category", "MISC"), {}).setdefault(
            m.get("chem_class", "Unclassified"), []).append(r)

    out_dir = docs_dir / "toxins"
    order = [s for s in CATEGORY_TITLES if s in tree]
    index = ["# Toxins by category", "",
             "A toxin has no ATC code, so the site groups toxins by their T3DB category — one "
             "primary category per toxin, the most specific it carries (a pesticide that is "
             "also an industrial chemical is listed as a pesticide) — and, on each category "
             "page, by chemical class (ClassyFire, from T3DB's taxonomy). Only toxins with "
             "pipeline results are listed.", ""]
    n = 0
    for short in order:
        title, blurb = CATEGORY_TITLES[short]
        classes = sorted(tree[short].items(),
                         key=lambda kv: (kv[0] == "Unclassified", kv[0].lower()))
        classes = [(c, sorted(rs, key=lambda r: str(r.get("drug") or "").lower()))
                   for c, rs in classes]
        _write(out_dir / f"{short}.md",
               toxin_category_page(title, blurb, classes, docs_dir, entries=entries),
               force=force, written=written, skipped=skipped)
        n += 1
        total = sum(len(rs) for _, rs in classes)
        with_rec = sum(1 for slug in slugs if (meta.get(slug) or {}).get("category") == short
                       and sum((tox[slug].get("counts") or {}).values()))
        index.append(f"## [{title}](toxins/{short}.md)")
        index.append("")
        index.append(f"{blurb} {total} toxin{'s' if total != 1 else ''}"
                     + (f", {with_rec} with records." if with_rec else "."))
        index.append("")
        index += [f"- {c} — {len(rs)}" for c, rs in classes]
        index.append("")
    _write(out_dir / "README.md", "\n".join(index), force=force, written=written, skipped=skipped)
    print(f"{_ts()} docs_set: {n} toxin category page(s), {len(slugs)} toxin row(s) "
          f"{'from cache' if hit else 'built'}")
    return n
