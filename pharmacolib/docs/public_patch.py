"""docs/public_patch.py — remove what the public build may not publish from a site, in place.

A full public build (pharmacolib.publish_profile) leaves this content out from the start. A site
that was built before the profile existed, or that holds a release that must not be rebuilt,
is patched instead: only the content that must go is changed, everything else stays byte for
byte. It is safe to run again; a second run changes nothing.

  data/adme-<hash>.sqlite       delete the DrugBank actor rows and the DrugBank ADME-text rows,
                                DrugBank product names among the synonyms, and the drugs left
                                with nothing to show; new hashed name, adme-latest.json and
                                demo-sites.json (the home page anatomogram) updated
  data/knowledge-<hash>.sqlite  delete the DrugBank passages and the abstracts whose licence does
                                not allow republishing; full-text index rebuilt; new hashed
                                name, split in parts above GitHub's file limit,
                                knowledge-latest.json updated
  data/pharmacolibrary-*.sqlite delete DrugBank product names (brands that are not EMA medicine
                                names) from drug_alias; latest.json updated
  drug pages (README.md)        the '- **groups:**' line goes; an About section that holds
                                DrugBank prose or a sentence written from DrugBank facts, and an
                                ADME-sites section with DrugBank rows, are re-rendered by the
                                public generator (docs.build)
  ledger, ATC and toxin pages   the badges written from DrugBank's groups go ('withdrawn
                                (DrugBank)', 'investigational', 'illicit')

    python -m pharmacolib.docs.public_patch [--docs-dir DIR] [--dry-run]
    python -m pharmacolib.docs.public_patch --modelica ../Pharmacolibrary [--dry-run]

The second form patches the Modelica library: each drug's About block that was written partly
from DrugBank's routes and dosage forms gets its public version (drug_about.published_about).

It ends with docs.public_check, and exits 1 when that still finds something.
"""
from __future__ import annotations

import argparse
import hashlib
import json
import os
import re
import sqlite3
import tempfile
from pathlib import Path

from pharmacolib import publish_profile as pp

PART_BYTES = 49_000_000          # the size of the published parts (GitHub refuses files > 100 MB)
SPLIT_ABOVE = 95_000_000

_GROUPS_LINE = re.compile(r"^- \*\*groups:\*\*.*\n", re.M)
_CHIPS = re.compile(r' ?<span class="chip (?:bad|mut)">(?:withdrawn \(DrugBank\)|investigational|'
                    r'illicit)</span>')
_ABOUT_DRUGBANK = ("DrugBank's routes and dosage forms",
                   '<a href="https://creativecommons.org/licenses/by-nc/4.0/">CC BY-NC 4.0</a>'
                   '</small></p>',
                   # the footer local builds write since 2026-12-19
                   '<a href="https://go.drugbank.com/releases/latest">DrugBank licence</a>, not for '
                   'redistribution')
_SITES_DRUGBANK = ("| DrugBank actor |", "| DrugBank ADME |",
                   "Tissue mappings from DrugBank molecular actors")


# ── databases ──────────────────────────────────────────────────────────────────────────────

def _read_pointer(data: Path, pointer: str) -> dict | None:
    f = data / pointer
    return json.loads(f.read_text(encoding="utf-8")) if f.is_file() else None


def _assemble(data: Path, meta: dict) -> Path:
    """A private working copy of the database a pointer names (parts joined)."""
    tmp = Path(tempfile.mkdtemp()) / meta["file"]
    with open(tmp, "wb") as out:
        for part in meta.get("parts") or [meta["file"]]:
            out.write((data / part).read_bytes())
    return tmp


def _vacuum(path: Path) -> None:
    c = sqlite3.connect(path)
    c.execute("VACUUM")
    c.close()


def _publish(data: Path, work: Path, prefix: str, meta: dict, counts: dict,
             pointer: str, *, dry_run: bool) -> str:
    """Write the patched database under its content hash, split when large, remove the old
    copies and update the pointer. Returns the new file name."""
    raw = work.read_bytes()
    name = f"{prefix}-{hashlib.sha256(raw).hexdigest()[:10]}.sqlite"
    if name == meta["file"]:
        return name
    if dry_run:
        return name
    old = [meta["file"]] + list(meta.get("parts") or [])
    parts = []
    if len(raw) > SPLIT_ABOVE:
        for i in range(0, len(raw), PART_BYTES):
            p = f"{name}.{i // PART_BYTES + 1:03d}"
            (data / p).write_bytes(raw[i:i + PART_BYTES])
            parts.append(p)
    else:
        (data / name).write_bytes(raw)
    for f in old:
        if f not in parts and f != name and (data / f).is_file():
            (data / f).unlink()
    new = {"file": name}
    if parts:
        new["parts"] = parts
    new["bytes"] = len(raw)
    new.update({k: v for k, v in meta.items() if k not in ("file", "parts", "bytes")})
    new.update(counts)
    (data / pointer).write_text(json.dumps(new, indent=2) + "\n", encoding="utf-8")
    return name


def _ema_brand_filter(slugs) -> dict[str, set[str]]:
    """{slug: brands this build may publish}, from the KB manifests (sqlite._published_brands)."""
    from pharmacolib import paths
    from pharmacolib.export import sqlite as sx
    out = {}
    for slug in slugs:
        name = slug[len("drug_"):] if slug.startswith("drug_") else slug
        d = paths.find_drug_dir(name)
        if d is None:
            out[slug] = set()
            continue
        out[slug] = {str(b).strip().lower() for b in sx._published_brands(paths.load_manifest(d) or {}, d)}
    return out


def patch_adme(data: Path, *, dry_run: bool = False) -> dict:
    meta = _read_pointer(data, "adme-latest.json")
    if not meta:
        return {}
    work = _assemble(data, meta)
    c = sqlite3.connect(work)
    st = {"actors_removed": c.execute("DELETE FROM adme_actor WHERE evidence = 'drugbank_actor'").rowcount,
          "text_removed": c.execute("DELETE FROM adme_text").rowcount}
    # synonyms: the picker took the manifest's synonyms and brands; DrugBank's product names go
    from pharmacolib import paths
    from pharmacolib.export import sqlite as sx
    drop = []
    for slug, alias in c.execute("SELECT drug_slug, name FROM adme_synonym").fetchall():
        d = paths.find_drug_dir(slug)
        m = paths.load_manifest(d) if d else {}
        syns = {str(x).strip() for x in (m or {}).get("synonyms") or []}
        if alias in syns:
            continue
        ema = {str(b).strip() for b in sx._published_brands(m or {}, d)} if d else set()
        if alias not in ema:
            drop.append((slug, alias))
    c.executemany("DELETE FROM adme_synonym WHERE drug_slug = ? AND name = ?", drop)
    st["synonyms_removed"] = len(drop)
    # a drug with no actor, no record and no guideline left cannot put a cell on the map
    st["drugs_removed"] = c.execute(
        "DELETE FROM adme_drug WHERE has_records = 0 "
        "AND slug NOT IN (SELECT drug_slug FROM adme_actor) "
        "AND slug NOT IN (SELECT drug_slug FROM adme_pgx_guideline)").rowcount
    c.execute("DELETE FROM adme_synonym WHERE drug_slug NOT IN (SELECT slug FROM adme_drug)")
    counts = {"drugs": c.execute("SELECT count(*) FROM adme_drug").fetchone()[0],
              "actors": c.execute("SELECT count(*) FROM adme_actor").fetchone()[0],
              "text_sites": 0}
    c.commit()
    c.close()
    if not any(st.values()):
        st["file"] = meta["file"]                 # already clean: leave the published bytes
        return st
    _vacuum(work)
    st["file"] = _publish(data, work, "adme", meta, counts, "adme-latest.json", dry_run=dry_run)
    return st


def add_open_actors(data: Path, *, dry_run: bool = False) -> dict:
    """Put the open sources' actor rows (open_actors: FDA, ChEMBL) into a site's ADME database
    WITHOUT changing which drugs it holds. For a release site, whose pages come from an
    earlier state of the KB: a drug the release does not list stays out."""
    from pharmacolib import open_actors
    meta = _read_pointer(data, "adme-latest.json")
    if not meta:
        return {}
    work = _assemble(data, meta)
    c = sqlite3.connect(work)
    known = {slug for (slug,) in c.execute("SELECT slug FROM adme_drug")}
    have = {(slug, gene, ev) for slug, gene, ev in
            c.execute("SELECT drug_slug, gene, evidence FROM adme_actor")}
    rows = []
    for slug, actors in sorted(open_actors.published().items()):
        if slug not in known:
            continue
        for gene, uniprot, kind, role, ev, source, url in actors:
            if (slug, gene, ev) in have:
                continue
            rows.append((slug, gene, uniprot, kind, role, ev, source, None, None, url))
    st = {"added": len(rows), "drugs": len({r[0] for r in rows}), "skipped_unknown_drug":
          len({k for k in open_actors.published() if k not in known})}
    if not rows:
        c.close()
        st["file"] = meta["file"]
        return st
    c.executemany("INSERT INTO adme_actor VALUES (?,?,?,?,?,?,?,?,?,?)", rows)
    counts = {"drugs": c.execute("SELECT count(*) FROM adme_drug").fetchone()[0],
              "actors": c.execute("SELECT count(*) FROM adme_actor").fetchone()[0]}
    c.commit()
    c.close()
    _vacuum(work)
    st["file"] = _publish(data, work, "adme", meta, counts, "adme-latest.json", dry_run=dry_run)
    return st


def rebuild_adme(data: Path, *, dry_run: bool = False) -> dict:
    """Build the ADME database again from the current KB under the public profile and publish
    it, so the new actor sources reach every drug the KB has — for a site whose pages are
    built from that same KB."""
    from pharmacolib.export import adme_sqlite
    meta = _read_pointer(data, "adme-latest.json") or {"file": ""}
    work = Path(tempfile.mkdtemp()) / "adme.sqlite"
    counts = adme_sqlite.build(work)
    c = sqlite3.connect(work)
    pub = {"drugs": c.execute("SELECT count(*) FROM adme_drug").fetchone()[0],
           "actors": c.execute("SELECT count(*) FROM adme_actor").fetchone()[0],
           "text_sites": c.execute("SELECT count(*) FROM adme_text").fetchone()[0]}
    c.close()
    st = {k: v for k, v in counts.items() if isinstance(v, int)}
    st["file"] = _publish(data, work, "adme", meta, pub, "adme-latest.json", dry_run=dry_run)
    return st


def refresh_demo_sites(docs: Path) -> str:
    """data/demo-sites.json, the home page anatomogram, is computed from the ADME database and
    holds its rows: recompute it from the patched database (build_set._refresh_demo_sites).
    When that cannot run, the file is removed; the tile then reads the database itself."""
    f = docs / "data" / "demo-sites.json"
    if not f.is_file() or "drugbank_actor" not in f.read_text(encoding="utf-8"):
        return "unchanged"
    from pharmacolib.docs.build_set import _refresh_demo_sites
    _refresh_demo_sites(docs)
    if f.is_file() and "drugbank_actor" not in f.read_text(encoding="utf-8"):
        return "rebuilt"
    f.unlink(missing_ok=True)
    return "removed"


def patch_knowledge(data: Path, *, dry_run: bool = False) -> dict:
    meta = _read_pointer(data, "knowledge-latest.json")
    if not meta:
        return {}
    work = _assemble(data, meta)
    c = sqlite3.connect(work)
    st = {"drugbank_removed": c.execute("DELETE FROM passage WHERE kind = 'drugbank'").rowcount}
    bad = [lic for (lic,) in c.execute("SELECT DISTINCT license FROM passage WHERE kind = 'abstract'")
           if not pp.abstract_allowed(lic)]
    st["abstracts_removed"] = sum(
        c.execute("DELETE FROM passage WHERE kind = 'abstract' AND license IS ?", (lic,)).rowcount
        for lic in bad)
    if not any(st.values()):
        c.close()
        st["file"] = meta["file"]                 # already clean: leave the published bytes
        return st
    # passage_fts is an external-content FTS4 index over passage: rebuild it from what is left
    c.execute("INSERT INTO passage_fts(passage_fts) VALUES ('rebuild')")
    c.execute("INSERT INTO passage_fts(passage_fts) VALUES ('optimize')")
    kinds = dict(c.execute("SELECT kind, count(*) FROM passage GROUP BY kind").fetchall())
    counts = {"passages": sum(kinds.values()),
              "drugs": c.execute("SELECT count(DISTINCT drug_slug) FROM passage").fetchone()[0],
              "drugbank": kinds.get("drugbank", 0), "guideline": kinds.get("guideline", 0),
              "clinical": kinds.get("clinical", 0), "abstract": kinds.get("abstract", 0)}
    c.commit()
    c.close()
    _vacuum(work)
    st["file"] = _publish(data, work, "knowledge", meta, counts, "knowledge-latest.json",
                          dry_run=dry_run)
    return st


def patch_query(data: Path, *, dry_run: bool = False) -> dict:
    meta = _read_pointer(data, "latest.json")
    if not meta:
        return {}
    work = _assemble(data, meta)
    c = sqlite3.connect(work)
    rows = c.execute("SELECT alias, slug FROM drug_alias WHERE kind = 'brand'").fetchall()
    keep = _ema_brand_filter({s for _, s in rows})
    # drug_rows lower-cases and normalises spaces before storing an alias
    norm = lambda s: re.sub(r"\s+", " ", s).strip().lower()
    drop = [(a, s) for a, s in rows if norm(a) not in {norm(b) for b in keep.get(s, ())}]
    c.executemany("DELETE FROM drug_alias WHERE alias = ? AND slug = ? AND kind = 'brand'", drop)
    c.commit()
    c.close()
    st = {"brands_removed": len(drop)}
    if not drop:
        st["file"] = meta["file"]                 # already clean: leave the published bytes
        return st
    _vacuum(work)
    st["file"] = _publish(data, work, "pharmacolibrary", meta, {}, "latest.json", dry_run=dry_run)
    return st


# ── pages ──────────────────────────────────────────────────────────────────────────────────

def _section(text: str, heading: str, stop) -> tuple[int, int] | None:
    """(start, end) of a section from its heading line to the first line stop() rejects."""
    m = re.search(rf"^{re.escape(heading)}\n", text, re.M)
    if not m:
        return None
    pos = m.end()
    for line in text[pos:].splitlines(keepends=True):
        if not stop(line.rstrip("\n")):
            break
        pos += len(line)
    return m.start(), pos


def _about_body(line: str) -> bool:
    return not line.startswith("## ") and not line.startswith('<div class="pk-')


def _sites_body(line: str) -> bool:
    return (line == "" or line.startswith("|") or line.startswith("Tissue mappings")
            or line.startswith("<sub>Actors without"))


def _artifacts(page: Path, docs: Path):
    from pharmacolib import paths
    from pharmacolib.docs import build as b
    slug = page.parent.name
    if slug.startswith("toxin_"):
        os.environ["PHARMACOLIB_TOXIN_MODE"] = "1"
        name = slug[len("toxin_"):]
    else:
        os.environ.pop("PHARMACOLIB_TOXIN_MODE", None)
        name = slug[len("drug_"):] if slug.startswith("drug_") else slug
    return b.Artifacts(paths.kb_root(), name), name


def patch_drug_page(page: Path, docs: Path, changed: frozenset = frozenset(), *,
                    text_only: bool = False) -> list[str]:
    """Patch one drug page in place; returns what changed. changed: cached summary texts whose
    public version differs (_changed_summaries).

    text_only: for a site written from an earlier state of the KB (a release). About is
    re-rendered only when it holds DrugBank's prose or the summary the KB caches now (else
    'about_unmatched'), and the ADME sites table is edited as text, never re-rendered."""
    from pharmacolib.docs import build as b
    text = page.read_text(encoding="utf-8")
    new, did = _GROUPS_LINE.sub("", text), []
    if new != text:
        did.append("groups")
    a = name = None
    span = _section(new, "## About", _about_body)
    if span and (any(m in new[span[0]:span[1]] for m in _ABOUT_DRUGBANK)
                 or any(t in new[span[0]:span[1]] for t in _about_texts(new[span[0]:span[1]], changed))):
        a, name = _artifacts(page, docs)
        if text_only and not _about_matches(a, new[span[0]:span[1]]):
            did.append("about_unmatched")
            span = None
    if span and (any(m in new[span[0]:span[1]] for m in _ABOUT_DRUGBANK)
                 or any(t in new[span[0]:span[1]] for t in _about_texts(new[span[0]:span[1]], changed))):
        about = b._render_about(a)
        body = (about.rstrip("\n") + "\n\n") if about else ""
        new = new[:span[0]] + body + new[span[1]:]
        did.append("about")
    span = _section(new, "## ADME sites", _sites_body)
    if span and text_only and any(m in new[span[0]:span[1]] for m in _SITES_DRUGBANK):
        new = new[:span[0]] + _sites_text_only(new[span[0]:span[1]]) + new[span[1]:]
        did.append("sites")
    elif span and (any(m in new[span[0]:span[1]] for m in _SITES_DRUGBANK) or _open_rows(page)):
        if a is None:
            a, name = _artifacts(page, docs)
        sites = b._render_sites_section(a, name)
        body = (sites.rstrip("\n") + "\n\n") if sites else ""
        new = new[:span[0]] + body + new[span[1]:]
        did.append("sites")
    if new != text:
        page.write_text(new, encoding="utf-8")
    return did


# Where an ADME sites section belongs on a drug page, when the earlier patch removed it and
# the open sources (open_actors) now have rows for the drug: docs.build writes it after the
# record sections and before the badge legend, then the folded pipeline block, then the
# footer rule.
_SITES_ANCHORS = ('<details class="legend">', '<details class="pk-pipeline">', "\n---\n<sub>")


def restore_sites(page: Path, docs: Path, *, text_only: bool = False) -> bool:
    """Put the ADME sites section back on a page that has none, when the drug now has rows.
    Returns True when the page was written."""
    from pharmacolib.docs import build as b
    text = page.read_text(encoding="utf-8")
    if "## ADME sites" in text:
        return False
    a, name = _artifacts(page, docs)
    section = b._render_sites_section(a, name)
    if not section:
        return False
    body = section.rstrip("\n") + "\n\n"
    for anchor in _SITES_ANCHORS:
        i = text.find(anchor)
        if i != -1:
            page.write_text(text[:i] + body + text[i:], encoding="utf-8")
            return True
    return False


def _about_matches(a, section: str) -> bool:
    """The About section holds DrugBank's own prose (replaced whatever the KB holds now), or the
    summary the KB caches now, so re-rendering it changes nothing else."""
    from pharmacolib import drug_about
    if _ABOUT_DRUGBANK[1] in section:
        return True
    e = drug_about.about(a.dir) if getattr(a, "dir", None) else {}
    return bool(e.get("text")) and e["text"] in section


_SITES_LEAD = "Tissue mappings from DrugBank molecular actors"


def _open_rows(page: Path) -> bool:
    """The drug of this page has rows from the open sources (open_actors), so its ADME sites
    section must be rendered again even when it holds no DrugBank marker."""
    from pharmacolib import open_actors
    name = page.parent.name
    for prefix in ("drug_", "toxin_"):
        if name.startswith(prefix):
            name = name[len(prefix):]
            break
    return bool(open_actors.published().get(name))


def _sites_text_only(section: str) -> str:
    """An ADME sites section without its DrugBank rows, edited as text. A section left without
    rows is removed."""
    out = []
    for line in section.splitlines(keepends=True):
        if line.startswith("|") and "DrugBank" in line and not line.startswith("| process"):
            continue
        if line.startswith("<sub>Actors without a tissue"):      # actors named by DrugBank
            continue
        if line.startswith(_SITES_LEAD + " and "):
            line = "Tissue mappings from " + line[len(_SITES_LEAD + " and "):]
        elif line.startswith(_SITES_LEAD):
            line = "Tissue mappings from paper-derived PGx genes" + line[len(_SITES_LEAD):]
        out.append(line)
    if not any(l.startswith("|") and not l.startswith(("| process", "|---")) for l in out):
        return ""
    return "".join(out)


def _about_texts(section: str, changed: frozenset) -> list[str]:
    """The summary text of an About section, when it is one the public build changes."""
    body = section.split("\n\n", 2)[1] if section.count("\n\n") >= 2 else ""
    return [body] if body in changed else []


def patch_chips(page: Path) -> bool:
    text = page.read_text(encoding="utf-8")
    new = _CHIPS.sub("", text)
    if new != text:
        page.write_text(new, encoding="utf-8")
        return True
    return False


def _pages(docs: Path, subdirs, name: str | None = None):
    for sub in subdirs:
        root = docs / sub
        if not root.is_dir():
            continue
        for dirpath, _, files in os.walk(root):
            for fn in files:
                if fn.endswith(".md") and (name is None or fn == name):
                    yield Path(dirpath) / fn


def _changed_in(text: str, changed: frozenset) -> list[str]:
    span = _section(text, "## About", _about_body)
    return _about_texts(text[span[0]:span[1]], changed) if span else []


def patch_pages(docs: Path, *, dry_run: bool = False, text_only: bool = False) -> dict:
    st = {"drug_pages": 0, "groups": 0, "about": 0, "about_unmatched": 0, "sites": 0,
          "sites_restored": 0, "chip_pages": 0}
    changed = frozenset(_changed_summaries())
    for page in _pages(docs, ("drugs", "toxins"), "README.md"):
        text = page.read_text(encoding="utf-8")
        if "## ADME sites" not in text and _open_rows(page):
            # the earlier patch left no section; the open sources have rows for this drug
            if dry_run:
                st["sites_restored"] += 1
            elif restore_sites(page, docs, text_only=text_only):
                st["sites_restored"] += 1
            text = page.read_text(encoding="utf-8")
        if not (_GROUPS_LINE.search(text) or any(m in text for m in _ABOUT_DRUGBANK + _SITES_DRUGBANK)
                or any(t in text for t in _changed_in(text, changed))
                or ("## ADME sites" in text and _open_rows(page))):
            continue
        if dry_run:
            st["drug_pages"] += 1
            continue
        did = patch_drug_page(page, docs, changed, text_only=text_only)
        if did:
            st["drug_pages"] += 1
            for k in did:
                st[k] += 1
    os.environ.pop("PHARMACOLIB_TOXIN_MODE", None)
    roots = [p for p in (docs / "ledger.md", docs / "README.md", docs / "review.md") if p.is_file()]
    for page in roots + list(_pages(docs, ("atc", "ledger", "toxins", "review", "drugs"))):
        if 'class="chip' not in page.read_text(encoding="utf-8"):
            continue
        if dry_run:
            st["chip_pages"] += bool(_CHIPS.search(page.read_text(encoding="utf-8")))
        elif patch_chips(page):
            st["chip_pages"] += 1
    return st


# ── the Modelica library ───────────────────────────────────────────────────────────────────
# Each drug's model and substance package carries the drug's About summary in its
# Documentation as <p>{text}</p><p><small>{label}</small></p> (export.pharmacolibrary_models).
# A summary written partly from DrugBank's routes and dosage forms says so in its label. The
# patch finds the KB entry whose text the block holds and writes that entry's public version.

_MO_ABOUT = re.compile(r"<p>([^<]*)</p><p><small>((?:Summary w|<b>Unverified</b> — w)ritten by "
                       r"[^<]*(?:<a [^>]*>[^<]*</a>[^<]*)*)</small></p>")


def _changed_summaries() -> dict[str, Path]:
    """{cached summary text: drug folder} for the KB entries whose public version differs
    (drug_about.published_about): a sentence rests on a DrugBank fact. The label names DrugBank
    only for routes and dosage forms, not for its status groups, so the text is compared."""
    from pharmacolib import drug_about, paths
    out = {}
    for d in paths.iter_drug_dirs():
        if d is None:
            continue
        e = drug_about.about(d)
        if e.get("text") and drug_about.published_about(d).get("text") != e["text"]:
            out.setdefault(e["text"], d)
    return out


def _mo_index() -> dict[str, Path]:
    """{escaped summary text: drug folder} for the summaries the public build changes."""
    from pharmacolib.export.pharmacolibrary_models import esc
    return {esc(t): d for t, d in _changed_summaries().items()}


def patch_modelica(lib: Path, *, dry_run: bool = False) -> dict:
    """Patch the About blocks of a Pharmacolibrary checkout in place (Drugs/**.mo)."""
    from pharmacolib import drug_about
    from pharmacolib.export.pharmacolibrary_models import esc
    index = _mo_index()
    st = {"files": 0, "blocks": 0, "unmatched": 0}
    unmatched: list[str] = []
    for f in sorted((lib / "Pharmacolibrary" / "Drugs").rglob("*.mo")):
        text = f.read_text(encoding="utf-8")
        if "ritten by" not in text:
            continue

        def repl(m):
            d = index.get(m.group(1))
            if d is None:
                if "DrugBank's routes and dosage forms" in m.group(2):
                    unmatched.append(str(f.relative_to(lib)))
                return m.group(0)
            e = drug_about.published_about(d)
            st["blocks"] += 1
            if not e.get("text"):
                return ""
            _, lab = drug_about.label_line(e)
            return f"<p>{esc(e['text'])}</p><p><small>{lab.replace(chr(34), chr(92) + chr(34))}</small></p>"

        new = _MO_ABOUT.sub(repl, text)
        if new != text:
            st["files"] += 1
            if not dry_run:
                f.write_text(new, encoding="utf-8")
    st["unmatched"] = len(unmatched)
    st["unmatched_examples"] = unmatched[:3]
    return st


# ── driver ─────────────────────────────────────────────────────────────────────────────────

def patch(docs: Path, *, dry_run: bool = False, text_only: bool = False) -> dict:
    if not pp.is_public():
        raise RuntimeError("public_patch runs under the public profile only")
    data = docs / "data"
    adme = patch_adme(data, dry_run=dry_run)
    # the open sources that replace DrugBank's actors: a release site keeps its own drug list
    # (add_open_actors), a site built from the current KB is rebuilt from it (rebuild_adme)
    open_rows = {}
    if not dry_run:
        open_rows = add_open_actors(data) if text_only else rebuild_adme(data)
    if adme and not dry_run:
        adme["demo_sites"] = refresh_demo_sites(docs)
    return {"adme": adme, "open_actors": open_rows,
            "knowledge": patch_knowledge(data, dry_run=dry_run),
            "query": patch_query(data, dry_run=dry_run),
            "pages": patch_pages(docs, dry_run=dry_run, text_only=text_only)}


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--docs-dir", type=Path, help="site folder (default: the public site)")
    ap.add_argument("--dry-run", action="store_true",
                    help="count what would change; write nothing")
    ap.add_argument("--text-only", action="store_true",
                    help="a site written from an earlier KB state (a release): no section is "
                         "re-rendered unless it holds the KB's current summary, and the ADME "
                         "database keeps its own drug list")
    ap.add_argument("--modelica", type=Path, metavar="LIB",
                    help="patch the About blocks of this Pharmacolibrary checkout instead of a site")
    args = ap.parse_args()
    pp.set_profile(pp.PUBLIC)
    if args.modelica:
        st = patch_modelica(args.modelica, dry_run=args.dry_run)
        print("[public-patch] modelica: " + ", ".join(f"{k}={v}" for k, v in st.items()))
        return 1 if st["unmatched"] else 0
    from pharmacolib import paths
    docs = pp.check_docs_dir(args.docs_dir) if args.docs_dir else paths.docs_dir()
    st = patch(docs, dry_run=args.dry_run, text_only=args.text_only)
    for part, counts in st.items():
        print(f"[public-patch] {part}: " + ", ".join(f"{k}={v}" for k, v in counts.items()))
    if args.dry_run:
        return 0
    from pharmacolib.docs import public_check
    problems = public_check.check(docs)
    for p in problems:
        print(f"[public-check] {p}")
    print(f"[public-patch] {docs}: " + ("OK" if not problems else f"{len(problems)} problem(s) left"))
    return 1 if problems else 0


if __name__ == "__main__":
    raise SystemExit(main())
