"""drug_classes.py — drug CLASS entries (data/inputs/drug_classes.yaml).

An ATC code can name a group, not a substance (N02BG10 "cannabinoids"). Such an entry is a class:
  * its Wikipedia / Wikidata pages are the class's own (wikipedia_title, wikidata_id), not the item the
    code happens to be attached to (Wikidata lists N02BG10 on JWH-018);
  * its literature is that of the class and of its `members` that have no entry of their own;
  * the screens read "the drug" as the class or any such member (`target_label`);
  * T0 (reviewer) accepts a member and rejects a paper about a member with its own entry, which belongs
    to that entry (`own_entry_of`) — one paper, one folder, no double counting.

    python -m pharmacolib.drug_classes --list                 # the class entries and the drugs to re-run
    python -m pharmacolib.drug_classes --apply [--fetch]      # write the manifest fields (+ Wikipedia/Wikidata)
"""
from __future__ import annotations

import argparse
import re
from functools import lru_cache
from pathlib import Path

import yaml

REGISTRY = Path(__file__).resolve().parents[1] / "data" / "inputs" / "drug_classes.yaml"


def _slug(drug: str) -> str:
    s = str(drug or "").strip().lower()
    s = s[5:] if s.startswith("drug_") else s
    return re.sub(r"[^a-z0-9]+", "_", s).strip("_")


@lru_cache(maxsize=1)
def registry() -> dict:
    try:
        return yaml.safe_load(REGISTRY.read_text(encoding="utf-8")) or {}
    except OSError:
        return {}


def class_info(drug: str) -> dict | None:
    """The registry entry of a class drug (slug or generic name), else None."""
    e = registry().get(_slug(drug))
    return e if isinstance(e, dict) else None


def is_class(drug: str) -> bool:
    return class_info(drug) is not None


def member_names(drug: str) -> list[str]:
    """Names searched for and accepted as the class: members without an entry of their own."""
    e = class_info(drug) or {}
    return [str(m) for m in e.get("members") or []]


def own_entry_names(drug: str) -> dict[str, list[str]]:
    e = class_info(drug) or {}
    return {str(k): [str(n) for n in v or []] for k, v in (e.get("own_entries") or {}).items()}


def _norm(t) -> str:
    return re.sub(r"[^a-z0-9Δδ]", "", str(t or "").lower())


def own_entry_of(drug: str, text: str) -> tuple[str, str] | None:
    """(slug, name) when *text* (a measured compound, a title) names a member that has its own
    entry, else None. Matches a whole name (>= 4 letters; short acronyms only as whole words)."""
    low = f" {re.sub(r'[^a-z0-9Δδ]+', ' ', str(text or '').lower())} "
    for slug, names in own_entry_names(drug).items():
        for n in names:
            k = re.sub(r"[^a-z0-9Δδ]+", " ", n.lower()).strip()
            if k and f" {k} " in low:
                return slug, n
    return None


def target_label(drug: str, display: str | None = None) -> str:
    """What the screens are told the drug is. A plain drug: its name. A class: the name plus the rule."""
    name = display or drug
    e = class_info(drug)
    if not e:
        return name
    own = ", ".join(n[0] for n in own_entry_names(drug).values() if n)
    return (f"{name} — a DRUG CLASS (ATC {e.get('atc', '')}): a paper about the class or about any of "
            f"{', '.join(member_names(drug)[:12])} and similar members counts as this drug "
            f"(each member is a separate compound; set measured_compound to the member). "
            f"Members with their own entry ({own}) belong to that entry, NOT here")


def class_drugs() -> list[str]:
    return sorted(registry())


def rerun_drugs() -> dict[str, list[str]]:
    """{class slug: [drug slugs to re-run]}: the class, and each own-entry member (its search now
    also has to pick up the papers the class folder rejects)."""
    return {c: [c, *own_entry_names(c)] for c in class_drugs()}


def apply_manifest(drug_dir: Path) -> bool:
    """Write entity_kind / class_members / class_own_entries / wikipedia / wikidata_id to the manifest."""
    slug = _slug(drug_dir.name)
    e = class_info(slug)
    mf = Path(drug_dir) / "manifest.yaml"
    if not e or not mf.is_file():
        return False
    m = yaml.safe_load(mf.read_text(encoding="utf-8")) or {}
    want = {"entity_kind": "class", "class_members": member_names(slug),
            "class_own_entries": {k: v for k, v in own_entry_names(slug).items()},
            "wikipedia": f"https://en.wikipedia.org/wiki/{e['wikipedia_title']}",
            "wikidata_id": e["wikidata_id"]}
    if all(m.get(k) == v for k, v in want.items()):
        return False
    m.update(want)
    mf.write_text(yaml.safe_dump(m, allow_unicode=True, sort_keys=False), encoding="utf-8")
    return True


def copy_member_papers(drug: str, *, dry_run: bool = True) -> dict[str, list[str]]:
    """Papers of the class folder whose title names a member WITH its own entry and that the member's
    folder does not hold yet (same DOI / PMID): {member slug: [stems]}. Copies their metadata, PDF and
    abstract into the member's papers/ unless dry_run, so the member's scholar run can read them.
    The class folder keeps its copy (its T0 rejects the record there, so nothing is counted twice)."""
    import shutil
    from pharmacolib import paths
    src = paths.find_drug_dir(f"drug_{_slug(drug)}")
    out: dict[str, list[str]] = {}
    if src is None:
        return out

    def _ids(m: dict) -> set:
        return ({str(m.get("doi") or "").strip().lower(), "pmid:" + str(m.get("pmid") or "").strip()}
                - {"", "pmid:"})

    held: dict[str, set] = {}
    for f in sorted((src / "papers").glob("*_metadata.yaml")):
        stem = f.name[: -len("_metadata.yaml")]
        try:
            m = yaml.safe_load(f.read_text(encoding="utf-8")) or {}
        except yaml.YAMLError:
            continue
        hit = own_entry_of(drug, str(m.get("title") or ""))
        if not hit:
            continue
        slug = hit[0]
        dst = paths.find_drug_dir(f"drug_{slug}")
        if dst is None:
            continue
        if slug not in held:
            held[slug] = set()
            for g in (dst / "papers").glob("*_metadata.yaml"):
                try:
                    held[slug] |= _ids(yaml.safe_load(g.read_text(encoding="utf-8")) or {})
                except yaml.YAMLError:
                    pass
        if _ids(m) & held[slug]:
            continue
        out.setdefault(slug, []).append(stem)
        if dry_run:
            continue
        target = stem
        while (dst / "papers" / f"{target}_metadata.yaml").exists():      # a different paper, same stem
            target += "_2"
        for suffix in ("_metadata.yaml", ".pdf", "_abstract.txt"):
            if (src / "papers" / f"{stem}{suffix}").is_file():
                shutil.copy2(src / "papers" / f"{stem}{suffix}", dst / "papers" / f"{target}{suffix}")
    return out


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--list", action="store_true")
    ap.add_argument("--apply", action="store_true", help="write the manifest fields of every class entry")
    ap.add_argument("--fetch", action="store_true",
                    help="with --apply: replace sources/wikidata.yaml and wikipedia.yaml by the class's own "
                         "pages and delete sources/about_llm.yaml (regenerate with scripts/runs/drug-about-cloud.sh)")
    ap.add_argument("--copy-papers", action="store_true",
                    help="copy the class folder's papers about members with their own entry into those entries "
                         "(--dry-run lists them)")
    ap.add_argument("--dry-run", action="store_true")
    a = ap.parse_args()
    from pharmacolib import paths
    for c, drugs in rerun_drugs().items():
        print(f"[drug_classes] {c}: re-run {', '.join(drugs)}")
        if a.copy_papers:
            for slug, stems in copy_member_papers(c, dry_run=a.dry_run).items():
                print(f"[drug_classes] {c} → {slug}: {len(stems)} paper(s) {'to copy' if a.dry_run else 'copied'}: {', '.join(stems[:6])}")
        if a.apply:
            d = paths.find_drug_dir(f"drug_{c}")
            if d is None:
                continue
            print(f"[drug_classes] {c}: manifest {'updated' if apply_manifest(d) else 'unchanged'}")
            if a.fetch:
                from pharmacolib.inputs import wiki_about
                for f in ("wikidata.yaml", "wikipedia.yaml", "about_llm.yaml"):
                    (d / "sources" / f).unlink(missing_ok=True)
                print(f"[drug_classes] {c}: Wikipedia/Wikidata refreshed" if wiki_about.enrich(d, force=True)
                      else f"[drug_classes] {c}: nothing fetched")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
