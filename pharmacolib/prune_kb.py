"""Reclaim knowledgebase space without losing anything that costs money or a download.

TIER 1 — supplement archives whose contents are already extracted.

    A downloaded supplement lands twice: literature.download writes {stem}_supplement.zip and
    unpacks it to {stem}_supplement/. Everything downstream reads the DIRECTORY (scholarv2's
    _supplement_text globs it); nothing opens the archive again. Across the store that is
    3308 archives, 13.5 GB, and all 3308 have their directory — not one is the only copy.

    So the zip is deleted and the extracted files stay. No re-download, no re-query, no
    re-extraction, and no pipeline change.

    Before deleting, every archive is VERIFIED against its directory: each member must be
    present with a matching size. An archive that fails is kept and reported, because a
    half-unpacked supplement is exactly the case where the zip is still the only complete
    copy — and a truncated download would otherwise be "verified" by its own truncation.

    python -m pharmacolib.prune_kb --tier 1              # dry run: what would go
    python -m pharmacolib.prune_kb --tier 1 --apply
    python -m pharmacolib.prune_kb --tier 1 --apply --source ddd

Deletion is the default-off path: without --apply nothing is touched.
"""
from __future__ import annotations

import argparse
from datetime import datetime
import zipfile
from pathlib import Path

from pharmacolib import paths


def _mb(n: int) -> float:
    return n / 1048576


# Media the extractors cannot read, and which an earlier cleanup deliberately removed from
# the extracted directories. When ONLY these are missing, the archive's extra content is
# exactly what was already judged unwanted — see --allow-missing-media.
MEDIA_EXT = {".gif", ".jpg", ".jpeg", ".png", ".tif", ".tiff", ".bmp", ".eps", ".svg",
             ".mp4", ".m4v", ".mpg", ".mpeg", ".mov", ".avi", ".wmv", ".mp3", ".wav"}


def verify_extracted(zip_path: Path, out_dir: Path) -> tuple[bool, str, set]:
    """Is every member of *zip_path* present in *out_dir* at the same size?

    Size, not just presence: an interrupted unpack leaves short files, and those are the ones
    whose archive must be kept. Directory entries and __MACOSX/ noise are ignored. A zip that
    cannot be opened is treated as unverified rather than as garbage — it may still be the
    only copy, and deciding it is corrupt is not this tool's job.
    """
    if not out_dir.is_dir():
        return False, "no extracted directory", set()
    missing: set = set()
    try:
        with zipfile.ZipFile(zip_path) as z:
            members = [i for i in z.infolist()
                       if not i.is_dir() and not i.filename.startswith("__MACOSX/")]
            if not members:
                return False, "archive holds no files", set()
            for info in members:
                f = out_dir / info.filename
                if not f.is_file():
                    # unpackers flatten paths differently; accept a same-named file anywhere
                    matches = list(out_dir.rglob(Path(info.filename).name))
                    if not matches:
                        missing.add(info.filename)
                        continue
                    f = matches[0]
                if f.stat().st_size != info.file_size:
                    missing.add(info.filename)
    except (zipfile.BadZipFile, OSError) as e:
        return False, f"unreadable archive ({type(e).__name__})", set()
    if missing:
        exts = {Path(m).suffix.lower() for m in missing}
        kind = "media only" if exts and exts <= MEDIA_EXT else "content missing"
        return False, f"{kind}: {len(missing)} member(s), {sorted(exts)[:3]}", exts
    return True, f"{len(members)} member(s) verified", set()


def tier1(dirs, *, apply: bool = False, verbose: bool = False,
          allow_missing_media: bool = False) -> dict:
    freed = kept = 0
    n_del = n_kept = 0
    reasons: dict[str, int] = {}
    for d in dirs:
        pdir = d / "papers"
        if not pdir.is_dir():
            continue
        for z in sorted(pdir.glob("*_supplement.zip")):
            size = z.stat().st_size
            ok, why, exts = verify_extracted(z, z.with_suffix(""))
            if not ok and allow_missing_media and exts and exts <= MEDIA_EXT:
                # Only unreadable media is absent, and it is absent because it was removed on
                # purpose. Keeping the archive would keep exactly that.
                ok, why = True, why + " (allowed)"
            if not ok:
                kept += size
                n_kept += 1
                reasons[why.split(":")[0]] = reasons.get(why.split(":")[0], 0) + 1
                if verbose:
                    print(f"  KEEP  {z.relative_to(paths.REPO_ROOT)} — {why}")
                continue
            freed += size
            n_del += 1
            if verbose:
                print(f"  {'del ' if apply else 'would'} {z.relative_to(paths.REPO_ROOT)} "
                      f"({_mb(size):.1f} MB, {why})")
            if apply:
                # the marker tells literature.download the supplement is already here;
                # without it the next download run fetched the archive again
                from pharmacolib.literature.download import SUPPL_ZIP_PRUNED
                z.with_name(z.name + SUPPL_ZIP_PRUNED).write_text(
                    f"{z.name} {size} bytes, verified against this directory, deleted "
                    f"{datetime.now().isoformat(timespec='seconds')}\n")
                z.unlink()
    return {"deleted": n_del, "kept": n_kept, "freed": freed, "kept_bytes": kept,
            "reasons": reasons}


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--tier", type=int, default=1, choices=[1],
                    help="1: supplement archives already extracted (the only tier implemented)")
    ap.add_argument("--source", default="all", help="limit to a panel/group (default: all)")
    ap.add_argument("--drug", help="a single drug")
    ap.add_argument("--apply", action="store_true", help="actually delete (default: dry run)")
    ap.add_argument("--verbose", action="store_true", help="list every archive")
    ap.add_argument("--allow-missing-media", action="store_true",
                    help="delete an archive whose only unextracted members are images or "
                         "video — media the extractors cannot read, and which an earlier "
                         "cleanup removed on purpose")
    args = ap.parse_args()

    dirs = paths.resolve_source_dirs(args.source, drug=args.drug)
    # Toxin supplements are downloaded the same way and duplicate the same way; a drug-only
    # sweep would leave 5 GB of them behind.
    if args.source == "all" and not (args.drug or paths.toxin_mode()):
        dirs = list(dirs) + list(paths.iter_toxin_dirs())
    print(f"  scanning {len(dirs)} directory(ies)…")

    st = tier1(dirs, apply=args.apply, verbose=args.verbose,
               allow_missing_media=args.allow_missing_media)
    verb = "deleted" if args.apply else "would delete"
    print(f"\n  {verb} {st['deleted']} archive(s), {_mb(st['freed']):.0f} MB "
          f"({_mb(st['freed'])/1024:.1f} GB)")
    if st["kept"]:
        print(f"  kept {st['kept']} unverified archive(s), {_mb(st['kept_bytes']):.0f} MB")
        for why, n in sorted(st["reasons"].items(), key=lambda kv: -kv[1]):
            print(f"      {n:5d}  {why}")
    if not args.apply and st["deleted"]:
        print("  re-run with --apply to delete")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
