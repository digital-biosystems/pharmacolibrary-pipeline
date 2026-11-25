"""
eu_status.py — mark each drug with what EMA and DrugBank actually say about whether it is
still on the market, and write the verdict into manifest.yaml.

WHY THIS IS NOT JUST "IS IT IN EMA"
    EMA's public medicines table covers the CENTRALISED procedure only — 977 ATC codes,
    16.9% of the ATC store. Everything else is authorised nationally and simply absent:
    warfarin, paracetamol, amoxicillin, allopurinol and tamoxifen are all missing, and all
    five are marketed across the EU. So absence from EMA is NOT evidence of obsolescence,
    and the flag never claims it is — `not_centrally_authorised` means "EMA cannot say",
    which is a different statement from "withdrawn".

    A WHO ATC code is likewise no evidence: codes are not retired when marketing stops.

WHAT EACH VALUE MEANS
    authorised_eu_central        EMA lists >=1 product with medicine_status 'Authorised'.
                                 Positive, high confidence.
    withdrawn_eu_central         Was centrally authorised; every EMA product is now
                                 Withdrawn/Revoked/Lapsed/Expired/Suspended. Negative,
                                 high confidence — this drug HAS left the central market.
    never_authorised_eu_central  EMA only ever recorded Refused / Application withdrawn /
                                 an opinion. It never reached the market centrally.
    not_centrally_authorised     No EMA record at all. Says nothing either way; use the
                                 DrugBank groups written alongside it.

DrugBank `groups` is carried through as the second signal. It is global rather than
EU-specific, but it is the only obsolescence hint that covers the national-authorisation
majority — 493 of the ATC drugs carry 'withdrawn'.

    python -m pharmacolib.eu_status                # annotate every drug
    python -m pharmacolib.eu_status --drug warfarin --dry-run
    python -m pharmacolib.eu_status --summary      # distribution, writes nothing
"""
from __future__ import annotations

import argparse
import os
from pathlib import Path

import yaml

from pharmacolib import paths

# medicine_status values, split by what they imply about reaching the market.
AUTHORISED = {"Authorised"}
GONE = {"Withdrawn", "Revoked", "Lapsed", "Expired", "Suspended"}
# 'Withdrawn' above is the marketing authorisation being withdrawn AFTER authorisation;
# 'Application withdrawn' below is an application abandoned BEFORE it — different events
# that differ by one word, so they are matched exactly, never by substring.
NEVER = {"Refused", "Application withdrawn", "Withdrawn from rolling review",
         "Opinion", "Opinion under re-examination"}

AUTHORISED_CENTRAL = "authorised_eu_central"
WITHDRAWN_CENTRAL = "withdrawn_eu_central"
NEVER_CENTRAL = "never_authorised_eu_central"
NOT_CENTRAL = "not_centrally_authorised"

ORDER = [AUTHORISED_CENTRAL, WITHDRAWN_CENTRAL, NEVER_CENTRAL, NOT_CENTRAL]


def _read_yaml(path: Path):
    if not path.is_file():
        return None
    try:
        return yaml.safe_load(path.read_text(encoding="utf-8"))
    except (OSError, yaml.YAMLError):
        return None


def _ema_rows(drug_dir: Path) -> list[dict]:
    """Human EMA product rows for this drug, as matched by build_kb."""
    data = _read_yaml(drug_dir / "sources" / "ema_medicines.yaml")
    rows = data if isinstance(data, list) else []
    return [r for r in rows
            if isinstance(r, dict) and str(r.get("category", "")).strip().lower() == "human"]


def _drugbank_groups(drug_dir: Path) -> list[str]:
    data = _read_yaml(drug_dir / "sources" / "drugbank.yaml")
    if not isinstance(data, dict):
        return []
    groups = data.get("groups") or []
    if isinstance(groups, str):
        groups = [groups]
    return [str(g).strip().lower() for g in groups if str(g).strip()]


def classify(drug_dir: Path) -> dict:
    """The EMA/DrugBank verdict for one drug directory. Pure — reads, writes nothing."""
    rows = _ema_rows(drug_dir)
    statuses = {str(r.get("medicine_status", "")).strip() for r in rows}
    statuses.discard("")

    if statuses & AUTHORISED:
        status = AUTHORISED_CENTRAL
    elif statuses & GONE:
        status = WITHDRAWN_CENTRAL
    elif statuses & NEVER:
        status = NEVER_CENTRAL
    elif statuses:
        # An unseen medicine_status: report it rather than silently calling it absent,
        # so a new EMA vocabulary term shows up instead of being misfiled.
        status = NOT_CENTRAL
    else:
        status = NOT_CENTRAL

    if rows:
        detail = f"{len(rows)} EMA product(s): " + ", ".join(sorted(statuses))
    else:
        detail = "no EMA central record — says nothing about national authorisation"

    return {
        "eu_status": status,
        "eu_status_detail": detail,
        "drugbank_groups": _drugbank_groups(drug_dir),
    }


def annotate(drug_dir: Path, *, dry_run: bool = False) -> tuple[str, bool]:
    """Merge the verdict into manifest.yaml. Returns (status, changed)."""
    verdict = classify(drug_dir)
    manifest_path = drug_dir / "manifest.yaml"
    manifest = _read_yaml(manifest_path)
    if not isinstance(manifest, dict):
        return verdict["eu_status"], False

    if all(manifest.get(k) == v for k, v in verdict.items()):
        return verdict["eu_status"], False       # idempotent: nothing to rewrite

    if not dry_run:
        manifest.update(verdict)
        # Write via a temp file in the same directory and rename. A scholar run reading this
        # manifest concurrently then sees either the old file or the new one, never the empty
        # window that open(..., "w") opens between truncating and writing.
        tmp = manifest_path.with_name(manifest_path.name + ".tmp")
        with open(tmp, "w", encoding="utf-8") as f:
            yaml.dump(manifest, f, allow_unicode=True, sort_keys=False,
                      default_flow_style=False)
        os.replace(tmp, manifest_path)
    return verdict["eu_status"], True


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--drug", help="annotate a single drug instead of all")
    ap.add_argument("--dry-run", action="store_true", help="report, write nothing")
    ap.add_argument("--summary", action="store_true",
                    help="print the distribution and exit, writing nothing")
    args = ap.parse_args()

    if args.drug:
        d = paths.find_drug_dir(args.drug)
        if not d:
            raise SystemExit(f"unknown drug: {args.drug}")
        dirs = [d]
    else:
        dirs = paths.iter_drug_dirs()

    counts: dict[str, int] = {}
    withdrawn_db = 0
    changed = 0
    for d in dirs:
        if args.summary:
            v = classify(d)
            status, ch = v["eu_status"], False
            if "withdrawn" in v["drugbank_groups"]:
                withdrawn_db += 1
        else:
            status, ch = annotate(d, dry_run=args.dry_run)
            if "withdrawn" in _drugbank_groups(d):
                withdrawn_db += 1
        counts[status] = counts.get(status, 0) + 1
        changed += bool(ch)

    total = sum(counts.values())
    print(f"{total} drug(s)")
    for key in ORDER:
        if counts.get(key):
            print(f"  {counts[key]:6}  {key}")
    print(f"  {withdrawn_db:6}  (of those) DrugBank 'withdrawn'")
    if not args.summary:
        verb = "would update" if args.dry_run else "updated"
        print(f"\n{verb} {changed} manifest(s)")


if __name__ == "__main__":
    main()
