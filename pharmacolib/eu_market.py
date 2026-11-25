"""Define the 'deu' panel — the drugs very probably on the market across the EU.

WHAT THIS CAN AND CANNOT SHOW
    No source here lists what each member state actually reimburses, so "used in most EU
    countries" cannot be read off the data. What the inputs DO support is a well-founded
    statement of EU market presence, from two positive signals plus two disqualifiers.

    EMA's public table covers the CENTRALISED procedure only — about a fifth of the ATC
    store. Everything else is authorised nationally and simply absent, so absence proves
    nothing (see eu_status.py). The national majority therefore needs its own positive
    signal, and the WHO DDD is the best one available: a defined daily dose is assigned only
    to substances with established therapeutic use, which is much closer to "actually
    prescribed" than an ATC code, since codes are never retired when marketing stops.

THE RULE
    OUT  DrugBank lists the drug as 'withdrawn'                    — positive evidence it is gone
    OUT  eu_status == withdrawn_eu_central                         — it HAS left the central market
    IN   eu_status == authorised_eu_central                        — EMA says so directly
    IN   an ATC code carrying a WHO DDD, and DrugBank 'approved'   — the national-authorisation route

    'never_authorised_eu_central' is deliberately NOT a disqualifier. It means only that the
    centralised route never succeeded; furosemide sits there while being marketed in every EU
    country nationally, and excluding on it dropped exactly that kind of drug.

    Combination products are kept — they are prescribed as much as their components.

    python -m pharmacolib.eu_market --summary     # counts, writes nothing
    python -m pharmacolib.eu_market --write       # refresh the panel file
    python -m pharmacolib.eu_market --check paracetamol,rofecoxib
"""
from __future__ import annotations

import argparse
import csv
from datetime import date
from pathlib import Path

import yaml

from pharmacolib import paths

PANEL_FILE = paths.REPO_ROOT / "data" / "inputs" / "eu_market_panel.yaml"

WITHDRAWN_CENTRAL = "withdrawn_eu_central"
AUTHORISED_CENTRAL = "authorised_eu_central"


def ddd_codes() -> set:
    """ATC codes carrying a WHO defined daily dose, from the newest ATC-DDD file."""
    newest = paths.who_atc_csv()
    if newest is None:
        return set()
    out = set()
    with open(newest, newline="", encoding="utf-8", errors="ignore") as f:
        for row in csv.DictReader(f):
            if (row.get("ddd") or "NA").strip() not in ("", "NA"):
                out.add((row.get("atc_code") or "").strip())
    return out


def classify(manifest: dict, ddd: set) -> tuple[bool, str]:
    """(in_panel, reason) for one drug's manifest."""
    groups = [str(g).lower() for g in (manifest.get("drugbank_groups") or [])]
    status = manifest.get("eu_status")
    if "withdrawn" in groups:
        return False, "drugbank: withdrawn"
    if status == WITHDRAWN_CENTRAL:
        return False, "EMA: withdrawn centrally"
    if status == AUTHORISED_CENTRAL:
        return True, "EMA: centrally authorised"
    atc = [str(c) for c in (manifest.get("atc_codes") or [])]
    if atc and any(c in ddd for c in atc) and "approved" in groups:
        return True, "ATC with a WHO DDD + DrugBank approved"
    if not atc:
        return False, "no ATC code"
    if not any(c in ddd for c in atc):
        return False, "no WHO DDD (not an established daily-dose substance)"
    return False, "not marked approved by DrugBank"


def select() -> tuple[list, dict]:
    """(panel names, {reason: count}) across the whole drug store."""
    ddd = ddd_codes()
    names, reasons = [], {}
    for d in paths.iter_drug_dirs():
        mf = d / "manifest.yaml"
        if not mf.is_file():
            continue
        try:
            m = yaml.safe_load(mf.read_text(encoding="utf-8")) or {}
        except Exception:
            continue
        ok, why = classify(m, ddd)
        reasons[why] = reasons.get(why, 0) + 1
        if ok:
            names.append(paths.entity_name(d))
    return sorted(names), reasons


def write_panel(names: list, reasons: dict) -> Path:
    PANEL_FILE.parent.mkdir(parents=True, exist_ok=True)
    PANEL_FILE.write_text(yaml.safe_dump({
        "generated": date.today().isoformat(),
        "generator": "pharmacolib.eu_market",
        "rule": ("in: EMA centrally authorised, OR an ATC code with a WHO DDD and DrugBank "
                 "'approved'; out: DrugBank 'withdrawn' or withdrawn from the EU central "
                 "market. 'never_authorised_eu_central' does not exclude — it speaks only "
                 "for the centralised route."),
        "count": len(names),
        "counts_by_reason": dict(sorted(reasons.items(), key=lambda kv: -kv[1])),
        "drugs": names,
    }, allow_unicode=True, sort_keys=False, default_flow_style=False), encoding="utf-8")
    return PANEL_FILE


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--write", action="store_true", help="refresh data/inputs/eu_market_panel.yaml")
    ap.add_argument("--summary", action="store_true", help="counts only; writes nothing")
    ap.add_argument("--check", help="comma-separated drugs: report in/out and why")
    args = ap.parse_args()

    if args.check:
        ddd = ddd_codes()
        for n in [x.strip() for x in args.check.split(",") if x.strip()]:
            d = paths.find_drug_dir(n)
            if d is None or not (d / "manifest.yaml").is_file():
                print(f"  n/a  {n} — not in the store")
                continue
            m = yaml.safe_load((d / "manifest.yaml").read_text(encoding="utf-8")) or {}
            ok, why = classify(m, ddd)
            print(f"  {'IN ' if ok else 'OUT'}  {n:28s} {why}")
        return 0

    names, reasons = select()
    print(f"  panel: {len(names)} drug(s)")
    for why, n in sorted(reasons.items(), key=lambda kv: -kv[1]):
        print(f"    {n:6d}  {why}")
    if args.write:
        print(f"  wrote {write_panel(names, reasons)}")
    elif not args.summary:
        print("  (nothing written — pass --write to refresh the panel file)")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
