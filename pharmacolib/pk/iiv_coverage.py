"""pk/iiv_coverage.py — how often a paper that reports inter-individual variability (IIV) has
`iiv` extracted (release item 5e).

For each paper with transcribed records, from the cached stage files and without a model:

  source_reports_iiv   the transcript carries a variability row or column: a label that
                       scholarv2._random_effect_kind calls iiv, a column or section heading
                       that reads iiv (ω², CV%, IIV, BSV, between-subject), or a 'Standard
                       deviation' column beside a 'Population mean' one (reclassify_sd_columns)
  sd_column            the third of those, which the table parser used to read as dispersion
  iiv_filled           the interpreted record has `iiv` on a parameter or in its iiv list
  gap                  source_reports_iiv and not iiv_filled

    python -m pharmacolib.pk.iiv_coverage --source all --report iiv.json
    python -m pharmacolib.pk.iiv_coverage --drug clopidogrel --list-gaps
"""
from __future__ import annotations

import argparse
import json
from collections import Counter
from pathlib import Path

import yaml

from pharmacolib.pk import scholarv2 as v2

_LOADER = getattr(yaml, "CSafeLoader", yaml.SafeLoader)
_IIV_HEAD = v2._RANDEFF_RE


def _load(p: Path) -> dict:
    try:
        return yaml.load(p.read_text(encoding="utf-8"), Loader=_LOADER) or {}
    except (OSError, yaml.YAMLError):
        return {}


def record_reports_iiv(r: dict) -> bool:
    """One transcribed record that is a variability estimate (or sits under a variability
    heading)."""
    if not isinstance(r, dict):
        return False
    label = str(r.get("label_verbatim") or "").split(" — ", 1)[0]
    heads = " ".join(str(h.get("text") or "") for h in (r.get("header_path") or []))
    if r.get("section_role") == "iiv" or r.get("iiv_statistic"):
        return True
    if v2._random_effect_kind(label.lower()) == "iiv":
        return True
    if v2._section_variability_kind(str(r.get("section_context") or r.get("table_section") or "")) == "iiv":
        return True
    return bool(_IIV_HEAD.search(heads)) and r.get("column_role") != "unit"


def paper_reports_iiv(records: list[dict]) -> tuple[bool, bool]:
    """(reports IIV, only through a 'Standard deviation' column)."""
    direct = any(record_reports_iiv(r) for r in records)
    if direct:
        return True, False
    _, flags = v2.reclassify_sd_columns(records)
    return bool(flags), bool(flags)


def interp_has_iiv(rec: dict) -> bool:
    return bool(rec.get("iiv")) or any(isinstance(p, dict) and p.get("iiv")
                                       for p in rec.get("parameters") or [])


def drug_coverage(drug_dir: Path) -> dict:
    pdir = Path(drug_dir) / "papers"
    tr, ip = _load(pdir / "_transcribev2.yaml"), _load(pdir / "_interpretv2.yaml")
    out = {"papers": 0, "source_reports_iiv": 0, "sd_column_only": 0, "iiv_filled": 0, "gaps": [],
           "records": 0, "records_reports_iiv": 0, "records_filled": 0,
           "parameters": 0, "parameters_with_iiv": 0}
    for stem, t in tr.items():
        recs = (t or {}).get("records") if isinstance(t, dict) else None
        if not recs:
            continue
        reports, sd_only = paper_reports_iiv(recs)
        interp = {k: v for k, v in ip.items()
                  if isinstance(v, dict) and str(k).split("::")[0] == stem}
        filled = any(interp_has_iiv(v) for v in interp.values())
        out["papers"] += 1
        out["source_reports_iiv"] += reports
        out["sd_column_only"] += sd_only
        out["iiv_filled"] += filled
        for v in interp.values():
            ps = [p for p in v.get("parameters") or [] if isinstance(p, dict)]
            out["records"] += 1
            out["records_reports_iiv"] += reports
            out["records_filled"] += interp_has_iiv(v)
            out["parameters"] += len(ps)
            out["parameters_with_iiv"] += sum(1 for p in ps if p.get("iiv"))
        if reports and not filled:
            out["gaps"].append(stem)
    return out


def main() -> int:
    from pharmacolib import paths
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--source", default="all")
    ap.add_argument("--drug")
    ap.add_argument("--report", type=Path)
    ap.add_argument("--list-gaps", action="store_true")
    args = ap.parse_args()
    tot: Counter = Counter()
    per_drug, gaps = {}, {}
    for d in paths.resolve_source_dirs(args.source, drug=args.drug):
        if not d or not (d / "papers" / "_interpretv2.yaml").is_file():
            continue
        c = drug_coverage(d)
        gaps[d.name] = c.pop("gaps")
        per_drug[d.name] = c
        tot.update({k: v for k, v in c.items()})
    tot_gaps = sum(len(v) for v in gaps.values())
    print(json.dumps(dict(tot), indent=1))
    print(f"papers reporting IIV: {tot['source_reports_iiv']} of {tot['papers']}; with iiv filled: "
          f"{tot['iiv_filled']}; gaps: {tot_gaps}; of the reporting papers, "
          f"{tot['sd_column_only']} report it only as a 'Standard deviation' column")
    if args.list_gaps:
        for d, g in gaps.items():
            for s in g:
                print(f"{d}:{s}")
    if args.report:
        args.report.write_text(json.dumps({"totals": dict(tot), "gaps": tot_gaps,
                                           "per_drug": per_drug}, indent=1), encoding="utf-8")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
