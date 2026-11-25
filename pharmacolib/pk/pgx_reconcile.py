"""
pk/pgx_reconcile.py — fill a PGx record's per-phenotype effect from the same paper's popPK model.

A paper that FITS a gene into its population-PK model states the effect there: clopidogrel
Jung_2024 shifts logit(fm1) by −0.450 / −0.996 for CYP2C19 intermediate / poor metabolisers
against extensive metabolisers, and the popPK record carries those as Q900 covariate rows on
fm (Q45). The PGx reading of the same paper missed them — it classed the record a 'risk
association', routed it to safety context, left θ empty, and validate called it evidence only —
while the curated truth and the paper say it is a quantitative covariate effect.

For a PGx record whose θ is empty and whose target parameter (Q-code) is one the paper's popPK
record carries phenotype covariates on, the θ per phenotype is taken from those rows
(pk.engineer_pgx.effects_for — the same reading the phenotype simulator uses), on the scale the
paper fits them (logit for a fraction). The record becomes quantitative and 'extracted', with
the source stated (provenance.theta_source). Nothing is invented: a record whose paper has no
such rows is left as it is.

Runs inside scholarpgx.interpret_pgx (before validate) and over an existing KB:
    python -m pharmacolib.pk.pgx_reconcile --drug clopidogrel [--write]
"""
from __future__ import annotations

import argparse
import re

import yaml

from pharmacolib import paths

_LABEL = {"Poor": "PM", "Intermediate": "IM", "Rapid": "RM", "Ultra": "UM"}


def _load(f) -> dict:
    try:
        return yaml.safe_load(f.read_text(encoding="utf-8")) or {}
    except (OSError, yaml.YAMLError):
        return {}


def _reference_label(rec: dict) -> str:
    """The paper's name for the reference phenotype: EM (older papers, Jung_2024) or NM."""
    txt = " ".join(str(x) for x in ((rec.get("phenotype_map") or {}).get("unresolved") or [])
                   + [rec.get("reference_category") or "", (rec.get("risk_association") or {})
                      .get("variants") or ""])
    return "EM" if re.search(r"\bEMs?\b|extensive", txt) else "NM"


def fill_from_popk(drug_dir, interpreted: dict) -> list[str]:
    """Fill θ of PGx records in *interpreted* (in place) from the same paper's popPK covariate
    rows. Returns one flag line per record filled."""
    from pharmacolib.pk import engineer_pgx as g
    popk = _load(drug_dir / "papers" / "_interpretv2.yaml")
    done = []
    for key, rec in interpreted.items():
        if not isinstance(rec, dict) or rec.get("theta") not in (None, {}):
            continue
        pid, gene = rec.get("target_parameter_id"), str(rec.get("gene") or "").upper()
        stem = str(rec.get("stem") or key.split("::")[0])
        if not pid or not gene or rec.get("mechanism") == "safety_allele":
            continue
        for pkey, prec in popk.items():
            if str(pkey).split("::")[0] != stem or not isinstance(prec, dict):
                continue
            eff = g.effects_for(drug_dir, str(pkey), prec)
            if str(eff.get("gene") or "").upper() != gene:
                continue
            rows = [e for e in eff["effects"] if e["pid"] == pid]
            if not rows:
                continue
            # one θ set per record: the compound the record's hint names first (Jung_2024:
            # 'fm1, fm2' → fm1, the H4 branch), else the first compound
            comps = []
            for e in rows:
                if e["compound"] not in comps:
                    comps.append(e["compound"])
            label_of = {_norm(p.get("compound")): str(p.get("label_verbatim") or "")
                        for p in prec.get("parameters") or [] if p.get("parameter_id") == pid}
            hint = [t.strip().lower() for t in str(rec.get("target_parameter_hint") or "").split(",")]
            comps.sort(key=lambda c: next((i for i, h in enumerate(hint)
                                           if h and h == label_of.get(_norm(c), "").lower()), 99))
            comp = comps[0]
            sel = [e for e in rows if e["compound"] == comp]
            ref = _reference_label(rec)
            theta = {ref: 0.0}
            for e in sel:
                if e["phenotype"] in _LABEL:
                    theta[_LABEL[e["phenotype"]]] = e["theta"]
            if len(theta) < 2:
                continue
            fraction = pid in g._FRACTION_IDS
            rec.update({
                "theta": theta, "reference_category": ref, "status": "extracted",
                "quantitative": True, "evidence_type": "covariate_effect", "route_to": None,
                "form": "logit_additive" if fraction else (sel[0]["form"] or rec.get("form")),
                "applies_to": rec.get("applies_to") or "pk", "phenotype_system": "CPIC",
                "phenotype_map": {"kind": "phenotype", "phenotype_system": "CPIC",
                                  "mapping": {k: k for k in theta}, "unresolved": [],
                                  "uses_activity_score": False},
                "target_compound": comp or None,
            })
            rec.setdefault("provenance", {})["theta_source"] = (
                f"{pkey} popPK covariate rows ({', '.join(sorted({e['source'].rsplit(' ', 1)[-1] for e in sel}))})")
            flags = [f for f in rec.get("interpretation_flags") or []
                     if "risk_association" not in f and "reference category" not in f]
            msg = (f"θ per phenotype taken from the paper's popPK model ({pkey}): "
                   + ", ".join(f"{k} {v:+g}" for k, v in theta.items())
                   + f" on {label_of.get(_norm(comp)) or pid}"
                   + (" (logit scale — a fraction)" if fraction else ""))
            rec["interpretation_flags"] = flags + [msg]
            done.append(f"{key}: {msg}")
            break
    return done


def _norm(s) -> str:
    return str(s or "").strip().lower()


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    g = ap.add_mutually_exclusive_group(required=True)
    g.add_argument("--drug")
    g.add_argument("--source")
    ap.add_argument("--write", action="store_true",
                    help="write _interpretpgx.yaml and re-validate the filled records")
    a = ap.parse_args()
    dirs = ([paths.find_drug_dir("drug_" + re.sub(r"[^a-z0-9]+", "_", a.drug.lower()).strip("_"))]
            if a.drug else paths.resolve_source_dirs(a.source))
    from pharmacolib.pk import scholarpgx
    for d in [x for x in dirs if x]:
        f = d / "papers" / scholarpgx.INTERPRET_FILE
        recs = _load(f)
        if not recs:
            continue
        lines = fill_from_popk(d, recs)
        for ln in lines:
            print(f"  {d.name}: {ln}")
        if lines and a.write:
            f.write_text(yaml.safe_dump(recs, sort_keys=True, allow_unicode=True), encoding="utf-8")
            changed = {k: recs[k] for k in recs if any(ln.startswith(f"{k}:") for ln in lines)}
            scholarpgx.validate_pgx(paths.entity_name(d), changed, force=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
