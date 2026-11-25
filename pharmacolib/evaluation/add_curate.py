#!/usr/bin/env python3
"""Add scalar ground-truth records to a paper's _truth_pk.yaml in the regression test KB.

Each spec is `{name}={value}({unit})`; the name is mapped to an ontology Q-code via
scholarv2.link_parameter (so it must match a parameter name/synonym in
data/inputs/pk_ontology/pk_parameters.csv — otherwise it is reported and skipped). Records are merged into
the paper's params (an existing record for the same Q-code is replaced). The drug must already be
in the regression KB (scripts/eval/buildkb.sh <drug>).

A paper that reports SEVERAL populations/subgroups keys each model {stem}::{population} (matching
scholarv2's per-population split). Pass --population to target one such subgroup.

A paper that reports several MODEL-BUILDING STAGES of one population (base model without
covariates, full model with all covariates, final model after selection) keys each model
{stem}::{stage} instead — pass --stage. The two are different axes: --population says WHO the
parameters describe, --stage says WHICH model. A bare (unsuffixed) truth key scores against the
stage a consumer would use (final, else full, else base), so curate --stage only when you want a
specific stage pinned.

Usage:
  python -m pharmacolib.evaluation.add_curate <drug> <paper> "name=value(unit)" [more...]
  python -m pharmacolib.evaluation.add_curate amoxicillin Zhang_2025 "Vd/F=0.16(L/kg)" "CL/F=0.08(L/kg/hr)"
  python -m pharmacolib.evaluation.add_curate ibuprofen Brown_1998 --population "5 mg/kg" \
      "Vd/F=0.16(L/kg)" "CL/F=0.08(L/kg/hr)"
  python -m pharmacolib.evaluation.add_curate metformin Nikolaidis_2026 --stage base \
      "ka=0.44(h-1)" "V/F=185.6(L)" "CL/F=71.5(l h-1)"

A parent–metabolite model holds each molecule's parameters under the SAME Q-codes; pass
--compound to tag the specs of one call with the metabolite they describe (the name the screen
uses, e.g. from _screenv2.yaml `compounds`). Untagged specs are the parent's. Any number of
metabolites fits — each (Q-code, compound) pair is its own truth row:
  python -m pharmacolib.evaluation.add_curate clopidogrel Jung_2024 --compound "clopidogrel H4" \
      "V=51.45(L)" "CL=74.25(L/h)"
  python -m pharmacolib.evaluation.add_curate clopidogrel Jung_2024 \
      --compound "clopidogrel carboxylic acid" "Vc=17.34(L)" "Vp=51.89(L)" "CL=7.248(L/h)"
"""
from __future__ import annotations

import argparse
import os
import re
import sys
from pathlib import Path

import yaml

REPO = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(REPO))

from pharmacolib import paths                          # noqa: E402
os.environ.setdefault("PHARMACOLIB_KB_ROOT", str(paths.regression_kb_root()))   # the frozen test KB
from pharmacolib.pk import scholarv2 as v2             # noqa: E402
from pharmacolib.evaluation import truth as ct         # noqa: E402
from pharmacolib.pk import scholarpd as spd            # noqa: E402
from pharmacolib.pk import scholarpgx as spgx          # noqa: E402
from pharmacolib.evaluation.score_pd import CLASS_FIELDS  # noqa: E402
from pharmacolib.evaluation.score_pgx import CLASS_FIELDS as CLASS_FIELDS_PGX  # noqa: E402
from pharmacolib.pk.agent import slugify               # noqa: E402

_SPEC = re.compile(
    r"^\s*(?P<name>.+?)\s*=\s*(?P<value>[-+0-9.eE]+)\s*(?:\(\s*(?P<unit>[^)]*?)\s*\))?\s*$")

_HEADER = ("# _truth_pk.yaml — HAND-CURATED popPK ground truth. The pipeline NEVER writes this.\n"
           "# Match key is parameter_id (Q-code); Q900 rows keyed by (parameter_id, symbol); a row\n"
           "# tagged `compound:` (a metabolite) is keyed apart from the parent's same Q-code.\n")

_HEADER_PGX = ("# _truth_pgx.yaml — HAND-CURATED PGx ground truth. The pipeline NEVER writes this.\n"
               "# Key: {stem}::{gene} (the target Q-code is a scored FIELD, not part of the key).\n"
               "# Record-level fields are scored only when present. `expected: none` marks a gene\n"
               "# the paper does not report.\n")

_HEADER_PD = ("# _truth_pd.yaml — HAND-CURATED PD ground truth. The pipeline NEVER writes this.\n"
              "# Key: {stem}::{response_abbrev}. Params match on parameter_id (Q-code); the\n"
              "# record-level fields are scored only when present. `expected: none` marks a\n"
              "# paper with no PD model.\n")


def _match_score(a: str, b: str) -> float:
    """Lenient similarity of two population labels (0..1): exact→1, one contains the other→0.9,
    shared alphanumeric token→~0.7, else difflib ratio. Lets 'IBU05(5 mg/kg)' match the paper's
    'IBU05' (or '5 mg/kg') without the curator reading _interpretv2."""
    import difflib
    na, nb = re.sub(r"[^a-z0-9]+", "", a.lower()), re.sub(r"[^a-z0-9]+", "", b.lower())
    if not na or not nb:
        return 0.0
    if na == nb:
        return 1.0
    if na in nb or nb in na:
        return 0.9
    # Dose-arm keys often abbreviate units (IBU05), while curator labels use "5 mg/kg".
    # Shared numeric tokens provide deterministic alignment without an LLM call.
    nums_a = {str(int(n)) for n in re.findall(r"\d+(?:\.\d+)?", a)}
    nums_b = {str(int(n)) for n in re.findall(r"\d+(?:\.\d+)?", b)}
    if nums_a & nums_b:
        return 0.8
    ta, tb = set(re.findall(r"[a-z0-9]+", a.lower())), set(re.findall(r"[a-z0-9]+", b.lower()))
    if ta & tb:
        return 0.7 + 0.2 * len(ta & tb) / max(len(ta | tb), 1)
    return difflib.SequenceMatcher(None, na, nb).ratio()


def _parse(spec: str) -> tuple[str, str, str]:
    m = _SPEC.match(spec)
    if not m:
        raise SystemExit(f"bad spec {spec!r} — expected name=value(unit), e.g. 'Vd/F=0.16(L/kg)'")
    return m["name"].strip(), m["value"].strip(), (m["unit"] or "").strip()


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("drug")
    ap.add_argument("paper")
    ap.add_argument("specs", nargs="*", metavar="name=value(unit)")
    ap.add_argument("--domain", choices=["pk", "pd", "pgx"], default="pk",
                    help="which truth file to write: pk → _truth_pk.yaml (default), "
                         "pd → _truth_pd.yaml, pgx → _truth_pgx.yaml")
    ap.add_argument("--gene", default=None,
                    help="PGx only: the gene symbol → keys the entry {paper}::{gene}")
    ap.add_argument("--response", "--resp", dest="response", default=None,
                    help="PD only: the modelled response/biomarker → keys the entry "
                         "{paper}::{response_abbrev}, aligned to the extracted key")
    ap.add_argument("--set", dest="fields", action="append", default=[], metavar="field=value",
                    help="PD/PGx only: pin a record-level classification field, repeatable. "
                         f"PD: {', '.join(CLASS_FIELDS)}. "
                         f"PGx: {', '.join(CLASS_FIELDS_PGX)}. Only pinned fields are scored.")
    ap.add_argument("--expected", choices=["params", "theta", "evidence_only",
                                           "risk_association", "safety", "none"], default=None,
                    help="mark the record as a positive (PD: params; PGx: theta / evidence_only "
                         "/ risk_association / safety) or a NEGATIVE example (none — the paper "
                         "reports no such PD response / gene)")
    ap.add_argument("--stage", dest="stage", default=None,
                    choices=["base", "full", "final"],
                    help="model-building stage for a paper that reports several → keys the entry "
                         "{paper}::{stage} (matching scholarv2's model-stage split). Orthogonal "
                         "to --population: --stage is WHICH model, --population is WHO.")
    ap.add_argument("--compound", default=None,
                    help="PK: the metabolite these specs describe (tagged `compound:` on each "
                         "row); omit for the parent")
    ap.add_argument("--population", "--pop", dest="population", default=None,
                    help="subgroup/population label for a multi-model paper → keys the entry "
                         "{paper}::{population_slug} (matching scholarv2's per-population split)")
    # parse_intermixed_args: the specs are a *-positional and callers put them AFTER the flags
    # ("... Brown_1998 --domain pd --response temp 'EC50=12.4(mg/L)'"). Plain parse_args() matches
    # the positional greedily-empty at the first opportunity and then rejects the trailing specs.
    args = ap.parse_intermixed_args()
    if args.domain == "pd":
        return _main_pd(args)
    if args.domain == "pgx":
        return _main_pgx(args)
    if args.compound and args.domain != "pk":
        ap.error("--compound is PK-only")
    if args.fields or args.response or args.expected or args.gene:
        ap.error("--set/--response/--expected/--gene are PD/PGx-only "
                 "(pass --domain pd or --domain pgx)")
    if not args.specs:
        ap.error("give at least one name=value(unit) spec")
    drug, paper, specs = args.drug, args.paper, args.specs

    ddir = paths.find_drug_dir(slugify(drug))
    if not ddir or not ddir.is_dir():
        raise SystemExit(f"{drug!r} is not in the regression KB — add it to CURATED in "
                         f"build_test_kb.py and run scripts/eval/buildkb.sh {drug} first")

    # a population subgroup keys the truth entry {paper}::{slug}, like scholarv2's split;
    # a model stage keys it {paper}::{stage} (scholarv2 keys a stage split by the stage itself,
    # never by the column label, so no slugging is involved).
    if args.stage:
        key = f"{paper}::{args.stage}"
    elif args.population:
        key = f"{paper}::{v2._pop_slug(args.population)}"
    else:
        key = paper

    # auto-align the population to the pipeline's ACTUAL split key: the extracted per-population
    # models (in _interpretv2) carry the paper's own column label in `population`; fuzzily match the
    # user's label to it so the truth key matches what the pipeline emits — the user need never read
    # _interpretv2. Matching is lenient (exact / substring / shared token / difflib ratio) so extra
    # context in the label ('IBU05(5 mg/kg)' vs the paper's 'IBU05') still resolves.
    if args.stage:
        interp = ct._load_file(ddir / "papers" / v2.INTERPRET_FILE)
        stages = sorted(k for k in interp if k.startswith(f"{paper}::"))
        if key not in interp and stages:
            print(f"[add_curate] WARNING: {key} is not among the extracted models {stages} — "
                  f"the pipeline may not have split this paper by model stage")
    elif args.population:
        interp = ct._load_file(ddir / "papers" / v2.INTERPRET_FILE)
        cand = [(k, str((m or {}).get("population") or k.split("::", 1)[1]),
                 k.split("::", 1)[1])
                for k, m in interp.items() if k.startswith(f"{paper}::")]
        if cand:
            best_k, best_s = None, 0.0
            for k, plabel, key_label in cand:
                # Population metadata can be shared/generic across dose columns (e.g.
                # both Brown_1998 arms say "febrile children"); include emitted key slug
                # so labels such as IBU05(5 mg/kg) resolve to Brown_1998::ibu05.
                s = max(_match_score(args.population, plabel),
                        _match_score(args.population, key_label))
                if s > best_s:
                    best_k, best_s = k, s
            if best_k and best_s >= 0.5:
                if best_k != key:
                    print(f"[add_curate] aligned population {args.population!r} → extracted key "
                          f"{best_k} (match {best_s:.2f})")
                key = best_k
            else:
                print(f"[add_curate] WARNING: population {args.population!r} matches no extracted "
                      f"key (best {best_s:.2f}); available: {[k for k, _, _ in cand]} — keying {key}")

    tpath = ct.truth_path(drug)
    truth = ct._load_file(tpath) if tpath.is_file() else {}
    entry = truth.get(key) or {"compound": drug, "params": []}
    entry.setdefault("compound", drug)
    if args.population:
        entry["population"] = args.population
    if args.stage:
        entry["model_stage"] = args.stage
    entry.setdefault("params", [])
    # Index existing records by their SCORING IDENTITY: (parameter_id, symbol). Q900 equation
    # variables share one Q-code and are distinguished by symbol, so keying on parameter_id
    # alone collapsed every Q900 row of a paper into one and silently dropped the rest when a
    # new parameter was added.
    # A metabolite's row is a separate identity from the parent's under the same Q-code.
    def _key(rec: dict):
        pid = rec.get("parameter_id")
        return (pid, str(rec.get("symbol") or "").strip() if pid == v2.EQVAR_ID else "",
                str(rec.get("compound") or "").strip().lower())

    by_id = {_key(p): p for p in entry["params"]
             if isinstance(p, dict) and p.get("parameter_id")}

    added = 0
    for spec in specs:
        name, value, unit = _parse(spec)
        lk = v2.link_parameter(name, unit=unit)
        pid = lk["parameter_id"]
        if pid == v2.NIL_ID:
            print(f"  [warn] {name!r} did not link to an ontology Q-code — skipped "
                f"(rename to a known parameter, see data/inputs/pk_ontology/pk_parameters.csv)")
            continue
        rec = {"parameter_id": pid, "name": name, "value": value, "value_kind": "scalar"}
        if args.compound and args.compound.strip().lower() != str(entry["compound"]).lower():
            rec = {"parameter_id": pid, "compound": args.compound.strip(), **{
                k: v for k, v in rec.items() if k != "parameter_id"}}
        if unit:
            rec["unit"] = unit
        by_id[_key(rec)] = rec
        added += 1
        print(f"  {name} = {value} ({unit or '-'})  ->  {pid} ({lk['parameter_name']})"
              + (f"  @ {rec['compound']}" if rec.get("compound") else ""))

    entry["params"] = list(by_id.values())
    truth[key] = entry
    tpath.parent.mkdir(parents=True, exist_ok=True)
    tpath.write_text(_HEADER + yaml.safe_dump(truth, sort_keys=False, allow_unicode=True),
                     encoding="utf-8")
    print(f"[add_curate] {added} record(s) written for {key} -> {tpath}")



def _align_response(ddir, paper: str, response: str | None) -> str:
    """The truth key for a PD record: {paper}::{response_abbrev}, aligned to the key the pipeline
    actually emitted. The curator writes the paper's wording ('temperature'); the pipeline slugs
    its own ('Temp'). Match leniently against the emitted key, the response abbrev and its full
    name so the curator never has to read _interpretpd.yaml."""
    interp = ct._load_file(ddir / "papers" / spd.INTERPRET_FILE)
    cand = [(k, (m or {}).get("response") or {}) for k, m in interp.items()
            if k.startswith(f"{paper}::")]
    if response is None:
        if len(cand) == 1:
            print(f"[add_curate] single extracted PD record for {paper} → {cand[0][0]}")
            return cand[0][0]
        raise SystemExit(f"--response is required: {paper} has {len(cand)} extracted PD record(s) "
                         f"{[k for k, _ in cand]}")
    key = f"{paper}::{spd._abbrev_slug(response)}"
    if not cand:
        print(f"[add_curate] WARNING: no extracted PD record for {paper} — keying {key}")
        return key
    best_k, best_s = None, 0.0
    for k, resp in cand:
        s = max(_match_score(response, k.split("::", 1)[1]),
                _match_score(response, str(resp.get("abbrev") or "")),
                _match_score(response, str(resp.get("name") or "")))
        if s > best_s:
            best_k, best_s = k, s
    if best_k and best_s >= 0.5:
        if best_k != key:
            print(f"[add_curate] aligned response {response!r} → extracted key {best_k} "
                  f"(match {best_s:.2f})")
        return best_k
    print(f"[add_curate] WARNING: response {response!r} matches no extracted key "
          f"(best {best_s:.2f}); available: {[k for k, _ in cand]} — keying {key}")
    return key


def _main_pd(args) -> None:
    """Add PD ground-truth rows to a paper's _truth_pd.yaml: Q-coded parameters and/or the
    record-level classification fields the paper states."""
    drug, paper = args.drug, args.paper
    ddir = paths.find_drug_dir(slugify(drug))
    if not ddir or not ddir.is_dir():
        raise SystemExit(f"{drug!r} is not in the regression KB — add it to CURATED in "
                         f"build_test_kb.py and run scripts/eval/buildkb.sh {drug} first")
    key = _align_response(ddir, paper, args.response)

    tpath = ct.truth_path(drug, domain="pd")
    truth = ct._load_file(tpath) if tpath.is_file() else {}
    entry = truth.get(key) or {"expected": "params", "params": []}
    entry.setdefault("params", [])
    if args.expected:
        entry["expected"] = args.expected

    # record-level classification fields; biomarker_id is nested under response: like the scaffold
    for f in args.fields:
        if "=" not in f:
            raise SystemExit(f"bad --set {f!r} — expected field=value")
        field, _, value = f.partition("=")
        field, value = field.strip(), value.strip()
        if field not in CLASS_FIELDS:
            raise SystemExit(f"unknown field {field!r} — one of: {', '.join(CLASS_FIELDS)}")
        if field == "biomarker_id":
            entry.setdefault("response", {})["biomarker_id"] = value
        else:
            entry[field] = value
        print(f"  {field} = {value}")

    by_id = {p.get("parameter_id"): p for p in entry["params"]
             if isinstance(p, dict) and p.get("parameter_id")}
    added = 0
    for spec in args.specs:
        name, value, unit = _parse(spec)
        lk = v2.link_parameter(name, "pd", unit)
        pid = lk["parameter_id"]
        if pid == v2.NIL_ID:
            print(f"  [warn] {name!r} did not link to an ontology Q-code — skipped "
                  f"(see data/inputs/pk_ontology/pk_parameters.csv)")
            continue
        rec = {"parameter_id": pid, "name": name, "value": value, "value_kind": "scalar"}
        if unit:
            rec["unit"] = unit
        by_id[pid] = rec
        added += 1
        print(f"  {name} = {value} ({unit or '-'})  ->  {pid} ({lk['parameter_name']})")

    entry["params"] = list(by_id.values())
    truth[key] = entry
    tpath.parent.mkdir(parents=True, exist_ok=True)
    tpath.write_text(_HEADER_PD + yaml.safe_dump(truth, sort_keys=False, allow_unicode=True),
                     encoding="utf-8")
    print(f"[add_curate] {added} parameter(s) + {len(args.fields)} field(s) written for {key} "
          f"-> {tpath}")



_THETA_SPEC = re.compile(r"^\s*(?P<pheno>[^=]+?)\s*=\s*(?P<value>[-+0-9.eE]+)\s*$")


def _main_pgx(args) -> None:
    """Add PGx ground truth to a paper's _truth_pgx.yaml: per-phenotype θ values and/or the
    record-level fields. Specs are `{phenotype}={value}`, e.g. 'PM=-0.52' or '*1/*3=0.35'."""
    drug, paper = args.drug, args.paper
    if not args.gene:
        raise SystemExit("--gene is required for --domain pgx")
    ddir = paths.find_drug_dir(slugify(drug))
    if not ddir or not ddir.is_dir():
        raise SystemExit(f"{drug!r} is not in the regression KB — add it to CURATED in "
                         f"build_test_kb.py and run scripts/eval/buildkb.sh {drug} first")
    key = f"{paper}::{args.gene}"
    interp = ct._load_file(ddir / "papers" / spgx.INTERPRET_FILE)
    emitted = [k for k in interp if k.startswith(f"{paper}::")]
    if emitted and not any(k.split("::")[1].lower() == args.gene.lower() for k in emitted):
        print(f"[add_curate] WARNING: no extracted record for gene {args.gene!r} in {paper} "
              f"— extracted: {emitted}. Keying {key} anyway (it will score as a missed record).")

    tpath = ct.truth_path(drug, domain="pgx")
    truth = ct._load_file(tpath) if tpath.is_file() else {}
    entry = truth.get(key) or {"expected": "theta", "theta": {}}
    entry.setdefault("theta", {})
    if args.expected:
        entry["expected"] = args.expected

    for f in args.fields:
        if "=" not in f:
            raise SystemExit(f"bad --set {f!r} — expected field=value")
        field, _, value = f.partition("=")
        field, value = field.strip(), value.strip()
        if field not in CLASS_FIELDS_PGX:
            raise SystemExit(f"unknown field {field!r} — one of: {', '.join(CLASS_FIELDS_PGX)}")
        entry[field] = value
        print(f"  {field} = {value}")

    added = 0
    for spec in args.specs:
        m = _THETA_SPEC.match(spec)
        if not m:
            raise SystemExit(f"bad spec {spec!r} — expected phenotype=value, e.g. 'PM=-0.52'")
        pheno, value = m["pheno"].strip(), float(m["value"])
        entry["theta"][pheno] = value
        added += 1
        print(f"  theta[{pheno}] = {value}")

    truth[key] = entry
    tpath.parent.mkdir(parents=True, exist_ok=True)
    tpath.write_text(_HEADER_PGX + yaml.safe_dump(truth, sort_keys=False, allow_unicode=True),
                     encoding="utf-8")
    print(f"[add_curate] {added} θ value(s) + {len(args.fields)} field(s) written for {key} "
          f"-> {tpath}")


if __name__ == "__main__":
    main()
