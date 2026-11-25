"""
pk/engineer_pgx.py — pharmacogenomic phenotype scenarios on top of a simulatable PK model.

A paper that reports a gene's effect on its PK model states it as a COVARIATE on one or more
model parameters: clopidogrel Jung_2024 shifts logit(fm1) by −0.450 / −0.996 and logit(fm2)
by −1.428 / −2.432 for CYP2C19 intermediate / poor metabolisers against the extensive (normal)
reference. The model itself is unchanged — only the parameters the gene acts on, and whatever
the template derives from them, take other values. So a PGx model is the PK model INHERITED,
with the phenotype as its one input:

  Pharmacolibrary.Examples.Clopidogrel.PK_PGx_6C_clopidogrel extends PK_6C_clopidogrel with a
  `metabolizer` parameter (Pharmacogenomics.PGx.MetabolizerStatus) that indexes the per-
  phenotype values; this module builds the same thing for any extracted record.

Per phenotype the module
  1. applies the paper's effect to the record's own parameter — on the scale the effect is
     stated on: an additive shift on logit for a FRACTION (fm, F, Frel: Jung_2024), exp(θ) for
     an exponential / power covariate, (1 + θ) for a proportional / fractional one, θ for a
     plain multiplier;
  2. re-binds the modified record with the engineer (engineer_agent.render_model_body), so
     every DERIVED template parameter follows — fm1 alone moves q1_m11 = fm1·fm2·CL, q1_m21 =
     (1 − fm1)·fm2·CL, CL1 = (1 − fm2)·CL of PK_3M_3C;
  3. records each changed parameter as the RATIO of the phenotype's render to the reference
     render, applied to the published value — so whatever reconciliation the published model
     carries is kept and only the gene's effect is layered on.

Outputs, per model:
  * fmu_params/{model_id}_params.json gains a `pgx` block (export.fmu.write_param_payload):
    {gene, reference, order, labels, phenotypes: {phenotype: {parameter: value}}, effects};
    the web simulator (dbs-fmusim) offers the phenotype as a select, runs the same template
    FMU with those values, and draws the reference (Normal) run beside it.
  * models/modelica/pgx/{model_id}_PGx_{gene}.mo — extends the model; `metabolizer` indexes
    a per-phenotype array of each changed parameter (OpenModelica-checked).

Sources of the effect, in order: Q900 covariate rows of the popPK record whose covariate is a
phenotype (pm / im / em / nm / um / 'poor metabolizer' …) and that name the parameter they act
on (appears_in); then the paper's PGx records (_interpretpgx.yaml) with a θ per phenotype and a
target Q-code. The gene is the one the paper's PGx records name for that target, else the one
in the covariate's label.

    python -m pharmacolib.pk.engineer_pgx --drug clopidogrel [--write]
"""
from __future__ import annotations

import argparse
import copy
import json
import math
import re
import tempfile
from pathlib import Path

import yaml

from pharmacolib import paths

# Pharmacogenomics.PGx.MetabolizerStatus, in its declaration order (Integer(metabolizer))
STATUS_ORDER = ("Unknown", "Poor", "Intermediate", "Normal", "Rapid", "Ultra")
REFERENCE = "Normal"
LABELS = {"Poor": "Poor metabolizer", "Intermediate": "Intermediate metabolizer",
          "Normal": "Normal metabolizer", "Rapid": "Rapid metabolizer",
          "Ultra": "Ultrarapid metabolizer"}
_PHENOTYPE_RE = [
    (re.compile(r"(?:^|[^a-z])(?:pm|poor)(?:[^a-z]|$)"), "Poor"),
    (re.compile(r"(?:^|[^a-z])(?:im|intermediate)(?:[^a-z]|$)"), "Intermediate"),
    (re.compile(r"(?:^|[^a-z])(?:um|ultra\w*)(?:[^a-z]|$)"), "Ultra"),
    (re.compile(r"(?:^|[^a-z])(?:rm|rapid)(?:[^a-z]|$)"), "Rapid"),
    (re.compile(r"(?:^|[^a-z])(?:em|nm|normal|extensive)(?:[^a-z]|$)"), "Normal"),
]
# parameters that are fractions: a categorical covariate on them is an additive logit shift
_FRACTION_IDS = {"Q45", "Q40", "Q87", "Q41", "Q42", "Q43"}
_GENE_RE = re.compile(r"\b(CYP\d+[A-Z]+\d*|UGT\d+[A-Z]+\d*|SLCO\d+[A-Z]+\d*|ABC[A-Z]\d+|"
                      r"NAT\d|TPMT|NUDT15|DPYD|VKORC1|SLC\d+[A-Z]\d+)\b", re.I)


def phenotype_of(text: str) -> str | None:
    t = " " + str(text or "").lower().replace("_", " ") + " "
    for rx, ph in _PHENOTYPE_RE:
        if rx.search(t):
            return ph
    return None


def apply_effect(value: float, theta: float, pid: str, form: str | None) -> float:
    """The parameter's value under the phenotype, on the scale the paper states the effect."""
    form = str(form or "").lower()
    if pid in _FRACTION_IDS and 0.0 < value < 1.0:
        z = math.log(value / (1.0 - value)) + theta          # logit-additive (Jung_2024: fm)
        return 1.0 / (1.0 + math.exp(-z))
    if form in ("proportional", "fractional", "categorical_fractional", "fractional_change"):
        return value * (1.0 + theta)
    if form in ("ratio", "multiplicative", "multiplier", "categorical_ratio"):
        return value * theta
    return value * math.exp(theta)                           # exponential / power / unstated


def _load(f: Path) -> dict:
    try:
        return yaml.safe_load(f.read_text(encoding="utf-8")) or {}
    except (OSError, yaml.YAMLError):
        return {}


def _norm(s) -> str:
    return str(s or "").strip().lower()


def effects_for(drug_dir: Path, key: str, rec: dict) -> dict:
    """{gene, effects: [{phenotype, pid, compound, theta, form, source}]} for one popPK record."""
    stem = key.split("::", 1)[0]
    pgx = {k: v for k, v in _load(drug_dir / "papers" / "_interpretpgx.yaml").items()
           if str(k).split("::", 1)[0] == stem and isinstance(v, dict)}
    out = []
    for p in rec.get("parameters") or []:
        if p.get("parameter_id") != "Q900" or not p.get("appears_in"):
            continue
        src = f"{key} covariate {p.get('symbol') or p.get('covariate')}"
        val = p.get("value")
        if isinstance(val, dict):
            # one row, a θ per category (pregabalin Bae_2016 NAT2: {IM: −0.0496, PM: −0.0594,
            # '*1/*6': …}): the phenotype categories are taken, genotype ones are left alone
            pairs = [(phenotype_of(c), th) for c, th in val.items()]
        else:
            pairs = [(phenotype_of(p.get("covariate")) or phenotype_of(p.get("symbol")), val)]
        for ph, th in pairs:
            if ph is None or ph == REFERENCE:
                continue
            try:
                theta = float(th)
            except (TypeError, ValueError):
                continue
            for pid in p["appears_in"]:
                out.append({"phenotype": ph, "pid": pid, "compound": p.get("compound") or "",
                            "theta": theta, "form": p.get("form"), "source": src})
    if not out:                                   # a PGx record with θ per phenotype
        for k, r in pgx.items():
            theta, pid = r.get("theta") or {}, r.get("target_parameter_id")
            if not (isinstance(theta, dict) and theta and pid) or r.get("status") != "extracted":
                continue
            for cat, th in theta.items():
                ph = phenotype_of(cat)
                if ph is None or ph == REFERENCE:
                    continue
                try:
                    out.append({"phenotype": ph, "pid": pid, "compound": "", "theta": float(th),
                                "form": r.get("form"), "source": k})
                except (TypeError, ValueError):
                    continue
    gene = None
    targets = {e["pid"] for e in out}
    for k, r in pgx.items():
        if r.get("target_parameter_id") in targets and r.get("gene"):
            gene = str(r["gene"]).upper()
            break
    if gene is None:
        m = next((_GENE_RE.search(str(e["source"])) for e in out if _GENE_RE.search(str(e["source"]))),
                 None)
        gene = m.group(1).upper() if m else (next(iter({str(r.get('gene') or '').upper()
                                                        for r in pgx.values() if r.get('gene')}), None))
    return {"gene": gene or "genotype", "effects": out}


def _modified(rec: dict, effects: list[dict]) -> tuple[dict, list[dict]]:
    """A copy of the record with the phenotype's effects applied; [(row label, before, after)]."""
    r = copy.deepcopy(rec)
    applied = []
    home = _norm(r.get("measured_compound"))
    for e in effects:
        for p in r.get("parameters") or []:
            if p.get("parameter_id") != e["pid"]:
                continue
            comp = _norm(p.get("compound"))
            if e["compound"] and comp != _norm(e["compound"]) and not (not comp and _norm(e["compound"]) == home):
                continue
            if not e["compound"] and comp and comp != home:
                continue
            try:
                v = float(p.get("value"))
            except (TypeError, ValueError):
                continue
            nv = apply_effect(v, e["theta"], e["pid"], e["form"])
            p["value"] = f"{nv:.10g}"
            # the engineer binds value_si — scale it with the value; a fraction keeps it empty,
            # as interpret leaves it (its value IS the number)
            try:
                p["value_si"] = float(p["value_si"]) * (nv / v) if v else nv
            except (KeyError, TypeError, ValueError):
                p["value_si"] = None
            applied.append({"parameter": p.get("label_verbatim") or e["pid"],
                            "compound": p.get("compound") or "", "reference": v, "value": nv,
                            "theta": e["theta"], "scale": "logit" if e["pid"] in _FRACTION_IDS
                            and 0 < v < 1 else (e["form"] or "exp")})
    if applied:
        _scheme_follow(r, rec)
    return r, applied


def _scheme_follow(rec: dict, ref_rec: dict) -> None:
    """Make the record's fm_scheme follow its (phenotype-modified) fm rows, in place.

    A paper with two fm whose sum exceeds 1 has its combination read into fm_scheme
    (pk.fm_scheme): Jung_2024's H4 forms at fm1·fm2 and the carboxylic acid at (1 − fm1)·fm2.
    The reading often stores the REPORTED fractions (0.120, 0.84) instead of the expression, so
    changing fm1 would change nothing. Each literal is turned back into the expression in the
    paper's symbols that reproduces it at the reference values, and the symbols take the
    phenotype's fm."""
    sc = rec.get("fm_scheme")
    if not isinstance(sc, dict) or not sc.get("symbols"):
        return
    from pharmacolib.export.fmu import eval_modelica
    ref_syms = dict((ref_rec.get("fm_scheme") or {}).get("symbols") or sc["symbols"])
    names = list(ref_syms)
    cands = []
    for a in names:
        cands += [a, f"(1-{a})"]
    exprs = list(cands)
    for i, x in enumerate(cands):
        for y in cands[i + 1:]:
            if x.strip("(1-)") != y.strip("(1-)"):
                exprs.append(f"{x}*{y}")

    def as_expr(v):
        try:
            lit = float(v)
        except (TypeError, ValueError):
            return v                                   # already an expression
        best = min(exprs, key=lambda e: abs((eval_modelica(e, ref_syms) or 1e9) - lit))
        got = eval_modelica(best, ref_syms)
        return best if got is not None and abs(got - lit) <= max(0.01 * abs(lit), 5e-4) else v

    sc = {**sc, "fractions": {m: as_expr(e) for m, e in (sc.get("fractions") or {}).items()}}
    if sc.get("rest"):
        sc["rest"] = as_expr(sc["rest"])
    syms = dict(sc["symbols"])
    for p in rec.get("parameters") or []:
        lab = str(p.get("label_verbatim") or "").strip()
        if lab in syms and p.get("parameter_id") in _FRACTION_IDS:
            try:
                syms[lab] = float(p["value"])
            except (TypeError, ValueError):
                pass
    sc["symbols"] = syms
    rec["fm_scheme"] = sc


def _render_params(drug: str, key: str, rec: dict, model_id: str) -> dict:
    from pharmacolib.pk import engineer_agent as ea
    from pharmacolib.export.fmu import model_parameters
    stem, _, pop = key.partition("::")
    art = ea.ModelArtifacts(drug=drug, stem=stem, population=pop or "reference", record=rec)
    out = ea.render_model_body(art, model_name=model_id)
    body = out[0] if isinstance(out, tuple) else out
    with tempfile.TemporaryDirectory() as td:
        f = Path(td) / f"{model_id}.mo"
        f.write_text(str(body), encoding="utf-8")
        return model_parameters(f) or {}


def record_for(drug: str, drug_dir: Path, model_id: str) -> tuple[str, dict] | None:
    """(interpret key, record) whose engineer model id is *model_id*."""
    from pharmacolib.pk.model_id import pk_model_id
    for k, r in _load(drug_dir / "papers" / "_interpretv2.yaml").items():
        if not isinstance(r, dict):
            continue
        stem, _, pop = str(k).partition("::")
        if pk_model_id(drug, stem, pop or "reference") == model_id:
            return str(k), r
    return None


def phenotype_records(drug_dir: Path, key: str, rec: dict) -> dict | None:
    """The record as each phenotype sees it: {gene, effects, records: {phenotype: (record,
    applied)}}, the reference first, or None when the paper states no phenotype effect.

    The phenotype covariate rows are applied here, as numbers, and removed from every variant
    (the reference included); left in, the engineer would also build them as covariate
    expressions on the reference model. A phenotype whose effects touch no parameter of the
    record is left out. pgx_block (the payload and the Modelica PGx model) and export.pgx_formats
    (SBML, CellML, MATLAB) derive their phenotypes from this one function."""
    eff = effects_for(drug_dir, key, rec)
    if not eff["effects"]:
        return None
    used = {e["source"] for e in eff["effects"]}
    ref = {**rec, "parameters": [p for p in rec.get("parameters") or []
                                 if not (p.get("parameter_id") == "Q900"
                                         and f"{key} covariate {p.get('symbol') or p.get('covariate')}" in used)]}
    out = {REFERENCE: (ref, [])}
    for ph in sorted({e["phenotype"] for e in eff["effects"]}, key=STATUS_ORDER.index):
        r2, applied = _modified(ref, [e for e in eff["effects"] if e["phenotype"] == ph])
        if applied:
            out[ph] = (r2, applied)
    return {"gene": eff["gene"], "effects": eff, "records": out}


def pgx_block(drug: str, drug_dir: Path, model_id: str, published: dict, *,
              record_key: str | None = None) -> dict | None:
    """The payload's `pgx` block for one simulatable PK model, or None when its paper states no
    phenotype effect the model can carry."""
    if record_key is not None:
        rec = _load(drug_dir / "papers" / "_interpretv2.yaml").get(record_key)
        hit = (record_key, rec) if isinstance(rec, dict) else None
    else:
        hit = record_for(drug, drug_dir, model_id)
    if hit is None:
        return None
    key, rec = hit
    split = phenotype_records(drug_dir, key, rec)
    if split is None:
        return None
    eff, variants = split["effects"], split["records"]
    rec = variants[REFERENCE][0]
    base = _render_params(drug, key, rec, model_id)
    if not base:
        return None
    phen: dict = {REFERENCE: {}}
    detail: dict = {}
    for ph, (r2, applied) in variants.items():
        if ph == REFERENCE:
            continue
        p2 = _render_params(drug, key, r2, model_id)
        ov = {}
        for k, v0 in base.items():
            v1 = p2.get(k)
            if not isinstance(v0, (int, float)) or not isinstance(v1, (int, float)) or v1 == v0:
                continue
            pub = published.get(k)
            if isinstance(pub, (int, float)) and v0 != 0:
                ov[k] = pub * (v1 / v0)
            else:
                ov[k] = v1
        if ov:
            phen[ph] = ov
            detail[ph] = applied
    if len(phen) < 2:
        return None
    order = [s for s in STATUS_ORDER if s in phen]
    return {"gene": eff["gene"], "reference": REFERENCE, "order": order,
            "labels": {s: f"{LABELS[s]}{' (reference)' if s == REFERENCE else ''}" for s in order},
            "phenotypes": phen, "effects": detail, "record": key,
            "sources": sorted({e["source"] for e in eff["effects"]}),
            "note": ("Each phenotype runs the same template with the parameters the gene acts on "
                     "changed as the paper states (a fraction on the logit scale), and every "
                     "parameter the template derives from them recomputed; the reference "
                      "phenotype is the record's own model.")}


def curated_pgx_payload(drug_dir: Path, stem: str, gene: str) -> dict | None:
    """A separate PGx payload with the curated normal-reference baseline kept byte-for-byte
    as data. The source extraction supplies phenotype-effect ratios only, never its dose,
    compartment bindings, molecular weights, observables or reference results.
    """
    gene = str(gene).upper()
    curated = _load(drug_dir / "papers" / "_curatedv2.yaml")
    interpreted = _load(drug_dir / "papers" / "_interpretv2.yaml")
    for key, rec in sorted(curated.items()):
        if not isinstance(rec, dict) or rec.get("status") != "curated":
            continue
        if str(rec.get("stem") or key.split("::", 1)[0]) != stem:
            continue
        category = phenotype_of(key.partition("::")[2]) or phenotype_of(rec.get("population"))
        if category is not None and category != REFERENCE:
            continue
        mid = rec.get("model_id")
        if not mid:
            continue
        jf = drug_dir / "models" / "fmu_params" / f"{mid}_params.json"
        try:
            baseline = json.loads(jf.read_text(encoding="utf-8"))
        except (OSError, ValueError):
            continue
        source_keys = [k for k, v in interpreted.items() if isinstance(v, dict)
                       and str(k).split("::", 1)[0] == stem
                       and phenotype_of(str(k).partition("::")[2]) in (None, REFERENCE)]
        source_keys.sort(key=lambda k: (k != key, k != stem, str(k)))
        for source_key in source_keys:
            effects = effects_for(drug_dir, source_key, interpreted[source_key])
            if effects["gene"].upper() != gene or not effects["effects"]:
                continue
            block = pgx_block(paths.entity_name(drug_dir), drug_dir, mid,
                              baseline.get("parameters") or {}, record_key=source_key)
            if not block:
                continue
            if block.get("reference") != REFERENCE or block["phenotypes"].get(REFERENCE) != {}:
                raise ValueError("PGx reference phenotype must preserve the curated baseline")
            unknown = {p for overrides in block["phenotypes"].values() for p in overrides
                       if p not in baseline.get("parameters", {})}
            if unknown:
                raise ValueError("PGx effects lack curated baseline bindings: " + ", ".join(sorted(unknown)))
            variant = copy.deepcopy(baseline)
            variant["base_model_id"] = mid
            variant["model_id"] = f"{mid}_PGx_{re.sub(r'[^A-Za-z0-9]', '', gene)}"[:63]
            variant["pgx"] = {**block, "baseline_model": mid, "baseline_status": "curated",
                              "note": "Normal reproduces the curated PK reference with identical parameters and regimen; other phenotypes apply source-derived effect ratios."}
            variant["note"] = f"PGx scenarios on curated PK reference {mid}; the reference baseline is unchanged."
            return variant
    return None


def write_curated_pgx_payload(drug_dir: Path, stem: str, gene: str) -> Path | None:
    """Write only the derived PGx payload/model; never overwrite the curated PK reference."""
    payload = curated_pgx_payload(drug_dir, stem, gene)
    if payload is None:
        return None
    mid = payload["model_id"]
    jf = drug_dir / "models" / "fmu_params" / f"{mid}_params.json"
    jf.parent.mkdir(parents=True, exist_ok=True)
    text = json.dumps(payload, indent=2, sort_keys=True) + "\n"
    if not jf.is_file() or jf.read_text(encoding="utf-8") != text:
        jf.write_text(text, encoding="utf-8")
    from pharmacolib.export.fmu import PARAM_DRIVER, DEFAULT_STEP, DEFAULT_RECORD_EVERY
    driver = PARAM_DRIVER.format(name=mid, template=payload["template"], obs=payload["observables"],
        ref=payload.get("reference_peaks") or {}, stop=payload["stop_time"],
        hours=payload["stop_time"] / 3600, step=DEFAULT_STEP, every=DEFAULT_RECORD_EVERY)
    run = jf.parent / f"run_{mid}.py"
    if not run.is_file() or run.read_text(encoding="utf-8") != driver:
        run.write_text(driver, encoding="utf-8")
    name, mo = render_pgx_mo(payload["base_model_id"], {**payload["pgx"],
        "_published": payload["parameters"], "_template": payload["template"],
        "_stop_time": payload["stop_time"]})
    dest = drug_dir / "models" / "modelica" / "pgx" / f"{name}.mo"
    dest.parent.mkdir(parents=True, exist_ok=True)
    if not dest.is_file() or dest.read_text(encoding="utf-8") != mo:
        dest.write_text(mo, encoding="utf-8")
    return jf


def write_curated_scenarios(drug_dir: Path, model_id: str) -> list[Path]:
    """Refresh derived scenarios after a curated baseline is exported."""
    stems = {str(rec.get("stem") or key.split("::", 1)[0])
             for key, rec in _load(drug_dir / "papers" / "_curatedv2.yaml").items()
             if isinstance(rec, dict) and rec.get("model_id") == model_id and rec.get("status") == "curated"}
    cases = {(str(key).split("::", 1)[0], str(rec["gene"]).upper())
             for key, rec in _load(drug_dir / "papers" / "_interpretpgx.yaml").items()
             if isinstance(rec, dict) and rec.get("gene") and str(key).split("::", 1)[0] in stems}
    return [p for stem, gene in sorted(cases)
            if (p := write_curated_pgx_payload(drug_dir, stem, gene)) is not None]


def render_pgx_mo(model_id: str, block: dict) -> tuple[str, str]:
    """(class name, Modelica text): the PK model inherited, phenotype as its one parameter."""
    gene = re.sub(r"[^A-Za-z0-9]", "", block["gene"]) or "PGx"
    name = f"{model_id}_PGx_{gene}"[:63]
    keys = sorted({k for ov in block["phenotypes"].values() for k in ov})
    lines = [f"model {name}",
             f'  "{model_id} with the {block["gene"]} phenotype as a parameter ({block["record"]})"',
             "  import PGx = Pharmacolibrary.Pharmacogenomics.PGx;",
             f"  parameter PGx.MetabolizerStatus metabolizer = PGx.MetabolizerStatus.{REFERENCE}",
             f'    "{block["gene"]} phenotype — the reference is the record\'s own model"',
             '    annotation(Dialog(group = "Pharmacogenomics"), Evaluate = false);']
    ref = block["phenotypes"].get(REFERENCE) or {}
    mods = []
    for k in keys:
        # one value per MetabolizerStatus; a phenotype the paper gives no effect for keeps the
        # reference value (Unknown, Rapid, Ultra for Jung_2024 — no *17 carriers in the study)
        refv = block.get("_published", {}).get(k)
        vals = []
        for s in STATUS_ORDER:
            v = (block["phenotypes"].get(s) or {}).get(k, refv)
            precision = ".17g" if block.get("_template") else ".12g"
            vals.append(format(float(v), precision) if v is not None else "0")
        lines.append(f"  parameter Real {k}_by_phenotype[{len(STATUS_ORDER)}] = {{{', '.join(vals)}}};")
        mods.append(f"{k} = {k}_by_phenotype[Integer(metabolizer)]")
    if block.get("_template"):
        # A curated exemplar need not exist as a compiled engineer model. Bind the exact
        # published baseline on its shared template, replacing only phenotype-dependent keys.
        fixed = [f"{k} = {v:.17g}" for k, v in sorted(block.get("_published", {}).items())
                 if k not in keys and isinstance(v, (int, float))]
        parent = "Pharmacolibrary.Pharmacokinetic.Models." + block["_template"]
        lines.append(f"  extends {parent}({', '.join(fixed + mods)});")
        if block.get("_stop_time") is not None:
            lines.append(f"  annotation (experiment(StartTime = 0, StopTime = {block['_stop_time']:.17g}));")
    else:
        lines.append(f"  extends {model_id}({', '.join(mods)});")
    lines.append(f"end {name};")
    return name, "\n".join(lines) + "\n"


def run_drug(drug: str, *, write: bool = False) -> list[dict]:
    """Every simulatable PK model of *drug* with a phenotype effect: its pgx block (and, with
    *write*, the payload updated and models/modelica/pgx/{id}_PGx_{gene}.mo written)."""
    d = paths.find_drug_dir("drug_" + re.sub(r"[^a-z0-9]+", "_", drug.lower()).strip("_"))
    if d is None:
        return []
    pdir = d / "models" / "fmu_params"
    out = []
    seen = set()
    for key, rec in _load(d / "papers" / "_interpretpgx.yaml").items():
        if not isinstance(rec, dict) or not rec.get("gene"):
            continue
        stem, gene = str(key).split("::", 1)[0], str(rec["gene"]).upper()
        if (stem, gene) in seen:
            continue
        seen.add((stem, gene))
        payload = curated_pgx_payload(d, stem, gene)
        if payload:
            out.append({"model_id": payload["model_id"], "block": payload["pgx"]})
            if write:
                write_curated_pgx_payload(d, stem, gene)
    for jf in sorted(pdir.glob("*_params.json")) if pdir.is_dir() else []:
        mid = jf.name[:-len("_params.json")]
        if "_PD_" in mid or not (d / "models" / "modelica" / f"{mid}.mo").is_file():
            continue
        payload = json.loads(jf.read_text(encoding="utf-8"))
        block = pgx_block(paths.entity_name(d), d, mid, payload.get("parameters") or {})
        if block is None:
            continue
        out.append({"model_id": mid, "block": block})
        if write:
            payload["pgx"] = block
            jf.write_text(json.dumps(payload, indent=1) + "\n", encoding="utf-8")
            name, mo = render_pgx_mo(mid, {**block, "_published": payload["parameters"]})
            (d / "models" / "modelica" / "pgx").mkdir(parents=True, exist_ok=True)
            (d / "models" / "modelica" / "pgx" / f"{name}.mo").write_text(mo, encoding="utf-8")
    return out


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    g = ap.add_mutually_exclusive_group(required=True)
    g.add_argument("--drug")
    g.add_argument("--source")
    ap.add_argument("--write", action="store_true")
    a = ap.parse_args()
    drugs = [a.drug] if a.drug else [paths.entity_name(x) for x in paths.resolve_source_dirs(a.source) if x]
    for drug in drugs:
        for r in run_drug(drug, write=a.write):
            b = r["block"]
            print(f"  {r['model_id']:<44} {b['gene']:<8} {', '.join(b['order'])}")
            for ph, ov in b["phenotypes"].items():
                if ov:
                    print(f"      {ph:<12} " + ", ".join(f"{k}={v:.4g}" for k, v in ov.items()))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
