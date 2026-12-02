#!/usr/bin/env python3
"""
export/pgx_formats.py — SBML, CellML and MATLAB of a PGx model, the phenotype as a parameter.

A PGx model (pk.engineer_pgx) is the paper's popPK model with a gene's metaboliser phenotype as
its one input: models/modelica/pgx/{pk}_PGx_{gene}.mo extends the PK model and indexes the
parameters the gene acts on by `metabolizer` (Pharmacolibrary.Pharmacogenomics.PGx.
MetabolizerStatus: 1 Unknown, 2 Poor, 3 Intermediate, 4 Normal, 5 Rapid, 6 Ultra). This module
gives the other download formats the same shape.

How: the record is taken as each phenotype sees it (engineer_pgx.phenotype_records — the same
effects, on the same scales, as the Modelica model and the simulator payload), each variant is
run through the format's own emitter (export.sbml / export.cellml / export.matlab, unchanged),
and the variants are merged into ONE model in which every value that differs between phenotypes
is selected by `metabolizer`:

  SBML    a constant parameter `metabolizer` (default 4) and an initialAssignment
          piecewise(value_poor, eq(metabolizer, 2), …, value_reference) per changed parameter
  CellML  a variable `metabolizer` (initial_value 4) and an equation x = piecewise(…) in place
          of each changed variable's initial_value
  MATLAB  {id}_params(metabolizer) — the reference parameter set, then `switch metabolizer`
          overriding the changed fields (ODE and, for a mammillary model, SimBiology)

A merge refuses rather than guesses: the variants must differ in parameter VALUES only (a rule,
an event, an equation or a structure that differs is reported and that format is not written).
A phenotype the paper gives no effect for runs the reference values, as in the Modelica model.

Each format's runner takes the phenotype: `python run_{id}.py 2` (SBML, CellML) or
`metabolizer = 2; run_{id}` (MATLAB), and names its outputs {id}_{Phenotype}.csv/.json/.png.

    python -m pharmacolib.export.pgx_formats --drug clopidogrel
"""
from __future__ import annotations

import argparse
import contextlib
import io
import json
import math
import re
import tempfile
from pathlib import Path

from pharmacolib import paths
from pharmacolib.pk.engineer_pgx import (LABELS, REFERENCE, STATUS_ORDER,
                                                  phenotype_records)

DEFAULT = STATUS_ORDER.index(REFERENCE) + 1          # 4, Normal
_CODES_DOC = ", ".join(f"{i} {s}{' (reference)' if s == REFERENCE else ''}"
                       for i, s in enumerate(STATUS_ORDER, 1))


class MergeError(ValueError):
    """The phenotype variants differ in more than parameter values."""


def _code(ph: str) -> int:
    return STATUS_ORDER.index(ph) + 1


def _num(v: float) -> str:
    return format(float(v), ".17g")


def _cn(v) -> str:
    """A number for a MathML <cn> in CellML: positional, never exponent notation — CellML 2.0
    allows only a basic real number there, and libCellML rejects '2.0625e-05' (the clopidogrel
    H4 clearance). The shortest digits that round-trip, so nothing is lost."""
    import numpy as np
    return np.format_float_positional(float(v), unique=True, trim="-")


def _same(a: float, b: float) -> bool:
    return math.isclose(a, b, rel_tol=1e-12, abs_tol=0.0)


# ── SBML ──────────────────────────────────────────────────────────────────────

def merge_sbml(texts: dict, name: str, gene: str) -> str:
    """One SBML model from {phenotype: sbml text}; the reference phenotype's is the base."""
    import libsbml
    docs = {ph: libsbml.readSBMLFromString(t) for ph, t in texts.items()}
    ref_doc = docs[REFERENCE]
    m = ref_doc.getModel()
    if m is None:
        raise MergeError("reference SBML has no model")
    ref_text = libsbml.writeSBMLToString(ref_doc)
    ref_vals = {p.getId(): p.getValue() for p in m.getListOfParameters()}
    diffs: dict = {}
    for ph, doc in docs.items():
        if ph == REFERENCE:
            continue
        pm = doc.getModel()
        for p in pm.getListOfParameters():
            pid = p.getId()
            if pid not in ref_vals:
                raise MergeError(f"{ph}: parameter {pid} not in the reference model")
            if not _same(p.getValue(), ref_vals[pid]):
                diffs.setdefault(pid, {})[ph] = p.getValue()
            p.setValue(ref_vals[pid])
        if libsbml.writeSBMLToString(doc) != ref_text:
            raise MergeError(f"{ph}: the SBML differs from the reference in more than parameter values")
    if not diffs:
        raise MergeError("no parameter differs between the phenotypes")
    targets = {e.getVariable() for ev in m.getListOfEvents() for e in ev.getListOfEventAssignments()}
    for pid in diffs:
        if m.getRule(pid) is not None or pid in targets or m.getInitialAssignment(pid) is not None:
            raise MergeError(f"parameter {pid} is set by a rule, event or initial assignment")

    m.setId(name)
    m.setName(name)
    p = m.createParameter()
    p.setId("metabolizer")
    p.setValue(DEFAULT)
    p.setUnits("dimensionless")
    p.setConstant(True)
    order = [ph for ph in STATUS_ORDER if ph != REFERENCE]
    for pid in sorted(diffs):
        pieces = [f"{_num(diffs[pid][ph])}, eq(metabolizer, {_code(ph)})"
                  for ph in order if ph in diffs[pid]]
        formula = f"piecewise({', '.join(pieces)}, {_num(ref_vals[pid])})"
        ast = libsbml.parseL3Formula(formula)
        if ast is None:
            raise MergeError(f"could not parse {formula}: {libsbml.getLastParseL3Error()}")
        ia = m.createInitialAssignment()
        ia.setSymbol(pid)
        ia.setMath(ast)
    m.appendNotes('<p xmlns="http://www.w3.org/1999/xhtml">PGx: the parameter `metabolizer` is the '
                  f'{gene} phenotype ({_CODES_DOC}); it selects the value of '
                  f'{", ".join(sorted(diffs))}. A phenotype the paper gives no effect for runs the '
                  'reference values.</p>')
    errors = ref_doc.checkInternalConsistency()
    for i in range(errors):
        if ref_doc.getError(i).getSeverity() >= libsbml.LIBSBML_SEV_ERROR:
            raise MergeError("merged SBML is inconsistent: " + ref_doc.getError(i).getMessage())
    return libsbml.writeSBMLToString(ref_doc)


# ── CellML ────────────────────────────────────────────────────────────────────

_VAR = re.compile(r'<variable name="([^"]+)" units="([^"]+)" initial_value="([^"]+)"/>')


def merge_cellml(texts: dict, name: str, base: str, gene: str) -> str:
    """One CellML 2.0 model from {phenotype: cellml text}."""
    ref = texts[REFERENCE]
    ref_vars = {n: (u, v) for n, u, v in _VAR.findall(ref)}
    diffs: dict = {}
    for ph, t in texts.items():
        if ph == REFERENCE:
            continue
        for n, u, v in _VAR.findall(t):
            if n not in ref_vars:
                raise MergeError(f"{ph}: variable {n} not in the reference model")
            if not _same(float(v), float(ref_vars[n][1])):
                diffs.setdefault(n, {})[ph] = float(v)
        normal = _VAR.sub(lambda mt: f'<variable name="{mt[1]}" units="{mt[2]}" '
                                     f'initial_value="{ref_vars[mt[1]][1]}"/>', t)
        if normal != ref:
            raise MergeError(f"{ph}: the CellML differs from the reference in more than initial values")
    if not diffs:
        raise MergeError("no variable differs between the phenotypes")
    out = ref
    for n in diffs:
        u, _v = ref_vars[n]
        out = out.replace(f'<variable name="{n}" units="{u}" initial_value="{_v}"/>',
                          f'<variable name="{n}" units="{u}"/>', 1)
    first = re.search(r'\n(\s*)<variable ', out)
    if first is None:
        raise MergeError("reference CellML has no variable")
    indent = first.group(1)
    out = (out[:first.start()] + f'\n{indent}<variable name="metabolizer" units="dimensionless" '
           f'initial_value="{DEFAULT}"/>' + out[first.start():])
    mtag = re.search(r'<math\b[^>]*>', out)
    if mtag is None or 'xmlns:cellml=' not in mtag.group(0):
        raise MergeError("reference CellML has no math block declaring the cellml prefix")
    order = [ph for ph in STATUS_ORDER if ph != REFERENCE]
    eqs = []
    for n in sorted(diffs):
        u, v = ref_vars[n]
        pieces = "".join(f'<piece><cn cellml:units="{u}">{_cn(diffs[n][ph])}</cn><apply><eq/>'
                         f'<ci>metabolizer</ci><cn cellml:units="dimensionless">{_code(ph)}</cn>'
                         f'</apply></piece>' for ph in order if ph in diffs[n])
        eqs.append(f'<apply><eq/><ci>{n}</ci><piecewise>{pieces}<otherwise>'
                   f'<cn cellml:units="{u}">{_cn(v)}</cn></otherwise></piecewise></apply>')
    eq_indent = indent + "  "
    out = out[:mtag.end()] + "".join(f"\n{eq_indent}{e}" for e in eqs) + out[mtag.end():]
    out = out.replace(f'name="{base}"', f'name="{name}"', 1)
    note = (f" PGx: the variable metabolizer is the {gene} phenotype ({_CODES_DOC}); it selects "
            f"{', '.join(sorted(diffs))}. A phenotype without a stated effect runs the reference values. -->")
    out = out.replace(" -->", note, 1) if "<!--" in out.split("<model", 1)[0] else out
    return out


# ── MATLAB ────────────────────────────────────────────────────────────────────

def _code_part(line: str) -> str:
    """The line without its % comment (a % inside a quoted string is code)."""
    q = False
    for i, ch in enumerate(line):
        if ch == "'":
            q = not q
        elif ch == "%" and not q:
            return line[:i]
    return line


def _m_items(text: str) -> tuple[str, list]:
    """(function line, [(field or None, [lines])]) of a generated {id}_params.m."""
    lines = text.rstrip("\n").split("\n")
    if not lines[0].startswith("function p = ") or lines[-1].strip() != "end":
        raise MergeError("not a generated params function")
    items, cur, depth, field = [], None, 0, None
    for ln in lines[1:-1]:
        code = _code_part(ln).strip()
        if cur is None:
            if not code:
                items.append((None, [ln]))
                continue
            mt = re.match(r"p\.(\w+)\s*=", code)
            field = mt.group(1) if mt else f"__{len(items)}"
            cur, depth = [ln], 0
        else:
            cur.append(ln)
        depth += code.count("[") + code.count("{") - code.count("]") - code.count("}")
        if depth <= 0 and code.endswith(";"):
            items.append((field, cur))
            cur = None
    if cur is not None:
        raise MergeError("unterminated statement")
    return lines[0], items


def _norm(lines: list) -> str:
    return " ".join(" ".join(_code_part(x).split()) for x in lines)


def merge_matlab(texts: dict, name: str, base: str, gene: str) -> str:
    """One {name}_params(metabolizer) function from {phenotype: params.m text}."""
    texts = {ph: t.replace(f"{base}_params", f"{name}_params") for ph, t in texts.items()}
    head, ref_items = _m_items(texts[REFERENCE])
    ref_stmt = {f: ls for f, ls in ref_items if f}
    diffs: dict = {}
    for ph, t in texts.items():
        if ph == REFERENCE:
            continue
        _h, items = _m_items(t)
        fields = [f for f, _ in items if f]
        if fields != [f for f, _ in ref_items if f]:
            raise MergeError(f"{ph}: the MATLAB statements differ from the reference")
        for f, ls in items:
            if f and _norm(ls) != _norm(ref_stmt[f]):
                if f.startswith("__") or f == "name":
                    raise MergeError(f"{ph}: a non-parameter statement differs")
                diffs.setdefault(f, {})[ph] = ls
    if not diffs:
        raise MergeError("no parameter differs between the phenotypes")
    fname = head.split("=", 1)[1].strip().rstrip("()").strip()
    out = [f"function p = {fname}(metabolizer)"]
    body = [ln for _f, ls in ref_items for ln in ls]
    n_comment = 0
    while n_comment < len(body) and body[n_comment].lstrip().startswith("%"):
        n_comment += 1
    out += body[:n_comment]
    out += [f"%   PGx: metabolizer is the {gene} phenotype ({_CODES_DOC});",
            f"%   it selects {', '.join(sorted(diffs))}. A phenotype the paper gives no effect for",
            "%   runs the reference values.",
            f"  if nargin < 1, metabolizer = {DEFAULT}; end"]
    out += body[n_comment:]
    out.append("  switch metabolizer")
    for ph in STATUS_ORDER:
        lines = [ln for f in sorted(diffs) if ph in diffs[f] for ln in diffs[f][ph]]
        if lines:
            out.append(f"    case {_code(ph)}   % {LABELS.get(ph, ph)}")
            out += ["    " + ln for ln in lines]
    out.append("  end")
    out.append("  p.metabolizer = metabolizer;")
    out.append("end")
    return "\n".join(out) + "\n"


# ── runners ───────────────────────────────────────────────────────────────────

def _py_header(gene: str, name: str) -> str:
    return (f"import re\nimport sys\n\n"
            f"# The {gene} phenotype (Pharmacolibrary.Pharmacogenomics.PGx.MetabolizerStatus order):\n"
            f"# {_CODES_DOC}.\n"
            f"# python run_{name}.py 2   -> poor metaboliser; outputs {name}_Poor.csv/.json/.png\n"
            f"PHENOTYPES = {list(STATUS_ORDER)!r}\n"
            f"METABOLIZER = int(sys.argv[1]) if len(sys.argv) > 1 else {DEFAULT}\n")


def runner_sbml(text: str, base: str, name: str, gene: str) -> str:
    t = text.replace(base, name)
    load = 'r = te.loadSBMLModel(BASE + ".sbml")'
    if load not in t or "\nimport " not in t:
        raise MergeError("SBML runner has an unexpected shape")
    t = t.replace(load, 'xml = re.sub(r\'(<parameter\\b[^>]*\\bid="metabolizer"[^>]*\\bvalue=")[^"]*\',\n'
                        '             r"\\g<1>%d" % METABOLIZER, open(BASE + ".sbml").read())\n'
                        'r = te.loadSBMLModel(xml)\n'
                        'BASE += "_" + PHENOTYPES[METABOLIZER - 1]', 1)
    i = t.index("\nimport ") + 1
    return t[:i] + _py_header(gene, name) + t[i:]


def runner_cellml(text: str, base: str, name: str, gene: str) -> str:
    t = text.replace(base, name)
    load = 'model = lc.Parser().parseModel(open(BASE + ".cellml").read())'
    if load not in t or "\nimport " not in t:
        raise MergeError("CellML runner has an unexpected shape")
    t = t.replace(load, '_text = re.sub(r\'(<variable name="metabolizer" units="dimensionless" '
                        'initial_value=")[^"]*\',\n'
                        '               r"\\g<1>%d" % METABOLIZER, open(BASE + ".cellml").read())\n'
                        'model = lc.Parser().parseModel(_text)\n'
                        'BASE += "_" + PHENOTYPES[METABOLIZER - 1]', 1)
    i = t.index("\nimport ") + 1
    return t[:i] + _py_header(gene, name) + t[i:]


def runner_matlab(text: str, base: str, name: str, gene: str) -> str:
    t = text.replace(base, name)
    call = f"{name}_params()"
    if call not in t:
        raise MergeError("MATLAB runner has an unexpected shape")
    t = t.replace(call, f"{name}_params(metabolizer)")
    t = re.sub(rf"'{re.escape(name)}\.(png|csv|json)'",
               rf"['{name}_' phenotypes{{metabolizer}} '.\1']", t)
    lines = t.split("\n")
    k = 0
    while k < len(lines) and lines[k].startswith("%"):
        k += 1
    pre = [f"% metabolizer: the {gene} phenotype ({_CODES_DOC}).",
           f"% Set it before running, e.g.  metabolizer = 2; run_{name}  (default {DEFAULT}, the reference).",
           f"if ~exist('metabolizer', 'var'), metabolizer = {DEFAULT}; end",
           "phenotypes = {" + ", ".join(f"'{s}'" for s in STATUS_ORDER) + "};"]
    return "\n".join(lines[:k] + pre + lines[k:])


# ── per drug ──────────────────────────────────────────────────────────────────

def _emit(fmt: str, drug: str, uid: str, rec: dict, out: Path, tstop: float) -> None:
    """Run one format's own emitter on one record into *out*, quietly."""
    with contextlib.redirect_stdout(io.StringIO()):
        if fmt == "sbml":
            from pharmacolib.export.sbml import export_drug
            export_drug(drug, out_root=out, tstop=tstop, records={uid: rec})
        elif fmt == "cellml":
            from pharmacolib.export.cellml import export_drug
            export_drug(drug, out_root=out, tstop=tstop, records={uid: rec})
        else:
            from pharmacolib.export.matlab import export_drug
            export_drug(drug, out_root=out, tstop=tstop, records={uid: rec})


def _write(f: Path, text: str) -> bool:
    if f.is_file() and f.read_text(encoding="utf-8") == text:
        return False
    f.parent.mkdir(parents=True, exist_ok=True)
    f.write_text(text, encoding="utf-8")
    return True


def _payload_order(mroot: Path, base: str) -> list | None:
    try:
        block = json.loads((mroot / "fmu_params" / f"{base}_params.json").read_text())["pgx"]
        return list(block.get("order") or [])
    except (OSError, ValueError, KeyError, TypeError):
        return None


def export_drug(drug: str, *, records: dict | None = None, tstop: float = 24.0) -> dict:
    """Write SBML / CellML / MATLAB for every PGx model of *drug* whose PK record is build-able.
    Returns {pgx model id: {format: 'written' | 'unchanged' | 'refused: …' | 'not emitted'}}."""
    from pharmacolib.pk.bundle import pgx_base
    from pharmacolib.pk.engineer_agent import check_pk_params, slugify
    from pharmacolib.pk.model_id import pk_model_id
    drug_dir = paths.find_drug_dir(slugify(drug))
    if drug_dir is None:
        return {}
    mroot = drug_dir / "models"
    pgx_dir = mroot / "modelica" / "pgx"
    mos = sorted(pgx_dir.glob("*_PGx_*.mo")) if pgx_dir.is_dir() else []
    if not mos:
        return {}
    if records is None:
        with contextlib.redirect_stdout(io.StringIO()):
            records = check_pk_params(drug) or {}
    by_id = {pk_model_id(drug, u.partition("::")[0], u.partition("::")[2] or "unspecified"): u
             for u in records}
    result: dict = {}
    for mo in mos:
        name, base = mo.stem, pgx_base(mo.stem)
        uid = by_id.get(base)
        if uid is None:
            continue                 # a curated or retired base: no record to vary
        split = phenotype_records(drug_dir, uid, records[uid])
        if split is None:
            continue
        gene = name.rpartition("_PGx_")[2]
        if re.sub(r"[^A-Za-z0-9]", "", split["gene"]) != gene:
            continue
        variants = split["records"]
        order = _payload_order(mroot, base)
        if order:
            variants = {ph: v for ph, v in variants.items() if ph in order}
        if len(variants) < 2:
            continue
        res = result[name] = {}
        with tempfile.TemporaryDirectory() as td:
            tmp = Path(td)
            for fmt in ("sbml", "cellml", "matlab"):
                for ph, (rec, _applied) in variants.items():
                    try:
                        _emit(fmt, drug, uid, rec, tmp / fmt / ph, tstop)
                    except Exception as e:                     # noqa: BLE001
                        res[fmt] = f"refused: {ph} emitter failed ({type(e).__name__}: {e})"
                        break
            jobs = (
                ("sbml", "sbml", f"{base}.sbml", f"run_{base}.py", mroot / "sbml",
                 f"{name}.sbml", lambda t: merge_sbml(t, name, split["gene"]), runner_sbml),
                ("cellml", "cellml", f"{base}.cellml", f"run_{base}.py", mroot / "cellml",
                 f"{name}.cellml", lambda t: merge_cellml(t, name, base, split["gene"]), runner_cellml),
                ("matlab", "matlab/ode", f"{base}_params.m", f"run_{base}.m", mroot / "matlab" / "ode",
                 f"{name}_params.m", lambda t: merge_matlab(t, name, base, split["gene"]), runner_matlab),
                ("matlab_simbio", "matlab/simbiology", f"{base}_params.m", f"run_{base}.m",
                 mroot / "matlab" / "simbiology", f"{name}_params.m",
                 lambda t: merge_matlab(t, name, base, split["gene"]), runner_matlab),
            )
            for key, sub, src, run, dest, out_name, merge, runner in jobs:
                emitted = "matlab" if key.startswith("matlab") else key
                stale_files = (dest / out_name, dest / f"run_{name}{Path(run).suffix}")
                if str(res.get(emitted, "")).startswith("refused"):
                    res[key] = res[emitted]
                    for stale in stale_files:     # an earlier run's merge is not this model
                        stale.unlink(missing_ok=True)
                    continue
                parts = {ph: tmp / emitted / ph / Path(sub).relative_to(emitted) / src
                         if sub != emitted else tmp / emitted / ph / src for ph in variants}
                if not all(p.is_file() for p in parts.values()):
                    res[key] = "not emitted"          # SimBiology for a parent–metabolite network
                    for stale in (dest / out_name, dest / f"run_{name}{Path(run).suffix}"):
                        stale.unlink(missing_ok=True)
                    continue
                try:
                    merged = merge({ph: p.read_text(encoding="utf-8") for ph, p in parts.items()})
                    run_text = runner(parts[REFERENCE].with_name(run).read_text(encoding="utf-8"),
                                      base, name, split["gene"])
                except MergeError as e:
                    res[key] = f"refused: {e}"
                    # Atomoxetine Tobin_2026: refused once its phenotypes stopped differing, the
                    # 14 Nov merge stayed and was checked and bundled as current output
                    for stale in stale_files:
                        stale.unlink(missing_ok=True)
                    continue
                w = _write(dest / out_name, merged)
                w |= _write(dest / f"run_{name}{Path(run).suffix}", run_text)
                if key.startswith("matlab"):         # the solver files the runner calls
                    for shared in parts[REFERENCE].parent.glob("*.m"):
                        if not shared.name.startswith(("run_", base)) and not (dest / shared.name).is_file():
                            _write(dest / shared.name, shared.read_text(encoding="utf-8"))
                res[key] = "written" if w else "unchanged"
    return result


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    g = ap.add_mutually_exclusive_group(required=True)
    g.add_argument("--drug")
    g.add_argument("--source")
    a = ap.parse_args()
    drugs = [a.drug] if a.drug else [paths.entity_name(x) for x in paths.resolve_source_dirs(a.source) if x]
    for drug in drugs:
        for mid, res in export_drug(drug).items():
            print(f"[pgx_formats] {mid}: " + ", ".join(f"{k} {v}" for k, v in res.items()))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
