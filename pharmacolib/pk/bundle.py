"""Package the engineer's model files into the download bundles the docs site serves.

The engineer emits one model per format into the drug's KB directory, each named for the
record's model_id:

    knowledgebase/drugs/drug_tolvaptan/models/
        modelica/    Tolvaptan_Lanke2019_reference.mo  run_….py  ….deviation.json
        matlab/ode/  Tolvaptan_Lanke2019_reference_params.m  run_….m
        matlab/simbiology/ …          sbml/ ….sbml  run_….py        cellml/ ….cellml  run_….py

Those are the canonical artifacts and stay where they are. This packages a copy of each
format as a self-contained zip and writes it where the record's page looks for it:

    docs/drugs/drug_tolvaptan/Tolvaptan_Lanke2019_reference/
        Tolvaptan_Lanke2019_reference_modelica.zip …

Each archive holds the model source, its run script, and a generated README explaining both.
The same README is kept in the KB beside the files it describes, as {id}.README.md in the
format's directory (models/sbml/Tolvaptan_Lanke2019_reference.README.md); in the archive it is
README.md. Both come from one string in bundle_record, so they cannot disagree.
Nothing registers a bundle anywhere: docs/build.py globs the directory, so writing the file
publishes it (see docs/MODEL_BUNDLES.md).

    python -m pharmacolib.pk.bundle --drug tolvaptan
    python -m pharmacolib.pk.bundle --source ddd --dry-run
    python -m pharmacolib.pk.bundle --source all --kb-readmes-only     # KB READMEs, no zips

Runs by itself, so bundles can be rebuilt from KB files already on disk without re-running the
engineer — which for Modelica means OpenModelica and an LLM call per record.
"""
from __future__ import annotations

import argparse
import io
import json
import os
import re
import zipfile
from dataclasses import dataclass
from pathlib import Path

from pharmacolib import paths
from pharmacolib.docs.build import _page_dir, _slug

# Every entry gets the same timestamp so that repackaging unchanged inputs produces
# byte-identical bytes — otherwise every run rewrites every zip with a new mtime, and a
# published site shows hundreds of "changed" downloads that are not.
ZIP_EPOCH = (1980, 1, 1, 0, 0, 0)


@dataclass(frozen=True)
class Format:
    key: str                  # the suffix docs/build.py looks for: {model_id}_{key}.zip
    label: str
    subdir: tuple             # under the drug's models/ directory
    source: str               # the model file; no bundle without it
    extras: tuple             # run script, reports — packaged when present
    toolchain: str            # what the reader needs installed
    how_to_run: str
    # Files shared by every model of this format, not named for the record. The MATLAB run
    # script calls simulate_pk / build_sb_pk, so a bundle without them is a script that errors
    # on its first line. They are also what pruning must never delete.
    shared: tuple = ()


FORMATS = (
    Format("modelica", "Modelica", ("modelica",), "{id}.mo",
           ("run_{id}.py", "{id}.deviation.json"),
           "OpenModelica (or Dymola) plus the Pharmacolibrary Modelica library, which the "
           "model's base class comes from: https://github.com/digital-biosystems/Pharmacolibrary",
           "python run_{id}.py    # OMPython; writes {id}.csv/.json/.png\n"
           "#\n"
           "# The runner resolves the library through PHARMACOLIBRARY_MO (a path list to the\n"
           "# library's package.mo). Set it if the baked-in default does not exist here:\n"
           "export PHARMACOLIBRARY_MO=/path/to/Pharmacolibrary/package.mo"),
    Format("fmi", "FMI 2.0 (FMU)", ("fmu_params",), "{id}_params.json",
           ("run_{id}.py",),
           "Python with fmpy (pip install fmpy matplotlib), or any FMI 2.0 tool.",
           "python run_{id}.py    # needs the shared template FMU beside it — second link "
           "on this record's page, or --fmu PATH"),
    Format("matlab", "MATLAB (pure)", ("matlab", "ode"), "{id}_params.m",
           # {id}_rhs.m: a model with its own right-hand side (a curated exemplar, its PGx
           # scenario) instead of the shared solver files
           ("run_{id}.m", "{id}_rhs.m"),
           "MATLAB (no toolbox required — plain ode15s).",
           "run_{id}        % in MATLAB, from this directory",
           shared=("pk_rhs.m", "simulate_pk.m", "network_rhs.m", "simulate_network.m")),
    Format("matlab_simbio", "MATLAB (SimBiology)", ("matlab", "simbiology"), "{id}_params.m",
           ("run_{id}.m",),
           "MATLAB with the SimBiology toolbox.",
           "run_{id}        % in MATLAB, from this directory",
           shared=("build_sb_pk.m", "simulate_sb.m")),
    Format("sbml", "SBML", ("sbml",), "{id}.sbml",
           ("run_{id}.py",),
           "Python with libroadrunner (pip install libroadrunner matplotlib), or any "
           "SBML-capable simulator — the model itself is plain SBML L3.",
           "python run_{id}.py"),
    Format("cellml", "CellML", ("cellml",), "{id}.cellml",
           ("run_{id}.py",),
           "Python with scipy and matplotlib; the runner integrates the model directly, so no "
           "CellML tooling is needed. OpenCOR opens the .cellml file as-is.",
           "python run_{id}.py"),
)

FORMATS_BY_KEY = {f.key: f for f in FORMATS}

# An FMI bundle has two shapes and one key. A model built on a generic base class ships only
# its PARAMETERS: the reader downloads the shared template FMU once (0.46 MB) and the payload
# is under a kilobyte, instead of a 1.22 MB near-duplicate binary per model. A model with no
# generic template — PK_General_Linear, whose compartment count is structural and so cannot be
# a runtime parameter — still ships its own compiled .fmu.
#
# Both shapes write {id}_fmi.zip, so the page link, the pruner and the docs table need no
# special case; only the CONTENTS differ. The first shape that exists on disk wins.
FMI_VIEWS = (
    (("fmu_params",), "{id}_params.json", ("run_{id}.py",)),
    (("fmu",),        "{id}.fmu",         ("run_{id}.py",)),
)


# The engineer's PD exposure-response sweeps (pk.engineer_pd) live in models/modelica/pd/,
# one directory down from the PK models, with the same {id}.mo + {id}.deviation.json shape
# and no run script (a sweep needs no OpenModelica run: the curve is its own check). The
# other formats (sbml, cellml, matlab/ode — export.pd_sweep) share the PK directories.
MODELICA_VIEWS = (
    (("modelica",),       "{id}.mo", ("run_{id}.py", "{id}.deviation.json")),
    (("modelica", "pd"),  "{id}.mo", ("{id}.deviation.json", "{id}.biomarker.json")),
    # pk.engineer_pgx: {pk_id}_PGx_{gene}.mo extends the PK model with the phenotype as a
    # parameter; the archive carries the PK model it extends (pgx_base below)
    (("modelica", "pgx"), "{id}.mo", ()),
    # export.curated: a hand-authored exemplar, verbatim, with its OMPython runner. Its other
    # formats sit in the shared directories under its own id (curated_ids keeps them from
    # every prune), so one packager and one README writer serve every model.
    (("curated",),        "{id}.mo", ("run_{id}.py",)),
)


def pgx_base(model_id: str) -> str | None:
    """The PK model a PGx model ({pk_id}_PGx_{gene}) extends, else None."""
    base, sep, _gene = model_id.rpartition("_PGx_")
    return base if sep and base else None


def format_views(fmt: Format, *, curated: bool = False):
    """(subdir, source, extras) pairs to look for — more than one for FMI and Modelica. A
    curated exemplar's FMI download is its authored model compiled (models/fmu/) when that was
    built, before the template payload the web simulator reads."""
    if fmt.key == "fmi":
        return FMI_VIEWS[::-1] if curated else FMI_VIEWS
    if fmt.key == "modelica":
        return MODELICA_VIEWS
    return ((fmt.subdir, fmt.source, fmt.extras),)


def models_root(drug: str) -> Path | None:
    d = paths.find_drug_dir(_slug(drug))
    return (d / "models") if d else None


def bundle_dir(drug: str, model_id: str, docs_dir: Path) -> Path:
    return Path(docs_dir) / "drugs" / _page_dir(_slug(drug)) / model_id


def _readme_pgx(drug: str, model_id: str, base: str, fmt: Format, files: list,
                mroot: Path) -> str:
    """README of a PGx model's archive (pk.engineer_pgx): the PK model with a gene's phenotype
    as its one parameter."""
    gene = model_id.rpartition("_PGx_")[2]
    try:
        payload = json.loads((mroot / "fmu_params" / f"{model_id}_params.json").read_text())
    except (OSError, ValueError):
        payload = {}
    curated = (payload.get("pgx") or {}).get("baseline_status") == "curated"
    runner = model_id if payload.get("pgx") else base
    reference = "curated PK reference" if curated else "extracted PK model"
    L = [f"# {drug} — `{model_id}`", "",
         f"The population-PK model `{base}` with the {gene} metabolizer phenotype as a parameter. "
         "The paper states the gene's effect on its model's parameters; per phenotype those "
         "parameters — and every parameter the model derives from them — take the values the "
          f"paper's effect gives. Normal reproduces the {reference}, including its parameters and regimen.", "",
         "## Files", ""]
    for f in files:
        if f.name == f"{model_id}.mo":
            parent = f"the shared `{payload.get('template')}` template with curated baseline bindings" if curated else f"`{base}`"
            L.append(f"- `{f.name}` — the PGx model: extends {parent}; `metabolizer` "
                     "(Pharmacolibrary.Pharmacogenomics.PGx.MetabolizerStatus) indexes the "
                     "per-phenotype value of each parameter the gene changes")
        elif f.name == f"{base}.mo":
            L.append(f"- `{f.name}` — the population-PK model it extends (the reference phenotype)")
        elif f.name.endswith("_params.json"):
            L.append(f"- `{f.name}` — the model's parameters for the shared template FMU; its "
                     "`pgx` block holds the parameter set of each phenotype")
        elif f.name in (f"{model_id}.sbml", f"{model_id}.cellml", f"{model_id}_params.m"):
            L.append(f"- `{f.name}` — the PGx model: the population-PK model `{base}` with a "
                     "`metabolizer` parameter that selects the per-phenotype value of each "
                     "parameter the gene changes")
        elif f.name.startswith("run_"):
            L.append(f"- `{f.name}` — run script: simulates one phenotype and writes its "
                     "concentration-time course")
        elif f.name in fmt.shared:
            L.append(f"- `{f.name}` — shared solver code the run script calls")
        else:
            L.append(f"- `{f.name}`")
    L += ["", "## Running it", ""]
    if fmt.key == "modelica":
        load = f'loadFile("{model_id}.mo");' if curated else f'loadFile("{base}.mo"); loadFile("{model_id}.mo");'
        L += ["OpenModelica plus the Pharmacolibrary Modelica library "
               "(https://github.com/digital-biosystems/Pharmacolibrary). Load the library, then " +
              (f"`{model_id}.mo`" if curated else f"`{base}.mo`, then `{model_id}.mo`")
              + ", and simulate with the phenotype as an override "
              "(1 Unknown, 2 Poor, 3 Intermediate, 4 Normal, 5 Rapid, 6 Ultra):", "", "```",
              "loadFile(\"/path/to/Pharmacolibrary/package.mo\");",
              load,
              f"simulate({model_id}, simflags=\"-override=metabolizer=2\");   // Poor metabolizer",
              "```"]
    elif fmt.key in ("sbml", "cellml"):
        L += [fmt.toolchain, "", "The model has a `metabolizer` parameter (1 Unknown, 2 Poor, "
              "3 Intermediate, 4 Normal, 5 Rapid, 6 Ultra; default 4, the reference); the runner "
              "takes it as its argument:", "", "```",
              f"python run_{model_id}.py      # Normal metabolizer (reference)",
              f"python run_{model_id}.py 2    # Poor metabolizer -> {model_id}_Poor.csv/.json/.png",
              "```"]
    elif fmt.key in ("matlab", "matlab_simbio"):
        L += [fmt.toolchain, "", f"`{model_id}_params(metabolizer)` returns the parameter set of a "
              "phenotype (1 Unknown, 2 Poor, 3 Intermediate, 4 Normal, 5 Rapid, 6 Ultra; default 4, "
              "the reference). The run script uses `metabolizer` from the workspace:", "", "```",
              f"metabolizer = 2; run_{model_id}    % Poor metabolizer -> {model_id}_Poor.png/.csv/.json",
              "```"]
    else:
        L += ["Python with fmpy, or any FMI 2.0 tool, with the shared template FMU (linked on the "
              "record's page). Apply `parameters`, then overwrite them with "
              "`pgx.phenotypes[<phenotype>]` for the phenotype you want:", "", "```",
              f"python run_{runner}.py    # the reference phenotype",
              "```"]
    origin = ("PGx scenarios combine a curated PK reference with source-derived phenotype effects. "
              if curated else "The model is a machine extraction of published parameters. ")
    L += ["", "---", "", "Generated by `pharmacolib.pk.bundle` from the Pharmacolibrary "
          "knowledge base. " + origin + "Not a clinically validated model.", ""]
    return "\n".join(L)


def _readme(drug: str, model_id: str, fmt: Format, files: list, mroot: Path) -> str:
    """A short README so an archive opened months later explains itself: what the model is,
    what each file does, and how to run it. Facts come from the deviation report the engineer
    wrote beside the model — never invented here."""
    base = pgx_base(model_id)
    if base and (mroot / "modelica" / "pgx" / f"{model_id}.mo").is_file():
        return _readme_pgx(drug, model_id, base, fmt, files, mroot)
    if (mroot / "curated" / f"{model_id}.mo").is_file():
        # a hand-authored exemplar: its README says so, from the spec the KB holds
        from pharmacolib.export import curated as C
        spec = C.kb_spec(drug, model_id)
        if spec is not None:
            return C.readme(fmt.key, C.build_system(spec, model_id), spec, drug, files)
    dev = {}
    for devf in (mroot / "modelica" / f"{model_id}.deviation.json",
                 mroot / "modelica" / "pd" / f"{model_id}.deviation.json",
                 mroot / "modelica" / "pd" / f"{model_id}.biomarker.json"):
        if devf.is_file():
            try:
                dev = json.loads(devf.read_text(encoding="utf-8"))
            except (json.JSONDecodeError, OSError):
                dev = {}
            break
    sweep = dev.get("kind") == "pd_sweep"
    biomarker = dev.get("kind") == "biomarker_turnover"
    # a toxin retention function (TK_Retention): body burden in pools, not a concentration
    retention = any(str((d or {}).get("kind") or (d or {}).get("id") or "") == "retention_function"
                    for d in (dev.get("deviations") or []) if isinstance(d, dict))

    L = [f"# {drug} — `{model_id}`", ""]
    if biomarker:
        model = dev.get("model") or {}
        driver = model.get("driver") or {}
        kin = model.get("biomarker_kinetics") or {}
        effects = model.get("drug_effects") or []
        L += [f"A biomarker-turnover response model for `{dev.get('record')}`. It keeps the "
              f"endogenous analyte kinetics separate from {len(effects)} perturbing-drug effect "
              f"block(s). Driver tier: `{driver.get('tier', 'none')}`.", "",
              f"- **response:** {(kin.get('biomarker') or {}).get('name') or 'biomarker'}",
              f"- **driver:** {driver.get('driver_compound') or '(not linked)'}",
              "", "## Linked blocks", "",
              f"- **kinetics:** {', '.join(sorted((kin.get('parameters') or {}).keys())) or 'incomplete'}"]
        for effect in effects:
            L.append(f"- **effect:** {effect.get('perturbing_drug') or 'unspecified'} — "
                     f"{effect.get('mechanism') or 'turnover'} / "
                     f"{effect.get('target_process') or 'target process not resolved'}")
        L.append("")
    elif sweep:
        L += [f"A PD exposure-response curve ({dev.get('family')}: `response = {dev.get('ss_form')}`) "
              f"extracted from the literature and emitted as {fmt.label}. It is a STATIC map, not a "
              f"time course: the model sweeps the exposure (simulated time stands in for it, one "
              f"paper unit per second) and evaluates the response along the way. The record page "
              f"it came from carries the parameter table, its provenance and the closed-form check "
              f"points.", ""]
    elif retention:
        L += [f"A toxicokinetic retention function extracted from the literature and emitted as "
              f"{fmt.label}: the intake divides into retention pools that each clear with their "
              f"own biological half-time, and the output is the body burden. It is generated from "
              f"one paper's reported parameters; the record page it came from carries the "
              f"parameter table, its provenance and its validation.", ""]
    else:
        L += [f"A population-PK model extracted from the literature and emitted as {fmt.label}. "
              f"It is generated from one paper's reported parameters for one population; the record "
              f"page it came from carries the parameter table, its provenance and its validation.", ""]

    facts = []
    if dev.get("measured_compound"):
        facts.append(f"- **measured compound:** {dev['measured_compound']}")
    if dev.get("parameterization"):
        facts.append(f"- **parameterization:** {dev['parameterization']}")
    if sweep:
        drv, resp = dev.get("driver") or {}, dev.get("response") or {}
        facts.append(f"- **response:** {resp.get('name') or resp.get('abbrev')} [{resp.get('unit') or '-'}]")
        facts.append(f"- **driver:** {drv.get('compound')} ({drv.get('kind')})")
        if dev.get("mechanism"):
            facts.append(f"- **indirect-response type:** {dev['mechanism']}")
        cp = dev.get("check_points") or {}
        if cp:
            facts.append("- **check points (SI response):** "
                         + ", ".join(f"{k} = {v:.4g}" for k, v in cp.items() if isinstance(v, (int, float))))
    if facts:
        L += facts + [""]

    L += ["## Files", ""]
    for f in files:
        if f.name == f"{model_id}.deviation.json":
            what = "machine-readable record of how the model departs from the paper"
        elif f.name.startswith("run_"):
            what = ("run script — simulates the model and writes the body-burden time course"
                    if retention else
                    "run script — simulates the model and writes the concentration-time course")
        elif f.name.endswith("_params.m"):
            what = "the model: parameters and the ODE system"
        elif f.name in fmt.shared:
            what = "shared solver code the run script calls"
        else:
            what = "the model source"
        L.append(f"- `{f.name}` — {what}")
    L += ["", "## Running it", "", f"{fmt.toolchain}", "", "```bash",
          fmt.how_to_run.format(id=model_id), "```", ""]

    devs = dev.get("deviations") or []
    if devs:
        L += ["## Known deviations from the paper", "",
              "Read these before using the output as a replication:", ""]
        for d in devs:
            L.append(f"- **{d.get('kind', 'deviation')}** — {d.get('detail', '')}")
        L.append("")

    L += ["---", "",
          f"Generated by `pharmacolib.pk.bundle` from the Pharmacolibrary knowledge "
          f"base. The model is a machine extraction of published parameters, not a "
          f"clinically validated model.", ""]
    return "\n".join(L)


def _zip_bytes(files: list, readme: str) -> bytes:
    buf = io.BytesIO()
    with zipfile.ZipFile(buf, "w", zipfile.ZIP_DEFLATED, compresslevel=9) as z:
        for f in sorted(files, key=lambda p: p.name):
            info = zipfile.ZipInfo(f.name, date_time=ZIP_EPOCH)
            info.compress_type = zipfile.ZIP_DEFLATED
            info.external_attr = 0o644 << 16
            z.writestr(info, f.read_bytes())
        info = zipfile.ZipInfo("README.md", date_time=ZIP_EPOCH)
        info.compress_type = zipfile.ZIP_DEFLATED
        info.external_attr = 0o644 << 16
        z.writestr(info, readme.encode("utf-8"))
    return buf.getvalue()


# The archive's README.md is also kept in the knowledge base, beside the files it describes:
# {id}.README.md in the format's directory (models/sbml/Tolvaptan_Lanke2019_base.README.md),
# named for the model like its {id}.deviation.json, so the engineer's prune (a file whose stem
# is no current model id goes) and the research dataset (which ships models/ as it is) treat it
# like every other per-record file. bundle_record writes both from one string, so the KB copy
# and the download cannot disagree; in the archive it keeps the name README.md.
KB_README = "{id}.README.md"
_KB_README_SUFFIX = KB_README.format(id="")


def _record_formats(drug: str, model_id: str, mroot: Path):
    """(fmt, fdir, files) for every format: fdir is the directory holding the format's model
    file and files what its archive packages, or (fmt, None, None) when *model_id* has no
    model file in that format."""
    base = pgx_base(model_id) if (mroot / "modelica" / "pgx" / f"{model_id}.mo").is_file() else None
    # Curated PGx scenarios have their own payload; legacy inherited models share the PK one.
    pgx_payload = model_id if base and (mroot / "fmu_params" / f"{model_id}_params.json").is_file() else base
    curated = (mroot / "curated" / f"{model_id}.mo").is_file()
    for fmt in FORMATS:
        # SBML, CellML and MATLAB of a PGx model (export.pgx_formats) carry the phenotype as a
        # parameter of their own; a format it could not write (SimBiology for a parent–
        # metabolite network) has no source and is reported as absent
        for subdir, source, extras in format_views(fmt, curated=curated):
            fdir = mroot.joinpath(*subdir)
            # a PGx model's FMI download is the PK model's payload — it carries the
            # per-phenotype parameter sets (payload['pgx']) the simulator and driver read
            src = fdir / source.format(id=pgx_payload if (base and fmt.key == "fmi") else model_id)
            if src.is_file():
                break
        else:
            yield fmt, None, None
            continue
        shared = fmt.shared
        if fmt.key == "matlab":
            # a parent–metabolite network (export.network) runs on its own solver files;
            # a mammillary model keeps exactly the two it always had
            net = "p.kind  = 'network'" in src.read_text(encoding="utf-8", errors="replace")
            shared = tuple(sh for sh in shared if ("network" in sh) == net)
        rid = pgx_payload if (base and fmt.key == "fmi") else model_id
        if shared and (fdir / f"{rid}_rhs.m").is_file():
            # a model with its own right-hand side (a curated exemplar, its PGx scenario) calls
            # none of the shared solver files. (A PD sweep's MATLAB script calls none either,
            # but its archives still carry them: changing that rewrites 781 archives.)
            shared = ()
        files = ([src] + [fdir / e.format(id=rid) for e in extras]
                 + [fdir / sh for sh in shared])
        if base and fmt.key == "modelica":
            pk_mo = mroot / "modelica" / f"{base}.mo"           # the class it extends
            if pk_mo.is_file():
                files.append(pk_mo)
        files = [f for f in files if f.is_file()]
        if fmt.key == "modelica":
            # A biomarker composite can instantiate the PK model that supplies its driver.
            # Include that canonical source in the download so the composite is compilable
            # outside the KB as well.
            bio_report = mroot / "modelica" / "pd" / f"{model_id}.biomarker.json"
            if bio_report.is_file():
                try:
                    bio = json.loads(bio_report.read_text(encoding="utf-8"))
                    model = bio.get("model") or {}
                    drivers = [model.get("driver") or {}] + [
                        e.get("driver") or {} for e in (model.get("drug_effects") or [])]
                    for driver in drivers:
                        pkid = driver.get("pk_model_id")
                        pk_source = mroot / "modelica" / f"{pkid}.mo" if pkid else None
                        if pk_source and pk_source.is_file() and pk_source not in files:
                            files.append(pk_source)
                except (OSError, ValueError):
                    pass
        yield fmt, fdir, files


def write_kb_readme(fdir: Path, model_id: str, text: str, *, dry_run: bool = False) -> str:
    """Write the archive's README into the KB as fdir/{id}.README.md. Returns
    'written' | 'unchanged' | 'would write'."""
    dest = fdir / KB_README.format(id=model_id)
    if dest.is_file() and dest.read_text(encoding="utf-8") == text:
        return "unchanged"
    if dry_run:
        return "would write"
    dest.write_text(text, encoding="utf-8")
    return "written"


def _remove_kb_readmes(mroot: Path, fmt: Format, model_id: str, *, dry_run: bool) -> list:
    """Delete {id}.README.md from every directory of a format the model is no longer in."""
    gone = []
    for subdir, _source, _extras in format_views(fmt, curated=False):
        f = mroot.joinpath(*subdir) / KB_README.format(id=model_id)
        if f.is_file():
            gone.append(f)
            if not dry_run:
                f.unlink()
    return gone


def bundle_record(drug: str, model_id: str, *, docs_dir: Path,
                  dry_run: bool = False) -> dict:
    """Package every format that has a model file for *model_id*, and keep each archive's
    README in the KB beside the model (KB_README). Returns
    {format_key: ('written'|'unchanged'|'would write', path)}."""
    mroot = models_root(drug)
    if mroot is None or not mroot.is_dir():
        return {}

    out = {}
    if not dry_run:
        # The FMI archive packages the payload: one written from an older .mo would ship the
        # old values beside the new model (export.fmu.payload_is_stale).
        from pharmacolib.export.fmu import payload_is_stale, write_param_payload
        if payload_is_stale(mroot.parent, model_id):
            write_param_payload(mroot.parent, model_id)
            print(f"[bundle] {model_id}: payload rewritten from its current .mo")
    for fmt, fdir, files in _record_formats(drug, model_id, mroot):
        if fdir is None:
            # this format is not emitted for this record (any more): an archive left from an
            # earlier build would offer a model the record no longer has — a PK_3M model's
            # SimBiology archive was the parent-only model of the build before (export.network)
            _remove_kb_readmes(mroot, fmt, model_id, dry_run=dry_run)
            stale = bundle_dir(drug, model_id, docs_dir) / f"{model_id}_{fmt.key}.zip"
            if stale.is_file():
                if not dry_run:
                    stale.unlink()
                out[fmt.key] = ("would remove" if dry_run else "removed", stale)
            continue
        readme = _readme(drug, model_id, fmt, files, mroot)
        write_kb_readme(fdir, model_id, readme, dry_run=dry_run)
        data = _zip_bytes(files, readme)
        dest = bundle_dir(drug, model_id, docs_dir) / f"{model_id}_{fmt.key}.zip"

        if dest.is_file() and dest.read_bytes() == data:
            out[fmt.key] = ("unchanged", dest)
            continue
        if dry_run:
            out[fmt.key] = ("would write", dest)
            continue
        dest.parent.mkdir(parents=True, exist_ok=True)
        dest.write_bytes(data)
        out[fmt.key] = ("written", dest)
    return out


def kb_readmes(drug: str, *, dry_run: bool = False) -> dict:
    """Write every model's KB_README without packaging anything (the backfill, and a check that
    the KB copies are current). Returns {'written'|'unchanged'|'would write'|'removed'|
    'would remove': count}."""
    mroot = models_root(drug)
    counts: dict = {}
    if mroot is None or not mroot.is_dir():
        return counts
    for mid in model_ids(drug):
        for fmt, fdir, files in _record_formats(drug, mid, mroot):
            if fdir is None:
                act = "would remove" if dry_run else "removed"
                for _ in _remove_kb_readmes(mroot, fmt, mid, dry_run=dry_run):
                    counts[act] = counts.get(act, 0) + 1
                continue
            act = write_kb_readme(fdir, mid, _readme(drug, mid, fmt, files, mroot),
                                  dry_run=dry_run)
            counts[act] = counts.get(act, 0) + 1
    for f in prune_kb_readmes(drug, dry_run=dry_run):
        act = "would remove" if dry_run else "removed"
        counts[act] = counts.get(act, 0) + 1
    return counts


def prune_kb_readmes(drug: str, *, dry_run: bool = False) -> list:
    """Delete KB_README files whose model is gone: one is kept only where _record_formats puts
    it for a current model id (model_ids, or a curated exemplar). Returns the files removed."""
    mroot = models_root(drug)
    if mroot is None or not mroot.is_dir():
        return []
    expected = set()
    for mid in model_ids(drug):
        for _fmt, fdir, _files in _record_formats(drug, mid, mroot):
            if fdir is not None:
                expected.add(fdir / KB_README.format(id=mid))
    curated = set(curated_ids(drug))
    gone = []
    dirs = {mroot.joinpath(*sub) for fmt in FORMATS for sub, _s, _e in format_views(fmt)}
    for fdir in sorted(dirs):
        if not fdir.is_dir():
            continue
        for f in sorted(fdir.glob("*" + _KB_README_SUFFIX)):
            if f in expected or f.name[:-len(_KB_README_SUFFIX)] in curated:
                continue
            gone.append(f)
            if not dry_run:
                f.unlink()
    return gone


def curated_ids(drug: str) -> list:
    """Model ids of the drug's hand-authored exemplars, from papers/_curatedv2.yaml.

    These are NOT emitted by the engineer, so model_ids() cannot see them — and without this
    the prune below deletes their bundles as stale. It did exactly that: a --source all run
    removed Clopidogrel_Jung2024/, taking six archives built from an authored model with it.
    """
    d = paths.find_drug_dir(_slug(drug))
    if d is None:
        return []
    f = d / "papers" / "_curatedv2.yaml"
    if not f.is_file():
        return []
    try:
        import yaml
        recs = yaml.safe_load(f.read_text(encoding="utf-8")) or {}
    except Exception:
        return []
    return [str(r.get("model_id")) for r in recs.values()
            if isinstance(r, dict) and r.get("model_id")]


def model_ids(drug: str) -> list:
    """Every model_id with a canonical Modelica model (.mo) for this drug, from the files.

    The .mo is the canonical model: SBML, CellML, MATLAB and FMU files are exports of it, so a
    record without a .mo has no model, whatever stale export files lie beside it (the 28 Sep and
    earlier builds left such files; they used to count as emitted and were packaged). Reading the
    directory rather than re-deriving ids from the KB records keeps packaging independent of the
    engineer's gating: whatever it decided to emit is what gets packaged, including a record it
    emitted on an earlier run. _needs_review/ is skipped — those models were quarantined for
    having core parameters left at library defaults, and a curve from a default looks like a
    measurement.
    """
    mroot = models_root(drug)
    if mroot is None or not mroot.is_dir():
        return []
    return sorted(_modelica_ids(mroot))


def _modelica_ids(mroot: Path) -> set:
    """Ids of the .mo models under models/modelica (PK, PD sweeps, PGx), not the quarantined."""
    ids = set()
    for subdir, source, _extras in MODELICA_VIEWS:
        fdir = mroot.joinpath(*subdir)
        if not fdir.is_dir():
            continue
        pre, _, post = source.partition("{id}")
        for f in fdir.glob(pre + "*" + post):
            if f.is_file() and f.parent.name != "_needs_review":
                ids.add(f.name[len(pre):len(f.name) - len(post)])
    return ids


# what the docs build writes into a record's bundle directory beside the archives
_RECORD_SIDECARS = ("_params.json", "_sim_controls.json", "_provenance.json", ".svg")


def prune_bundles(drug: str, keep: list, *, docs_dir: Path, dry_run: bool = False) -> list:
    """Delete bundle directories under the drug card whose model is no longer emitted.

    Without this a re-run that drops a record leaves its archives on the site forever, still
    downloadable, with no page linking them. Only directories holding nothing but the record's
    own generated files are touched — its .zip archives and the `{id}_params.json`,
    `{id}_sim_controls.json`, `{id}_provenance.json` and `{id}.svg` the docs write beside them
    (a .zip-only rule kept every record directory written since those appeared: paroxetine
    Zhang_2025, dropped as olanzapine's model, still offered six downloads) — never a page,
    never anything else.
    """
    card = Path(docs_dir) / "drugs" / _page_dir(_slug(drug))
    if not card.is_dir():
        return []
    gone = []
    for d in sorted(card.iterdir()):
        if not d.is_dir() or d.name in keep:
            continue
        contents = list(d.iterdir())
        own = {f"{d.name}{sfx}" for sfx in _RECORD_SIDECARS}
        if not contents or any(not f.is_file() or (f.suffix != ".zip" and f.name not in own)
                               for f in contents):
            continue                       # not a bundle directory — leave it alone
        gone.append(d)
        if not dry_run:
            for f in contents:
                f.unlink()
            d.rmdir()
    return gone


def unlinked_ids(drug: str, ids: list, *, docs_dir: Path) -> list:
    """Emitted ids with no rendered page — bundles nothing can reach.

    Reported, not skipped: packaging must not depend on the docs having been built first. An
    id lands here when the engineer's output outlived the record that produced it (a stem
    renamed, a record re-keyed), which is worth seeing rather than silently packaging.
    """
    card = Path(docs_dir) / "drugs" / _page_dir(_slug(drug))
    if not card.is_dir():
        return []                          # card never built; nothing can be judged stale
    pages = {p.stem for p in card.glob("*.md")}
    # A PD sweep's page is the PD record's (pd_{stem}_{abbrev}.md), which links the sweep's
    # bundles by id — so an id mentioned inside any pd_*.md page is reachable.
    linked = set()
    for pg in card.glob("pd_*.md"):
        try:
            text = pg.read_text(encoding="utf-8")
        except OSError:
            continue
        linked |= {i for i in ids if i not in pages and f"/{i}/" in text}
    return [i for i in ids if i not in pages and i not in linked]


def prune_exports(drug: str, keep: list, *, dry_run: bool = False) -> list:
    """Delete emitted model files whose record id is no longer current.

    process_model_simulation_pk prunes only models/modelica/ — the MATLAB, SBML and CellML
    emitters have no equivalent, so a record that changes id leaves its old files in those
    three directories forever. They then look exactly like current output to model_ids(), and
    get packaged into bundles no page will ever link.

    Only files matching a format's own per-record patterns are considered, and only when their
    id is absent from *keep*. Shared solver code (pk_rhs.m, simulate_pk.m …) is named in the
    format, not per record, and is never a candidate.
    """
    mroot = models_root(drug)
    if mroot is None or not mroot.is_dir():
        return []
    # Hand-authored exemplars are never in an engineer run's id list, so every caller would
    # otherwise prune them: the 28 Sep --source all rebuild deleted the curated
    # fmu_params/Clopidogrel_Jung2024_params.json, and the page lost its simulator and diagram.
    # Kept here, not at each call site, so no caller can forget.
    keep = set(keep) | set(curated_ids(drug))
    gone = []
    for fmt in FORMATS:
      for subdir, source, extras in format_views(fmt):
        fdir = mroot.joinpath(*subdir)
        if not fdir.is_dir():
            continue
        wanted = {p for i in keep
                  for p in [source.format(id=i)] + [e.format(id=i) for e in extras]}
        patterns = [source] + list(extras)
        for f in sorted(fdir.glob("*")):
            if not f.is_file() or f.name in fmt.shared or f.name in wanted:
                continue
            # a PGx model ({pk}_PGx_{gene}) lives as long as its PK model: engineer runs list
            # PK ids only, and pruned clopidogrel's CYP2C19 model on every rebuild
            if "_PGx_" in f.name and f.name.split("_PGx_")[0] in keep:
                continue
            # does it look like per-record output of this format at all?
            for pat in patterns:
                pre, _, post = pat.partition("{id}")
                if f.name.startswith(pre) and f.name.endswith(post) and len(f.name) > len(pre + post):
                    gone.append(f)
                    if not dry_run:
                        f.unlink()
                    break
    return gone


def prune_orphan_exports(drug: str, *, dry_run: bool = False) -> list:
    """Delete every export (SBML, CellML, MATLAB, FMU parameters) that has no canonical .mo.

    All other formats are generated from the Modelica model, so an export whose id has no .mo
    under models/modelica (none, or only the quarantined _needs_review one) is a leftover of an
    older build. The shared MATLAB solver files go when no per-record MATLAB file is left, and
    a directory this empties is removed. Hand-authored exemplars (curated ids) are kept: they
    are exported by export.curated, not from a .mo. Returns the files removed.
    """
    mroot = models_root(drug)
    if mroot is None or not mroot.is_dir():
        return []
    keep = _modelica_ids(mroot) | set(curated_ids(drug))
    gone = []
    for fmt in FORMATS:
        if fmt.key == "modelica":
            continue
        for subdir, source, extras in format_views(fmt):
            fdir = mroot.joinpath(*subdir)
            if not fdir.is_dir():
                continue
            patterns = [source] + list(extras)
            wanted = {p for i in keep for p in [source.format(id=i)] + [e.format(id=i) for e in extras]}
            left = False
            for f in sorted(fdir.glob("*")):
                if not f.is_file() or f.name in fmt.shared:
                    continue
                if f.name in wanted or ("_PGx_" in f.name and f.name.split("_PGx_")[0] in keep):
                    left = True
                    continue
                for pat in patterns:
                    pre, _, post = pat.partition("{id}")
                    if f.name.startswith(pre) and f.name.endswith(post) and len(f.name) > len(pre + post):
                        gone.append(f)
                        if not dry_run:
                            f.unlink()
                        break
                else:
                    left = left or f.suffix != ".m"
            if not left:
                for name in fmt.shared:
                    f = fdir / name
                    if f.is_file():
                        gone.append(f)
                        if not dry_run:
                            f.unlink()
    if not dry_run:
        for dirpath, _dn, _fn in os.walk(mroot, topdown=False):
            p = Path(dirpath)
            if p != mroot and not any(p.iterdir()) and p.name != "_needs_review":
                p.rmdir()
    return gone


def bundle_drug(drug: str, *, docs_dir: Path | None = None, dry_run: bool = False,
                quiet: bool = False, prune: bool = True,
                report_unlinked: bool = True) -> dict:
    """Package every emitted record of one drug. Returns {model_id: {fmt: (action, path)}}."""
    docs_dir = Path(docs_dir) if docs_dir else paths.docs_dir()
    if not dry_run:
        # the drug's About summary (pharmacolib.drug_about) into every model's
        # Documentation before it is packaged — annotation only, the equations are untouched
        from pharmacolib import drug_about
        d = paths.find_drug_dir("drug_" + re.sub(r"[^a-z0-9]+", "_", str(drug).lower()).strip("_"))
        if d is not None:
            drug_about.apply_models(d)
    if prune:
        # a KB README of a model that is gone (before the export prune, which reads any file
        # left in a MATLAB directory as a reason to keep its shared solver files)
        for f in prune_kb_readmes(drug, dry_run=dry_run):
            if not quiet:
                print(f"[bundle] {drug}: {'would remove' if dry_run else 'removed'} README of a "
                      f"model no longer emitted: {f.name}")
        # exports are made from the .mo; one without a .mo is a leftover and must not be packaged
        for f in prune_orphan_exports(drug, dry_run=dry_run):
            if not quiet:
                print(f"[bundle] {drug}: {'would remove' if dry_run else 'removed'} export "
                      f"without a .mo: {f.name}")
    ids = model_ids(drug)
    out = {}
    for mid in ids:
        res = bundle_record(drug, mid, docs_dir=docs_dir, dry_run=dry_run)
        if res:
            out[mid] = res
    if prune:
        # Curated exemplars are bundled by export.curated, not from models/modelica, so they
        # must be named here or the prune treats them as leftovers and deletes them.
        keep = list(out) + curated_ids(drug)
        for d in prune_bundles(drug, keep, docs_dir=docs_dir, dry_run=dry_run):
            print(f"[bundle] {drug}: {'would remove' if dry_run else 'removed'} stale "
                  f"bundle dir {d.name}/")
    orphans = unlinked_ids(drug, list(out), docs_dir=docs_dir) if report_unlinked else []
    if orphans:
        print(f"[bundle] {drug}: {len(orphans)} bundle(s) with NO rendered page — "
              f"engineer output that outlived its record: {', '.join(orphans[:4])}"
              + (" …" if len(orphans) > 4 else ""))
    if not quiet:
        n_w = sum(1 for r in out.values() for a, _ in r.values() if a != "unchanged")
        n_t = sum(len(r) for r in out.values())
        verb = "would write" if dry_run else "wrote"
        print(f"[bundle] {drug}: {len(out)} record(s), {n_t} bundle(s), {verb} {n_w}")
    return out


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--drug", help="one drug")
    ap.add_argument("--source", default="all", help="panel or group (default: all)")
    ap.add_argument("--docs-dir", help="docs site root (default: ./docs)")
    ap.add_argument("--dry-run", action="store_true", help="report; write nothing")
    ap.add_argument("--no-prune", action="store_true",
                    help="keep bundle directories whose model is no longer emitted")
    ap.add_argument("--verbose", action="store_true", help="list every bundle")
    ap.add_argument("--orphan-exports-only", action="store_true",
                    help="only delete the SBML/CellML/MATLAB/FMU-parameter files that have no "
                         "canonical .mo (and the shared MATLAB files when none is left); no bundling")
    ap.add_argument("--kb-readmes-only", action="store_true",
                    help="only write each model's README into the KB ({id}.README.md beside "
                         "its files) and remove those of models that are gone; no bundling")
    args = ap.parse_args()

    docs_dir = Path(args.docs_dir) if args.docs_dir else paths.docs_dir()
    dirs = paths.resolve_source_dirs(args.source, drug=args.drug)

    if args.kb_readmes_only:
        total: dict = {}
        for d in dirs:
            c = kb_readmes(paths.entity_name(d), dry_run=args.dry_run)
            for k, v in c.items():
                total[k] = total.get(k, 0) + v
            if c and args.verbose:
                print(f"  {paths.entity_name(d)}: {c}")
        print("KB READMEs: " + (", ".join(f"{k} {v}" for k, v in sorted(total.items())) or "none"))
        return 0

    if args.orphan_exports_only:
        n = drugs = 0
        for d in dirs:
            gone = prune_orphan_exports(paths.entity_name(d), dry_run=args.dry_run)
            n += len(gone)
            drugs += 1 if gone else 0
            if gone and args.verbose:
                print(f"  {paths.entity_name(d)}: {len(gone)}")
        print(f"{'would remove' if args.dry_run else 'removed'} {n} export file(s) without a .mo "
              f"in {drugs} drug(s)")
        return 0

    recs = bundles = wrote = 0
    for d in dirs:
        name = paths.entity_name(d)
        res = bundle_drug(name, docs_dir=docs_dir, dry_run=args.dry_run, quiet=True,
                          prune=not args.no_prune)
        for mid, fmts in res.items():
            recs += 1
            for key, (action, path) in sorted(fmts.items()):
                bundles += 1
                if action != "unchanged":
                    wrote += 1
                if args.verbose or (action != "unchanged" and not args.dry_run):
                    print(f"  {action:11s} {path.relative_to(docs_dir.parent)}")
                elif args.dry_run and action != "unchanged":
                    print(f"  {action:11s} {path.relative_to(docs_dir.parent)}")

    verb = "would write" if args.dry_run else "wrote"
    print(f"\n{recs} record(s), {bundles} bundle(s), {verb} {wrote}, "
          f"{bundles - wrote} unchanged")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
