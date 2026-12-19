#!/usr/bin/env python3
"""
export/pharmacolibrary_models.py — Pharmacolibrary 26.11, phase 2: the models the engineer
built from papers, into the drug's ATC package of the library.

Per drug (its PRIMARY ATC package: the first own ATC code the library has a package for):

  {Drug}_{Author}{Year}_{scenario}          PK models   (models/modelica/*.mo)
  {Drug}_{Author}{Year}_PD_{response}       PD models   (models/modelica/pd/*.mo)
  {Drug}_…_PGx_{gene}                       PGx models  (models/modelica/pgx/*.mo, extends its PK model)
  {Drug}                                    the default: an alias of the preferred PK model —
                                            replaces the 06/2025 GPT-generated model of that
                                            name; a hand-written {Drug} is left alone
  {Drug} in the drug's OTHER ATC packages   an alias of the primary package's {Drug}

WHERE. A drug whose ATC code has no level-5 package yet gets one, {code}_{Drug}, under the
code's existing level-3 package; a drug with no usable ATC code goes to
Drugs.Z_Unclassified.Z00_NoAtcCode.{Drug}; an entity of the toxin store goes to
NonDrugs.T_toxic_hazardous.{Name}. A package is created only for a drug with a model to put in
it, and a package this exporter leaves without any class is removed, with its package.order
entry (and its level-3 parent, if that is left empty too).

INDEX. Resources/Models/index.csv lists every model this exporter wrote: class path, kind,
KB entity, template, source paper (DOI, PMID), reviewer status (a PGx model: its PK model's),
its public verdict (status_vocab: Reproduces paper / Reproduces with caveats / Simulated),
record key, docs page and the pipeline revision that wrote it. A run replaces the rows of the entities it
processed and keeps the others.

GATE. A model goes in when the reviewer's final status is curated_candidate (it reproduces the
paper's reference values), accepted_with_caveats (it does, with an advisory note) or simulated
(it runs and passes every check, but the paper reported no value to compare it with — the
reviewers' rule since 2026-11-16, pk.review_restamp), its .mo exists, and — for a PGx model — its
PK model goes in too. A PK model built from a review's reference values (a secondary source, the
paper's own flag "built from REVIEW reference values") goes in as well since 2026-11-17: its card
names the source as such and the drug's default model is never one of them while a model from a
primary paper exists. A model whose review is needs_review (FLAGGED) goes in since 2026-12-01,
flagged: a "Needs review" box with the blocking reasons heads its Documentation (and the
default's, when no reviewed model of the drug exists), its index verdict is "Needs review", and
the default is never one while a reviewed model exists — unless a core parameter (Cl, Vd; PD E0,
Emax) took a library default. Rejected and quarantined models stay out.

Each model keeps its equations; its molar masses read Substances (MW = Substances.<Drug>.M,
MW_m1 = Substances.<Drug>.<Metabolite>.M), and its Documentation becomes a card for a library
user: what the model is, the source paper, the parameters as the paper reports them, the drug
summary, the reviewer's verdict and the record's page on the docs site. Every generated file
carries a revision naming this exporter; a re-run removes the ones it no longer writes, and
never touches a file without that mark.

    python -m pharmacolib.export.pharmacolibrary_models --lib ~/Projects/Pharmacolibrary --source ddd [--dry-run]
    python -m pharmacolib.export.pharmacolibrary_models --lib ~/Projects/Pharmacolibrary --source toxins
"""
from __future__ import annotations

import argparse
import os
import csv
import html
import json
import re
import subprocess
from datetime import date
from pathlib import Path

import yaml

from pharmacolib import drug_about, paths
from pharmacolib.export import pharmacolibrary_substances as subs
from pharmacolib.pk.model_id import camel, pk_model_id

MARK = "pharmacolibrary-pipeline export.pharmacolibrary_models"
# the mark models written before 2026-12-19 carry (the development repository's name): still ours,
# never legacy; their next export rewrites it to MARK
LEGACY_MARKS = ("pharmacolibrary-dev export.pharmacolibrary_models",)
MARKS = (MARK, *LEGACY_MARKS)


def has_mark(text: str) -> bool:
    """Whether text names this exporter (under its current or an earlier mark)."""
    return any(m in text for m in MARKS)


GPT_MARK = "LLM(GPT4.1)"
ACCEPTED = {"curated_candidate", "accepted_with_caveats", "simulated"}
# Since 2026-12-01 a model the reviewer could not confirm (needs_review: most often a second
# reader disputed the extraction, cross_check_disputed) goes in as well, flagged: a warning box
# heads its Documentation with the blocking reasons, its index verdict is "Needs review", and it
# is never the drug's default model while an ACCEPTED one exists. A rejected or quarantined
# model stays out, and so does a flagged one whose core parameter (clearance, volume; a PD
# model's E0 or Emax) the paper did not report and the model took a library default for: it
# would simulate the default, not the paper (core_defaulted).
FLAGGED = {"needs_review"}
INCLUDED = ACCEPTED | FLAGGED
# The release site: it changes only when a library release is synced to it, so a link written
# into a released model keeps its page. The working site (digital-biosystems.github.io/
# pharmacolibrary-docs) drops the page of a record that is later rejected.
# PHARMACOLIBRARY_DOCS_URL points a development export elsewhere.
DOCS_URL = os.environ.get("PHARMACOLIBRARY_DOCS_URL", "https://pharmacolibrary.github.io/#/drugs").rstrip("/")
_STATUS_RANK = {"curated_candidate": 0, "accepted_with_caveats": 1, "simulated": 2,
                "needs_review": 3}
_TEMPLATE_TEXT = {
    "PK_1C": "one compartment, IV dosing", "PK_1C_enteral": "one compartment, oral dosing",
    "PK_2C": "two compartments, IV dosing", "PK_2C_enteral": "two compartments, oral dosing",
    "PK_3C": "three compartments, IV dosing", "PK_3C_enteral": "three compartments, oral dosing",
    "PK_3M_3C": "parent and metabolites, formed in a hepatic first-pass compartment",
    "PK_3M_9C": "parent and metabolites, formed from the central compartment",
    "TK_Retention": "retention function (body burden), no volume or clearance",
    "IndirectTurnoverSweep": "indirect-response (turnover) exposure–response",
    "SigmoidEmaxSweep": "sigmoid Emax exposure–response",
    "PartialExposureResponseSweep": "exposure–response (steady state)",
}


def _load(f: Path) -> dict:
    try:
        return (yaml.safe_load(f.read_text(encoding="utf-8")) or {}) if f.is_file() else {}
    except (OSError, yaml.YAMLError):
        return {}


def esc(s) -> str:
    """HTML-escaped and safe inside a Modelica string literal (no bare double quote)."""
    return html.escape(str(s or ""), quote=False).replace('"', "&quot;").replace("\\", "&#92;")


def a(url: str, text: str) -> str:
    # attribute quotes escaped for the Modelica string literal (\"), never &quot;
    return f'<a href=\\"{url}\\">{esc(text)}</a>'


# ── the library ──────────────────────────────────────────────────────────────────────────

def l5_index(lib: Path) -> dict[str, Path]:
    """{ATC code → its level-5 package directory}."""
    out = {}
    for p in (lib / "Drugs").glob("*_*/*_*/*"):
        m = re.match(r"([A-Z]\d\d[A-Z]{2}\d\d)_", p.name)
        if p.is_dir() and m:
            out.setdefault(m.group(1), p)
    return out


def l3_index(lib: Path) -> dict[str, Path]:
    """{ATC level-3 code → its package directory} (Z_Unclassified is not part of the ATC tree)."""
    out = {}
    for p in sorted((lib / "Drugs").glob("*_*/*_*")):
        m = re.match(r"([A-Z]\d\d[A-Z])_", p.name)
        if p.is_dir() and m and p.parent.name != "Z_Unclassified":
            out.setdefault(m.group(1), p)
    return out


def modelica_path(lib_root: Path, p: Path) -> str:
    return ".".join(p.relative_to(lib_root).with_suffix("").parts)


_L5_NAME = re.compile(r"[A-Z]\d\d[A-Z]{2}\d\d_(.+)")
INDEX_REL = Path("Resources") / "Models" / "index.csv"
INDEX_COLS = ["model", "kind", "entity", "name", "atc", "template", "source", "doi", "pmid",
              "status", "verdict", "record", "docs", "generator"]
# packages directly under these are the library's fixed skeleton: never created, never removed
_ROOTS = ("Drugs", "NonDrugs")


def default_name(l5: Path) -> str:
    """The drug's default model: the package name without its ATC code ('N02BE01_Paracetamol' →
    'Paracetamol'); a package without a code is named after the drug already."""
    m = _L5_NAME.match(l5.name)
    return m.group(1) if m else l5.name


def new_package(d: Path, name: str, codes: list[str], lib: Path, l3s: dict) -> tuple[str, Path]:
    """(ATC code or '', directory) of the package to create for an entity the library has none
    for: the toxin store → NonDrugs, an ATC code with a level-3 package → a new level-5 package
    there, anything else → Drugs.Z_Unclassified.Z00_NoAtcCode."""
    ent = camel(paths.entity_name(d))
    if d.name.startswith("toxin_"):
        return "", lib / "NonDrugs" / "T_toxic_hazardous" / ent
    for c in codes:
        if re.fullmatch(r"[A-Z]\d\d[A-Z]{2}\d\d", c) and c[:4] in l3s:
            return c, l3s[c[:4]] / f"{c}_{(camel(name) or ent)[:32].rstrip('_')}"
    return "", lib / "Drugs" / "Z_Unclassified" / "Z00_NoAtcCode" / ent


def _order_names(po: Path) -> list[str]:
    return po.read_text(encoding="utf-8").split() if po.is_file() else []


def ensure_package(lib: Path, pkg: Path) -> list[Path]:
    """Create *pkg* (and any missing parent below the library root) as a directory package in
    the style of its neighbours, and list it in its parent's package.order. Returns what it made."""
    made = []
    chain = []
    p = pkg
    while p != lib and not (p / "package.mo").is_file():
        chain.append(p)
        p = p.parent
    for p in reversed(chain):
        p.mkdir(parents=True, exist_ok=True)
        within = ".".join(("Pharmacolibrary",) + p.parent.relative_to(lib).parts)
        icon = "Icons.PackageDrugs" if "Drugs" in p.relative_to(lib).parts[:1] else "Modelica.Icons.Package"
        (p / "package.mo").write_text(
            f"within {within};\npackage {p.name}\n  extends {icon};\nend {p.name};\n", encoding="utf-8")
        po = p.parent / "package.order"
        names = _order_names(po)
        if p.name not in names:
            # a sorted neighbourhood (the ATC levels) stays sorted; otherwise append
            names = sorted(names + [p.name]) if names == sorted(names) else names + [p.name]
            po.write_text("".join(n + "\n" for n in names), encoding="utf-8")
        made.append(p)
    return made


def prune_empty(lib: Path, pkg: Path, gone: set, *, dry_run: bool) -> list[Path]:
    """Remove *pkg* when it holds no class but itself, then its parent likewise; a package
    directly under Drugs or NonDrugs stays. *gone*: paths already removed (or, in a dry run,
    that would be) — so a dry run reports the same packages a real run removes."""
    out = []
    while pkg != lib and pkg.parent.name not in _ROOTS and pkg.name not in _ROOTS and pkg.is_dir():
        if any(p not in gone and p.name not in ("package.mo", "package.order") for p in pkg.iterdir()):
            break
        out.append(pkg)
        gone.add(pkg)
        if not dry_run:
            for n in ("package.mo", "package.order"):
                (pkg / n).unlink(missing_ok=True)
            pkg.rmdir()
            po = pkg.parent / "package.order"
            names = _order_names(po)
            if pkg.name in names:
                po.write_text("".join(n + "\n" for n in names if n != pkg.name), encoding="utf-8")
        pkg = pkg.parent
    return out


# ── what goes in ─────────────────────────────────────────────────────────────────────────

def _review_built(dev: Path) -> bool:
    try:
        d = json.loads(dev.read_text(encoding="utf-8"))
    except (OSError, ValueError):
        return False
    return any("built from REVIEW" in str(x) for x in d.get("interpretation_flags") or [])


def selected(d: Path) -> dict:
    """{pk: [(model_id, status, record_key)], pd: [...], pgx: [...], skipped: [(id, why)]}."""
    drug = paths.entity_name(d)
    md, pdir = d / "models" / "modelica", d / "papers"
    out = {"pk": [], "pd": [], "pgx": [], "skipped": []}
    for k, x in _load(pdir / "_reviewv2.yaml").items():
        st = ((x or {}).get("review") or {}).get("final_status")
        stem, _, pop = str(k).partition("::")
        mid = pk_model_id(drug, stem, pop or "reference")
        if st not in INCLUDED:
            continue
        if st in FLAGGED and core_defaulted(review_reasons(d, "pk", k)):
            out["skipped"].append((mid, "needs review, a core parameter took a library default"))
        elif not (md / f"{mid}.mo").is_file():
            out["skipped"].append((mid, "no .mo built"))
        else:
            out["pk"].append((mid, st, k))
    for k, x in _load(pdir / "_reviewpd.yaml").items():
        st, mid = (x or {}).get("final_status"), (x or {}).get("model_id")
        if st in INCLUDED and mid:
            if st in FLAGGED and core_defaulted(review_reasons(d, "pd", k)):
                out["skipped"].append((mid, "needs review, a core parameter took a library default"))
            elif (md / "pd" / f"{mid}.mo").is_file():
                out["pd"].append((mid, st, k))
            else:
                out["skipped"].append((mid, "no .mo built"))
    pk_ids = {m for m, _, _ in out["pk"]}
    for f in sorted((md / "pgx").glob("*.mo")) if (md / "pgx").is_dir() else []:
        base = f.stem.split("_PGx_")[0]
        if base in pk_ids:
            out["pgx"].append((f.stem, "pgx", base))
        else:
            out["skipped"].append((f.stem, f"its PK model {base} is not in the library"))
    return out


def preferred(d: Path, pk: list) -> str | None:
    """The default model: a reviewed model over one that needs review, then a primary paper over
    a review's reference values, then curated over caveats, then the ground-truth-confirmed
    record, then the 'reference' population, then the one with most parameters, then the newest
    paper."""
    if not pk:
        return None
    xt = _load(d / "papers" / "_crosstruth.yaml")
    md = d / "models" / "modelica"

    def score(item):
        mid, st, key = item
        stem = key.split("::")[0]
        conf = ((xt.get(stem) or {}).get("cross_check") or {}).get("reliability") == "confirmed"
        n = len(re.findall(r"^\s+\w+\s*=", (md / f"{mid}.mo").read_text(encoding="utf-8"), re.M))
        yr = int((re.findall(r"(\d{4})", stem) or ["0"])[0])
        return (st in FLAGGED, _review_built(md / f"{mid}.deviation.json"),
                _STATUS_RANK.get(st, 9), not conf,
                not key.endswith("::reference") and "::" in key, -n, -yr)
    return sorted(pk, key=score)[0][0]


# ── documentation ────────────────────────────────────────────────────────────────────────

def _paper(d: Path, stem: str) -> tuple[str, str]:
    """(citation HTML, short label) of the source paper."""
    m = _load(d / "papers" / f"{stem}_metadata.yaml")
    authors = [x.strip() for x in str(m.get("authors") or "").split(";") if x.strip()]
    who = (authors[0] + (" et al." if len(authors) > 1 else "")) if authors else stem
    yr = str(m.get("year") or "")
    cit = (f"{esc(who)} ({esc(yr)}). {esc(m.get('title') or '')}. <i>{esc(m.get('journal') or '')}</i>.")
    if m.get("doi"):
        cit += " DOI:" + a(f"https://doi.org/{m['doi']}", m["doi"])
    if m.get("pmid"):
        cit += " PUBMED:" + a(f"https://pubmed.ncbi.nlm.nih.gov/{m['pmid']}", m["pmid"])
    return cit, f"{who} {yr}".strip()


def _paper_ids(d: Path, stem: str) -> tuple[str, str]:
    m = _load(d / "papers" / f"{stem}_metadata.yaml")
    return str(m.get("doi") or ""), str(m.get("pmid") or "")


def _git_rev() -> str:
    try:
        return subprocess.run(["git", "-C", str(Path(__file__).resolve().parent), "rev-parse",
                               "--short", "HEAD"], capture_output=True, text=True, check=True).stdout.strip()
    except (subprocess.CalledProcessError, OSError):
        return ""


def write_index(lib_root: Path, rows: list[dict], entities: set[str]) -> Path:
    """Resources/Models/index.csv: this run's rows, plus the rows of entities this run did not
    process whose model file is still there."""
    lib = lib_root / "Pharmacolibrary"
    f = lib / INDEX_REL
    keep = []
    if f.is_file():
        with f.open(encoding="utf-8", newline="") as fh:
            keep = [r for r in csv.DictReader(fh) if r.get("entity") not in entities
                    and (lib_root / (str(r.get("model") or "").replace(".", "/") + ".mo")).is_file()]
    allr = sorted(keep + rows, key=lambda r: r["model"])
    f.parent.mkdir(parents=True, exist_ok=True)
    with f.open("w", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=INDEX_COLS, extrasaction="ignore", lineterminator="\n")
        w.writeheader()
        w.writerows({c: r.get(c, "") for c in INDEX_COLS} for r in allr)
    return f


def _docs_page(d: Path, mid: str) -> str | None:
    site = Path(paths.docs_dir()) / "drugs" / d.name
    if not site.is_dir():
        return None
    # the record page names the model's bundle directory: {mid}/{mid}_params.json on a PK page,
    # {mid}/{mid}_fmi.zip on a PD page (pd_{stem}_{response}.md) — the params name alone left
    # every PD and PGx model without its page (168 of 280)
    needle = f"{mid}/{mid}_"
    for md in sorted(site.glob("*.md")):
        try:
            if needle in md.read_text(encoding="utf-8", errors="replace"):
                return f"{DOCS_URL}/{d.name}/{md.stem}"
        except OSError:
            pass
    return None


def _about(d: Path, sub_path: str | None) -> str:
    e = drug_about.published_about(d)
    out = ""
    if e.get("text"):
        _, lab = drug_about.label_line(e)
        out = f"<p>{esc(e['text'])}</p><p><small>{lab.replace(chr(34), chr(92) + chr(34))}</small></p>"
    if sub_path:
        out += (f"<p>Identity, molar mass and metabolites: "
                f"{a('modelica://' + sub_path, sub_path.split('.')[-1])}.</p>")
    return out


def _template(text: str) -> str:
    m = re.search(r"\bextends\s+([\w.]+)", text)
    return m.group(1).split(".")[-1] if m else ""


def _param_rows(rec: dict) -> str:
    rows = []
    for p in rec.get("parameters") or []:
        if p.get("value") in (None, "") or p.get("value_kind") == "equation":
            continue
        comp = p.get("compound") or ""
        if comp.strip().lower() == str(rec.get("measured_compound") or "").strip().lower():
            comp = ""                            # the parent: no tag needed
        rows.append(f"<tr><td>{esc(p.get('label_verbatim') or p.get('name'))}"
                    + (f" <small>({esc(comp)})</small>" if comp else "") + "</td>"
                    f"<td>{esc(p.get('value'))}</td><td>{esc(p.get('unit_verbatim') or '')}</td>"
                    f"<td><small>{esc(p.get('parameter_name') or p.get('parameter_id') or '')}</small></td></tr>")
    return ("<h4>Parameters as reported in the paper</h4><table border=1 cellspacing=0 cellpadding=2>"
            "<tr><th>parameter</th><th>value</th><th>unit</th><th>meaning</th></tr>"
            + "".join(rows) + "</table>") if rows else ""


_CORE_PK = {"Cl", "Vd", "CLelim[central]"}


def core_defaulted(reasons: list[str]) -> bool:
    """A blocking reason saying a core parameter took a library default: a PK model's Cl, Vd or
    central elimination ('unreported model parameter default(s): Cl, ka'), any PD core
    parameter ('a core parameter took a library default: E0')."""
    for r in reasons:
        if "core parameter took a library default" in r:
            return True
        m = re.search(r"unreported model parameter default\(s\):\s*(.*)", r)
        if m and _CORE_PK & {p.strip() for p in m.group(1).split(",")}:
            return True
    return False


def review_reasons(d: Path, kind: str, key: str) -> list[str]:
    """Why the reviewer could not confirm the record: its blocking reasons, else the notes of
    its failed blocking checks."""
    x = _load(d / "papers" / ("_reviewv2.yaml" if kind == "pk" else "_reviewpd.yaml")).get(key) or {}
    r = (x.get("review") or {}) if kind == "pk" else x
    out = [str(b) for b in r.get("blocking_reasons") or []]
    for c in r.get("checks") or []:
        if c.get("status") == "fail" and c.get("severity") == "blocking":
            out.append(str(c.get("blocking_reason") or c.get("note") or c.get("id")))
    return list(dict.fromkeys(o for o in out if o and o != "None"))


_REASON_TEXT = {
    "cross_check_disputed": "a second reader of the paper disputed the extracted parameters or "
                            "the reviewer's verdict",
    "covariates_not_exercised": "the paper's covariate effects were not exercised in the check",
}


def needs_review_box(reasons: list[str]) -> str:
    """The warning that heads a flagged model's Documentation, ready for a Modelica string
    literal (attribute quotes escaped, as a() writes them)."""
    li = "".join(f"<li>{esc(_REASON_TEXT.get(r, r))}</li>" for r in reasons) or \
        "<li>the review did not confirm the model</li>"
    return ('<div style=\\"border:2px solid #d97706;background:#fff7ed;color:#7c2d12;'
            'padding:6px 10px;margin-bottom:8px\\"><p><b>Needs review.</b> This model was '
            "generated from the paper but the reviewer could not confirm it, so its parameters "
            "may be wrong. Check them against the source paper before use. Reason:</p>"
            f"<ul>{li}</ul></div>")


def flag_info(info: str, box: str) -> str:
    """*info* (an HTML Documentation string) with *box* first in its body; an existing box is
    replaced."""
    info = re.sub(r'<div style=\\"border:2px solid #d97706.*?</div>', "", info, flags=re.S)
    m = re.search(r"<body[^>]*>", info)
    if m:
        return info[:m.end()] + box + info[m.end():]
    return f"<html><body>{box}{info}</body></html>" if info else f"<html><body>{box}</body></html>"


def card(d: Path, kind: str, mid: str, text: str, rec: dict, key: str, status: str,
         atc: str, sub_path: str | None, name: str = "") -> str:
    """The model's Documentation info, Phenacetin-style: a table, the paper's parameters, the
    drug, the review, the reference."""
    stem = key.split("::")[0]
    cit, short = _paper(d, stem)
    tpl = _template(text)
    m = drug_about.published_about(d)
    name = m.get("drug") or name or paths.entity_name(d).replace("_", " ")
    page = _docs_page(d, mid)
    rows = [("name", esc(name))] + ([("ATC code", esc(atc))] if atc else []) + [
            ("model", esc(_TEMPLATE_TEXT.get(tpl, tpl)) + f" <small>({esc(tpl)})</small>"),
            ("source", esc(short))]
    if kind == "pk" and _review_built(d / "models" / "modelica" / f"{mid}.deviation.json"):
        rows.append(("source type", "reference values reported by a review article "
                     "(secondary source, not a fitted model of this paper)"))
    if kind == "pk":
        if rec.get("population"):
            rows.append(("population", esc(rec["population"])))
        if rec.get("measured_compound"):
            rows.append(("measured compound", esc(rec["measured_compound"])))
    rows.append(("review", f"{esc(_verdict(status))} ({esc(status.replace('_', ' '))})"
                 if status != "pgx" else "PGx model of a reviewed PK model"))
    if page:
        rows.append(("record page", a(page, "pharmacolibrary-docs")))
    t = "".join(f"<tr><td>{k}:</td><td>{v}</td></tr>" for k, v in rows)
    body = f"<table>{t}</table>"
    if status in FLAGGED:
        body = needs_review_box(review_reasons(d, kind, key)) + body
    if kind == "pk":
        body += _param_rows(rec)
    about = _about(d, sub_path)
    if about:
        body += f"<h4>About {esc(name)}</h4>" + about
    body += f"<h4>References</h4><ol><li><p>{cit}</p></li></ol>"
    return f"<html><body>{body}</body></html>"


def _verdict(status: str) -> str:
    """The public words for a reviewer status (status_vocab) — '' for an alias row."""
    from pharmacolib import status_vocab
    return status_vocab.label(status) if status_vocab.term(status) else ""


def revisions(stem: str, status: str) -> str:
    when = date.today().strftime("%m/%Y")
    how = ("reviewed: " + status.replace("_", " ")) if status != "pgx" else "PGx model of a reviewed PK model"
    return (f"<html><body><ul><li>{when} generated by {MARK} from {esc(stem)}: parameters "
            f"extracted from the paper by the Pharmacolibrary pipeline, model built by its "
            f"engineer, {how}</li></ul></body></html>")


def _undated(text: str) -> str:
    return re.sub(r"<li>\d\d/\d{4} generated by (" + "|".join(map(re.escape, MARKS)) + ")",
                  r"<li>generated by \1", text)


# ── Modelica text ────────────────────────────────────────────────────────────────────────

def _string_end(t: str, i: int) -> int:
    """Index of the closing quote of the string literal starting after t[i-1] == '"'."""
    while i < len(t):
        if t[i] == "\\":
            i += 2
            continue
        if t[i] == '"':
            return i
        i += 1
    return -1


def set_documentation(text: str, info: str, revs: str, keep_info: bool = False) -> str:
    """Replace (or add) Documentation(info, revisions); keep_info keeps an existing info."""
    m = re.search(r"Documentation\s*\(\s*info\s*=\s*\"", text)
    if m:
        end = _string_end(text, m.end())
        old = text[m.end():end]
        new_info = old if keep_info else info
        # drop a revisions entry right after info (re-runs)
        rest = text[end + 1:]
        rest = re.sub(r'^\s*,\s*revisions\s*=\s*"(?:\\.|[^"\\])*"', "", rest)
        return text[:m.end()] + new_info + '", revisions = "' + revs + '"' + rest
    name = re.search(r"^\s*(?:model|block)\s+(\w+)", text, re.M).group(1)
    end = re.search(rf"^\s*end\s+{name}\s*;", text, re.M)
    ann = re.search(r"\bannotation\s*\(\s*experiment", text)
    if ann:      # an annotation with only an experiment: add Documentation into it
        return (text[:ann.end() - len("experiment")]
                + f'Documentation(info = "{info}", revisions = "{revs}"), '
                + text[ann.end() - len("experiment"):])
    return (text[:end.start()] + f'  annotation (Documentation(info = "{info}", revisions = "{revs}"));\n'
            + text[end.start():])


def _flag_documentation(text: str, box: str) -> str:
    """Put *box* at the top of the Documentation info of *text* (the info is a Modelica string:
    its quotes are escaped)."""
    m = re.search(r"Documentation\s*\(\s*info\s*=\s*\"", text)
    if not m:
        return set_documentation(text, flag_info("", box), "")
    end = _string_end(text, m.end())
    return text[:m.end()] + flag_info(text[m.end():end], box) + text[end:]


def strip_about(text: str) -> str:
    return re.sub(re.escape("<!-- drug-about -->") + r".*?" + re.escape("<!-- /drug-about -->"),
                  "", text, flags=re.S)


def molar_masses(text: str, rec: dict, sub_path: str | None, met_idents: dict,
                 lib_root: Path) -> str:
    """MW / MW_m1 / MW_m2 = <number> → the Substances constants (when the Substances package
    of the library being written, *lib_root*, has them)."""
    if not sub_path:
        return text
    lib_sub = lib_root / (sub_path.replace(".", "/") + ".mo")
    sub_text = lib_sub.read_text(encoding="utf-8") if lib_sub.is_file() else ""
    has_m = re.search(r"\n\s*M = [0-9.eE+-]+", sub_text.split("package ", 2)[1] if sub_text.count("package ") > 1 else sub_text)
    if has_m:
        # MW in the parent–metabolite templates, MM in the 1–3 compartment ones
        text = re.sub(r"(\b(?:MW|MM)\s*=\s*)[0-9.eE+-]+", rf"\g<1>{sub_path}.M", text, count=1)
    mets = [str(x.get("name") or "") for x in rec.get("metabolites") or []]
    for i, mname in enumerate(mets[:2], start=1):
        idn = met_idents.get(mname.lower())
        if idn and re.search(rf"package {idn}\b.*?M = ", sub_text, re.S):
            text = re.sub(rf"(\bMW_m{i}\s*=\s*)[0-9.eE+-]+", rf"\g<1>{sub_path}.{idn}.M", text, count=1)
    return text


def model_text(src: Path, within: str) -> str:
    t = src.read_text(encoding="utf-8")
    t = re.sub(r"^(\s*//[^\n]*\n)+", "", t)                 # the engineer's header comment
    t = re.sub(r"^\s*within\s+[\w.]*\s*;\s*\n", "", t)
    return f"within {within};\n" + strip_about(t).lstrip()


def alias_text(within: str, name: str, target: str, info: str, revs: str, exp: str) -> str:
    return (f"within {within};\nmodel {name} \"{name.replace('_', ' ')} — default model: {target.split('.')[-1]}\"\n"
            f"  extends {target};\n"
            f"  annotation (Documentation(info = \"{info}\", revisions = \"{revs}\"){exp});\n"
            f"end {name};\n")


def _experiment(text: str) -> str:
    m = re.search(r"experiment\s*\([^)]*\)", text)
    return (", " + m.group(0)) if m else ""


def _is_generated_by_us(f: Path) -> bool:
    try:
        return has_mark(f.read_text(encoding="utf-8", errors="replace"))
    except OSError:
        return False


REV_2509 = "a07e1b8e5"           # the last library commit before the 26.11 migration


def _hand_tuned(f: Path) -> bool:
    """Did someone change this generated model's values in 25.09? Its extends of the ATC model
    then carried a modification list (8 models: Ibuprofen, Caffeine, Lithium, Allopurinol …) —
    those keep their place as the default, like a hand-written one."""
    import subprocess
    root = next((p for p in f.parents if (p / ".git").exists()), None)
    if root is None:
        return False
    try:
        old = subprocess.run(["git", "-C", str(root), "show", f"{REV_2509}:{f.relative_to(root)}"],
                             capture_output=True, text=True, check=True).stdout
    except (subprocess.CalledProcessError, OSError):
        return False
    return bool(re.search(r"extends\s+(?:Pharmacolibrary\.)?(?:Drugs\.)?ATC\.[A-Z]\.\w+\s*\(", old))


_GENERATED_ENTRY = re.compile(r"LLM\(GPT4\.1\)|initial generated model|folded in \(Drugs\.ATC removed\)")


def hand_revised(text: str) -> bool:
    """Does the model's revision history carry an entry a person wrote after the 06/2025
    generation? Propofol: '03/2026 Tomas Kulhanek, model changed as reference 1, parameters by
    Gepts' under the GPT entry — the GPT mark alone called it replaceable, and a re-export put
    an alias in the place of the model an Example extends."""
    m = re.search(r'revisions\s*=\s*"((?:\\.|[^"\\])*)"', text)
    for entry in re.findall(r"<li>(.*?)</li>", m.group(1) if m else "", re.S):
        if _GENERATED_ENTRY.search(entry) or has_mark(entry):
            continue
        if re.sub(r"&nbsp;|\d\d/\d{4}|\s", "", entry):
            return True
    return False


def _replaceable(f: Path) -> bool:
    """A {Drug} file this exporter may overwrite: absent, its own output, or the untouched
    06/2025 GPT model."""
    if not f.is_file() or _is_generated_by_us(f):
        return True
    return (_is_gpt(f) and not hand_revised(f.read_text(encoding="utf-8", errors="replace"))
            and not _hand_tuned(f))


def _is_gpt(f: Path) -> bool:
    try:
        return GPT_MARK in f.read_text(encoding="utf-8", errors="replace")
    except OSError:
        return False


def _order(l5: Path, first: list[str], drop: set[str]) -> None:
    po = l5 / "package.order"
    cur = po.read_text(encoding="utf-8").split() if po.is_file() else []
    on_disk = {f.stem for f in l5.glob("*.mo") if f.name != "package.mo"}
    names = [n for n in first if n in on_disk]
    names += [n for n in cur if n not in names and n not in drop and n in on_disk]
    names += sorted(n for n in on_disk if n not in names)
    po.write_text("".join(n + "\n" for n in names), encoding="utf-8")


# ── per drug ─────────────────────────────────────────────────────────────────────────────

_DDD: dict[str, list[str]] | None = None


def _ddd_routes() -> dict[str, list[str]]:
    """{ATC code → the routes WHO gives a defined daily dose for}."""
    global _DDD
    if _DDD is None:
        import csv
        _DDD = {}
        if drug_about.ATC_CSV.is_file():            # not tracked: `inputs.download --source atc` fetches it
            with drug_about.ATC_CSV.open(encoding="utf-8") as fh:
                for r in csv.DictReader(fh):
                    if r.get("ddd"):
                        _DDD.setdefault(r["atc_code"], []).append(r.get("adm_r") or "")
    return _DDD


def primary_first(codes: list[str]) -> list[str]:
    """The drug's main ATC code first: most routes with a WHO defined daily dose (ibuprofen
    M01AE01: oral, parenteral, rectal — not C01EB16, its neonatal parenteral use), then an oral
    DDD, then the manifest's order."""
    dd = _ddd_routes()
    return sorted(codes, key=lambda c: (-len(dd.get(c, [])), "O" not in dd.get(c, []),
                                         codes.index(c)))



def export_drug(d: Path, lib_root: Path, l5s: dict, sub_index: dict, *, dry_run: bool,
                run_written: set | None = None, l3s: dict | None = None,
                deferred: dict | None = None) -> dict:
    """*run_written*: files earlier drugs of the same run wrote. Two KB entries can share an ATC
    package (bretylium and bretylium tosilate, C01BD02): the second must neither remove the
    first's models as 'no longer written' nor overwrite the default it set.

    *deferred* ({file: entity}): given, a file this entry no longer writes is not removed here
    but recorded, and the caller removes it after the last entry (remove_deferred) unless a
    later one wrote it. Without it the first of two entries sharing a package (pipecuronium
    before pipecuronium bromide) removed the second's models and the emptied package; the
    second wrote them again into a new package.mo, without the documentation of the old one."""
    run_written = run_written if run_written is not None else set()
    lib = lib_root / "Pharmacolibrary"
    man = paths.load_manifest(d)          # a toxin manifest's common_name → generic_name
    name = str(man.get("generic_name") or "")
    toxin = d.name.startswith("toxin_")
    codes = [] if toxin else subs._own_codes([str(c) for c in man.get("atc_codes") or []], name)
    pkgs = [(c, l5s[c]) for c in primary_first(codes) if c in l5s]
    rep = {"drug": d.name, "primary": None, "written": [], "aliases": [], "removed": [],
           "kept_handwritten_default": None, "skipped": [], "created": [], "pruned": [],
           "index": []}
    sel = selected(d)
    rep["skipped"] += sel["skipped"]
    if not pkgs:
        pkgs = [new_package(d, name, primary_first(codes), lib,
                            l3s if l3s is not None else l3_index(lib))]
        if not pkgs[0][1].is_dir():
            if not (sel["pk"] or sel["pd"] or sel["pgx"]):
                rep["skipped"].append(("*", "no accepted model, no package in the library"))
                return rep
            rep["created"].append(modelica_path(lib_root, pkgs[0][1]))
    code, l5 = pkgs[0]
    rep["primary"] = modelica_path(lib_root, l5)
    within = rep["primary"]
    sub = (None if toxin else
           sub_index.get(str(man.get("drugbank_id") or "")) or sub_index.get(name.lower()))
    sub_path = f"Pharmacolibrary.Drugs.Substances.{sub}" if sub else None
    met_idents = subs.metabolite_idents(d, sub) if sub else {}
    gen = _git_rev()

    def index_row(mid, kind, key, status, text, target=None):
        stem = key.split("::")[0] if key else ""
        doi, pmid = _paper_ids(d, stem) if stem else ("", "")
        rep["index"].append({
            "model": f"{target or within}.{mid}", "kind": kind, "entity": d.name, "name": name,
            "atc": code, "template": _template(text), "source": stem, "doi": doi, "pmid": pmid,
            "status": status, "verdict": _verdict(status), "record": key, "docs": (_docs_page(d, mid) or "") if stem else "",
            "generator": gen})

    recs_pk = _load(d / "papers" / "_interpretv2.yaml")
    recs_pd = _load(d / "papers" / "_interpretpd.yaml")
    md = d / "models" / "modelica"
    files: dict[Path, str] = {}
    for kind, items, sub_dir in (("pk", sel["pk"], ""), ("pd", sel["pd"], "pd"), ("pgx", sel["pgx"], "pgx")):
        for mid, status, key in items:
            src = md / sub_dir / f"{mid}.mo"
            if l5 / f"{mid}.mo" in files:
                # two records, one model id (the id is capped at 60 characters): the file is
                # the first record's — written, ordered and indexed once
                rep["skipped"].append((mid, f"same model id as an earlier record ({key})"))
                continue
            t = model_text(src, within)
            # the review keys a record {stem}::reference where the extraction keeps {stem}
            rec = ((recs_pk.get(key) or recs_pk.get(key.split("::")[0])) if kind == "pk"
                   else recs_pd.get(key) if kind == "pd" else {}) or {}
            if kind == "pk":
                t = molar_masses(t, rec, sub_path, met_idents, lib_root)
                info = card(d, kind, mid, t, rec, key, status, code, sub_path, name)
                t = set_documentation(t, info, revisions(key.split("::")[0], status))
            elif kind == "pd":
                # the engineer's PD documentation is already written for a reader
                t = set_documentation(t, "", revisions(key.split("::")[0], status), keep_info=True)
                if status in FLAGGED:
                    t = _flag_documentation(t, needs_review_box(review_reasons(d, "pd", key)))
            else:
                pk_key = next((k for m_, _, k in sel["pk"] if m_ == key), key)
                info = card(d, "pgx", mid, t, recs_pk.get(pk_key) or recs_pk.get(pk_key.split("::")[0]) or {},
                            pk_key, "pgx", code, sub_path, name)
                t = set_documentation(t, info, revisions(pk_key.split("::")[0], "pgx"))
            files[l5 / f"{mid}.mo"] = t
            rep["written"].append(mid)
            # a PGx model carries its PK model's status: it is that model with a phenotype
            index_row(mid, kind, key if kind != "pgx" else pk_key,
                      next((s for m_, s, _ in sel["pk"] if m_ == key), "")
                      if kind == "pgx" else status, t)
    # the default {Drug}
    dname = default_name(l5)
    best = preferred(d, sel["pk"])
    dfile = l5 / f"{dname}.mo"
    if best:
        if not _replaceable(dfile):
            rep["kept_handwritten_default"] = dname
        else:
            others = "".join(f"<li><code>{esc(m)}</code></li>" for m, _, _ in sel["pk"] + sel["pd"] + sel["pgx"])
            info = (f"<html><body><p>The default model of {esc(name)}: "
                    f"{a('modelica://' + within + '.' + best, best)}, chosen among the models "
                    f"extracted from papers (reviewer verdict, ground-truth agreement, completeness). "
                    f"All models of {esc(name)} in this package:</p><ul>{others}</ul>"
                    f"<h4>About {esc(name)}</h4>{_about(d, sub_path)}</body></html>")
            best_st, best_key = next((st, k) for m_, st, k in sel["pk"] if m_ == best)
            if best_st in FLAGGED:      # no reviewed model of the drug: the default says so
                info = flag_info(info, needs_review_box(review_reasons(d, "pk", best_key)))
            files[dfile] = alias_text(within, dname, best, info, revisions("default", "default"),
                                      _experiment(files.get(l5 / f"{best}.mo", "")))
            rep["aliases"].append(f"{dname} → {best}")
            index_row(dname, "default", "", f"alias of {best}", files[l5 / f"{best}.mo"])
        # the other ATC packages of the drug: {Drug} there → the primary package's {Drug}
        for c2, l52 in pkgs[1:]:
            n2 = default_name(l52)
            f2 = l52 / f"{n2}.mo"
            if not _replaceable(f2):
                continue
            target = f"{within}.{dname}" if rep["kept_handwritten_default"] is None else f"{within}.{best}"
            info = (f"<html><body><p>{esc(name)} under ATC {esc(c2)}: the same models as "
                    f"{a('modelica://' + within, within.split('.')[-1])} (ATC {esc(code)}); this "
                    f"model is its default.</p></body></html>")
            files[f2] = alias_text(modelica_path(lib_root, l52), n2, target, info,
                                   revisions("default", "default"), "")
            rep["aliases"].append(f"{modelica_path(lib_root, l52)}.{n2} → {target}")
            index_row(n2, "default", "", f"alias of {target.split('.')[-1]}",
                      files[l5 / f"{best}.mo"], target=modelica_path(lib_root, l52))
    # a default another drug of this run already set stays
    for f in [f for f in files if f in run_written]:
        if f.stem in {default_name(l5)} | {default_name(p) for _, p in pkgs}:
            del files[f]
            rep["index"] = [r for r in rep["index"]
                            if r["model"] != modelica_path(lib_root, f)]
    # earlier output of this exporter that is no longer written
    gone: set = set()
    for l in {l5} | {p for _, p in pkgs}:
        for f in l.glob("*.mo"):
            if (f.name != "package.mo" and f not in files and f not in run_written
                    and _is_generated_by_us(f)):
                if deferred is not None:
                    deferred.setdefault(f, d.name)
                    continue
                rep["removed"].append(modelica_path(lib_root, f))
                gone.add(f)
                if not dry_run:
                    f.unlink()
    run_written |= set(files)
    if not dry_run:
        if files:
            ensure_package(lib, l5)
        for f, t in files.items():
            # the revision carries the month: a file that differs in nothing else is left alone
            if not (f.is_file() and _undated(f.read_text(encoding="utf-8")) == _undated(t)):
                f.write_text(t, encoding="utf-8")
        for l in [l5] + [p for _, p in pkgs[1:]]:
            if l.is_dir():
                _order(l, [default_name(l)] + (rep["written"] if l == l5 else []), set())
    # a package the removals left without any class goes too (only where something was removed)
    for l in sorted({f.parent for f in gone}):
        if not any(f.parent == l for f in files) and not any(f.parent == l for f in run_written):
            rep["pruned"] += [modelica_path(lib_root, p)
                              for p in prune_empty(lib, l, gone, dry_run=dry_run)]
    return rep


def remove_deferred(lib_root: Path, deferred: dict, run_written: set, *, dry_run: bool) -> dict:
    """Remove the files no entry of the run wrote, fix each package.order, remove the packages
    left empty. → {removed: [(class, entity)], pruned: [class]}"""
    lib = lib_root / "Pharmacolibrary"
    gone = {f for f in deferred if f not in run_written}
    out = {"removed": [(modelica_path(lib_root, f), deferred[f]) for f in sorted(gone)], "pruned": []}
    for l in sorted({f.parent for f in gone}):
        if not dry_run:
            for f in [f for f in gone if f.parent == l]:
                f.unlink()
        if [p for p in l.glob("*.mo") if p.name != "package.mo" and p not in gone]:
            if not dry_run:
                _order(l, [default_name(l)], set())
        else:
            out["pruned"] += [modelica_path(lib_root, p)
                              for p in prune_empty(lib, l, gone, dry_run=dry_run)]
    return out


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--lib", required=True)
    g = ap.add_mutually_exclusive_group(required=True)
    g.add_argument("--drug", action="append")
    g.add_argument("--toxin", action="append", help="an entity of the toxin store (→ NonDrugs)")
    g.add_argument("--source", help="a drug panel or 'all'; 'toxins' (or a tg-* group) for the toxin store")
    ap.add_argument("--dry-run", action="store_true")
    a_ = ap.parse_args()
    lib_root = Path(a_.lib).expanduser()
    if not (lib_root / "Pharmacolibrary" / "package.mo").is_file():
        ap.error(f"no Pharmacolibrary/package.mo under {lib_root}")
    if not (a_.toxin or a_.source in ("toxins",) or str(a_.source or "").startswith("tg-")) \
            and not _ddd_routes():
        # without the WHO DDD routes primary_first falls back to the manifest's order and moves
        # drugs to a topical or stomatological package (caffeine to D11AX26, 2026-12-01)
        ap.error(f"no WHO ATC-DDD table at {drug_about.ATC_CSV}: run "
                 "`python -m pharmacolib.inputs.download --source atc` first")
    l5s = l5_index(lib_root / "Pharmacolibrary")
    l3s = l3_index(lib_root / "Pharmacolibrary")
    sub_index = subs.library_index(lib_root)
    slug = lambda x: re.sub(r"[^a-z0-9]+", "_", x.lower()).strip("_")
    if a_.drug:
        dirs = [paths.find_drug_dir("drug_" + slug(x)) for x in a_.drug]
    elif a_.toxin:
        dirs = [paths.find_toxin_dir(slug(x)) for x in a_.toxin]
        dirs = [x for x in dirs if x.is_dir()]
    else:
        dirs = paths.resolve_source_dirs(a_.source)
    tot = {"written": 0, "aliases": 0, "removed": 0, "created": 0, "pruned": 0}
    run_written: set = set()
    index_rows: list[dict] = []
    done: set[str] = set()
    deferred: dict = {}
    for d in [x for x in dirs if x]:
        r = export_drug(d, lib_root, l5s, sub_index, dry_run=a_.dry_run, run_written=run_written,
                        l3s=l3s, deferred=deferred)
        index_rows += r["index"]
        done.add(d.name)
        for k in tot:
            tot[k] += len(r[k])
        if r["primary"] is None and not r["skipped"][:-1]:
            continue                       # nothing to say: no model, no package
        print(f"{r['drug']}: → {r['primary']}\n  written {len(r['written'])}: {', '.join(r['written'][:6])}"
              + (" …" if len(r['written']) > 6 else "")
              + f"\n  aliases: {r['aliases']}"
              + (f"\n  hand-written default kept: {r['kept_handwritten_default']}" if r['kept_handwritten_default'] else "")
              + (f"\n  package created: {r['created']}" if r['created'] else "")
              + (f"\n  removed: {r['removed']}" if r['removed'] else "")
              + (f"\n  empty package removed: {r['pruned']}" if r['pruned'] else "")
              + (f"\n  skipped: {r['skipped'][:6]}" if r['skipped'] else ""))
    late = remove_deferred(lib_root, deferred, run_written, dry_run=a_.dry_run)
    for path, entity in late["removed"]:
        print(f"removed: {path}  (no longer written; {entity})")
    for path in late["pruned"]:
        print(f"empty package removed: {path}")
    tot["removed"] += len(late["removed"])
    tot["pruned"] += len(late["pruned"])
    if not a_.dry_run:
        print(f"index: {write_index(lib_root, index_rows, done)} ({len(index_rows)} row(s) from this run)")
    print(f"TOTAL {tot}" + (" (dry run)" if a_.dry_run else ""))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
