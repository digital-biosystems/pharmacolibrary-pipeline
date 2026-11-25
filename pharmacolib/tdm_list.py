"""tdm_list.py — which drugs have their blood levels measured to set the dose (TDM).

A drug page's About says whether the drug is monitored, so the answer needs a source a reader
can check. `data/inputs/tdm_drugs.yaml` holds one entry per drug with where the evidence comes
from:

  status    curated    the project's own list of drugs whose dose is routinely or in selected
                       patients adjusted to measured concentrations (`practice`: routine |
                       selected, and a one-line `basis`); a person edits and reviews these
            candidate  not on the curated list, but the drug's own papers or its Wikipedia lead
                       say so — listed for review
  evidence  papers      how many of the drug's papers in the KB name therapeutic drug
                       monitoring, trough/AUC-guided dosing or model-informed precision dosing
                       in their title (strong) or title/abstract, with up to three examples
            wikipedia   the sentence of the English Wikipedia lead that says blood levels or
                       concentrations are measured or monitored (CC BY-SA 4.0, linked)

The About summary uses a drug as monitored when it is curated, or when Wikipedia's lead says
so; a drug that only its papers suggest stays a candidate until a person promotes it.

    python -m pharmacolib.tdm_list --scan --source all        # papers + Wikipedia
    python -m pharmacolib.tdm_list --scan --drug vancomycin
    python -m pharmacolib.tdm_list --show --drug vancomycin
"""
from __future__ import annotations

import argparse
import functools
import re
from concurrent.futures import ThreadPoolExecutor
from datetime import datetime, timezone
from pathlib import Path

import yaml

from pharmacolib import paths

TDM_FILE = paths.REPO_ROOT / "data" / "inputs" / "tdm_drugs.yaml"

# the drugs the project lists by hand: routine = dose adjusted to measured levels as standard
# practice; selected = in selected patients (children, renal failure, interactions, failure)
CURATED: dict[str, tuple[str, str]] = {
    "vancomycin": ("routine", "glycopeptide antibiotic; dose set to trough or AUC targets because of its kidney toxicity and variable clearance"),
    "gentamicin": ("routine", "aminoglycoside antibiotic with a narrow margin between effect and kidney and ear toxicity"),
    "tobramycin": ("routine", "aminoglycoside antibiotic with a narrow margin between effect and kidney and ear toxicity"),
    "amikacin": ("routine", "aminoglycoside antibiotic with a narrow margin between effect and kidney and ear toxicity"),
    "teicoplanin": ("routine", "glycopeptide antibiotic; trough levels guide the dose"),
    "linezolid": ("selected", "oxazolidinone antibiotic; levels are used in prolonged treatment and renal impairment"),
    "colistin": ("selected", "polymyxin antibiotic with a narrow margin between effect and kidney toxicity"),
    "voriconazole": ("routine", "triazole antifungal with highly variable exposure and genotype-dependent metabolism"),
    "posaconazole": ("routine", "triazole antifungal; trough levels guide the dose"),
    "itraconazole": ("routine", "triazole antifungal with variable absorption"),
    "flucytosine": ("routine", "antifungal with dose-related bone marrow toxicity"),
    "tacrolimus": ("routine", "calcineurin inhibitor with a narrow therapeutic range and genotype-dependent clearance"),
    "cyclosporine": ("routine", "calcineurin inhibitor with a narrow therapeutic range"),
    "sirolimus": ("routine", "mTOR inhibitor immunosuppressant with variable exposure"),
    "everolimus": ("routine", "mTOR inhibitor immunosuppressant with variable exposure"),
    "mycophenolic acid": ("selected", "immunosuppressant; exposure (AUC) varies widely between patients"),
    "mycophenolate mofetil": ("selected", "prodrug of mycophenolic acid; exposure varies widely between patients"),
    "busulfan": ("routine", "alkylating agent before stem-cell transplant; dose targeted to a cumulative exposure"),
    "methotrexate": ("routine", "antimetabolite; levels after high-dose treatment decide rescue and hydration"),
    "fluorouracil": ("selected", "antimetabolite; exposure-guided dosing is used in some centres"),
    "imatinib": ("selected", "kinase inhibitor; trough levels relate to response and are used in selected patients"),
    "mitotane": ("routine", "adrenolytic drug with a target blood-level range"),
    "infliximab": ("selected", "anti-TNF antibody; trough levels and anti-drug antibodies guide dose changes"),
    "adalimumab": ("selected", "anti-TNF antibody; trough levels and anti-drug antibodies guide dose changes"),
    "digoxin": ("routine", "cardiac glycoside with a narrow therapeutic index"),
    "lithium": ("routine", "mood stabiliser with a narrow therapeutic index"),
    "clozapine": ("routine", "antipsychotic whose levels relate to response and adverse effects"),
    "valproic acid": ("routine", "antiepileptic with variable protein binding"),
    "carbamazepine": ("routine", "antiepileptic with auto-induction of its own metabolism"),
    "phenytoin": ("routine", "antiepileptic with saturable (non-linear) elimination"),
    "phenobarbital": ("routine", "antiepileptic with a long half-life and a target range"),
    "lamotrigine": ("selected", "antiepileptic; levels are used in pregnancy and with interacting drugs"),
    "theophylline": ("routine", "bronchodilator with a narrow therapeutic index"),
    "caffeine": ("selected", "respiratory stimulant in preterm infants; levels guide the dose"),
    "efavirenz": ("selected", "antiretroviral with genotype-dependent exposure"),
    "flecainide": ("selected", "antiarrhythmic with a narrow therapeutic index"),
    "procainamide": ("routine", "antiarrhythmic; levels of the drug and its active metabolite guide the dose"),
    "ethosuximide": ("selected", "antiepileptic with a target range"),
    "piperacillin": ("selected", "beta-lactam antibiotic; levels are used in critically ill patients"),
    "meropenem": ("selected", "beta-lactam antibiotic; levels are used in critically ill patients"),
}

_TDM_RX = re.compile(
    r"therapeutic drug monitoring|\bTDM\b|"
    r"trough (?:concentration|level|plasma|serum)s?|\bAUC[- ]?(?:guided|based|targeted)\b|"
    r"model[- ]informed precision dosing|\bMIPD\b|concentration[- ]guided", re.I)
# a Wikipedia sentence that says blood levels / drug concentrations are measured or monitored
_WIKI_RX = re.compile(
    r"[^.]*\b(?:blood|serum|plasma|drug)\s+(?:drug\s+)?(?:levels?|concentrations?)\b[^.]*"
    r"\b(?:measured|monitored|checked|tested|determine)\b[^.]*\.|"
    r"[^.]*\bmonitor\w*\b[^.]*\b(?:blood|serum|plasma|drug)\s+(?:levels?|concentrations?)\b[^.]*\.|"
    r"[^.]*therapeutic drug monitoring[^.]*\.", re.I)


def _slug(name: str) -> str:
    return re.sub(r"[^a-z0-9]+", "_", str(name).lower()).strip("_")


# ── reading the list ─────────────────────────────────────────────────────────────────────

@functools.lru_cache(maxsize=4)
def _load_cached(path: str, mtime: float) -> dict:
    try:
        d = yaml.safe_load(Path(path).read_text(encoding="utf-8")) or {}
    except (OSError, yaml.YAMLError):
        return {}
    return d.get("drugs") if isinstance(d.get("drugs"), dict) else {}


def load(path: Path | None = None) -> dict:
    p = Path(path or TDM_FILE)
    try:
        return _load_cached(str(p), p.stat().st_mtime)
    except OSError:
        return {}


def wiki_statement(lead: str) -> str:
    """The sentence of a Wikipedia lead that says levels are measured/monitored, else ''."""
    m = _WIKI_RX.search(str(lead or ""))
    return " ".join(m.group(0).split())[:240] if m else ""


def monitoring_fact(d: Path, *, listing: dict | None = None) -> dict:
    """What the About summary may say about monitoring this drug: {} when nothing supports it,
    else {practice, basis: [...]}. Curated entries and Wikipedia's own statement count;
    papers alone do not (they make a candidate)."""
    from pharmacolib import about_facts
    d = Path(d)
    slug = d.name.removeprefix("drug_").removeprefix("toxin_")
    entry = (listing if listing is not None else load()).get(slug) or {}
    basis: list[str] = []
    practice = ""
    if entry.get("status") == "curated":
        basis.append("curated list")
        practice = str(entry.get("practice") or "")
    w = about_facts.wikipedia(d)
    ev = (entry.get("evidence") or {}).get("wikipedia")
    if w and (ev or wiki_statement(w.get("lead"))):
        basis.append("wikipedia")
    if not basis:
        return {}
    out = {"blood_levels_measured_to_guide_dose": True, "basis": basis}
    if practice:
        out["practice"] = practice
    return out


# ── scanning the papers ──────────────────────────────────────────────────────────────────

def _yaml_load(text: str):
    loader = getattr(yaml, "CSafeLoader", yaml.SafeLoader)
    return yaml.load(text, Loader=loader)


def drug_names(d: Path) -> list[str]:
    """The drug's own names (generic name and a few synonyms), lower case, for matching a
    paper to the drug — a covariate such as albumin has papers that are about other drugs."""
    m = paths.load_manifest(Path(d)) or {}
    names = [str(m.get("name") or m.get("generic_name") or ""), *[str(x) for x in (m.get("synonyms") or [])[:5]]]
    return [x.strip().lower() for x in names if len(x.strip()) >= 4]


def scan_papers(d: Path, names: list[str] | None = None) -> dict:
    """{n_papers, n_title, n_abstract, examples} for one drug folder. With `names`, a paper
    counts only when the title or abstract names the drug."""
    rx = re.compile(r"\b(?:" + "|".join(re.escape(x) for x in names) + r")", re.I) if names else None
    n = nt = na = 0
    ex: list[tuple[int, str, dict]] = []
    for f in sorted((Path(d) / "papers").glob("*_metadata.yaml")):
        try:
            m = _yaml_load(f.read_text(encoding="utf-8")) or {}
        except (OSError, yaml.YAMLError):
            continue
        if not isinstance(m, dict):
            continue
        n += 1
        title, abstract = str(m.get("title") or ""), str(m.get("abstract") or "")
        about = rx is None or bool(rx.search(title) or rx.search(abstract))
        in_t, in_a = about and bool(_TDM_RX.search(title)), about and bool(_TDM_RX.search(abstract))
        if in_t:
            nt += 1
        if in_t or in_a:
            na += 1
            try:
                yr = int(str(m.get("year") or 0)[:4])
            except ValueError:
                yr = 0
            ex.append((0 if in_t else 1, -yr, {"stem": f.name[:-len("_metadata.yaml")],
                                               "year": yr or None,
                                               "pmid": str(m.get("pmid") or "") or None,
                                               "title": title[:140]}))
    ex.sort(key=lambda x: (x[0], x[1]))
    return {"n_papers": n, "n_title": nt, "n_abstract": na, "examples": [e[2] for e in ex[:3]]}


def is_candidate(p: dict) -> bool:
    return p["n_title"] >= 3 or (p["n_abstract"] >= 8 and p["n_papers"]
                                 and p["n_abstract"] / p["n_papers"] >= 0.15)


def _drug_dirs(a) -> list[Path]:
    from pharmacolib import drug_about
    return drug_about._dirs(a)


def scan(dirs: list[Path], *, path: Path | None = None, workers: int = 8) -> dict:
    """Update tdm_drugs.yaml: every curated drug (its evidence refreshed), every other scanned
    drug whose papers or Wikipedia lead make it a candidate. Entries of drugs not scanned are
    kept as they are."""
    from pharmacolib import about_facts
    p = Path(path or TDM_FILE)
    cur = dict(load(p))
    by_slug = {d.name.removeprefix("drug_"): d for d in dirs}
    # a curated drug is always scanned, wherever it sits
    for name in CURATED:
        if _slug(name) not in by_slug:
            dd = paths.find_drug_dir("drug_" + _slug(name))
            if dd and Path(dd).is_dir():
                by_slug[_slug(name)] = Path(dd)

    def one(item):
        slug, d = item
        return slug, d, scan_papers(d, drug_names(d))
    with ThreadPoolExecutor(workers) as ex:
        results = list(ex.map(one, by_slug.items()))
    out = dict(cur)
    for slug, d, papers in results:
        w = about_facts.wikipedia(d)
        stmt = wiki_statement(w.get("lead")) if w else ""
        name = next((n for n in CURATED if _slug(n) == slug), None)
        if name is None and not (is_candidate(papers) or stmt):
            out.pop(slug, None) if (out.get(slug) or {}).get("status") == "candidate" else None
            continue
        e = dict(out.get(slug) or {})
        if name is not None:
            e["status"] = "curated"
            e["practice"], e["basis"] = CURATED[name]
        else:
            e.setdefault("status", "candidate")
            if e["status"] != "curated":
                e["status"] = "candidate"
        ev = {"papers": papers}
        if stmt:
            ev["wikipedia"] = {"url": w.get("url"), "sentence": stmt, "license": "CC BY-SA 4.0"}
        e["evidence"] = ev
        out[slug] = e
    missing = [n for n in CURATED if _slug(n) not in out]
    body = {"generated_at": datetime.now(timezone.utc).isoformat(timespec="seconds"),
            "note": ("drugs whose blood levels are measured to set the dose; edit `curated` "
                     "entries by hand (practice, basis), `candidate` entries are evidence only "
                     "— promote one by setting status: curated and adding practice and basis"),
            "drugs": dict(sorted(out.items()))}
    p.parent.mkdir(parents=True, exist_ok=True)
    p.write_text(yaml.safe_dump(body, sort_keys=False, allow_unicode=True, width=110),
                 encoding="utf-8")
    _load_cached.cache_clear()
    n_cur = sum(1 for v in out.values() if v.get("status") == "curated")
    print(f"[tdm_list] {len(results)} drug(s) scanned → {n_cur} curated, "
          f"{len(out) - n_cur} candidate(s) in {p.name}"
          + (f"; curated names with no drug folder: {', '.join(missing)}" if missing else ""),
          flush=True)
    return out


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0],
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    g = ap.add_mutually_exclusive_group(required=True)
    g.add_argument("--drug", action="append")
    g.add_argument("--source", help="a panel / group, or 'all'")
    ap.add_argument("--scan", action="store_true", help="(re)build the evidence in tdm_drugs.yaml")
    ap.add_argument("--show", action="store_true")
    ap.add_argument("--workers", type=int, default=8)
    a = ap.parse_args(argv)
    dirs = _drug_dirs(a)
    if a.scan:
        scan(dirs, workers=a.workers)
    if a.show:
        for d in dirs:
            print(d.name, monitoring_fact(d) or "—")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
