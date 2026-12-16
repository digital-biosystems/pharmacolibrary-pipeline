"""pharmacolib.paths — single source of truth for the filesystem layout.

REPO_ROOT is the project root (parent of this package). Every module imports its
paths from here, so the package can live anywhere and run via
`python -m pharmacolib.<module>`.
"""
import json
import os
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parent.parent
LOCAL_CONFIG = REPO_ROOT / "pharmacolibrary.local.json"


def kb_root() -> Path:
    """Active KB: environment override, local project setting, then <repo>/knowledgebase.

    Read dynamically so benchmark overlays can override the root within a process.
    Local configuration is untracked; relative paths there resolve against the repository.
    """
    env = os.environ.get("PHARMACOLIB_KB_ROOT")
    if env:
        return Path(env).expanduser()
    return configured_kb_root()


def configured_kb_root() -> Path:
    """The machine's own KB — local project setting, then <repo>/knowledgebase — whatever
    PHARMACOLIB_KB_ROOT a benchmark overlay or regression run has set for this process."""
    try:
        config = json.loads(LOCAL_CONFIG.read_text(encoding="utf-8"))
    except FileNotFoundError:
        return REPO_ROOT / "knowledgebase"
    except ValueError as error:
        raise ValueError(f"Invalid local configuration: {LOCAL_CONFIG}") from error
    if not isinstance(config, dict):
        raise ValueError(f"Local configuration must be a JSON object: {LOCAL_CONFIG}")
    root = config.get("knowledgebase")
    if root is None:
        return REPO_ROOT / "knowledgebase"
    if not isinstance(root, str) or not root.strip():
        raise ValueError(f"'knowledgebase' must be a non-empty path in {LOCAL_CONFIG}")
    path = Path(root).expanduser()
    return path if path.is_absolute() else REPO_ROOT / path


def who_atc_csv() -> Path | None:
    """The newest WHO ATC-DDD snapshot the scraper left in data/inputs/atc_codes/output (not tracked:
    `python -m pharmacolib.inputs.download --source atc` fetches it), or None when there is none."""
    files = sorted((REPO_ROOT / "data" / "inputs" / "atc_codes" / "output").glob("WHO ATC-DDD *.csv"))
    return files[-1] if files else None


TRUTH_ROOT = REPO_ROOT / "data" / "truth"          # curated ground truth: authored, tracked
REGRESSION_TRUTH_ROOT = TRUTH_ROOT                  # the name it had in data/truth


def eval_root() -> Path:
    """Everything the evaluations write on this machine (frozen regression KB, benchmark overlays,
    periodic runs): env PHARMACOLIB_EVAL_ROOT, else <the machine's KB>/_eval. It holds paper content
    and model output, so it lives in the KB folder and is never tracked."""
    env = os.environ.get("PHARMACOLIB_EVAL_ROOT", "").strip()
    return Path(env).expanduser() if env else configured_kb_root() / "_eval"


def regression_kb_root() -> Path:
    """The regression test KB: env PHARMACOLIB_REGRESSION_KB, else <eval root>/regression
    (not moved by the overlay PHARMACOLIB_KB_ROOT a run has set)."""
    env = os.environ.get("PHARMACOLIB_REGRESSION_KB", "").strip()
    return Path(env).expanduser() if env else eval_root() / "regression"


def benchmark_root() -> Path:
    """The benchmark overlays, one folder per backend/model tag (<tag>/kb is scored like a KB):
    env PHARMACOLIB_BENCHMARK_ROOT, else <eval root>/benchmark."""
    env = os.environ.get("PHARMACOLIB_BENCHMARK_ROOT", "").strip()
    return Path(env).expanduser() if env else eval_root() / "benchmark"


def local_setting(key: str):
    """One value of the untracked pharmacolibrary.local.json (None when the file or the key is
    absent or the file is unreadable)."""
    try:
        config = json.loads(LOCAL_CONFIG.read_text(encoding="utf-8"))
    except (OSError, ValueError):
        return None
    return config.get(key) if isinstance(config, dict) else None


def modelica_library_paths() -> list[str]:
    """The Pharmacolibrary `package.mo` files a generated model needs, in order of precedence:

    1. env PHARMACOLIBRARY_MO (several paths separated by os.pathsep; taken as given),
    2. "modelica_library" in pharmacolibrary.local.json (a path or a list of paths; relative
       ones resolve against the repository),
    3. the first existing of ~/Projects/Pharmacolibrary/Pharmacolibrary/package.mo and a
       Pharmacolibrary checkout next to this repository.

    Empty when none exists: callers say what to set instead of guessing a path."""
    env = [p for p in os.environ.get("PHARMACOLIBRARY_MO", "").split(os.pathsep) if p.strip()]
    if env:
        return env
    configured = local_setting("modelica_library")
    if isinstance(configured, str):
        configured = [configured]
    if isinstance(configured, list):
        out = []
        for p in configured:
            if isinstance(p, str) and p.strip():
                q = Path(p).expanduser()
                out.append(str(q if q.is_absolute() else REPO_ROOT / q))
        if out:
            return out
    for base in (Path.home() / "Projects", REPO_ROOT.parent):
        cand = base / "Pharmacolibrary" / "Pharmacolibrary" / "package.mo"
        if cand.is_file():
            return [str(cand)]
    return []


def modelica_library_dir() -> Path:
    """The Pharmacolibrary/ package root (the folder holding package.mo): PHARMACOLIBRARY_DIR,
    else the first library of modelica_library_paths(), else ~/Projects/Pharmacolibrary/Pharmacolibrary."""
    env = os.environ.get("PHARMACOLIBRARY_DIR", "").strip()
    if env:
        return Path(env).expanduser()
    libs = modelica_library_paths()
    return Path(libs[0]).parent if libs else Path.home() / "Projects" / "Pharmacolibrary" / "Pharmacolibrary"


KB = kb_root()
DRUGS_ATC = KB / "drugs"                 # drugs WITH an ATC code
DRUGS_NON_ATC = KB / "drugs_non_atc"     # drugs WITHOUT an ATC code
DRUG_ROOTS = (DRUGS_ATC, DRUGS_NON_ATC)

DRUGS_VIEW_ATC = KB / "drugs_view_atc"
DRUGS_VIEW_PGX = KB / "drugs_view_pgx"
DRUGS_VIEW_COMBINATIONS = KB / "drugs_view_combinations"
DRUGS_VIEW_DBS = KB / "drugs_view_dbs"   # curated "drugs of interest" view
DRUGS_VIEW_DSE = KB / "drugs_view_dse"   # curated 'dse' incretin/GLP-1 panel view

TOXINS = KB / "toxins"                   # per-toxin store built from the T3DB dump

# Tracked inputs: authored ontologies/panels and small WHO ATC snapshots + scraper.
INPUTS = REPO_ROOT / "data" / "inputs"
# Rendered model-diagram templates (export.diagram --templates), tracked with the code.
TEMPLATES_SVG = REPO_ROOT / "data" / "_templates" / "svg"


def raw_inputs_root() -> Path:
    """Bulk source snapshots, shareable independently of a run's KB.

    Default to inputs/ in the active KB (including external KB locations). Set
    PHARMACOLIB_INPUTS_ROOT to reuse a shared source store with benchmark overlays.
    Relative overrides resolve against the repository, not the caller's cwd.
    """
    env = os.environ.get("PHARMACOLIB_INPUTS_ROOT")
    if env:
        path = Path(env).expanduser()
        return path if path.is_absolute() else REPO_ROOT / path
    return kb_root() / "inputs"


RAW_INPUTS = raw_inputs_root()


# ── the rendered docs site ───────────────────────────────────────────────────────
#
# OUTSIDE the repository by default. The site is a build artifact of a different shape from
# the code: ~90 MB, 5000+ generated pages and a growing pile of model archives, rewritten in
# bulk on every run. Kept in this repo it would dominate the history of the pipeline that
# produces it, so it is published from its own repository (pharmacolibrary-docs) and this is
# where it is written.
#
# The frontend is maintained in pharmacolibrary-docs, alongside the generated content.
# Use pharmacolib.docs.init_site to clone a pinned site revision explicitly.


def docs_dir() -> Path:
    """Where the rendered site is written. PHARMACOLIB_DOCS_DIR overrides; read dynamically so
    it can be set per run (or pointed at a scratch tree for a test build).

    The default follows the publish profile (pharmacolib.publish_profile): the public build
    goes to ../pharmacolibrary-docs, the local one to ../pharmacolibrary-docs-local. A folder
    marked for the other profile is refused."""
    from pharmacolib import publish_profile as pp
    env = os.environ.get("PHARMACOLIB_DOCS_DIR")
    d = Path(env).expanduser() if env else REPO_ROOT.parent / pp.default_docs_name()
    return pp.check_docs_dir(d)


def _active_drug_roots() -> tuple[Path, Path]:
    root = kb_root()
    return (root / "drugs", root / "drugs_non_atc")


def drug_roots():
    return [r for r in _active_drug_roots() if r.is_dir()]


def iter_drug_dirs():
    out = []
    for root in drug_roots():
        out.extend(d for d in root.iterdir() if d.is_dir() and d.name.startswith("drug_"))
    return sorted(out, key=lambda p: p.name)


def toxin_mode() -> bool:
    """True while a tg-* toxin run is in progress (PHARMACOLIB_TOXIN_MODE).

    781 toxins also exist as drug_* directories, so name resolution is genuinely ambiguous
    and cannot be decided per call site — the pipeline resolves a name through
    find_drug_dir() in 99 places. A tg-* run sets this flag once (scripts/runs/dg/
    run-group.sh) and every one of those call sites then lands in the toxin store, so a
    group's data stays under a single root instead of half of it silently going to the drug
    copy. Off by default: drug runs resolve exactly as before.
    """
    return os.environ.get("PHARMACOLIB_TOXIN_MODE", "").strip().lower() \
        not in ("", "0", "false", "no", "off")


def _toxin_slug(name) -> str:
    """toxin_<bare name>, whatever prefix the caller already applied.

    Callers are inconsistent: some pass a bare name, some a slugified 'drug_<name>'. Prepending
    blindly produced 'toxin_drug_112_trichloroethane', which resolves to nothing — and the
    scholar agent then reports "no sources found" and skips the entity rather than failing, so
    a whole toxin group ran to completion in 0.00h having done nothing.
    """
    base = str(name)
    for pre in ("toxin_", "drug_"):
        if base.startswith(pre):
            base = base[len(pre):]
            break
    return f"toxin_{base}"


def find_drug_dir(name):
    if toxin_mode():
        t = TOXINS / _toxin_slug(name)
        if t.is_dir():
            return t
    slug = name if str(name).startswith("drug_") else f"drug_{name}"
    for root in drug_roots():
        p = root / slug
        if p.is_dir():
            return p
    if toxin_mode():
        # Default target for a toxin run belongs in the toxin store, or a step that CREATES
        # a directory would scatter it into drugs_non_atc/ mid-run.
        return TOXINS / _toxin_slug(name)
    return _active_drug_roots()[0] / slug   # default target under the active KB root


def iter_toxin_dirs():
    if not TOXINS.is_dir():
        return []
    return sorted(
        (d for d in TOXINS.iterdir() if d.is_dir() and d.name.startswith("toxin_")),
        key=lambda p: p.name,
    )


def load_manifest(drug_dir) -> dict:
    """A drug_* or toxin_* manifest, normalised so callers can rely on `generic_name`.

    The two stores were built by different importers and disagree on the name field: a drug
    manifest carries `generic_name`, a T3DB toxin manifest carries `common_name`. Everything
    downstream requires generic_name — fetch_pubmed returns "no_manifest" without it — so a
    whole toxin group would query PubMed, fail every entity, and still record itself as
    finished. Normalising once here beats a `generic_name or common_name` fallback at each of
    the sites that need it (import_pdfs.py already had one).
    """
    mp = Path(drug_dir) / "manifest.yaml"
    if not mp.is_file():
        return {}
    try:
        import yaml as _yaml
        m = _yaml.safe_load(mp.read_text(encoding="utf-8")) or {}
    except Exception:
        return {}
    if isinstance(m, dict) and not m.get("generic_name"):
        alt = m.get("common_name") or m.get("name")
        if alt:
            m["generic_name"] = str(alt).strip()
    return m if isinstance(m, dict) else {}


def entity_name(d) -> str:
    """The bare name of a drug_* or toxin_* directory.

    Written as a helper because the prefix lengths differ — 'drug_' is 5 characters and
    'toxin_' is 6 — and a hard-coded d.name[5:] turns toxin_lead into 'n_lead', which then
    resolves to nothing and reports zeros rather than failing.
    """
    n = getattr(d, "name", str(d))
    for pre in ("drug_", "toxin_"):
        if n.startswith(pre):
            return n[len(pre):]
    return n


def find_toxin_dir(name):
    slug = name if str(name).startswith("toxin_") else f"toxin_{name}"
    return TOXINS / slug


# ── "drugs of interest" (the 'dbs' source) ───────────────────────────────────────
#
# A curated, configurable list of drugs used by the literature pipeline's 'dbs' source
# (fetch_pubmed / download).  Edit DRUGS_OF_INTEREST below, or override at run time with
# the env var PHARMACOLIB_DRUGS_OF_INTEREST="name1,name2,...".  Latin INN forms are
# accepted (e.g. doxazosinum, hydrochlorothiazidum) and resolved to the English slug.

DRUGS_OF_INTEREST = [
    "tolvaptan",
    "ibuprofen",
    "paracetamol",
    "allopurinol",
    "doxazosinum",
    "cilazaprilum",
    "telmisartanum",
    "hydrochlorothiazidum",
    "simvastatin",
    "doxorubicin",
    "bleomycin",
    "vinblastine",
    "dacarbazine",
    "fluorouracil",
    "remdesivir",
    "palivizumab",
    "midazolam",
    "fentanyl",
    # added 2026-11-04: opioid with parent + M3G/M6G metabolite popPK models and PD
    # (pupil, pain, respiration); its CPIC guideline (OPRM1/COMT) is not actionable, so dph
    # keeps codeine as its opioid
    "morphine",
    # moved from ddd (2026-09-28): parent + two metabolites on PK_3M_9C; its popPK truth is an
    # unreviewed draft, so it is not part of the ground-truth panel
    "brexpiprazole",
]


def drugs_of_interest() -> list[str]:
    """Return the configured drugs-of-interest names (env override supported)."""
    env = os.environ.get("PHARMACOLIB_DRUGS_OF_INTEREST")
    if env:
        return [x.strip() for x in env.split(",") if x.strip()]
    return list(DRUGS_OF_INTEREST)


def _name_candidates(name: str) -> list[str]:
    """Slug candidates for a drug name, including Latin-INN normalisations.

    e.g. 'doxazosinum' -> ['doxazosinum', 'doxazosin'];
         'hydrochlorothiazidum' -> [..., 'hydrochlorothiazide'].
    """
    n = name.strip().lower()
    cands = [n]
    if n.endswith("idum"):
        cands.append(n[:-4] + "ide")   # ...idum -> ...ide
    if n.endswith("um"):
        cands.append(n[:-2])           # ...um   -> ...
    return cands


def find_drug_dir_fuzzy(name, *, drugs_only: bool = False):
    """Like find_drug_dir but tolerant of Latin INN endings; None if not found.

    drugs_only skips the toxin store even in toxin mode. Callers that are asking about a DRUG
    panel need it: the toxin groups cover thousands of chemicals, so a drug name frequently
    also exists as an identity-only toxin directory, and in toxin mode that empty namesake
    would win.
    """
    if toxin_mode() and not drugs_only:
        for cand in _name_candidates(name):
            t = TOXINS / _toxin_slug(cand)
            if t.is_dir():
                return t
    for cand in _name_candidates(name):
        slug = cand if cand.startswith("drug_") else f"drug_{cand}"
        for root in drug_roots():
            p = root / slug
            if p.is_dir():
                return p
    return None


def drugs_of_interest_dirs(names=None) -> list[Path]:
    """Resolve the configured drugs-of-interest to existing drug_* directories.

    Unresolved names are reported (warning) and skipped.  Order is preserved and
    duplicates removed.
    """
    names = list(names) if names is not None else drugs_of_interest()
    dirs: list[Path] = []
    seen: set[Path] = set()
    missing: list[str] = []
    for n in names:
        d = find_drug_dir_fuzzy(n)
        if d is None:
            missing.append(n)
        elif d not in seen:
            seen.add(d)
            dirs.append(d)
    if missing:
        print(f"[dbs] WARNING: {len(missing)} drug(s) not found in the KB: {', '.join(missing)}")
    return dirs


# ── "diverse panel" (the 'dph' source) ───────────────────────────────────────────
#
# A second curated 18-drug panel, disjoint from DRUGS_OF_INTEREST ('dbs'), chosen for
# breadth: 6 flagship pharmacogenomics-guideline drugs (each a different CPIC/DPWG gene &
# therapeutic area) + 12 common ATC drugs spread across therapeutic classes (A/C/H/J/L/M/N/R).
# Override at run time with PHARMACOLIB_DRUGS_DPH="name1,name2,...".
DRUGS_DPH = [
    # 6 pharmacogenomics-guideline drugs (not in dbs) — distinct genes/areas
    "warfarin",         # B01 anticoagulant       — VKORC1 / CYP2C9
    "clopidogrel",      # B01 antiplatelet        — CYP2C19
    "codeine",          # N02 opioid analgesic    — CYP2D6
    "azathioprine",     # L04 immunosuppressant   — TPMT / NUDT15
    "abacavir",         # J05 antiviral           — HLA-B*57:01
    "tamoxifen",        # L02 endocrine therapy   — CYP2D6
    # 12 common ATC drugs (not in dbs) — spread across ATC first levels
    "metformin",        # A10 antidiabetic
    "omeprazole",       # A02 proton-pump inhibitor
    "amlodipine",       # C08 calcium-channel blocker
    "atorvastatin",     # C10 statin
    "levothyroxine",    # H03 thyroid hormone
    "amoxicillin",      # J01 beta-lactam antibiotic
    "ciprofloxacin",    # J01 fluoroquinolone
    "methotrexate",     # L01/L04 antineoplastic/antirheumatic
    "diclofenac",       # M01 NSAID
    "diazepam",         # N05 benzodiazepine
    "salbutamol",       # R03 beta-2 agonist (bronchodilator)
    "montelukast",      # R03 leukotriene antagonist
]


def drugs_dph() -> list[str]:
    """Return the configured diverse-panel ('dph') drug names (env override supported)."""
    env = os.environ.get("PHARMACOLIB_DRUGS_DPH")
    if env:
        return [x.strip() for x in env.split(",") if x.strip()]
    return list(DRUGS_DPH)


def drugs_dph_dirs(names=None) -> list[Path]:
    """Resolve the 'dph' panel to existing drug_* directories (mirrors drugs_of_interest_dirs)."""
    return drugs_of_interest_dirs(names if names is not None else drugs_dph())


# ── "ddd" panel — THE GROUND-TRUTH PANEL ──────────────────────────────────────────────
# This panel is defined by curation, not by therapeutic area: it is the set of drugs that carry
# (or are being prepared to carry) hand-authored ground truth in data/truth, so it
# tracks data/truth/curated.yaml. Every other panel (dbs/dph/dse) is a drug selection;
# this one is the scoring set — eval_truth, eval_truth_pd, eval_truth_pgx and eval_benchmark
# all score against the truth files these drugs carry.
# Membership here is NOT what makes a drug scored: the scorers key off the presence of a
# _truth_*.yaml and silently skip a drug without one, so an uncurated member (see clopidogrel
# below) is inert to scoring until its truth is authored.
# Override at run time with PHARMACOLIB_DRUGS_DDD="name1,name2,...". Latin INN forms resolve
# to the English slug (find_drug_dir_fuzzy), same as the other panels.
DRUGS_DDD = [
    "metformin",
    "ibuprofen",
    "amoxicillin",   # 'amoxycillin' (British) resolves to this KB slug
    "semaglutide",
    "tolvaptan",
    # The only drug curated in ALL THREE domains: popPK (Wright_2017 + Wen_2023 — added for the
    # intermittent-haemodialysis case, θCLHD, which is what Q356 exists for), PD (Wen_2023's
    # Emax model on serum urate) and PGx (Vora_2021 BCRP p.Q141K, Wen_2023 SLC22A12/PDZK1,
    # Chung_2016 HLA-B*58:01).
    "allopurinol",
    # The PK_3M_3C reference: Jung_2024 (clopidogrel + H4 + carboxylic acid, hepatic first-pass
    # compartment) — popPK, PD and PGx truth.
    "clopidogrel",
    # brexpiprazole (Frederiksen_2023_3, the PK_3M_9C reference case) moved to 'dbs' on
    # 2026-09-28: its truth was curated by the LLM, not checked by a person, and ground truth
    # must be human-made or human-checked (else a systematic misreading is confirmed as right).
    # The draft waits as data/truth/drugs/drug_brexpiprazole/papers/_truth_pk.draft.yaml;
    # rename it to _truth_pk.yaml and add the drug back here and to curated.yaml once checked.
]


# ── "do1" panel — oncology drugs with many papers, for the ADR records ─────────────────
# 7 drugs used in cancer treatment that already have the most downloaded full texts (46-105 PDFs
# each, 2026-10-15), chosen so that each carries a different dominant adverse reaction: the
# panel is the test set of the ADR extraction (ADR extraction), as ddd is for popPK/PD/PGx.
#
#   fluorouracil      antimetabolite   DPYD-linked toxicity, mucositis, hand-foot syndrome
#   doxorubicin       anthracycline    cumulative cardiotoxicity, myelosuppression
#   cyclophosphamide  alkylating       haemorrhagic cystitis, myelosuppression
#   carboplatin       platinum         thrombocytopenia, hypersensitivity
#   bleomycin         glycopeptide     pulmonary fibrosis
#   cetuximab         antibody         acneiform rash, infusion reactions, hypomagnesaemia
#   tamoxifen         hormonal         venous thromboembolism, endometrial cancer
# Override at run time with PHARMACOLIB_DRUGS_DO1="name1,name2,...".
DRUGS_DO1 = [
    "fluorouracil",
    "doxorubicin",
    "cyclophosphamide",
    "carboplatin",
    "bleomycin",
    "cetuximab",
    "tamoxifen",
]


def drugs_do1() -> list[str]:
    """Return the configured 'do1' panel drug names (env override supported)."""
    env = os.environ.get("PHARMACOLIB_DRUGS_DO1")
    if env:
        return [x.strip() for x in env.split(",") if x.strip()]
    return list(DRUGS_DO1)


def drugs_do1_dirs(names=None) -> list[Path]:
    """Resolve the 'do1' panel to existing drug_* directories (mirrors drugs_of_interest_dirs)."""
    return drugs_of_interest_dirs(names if names is not None else drugs_do1())


# ── "dku" panel — drugs dosed by therapeutic drug monitoring (precision dosing) ─────────
# 5 drugs whose dose is routinely individualised from measured concentrations, so their popPK
# models are the ones used for model-informed precision dosing (2026-11-16):
#
#   vancomycin     glycopeptide antibiotic   AUC-guided dosing, renal function covariates
#   tacrolimus     calcineurin inhibitor     trough-guided dosing, CYP3A5 genotype
#   busulfan       alkylating (conditioning) AUC-targeted dosing before stem-cell transplant
#   infliximab     anti-TNF antibody         proactive trough monitoring, anti-drug antibodies
#   posaconazole   triazole antifungal       trough monitoring, formulation-dependent absorption
# Override at run time with PHARMACOLIB_DRUGS_DKU="name1,name2,...".
DRUGS_DKU = [
    "vancomycin",
    "tacrolimus",
    "busulfan",
    "infliximab",
    "posaconazole",
]


def drugs_dku() -> list[str]:
    """Return the configured 'dku' panel drug names (env override supported)."""
    env = os.environ.get("PHARMACOLIB_DRUGS_DKU")
    if env:
        return [x.strip() for x in env.split(",") if x.strip()]
    return list(DRUGS_DKU)


def drugs_dku_dirs(names=None) -> list[Path]:
    """Resolve the 'dku' panel to existing drug_* directories (mirrors drugs_of_interest_dirs)."""
    return drugs_of_interest_dirs(names if names is not None else drugs_dku())


# ── "ttd" panel — THE TOXIN GROUND-TRUTH PANEL ────────────────────────────────────────
# The toxin counterpart of ddd, and defined the same way: by CURATION, not by category.
#
# It exists because the tg-* categories cannot express a curated set. tg-* assigns each toxin
# ONE primary category by specificity, and these five elements land in three different groups
# — arsenic/cadmium/chromium in tg-CIG-1, lead in tg-CIG-2, nickel in tg-FOOD-10 — because
# "Cigarette Toxin" outranks "Food Toxin" and "Pollutant" in that ordering. Four heavy metals
# classified by the fact that they occur in cigarette smoke is fine for splitting a corpus
# into runnable chunks and useless for scoring, so the scoring set is named explicitly.
#
# The five are the elements of Dede et al. 2017 (Environ Toxicol Pharmacol 57:104-114),
# "Physiologically-based pharmacokinetic and toxicokinetic models for estimating human
# exposure to five toxic elements through oral ingestion" — a PBPK/TK paper covering all five,
# already on disk for each of them. That paper APPLIES published PBPK models rather than
# fitting new ones (its tables are predicted concentrations, consumption rates and
# biomonitoring schedules; it reports no partition coefficients or half-lives), so it is truth
# for DETECTION and CLASSIFICATION — is this relevant, is it a PBPK/TK model, species human,
# route oral — and not for the parameter payload. Parameter truth needs the sources it cites
# (Liao 2008 for arsenic, Kjellström & Nordberg 1978 for cadmium).
#
# Members resolve to the TOXIN store, so a ttd run needs PHARMACOLIB_TOXIN_MODE=1 —
# scripts/runs/dg/run-group.sh sets it. Override with PHARMACOLIB_TOXINS_TTD="a,b,...".
TOXINS_TTD = [
    "arsenic",
    "cadmium",
    "chromium",
    "nickel",
    "lead",
]


# ── the 'deu' panel — drugs very probably on the EU market ───────────────────────
#
# Too large to inline (about 2000 names) and derived rather than hand-picked, so it lives in
# data/inputs/eu_market_panel.yaml, regenerated by `python -m pharmacolib.eu_market
# --write` when EMA/DrugBank/ATC inputs are refreshed. That module documents the rule and why
# EMA membership alone cannot express it. Override with PHARMACOLIB_DRUGS_DEU="a,b,...".
DRUGS_DEU_FILE = REPO_ROOT / "data" / "inputs" / "eu_market_panel.yaml"


def drugs_deu() -> list[str]:
    """The configured 'deu' panel names (env override supported)."""
    env = os.environ.get("PHARMACOLIB_DRUGS_DEU")
    if env:
        return [x.strip() for x in env.split(",") if x.strip()]
    if not DRUGS_DEU_FILE.is_file():
        print(f"[paths] deu: {DRUGS_DEU_FILE.name} missing — run "
              f"`python -m pharmacolib.eu_market --write`")
        return []
    import yaml as _yaml
    data = _yaml.safe_load(DRUGS_DEU_FILE.read_text(encoding="utf-8")) or {}
    return [str(x) for x in (data.get("drugs") or [])]


def drugs_deu_dirs(names=None) -> list[Path]:
    """Resolve the 'deu' panel to existing drug_* directories.

    Unresolved names are counted rather than listed one by one: the panel is generated FROM
    the store, so a miss means the store changed since it was written, and a thousand-line
    report would bury that.
    """
    out, missing = [], 0
    for n in (names if names is not None else drugs_deu()):
        d = find_drug_dir(n)
        if d and d.is_dir():
            out.append(d)
        else:
            missing += 1
    if missing:
        print(f"[paths] deu: {missing} name(s) no longer in the store — regenerate with "
              f"`python -m pharmacolib.eu_market --write`")
    return out


def toxins_ttd() -> list[str]:
    """The configured 'ttd' toxin panel names (env override supported)."""
    env = os.environ.get("PHARMACOLIB_TOXINS_TTD")
    if env:
        return [x.strip() for x in env.split(",") if x.strip()]
    return list(TOXINS_TTD)


def toxins_ttd_dirs(names=None) -> list[Path]:
    """Resolve the 'ttd' panel to existing toxin_* directories. Unresolved names are reported
    and skipped, mirroring drugs_of_interest_dirs."""
    out, missing = [], []
    for n in (names if names is not None else toxins_ttd()):
        d = TOXINS / _toxin_slug(n)
        (out if d.is_dir() else missing).append(d if d.is_dir() else n)
    if missing:
        print(f"[paths] ttd: {len(missing)} toxin(s) not in the store: {missing}")
    return out


# ── "dn1" panel — non-ATC drugs likely to carry a simulatable model ─────────────────
# 15 drugs WITHOUT a WHO ATC code (drugs_non_atc/), chosen 2026-10-07 for the probability that
# the literature describes a popPK, PK-PD or pharmacogenetic model of them. Duplicates of an ATC
# drug under another name (aspirin, indomethacin, glyburide, dipyrone, thioguanine — DrugBank
# carries both) were excluded: their papers are already read by the ATC twin. Ranked by PubMed
# hits for popPK/PBPK, PK-PD/exposure-response and pharmacogenetic queries:
#   endoxifen (tamoxifen's CYP2D6 metabolite, popPK + CYP2D6), dimethyltryptamine, midomafetamine
#   (MDMA, CYP2D6), psilocybin (psilocin popPK-PD), arketamine, bufuralol (CYP2D6 probe),
#   methylene blue (G6PD); TB oxazolidinones sutezolid, contezolid; islatravir; temsavir
#   (fostemsavir's active moiety); beta-lactamase inhibitors taniborbactam, durlobactam,
#   zidebactam (PK-PD target attainment); artefenomel (antimalarial PK-PD).
# Override at run time with PHARMACOLIB_DRUGS_DN1="name1,name2,...".
DRUGS_DN1 = [
    "endoxifen",
    "dimethyltryptamine",
    "midomafetamine",
    "psilocybin",
    "arketamine",
    "bufuralol",
    "methylene_blue",
    "sutezolid",
    "contezolid",
    "islatravir",
    "temsavir",
    "taniborbactam",
    "durlobactam",
    "zidebactam",
    "artefenomel",
]


def drugs_dn1() -> list[str]:
    """Return the configured 'dn1' panel drug names (env override supported)."""
    env = os.environ.get("PHARMACOLIB_DRUGS_DN1")
    if env:
        return [x.strip() for x in env.split(",") if x.strip()]
    return list(DRUGS_DN1)


def drugs_dn1_dirs(names=None) -> list[Path]:
    """Resolve the 'dn1' panel to existing drug_* directories (mirrors drugs_of_interest_dirs)."""
    return drugs_of_interest_dirs(names if names is not None else drugs_dn1())


# ── "tn1" panel — toxins likely to carry a PBPK/TK, TD or toxicogenetic model ─────────
# The toxin counterpart of dn1: 15 toxins whose kinetics (popTK/PBPK), dynamics (TD) or
# genetic modifiers (TDx: GSTT1, CYP2E1, PON1, ADH1B/ALDH2 …) are modelled in the literature
# well enough for the PK / PD / PGx templates. Ranked 2026-10-07 by PubMed hits for PBPK/TK
# models, toxicodynamic/dose-response models and polymorphism studies. The five ttd elements
# are not repeated here.
#   PFAS (PFOA, PFOS: one-compartment human half-lives), solvents with classic PBPK models
#   (trichloroethylene, tetrachloroethylene, dichloromethane — GSTT1, chloroform, benzene,
#   toluene, styrene), bisphenol A, TCDD, methylmercury, chlorpyrifos (PBPK/PD on AChE, PON1),
#   ethanol and methanol (Michaelis-Menten elimination; ADH/ALDH genotype).
# Members resolve to the TOXIN store, so a tn1 run needs PHARMACOLIB_TOXIN_MODE=1 (as ttd).
# Override with PHARMACOLIB_TOXINS_TN1="a,b,...".
TOXINS_TN1 = [
    "perfluorooctanoic_acid",
    "perfluorooctanesulfonic_acid",
    "trichloroethylene",
    "tetrachloroethylene",
    "dichloromethane",
    "chloroform",
    "benzene",
    "toluene",
    "styrene",
    "bisphenol_a",
    "2378_tetrachlorodibenzo_p_dioxin",
    "methylmercury",
    "chlorpyrifos",
    "ethanol",
    "methanol",
]


def toxins_tn1() -> list[str]:
    """The configured 'tn1' toxin panel names (env override supported)."""
    env = os.environ.get("PHARMACOLIB_TOXINS_TN1")
    if env:
        return [x.strip() for x in env.split(",") if x.strip()]
    return list(TOXINS_TN1)


def toxins_tn1_dirs(names=None) -> list[Path]:
    """Resolve the 'tn1' panel to existing toxin_* directories (mirrors toxins_ttd_dirs)."""
    out, missing = [], []
    for n in (names if names is not None else toxins_tn1()):
        d = TOXINS / _toxin_slug(n)
        (out if d.is_dir() else missing).append(d if d.is_dir() else n)
    if missing:
        print(f"[paths] tn1: {len(missing)} toxin(s) not in the store: {missing}")
    return out


def drugs_ddd() -> list[str]:
    """Return the configured 'ddd' panel drug names (env override supported)."""
    env = os.environ.get("PHARMACOLIB_DRUGS_DDD")
    if env:
        return [x.strip() for x in env.split(",") if x.strip()]
    return list(DRUGS_DDD)


def drugs_ddd_dirs(names=None) -> list[Path]:
    """Resolve the 'ddd' panel to existing drug_* directories (mirrors drugs_of_interest_dirs)."""
    return drugs_of_interest_dirs(names if names is not None else drugs_ddd())


# ── Source resolution (shared by the fetch / download / extract pipelines) ────────

def dirs_from_view(view_root: Path) -> list[Path]:
    """Resolve every symlink under a *_view_* directory to its real drug_* dir."""
    seen: set[Path] = set()
    result: list[Path] = []
    if not view_root.exists():
        return result
    for entry in view_root.rglob("*"):
        if entry.is_symlink():
            target = entry.resolve()
            if target.is_dir() and target.name.startswith("drug_") and target not in seen:
                seen.add(target)
                result.append(target)
    return sorted(result)


# ── "dse" panel (semaglutide, the metabolic drugs around it, and PGx-guideline drugs) ──
# 19 drugs. Redesigned 2026-10-03 for extraction yield: the incretin/metabolic drugs that
# produced popPK records stay, those with no or one popPK record leave, and drugs carrying a
# pharmacogenomic guideline (the `--source pgx` view, none in dbs/dph/ddd) with the most popPK
# records come in — so the panel exercises popPK, PD and PGx on real numbers.
#
#   kept (popPK ≥ 2)     semaglutide, liraglutide, dulaglutide, exenatide (GLP-1 RAs);
#                        glibenclamide (CYP2C9); empagliflozin (UGT1A9/2B7); rosuvastatin
#                        (SLCO1B1 + ABCG2)
#   added (PGx guideline) amiodarone, carbamazepine (HLA-B/A), tramadol (CYP2D6),
#                        acenocoumarol (CYP2C9/VKORC1), metamizole sodium, venlafaxine,
#                        propranolol, paroxetine (CYP2D6), acetylsalicylic acid, kanamycin
#                        (MT-RNR1), disopyramide, glimepiride (CYP2C9, DPWG)
#
# Taken out 2026-10-03 (popPK 0–1 after their runs): lixisenatide, tirzepatide, retatrutide,
# orforglipron, pramlintide, repaglinide, pioglitazone, sitagliptin, dapagliflozin,
# tolbutamide, topiramate. Taken out 2026-09-30 (zero popPK and PGx, ≤16 PDFs): albiglutide,
# beinaglutide, survodutide, mazdutide, cagrilintide, petrelintide, taspoglutide,
# efpeglenatide, ecnoglutide.
# Override at run time with PHARMACOLIB_DRUGS_DSE="name1,name2,...".
DRUGS_DSE = [
    "semaglutide",
    "liraglutide",
    "dulaglutide",
    "exenatide",
    "glibenclamide",
    "empagliflozin",
    "rosuvastatin",
    "amiodarone",
    "carbamazepine",
    "tramadol",
    "acenocoumarol",
    "metamizole_sodium",
    "venlafaxine",
    "propranolol",
    "paroxetine",
    "acetylsalicylic_acid",
    "kanamycin",
    "disopyramide",
    "glimepiride",
]


def drugs_dse() -> list[str]:
    """Return the configured 'dse' panel drug names (env override supported)."""
    env = os.environ.get("PHARMACOLIB_DRUGS_DSE")
    if env:
        return [x.strip() for x in env.split(",") if x.strip()]
    return list(DRUGS_DSE)


def drugs_dse_dirs(names=None) -> list[Path]:
    """Resolve the 'dse' panel to existing drug_* directories (mirrors drugs_of_interest_dirs)."""
    return drugs_of_interest_dirs(names if names is not None else drugs_dse())


def resolve_source_dirs(source: str = "all", drug=None, toxin=None) -> list[Path]:
    """Resolve a source selector to a list of drug_*/toxin_* directories.

    source: 'all' | 'dbs' | 'dph' | 'ddd' | 'ttd' | 'dse' | 'deu' | 'dn1' | 'do1' | 'dku' | 'tn1' | 'pgx' |
    'pgx_only' | 'atc' |
    'combinations' | 'toxins' | 'dg-*' (an ATC run group, e.g. 'dg-C09A').
    When *drug* (or *toxin*) is given it overrides *source* and returns just that one directory.

    'dph' is a second curated 18-drug diverse panel (6 PGx + 12 ATC), disjoint from 'dbs'.

    'pgx' and 'dbs' are independent selection criteria (curated drugs-of-interest list vs.
    "has a PGx guideline") and legitimately overlap — several dbs-listed drugs also have a
    CPIC/DPWG guideline. 'pgx_only' is 'pgx' with BOTH curated panels ('dbs' and 'dph')
    removed, for a combined dbs+dph+pgx run (e.g. dbspgx.sh-style) that wants each drug
    processed exactly once instead of twice. 'dbs', 'dph' and 'pgx' themselves are unchanged —
    still resolve their full, independent sets for standalone use.
    """
    if toxin:
        return [find_toxin_dir(toxin)]
    if drug:
        return [find_drug_dir(drug)]
    if source == "all":
        return iter_drug_dirs()
    if source == "toxins":
        return iter_toxin_dirs()
    if source == "dbs":
        return drugs_of_interest_dirs()
    if source == "dph":
        return drugs_dph_dirs()
    if source == "ddd":
        return drugs_ddd_dirs()
    if source == "ttd":
        return toxins_ttd_dirs()
    if source == "do1":
        return drugs_do1_dirs()
    if source == "dku":
        return drugs_dku_dirs()
    if source == "dn1":
        return drugs_dn1_dirs()
    if source == "tn1":
        return toxins_tn1_dirs()
    if source == "deu":
        return drugs_deu_dirs()
    if source == "dse":
        return drugs_dse_dirs()
    if source == "pgx":
        return dirs_from_view(DRUGS_VIEW_PGX)
    if source == "pgx_only":
        # 'pgx' minus BOTH curated panels ('dbs' and 'dph'), so a combined
        # dbs + dph + pgx_only run processes each drug exactly once (the dbs- and dph-listed
        # PGx drugs are handled by their own panel runs).
        excl = set(drugs_of_interest_dirs()) | set(drugs_dph_dirs())
        return [d for d in dirs_from_view(DRUGS_VIEW_PGX) if d not in excl]
    if source == "atc":
        return dirs_from_view(DRUGS_VIEW_ATC)
    if source == "combinations":
        return dirs_from_view(DRUGS_VIEW_COMBINATIONS)
    if str(source).startswith("tg-"):
        # T3DB-derived toxin run group (data/inputs/toxin_groups.yaml). Always the toxin
        # store, never the drug copy of a toxin — see toxin_groups.group_dirs.
        from pharmacolib.toxin_groups import group_dirs as _tg_dirs
        return _tg_dirs(source)
    if str(source).startswith("dg-"):
        # ATC-derived run group (data/inputs/drug_groups.yaml) — the unit a full-corpus run is
        # split into. Imported lazily: drug_groups imports this module.
        from pharmacolib.drug_groups import group_dirs
        return group_dirs(source)
    raise ValueError(f"unknown source: {source!r} "
                     "(use 'all', 'dbs', 'dph', 'ddd', 'dse', 'dn1', 'do1', 'dku', 'tn1', 'ttd', 'pgx', "
                     "'pgx_only', 'atc', "
                     "'combinations', 'toxins', a 'dg-*' ATC group or a 'tg-*' toxin "
                     "group — see `python -m pharmacolib.drug_groups --list` / "
                     "`--list` on toxin_groups)")
