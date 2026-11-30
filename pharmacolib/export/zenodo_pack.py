"""Package the public Zenodo datasets from the knowledge base.

Two datasets, both public; the raw knowledge base stays on institutional storage. Both use the
knowledge base's own layout, relative to its root (`drugs/drug_x/...`, `drugs_non_atc/...`,
`toxins/...`), so unpacking the two into one directory gives a knowledge base the code reads
with `PHARMACOLIB_KB_ROOT=<that directory>`. The code is not packaged: it is the GitHub
repository at the commit recorded in RELEASE.json.

  research  per drug: manifest.yaml, the stage files (records, provenance, curation status,
            scores), the PubMed query results and paper selection decisions, the bibliographic
            metadata of every paper, models/, sim/, chart readings, CPIC and molar-mass sources.
            A paper whose FILE is not redistributable keeps its values and verdicts but loses
            the words copied from it (quotes, evidence sentences, table hints, abstracts, and
            any string over 11 words — graph_policy's rule). DrugBank and WHO ATC source files
            are left out; manifest.yaml keeps DrugBank's CC0 open data only, the fields of its
            full database ship empty (`clean_manifest`; `drugbank_restore` refills them).
            Download URLs are not shipped.
  corpus    per drug: the PDF, the TEI (GROBID or the open-access JATS converted to TEI), the
            extracted text, tables and figure images of papers whose FILE licence permits
            redistribution (`license_evidence.file_license`, written by `literature.license`).
            A copy of unknown origin (`fallback`, `manual`, `publisher_direct`, a URL no
            open-access location matches) has no file licence and is never shipped. A file
            held by several drugs is stored once per tar shard; the other copies are tar
            hard links, so every drug folder is restored on extraction.

    python -m pharmacolib.export.zenodo_pack --dataset corpus --source ddd --dry-run
    python -m pharmacolib.export.zenodo_pack --dataset research --source ddd --out OUT
    python -m pharmacolib.export.zenodo_pack --dataset corpus --source ddd --out OUT
    python -m pharmacolib.export.zenodo_pack --verify OUT/corpus
    # the demo corpus: the redistributable PDFs of two panels, into a new Zenodo draft
    python -m pharmacolib.export.zenodo_pack --dataset corpus --demo --source ddd,dku --zenodo new

    # rebuild a knowledge base from the two
    mkdir KB && tar -xf OUT/research/research-*.tar -C KB && for t in OUT/corpus/corpus-*.tar; do tar -xf $t -C KB; done

  corpus-demo  (--demo) the corpus's PDFs only, of a few panels: a small sample of the corpus.

Run `literature.license --source X --with-text --since DATE --memo FILE` first: a paper with
no `license_evidence` counts as closed. README.md, NOTICE.md, CITATION.cff and .zenodo.json
are written next to the tars from the counts of the build and `config/zenodo.yaml` (creators,
licence, deposition, links). Nothing is uploaded without --zenodo; `--zenodo new` creates the
draft deposition, `--zenodo ID` fills an existing draft, and both set its metadata from
.zenodo.json. Publishing is left to the Zenodo web page.
"""
from __future__ import annotations

import argparse
import csv
import datetime as dt
import hashlib
import io
import json
import os
import re
import subprocess
import sys
import tarfile
import time
from pathlib import Path

import yaml

from pharmacolib import paths
from pharmacolib import publication_safety as ps
from pharmacolib.export import drugbank_restore as dbr
from pharmacolib.export import graph_policy as gp
from pharmacolib.export import release_meta as rm
from pharmacolib.export import release_tables as rt
from pharmacolib.literature import license as lic

CORPUS_CLASSES = ("redistribute", "redistribute-nd")      # NC variants only with --allow-nc
KB_ROOTS = ("drugs", "drugs_non_atc", "toxins")
MANIFEST_FIELDS = ["path", "archive", "bytes", "sha256", "link_to", "kind", "drug", "stem",
                   "paper_key", "doi", "pmid", "title", "authors", "year", "journal",
                   "file_license", "licence_basis", "version", "license_checked"]

# columns that must hold a value in at least one row, else the build fails; any other column
# empty in every row is not shipped (release_meta.check_manifest)
MANIFEST_REQUIRED = ("path", "archive", "bytes", "sha256", "kind", "drug", "file_license",
                     "licence_basis", "license_checked")

# papers/ files of the research dataset: stage files (records, provenance, curation, scores) and
# the literature selection (query hits, triage, wanted, pruned)
RESEARCH_PAPER_RE = re.compile(
    r"^(pubmed_results\.yaml|_(transcribe|validate|review|interpret|locate|screen|crosscheck|"
    r"xcheck|crosstruth|species|pk_models|pd_|pgx_|pk_relevance|pk_abstract_triage|adr_|curated|"
    r"token_usage|engineer|truth|wanted_pdfs|pruned_irrelevant)[^/]*\.yaml)$", re.I)
RESEARCH_DRUG_FILES = ("manifest.yaml", "_stage_stamps.yaml")
RESEARCH_DIRS = ("models", "sim")
RESEARCH_SOURCES = ("cpic.yaml", "pubchem_molar_mass.yaml")   # DrugBank (not redistributable) / WHO ATC left out
# fields holding a paper's own words; cut on every paper that is not redistributable
VERBATIM_KEYS = {"quote", "dosing_evidence", "model_statement", "interpretation_flags",
                 "disagreements", "reason", "final_table_hint", "abstract", "cell_text",
                 "column_header", "evidence", "snippet", "raw"}
CHART_TEXT_KEYS = {"title", "notes", "caption", "description", "legend"}
# never shipped, whatever the licence: publisher abstracts in metadata, download provenance
META_DROP = ("abstract", "failed_sources", "pdf_url")
UNVERIFIED_SOURCES = {"fallback", "manual", "publisher_direct"}


def corpus_re(stem: str) -> re.Pattern:
    """Files in extracted/ that are the paper's own content (corpus only). Anchored on the stem
    followed by a known suffix, so 'Van_2013' does not take 'Van_2013_2_table_1.json'."""
    return re.compile(rf"^{re.escape(stem)}_(extracted\.(tei\.xml|txt)|extracted\.tei\.xml\.jats_tried|"
                      rf"table_(p\d+_)?\d+\.(json|md)|figure_\d+\.png)$")


def chart_re(stem: str) -> re.Pattern:
    """Chart readings (the pipeline's own text): research dataset."""
    return re.compile(rf"^{re.escape(stem)}_figure_\d+_chart_data\.json$")


# ── helpers ─────────────────────────────────────────────────────────────────────────────

def _sha_bytes(b: bytes) -> str:
    return hashlib.sha256(b).hexdigest()


def _sha(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as fh:
        for blk in iter(lambda: fh.read(1 << 20), b""):
            h.update(blk)
    return h.hexdigest()


_LOADER = getattr(yaml, "CSafeLoader", yaml.SafeLoader)      # the C parser: ~10x faster, same result
_DUMPER = getattr(yaml, "CDumper", yaml.Dumper)


def _load(p: Path):
    try:
        return yaml.load(p.read_text(encoding="utf-8"), Loader=_LOADER)
    except (OSError, yaml.YAMLError, UnicodeDecodeError):
        return None


def _dump(obj) -> bytes:
    return yaml.dump(obj, Dumper=_DUMPER, allow_unicode=True, sort_keys=False,
                     default_flow_style=False).encode("utf-8")


# {"git": short commit, "git_url": commit URL, "development": {commits}} of the public repository, set
# by main() when stage stamps name the history of a predecessor checkout (--stage-repo); empty
# otherwise. Only stamps naming a commit in "development" are rewritten.
_PUBLIC_STAMP: dict = {}


def public_stamps(data: bytes) -> bytes:
    """A shipped _stage_stamps.yaml that names this repository's release commit.

    The stamps of the knowledge base name commits of the development history that preceded the public
    repository. Each stage keeps that commit as `development_commit` (with '+dirty' when the tree
    differed) and gets `git` / `git_url` naming the release commit of the public repository, which
    holds the same code without the earlier history. A stage that ran in this repository already
    names a public commit and is left as it is. Unchanged when no public commit is set."""
    if not _PUBLIC_STAMP:
        return data
    try:
        doc = yaml.safe_load(data.decode("utf-8"))
    except (UnicodeDecodeError, yaml.YAMLError):
        return data
    if not isinstance(doc, dict):
        return data
    out: dict = {}
    for stage, st in doc.items():
        if (not isinstance(st, dict) or not st.get("git")
                or str(st["git"]).split("+")[0] not in _PUBLIC_STAMP.get("development", set())):
            out[stage] = st
            continue
        new: dict = {}
        for k, v in st.items():
            if k == "git":
                new["git"] = _PUBLIC_STAMP["git"]
                new["git_url"] = _PUBLIC_STAMP["git_url"]
                new["development_commit"] = v
            else:
                new[k] = v
        out[stage] = new
    return _dump(out)


def _git(*args: str) -> str:
    return subprocess.run(["git", *args], cwd=paths.REPO_ROOT, capture_output=True, text=True,
                          check=True).stdout.strip()


def kb_rel(d: Path) -> str:
    """'drugs/drug_x' — the drug folder relative to the knowledge base root."""
    root = d.parent.name
    if root not in KB_ROOTS:
        raise ValueError(f"{d}: parent {root!r} is not one of {KB_ROOTS}")
    return f"{root}/{d.name}"


def release_info(args) -> dict:
    """The build's own identity: one snapshot date, one commit (and tag), the dirty state and
    whether the build was told to ignore it. README, CITATION.cff, .zenodo.json, the Zenodo
    description and RELEASE.json all read these values."""
    st = rm.git_state()
    now = dt.datetime.now(dt.timezone.utc)
    return {"created": now.isoformat(timespec="seconds"), "snapshot_date": now.date().isoformat(),
            "dataset": args.dataset, "source": args.source, "git_commit": st["commit"],
            "git_describe": st["describe"], "git_tag": st["tag"], "git_dirty": st["dirty"],
            "git_url": st.get("url", ""), "git_commit_url": st.get("commit_url", ""),
            "git_tag_url": st.get("tag_url", ""),
            "git_dirty_paths": st["dirty_paths"], "git_pushed": st["pushed"],
            "allow_dirty": bool(getattr(args, "allow_dirty", False)),
            "allow_untagged": bool(getattr(args, "allow_untagged", False)),
            "licence_policy": {"allow_nc": args.allow_nc,
                               "include_supplements": args.include_supplements},
            "python": sys.version.split()[0]}


CONFIG = paths.REPO_ROOT / "pharmacolib" / "config" / "zenodo.yaml"


def variant(args) -> str:
    """research | corpus | corpus-nc | corpus-demo: the shard prefix, the output folder and the
    config/zenodo.yaml entry."""
    if args.dataset != "corpus":
        return args.dataset
    return "corpus-demo" if getattr(args, "demo", False) else \
        "corpus-nc" if args.nc_only else "corpus"


def config() -> dict:
    return yaml.safe_load(CONFIG.read_text(encoding="utf-8")) or {}


def paper_key(meta: dict, stem: str) -> str:
    """One key per paper across drug folders: DOI, else PMID, else the stem."""
    doi = str(meta.get("doi") or "").strip().lower()
    if doi:
        return "doi:" + doi
    pmid = str(meta.get("pmid") or "").strip()
    return f"pmid:{pmid}" if pmid else "stem:" + stem


def shippable(meta: dict | None, allow_nc: bool, nc_only: bool = False) -> tuple[bool, str]:
    """(ship?, reason) from the FILE licence only. nc_only ships the NC files alone (the
    non-commercial corpus, the complement of the default one)."""
    ev = (meta or {}).get("license_evidence") or {}
    if not ev:
        return False, "no_license_evidence"
    fl = str(ev.get("file_license") or "")
    if not fl:
        return False, f"unverified:{ev.get('basis')}"
    cls = lic.text_class(fl)
    if cls not in CORPUS_CLASSES:
        return False, f"class:{cls}"
    if "-nc" in fl and not (allow_nc or nc_only):
        return False, "nc_excluded"
    if nc_only and "-nc" not in fl:
        return False, "not_nc"
    return True, cls


def open_stems(d: Path, allow_nc: bool) -> tuple[dict[str, dict], set[str]]:
    """({stem: metadata}, stems whose file may be redistributed) for one drug folder."""
    metas, ok = {}, set()
    for mp in sorted((d / "papers").glob("*_metadata.yaml")):
        stem = mp.name[: -len("_metadata.yaml")]
        m = _load(mp)
        if not isinstance(m, dict):
            continue
        metas[stem] = m
        if shippable(m, allow_nc)[0]:
            ok.add(stem)
    return metas, ok


class Shards:
    """Tar shards of at most `limit` bytes, one series per KB root. A file whose bytes are already
    in the open shard is added as a hard link to its first copy. Each root keeps its own open
    shard, because the drug folders come sorted by name across the roots, not root by root."""

    def __init__(self, out: Path, prefix: str, limit: int, gzip: bool = False, on_close=None):
        self.out, self.prefix, self.limit, self.gzip = out, prefix, limit, gzip
        self.on_close = on_close                   # called with (shard path, its rows) once written
        self.n: dict[str, int] = {}                # root → shards opened so far
        self.open_: dict[str, dict] = {}           # root → {tar, name, size, seen, rows}
        self.rows: list[dict] = []

    def _open(self, root: str) -> dict:
        self._close(root)
        self.n[root] = self.n.get(root, 0) + 1
        name = f"{self.prefix}-{root}-{self.n[root]:03d}.tar" + (".gz" if self.gzip else "")
        tar = tarfile.open(self.out / name, "w:gz" if self.gzip else "w", format=tarfile.PAX_FORMAT)
        # seen: sha → first arcname in this shard
        self.open_[root] = s = {"tar": tar, "name": name, "size": 0, "seen": {}, "rows": []}
        return s

    def _close(self, root: str):
        s = self.open_.pop(root, None)
        if s:
            s["tar"].close()
            if self.on_close:
                self.on_close(self.out / s["name"], s["rows"])

    def close(self):
        for root in list(self.open_):
            self._close(root)

    def add(self, arc: str, data: bytes | None = None, src: Path | None = None, **row):
        root = arc.split("/", 1)[0]
        if data is None:
            data = src.read_bytes()
        sha = _sha_bytes(data)
        s = self.open_.get(root)
        if s is None or (s["size"] and s["size"] + len(data) > self.limit and sha not in s["seen"]):
            s = self._open(root)
        link = s["seen"].get(sha)
        ti = tarfile.TarInfo(arc)
        ti.mtime = int(src.stat().st_mtime) if src is not None else int(dt.datetime.now().timestamp())
        ti.mode = 0o644
        if link:
            ti.type, ti.linkname = tarfile.LNKTYPE, link
            s["tar"].addfile(ti)
        else:
            ti.size = len(data)
            s["tar"].addfile(ti, io.BytesIO(data))
            s["seen"][sha] = arc
            s["size"] += len(data)
        r = {"path": arc, "archive": s["name"], "bytes": len(data), "sha256": sha,
             "link_to": link or "", **row}
        self.rows.append(r)
        s["rows"].append(r)


# ── corpus ──────────────────────────────────────────────────────────────────────────────

def corpus_files(d: Path, stem: str, include_supp: bool) -> list[tuple[Path, str]]:
    pdir, edir = d / "papers", d / "extracted"
    out = []
    if (pdir / f"{stem}.pdf").is_file():
        out.append((pdir / f"{stem}.pdf", "pdf"))
    if edir.is_dir():
        rx = corpus_re(stem)
        for p in sorted(edir.iterdir()):
            if rx.match(p.name):
                kind = "tei" if p.name.endswith(".tei.xml") else "text" if p.name.endswith(".txt") else \
                    "table" if "_table_" in p.name else "figure" if p.name.endswith(".png") else "marker"
                out.append((p, kind))
        if include_supp and (edir / f"{stem}_supplement.txt").is_file():
            out.append((edir / f"{stem}_supplement.txt", "supplement"))
    if include_supp:
        for p in sorted(pdir.glob(f"{stem}_supplement*")):
            if p.is_file():
                out.append((p, "supplement"))
            elif p.is_dir():
                out += [(f, "supplement") for f in sorted(p.rglob("*")) if f.is_file()]
    return out


def build_corpus(dirs, out: Path, args, on_close=None) -> tuple[list[dict], dict]:
    rep: dict[str, int] = {}
    kinds = set(args.kinds.split(",")) if getattr(args, "kinds", None) else None
    sh = None if args.dry_run else Shards(out, variant(args), int(args.shard_gb * (1 << 30)),
                                           gzip=args.gzip, on_close=on_close)
    rows: list[dict] = []
    for d in dirs:
        rel = kb_rel(d)
        metas, _ = open_stems(d, args.allow_nc)
        for stem, meta in metas.items():
            ok, why = shippable(meta, args.allow_nc, args.nc_only)
            rep[why] = rep.get(why, 0) + 1
            if not ok:
                continue
            files = corpus_files(d, stem, args.include_supplements)
            if not files:
                rep["no_file_on_disk"] = rep.get("no_file_on_disk", 0) + 1
                continue
            ev = meta["license_evidence"]
            info = {"drug": d.name, "stem": stem, "paper_key": paper_key(meta, stem),
                    "doi": meta.get("doi", ""), "pmid": meta.get("pmid", ""),
                    "title": meta.get("title", ""), "authors": meta.get("authors", ""),
                    "year": meta.get("year", ""), "journal": meta.get("journal", ""),
                    "file_license": ev.get("file_license", ""), "licence_basis": ev.get("basis", ""),
                    "version": ev.get("version", ""), "license_checked": meta.get("license_checked", "")}
            if kinds:
                files = [(s, k) for s, k in files if k in kinds]
                if not files:
                    rep["kind_not_shipped"] = rep.get("kind_not_shipped", 0) + 1
                    continue
            for src, kind in files:
                arc = f"{rel}/{src.relative_to(d).as_posix()}"
                if sh is None:
                    rows.append({"path": arc, "bytes": src.stat().st_size, "kind": kind, **info})
                else:
                    sh.add(arc, src=src, kind=kind, **info)
    if sh:
        sh.close()
        rows = sh.rows
    return rows, rep


# ── research ────────────────────────────────────────────────────────────────────────────

def scrub(obj, drop: set[str]):
    """Drop the named fields and shorten any string of more than 11 words (graph_policy's rule)."""
    if isinstance(obj, dict):
        return {k: scrub(v, drop) for k, v in obj.items() if str(k) not in drop}
    if isinstance(obj, list):
        return [scrub(v, drop) for v in obj]
    if isinstance(obj, str) and gp._too_long(obj):
        return gp._shorten(obj)
    return obj


def _stem_of(key) -> str:
    return str(key).split("::")[0]


def research_stage(data, open_: set[str]):
    """A per-paper stage mapping with the words of non-redistributable papers cut. Keys are
    stems or stem::record; a key that names no open paper (drug-level fields included) is cut."""
    if not isinstance(data, dict):
        return scrub(data, VERBATIM_KEYS)
    return {k: (v if _stem_of(k) in open_ else scrub(v, VERBATIM_KEYS)) for k, v in data.items()}


def clean_meta(m: dict) -> dict:
    """Bibliographic record and licence evidence; no abstract, no download URL, and a copy of
    unverifiable origin is named as such rather than by the service it came from."""
    m = {k: v for k, v in m.items() if k not in META_DROP}
    if str(m.get("pdf_source") or "") in UNVERIFIED_SOURCES:
        m["pdf_source"] = "unverified_copy"
    ev = dict(m.get("license_evidence") or {})
    if ev:
        ev.pop("file_url", None)
        if str(ev.get("file_source") or "") in UNVERIFIED_SOURCES:
            ev["file_source"] = "unverified_copy"
        m["license_evidence"] = ev
    return m


def _ema_names(d: Path) -> set[str]:
    """normalize()d EMA medicine names of one drug: the brands that are EMA's, not DrugBank's."""
    out = set()
    for name, key in (("ema_medicines.yaml", "name_of_medicine"), ("ema_orphan.yaml", "medicine_name")):
        for r in _load(d / "sources" / name) or []:
            if isinstance(r, dict) and r.get(key):
                out.add(dbr.normalize(str(r[key])))
    return out


def clean_manifest(m, d: Path):
    """manifest.yaml without what only DrugBank's full database holds.

    DrugBank's CC0 open data (vocabulary: id, name, synonyms; structures) stays. Product names,
    categories, the ClassyFire classification, the molecule type and the groups come from the
    full database, whose terms do not allow redistribution: they ship empty (key kept), and
    `drugbank_restore` fills them back from a licensed copy. Brands that are EMA medicine names
    stay. Toxin manifests (T3DB) are not DrugBank's and pass unchanged."""
    if not isinstance(m, dict) or kb_rel(d).startswith("toxins/"):
        return m
    out = dict(m)
    for f, empty in dbr.EMPTY.items():
        if f in out:
            out[f] = type(empty)() if empty is not None else None
    if m.get("brands"):
        ema = _ema_names(d)
        out["brands"] = [b for b in m["brands"] if dbr.normalize(str(b)) in ema]
    return out


def clean_pubmed(data):
    """Query results: hits, ranks, titles; abstracts are the publisher's and do not ship."""
    return scrub(data, {"abstract"}) if data is not None else data


_MODEL_EXT = {"mo": "Modelica (.mo)", "sbml": "SBML (.sbml)", "cellml": "CellML (.cellml)",
              "m": "MATLAB (.m)", "fmu": "FMU (.fmu)"}


def _model_format(rel: str) -> str | None:
    """The model format of a models/ file — Modelica, SBML, CellML, MATLAB or FMU — or None for
    an auxiliary file (parameter payloads, converters, plots) beside a model."""
    return _MODEL_EXT.get(rel.rsplit(".", 1)[-1].lower() if "." in rel else "")


def _tally_unshipped(d: Path, shipped: set[str], tally: "rm.Tally") -> None:
    """Count what the packager leaves out of one drug folder, by reason."""
    def names(sub: str) -> list[str]:
        try:
            return sorted(os.listdir(d / sub))
        except OSError:
            return []
    for n in names("papers"):
        rel = f"papers/{n}"
        if rel in shipped:
            continue
        if n.lower().endswith(".pdf"):
            tally.exclude("pdf", note="full texts are in the source corpora, when their licence allows")
        elif n.endswith("_abstract.txt"):
            tally.exclude("publisher_abstract_text", note="abstracts are the publishers'")
        elif "_supplement" in n:
            tally.exclude("supplement", note="supplementary files of papers")
        elif n.endswith("_metadata.yaml") or n.startswith("_"):
            tally.exclude("pipeline_file_not_in_research_set", note="working caches not part of the release")
        else:
            tally.exclude("other_paper_folder_file")
    for n in names("extracted"):
        rel = f"extracted/{n}"
        if rel in shipped:
            continue
        kind = ("tei" if n.endswith(".tei.xml") else "text" if n.endswith(".txt") else
                "table" if "_table_" in n else "figure_image" if n.endswith(".png") else "other")
        tally.exclude(f"extracted_{kind}", note="paper content; shipped only in the source corpora "
                                                "for papers whose licence allows it")
    for n in names("sources"):
        rel = f"sources/{n}"
        if rel in shipped:
            continue
        low = n.lower()
        why = ("drugbank_source" if "drugbank" in low else "who_atc_source" if "atc" in low or "who" in low
               else "other_source")
        tally.exclude(why, note={"drugbank_source": "DrugBank full-database files are not redistributable",
                                 "who_atc_source": "WHO ATC/DDD index files",
                                 "other_source": "database source records"}[why])
    for n in names(""):
        if n in ("manifest.yaml", "_stage_stamps.yaml", "papers", "models", "sim", "extracted",
                 "sources"):
            continue
        tally.exclude("other_drug_folder_entry", note="websim, views and other derived folders")


_SCRUB_EXT = {".yaml", ".yml", ".json", ".py", ".mo", ".m", ".md", ".txt", ".csv", ".sbml", ".cellml",
              ".xml", ".sh"}


def scrub_research_bytes(rel: str, data: bytes) -> bytes:
    """A shipped text file without the private host names and machine paths a run left in it
    (publication_safety.scrub_private); binary files (FMUs, archives, images) pass unchanged."""
    if Path(rel).suffix.lower() not in _SCRUB_EXT:
        return data
    try:
        text = data.decode("utf-8")
    except UnicodeDecodeError:
        return data
    out = ps.scrub_private(text)
    return data if out == text else out.encode("utf-8")


def research_items(d: Path, allow_nc: bool, files: dict | None = None, tally: "rm.Tally | None" = None,
                   checked: str = ""):
    """(relative path in the drug folder, bytes, source file, MANIFEST columns) of one drug's
    research files, with private host names and machine paths scrubbed from every text file.
    *files* collects the cleaned parsed content of the stage files and metadata (the flat tables
    read it); *tally* counts what is cut or left out."""
    for rel, data, src, cols in _research_items(d, allow_nc, files, tally, checked):
        yield rel, scrub_research_bytes(rel, data), src, cols


def _research_items(d: Path, allow_nc: bool, files: dict | None = None, tally: "rm.Tally | None" = None,
                    checked: str = ""):
    metas, open_ = open_stems(d, allow_nc)
    files = {} if files is None else files
    tally = tally or rm.Tally()
    shipped: set[str] = set()
    proj = rm.project_columns(False, checked)

    def paper_cols(stem):
        return {"stem": stem, "paper_key": paper_key(metas.get(stem) or {}, stem),
                **rm.licence_columns(metas.get(stem))}

    for name in RESEARCH_DRUG_FILES:
        if (d / name).is_file():
            shipped.add(name)
            if name == "manifest.yaml":
                obj = clean_manifest(_load(d / name), d)
                files["manifest.yaml"] = obj
                yield name, _dump(obj), d / name, proj
            elif name == "_stage_stamps.yaml":
                yield name, public_stamps((d / name).read_bytes()), d / name, proj
            else:
                yield name, (d / name).read_bytes(), d / name, proj
    for f in sorted((d / "papers").iterdir()) if (d / "papers").is_dir() else []:
        if f.is_file() and RESEARCH_PAPER_RE.match(f.name):
            data = _load(f)
            shipped.add(f"papers/{f.name}")
            if f.name == "pubmed_results.yaml":
                yield f"papers/{f.name}", _dump(clean_pubmed(data)), f, proj
            else:
                cut = research_stage(data, open_)
                if isinstance(data, dict):
                    closed = [k for k in data if _stem_of(k) not in open_]
                    if closed:
                        tally.exclude("closed_paper_text_cut_entries", len(closed),
                                      "stage-file entries of papers whose file is not redistributable: "
                                      "values and verdicts kept, quotes, evidence sentences and any "
                                      "string over 11 words cut")
                files[f.name] = cut
                yield f"papers/{f.name}", _dump(cut), f, proj
    for stem, m in metas.items():
        rel = f"papers/{stem}_metadata.yaml"
        shipped.add(rel)
        cm = clean_meta(m)
        files[f"{stem}_metadata.yaml"] = cm
        if "abstract" in m:
            tally.exclude("publisher_abstract_in_metadata", note="abstract field removed from each metadata record")
        if m.get("pdf_url") or m.get("failed_sources"):
            tally.exclude("download_provenance_in_metadata", note="pdf_url / failed_sources removed")
        if stem not in open_:
            tally.exclude("closed_paper_metadata_records", note="bibliographic record only; file not redistributable")
        yield rel, _dump(cm), d / "papers" / f"{stem}_metadata.yaml", paper_cols(stem)
    for sub in RESEARCH_DIRS:
        if (d / sub).is_dir():
            for f in sorted((d / sub).rglob("*")):
                if f.is_file():
                    rel = f.relative_to(d).as_posix()
                    shipped.add(rel)
                    yield rel, f.read_bytes(), f, rm.project_columns(sub == "models", checked)
    for name in RESEARCH_SOURCES:
        if (d / "sources" / name).is_file():
            shipped.add(f"sources/{name}")
            yield f"sources/{name}", (d / "sources" / name).read_bytes(), d / "sources" / name, proj
    edir = d / "extracted"
    if edir.is_dir():
        for stem in metas:
            rx = chart_re(stem)
            for f in sorted(edir.glob(f"{stem}_figure_*_chart_data.json")):
                if not rx.match(f.name):
                    continue
                shipped.add(f"extracted/{f.name}")
                if stem in open_:
                    yield f"extracted/{f.name}", f.read_bytes(), f, paper_cols(stem)
                else:
                    try:
                        j = json.loads(f.read_text(encoding="utf-8"))
                    except (ValueError, OSError):
                        continue
                    j = scrub(j, CHART_TEXT_KEYS | VERBATIM_KEYS)
                    tally.exclude("closed_paper_chart_text_cut", note="chart titles, notes and captions cut")
                    yield f"extracted/{f.name}", json.dumps(j, ensure_ascii=False, indent=1).encode(), f, paper_cols(stem)
    _tally_unshipped(d, shipped, tally)


def build_research(dirs, out: Path, args, on_close=None, tally: "rm.Tally | None" = None,
                   collector: "rt.Collector | None" = None, checked: str = "") -> list[dict]:
    """Pack the research files. With args.exclude_manifest_only a folder that would hold nothing
    but manifest.yaml is left out entirely (and tallied)."""
    sh = None if args.dry_run else Shards(out, "research", int(args.shard_gb * (1 << 30)),
                                           gzip=args.gzip, on_close=on_close)
    tally = tally or rm.Tally()
    rows = []
    for d in dirs:
        rel = kb_rel(d)
        files: dict = {}
        items = list(research_items(d, args.allow_nc, files, tally, checked))
        if getattr(args, "exclude_manifest_only", False) and all(p == "manifest.yaml" for p, *_ in items):
            tally.exclude("manifest_only_folder", note="folder with only manifest.yaml, left out by "
                                                       "--exclude-manifest-only")
            continue
        fact = tally.folder(rel)
        for path, data, src, info in items:
            arc = f"{rel}/{path}"
            fact["files"] += 1
            fact["bytes"] += len(data)
            if path.endswith("_metadata.yaml"):
                fact["papers"] += 1
            if path.startswith("models/"):
                fmt = _model_format(path)
                if fmt:
                    fact["models"] += 1
                    fact["model_formats"][fmt] += 1
                else:
                    fact["model_aux"] = fact.get("model_aux", 0) + 1
            if path == "papers/pubmed_results.yaml":
                fact["pubmed"] = True
            if sh is None:
                rows.append({"path": arc, "bytes": len(data), "kind": "research", "drug": d.name, **info})
            else:
                sh.add(arc, data=data, src=src, kind="research", drug=d.name, **info)
        if collector is not None:
            got = collector.add_drug(rel, d, files.get("manifest.yaml") or {}, files)
            tally.src_counts.update(rt.source_counts([files]))
            for dom, n in got.items():
                fact["records"][dom] += n
    if sh:
        sh.close()
        rows = sh.rows
    return rows


# ── common outputs ──────────────────────────────────────────────────────────────────────

def write_manifest(out: Path, rows: list[dict], required: tuple[str, ...] = MANIFEST_REQUIRED) -> list[str]:
    """MANIFEST.csv with the columns that have content. A required column empty in every row
    fails the build (ValueError); an optional one that is empty in every row is not shipped.
    Returns the columns written."""
    cols = rm.check_manifest(rows, MANIFEST_FIELDS, required)
    with (out / "MANIFEST.csv").open("w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=cols, extrasaction="ignore")
        w.writeheader()
        w.writerows(rows)
    return cols


def write_attributions(out: Path, rows: list[dict]) -> None:
    seen = set()
    with (out / "ATTRIBUTIONS.csv").open("w", newline="", encoding="utf-8") as fh:
        w = csv.writer(fh)
        w.writerow(["paper_key", "doi", "pmid", "authors", "year", "title", "journal", "licence", "link"])
        for r in rows:
            if r.get("paper_key") in seen or not r.get("paper_key"):
                continue
            seen.add(r["paper_key"])
            doi, pmid = r.get("doi", ""), r.get("pmid", "")
            w.writerow([r["paper_key"], doi, pmid, r.get("authors", ""), r.get("year", ""),
                        r.get("title", ""), r.get("journal", ""), r.get("file_license", ""),
                        f"https://doi.org/{doi}" if doi else
                        (f"https://pubmed.ncbi.nlm.nih.gov/{pmid}" if pmid else "")])


_LICENCE_NAME = {"cc-by-4.0": "Creative Commons Attribution 4.0 International (CC BY 4.0)",
                 "cc-by-nc-4.0": "Creative Commons Attribution-NonCommercial 4.0 International "
                                 "(CC BY-NC 4.0)"}
_FILE_LICENCE = {"cc-by": "CC BY", "cc-by-sa": "CC BY-SA", "cc-by-nd": "CC BY-ND",
                 "cc-by-nc": "CC BY-NC", "cc-by-nc-sa": "CC BY-NC-SA", "cc-by-nc-nd": "CC BY-NC-ND",
                 "public-domain": "public domain", "cc0": "CC0"}
_KIND_TEXT = {"pdf": "PDF", "tei": "TEI (GROBID, or the open-access JATS converted to TEI)",
              "text": "extracted text", "table": "extracted tables", "figure": "figure images",
              "marker": "extraction markers", "supplement": "supplements"}
DISCLAIMER = ("Research data, not clinical guidance. The values were extracted by software, "
              "including large language models, from published papers and judged by an automatic "
              "reviewer. They are not clinically validated, no record was checked by a person apart "
              "from a small ground-truth panel, and they must not be used for dosing decisions.")


def _stats(rows: list[dict], drugs: list[str]) -> dict:
    from collections import Counter
    papers = {r.get("paper_key") for r in rows if r.get("paper_key")}
    lic_ = Counter(r.get("file_license") for r in rows if r.get("file_license"))
    roots = Counter(p.split("/", 1)[0] for p in drugs)
    return {"files": len(rows), "papers": len(papers),
            "bytes": sum(int(r["bytes"]) for r in rows if not r.get("link_to")),
            "shards": sorted({r["archive"] for r in rows if r.get("archive")}),
            "drug_folders": len({r["drug"] for r in rows if r.get("drug")}), "drugs_scanned": len(drugs),
            "roots": dict(roots), "kinds": Counter(r["kind"] for r in rows), "licences": lic_}


def _summary(v: str, args, s: dict) -> str:
    """One paragraph: what this dataset is."""
    panels = ", ".join(x.strip() for x in args.source.split(","))
    return {
        "research": "The research data of the Pharmacolibrary knowledge base: per-drug records of "
                    "population pharmacokinetic (popPK), pharmacodynamic (PD) and pharmacogenomic (PGx) "
                    "models extracted from the published literature, with the provenance of every value, "
                    "the verdicts of an automatic reviewer and the simulation models built from them.",
        "corpus": "Full texts of the open-access papers behind the Pharmacolibrary knowledge base whose "
                  "licence permits redistribution, including commercial reuse.",
        "corpus-nc": "Full texts of the open-access papers behind the Pharmacolibrary knowledge base "
                     "that are published under Creative Commons non-commercial licences. For "
                     "non-commercial use only.",
        "corpus-demo": "A small sample of the Pharmacolibrary redistributable source corpus: the PDFs "
                       f"of the papers behind the drugs of the curated panels {panels} whose licence "
                       "permits redistribution, including commercial reuse. The full corpus also holds "
                       "the TEI, text, tables and figures, for about 2,800 drugs.",
    }[v]


def _model_split(m: dict) -> str:
    """popPK / PD sweep / PGx / quarantined counts of the generated Modelica models."""
    k = m.get("by_kind") or {}
    return (f"{k.get('pk', 0):,} popPK, {k.get('pd', 0):,} PD sweeps, {k.get('pgx', 0):,} PGx, and "
            f"{k.get('quarantined', 0):,} quarantined: built, but held back because a core parameter "
            f"stayed at its library default, in models/modelica/_needs_review/")


def _row_reconciliation(nb: dict) -> str:
    """What the popPK rows of the record table are, so that rows, counted and rejected records
    add up: a phenotype supplement (a genotype scenario of a record, such as clopidogrel's CYP2C19
    em/im/pm of a curated exemplar) is a row of its own but is shown on its model's record, so it
    has no record_key and is not counted. A record whose status is outside the public vocabulary
    (neither counted nor rejected) may have no row at all."""
    by = (nb.get("record_rows_by_kind") or {}).get("pk")
    if not by:
        return ""
    rows = sum(by.values())
    txt = (f"The record table has {rows:,} popPK rows: {by['counted']:,} of counted records, "
           f"{by['rejected']:,} of rejected ones")
    if by["unlisted"]:
        txt += (f" and {by['unlisted']:,} phenotype-supplement row{'s' if by['unlisted'] != 1 else ''} "
                f"(a genotype scenario of a record, shown on that record's model; record_key empty, "
                f"counted 0)")
    if by["other"]:
        txt += f", {by['other']:,} of another status"
    txt += "."
    other = nb["pk"].get("other", 0)
    if other:
        txt += (f" Of the website's popPK records, {other:,} {'has' if other == 1 else 'have'} a status "
                f"outside the public vocabulary: neither counted nor rejected, and without a row here.")
    return txt + " "


def _contents(v: str, s: dict, drugs: list[str]) -> list[str]:
    b = s["bytes"]
    size = f"{b/1e9:.2f} GB" if b >= 1e9 else f"{b/1e6:.0f} MB" if b >= 1e6 else f"{b/1e3:.0f} kB"
    n = len(s["shards"])
    out = []
    if v == "research":
        out.append(f"{s['drug_folders']:,} drug folders, {s['files']:,} files, {size} unpacked, "
                   f"in {n} tar shard{'s' if n != 1 else ''}.")
        c = s.get("counts")
        if c:
            r = c["records_by_type"]
            out.append(
                f"{c['folders_manifest_only']:,} folders hold only manifest.yaml; {c['folders_with_papers']:,} "
                f"hold bibliographic records of papers; {c['folders_with_extracted_records']:,} hold record "
                f"rows ({r['pk']:,} popPK, {r['pd']:,} PD, {r['pgx']:,} PGx rows of every status: rejected "
                f"and PGx evidence-only rows included); "
                f"{c.get('folders_with_modelica', c['folders_with_models']):,} hold generated models "
                + "(files by format: " + ", ".join(f"{k} {v:,}" for k, v in c["models_by_format"].items())
                + "; every model comes with a script that simulates it, Python for Modelica, SBML, CellML "
                "and FMU, MATLAB for MATLAB, where a MATLAB model is its parameter file and the .m count "
                "also holds the run scripts and the shared solver scripts).")
        nb = s.get("numbers")
        if nb:
            out.append(
                f"Counted records (toxins are not included): {nb['drugs']:,} drugs have at least one record "
                f"that was not rejected, {nb['pk']['counted']:,} popPK, {nb['pd']['counted']:,} PD and "
                f"{nb['pgx']['counted']:,} PGx records, from {nb['papers']:,} papers. A record counts unless "
                f"its final status (the reviewer's verdict where there is one, else validation's: column "
                f"final_status) is Rejected or outside the public vocabulary; PD is counted per response, "
                f"PGx per paper and gene. Rejected: {nb['pk']['rejected']:,} popPK, {nb['pd']['rejected']:,} PD, "
                f"{nb['pgx']['rejected']:,} PGx. {_row_reconciliation(nb)}Parameter values: {nb['parameters']['rows']:,} rows in "
                f"the parameter table, {nb['parameters']['counted']:,} of them of a counted record. "
                f"Generated models: {nb['models']['generated_modelica']:,} Modelica models "
                f"({_model_split(nb['models'])}) in {nb['models']['drugs_with_models']:,} drugs (each model also as SBML, CellML, "
                f"MATLAB and FMU files where its format supports it, each with a script that runs it).")
        out.append("The records and parameters are also given as flat tables (CSV and one SQLite database) "
                   "under CC BY 4.0, with a data dictionary.")
    else:
        out.append(f"{s['papers']:,} paper{'s' if s['papers'] != 1 else ''} in {s['drug_folders']:,} drug folder"
                   f"{'s' if s['drug_folders'] != 1 else ''}, {s['files']:,} files, {size}, in {n} tar "
                   f"shard{'s' if n != 1 else ''}.")
        out.append("Files by kind: " + ", ".join(f"{_KIND_TEXT.get(k, k)} {c:,}"
                                                 for k, c in s["kinds"].most_common()) + ".")
        out.append("Files by licence: " + ", ".join(f"{_FILE_LICENCE.get(k, k)} {c:,}"
                                                    for k, c in s["licences"].most_common()) + ".")
        if v == "corpus-demo":
            out.append("Drugs: " + ", ".join(sorted(p.split("/")[-1].removeprefix("drug_")
                                                     for p in drugs)) + ".")
    return out


def zenodo_metadata(v: str, args, info: dict, s: dict, drugs: list[str]) -> dict:
    cfg = config()
    ds = (cfg.get("datasets") or {}).get(v) or {}
    deps = {k: (d or {}).get("deposition") for k, d in (cfg.get("datasets") or {}).items()}
    html = [f"<p>{_summary(v, args, s)}</p>",
            "<p><b>Contents.</b> " + " ".join(_contents(v, s, drugs)) + "</p>",
            "<p><b>Snapshot.</b> " + _md_links_html(snapshot_line(info).replace("`", "")) + "</p>"]
    if v != "research":
        html.append("<p><b>Licences.</b> Each file keeps the licence of its paper, recorded per file in "
                    "MANIFEST.csv (<code>file_license</code>, <code>licence_basis</code>, "
                    "<code>version</code>) and per paper in ATTRIBUTIONS.csv (authors, title, journal, "
                    "DOI, PMID). A file is included only when its licence was matched to that copy (by "
                    "PMCID, by its open-access location URL, or from the PMC open-access subset); copies "
                    "of unverified origin are never included. To request the removal of a file, open an "
                    f"issue at <a href=\"{cfg.get('contact')}\">{cfg.get('contact')}</a>.</p>")
    html.append("<p>Paths inside the tar shards are relative to the knowledge-base root "
                "(<code>drugs/drug_&lt;name&gt;/…</code> for drugs with a WHO ATC code, "
                "<code>drugs_non_atc/drug_&lt;name&gt;/…</code> for drugs without one), so the datasets "
                "unpack into one directory. MANIFEST.csv lists every file with its size, SHA-256 and "
                "archive; README.md gives the unpack commands. The records are browsable at "
                f"<a href=\"{cfg.get('site')}\">{cfg.get('site')}</a>.</p>")
    html.append(f"<p><b>{DISCLAIMER.split('. ', 1)[0]}.</b> {DISCLAIMER.split('. ', 1)[1]}</p>")
    rel = []
    if v != "research" and deps.get("research"):
        rel.append({"relation": "isSupplementTo", "identifier": f"10.5281/zenodo.{deps['research']}",
                    "scheme": "doi"})
    if v == "corpus-demo" and deps.get("corpus"):
        rel.append({"relation": "isPartOf", "identifier": f"10.5281/zenodo.{deps['corpus']}",
                    "scheme": "doi"})
    if v == "research":
        rel += [{"relation": "isSupplementedBy", "identifier": f"10.5281/zenodo.{deps[k]}", "scheme": "doi"}
                for k in ("corpus", "corpus-nc") if deps.get(k)]
        if cfg.get("library_doi"):
            rel.append({"relation": "isSourceOf", "identifier": cfg["library_doi"], "scheme": "doi"})
    if cfg.get("site"):
        rel.append({"relation": "isDocumentedBy", "identifier": cfg["site"], "scheme": "url"})
    if info.get("git_commit_url"):            # the code that built this snapshot, at its commit
        rel.append({"relation": "isCompiledBy", "identifier": info["git_commit_url"], "scheme": "url"})
    return {"title": ds.get("title") or f"Pharmacolibrary {v}", "upload_type": "dataset",
            "description": "".join(html), "access_right": "open",
            "license": ds.get("license") or "cc-by-4.0",
            "creators": [{k: c[k] for k in ("name", "affiliation", "orcid") if c.get(k)}
                         for c in cfg.get("creators") or []],
            "keywords": list(cfg.get("keywords") or []), "related_identifiers": rel,
            "version": info.get("snapshot_date") or info.get("created", "")[:10]}


def _md_links_html(text: str) -> str:
    """[label](url) → <a href="url">label</a>, for the one-line snapshot sentence."""
    return re.sub(r"\[([^\]]+)\]\((https?://[^)\s]+)\)", r'<a href="\2">\1</a>', text)


def snapshot_line(info: dict) -> str:
    """The one sentence every document uses for when and from what the dataset was built."""
    tag = f" (tag `{info['git_tag']}`)" if info.get("git_tag") else ""
    flags = []
    if info.get("git_dirty"):
        flags.append("built with --allow-dirty: the working tree had uncommitted changes")
    if info.get("allow_untagged") and not info.get("git_tag"):
        flags.append("built from an untagged commit")
    commit = f"`{info['git_commit']}`"
    if info.get("git_commit_url"):
        commit = f"[{commit}]({info['git_commit_url']})"
    return (f"Snapshot {info.get('snapshot_date') or info['created'][:10]}, built from commit "
            f"{commit}{tag} of the Pharmacolibrary pipeline"
            + (f" ({'; '.join(flags)})" if flags else "") + ".")


def write_docs(out: Path, args, info: dict, rows: list[dict], rep: dict | None, drugs: list[str],
               extra: dict | None = None) -> None:
    v = variant(args)
    corpus = args.dataset == "corpus"
    cfg = config()
    s = _stats(rows, drugs)
    if (extra or {}).get("counts_packed"):
        s["counts"] = extra["counts_packed"]
        s["numbers"] = extra.get("numbers")
    meta = zenodo_metadata(v, args, info, s, drugs)
    lic_name = _LICENCE_NAME.get(meta["license"], meta["license"])
    (out / "RELEASE.json").write_text(json.dumps(
        {**info, "variant": v, "drugs": drugs, "files": len(rows),
         "bytes": sum(int(r["bytes"]) for r in rows), "exclusions": rep or {}, **(extra or {})},
        indent=2), encoding="utf-8")
    shards = "research-*.tar*" if v == "research" else f"{v}-*.tar"
    L = [f"# {meta['title']}", "",
         snapshot_line(info) + f" Created {info['created']}.", "",
         _summary(v, args, s), "", "## Contents", ""]
    L += [f"* {x}" for x in _contents(v, s, drugs)]
    if v == "research":
        L += ["* Per drug: `manifest.yaml` (names, synonyms, brands, ATC codes, database identifiers), "
              "`papers/pubmed_results.yaml` and the paper-selection decisions, the bibliographic metadata "
              "of each paper, the stage files of the extraction pipeline (located tables, transcribed and "
              "interpreted parameters, validation, cross-checks, reviewer verdicts, PD and PGx records), "
              "`models/` (generated Modelica, SBML, CellML, MATLAB and FMU models, each with a script that runs it) and `sim/` (simulations).",
              "* Text of closed papers is removed: for a paper whose file is not under a licence that "
              "permits redistribution, the values and verdicts are kept but the words copied from the "
              "paper (quotes, evidence sentences, table hints, abstracts, any string over 11 words) are cut.",
              "* DrugBank: `manifest.yaml` keeps what DrugBank releases as CC0 open data (DrugBank id "
              "and name, synonyms, structures, identifiers). The fields only DrugBank's full database "
              "holds (`brands` from its products, `categories`, `classification`, `molecule_type`, "
              "`drugbank_groups`) are left empty; brands that are EMA medicine names are kept. With "
              "your own licensed copy of DrugBank, `drugbank_restore.py` fills them back: "
              "`python drugbank_restore.py --xml \"full database.xml\" --kb KB` (Python 3.9+, PyYAML).",
              "* Not included: the PDFs (see the source corpora), DrugBank and WHO ATC source files, "
              "download URLs, the toxin knowledge base."]
    L += ["", "## Files", "",
          "| File | Content |", "|---|---|",
          f"| `{shards}` | the data, as tar shards |",
          "| `MANIFEST.csv` | every file: path, archive, bytes, SHA-256"
          + (", paper, DOI, PMID, licence of the file (`file_license`, `licence_basis`, `version`); "
             "`link_to` names the first copy of a file several drugs hold (a tar hard link) |" if corpus
             else " |")]
    if corpus:
        L.append("| `ATTRIBUTIONS.csv` | one row per paper: authors, year, title, journal, DOI, PMID, licence |")
    L += ["| `RELEASE.json` | build provenance: snapshot date, commit and tag, dirty state, the commits "
          "of the stage stamps, the counts quoted in the paper, exclusions by reason |",
          "| `NOTICE.md` | licences and attribution |", "| `CITATION.cff` | how to cite this dataset |"]
    if v == "research":
        L += ["| `drugbank_restore.py` | fills the empty DrugBank fields from your own DrugBank copy |",
              "| `DATA_DICTIONARY.md`, `data_dictionary.yaml` | the stage files and flat tables: fields, "
              "units, allowed values, reviewer checks, parameter ids |",
              f"| `pharmacolibrary-{info.get('snapshot_date') or info['created'][:10]}.sqlite` | the flat tables "
              "as one SQLite database (CC BY 4.0) |",
              "| `pharmacolibrary-<table>.csv` | `drug`, `paper`, `record`, `parameter`, `pd_record`, "
              "`pgx_record` as CSV (CC BY 4.0) |",
              "| `ZENODO_DESCRIPTION.md` | the description text of the Zenodo record |"]
    L += [
          "", "## Unpack", "",
          "Paths inside the tars are relative to the knowledge-base root (`drugs/drug_<name>/...`, "
          "`drugs_non_atc/drug_<name>/...`). The research dataset and the corpora unpack into one "
          "directory:", "", "```bash", "mkdir KB",
          "# research shards are .tar.gz, corpus shards .tar; tar -xf reads both",
          "for t in research-*.tar* corpus*-*.tar; do tar -xf \"$t\" -C KB; done",
          "sha256sum -c <(python3 -c \"import csv;[print(r['sha256'],'KB/'+r['path']) for r in "
          "csv.DictReader(open('MANIFEST.csv'))]\")", "```", ""]
    if v == "research":
        L += ["## What reproduces", "",
              "* The reported results (records, verdicts, scores against the curated truth) are "
              "recomputed from this dataset alone with the pipeline at the commit above "
              "(`PHARMACOLIB_KB_ROOT=$PWD/KB`; the views are rebuilt, not shipped).",
              "* For papers without a redistribution licence a pipeline re-run from the stage caches "
              "onward differs, because their copied words are cut.",
              "* A full re-extraction needs the PDFs (only the redistributable ones are in the corpora) "
              "and an LLM backend, and is not bit-reproducible.", ""]
    L += ["## Licence", "", f"This collection is released under {lic_name}; see NOTICE.md."
          + (" Each file keeps the licence of its paper, recorded in MANIFEST.csv and ATTRIBUTIONS.csv."
             if corpus else ""), ""]
    if corpus:
        L += [f"To request the removal of a file, open an issue at {cfg.get('contact')}.", ""]
    L += ["## Disclaimer", "", DISCLAIMER, ""]
    (out / "README.md").write_text("\n".join(L), encoding="utf-8")
    if v == "research":
        (out / "drugbank_restore.py").write_bytes(Path(dbr.__file__).read_bytes())

    N = [f"# Notice — {meta['title']}", ""]
    if corpus:
        N += [f"The arrangement of this collection (layout, MANIFEST.csv, ATTRIBUTIONS.csv) is released "
              f"under {lic_name}. Each paper file keeps its own licence, recorded per file in "
              "MANIFEST.csv (`file_license`) and per paper in ATTRIBUTIONS.csv, with the evidence that "
              "matched it to this copy (`licence_basis`). Reuse a file under its own licence and "
              "attribute its authors as ATTRIBUTIONS.csv lists them.", ""]
        if v == "corpus-nc":
            N += ["Every file carries a CC BY-NC licence: the collection is for non-commercial use only. "
                  "Files under a no-derivatives licence (CC BY-NC-ND) are shipped as published; the TEI, "
                  "text and tables beside them are format conversions of the same work.", ""]
        else:
            N += ["Papers under non-commercial licences are not included"
                  + (" (they are in the Pharmacolibrary non-commercial source corpus)." if v == "corpus"
                     else ".") + " Copies of unverified origin are never included.", ""]
        N += [f"To request the removal of a file, open an issue at {cfg.get('contact')}.", ""]
    else:
        N += [f"The records, verdicts and models are the work of the Pharmacolibrary project, released "
              f"under {lic_name}.", "",
              "Third-party data:", "",
              "* `manifest.yaml` carries DrugBank ids, names, synonyms and structures from the "
              "DrugBank Open Data (DrugBank Vocabulary and DrugBank Structures, released under CC0 1.0, "
              "https://go.drugbank.com/releases/latest#open-data); cite DrugBank as Knox C. et al., "
              "DrugBank 6.0: the DrugBank Knowledgebase for 2024, Nucleic Acids Research "
              "52(D1):D1265–D1275, doi:10.1093/nar/gkad976. No other DrugBank content is included: "
              "the fields only its full database holds are empty (see README.md, drugbank_restore.py).",
              "* Brand names that are kept are EMA medicine names (European Medicines Agency, "
              "https://www.ema.europa.eu/), reused under EMA's terms with acknowledgement of the source.",
              "* ATC codes come from the WHO Collaborating Centre for Drug Statistics Methodology, "
              "ATC/DDD Index (https://atcddd.fhi.no/), used under its terms.",
              "* Bibliographic metadata comes from PubMed (NCBI) and Crossref.",
              "* Text copied from papers is kept only for papers whose licence permits redistribution; "
              "for all other papers it is cut.", ""]
    N += ["The data is provided as is, without warranty of any kind. " + DISCLAIMER, ""]
    (out / "NOTICE.md").write_text("\n".join(N), encoding="utf-8")

    (out / ".zenodo.json").write_text(json.dumps(meta, indent=2, ensure_ascii=False), encoding="utf-8")
    dep = ((cfg.get("datasets") or {}).get(v) or {}).get("deposition")
    C = ["cff-version: 1.2.0", "message: If you use this dataset, please cite it as below.",
         "type: dataset", f"title: \"{meta['title']}\"", "authors:"]
    for c in cfg.get("creators") or []:
        fam, _, giv = c["name"].partition(", ")
        C += [f"  - family-names: \"{fam}\"", f"    given-names: \"{giv}\""]
        if c.get("affiliation"):
            C.append(f"    affiliation: \"{c['affiliation']}\"")
        if c.get("orcid"):
            C.append(f"    orcid: \"https://orcid.org/{c['orcid']}\"")
    C += [f"license: {'CC-BY-NC-4.0' if meta['license'] == 'cc-by-nc-4.0' else 'CC-BY-4.0'}",
          f"version: \"{meta['version']}\"",
          f"date-released: \"{info.get('snapshot_date') or info['created'][:10]}\"",
          f"commit: \"{info['git_commit']}\"",
          *([f"repository-code: \"{info['git_url']}\""] if info.get("git_url") else []),
          f"url: \"{cfg.get('site')}\""]
    if dep:
        C.append(f"doi: \"10.5281/zenodo.{dep}\"")
    C += ["keywords:"] + [f"  - \"{k}\"" for k in meta["keywords"]]
    (out / "CITATION.cff").write_text("\n".join(C) + "\n", encoding="utf-8")


# ── verify ──────────────────────────────────────────────────────────────────────────────

def verify(root: Path, allow_nc: bool, nc_only: bool = False) -> int:
    """Re-hash every tar member, resolve every hard link, check no URL of an unverified copy and
    re-check the licence of every corpus row. Non-zero on any failure."""
    man = list(csv.DictReader((root / "MANIFEST.csv").open(encoding="utf-8")))
    bad = verify_rows(root, man, allow_nc, nc_only)
    print(f"[verify] {len(man)} rows, {bad} problem(s)")
    return 1 if bad else 0


def _has_private_bytes(data: bytes) -> bool:
    try:
        return ps.has_private(data.decode("utf-8"))
    except UnicodeDecodeError:
        return False


def verify_rows(root: Path, man: list[dict], allow_nc: bool, nc_only: bool = False) -> int:
    """Number of problems among these manifest rows (their archives under `root`)."""
    bad = 0
    # One sequential pass per archive: getmember() is a linear search and a gzip tar cannot seek
    # back cheaply, so a per-row lookup is quadratic (hours on a 250k-member shard).
    hashes: dict[tuple[str, str], tuple[str, bool, bool]] = {}  # → (sha256, download URL, private host/path)
    url_rx = re.compile(rb"pdf_url:|file_url:")
    for arch in dict.fromkeys(r["archive"] for r in man):
        links: dict[str, str] = {}
        with tarfile.open(root / arch, "r:*") as tf:
            for m in tf:
                if m.islnk():
                    links[m.name] = m.linkname
                elif m.isfile():
                    data = tf.extractfile(m).read()
                    url = m.name.endswith(".yaml") and bool(url_rx.search(data))
                    priv = Path(m.name).suffix.lower() in _SCRUB_EXT and _has_private_bytes(data)
                    hashes[(arch, m.name)] = (_sha_bytes(data), url, priv)
        for name, target in links.items():
            if (arch, target) in hashes:
                hashes[(arch, name)] = hashes[(arch, target)]
    for r in man:
        sha, url, priv = hashes.get((r["archive"], r["path"]), (None, False, False))
        if sha != r["sha256"]:
            print(f"[verify] hash mismatch or missing: {r['path']}")
            bad += 1
            continue
        if r.get("kind") == "research" and url:
            print(f"[verify] download URL in research file: {r['path']}")
            bad += 1
        if r.get("kind") == "research" and priv:
            print(f"[verify] private host or machine path in research file: {r['path']}")
            bad += 1
        if r.get("kind") != "research":
            fl = r.get("file_license", "")
            cls = lic.text_class(fl) if fl else "closed"
            if cls not in CORPUS_CLASSES or ("-nc" in fl and not (allow_nc or nc_only)) or \
                    (nc_only and "-nc" not in fl) or \
                    r.get("licence_basis") in ("unverified", "no_file", ""):
                print(f"[verify] not redistributable: {r['path']} ({fl or 'no licence'}, {r.get('licence_basis')})")
                bad += 1
        if not r["path"].split("/", 1)[0] in KB_ROOTS:
            print(f"[verify] path outside the KB layout: {r['path']}")
            bad += 1
    return bad


# ── Zenodo upload ───────────────────────────────────────────────────────────────────────

ZENODO_API = "https://zenodo.org/api"
ZENODO_TOKEN_FILE = Path.home() / ".config" / "pharmacolibrary" / "zenodo_access_token"


class Zenodo:
    """Files of one unpublished Zenodo deposition (its bucket). Each file is uploaded once:
    a remote file with the same name and MD5 is kept, one with another MD5 is replaced."""

    def __init__(self, deposition: str, token_file: Path = ZENODO_TOKEN_FILE):
        import requests
        self.rq = requests
        tok = os.environ.get("ZENODO_ACCESS_TOKEN") or token_file.read_text(encoding="utf-8").strip()
        self.h = {"Authorization": f"Bearer {tok}"}
        if deposition == "new":
            # an empty draft; its DOI is reserved now and minted only when it is published
            r = requests.post(f"{ZENODO_API}/deposit/depositions", headers=self.h, json={
                "metadata": {"upload_type": "dataset", "prereserve_doi": True}}, timeout=60)
            r.raise_for_status()
            deposition = str(r.json()["id"])
            print(f"[zenodo] created draft deposition {deposition}")
        self.id = deposition
        r = requests.get(f"{ZENODO_API}/deposit/depositions/{deposition}", headers=self.h, timeout=60)
        r.raise_for_status()
        dep = r.json()
        if dep.get("submitted"):
            raise SystemExit(f"[zenodo] deposition {deposition} is published; open a new version")
        self.bucket = dep["links"]["bucket"]
        self.remote = {f["filename"]: f.get("checksum", "") for f in dep.get("files", [])}
        print(f"[zenodo] deposition {deposition} ({dep.get('doi') or 'no DOI'}), "
              f"{len(self.remote)} file(s) already there")

    def set_metadata(self, meta: dict) -> None:
        r = self.rq.put(f"{ZENODO_API}/deposit/depositions/{self.id}", headers=self.h,
                        json={"metadata": meta}, timeout=60)
        if r.status_code >= 400:
            raise SystemExit(f"[zenodo] metadata of {self.id} refused: {r.status_code} {r.text[:500]}")
        d = r.json()
        print(f"[zenodo] metadata set: {d['metadata'].get('title')!r}, "
              f"{d['metadata'].get('license')}, DOI {d['metadata'].get('prereserve_doi', {}).get('doi')}")

    @staticmethod
    def md5(path: Path) -> str:
        h = hashlib.md5()
        with path.open("rb") as fh:
            for blk in iter(lambda: fh.read(1 << 22), b""):
                h.update(blk)
        return h.hexdigest()

    def put(self, path: Path, name: str | None = None) -> None:
        name = name or path.name
        md5 = self.md5(path)
        have = self.remote.get(name, "").removeprefix("md5:")
        if have == md5:
            print(f"[zenodo] {name}: already uploaded")
            return
        for attempt in range(1, 6):
            try:
                with path.open("rb") as fh:
                    r = self.rq.put(f"{self.bucket}/{name}", data=fh, headers={
                        **self.h, "Content-Type": "application/octet-stream"}, timeout=(60, 3600))
                r.raise_for_status()
                got = str(r.json().get("checksum", "")).removeprefix("md5:")
                if got != md5:
                    raise RuntimeError(f"checksum {got} != local {md5}")
                self.remote[name] = "md5:" + md5
                print(f"[zenodo] {name}: uploaded {path.stat().st_size/1e9:.2f} GB, md5 {md5}")
                return
            except Exception as e:          # network, 5xx, checksum mismatch: retry the whole file
                print(f"[zenodo] {name}: attempt {attempt} failed: {e}")
                time.sleep(min(600, 30 * attempt))
        raise SystemExit(f"[zenodo] {name}: upload failed; the local file is kept")


class ShardUploader:
    """on_close hook: verify a finished shard, upload it in the background and delete it once
    Zenodo confirms the checksum. At most one upload runs while the next shard is written, so
    disk use stays near two shards."""

    def __init__(self, zen: Zenodo, allow_nc: bool, keep: bool, nc_only: bool = False):
        from concurrent.futures import ThreadPoolExecutor
        self.zen, self.allow_nc, self.keep, self.nc_only = zen, allow_nc, keep, nc_only
        self.pool = ThreadPoolExecutor(max_workers=1)
        self.pending = None
        self.bad = 0

    def __call__(self, path: Path, rows: list[dict]) -> None:
        bad = verify_rows(path.parent, rows, self.allow_nc, self.nc_only)
        print(f"[verify] {path.name}: {len(rows)} rows, {bad} problem(s)")
        self.bad += bad
        if bad:
            raise SystemExit(f"[zenodo_pack] {path.name} failed verification; nothing more uploaded")
        self.wait()
        self.pending = self.pool.submit(self._send, path)

    def _send(self, path: Path) -> None:
        self.zen.put(path)
        if not self.keep:
            path.unlink()

    def wait(self) -> None:
        if self.pending:
            self.pending.result()           # re-raises an upload failure
            self.pending = None


# ── main ────────────────────────────────────────────────────────────────────────────────

def finish_research(out: Path, args, info: dict, rows: list[dict], tally: "rm.Tally",
                    collector: "rt.Collector", stage_info: dict, root_files: list[str]) -> dict:
    """Everything the research release adds to the shards: the counts of the paper, the flat
    tables and SQLite database, the data dictionary. Returns the RELEASE.json fields."""
    from pharmacolib.export import data_dictionary as dd
    skip = {k for k, v in tally.folders.items() if v["files"] <= 1}
    counts = rm.counts(tally, collector.review_status, collector.domain)
    n_left_out = tally.excluded.get("manifest_only_folder", 0)
    if n_left_out:        # --exclude-manifest-only: the variant with them is the packed one plus those
        with_mo = dict(counts, drug_folders=counts["drug_folders"] + n_left_out,
                       folders_manifest_only=counts["folders_manifest_only"] + n_left_out,
                       files=counts["files"] + n_left_out)
        count_variants = {"without_manifest_only_folders": counts, "with_manifest_only_folders": with_mo}
    else:
        without = rm.counts(tally, collector.review_status, collector.domain, skip)
        count_variants = {"with_manifest_only_folders": counts, "without_manifest_only_folders": without}
    snap = info["snapshot_date"]
    prefix = "pharmacolibrary"
    n_csv = collector.write_csv(out, prefix)
    release = {"snapshot_date": snap, "git_commit": info["git_commit"], "git_tag": info["git_tag"] or "",
               "dataset": "research", "licence": "CC-BY-4.0", "tables": n_csv}
    n_sql = collector.write_sqlite(out / f"{prefix}-{snap}.sqlite", release)
    dd.write(out, collector=collector)
    root_files += [f"{prefix}-{t}.csv" for t in rt.TABLES] + [f"{prefix}-{snap}.sqlite",
                                                              "DATA_DICTIONARY.md", "data_dictionary.yaml"]
    shards = sorted(out.glob("research-*.tar*"))
    problems = rt.verify_tables(out, shards or None, dict(tally.src_counts), prefix)
    for pr in problems:
        print(f"[tables] MISMATCH {pr}")
    print(f"[tables] rows {n_csv}; SQLite {n_sql}; "
          + ("consistent with the YAML source" if not problems else f"{len(problems)} mismatch(es)"))
    numbers = collector.numbers()
    for pr in collector.check():          # the `counted` column must give the website's numbers
        problems.append(f"numbers: {pr}")
        print(f"[tables] MISMATCH numbers: {pr}")
    return {"stage_commits": stage_info, "numbers": numbers,
            "counts": count_variants, "counts_packed": counts, "table_rows": n_csv,
            "table_problems": problems}


def write_zenodo_description(out: Path) -> None:
    """ZENODO_DESCRIPTION.md: the description the record carries (from .zenodo.json, so the text
    and the build cannot drift apart), as plain text and as the HTML sent to Zenodo."""
    import html as _html
    meta = json.loads((out / ".zenodo.json").read_text(encoding="utf-8"))
    desc = meta["description"]
    text = re.sub(r"</p>\s*<p>", "\n\n", desc)
    text = _html.unescape(re.sub(r"</?(?:p|b|code)>|<a [^>]*>|</a>", "", text))
    rel = json.loads((out / "RELEASE.json").read_text(encoding="utf-8"))
    (out / "ZENODO_DESCRIPTION.md").write_text(
        f"# Zenodo description — {meta['title']}\n\n"
        f"Version {meta['version']} · snapshot {rel.get('snapshot_date')} · commit "
        f"`{rel['git_commit']}`{' · tag `' + rel['git_tag'] + '`' if rel.get('git_tag') else ''} · "
        f"{rel['git_commit_url'] + ' · ' if rel.get('git_commit_url') else ''}"
        f"{rel['files']:,} files in the shards\n\n{text}\n\n"
        f"## HTML sent to Zenodo\n\n```html\n{desc}\n```\n", encoding="utf-8")


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--dataset", choices=("research", "corpus"))
    ap.add_argument("--source", default="ddd", help="panel(s), comma-separated, or 'all'")
    ap.add_argument("--out", type=Path, default=Path("build/zenodo"))
    ap.add_argument("--dry-run", action="store_true", help="count and size only; write nothing")
    ap.add_argument("--allow-nc", action="store_true",
                    help="treat CC BY-NC papers as redistributable (both datasets)")
    ap.add_argument("--nc-only", action="store_true",
                    help="corpus: ship only the CC BY-NC* files (the non-commercial corpus; "
                         "shards corpus-nc-*, output OUT/corpus-nc)")
    ap.add_argument("--demo", action="store_true",
                    help="corpus: the demo corpus — PDFs only (unless --kinds), shards corpus-demo-*, "
                         "output OUT/corpus-demo; use with a small --source")
    ap.add_argument("--kinds", metavar="A,B",
                    help="corpus: ship only these file kinds (pdf, tei, text, table, figure, marker)")
    ap.add_argument("--include-supplements", action="store_true",
                    help="corpus: also ship supplements of shipped papers (their own licence is not checked)")
    ap.add_argument("--shard-gb", type=float, default=4.0, help="tar shard size")
    ap.add_argument("--allow-dirty", action="store_true",
                    help="package although the git tree has changes (recorded in RELEASE.json)")
    ap.add_argument("--allow-untagged", action="store_true",
                    help="package although HEAD carries no tag (recorded in RELEASE.json)")
    ap.add_argument("--stage-repo", type=Path, metavar="DIR",
                    help="the checkout whose history the stage stamps name, when it is not this one "
                         "(the stamps of a knowledge base written before this repository began)")
    ap.add_argument("--allow-unpushed", action="store_true",
                    help="package although the release commit or a stage commit is not pushed")
    ap.add_argument("--exclude-manifest-only", action="store_true",
                    help="research: leave out drug folders that would hold only manifest.yaml "
                         "(both variants are counted in RELEASE.json)")
    ap.add_argument("--require-clean-stages", action="store_true",
                    help="research: refuse when a stage stamp names a '+dirty' working tree")
    ap.add_argument("--verify", type=Path, metavar="DIR", help="verify a built dataset and exit")
    ap.add_argument("--gzip", action="store_true", help="gzip the shards (.tar.gz; for research)")
    ap.add_argument("--zenodo", metavar="DEPOSITION_ID",
                    help="upload each shard to this unpublished Zenodo deposition as soon as it is "
                         "written and verified, then delete it locally ('new' creates the draft); "
                         "the deposition's metadata is set from .zenodo.json; token from "
                         "$ZENODO_ACCESS_TOKEN or ~/.config/pharmacolibrary/zenodo_access_token")
    ap.add_argument("--keep-shards", action="store_true", help="with --zenodo: keep the local shards")
    args = ap.parse_args()

    if args.verify:
        return verify(args.verify, args.allow_nc, args.nc_only)
    if not args.dataset:
        ap.error("--dataset or --verify is required")
    info = release_info(args)
    if not args.dry_run:
        if info["git_dirty"] and not args.allow_dirty:
            print("[zenodo_pack] the git tree has uncommitted changes:\n  "
                  + "\n  ".join(info["git_dirty_paths"][:15])
                  + "\ncommit them, or pass --allow-dirty (recorded in RELEASE.json; the code would "
                    "not match the commit the release names)")
            return 2
        if not info["git_tag"] and not (args.allow_untagged or args.allow_dirty):
            print("[zenodo_pack] HEAD is not tagged; tag the release commit (git tag vYY.MM) or pass "
                  "--allow-untagged")
            return 2
        if not info["git_pushed"] and not (args.allow_unpushed or args.allow_dirty):
            print("[zenodo_pack] the release commit is not on any remote branch; push it or pass "
                  "--allow-unpushed")
            return 2
    dirs = []
    for src in (s.strip() for s in args.source.split(",") if s.strip()):
        dirs += paths.resolve_source_dirs(src)
    dirs = list(dict.fromkeys(dirs))
    if (args.nc_only or args.demo or args.kinds) and args.dataset != "corpus":
        ap.error("--nc-only, --demo and --kinds apply to --dataset corpus")
    if args.demo and args.nc_only:
        ap.error("--demo samples the redistributable corpus; not with --nc-only")
    if args.demo and not args.kinds:
        args.kinds = "pdf"
    out = args.out / variant(args)
    if not args.dry_run:
        if out.exists() and any(out.iterdir()):
            print(f"[zenodo_pack] {out} is not empty; remove it first")
            return 2
        out.mkdir(parents=True, exist_ok=True)

    up = None
    if args.zenodo and not args.dry_run:
        up = ShardUploader(Zenodo(args.zenodo), args.allow_nc, args.keep_shards, args.nc_only)
    tally = rm.Tally()
    collector = rt.Collector() if args.dataset == "research" else None
    stage_info: dict = {}
    if args.dataset == "research":
        stage_info = rm.stage_commits(rm.read_stamps(dirs), args.stage_repo)
        if args.stage_repo and info.get("git_commit_url"):
            dev = {r["commit"] for rows_ in stage_info.values() for r in rows_ if r["repo"] == "development"}
            _PUBLIC_STAMP.update({"git": str(info["git_commit"])[:8], "git_url": info["git_commit_url"],
                                  "development": dev})
            info["stage_commits_note"] = (
                "stage_commits lists the commits the stage stamps name. 'repo' says where each one is: "
                "'release' is this repository; 'development' is the development history that preceded it "
                "(the 'development_commit' of a _stage_stamps.yaml), which is not in the public repository, "
                "whose release commit holds the same code. A shipped stamp naming a development commit "
                "names the release commit as 'git' and 'git_url'; a stamp naming a release commit is "
                "unchanged.")
        problems = rm.stage_commit_problems(stage_info)
        for pr in problems:
            print(f"[zenodo_pack] {pr}")
        if problems and not (args.allow_unpushed or args.dry_run):
            print("[zenodo_pack] every commit a stage stamp names must exist in the repository and be "
                  "pushed; push them or pass --allow-unpushed")
            return 2
        dirty_stages = sum(r["drugs"] for rows_ in stage_info.values() for r in rows_ if r["dirty"])
        if dirty_stages and args.require_clean_stages and not args.dry_run:
            print(f"[zenodo_pack] {dirty_stages} stage stamp(s) name a '+dirty' working tree; re-run "
                  f"those stages from a clean commit")
            return 2
    if args.dataset == "corpus":
        rows, rep = build_corpus(dirs, out, args, on_close=up)
    else:
        rows = build_research(dirs, out, args, on_close=up, tally=tally, collector=collector,
                              checked=info["snapshot_date"])
        rep = tally.exclusions()
    if up:
        up.wait()
    by_kind: dict[str, list[int]] = {}
    for r in rows:
        c = by_kind.setdefault(r["kind"], [0, 0])
        c[0] += 1
        c[1] += 0 if r.get("link_to") else int(r["bytes"])
    total = sum(c[1] for c in by_kind.values())
    papers = len({r.get("paper_key") for r in rows if r.get("paper_key")})
    print(f"[{args.dataset}] drugs={len(dirs)} files={len(rows)} stored={total/1e6:.1f} MB"
          + (f" papers={papers}" if papers else "") + ("  (dry run)" if args.dry_run else ""))
    for kind, (n, b) in sorted(by_kind.items()):
        print(f"  {kind}: {n} files, {b/1e6:.1f} MB")
    if rep and args.dataset == "corpus":
        print("  decisions (per drug-folder copy):", dict(sorted(rep.items(), key=lambda kv: -kv[1])))
    elif rep:
        print("  left out:", {k: v["count"] for k, v in sorted(rep.items(), key=lambda kv: -kv[1]["count"])})
    if args.dry_run:
        if collector is not None:
            skip = {k for k, v in tally.folders.items() if v["files"] <= 1}
            print(json.dumps({"counts": rm.counts(tally, collector.review_status, collector.domain),
                              "counts_without_manifest_only_folders":
                                  rm.counts(tally, collector.review_status, collector.domain, skip),
                              "stage_commits": stage_info, "exclusions": tally.exclusions()},
                             indent=1))
        return 0
    required = MANIFEST_REQUIRED if args.dataset == "research" else MANIFEST_REQUIRED[:-1]
    try:
        manifest_cols = write_manifest(out, rows, required)
    except ValueError as e:
        print(f"[zenodo_pack] {e}")
        return 1
    extra: dict = {"manifest_columns": manifest_cols, "manifest_required": list(required)}
    root_files = ["MANIFEST.csv"]
    if args.dataset == "corpus":
        write_attributions(out, rows)
    else:
        extra.update(finish_research(out, args, info, rows, tally, collector, stage_info, root_files))
    extra["root_files"] = [{"name": n, "bytes": (out / n).stat().st_size, "sha256": _sha(out / n)}
                           for n in root_files if (out / n).is_file()]
    write_docs(out, args, info, rows, rep, [kb_rel(d) for d in dirs], extra)
    if args.dataset == "research":
        write_zenodo_description(out)
    if not up:
        bad = verify(out, args.allow_nc, args.nc_only)
        return bad or (3 if extra.get("table_problems") else 0)
    up.zen.set_metadata(json.loads((out / ".zenodo.json").read_text(encoding="utf-8")))
    # shards were verified one by one before upload; now the small files, then check the bucket
    names = ["MANIFEST.csv", "ATTRIBUTIONS.csv", "README.md", "NOTICE.md", "RELEASE.json",
             "CITATION.cff", "drugbank_restore.py", "DATA_DICTIONARY.md", "data_dictionary.yaml",
             "ZENODO_DESCRIPTION.md", *sorted(p.name for p in out.glob("pharmacolibrary-*"))]
    for name in dict.fromkeys(names):
        if (out / name).is_file():
            up.zen.put(out / name)
    missing = sorted({r["archive"] for r in rows} - set(up.zen.remote))
    print(f"[zenodo] {len(up.zen.remote)} file(s) in the deposition; "
          f"{len(missing)} shard(s) of the manifest missing{': ' + ', '.join(missing) if missing else ''}")
    return 1 if missing or up.bad else 0


if __name__ == "__main__":
    raise SystemExit(main())
