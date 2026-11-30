"""export/release_meta.py — what a release says about itself (release items 1 and 2).

* `git_state`        the commit, tag, dirty state and whether the commit is pushed;
* `stage_commits`    the code revisions the stage stamps of the packed drugs name, with the number
                     of drugs per revision, whether each exists in the repository and is pushed,
                     and whether the stamp says `+dirty` (the stamp's own words: the working tree
                     differed from that commit when the stage ran);
* `Tally`            exclusions by reason and the counts the paper quotes;
* `paper_row`/`file_row`  the MANIFEST columns of a file, from its paper's metadata;
* `check_manifest`   drops an optional column empty in every row and refuses a required one.
"""
from __future__ import annotations

import re
import subprocess
from collections import Counter, defaultdict
from pathlib import Path

import yaml

from pharmacolib import paths, publication_safety

# directories whose untracked files count as 'the code differs from the commit'
CODE_DIRS = ("pharmacolib", "scripts", "test", "pharmacolibrary.local.json")


def _git(*args: str, strip: bool = True) -> str:
    out = subprocess.run(["git", *args], cwd=paths.REPO_ROOT, capture_output=True, text=True,
                         check=True).stdout
    return out.strip() if strip else out.rstrip("\n")


def public_url(remote: str) -> str:
    """The https address of a git remote (`git@host:org/repo.git`, `ssh://git@host/org/repo`,
    `https://host/org/repo.git`), or "" when it is empty, unrecognised or names a private host."""
    remote = (remote or "").strip()
    m = (re.match(r"^(?:ssh://)?git@([\w.-]+)[:/](.+?)/?$", remote)
         or re.match(r"^https?://(?:[^@/]+@)?([\w.-]+)(?::\d+)?/(.+?)/?$", remote))
    if not m:
        return ""
    url = f"https://{m.group(1)}/{re.sub(r'[.]git$', '', m.group(2))}"
    return "" if publication_safety.has_private(url) else url


def git_state() -> dict:
    """{commit, describe, tag, dirty, dirty_paths, pushed, remote_branches, url, commit_url, tag_url}.

    url, commit_url and tag_url: the public address of origin, of the release commit and of its
    tag; empty when origin is missing or private.
    dirty: a tracked file differs from HEAD, or an untracked file sits in a code directory
    (a data file the pipeline wrote under data/runs does not change what the code does)."""
    def safe(*a, strip=True):
        try:
            return _git(*a, strip=strip)
        except subprocess.CalledProcessError:
            return ""
    commit = safe("rev-parse", "HEAD")
    tracked = [l[3:] for l in safe("status", "--porcelain", "--untracked-files=no", strip=False).splitlines()]
    untracked = [l[3:] for l in safe("status", "--porcelain", "--untracked-files=all", strip=False).splitlines()
                 if l.startswith("??") and l[3:].startswith(CODE_DIRS)]
    branches = [b.strip() for b in safe("branch", "-r", "--contains", commit).splitlines()
                if b.strip() and "->" not in b] if commit else []
    tag = safe("describe", "--tags", "--exact-match") or None
    url = public_url(safe("remote", "get-url", "origin"))
    return {"commit": commit, "describe": safe("describe", "--tags", "--always"),
            "tag": tag, "url": url, "commit_url": f"{url}/commit/{commit}" if url and commit else "",
            "tag_url": f"{url}/tree/{tag}" if url and tag else "",
            "dirty": bool(tracked or untracked), "dirty_paths": sorted(tracked + untracked),
            "pushed": bool(branches), "remote_branches": branches}


def commit_known(rev: str, repo: Path | str | None = None) -> tuple[bool, bool]:
    """(the commit exists in the repository, a remote branch contains it). `repo` names another
    checkout, for stage stamps that were written in the development repository."""
    cwd = Path(repo) if repo else paths.REPO_ROOT
    rev = str(rev or "").split("+")[0]
    if not rev:
        return False, False
    try:
        subprocess.run(["git", "cat-file", "-e", f"{rev}^{{commit}}"], cwd=cwd,
                       check=True, capture_output=True)
    except (subprocess.CalledProcessError, OSError):
        return False, False
    out = subprocess.run(["git", "branch", "-r", "--contains", rev], cwd=cwd,
                         capture_output=True, text=True)
    return True, bool(out.stdout.strip())


def stage_commits(stamp_docs: dict[str, dict], repo: Path | str | None = None) -> dict:
    """{stage: [{commit, dirty, drugs, in_repo, pushed, repo}], ...} from {drug: stamps}.

    A stamp `a7a8aa91+dirty` names the commit the stage ran on and says the working tree
    differed from it. Such a stamp cannot be re-created from the repository.

    Each commit is looked up in this repository first and then in `repo` (the development
    checkout that preceded it), so a knowledge base whose stages ran in both histories passes.
    `repo` is "release" (this repository), "development" (`repo`) or "" (neither)."""
    count: dict[str, Counter] = defaultdict(Counter)
    for stamps in stamp_docs.values():
        for stage, st in (stamps or {}).items():
            g = str((st or {}).get("git") or "").strip()
            if g:
                count[stage][g] += 1
    out: dict = {}
    for stage, c in sorted(count.items()):
        rows = []
        for g, n in sorted(c.items(), key=lambda kv: (-kv[1], kv[0])):
            exists, pushed = commit_known(g)
            where = "release" if exists else ""
            if not exists and repo:
                exists, pushed = commit_known(g, repo)
                where = "development" if exists else ""
            rows.append({"commit": g.split("+")[0], "dirty": g.endswith("+dirty"), "drugs": n,
                         "in_repo": exists, "pushed": pushed, "repo": where})
        out[stage] = rows
    return out


def stage_commit_problems(sc: dict) -> list[str]:
    """What stops a clean release: a commit absent from the repository or not pushed."""
    bad = []
    for stage, rows in sc.items():
        for r in rows:
            if not r["in_repo"]:
                bad.append(f"{stage}: commit {r['commit']} ({r['drugs']} drugs) is not in the repository")
            elif not r["pushed"]:
                bad.append(f"{stage}: commit {r['commit']} ({r['drugs']} drugs) is not pushed")
    return bad


# ── what is left out, and what the paper quotes ─────────────────────────────────────────

class Tally:
    """Counts of the release: exclusions by reason, and per-folder facts for the paper."""

    def __init__(self):
        self.excluded: Counter = Counter()          # reason → files (or entries)
        self.excluded_note: dict[str, str] = {}
        self.folders: dict[str, dict] = {}          # 'drugs/drug_x' → facts
        self.src_counts: Counter = Counter()        # records/parameters counted from the cleaned YAML

    def exclude(self, reason: str, n: int = 1, note: str = "") -> None:
        if n:
            self.excluded[reason] += n
            if note:
                self.excluded_note.setdefault(reason, note)

    def folder(self, rel: str) -> dict:
        return self.folders.setdefault(rel, {"files": 0, "bytes": 0, "papers": 0,
                                             "records": {"pk": 0, "pd": 0, "pgx": 0},
                                             "models": 0, "model_formats": Counter()})

    def exclusions(self) -> dict:
        return {k: {"count": n, "reason": self.excluded_note.get(k, "")}
                for k, n in sorted(self.excluded.items())}


def counts(tally: Tally, review_status: Counter, record_domain: Counter,
           skip: set[str] | None = None) -> dict:
    """The paper's numbers for the folders of *tally* (without those in *skip*)."""
    skip = skip or set()
    fs = {k: v for k, v in tally.folders.items() if k not in skip}
    manifest_only = [k for k, v in fs.items() if v["files"] <= 1]
    fmt: Counter = Counter()
    for v in fs.values():
        fmt.update(v["model_formats"])
    rec = {d: sum(v["records"][d] for v in fs.values()) for d in ("pk", "pd", "pgx")}
    return {"drug_folders": len(fs),
            "folders_manifest_only": len(manifest_only),
            "folders_with_papers": sum(1 for v in fs.values() if v["papers"] > 0),
            "folders_with_pubmed_results": sum(1 for v in fs.values() if v.get("pubmed")),
            "folders_with_extracted_records": sum(1 for v in fs.values() if sum(v["records"].values()) > 0),
            "folders_with_extracted_pk": sum(1 for v in fs.values() if v["records"]["pk"] > 0),
            "folders_with_extracted_pd": sum(1 for v in fs.values() if v["records"]["pd"] > 0),
            "folders_with_extracted_pgx": sum(1 for v in fs.values() if v["records"]["pgx"] > 0),
            "folders_with_models": sum(1 for v in fs.values() if v["models"] > 0),
            # a generated model is one Modelica file; SBML, CellML, MATLAB and FMU are exports of it
            "folders_with_modelica": sum(1 for v in fs.values()
                                         if v["model_formats"].get("Modelica (.mo)", 0) > 0),
            "papers": sum(v["papers"] for v in fs.values()),
            "records_by_type": rec,
            "records_by_reviewer_status": dict(sorted(review_status.items())),
            "models_by_format": dict(sorted(fmt.items())),
            "model_auxiliary_files": sum(v.get("model_aux", 0) for v in fs.values()),
            "files": sum(v["files"] for v in fs.values()),
            "bytes": sum(v["bytes"] for v in fs.values())}


# ── MANIFEST columns ────────────────────────────────────────────────────────────────────

def licence_columns(meta: dict | None) -> dict:
    """file_license, licence_basis, version, license_checked, doi, pmid, … of one paper from its
    `{stem}_metadata.yaml`: the licence of the paper's FILE (`license_evidence.file_license`),
    else the paper's own licence class, else 'unknown'."""
    meta = meta or {}
    ev = meta.get("license_evidence") or {}
    return {"file_license": str(ev.get("file_license") or meta.get("license") or "unknown"),
            "licence_basis": str(ev.get("basis") or ("no_licence_evidence" if not ev else "unknown")),
            "version": str(ev.get("version") or ""),
            "license_checked": str(meta.get("license_checked") or ""),
            "doi": str(meta.get("doi") or ""), "pmid": str(meta.get("pmid") or ""),
            "title": str(meta.get("title") or ""), "authors": str(meta.get("authors") or ""),
            "year": str(meta.get("year") or ""), "journal": str(meta.get("journal") or "")}


def project_columns(is_model: bool, checked: str, data_licence: str = "CC-BY-4.0",
                    model_licence: str = "BSD-3-Clause") -> dict:
    """Columns of a file not tied to one paper: the release's data licence, or the licence of
    the Modelica library for files under models/."""
    return {"file_license": model_licence if is_model else data_licence,
            "licence_basis": "model_library_licence" if is_model else "release_licence",
            "license_checked": checked}


def check_manifest(rows: list[dict], fields: list[str], required: tuple[str, ...]) -> list[str]:
    """The columns to ship: *fields* minus every optional column that is empty in all rows.
    Raises ValueError when a required column is empty in all rows (or absent)."""
    keep = []
    for f in fields:
        filled = any(str(r.get(f) if r.get(f) is not None else "").strip() for r in rows)
        if filled:
            keep.append(f)
        elif f in required:
            raise ValueError(f"MANIFEST.csv: required column {f!r} is empty in all {len(rows)} rows")
    return keep


def read_stamps(dirs) -> dict[str, dict]:
    out = {}
    for d in dirs:
        f = Path(d) / "_stage_stamps.yaml"
        if f.is_file():
            try:
                out[Path(d).name] = yaml.safe_load(f.read_text(encoding="utf-8")) or {}
            except (OSError, yaml.YAMLError):
                pass
    return out
