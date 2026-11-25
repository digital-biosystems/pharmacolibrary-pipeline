"""pk/stage_stamps.py — when each pipeline stage last finished a drug, and with which code.

A set runner (scholar_agent_set, engineer_agent_set, reviewer_agent_set) stamps a drug's
`_stage_stamps.yaml` (in the drug directory) once that stage finishes the drug without an
error:

    scholar:  {finished_at: 2026-10-22T14:03:11+00:00, git: 5ea6b15c, model: qwen3.8-27b}
    engineer: {finished_at: ..., git: ...}

`--skip-done-since DATETIME` (or env PK_SKIP_DONE_SINCE) on those runners then skips a drug
whose stamp for that stage is at or after DATETIME — i.e. a drug already produced by the code
of a fix introduced at that time, typically by an earlier panel run, is not extracted again by
a later corpus-wide --force pass. A drug without a stamp is never skipped.

Runs that finished before stamps existed are stamped from their run log, which says per
drug when each stage finished it and whether it failed (`--from-log`, see parse_log), or by
hand:

    python -m pharmacolib.pk.stage_stamps --from-log logs/reextract-panel-einfracz-dse.log \\
        --git 4a989bcb --model qwen3.8-27b
    python -m pharmacolib.pk.stage_stamps --mark scholar,engineer,reviewer \\
        --source dse --at 2026-10-22T17:00 --git 5ea6b15c
    python -m pharmacolib.pk.stage_stamps --show --source dse
"""
from __future__ import annotations

import argparse
import os
import re
import subprocess
from datetime import datetime, timezone
from pathlib import Path

import yaml

from pharmacolib import paths

STAMP_FILE = "_stage_stamps.yaml"
STAGES = ("scholar", "engineer", "reviewer")
ENV = "PK_SKIP_DONE_SINCE"


def parse_when(text: str | None) -> datetime | None:
    """ISO date or date-time; a value without a zone is local time. None/'' → None."""
    if not text:
        return None
    dt = datetime.fromisoformat(text.strip())
    if dt.tzinfo is None:
        dt = dt.astimezone()                   # naive → this machine's local zone
    return dt


def since_from(arg: str | None) -> datetime | None:
    """The cut-off from a CLI value, else from PK_SKIP_DONE_SINCE."""
    return parse_when(arg or os.environ.get(ENV))


def _git_rev() -> str | None:
    try:
        root = Path(__file__).resolve().parents[2]
        rev = subprocess.run(["git", "-C", str(root), "rev-parse", "--short", "HEAD"],
                             capture_output=True, text=True, timeout=10).stdout.strip()
        dirty = subprocess.run(["git", "-C", str(root), "status", "--porcelain", "-uno",
                                "--", "pharmacolib"],
                               capture_output=True, text=True, timeout=10).stdout.strip()
        return (rev + ("+dirty" if dirty else "")) or None
    except (OSError, subprocess.SubprocessError):
        return None


def _drug_dir(drug) -> Path | None:
    if isinstance(drug, Path):
        return drug
    return paths.find_drug_dir_fuzzy(drug) or paths.find_drug_dir(drug)


def load(drug) -> dict:
    d = _drug_dir(drug)
    f = d / STAMP_FILE if d else None
    if not f or not f.is_file():
        return {}
    try:
        return yaml.safe_load(f.read_text(encoding="utf-8")) or {}
    except (OSError, yaml.YAMLError):
        return {}


def mark(drug, stage: str, *, at: datetime | None = None, git: str | None = None,
         **info) -> None:
    """Record that *stage* finished *drug* now (or *at*). Never raises."""
    try:
        d = _drug_dir(drug)
        if d is None or not d.is_dir():
            return
        stamps = load(d)
        entry = {"finished_at": (at or datetime.now(timezone.utc)).isoformat(timespec="seconds"),
                 "git": git or _git_rev()}
        entry.update({k: v for k, v in info.items() if v is not None})
        stamps[stage] = entry
        (d / STAMP_FILE).write_text(yaml.safe_dump(stamps, sort_keys=True), encoding="utf-8")
    except Exception as e:                     # a stamp must never fail a run
        print(f"[stage_stamps] warning: could not stamp {drug} {stage}: {e}", flush=True)


def finished_at(drug, stage: str) -> datetime | None:
    entry = load(drug).get(stage) or {}
    try:
        return parse_when(str(entry["finished_at"]))
    except (KeyError, ValueError):
        return None


def done_since(drug, stage: str, since: datetime | None) -> bool:
    """True when *since* is set and *stage* last finished *drug* at or after it."""
    if since is None:
        return False
    t = finished_at(drug, stage)
    return t is not None and t >= since


_TS = re.compile(r"^\[(\d{4}-\d{2}-\d{2} \d{2}:\d{2}:\d{2})\]")
_BANNER = re.compile(r"^===== (\d{4}-\d{2}-\d{2} \d{2}:\d{2}:\d{2}) ")
_HEADER = re.compile(r"=== \[\d+/\d+\] (scholar|engineer|reviewer)_agent (\S+)(?: ===|\s*$)")
_OTHER_HEADER = re.compile(r"=== \[\d+/\d+\] \S+ — ")   # combination / skipped drug
_DONE = re.compile(r"^(?:\[[^\]]+\])?\s+done (\S+)\s*$")
_FAILED = re.compile(r"\[(?:ERROR|skip)\] (\S+?):")
_SET_END = re.compile(r"^Finished in .*(?:with_params|with_models|drugs_reviewed)=")


def parse_log(path) -> dict[str, dict[str, datetime]]:
    """{stage: {drug: finished_at}} for each drug a stage FINISHED without an error in a set
    runner's log (scholar_agent_set / engineer_agent_set / reviewer_agent_set, several runs
    appended). Scholar: its `done {drug}` line. Engineer and reviewer print no per-drug end,
    so a drug ends at the next drug's header or the set's closing `Finished in … =` line;
    one still open at a new run banner, a SIGTERM or the end of the log (killed, or still
    running) is not finished. `[ERROR]`/`[skip]` for the drug discards it. The time is the
    last timestamp the log printed by then (local time) — at or before the true end, which
    only ever makes a later --skip-done-since cut-off skip less."""
    out: dict[str, dict[str, datetime]] = {s: {} for s in STAGES}
    last: datetime | None = None
    stage = drug = None
    failed = False

    def close():
        nonlocal stage, drug, failed
        if stage in ("engineer", "reviewer") and drug and not failed and last is not None:
            out[stage][drug] = last
        stage = drug = None
        failed = False

    for line in Path(path).read_text(encoding="utf-8", errors="replace").splitlines():
        m = _BANNER.match(line) or _TS.match(line)
        if m:
            last = parse_when(m.group(1).replace(" ", "T"))
        if _BANNER.match(line) or "SIGTERM" in line or "SIGINT" in line:
            stage = drug = None                # the open drug never finished
            failed = False
            continue
        h = _HEADER.search(line)
        if h:
            close()
            stage, drug = h.group(1), h.group(2)
            continue
        if _OTHER_HEADER.search(line):
            close()
            continue
        f = _FAILED.search(line)
        if f and drug and f.group(1) == drug:
            failed = True
            continue
        d = _DONE.match(line)
        if d and stage == "scholar" and d.group(1) == drug:
            if not failed and last is not None:
                out["scholar"][drug] = last
            stage = drug = None
            continue
        if _SET_END.match(line):
            close()
    return out


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--source", help="drug set (as scholar_agent_set --source)")
    ap.add_argument("--drug", help="one drug instead of a set")
    ap.add_argument("--show", action="store_true", help="print each drug's stamps")
    ap.add_argument("--mark", metavar="STAGES",
                    help=f"comma list of stages to stamp ({','.join(STAGES)})")
    ap.add_argument("--at", help="time to stamp (ISO; local time without a zone); default now")
    ap.add_argument("--from-log", metavar="LOG", action="append",
                    help="stamp every drug a set runner's log shows finished without an error, "
                         "at the time the log shows (repeatable; needs --git: the log does not "
                         "name the code it ran)")
    ap.add_argument("--git", help="code revision to record; default the checkout's HEAD")
    ap.add_argument("--model", help="model to record")
    args = ap.parse_args()
    if args.from_log:
        if not args.git:
            ap.error("--from-log needs --git (the revision the logged run used)")
        for log in args.from_log:
            done = parse_log(log)
            for st, drugs in done.items():
                for name, at in drugs.items():
                    mark(name, st, at=at, git=args.git, model=args.model, source=f"log:{log}")
            print(f"{log}: " + ", ".join(f"{st} {len(d)}" for st, d in done.items()))
        return
    if not (args.source or args.drug):
        ap.error("--source or --drug is required")
    dirs = paths.resolve_source_dirs(args.source or "all", drug=args.drug)
    stages = [s.strip() for s in (args.mark or "").split(",") if s.strip()]
    bad = [s for s in stages if s not in STAGES]
    if bad:
        ap.error(f"unknown stage(s): {', '.join(bad)}")
    at = parse_when(args.at)
    for d in dirs:
        for s in stages:
            mark(d, s, at=at, git=args.git, model=args.model)
        if args.show or not stages:
            st = load(d)
            print(f"{paths.entity_name(d)}: " + ("; ".join(
                f"{s} {st[s].get('finished_at')} {st[s].get('git')}" for s in STAGES if s in st)
                or "no stamps"))
    if stages:
        print(f"stamped {len(dirs)} drug(s): {', '.join(stages)}")


if __name__ == "__main__":
    main()
