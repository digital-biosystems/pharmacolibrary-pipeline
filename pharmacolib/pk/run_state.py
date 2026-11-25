#!/usr/bin/env python3
"""
pk/run_state.py — what happened, and what is happening, to each run label.

A "label" is the unit a corpus run is split into: a curated panel ('ddd', 'dbs', …) or an
ATC run group ('dg-N02A-3'). scholar_agent_set writes one record per label into
data/runs/<label>.json — at START (status 'running') and again at EXIT (status 'finished').

Why a record and not the log: scholar-<label>.log is gitignored (.gitignore:53), so anything
derived from it exists only on the machine that ran it. The docs index has to render the same
on a fresh checkout, so the RECORD is the source of truth and the log is only a fallback for
runs that predate this module.

Four states:
    running      — a record says 'running' AND its pid is alive
    finished     — the last attempt reached the end of the drug list
    interrupted  — a run started and neither finished nor is still alive (killed, OOM, crash)
    failing      — interrupted, started ≥ 3 times, and never completed a single drug
    never_run    — no record and no log

'finished' means THE LAST ATTEMPT ran to completion, not that every drug was covered in one
pass: a group resumed with --start-index finishes having touched only the tail. `attempts`
carries that — it counts run banners, so >1 means the label was restarted. Per-drug numbers
always come from the KB, so a restart never corrupts the table; only the badge needs reading
with care.
"""
from __future__ import annotations

import json
import os
import re
import tempfile
from datetime import datetime, timezone
from pathlib import Path

from pharmacolib.publication_safety import ENDPOINT_LABEL, public_host

RUNS_DIR = Path(os.environ.get("PK_RUNS_DIR", "data/runs"))
LOG_TEMPLATE = "scholar-{label}.log"

RUNNING, FINISHED, INTERRUPTED, NEVER_RUN = "running", "finished", "interrupted", "never_run"
# An interrupted label that has been started this many times without ever completing a drug
# is FAILING: something structural (a bad group, a missing input) fails it within minutes,
# and a queue that keeps retrying it burns an attempt per pass (tg-AIR-1: 5 attempts, 0.044 h
# each, processed=0). The queue skips a failing label and says so; --include-failing overrides.
FAILING = "failing"
FAILING_ATTEMPTS = 3

# run_logged.sh's per-attempt banner, and scholar_agent_set's completion line.
_BANNER_RE = re.compile(r"^===== (\d{4}-\d{2}-\d{2} \d{2}:\d{2}:\d{2})\s+pwd=", re.M)
_FINISH_RE = re.compile(r"^\[([\d\- :]+)\] Finished in ([\d.]+)h — .*?total=(\d+)", re.M)


def _now() -> str:
    return datetime.now(timezone.utc).isoformat(timespec="seconds")


def record_path(label: str, runs_dir: Path | None = None) -> Path:
    return (Path(runs_dir) if runs_dir else RUNS_DIR) / f"{label}.json"


def _pid_alive(pid) -> bool:
    """True when *pid* names a live process. os.kill(pid, 0) raises ESRCH when it does not
    and EPERM when it exists but is owned by someone else — the latter still means alive."""
    try:
        os.kill(int(pid), 0)
    except (ProcessLookupError, ValueError, TypeError):
        return False
    except PermissionError:
        return True
    return True


def _log_pid(log: Path):
    p = log.with_suffix(log.suffix + ".pid")
    try:
        return int(p.read_text(encoding="utf-8").strip())
    except (OSError, ValueError):
        return None


def write_record(label: str, payload: dict, *, runs_dir: Path | None = None) -> Path:
    """Write (atomically) the run record for *label*. Called at run start and run end."""
    p = record_path(label, runs_dir)
    payload = dict(payload)
    host = payload.get("host")
    if host != public_host(host) and host != ENDPOINT_LABEL:
        if payload.get("status") == RUNNING:
            _write_json(p.parent / ".runtime" / p.name,
                        {"host": host, "pid": payload.get("pid"), "started_at": payload.get("started_at")})
        payload["host"] = ENDPOINT_LABEL
    _write_json(p, payload)
    return p


def _write_json(path: Path, payload: dict) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    staging = path.parent if path.parent.name == ".runtime" else path.parent / ".tmp"
    staging.mkdir(exist_ok=True)
    with tempfile.NamedTemporaryFile(mode="w", dir=staging, encoding="utf-8", delete=False) as f:
        tmp = Path(f.name)
        try:
            json.dump(payload, f, indent=1, sort_keys=True, default=str)
            f.write("\n")
            f.close()
            tmp.replace(path)
        finally:
            tmp.unlink(missing_ok=True)


def start_record(label: str, *, drugs: int, model: str | None = None,
                 host: str | None = None, runs_dir: Path | None = None) -> dict:
    """Open a run: keep whatever the previous attempt recorded, bump `attempts`."""
    prev = read_record(label, runs_dir=runs_dir) or {}
    rec = {
        "label": label,
        "status": RUNNING,
        "started_at": _now(),
        "finished_at": None,
        "drugs": drugs,
        "attempts": int(prev.get("attempts") or 0) + 1,
        "pid": os.getpid(),
        "model": model,
        "host": host,
        # carried so an interrupted run still shows its last good numbers
        "totals": prev.get("totals"),
        "tokens": prev.get("tokens"),
        "processed": prev.get("processed"),
        "elapsed_h": prev.get("elapsed_h"),
    }
    write_record(label, rec, runs_dir=runs_dir)
    return rec


def finish_record(label: str, *, processed: int, totals: dict | None,
                  tokens: dict | None, elapsed_h: float,
                  runs_dir: Path | None = None) -> dict:
    rec = read_record(label, runs_dir=runs_dir) or {"label": label, "attempts": 1}
    rec.update({"status": FINISHED, "finished_at": _now(), "processed": processed,
                "totals": totals, "tokens": tokens, "elapsed_h": round(elapsed_h, 3),
                "pid": None})
    write_record(label, rec, runs_dir=runs_dir)
    return rec


def interrupt_record(label: str, *, reason: str, drug: str | None = None,
                     processed: int | None = None, elapsed_h: float | None = None,
                     runs_dir: Path | None = None) -> dict | None:
    """Close a run that did not finish: status 'interrupted', the reason (SIGTERM, exit 137 …)
    and the drug it was on. Only a record that still says 'running' is touched — a run that
    closed itself, or was already closed by the other party (the set's signal handler AND
    run-group.sh's trap both call this), is left alone. Before this, a killed run left its
    record 'running' and only run_state's pid check reported it interrupted; the queue's
    post-pass then ran on a half-done group and printed GROUP DONE (G22)."""
    rec = read_record(label, runs_dir=runs_dir)
    if not rec or rec.get("status") != RUNNING:
        return None
    rec.update({"status": INTERRUPTED, "finished_at": _now(), "pid": None,
                "interrupt_reason": reason})
    if drug:
        rec["interrupted_on"] = drug
    if processed is not None:
        rec["processed"] = processed
    if elapsed_h is not None:
        rec["elapsed_h"] = round(elapsed_h, 3)
    write_record(label, rec, runs_dir=runs_dir)
    return rec


def requeue_record(label: str, *, reason: str, runs_dir: Path | None = None) -> dict | None:
    """Put a FINISHED group back in the queue: status 'interrupted' with reason
    'requeued: …', so run-queue.sh (which skips finished groups and runs interrupted ones
    first) runs it again — a plain run-group.sh run, not --force: the scholar reuses its
    caches and re-processes only papers that gained full text (pk.refresh_upgraded), and the
    engineer and reviewer redo only what changed. For a result made on evidence that has
    since improved — e.g. downloads throttled by the S2 API before the batch lookup (29 Sep).
    A running or never-run record is left alone."""
    rec = read_record(label, runs_dir=runs_dir)
    if not rec or rec.get("status") != FINISHED:
        return None
    rec.update({"status": INTERRUPTED, "pid": None, "interrupt_reason": f"requeued: {reason}",
                "requeued_at": _now()})
    write_record(label, rec, runs_dir=runs_dir)
    return rec


def read_record(label: str, *, runs_dir: Path | None = None) -> dict | None:
    p = record_path(label, runs_dir)
    if not p.is_file():
        return None
    try:
        d = json.loads(p.read_text(encoding="utf-8"))
        # data/runs/ also holds other tools' reports (resimulate-<date>.json); a dict without a
        # status is not a run record, and one None status broke the CLI's sort — which left
        # run-queue.sh with no states, so it would have re-queued every finished group.
        return d if isinstance(d, dict) and d.get("status") else None
    except (OSError, ValueError):
        return None


def _from_log(label: str, log_dir: Path) -> dict | None:
    """Fallback for runs that predate the record: reconstruct state from the log.

    A restarted label's log ACCUMULATES banners (dg-N02A-2 carries five), so 'finished' is
    decided by position — the last Finished line must come after the last banner — not by
    mere presence of the word.
    """
    log = Path(log_dir) / LOG_TEMPLATE.format(label=label)
    if not log.is_file():
        return None
    try:
        text = log.read_text(encoding="utf-8", errors="ignore")
    except OSError:
        return None
    banners = list(_BANNER_RE.finditer(text))
    finishes = list(_FINISH_RE.finditer(text))
    last_banner = banners[-1].start() if banners else -1
    last_finish = finishes[-1] if finishes else None
    done = bool(last_finish and last_finish.start() > last_banner)
    pid = _log_pid(log)
    return {
        "label": label,
        "status": RUNNING if (pid and _pid_alive(pid)) else (FINISHED if done else INTERRUPTED),
        "started_at": banners[-1].group(1) if banners else None,
        "finished_at": last_finish.group(1) if (done and last_finish) else None,
        "attempts": len(banners) or 1,
        "elapsed_h": float(last_finish.group(2)) if (done and last_finish) else None,
        "drugs": int(last_finish.group(3)) if (done and last_finish) else None,
        "pid": pid,
        "source": "log",
    }


def state(label: str, *, runs_dir: Path | None = None,
          log_dir: Path | str = "logs", include_live_host: bool = False) -> dict:
    """Current state of one label. The RECORD wins; liveness is checked against reality, so a
    record left saying 'running' by a killed process is reported as interrupted."""
    rec = read_record(label, runs_dir=runs_dir)
    if rec is None:
        return _from_log(label, Path(log_dir)) or {"label": label, "status": NEVER_RUN,
                                                   "attempts": 0}
    if rec.get("status") == RUNNING:
        pid = rec.get("pid") or _log_pid(Path(log_dir) / LOG_TEMPLATE.format(label=label))
        if not (pid and _pid_alive(pid)):
            rec = {**rec, "status": INTERRUPTED}
        elif include_live_host and rec.get("host") == ENDPOINT_LABEL:
            p = record_path(label, runs_dir)
            try:
                live = json.loads((p.parent / ".runtime" / p.name).read_text(encoding="utf-8"))
                if (live.get("pid"), live.get("started_at")) == (rec.get("pid"), rec.get("started_at")):
                    rec = {**rec, "host": live["host"]}
            except (OSError, ValueError, AttributeError, KeyError):
                pass
    if (rec.get("status") == INTERRUPTED and int(rec.get("attempts") or 0) >= FAILING_ATTEMPTS
            and not int(rec.get("processed") or 0)):
        rec = {**rec, "status": FAILING}
    if not include_live_host and rec.get("host"):
        return {**rec, "host": public_host(rec["host"])}
    return rec


def known_labels(*, runs_dir: Path | None = None, log_dir: Path | str = "logs") -> list[str]:
    """Every label with a run record or a log — i.e. everything that has ever been started.

    This is what makes the docs index self-extending: a new ATC group appears the first time
    it runs, with no code change and no registry edit.
    """
    out: set[str] = set()
    rd = Path(runs_dir) if runs_dir else RUNS_DIR
    if rd.is_dir():
        out |= {p.stem for p in rd.glob("*.json") if read_record(p.stem, runs_dir=rd)}
    ld = Path(log_dir)
    if ld.is_dir():
        for p in ld.glob("scholar-*.log"):
            out.add(p.name[len("scholar-"):-len(".log")])
    return sorted(out)


def all_states(*, runs_dir: Path | None = None, log_dir: Path | str = "logs",
               include_live_host: bool = False) -> dict:
    return {lb: state(lb, runs_dir=runs_dir, log_dir=log_dir, include_live_host=include_live_host)
            for lb in known_labels(runs_dir=runs_dir, log_dir=log_dir)}


def busy_hosts(*, runs_dir: Path | None = None, log_dir: Path | str = "logs") -> list[str]:
    """Ollama hosts that a LIVE run is already using, normalised (no trailing slash).

    The host claim in run-group.sh is a lock directory, but a run started before locks
    existed — or by hand, without the wrapper — holds no lock. Its record still names the
    host, so the records are the second, authoritative source: only ONE group may run
    against a host, or the two serialise inside Ollama and both look mysteriously slow.
    """
    out = set()
    for st in all_states(runs_dir=runs_dir, log_dir=log_dir, include_live_host=True).values():
        if st.get("status") == RUNNING and st.get("host") not in (None, "", ENDPOINT_LABEL):
            out.add(str(st["host"]).rstrip("/"))
    return sorted(out)


def stamp(*, runs_dir: Path | None = None, log_dir: Path | str = "logs") -> float:
    """Newest mtime across run records and logs — a cache key component, so a group that just
    finished invalidates the ledger cache even when no KB file moved."""
    newest = 0.0
    rd = Path(runs_dir) if runs_dir else RUNS_DIR
    for p in (list(rd.glob("*.json")) if rd.is_dir() else []):
        newest = max(newest, p.stat().st_mtime)
    ld = Path(log_dir)
    for p in (list(ld.glob("scholar-*.log")) if ld.is_dir() else []):
        newest = max(newest, p.stat().st_mtime)
    return newest


def main() -> None:
    import argparse
    ap = argparse.ArgumentParser(description="Report run state per label.")
    ap.add_argument("label", nargs="*", help="labels to report (default: all known)")
    ap.add_argument("--log-dir", default="logs")
    ap.add_argument("--backfill", action="store_true",
                    help="write a durable record for every label that currently only has a "
                         "(gitignored) log, so runs made before records existed survive a "
                         "fresh checkout")
    ap.add_argument("--busy-hosts", action="store_true",
                    help="print the Ollama hosts a live run is already using, one per line")
    ap.add_argument("--interrupt", metavar="REASON",
                    help="close the named label(s)' record as 'interrupted' with this reason "
                         "(no-op unless the record says running) — run-group.sh's trap")
    ap.add_argument("--requeue", metavar="REASON",
                    help="put the named FINISHED label(s) back in the queue (status "
                         "'interrupted', reason 'requeued: REASON'); run-queue.sh then re-runs "
                         "them first, without --force")
    args = ap.parse_args()
    if args.requeue:
        for lb in args.label:
            rec = requeue_record(lb, reason=args.requeue)
            print(f"{lb}: {'requeued' if rec else 'not finished — left as is'}")
        return
    if args.interrupt:
        for lb in args.label:
            rec = interrupt_record(lb, reason=args.interrupt)
            print(f"{lb}: {'interrupted' if rec else 'not running — left as is'}")
        return
    if args.busy_hosts:
        for h in busy_hosts(log_dir=args.log_dir):
            print(h)
        return
    if args.backfill:
        n = 0
        for lb in (args.label or known_labels(log_dir=args.log_dir)):
            if read_record(lb) is not None:
                continue
            st = _from_log(lb, Path(args.log_dir))
            if st and st.get("status") != NEVER_RUN:
                write_record(lb, {**st, "source": "log-backfill"})
                print(f"backfilled {lb}  ({st['status']})")
                n += 1
        print(f"{n} record(s) written to {RUNS_DIR}")
        return
    st = (all_states(log_dir=args.log_dir) if not args.label
          else {lb: state(lb, log_dir=args.log_dir) for lb in args.label})
    if not st:
        print("no run records or logs found")
        return
    w = max(len(k) for k in st)
    for lb, s in sorted(st.items(), key=lambda kv: (kv[1].get("status"), kv[0])):
        extra = []
        if (s.get("attempts") or 0) > 1:
            extra.append(f"attempts={s['attempts']}")
        if s.get("elapsed_h"):
            extra.append(f"{s['elapsed_h']}h")
        if s.get("finished_at"):
            extra.append(str(s["finished_at"]))
        print(f"{lb:<{w}}  {s['status']:<11} {'  '.join(extra)}")


if __name__ == "__main__":
    main()
