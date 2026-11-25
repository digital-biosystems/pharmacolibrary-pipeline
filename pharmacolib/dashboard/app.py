"""Local job scheduler and HTTP views over the pipeline ledger, run records and logs.

Jobs are launched only through the established pipeline wrappers; this module does not implement
extraction, engineering or review stages itself.
"""
from __future__ import annotations

import hmac
import hashlib
import json
import os
import re
import signal
import subprocess
import sys
import threading
import time
from datetime import datetime, timezone
from pathlib import Path
from typing import Any

import yaml
from flask import Flask, Response, abort, jsonify, redirect, render_template, request, send_from_directory

from pharmacolib import paths
from pharmacolib.pk import run_state
from pharmacolib.dashboard.jobs import (ActiveJobConflict, JobStore, default_db_path,
                                                  default_log_dir, now)
from pharmacolib.dashboard.resources import (ResourceConfigError, get_resource,
                                                        list_resources)
from pharmacolib.dashboard.pool import model_family, pool_endpoint, pooled
from pharmacolib.dashboard.scheduler import Dispatcher


_LOG_NAME = re.compile(
    r"^(?:scholar|xcheck)-[A-Za-z0-9.+_-]+\.log$|^dg-queue[A-Za-z0-9.+_-]*\.log$|"
    r"^review-[A-Za-z0-9.+_-]+\.log$|^dashboard-job-[0-9a-f-]{36}\.log$"
)
_CURRENT_DRUG = (
    re.compile(r"\[crosscheck\]\s+===\s+\[(\d+)/(\d+)\]\s+(.+?)\s+==="),
    re.compile(r"(?:\[\d{4}-\d\d-\d\d [^]]+\]\s*)?===\s+\[(\d+)/(\d+)\]\s+"
               r"(?:(?:scholar_agent|reviewer_agent)\s+)?(.+?)\s+==="),
)
_STAGE = re.compile(r"\[dg\]\s+===\s+(scholar|engineer|reviewer):", re.IGNORECASE)
_ORCHESTRATE_STAGE = re.compile(r"\[orchestrate:[^]]+\]\s+(scholar|engineer|fmu|reviewer|docs): start")
_MAX_TAIL_BYTES = 128 * 1024
_MAX_UPLOAD_BYTES = 64 * 1024 * 1024
_MAX_TAIL_LINES = 1800
_DOMAINS = ("pk", "pd", "pgx")
_DOMAIN_STATUS_CACHE: dict[str, tuple[tuple, dict[str, dict[str, Any]]]] = {}
_DOMAIN_STATUS_CACHE_LOCK = threading.Lock()
# Cross-check state read from the KB itself, for groups whose run logs are gone (the dg
# groups ran in 2026-10; their scholar/xcheck logs are not on this machine, so every domain
# read 'not done' although the drug folders hold the verdicts). Filled by a background
# thread: the KB share answers each stat slowly and a page load must not wait for 30k of them.
_KB_XCHECK: dict[str, dict[str, dict[str, Any]]] = {}
_KB_XCHECK_LOCK = threading.Lock()
_KB_XCHECK_EVERY_S = 900
# domain → (interpret cache, cross-check verdicts), the files pk.crosscheck reads and writes
_KB_XCHECK_FILES = {"pk": ("_interpretv2.yaml", "_xcheckv2.yaml"),
                    "pd": ("_interpretpd.yaml", "_crosscheckpd.yaml"),
                    "pgx": ("_interpretpgx.yaml", "_crosscheckpgx.yaml")}


def _pid_alive(pid: Any) -> bool:
    try:
        os.kill(int(pid), 0)
        return True
    except PermissionError:
        return True
    except (ProcessLookupError, TypeError, ValueError):
        return False


def _process_group_alive(pid: Any) -> bool:
    """Check a run_logged process group, falling back to a PID for non-POSIX test platforms."""
    try:
        os.killpg(int(pid), 0)
        return True
    except (ProcessLookupError, PermissionError, TypeError, ValueError, AttributeError):
        return _pid_alive(pid)


def _read_tail(path: Path, *, max_bytes: int = _MAX_TAIL_BYTES,
               max_lines: int = _MAX_TAIL_LINES) -> str:
    try:
        with path.open("rb") as stream:
            stream.seek(0, os.SEEK_END)
            size = stream.tell()
            stream.seek(max(0, size - max_bytes))
            text = stream.read().decode("utf-8", errors="replace")
        return "\n".join(text.splitlines()[-max_lines:])
    except OSError:
        return ""


def _last_progress(text: str) -> dict[str, Any] | None:
    found = None
    for regex in _CURRENT_DRUG:
        for match in regex.finditer(text):
            try:
                found = {"index": int(match.group(1)), "total": int(match.group(2)),
                         "drug": re.sub(r"^(?:scholar_agent|reviewer_agent)\s+", "",
                                        match.group(3).strip())}
            except (IndexError, ValueError):
                continue
    return found


def _log_roots(app: Flask) -> list[Path]:
    configured = app.config.get("LOG_DIRS")
    if configured is not None:
        roots = [Path(p).expanduser().resolve() for p in configured]
    else:
        repo = Path(app.config["REPO_ROOT"]).resolve()
        env_dir = os.environ.get("RUN_LOGGED_DIR")
        roots = []
        if env_dir:
            p = Path(env_dir).expanduser()
            roots.append((repo / p if not p.is_absolute() else p).resolve())
        roots.extend((repo / "logs", repo))
    out = []
    for root in roots:
        if root not in out:
            out.append(root)
    return out


def _find_log(app: Flask, name: str) -> Path | None:
    if not _LOG_NAME.fullmatch(name):
        return None
    if name.startswith("dashboard-job-"):
        for job in _job_store(app).list(limit=250):
            if Path(job["log_path"]).name == name:
                path = Path(job["log_path"])
                return path if path.is_file() else None
    for root in _log_roots(app):
        candidate = root / name
        if candidate.is_file():
            return candidate
    return None


def _group_log(app: Flask, prefix: str, label: str) -> Path | None:
    return _find_log(app, f"{prefix}-{label}.log")


def _log_status(log: Path | None) -> tuple[str, dict[str, Any] | None, str | None]:
    if log is None:
        return "never_run", None, None
    pid_path = log.with_suffix(log.suffix + ".pid")
    try:
        pid = int(pid_path.read_text(encoding="utf-8").strip())
    except (OSError, ValueError):
        pid = None
    text = _read_tail(log)
    # A previous successful attempt can be followed by a later partial retry. Only consider
    # the completion marker after the latest run_logged banner.
    banner = text.rfind("===== ")
    last_attempt = text[banner:] if banner >= 0 else text
    if "GROUP XCHECKED " in last_attempt:
        status = "finished"
    elif pid and _process_group_alive(pid):
        status = "running"
    else:
        status = "interrupted" if text else "incomplete"
    stage_matches = list(_STAGE.finditer(text))
    stage = stage_matches[-1].group(1).lower() if stage_matches else None
    return status, _last_progress(text), stage


def _selected_domains(segment: str) -> set[str]:
    match = re.search(r"\[crosscheck\]\s+\d+ drug\(s\)\s+[^\n]*?domains\s+([a-z,]+)", segment)
    if match:
        return set(match.group(1).split(",")) & set(_DOMAINS)
    # The group wrapper banner records explicit CLI arguments before crosscheck.py prints its
    # domain summary. No --domains argument means the crosscheck CLI default: all three.
    command = re.search(r"xcheck-group\.sh\s+[^\s]+([^\n]*)", segment)
    if command:
        args = command.group(1)
        explicit = re.search(r"--domains(?:=|\s+)([a-z,]+)", args)
        return set(explicit.group(1).split(",")) & set(_DOMAINS) if explicit else set(_DOMAINS)
    return set()


def _standalone_xcheck_domains(log: Path | None) -> dict[str, dict[str, Any]]:
    """Per-domain status from all attempts in an xcheck wrapper log, latest attempt wins."""
    if log is None:
        return {}
    try:
        text = log.read_text(encoding="utf-8", errors="replace")
    except OSError:
        return {}
    banners = list(re.finditer(r"^===== .*?$", text, re.MULTILINE))
    if not banners:
        segments = [text]
    else:
        segments = [text[m.start():banners[i + 1].start() if i + 1 < len(banners) else len(text)]
                    for i, m in enumerate(banners)]
    status, _, _ = _log_status(log)
    result: dict[str, dict[str, Any]] = {}
    for index, segment in enumerate(segments):
        selected = _selected_domains(segment)
        if not selected:
            continue
        succeeded = "GROUP XCHECKED " in segment
        if succeeded:
            attempt_status = "finished"
        elif index == len(segments) - 1 and status == "running":
            attempt_status = "running"
        else:
            attempt_status = "interrupted"
        for domain in selected:
            result[domain] = {"status": attempt_status, "source": "xcheck-log"}
    return result


def _scholar_log_xcheck_domains(log: Path | None, record: dict,
                                stage: str | None) -> dict[str, dict[str, Any]]:
    """Recognize the optional in-pipeline xchecks written into scholar-<group>.log."""
    if log is None:
        return {}
    text = _read_tail(log, max_bytes=512 * 1024, max_lines=5000)
    markers = {
        "pk": "[scholarv2 xcheck]",
        "pd": "[scholarpd xcheck]",
        "pgx": "[scholarpgx xcheck]",
    }
    status = record.get("status")
    result = {}
    for domain, marker in markers.items():
        if marker not in text and not (domain == "pd" and re.search(r"\[pdv3\].*cross-check", text)):
            continue
        if status == run_state.RUNNING and stage == "scholar":
            state = "running"
        elif status in {run_state.INTERRUPTED, run_state.FAILING} and stage == "scholar":
            state = "interrupted"
        else:
            state = "finished"
        result[domain] = {"status": state, "source": "scholar-log"}
    return result


def _group_cache_signature(app: Flask, label: str, record: dict,
                            scholar_log: Path | None, xcheck_log: Path | None) -> tuple:
    signature = [label, record.get("status"), record.get("started_at"),
                 record.get("finished_at"), record.get("attempts")]
    for path in (Path(app.config["REGISTRY_PATH"]), Path(app.config["RERUN_REGISTRY_PATH"]),
                 Path(app.config["RUNS_DIR"]) / f"{label}.json", scholar_log, xcheck_log):
        if path is None:
            signature.append(None)
            continue
        try:
            stat_result = path.stat()
            signature.append((stat_result.st_mtime_ns, stat_result.st_size))
        except OSError:
            signature.append(None)
    return tuple(signature)


def kb_crosscheck_domains(drugs: list[str]) -> dict[str, dict[str, Any]]:
    """Per-domain cross-check state of a group from its drug folders: of the drugs that have
    records in a domain (a non-trivial interpret cache), how many have that domain's verdict
    file. 'finished' all, 'partial' some, 'not_done' none, 'not_applicable' no records."""
    counts = {d: [0, 0] for d in _DOMAINS}
    for name in drugs:
        ddir = paths.find_drug_dir(name)
        if ddir is None:
            continue
        pdir = ddir / "papers"
        for domain, (icache, xfile) in _KB_XCHECK_FILES.items():
            try:
                if (pdir / icache).stat().st_size < 16:      # '{}' — no records
                    continue
            except OSError:
                continue
            counts[domain][0] += 1
            try:
                if (pdir / xfile).stat().st_size >= 16:
                    counts[domain][1] += 1
            except OSError:
                pass
    out = {}
    for domain, (with_records, checked) in counts.items():
        status = ("not_applicable" if not with_records else "finished" if checked == with_records
                  else "partial" if checked else "not_done")
        out[domain] = {"status": status, "source": "kb",
                       "drugs_with_records": with_records, "drugs_checked": checked}
    return out


def _kb_xcheck_refresh(app: Flask) -> None:
    """Recompute every group's KB cross-check state, one group at a time."""
    for label, entry in _group_registry(app).items():
        if not str(label).startswith("dg-"):
            continue
        drugs = sorted({str(d).removeprefix("drug_") for d in (entry or {}).get("drugs") or []})
        try:
            state = kb_crosscheck_domains(drugs)
        except Exception:                       # the share dropped: keep the last state
            continue
        with _KB_XCHECK_LOCK:
            _KB_XCHECK[label] = state


def start_kb_xcheck_thread(app: Flask) -> threading.Thread:
    def loop():
        while True:
            _kb_xcheck_refresh(app)
            time.sleep(_KB_XCHECK_EVERY_S)
    t = threading.Thread(target=loop, name="kb-xcheck", daemon=True)
    t.start()
    return t


def _group_crosscheck_domains(app: Flask, label: str, record: dict, stage: str | None,
                              scholar_log: Path | None,
                              xcheck_log: Path | None) -> dict[str, dict[str, Any]]:
    """Per-domain cross-check state using wrapper logs and in-pipeline xcheck markers."""
    with _KB_XCHECK_LOCK:
        kb_sig = repr(sorted((_KB_XCHECK.get(label) or {}).items()))
    signature = _group_cache_signature(app, label, record, scholar_log, xcheck_log) + (kb_sig,)
    with _DOMAIN_STATUS_CACHE_LOCK:
        cached = _DOMAIN_STATUS_CACHE.get(label)
        if cached and cached[0] == signature:
            return cached[1]
    result = _scholar_log_xcheck_domains(scholar_log, record, stage)
    result.update(_standalone_xcheck_domains(xcheck_log))
    with _KB_XCHECK_LOCK:
        kb = dict(_KB_XCHECK.get(label) or {})
    for domain in _DOMAINS:
        if domain not in result and domain in kb:
            result[domain] = kb[domain]
        result.setdefault(domain, {"status": "not_done", "source": "no-xcheck-log"})
    if not kb:          # the KB pass has not reached this group yet: do not cache the guess
        return result
    with _DOMAIN_STATUS_CACHE_LOCK:
        _DOMAIN_STATUS_CACHE[label] = (signature, result)
    return result


def _latest_run_time(record: dict[str, Any], log: Path | None) -> str | None:
    values = [record.get("started_at"), record.get("finished_at")]
    if log is not None:
        try:
            values.append(datetime.fromtimestamp(log.stat().st_mtime, tz=timezone.utc).isoformat())
        except OSError:
            pass
    return next((str(v) for v in reversed(values) if v), None)


def _discover_logs(app: Flask, limit: int = 80) -> list[dict[str, Any]]:
    found: dict[str, Path] = {}
    for root in _log_roots(app):
        if not root.is_dir():
            continue
        try:
            for path in root.iterdir():
                if path.is_file() and _LOG_NAME.fullmatch(path.name):
                    # Prefer the configured primary log directory; roots are searched in order.
                    found.setdefault(path.name, path)
        except OSError:
            continue
    rows = []
    for name, path in found.items():
        try:
            stat = path.stat()
        except OSError:
            continue
        pid = None
        try:
            pid = int(path.with_suffix(path.suffix + ".pid").read_text(encoding="utf-8").strip())
        except (OSError, ValueError):
            pass
        rows.append({"name": name, "modified": datetime.fromtimestamp(
            stat.st_mtime, tz=timezone.utc).isoformat(), "size": stat.st_size,
            "status": "running" if pid and _process_group_alive(pid) else "saved"})
    return sorted(rows, key=lambda row: row["modified"], reverse=True)[:limit]


def _group_rows(app: Flask) -> list[dict[str, Any]]:
    registry = _group_registry(app)
    rows = []
    runs_dir = Path(app.config["RUNS_DIR"])
    for label, group in sorted(registry.items()):
        if not label.startswith("dg-"):
            continue
        scholar_log = _group_log(app, "scholar", label)
        roots = _log_roots(app)
        log_root = scholar_log.parent if scholar_log else (
            roots[0] if roots else Path(app.config["REPO_ROOT"]) / "logs")
        state = run_state.state(label, runs_dir=runs_dir, log_dir=log_root)
        progress = None
        stage = None
        if scholar_log and state.get("status") in (run_state.RUNNING, run_state.INTERRUPTED,
                                                     run_state.FAILING):
            text = _read_tail(scholar_log)
            progress = _last_progress(text)
            stage_matches = list(_STAGE.finditer(text))
            stage = stage_matches[-1].group(1).lower() if stage_matches else "scholar"

        xcheck_log = _group_log(app, "xcheck", label)
        xstatus, xprogress, _ = _log_status(xcheck_log)
        domain_xchecks = _group_crosscheck_domains(
            app, label, state, stage, scholar_log, xcheck_log)
        if xstatus == "running" or (xstatus == "interrupted" and
                                     state.get("status") != run_state.RUNNING):
            progress = xprogress
            stage = "cross-check" if xstatus == "running" else "cross-check (interrupted)"
        processed = state.get("processed")
        total_drugs = state.get("drugs") or len(group.get("drugs") or [])
        rows.append({
            "label": label,
            "group_type": group.get("dashboard_group_type", "atc"),
            "atc": group.get("atc") or [],
            "drug_count": len(group.get("drugs") or []),
            "status": state.get("status", run_state.NEVER_RUN),
            "attempts": state.get("attempts", 0),
            "processed": processed,
            "total_drugs": total_drugs,
            "current_drug": (progress or {}).get("drug") or state.get("interrupted_on"),
            "current_index": (progress or {}).get("index"),
            "current_total": (progress or {}).get("total"),
            "stage": stage,
            "model": state.get("model"),
            "host": state.get("host"),
            "started_at": state.get("started_at"),
            "updated_at": _latest_run_time(state, scholar_log),
            "crosscheck_status": xstatus,
            "crosscheck_domains": domain_xchecks,
            "scholar_log": scholar_log.name if scholar_log else None,
            "crosscheck_log": xcheck_log.name if xcheck_log else None,
        })
    return rows


def _component_dist() -> Path:
    configured = os.environ.get("PHARMACOLIB_DBS_COMPONENTS_DIR")
    if configured:
        return Path(configured).expanduser().resolve()
    sibling = paths.REPO_ROOT.parent / "dbs-components" / "dist"
    local_build = paths.REPO_ROOT / "docs_components" / "dist"
    return sibling if sibling.is_dir() else local_build


def _job_store(app: Flask) -> JobStore:
    return JobStore(app.config["JOB_DB"])


def _process_identity(pid: Any) -> str | None:
    try:
        stat = Path(f"/proc/{int(pid)}/stat").read_text(encoding="ascii")
        fields = stat[stat.rfind(")") + 2:].split()
        if fields[0] == "Z":
            return None
        return fields[19]
    except (OSError, ValueError, IndexError, TypeError):
        return None


def _pid_matches(pid: Any, identity: str | None) -> bool:
    if not pid:
        return False
    if identity:
        return _process_identity(pid) == str(identity)
    return _pid_alive(pid)


def _process_group_id(pid: Any) -> int | None:
    try:
        return os.getpgid(int(pid))
    except (OSError, ValueError, TypeError, AttributeError):
        return None


def _manual_pipeline_processes(resource: dict) -> list[dict[str, Any]]:
    """Find wrapper/agent processes launched manually, including ones without our lock files."""
    proc_root = Path("/proc")
    if not proc_root.is_dir():
        return []
    provider = resource["provider"]
    resource_key = _resource_lock_key(resource).rstrip("/").lower()
    default_urls = {"openai": "https://api.openai.com/v1",
                    "einfracz": "https://llm.ai.e-infra.cz/v1",
                    "anthropic": "https://api.anthropic.com"}
    env_url_names = {"openai": "OPENAI_BASE_URL", "einfracz": "EINFRACZ_BASE_URL",
                     "anthropic": "ANTHROPIC_BASE_URL"}
    seen_groups: set[int] = set()
    found = []

    for proc in proc_root.glob("[0-9]*"):
        try:
            pid = int(proc.name)
            stat_text = (proc / "stat").read_text(encoding="ascii")
            stat_fields = stat_text[stat_text.rfind(")") + 2:].split()
            if not stat_fields or stat_fields[0] == "Z":
                continue
            pgid = int(stat_fields[2])
            raw_args = (proc / "cmdline").read_bytes().split(b"\0")
            args = [part.decode("utf-8", errors="replace") for part in raw_args if part]
            joined = " ".join(args)
            if not any(token in joined for token in (
                    "pharmacolib.pk.crosscheck",
                    "pharmacolib.pk.scholar_agent_set",
                    "pharmacolib.pk.scholar_agent ",
                    "scripts/runs/dg/run-group.sh", "scripts/runs/dg/xcheck-group.sh",
                    "scripts/agents/orchestrate.sh")):
                continue
            if pgid in seen_groups:
                continue
            env_items = (proc / "environ").read_bytes().split(b"\0")
            env = {}
            for item in env_items:
                if b"=" in item:
                    key, value = item.split(b"=", 1)
                    env[key.decode("utf-8", errors="ignore")] = value.decode(
                        "utf-8", errors="ignore")
        except (OSError, ValueError, PermissionError):
            continue

        def arg_value(flag: str) -> str | None:
            try:
                return args[args.index(flag) + 1]
            except (ValueError, IndexError):
                return None

        if provider == "ollama":
            endpoint = (arg_value("--ollama-url") or env.get("DG_OLLAMA_URL")
                        or env.get("OLLAMA_HOST") or "").rstrip("/").lower()
            if not endpoint or endpoint != resource_key:
                continue
        else:
            backend = env.get("DG_BACKEND") or arg_value("--backend") or ""
            if backend != provider:
                continue
            endpoint = (env.get(env_url_names[provider]) or default_urls[provider]).rstrip("/").lower()
            if endpoint != resource_key:
                continue

        kind = "cross-check" if "crosscheck" in joined or "xcheck-group.sh" in joined else "pipeline"
        target = arg_value("--source") or arg_value("--drug")
        if not target:
            for index, arg in enumerate(args[:-1]):
                if arg.endswith(("/run-group.sh", "/xcheck-group.sh", "/orchestrate.sh")):
                    target = args[index + 1]
                    break
        found.append({"kind": "manual-process", "label": f"manual {kind} {target or 'job'}",
                      "target": target, "status": "running", "pgid": pgid, "pid": pid})
        seen_groups.add(pgid)
    return found


def _lock_slug(key: str) -> str:
    return re.sub(r"[^A-Za-z0-9]", "_", key)


def _job_lock_live(repo: Path, drug_key: str) -> bool:
    owner_file = repo / "data/runs/.job-locks" / f"{_lock_slug('drug:' + drug_key)}.lock" / "owner"
    try:
        pid = int(owner_file.read_text(encoding="utf-8").splitlines()[0])
    except (OSError, ValueError, IndexError):
        return False
    return _pid_alive(pid)


def _resource_lock_key(resource: dict) -> str:
    return str(resource.get("lease_key") or resource.get("endpoint") or resource["provider"]).rstrip("/")


def _resource_lock_live(app: Flask, resource: dict) -> bool:
    return _resource_usage(app, resource)["slots_in_use"] > 0


def _resource_usage(app: Flask, resource: dict) -> dict[str, Any]:
    """Count live dashboard jobs, filesystem leases and legacy run records for a resource."""
    repo = Path(app.config["REPO_ROOT"])
    resource_key = _resource_lock_key(resource).rstrip("/")
    aliases = {resource_key, resource["provider"]}
    if resource_key.startswith(("http://", "https://")):
        aliases.add(resource_key + "/")  # older lock directories may include a trailing slash
    claims: list[dict[str, Any]] = []
    dashboard_pids: set[int] = set()
    dashboard_pgids: set[int] = set()
    dashboard_labels: set[str] = set()
    store = _job_store(app)
    for job in store.active():
        if job["status"] not in {"starting", "running", "stopping", "orphaned"}:
            continue
        try:
            spec = json.loads(job["spec_json"])
        except (ValueError, TypeError):
            continue
        job_resource = spec.get("resource") or {}
        key = str(job_resource.get("lease_key") or job_resource.get("endpoint") or
                  job_resource.get("id") or "").rstrip("/")
        if key != resource_key:
            continue
        for pid_value in (job.get("pid"), job.get("child_pid")):
            try:
                if pid_value and _pid_alive(pid_value):
                    dashboard_pids.add(int(pid_value))
                    pgid = _process_group_id(pid_value)
                    if pgid:
                        dashboard_pgids.add(pgid)
            except (TypeError, ValueError):
                pass
        for pgid_value in (job.get("pgid"), job.get("child_pid")):
            try:
                if pgid_value:
                    dashboard_pgids.add(int(pgid_value))
            except (TypeError, ValueError):
                pass
        dashboard_labels.add(str(job["target"]))
        claims.append({"kind": "dashboard", "label": str(job["target"]),
                       "job_kind": str(job["kind"]), "status": str(job["status"]),
                       "target": str(job["target"]), "_key": f"job:{job['id']}"})

    lock_root = repo / "data/runs/.hosts"
    seen_manual_pids: set[int] = set()
    seen_manual_pgids: set[int] = set()
    seen_labels: set[str] = set()
    seen_lock_paths: set[Path] = set()
    for alias in aliases:
        slug = _lock_slug(alias)
        slot_pattern = re.compile(rf"{re.escape(slug)}(?:_[2-9]|_[1-9][0-9]+)?\.lock$")
        try:
            candidates = [path for path in lock_root.iterdir()
                          if path.is_dir() and slot_pattern.fullmatch(path.name)]
        except OSError:
            candidates = []
        for lock_dir in candidates:
            if lock_dir in seen_lock_paths:
                continue
            seen_lock_paths.add(lock_dir)
            owner_file = lock_dir / "owner"
            try:
                lines = owner_file.read_text(encoding="utf-8").splitlines()
                pid = int(lines[0])
                description = lines[1] if len(lines) > 1 else "manual resource lease"
            except (OSError, ValueError, IndexError):
                continue
            pgid = _process_group_id(pid)
            if (not _pid_alive(pid) or pid in dashboard_pids or pid in seen_manual_pids
                    or (pgid and (pgid in dashboard_pgids or pgid in seen_manual_pgids))):
                continue
            seen_manual_pids.add(pid)
            if pgid:
                seen_manual_pgids.add(pgid)
            labels = re.findall(r"(?:dg|tg)-[A-Za-z0-9.+-]+", description)
            seen_labels.update(labels)
            target = next(iter(re.findall(r"(?:dg|tg)-[A-Za-z0-9.+-]+", description)), None)
            claims.append({"kind": "manual-lock", "label": description, "target": target,
                           "status": "claimed",
                           "_key": f"pgid:{pgid}" if pgid else f"pid:{pid}"})

    # Older standalone xcheck-group runs may not have a resource lease or a scholar run record.
    # Their log/PID sidecars still provide an authoritative live-process signal.
    for root in _log_roots(app):
        if not root.is_dir():
            continue
        try:
            xcheck_logs = list(root.glob("xcheck-dg-*.log"))
        except OSError:
            continue
        for log in xcheck_logs:
            try:
                pid = int(log.with_suffix(log.suffix + ".pid").read_text(encoding="utf-8").strip())
            except (OSError, ValueError):
                continue
            pgid = _process_group_id(pid)
            if (not _process_group_alive(pid) or pid in dashboard_pids or pid in seen_manual_pids
                    or (pgid and (pgid in dashboard_pgids or pgid in seen_manual_pgids))):
                continue
            try:
                with log.open("rb") as stream:
                    header = stream.read(8 * 1024).decode("utf-8", errors="replace")
            except OSError:
                header = ""
            text = (header + "\n" + _read_tail(log, max_bytes=16 * 1024, max_lines=220)).lower()
            provider = resource["provider"].lower()
            if provider != "ollama":
                matches = f"backend {provider}" in text
            else:
                endpoint = resource_key.lower()
                # A pinned/selected host is printed by xcheck-group.sh. Cloud Ollama keys are
                # never written to logs; matching uses only the public endpoint URL.
                matches = endpoint in text or (
                    "ollama.com" in endpoint and "ollama.com" in text)
            if not matches:
                continue
            seen_manual_pids.add(pid)
            if pgid:
                seen_manual_pgids.add(pgid)
            label = log.stem.removeprefix("xcheck-")
            seen_labels.add(label)
            claims.append({"kind": "manual-crosscheck", "label": f"{label} cross-check",
                           "target": label,
                           "status": "running", "_key": f"pgid:{pgid}" if pgid else f"pid:{pid}"})

    # Legacy/manual launches may predate filesystem leases. Their durable run record carries
    # the host/provider name while scholar_agent_set is alive.
    try:
        states = run_state.all_states(runs_dir=Path(app.config["RUNS_DIR"]),
                                      log_dir=Path(app.config["REPO_ROOT"]) / "logs",
                                      include_live_host=True)
    except Exception:
        states = {}
    for label, state in states.items():
        if state.get("status") != run_state.RUNNING:
            continue
        if str(state.get("host") or "").rstrip("/") not in aliases:
            continue
        if label in seen_labels or label in dashboard_labels:
            continue
        pid = state.get("pid")
        try:
            if pid and (int(pid) in dashboard_pids or int(pid) in seen_manual_pids):
                continue
        except (TypeError, ValueError):
            pass
        pgid = _process_group_id(pid)
        if pgid and (pgid in dashboard_pgids or pgid in seen_manual_pgids):
            continue
        if pgid:
            seen_manual_pgids.add(pgid)
        claims.append({"kind": "run-record", "label": label, "target": label,
                       "status": "running",
                       "_key": f"pgid:{pgid}" if pgid else f"run:{label}"})

    seen_manual_targets = set(seen_labels) | set(dashboard_labels)
    for claim in _manual_pipeline_processes(resource):
        pgid = claim.get("pgid")
        if (pgid in dashboard_pgids or pgid in seen_manual_pgids
                or (claim.get("target") and claim["target"] in seen_manual_targets)):
            continue
        if pgid:
            seen_manual_pgids.add(pgid)
        if claim.get("target"):
            seen_manual_targets.add(claim["target"])
        claims.append(claim | {"_key": f"pgid:{pgid}" if pgid else claim["label"]})

    unique = {}
    for claim in claims:
        unique[claim.get("_key") or f"{claim['kind']}:{claim['label']}"] = claim
    claims = [{key: claim[key] for key in ("kind", "label", "status", "target", "job_kind")
               if key in claim} for claim in unique.values()]
    return {"resource_id": resource["id"], "capacity": resource["capacity"],
            "slots_in_use": len(claims), "at_capacity": len(claims) >= resource["capacity"],
            "available_slots": max(0, resource["capacity"] - len(claims)),
            "claims": claims}


def _drug_directory(name: Any) -> Path:
    value = str(name or "").strip()
    if not re.fullmatch(r"[A-Za-z0-9][A-Za-z0-9 ._+()-]{0,99}", value):
        raise ValueError("Enter a drug name or slug using letters, digits, spaces, . _ + ( ) -")
    path = paths.find_drug_dir(value)
    if not path or not path.is_dir() or not path.name.startswith("drug_"):
        raise ValueError(f"No existing drug directory found for {value!r}")
    return Path(path)


def _group_registry(app: Flask) -> dict:
    """Merge ATC partition groups with separately maintained ad-hoc rerun groups."""
    groups = {}
    for registry_path, group_type in (
        (Path(app.config["REGISTRY_PATH"]), "atc"),
        (Path(app.config["RERUN_REGISTRY_PATH"]), "ad_hoc_rerun"),
    ):
        try:
            entries = yaml.safe_load(registry_path.read_text(encoding="utf-8")) or {}
        except (OSError, yaml.YAMLError):
            entries = {}
        if not isinstance(entries, dict):
            continue
        for label, entry in entries.items():
            if label in groups:
                continue  # drug_groups.py resolves the ATC partition before the rerun registry
            groups[label] = {**(entry or {}), "dashboard_group_type": group_type}
    return groups


def _job_spec(app: Flask, body: dict) -> dict:
    kind = body.get("kind")
    if kind not in {"group", "crosscheck", "drug", "paper"}:
        raise ValueError("Choose a group pipeline, group cross-check, single-drug or paper workflow")
    resource = get_resource(str(body.get("resource_id") or ""))
    spec: dict[str, Any] = {"kind": kind, "resource": resource, "xcheck": False}

    if kind in {"group", "crosscheck"}:
        label = str(body.get("target") or "")
        registry = _group_registry(app)
        entry = registry.get(label)
        if not label.startswith("dg-") or not isinstance(entry, dict):
            raise ValueError("Select a valid dg-* group from the registry")
        drug_keys = sorted(set(str(drug).removeprefix("drug_") for drug in
                               (entry.get("drugs") or [])))
        if not drug_keys:
            raise ValueError(f"Group {label} has no registered drugs")
        if kind == "crosscheck":
            domains = body.get("domains") or ["pd"]
            if not isinstance(domains, list) or not domains \
                    or any(domain not in {"pk", "pd", "pgx"} for domain in domains):
                raise ValueError("Cross-check domains must be selected from popPK, PD and PGx")
            domains = list(dict.fromkeys(domains))
            run_file = Path(app.config["RUNS_DIR"]) / f"{label}.json"
            try:
                run_record = json.loads(run_file.read_text(encoding="utf-8"))
                primary_model = str(run_record.get("model") or "")
            except (OSError, ValueError):
                primary_model = ""
            if not primary_model:
                raise ValueError(f"No primary model is recorded for {label}; run the group pipeline first")
            spec.update(target=label, target_key=label, drug_keys=drug_keys,
                        domains=domains, primary_model=primary_model)
        else:
            spec.update(target=label, target_key=label, drug_keys=drug_keys)
    else:
        directory = _drug_directory(body.get("target"))
        drug_key = paths.entity_name(directory)
        spec.update(target=drug_key, target_key=drug_key, drug_keys=[drug_key],
                    xcheck=body.get("xcheck", False) in (True, "true", "1", "on"))
    # Capacity is enforced by the dispatcher: old parallel-override clients cannot bypass it.
    spec["allow_parallel"] = False
    spec["allow_pool"] = body.get("allow_pool", True) is True
    spec["preferred_resource"] = dict(resource)
    return spec


def _job_ready(app: Flask, spec: dict) -> str | None:
    """Recheck manual writers at dispatch, not at enqueue. Queued jobs hold no drug locks."""
    repo = Path(app.config["REPO_ROOT"])
    for drug in spec.get("drug_keys", []):
        if _job_lock_live(repo, drug):
            return f"Waiting for the active workflow on {drug}"
    if spec["kind"] in {"group", "crosscheck"}:
        label = spec["target"]
        state = run_state.state(label, runs_dir=Path(app.config["RUNS_DIR"]), log_dir=repo / "logs")
        if state.get("status") == run_state.RUNNING:
            return f"Waiting for the active group pipeline on {label}"
        xstatus, _, _ = _log_status(_group_log(app, "xcheck", label))
        if xstatus == "running":
            return f"Waiting for the active cross-check on {label}"
        if spec["kind"] == "crosscheck":
            # A prior queued group run may have changed the primary while this job waited.
            try:
                record = json.loads((Path(app.config["RUNS_DIR"]) / f"{label}.json").read_text())
                if not record.get("model"):
                    return "Waiting for a recorded primary model"
                spec["primary_model"] = str(record["model"])
            except (OSError, ValueError):
                return "Waiting for a recorded primary model"
    return None


def _safe_job(job: dict) -> dict:
    spec = json.loads(job["spec_json"])
    public = {key: job.get(key) for key in (
        "id", "kind", "target", "resource_id", "resource_name", "provider", "model",
        "status", "created_at", "started_at", "finished_at", "exit_code", "message",
    )} | {"domains": spec.get("domains", []), "log_name": Path(job["log_path"]).name,
          "preferred_resource_name": (spec.get("preferred_resource") or spec["resource"])["name"],
          "preferred_resource_id": (spec.get("preferred_resource") or spec["resource"])["id"],
          "allow_pool": pooled(spec), "upload_name": spec.get("upload_name")}
    if job.get("status") in {"running", "stopping", "orphaned", "interrupted"}:
        text = _read_tail(Path(job["log_path"]))
        progress = _last_progress(text)
        stage_matches = list(_STAGE.finditer(text))
        orchestration_stages = list(_ORCHESTRATE_STAGE.finditer(text))
        if spec.get("kind") == "crosscheck":
            stage = "cross-check" if job.get("status") == "running" else "cross-check (interrupted)"
        elif orchestration_stages:
            stage = orchestration_stages[-1].group(1).lower()
        elif stage_matches:
            stage = stage_matches[-1].group(1).lower()
        else:
            stage = "scholar" if job.get("kind") == "group" else None
        public.update({"current_drug": (progress or {}).get("drug") or
                       (job["target"] if job.get("kind") in {"drug", "paper"} else None),
                       "current_index": (progress or {}).get("index"),
                       "current_total": (progress or {}).get("total"), "stage": stage})
    else:
        public.update({"current_drug": None, "current_index": None,
                       "current_total": None, "stage": None})
    return public


def _reconcile_jobs(app: Flask) -> list[dict]:
    store = _job_store(app)
    rows = store.active()
    for job in rows:
        if job["status"] not in ("starting", "running", "stopping", "orphaned"):
            continue
        if job["status"] == "starting" and not job.get("pid"):
            try:
                age = (datetime.now(timezone.utc) - datetime.fromisoformat(
                    job.get("started_at") or job["created_at"])).total_seconds()
            except (ValueError, TypeError):
                age = 60
            if age < 30:
                continue
        worker_alive = _pid_matches(job.get("pid"), job.get("proc_start"))
        child_alive = _pid_matches(job.get("child_pid"), job.get("child_start"))
        if worker_alive:
            continue
        if child_alive:
            if job["status"] != "orphaned":
                store.update(job["id"], status="orphaned",
                             message="Supervisor ended; pipeline process is still alive")
            continue
        status = "interrupted" if job.get("started_at") or job.get("pid") else "failed"
        store.update(job["id"], status=status, finished_at=now(),
                     message=job.get("message") or "Dashboard worker is no longer running")
    visible = {job["id"]: job for job in store.list()}
    # A long queue must not disappear behind the bounded terminal-history window.
    visible.update({job["id"]: job for job in store.active() + store.queued()})
    return [_safe_job(job) for job in visible.values()]


def _manual_job_rows(app: Flask) -> list[dict[str, Any]]:
    """Expose active manual wrapper/resource claims in the same job table as dashboard jobs."""
    try:
        resources = list_resources()
    except ResourceConfigError:
        return []
    rows: dict[str, dict[str, Any]] = {}
    for resource in resources:
        usage = _resource_usage(app, resource)
        for claim in usage["claims"]:
            if claim.get("kind") == "dashboard":
                continue
            label = str(claim.get("label") or "manual job")
            target = str(claim.get("target") or "")
            if not target:
                group = re.search(r"(?:dg|tg)-[A-Za-z0-9.+-]+", label)
                drug = re.search(r"single-drug workflow ([A-Za-z0-9_.+-]+)", label)
                target = group.group(0) if group else (drug.group(1) if drug else label)
            kind_name = str(claim.get("kind") or "")
            if "cross-check" in label.lower() or "crosscheck" in kind_name:
                kind = "crosscheck"
                log = _group_log(app, "xcheck", target) if target.startswith("dg-") else None
            elif target.startswith("dg-"):
                kind = "group"
                log = _group_log(app, "scholar", target)
            else:
                kind = "drug"
                log = _find_log(app, f"scholar-{target}.log")
            stable = f"manual:{_resource_lock_key(resource)}:{kind}:{target}"
            job_id = "manual-" + hashlib.sha1(stable.encode()).hexdigest()[:12]
            modified = None
            if log:
                try:
                    modified = datetime.fromtimestamp(log.stat().st_mtime,
                                                      tz=timezone.utc).isoformat()
                except OSError:
                    pass
            progress = _last_progress(_read_tail(log)) if log else None
            stage = "cross-check" if kind == "crosscheck" else "scholar"
            if kind == "group" and log:
                stage_matches = list(_STAGE.finditer(_read_tail(log)))
                if stage_matches:
                    stage = stage_matches[-1].group(1).lower()
            rows[job_id] = {
                "id": job_id, "source": "manual", "kind": kind, "target": target,
                "resource_id": resource["id"], "resource_name": resource["name"],
                "provider": resource["provider"], "model": resource["model"],
                "status": claim.get("status") or "running", "created_at": modified,
                "started_at": modified, "finished_at": None, "exit_code": None,
                "message": label if label != target else None,
                "domains": [], "log_name": log.name if log else None,
                "current_drug": (progress or {}).get("drug"), "stage": stage,
                "current_index": (progress or {}).get("index"),
                "current_total": (progress or {}).get("total"),
            }
    return list(rows.values())


def _launch_job(app: Flask, spec: dict) -> dict:
    store = _job_store(app)
    log_dir = Path(app.config["JOB_LOG_DIR"])
    log_dir.mkdir(parents=True, exist_ok=True, mode=0o700)
    import uuid
    job_id = uuid.uuid4()
    log_path = log_dir / f"dashboard-job-{job_id}.log"
    log_path.write_text(f"[dashboard] queued {spec['kind']} {spec['target']}; "
                        f"preferred resource={spec['resource']['id']}\n", encoding="utf-8")
    job = store.create(spec, log_path, queued=True)
    app.extensions["dashboard_dispatcher"].wake()
    return _safe_job(job)


def _spawn_job(app: Flask, job: dict) -> None:
    store = _job_store(app)
    log_path = Path(job["log_path"])
    worker_env = dict(os.environ)
    worker_env["PHARMACOLIB_DASHBOARD_DB"] = str(Path(app.config["JOB_DB"]))
    worker_env["PYTHONUNBUFFERED"] = "1"
    try:
        with log_path.open("a", encoding="utf-8") as log:
            proc = subprocess.Popen(
                [sys.executable, "-m", "pharmacolib.dashboard.worker", "--job-id", job["id"]],
                cwd=app.config["REPO_ROOT"], env=worker_env, stdin=subprocess.DEVNULL,
                stdout=log, stderr=subprocess.STDOUT, start_new_session=True, close_fds=True,
            )
        store.update(job["id"], pid=proc.pid, pgid=proc.pid,
                     proc_start=_process_identity(proc.pid))
    except Exception as exc:
        store.update(job["id"], status="failed", finished_at=now(),
                     message=f"Could not start dashboard worker: {type(exc).__name__}: {exc}")
        raise


# ── Paper scan page (/scan) ─────────────────────────────────────────────────────────────
_SCAN_SOURCES = ("pdf", "link", "text")
_MAX_TEXT_BYTES = 2 * 1024 * 1024
_IDENTIFIER = re.compile(r"\d{4,9}|10\.\d{4,9}/[^\s;|&$`<>\\]{1,200}")
_MODEL_NAME = re.compile(r"[A-Za-z0-9][A-Za-z0-9._:/-]{0,99}")
_CATALOG_CACHE: dict[str, tuple[float, list[str]]] = {}
_DRUG_CACHE: dict[str, tuple[float, list[str]]] = {}


def _scan_resource(resource: dict) -> bool:
    """The paper scan runs on e-INFRA CZ or Ollama Cloud only."""
    from urllib.parse import urlsplit
    host = (urlsplit(resource.get("endpoint") or "").hostname or "").lower()
    return resource["provider"] == "einfracz" or (
        resource["provider"] == "ollama" and host.endswith("ollama.com"))


def _model_catalog(resource: dict) -> list[str]:
    """Model ids the endpoint offers (e-INFRA /models, Ollama /api/tags), cached 10 minutes.
    Returns [] when the catalog cannot be read; no response text is kept (it may echo keys)."""
    import time
    import requests
    from pharmacolib.dashboard.resources import _read_key_file
    key = f"{resource['id']}|{resource.get('endpoint')}"
    hit = _CATALOG_CACHE.get(key)
    if hit and time.monotonic() - hit[0] < 600:
        return hit[1]
    endpoint = (resource.get("endpoint") or "").rstrip("/")
    provider = resource["provider"]
    variable = resource.get("credential_env") or ("EINFRACZ_API_KEY" if provider == "einfracz"
                                                   else "OLLAMA_API_KEY")
    secret = os.environ.get(variable, "").strip() or _read_key_file(provider, variable)
    headers = {"Authorization": f"Bearer {secret}"} if secret else {}
    url = endpoint + ("/models" if provider == "einfracz" else "/api/tags")
    models: list[str] = []
    try:
        response = requests.get(url, headers=headers, timeout=8)
        response.raise_for_status()
        entries = response.json().get("data" if provider == "einfracz" else "models") or []
        models = sorted({str(e.get("id") or e.get("name") or e.get("model"))
                         for e in entries if isinstance(e, dict)
                         and (e.get("id") or e.get("name") or e.get("model"))})
    except Exception:
        models = []
    if models:
        _CATALOG_CACHE[key] = (time.monotonic(), models)
    return models


def _drug_names() -> list[str]:
    """Every drug folder's entity name (ATC and non-ATC), cached 10 minutes."""
    import time
    hit = _DRUG_CACHE.get("all")
    if hit and time.monotonic() - hit[0] < 600:
        return hit[1]
    names = sorted({paths.entity_name(d) for d in paths.iter_drug_dirs()})
    _DRUG_CACHE["all"] = (time.monotonic(), names)
    return names


def _scan_spec(app: Flask, form, files) -> dict:
    """Validate the scan form and save its input under UPLOAD_DIR; return a 'paper' job spec."""
    import uuid
    source = form.get("source", "")
    if source not in _SCAN_SOURCES:
        raise ValueError("Choose a source: PDF upload, link or pasted text")
    identifier = form.get("identifier", "").strip()
    if identifier and not _IDENTIFIER.fullmatch(identifier):
        raise ValueError("Identifier must be a PMID (digits) or a DOI (10.xxxx/…)")
    record_name = form.get("record_name", "").strip()
    if record_name and not re.fullmatch(r"[A-Za-z][A-Za-z0-9_-]{1,59}", record_name):
        raise ValueError("Record name: letters, digits, _ or -, starting with a letter (e.g. Smith_2024)")
    resource = get_resource(str(form.get("resource_id") or ""))
    if not _scan_resource(resource):
        raise ValueError("The paper scan runs on e-INFRA CZ or Ollama Cloud")
    model = form.get("model", "").strip() or resource["model"]
    if not _MODEL_NAME.fullmatch(model):
        raise ValueError("Invalid model name")
    catalog = _model_catalog(resource)
    if catalog and model not in catalog:
        raise ValueError(f"{resource['name']} does not offer the model {model!r}")
    spec = _job_spec(app, {"kind": "paper", "target": form.get("drug", ""),
                           "resource_id": resource["id"], "xcheck": False, "allow_pool": False})
    chosen = dict(spec["resource"], model=model)
    spec.update(resource=chosen, preferred_resource=dict(chosen), allow_pool=False,
                source=source, identifier=identifier, record_name=record_name)
    upload_dir = Path(app.config["UPLOAD_DIR"])
    upload_dir.mkdir(parents=True, exist_ok=True, mode=0o700)
    if source == "pdf":
        upload = files.get("file")
        if upload is None or not upload.filename:
            raise ValueError("Choose a PDF file to upload")
        head = upload.stream.read(5)
        upload.stream.seek(0)
        if head != b"%PDF-":
            raise ValueError("The uploaded file is not a PDF")
        dest = upload_dir / f"{uuid.uuid4()}.pdf"
        upload.save(dest)
        spec.update(upload_path=str(dest), upload_name=re.sub(
            r"[^A-Za-z0-9 ._()+-]+", "_", Path(upload.filename).name)[:120])
    elif source == "link":
        link = form.get("link", "").strip()
        if not link or len(link) > 2000 or not (
                link.lower().startswith(("http://", "https://")) or _IDENTIFIER.fullmatch(link)):
            raise ValueError("Give an http(s) link, a DOI or a PMID")
        if any(ch in link for ch in "\n\r\x00 "):
            raise ValueError("The link must not contain spaces or line breaks")
        spec.update(link=link, upload_name=link[:120])
    else:
        text = form.get("text", "")
        if len(text.encode("utf-8")) > _MAX_TEXT_BYTES:
            raise ValueError("The pasted text is larger than 2 MB")
        if len(text.strip()) < 200:
            raise ValueError("Paste at least 200 characters of the abstract or full text")
        kind = form.get("text_kind", "fulltext")
        if kind not in {"abstract", "fulltext"}:
            raise ValueError("Say whether the text is the abstract or the full text")
        dest = upload_dir / f"{uuid.uuid4()}.txt"
        dest.write_text(text, encoding="utf-8")
        os.chmod(dest, 0o600)
        spec.update(text_path=str(dest), text_kind=kind,
                    upload_name=f"pasted {kind} ({len(text):,} characters)")
    if spec.get("upload_path"):
        os.chmod(spec["upload_path"], 0o600)
    return spec


def _paper_pages(docs_dir: Path, drug: str, stem: str) -> dict:
    """The generated docs pages of one drug-paper: the drug page and every record page built
    from that paper (popPK/PD `Drug_AuthorYear…`, PGx `pgx_{stem}_…`), as Docsify links."""
    folder = docs_dir / "drugs" / f"drug_{drug}"
    if not folder.is_dir():
        return {"drug_url": None, "pages": []}
    compact = re.sub(r"[^A-Za-z0-9]", "", stem).lower()
    pages = []
    for md in sorted(folder.glob("*.md")):
        name = md.stem
        if name == "README":
            continue
        flat = re.sub(r"[^A-Za-z0-9]", "", name).lower()
        if f"_{stem}_" in f"_{name}_" or (compact and compact in flat):
            kind = ("PGx" if name.startswith("pgx_") else "PD" if "_PD_" in name or name.startswith("pd_")
                    else "popPK")
            pages.append({"name": name, "kind": kind,
                          "url": f"/published/#/drugs/drug_{drug}/{name}"})
    return {"drug_url": f"/published/#/drugs/drug_{drug}/", "pages": pages}


_STEM_LINE = re.compile(r"^STEM=(\S+)", re.MULTILINE)
_IMPORT_LINE = re.compile(r"^\[import_manual\][^\n]*", re.MULTILINE)



# ── periodic e-INFRA benchmark (scripts/eval/benchmark-periodic.sh) ─────────────────────
_BENCH_LOG = "ddd-benchmark-periodic.log"
_BENCH_MAX_SLOTS = 4


def _bench_running(app: Flask) -> dict[str, Any] | None:
    """The live periodic benchmark from its run_logged pid file, with the summary lines its
    log printed so far; None when none runs."""
    log = Path(app.config["REPO_ROOT"]) / "logs" / _BENCH_LOG
    try:
        pid = int((log.parent / (log.name + ".pid")).read_text().strip())
        os.kill(pid, 0)
    except (OSError, ValueError):
        return None
    try:
        text = log.read_bytes()[-_MAX_TAIL_BYTES:].decode("utf-8", "replace")
    except OSError:
        text = ""
    block = text.rsplit("\n===== ", 1)[-1]
    lines = [ln for ln in block.splitlines() if "[bench-periodic]" in ln][-40:]
    return {"pid": pid, "log": _BENCH_LOG, "lines": lines}


def _bench_payload(app: Flask) -> dict[str, Any]:
    from pharmacolib.evaluation import periodic as bp
    hist = bp.load_history(Path(app.config["BENCH_HISTORY"]))
    try:
        models = bp.load_models(Path(app.config["BENCH_MODELS"]))
    except Exception:
        models = []
    series = {f"{v}:{d}": {f: bp.series(hist, variant=v, domain=d, field=f)
                           for f in ("f1", "precision", "recall", "accuracy",
                                     "elapsed_s", "tok_in", "tok_out")}
              for v in bp.VARIANTS for d in bp.DOMAIN_ORDER}
    return {"models": models, "latest": bp.latest(hist), "runs": bp.runs(hist),
            "series": series, "noise_f1": bp.NOISE_F1, "running": _bench_running(app),
            "max_slots": _BENCH_MAX_SLOTS}


def _bench_start(app: Flask, body: dict[str, Any]) -> tuple[dict[str, Any], int]:
    from pharmacolib.evaluation import periodic as bp
    if _bench_running(app):
        return {"error": "a periodic benchmark is already running"}, 409
    try:
        slots = int(body.get("slots", 1))
    except (TypeError, ValueError):
        slots = 0
    if not 1 <= slots <= _BENCH_MAX_SLOTS:
        return {"error": f"slots must be 1..{_BENCH_MAX_SLOTS}"}, 400
    known = [m["model"] for m in bp.load_models(Path(app.config["BENCH_MODELS"]))]
    chosen = body.get("models") or []
    if not isinstance(chosen, list) or any(m not in known for m in chosen):
        return {"error": "unknown model"}, 400
    keep = body.get("keep") or "none"
    if keep not in ("none", "regressed", "all"):
        return {"error": "keep must be none, regressed or all"}, 400
    script = Path(app.config["REPO_ROOT"]) / "scripts" / "runs" / "ddd" / "benchmark-periodic.sh"
    cmd = ["bash", str(script), "--slots", str(slots), "--keep", keep]
    if chosen and len(chosen) < len(known):
        cmd += ["--models", ",".join(chosen)]
    env = {**os.environ, "RUN_LOGGED_FOLLOW": "0"}
    env.pop("RUN_LOGGED_CHILD", None)
    subprocess.Popen(cmd, cwd=str(app.config["REPO_ROOT"]), env=env, start_new_session=True,
                     stdin=subprocess.DEVNULL, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
    return {"started": True, "command": " ".join(cmd[1:])}, 202


def create_app(config: dict[str, Any] | None = None) -> Flask:
    """Create the Flask application; path settings are injectable for tests/deployments."""
    repo = paths.REPO_ROOT.resolve()
    app = Flask(__name__, template_folder="templates", static_folder="static")
    app.config.update(
        REPO_ROOT=repo,
        RUNS_DIR=repo / "data" / "runs",
        REGISTRY_PATH=repo / "data" / "inputs" / "drug_groups.yaml",
        RERUN_REGISTRY_PATH=repo / "data" / "inputs" / "drug_groups_rerun.yaml",
        DOCS_DIR=paths.docs_dir().resolve(),
        KB_ROOT=paths.kb_root().resolve(),
        COMPONENTS_DIR=_component_dist(),
        JOB_DB=default_db_path(),
        JOB_LOG_DIR=default_log_dir(),
        UPLOAD_DIR=default_db_path().parent / "uploads",
        MAX_CONTENT_LENGTH=_MAX_UPLOAD_BYTES,
        LOG_DIRS=None,
        DASHBOARD_TOKEN="",
        QUEUE_INTERVAL=float(os.environ.get("PHARMACOLIB_DASHBOARD_QUEUE_INTERVAL", "60")),
        BENCH_HISTORY=repo / "data" / "benchmarks" / "history.jsonl",
        BENCH_MODELS=repo / "data" / "inputs" / "einfracz_models.yaml",
    )
    if config:
        app.config.update(config)
    for key in ("REPO_ROOT", "RUNS_DIR", "REGISTRY_PATH", "RERUN_REGISTRY_PATH",
                "DOCS_DIR", "KB_ROOT", "COMPONENTS_DIR",
                "JOB_DB", "JOB_LOG_DIR", "UPLOAD_DIR"):
        app.config[key] = Path(app.config[key]).expanduser().resolve()
    dispatcher = Dispatcher(
        _job_store(app), usage=lambda resource: _resource_usage(app, resource),
        ready=lambda spec: _job_ready(app, spec), launch=lambda job: _spawn_job(app, job),
        reconcile=lambda: _reconcile_jobs(app), logger=app.logger,
        interval=max(1, app.config["QUEUE_INTERVAL"]),
    )
    app.extensions["dashboard_dispatcher"] = dispatcher
    if app.config.get("QUEUE_ENABLED", not app.testing):
        dispatcher.start()
    if app.config.get("KB_XCHECK_ENABLED", not app.testing):
        start_kb_xcheck_thread(app)

    @app.before_request
    def require_shared_access_token():
        token = app.config.get("DASHBOARD_TOKEN") or ""
        if not token:
            return None
        auth = request.authorization
        supplied = auth.password if auth else ""
        if hmac.compare_digest(str(supplied), str(token)):
            return None
        return Response("Authentication required", 401,
                        {"WWW-Authenticate": 'Basic realm="Pharmacolibrary dashboard"'})

    @app.get("/")
    def home():
        return render_template("dashboard.html")

    @app.get("/api/groups")
    def api_groups():
        return jsonify({"groups": _group_rows(app), "generated_at": datetime.now(
            timezone.utc).isoformat()})

    @app.get("/api/logs")
    def api_logs():
        return jsonify({"logs": _discover_logs(app)})

    @app.get("/api/resources")
    def api_resources():
        try:
            resources = list_resources()
        except ResourceConfigError as exc:
            return jsonify({"error": str(exc), "resources": []}), 503
        fields = ("id", "name", "provider", "endpoint", "model", "vision_model",
                  "xcheck_model", "enabled", "credentials_ready", "credential_note",
                  "credential_warning", "in_run_xcheck", "no_xcheck", "external", "capacity")
        rows = []
        for resource in resources:
            row = {key: resource.get(key) for key in fields}
            row.update(_resource_usage(app, resource))
            health = dispatcher.health.status(resource)
            row.update(available=health["available"], health_state=health["state"],
                       availability_note=health["note"],
                       pool_eligible=bool(pool_endpoint(resource) and (
                           model_family(resource["model"]) or model_family(resource.get("xcheck_model", "")))))
            if not health["available"]:
                row["available_slots"] = 0
            rows.append(row)
        return jsonify({"resources": rows})

    @app.get("/api/jobs")
    def api_jobs():
        dashboard_jobs = _reconcile_jobs(app)
        manual_jobs = _manual_job_rows(app)
        jobs = dashboard_jobs + manual_jobs
        jobs.sort(key=lambda job: job.get("started_at") or job.get("created_at") or "",
                  reverse=True)
        positions = {job["id"]: index for index, job in enumerate(_job_store(app).queued(), 1)}
        for job in jobs:
            job["queue_position"] = positions.get(job["id"])
        return jsonify({"jobs": jobs, "generated_at": now(), "queue_interval": dispatcher.interval})

    @app.post("/api/jobs")
    def api_start_job():
        if not request.is_json:
            return jsonify({"error": "Send a JSON job specification"}), 415
        body = request.get_json(silent=True)
        if not isinstance(body, dict):
            return jsonify({"error": "Invalid job specification"}), 400
        try:
            spec = _job_spec(app, body)
            job = _launch_job(app, spec)
        except ActiveJobConflict as exc:
            return jsonify({"error": str(exc)}), 409
        except (ResourceConfigError, ValueError) as exc:
            return jsonify({"error": str(exc)}), 400
        except Exception as exc:
            app.logger.exception("could not launch dashboard job")
            return jsonify({"error": f"Could not launch job: {type(exc).__name__}: {exc}"}), 500
        return jsonify({"job": job}), 201

    @app.get("/benchmarks")
    def benchmarks_page():
        return render_template("benchmarks.html")

    @app.get("/api/benchmarks")
    def benchmarks_api():
        return jsonify(_bench_payload(app))

    @app.post("/api/benchmarks/run")
    def benchmarks_run():
        payload, code = _bench_start(app, request.get_json(silent=True) or {})
        return jsonify(payload), code

    @app.get("/scan")
    def scan_page():
        return render_template("scan.html")

    @app.get("/api/drugs")
    def api_drugs():
        query = re.sub(r"[^a-z0-9]+", "_", request.args.get("q", "").lower()).strip("_")
        if len(query) < 2:
            return jsonify({"drugs": []})
        names = _drug_names()
        starts = [n for n in names if n.startswith(query)]
        inside = [n for n in names if query in n and not n.startswith(query)]
        return jsonify({"drugs": (starts + inside)[:25]})

    @app.get("/api/scan/resources")
    def api_scan_resources():
        try:
            resources = [r for r in list_resources() if _scan_resource(r)]
        except ResourceConfigError as exc:
            return jsonify({"error": str(exc), "resources": []}), 503
        rows = []
        for resource in resources:
            usage = _resource_usage(app, resource)
            ready = bool(resource["enabled"] and resource["credentials_ready"])
            rows.append({
                "id": resource["id"], "name": resource["name"], "provider": resource["provider"],
                "default_model": resource["model"], "vision_model": resource["vision_model"],
                "capacity": resource["capacity"], "slots_in_use": usage["slots_in_use"],
                "available_slots": usage["available_slots"], "ready": ready,
                "note": None if ready else (resource.get("credential_note") or "Disabled"),
                "models": _model_catalog(resource) if ready else [],
                "external": resource.get("external", True)})
        return jsonify({"resources": rows})

    @app.get("/api/scan/history")
    def api_scan_history():
        """Finished single drug-paper jobs with links to the paper's generated docs pages."""
        rows = []
        for job in _job_store(app).list(250):
            if job["kind"] != "paper" or job["status"] not in ("succeeded", "failed", "interrupted"):
                continue
            text = _read_tail(Path(job["log_path"]))
            stems = _STEM_LINE.findall(text)
            imported = _IMPORT_LINE.findall(text)
            stem = stems[-1] if stems else None
            links = _paper_pages(Path(app.config["DOCS_DIR"]), job["target"], stem) if stem \
                else {"drug_url": None, "pages": []}
            spec = json.loads(job["spec_json"])
            rows.append({"id": job["id"], "drug": job["target"], "stem": stem,
                         "source": spec.get("source", "pdf"), "input": spec.get("upload_name"),
                         "status": job["status"], "finished_at": job["finished_at"],
                         "model": job["model"], "resource_name": job["resource_name"],
                         "import_note": imported[-1].split(": ", 1)[-1] if imported else None,
                         **links})
        return jsonify({"jobs": rows})

    @app.post("/api/scan")
    def api_scan():
        """Queue the single-paper workflow for a named drug from a PDF upload, a link or
        pasted text (multipart form: drug, source=pdf|link|text, file | link | text +
        text_kind, optional identifier, resource_id, model)."""
        try:
            spec = _scan_spec(app, request.form, request.files)
            job = _launch_job(app, spec)
        except ActiveJobConflict as exc:
            return jsonify({"error": str(exc)}), 409
        except (ResourceConfigError, ValueError) as exc:
            return jsonify({"error": str(exc)}), 400
        except Exception as exc:
            app.logger.exception("could not queue paper scan")
            return jsonify({"error": f"Could not queue job: {type(exc).__name__}: {exc}"}), 500
        return jsonify({"job": job}), 201

    @app.post("/api/jobs/paper")
    def api_paper_job():
        """Queue the workflow for ONE uploaded PDF of a named drug (multipart form: file, drug,
        resource_id, allow_pool, xcheck, optional identifier = DOI or PMID). The PDF is kept under UPLOAD_DIR until the job runs
        orchestrate.sh --import-pdf, which files it in the drug's papers/ and runs the scholar
        on that paper alone (PK, PD and PGx), then engineer, reviewer and docs."""
        upload = request.files.get("file")
        if upload is None or not upload.filename:
            return jsonify({"error": "Choose a PDF file to upload"}), 400
        head = upload.stream.read(5)
        upload.stream.seek(0)
        if head != b"%PDF-":
            return jsonify({"error": "The uploaded file is not a PDF"}), 400
        identifier = request.form.get("identifier", "").strip()
        if identifier and not re.fullmatch(r"\d{4,9}|10\.\d{4,9}/[^\s;|&$`<>\\]{1,200}", identifier):
            return jsonify({"error": "Identifier must be a PMID (digits) or a DOI (10.xxxx/…)"}), 400
        body = {"kind": "paper", "target": request.form.get("drug", ""),
                "resource_id": request.form.get("resource_id", ""),
                "xcheck": request.form.get("xcheck", "false"),
                "allow_pool": request.form.get("allow_pool", "true") != "false"}
        try:
            spec = _job_spec(app, body)
            upload_dir = Path(app.config["UPLOAD_DIR"])
            upload_dir.mkdir(parents=True, exist_ok=True, mode=0o700)
            import uuid
            dest = upload_dir / f"{uuid.uuid4()}.pdf"
            upload.save(dest)
            os.chmod(dest, 0o600)
            name = re.sub(r"[^A-Za-z0-9 ._()+-]+", "_", Path(upload.filename).name)[:120]
            spec.update(upload_path=str(dest), upload_name=name, identifier=identifier)
            job = _launch_job(app, spec)
        except ActiveJobConflict as exc:
            return jsonify({"error": str(exc)}), 409
        except (ResourceConfigError, ValueError) as exc:
            return jsonify({"error": str(exc)}), 400
        except Exception as exc:
            app.logger.exception("could not queue paper job")
            return jsonify({"error": f"Could not queue job: {type(exc).__name__}: {exc}"}), 500
        return jsonify({"job": job}), 201

    @app.errorhandler(413)
    def upload_too_large(_exc):
        return jsonify({"error": f"The PDF is larger than {_MAX_UPLOAD_BYTES // (1024 * 1024)} MB"}), 413

    @app.post("/api/jobs/<job_id>/stop")
    def api_stop_job(job_id: str):
        store = _job_store(app)
        job = store.get(job_id)
        if job is None:
            abort(404)
        job = store.request_stop(job_id)
        if job is None:
            job = store.get(job_id)
            if job is None:
                abort(404)
            return jsonify({"error": f"Job is already {job['status']}"}), 409
        if job["status"] == "cancelled":
            dispatcher.wake()
            return jsonify({"job": _safe_job(job)}), 202
        if _pid_matches(job.get("pid"), job.get("proc_start")):
            try:
                os.kill(int(job["pid"]), signal.SIGTERM)
            except ProcessLookupError:
                pass
        elif _pid_matches(job.get("child_pid"), job.get("child_start")):
            try:
                os.killpg(int(job["child_pid"]), signal.SIGTERM)
            except ProcessLookupError:
                pass
        else:
            store.update(job_id, status="interrupted", finished_at=now(),
                         message="Process was not running when stop was requested")
        return jsonify({"job": _safe_job(store.get(job_id) or job)}), 202

    @app.get("/api/jobs/<job_id>/log")
    def api_job_log(job_id: str):
        job = _job_store(app).get(job_id)
        if job is None:
            abort(404)
        path = Path(job["log_path"])
        if not path.is_file():
            abort(404)
        modified = datetime.fromtimestamp(path.stat().st_mtime, tz=timezone.utc).isoformat()
        return jsonify({"name": path.name, "tail": _read_tail(path), "modified": modified,
                        "status": job["status"]})

    @app.get("/api/logs/<name>")
    def api_log_tail(name: str):
        path = _find_log(app, name)
        if path is None:
            abort(404)
        try:
            modified = datetime.fromtimestamp(path.stat().st_mtime, tz=timezone.utc).isoformat()
        except OSError:
            abort(404)
        return jsonify({"name": name, "tail": _read_tail(path), "modified": modified,
                        "status": next((row["status"] for row in _discover_logs(app, limit=1000)
                                        if row["name"] == name), "saved")})

    @app.get("/ledger")
    def ledger_page():
        docs_dir = Path(app.config["DOCS_DIR"])
        overview = docs_dir / "ledger" / "README.md"
        if not (docs_dir / "index.html").is_file() or not overview.is_file():
            return render_template("ledger_error.html",
                                   error=f"Generated ledger not found under {docs_dir} "
                                         "(expected ledger/README.md). Build the docs "
                                         "site first."), 503
        # Reuse the generated Docsify ledger as-is: it is sharded under ledger/
        # (one page per curated panel and run group). Rendering it from the live KB on every
        # dashboard visit can be very expensive for the full corpus and would refresh the
        # pipeline's cache as a side effect.
        return redirect("/published/#/ledger/")

    @app.get("/published/")
    @app.get("/published/<path:filename>")
    def published_site(filename: str = "index.html"):
        """Serve the generated docs output read-only; the dashboard never edits it."""
        site = Path(app.config["DOCS_DIR"])
        if filename == "index.html":
            index = site / "index.html"
            if not index.is_file():
                abort(404)
            source = index.read_text(encoding="utf-8", errors="replace")
            source = source.replace("window.$docsify = {", "window.$docsify = {\n      basePath: '/published/',", 1)
            source = source.replace("': '/_sidebar.md'", "': '/published/_sidebar.md'")
            source = source.replace("': '/_navbar.md'", "': '/published/_navbar.md'")
            return Response(source, mimetype="text/html")
        if filename == "_sidebar.md":
            source = site / filename
            if not source.is_file():
                abort(404)
            text = source.read_text(encoding="utf-8", errors="replace")
            # Generated sidebar entries use root-relative Docsify routes; make them routes in
            # the docs iframe/site mount, not paths on the dashboard server.
            text = text.replace("](/", "](#/")
            return Response(text, mimetype="text/markdown; charset=utf-8")
        return send_from_directory(site, filename)

    @app.get("/assets/components/<name>")
    def component_asset(name: str):
        # Use the checked-out reusable component build; never copy bundles into the pipeline.
        if name not in {"dbs-shared.js", "dbs-summary.js"}:
            abort(404)
        component_dir = Path(app.config["COMPONENTS_DIR"])
        if not (component_dir / name).is_file():
            abort(404)
        return send_from_directory(component_dir, name)

    return app


app = create_app()
