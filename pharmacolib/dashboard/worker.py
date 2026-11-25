"""Detached supervisor for one allowlisted pipeline script invocation."""
from __future__ import annotations

import argparse
import json
import os
import signal
import subprocess
import sys
import time
from pathlib import Path

from pharmacolib import paths
from pharmacolib.dashboard.jobs import JobStore, now
from pharmacolib.dashboard.resources import environment_for


_child: subprocess.Popen | None = None
_stop_requested = False


def process_start_identity(pid: int) -> str | None:
    """Linux process start ticks detect PID reuse when the dashboard reconciles jobs."""
    try:
        stat = Path(f"/proc/{pid}/stat").read_text(encoding="ascii")
        fields = stat[stat.rfind(")") + 2:].split()
        return fields[19]  # proc stat field 22 (starttime); fields begin at field 3.
    except (OSError, IndexError):
        return None


def _signal_handler(signum, _frame):
    global _stop_requested
    _stop_requested = True
    child = _child
    if child is not None and child.poll() is None:
        try:
            os.killpg(child.pid, signal.SIGTERM)
        except ProcessLookupError:
            pass


def _child_environment(spec: dict) -> dict[str, str]:
    resource = spec["resource"]
    env = dict(os.environ)
    # A service may have been started from an operator shell with unrelated lane settings.
    # Do not let stale queue overrides silently change the selected profile or full workflow.
    for key in list(env):
        if key.startswith("DG_") or key in {
            "OPENAI_BASE_URL", "EINFRACZ_BASE_URL", "ANTHROPIC_BASE_URL",
            "OPENAI_REASONING_EFFORT", "PK_SCHOLAR_XCHECK_MODEL", "PK_SCHOLAR_XCHECK",
            "PK_OLLAMA_SCHEMA_IN_PROMPT", "PK_OLLAMA_THINK_LEVEL", "PK_AGENT_INSECURE_SSL",
        }:
            env.pop(key, None)
    env = environment_for(resource, base=env)
    # Dispatch enforces hard capacity. If a manual wrapper wins the last slot between
    # reservation and launch, wait on its atomic filesystem lease instead of failing/overflowing.
    env["DG_WAIT_FOR_RESOURCE"] = "1"
    env["DG_RESOURCE_POLL_SECONDS"] = "60"
    env["PK_OLLAMA_NO_FALLBACK"] = "1"
    env["RUN_LOGGED_CHILD"] = "1"  # wrappers log to this job's file; don't detach a second time
    env["RUN_LOGGED_FOLLOW"] = "0"
    env["DG_STAGES"] = "all"
    env["PUBLISHER_DIRECT"] = env.get("PUBLISHER_DIRECT", "1")
    if spec["kind"] == "group":
        # Do not permit unrelated inherited options to turn a normal resume into a forced rerun.
        env["DG_PREFETCH_DOWNLOADS"] = env.get("DG_PREFETCH_DOWNLOADS", "1")
    elif spec["kind"] == "crosscheck":
        env["DG_MODEL"] = spec["primary_model"]
        env["DG_XCHECK_MODEL"] = resource.get("xcheck_model") or resource["model"]
    return env


def _command(spec: dict) -> list[str]:
    root = paths.REPO_ROOT
    target = spec["target"]
    if spec["kind"] == "group":
        return ["bash", str(root / "scripts/runs/dg/run-group.sh"), target]
    if spec["kind"] == "crosscheck":
        domains = ",".join(spec["domains"])
        return ["bash", str(root / "scripts/runs/dg/xcheck-group.sh"), target,
                "--domains", domains]
    if spec["kind"] in {"drug", "paper"}:
        resource = spec["resource"]
        command = ["bash", str(root / "scripts/agents/orchestrate.sh"), target,
                   "--backend", resource["provider"], "--model", resource["model"],
                   "--review-backend", "none"]
        if resource["provider"] == "ollama":
            command.extend(("--ollama-url", resource["endpoint"]))
        if spec.get("xcheck"):
            command.append("--xcheck")
        if spec["kind"] == "paper":
            # the paper (uploaded PDF, link or pasted text): imported under the drug lock,
            # then the scholar runs on it alone
            source = spec.get("source", "pdf")
            if source == "link":
                command.extend(("--import-link", spec["link"]))
            elif source == "text":
                command.extend(("--import-text", spec["text_path"],
                                "--import-text-kind", spec.get("text_kind", "fulltext")))
            else:
                command.extend(("--import-pdf", spec["upload_path"],
                                "--import-name", spec.get("upload_name") or ""))
            if spec.get("identifier"):
                command.extend(("--import-id", spec["identifier"]))
            if spec.get("record_name") and source != "link":
                command.extend(("--import-record", spec["record_name"]))
        return command
    raise ValueError(f"unsupported dashboard job kind: {spec['kind']}")


def run(job_id: str) -> int:
    global _child
    db_path = Path(os.environ["PHARMACOLIB_DASHBOARD_DB"])
    store = JobStore(db_path)
    job = store.get(job_id)
    if not job:
        return 2
    spec = json.loads(job["spec_json"])
    log_path = Path(job["log_path"])
    log_path.parent.mkdir(parents=True, exist_ok=True, mode=0o700)
    try:
        os.chmod(log_path.parent, 0o700)
    except OSError:
        pass

    signal.signal(signal.SIGTERM, _signal_handler)
    signal.signal(signal.SIGINT, _signal_handler)
    with log_path.open("a", encoding="utf-8", buffering=1) as log:
        print(f"[dashboard] job={job_id} kind={spec['kind']} target={spec['target']} "
              f"resource={spec['resource']['id']} model={spec['resource']['model']}",
              file=log, flush=True)
        latest = store.get(job_id) or job
        if _stop_requested or latest.get("status") != "starting":
            store.update(job_id, status="interrupted", finished_at=now(),
                         message="Stopped before the pipeline command started")
            print("[dashboard] interrupted before start", file=log, flush=True)
            return 143
        if not store.claim_start(job_id, pid=os.getpid(), pgid=os.getpgrp(),
                                 proc_start=process_start_identity(os.getpid())):
            store.update(job_id, status="interrupted", finished_at=now(),
                         message="Stopped before the pipeline command started")
            print("[dashboard] start cancelled before the pipeline command launched", file=log, flush=True)
            return 143
        try:
            _child = subprocess.Popen(
                _command(spec), cwd=paths.REPO_ROOT, env=_child_environment(spec),
                stdin=subprocess.DEVNULL, stdout=log, stderr=subprocess.STDOUT,
                start_new_session=True, close_fds=True,
            )
            store.update(job_id, child_pid=_child.pid, child_start=process_start_identity(_child.pid))
            if _stop_requested:
                try:
                    os.killpg(_child.pid, signal.SIGTERM)
                except ProcessLookupError:
                    pass
            term_started = None
            while True:
                try:
                    return_code = _child.wait(timeout=1)
                    break
                except subprocess.TimeoutExpired:
                    if _stop_requested:
                        term_started = term_started or time.monotonic()
                        if time.monotonic() - term_started > 45 and _child.poll() is None:
                            print("[dashboard] graceful stop timed out; sending SIGKILL to script process group",
                                  file=log, flush=True)
                            try:
                                os.killpg(_child.pid, signal.SIGKILL)
                            except ProcessLookupError:
                                pass
            stopped = _stop_requested or return_code in (128 + signal.SIGTERM, -signal.SIGTERM,
                                                          128 + signal.SIGINT, -signal.SIGINT)
            status = "interrupted" if stopped else ("succeeded" if return_code == 0 else "failed")
            msg = "Stopped by user" if stopped else (None if return_code == 0 else
                                                       f"Pipeline script exited with status {return_code}")
            store.update(job_id, status=status, finished_at=now(), exit_code=return_code,
                         message=msg, child_pid=None, child_start=None)
            print(f"[dashboard] job {status}; exit={return_code}", file=log, flush=True)
            return return_code
        except Exception as exc:
            store.update(job_id, status="failed", finished_at=now(), message=f"{type(exc).__name__}: {exc}")
            print(f"[dashboard] launch failed: {type(exc).__name__}: {exc}", file=log, flush=True)
            return 1
        finally:
            _child = None


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--job-id", required=True)
    args = parser.parse_args()
    raise SystemExit(run(args.job_id))


if __name__ == "__main__":
    main()
