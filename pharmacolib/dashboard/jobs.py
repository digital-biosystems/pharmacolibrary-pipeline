"""Durable, small SQLite job registry for dashboard-launched pipeline scripts."""
from __future__ import annotations

import json
import os
import sqlite3
import uuid
from datetime import datetime, timezone
from pathlib import Path
from typing import Any


ACTIVE = ("starting", "running", "stopping", "orphaned")
TERMINAL = ("succeeded", "failed", "interrupted", "cancelled")


class ActiveJobConflict(RuntimeError):
    """A resource or drug already has an active dashboard job."""


def default_db_path() -> Path:
    override = os.environ.get("PHARMACOLIB_DASHBOARD_DB")
    if override:
        return Path(override).expanduser()
    data_home = Path(os.environ.get("XDG_DATA_HOME", "~/.local/share")).expanduser()
    return data_home / "pharmacolibrary" / "dashboard" / "jobs.sqlite3"


def default_log_dir() -> Path:
    override = os.environ.get("PHARMACOLIB_DASHBOARD_LOG_DIR")
    if override:
        return Path(override).expanduser()
    return default_db_path().parent / "logs"


def now() -> str:
    return datetime.now(timezone.utc).isoformat(timespec="seconds")


class JobStore:
    def __init__(self, db_path: str | Path):
        self.path = Path(db_path).expanduser().resolve()

    def connect(self) -> sqlite3.Connection:
        self.path.parent.mkdir(parents=True, exist_ok=True, mode=0o700)
        try:
            os.chmod(self.path.parent, 0o700)
        except OSError:
            pass
        db = sqlite3.connect(self.path, timeout=10, isolation_level=None)
        db.row_factory = sqlite3.Row
        db.execute("PRAGMA busy_timeout=10000")
        db.execute("PRAGMA journal_mode=WAL")
        db.executescript("""
            CREATE TABLE IF NOT EXISTS jobs (
                id TEXT PRIMARY KEY,
                kind TEXT NOT NULL,
                target TEXT NOT NULL,
                target_key TEXT NOT NULL,
                resource_id TEXT NOT NULL,
                resource_name TEXT NOT NULL,
                provider TEXT NOT NULL,
                model TEXT NOT NULL,
                spec_json TEXT NOT NULL,
                status TEXT NOT NULL,
                created_at TEXT NOT NULL,
                started_at TEXT,
                finished_at TEXT,
                pid INTEGER,
                pgid INTEGER,
                proc_start TEXT,
                child_pid INTEGER,
                child_start TEXT,
                log_path TEXT NOT NULL,
                exit_code INTEGER,
                message TEXT
            );
            CREATE INDEX IF NOT EXISTS jobs_created ON jobs(created_at DESC);
            CREATE TABLE IF NOT EXISTS job_leases (
                lease_key TEXT PRIMARY KEY,
                job_id TEXT NOT NULL REFERENCES jobs(id) ON DELETE CASCADE
            );
            CREATE INDEX IF NOT EXISTS leases_job ON job_leases(job_id);
        """)
        try:
            os.chmod(self.path, 0o600)
        except OSError:
            pass
        return db

    def create(self, spec: dict[str, Any], log_path: str | Path, *, queued: bool = False) -> dict:
        job_id = str(uuid.uuid4())
        target_key = f"{spec['kind']}:{spec['target_key']}"
        payload = json.dumps(spec, sort_keys=True, separators=(",", ":"))
        job = {
            "id": job_id, "kind": spec["kind"], "target": spec["target"],
            "target_key": target_key, "resource_id": spec["resource"]["id"],
            "resource_name": spec["resource"]["name"],
            "provider": spec["resource"]["provider"], "model": spec["resource"]["model"],
            "spec_json": payload, "status": "queued" if queued else "starting", "created_at": now(),
            "log_path": str(Path(log_path).resolve()),
        }
        # Pending jobs own no leases. Immediate (legacy) starts still enforce capacity;
        # queued dashboard jobs acquire their exclusive drug leases only in reserve().
        lease_keys = set() if queued else {f"drug:{drug}" for drug in spec.get("drug_keys", [])}
        db = self.connect()
        try:
            db.execute("BEGIN IMMEDIATE")
            resource_key = str(spec["resource"].get("lease_key") or
                               spec["resource"].get("endpoint") or spec["resource"]["id"]).rstrip("/")
            if not queued:
                active_marks = ",".join("?" for _ in ACTIVE)
                rows = db.execute(
                    f"SELECT spec_json FROM jobs WHERE status IN ({active_marks})", ACTIVE
                ).fetchall()
                occupied = 0
                for row in rows:
                    try:
                        active_spec = json.loads(row["spec_json"])
                        active_resource = active_spec.get("resource") or {}
                        active_key = str(active_resource.get("lease_key") or active_resource.get("endpoint")
                                         or active_resource.get("id") or "").rstrip("/")
                    except (TypeError, ValueError):
                        continue
                    if active_key == resource_key:
                        occupied += 1
                if occupied >= spec["resource"].get("capacity", 1):
                    raise ActiveJobConflict("The selected resource is already at capacity")
            db.execute("""INSERT INTO jobs
                (id,kind,target,target_key,resource_id,resource_name,provider,model,spec_json,
                 status,created_at,log_path)
                VALUES (:id,:kind,:target,:target_key,:resource_id,:resource_name,:provider,
                        :model,:spec_json,:status,:created_at,:log_path)""", job)
            db.executemany("INSERT INTO job_leases(lease_key,job_id) VALUES (?,?)",
                           [(key, job_id) for key in sorted(lease_keys)])
            db.execute("COMMIT")
        except sqlite3.IntegrityError as exc:
            db.execute("ROLLBACK")
            raise ActiveJobConflict("The selected resource or one of these drugs already has an active dashboard job") from exc
        except ActiveJobConflict:
            db.execute("ROLLBACK")
            raise
        finally:
            db.close()
        return self.get(job_id) or job

    def queued(self) -> list[dict]:
        """FIFO pending jobs; unlike the history view this is never truncated."""
        db = self.connect()
        try:
            return [dict(row) for row in db.execute(
                "SELECT * FROM jobs WHERE status='queued' ORDER BY created_at, rowid")]
        finally:
            db.close()

    def reserve(self, job_id: str, resource: dict, *, external_slots: int = 0,
                spec: dict | None = None) -> bool:
        """Atomically reserve capacity + drug leases and assign the actual execution profile.

        Queued jobs own no leases. The dispatcher supplies independently observed manual
        occupancy; dashboard occupancy is rechecked under the SQLite write transaction.
        """
        db = self.connect()
        try:
            db.execute("BEGIN IMMEDIATE")
            row = db.execute("SELECT * FROM jobs WHERE id=? AND status='queued'", (job_id,)).fetchone()
            if row is None:
                db.execute("COMMIT")
                return False
            spec = spec if spec is not None else json.loads(row["spec_json"])
            key = str(resource.get("lease_key") or resource.get("endpoint") or resource["id"]).rstrip("/")
            marks = ",".join("?" for _ in ACTIVE)
            occupied = 0
            for active in db.execute(f"SELECT spec_json FROM jobs WHERE status IN ({marks})", ACTIVE):
                profile = json.loads(active["spec_json"])["resource"]
                other = str(profile.get("lease_key") or profile.get("endpoint") or profile["id"]).rstrip("/")
                occupied += other == key
            if occupied + external_slots >= resource.get("capacity", 1):
                db.execute("COMMIT")
                return False
            leases = sorted({f"drug:{drug}" for drug in spec.get("drug_keys", [])})
            if any(db.execute("SELECT 1 FROM job_leases WHERE lease_key=?", (lease,)).fetchone()
                   for lease in leases):
                db.execute("COMMIT")
                return False
            spec.setdefault("preferred_resource", spec["resource"])
            spec["resource"] = resource
            spec["allow_parallel"] = False
            db.execute("""UPDATE jobs SET status='starting', started_at=?, resource_id=?,
                       resource_name=?, provider=?, model=?, spec_json=?, message=NULL WHERE id=?""",
                       (now(), resource["id"], resource["name"], resource["provider"], resource["model"],
                        json.dumps(spec, sort_keys=True), job_id))
            db.executemany("INSERT INTO job_leases(lease_key,job_id) VALUES (?,?)",
                           [(lease, job_id) for lease in leases])
            db.execute("COMMIT")
            return True
        except Exception:
            db.execute("ROLLBACK")
            raise
        finally:
            db.close()

    def get(self, job_id: str) -> dict | None:
        db = self.connect()
        try:
            row = db.execute("SELECT * FROM jobs WHERE id=?", (job_id,)).fetchone()
            return dict(row) if row else None
        finally:
            db.close()

    def list(self, limit: int = 100) -> list[dict]:
        db = self.connect()
        try:
            rows = db.execute("SELECT * FROM jobs ORDER BY created_at DESC LIMIT ?",
                              (max(1, min(int(limit), 250)),)).fetchall()
            return [dict(row) for row in rows]
        finally:
            db.close()

    def update(self, job_id: str, **fields: Any) -> dict | None:
        allowed = {"status", "started_at", "finished_at", "pid", "pgid", "proc_start",
                   "child_pid", "child_start", "exit_code", "message"}
        values = {key: value for key, value in fields.items() if key in allowed}
        if not values:
            return self.get(job_id)
        db = self.connect()
        try:
            db.execute("BEGIN IMMEDIATE")
            setters = ",".join(f"{key}=?" for key in values)
            db.execute(f"UPDATE jobs SET {setters} WHERE id=?",
                       [*values.values(), job_id])
            current = db.execute("SELECT status FROM jobs WHERE id=?", (job_id,)).fetchone()
            if current and current["status"] in TERMINAL:
                db.execute("DELETE FROM job_leases WHERE job_id=?", (job_id,))
            db.execute("COMMIT")
        except Exception:
            db.execute("ROLLBACK")
            raise
        finally:
            db.close()
        return self.get(job_id)

    def request_stop(self, job_id: str) -> dict | None:
        """Atomically move an active job to stopping; return None if it is already terminal."""
        db = self.connect()
        try:
            db.execute("BEGIN IMMEDIATE")
            row = db.execute("SELECT status FROM jobs WHERE id=?", (job_id,)).fetchone()
            if row is not None and row["status"] == "queued":
                db.execute("UPDATE jobs SET status='cancelled', finished_at=?, message=? WHERE id=?",
                           (now(), "Cancelled while waiting in the queue", job_id))
                db.execute("COMMIT")
                return self.get(job_id)
            if row is None or row["status"] not in (*ACTIVE, "orphaned"):
                db.execute("COMMIT")
                return None
            db.execute("UPDATE jobs SET status='stopping', message=? WHERE id=?",
                       ("Stop requested by user", job_id))
            db.execute("COMMIT")
        except Exception:
            db.execute("ROLLBACK")
            raise
        finally:
            db.close()
        return self.get(job_id)

    def claim_start(self, job_id: str, *, pid: int, pgid: int, proc_start: str | None) -> bool:
        """Atomically transition starting→running; false if a stop/terminal state won the race."""
        db = self.connect()
        try:
            db.execute("BEGIN IMMEDIATE")
            cursor = db.execute("""UPDATE jobs SET status='running', started_at=?, pid=?, pgid=?, proc_start=?
                                  WHERE id=? AND status='starting'""",
                                (now(), pid, pgid, proc_start, job_id))
            db.execute("COMMIT")
            return cursor.rowcount == 1
        except Exception:
            db.execute("ROLLBACK")
            raise
        finally:
            db.close()

    def active(self) -> list[dict]:
        db = self.connect()
        try:
            marks = ",".join("?" for _ in ACTIVE)
            rows = db.execute(f"SELECT * FROM jobs WHERE status IN ({marks})", ACTIVE).fetchall()
            return [dict(row) for row in rows]
        finally:
            db.close()
