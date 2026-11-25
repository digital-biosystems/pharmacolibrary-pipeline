"""Persistent FIFO dispatch, independent of browser polling and safe across WSGI workers."""
from __future__ import annotations

import fcntl
import json
import threading

from .pool import ResourceHealth, compatible_resource, pooled
from .resources import list_resources


class Dispatcher:
    def __init__(self, store, *, usage, ready, launch, reconcile, logger, interval=60):
        self.store = store
        self.usage = usage
        self.ready = ready
        self.launch = launch
        self.reconcile = reconcile
        self.logger = logger
        self.interval = interval
        self.health = ResourceHealth(interval=interval)
        self._wake = threading.Event()
        self._stop = threading.Event()
        self._thread = None

    def start(self):
        self._thread = threading.Thread(target=self._run, name="dashboard-dispatcher", daemon=True)
        self._thread.start()

    def wake(self):
        self._wake.set()

    def stop(self):
        self._stop.set()
        self._wake.set()

    def _run(self):
        while not self._stop.is_set():
            self._wake.clear()
            try:
                import time as _t
                started = _t.monotonic()
                self.tick()
                spent = _t.monotonic() - started
                if spent > 5:
                    self.logger.warning("dashboard dispatch tick took %.1f s", spent)
            except Exception:
                self.logger.exception("Dashboard queue dispatch failed; retrying next check")
            self._wake.wait(self.interval)

    def tick(self):
        self.store.path.parent.mkdir(parents=True, exist_ok=True)
        # One dispatcher at a time for this DB, including immediate API wakes. Reservations
        # are also checked transactionally, so capacity/leases remain safe independently.
        with self.store.path.with_suffix(".dispatch.lock").open("a") as lock:
            try:
                fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
            except BlockingIOError:
                self.logger.info("dashboard dispatch: another dispatcher holds %s", lock.name)
                return
            self.reconcile()
            resources = list_resources()
            import time as _t
            health = {}
            for r in resources:
                started = _t.monotonic()
                health[r["id"]] = self.health.status(r, probe=True)
                if _t.monotonic() - started > 5:
                    self.logger.warning("dashboard health probe %s took %.1f s (%s)", r["id"],
                                        _t.monotonic() - started, health[r["id"]]["state"])
            queued = self.store.queued()
            if not queued:
                return
            occupancy = {r["id"]: self.usage(r) for r in resources}
            blocked_drugs = set()
            for job in queued:
                spec = json.loads(job["spec_json"])
                drugs = set(spec.get("drug_keys", []))
                reason = self.ready(spec)
                if drugs & blocked_drugs or reason:
                    blocked_drugs.update(drugs)
                    self.store.update(job["id"], message=reason or "Waiting for an earlier job on these drugs")
                    continue
                preferred = (spec.get("preferred_resource") or spec["resource"])["id"]
                candidates = sorted(resources, key=lambda r: r["id"] != preferred)
                dispatched = False
                for resource in candidates:
                    assigned = compatible_resource(spec, resource, health[resource["id"]])
                    if assigned is None:
                        continue
                    usage = occupancy[resource["id"]]
                    if usage["slots_in_use"] >= resource["capacity"]:
                        continue
                    external = sum(c.get("kind") != "dashboard" for c in usage["claims"])
                    if not self.store.reserve(job["id"], assigned, external_slots=external, spec=spec):
                        continue
                    try:
                        self.launch(self.store.get(job["id"]))
                    except Exception:
                        self.logger.exception("Could not spawn reserved dashboard job")
                    # Recount, including aliases of the endpoint, before considering another job.
                    occupancy = {r["id"]: self.usage(r) for r in resources}
                    dispatched = True
                    break
                if not dispatched:
                    blocked_drugs.update(drugs)
                    self.store.update(job["id"], message=(
                        "Waiting for a compatible worker/e-INFRA slot and exclusive drug access" if pooled(spec)
                        else "Waiting for the selected endpoint, a free slot and exclusive drug access"))
