#!/usr/bin/env python3
"""
export/graph_export.py — package the evidence graph for deployment elsewhere.

TIERS

    full   tier 1: the live database as it is — every drug, all text (closed licences
           included), all vectors. A dump of the stopped container, packaged with what a
           project machine or server needs to load and run it. INTERNAL: never published.
    demo   tier 2: drug panels (--source, default ddd,dbs,dph); every paper's values with its
           citation, and text of open-access papers only where a parameter cites it. Built into
           a scratch Neo4j, never cut down from a copy — see export/graph_export_filtered.py and
           export/graph_policy.py. Its package starts read-only under its own container and
           volume names, and is sized for free hosting. scripts/runs/graph-export-demo.sh runs it.
    open   tier 3: every drug and toxin (--source, default all); full text only of papers
           under a Creative Commons or public-domain licence, every other paper as values with
           its citation. About 11 h for the whole KB (a full sync's worth of collect());
           --resume continues a build that stopped. scripts/runs/graph-export-open.sh runs it
           detached.

TIER 1, STEP BY STEP

    1. checks   docker; the container exists and runs; the pipeline's graph URI points at it;
                nothing else writes the graph (other transactions, graph_sync / engineer /
                reviewer / orchestrate processes); the output disk holds a store-sized dump.
    2. manifest counts read over Bolt while the database still runs: labels, relationship
                types, chunks by kind and licence, papers by licence, vectors, the vector
                index, drugs per loader version, Neo4j version, git revision.
    3. dump     `docker stop`, `neo4j-admin database dump` in a throwaway container on the
                same volume, then `docker start` and a wait for Bolt. The start runs in a
                `finally`: a failed dump never leaves the graph down. Community Edition
                dumps only a stopped database, so this is the one moment of downtime.
    4. package  graph-full-<date>/ with neo4j.dump, manifest.json, README.md, load.sh,
                docker-compose.yml, run.sh (the same container without compose) and SHA256SUMS.

The dump holds only the `neo4j` database, not `system`, so no user or password leaves this
machine: the receiving container sets its own with NEO4J_AUTH on first start.

    python -m pharmacolib.export.graph_export --tier full --dry-run
    python -m pharmacolib.export.graph_export --tier full --out "<mounted-drive>/exports"
    python -m pharmacolib.export.graph_export --tier demo --dry-run
    python -m pharmacolib.export.graph_export --tier demo --source ddd --embed-missing
    python -m pharmacolib.export.graph_export --tier open --out DIR [--resume]

Env: NEO4J_CONTAINER (pharmacolibrary-neo4j) and NEO4J_VOLUME (pharmacolibrary-neo4j-data),
as in scripts/run_neo4j.sh; the connection itself comes from graph_sync.config().
"""
from __future__ import annotations

import argparse
import datetime as dt
import hashlib
import json
import os
import shutil
import subprocess
import sys
import time
from dataclasses import dataclass
from pathlib import Path
from urllib.parse import urlparse

from pharmacolib import paths
from pharmacolib.export import graph_sync as gs

CONTAINER = os.environ.get("NEO4J_CONTAINER", "pharmacolibrary-neo4j")
VOLUME = os.environ.get("NEO4J_VOLUME", "pharmacolibrary-neo4j-data")
DATABASE = "neo4j"
DUMP_NAME = f"{DATABASE}.dump"
DEFAULT_OUT = paths.REPO_ROOT / "build" / "graph-exports"
BOLT_WAIT_S = 300
# processes that write the graph: a sync, an embedding run, and the agents that sync on exit
WRITER_PATTERN = r"export\.graph_sync|graph-sync-all|engineer_agent|reviewer_agent_set|pk\.orchestrate"


@dataclass(frozen=True)
class Deployment:
    """What the packaged load.sh, run.sh and docker-compose.yml start by default."""
    container: str = "pharmacolibrary-neo4j"
    volume: str = "pharmacolibrary-neo4j-data"
    bolt: int = 7687
    http: int = 7474
    heap: str = "4G"
    pagecache: str = "8G"
    read_only: bool = False
    tx_timeout: str | None = None      # a query running longer is killed (a public server)


DEFAULT_DEPLOYMENT = Deployment()


# ── small helpers ──────────────────────────────────────────────────────────────────────────

def _run(cmd: list[str], *, check: bool = True, capture: bool = True) -> subprocess.CompletedProcess:
    return subprocess.run(cmd, check=check, text=True,
                          stdout=subprocess.PIPE if capture else None,
                          stderr=subprocess.PIPE if capture else None)


def _say(msg: str) -> None:
    print(f"[graph-export] {msg}", flush=True)


def human(n: int | float) -> str:
    for unit in ("B", "KB", "MB", "GB", "TB"):
        if abs(n) < 1024 or unit == "TB":
            return f"{n:.1f} {unit}" if unit != "B" else f"{int(n)} B"
        n /= 1024
    return f"{n:.1f} TB"


def sha256_file(path: Path, chunk: int = 1 << 22) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        while block := f.read(chunk):
            h.update(block)
    return h.hexdigest()


def git_revision() -> dict:
    try:
        rev = _run(["git", "-C", str(paths.REPO_ROOT), "rev-parse", "--short", "HEAD"]).stdout.strip()
        dirty = bool(_run(["git", "-C", str(paths.REPO_ROOT), "status", "--porcelain",
                           "--untracked-files=no"]).stdout.strip())
    except (OSError, subprocess.CalledProcessError):
        return {"revision": None, "dirty": None}
    return {"revision": rev, "dirty": dirty}


# ── docker ─────────────────────────────────────────────────────────────────────────────────

def container_info(name: str = CONTAINER) -> dict | None:
    """State, image and Bolt host port of the container, or None when it does not exist."""
    try:
        out = _run(["docker", "inspect", name]).stdout
    except (OSError, subprocess.CalledProcessError):
        return None
    info = json.loads(out)[0]
    ports = (info.get("HostConfig") or {}).get("PortBindings") or {}
    bolt = [b.get("HostPort") for b in ports.get("7687/tcp") or []]
    env = dict(e.split("=", 1) for e in info["Config"].get("Env") or [] if "=" in e)
    return {"state": info["State"]["Status"], "image": info["Config"]["Image"],
            "bolt_port": int(bolt[0]) if bolt and bolt[0] else None,
            "heap": env.get("NEO4J_server_memory_heap_max__size"),
            "pagecache": env.get("NEO4J_server_memory_pagecache_size")}


def store_bytes(name: str = CONTAINER, *, logs: bool = True) -> int:
    """Bytes of the database store and its transaction logs (what a dump can at most hold).
    logs=False counts the store alone, which is what a loaded dump occupies."""
    where = [f"/data/databases/{DATABASE}"] + ([f"/data/transactions/{DATABASE}"] if logs else [])
    out = _run(["docker", "exec", name, "du", "-sb", *where]).stdout
    return sum(int(line.split()[0]) for line in out.splitlines() if line.strip())


def uri_matches_container(uri: str, bolt_port: int | None) -> bool:
    """Does the pipeline's graph URI address this container's Bolt port on this machine?"""
    u = urlparse(uri)
    return u.hostname in ("localhost", "127.0.0.1", "::1") and bolt_port is not None \
        and (u.port or 7687) == bolt_port


def writer_processes() -> list[str]:
    """Running processes that write the graph (this process excluded)."""
    try:
        out = _run(["pgrep", "-af", WRITER_PATTERN], check=False).stdout
    except OSError:
        return []
    me = {str(os.getpid()), str(os.getppid())}
    return [line for line in out.splitlines()
            if line.strip() and line.split()[0] not in me and "graph_export" not in line]


def space_ok(out_dir: Path, needed: int) -> tuple[bool, int]:
    """Free bytes on the disk that will hold out_dir, and whether they cover `needed`
    plus a 5 % margin. The dump is compressed, so the store size is an upper bound."""
    probe = out_dir
    while not probe.exists():
        probe = probe.parent
    free = shutil.disk_usage(probe).free
    return free >= needed * 1.05, free


# ── manifest ───────────────────────────────────────────────────────────────────────────────

def _rows(drv, query: str, **params) -> list[dict]:
    recs, _, _ = drv.execute_query(query, params, database_=DATABASE)
    return [r.data() for r in recs]


def collect_stats(drv) -> dict:
    """Counts for the manifest, read from the running database. Label and relationship-type
    counts come from the count store; the chunk and paper breakdowns scan their nodes (a
    few seconds); vectors are counted through embed_model, so no 2560-d vector is read."""
    comp = _rows(drv, "CALL dbms.components() YIELD name, versions, edition "
                      "WHERE name = 'Neo4j Kernel' RETURN versions[0] AS version, edition")
    labels = {r["label"]: None for r in _rows(drv, "CALL db.labels() YIELD label RETURN label")}
    for lab in labels:
        labels[lab] = _rows(drv, f"MATCH (n:`{lab}`) RETURN count(n) AS n")[0]["n"]
    rels = {r["t"]: None for r in _rows(drv, "CALL db.relationshipTypes() YIELD relationshipType AS t RETURN t")}
    for t in rels:
        rels[t] = _rows(drv, f"MATCH ()-[r:`{t}`]->() RETURN count(r) AS n")[0]["n"]
    chunks = _rows(drv, "MATCH (c:Chunk) RETURN c.kind AS kind, coalesce(c.open_text, false) AS open_text, "
                        "count(*) AS n, count(c.embed_model) AS with_vector ORDER BY kind, open_text")
    papers = _rows(drv, "MATCH (p:Paper) RETURN coalesce(p.license, 'not recorded') AS license, "
                        "count(*) AS n ORDER BY n DESC")
    models = _rows(drv, "MATCH (c:Chunk) WHERE c.embed_model IS NOT NULL "
                        "RETURN c.embed_model AS model, count(*) AS n")
    index = _rows(drv, "SHOW VECTOR INDEXES YIELD name, state, populationPercent, labelsOrTypes, "
                       "properties, options RETURN name, state, populationPercent AS population_percent, "
                       "labelsOrTypes AS labels, properties, "
                       "options.indexConfig['vector.dimensions'] AS dimensions, "
                       "options.indexConfig['vector.similarity_function'] AS similarity")
    loaders = _rows(drv, "MATCH (d:Drug) RETURN d.graph_loader_version AS loader_version, count(*) AS n "
                         "ORDER BY loader_version")
    return {
        "neo4j": comp[0] if comp else {},
        # a node can carry several labels (Record:PK), so the total is counted, not summed
        "nodes": _rows(drv, "MATCH (n) RETURN count(n) AS n")[0]["n"],
        "relationships": _rows(drv, "MATCH ()-[r]->() RETURN count(r) AS n")[0]["n"],
        "labels": dict(sorted(labels.items())), "relationship_types": dict(sorted(rels.items())),
        "chunks": chunks, "papers_by_license": papers,
        "embedding_models": models, "vector_indexes": index,
        "drugs_by_loader_version": loaders,
    }


def manifest(tier: str, stats: dict, *, image: str, container: dict, store: int,
             now: dt.datetime | None = None) -> dict:
    now = now or dt.datetime.now().astimezone()
    open_chunks = sum(r["n"] for r in stats["chunks"] if r["open_text"])
    all_chunks = sum(r["n"] for r in stats["chunks"])
    return {
        "name": f"pharmacolibrary evidence graph — tier {tier}",
        "tier": tier,
        "distribution": "INTERNAL: contains closed-licence full text; project machines and "
                        "project-controlled servers only" if tier == "full" else None,
        "created_at": now.isoformat(timespec="seconds"),
        "database": DATABASE,
        "dump": DUMP_NAME,
        "neo4j_image": image,
        "neo4j": stats["neo4j"],
        "memory_at_source": {"heap": container.get("heap"), "pagecache": container.get("pagecache")},
        "store_bytes_at_source": store,
        "git": git_revision(),
        "graph_loader_version": gs.LOADER_VERSION,
        "counts": {"nodes": stats["nodes"], "relationships": stats["relationships"],
                   "chunks": all_chunks, "chunks_open_text": open_chunks},
        "labels": stats["labels"],
        "relationship_types": stats["relationship_types"],
        "chunks_by_kind": stats["chunks"],
        "papers_by_license": stats["papers_by_license"],
        "embedding": {"models": stats["embedding_models"], "indexes": stats["vector_indexes"]},
        "drugs_by_loader_version": stats["drugs_by_loader_version"],
    }


# ── package files ──────────────────────────────────────────────────────────────────────────

def render_load_sh(image: str, dep: Deployment = DEFAULT_DEPLOYMENT) -> str:
    return f"""#!/usr/bin/env bash
# load.sh — load {DUMP_NAME} from this directory into a Docker volume, ready for docker-compose.yml.
#
#   ./load.sh                     # into volume {dep.volume} (must be new or empty)
#   ./load.sh my-volume           # another volume name (then set NEO4J_VOLUME for compose)
#   ./load.sh my-volume --overwrite   # replace the database in a volume that already has one
#
# Stop any container using the volume first. Needs only docker; the image is pulled if absent.
set -euo pipefail
cd "$(dirname -- "$(readlink -f -- "${{BASH_SOURCE[0]}}")")"
VOLUME="${{1:-{dep.volume}}}"
IMAGE="${{NEO4J_IMAGE:-{image}}}"
OVERWRITE=false; [[ "${{2:-}}" == "--overwrite" ]] && OVERWRITE=true

[[ -f {DUMP_NAME} ]] || {{ echo "no {DUMP_NAME} here" >&2; exit 1; }}
if command -v sha256sum >/dev/null && [[ -f SHA256SUMS ]]; then
  echo "== checking SHA256SUMS"; sha256sum -c --quiet SHA256SUMS
fi
if docker volume inspect "$VOLUME" >/dev/null 2>&1; then
  if docker run --rm -v "$VOLUME:/data" --entrypoint sh "$IMAGE" -c 'test -d /data/databases/{DATABASE}'; then
    $OVERWRITE || {{ echo "volume $VOLUME already holds a database; pass --overwrite to replace it" >&2; exit 1; }}
  fi
else
  docker volume create "$VOLUME" >/dev/null
fi
echo "== loading {DUMP_NAME} into volume $VOLUME ($IMAGE)"
docker run --rm -v "$VOLUME:/data" -v "$PWD:/backups:ro" "$IMAGE" \\
  neo4j-admin database load {DATABASE} --from-path=/backups --overwrite-destination=$OVERWRITE
echo "== done. Start it with: NEO4J_PASSWORD=... docker compose up -d   (or ./run.sh; see README.md)"
"""


def render_compose(image: str, dep: Deployment = DEFAULT_DEPLOYMENT) -> str:
    read_only = (f'      NEO4J_server_databases_read__only: "{DATABASE}"\n' if dep.read_only else
                 "      # A server others read from: uncomment to make the database read-only.\n"
                 f'      # NEO4J_server_databases_read__only: "{DATABASE}"\n')
    timeout = f'      NEO4J_db_transaction_timeout: "{dep.tx_timeout}"\n' if dep.tx_timeout else ""
    # the browser connects to the port the server advertises, 7687 unless told otherwise
    advertised = (f'      NEO4J_server_bolt_advertised__address: "localhost:${{NEO4J_BOLT_PORT:-{dep.bolt}}}"\n'
                  if dep.bolt != 7687 else "")
    return f"""# docker-compose.yml — run the loaded evidence graph. Load the dump first (./load.sh).
#
#   NEO4J_PASSWORD=$(openssl rand -hex 20) docker compose up -d
#
# NEO4J_PASSWORD sets the admin password on the first start of a fresh volume (the dump
# carries no users). Ports bind to 127.0.0.1; see README.md before exposing them.
services:
  neo4j:
    image: ${{NEO4J_IMAGE:-{image}}}
    container_name: ${{NEO4J_CONTAINER:-{dep.container}}}
    restart: unless-stopped
    ports:
      - "127.0.0.1:${{NEO4J_BOLT_PORT:-{dep.bolt}}}:7687"
      - "127.0.0.1:${{NEO4J_HTTP_PORT:-{dep.http}}}:7474"
    volumes:
      - data:/data
    environment:
      NEO4J_AUTH: "neo4j/${{NEO4J_PASSWORD:?set NEO4J_PASSWORD}}"
      NEO4J_server_memory_heap_initial__size: "${{NEO4J_HEAP:-{dep.heap}}}"
      NEO4J_server_memory_heap_max__size: "${{NEO4J_HEAP:-{dep.heap}}}"
      NEO4J_server_memory_pagecache_size: "${{NEO4J_PAGECACHE:-{dep.pagecache}}}"
      NEO4J_db_tx__log_rotation_retention__policy: "1G size"
{timeout}{advertised}{read_only}volumes:
  data:
    external: true
    name: ${{NEO4J_VOLUME:-{dep.volume}}}
"""


def render_run_sh(image: str, dep: Deployment = DEFAULT_DEPLOYMENT) -> str:
    """The docker-compose.yml service as one `docker run`, for hosts without compose."""
    ro_default, ro_note = (("1", "The database is read-only; NEO4J_READ_ONLY=0 makes it writable.")
                           if dep.read_only else
                           ("0", "NEO4J_READ_ONLY=1 makes the database read-only (a server others read from)."))
    timeout = f'  -e NEO4J_db_transaction_timeout="{dep.tx_timeout}" \\\n' if dep.tx_timeout else ""
    advertised = (f'  -e NEO4J_server_bolt_advertised__address="localhost:${{NEO4J_BOLT_PORT:-{dep.bolt}}}" \\\n'
                  if dep.bolt != 7687 else "")
    return f"""#!/usr/bin/env bash
# run.sh — start the loaded evidence graph with plain docker (same settings as docker-compose.yml).
#
#   NEO4J_PASSWORD=$(openssl rand -hex 20) ./run.sh
#
# NEO4J_PASSWORD sets the admin password on the first start of a fresh volume (the dump carries
# no users). {ro_note}
# Env: NEO4J_VOLUME, NEO4J_CONTAINER, NEO4J_IMAGE, NEO4J_BOLT_PORT, NEO4J_HTTP_PORT, NEO4J_HEAP,
# NEO4J_PAGECACHE. Ports bind to 127.0.0.1; see README.md before exposing them.
set -euo pipefail
: "${{NEO4J_PASSWORD:?set NEO4J_PASSWORD}}"
VOLUME="${{NEO4J_VOLUME:-{dep.volume}}}"
NAME="${{NEO4J_CONTAINER:-{dep.container}}}"
docker volume inspect "$VOLUME" >/dev/null 2>&1 || {{ echo "no volume $VOLUME — run ./load.sh first" >&2; exit 1; }}
RO=()
[[ "${{NEO4J_READ_ONLY:-{ro_default}}}" == 1 ]] && RO=(-e NEO4J_server_databases_read__only={DATABASE})
NEO4J_AUTH="neo4j/$NEO4J_PASSWORD" docker run -d --name "$NAME" --restart unless-stopped \\
  -p "127.0.0.1:${{NEO4J_BOLT_PORT:-{dep.bolt}}}:7687" -p "127.0.0.1:${{NEO4J_HTTP_PORT:-{dep.http}}}:7474" \\
  -v "$VOLUME:/data" -e NEO4J_AUTH \\
  -e NEO4J_server_memory_heap_initial__size="${{NEO4J_HEAP:-{dep.heap}}}" \\
  -e NEO4J_server_memory_heap_max__size="${{NEO4J_HEAP:-{dep.heap}}}" \\
  -e NEO4J_server_memory_pagecache_size="${{NEO4J_PAGECACHE:-{dep.pagecache}}}" \\
  -e NEO4J_db_tx__log_rotation_retention__policy="1G size" \\
{timeout}{advertised}  ${{RO[@]+"${{RO[@]}}"}} \\
  "${{NEO4J_IMAGE:-{image}}}"
echo "started $NAME: bolt://localhost:${{NEO4J_BOLT_PORT:-{dep.bolt}}}  http://localhost:${{NEO4J_HTTP_PORT:-{dep.http}}}"
"""


def render_readme(man: dict) -> str:
    c = man["counts"]
    models = ", ".join(f"{m['model']} ({m['n']:,} chunks)" for m in man["embedding"]["models"]) or "none"
    idx = man["embedding"]["indexes"]
    dims = idx[0].get("dimensions") if idx else None
    neo = man.get("neo4j") or {}
    return f"""# Pharmacolibrary evidence graph — full export ({man['created_at'][:10]})

**INTERNAL. This database contains the full text of papers under closed licences. Keep it on
project machines and project-controlled servers. Do not publish it, upload it to a public
location or give access to it outside the project.**

| | |
|---|---|
| Neo4j | {neo.get('version', '?')} {neo.get('edition', '')}, image `{man['neo4j_image']}` |
| Nodes / relationships | {c['nodes']:,} / {c['relationships']:,} |
| Chunks (passages) | {c['chunks']:,}, of which {c['chunks_open_text']:,} openly licensed (`open_text`) |
| Vectors | {models}; {dims}-d, index `{idx[0]['name'] if idx else '-'}` |
| Store at source | {human(man['store_bytes_at_source'])} (plan disk for this, plus transaction logs) |
| Built from | git {man['git'].get('revision')}{' (uncommitted changes)' if man['git'].get('dirty') else ''}, graph loader v{man['graph_loader_version']} |

`manifest.json` has every count: labels, relationship types, chunks by kind and licence,
papers by licence, drugs per loader version.

## Load and run (Docker)

```bash
sha256sum -c SHA256SUMS                  # load.sh checks this too
./load.sh                                # → volume pharmacolibrary-neo4j-data
NEO4J_PASSWORD=$(openssl rand -hex 20) docker compose up -d   # or, without compose: ./run.sh
```

Keep the password: it is set on the first start of the volume. A hex password avoids the `/`
that `NEO4J_AUTH` rejects. Bolt answers on `bolt://localhost:7687` and the browser on
`http://localhost:7474`; `NEO4J_BOLT_PORT` and `NEO4J_HTTP_PORT` change the host ports.

**Version.** A dump loads into the same Neo4j version or a newer one, not an older one.

**Memory.** The defaults (heap 4G, page cache 8G) suit a 32 GB machine. The vector index is
read through the OS file cache, so leave the rest of RAM free rather than giving it all to
the page cache. `NEO4J_HEAP` and `NEO4J_PAGECACHE` change them.

## Server deployment

Community Edition has a single admin user and no roles, so it cannot give readers a
read-only account. On a server that others use:

- run the database read-only: uncomment `NEO4J_server_databases_read__only` in
  `docker-compose.yml`, or start it with `NEO4J_READ_ONLY=1 ./run.sh`;
- keep Bolt and the browser bound to 127.0.0.1 and reach them through an SSH tunnel, or put
  them behind TLS and a firewall that admits only project hosts;
- let readers query through an application or API that holds the password, never with the
  admin password itself;
- never expose port 7687 publicly.

## Using it from the pipeline

Point the pipeline at it in `pharmacolibrary.local.json`
(`"graph": {{"uri": "bolt://localhost:7687"}}`) and put the password in
`~/.config/pharmacolibrary/neo4j_password` (mode 600) or `PK_GRAPH_PASSWORD`. Semantic search
(`graph_sync --search`) embeds the question with the same model as the stored vectors
({models}), so it needs access to that model (an e-INFRA CZ key, or an Ollama host serving it).
Graph syncs to this copy write only drugs from the machine's own knowledge base.
"""


def write_sums(pkg: Path) -> Path:
    lines = [f"{sha256_file(p)}  {p.name}" for p in sorted(pkg.iterdir())
             if p.is_file() and p.name != "SHA256SUMS"]
    out = pkg / "SHA256SUMS"
    out.write_text("\n".join(lines) + "\n", encoding="utf-8")
    return out


def write_package(pkg: Path, man: dict, dep: Deployment = DEFAULT_DEPLOYMENT) -> None:
    image = man["neo4j_image"]
    (pkg / "manifest.json").write_text(json.dumps(man, indent=1, ensure_ascii=False, default=str) + "\n",
                                       encoding="utf-8")
    (pkg / "README.md").write_text(render_readme(man), encoding="utf-8")
    load = pkg / "load.sh"
    load.write_text(render_load_sh(image, dep), encoding="utf-8")
    load.chmod(0o755)
    (pkg / "docker-compose.yml").write_text(render_compose(image, dep), encoding="utf-8")
    run = pkg / "run.sh"
    run.write_text(render_run_sh(image, dep), encoding="utf-8")
    run.chmod(0o755)


# ── stop, dump, start ──────────────────────────────────────────────────────────────────────

def wait_for_bolt(cfg: dict, timeout: int = BOLT_WAIT_S) -> float:
    from neo4j import GraphDatabase
    t0 = time.monotonic()
    while True:
        try:
            with GraphDatabase.driver(cfg["uri"], auth=(cfg["user"], cfg["password"]),
                                      connection_timeout=5) as drv:
                drv.verify_connectivity()
                drv.execute_query("RETURN 1", database_=DATABASE)
            return time.monotonic() - t0
        except Exception:                                   # noqa: BLE001 — any failure: retry
            if time.monotonic() - t0 > timeout:
                raise
            time.sleep(5)


def dump_stopped(image: str, volume: str, dest: Path) -> Path:
    """neo4j-admin dump of the (stopped) volume into dest/neo4j.dump. The image runs
    neo4j-admin as the neo4j user (uid 7474), which cannot write a directory owned by us,
    so the dump goes through a world-writable staging directory and is handed back to us
    by a root container afterwards."""
    stage = dest / ".dump-staging"
    stage.mkdir(parents=True, exist_ok=False)
    stage.chmod(0o777)
    try:
        _run(["docker", "run", "--rm", "-v", f"{volume}:/data", "-v", f"{stage}:/backups",
              image, "neo4j-admin", "database", "dump", DATABASE, "--to-path=/backups"],
             capture=False)
        _run(["docker", "run", "--rm", "-v", f"{stage}:/backups", "--entrypoint", "chown",
              image, "-R", f"{os.getuid()}:{os.getgid()}", "/backups"])
        produced = stage / DUMP_NAME
        if not produced.is_file() or produced.stat().st_size == 0:
            raise RuntimeError(f"neo4j-admin produced no {DUMP_NAME} in {stage}")
        target = dest / DUMP_NAME
        produced.replace(target)
        target.chmod(0o644)
        return target
    finally:
        shutil.rmtree(stage, ignore_errors=True)


def export_full(out_root: Path, *, dry_run: bool, allow_writers: bool, skip_space_check: bool) -> int:
    cfg = gs.config()
    if not cfg:
        raise SystemExit("[graph-export] no graph configured (PK_GRAPH_URI or pharmacolibrary.local.json)")
    info = container_info()
    if not info:
        raise SystemExit(f"[graph-export] container {CONTAINER} not found (NEO4J_CONTAINER)")
    if info["state"] != "running":
        raise SystemExit(f"[graph-export] {CONTAINER} is {info['state']}; start it (scripts/run_neo4j.sh) "
                         "— the manifest is read from the running database")
    if not uri_matches_container(cfg["uri"], info["bolt_port"]):
        raise SystemExit(f"[graph-export] graph URI {cfg['uri']} does not address {CONTAINER} "
                         f"(Bolt on host port {info['bolt_port']}); refusing to stop the wrong database")
    _say(f"container {CONTAINER} ({info['image']}), volume {VOLUME}, graph {cfg['uri']}")

    drv = gs._driver(cfg)
    others = _rows(drv, "SHOW TRANSACTIONS YIELD transactionId, currentQuery, elapsedTime "
                        "WHERE NOT currentQuery STARTS WITH 'SHOW TRANSACTIONS' "
                        "RETURN transactionId, left(currentQuery, 120) AS query, toString(elapsedTime) AS elapsed")
    procs = writer_processes()
    for t in others:
        _say(f"  open transaction {t['transactionId']} ({t['elapsed']}): {t['query']}")
    for p in procs:
        _say(f"  graph writer running: {p[:160]}")
    if (others or procs) and not allow_writers:
        _say("something is writing the graph; a dump now would cut it off. Stop it, or pass "
             "--allow-writers to stop the database anyway.")
        return 2

    store = store_bytes()
    date = dt.date.today().strftime("%Y%m%d")
    pkg = out_root.expanduser().resolve() / f"graph-full-{date}"
    ok, free = space_ok(pkg, store)
    _say(f"store {human(store)}; free on {pkg.parent}: {human(free)}")
    if not ok and not skip_space_check:
        _say("not enough free space for a store-sized dump; choose another --out "
             "(or --skip-space-check if you know the dump compresses well)")
        return 2
    if pkg.exists():
        _say(f"{pkg} already exists; remove it or export on another day")
        return 2

    _say("reading counts for the manifest ...")
    t0 = time.monotonic()
    stats = collect_stats(drv)
    man = manifest("full", stats, image=info["image"], container=info, store=store)
    c = man["counts"]
    _say(f"  {c['nodes']:,} nodes, {c['relationships']:,} relationships, {c['chunks']:,} chunks "
         f"({c['chunks_open_text']:,} open), {len(man['labels'])} labels "
         f"[{time.monotonic() - t0:.0f} s]")
    if dry_run:
        _say(f"dry run: would stop {CONTAINER}, dump volume {VOLUME} into {pkg}/{DUMP_NAME}, "
             "start it again and write the package; nothing was changed")
        return 0

    pkg.mkdir(parents=True)
    drv.close()
    gs._DRIVER = None
    _say(f"stopping {CONTAINER} (graph unavailable until the dump ends) ...")
    t_stop = time.monotonic()
    _run(["docker", "stop", "--time", "120", CONTAINER])
    try:
        _say("dumping ...")
        dump = dump_stopped(info["image"], VOLUME, pkg)
        _say(f"  {dump.name}: {human(dump.stat().st_size)}")
    finally:
        _say(f"starting {CONTAINER} ...")
        _run(["docker", "start", CONTAINER])
        waited = wait_for_bolt(cfg)
        _say(f"  Bolt answers again; downtime {time.monotonic() - t_stop:.0f} s "
             f"(start {waited:.0f} s)")
    man["dump_bytes"] = dump.stat().st_size
    write_package(pkg, man)
    _say("checksums ...")
    write_sums(pkg)
    _say(f"done: {pkg}")
    for p in sorted(pkg.iterdir()):
        _say(f"  {p.name:22s} {human(p.stat().st_size)}")
    return 0


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--tier", choices=("full", "demo", "open"), required=True)
    ap.add_argument("--out", type=Path, default=DEFAULT_OUT,
                    help=f"directory that receives graph-<tier>-<date>/ (default {DEFAULT_OUT})")
    ap.add_argument("--dry-run", action="store_true",
                    help="run the checks and read the manifest counts; stop nothing, write nothing")
    ap.add_argument("--allow-writers", action="store_true",
                    help="stop the database even though a transaction or graph-writing process is live")
    ap.add_argument("--skip-space-check", action="store_true",
                    help="dump even when the output disk has less free space than the store size")
    ap.add_argument("--source", default=None,
                    help="demo: the drug panels, comma-separated (default ddd,dbs,dph); open: default "
                         "all (drugs and toxins); see paths.resolve_source_dirs")
    ap.add_argument("--resume", action="store_true",
                    help="demo/open: continue in the existing scratch Neo4j, writing only the "
                         "drugs it does not hold yet")
    ap.add_argument("--embed-missing", action="store_true",
                    help="demo/open: embed the exported chunks the live graph has no vector for "
                         "(e-INFRA CZ, the live graph's model), into the export only")
    ap.add_argument("--keep-scratch", action="store_true",
                    help="demo: leave the scratch Neo4j (127.0.0.1:7689) running after the export")
    args = ap.parse_args(argv)
    if args.tier in ("demo", "open"):
        from pharmacolib.export.graph_export_filtered import DEMO_SOURCE, export_filtered
        source = args.source or (DEMO_SOURCE if args.tier == "demo" else "all")
        return export_filtered(args.tier, source, args.out, dry_run=args.dry_run,
                               keep_scratch=args.keep_scratch,
                               skip_space_check=args.skip_space_check, resume=args.resume,
                               embed_missing=args.embed_missing)
    return export_full(args.out, dry_run=args.dry_run, allow_writers=args.allow_writers,
                       skip_space_check=args.skip_space_check)


if __name__ == "__main__":
    sys.exit(main())
