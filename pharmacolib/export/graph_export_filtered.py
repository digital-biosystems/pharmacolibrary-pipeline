"""
export/graph_export_filtered.py — the public graph exports, built rather than cut down
(tier 2 and 3 filters). Entry point: graph_export --tier demo | open.

    1. scratch   a second Neo4j container on its own volume (pharmacolibrary-neo4j-export,
                 Bolt 127.0.0.1:7689), recreated empty for every run, with a random password
                 that is never written anywhere
    2. write     per drug: graph_sync.collect() → graph_policy.apply_text_policy() →
                 graph_sync.statements(), in one transaction, into the scratch database. Text the
                 policy leaves out is never sent to it.
    3. vectors   copied from the live graph by chunk key (the key carries the hash of the text,
                 so an equal key is equal text) — no model call; then the vector index. With
                 --embed-missing, a chunk the live graph has no vector for is embedded with the
                 same model and stored in the export only
    4. verify    the export holds no closed paper, no paper text the policy does not allow, no
                 table text or figure image path where it must not; and every exported paper
                 chunk is checked against the LIVE graph's licence for its paper, independently
                 of what the export itself says
    5. dump      the scratch container is stopped and dumped (graph_export.dump_stopped)
    6. package   dump, manifest, README, NOTICE (attribution for every source whose text ships),
                 LICENSE, load.sh / run.sh / docker-compose.yml, SHA256SUMS. The demo package
                 starts read-only, on small memory, under its own container, volume and ports.

The live graph is only read (vectors and the licence cross-check); it is never stopped.
"""
from __future__ import annotations

import contextlib
import datetime as dt
import json
import os
import secrets
import shutil
import subprocess
import time
from pathlib import Path

from pharmacolib import paths
from pharmacolib.export import figure_wording as fw
from pharmacolib.export import graph_export as ge
from pharmacolib.export import graph_policy as gp
from pharmacolib.export import graph_sync as gs
from pharmacolib.literature.license import text_class

SCRATCH_CONTAINER = "pharmacolibrary-neo4j-export"
SCRATCH_VOLUME = "pharmacolibrary-neo4j-export-data"
SCRATCH_BOLT = 7689
SCRATCH_HTTP = 7476
VECTOR_BATCH = 200
# scratch memory and the free space its Docker root needs, per tier (open ≈ a quarter of the
# full graph's chunks with their vectors, plus every other node)
SCRATCH_MEMORY = {"demo": ("2G", "2G"), "open": ("4G", "4G")}
SCRATCH_DISK = {"demo": 2 << 30, "open": 20 << 30}
TOXIN_SOURCES = ("toxins", "ttd", "tn1")
# the demo's panels: the ground-truth drugs and the two curated panels
DEMO_SOURCE = "ddd,dbs,dph"
# never the live graph's names: on a machine that runs both, load.sh and run.sh must not meet it
DEPLOYMENTS = {
    "demo": ge.Deployment(container="pharmacolibrary-neo4j-demo",
                          volume="pharmacolibrary-neo4j-demo-data", bolt=7690, http=7477,
                          heap="1G", pagecache="1G", read_only=True, tx_timeout="60s"),
    "open": ge.DEFAULT_DEPLOYMENT,
}
# AuraDB Free: the size a demo is meant to fit
AURA_FREE = {"nodes": 200_000, "relationships": 400_000, "store_bytes": 1 << 30}

LICENSE_URLS = {
    "cc-by": "https://creativecommons.org/licenses/by/4.0/",
    "cc-by-sa": "https://creativecommons.org/licenses/by-sa/4.0/",
    "cc-by-nc": "https://creativecommons.org/licenses/by-nc/4.0/",
    "cc-by-nc-sa": "https://creativecommons.org/licenses/by-nc-sa/4.0/",
    "cc-by-nd": "https://creativecommons.org/licenses/by-nd/4.0/",
    "cc-by-nc-nd": "https://creativecommons.org/licenses/by-nc-nd/4.0/",
    "cc0": "https://creativecommons.org/publicdomain/zero/1.0/",
}
TIER_TEXT = {
    "demo": "drug panels; text of open-access papers only where a parameter cites it (plus "
            "abstracts of Creative Commons papers); a closed paper is its extracted values, a "
            "generated snapshot per record with a locator and DOI, and its citation, with no text "
            "of its own; closed papers with neither a value nor a chart reading are left out; the "
            "pipeline's chart readings for all",
    "open": "every drug; full text only of papers under a Creative Commons or public-domain "
            "licence, facts only for the rest",
}


# ── scratch container ──────────────────────────────────────────────────────────────────────

def start_scratch(image: str, password: str, tier: str = "demo") -> dict:
    """A fresh, empty Neo4j for the export. An earlier scratch container and volume of the
    same names are removed first: they only ever hold a previous export's build."""
    ge._run(["docker", "rm", "-f", SCRATCH_CONTAINER], check=False)
    ge._run(["docker", "volume", "rm", "-f", SCRATCH_VOLUME], check=False)
    env = {**os.environ, "NEO4J_AUTH": f"neo4j/{password}"}
    subprocess.run(["docker", "run", "-d", "--name", SCRATCH_CONTAINER,
                    "-p", f"127.0.0.1:{SCRATCH_BOLT}:7687", "-p", f"127.0.0.1:{SCRATCH_HTTP}:7474",
                    "-v", f"{SCRATCH_VOLUME}:/data", "-e", "NEO4J_AUTH",
                    "-e", f"NEO4J_server_memory_heap_max__size={SCRATCH_MEMORY[tier][0]}",
                    "-e", f"NEO4J_server_memory_pagecache_size={SCRATCH_MEMORY[tier][1]}",
                    "-e", "NEO4J_db_tx__log_rotation_retention__policy=100M size",
                    image], check=True, env=env, stdout=subprocess.DEVNULL)
    cfg = {"uri": f"bolt://localhost:{SCRATCH_BOLT}", "user": "neo4j", "password": password,
           "database": ge.DATABASE}
    ge.wait_for_bolt(cfg)
    return cfg


def resume_scratch() -> dict | None:
    """The existing scratch container's connection (started if stopped), or None. Its password
    is read back from the container's own NEO4J_AUTH, so it is never stored anywhere else."""
    try:
        info = json.loads(ge._run(["docker", "inspect", SCRATCH_CONTAINER]).stdout)[0]
    except (OSError, subprocess.CalledProcessError, ValueError, IndexError):
        return None
    env = dict(e.split("=", 1) for e in info["Config"].get("Env") or [] if "=" in e)
    password = env.get("NEO4J_AUTH", "").partition("/")[2]
    if not password:
        return None
    if info["State"]["Status"] != "running":
        ge._run(["docker", "start", SCRATCH_CONTAINER])
    cfg = {"uri": f"bolt://localhost:{SCRATCH_BOLT}", "user": "neo4j", "password": password,
           "database": ge.DATABASE}
    ge.wait_for_bolt(cfg)
    return cfg


def docker_free_bytes() -> int | None:
    try:
        root = ge._run(["docker", "info", "--format", "{{.DockerRootDir}}"]).stdout.strip()
        return shutil.disk_usage(root).free
    except (OSError, subprocess.CalledProcessError):
        return None


def source_dirs(source: str) -> list[tuple[Path, bool]]:
    """(drug folder, is_toxin) for a source. 'all' is every drug and every toxin, as the live
    graph holds them (scripts/runs/graph-sync-all.sh). Comma-separated panels are their union:
    a drug in two panels is written once."""
    if source == "all":
        return ([(d, False) for d in paths.resolve_source_dirs("all")]
                + [(d, True) for d in paths.resolve_source_dirs("toxins")])
    out: dict[str, tuple[Path, bool]] = {}
    for panel in (p.strip() for p in source.split(",") if p.strip()):
        for d in paths.resolve_source_dirs(panel):
            out.setdefault(d.name, (d, panel in TOXIN_SOURCES))
    return list(out.values())


def package_label(tier: str, source: str) -> str:
    """graph-<label>-<date>: the tier alone for its default scope, else the panels."""
    if source in ("all", "") or (tier == "demo" and source == DEMO_SOURCE):
        return tier
    return f"{tier}-{source.replace(',', '-')}"


@contextlib.contextmanager
def toxin_mode(on: bool):
    """PHARMACOLIB_TOXIN_MODE while a toxin folder is collected (name lookups inside collect()
    then land in the toxin store, as in graph-sync-all.sh)."""
    key, old = "PHARMACOLIB_TOXIN_MODE", os.environ.get("PHARMACOLIB_TOXIN_MODE")
    if on:
        os.environ[key] = "1"
    else:
        os.environ.pop(key, None)
    try:
        yield
    finally:
        if old is None:
            os.environ.pop(key, None)
        else:
            os.environ[key] = old


def remove_scratch() -> None:
    ge._run(["docker", "rm", "-f", SCRATCH_CONTAINER], check=False)
    ge._run(["docker", "volume", "rm", "-f", SCRATCH_VOLUME], check=False)


def _driver(cfg: dict):
    from neo4j import GraphDatabase
    drv = GraphDatabase.driver(cfg["uri"], auth=(cfg["user"], cfg["password"]),
                               connection_timeout=10, notifications_min_severity="OFF")
    drv.verify_connectivity()
    return drv


# ── build ──────────────────────────────────────────────────────────────────────────────────

def shared_licences(dirs: list[tuple[Path, bool]]) -> dict[str, tuple]:
    """The licence of each paper whose drug folders disagree. A folder's metadata has a licence
    only if the lookup reached it, and a paper is one node, so without this the class of a shared
    paper would depend on which drug wrote it last, after its text was already filtered."""
    seen: dict[str, set] = {}
    for d, _ in dirs:
        for f in sorted((d / "papers").glob("*_metadata.yaml")):
            meta = gs._yaml(f)
            if meta:
                key = gs.paper_key(d.name, f.name.removesuffix("_metadata.yaml"), meta)
                seen.setdefault(key, set()).add((meta.get("license"), meta.get("oa_status"),
                                                 meta.get("license_source")))
    return {k: gp.merge_licences(v) for k, v in seen.items()
            if len({x[:2] for x in v}) > 1 and gp.merge_licences(v)}


def apply_shared_licences(g: dict, licences: dict[str, tuple]) -> None:
    """Give a drug's rows the paper's one licence, in place, before the policy reads them."""
    changed = {}
    for p in g["papers"]:
        if p["key"] in licences:
            lic, oa, source = licences[p["key"]]
            changed[p["key"]] = lic = lic or "unknown"
            for k, v in (("license", lic), ("oa_status", oa), ("license_source", source)):
                if v is None:
                    p["props"].pop(k, None)
                else:
                    p["props"][k] = v
    for rows in (g["chunks"], g["tables"], g["figures"]):
        for r in rows:
            if r["paper"] in changed and "license" in r["props"]:
                r["props"]["license"] = changed[r["paper"]]
                if "open_text" in r["props"]:
                    r["props"]["open_text"] = bool(gs.OPEN_LICENSE.match(changed[r["paper"]]))


def filtered_rows(drug_dir: Path, policy: str, drugbank_release: str | None = None,
                  licences: dict[str, tuple] | None = None,
                  wording: dict | None = None) -> tuple[dict, dict]:
    g = gs.collect(drug_dir)
    apply_shared_licences(g, licences or {})
    out, report = gp.apply_text_policy(g, policy, drugbank_release=drugbank_release, wording=wording)
    overlaps = gp.closed_text_overlaps(g, out)
    if overlaps:     # before the write: text that fails here never reaches the export's store
        raise RuntimeError(f"{len(overlaps)} propert(ies) repeat closed text: {overlaps[:3]}")
    return out, report


def _release_text(rel: dict) -> str | None:
    return f"{rel['version']}, exported {rel['exported_on']}" if rel.get("version") else None


def write_rows(drv, g: dict, input_hash: str, report: dict | None = None) -> None:
    """One drug in one transaction; the policy report rides along on its Drug node
    (export_report, removed before the dump), so a resumed build knows what is done."""
    stmts = gs.statements(g, input_hash)
    if report is not None:
        stmts.append(("MATCH (d:Drug {slug: $slug}) SET d.export_report = $rep",
                      {"slug": g["slug"], "rep": json.dumps(report, sort_keys=True)}))

    def work(tx):
        for cypher, params in stmts:
            if "$rows" in cypher and not params.get("rows"):
                continue
            tx.run(cypher, params).consume()

    with drv.session(database=ge.DATABASE) as s:
        s.execute_write(work)


def _add(total: dict, rep: dict) -> None:
    for k, v in rep.items():
        if isinstance(v, int):
            total[k] = total.get(k, 0) + v
        elif isinstance(v, dict):
            sub = total.setdefault(k, {})
            for kk, vv in v.items():
                sub[kk] = sub.get(kk, 0) + vv


def copy_vectors(live, scratch) -> dict:
    """Each exported chunk's vector from the live graph, by key, stored as float32. A chunk whose
    text the policy rebuilt has the old text's vector there, so it counts as missing."""
    chunks = ge._rows(scratch, "MATCH (c:Chunk) RETURN c.key AS key, c.wording IS NOT NULL AS rebuilt")
    keys = [r["key"] for r in chunks if not r["rebuilt"]]
    copied, missing, dim, models = 0, len(chunks) - len(keys), None, {}
    t0 = time.monotonic()
    for i in range(0, len(keys), VECTOR_BATCH):
        part = keys[i:i + VECTOR_BATCH]
        if i and i % (VECTOR_BATCH * 250) == 0:
            ge._say(f"  vectors {i:,}/{len(keys):,} [{time.monotonic() - t0:.0f} s]")
        rows = ge._rows(live, "UNWIND $keys AS k MATCH (c:Chunk {key: k}) "
                              "WHERE c.embedding IS NOT NULL "
                              "RETURN c.key AS key, c.embedding AS v, c.embed_model AS model", keys=part)
        missing += len(part) - len(rows)
        if not rows:
            continue
        dim = dim or len(rows[0]["v"])
        for r in rows:
            models[r["model"]] = models.get(r["model"], 0) + 1
        scratch.execute_query("UNWIND $rows AS r MATCH (c:Chunk {key: r.key}) "
                              "CALL db.create.setNodeVectorProperty(c, 'embedding', r.v) "
                              "SET c.embed_model = r.model",
                              {"rows": rows}, database_=ge.DATABASE)
        copied += len(rows)
    if dim:
        gs._vector_index(scratch, ge.DATABASE, dim)
        scratch.execute_query("CALL db.awaitIndexes(600)", database_=ge.DATABASE)
    return {"chunks": len(chunks), "copied": copied, "missing": missing, "dimensions": dim,
            "models": models}


def embed_missing_vectors(scratch, vectors: dict, *, backend: str = "einfracz", batch: int = 32) -> dict:
    """Vectors for the exported chunks the live graph has none for (a drug re-extracted since
    its last sync), written to the export only. It takes the scratch driver explicitly:
    graph_sync.embed() reuses graph_sync's cached driver, which here is the live graph's."""
    rows = ge._rows(scratch, "MATCH (c:Chunk) WHERE c.embedding IS NULL "
                             "RETURN c.key AS key, c.text AS text ORDER BY c.key")
    if not rows:
        return vectors
    # the live graph's model: a question is embedded once, so a chunk under another is unfindable
    model = max(vectors["models"], key=vectors["models"].get) if vectors["models"] \
        else gs.EMBED_DEFAULT_MODEL[backend]
    run = gs.embedder(backend, model)
    done, dim, t0 = 0, vectors["dimensions"], time.monotonic()
    for i in range(0, len(rows), batch):
        part = rows[i:i + batch]
        vecs = run([r["text"] for r in part])
        if len(vecs) != len(part):
            raise RuntimeError(f"{backend} returned {len(vecs)} vectors for {len(part)} texts")
        if dim is None:
            dim = len(vecs[0])
        elif len(vecs[0]) != dim:
            raise RuntimeError(f"{model} returned {len(vecs[0])}-d vectors; the export holds {dim}-d")
        scratch.execute_query("UNWIND $rows AS r MATCH (c:Chunk {key: r.key}) "
                              "CALL db.create.setNodeVectorProperty(c, 'embedding', r.v) "
                              "SET c.embed_model = $model",
                              {"rows": [{"key": r["key"], "v": [float(x) for x in v]}
                                        for r, v in zip(part, vecs)], "model": model},
                              database_=ge.DATABASE)
        done += len(part)
        if done % (batch * 25) == 0 or done == len(rows):
            ge._say(f"  embedded {done:,}/{len(rows):,} [{time.monotonic() - t0:.0f} s]")
    gs._vector_index(scratch, ge.DATABASE, dim)
    scratch.execute_query("CALL db.awaitIndexes(600)", database_=ge.DATABASE)
    models = dict(vectors["models"])
    models[model] = models.get(model, 0) + done
    return {**vectors, "missing": vectors["missing"] - done, "dimensions": dim, "models": models,
            "embedded_for_export": done, "copied": vectors["copied"] + done}


# ── verify ─────────────────────────────────────────────────────────────────────────────────

def verify(scratch, live, policy: str) -> tuple[list[str], list[str]]:
    """Problems found in the export (empty when it is clean), and warnings."""
    pol = gp.POLICIES[policy]
    problems: list[str] = []
    papers = ge._rows(scratch, "MATCH (p:Paper) RETURN p.key AS key, p.license AS license, "
                               "p.oa_status AS oa")
    pclass = {p["key"]: text_class(p["license"], p["oa"]) for p in papers}
    plicense = {p["key"]: (p["license"] or "unknown", p["oa"]) for p in papers}
    bad = [k for k, c in pclass.items() if c in pol.drop]
    if bad:
        problems.append(f"{len(bad)} paper(s) of a dropped class, e.g. {bad[:3]}")

    chunks = ge._rows(scratch, """
        MATCH (c:Chunk)-[:IN_PAPER]->(p:Paper)
        RETURN c.key AS key, c.kind AS kind, p.key AS paper,
               EXISTS { (:Parameter)-[:SUPPORTED_BY]->(c) } AS cited,
               EXISTS { (c)-[:OF_TABLE]->(:Table)<-[:SUPPORTED_BY]-(:Parameter) } AS caption_cited""")
    attributed = ge._rows(scratch, "MATCH (c:Chunk {kind: 'drugbank'}) "
                                   "RETURN count(*) AS n, count(c.attribution) AS a")[0]
    if attributed["n"] != attributed["a"]:
        problems.append(f"{attributed['n'] - attributed['a']} DrugBank chunk(s) without attribution")
    uncited = ge._rows(scratch, "MATCH (p:Paper) WHERE p.citation IS NULL RETURN count(p) AS n")[0]["n"]
    if uncited:
        problems.append(f"{uncited} paper(s) without a citation")
    for c in chunks:
        k = pclass.get(c["paper"], "closed")
        ok = (c["kind"] in pol.pipeline_kinds or k in pol.fulltext or (k in pol.abstract and c["kind"] == "abstract")
              or (k in pol.cited and (c["cited"] or (c["caption_cited"] and c["kind"] == "caption"))))
        if not ok:
            problems.append(f"chunk {c['key']} ({c['kind']}, paper class {k}) is not allowed")
            if len(problems) > 20:
                break

    for c in chunks:
        if c["kind"] == "snapshot" and pclass.get(c["paper"], "closed") not in pol.snapshot:
            problems.append(f"snapshot {c['key']} of a paper of class {pclass.get(c['paper'])}")
    if pol.drop_empty:
        empty = ge._rows(scratch, "MATCH (p:Paper) WHERE NOT EXISTS { (p)<-[:FROM_PAPER|REPORTED_IN|DRIVEN_BY_PAPER]-() } "
                                  "AND NOT EXISTS { (:Figure)-[:IN_PAPER]->(p) } "
                                  "AND NOT EXISTS { (:Parameter)-[:SUPPORTED_BY]->(p) } "
                                  "AND NOT EXISTS { (:Chunk)-[:IN_PAPER]->(p) } "
                                  "RETURN p.key AS key, p.license AS license, p.oa_status AS oa")
        n = sum(1 for p in empty if text_class(p["license"], p["oa"]) in pol.drop_empty)
        if n:
            problems.append(f"{n} closed paper(s) with neither a value nor a chart reading")
    # sentences copied from the paper onto a record or a screening decision, and labels too long
    # to be labels, on papers whose text may not ship
    def may_quote(paper: str) -> bool:
        k = pclass.get(paper, "closed")
        return k in pol.cited or k in pol.fulltext

    def any_set(var: str, props: tuple) -> str:
        return " OR ".join(f"{var}.{p} IS NOT NULL" for p in props)

    copied = ge._rows(scratch, "MATCH (r:Record)-[:FROM_PAPER]->(p:Paper) "
                               f"WHERE {any_set('r', gp.TEXT_RECORD_PROPS)} RETURN p.key AS paper")
    copied += ge._rows(scratch, "MATCH (p:Paper)-[e:SCREENED]->() "
                                f"WHERE {any_set('e', gp.SCREENED_TEXT_PROPS)} RETURN p.key AS paper")
    n = sum(1 for r in copied if not may_quote(r["paper"]))
    if n:
        problems.append(f"{n} copied sentence(s) of papers whose text may not ship")
    record_labels = gp.RECORD_LABEL_PROPS + gp.SHORTENED_PROPS
    labels = ge._rows(scratch, "MATCH (r:Record)-[:FROM_PAPER]->(p:Paper) "
                               "RETURN p.key AS paper, [" + ", ".join(f"r.{k}" for k in record_labels) + "] AS texts")
    labels += ge._rows(scratch, "MATCH (r:Record)-[:FROM_PAPER]->(p:Paper), (r)-[:HAS_PARAMETER]->(q:Parameter) "
                                "RETURN p.key AS paper, ["
                                + ", ".join(f"q.{k}" for k in gp.PARAMETER_LABEL_PROPS) + "] AS texts")
    labels += ge._rows(scratch, "MATCH (p:Paper)-[e:SCREENED]->() RETURN p.key AS paper, ["
                                + ", ".join(f"e.{k}" for k in record_labels) + "] AS texts")
    n = sum(gp._too_long(t.rstrip("…")) if isinstance(t, str) else False
            for r in labels if not may_quote(r["paper"]) for texts in r["texts"]
            for t in (texts if isinstance(texts, list) else [texts]))
    if n:
        problems.append(f"{n} label(s) over {gp.LABEL_MAX_WORDS} words on papers whose text may not ship")

    # a figure's wording on a paper without a redistribution licence: the rewrite, or nothing
    rows = ge._rows(scratch, "MATCH (f:Figure)-[:IN_PAPER]->(p:Paper) WHERE f.wording IS NULL "
                             "AND (f.title IS NOT NULL OR f.notes IS NOT NULL) RETURN p.key AS paper")
    rows += ge._rows(scratch, "MATCH (c:Chunk {kind: 'chart'})-[:IN_PAPER]->(p:Paper) WHERE c.wording IS NULL "
                              "AND (c.text CONTAINS 'Title: ' OR c.text CONTAINS 'Notes: ') RETURN p.key AS paper")
    n = sum(1 for r in rows if pclass.get(r["paper"], "closed") not in gp.REDIST)
    if n:
        problems.append(f"{n} figure(s) or chart chunk(s) with original wording on papers without a "
                        "redistribution licence")
    for label, rel in (("Chunk", "IN_PAPER"), ("Figure", "IN_PAPER"), ("Table", "IN_PAPER"), ("Record", "FROM_PAPER")):
        n = ge._rows(scratch, f"MATCH (x:{label})-[:{rel}]->(:Paper) WHERE x.cite IS NULL RETURN count(x) AS n")[0]["n"]
        if n:
            problems.append(f"{n} {label} row(s) of a paper without its short citation")

    for label, props in (("Table", gp.TABLE_TEXT_PROPS), ("Figure", ("image",))):
        rows = ge._rows(scratch, f"MATCH (x:{label})-[:IN_PAPER]->(p:Paper) "
                                 "RETURN x.key AS key, p.key AS paper, "
                                 + ", ".join(f"x.{p} IS NOT NULL AS {p}" for p in props))
        for r in rows:
            k = pclass.get(r["paper"], "closed")
            if label == "Figure" and r["image"]:
                problems.append(f"figure {r['key']} carries an image path")
            elif label == "Table" and k not in pol.fulltext and any(r[p] for p in props):
                problems.append(f"table {r['key']} (paper class {k}) carries its text")

    quotes = ge._rows(scratch, "MATCH (:Parameter)-[e:SUPPORTED_BY]->(x) WHERE e.quote IS NOT NULL "
                               "OPTIONAL MATCH (x)-[:IN_PAPER]->(p1:Paper) "
                               "RETURN coalesce(p1.key, x.key) AS paper")
    for q in quotes:
        k = pclass.get(q["paper"], "closed")
        if not (k in pol.cited or k in pol.fulltext):
            problems.append(f"a quote of paper {q['paper']} (class {k}) ships")

    # independent of the export's own properties: the live graph's licence for each paper. A
    # licence looked up after the live graph's last sync differs there; that is reported as a
    # stale live graph, not as a leak, since the export read the newer metadata.
    paper_of = {c["key"]: c["paper"] for c in chunks}
    keys = list(paper_of)
    live_bad, stale, seen = 0, 0, 0
    for i in range(0, len(keys), 2000):
        rows = ge._rows(live, "UNWIND $keys AS k MATCH (c:Chunk {key: k})-[:IN_PAPER]->(p:Paper) "
                              "RETURN c.key AS key, c.kind AS kind, p.license AS license, "
                              "p.oa_status AS oa", keys=keys[i:i + 2000])
        seen += len(rows)
        for r in rows:
            k = text_class(r["license"], r["oa"])
            if (r["kind"] in pol.pipeline_kinds or k in pol.fulltext or k in pol.cited
                    or (k in pol.abstract and r["kind"] == "abstract")):
                continue
            if ((r["license"] or "unknown"), r["oa"]) == plicense.get(paper_of[r["key"]]):
                live_bad += 1
            else:
                stale += 1
    if live_bad:
        problems.append(f"{live_bad} exported chunk(s) belong to a paper whose licence in the "
                        "live graph allows no such text")
    warnings = [f"{stale} exported chunk(s) of papers whose licence changed since the live graph's "
                "last sync (resync it: graph_sync --source all)"] if stale else []
    if seen < len(keys):
        warnings.append(f"{len(keys) - seen} exported chunk(s) are not in the live graph (a drug "
                        "re-extracted since its last sync), so only the export's own licence "
                        "checks cover them")
    return problems, warnings


# ── package ────────────────────────────────────────────────────────────────────────────────

def drugbank_release() -> dict:
    """Version and export date from the DrugBank XML header the KB was built from."""
    import re
    for f in sorted((paths.RAW_INPUTS / "drugbank").glob("*.xml")):
        try:
            head = f.open("rb").read(2048).decode("utf-8", "replace")
        except OSError:
            continue
        m = re.search(r'<drugbank[^>]*version="([^"]+)"[^>]*exported-on="([^"]+)"', head)
        if m:
            return {"version": m[1], "exported_on": m[2], "file": f.name}
    return {}


def shipped_papers(scratch) -> list[dict]:
    """Papers whose text ships in the export: a chunk, or a quote on an evidence edge."""
    return ge._rows(scratch, """
        MATCH (p:Paper)
        WHERE EXISTS { (c:Chunk)-[:IN_PAPER]->(p) WHERE NOT c.kind IN $pipeline }
           OR EXISTS { (:Parameter)-[e:SUPPORTED_BY]->(x) WHERE e.quote IS NOT NULL
                       AND (x = p OR (x)-[:IN_PAPER]->(p)) }
        RETURN p.key AS key, p.title AS title, p.authors AS authors, p.year AS year,
               p.journal AS journal, p.doi AS doi, p.pmid AS pmid, p.license AS license,
               p.oa_status AS oa_status
        ORDER BY p.year, p.title""", pipeline=sorted(gp.Policy("x").pipeline_kinds))


def _authors(a) -> str:
    """First three authors, then et al. The KB stores a list or a '; '-joined string."""
    names = [str(x).strip() for x in a if x] if isinstance(a, list) else \
        [n.strip() for n in str(a or "").split(";") if n.strip() and n.strip() != "et al."]
    if not names:
        return "—"
    return "; ".join(names[:3]) + ("; et al." if len(names) > 3 else "")


def render_notice(man: dict, papers: list[dict], drugbank: dict) -> str:
    lines = [f"# NOTICE — Pharmacolibrary evidence graph, {man['tier']} export ({man['created_at'][:10]})",
             "",
             "This database collects text from the sources below. Each text node carries its",
             "source's licence in the property `license`; this file gives the attribution the",
             "licences require. The text was split into passages and tables were reformatted;",
             "nothing else in it was changed.",
             "",
             "## DrugBank",
             "",
             f"DrugBank {drugbank.get('version', '?')}, exported {drugbank.get('exported_on', '?')} "
             "(https://go.drugbank.com). Used under the DrugBank licence",
             "(https://go.drugbank.com/releases/latest), which does not allow redistribution:",
             "an export holding these passages is for the licence holder's own use. Changes: the prose fields",
             "are split into passages (`Chunk {kind: 'drugbank'}`, each with the drug's DrugBank URL",
             "in `url`), and `Claim` texts are sentences written from DrugBank fields.",
             "Each DrugBank passage and each sentence written from DrugBank fields carries this",
             "attribution in its `attribution` property.",
             "Cite: Knox C, Wilson M, Klinger CM, et al. DrugBank 6.0: the DrugBank Knowledgebase",
             "for 2024. Nucleic Acids Res. 2024;52(D1):D1265-D1275. doi:10.1093/nar/gkad976",
             "",
             "## ClinPGx",
             "",
             "Guideline and clinical annotations from ClinPGx (https://www.clinpgx.org), licensed",
             "under CC BY-SA 4.0 (https://creativecommons.org/licenses/by-sa/4.0/legalcode). Changes:",
             "split into passages (`Chunk {kind: 'guideline' | 'clinical'}`). Adaptations of this",
             "material must be shared under the same licence.",
             "",
             "## Text written by the pipeline",
             "",
             "Chart readings (`Chunk {kind: 'chart'}`, `Figure` title, axes and notes), snapshots",
             "(`Chunk {kind: 'snapshot'}`) and the about-sentences (`Claim`) are the project's own",
             f"text, under this collection's licence ({gp.PIPELINE_LICENSE}). A chart reading describes",
             "a figure of the paper it is linked to (`IN_PAPER`, `OF_FIGURE`) and cites that paper; its",
             "`paper_license` is the paper's licence. On a paper without a redistribution licence, its",
             "title and notes are a short rewrite by a language model (`wording`, `wording_model`), or",
             "are left out. A snapshot is a sentence filled in from a record's",
             "extracted fields, with where in the paper they were found and its DOI: it contains no",
             "text of the paper. About-sentences written from DrugBank fields carry DrugBank's",
             "attribution.",
             "",
             "## Extracted values",
             "",
             "Parameter values, model structures and checks are facts extracted from every paper",
             "the drugs' records come from, closed ones included. Each `Paper` node carries its",
             "`citation`; a value whose source passage is not shipped points at its paper with",
             "`text_withheld: true`.",
             "",
             "## Papers whose text ships",
             "",
             "Passages, captions, abstracts and quotes of the papers below, under each paper's",
             "licence. Papers marked `cite` are open access without a reuse licence: only short",
             "excerpts a parameter cites are quoted, with their source; they are not licensed",
             "under this collection's licence.",
             "",
             "| Authors | Year | Title | Journal | DOI / PMID | Licence | Class |",
             "|---|---|---|---|---|---|---|"]
    for p in papers:
        lic = p.get("license") or "unknown"
        cls = text_class(lic, p.get("oa_status"))
        url = LICENSE_URLS.get(lic.lower(), "")
        ident = f"https://doi.org/{p['doi']}" if p.get("doi") else (f"PMID {p['pmid']}" if p.get("pmid") else "")
        title = str(p.get("title") or "").replace("|", "/")
        lines.append(f"| {_authors(p.get('authors'))} | {p.get('year') or ''} | {title} | "
                     f"{p.get('journal') or ''} | {ident} | {lic}{' ' + url if url else ''} | {cls} |")
    return "\n".join(lines) + "\n"


def render_license(man: dict) -> str:
    return f"""Pharmacolibrary evidence graph — {man['tier']} export ({man['created_at'][:10]})

The database as a collection (its structure, the extracted values, checks, models and the
project's own text) is licensed under Creative Commons Attribution-NonCommercial-ShareAlike
4.0 International: https://creativecommons.org/licenses/by-nc-sa/4.0/legalcode

It is distributed free of charge for non-commercial academic use. Text taken from other
sources keeps its own licence, recorded in each text node's `license` property; see NOTICE
for the attribution those licences require. Short excerpts from open-access papers without a
reuse licence (class `cite` in NOTICE) are quoted for citation only and are not covered by
this licence.
"""


def render_free_hosting(man: dict, dep: ge.Deployment) -> str:
    """The demo README's section on hosting it for free. Upload to AuraDB Free is untested
    (the export plan), and the README says so."""
    aura = man.get("aura_free") or {}
    fit = "fits" if aura.get("fits") else "does NOT fit"
    return f"""
## Free public hosting

**The password of a Neo4j instance is an admin login. Do not publish it.** Community Edition and
this package create only that one user, so readers should go through an application that holds
it, not connect with it themselves.

**AuraDB Free.** Limits: 200,000 nodes, 400,000 relationships, 1 GB. This export {fit}:
{man['counts']['nodes']:,} nodes, {man['counts']['relationships']:,} relationships, store
{ge.human(aura.get('database_bytes') or 0)}. Create an instance, then upload with the command
below, or use the console's restore from a backup file (dumps up to 4 GB). Keep the dump: AuraDB
Free has no backups, one instance per account, pauses an instance after 3 days without a write,
and deletes it after 30 days paused. Check these limits in Neo4j's documentation before relying
on them. This dump has not been test-uploaded to an Aura instance.

**Any free or small VM with Docker.** `./load.sh` and `./run.sh` need about 2 GB of RAM for Neo4j
and {ge.human((man.get('dump_bytes') or 0) * 8)} of disk. The database starts read-only with a
{dep.tx_timeout} query timeout. Read-only protects the data but not the admin login: keep
the ports on 127.0.0.1 and put a TLS proxy or an application in front of them.

**Licence.** The hosted copy must stay non-commercial: no fee, paid tier or advertising (`LICENSE`).
"""


def render_public_readme(man: dict, dep: ge.Deployment = ge.DEFAULT_DEPLOYMENT) -> str:
    c, size, aura = man["counts"], man.get("store_bytes"), man.get("aura_free")
    fit = ("fits" if aura and aura["fits"] else "does NOT fit") if aura else "not measured"
    failed = man.get("drugs_failed") or []
    drugs = [d for d in man["drugs"] if d not in failed]
    left_out = f" Left out by the build: {', '.join(d.removeprefix('drug_') for d in failed)}." if failed else ""
    return f"""# Pharmacolibrary evidence graph — {man['tier']} export ({man['created_at'][:10]})

Contents: {TIER_TEXT[man['tier']]}.
Drugs: {', '.join(d.removeprefix('drug_') for d in drugs) if len(drugs) <= 60 else f"{len(drugs):,}"}.{left_out}

Free for non-commercial academic use: see `LICENSE` and, for the sources of the text it holds,
`NOTICE`. Facts (parameter values, model structures, checks) come from every paper the drugs'
records cite; the text of a paper ships only where its licence allows (`manifest.json`
→ `policy`).

| | |
|---|---|
| Neo4j | {man['neo4j'].get('version', '?')} {man['neo4j'].get('edition', '')}, image `{man['neo4j_image']}` |
| Nodes / relationships | {c['nodes']:,} / {c['relationships']:,} |
| Chunks (passages) | {c['chunks']:,}, {man['vectors'].get('copied', 0):,} with a {man['vectors'].get('dimensions')}-d vector |
| Store on disk, transaction logs included | {ge.human(size) if size else '?'}; AuraDB Free (200k nodes, 400k relationships, 1 GB): {fit} |
| Built from | git {man['git'].get('revision')}, graph loader v{man['graph_loader_version']} |

## Load and run (Docker)

```bash
sha256sum -c SHA256SUMS
./load.sh                                # → volume {dep.volume}
NEO4J_PASSWORD=$(openssl rand -hex 20) ./run.sh     # or: docker compose up -d
```

Bolt answers on `bolt://localhost:{dep.bolt}`, the browser on `http://localhost:{dep.http}`
{'(container `' + dep.container + '`, read-only)' if dep.read_only else '(container `' + dep.container + '`)'}. The dump
loads into Neo4j {man['neo4j'].get('version', '?')} or newer. Keep the password: it is set on the first start of the volume.

## Neo4j AuraDB

```bash
export NEO4J_PASSWORD=<aura password>    # read from the environment, so it stays out of `ps`
docker run --rm -e NEO4J_PASSWORD -v "$PWD:/backups:ro" {man['neo4j_image']} neo4j-admin database upload neo4j \\
  --from-path=/backups --to-uri=neo4j+s://<id>.databases.neo4j.io --to-user=neo4j \\
  --overwrite-destination=true
```
{render_free_hosting(man, dep) if man['tier'] == 'demo' else ''}
## Search

Chunks carry `embedding` ({', '.join(man['vectors'].get('models', {})) or 'none'}), indexed by
`g_chunk_embedding` (cosine). A question must be embedded with the same model to query it.
"""


# ── the run ────────────────────────────────────────────────────────────────────────────────

def export_filtered(tier: str, source: str, out_root: Path, *, dry_run: bool,
                    keep_scratch: bool, skip_space_check: bool, resume: bool = False,
                    embed_missing: bool = False) -> int:
    policy = tier
    dep = DEPLOYMENTS[tier]
    live_cfg = gs.config()
    if not live_cfg:
        raise SystemExit("[graph-export] no graph configured (PK_GRAPH_URI or pharmacolibrary.local.json)")
    info = ge.container_info()
    image = info["image"] if info else "neo4j:2026.04-community"
    dirs = source_dirs(source)
    drugbank = drugbank_release()
    release = _release_text(drugbank)
    pol = gp.POLICIES[policy]
    n_tox = sum(1 for _, t in dirs if t)
    ge._say(f"tier {tier}, source {source}: {len(dirs) - n_tox} drug(s), {n_tox} toxin(s); "
            f"policy {policy}: " + "; ".join(f"{k} {'/'.join(sorted(getattr(pol, k))) or '-'}"
                                            for k in ("drop", "fulltext", "abstract", "cited")))

    date = dt.date.today().strftime("%Y%m%d")
    pkg = out_root.expanduser().resolve() / f"graph-{package_label(tier, source)}-{date}"
    if pkg.exists() and not dry_run:
        ge._say(f"{pkg} already exists; remove it or export on another day")
        return 2

    t0 = time.monotonic()
    wording = fw.load()
    ge._say(f"{len(wording):,} figure rewrite(s) from {fw.WORDING_FILE.name}; a figure field without "
            "one is left out on papers without a redistribution licence")
    licences = shared_licences(dirs)
    ge._say(f"{len(licences):,} shared paper(s) with differing licences across drug folders: "
            f"one licence each [{time.monotonic() - t0:.0f} s]")
    if dry_run:
        total: dict = {}
        rows = {"nodes": 0, "relationships": 0}
        for d, tox in dirs:
            with toxin_mode(tox):
                g, rep = filtered_rows(d, policy, release, licences, wording)
            _add(total, rep)
            n = g["counts"]
            rows["nodes"] += sum(n.get(k, 0) for k in (
                "papers", "tables", "chunks", "figures", "records", "parameters", "models",
                "simulations", "claims", "compounds", "drug_chunks", "guidelines", "annotations",
                "guideline_chunks", "annotation_chunks", "references")) + 1
            rows["relationships"] += sum(v for k, v in n.items() if k not in (
                "tables", "chunks", "figures", "records", "parameters", "models", "simulations",
                "claims", "compounds", "qcodes", "genes", "atc", "categories")) + n.get("chunks", 0)
            if len(dirs) <= 50:
                ge._say(f"  {d.name}: chunks {rep['chunks_kept']} kept ({rep['chart_chunks_kept']} "
                        f"chart) / {rep['chunks_dropped']} left out, papers {rep['papers']}, "
                        f"records dropped {rep['records_dropped']}")
        vec = total.get("chunks_kept", 0) * 2560 * 4
        ge._say(f"total: {json.dumps(total)}")
        ge._say(f"estimate (before shared nodes merge): ~{rows['nodes']:,} nodes, "
                f"~{rows['relationships']:,} relationships, vectors ~{ge.human(vec)} "
                f"(AuraDB Free: 200,000 / 400,000 / 1 GB)")
        ge._say("dry run: nothing was written")
        return 0

    scfg = resume_scratch() if resume else None
    if resume and scfg is None:
        ge._say(f"--resume: no scratch container {SCRATCH_CONTAINER} to resume; starting afresh")
    if scfg is None:
        free = docker_free_bytes()
        if free is not None and free < SCRATCH_DISK[tier] and not skip_space_check:
            ge._say(f"Docker's disk has {ge.human(free)} free; tier {tier} needs about "
                    f"{ge.human(SCRATCH_DISK[tier])} for the scratch store (--skip-space-check)")
            return 2
        ge._say(f"starting scratch Neo4j {SCRATCH_CONTAINER} on 127.0.0.1:{SCRATCH_BOLT} ...")
        scfg = start_scratch(image, secrets.token_hex(20), tier)
    live = gs._driver(live_cfg)
    scratch = _driver(scfg)
    failed: list[str] = []
    try:
        for stmt in gs.SCHEMA:
            scratch.execute_query(stmt, database_=ge.DATABASE)
        done = {r["slug"] for r in ge._rows(scratch, "MATCH (d:Drug) WHERE d.export_report IS NOT NULL "
                                                     "RETURN d.slug AS slug")}
        todo = [(d, t) for d, t in dirs if d.name not in done]
        if done:
            ge._say(f"resuming: {len(done):,} already written, {len(todo):,} to go")
        t0 = time.monotonic()
        every = 1 if len(todo) <= 30 else 200
        for i, (d, tox) in enumerate(todo, 1):
            try:
                with toxin_mode(tox):
                    g, rep = filtered_rows(d, policy, release, licences, wording)
                    write_rows(scratch, g, gs.input_hash(d), rep)
            except Exception as exc:                        # noqa: BLE001 — one drug, not the run
                failed.append(d.name)
                ge._say(f"  FAILED {d.name}: {type(exc).__name__}: {str(exc)[:200]}")
                continue
            if i % every == 0 or i == len(todo):
                el = time.monotonic() - t0
                ge._say(f"  [{i:,}/{len(todo):,}] {d.name}: {rep['chunks_kept']} chunks "
                        f"[{el:.0f} s, ETA {el / i * (len(todo) - i) / 60:.0f} min]")
        total: dict = {}
        reports = ge._rows(scratch, "MATCH (d:Drug) WHERE d.export_report IS NOT NULL "
                                    "RETURN d.slug AS slug, d.export_report AS rep")
        for r in reports:
            _add(total, json.loads(r["rep"]))
        written = {r["slug"] for r in reports}
        missing = sorted(d.name for d, _ in dirs if d.name not in written)
        if missing:
            # a drug whose files collect() cannot read is left out, as a live sync leaves it
            # unsynced; the manifest names it. --keep-scratch + --resume retries them.
            ge._say(f"WARNING {len(missing)} drug(s) failed and are not in the export: "
                    f"{', '.join(missing[:10])}" + (" ..." if len(missing) > 10 else ""))
        scratch.execute_query("MATCH (d:Drug) REMOVE d.export_report", database_=ge.DATABASE)

        ge._say("copying vectors from the live graph ...")
        vectors = copy_vectors(live, scratch)
        ge._say(f"  {vectors['copied']:,} of {vectors['chunks']:,} chunks; {vectors['missing']:,} have "
                "no vector to copy (none in the live graph, or text rebuilt for the export)")
        if embed_missing and vectors["missing"]:
            ge._say(f"embedding the {vectors['missing']:,} missing vectors for the export ...")
            vectors = embed_missing_vectors(scratch, vectors)
        ge._say("verifying ...")
        problems, warnings = verify(scratch, live, policy)
        for w in warnings:
            ge._say(f"  WARNING {w}")
        if problems:
            for p in problems[:25]:
                ge._say(f"  PROBLEM {p}")
            ge._say(f"verification failed ({len(problems)} problem(s)); no dump written. "
                    f"Scratch container {SCRATCH_CONTAINER} left running for inspection.")
            keep_scratch = True
            return 1
        ge._say("  clean")
        stats = ge.collect_stats(scratch)
        store = ge.store_bytes(SCRATCH_CONTAINER)
        database = ge.store_bytes(SCRATCH_CONTAINER, logs=False)
        papers = shipped_papers(scratch)
        scratch.close()

        man = ge.manifest(tier, stats, image=image, container={}, store=store)
        man.update(
            distribution="public, free of charge, non-commercial academic use (LICENSE, NOTICE)",
            source=source, drugs=sorted(d.name for d, _ in dirs),
            policy={"name": policy, **{k: sorted(getattr(pol, k))
                                       for k in ("drop", "fulltext", "abstract", "cited",
                                                 "pipeline_kinds")}},
            policy_report=total, vectors=vectors, papers_with_text=len(papers),
            store_bytes=store, drugbank=drugbank, verification_warnings=warnings,
            drugs_failed=missing,
            papers_values_only=stats["labels"].get("Paper", 0) - len(papers))
        # the database files, not the transaction logs: a dump does not carry the logs
        man["aura_free"] = {**AURA_FREE, "database_bytes": database,
                            "fits": stats["nodes"] <= AURA_FREE["nodes"]
                            and stats["relationships"] <= AURA_FREE["relationships"]
                            and database <= AURA_FREE["store_bytes"]}

        ok, free = ge.space_ok(pkg, store)
        if not ok and not skip_space_check:
            ge._say(f"not enough space in {pkg.parent} ({ge.human(free)} free, store {ge.human(store)}); "
                    "the build is kept: rerun with --resume and another --out")
            keep_scratch = True
            return 2
        pkg.mkdir(parents=True)
        ge._say("stopping scratch and dumping ...")
        ge._run(["docker", "stop", "--time", "120", SCRATCH_CONTAINER])
        dump = ge.dump_stopped(image, SCRATCH_VOLUME, pkg)
        man["dump_bytes"] = dump.stat().st_size
        ge.write_package(pkg, man, dep)
        (pkg / "README.md").write_text(render_public_readme(man, dep), encoding="utf-8")
        (pkg / "NOTICE.md").write_text(render_notice(man, papers, man["drugbank"]), encoding="utf-8")
        (pkg / "LICENSE").write_text(render_license(man), encoding="utf-8")
        ge._say("checksums ...")
        ge.write_sums(pkg)
    finally:
        live.close()
        gs._DRIVER = None
        if not keep_scratch:
            remove_scratch()
    c = man["counts"]
    ge._say(f"done: {pkg}")
    ge._say(f"  {c['nodes']:,} nodes, {c['relationships']:,} relationships, {c['chunks']:,} chunks, "
            f"{len(papers):,} papers with text; store {ge.human(store)}; "
            f"AuraDB Free: {'fits' if man['aura_free']['fits'] else 'does not fit'}")
    for p in sorted(pkg.iterdir()):
        ge._say(f"  {p.name:22s} {ge.human(p.stat().st_size)}")
    return 0
