"""export.graph_export (tier 1): the checks and package files, without docker
or a database."""
from __future__ import annotations

import datetime as dt
import hashlib
import json
import subprocess

import yaml

from pharmacolib.export import graph_export as ge

STATS = {
    "neo4j": {"version": "2026.04.0", "edition": "community"},
    "nodes": 10, "relationships": 20,
    "labels": {"Chunk": 6, "Drug": 1, "Paper": 3}, "relationship_types": {"IN_PAPER": 20},
    "chunks": [{"kind": "fulltext", "open_text": False, "n": 4, "with_vector": 4},
               {"kind": "fulltext", "open_text": True, "n": 2, "with_vector": 2}],
    "papers_by_license": [{"license": "unknown", "n": 2}, {"license": "cc-by", "n": 1}],
    "embedding_models": [{"model": "qwen3-embedding-4b", "n": 6}],
    "vector_indexes": [{"name": "g_chunk_embedding", "state": "ONLINE", "population_percent": 100.0,
                        "labels": ["Chunk"], "properties": ["embedding"], "dimensions": 2560,
                        "similarity": "cosine"}],
    "drugs_by_loader_version": [{"loader_version": 5, "n": 1}],
}
IMAGE = "neo4j:2026.04-community"


def _manifest():
    return ge.manifest("full", STATS, image=IMAGE, container={"heap": "4G", "pagecache": "8G"},
                       store=25 * 2**30, now=dt.datetime(2026, 11, 3, 12, 0).astimezone())


def test_uri_must_address_the_containers_bolt_port():
    assert ge.uri_matches_container("bolt://localhost:7688", 7688)
    assert ge.uri_matches_container("neo4j://127.0.0.1:7688", 7688)
    assert not ge.uri_matches_container("bolt://localhost:7687", 7688)    # another database
    assert not ge.uri_matches_container("bolt://localhost", 7688)         # default port 7687
    assert not ge.uri_matches_container("neo4j+s://x.databases.neo4j.io", 7688)
    assert not ge.uri_matches_container("bolt://localhost:7688", None)


def test_manifest_counts_and_internal_marking():
    man = _manifest()
    assert man["tier"] == "full" and man["distribution"].startswith("INTERNAL")
    assert man["counts"] == {"nodes": 10, "relationships": 20, "chunks": 6, "chunks_open_text": 2}
    assert man["neo4j_image"] == IMAGE and man["dump"] == "neo4j.dump"
    assert man["graph_loader_version"] == ge.gs.LOADER_VERSION
    json.dumps(man, default=str)


def test_package_files_and_checksums(tmp_path):
    man = _manifest()
    (tmp_path / "neo4j.dump").write_bytes(b"dump bytes")
    ge.write_package(tmp_path, man)
    ge.write_sums(tmp_path)
    names = {p.name for p in tmp_path.iterdir()}
    assert names == {"neo4j.dump", "manifest.json", "README.md", "load.sh", "run.sh",
                     "docker-compose.yml", "SHA256SUMS"}
    sums = dict(reversed(line.split("  ")) for line in (tmp_path / "SHA256SUMS").read_text().splitlines())
    assert set(sums) == names - {"SHA256SUMS"}
    assert sums["neo4j.dump"] == hashlib.sha256(b"dump bytes").hexdigest()
    readme = (tmp_path / "README.md").read_text()
    assert "INTERNAL" in readme.splitlines()[2]
    assert "2560-d" in readme
    assert (tmp_path / "load.sh").stat().st_mode & 0o111


def test_load_sh_is_valid_bash_and_names_the_image(tmp_path):
    script = ge.render_load_sh(IMAGE)
    assert IMAGE in script and "--overwrite-destination=$OVERWRITE" in script
    p = tmp_path / "load.sh"
    p.write_text(script)
    assert subprocess.run(["bash", "-n", str(p)]).returncode == 0


def test_run_sh_is_valid_bash_and_matches_compose_settings(tmp_path):
    script = ge.render_run_sh(IMAGE)
    p = tmp_path / "run.sh"
    p.write_text(script)
    assert subprocess.run(["bash", "-n", str(p)]).returncode == 0
    compose = ge.render_compose(IMAGE)
    for setting in ("NEO4J_server_memory_heap_max__size", "NEO4J_server_memory_pagecache_size",
                    "NEO4J_db_tx__log_rotation_retention__policy", "NEO4J_server_databases_read__only"):
        assert setting in script and setting in compose
    assert "127.0.0.1:${NEO4J_BOLT_PORT:-7687}:7687" in script


def test_compose_is_valid_yaml_without_a_password():
    doc = yaml.safe_load(ge.render_compose(IMAGE))
    svc = doc["services"]["neo4j"]
    assert IMAGE in svc["image"]
    assert svc["environment"]["NEO4J_AUTH"] == "neo4j/${NEO4J_PASSWORD:?set NEO4J_PASSWORD}"
    assert all(p.startswith("127.0.0.1:") for p in svc["ports"])
    assert doc["volumes"]["data"]["external"] is True


def test_space_check_walks_up_to_an_existing_directory(tmp_path):
    ok, free = ge.space_ok(tmp_path / "not" / "yet" / "there", 1)
    assert ok and free > 0
    ok, _ = ge.space_ok(tmp_path, free * 10)
    assert not ok


def test_unknown_tier_is_refused():
    import pytest
    with pytest.raises(SystemExit):
        ge.main(["--tier", "everything", "--dry-run"])


def test_open_source_all_spans_drugs_and_toxins(monkeypatch):
    from pathlib import Path
    from pharmacolib.export import graph_export_filtered as gf
    fake = {"all": [Path("drug_a"), Path("drug_b")], "toxins": [Path("toxin_c")],
            "ttd": [Path("toxin_d")], "ddd": [Path("drug_a")]}
    monkeypatch.setattr(gf.paths, "resolve_source_dirs", lambda s: fake[s])
    assert gf.source_dirs("all") == [(Path("drug_a"), False), (Path("drug_b"), False),
                                     (Path("toxin_c"), True)]
    assert gf.source_dirs("ttd") == [(Path("toxin_d"), True)]
    assert gf.source_dirs("ddd") == [(Path("drug_a"), False)]


def test_toxin_mode_is_restored(monkeypatch):
    import os
    from pharmacolib.export import graph_export_filtered as gf
    monkeypatch.delenv("PHARMACOLIB_TOXIN_MODE", raising=False)
    with gf.toxin_mode(True):
        assert os.environ["PHARMACOLIB_TOXIN_MODE"] == "1"
    assert "PHARMACOLIB_TOXIN_MODE" not in os.environ
    monkeypatch.setenv("PHARMACOLIB_TOXIN_MODE", "1")
    with gf.toxin_mode(False):
        assert "PHARMACOLIB_TOXIN_MODE" not in os.environ
    assert os.environ["PHARMACOLIB_TOXIN_MODE"] == "1"


def test_panels_combine_and_a_shared_drug_is_written_once(monkeypatch):
    from pathlib import Path
    from pharmacolib.export import graph_export_filtered as gf
    fake = {"ddd": [Path("drug_a"), Path("drug_b")], "dbs": [Path("drug_b"), Path("drug_c")],
            "ttd": [Path("toxin_d")]}
    monkeypatch.setattr(gf.paths, "resolve_source_dirs", lambda s: fake[s])
    assert gf.source_dirs("ddd,dbs") == [(Path("drug_a"), False), (Path("drug_b"), False),
                                         (Path("drug_c"), False)]
    assert gf.source_dirs("ddd, ttd") == [(Path("drug_a"), False), (Path("drug_b"), False),
                                          (Path("toxin_d"), True)]


def test_package_label_names_a_non_default_scope():
    from pharmacolib.export import graph_export_filtered as gf
    assert gf.package_label("demo", gf.DEMO_SOURCE) == "demo"
    assert gf.package_label("demo", "ddd") == "demo-ddd"
    assert gf.package_label("demo", "ddd,dbs") == "demo-ddd-dbs"
    assert gf.package_label("open", "all") == "open"


def test_demo_package_never_meets_the_live_graph_and_starts_read_only(tmp_path):
    from pharmacolib.export import graph_export_filtered as gf
    dep = gf.DEPLOYMENTS["demo"]
    assert dep.container != ge.CONTAINER and dep.volume != ge.VOLUME
    assert {dep.bolt, dep.http}.isdisjoint({7474, 7475, 7476, 7687, 7688, 7689})
    for name, text in (("load.sh", ge.render_load_sh(IMAGE, dep)), ("run.sh", ge.render_run_sh(IMAGE, dep))):
        p = tmp_path / name
        p.write_text(text)
        assert subprocess.run(["bash", "-n", str(p)]).returncode == 0
        assert ge.VOLUME not in text and dep.volume in text
    assert '"${NEO4J_READ_ONLY:-1}" == 1' in ge.render_run_sh(IMAGE, dep)
    env = yaml.safe_load(ge.render_compose(IMAGE, dep))["services"]["neo4j"]["environment"]
    assert env["NEO4J_server_databases_read__only"] == "neo4j"
    assert env["NEO4J_db_transaction_timeout"] == "60s"
    # the plain tiers keep their settings
    plain = yaml.safe_load(ge.render_compose(IMAGE))["services"]["neo4j"]["environment"]
    assert "NEO4J_server_databases_read__only" not in plain
    assert "NEO4J_db_transaction_timeout" not in plain


def test_embed_missing_writes_through_the_driver_it_is_given(monkeypatch):
    """The live graph's driver sits in graph_sync's cache during an export: nothing may reach it."""
    from pharmacolib.export import graph_export_filtered as gf

    class Fake:
        def __init__(self, rows=()):
            self.rows, self.writes = list(rows), []

        def execute_query(self, q, params=None, **kw):
            self.writes.append((q, params))
            return ([], None, None)

    scratch = Fake()
    live = Fake()
    monkeypatch.setattr(gf.gs, "_DRIVER", live)
    monkeypatch.setattr(gf.ge, "_rows", lambda drv, q, **kw: [{"key": "k1", "text": "a"},
                                                              {"key": "k2", "text": "b"}])
    monkeypatch.setattr(gf.gs, "embedder", lambda backend, model: lambda t: [[0.5, 0.5] for _ in t])
    monkeypatch.setattr(gf.gs, "_vector_index", lambda drv, db, dim: None)
    out = gf.embed_missing_vectors(scratch, {"chunks": 3, "copied": 1, "missing": 2, "dimensions": 2,
                                             "models": {"m": 1}})
    assert not live.writes and scratch.writes
    assert out["missing"] == 0 and out["copied"] == 3 and out["models"] == {"m": 3}
    assert out["embedded_for_export"] == 2


def test_shared_licences_give_a_paper_one_licence_across_its_drug_folders(tmp_path):
    import yaml
    from pharmacolib.export import graph_export_filtered as gf
    a, b = tmp_path / "drug_a", tmp_path / "drug_b"
    for d in (a, b):
        (d / "papers").mkdir(parents=True)
    (a / "papers" / "X_2015_metadata.yaml").write_text(yaml.safe_dump(
        {"doi": "10.1/x", "license": "other-oa", "oa_status": "green", "license_source": "s"}))
    (b / "papers" / "X_2015_metadata.yaml").write_text(yaml.safe_dump({"doi": "10.1/x"}))
    (a / "papers" / "Y_2015_metadata.yaml").write_text(yaml.safe_dump({"doi": "10.1/y", "license": "cc-by"}))
    (b / "papers" / "Y_2015_metadata.yaml").write_text(yaml.safe_dump({"doi": "10.1/y", "license": "cc-by"}))
    licences = gf.shared_licences([(a, False), (b, False)])
    assert list(licences) == ["10.1/x"]

    g = {"papers": [{"key": "10.1/x", "props": {"key": "10.1/x", "license": "unknown"}}],
         "chunks": [{"key": "c", "paper": "10.1/x", "props": {"license": "unknown", "open_text": False}}],
         "tables": [], "figures": [{"key": "f", "paper": "10.1/x", "props": {"license": "unknown"}}]}
    gf.apply_shared_licences(g, licences)
    assert g["papers"][0]["props"]["license"] == "other-oa" and g["papers"][0]["props"]["oa_status"] == "green"
    assert g["chunks"][0]["props"]["license"] == "other-oa" and g["figures"][0]["props"]["license"] == "other-oa"
    assert g["chunks"][0]["props"]["open_text"] is False


def test_public_readme_counts_only_the_drugs_in_the_export_and_names_the_rest():
    from pharmacolib.export import graph_export_filtered as gf

    man = {"tier": "open", "created_at": "2026-11-06T05:06:05", "counts": {"nodes": 1, "relationships": 1, "chunks": 1, "chunks_open_text": 1},
           "drugs": [f"drug_{i}" for i in range(61)] + ["drug_x"], "drugs_failed": ["drug_x"],
           "embedding": {"models": [], "indexes": []}, "neo4j": {"version": "1", "edition": "community"},
           "neo4j_image": "neo4j:1", "git": {"revision": "abc"}, "graph_loader_version": 5,
           "vectors": {"chunks": 1, "copied": 1, "missing": 0, "dimensions": 2560, "models": {"m": 1}}}
    text = gf.render_public_readme(man)
    assert "Drugs: 61. Left out by the build: x." in text


def test_a_chunk_rebuilt_for_the_export_takes_no_vector_from_the_live_graph(monkeypatch):
    from pharmacolib.export import graph_export_filtered as gf

    asked = []

    def rows(_drv, cypher, **kw):
        if "rebuilt" in cypher:
            return [{"key": "same", "rebuilt": False}, {"key": "new", "rebuilt": True}]
        asked.extend(kw["keys"])
        return [{"key": "same", "v": [0.1, 0.2], "model": "m"}]

    class Driver:
        def execute_query(self, *a, **k):
            return None

    monkeypatch.setattr(gf.ge, "_rows", rows)
    monkeypatch.setattr(gf.gs, "_vector_index", lambda *a: None)
    out = gf.copy_vectors(Driver(), Driver())
    assert asked == ["same"]
    assert out["chunks"] == 2 and out["copied"] == 1 and out["missing"] == 1
