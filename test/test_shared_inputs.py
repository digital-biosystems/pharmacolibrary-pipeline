"""Bulk source location, safe migration and directory-level ignore contracts."""
import io
import json
import subprocess
import zipfile
from pathlib import Path
from types import SimpleNamespace

import pytest

from pharmacolib import paths
from pharmacolib.inputs import download
from pharmacolib.inputs.migrate import DATASETS, migrate
from pharmacolib.pk import run_state


def test_bulk_inputs_follow_kb_but_tracked_inputs_do_not(tmp_path, monkeypatch):
    monkeypatch.delenv("PHARMACOLIB_INPUTS_ROOT", raising=False)
    monkeypatch.setenv("PHARMACOLIB_KB_ROOT", str(tmp_path / "External Drive"))
    assert paths.raw_inputs_root() == tmp_path / "External Drive" / "inputs"
    assert paths.INPUTS == paths.REPO_ROOT / "data" / "inputs"


def test_bulk_inputs_follow_local_kb_setting(tmp_path, monkeypatch):
    monkeypatch.delenv("PHARMACOLIB_INPUTS_ROOT", raising=False)
    monkeypatch.delenv("PHARMACOLIB_KB_ROOT", raising=False)
    config = tmp_path / "local.json"
    config.write_text(json.dumps({"knowledgebase": "external-kb"}))
    monkeypatch.setattr(paths, "LOCAL_CONFIG", config)
    assert paths.raw_inputs_root() == paths.REPO_ROOT / "external-kb" / "inputs"


@pytest.mark.parametrize("override", ["shared sources", "/external/shared sources", "~/shared sources"])
def test_shared_inputs_override_is_independent_of_overlay(override, monkeypatch):
    monkeypatch.setenv("PHARMACOLIB_INPUTS_ROOT", override)
    monkeypatch.setenv("PHARMACOLIB_KB_ROOT", "/benchmark/overlay")
    expected = Path(override).expanduser()
    if not expected.is_absolute():
        expected = paths.REPO_ROOT / expected
    assert paths.raw_inputs_root() == expected


def test_migration_preserves_downloads_and_is_idempotent(tmp_path):
    source, dest = tmp_path / "data", tmp_path / "Shared Drive" / "inputs"
    for name in DATASETS:
        (source / name).mkdir(parents=True)
        (source / name / "LICENSE.txt").write_bytes(b"licence\n")
        (source / name / "download.bin").write_bytes(b"\x00\xffdataset")
    tracked = source / "pk_ontology"
    tracked.mkdir()
    assert len(migrate(source, dest)) == len(DATASETS)
    assert not dest.exists()                 # preview changes nothing
    assert len(migrate(source, dest, apply=True)) == len(DATASETS)
    for name in DATASETS:
        assert not (source / name).exists()
        assert (dest / name / "download.bin").read_bytes() == b"\x00\xffdataset"
        assert (dest / name / "LICENSE.txt").read_bytes() == b"licence\n"
    assert tracked.is_dir()
    assert migrate(source, dest, apply=True) == []


@pytest.mark.parametrize("symlink", [False, True])
def test_migration_preflights_all_conflicts_before_moving(tmp_path, symlink):
    source, dest = tmp_path / "data", tmp_path / "inputs"
    (source / "drugbank").mkdir(parents=True)
    (source / "pubchem").mkdir()
    dest.mkdir()
    if symlink:
        (dest / "pubchem").symlink_to(tmp_path / "missing", target_is_directory=True)
    else:
        (dest / "pubchem").mkdir()
    with pytest.raises(FileExistsError, match="Refusing to overwrite"):
        migrate(source, dest, apply=True)
    assert (source / "drugbank").is_dir()
    assert not (dest / "drugbank").exists()


def test_migration_can_target_external_symlink(tmp_path):
    source, external, dest = tmp_path / "data", tmp_path / "external", tmp_path / "inputs"
    (source / "t3db").mkdir(parents=True)
    (source / "t3db" / "toxins.xml").write_text("<toxins/>")
    external.mkdir()
    dest.symlink_to(external, target_is_directory=True)
    migrate(source, dest, apply=True)
    assert (external / "t3db" / "toxins.xml").read_text() == "<toxins/>"


@pytest.mark.parametrize("dataset", ["ema", "clinpgx", "t3db"])
def test_downloaders_write_to_shared_inputs(dataset, tmp_path, monkeypatch):
    monkeypatch.setenv("PHARMACOLIB_INPUTS_ROOT", str(tmp_path))
    archive = io.BytesIO()
    member = "toxins.xml" if dataset == "t3db" else "drugs.tsv"
    with zipfile.ZipFile(archive, "w") as zf:
        zf.writestr(member, "downloaded snapshot")
    response = SimpleNamespace(raise_for_status=lambda: None, json=lambda: [], content=archive.getvalue())
    monkeypatch.setattr(download.requests, "get", lambda *a, **kw: response)
    if dataset == "clinpgx":
        download.download_clinpgx(only=["drugs"])
        target = tmp_path / dataset / "drugs" / member
    elif dataset == "t3db":
        download.download_t3db()
        target = tmp_path / dataset / member
    else:
        download.download_ema()
        target = tmp_path / dataset / next(iter(download.EMA_URLS))
    assert target.is_file()


def test_run_record_atomic_write_uses_ignored_scratch(tmp_path, monkeypatch):
    replacements = []
    replace = Path.replace

    def capture(source, destination):
        replacements.append((source, destination))
        return replace(source, destination)

    monkeypatch.setattr(Path, "replace", capture)
    result = run_state.write_record("ddd", {"status": "finished"}, runs_dir=tmp_path)
    assert result == tmp_path / "ddd.json"
    assert json.loads(result.read_text()) == {"status": "finished"}
    [(scratch, destination)] = replacements
    assert scratch.parent == tmp_path / ".tmp"
    assert destination == result
    assert not scratch.exists()
    assert not list((tmp_path / ".tmp").iterdir())


def test_whole_directories_ignored_without_hiding_authored_data(tmp_path):
    ignored = ["knowledgebase/inputs/pubchem/compounds.tsv.gz",
               "knowledgebase/inputs/clinpgx/LICENSE.txt", "data/runs/traces/future-format.txt",
               "data/runs/.runtime/dg-queue-stop", "data/runs/.tmp/ddd.json.tmp",
               "data/derived/future-format.txt", "data/rag/future-format.txt",
               "data/runs/ddd.json", "data/runs/findings/ddd.md", "data/runs/.dg-queue-x.txt",
               "data/eval/query_chat/none.json", "data/runs/cloudflare_hosts.yaml",
               "data/_templates/svg/PK_1C.svg", "data/graph_export/figure_wording.jsonl"]
    tracked = ["data/inputs/pk_ontology/pk_parameters.csv", "data/benchmarks/history.jsonl",
               "scripts/data/PUBCHEM.md"]
    # the repository's rules in a scratch repository: in a checkout where knowledgebase/ is a
    # symlink to an external drive, git refuses a path "beyond a symbolic link"
    subprocess.run(["git", "init", "-q", str(tmp_path)], check=True)
    (tmp_path / ".gitignore").write_bytes((paths.REPO_ROOT / ".gitignore").read_bytes())
    result = subprocess.run(["git", "check-ignore", "--no-index", "--stdin"],
                            input=("\n".join(ignored + tracked) + "\n").encode(),
                            capture_output=True, cwd=tmp_path, check=True)
    assert result.stdout.decode().splitlines() == ignored
