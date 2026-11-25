"""The research dataset must not carry the names of the private LLM hosts or the paths of the
machine that generated it. A stage file records which host answered, and a generated run script
names the library path of the machine that wrote it (rc13 shipped both, about 4,100 times)."""
import hashlib
import io
import tarfile

from pharmacolib import publication_safety as ps
from pharmacolib.export import zenodo_pack as zp

HOST = "sasds" + "node03.vito" + ".local"
HOME = "/hom" + "e/someone/Projects/Pharmacolibrary/Pharmacolibrary/package.mo"


def test_host_in_a_stage_file_is_replaced():
    out = ps.scrub_private(f"written_by:\n  backend: ollama\n  host: {HOST}\n  model: m\n")
    assert HOST not in out and "host: configured-endpoint" in out


def test_host_with_a_port_in_a_url_is_replaced():
    out = ps.scrub_private(f"url: http://{HOST}:56456/api")
    assert "vito" not in out and "56456" not in out


def test_library_default_of_a_run_script_becomes_empty_and_other_paths_are_marked():
    src = f'LIB = os.environ.get("PHARMACOLIBRARY_MO", "{HOME}")\n# see {HOME}\n'
    out = ps.scrub_private(src)
    assert 'os.environ.get("PHARMACOLIBRARY_MO", "")' in out
    assert "someone" not in out and "<local-path>" in out


def test_clean_text_is_untouched_and_binary_passes():
    text = "host: configured endpoint\npath: ~/Projects/x and /usr/lib/y\n"
    assert ps.scrub_private(text) == text
    assert zp.scrub_research_bytes("models/x.fmu", b"\xff\xfe" + HOST.encode()) == b"\xff\xfe" + HOST.encode()
    assert zp.scrub_research_bytes("papers/_species.yaml", f"host: {HOST}\n".encode()) == b"host: configured-endpoint\n"


def _verify(tmp_path, name, payload):
    tar_path = tmp_path / "research-drugs-001.tar.gz"
    with tarfile.open(tar_path, "w:gz") as tf:
        info = tarfile.TarInfo(name)
        info.size = len(payload)
        tf.addfile(info, io.BytesIO(payload))
    row = {"archive": tar_path.name, "path": name, "sha256": hashlib.sha256(payload).hexdigest(),
           "kind": "research"}
    return zp.verify_rows(tmp_path, [row], False)


def test_verify_rejects_a_private_host_in_a_research_file(tmp_path, capsys):
    assert _verify(tmp_path, "drugs/drug_x/papers/_species.yaml", f"host: {HOST}\n".encode()) == 1
    assert "private host or machine path" in capsys.readouterr().out


def test_verify_accepts_a_scrubbed_file(tmp_path):
    assert _verify(tmp_path, "drugs/drug_x/papers/_species.yaml", b"host: configured-endpoint\n") == 0
