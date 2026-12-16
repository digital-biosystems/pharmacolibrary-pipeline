"""The template FMUs drop the two unused runtime files whose licence is AGPL/GPL-only.

prune_unused_sources() removes UNUSED_COPYLEFT_SOURCES, keeps a file that another entry names
(it may be compiled in), and leaves every other entry byte-for-byte as it was.
"""
import zipfile
from pathlib import Path

from pharmacolib.export import fmu

AGPL, GPL = fmu.UNUSED_COPYLEFT_SOURCES


def _fmu(path: Path, entries: dict[str, bytes]) -> Path:
    with zipfile.ZipFile(path, "w", zipfile.ZIP_DEFLATED) as z:
        for name, data in entries.items():
            z.writestr(zipfile.ZipInfo(name, date_time=(2026, 1, 1, 0, 0, 0)), data)
    return path


def _entries(path: Path) -> dict[str, bytes]:
    with zipfile.ZipFile(path) as z:
        return {n: z.read(n) for n in z.namelist()}


def test_unused_copyleft_files_are_removed(tmp_path):
    keep = {"modelDescription.xml": b"<fmiModelDescription/>",
            "sources/model.c": b'#include "simulation_data.h"\n'}
    f = _fmu(tmp_path / "PK_1C.fmu", {**keep, AGPL: b"/* AGPL */", GPL: b"/* GPL */"})
    assert sorted(fmu.prune_unused_sources(f)) == sorted([AGPL, GPL])
    assert _entries(f) == keep


def test_a_file_another_entry_names_is_kept(tmp_path):
    f = _fmu(tmp_path / "PK_1C.fmu", {"sources/model.c": b'#include "sundials_util.h"\n',
                                     AGPL: b"/* AGPL */", GPL: b"/* GPL */"})
    assert fmu.prune_unused_sources(f) == [GPL]
    assert AGPL in _entries(f)


def test_nothing_to_remove_leaves_the_file_untouched(tmp_path):
    f = _fmu(tmp_path / "PK_1C.fmu", {"sources/model.c": b"int x;\n"})
    before = f.read_bytes()
    assert fmu.prune_unused_sources(f) == []
    assert f.read_bytes() == before


def test_pruning_is_deterministic(tmp_path):
    entries = {"sources/model.c": b"int x;\n", AGPL: b"a", GPL: b"g"}
    a = _fmu(tmp_path / "a.fmu", entries)
    b = _fmu(tmp_path / "b.fmu", entries)
    fmu.prune_unused_sources(a)
    fmu.prune_unused_sources(b)
    assert a.read_bytes() == b.read_bytes()
