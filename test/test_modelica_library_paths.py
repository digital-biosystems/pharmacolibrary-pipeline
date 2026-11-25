"""The Pharmacolibrary package.mo is found through the environment, an optional local setting or a
checkout beside this one, never through a path of one machine."""
import json

from pharmacolib import paths, publication_safety


def _lib(tmp_path, name="lib"):
    pkg = tmp_path / name / "Pharmacolibrary"
    pkg.mkdir(parents=True)
    (pkg / "package.mo").write_text("package Pharmacolibrary end Pharmacolibrary;", encoding="utf-8")
    return str(pkg / "package.mo")


def test_environment_wins_and_is_taken_as_given(monkeypatch, tmp_path):
    a, b = _lib(tmp_path, "a"), _lib(tmp_path, "b")
    monkeypatch.setenv("PHARMACOLIBRARY_MO", a + ":" + b)
    assert paths.modelica_library_paths() == [a, b]


def test_local_setting_is_used_without_the_environment(monkeypatch, tmp_path):
    lib = _lib(tmp_path)
    cfg = tmp_path / "local.json"
    cfg.write_text(json.dumps({"modelica_library": lib}), encoding="utf-8")
    monkeypatch.delenv("PHARMACOLIBRARY_MO", raising=False)
    monkeypatch.setattr(paths, "LOCAL_CONFIG", cfg)
    assert paths.modelica_library_paths() == [lib]
    monkeypatch.delenv("PHARMACOLIBRARY_DIR", raising=False)
    assert str(paths.modelica_library_dir()) == str(tmp_path / "lib" / "Pharmacolibrary")


def test_nothing_configured_gives_an_empty_list_not_a_guess(monkeypatch, tmp_path):
    monkeypatch.delenv("PHARMACOLIBRARY_MO", raising=False)
    monkeypatch.setattr(paths, "LOCAL_CONFIG", tmp_path / "missing.json")
    monkeypatch.setattr(paths.Path, "home", classmethod(lambda cls: tmp_path / "home"))
    monkeypatch.setattr(paths, "REPO_ROOT", tmp_path / "repo")
    assert paths.modelica_library_paths() == []


def test_machine_paths_are_recognised_by_the_public_tree_check():
    pat = publication_safety.PRIVATE_PATH
    assert pat.search("/hom" + "e/someone/Projects/x")
    assert pat.search("/vagrant" + "_data/share")
    assert not pat.search("~/Projects/Pharmacolibrary and /usr/lib")
