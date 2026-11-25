"""engineer_agent: simulation with omc in an OpenModelica Docker image (PK_OMC_DOCKER).

No Docker needed: subprocess.run is replaced by a fake omc that checks the command and the
.mos script it was given and writes the CSV result omc would write."""
import subprocess
from pathlib import Path

import pytest

from pharmacolib.pk import engineer_agent as ea


@pytest.fixture
def model(tmp_path):
    mo = tmp_path / "kb dir" / "models" / "modelica" / "Drug_Paper2020_final.mo"
    mo.parent.mkdir(parents=True)
    mo.write_text("model Drug_Paper2020_final\n  extends Lib.PK_1C;\nend Drug_Paper2020_final;\n")
    lib = tmp_path / "Pharmacolibrary" / "Pharmacolibrary" / "package.mo"
    lib.parent.mkdir(parents=True)
    lib.write_text("package Pharmacolibrary end Pharmacolibrary;\n")
    return mo, lib


def _fake_omc(seen, columns="time,central.C,C_central", rows=("0,0,0", "60,1.5,1.5")):
    def run(cmd, capture_output, text, timeout):
        build = Path(cmd[cmd.index("-w") + 1])
        seen.update(cmd=cmd, script=(build / "run.mos").read_text())
        name = seen["script"].split("simulate(")[1].split(",")[0]
        (build / f"{name}_res.csv").write_text(
            ",".join(f'"{c}"' for c in columns.split(",")) + "\n" + "\n".join(rows) + "\n")
        return subprocess.CompletedProcess(cmd, 0, "", "")
    return run


def test_docker_simulation_reads_the_csv_and_mounts_read_only(model, monkeypatch):
    mo, lib = model
    seen = {}
    monkeypatch.setattr(subprocess, "run", _fake_omc(seen))
    t, cols = ea._simulate_docker("om:test", mo, "Drug_Paper2020_final", [str(lib)],
                                  start_time=0.0, stop_time=60.0, points=2, tolerance=1e-6,
                                  variables=["central.C"])
    assert t == [0.0, 60.0] and cols == {"central.C": [0.0, 1.5]}
    cmd = seen["cmd"]
    assert cmd[cmd.index("--user") + 1].count(":") == 1 and "om:test" in cmd
    mounts = [cmd[i + 1] for i, a in enumerate(cmd) if a == "--mount"]
    assert f"type=bind,src={mo.parent},dst={mo.parent},readonly" in mounts   # a path with a space
    assert f"type=bind,src={lib.parent},dst={lib.parent},readonly" in mounts
    assert any(m.startswith("type=bind,src=") and "pk_omc_" in m and "readonly" not in m
               for m in mounts)                                               # the build dir
    script = seen["script"]
    assert script.index(f'loadFile("{lib}")') < script.index(f'loadFile("{mo}")')
    assert "numberOfIntervals=1" in script and 'outputFormat="csv"' in script


def test_a_failed_build_raises_with_omc_output(model, monkeypatch):
    mo, lib = model
    monkeypatch.setattr(subprocess, "run", lambda cmd, **kw: subprocess.CompletedProcess(
        cmd, 0, 'Error: Class Lib.PK_1C not found in scope', ""))
    with pytest.raises(RuntimeError, match="Lib.PK_1C not found"):
        ea._simulate_docker("om:test", mo, "Drug_Paper2020_final", [str(lib)], start_time=0.0,
                            stop_time=60.0, points=2, tolerance=1e-6, variables=["central.C"])


def test_a_missing_variable_is_an_error(model, monkeypatch):
    mo, lib = model
    monkeypatch.setattr(subprocess, "run", _fake_omc({}, columns="time,central.C"))
    with pytest.raises(RuntimeError, match="C_M1"):
        ea._simulate_docker("om:test", mo, "Drug_Paper2020_final", [str(lib)], start_time=0.0,
                            stop_time=60.0, points=2, tolerance=1e-6,
                            variables=["central.C", "C_M1"])


def test_the_image_comes_from_the_environment(monkeypatch):
    monkeypatch.delenv(ea.OMC_DOCKER_ENV, raising=False)
    assert ea._omc_docker_image() is None
    monkeypatch.setenv(ea.OMC_DOCKER_ENV, " openmodelica/openmodelica:v1.26.3-gui ")
    assert ea._omc_docker_image() == "openmodelica/openmodelica:v1.26.3-gui"
