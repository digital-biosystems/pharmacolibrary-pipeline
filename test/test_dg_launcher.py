"""scripts/runs/dg/dg.sh: one launcher names a drug or toxin group for run-group.sh."""
import subprocess
from pathlib import Path

DG = Path(__file__).resolve().parents[1] / "scripts" / "runs" / "dg" / "dg.sh"


def _run(*args):
    return subprocess.run(["bash", str(DG), *args], capture_output=True, text=True)


def test_bare_atc_label_gets_the_prefix_and_arguments_pass_through():
    r = _run("--dry-run", "C09A", "--force")
    assert r.returncode == 0
    assert r.stdout.split()[-2:] == ["dg-C09A", "--force"]


def test_toxin_label_is_kept():
    assert _run("--dry-run", "tg-PEST-1").stdout.split()[-1] == "tg-PEST-1"


def test_no_label_is_an_error_and_help_prints_usage():
    assert _run("--dry-run").returncode == 2
    assert "dg.sh" in _run("--help").stdout
