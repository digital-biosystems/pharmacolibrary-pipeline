"""Pytest gate: the deterministic regression must not drop below the committed baseline.

Runs offline (no network, no LLM) — reuses the frozen caches in data/truth and re-runs only
the deterministic stages (interpret with no LLM → validate → eval). CI-safe.
"""
import subprocess
import sys
from pathlib import Path

import pytest

REPO = Path(__file__).resolve().parents[1]


def test_deterministic_no_regression():
    r = subprocess.run(
        [sys.executable, "-m", "pharmacolib.evaluation.regression", "--deterministic"],
        cwd=str(REPO), capture_output=True, text=True,
        env={**__import__("os").environ, "PYTHONPATH": str(REPO)})
    print(r.stdout)
    print(r.stderr)
    if r.returncode == 5:                      # NO_KB: the test KB is not built here, or holds nothing to score
        pytest.skip("regression test KB not built or not frozen: run python -m pharmacolib.evaluation.build_test_kb, "
                    "then python -m pharmacolib.evaluation.regression --deterministic --update-baseline")
    assert r.returncode == 0, "regression: deterministic accuracy dropped below baseline"
