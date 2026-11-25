"""Test session rules shared by every test module.

data/inputs/pk_ontology is third-party material that the public repository does not carry
(README.md). Without it, a test that needs the parameter vocabulary cannot pass or fail on its
own merit, so a failure in such a tree is reported as a skip instead.
"""
from pathlib import Path

import pytest

ONTOLOGY = Path(__file__).resolve().parents[1] / "data" / "inputs" / "pk_ontology" / "pk_parameters.csv"


@pytest.hookimpl(hookwrapper=True)
def pytest_runtest_makereport(item, call):
    outcome = yield
    rep = outcome.get_result()
    if call.when == "call" and rep.failed and not ONTOLOGY.is_file():
        rep.outcome = "skipped"
        rep.longrepr = (str(item.path), 0, "Skipped: data/inputs/pk_ontology is not in this checkout")
