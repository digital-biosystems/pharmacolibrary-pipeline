"""The ledger's popPK/PD/PGx e/r/o come from the tally the drug pages were rendered from."""
import json
from pathlib import Path

from pharmacolib.docs import ledger


def test_apply_tally_replaces_validate_counts_and_retotals(tmp_path, monkeypatch):
    (tmp_path / ".index.json").write_text(json.dumps({
        "drug_tolvaptan": {"slug": "tolvaptan", "dir": "drug_tolvaptan",
                           "tally": {"pk": [6, 2, 0], "pd": [1, 0, 0], "pgx": [1, 0, 5]}},
    }), encoding="utf-8")
    monkeypatch.setattr(ledger.rx, "_drug_dir", lambda n: Path("/kb/drugs") / f"drug_{n}")
    rows = [
        {"drug": "tolvaptan", "panel": "ddd", "poppk_extracted": 8, "poppk_rejected": 2,
         "poppk_other": 0, "pd_extracted": 32, "pd_rejected": 3, "pd_other": 0,
         "pgx_extracted": 2, "pgx_rejected": 0, "pgx_other": 11},
        {"drug": "nopage", "panel": "ddd", "poppk_extracted": 3, "poppk_rejected": 0,
         "poppk_other": 0},
        {"drug": "TOTAL", "panel": "ddd", "is_total": True, "poppk_extracted": 11},
    ]
    out = ledger.apply_tally(rows, tmp_path)
    tol = out[0]
    assert (tol["poppk_extracted"], tol["poppk_rejected"], tol["poppk_other"]) == (6, 2, 0)
    assert (tol["pd_extracted"], tol["pd_rejected"], tol["pd_other"]) == (1, 0, 0)
    assert (tol["pgx_extracted"], tol["pgx_rejected"], tol["pgx_other"]) == (1, 0, 5)
    assert out[1]["poppk_extracted"] == 3          # no page: drug_row's counts stay
    assert out[2]["is_total"] and out[2]["poppk_extracted"] == 9
    assert rows[0]["poppk_extracted"] == 8         # the cached rows are not mutated
