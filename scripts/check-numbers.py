#!/usr/bin/env python3
"""Check that the cover, About page, Data page and the Zenodo README show the same numbers.
See pharmacolib/docs/numbers_check.py. Exit 1 on a disagreement."""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from pharmacolib.docs.numbers_check import main  # noqa: E402

raise SystemExit(main())
