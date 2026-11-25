"""Cross-check readers are part of persisted and reported token totals, not added twice."""
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest
from unittest.mock import patch

from pharmacolib.pk import agent, report_extraction, scholar_agent
from pharmacolib.docs import ledger


class TokenAccountingTest(unittest.TestCase):
    def setUp(self):
        agent.reset_tokens("accounting_fixture")

    def tearDown(self):
        agent.reset_tokens("accounting_fixture")

    def test_primary_crosscheck_and_adjudication_are_persisted_and_reported_once(self):
        with agent.token_context("accounting_fixture", "poppk"):
            agent.record_tokens("primary", 1000000, 200000)
            with agent.token_context(stage="review_xcheck"):
                agent.record_tokens("secondary", 400000, 80000)
            with agent.token_context(stage="adjudication"):
                agent.record_tokens("judge", 100000, 20000)
        usage = agent.token_usage_for_drug("accounting_fixture")
        self.assertEqual(usage["total"], {"in": 1500000, "out": 300000, "calls": 3})
        self.assertEqual(usage["by_stage"]["review_xcheck"]["in"], 400000)
        with TemporaryDirectory() as tmp:
            drug = Path(tmp) / "drug_accounting_fixture"
            with patch.object(scholar_agent.paths, "find_drug_dir", return_value=drug):
                scholar_agent._persist_token_usage("accounting_fixture")
            with patch.object(report_extraction, "_drug_dir", return_value=drug), \
                 patch.object(report_extraction, "pipeline_status_counts", return_value={}):
                row = report_extraction.drug_row("accounting_fixture")
            self.assertEqual((row["tokens_in"], row["tokens_out"], row["calls"]), (1500000, 300000, 3))
            with patch.object(ledger, "_species", return_value={}), \
                 patch.object(ledger, "atc_coverage", return_value={"total": 0}), \
                 patch.object(report_extraction, "coverage_stats", return_value={"by_domain": {"poppk": 0, "pd": 0, "pgx": 0}}), \
                 patch.object(report_extraction, "wanted_estimate", return_value={"wanted": 0}):
                tiles = ledger._tiles([row, {**row, "drug": "TOTAL"}])
            self.assertIn("1.5M input", tiles)
            self.assertIn("0.30M output", tiles)
            self.assertIn("cross-checks included", tiles)

    def test_secondary_reader_inherits_the_domain_context(self):
        with agent.token_context("accounting_fixture", "pd"):
            agent.record_tokens("primary", 100, 10)
            agent.record_tokens("secondary", 200, 20)
        usage = agent.token_usage_for_drug("accounting_fixture")
        self.assertEqual(usage["total"], {"in": 300, "out": 30, "calls": 2})
        self.assertEqual(usage["by_stage"]["pd"], usage["total"])
