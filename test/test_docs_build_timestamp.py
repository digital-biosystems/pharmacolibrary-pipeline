"""The homepage records generation time without modifying its authored template."""
from datetime import datetime, timezone
from pathlib import Path
import tempfile
import unittest
from unittest.mock import patch

from pharmacolib.docs import build_set


class BuildTimestampTest(unittest.TestCase):
    def test_intro_timestamp_refreshes_on_each_build(self):
        with tempfile.TemporaryDirectory() as tmp:
            site = Path(tmp)
            template = "# Pharmacolibrary\nv26.09 (built {{built_at}})\n"
            (site / build_set.INTRO_TEMPLATE).write_text(template, encoding="utf-8")
            (site / "README.md").write_text("User-authored footer\n", encoding="utf-8")
            for hour in (10, 11):
                written, skipped = [], []
                with patch.object(build_set, "datetime") as clock:
                    clock.now.return_value = datetime(2026, 10, 12, hour, 30, 45, tzinfo=timezone.utc)
                    self.assertTrue(build_set._write_intro(
                        site, force=False, written=written, skipped=skipped))
                    clock.now.assert_called_once_with(timezone.utc)
                text = (site / "README.md").read_text(encoding="utf-8")
                self.assertIn(f"v26.09 (built 12/10/2026 {hour}:30:45 UTC)", text)
                self.assertNotIn("{{built_at}}", text)
                self.assertIn("User-authored footer", text)
                self.assertEqual(text.count(build_set._INTRO_START), 1)
                self.assertEqual(written, [str(site / "README.md")])
                self.assertEqual(skipped, [])
            self.assertEqual((site / build_set.INTRO_TEMPLATE).read_text(encoding="utf-8"), template)

    def test_missing_template_does_not_change_index(self):
        with tempfile.TemporaryDirectory() as tmp:
            site = Path(tmp)
            index = site / "README.md"
            index.write_text("Existing index\n", encoding="utf-8")
            self.assertFalse(build_set._write_intro(site, force=False, written=[], skipped=[]))
            self.assertEqual(index.read_text(encoding="utf-8"), "Existing index\n")

    def test_timestamp_rendered_and_no_ledger_tiles_added(self):
        with tempfile.TemporaryDirectory() as tmp:
            site = Path(tmp)
            (site / build_set.INTRO_TEMPLATE).write_text(
                "# Pharmacolibrary\nv26.09 (built {{built_at}})\n\n## What you will find here\nIntro\n")
            with patch.object(build_set, "datetime") as clock:
                clock.now.return_value = datetime(2026, 10, 12, 10, 30, 45, tzinfo=timezone.utc)
                build_set._write_intro(site, force=False, written=[], skipped=[])
            text = (site / "README.md").read_text()
            self.assertIn("built 12/10/2026 10:30:45 UTC", text)
            # the ledger tiles live on pipeline.md; the intro is the template alone
            self.assertNotIn('class="tiles"', text)
