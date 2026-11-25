"""External KB configuration, precedence and docs defaults."""
import json
from pathlib import Path
from tempfile import TemporaryDirectory
from types import SimpleNamespace
import unittest
from unittest.mock import patch

from pharmacolib import paths
from pharmacolib.docs import build


class KBLocationTest(unittest.TestCase):
    def test_local_setting_supports_spaces_and_environment_override(self):
        with TemporaryDirectory() as tmp:
            config = Path(tmp) / "local.json"
            external = Path(tmp) / "External Drive/knowledgebase"
            config.write_text(json.dumps({"knowledgebase": str(external)}))
            with patch.object(paths, "LOCAL_CONFIG", config), patch.dict("os.environ", {"PHARMACOLIB_KB_ROOT": ""}):
                self.assertEqual(paths.kb_root(), external)
                with patch.dict("os.environ", {"PHARMACOLIB_KB_ROOT": str(Path(tmp) / "overlay")}):
                    self.assertEqual(paths.kb_root(), Path(tmp) / "overlay")
                self.assertEqual(paths.kb_root(), external)

    def test_no_local_configuration_keeps_repository_default(self):
        with TemporaryDirectory() as tmp, patch.dict("os.environ", {"PHARMACOLIB_KB_ROOT": ""}):
            with patch.object(paths, "LOCAL_CONFIG", Path(tmp) / "missing.json"):
                self.assertEqual(paths.kb_root(), paths.REPO_ROOT / "knowledgebase")

    def test_relative_setting_resolves_against_repository_not_cwd(self):
        with TemporaryDirectory() as tmp:
            config = Path(tmp) / "local.json"
            config.write_text('{"knowledgebase": "custom-kb"}')
            with patch.object(paths, "LOCAL_CONFIG", config), patch.dict("os.environ", {"PHARMACOLIB_KB_ROOT": ""}):
                self.assertEqual(paths.kb_root(), paths.REPO_ROOT / "custom-kb")

    def test_invalid_configuration_does_not_silently_select_another_kb(self):
        with TemporaryDirectory() as tmp:
            config = Path(tmp) / "local.json"
            with patch.object(paths, "LOCAL_CONFIG", config), patch.dict("os.environ", {"PHARMACOLIB_KB_ROOT": ""}):
                for text in ('not JSON', '[]', '{"knowledgebase": ""}', '{"knowledgebase": 42}'):
                    config.write_text(text)
                    with self.assertRaises(ValueError):
                        paths.kb_root()

    def test_drug_lookup_uses_external_root(self):
        with TemporaryDirectory() as tmp:
            root = Path(tmp) / "External Drive/knowledgebase"
            drug = root / "drugs_non_atc/drug_fixture"
            drug.mkdir(parents=True)
            with patch.dict("os.environ", {"PHARMACOLIB_KB_ROOT": str(root)}):
                self.assertEqual(paths.find_drug_dir("fixture"), drug)
                self.assertIn(drug, paths.iter_drug_dirs())

    def test_docs_default_and_explicit_override(self):
        root, override = Path("/external/knowledgebase"), Path("/explicit/knowledgebase")
        with patch.object(paths, "kb_root", return_value=root), \
             patch.object(build, "Artifacts", return_value=SimpleNamespace(exists=False)) as artifacts:
            build.build_docs("fixture")
            artifacts.assert_called_once_with(root, "fixture")
            artifacts.reset_mock()
            build.build_docs("fixture", kb_dir=override)
            artifacts.assert_called_once_with(override, "fixture")

    def test_results_check_and_batch_build_use_configured_root(self):
        root = Path("/external/knowledgebase")
        with patch.object(paths, "kb_root", return_value=root), \
             patch.object(build, "Artifacts") as artifacts, \
             patch.object(build, "_drug_has_models", return_value=False):
            self.assertFalse(build.drug_has_results("fixture"))
            artifacts.assert_called_once_with(root, "fixture")
            artifacts.reset_mock()
            build.build_all(drugs=["fixture"])
            artifacts.assert_called_once_with(root, "fixture")
