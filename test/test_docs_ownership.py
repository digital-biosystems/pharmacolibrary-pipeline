"""A content build must not replace the independently maintained website."""
import hashlib
import json
from pathlib import Path
import re
import shutil
import subprocess
import tempfile
import unittest
from unittest.mock import patch

from pharmacolib.docs import build, build_set
from pharmacolib.docs.init_site import initialize
from pharmacolib.export.fmu import wasm_dir


class DocsOwnershipTest(unittest.TestCase):
    def test_simulator_contract_with_published_fixture(self):
        published = build_set.paths.docs_dir()
        model = 'Clopidogrel_Jung2024'
        fixture = published / f'drugs/drug_clopidogrel/{model}/{model}_params.json'
        if not fixture.exists():
            self.skipTest('Published site fixture is not installed')
        payload = json.loads(fixture.read_text())
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            drug = root / 'kb/drug_clopidogrel'
            params = drug / 'models/fmu_params'
            params.mkdir(parents=True)
            shutil.copy2(fixture, params / fixture.name)
            site = root / 'site'
            assets = site / 'assets/fmu'
            assets.mkdir(parents=True)
            for suffix in ['.js', '.vr.json']:
                shutil.copy2(published / 'assets/fmu' / (payload['template'] + suffix), assets)
            with patch.object(build_set.paths, 'find_drug_dir', return_value=drug):
                markup = '\n'.join(build._render_simulation_tab(site, 'clopidogrel', model))
            self.assertIn('<dbs-fmusim ', markup)
            urls = re.findall(r'(?:paramsurl|metaurl|wasmurl|controlsurl)="([^"]+)"', markup)
            self.assertEqual(len(urls), 4)
            self.assertTrue(all((site / url).is_file() for url in urls))
            self.assertEqual(json.loads((site / urls[0]).read_text()), payload)

    def test_content_build_preserves_frontend_and_component_release(self):
        with tempfile.TemporaryDirectory() as tmp:
            site = Path(tmp)
            for name in ["index.html", "README-template.md", "query.md", "sites.md",
                         "assets/css/site.css", "assets/js/pk-db.js", "components.lock.json",
                         "assets/vendor/dbs-components/test/dbs-fmusim.js"]:
                p = site / name
                p.parent.mkdir(parents=True, exist_ok=True)
                p.write_text(f"maintained site file: {name}")
            before = {p: hashlib.sha256(p.read_bytes()).digest() for p in site.rglob('*') if p.is_file()}
            with patch.object(build_set, '_publish_fmu_templates'), \
                 patch.object(build_set, '_publish_database'), \
                 patch.object(build_set, '_publish_knowledge_database'), \
                 patch.object(build_set, '_publish_adme_database'), \
                 patch.object(build_set.paths, 'resolve_source_dirs', return_value=[]):
                build_set.build_docs_set(docs_dir=site)
            self.assertEqual(before, {p: hashlib.sha256(p.read_bytes()).digest()
                                      for p in site.rglob('*') if p.is_file()})

    def test_wasm_export_obeys_site_destination(self):
        with patch.dict('os.environ', {'PHARMACOLIB_DOCS_DIR': '/tmp/test-site'}):
            self.assertEqual(wasm_dir(), Path('/tmp/test-site/assets/fmu'))

    def test_initialization_uses_selected_commit_and_refuses_existing_destination(self):
        with tempfile.TemporaryDirectory() as tmp:
            source = Path(tmp) / 'source'
            source.mkdir()
            def git(*args):
                return subprocess.check_output(['git', *args], cwd=source, text=True).strip()
            git('init', '-q')
            git('config', 'user.email', 'test@example.invalid')
            git('config', 'user.name', 'Test')
            (source / 'index.html').write_text('pinned')
            git('add', '.')
            git('commit', '-qm', 'first')
            revision = git('rev-parse', 'HEAD')
            (source / 'index.html').write_text('later')
            git('commit', '-qam', 'second')
            dest = Path(tmp) / 'site'
            self.assertEqual(initialize(dest, str(source), revision), revision)
            self.assertEqual((dest / 'index.html').read_text(), 'pinned')
            with self.assertRaises(ValueError):
                initialize(dest, str(source), revision)


if __name__ == '__main__':
    unittest.main()
