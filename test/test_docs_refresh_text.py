"""Editorial refresh is idempotent and does not modify scientific content."""
import re
import unittest

from pharmacolib.docs import build
from pharmacolib.docs.refresh_text import refresh, scientific_content


class EditorialRefreshTest(unittest.TestCase):
    def test_source_quotations_code_estimates_and_urls_are_preserved(self):
        about = '## About\n\nQuoted source: <i>papers for these drugs</i>\n\n'
        code = '```markdown\n## Downloadable models\n```\n'
        data = '| CL/F | 8.14 | L/h | 0.000002261 |\n[Source](https://doi.org/10.1234/example)\n'
        text = '# Record\n\n' + about + '## Downloadable models\n\n' + data + code
        updated = refresh(text)
        self.assertIn(about, updated)
        self.assertIn(code, updated)
        self.assertIn(data, updated)
        self.assertIn('## Model downloads\n', updated)
        self.assertEqual(scientific_content(text), scientific_content(updated))
        self.assertEqual(refresh(updated), updated)

    def test_badge_definitions_retain_validity_caveats(self):
        old = '<details class="legend"><summary>Badge legend — what each badge means</summary><p>Old boilerplate</p></details>'
        updated = refresh(old)
        self.assertIn('Status and cross-check definitions', updated)
        self.assertIn('not human-verified', updated)
        self.assertIn('does not establish plausibility', updated)
        self.assertEqual(refresh(updated), updated)

    def test_parameter_definitions_keep_columns_and_unknown_fields(self):
        old = ('<details class="legend"><summary>Column legend — what each column means</summary>'
               '<table><tr><td><code>value</code></td><td>Old estimate definition</td></tr>'
               '<tr><td><code>custom</code></td><td>Authored definition</td></tr></table></details>')
        updated = refresh(old)
        self.assertIn('Reported parameter estimate.', updated)
        self.assertIn('Authored definition', updated)
        self.assertEqual(refresh(updated), updated)

    def test_simulator_files_and_token_counts_are_not_changed(self):
        text = ("<sub>Runs this record's model in the browser as WebAssembly. Old text. "
                "Template `PK_2C` · parameters `example_params.json` · controls `example_controls.json`. More text.</sub>\n"
                '<div class="tile"><i>LLM tokens</i><b>653.5M read</b><em>51.06M written back</em></div>')
        updated = refresh(text)
        for name in ('PK_2C', 'example_params.json', 'example_controls.json'):
            self.assertIn(name, updated)
        self.assertIn('template default, not an extracted estimate', updated)
        self.assertIn('653.5M input', updated)
        self.assertIn('51.06M output · cross-checks included', updated)
        self.assertEqual(re.findall(r'\d+(?:\.\d+)?', text), re.findall(r'\d+(?:\.\d+)?', updated))
        self.assertEqual(refresh(updated), updated)
