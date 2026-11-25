"""Model diagrams remain available when an external KB lacks the template cache."""
import json
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest
from unittest.mock import patch
from xml.etree import ElementTree as ET

from pharmacolib import paths
from pharmacolib.docs import build
from pharmacolib.docs.diagrams import refresh_published
from pharmacolib.export import diagram


class DiagramFallbackTest(unittest.TestCase):
    def test_packaged_templates_render_without_a_kb_cache_or_omc(self):
        with TemporaryDirectory() as tmp, patch.object(diagram, "templates_dir", return_value=Path(tmp) / "missing"), \
             patch.object(diagram, "model_instance", side_effect=AssertionError("No compiler needed")):
            for template in diagram.TEMPLATES + diagram.COMPONENT_TEMPLATES:
                svg = diagram.for_record(template, {"Cl": 1e-5, "Vd": .01, "adminMass": .0003,
                    "Vd1m1": .05145, "CLm1": 74.25 / 3.6e6, "ka": 1 / 3600})
                self.assertIsNotNone(svg, template)
                ET.fromstring(svg)

    def test_packaged_component_bindings_supply_record_specific_values(self):
        with TemporaryDirectory() as tmp, patch.object(diagram, "templates_dir", return_value=Path(tmp) / "missing"):
            svg = diagram.for_record("PK_3M_3C", {"Vd1m1": .05145, "CLm1": 74.25 / 3.6e6,
                "qm21_m22": 4.476 / 3.6e6, "qm22_m21": 4.476 / 3.6e6, "adminMass": .0003})
            self.assertIn("51.5 L", svg)
            self.assertIn("74.2 L/h", svg)
            self.assertIn("4.48 L/h", svg)
            self.assertIn("300 mg", svg)

    def test_existing_cache_takes_precedence_over_packaged_graphics(self):
        with TemporaryDirectory() as tmp:
            cache = Path(tmp)
            (cache / "PK_1C.svg").write_text('<svg xmlns="http://www.w3.org/2000/svg"><text>Cached %CL</text></svg>')
            with patch.object(diagram, "templates_dir", return_value=cache):
                self.assertIn("Cached 36 L/h", diagram.for_record("PK_1C", {"Cl": 1e-5}))

    def test_diagram_export_can_copy_shipped_bindings_without_library_lookup(self):
        with TemporaryDirectory() as tmp, patch.object(diagram, "templates_dir", return_value=Path(tmp)), \
             patch.object(diagram, "template_bindings", side_effect=AssertionError("No library lookup needed")):
            result = diagram.build_templates()
            self.assertEqual(result["failed"], 0)
            self.assertTrue((Path(tmp) / "PK_3M_3C.bindings.json").is_file())

    def test_models_tab_emits_a_figure_and_a_real_svg(self):
        with TemporaryDirectory() as tmp:
            root = Path(tmp)
            drug = root / "kb/drug_fixture"
            params = drug / "models/fmu_params"
            params.mkdir(parents=True)
            (params / "Fixture_params.json").write_text(json.dumps({"template": "PK_1C",
                "parameters": {"Cl": 1e-5, "Vd": .01}}))
            site = root / "site"
            with patch.object(paths, "find_drug_dir", return_value=drug), \
                 patch.object(diagram, "templates_dir", return_value=root / "missing"):
                markup = "\n".join(build._render_models_tab(site, "fixture", "Fixture"))
            self.assertIn('<figure class="pk-models-diagram">', markup)
            self.assertIn('src="drugs/drug_fixture/Fixture/Fixture.svg"', markup)
            ET.parse(site / "drugs/drug_fixture/Fixture/Fixture.svg")

    def test_unsupported_template_does_not_get_an_unrelated_diagram(self):
        with TemporaryDirectory() as tmp, patch.object(diagram, "templates_dir", return_value=Path(tmp)):
            self.assertIsNone(diagram.for_record("PK_General_Linear", {}))

    def test_published_refresh_updates_only_selected_drugs_and_preserves_model_data(self):
        with TemporaryDirectory() as tmp:
            site = Path(tmp)
            pages = {}
            for slug in ("metformin", "outside_panel"):
                folder = site / f"drugs/drug_{slug}/Example"
                folder.mkdir(parents=True)
                payload = json.dumps({"model_id": "Example", "template": "PK_1C", "parameters": {"Cl": 1e-5, "Vd": .01}})
                (folder / "Example_params.json").write_text(payload)
                page = folder.parent / "Example.md"
                page.write_text('# Example\n\n| CL | 36 | L/h |\n\n'
                    '<div class="pk-models-grid"><div class="pk-models-table"><p>Existing downloads</p></div></div>\n\n'
                    f'<dbs-fmusim paramsurl="drugs/drug_{slug}/Example/Example_params.json"></dbs-fmusim>\n')
                pages[slug] = (page, page.read_text(), folder / "Example_params.json", payload)
            with patch.object(diagram, "templates_dir", return_value=site / "missing"):
                stats = refresh_published(site, ["metformin"], write=True)
                again = refresh_published(site, ["metformin"], write=True)
            self.assertEqual(stats["updated"], 1)
            self.assertEqual(again["updated"], 0)
            self.assertIn('pk-models-diagram', pages["metformin"][0].read_text())
            self.assertIn('| CL | 36 | L/h |', pages["metformin"][0].read_text())
            self.assertIn('Existing downloads', pages["metformin"][0].read_text())
            self.assertEqual(pages["outside_panel"][0].read_text(), pages["outside_panel"][1])
            for _, _, file, original in pages.values():
                self.assertEqual(file.read_text(), original)
