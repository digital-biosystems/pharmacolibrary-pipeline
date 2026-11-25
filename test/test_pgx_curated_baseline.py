"""PGx Normal must preserve the curated PK reference, not an extracted baseline."""
import copy
import json
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest
from unittest.mock import patch
import zipfile

import yaml

from pharmacolib.docs import build
from pharmacolib.pk import bundle, engineer_pgx as g


class CuratedPGxTest(unittest.TestCase):
    def setUp(self):
        self.tmp = TemporaryDirectory()
        self.addCleanup(self.tmp.cleanup)
        self.drug = Path(self.tmp.name) / "drug_clopidogrel"
        papers = self.drug / "papers"
        params = self.drug / "models/fmu_params"
        papers.mkdir(parents=True)
        params.mkdir(parents=True)
        self.curated = {"model_id": "Clopidogrel_Jung2024", "template": "PK_3M_3C",
            "template_fmu": "PK_3M_3C.fmu", "dose_source": "curated model", "stop_time": 86400,
            "parameters": {"adminMass": .0003, "CL1": .04, "q1_m11": .12, "q1_m21": .84,
                           "q23": 587.93, "q32": 587.93, "qm21_m22": 4.476, "qm22_m21": 4.476},
            "observables": ["C_central", "C_M1", "C_M2"],
            "observable_labels": {"C_M1": "Active metabolite"},
            "reference_peaks": {"C_M1": .000414426531821197},
            "reference_peak_times": {"C_M1": 2373.6}}
        self.base_file = params / "Clopidogrel_Jung2024_params.json"
        self.base_file.write_text(json.dumps(self.curated))
        self.original = self.base_file.read_bytes()
        rows = [
            {"parameter_id": "Q45", "label_verbatim": "fm1", "compound": "H4", "value": "0.125"},
            {"parameter_id": "Q45", "label_verbatim": "fm2", "compound": "CA", "value": "0.96"},
        ]
        for ph, t1, t2 in (("im", -.45, -1.428), ("pm", -.996, -2.432)):
            for compound, theta in (("H4", t1), ("CA", t2)):
                rows.append({"parameter_id": "Q900", "symbol": f"theta_{compound}_{ph}",
                             "covariate": ph, "appears_in": ["Q45"], "compound": compound,
                             "value": theta, "form": "power"})
        rec = {"measured_compound": "clopidogrel", "parameters": rows,
               "fm_scheme": {"symbols": {"fm1": .125, "fm2": .96},
                             "fractions": {"H4": "0.12", "CA": "0.84"}, "rest": "0.04"}}
        (papers / "_interpretv2.yaml").write_text(yaml.safe_dump({"Jung_2024": rec}))
        (papers / "_interpretpgx.yaml").write_text(yaml.safe_dump({"Jung_2024::CYP2C19::Q45": {
            "gene": "CYP2C19", "target_parameter_id": "Q45", "status": "extracted"}}))
        self.registry = {"Jung_2024::EM": {"status": "curated", "stem": "Jung_2024",
            "population": "normal metaboliser", "model_id": "Clopidogrel_Jung2024"}}
        (papers / "_curatedv2.yaml").write_text(yaml.safe_dump(self.registry))
        # A plausible-looking extracted payload must not win the model-selection search.
        wrong = {**self.curated, "model_id": "Clopidogrel_Jung2024_reference",
                 "parameters": {"adminMass": .000075, "qm21_m22": 587.93},
                 "pgx": {"gene": "CYP2C19"}}
        (params / "Clopidogrel_Jung2024_reference_params.json").write_text(json.dumps(wrong))
        self.renderer = patch.object(g, "_render_params", side_effect=self.render_params)
        self.renderer.start()
        self.addCleanup(self.renderer.stop)

    @staticmethod
    def render_params(drug, key, rec, model_id):
        symbols = rec["fm_scheme"]["symbols"]
        fm1, fm2 = symbols["fm1"], symbols["fm2"]
        return {"CL1": 1 - fm2, "q1_m11": fm1 * fm2, "q1_m21": (1 - fm1) * fm2,
                "adminMass": .000075, "qm21_m22": 587.93, "qm22_m21": 587.93,
                "MW": .321822, "MW_m1": .35583}

    def payload(self):
        return g.curated_pgx_payload(self.drug, "Jung_2024", "CYP2C19")

    def test_baseline_and_reference_results_are_identical_and_not_overwritten(self):
        payload = self.payload()
        self.assertEqual(payload["base_model_id"], self.curated["model_id"])
        self.assertEqual(payload["pgx"]["phenotypes"]["Normal"], {})
        for key in ("parameters", "observables", "observable_labels", "dose_source", "stop_time",
                    "reference_peaks", "reference_peak_times"):
            self.assertEqual(payload[key], self.curated[key], key)
        for overrides in payload["pgx"]["phenotypes"].values():
            self.assertNotIn("adminMass", overrides)
            self.assertNotIn("qm21_m22", overrides)
            self.assertNotIn("MW", overrides)
        self.assertEqual(self.base_file.read_bytes(), self.original)

    def test_nonreference_effects_change_only_gene_dependent_rates(self):
        payload = self.payload()
        base = payload["parameters"]
        for phenotype in ("Poor", "Intermediate"):
            overrides = payload["pgx"]["phenotypes"][phenotype]
            self.assertEqual(set(overrides), {"CL1", "q1_m11", "q1_m21"})
            self.assertLess(overrides["q1_m11"], base["q1_m11"])
            self.assertAlmostEqual(sum(overrides.values()), base["CL1"] + base["q1_m11"] + base["q1_m21"])

    def test_page_selection_prefers_curated_reference(self):
        with patch.object(g.paths, "find_drug_dir", return_value=self.drug):
            self.assertEqual(build._pgx_sim_model("clopidogrel", "Jung_2024", "CYP2C19"), "Clopidogrel_Jung2024")

    def test_non_normal_curated_scenario_is_not_selected(self):
        registry = copy.deepcopy(self.registry)
        registry["Jung_2024::PM"] = registry.pop("Jung_2024::EM")
        (self.drug / "papers/_curatedv2.yaml").write_text(yaml.safe_dump(registry))
        self.assertIsNone(self.payload())

    def test_unknown_extracted_bindings_are_not_imported_into_curated_scenarios(self):
        def render(drug, key, rec, mid):
            values = self.render_params(drug, key, rec, mid)
            values["unknown_rate"] = rec["fm_scheme"]["symbols"]["fm1"]
            return values
        with patch.object(g, "_render_params", side_effect=render):
            with self.assertRaisesRegex(ValueError, "lack curated baseline bindings"):
                self.payload()

    def test_legacy_selection_does_not_mistake_a_derived_payload_for_a_pk_page(self):
        g.write_curated_pgx_payload(self.drug, "Jung_2024", "CYP2C19")
        (self.drug / "papers/_curatedv2.yaml").unlink()
        with patch.object(g.paths, "find_drug_dir", return_value=self.drug):
            self.assertEqual(build._pgx_sim_model("clopidogrel", "Jung_2024", "CYP2C19"),
                             "Clopidogrel_Jung2024_reference")

    def test_derived_model_and_fmi_bundle_use_their_own_pgx_payload(self):
        output = g.write_curated_pgx_payload(self.drug, "Jung_2024", "CYP2C19")
        mid = "Clopidogrel_Jung2024_PGx_CYP2C19"
        mo = (self.drug / f"models/modelica/pgx/{mid}.mo").read_text()
        self.assertIn("extends Pharmacolibrary.Pharmacokinetic.Models.PK_3M_3C", mo)
        self.assertIn("qm21_m22 = 4.476", mo)
        self.assertIn(f"q23 = {self.curated['parameters']['q23']:.17g}", mo)
        self.assertIn("StopTime = 86400", mo)
        self.assertEqual(self.base_file.read_bytes(), self.original)
        site = Path(self.tmp.name) / "site"
        with patch.object(bundle, "models_root", return_value=self.drug / "models"):
            result = bundle.bundle_record("clopidogrel", mid, docs_dir=site)
        self.assertIn("modelica", result)
        self.assertIn("fmi", result)
        with zipfile.ZipFile(result["fmi"][1]) as archive:
            cached = json.loads(archive.read(output.name))
            self.assertEqual(cached["pgx"]["phenotypes"]["Normal"], {})
            self.assertEqual(cached["parameters"], self.curated["parameters"])
            self.assertIn(f"run_{mid}.py", archive.namelist())
        with zipfile.ZipFile(result["modelica"][1]) as archive:
            readme = archive.read("README.md").decode()
            self.assertIn("curated PK reference", readme)
            self.assertNotIn('loadFile("Clopidogrel_Jung2024.mo")', readme)

    def test_docs_publish_a_separate_variant_without_touching_curated_files(self):
        payload = self.payload()
        site = Path(self.tmp.name) / "site"
        assets = site / "assets/fmu"
        assets.mkdir(parents=True)
        (assets / "PK_3M_3C.js").write_text("// fixture")
        (assets / "PK_3M_3C.vr.json").write_text(json.dumps({"vr": {}, "defaults": {}}))
        with patch.object(g.paths, "find_drug_dir", return_value=self.drug):
            page = "\n".join(build._render_simulation_tab(site, "clopidogrel", payload["model_id"], payload=payload))
        self.assertIn("300 mg", page)
        self.assertIn(f'{payload["model_id"]}/{payload["model_id"]}_params.json', page)
        published = site / f'drugs/drug_clopidogrel/{payload["model_id"]}/{payload["model_id"]}_params.json'
        self.assertEqual(json.loads(published.read_text())["parameters"], self.curated["parameters"])
        self.assertFalse((site / "drugs/drug_clopidogrel/Clopidogrel_Jung2024").exists())
        self.assertEqual(self.base_file.read_bytes(), self.original)
