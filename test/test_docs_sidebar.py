"""Sidebar category order and non-ATC classification survive content builds."""
import unittest
from pathlib import Path
import tempfile
from unittest.mock import patch

from pharmacolib.docs import nav


class SidebarTest(unittest.TestCase):
    def setUp(self):
        self.entries = {
            "drug_classified": {"slug": "classified", "name": "Classified", "atc_codes": ["A01AA01"]},
            "drug_zebra": {"slug": "zebra", "name": "Zebra", "atc_codes": [], "counts": {"pk": 2}},
            "drug_alpha": {"slug": "alpha", "name": "alpha", "counts": {"pd": 3}},
            "drug_gap": {"slug": "gap", "name": "Gap", "atc_codes": [""], "rendered": False},
            "toxin_alpha": {"slug": "alpha", "name": "alpha", "dir": "toxin_alpha"},
            "legacy_toxin": {"slug": "legacy", "name": "Legacy", "dir": "toxin_legacy"},
        }

    def test_non_atc_drugs_sorted_with_counts_and_no_toxins(self):
        section = nav._non_atc_section(self.entries, link_prefix="drugs")
        self.assertEqual(section, [
            "#### Non-ATC drugs",
            "- [alpha <sub>(0/3/0)</sub>](drugs/drug_alpha/)",
            "- gap <sub>(0/0/0)</sub>",
            "- [zebra <sub>(2/0/0)</sub>](drugs/drug_zebra/)",
        ])

    def test_sidebar_category_order_and_nested_folders(self):
        with patch.object(nav, "_atc_members", return_value={}), \
             patch.object(nav, "_panel_sections", return_value=[
                 "- **Drug groups**", "  - **ddd**", "    - [alpha](drugs/drug_alpha/)",
                 "  - **dbs**", "    - Unbuilt",
             ]):
            body = nav._render_sidebar_body(self.entries)
        headings = [line for line in body.splitlines() if line.startswith("- **")]
        self.assertEqual(headings, ["- **Drug groups**", "- **Drugs by ATC**", "- **Non-ATC drugs**",
                                    "- **Toxins**"])
        self.assertIn("  - **ddd**\n    - [alpha](drugs/drug_alpha/)", body)
        self.assertIn("  - **dbs**\n    - Unbuilt", body)
        non_atc = body.split("- **Non-ATC drugs**\n")[1].split("- **Toxins**")[0]
        self.assertNotIn("toxin_", non_atc)
        self.assertNotIn("Classified", non_atc)
        self.assertNotIn("####", body, "sidebar categories must be collapsible list folders")

    def test_empty_non_atc_section_is_omitted(self):
        self.assertEqual(nav._non_atc_section({
            "drug_classified": self.entries["drug_classified"],
            "toxin_alpha": self.entries["toxin_alpha"],
        }, link_prefix="drugs"), [])

    def test_all_six_upstream_panels_are_preserved(self):
        from pharmacolib import paths
        with patch.object(paths, "drugs_ddd", return_value=["alpha"]), \
             patch.object(paths, "drugs_of_interest", return_value=["alpha"]), \
             patch.object(paths, "drugs_dph", return_value=["alpha"]), \
             patch.object(paths, "drugs_dse", return_value=["alpha"]), \
             patch.object(paths, "drugs_dn1", return_value=["alpha"]), \
             patch.object(paths, "drugs_do1", return_value=["alpha"]), \
             patch.object(paths, "drugs_dku", return_value=["alpha"]), \
             patch.object(paths, "toxins_tn1", return_value=["alpha"]), \
             patch.object(paths, "find_drug_dir_fuzzy", return_value=None):
            section = nav._panel_sections(self.entries, link_prefix="drugs")
        self.assertEqual(section[0], "- **Drug groups**")
        self.assertEqual([line for line in section if line.startswith("  - **")],
                         [f"  - **{name}**" for name in (
                             "Benchmark (ground truth)", "Clinical use cases", "Common & PGx",
                             "Metabolic & PGx", "Investigational compounds", "Oncology ADR",
                             "Precision dosing (TDM)",
                             "Selected toxins")])
        self.assertIn("    - [alpha <sub>(0/0/0)</sub>](drugs/toxin_alpha/)", section)

    def test_stale_entry_has_no_link_when_its_page_is_missing(self):
        with tempfile.TemporaryDirectory() as tmp:
            site = Path(tmp)
            page = site / "drugs/drug_alpha/README.md"
            page.parent.mkdir(parents=True)
            page.write_text("# alpha\n")
            section = nav._non_atc_section(self.entries, link_prefix="drugs", docs_dir=site)
        self.assertIn("- [alpha <sub>(0/3/0)</sub>](drugs/drug_alpha/)", section)
        self.assertIn("- zebra <sub>(2/0/0)</sub>", section)
        self.assertNotIn("rendered", self.entries["drug_zebra"], "cached entries must not be modified")


class SidebarLabelsTest(unittest.TestCase):
    def test_page_links_are_flat_groups_and_optional_pages_need_their_file(self):
        self.assertEqual(nav._page_links(None), [
            "- [Home](/)", '- <span class="pk-sb-group">Ask</span>', "- [Ask the data](/query)",
            '- <span class="pk-sb-group">Explore</span>', "- [ADME sites](/sites)",
            "- [Ledger](/ledger/)", '- <span class="pk-sb-group">Site</span>',
            "- [Downloads](/data)", "- [About & citation](/pipeline)"])
        with tempfile.TemporaryDirectory() as tmp:
            for page in ("knowledge.md", "review.md", "graph.md"):
                (Path(tmp) / page).write_text("# x\n")
            links = nav._page_links(Path(tmp))
        self.assertIn("- [Ask the knowledge](/knowledge)", links)
        self.assertEqual(links.index("- [Graph explorer](/graph)"), links.index("- [ADME sites](/sites)") + 1)
        self.assertIn("- [Curator queue](/review/)", links)
        self.assertFalse(any(line.startswith("  ") for line in links), "page links must not fold")

    def test_atc_labels_sentence_case_keep_acronyms_and_vitamins(self):
        self.assertEqual(nav.atc_label("H", "SYSTEMIC HORMONAL PREPARATIONS, EXCL. SEX HORMONES AND INSULINS"),
                         "Systemic hormones (excl. sex hormones, insulins)")
        self.assertEqual(nav.atc_label("C09A", "ACE INHIBITORS, PLAIN"), "ACE inhibitors, plain")
        self.assertEqual(nav.atc_label("C09C", "ANGIOTENSIN II RECEPTOR BLOCKERS (ARBs), PLAIN"),
                         "Angiotensin II receptor blockers (ARBs), plain")
        self.assertEqual(nav.atc_label("B03B", "VITAMIN B12 AND FOLIC ACID"), "Vitamin B12 & folic acid")
        self.assertEqual(nav.atc_label("V08A", "X-RAY CONTRAST MEDIA, IODINATED"),
                         "X-ray contrast media, iodinated")

    def test_display_name_lowers_only_a_capitalised_word(self):
        for given, shown in (("Arketamine", "arketamine"), ("1,1,2-Trichloroethane", "1,1,2-trichloroethane"),
                             ("amphotericin B", "amphotericin B"), ("TCDD", "TCDD"),
                             ("sodium iodide (131I)", "sodium iodide (131I)")):
            self.assertEqual(nav.display_name(given), shown)

    def test_level_2_with_one_class_shows_the_class_and_repeated_names_show_the_code(self):
        entries = {"drug_a": {"slug": "a", "name": "a", "atc_codes": ["A01AA01"]},
                   "drug_b": {"slug": "b", "name": "b", "atc_codes": ["A02BA01"]},
                   "drug_c": {"slug": "c", "name": "c", "atc_codes": ["A02AA01"]}}
        names = {"A01": "STOMATOLOGICAL PREPARATIONS", "A01A": "STOMATOLOGICAL PREPARATIONS",
                 "A02": "DRUGS FOR ACID RELATED DISORDERS", "A02A": "ANTACIDS",
                 "A02B": "DRUGS FOR ACID RELATED DISORDERS"}
        with patch.object(nav, "_atc_members", return_value={}), \
             patch("pharmacolib.views.atc.load_atc_names", return_value=names):
            tree = nav._atc_tree(entries, link_prefix="drugs")
        self.assertEqual(tree, [
            "- **Drugs by ATC**", "  - **A Alimentary tract & metabolism**",
            "    - [A01A Stomatological preparations](atc/A01A.md)",
            "      - [a <sub>(0/0/0)</sub>](drugs/drug_a/)",
            "    - A02 Drugs for acid related disorders",
            "      - [A02A Antacids](atc/A02A.md)",
            "        - [c <sub>(0/0/0)</sub>](drugs/drug_c/)",
            "      - [A02B](atc/A02B.md)",
            "        - [b <sub>(0/0/0)</sub>](drugs/drug_b/)"])
