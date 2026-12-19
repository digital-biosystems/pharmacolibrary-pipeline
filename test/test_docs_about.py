"""DrugBank-first About sections, offline wiki fallback and explicit-identity enrichment."""
from pathlib import Path
from tempfile import TemporaryDirectory
from types import SimpleNamespace
import unittest
from unittest.mock import Mock, patch

from pharmacolib.docs.build import Artifacts, _render_about
from pharmacolib.inputs import wiki_about


class AboutTest(unittest.TestCase):
    def setUp(self):
        # DrugBank's prose is shown in the local build only (publish_profile);
        # test_public_build_never_shows_drugbank_prose covers the public one
        env = patch.dict("os.environ", {"PHARMACOLIB_PROFILE": "local"})
        env.start()
        self.addCleanup(env.stop)

    def test_public_build_never_shows_drugbank_prose(self):
        with patch.dict("os.environ", {"PHARMACOLIB_PROFILE": "public"}):
            text = _render_about(self.artifact(
                drugbank={"drugbank_id": "DB19150", "description": "Source text"},
                wikipedia={"title": "Arketamine", "extract": "Wiki text."}))
        self.assertNotIn("Source text", text)
        self.assertNotIn("go.drugbank.com", text)
        self.assertIn("Wikipedia", text)

    def artifact(self, **changes):
        values = dict(manifest={"generic_name": "Arketamine", "atc_codes": []},
                      drugbank={}, wikipedia={}, wikidata={})
        values.update(changes)
        return SimpleNamespace(**values)

    def test_drugbank_text_takes_precedence_and_preserves_markup(self):
        a = self.artifact(drugbank={"description": "Original <i>source</i>."},
                          wikipedia={"title": "Arketamine", "extract": "Wiki text."})
        text = _render_about(a)
        self.assertIn("**Description.** Original <i>source</i>.", text)
        self.assertNotIn("Wiki text", text)
        self.assertNotIn("Wikipedia", text)

    def test_existing_summary_is_preserved_ahead_of_fallback_sources(self):
        a = self.artifact(dir=Path("/fixture/drug"), drugbank={"description": "DrugBank text"},
                          wikipedia={"title": "Arketamine", "extract": "Wiki text"})
        with patch("pharmacolib.drug_about.markdown", return_value="Existing sourced summary"):
            self.assertEqual(_render_about(a), "## About\n\nExisting sourced summary")

    def test_drugbank_fallback_is_attributed(self):
        text = _render_about(self.artifact(drugbank={"drugbank_id": "DB19150", "description": "Source text"}))
        self.assertIn("https://go.drugbank.com/drugs/DB19150", text)
        self.assertIn("https://go.drugbank.com/releases/latest", text)
        self.assertNotIn("CC BY-NC", text)

    def test_indication_alone_keeps_existing_behaviour(self):
        self.assertIn("**Indication.** Source indication.", _render_about(
            self.artifact(drugbank={"indication": "Source indication."})))

    def test_wikipedia_first_paragraph_attribution_and_revision(self):
        a = self.artifact(drugbank={"description": " \n", "indication": None}, wikipedia={
            "title": "Arketamine", "extract": "First paragraph.\r\nContinued.\r\n\r\nSecond paragraph.",
            "revision_id": 123, "wikidata_id": "Q123",
        })
        text = _render_about(a)
        self.assertIn("## About", text)
        self.assertIn("First paragraph. Continued.", text)
        self.assertNotIn("Second paragraph", text)
        self.assertIn("https://en.wikipedia.org/wiki/Arketamine?oldid=123", text)
        self.assertIn("https://www.wikidata.org/wiki/Q123", text)
        self.assertIn("CC BY-SA 4.0", text)
        self.assertEqual(text, _render_about(a))

    def test_wikidata_description_without_wikipedia_text(self):
        text = _render_about(self.artifact(wikidata={"id": "Q123", "description": "Source description."}))
        self.assertIn("Description (Wikidata)", text)
        self.assertIn("Source description.", text)
        self.assertIn("CC0", text)

    def test_upstream_qid_cache_is_supported(self):
        text = _render_about(self.artifact(wikidata={"qid": "Q123", "description": "Cached facts description"}))
        self.assertIn("Cached facts description", text)
        self.assertIn("https://www.wikidata.org/wiki/Q123", text)

    def test_explicit_identifier_renders_links_without_guessing_prose(self):
        a = self.artifact(manifest={"generic_name": "Arketamine", "wikipedia": "Arketamine", "wikidata_id": "Q123"})
        text = _render_about(a)
        self.assertIn("Introductory text not cached", text)
        self.assertIn("https://en.wikipedia.org/wiki/Arketamine", text)
        self.assertIn("https://www.wikidata.org/wiki/Q123", text)
        self.assertNotIn("CC BY-SA", text)
        self.assertEqual(_render_about(self.artifact()), "", "a drug name alone must not imply a wiki match")

    def test_untrusted_text_is_escaped_and_unsafe_links_are_rejected(self):
        text = _render_about(self.artifact(wikipedia={"title": "Arketamine", "extract": '<script>alert("x")</script> & text'}))
        self.assertNotIn("<script>", text)
        self.assertIn("&lt;script&gt;", text)
        self.assertIn("&amp; text", text)
        for ref in ("https://evil.example/wiki/Arketamine", "https://[invalid", "javascript:alert(1)", "Category:Drugs"):
            self.assertEqual(_render_about(self.artifact(manifest={"wikipedia": ref})), "")

    def test_mismatched_cache_does_not_supply_text_or_revision(self):
        a = self.artifact(manifest={"wikipedia": "Arketamine", "wikidata_id": "Q123"},
                          wikipedia={"title": "Different drug", "extract": "Wrong paragraph", "revision_id": 456},
                          wikidata={"id": "Q456", "description": "Wrong description"})
        text = _render_about(a)
        self.assertNotIn("Wrong", text)
        self.assertNotIn("oldid", text)

    def test_redirected_article_matches_requested_title(self):
        text = _render_about(self.artifact(manifest={"wikipedia": "Known alias"}, wikipedia={
            "title": "Canonical article", "requested_title": "Known alias", "extract": "Source paragraph",
        }))
        self.assertIn("Source paragraph", text)
        self.assertIn("/wiki/Canonical_article", text)

    def test_non_atc_artifacts_load_cached_sources(self):
        with TemporaryDirectory() as tmp:
            drug = Path(tmp) / "drugs_non_atc/drug_fixture"
            source = drug / "sources"
            source.mkdir(parents=True)
            (drug / "manifest.yaml").write_text("generic_name: Fixture\natc_codes: []\n")
            (source / "wikipedia.yaml").write_text("title: Fixture\nextract: Cached first paragraph.\n")
            a = Artifacts(Path(tmp), "fixture")
            self.assertIn("Cached first paragraph.", _render_about(a))
            (source / "wikipedia.yaml").write_text("- unexpected list\n")
            self.assertEqual(_render_about(Artifacts(Path(tmp), "fixture")), "")


class WikiEnrichmentTest(unittest.TestCase):
    def wikipedia_response(self, **changes):
        page = {"ns": 0, "title": "Arketamine", "extract": "First paragraph.\n\nLater paragraph.",
                "pageprops": {"wikibase_item": "Q123"}, "revisions": [{"revid": 123}]}
        page.update(changes)
        return {"query": {"pages": [page]}}

    def test_explicit_wikipedia_link_populates_cache_without_name_search(self):
        with TemporaryDirectory() as tmp:
            drug = Path(tmp)
            (drug / "manifest.yaml").write_text("generic_name: Arketamine\nwikipedia: Arketamine\n")
            get = Mock(return_value=self.wikipedia_response())
            self.assertTrue(wiki_about.enrich(drug, get=get))
            self.assertEqual(get.call_args.kwargs["params"]["titles"], "Arketamine")
            cache = wiki_about.load_source(drug / "sources/wikipedia.yaml")
            self.assertEqual(cache["extract"], "First paragraph.")
            self.assertEqual(cache["requested_title"], "Arketamine")
            self.assertEqual(cache["revision_id"], 123)
            self.assertEqual(cache["wikidata_id"], "Q123")
            self.assertFalse(wiki_about.enrich(drug, get=get))
            get.assert_called_once()

    def test_no_identifier_or_existing_drugbank_prose_never_fetches(self):
        with TemporaryDirectory() as tmp:
            drug = Path(tmp)
            (drug / "manifest.yaml").write_text("generic_name: Arketamine\n")
            get = Mock()
            self.assertFalse(wiki_about.enrich(drug, get=get))
            (drug / "manifest.yaml").write_text("wikipedia: Arketamine\n")
            source = drug / "sources"
            source.mkdir()
            (source / "drugbank.yaml").write_text("description: Existing description.\n")
            self.assertFalse(wiki_about.enrich(drug, force=True, get=get))
            get.assert_not_called()

    def test_stale_cache_is_refreshed_without_force(self):
        with TemporaryDirectory() as tmp:
            drug = Path(tmp)
            (drug / "manifest.yaml").write_text("wikipedia: Arketamine\n")
            source = drug / "sources"
            source.mkdir()
            (source / "wikipedia.yaml").write_text("title: Different drug\nextract: Wrong paragraph\n")
            get = Mock(return_value=self.wikipedia_response())
            self.assertTrue(wiki_about.enrich(drug, get=get))
            self.assertEqual(wiki_about.load_source(source / "wikipedia.yaml")["extract"], "First paragraph.")

    def test_wikidata_sitelink_fetches_exact_article(self):
        with TemporaryDirectory() as tmp:
            drug = Path(tmp)
            (drug / "manifest.yaml").write_text("wikidata_id: Q123\n")
            get = Mock(side_effect=[{"entities": {"Q123": {"id": "Q123",
                "descriptions": {"en": {"value": "Short source description"}},
                "sitelinks": {"enwiki": {"title": "Arketamine"}},
            }}}, self.wikipedia_response()])
            self.assertTrue(wiki_about.enrich(drug, get=get))
            self.assertEqual(get.call_args_list[1].kwargs["params"]["titles"], "Arketamine")
            self.assertEqual(wiki_about.load_source(drug / "sources/wikidata.yaml")["id"], "Q123")

    def test_disambiguation_or_missing_article_is_not_cached(self):
        for changes in ({"pageprops": {"disambiguation": ""}}, {"missing": True}, {"ns": 14}):
            with self.assertRaises(ValueError):
                wiki_about.fetch_wikipedia("Arketamine", Mock(return_value=self.wikipedia_response(**changes)))

    def test_first_actual_html_paragraph_only_is_cached(self):
        get = Mock(return_value=self.wikipedia_response(extract=(
            '<p class="mw-empty-elt">\n</p><p><b>First</b> paragraph.\nContinued &amp; intact.</p>'
            '<p>Second paragraph must not be copied.</p>'
        )))
        cache = wiki_about.fetch_wikipedia("Arketamine", get)
        self.assertEqual(cache["extract"], "First paragraph. Continued & intact.")
        self.assertNotIn("explaintext", get.call_args.kwargs["params"])

    def test_conflicting_entity_ids_are_not_written(self):
        with TemporaryDirectory() as tmp:
            drug = Path(tmp)
            (drug / "manifest.yaml").write_text("wikidata_id: Q456\nwikipedia: Arketamine\n")
            get = Mock(side_effect=[{"entities": {"Q456": {"id": "Q456"}}}, self.wikipedia_response()])
            with self.assertRaisesRegex(ValueError, "disagree"):
                wiki_about.enrich(drug, get=get)
            self.assertFalse((drug / "sources").exists())

    def test_wikipedia_failure_keeps_wikidata_description(self):
        with TemporaryDirectory() as tmp:
            drug = Path(tmp)
            (drug / "manifest.yaml").write_text("wikidata_id: Q123\n")
            get = Mock(side_effect=[{"entities": {"Q123": {"id": "Q123",
                "descriptions": {"en": {"value": "Short source description"}},
                "sitelinks": {"enwiki": {"title": "Arketamine"}},
            }}}, OSError("offline")])
            self.assertTrue(wiki_about.enrich(drug, get=get))
            self.assertFalse((drug / "sources/wikipedia.yaml").exists())
            self.assertEqual(wiki_about.load_source(drug / "sources/wikidata.yaml")["description"], "Short source description")

    def test_refresh_preserves_upstream_wikidata_facts(self):
        with TemporaryDirectory() as tmp:
            drug = Path(tmp)
            (drug / "manifest.yaml").write_text("wikidata_id: Q123\n")
            source = drug / "sources"
            source.mkdir()
            (source / "wikidata.yaml").write_text(
                "qid: Q123\ndescription: Existing description\nconditions_treated:\n- Condition\nmatched_by: drugbank\n")
            get = Mock(return_value={"entities": {"Q123": {"id": "Q123",
                "descriptions": {"en": {"value": "Refreshed description"}},
            }}})
            self.assertTrue(wiki_about.enrich(drug, force=True, get=get))
            cached = wiki_about.load_source(source / "wikidata.yaml")
            self.assertEqual(cached["qid"], "Q123")
            self.assertEqual(cached["conditions_treated"], ["Condition"])
            self.assertEqual(cached["matched_by"], "drugbank")
            self.assertEqual(cached["description"], "Refreshed description")
