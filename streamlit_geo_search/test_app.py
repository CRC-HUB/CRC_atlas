"""Offline regression tests for the preview-only Streamlit form."""

from pathlib import Path
import hashlib
import unittest
from unittest.mock import patch

from streamlit.testing.v1 import AppTest
import yaml

import app
import fetch_geo_data as geo


APP = Path(__file__).resolve().with_name("app.py")


class SearchBuilderTests(unittest.TestCase):
    def make_app(self):
        test = AppTest.from_file(str(APP), default_timeout=25).run()
        self.assertFalse(test.exception)
        return test

    def test_defaults_use_the_existing_configuration_and_complete_vocabularies(self):
        test = self.make_app()
        self.assertEqual(test.text_input(key="search_species").value, "Homo sapiens")
        self.assertEqual(len(test.selectbox(key="search_experiment_type").options), 27)
        self.assertEqual(len(test.multiselect(key="search_library_source").options), 9)
        self.assertEqual(len(test.multiselect(key="search_strategy_categories").options), 9)
        self.assertEqual(len(test.multiselect(key="search_strategy_subcategories").options), 19)
        self.assertEqual(len(test.multiselect(key="search_strategy_native").options), 48)
        self.assertTrue(test.button(key="run_search_disabled").disabled)
        exported = yaml.safe_load(test.get("code")[1].value)
        self.assertEqual(geo.validate_search_config(exported), geo.validate_search_config({
            **geo.load_search_config(geo.DEFAULT_SEARCH_CONFIG),
            "assay": test.selectbox(key="search_experiment_type").value,
        }))

    def test_editing_fields_updates_the_preview_without_any_network_or_catalog_writes(self):
        paths = [geo.DEFAULT_SEARCH_CONFIG, app.ROOT / "Geo_studies_metadata.csv",
                 app.ROOT / "geo_sample_metadata.csv"]
        before = [hashlib.sha256(path.read_bytes()).hexdigest() for path in paths]
        with patch.object(geo, "request_entrez", side_effect=AssertionError("Unexpected Entrez request")), \
             patch.object(geo, "fetch_geo_series", side_effect=AssertionError("Unexpected GEO retrieval")), \
             patch.object(geo, "fetch_study", side_effect=AssertionError("Unexpected GSM retrieval")):
            test = self.make_app()
            test.multiselect(key="search_terms").set_value(["colorectal cancer", "tumor transcriptome"]).run()
            test.multiselect(key="search_library_source").set_value([
                "TRANSCRIPTOMIC", "TRANSCRIPTOMIC SINGLE CELL"
            ]).run()
            test.multiselect(key="search_strategy_subcategories").set_value([
                "Conventional RNA-seq", "Single-cell and single-nucleus"
            ]).run()
            test.multiselect(key="search_strategy_native").set_value(["RNA-Seq", "Spatial Transcriptomics"]).run()
            test.number_input(key="search_limit").set_value(25).run()
            self.assertFalse(test.exception)
            self.assertEqual({metric.label: metric.value for metric in test.metric}, {
                "Phrases": "2", "Sources": "2", "Strategies": "5",
            })
            query, export = [block.value for block in test.get("code")]
            self.assertIn('"colorectal cancer" OR "tumor transcriptome"', query)
            self.assertNotIn("[Library Strategy]", query)
            self.assertNotIn("[Library Source]", query)
            draft = yaml.safe_load(export)
            self.assertEqual(query, geo.build_search_query(geo.validate_search_config(draft)))
            self.assertEqual(draft["library_strategy"], ["Conventional RNA-seq", "Single-cell and single-nucleus",
                                                        "RNA-Seq", "Spatial Transcriptomics"])
            self.assertEqual(len(geo.validate_search_config(draft)["library_strategy"]), 5)
            self.assertIn("--limit): 25", export)
            self.assertTrue(test.button(key="run_search_disabled").disabled)
            test.button(key="reset_search").click().run()
            self.assertFalse(test.exception)
            defaults = app.widget_defaults()
            self.assertEqual(test.multiselect(key="search_terms").value, defaults["search_terms"])
            self.assertEqual(test.number_input(key="search_limit").value, defaults["search_limit"])
        self.assertEqual(before, [hashlib.sha256(path.read_bytes()).hexdigest() for path in paths])

    def test_empty_search_terms_do_not_produce_an_exportable_draft(self):
        test = self.make_app()
        test.multiselect(key="search_terms").set_value([]).run()
        self.assertFalse(test.exception)
        self.assertTrue(any("search_terms must be a nonempty list" in warning.value for warning in test.warning))
        self.assertFalse(test.get("code"))

    def test_knowledge_map_resolves_valid_strategies_and_combines_sources(self):
        recommendations = app.load_strategy_recommendations()
        self.assertTrue(all(values <= set(app.NATIVE_STRATEGIES) for values in recommendations.values()))
        self.assertIn("RNA-Seq", recommendations["TRANSCRIPTOMIC"])
        self.assertIn("RNA-Seq", recommendations["TRANSCRIPTOMIC SINGLE CELL"])
        self.assertIn("scRNA-seq", recommendations["TRANSCRIPTOMIC SINGLE CELL"])
        self.assertNotIn("ATAC-seq", recommendations["TRANSCRIPTOMIC"])
        self.assertIn("scATAC-seq", recommendations["GENOMIC SINGLE CELL"])
        self.assertEqual(app.recommended_strategies(["TRANSCRIPTOMIC", "GENOMIC"], recommendations),
                         recommendations["TRANSCRIPTOMIC"] | recommendations["GENOMIC"])
        self.assertIsNone(app.recommended_strategies([], recommendations))
        self.assertIsNone(app.recommended_strategies(["TRANSCRIPTOMIC", "OTHER"], recommendations))

    def test_source_selection_narrows_all_three_menus_and_show_all_restores_them(self):
        test = self.make_app()
        test.multiselect(key="search_library_source").set_value(["TRANSCRIPTOMIC SINGLE CELL"]).run()
        self.assertFalse(test.exception)
        self.assertIn("Transcriptomics", test.multiselect(key=app.STRATEGY_KEYS[0]).options)
        self.assertNotIn("Epigenomics & chromatin", test.multiselect(key=app.STRATEGY_KEYS[0]).options)
        self.assertIn("Single-cell and single-nucleus", test.multiselect(key=app.STRATEGY_KEYS[1]).options)
        self.assertNotIn("DNA methylation", test.multiselect(key=app.STRATEGY_KEYS[1]).options)
        self.assertEqual(set(test.multiselect(key=app.STRATEGY_KEYS[2]).options),
                         app.load_strategy_recommendations()["TRANSCRIPTOMIC SINGLE CELL"])
        # Recommendations do not automatically add a library-strategy filter.
        self.assertEqual(yaml.safe_load(test.get("code")[1].value)["library_strategy"], [])
        test.checkbox(key=app.SHOW_ALL_STRATEGIES_KEY).check().run()
        self.assertEqual([len(test.multiselect(key=key).options) for key in app.STRATEGY_KEYS], [9, 19, 48])
        self.assertEqual(yaml.safe_load(test.get("code")[1].value)["library_strategy"], [])
        test.checkbox(key=app.SHOW_ALL_STRATEGIES_KEY).uncheck().run()
        test.multiselect(key="search_library_source").set_value(["TRANSCRIPTOMIC", "GENOMIC"]).run()
        self.assertEqual(set(test.multiselect(key=app.STRATEGY_KEYS[2]).options),
                         app.recommended_strategies(["TRANSCRIPTOMIC", "GENOMIC"], app.load_strategy_recommendations()))
        test.multiselect(key="search_library_source").set_value(["TRANSCRIPTOMIC", "OTHER"]).run()
        self.assertEqual(len(test.multiselect(key=app.STRATEGY_KEYS[2]).options), 48)
        test.button(key="reset_search").click().run()
        self.assertFalse(test.exception)
        self.assertFalse(test.checkbox(key=app.SHOW_ALL_STRATEGIES_KEY).value)
        self.assertEqual(test.multiselect(key="search_library_source").value, app.widget_defaults()["search_library_source"])

    def test_recommendations_preserve_existing_selections_and_full_group_meaning(self):
        test = self.make_app()
        test.multiselect(key="search_library_source").set_value(["TRANSCRIPTOMIC SINGLE CELL"]).run()
        test.multiselect(key=app.STRATEGY_KEYS[0]).set_value(["Transcriptomics"]).run()
        test.multiselect(key=app.STRATEGY_KEYS[2]).set_value(["scRNA-seq"]).run()
        initial = yaml.safe_load(test.get("code")[1].value)
        self.assertEqual(initial["library_strategy"], ["Transcriptomics", "scRNA-seq"])
        self.assertEqual(len(geo.validate_search_config(initial)["library_strategy"]), 13)
        test.multiselect(key="search_library_source").set_value(["GENOMIC"]).run()
        self.assertFalse(test.exception)
        self.assertEqual(test.multiselect(key=app.STRATEGY_KEYS[2]).value, ["scRNA-seq"])
        self.assertEqual(test.multiselect(key=app.STRATEGY_KEYS[0]).value, ["Transcriptomics"])
        self.assertIn("scRNA-seq", test.multiselect(key=app.STRATEGY_KEYS[2]).options)
        self.assertTrue(any("Existing selections outside the recommendations" in warning.value for warning in test.warning))
        self.assertEqual(yaml.safe_load(test.get("code")[1].value)["library_strategy"], initial["library_strategy"])
        test.multiselect(key=app.STRATEGY_KEYS[2]).set_value([]).run()
        self.assertNotIn("scRNA-seq", test.multiselect(key=app.STRATEGY_KEYS[2]).options)


if __name__ == "__main__":
    unittest.main()
