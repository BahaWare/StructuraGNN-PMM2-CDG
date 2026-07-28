import importlib.util
import json
import os
import unittest
from zipfile import ZipFile

import pandas as pd

BASE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))


def load_script(name, filename):
    spec = importlib.util.spec_from_file_location(name, os.path.join(BASE, "scripts", filename))
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


class ScientificIntegrityTests(unittest.TestCase):
    def test_unknown_mechanism_is_not_promoted(self):
        scoring = load_script("scoring", "06_rescuability_map.py")
        self.assertEqual(scoring.norm_mech(""), "unknown")
        self.assertEqual(scoring.norm_mech("unexpected-label"), "unknown")
        self.assertEqual(scoring.rescuability_score("unknown", 0, 1, 50, 100), 0.1)

    def test_ground_truth_variants_are_unique(self):
        truth = pd.read_csv(os.path.join(BASE, "data", "ground_truth_template.csv"))
        self.assertFalse(truth["variant"].duplicated().any())

    def test_feature_variants_are_unique(self):
        features = pd.read_csv(os.path.join(BASE, "data", "pmm2_variants_with_features.csv"))
        self.assertFalse(features["variant"].duplicated().any())
        self.assertNotIn("p.F115L", set(features["variant"]), "Mouse-equivalent F115L must not enter human panel")

    def test_no_obsolete_accuracy_claim(self):
        for filename in (
            "README.md",
            os.path.join("competition", "COMPETITION_REPORT_TR.md"),
            os.path.join("competition", "COMPETITION_REPORT_EN.md"),
        ):
            with open(os.path.join(BASE, filename), encoding="utf-8") as handle:
                self.assertNotIn("81.2", handle.read())

    def test_verified_dataset_is_traceable(self):
        verified = pd.read_csv(os.path.join(BASE, "data", "pmm2_mechanisms_verified_2025.csv"))
        self.assertEqual(len(verified), 41)
        self.assertTrue(verified["source_doi"].notna().all())
        self.assertTrue(verified["source_table"].eq("Table 1").all())
        self.assertEqual(int((verified["mechanism_expert"] == "uncertain").sum()), 4)

    def test_external_rescue_evidence_is_traceable(self):
        evidence = pd.read_csv(os.path.join(BASE, "data", "pmm2_rescue_evidence_2017.csv"))
        self.assertEqual(len(evidence), 20)
        self.assertEqual(evidence["variant"].nunique(), 4)
        self.assertTrue(evidence["source_doi"].eq("10.1002/humu.23138").all())
        self.assertTrue(evidence["source_table"].eq("Table 4").all())

    def test_amenability_endpoint_scope_is_not_clinical(self):
        panel = pd.read_csv(os.path.join(BASE, "data", "pmm2_pharmacochaperone_amenability_2022.csv"))
        self.assertEqual(len(panel), 18)
        self.assertEqual(int(panel["platform_amenable"].sum()), 15)
        self.assertTrue(panel["source_doi"].eq("10.1002/humu.24431").all())
        self.assertTrue(panel["endpoint_scope"].str.contains("not clinical response").all())

    def test_tree_result_is_marked_post_selection(self):
        with open(os.path.join(BASE, "results", "robust_tree_validation_summary.json"), encoding="utf-8") as handle:
            summary = json.load(handle)
        self.assertEqual(summary["selection_status"], "post_selection_internal_validation")
        self.assertEqual(summary["n_residues"], 31)
        self.assertLessEqual(summary["logo_balanced_accuracy"], 1.0)

    def test_locked_panel_contains_only_unmapped_candidates(self):
        panel = pd.read_csv(os.path.join(BASE, "results", "locked_prospective_candidate_panel.csv"))
        self.assertEqual(set(panel["variant"]), {"p.D12H", "p.I220V"})
        self.assertTrue(panel["mechanism_prediction"].eq("catalysis").all())
        self.assertTrue(panel["conformal_set"].eq("catalysis").all())

    def test_locked_candidate_mechanistic_geometry(self):
        metrics = pd.read_csv(os.path.join(BASE, "results", "locked_candidate_mechanistic_metrics.csv")).set_index("variant")
        self.assertLess(metrics.at["p.D12H", "mg_min_distance_A"], 2.0)
        self.assertLess(metrics.at["p.I220V", "mg_min_distance_A"], 4.0)
        self.assertEqual(int(metrics.at["p.I220V", "network_steps_to_catalytic"]), 1)

    def test_inferior_hierarchical_model_is_rejected(self):
        with open(os.path.join(BASE, "results", "hierarchical_model_audit_summary.json"), encoding="utf-8") as handle:
            summary = json.load(handle)
        self.assertEqual(summary["hierarchical_status"], "rejected_no_improvement")
        self.assertLess(summary["hierarchical_logo_balanced_accuracy"], summary["direct_logo_balanced_accuracy"])

    def test_mutation_features_are_not_falsely_promoted(self):
        with open(os.path.join(BASE, "results", "mutation_aware_model_audit_summary.json"), encoding="utf-8") as handle:
            summary = json.load(handle)
        self.assertFalse(summary["mutation_features_improved_logo"])
        self.assertEqual(summary["selection_status"], "post_selection_stability_ensemble")
        self.assertGreaterEqual(summary["forest_size_stability_ensemble_logo_ba"], 0.80)

    def test_locked_literature_extension_is_unseen_by_residue(self):
        source = pd.read_csv(os.path.join(BASE, "data", "pmm2_briso_2022_figure5_mechanisms.csv"))
        test = pd.read_csv(os.path.join(BASE, "results", "locked_literature_extension_predictions.csv"))
        train = pd.read_csv(os.path.join(BASE, "data", "pmm2_verified_2025_with_features.csv"))
        train = train[(train["mechanism_expert"] != "uncertain") &
                      (train["mechanism_expert"] != "activator-binding")]
        self.assertEqual(len(source), 101)
        self.assertEqual(int((source["mechanism_expert"] == "uncertain").sum()), 8)
        self.assertEqual(len(test), 46)
        self.assertEqual(test["position"].nunique(), 38)
        self.assertTrue(set(test["position"]).isdisjoint(set(train["position"])))

    def test_locked_literature_result_scope_is_explicit(self):
        with open(os.path.join(BASE, "results", "locked_literature_extension_summary.json"), encoding="utf-8") as handle:
            summary = json.load(handle)
        self.assertGreaterEqual(summary["balanced_accuracy"], 0.80)
        self.assertIn("shared structural labeling framework", summary["independence_scope"])

    def test_external_dynamics_source_quality_and_scope(self):
        source = pd.read_csv(os.path.join(BASE, "data", "pmm2_dynamicasome_2025_features.csv"))
        with open(os.path.join(BASE, "results", "external_dynamics_triangulation_summary.json"),
                  encoding="utf-8") as handle:
            summary = json.load(handle)
        self.assertEqual(len(source), 1453)
        self.assertFalse(source["variant"].duplicated().any())
        self.assertEqual(summary["duplicate_variant"], "p.A108E")
        self.assertEqual(summary["locked_test_coverage"], "45/46")
        self.assertLess(summary["balanced_accuracy"], 0.20)
        self.assertIn("pathogenicity", summary["claim_boundary"])

    def test_final_audit_recomputes_and_passes_all_checks(self):
        with open(os.path.join(BASE, "results", "final_scientific_audit.json"),
                  encoding="utf-8") as handle:
            audit = json.load(handle)
        self.assertEqual(audit["audit_checks_failed"], 0)
        self.assertEqual(audit["audit_checks_passed"], audit["audit_checks_total"])
        self.assertAlmostEqual(
            audit["headline_locked_test"]["balanced_accuracy_recomputed"],
            0.826667,
            places=6,
        )
        self.assertIn("explicit_caveats", audit["overall_status"])

    def test_final_claim_registry_blocks_clinical_overclaim(self):
        claims = pd.read_csv(os.path.join(BASE, "results", "final_claims_registry.csv"))
        self.assertEqual(set(claims["claim_id"]), {"C1", "C2", "C3", "C4", "C5"})
        text = " ".join(claims["prohibited_wording"].astype(str))
        self.assertIn("klinik", text.lower())
        self.assertIn("tedavi", text.lower())

    def test_tubitak_package_excludes_environment_and_legacy_outputs(self):
        package = os.path.join(BASE, "results", "TUBITAK_FINAL_PACKAGE.zip")
        with ZipFile(package) as archive:
            names = set(archive.namelist())
        self.assertIn("results/dashboard.html", names)
        self.assertIn("results/final_scientific_audit.json", names)
        self.assertIn("scripts/30_build_tubitak_final_package.py", names)
        self.assertFalse(any(name.startswith("venv/") for name in names))
        self.assertFalse(any(name.startswith("models/") for name in names))
        self.assertNotIn("results/gnn_confusion_matrix.png", names)
        self.assertNotIn("results/rescuability_map.csv", names)


if __name__ == "__main__":
    unittest.main()
