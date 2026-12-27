"""Offline regression tests for audit boundaries. Use python -B -m unittest discover -s tests."""
import csv
import io
import runpy
import sys
import unittest
from fractions import Fraction
from pathlib import Path
from unittest.mock import patch

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))
import audit_project as project
from audit_assets import identity
from make_figures import retraction_data
from qc_audit import DUAL_COMPARE_FIELDS, audit_dual_passes, audit_tier1, audit_tier2

H005 = runpy.run_path(str(ROOT / "propositions/H005-cleaning-coverage/analyze.py"))


class TableChecks(unittest.TestCase):
    def test_no_denominator_is_not_zero_disagreement(self):
        _, summary = audit_dual_passes([], [])
        self.assertIsNone(summary["paper_level_disagreement_rate"])
        self.assertIsNone(summary["field_level_disagreement_rate"])
        actual = project.rows("tier1/tier1_extraction")[0]
        self.assertTrue(all(actual[k] for k in DUAL_COMPARE_FIELDS))
        _, agreed = audit_dual_passes([actual], [actual])
        self.assertEqual(agreed["field_level_disagreement_rate"], 0.0)
        with self.assertRaises(ValueError):
            audit_dual_passes([actual, actual], [actual])

    def test_duplicate_and_length_checks(self):
        tax = project.load_json(project.CONFIG_DIR / "taxonomy.json")
        core = project.rows("tier1/tier1_extraction")[0]
        broad = project.rows("tier2/tier2_metadata")[0]
        self.assertTrue(audit_tier2([broad, broad], tax)[0])
        at_limit = dict(core, anchor_quote="word " * 30)
        self.assertFalse(audit_tier1([at_limit], tax)[1])
        over = dict(core, anchor_quote="word " * 31)
        self.assertTrue(audit_tier1([over], tax)[1])

    def test_candidate_identifier_swapped(self):
        with self.assertRaises(ValueError):
            two = project.rows("processed/candidates_verified")[:2]
            project.check_identity(*two, "changed identity")

    def test_paper_and_version_ids(self):
        self.assertEqual(identity({"doi": "NA", "url": "https://arxiv.org/abs/2604.27646v2"}),
                         "arxiv:2604.27646")
        self.assertEqual(identity({"doi": "https://doi.org/10.1039/D3SC04185A"}),
                         "10.1039/d3sc04185a")
        self.assertFalse(identity({"doi": "NA", "url": ""}))


class RetractionFigures(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.data = retraction_data()

    def test_paired_gaps_use_complete_years_and_fixed_pairs(self):
        self.assertEqual(self.data["last"], 2025)
        self.assertEqual([tuple(round(v, 2) for v in row) for row in self.data["gaps"]],
                         [(31, 0.22, 0.03, 0.33), (25, 0.14, -0.08, 0.24)])

    def test_citer_shares_compare_each_paper_to_its_own_controls(self):
        ai, cancer = self.data["pubmed"]
        self.assertEqual((ai[0], cancer[0]), (14, 13))
        self.assertEqual([round(100 * v, 1) for v in ai[1:]], [11.0, 18.4, -1.7, -17.1, 0.2])
        self.assertEqual([round(100 * v, 1) for v in cancer[1:3]], [100.0, 88.5])

    def test_publisher_and_context_panels_keep_separate_denominators(self):
        all_rows, omitted = self.data["reasons"]
        self.assertEqual(all_rows[:2], (359 / 872, 2202 / 7502))
        self.assertEqual(omitted[:2], (27 / 428, 1504 / 6408))
        ctx = self.data["counts"]
        self.assertEqual((ctx["unwarned_total_count"], ctx["unwarned_substantive_or_table_count"],
                          ctx["audited_n"]), (35, 15, 36))
        self.assertEqual((ctx["ref_prints_retracted_still_unwarned_count"],
                          ctx["ref_prints_retracted_label_count"]), (6, 7))


class PublishedEvidence(unittest.TestCase):
    def test_catalog_does_not_count_entries_as_unique_objects(self):
        self.assertEqual(H005["catalog_summary"](H005["read"]("catalog.csv"), "IC50"),
                         (67, 39, 34, 32))

    def test_rounding_and_saved_differences(self):
        result = H005["analyze"](H005["read"]("published.csv"))
        rows = list(csv.DictReader(io.StringIO(result["differences.csv"])))
        self.assertEqual({r["cell"] for r in rows}, {"9", "14", "28"})
        self.assertEqual(sum(r["readout"] == "IC50" and r["metric"].startswith("mcc")
                             for r in rows), 6)
        main = next(csv.DictReader(io.StringIO(result["coverage.csv"])))
        self.assertEqual((main["points_pct"], main["assay_pairs_pct"]), ("0.894", "1.915"))

    def test_mismatched_matrix_denominator_is_rejected(self):
        read = H005["read"]
        def changed(name):
            data = read(name)
            if name == "counts.csv":
                data[0]["a"] = str(int(data[0]["a"]) + 1)
            return data
        with patch.dict(H005["analyze"].__globals__, read=changed):
            with self.assertRaises(ValueError):
                H005["analyze"](read("published.csv"))

    def test_reported_precision_bounds_the_drop(self):
        results = H005["analyze"](H005["read"]("published.csv"))
        bounds = {r["metric"]: r for r in csv.DictReader(io.StringIO(results["rounding_bounds.csv"]))}
        self.assertEqual(set(bounds), {"gt03", "gt10"})
        self.assertEqual(H005["compatible_counts"](38022, "0.64"), (24144, 24524))
        self.assertEqual(H005["compatible_counts"](340, "0.48"), (162, 164))
        self.assertEqual(Fraction(bounds["gt03"]["min_drop_fraction"]),
                         Fraction(24144, 38022) - Fraction(164, 340))
        self.assertEqual(Fraction(bounds["gt10"]["max_drop_fraction"]),
                         Fraction(10456, 38022) - Fraction(43, 340))
        with self.assertRaises(ValueError):
            H005["compatible_counts"](340, "1.01")

    def test_non_nested_thresholds_are_rejected(self):
        rows = H005["read"]("published.csv")
        rows[0]["gt10"] = "0.80"
        with self.assertRaises(ValueError):
            H005["analyze"](rows)


if __name__ == "__main__":
    unittest.main()
