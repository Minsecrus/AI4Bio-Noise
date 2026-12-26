"""Offline checks on the exact public counts and screening decisions in H011/H012."""
import runpy
import unittest
from fractions import Fraction
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1] / "propositions"
H11 = runpy.run_path(str(ROOT / "H011-correction-vs-deletion/analyze.py"))
H12 = runpy.run_path(str(ROOT / "H012-anomaly-followup/analyze.py"))


class CorrectionCounts(unittest.TestCase):
    def test_rounded_accuracies_give_tight_integer_bounds(self):
        for dataset, n, x, y, z, w, initial, *rates in H11["read"]("retina"):
            for rate in [initial, *rates]:
                target = Fraction(rate)
                low = target - Fraction(1, 2000)
                high = target + Fraction(1, 2000)
                lo, hi = H11["compatible"](int(n), rate)
                self.assertLess(Fraction(lo-1, int(n)), low, dataset)
                self.assertLessEqual(low, Fraction(lo, int(n)), dataset)
                self.assertLess(Fraction(hi, int(n)), high, dataset)
                self.assertLessEqual(high, Fraction(hi+1, int(n)), dataset)

    def test_bounds_do_not_force_a_rate_ranking(self):
        for n, old, rate, gain in [(14358, 13158, "0.929", 174),
                                    (3178, 2880, "0.928", 68)]:
            lo, hi = H11["compatible"](n, rate)
            minimum, maximum = H11["deletion_bounds"](n, old, lo, hi)
            self.assertEqual(lo-old, gain)
            self.assertEqual(minimum, Fraction(old, n-gain))
            self.assertLess(minimum, Fraction(lo, n))
            self.assertGreater(maximum, Fraction(hi, n))

    def test_lower_bound_requires_a_net_gain(self):
        lo, hi = H11["compatible"](14358, "0.836")
        with self.assertRaises(ValueError):
            H11["deletion_bounds"](14358, 13158, lo, hi)


class ScreeningChecks(unittest.TestCase):
    def setUp(self):
        self.catalog = H12["read"]("catalog")
        self.decisions = H12["read"]("screening")

    def test_prefix_uses_link_id_and_skips_unlisted_ids(self):
        pages, ledger, selected = H12["screen"](self.catalog, self.decisions)
        self.assertEqual((len(pages), len(ledger)), (270, 108))
        self.assertEqual(selected, [1, 22, 25, 108, 122])
        self.assertNotIn(3, pages)
        self.assertNotIn(123, ledger)
        self.assertTrue(all(ledger[i][0] == "exclude" for i in (31, 32, 33, 34)))

    def test_omitted_or_repeated_decision_fails(self):
        excluded = next(r for r in self.decisions if r[1] == "119")
        for rows in (self.decisions + [excluded], [r for r in self.decisions if r != excluded]):
            with self.assertRaises(ValueError):
                H12["screen"](self.catalog, rows)

    def test_published_and_reincluded_counts_are_distinct(self):
        _, ledger, selected = H12["screen"](self.catalog, self.decisions)
        text = H12["result"](ledger, selected)
        self.assertIn("48/48 | 0/29 | 100.00", text)
        self.assertIn("48/48 | 1/30 | 96.67", text)
        self.assertIn("86/217", text)


if __name__ == "__main__":
    unittest.main()
