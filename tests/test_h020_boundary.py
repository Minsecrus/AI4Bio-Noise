"""Exact without-replacement decision probabilities for H020's post hoc stress test."""
from collections import Counter
import csv
from decimal import Decimal
from itertools import combinations, product
from math import comb
from pathlib import Path
import runpy
import unittest


HERE = Path(__file__).resolve().parents[1] / "propositions/H020-link-audit"
A = runpy.run_path(str(HERE / "boundary.py"))


class BoundaryTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.text = A["OUT"].read_text(encoding="utf-8")
        cls.rows = list(csv.DictReader(cls.text.splitlines()))

    def test_subset_enumeration_including_ties_and_empty_tails(self):
        for n in range(1, 9):
            for b, q in product(range(n+1), range(1, n+1)):
                decisions = Counter()
                for sample in combinations(range(n), q):
                    k = sum(i < b for i in sample)
                    row = dict(name="S", size=n, bad=k, good=q-k, neutral=0, unknown=0)
                    decisions[A["summarize"]([row])["decision"]] += 1
                expected = tuple(decisions[t] for t in ("pass", "hold", "uncertain"))
                self.assertEqual(A["counts"](b, n-b, q), expected)
        tie = A["score"](0, 7, 7, 14)
        self.assertEqual((tie["correct"], tie["error_type"]), (1, "false_hold"))
        for inputs in ((1, 2, 4), (1, 1, 0), (-1, 3, 1)):
            with self.assertRaises(ValueError):
                A["counts"](*inputs)

    def test_independent_hypergeometric_tails_at_500(self):
        self.assertEqual(A["cutoffs"](7545, 500), (220, 280))
        for b in (3772, 3774):
            g = 7545 - b
            masses = [comb(b, k) * comb(g, 500-k) for k in range(501)]
            self.assertEqual(A["counts"](b, g, 500),
                             (sum(masses[:221]), sum(masses[280:]), sum(masses[221:280])))

    def test_near_census_decisions(self):
        # With delta -1, passing requires that the single omitted row is bad.
        self.assertEqual(A["counts"](3772, 3773, 7544), (3772, 0, 3773))
        # With delta +3 and two omitted rows, only omitting two bad rows is inconclusive.
        rest = comb(3774, 2)
        self.assertEqual(A["counts"](3774, 3771, 7543), (0, comb(7545, 2) - rest, rest))
        self.assertEqual(A["counts"](3774, 3771, 7544), (0, 7545, 0))

    def test_scope_rates_and_reproduction(self):
        populations = A["load"]()
        self.assertEqual(tuple(populations), (0, 175, 269, 345, 363, 364, 383, 458, 552, 1033))
        budgets = (50, 150, 500, 1500, 5000, 7000, 7400, 7500, 7540, 7543, 7544, 7545)
        expected = set(product(populations, budgets))
        for row in self.rows:
            x, q = int(row["x"]), int(row["budget"])
            expected.remove((x, q))
            b, g = populations[x]
            self.assertEqual((int(row["bad"]), int(row["good"])), (b, g))
            self.assertEqual((int(row["n"]), int(row["delta"]), row["method"]),
                             (7545, 1455 - 4*x, "srs"))
            self.assertEqual(row["error_type"], "false_pass" if b > g else "false_hold")
            correct, error, uncertain = (Decimal(row[k]) for k in ("correct", "error", "uncertain"))
            self.assertTrue(all(0 <= p <= 1 for p in (correct, error, uncertain)))
            self.assertLessEqual(abs(correct + error + uncertain - 1), Decimal("2e-18"))
            self.assertLessEqual(error, Decimal("0.025"))
            if q == 7545:
                self.assertEqual((correct, error, uncertain), (1, 0, 0))
            if x in (363, 364) and q in (500, 7500):
                self.assertGreater(uncertain, Decimal("0.99"))
            if (x, q) == (363, 1500):
                self.assertGreater(error, correct)
        self.assertFalse(expected)
        self.assertEqual(A["table"](), self.text)


if __name__ == "__main__":
    unittest.main()
