"""Exact allocation checks and held-out target isolation for the H014 addendum."""
import runpy
import unittest
from fractions import Fraction as F
from itertools import combinations, product, permutations
from pathlib import Path
from statistics import fmean

HERE = Path(__file__).resolve().parents[1] / "propositions/H014-replicate-generalization"
H = runpy.run_path(str(HERE / "heterogeneity/analyze.py"))


class Bounds(unittest.TestCase):
    def test_fractional_budget_and_common_allocations(self):
        rows = [((1, 2, 0), (s, 0, w)) for s, w in [(1, 7), (-2, 1), (8, 4), (2, 0), (3, 2), (-5, 7)]]
        weights = list(permutations((1, F(1, 2), 0)))
        reference = []
        for a, b in product(weights, repeat=2):
            reference.append(tuple(sum(c[i] + q*d[i] for (c, d), q in zip(rows, a+b)) for i in range(3)))
        for rev, choose in ((False, min), (True, max)):
            curve = H["frontier"](rows, 3, (0, 1), rev)
            actual = H["interpolate"](curve, F(1, 2))
            self.assertEqual(actual, choose(reference, key=lambda v: v[0]-v[1]))

    def test_all_zero_components(self):
        self.assertEqual(H["roots"]([1, -1, 0, 0, 0, 2, 0]),
                         [(F(1, 12), F(1, 12)), (F(1, 3), F(2, 3)), (1, 1)])
        self.assertEqual(H["roots"]([-1, -2]), [])
        self.assertEqual(H["roots"]([0, 1, 0]), [(0, 0), (1, 1)])

    def test_eight_label_nearest_neighbor_frontiers(self):
        _, cells, drugs = H["H"]["panel"]()
        rows = H["aggregate"](H["queries"](cells, drugs), 8, cells, drugs)
        for size, expected in [(260, (0.084132916094, 0.952382448459)), (10, (0.177997843203, 0.880285220290))]:
            for rev, value in zip((False, True), expected):
                curve = H["frontier"](rows, size, (0, 1), rev)
                zeros = H["roots"](H["margins"](curve, (0, 1)))
                self.assertEqual(len(zeros), 1)
                self.assertAlmostEqual(zeros[0][0], value, places=11)
                self.assertEqual(H["interpolate"](curve, zeros[0][0])[0],
                                 H["interpolate"](curve, zeros[0][0])[1])


class Shared(unittest.TestCase):
    def test_selection_excludes_target_and_both_test_batches(self):
        data, cells, drugs = H["H"]["panel"]()
        target = drugs[0]
        scores, picked = H["shared_scores"](data, cells, drugs, 1, target, 8)
        altered = {key: v if key[0] == 1 and key[2] != target else -10*v for key, v in data.items()}
        other, chosen = H["shared_scores"](altered, cells, drugs, 1, target, 8)
        self.assertEqual(picked, chosen)
        self.assertEqual(len(scores), 45)
        self.assertNotEqual(scores, other)

    def test_uniform_shared_mean_equals_per_query_mixture(self):
        data, cells, drugs = H["H"]["panel"]()
        scores, chosen = H["shared_scores"](data, cells, drugs, 1, drugs[0], 4)
        self.assertEqual(len(scores), len(list(combinations(cells, 4))))
        self.assertTrue(all(len(s) == 4 for s in chosen.values()))
        qs = H["queries"](cells, drugs)
        for model, value in zip(H["MODELS"], H["average"](scores.values())):
            expected = fmean(qs[4, drugs[0], c, model, 1][2] for c in cells) / H["SCALE"]
            self.assertAlmostEqual(value, expected, places=12)


if __name__ == "__main__":
    unittest.main()
