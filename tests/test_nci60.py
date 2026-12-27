"""H014 NCI-60 checks using the offline summaries and small synthetic panels."""
import itertools
import math
import runpy
import unittest
from decimal import Decimal
from pathlib import Path

HERE = Path(__file__).resolve().parents[1] / "propositions/H014-replicate-generalization/nci60"
C = runpy.run_path(str(HERE / "compute.py"))
A = runpy.run_path(str(HERE / "analyze.py"))


class SourceRules(unittest.TestCase):
    def test_missing_and_duplicate_grid_points(self):
        end = C["endpoint"]
        points = list(zip(map(Decimal, range(5)), map(Decimal, ["-2.5", "110", "11", "20", "30"])))
        grid, val = end(points[::-1], Decimal(4))
        self.assertEqual(grid, tuple(range(5)))
        self.assertEqual(val/C["SCALE"], 33.7)
        self.assertIsNone(end(points[1:], 4))
        self.assertIsNone(end(points[1:] + [points[1]], 4))
        self.assertIsNone(end(points[:4] + [(4, Decimal("NaN"))], 4))
        self.assertIsNone(end(points, 5))

    def test_matching_requires_all_points_and_distinct_ids(self):
        grid = (1, 2, 3, 4, 5)
        alternate = (1, 2, 3, 4.5, 5)
        cells = dict.fromkeys(range(10))
        values = {(1, grid): {"a": cells, "b": cells}, (2, grid): {"a": cells},
                  (2, alternate): {"b": cells}, (3, grid): {"24a": cells, "25b": cells},
                  (4, grid): {"a": cells, "b": cells}, (4, alternate): {"a": cells, "b": cells}}
        main, other, recent, _ = C["choices"](values)
        self.assertEqual([r[2] for r in main], [1, 4])
        self.assertEqual(main[1][3], grid)
        self.assertEqual(other, recent)
        self.assertEqual(other[0][2], 3)


class Scores(unittest.TestCase):
    def test_subset_sizes(self):
        for k, seen in itertools.product((4, 8), (False, True)):
            self.assertEqual(len(C["SUBSETS"][k, seen]), math.comb(9, k-int(seen)))

    def test_target_excluded_and_self_wins_ties(self):
        # Only target 0 varies. Excluding it makes every other cell equidistant.
        x = [[i * C["SCALE"], 0, 0, 0] for i in range(10)]
        values = C["losses"](x, x)
        for k in (4, 8):
            self.assertEqual(values[k, "1NN", True], 0)
            for m, size in (("1NN", 1), ("3NN", 3), ("mean", k)):
                loss = [((sum(train[:size])/size) - i)**2
                        for train in itertools.combinations(range(10), k) for i in range(10) if i not in train]
                self.assertAlmostEqual(values[k, m, False], math.fsum(loss)/len(loss)/4)

    def test_saved_results_and_distinct_contrasts(self):
        data = A["load"]()
        n, d, scores = data["main"]
        self.assertEqual((n, d), (51, 26))
        self.assertEqual(A["change"](scores), "+2.54%")
        self.assertEqual(A["change"](data["alternate"][2]), "-2.09%")
        self.assertEqual(A["change"](scores, 1), "-41.57%")
        self.assertEqual(A["winner"](scores, 0), "3NN")
        self.assertEqual(A["winner"](scores, 0.8), "1NN")
        self.assertAlmostEqual(A["risk"](scores, "3NN", .8), 517.968960, places=6)
        self.assertEqual(A["report"](), (HERE / "report.md").read_text(encoding="utf-8"))


if __name__ == "__main__":
    unittest.main()
