"""Check the H026 exploratory block comparison independently of the raw archives."""
import importlib.util
from itertools import combinations, product
from pathlib import Path
import runpy
import unittest

HERE = Path(__file__).resolve().parents[1] / "propositions/H026-training-labels/ordering/blocks"
BLOCKS = runpy.run_path(str(HERE / "analyze.py"))


class BlockTests(unittest.TestCase):
    def test_complete_pairing_and_rank(self):
        read = BLOCKS["PARENT"]["read"]
        cells = read("blocks/costs.csv")
        results = BLOCKS["summarize"](cells)
        self.assertEqual(len(results), 8)
        for row in results:
            self.assertEqual(row["permutations"], 30240)
            if row["method"] == "PCP":
                self.assertEqual((row["rank"], row["tied"]), (1, 1))
                self.assertLess(float(row["observed"]), float(row["best_other"]))
            else:
                self.assertGreater(row["rank"], 1)
        with self.assertRaises(ValueError):
            BLOCKS["summarize"](cells[1:] + cells[-1:])

    @unittest.skipUnless(importlib.util.find_spec("numpy"), "dynamic programming needs NumPy")
    def test_shared_strict_subsequence_against_enumeration(self):
        import numpy as np
        ref = np.array([[3., 1., 0., 7., 8.], [8., 1., 2., 1., 0.]])
        a = np.array([[1., 1., 8.], [1., 0., 7.]])
        b = np.array([[1., 1., 0.], [1., 2., 1.]])
        for power in (1, 2):
            costs, used = BLOCKS["pairing_costs"](a, b, ref, power)
            for i, j in product(range(2), repeat=2):
                obs = np.array([a[i], b[j]])
                optimum = min((abs(obs - ref[:, idx]) ** power).sum()
                              for idx in combinations(range(5), 3))
                self.assertEqual(costs[i, j], optimum)
            self.assertEqual(used, {1, 2, 3, 4})


if __name__ == "__main__":
    unittest.main()
