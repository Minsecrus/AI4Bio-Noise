"""Finite audit queues, observed-information ranking and joint accounting in H016."""
import itertools
from pathlib import Path
import runpy
import unittest

try:
    import numpy as np
except ImportError:
    np = None

H = Path(__file__).resolve().parents[1]/"propositions/H016-audit-budget"
A = runpy.run_path(str(H/"analyze.py"))


class SummaryTests(unittest.TestCase):
    def test_replay_and_winners(self):
        results = A["analyze"](A["load"]())
        for name, rows in results.items():
            self.assertEqual(A["render"](rows), (H/f"results/{name}.csv").read_text(encoding="utf-8"))
        for row in results["winners"]:
            self.assertEqual(row["most_saved"], "disagreement")
            if row["scenario"] == "uniform":
                self.assertEqual(row["most_found"], "distance")
                self.assertEqual((row["orders_found"], row["orders_saved"]), (6, 6))
        main = {r["method"]: r for r in results["summary"][:4]}
        self.assertAlmostEqual(main["random"]["break_even"], 1/9)
        self.assertAlmostEqual(main["distance"]["hits"], 76.042658730159)
        self.assertAlmostEqual(main["disagreement"]["gain"], .001445551881, places=11)
        self.assertLess(main["disagreement"]["net_fixed_at_17"], 0)
        self.assertGreater(main["disagreement"]["gain_at_17"], 0)
        self.assertLess(main["disagreement"]["gain_at_20"], 0)
        self.assertGreater(main["distance"]["gain_at_20"], 0)

    def test_invalid_batches(self):
        for col, value in [("hits", 242), ("before", 1), ("false_cost", 0),
                           ("full_groups", 0), ("batches", 252), ("worse", 30)]:
            rows = A["load"]()
            rows[0][col] = str(value)
            with self.assertRaises(ValueError, msg=col):
                A["validate"](rows)
        with self.assertRaises(ValueError):
            A["validate"](A["load"]()[1:])

    def test_ties_and_limits(self):
        self.assertEqual(A["best"]({"a": 1, "b": 1+1e-12}), "tie")
        self.assertEqual(A["intersection"](1, 0), "")
        self.assertEqual(A["intersection"](2, 1), "")
        self.assertEqual(A["intersection"](-.4, -1), .4)
        self.assertAlmostEqual(A["intersection"](1, 2, .5, .5), 1/3)


@unittest.skipIf(np is None, "NumPy needed for source checks")
class QueueTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.c = runpy.run_path(str(H/"compute.py"))

    def test_balanced_assignments(self):
        blocks, offset, priority = self.c["design"](22, 30)
        self.assertEqual(blocks.shape, (10, 3))
        np.testing.assert_array_equal(np.sort(blocks.ravel()), np.arange(30))
        np.testing.assert_array_equal(np.sort(priority), np.arange(30))
        for i in range(10):
            pools = self.c["POOLS"][i]
            alternatives = self.c["OTHERS"][i]
            seen = set()
            for index in (offset[i]+np.arange(252)) % 252:
                j, k = divmod(index, 7)
                seen.add((tuple(pools[j]), alternatives[j, k]))
            self.assertEqual(seen, {(pool, t) for pool in itertools.combinations(range(10), 8)
                                    if i in pool for t in pool if t != i})

    def test_visible_link_and_signed_gain(self):
        # Corruption can reduce an observed score, removing a case from the audit.
        orig = np.array([9., 6., 6., 7.])
        alt = np.array([0., 8., 1., 0.])
        priority = np.array([3, 2, 0, 1])
        ids = np.array([0, 1])
        args = ((orig,)*3, (alt,)*3, np.array([3., -2., 0., 0.]),
                np.array([6., 5., 4., 3.]), ids, priority)
        damage, totals = self.c["audit"](*args, k=2)
        self.assertEqual(damage, 1)
        np.testing.assert_allclose(totals[0], [1, .5, 1.5, 1., 3.5])
        np.testing.assert_allclose(totals[1:], [[1, 1, 0, 2, 3]]*3)
        self.assertEqual(set(self.c["select"](orig, 3, priority)), {0, 2, 3})

    def test_outcome_not_used_to_rank(self):
        rng = np.random.default_rng(21)
        z = rng.normal(size=(1, 3, 4, 10))
        w = np.full((40, 1), .31)
        idx = rng.integers(0, 252, size=40)
        def run():
            base = self.c["potentials"](z, w, w/2, (0, 1, 2))
            return self.c["queue"](base, idx)
        a = run()
        z[:, 2] += 40
        b = run()
        for j in (0, 1):
            np.testing.assert_array_equal(a[j], b[j])
        self.assertFalse(np.allclose(a[2], b[2]))
        z[:, 1, 0] -= 90
        c = run()
        for j in (0, 1):
            np.testing.assert_array_equal(np.array(b[j])[:, :10], np.array(c[j])[:, :10])

    def test_exact_cost_of_misrepair(self):
        z = np.zeros((1, 3, 2, 10))
        z[0, 0, 0, 0] = 8.
        z[0, 2, 0, 0] = .75
        w = np.full((20, 1), .25)
        base = self.c["potentials"](z, w, w, (0, 1, 2))
        # The true label is eight. Using a zero instead happens to predict y exactly.
        np.testing.assert_allclose(base["clean"][0], 4)
        np.testing.assert_allclose(base["false_cost"][0], -4)
        self.assertEqual(self.c["queue"](base, np.zeros(20, dtype=int))[2][0], -4)


if __name__ == "__main__":
    unittest.main()
