"""Post-hoc NCI partitions: conditional expectations, sampled groups and signed contrasts."""
import runpy
import unittest
from pathlib import Path

HERE = Path(__file__).resolve().parents[1] / "propositions/H014-replicate-generalization/nci60"
P = runpy.run_path(str(HERE / "partitions.py"))

try:
    import numpy as np
except ImportError:
    np = None


class PartitionSummary(unittest.TestCase):
    def setUp(self):
        self.tables = {name: P["read"](name) for name in P["FILES"]}

    def test_mixture_is_group_conditional(self):
        target, fixed, stats, wins = P["decode"](self.tables)
        self.assertEqual(len(fixed), 51)
        self.assertAlmostEqual(target["mixed_1NN"], 456.50059669268)
        self.assertEqual(stats["heldout_1NN-over-mean"]["negative"], 2745)
        self.assertEqual(wins["3NN", "1NN"], 9996)
        self.assertEqual(P["report"](self.tables), P["read"]("partitions.md"))

    def test_inconsistent_marginal_rejected(self):
        name = "partition_exact.csv"
        self.tables[name] = self.tables[name].replace("random,693.", "random,697.")
        with self.assertRaisesRegex(ValueError, "marginal"):
            P["decode"](self.tables)

    def test_bad_counts_rejected(self):
        name = "partition_winners.csv"
        self.tables[name] = self.tables[name].replace("3NN,1NN,9996", "3NN,1NN,9997")
        with self.assertRaisesRegex(ValueError, "winner matrix"):
            P["decode"](self.tables)


@unittest.skipIf(np is None, "Optional raw-data backend needs NumPy")
class PartitionExpectation(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.b = runpy.run_path(str(HERE / "partition_compute.py"))
        # Ties and exact profile duplicates test the ID-based stable ordering.
        cls.x = np.random.default_rng(51).integers(-1, 3, (2, 11, 4), dtype=np.int64)
        cls.x[:, 1] = cls.x[:, 0]

    def test_all_eleven_omissions_against_combinatorial_expectation(self):
        perm = np.array([np.roll(np.arange(11), k) for k in range(11)])
        actual = self.b["simulate"](self.x, perm, 1)
        np.testing.assert_allclose(actual.mean(axis=0), self.b["exact"](self.x, 1), atol=1e-12)
        nci = self.b["NCI"]
        for order, result in zip(perm, actual):
            x, y = self.x[:, sorted(order[:-1])].tolist()
            a, b = nci["losses"](x, y), nci["losses"](y, x)
            for arm in (0, 1):
                for j, m in enumerate(P["MODELS"]):
                    key = (8, m, bool(arm))
                    expected = (a[key] + b[key])*nci["SCALE"]**2/2
                    self.assertAlmostEqual(result[arm, j], expected, places=12)

    def test_repeated_cell_rejected(self):
        with self.assertRaisesRegex(ValueError, "permutations"):
            self.b["simulate"](self.x, np.zeros((1, 11), dtype=int), 1)


if __name__ == "__main__":
    unittest.main()
