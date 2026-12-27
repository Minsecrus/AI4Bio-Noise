"""NCI-60 cross-fitted weights. The source-data backend is optional."""
import runpy
import unittest
from itertools import combinations
from pathlib import Path
from statistics import fmean

HERE = Path(__file__).resolve().parents[1] / "propositions/H014-replicate-generalization/nci60"
W = runpy.run_path(str(HERE / "weight_partitions.py"))

try:
    import numpy as np
except ImportError:
    np = None


class WeightPartitions(unittest.TestCase):
    def test_joint_gaps_match_every_subset(self):
        own, others = 9, [-1, 10, 3, 3, -5, 2, 9, 7, -4]
        clean = list(combinations(others, 8))
        seen = [(own, *s) for s in combinations(others, 7)]
        got = W["gaps"](*others[:2], own, sum(others), sum(x*x for x in others),
                        fmean(fmean(s)**2 for s in seen))
        for result, subsets in zip(got, (clean, seen)):
            self.assertAlmostEqual(result, fmean((s[0]-fmean(s))**2 for s in subsets), places=12)

    def test_offline_checks(self):
        text = (HERE/"weight_partitions.csv").read_text(encoding="utf8")
        self.assertEqual(W["report"](text), (HERE/"weight_partitions.md").read_text(encoding="utf8"))
        with self.assertRaises(ValueError):
            W["report"](text.replace(",139,0,9861", ",140,0,9861"))

    @unittest.skipIf(np is None, "Optional source-data backend needs NumPy")
    def test_test_group_cannot_change_its_weight(self):
        base = np.tile(np.array([[0., 2., 1., 1.], [0., 1., 2., 1.]]), (1, 5, 1, 1))
        before = W["crossfit"](base)
        base[0, 0] = [[0., 1., 2., 1.], [0., 1., 1., 0.]]
        after = W["crossfit"](base)
        for key in ("w_heldout", "w_mixed", "w_exposed"):
            self.assertEqual(before[key][0, 0], after[key][0, 0])
        self.assertAlmostEqual(after["w_mixed"][0, 0], .8)
        self.assertAlmostEqual(after["w_heldout"][0, 1], .25)
        self.assertNotEqual(before["heldout_using_heldout"][0, 0], after["heldout_using_heldout"][0, 0])


if __name__ == "__main__":
    unittest.main()
