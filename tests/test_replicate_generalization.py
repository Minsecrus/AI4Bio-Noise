"""Finite-panel arithmetic and offline regressions for H014. No workbooks required."""
import runpy
import unittest
from itertools import combinations
from pathlib import Path
from statistics import fmean

HERE = Path(__file__).resolve().parents[1] / "propositions/H014-replicate-generalization"
H = runpy.run_path(str(HERE / "analyze.py"))
S = runpy.run_path(str(HERE / "selection.py"))
R = runpy.run_path(str(HERE / "ranking.py"))


class FinitePanel(unittest.TestCase):
    def test_rank_compression_against_direct_subsets(self):
        labels, y, z = [2, 3, 0, -1, 2, 5], 1.5, -.5
        for rank in (0, 1, 5):
            for model, m in (("1NN", 1), ("3NN", 3), ("mean", 4)):
                by_arm = {True: [], False: []}
                for subset in combinations(range(len(labels)), 4):
                    prediction = fmean(labels[i] for i in subset[:m])
                    loss = ((prediction-y)**2 + (prediction-z)**2)/2
                    self.assertAlmostEqual(loss, (prediction-(y+z)/2)**2 + (y-z)**2/4)
                    by_arm[rank in subset].append(loss)
                a, b, c = H["errors"](labels, y, z, 4, model, rank)
                self.assertAlmostEqual(a, fmean(by_arm[False]))
                self.assertAlmostEqual(b, fmean(by_arm[True]))
                self.assertAlmostEqual(c, fmean(by_arm[True]+by_arm[False]))

    def test_distances_exclude_entire_target_column_and_test_batch(self):
        cells = ["A", "B", "C"]
        drugs = ["X", "Y"]
        data = {(1, cell, "Y"): y for cell, y in zip(cells, (3, 20, 1))}
        expected = ["A", "C", "B"]
        self.assertEqual(H["neighbors"](data, cells, drugs, 1, "A", "X"), expected)
        for cell, x in zip(cells, (0, 0, 1000)):
            data[1, cell, "X"] = x
            data[2, cell, "Y"] = x
        self.assertEqual(H["neighbors"](data, cells, drugs, 1, "A", "X"), expected)

    def test_crossings_and_partition(self):
        a, b = dict(clean=9, seen=1), dict(clean=6, seen=4)
        self.assertAlmostEqual(H["crossing"](a, b), .5)
        self.assertIsNone(H["crossing"](a, a))
        self.assertIsNone(H["crossing"](a, dict(clean=12, seen=2)))
        total, fixed, prob, lo, hi = H["partition"](a, b, .4, .8)
        self.assertAlmostEqual(total, fixed + prob)
        self.assertAlmostEqual(fixed, -.6)
        self.assertAlmostEqual(prob, 2.)
        self.assertAlmostEqual(lo, .8)
        self.assertAlmostEqual(hi, 3.2)

    def test_uniform_rank_control_against_all_without_replacement_samples(self):
        own, others = 2.3, [-.2, .5, -.4, .9, 1.6, .13, -.9, .05, 2]
        def exact(m):
            return (fmean(fmean(v)**2 for v in combinations(others, m)),
                    fmean(fmean((*v, own))**2 for v in combinations(others, m-1)))
        losses = {("mean", k): exact(k) for k in (4, 8)}
        losses["1NN", 8] = (None, own**2)
        result = R["shuffled"](losses)
        for m in (1, 3):
            for a, b in zip(result[f"{m}NN"], exact(m)):
                self.assertAlmostEqual(a, b)
        losses["mean", 8] = (losses["mean", 8][0], 999)
        with self.assertRaises(ValueError):
            R["shuffled"](losses)

    def test_model_switch_ignores_intersection_above_best(self):
        candidates = {"left": (0, 1), "middle": (.2, .2), "right": (1, 0), "worse": (1, 1)}
        self.assertEqual(S["winners"](candidates),
                         [(0, .2, "left"), (.2, .8, "middle"), (.8, 1, "right")])
        self.assertEqual(S["winners"]({"a": (0, 1), "b": (1, 1)}), [(0, 1, "a")])


class PanelRegressions(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.panel = H["panel"]()
        cls.scores = H["evaluate"](*cls.panel)

    def test_true_panel_and_conditional_variances(self):
        self.assertEqual(tuple(map(len, self.panel)), (780, 10, 26))
        main = H["summary"](self.scores["3NN", 8])
        one = H["summary"](self.scores["1NN", 8])
        self.assertAlmostEqual(main["clean"], .01318220622, places=10)
        self.assertAlmostEqual(main["optimism"], .00377710193, places=10)
        self.assertAlmostEqual(one["seen"], 4*main["spread"])
        self.assertAlmostEqual(H["crossing"](one, main), .57362829, places=8)
        groups = H["strata"](self.scores, (1, 2))
        self.assertEqual(len(groups), 260)
        self.assertEqual(sum(v[0] > 0 for v in groups), 200)
        self.assertEqual(sum(v[3] > 0 and v[4] < 0 for v in groups), 73)

    def test_three_way_rotation_no_shared_batch(self):
        ranking = H["cross_profiles"](*self.panel)
        self.assertEqual(len(ranking), 6*260*3)
        self.assertTrue(all(len(set(r[1:4])) == 3 for r in ranking))
        self.assertEqual(sum(r[0] == "1NN" and r[6] == 1 for r in ranking), 1447)
        for i in (7, 8, 9):
            mean = fmean(row[i] for row in ranking if row[0] == "mean")
            self.assertAlmostEqual(mean, fmean(row[i-4] for row in self.scores["mean", 8]))

    def test_transfer_uses_only_source_to_choose(self):
        source = S["source"]()
        self.assertEqual(S["choose"](source, 4), ("3NN", "3NN"))
        choices = S["choose"](source, 8)
        self.assertEqual(choices, ("mean", "1NN"))
        g = S["G"]
        data, _ = g["load"]()
        groups = [g["values"](data, "ln", subset=[i]) for i in g["blocks"]("H014")]
        transfer = S["compare"](groups, choices, 8)
        self.assertEqual(transfer[3:], (71, 0))
        self.assertAlmostEqual(transfer[2], .2089, places=4)
        self.assertLess(S["compare"](groups, choices, 8, "seen")[2], 0)
        full = g["values"](data, "ln", "all")
        self.assertLess(g["contrast"](full)[0], g["contrast"](full)[1])
        self.assertFalse(g["reversal"](g["values"](data, "ln")))


if __name__ == "__main__":
    unittest.main()
