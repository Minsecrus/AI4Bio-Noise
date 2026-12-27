"""Check joint losses, out-of-fold calibration and uniform repeats on small or offline data."""
import itertools
import runpy
import unittest
from pathlib import Path
from statistics import fmean

try:
    import numpy as np
except ImportError:
    np = None

HERE = Path(__file__).resolve().parents[1] / "propositions/H014-replicate-generalization"
W = runpy.run_path(str(HERE / "weights.py"))
Risk = W["Risk"]


class WeightMath(unittest.TestCase):
    def test_matched_predictions_and_interior_minimum(self):
        # a=0, b=4, y=1 for all predictions
        r = Risk(1, 9, 2, 16)
        self.assertEqual(r.best(), .25)
        self.assertEqual(r.at(.25), 0)
        for w in (0, .1, .3, .8, 1):
            self.assertAlmostEqual(r.at(w), (4*w-1)**2)
        self.assertEqual(Risk(4, 1, 0, 1).best(), 1)
        self.assertEqual(Risk(1, 4, 0, 1).best(), 0)
        self.assertEqual(Risk(1, 1, 0, 0).best(), 0)

    def test_average_before_optimizing(self):
        c, m, f = W["mix"]((Risk(0, 4, 2, 4), Risk(1, 0, 2, 1)))
        self.assertEqual((c.best(), f.best()), (0, 1))
        self.assertEqual(m.best(), .5)
        self.assertAlmostEqual(m.at(.35), .2*c.at(.35)+.8*f.at(.35))

    def test_uniform_exposed_identity_with_shift_and_negative_covariance(self):
        x = [i*i for i in range(10)]
        y = [2-i*i/4 for i in range(10)]
        v = sum((i-fmean(x))**2 for i in x)/9
        t = sum((i-fmean(x))*(j-fmean(y)) for i,j in zip(x,y))/9
        for size in (4, 8):
            loss = []
            for s in itertools.combinations(range(10), size):
                m = fmean(x[i] for i in s)
                loss.extend((x[i]-y[i])**2 - (m-y[i])**2 for i in s)
            self.assertAlmostEqual(fmean(loss), (size-1)/size*(v-2*t))


class WeightFolds(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.base = W["load_base"]()
        cls.text = (HERE / "results/prediction_gaps.csv").read_text(encoding="utf8")
        cls.units = W["read"](cls.base, cls.text)
        cls.runs = {p:list(W["folds"](cls.units, p)) for p in W["PANELS"]}

    def test_incomplete_or_incompatible_columns(self):
        with self.assertRaises(ValueError):
            W["read"](self.base, self.text.splitlines()[0])
        with self.assertRaises(ValueError):
            W["read"](self.base, self.text.replace("elife,,1,1,", "elife,,1,1,99999", 1))
        with self.assertRaises(ValueError):
            W["read"](self.base, self.text + self.text.splitlines()[1]+"\n")

    def test_test_scores_do_not_choose_their_own_weight(self):
        for panel, rows in self.runs.items():
            first = rows[0]
            key = panel, "", first.unit
            edited = dict(self.units)
            edited[key] = first.groups, (Risk(0, 10, 4, 10),)*3
            changed = next(W["folds"](edited, panel))
            self.assertEqual(first.weights, changed.weights)
            self.assertEqual(first.choices, changed.choices)
            self.assertNotEqual(first.scores, changed.scores)

    def test_membership_and_direction(self):
        for panel, (groups, worse, shift) in {
                "prism": (93,8,.01500709), "nci": (5,3,.01589943),
                "gdsc": (71,58,.02301768), "prism_mfi": (93,8,.01552600)}.items():
            rows = self.runs[panel]
            self.assertEqual(sum(f.groups for f in rows), groups)
            _, _, change, count = W["change"](rows, 0)
            self.assertEqual(count, worse)
            self.assertAlmostEqual(change, shift)
            self.assertLess(W["change"](rows, 2)[2], 0)
            self.assertTrue(all(f.weights[0]<f.weights[1] for f in rows))
            _, (x,y) = W["summary"](rows)
            if panel.startswith("prism"):
                self.assertEqual(x, y)
                self.assertTrue(all(f.calibration + f.groups <= 93 for f in rows))
            else:
                self.assertGreater(y, x)
                self.assertTrue(all(f.calibration == groups-1 for f in rows))
        self.assertEqual([(f.unit, f.groups, f.calibration) for f in self.runs["prism"]],
                         [(f.unit, f.groups, f.calibration) for f in self.runs["prism_mfi"]])

    def test_mixture_tie_uses_absolute_losses(self):
        for rows in self.runs.values():
            p = W["crossing"](rows)
            a, b, *_ = W["change"](rows, 0)
            c, d, *_ = W["change"](rows, 2)
            self.assertAlmostEqual((1-p)*a+p*c, (1-p)*b+p*d)

    def test_rebuild_and_centered_moments(self):
        moments = W["check_moments"](self.units)
        self.assertEqual(W["report"](self.runs, moments), (HERE/"results/weights.md").read_text(encoding="utf8"))
        self.assertEqual(W["csv_folds"](self.runs), (HERE/"results/weight_folds.csv").read_text(encoding="utf8"))


@unittest.skipIf(np is None, "Optional source computation uses NumPy")
class JointEnumeration(unittest.TestCase):
    def test_integer_distances_and_paired_predictions(self):
        c = runpy.run_path(str(HERE/"weight_compute.py"))
        x = np.random.default_rng(124).integers(-4, 6, (1, 2, 5, 10))
        x[0, :, :2] = np.arange(10)
        expected = [[], []]
        for b in range(2):
            for d, i in itertools.product(range(5), range(10)):
                y = x[0, 1-b, d, i]
                dist = [sum((x[0,b,j,i]-x[0,b,j,h])**2 for j in range(5) if j != d) for h in range(10)]
                for subset in itertools.combinations(range(10), 8):
                    m = fmean(x[0,b,d,h] for h in subset)
                    z = x[0,b,d,min(subset, key=dist.__getitem__)]
                    expected[int(i in subset)].append([(z-m)**2,(m-y)**2,(z-y)**2,((m+z)/2-y)**2])
        np.testing.assert_allclose(c["scores"](x, 1), [np.mean(a, axis=0) for a in expected], atol=1e-12)


if __name__ == "__main__":
    unittest.main()
