"""Exercise H014 routing on synthetic outcomes, then check the saved fold tables."""
import itertools
import math
import runpy
import unittest
from pathlib import Path
from statistics import fmean

try:
    import numpy as np
except ImportError:
    np = None


H = Path(__file__).resolve().parents[1]/"propositions/H014-replicate-generalization"
R = runpy.run_path(str(H/"routing.py"))
Risk = R["W"]["Risk"]


class TaskWeights(unittest.TestCase):
    def test_pointer_errors_against_all_wrong_destinations(self):
        x = [8, 6, 1, 2, 9, 7, 3, 5]
        y = [2, 3, 0, 8, 4, 9, 7, 2]
        m = fmean(x)
        r = Risk(fmean((m-z)**2 for z in y), fmean((a-b)**2 for a,b in zip(x,y)), 0,
                 fmean((a-m)**2 for a in x))
        for e in (0., .1, .6, 7/8, 1.):
            for w in (.1, .5, 1.):
                correct = fmean((m+w*(a-m)-b)**2 for a,b in zip(x, y))
                wrong = fmean((m+w*(a-m)-b)**2 for i,a in enumerate(x)
                              for j,b in enumerate(y) if i!=j)
                self.assertAlmostEqual(R["linked_loss"](r, e).at(w), (1-e)*correct+e*wrong)

    def test_weight_is_not_average_and_test_can_reverse(self):
        loss0, loss1 = Risk(0, 4, 9, 4), Risk(1, 0, 9, 1)
        train = (loss0, loss1)
        c, a, b = R["decisions"](train, .5)
        self.assertEqual((c, a, b), (.2, 0., 1.))
        f = R["Split"]("A", 1, 4, train, train)
        yes, no = [R["fold_result"](s, .5) for s in (f, f._replace(test=train[::-1]))]
        for key in ("w_shared", "w_new", "w_repeat"):
            self.assertEqual(yes[key], no[key])
        self.assertLess(yes["separate"], yes["shared"])
        self.assertGreater(no["separate"], no["shared"])
        self.assertEqual(R["choose"](train, (.5, .5), True), c)
        self.assertIsNone(R["choose"]([loss0, loss1._replace(three=0)], (0, 1), True))

    def test_known_noise_and_interior_threshold(self):
        # Squared errors of w and 1-w, with equally probable classes.
        train = (Risk(0, 1, 4, 1), Risk(1, 0, 4, 1))
        for e in (0., .1, .25, .4, .5):
            c, a, b = R["decisions"](train, .5, e)
            self.assertAlmostEqual(a, e)
            self.assertAlmostEqual(b, 1-e)
            self.assertEqual(c, .5)
            self.assertAlmostEqual(R["risk"](train, .5, (a, b), e, e), e*(1-e))
            self.assertAlmostEqual(R["risk"](train, .5, (0, 1), e, e), e)
        self.assertEqual(R["tie"](.25, 1, .5), .25)
        self.assertIsNone(R["tie"](.25, 0, .5))
        self.assertIsNone(R["tie"](.25, .2, .5))
        with self.assertRaises(ValueError):
            R["decisions"](train, 1.01)


class PanelChecks(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.units = R["load"]()
        cls.text = R["cross_table"]()
        cls.splits = {p: R["splits_for"](cls.units, p) for p in R["W"]["PANELS"]}

    def test_replicates_earlier_weights(self):
        for panel, splits in self.splits.items():
            old = list(R["W"]["folds"](self.units, panel))
            for s, o in zip(splits, old, strict=True):
                shared, a, b = R["decisions"](s.train, .8)
                for found, want in zip((a, shared, b), o.weights):
                    self.assertAlmostEqual(found, want, places=12)
            for p in R["SHARES"]:
                rows, out, noise = R["calculate"](splits, p)
                self.assertAlmostEqual(noise[0]["adjusted"], out["separate"])
                self.assertAlmostEqual(noise[-1]["adjusted"], out["shared"])
                for key, x, y in [("tie_symmetric",1,1), ("tie_fp_only",1,0), ("tie_fn_only",0,1)]:
                    e = out[key]
                    if e is not None:
                        direct = math.fsum(s.groups*R["risk"](s.test, p, (r["w_new"], r["w_repeat"]), x*e, y*e)
                                           for s, r in zip(splits, rows))/out["groups"]
                        self.assertAlmostEqual(direct, out["shared"], places=10)

    def test_units_and_profile_contrasts(self):
        with self.assertRaises(ValueError):
            R["cross_units"](self.units, self.text + self.text.splitlines()[1]+"\n")
        with self.assertRaises(ValueError):
            R["cross_units"](self.units, "\n".join(self.text.splitlines()[:-1]))
        details, summaries = R["cross_analysis"](self.units, self.text)
        self.assertEqual((len(details), len(summaries)), (108, 12))
        ref, cross, direct = [r for r in summaries if r["panel"]=="prism" and r["repeat_share"]==.5]
        self.assertEqual((cross["first"],cross["trials"],cross["recovered"],cross["repeat_trials"]),
                         (43619,145080,1777639,5222880))
        self.assertAlmostEqual(ref["reduction"], .006356857289)
        self.assertAlmostEqual(cross["reduction"], .000335906914)
        self.assertEqual((ref["wins"], cross["wins"], direct["wins"]), (8, 5, 6))
        self.assertAlmostEqual(direct["w_repeat"], ref["w_repeat"])
        self.assertAlmostEqual(direct["w_new"], cross["w_new"])
        for r in R["contrasts"](details):
            if r["policy"] == "shared" and r["mode"] == "cross":
                self.assertEqual(r["reduction"], 0.)
        R["run"](check=True)

    def test_pointer_break_even(self):
        rows = R["link_sensitivity"](self.units, self.text)
        first = rows[0]
        self.assertAlmostEqual(first["tie_fixed"], .364276238349)
        self.assertAlmostEqual(first["tie_adjusted"], .508062003578)
        for r in rows:
            for field, threshold in [("repeat_fixed","tie_fixed"), ("repeat_adjusted","tie_adjusted")]:
                self.assertEqual(r[field] < r["repeat_feature"], r["error"] < r[threshold])


@unittest.skipIf(np is None, "Source verification uses NumPy")
class CrossEnumeration(unittest.TestCase):
    def test_six_orders_against_direct_python_with_ties(self):
        # Small integers create distance ties. Candidate ID is the secondary key.
        data = np.random.default_rng(14).integers(-2, 3, (3, 3, 10)).astype(float)
        found = runpy.run_path(str(H/"prism/cross_route_compute.py"))["block"](data)
        trials = [[], []]
        first = retrieved = 0
        for a, b, t in itertools.permutations(range(3)):
            for j, i in itertools.product(range(3), range(10)):
                d = [sum((data[a,k,h]-data[b,k,i])**2 for k in range(3) if k!=j) for h in range(10)]
                first += d.index(min(d)) == i
                for sub in itertools.combinations(range(10), 8):
                    ranked = sorted(sub, key=d.__getitem__)
                    retrieved += ranked[0] == i
                    y = data[t,j,i]
                    m = fmean(data[a,j,h] for h in sub)
                    z = data[a,j,ranked[0]]
                    three = fmean(data[a,j,h] for h in ranked[:3])
                    own = data[a,j,i]
                    trials[int(i in sub)].append([(m-y)**2,(z-y)**2,(three-y)**2,(m-z)**2,
                                                  (own-y)**2,(m-own)**2])
        x, y = [np.mean(t, axis=0) for t in trials]
        np.testing.assert_allclose(found, [first, retrieved, *x[:4], *y], rtol=1e-12)


if __name__ == "__main__":
    unittest.main()
