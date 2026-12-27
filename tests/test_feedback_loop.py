"""Trajectory, target separation and paired-control checks for H017."""
from pathlib import Path
import runpy
import unittest

try:
    import numpy as np
except ImportError:
    np = None

H = Path(__file__).resolve().parents[1]/"propositions/H017-feedback-loop"
A = runpy.run_path(str(H/"analyze.py"))


class ReplayTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.data = A["load"]()
        cls.out = A["analyze"](cls.data)

    def test_offline_outputs_and_direction(self):
        for name, rows in self.out.items():
            self.assertEqual(A["render"](rows), (H/f"results/{name}.csv").read_text(encoding="utf-8"))
        main = {r["scenario"]: r for r in self.out["summary"] if r["panel"] == "prism" and r["seed"] == 1701}
        r = main["gap50"]
        self.assertEqual((r["longest"], r["start"], r["end"]), (8, 3, 10))
        self.assertEqual((r["first_three"], r["net_pass"], main["frozen50"]["longest"]), (0, 0, 1))
        self.assertEqual((r["reviewed"], r["found"], r["fixed"], r["broken"]), (90720, 10764, 6144, 39905))
        self.assertAlmostEqual(r["wrong_rate"], 124709/909480, places=12)
        self.assertAlmostEqual(r["current"], .284681710451, places=11)
        self.assertAlmostEqual(r["old"], .405434708936, places=11)
        self.assertAlmostEqual(r["third"], .526919874800, places=11)
        self.assertLess(r["change_old"], 0)
        self.assertGreater(r["change_third"], 0)
        self.assertEqual(main["gap0"]["broken"], 0)
        self.assertEqual(main["random50"]["found"], main["random0"]["found"])
        self.assertLess(main["random100"]["change_third"], 0)
        self.assertGreater(main["random100"]["change_wrong_rate"], 0)

    def test_feedback_and_weight_sensitivity(self):
        pairs = [r for r in self.out["feedback"] if r["rate"] == 50]
        self.assertEqual(pairs[0]["shared"], 87299)
        self.assertAlmostEqual(pairs[0]["old_vs_frozen"], .000145031954, places=11)
        self.assertEqual([r["worse"] for r in pairs], [1, 1, 1, 0, 1, 1])
        for r in pairs:
            self.assertAlmostEqual(sum(r[k] for k in ("both", "dynamic", "frozen")), r["old_vs_frozen"], places=10)
        by = {r["subset"]: r for r in self.out["sensitivity"] if r["panel"] == "prism" and r["seed"] == 1701}
        self.assertGreater(by["equal_plates"]["old_vs_start"], 0)
        self.assertTrue(all(r["old_vs_frozen"] > 0 for k, r in by.items() if k.startswith("omit_")))

    def test_broken_ledger_and_moments(self):
        for name, field, bad in [("steps", "wrong", "5"), ("steps", "edit_gain", "1"),
                                 ("steps", "swapped", "1"), ("steps", "found", "50"),
                                 ("baseline", "n", "1000"), ("heldout", "old_c", "99"),
                                 ("overlap", "shared", "0"), ("overlap", "both_b", "1")]:
            rows = self.data[name]
            data = dict(self.data)
            data[name] = [{**rows[0], field: bad}, *rows[1:]]
            with self.assertRaises(ValueError, msg=field):
                A["analyze"](data)
        with self.assertRaises(ValueError):
            A["moment"](1, 2, 1)
        self.assertEqual([A["moment"](1, b, 4) for b in (-1, .5, 2)], [0, .5, 1])
        self.assertEqual(A["moment"](0, 0, 1), 0)

    def test_tolerance_only_allows_flat_holdout(self):
        a = dict(current=1., wrong_rate=.1, old=1.)
        b = dict(current=.9, wrong_rate=.2, old=1.-1e-12)
        self.assertTrue(A["qualifies"](a, b))
        for field, x in [("current", 1.-1e-12), ("wrong_rate", .1), ("old", .99)]:
            self.assertFalse(A["qualifies"](a, {**b, field: x}))


@unittest.skipIf(np is None, "NumPy needed for source checks")
class DynamicsTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.c = runpy.run_path(str(H/"compute.py"))

    def test_assignment_ties_and_distinct_ids(self):
        pools, truth, current, priority, coin = self.c["assign"](260, 1701, 2)
        np.testing.assert_array_equal(pools[np.arange(260), truth], np.arange(260) % 10)
        self.assertEqual(np.sum(current != truth), 26)
        labels = np.array([[1., 3., 4.], [1., 3., 4.], [1., 1., 3.]])
        new = self.c["suggest"](labels, np.array([2., 2., 1.]), np.array([1, 2, 1]))
        np.testing.assert_array_equal(new, [1, 0, 1])
        zeros = np.zeros(260)
        _, rows, (used, _) = self.c["simulate"](np.zeros((260, 8)), zeros, zeros, truth, current,
                                                priority, coin, "gap", 1., False)
        np.testing.assert_array_equal(used, priority < 20)
        self.assertTrue(all(r["wrong"] == 26 and r["edit_gain"] == 0 for r in rows))

    def test_direct_test_scoring_and_target_exclusion(self):
        z = np.random.default_rng(9).normal(size=(1, 3, 3, 10))
        stats = self.c["heldout"](z, (0, 1, 2))
        pools = self.c["POOLS"][np.arange(30) % 10]
        base = self.c["features"](z[:, 0], z[:, 1], pools)
        old, third = [], []
        for j in range(3):
            for i in range(10):
                diff = np.delete(z[0, 0]-z[0, 1, :, i, None], j, axis=0)
                dist = (diff**2).sum(axis=0)
                for pool in pools[10*j+i]:
                    near = pool[np.argmin(dist[pool])]
                    pred = .3*z[0, 0, j, near]+.7*z[0, 0, j, pool].mean()
                    old.append((pred-z[0, 0, j, i])**2)
                    third.append((pred-z[0, 2, j, i])**2)
        for k, values in [("old", old), ("third", third)]:
            self.assertAlmostEqual(A["loss"](stats["test_a"], stats[k+"_b"], stats[k+"_c"], .3), np.mean(values))
        z[:, 1, 0] += 100
        after = self.c["features"](z[:, 0], z[:, 1], pools)
        np.testing.assert_array_equal(base[2][:10], after[2][:10])

    def test_no_oracle_for_model_and_frozen_order(self):
        _, truth, current, priority, coin = self.c["assign"](1000, 1701, 1)
        x = np.random.default_rng(12).normal(size=(1000, 8))
        m = x.mean(axis=1)
        d = x[:, 0]-m
        c = x[np.arange(1000), current]
        w0 = np.clip(np.sum(d*(c-m))/np.sum(d*d), 0, 1)
        ranked = np.lexsort((priority, -np.abs(m+w0*d-c)))
        def run(ids, frozen):
            return self.c["simulate"](x, m, d, ids, current, priority, coin, "gap", 1., frozen)
        _, rows, (used, final) = run(truth, True)
        np.testing.assert_array_equal(np.flatnonzero(used), np.sort(ranked[:100]))
        fixed = c.copy()
        for i in ranked[:100]:
            fixed[i] = min(x[i], key=lambda v: abs(v-(m[i]+w0*d[i])))
        np.testing.assert_array_equal(fixed, final)
        _, dyn, actual = run(truth, False)
        self.assertEqual(dyn[0], rows[0])
        self.assertTrue(all(r["edit_gain"] >= -1e-12 for r in dyn))
        _, _, changed_truth = run((truth+1) % 8, False)
        for a, b in zip(actual, changed_truth):
            np.testing.assert_array_equal(a, b)


if __name__ == "__main__":
    unittest.main()
