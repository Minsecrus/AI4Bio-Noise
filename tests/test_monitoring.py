"""Finite-population verification, holdout alarm semantics and replay checks for H018."""
from itertools import combinations
from math import comb
from pathlib import Path
import runpy
import unittest

try:
    import numpy as np
except ImportError:
    np = None

H = Path(__file__).resolve().parents[1]/"propositions/H018-monitoring"
A = runpy.run_path(str(H/"analyze.py"))


class ReportTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.data = A["load"]()
        cls.out = A["analyze"](cls.data)

    def test_saved_outputs_and_minima(self):
        for name, rows in self.out.items():
            self.assertEqual(A["render"](rows), (H/f"results/{name}.csv").read_text(encoding="utf8"))
        self.assertEqual([row["min_per_mille"] for row in self.out["budgets"][:3]], [50, 10, 5])
        main = {r["method"]: r for r in self.out["identity"][:15] if r["per_mille"] == 10}
        for key, expected in zip(A["METHODS"], [.226221784469, .983532084336, .999966008804]):
            self.assertAlmostEqual(main[key]["correct"], expected, places=11)
        self.assertAlmostEqual(main["audit"]["extra_at_hit"], 144.374291155, places=7)
        self.assertAlmostEqual(main["audit"]["paid"], 39.986880835, places=7)
        self.assertAlmostEqual(main["audit"]["stopped_wrong"], .109108124766, places=11)
        self.assertEqual(main["audit"]["no_growth"], 0)
        self.assertEqual(main["audit"]["false_on_clean"], "")

    def test_controls_coverage_and_rounding(self):
        rows = self.out["sentinels"]
        self.assertEqual(rows[0]["covered"], 36)
        self.assertAlmostEqual(rows[0]["correct"]*54, rows[0]["correct_covered"]*36)
        self.assertAlmostEqual(rows[5]["correct"], 34/54)
        self.assertAlmostEqual(rows[11]["false_on_clean"], 28/54)
        self.assertEqual(rows[11]["no_growth"], 54)
        audit = next(r for r in self.out["identity"] if r["scenario"] == "gap10"
                     and r["per_mille"] == 10 and r["method"] == "audit")
        self.assertEqual(audit["no_growth"], 38)
        self.assertGreater(audit["false"], audit["correct"])
        self.assertTrue(all(r["correct"] == 0 for r in self.out["identity"]
                            if r["scenario"] == "random50" and r["method"] == "high"))

    def test_validation(self):
        for table, field, value in [("sentinels", "size", "2"), ("sentinels", "t0", "0"),
                                    ("corrections", "quota", "100"), ("corrections", "fixed", "0"),
                                    ("identity", "t3", "2."), ("identity", "paid", "-1"),
                                    ("identity", "budget", "109"), ("ledger", "weight", ".2"),
                                    ("ledger", "high_broken", "10")]:
            rows = self.data[table]
            data = {**self.data, table: [{**rows[0], field: value}, *rows[1:]]}
            with self.assertRaises(ValueError, msg=field):
                A["analyze"](data)

    def test_fixed_budget_replacement(self):
        for r in self.out["corrections"]:
            self.assertEqual(r["reviewed"], 90720)
            self.assertLessEqual(r["reserved"], r["reviewed"])
            if r["percent"] in (0, 50):
                self.assertEqual(r["net_worse"], 54)
            if r["percent"] == 100:
                self.assertEqual(r["reserved"], 90720)
                self.assertEqual(r["net_worse"], 0)
                self.assertAlmostEqual(r["end_wrong"], .088292972107, places=11)

    def test_first_alarm_not_final_status(self):
        path = [dict(n=1000, delta=d, wrong=100+d, old=.4) for d in (0, -1, 1, 0, 30)]
        r = A["metrics"](path, 30, 20, [.2, .3, .15, .05])
        self.assertAlmostEqual(r["false"], .35)
        self.assertAlmostEqual(r["correct"], .35)
        self.assertAlmostEqual(r["within_1pp"], .3)
        self.assertAlmostEqual(r["miss"], .3)
        self.assertAlmostEqual(r["stopped_wrong"], .1106)


@unittest.skipIf(np is None, "NumPy needed for finite-population replay")
class SamplingTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.s = runpy.run_path(str(H/"sampling.py"))
        cls.c = runpy.run_path(str(H/"compute.py"))

    def test_critical_values_against_direct_tails(self):
        for f in range(60):
            b = self.s["critical"](f)
            for n, expect in [(b+f, True), (b+f-1, False)]:
                self.assertEqual(200*sum(comb(n, j) for j in range(f+1)) <= 2**n, expect)
        self.assertEqual(self.s["critical"](0), 8)

    def test_enumerate_archives_and_online_spend(self):
        # Three rounds, five slots each. Slot membership is drawn once before round 1.
        for outside in (0, 1):
            events = [(5, 0, 0), (4, 1, outside), (2, 1, 0)]
            for seats in ((0, 5) if not outside else (0,)):
                first, paid = self.s["first_hits"](15, 10, events, seats)
                brute = np.zeros(3)
                expense = 0
                for subset in combinations(range(15), 10):
                    group = set(subset)
                    b = f = u = 0
                    cost = 10
                    for t, (add, fixed, out) in enumerate(events):
                        b += len(group.intersection(range(t*5, t*5+add)))
                        f += len(group.intersection(range(t*5+add, t*5+add+fixed)))
                        u += out
                        n = max(0, b-u)+f
                        if 200*sum(comb(n, j) for j in range(f+1)) <= 2**n:
                            brute[t] += 1
                            if seats:
                                cost = len(group.intersection(range((t+1)*5)))
                            break
                    expense += cost
                np.testing.assert_allclose(first, brute/comb(15, 10), atol=1e-13)
                self.assertAlmostEqual(paid, expense/comb(15, 10), places=11)

    def test_no_growth_and_impossible_alarms(self):
        for events in [[(4, 4, 0)]*10, [(7, 0, 7)]*10, [(0, 4, 0)]*10]:
            first, cost = self.s["first_hits"](100, 40, events)
            self.assertLessEqual(first.sum(), .05)
            self.assertEqual(cost, 40)
        with self.assertRaises(ValueError):
            self.s["first_hits"](30, 15, [(5, 4, 0)]*4)

    def test_fixed_sample_multistep_and_no_coverage(self):
        path = [dict(weight=w, current=2-w) for w in (0., .1, .2, .3, .4)]
        counts = self.c["score_alarm"](path, np.ones(3), np.array([0., .08, .9]))
        np.testing.assert_array_equal(counts, [1, 0, 0, 1, 1, 0, 0, 0, 0, 0, 0])
        self.assertEqual(self.c["score_alarm"](path, np.array([]), np.array([])).sum(), 0)
        draws = self.c["subsets"](520, 4, 1, 50)
        self.assertTrue(all(len(set(r)) == 26 for r in draws))


if __name__ == "__main__":
    unittest.main()
