"""H020 fixed proposal lists, without-replacement sampling and audit metrics."""

import csv
import io
from itertools import combinations, product
import math
from pathlib import Path
import runpy
import unittest

HERE = Path(__file__).resolve().parents[1] / "propositions/H020-link-audit"
A = runpy.run_path(str(HERE / "analyze.py"))


def saved(name):
    with (HERE / f"results/{name}.csv").open(encoding="utf-8", newline="") as handle:
        return list(csv.DictReader(handle))


class DrawTests(unittest.TestCase):
    def test_integer_cdf_exhaustive(self):
        for yes, no in product(range(6), repeat=2):
            for q in range(yes+no+1):
                lo, cdf = A["hypergeom"](yes, no, q)
                chosen = [sum(i < yes for i in sample)
                          for sample in combinations(range(yes+no), q)]
                self.assertEqual((lo, lo+len(cdf)-1), (min(chosen), max(chosen)))
                self.assertEqual(cdf, [sum(v <= j for v in chosen)
                                       for j in range(min(chosen), max(chosen)+1)])
        with self.assertRaises(ValueError):
            A["hypergeom"](2, 3, 6)

    def test_second_round_uses_only_remaining_entries(self):
        class Draw:
            @staticmethod
            def sample(population, size):
                if population != range(4) or size != 3:
                    raise AssertionError("Incorrect residual population or quota")
                return [0, 1, 3]

        # Residual population is one bad, two good and one neutral.
        result = A["follow_draw"](Draw(), (3, 2, 2), (2, 0, 1), 3)
        self.assertEqual(result, (3, 1, 2))

    def test_census_with_singletons_and_empty_stratum(self):
        layers = [(2, 1, 1), (0, 0, 0), (0, 1, 0), (1, 0, 0)]
        for method in A["METHODS"]:
            trial = A["trial_series"](A["PRIMARY"], layers, 6, method, 3)
            self.assertEqual(list(trial), [(1, 1, 1, "hold")] * 3)
        # A fully observed tie belongs to the nonpositive denominator.
        row = A["score"](A["PRIMARY"], [(1, 1, 1)], 3, "srs", 4)
        self.assertEqual((row["pass_count"], row["false_hold"], row["false_pass"]), (4, 0, None))


class ReplayTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.groups = A["load"]()
        cls.rows = saved("replay")

    def test_population(self):
        self.assertEqual(len(self.groups), 60)
        self.assertEqual(self.groups[A["PRIMARY"]], [
            (0, 92, 0), (9015, 508, 357), (19929, 1921, 1998), (10961, 3623, 2261)])
        strata = saved("strata")
        self.assertEqual(len(strata), 240)
        self.assertEqual(sum(row["size"] == "0" for row in strata), 18)
        for row in strata:
            key = tuple(row[k] for k in A["KEY"])
            counts = self.groups[key][int(row["votes"])]
            self.assertEqual(counts, tuple(int(row[k]) for k in ("bad", "good", "neutral")))
            self.assertEqual((sum(counts), counts[0]-counts[1]), (int(row["size"]), int(row["delta"])))

    def test_design_and_denominators(self):
        expected = set(product(self.groups, A["BUDGETS"], A["METHODS"]))
        for row in self.rows:
            key = tuple(row[k] for k in A["KEY"])
            budget = int(row["budget"])
            expected.remove((key, budget, row["method"]))
            n = int(row["repeats"])
            self.assertEqual(n, 8192 if key == A["PRIMARY"] and budget == 500 else 200)
            bad, good, other = map(sum, zip(*self.groups[key]))
            self.assertEqual((bad+good+other, bad-good), (int(row["n"]), int(row["delta"])))
            self.assertEqual(sum(int(row[k+"_count"]) for k in ("hold", "pass", "uncertain")), n)
            self.assertAlmostEqual(float(row["coverage"]), int(row["covered_count"])/n)
            self.assertGreaterEqual(float(row["rmse"])+1e-9, float(row["mae"]))
            self.assertAlmostEqual(float(row["mean_estimate"])-int(row["delta"]), float(row["bias"]))
            applicable, absent = ("false_pass", "false_hold") if bad > good else ("false_hold", "false_pass")
            self.assertEqual(row[absent], "")
            self.assertAlmostEqual(sum(float(row[k]) for k in (applicable, "correct", "uncertain")), 1)
            self.assertAlmostEqual(float(row["zero_event_upper95"]), 1-0.05**(1/n))
        self.assertFalse(expected)
        self.assertEqual(sum(int(row["repeats"]) for row in self.rows), 175968)

    def test_seeded_replay_all_designs(self):
        for method in A["METHODS"]:
            key = A["PRIMARY"]
            actual = A["score"](key, self.groups[key], 50, method, 200)
            rendered = next(csv.DictReader(io.StringIO(A["table"]([actual]))))
            self.assertIn(rendered, self.rows)

    def test_primary_and_equal_weight_summary(self):
        main = {r["method"]: r for r in self.rows if r["repeats"] == "8192"}
        self.assertEqual(set(main), set(A["METHODS"]))
        self.assertTrue(all(r["hold_count"] == "8192" for r in main.values()))
        contrast, = [r for r in saved("primary") if r["primary"] == "1"]
        self.assertEqual((contrast["method"], contrast["rmse_result"], contrast["correct_result"]),
                         ("proportional", "better", "unresolved"))
        a, b = main["srs"], main["proportional"]
        self.assertAlmostEqual(float(contrast["rmse_gain"]), float(a["rmse"])-float(b["rmse"]))
        self.assertAlmostEqual(float(contrast["rmse_gain_se"]),
                               math.hypot(float(a["rmse_se"]), float(b["rmse_se"])))
        overview = saved("overview")
        self.assertEqual(len(overview), 12)
        for row in overview:
            scope = [r for r in self.rows if (r["budget"], r["method"]) == (row["budget"], row["method"])]
            self.assertEqual([int(row[k]) for k in ("lists", "positive", "nonpositive")], [60, 48, 12])
            self.assertAlmostEqual(float(row["rmse_pp"]), sum(100*float(r["rmse"])/int(r["n"]) for r in scope)/60)
            for metric in ("coverage", "correct", "uncertain", "false_pass", "false_hold"):
                rates = [float(r[metric]) for r in scope if r[metric] != ""]
                self.assertAlmostEqual(float(row[metric]), sum(rates)/len(rates))


if __name__ == "__main__":
    unittest.main()
