"""H015 checks on the archived aggregates and an independent tiny enumeration."""
import itertools
import runpy
import unittest
from pathlib import Path
from statistics import fmean

try:
    import numpy as np
except ImportError:
    np = None


HERE = Path(__file__).resolve().parents[1]/"propositions/H015-error-structure"
A = runpy.run_path(str(HERE/"analyze.py"))


class AggregateChecks(unittest.TestCase):
    def test_checked_outputs_and_subgroups(self):
        result = A["analyze"](A["load_tables"](False, True))
        for name, rows in result.items():
            self.assertEqual(A["render"](rows), (HERE/f"results/{name}.csv").read_text(encoding="utf-8"))
        main, mfi = result["comparison"]
        self.assertEqual((main["first_upper"], main["first_extreme"]), (189, 1308))
        self.assertLess(main["uniform"], main["feature"])
        self.assertLess(main["feature"], main["extreme"])
        self.assertAlmostEqual(main["damage_ratio"], 4.51337037)
        self.assertEqual((mfi["first_upper"], mfi["first_extreme"]), (163, 2209))
        self.assertEqual([(r["panel"], r["omitted"]) for r in result["leave_one_out"]
                          if not r["reversed_refilled"]], [("prism_mfi", "PREP007")])
        for panel, expected in [("prism", 6), ("prism_mfi", 3)]:
            self.assertEqual(sum(r["reversed"] for r in result["strata"]
                                 if r["panel"] == panel and r["kind"] == "order"), expected)

    def test_bad_budget_and_missing_pairs(self):
        for field in ("hard_count", "extreme_count", "n", "order", "feature"):
            tables = A["load_tables"](False, True)
            tables[0][0][field] = "0"
            with self.assertRaises(ValueError, msg=field):
                A["analyze"](tables)

    def test_fixed_tenth_reallocation(self):
        result = A["analyze"](A["load_tables"](False, True))
        for stats, first in zip(result["comparison"], (1879, 2354), strict=True):
            values = [r for r in result["concentration"] if r["panel"] == stats["panel"]]
            self.assertTrue(all(r["inside"]+r["outside"] == 2418 for r in values))
            self.assertEqual([r["inside"] for r in values if r["first"]], [first])
            scores = {r["inside"]: r["mse"] for r in values}
            self.assertLess(scores[first-1], stats["feature"])
            self.assertGreater(scores[first], stats["feature"])
            self.assertAlmostEqual(.1*scores[2418]+.9*scores[0], stats["uniform"])
        self.assertFalse(any(r["first"] for r in A["concentration"]("toy", dict(
            extreme=2., uniform=1., feature=3.))))

    def test_first_crossing_uses_prefix_not_monotonicity(self):
        rows = [dict(k=k, extreme=x, peak_extreme=peak)
                for k, x, peak in [(0, 1, 1), (2, 2, 2), (3, 3, 3), (6, 1, 4)]]
        self.assertEqual(A["crossover"](rows, "extreme", 2), 3)
        with self.assertRaises(ValueError):
            A["crossover"](rows[:2]+rows[3:], "extreme", 2)
        self.assertIsNone(A["crossover"](rows, "extreme", 5))


@unittest.skipIf(np is None, "NumPy required for raw enumerator")
class EnumerationChecks(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.c = runpy.run_path(str(HERE/"compute.py"))

    def test_ties_and_exact_quota(self):
        selected = self.c["top"](np.ones((6, 20)))
        self.assertTrue(selected[:, :2].all())
        self.assertFalse(selected[:, 2:].any())
        with self.assertRaises(ValueError):
            self.c["top"](np.ones((6, 21)))

    def test_omit_target_and_keep_test_readings_out_of_rankings(self):
        rng = np.random.default_rng(150)
        z = rng.normal(size=(3, 4, 10))
        before = self.c["block"](z, .35, .2)
        z[1, 0] += 1000
        after = self.c["block"](z, .35, .2)
        for key in before:
            np.testing.assert_array_equal(before[key][0, :10], after[key][0, :10])
        z[2] += 17
        changed = self.c["block"](z, .35, .2)
        for key in ("abs_old", "distance", "shift2"):
            np.testing.assert_array_equal(after[key][0], changed[key][0])
        self.assertFalse(np.allclose(after["clean"][0], changed["clean"][0]))

    def test_scalar_enumeration_with_distance_and_label_ties(self):
        z = np.array([[[1, 6, 2, 7, 3, 6, 4, 3, 4, 4], [0]*10],
                      [[4]*10, [1]*10], [[3, 5, 3, 2, 6, 3, 2, 7, 8, 8], [2]*10]], dtype=float)
        w, v = .31, .14
        out = self.c["block"](z, w, v)
        # Order 123, first target. All auxiliary distances tie, including the self.
        a, y = z[0, 0].tolist(), z[2, 0].tolist()
        for i in range(10):
            accum = {key: [] for key in ("clean", "feature", "random", "near", "opposite", "local_random")}
            for ids in itertools.combinations(range(10), 8):
                if i not in ids:
                    continue
                others = [j for j in ids if j != i]
                m = fmean(a[j] for j in ids)
                scores = [(m+w*(x-m)-y[i])**2 for x in a]
                delta = fmean(scores[j] for j in others)-scores[i]
                far = max(others, key=lambda j: abs(a[j]-a[i]))
                largest = max(abs(a[j]-m) for j in ids)
                tied = [j for j in ids if abs(a[j]-m) == largest]
                accum["clean"].append(scores[i])
                accum["feature"].append((m+v*(a[ids[0]]-m)-y[i])**2)
                accum["random"].append(delta)
                accum["near"].append(scores[others[0]]-scores[i])
                accum["opposite"].append(scores[far]-scores[i])
                accum["local_random"].append(.8*delta/len(tied) if i in tied else 0.)
            for key, values in accum.items():
                self.assertEqual(len(values), 36)
                self.assertAlmostEqual(out[key][0, i], fmean(values), places=12)


if __name__ == "__main__":
    unittest.main()
