"""Design-based checks for the single-batch link audit."""
from itertools import product
import json
from math import comb, log, sqrt
from pathlib import Path
import runpy
import unittest


STATS = runpy.run_path(str(Path(__file__).resolve().parents[1] / "link_audit/stats.py"))
summarize, radius = STATS["summarize"], STATS["radius"]


def group(size, bad=0, good=0, neutral=0, unknown=0, name="a"):
    return dict(name=name, size=size, bad=bad, good=good, neutral=neutral, unknown=unknown)


def possible_samples(name, population, quota):
    """Group equiprobable row subsets by their three sampled counts."""
    b, g, t = population
    for bad in range(b + 1):
        for good in range(g + 1):
            neutral = quota - bad - good
            if 0 <= neutral <= t:
                ways = comb(b, bad) * comb(g, good) * comb(t, neutral)
                yield group(sum(population), bad, good, neutral, name=name), ways


class LinkStatsTests(unittest.TestCase):
    def test_weighted_totals_differ_from_pooling(self):
        groups = [group(100, 3, 2, 15), group(1000, 40, 50, 10, name="b")]
        r = summarize(groups)
        self.assertEqual((r["n"], r["sampled"], r["bad"], r["good"], r["neutral"], r["unknown"]),
                         (1100, 120, 43, 52, 25, 0))
        self.assertEqual((r["bad_estimate"], r["good_estimate"], r["estimate"]), (415, 510, -95))
        self.assertEqual([g["estimate"] for g in r["groups"]], [5, -100])
        self.assertEqual((r["low"], r["high"], r["decision"]), (-358, 168, "uncertain"))
        self.assertEqual(json.loads(json.dumps(r, allow_nan=False)), r)
        self.assertNotIn("sampled", groups[0])
        self.assertEqual(summarize(groups[::-1])["estimate"], r["estimate"])

    def test_census_exact_counts_and_equality_at_threshold(self):
        rows = [group(5, 4, 1), group(1, good=1, name="b")]
        for limit, decision in [(0, "hold"), (1.9, "hold"), (2, "pass"), (3, "pass")]:
            r = summarize(rows, tolerance=limit)
            self.assertEqual((r["low"], r["high"], r["estimate"], r["decision"]), (2, 2, 2, decision))
        self.assertEqual(radius([5, 1], [5, 1]), 0)
        self.assertEqual(summarize([group(1, neutral=1)])["decision"], "pass")

    def test_unknowns_keep_both_directions_even_in_a_census(self):
        rows = [group(8, 1, 2, 2, 3), group(1, good=1, name="b")]
        r = summarize(rows)
        self.assertEqual((r["low"], r["high"], r["decision"]), (-5, 1, "uncertain"))
        for k in ("estimate", "bad_estimate", "good_estimate"):
            self.assertIsNone(r[k])
            self.assertIsNone(r["groups"][0][k])
        self.assertEqual(r["groups"][1]["estimate"], -1)
        self.assertEqual(summarize(rows, tolerance=1)["decision"], "pass")
        self.assertEqual(summarize(rows, tolerance=-5)["decision"], "uncertain")
        self.assertEqual(summarize(rows, tolerance=-6)["decision"], "hold")
        all_unknown = summarize([group(500, unknown=130)])
        self.assertEqual((all_unknown["low"], all_unknown["high"]), (-500, 500))

    def test_partial_audit_decision_includes_unseen_and_unknown_rows(self):
        # One row is missing and one of the nine sampled rows is unresolved.
        for delta, decision in [(-3, "pass"), (-2, "pass"), (-1, "uncertain"),
                                (2, "uncertain"), (3, "hold")]:
            row = group(10, max(0, delta), max(0, -delta), 8 - abs(delta), 1)
            result = summarize([row])
            self.assertEqual((result["low"], result["high"]), (delta - 2, delta + 2))
            self.assertIsNone(result["estimate"])
            self.assertEqual(result["decision"], decision)

    def test_missing_rows_enclose_every_possible_resolution(self):
        rows = [group(200, 30, 25, 43, 2), group(40, 8, 5, 15, 2, name="b")]
        wide = summarize(rows)
        completions = []
        for row in rows:
            choices = []
            for db in range(3):
                for dg in range(3 - db):
                    choices.append({**row, "bad": row["bad"] + db, "good": row["good"] + dg,
                                    "neutral": row["neutral"] + 2 - db - dg, "unknown": 0})
            completions.append(choices)
        filled = [summarize(pair) for pair in product(*completions)]
        self.assertEqual(wide["low"], min(v["low"] for v in filled))
        self.assertEqual(wide["high"], max(v["high"] for v in filled))

    def test_planning_bound_and_complement(self):
        for n in (25, 50, 75):
            draws = min(n, 100 - n)
            q = 100 * draws * (101 - draws) / n**2
            self.assertAlmostEqual(radius([100], [n]), sqrt(2 * log(40) * q))
        self.assertLess(radius([100], [75]), sqrt(2 * log(40) * 100 * 26 / 75))
        self.assertEqual(radius([10], [9]), 1)
        # The deterministic interval is centered at the observed sum, not its expansion.
        r = summarize([group(10, bad=9)])
        self.assertEqual((r["low"], r["high"]), (8, 10))
        self.assertEqual(summarize([group(10, good=9)])["high"], -8)
        widths = [radius([75, 125], [n, 25]) for n in range(1, 76)]
        self.assertEqual(widths, sorted(widths, reverse=True))
        self.assertGreater(radius([200], [100], .01), radius([200], [100], .05))
        self.assertEqual(radius([200], [100], 5e-324), 100)

    def test_exhaustive_stratified_coverage(self):
        # Law of the actual design, including a census stratum and unequal sampling fractions.
        populations = [(8, 8, 0), (5, 5, 2), (0, 1, 0)]
        quotas = [7, 8, 1]
        sizes = list(map(sum, populations))
        target = sum(b - g for b, g, _ in populations)
        samples = [list(possible_samples(str(i), p, n))
                   for i, (p, n) in enumerate(zip(populations, quotas))]
        for alpha in (.05, .25):
            width = radius(sizes, quotas, alpha)
            missed = total = weighted = 0
            for sample in product(*samples):
                rows, weights = zip(*sample)
                ways = weights[0] * weights[1] * weights[2]
                r = summarize(rows, alpha=alpha)
                total += ways
                weighted += ways * r["estimate"]
                if not r["low"] <= target <= r["high"]:
                    missed += ways
                self.assertLessEqual(r["high"] - r["low"], 2 * width)
                self.assertLessEqual(r["low"], r["high"])
            self.assertEqual(total, comb(16, 7) * comb(12, 8))
            self.assertAlmostEqual(weighted / total, target)
            self.assertGreater(missed, 0)
            self.assertLessEqual(missed / total, alpha)

    def test_invalid_inputs(self):
        g = group(10, bad=1)
        for rows in ([], None, [None], [{}], [g, g], [group(10)], [group(1, 1, 1)],
                     [group(2, 1, 1, -1)], [group(1, bad=True)], [group(1.0, bad=1)],
                     [group(2, unknown=1.0)], [group(2, good=1, name=" ")],
                     [{k: v for k, v in g.items() if k != "unknown"}]):
            with self.subTest(rows=rows), self.assertRaises(ValueError):
                summarize(rows)
        for alpha in (0, 1, -1, 2, True, "0.1", float("nan"), float("inf")):
            with self.assertRaises(ValueError):
                summarize([g], alpha=alpha)
            with self.assertRaises(ValueError):
                radius([10], [1], alpha)
        for tolerance in (False, "0", float("nan"), float("-inf")):
            with self.assertRaises(ValueError):
                summarize([g], tolerance=tolerance)
        for sizes, quotas in (([], []), ([1], []), ([2], [0]), ([1], [2]),
                              ([1, 2], [1]), ([True], [1]), ([5], [2.0]), (None, None)):
            with self.assertRaises(ValueError):
                radius(sizes, quotas)


if __name__ == "__main__":
    unittest.main()
