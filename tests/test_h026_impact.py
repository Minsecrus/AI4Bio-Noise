"""Offline checks of conditional H026 estimates against the saved aggregate counts."""
from fractions import Fraction
from itertools import combinations
from pathlib import Path
import runpy
import unittest

HERE = Path(__file__).resolve().parents[1]/"propositions/H026-training-labels/legacy/impact"
audit = runpy.run_path(str(HERE/"analyze.py"))
read = audit["read"]


class ImpactTests(unittest.TestCase):
    def test_all_subsets_and_a_failed_site(self):
        sites = [(255, 0), (252, 999), (320, 450), (500, 90)]
        base = [(300, 450), (420, 840)]
        fixed = (2, 720, 1290, 3.5)
        for method in ("pooled", "equal"):
            scores = audit["scenarios"](fixed, sites, [True, False, True, True], method)
            for count in range(5):
                for drop in combinations(range(4), count):
                    kept = base + [pair for j, pair in enumerate(sites) if j not in drop and pair[0] >= 255]
                    if method == "pooled":
                        expected = Fraction(sum(b for _, b in kept), sum(a for a, _ in kept))
                    else:
                        expected = sum(Fraction(b, a) for a, b in kept)/len(kept)
                    self.assertAlmostEqual(scores[sum(2**j for j in drop)], float(expected))

    def test_published_sample_totals_and_zero(self):
        pairs, keys, _ = audit["panel"]()
        effects, context = audit["sample_effects"](pairs, keys)
        primary = {r["input"]: r for r in effects if r["scope"] == "sample" and r["method"] == "pooled"}
        self.assertEqual(sum(r["below"] for r in context), 59)
        self.assertEqual(sum(r["reviewed"] for r in primary.values()), 60)
        self.assertEqual(sum(r["n"] for r in primary.values()), 10820)
        self.assertTrue(all(0 < r["pct"] < .55 for r in primary.values()))
        pab, ctrl = primary["GSM7033936"], primary["GSM7033944"]
        self.assertEqual((pab["n"], pab["reviewed"]), (551, 3))
        self.assertEqual(pab["base"], 4852496/902558)
        self.assertEqual(pab["drop_2"], pab["base"])
        self.assertEqual(pab["drop_all"], 4849464/897088)
        self.assertEqual(ctrl["base"], 4175975/699532)
        self.assertEqual(ctrl["drop_all"], 4174240/695774)
        self.assertGreater(ctrl["drop_1"], ctrl["base"])
        self.assertLess(primary["GSM7033940"]["low"], primary["GSM7033940"]["base"])

    def test_scale_bound_and_labels(self):
        floor = audit["scale_floor"]
        self.assertAlmostEqual(floor([(2, 1, 1), (4, 1, 1)]), 1)
        self.assertEqual(floor([(1, 1, 2), (3, 3, 3)]), 0)
        pairs, keys, targets = audit["panel"]()
        effects, _ = audit["sample_effects"](pairs, keys)
        bars, fits, contrasts = audit["comparison"](effects, targets)
        self.assertEqual((len(bars), len(fits), len(contrasts)), (32, 8, 16))
        self.assertTrue(all(r["scale_floor"] > .149 and r["scale_floor"] <= r["worst_gap"] for r in fits))
        self.assertTrue(all(r["low"] * r["high"] > 0 for r in contrasts))
        self.assertAlmostEqual(fits[0]["bars_mae"], .2034213)
        self.assertAlmostEqual(fits[1]["bars_mae"], 1.1642470)
        self.assertAlmostEqual(fits[0]["scale_floor"], .4456)
        for row in bars:
            self.assertLessEqual(row["low"], min(row["base"], row["drop_all"]))
            self.assertGreaterEqual(row["high"], max(row["base"], row["drop_all"]))

    def test_distance_strata_are_not_independent_samples(self):
        pairs, _, _ = audit["panel"]()
        rows = audit["followup_comparison"](pairs)
        self.assertEqual(len(rows), 16)
        self.assertEqual([sum(r[k] > 1 for r in rows) for k in ("ratio", "equal_ratio", "worst_loo")],
                         [16, 15, 15])
        self.assertEqual([r["input"] for r in rows if r["worst_loo"] < 1], ["GSM7033940"])
        self.assertEqual([int(r["seen"]) for r in read("support.csv")], [4, 15, 113, 1021])
        self.assertEqual(sum(int(r["listed_n"]) for r in rows), 129)
        self.assertEqual(sum(int(r["unlisted_n"]) for r in rows), 1038)
        self.assertEqual(sum(r["mean_ip_ratio"] > 1 for r in rows), 14)
        self.assertTrue(all(r["mean_input_ratio"] < 1 for r in rows))

    def test_input_matches(self):
        for pct, expected, wins in [(5, 123, 86), (10, 129, 93), (20, 129, 90)]:
            rows = [r for r in read("matched.csv") if int(r["pct"]) == pct]
            self.assertEqual(len(rows), 16)
            self.assertEqual(sum(int(r["matched"]) for r in rows), expected)
            self.assertEqual(sum(int(r["higher"]) for r in rows), wins)
            self.assertTrue(all(float(r["listed_mean"]) > float(r["control_mean"]) for r in rows))
            self.assertTrue(all(abs(float(r["input_balance"])-1) <= pct/100 for r in rows))


if __name__ == "__main__":
    unittest.main()
