"""Independently check the exact rounding windows and conditional RFHC minima."""
from fractions import Fraction
from pathlib import Path
import runpy
import unittest


ROOT = Path(__file__).resolve().parents[1] / "propositions/H026-training-labels/ordering"
M = runpy.run_path(str(ROOT / "rounding/analyze.py"))
read = M["read"]


class VoteAccounting(unittest.TestCase):
    def test_class_windows_against_direct_enumeration(self):
        for text in ("71.83", "74.37", "80.72", "80.95"):
            # Widen the window of pooled counts, then use exact ten-fold fractions.
            center = round(float(text) * 1307 / 100)
            expected = set()
            for t in range(center-5, center+6):
                for s in range(max(t-917, 0), 391):
                    rate = 10 * (Fraction(t-s, 131) + Fraction(s, 130))
                    if abs(rate - Fraction(text)) < Fraction(1, 200):
                        expected.add((t-s, s))
            self.assertEqual(set(M["class_options"](text)), expected)

    def test_vote_log_and_minimum_shortfall(self):
        log, = read("rounding/vote_log.csv")
        self.assertEqual((int(log["tp"]), int(log["tn"])), (1055, 1058))
        self.assertEqual(int(log["wins"]), 1541057)
        self.assertAlmostEqual(float(log["auc"]), 1541057 / 1307**2, places=14)
        rows = {r["method"]:r for r in read("rounding/limits.csv")}
        self.assertEqual([tuple(rows[k][v] for v in ("fold_match", "pool_match"))
                          for k in M["METHODS"]], [("False","False"), ("False","False"),
                                                    ("True","False"), ("False","True")])
        ensemble = rows[M["VOTE"]]
        self.assertEqual((int(ensemble["tp_min"])-1026, int(ensemble["tn_min"])-1035), (29,23))

    def test_finite_witnesses_and_bounds(self):
        log, = read("rounding/vote_log.csv")
        limits, examples = M["analyze"](read("rounding/folds.csv"), log, read("reported.csv"))
        self.assertEqual([(r["min_free"],r["min_fixed"]) for r in limits],
                         [(18,27),(10,32),(0,0),(0,8)])
        self.assertEqual({(r["case"], r["folds"]):r["min_flips"] for r in examples},
                         {("single","free"):10, ("single","fixed"):32,
                          ("joint","free"):92, ("joint","fixed"):94})
        for r in examples:
            self.assertEqual(round(float(r["mcc"]), 4), .4627)
            if r["case"] == "joint":
                self.assertEqual((r["tp_gain"], r["tn_gain"]), (29,23))
                self.assertEqual(r["tp_loss"] + r["tn_loss"], r["min_flips"] - 52)

    def test_log_disagreement_fails_closed(self):
        log, = read("rounding/vote_log.csv")
        log["wins"] = str(int(log["wins"]) - 1)
        with self.assertRaises(ValueError):
            M["analyze"](read("rounding/folds.csv"), log, read("reported.csv"))
