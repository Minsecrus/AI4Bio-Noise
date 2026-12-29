"""Checks for the historical replay. Only the coded tables are needed."""
from fractions import Fraction as F
from itertools import combinations, product
from pathlib import Path
import runpy
import unittest
from unittest.mock import patch

BASE = Path(__file__).resolve().parents[1]/"propositions/H026-training-labels/backtest"
audit = runpy.run_path(str(BASE/"analyze.py"))
swaps = runpy.run_path(str(BASE/"swaps.py"))


class Ranking(unittest.TestCase):
    def test_ties_by_enumeration(self):
        scores = [3, 2, 2, 2, 1]
        for y in product((0, 1), repeat=5):
            if sum(y) in (0, 5):
                continue
            pairs = [(a, b) for a, i in zip(scores, y) if i for b, j in zip(scores, y) if not j]
            wins = sum((a > b)*2+(a == b) for a, b in pairs)
            self.assertEqual(audit["auc"](scores, y), F(wins, 2*len(pairs)))
            for k in range(1, 6):
                cut = sorted(scores, reverse=True)[k-1]
                subsets = [sum(y[i] for i in s) for s in combinations(range(5), k)
                           if all((v <= cut or i in s) and (v >= cut or i not in s)
                                  for i, v in enumerate(scores))]
                got = audit["hits"](scores, y, k)
                self.assertEqual((got["low"], got["hits"], got["high"]),
                                 (min(subsets), F(sum(subsets), len(subsets)), max(subsets)))

    def test_panel_rerank_and_missing(self):
        rows = [dict(distance=42, call=0, score=i, r1=a, r2=b)
                for i, (a, b) in enumerate(((1, 0), (11, 0), (0, 0), (0, 1), (0, 4), (0, 4)))]
        out = audit["rules"](rows, slots=("r1", "r2"))
        self.assertEqual(out["coverage"], [1, 1, 0, 1, 1, 1])
        # First sample percentiles are now 1/4 and 3/4 despite a gap in stored ranks.
        self.assertEqual(out["O"], [F(x, 12) for x in (3, 11, 5, 1, 8, 8)])

    def test_bad_input(self):
        for k in (0, 4):
            with self.assertRaisesRegex(ValueError, "budget"):
                audit["top"]([1, 2, 3], k)
        with self.assertRaisesRegex(ValueError, "unpaired"):
            audit["hits"]([1, 2, 3], [1, 0], 2)
        rows = audit["inputs"]()
        visible = next(r for r in rows if r["r1"] == 1)
        visible["r1"] = -1
        with patch.dict(audit["inputs"].__globals__, coded=lambda _: rows):
            with self.assertRaisesRegex(ValueError, "within-sample rank"):
                audit["inputs"]()


class Replay(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.rows = audit["inputs"]()
        cls.s = audit["rules"](cls.rows)
        cls.y = audit["outcomes"](cls.rows)

    def test_membership_and_budget(self):
        self.assertEqual(len(self.rows), 144)
        self.assertEqual([sum(y) for y in self.y.values()], [19, 17])
        keep = [i for i, n in enumerate(self.s["coverage"]) if n]
        self.assertEqual(len(keep), 128)
        self.assertEqual([sum(y[i] for i in keep) for y in self.y.values()], [15, 13])
        order = ("flat", "D", "P", "O", "DP", "DO", "PO", "DPO")
        for y, expected in zip(self.y.values(), [
                [F(19, 4), F(28, 3), 11, 10, F(37, 3), F(35, 3), 12, 13],
                [F(17, 4), F(25, 3), 10, 10, F(34, 3), F(35, 3), 12, 12]]):
            self.assertEqual([audit["hits"](self.s[x], y, 36)["hits"] for x in order], expected)
        binary = audit["rules"](self.rows, model="call")
        self.assertEqual(audit["hits"](binary["DPO"], self.y["listed"], 36)["hits"], 11)

    def test_attribution(self):
        delta = audit["attribution"](self.rows, self.s, self.y)
        self.assertEqual(sum(F(r["delta"]) for r in delta), 0)
        self.assertEqual(sum(max(F(r["delta"]), 0) for r in delta), F(28, 3))
        keys = ("case", "fold", "strong", "DO_first", "DO_last", "DPO_first", "DPO_last", "delta")
        self.assertEqual([tuple(r[k] for k in keys) for r in delta if r["listed"]],
                         [(3, 3, 0, 46, 46, 34, 34, "1"), (68, 3, 1, 35, 37, 18, 18, "1/3")])

    def test_fold_limits_and_omission(self):
        _, bounds = audit["bounds"](self.rows, self.y["listed"])
        self.assertEqual([(d["binary_hits"], d["top36"], d["top61"]) for d in bounds],
                         [(1, 0, 1), (14, 11, 14), (19, 18, 19)])
        dropped = list(audit["omit_folds"](self.rows, self.y))
        self.assertEqual(len(dropped), 20)
        self.assertEqual([(d["budget"], d["DO"], d["DPO"]) for d in dropped if d["omitted"] == 3],
                         [(33, 9, 9), (33, 9, 9)])

    def test_counterexample_preserves_each_call(self):
        dist, cert = swaps["summaries"](self.rows, self.s, self.y, 36)
        main = [r for r in dist if r["endpoint"] == "listed" and r["restriction"] == "within_fold"]
        self.assertEqual(sum(r["pairs"] for r in main), 1067)
        self.assertEqual(min(F(r["hits"]) for r in main), 12)
        self.assertEqual([r["listed"] for r in cert], ["13", "12", "12", "11"])
        # Recreate the witness using the coded rows and a full reranking.
        rows = [r.copy() for r in self.rows]
        for pair in cert[-1]["exchanged"].split():
            a, b = (rows[int(x)-1] for x in pair.split("-"))
            for key in ("fold", "call"):
                self.assertEqual(a[key], b[key])
            a["score"], b["score"] = b["score"], a["score"]
        alt = audit["rules"](rows)["DPO"]
        self.assertEqual([audit["hits"](alt, y, 36)["hits"] for y in self.y.values()], [11, 11])


if __name__ == "__main__":
    unittest.main()
