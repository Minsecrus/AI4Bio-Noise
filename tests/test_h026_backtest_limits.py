"""Compare H026 combination bounds with exhaustive two-fold assignments."""
from itertools import permutations, product
from pathlib import Path
import runpy
import unittest

BASE = Path(__file__).resolve().parents[1] / "propositions/H026-training-labels/backtest/limits"
audit = runpy.run_path(str(BASE / "analyze.py"))


class CombinedBounds(unittest.TestCase):
    def test_tied_and_untied_cutoffs(self):
        folds = [1, 1, 1, 2, 2]
        base = [3, 2, 2, 6, 1]
        scores = [1, 2, 2, 1, 4]
        assignments = [[b+p for b, p in zip(base, left+right)]
                       for left, right in product(permutations(scores[:3]), permutations(scores[3:]))]
        for flags in product((0, 1), repeat=5):
            for k in range(1, 6):
                hits = [audit["replay"]["hits"](s, flags, k) for s in assignments]
                expected = tuple(max(h[key] for h in hits) for key in ("low", "high"))
                self.assertEqual(audit["maximum"](base, scores, folds, flags, k), expected)
                lower = tuple(min(h[key] for h in hits) for key in ("low", "high"))
                if expected[0] == expected[1] and lower[0] == lower[1]:
                    exact = [h["hits"] for h in hits]
                    self.assertEqual(audit["bounds"](base, scores, folds, flags, k),
                                     (min(exact), max(exact)))
                else:
                    with self.assertRaisesRegex(ValueError, "ties"):
                        audit["bounds"](base, scores, folds, flags, k)

    def test_unresolved_tie(self):
        with self.assertRaisesRegex(ValueError, "ties"):
            audit["bounds"]([1, 1], [1, 1], [1, 1], [1, 0], 1)

    def test_fixed_calls(self):
        rows = list(audit["results"](fixed_calls=True))
        limits = {(r["endpoint"], r["rule"], r["budget"]): (r["minimum"], r["maximum"])
                  for r in rows}
        self.assertEqual(limits, {
            ("listed", "DP", 36): (3, 15), ("listed", "DP", 61): (11, 19),
            ("listed", "DPO", 36): (9, 17), ("listed", "DPO", 61): (11, 18),
            ("strong", "DP", 36): (2, 14), ("strong", "DP", 61): (10, 17),
            ("strong", "DPO", 36): (9, 16), ("strong", "DPO", 61): (10, 17),
        })
