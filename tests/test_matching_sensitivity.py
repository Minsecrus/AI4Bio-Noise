"""Finite examples for H002 matching path probabilities and median bounds."""
import runpy
import unittest
from collections import Counter
from fractions import Fraction
from pathlib import Path

MS = runpy.run_path(str(Path(__file__).resolve().parents[1]
                        / "propositions/H002-citation-retention/matching_sensitivity.py"))


class MatchingSensitivity(unittest.TestCase):
    def test_competing_nearest_pools_are_weighted_by_path(self):
        opts = MS["candidates"]({"ai": {"a": 6, "b": 7}, "cancer": {"x": 5, "y": 7, "z": 9}})
        self.assertFalse(MS["uniform_pools"](opts))
        found = Counter()
        for pairs, probability in MS["assignments"](opts, True, True):
            self.assertEqual(len(set(c for _, c in pairs)), 2)
            found[tuple(sorted(pairs))] += probability
        self.assertEqual(found, {
            (("a", "x"), ("b", "y")): Fraction(3, 4),
            (("a", "y"), ("b", "x")): Fraction(1, 8),
            (("a", "y"), ("b", "z")): Fraction(1, 8),
        })

    def test_shared_pool_uniform_without_replacement(self):
        opts = MS["candidates"]({"ai": {"a": 7, "b": 7}, "cancer": {"x": 7, "y": 7, "z": 7}})
        self.assertTrue(MS["uniform_pools"](opts))
        outcomes = dict(MS["assignments"](opts, True, True))
        self.assertEqual(len(outcomes), 6)
        self.assertEqual(set(outcomes.values()), {Fraction(1, 6)})

    def test_remove_only_after_matching(self):
        opts = MS["candidates"]({"ai": {"a": 6, "b": 6}, "cancer": {"x": 6, "y": 8}})
        scores = {"a": 1, "b": 3, "x": 3, "y": 1}
        _, kept = MS["laws"]([opts], scores, {"a"}, False, False)
        self.assertEqual(kept, [{(2,): 1}])

    def test_median_convolution_bounds_and_empty_stratum(self):
        # For three symmetric Bernoulli draws, P(median = 0) = 1/2.
        coin = {(0,): Fraction(1, 2), (1,): Fraction(1, 2)}
        parts = [coin, coin, coin, {(): Fraction(1)}]
        self.assertEqual(MS["cdf"](parts, 0, 2), Fraction(1, 2))
        self.assertEqual(MS["stats"](parts), (3, 0, 0, 1, 0, 1))
        self.assertEqual(MS["stats"]([{(-10, 2, 9): Fraction(1)}]), (3, 2, 2, 2, 2, 2))
        with self.assertRaises(ValueError):
            MS["stats"]([coin, coin])

    def test_yearly_integer_retention(self):
        row = {"published": "2019", "retracted": "2022",
               "c2020": "4", "c2021": "2", "c2022": "500",
               "c2023": "3", "c2024": "0", "c2025": "1", "c2026": "400"}
        self.assertEqual(MS["ratio"](row), Fraction(4, 9))


if __name__ == "__main__":
    unittest.main()
