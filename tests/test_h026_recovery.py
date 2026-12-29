"""Small exact counterexamples and offline checks for the H026 score audit."""
from decimal import Decimal
import importlib.util
from itertools import product
from pathlib import Path
import runpy
import unittest

M = runpy.run_path(str(Path(__file__).resolve().parents[1] /
                      "propositions/H026-training-labels/ordering/recovery/analyze.py"))


class RecoveryTests(unittest.TestCase):
    @unittest.skipUnless(importlib.util.find_spec("numpy"), "source check needs numpy")
    def test_shortlist_matches_cartesian_product_at_decimal_boundary(self):
        columns = [list(map(Decimal, scores)) for scores in (
            ("0.1", "0.100000000000000000001", "0.6"), ("0.3","0.3","0.2"), ("0.5","0.9","0.1"))]
        means = [Decimal("0.3")-Decimal("1e-11"), Decimal("0.3"), Decimal("0.6")]
        tol = Decimal("1e-11")
        result = M["candidates"](columns, means, tol)
        for options, mean in zip(result, means):
            expected = {t for t in product(*columns) if abs(sum(t)-3*mean) <= 3*tol}
            self.assertEqual(set(options), expected)
            self.assertEqual(len(options), len(expected))

    def test_forced_choices_respect_capacity_and_do_not_guess(self):
        first, second, third = (1,2,7), (1,4,8), (2,4,9)
        cols = [(1,1,2), (2,4,4), (7,8,9)]
        possible = [[first], [first,second], [second,third]]
        result, trace = M["forced"](cols, possible)
        self.assertEqual(trace, [1,1,1])
        self.assertEqual(result, {0:first, 1:second, 2:third})
        result, trace = M["forced"](cols, [[first], [second,third], [third,second]])
        self.assertEqual(result, {0:first})
        with self.assertRaises(ValueError):
            M["forced"](cols, [[first], [first], [third]])

    def test_majority_locks_only_split_votes(self):
        bags = [{1:[1,0,1]}, {2:[1],3:[1],4:[0]}, {5:[0],6:[1],7:[0]}]
        triples = [(1,2,5),(1,3,6),(1,4,7)]
        row, = M["resolve_calls"](0, triples, bags, [1,1,0])
        self.assertEqual((row["split"],row["agree"],row["possibilities"]), (1,2,2))
        with self.assertRaises(ValueError):
            M["resolve_calls"](0, triples, bags, [1,0,0])

    def test_tie_permutations_against_all_assignments(self):
        # Both PS votes can move in rows 0-1 and both RF votes in 2-3.
        # The observed majority is fixed before the candidate permutation.
        scores = [[5,5,2,3], [2,3,5,5], [1,2,3,4]]
        calls = {key:{1:v} for key,v in (("ps",[1,0,1,0]), ("rf",[1,0,1,0]),
                                          ("pc",[1,0,1,0]), ("vote",[1,0,1,0]))}
        inverse = [2,3,0,1]
        hist = M["compatible_votes"](1,scores,calls,inverse)
        self.assertTrue(all(r["ceiling"]+r["both_wrong"]==4 for r in hist))
        actual = {r["both_wrong"]:r["assignments"] for r in hist}
        expected = {}
        for a,b in product([0,1], repeat=2):
            ps,rf = [a,1-a,1,0], [1,0,b,1-b]
            k = sum(ps[i]==rf[j]==0 for i,j in enumerate(inverse))
            expected[k] = expected.get(k,0)+1
        self.assertEqual(actual, expected)

    def test_path_compression_keeps_tied_diagonal(self):
        points = M["roc"]([5,4,3,3,1], [3,2,0])
        compact = M["corners"](points)
        self.assertEqual(compact, [(0,0),(0,2),(1,4),(2,4),(2,5),(3,5)])
        wins = sum((p>n)*2 + (p==n) for p,n in product([5,4,3,3,1],[3,2,0]))
        self.assertEqual(M["area2"](compact), wins)
        with self.assertRaises(ValueError):
            M["corners"]([(0,0),(1,0),(0,1)])

    def test_recovery_counts_are_distinct_from_identities(self):
        read = M["read"]
        rows = M["summarize"](*(read("recovery/"+s+".csv")
                                for s in ("pairings","curves","ties","blocks","sensitivity")))
        self.assertEqual([r["initial"] for r in rows], [2380,1077])
        for r in rows:
            self.assertEqual((r["forced"], r["unique_three"], r["unique_calls"]), (2614,2528,2570))
            self.assertEqual((r["call_assignments"],r["shared_pairs"]), (9081072,4))
            self.assertEqual(r["vertices"], 3557)
            self.assertEqual((r["gap_min"],r["gap_max"]), (51,54))
            self.assertGreater(float(r["min_candidate"]), .92)
        areas = {r["table"]:int(r["twice_area"]) for r in read("recovery/curves.csv")}
        for k, path in [("vote", "rounding/vote_log.csv"), ("ps","../lineage/psnp/summary.csv")]:
            log, = read(path)
            self.assertEqual(areas[k],2*int(log["wins"])+int(log["ties"]))


if __name__ == "__main__":
    unittest.main()
