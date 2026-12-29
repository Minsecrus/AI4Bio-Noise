"""H034 tests with artificial cases and published aggregate counts only."""
from contextlib import redirect_stdout
from fractions import Fraction as F
from io import StringIO
from itertools import combinations, product
from pathlib import Path
import runpy
import unittest

HERE = Path(__file__).resolve().parents[1]/"propositions/H034-independent-review/heldout"
study = runpy.run_path(str(HERE/"analyze.py"))
rank, metrics, A = (study[k] for k in ("rank", "metrics", "A"))


class HeldoutTest(unittest.TestCase):
    def test_visit_before_stratum_and_test_only(self):
        cases = {x:{"Patient ID":p, "Follow-up #":v, "Set Id":"test",
                    A["MASS"]:answer, "Finding Labels":"Mass"}
                 for x, p, v, answer in (("x", "a", "10", "NO"), ("y", "a", "2", "YES"),
                                         ("z", "b", "0", "NO"))}
        old = {i:{"fold":"test", "Nodule":int(i=="x"), "Mass":int(i=="z")} for i in cases}
        pred = {i:{"prob_Nodule":"0.2", "prob_Mass":"0.8"} for i in reversed(cases)}
        first = study["first_visits"](cases)
        self.assertEqual(first, {"y", "z"})
        rows = list(study["pool"](cases, old, pred, A["MASS"]))
        self.assertEqual([(k, y, str(s), d) for k, y, (p, s, d) in rows if k in first],
                         [("y", 0, "0.8", 1), ("z", 1, "0.8", 1)])
        for target, col, value in [(cases, "Set Id", "val"), (old, "fold", "train"),
                                   (cases, A["MASS"], "")]:
            before = target["x"][col]
            target["x"][col] = value
            with self.assertRaises(ValueError):
                list(study["pool"](cases, old, pred, A["MASS"]))
            target["x"][col] = before

    def test_empty_and_small(self):
        for n in range(4):
            stats = metrics(rank([(i, i, 1) for i in range(n)], 0))
            self.assertIsNone(stats["gap"])
            self.assertIsNone(stats["selected_rate"])
            self.assertEqual((stats["k"], stats["hits"], stats["missed"]), (0, 0, n))
        with self.assertRaises(ValueError):
            metrics({**rank([], 0), "tie_hits":1})

    def test_tied_quota_both_directions_exhaustive(self):
        scores = [1, 1, 1, 2, 3, 3, 3, 4]
        for ys in product((0, 1), repeat=8):
            rows = list(zip(range(8), scores, ys))
            for old, choices in [(0, [(4, 7), (5, 7), (6, 7)]), (1, [(0, 1), (0, 2), (1, 2)])]:
                hits = [ys[i]+ys[j] for i, j in choices]
                out = metrics(rank(rows, old))
                self.assertEqual(out["hits"], F(sum(hits), 3))
                self.assertEqual((out["min_hits"], out["max_hits"]), (min(hits), max(hits)))
                self.assertEqual(out["missed"]+out["hits"], sum(ys))
                self.assertEqual(out, metrics(rank(rows[::-1], old)))

    def test_exact_tails(self):
        for n in range(1, 10):
            for k in range(n+1):
                for d in range(n+1):
                    hits = [sum(i < d for i in subset) for subset in combinations(range(n), k)]
                    for h in set(hits):
                        p = F(sum(x >= h for x in hits), len(hits))
                        self.assertEqual(study["upper_tail"](n, d, k, h), p)
        with self.assertRaises(ValueError):
            study["upper_tail"](4, 1, 3, 2)

    def test_holm_order_and_bounds(self):
        p = dict(z=F(9,10), a=F(1,100), x=F(11,1000), b=F(1,100))
        self.assertEqual(study["holm"](p), dict(a=F(1,25), b=F(1,25), x=F(1,25), z=F(9,10)))
        self.assertEqual(study["holm"]({1:F(3,4), 2:F(4,5)}), {1:1, 2:1})

    def test_counterfactual_vs_literal_flips(self):
        for truth in product((0, 1), repeat=8):
            parts, after, reviewed = [], 0, 0
            for old in (0, 1):
                seq = truth[4*old:4*(old+1)]
                parts.append(metrics(rank([(i, i, int(y!=old)) for i, y in enumerate(seq)], old)))
                for i, y in enumerate(seq):
                    change = i == (0 if old else 3)
                    after += (old ^ change) != y
                    reviewed += (not change and old != y)
            policy = study["policy"](parts)
            self.assertEqual((policy["after_flip"], policy["after_review"]), (after, reviewed))
            self.assertEqual(policy["net_removed_by_flip"], policy["before"]-after)

    def test_drop_all_visits_and_recompute_quota(self):
        rows = [(i//2, i, int(i>=6)) for i in range(8)]
        r = study["drop_patient"](rows, 0, range(5))
        self.assertEqual((r["deletions"], r["positive"], r["min_gap"], r["max_gap"]),
                         (5, 4, "0.00000000", "1.00000000"))

    def test_reader_overlap_by_enumeration(self):
        # Each tuple is a fictitious patient, male, age <=49, scored.
        rows = [("a", 1, 1, 1), ("a", 1, 0, 1), ("b", 1, 0, 0), ("c", 0, 0, 0),
                ("d", 1, 0, 1), ("d", 1, 0, 1), ("d", 1, 1, 1), ("e", 1, 1, 0)]
        expected = [0]*4
        for ids in combinations(range(len(rows)), 3):
            if (all(rows[i][1] for i in ids) and sum(rows[i][2] for i in ids) == 1
                    and len({r[0] for i, r in enumerate(rows) if i not in ids}) == 4):
                expected[sum(rows[i][3] for i in ids)] += 1
        self.assertEqual(study["possible_triples"](rows), expected)

    def test_saved_aggregates_and_recoding(self):
        with redirect_stdout(StringIO()):
            study["main"](True, False)
        def read(name):
            return A["records"](HERE/"results"/(name+".csv"))
        data = {(r["task"], r["scope"], r["old"]):r for r in read("strata")}
        test = data[A["MASS"], "all", "0"]
        self.assertEqual([test[x] for x in ("k", "hits", "missed", "hit_patients")], ["90","18","15","16"])
        self.assertEqual(data[A["PTX"], "one_per_patient", "1"]["p_holm"], "0.36263736")
        self.assertEqual([(r["before"], r["after_review"], r["after_flip"]) for r in read("actions")],
                         [("51","22","94"), ("19","10","45"), ("46","22","99"), ("24","10","40")])
        self.assertEqual([(r["to_nonpositive_gap"], r["to_holm_above_005"]) for r in read("recoding")
                          if r["scope"] == "one_per_patient"], [("6","2"), ("4","0"), ("8","3"), ("11","1")])


if __name__ == "__main__":
    unittest.main()
