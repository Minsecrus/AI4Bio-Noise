"""Independent checks using no patient records, models, or images."""
from fractions import Fraction as F
from itertools import combinations, product
from pathlib import Path
import runpy
import unittest

HERE = Path(__file__).resolve().parents[1]/"propositions/H034-independent-review"
audit = runpy.run_path(str(HERE/"analyze.py"))


class ReviewTest(unittest.TestCase):
    def test_no_join_by_position(self):
        with self.assertRaisesRegex(ValueError, "repeated"):
            audit["index"]([{"id":"a"}, {"id":"a"}], "id")
        with self.assertRaisesRegex(ValueError, "missing"):
            audit["index"]([{"id":""}], "id")

    def test_protect_expert_test(self):
        sample = {"one": {"Set Id": "test"}}
        with self.assertRaisesRegex(ValueError, "reserved"):
            list(audit["pilot"](sample, {}, {}))
        with self.assertRaisesRegex(ValueError, "reserved"):
            list(audit["sensitivity"](sample, {}, {}))

    def test_ties_and_zero_budget(self):
        self.assertEqual(audit["budget"]([(1,1), (1,0), (0,1)]), (0,None))
        self.assertEqual(audit["budget"]([(3,1), (3,1), (3,0), (2,1)]), (1,F(2,3)))
        x = [(1,0), (2,0), (2,1), (3,1)]
        self.assertEqual(audit["rank_auc"](x), (2,F(7,8)))

    def test_all_two_row_omissions(self):
        for truth in product((0, 1), repeat=8):
            for d in range(3):
                k = (8-d)//4
                hits = [sum([y for i, y in enumerate(truth) if i not in drop][:k])
                        for drop in combinations(range(8), d)]
                self.assertEqual(audit["removal_limits"](truth, d), (k,min(hits),max(hits)))

    def test_aggregate_crosschecks(self):
        self.assertEqual(len(audit["manifest"](False)), 34)
        tables = audit["offline"]()
        self.assertEqual([int(r["patients"]) for r in tables["overlap"]], [180,173])
        self.assertEqual([int(r["rated"]) for r in tables["readers"]], [130,154])
        pilot = {(r["task"], r["scope"], r["old"]):r for r in tables["pilot"]}
        r = pilot[audit["MASS"],"all","0"]
        self.assertEqual((r["images"],r["top_yes"],r["rest_yes"]), ("477","20","13"))
        self.assertEqual(pilot[audit["PTX"],"all","0"]["top_yes"], "0")
        self.assertEqual(pilot[audit["PTX"],"one_per_patient","1"]["top_yes"], "")
        self.assertEqual([(int(r["low"]),int(r["high"])) for r in tables["deletions"]],
                         [(20,20),(20,21),(19,21)])


if __name__ == "__main__":
    unittest.main()
