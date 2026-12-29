"""Test constraints on alignment separately from evidence of row identity."""
from pathlib import Path
import runpy
import unittest


BASE = Path(__file__).resolve().parents[1] / "propositions/H026-training-labels/lineage/psnp"
audit = runpy.run_path(str(BASE / "analyze.py"))
read = audit["read"]


class PSNPHistory(unittest.TestCase):
    def test_printed_counts(self):
        rows = read("folds.csv")
        self.assertEqual([int(r["fold"]) for r in rows if r["experiment_hits"] == r["correct"]], [2,8])
        self.assertEqual(sum(r["other_hits"] == r["correct"] for r in rows), 10)
        summary, = read("summary.csv")
        audit["verify_summary"](rows, summary)
        self.assertEqual([int(float(summary[k])) for k in audit["FIELDS"]], [979,328,344,963])
        with self.assertRaises(ValueError):
            audit["verify_summary"](rows, dict(summary, ties=0))

    def test_auc_ties(self):
        self.assertEqual(audit["auc_pairs"]([1,2,2], [1,1,2]), (4,4))
        summary, = read("summary.csv")
        self.assertAlmostEqual((1348342+110/2)/1307**2, float(summary["auc"]), 14)

    def test_block_orders(self):
        folds = read("folds.csv")
        anchors = read("duplicates.csv")
        tried, valid = audit["orderings"](folds, anchors)
        self.assertEqual(tried, 30240)
        self.assertEqual([(r["order"], r["retained"]) for r in valid], [
            ("1 2 3 4 5 6 7 8 9 10", 1), ("1 2 3 4 5 7 6 8 9 10", 0)])
        _, weaker = audit["orderings"](folds, [a for a in anchors if a["fold"] != "6"])
        self.assertEqual(sum(r["retained"] for r in weaker), 2)

    def test_relax_within_fold(self):
        limits = audit["within_folds"](read("../../data/records.csv"))
        self.assertEqual([sum(r[k] for r in limits) for k in
                          ("n","called","listed","actual","minimum","maximum")], [1233,333,12,12,0,12])
        toy = [dict(fold="1", label="0", call1=d, listed=h) for d,h in [(1,1),(1,0),(0,1)]]
        first = audit["within_folds"](toy)[0]
        self.assertEqual((first["minimum"], first["maximum"]), (1,2))
