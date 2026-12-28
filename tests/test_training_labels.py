"""Separate historical calls, model disagreements and later observation."""
from collections import Counter, defaultdict
import csv
from math import comb
from pathlib import Path
import runpy
import subprocess
import sys
import unittest

BASE = Path(__file__).resolve().parents[1]/"propositions/H026-training-labels"
model = runpy.run_path(str(BASE/"analyze.py"))


def table(path):
    with (BASE/path).open(encoding="utf8",newline="") as f:
        return list(csv.DictReader(f))


class TrainingLabels(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.rows = model["read"]("records")
        cls.old = model["read"]("history")
        cls.neg = [r for r in cls.rows if r["label"]==0]
        cls.pos = [r for r in cls.rows if r["label"]==1]

    def test_accounting_and_ambiguity(self):
        stats = {r["item"]:int(r["n"]) for r in table("data/checks.csv")}
        self.assertEqual(stats["identical_input_rows"],2614)
        for k,rows in enumerate((self.neg,self.pos)):
            self.assertEqual(len(rows)+stats[f"class_{k}_ambiguous"],stats[f"class_{k}_keys"])
            self.assertEqual(stats[f"class_{k}_excluded_any_s3"],0)
        self.assertEqual((len(self.neg),len(self.pos)),(1233,1306))
        self.assertEqual(sum(r["distance"]>=0 for r in self.pos),1301)
        self.assertFalse(any(r["distance"]>=0 for r in self.neg))
        self.assertEqual(sum(r["listed"] for r in self.pos),sum(r["listed"] for r in self.old))
        self.assertFalse(any(r["listed"] and r["distance"]<0 for r in self.pos))

    def test_sources_and_order(self):
        labels = model["src"]["labelled"]
        with self.assertRaises(ValueError):
            labels([">N1","A"*51])
        checks = table("data/alignment.csv")
        self.assertEqual([int(r["duplicate_scores_equal"]) for r in checks],[2]*5+[0]*3)
        self.assertEqual(float(checks[0]["tied_negative_pairs_excluding_half"]),2)
        self.assertEqual([round(float(r["fold_acc"]),2) for r in checks[:5]],
                         [74.28,73.82,70.07,67.32,65.26])
        self.assertEqual(round(float(checks[-1]["pool_acc"]),2),80.83)
        self.assertEqual([int(r["yes_hit"]) for r in table("data/offsets.csv")],[12,5,2,3,2,3])

    def test_denominators(self):
        for rows,n,expected in [(self.neg,333,(12,10)),(self.pos,978,(381,375))]:
            selected = [r for r in rows if r["call1"]]
            self.assertEqual(len(selected),n)
            self.assertEqual(tuple(sum(r[k] for r in selected) for k in ("listed","strong")),expected)
        self.assertEqual(sum(r["listed"] for r in self.neg if not r["call1"]),0)
        self.assertEqual(sum(r["listed"] for r in self.pos if not r["call1"]),43)
        self.assertEqual(sum(r["listed"] for r in self.neg if r["primary"]),1)
        self.assertEqual(sum(r["listed"] for r in self.neg if r["epi"]),4)
        self.assertEqual(sum(r["gene"]==0 for r in self.neg),613)
        self.assertTrue(all(r["gene"] for r in self.neg if r["listed"]))
        self.assertEqual([sum(r[f"call{i}"]*r["listed"] for r in self.neg)
                          for i in range(1,6)], [12,12,11,8,10])

    def test_rank_and_reference(self):
        estimate = model["compare"](self.neg,"all","listed")
        self.assertAlmostEqual(estimate["tail"],comb(333,12)/comb(1233,12),15)
        self.assertAlmostEqual(estimate["expected"],333*12/1233)
        self.assertEqual(estimate["score_hits"],12)
        self.assertAlmostEqual(estimate["auc"],0.855446355446)
        tied = [{"a":v,"b":h} for v,h in [(1,1),(1,0),(0,0)]]
        self.assertEqual(model["rank_stats"](tied,"a","b",1),(.75,.5))
        g=defaultdict(list)
        for r in self.neg:
            g[tuple(r[k] for k in ("gene","end","context","extended"))].append(r)
        p = 1.
        for rows in g.values():
            k = sum(r["listed"] for r in rows)
            p *= comb(sum(r["call1"] for r in rows),k)/comb(len(rows),k)
        self.assertAlmostEqual(p,7.47265824405e-6,14)
        self.assertEqual(len(g),88)

    def test_other_measures(self):
        self.assertEqual(Counter(r["time"] for r in self.neg),Counter({1:59,0:813,-1:361}))
        self.assertEqual(sum(r["time"]==1 and r["call1"] for r in self.neg),25)
        self.assertEqual(sum(r["bound"]>=0 for r in self.neg),1208)
        self.assertFalse(any(r["bound"]==1 for r in self.neg))
        self.assertEqual(Counter(r["s4"] for r in self.neg if r["s4"]>=0),{0:43,1:5,2:1})
        self.assertFalse(any(r["listed"] and r["s4"]>=0 for r in self.neg))
        self.assertEqual(sum(r["strong"]!=r["alt"] for r in self.rows),0)

    def test_history(self):
        self.assertEqual(len(self.old),1308)
        self.assertEqual(sum(r["s4"]>=0 for r in self.old),199)
        self.assertEqual(max(r["distance"] for r in self.old if r["s4"]==2),41)
        far = [r for r in self.old if r["distance"]>41]
        self.assertEqual((len(far),sum(r["listed"] for r in far),sum(r["strong"] for r in far)),
                         (148,19,17))
        self.assertEqual(sum(r["listed"] for r in far if r["s4"]>=0),2)
        self.assertEqual(sum(r["actual"]>41 for r in self.old),149)
        self.assertEqual(sum(r["peak"] for r in far),10)
        self.assertFalse(any(r["peak"] and r["listed"] for r in far))
        panels = table("data/panels.csv")
        self.assertEqual([r["direct_pct"] for r in panels[:5]],["32","4","32","7","9"])
        self.assertEqual([r["listed"] for r in panels],["0"]*3+["1"]+["0"]*5)
        reviewed = table("results/reviewed.csv")
        self.assertEqual([r["benchmark"] for r in reviewed],[r["benchmark"] for r in panels[5:]])
        self.assertEqual([r["call1"] for r in reviewed],["0","0","","0"])

    def test_reproduce(self):
        subprocess.run([sys.executable,"-B",str(BASE/"analyze.py"),"--check"],check=True,
                       stdout=subprocess.PIPE)


if __name__=="__main__":
    unittest.main()
