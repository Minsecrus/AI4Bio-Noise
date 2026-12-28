"""Independent arithmetic and join checks on anonymous H024 public-data extracts."""
import csv
from collections import Counter
from itertools import combinations, product
from pathlib import Path
from statistics import mean
import subprocess
import sys
import unittest

BASE = Path(__file__).resolve().parents[1]/"propositions/H024-later-evidence"
sys.path.insert(0, str(BASE))
try:
    import freeze
    import evidence
    # Load the script with a distinct module name to avoid collisions with other studies.
    import runpy
    analysis = runpy.run_path(str(BASE/"analyze.py"))
finally:
    sys.path.pop(0)


def read(name):
    with (BASE / (name+".csv")).open(encoding="utf8", newline="") as f:
        return list(csv.DictReader(f))


class LaterEvidence(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.rows, _ = freeze.frozen()
        cls.cases = read("results/candidates")
        cls.hits = {int(r["id"]): r for r in read("data/matches")}
        cls.comparisons = {(r["rule"],r["endpoint"],r["subset"]):r
                           for r in read("results/comparisons")}

    def test_recompute(self):
        subprocess.run([sys.executable,"-B","-X","utf8",str(BASE/"analyze.py"),"--check"],
                       check=True, capture_output=True)

    def test_thresholds_and_tied_wt(self):
        v = (0.,0.,0.,.1,.1,.1)
        self.assertEqual(freeze.decisions(v,10)[:3],[0,1,0])
        self.assertEqual(freeze.decisions((0,0,0,.9,.8,.7),9)[:5],[0,0,0,1,1])
        self.assertEqual(freeze.decisions((.8,.7,.9,0,0,.1),10)[5],1)
        scores = [(False,1,(.6,.6,.6,.6,.6,.6),10),(False,1,(0,0,0,.6,.6,.6),10)]
        self.assertEqual([r["wt"] for r in freeze.make_rows(scores)], [1,0])

    def test_frozen_cohort(self):
        unmarked = [r for r in self.rows if not r["old"]]
        self.assertEqual(len(unmarked),60794)
        self.assertEqual(sum(r["lower"]>=10 for r in unmarked),17123)
        self.assertEqual([sum(r[t] for r in unmarked) for t in freeze.RULES],[206,1185,63,435,1148,43,206])
        self.assertEqual({int(r["id"]) for r in self.cases},{r["id"] for r in unmarked if r["primary"]})
        self.assertEqual(Counter(freeze.strata(r) for r in unmarked if r["primary"]),
                         Counter(freeze.strata(r) for r in unmarked if r["wt"]))
        self.assertFalse(any(r["old"] and any(r[t] for t in freeze.RULES) for r in self.rows))

    def test_weighting_without_using_generated_strata(self):
        seen = Counter()
        positive = Counter()
        expected = []
        for r in self.rows:
            key = r["context"],r["lower"]
            if not r["primary"] and not r["old"] and r["lower"]>=10:
                seen[key] += 1
                positive[key] += r["id"] in self.hits
        for c in self.cases:
            key = int(c["context"]),int(c["lower"])
            expected.append(positive[key]/seen[key])
        found = [r for r in self.cases if int(r["id"]) in self.hits]
        self.assertEqual((len(found),sum(positive.values()),sum(seen.values())),(33,157,16917))
        self.assertEqual(len({r["s3_gene"] for r in found}),33)
        self.assertAlmostEqual(mean(expected),float(self.comparisons["primary","listed","all"]["weighted"]))
        self.assertAlmostEqual((len(found)/len(expected))/mean(expected),10.61032052966)
        self.assertEqual(sum(r["id"] in self.hits and r["wt"] for r in self.rows),15)

    def test_replicates_and_ambiguity(self):
        positive = set()
        for i,r in self.hits.items():
            w,k = [[float(r[a+str(j)]) for j in (1,2,3)] for a in ("w","k")]
            strong = mean(w)>max(3,3*mean(k))
            self.assertEqual(strong,int(r["by_mean"]))
            if strong and all(x>y for x,y in product(w,k)):
                positive.add(i)
        cases = [r for r in self.cases if int(r["id"]) in positive]
        self.assertEqual(len(cases),30)
        self.assertEqual(sum(r["ge"]==r["gt"]=="1" for r in cases),23)
        self.assertEqual(sum(r["time"]==r["pc"]=="1" for r in cases),19)
        self.assertEqual(sum(r["ge"]==r["gt"]==r["time"]==r["pc"]=="1" for r in cases),14)
        self.assertEqual(sum(r["near"]=="0" for r in cases),25)

    def test_incomplete_mapping_is_not_a_negative(self):
        for t,counts in [("time",(54,95,57)),("pho",(7,198,1)),("mi_gene",(46,96,64))]:
            hist = Counter(c[t] for c in self.cases)
            self.assertEqual(tuple(hist[k] for k in ("","0","1")),counts)
        self.assertEqual(sum(r["listed"]=="0" and r["time"]=="1" for r in self.cases),38)
        for r in self.cases:
            if r["time"]:
                self.assertEqual(int(r["time"]),max(int(r[t]) for t in ("t1","t3","t5","t7","t9")))

    def test_interval_edges_and_uniqueness(self):
        x = evidence.Intervals()
        x.add("a","-",999,1010,"ok")
        self.assertFalse(x.at("a","-",999))
        self.assertTrue(x.at("a","-",1000))
        self.assertFalse(x.at("a","-",1011))
        self.assertEqual(evidence.labels(1,"+",x,{1:("a",1010,True)}),{"ok"})
        self.assertFalse(evidence.labels(1,"+",x,{1:("a",1010,False)}))
        word = "A"*51
        keys = {word:(1,False),evidence.reverse(word):(1,True)}
        self.assertEqual(evidence.find_once({"a":"T"*51},keys),{1:("a",26,True)})
        self.assertFalse(evidence.find_once({"a":word,"b":"T"*51},keys))

    def test_exact_tail_reference(self):
        strata = [(6,2,3),(4,3,2)]
        samples = [list(combinations([1]*k+[0]*(n-k),d)) for n,k,d in strata]
        wins = [sum(a)+sum(b) for a,b in product(*samples)]
        for obs in range(7):
            self.assertAlmostEqual(analysis["upper_tail"](strata,obs),mean(x>=obs for x in wins))

    def test_unmatched_strata_excluded_symmetrically(self):
        s = self.comparisons["positive","listed","all"]
        self.assertEqual((s["candidates"],s["compared"]),("1185","1184"))
        s = self.comparisons["primary","listed","called"]
        self.assertEqual((s["candidates"],s["hits"],s["compared"],s["matched_hits"]),
                         ("135","26","134","25"))
