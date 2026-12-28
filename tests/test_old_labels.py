"""Independent checks of allocation, replacement and the limits of historical coverage."""
import csv
from collections import Counter, defaultdict
from pathlib import Path
import runpy
import subprocess
import sys
import unittest

BASE = Path(__file__).resolve().parents[1]/"propositions/H025-old-labels"
PREV = BASE.parent/"H024-later-evidence"
sys.path.insert(0,str(BASE))
try:
    model = runpy.run_path(str(BASE/"analyze.py"))
finally:
    sys.path.pop(0)


def read(name,root=BASE):
    with (root/(name+".csv")).open(encoding="utf8",newline="") as f:
        return list(csv.DictReader(f))


class OldLabels(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.rows = {int(r["id"]):r for r in read("data/records")}
        cls.cohort = {int(r["id"]):r for r in read("data/cohort",PREV) if int(r["lower"])>=10}
        cls.hits = {int(r["id"]) for r in read("data/matches",PREV)}
        cls.both = {int(r["id"]) for r in read("data/calls",PREV) if r["ge"]==r["gt"]=="1"}
        cls.rank = sorted(cls.rows,key=lambda i:(-float(cls.rows[i]["gap"]),i))
        cls.marked = {i for i,r in cls.cohort.items() if r["old"]=="1"}
        cls.outside = [i for i in cls.rank if i not in cls.marked]
        cls.history = read("results/tracking")

    def test_offline(self):
        subprocess.run([sys.executable,"-B","-X","utf8",str(BASE/"analyze.py"),"--check"],
                       check=True,capture_output=True)

    def test_same_quotas_and_replacement_order(self):
        self.assertEqual(self.rows.keys(),self.cohort.keys())
        original = {i for i,r in self.cohort.items() if r["primary"]=="1"}
        self.assertEqual(original,set(self.outside[:206]))
        layer = {i:(r["context"],r["lower"]) for i,r in self.cohort.items()}
        quotas = Counter(layer[i] for i in original)
        picked = set()
        for i in self.outside:
            if i not in self.both and quotas[layer[i]]:
                picked.add(i)
                quotas[layer[i]] -= 1
        self.assertEqual((len(quotas),sum(quotas.values())),(48,0))
        for role,ids,expected in [("out",original-picked,26),("kept",original & picked,7),
                                  ("in",picked-original,9)]:
            self.assertEqual(ids,{int(r["id"]) for r in self.history if r["role"]==role})
            self.assertEqual(len(ids & self.hits),expected)
        self.assertFalse(picked & self.both)
        self.assertEqual(len(picked),206)

    def test_conditional_random_reference(self):
        strata = defaultdict(list)
        for i in self.outside:
            r = self.cohort[i]
            strata[r["context"],r["lower"]].append(i)
        expected = next_hits = 0
        for group in strata.values():
            n = sum(self.cohort[i]["primary"]=="1" for i in group)
            if n:
                d = len(set(group[:n]) & self.both)
                expected += len(set(group[:n]) & self.hits)*d/n
                next_hits += len(set(group[n:n+d]) & self.hits)
        ref = read("results/changes")[0]
        self.assertAlmostEqual(expected,float(ref["random_lost"]))
        self.assertEqual(next_hits,11)
        self.assertAlmostEqual(float(ref["random_next"]),33-expected+next_hits)
        self.assertAlmostEqual(float(ref["random_fixed"]),33-expected+9)
        self.assertAlmostEqual(float(ref["tail"]),.375443664)

    def test_stratum_without_enough_replacements(self):
        rows = [dict(id=j,old=0,context=1,lower=10,gap=1-j/10,listed=1,both=int(j<2)) for j in range(3)]
        pieces,ref = model["replace"](rows,2,"both",True)
        self.assertEqual((ref["short"],len(pieces["before"]),len(pieces["after"])),(1,1,1))
        self.assertEqual(pieces["after"],rows[2:])

    def test_all_allocations_and_budgets(self):
        old = [i for i in self.rank if i in self.marked]
        self.assertEqual((len(old),len(self.outside)),(158,17123))
        table = read("results/allocations")
        self.assertEqual(len(table),64+159+159)
        for r in table:
            n,k = int(r["n"]),int(r["old"])
            x,y = len(set(old[:k])&self.hits),len(set(self.outside[:n-k])&self.hits)
            self.assertEqual((x,y,x+y),tuple(int(r[t]) for t in ("old_hits","outside_hits","listed")))
        q = {r["bonus"]:r for r in read("results/policies") if r["n"]=="206"}
        self.assertEqual([(q[v]["old"],q[v]["old_hits"],q[v]["outside_hits"]) for v in ("0","first")],
                         [("29","19","31"),("158","66","13")])

    def test_early_records_and_missingness(self):
        checks = {r["item"]:int(r["n"]) for r in read("data/checks")}
        self.assertEqual(sum(v for k,v in checks.items() if k.startswith("old_final_")),61163)
        self.assertEqual((checks["s4_rows"],checks["s4_exact"],checks["same_as_reference"]),(120886,0,466))
        s = [r for r in self.history if r["role"]=="out" and r["listed"]=="1"]
        self.assertEqual(Counter(r["window"] for r in s),{"":8,"0":8,"1":10})
        self.assertEqual(sum(r["peak100"]=="1" for r in s),6)
        self.assertEqual(sum(r["peak"]=="1" for r in s),0)
        self.assertEqual(sum(r["method"]=="1" for r in s),3)
        self.assertTrue(all(r["peak100"]==r["higher"]=="1" for r in s if r["method"]=="1"))
        for r in self.history:
            self.assertEqual(r["comparable"]=="0",r["window"]=="")
            self.assertEqual(bool(r["ratio"]),r["window"]=="1")
            if r["ratio"]:
                self.assertEqual(float(r["ratio"])>=2,r["twice"]=="1")
                self.assertEqual(float(r["ratio"])>=1.75,r["method"]=="1")
                self.assertEqual(float(r["ratio"])<1,r["reverse_mean"]=="1")
        self.assertEqual(sum(r["primary"]==r["lower_all"]=="1" for r in self.history),1)

    def test_localization_uses_one_per_window(self):
        groups = defaultdict(list)
        for i in self.outside:
            if self.rows[i]["region"]!="0":
                groups[self.rows[i]["region"]].append(i)
        eligible = {k:v for k,v in groups.items() if len(v)>1}
        p = [r for r in read("results/picks") if r["area"]=="all" and r["endpoint"]=="listed"]
        self.assertEqual(set(eligible),{r["region"] for r in p})
        pairs = Counter()
        for r in p:
            group = eligible[r["region"]]
            wt = min(group,key=lambda i:(-float(self.rows[i]["wt_mean"]),i))
            self.assertEqual((group[0],wt),(int(r["gap_id"]),int(r["wt_id"])))
            pairs[group[0] in self.hits,wt in self.hits] += 1
        self.assertEqual(pairs,{(True,True):12,(True,False):1,(False,True):5,(False,False):251})
        self.assertEqual(sum(map(len,eligible.values())),648)
        self.assertEqual(len(set(self.outside)&self.hits),190)
