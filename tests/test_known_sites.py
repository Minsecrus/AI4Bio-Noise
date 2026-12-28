"""H023 cross-checks using published scores and H022 aggregates, no network or NumPy."""
from collections import defaultdict
import csv
from itertools import product
from math import fsum
from pathlib import Path
from statistics import mean
import subprocess
import sys
import unittest

ROOT = Path(__file__).resolve().parents[1]/"propositions"
H23 = ROOT/"H023-known-sites"
H22 = ROOT/"H022-error-information"


def read(file):
    with file.open(encoding="utf8",newline="") as f:
        return list(csv.DictReader(f))


class KnownTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.marked = read(H23/"data/marked.csv")
        cls.detail = read(H23/"results/folds.csv")
        cls.summary = read(H23/"results/summary.csv")

    def test_check(self):
        subprocess.run([sys.executable,"-B","-X","utf8",str(H23/"analyze.py"),"--check"],
                       capture_output=True,check=True)

    def test_merging_and_reference(self):
        reported, code, prose = read(H23/"data/classification.csv")
        self.assertEqual(len(self.marked),369)
        self.assertEqual(int(reported["in_called"])+int(reported["in_other"]),369)
        for rule,inclusive in [(code,True),(prose,False)]:
            def merge(row,arm):
                v = [float(row[arm+str(i)]) for i in (1,2,3)]
                n = sum(x>.5 or (inclusive and x==.5) for x in v)
                return 1 if n==3 else mean(v)
            count = sum(merge(r,"wt")>max(.5,1.5*merge(r,"ko")) for r in self.marked)
            self.assertEqual(count,int(rule["in_called"]))
            self.assertNotEqual(count,int(reported["in_called"]))
        self.assertEqual((code["in_called"],prose["in_called"]),("114","113"))

    def test_blind_selection_and_baselines(self):
        ref = {(r["cut"],r["selection"]):r for r in read(H23/"results/context.csv")}
        by_group = defaultdict(list)
        for r in self.detail:
            if r["group"]!="marked":
                continue
            w,k = "wt"+r["wt_out"],"ko"+r["ko_out"]
            old_w = ["wt"+str(i) for i in (1,2,3) if "wt"+str(i)!=w]
            old_k = ["ko"+str(i) for i in (1,2,3) if "ko"+str(i)!=k]
            required = old_w+old_k+([w,k] if r["selection"]=="all_six" else [])
            part = [s for s in self.marked if all(int(s["n_"+i])>=int(r["cut"]) for i in required)]
            self.assertEqual(len(part),int(r["n"]))
            x = [(float(s[old_w[0]])+float(s[old_w[1]])-float(s[old_k[0]])-float(s[old_k[1]]))/2
                 for s in part]
            y = [float(s[w])-float(s[k]) for s in part]
            m = mean(x)
            for key,pred in [("zero",[0]*len(part)),("site",x),("uniform",[m]*len(part))]:
                self.assertAlmostEqual(float(r[key]),mean((a-b)**2 for a,b in zip(pred,y)),places=10)
            xs = defaultdict(list)
            for s,e in zip(part,x):
                xs[s["context"]].append(e)
            centers = {key:mean(items) for key,items in xs.items()}
            for s,t,e in zip(part,y,x):
                c = centers[s["context"]]
                by_group[r["cut"],r["selection"]].append(((c-t)**2,((c+e)/2-t)**2))
        for key,items in by_group.items():
            for metric,values in zip(("context","half"),zip(*items)):
                self.assertAlmostEqual(mean(values),float(ref[key][metric]),places=10)

    def test_all_sites_match_h022(self):
        prior = read(H22/"results/repeats.csv")
        for cut in ("1","5","10"):
            part = {r["group"]:r for r in self.summary if r["cut"]==cut and r["selection"]=="all_six"}
            old = next(r for r in prior if r["depth"]==cut)
            for key,source in (("zero","diff_mse_zero"),("uniform","diff_mse_global"),("site","diff_mse_site")):
                self.assertAlmostEqual(float(part["all"][key]),float(old[source]),places=9)
                if key!="uniform":
                    pooled = fsum(float(part[g][key])*int(part[g]["min_n"]) for g in ("marked","unmarked"))
                    self.assertAlmostEqual(pooled/int(old["n"]),float(old[source]),places=9)
            self.assertEqual(part["unmarked"]["beat_zero"],"0")
        self.assertEqual(len(self.detail),117)
        self.assertEqual(len(self.summary),13)

    def test_delete_six_extremes(self):
        for r in read(H23/"results/sensitivity.csv"):
            gains = []
            for v in self.marked:
                if min(int(x) for k,x in v.items() if k.startswith("n_"))<int(r["cut"]):
                    continue
                w,k = [[float(v[p+str(i)]) for i in (1,2,3)] for p in ("wt","ko")]
                deltas = [a-b for a,b in product(w,k)]
                # The remaining two means have difference (3*grand_delta - heldout_delta)/2.
                m = mean(deltas)
                gains.append(mean(y*y-2.25*(y-m)**2 for y in deltas))
            self.assertAlmostEqual(fsum(sorted(gains)[:-6]),float(r["without_top6"]),places=8)
            self.assertAlmostEqual(fsum(sorted(gains)[6:]),float(r["without_bottom6"]),places=8)

    def test_matching_and_contribution(self):
        rows = read(H23/"data/strata.csv")
        self.assertEqual(sum(int(r["n_marked"]) for r in rows),369)
        self.assertTrue(all(int(r["n_unmarked"])>0 for r in rows))
        for r in rows:
            for item in ("delta","wt","ko"):
                self.assertTrue(0<=int(r[item+"_wins2"])<=2*int(r["n_marked"])*int(r["n_unmarked"]))
        a,b,c = [float(r["wt_sse_saved"]) for r in self.summary if r["cut"]=="1"]
        self.assertAlmostEqual(a+b,c,places=6)
        self.assertAlmostEqual(c,float(read(H22/"results/bound.csv")[0]["sse_reduction"]),places=5)

    def test_refitted_mean_bounds(self):
        for r in read(H23/"results/deletion.csv"):
            group = [a for a in self.marked if min(int(x) for k,x in a.items() if k.startswith("n_"))>=int(r["cut"])]
            drop = r["example_ids"].split()
            self.assertEqual(len(set(drop)),6)
            after,linear,b,c = [],[],[],[]
            for wt,ko in product((1,2,3),repeat=2):
                def old(row,prefix,omit):
                    return mean(float(row[prefix+str(i)]) for i in (1,2,3) if i!=omit)
                xs = [old(a,"wt",wt)-old(a,"ko",ko) for a in group]
                ys = [float(a["wt"+str(wt)])-float(a["ko"+str(ko)]) for a in group]
                u,v = mean(xs),mean(ys)
                p = mean(x for x,row in zip(xs,group) if row["id"] not in drop)
                after.append(sum((y-p)**2-(y-x)**2 for x,y,row in zip(xs,ys,group) if row["id"] not in drop))
                # Alternative expression a = 2(X-Xbar)(Y-Ybar) - (X-Xbar)^2.
                linear.append([2*(x-u)*(y-v)-(x-u)**2 for x,y in zip(xs,ys)])
                b.append([(y-v)**2 for y in ys])
                c.append([(x-u-y+v)**2 for x,y in zip(xs,ys)])
            def sorted_means(vectors):
                return sorted(map(mean,zip(*vectors)))
            a = sorted_means(linear)
            ratio = 6/(len(group)-6)
            self.assertAlmostEqual(float(r["example"]),mean(after),places=8)
            self.assertAlmostEqual(float(r["lower"]),sum(a[:-6])-ratio*sum(sorted_means(b)[-6:]),places=8)
            self.assertAlmostEqual(float(r["upper"]),sum(a[6:])+ratio*sum(sorted_means(c)[-6:]),places=8)
            if r["cut"]=="10":
                self.assertGreater(float(r["guaranteed_gain_fraction"]),.0617)
            if r["cut"]=="5":
                self.assertLess(mean(after),0)

    def test_bound_small_exhaustive(self):
        # All 93 possible deletions of 0 to 3 among 8 records, with a new mean each time.
        code = """
from analyze import deletion_bound
from itertools import combinations
from statistics import mean
import math
for start in (1,3,9):
    rows = [[(math.sin(i+j),math.cos(start*i-j)) for j in range(4)] for i in range(8)]
    bounds, _ = deletion_bound(rows,3)
    for q in range(4):
        for mask in combinations(range(8),q):
            losses = []
            for col in zip(*(r for i,r in enumerate(rows) if i not in mask)):
                avg = mean(x for x,y in col)
                losses.append(sum((y-avg)**2-(y-x)**2 for x,y in col))
            assert bounds['lower']-1e-10 <= mean(losses) <= bounds['upper']+1e-10
"""
        subprocess.run([sys.executable,"-B","-X","utf8","-c",code],cwd=H23,check=True)


if __name__=="__main__":
    unittest.main()
