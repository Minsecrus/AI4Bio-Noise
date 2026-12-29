"""Offline consistency checks for H008, H026, H032 and H033."""
from collections import Counter, defaultdict
import csv
import importlib.util
from itertools import combinations
from pathlib import Path
import runpy
from statistics import mean
import unittest

P = Path(__file__).resolve().parents[1] / "propositions"
REPORT = runpy.run_path(str(P / "H008-outcome-visibility/analyze.py"))
ORDER = runpy.run_path(str(P / "H026-training-labels/ordering/analyze.py"))
STRUCTURE = P / "H032-sample-context"
REVISION = P / "H033-revision-direction"


def read(path):
    with path.open(encoding="utf-8-sig", newline="") as f:
        return list(csv.DictReader(f))


class VisibilityTests(unittest.TestCase):
    def test_no_paper_is_not_abstract_omission(self):
        rows = REPORT["join"]()
        self.assertEqual(Counter(r["report"] for r in rows),
                         {"journal":2, "conference":3, "not_located":1})
        self.assertEqual(sum(r["historical_basis"].startswith("original") for r in rows), 4)
        for r in rows:
            self.assertEqual(bool(r["pmid"]), r["report"] == "journal")
            self.assertEqual(r["body"] == "NA", not r["pmid"])
            self.assertEqual(r["abstract"] == "NA", not r["pmid"])
        self.assertTrue(any(r["publication"] and r["publication"] < r["start"] for r in rows))

    def test_zero_denominator_is_missing(self):
        parts = {r["endpoint"]:r for r in read(P / "H008-outcome-visibility/registry/results.csv")
                 if r["nct"]=="NCT04251910" and r["group"]=="OG002"}
        self.assertEqual((parts["PEC"]["n"],parts["PEC"]["value"]),("0",""))
        self.assertEqual(parts["Adverse Events"]["n"],"4")


class VoteTests(unittest.TestCase):
    def test_bounds_and_expectation_against_complete_enumeration(self):
        for n in range(1,8):
            for b in range(n+1):
                for d in range(n-b+1):
                    for c in range(n+1):
                        votes = [b+sum(b<=i<b+d for i in inds) for inds in combinations(range(n),c)]
                        lo,mid,hi = ORDER["bounds"](n,b,d,c)
                        self.assertEqual((lo,hi),(min(votes),max(votes)))
                        self.assertAlmostEqual(mid,mean(votes))

    def test_only_pairing_changes(self):
        actual, candidate = [r for r in ORDER["summarize"](ORDER["read"]("cells.csv"))
                             if r["label"]=="all"]
        for key in ["ps","pc","rf","n","independent_expected"]:
            self.assertEqual(actual[key],candidate[key])
        self.assertEqual(actual["majority"],2113)
        self.assertEqual(candidate["both"]+candidate["split"],2061)
        self.assertEqual(actual["majority"]-candidate["pc_max"],52)


class SampleTests(unittest.TestCase):
    def test_no_variation_controls_and_group_weighting(self):
        ctx = {r["pdb"]:tuple(r[k] for k in ("partners","phosphorylation","ligands"))
               for r in read(STRUCTURE/"data/context.csv")}
        by_protein = defaultdict(list)
        rows = read(STRUCTURE/"dates/flow.csv")
        self.assertEqual(Counter(r["status"] for r in rows),{"before_or_on":178,"after":85,"inconsistent":1})
        for r in rows:
            by_protein[r["gene"]].append(ctx[r["pdb"]])
        self.assertEqual(sum(len(x)==1 for x in by_protein.values()),10)
        flat = {gene for gene, x in by_protein.items() if len(set(x))==1}
        self.assertEqual(len(flat),11)
        delta = {r["gene"]:float(r["gain"]) for r in read(STRUCTURE/"results/reassignment.csv")
                 if r["model"]=="M"}
        self.assertEqual(set(delta),set(by_protein))
        self.assertTrue(all(delta[gene]==0 for gene in flat))
        self.assertAlmostEqual(mean(delta.values()),0.0167349006)
        del delta["CDK2"]
        self.assertAlmostEqual(mean(delta.values()),0.0000818896)

    def test_cdk2_classification_and_date_split(self):
        by_pdb = {r["pdb"]:r["partners"] for r in read(STRUCTURE/"data/context.csv")}
        cd = [r for r in read(STRUCTURE/"dates/flow.csv") if r["gene"]=="CDK2"]
        self.assertEqual(Counter((by_pdb[r["pdb"]]=="none",r["state"]) for r in cd),
                         {(True,"codi"):16,(False,"cidi"):23})
        self.assertEqual(sum(r["status"]=="after" for r in cd),6)


class RevisionTests(unittest.TestCase):
    def test_joint_comparability_in_target_only(self):
        target = [r for r in read(REVISION/"data/distances.csv")
                  if r["region"]=="main" and r["pdb"]!="6GZ3"
                  and int(r["lo"])<=int(r["position"])<=int(r["hi"])]
        self.assertEqual(Counter(r["pdb"] for r in target),
                         {"4MMX":6,"6VU3":24,"6X6T":24,"6XDR":24})
        for r in target:
            self.assertLess(float(r["same"]),min(float(r["prev"]),float(r["next"])))

    @unittest.skipUnless(importlib.util.find_spec("numpy"), "source-backed rotation check needs NumPy")
    def test_align_recovers_rotation_but_not_reflection(self):
        import numpy as np
        align = runpy.run_path(str(REVISION/"analyze.py"))["align"]
        x = np.array([[0.,0,0],[1,0,0],[0,2,0],[0,0,3]])
        y = x[:,[2,0,1]] + [4,5,7]
        np.testing.assert_allclose(align(x,y)(x),y,atol=1e-12)
        mirror = y * [-1,1,1]
        self.assertGreater(np.linalg.norm(align(x,mirror)(x)-mirror),0.1)


if __name__ == "__main__":
    unittest.main()
