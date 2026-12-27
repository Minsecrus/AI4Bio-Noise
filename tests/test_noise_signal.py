"""Independent checks on paired published outputs. No raw sources required."""
import csv
from math import fsum
from pathlib import Path
import subprocess
import sys
import unittest

ROOT = Path(__file__).resolve().parents[1] / "propositions"
H21 = ROOT / "H021-anomaly-evidence"
H22 = ROOT / "H022-error-information"


def load(file):
    with file.open(encoding="utf-8", newline="") as f:
        return list(csv.DictReader(f))


class EvidenceTests(unittest.TestCase):
    def test_replay(self):
        for p in [H21,H22]:
            with self.subTest(case=p.name):
                subprocess.run([sys.executable,"-B","-X","utf8",str(p/"analyze.py"),"--check"],
                               capture_output=True,check=True)

    def test_observations(self):
        raw = load(H21/"data/observations.csv")
        result = load(H21/"results/contrasts.csv")
        self.assertEqual(len(result),10)
        self.assertEqual(len(raw),len(result))
        for r,y in zip(raw,result):
            a,b = (float(r[f"n_{k}"])/float(r[f"d_{k}"]) for k in "ab")
            self.assertAlmostEqual(100*(a-b),float(y["gap_pp"]),7)
            self.assertAlmostEqual(a/b,float(y["ratio"]),7)
        self.assertEqual(float(result[6]["gap_pp"]),32)
        self.assertEqual([r["case"] for r in load(H21/"data/cases.csv")],["5","10","11","28","119"])

    def test_matched_brier_and_rank(self):
        rows = load(H22/"data/paired.csv")
        self.assertEqual(len(rows),194)
        a,b = [{r["pair"]:r for r in rows if r["state"]==s} for s in ("0","1")]
        self.assertEqual(set(a),set(b))
        self.assertEqual(len(a),97)
        self.assertTrue(all(a[i]["ref"]==b[i]["ref"] for i in a))
        results = load(H22/"results/positions.csv")
        self.assertEqual(len(results),90)
        for row in results:
            scope, key = row["scope"], row["arm"]
            def keep(r):
                if scope.startswith("except_"):
                    return scope[7:] != r["ref"]
                return scope in ("all", r["ref"])
            sub = [r for r in rows if keep(r)]
            loss = fsum((float(r[key])-float(r["state"]))**2 for r in sub)/len(sub)
            rank = sum(float(a[i][key]) < float(b[i][key]) for i in a if keep(a[i]))
            self.assertAlmostEqual(loss,float(row["brier"]),8)
            self.assertAlmostEqual(loss,float(row["offset"])+float(row["separation"]),8)
            self.assertEqual(rank,int(row["ranked"]))
        self.assertEqual([r["ranked"] for r in results[:2]],["49","96"])
        self.assertEqual([r["wrong"] for r in results[:2]],["91","20"])

    def test_loss_reconstruction_and_best_scale(self):
        src = load(H22/"data/moments.csv")
        for r in load(H22/"results/repeats.csv"):
            group = [m for m in src if m["min_depth"]==r["depth"]]
            n = len(group)*int(r["n"])
            self.assertEqual(len(group),9)
            def loss(scale):
                return fsum(float(m["target_sq"])+scale**2*float(m["estimate_sq"])
                            - 2*scale*float(m["cross"]) for m in group)/n
            a = float(r["posthoc_scale"])
            self.assertAlmostEqual(loss(1),float(r["diff_mse_site"]),8)
            self.assertAlmostEqual(1-loss(a)/loss(0),float(r["posthoc_max_gain"]),9)
            self.assertLess(loss(a),min(loss(0),loss(1),loss(a-.01),loss(a+.01)))
            self.assertEqual(int(r["wins_vs_zero"]),0)
            self.assertLess(float(r["context_depth"]),int(r["triple"]))
        self.assertEqual([int(v["n"]) for v in load(H22/"results/repeats.csv")],[61163,29853,17281])

    def test_transfer_bound(self):
        rec = load(H22/"results/bound.csv")[0]
        raw = [r for r in load(H22/"data/transfer.csv") if r["min_depth"]=="1"]
        gain = sum(float(r["wt_global_sse"])-float(r["ko_site_sse"]) for r in raw)/len(raw)
        self.assertAlmostEqual(gain,float(rec["sse_reduction"]),5)
        self.assertLess(int(rec["min_improving_sites"])-1,gain)
        self.assertGreaterEqual(int(rec["min_improving_sites"]),gain)
        self.assertAlmostEqual(float(rec["min_outside_share"]),1-363/gain,8)
        top, other, loss = load(H22/"data/contributions.csv")
        self.assertEqual(int(top["n"]), 363)
        self.assertGreaterEqual(float(top["min_gain"]), float(other["max_gain"]))
        self.assertGreater(float(other["min_gain"]), 0)
        self.assertLess(float(loss["max_gain"]), 0)
        remaining = float(other["sum_gain"]) + float(loss["sum_gain"])
        self.assertAlmostEqual(remaining + float(top["sum_gain"]), gain, 8)
        self.assertEqual(int(rec["improving_sites"]), int(rec["n"]) - int(loss["n"]))
        self.assertAlmostEqual(float(rec["sharp_min_outside_share"]), remaining/gain, 8)
        self.assertAlmostEqual(float(rec["sharp_min_remaining_mse_reduction"]), remaining/(61163-363), 8)
        self.assertGreater(float(rec["sharp_min_outside_share"]), float(rec["min_outside_share"]))

    def test_reported_rounding(self):
        for r in load(H22/"results/rednano.csv"):
            self.assertLess(0,float(r["low_round"]))
            self.assertLess(float(r["low_round"]),float(r["gain"]))
            self.assertLess(float(r["gain"]),float(r["high_round"]))
        self.assertEqual(len(load(H22/"results/rednano.csv")),6)


if __name__ == "__main__":
    unittest.main()
