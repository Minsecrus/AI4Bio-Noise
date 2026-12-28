"""Offline checks for retrospective H028 comparisons and public-figure denominators."""
from collections import Counter
from itertools import product
from pathlib import Path
import runpy
import unittest

H = Path(__file__).resolve().parents[1] / "propositions/H028-conditions"
M = runpy.run_path(str(H / "analyze.py"))
G, D = M["google"], M["extra"]


class Conditions(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.rows = M["load_records"]()
        cls.tables = M["calculate"](cls.rows)
        cls.tables.update(D["diagnostic"](cls.tables, M["grouped"]))
        cls.tables.update(G["audit"](H/"data", None, M["read"], False))

    def test_offline_replay(self):
        for key, table in self.tables.items():
            with self.subTest(key=key):
                M["save"](H/"results"/(key+".csv"), M["decimal_rows"](table), True)

    def test_keys_and_paper_holdout(self):
        self.assertEqual(len(self.rows), 3285)
        self.assertEqual(len({(r["protein"], r["pdb"]) for r in self.rows}), len(self.rows))
        for year in (2019, 2021, 2023):
            old, new = M["split"](self.rows, year)
            self.assertFalse({r["paper"] for rs in old.values() for r in rs} &
                             {r["paper"] for rs in new.values() for r in rs})
        rows = [dict(protein="a", paper="p", released="2021-12-31"),
                dict(protein="b", paper="p", released="2022-01-01")]
        self.assertFalse(M["split"](rows, 2021)[1])
        self.assertEqual([r["entries"] for r in self.tables["coverage"]], [3285, 2741, 539, 264])
        test = self.tables["predictions"]
        self.assertEqual((len({r["protein"] for r in test}), len({r["paper"] for r in test})), (31, 121))

    def test_missing_and_boundary(self):
        a = dict(seq="x", growth=(7., 290., "M"), lattice=("1", 100., 90., 80., 90., 90., 90.))
        b = dict(seq="x", growth=(7.5, 295., "M"), lattice=("1", 103., 90., 80., 92., 90., 90.))
        c = dict(seq="", growth=None, lattice=None)
        self.assertEqual(M["matches"](a, b), (True, True, True))
        self.assertEqual(M["matches"](c, c), (False, False, False))
        d = dict(seq="y", growth=(7.5, 295., "N"), lattice=("2", 100., 90., 80., 90., 90., 90.))
        self.assertEqual(M["matches"](a, d), (False, False, False))
        self.assertEqual(M["matches"](a, dict(b, lattice=("1", 103.1, 90., 80., 92., 90., 90.)))[2], False)

    def test_no_outcome_in_forecast(self):
        train, new = M["split"](self.rows, 2021)
        for acc in train.keys() & new.keys():
            old = train[acc]
            w = M["weights"](old)
            prior = M["distribution"](old, w)
            target = new[acc][0]
            prob, _ = M["predict"](old, w, prior, target)
            masked = {k: target[k] for k in ("seq", "growth", "lattice")}
            self.assertEqual(prob, M["predict"](old, w, prior, masked)[0])
            no_context = dict(seq="", growth=None, lattice=None)
            self.assertTrue(all(v == prior for v in M["predict"](old, w, prior, no_context)[0].values()))
            for p in prob.values():
                self.assertAlmostEqual(sum(p), 1.)
                self.assertGreaterEqual(min(p), 0.)

    def test_equal_paper_mass_and_shuffling(self):
        rows = [dict(state="cidi", paper="p"), dict(state="codi", paper="p"), dict(state="cido", paper="q")]
        w = M["weights"](rows)
        self.assertEqual(w, [.5, .5, 1])
        self.assertEqual(M["distribution"](rows, w), (.25, .5, .25, 0.))
        probs = [(.5, .5, 0, 0), (.6, .4, 0, 0), (.1, .2, .4, .3)]
        actual = M["compare"](rows, w, probs)
        independent = sum(w[i] * w[j] * M["loss"](probs[i], rows[j]["state"])
                          for i, j in product(range(3), repeat=2))/sum(w)**2
        self.assertAlmostEqual(actual["shuffled"], independent)
        for r in self.tables["gains"]:
            self.assertAlmostEqual(r["gain"], r["shift"] + r["within"])

    def test_dependent_proteins_and_weights(self):
        linked = M["components"]({"x": ["a"], "y": ["a", "b"], "z": ["b"], "k": ["c"]})
        self.assertEqual(linked["x"], linked["z"])
        self.assertNotEqual(linked["x"], linked["k"])
        self.assertEqual(len({r["cluster"] for r in self.tables["proteins"]}), 23)
        for scenario, i in [("main", 0), ("entry", 3)]:
            for d in self.tables["gains"]:
                if d["scenario"] == scenario and d["step"] in {"AB", "BC"}:
                    self.assertAlmostEqual(self.tables["weights"][i][d["step"]], d["gain"])
        sizes = Counter(r["protein"] for r in self.tables["predictions"])
        self.assertEqual(sum(sizes.values()), 264)
        self.assertTrue(all(sizes[p["protein"]] == p["entries"] for p in self.tables["proteins"]))

    def test_identical_inputs_distinct_states(self):
        records = {r["pdb"]: r for r in self.tables["predictions"] if r["pdb"] in {"7Y4U", "9IVB"}}
        a, b = records["7Y4U"], records["9IVB"]
        self.assertNotEqual(a["state"], b["state"])
        self.assertNotEqual(a["paper"], b["paper"])
        for k in M["STATES"]:
            self.assertEqual(a["B_"+k], b["B_"+k])
        observed = {r["pdb"]: r for r in self.rows if r["pdb"] in records}
        self.assertEqual(M["matches"](*observed.values()), (True, True, False))
        self.assertEqual(len(self.tables["same_conditions"]), 132)
        self.assertEqual(sum(r["states"] > 1 for r in self.tables["same_conditions"]), 16)

    def test_swap_and_transition(self):
        x = dict(state="x", A_x=.8, A_y=.2)
        y = dict(state="y", A_x=.3, A_y=.7)
        self.assertEqual(D["win"](x, y, "A"), 1)
        self.assertEqual(D["win"](dict(x, state="y"), dict(y, state="x"), "A"), 0)
        self.assertEqual(D["win"](x, dict(x, state="y"), "A"), .5)
        self.assertEqual(len(self.tables["cross_paper"]), 10)
        self.assertTrue(all(r["A_tie"] == 1 for r in self.tables["cross_paper"]))
        self.assertEqual(sum(r["entry_pairs"] for r in self.tables["cross_paper"]), 1085)
        for r in self.tables["transitions"]:
            self.assertEqual(sum(r[k] for k in ("correct_both", "improved", "worsened", "wrong_both")), 264)

    def test_casp_missing_not_zero(self):
        values = self.tables["casp_scores"]
        self.assertEqual(len(values), 15)
        self.assertEqual([(r["target"], r["difference"]) for r in values if r["baseline"] == ""], [("H2424", "")])
        all_pairs, cases, others = self.tables["casp_summary"]
        self.assertEqual([g["pairs"] for g in (all_pairs, cases, others)], [14, 6, 8])
        self.assertAlmostEqual(cases["share_of_total"] + others["share_of_total"], 1)
        self.assertAlmostEqual(all_pairs["mean_change"], all_pairs["agent"] - all_pairs["baseline"])
        self.assertTrue(others["min_1px"] < 0 < others["max_1px"])
        self.assertEqual(others["up"], others["down"])

    def test_kinome_denominators(self):
        afk = [r for r in self.tables["kinome_ranks"] if r["model"] == "afk"]
        self.assertEqual(sum(int(r["sites"]) for r in afk), 250)
        self.assertEqual(sum(int(r["pairs"]) for r in afk), 545)
        self.assertAlmostEqual(afk[0]["relative_decrease"], .27)
        self.assertEqual(afk[1]["relative_decrease"], 0)
        filt, = self.tables["kinome_filter"]
        self.assertAlmostEqual(filt["removed_fraction"], 1689/210592)

    def test_kinome_vector_calibration(self):
        rows = self.tables["kinome_ablations"]
        self.assertEqual(len(rows), 6)
        filt, = [r for r in rows if r["omitted"] == "no_agentic_filter"]
        self.assertEqual(filt["sites"], 617)
        self.assertAlmostEqual(filt["relative_change_pct"], -5.68, places=2)
        for r in rows:
            self.assertTrue(r["lower_pct"] < r["relative_change_pct"] < r["upper_pct"])
        coords = M["read"](H / "data/kinome_fig2c.csv")[0]
        scale = 7.5 / (float(coords["zero"])-float(coords["minus7_5"]))
        self.assertAlmostEqual((float(coords["minus15"])-float(coords["zero"]))*scale, -15, places=2)
