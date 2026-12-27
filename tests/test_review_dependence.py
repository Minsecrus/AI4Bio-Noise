"""H019 exact sets, fixed lists, provenance and replay regressions."""
from fractions import Fraction as F
from itertools import combinations, product
from pathlib import Path
import runpy
import unittest

try:
    import numpy as np
except ImportError:
    np = None

H = Path(__file__).resolve().parents[1]/"propositions/H019-review-dependence"
A = runpy.run_path(str(H/"analyze.py"))


class ExactTests(unittest.TestCase):
    def test_independent_matched_budget(self):
        # D varies across triples. Match the realized number of source checks.
        for n in range(1, 7):
            for e in range(n+1):
                choices = list(combinations(range(n), e))
                md = 0
                for triple in product(choices, repeat=3):
                    cnt = [sum(i in group for group in triple) for i in range(n)]
                    md += sum(c >= 2 for c in cnt)*sum(0 < c < 3 for c in cnt)
                self.assertEqual(A["independent_product"](n, e), F(md, len(choices)**3*n*n))

    def test_feasible_triples(self):
        n, e, q = 22, 6, 3
        for t in range(q+1):
            cells = A["patterns"](n, e, q, t)
            self.assertEqual(sum(cells), n)
            for bit in (1, 2, 4):
                self.assertEqual(sum(x for v, x in enumerate(cells) if v & bit), e)
            for mask in (3, 5, 6):
                self.assertEqual(sum(x for v, x in enumerate(cells) if (v & mask) in (0, mask)), n-2*(e-q))
            self.assertEqual(cells[0]+cells[7], n-3*(e-q))
            self.assertEqual(sum(cells[j] for j in (3, 5, 6, 7)), 3*q-2*t)
        for invalid in ((22, 6, 3, 4), (22, 6, 4, 1), (8, 4, 1, 0)):
            with self.assertRaises(ValueError):
                A["patterns"](*invalid)

    def test_permutation_bounds_and_quantiles(self):
        for g, b, s in ((1, 4, 3), (0, 1, 8), (6, 1, 0), (3, 0, 2)):
            n = g+b+s
            for m in range(n+1):
                values = sorted(sum(i < g+b for i in mask)-g for mask in combinations(range(n), m))
                r = A["permutation"](g, b, s, m)
                self.assertEqual(A["bounds"](n, g, s, m), (min(values), max(values)))
                self.assertEqual((r["min_delta"], r["max_delta"]), (min(values), max(values)))
                self.assertEqual(r["q025"], values[(len(values)-1)//40])
                self.assertEqual(r["q975"], values[(39*len(values)-1)//40])
                self.assertAlmostEqual(float(r["p_nonpositive"]), sum(x <= 0 for x in values)/len(values))

    def test_cutoff_and_edge_cases(self):
        r = A["theory"](6144, 39905, 4616)
        self.assertEqual(r["q_min"], 4611)
        self.assertEqual(r["first_t"], 420)
        self.assertEqual(r["pair_gain"], 33761*F(5066, 50665)*F(45599, 50665))
        self.assertGreater(r["share_before"], F(1, 10))
        self.assertLessEqual(r["share_at"], F(1, 10))
        for t in (419, 420):
            delta = F((7599-2*t)*46049, 50665)-6144
            self.assertEqual(delta < 0, t == 420)
        self.assertEqual(A["theory"](80, 0, 0)["wrong_only"], "")
        self.assertEqual(A["theory"](0, 80, 0)["right_only"], "")
        for g, b, s in ((8, 8, 10), (120, 1, 0), (2, 7, 0)):
            self.assertEqual(A["theory"](g, b, s)["q_min"], "")
        with self.assertRaises(ValueError):
            A["theory"](0, 0, 0)


class ReviewTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.groups = A["load"]()
        cls.out = A["analyze"](cls.groups)
        cls.cells = A["combine"](cls.groups[A["PRIMARY"]].values())

    def test_full_results(self):
        for name, rows in self.out.items():
            self.assertEqual(A["table"](rows), (H/f"results/{name}.csv").read_text(encoding="utf8"))
        self.assertEqual(sum(r["reversal"] for r in self.out["theory"]), 24)
        self.assertEqual(sum(len(g) for g in self.groups.values()), 3240)
        for unit, order, count in [(True, False, 8), (False, True, 6), (True, True, 45)]:
            rows = [r for r in self.out["strata"] if bool(r["unit"]) == unit and bool(r["order"]) == order]
            self.assertEqual(sum(r["n"] for r in rows), 50665)
            self.assertEqual(sum(r["reversal"] for r in rows), count)

    def test_primary(self):
        self.assertEqual(A["totals"](self.cells), (6144, 39905, 4616))
        profiles = {r["profile"]: r for r in A["profiles"](6144, 39905, 4616)}
        self.assertEqual(profiles["A"]["delta"], F(-194643643, 50665))
        self.assertEqual(profiles["B"]["delta"], F(38640591, 50665))
        for key in ("A", "B"):
            r = profiles[key]
            self.assertEqual(r["split"], 7599)
            self.assertEqual(r["check_split"] < r["check_random"], key == "B")
        self.assertEqual(profiles["same"]["delta"], A["theory"](6144, 39905, 4616)["single"])

    def test_same_observable_ballots_and_individual_confusions(self):
        for name, expected in (("A", -3611), ("B", 1455)):
            rows = [r for r in self.out["matched"] if r["profile"] == name]
            self.assertEqual([r["total"] for r in rows], [40021, 1033, 1033, 1500, 1033, 1500, 1500, 3045])
            for i in range(3):
                self.assertEqual(sum(r["G"] for r in rows if r["vote"][i] == "0"), 2066)
                self.assertEqual(sum(r["B"] for r in rows if r["vote"][i] == "1"), 3000)
                self.assertEqual(sum(r["S"] for r in rows if r["vote"][i] == "1"), 0)
            self.assertEqual(sum(r["B"]-r["G"] for r in rows if r["vote"].count("1") >= 2), expected)

    def test_pair_tables_fixed_even_within_true_classes(self):
        rows = self.out["conditional"]
        self.assertEqual(len(rows), 1034)
        for x, r in enumerate(rows):
            a, b, c, d = (r[k] for k in ("G000", "G001", "G011", "G111"))
            self.assertGreaterEqual(min(a, b, c, d), 0)
            self.assertEqual((a+b, b+c, c+d), (1033, 1033, 3045))
            self.assertEqual(r["approved_G"]+r["approved_B"], 7545)
            self.assertEqual(r["delta"], 1455-4*x)
        self.assertEqual([rows[x]["delta"] for x in (0, 363, 364, 1033)], [1455, 3, -1, -2677])

    def test_visible_votes(self):
        self.assertEqual(self.cells["B"], [0, 0, 0, 0, 9015, 13022, 6907, 10961])
        self.assertEqual(sum(self.cells["sourceG"][:4]), 507)
        results = {r["method"]: r for r in A["observed"](self.cells)}
        self.assertEqual([r["delta"] for r in results.values()],
                         [0, 33761, 34268, 13061, 19208, 13388, 19457, 7177, 25346, 10089, 2554, -10760])
        r = results["split_three"]
        self.assertEqual((r["checks"], r["check_S"], r["final"]), (33728, 2355, 13314))
        self.assertEqual(r["equal_random_delta"], F(36106*16937, 50665)-10760)
        self.assertEqual(results["split_two"]["equal_random_delta"], F(24148*25329, 50665)-10760)
        self.assertEqual(results["keep"]["vote_accuracy"], F(44521, 50665))

    def test_third_pointer_and_wrong_votes_are_distinct(self):
        cells = {k: [0]*8 for k in A["CATEGORIES"]}
        cells["S"][4] = 1
        results = {r["method"]: r for r in A["observed"](cells)}
        self.assertEqual(results["model"]["vote_accuracy"], 0)
        self.assertEqual(results["majority"]["vote_accuracy"], 1)
        self.assertEqual(results["majority"]["final"], 1)
        self.assertEqual(results["split_three"]["final"], 0)

    @unittest.skipIf(np is None, "NumPy is only needed for source replay")
    def test_strict_ballots_and_bit_order(self):
        ballots = runpy.run_path(str(H/"compute.py"))["ballots"]
        labels = np.tile([0., 2.], (5, 1))
        distances = np.array([[1., 1.], [1., 0.], [2., 1.], [0., 1.], [1., 1.]])
        result = ballots(labels, distances, np.array([1., 1., 2., 2., 1.]), np.array([1., 1., 2., 1., 2.]),
                         np.arange(5), np.zeros(5, int), np.ones(5, int))
        self.assertEqual(result.tolist(), [0, 2, 7, 4, 1])


if __name__ == "__main__":
    unittest.main()
