"""PRISM report checks and small synthetic panels. No raw files or downloads."""

import runpy
import unittest
from pathlib import Path
from unittest.mock import patch

try:
    import numpy as np
except ImportError:
    np = None

PRISM = Path(__file__).resolve().parents[1] / "propositions/H014-replicate-generalization/prism"
H = runpy.run_path(str(PRISM / "analyze.py"))


class PrismReports(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.data, cls.manifest, cls.meta = H["read"]()

    def test_counts_use_complete_groups_within_each_plate(self):
        self.assertEqual([self.meta[k] for k in ("positions", "triples", "unique", "main_cells")],
                         [3947, 3946, 3776, 450])
        main = {p: int(row["complete"]) for (d, p), row in self.manifest.items() if d == "main"}
        self.assertEqual({p: n for p, n in main.items() if n < 10},
                         {"PREP004": 0, "PREP005": 9, "PREP006": 0, "PREP013": 4})
        self.assertEqual(int(self.manifest["cross", "cross"]["complete"]), 0)
        for arm, expected in (("main", 93), ("mfi", 93), ("common", 93), ("extension", 1390)):
            names = H["panels"](self.data, arm)
            self.assertEqual(H["groups"](self.data, arm, names), expected)
        for plate in H["panels"](self.data, "main"):
            for col in ("drugs_sha256", "members_sha256"):
                self.assertEqual(self.manifest["main", plate][col], self.manifest["mfi", plate][col])

    def test_external_contrast_and_local_selection_are_different_questions(self):
        loss = H["average"](self.data)
        self.assertAlmostEqual(H["ratio"](loss), .58194685, places=7)
        self.assertAlmostEqual(H["ratio"](loss, 1), .39788528, places=7)
        self.assertAlmostEqual(H["ratio"](H["average"](self.data, "mfi")), .39249424, places=7)
        self.assertAlmostEqual(H["ratio"](H["average"](self.data, equal=True)), .6132, places=4)
        clean, forced, mixed = loss[8, "3NN"]
        self.assertAlmostEqual(mixed, .2*clean + .8*forced)
        self.assertGreater(clean - mixed, loss[4, "3NN"][0] - clean)
        for disjoint in (False, True):
            folds = H["folds"](self.data, disjoint)
            self.assertEqual(len(folds), 9)
            self.assertEqual(sum(row[2] for row in folds), 93)
            self.assertEqual({row[3:5] for row in folds}, {("mean", "mean")})

    def test_fold_rejects_its_own_test_plate(self):
        read = H["rows"]

        def leaked(filename):
            rows = read(filename)
            if filename == "errors.csv":
                row = next(r for r in rows if r["design"].startswith("exclude_"))
                row["panel"] = row["design"][8:]
            return rows

        with patch.dict(H["read"].__globals__, rows=leaked):
            with self.assertRaises(ValueError):
                H["read"]()

    def test_report_regenerates_offline(self):
        self.assertEqual(H["report"](), (PRISM / "report.md").read_text(encoding="utf8"))


@unittest.skipIf(np is None, "NumPy is optional for the synthetic PRISM checks")
class PrismSynthetic(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.calc = runpy.run_path(str(PRISM / "compute.py"))
        cls.ref = runpy.run_path(str(PRISM / "verify.py"))

    def test_conditional_weights_include_self_exactly_once_or_never(self):
        for k in (4, 8):
            for m in (1, 3, k):
                for seen in (False, True):
                    moment = self.calc["moment"](k, m, seen)
                    self.assertAlmostEqual(moment.sum(), 1)
                    self.assertAlmostEqual(np.trace(moment), 1/m)
                    self.assertAlmostEqual(moment[0].sum(), int(seen)/m)
                    self.assertAlmostEqual(moment[0, 0], int(seen)/m**2)

    def test_rank_moments_agree_with_direct_subsets_including_distance_ties(self):
        ids = [f"c{i:02}" for i in range(22, -1, -1)]
        x = np.random.default_rng(490).normal(size=(len(ids), 3, 26))
        # The first group has equal distances either side of every interior cell.
        x[:10] = np.arange(10)[:, None, None] + np.arange(3)[None, :, None] * 2
        x[:10, :, 0] = np.arange(10)[:, None] ** 2
        # Each group uses ID order to break ties. The last three cells form no group.
        direct = x[:20].reshape(2, 10, 3, 26)[:, ::-1].transpose(0, 2, 3, 1)
        losses = {(i, k, m): (c, f) for i, k, m, c, f in self.calc["scores"](ids, x)}
        self.assertEqual(len(losses), 18)
        for k in (4, 8):
            expected = self.ref["enumerate_groups"](direct, k).mean(axis=0)
            for i, by_model in enumerate(expected, 1):
                for m, row in zip(self.ref["METHODS"], by_model):
                    np.testing.assert_allclose(losses[i, k, m], row[:2], rtol=1e-12, atol=1e-12)

    def test_duplicate_auxiliary_features_are_detected_even_if_targets_differ(self):
        x = np.random.default_rng(13).normal(size=(10, 3, 26))
        x[1, :, 1:] = x[0, :, 1:]
        with self.assertRaises(ValueError):
            list(self.calc["scores"](list("abcdefghij"), x))

    def test_disjoint_folds_remove_tested_cells_then_regroup_from_complete_lists(self):
        def panel(numbers):
            return [f"cell{i}" for i in numbers], np.array(numbers), None

        # A tests 0..9 only. Its tail 10..12 is not tested and must stay eligible.
        numbers = [20, 0, 21, 1, 22, 2, 10, 3, 11, 4, 12, 5, 23, 6, 24, 7, 25, 8, 26, 9, 27]
        panels = {("main", "A"): panel(list(range(13))), ("main", "B"): panel(numbers),
                  ("main", "C"): panel(list(range(19))), ("extension", "X"): panel(list(range(50)))}
        folds = [(name, ids, x) for d, name, ids, x in self.calc["data_sets"](panels) if d == "exclude_A"]
        # C has nine survivors, so it contributes no group. B has one plus a new tail.
        self.assertEqual([name for name, _, _ in folds], ["B"])
        _, ids, values = folds[0]
        expected = [20, 21, 22, 10, 11, 12, 23, 24, 25, 26, 27]
        self.assertEqual(ids, [f"cell{i}" for i in expected])
        self.assertEqual(values.tolist(), expected)


if __name__ == "__main__":
    unittest.main()
