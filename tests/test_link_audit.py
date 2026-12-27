"""The offline batch workflow, including negative cases and replay."""
import csv
from itertools import product
import json
from pathlib import Path
import sys
from tempfile import TemporaryDirectory
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from link_audit import batch, sampling
from link_audit.demo import demo
from link_audit.stats import radius


def read(path):
    with path.open(newline="", encoding="utf-8-sig") as stream:
        return list(csv.DictReader(stream))


def answer(path, reference):
    data = read(path)
    path.write_bytes(batch.to_csv(batch.REVIEW,
                                  [(r["record_id"], reference(r["record_id"])) for r in data]))


class AllocationTests(unittest.TestCase):
    def test_caps_and_rounding(self):
        for sizes in product((1, 2, 3, 10), repeat=3):
            for k in range(3, sum(sizes)+1):
                for method in ("proportional", "balanced"):
                    q = sampling.allocate(sizes, k, method)
                    self.assertEqual(sum(q), k)
                    self.assertTrue(all(1 <= n <= s for n, s in zip(q, sizes)))
                if k < sum(min(3, n) for n in sizes):
                    with self.assertRaises(ValueError):
                        sampling.pilot_quotas(sizes, k)
                    continue
                p = sampling.pilot_quotas(sizes, k)
                trials = [dict(size=n, good=t, bad=0, neutral=0, unknown=0) for n, t in zip(sizes, p)]
                q = sampling.followup(sizes, k, trials)
                self.assertEqual(sum(q)+sum(p), k)
                self.assertTrue(all(a+b <= n and (a == n or b > 0) for a, b, n in zip(p, q, sizes)))
        self.assertEqual(sampling.allocate([92, 9880, 23848, 16845], 500), [1, 98, 235, 166])
        self.assertEqual(sampling.allocate([3, 19, 30], 14, "balanced"), [3, 6, 5])

    def test_budget_matches_exhaustive_search(self):
        for n in (1, 2, 9, 20, 101, 512):
            bounds = [radius([n], [q]) for q in range(1, n+1)]
            self.assertEqual(bounds, sorted(bounds, reverse=True))
            for goal in (0, 1, 5, 25, 100, 600):
                q, width = batch.minimum_budget(n, goal)
                self.assertEqual(q, next(i for i, x in enumerate(bounds, 1) if x <= goal))
                self.assertEqual(width, bounds[q-1])
        for args in ((0, 0), (5, -1), (10, 5, 0), (10, 5, float("nan"))):
            with self.assertRaises(ValueError):
                batch.minimum_budget(*args)

    def test_detect_requires_strict_width_below_excess(self):
        for target in (1, 2, 3, 75, 755, 1455):
            count, width = batch.minimum_budget(7545, detect=target)
            self.assertLess(2*width, target)
            self.assertGreaterEqual(2*radius([7545], [count-1]), target)
        self.assertEqual(batch.minimum_budget(7545, detect=2)[0], 7545)
        self.assertEqual(batch.minimum_budget(7545, detect=3)[0], 7544)
        with self.assertRaises(ValueError):
            batch.minimum_budget(100, detect=0)


class WorkflowTests(unittest.TestCase):
    def setUp(self):
        temp = TemporaryDirectory()
        self.addCleanup(temp.cleanup)
        self.root = Path(temp.name)
        self.source = self.root / "待审.csv"
        self.out = self.root / "run"
        self.sheet = self.out / "review.csv"
        self.second = self.out / "round2/review.csv"
        self.rows = [(f"r{i:03}", "A", "B", "小" if i < 2 else "大") for i in range(20)]
        self.source.write_bytes(batch.to_csv(batch.FIELDS, self.rows))

    def plan(self, size=5, method="srs", **kwargs):
        return batch.plan_batch(self.source, self.out, budget=size, method=method, seed=0, **kwargs)

    def test_blinding_replay_and_weights(self):
        original = self.source.read_bytes()
        p = self.plan(4, "balanced")
        self.assertEqual([g["quota"] for g in p["first"]["groups"]], [2, 2])
        self.assertTrue(all(set(r) == set(batch.REVIEW) and not r["reference_id"] for r in read(self.sheet)))
        answer(self.sheet, lambda rid: "A" if int(rid[1:]) < 2 else "B")
        r = batch.report_batch(self.out)
        self.assertEqual((r["bad"], r["good"], r["estimate"]), (2, 2, -16))
        self.assertEqual(r, batch.report_batch(self.out, verify=True))
        self.assertEqual(self.source.read_bytes(), original)
        with self.assertRaises(FileExistsError):
            self.plan()
        with self.assertRaises(FileExistsError):
            batch.report_batch(self.out)
        (self.out / "report/summary.json").write_text("{}")
        with self.assertRaises(ValueError):
            batch.report_batch(self.out, verify=True)

    def test_strings_unknown_third_id_and_html(self):
        rows = [(rid, "旧", "新", "<script>") for rid in ("0001", '张,"五"', "003", "A4")]
        self.source.write_bytes(batch.to_csv(batch.FIELDS, rows))
        self.plan(4, "proportional", tolerance=1)
        answer(self.sheet, {"0001": "旧", '张,"五"': "新", "003": "?", "A4": "第三"}.__getitem__)
        result = batch.report_batch(self.out)
        self.assertEqual([result[k] for k in sampling.COUNTS], [1, 1, 1, 1])
        self.assertEqual((result["estimate"], result["low"], result["high"], result["decision"]),
                         (None, -1, 1, "pass"))
        text = (self.out / "report/index.html").read_text(encoding="utf-8")
        self.assertIn("&lt;script&gt;", text)
        self.assertNotIn("<script>", text)
        self.assertNotIn('张,"五"', text)
        details = read(self.out / "report/dispositions.csv")
        self.assertEqual({r["outcome"] for r in details}, set(sampling.COUNTS))
        self.assertTrue(all(r["pool_n"] == r["draw_n"] == "4" for r in details))

    def test_changes_validation(self):
        for rows in ([], self.rows*2, [("1", "X", "X", "group")],
                     [("1", "X", "?", "group")], [("=SUM()", "A", "B", "Z")],
                     [("1", "A", "B ", "Z")], [("1", "A", "B", "X", "truth")]):
            self.source.write_bytes(batch.to_csv(batch.FIELDS, rows))
            with self.assertRaises(ValueError):
                self.plan(1)
            self.assertFalse(self.out.exists())
        self.source.write_bytes(batch.to_csv(batch.FIELDS[:3], [("id", "a", "b")]))
        for size in (0, 2, 0.5):
            with self.assertRaises(ValueError):
                self.plan(size)
        self.assertEqual(self.plan(1)["first"]["ids"], ["id"])

    def test_cannot_swap_omit_or_add_rows(self):
        ids = self.plan()["first"]["ids"]
        rows = [(rid, "A") for rid in ids]
        for returned in (rows[:-1], rows+[rows[0]], rows[1:]+[("unseen", "A")],
                         rows[1:]+[(ids[0], "？")],
                         rows[1:]+[(ids[0], "=1")], [(rid, "") for rid in ids]):
            self.sheet.write_bytes(batch.to_csv(batch.REVIEW, returned))
            with self.assertRaises(ValueError):
                batch.report_batch(self.out)
        self.assertFalse((self.out / "report").exists())
        self.sheet.write_bytes(batch.to_csv(batch.REVIEW, reversed(rows)))
        self.assertEqual(batch.report_batch(self.out)["bad"], 5)

    def test_cannot_change_frame_or_threshold(self):
        self.plan()
        answer(self.sheet, lambda rid: "A")
        frozen = self.out / "changes.csv"
        frozen.write_bytes(batch.to_csv(batch.FIELDS, reversed(self.rows)))
        with self.assertRaises(ValueError):
            batch.report_batch(self.out)
        frozen.write_bytes(self.source.read_bytes())
        path = self.out / "plan.json"
        plan = json.loads(path.read_bytes())
        plan["config"]["tolerance"] = 20
        path.write_bytes(batch._json(plan))
        with self.assertRaises(ValueError):
            batch.report_batch(self.out)

    def test_conflicting_return_files(self):
        self.plan()
        answer(self.sheet, lambda rid: "A")
        (self.out / "review-complete.csv").write_bytes(self.sheet.read_bytes())
        with self.assertRaises(ValueError):
            batch.report_batch(self.out)

    def test_two_waves_and_conditional_estimation(self):
        p = self.plan(9, "adaptive")
        first = p["first"]["ids"]
        self.assertEqual(len(first), 4)
        answer(self.sheet, lambda rid: "A")
        saved = self.sheet.read_bytes()
        with self.assertRaises(ValueError):
            batch.report_batch(self.out)
        second = batch.next_batch(self.out)["second"]["ids"]
        self.assertEqual(len(second), 5)
        self.assertFalse(set(first) & set(second))
        with self.assertRaises(FileExistsError):
            batch.next_batch(self.out)
        answer(self.second, lambda rid: "B")
        answer(self.sheet, lambda rid: "?")
        with self.assertRaises(ValueError):
            batch.report_batch(self.out)
        self.sheet.write_bytes(saved)
        r = batch.report_batch(self.out)
        self.assertEqual((r["estimate"], r["sampled"], r["bad_estimate"], r["good_estimate"]),
                         (-12, 9, 4, 16))
        details = read(self.out / "report/dispositions.csv")
        self.assertTrue(all(row["pool_n"] == "16" and row["draw_n"] == "5"
                            for row in details if row["round"] == "2"))
        self.assertEqual(batch.report_batch(self.out, verify=True), r)

    def test_tiny_layers_with_no_residual(self):
        rows = [(str(i), "old", "new", str(i//2)) for i in range(3)]
        self.source.write_bytes(batch.to_csv(batch.FIELDS, rows))
        self.plan(3, "adaptive")
        with self.assertRaises(ValueError):
            batch.next_batch(self.out)
        answer(self.sheet, lambda rid: "?")
        r = batch.report_batch(self.out)
        self.assertEqual((r["low"], r["high"], r["decision"]), (-3, 3, "uncertain"))

    def test_demo_and_scenario_separation(self):
        r = demo(self.out)
        names = ["a", "edge", "b"]
        self.assertEqual(len({r[k]["hashes"]["plan.json"] for k in names}), 1)
        for key, expected in zip(names+["prism", "reader"], ["pass", "uncertain", "hold", "hold", "pass"]):
            result = batch.report_batch(self.out/key, verify=True)
            self.assertEqual(result["decision"], expected)
            self.assertLessEqual(result["low"], result["example"]["truth"])
            self.assertGreaterEqual(result["high"], result["example"]["truth"])
        self.assertEqual([r[k]["n"] for k in names+["prism", "reader"]], [7545]*3+[50665, 10])
        self.assertEqual((r["reader"]["bad"], r["reader"]["good"], r["reader"]["estimate"]), (1, 9, -8))
        with self.assertRaises(FileExistsError):
            demo(self.out)
