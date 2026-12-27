"""Offline checks on pairing, windows and control handling in H002, using made-up papers."""
import math
import runpy
import unittest
from pathlib import Path

H2 = runpy.run_path(str(Path(__file__).resolve().parents[1] / "propositions/H002-citation-retention/analyze.py"))


def paper(doi, group="ai", published=2019, retracted=2022, **counts):
    row = {f"c{y}": "0" for y in H2["YEARS"]}
    row.update({k: str(v) for k, v in counts.items()})
    return {"doi": doi, "group": group, "published": str(published), "retracted": str(retracted), **row}


class Windows(unittest.TestCase):
    def test_publication_and_retraction_years_are_left_out(self):
        p = paper("a", c2019=90, c2020=4, c2021=6, c2022=90, c2023=3, c2024=0, c2025=3, c2026=90)
        self.assertEqual(H2["pre"](p), (10, 5.0))
        self.assertAlmostEqual(H2["retention"](p), 2 / 5)
        self.assertAlmostEqual(H2["retention"](p, 2026), 24 / 5)

    def test_relative_retention_uses_the_mean_of_controls(self):
        case = paper("a", c2020=6, c2021=6, c2023=3)
        own = [paper("b", c2020=6, c2021=6, c2023=c) for c in (6, 12)]
        self.assertAlmostEqual(math.exp(H2["relative"](case, own)), 3.5 / 9.5)

    def test_zero_later_citations_stay_finite(self):
        case = paper("a", c2020=6)
        self.assertTrue(math.isfinite(H2["relative"](case, [case])))


class Matching(unittest.TestCase):
    def setUp(self):
        self.cases = [paper("a1", c2020=10), paper("a2", c2020=10), paper("a3", c2020=4),
                      paper("c2", "cancer", c2020=10), paper("c1", "cancer", c2020=10),
                      paper("c3", "cancer", c2020=30), paper("c4", "cancer", retracted=2023, c2020=10)]

    def test_no_reuse_and_ties_go_to_the_smaller_doi(self):
        pairs = [(a["doi"], c[0]["doi"]) for a, c in H2["match"](self.cases, set())]
        self.assertEqual(pairs, [("a1", "c1"), ("a2", "c2")])

    def test_first_round_is_the_same_in_wider_matching(self):
        one = {a["doi"]: c[0]["doi"] for a, c in H2["match"](self.cases, set())}
        many = {a["doi"]: c[0]["doi"] for a, c in H2["match"](self.cases, set(), 3)}
        self.assertEqual(one, many)

    def test_excluded_papers_are_replaced(self):
        pairs = [(a["doi"], c[0]["doi"]) for a, c in H2["match"](self.cases, {"c1"})]
        self.assertEqual(pairs, [("a1", "c2"), ("a2", "c3")])

    def test_hindawi_prefix_is_always_excluded(self):
        self.assertIn("10.1155/2022/1", H2["exclusions"]([paper("10.1155/2022/1")]))


class Results(unittest.TestCase):
    def test_sign_test_drops_ties(self):
        self.assertAlmostEqual(H2["sign_test"]([1] * 14 + [-1] * 6 + [0]), 0.1153, places=4)
        self.assertEqual(H2["sign_test"]([1, -1]), 1.0)

    def test_saved_results_match_the_saved_counts(self):
        folder = Path(H2["HERE"]) / "results"
        self.assertEqual((folder / "report.md").read_text(encoding="utf-8"), H2["report"]())
        self.assertEqual((folder / "pairs.csv").read_text(encoding="utf-8"), H2["table"]())


if __name__ == "__main__":
    unittest.main()
