"""Offline checks on the H013 layer arithmetic, using made-up ladders."""
import runpy
import unittest
from collections import defaultdict
from decimal import Decimal
from pathlib import Path

H13 = runpy.run_path(str(Path(__file__).resolve().parents[1] / "propositions/H013-layer-separation/analyze.py"))


def row(role="reported", value="0.9", level="A", better="higher", perfect="1", condition="as published"):
    return {"ladder_id": "x-1", "subfield": "protein", "task": "t", "dataset": "d", "metric": "accuracy",
            "better": better, "perfect": perfect, "role": role, "condition": condition, "method": "m",
            "value": value, "n": "10", "n_unit": "pairs", "level": level, "doi": "10.1/x",
            "location": "Table 1", "access": "local", "note": ""}


class ValueParsing(unittest.TestCase):
    def test_forms(self):
        parse = H13["parse_value"]
        self.assertEqual(parse("0.9"), (Decimal("0.9"), Decimal("0.9")))
        self.assertEqual(parse("0.36-0.45"), (Decimal("0.36"), Decimal("0.45")))
        self.assertEqual(parse(">0.9"), (Decimal("0.9"), None))
        self.assertEqual(parse("<0.20"), (None, Decimal("0.20")))
        self.assertEqual(parse("约0.35"), (Decimal("0.35"), Decimal("0.35")))
        self.assertEqual(parse("0.975(中位; q25 0.97)"), (Decimal("0.975"), Decimal("0.975")))
        with self.assertRaises(ValueError):
            parse("n/a")


class LayerArithmetic(unittest.TestCase):
    def compare(self, **group):
        return H13["comparisons"]("x-1", group)["rows"][0]

    def test_higher_better_ladder_splits_the_gap(self):
        got = self.compare(reported=[row()], corrected=[row(role="corrected", value="0.6")],
                           ceiling=[row(role="ceiling", value="0.8", condition="replicate")])
        self.assertEqual(got["inflation"], (Decimal("0.3"), Decimal("0.3")))
        c = got["ceilings"][0]
        self.assertEqual(c["measurement_limit"], (Decimal("0.2"), Decimal("0.2")))
        self.assertEqual(c["remaining_gap"], (Decimal("0.2"), Decimal("0.2")))
        self.assertEqual(c["at_limit"], "no")
        self.assertEqual(c["masked_share_min"], Decimal("1.5"))

    def test_lower_better_uses_distance_from_perfect(self):
        kw = {"better": "lower", "perfect": "0"}
        got = self.compare(corrected=[row(role="corrected", value="0.5", **kw)],
                           ceiling=[row(role="ceiling", value="0.27", **kw)])
        self.assertNotIn("inflation", got)
        self.assertEqual(got["ceilings"][0]["remaining_gap"], (Decimal("0.23"), Decimal("0.23")))

    def test_range_ceiling_gives_interval_gap_and_conservative_share(self):
        got = self.compare(reported=[row()], corrected=[row(role="corrected", value="0.5")],
                           ceiling=[row(role="ceiling", value="0.8-0.9")])
        c = got["ceilings"][0]
        self.assertEqual(c["remaining_gap"], (Decimal("0.3"), Decimal("0.4")))
        self.assertEqual(c["masked_share_min"], Decimal("1"))

    def test_corrected_at_or_past_the_ceiling_is_flagged(self):
        certain = self.compare(corrected=[row(role="corrected", value="0.85")],
                               ceiling=[row(role="ceiling", value="0.8")])
        self.assertEqual(certain["ceilings"][0]["at_limit"], "certain")
        maybe = self.compare(corrected=[row(role="corrected", value="0.75-0.85")],
                             ceiling=[row(role="ceiling", value="0.8")])
        self.assertEqual(maybe["ceilings"][0]["at_limit"], "possible")

    def test_bounded_corrected_value_still_compares(self):
        got = self.compare(corrected=[row(role="corrected", value=">0.9")],
                           ceiling=[row(role="ceiling", value="0.95")])
        self.assertEqual(got["ceilings"][0]["remaining_gap"], (Decimal("-0.05"), Decimal("0.05")))
        self.assertEqual(got["ceilings"][0]["at_limit"], "possible")

    def test_b_level_rows_give_no_inflation_and_c_level_ceiling_skipped(self):
        got = self.compare(reported=[row(level="B")], corrected=[row(role="corrected", value="0.6")],
                           ceiling=[row(role="ceiling", value="0.8", level="C")])
        self.assertNotIn("inflation", got)
        self.assertEqual(len(got["ceilings"]), 0)

    def test_b_level_certain_downgraded_to_possible(self):
        got = self.compare(corrected=[row(role="corrected", value="0.95", level="B")],
                           ceiling=[row(role="ceiling", value="0.90", level="B")])
        self.assertEqual(got["ceilings"][0]["at_limit"], "possible")
        self.assertTrue(got["ceilings"][0].get("parallel"))

    def test_directional_ladder_without_perfect(self):
        bare = row(role="corrected", better="", perfect="")
        self.assertTrue(H13["comparisons"]("x-1", {"corrected": [bare]})["directional"])

    def test_metadata_mismatch_prevents_direct_comparison(self):
        for field, value in (("n", ""), ("n", "11"), ("n_unit", "patients"), ("doi", "another"),
                             ("dataset", "elsewhere"), ("metric", "another metric")):
            with self.subTest(field=field):
                other = {**row(role="corrected", value="0.6"), field: value}
                got = self.compare(reported=[row()], corrected=[other],
                                   ceiling=[row(role="ceiling", value="0.8")])
                self.assertNotIn("inflation", got)
                self.assertTrue(got["ceilings"][0]["parallel"])
                self.assertNotIn("masked_share_min", got["ceilings"][0])

    def test_duplicate_baseline_or_derived_reference_never_implies_share(self):
        got = self.compare(reported=[row(), row()], corrected=[row(role="corrected", value="0.6")],
                           reference=[row(role="reference", value="0.8")])
        self.assertNotIn("inflation", got)
        self.assertEqual(got["ceilings"], [])

    def test_checked_coverage_and_aggregation(self):
        groups = defaultdict(lambda: defaultdict(list))
        rows = H13["read"]()
        for r in rows:
            groups[r["ladder_id"]][r["role"]].append(r)
        counts = H13["coverage"](groups)
        self.assertEqual((len(rows), len(groups)), (102, 37))
        self.assertEqual(counts["paired"], {"protein-6", "drug-1", "drug-2"} |
                         {f"preclinical-{i}" for i in range(4, 9)})
        self.assertEqual(counts["parallel"], {"drug-3", "drug-4"})
        self.assertFalse(counts["direct"] or counts["share"])
        self.assertEqual({q["value"] for q in groups["drug-3"]["reference"]}, {"0.33"})
        for name in ("protein-6", "drug-1"):
            match = next(v for v in H13["comparisons"](name, groups[name])["rows"]
                         if v["row"]["method"].startswith("Pafnucy"))
            self.assertEqual(H13["fmt"](match["inflation"]), "0.3556")


if __name__ == "__main__":
    unittest.main()
