"""Five-reader analysis tests. Artificial votes and published aggregate cells only."""
from collections import Counter
from fractions import Fraction as F
from itertools import combinations, product
from pathlib import Path
import runpy
import unittest

HERE = Path(__file__).resolve().parents[1]/"propositions/H034-independent-review/five"
study = runpy.run_path(str(HERE/"analyze.py"))
source = study["S"]
select, cut, combine = (study[k] for k in ("selection", "cut", "combined"))


def ballot(reader, *labels):
    row = {"Image ID":"image", "Patient ID":"p"}
    if reader:
        row["Reader ID"] = reader
    row.update({name:"YES" if name in labels else "NO" for name in source["FIELDS"]})
    row["Abnormal"] = ("1" if labels else "0") if reader else ("YES" if labels else "NO")
    return row


def aggregates():
    return {name:study["records"](HERE/"results"/(name+".csv"))
            for name in (*study["META"], "cells", "rotations")}


class FiveReaders(unittest.TestCase):
    def test_other_rule_and_noncommuting_composite(self):
        votes = [source["decode"](ballot("r", *labels), True)
                 for labels in [("Mass",), ("Nodule",), ()]]
        ref = source["majority"](votes)
        self.assertEqual([ref[x] for x in ("Abnormal", "Mass", "Nodule", "Other")], [1, 0, 0, 1])
        self.assertEqual(sum(study["read_target"](v, "Nodule or mass") for v in votes), 2)
        self.assertEqual(study["read_target"](ref, "Nodule or mass"), 0)
        votes[0] = votes[1] = source["decode"](ballot("r", "Other", "Mass"), True)
        self.assertEqual(source["majority"](votes)["Other"], 1)

    def test_status_coding_and_missing_is_not_no(self):
        for col, value in [("Abnormal","YES"), ("Abnormal",""), ("Mass","1"),
                           ("Mass",""), ("Abnormal","0"), ("Hernia","HEDGE")]:
            with self.assertRaises(ValueError):
                source["decode"]({**ballot("r", "Mass"), col:value}, True)
        with self.assertRaises(ValueError):
            source["decode"]({**ballot(None), "Abnormal":"0"}, False)

    def test_five_distinct_readers_matching_patient_and_reference(self):
        official = [ballot(None)]
        old = {"image":{"Patient ID":"p"}}
        rows = [ballot(r, "Mass") if r in source["PAIR"] else ballot(r) for r in study["READERS"]]
        verify = source["verify_votes"]
        verify(rows[::-1], official, old)
        for bad in (rows[:-1], rows+[rows[0]], rows[1:]+[ballot("unlisted")],
                    rows[1:]+[{**rows[0], "Patient ID":"q"}]):
            with self.assertRaises(ValueError):
                verify(bad, official, old)
        with self.assertRaises(ValueError):
            verify(rows, [ballot(None, "Mass")], old)

    def test_panel_cannot_use_outcomes_for_selection(self):
        cases = [((a, b, 0, 0, 0), s, 0, -1)
                 for a, b, s in [(1,1,0), (1,0,5), (0,1,5), (0,0,8),
                                 (0,0,9), (0,0,7), (0,0,2), (0,0,1)]]
        before = study["panel"](cases, (0, 1))
        after = study["panel"]([(v[:2]+(1, 1, 1), s, 1, -1) for v, s, _, _ in cases], (0, 1))
        self.assertNotEqual(before[0], after[0])
        self.assertEqual(before[1:], after[1:])
        self.assertEqual(before[2], [0,0,0,1,1,0,0,0])
        self.assertEqual(before[3], [1,F(1,2),F(1,2),0,0,0,0,0])
        with self.assertRaises(ValueError):
            study["panel"](cases, (1, 1))

    def test_split_tie_exhaustive(self):
        priority = [2, 1, 1, 1, 0, 0]
        for quota in range(7):
            choices = list(combinations(range(6), quota))
            value = lambda ids: sum(priority[i] for i in ids)
            highest = max(map(value, choices))
            choices = [c for c in choices if value(c) == highest]
            weights = select(priority, quota)
            self.assertEqual(weights, [F(sum(i in c for c in choices), len(choices)) for i in range(6)])
            for d in product((0, 1), repeat=6):
                dist = Counter(sum(d[i] for i in c) for c in choices)
                part = cut(d, weights, quota)
                self.assertEqual(part.distribution(), {x:F(n,len(choices)) for x,n in dist.items()})
                self.assertEqual(part.mean, sum(v*w for v,w in zip(d, weights)))
        self.assertEqual(cut([], select([], 0), 0).distribution(), {0:1})

    def test_fixed_stratum_quota_convolution(self):
        parts = [cut(h, select([0]*len(h), k), k) for h, k in [([0,1,1],1), ([0,1,0,1],2)]]
        self.assertEqual(combine(parts), {0:F(1,18), 1:F(1,3), 2:F(1,2), 3:F(1,9)})
        with self.assertRaises(ValueError):
            cut([1]*4, [F(1,3), F(2,3), 0, 0], 1)

    def test_model_direction_unmarked_vs_marked(self):
        name = study["PTX"]
        test = {k:{name:"NO"} for k in range(8)}
        old = {k:{c.replace(" ", "_"):str(int(c == name and k >= 4))
                  for c in source["FINDINGS"]} for k in test}
        scores = {k:{"prob_"+name:str(k/10)} for k in test}
        votes = {k:{r:{name:0} for r in study["READERS"]} for k in test}
        bins = study["input_rows"](set(test), name, old, scores, votes, test)
        self.assertEqual([study["panel"](rows, (0,1))[2] for rows in bins],
                         [[0,0,0,1], [1,0,0,0]])
        scores[1]["prob_"+name] = "NaN"
        with self.assertRaises(ValueError):
            study["input_rows"](set(test), name, old, scores, votes, test)

    def test_public_totals_and_exact_tail(self):
        tables = study["derive"](aggregates())
        primary, patient = tables["comparison"][:2]
        self.assertEqual([primary[c] for c in ("budget","disagreements","human_min","human_max")],
                         [47,59,29,33])
        self.assertEqual([F(primary[c]) for c in ("random","model","pair","joint","gain_exact")],
                         [F(59,4),25,31,31,0])
        self.assertEqual(primary["p_min"], "")
        self.assertEqual(patient["gain_exact"], F(10,9))
        choices = list(combinations(range(18), 4))
        expected = sum(sum(i < 4 for i in c) >= 2 for c in choices)/len(choices)
        self.assertAlmostEqual(float(patient["p_max"]), expected)
        self.assertEqual([F(r["gain_exact"]) for r in tables["comparison"][2:]],
                         [F(3410,871), F(1,3), F(-139,201), F(887,445)])
        for r in tables["actions"]:
            self.assertEqual(r["after_flip"], r["after_review"] + r["introduced_by_flip"])
        for name, rows in tables.items():
            study["write"](name, rows, True)

    def test_detect_tampering(self):
        for table, field, wrong in (("cells","n","0"), ("cells","A","2"), ("cells","model","3"),
                                   ("cells","joint","1/2"), ("rotations","gain","-1"),
                                   ("definitions","old_changed","42")):
            data = aggregates()
            data[table][0][field] = wrong
            with self.assertRaises(ValueError, msg=field):
                study["derive"](data)
