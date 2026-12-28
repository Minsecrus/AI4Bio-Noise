"""Offline H027 checks for selection, paired counts, dependence and evidence boundaries."""
from collections import Counter
from itertools import permutations
from pathlib import Path
import runpy
import unittest

BASE = Path(__file__).resolve().parents[1] / "propositions/H027-rare-states"
H = runpy.run_path(str(BASE / "analyze.py"))
R = runpy.run_path(str(BASE / "robustness.py"))
S = runpy.run_path(str(BASE / "sources.py"))


def sample(paper, state, pdb, year=2019, model="cidi"):
    return dict(protein="P", gene="P", model=model, paper=paper, pdb=pdb, state=state,
                released=f"{year}-01-01", mutation=0, resolution="2.2")


class RareStates(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.data = H["read"]("records")
        cls.results = H["calculate"](cls.data)
        cls.pairs = [r for r in cls.results["pairs"] if r["scenario"] == "main"]
        cls.validation = H["read"]("validation")
        cls.plus = R["robustness"](cls.data, cls.results["states"], cls.pairs, cls.validation,
                                   H["sensitivity"], H["classify"], H["choose_pair"], H["group_records"])

    def test_source_scopes(self):
        checks = {r["item"]: int(r["n"]) for r in H["read"]("checks")}
        self.assertEqual(checks["klifs_rows"], checks["retained_rows"] +
                         sum(n for k, n in checks.items() if k.startswith("dropped_rows_")))
        self.assertEqual(len(self.data), checks["retained_protein_entries"])
        self.assertEqual(len({r["protein"] for r in self.data}), 202)
        self.assertEqual(len(H["read"]("folds")), 92)
        self.assertEqual(checks["nonpilot_pairs"], 91)
        self.assertEqual(checks["s1_contains_5c1v"], 0)
        overlap = H["read"]("crosswalk")
        self.assertEqual(len({r["pdb"] for r in overlap}), 5)
        self.assertEqual({r["pdb"]: (r["overlap_entity"], r["overlap_author"]) for r in overlap
                          if int(r["matched"])}, {"5LJ3": ("13", "13"), "4XWS": ("5", "0"), "4A5W": ("0", "0")})
        for fit in H["read"]("fit"):
            self.assertEqual(int(fit["improved"]) + int(fit["not_improved"]), int(fit["total"]))

    def test_unique_chain(self):
        ids = dict(auth_asym_ids=["A"], reference_sequence_identifiers=[
            dict(database_name="UniProt", database_accession="P")])
        entity = dict(rcsb_polymer_entity_container_identifiers=ids, rcsb_polymer_entity={"pdbx_mutation": None})
        obj = dict(polymer_entities=[entity])
        self.assertIs(S["map_chain"](obj, "A", "P"), False)
        self.assertIsNone(S["map_chain"](obj, "B", "P"))
        self.assertIsNone(S["map_chain"](obj, "A", "Q"))
        obj["polymer_entities"].append(entity)
        self.assertIsNone(S["map_chain"](obj, "A", "P"))

    def test_same_paper_and_unseen(self):
        rows = [sample("one", "codi", "a"), sample("two", "codi", "b"), sample("two", "codi", "c"),
                sample("three", "cidi", "d"), sample("one", "cidi", "e", 2022),
                sample("four", "codi", "f", 2023), sample("four", "codi", "g", 2023),
                sample("five", "cido", "h", 2023)]
        states, _ = H["classify"](rows, "main")
        cats = {r["state"]: (r["group"], r["old"], r["later"]) for r in states}
        self.assertEqual(cats["codi"], ("common", 2, 1))
        self.assertEqual(cats["cidi"], ("minor", 1, 0))
        self.assertEqual(cats["cido"], ("unseen", 0, 1))
        self.assertIsNone(H["choose_pair"](states, "main"))
        self.assertEqual(H["classify"](rows + [sample("six", "cidi", "i")], "main")[1], "tied")
        self.assertEqual(H["classify"](rows[:3], "main")[1], "short_history")

    def test_model_does_not_pick_states(self):
        altered = [{**r, "model": "codi"} for r in reversed(self.data)]
        other = [r for r in H["calculate"](altered)["pairs"] if r["scenario"] == "main"]
        keys = ("protein", "common", "minor", "common_best_pdb", "minor_best_pdb")
        self.assertEqual([[r[k] for k in keys] for r in other], [[r[k] for k in keys] for r in self.pairs])
        with self.assertRaises(ValueError):
            H["group_records"](self.data + self.data[:1])

    def test_pairs(self):
        self.assertEqual(Counter(r["direction"] for r in self.pairs), {1: 7, 0: 3})
        self.assertEqual(len({r["protein"] for r in self.pairs}), 10)
        self.assertEqual(sum(r["common_conflict"] for r in self.pairs), 3)
        self.assertEqual(sum(r["minor_conflict"] for r in self.pairs), 10)
        self.assertEqual(H["exact_sign"](7, 0), 1/64)
        self.assertEqual(H["exact_sign"](0, 0), "")
        self.assertTrue(all(r["common_old"] > r["minor_old"] > 0 and
                            r["common_later"] and r["minor_later"] for r in self.pairs))
        self.assertEqual([r["seen_later"] for r in self.results["recurrence"]], [60, 18, 2])
        self.assertEqual([r["conflicts_later"] for r in self.results["recurrence"]], [11, 15, 2])

    def test_exact_assignment_by_enumeration(self):
        small = self.pairs[:6]
        scores = Counter(sum(int(p["common"] == label) - int(p["minor"] == label)
                             for p, label in zip(small, labels))
                         for labels in set(permutations([p["model"] for p in small])))
        self.assertEqual(scores, H["assignment"](small))
        hist = H["assignment"](self.pairs)
        self.assertEqual((sum(hist.values()), hist[7], max(hist)), (1260, 6, 7))

    def test_alternatives_quality_and_dependence(self):
        self.assertEqual(len(self.validation), 80)
        self.assertEqual(sum(int(r["local_pass"]) for r in self.plus["alternatives"]), 6)
        self.assertEqual(sum(r["above_two"] for r in self.plus["density"] if r["group"] == "minor"), 0)
        self.assertEqual(Counter(r["direction"] for r in self.plus["groups"]), {1: 5, 0: 3})
        self.assertEqual(H["exact_sign"](5, 0), 1/16)
        self.assertEqual(sum(r["minimum"] for r in self.plus["alternatives"]), 8)
        self.assertEqual(sum(r["direction"] < 0 for r in self.plus["agreement"]), 2)
        self.assertEqual([r["pairs"] for r in self.plus["additional"]], [6, 7, 10, 7])


if __name__ == "__main__":
    unittest.main()
