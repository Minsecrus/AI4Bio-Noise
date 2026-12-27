"""H002 event labels, common support, and matching without replacement."""
import runpy
import unittest
from pathlib import Path

E = runpy.run_path(str(Path(__file__).resolve().parents[1] / "propositions/H002-citation-retention/events.py"))


class Events(unittest.TestCase):
    def test_reassignment_and_partial_capacity(self):
        self.assertEqual(E["max_pairs"]({"a": [1, 2], "b": [1]}), 2)
        self.assertEqual(E["max_pairs"]({"a": [1], "b": [1], "c": []}), 1)
        self.assertEqual(E["max_pairs"]({}), 0)

    def test_year_and_flag_validation(self):
        header = ",".join(E["FIELDS"]) + "\n"
        pool = {"a": {"retracted": "2022"}}
        entry = "a,2022-06-06,1,0\n"
        self.assertEqual(E["decode"](header + entry, pool)["a"]["rogue_editor"], "1")
        for body in ("", entry * 2, entry.replace("2022", "2021"), entry.replace(",1,", ",2,")):
            with self.assertRaises(ValueError):
                E["decode"](header + body, pool)

    def test_label_support_of_full_candidate_pool(self):
        h = E["H"]
        cases = h["read"]("cases")
        pairs = h["match"](cases, h["exclusions"](cases))
        pool = E["eligible"](cases)
        flags = E["decode"](E["FLAGS"].read_text(encoding="utf-8"), pool)
        self.assertEqual((len(pool), len(pairs)), (1098, 31))
        self.assertEqual(E["support"](pool, flags, ()), (31, 31))
        self.assertEqual(E["support"](pool, flags, E["FIELDS"][2:]), (4, 4))
        group = [(a, cs[0]) for a, cs in pairs if a["journal"] == h["JAIHC"] and a["retracted"] == "2022"]
        self.assertEqual(len(group), 6)
        for a, c in group:
            self.assertGreater(h["retention"](a), h["retention"](c))
            self.assertTrue(all(flags[a["doi"]][k] == "1" for k in E["FIELDS"][2:]))


if __name__ == "__main__":
    unittest.main()
