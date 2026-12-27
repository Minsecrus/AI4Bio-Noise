"""Synthetic checks on H014 within-batch variance and equal-plate weighting."""
import runpy
import unittest
from pathlib import Path
from statistics import variance

STUDY = Path(__file__).resolve().parents[1] / "propositions/H014-replicate-generalization"
CHECK = runpy.run_path(str(STUDY / "plate_variation.py"))


class PlateVariance(unittest.TestCase):
    def test_batches_equal_weight_with_unequal_plate_counts(self):
        batches = ((1, 3), (3, 3, 3), (4, 6, 8))
        d, w, r = CHECK["terms"](batches)
        self.assertAlmostEqual(d, variance([2, 3, 6]))
        self.assertAlmostEqual(w, (1 + 0 + 4/3) / 3)
        self.assertAlmostEqual(r, d - w)

    def test_negative_residual_is_retained(self):
        self.assertEqual(CHECK["terms"](((0, 2), (0, 2))), (0, 1, -1))
        with self.assertRaises(ValueError):
            CHECK["terms"](((0,), (1, 2)))

    def test_exhaustive_reduction_preserves_mean_residual(self):
        batches = ((1, 3), (3, 3, 3), (4, 6, 8))
        d, w, r = CHECK["terms"](batches)
        dd, ww, rr = CHECK["equal_two"](batches)
        self.assertAlmostEqual(ww-w, 4 * (1/2 - 1/3) / 3)
        self.assertAlmostEqual(dd-d, ww-w)
        self.assertAlmostEqual(rr, r)


if __name__ == "__main__":
    unittest.main()
