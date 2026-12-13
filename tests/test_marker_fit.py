import sys
import unittest
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "bin"))
from marker_fit import genotype


class FragmentHaplotypes(unittest.TestCase):
    def test_ties_and_shared_reads(self):
        # Profiles A and C are indistinguishable. Shared reads support the
        # pair but do not count towards the copy-specific support minimum.
        labels = [(0, ["A"]), (1, ["B"]), (2, ["C"])]
        result = genotype({5: 11, 2: 8, 7: 100}, labels, {"C": 2})
        self.assertEqual(result["groups"], [["C", "A"], ["B"]])
        self.assertEqual(result["support"], [11, 8])
        self.assertEqual(result["explained"], 119)

    def test_low_support_and_imbalanced_mixture(self):
        labels = [(0, ["A"]), (1, ["B"])]
        for major, minor in [(20, 4), (300, 6)]:
            self.assertEqual(
                genotype({1: major, 2: minor}, labels, {})["groups"], [["A"]]
            )
        self.assertEqual(genotype({1: 50, 2: 5}, labels, {})["groups"], [["A"], ["B"]])

    def test_pair_must_improve_on_best_single(self):
        # B and C together explain only one more fragment than A, despite
        # strong apparent support for each if compared only with each other.
        result = genotype(
            {3: 120, 5: 80, 4: 1}, [(0, ["A"]), (1, ["B"]), (2, ["C"])], {}
        )
        self.assertEqual(result["groups"], [["A"]])
