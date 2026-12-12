import runpy
from pathlib import Path
import unittest

fit = runpy.run_path(str(Path(__file__).resolve().parents[1] / "bin/evapipe-fit"))


def record(name, depth, double=None):
    a = name + "*01:01:01"
    return dict(
        single=[a],
        double=double or [a],
        blocks=10,
        peak=depth,
        depth=depth,
        upper_quartile_depth=depth,
        minor_fraction=0.4,
        second_blocks=4,
    )


class Drb(unittest.TestCase):
    def state(self, levels):
        return {
            g: record(g, d)
            for g, d in zip(("DRB1", "DRB3", "DRB4", "DRB5"), (100, *levels))
        }

    def test_no_evidence(self):
        self.assertFalse(fit["accessory"](self.state([0, 0, 0]))[0])

    def test_three_competing_loci(self):
        calls, flags = fit["accessory"](self.state([50, 55, 60]))
        self.assertEqual(calls, [])
        self.assertIn("UNRESOLVED_ACCESSORY_MIXTURE", flags)

    def test_atypical_and_same_locus(self):
        data = self.state([50, 0, 0])
        data["DRB3"]["double"] = ["DRB3*01:01:02", "DRB3*03:01:01"]
        calls, _ = fit["accessory"](data)
        self.assertEqual(calls, data["DRB3"]["double"])

    def test_linkage_only_annotates_final_evidence(self):
        data = self.state([40, 60, 20])
        original = fit["accessory"](data)
        data["DRB1"]["double"] = ["DRB1*15:01", "DRB1*04:01"]
        self.assertEqual(original, fit["accessory"](data))
        calls = {"DRB3": ["DRB3*01:01"], "DRB4": ["DRB4*01:03"], "DRB5": []}
        self.assertEqual(
            fit["linkage_flags"](data["DRB1"]["double"], calls),
            {
                "DRB3": "UNEXPECTED_LINKAGE_DRB3",
                "DRB5": "EXPECTED_LINKAGE_UNOBSERVED_DRB5",
            },
        )
        self.assertEqual(fit["linkage_flags"]([], calls), {})
