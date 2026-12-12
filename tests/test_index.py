import random
import runpy
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
index = runpy.run_path(str(ROOT / "bin/evapipe-index"))


class PartialRecords(unittest.TestCase):
    def test_distant_fragments_keep_coordinates(self):
        rng = random.Random(8)
        ref = "".join(rng.choice("ACGT") for _ in range(900))
        seq = ref[90:230] + ref[530:710]
        coord = index["coordinates"](ref, seq, index["reference_anchors"](ref))
        self.assertEqual(coord[160], 70)
        self.assertEqual(coord[630], 240)
        self.assertEqual(coord[400], -1)

    def test_template_hashes_and_junctions(self):
        loci = set()
        for line in (ROOT / "data/cds_junctions.tsv").read_text().splitlines()[1:]:
            name, checksum, ends = line.split("\t")
            loci.add(name.split("*")[0])
            self.assertRegex(checksum, r"^[0-9a-f]{64}$")
            bounds = list(map(int, ends.split(",")))
            self.assertEqual(bounds, sorted(set(bounds)))
        self.assertEqual(loci, set(index["GENES"]))
