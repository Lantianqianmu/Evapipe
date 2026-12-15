import random
import runpy
import sys
import tempfile
import unittest
from zipfile import ZipFile
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "bin"))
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

    def test_windows_at_shifted_junctions(self):
        rng = random.Random(102)
        ref = "".join(rng.choices("ACGT", k=220))
        for boundary in (75, 95, 121):
            sites = [(boundary+d,0) for d in (-26,-25,0,24,25)]
            words = index["physical_windows"](ref, [(0,boundary),(boundary,len(ref))],
                                                range(len(ref)), sites)
            self.assertEqual(list(map(bool, words)), [True,False,False,False,True])
            spliced = index["physical_windows"](ref, [(0,len(ref))],range(len(ref)),sites)
            self.assertTrue(all(len(word)==51 for word in spliced))

    def test_join_skips_middle_exon(self):
        with tempfile.TemporaryDirectory() as tmp:
            dat = Path(tmp) / "hla.dat.zip"
            with ZipFile(dat, "w") as out:
                out.writestr("hla.dat", "DE   HLA-DQB1*01:01, synthetic\n"
                             "FT   CDS             join(1..3,\n"
                             "                     9..11)\n"
                             "FT   exon            1..3\nFT   exon            5..7\n"
                             "FT   exon            9..11\nSQ   Sequence\n"
                             "     aaagcccgttt 11\n//\n")
            rows = list(index["annotations"](dat, index["GENES"]))
            self.assertEqual(rows[0][:3], ("DQB1*01:01", "AAATTT", (3,)))
            self.assertEqual(rows[1][1:3], ("AAACCCTTT", (3, 6)))

    def test_all_exon_lengths_cover_final_base(self):
        for length in range(1, 401):
            centers = [p for _,(p,_) in index["positions"]("A"*length,[])
                       if 25 <= p < length-25]
            self.assertEqual(centers, sorted(set(centers)))
            covered = {p for x in centers for p in range(x-25,x+26)}
            self.assertEqual(covered, set(range(length)) if length>=51 else set())
