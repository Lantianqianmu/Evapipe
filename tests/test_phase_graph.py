import random
import sys
import tempfile
import unittest
from pathlib import Path
from types import SimpleNamespace

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "bin"))
from combination_fit import rerank
from four_field import fragment_classes, infer, screen
from phase_graph import components, genomic_exclusions, phase_cost


class PhaseGraph(unittest.TestCase):
    def test_transitive_phase_and_cycle(self):
        # Neither fragment spans both ends. The middle marker orients them.
        links = {(0, 1): {(1, 3): 40, (2, 4): 30},
                 (1, 2): {(4, 6): 50, (3, 5): 35}}
        blocks, conflicts = components(links)
        self.assertEqual((len(blocks), conflicts), (1, 0))
        self.assertEqual(phase_cost((1, 0, 5), blocks), 0)
        self.assertEqual(phase_cost((1, 0, 6), blocks), 1)
        links[0, 2] = {(1, 6): 30, (2, 5): 31}
        self.assertEqual(components(links), ([], 1))

    def test_low_support_cannot_bridge_two_blocks(self):
        links = {(0, 1): {(1, 3): 40, (2, 4): 30},
                 (1, 2): {(4, 6): 200, (3, 5): 4},
                 (2, 3): {(5, 7): 50, (6, 8): 45}}
        blocks, _ = components(links)
        self.assertEqual(len(blocks), 2)
        self.assertEqual(phase_cost((1, 3, 6, 8), blocks), 0)

    def test_genomic_graph_rejects_switch_across_missing_middle_site(self):
        # The two alternatives in group 1 (bits 1 and 2) differ in phase.
        # Group 2 (bit 4) is independently linked to the second strand.
        links = {(0, 1): {(3, 8): 30, (4, 4): 20},
                 (1, 2): {(8, 1): 30, (4, 6): 20}}
        blocks, _ = components(links)
        masks = genomic_exclusions(blocks, 4)
        self.assertFalse(masks[0] & 4)
        self.assertTrue(masks[1] & 4)
        names = ["A*01:01:01:01", "A*01:01:01:02", "A*02:01:01:01", "A*02:01:01:02"]
        classes = {(3, 12): 100, (4, 11): 120}
        self.assertEqual(infer(names, [3, 12], classes)[0][0], "A*01:01:01")
        self.assertEqual(infer(names, [3, 12], classes, phase=masks)[0][0], names[0])

    def test_coding_rerank_respects_linked_markers(self):
        # Isolate the guard by giving the signature scorer and the phase
        # scorer contradictory evidence about the last marker.
        a, b, c, d = [f"A*01:01:0{i}" for i in range(1, 5)]
        panel = {"A": (["1.12", "1.40", "2.22"],
                       [(a, (1, 2, 3)), (b, (4, 5, 6)), (c, (1, 2, 6)), (d, (4, 5, 3))])}
        phase = {"A": {(0, 1): {1 << 32 | 2: 50, 4 << 32 | 5: 50},
                       (1, 2): {2 << 32 | 3: 50, 5 << 32 | 6: 50}}}
        fit = {"A": {"evaluate": lambda pair: (0, [[a, c], [b, d]])}}
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp)
            (path/"markers.tsv").write_text("".join(
                "A"*23+w+f" A {i} 1\n" for i, w in enumerate("AA AC AG AT CA CC".split(), 1)))
            lane = path/"counts"
            lane.write_text("%1,2,6\t90\n%4,5,3\t85\n%1,2,3\t1\n%4,5,6\t2\n")
            for links, expected in [(None, [c, d]), (phase, [a, b])]:
                calls = {"A": ([a, b], None, [])}
                rerank(path, panel, fit, {"A": [a, b]}, {"A": {"double": [a, b]}},
                       calls, {}, [lane], path, {}, links)
                self.assertEqual(calls["A"][0], expected)

    def test_shifted_probe_separates_a_homolog(self):
        rng = random.Random(444)
        common = "".join(rng.choices("ACGT", k=420))
        seqs = [common[:210]+base+common[211:] for base in "AC"]
        scanner = ROOT / "bin/evapipe-kmers"
        for distance, expected in [(80, 101), (100, 121), (130, 149)]:
            with self.subTest(length=expected), tempfile.TemporaryDirectory() as tmp:
                d = Path(tmp)
                decoy = list(seqs[0])
                i = 210 - distance
                decoy[i] = "A" if decoy[i] != "A" else "C"
                (d/"genomes.fa").write_text(f">A\n{seqs[0]}\n>A\n{seqs[1]}\n>B\n{''.join(decoy)}\n")
                probes, limit = screen({"A": (["a","b"], [3], seqs)}, d, scanner)
                self.assertEqual(max(p[5] for p in probes.values()), expected)
                with (d/"reads").open("w") as f:
                    for j, seq in enumerate([seqs[0]]*20 + [seqs[1]]*19 + ["".join(decoy)]*80):
                        print(f"@{j}", seq[79:229], "+", "I"*150, sep="\n", file=f)
                args = SimpleNamespace(fq1=[d/"reads"], fq2=[], threads=1)
                counts = fragment_classes(probes, limit, args, d, scanner)
                self.assertEqual(counts["A"], {(1, 2):20, (2, 1):19})

    def test_shared_marker_noise_uses_only_anchored_fragments(self):
        # An abundant off-locus minority state must not change the denominator.
        probes = {i: ("A", i, 3, True, 0, 25, 0, True) for i in (1, 2)}
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp)
            (path/"probes.tsv").write_text("A"*25+" 1 0\n"+"C"*25+" 2 0\n"+"AC"*12+"A 3 0\n")
            args = SimpleNamespace(fq1=[path/"reads"], fq2=[], threads=1)
            for minor in (6, 200):
                reads = ["A"*25 + "AC"*12+"A"]*1000 + ["C"*25+"AC"*12+"A"]*minor
                reads.extend(["C"*50]*1000)
                with (path/"reads").open("w") as f:
                    for j, seq in enumerate(reads):
                        print(f"@{j}", seq, "+", "I"*50, sep="\n", file=f)
                counts = fragment_classes(probes, 2, args, path, ROOT/"bin/evapipe-kmers")
                self.assertEqual(counts["A"][(1, 2)], 1000)
                self.assertEqual(counts["A"][(2, 1)], 0 if minor == 6 else minor)
