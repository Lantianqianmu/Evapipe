import sys
import tempfile
import unittest
from collections import Counter
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "bin"))

from context_fit import anchored_coding, exon_combinations, partition, phase_forest, resolve_phase
from fragment_fit import neighbours


class FragmentContext(unittest.TestCase):
    def test_shared_word_counts_once_after_independent_locus_assignment(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            (root / "markers.tsv").write_text("A" * 25 + " A 1 3\n")
            (root / "probes.tsv").write_text(
                "A" * 51 + " 1 0\n" + "C" * 51 + " 2 0\n" + "A" * 51 + " 3 0\n")
            (root / "probe_masks.tsv").write_text("0 3 1 3")
            groups = partition(root, {(1,): 500, (1, 2, 3): 7})
            self.assertEqual(anchored_coding(root, groups), {1: 7})

    def test_disjoint_links_and_no_cycle_double_count(self):
        edges = [(n, i, j, {5: 5, 6: 5}, 10) for n, i, j in
                 [(2, 1, 2), (3, 2, 3), (1, 1, 3), (1, 4, 5)]]
        self.assertEqual([key for key, *_ in phase_forest(edges)], [(2, 3), (1, 2), (4, 5)])

    def test_phase_swap_follows_fragments_in_both_directions(self):
        labels = ["1.0", "2.0"]
        a, b, c, d = ["A*" + n for n in "1234"]
        rows = {a: (1, 3), b: (2, 4), c: (1, 4), d: (2, 3)}
        self.assertEqual(exon_combinations([a, b], labels, rows), [(c, d)])
        self.assertFalse(exon_combinations([a, b], ["1.0", "1.7"], rows))
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            lane = root / "counts"
            (root / "genomic.tsv").write_text(
                f"{a}\t11\t13\n{a}\t11\t13\n{b}\t12\t14\n"
                f"{c}\t11\t14\t15\n{d}\t12\t13\nB*5\t15\n")
            for seed, win, linked in [([a, b], [c, d], "11,14"), ([c, d], [a, b], "11,13")]:
                lane.write_text(f"%{linked}\t12\n%15\t500\n%11\t1000\n")
                info = dict(double=seed, contradictions=lambda _: 0,
                            evaluate=lambda pair, raw=False: (100, [[n] for n in pair]))
                resolve_phase(root, {"A": (labels, list(rows.items()))}, {"A": info}, [lane], root)
                self.assertEqual(info["double"], win)
                self.assertEqual(info["genomic_margin"], (12, 0))

    def test_reopen_long_tract_shared_with_partner(self):
        a, b, c = "A*1", "A*2", "A*3"
        rows = {a: (1,) * 9, b: (2,) * 8 + (1,), c: (1,) * 8 + (3,)}
        self.assertIn(b, neighbours(a, rows, Counter({2: 10}), challenge=True, partner=c))
