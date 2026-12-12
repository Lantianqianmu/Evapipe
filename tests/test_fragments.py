import subprocess
import tempfile
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]


class FragmentCompetition(unittest.TestCase):
    def test_competition_counts_fragments_once_and_discards_ties(self):
        with tempfile.TemporaryDirectory() as tmp:
            d = Path(tmp)
            model, counts = d / "model", d / "counts"
            model.write_text("1 1\n2 4 5\n0 1 0\n2 1 2\n2 3 6\n1 4\n")
            counts.write_text("%1,3,6\t5\n%1,2,4\t11\n%4,5\t100\n#pairs\t116\n")
            result = subprocess.check_output(
                [ROOT / "bin/evapipe-confirm", model, counts], text=True
            )
            self.assertEqual(result.strip(), "5\t11\t100")

    def test_swapping_variants_reverses_support(self):
        with tempfile.TemporaryDirectory() as tmp:
            d = Path(tmp)
            model, counts = d / "model", d / "counts"
            counts.write_text("%1,2\t20\n%1,3\t2\n%1,2,3\t99\n")
            for a, b, expected in [(2, 3, "20\t2\t99"), (3, 2, "2\t20\t99")]:
                model.write_text(f"0 1\n0 0\n1 1\n1 {a}\n1 {b}\n")
                self.assertEqual(
                    subprocess.check_output(
                        [ROOT / "bin/evapipe-confirm", model, counts], text=True
                    ).strip(),
                    expected,
                )

    def test_diagnostic_words_cannot_decide_chromosome_origin(self):
        with tempfile.TemporaryDirectory() as tmp:
            d = Path(tmp)
            model, counts = d / "model", d / "counts"
            model.write_text("1 1\n1 1\n1 1 0\n2 1 6\n2 2 3\n1 4\n")
            counts.write_text("%1,2,3\t100\n%1,4,6\t9\n")
            result = subprocess.check_output(
                [ROOT / "bin/evapipe-confirm", model, counts], text=True
            )
            self.assertEqual(result.strip(), "0\t9\t100")

    def test_rare_neighbour_and_unassignable_decoy_fragments(self):
        from collections import Counter
        import sys

        sys.path.insert(0, str(ROOT / "bin"))
        from fragment_fit import FragmentComparisons, challenge_nearby

        seed, alt = "A*01:01", "A*01:02"
        # Words 1,3,4 are also present on a non-panel locus. A fragment
        # containing word 2 independently identifies its locus of origin.
        with tempfile.TemporaryDirectory() as tmp:
            d = Path(tmp)
            (d / "markers.tsv").write_text(
                "".join(
                    f"{'A' * 22}{suffix}\tA\t{i}\t{mask}\n"
                    for i, suffix, mask in [
                        (1, "AAA", 2049),
                        (2, "AAC", 1),
                        (3, "AAG", 2049),
                        (4, "AAT", 2049),
                    ]
                )
            )
            panel = {
                "A": (["1.12", "1.47", "1.82"], [(seed, (1, 2, 3)), (alt, (1, 2, 4))])
            }
            counts = Counter({3: 5, 4: 50})
            data = d / "lane.counts"

            def run(catalog):
                m = FragmentComparisons(d, panel, [seed])
                return challenge_nearby(
                    m, {"A": ([seed], None, [])}, counts, catalog, [data], d
                )

            data.write_text("%1,3\t1000\n%1,2,3\t5\n%1,2,4\t50\n")
            calls, ambiguity = run({seed: 10, alt: 1})
            self.assertEqual(calls["A"][0], [alt])
            self.assertFalse(ambiguity)
            data.write_text("%1,3\t1000\n%1,4\t50\n")
            calls, ambiguity = run({seed: 2, alt: 10})
            self.assertEqual(calls["A"][0], [alt])
            self.assertIn("UNPHASED_LOCAL_VARIANT", calls["A"][2])
            self.assertEqual(ambiguity["A", alt], [alt, seed])
            counts.update({3: 350})
            calls, ambiguity = run({seed: 2, alt: 10})
            self.assertEqual(calls["A"][0], [seed])
            self.assertEqual(ambiguity["A", seed], [seed, alt])

    def test_genomic_phase_needs_an_independent_shared_anchor(self):
        import sys
        sys.path.insert(0, str(ROOT / "bin"))
        from fragment_fit import FragmentComparisons, genomic_votes
        with tempfile.TemporaryDirectory() as tmp:
            d = Path(tmp)
            seed, rival, partner = "DRB1*01:01", "DRB1*01:02", "DRB1*02:01"
            (d / "manifest.json").write_text('{"genomic": {"name": "input.fa"}}')
            (d / "markers.tsv").write_text("".join(
                f"{'A' * 24}{base}\tDRB1\t{i}\t128\n" for i, base in enumerate("ACGT", 1)
            ))
            panel = {"DRB1": (["1.12", "1.47"], [
                (seed, (1, 2)), (rival, (1, 3)), (partner, (1, 4))])}
            # 5 is shared by the candidate pair alone. 6 is also on the partner,
            # 7 is on a paralog and 8 belongs to only one of the candidates.
            (d / "genomic.tsv").write_text(
                f"{seed}\t5\t6\t7\t8\n{rival}\t5\t6\t7\n{partner}\t6\nDRB3*01:01\t7\n"
            )
            data = d / "lane.counts"
            key = seed, rival, partner
            for a, b in [(18, 1), (1, 18)]:
                data.write_text(
                    f"%1,2,5\t{a}\n%1,3,5\t{b}\n%1,2,6\t200\n%1,2,7\t200\n%1,3,8\t200\n"
                )
                model = FragmentComparisons(d, panel, [seed, partner])
                model.add(*key)
                evidence = model.count([data], d)
                self.assertEqual(evidence[key][:2], (0, 0))
                self.assertEqual(genomic_votes(model, evidence, [data], d)[key], (a, b, 600))

    def test_reopen_a_different_family_even_after_locus_assignment_loses_votes(self):
        from collections import Counter
        import sys
        sys.path.insert(0, str(ROOT / "bin"))
        from fragment_fit import neighbours
        a, b = "B*01:01", "B*02:01"
        rows = {a: (1, 2, 3), b: (1, 4, 3)}
        self.assertIn(b, neighbours(a, rows, Counter({2: 20}), {b: 2}, challenge=True))
